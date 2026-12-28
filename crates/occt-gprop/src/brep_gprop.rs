//! BRepGProp (ModelingAlgorithms/TKTopAlgo/BRepGProp/BRepGProp.cxx): the linear, surface and volume properties of
//! a shape, summed over its edges or faces with GProp_GProps::Add.
//!
//! Every function starts from `GProp_GProps(P)` with P the origin moved by the shape's location; faces are
//! integrated about a rough barycentre (the mean of the vertices). The volume of a shape with solids sharing a
//! TShape is computed once per TShape and reused, moved rigidly (and negated for an opposite orientation).
//!
//! Not ported (`Error::NotImplemented`, or skipped exactly where OCCT would take the mesh path): the triangulation
//! paths (`UseTriangulation`, faces without a surface but with a triangulation, edges without geometry; a B-Rep
//! read without meshes has none of those, and OCCT then skips them as here), and VolumePropertiesGK with
//! `OnlyClosed = true` (BRepCheck_Shell).

use std::collections::HashMap;

use occt_gp::{Pln, Pnt, TrsfForm, XYZ};
use occt_math::poly::epsilon;
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::Explorer;
use occt_topo::top_loc::Location;
use occt_topo::top_tools::MapOfShape;
use occt_topo::topods::{Edge, Face, Shape, Vertex};

use crate::cinert::cinert;
use crate::curve_adaptor::EdgeCurve;
use crate::domain::Domain;
use crate::face::GFace;
use crate::gprops::GProps;
use crate::inert::{Sinert, Vinert};
use crate::vinert_gk::{GkRef, VinertGK};
use crate::{Error, Result};

/// The origin moved by the shape's location.
fn shape_origin(s: &Shape) -> Pnt {
    let mut p = Pnt::new(0., 0., 0.);
    p.transform(s.location().transformation());
    p
}

/// roughBaryCenter: the mean of the vertices (with repetitions, as explored). Without vertices OCCT takes the
/// first triangulation node; a B-Rep without meshes gives the origin.
pub fn rough_bary_center(s: &Shape) -> Pnt {
    let mut xyz = XYZ::new(0., 0., 0.);
    let mut i = 0;
    let mut ex = Explorer::find(s, ShapeEnum::Vertex);
    while ex.more() {
        xyz += bt::pnt(&Vertex::from_shape_unchecked(ex.current().clone())).xyz();
        i += 1;
        ex.next();
    }
    if i > 0 {
        xyz.divide(i as f64);
    }
    Pnt(xyz)
}

/// BRepGProp::LinearProperties(S, SProps, SkipShared, UseTriangulation = false)
pub fn linear_properties(s: &Shape, skip_shared: bool) -> Result<GProps> {
    let p = shape_origin(s);
    let mut props = GProps::new(p);
    let mut emap = MapOfShape::default();
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        ex.next();
        if skip_shared && !emap.add(&e) {
            continue;
        }
        // An edge without geometry goes to BRepGProp_MeshCinert::PreparePolygon, which finds no polygon in a
        // B-Rep without meshes: nothing is added.
        if !bt::is_geometric_edge(&e) {
            continue;
        }
        let c = EdgeCurve::new(&e)?;
        let cg = cinert(&c, p)?;
        props.add(&cg, 1.0)?;
    }
    Ok(props)
}

/// Whether the face has a surface (faces without one and without a triangulation are skipped).
fn has_surface(f: &Face) -> bool {
    bt::surface(f).0.is_some()
}

fn surface_properties_impl(
    s: &Shape,
    props: &mut GProps,
    eps: f64,
    skip_shared: bool,
) -> Result<f64> {
    let mut error_max = 0.0f64;
    let p = rough_bary_center(s);
    let mut g = Sinert::new(p);
    let mut bf = GFace::new(false);
    let mut bd = Domain::default();
    let mut fmap = MapOfShape::default();
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = Face::from_shape_unchecked(ex.current().clone());
        ex.next();
        if skip_shared && !fmap.add(&f) {
            continue;
        }
        if !has_surface(&f) {
            continue;
        }
        bf.load_face(&f)?;
        let natural = f.nb_children() == 0;
        if !natural {
            bd.init_face(&f);
        }
        if eps < 1.0 {
            g.perform_eps(&mut bf, &mut bd, eps)?;
            let e = g.epsilon();
            if error_max < e {
                error_max = e;
            }
        } else if natural {
            g.perform_natural(&bf)?;
        } else {
            g.perform_domain(&mut bf, &mut bd)?;
        }
        props.add(&g.props, 1.0)?;
    }
    Ok(error_max)
}

/// BRepGProp::SurfaceProperties(S, Props, SkipShared, UseTriangulation = false)
pub fn surface_properties(s: &Shape, skip_shared: bool) -> Result<GProps> {
    let mut props = GProps::new(shape_origin(s));
    surface_properties_impl(s, &mut props, 1.0, skip_shared)?;
    Ok(props)
}

/// BRepGProp::SurfaceProperties(S, Props, Eps, SkipShared): adaptive when Eps < 1; returns the largest
/// per-face error estimate.
pub fn surface_properties_eps(s: &Shape, eps: f64, skip_shared: bool) -> Result<(GProps, f64)> {
    let mut props = GProps::new(shape_origin(s));
    let e = surface_properties_impl(s, &mut props, eps, skip_shared)?;
    Ok((props, e))
}

/// The faces of `s` as TopExp_Explorer(S, FACE) gives them.
fn faces_of(s: &Shape, avoid: Option<ShapeEnum>) -> Vec<Face> {
    let mut v = Vec::new();
    let mut ex = match avoid {
        Some(a) => Explorer::new(s, ShapeEnum::Face, a),
        None => Explorer::find(s, ShapeEnum::Face),
    };
    while ex.more() {
        v.push(Face::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    v
}

/// volumePropertiesFaces
fn volume_properties_faces(
    faces: &[Face],
    props: &mut GProps,
    ref_pnt: Pnt,
    eps: f64,
    skip_shared: bool,
) -> Result<f64> {
    let mut error_max = 0.0f64;
    let mut g = Vinert::new(ref_pnt);
    let mut bf = GFace::new(false);
    let mut bd = Domain::default();
    let mut fwd = MapOfShape::default();
    let mut rvs = MapOfShape::default();
    for f in faces {
        let ori = f.orientation();
        let is_fwd = ori == Orientation::Forward;
        let is_rvs = !is_fwd && ori == Orientation::Reversed;
        if skip_shared && ((is_fwd && !fwd.add(f)) || (is_rvs && !rvs.add(f))) {
            continue;
        }
        if !has_surface(f) {
            continue;
        }
        if is_fwd || is_rvs {
            bf.load_face(f)?;
            let natural = f.nb_children() == 0;
            if !natural {
                bd.init_face(f);
            }
            if eps < 1.0 {
                g.perform_eps(&mut bf, &mut bd, None, eps)?;
                let e = g.epsilon();
                if error_max < e {
                    error_max = e;
                }
            } else if natural {
                g.perform_natural(&bf, None)?;
            } else {
                g.perform_domain(&mut bf, &mut bd, None)?;
            }
            props.add(&g.props, 1.0)?;
        }
    }
    Ok(error_max)
}

/// GPropTransformer::ApplyTransform
fn apply_transform(p: &mut GProps, t: &occt_gp::Trsf) {
    p.loc.transform(t);
    let form = t.form();
    if form != TrsfForm::Identity && form != TrsfForm::Translation {
        let r = t.vectorial_part();
        let mut gxyz = p.g.xyz();
        gxyz.multiply_mat(&r);
        p.g = Pnt(gxyz);
        let rt = r.transposed();
        p.inertia = r.multiplied(&p.inertia).multiplied(&rt);
    }
}

/// volumeProperties
fn volume_properties_impl(
    s: &Shape,
    props: &mut GProps,
    eps: f64,
    skip_shared: bool,
) -> Result<f64> {
    let p = rough_bary_center(s);
    let mut has_shared_solids = false;
    {
        let mut seen = std::collections::HashSet::new();
        let mut ex = Explorer::find(s, ShapeEnum::Solid);
        while ex.more() {
            if !seen.insert(ex.current().tshape_addr()) {
                has_shared_solids = true;
                break;
            }
            ex.next();
        }
    }
    if !has_shared_solids {
        return volume_properties_faces(&faces_of(s, None), props, p, eps, skip_shared);
    }
    struct Entry {
        props: GProps,
        location: Location,
        orientation: Orientation,
    }
    let mut cache: HashMap<usize, Entry> = HashMap::new();
    let mut error_max = 0.0f64;
    let mut ex = Explorer::find(s, ShapeEnum::Solid);
    while ex.more() {
        let solid = ex.current().clone();
        ex.next();
        let key = solid.tshape_addr();
        if let Some(cached) = cache.get(&key) {
            let rel = solid.location().multiplied(&cached.location.inverted());
            if skip_shared && rel.is_identity() && solid.orientation() == cached.orientation {
                continue;
            }
            let t = rel.transformation();
            if (t.scale_factor().abs() - 1.0).abs() > 1.0e-14 || t.is_negative() {
                let mut sp = GProps::new(p);
                let e =
                    volume_properties_faces(&faces_of(&solid, None), &mut sp, p, eps, skip_shared)?;
                if error_max < e {
                    error_max = e;
                }
                props.add(&sp, 1.0)?;
                continue;
            }
            let mut tp = cached.props;
            if !rel.is_identity() {
                apply_transform(&mut tp, t);
            }
            if solid.orientation() != cached.orientation {
                tp.dim = -tp.dim;
                tp.inertia.multiply_scalar(-1.0);
            }
            props.add(&tp, 1.0)?;
        } else {
            let mut sp = GProps::new(p);
            let e = volume_properties_faces(&faces_of(&solid, None), &mut sp, p, eps, skip_shared)?;
            if error_max < e {
                error_max = e;
            }
            cache.insert(
                key,
                Entry {
                    props: sp,
                    location: solid.location().clone(),
                    orientation: solid.orientation(),
                },
            );
            props.add(&sp, 1.0)?;
        }
    }
    // The faces outside any solid, gathered in a compound (exploring the compound gives them in the same order and
    // orientation).
    let free = faces_of(s, Some(ShapeEnum::Solid));
    if !free.is_empty() {
        let mut fp = GProps::new(p);
        let e = volume_properties_faces(&free, &mut fp, p, eps, skip_shared)?;
        if error_max < e {
            error_max = e;
        }
        props.add(&fp, 1.0)?;
    }
    Ok(error_max)
}

/// The shells BRepGProp's OnlyClosed variants keep: closed (BRep_Tool::IsClosed), unique when SkipShared.
fn closed_shells(s: &Shape, skip_shared: bool) -> Vec<Shape> {
    let mut v = Vec::new();
    let mut map = MapOfShape::default();
    let mut ex = Explorer::find(s, ShapeEnum::Shell);
    while ex.more() {
        let sh = ex.current().clone();
        ex.next();
        if skip_shared && !map.add(&sh) {
            continue;
        }
        if bt::is_closed(&sh) {
            v.push(sh);
        }
    }
    v
}

/// BRepGProp::VolumeProperties(S, Props, OnlyClosed, SkipShared, UseTriangulation = false)
pub fn volume_properties(s: &Shape, only_closed: bool, skip_shared: bool) -> Result<GProps> {
    let mut props = GProps::new(shape_origin(s));
    if only_closed {
        for sh in closed_shells(s, skip_shared) {
            volume_properties_impl(&sh, &mut props, 1.0, skip_shared)?;
        }
    } else {
        volume_properties_impl(s, &mut props, 1.0, skip_shared)?;
    }
    Ok(props)
}

/// BRepGProp::VolumeProperties(S, Props, Eps, OnlyClosed, SkipShared): returns the largest error estimate.
pub fn volume_properties_eps(
    s: &Shape,
    eps: f64,
    only_closed: bool,
    skip_shared: bool,
) -> Result<(GProps, f64)> {
    let mut props = GProps::new(shape_origin(s));
    let mut error_max = 0.0f64;
    if only_closed {
        for sh in closed_shells(s, skip_shared) {
            let e = volume_properties_impl(&sh, &mut props, eps, skip_shared)?;
            if error_max < e {
                error_max = e;
            }
        }
    } else {
        error_max = volume_properties_impl(s, &mut props, eps, skip_shared)?;
    }
    Ok((props, error_max))
}

/// volumePropertiesGK (both overloads)
#[allow(clippy::too_many_arguments)]
fn volume_properties_gk_impl(
    s: &Shape,
    props: &mut GProps,
    pln: Option<&Pln>,
    tol: f64,
    is_use_span: bool,
    cg_flag: bool,
    i_flag: bool,
    skip_shared: bool,
) -> Result<f64> {
    let loc = rough_bary_center(s);
    let mut vp = VinertGK::new(loc);
    let mut face = GFace::new(is_use_span);
    let mut dom = Domain::default();
    let mut error = 0.0f64;
    let mut fwd = MapOfShape::default();
    let mut rvs = MapOfShape::default();
    for f in faces_of(s, None) {
        let ori = f.orientation();
        let is_fwd = ori == Orientation::Forward;
        let is_rvs = !is_fwd && ori == Orientation::Reversed;
        if skip_shared && ((is_fwd && !fwd.add(&f)) || (is_rvs && !rvs.add(&f))) {
            continue;
        }
        if !has_surface(&f) {
            continue;
        }
        if is_fwd || is_rvs {
            face.load_face(&f)?;
            let natural = f.nb_children() == 0;
            let r = match pln {
                Some(p) => GkRef::Plane(*p),
                None => GkRef::Location,
            };
            let local = if natural {
                vp.perform(&mut face, None, r, tol, cg_flag, i_flag)?
            } else {
                dom.init_face(&f);
                vp.perform(&mut face, Some(&mut dom), r, tol, cg_flag, i_flag)?
            };
            if local < 0. {
                return Ok(local);
            }
            error += local;
            props.add(&vp.props, 1.0)?;
        }
    }
    Ok(error)
}

#[allow(clippy::too_many_arguments)]
fn volume_properties_gk_any(
    s: &Shape,
    pln: Option<&Pln>,
    eps: f64,
    only_closed: bool,
    is_use_span: bool,
    cg_flag: bool,
    i_flag: bool,
    skip_shared: bool,
) -> Result<(GProps, f64)> {
    if only_closed {
        return Err(Error::NotImplemented(
            "VolumePropertiesGK with OnlyClosed (BRepCheck_Shell)",
        ));
    }
    let mut props = GProps::new(shape_origin(s));
    let mut err = volume_properties_gk_impl(
        s,
        &mut props,
        pln,
        eps,
        is_use_span,
        cg_flag,
        i_flag,
        skip_shared,
    )?;
    let vol = props.mass();
    if vol > epsilon(1.) {
        err /= vol;
    }
    Ok((props, err))
}

/// The volume, centre of mass and matrix of inertia of `s` to the relative accuracy `eps` (not a
/// port; see `vinert_full`): one Gauss–Kronrod integration per face for all ten values, over the
/// faces' spans, each value's error measured against its natural scale rather than its own value.
/// It costs about what the volume alone costs, where [`volume_properties_gk`] with the centre and
/// inertia flags (as OCCT's `VolumePropertiesGK`) runs most spans to the iteration limit.
/// Returns the properties and the largest relative error estimate of the volume.
pub fn volume_properties_full(s: &Shape, eps: f64, skip_shared: bool) -> Result<(GProps, f64)> {
    full_props(crate::vinert_full::Kind::Volume, s, eps, skip_shared)
}

/// The area, centre and matrix of inertia of the faces of `s` to the relative accuracy `eps`, as
/// [`volume_properties_full`] does the volume (not a port): one Gauss–Kronrod integration per face
/// for all ten values, each error measured against its natural scale. [`surface_properties_eps`]
/// (OCCT's `SurfaceProperties` with Eps) stops each value on an error relative to its own value,
/// so the first moments and products of inertia, which cancel across a face, run every span to
/// the iteration limit. Returns the properties and the largest relative error estimate of the
/// area.
pub fn surface_properties_full(s: &Shape, eps: f64, skip_shared: bool) -> Result<(GProps, f64)> {
    full_props(crate::vinert_full::Kind::Surface, s, eps, skip_shared)
}

fn full_props(
    kind: crate::vinert_full::Kind,
    s: &Shape,
    eps: f64,
    skip_shared: bool,
) -> Result<(GProps, f64)> {
    let loc = rough_bary_center(s);
    let l = length_scale(s, loc);
    let mut props = GProps::new(shape_origin(s));
    let mut face = GFace::new(true);
    let mut dom = Domain::default();
    let mut error = 0.0f64;
    let mut fwd = MapOfShape::default();
    let mut rvs = MapOfShape::default();
    let by_volume = kind == crate::vinert_full::Kind::Volume;
    let mut faces = Vec::new();
    for f in faces_of(s, None) {
        let ori = f.orientation();
        let is_fwd = ori == Orientation::Forward;
        let is_rvs = !is_fwd && ori == Orientation::Reversed;
        // As OCCT: a volume skips a face shared in the same orientation, and internal and
        // external faces; a surface counts every face once whatever its orientation.
        let shared = if by_volume {
            (is_fwd && !fwd.add(&f)) || (is_rvs && !rvs.add(&f))
        } else {
            !fwd.add(&f)
        };
        if skip_shared && shared {
            continue;
        }
        if !has_surface(&f) || (by_volume && !(is_fwd || is_rvs)) {
            continue;
        }
        faces.push(f);
    }
    // A rough scale of every face first: each face's error may be its share of the body's,
    // however small its own scale (see `vinert_full::adaptive`).
    let mut budgets = Vec::with_capacity(faces.len());
    let mut unsigned = 0.0;
    let mut signed = 0.0;
    for f in &faces {
        face.load_face_across(f)?;
        let (u, sg, b) = if f.nb_children() == 0 {
            crate::vinert_full::face_estimate(kind, &mut face, None, loc)?
        } else {
            dom.init_face(f);
            crate::vinert_full::face_estimate(kind, &mut face, Some(&mut dom), loc)?
        };
        unsigned += u;
        signed += sg;
        budgets.push(b);
    }
    // Compensate for Green's-theorem cancellation between positive and negative boundary
    // contributions so the net volume/area error stays within `eps` of the signed total.
    let cancel = if signed.abs() > 1e-30 {
        (unsigned / signed.abs()).clamp(1.0, 64.0)
    } else {
        1.0
    };
    let face_eps = eps / (2.0 * cancel);
    let floor = face_eps * unsigned / faces.len().max(1) as f64;
    let mut total_dim = 0.0;
    let mut total_first = XYZ::new(0., 0., 0.);
    let mut total_inertia = occt_gp::Mat::new(0., 0., 0., 0., 0., 0., 0., 0., 0.);
    for (f, mut budget) in faces.iter().zip(budgets) {
        budget.floor = floor;
        face.load_face_across(f)?;
        let fp = if f.nb_children() == 0 {
            crate::vinert_full::face_props(kind, &mut face, None, loc, face_eps, l, &budget)?
        } else {
            dom.init_face(f);
            crate::vinert_full::face_props(kind, &mut face, Some(&mut dom), loc, face_eps, l, &budget)?
        };
        total_dim += fp.dim;
        total_first += fp.first;
        total_inertia = total_inertia.added(&fp.inertia);
        error += fp.error;
    }
    if !faces.is_empty() {
        let g = if total_dim.abs() > f64::MIN_POSITIVE {
            Pnt(total_first.multiplied(1. / total_dim))
        } else {
            Pnt::new(0., 0., 0.)
        };
        let body = GProps::from_parts(g, loc, total_dim, total_inertia);
        props.add(&body, 1.0)?;
    }
    let vol = props.mass();
    if vol.abs() > epsilon(1.) {
        error /= vol.abs();
    }
    Ok((props, error))
}

/// The largest distance from `loc` to a corner of the shape's bounding box: the length the
/// moments' errors are measured on. The vertices alone will not do: a face bounded by its
/// surface's own limits has none.
fn length_scale(s: &Shape, loc: Pnt) -> f64 {
    let mut bb = occt_bnd::BndBox::new();
    let l = match occt_bnd::brep_bnd_lib::add(s, &mut bb, false)
        .ok()
        .and_then(|_| bb.get().ok())
    {
        Some((x0, y0, z0, x1, y1, z1)) => [x0, x1]
            .iter()
            .flat_map(|&x| [y0, y1].into_iter().map(move |y| (x, y)))
            .flat_map(|(x, y)| [z0, z1].into_iter().map(move |z| Pnt::new(x, y, z)))
            .map(|p| p.distance(&loc))
            .fold(0.0, f64::max),
        None => 0.,
    };
    if l > 0. && l.is_finite() {
        l
    } else {
        1.
    }
}

/// BRepGProp::VolumePropertiesGK(S, Props, Eps, OnlyClosed, IsUseSpan, CGFlag, IFlag, SkipShared)
#[allow(clippy::too_many_arguments)]
pub fn volume_properties_gk(
    s: &Shape,
    eps: f64,
    only_closed: bool,
    is_use_span: bool,
    cg_flag: bool,
    i_flag: bool,
    skip_shared: bool,
) -> Result<(GProps, f64)> {
    volume_properties_gk_any(
        s,
        None,
        eps,
        only_closed,
        is_use_span,
        cg_flag,
        i_flag,
        skip_shared,
    )
}

/// BRepGProp::VolumePropertiesGK(S, Props, Pln, Eps, OnlyClosed, IsUseSpan, CGFlag, IFlag, SkipShared)
#[allow(clippy::too_many_arguments)]
pub fn volume_properties_gk_plane(
    s: &Shape,
    pln: &Pln,
    eps: f64,
    only_closed: bool,
    is_use_span: bool,
    cg_flag: bool,
    i_flag: bool,
    skip_shared: bool,
) -> Result<(GProps, f64)> {
    volume_properties_gk_any(
        s,
        Some(pln),
        eps,
        only_closed,
        is_use_span,
        cg_flag,
        i_flag,
        skip_shared,
    )
}
