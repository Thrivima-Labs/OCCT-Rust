//! Port of `BRepOffset_Offset.hxx` / `BRepOffset_Offset.cxx` (OCCT 8.0.2): the elementary faces of
//! an offset, each built alone before they are joined:
//! 1. a face moved along its normal (`Offset::from_face`, the parallel face),
//! 2. a tube rolled along an edge between the parallels of its two faces (`Offset::from_edge`),
//! 3. a sphere about a vertex where three or more tubes meet (`Offset::from_vertex`),
//! 4. a tube about a free edge (`Offset::from_free_edge`, not ported).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use occt_bop::ShapeKey;
use occt_brepbuilder2::brep_lib::curves::{build_curve3d, same_range};
use occt_brepbuilder2::brep_lib::same_parameter::same_parameter_edge;
use occt_geom::adaptor::GeomAdaptorCurve;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{
    Circle, Curve, GeomCurve, GeomSurface, HCurve, HSurface, Line, RectangularTrimmedSurface,
    SphericalSurface, Surface, TrimmedCurve,
};
use occt_geomfill::pipe::Pipe;
use occt_gp::{elslib, precision, Ax1, Ax2d, Ax3, Dir, Dir2d, Pnt, Pnt2d, Vec2d, Vec3};
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{
    top_exp, Builder, Edge, Explorer, Face, Location, Orientation, Shape, ShapeEnum, Vertex,
};

use crate::brep_offset;
use crate::enums::{JoinType, OffsetStatus};
use crate::error::{Error, Result};

/// Port of `BRepOffset_Offset`.
#[derive(Clone)]
pub struct Offset {
    my_shape: Shape,
    my_status: OffsetStatus,
    my_face: Face,
    /// Images of the face's edges, kept only when the face was cut at a cone's apex (its edges
    /// and the face's no longer pair one to one); the edges shrunk to the apex share one
    /// degenerated edge, the image of the first of them.
    cut_images: Option<HashMap<ShapeKey, Shape>>,
}

impl Default for Offset {
    fn default() -> Self {
        Self {
            my_shape: Shape::default(),
            my_status: OffsetStatus::Good,
            my_face: Face::default(),
            cut_images: None,
        }
    }
}

/// `NCollection_DataMap<TopoDS_Shape, TopoDS_Shape>` of the shapes already made (`Created`): an
/// initial edge or vertex to the one a neighbour's offset made, shared rather than built again.
pub type CreatedMap = HashMap<ShapeKey, Shape>;

impl Offset {
    pub fn new() -> Self {
        Self::default()
    }

    /// `BRepOffset_Offset(Face, Offset, OffsetOutside, JoinType)`.
    pub fn from_face(
        face: &Face,
        offset: f64,
        offset_outside: bool,
        join_type: JoinType,
    ) -> Result<Self> {
        let mut o = Self::new();
        o.init_face(face, offset, &CreatedMap::new(), offset_outside, join_type)?;
        Ok(o)
    }

    /// `BRepOffset_Offset(Face, Offset, Created, OffsetOutside, JoinType)`.
    pub fn from_face_with_created(
        face: &Face,
        offset: f64,
        created: &CreatedMap,
        offset_outside: bool,
        join_type: JoinType,
    ) -> Result<Self> {
        let mut o = Self::new();
        o.init_face(face, offset, created, offset_outside, join_type)?;
        Ok(o)
    }

    /// `BRepOffset_Offset(Path, Edge1, Edge2, Offset, FirstEdge, LastEdge, Polynomial = false,
    /// Tol = 1e-4, Conti = GeomAbs_C1)`: the tube along `path` between `edge1` and `edge2`.
    pub fn from_edge(
        path: &Edge,
        edge1: &Edge,
        edge2: &Edge,
        offset: f64,
        first_edge: Option<&Edge>,
        last_edge: Option<&Edge>,
    ) -> Result<Self> {
        let mut o = Self::new();
        o.init_pipe(
            path, edge1, edge2, offset, first_edge, last_edge, false, 1.0e-4,
        )?;
        Ok(o)
    }

    /// `BRepOffset_Offset(Vertex, LEdge, Offset, Polynomial = false, Tol = 1e-4, Conti = C1)`.
    pub fn from_vertex(vertex: &Vertex, l_edge: &[Shape], offset: f64) -> Result<Self> {
        let mut o = Self::new();
        o.init_vertex(vertex, l_edge, offset)?;
        Ok(o)
    }

    /// `BRepOffset_Offset::Init(Edge, Offset)`: the tube about a free edge.
    pub fn from_free_edge(_edge: &Edge, _offset: f64) -> Result<Self> {
        Err(Error::NotImplemented(
            "BRepOffset_Offset::Init(Edge, Offset): GeomFill_Pipe(Path, Radius) is not ported",
        ))
    }

    /// `BRepOffset_Offset::Init(Face, Offset, Created, OffsetOutside, JoinType)`.
    pub fn init_face(
        &mut self,
        face: &Face,
        offset: f64,
        created: &CreatedMap,
        offset_outside: bool,
        join_type: JoinType,
    ) -> Result<()> {
        self.my_shape = face.as_shape().clone();
        let mut my_offset = offset;
        if face.orientation() == Orientation::Reversed {
            my_offset *= -1.0;
        }

        let (Some(s0), l) = bt::surface(face) else {
            return Err(Error::Construction(
                "BRepOffset_Offset: face without surface",
            ));
        };
        // On detrime les surfaces, evite des recopies dans les extensions.
        let mut s: HSurface = match s0.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().clone(),
            _ => s0.clone(),
        };
        let mut is_transformed = false;
        if matches!(
            s.as_ref(),
            Surface::BSpline(_)
                | Surface::LinearExtrusion(_)
                | Surface::Revolution(_)
                | Surface::Offset(_)
        ) && !l.is_identity()
        {
            s = Arc::new(s.transformed(l.transformation())?);
            is_transformed = true;
        }
        // particular case of cone
        if let Surface::Cone(co) = s.as_ref() {
            let cone = co.cone()?;
            let apex = cone.apex();
            let (_uc, vc) = elslib::cone_parameters(
                cone.position(),
                cone.ref_radius(),
                cone.semi_angle(),
                &apex,
            );
            let (_uu1, _uu2, vv1, vv2) =
                occt_bnd::brep_bnd_lib::uv_bounds(face).map_err(bnd_err)?;
            if (vv2 < vc && co.semi_angle() > 0.0) || (vv1 > vc && co.semi_angle() < 0.0) {
                my_offset *= -1.0;
            }
            if !co.position().direct() {
                my_offset *= -1.0;
            }
        }

        let (mut the_surf, status) = brep_offset::surface(&s, my_offset, false)?;
        self.my_status = status;
        if status == OffsetStatus::Degenerated {
            let s_world = if l.is_identity() || is_transformed {
                s.clone()
            } else {
                Arc::new(s.transformed(l.transformation())?)
            };
            return self.init_collapsed(face, &s_world, created);
        }

        // processing offsets of faces with possible degenerated edges
        let (mut vmin_degen, mut vmax_degen) = (false, false);
        let (mut umin_degen, mut umax_degen) = (false, false);
        let mut uiso_degen = false;
        let (mut min_apex, mut max_apex) = (occt_gp::gp::ORIGIN, occt_gp::gp::ORIGIN);
        let mut has_singularity = false;
        // edges of a cone face beyond the apex its offset passes (see below): degenerated at the apex
        let mut collapsed: HashSet<ShapeKey> = HashSet::new();
        let mut v_at_apex: Option<f64> = None;
        let mut apex_pnt: Option<Pnt> = None;
        let (uf1, uf2, vf1, vf2) = occt_bnd::brep_bnd_lib::uv_bounds(face).map_err(bnd_err)?;
        if (!offset_outside || join_type != JoinType::Arc)
            && matches!(the_surf.as_ref(), Surface::Cone(_) | Surface::Offset(_))
        {
            let mut deg_edges: Vec<Edge> = Vec::new();
            let mut explo = Explorer::find(face.as_shape(), ShapeEnum::Edge);
            while explo.more() {
                let an_edge = Edge::from_shape_unchecked(explo.current().clone());
                if bt::degenerated(&an_edge) {
                    let (c2d, af, al, _) = bt::curve_on_surface(&an_edge, face);
                    if let Some(c2d) = c2d {
                        let (fp, lp) = (c2d.value(af)?, c2d.value(al)?);
                        let a = s.value(fp.x(), fp.y())?;
                        let b = s.value(lp.x(), lp.y())?;
                        // a degenerated edge whose ends are apart is no singularity
                        if a.square_distance(&b) < precision::square_confusion() {
                            deg_edges.push(an_edge);
                        }
                    }
                }
                explo.next();
            }
            if !deg_edges.is_empty() {
                let (a_curve, fpar, lpar, _) = bt::curve_on_surface(&deg_edges[0], face);
                let a_curve =
                    a_curve.ok_or(Error::Construction("degenerated edge without pcurve"))?;
                let fp2d = a_curve.value(fpar)?;
                let lp2d = a_curve.value(lpar)?;
                if (fp2d.x() - lp2d.x()).abs() <= precision::p_confusion() {
                    uiso_degen = true;
                }
                if deg_edges.len() == 2 {
                    if uiso_degen {
                        umin_degen = true;
                        umax_degen = true;
                    } else {
                        vmin_degen = true;
                        vmax_degen = true;
                    }
                } else if uiso_degen {
                    if (fp2d.x() - uf1).abs() <= precision::confusion() {
                        umin_degen = true;
                    } else {
                        umax_degen = true;
                    }
                } else if (fp2d.y() - vf1).abs() <= precision::confusion() {
                    vmin_degen = true;
                } else {
                    vmax_degen = true;
                }
                if let Surface::Cone(tc) = the_surf.as_ref() {
                    let the_cone = tc.cone()?;
                    let apex = the_cone.apex();
                    let (_ua, vapex) = elslib::cone_parameters(
                        the_cone.position(),
                        the_cone.ref_radius(),
                        the_cone.semi_angle(),
                        &apex,
                    );
                    if vmin_degen {
                        the_surf =
                            Arc::new(Surface::RectangularTrimmed(RectangularTrimmedSurface::new(
                                the_surf.clone(),
                                uf1,
                                uf2,
                                vapex,
                                vf2,
                                true,
                                true,
                            )?));
                        min_apex = apex;
                        has_singularity = true;
                    } else if vmax_degen {
                        the_surf =
                            Arc::new(Surface::RectangularTrimmed(RectangularTrimmedSurface::new(
                                the_surf.clone(),
                                uf1,
                                uf2,
                                vf1,
                                vapex,
                                true,
                                true,
                            )?));
                        max_apex = apex;
                        has_singularity = true;
                    }
                } else if umin_degen || umax_degen || vmin_degen || vmax_degen {
                    // Geom_OffsetSurface with a singular iso: OCCT finds the apex from the basis's
                    // generatrix, then extends (GeomLib::ExtendSurfByLength) or trims the surface.
                    return Err(Error::NotImplemented(
                        "BRepOffset_Offset: the parallel of a face with a singular iso on an offset surface is not ported",
                    ));
                }
            } else if let Surface::Cone(tc) = the_surf.as_ref() {
                // Deliberate departure: a cone face moved past its apex. OCCT keeps the whole
                // (u, v) range on the moved cone, so the part beyond the apex lies on the other
                // nappe, turned inside out, and the shell stays open there. The face is cut at
                // the apex instead, and the edges beyond it shrink to the apex as a degenerated
                // edge, as OCCT does for a face that had one.
                let the_cone = tc.cone()?;
                let apex = the_cone.apex();
                let (_ua, vapex) = elslib::cone_parameters(
                    the_cone.position(),
                    the_cone.ref_radius(),
                    the_cone.semi_angle(),
                    &apex,
                );
                let tol_v = precision::confusion();
                if vf1 + tol_v < vapex && vapex < vf2 - tol_v {
                    // the side beyond the apex is where the moved normal opposes the face's
                    let um = 0.5 * (uf1 + uf2);
                    let flipped = |v: f64| -> Result<bool> {
                        let a = the_surf.d1(um, v)?;
                        let b = s.d1(um, v)?;
                        Ok(a.d1u.crossed(&a.d1v).dot(&b.d1u.crossed(&b.d1v)) < 0.0)
                    };
                    let below = flipped(0.5 * (vf1 + vapex))?;
                    let above = flipped(0.5 * (vapex + vf2))?;
                    if below == above {
                        return Err(Error::Construction(
                            "BRepOffset_Offset: a cone face moved across its apex on both sides",
                        ));
                    }
                    let beyond = |v: f64| {
                        if below {
                            v < vapex - tol_v
                        } else {
                            v > vapex + tol_v
                        }
                    };
                    // generatrices crossing the apex, by their end beyond it: that end goes to the apex
                    let mut crossing_ends: Vec<Shape> = Vec::new();
                    let mut explo = Explorer::find(face.as_shape(), ShapeEnum::Edge);
                    while explo.more() {
                        let e = Edge::from_shape_unchecked(explo.current().clone());
                        explo.next();
                        let (c2d, a, b, _) = bt::curve_on_surface(&e, face);
                        let c2d = c2d.ok_or(Error::Construction(
                            "BRepOffset_Offset: edge without pcurve",
                        ))?;
                        let vs = [
                            c2d.value(a)?.y(),
                            c2d.value(0.5 * (a + b))?.y(),
                            c2d.value(b)?.y(),
                        ];
                        let n = vs.iter().filter(|&&v| beyond(v)).count();
                        if n == 3 {
                            if vs.iter().any(|&v| (v - vs[0]).abs() > tol_v) {
                                return Err(Error::NotImplemented(
                                    "BRepOffset_Offset: a cone face moved past its apex beyond an edge that is not a parallel",
                                ));
                            }
                            collapsed.insert(ShapeKey(e.as_shape().clone()));
                        } else if n > 0
                            && !vs.iter().all(|&v| beyond(v) || (v - vapex).abs() <= tol_v)
                        {
                            let (p0, p1) = (c2d.value(a)?, c2d.value(b)?);
                            let pm = c2d.value(0.5 * (a + b))?;
                            if (p0.x() - p1.x()).abs() > tol_v
                                || (pm.x() - p0.x()).abs() > tol_v
                                || beyond(vs[1]) == beyond(vs[0]) && beyond(vs[1]) == beyond(vs[2])
                            {
                                return Err(Error::NotImplemented(
                                    "BRepOffset_Offset: a cone face moved past its apex across an edge that is not a generatrix",
                                ));
                            }
                            let (va, vb) = top_exp::vertices(&e, false);
                            crossing_ends
                                .push(if beyond(p0.y()) { va } else { vb }.as_shape().clone());
                        }
                    }
                    let mut collapsed_v: HashSet<ShapeKey> = HashSet::new();
                    let mut explo = Explorer::find(face.as_shape(), ShapeEnum::Edge);
                    while explo.more() {
                        let e = Edge::from_shape_unchecked(explo.current().clone());
                        explo.next();
                        if collapsed.contains(&ShapeKey(e.as_shape().clone())) {
                            let (va, vb) = top_exp::vertices(&e, false);
                            collapsed_v.insert(ShapeKey(va.as_shape().clone()));
                            collapsed_v.insert(ShapeKey(vb.as_shape().clone()));
                        }
                    }
                    if crossing_ends
                        .iter()
                        .any(|v| !collapsed_v.contains(&ShapeKey(v.clone())))
                    {
                        return Err(Error::NotImplemented(
                            "BRepOffset_Offset: a cone face moved past its apex along a generatrix that ends inside it",
                        ));
                    }
                    if !collapsed.is_empty() {
                        apex_pnt = Some(apex);
                        if below {
                            v_at_apex = Some(vapex);
                            min_apex = apex;
                        } else {
                            v_at_apex = Some(vapex);
                            max_apex = apex;
                        }
                        has_singularity = true;
                    }
                }
            }
        }

        // find the PCurves of the edges of <Faces>
        let bb = Builder;
        let my_face = bb.make_face_empty();
        let face_tol = bt::tolerance_face(face);
        if !is_transformed {
            bb.update_face(&my_face, Some(the_surf.clone()), &l, face_tol)?;
        } else {
            bb.update_face(
                &my_face,
                Some(the_surf.clone()),
                &Location::identity_loc(),
                face_tol,
            )?;
        }

        let mut map_ss: HashMap<ShapeKey, Shape> = HashMap::new();
        let cur_face = Face::from_shape_unchecked(face.as_shape().oriented(Orientation::Forward));
        let mut von_degen: HashSet<ShapeKey> = HashSet::new();
        let (_u1, _u2, mut v1, mut v2) = the_surf.bounds();
        if let Some(va) = v_at_apex {
            // the untrimmed moved cone; the ends at the apex take its parameter
            v1 = va;
            v2 = va;
        }

        let mut exp = Explorer::find(cur_face.as_shape(), ShapeEnum::Edge);
        while exp.more() {
            let e = Edge::from_shape_unchecked(exp.current().clone());
            let (vv1, vv2) = top_exp::vertices(&e, false);
            if has_singularity && bt::degenerated(&e) {
                von_degen.insert(ShapeKey(vv1.as_shape().clone()));
            }
            if collapsed.contains(&ShapeKey(e.as_shape().clone())) {
                von_degen.insert(ShapeKey(vv1.as_shape().clone()));
                von_degen.insert(ShapeKey(vv2.as_shape().clone()));
                exp.next();
                continue;
            }
            if let Some(oe) = created.get(&ShapeKey(e.as_shape().clone())) {
                let (ov1, ov2) = top_exp::vertices(&Edge::from_shape_unchecked(oe.clone()), false);
                map_ss
                    .entry(ShapeKey(vv1.as_shape().clone()))
                    .or_insert_with(|| ov1.as_shape().clone());
                map_ss
                    .entry(ShapeKey(vv2.as_shape().clone()))
                    .or_insert_with(|| ov2.as_shape().clone());
            }
            if let Some(c) = created.get(&ShapeKey(vv1.as_shape().clone())) {
                map_ss
                    .entry(ShapeKey(vv1.as_shape().clone()))
                    .or_insert_with(|| c.clone());
            }
            if let Some(c) = created.get(&ShapeKey(vv2.as_shape().clone())) {
                map_ss
                    .entry(ShapeKey(vv2.as_shape().clone()))
                    .or_insert_with(|| c.clone());
            }
            exp.next();
        }

        if !collapsed.is_empty() {
            for k in &von_degen {
                map_ss.remove(k);
            }
        }

        let mut expw = Explorer::find(cur_face.as_shape(), ShapeEnum::Wire);
        while expw.more() {
            let w = expw.current().clone();
            let ow = bb.make_wire();
            // the edges of this wire beyond the apex shrink to one degenerated edge (the pcurves
            // of the pieces, in one direction along the apex's parallel, joined)
            let mut merged_span: Option<(f64, f64, Orientation)> = None;
            if let (Some(va), Some(ap)) = (v_at_apex, apex_pnt) {
                let mut span: Option<(f64, f64, Orientation)> = None;
                let mut mergeable = true;
                let mut ex = Explorer::find(&w.oriented(Orientation::Forward), ShapeEnum::Edge);
                while ex.more() {
                    let e = Edge::from_shape_unchecked(ex.current().clone());
                    ex.next();
                    if !collapsed.contains(&ShapeKey(e.as_shape().clone())) {
                        continue;
                    }
                    let (c2d, a, b, _) = bt::curve_on_surface(&e, &cur_face);
                    let Some(c2d) = c2d else {
                        mergeable = false;
                        continue;
                    };
                    let (xa, xb) = (c2d.value(a)?.x(), c2d.value(b)?.x());
                    span = match span {
                        _ if xb <= xa => {
                            mergeable = false;
                            span
                        }
                        None => Some((xa, xb, e.orientation())),
                        Some((lo, hi, o)) => {
                            if o != e.orientation() {
                                mergeable = false;
                            }
                            Some((lo.min(xa), hi.max(xb), o))
                        }
                    };
                }
                if mergeable {
                    if let Some((lo, hi, o)) = span {
                        if hi - lo > precision::p_confusion() {
                            merged_span = Some((lo, hi, o));
                            let _ = (va, ap);
                        }
                    }
                }
            }
            let mut merged_edge: Option<Edge> = None;
            let mut expe = Explorer::find(&w.oriented(Orientation::Forward), ShapeEnum::Edge);
            while expe.more() {
                let e = Edge::from_shape_unchecked(expe.current().clone());
                let ek = ShapeKey(e.as_shape().clone());
                if let (Some((lo, hi, o)), true) = (merged_span, collapsed.contains(&ek)) {
                    if let Some(me) = &merged_edge {
                        map_ss.insert(ek, me.as_shape().clone());
                        expe.next();
                        continue;
                    }
                    let (vv1, _) = top_exp::vertices(&e, false);
                    let k1 = ShapeKey(vv1.as_shape().clone());
                    let ov = if let Some(v) = map_ss.get(&k1) {
                        v.clone()
                    } else {
                        let v = bb.make_vertex_empty();
                        bb.update_vertex(
                            &v,
                            &apex_pnt.unwrap_or(max_apex),
                            bt::tolerance_vertex(&vv1),
                        )?;
                        map_ss.insert(k1, v.as_shape().clone());
                        v.as_shape().clone()
                    };
                    let va = v_at_apex.unwrap_or(v2);
                    let me = bb.make_edge_empty();
                    bb.add(me.as_shape(), &ov.oriented(Orientation::Forward))?;
                    bb.add(me.as_shape(), &ov.oriented(Orientation::Reversed))?;
                    bb.degenerated(&me, true)?;
                    let c2d = line2d_through(&Pnt2d::new(lo, va), &Pnt2d::new(hi, va))?;
                    update_edge_pcurve(&me, &c2d, &my_face, bt::tolerance_edge(&e))?;
                    bb.range_face(&me, &my_face, 0.0, hi - lo)?;
                    map_ss.insert(ek, me.as_shape().clone());
                    bb.add(ow.as_shape(), &me.as_shape().oriented(o))?;
                    merged_edge = Some(me);
                    expe.next();
                    continue;
                }
                let (vv1, vv2) = top_exp::vertices(&e, false);
                let (k1, k2) = (
                    ShapeKey(vv1.as_shape().clone()),
                    ShapeKey(vv2.as_shape().clone()),
                );
                let (c2d, mut f, mut lp, _) = bt::curve_on_surface(&e, &cur_face);
                let mut c2d = c2d.ok_or(Error::Construction(
                    "BRepOffset_Offset: edge without pcurve",
                ))?;
                let e_tol = bt::tolerance_edge(&e);
                let oe: Edge;
                if map_ss.contains_key(&ek) && !von_degen.contains(&k1) && !von_degen.contains(&k2)
                {
                    // c'est un edge de couture
                    oe = Edge::from_shape_unchecked(map_ss[&ek].clone());
                    let er = Edge::from_shape_unchecked(e.as_shape().reversed());
                    let (c2d_1, f1, l1, _) = bt::curve_on_surface(&er, &cur_face);
                    let c2d_1 = c2d_1.ok_or(Error::Construction("seam without second pcurve"))?;
                    f = f1;
                    lp = l1;
                    if e.orientation() == Orientation::Forward {
                        update_edge_pcurves(&oe, &c2d, &c2d_1, &my_face, e_tol)?;
                    } else {
                        update_edge_pcurves(&oe, &c2d_1, &c2d, &my_face, e_tol)?;
                    }
                    bb.range(&oe, f, lp, false)?;
                } else {
                    let eforward =
                        Edge::from_shape_unchecked(e.as_shape().oriented(Orientation::Forward));
                    let mut p2d1 = c2d.value(bt::parameter_on_face(&vv1, &eforward, &cur_face)?)?;
                    let mut p2d2 = c2d.value(bt::parameter_on_face(&vv2, &eforward, &cur_face)?)?;
                    let (p1, vstart) = if von_degen.contains(&k1) {
                        if (p2d1.y() - vf1).abs() <= precision::confusion() {
                            (min_apex, v1)
                        } else {
                            (max_apex, v2)
                        }
                    } else {
                        let mut p = the_surf.value(p2d1.x(), p2d1.y())?;
                        if !l.is_identity() && !is_transformed {
                            p = p.transformed(l.transformation());
                        }
                        (p, p2d1.y())
                    };
                    let (p2, vend) = if von_degen.contains(&k2) {
                        if (p2d2.y() - vf1).abs() <= precision::confusion() {
                            (min_apex, v1)
                        } else {
                            (max_apex, v2)
                        }
                    } else {
                        let mut p = the_surf.value(p2d2.x(), p2d2.y())?;
                        if !l.is_identity() && !is_transformed {
                            p = p.transformed(l.transformation());
                        }
                        (p, p2d2.y())
                    };
                    let is_collapsed = collapsed.contains(&ek);
                    // E a-t-il une image dans la Map des Created ?
                    if let Some(c) = created.get(&ek).filter(|_| !is_collapsed) {
                        oe = Edge::from_shape_unchecked(c.clone());
                    } else if let Some(c) = map_ss.get(&ek) {
                        // seam edge
                        oe = Edge::from_shape_unchecked(c.clone());
                    } else {
                        oe = bb.make_edge_empty();
                        let ov1 = if let Some(v) = map_ss.get(&k1) {
                            v.clone()
                        } else {
                            let v = bb.make_vertex_empty();
                            bb.update_vertex(&v, &p1, bt::tolerance_vertex(&vv1))?;
                            map_ss.insert(k1.clone(), v.as_shape().clone());
                            v.as_shape().clone()
                        };
                        let ov2 = if let Some(v) = map_ss.get(&k2) {
                            v.clone()
                        } else {
                            let v = bb.make_vertex_empty();
                            bb.update_vertex(&v, &p2, bt::tolerance_vertex(&vv2))?;
                            map_ss.insert(k2.clone(), v.as_shape().clone());
                            v.as_shape().clone()
                        };
                        bb.add(oe.as_shape(), &ov1.oriented(vv1.orientation()))?;
                        bb.add(oe.as_shape(), &ov2.oriented(vv2.orientation()))?;
                        if bt::degenerated(&e) || is_collapsed {
                            bb.degenerated(&oe, true)?;
                        }
                    }
                    if von_degen.contains(&k1) || von_degen.contains(&k2) {
                        if von_degen.contains(&k1) {
                            p2d1 = Pnt2d::new(p2d1.x(), vstart);
                        }
                        if von_degen.contains(&k2) {
                            p2d2 = Pnt2d::new(p2d2.x(), vend);
                        }
                        c2d = line2d_through(&p2d1, &p2d2)?;
                        f = 0.0;
                        lp = p2d1.distance(&p2d2);
                        if map_ss.contains_key(&ek) {
                            // seam edge
                            let (c2d_1, _, _, _) = bt::curve_on_surface(&oe, &my_face);
                            let c2d_1 = c2d_1.ok_or(Error::Construction("seam without pcurve"))?;
                            if e.orientation() == Orientation::Forward {
                                update_edge_pcurves(&oe, &c2d, &c2d_1, &my_face, e_tol)?;
                            } else {
                                update_edge_pcurves(&oe, &c2d_1, &c2d, &my_face, e_tol)?;
                            }
                        } else {
                            update_edge_pcurve(&oe, &c2d, &my_face, e_tol)?;
                        }
                        bb.range_face(&oe, &my_face, f, lp)?;
                        if !bt::degenerated(&e) && !is_collapsed && the_surf.is_u_closed() {
                            let er = Edge::from_shape_unchecked(e.as_shape().reversed());
                            let (c2d_r, _, _, _) = bt::curve_on_surface(&er, &cur_face);
                            let c2d_r =
                                c2d_r.ok_or(Error::Construction("seam without second pcurve"))?;
                            let mut q1 =
                                c2d_r.value(bt::parameter_on_face(&vv1, &e, &cur_face)?)?;
                            let mut q2 =
                                c2d_r.value(bt::parameter_on_face(&vv2, &e, &cur_face)?)?;
                            if von_degen.contains(&k1) {
                                q1 = Pnt2d::new(q1.x(), vstart);
                            }
                            if von_degen.contains(&k2) {
                                q2 = Pnt2d::new(q2.x(), vend);
                            }
                            let c2d_1 = line2d_through(&q1, &q2)?;
                            if e.orientation() == Orientation::Forward {
                                update_edge_pcurves(&oe, &c2d, &c2d_1, &my_face, e_tol)?;
                            } else {
                                update_edge_pcurves(&oe, &c2d_1, &c2d, &my_face, e_tol)?;
                            }
                            if !collapsed.is_empty() {
                                // the seam's new pair of pcurves keeps the range from the
                                // generatrix's end to the apex (OCCT leaves the lines' infinite one)
                                bb.range_face(&oe, &my_face, f, lp)?;
                            }
                        }
                    } else {
                        update_edge_pcurve(&oe, &c2d, &my_face, e_tol)?;
                        bb.range(&oe, f, lp, false)?;
                    }
                    if !bt::degenerated(&oe) {
                        compute_curve3d(&oe, &c2d, &the_surf, &l, e_tol)?;
                    }
                    map_ss.insert(ek, oe.as_shape().clone());
                }
                bb.add(ow.as_shape(), &oe.as_shape().oriented(e.orientation()))?;
                expe.next();
            }
            bb.add(my_face.as_shape(), &ow.as_shape().oriented(w.orientation()))?;
            expw.next();
        }

        self.cut_images = if collapsed.is_empty() {
            None
        } else {
            // the degenerated edge stands as the image of the first edge it replaces only
            let mut m = HashMap::new();
            let mut given: HashSet<ShapeKey> = HashSet::new();
            let mut ex = Explorer::find(cur_face.as_shape(), ShapeEnum::Edge);
            while ex.more() {
                let e = ex.current().clone();
                ex.next();
                let k = ShapeKey(e.clone());
                let img = match map_ss.get(&k) {
                    Some(oe) if given.insert(ShapeKey(oe.clone())) => oe.oriented(e.orientation()),
                    Some(oe) if !collapsed.contains(&k) => oe.oriented(e.orientation()),
                    _ => Shape::default(),
                };
                m.entry(k).or_insert(img);
            }
            Some(m)
        };
        let mut my_face = my_face;
        my_face.set_orientation(face.orientation());
        occt_brepbuilder::tools::update(my_face.as_shape());
        self.my_face = my_face;
        Ok(())
    }

    /// `BRepOffset_Offset::Init(Path, Edge1, Edge2, Offset, FirstEdge, LastEdge, Polynomial, Tol,
    /// Conti)`.
    #[allow(clippy::too_many_arguments)]
    pub fn init_pipe(
        &mut self,
        path: &Edge,
        edge1: &Edge,
        edge2: &Edge,
        offset: f64,
        first_edge: Option<&Edge>,
        last_edge: Option<&Edge>,
        polynomial: bool,
        tol: f64,
    ) -> Result<()> {
        let mut c1_degenerated = false;
        let mut c2_degenerated = false;
        self.my_status = OffsetStatus::Good;
        self.my_shape = path.as_shape().clone();

        let (cp, cp_loc, f0, l0) = bt::curve(path);
        let cp = cp.ok_or(Error::Construction(
            "BRepOffset_Offset: path without 3D curve",
        ))?;
        let cp = trimmed_transformed(&cp, f0, l0, &cp_loc)?;
        let hcp = GeomAdaptorCurve::new(&cp)?;

        let (c1, loc1, f1, l1) = bt::curve(edge1);
        let Some(c1) = c1 else {
            return Err(Error::NotImplemented(
                "BRepOffset_Offset: a tube between offset edges without 3D curves (Adaptor3d_CurveOnSurface) is not ported",
            ));
        };
        let c1 = trimmed_transformed(&c1, f1, l1, &loc1)?;
        let hedge1 = GeomAdaptorCurve::new(&c1)?;
        if let Curve::Circle(ci) = basis_curve(&c1) {
            c1_degenerated = ci.radius() < precision::confusion();
        }
        let (c2, loc2, f2, l2) = bt::curve(edge2);
        let Some(c2) = c2 else {
            return Err(Error::NotImplemented(
                "BRepOffset_Offset: a tube between offset edges without 3D curves (Adaptor3d_CurveOnSurface) is not ported",
            ));
        };
        let c2 = trimmed_transformed(&c2, f2, l2, &loc2)?;
        let hedge2 = GeomAdaptorCurve::new(&c2)?;
        if let Curve::Circle(ci) = basis_curve(&c2) {
            c2_degenerated = ci.radius() < precision::confusion();
        }

        // Calcul du tuyau
        let mut pipe = Pipe::new(hcp, hedge1, hedge2, offset.abs());
        pipe.perform(tol, polynomial).map_err(|e| match e {
            occt_geomfill::Error::NotImplemented(m) => Error::NotImplemented(m),
            _ => Error::Construction("GeomFill_Pipe : Cannot make a surface"),
        })?;
        let error_pipe = pipe.error_on_surf();
        let s = pipe
            .surface()
            .ok_or(Error::Construction("GeomFill_Pipe : Cannot make a surface"))?
            .clone();
        let exch_uv = pipe.exchange_uv();
        let (f1s, l1s, f2s, l2s) = s.bounds();

        // Perform the face
        let path_tol = bt::tolerance_edge(path);
        let bb = Builder;
        let my_face = bb.make_face_empty();
        let id = Location::identity_loc();
        bb.update_face(&my_face, Some(s.clone()), &id, path_tol)?;

        // update de Edge1. (Rem : has already a 3d curve)
        let (pc, u1, u2) = if exch_uv {
            (line2d(Pnt2d::new(0.0, f2s), Dir2d::DX), f1s, l1s)
        } else {
            (line2d(Pnt2d::new(f1s, 0.0), Dir2d::DY), f2s, l2s)
        };
        if c1_degenerated {
            bb.update_edge_curve(edge1, None, &id, bt::tolerance_edge(edge1))?;
            bb.degenerated(edge1, true)?;
        }
        let mut the_tol = path_tol.max(bt::tolerance_edge(edge1) + error_pipe);
        update_edge_pcurve(edge1, &pc, &my_face, the_tol)?;
        bb.range_face(edge1, &my_face, u1, u2)?;
        same_range(edge1, 1.0e-5)?;
        // mise a sameparameter pour les KPart
        if error_pipe == 0.0 {
            the_tol = the_tol.max(tol);
            bb.same_parameter(edge1, false)?;
            same_parameter_edge(edge1, the_tol)?;
        }

        // Update de edge2. (Rem : has already a 3d curve)
        let (pc, u1, u2) = if exch_uv {
            (line2d(Pnt2d::new(0.0, l2s), Dir2d::DX), f1s, l1s)
        } else {
            (line2d(Pnt2d::new(l1s, 0.0), Dir2d::DY), f2s, l2s)
        };
        if c2_degenerated {
            bb.update_edge_curve(edge2, None, &id, bt::tolerance_edge(edge2))?;
            bb.degenerated(edge2, true)?;
        }
        let mut the_tol = path_tol.max(bt::tolerance_edge(edge2) + error_pipe);
        update_edge_pcurve(edge2, &pc, &my_face, the_tol)?;
        bb.same_range(edge2, false)?;
        bb.range_face(edge2, &my_face, u1, u2)?;
        same_range(edge2, 1.0e-5)?;
        if error_pipe == 0.0 {
            the_tol = the_tol.max(tol);
            bb.same_parameter(edge2, false)?;
            same_parameter_edge(edge2, the_tol)?;
        }

        // eval edge3
        let (p_f, p_l) = top_exp::vertices(path, false);
        let is_closed = p_f.is_same(&p_l);
        let (v1f, v1l) = top_exp::vertices(edge1, false);
        let (v2f, v2l) = top_exp::vertices(edge2, false);
        let start_degenerated = v1f.is_same(&v2f);
        let end_degenerated = v1l.is_same(&v2l);
        let mut e3rev = false;
        let mut e4rev = false;

        let new_edge = |a: &Vertex, b: &Vertex| -> Result<Edge> {
            let e = bb.make_edge_empty();
            bb.add(e.as_shape(), &a.as_shape().oriented(Orientation::Forward))?;
            bb.add(e.as_shape(), &b.as_shape().oriented(Orientation::Reversed))?;
            Ok(e)
        };
        let edge3 = match first_edge {
            None => new_edge(&v1f, &v2f)?,
            Some(fe) => {
                let mut e3 =
                    Edge::from_shape_unchecked(fe.as_shape().oriented(Orientation::Forward));
                let (vvf, _vvl) = top_exp::vertices(&e3, false);
                if !vvf.is_same(&v1f) && !vvf.is_same(&v2f) {
                    // On cree un autre edge, on appelle le Sewing apres.
                    new_edge(&v1f, &v2f)?
                } else {
                    if !vvf.is_same(&v1f) {
                        e3.reverse();
                        e3rev = true;
                    }
                    e3
                }
            }
        };
        let tol_app = precision::approximation();
        let edge4: Edge;
        if is_closed {
            edge4 = edge3.clone();
            let (mut ll1, mut ll2, mut u1, mut u2) = if exch_uv {
                // rem : si ExchUv, il faut reverser le Wire, donc l'edge Forward dans la face sera E4
                (
                    Line2d::from_pnt_dir(Pnt2d::new(l1s, 0.0), Dir2d::DY),
                    Line2d::from_pnt_dir(Pnt2d::new(f1s, 0.0), Dir2d::DY),
                    f2s,
                    l2s,
                )
            } else {
                (
                    Line2d::from_pnt_dir(Pnt2d::new(0.0, f2s), Dir2d::DX),
                    Line2d::from_pnt_dir(Pnt2d::new(0.0, l2s), Dir2d::DX),
                    f1s,
                    l1s,
                )
            };
            if e3rev {
                ll1.reverse();
                ll2.reverse();
                let u = -u1;
                u1 = -u2;
                u2 = u;
            }
            let (ll1, ll2): (HCurve2d, HCurve2d) =
                (Arc::new(Curve2d::Line(ll1)), Arc::new(Curve2d::Line(ll2)));
            update_edge_pcurves(&edge3, &ll1, &ll2, &my_face, path_tol)?;
            bb.range_face(&edge3, &my_face, u1, u2)?;
            if start_degenerated {
                bb.degenerated(&edge3, true)?;
            } else if first_edge.is_none() {
                // then the 3d curve has not been yet computed
                compute_curve3d(&edge3, &ll1, &s, &id, tol_app)?;
            }
        } else {
            let e4 = match last_edge {
                None => new_edge(&v1l, &v2l)?,
                Some(le) => {
                    let mut e4 =
                        Edge::from_shape_unchecked(le.as_shape().oriented(Orientation::Forward));
                    let (vvf, _vvl) = top_exp::vertices(&e4, false);
                    if !vvf.is_same(&v1l) && !vvf.is_same(&v2l) {
                        new_edge(&v1l, &v2l)?
                    } else {
                        if !vvf.is_same(&v1l) {
                            e4.reverse();
                            e4rev = true;
                        }
                        e4
                    }
                }
            };
            let (mut ll1, mut u1, mut u2) = if exch_uv {
                (
                    Line2d::from_pnt_dir(Pnt2d::new(f1s, 0.0), Dir2d::DY),
                    f2s,
                    l2s,
                )
            } else {
                (
                    Line2d::from_pnt_dir(Pnt2d::new(0.0, f2s), Dir2d::DX),
                    f1s,
                    l1s,
                )
            };
            if e3rev {
                ll1.reverse();
                let u = -u1;
                u1 = -u2;
                u2 = u;
            }
            let ll1: HCurve2d = Arc::new(Curve2d::Line(ll1));
            update_edge_pcurve(&edge3, &ll1, &my_face, path_tol)?;
            bb.range_face(&edge3, &my_face, u1, u2)?;
            if start_degenerated {
                bb.degenerated(&edge3, true)?;
            } else if first_edge.is_none() {
                compute_curve3d(&edge3, &ll1, &s, &id, tol_app)?;
            }

            let (mut ll2, mut u1, mut u2) = if exch_uv {
                (
                    Line2d::from_pnt_dir(Pnt2d::new(l1s, 0.0), Dir2d::DY),
                    f2s,
                    l2s,
                )
            } else {
                (
                    Line2d::from_pnt_dir(Pnt2d::new(0.0, l2s), Dir2d::DX),
                    f1s,
                    l1s,
                )
            };
            if e4rev {
                ll2.reverse();
                let u = -u1;
                u1 = -u2;
                u2 = u;
            }
            let ll2: HCurve2d = Arc::new(Curve2d::Line(ll2));
            update_edge_pcurve(&e4, &ll2, &my_face, path_tol)?;
            bb.range_face(&e4, &my_face, u1, u2)?;
            if end_degenerated {
                bb.degenerated(&e4, true)?;
            } else if last_edge.is_none() {
                compute_curve3d(&e4, &ll2, &s, &id, tol_app)?;
            }
            edge4 = e4;
        }

        // SameParameter ??
        if first_edge.is_some() && !start_degenerated {
            build_curve3d(&edge3, path_tol, Continuity::C1, 14, 0)?;
            bb.same_range(&edge3, false)?;
            bb.same_parameter(&edge3, false)?;
            same_parameter_edge(&edge3, tol)?;
        }
        if last_edge.is_some() && !end_degenerated {
            build_curve3d(&edge4, path_tol, Continuity::C1, 14, 0)?;
            bb.same_range(&edge4, false)?;
            bb.same_parameter(&edge4, false)?;
            same_parameter_edge(&edge4, tol)?;
        }

        let mut w = bb.make_wire();
        bb.add(
            w.as_shape(),
            &edge1.as_shape().oriented(Orientation::Reversed),
        )?;
        bb.add(
            w.as_shape(),
            &edge2.as_shape().oriented(Orientation::Forward),
        )?;
        bb.add(w.as_shape(), &edge4.as_shape().reversed())?;
        bb.add(w.as_shape(), edge3.as_shape())?;
        if exch_uv {
            w.reverse();
        }
        bb.add(my_face.as_shape(), w.as_shape())?;
        let mut my_face = my_face;
        if exch_uv {
            my_face.reverse();
        }
        occt_brepbuilder::tools::update(my_face.as_shape());
        if edge1.orientation() == Orientation::Reversed {
            my_face.reverse();
        }
        self.my_face = my_face;
        Ok(())
    }

    /// `BRepOffset_Offset::Init(Vertex, LEdge, Offset, Polynomial, TolApp, Conti)`: the sphere
    /// about `vertex` bounded by the tubes' edges `l_edge`.
    ///
    /// Departure: OCCT builds a wire of `l_edge` and fixes it (`ShapeFix_Shape`) only to take its
    /// centre of mass for the sphere's frame; the centre of mass of the edges is taken directly.
    pub fn init_vertex(&mut self, vertex: &Vertex, l_edge: &[Shape], offset: f64) -> Result<()> {
        self.my_status = OffsetStatus::Good;
        self.my_shape = vertex.as_shape().clone();
        let origin = bt::pnt(vertex);

        let bb = Builder;
        let comp = bb.make_compound();
        for e in l_edge {
            bb.add(comp.as_shape(), e)?;
        }
        let props =
            occt_gprop::brep_gprop::linear_properties(comp.as_shape(), false).map_err(|_| {
                Error::Construction("BRepOffset_Offset: linear properties of the tubes' edges")
            })?;
        let bary = props.centre_of_mass();
        let xdir = Dir::from_vec(Vec3::from_points(&bary, &origin))?;
        let farest = farest_corner(l_edge);
        // gce_MakePln(Origin, BaryCenter, FarestCorner)
        let n = Vec3::from_points(&origin, &bary).crossed(&Vec3::from_points(&origin, &farest));
        let vdir = Dir::from_vec(n)?;
        let axis = Ax3::new(origin, vdir, xdir)?;
        let s: HSurface = Arc::new(Surface::Sphere(SphericalSurface::new(axis, offset.abs())?));
        let tol = bt::tolerance_vertex(vertex);

        let my_face = bb.make_face_empty();
        bb.update_face(&my_face, Some(s.clone()), &Location::identity_loc(), tol)?;
        let w = bb.make_wire();
        for es in l_edge {
            let e = Edge::from_shape_unchecked(es.clone());
            let (mut c, mut loc, mut f, mut l) = bt::curve(&e);
            if c.is_none() {
                build_curve3d(&e, bt::tolerance_edge(&e), Continuity::C1, 14, 0)?;
                (c, loc, f, l) = bt::curve(&e);
            }
            let c = c.ok_or(Error::Construction(
                "BRepOffset_Offset: tube edge without 3D curve",
            ))?;
            let c = trimmed_transformed(&c, f, l, &loc)?;
            let pcurve = occt_projapprox::geom_proj_lib::curve2d(&c, &s)
                .map_err(|_| Error::Construction("GeomProjLib::Curve2d on the sphere"))?
                .ok_or(Error::Construction("GeomProjLib::Curve2d on the sphere"))?;
            let mut pcurve = (*pcurve).clone();
            // check if the first point of PCurve is in the canonical boundaries of the sphere,
            // else move it: U' = U + PI + 2kPI, V' = +/- PI + 2k'PI
            let p2d = pcurve.value(f)?;
            let mut is_to_adjust = false;
            if p2d.y() < -FRAC_PI_2 {
                is_to_adjust = true;
                pcurve.mirror_ax2d(&Ax2d::new(Pnt2d::new(0.0, -FRAC_PI_2), Dir2d::DX))?;
            } else if p2d.y() > FRAC_PI_2 {
                is_to_adjust = true;
                pcurve.mirror_ax2d(&Ax2d::new(Pnt2d::new(0.0, FRAC_PI_2), Dir2d::DX))?;
            }
            if is_to_adjust {
                let mut tr = Vec2d::new(PI, 0.0);
                if p2d.x() > PI {
                    tr.reverse();
                }
                pcurve.translate(&tr)?;
            }
            update_edge_pcurve(&e, &Arc::new(pcurve), &my_face, tol)?;
            bb.range_face(&e, &my_face, f, l)?;
            bb.add(w.as_shape(), e.as_shape())?;
        }
        let mut my_face = my_face;
        if offset < 0.0 {
            bb.add(
                my_face.as_shape(),
                &w.as_shape().oriented(Orientation::Reversed),
            )?;
            my_face.reverse();
        } else {
            bb.add(my_face.as_shape(), w.as_shape())?;
        }
        occt_brepbuilder::tools::update(my_face.as_shape());
        self.my_face = my_face;
        Ok(())
    }

    #[inline]
    pub fn initial_shape(&self) -> &Shape {
        &self.my_shape
    }

    #[inline]
    pub fn face(&self) -> &Face {
        &self.my_face
    }

    /// `BRepOffset_Offset::Generated(Shape)`: the edge of the offset face made from an edge (or,
    /// for a tube, from a vertex) of the initial shape; null if there is none.
    /// Deliberate departure: a face whose offset surface shrinks to nothing (a sphere moved to its
    /// center, a torus's tube to its center circle, a cylinder to its axis:
    /// `BRepOffset_Degenerated`). OCCT builds a face on a `Geom_OffsetSurface` of the degenerate
    /// surface, which `BRepOffset_MakeOffset` then leaves out but whose edges it keeps, and those
    /// edges are no curves the walls and the neighbouring faces can be built on. Here no face is
    /// built: each edge's image is what the move makes of it, a point (a degenerated edge at that
    /// point) or an edge on the collapse curve (a parallel of the torus on its center circle, a
    /// generatrix of the cylinder on its axis), with the parametrization of the edge, and edges
    /// or vertices with the same image share one image, so that the faces on either side of the
    /// collapsed face meet there.
    fn init_collapsed(&mut self, face: &Face, s: &HSurface, created: &CreatedMap) -> Result<()> {
        let bb = Builder;
        let not_ported = || {
            Error::NotImplemented("BRepOffset_Offset: a face collapsing onto a curve of this kind")
        };
        // where the move takes a point of the face
        let collapse = |p: &Pnt| -> Result<Pnt> {
            match s.as_ref() {
                Surface::Sphere(sp) => Ok(*sp.position().location()),
                Surface::Torus(t) => {
                    let ax = t.position();
                    let o = *ax.location();
                    let z = Vec3::from_dir(ax.direction());
                    let mut r = Vec3::from_points(&o, p);
                    r = r.subtracted(&z.multiplied(r.dot(&z)));
                    if r.magnitude() <= precision::confusion() {
                        return Err(not_ported());
                    }
                    Ok(o.translated(&r.normalized()?.multiplied(t.major_radius())))
                }
                Surface::Cylinder(c) => {
                    let ax = c.position();
                    let o = *ax.location();
                    let z = Vec3::from_dir(ax.direction());
                    Ok(o.translated(&z.multiplied(Vec3::from_points(&o, p).dot(&z))))
                }
                _ => Err(not_ported()),
            }
        };
        let tol = precision::confusion();
        let mut images: HashMap<ShapeKey, Shape> = HashMap::new();
        // image vertices known so far, to share coincident ones
        let mut known: Vec<(Pnt, Shape)> = Vec::new();
        let image_vertex = |v: &Vertex,
                            images: &mut HashMap<ShapeKey, Shape>,
                            known: &mut Vec<(Pnt, Shape)>|
         -> Result<Shape> {
            let k = ShapeKey(v.as_shape().clone());
            if let Some(iv) = images.get(&k) {
                return Ok(iv.clone());
            }
            let iv = if let Some(c) = created.get(&k) {
                c.clone()
            } else {
                let q = collapse(&bt::pnt(v))?;
                let tv = bt::tolerance_vertex(v).max(tol);
                match known.iter().find(|(p, _)| p.distance(&q) <= tv) {
                    Some((_, x)) => x.clone(),
                    None => bb.make_vertex(&q, tv).as_shape().clone(),
                }
            };
            let ivv = Vertex::from_shape_unchecked(iv.clone());
            known.push((bt::pnt(&ivv), iv.oriented(Orientation::Forward)));
            images.insert(k, iv.oriented(Orientation::Forward));
            Ok(iv.oriented(Orientation::Forward))
        };
        // the images the neighbours already made come first
        for es in explore_shapes(face.as_shape(), ShapeEnum::Edge) {
            if let Some(c) = created.get(&ShapeKey(es.clone())) {
                for vs in explore_shapes(c, ShapeEnum::Vertex) {
                    let v = Vertex::from_shape_unchecked(vs.clone());
                    known.push((bt::pnt(&v), vs.oriented(Orientation::Forward)));
                }
            }
        }
        // the images built here, to share: (first vertex, last vertex, middle point, edge)
        let mut built: Vec<(Shape, Shape, Pnt, Shape)> = Vec::new();
        for es in explore_shapes(
            &face.as_shape().oriented(Orientation::Forward),
            ShapeEnum::Edge,
        ) {
            let ek = ShapeKey(es.clone());
            if images.contains_key(&ek) {
                continue;
            }
            let e = Edge::from_shape_unchecked(es.clone());
            let ef = Edge::from_shape_unchecked(es.oriented(Orientation::Forward));
            let (vf, vl) = top_exp::vertices(&ef, false);
            let ivf = image_vertex(&vf, &mut images, &mut known)?;
            let ivl = image_vertex(&vl, &mut images, &mut known)?;
            if let Some(c) = created.get(&ek) {
                // a neighbour's image of this edge: shared with the edges of this face that
                // collapse onto the same curve
                let cf = Edge::from_shape_unchecked(c.oriented(Orientation::Forward));
                let (cv1, cv2) = top_exp::vertices(&cf, false);
                if let (Some(cc), cloc, a, b) = bt::curve(&cf) {
                    let mut m = cc.value(0.5 * (a + b))?;
                    if !cloc.is_identity() {
                        m = m.transformed(cloc.transformation());
                    }
                    let (cv1, cv2) = (cv1.as_shape().clone(), cv2.as_shape().clone());
                    built.push((cv1, cv2, m, cf.as_shape().clone()));
                }
                images.insert(ek, c.clone());
                continue;
            }
            let (c3d, loc, f, l) = bt::curve(&ef);
            let img: Shape = match c3d {
                None => {
                    // a degenerated edge: a point, and so its image
                    let oe = bb.make_edge_empty();
                    bb.add(oe.as_shape(), &ivf.oriented(Orientation::Forward))?;
                    bb.add(oe.as_shape(), &ivl.oriented(Orientation::Reversed))?;
                    bb.degenerated(&oe, true)?;
                    oe.as_shape().clone()
                }
                Some(c) => {
                    let c: HCurve = if loc.is_identity() {
                        c
                    } else {
                        Arc::new(c.transformed(loc.transformation())?)
                    };
                    let ts: Vec<f64> = (0..=4).map(|i| f + (l - f) * i as f64 / 4.0).collect();
                    let qs: Vec<Pnt> = ts
                        .iter()
                        .map(|t| c.value(*t).map_err(Error::from).and_then(|p| collapse(&p)))
                        .collect::<Result<_>>()?;
                    let te = bt::tolerance_edge(&e).max(tol);
                    if qs.iter().all(|q| q.distance(&qs[0]) <= te) {
                        let oe = bb.make_edge_empty();
                        bb.add(oe.as_shape(), &ivf.oriented(Orientation::Forward))?;
                        bb.add(oe.as_shape(), &ivl.oriented(Orientation::Reversed))?;
                        bb.degenerated(&oe, true)?;
                        oe.as_shape().clone()
                    } else {
                        // the collapse curve, parametrized as the edge
                        let ic: HCurve = match (s.as_ref(), c.as_ref()) {
                            (Surface::Torus(t), Curve::Circle(ci)) => {
                                let ax = t.position();
                                let pos = ci.position();
                                if !pos.axis().is_coaxial(ax.axis(), precision::angular(), te) {
                                    return Err(not_ported());
                                }
                                let a2 = occt_gp::Ax2::new(
                                    *ax.location(),
                                    *pos.direction(),
                                    *pos.x_direction(),
                                )?;
                                Arc::new(Curve::Circle(occt_geom::Circle::new(
                                    a2,
                                    t.major_radius(),
                                )?))
                            }
                            (Surface::Cylinder(_), Curve::Line(li)) => {
                                let p0 = collapse(li.position().location())?;
                                Arc::new(Curve::Line(occt_geom::Line::new(Ax1::new(
                                    p0,
                                    *li.position().direction(),
                                ))))
                            }
                            _ => return Err(not_ported()),
                        };
                        for (t, q) in ts.iter().zip(&qs) {
                            if ic.value(*t)?.distance(q) > te {
                                return Err(not_ported());
                            }
                        }
                        let mid = ic.value(0.5 * (f + l))?;
                        if let Some((_, _, _, x)) = built.iter().find(|(a, b, m, _)| {
                            a.is_same(&ivf) && b.is_same(&ivl) && m.distance(&mid) <= te
                        }) {
                            x.clone()
                        } else {
                            let oe = occt_brepbuilder::MakeEdge::curve_vertices_params(
                                &ic,
                                &Vertex::from_shape_unchecked(ivf.clone()),
                                &Vertex::from_shape_unchecked(ivl.clone()),
                                f,
                                l,
                            )?
                            .edge()?
                            .as_shape()
                            .clone();
                            built.push((ivf.clone(), ivl.clone(), mid, oe.clone()));
                            oe
                        }
                    }
                }
            };
            images.insert(ek, img.oriented(e.orientation()));
        }
        self.my_shape = face.as_shape().clone();
        self.my_face = Face::default();
        self.cut_images = Some(images);
        Ok(())
    }

    pub fn generated(&self, shape: &Shape) -> Shape {
        if self.my_face.as_shape().is_null() {
            // a face whose offset collapsed (init_collapsed): its edges' and vertices' images
            return self
                .cut_images
                .as_ref()
                .and_then(|m| m.get(&ShapeKey(shape.clone())).cloned())
                .unwrap_or_default();
        }
        if let Some(m) = &self.cut_images {
            if shape.shape_type() == ShapeEnum::Edge {
                let img = m.get(&ShapeKey(shape.clone())).cloned().unwrap_or_default();
                return if self.my_shape.orientation() == Orientation::Reversed && !img.is_null() {
                    img.reversed()
                } else {
                    img
                };
            }
        }
        match self.my_shape.shape_type() {
            ShapeEnum::Face => {
                let mut exp = Explorer::find(
                    &self.my_shape.oriented(Orientation::Forward),
                    ShapeEnum::Edge,
                );
                let mut expo = Explorer::find(
                    &self.my_face.as_shape().oriented(Orientation::Forward),
                    ShapeEnum::Edge,
                );
                while exp.more() && expo.more() {
                    if shape.is_same(exp.current()) {
                        return if self.my_shape.orientation() == Orientation::Reversed {
                            expo.current().reversed()
                        } else {
                            expo.current().clone()
                        };
                    }
                    exp.next();
                    expo.next();
                }
                Shape::default()
            }
            ShapeEnum::Edge => {
                // have generate a pipe
                let (_v1, v2) =
                    top_exp::vertices(&Edge::from_shape_unchecked(self.my_shape.clone()), false);
                let expf = Explorer::find(
                    &self.my_face.as_shape().oriented(Orientation::Forward),
                    ShapeEnum::Wire,
                );
                if !expf.more() {
                    return Shape::default();
                }
                let wire = expf.current().clone();
                let mut expo =
                    Explorer::find(&wire.oriented(Orientation::Forward), ShapeEnum::Edge);
                expo.next();
                expo.next();
                if !v2.is_same(shape) {
                    expo.next();
                }
                if !expo.more() {
                    return Shape::default();
                }
                let mut a = if wire.orientation() == Orientation::Reversed {
                    expo.current().reversed()
                } else {
                    expo.current().clone()
                };
                if self.my_face.orientation() == Orientation::Reversed {
                    a.reverse();
                }
                a
            }
            _ => Shape::default(),
        }
    }

    #[inline]
    pub fn status(&self) -> OffsetStatus {
        self.my_status
    }
}

fn bnd_err(_: occt_bnd::Error) -> Error {
    Error::Construction("BRepTools::UVBounds")
}

/// `GetFarestCorner(Wire)`: of the vertices, the first of the farthest pair.
fn farest_corner(l_edge: &[Shape]) -> Pnt {
    let mut verts: Vec<Vertex> = Vec::new();
    for e in l_edge {
        let mut ex = Explorer::find(e, ShapeEnum::Vertex);
        while ex.more() {
            let v = Vertex::from_shape_unchecked(ex.current().clone());
            if !verts.iter().any(|x| x.is_same(&v)) {
                verts.push(v);
            }
            ex.next();
        }
    }
    let mut max_dist = 0.0;
    let mut the_point = occt_gp::gp::ORIGIN;
    for a in &verts {
        for b in &verts {
            let (p1, p2) = (bt::pnt(a), bt::pnt(b));
            let d = p1.square_distance(&p2);
            if d > max_dist {
                max_dist = d;
                the_point = p1;
            }
        }
    }
    the_point
}

/// `new Geom_TrimmedCurve(C, f, l)` transformed by `loc`.
fn trimmed_transformed(c: &HCurve, f: f64, l: f64, loc: &Location) -> Result<HCurve> {
    let mut t = Curve::Trimmed(TrimmedCurve::with_defaults(c.clone(), f, l)?);
    if !loc.is_identity() {
        t = t.transformed(loc.transformation())?;
    }
    Ok(Arc::new(t))
}

fn basis_curve(c: &HCurve) -> &Curve {
    match c.as_ref() {
        Curve::Trimmed(t) => basis_curve(t.basis_curve()),
        other => other,
    }
}

fn line2d(p: Pnt2d, d: Dir2d) -> HCurve2d {
    Arc::new(Curve2d::Line(Line2d::from_pnt_dir(p, d)))
}

/// `new Geom2d_Line(P1, gp_Vec2d(P1, P2))`.
fn line2d_through(p1: &Pnt2d, p2: &Pnt2d) -> Result<HCurve2d> {
    let d = Dir2d::from_vec(&Vec2d::from_points(p1, p2))?;
    Ok(line2d(*p1, d))
}

/// `UpdateEdge(E, C2d, F, Tol)`: the pcurve without its trimming.
pub(crate) fn update_edge_pcurve(e: &Edge, c: &HCurve2d, f: &Face, tol: f64) -> Result<()> {
    let nc = match c.as_ref() {
        Curve2d::Trimmed(t) => t.basis_curve().clone(),
        _ => c.clone(),
    };
    Builder.update_edge_pcurve_face(e, Some(nc), f, tol)?;
    Ok(())
}

/// `UpdateEdge(E, C1, C2, F, Tol)`: the seam's two pcurves without their trimming.
pub(crate) fn update_edge_pcurves(
    e: &Edge,
    c1: &HCurve2d,
    c2: &HCurve2d,
    f: &Face,
    tol: f64,
) -> Result<()> {
    let strip = |c: &HCurve2d| match c.as_ref() {
        Curve2d::Trimmed(t) => t.basis_curve().clone(),
        _ => c.clone(),
    };
    Builder.update_edge_pcurves_face(e, Some(strip(c1)), Some(strip(c2)), f, tol)?;
    Ok(())
}

/// `UpdateEdge(E, C, L, Tol)`: the 3D curve without its trimming.
fn update_edge_curve3d(e: &Edge, c: Curve, l: &Location, tol: f64) -> Result<()> {
    let nc: HCurve = match c {
        Curve::Trimmed(t) => t.basis_curve().clone(),
        other => Arc::new(other),
    };
    Builder.update_edge_curve(e, Some(nc), l, tol)?;
    Ok(())
}

/// `ComputeCurve3d`: the 3D curve of an iso on an analytic surface (or of any curve on a plane);
/// other curves get theirs from `BRepLib::BuildCurves3d` at the end of `MakeShells`.
fn compute_curve3d(
    edge: &Edge,
    curve: &HCurve2d,
    surf: &HSurface,
    loc: &Location,
    tol: f64,
) -> Result<()> {
    let stype = match surf.as_ref() {
        Surface::RectangularTrimmed(rt) => rt.basis_surface().clone(),
        _ => surf.clone(),
    };
    let lin2d = match curve.as_ref() {
        Curve2d::Line(l) => Some(l.lin2d()),
        Curve2d::Trimmed(t) => match t.basis_curve().as_ref() {
            Curve2d::Line(l) => Some(l.lin2d()),
            _ => None,
        },
        _ => None,
    };
    let bb = Builder;
    if let Surface::Plane(pl) = stype.as_ref() {
        // Cas Plan: GeomAPI::To3d
        let c3d = occt_approx2::geomlib::tools::to3d(&pl.position().ax2()?, curve.as_ref())
            .map_err(|_| Error::Construction("GeomAPI::To3d"))?;
        update_edge_curve3d(edge, c3d, loc, tol)?;
        return Ok(());
    }
    let Some(lin) = lin2d else {
        return Ok(());
    };
    let d = *lin.direction();
    let p = *lin.location();
    let ang = precision::angular();
    if d.is_parallel(&Dir2d::DX, ang) {
        // Iso V.
        let circ = match stype.as_ref() {
            Surface::Sphere(sph) => {
                if (p.y().abs() - FRAC_PI_2).abs() < precision::p_confusion() {
                    bb.degenerated(edge, true)?;
                    return Ok(());
                }
                Some((
                    elslib::sphere_v_iso(sph.position(), sph.radius(), p.y()),
                    *sph.position(),
                ))
            }
            Surface::Cylinder(cyl) => Some((
                elslib::cylinder_v_iso(cyl.position(), cyl.radius(), p.y()),
                *cyl.position(),
            )),
            Surface::Cone(co) => Some((
                elslib::cone_v_iso(co.position(), co.ref_radius(), co.semi_angle(), p.y()),
                *co.position(),
            )),
            Surface::Torus(to) => Some((
                elslib::torus_v_iso(to.position(), to.major_radius(), to.minor_radius(), p.y()),
                *to.position(),
            )),
            _ => None,
        };
        if let Some((ci, axis)) = circ {
            let drev = axis.x_direction().crossed(axis.y_direction())?;
            let ci = ci.rotated(&Ax1::new(*axis.location(), drev), p.x());
            let mut circle = Circle::from_circ(&ci);
            if d.is_opposite(&Dir2d::DX, ang) {
                circle.reverse();
            }
            update_edge_curve3d(edge, Curve::Circle(circle), loc, tol)?;
        }
    } else if d.is_parallel(&Dir2d::DY, ang) {
        // Iso U.
        match stype.as_ref() {
            Surface::Sphere(sph) => {
                let axis = *sph.position();
                // calculate iso 0.
                let ci = elslib::sphere_u_iso(&axis, sph.radius(), 0.0);
                // set to sameparameter (rotation of circle - offset of Y)
                let drev = axis.x_direction().crossed(axis.direction())?;
                let ci = ci.rotated(&Ax1::new(*axis.location(), drev), p.y());
                // transformation en iso U ( = P.X())
                let drev = axis.x_direction().crossed(axis.y_direction())?;
                let ci = ci.rotated(&Ax1::new(*axis.location(), drev), p.x());
                let mut circle = Circle::from_circ(&ci);
                if d.is_opposite(&Dir2d::DY, ang) {
                    circle.reverse();
                }
                update_edge_curve3d(edge, Curve::Circle(circle), loc, tol)?;
            }
            Surface::Cylinder(cyl) => {
                let l = elslib::cylinder_u_iso(cyl.position(), cyl.radius(), p.x());
                let tr = Vec3::from_dir(l.direction()).multiplied(p.y());
                let mut line = Line::from_lin(&l.translated(&tr));
                if d.is_opposite(&Dir2d::DY, ang) {
                    line.reverse();
                }
                update_edge_curve3d(edge, Curve::Line(line), loc, tol)?;
            }
            Surface::Cone(co) => {
                let l = elslib::cone_u_iso(co.position(), co.ref_radius(), co.semi_angle(), p.x());
                let tr = Vec3::from_dir(l.direction()).multiplied(p.y());
                let mut line = Line::from_lin(&l.translated(&tr));
                if d.is_opposite(&Dir2d::DY, ang) {
                    line.reverse();
                }
                update_edge_curve3d(edge, Curve::Line(line), loc, tol)?;
            }
            Surface::Torus(to) => {
                let ci =
                    elslib::torus_u_iso(to.position(), to.major_radius(), to.minor_radius(), p.x());
                let ci = ci.rotated(ci.axis(), p.y());
                let mut circle = Circle::from_circ(&ci);
                if d.is_opposite(&Dir2d::DY, ang) {
                    circle.reverse();
                }
                update_edge_curve3d(edge, Curve::Circle(circle), loc, tol)?;
            }
            _ => {}
        }
    }
    Ok(())
}

/// Whether the offset of `face` by `offset` shrinks its surface to nothing
/// (`BRepOffset_Degenerated`: a sphere to its center, a torus's tube to its center circle, a
/// cylinder to its axis), the case `Offset::init_collapsed` builds.
pub(crate) fn collapses(face: &Face, offset: f64) -> bool {
    let (Some(s0), _) = bt::surface(face) else {
        return false;
    };
    let s: HSurface = match s0.as_ref() {
        Surface::RectangularTrimmed(rt) => rt.basis_surface().clone(),
        _ => s0.clone(),
    };
    if !matches!(
        s.as_ref(),
        Surface::Sphere(_) | Surface::Torus(_) | Surface::Cylinder(_)
    ) {
        return false;
    }
    let d = if face.orientation() == Orientation::Reversed {
        -offset
    } else {
        offset
    };
    matches!(
        brep_offset::surface(&s, d, false),
        Ok((_, OffsetStatus::Degenerated))
    )
}

/// The distinct subshapes of `s` of type `t`, in exploration order.
fn explore_shapes(s: &Shape, t: ShapeEnum) -> Vec<Shape> {
    let mut seen = HashSet::new();
    let mut out = Vec::new();
    let mut ex = Explorer::find(s, t);
    while ex.more() {
        if seen.insert(ShapeKey(ex.current().clone())) {
            out.push(ex.current().clone());
        }
        ex.next();
    }
    out
}
