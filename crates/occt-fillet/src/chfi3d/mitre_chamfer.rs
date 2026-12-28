// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Chamfers whose corners are mitred: `MakeChamfer::set_mitre(true)`. OCCT 8.0.2 has no such
//! option. Its `ChFi3d_ChBuilder` closes a corner where three or more chamfers meet with a corner
//! face, and gives up where four do. Here each chamfer runs on until it meets its neighbours: near
//! a corner the solid is cut by every chamfer plane there, so the chamfer faces meet edge to edge
//! (and in a point where they all do, as at an octahedron's corner).
//!
//! The construction is exact for planar faces. A chamfer's plane passes through the two lines on
//! its faces at the chamfer's distances from the edge, measured in each face square to the edge.
//! The material it takes is the solid beyond that plane, inside the wedge of the edge's two faces.
//! Along the edge that wedge is a triangular prism. At each of the edge's ends the prism is carried
//! on only as far as the solid can reach inside the wedge: the faces at that corner bound it. All
//! of the prisms are then cut from the solid at once. That is the set {solid} ∩ (every chamfer's
//! half-space) wherever the chamfers' zones meet, and each chamfer alone elsewhere.
//!
//! Refused, with a reason: a face at an edge or at one of its corners that is not planar, a
//! concave edge or corner, a curved edge, and a variable chamfer.

use occt_blend::chfids::ChamfMethod;
use occt_bop::Cut;
use occt_geom::{GeomCurve, Surface};
use occt_gp::{Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as brep_tool;
use occt_topo::top_exp;
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{
    Explorer, Face, IndexedDataMapOfShapeListOfShape, Orientation, Shape, ShapeEnum, Vertex,
};

use crate::chfi3d::solid_builder::{build_without_placements, ChamferEdgeSpec, FilletHistory};
use crate::error::{Error, Result};

/// A planar face's outward normal and a point on it.
fn planar_face_normal(face: &Face, vol_sign: f64) -> Option<(Pnt, Vec3)> {
    let (Some(hs), loc) = brep_tool::surface(face) else {
        return None;
    };
    let hs = if loc.is_identity() {
        hs
    } else {
        std::sync::Arc::new(hs.transformed(loc.transformation()).ok()?)
    };
    let Surface::Plane(pl) = hs.as_ref() else {
        return None;
    };
    let pos = pl.position();
    // The plane's own normal is X × Y, which is against the axis on a left-handed frame.
    let handed = if pos.direct() { 1.0 } else { -1.0 };
    let ori = if face.as_shape().orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    Some((
        *pos.location(),
        Vec3::from_dir(pos.direction()).scaled(handed * ori * vol_sign),
    ))
}

/// The chamfer's distances on `(f1, f2)` from its spec, `theta` the faces' interior angle.
fn chamfer_distances(sp: &ChamferEdgeSpec, f1: &Face, f2: &Face, theta: f64) -> Result<(f64, f64)> {
    if !sp.d1.is_finite() || sp.d1 <= 1e-9 {
        return Err(Error::Domain("chamfer distance must be positive"));
    }
    let other = match sp.method {
        ChamfMethod::Sym => sp.d1,
        ChamfMethod::TwoDist => {
            if !sp.d2.is_finite() || sp.d2 <= 1e-9 {
                return Err(Error::Domain("chamfer second distance must be positive"));
            }
            sp.d2
        }
        ChamfMethod::DistAngle => {
            let a = sp.angle;
            if !a.is_finite() || a <= 1e-6 || theta + a >= std::f64::consts::PI - 1e-6 {
                return Err(Error::Domain(
                    "chamfer angle out of range for dihedral angle",
                ));
            }
            sp.d1 * occt_libm::sin(a) / occt_libm::sin(theta + a)
        }
    };
    // `d1` is on the reference face, the edge's first face when none is named.
    match &sp.ref_face {
        Some(rf) if rf.as_shape().is_same(f2.as_shape()) => Ok((other, sp.d1)),
        Some(rf) if !rf.as_shape().is_same(f1.as_shape()) => Err(Error::Domain(
            "the chamfer's reference face is not a face of its edge",
        )),
        _ => Ok((sp.d1, other)),
    }
}

/// How far past the corner `v` (along `u`, out of the edge) the solid reaches inside the chamfer's
/// triangle `{0, a, b}` (offsets from the edge, square to it): the faces at `v` other than the
/// edge's own bound it. `None` when the corner is not convex or not planar.
fn reach_past_corner(
    v: &Vertex,
    vf: &IndexedDataMapOfShapeListOfShape,
    ve: &IndexedDataMapOfShapeListOfShape,
    current: &Shape,
    vol_sign: f64,
    u: &Vec3,
    tri: [Vec3; 3],
) -> Result<f64> {
    let iv = vf.find_index(v.as_shape());
    if iv == 0 {
        return Err(Error::Construction(
            "a chamfered edge's corner has no faces",
        ));
    }
    // Every edge at the corner convex: no face at the corner turns back into the wedge.
    for e_sh in ve.find_from_index(ve.find_index(v.as_shape())) {
        let Ok(e) = to_edge(e_sh) else { continue };
        if brep_tool::degenerated(&e) {
            continue;
        }
        if !edge_is_convex(current, &e, vol_sign)? {
            return Err(Error::NotImplemented(
                "a mitred chamfer needs convex corners: an edge at a chamfered edge's corner is concave",
            ));
        }
    }
    let mut reach = f64::INFINITY;
    for f_sh in vf.find_from_index(iv) {
        let Ok(f) = to_face(f_sh) else { continue };
        let Some((_, n)) = planar_face_normal(&f, vol_sign) else {
            return Err(Error::NotImplemented(
                "a mitred chamfer needs planar faces at its corners: a face there is curved",
            ));
        };
        let along = n.dot(u);
        if along <= 1e-12 {
            continue;
        }
        // The solid keeps behind each face: n·(x − v) ≤ 0, x = v + t·u + q with q in the triangle.
        let back = tri
            .iter()
            .map(|q| -n.dot(q))
            .fold(f64::NEG_INFINITY, f64::max);
        reach = reach.min(back / along);
    }
    if !reach.is_finite() {
        return Err(Error::NotImplemented(
            "a mitred chamfer's corner does not close: no face there bounds the chamfer",
        ));
    }
    Ok(reach.max(0.0))
}

/// Whether the edge between two planar faces is convex, from their outward normals.
fn edge_is_convex(current: &Shape, e: &occt_topo::Edge, vol_sign: f64) -> Result<bool> {
    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(current, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let faces = ef.find_from_index(ef.find_index(e.as_shape()));
    if faces.len() != 2 {
        return Ok(false);
    }
    let (Ok(f1), Ok(f2)) = (to_face(&faces[0]), to_face(&faces[1])) else {
        return Ok(false);
    };
    let (Some((_, n1)), Some(_)) = (
        planar_face_normal(&f1, vol_sign),
        planar_face_normal(&f2, vol_sign),
    ) else {
        return Err(Error::NotImplemented(
            "a mitred chamfer needs planar faces at its corners: a face there is curved",
        ));
    };
    // Convex when face 2 runs away from the edge behind face 1's plane.
    let (_, m, into2) = inward_in_face(&f2, e, vol_sign)?;
    let _ = m;
    Ok(n1.dot(&into2) < -1e-9)
}

/// The edge's tangent at its middle, the middle, and the direction from there into `face`
/// square to the edge. The face's boundary runs counterclockwise about its outward normal, so the
/// face lies to the left of its edges: inward is `n × t` with `t` the edge as the face uses it.
fn inward_in_face(face: &Face, e: &occt_topo::Edge, vol_sign: f64) -> Result<(Vec3, Pnt, Vec3)> {
    let Some((_, n)) = planar_face_normal(face, vol_sign) else {
        return Err(Error::NotImplemented(
            "a mitred chamfer needs planar faces at its corners: a face there is curved",
        ));
    };
    let mut ori = None;
    let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        if ex.current().is_same(e.as_shape()) {
            ori = Some(ex.current().orientation());
            break;
        }
        ex.next();
    }
    let Some(ori) = ori else {
        return Err(Error::Construction("an edge is not on its face"));
    };
    let (Some(c), a, b) = brep_tool::curve_transformed(e)? else {
        return Err(Error::Construction("an edge has no curve"));
    };
    let d = c.d1(0.5 * (a + b))?;
    let mut t =
        d.d1.normalized()
            .map_err(|_| Error::Construction("a degenerate edge"))?;
    if ori == Orientation::Reversed {
        t = t.reversed();
    }
    // `n` carries `vol_sign`; the boundary's turning follows the face's own normal.
    let inward = n.scaled(vol_sign).crossed(&t).scaled(vol_sign);
    let inward = inward
        .normalized()
        .map_err(|_| Error::Construction("a degenerate edge"))?;
    Ok((t, d.p, inward))
}

/// A planar face through the corners `pts`, in order.
fn polygon_face(pts: &[Pnt]) -> Result<Face> {
    let edges: Vec<occt_topo::Edge> = (0..pts.len())
        .map(|i| {
            occt_brepbuilder::MakeEdge::from_points(&pts[i], &pts[(i + 1) % pts.len()])
                .and_then(|m| m.edge().cloned())
                .map_err(|e| Error::Message(e.to_string()))
        })
        .collect::<Result<_>>()?;
    let wire = occt_brepbuilder::MakeWire::from_edges(&edges)
        .and_then(|m| m.wire().cloned())
        .map_err(|e| Error::Message(e.to_string()))?;
    let n = Vec3::from_points(&pts[0], &pts[1]).crossed(&Vec3::from_points(&pts[0], &pts[2]));
    let axes = occt_gp::Ax3::from_pnt_dir(pts[0], occt_gp::Dir::from_vec(n)?);
    let pl: occt_geom::HSurface = std::sync::Arc::new(Surface::Plane(occt_geom::Plane::new(axes)));
    occt_brepbuilder::MakeFace::surface_wire(&pl, &wire, true)
        .and_then(|m| m.face_result().cloned())
        .map_err(|e| Error::Message(e.to_string()))
}

/// Builds the mitred chamfers of `specs` on `input`.
pub(crate) fn build_mitred_chamfer(
    input: &Shape,
    specs: &[ChamferEdgeSpec],
) -> Result<(Shape, FilletHistory)> {
    build_without_placements(input, specs, mitred_chamfer)
}

fn mitred_chamfer(input: &Shape, specs: &[ChamferEdgeSpec]) -> Result<(Shape, FilletHistory)> {
    if specs.iter().any(|sp| sp.law.is_some()) {
        return Err(Error::NotImplemented(
            "a mitred chamfer of varying distance",
        ));
    }
    let vol = brep_gprop::volume_properties(input, false, false)
        .map_err(|e| Error::Message(e.to_string()))?
        .mass();
    let vol_sign = if vol >= 0.0 { 1.0 } else { -1.0 };

    let mut ef = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
    let mut vf = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Vertex, ShapeEnum::Face, &mut vf);
    let mut ve = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(input, ShapeEnum::Vertex, ShapeEnum::Edge, &mut ve);

    let mut tools = Vec::with_capacity(specs.len());
    let mut planes = Vec::with_capacity(specs.len());
    for sp in specs {
        let ie = ef.find_index(sp.edge.as_shape());
        if ie == 0 {
            return Err(Error::NoSuchObject(
                "a chamfered edge is not an edge of the solid",
            ));
        }
        let faces = ef.find_from_index(ie);
        if faces.len() != 2 {
            return Err(Error::Construction(
                "a chamfered edge does not join two faces",
            ));
        }
        let (f1, f2) = (to_face(&faces[0])?, to_face(&faces[1])?);
        let (Some((_, n1)), Some((_, n2))) = (
            planar_face_normal(&f1, vol_sign),
            planar_face_normal(&f2, vol_sign),
        ) else {
            return Err(Error::NotImplemented(
                "a mitred chamfer needs planar faces: a chamfered edge's face is curved",
            ));
        };
        let (v0, v1) = top_exp::vertices(&sp.edge, false);
        let (p0, p1) = (brep_tool::pnt(&v0), brep_tool::pnt(&v1));
        let (Some(c), a, b) = brep_tool::curve_transformed(&sp.edge)? else {
            return Err(Error::Construction("a chamfered edge has no curve"));
        };
        let mid = c.value(0.5 * (a + b))?;
        let chord = Vec3::from_points(&p0, &p1);
        let len = chord.magnitude();
        let u = chord
            .normalized()
            .map_err(|_| Error::Construction("a chamfered edge is degenerate"))?;
        if Vec3::from_points(&p0, &mid).crossed(&u).magnitude() > 1e-7 * len.max(1.0) {
            return Err(Error::NotImplemented("a mitred chamfer of a curved edge"));
        }
        // Directions in each face, square to the edge, away from it.
        let (_, _, w1) = inward_in_face(&f1, &sp.edge, vol_sign)?;
        let (_, _, w2) = inward_in_face(&f2, &sp.edge, vol_sign)?;
        if n1.dot(&w2) > -1e-9 {
            return Err(Error::NotImplemented("a mitred chamfer of a concave edge"));
        }
        let theta = std::f64::consts::PI - n1.dot(&n2).clamp(-1.0, 1.0).acos();
        let (d1, d2) = chamfer_distances(sp, &f1, &f2, theta)?;
        let (a1, a2) = (w1.scaled(d1), w2.scaled(d2));
        let tri = [Vec3::new(0.0, 0.0, 0.0), a1, a2];

        let back0 = reach_past_corner(&v0, &vf, &ve, input, vol_sign, &u.reversed(), tri)?;
        let back1 = reach_past_corner(&v1, &vf, &ve, input, vol_sign, &u, tri)?;
        let pad = 0.25 * d1.max(d2);
        let (e0, e1) = (back0 + pad, back1 + pad);

        // The prism's section: the chamfer's two lines and, padded outside both faces, the edge.
        let start = p0.translated(&u.scaled(-e0));
        let c1 = start.translated(&a1);
        let c2 = start.translated(&a2);
        let q1 = c1.translated(&n1.scaled(pad));
        let q2 = c2.translated(&n2.scaled(pad));
        let tip = start.translated(&n1.added(&n2).scaled(pad));
        let section = polygon_face(&[c1, c2, q2, tip, q1])?;
        let prism = MakePrism::new(section.as_shape(), &u.scaled(len + e0 + e1), true, true)
            .map_err(|e| Error::Message(e.to_string()))?;
        tools.push(prism.shape.clone());
        let pc = p0.translated(&a1);
        let nc = a2.subtracted(&a1).crossed(&u).normalized()?;
        let nc = if nc.dot(&n1.added(&n2)) < 0.0 {
            nc.reversed()
        } else {
            nc
        };
        planes.push((sp.edge.as_shape().clone(), pc, nc));
    }

    let mut current = input.clone();
    for t in tools {
        let bop = Cut::new(current, t);
        if !bop.is_done() || bop.has_errors() || bop.shape().is_null() {
            return Err(Error::NotDone("the cut of a mitred chamfer failed"));
        }
        current = bop.shape().clone();
    }
    let mut ex = Explorer::find(&current, ShapeEnum::Solid);
    if !ex.more() {
        return Err(Error::NotDone("the mitred chamfers left no solid"));
    }
    let solid = ex.current().clone();
    ex.next();
    if ex.more() {
        return Err(Error::NotDone("the mitred chamfers split the solid"));
    }

    // Each chamfer generated the faces of the result in its plane.
    let mut hist = FilletHistory::default();
    let mut fx = Explorer::find(&solid, ShapeEnum::Face);
    while fx.more() {
        let f_sh = fx.current().clone();
        fx.next();
        let Ok(f) = to_face(&f_sh) else { continue };
        let Some((p, n)) = planar_face_normal(&f, vol_sign) else {
            continue;
        };
        for (e, pc, nc) in &planes {
            if n.dot(nc) > 1.0 - 1e-9 && Vec3::from_points(pc, &p).dot(nc).abs() < 1e-7 {
                hist.record_generated(e, f_sh.clone());
            }
        }
    }
    Ok((solid, hist))
}
