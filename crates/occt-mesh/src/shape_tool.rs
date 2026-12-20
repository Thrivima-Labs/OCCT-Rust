// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_ShapeTool.{hxx,cxx}
//  and BRepMesh_Deflection.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_ShapeTool` and `BRepMesh_Deflection`.

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_brepadaptor::BRepAdaptorCurve;
use occt_geom::{GeomCurve, HCurve};
use occt_gp::{precision, Pnt, Pnt2d};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{Edge, Face, Shape, Vertex};

use crate::data::{EdgeData, FaceData, Parameters, WireData};

/// `BRepMesh_ShapeTool::MaxFaceTolerance`.
pub fn max_face_tolerance(face: &Face) -> f64 {
    let mut max_tol = bt::tolerance_face(face);
    for ex in Explorer::new(face.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape) {
        let e = Edge::from_shape_unchecked(ex.clone());
        let t = bt::tolerance_edge(&e);
        if t > max_tol {
            max_tol = t;
        }
    }
    for ex in Explorer::new(face.as_shape(), ShapeEnum::Vertex, ShapeEnum::Shape) {
        let v = Vertex::from_shape_unchecked(ex.clone());
        let t = bt::tolerance_vertex(&v);
        if t > max_tol {
            max_tol = t;
        }
    }
    max_tol
}

/// `BRepMesh_ShapeTool::BoxMaxDimension`.
pub fn box_max_dimension(b: &BndBox) -> Option<f64> {
    if b.is_void() {
        return None;
    }
    let (min_x, min_y, min_z, max_x, max_y, max_z) = b.get().ok()?;
    Some((max_x - min_x).max((max_y - min_y).max(max_z - min_z)))
}

/// `BRepMesh_ShapeTool::Range` for 3D curve of an edge (matching `ShapeAnalysis_Edge::Curve3d`).
pub fn edge_range_3d(edge: &Edge, consider_orientation: bool) -> Option<(HCurve, f64, f64)> {
    let (hc, _loc, mut f, mut l) = bt::curve(edge);
    let hc = hc?;
    if consider_orientation && edge.orientation() == Orientation::Reversed {
        std::mem::swap(&mut f, &mut l);
    }
    Some((hc, f, l))
}

/// `BRepMesh_ShapeTool::CheckAndUpdateFlags`.
pub fn check_and_update_flags(edge_data: &mut EdgeData, face: &Face) {
    if !edge_data.same_param && !edge_data.same_range && edge_data.degenerated {
        return;
    }

    let edge = edge_data.edge.clone();
    let Some((curve, first_param, last_param)) = edge_range_3d(&edge, false) else {
        edge_data.degenerated = true;
        return;
    };

    if edge_data.same_param || edge_data.same_range {
        if let Ok(cos) = BRepAdaptorCurve::on_face(&edge, face) {
            if edge_data.same_range {
                let diff_f = cos.first_parameter() - first_param;
                let diff_l = cos.last_parameter() - last_param;
                edge_data.same_range = diff_f.abs() < precision::p_confusion()
                    && diff_l.abs() < precision::p_confusion();
                if !edge_data.same_range {
                    edge_data.same_param = false;
                }
            }
        }
    }

    if !edge_data.degenerated {
        let (start_v, end_v) = top_exp::vertices(&edge, false);
        if start_v.as_shape().is_null() || end_v.as_shape().is_null() {
            edge_data.degenerated = true;
            return;
        }
        if start_v.is_same(end_v.as_shape()) {
            let nb_pts = 20;
            let v_tol = bt::tolerance_vertex(&start_v);
            let du = (last_param - first_param) / nb_pts as f64;
            let (_, loc, _, _) = bt::curve(&edge);
            let trsf = if !loc.is_identity() {
                Some(*loc.transformation())
            } else {
                None
            };
            let eval = |u: f64| -> Pnt {
                let mut p = curve.d0(u).unwrap_or_else(|_| Pnt::new(0.0, 0.0, 0.0));
                if let Some(ref t) = trsf {
                    p.transform(t);
                }
                p
            };
            let mut prev = eval(first_param);
            let mut length = 0.0;
            for i in 1..=nb_pts {
                let p = eval(first_param + i as f64 * du);
                length += prev.distance(&p);
                if length > v_tol {
                    break;
                }
                prev = p;
            }
            edge_data.degenerated = length < v_tol;
        }
    }
}

/// `BRepMesh_Deflection::ComputeAbsoluteDeflection`.
pub fn compute_absolute_deflection(shape: &Shape, rel_defl: f64, max_shape_size: f64) -> f64 {
    if shape.is_null() {
        return rel_defl;
    }
    let mut b = BndBox::new();
    let _ = brep_bnd_lib::add(shape, &mut b, false);
    let shape_size = box_max_dimension(&b).unwrap_or(rel_defl);
    if shape_size <= 0.0 {
        return rel_defl;
    }
    let Ok((x1, y1, z1, x2, y2, z2)) = b.get() else {
        return rel_defl;
    };
    let max_sz = if max_shape_size > 0.0 {
        max_shape_size
    } else {
        (x2 - x1).max((y2 - y1).max(z2 - z1))
    };
    let mut adj = max_sz / (2.0 * shape_size);
    adj = adj.clamp(0.5, 2.0);
    adj * shape_size * rel_defl
}

/// `BRepMesh_Deflection::ComputeDeflection` for edge.
pub fn compute_edge_deflection(edge_data: &mut EdgeData, max_shape_size: f64, params: &Parameters) {
    let ang_defl = params.angle;
    let mut lin_defl = if !params.relative {
        params.deflection
    } else {
        compute_absolute_deflection(edge_data.edge.as_shape(), params.deflection, max_shape_size)
    };

    let edge = edge_data.edge.clone();
    let (v1, v2) = top_exp::vertices(&edge, false);
    if let Some((curve, f, l)) = edge_range_3d(&edge, false) {
        let (_, loc, _, _) = bt::curve(&edge);
        let eval = |u: f64| -> Pnt {
            let mut p = curve.d0(u).unwrap_or_else(|_| Pnt::new(0.0, 0.0, 0.0));
            if !loc.is_identity() {
                p.transform(loc.transformation());
            }
            p
        };
        let dist_f = if v1.as_shape().is_null() {
            -1.0
        } else {
            bt::pnt(&v1).distance(&eval(f))
        };
        let dist_l = if v2.as_shape().is_null() {
            -1.0
        } else {
            bt::pnt(&v2).distance(&eval(l))
        };
        let adj = dist_f.max(dist_l);
        lin_defl = lin_defl.max(adj);
    }

    edge_data.deflection = lin_defl;
    edge_data.ang_deflection = ang_defl;
}

/// `BRepMesh_Deflection::ComputeDeflection` for wire.
pub fn compute_wire_deflection(wire: &mut WireData, edges: &[EdgeData], params: &Parameters) {
    let mut wire_defl = 0.0;
    if !wire.edges.is_empty() {
        for &(ei, _) in &wire.edges {
            wire_defl += edges[ei].deflection;
        }
        wire_defl /= wire.edges.len() as f64;
    } else {
        wire_defl = params.deflection;
    }
    wire.deflection = wire_defl;
}

/// `BRepMesh_Deflection::ComputeDeflection` for face.
pub fn compute_face_deflection(face: &mut FaceData, params: &Parameters) {
    let mut defl = params.deflection_interior;
    if params.relative {
        defl = compute_absolute_deflection(face.face.as_shape(), defl, -1.0);
    }
    let mut face_defl = 0.0;
    if !params.force_face_deflection {
        if !face.wires.is_empty() {
            for w in &face.wires {
                face_defl += w.deflection;
            }
            face_defl /= face.wires.len() as f64;
        }
        face_defl = (2.0 * max_face_tolerance(&face.face)).max(face_defl);
    }
    face_defl = defl.max(face_defl);
    face.deflection = face_defl;
}

/// `BRepMesh_Deflection::IsConsistent`.
#[inline]
pub fn is_consistent(current: f64, required: f64, allow_decrease: bool, ratio: f64) -> bool {
    current < (1.0 + ratio) * required && (!allow_decrease || current > (1.0 - ratio) * required)
}

/// Helper to read pcurve endpoints for `BRepMesh_ShapeTool::UVPoints`.
pub fn uv_points(edge: &Edge, face: &Face) -> Option<(Pnt2d, Pnt2d)> {
    let (c2, f, l, _) = bt::curve_on_surface(edge, face);
    let c2 = c2?;
    use occt_geom::geom2d::GeomCurve2d;
    let p1 = c2.d0(f).ok()?;
    let p2 = c2.d0(l).ok()?;
    Some((p1, p2))
}
