// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_CurveTessellator.{hxx,cxx},
//  BRepMesh_EdgeParameterProvider.hxx, BRepMesh_EdgeDiscret.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_CurveTessellator`, `BRepMesh_EdgeParameterProvider`, and `BRepMesh_EdgeDiscret`.

use occt_brepadaptor::{BRepAdaptorCurve, CurveAdaptor};
use occt_brepbuilder2::gcpnts::{AbscissaPoint, TangentialDeflection};
use occt_extrema2::curve::AdCurve;
use occt_extrema2::locate_ext_pc::LocateExtPC;
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{CurveType, GeomSurface, HSurface, Surface, SurfaceType};
use occt_gp::{precision, Pnt, Pnt2d, TrsfForm, Vec3, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{Edge, Vertex};

use crate::data::{
    EdgeData, FaceData, ModelData, Parameters, STATUS_FAILURE,
};
use crate::error::{Error, Result};
use crate::shape_tool::{check_and_update_flags, compute_edge_deflection};

/// `BRepAdaptorCurve` as the `CurveAdaptor` `GCPnts` samples. The bare curve will do only where the edge is not
/// placed: an edge used again somewhere else (the far end of a prism) has its interior points there too, not only
/// its vertices.
fn to_curve_adaptor(c: &BRepAdaptorCurve) -> CurveAdaptor {
    if c.trsf().form() != TrsfForm::Identity {
        return CurveAdaptor::BRep(Box::new(c.clone()));
    }
    if c.is_curve_on_surface() {
        if let Some(cos) = c.curve_on_surface() {
            return CurveAdaptor::OnSurface(Box::new(cos.clone()));
        }
    }
    CurveAdaptor::Geom(c.curve().clone())
}

/// `BRepMesh_CurveTessellator`.
pub struct CurveTessellator {
    discret: TangentialDeflection,
    curve: BRepAdaptorCurve,
    sq_edge_def: f64,
    sq_min_size: f64,
    edge_sq_tol: f64,
    face_range_u: [f64; 2],
    face_range_v: [f64; 2],
}

impl CurveTessellator {
    pub fn new(
        edge_data: &EdgeData,
        orientation: Option<Orientation>,
        face: Option<&FaceData>,
        faces: &[FaceData],
        params: &Parameters,
        min_points_nb: i32,
    ) -> Result<Self> {
        if params.min_size <= 0.0 {
            return Err(Error::Failure("Parameters not initialized (min_size <= 0)"));
        }

        let edge = match orientation {
            Some(ori) => Edge::from_shape_unchecked(edge_data.edge.as_shape().oriented(ori)),
            None => edge_data.edge.clone(),
        };

        let curve = match face {
            Some(fd) => BRepAdaptorCurve::on_face(&edge, &fd.face)?,
            None => BRepAdaptorCurve::new(&edge)?,
        };

        let mut precise_ang_def = 0.5 * edge_data.ang_deflection;
        let mut precise_lin_def = 0.5 * edge_data.deflection;
        if edge.orientation() == Orientation::Internal {
            precise_lin_def *= 0.5;
        }
        precise_lin_def = precise_lin_def.max(precision::confusion());
        precise_ang_def = precise_ang_def.max(precision::angular());

        let adapt = to_curve_adaptor(&curve);
        let first_p = curve.first_parameter();
        let last_p = curve.last_parameter();

        let mut min_size = params.min_size;
        if params.adjust_min_size {
            if let Ok(len) = AbscissaPoint::length(&adapt, first_p, last_p, Some(precise_lin_def)) {
                min_size = min_size.min(Parameters::rel_min_size() * len);
            }
        }

        let sq_edge_def = precise_lin_def * precise_lin_def;
        let sq_min_size = sq_edge_def.max(min_size * min_size);
        let tol = bt::tolerance_edge(&edge);
        let edge_sq_tol = tol * tol;

        let is_closed_non_degen = !edge_data.degenerated && {
            let (v1, v2) = top_exp::vertices(&edge, false);
            !v1.as_shape().is_null() && v1.is_same(v2.as_shape())
        };
        let min_pnt_threshold = match curve.get_type() {
            CurveType::Circle | CurveType::Ellipse | CurveType::Parabola | CurveType::Hyperbola => 4,
            _ if is_closed_non_degen => 4,
            _ => 2,
        };
        let min_pnt_nb = min_points_nb.max(min_pnt_threshold);

        let discret = TangentialDeflection::new(
            &adapt,
            first_p,
            last_p,
            precise_ang_def,
            precise_lin_def,
            min_pnt_nb,
            precision::p_confusion(),
            min_size,
        )?;

        let mut face_range_u = [0.0, 0.0];
        let mut face_range_v = [0.0, 0.0];
        if curve.is_curve_on_surface() {
            if let Some(cos) = curve.curve_on_surface() {
                if let Some(s) = cos.get_surface() {
                    let t = precision::confusion();
                    let du = s.u_resolution(t).unwrap_or(0.0);
                    let dv = s.v_resolution(t).unwrap_or(0.0);
                    face_range_u = [s.first_u_parameter() - du, s.last_u_parameter() + du];
                    face_range_v = [s.first_v_parameter() - dv, s.last_v_parameter() + dv];
                }
            }
        }

        let mut ct = CurveTessellator {
            discret,
            curve,
            sq_edge_def,
            sq_min_size,
            edge_sq_tol,
            face_range_u,
            face_range_v,
        };

        // addInternalVertices
        for ex in Explorer::new(edge.as_shape(), ShapeEnum::Vertex, ShapeEnum::Shape) {
            let v = Vertex::from_shape_unchecked(ex.clone());
            if v.orientation() == Orientation::Internal {
                if let Ok(param) = bt::parameter(&v, &edge) {
                    ct.discret.add_point(&bt::pnt(&v), param, true);
                }
            }
        }

        // splitByDeflection2d
        let nodes_nb = ct.discret.nb_points();
        if !edge_data.is_free() && edge_data.same_param && edge_data.same_range && nodes_nb > 1 {
            let param_array: Vec<f64> = (1..=nodes_nb).map(|i| ct.discret.parameter(i)).collect();
            for pc in &edge_data.pcurves {
                let f = &faces[pc.face_idx].face;
                let (Some(surf), _) = bt::surface(f) else {
                    continue;
                };
                if matches!(surf.as_ref(), Surface::Plane(_)) {
                    continue;
                }
                let curr_edge = Edge::from_shape_unchecked(edge.as_shape().oriented(pc.orientation));
                let (Some(c2d), _, _, _) = bt::curve_on_surface(&curr_edge, f) else {
                    continue;
                };
                for w in param_array.windows(2) {
                    ct.split_segment(&surf, &c2d, w[0], w[1], 1);
                }
            }
        }

        Ok(ct)
    }

    fn split_segment(&mut self, surf: &HSurface, c2d: &HCurve2d, first: f64, last: f64, nb_iter: i32) {
        if nb_iter > 10 {
            return;
        }
        if (last - first).abs() < 2.0 * precision::p_confusion() {
            return;
        }
        if (c2d.first_parameter() - first > precision::p_confusion())
            || (last - c2d.last_parameter() > precision::p_confusion())
        {
            return;
        }
        let Ok(uvf) = c2d.d0(first) else { return };
        let Ok(uvl) = c2d.d0(last) else { return };
        let Ok(p3df) = surf.d0(uvf.x(), uvf.y()) else { return };
        let Ok(p3dl) = surf.d0(uvl.x(), uvl.y()) else { return };
        if p3df.square_distance(&p3dl) < self.sq_min_size {
            return;
        }
        let uvm = Pnt2d::new((uvf.x() + uvl.x()) * 0.5, (uvf.y() + uvl.y()) * 0.5);
        let Ok(mid_from_surf) = surf.d0(uvm.x(), uvm.y()) else {
            return;
        };
        let vec1 = mid_from_surf.xyz().subtracted(p3df.xyz());
        if vec1.square_modulus() < self.sq_min_size {
            return;
        }
        let mut avec = p3dl.xyz().subtracted(p3df.xyz());
        if avec.normalize().is_err() {
            return;
        }
        let modulus = vec1.dot(avec);
        let proj = avec.multiplied(modulus);
        let dist = vec1.subtracted(proj);
        if dist.square_modulus() < self.sq_edge_def {
            return;
        }
        let midpar = (first + last) * 0.5;
        let mid_p3d = self.curve.d0(midpar).unwrap_or_else(|_| Pnt::new(0.0, 0.0, 0.0));
        self.discret.add_point(&mid_p3d, midpar, false);
        self.split_segment(surf, c2d, first, midpar, nb_iter + 1);
        self.split_segment(surf, c2d, midpar, last, nb_iter + 1);
    }

    pub fn points_nb(&self) -> usize {
        self.discret.nb_points() as usize
    }

    /// 1-based index.
    pub fn value(&self, index: usize) -> Option<(Pnt, f64)> {
        let p = self.discret.value(index as i32);
        let t = self.discret.parameter(index as i32);
        if !self.curve.is_curve_on_surface() {
            return Some((p, t));
        }
        let cos = self.curve.curve_on_surface()?;
        let surf = cos.get_surface()?;
        let st = surf.get_type().unwrap_or(SurfaceType::OtherSurface);
        if !matches!(
            st,
            SurfaceType::BSplineSurface | SurfaceType::BezierSurface | SurfaceType::OtherSurface
        ) {
            return Some((p, t));
        }
        if surf.is_u_periodic().unwrap_or(false) || surf.is_v_periodic().unwrap_or(false) {
            return Some((p, t));
        }
        let uv = cos.get_curve()?.d0(t).ok()?;
        if uv.x() > self.face_range_u[0]
            && uv.x() < self.face_range_u[1]
            && uv.y() > self.face_range_v[0]
            && uv.y() < self.face_range_v[1]
        {
            return Some((p, t));
        }
        let psurf = surf.d0(uv.x(), uv.y()).ok()?;
        if p.square_distance(&psurf) < self.edge_sq_tol {
            Some((p, t))
        } else {
            None
        }
    }
}

/// `BRepMesh_EdgeDiscret::Tessellate3d`.
pub fn tessellate_3d(edge_data: &mut EdgeData, tess: &CurveTessellator, update_ends: bool) {
    let (first_v, last_v) = top_exp::vertices(&edge_data.edge, false);
    if first_v.as_shape().is_null() || last_v.as_shape().is_null() {
        return;
    }
    let n = tess.points_nb();
    if n == 0 {
        return;
    }
    if update_ends {
        if let Some((_, param)) = tess.value(1) {
            edge_data.curve.add_point(bt::pnt(&first_v), param);
        }
    }
    if !edge_data.degenerated {
        for i in 2..n {
            if let Some((pt, param)) = tess.value(i) {
                if update_ends {
                    edge_data.curve.add_point(pt, param);
                } else {
                    let pos = edge_data.curve.len().saturating_sub(1);
                    edge_data.curve.insert_point(pos, pt, param);
                }
            }
        }
    }
    if update_ends && n >= 1 {
        if let Some((_, param)) = tess.value(n) {
            edge_data.curve.add_point(bt::pnt(&last_v), param);
        }
    }
}

/// `BRepMesh_EdgeDiscret::Tessellate2d` (with `BRepMesh_EdgeParameterProvider` semantics).
pub fn tessellate_2d(edge_data: &mut EdgeData, faces: &[FaceData], update_ends: bool) {
    let params_3d = edge_data.curve.parameters.clone();
    let points_3d = edge_data.curve.points.clone();
    if params_3d.is_empty() {
        return;
    }
    let is_same_param = edge_data.same_param;
    let edge = edge_data.edge.clone();

    for pc in &mut edge_data.pcurves {
        let face = &faces[pc.face_idx].face;
        let oriented_edge = Edge::from_shape_unchecked(edge.as_shape().oriented(pc.orientation));
        let Ok(adapt) = BRepAdaptorCurve::on_face(&oriented_edge, face) else {
            continue;
        };
        let Some(c2d) = adapt.curve_on_surface().and_then(|cos| cos.get_curve()).cloned() else {
            continue;
        };

        let first_p = adapt.first_parameter();
        let last_p = adapt.last_parameter();
        let old_first = params_3d[0];
        let old_last = *params_3d.last().unwrap();
        let scale = if !is_same_param
            && (old_first != first_p || old_last != last_p)
            && old_first != old_last
        {
            (last_p - first_p) / (old_last - old_first)
        } else {
            1.0
        };

        let mut cur_param = first_p;
        let mut found_param = first_p;
        let curve_adapt_for_proj = if !is_same_param {
            AdCurve::new(to_curve_adaptor(&adapt)).ok()
        } else {
            None
        };

        let (start_i, end_i) = if update_ends {
            (0, params_3d.len())
        } else {
            (1, params_3d.len().saturating_sub(1))
        };

        for idx in start_i..end_i {
            let p_val = if is_same_param {
                params_3d[idx]
            } else {
                let a_param = params_3d[idx];
                let prev_param = cur_param;
                cur_param = first_p + scale * (a_param - old_first);
                let prev_found = found_param;
                found_param += cur_param - prev_param;
                if let Some(ref ca) = curve_adapt_for_proj {
                    if let Ok(mut proj) =
                        LocateExtPC::initialize(ca, first_p, last_p, precision::p_confusion())
                    {
                        if proj.perform(&points_3d[idx], found_param).is_ok() && proj.is_done() {
                            if let Ok(pon) = proj.point() {
                                let fp = pon.parameter();
                                if (prev_found < found_param && prev_found < fp)
                                    || (prev_found > found_param && prev_found > fp)
                                {
                                    found_param = fp;
                                }
                            }
                        }
                    }
                }
                found_param
            };
            let pt2d = c2d.d0(p_val).unwrap_or_else(|_| Pnt2d::new(0.0, 0.0));
            if update_ends {
                pc.add_point(pt2d, p_val);
            } else {
                let pos = pc.len().saturating_sub(1);
                pc.insert_point(pos, pt2d, p_val);
            }
        }
    }
    let _ = (Vec3(XYZ::new(0.0, 0.0, 0.0)),);
}

/// `BRepMesh_EdgeDiscret::performInternal`.
pub fn discretize_edges(model: &mut ModelData, params: &Parameters) -> bool {
    let max_size = model.max_size;
    let nb_edges = model.edges.len();
    for ei in 0..nb_edges {
        let res = (|| -> Result<()> {
            compute_edge_deflection(&mut model.edges[ei], max_size, params);
            if !model.edges[ei].is_free() {
                for pi in 0..model.edges[ei].pcurves.len() {
                    let face_idx = model.edges[ei].pcurves[pi].face_idx;
                    let face = model.faces[face_idx].face.clone();
                    check_and_update_flags(&mut model.edges[ei], &face);
                }
                let tess = if model.edges[ei].same_param {
                    CurveTessellator::new(&model.edges[ei], None, None, &model.faces, params, 2)?
                } else {
                    let ori = model.edges[ei].pcurves[0].orientation;
                    let fidx = model.edges[ei].pcurves[0].face_idx;
                    CurveTessellator::new(
                        &model.edges[ei],
                        Some(ori),
                        Some(&model.faces[fidx]),
                        &model.faces,
                        params,
                        2,
                    )?
                };
                tessellate_3d(&mut model.edges[ei], &tess, true);
                tessellate_2d(&mut model.edges[ei], &model.faces, true);
            } else {
                let tess =
                    CurveTessellator::new(&model.edges[ei], None, None, &model.faces, params, 2)?;
                tessellate_3d(&mut model.edges[ei], &tess, true);
            }
            Ok(())
        })();
        if res.is_err() {
            model.edges[ei].set_status(STATUS_FAILURE);
        }
    }
    true
}
