//! Port of `BOPTools_AlgoTools.{hxx,cxx}`, `BOPTools_AlgoTools_1.cxx`, and
//! `BOPTools_AlgoTools_2.cxx` (OCCT 8.0.2) — methods used by `BOPDS_DS`,
//! `BOPTools_AlgoTools2D`, and `BOPAlgo_PaveFiller`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::sync::Arc;

use occt_brepadaptor::BRepAdaptorCurve;
use occt_brepbuilder::make_edge::MakeEdge;
use occt_brepbuilder2::brep_lib::same_parameter::same_parameter_edge;
use occt_brepbuilder2::make_wire::bounding_vertex;
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::{Curve, CurveType, GeomCurve, TrimmedCurve};
use occt_gp::{precision, Pnt};
use occt_inttools::{Context, Curve3d, Range, ShrunkRange};
use occt_topo::brep::tool as bt;
use occt_topo::Builder;
use occt_topo::{
    Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, Orientation, ShapeEnum, Shell,
    Solid, State, Vertex,
};

use crate::boptools::algo_tools_2d::AlgoTools2D;
use crate::error::Result;

/// Core topology/geometry helper algorithms (`BOPTools_AlgoTools`).
pub struct AlgoTools;

impl AlgoTools {
    /// `BOPTools_AlgoTools::DTolerance()`.
    #[inline]
    pub const fn d_tolerance() -> f64 {
        1.0e-12
    }

    /// `BOPTools_AlgoTools::ComputeVV(const TopoDS_Vertex&, const gp_Pnt&, double)`.
    #[inline]
    pub fn compute_vv_pnt(v1: &Vertex, p2: &Pnt, tol_p2: f64) -> i32 {
        let tol_v1 = bt::tolerance_vertex(v1);
        let tol_sum = tol_v1 + tol_p2 + precision::confusion();
        let tol_sum2 = tol_sum * tol_sum;
        let p1 = bt::pnt(v1);
        let d2 = p1.square_distance(p2);
        if d2 > tol_sum2 {
            1
        } else {
            0
        }
    }

    /// `BOPTools_AlgoTools::ComputeVV(const TopoDS_Vertex&, const TopoDS_Vertex&, double)`.
    #[inline]
    pub fn compute_vv(v1: &Vertex, v2: &Vertex, fuzz: f64) -> i32 {
        let fuzz1 = if fuzz > precision::confusion() {
            fuzz
        } else {
            precision::confusion()
        };
        let tol_v1 = bt::tolerance_vertex(v1);
        let tol_v2 = bt::tolerance_vertex(v2);
        let tol_sum = tol_v1 + tol_v2 + fuzz1;
        let tol_sum2 = tol_sum * tol_sum;
        let p1 = bt::pnt(v1);
        let p2 = bt::pnt(v2);
        let d2 = p1.square_distance(&p2);
        if d2 > tol_sum2 {
            1
        } else {
            0
        }
    }

    /// `BOPTools_AlgoTools::PointOnEdge`.
    pub fn point_on_edge(e: &Edge, param: f64) -> Result<Pnt> {
        let (Some(c), _, _) = bt::curve_transformed(e)? else {
            return Err(crate::error::Error::Construction(
                "BOPTools_AlgoTools::PointOnEdge: null curve",
            ));
        };
        Ok(c.value(param)?)
    }

    /// `BOPTools_AlgoTools::MakeNewVertex(v1, v2)`.
    pub fn make_new_vertex_vv(v1: &Vertex, v2: &Vertex) -> Vertex {
        let p1 = bt::pnt(v1);
        let tol1 = bt::tolerance_vertex(v1);
        let p2 = bt::pnt(v2);
        let tol2 = bt::tolerance_vertex(v2);
        let dist = p1.distance(&p2);
        let max_tol = (if tol1 > tol2 { tol1 } else { tol2 }) + 0.5 * dist;
        let new_pnt = Pnt::new(
            0.5 * (p1.x() + p2.x()),
            0.5 * (p1.y() + p2.y()),
            0.5 * (p1.z() + p2.z()),
        );
        Builder.make_vertex(&new_pnt, max_tol)
    }

    /// `BOPTools_AlgoTools::MakeNewVertex(p, tol)`.
    #[inline]
    pub fn make_new_vertex_pnt(p: &Pnt, tol: f64) -> Vertex {
        Builder.make_vertex(p, tol)
    }

    /// `BOPTools_AlgoTools::MakeNewVertex(e1, t1, e2, t2)`.
    pub fn make_new_vertex_ee(e1: &Edge, t1: f64, e2: &Edge, t2: f64) -> Result<Vertex> {
        let p1 = Self::point_on_edge(e1, t1)?;
        let p2 = Self::point_on_edge(e2, t2)?;
        let tol1 = bt::tolerance_edge(e1);
        let tol2 = bt::tolerance_edge(e2);
        let dist = p1.distance(&p2);
        let max_tol = (if tol1 > tol2 { tol1 } else { tol2 }) + 0.5 * dist;
        let new_pnt = Pnt::new(
            0.5 * (p1.x() + p2.x()),
            0.5 * (p1.y() + p2.y()),
            0.5 * (p1.z() + p2.z()),
        );
        Ok(Builder.make_vertex(&new_pnt, max_tol))
    }

    /// `BOPTools_AlgoTools::MakeNewVertex(e1, t1, f1)`.
    pub fn make_new_vertex_ef(e1: &Edge, t1: f64, f1: &Face) -> Result<Vertex> {
        let p = Self::point_on_edge(e1, t1)?;
        let tol1 = bt::tolerance_edge(e1);
        let tol2 = bt::tolerance_face(f1);
        let max_tol = tol1 + tol2 + Self::d_tolerance();
        Ok(Builder.make_vertex(&p, max_tol))
    }

    /// `BOPTools_AlgoTools::MakeVertex(list_of_vertices)`.
    pub fn make_vertex(lv: &[Vertex]) -> Option<Vertex> {
        if lv.len() == 1 {
            return Some(lv[0].clone());
        }
        if lv.len() > 1 {
            let (nc, ntol) = bounding_vertex(lv)?;
            return Some(Builder.make_vertex(&nc, ntol));
        }
        None
    }

    /// `BOPTools_AlgoTools::UpdateVertex(v_target, v_new)`.
    pub fn update_vertex_vv(vf: &Vertex, v_new: &Vertex) -> Result<()> {
        let pvf = bt::pnt(vf);
        let p_new = bt::pnt(v_new);
        let tol_vf = bt::tolerance_vertex(vf);
        let tol_new = bt::tolerance_vertex(v_new);
        let dist = pvf.distance(&p_new);
        let new_tol = dist + tol_new;
        if new_tol > tol_vf {
            Builder.update_vertex_tol(vf, new_tol + Self::d_tolerance())?;
        }
        Ok(())
    }

    /// `BOPTools_AlgoTools::UpdateVertex(edge, t, v)`.
    pub fn update_vertex_et(e: &Edge, t: f64, v: &Vertex) -> Result<()> {
        let pv = bt::pnt(v);
        let tol_v = bt::tolerance_vertex(v);
        let (Some(c), _, _) = bt::curve_transformed(e)? else {
            return Ok(());
        };
        let pc = c.value(t)?;
        let dist = pv.distance(&pc);
        if dist > tol_v {
            Builder.update_vertex_tol(v, dist + Self::d_tolerance())?;
        }
        Ok(())
    }

    /// `BOPTools_AlgoTools::UpdateVertex(IntTools_Curve, t, v)`.
    pub fn update_vertex_ct(ic: &Curve3d, t: f64, v: &Vertex) -> Result<()> {
        let Some(c) = ic.curve() else {
            return Ok(());
        };
        let pv = bt::pnt(v);
        let tol_v = bt::tolerance_vertex(v);
        let pc = c.value(t)?;
        let dist = pv.distance(&pc);
        if dist > tol_v {
            Builder.update_vertex_tol(v, dist + Self::d_tolerance())?;
        }
        Ok(())
    }

    /// `BOPTools_AlgoTools::CopyEdge`.
    pub fn copy_edge(edge: &Edge) -> Result<Edge> {
        let mut fwd = edge.clone();
        fwd.set_orientation(Orientation::Forward);
        let new_shape = fwd.as_shape().empty_copied();
        let new_edge = new_shape.as_edge().unwrap().clone();
        for sub in edge.as_shape().children(false, false) {
            Builder.add(new_edge.as_shape(), &sub)?;
        }
        let mut out = new_edge;
        out.set_orientation(edge.orientation());
        Ok(out)
    }

    /// `BOPTools_AlgoTools::MakeSplitEdge`.
    pub fn make_split_edge(
        e_in: &Edge,
        v1: Option<&Vertex>,
        p1: f64,
        v2: Option<&Vertex>,
        p2: f64,
    ) -> Result<Edge> {
        let mut e_fwd = e_in.clone();
        e_fwd.set_orientation(Orientation::Forward);
        let new_shape = e_fwd.as_shape().empty_copied();
        let e = new_shape.as_edge().unwrap().clone();
        let bb = Builder;

        if let Some(v) = v1 {
            let mut vc = v.clone();
            vc.set_orientation(if p1 < p2 {
                Orientation::Forward
            } else {
                Orientation::Reversed
            });
            bb.add(e.as_shape(), vc.as_shape())?;
        }
        if let Some(v) = v2 {
            let mut vc = v.clone();
            vc.set_orientation(if p1 < p2 {
                Orientation::Reversed
            } else {
                Orientation::Forward
            });
            bb.add(e.as_shape(), vc.as_shape())?;
        }
        if p1 < p2 {
            bb.range(&e, p1, p2, false)?;
        } else {
            bb.range(&e, p2, p1, false)?;
        }
        let mut out = e;
        out.set_orientation(e_in.orientation());
        Ok(out)
    }

    /// `BOPTools_AlgoTools::MakeSectEdge`.
    pub fn make_sect_edge(
        ic: &Curve3d,
        v1: &Vertex,
        p1: f64,
        v2: &Vertex,
        p2: f64,
    ) -> Result<Edge> {
        let Some(c) = ic.curve() else {
            return Err(crate::error::Error::Construction(
                "MakeSectEdge: null curve",
            ));
        };
        let me = MakeEdge::curve_vertices_params(c, v1, v2, p1, p2)?;
        let e = me.edge()?.clone();
        Builder.range(&e, p1, p2, false)?;
        Ok(e)
    }

    /// `BOPTools_AlgoTools::MakeEdge`.
    pub fn make_edge(
        ic: &Curve3d,
        v1: &Vertex,
        t1: f64,
        v2: &Vertex,
        t2: f64,
        tol_r3d: f64,
    ) -> Result<Edge> {
        let need_tol = tol_r3d + Self::d_tolerance();
        Builder.update_vertex_tol(v1, need_tol)?;
        Builder.update_vertex_tol(v2, need_tol)?;
        let e = Self::make_sect_edge(ic, v1, t1, v2, t2)?;
        Builder.update_edge_tol(&e, tol_r3d)?;
        Ok(e)
    }

    /// `BOPTools_AlgoTools::MakePCurve`.
    pub fn make_pcurve(
        e: &Edge,
        f1: &Face,
        f2: &Face,
        ic: &Curve3d,
        bpc1: bool,
        bpc2: bool,
        ctx: &mut Context,
    ) -> Result<()> {
        let tol_e = bt::tolerance_edge(e);
        let (Some(c3de), t1, t2) = bt::curve_transformed(e)? else {
            return Ok(());
        };
        let c3de_trim: occt_geom::HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(
            c3de.clone(),
            t1,
            t2,
            true,
            false,
        )?));

        for i in 0..2 {
            let bpc = if i == 0 { bpc1 } else { bpc2 };
            if !bpc {
                continue;
            }
            let (mut ffwd, c2dx) = if i == 0 {
                (f1.clone(), ic.first_curve2d().cloned())
            } else {
                (f2.clone(), ic.second_curve2d().cloned())
            };
            ffwd.set_orientation(Orientation::Forward);

            let c2d = match c2dx {
                Some(c) => c,
                None => {
                    AlgoTools2D::build_pcurve_for_edge_on_face(e, &ffwd, ctx)?;
                    AlgoTools2D::curve_on_surface(e, &ffwd, ctx)?.0
                }
            };
            let c2da = if c3de.is_periodic() {
                AlgoTools2D::adjust_pcurve_on_face(&ffwd, t1, t2, &c2d, Some(ctx))?
            } else {
                AlgoTools2D::adjust_pcurve_on_face_curve(&ffwd, &c3de_trim, &c2d, Some(ctx))?
            };
            Builder.update_edge_pcurve_face(e, Some(c2da), &ffwd, tol_e)?;
        }
        same_parameter_edge(e, precision::confusion())?;
        Ok(())
    }

    /// `BOPTools_AlgoTools::CorrectRange(e1, e2, sr)`.
    pub fn correct_range_ee(e1: &Edge, e2: &Edge, sr: &Range) -> Result<Range> {
        let mut new_sr = *sr;
        let bc = BRepAdaptorCurve::new(e1)?;
        let ct = bc.get_type();
        if ct == CurveType::Line {
            return Ok(new_sr);
        }
        let dt = precision::p_confusion();
        let tf = sr.first();
        let tl = sr.last();
        let tol_e1 = bt::tolerance_edge(e1);
        let tol_e2 = bt::tolerance_edge(e2);
        for i in 0..2 {
            let mut res = 2.0 * (tol_e1 + tol_e2);
            if matches!(
                ct,
                CurveType::BezierCurve
                    | CurveType::BSplineCurve
                    | CurveType::OffsetCurve
                    | CurveType::OtherCurve
            ) {
                let der = bc.d1(if i == 0 { tf } else { tl })?.d1;
                let mgn = der.magnitude();
                if mgn > 1.0e-12 {
                    res /= mgn;
                } else {
                    res = bc.resolution(res)?;
                }
            } else {
                res = bc.resolution(res)?;
            }
            if i == 0 {
                new_sr.set_first(tf + res);
            } else {
                new_sr.set_last(tl - res);
            }
            if (new_sr.last() - new_sr.first()) < dt {
                new_sr = *sr;
            }
        }
        Ok(new_sr)
    }

    /// `BOPTools_AlgoTools::CorrectRange(e, f, sr)`.
    pub fn correct_range_ef(e: &Edge, f: &Face, sr: &Range) -> Result<Range> {
        let mut new_sr = *sr;
        let dt = precision::p_confusion();
        let tf = sr.first();
        let tl = sr.last();
        let bc = BRepAdaptorCurve::new(e)?;
        let ct = bc.get_type();
        let tol_f = bt::tolerance_face(f);
        for i in 0..2 {
            let mut res = tol_f;
            if matches!(
                ct,
                CurveType::BezierCurve
                    | CurveType::BSplineCurve
                    | CurveType::OffsetCurve
                    | CurveType::OtherCurve
            ) {
                let der = bc.d1(if i == 0 { tf } else { tl })?.d1;
                let mgn = der.magnitude();
                if mgn > 1.0e-12 {
                    res /= mgn;
                } else {
                    res = bc.resolution(res)?;
                }
            } else {
                res = bc.resolution(res)?;
            }
            if i == 0 {
                new_sr.set_first(tf + res);
            } else {
                new_sr.set_last(tl - res);
            }
            if (new_sr.last() - new_sr.first()) < dt {
                new_sr = *sr;
            }
        }
        Ok(new_sr)
    }

    /// `BOPTools_AlgoTools::IsMicroEdge`.
    pub fn is_micro_edge(e: &Edge, check_splittable: bool) -> bool {
        if bt::degenerated(e) || !bt::is_geometric_edge(e) {
            return true;
        }
        let Some((v1, v2)) = edge_vertices(e) else {
            return true;
        };
        let Ok(mut t1) = bt::parameter(&v1, e) else {
            return true;
        };
        let Ok(mut t2) = bt::parameter(&v2, e) else {
            return true;
        };
        if t2 < t1 {
            std::mem::swap(&mut t1, &mut t2);
        }
        let mut sr = ShrunkRange::new();
        sr.set_data(e.clone(), t1, t2, v1, v2);
        if sr.perform().is_err() {
            return true;
        }
        if !sr.is_done() {
            return true;
        }
        if check_splittable && !sr.is_splittable() {
            return true;
        }
        false
    }

    /// `BOPTools_AlgoTools::IsOpenShell`.
    pub fn is_open_shell(sh: &Shell) -> bool {
        let mut mef = IndexedDataMapOfShapeListOfShape::new();
        occt_topo::top_exp::map_shapes_and_ancestors(
            sh.as_shape(),
            ShapeEnum::Edge,
            ShapeEnum::Face,
            &mut mef,
        );
        let nb_e = mef.extent();
        for i in 1..=nb_e {
            let key = mef.find_key(i);
            if let Some(e) = key.as_edge() {
                if bt::degenerated(&e) {
                    continue;
                }
            }
            let mut nb_f = 0;
            for f in mef.find_from_index(i) {
                let ori = f.orientation();
                if ori == Orientation::Internal || ori == Orientation::External {
                    continue;
                }
                nb_f += 1;
            }
            if nb_f == 1 {
                return true;
            }
        }
        false
    }

    /// `BOPTools_AlgoTools::IsInvertedSolid`.
    pub fn is_inverted_solid(solid: &Solid) -> bool {
        let Ok(mut sc) = SolidClassifier::new(solid.as_shape()) else {
            return false;
        };
        let _ = sc.perform_infinite_point();
        sc.state() == State::In
    }

    /// `BOPTools_AlgoTools::IsSplitToReverse(edge_sp, edge_or, ctx)`.
    pub fn is_split_to_reverse_edge(
        e_sp: &Edge,
        e_or: &Edge,
        ctx: &mut Context,
    ) -> (bool, i32) {
        if bt::degenerated(e_sp) || bt::degenerated(e_or) {
            return (false, 1);
        }
        let (c_sp, at_sp, f_sp_raw, l_sp_raw) = bt::curve(e_sp);
        let (c_or, at_or, _, _) = bt::curve(e_or);
        if let (Some(a), Some(b)) = (&c_sp, &c_or) {
            if Arc::ptr_eq(a, b) && at_sp == at_or {
                return (e_sp.orientation() != e_or.orientation(), 0);
            }
        }
        let (f, l) = (f_sp_raw, l_sp_raw);
        let mut err = 0;
        let nb_p = 11;
        let dt = (l - f) / nb_p as f64;
        for i in 1..nb_p {
            let tm = f + i as f64 * dt;
            let Ok(Some(v_sp)) = AlgoTools2D::edge_tangent(e_sp, tm) else {
                err = 2;
                continue;
            };
            let Ok(Some(p_sp)) = Self::point_on_edge(e_sp, tm).map(Some) else {
                err = 3;
                continue;
            };
            let Ok(Some(tm_or)) = ctx.project_point_on_edge(&p_sp, e_or) else {
                err = 3;
                continue;
            };
            let Ok(Some(v_or)) = AlgoTools2D::edge_tangent(e_or, tm_or) else {
                err = 4;
                continue;
            };
            let dot = v_sp.dot(&v_or);
            return (dot < 0.0, 0);
        }
        (false, err)
    }

    /// `BOPTools_AlgoTools::GetEdgeOnFace`.
    pub fn get_edge_on_face(e1: &Edge, f2: &Face) -> Option<Edge> {
        let mut exp = Explorer::new(f2.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
        while exp.more() {
            if exp.current().is_same(e1.as_shape()) {
                return exp.current().as_edge();
            }
            exp.next();
        }
        None
    }
}

/// Extracts `(first_vertex, last_vertex)` from an edge (like `TopExp::Vertices(E, V1, V2)`).
pub fn edge_vertices(e: &Edge) -> Option<(Vertex, Vertex)> {
    let mut v1: Option<Vertex> = None;
    let mut v2: Option<Vertex> = None;
    for sub in e.as_shape().children(true, true) {
        if let Some(v) = sub.as_vertex() {
            match v.orientation() {
                Orientation::Forward => v1 = Some(v.clone()),
                Orientation::Reversed => v2 = Some(v.clone()),
                _ => {
                    if v1.is_none() {
                        v1 = Some(v.clone());
                    } else if v2.is_none() {
                        v2 = Some(v.clone());
                    }
                }
            }
        }
    }
    match (v1, v2) {
        (Some(a), Some(b)) => Some((a, b)),
        (Some(a), None) => Some((a.clone(), a)),
        (None, Some(b)) => Some((b.clone(), b)),
        (None, None) => None,
    }
}
