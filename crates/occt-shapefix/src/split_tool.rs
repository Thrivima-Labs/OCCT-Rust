// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_SplitTool.{hxx,cxx}
// Copyright (c) 2004-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_SplitTool.{hxx,cxx}`: split or cut edges on faces with parameter transfer.

use occt_geom::geom2d::{Curve2d, GeomCurve2d};
use occt_geom::GeomCurve;
use occt_gp::precision;
use occt_shapeanalysis::shape_analysis::{
    ShapeAnalysisCurve, ShapeAnalysisEdge, ShapeAnalysisSurface, TransferParametersProj,
};
use occt_shapeanalysis::shape_build::{ShapeBuildEdge, ShapeBuildReShape};
use occt_shapeanalysis::shape_extend::WireData;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Builder, Edge, Face, Orientation, ShapeEnum, Vertex};

use crate::edge::ShapeFixEdge;

/// `ShapeFix_SplitTool`.
#[derive(Clone, Copy, Debug, Default)]
pub struct ShapeFixSplitTool;

impl ShapeFixSplitTool {
    pub fn new() -> Self {
        Self
    }

    /// `ShapeFix_SplitTool::SplitEdge(edge, param, vert, face, newE1, newE2, tol3d, tol2d)`.
    pub fn split_edge(
        &self,
        edge: &Edge,
        param: f64,
        vert: &Vertex,
        face: &Face,
        tol3d: f64,
        tol2d: f64,
    ) -> Option<(Edge, Edge)> {
        let sae = ShapeAnalysisEdge::new();
        let (Some(c2d), a, b) = sae.pcurve_face(edge, face, true) else {
            return None;
        };
        if (a - param).abs() < tol2d || (b - param).abs() < tol2d {
            return None;
        }
        let p1 = if bt::same_parameter(edge) {
            let (Some(c3d), loc, _, _) = bt::curve(edge) else {
                return None;
            };
            let pt = c3d.value(param).ok()?;
            if loc.is_identity() {
                pt
            } else {
                pt.transformed(loc.transformation())
            }
        } else {
            let (Some(surf), loc) = bt::surface(face) else {
                return None;
            };
            let sas = ShapeAnalysisSurface::new(surf);
            let uv = c2d.value(param).ok()?;
            let pt = sas.value_pnt2d(uv);
            if loc.is_identity() {
                pt
            } else {
                pt.transformed(loc.transformation())
            }
        };
        let p2 = bt::pnt(vert);
        let builder = Builder;
        if p1.distance(&p2) > tol3d {
            let _ = builder.update_vertex_tol(vert, p1.distance(&p2));
        }

        let mut tp = TransferParametersProj::new();
        tp.set_max_tolerance(tol3d);
        tp.init(edge, face);
        let (first, last) = if a < b { (a, b) } else { (b, a) };

        let sbe = ShapeBuildEdge;
        let mut sfe = ShapeFixEdge::new();
        let orient = edge.as_shape().orientation();
        let mut we = edge.clone();
        we.set_orientation(Orientation::Forward);

        let mut v_rev = vert.clone();
        v_rev.set_orientation(Orientation::Reversed);
        let mut new_e1 = sbe.copy_replace_vertices(&we, sae.first_vertex(&we).as_shape(), v_rev.as_shape());
        sbe.copy_pcurves(&new_e1, &we);
        tp.transfer_range(&new_e1, first, param, true);
        let _ = builder.same_range(&new_e1, false);
        sfe.fix_same_parameter(&new_e1, -1.0);

        let mut v_fwd = vert.clone();
        v_fwd.set_orientation(Orientation::Forward);
        let mut new_e2 = sbe.copy_replace_vertices(&we, v_fwd.as_shape(), sae.last_vertex(&we).as_shape());
        sbe.copy_pcurves(&new_e2, &we);
        tp.transfer_range(&new_e2, param, last, true);
        let _ = builder.same_range(&new_e2, false);
        sfe.fix_same_parameter(&new_e2, -1.0);

        new_e1.set_orientation(orient);
        new_e2.set_orientation(orient);
        if orient == Orientation::Reversed {
            std::mem::swap(&mut new_e1, &mut new_e2);
        }
        Some((new_e1, new_e2))
    }

    /// `ShapeFix_SplitTool::SplitEdge(edge, param1, param2, vert, face, newE1, newE2, tol3d, tol2d)`.
    pub fn split_edge_range(
        &self,
        edge: &Edge,
        param1: f64,
        param2: f64,
        vert: &Vertex,
        face: &Face,
        tol3d: f64,
        tol2d: f64,
    ) -> Option<(Edge, Edge)> {
        let param = (param1 + param2) / 2.0;
        let (new_e1, new_e2) = self.split_edge(edge, param, vert, face, tol3d, tol2d)?;
        let sae = ShapeAnalysisEdge::new();
        if let (Some(_), fp1, lp1) = sae.pcurve_face(&new_e1, face, false) {
            if let (Some(_), fp2, lp2) = sae.pcurve_face(&new_e2, face, false) {
                if lp1 == param {
                    if (lp1 - fp1) * (lp1 - param1) > 0.0 {
                        self.cut_edge(&new_e1, fp1, param1, face);
                        self.cut_edge(&new_e2, lp2, param2, face);
                    } else {
                        self.cut_edge(&new_e1, fp1, param2, face);
                        self.cut_edge(&new_e2, lp2, param1, face);
                    }
                } else if (fp1 - lp1) * (fp1 - param1) > 0.0 {
                    self.cut_edge(&new_e1, lp1, param1, face);
                    self.cut_edge(&new_e2, fp2, param2, face);
                } else {
                    self.cut_edge(&new_e1, lp1, param2, face);
                    self.cut_edge(&new_e2, fp2, param1, face);
                }
            }
        }
        Some((new_e1, new_e2))
    }

    /// `ShapeFix_SplitTool::CutEdge(edge, pend, cut, face, iscutline)`.
    pub fn cut_edge(&self, edge: &Edge, pend: f64, cut: f64, face: &Face) -> (bool, bool) {
        if (cut - pend).abs() < 10.0 * precision::p_confusion() {
            return (false, false);
        }
        let a_range = (cut - pend).abs();
        let (a, b) = bt::range(edge);
        let mut is_cut_line = false;
        if a_range < 10.0 * precision::p_confusion() {
            return (false, false);
        }

        if !bt::same_parameter(edge) {
            let sae = ShapeAnalysisEdge::new();
            if let (Some(crv), fp, lp) = sae.pcurve_face(edge, face, false) {
                if let Curve2d::Trimmed(tc) = crv.as_ref() {
                    if matches!(tc.basis_curve().as_ref(), Curve2d::Line(_)) {
                        let builder = Builder;
                        let _ = builder.range(edge, pend.min(cut), pend.max(cut), false);
                        if (pend - lp).abs() < precision::p_confusion() {
                            let cut3d = (cut - fp) * (b - a) / (lp - fp);
                            if cut3d <= precision::p_confusion() {
                                return (false, is_cut_line);
                            }
                            let _ = builder.range(edge, a + cut3d, b, true);
                            is_cut_line = true;
                        } else if (pend - fp).abs() < precision::p_confusion() {
                            let cut3d = (lp - cut) * (b - a) / (lp - fp);
                            if cut3d <= precision::p_confusion() {
                                return (false, is_cut_line);
                            }
                            let _ = builder.range(edge, a, b - cut3d, true);
                            is_cut_line = true;
                        }
                    }
                }
            }
            return (true, is_cut_line);
        }

        if ((a - b).abs() - a_range).abs() < precision::p_confusion() {
            return (false, false);
        }

        let (c, _, _, _) = bt::curve(edge);
        let a = pend.min(cut);
        let b = pend.max(cut);
        let mut na = a;
        let mut nb = b;
        let builder = Builder;
        if !bt::degenerated(edge) {
            if let Some(mut curve) = c {
                let changed = ShapeAnalysisCurve::new().validate_range(
                    &mut curve,
                    &mut na,
                    &mut nb,
                    precision::p_confusion(),
                );
                if changed && (na != a || nb != b) {
                    let _ = builder.range(edge, na, nb, true);
                    if ShapeAnalysisEdge::new().has_pcurve_face(edge, face) {
                        let _ = builder.same_range(edge, false);
                    }
                    let mut sfe = ShapeFixEdge::new();
                    sfe.fix_same_parameter(edge, -1.0);
                    return (true, is_cut_line);
                }
            }
        }
        let _ = builder.range(edge, a, b, false);
        (true, is_cut_line)
    }

    /// `ShapeFix_SplitTool::SplitEdge(edge, fp, V1, lp, V2, face, SeqE, aNum, context, tol3d, tol2d)`.
    pub fn split_edge_two_vertices(
        &self,
        edge: &Edge,
        fp: f64,
        v1: &Vertex,
        lp: f64,
        v2: &Vertex,
        face: &Face,
        context: &mut ShapeBuildReShape,
        tol3d: f64,
        tol2d: f64,
    ) -> Option<(Vec<Edge>, i32)> {
        if (lp - fp).abs() < tol2d {
            return None;
        }
        let mut seq_e: Vec<Edge> = Vec::new();
        let builder = Builder;
        let sae = ShapeAnalysisEdge::new();
        let (Some(_c2d), a, b) = sae.pcurve_face(edge, face, true) else {
            return None;
        };
        let vf = sae.first_vertex(edge);
        let vl = sae.last_vertex(edge);
        let tol_vf = bt::tolerance_vertex(&vf);
        let tol_vl = bt::tolerance_vertex(&vl);
        let tol_v1 = bt::tolerance_vertex(v1);
        let tol_v2 = bt::tolerance_vertex(v2);
        let p_vf = bt::pnt(&vf);
        let p_vl = bt::pnt(&vl);
        let p_v1 = bt::pnt(v1);
        let p_v2 = bt::pnt(v2);

        let (par1, par2, is_reverse) = if (b - a) * (lp - fp) > 0.0 {
            (fp, lp, false)
        } else {
            (lp, fp, true)
        };

        let replace_v = |ctx: &mut ShapeBuildReShape, old_v: &Vertex, target: &Vertex, newtol: f64, old_tol: f64| {
            if old_tol < newtol {
                let _ = builder.update_vertex_tol(target, newtol);
            }
            if old_v.as_shape().orientation() == target.as_shape().orientation() {
                ctx.replace(old_v.as_shape(), target.as_shape());
            } else {
                let mut rev = target.clone();
                rev.set_orientation(target.as_shape().orientation().reverse());
                ctx.replace(old_v.as_shape(), rev.as_shape());
            }
        };

        let a_num: i32 = if (a - par1).abs() <= tol2d && (b - par2).abs() <= tol2d {
            if is_reverse {
                replace_v(context, &vf, v2, tol_vf + p_vf.distance(&p_v2), tol_v2);
                replace_v(context, &vl, v1, tol_vl + p_vl.distance(&p_v1), tol_v1);
            } else {
                replace_v(context, &vf, v1, tol_vf + p_vf.distance(&p_v1), tol_v1);
                replace_v(context, &vl, v2, tol_vl + p_vl.distance(&p_v2), tol_v2);
            }
            seq_e.push(edge.clone());
            1
        } else if (a - par1).abs() <= tol2d && (b - par2).abs() > tol2d {
            let (new_e1, new_e2) = if is_reverse {
                let res = self.split_edge(edge, par2, v1, face, tol3d, tol2d)?;
                replace_v(context, &vf, v2, tol_vf + p_vf.distance(&p_v2), tol_v2);
                res
            } else {
                let res = self.split_edge(edge, par2, v2, face, tol3d, tol2d)?;
                replace_v(context, &vf, v1, tol_vf + p_vf.distance(&p_v1), tol_v1);
                res
            };
            seq_e.push(new_e1);
            seq_e.push(new_e2);
            1
        } else if (a - par1).abs() > tol2d && (b - par2).abs() <= tol2d {
            let (new_e1, new_e2) = if is_reverse {
                let res = self.split_edge(edge, par1, v2, face, tol3d, tol2d)?;
                replace_v(context, &vl, v1, tol_vl + p_vl.distance(&p_v1), tol_v1);
                res
            } else {
                let res = self.split_edge(edge, par1, v1, face, tol3d, tol2d)?;
                replace_v(context, &vl, v2, tol_vl + p_vl.distance(&p_v2), tol_v2);
                res
            };
            seq_e.push(new_e1);
            seq_e.push(new_e2);
            2
        } else {
            let (new_e1, new_e2, new_e3, new_e4) = if is_reverse {
                let (e1, e2) = self.split_edge(edge, par1, v2, face, tol3d, tol2d)?;
                let (e3, e4) = self.split_edge(&e2, par2, v1, face, tol3d, tol2d)?;
                (e1, e2, e3, e4)
            } else {
                let (e1, e2) = self.split_edge(edge, par1, v1, face, tol3d, tol2d)?;
                let (e3, e4) = self.split_edge(&e2, par2, v2, face, tol3d, tol2d)?;
                (e1, e2, e3, e4)
            };
            let _ = new_e2;
            seq_e.push(new_e1);
            seq_e.push(new_e3);
            seq_e.push(new_e4);
            2
        };

        if a_num == 0 {
            return None;
        }
        let mut sewd = WireData::new();
        for e in &seq_e {
            sewd.add_edge(e, 0);
        }
        let wire = sewd.wire();
        context.replace(edge.as_shape(), wire.as_shape());
        let mut exp = Explorer::find(wire.as_shape(), ShapeEnum::Edge);
        while exp.more() {
            if let Ok(e) = Edge::try_from(exp.current().clone()) {
                occt_brepbuilder::tools::update(e.as_shape());
            }
            exp.next();
        }
        Some((seq_e, a_num))
    }
}
