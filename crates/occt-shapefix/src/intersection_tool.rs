// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_IntersectionTool.{hxx,lxx,cxx}
// Copyright (c) 2004-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_IntersectionTool.{hxx,lxx,cxx}`: fix self-intersecting and mutually
//! intersecting wires on a face.

use std::collections::HashMap;

use occt_bnd::geom_bnd_lib2d;
use occt_bnd::BndBox2d;
use occt_brepbuilder::tools as brep_tools;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{Geom2dAdaptorCurve, GeomCurve};
use occt_gp::{precision, Pnt};
use occt_int2d::ginter::GInter;
use occt_int2d::intres2d::{Domain, IntersectionPoint, Position, Transition};
use occt_shapeanalysis::shape_analysis::{
    ShapeAnalysisEdge, ShapeAnalysisSurface, TransferParametersProj,
};
use occt_shapeanalysis::shape_build::{ShapeBuildEdge, ShapeBuildReShape};
use occt_shapeanalysis::shape_extend::WireData;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Builder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex, Wire};

fn shape_key(s: &Shape) -> (usize, usize) {
    (s.tshape_addr(), s.location().hash_code() as usize)
}

fn make_gac(c2d: &HCurve2d, cf: f64, cl: f64) -> Option<Geom2dAdaptorCurve> {
    let mut gac = Geom2dAdaptorCurve::new(c2d).ok()?;
    let a_first = c2d.first_parameter();
    let a_last = c2d.last_parameter();
    if !(matches!(c2d.as_ref(), Curve2d::BSpline(_)) && (cf < a_first || cl > a_last)) {
        let _ = gac.load_with_bounds(c2d, cf, cl);
    }
    Some(gac)
}

fn create_boxes_2d(
    sewd: &WireData,
    face: &Face,
    boxes: &mut HashMap<(usize, usize), BndBox2d>,
) -> bool {
    let (Some(surf), loc) = bt::surface(face) else {
        return false;
    };
    let sae = ShapeAnalysisEdge::new();
    for i in 1..=sewd.nb_edges() {
        let edge = sewd.edge(i);
        let (Some(c2d), cf, cl) = sae.pcurve(&edge, &surf, &loc, false) else {
            return false;
        };
        let mut box2d = BndBox2d::new();
        if let Some(gac) = make_gac(&c2d, cf, cl) {
            let _ = geom_bnd_lib2d::add_curve2d(&gac, precision::confusion(), &mut box2d);
        }
        boxes.insert(shape_key(edge.as_shape()), box2d);
    }
    true
}

fn add_edge_box(edge: &Edge, face: &Face, boxes: &mut HashMap<(usize, usize), BndBox2d>) {
    let (Some(surf), loc) = bt::surface(face) else {
        return;
    };
    let sae = ShapeAnalysisEdge::new();
    if let (Some(c2d), cf, cl) = sae.pcurve(edge, &surf, &loc, false) {
        let mut box2d = BndBox2d::new();
        if let Some(gac) = make_gac(&c2d, cf, cl) {
            let _ = geom_bnd_lib2d::add_curve2d(&gac, precision::confusion(), &mut box2d);
        }
        boxes.insert(shape_key(edge.as_shape()), box2d);
    }
}

fn get_point_on_edge(
    edge: &Edge,
    sas: &ShapeAnalysisSurface,
    crv2d: &HCurve2d,
    param: f64,
) -> Option<Pnt> {
    if bt::same_parameter(edge) {
        if let Ok((Some(c3d), _, _)) = bt::curve_transformed(edge) {
            return c3d.value(param).ok();
        }
    }
    let p2d = crv2d.value(param).ok()?;
    Some(sas.value(p2d.x(), p2d.y()))
}

fn select_int_pnt(inter: &GInter) -> Option<(IntersectionPoint, Transition, Transition)> {
    let first = inter.point(1).ok()?;
    let mut ip = *first;
    let mut tr1 = *ip.transition_of_first();
    let mut tr2 = *ip.transition_of_second();
    if inter.nb_points().unwrap_or(0) == 2 {
        for j in 1..=2 {
            if let Ok(ipt) = inter.point(j) {
                if ipt.transition_of_first().position_on_curve() == Position::Middle
                    && ipt.transition_of_second().position_on_curve() == Position::Middle
                {
                    ip = *ipt;
                    tr1 = *ip.transition_of_first();
                    tr2 = *ip.transition_of_second();
                    break;
                }
            }
        }
    }
    Some((ip, tr1, tr2))
}

/// `ShapeFix_IntersectionTool`.
#[derive(Clone)]
pub struct ShapeFixIntersectionTool {
    context: Option<ShapeBuildReShape>,
    preci: f64,
    max_tol: f64,
}

impl ShapeFixIntersectionTool {
    pub fn new(context: Option<ShapeBuildReShape>, preci: f64, max_tol: f64) -> Self {
        Self {
            context,
            preci,
            max_tol,
        }
    }

    pub fn context(&self) -> Option<&ShapeBuildReShape> {
        self.context.as_ref()
    }

    pub fn context_mut(&mut self) -> Option<&mut ShapeBuildReShape> {
        self.context.as_mut()
    }

    pub fn take_context(&mut self) -> Option<ShapeBuildReShape> {
        self.context.take()
    }

    pub fn precision(&self) -> f64 {
        self.preci
    }

    /// `ShapeFix_IntersectionTool::SplitEdge`.
    pub fn split_edge(
        &self,
        edge: &Edge,
        param: f64,
        vert: &Vertex,
        face: &Face,
        preci: f64,
    ) -> Option<(Edge, Edge)> {
        let sae = ShapeAnalysisEdge::new();
        let v1 = sae.first_vertex(edge);
        let v2 = sae.last_vertex(edge);
        if v1.as_shape().is_same(vert.as_shape()) || v2.as_shape().is_same(vert.as_shape()) {
            return None;
        }
        let (Some(c2d), a, b) = sae.pcurve_face(edge, face, true) else {
            return None;
        };
        if (a - param).abs() < 0.01 * preci || (b - param).abs() < 0.01 * preci {
            return None;
        }
        let p1 = if bt::same_parameter(edge) && !bt::degenerated(edge) {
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
        if p1.distance(&p2) > preci {
            let _ = builder.update_vertex_tol(vert, p1.distance(&p2));
        }

        let mut tp = TransferParametersProj::new();
        tp.set_max_tolerance(preci);
        tp.init(edge, face);
        let (first, last) = if a < b { (a, b) } else { (b, a) };

        let sbe = ShapeBuildEdge;
        let orient = edge.as_shape().orientation();
        let mut we = edge.clone();
        we.set_orientation(Orientation::Forward);

        let mut v_rev = vert.clone();
        v_rev.set_orientation(Orientation::Reversed);
        let mut new_e1 =
            sbe.copy_replace_vertices(&we, sae.first_vertex(&we).as_shape(), v_rev.as_shape());
        sbe.copy_pcurves(&new_e1, &we);
        tp.transfer_range(&new_e1, first, param, true);
        let _ = builder.same_range(&new_e1, false);
        let _ = builder.same_parameter(&new_e1, false);

        let mut v_fwd = vert.clone();
        v_fwd.set_orientation(Orientation::Forward);
        let mut new_e2 =
            sbe.copy_replace_vertices(&we, v_fwd.as_shape(), sae.last_vertex(&we).as_shape());
        sbe.copy_pcurves(&new_e2, &we);
        tp.transfer_range(&new_e2, param, last, true);
        let _ = builder.same_range(&new_e2, false);
        let _ = builder.same_parameter(&new_e2, false);

        new_e1.set_orientation(orient);
        new_e2.set_orientation(orient);
        if orient == Orientation::Reversed {
            std::mem::swap(&mut new_e1, &mut new_e2);
        }
        Some((new_e1, new_e2))
    }

    /// `ShapeFix_IntersectionTool::CutEdge`.
    pub fn cut_edge(&self, edge: &Edge, pend: f64, cut: f64, face: &Face) -> (bool, bool) {
        if (cut - pend).abs() < 10.0 * precision::p_confusion() {
            return (false, false);
        }
        let a_range = (cut - pend).abs();
        let (a, b) = bt::range(edge);
        let mut is_cut_line = false;

        if !bt::same_parameter(edge) {
            let sae = ShapeAnalysisEdge::new();
            if let (Some(crv), fp, lp) = sae.pcurve_face(edge, face, false) {
                if let Curve2d::Trimmed(tc) = crv.as_ref() {
                    if matches!(tc.basis_curve().as_ref(), Curve2d::Line(_)) {
                        let builder = Builder;
                        let _ = builder.range(edge, pend.min(cut), pend.max(cut), false);
                        if (pend - lp).abs() < precision::p_confusion() {
                            let cut3d = (cut - fp) * (b - a) / (lp - fp);
                            let _ = builder.range(edge, a + cut3d, b, true);
                            is_cut_line = true;
                        } else if (pend - fp).abs() < precision::p_confusion() {
                            let cut3d = (lp - cut) * (b - a) / (lp - fp);
                            let _ = builder.range(edge, a, b - cut3d, true);
                            is_cut_line = true;
                        }
                        return (true, is_cut_line);
                    }
                }
            }
            return (false, false);
        }

        if ((a - b).abs() - a_range).abs() < precision::p_confusion() {
            return (false, false);
        }
        let _ = Builder.range(edge, pend.min(cut), pend.max(cut), false);
        (true, is_cut_line)
    }

    fn split_edge1(
        &mut self,
        sewd: &mut WireData,
        face: &Face,
        num: i32,
        param: f64,
        vert: &Vertex,
        preci: f64,
        boxes: &mut HashMap<(usize, usize), BndBox2d>,
    ) -> bool {
        if num <= 0 || num > sewd.nb_edges() {
            return false;
        }
        let edge = sewd.edge(num);
        let Some((new_e1, new_e2)) = self.split_edge(&edge, param, vert, face, preci) else {
            return false;
        };
        let mut wd = WireData::new();
        wd.add_edge(&new_e1, 0);
        wd.add_edge(&new_e2, 0);
        let wire = wd.wire();
        if let Some(ctx) = self.context.as_mut() {
            ctx.replace(edge.as_shape(), wire.as_shape());
        }
        let mut exp = Explorer::find(wire.as_shape(), ShapeEnum::Edge);
        while exp.more() {
            if let Ok(e) = Edge::try_from(exp.current().clone()) {
                brep_tools::update(e.as_shape());
            }
            exp.next();
        }
        sewd.set(&new_e1, num);
        if num == sewd.nb_edges() {
            sewd.add_edge(&new_e2, 0);
        } else {
            sewd.add_edge(&new_e2, num + 1);
        }
        boxes.remove(&shape_key(edge.as_shape()));
        add_edge_box(&new_e1, face, boxes);
        add_edge_box(&new_e2, face, boxes);
        true
    }

    fn union_vertexes(
        &mut self,
        _sewd: &mut WireData,
        edge1: &Edge,
        edge2: &Edge,
        _num2: i32,
        _boxes: &mut HashMap<(usize, usize), BndBox2d>,
        _b2: &BndBox2d,
    ) -> bool {
        let sae = ShapeAnalysisEdge::new();
        let builder = Builder;
        let vf1 = sae.first_vertex(edge1);
        let vl1 = sae.last_vertex(edge1);
        let vf2 = sae.first_vertex(edge2);
        let vl2 = sae.last_vertex(edge2);
        let pvf1 = bt::pnt(&vf1);
        let pvl1 = bt::pnt(&vl1);
        let pvf2 = bt::pnt(&vf2);
        let pvl2 = bt::pnt(&vl2);
        let d_ff = pvf1.distance(&pvf2);
        let d_fl = pvf1.distance(&pvl2);
        let d_lf = pvl1.distance(&pvf2);
        let d_ll = pvl1.distance(&pvl2);
        let dmin = d_ff.min(d_fl).min(d_lf).min(d_ll);
        if dmin > self.max_tol {
            return false;
        }
        let (v_keep, v_rem) = if d_ff == dmin {
            (&vf1, &vf2)
        } else if d_fl == dmin {
            (&vf1, &vl2)
        } else if d_lf == dmin {
            (&vl1, &vf2)
        } else {
            (&vl1, &vl2)
        };
        if v_keep.as_shape().is_same(v_rem.as_shape()) {
            return false;
        }
        let new_tol = bt::tolerance_vertex(v_keep).max(bt::tolerance_vertex(v_rem) + dmin);
        if new_tol > self.max_tol {
            return false;
        }
        let _ = builder.update_vertex_tol(v_keep, new_tol);
        if let Some(ctx) = self.context.as_mut() {
            let mut vr = v_keep.clone();
            vr.set_orientation(v_rem.as_shape().orientation());
            ctx.replace(v_rem.as_shape(), vr.as_shape());
        }
        true
    }

    fn find_vert_and_split_edge(
        &mut self,
        param1: f64,
        edge1: &Edge,
        edge2: &Edge,
        crv1: &HCurve2d,
        max_tol_vert: &mut f64,
        num1: &mut i32,
        sewd: &mut WireData,
        face: &Face,
        boxes: &mut HashMap<(usize, usize), BndBox2d>,
        a_tmp_key: bool,
    ) -> bool {
        let sae = ShapeAnalysisEdge::new();
        let Ok(Some(surf)) = bt::surface_transformed(face) else {
            return false;
        };
        let sas = ShapeAnalysisSurface::new(surf);
        let Some(pi1) = get_point_on_edge(edge1, &sas, crv1, param1) else {
            return false;
        };
        let v1 = sae.first_vertex(edge2);
        let v2 = sae.last_vertex(edge2);
        let pv1 = bt::pnt(&v1);
        let pv2 = bt::pnt(&v2);
        let v11 = sae.first_vertex(edge1);
        let v12 = sae.last_vertex(edge1);
        let mut need_split = true;
        let (v, tol_v) = if pi1.distance(&pv1) < pi1.distance(&pv2) {
            if v1.as_shape().is_same(v11.as_shape()) || v1.as_shape().is_same(v12.as_shape()) {
                need_split = false;
            }
            let t = ((pi1.distance(&pv1) / 2.0) * 1.00001).max(bt::tolerance_vertex(&v1));
            (v1, t)
        } else {
            if v2.as_shape().is_same(v11.as_shape()) || v2.as_shape().is_same(v12.as_shape()) {
                need_split = false;
            }
            let t = ((pi1.distance(&pv2) / 2.0) * 1.00001).max(bt::tolerance_vertex(&v2));
            (v2, t)
        };
        if (need_split || a_tmp_key)
            && self.split_edge1(sewd, face, *num1, param1, &v, tol_v, boxes)
        {
            let _ = Builder.update_vertex_tol(&v, tol_v);
            *max_tol_vert = max_tol_vert.max(tol_v);
            *num1 -= 1;
            return true;
        }
        false
    }

    /// `ShapeFix_IntersectionTool::FixSelfIntersectWire`.
    pub fn fix_self_intersect_wire(
        &mut self,
        sewd: &mut WireData,
        face: &Face,
    ) -> (bool, i32, i32, i32) {
        let (mut nb_split, mut nb_cut, mut nb_removed) = (0, 0, 0);
        if self.context.is_none() || face.is_null() {
            return (false, nb_split, nb_cut, nb_removed);
        }
        let sf = self
            .context
            .as_mut()
            .unwrap()
            .apply(face.as_shape(), ShapeEnum::Shape);
        let mut max_tol_vert = 0.0f64;
        let mut exp = Explorer::find(&sf, ShapeEnum::Vertex);
        while exp.more() {
            if let Ok(v) = Vertex::try_from(exp.current().clone()) {
                max_tol_vert = max_tol_vert.max(bt::tolerance_vertex(&v));
            }
            exp.next();
        }
        max_tol_vert = max_tol_vert.min(self.max_tol);

        let sae = ShapeAnalysisEdge::new();
        let mut boxes = HashMap::new();
        create_boxes_2d(sewd, face, &mut boxes);
        let Ok(Some(surf)) = bt::surface_transformed(face) else {
            return (false, nb_split, nb_cut, nb_removed);
        };
        let sas = ShapeAnalysisSurface::new(surf);
        let mut nb_replaced = 0;

        let mut num1 = 1;
        while num1 < sewd.nb_edges() && nb_split < 30 {
            let mut num2 = num1 + 2;
            while num2 <= sewd.nb_edges() && nb_split < 30 {
                if num1 == 1 && num2 == sewd.nb_edges() {
                    num2 += 1;
                    continue;
                }
                let edge1 = sewd.edge(num1);
                let edge2 = sewd.edge(num2);
                if edge1.as_shape().is_same(edge2.as_shape())
                    || bt::degenerated(&edge1)
                    || bt::degenerated(&edge2)
                {
                    num2 += 1;
                    continue;
                }
                let Some(b1) = boxes.get(&shape_key(edge1.as_shape())).cloned() else {
                    num2 += 1;
                    continue;
                };
                let Some(b2) = boxes.get(&shape_key(edge2.as_shape())).cloned() else {
                    num2 += 1;
                    continue;
                };
                if !b1.is_out(&b2) {
                    let (Some(crv1), a1, b1p) = sae.pcurve_face(&edge1, face, false) else {
                        return (false, nb_split, nb_cut, nb_removed);
                    };
                    let (Some(crv2), a2, b2p) = sae.pcurve_face(&edge2, face, false) else {
                        return (false, nb_split, nb_cut, nb_removed);
                    };
                    let tolint = 1.0e-10;
                    let (Ok(c1), Ok(c2)) =
                        (Geom2dAdaptorCurve::new(&crv1), Geom2dAdaptorCurve::new(&crv2))
                    else {
                        num2 += 1;
                        continue;
                    };
                    let (Ok(pa1), Ok(pb1), Ok(pa2), Ok(pb2)) = (
                        crv1.value(a1),
                        crv1.value(b1p),
                        crv2.value(a2),
                        crv2.value(b2p),
                    ) else {
                        num2 += 1;
                        continue;
                    };
                    let d1 = Domain::new(&pa1, a1, tolint, &pb1, b1p, tolint);
                    let d2 = Domain::new(&pa2, a2, tolint, &pb2, b2p, tolint);
                    let mut inter = GInter::new();
                    if inter
                        .perform_domains(&c1, &d1, &c2, &d2, tolint, tolint)
                        .is_err()
                        || !inter.is_done()
                    {
                        num2 += 1;
                        continue;
                    }
                    let nbp = inter.nb_points().unwrap_or(0);
                    if nbp > 0 && nbp < 3 {
                        let Some((ip, tr1, tr2)) = select_int_pnt(&inter) else {
                            num2 += 1;
                            continue;
                        };
                        let p1_mid = tr1.position_on_curve() == Position::Middle;
                        let p2_mid = tr2.position_on_curve() == Position::Middle;
                        if p1_mid && p2_mid {
                            let param1 = ip.param_on_first();
                            let param2 = ip.param_on_second();
                            let (Some(pi1), Some(pi2)) = (
                                get_point_on_edge(&edge1, &sas, &crv1, param1),
                                get_point_on_edge(&edge2, &sas, &crv2, param2),
                            ) else {
                                num2 += 1;
                                continue;
                            };
                            let builder = Builder;
                            let mut v = Vertex::default();
                            let mut tol_v = 0.0;
                            let mut modif_e1 = false;
                            let vf1 = sae.first_vertex(&edge1);
                            let vl1 = sae.last_vertex(&edge1);
                            let d1a = pi1.distance(&bt::pnt(&vf1));
                            let d2a = pi1.distance(&bt::pnt(&vl1));
                            let dmin = d1a.min(d2a);
                            if d1a != d2a && dmin < max_tol_vert {
                                if d1a < d2a {
                                    tol_v = (d1a * 1.00001).max(bt::tolerance_vertex(&vf1));
                                    let _ = builder.update_vertex_tol(&vf1, tol_v);
                                    v = vf1;
                                } else {
                                    tol_v = (d2a * 1.00001).max(bt::tolerance_vertex(&vl1));
                                    let _ = builder.update_vertex_tol(&vl1, tol_v);
                                    v = vl1;
                                }
                                let pend = if (a1 - param1).abs() > (b1p - param1).abs() {
                                    a1
                                } else {
                                    b1p
                                };
                                let (mc, _) = self.cut_edge(&edge1, pend, param1, face);
                                modif_e1 = mc;
                                if modif_e1 {
                                    nb_cut += 1;
                                }
                                modif_e1 = modif_e1 || dmin < precision::confusion();
                            }
                            let mut modif_e2 = false;
                            let vf2 = sae.first_vertex(&edge2);
                            let vl2 = sae.last_vertex(&edge2);
                            let d1b = pi2.distance(&bt::pnt(&vf2));
                            let d2b = pi2.distance(&bt::pnt(&vl2));
                            let dmin2 = d1b.min(d2b);
                            if d1b != d2b && dmin2 < max_tol_vert {
                                if d1b < d2b {
                                    tol_v = (d1b * 1.00001).max(bt::tolerance_vertex(&vf2));
                                    let _ = builder.update_vertex_tol(&vf2, tol_v);
                                    v = vf2;
                                } else {
                                    tol_v = (d2b * 1.00001).max(bt::tolerance_vertex(&vl2));
                                    let _ = builder.update_vertex_tol(&vl2, tol_v);
                                    v = vl2;
                                }
                                let pend = if (a2 - param2).abs() > (b2p - param2).abs() {
                                    a2
                                } else {
                                    b2p
                                };
                                let (mc, _) = self.cut_edge(&edge2, pend, param2, face);
                                modif_e2 = mc;
                                if modif_e2 {
                                    nb_cut += 1;
                                }
                                modif_e2 = modif_e2 || dmin2 < precision::confusion();
                            }
                            if modif_e1 && !modif_e2 {
                                if self.split_edge1(sewd, face, num2, param2, &v, tol_v, &mut boxes)
                                {
                                    nb_split += 1;
                                    continue;
                                }
                            } else if !modif_e1 && modif_e2 {
                                if self.split_edge1(sewd, face, num1, param1, &v, tol_v, &mut boxes)
                                {
                                    nb_split += 1;
                                    num1 -= 1;
                                    break;
                                }
                            } else if !modif_e1 && !modif_e2 {
                                let p0 = Pnt::new(
                                    (pi1.x() + pi2.x()) / 2.0,
                                    (pi1.y() + pi2.y()) / 2.0,
                                    (pi1.z() + pi2.z()) / 2.0,
                                );
                                tol_v = ((pi1.distance(&pi2) / 2.0) * 1.00001)
                                    .max(precision::confusion());
                                v = builder.make_vertex(&p0, tol_v);
                                max_tol_vert = max_tol_vert.max(tol_v);
                                let s2 = self.split_edge1(
                                    sewd, face, num2, param2, &v, tol_v, &mut boxes,
                                );
                                if s2 {
                                    nb_split += 1;
                                    num2 -= 1;
                                }
                                if self.split_edge1(sewd, face, num1, param1, &v, tol_v, &mut boxes)
                                {
                                    nb_split += 1;
                                    num1 -= 1;
                                    break;
                                }
                                if s2 {
                                    continue;
                                }
                            }
                        } else if p1_mid && !p2_mid {
                            let param1 = ip.param_on_first();
                            if self.find_vert_and_split_edge(
                                param1,
                                &edge1,
                                &edge2,
                                &crv1,
                                &mut max_tol_vert,
                                &mut num1,
                                sewd,
                                face,
                                &mut boxes,
                                false,
                            ) {
                                nb_split += 1;
                                break;
                            }
                        } else if !p1_mid && p2_mid {
                            let param2 = ip.param_on_second();
                            if self.find_vert_and_split_edge(
                                param2,
                                &edge2,
                                &edge1,
                                &crv2,
                                &mut max_tol_vert,
                                &mut num2,
                                sewd,
                                face,
                                &mut boxes,
                                false,
                            ) {
                                nb_split += 1;
                                continue;
                            }
                        } else if self.union_vertexes(sewd, &edge1, &edge2, num2, &mut boxes, &b2) {
                            nb_replaced += 1;
                        }
                    }
                }
                num2 += 1;
            }
            num1 += 1;
        }

        let is_done = nb_split > 0 || nb_cut > 0 || nb_replaced > 0 || nb_removed > 0;
        if is_done {
            nb_removed = 0;
        }
        (is_done, nb_split, nb_cut, nb_removed)
    }

    /// `ShapeFix_IntersectionTool::FixIntersectingWires`.
    pub fn fix_intersecting_wires(&mut self, face: &mut Face) -> bool {
        if self.context.is_none() || face.is_null() {
            return false;
        }
        let mut wires: Vec<Wire> = Vec::new();
        let mut exp_w = Explorer::find(face.as_shape(), ShapeEnum::Wire);
        while exp_w.more() {
            if let Ok(w) = Wire::try_from(exp_w.current().clone()) {
                wires.push(w);
            }
            exp_w.next();
        }
        if wires.len() < 2 {
            return false;
        }
        let mut modified = false;
        let sae = ShapeAnalysisEdge::new();
        let mut boxes = HashMap::new();
        let mut wire_datas: Vec<WireData> = wires
            .iter()
            .map(|w| {
                let (wd, _) = WireData::from_wire(w, true, true);
                create_boxes_2d(&wd, face, &mut boxes);
                wd
            })
            .collect();

        let Ok(Some(surf)) = bt::surface_transformed(face) else {
            return false;
        };
        let sas = ShapeAnalysisSurface::new(surf);

        for i in 0..wire_datas.len() {
            for j in (i + 1)..wire_datas.len() {
                let mut e1_idx = 1;
                while e1_idx <= wire_datas[i].nb_edges() {
                    let mut e2_idx = 1;
                    while e2_idx <= wire_datas[j].nb_edges() {
                        let e1 = wire_datas[i].edge(e1_idx);
                        let e2 = wire_datas[j].edge(e2_idx);
                        if e1.as_shape().is_same(e2.as_shape())
                            || bt::degenerated(&e1)
                            || bt::degenerated(&e2)
                        {
                            e2_idx += 1;
                            continue;
                        }
                        let (Some(b1), Some(b2)) = (
                            boxes.get(&shape_key(e1.as_shape())).cloned(),
                            boxes.get(&shape_key(e2.as_shape())).cloned(),
                        ) else {
                            e2_idx += 1;
                            continue;
                        };
                        if !b1.is_out(&b2) {
                            let (Some(c1), a1, b1p) = sae.pcurve_face(&e1, face, false) else {
                                e2_idx += 1;
                                continue;
                            };
                            let (Some(c2), a2, b2p) = sae.pcurve_face(&e2, face, false) else {
                                e2_idx += 1;
                                continue;
                            };
                            let tolint = 1.0e-10;
                            let (Ok(ac1), Ok(ac2)) =
                                (Geom2dAdaptorCurve::new(&c1), Geom2dAdaptorCurve::new(&c2))
                            else {
                                e2_idx += 1;
                                continue;
                            };
                            let (Ok(pa1), Ok(pb1), Ok(pa2), Ok(pb2)) =
                                (c1.value(a1), c1.value(b1p), c2.value(a2), c2.value(b2p))
                            else {
                                e2_idx += 1;
                                continue;
                            };
                            let d1 = Domain::new(&pa1, a1, tolint, &pb1, b1p, tolint);
                            let d2 = Domain::new(&pa2, a2, tolint, &pb2, b2p, tolint);
                            let mut inter = GInter::new();
                            if inter
                                .perform_domains(&ac1, &d1, &ac2, &d2, tolint, tolint)
                                .is_ok()
                                && inter.is_done()
                                && inter.nb_points().unwrap_or(0) > 0
                            {
                                if let Some((ip, tr1, tr2)) = select_int_pnt(&inter) {
                                    if tr1.position_on_curve() == Position::Middle
                                        && tr2.position_on_curve() == Position::Middle
                                    {
                                        if let (Some(p1), Some(p2)) = (
                                            get_point_on_edge(
                                                &e1,
                                                &sas,
                                                &c1,
                                                ip.param_on_first(),
                                            ),
                                            get_point_on_edge(
                                                &e2,
                                                &sas,
                                                &c2,
                                                ip.param_on_second(),
                                            ),
                                        ) {
                                            let p0 = Pnt::new(
                                                (p1.x() + p2.x()) / 2.0,
                                                (p1.y() + p2.y()) / 2.0,
                                                (p1.z() + p2.z()) / 2.0,
                                            );
                                            let tol = ((p1.distance(&p2) / 2.0) * 1.00001)
                                                .max(precision::confusion());
                                            let v = Builder.make_vertex(&p0, tol);
                                            let mut wd1 = wire_datas[i].clone();
                                            let s1 = self.split_edge1(
                                                &mut wd1,
                                                face,
                                                e1_idx,
                                                ip.param_on_first(),
                                                &v,
                                                tol,
                                                &mut boxes,
                                            );
                                            wire_datas[i] = wd1;
                                            let mut wd2 = wire_datas[j].clone();
                                            let s2 = self.split_edge1(
                                                &mut wd2,
                                                face,
                                                e2_idx,
                                                ip.param_on_second(),
                                                &v,
                                                tol,
                                                &mut boxes,
                                            );
                                            wire_datas[j] = wd2;
                                            if s1 || s2 {
                                                modified = true;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        e2_idx += 1;
                    }
                    e1_idx += 1;
                }
            }
        }
        if modified {
            if let Some(ctx) = self.context.as_mut() {
                for (orig, wd) in wires.iter().zip(wire_datas.iter()) {
                    ctx.replace(orig.as_shape(), wd.wire().as_shape());
                }
                if let Ok(nf) = Face::try_from(ctx.apply(face.as_shape(), ShapeEnum::Shape)) {
                    *face = nf;
                }
            }
        }
        modified
    }
}
