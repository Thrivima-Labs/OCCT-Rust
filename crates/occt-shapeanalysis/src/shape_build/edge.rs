//! Port of `ShapeBuild_Edge.{hxx,cxx}`.

use std::sync::Arc;

use occt_brepbuilder::MakeEdge;
use occt_brepbuilder2::brep_lib::curves as bl_curves;
use occt_convert::geom2d_convert;
use occt_geom::geom2d::{self, Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{Curve, GeomCurve, HCurve, HSurface};
use occt_gp::{elclib, Dir2d, GTrsf2d, Lin2d, Pnt2d, precision, Trsf2d, TrsfForm, Vec2d};
use occt_topo::brep::tool as bt;
use occt_topo::brep::CurveRepresentation;
use occt_topo::top_exp;
use occt_topo::topods::{Edge, Face, Iterator as TIter, Shape};
use occt_topo::{Builder, Location, Orientation};

use crate::Result;

/// `ShapeBuild_Edge`: low-level edge construction and manipulation utilities.
#[derive(Clone, Copy, Debug, Default)]
pub struct ShapeBuildEdge;

fn adjust_by_period(val: f64, to_val: f64, period: f64) -> f64 {
    let diff = val - to_val;
    let d = diff.abs();
    let p = period.abs();
    if d <= 0.5 * p {
        return 0.0;
    }
    if p < 1e-100 {
        return diff;
    }
    (if diff > 0.0 { -p } else { p }) * ((d / p + 0.5) as i32 as f64)
}

fn is_periodic_3d(curve: &HCurve) -> bool {
    let mut cur = curve;
    loop {
        match cur.as_ref() {
            Curve::Offset(o) => cur = o.basis_curve(),
            Curve::Trimmed(t) => cur = t.basis_curve(),
            _ => return cur.is_periodic(),
        }
    }
}

fn is_periodic_2d(curve: &HCurve2d) -> bool {
    let mut cur = curve;
    loop {
        match cur.as_ref() {
            Curve2d::Offset(o) => cur = o.basis_curve(),
            Curve2d::Trimmed(t) => cur = t.basis_curve(),
            _ => return cur.is_periodic(),
        }
    }
}

fn same_surface(a: Option<&HSurface>, b: Option<&HSurface>) -> bool {
    match (a, b) {
        (None, None) => true,
        (Some(x), Some(y)) => Arc::ptr_eq(x, y),
        _ => false,
    }
}

fn count_pcurves(edge: &Edge, face: &Face) -> i32 {
    let (s, l_face) = bt::surface(face);
    let l = l_face.predivided(edge.as_shape().location());
    let Some(te) = edge.tshape().and_then(|t| t.edge_data()) else {
        return 0;
    };
    for cr in &te.curves {
        if cr.is_gcurve() && cr.is_curve_on_surface_sl(s.as_ref(), &l) {
            return if cr.is_curve_on_closed_surface() { 2 } else { 1 };
        }
    }
    0
}

impl ShapeBuildEdge {
    pub fn new() -> Self {
        Self
    }

    pub fn copy_replace_vertices(&self, edge: &Edge, v1: &Shape, v2: &Shape) -> Edge {
        let mut nm_vertices = Vec::new();
        let mut new_v1 = v1.clone();
        let mut new_v2 = v2.clone();
        if new_v1.is_null() || new_v2.is_null() {
            let cum_ori = matches!(edge.as_shape().orientation(), Orientation::Forward | Orientation::Reversed);
            let mut it = TIter::new(edge.as_shape(), cum_ori, true);
            while it.more() {
                let v = it.value().clone();
                it.next();
                match v.orientation() {
                    Orientation::Forward => {
                        if new_v1.is_null() {
                            new_v1 = v;
                        }
                    }
                    Orientation::Reversed => {
                        if new_v2.is_null() {
                            new_v2 = v;
                        }
                    }
                    _ if v1.is_null() && v2.is_null() => nm_vertices.push(v),
                    _ => {}
                }
            }
        }
        new_v1.set_orientation(Orientation::Forward);
        new_v2.set_orientation(Orientation::Reversed);

        let e = Edge::try_from(edge.as_shape().empty_copied()).expect("EmptyCopied of edge is edge");
        let b = Builder;
        if !new_v1.is_null() {
            let _ = b.add(e.as_shape(), &new_v1);
        }
        if !new_v2.is_null() {
            let _ = b.add(e.as_shape(), &new_v2);
        }
        for v in nm_vertices {
            let _ = b.add(e.as_shape(), &v);
        }
        self.copy_ranges(&e, edge, 0.0, 1.0);
        e
    }

    pub fn copy_ranges(&self, toedge: &Edge, fromedge: &Edge, alpha: f64, beta: f64) {
        let from_curves = match fromedge.tshape().and_then(|t| t.edge_data()) {
            Some(te) => te.curves.clone(),
            None => return,
        };
        let Some(to_ts) = toedge.tshape() else { return };
        let Some(mut to_te) = to_ts.edge_data_mut() else { return };

        let mut reset_flags = false;
        for from_cr in &from_curves {
            if !from_cr.is_gcurve() {
                continue;
            }
            let is_c3d = from_cr.is_curve3d();
            if is_c3d {
                if from_cr.curve3d().is_none() {
                    continue;
                }
            } else if from_cr.pcurve().is_none() || !from_cr.is_curve_on_surface() {
                continue;
            }
            let (surf, loc) = if is_c3d {
                (None, Location::default())
            } else {
                (from_cr.surface().cloned(), from_cr.location().clone())
            };
            for to_cr in to_te.curves.iter_mut() {
                if !to_cr.is_gcurve() {
                    continue;
                }
                if is_c3d {
                    if !to_cr.is_curve3d() {
                        continue;
                    }
                } else if !to_cr.is_curve_on_surface()
                    || !same_surface(surf.as_ref(), to_cr.surface())
                    || loc != *to_cr.location()
                {
                    continue;
                }
                let (first, last) = from_cr.range();
                let len = last - first;
                let mut new_f = first + alpha * len;
                let mut new_l = first + beta * len;

                let mut period = 1.0;
                let mut crv_f = 0.0;
                let mut crv_l = 1.0;
                let mut do_check = false;
                if is_c3d {
                    if let Some(c3d) = to_cr.curve3d() {
                        if is_periodic_3d(c3d) {
                            if let Ok(p) = c3d.period() {
                                period = p;
                                crv_f = c3d.first_parameter();
                                crv_l = c3d.last_parameter();
                                do_check = true;
                            }
                        }
                    }
                } else if let Some(c2d) = to_cr.pcurve() {
                    if is_periodic_2d(c2d) {
                        if let Ok(p) = c2d.period() {
                            period = p;
                            crv_f = c2d.first_parameter();
                            crv_l = c2d.last_parameter();
                            do_check = true;
                        }
                    }
                }
                if do_check
                    && (((new_f - crv_f).abs() > precision::p_confusion() && new_f < crv_f) || new_f >= crv_l)
                {
                    let shift = adjust_by_period(new_f, 0.5 * (crv_f + crv_l), period);
                    new_f += shift;
                    new_l += shift;
                    reset_flags = true;
                }
                to_cr.set_range(new_f, new_l);
                break;
            }
        }
        drop(to_te);
        if reset_flags {
            let b = Builder;
            let _ = b.same_range(toedge, false);
            let _ = b.same_parameter(toedge, false);
        }
    }

    pub fn set_range_3d(&self, edge: &Edge, first: f64, last: f64) {
        if let Some(ts) = edge.tshape() {
            if let Some(mut te) = ts.edge_data_mut() {
                for cr in te.curves.iter_mut() {
                    if cr.is_curve3d() {
                        cr.set_range(first, last);
                        break;
                    }
                }
            }
        }
    }

    pub fn copy_pcurves(&self, toedge: &Edge, fromedge: &Edge) {
        let from_loc = fromedge.as_shape().location().clone();
        let to_loc = toedge.as_shape().location().clone();
        let from_curves = match fromedge.tshape().and_then(|t| t.edge_data()) {
            Some(te) => te.curves.clone(),
            None => return,
        };
        let Some(to_ts) = toedge.tshape() else { return };
        let Some(mut to_te) = to_ts.edge_data_mut() else { return };

        for from_cr in &from_curves {
            if !from_cr.is_gcurve() || !from_cr.is_curve_on_surface() {
                continue;
            }
            let surf = from_cr.surface().cloned();
            let loc = from_cr.location().clone();
            let mut found_idx = None;
            for (i, to_cr) in to_te.curves.iter().enumerate() {
                if to_cr.is_gcurve()
                    && to_cr.is_curve_on_surface()
                    && same_surface(surf.as_ref(), to_cr.surface())
                    && loc == *to_cr.location()
                {
                    found_idx = Some(i);
                    break;
                }
            }
            let idx = match found_idx {
                Some(i) => i,
                None => {
                    to_te.curves.push(from_cr.clone());
                    to_te.curves.len() - 1
                }
            };
            let new_loc = from_loc.multiplied(&loc).predivided(&to_loc);
            let pc_copy = from_cr.pcurve().map(|c| Arc::new((**c).clone()));
            let pc2_copy = if from_cr.is_curve_on_closed_surface() {
                from_cr.pcurve2().map(|c| Arc::new((**c).clone()))
            } else {
                None
            };
            let target = &mut to_te.curves[idx];
            if let Some(pc) = pc_copy {
                match target {
                    CurveRepresentation::CurveOnSurface { pcurve, g, .. } => {
                        *pcurve = pc;
                        g.location = new_loc;
                    }
                    CurveRepresentation::CurveOnClosedSurface { pcurve, pcurve2, g, .. } => {
                        *pcurve = pc;
                        if let Some(pc2) = pc2_copy {
                            *pcurve2 = pc2;
                        }
                        g.location = new_loc;
                    }
                    _ => {}
                }
            }
        }
    }

    pub fn copy(&self, edge: &Edge, sharepcurves: bool) -> Edge {
        let null = Shape::default();
        let newedge = self.copy_replace_vertices(edge, &null, &null);
        if !sharepcurves {
            self.copy_pcurves(&newedge, edge);
        }
        newedge
    }

    pub fn remove_pcurve_face(&self, edge: &Edge, face: &Face) {
        let b = Builder;
        if bt::is_closed_on_face(edge, face) {
            let _ = b.update_edge_pcurves_face(edge, None, None, face, 0.0);
        } else {
            let _ = b.update_edge_pcurve_face(edge, None, face, 0.0);
        }
    }

    pub fn remove_pcurve_surface(&self, edge: &Edge, surf: &HSurface, loc: &Location) {
        let b = Builder;
        if bt::is_closed_on_surface(edge, Some(surf), loc) {
            let _ = b.update_edge_pcurves(edge, None, None, Some(surf), loc, 0.0);
        } else {
            let _ = b.update_edge_pcurve(edge, None, Some(surf), loc, 0.0);
        }
    }

    pub fn replace_pcurve(&self, edge: &Edge, pcurve: HCurve2d, face: &Face) {
        let b = Builder;
        let mut edgerev = edge.clone();
        edgerev.reverse();
        let mut f = face.clone();
        f.set_orientation(Orientation::Forward);
        let (pcurve0, _, _, _) = bt::curve_on_surface(edge, &f);
        let (c2d, first, last, _) = bt::curve_on_surface(&edgerev, &f);
        let same_pc = match (&pcurve0, &c2d) {
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            (None, None) => true,
            _ => false,
        };
        if c2d.is_none() || same_pc {
            let _ = b.update_edge_pcurve_face(edge, Some(pcurve), face, 0.0);
        } else if edge.as_shape().orientation() == Orientation::Forward {
            let _ = b.update_edge_pcurves_face(edge, Some(pcurve), c2d, face, 0.0);
        } else {
            let _ = b.update_edge_pcurves_face(edge, c2d, Some(pcurve), face, 0.0);
        }
        let _ = b.range_face(edge, face, first, last);
    }

    pub fn reassign_pcurve(&self, edge: &Edge, old: &Face, sub: &Face) -> bool {
        let mut npcurves = count_pcurves(edge, old);
        let (pc, f, l, _) = bt::curve_on_surface(edge, old);
        let Some(pc) = pc else { return false };
        if npcurves == 0 {
            npcurves = 1;
        }
        let b = Builder;
        let mut f_out = f;
        let mut l_out = l;
        if npcurves > 1 {
            let mut erev = edge.clone();
            erev.reverse();
            let (pc2, f2, l2, _) = bt::curve_on_surface(&erev, old);
            f_out = f2;
            l_out = l2;
            let _ = b.update_edge_pcurve_face(edge, pc2, old, 0.0);
            let _ = b.range_face(edge, old, f2, l2);
        } else {
            self.remove_pcurve_face(edge, old);
        }

        let npcs = count_pcurves(edge, sub);
        if npcs < 1 {
            let _ = b.update_edge_pcurve_face(edge, Some(pc), sub, 0.0);
        } else {
            let mut erev = edge.clone();
            erev.reverse();
            let (pcs, _, _, _) = bt::curve_on_surface(&erev, sub);
            if edge.as_shape().orientation() == Orientation::Reversed {
                let _ = b.update_edge_pcurves_face(edge, pcs, Some(pc), sub, 0.0);
            } else {
                let _ = b.update_edge_pcurves_face(edge, Some(pc), pcs, sub, 0.0);
            }
        }
        let _ = b.range_face(edge, sub, f_out, l_out);
        true
    }

    pub fn transform_pcurve(
        &self,
        pcurve: &HCurve2d,
        trans: &Trsf2d,
        u_fact: f64,
        a_first: &mut f64,
        a_last: &mut f64,
    ) -> Result<HCurve2d> {
        let mut result = (**pcurve).clone();
        if trans.form() != TrsfForm::Identity {
            let mut r_mut = result.clone();
            r_mut.transform(trans)?;
            result = r_mut;
            *a_first = result.transformed_parameter(*a_first, trans);
            *a_last = result.transformed_parameter(*a_last, trans);
        }
        if u_fact == 1.0 {
            return Ok(Arc::new(result));
        }

        if let Curve2d::Trimmed(t) = result {
            result = (**t.basis_curve()).clone();
        }

        let mut t_matu = GTrsf2d::new();
        t_matu.set_affinity(&occt_gp::Ax2d::new(Pnt2d::new(0.0, 0.0), Dir2d::new(0.0, 1.0)?), u_fact);

        match result {
            Curve2d::Line(line) => {
                let mut pf = line.d0(*a_first)?;
                let mut pl = line.d0(*a_last)?;
                let mut xy_f = pf.xy();
                t_matu.transforms(&mut xy_f);
                pf.set_xy(xy_f);
                let mut xy_l = pl.xy();
                t_matu.transforms(&mut xy_l);
                pl.set_xy(xy_l);
                let dir = Dir2d::from_vec(&Vec2d::from_points(&pf, &pl))?;
                let lin2d = Lin2d::new(pf, dir);
                *a_first = elclib::parameter_lin2d(&lin2d, &pf);
                *a_last = elclib::parameter_lin2d(&lin2d, &pl);
                Ok(Arc::new(Curve2d::Line(Line2d::from_lin2d(&lin2d))))
            }
            Curve2d::Bezier(mut bez) => {
                let nb_pol = bez.nb_poles();
                for i in 1..=nb_pol {
                    let mut pxy = bez.pole(i)?.xy();
                    t_matu.transforms(&mut pxy);
                    bez.set_pole(i, Pnt2d::from_xy(pxy))?;
                }
                Ok(Arc::new(Curve2d::Bezier(bez)))
            }
            other => {
                let mut bsp = match other {
                    Curve2d::BSpline(b) => b,
                    Curve2d::Circle(_) | Curve2d::Ellipse(_) | Curve2d::Hyperbola(_) | Curve2d::Parabola(_) => {
                        let tcurve = Curve2d::Trimmed(geom2d::TrimmedCurve2d::new(Arc::new(other), *a_first, *a_last, true, true)?);
                        let b = geom2d_convert::curve_to_bspline_curve(&tcurve, occt_convert::ParameterisationType::QuasiAngular)?;
                        *a_first = b.first_parameter();
                        *a_last = b.last_parameter();
                        b
                    }
                    c => geom2d_convert::curve_to_bspline_curve(&c, occt_convert::ParameterisationType::QuasiAngular)?,
                };
                let nb_pol = bsp.nb_poles();
                for i in 1..=nb_pol {
                    let mut pxy = bsp.pole(i)?.xy();
                    t_matu.transforms(&mut pxy);
                    bsp.set_pole(i, Pnt2d::from_xy(pxy))?;
                }
                Ok(Arc::new(Curve2d::BSpline(bsp)))
            }
        }
    }

    pub fn remove_curve3d(&self, edge: &Edge) {
        let _ = Builder.update_edge_curve(edge, None, &Location::default(), 0.0);
    }

    pub fn build_curve3d(&self, edge: &Edge) -> bool {
        let tol = 1e-5_f64.max(bt::tolerance_edge(edge));
        match bl_curves::build_curve3d(edge, tol, occt_geom::Shape::C1, 14, 16) {
            Ok(true) => {
                if bt::same_range(edge) {
                    let (first, last) = bt::range(edge);
                    let _ = Builder.range(edge, first, last, false);
                }
                let (c3d, _, mut f, mut l) = bt::curve(edge);
                let Some(c3d) = c3d else { return false };
                if !is_periodic_3d(&c3d) {
                    let mut is_less = false;
                    if f < c3d.first_parameter() {
                        is_less = true;
                        f = c3d.first_parameter();
                    }
                    if l > c3d.last_parameter() {
                        is_less = true;
                        l = c3d.last_parameter();
                    }
                    if is_less {
                        self.set_range_3d(edge, f, l);
                        let _ = Builder.same_range(edge, false);
                    }
                }
                true
            }
            _ => false,
        }
    }

    pub fn make_edge_curve(&self, curve: HCurve, loc: &Location) -> Result<Edge> {
        let p1 = curve.first_parameter();
        let p2 = curve.last_parameter();
        self.make_edge_curve_params(curve, loc, p1, p2)
    }

    pub fn make_edge_curve_params(&self, curve: HCurve, loc: &Location, p1: f64, p2: f64) -> Result<Edge> {
        let me = MakeEdge::curve_params(&curve, p1, p2)?;
        let e = me.edge()?.clone();
        if !loc.is_identity() {
            let b = Builder;
            b.update_edge_curve(&e, Some(curve), loc, 0.0)?;
            b.range(&e, p1, p2, false)?;
            let (v1, v2) = top_exp::vertices(&e, false);
            let p_1 = bt::pnt(&v1).transformed(loc.transformation());
            let p_2 = bt::pnt(&v2).transformed(loc.transformation());
            b.update_vertex(&v1, &p_1, 0.0)?;
            b.update_vertex(&v2, &p_2, 0.0)?;
        }
        Ok(e)
    }

    pub fn make_edge_pcurve_face(&self, pcurve: HCurve2d, face: &Face) -> Result<Edge> {
        let p1 = pcurve.first_parameter();
        let p2 = pcurve.last_parameter();
        self.make_edge_pcurve_face_params(pcurve, face, p1, p2)
    }

    pub fn make_edge_pcurve_face_params(&self, pcurve: HCurve2d, face: &Face, p1: f64, p2: f64) -> Result<Edge> {
        let (s, l) = bt::surface(face);
        let s = s.ok_or(crate::Error::NullObject("ShapeBuild_Edge::MakeEdge: face has no surface"))?;
        self.make_edge_pcurve_surface_params(pcurve, s, &l, p1, p2)
    }

    pub fn make_edge_pcurve_surface(&self, pcurve: HCurve2d, s: HSurface, loc: &Location) -> Result<Edge> {
        let p1 = pcurve.first_parameter();
        let p2 = pcurve.last_parameter();
        self.make_edge_pcurve_surface_params(pcurve, s, loc, p1, p2)
    }

    pub fn make_edge_pcurve_surface_params(
        &self,
        pcurve: HCurve2d,
        s: HSurface,
        loc: &Location,
        p1: f64,
        p2: f64,
    ) -> Result<Edge> {
        let me = MakeEdge::pcurve_params(&pcurve, &s, p1, p2)?;
        let e = me.edge()?.clone();
        if !loc.is_identity() {
            self.remove_pcurve_surface(&e, &s, &Location::default());
            let b = Builder;
            b.update_edge_pcurve(&e, Some(pcurve), Some(&s), loc, 0.0)?;
            b.range_on_surface(&e, Some(&s), loc, p1, p2)?;
            let (v1, v2) = top_exp::vertices(&e, false);
            let p_1 = bt::pnt(&v1).transformed(loc.transformation());
            let p_2 = bt::pnt(&v2).transformed(loc.transformation());
            b.update_vertex(&v1, &p_1, 0.0)?;
            b.update_vertex(&v2, &p_2, 0.0)?;
        }
        Ok(e)
    }
}
