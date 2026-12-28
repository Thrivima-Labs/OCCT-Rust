//! Port of `IntTools_Tools.{hxx,cxx}` (OCCT 8.0.2).

use std::sync::Arc;

use occt_bnd::geom_bnd_lib;
use occt_bnd::BndBox;
use occt_brepadaptor::{BRepAdaptorCurve, CurveAdaptor, CurveOnSurface};
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_geom::geom2d::{Curve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{
    Curve, CurveType, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, HCurve,
    HSurface, Line, TrimmedCurve,
};
use occt_gp::{precision, Dir, Lin, Pln, Pnt, Pnt2d};
use occt_projapprox::check_curve_on_surface::CheckCurveOnSurface;
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Explorer, Face, Orientation, ShapeEnum, State, Vertex, Wire};

use crate::common_prt::CommonPrt;
use crate::curve::Curve3d;
use crate::error::Result;
use crate::fclass2d::FClass2d;
use crate::helpers::cmax;
use crate::range::Range;

/// Port of `IntTools_Tools`.
pub struct Tools;

impl Tools {
    pub fn compute_vv(v1: &Vertex, v2: &Vertex) -> i32 {
        let tol_v1 = bt::tolerance_vertex(v1);
        let tol_v2 = bt::tolerance_vertex(v2);
        let mut tol_sum = tol_v1 + tol_v2;
        let p1 = bt::pnt(v1);
        let p2 = bt::pnt(v2);
        tol_sum *= tol_sum;
        let d = p1.square_distance(&p2);
        if d < tol_sum {
            0
        } else {
            -1
        }
    }

    pub fn has_internal_edge(w: &Wire) -> bool {
        let mut exp = Explorer::find(w.as_shape(), ShapeEnum::Edge);
        while exp.more() {
            let e = Edge::from_shape_unchecked(exp.current().clone());
            if e.orientation() == Orientation::Internal {
                return true;
            }
            exp.next();
        }
        false
    }

    pub fn make_face_from_wire_and_face(w: &Wire, f: &Face) -> Result<Face> {
        let mut ff = f.clone();
        ff.set_orientation(Orientation::Forward);
        let f_new = Face::from_shape_unchecked(ff.as_shape().empty_copied());
        let b = Builder;
        let s_new = f_new.into_shape();
        b.add(&s_new, w.as_shape())?;
        Ok(Face::from_shape_unchecked(s_new))
    }

    pub fn classify_point_by_face(f: &Face, p2d: &Pnt2d) -> Result<State> {
        let tol_f = bt::tolerance_face(f);
        let fc = FClass2d::new(f, tol_f)?;
        fc.perform(p2d)
    }

    pub fn is_vertex_pnt(p: &Pnt, tol_pv: f64, v: &Vertex) -> bool {
        let mut tol_v = bt::tolerance_vertex(v);
        tol_v = tol_v + tol_pv + precision::confusion();
        let pv = bt::pnt(v);
        let d = pv.square_distance(p);
        d <= tol_v * tol_v
    }

    pub fn is_vertex_common_prt(cp: &CommonPrt) -> Result<bool> {
        let e1 = match cp.edge1() {
            Some(e) => e,
            None => return Ok(false),
        };
        let r1 = cp.range1();
        let p1 = 0.5 * (r1.first() + r1.last());
        if Self::is_vertex_edge_param(e1, p1)? {
            return Ok(true);
        }
        let e2 = match cp.edge2() {
            Some(e) => e,
            None => return Ok(false),
        };
        if cp.ranges2().is_empty() {
            return Ok(false);
        }
        let r2 = &cp.ranges2()[0];
        let p2 = 0.5 * (r2.first() + r2.last());
        Self::is_vertex_edge_param(e2, p2)
    }

    pub fn is_vertex_edge_vertex(e: &Edge, v: &Vertex, t: f64) -> Result<bool> {
        let bac = BRepAdaptorCurve::new(e)?;
        let pt = CurveAdaptor::BRep(Box::new(bac)).value(t)?;
        let tol_v = bt::tolerance_vertex(v);
        let pv = bt::pnt(v);
        Ok(pv.square_distance(&pt) < tol_v * tol_v)
    }

    /// Faithful port of `IntTools_Tools::IsVertex(edge, t)`.
    /// Note OCCT quirk: overwrites `aTolV2 = aTolV * aTolV` with `1.e-12`.
    pub fn is_vertex_edge_param(e: &Edge, t: f64) -> Result<bool> {
        let bac = BRepAdaptorCurve::new(e)?;
        let pt = CurveAdaptor::BRep(Box::new(bac)).value(t)?;
        let mut exp = Explorer::find(e.as_shape(), ShapeEnum::Vertex);
        while exp.more() {
            let v = Vertex::from_shape_unchecked(exp.current().clone());
            let _tol_v = bt::tolerance_vertex(&v);
            let tol_v2 = 1.0e-12;
            let pv = bt::pnt(&v);
            if pv.square_distance(&pt) < tol_v2 {
                return Ok(true);
            }
            exp.next();
        }
        Ok(false)
    }

    pub fn is_middle_points_equal(e1: &Edge, e2: &Edge) -> Result<bool> {
        let tol1 = bt::tolerance_edge(e1);
        let (c1, f1, l1) = bt::curve_transformed(e1)?;
        let c1 = c1.ok_or(crate::error::Error::NoSuchObject("IsMiddlePointsEqual: null C1"))?;
        let p1 = c1.d0(0.5 * (f1 + l1))?;
        let tol2 = bt::tolerance_edge(e2);
        let (c2, f2, l2) = bt::curve_transformed(e2)?;
        let c2 = c2.ok_or(crate::error::Error::NoSuchObject("IsMiddlePointsEqual: null C2"))?;
        let p2 = c2.d0(0.5 * (f2 + l2))?;
        let sum_tol = tol1 + tol2;
        Ok(p1.square_distance(&p2) < sum_tol * sum_tol)
    }

    pub fn is_closed_curve(c3d: &HCurve) -> Result<bool> {
        let is_bounded = matches!(
            c3d.as_ref(),
            Curve::Bezier(_) | Curve::BSpline(_) | Curve::Trimmed(_)
        );
        if !is_bounded {
            return Ok(false);
        }
        let f = c3d.first_parameter();
        let l = c3d.last_parameter();
        let p1 = c3d.d0(f)?;
        let p2 = c3d.d0(l)?;
        let pc = precision::confusion();
        Ok(p1.square_distance(&p2) < pc * pc)
    }

    #[inline]
    pub fn intermediate_point(first: f64, last: f64) -> f64 {
        const PAR_T: f64 = 0.43213918;
        (1.0 - PAR_T) * first + PAR_T * last
    }

    pub fn split_curve(ic: &Curve3d) -> Result<Vec<Curve3d>> {
        let c3d = match ic.curve() {
            Some(c) => c,
            None => return Ok(Vec::new()),
        };
        if !Self::is_closed_curve(c3d)? {
            return Ok(Vec::new());
        }
        let f = c3d.first_parameter();
        let l = c3d.last_parameter();
        let mut mid = 0.5 * (f + l);
        let gac = GeomAdaptorCurve::new(c3d)?;
        let ct = gac.get_type();
        if ct == CurveType::BSplineCurve || ct == CurveType::BezierCurve {
            mid = Self::intermediate_point(f, l);
        }
        let c3d_f: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(c3d.clone(), f, mid, true, true)?));
        let c3d_l: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(c3d.clone(), mid, l, true, true)?));

        let (c2d1_f, c2d1_l) = match ic.first_curve2d() {
            Some(c1) => (
                Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c1.clone(), f, mid, true, true)?)) as HCurve2d),
                Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c1.clone(), mid, l, true, true)?)) as HCurve2d),
            ),
            None => (None, None),
        };
        let (c2d2_f, c2d2_l) = match ic.second_curve2d() {
            Some(c2) => (
                Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c2.clone(), f, mid, true, true)?)) as HCurve2d),
                Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c2.clone(), mid, l, true, true)?)) as HCurve2d),
            ),
            None => (None, None),
        };
        let ic1 = Curve3d::new(Some(c3d_f), c2d1_f, c2d2_f, ic.tolerance(), ic.tangential_tolerance());
        let ic2 = Curve3d::new(Some(c3d_l), c2d1_l, c2d2_l, ic.tolerance(), ic.tangential_tolerance());
        Ok(vec![ic1, ic2])
    }

    /// Port of `IntTools_Tools::RejectLines`.
    /// Note OCCT quirk: unwraps `Geom_TrimmedCurve` in place on input items.
    pub fn reject_lines(s_in: &mut [Curve3d]) -> Result<Vec<Curve3d>> {
        let mut s_out = Vec::new();
        let mut d1 = Dir::default();
        for (i, ic) in s_in.iter_mut().enumerate() {
            let mut c3d = match ic.curve() {
                Some(c) => c.clone(),
                None => {
                    return Ok(s_in.to_vec());
                }
            };
            if let Curve::Trimmed(tr) = c3d.as_ref() {
                c3d = tr.basis_curve().clone();
                ic.set_curve(Some(c3d.clone()));
            }
            let lin = match c3d.as_ref() {
                Curve::Line(l) => l.lin(),
                _ => {
                    return Ok(s_in.to_vec());
                }
            };
            let d2 = *lin.direction();
            if i == 0 {
                s_out.push(ic.clone());
                d1 = d2;
                continue;
            }
            if !Self::is_dirs_coinside(&d1, &d2) {
                s_out.push(ic.clone());
                return Ok(s_out);
            }
        }
        Ok(s_out)
    }

    pub fn is_dirs_coinside(d1: &Dir, d2: &Dir) -> bool {
        Self::is_dirs_coinside_tol(d1, d2, 0.0002)
    }

    pub fn is_dirs_coinside_tol(d1: &Dir, d2: &Dir, d_lim: f64) -> bool {
        let p1 = Pnt::new(d1.x(), d1.y(), d1.z());
        let p2 = Pnt::new(d2.x(), d2.y(), d2.z());
        let d = p1.distance(&p2);
        d < d_lim || (2.0 - d).abs() < d_lim
    }

    pub fn curve_tolerance(c3d: Option<&HCurve>, tol_base: f64) -> Result<f64> {
        let Some(c3d) = c3d else {
            return Ok(tol_base);
        };
        let Curve::Trimmed(ct3d) = c3d.as_ref() else {
            return Ok(tol_base);
        };
        let tf = ct3d.first_parameter();
        let tl = ct3d.last_parameter();
        let gac = GeomAdaptorCurve::new(c3d)?;
        if gac.get_type() == CurveType::Parabola {
            let (_, tol_max) = parabola_tolerance(ct3d.basis_curve(), tf, tl, tol_base)?;
            return Ok(tol_max);
        }
        Ok(tol_base)
    }

    pub fn check_curve(the_curve: &Curve3d, the_box: &mut BndBox) -> Result<bool> {
        let Some(c3d) = the_curve.curve() else {
            return Ok(false);
        };
        let gac = GeomAdaptorCurve::new(c3d)?;
        let tol = cmax(the_curve.tolerance(), the_curve.tangential_tolerance());
        geom_bnd_lib::add_curve(&gac, tol, the_box)?;
        let tol_cmp = 3.0 * precision::confusion();
        Ok(!the_box.is_thin(tol_cmp))
    }

    #[inline]
    pub fn is_on_pave(t1: f64, range: &Range, tol: f64) -> bool {
        (range.first() - t1).abs() < tol || (range.last() - t1).abs() < tol
    }

    pub fn vertex_parameters(cp: &CommonPrt) -> (f64, f64) {
        let r1 = cp.range1();
        let mut t1 = 0.5 * (r1.first() + r1.last());
        let vp1 = cp.vertex_parameter1();
        if vp1 >= r1.first() && vp1 <= r1.last() {
            t1 = vp1;
        }
        let r2 = &cp.ranges2()[0];
        let mut t2 = 0.5 * (r2.first() + r2.last());
        let vp2 = cp.vertex_parameter2();
        if vp2 >= r2.first() && vp2 <= r2.last() {
            t2 = vp2;
        }
        (t1, t2)
    }

    pub fn vertex_parameter(cp: &CommonPrt) -> f64 {
        let r = cp.range1();
        let mut t = 0.5 * (r.first() + r.last());
        let vp1 = cp.vertex_parameter1();
        if vp1 >= r.first() && vp1 <= r.last() {
            t = vp1;
        }
        t
    }

    pub fn is_on_pave1(tr: f64, cp_range: &Range, tol: f64) -> bool {
        let t1 = cp_range.first();
        let t2 = cp_range.last();
        if tr >= t1 && tr <= t2 {
            return true;
        }
        (tr - t1).abs() <= tol || (tr - t2).abs() <= tol
    }

    pub fn is_in_range(r_ref: &Range, r: &Range, tol: f64) -> bool {
        let (t1, t2) = r.range();
        let (mut t_ref1, mut t_ref2) = r_ref.range();
        t_ref1 -= tol;
        t_ref2 += tol;
        (t1 >= t_ref1 && t1 <= t_ref2) || (t2 >= t_ref1 && t2 <= t_ref2)
    }

    /// Port of `IntTools_Tools::SegPln`.
    /// Returns `(code, p, tp, tol_p, tp_min, tp_max)`.
    pub fn seg_pln(
        lin: &Lin,
        t_lin1: f64,
        t_lin2: f64,
        tol_lin: f64,
        pln: &Pln,
        tol_pln: f64,
    ) -> (i32, Pnt, f64, f64, f64, f64) {
        let tol = tol_lin + tol_pln;
        let pos_pln = pln.position();
        let dir_pln = pos_pln.direction();
        let loc_pln = pos_pln.location();
        let dir_lin = lin.direction();
        let loc_lin = lin.location();

        let p1 = Pnt::from_xyz(loc_lin.xyz() + dir_lin.xyz() * t_lin1);
        let dist1 = dir_pln.x() * (p1.x() - loc_pln.x())
            + dir_pln.y() * (p1.y() - loc_pln.y())
            + dir_pln.z() * (p1.z() - loc_pln.z());
        let p2 = Pnt::from_xyz(loc_lin.xyz() + dir_lin.xyz() * t_lin2);
        let dist2 = dir_pln.x() * (p2.x() - loc_pln.x())
            + dir_pln.y() * (p2.y() - loc_pln.y())
            + dir_pln.z() * (p2.z() - loc_pln.z());

        if dist1 < tol && dist2 < tol {
            return (1, Pnt::default(), 0.0, 0.0, 0.0, 0.0);
        }
        if dist1 * dist2 > 0.0 {
            return (2, Pnt::default(), 0.0, 0.0, 0.0, 0.0);
        }
        let (a, b, c, d) = pln.coefficients();
        let e = a * loc_lin.x() + b * loc_lin.y() + c * loc_lin.z() + d;
        let h = a * dir_lin.x() + b * dir_lin.y() + c * dir_lin.z();
        let tp = -e / h;
        if tp < t_lin1 - tol || tp > t_lin2 + tol {
            return (3, Pnt::default(), 0.0, 0.0, 0.0, 0.0);
        }
        let p = Pnt::from_xyz(loc_lin.xyz() + dir_lin.xyz() * tp);
        (0, p, tp, tol, tp - tol_pln, tp + tol_pln)
    }

    pub fn compute_tolerance(
        curve3d: &HCurve,
        curve2d: &HCurve2d,
        surf: &HSurface,
        first: f64,
        last: f64,
        tol_range: f64,
    ) -> Result<Option<(f64, f64)>> {
        let c3d_tr: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(curve3d.clone(), first, last, true, true)?));
        let c2d_tr: HCurve2d = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(curve2d.clone(), first, last, true, true)?));
        let gac = CurveAdaptor::Geom(GeomAdaptorCurve::new(&c3d_tr)?);
        let gac2d = occt_brepadaptor::Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&c2d_tr)?);
        let gas = occt_brepadaptor::SurfaceAdaptor::Geom(GeomAdaptorSurface::new(surf)?);
        let cos = CurveOnSurface::new(gac2d, gas)?;
        let mut cs = CheckCurveOnSurface::new(&gac, tol_range);
        cs.perform(&cos);
        if !cs.is_done() {
            return Ok(None);
        }
        let an_eps = 1.0 + 1.0e-5;
        Ok(Some((an_eps * cs.max_distance(), cs.max_parameter())))
    }

    pub fn compute_int_range(tol1: f64, tol2: f64, angle: f64) -> f64 {
        if (std::f64::consts::FRAC_PI_2 - angle).abs() < precision::angular() {
            tol2
        } else {
            let an_angle = if angle > std::f64::consts::FRAC_PI_2 {
                std::f64::consts::PI - angle
            } else {
                angle
            };
            let a1 = tol1 * (std::f64::consts::FRAC_PI_2 - an_angle).tan();
            let a2 = tol2 / occt_libm::sin(an_angle);
            a1 + a2
        }
    }
}

fn parabola_tolerance(
    c3d: &HCurve,
    tf: f64,
    tl: f64,
    tol: f64,
) -> Result<(f64, f64)> {
    let gp_parab = match c3d.as_ref() {
        Curve::Parabola(p) => p,
        _ => return Ok((tol, tol)),
    };
    let focal = gp_parab.focal();
    if focal == 0.0 {
        return Ok((tol, tol));
    }
    let parab = gp_parab.parab();
    let x_axis = parab.x_axis();
    let g_axis: HCurve = Arc::new(Curve::Line(Line::new(x_axis)));

    let mut tol1 = tol;
    let mut x1 = 0.0;
    let pf = gp_parab.d0(tf)?;
    let proj1 = ProjectPointOnCurve::new(&pf, &g_axis)?;
    if proj1.nb_points() > 0 {
        x1 = proj1.lower_distance_parameter()?;
    }
    if x1 >= 0.0 {
        tol1 = tol * (0.5 * x1 / focal).sqrt();
    }
    if tol1 == 0.0 {
        tol1 = tol;
    }

    let mut tol2 = tol;
    let mut x2 = 0.0;
    let pl = gp_parab.d0(tl)?;
    let proj2 = ProjectPointOnCurve::new(&pl, &g_axis)?;
    if proj2.nb_points() > 0 {
        x2 = proj2.lower_distance_parameter()?;
    }
    if x2 >= 0.0 {
        tol2 = tol * (0.5 * x2 / focal).sqrt();
    }
    if tol2 == 0.0 {
        tol2 = tol;
    }
    let tol_max = if tol1 > tol2 { tol1 } else { tol2 };
    let tol_min = if tol1 < tol2 { tol1 } else { tol2 };
    Ok((tol_min, tol_max))
}
