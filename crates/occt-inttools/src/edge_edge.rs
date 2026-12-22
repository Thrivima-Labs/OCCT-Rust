//! Port of `IntTools_EdgeEdge.{hxx,lxx,cxx}` (OCCT 8.0.2).

use std::collections::HashSet;

use occt_bnd::BndBox;
use occt_brepadaptor::{BRepAdaptorCurve, CurveAdaptor};
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_extrema::ExtPC;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_extrema2::brep_extrema::DistShapeShape;
use occt_geom::{Curve, CurveType, GeomAdaptorCurve, GeomCurve, HCurve};
use occt_gp::{elclib, precision, gp, Dir, Pnt, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, ShapeEnum};

use crate::bnd_curve_helper::add_curve_adaptor_range;
use crate::common_prt::CommonPrt;
use crate::error::Result;
use crate::helpers::{cmax, cmin};
use crate::range::Range;
use crate::tools::Tools;

/// Edge/Edge intersection algorithm (`IntTools_EdgeEdge`).
#[derive(Debug, Clone)]
pub struct EdgeEdge {
    my_edge1: Option<Edge>,
    my_edge2: Option<Edge>,
    my_curve1: Option<BRepAdaptorCurve>,
    my_curve2: Option<BRepAdaptorCurve>,
    my_geom1: Option<HCurve>,
    my_geom2: Option<HCurve>,
    my_tol1: f64,
    my_tol2: f64,
    my_tol: f64,
    my_fuzzy_value: f64,
    my_res1: f64,
    my_res2: f64,
    my_res_coeff1: f64,
    my_res_coeff2: f64,
    my_ptol1: f64,
    my_ptol2: f64,
    my_range1: Range,
    my_range2: Range,
    my_swap: bool,
    my_error_status: i32,
    my_common_parts: Vec<CommonPrt>,
    my_quick_coincidence_check: bool,
}

impl Default for EdgeEdge {
    fn default() -> Self {
        Self::new()
    }
}

impl EdgeEdge {
    pub fn new() -> Self {
        Self {
            my_edge1: None,
            my_edge2: None,
            my_curve1: None,
            my_curve2: None,
            my_geom1: None,
            my_geom2: None,
            my_tol1: 0.0,
            my_tol2: 0.0,
            my_tol: 0.0,
            my_fuzzy_value: precision::confusion(),
            my_res1: 0.0,
            my_res2: 0.0,
            my_res_coeff1: 0.0,
            my_res_coeff2: 0.0,
            my_ptol1: 0.0,
            my_ptol2: 0.0,
            my_range1: Range::new(0.0, 0.0),
            my_range2: Range::new(0.0, 0.0),
            my_swap: false,
            my_error_status: 0,
            my_common_parts: Vec::new(),
            my_quick_coincidence_check: false,
        }
    }

    pub fn from_edges(e1: Edge, e2: Edge) -> Self {
        let mut s = Self::new();
        s.my_edge1 = Some(e1);
        s.my_edge2 = Some(e2);
        s
    }

    pub fn from_edges_ranges(e1: Edge, t11: f64, t12: f64, e2: Edge, t21: f64, t22: f64) -> Self {
        let mut s = Self::from_edges(e1, e2);
        s.my_range1 = Range::new(t11, t12);
        s.my_range2 = Range::new(t21, t22);
        s
    }

    pub fn set_edge1(&mut self, e: Edge) {
        self.my_edge1 = Some(e);
    }

    pub fn set_edge1_range(&mut self, e: Edge, t1: f64, t2: f64) {
        self.my_edge1 = Some(e);
        self.my_range1 = Range::new(t1, t2);
    }

    pub fn set_range1(&mut self, r: Range) {
        self.my_range1 = r;
    }

    pub fn set_range1_bounds(&mut self, t1: f64, t2: f64) {
        self.my_range1 = Range::new(t1, t2);
    }

    pub fn set_edge2(&mut self, e: Edge) {
        self.my_edge2 = Some(e);
    }

    pub fn set_edge2_range(&mut self, e: Edge, t1: f64, t2: f64) {
        self.my_edge2 = Some(e);
        self.my_range2 = Range::new(t1, t2);
    }

    pub fn set_range2(&mut self, r: Range) {
        self.my_range2 = r;
    }

    pub fn set_range2_bounds(&mut self, t1: f64, t2: f64) {
        self.my_range2 = Range::new(t1, t2);
    }

    #[inline]
    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.my_fuzzy_value = cmax(fuzz, precision::confusion());
    }

    #[inline]
    pub fn fuzzy_value(&self) -> f64 {
        self.my_fuzzy_value
    }

    #[inline]
    pub fn use_quick_coincidence_check(&mut self, flag: bool) {
        self.my_quick_coincidence_check = flag;
    }

    #[inline]
    pub fn is_coincidence_checked_quickly(&self) -> bool {
        self.my_quick_coincidence_check
    }

    #[inline]
    pub fn common_parts(&self) -> &[CommonPrt] {
        &self.my_common_parts
    }

    #[inline]
    pub fn is_done(&self) -> bool {
        self.my_error_status == 0
    }

    #[inline]
    pub fn error_status(&self) -> i32 {
        self.my_error_status
    }

    fn check_data(&mut self) {
        let (Some(ref e1), Some(ref e2)) = (&self.my_edge1, &self.my_edge2) else {
            self.my_error_status = 1;
            return;
        };
        if bt::degenerated(e1) || bt::degenerated(e2) {
            self.my_error_status = 2;
            return;
        }
        if !bt::is_geometric_edge(e1) || !bt::is_geometric_edge(e2) {
            self.my_error_status = 3;
        }
    }

    fn prepare(&mut self) -> Result<()> {
        let e1 = self.my_edge1.as_ref().unwrap().clone();
        let e2 = self.my_edge2.as_ref().unwrap().clone();
        let mut c1 = BRepAdaptorCurve::new(&e1)?;
        let mut c2 = BRepAdaptorCurve::new(&e2)?;
        let ca1 = CurveAdaptor::BRep(Box::new(c1.clone()));
        let ca2 = CurveAdaptor::BRep(Box::new(c2.clone()));

        if self.my_range1.first() == 0.0 && self.my_range1.last() == 0.0 {
            self.my_range1.set_first(ca1.first_parameter());
            self.my_range1.set_last(ca1.last_parameter());
        }
        if self.my_range2.first() == 0.0 && self.my_range2.last() == 0.0 {
            self.my_range2.set_first(ca2.first_parameter());
            self.my_range2.set_last(ca2.last_parameter());
        }

        let ct1 = ca1.get_type();
        let ct2 = ca2.get_type();
        let mut ict1 = type_to_integer(ct1);
        let ict2 = type_to_integer(ct2);

        if ict1 == ict2 && ict1 != 0 {
            let ac2 = curve_deflection(&ca2, &self.my_range2)?;
            let ac1 = if ac2 > precision::confusion() {
                curve_deflection(&ca1, &self.my_range1)?
            } else {
                1.0
            };
            if ac1 < ac2 {
                ict1 -= 1;
            }
        }

        if ict1 < ict2 {
            std::mem::swap(&mut self.my_edge1, &mut self.my_edge2);
            std::mem::swap(&mut c1, &mut c2);
            std::mem::swap(&mut self.my_range1, &mut self.my_range2);
            self.my_swap = true;
        }

        let tol_add = self.my_fuzzy_value / 2.0;
        self.my_tol1 = c1.tolerance() + tol_add;
        self.my_tol2 = c2.tolerance() + tol_add;
        self.my_tol = self.my_tol1 + self.my_tol2;

        if ict1 != 0 || ict2 != 0 {
            let e1_now = self.my_edge1.as_ref().unwrap();
            let e2_now = self.my_edge2.as_ref().unwrap();
            let (g1, _, _) = bt::curve_transformed(e1_now)?;
            let (g2, _, _) = bt::curve_transformed(e2_now)?;
            self.my_geom1 = g1;
            self.my_geom2 = g2;

            let ca1_now = CurveAdaptor::BRep(Box::new(c1.clone()));
            let ca2_now = CurveAdaptor::BRep(Box::new(c2.clone()));
            self.my_res_coeff1 = resolution_coeff(&c1, &ca1_now, &self.my_range1)?;
            self.my_res_coeff2 = resolution_coeff(&c2, &ca2_now, &self.my_range2)?;
            self.my_res1 = resolution_for_curve(
                c1.geom_curve().curve().unwrap(),
                ca1_now.get_type(),
                self.my_res_coeff1,
                self.my_tol1,
            )?;
            self.my_res2 = resolution_for_curve(
                c2.geom_curve().curve().unwrap(),
                ca2_now.get_type(),
                self.my_res_coeff2,
                self.my_tol2,
            )?;

            self.my_ptol1 = 5.0e-13;
            let tm1 = cmax(self.my_range1.first().abs(), self.my_range1.last().abs());
            if tm1 > 999.0 {
                self.my_ptol1 = 5.0e-16 * tm1;
            }
            self.my_ptol2 = 5.0e-13;
            let tm2 = cmax(self.my_range2.first().abs(), self.my_range2.last().abs());
            if tm2 > 999.0 {
                self.my_ptol2 = 5.0e-16 * tm2;
            }
        }

        self.my_curve1 = Some(c1);
        self.my_curve2 = Some(c2);
        Ok(())
    }

    pub fn perform(&mut self) -> Result<()> {
        self.my_error_status = 0;
        self.my_common_parts.clear();
        self.my_swap = false;

        self.check_data();
        if self.my_error_status != 0 {
            return Ok(());
        }
        self.prepare()?;

        let ct1 = CurveAdaptor::BRep(Box::new(self.my_curve1.as_ref().unwrap().clone())).get_type();
        let ct2 = CurveAdaptor::BRep(Box::new(self.my_curve2.as_ref().unwrap().clone())).get_type();

        if ct1 == CurveType::Line && ct2 == CurveType::Line {
            self.compute_line_line()?;
            return Ok(());
        }

        // Fast exact analytic separation checks for Line/Circle and Circle/Circle.
        if (ct1 == CurveType::Circle && ct2 == CurveType::Line)
            || (ct1 == CurveType::Line && ct2 == CurveType::Circle)
        {
            let ca1 = CurveAdaptor::BRep(Box::new(self.my_curve1.as_ref().unwrap().clone()));
            let ca2 = CurveAdaptor::BRep(Box::new(self.my_curve2.as_ref().unwrap().clone()));
            let (circ, lin, (tl1, tl2)) = if ct1 == CurveType::Circle {
                (ca1.circle()?, ca2.line()?, self.my_range2.range())
            } else {
                (ca2.circle()?, ca1.line()?, self.my_range1.range())
            };
            if lin.distance(circ.location()) > circ.radius() + self.my_tol {
                return Ok(());
            }
            let n = Vec3::from_dir(circ.axis().direction());
            let p1 = elclib::value_lin(tl1, &lin);
            let p2 = elclib::value_lin(tl2, &lin);
            let s1 = Vec3::from_points(circ.location(), &p1).dot(&n);
            let s2 = Vec3::from_points(circ.location(), &p2).dot(&n);
            if (s1 > self.my_tol && s2 > self.my_tol)
                || (s1 < -self.my_tol && s2 < -self.my_tol)
            {
                return Ok(());
            }
        } else if ct1 == CurveType::Circle && ct2 == CurveType::Circle {
            let ca1 = CurveAdaptor::BRep(Box::new(self.my_curve1.as_ref().unwrap().clone()));
            let ca2 = CurveAdaptor::BRep(Box::new(self.my_curve2.as_ref().unwrap().clone()));
            let c1 = ca1.circle()?;
            let c2 = ca2.circle()?;
            let r1 = c1.radius();
            let r2 = c2.radius();
            let dc = c1.location().distance(c2.location());
            if dc > r1 + r2 + self.my_tol
                || dc + r1 < r2 - self.my_tol
                || dc + r2 < r1 - self.my_tol
            {
                return Ok(());
            }
            let n1 = Vec3::from_dir(c1.axis().direction());
            let n2 = Vec3::from_dir(c2.axis().direction());
            let sin_a = n1.crossed(&n2).magnitude();
            let v12 = Vec3::from_points(c1.location(), c2.location());
            if v12.dot(&n1).abs() > r2 * sin_a + self.my_tol
                || v12.dot(&n2).abs() > r1 * sin_a + self.my_tol
            {
                return Ok(());
            }
        }

        if self.my_quick_coincidence_check && self.is_coincident()? {
            let (t11, t12) = self.my_range1.range();
            let (t21, t22) = self.my_range2.range();
            self.add_solution(t11, t12, t21, t22, ShapeEnum::Edge)?;
            return Ok(());
        }

        let is_elem = |ct: CurveType| {
            matches!(
                ct,
                CurveType::Line
                    | CurveType::Circle
                    | CurveType::Ellipse
                    | CurveType::Hyperbola
                    | CurveType::Parabola
            )
        };
        if is_elem(ct1) && is_elem(ct2) && (ct1 == CurveType::Line || ct2 == CurveType::Line) {
            let e1 = self.my_edge1.as_ref().unwrap();
            let e2 = self.my_edge2.as_ref().unwrap();
            let mut min_dist = DistShapeShape::new(
                e1.as_shape(),
                e2.as_shape(),
                ExtFlag::Min,
                ExtAlgo::Grad,
                1,
            )?;
            let _ = min_dist.perform()?;
            if min_dist.is_done() {
                let d = min_dist.value()?;
                if d > 1.1 * self.my_tol {
                    return Ok(());
                }
            }
        }

        let mut ranges1 = Vec::new();
        let mut ranges2 = Vec::new();
        let split2 = self.find_solutions_top(&mut ranges1, &mut ranges2)?;
        self.merge_solutions(&ranges1, &ranges2, split2)?;
        Ok(())
    }

    fn is_coincident(&self) -> Result<bool> {
        let nb_seg = 23i32;
        let thresh = 0.5;
        let (t11, t12) = self.my_range1.range();
        let (t21, t22) = self.my_range2.range();
        let g1 = self.my_geom1.as_ref().unwrap();
        let g2 = self.my_geom2.as_ref().unwrap();
        let gac2_opt = if matches!(g2.as_ref(), Curve::Line(_) | Curve::Circle(_)) {
            None
        } else {
            Some(GeomAdaptorCurve::with_bounds(g2, t21, t22)?)
        };
        let mut proj = CurveProjector::new(g2, gac2_opt.as_ref(), t21, t22);
        let dt = (t12 - t11) / (nb_seg as f64);
        let mut cnt = 0i32;
        for i in 0..=nb_seg {
            let t1 = t11 + (i as f64) * dt;
            let p1 = g1.d0(t1)?;
            let Some((d, _)) = proj.project(&p1)? else {
                continue;
            };
            if d < self.my_tol {
                cnt += 1;
            }
        }
        let coeff = (cnt as f64) / ((nb_seg as f64) + 1.0);
        Ok(coeff > thresh)
    }

    fn find_solutions_top(
        &self,
        ranges1: &mut Vec<Range>,
        ranges2: &mut Vec<Range>,
    ) -> Result<bool> {
        let (t11, t12) = self.my_range1.range();
        let (t21, t22) = self.my_range2.range();
        let ca1 = CurveAdaptor::BRep(Box::new(self.my_curve1.as_ref().unwrap().clone()));
        let ca2 = CurveAdaptor::BRep(Box::new(self.my_curve2.as_ref().unwrap().clone()));
        let g2 = self.my_geom2.as_ref().unwrap();

        let mut is_closed2 = is_closed(g2, t21, t22, self.my_tol2, self.my_res2)?;
        let mut b1 = BndBox::new();
        let mut b2 = BndBox::new();

        if is_closed2 {
            bnd_build_box(&ca1, t11, t12, self.my_tol1, &mut b1)?;
            let p = g2.d0(t21)?;
            is_closed2 = !b1.is_out_pnt(&p);
        }

        if !is_closed2 {
            bnd_build_box(&ca1, t11, t12, self.my_tol1, &mut b1)?;
            bnd_build_box(&ca2, t21, t22, self.my_tol2, &mut b2)?;
            self.find_solutions(&self.my_range1, &b1, &self.my_range2, &b2, ranges1, ranges2)?;
            return Ok(false);
        }

        if self.check_coincidence(t11, t12, t21, t22, self.my_tol, self.my_res1)? == 0 {
            ranges1.push(self.my_range1);
            ranges2.push(self.my_range2);
            return Ok(false);
        }

        let g1 = self.my_geom1.as_ref().unwrap();
        let mut segs1 = Vec::new();
        let mut segs2 = Vec::new();
        let nb1 = if is_closed(g1, t11, t12, self.my_tol1, self.my_res1)? { 2 } else { 1 };
        let nb2 = 2;
        let nb1 = split_range_on_segments(t11, t12, self.my_res1, nb1, &mut segs1);
        let nb2 = split_range_on_segments(t21, t22, self.my_res2, nb2, &mut segs2);

        for i in 0..nb1 {
            let r1 = segs1[i];
            bnd_build_box(&ca1, r1.first(), r1.last(), self.my_tol1, &mut b1)?;
            for j in 0..nb2 {
                let r2 = segs2[j];
                bnd_build_box(&ca2, r2.first(), r2.last(), self.my_tol2, &mut b2)?;
                self.find_solutions(&r1, &b1, &r2, &b2, ranges1, ranges2)?;
            }
        }
        Ok(nb2 > 1)
    }

    fn find_solutions(
        &self,
        r1: &Range,
        box1: &BndBox,
        r2: &Range,
        box2: &BndBox,
        ranges1: &mut Vec<Range>,
        ranges2: &mut Vec<Range>,
    ) -> Result<()> {
        let (mut t11, mut t12) = r1.range();
        let (mut t21, mut t22) = r2.range();
        let mut b1 = *box1;
        let mut b2 = *box2;
        let ca1 = CurveAdaptor::BRep(Box::new(self.my_curve1.as_ref().unwrap().clone()));
        let ca2 = CurveAdaptor::BRep(Box::new(self.my_curve2.as_ref().unwrap().clone()));

        let mut b_out;
        let mut b_thin = false;
        let mut b_stop = false;
        let mut i_com = 1i32;

        loop {
            let tb11 = t11;
            let tb12 = t12;
            let tb21 = t21;
            let tb22 = t22;

            b_out = b1.is_out(&b2);
            if b_out {
                break;
            }
            b_thin = (t12 - t11) < self.my_res1
                || (b1.is_x_thin(self.my_tol)
                    && b1.is_y_thin(self.my_tol)
                    && b1.is_z_thin(self.my_tol));

            let fp2 = find_parameters(
                &ca2,
                tb21,
                tb22,
                self.my_tol2,
                self.my_res2,
                self.my_ptol2,
                self.my_res_coeff2,
                &b1,
            )?;
            if let Some((nt21, nt22)) = fp2 {
                t21 = nt21;
                t22 = nt22;
                b_out = false;
            } else {
                b_out = true;
            }
            if b_out || b_thin {
                break;
            }

            bnd_build_box(&ca2, t21, t22, self.my_tol2, &mut b2)?;
            b_out = b1.is_out(&b2);
            if b_out {
                break;
            }
            b_thin = (t22 - t21) < self.my_res2
                || (b2.is_x_thin(self.my_tol)
                    && b2.is_y_thin(self.my_tol)
                    && b2.is_z_thin(self.my_tol));

            let fp1 = find_parameters(
                &ca1,
                tb11,
                tb12,
                self.my_tol1,
                self.my_res1,
                self.my_ptol1,
                self.my_res_coeff1,
                &b2,
            )?;
            if let Some((nt11, nt12)) = fp1 {
                t11 = nt11;
                t12 = nt12;
                b_out = false;
            } else {
                b_out = true;
            }
            if b_out || b_thin {
                break;
            }

            let mut small1 = (tb12 - tb11) / 250.0;
            let mut small2 = (tb22 - tb21) / 250.0;
            if small1 < self.my_res1 {
                small1 = self.my_res1;
            }
            if small2 < self.my_res2 {
                small2 = self.my_res2;
            }
            if ((t11 - tb11) < small1)
                && ((tb12 - t12) < small1)
                && ((t21 - tb21) < small2)
                && ((tb22 - t22) < small2)
            {
                b_stop = true;
            } else {
                bnd_build_box(&ca1, t11, t12, self.my_tol1, &mut b1)?;
            }
            if b_stop {
                break;
            }
        }

        if b_out {
            return Ok(());
        }

        if !b_thin {
            i_com = self.check_coincidence(t11, t12, t21, t22, self.my_tol, self.my_res1)?;
            if i_com == 0 {
                b_thin = true;
            }
        }

        if b_thin {
            if i_com != 0 {
                let g1 = self.my_geom1.as_ref().unwrap();
                let g2 = self.my_geom2.as_ref().unwrap();
                let t1 = (t11 + t12) * 0.5;
                let p1 = g1.d0(t1)?;
                let proj = ProjectPointOnCurve::with_range(&p1, g2, t21, t22)?;
                let b_sol = if proj.nb_points() > 0 {
                    proj.lower_distance()? <= self.my_tol
                } else {
                    let t2 = (t21 + t22) * 0.5;
                    let p2 = g2.d0(t2)?;
                    p1.is_equal(&p2, self.my_tol)
                };
                if !b_sol {
                    return Ok(());
                }
            }
            ranges1.push(Range::new(t11, t12));
            ranges2.push(Range::new(t21, t22));
            return Ok(());
        }

        if !self.is_intersection(t11, t12, t21, t22)? {
            return Ok(());
        }

        bnd_build_box(&ca1, t11, t12, self.my_tol1, &mut b1)?;
        let b1_sq_ext = b1.square_extent();
        let nr2 = Range::new(t21, t22);
        bnd_build_box(&ca2, t21, t22, self.my_tol2, &mut b2)?;

        let mut segs1 = Vec::new();
        let nb1 = split_range_on_segments(t11, t12, self.my_res1, 3, &mut segs1);
        for i in 0..nb1 {
            let sr1 = segs1[i];
            bnd_build_box(&ca1, sr1.first(), sr1.last(), self.my_tol1, &mut b1)?;
            if !b1.is_out(&b2) && (nb1 == 1 || b1.square_extent() < b1_sq_ext) {
                self.find_solutions(&sr1, &b1, &nr2, &b2, ranges1, ranges2)?;
            }
        }
        Ok(())
    }

    fn merge_solutions(&mut self, ranges1: &[Range], ranges2: &[Range], b_split2: bool) -> Result<()> {
        let nb_cp = ranges1.len();
        if nb_cp == 0 {
            return Ok(());
        }
        let c1 = self.my_curve1.as_ref().unwrap();
        let c2 = self.my_curve2.as_ref().unwrap();
        let ct1 = CurveAdaptor::BRep(Box::new(c1.clone())).get_type();
        let ct2 = CurveAdaptor::BRep(Box::new(c2.clone())).get_type();
        let res1 = resolution_for_curve(c1.geom_curve().curve().unwrap(), ct1, self.my_res_coeff1, self.my_tol)?;
        let res2 = resolution_for_curve(c2.geom_curve().curve().unwrap(), ct2, self.my_res_coeff2, self.my_tol)?;

        let (t11, t12) = self.my_range1.range();
        let (t21, t22) = self.my_range2.range();
        let dtr1 = 20.0 * res1;
        let dtr2 = 20.0 * res2;
        let mut a_type = ShapeEnum::Vertex;
        let mut mi: HashSet<usize> = HashSet::new();

        let mut i = 0usize;
        while i < nb_cp {
            if mi.contains(&i) {
                i += 1;
                continue;
            }
            let (mut ti11, mut ti12) = ranges1[i].range();
            let (mut ti21, mut ti22) = ranges2[i].range();
            mi.insert(i);

            let mut j = i + 1;
            while j < nb_cp {
                if mi.contains(&j) {
                    j += 1;
                    continue;
                }
                let (tj11, tj12) = ranges1[j].range();
                let (tj21, tj22) = ranges2[j].range();

                let mut cond = (ti12 - tj11).abs() < dtr1
                    || (tj11 > ti11 && tj11 < ti12)
                    || (ti11 > tj11 && ti11 < tj12)
                    || (b_split2 && (tj12 - ti11).abs() < dtr1);
                if cond && b_split2 {
                    cond = ((cmax(ti22, tj22) - cmin(ti21, tj21))
                        - ((ti22 - ti21) + (tj22 - tj21)))
                        .abs()
                        < dtr2
                        || (tj21 > ti21 && tj21 < ti22)
                        || (ti21 > tj21 && ti21 < tj22);
                }
                if cond {
                    ti11 = cmin(ti11, tj11);
                    ti12 = cmax(ti12, tj12);
                    ti21 = cmin(ti21, tj21);
                    ti22 = cmax(ti22, tj22);
                    mi.insert(j);
                } else if !b_split2 {
                    i = j;
                    break;
                }
                j += 1;
            }

            if ((t11 - ti11).abs() < self.my_res1 && (t12 - ti12).abs() < self.my_res1)
                || ((t21 - ti21).abs() < self.my_res2 && (t22 - ti22).abs() < self.my_res2)
            {
                a_type = ShapeEnum::Edge;
                self.my_common_parts.clear();
            }

            self.add_solution(ti11, ti12, ti21, ti22, a_type)?;
            if a_type == ShapeEnum::Edge {
                break;
            }
            if b_split2 {
                i += 1;
            } else if j >= nb_cp {
                // In OCCT, when inner loop finishes without `break`, i stays unchanged and
                // we'd loop forever unless we advance! Wait: in OCCT `if (!bSplit2) { i = j; break; }`
                // only triggers on `!cond`. When all remaining j satisfy `cond`, they are added
                // to `aMI` and next outer iteration hits `aMI.Contains(i)` -> `++i`.
            }
        }
        Ok(())
    }

    fn add_solution(
        &mut self,
        t11: f64,
        t12: f64,
        t21: f64,
        t22: f64,
        the_type: ShapeEnum,
    ) -> Result<()> {
        let mut cp = CommonPrt::new();
        cp.set_type(the_type);
        let e1 = self.my_edge1.as_ref().unwrap().clone();
        let e2 = self.my_edge2.as_ref().unwrap().clone();
        if !self.my_swap {
            cp.set_edge1(e1);
            cp.set_edge2(e2);
            cp.set_range1_bounds(t11, t12);
            cp.append_range2_bounds(t21, t22);
        } else {
            cp.set_edge1(e2);
            cp.set_edge2(e1);
            cp.set_range1_bounds(t21, t22);
            cp.append_range2_bounds(t11, t12);
        }
        if the_type == ShapeEnum::Vertex {
            let (t1, t2) = self.find_best_solution(t11, t12, t21, t22)?;
            if !self.my_swap {
                cp.set_vertex_parameter1(t1);
                cp.set_vertex_parameter2(t2);
            } else {
                cp.set_vertex_parameter1(t2);
                cp.set_vertex_parameter2(t1);
            }
        }
        self.my_common_parts.push(cp);
        Ok(())
    }

    fn find_best_solution(&self, t11: f64, t12: f64, t21: f64, t22: f64) -> Result<(f64, f64)> {
        let c1 = self.my_curve1.as_ref().unwrap();
        let ct1 = CurveAdaptor::BRep(Box::new(c1.clone())).get_type();
        let res1 = resolution_for_curve(c1.geom_curve().curve().unwrap(), ct1, self.my_res_coeff1, self.my_tol)?;
        let g1 = self.my_geom1.as_ref().unwrap();
        let g2 = self.my_geom2.as_ref().unwrap();

        let mut d_min = precision::infinite();
        let sol_criteria = 5.0e-16;
        let touch_criteria = 5.0e-13;
        let mut b_touch = false;
        let mut b_touch_confirm = false;
        let mut t1_out = t11;
        let mut t2_out = t21;
        let mut t11_touch = t11;
        let mut t12_touch = t12;
        let mut t21_touch = t21;
        let mut t22_touch = t22;
        let mut is_sol_found = false;

        let mut ranges = Vec::new();
        let nb_s = split_range_on_segments(t11, t12, 3.0 * res1, 10, &mut ranges);
        let gac2_opt = if matches!(g2.as_ref(), Curve::Line(_) | Curve::Circle(_)) {
            None
        } else {
            Some(GeomAdaptorCurve::with_bounds(g2, t21, t22)?)
        };
        let mut proj_c2 = CurveProjector::new(g2, gac2_opt.as_ref(), t21, t22);
        for i in 0..nb_s {
            let (t1a, t1b) = ranges[i].range();
            let mut d = self.my_tol;
            let mut t1_min = 0.0;
            let mut t2_min = 0.0;
            let i_err = find_dist_pc_with_proj(
                t1a,
                t1b,
                g1,
                &mut proj_c2,
                sol_criteria,
                self.my_ptol1,
                &mut d,
                &mut t1_min,
                &mut t2_min,
                false,
            )?;
            if i_err != 1 {
                if d < d_min {
                    t1_out = t1_min;
                    t2_out = t2_min;
                    d_min = d;
                    is_sol_found = true;
                }
                if d < touch_criteria {
                    if b_touch {
                        t12_touch = t1_min;
                        t22_touch = t2_min;
                        b_touch_confirm = true;
                    } else {
                        t11_touch = t1_min;
                        t21_touch = t2_min;
                        b_touch = true;
                    }
                }
            }
        }
        if !is_sol_found || b_touch_confirm {
            t1_out = (t11_touch + t12_touch) * 0.5;
            let mut d = 0.0;
            let (i_err, t2_new) =
                dist_pc_with_proj(t1_out, g1, &mut proj_c2, sol_criteria, &mut d, -1)?;
            if i_err == 1 {
                t2_out = (t21_touch + t22_touch) * 0.5;
            } else {
                t2_out = t2_new;
            }
        }
        Ok((t1_out, t2_out))
    }

    fn compute_line_line(&mut self) -> Result<()> {
        let a_tol = self.my_tol * self.my_tol;
        let ca1 = CurveAdaptor::BRep(Box::new(self.my_curve1.as_ref().unwrap().clone()));
        let ca2 = CurveAdaptor::BRep(Box::new(self.my_curve2.as_ref().unwrap().clone()));
        let l1 = ca1.line()?;
        let l2 = ca2.line()?;
        let d1 = *l1.direction();
        let d2 = *l2.direction();

        let angle = d1.angle(&d2);
        let mut is_coincide = angle < precision::angular();
        if is_coincide && l1.square_distance(l2.location()) > a_tol {
            return Ok(());
        }

        let (t11, t12) = self.my_range1.range();
        let (t21, t22) = self.my_range2.range();
        let p11 = elclib::value_lin(t11, &l1);
        let p12 = elclib::value_lin(t12, &l1);

        if !is_coincide {
            let mut o2 = *l2.location();
            if !precision::is_infinite(t21) && !precision::is_infinite(t22) {
                o2 = elclib::value_lin((t21 + t22) / 2.0, &l2);
            }
            let v1 = Vec3::from_points(&o2, &p11).crossed(&Vec3::from_dir(&d2));
            let v2 = Vec3::from_points(&o2, &p12).crossed(&Vec3::from_dir(&d2));
            let sq1 = v1.square_magnitude();
            let sq2 = v2.square_magnitude();
            is_coincide = sq1 <= a_tol && sq2 <= a_tol;
            if !is_coincide && v1.dot(&v2) > 0.0 {
                return Ok(());
            }
        }

        let e1 = self.my_edge1.as_ref().unwrap().clone();
        let e2 = self.my_edge2.as_ref().unwrap().clone();
        let mut cp = CommonPrt::new();
        cp.set_edge1(e1.clone());
        cp.set_edge2(e2.clone());

        if is_coincide {
            let mut ct21 = elclib::parameter_lin(&l2, &p11);
            let mut ct22 = elclib::parameter_lin(&l2, &p12);
            if (ct21 > t22 && ct22 > t22) || (ct21 < t21 && ct22 < t21) {
                return Ok(());
            }
            if ct21 > ct22 {
                std::mem::swap(&mut ct21, &mut ct22);
            }
            if ct21 >= t21 {
                if ct22 <= t22 {
                    cp.set_range1_bounds(t11, t12);
                    cp.set_all_null_flag(true);
                    cp.append_range2_bounds(ct21, ct22);
                } else {
                    cp.set_range1_bounds(t11, t12 - (ct22 - t22));
                    cp.append_range2_bounds(ct21, t22);
                }
            } else {
                cp.set_range1_bounds(t11 + (t21 - ct21), t12);
                cp.append_range2_bounds(t21, ct22);
            }
            cp.set_type(ShapeEnum::Edge);
            // Faithful OCCT copy-constructor quirk: Append(cp) resets myAllNullFlag = false.
            self.my_common_parts.push(cp.clone());
            return Ok(());
        }

        let o1o2 = Vec3::from_points(l1.location(), l2.location());
        let cross = d1.xyz().crossed(d2.xyz());
        let cross_n = cross.normalized()?;
        let dist_ll = o1o2.dot(&Vec3::from_xyz(cross_n));
        if dist_ll.abs() > self.my_tol {
            return Ok(());
        }

        // Fast check for shared vertex
        let mut exp1 = occt_topo::Explorer::find(e1.as_shape(), ShapeEnum::Vertex);
        while exp1.more() {
            let mut exp2 = occt_topo::Explorer::find(e2.as_shape(), ShapeEnum::Vertex);
            while exp2.more() {
                if exp1.current().is_same(exp2.current()) {
                    return Ok(());
                }
                exp2.next();
            }
            exp1.next();
        }

        let sq_sin = cross.square_modulus();
        let mut t2 = (d1.xyz() * o1o2.dot(&Vec3::from_dir(&d1)) - o1o2.xyz()).dot(d2.xyz());
        t2 /= sq_sin;
        if t2 < t21 || t2 > t22 {
            return Ok(());
        }
        let p2 = elclib::value_lin(t2, &l2);
        let t1 = Vec3::from_points(l1.location(), &p2).dot(&Vec3::from_dir(&d1));
        if t1 < t11 || t1 > t12 {
            return Ok(());
        }
        let p1 = elclib::value_lin(t1, &l1);
        if p1.square_distance(&p2) > a_tol {
            return Ok(());
        }

        let dt1 = Tools::compute_int_range(self.my_tol1, self.my_tol2, angle);
        let dt2 = Tools::compute_int_range(self.my_tol2, self.my_tol1, angle);
        cp.set_range1_bounds(t1 - dt1, t1 + dt1);
        cp.append_range2_bounds(t2 - dt2, t2 + dt2);
        cp.set_type(ShapeEnum::Vertex);
        cp.set_vertex_parameter1(t1);
        cp.set_vertex_parameter2(t2);
        self.my_common_parts.push(cp);
        Ok(())
    }

    fn is_intersection(&self, t11: f64, t12: f64, t21: f64, t22: f64) -> Result<bool> {
        let mut b_ret = true;
        let mut a_coef = 1.0e+5;
        if (t12 - t11) > a_coef * self.my_res1 && (t22 - t21) > a_coef * self.my_res2 {
            a_coef = 5000.0;
        } else {
            let tr_min = cmin((t12 - t11) / self.my_res1, (t22 - t21) / self.my_res2);
            a_coef = tr_min / 100.0;
            if a_coef < 1.0 {
                a_coef = 1.0;
            }
        }
        let mut a_criteria = a_coef * self.my_tol;
        a_criteria *= a_criteria;

        let g1 = self.my_geom1.as_ref().unwrap();
        let g2 = self.my_geom2.as_ref().unwrap();
        let d11 = g1.d1(t11)?;
        let d12 = g1.d1(t12)?;
        let d21 = g2.d1(t21)?;
        let d22 = g2.d1(t22)?;

        let s11_21 = d11.p.square_distance(&d21.p) < a_criteria;
        let s11_22 = d11.p.square_distance(&d22.p) < a_criteria;
        let s12_21 = d12.p.square_distance(&d21.p) < a_criteria;
        let s12_22 = d12.p.square_distance(&d22.p) < a_criteria;

        if (s11_21 && s12_22) || (s11_22 && s12_21) {
            if a_coef == 1.0 {
                return Ok(true);
            }
            let ang_crit = 5.0e-3;
            let mut ang1 = 0.0;
            let mut ang2 = 0.0;
            let sq_c = precision::square_confusion();
            if d11.d1.square_magnitude() > sq_c
                && d12.d1.square_magnitude() > sq_c
                && d21.d1.square_magnitude() > sq_c
                && d22.d1.square_magnitude() > sq_c
            {
                if s11_21 && s12_22 {
                    ang1 = d11.d1.angle(&d21.d1)?;
                    ang2 = d12.d1.angle(&d22.d1)?;
                } else {
                    ang1 = d11.d1.angle(&d22.d1)?;
                    ang2 = d12.d1.angle(&d21.d1)?;
                }
            }
            if (ang1 < ang_crit || (std::f64::consts::PI - ang1) < ang_crit)
                || (ang2 < ang_crit || (std::f64::consts::PI - ang2) < ang_crit)
            {
                let mut d = precision::infinite();
                let mut t1m = 0.0;
                let mut t2m = 0.0;
                let i_err = find_dist_pc(
                    t11,
                    t12,
                    g1,
                    g2,
                    t21,
                    t22,
                    self.my_tol,
                    self.my_res1,
                    &mut d,
                    &mut t1m,
                    &mut t2m,
                    false,
                )?;
                b_ret = i_err == 2;
            }
        }
        Ok(b_ret)
    }

    fn check_coincidence(
        &self,
        t11: f64,
        t12: f64,
        t21: f64,
        t22: f64,
        criteria: f64,
        curve_res1: f64,
    ) -> Result<i32> {
        let g1 = self.my_geom1.as_ref().unwrap();
        let g2 = self.my_geom2.as_ref().unwrap();
        let mut d_max = -1.0;
        let nb = 10;
        let mut ranges = Vec::new();
        let nb1 = split_range_on_segments(t11, t12, curve_res1, nb, &mut ranges);

        let gac2_opt = if matches!(g2.as_ref(), Curve::Line(_) | Curve::Circle(_)) {
            None
        } else {
            Some(GeomAdaptorCurve::with_bounds(g2, t21, t22)?)
        };
        let mut proj = CurveProjector::new(g2, gac2_opt.as_ref(), t21, t22);

        for i in 0..nb1.saturating_sub(1) {
            let t1b = ranges[i].last();
            let (i_err, _) = dist_pc_with_proj(t1b, g1, &mut proj, criteria, &mut d_max, 1)?;
            if i_err != 0 {
                return Ok(i_err);
            }
        }
        if nb1 < nb {
            return Ok(0);
        }
        for i in 1..nb1.saturating_sub(1) {
            let (t1a, t1b) = ranges[i].range();
            let mut t1m = 0.0;
            let mut t2m = 0.0;
            let i_err = find_dist_pc_with_proj(
                t1a, t1b, g1, &mut proj, criteria, curve_res1, &mut d_max, &mut t1m, &mut t2m,
                true,
            )?;
            if i_err != 0 {
                return Ok(i_err);
            }
        }
        Ok(0)
    }
}

fn bnd_build_box(bac: &CurveAdaptor, t1: f64, t2: f64, tol: f64, box_out: &mut BndBox) -> Result<()> {
    let mut b = BndBox::new();
    add_curve_adaptor_range(bac, t1, t2, tol, &mut b)?;
    *box_out = b;
    Ok(())
}

fn point_box_distance(b: &BndBox, p: &Pnt) -> f64 {
    let pc = [p.x(), p.y(), p.z()];
    let (xmin, ymin, zmin, xmax, ymax, zmax) = match b.get() {
        Ok(v) => v,
        Err(_) => return 0.0,
    };
    let bmin = [xmin, ymin, zmin];
    let bmax = [xmax, ymax, zmax];
    let mut dist = 0.0;
    for i in 0..3 {
        let r1 = bmin[i] - pc[i];
        if r1 > 0.0 {
            dist += r1 * r1;
            continue;
        }
        let r2 = pc[i] - bmax[i];
        if r2 > 0.0 {
            dist += r2 * r2;
        }
    }
    dist.sqrt()
}

fn split_range_on_segments(
    t1: f64,
    t2: f64,
    res: f64,
    nb_seg: usize,
    segs: &mut Vec<Range>,
) -> usize {
    let diff = t2 - t1;
    if diff < res || nb_seg == 1 {
        segs.push(Range::new(t1, t2));
        return 1;
    }
    let mut n = nb_seg;
    let mut dt = diff / (n as f64);
    if dt < res {
        n = (diff / res) as usize + 1;
        dt = diff / (n as f64);
    }
    let mut t1x = t1;
    for _ in 1..n {
        let t2x = t1x + dt;
        segs.push(Range::new(t1x, t2x));
        t1x = t2x;
    }
    segs.push(Range::new(t1x, t2));
    n
}

fn find_parameters(
    bac: &CurveAdaptor,
    t1: f64,
    t2: f64,
    tol: f64,
    res: f64,
    ptol: f64,
    res_coeff: f64,
    cbox: &BndBox,
) -> Result<Option<(f64, f64)>> {
    let a_cf = 0.618_033_988_749_894_9;
    let mut cbx = *cbox;
    cbx.set_gap(cbx.get_gap() + tol);
    let curve_type = bac.get_type();
    let geom_curve = match bac {
        CurveAdaptor::BRep(b) => b.geom_curve().curve(),
        CurveAdaptor::Geom(g) => g.curve(),
        _ => {
            return Ok(Some((t1, t2)));
        }
    };
    let max_dt = (t2 - t1) * 0.01;
    let mut tb1 = t1;
    let mut tb2 = t2;

    for i in 0..2 {
        let mut tb = if i == 0 { t1 } else { t2 };
        let t = if i == 0 { t2 } else { tb1 };
        let c = if i == 0 { 1.0 } else { -1.0 };
        let mut dt = res;
        let mut dist_p = 0.0;
        let mut b_ret = false;
        let mut k = 1.0;

        while c * (t - tb) >= 0.0 {
            let p = bac.value(tb)?;
            let dist = point_box_distance(cbox, &p);
            if dist > tol {
                if dist_p > 0.0 {
                    let mut to_grow = false;
                    if (dist_p - dist).abs() / dist_p < 0.1 {
                        dt = resolution_for_curve(geom_curve.unwrap(), curve_type, res_coeff, k * dist)?;
                        if dt < max_dt {
                            to_grow = true;
                            k *= 2.0;
                        }
                    }
                    if !to_grow {
                        k = 1.0;
                        dt = resolution_for_curve(geom_curve.unwrap(), curve_type, res_coeff, dist)?;
                    }
                }
                tb += c * dt;
            } else {
                b_ret = true;
                break;
            }
            dist_p = dist;
        }

        if !b_ret {
            if i == 0 {
                return Ok(None);
            } else {
                tb = tb1;
                dt = t2 - tb1;
            }
        }

        let t_orig = if i == 0 { t1 } else { t2 };
        if tb != t_orig {
            let mut t_in = tb;
            let mut t_out = tb - c * dt;
            let mut diff = t_in - t_out;
            while diff.abs() > ptol {
                tb = t_out + diff * a_cf;
                let p = bac.value(tb)?;
                if cbx.is_out_pnt(&p) {
                    t_out = tb;
                } else {
                    t_in = tb;
                }
                diff = t_in - t_out;
            }
        }
        if i == 0 {
            tb1 = tb;
        } else {
            tb2 = tb;
        }
    }
    Ok(Some((tb1, tb2)))
}

/// Reusable point-on-curve projector matching `ProjectPointOnCurve::with_range`
/// bit-for-bit while reusing `ExtPC` initialization across repeated queries on
/// non-elementary curves (BSpline, Bezier, Ellipse, etc.).
enum CurveProjector<'a> {
    FastElem {
        curve: &'a HCurve,
        t1: f64,
        t2: f64,
    },
    Generic {
        gac: &'a GeomAdaptorCurve,
        t1: f64,
        t2: f64,
        ext: Option<Box<ExtPC<'a, GeomAdaptorCurve>>>,
    },
}

impl<'a> CurveProjector<'a> {
    fn new(curve: &'a HCurve, gac: Option<&'a GeomAdaptorCurve>, t1: f64, t2: f64) -> Self {
        match gac {
            Some(g) => Self::Generic {
                gac: g,
                t1,
                t2,
                ext: None,
            },
            None => Self::FastElem { curve, t1, t2 },
        }
    }

    fn project(&mut self, p: &Pnt) -> Result<Option<(f64, f64)>> {
        match self {
            Self::FastElem { curve, t1, t2 } => {
                let proj = ProjectPointOnCurve::with_range(p, curve, *t1, *t2)?;
                if proj.nb_points() == 0 {
                    Ok(None)
                } else {
                    Ok(Some((
                        proj.lower_distance()?,
                        proj.lower_distance_parameter()?,
                    )))
                }
            }
            Self::Generic { gac, t1, t2, ext } => {
                if ext.is_none() {
                    *ext = Some(Box::new(ExtPC::initialized(*gac, *t1, *t2, 1.0e-10)?));
                }
                let e = ext.as_deref_mut().unwrap();
                e.perform(p)?;
                if !e.is_done() {
                    return Ok(None);
                }
                let n = e.nb_ext()?;
                if n <= 0 {
                    return Ok(None);
                }
                let mut dmin = e.square_distance(1)?;
                let mut best = 1;
                for i in 2..=n {
                    let d = e.square_distance(i)?;
                    if d < dmin {
                        dmin = d;
                        best = i;
                    }
                }
                Ok(Some((dmin.sqrt(), e.point(best)?.parameter())))
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn dist_pc_with_proj(
    t1: f64,
    c1: &HCurve,
    proj: &mut CurveProjector<'_>,
    criteria: f64,
    d_out: &mut f64,
    i_c: i32,
) -> Result<(i32, f64)> {
    let p1 = c1.d0(t1)?;
    let Some((d, t2)) = proj.project(&p1)? else {
        return Ok((1, 0.0));
    };
    *d_out = d;
    if (i_c as f64) * (d - criteria) > 0.0 {
        return Ok((2, t2));
    }
    Ok((0, t2))
}

#[allow(clippy::too_many_arguments)]
fn dist_pc_max_with_proj(
    t1: f64,
    c1: &HCurve,
    proj: &mut CurveProjector<'_>,
    criteria: f64,
    d_max: &mut f64,
    t1_max: &mut f64,
    t2_max: &mut f64,
    i_c: i32,
) -> Result<(i32, f64)> {
    let mut d = 0.0;
    let (i_err, t2) = dist_pc_with_proj(t1, c1, proj, criteria, &mut d, i_c)?;
    if i_err == 1 {
        return Ok((i_err, d));
    }
    if (i_c as f64) * (d - *d_max) > 0.0 {
        *d_max = d;
        *t1_max = t1;
        *t2_max = t2;
    }
    Ok((i_err, d))
}

#[allow(clippy::too_many_arguments)]
fn find_dist_pc(
    t1a: f64,
    t1b: f64,
    c1: &HCurve,
    c2: &HCurve,
    t21: f64,
    t22: f64,
    criteria: f64,
    eps: f64,
    d_max: &mut f64,
    t1_max: &mut f64,
    t2_max: &mut f64,
    b_max_dist: bool,
) -> Result<i32> {
    let gac2_opt = if matches!(c2.as_ref(), Curve::Line(_) | Curve::Circle(_)) {
        None
    } else {
        Some(GeomAdaptorCurve::with_bounds(c2, t21, t22)?)
    };
    let mut proj = CurveProjector::new(c2, gac2_opt.as_ref(), t21, t22);
    find_dist_pc_with_proj(
        t1a, t1b, c1, &mut proj, criteria, eps, d_max, t1_max, t2_max, b_max_dist,
    )
}

#[allow(clippy::too_many_arguments)]
fn find_dist_pc_with_proj(
    t1a: f64,
    t1b: f64,
    c1: &HCurve,
    proj: &mut CurveProjector<'_>,
    criteria: f64,
    eps: f64,
    d_max: &mut f64,
    t1_max: &mut f64,
    t2_max: &mut f64,
    b_max_dist: bool,
) -> Result<i32> {
    let i_c = if b_max_dist { 1 } else { -1 };
    let gs = 0.618_033_988_749_894_9;
    let mut a = t1a;
    let mut b = t1b;

    let (i_err, _) = dist_pc_max_with_proj(a, c1, proj, criteria, d_max, t1_max, t2_max, i_c)?;
    if i_err == 2 {
        return Ok(i_err);
    }
    let (i_err, _) = dist_pc_max_with_proj(b, c1, proj, criteria, d_max, t1_max, t2_max, i_c)?;
    if i_err == 2 {
        return Ok(i_err);
    }

    let mut xp = a + (b - a) * gs;
    let mut xl = b - (b - a) * gs;
    let (i_err, mut yp) =
        dist_pc_max_with_proj(xp, c1, proj, criteria, d_max, t1_max, t2_max, i_c)?;
    if i_err != 0 {
        return Ok(i_err);
    }
    let (i_err, mut yl) =
        dist_pc_max_with_proj(xl, c1, proj, criteria, d_max, t1_max, t2_max, i_c)?;
    if i_err != 0 {
        return Ok(i_err);
    }

    let an_eps = cmax(eps, occt_bspl::epsilon(cmax(a.abs(), b.abs())) * 10.0);
    loop {
        let i_err = if (i_c as f64) * (yp - yl) > 0.0 {
            a = xl;
            xl = xp;
            yl = yp;
            xp = a + (b - a) * gs;
            let (e, y) =
                dist_pc_max_with_proj(xp, c1, proj, criteria, d_max, t1_max, t2_max, i_c)?;
            yp = y;
            e
        } else {
            b = xp;
            xp = xl;
            yp = yl;
            xl = b - (b - a) * gs;
            let (e, y) =
                dist_pc_max_with_proj(xl, c1, proj, criteria, d_max, t1_max, t2_max, i_c)?;
            yl = y;
            e
        };
        if i_err != 0 {
            if i_err == 2 && !b_max_dist {
                let xm = (a + b) * 0.5;
                let _ = dist_pc_max_with_proj(xm, c1, proj, criteria, d_max, t1_max, t2_max, i_c)?;
            }
            return Ok(i_err);
        }
        if (b - a) < an_eps {
            break;
        }
    }
    Ok(0)
}

fn type_to_integer(ct: CurveType) -> i32 {
    match ct {
        CurveType::Line => 0,
        CurveType::Hyperbola | CurveType::Parabola => 1,
        CurveType::Circle | CurveType::Ellipse => 2,
        CurveType::BezierCurve | CurveType::BSplineCurve => 3,
        _ => 4,
    }
}

fn resolution_coeff(bac: &BRepAdaptorCurve, ca: &CurveAdaptor, range: &Range) -> Result<f64> {
    let curve = bac.geom_curve().curve().unwrap();
    let ct = ca.get_type();
    match ct {
        CurveType::Circle => {
            if let Curve::Circle(ci) = curve.as_ref() {
                return Ok(1.0 / (2.0 * ci.radius()));
            }
        }
        CurveType::Ellipse => {
            if let Curve::Ellipse(el) = curve.as_ref() {
                return Ok(1.0 / el.major_radius());
            }
        }
        CurveType::OffsetCurve => {
            if let Curve::Offset(off) = curve.as_ref() {
                let gbasis = GeomAdaptorCurve::new(off.basis_curve())?;
                match gbasis.get_type() {
                    CurveType::Line => return Ok(0.0),
                    CurveType::Circle => {
                        return Ok(1.0 / (2.0 * (off.offset() + gbasis.circle()?.radius())));
                    }
                    CurveType::Ellipse => {
                        return Ok(1.0 / (off.offset() + gbasis.ellipse()?.major_radius()));
                    }
                    _ => {}
                }
            }
        }
        CurveType::Hyperbola | CurveType::Parabola | CurveType::OtherCurve => {}
        _ => return Ok(0.0),
    }

    let nb_p = 30;
    let (t1, t2) = range.range();
    let dt = (t2 - t1) / (nb_p as f64);
    let mut t = t1;
    let mut k_min = 10.0;
    let mut p1 = ca.value(t1)?;
    for _ in 1..=nb_p {
        t += dt;
        let p2 = ca.value(t)?;
        let dist = p1.distance(&p2);
        let k = dt / dist;
        if k < k_min {
            k_min = k;
        }
        p1 = p2;
    }
    Ok(k_min)
}

fn resolution_for_curve(
    curve: &HCurve,
    ct: CurveType,
    res_coeff: f64,
    r3d: f64,
) -> Result<f64> {
    match ct {
        CurveType::Line => Ok(r3d),
        CurveType::Circle => {
            let dt = res_coeff * r3d;
            Ok(if dt <= 1.0 { 2.0 * dt.asin() } else { 2.0 * std::f64::consts::PI })
        }
        CurveType::BezierCurve => {
            if let Curve::Bezier(bz) = curve.as_ref() {
                Ok(bz.resolution(r3d))
            } else {
                Ok(res_coeff * r3d)
            }
        }
        CurveType::BSplineCurve => {
            if let Curve::BSpline(bs) = curve.as_ref() {
                Ok(bs.resolution(r3d))
            } else {
                Ok(res_coeff * r3d)
            }
        }
        CurveType::OffsetCurve => {
            if let Curve::Offset(off) = curve.as_ref() {
                let gbasis = GeomAdaptorCurve::new(off.basis_curve())?;
                match gbasis.get_type() {
                    CurveType::Line => return Ok(r3d),
                    CurveType::Circle => {
                        let dt = res_coeff * r3d;
                        return Ok(if dt <= 1.0 {
                            2.0 * dt.asin()
                        } else {
                            2.0 * std::f64::consts::PI
                        });
                    }
                    _ => {}
                }
            }
            Ok(res_coeff * r3d)
        }
        _ => Ok(res_coeff * r3d),
    }
}

fn curve_deflection(ca: &CurveAdaptor, range: &Range) -> Result<f64> {
    let mut defl = 0.0;
    let nb_p = 10;
    let (t1, t2) = range.range();
    let dt = (t2 - t1) / (nb_p as f64);
    let mut t = t1;
    let mut v1 = ca.d1(t1)?.d1;
    for _ in 1..=nb_p {
        t += dt;
        let v2 = ca.d1(t)?.d1;
        if v1.magnitude() > gp::resolution() && v2.magnitude() > gp::resolution() {
            let d1 = Dir::from_vec(v1)?;
            let d2 = Dir::from_vec(v2)?;
            defl += d1.angle(&d2);
        }
        v1 = v2;
    }
    Ok(defl)
}

fn is_closed(curve: &HCurve, t1: f64, t2: f64, tol: f64, res: f64) -> Result<bool> {
    if (t1 - t2).abs() < res {
        return Ok(false);
    }
    let p1 = curve.d0(t1)?;
    let p2 = curve.d0(t2)?;
    Ok(p1.distance(&p2) < tol)
}
