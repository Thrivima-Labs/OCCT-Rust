//! Port of GeomInt_IntSS.hxx, .lxx, .cxx, _1.cxx.

use crate::check_bspline::{check_and_fix_tangent_2d, check_and_fix_tangent_3d};
use crate::error::{Error, Result};
use crate::geom_int::adjust_periodic;
use crate::knot_tools::define_par_type;
use crate::line_constructor::LineConstructor;
use crate::line_tool;
use crate::wl_approx::WLApprox;
use occt_approx::app_par_curves::MultiBSpCurve;
use occt_approx::bspl_compute_line::ParametrizationType;
use occt_approx2::approx_curve_on_surface::ApproxCurveOnSurface;
use occt_bnd::bnd_box2d::BndBox2d;
use occt_brepadaptor::Curve2dAdaptor;
use occt_bspl::{bsplclib, epsilon};
use occt_projapprox::geom_proj_lib;
use occt_extrema2::ext_ps::ExtPS;
use occt_extrema2::gen_ext_ps::ExtAlgo;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d, Line2d, TrimmedCurve2d};
use occt_geom::{
    BSplineCurve, Circle, Curve, Ellipse, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface, Hyperbola,
    Line as GeomLine, Parabola, Shape, SurfaceType, TrimmedCurve,
};
use occt_gp::gp::resolution;
use occt_gp::{elslib, precision, Dir2d, Pln, Pnt, Pnt2d, Vec2d};
use occt_int2d::ginter::GInter;
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::adaptor::Surface;
use occt_intss::intpatch::intersection::{define_uv_max_step, prepare_surfaces, Intersection};
use occt_intss::intpatch::line::IType;
use occt_intss::intpatch::rline::RLine;
use occt_intss::intpatch::wline::WLine;
use occt_intss::intsurf::quadric::Quadric;
use occt_topo::top_abs::State;
use std::f64::consts::PI;
use std::sync::Arc;

fn make_ga2d(c: &HCurve2d) -> Result<occt_geom::Geom2dAdaptorCurve> {
    Ok(occt_geom::Geom2dAdaptorCurve::new(c)?)
}

fn surf_from_hsurface(s: &HSurface) -> Result<Surface> {
    Ok(Surface::Geom(GeomAdaptorSurface::new(s)?))
}

fn surface_to_hsurface(s: &Surface) -> Result<HSurface> {
    match s {
        Surface::Geom(g) => g.surface().cloned().ok_or(Error::Construction("GeomInt_IntSS: no surface")),
        Surface::Transformed(t) => t
            .geom_surface_transformed()?
            .cloned()
            .ok_or(Error::Construction("GeomInt_IntSS: no transformed surface")),
        _ => Err(Error::NotImplemented("GeomInt_IntSS: MakeSurface for swept surface")),
    }
}

fn curve2d_adaptor_to_geom(c: &Curve2dAdaptor) -> Result<HCurve2d> {
    match c {
        Curve2dAdaptor::Geom(g) => g.curve().cloned().ok_or(Error::Construction("TreatRLine: no 2d curve")),
        Curve2dAdaptor::Line(l) => Ok(Arc::new(Curve2d::Line(Line2d::from_lin2d(&l.line())))),
    }
}

fn adjust_u_periodic(s: &HSurface, c2d: &mut Curve2d) -> Result<()> {
    if !s.is_u_periodic() {
        return Ok(());
    }
    let eps = precision::p_confusion();
    let a_epsilon = epsilon(10.0);
    let (umin, umax, _vmin, _vmax) = s.bounds();
    let period = s.u_period()?;
    let t1 = c2d.first_parameter();
    let t2 = c2d.last_parameter();
    let tx = t1 + 0.467 * (t2 - t1);
    let px = c2d.value(tx)?;
    let mut ux = px.x();
    if ux.abs() < a_epsilon {
        ux = 0.0;
    }
    if (ux - period).abs() < a_epsilon {
        ux = period;
    }
    let mut du = 0.0;
    if period > 0.0 && period.is_finite() && ux.is_finite() && umin.is_finite() && umax.is_finite() {
        if ux < umin - eps {
            if (umin - eps) - ux > 16.0 * period {
                let k = (((umin - eps) - ux) / period).floor();
                ux += k * period;
                du += k * period;
            }
            for _ in 0..32 {
                if ux >= umin - eps {
                    break;
                }
                ux += period;
                du += period;
            }
        }
        if ux > umax + eps {
            if ux - (umax + eps) > 16.0 * period {
                let k = ((ux - (umax + eps)) / period).floor();
                ux -= k * period;
                du -= k * period;
            }
            for _ in 0..32 {
                if ux <= umax + eps {
                    break;
                }
                ux -= period;
                du -= period;
            }
        }
    }
    if du != 0.0 {
        c2d.translate(&Vec2d::new(du, 0.0))?;
    }
    Ok(())
}

fn get_quadric(hs: &Surface) -> Result<Quadric> {
    let mut quad = Quadric::from_plane(&Pln::default());
    match hs.get_type()? {
        SurfaceType::Plane => quad.set_plane(&hs.plane()?),
        SurfaceType::Cylinder => quad.set_cylinder(&hs.cylinder()?),
        SurfaceType::Cone => quad.set_cone(&hs.cone()?),
        SurfaceType::Sphere => quad.set_sphere(&hs.sphere()?),
        SurfaceType::Torus => quad.set_torus(&hs.torus()?),
        _ => return Err(Error::Construction("GeomInt_IntSS::MakeCurve")),
    }
    Ok(quad)
}

fn parameters_two(hs1: &Surface, hs2: &Surface, ptref: &Pnt) -> Result<(f64, f64, f64, f64)> {
    let q1 = get_quadric(hs1)?;
    let q2 = get_quadric(hs2)?;
    let (u1, v1) = q1.parameters(ptref);
    let (u2, v2) = q2.parameters(ptref);
    Ok((u1, v1, u2, v2))
}

fn parameters_of_nearest(ext: &ExtPS) -> Result<Option<(f64, f64)>> {
    let nb = ext.nb_ext()?;
    if !ext.is_done() || nb == 0 {
        return Ok(None);
    }
    let mut idx = 1;
    let mut min_sqd = ext.square_distance(1)?;
    for i in 2..=nb {
        let sqd = ext.square_distance(i)?;
        if sqd < min_sqd {
            min_sqd = sqd;
            idx = i;
        }
    }
    Ok(Some(ext.point(idx)?.parameter()))
}

fn intersect_curve_and_boundary(c2d: Option<&HCurve2d>, bounds: &[Option<HCurve2d>; 4], tol: f64, out: &mut Vec<f64>) -> Result<()> {
    let Some(c2d) = c2d else { return Ok(()) };
    let ac1 = make_ga2d(c2d)?;
    for b in bounds.iter().flatten() {
        let ac2 = make_ga2d(b)?;
        let mut inter = GInter::new();
        inter.perform(&ac1, &ac2, tol, tol)?;
        if !inter.is_done() || inter.is_empty()? {
            continue;
        }
        for i in 1..=inter.nb_points()? {
            out.push(inter.point(i)?.param_on_first());
        }
        for i in 1..=inter.nb_segments()? {
            let seg = inter.segment(i)?;
            let u1 = if seg.has_first_point() {
                seg.first_point()?.param_on_first()
            } else {
                c2d.first_parameter()
            };
            let u2 = if seg.has_last_point() {
                seg.last_point()?.param_on_first()
            } else {
                c2d.last_parameter()
            };
            out.push(u1);
            out.push(u2);
        }
    }
    Ok(())
}

fn is_degenerated(gahs: &Surface, ahc2d: &Curve2dAdaptor, first_par: f64, last_par: f64) -> Result<bool> {
    let sq_tol = precision::confusion() * precision::confusion();
    let p2d = ahc2d.value(first_par)?;
    let p1 = gahs.value(p2d.x(), p2d.y())?;
    let p2d = ahc2d.value(last_par)?;
    let p2 = gahs.value(p2d.x(), p2d.y())?;
    if p1.square_distance(&p2) > sq_tol {
        return Ok(false);
    }
    let p2d = ahc2d.value(0.5 * (first_par + last_par))?;
    let p2 = gahs.value(p2d.x(), p2d.y())?;
    Ok(p1.square_distance(&p2) <= sq_tol)
}

fn make_2d_poles(mbspc: &MultiBSpCurve, curve_idx: i32) -> Vec<Pnt2d> {
    let np = mbspc.nb_poles();
    (1..=np)
        .map(|k| {
            let p = mbspc.curve.pole2d(curve_idx, k);
            Pnt2d::new(p[0], p[1])
        })
        .collect()
}

fn make_3d_poles(mbspc: &MultiBSpCurve, curve_idx: i32) -> Vec<Pnt> {
    let np = mbspc.nb_poles();
    (1..=np)
        .map(|k| {
            let p = mbspc.curve.pole(curve_idx, k);
            Pnt::new(p[0], p[1], p[2])
        })
        .collect()
}

/// Result of `IntSS::treat_rline`: `(c3d, c2d1, c2d2, tol_reached)`.
pub type RLineCurves = (Option<HCurve>, Option<HCurve2d>, Option<HCurve2d>, f64);

/// GeomInt_IntSS
pub struct IntSS {
    intersector: Intersection,
    lconstruct: LineConstructor,
    hs1: Option<Surface>,
    hs2: Option<Surface>,
    same_hs: bool,
    nbrestr: usize,
    sline: Vec<HCurve>,
    sline_s1: Vec<Option<HCurve2d>>,
    sline_s2: Vec<Option<HCurve2d>>,
    tol_reached2d: f64,
    tol_reached3d: f64,
    tol_check: f64,
    tol_ang_check: f64,
}

impl Default for IntSS {
    fn default() -> Self {
        Self::new()
    }
}

impl IntSS {
    pub fn new() -> Self {
        IntSS {
            intersector: Intersection::new(),
            lconstruct: LineConstructor::new(),
            hs1: None,
            hs2: None,
            same_hs: false,
            nbrestr: 0,
            sline: Vec::new(),
            sline_s1: Vec::new(),
            sline_s2: Vec::new(),
            tol_reached2d: 0.0,
            tol_reached3d: 0.0,
            tol_check: 1.0e-7,
            tol_ang_check: 1.0e-6,
        }
    }

    pub fn set_tol_fix_tangents(&mut self, tol_check: f64, tol_ang_check: f64) {
        self.tol_check = tol_check;
        self.tol_ang_check = tol_ang_check;
    }

    pub fn tol_fix_tangents(&self) -> (f64, f64) {
        (self.tol_check, self.tol_ang_check)
    }

    /// Perform(S1, S2, Tol, Approx, ApproxS1, ApproxS2)
    pub fn perform(
        &mut self,
        s1: &HSurface,
        s2: &HSurface,
        tol: f64,
        approx: bool,
        approx_s1: bool,
        approx_s2: bool,
    ) -> Result<()> {
        let same = Arc::ptr_eq(s1, s2);
        let hs1 = surf_from_hsurface(s1)?;
        let hs2 = if same { hs1.clone() } else { surf_from_hsurface(s2)? };
        self.hs1 = Some(hs1);
        self.hs2 = Some(hs2);
        self.same_hs = same;
        self.internal_perform(tol, approx, approx_s1, approx_s2, false, 0.0, 0.0, 0.0, 0.0)
    }

    /// Perform(HS1, HS2, Tol, Approx, ApproxS1, ApproxS2)
    #[allow(clippy::too_many_arguments)]
    pub fn perform_adapted(
        &mut self,
        hs1: &Surface,
        hs2: &Surface,
        tol: f64,
        approx: bool,
        approx_s1: bool,
        approx_s2: bool,
        same_hs: bool,
    ) -> Result<()> {
        self.hs1 = Some(hs1.clone());
        self.hs2 = Some(hs2.clone());
        self.same_hs = same_hs;
        self.internal_perform(tol, approx, approx_s1, approx_s2, false, 0.0, 0.0, 0.0, 0.0)
    }

    /// Perform(S1, S2, Tol, U1, V1, U2, V2, Approx, ApproxS1, ApproxS2)
    #[allow(clippy::too_many_arguments)]
    pub fn perform_with_start(
        &mut self,
        s1: &HSurface,
        s2: &HSurface,
        tol: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        approx: bool,
        approx_s1: bool,
        approx_s2: bool,
    ) -> Result<()> {
        let same = Arc::ptr_eq(s1, s2);
        let hs1 = surf_from_hsurface(s1)?;
        let hs2 = if same { hs1.clone() } else { surf_from_hsurface(s2)? };
        self.hs1 = Some(hs1);
        self.hs2 = Some(hs2);
        self.same_hs = same;
        self.internal_perform(tol, approx, approx_s1, approx_s2, true, u1, v1, u2, v2)
    }

    /// Perform(HS1, HS2, Tol, U1, V1, U2, V2, Approx, ApproxS1, ApproxS2)
    #[allow(clippy::too_many_arguments)]
    pub fn perform_adapted_with_start(
        &mut self,
        hs1: &Surface,
        hs2: &Surface,
        tol: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        approx: bool,
        approx_s1: bool,
        approx_s2: bool,
        same_hs: bool,
    ) -> Result<()> {
        self.hs1 = Some(hs1.clone());
        self.hs2 = Some(hs2.clone());
        self.same_hs = same_hs;
        self.internal_perform(tol, approx, approx_s1, approx_s2, true, u1, v1, u2, v2)
    }

    #[allow(clippy::too_many_arguments)]
    fn internal_perform(
        &mut self,
        tol: f64,
        approx: bool,
        approx_s1: bool,
        approx_s2: bool,
        use_start: bool,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
    ) -> Result<()> {
        self.tol_reached2d = 0.0;
        self.tol_reached3d = 0.0;
        self.nbrestr = 0;
        self.sline.clear();
        self.sline_s1.clear();
        self.sline_s2.clear();

        let hs1 = self.hs1.as_ref().unwrap().clone();
        let hs2 = self.hs2.as_ref().unwrap().clone();
        let tol_arc = tol;
        let tol_tang = tol;
        let mut deflection = 0.1;
        if hs1.get_type()? == SurfaceType::BSplineSurface && hs2.get_type()? == SurfaceType::BSplineSurface {
            deflection /= 10.0;
        }

        let dom1 = TopolTool::new(&hs1)?;
        let dom2 = TopolTool::new(&hs2)?;

        let (vec_hs1, vec_hs2) = if self.same_hs {
            (vec![hs1.clone()], vec![hs2.clone()])
        } else {
            prepare_surfaces(&hs1, &dom1, &hs2, &dom2, tol)?
        };

        for a_hs1 in &vec_hs1 {
            for a_hs2 in &vec_hs2 {
                let mut a_dom1 = TopolTool::new(a_hs1)?;
                let mut a_dom2 = TopolTool::new(a_hs2)?;
                let same_sub = self.same_hs && vec_hs1.len() == 1 && vec_hs2.len() == 1;
                let uv_max_step = define_uv_max_step(a_hs1, &mut a_dom1, a_hs2, &mut a_dom2, same_sub)?;
                self.intersector.set_tolerances(tol_arc, tol_tang, uv_max_step, deflection);

                if same_sub {
                    self.intersector.perform_self(a_hs1, &mut a_dom1, tol_arc, tol_tang)?;
                } else if !use_start {
                    self.intersector.perform(a_hs1, &mut a_dom1, a_hs2, &mut a_dom2, tol_arc, tol_tang, true, false, true)?;
                } else {
                    let s1 = a_dom1.classify(&Pnt2d::new(u1, v1), tol, false);
                    let s2 = a_dom2.classify(&Pnt2d::new(u2, v2), tol, false);
                    if (s1 == State::In || s1 == State::On) && (s2 == State::In || s2 == State::On) {
                        self.intersector.perform_start(a_hs1, &mut a_dom1, a_hs2, &mut a_dom2, u1, v1, u2, v2, tol_arc, tol_tang)?;
                    }
                }

                if self.intersector.is_done() {
                    let nblin = self.intersector.nb_lines()?;
                    for i in 1..=nblin {
                        self.make_curve(i, a_hs1, a_hs2, &a_dom1, &a_dom2, tol, approx, approx_s1, approx_s2)?;
                    }
                }
            }
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.intersector.is_done()
    }
    pub fn tol_reached_2d(&self) -> f64 {
        self.tol_reached2d
    }
    pub fn tol_reached_3d(&self) -> f64 {
        self.tol_reached3d
    }
    pub fn nb_lines(&self) -> usize {
        self.sline.len().saturating_sub(self.nbrestr)
    }
    pub fn nb_boundaries(&self) -> Result<usize> {
        if !self.intersector.is_done() {
            return Err(Error::NotDone("GeomInt_IntSS::NbBoundaries"));
        }
        Ok(self.nbrestr)
    }
    pub fn nb_points(&self) -> Result<i32> {
        Ok(self.intersector.nb_pnts()?)
    }
    pub fn point(&self, index: i32) -> Result<Pnt> {
        Ok(*self.intersector.point(index)?.value())
    }
    pub fn pnt2d(&self, index: i32, on_first: bool) -> Result<Pnt2d> {
        let pt = self.intersector.point(index)?;
        let (u, v) = if on_first { pt.parameters_on_s1() } else { pt.parameters_on_s2() };
        Ok(Pnt2d::new(u, v))
    }
    pub fn line(&self, index: usize) -> Result<&HCurve> {
        if !self.intersector.is_done() {
            return Err(Error::NotDone("GeomInt_IntSS::Line"));
        }
        let idx = index + self.nbrestr;
        if idx == 0 || idx > self.sline.len() {
            return Err(Error::OutOfRange("GeomInt_IntSS::Line"));
        }
        Ok(&self.sline[idx - 1])
    }
    pub fn boundary(&self, index: usize) -> Result<&HCurve> {
        if !self.intersector.is_done() {
            return Err(Error::NotDone("GeomInt_IntSS::Boundary"));
        }
        if index == 0 || index > self.nbrestr {
            return Err(Error::OutOfRange("GeomInt_IntSS::Boundary"));
        }
        Ok(&self.sline[index - 1])
    }
    pub fn has_line_on_s1(&self, index: usize) -> Result<bool> {
        if !self.intersector.is_done() {
            return Err(Error::NotDone("GeomInt_IntSS::HasLineOnS1"));
        }
        if index == 0 || index > self.sline_s1.len() {
            return Err(Error::OutOfRange("GeomInt_IntSS::HasLineOnS1"));
        }
        Ok(self.sline_s1[index - 1].is_some())
    }
    pub fn has_line_on_s2(&self, index: usize) -> Result<bool> {
        if !self.intersector.is_done() {
            return Err(Error::NotDone("GeomInt_IntSS::HasLineOnS2"));
        }
        if index == 0 || index > self.sline_s2.len() {
            return Err(Error::OutOfRange("GeomInt_IntSS::HasLineOnS2"));
        }
        Ok(self.sline_s2[index - 1].is_some())
    }
    pub fn line_on_s1(&self, index: usize) -> Result<Option<&HCurve2d>> {
        if !self.intersector.is_done() {
            return Err(Error::NotDone("GeomInt_IntSS::LineOnS1"));
        }
        if index == 0 || index > self.sline_s1.len() {
            return Err(Error::OutOfRange("GeomInt_IntSS::LineOnS1"));
        }
        Ok(self.sline_s1[index - 1].as_ref())
    }
    pub fn line_on_s2(&self, index: usize) -> Result<Option<&HCurve2d>> {
        if !self.intersector.is_done() {
            return Err(Error::NotDone("GeomInt_IntSS::LineOnS2"));
        }
        if index == 0 || index > self.sline_s2.len() {
            return Err(Error::OutOfRange("GeomInt_IntSS::LineOnS2"));
        }
        Ok(self.sline_s2[index - 1].as_ref())
    }

    pub fn intersector(&self) -> &Intersection {
        &self.intersector
    }

    /// GeomInt_IntSS::MakeBSpline
    pub fn make_bspline(wl: &WLine, ideb: i32, ifin: i32) -> Result<HCurve> {
        let nbpnt = (ifin - ideb + 1) as usize;
        let mut poles = Vec::with_capacity(nbpnt);
        let mut knots = Vec::with_capacity(nbpnt);
        let mut mults = vec![1i32; nbpnt];
        for i in 0..nbpnt {
            poles.push(*wl.point(ideb + i as i32).value());
            knots.push(i as f64);
        }
        mults[0] = 2;
        mults[nbpnt - 1] = 2;
        let bs = BSplineCurve::new(poles, knots, mults, 1, false)?;
        Ok(Arc::new(Curve::BSpline(bs)))
    }

    /// GeomInt_IntSS::MakeBSpline2d
    pub fn make_bspline_2d(wl: &WLine, ideb: i32, ifin: i32, on_first: bool) -> Result<BSplineCurve2d> {
        let nbpnt = (ifin - ideb + 1) as usize;
        let mut poles = Vec::with_capacity(nbpnt);
        let mut knots = Vec::with_capacity(nbpnt);
        let mut mults = vec![1i32; nbpnt];
        for i in 0..nbpnt {
            let pt = wl.point(ideb + i as i32);
            let (u, v) = if on_first { pt.parameters_on_s1() } else { pt.parameters_on_s2() };
            poles.push(Pnt2d::new(u, v));
            knots.push(i as f64);
        }
        mults[0] = 2;
        mults[nbpnt - 1] = 2;
        Ok(BSplineCurve2d::new(poles, knots, mults, 1, false)?)
    }

    /// GeomInt_IntSS::BuildPCurves (bounded overload)
    #[allow(clippy::too_many_arguments)]
    pub fn build_pcurves_bounded(
        first: f64,
        last: f64,
        umin: f64,
        umax: f64,
        vmin: f64,
        vmax: f64,
        tol: &mut f64,
        surface: &HSurface,
        curve: &HCurve,
        curve2d: &mut Option<HCurve2d>,
    ) -> Result<()> {
        if curve2d.is_some() {
            return Ok(());
        }
        if (last - first) > 2.0e-9 {
            let (mut c2d_opt, new_tol) = geom_proj_lib::curve2d_bounded(curve, first, last, surface, umin, umax, vmin, vmax, *tol)?;
            *tol = new_tol;
            if c2d_opt.is_none() {
                *tol += precision::confusion();
                let (c2, nt) = geom_proj_lib::curve2d_range(curve, first, last, surface, *tol)?;
                *tol = nt;
                c2d_opt = c2;
            }
            if let Some(c2d) = c2d_opt {
                if let Curve2d::BSpline(bs) = c2d.as_ref() {
                    if (bs.first_parameter() - first > precision::p_confusion()) || (last - bs.last_parameter() > precision::p_confusion()) {
                        let mut knots = bs.knots().to_vec();
                        bsplclib::reparametrize(first, last, &mut knots);
                        let mut bs_new = bs.clone();
                        bs_new.set_knots(&knots)?;
                        *curve2d = Some(Arc::new(Curve2d::BSpline(bs_new)));
                    } else {
                        *curve2d = Some(c2d);
                    }
                } else {
                    *curve2d = Some(c2d);
                }
            }
        } else if (last - first) > epsilon(first.abs()) {
            let an_as = surf_from_hsurface(surface)?;
            let p3d1 = curve.value(first)?;
            let p3d2 = curve.value(last)?;
            let mut ext = ExtPS::empty(&an_as);
            ext.set_algo(ExtAlgo::Grad);
            ext.initialize(&an_as, umin, umax, vmin, vmax, precision::confusion(), precision::confusion())?;
            ext.perform(&p3d1)?;
            if let Some((u1, v1)) = parameters_of_nearest(&ext)? {
                let p2d1 = Pnt2d::new(u1, v1);
                ext.perform(&p3d2)?;
                if let Some((u2, v2)) = parameters_of_nearest(&ext)? {
                    let p2d2 = Pnt2d::new(u2, v2);
                    if p2d1.distance(&p2d2) > resolution() {
                        let bs = BSplineCurve2d::new(vec![p2d1, p2d2], vec![first, last], vec![2, 2], 1, false)?;
                        *curve2d = Some(Arc::new(Curve2d::BSpline(bs)));
                        let pmid = curve.value(0.5 * (first + last))?;
                        let pmid2d = Pnt2d::from_xy(p2d1.xy().added(p2d2.xy()).multiplied(0.5));
                        let pc = an_as.value(pmid2d.x(), pmid2d.y())?;
                        let dist = pmid.distance(&pc);
                        if dist > *tol {
                            *tol = dist;
                        }
                    }
                }
            }
        }
        if surface.is_u_periodic() {
            if let Some(c2d_arc) = curve2d.as_ref() {
                let tm = 0.5 * (first + last);
                let pm = c2d_arc.value(tm)?;
                let u0 = pm.x();
                let period = surface.u_period()?;
                let eps = precision::p_confusion();
                let (adj, _u0x, du) = adjust_periodic(u0, umin, umax, period, eps);
                if adj {
                    let mut c2 = (**c2d_arc).clone();
                    c2.translate(&Vec2d::new(du, 0.0))?;
                    *curve2d = Some(Arc::new(c2));
                }
            }
        }
        Ok(())
    }

    /// GeomInt_IntSS::BuildPCurves (surface-bounds overload)
    pub fn build_pcurves(first: f64, last: f64, tol: &mut f64, surface: &HSurface, curve: &HCurve, curve2d: &mut Option<HCurve2d>) -> Result<()> {
        if curve2d.is_some() {
            return Ok(());
        }
        let (umin, umax, vmin, vmax) = surface.bounds();
        Self::build_pcurves_bounded(first, last, umin, umax, vmin, vmax, tol, surface, curve, curve2d)
    }

    /// GeomInt_IntSS::TrimILineOnSurfBoundaries
    pub fn trim_iline_on_surf_boundaries(
        c2d1: Option<&HCurve2d>,
        c2d2: Option<&HCurve2d>,
        bound1: &BndBox2d,
        bound2: &BndBox2d,
        params: &mut Vec<f64>,
    ) -> Result<()> {
        let make_bounds = |b: &BndBox2d| -> Result<[Option<HCurve2d>; 4]> {
            let mut arr: [Option<HCurve2d>; 4] = [None, None, None, None];
            let Ok((uf, vf, ul, vl)) = b.get() else { return Ok(arr) };
            let dy = vl - vf;
            if dy.abs() > precision::REAL_SMALL {
                if !precision::is_infinite(uf) {
                    let l: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(uf, vf), Dir2d::new(0.0, 1.0)?)));
                    arr[0] = if !precision::is_infinite(dy) {
                        Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(l, 0.0, dy, true, true)?)))
                    } else {
                        Some(l)
                    };
                }
                if !precision::is_infinite(ul) {
                    let l: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(ul, vf), Dir2d::new(0.0, 1.0)?)));
                    arr[1] = if !precision::is_infinite(dy) {
                        Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(l, 0.0, dy, true, true)?)))
                    } else {
                        Some(l)
                    };
                }
            }
            let dx = ul - uf;
            if dx.abs() > precision::REAL_SMALL {
                if !precision::is_infinite(vf) {
                    let l: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(uf, vf), Dir2d::new(1.0, 0.0)?)));
                    arr[2] = if !precision::is_infinite(dx) {
                        Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(l, 0.0, dx, true, true)?)))
                    } else {
                        Some(l)
                    };
                }
                if !precision::is_infinite(vl) {
                    let l: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(uf, vl), Dir2d::new(1.0, 0.0)?)));
                    arr[3] = if !precision::is_infinite(dx) {
                        Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(l, 0.0, dx, true, true)?)))
                    } else {
                        Some(l)
                    };
                }
            }
            Ok(arr)
        };
        let b1 = make_bounds(bound1)?;
        let b2 = make_bounds(bound2)?;
        let int_tol = 10.0 * precision::confusion();
        intersect_curve_and_boundary(c2d1, &b1, int_tol, params)?;
        intersect_curve_and_boundary(c2d2, &b2, int_tol, params)?;
        params.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        Ok(())
    }

    /// GeomInt_IntSS::TreatRLine
    pub fn treat_rline(
        rl: &RLine,
        hs1: &Surface,
        hs2: &Surface,
    ) -> Result<RLineCurves> {
        let (gahs, ahc2d, tf, tl, mut c2d1, mut c2d2) = if rl.is_arc_on_s1() {
            let arc = rl.arc_on_s1().cloned().ok_or(Error::Construction("TreatRLine"))?;
            let (mut tf, mut tl) = rl.param_on_s1();
            let base = curve2d_adaptor_to_geom(&arc)?;
            tf = tf.max(base.first_parameter());
            tl = tl.min(base.last_parameter());
            let trimmed: HCurve2d = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(base, tf, tl, true, true)?));
            (hs1, arc, tf, tl, Some(trimmed), None)
        } else if rl.is_arc_on_s2() {
            let arc = rl.arc_on_s2().cloned().ok_or(Error::Construction("TreatRLine"))?;
            let (mut tf, mut tl) = rl.param_on_s2();
            let base = curve2d_adaptor_to_geom(&arc)?;
            tf = tf.max(base.first_parameter());
            tl = tl.min(base.last_parameter());
            let trimmed: HCurve2d = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(base, tf, tl, true, true)?));
            (hs2, arc, tf, tl, None, Some(trimmed))
        } else {
            return Ok((None, None, None, 0.0));
        };

        if is_degenerated(gahs, &ahc2d, tf, tl)? {
            return Ok((None, c2d1, c2d2, 0.0));
        }

        let max_deg = 8;
        let max_seg = 1000;
        let app = ApproxCurveOnSurface::new(
            (*ahc2d).clone(),
            gahs.clone(),
            tf,
            tl,
            precision::confusion(),
            Shape::C1,
            max_deg,
            max_seg,
            true,
            false,
        )?;
        if !app.has_result() {
            return Ok((None, c2d1, c2d2, 0.0));
        }
        let Some(c3d_bs) = app.curve3d() else {
            return Ok((None, c2d1, c2d2, 0.0));
        };
        let c3d: HCurve = Arc::new(Curve::BSpline(c3d_bs.clone()));
        let mut tol_reached = app.max_error_3d();
        let mut a_tol = precision::confusion();
        if rl.is_arc_on_s1() {
            let s = surface_to_hsurface(hs2)?;
            Self::build_pcurves(tf, tl, &mut a_tol, &s, &c3d, &mut c2d2)?;
        }
        if rl.is_arc_on_s2() {
            let s = surface_to_hsurface(hs1)?;
            Self::build_pcurves(tf, tl, &mut a_tol, &s, &c3d, &mut c2d1)?;
        }
        if a_tol > tol_reached {
            tol_reached = a_tol;
        }
        Ok((Some(c3d), c2d1, c2d2, tol_reached))
    }

    #[allow(clippy::too_many_arguments)]
    fn make_curve(
        &mut self,
        index: i32,
        hs1: &Surface,
        hs2: &Surface,
        dom1: &TopolTool<'_>,
        dom2: &TopolTool<'_>,
        tol: f64,
        approx: bool,
        approx_s1: bool,
        approx_s2: bool,
    ) -> Result<()> {
        let mut tolpc = tol;
        let my_approx = approx;
        let my_approx1 = approx_s1;
        let my_approx2 = approx_s2;
        let my_tol_approx = 1.0e-7;
        let s1 = surface_to_hsurface(hs1)?;
        let s2 = surface_to_hsurface(hs2)?;

        let l = self.intersector.line(index)?.clone();
        let typl = l.base().arc_type();

        self.lconstruct.perform(&l, dom1, dom2, hs1, hs2)?;
        if !self.lconstruct.is_done() || self.lconstruct.nb_parts()? == 0 {
            return Ok(());
        }

        match typl {
            IType::Lin | IType::Parabola | IType::Hyperbola => {
                let gl = l.as_gline().unwrap();
                let newc: HCurve = match typl {
                    IType::Lin => Arc::new(Curve::Line(GeomLine::from_lin(&gl.line()?))),
                    IType::Parabola => Arc::new(Curve::Parabola(Parabola::from_parab(&gl.parabola()?))),
                    IType::Hyperbola => Arc::new(Curve::Hyperbola(Hyperbola::from_hypr(&gl.hyperbola()?))),
                    _ => unreachable!(),
                };
                let nb_parts = self.lconstruct.nb_parts()?;
                for i in 1..=nb_parts {
                    let (fprm, lprm) = self.lconstruct.part(i)?;
                    if !precision::is_negative_infinite(fprm) && !precision::is_positive_infinite(lprm) {
                        let ct3d: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(newc.clone(), fprm, lprm, true, true)?));
                        self.sline.push(ct3d);
                        if my_approx1 {
                            let mut c2d = None;
                            Self::build_pcurves(fprm, lprm, &mut tolpc, &s1, &newc, &mut c2d)?;
                            if tolpc > self.tol_reached2d || self.tol_reached2d == 0.0 {
                                self.tol_reached2d = tolpc;
                            }
                            let t = match c2d {
                                Some(c) => Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c, fprm, lprm, true, true)?))),
                                None => None,
                            };
                            self.sline_s1.push(t);
                        } else {
                            self.sline_s1.push(None);
                        }
                        if my_approx2 {
                            let mut c2d = None;
                            Self::build_pcurves(fprm, lprm, &mut tolpc, &s2, &newc, &mut c2d)?;
                            if tolpc > self.tol_reached2d || self.tol_reached2d == 0.0 {
                                self.tol_reached2d = tolpc;
                            }
                            let t = match c2d {
                                Some(c) => Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c, fprm, lprm, true, true)?))),
                                None => None,
                            };
                            self.sline_s2.push(t);
                        } else {
                            self.sline_s2.push(None);
                        }
                    } else {
                        let ts1 = hs1.get_type()?;
                        let ts2 = hs2.get_type()?;
                        let is_sw = |t: SurfaceType| matches!(t, SurfaceType::SurfaceOfExtrusion | SurfaceType::OffsetSurface | SurfaceType::SurfaceOfRevolution);
                        if is_sw(ts1) || is_sw(ts2) {
                            self.sline.push(newc.clone());
                            self.sline_s1.push(None);
                            self.sline_s2.push(None);
                            continue;
                        }
                        let b_fnit = precision::is_negative_infinite(fprm);
                        let b_lpit = precision::is_positive_infinite(lprm);
                        let dt = 100.0;
                        let test_prm = if b_fnit && !b_lpit {
                            lprm - dt
                        } else if !b_fnit && b_lpit {
                            fprm + dt
                        } else {
                            0.0
                        };
                        let ptref = newc.value(test_prm)?;
                        let tol_x = precision::confusion();
                        let (u1, v1, u2, v2) = parameters_two(hs1, hs2, &ptref)?;
                        let ok = dom1.classify(&Pnt2d::new(u1, v1), tol_x, false) != State::Out
                            && dom2.classify(&Pnt2d::new(u2, v2), tol_x, false) != State::Out;
                        if ok {
                            self.sline.push(newc.clone());
                            self.sline_s1.push(None);
                            self.sline_s2.push(None);
                        }
                    }
                }
            }
            IType::Circle | IType::Ellipse => {
                let gl = l.as_gline().unwrap();
                let newc: HCurve = if typl == IType::Circle {
                    Arc::new(Curve::Circle(Circle::from_circ(&gl.circle()?)))
                } else {
                    Arc::new(Curve::Ellipse(Ellipse::from_elips(&gl.ellipse()?)))
                };
                let real_eps = f64::EPSILON;
                let period = PI + PI;
                let nb_parts = self.lconstruct.nb_parts()?;
                for i in 1..=nb_parts {
                    let (mut fprm, mut lprm) = self.lconstruct.part(i)?;
                    if fprm.abs() > real_eps || (lprm - period).abs() > real_eps {
                        let tc3d = TrimmedCurve::new(newc.clone(), fprm, lprm, true, true)?;
                        fprm = tc3d.first_parameter();
                        lprm = tc3d.last_parameter();
                        self.sline.push(Arc::new(Curve::Trimmed(tc3d)));
                        self.push_pcurves(fprm, lprm, &mut tolpc, &s1, &s2, &newc, my_approx1, my_approx2)?;
                    } else {
                        if nb_parts == 1 && fprm.abs() < real_eps && (lprm - 2.0 * PI).abs() < real_eps {
                            let tc3d = TrimmedCurve::new(newc.clone(), fprm, lprm, true, true)?;
                            fprm = tc3d.first_parameter();
                            lprm = tc3d.last_parameter();
                            self.sline.push(Arc::new(Curve::Trimmed(tc3d)));
                            self.push_pcurves(fprm, lprm, &mut tolpc, &s1, &s2, &newc, my_approx1, my_approx2)?;
                            break;
                        }
                        let step = 2.0 * PI / 17.0;
                        for j in 0..=17 {
                            let ptref = newc.value(j as f64 * step)?;
                            let tol_x = precision::confusion();
                            let (u1, v1, u2, v2) = parameters_two(hs1, hs2, &ptref)?;
                            let ok = dom1.classify(&Pnt2d::new(u1, v1), tol_x, false) != State::Out
                                && dom2.classify(&Pnt2d::new(u2, v2), tol_x, false) != State::Out;
                            if ok {
                                self.sline.push(newc.clone());
                                self.push_pcurves(fprm, lprm, &mut tolpc, &s1, &s2, &newc, my_approx1, my_approx2)?;
                                break;
                            }
                        }
                    }
                }
            }
            IType::Analytic => {}
            IType::Walking => {
                let wl_orig = l.as_wline().unwrap();
                if !my_approx {
                    let nb_parts = self.lconstruct.nb_parts()?;
                    for i in 1..=nb_parts {
                        let (fprm, lprm) = self.lconstruct.part(i)?;
                        let (ifprm, ilprm) = (fprm as i32, lprm as i32);
                        let h1 = if my_approx1 {
                            Some(Arc::new(Curve2d::BSpline(Self::make_bspline_2d(wl_orig, ifprm, ilprm, true)?)))
                        } else {
                            None
                        };
                        let h2 = if my_approx2 {
                            Some(Arc::new(Curve2d::BSpline(Self::make_bspline_2d(wl_orig, ifprm, ilprm, false)?)))
                        } else {
                            None
                        };
                        let bsp = Self::make_bspline(wl_orig, ifprm, ilprm)?;
                        self.sline.push(bsp);
                        self.sline_s1.push(h1);
                        self.sline_s2.push(h2);
                    }
                } else {
                    let tol2d = my_tol_approx;
                    let tol_ss = 2.0e-7;
                    let mut app3d = WLApprox::new();
                    app3d.set_parameters(my_tol_approx, tol2d, 4, 8, 0, 30, !self.same_hs, ParametrizationType::ChordLength);
                    let (is_decomp, seq_of_l) = line_tool::decomposition_of_wline(wl_orig, hs1, hs2, tol_ss, &self.lconstruct)?;
                    let nb_parts = self.lconstruct.nb_parts()?;
                    let nbiter = if is_decomp { seq_of_l.len() } else { nb_parts };
                    let typs1 = hs1.get_type()?;
                    let typs2 = hs2.get_type()?;

                    for i in 1..=nbiter {
                        let (wl, ifprm, ilprm) = if is_decomp {
                            let w = &seq_of_l[i - 1];
                            (w, 1, w.nb_pnts())
                        } else {
                            let (f, l) = self.lconstruct.part(i)?;
                            (wl_orig, f as i32, l as i32)
                        };
                        let (mut an_approx, mut an_approx1, mut an_approx2) = (my_approx, my_approx1, my_approx2);
                        if typs1 == SurfaceType::Plane {
                            an_approx = false;
                            an_approx1 = true;
                        } else if typs2 == SurfaceType::Plane {
                            an_approx = false;
                            an_approx2 = true;
                        }
                        let par_type = define_par_type(wl, ifprm, ilprm, an_approx, an_approx1, an_approx2);
                        app3d.set_parameters(my_tol_approx, tol2d, 4, 8, 0, 30, !self.same_hs, par_type);

                        if typs1 == SurfaceType::Plane {
                            app3d.perform(hs1, hs2, wl, false, true, my_approx2, ifprm, ilprm)?;
                        } else if typs2 == SurfaceType::Plane {
                            app3d.perform(hs1, hs2, wl, false, my_approx1, true, ifprm, ilprm)?;
                        } else {
                            if !self.same_hs {
                                let is_ff = |t: SurfaceType| matches!(t, SurfaceType::BezierSurface | SurfaceType::BSplineSurface);
                                if is_ff(typs1) && is_ff(typs2) {
                                    app3d.set_parameters(my_tol_approx, tol2d, 4, 8, 0, 30, true, par_type);
                                }
                            }
                            app3d.perform(hs1, hs2, wl, true, my_approx1, my_approx2, ifprm, ilprm)?;
                        }

                        if !app3d.is_done() {
                            let bsp = Self::make_bspline(wl, ifprm, ilprm)?;
                            let h1 = if my_approx1 {
                                Some(Arc::new(Curve2d::BSpline(Self::make_bspline_2d(wl, ifprm, ilprm, true)?)))
                            } else {
                                None
                            };
                            let h2 = if my_approx2 {
                                Some(Arc::new(Curve2d::BSpline(Self::make_bspline_2d(wl, ifprm, ilprm, false)?)))
                            } else {
                                None
                            };
                            self.sline.push(bsp);
                            self.sline_s1.push(h1);
                            self.sline_s2.push(h2);
                        } else {
                            if (my_approx1 || my_approx2 || typs1 == SurfaceType::Plane || typs2 == SurfaceType::Plane)
                                && (app3d.tol_reached2d() > self.tol_reached2d || self.tol_reached2d == 0.0)
                            {
                                self.tol_reached2d = app3d.tol_reached2d();
                            }
                            if typs1 == SurfaceType::Plane || typs2 == SurfaceType::Plane {
                                self.tol_reached3d = self.tol_reached2d;
                            } else if app3d.tol_reached3d() > self.tol_reached3d || self.tol_reached3d == 0.0 {
                                self.tol_reached3d = app3d.tol_reached3d();
                            }

                            let nb_mc = app3d.nb_multi_curves();
                            for j in 1..=nb_mc {
                                let mbspc = app3d.value(j);
                                let knots = mbspc.knots().to_vec();
                                let mults = mbspc.multiplicities().to_vec();
                                let deg = mbspc.degree();
                                if typs1 == SurfaceType::Plane {
                                    let tpoles2d = make_2d_poles(mbspc, 1);
                                    let pln = hs1.plane()?;
                                    let tpoles: Vec<Pnt> = tpoles2d.iter().map(|p| elslib::plane_value(p.x(), p.y(), pln.position())).collect();
                                    let mut bs = BSplineCurve::new(tpoles, knots.clone(), mults.clone(), deg, false)?;
                                    check_and_fix_tangent_3d(&mut bs, self.tol_check, self.tol_ang_check, true, true);
                                    self.sline.push(Arc::new(Curve::BSpline(bs)));
                                    if my_approx1 {
                                        let mut bs1 = BSplineCurve2d::new(tpoles2d, knots.clone(), mults.clone(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs1, self.tol_check, self.tol_ang_check, true, true);
                                        let mut c1 = Curve2d::BSpline(bs1);
                                        adjust_u_periodic(&s1, &mut c1)?;
                                        self.sline_s1.push(Some(Arc::new(c1)));
                                    } else {
                                        self.sline_s1.push(None);
                                    }
                                    if my_approx2 {
                                        let tpoles2d2 = make_2d_poles(mbspc, 2);
                                        let mut bs2 = BSplineCurve2d::new(tpoles2d2, knots.clone(), mults.clone(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs2, self.tol_check, self.tol_ang_check, true, true);
                                        let mut c2 = Curve2d::BSpline(bs2);
                                        adjust_u_periodic(&s2, &mut c2)?;
                                        self.sline_s2.push(Some(Arc::new(c2)));
                                    } else {
                                        self.sline_s2.push(None);
                                    }
                                } else if typs2 == SurfaceType::Plane {
                                    let idx = if my_approx1 { 2 } else { 1 };
                                    let tpoles2d = make_2d_poles(mbspc, idx);
                                    let pln = hs2.plane()?;
                                    let tpoles: Vec<Pnt> = tpoles2d.iter().map(|p| elslib::plane_value(p.x(), p.y(), pln.position())).collect();
                                    let mut bs = BSplineCurve::new(tpoles, knots.clone(), mults.clone(), deg, false)?;
                                    check_and_fix_tangent_3d(&mut bs, self.tol_check, self.tol_ang_check, true, true);
                                    self.sline.push(Arc::new(Curve::BSpline(bs)));
                                    if my_approx2 {
                                        let mut bs1 = BSplineCurve2d::new(tpoles2d, knots.clone(), mults.clone(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs1, self.tol_check, self.tol_ang_check, true, true);
                                        let mut c1 = Curve2d::BSpline(bs1);
                                        adjust_u_periodic(&s2, &mut c1)?;
                                        self.sline_s2.push(Some(Arc::new(c1)));
                                    } else {
                                        self.sline_s2.push(None);
                                    }
                                    if my_approx1 {
                                        let tpoles2d2 = make_2d_poles(mbspc, 1);
                                        let mut bs2 = BSplineCurve2d::new(tpoles2d2, knots.clone(), mults.clone(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs2, self.tol_check, self.tol_ang_check, true, true);
                                        let mut c2 = Curve2d::BSpline(bs2);
                                        adjust_u_periodic(&s1, &mut c2)?;
                                        self.sline_s1.push(Some(Arc::new(c2)));
                                    } else {
                                        self.sline_s1.push(None);
                                    }
                                } else {
                                    let nbpoles = mbspc.nb_poles();
                                    let tpoles = make_3d_poles(mbspc, 1);
                                    let mut bs = BSplineCurve::new(tpoles, knots.clone(), mults.clone(), deg, false)?;
                                    check_and_fix_tangent_3d(&mut bs, self.tol_check, self.tol_ang_check, true, true);
                                    let sp = bs.start_point();
                                    let ep = bs.end_point();
                                    let dist = sp.xyz().square_modulus().max(ep.xyz().square_modulus());
                                    let eps = epsilon(dist);
                                    if sp.square_distance(&ep) < 2.0 * eps {
                                        if deg == 1 && nbpoles == 2 {
                                            continue;
                                        }
                                        if !bs.is_closed() && !bs.is_periodic() {
                                            let np = bs.nb_poles();
                                            let p1 = bs.pole(1)?;
                                            let pn = bs.pole(np)?;
                                            let pm = Pnt::from_xyz(p1.xyz().added(pn.xyz()).divided(2.0));
                                            bs.set_pole(1, pm)?;
                                            bs.set_pole(np, pm)?;
                                        }
                                    }
                                    self.sline.push(Arc::new(Curve::BSpline(bs)));
                                    if my_approx1 {
                                        let tpoles2d = make_2d_poles(mbspc, 2);
                                        let mut bs1 = BSplineCurve2d::new(tpoles2d, knots.clone(), mults.clone(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs1, self.tol_check, self.tol_ang_check, true, true);
                                        let mut c1 = Curve2d::BSpline(bs1);
                                        adjust_u_periodic(&s1, &mut c1)?;
                                        self.sline_s1.push(Some(Arc::new(c1)));
                                    } else {
                                        self.sline_s1.push(None);
                                    }
                                    if my_approx2 {
                                        let idx = if my_approx1 { 3 } else { 2 };
                                        let tpoles2d = make_2d_poles(mbspc, idx);
                                        let mut bs2 = BSplineCurve2d::new(tpoles2d, knots.clone(), mults.clone(), deg, false)?;
                                        check_and_fix_tangent_2d(&mut bs2, self.tol_check, self.tol_ang_check, true, true);
                                        let mut c2 = Curve2d::BSpline(bs2);
                                        adjust_u_periodic(&s2, &mut c2)?;
                                        self.sline_s2.push(Some(Arc::new(c2)));
                                    } else {
                                        self.sline_s2.push(None);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            IType::Restriction => {
                let rl = l.as_rline().unwrap();
                let (c3d_opt, c2d1, c2d2, _tol_r) = Self::treat_rline(rl, hs1, hs2)?;
                let Some(c3d) = c3d_opt else {
                    return Ok(());
                };
                let mut box1 = BndBox2d::default();
                let mut box2 = BndBox2d::default();
                box1.update_point(hs1.first_u_parameter(), hs1.first_v_parameter());
                box1.update_point(hs1.last_u_parameter(), hs1.last_v_parameter());
                box2.update_point(hs2.first_u_parameter(), hs2.first_v_parameter());
                box2.update_point(hs2.last_u_parameter(), hs2.last_v_parameter());

                let mut params = vec![c3d.first_parameter(), c3d.last_parameter()];
                Self::trim_iline_on_surf_boundaries(c2d1.as_ref(), c2d2.as_ref(), &box1, &box2, &mut params)?;

                for idx in 0..params.len().saturating_sub(1) {
                    let pf = params[idx];
                    let pl = params[idx + 1];
                    if (pl - pf) <= precision::p_confusion() {
                        continue;
                    }
                    let par = 0.5 * (pf + pl);
                    let mut out_c2d1 = None;
                    let mut out_c2d2 = None;
                    if let Some(c1) = &c2d1 {
                        let pt = c1.value(par)?;
                        if box1.is_out_pnt(&pt) {
                            continue;
                        }
                        if my_approx1 {
                            out_c2d1 = Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c1.clone(), pf, pl, true, true)?)));
                        }
                    }
                    if let Some(c2) = &c2d2 {
                        let pt = c2.value(par)?;
                        if box2.is_out_pnt(&pt) {
                            continue;
                        }
                        if my_approx2 {
                            out_c2d2 = Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::new(c2.clone(), pf, pl, true, true)?)));
                        }
                    }
                    let out_c3d: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(c3d.clone(), pf, pl, true, true)?));
                    self.sline.push(out_c3d);
                    self.sline_s1.push(out_c2d1);
                    self.sline_s2.push(out_c2d2);
                }
            }
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn push_pcurves(
        &mut self,
        fprm: f64,
        lprm: f64,
        tolpc: &mut f64,
        s1: &HSurface,
        s2: &HSurface,
        newc: &HCurve,
        my_approx1: bool,
        my_approx2: bool,
    ) -> Result<()> {
        if my_approx1 {
            let mut c2d = None;
            Self::build_pcurves(fprm, lprm, tolpc, s1, newc, &mut c2d)?;
            if *tolpc > self.tol_reached2d || self.tol_reached2d == 0.0 {
                self.tol_reached2d = *tolpc;
            }
            self.sline_s1.push(c2d);
        } else {
            self.sline_s1.push(None);
        }
        if my_approx2 {
            let mut c2d = None;
            Self::build_pcurves(fprm, lprm, tolpc, s2, newc, &mut c2d)?;
            if *tolpc > self.tol_reached2d || self.tol_reached2d == 0.0 {
                self.tol_reached2d = *tolpc;
            }
            self.sline_s2.push(c2d);
        } else {
            self.sline_s2.push(None);
        }
        Ok(())
    }
}
