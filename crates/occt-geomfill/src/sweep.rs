//! Port of OCCT 8.0.2 `GeomFill_SweepFunction` and `GeomFill_Sweep`.

use occt_approx2::geomlib::tools::fuse_intervals;
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, Line2d, TrimmedCurve2d};
use occt_geom::{
    BSplineSurface, ConicalSurface, Curve, CylindricalSurface, GeomAdaptorCurve,
    GeomCurve, GeomSurface, HCurve, Line, Plane, RectangularTrimmedSurface, Shape,
    SphericalSurface, Surface, SurfaceOfLinearExtrusion, SurfaceOfRevolution, ToroidalSurface,
};
use occt_gp::elslib::parameters_sphere;
use occt_gp::precision::{infinite, p_confusion};
use occt_gp::{Ax1, Ax2, Ax2d, Ax3, Dir, Dir2d, GTrsf, Mat, Pnt, Pnt2d, Sphere, Trsf, Vec2d, Vec3};
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use crate::location::LocationLaw;
use crate::section::SectionLaw;
use crate::sweep_approx::{ApproxSweepFunction, SweepApproximation};
use crate::{Error, Result};

/// Port of `GeomFill_ApproxStyle`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum ApproxStyle {
    Section,
    Location,
}

/// Port of `GeomFill_SweepFunction`.
pub struct SweepFunction<'a> {
    my_sec: &'a mut dyn SectionLaw,
    my_loc: &'a mut dyn LocationLaw,
    my_f: f64,
    my_f_on_s: f64,
    my_ratio: f64,
}

impl<'a> SweepFunction<'a> {
    pub fn new(
        section: &'a mut dyn SectionLaw,
        location: &'a mut dyn LocationLaw,
        first_parameter: f64,
        first_parameter_on_s: f64,
        ratio_parameter_on_s: f64,
    ) -> Self {
        Self {
            my_sec: section,
            my_loc: location,
            my_f: first_parameter,
            my_f_on_s: first_parameter_on_s,
            my_ratio: ratio_parameter_on_s,
        }
    }
}

impl ApproxSweepFunction for SweepFunction<'_> {
    fn d0(
        &mut self,
        param: f64,
        _first: f64,
        _last: f64,
        poles: &mut [Pnt],
        poles2d: &mut [Pnt2d],
        weights: &mut [f64],
    ) -> Result<bool> {
        let t = self.my_f_on_s + (param - self.my_f) * self.my_ratio;
        let Some((m, v)) = self.my_loc.d0_2d(param, poles2d)? else {
            return Ok(false);
        };
        if !self.my_sec.d0(t, poles, weights)? {
            return Ok(false);
        }
        for p in poles.iter_mut() {
            let mut aux = p.xyz();
            aux.multiply_mat(&m);
            aux += v.xyz();
            *p = Pnt::from_xyz(aux);
        }
        Ok(true)
    }

    fn d1(
        &mut self,
        param: f64,
        _first: f64,
        _last: f64,
        poles: &mut [Pnt],
        dpoles: &mut [Vec3],
        poles2d: &mut [Pnt2d],
        dpoles2d: &mut [Vec2d],
        weights: &mut [f64],
        dweights: &mut [f64],
    ) -> Result<bool> {
        let t = self.my_f_on_s + (param - self.my_f) * self.my_ratio;
        let Some((m, v, dm, dv)) = self.my_loc.d1(param, poles2d, dpoles2d)? else {
            return Ok(false);
        };
        if !self.my_sec.d1(t, poles, dpoles, weights, dweights)? {
            return Ok(false);
        }
        for ii in 0..poles.len() {
            let mut p_prim = dpoles[ii].xyz();
            let mut p = poles[ii].xyz();
            p_prim.multiply(self.my_ratio);
            dweights[ii] *= self.my_ratio;
            p_prim.multiply_mat(&m);
            p_prim += p.multiplied_mat(&dm);
            p_prim += dv.xyz();
            dpoles[ii] = Vec3::from_xyz(p_prim);

            p.multiply_mat(&m);
            p += v.xyz();
            poles[ii] = Pnt::from_xyz(p);
        }
        Ok(true)
    }

    fn d2(
        &mut self,
        param: f64,
        _first: f64,
        _last: f64,
        poles: &mut [Pnt],
        dpoles: &mut [Vec3],
        d2poles: &mut [Vec3],
        poles2d: &mut [Pnt2d],
        dpoles2d: &mut [Vec2d],
        d2poles2d: &mut [Vec2d],
        weights: &mut [f64],
        dweights: &mut [f64],
        d2weights: &mut [f64],
    ) -> Result<bool> {
        let t = self.my_f_on_s + (param - self.my_f) * self.my_ratio;
        let sq = self.my_ratio * self.my_ratio;
        let Some((m, v, dm, dv, d2m, d2v)) = self.my_loc.d2(param, poles2d, dpoles2d, d2poles2d)? else {
            return Ok(false);
        };
        if !self.my_sec.d2(t, poles, dpoles, d2poles, weights, dweights, d2weights)? {
            return Ok(false);
        }
        for ii in 0..poles.len() {
            let mut p_secn = d2poles[ii].xyz();
            let mut p_prim = dpoles[ii].xyz();
            p_prim.multiply(self.my_ratio);
            dweights[ii] *= self.my_ratio;
            p_secn.multiply(sq);
            d2weights[ii] *= sq;
            let mut p = poles[ii].xyz();

            p_secn.multiply_mat(&m);
            p_secn += p_prim.multiplied_mat(&dm).multiplied(2.0);
            p_secn += p.multiplied_mat(&d2m);
            p_secn += d2v.xyz();
            d2poles[ii] = Vec3::from_xyz(p_secn);

            p_prim.multiply_mat(&m);
            p_prim += p.multiplied_mat(&dm);
            p_prim += dv.xyz();
            dpoles[ii] = Vec3::from_xyz(p_prim);

            p.multiply_mat(&m);
            p += v.xyz();
            poles[ii] = Pnt::from_xyz(p);
        }
        Ok(true)
    }

    fn nb_2d_curves(&self) -> i32 {
        self.my_loc.nb_2d_curves()
    }

    fn section_shape(&self) -> (usize, usize, i32) {
        self.my_sec.section_shape()
    }

    fn knots(&self, tknots: &mut [f64]) {
        self.my_sec.knots(tknots);
    }

    fn mults(&self, tmults: &mut [i32]) {
        self.my_sec.mults(tmults);
    }

    fn is_rational(&self) -> bool {
        self.my_sec.is_rational()
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let nb_sec = self.my_sec.nb_intervals(s)?;
        let nb_loc = self.my_loc.nb_intervals(s)?;
        if nb_sec == 1 {
            return Ok(nb_loc);
        }
        if nb_loc == 1 {
            return Ok(nb_sec);
        }
        let mut int_s = vec![0.0; (nb_sec + 1) as usize];
        self.my_sec.intervals(&mut int_s, s)?;
        for t in &mut int_s {
            *t = (*t - self.my_f_on_s) / self.my_ratio + self.my_f;
        }
        let mut int_l = vec![0.0; (nb_loc + 1) as usize];
        self.my_loc.intervals(&mut int_l, s)?;
        let inter = fuse_intervals(&int_s, &int_l, p_confusion() * 0.99, false);
        Ok(inter.len() as i32 - 1)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        let nb_sec = self.my_sec.nb_intervals(s)?;
        let nb_loc = self.my_loc.nb_intervals(s)?;
        if nb_sec == 1 {
            self.my_loc.intervals(t, s)?;
            return Ok(());
        }
        if nb_loc == 1 {
            self.my_sec.intervals(t, s)?;
            for v in &mut t[..(nb_sec + 1) as usize] {
                *v = (*v - self.my_f_on_s) / self.my_ratio + self.my_f;
            }
            return Ok(());
        }
        let mut int_s = vec![0.0; (nb_sec + 1) as usize];
        self.my_sec.intervals(&mut int_s, s)?;
        for v in &mut int_s {
            *v = (*v - self.my_f_on_s) / self.my_ratio + self.my_f;
        }
        let mut int_l = vec![0.0; (nb_loc + 1) as usize];
        self.my_loc.intervals(&mut int_l, s)?;
        let inter = fuse_intervals(&int_s, &int_l, p_confusion() * 0.99, false);
        t[..inter.len()].copy_from_slice(&inter);
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        self.my_loc.set_interval(first, last)?;
        // Faithful OCCT quirk (GeomFill_SweepFunction.cxx:308-309): uses my_f instead of my_f_on_s.
        let uf = self.my_f + (first - self.my_f) * self.my_ratio;
        let ul = self.my_f + (last - self.my_f) * self.my_ratio;
        self.my_sec.set_interval(uf, ul)
    }

    fn get_tolerance(&self, bound_tol: f64, surf_tol: f64, angle_tol: f64, tol3d: &mut [f64]) {
        self.my_sec.get_tolerance(bound_tol, surf_tol, angle_tol, tol3d);
    }

    fn resolution(&self, index: i32, tol: f64) -> Result<(f64, f64)> {
        self.my_loc.resolution(index, tol)
    }

    fn set_tolerance(&mut self, tol3d: f64, tol2d: f64) {
        self.my_sec.set_tolerance(tol3d, tol2d);
        self.my_loc.set_tolerance(tol3d, tol2d);
    }

    fn barycentre_of_surf(&mut self) -> Result<Pnt> {
        let bary = self.my_sec.barycentre_of_surf()?;
        let (am, translate) = self.my_loc.get_average_law()?;
        let mut c = bary.xyz();
        c.multiply_mat(&am);
        c += translate.xyz();
        Ok(Pnt::from_xyz(c))
    }

    fn maximal_section(&self) -> Result<f64> {
        Ok(self.my_sec.maximal_section()? * self.my_loc.get_maximal_norm())
    }

    fn get_minimal_weight(&self, weights: &mut [f64]) -> Result<()> {
        self.my_sec.get_minimal_weight(weights)
    }
}

fn mat_vec_to_trsf(m: &Mat, v: &Vec3) -> Option<Trsf> {
    let mut tf = GTrsf::new();
    tf.set_vectorial_part(m);
    tf.set_translation_part(&v.xyz());
    let mut t2 = Trsf::new();
    let ok = t2.set_values(
        tf.value(1, 1).ok()?,
        tf.value(1, 2).ok()?,
        tf.value(1, 3).ok()?,
        tf.value(1, 4).ok()?,
        tf.value(2, 1).ok()?,
        tf.value(2, 2).ok()?,
        tf.value(2, 3).ok()?,
        tf.value(2, 4).ok()?,
        tf.value(3, 1).ok()?,
        tf.value(3, 2).ok()?,
        tf.value(3, 3).ok()?,
        tf.value(3, 4).ok()?,
    );
    if ok.is_ok() {
        Some(t2)
    } else {
        None
    }
}

fn is_sweep_parallel_spine(
    loc: &mut dyn LocationLaw,
    sec: &dyn SectionLaw,
    tol: f64,
) -> Result<bool> {
    let (a_first, a_last) = loc.get_domain();
    let Some((m1, v_begin)) = loc.d0(a_first)? else {
        return Ok(false);
    };
    let Some(tf_begin) = mat_vec_to_trsf(&m1, &v_begin) else {
        return Ok(false);
    };
    let Some((m2, v_end)) = loc.d0(a_last)? else {
        return Ok(false);
    };
    let Some(tf_end) = mat_vec_to_trsf(&m2, &v_end) else {
        return Ok(false);
    };
    let Some(a_surf) = sec.bspline_surface() else {
        return Ok(false);
    };
    let (_, _, _, vmax) = a_surf.bounds();
    let first_sec = sec.constant_section()?;
    let hc_first: HCurve = Arc::new(first_sec);
    let ac_first = GeomAdaptorCurve::new(&hc_first)?;
    let u_first = ac_first.first_parameter();
    let mut l = ac_first.line()?;
    l.transform(&tf_begin);

    let last_sec = a_surf.v_iso(vmax)?;
    let a_first_param = last_sec.first_parameter();
    let mut p_last = last_sec.d0(a_first_param)?;
    p_last.transform(&tf_end);

    let p_first = occt_gp::elclib::value_lin(u_first, &l);
    let a_vec_sec = Vec3::from_points(&p_first, &p_last);
    let a_vec_spine = v_end.subtracted(&v_begin);
    Ok(a_vec_sec.is_parallel(&a_vec_spine, tol)?)
}

/// Port of `GeomFill_Sweep`.
pub struct Sweep<'a> {
    first: f64,
    last: f64,
    s_first: f64,
    s_last: f64,
    tol3d: f64,
    bound_tol: f64,
    tol2d: f64,
    tol_angular: f64,
    s_error: f64,
    my_loc: &'a mut dyn LocationLaw,
    my_surface: Option<Surface>,
    my_curve2d: Vec<Curve2d>,
    c_error: Vec<(f64, f64)>,
    done: bool,
    my_exch_uv: bool,
    is_u_reversed: bool,
    is_v_reversed: bool,
    my_kpart: bool,
    my_force_approx_c1: bool,
}

impl<'a> Sweep<'a> {
    pub fn new(location: &'a mut dyn LocationLaw, with_kpart: bool) -> Self {
        let (first, last) = location.get_domain();
        Self {
            first,
            last,
            s_first: 30.081996,
            s_last: 30.081996,
            tol3d: 1.0e-4,
            bound_tol: 1.0e-4,
            tol2d: 1.0e-5,
            tol_angular: 1.0e-2,
            s_error: infinite(),
            my_loc: location,
            my_surface: None,
            my_curve2d: Vec::new(),
            c_error: Vec::new(),
            done: false,
            my_exch_uv: false,
            is_u_reversed: false,
            is_v_reversed: false,
            my_kpart: with_kpart,
            my_force_approx_c1: false,
        }
    }

    pub fn set_domain(
        &mut self,
        loc_first: f64,
        loc_last: f64,
        section_first: f64,
        section_last: f64,
    ) {
        self.first = loc_first;
        self.last = loc_last;
        self.s_first = section_first;
        self.s_last = section_last;
    }

    pub fn set_tolerance(
        &mut self,
        tolerance3d: f64,
        bound_tolerance: f64,
        tolerance2d: f64,
        tolerance_angular: f64,
    ) {
        self.tol3d = tolerance3d;
        self.bound_tol = bound_tolerance;
        self.tol2d = tolerance2d;
        self.tol_angular = tolerance_angular;
    }

    pub fn set_force_approx_c1(&mut self, force: bool) {
        self.my_force_approx_c1 = force;
    }

    pub fn build(
        &mut self,
        section: &mut dyn SectionLaw,
        methode: ApproxStyle,
        continuity: Shape,
        degmax: i32,
        segmax: i32,
    ) -> Result<()> {
        self.done = false;
        self.my_exch_uv = false;
        self.is_u_reversed = false;
        self.is_v_reversed = false;
        self.my_surface = None;
        self.my_curve2d.clear();
        self.c_error.clear();

        if self.s_first == self.s_last && self.s_last == 30.081996 {
            let (sf, sl) = section.get_domain();
            self.s_first = sf;
            self.s_last = sl;
        }

        let mut is_kpart = false;
        if self.my_kpart {
            is_kpart = self.build_kpart(section)?;
        }
        if !is_kpart {
            self.my_exch_uv = false;
            self.is_u_reversed = false;
            self.is_v_reversed = false;
        }
        let _ = methode;
        if is_kpart {
            self.done = self.my_loc.nb_2d_curves() == 0;
        } else {
            self.done = self.build_all(section, continuity, degmax, segmax)?;
        }
        Ok(())
    }

    fn build_all(
        &mut self,
        section: &mut dyn SectionLaw,
        continuity: Shape,
        degmax: i32,
        segmax: i32,
    ) -> Result<bool> {
        let ratio = (self.s_last - self.s_first) / (self.last - self.first);
        let nb_trace = self.my_loc.trace_number();
        let has_first = self.my_loc.has_first_restriction();
        let has_last = self.my_loc.has_last_restriction();
        let u_periodic = section.is_u_periodic();

        let mut func = SweepFunction::new(section, self.my_loc, self.first, self.s_first, ratio);
        let mut approx = SweepApproximation::new(&mut func);
        approx.perform(
            self.first,
            self.last,
            self.tol3d,
            self.bound_tol,
            self.tol2d,
            self.tol_angular,
            continuity,
            degmax,
            segmax,
        )?;
        if !approx.is_done() {
            return Ok(false);
        }

        let nb_v = approx.nb_v_poles();
        let uknots = approx.u_knots();
        let vknots = approx.v_knots();
        let umults = approx.u_mults();
        let vmults = approx.v_mults();
        let bs = BSplineSurface::new_rational(
            approx.surf_poles(),
            approx.surf_weights(),
            nb_v,
            uknots,
            vknots,
            umults,
            vmults,
            approx.u_degree(),
            approx.v_degree(),
            u_periodic,
            false,
        )?;
        self.s_error = approx.max_error_on_surf()?;
        self.my_surface = Some(Surface::BSpline(bs));

        let _ = self.my_force_approx_c1;

        let n2d = (2 + nb_trace) as usize;
        self.my_curve2d = Vec::with_capacity(n2d);
        self.c_error = vec![(0.0, 0.0); n2d];

        let ideb: usize = if has_first { 0 } else { 1 };
        let ifin: usize = (if has_last { 1 } else { 0 }) + nb_trace as usize + ideb;

        let mut tmp_curves: Vec<Option<Curve2d>> = vec![None; n2d];
        for (kk, ii) in (ideb..ifin).enumerate() {
            let c = BSplineCurve2d::new(
                approx.curve_2d_poles(kk).to_vec(),
                approx.curves_2d_knots().to_vec(),
                approx.curves_2d_mults().to_vec(),
                approx.curves_2d_degree(),
                false,
            )?;
            tmp_curves[ii] = Some(Curve2d::BSpline(c));
            let err = approx.max_2d_error(kk);
            self.c_error[ii] = (err, err);
        }
        if !has_first {
            let lc = Line2d::new(Ax2d::new(Pnt2d::new(uknots[0], 0.0), Dir2d::DY));
            let tc = TrimmedCurve2d::new(Arc::new(Curve2d::Line(lc)), self.first, self.last, true, true)?;
            tmp_curves[0] = Some(Curve2d::Trimmed(tc));
            self.c_error[0] = (0.0, 0.0);
        }
        if !has_last {
            let lc = Line2d::new(Ax2d::new(Pnt2d::new(*uknots.last().unwrap(), 0.0), Dir2d::DY));
            let tc = TrimmedCurve2d::new(Arc::new(Curve2d::Line(lc)), self.first, self.last, true, true)?;
            tmp_curves[n2d - 1] = Some(Curve2d::Trimmed(tc));
            self.c_error[n2d - 1] = (0.0, 0.0);
        }
        self.my_curve2d = tmp_curves.into_iter().map(|c| c.unwrap()).collect();
        Ok(true)
    }

    fn build_kpart(&mut self, section: &dyn SectionLaw) -> Result<bool> {
        let mut ok = false;
        let mut is_u_periodic = section.is_u_periodic();
        let mut is_v_periodic = false;
        let mut surf: Option<Surface> = None;
        let mut u_first = 0.0f64;
        let mut u_last = 0.0f64;
        let mut v_first = self.first;
        let mut v_last = self.last;
        let tol = self.tol3d.min(self.bound_tol);

        // (1) Straight trajectory
        let (is_trans, _) = self.my_loc.is_translation();
        if is_trans {
            let Some((_, ds0)) = self.my_loc.d0(1.0)? else {
                return Ok(false);
            };
            let Some((m, v)) = self.my_loc.d0(0.0)? else {
                return Ok(false);
            };
            let dp = ds0.subtracted(&v).normalized()?;
            let Some(tf2) = mat_vec_to_trsf(&m, &v) else {
                return Ok(false);
            };

            let (is_const, err_sec) = section.is_constant();
            if is_const {
                let mut sec_curve = section.constant_section()?;
                let hc: HCurve = Arc::new(sec_curve.clone());
                let ac = GeomAdaptorCurve::new(&hc)?;
                let sec_type = ac.get_type();
                u_first = ac.first_parameter();
                u_last = ac.last_parameter();

                // (1.1.a) Plane
                if sec_type == occt_geom::CurveType::Line {
                    if !is_sweep_parallel_spine(self.my_loc, section, tol)? {
                        return Ok(false);
                    }
                    let mut l = ac.line()?;
                    l.transform(&tf2);
                    let ds = Vec3::from_dir(l.direction()).normalized()?;
                    let levier = ds.dot(&dp).abs();
                    self.s_error = err_sec + levier * (self.last - self.first).abs();
                    if self.s_error <= tol {
                        ok = true;
                        let n = Dir::from_vec(ds.crossed(&dp))?;
                        let ax = Ax2::new(*l.location(), n, Dir::from_vec(ds)?)?;
                        surf = Some(Surface::Plane(Plane::new(Ax3::from_ax2(&ax))));
                    } else {
                        self.s_error = 0.0;
                    }
                }

                // (1.1.b) Cylinder
                if sec_type == occt_geom::CurveType::Circle {
                    const TOL_PROD: f64 = 1.0e-6;
                    let mut c = ac.circle()?;
                    c.transform(&tf2);
                    let ds = Vec3::from_dir(c.position().direction()).normalized()?;
                    let levier = ds.cross_magnitude(&dp).abs() * c.radius();
                    self.s_error = levier * (self.last - self.first).abs();
                    if self.s_error <= TOL_PROD {
                        ok = true;
                        let axe = Ax3::new(
                            *c.location(),
                            Dir::from_vec(dp)?,
                            *c.position().x_direction(),
                        )?;
                        surf = Some(Surface::Cylinder(CylindricalSurface::new(axe, c.radius())?));
                        if c.position().direction().is_opposite(axe.direction(), 0.1) {
                            let l = 2.0 * PI - u_first;
                            let f = 2.0 * PI - u_last;
                            u_first = f;
                            u_last = l;
                            self.is_u_reversed = true;
                        }
                    } else {
                        self.s_error = 0.0;
                    }
                }

                // (1.1.c) Linear extrusion
                if !ok {
                    sec_curve.transform(&tf2)?;
                    surf = Some(Surface::LinearExtrusion(SurfaceOfLinearExtrusion::new(
                        Arc::new(sec_curve),
                        Dir::from_vec(dp)?,
                    )));
                    self.s_error = 0.0;
                    ok = true;
                }
            } else {
                let (is_cone, err_cone) = section.is_conical_law();
                if is_cone {
                    let mut s_end = section.circl_section(self.s_last)?;
                    s_end.transform(&tf2)?;
                    s_end.translate(&dp.multiplied(self.last))?;
                    let ac_end = GeomAdaptorCurve::new(&Arc::new(s_end))?;
                    let c_end = ac_end.circle()?;
                    let centre2 = *c_end.location();
                    let d1_end = ac_end.d1(0.0)?;
                    let r2 = c_end.radius();

                    let mut s_beg = section.circl_section(self.s_first)?;
                    s_beg.transform(&tf2)?;
                    s_beg.translate(&dp.multiplied(self.first))?;
                    let ac_beg = GeomAdaptorCurve::new(&Arc::new(s_beg))?;
                    let c_beg = ac_beg.circle()?;
                    let centre1 = *c_beg.location();
                    let p1 = ac_beg.d0(0.0)?;
                    let r1 = c_beg.radius();

                    let mut s_0 = section.circl_section(
                        self.s_first - self.first * (self.s_last - self.s_first) / (self.last - self.first),
                    )?;
                    s_0.transform(&tf2)?;
                    let ac_0 = GeomAdaptorCurve::new(&Arc::new(s_0))?;
                    let c_0 = ac_0.circle()?;
                    let centre0 = *c_0.location();

                    let mut n = Vec3::from_points(&centre1, &p1);
                    if n.magnitude() < 1.0e-9 {
                        n = Vec3::from_points(&centre2, &d1_end.p);
                    }
                    let l_vec = Vec3::from_points(&p1, &d1_end.p);
                    let dir_vec = Vec3::from_points(&centre1, &centre2);
                    let mut angle = l_vec.angle(&dir_vec)?;
                    if angle > 0.01 && angle < FRAC_PI_2 - 0.01 {
                        if r2 < r1 {
                            angle = -angle;
                        }
                        self.s_error = err_cone;
                        let axis = Ax3::new(centre0, Dir::from_vec(dir_vec)?, Dir::from_vec(n)?)?;
                        let cs = ConicalSurface::new(axis, angle, c_0.radius())?;
                        v_first = self.first / occt_libm::cos(angle);
                        v_last = self.last / occt_libm::cos(angle);
                        u_first = ac_0.first_parameter();
                        u_last = ac_0.last_parameter();
                        let s_tmp = Surface::Cone(cs);
                        let iso = s_tmp.v_iso(v_last)?;
                        let d_iso = iso.d1(0.0)?;
                        if d_iso.d1.magnitude() > 1.0e-9 && d1_end.d1.magnitude() > 1.0e-9 {
                            self.is_u_reversed = d_iso.d1.is_opposite(&d1_end.d1, 0.1)?;
                        }
                        if self.is_u_reversed {
                            let l = 2.0 * PI - u_first;
                            let f = 2.0 * PI - u_last;
                            u_first = f;
                            u_last = l;
                        }
                        surf = Some(s_tmp);
                        ok = true;
                    }
                }
            }
        }

        // (2) Circular trajectory
        let (is_rot, _) = self.my_loc.is_rotation();
        if is_rot {
            let (is_const, _) = section.is_constant();
            if is_const {
                let mut centre = self.my_loc.rotation_centre()?;
                is_v_periodic = (self.last - self.first - 2.0 * PI).abs() < 1.0e-15;
                let Some((_, ds0)) = self.my_loc.d0(0.1)? else {
                    return Ok(false);
                };
                let Some((m, v)) = self.my_loc.d0(0.0)? else {
                    return Ok(false);
                };
                let mut dp = ds0.subtracted(&v);
                let mut ds = Vec3::from_xyz(v.xyz().subtracted(centre.xyz()));
                let rot_radius = ds.magnitude();
                if rot_radius > 1.0e-15 {
                    ds.normalize()?;
                } else {
                    return Ok(false);
                }
                let dn = ds.crossed(&dp).normalized()?;
                dp = dn.crossed(&ds).normalized()?;
                let Some(tf2) = mat_vec_to_trsf(&m, &v) else {
                    return Ok(false);
                };
                let mut sec_curve = section.constant_section()?;
                let ac = GeomAdaptorCurve::new(&Arc::new(sec_curve.clone()))?;
                let sec_type = ac.get_type();
                u_first = ac.first_parameter();
                u_last = ac.last_parameter();

                if sec_type == occt_geom::CurveType::Circle {
                    let mut c = ac.circle()?;
                    c.transform(&tf2);
                    let mut dc = Vec3::from_xyz(c.location().xyz().subtracted(centre.xyz()));
                    let mut c_xyz = centre.xyz();
                    c_xyz += dn.xyz().multiplied(dc.dot(&dn));
                    centre = Pnt::from_xyz(c_xyz);
                    dc = Vec3::from_xyz(c.location().xyz().subtracted(centre.xyz()));
                    let radius = dc.magnitude();
                    let is_good_side = !(radius > tol && dc.dot(&ds) < 0.0);
                    if radius < tol / 100.0 {
                        dc = ds;
                    }
                    let nc = Vec3::from_dir(c.position().direction()).normalized()?;
                    let mut error = nc.dot(&dn).abs();
                    error += nc.dot(&ds).abs();
                    error *= c.radius();
                    if error <= tol {
                        self.s_error = error;
                        error += radius;
                        if radius <= tol {
                            self.s_error = error;
                            centre.bary_center(1.0, c.location(), 1.0);
                            let ax = Ax3::new(centre, Dir::from_vec(dn)?, Dir::from_vec(ds)?)?;
                            let sp = Sphere::new(ax, c.radius())?;
                            let mut trimmed = occt_geom::TrimmedCurve::new(
                                Arc::new(sec_curve.clone()),
                                u_first,
                                u_last,
                                true,
                                true,
                            )?;
                            trimmed.transform(&tf2)?;
                            let pf = trimmed.d0(trimmed.first_parameter())?;
                            let pl = trimmed.d0(trimmed.last_parameter())?;
                            let (uf_s, vf_s) = parameters_sphere(&sp, &pf);
                            let (ul_s, vl_s) = parameters_sphere(&sp, &pl);
                            let (f, l) = if vf_s < vl_s {
                                (vf_s, vl_s)
                            } else {
                                self.is_u_reversed = true;
                                (vl_s, vf_s)
                            };
                            if (l - f).abs() <= p_confusion() || (ul_s - uf_s).abs() > FRAC_PI_2 {
                                self.is_u_reversed = false;
                                return Ok(ok);
                            }
                            if f >= -FRAC_PI_2 && l <= FRAC_PI_2 {
                                surf = Some(Surface::Sphere(SphericalSurface::from_sphere(&sp)));
                                ok = true;
                                self.my_exch_uv = true;
                                u_first = f;
                                u_last = l;
                            } else {
                                self.is_u_reversed = false;
                            }
                        } else if is_good_side {
                            let ax = Ax3::new(centre, Dir::from_vec(dn)?, Dir::from_vec(dc)?)?;
                            let tor = ToroidalSurface::new(ax, radius, c.radius())?;
                            let s_tmp = Surface::Torus(tor);
                            let iso = s_tmp.u_iso(0.0)?;
                            let axeiso = match iso {
                                Curve::Circle(ci) => *ci.circ().position(),
                                _ => return Err(Error::Construction("GeomFill_Sweep: expected circle iso")),
                            };
                            if c.position().direction().is_opposite(axeiso.direction(), 0.1) {
                                let l = 2.0 * PI - u_first;
                                let f = 2.0 * PI - u_last;
                                u_first = f;
                                u_last = l;
                                self.is_u_reversed = true;
                            }
                            let rot = c.position().x_direction().angle_with_ref(
                                axeiso.x_direction(),
                                axeiso.direction(),
                            );
                            u_first -= rot;
                            u_last -= rot;
                            self.my_exch_uv = true;
                            if is_u_periodic && u_first.abs() > p_confusion() {
                                is_u_periodic = false;
                            }
                            surf = Some(s_tmp);
                            ok = true;
                        }
                    } else {
                        self.s_error = 0.0;
                    }
                }

                if sec_type == occt_geom::CurveType::Line {
                    let mut l = ac.line()?;
                    l.transform(&tf2);
                    let dl = Vec3::from_dir(l.direction());
                    let levier = ac.first_parameter().abs().max(ac.last_parameter());
                    self.s_error = err_or_zero(0.0) + levier * dl.dot(&dp).abs();
                    if self.s_error <= tol {
                        let dn_dir = Dir::from_vec(dn)?;
                        let dir_lin = occt_gp::Lin::new(Ax1::new(centre, dn_dir));
                        let reverse = dl.dot(&dn) < 0.0;
                        let o1o2 = Vec3::from_points(&centre, l.location());
                        let trans = dn.multiplied(dn.dot(&o1o2));
                        let centre_of_surf = centre.translated(&trans);
                        ds = Vec3::from_xyz(l.location().xyz().subtracted(centre_of_surf.xyz()));
                        let mut err = self.s_error;
                        err += dl.xyz().cross_magnitude(dn.xyz()) * levier;
                        if err <= tol {
                            self.s_error = err;
                            let mut ax = Ax3::from_ax2(&Ax2::from_pnt_dir(centre_of_surf, *dir_lin.direction()));
                            if ds.square_magnitude() > occt_gp::precision::REAL_SMALL {
                                ax.set_x_direction(&Dir::from_vec(ds)?)?;
                            }
                            surf = Some(Surface::Cylinder(CylindricalSurface::new(
                                ax,
                                dir_lin.distance(l.location()),
                            )?));
                            ok = true;
                            self.my_exch_uv = true;
                        } else {
                            let mut angle = dir_lin.angle(&l).abs();
                            if angle > FRAC_PI_2 {
                                angle = PI - angle;
                            }
                            if reverse {
                                angle = -angle;
                            }
                            if ds.dot(&dl) < 0.0 {
                                angle = -angle;
                            }
                            if (angle.abs() - FRAC_PI_2).abs() > 0.01 {
                                let radius = centre_of_surf.distance(l.location());
                                let ax = Ax3::new(centre_of_surf, *dir_lin.direction(), Dir::from_vec(ds)?)?;
                                surf = Some(Surface::Cone(ConicalSurface::new(ax, angle, radius)?));
                                self.my_exch_uv = true;
                                ok = true;
                            } else {
                                self.s_error = 0.0;
                            }
                        }
                        if ok && reverse {
                            let cl = Line::new(*l.position());
                            let uf = cl.reversed_parameter(u_last);
                            let ul = cl.reversed_parameter(u_first);
                            u_first = ul;
                            u_last = uf;
                        }
                    } else {
                        self.s_error = 0.0;
                    }
                }

                if !ok {
                    sec_curve.transform(&tf2)?;
                    let ax = Ax1::new(centre, Dir::from_vec(dn)?);
                    surf = Some(Surface::Revolution(SurfaceOfRevolution::new(
                        Arc::new(sec_curve),
                        &ax,
                    )));
                    self.my_exch_uv = true;
                    self.s_error = 0.0;
                    ok = true;
                }
            }
        }

        if ok {
            let s = surf.unwrap();
            if self.my_exch_uv {
                std::mem::swap(&mut is_u_periodic, &mut is_v_periodic);
                std::mem::swap(&mut u_first, &mut v_first);
                std::mem::swap(&mut u_last, &mut v_last);
            }
            self.my_surface = Some(if !is_u_periodic && !is_v_periodic {
                Surface::RectangularTrimmed(RectangularTrimmedSurface::with_bounds(
                    s, u_first, u_last, v_first, v_last,
                )?)
            } else if is_u_periodic {
                if is_v_periodic {
                    s
                } else {
                    Surface::RectangularTrimmed(RectangularTrimmedSurface::new_one_direction(
                        Arc::new(s),
                        v_first,
                        v_last,
                        false,
                        true,
                    )?)
                }
            } else {
                Surface::RectangularTrimmed(RectangularTrimmedSurface::new_one_direction(
                    Arc::new(s),
                    u_first,
                    u_last,
                    true,
                    true,
                )?)
            });
        }

        Ok(ok)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn error_on_surface(&self) -> f64 {
        self.s_error
    }

    pub fn exchange_uv(&self) -> bool {
        self.my_exch_uv
    }

    pub fn u_reversed(&self) -> bool {
        self.is_u_reversed
    }

    pub fn v_reversed(&self) -> bool {
        self.is_v_reversed
    }

    pub fn surface(&self) -> Option<&Surface> {
        self.my_surface.as_ref()
    }

    pub fn restriction(&self, is_first: bool) -> Option<&Curve2d> {
        if is_first {
            self.my_curve2d.first()
        } else {
            self.my_curve2d.last()
        }
    }

    pub fn number_of_trace(&self) -> i32 {
        self.my_loc.trace_number()
    }

    pub fn trace(&self, index_of_trace: i32) -> Result<&Curve2d> {
        if index_of_trace > self.my_loc.trace_number() {
            return Err(Error::OutOfRange("GeomFill_Sweep::Trace"));
        }
        Ok(&self.my_curve2d[index_of_trace as usize])
    }

    pub fn error_on_restriction(&self, is_first: bool) -> (f64, f64) {
        if is_first {
            self.c_error[0]
        } else {
            *self.c_error.last().unwrap()
        }
    }

    pub fn error_on_trace(&self, index_of_trace: i32) -> Result<(f64, f64)> {
        if index_of_trace > self.my_loc.trace_number() {
            return Err(Error::OutOfRange("GeomFill_Sweep::ErrorOnTrace"));
        }
        Ok(self.c_error[index_of_trace as usize])
    }
}

#[inline]
fn err_or_zero(x: f64) -> f64 {
    x
}
