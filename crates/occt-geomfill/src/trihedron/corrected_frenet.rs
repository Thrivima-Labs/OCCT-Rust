//! Port of `GeomFill_CorrectedFrenet.cxx`.

use occt_approx2::geomlib::tools::fuse_intervals;
use occt_bnd::bnd_box::BndBox;
use occt_bnd::geom_bnd_lib::add_curve_range;
use occt_geom::{CurveType, GeomAdaptorCurve, HCurve, Plane, Shape};
use occt_gp::precision::{angular, confusion, p_confusion, square_confusion, REAL_SMALL};
use occt_gp::{Ax3, Pnt, Pnt2d, Vec2d, Vec3};

use crate::law::{LawBSpFunc, LawBSpline, LawComposite, LawConstant, LawFunc, LawFunction, LawInterpolate};
use crate::trihedron::frenet::Frenet;
use crate::trihedron::inertia::axe_of_inertia;
use crate::trihedron::{SnglrFunc, TrihedronD0, TrihedronD1, TrihedronD2, TrihedronKind, TrihedronLaw};
use crate::{Error, Result};

fn compute_torsion(param: f64, a_curve: &GeomAdaptorCurve) -> Result<f64> {
    let r = a_curve.d3(param)?;
    let cross = r.d1.crossed(&r.d2);
    let norm = cross.magnitude();
    let sq = norm * norm;
    if sq <= REAL_SMALL {
        Ok(0.0)
    } else {
        Ok(cross.dot(&r.d3) / sq)
    }
}

fn smoothlaw(
    law: &mut LawBSpline,
    points: &[f64],
    param: &[f64],
    tol: f64,
) -> Result<()> {
    let mut bs = law.clone();
    let nbk = bs.nb_knots();
    let mut cur_tol = tol / 10.0;
    let mut ok = false;
    for ii in (2..nbk).rev() {
        if bs.remove_knot(ii, 0, cur_tol)? {
            ok = true;
        }
    }
    if ok {
        let mut mx = 0.0f64;
        for (p, &pt) in param.iter().zip(points.iter()) {
            let d = (bs.value(*p) - pt).abs();
            if d > mx {
                mx = d;
            }
            if mx > tol {
                return Ok(());
            }
        }
        cur_tol = (tol - mx) / 2.0;
        *law = bs.clone();
    } else {
        cur_tol = tol / 2.0;
    }

    let mut ok2 = false;
    let nbk = bs.nb_knots();
    for ii in (2..nbk).rev() {
        if bs.remove_knot(ii, 0, cur_tol)? {
            ok2 = true;
        }
    }
    if ok2 {
        let mut mx = 0.0f64;
        for (p, &pt) in param.iter().zip(points.iter()) {
            let d = (bs.value(*p) - pt).abs();
            if d > mx {
                mx = d;
            }
            if mx > tol {
                ok2 = false;
                break;
            }
        }
    }
    if ok2 {
        *law = bs;
    }
    Ok(())
}

fn find_plane(c: &GeomAdaptorCurve) -> Result<bool> {
    let mut tab_p: Option<Vec<Pnt>> = None;
    let plane: Option<Plane> = match c.get_type() {
        CurveType::Line => return Ok(false),
        CurveType::Circle => Some(Plane::new(Ax3::from_ax2(c.circle()?.position()))),
        CurveType::Ellipse => Some(Plane::new(Ax3::from_ax2(c.ellipse()?.position()))),
        CurveType::Hyperbola => Some(Plane::new(Ax3::from_ax2(c.hyperbola()?.position()))),
        CurveType::Parabola => Some(Plane::new(Ax3::from_ax2(c.parabola()?.position()))),
        CurveType::BezierCurve => {
            let gc = c.bezier()?;
            if gc.nb_poles() <= 2 {
                return Ok(false);
            }
            tab_p = Some(gc.poles().to_vec());
            None
        }
        CurveType::BSplineCurve => {
            let gc = c.bspline()?;
            if gc.nb_poles() <= 2 {
                return Ok(false);
            }
            tab_p = Some(gc.poles().to_vec());
            None
        }
        _ => {
            let nbp = (15 + c.nb_intervals(Shape::C3)?) as usize;
            let f = c.first_parameter();
            let l = c.last_parameter();
            let inv = 1.0 / (nbp - 1) as f64;
            let mut pts = Vec::with_capacity(nbp);
            for ii in 1..=nbp {
                let t = (f * (nbp - ii) as f64 + l * (ii - 1) as f64) * inv;
                pts.push(c.d0(t)?);
            }
            tab_p = Some(pts);
            None
        }
    };
    if let Some(pts) = tab_p {
        let (inertia, is_singular) = axe_of_inertia(&pts, confusion())?;
        if is_singular {
            return Ok(false);
        }
        let pln = Plane::new(Ax3::from_ax2(&inertia));
        let (a, b, cc, d) = pln.coefficients();
        for p in &pts {
            let dist = a * p.x() + b * p.y() + cc * p.z() + d;
            if dist.abs() > confusion() {
                return Ok(false);
            }
        }
        return Ok(true);
    }
    Ok(plane.is_some())
}

fn corr_2pi_pi(ang: f64) -> f64 {
    if ang < std::f64::consts::PI {
        ang
    } else {
        ang - 2.0 * std::f64::consts::PI
    }
}

fn diff_ang(a: f64, ao: f64) -> f64 {
    let pi = std::f64::consts::PI;
    let da = (a - ao) - ((a - ao) / 2.0 / pi).floor() * 2.0 * pi;
    if da >= 0.0 {
        corr_2pi_pi(da)
    } else {
        -corr_2pi_pi(-da)
    }
}

/// Port of `GeomFill_CorrectedFrenet`.
#[derive(Clone, Debug)]
pub struct CorrectedFrenet {
    frenet: Frenet,
    evol_around_t: Option<LawComposite>,
    t_law: Option<LawFunc>,
    at: Vec3,
    an: Vec3,
    is_frenet: bool,
    my_for_evaluation: bool,
    arr_poles: Vec<f64>,
    arr_angle: Vec<f64>,
    arr_tangent: Vec<Vec3>,
    arr_normal: Vec<Vec3>,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
}

impl Default for CorrectedFrenet {
    fn default() -> Self {
        Self::new(false)
    }
}

impl CorrectedFrenet {
    pub fn new(for_evaluation: bool) -> Self {
        Self {
            frenet: Frenet::new(),
            evol_around_t: None,
            t_law: None,
            at: Vec3::new(0.0, 0.0, 0.0),
            an: Vec3::new(0.0, 0.0, 0.0),
            is_frenet: false,
            my_for_evaluation: for_evaluation,
            arr_poles: Vec::new(),
            arr_angle: Vec::new(),
            arr_tangent: Vec::new(),
            arr_normal: Vec::new(),
            my_curve: None,
            my_trimmed: None,
        }
    }

    pub fn calc_angle_at(
        tangent: &Vec3,
        normal: &Vec3,
        prev_tangent: &Vec3,
        prev_normal: &Vec3,
    ) -> Result<f64> {
        let angle = tangent.angle(prev_tangent)?;
        let ang_tol = angular();
        let normal_rot = if angle.abs() > ang_tol && angle.abs() < std::f64::consts::PI - ang_tol {
            let cross = tangent.crossed(prev_tangent).normalized()?;
            let (s, c) = occt_libm::sin_cos(angle);
            normal
                .added(&cross.crossed(normal).multiplied(s))
                .added(&cross.crossed(&cross.crossed(normal)).multiplied(1.0 - c))
        } else {
            *normal
        };
        let mut angle_at = normal_rot.angle(prev_normal)?;
        if angle_at > ang_tol
            && std::f64::consts::PI - angle_at > ang_tol
            && normal_rot.crossed(prev_normal).is_opposite(prev_tangent, ang_tol)?
        {
            angle_at = -angle_at;
        }
        Ok(angle_at)
    }

    fn get_angle_at(&mut self, param: f64) -> Result<f64> {
        let n = self.arr_poles.len();
        let mut ib = 0usize;
        let mut ie = n - 1;
        let mut ic = (ie + ib) / 2;
        if param == self.arr_poles[ib] {
            return self.t_law.as_mut().unwrap().value(param);
        }
        if param > self.arr_poles[ie] {
            ic = ie;
        }
        if ic < ie {
            while self.arr_poles[ic] > param || param > self.arr_poles[ic + 1] {
                if self.arr_poles[ic] < param {
                    ib = ic;
                } else {
                    ie = ic;
                }
                ic = (ie + ib) / 2;
            }
            if self.arr_poles[ic] == param || param == self.arr_poles[ic + 1] {
                return self.t_law.as_mut().unwrap().value(param);
            }
        }
        let mut ang_p = self.t_law.as_mut().unwrap().value(param)?;
        let ang_po = self.arr_angle[ic];
        let d_ang = ang_p - ang_po;
        if let Some(d0) = self.frenet.d0(param)? {
            let big_d_ang = Self::calc_angle_at(
                &d0.tangent,
                &d0.normal,
                &self.arr_tangent[ic],
                &self.arr_normal[ic],
            )?;
            let da = diff_ang(big_d_ang, d_ang);
            if da.abs() > std::f64::consts::FRAC_PI_2 {
                ang_p = ang_po + big_d_ang;
            }
        }
        Ok(ang_p)
    }

    fn init_interval(
        &mut self,
        first: f64,
        last: f64,
        step: f64,
        start_ang: &mut f64,
        prev_tangent: &mut Vec3,
        prev_normal: &mut Vec3,
    ) -> Result<(bool, LawFunc, Vec3, Vec3)> {
        let mut parameters = Vec::new();
        let mut evol_at = Vec::new();
        let mut param = first;
        let mut is_zero = true;
        let mut is_const = true;

        self.frenet.set_interval(first, last)?;
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("CorrectedFrenet"))?.clone();
        let cs = SnglrFunc::new(my_curve.clone());

        // Approximate BndLib_Add3dCurve on SnglrFunc (same bounding box gap estimate)
        let mut b = BndBox::new();
        let nb_seg = 10;
        for s in 0..=nb_seg {
            let u = first + (last - first) * (s as f64 / nb_seg as f64);
            if let Ok(p) = cs.eval_d0(u) {
                b.add_pnt(&p);
            }
        }
        let _ = add_curve_range; // keeps unused warning away if needed
        let _ = HCurve::clone;
        let length_min = b.get_gap() * 1.0e-4;

        let mut at = Vec3::new(0.0, 0.0, 0.0);
        let mut an = Vec3::new(0.0, 0.0, 0.0);
        let mut angle_at = 0.0;
        let mut curr_step = step;

        let is_planar = if !self.my_for_evaluation {
            find_plane(&my_curve)?
        } else {
            false
        };

        let mut i = 1usize;
        let mut curr_param = param;
        let d_last = last - p_confusion();

        while param < last {
            if curr_param > d_last {
                if (d_last - param).abs() < square_confusion() {
                    param = curr_param;
                }
                curr_step = d_last - param;
                curr_param = last;
            }
            if is_planar {
                curr_param = last;
            }
            let Some(d0) = self.frenet.d0(curr_param)? else {
                return Err(Error::Failure("CorrectedFrenet: Frenet D0 failed"));
            };
            if prev_tangent.angle(&d0.tangent)? < std::f64::consts::PI / 3.0 || i == 1 {
                parameters.push(curr_param);
                self.arr_poles.push(param);
                self.arr_angle.push(if i > 1 { evol_at[i - 2] } else { *start_ang });
                self.arr_tangent.push(*prev_tangent);
                self.arr_normal.push(*prev_normal);
                angle_at = Self::calc_angle_at(&d0.tangent, &d0.normal, prev_tangent, prev_normal)?;
                if is_const && i > 1 && angle_at.abs() > p_confusion() {
                    is_const = false;
                }
                angle_at += if i > 1 { evol_at[i - 2] } else { *start_ang };
                evol_at.push(angle_at);
                *prev_normal = d0.normal;
                if is_zero && angle_at.abs() > p_confusion() {
                    is_zero = false;
                }
                at += d0.tangent;
                let cross = d0.tangent.crossed(&d0.normal);
                let (s, c) = occt_libm::sin_cos(angle_at);
                let n_rot = cross
                    .multiplied(s)
                    .added(&d0.tangent.crossed(&cross).multiplied(1.0 - c))
                    .added(&d0.normal.added(&an));
                an = n_rot;
                *prev_tangent = d0.tangent;
                param = curr_param;
                i += 1;

                let (ponc, d1) = cs.eval_d1(param)?;
                let l_est = (ponc.xyz().modulus() / 2.0).max(length_min);
                let mut norm = d1.magnitude();
                if norm < confusion() {
                    norm = confusion();
                }
                curr_step = l_est / norm;
                if curr_step > step {
                    curr_step = step;
                }
            } else {
                curr_step /= 2.0;
            }
            curr_param = param + curr_step;
        }

        if !is_planar && parameters.len() > 1 {
            at.divide((parameters.len() - 1) as f64);
            an.divide((parameters.len() - 1) as f64);
        }
        *start_ang = angle_at;

        let func_int = if is_const || is_planar {
            LawFunc::Constant(LawConstant::with_values(angle_at, first, last))
        } else {
            let mut law_at = LawInterpolate::with_parameters(&evol_at, &parameters, false, p_confusion())?;
            law_at.perform()?;
            let mut bs = law_at.into_curve()?;
            smoothlaw(&mut bs, &evol_at, &parameters, 0.1)?;
            LawFunc::BSpFunc(LawBSpFunc::from_bspline(bs, first, last))
        };
        Ok((is_zero, func_int, at, an))
    }

    fn init(&mut self) -> Result<()> {
        let mut evol = LawComposite::new();
        let nb_i = self.frenet.nb_intervals(Shape::C0)?;
        let mut t = vec![0.0; (nb_i + 1) as usize];
        self.frenet.intervals(&mut t, Shape::C0)?;
        self.arr_poles.clear();
        self.arr_angle.clear();
        self.arr_tangent.clear();
        self.arr_normal.clear();

        let (f, l) = {
            let tr = self.my_trimmed.as_ref().ok_or(Error::NullObject("CorrectedFrenet"))?;
            (tr.first_parameter(), tr.last_parameter())
        };
        let d0 = self.frenet.d0(f)?.ok_or(Error::Failure("CorrectedFrenet: initial Frenet D0"))?;
        let (mut tangent, mut normal) = (d0.tangent, d0.normal);
        let mut start_ang = 0.0;
        let av_step = (l - f) / 10.0;
        for i in 0..nb_i as usize {
            let nb_step = (((t[i + 1] - t[i]) / av_step) as i32).max(3);
            let step = (t[i + 1] - t[i]) / nb_step as f64;
            let (is_zero, func, at, an) =
                self.init_interval(t[i], t[i + 1], step, &mut start_ang, &mut tangent, &mut normal)?;
            self.at = at;
            self.an = an;
            if !is_zero && self.is_frenet {
                self.is_frenet = false;
            }
            evol.laws_mut().push(func);
        }
        if self.my_trimmed.as_ref().unwrap().is_periodic()? {
            evol.set_periodic();
        }
        self.t_law = Some(LawFunc::Composite(evol.clone()));
        self.evol_around_t = Some(evol);
        Ok(())
    }

    pub fn evaluate_best_mode(&self) -> Result<TrihedronKind> {
        let Some(ref evol) = self.evol_around_t else {
            return Ok(TrihedronKind::Frenet);
        };
        let max_angle = 3.0 * std::f64::consts::PI / 4.0;
        let max_torsion = 100.0;
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("CorrectedFrenet"))?;
        let nb_int = evol.nb_intervals(Shape::CN)?;
        let mut iv = vec![0.0; (nb_int + 1) as usize];
        evol.intervals(&mut iv, Shape::CN)?;
        let mut old = Pnt2d::new(0.0, 0.0);
        let mut prev_vec = Vec2d::new(0.0, 0.0);
        let mut k = 1usize;
        let nb_samples = 10usize;
        for i in 0..nb_int as usize {
            let tmin = iv[i];
            let tmax = iv[i + 1];
            let torsion = compute_torsion(tmin, trimmed)?;
            if torsion.abs() > max_torsion {
                return Ok(TrihedronKind::DiscreteTrihedron);
            }
            let mut trimmed_law = evol.trim(tmin, tmax, p_confusion() / 2.0)?;
            let step = (tmax - tmin) / nb_samples as f64;
            for j in 0..=nb_samples {
                let u = tmin + j as f64 * step;
                let v = trimmed_law.value(u)?;
                let p2d = Pnt2d::new(u, v);
                if j != 0 {
                    let avec = Vec2d::new(p2d.x() - old.x(), p2d.y() - old.y());
                    if k > 2 && prev_vec.angle(&avec)?.abs() > max_angle {
                        return Ok(TrihedronKind::DiscreteTrihedron);
                    }
                    prev_vec = avec;
                }
                old = p2d;
                k += 1;
            }
        }
        Ok(TrihedronKind::CorrectedFrenet)
    }
}

impl TrihedronLaw for CorrectedFrenet {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        self.frenet.set_curve(c)?;
        match c.get_type() {
            CurveType::Circle
            | CurveType::Ellipse
            | CurveType::Hyperbola
            | CurveType::Parabola
            | CurveType::Line => {
                self.is_frenet = true;
            }
            _ => {
                self.is_frenet = true;
                self.init()?;
            }
        }
        Ok(self.is_frenet)
    }

    fn copy_box(&self) -> Result<Box<dyn TrihedronLaw>> {
        let mut copy = CorrectedFrenet::new(false);
        if let Some(ref c) = self.my_curve {
            copy.set_curve(c)?;
        }
        Ok(Box::new(copy))
    }

    fn d0(&mut self, param: f64) -> Result<Option<TrihedronD0>> {
        let Some(mut d0) = self.frenet.d0(param)? else {
            return Ok(None);
        };
        if self.is_frenet {
            return Ok(Some(d0));
        }
        let angle_at = self.get_angle_at(param)?;
        let cross = d0.tangent.crossed(&d0.normal);
        let (s, c) = occt_libm::sin_cos(angle_at);
        d0.normal = cross
            .multiplied(s)
            .added(&d0.tangent.crossed(&cross).multiplied(1.0 - c))
            .added(&d0.normal);
        d0.binormal = d0.tangent.crossed(&d0.normal);
        Ok(Some(d0))
    }

    fn d1(&mut self, param: f64) -> Result<Option<TrihedronD1>> {
        let Some(mut d1) = self.frenet.d1(param)? else {
            return Ok(None);
        };
        if self.is_frenet {
            return Ok(Some(d1));
        }
        let (_, d_angle_at) = self.t_law.as_mut().unwrap().d1(param)?;
        let angle_at = self.get_angle_at(param)?;
        let (sina, cosa) = occt_libm::sin_cos(angle_at);
        let cross = d1.tangent.crossed(&d1.normal);
        let mut dcross = Vec3::default();
        dcross.set_linear_form_a1_v2(1.0, &d1.dtangent.crossed(&d1.normal), &d1.tangent.crossed(&d1.dnormal));
        let tcross = d1.tangent.crossed(&cross);
        let mut dtcross = Vec3::default();
        dtcross.set_linear_form_a1_v2(1.0, &d1.dtangent.crossed(&cross), &d1.tangent.crossed(&dcross));
        let mut aux = Vec3::default();
        aux.set_linear_form_a2(sina, &dcross, cosa * d_angle_at, &cross);
        let prev = aux;
        aux.set_linear_form_a2_v3(1.0 - cosa, &dtcross, sina * d_angle_at, &tcross, &prev);
        d1.dnormal += aux;
        let prev_n = d1.normal;
        d1.normal.set_linear_form_a2_v3(sina, &cross, 1.0 - cosa, &tcross, &prev_n);
        d1.binormal = d1.tangent.crossed(&d1.normal);
        d1.dbinormal.set_linear_form_a1_v2(1.0, &d1.dtangent.crossed(&d1.normal), &d1.tangent.crossed(&d1.dnormal));
        Ok(Some(d1))
    }

    fn d2(&mut self, param: f64) -> Result<Option<TrihedronD2>> {
        let Some(mut d2) = self.frenet.d2(param)? else {
            return Ok(None);
        };
        if self.is_frenet {
            return Ok(Some(d2));
        }
        let (_, d_angle_at, d2_angle_at) = self.t_law.as_mut().unwrap().d2(param)?;
        let angle_at = self.get_angle_at(param)?;
        let (sina, cosa) = occt_libm::sin_cos(angle_at);
        let cross = d2.tangent.crossed(&d2.normal);
        let mut dcross = Vec3::default();
        dcross.set_linear_form_a1_v2(1.0, &d2.dtangent.crossed(&d2.normal), &d2.tangent.crossed(&d2.dnormal));
        let mut d2cross = Vec3::default();
        d2cross.set_linear_form_a2_v3(
            1.0,
            &d2.d2tangent.crossed(&d2.normal),
            2.0,
            &d2.dtangent.crossed(&d2.dnormal),
            &d2.tangent.crossed(&d2.d2normal),
        );
        let tcross = d2.tangent.crossed(&cross);
        let mut dtcross = Vec3::default();
        dtcross.set_linear_form_a1_v2(1.0, &d2.dtangent.crossed(&cross), &d2.tangent.crossed(&dcross));
        let mut d2tcross = Vec3::default();
        d2tcross.set_linear_form_a2_v3(
            1.0,
            &d2.d2tangent.crossed(&cross),
            2.0,
            &d2.dtangent.crossed(&dcross),
            &d2.tangent.crossed(&d2cross),
        );
        let mut aux2 = Vec3::default();
        aux2.set_linear_form_a3(
            sina,
            &d2cross,
            2.0 * cosa * d_angle_at,
            &dcross,
            cosa * d2_angle_at - sina * d_angle_at * d_angle_at,
            &cross,
        );
        let prev2 = aux2;
        aux2.set_linear_form_a3_v4(
            1.0 - cosa,
            &d2tcross,
            2.0 * sina * d_angle_at,
            &dtcross,
            cosa * d_angle_at * d_angle_at + sina * d2_angle_at,
            &tcross,
            &prev2,
        );
        d2.d2normal += aux2;
        let mut aux1 = Vec3::default();
        aux1.set_linear_form_a2(sina, &dcross, cosa * d_angle_at, &cross);
        let prev1 = aux1;
        aux1.set_linear_form_a2_v3(1.0 - cosa, &dtcross, sina * d_angle_at, &tcross, &prev1);
        d2.dnormal += aux1;
        let prev_n = d2.normal;
        d2.normal.set_linear_form_a2_v3(sina, &cross, 1.0 - cosa, &tcross, &prev_n);
        d2.binormal = d2.tangent.crossed(&d2.normal);
        d2.dbinormal.set_linear_form_a1_v2(1.0, &d2.dtangent.crossed(&d2.normal), &d2.tangent.crossed(&d2.dnormal));
        d2.d2binormal.set_linear_form_a2_v3(
            1.0,
            &d2.d2tangent.crossed(&d2.normal),
            2.0,
            &d2.dtangent.crossed(&d2.dnormal),
            &d2.tangent.crossed(&d2.d2normal),
        );
        Ok(Some(d2))
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let nb_f = self.frenet.nb_intervals(s)?;
        if self.is_frenet {
            return Ok(nb_f);
        }
        let evol = self.evol_around_t.as_ref().unwrap();
        let nb_l = evol.nb_intervals(s)?;
        if nb_f == 1 {
            return Ok(nb_l);
        }
        let mut f_int = vec![0.0; (nb_f + 1) as usize];
        let mut l_int = vec![0.0; (nb_l + 1) as usize];
        self.frenet.intervals(&mut f_int, s)?;
        evol.intervals(&mut l_int, s)?;
        let fusion = fuse_intervals(&f_int, &l_int, p_confusion(), true);
        Ok(fusion.len() as i32 - 1)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        if self.is_frenet {
            return self.frenet.intervals(t, s);
        }
        let evol = self.evol_around_t.as_ref().unwrap();
        let nb_f = self.frenet.nb_intervals(s)?;
        if nb_f == 1 {
            return evol.intervals(t, s);
        }
        let nb_l = evol.nb_intervals(s)?;
        let mut f_int = vec![0.0; (nb_f + 1) as usize];
        let mut l_int = vec![0.0; (nb_l + 1) as usize];
        self.frenet.intervals(&mut f_int, s)?;
        evol.intervals(&mut l_int, s)?;
        let fusion = fuse_intervals(&f_int, &l_int, p_confusion(), true);
        t[..fusion.len()].copy_from_slice(&fusion);
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("CorrectedFrenet"))?;
        self.my_trimmed = Some(c.trim(first, last, 0.0)?);
        self.frenet.set_interval(first, last)?;
        if !self.is_frenet {
            let evol = self.evol_around_t.as_ref().unwrap();
            self.t_law = Some(evol.trim(first, last, p_confusion() / 2.0)?);
        }
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_average_law(&mut self) -> Result<TrihedronD0> {
        if self.is_frenet {
            self.frenet.get_average_law()
        } else {
            Ok(TrihedronD0 {
                tangent: self.at,
                normal: self.an,
                binormal: self.at.crossed(&self.an),
            })
        }
    }

    fn is_constant(&self) -> bool {
        self.my_curve.as_ref().is_some_and(|c| c.get_type() == CurveType::Line)
    }

    fn is_only_by_3d_curve(&self) -> bool {
        true
    }
}
