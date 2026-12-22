//! Port of IntWalk_PWalking.cxx/.hxx/.lxx: marching along the intersection of two parametric surfaces from a
//! start point, with step control by deflection and UV angles, re-framing on the surfaces' bounds, restart in the
//! other direction, closed-line detection, extension through tangent zones and the boundary helpers that
//! IntPatch_PrmPrmIntersection calls after a walk (PutToBoundary, SeekAdditionalPoints).
//!
//! Split for size: this file holds the constructors, Perform, the step control (TestDeflection, TestArret,
//! RepartirOuDiviser) and the accessors; `pwalking_extend.rs` ExtendLineInCommonZone; `pwalking_boundary.rs` the
//! distance minimisers and boundary helpers; `pwalking_extrema.rs` a private Extrema_GenLocateExtPS.

#[path = "pwalking_boundary.rs"]
mod boundary;
#[path = "pwalking_extend.rs"]
mod extend;

use crate::adaptor::Surface;
use crate::intimp::{choix_ref, eval, ConstIsoparametric, Int2S};
use crate::intsurf::{LineOn2S, PntOn2S};
use crate::{Error, Result};
use occt_gp::{gp, precision, Dir, Dir2d, Pnt, Pnt2d, Vec2d};
use occt_math::poly::epsilon;
use std::f64::consts::PI;

/// IntWalk_StatusDeflection.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StatusDeflection {
    PasTropGrand,
    StepTooSmall,
    PointConfondu,
    ArretSurPointPrecedent,
    ArretSurPoint,
    OK,
}

/// std::max (returns the first argument unless it is less than the second).
#[inline]
pub(crate) fn smax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// std::min (returns the first argument unless the second is less).
#[inline]
pub(crate) fn smin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// cos(M_PI / 9.0), a static of IntWalk_PWalking.cxx (folded by the compiler; the same bits as glibc's cos).
fn cos_ref_2d() -> f64 {
    occt_libm::cos(PI / 9.0)
}
const ANG_REF_2D: f64 = PI / 2.0;
const D_COEFF: f64 = 7.0;

/// IntWalk_PWalking.
pub struct PWalking<'a> {
    done: bool,
    line: LineOn2S,
    close: bool,
    tgfirst: bool,
    tglast: bool,
    my_tangent_idx: i32,
    tgdir: Dir,
    fleche: f64,
    pas_max: f64,
    tolconf: f64,
    my_tol_tang: f64,
    pasuv: [f64; 4],
    my_step_min: [f64; 4],
    pas_sav: [f64; 4],
    pas_init: [f64; 4],
    um1: f64,
    uu1: f64,
    vm1: f64,
    vv1: f64,
    um2: f64,
    uu2: f64,
    vm2: f64,
    vv2: f64,
    reso_u1: f64,
    reso_u2: f64,
    reso_v1: f64,
    reso_v2: f64,
    sens_cheminement: i32,
    choix_iso_sav: ConstIsoparametric,
    previous_point: PntOn2S,
    previoustg: bool,
    previousd: Dir,
    previousd1: Dir2d,
    previousd2: Dir2d,
    firstd1: Dir2d,
    firstd2: Dir2d,
    inter: Int2S<'a>,
    static_blocage_sur_pas_trop_grand: i32,
    static_precedent_inflexion: i32,
}

/// Grows the bounds of a periodic direction (OCCT's KELARG block): returns (min, max).
fn widen_periodic(min: f64, max: f64, period: f64, step: f64, kelarg: f64) -> (f64, f64) {
    let mut t = max - min;
    if t < period {
        t = 0.5 * (period - t);
        t = if t > kelarg * step { kelarg * step } else { t };
        (min - t, max + t)
    } else {
        (min, max)
    }
}

/// `NEWRESO = Reso * max(|m|, |M|)`; replaces Reso when larger (and, in the first constructor, under 10).
fn scaled_reso(reso: f64, m: f64, mm: f64, cap10: bool) -> f64 {
    let mut maxval = m.abs();
    let maxval2 = mm.abs();
    if maxval2 > maxval {
        maxval = maxval2;
    }
    let newreso = reso * maxval;
    if newreso > reso && (!cap10 || newreso < 10.0) {
        newreso
    } else {
        reso
    }
}

impl<'a> PWalking<'a> {
    fn blank(caro1: &'a Surface, caro2: &'a Surface, tol_tangency: f64, epsilon: f64, deflection: f64) -> Result<Self> {
        Ok(PWalking {
            done: true,
            line: LineOn2S::new(),
            close: false,
            tgfirst: false,
            tglast: false,
            my_tangent_idx: 0,
            tgdir: gp::DZ,
            fleche: deflection,
            pas_max: 0.0,
            tolconf: epsilon,
            my_tol_tang: tol_tangency,
            pasuv: [0.0; 4],
            my_step_min: [0.0; 4],
            pas_sav: [0.0; 4],
            pas_init: [0.0; 4],
            um1: caro1.first_u_parameter(),
            vm1: caro1.first_v_parameter(),
            uu1: caro1.last_u_parameter(),
            vv1: caro1.last_v_parameter(),
            um2: caro2.first_u_parameter(),
            vm2: caro2.first_v_parameter(),
            uu2: caro2.last_u_parameter(),
            vv2: caro2.last_v_parameter(),
            reso_u1: caro1.u_resolution(precision::confusion())?,
            reso_v1: caro1.v_resolution(precision::confusion())?,
            reso_u2: caro2.u_resolution(precision::confusion())?,
            reso_v2: caro2.v_resolution(precision::confusion())?,
            sens_cheminement: 1,
            choix_iso_sav: ConstIsoparametric::UIsoparametricOnCaro1,
            previous_point: PntOn2S::default(),
            previoustg: false,
            previousd: gp::DZ,
            previousd1: Dir2d::DX,
            previousd2: Dir2d::DX,
            firstd1: Dir2d::DX,
            firstd2: Dir2d::DX,
            inter: Int2S::new(caro1, caro2, tol_tangency)?,
            static_blocage_sur_pas_trop_grand: 0,
            static_precedent_inflexion: 0,
        })
    }

    fn caro1(&self) -> &'a Surface {
        self.inter.function().auxillar_surface1()
    }
    fn caro2(&self) -> &'a Surface {
        self.inter.function().auxillar_surface2()
    }

    /// IntWalk_PWalking(Caro1, Caro2, TolTangency, Epsilon, Deflection, Increment): call [`PWalking::perform`] or
    /// [`PWalking::perform_bounded`] next.
    pub fn new(
        caro1: &'a Surface,
        caro2: &'a Surface,
        tol_tangency: f64,
        epsilon: f64,
        deflection: f64,
        increment: f64,
    ) -> Result<PWalking<'a>> {
        let mut w = PWalking::blank(caro1, caro2, tol_tangency, epsilon, deflection)?;
        let kelarg = 20.0;
        w.pas_max = increment * 0.2;
        w.reso_u1 = scaled_reso(w.reso_u1, w.um1, w.uu1, true);
        w.reso_u2 = scaled_reso(w.reso_u2, w.um2, w.uu2, true);
        w.reso_v1 = scaled_reso(w.reso_v1, w.vm1, w.vv1, true);
        w.reso_v2 = scaled_reso(w.reso_v2, w.vm2, w.vv2, true);
        w.pasuv[0] = w.pas_max * (w.uu1 - w.um1).abs();
        w.pasuv[1] = w.pas_max * (w.vv1 - w.vm1).abs();
        w.pasuv[2] = w.pas_max * (w.uu2 - w.um2).abs();
        w.pasuv[3] = w.pas_max * (w.vv2 - w.vm2).abs();
        w.cap_resolutions();
        if caro1.is_u_periodic()? {
            (w.um1, w.uu1) = widen_periodic(w.um1, w.uu1, caro1.u_period()?, w.pasuv[0], kelarg);
        }
        if caro1.is_v_periodic()? {
            (w.vm1, w.vv1) = widen_periodic(w.vm1, w.vv1, caro1.v_period()?, w.pasuv[1], kelarg);
        }
        if caro2.is_u_periodic()? {
            (w.um2, w.uu2) = widen_periodic(w.um2, w.uu2, caro2.u_period()?, w.pasuv[2], kelarg);
        }
        if caro2.is_v_periodic()? {
            (w.vm2, w.vv2) = widen_periodic(w.vm2, w.vv2, caro2.v_period()?, w.pasuv[3], kelarg);
        }
        w.my_step_min = [100.0 * w.reso_u1, 100.0 * w.reso_v1, 100.0 * w.reso_u2, 100.0 * w.reso_v2];
        for i in 0..4 {
            if w.pasuv[i] > 10.0 {
                w.pasuv[i] = 10.0;
            }
            w.pas_sav[i] = w.pasuv[i];
            w.pas_init[i] = w.pasuv[i];
        }
        Ok(w)
    }

    /// IntWalk_PWalking(Caro1, Caro2, TolTangency, Epsilon, Deflection, Increment, U1, V1, U2, V2): this
    /// constructor widens non-periodic bounds by 20 steps, does not cap the steps at 10 and walks at once.
    #[allow(clippy::too_many_arguments)]
    pub fn with_start(
        caro1: &'a Surface,
        caro2: &'a Surface,
        tol_tangency: f64,
        epsilon: f64,
        deflection: f64,
        increment: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
    ) -> Result<PWalking<'a>> {
        let mut w = PWalking::blank(caro1, caro2, tol_tangency, epsilon, deflection)?;
        let kelarg = 20.0;
        w.pas_max = increment * 0.2;
        w.reso_u1 = scaled_reso(w.reso_u1, w.um1, w.uu1, false);
        w.reso_u2 = scaled_reso(w.reso_u2, w.um2, w.uu2, false);
        w.reso_v1 = scaled_reso(w.reso_v1, w.vm1, w.vv1, false);
        w.reso_v2 = scaled_reso(w.reso_v2, w.vm2, w.vv2, false);
        w.pasuv[0] = w.pas_max * (w.uu1 - w.um1).abs();
        w.pasuv[1] = w.pas_max * (w.vv1 - w.vm1).abs();
        w.pasuv[2] = w.pas_max * (w.uu2 - w.um2).abs();
        w.pasuv[3] = w.pas_max * (w.vv2 - w.vm2).abs();
        if !caro1.is_u_periodic()? {
            w.uu1 += kelarg * w.pasuv[0];
            w.um1 -= kelarg * w.pasuv[0];
        } else {
            (w.um1, w.uu1) = widen_periodic(w.um1, w.uu1, caro1.u_period()?, w.pasuv[0], kelarg);
        }
        if !caro1.is_v_periodic()? {
            w.vv1 += kelarg * w.pasuv[1];
            w.vm1 -= kelarg * w.pasuv[1];
        } else {
            (w.vm1, w.vv1) = widen_periodic(w.vm1, w.vv1, caro1.v_period()?, w.pasuv[1], kelarg);
        }
        if !caro2.is_u_periodic()? {
            w.uu2 += kelarg * w.pasuv[2];
            w.um2 -= kelarg * w.pasuv[2];
        } else {
            (w.um2, w.uu2) = widen_periodic(w.um2, w.uu2, caro2.u_period()?, w.pasuv[2], kelarg);
        }
        if !caro2.is_v_periodic()? {
            w.vv2 += kelarg * w.pasuv[3];
            w.vm2 -= kelarg * w.pasuv[3];
        } else {
            (w.vm2, w.vv2) = widen_periodic(w.vm2, w.vv2, caro2.v_period()?, w.pasuv[3], kelarg);
        }
        for i in 0..4 {
            w.pas_init[i] = w.pasuv[i];
            w.pas_sav[i] = w.pasuv[i];
        }
        w.cap_resolutions();
        w.my_step_min = [100.0 * w.reso_u1, 100.0 * w.reso_v1, 100.0 * w.reso_u2, 100.0 * w.reso_v2];
        w.perform(&[u1, v1, u2, v2])?;
        Ok(w)
    }

    /// `if (ResoU1 > 0.0001 * pasuv[0]) ResoU1 = 0.00001 * pasuv[0];` and the same for the other three.
    fn cap_resolutions(&mut self) {
        if self.reso_u1 > 0.0001 * self.pasuv[0] {
            self.reso_u1 = 0.00001 * self.pasuv[0];
        }
        if self.reso_v1 > 0.0001 * self.pasuv[1] {
            self.reso_v1 = 0.00001 * self.pasuv[1];
        }
        if self.reso_u2 > 0.0001 * self.pasuv[2] {
            self.reso_u2 = 0.00001 * self.pasuv[2];
        }
        if self.reso_v2 > 0.0001 * self.pasuv[3] {
            self.reso_v2 = 0.00001 * self.pasuv[3];
        }
    }

    /// ComputePasInit(theDeltaU1, theDeltaV1, theDeltaU2, theDeltaV2): the maximum steps from the box of the
    /// intersection, at least 1% of the parametric ranges, and at least twice the resolution of `tolconf`.
    pub fn compute_pas_init(&mut self, du1: f64, dv1: f64, du2: f64, dv2: f64) -> Result<()> {
        let range_part = 0.01;
        let increment = 2.0 * self.pas_max;
        let caro1 = self.caro1();
        let caro2 = self.caro2();
        let a_delta = [
            (self.uu1 - self.um1).abs(),
            (self.vv1 - self.vm1).abs(),
            (self.uu2 - self.um2).abs(),
            (self.vv2 - self.vm2).abs(),
        ];
        let the_delta = [du1, dv1, du2, dv2];
        for i in 0..4 {
            if !precision::is_infinite(a_delta[i]) {
                self.pasuv[i] = smax(increment * smax(the_delta[i], range_part * a_delta[i]), self.pasuv[i]);
            } else {
                self.pasuv[i] = smax(increment * the_delta[i], self.pasuv[i]);
            }
        }
        let tol = [
            caro1.u_resolution(self.tolconf)?,
            caro1.v_resolution(self.tolconf)?,
            caro2.u_resolution(self.tolconf)?,
            caro2.v_resolution(self.tolconf)?,
        ];
        for i in 0..4 {
            self.my_step_min[i] = smax(self.my_step_min[i], 2.0 * tol[i]);
        }
        for i in 0..4 {
            self.pasuv[i] = smax(self.my_step_min[i], self.pasuv[i]);
        }
        Ok(())
    }

    /// PerformFirstPoint(ParDep, FirstPoint): only the first solution point (None when there is none).
    pub fn perform_first_point(&mut self, par_dep: &[f64; 4]) -> Result<Option<PntOn2S>> {
        self.sens_cheminement = 1;
        self.close = false;
        let param = *par_dep;
        let mut rsnld = self.inter.new_solver();
        self.inter.perform(&param, &mut rsnld)?;
        if !self.inter.is_done() {
            return Ok(None);
        }
        if self.inter.is_empty() {
            return Ok(None);
        }
        Ok(Some(*self.inter.point()?))
    }

    /// Perform(ParDep): walks from (u1, v1, u2, v2) within the (widened) bounds of the surfaces.
    pub fn perform(&mut self, par_dep: &[f64; 4]) -> Result<()> {
        let (a, b, c, d, e, f, g, h) = (self.um1, self.vm1, self.um2, self.vm2, self.uu1, self.vv1, self.uu2, self.vv2);
        self.perform_bounded(par_dep, a, b, c, d, e, f, g, h)
    }

    #[inline]
    fn in_box(&self, u1: f64, v1: f64, u2: f64, v2: f64) -> bool {
        u1 <= self.uu1
            && u2 <= self.uu2
            && v1 <= self.vv1
            && v2 <= self.vv2
            && u1 >= self.um1
            && u2 >= self.um2
            && v1 >= self.vm1
            && v2 >= self.vm2
    }

    /// Takes the current intersection point as the previous point (with its directions when not tangent).
    fn take_current_as_previous(&mut self) -> Result<()> {
        self.previous_point = *self.inter.point()?;
        self.previoustg = self.inter.is_tangent()?;
        if !self.previoustg {
            self.previousd = self.inter.direction()?;
            self.previousd1 = self.inter.direction_on_s1()?;
            self.previousd2 = self.inter.direction_on_s2()?;
        }
        Ok(())
    }

    /// The step of the marching: f = |the component of the previous 2D direction along the iso| (at least 0.1).
    fn step_divisor(&self, choix_iso: ConstIsoparametric) -> f64 {
        let f = match choix_iso {
            ConstIsoparametric::UIsoparametricOnCaro1 => self.previousd1.x().abs(),
            ConstIsoparametric::VIsoparametricOnCaro1 => self.previousd1.y().abs(),
            ConstIsoparametric::UIsoparametricOnCaro2 => self.previousd2.x().abs(),
            ConstIsoparametric::VIsoparametricOnCaro2 => self.previousd2.y().abs(),
        };
        if f < 0.1 {
            0.1
        } else {
            f
        }
    }

    /// Perform(ParDep, u1min, v1min, u2min, v2min, u1max, v1max, u2max, v2max): the walk. The bounds only size
    /// the initial steps (ComputePasInit); the walk itself stays in the constructor's bounds.
    // OCCT's dead stores (Param restored then overwritten) are kept as they are.
    #[allow(clippy::too_many_arguments, unused_assignments)]
    pub fn perform_bounded(
        &mut self,
        par_dep: &[f64; 4],
        u1min: f64,
        v1min: f64,
        u2min: f64,
        v2min: f64,
        u1max: f64,
        v1max: f64,
        u2max: f64,
        v2max: f64,
    ) -> Result<()> {
        let sq_dist_max = 1.0e-14;
        let mut nb_pas_ok_conseq = 0i32;
        let mut param: [f64; 4];
        let mut choix_iso: ConstIsoparametric;
        self.done = false;
        let caro1 = self.caro1();
        let caro2 = self.caro2();
        let ufirst1 = caro1.first_u_parameter();
        let vfirst1 = caro1.first_v_parameter();
        let ulast1 = caro1.last_u_parameter();
        let vlast1 = caro1.last_v_parameter();
        let ufirst2 = caro2.first_u_parameter();
        let vfirst2 = caro2.first_v_parameter();
        let ulast2 = caro2.last_u_parameter();
        let vlast2 = caro2.last_v_parameter();

        self.compute_pas_init(u1max - u1min, v1max - v1min, u2max - u2min, v2max - v2min)?;
        for i in 0..4 {
            if self.pasuv[i] > 10.0 {
                self.pasuv[i] = 10.0;
            }
            self.pas_init[i] = self.pasuv[i];
            self.pas_sav[i] = self.pasuv[i];
        }
        self.line = LineOn2S::new();
        param = *par_dep;
        for i in 0..4 {
            self.pasuv[i] = self.pas_init[i];
            self.pas_sav[i] = self.pas_init[i];
        }

        let mut rsnld = self.inter.new_solver();
        choix_iso = self.inter.perform(&param, &mut rsnld)?;
        if !self.inter.is_done() {
            return Ok(());
        }
        if self.inter.is_empty() {
            return Ok(());
        }
        if self.inter.is_tangent()? {
            return Ok(());
        }

        let mut arrive: bool;
        let mut deja_reparti = false;
        let reject_index_max = 250000;
        let mut inc_key = 0i32;
        let mut reject_index = 0i32;

        self.previous_point = *self.inter.point()?;
        self.previoustg = false;
        self.previousd = self.inter.direction()?;
        self.previousd1 = self.inter.direction_on_s1()?;
        self.previousd2 = self.inter.direction_on_s2()?;
        self.my_tangent_idx = 1;
        self.tgdir = self.previousd;
        self.firstd1 = self.previousd1;
        self.firstd2 = self.previousd2;
        self.tgfirst = false;
        self.tglast = false;
        self.choix_iso_sav = choix_iso;

        let pf: Pnt = *self.previous_point.value();
        let mut pl: Pnt;
        let mut b_test_first_point = true;

        let (a, b, c, d) = self.previous_point.parameters();
        param = [a, b, c, d];
        if boundary::is_tangent_ext_check(caro1, caro2, param[0], param[1], param[2], param[3], self.my_tol_tang, &self.pasuv)? {
            return Ok(());
        }
        let pp = self.previous_point;
        self.add_a_point(&pp);

        let mut a_status = StatusDeflection::OK;
        let mut a_prev_status: StatusDeflection;
        let mut no_test_deflection = false;
        let mut sv_param = [0.0f64; 4];
        let mut level_of_empty_in_inter = 0i32;
        let mut level_of_point_confondu = 0i32;
        let mut level_of_iter_without_append = -1i32;

        let a_tol = [
            epsilon(self.uu1 - self.um1),
            epsilon(self.vv1 - self.vm1),
            epsilon(self.uu2 - self.um2),
            epsilon(self.vv2 - self.vm2),
        ];
        let mut a_prev_nb_points = self.line.nb_points();

        arrive = false;
        'walk: while !arrive {
            a_prev_status = a_status;
            level_of_iter_without_append += 1;
            if level_of_iter_without_append > 20 {
                arrive = true;
                if deja_reparti {
                    break;
                }
                self.repartir_ou_diviser(&mut deja_reparti, &mut choix_iso, &mut arrive);
                level_of_iter_without_append = 0;
            }
            let f = self.step_divisor(choix_iso);
            let (a, b, c, d) = self.previous_point.parameters();
            param = [a, b, c, d];

            let sens = self.sens_cheminement as f64;
            let mut dp1 = sens * self.pasuv[0] * self.previousd1.x() / f;
            let mut dp2 = sens * self.pasuv[1] * self.previousd1.y() / f;
            let mut dp3 = sens * self.pasuv[2] * self.previousd2.x() / f;
            let mut dp4 = sens * self.pasuv[3] * self.previousd2.y() / f;
            let inc_key_f = 5.0 * inc_key as f64;
            let eps = 1.0e-7;
            if choix_iso == ConstIsoparametric::UIsoparametricOnCaro1 && dp1.abs() < eps {
                dp1 *= inc_key_f;
            }
            if choix_iso == ConstIsoparametric::VIsoparametricOnCaro1 && dp2.abs() < eps {
                dp2 *= inc_key_f;
            }
            if choix_iso == ConstIsoparametric::UIsoparametricOnCaro2 && dp3.abs() < eps {
                dp3 *= inc_key_f;
            }
            if choix_iso == ConstIsoparametric::VIsoparametricOnCaro2 && dp4.abs() < eps {
                dp4 *= inc_key_f;
            }
            param[0] += dp1;
            param[1] += dp2;
            param[2] += dp3;
            param[3] += dp4;
            sv_param = param;

            let mut a_try_number = 0;
            let mut a_best_iso = choix_iso;
            loop {
                let mut is_bad_point = false;
                choix_iso = self.inter.perform_iso(&param, &mut rsnld, a_best_iso)?;
                if self.inter.is_done() && !self.inter.is_empty() {
                    let (a, b, c, d) = self.inter.point()?.parameters();
                    let mut a_new_pnt = [a, b, c, d];
                    let par_min = [self.um1, self.vm1, self.um2, self.vm2];
                    let par_max = [self.uu1, self.vv1, self.uu2, self.vv2];
                    for i in 0..4 {
                        if (a_new_pnt[i] - par_min[i]).abs() < a_tol[i] {
                            a_new_pnt[i] = par_min[i];
                        } else if (a_new_pnt[i] - par_max[i]).abs() < a_tol[i] {
                            a_new_pnt[i] = par_max[i];
                        }
                    }
                    if a_new_pnt[0] < self.um1
                        || a_new_pnt[0] > self.uu1
                        || a_new_pnt[1] < self.vm1
                        || a_new_pnt[1] > self.vv1
                        || a_new_pnt[2] < self.um2
                        || a_new_pnt[2] > self.uu2
                        || a_new_pnt[3] < self.vm2
                        || a_new_pnt[3] > self.vv2
                    {
                        // Out of borders, processed later.
                        break;
                    }
                    self.inter.change_point().set_params(a_new_pnt[0], a_new_pnt[1], a_new_pnt[2], a_new_pnt[3]);
                    let d0 = (param[0] - dp1 - a_new_pnt[0]).abs();
                    let d1 = (param[1] - dp2 - a_new_pnt[1]).abs();
                    let d2 = (param[2] - dp3 - a_new_pnt[2]).abs();
                    let d3 = (param[3] - dp4 - a_new_pnt[3]).abs();
                    if d0 < self.reso_u1
                        && d1 < self.reso_v1
                        && d2 < self.reso_u2
                        && d3 < self.reso_v2
                        && a_status != StatusDeflection::PasTropGrand
                    {
                        is_bad_point = true;
                        a_best_iso = ConstIsoparametric::from_index(a_best_iso.index() + 1);
                    }
                }
                if !is_bad_point {
                    break;
                }
                a_try_number += 1;
                if a_try_number > 4 {
                    break;
                }
            }

            if !self.inter.is_done() {
                // End of line, division.
                arrive = false;
                param = sv_param;
                self.repartir_ou_diviser(&mut deja_reparti, &mut choix_iso, &mut arrive);
                continue;
            }
            if self.inter.is_empty() {
                let (u1, v1, u2, v2) = self.previous_point.parameters();
                arrive = false;
                if u1 < ufirst1 || u1 > ulast1 {
                    arrive = true;
                }
                if u2 < ufirst2 || u2 > ulast2 {
                    arrive = true;
                }
                if v1 < vfirst1 || v1 > vlast1 {
                    arrive = true;
                }
                if v2 < vfirst2 || v2 > vlast2 {
                    arrive = true;
                }
                self.repartir_ou_diviser(&mut deja_reparti, &mut choix_iso, &mut arrive);
                level_of_empty_in_inter += 1;
                if level_of_empty_in_inter > 10 {
                    self.pasuv = self.pas_sav;
                }
                continue;
            }

            // A point has been found: test the deflection.
            if no_test_deflection {
                no_test_deflection = false;
            } else {
                level_of_empty_in_inter -= 1;
                if level_of_empty_in_inter <= 0 {
                    level_of_empty_in_inter = 0;
                    if level_of_iter_without_append < 10 {
                        a_status = self.test_deflection(choix_iso, a_status)?;
                    } else if a_status != StatusDeflection::StepTooSmall {
                        // Bug #0029682: halve the steps unless StepTooSmall would reset the counter.
                        for p in self.pasuv.iter_mut() {
                            *p *= 0.5;
                        }
                    }
                }
            }

            // Processing of the status.
            if level_of_point_confondu > 5 {
                a_status = StatusDeflection::ArretSurPoint;
                level_of_point_confondu = 0;
            }
            if a_status == StatusDeflection::OK {
                nb_pas_ok_conseq += 1;
                if nb_pas_ok_conseq >= 5 {
                    nb_pas_ok_conseq = 0;
                    loop {
                        let mut pastroppetit = true;
                        for i in 0..4 {
                            if self.pasuv[i] < self.pas_init[i] {
                                let mut t = (self.pas_init[i] - self.pasuv[i]) * 0.25;
                                if t > 0.1 * self.pas_init[i] {
                                    t = 0.1 * self.pasuv[i];
                                }
                                self.pasuv[i] += t;
                                pastroppetit = false;
                            }
                        }
                        if pastroppetit {
                            if self.pas_max < 0.1 {
                                self.pas_max *= 1.1;
                                for p in self.pas_init.iter_mut() {
                                    *p *= 1.1;
                                }
                            } else {
                                pastroppetit = false;
                            }
                        }
                        if !pastroppetit {
                            break;
                        }
                    }
                }
            } else {
                nb_pas_ok_conseq = 0;
            }

            // The switch on the status; every `break 'sw` that ends the walk sets `arrive` first.
            'sw: {
                let fall_to_ok = match a_status {
                    StatusDeflection::ArretSurPointPrecedent => {
                        arrive = false;
                        self.repartir_ou_diviser(&mut deja_reparti, &mut choix_iso, &mut arrive);
                        break 'sw;
                    }
                    StatusDeflection::PasTropGrand => {
                        param = sv_param;
                        if level_of_iter_without_append > 5 {
                            for i in 0..4 {
                                if self.pas_sav[i] > self.pas_init[i] {
                                    continue;
                                }
                                let a_delta = (self.pas_init[i] - self.pas_sav[i]) * 0.25;
                                if a_delta > epsilon(self.pas_init[i]) {
                                    self.pas_init[i] -= a_delta;
                                    if a_prev_status != StatusDeflection::StepTooSmall
                                        && self.line.nb_points() != a_prev_nb_points
                                    {
                                        level_of_iter_without_append = 0;
                                    }
                                    a_prev_nb_points = self.line.nb_points();
                                }
                            }
                        }
                        break 'sw;
                    }
                    StatusDeflection::PointConfondu => {
                        level_of_point_confondu += 1;
                        if level_of_point_confondu > 5 {
                            loop {
                                let mut pastroppetit = true;
                                for i in 0..4 {
                                    if self.pasuv[i] < self.pas_init[i] {
                                        self.pasuv[i] += (self.pas_init[i] - self.pasuv[i]) * 0.25;
                                        pastroppetit = false;
                                    }
                                }
                                if pastroppetit {
                                    if self.pas_max < 0.1 {
                                        self.pas_max *= 1.1;
                                        for p in self.pas_init.iter_mut() {
                                            *p *= 1.1;
                                        }
                                    } else {
                                        pastroppetit = false;
                                    }
                                }
                                if !pastroppetit {
                                    break;
                                }
                            }
                        }
                        break 'sw;
                    }
                    StatusDeflection::StepTooSmall => {
                        let mut has_step_been_increased = false;
                        for i in 0..4 {
                            let a_new_step = smin(1.5 * self.pasuv[i], self.pas_init[i]);
                            if a_new_step > self.pasuv[i] {
                                self.pasuv[i] = a_new_step;
                                has_step_been_increased = true;
                            }
                        }
                        if has_step_been_increased {
                            param = sv_param;
                            // Avoid cycling PasTropGrand -> smaller step -> StepTooSmall -> larger step -> ...
                            if a_prev_status != StatusDeflection::PasTropGrand
                                && self.line.nb_points() != a_prev_nb_points
                            {
                                level_of_iter_without_append = 0;
                            }
                            a_prev_nb_points = self.line.nb_points();
                            break 'sw;
                        }
                        true
                    }
                    StatusDeflection::OK | StatusDeflection::ArretSurPoint => true,
                };
                if !fall_to_ok {
                    break 'sw;
                }
                // Stop test: frame on Param(.).
                arrive = self.test_arret(deja_reparti, &mut param, &mut choix_iso)?;
                // JMB 30th December 1999: see grid CTO 909 A1, which loops forever without this.
                if !arrive && a_status == StatusDeflection::ArretSurPoint {
                    arrive = true;
                }
                if arrive {
                    nb_pas_ok_conseq = -10;
                }
                if !arrive {
                    // Param(.) is in the limits and does not end a closed line: check the current point.
                    let pointisvalid = {
                        let (u1, v1, u2, v2) = self.inter.point()?.parameters();
                        self.in_box(u1, v1, u2, v2)
                    };
                    if pointisvalid {
                        self.take_current_as_previous()?;
                        // Check on the previous point.
                        let (u1, v1, u2, v2) = self.previous_point.parameters();
                        if self.in_box(u1, v1, u2, v2) {
                            pl = *self.previous_point.value();
                            if b_test_first_point {
                                if pf.square_distance(&pl) < sq_dist_max {
                                    inc_key += 1;
                                    if inc_key == 5000 {
                                        return Ok(());
                                    } else {
                                        continue 'walk;
                                    }
                                } else {
                                    b_test_first_point = false;
                                }
                            } else if pf.square_distance(&pl) < sq_dist_max {
                                // Back near the start in 3D: the curve is closed (catches what the UV test of
                                // TestArret misses, e.g. near-tangent surfaces with shared edges).
                                self.close = true;
                                arrive = true;
                                let p1 = *self.line.value(1);
                                self.add_a_point(&p1);
                                level_of_iter_without_append = 0;
                                break 'sw;
                            }
                            let pp = self.previous_point;
                            self.add_a_point(&pp);
                            reject_index += 1;
                            if reject_index >= reject_index_max {
                                arrive = true;
                                break 'sw;
                            }
                            level_of_iter_without_append = 0;
                        }
                    }
                    if a_status == StatusDeflection::ArretSurPoint {
                        self.repartir_ou_diviser(&mut deja_reparti, &mut choix_iso, &mut arrive);
                    } else if self.line.nb_points() == 2 {
                        self.pas_sav = self.pasuv;
                        if a_prev_status == StatusDeflection::PasTropGrand && level_of_iter_without_append > 0 {
                            self.pas_init = self.pasuv;
                        }
                    }
                } else if self.close {
                    // The line is closed.
                    let p1 = *self.line.value(1);
                    self.add_a_point(&p1);
                    level_of_iter_without_append = 0;
                } else {
                    // Param was not in the limits (it was re-framed).
                    let b_prev_not_tangent = !self.previoustg || !self.inter.is_tangent()?;
                    let sauv_choix_iso = choix_iso;
                    choix_iso = self.inter.perform_iso(&param, &mut rsnld, choix_iso)?;
                    if !self.inter.is_empty() {
                        // Both bounds passed at once, or an intersection in a corner.
                        if self.test_arret(true, &mut param, &mut choix_iso)? {
                            nb_pas_ok_conseq = -10;
                            choix_iso = self.inter.perform_iso(&param, &mut rsnld, choix_iso)?;
                            if !self.inter.is_empty() {
                                self.take_current_as_previous()?;
                                pl = *self.previous_point.value();
                                if b_test_first_point {
                                    if pf.square_distance(&pl) < sq_dist_max {
                                        inc_key += 1;
                                        if inc_key == 5000 {
                                            return Ok(());
                                        } else {
                                            continue 'walk;
                                        }
                                    } else {
                                        b_test_first_point = false;
                                    }
                                }
                                let pp = self.previous_point;
                                self.add_a_point(&pp);
                                reject_index += 1;
                                if reject_index >= reject_index_max {
                                    arrive = true;
                                    break 'sw;
                                }
                                level_of_iter_without_append = 0;
                                self.repartir_ou_diviser(&mut deja_reparti, &mut choix_iso, &mut arrive);
                            } else {
                                // The framing failed: divide the step.
                                arrive = false;
                                self.repartir_ou_diviser(&mut deja_reparti, &mut choix_iso, &mut arrive);
                                no_test_deflection = true;
                                choix_iso = sauv_choix_iso;
                            }
                        } else {
                            // Save the last point, to revert to it if the current one is out of bounds.
                            let previous_point_save = self.previous_point;
                            let previoustg_save = self.previoustg;
                            let previousd_save = self.previousd;
                            let previousd1_save = self.previousd1;
                            let previousd2_save = self.previousd2;

                            self.previous_point = *self.inter.point()?;
                            self.previoustg = self.inter.is_tangent()?;
                            arrive = false;
                            if !self.previoustg {
                                self.previousd = self.inter.direction()?;
                                self.previousd1 = self.inter.direction_on_s1()?;
                                self.previousd2 = self.inter.direction_on_s2()?;
                            }
                            // Check on the previous point.
                            {
                                let (u1, v1, u2, v2) = self.previous_point.parameters();
                                let param_pnt_on_s1 = Pnt2d::new(param[0], param[1]);
                                let param_pnt_on_s2 = Pnt2d::new(param[2], param[3]);
                                param = [u1, v1, u2, v2];
                                let tol_2d = 1.0e-11;
                                let b_flag1 = u1 >= self.um1 - tol_2d
                                    && v1 >= self.vm1 - tol_2d
                                    && u1 <= self.uu1 + tol_2d
                                    && v1 <= self.vv1 + tol_2d;
                                let b_flag2 = u2 >= self.um2 - tol_2d
                                    && v2 >= self.vm2 - tol_2d
                                    && u2 <= self.uu2 + tol_2d
                                    && v2 <= self.vv2 + tol_2d;
                                if b_flag1 && b_flag2 {
                                    if self.line.nb_points() > 1 {
                                        let prevprev = *self.line.value(self.line.nb_points() - 1);
                                        let (pp_u1, pp_v1, pp_u2, pp_v2) = prevprev.parameters();
                                        let (p_u1, p_v1, p_u2, p_v2) = previous_point_save.parameters();
                                        let v1_on_s1 =
                                            Vec2d::from_points(&Pnt2d::new(pp_u1, pp_v1), &Pnt2d::new(p_u1, p_v1));
                                        let v2_on_s1 = Vec2d::from_points(&Pnt2d::new(p_u1, p_v1), &Pnt2d::new(u1, v1));
                                        let v1_on_s2 =
                                            Vec2d::from_points(&Pnt2d::new(pp_u2, pp_v2), &Pnt2d::new(p_u2, p_v2));
                                        let v2_on_s2 = Vec2d::from_points(&Pnt2d::new(p_u2, p_v2), &Pnt2d::new(u2, v2));
                                        let a_dot1 = v1_on_s1.dot(&v2_on_s1);
                                        let a_dot2 = v1_on_s2.dot(&v2_on_s2);
                                        if a_dot1 < 0.0 || a_dot2 < 0.0 {
                                            arrive = true;
                                            break 'sw;
                                        }
                                    }
                                    pl = *self.previous_point.value();
                                    if b_test_first_point {
                                        if pf.square_distance(&pl) < sq_dist_max {
                                            inc_key += 1;
                                            if inc_key == 5000 {
                                                return Ok(());
                                            } else {
                                                continue 'walk;
                                            }
                                        } else {
                                            b_test_first_point = false;
                                        }
                                    }
                                    // Avoid walking around the same point in a tangent zone near a border.
                                    if self.previoustg {
                                        // Three consecutive points: previousPointSave -> ParamPnt -> curPnt.
                                        let (prev_u1, prev_v1, prev_u2, prev_v2) = previous_point_save.parameters();
                                        let prev_pnt_on_s1 = Pnt2d::new(prev_u1, prev_v1);
                                        let prev_pnt_on_s2 = Pnt2d::new(prev_u2, prev_v2);
                                        let cur_pnt_on_s1 = Pnt2d::new(u1, v1);
                                        let cur_pnt_on_s2 = Pnt2d::new(u2, v2);
                                        let prev_to_param_on_s1 = Vec2d::from_points(&prev_pnt_on_s1, &param_pnt_on_s1);
                                        let prev_to_cur_on_s1 = Vec2d::from_points(&prev_pnt_on_s1, &cur_pnt_on_s1);
                                        let prev_to_param_on_s2 = Vec2d::from_points(&prev_pnt_on_s2, &param_pnt_on_s2);
                                        let prev_to_cur_on_s2 = Vec2d::from_points(&prev_pnt_on_s2, &cur_pnt_on_s2);
                                        let max_angle = 3.0 * PI / 4.0;
                                        let sq_m_par_s1 = prev_to_param_on_s1.square_magnitude();
                                        let sq_m_par_s2 = prev_to_param_on_s2.square_magnitude();
                                        let sq_m_cur_s1 = prev_to_cur_on_s1.square_magnitude();
                                        let sq_m_cur_s2 = prev_to_cur_on_s2.square_magnitude();
                                        let an_angle_s1 = if sq_m_cur_s1 < gp::resolution() {
                                            // Back to one of the previous points: stop.
                                            PI
                                        } else if sq_m_par_s1 < gp::resolution() {
                                            // Walking along the tangent zone: continue.
                                            0.0
                                        } else {
                                            prev_to_param_on_s1.angle(&prev_to_cur_on_s1)?.abs()
                                        };
                                        let an_angle_s2 = if sq_m_cur_s2 < gp::resolution() {
                                            PI
                                        } else if sq_m_par_s2 < gp::resolution() {
                                            0.0
                                        } else {
                                            prev_to_param_on_s2.angle(&prev_to_cur_on_s2)?.abs()
                                        };
                                        if an_angle_s1 > max_angle && an_angle_s2 > max_angle {
                                            arrive = true;
                                            break 'sw;
                                        }
                                        // Singularity: the derivative of the 3D curve along the chosen
                                        // directions vanishes on both surfaces (e.g. a sphere's pole walked
                                        // along dU), so going on leads nowhere.
                                        let a_dir_s1 = Vec2d::from_points(&prev_pnt_on_s1, &cur_pnt_on_s1);
                                        let a_dir_s2 = Vec2d::from_points(&prev_pnt_on_s2, &cur_pnt_on_s2);
                                        let r1 = eval::d1(caro1, cur_pnt_on_s1.x(), cur_pnt_on_s1.y())?;
                                        let r2 = eval::d1(caro2, cur_pnt_on_s2.x(), cur_pnt_on_s2.y())?;
                                        let (du_s1, dv_s1, du_s2, dv_s2) = (r1.d1u, r1.d1v, r2.d1u, r2.d1v);
                                        let a_f1x = du_s1.x() * a_dir_s1.x() + dv_s1.x() * a_dir_s1.y();
                                        let a_f1y = du_s1.y() * a_dir_s1.x() + dv_s1.y() * a_dir_s1.y();
                                        let a_f1z = du_s1.z() * a_dir_s1.x() + dv_s1.z() * a_dir_s1.y();
                                        let a_f2x = du_s2.x() * a_dir_s2.x() + dv_s2.x() * a_dir_s2.y();
                                        let a_f2y = du_s2.y() * a_dir_s2.x() + dv_s2.y() * a_dir_s2.y();
                                        let a_f2z = du_s2.z() * a_dir_s2.x() + dv_s2.z() * a_dir_s2.y();
                                        let a_f1 = a_f1x * a_f1x + a_f1y * a_f1y + a_f1z * a_f1z;
                                        let a_f2 = a_f2x * a_f2x + a_f2y * a_f2y + a_f2z * a_f2z;
                                        if a_f1 < gp::resolution() && a_f2 < gp::resolution() {
                                            arrive = true;
                                            break 'sw;
                                        }
                                    }
                                    let pp = self.previous_point;
                                    self.add_a_point(&pp);
                                    reject_index += 1;
                                    if reject_index >= reject_index_max {
                                        arrive = true;
                                        break 'sw;
                                    }
                                    level_of_iter_without_append = 0;
                                    arrive = true;
                                } else {
                                    // Revert to the last correctly computed point.
                                    self.previous_point = previous_point_save;
                                    self.previoustg = previoustg_save;
                                    self.previousd = previousd_save;
                                    self.previousd1 = previousd1_save;
                                    self.previousd2 = previousd2_save;
                                }
                            }

                            let mut was_extended = false;
                            if arrive && self.inter.is_tangent()? && b_prev_not_tangent {
                                if self.extend_line_in_common_zone(sauv_choix_iso, deja_reparti)? {
                                    was_extended = true;
                                    arrive = false;
                                    choix_iso = sauv_choix_iso;
                                }
                            }
                            self.repartir_ou_diviser(&mut deja_reparti, &mut choix_iso, &mut arrive);
                            if arrive
                                && self.inter.is_done()
                                && !self.inter.is_empty()
                                && self.inter.is_tangent()?
                                && b_prev_not_tangent
                                && !was_extended
                            {
                                if self.extend_line_in_common_zone(sauv_choix_iso, deja_reparti)? {
                                    arrive = false;
                                    choix_iso = sauv_choix_iso;
                                }
                            }
                        }
                    } else {
                        // The framing on the border failed: divide the step.
                        arrive = false;
                        no_test_deflection = true;
                        self.repartir_ou_diviser(&mut deja_reparti, &mut choix_iso, &mut arrive);
                    }
                }
            }
        }
        self.done = true;
        Ok(())
    }

    /// RepartirOuDiviser(DejaReparti, ChoixIso, Arrive): near a failure, restart in the other direction (if not
    /// done yet) when `arrive` or when the steps are at the resolution; otherwise halve the steps.
    pub fn repartir_ou_diviser(&mut self, deja_reparti: &mut bool, choix_iso: &mut ConstIsoparametric, arrive: &mut bool) {
        if *arrive {
            if !*deja_reparti {
                *arrive = false;
                self.restart_reversed(deja_reparti, choix_iso);
            }
        } else if self.pasuv[0] * 0.5 < self.reso_u1
            && self.pasuv[1] * 0.5 < self.reso_v1
            && self.pasuv[2] * 0.5 < self.reso_u2
            && self.pasuv[3] * 0.5 < self.reso_v2
        {
            if !self.previoustg {
                self.tglast = true;
            }
            if !*deja_reparti {
                self.restart_reversed(deja_reparti, choix_iso);
            } else {
                *arrive = true;
            }
        } else {
            for p in self.pasuv.iter_mut() {
                *p *= 0.5;
            }
        }
    }

    fn restart_reversed(&mut self, deja_reparti: &mut bool, choix_iso: &mut ConstIsoparametric) {
        *deja_reparti = true;
        self.previous_point = *self.line.value(1);
        self.previoustg = false;
        self.previousd1 = self.firstd1;
        self.previousd2 = self.firstd2;
        self.previousd = self.tgdir;
        self.my_tangent_idx = self.line.nb_points();
        self.tgdir.reverse();
        self.line.reverse();
        self.sens_cheminement = -1;
        self.tgfirst = self.tglast;
        self.tglast = false;
        *choix_iso = self.choix_iso_sav;
        let nn = self.line.nb_points();
        if nn > 2 {
            let (u1, v1, u2, v2) = self.line.value(nn).parameters();
            let (uu1, vv1, uu2, vv2) = self.line.value(nn - 1).parameters();
            self.pasuv[0] = (u1 - uu1).abs();
            self.pasuv[1] = (v1 - vv1).abs();
            self.pasuv[2] = (u2 - uu2).abs();
            self.pasuv[3] = (v2 - vv2).abs();
        }
    }

    /// TestDeflection(ChoixIso, theStatus): judges the step from the previous point to the current intersection
    /// point (tangency, inflexion, confused points, UV angles, deflection) and adapts the steps.
    pub fn test_deflection(
        &mut self,
        choix_iso: ConstIsoparametric,
        the_status: StatusDeflection,
    ) -> Result<StatusDeflection> {
        if self.line.nb_points() == 1 {
            self.static_blocage_sur_pas_trop_grand = 0;
            self.static_precedent_inflexion = 0;
        }
        let mut a_status = StatusDeflection::OK;
        let mut ratio: f64;
        let caro1 = self.caro1();
        let caro2 = self.caro2();
        let current_point = *self.inter.point()?;
        // Stop on point.
        if self.inter.is_tangent()? {
            return Ok(StatusDeflection::ArretSurPoint);
        }
        let tg_courante = self.inter.direction()?;
        let a_cos_between_tangent = tg_courante.dot(&self.previousd);

        // Risk of an inflexion point.
        if a_cos_between_tangent < 0.0 {
            for p in self.pasuv.iter_mut() {
                *p *= 0.5;
            }
            self.static_precedent_inflexion += 3;
            if self.pasuv[0] < self.reso_u1
                && self.pasuv[1] < self.reso_v1
                && self.pasuv[2] < self.reso_u2
                && self.pasuv[3] < self.reso_v2
            {
                return Ok(StatusDeflection::ArretSurPointPrecedent);
            } else {
                return Ok(StatusDeflection::PasTropGrand);
            }
        } else if self.static_precedent_inflexion > 0 {
            self.static_precedent_inflexion -= 1;
            return Ok(StatusDeflection::OK);
        }

        // Confused points.
        let a_sq_dist = self.previous_point.value().square_distance(current_point.value());
        if a_sq_dist < precision::square_confusion() {
            self.pas_init[0] = smax(self.pas_init[0], 5.0 * self.reso_u1);
            self.pas_init[1] = smax(self.pas_init[1], 5.0 * self.reso_v1);
            self.pas_init[2] = smax(self.pas_init[2], 5.0 * self.reso_u2);
            self.pas_init[3] = smax(self.pas_init[3], 5.0 * self.reso_v2);
            for i in 0..4 {
                self.pasuv[i] = smax(self.pasuv[i], smin(1.5 * self.pasuv[i], self.pas_init[i]));
            }
            // Local resolution (OCC26717).
            let ci = choix_iso.index();
            if (self.pasuv[ci] - self.pas_init[ci]).abs() <= precision::confusion() {
                let on1 = matches!(
                    choix_iso,
                    ConstIsoparametric::UIsoparametricOnCaro1 | ConstIsoparametric::VIsoparametricOnCaro1
                );
                let (cur_u, cur_v) =
                    if on1 { self.previous_point.parameters_on_s1() } else { self.previous_point.parameters_on_s2() };
                let cur_pnt = if on1 { eval::value(caro1, cur_u, cur_v)? } else { eval::value(caro2, cur_u, cur_v)? };
                let sens = self.sens_cheminement as f64;
                let offset_pnt = match choix_iso {
                    ConstIsoparametric::UIsoparametricOnCaro1 => {
                        eval::value(caro1, cur_u + sens * self.pasuv[0], cur_v)?
                    }
                    ConstIsoparametric::VIsoparametricOnCaro1 => {
                        eval::value(caro1, cur_u, cur_v + sens * self.pasuv[1])?
                    }
                    ConstIsoparametric::UIsoparametricOnCaro2 => {
                        eval::value(caro2, cur_u + sens * self.pasuv[2], cur_v)?
                    }
                    ConstIsoparametric::VIsoparametricOnCaro2 => {
                        eval::value(caro2, cur_u, cur_v + sens * self.pasuv[3])?
                    }
                };
                let ref_dist = cur_pnt.distance(&offset_pnt);
                let mut local_resol = 0.0;
                if ref_dist > gp::resolution() {
                    local_resol = self.pasuv[ci] * self.tolconf / ref_dist;
                }
                if self.pasuv[ci] < 2.0 * local_resol {
                    self.pasuv[ci] = 2.0 * local_resol;
                    self.pas_init[ci] = 2.0 * local_resol;
                }
            }
            a_status = StatusDeflection::PointConfondu;
        }

        let (up1, vp1, up2, vp2) = self.previous_point.parameters();
        let (uc1, vc1, uc2, vc2) = current_point.parameters();
        let du1 = uc1 - up1;
        let dv1 = vc1 - vp1;
        let du2 = uc2 - up2;
        let dv2 = vc2 - vp2;
        let abs_du1 = du1.abs();
        let abs_du2 = du2.abs();
        let abs_dv1 = dv1.abs();
        let abs_dv2 = dv2.abs();

        // Progress between the previous and the current point.
        if abs_du1 < self.reso_u1 && abs_dv1 < self.reso_v1 && abs_du2 < self.reso_u2 && abs_dv2 < self.reso_v2 {
            self.pasuv = [self.reso_u1, self.reso_v1, self.reso_u2, self.reso_v2];
            return Ok(StatusDeflection::ArretSurPointPrecedent);
        }

        let mut tol_area = 100.0;
        if self.reso_u1 < precision::p_confusion()
            || self.reso_v1 < precision::p_confusion()
            || self.reso_u2 < precision::p_confusion()
            || self.reso_v2 < precision::p_confusion()
        {
            tol_area *= 2.0;
        }
        let mut cosi1 = du1 * self.previousd1.x() + dv1 * self.previousd1.y();
        let mut cosi2 = du2 * self.previousd2.x() + dv2 * self.previousd2.y();
        let duv1 = du1 * du1 + dv1 * dv1;
        let duv2 = du2 * du2 + dv2 * dv2;
        let reso_uv1 = self.reso_u1 * self.reso_u1 + self.reso_v1 * self.reso_v1;
        let reso_uv2 = self.reso_u2 * self.reso_u2 + self.reso_v2 * self.reso_v2;
        let mut a_min_div2 = precision::confusion();
        a_min_div2 *= a_min_div2;
        let mut d1 = D_COEFF;
        if duv1 > a_min_div2 {
            d1 = (reso_uv1 / duv1).abs();
            d1 = smin(d1.sqrt() * tol_area, D_COEFF);
        }
        let tol_coeff1 = d1.exp();
        let mut d2 = D_COEFF;
        if duv2 > a_min_div2 {
            d2 = (reso_uv2 / duv2).abs();
            d2 = smin(d2.sqrt() * tol_area, D_COEFF);
        }
        let tol_coeff2 = d2.exp();
        let cos_ref1 = cos_ref_2d() / tol_coeff1;
        let cos_ref2 = cos_ref_2d() / tol_coeff2;

        // Not confused: stop at the previous point, angle too great in UV, change of side.
        if a_status != StatusDeflection::PointConfondu {
            if cosi1 * cosi1 < cos_ref1 * duv1 || cosi2 * cosi2 < cos_ref2 * duv2 {
                for p in self.pasuv.iter_mut() {
                    *p *= 0.5;
                }
                if self.pasuv[0] < self.reso_u1
                    && self.pasuv[1] < self.reso_v1
                    && self.pasuv[2] < self.reso_u2
                    && self.pasuv[3] < self.reso_v2
                {
                    return Ok(StatusDeflection::ArretSurPointPrecedent);
                } else {
                    for p in self.pasuv.iter_mut() {
                        *p *= 0.5;
                    }
                    return Ok(StatusDeflection::PasTropGrand);
                }
            }
            let tg2dcourante1 = self.inter.direction_on_s1()?;
            let tg2dcourante2 = self.inter.direction_on_s2()?;
            cosi1 = du1 * tg2dcourante1.x() + dv1 * tg2dcourante1.y();
            cosi2 = du2 * tg2dcourante2.x() + dv2 * tg2dcourante2.y();
            let ang1 = self.previousd1.angle(&tg2dcourante1).abs();
            let ang2 = self.previousd2.angle(&tg2dcourante2).abs();
            let ang_ref1 = ANG_REF_2D * tol_coeff1;
            let ang_ref2 = ANG_REF_2D * tol_coeff2;
            if cosi1 * cosi1 < cos_ref1 * duv1 || cosi2 * cosi2 < cos_ref2 * duv2 || ang1 > ang_ref1 || ang2 > ang_ref2 {
                for p in self.pasuv.iter_mut() {
                    *p *= 0.5;
                }
                if self.pasuv[0] < self.reso_u1
                    && self.pasuv[1] < self.reso_v1
                    && self.pasuv[2] < self.reso_u2
                    && self.pasuv[3] < self.reso_v2
                {
                    return Ok(StatusDeflection::ArretSurPoint);
                } else {
                    return Ok(StatusDeflection::PasTropGrand);
                }
            }
        }

        // Step too small / step too great, from the estimated deflection.
        let fleche_courante =
            ((self.previousd.xyz() - tg_courante.xyz()).square_modulus() * a_sq_dist).abs().sqrt() / 8.0;
        if fleche_courante <= self.fleche * 0.5 {
            // Current step too small.
            if fleche_courante > 1e-16 {
                ratio = 0.5 * (self.fleche / fleche_courante);
            } else {
                ratio = 10.0;
            }
            let pas_su1 = self.pasuv[0];
            let pas_sv1 = self.pasuv[1];
            let pas_su2 = self.pasuv[2];
            let pas_sv2 = self.pasuv[3];
            // Where a point at U + DeltaU was asked and one at U + Epsilon came back.
            if self.pasuv[0] < abs_du1 {
                self.pasuv[0] = abs_du1;
            }
            if self.pasuv[1] < abs_dv1 {
                self.pasuv[1] = abs_dv1;
            }
            if self.pasuv[2] < abs_du2 {
                self.pasuv[2] = abs_du2;
            }
            if self.pasuv[3] < abs_dv2 {
                self.pasuv[3] = abs_dv2;
            }
            if self.pasuv[0] < self.reso_u1 {
                self.pasuv[0] = self.reso_u1;
            }
            if self.pasuv[1] < self.reso_v1 {
                self.pasuv[1] = self.reso_v1;
            }
            if self.pasuv[2] < self.reso_u2 {
                self.pasuv[2] = self.reso_u2;
            }
            if self.pasuv[3] < self.reso_v2 {
                self.pasuv[3] = self.reso_v2;
            }
            let mut r = self.pas_init[0] / self.pasuv[0];
            let mut r1 = self.pas_init[1] / self.pasuv[1];
            if r1 < r {
                r = r1;
            }
            r1 = self.pas_init[2] / self.pasuv[2];
            if r1 < r {
                r = r1;
            }
            r1 = self.pas_init[3] / self.pasuv[3];
            if r1 < r {
                r = r1;
            }
            if ratio > r {
                ratio = r;
            }
            for i in 0..4 {
                self.pasuv[i] = smin(ratio * self.pasuv[i], self.pas_init[i]);
            }
            if self.pasuv[0] != pas_su1 || self.pasuv[2] != pas_su2 || self.pasuv[1] != pas_sv1 || self.pasuv[3] != pas_sv2 {
                self.static_blocage_sur_pas_trop_grand += 1;
                if self.static_blocage_sur_pas_trop_grand > 5 {
                    self.static_blocage_sur_pas_trop_grand = 0;
                    return Ok(StatusDeflection::PasTropGrand);
                }
            }
            if a_status == StatusDeflection::OK {
                self.static_blocage_sur_pas_trop_grand = 0;
            }
            return Ok(a_status);
        } else if fleche_courante > self.fleche {
            // Current step too great.
            ratio = self.fleche / fleche_courante;
            for p in self.pasuv.iter_mut() {
                *p *= ratio;
            }
            return Ok(StatusDeflection::PasTropGrand);
        } else {
            ratio = 0.75 * (self.fleche / fleche_courante);
        }

        if a_status != StatusDeflection::PointConfondu {
            // aCosBetweenTangent >= 0 here. Compare the deflection of the osculating arc through both points
            // with tolconf (and tolconf / 2) through sin(B/2) = 1 - 2 / (1 + (d / 2e)^2), B the tangents' angle.
            let an_inv_sq_abs_arc_defl_max = 0.25 * a_sq_dist / (self.tolconf * self.tolconf);
            let a_sin_b2_max = 1.0 - 2.0 / (1.0 + an_inv_sq_abs_arc_defl_max);
            if a_sin_b2_max >= 0.0 && (a_cos_between_tangent <= 2.0 * a_sin_b2_max * a_sin_b2_max - 1.0) {
                // The real deflection is >= tolconf.
                a_status = StatusDeflection::PasTropGrand;
            } else {
                // The real deflection is < tolconf.
                let an_inv_sq_abs_arc_defl_min = 4.0 * an_inv_sq_abs_arc_defl_max;
                let a_sin_b2_min = 1.0 - 2.0 / (1.0 + an_inv_sq_abs_arc_defl_min);
                if the_status != StatusDeflection::PasTropGrand
                    && (a_sin_b2_min < 0.0 || a_cos_between_tangent >= 2.0 * a_sin_b2_min * a_sin_b2_min - 1.0)
                {
                    // The real deflection is < tolconf / 2.
                    a_status = StatusDeflection::StepTooSmall;
                }
            }
            if a_status == StatusDeflection::PasTropGrand {
                for p in self.pasuv.iter_mut() {
                    *p *= 0.5;
                }
                return Ok(a_status);
            }
            if a_status == StatusDeflection::StepTooSmall {
                self.pasuv[0] = smax(self.pasuv[0], abs_du1);
                self.pasuv[1] = smax(self.pasuv[1], abs_dv1);
                self.pasuv[2] = smax(self.pasuv[2], abs_du2);
                self.pasuv[3] = smax(self.pasuv[3], abs_dv2);
                self.pas_init[0] = smax(self.pas_init[0], abs_du1);
                self.pas_init[1] = smax(self.pas_init[1], abs_dv1);
                self.pas_init[2] = smax(self.pas_init[2], abs_du2);
                self.pas_init[3] = smax(self.pas_init[3], abs_dv2);
                return Ok(a_status);
            }
        }

        let abs_d = [abs_du1, abs_dv1, abs_du2, abs_dv2];
        for i in 0..4 {
            self.pasuv[i] = smax(self.my_step_min[i], smin(smin(ratio * abs_d[i], self.pasuv[i]), self.pas_init[i]));
        }
        if a_status == StatusDeflection::OK {
            self.static_blocage_sur_pas_trop_grand = 0;
        }
        Ok(a_status)
    }

    /// TestArret(DejaReparti, Param, ChoixIso): true when the point leaves a surface's natural domain (then
    /// `param` is re-framed on the bound and `choix_iso` is the best iso to cross it) or, before any restart,
    /// when the line closes on its first point in both parameter planes.
    pub fn test_arret(
        &mut self,
        deja_reparti: bool,
        param: &mut [f64; 4],
        choix_iso: &mut ConstIsoparametric,
    ) -> Result<bool> {
        let epsuv = [self.reso_u1, self.reso_v1, self.reso_u2, self.reso_v2];
        let (a, b, c, d) = self.previous_point.parameters();
        let uvp = [a, b, c, d];
        let (a, b, c, d) = self.inter.point()?.parameters();
        let sol_param = [a, b, c, d];
        let mut trouve = false;
        let uvd = [self.um1, self.vm1, self.um2, self.vm2];
        let uvf = [self.uu1, self.vv1, self.uu2, self.vv2];
        let mut duv = [0.0f64; 4];
        let mut par_c = [0.0f64; 4];
        for im1 in 0..4usize {
            // k is the other parameter of the same surface (0-based here; OCCT's k - 1).
            let k = [1usize, 0, 3, 2][im1];
            if param[im1] < uvd[im1] - epsuv[im1] || sol_param[im1] < uvd[im1] - epsuv[im1] {
                // Current ----- Bound Inf ----- Previous
                trouve = true;
                let dpc = uvp[im1] - param[im1];
                let dpb = uvp[im1] - uvd[im1];
                par_c[im1] = uvd[im1];
                let dv = param[k] - uvp[k];
                let dv2 = dv * dv;
                if dv2 > precision::REAL_EPSILON {
                    duv[im1] = dpc * dpb + dv2;
                    duv[im1] = duv[im1] * duv[im1] / (dpc * dpc + dv2) / (dpb * dpb + dv2);
                } else {
                    duv[im1] = -1.0;
                }
            } else if param[im1] > uvf[im1] + epsuv[im1] || sol_param[im1] > uvf[im1] + epsuv[im1] {
                // Previous ----- Bound Sup ----- Current
                trouve = true;
                let dpc = param[im1] - uvp[im1];
                let dpb = uvf[im1] - uvp[im1];
                par_c[im1] = uvf[im1];
                let dv = param[k] - uvp[k];
                let dv2 = dv * dv;
                if dv2 > precision::REAL_EPSILON {
                    duv[im1] = dpc * dpb + dv2;
                    duv[im1] = duv[im1] * duv[im1] / (dpc * dpc + dv2) / (dpb * dpb + dv2);
                } else {
                    duv[im1] = -1.0;
                }
            } else {
                duv[im1] = -1.0;
                par_c[im1] = param[im1];
            }
        }
        if trouve {
            // One of u1, v1, u2, v2 is out of the natural limits: re-frame and find the best direction.
            let mut ddv = -1.0;
            let mut k: i32 = -1;
            for i in 0..4 {
                param[i] = par_c[i];
                if duv[i] > ddv {
                    ddv = duv[i];
                    k = i as i32;
                }
            }
            if k != -1 {
                *choix_iso = choix_ref(k as usize);
            } else if par_c[0] <= uvd[0] + epsuv[0] || par_c[0] >= uvf[0] - epsuv[0] {
                *choix_iso = ConstIsoparametric::UIsoparametricOnCaro1;
            } else if par_c[1] <= uvd[1] + epsuv[1] || par_c[1] >= uvf[1] - epsuv[1] {
                *choix_iso = ConstIsoparametric::VIsoparametricOnCaro1;
            } else if par_c[2] <= uvd[2] + epsuv[2] || par_c[2] >= uvf[2] - epsuv[2] {
                *choix_iso = ConstIsoparametric::UIsoparametricOnCaro2;
            } else if par_c[3] <= uvd[3] + epsuv[3] || par_c[3] >= uvf[3] - epsuv[3] {
                *choix_iso = ConstIsoparametric::VIsoparametricOnCaro2;
            }
            self.close = false;
            Ok(true)
        } else if !deja_reparti {
            // Is the line closed?
            let p1 = *self.line.value(1);
            let cur = *self.inter.point()?;
            let p1uv_s1 = p1.value_on_surface(true);
            let prevuv_s1 = self.previous_point.value_on_surface(true);
            let inter_uv_s1 = cur.value_on_surface(true);
            let close2d_s1 = (p1uv_s1.0 - prevuv_s1.0).dot(p1uv_s1.0 - inter_uv_s1.0) < 0.0;
            let p1uv_s2 = p1.value_on_surface(false);
            let prevuv_s2 = self.previous_point.value_on_surface(false);
            let inter_uv_s2 = cur.value_on_surface(false);
            let close2d_s2 = (p1uv_s2.0 - prevuv_s2.0).dot(p1uv_s2.0 - inter_uv_s2.0) < 0.0;
            self.close = close2d_s1 && close2d_s2;
            Ok(self.close)
        } else {
            Ok(false)
        }
    }

    /// AddAPoint(thePOn2S)
    #[inline]
    pub fn add_a_point(&mut self, p: &PntOn2S) {
        self.line.add(p);
        self.my_tangent_idx = self.my_tangent_idx.max(1);
    }

    /// RemoveAPoint(theIndex)
    pub fn remove_a_point(&mut self, index: i32) {
        let idx = index.min(self.line.nb_points());
        if idx < 1 {
            return;
        }
        if idx <= self.my_tangent_idx {
            self.my_tangent_idx -= 1;
            if self.my_tangent_idx < 1 {
                self.my_tangent_idx = 1;
            }
        }
        self.line.remove_point(idx);
    }

    /// MaxStep(theIndex), 0..=3.
    pub fn max_step(&self, index: usize) -> Result<f64> {
        if index > 3 {
            return Err(Error::OutOfRange("IntWalk_PWalking::MaxStep() - index is out of range"));
        }
        Ok(self.pas_init[index])
    }

    /// IsDone()
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }

    fn check_done(&self) -> Result<()> {
        if !self.done {
            return Err(Error::NotDone("IntWalk_PWalking"));
        }
        Ok(())
    }

    /// NbPoints()
    pub fn nb_points(&self) -> Result<i32> {
        self.check_done()?;
        Ok(self.line.nb_points())
    }

    /// Value(Index), 1-based.
    pub fn value(&self, index: i32) -> Result<&PntOn2S> {
        self.check_done()?;
        Ok(self.line.value(index))
    }

    /// Line()
    pub fn line(&self) -> Result<&LineOn2S> {
        self.check_done()?;
        Ok(&self.line)
    }

    /// The line without the IsDone check (e.g. to inspect a walk that returned early).
    pub fn line_unchecked(&self) -> &LineOn2S {
        &self.line
    }

    /// TangentAtFirst()
    pub fn tangent_at_first(&self) -> Result<bool> {
        self.check_done()?;
        Ok(self.tgfirst)
    }

    /// TangentAtLast()
    pub fn tangent_at_last(&self) -> Result<bool> {
        self.check_done()?;
        Ok(self.tglast)
    }

    /// IsClosed()
    pub fn is_closed(&self) -> Result<bool> {
        self.check_done()?;
        Ok(self.close)
    }

    /// TangentAtLine(Index): (the tangent, its point index).
    pub fn tangent_at_line(&self) -> Result<(Dir, i32)> {
        self.check_done()?;
        Ok((self.tgdir, self.my_tangent_idx))
    }

    /// The intersector (IntWalk_TheInt2S) the walk uses.
    pub fn intersector(&self) -> &Int2S<'a> {
        &self.inter
    }
}
