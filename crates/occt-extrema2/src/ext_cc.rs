//! Extrema_ExtCC (3D): extrema between two curves. A line against a conic and two coplanar circles go to
//! Extrema_ExtElC, everything else to Extrema_ECC ([`GenExtCC`]); the results are then filtered to the parameter
//! ranges (PrepareResults) and parallel cases resolved (PrepareParallelResult). Also GeomAPI_ExtremaCurveCurve.

use occt_bnd::BndRange;
use occt_extrema::curve_tool::tool_is_periodic;
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_extrema::{ExtPElC, POnCurv};
use occt_geom::{CurveType, GeomAdaptorCurve, HCurve};
use occt_gp::{elclib, precision, Pnt};
use std::f64::consts::PI;

use crate::curve::Curve3;
use crate::ext_elc::ExtElC;
use crate::gen_ext_cc::{GenExtCC, StdMinMax};
use crate::{Error, Result};

const REAL_EPSILON: f64 = f64::EPSILON;

/// Extrema_ExtCC
pub struct ExtCC<'a, C1: Curve3 + ?Sized, C2: Curve3 + ?Sized> {
    c1: &'a C1,
    c2: &'a C2,
    inf: [f64; 2],
    sup: [f64; 2],
    tol: [f64; 2],
    is_find_single_solution: bool,
    done: bool,
    parallel: bool,
    sq: Vec<f64>,
    points: Vec<(POnCurv, POnCurv)>,
    dist: [f64; 4],
    p1f: Pnt,
    p1l: Pnt,
    p2f: Pnt,
    p2l: Pnt,
    /// See [`GenExtCC::extra_tol_searches`].
    pub extra_tol_searches: u32,
}

impl<'a, C1: Curve3 + ?Sized, C2: Curve3 + ?Sized> ExtCC<'a, C1, C2> {
    /// Extrema_ExtCC(C1, C2, U1, U2, V1, V2, TolC1, TolC2) without the Perform.
    pub fn initialized(c1: &'a C1, c2: &'a C2, u1: f64, u2: f64, v1: f64, v2: f64, tol1: f64, tol2: f64) -> Self {
        ExtCC {
            c1,
            c2,
            inf: [u1, v1],
            sup: [u2, v2],
            tol: [tol1, tol2],
            is_find_single_solution: false,
            done: false,
            parallel: false,
            sq: Vec::new(),
            points: Vec::new(),
            dist: [-f64::MAX; 4],
            p1f: Pnt::default(),
            p1l: Pnt::default(),
            p2f: Pnt::default(),
            p2l: Pnt::default(),
            extra_tol_searches: 0,
        }
    }
    /// Extrema_ExtCC(C1, C2, U1, U2, V1, V2, TolC1, TolC2)
    pub fn with_ranges(c1: &'a C1, c2: &'a C2, u1: f64, u2: f64, v1: f64, v2: f64, tol1: f64, tol2: f64) -> Result<Self> {
        let mut e = Self::initialized(c1, c2, u1, u2, v1, v2, tol1, tol2);
        e.perform()?;
        Ok(e)
    }
    /// Extrema_ExtCC(C1, C2, TolC1, TolC2)
    pub fn new(c1: &'a C1, c2: &'a C2, tol1: f64, tol2: f64) -> Result<Self> {
        Self::with_ranges(
            c1,
            c2,
            c1.first_parameter(),
            c1.last_parameter(),
            c2.first_parameter(),
            c2.last_parameter(),
            tol1,
            tol2,
        )
    }
    pub fn set_single_solution_flag(&mut self, f: bool) {
        self.is_find_single_solution = f;
    }

    pub fn perform(&mut self) -> Result<()> {
        let (c1, c2) = (self.c1, self.c2);
        let mut ecc = GenExtCC::new(c1, c2, self.inf[0], self.sup[0], self.inf[1], self.sup[1]);
        let tol = self.tol[0].min_std(self.tol[1]);
        ecc.set_tolerance(tol);
        ecc.set_single_solution_flag(self.is_find_single_solution);
        self.done = false;
        self.points.clear();
        self.sq.clear();
        self.parallel = false;
        let t1 = c1.get_type();
        let t2 = c2.get_type();
        let (u11, u12, u21, u22) = (self.inf[0], self.sup[0], self.inf[1], self.sup[1]);
        if !precision::is_infinite(u11) {
            self.p1f = c1.value(u11)?;
        }
        if !precision::is_infinite(u12) {
            self.p1l = c1.value(u12)?;
        }
        if !precision::is_infinite(u21) {
            self.p2f = c2.value(u21)?;
        }
        if !precision::is_infinite(u22) {
            self.p2l = c2.value(u22)?;
        }
        let inf = precision::is_infinite;
        self.dist[0] = if inf(u11) || inf(u21) { f64::MAX } else { self.p1f.square_distance(&self.p2f) };
        self.dist[1] = if inf(u11) || inf(u22) { f64::MAX } else { self.p1f.square_distance(&self.p2l) };
        self.dist[2] = if inf(u12) || inf(u21) { f64::MAX } else { self.p1l.square_distance(&self.p2f) };
        self.dist[3] = if inf(u12) || inf(u22) { f64::MAX } else { self.p1l.square_distance(&self.p2l) };

        let parab = CurveType::Parabola as i32;
        if (t1 == CurveType::Line && t2 as i32 <= parab) || (t2 == CurveType::Line && t1 as i32 <= parab) {
            let inverse = t1 as i32 > t2 as i32;
            let (lin, other_t) = if inverse { (c2.line()?, t1) } else { (c1.line()?, t2) };
            let alg = match other_t {
                CurveType::Line => ExtElC::lin_lin(&lin, &if inverse { c1.line()? } else { c2.line()? }),
                CurveType::Circle => ExtElC::lin_circ(&lin, &if inverse { c1.circle()? } else { c2.circle()? })?,
                CurveType::Ellipse => ExtElC::lin_elips(&lin, &if inverse { c1.ellipse()? } else { c2.ellipse()? })?,
                CurveType::Hyperbola => {
                    ExtElC::lin_hypr(&lin, &if inverse { c1.hyperbola()? } else { c2.hyperbola()? })?
                }
                _ => ExtElC::lin_parab(&lin, &if inverse { c1.parabola()? } else { c2.parabola()? })?,
            };
            self.prepare_results_elc(&alg, inverse, u11, u12, u21, u22)?;
        } else if t1 == CurveType::Circle && t2 == CurveType::Circle {
            let alg = ExtElC::circ_circ(&c1.circle()?, &c2.circle()?)?;
            if alg.done {
                self.prepare_results_elc(&alg, false, u11, u12, u21, u22)?;
            } else {
                ecc.perform()?;
                self.extra_tol_searches = ecc.extra_tol_searches;
                self.prepare_results_ecc(&ecc, u11, u12, u21, u22)?;
            }
        } else {
            ecc.perform()?;
            self.extra_tol_searches = ecc.extra_tol_searches;
            self.prepare_results_ecc(&ecc, u11, u12, u21, u22)?;
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCC::IsParallel"));
        }
        Ok(self.parallel)
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCC::NbExt"));
        }
        Ok(self.sq.len() as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtCC::SquareDistance"));
        }
        Ok(self.sq[(n - 1) as usize])
    }
    /// Points(N, P1, P2). In a parallel case the solution may have no points (OCCT then reads past its
    /// sequence and throws): `Err(OutOfRange)`.
    pub fn points(&self, n: i32) -> Result<(POnCurv, POnCurv)> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtCC::Points"));
        }
        self.points.get((n - 1) as usize).copied().ok_or(Error::OutOfRange("Extrema_ExtCC::Points"))
    }
    /// TrimmedSquareDistances: (dist11, dist12, dist21, dist22) and (P11, P12, P21, P22).
    pub fn trimmed_square_distances(&self) -> ([f64; 4], [Pnt; 4]) {
        (self.dist, [self.p1f, self.p1l, self.p2f, self.p2l])
    }

    fn clear_solutions(&mut self) {
        self.sq.clear();
        self.points.clear();
    }

    fn end_points(&self, imin: usize) -> (POnCurv, POnCurv) {
        match imin {
            0 => (POnCurv::new(self.inf[0], self.p1f), POnCurv::new(self.inf[1], self.p2f)),
            1 => (POnCurv::new(self.inf[0], self.p1f), POnCurv::new(self.sup[1], self.p2l)),
            2 => (POnCurv::new(self.sup[0], self.p1l), POnCurv::new(self.inf[1], self.p2f)),
            _ => (POnCurv::new(self.sup[0], self.p1l), POnCurv::new(self.sup[1], self.p2l)),
        }
    }

    fn min_end_dist(&self) -> (f64, usize) {
        let mut dmin = self.dist[0];
        let mut imin = 0;
        for i in 1..4 {
            if dmin > self.dist[i] {
                dmin = self.dist[i];
                imin = i;
            }
        }
        (dmin, imin)
    }

    fn prepare_parallel_result(&mut self, ut11: f64, ut12: f64, ut21: f64, ut22: f64, sq_dist: f64) -> Result<()> {
        if !self.parallel {
            return Ok(());
        }
        let (c1, c2) = (self.c1, self.c2);
        let t1 = c1.get_type();
        let t2 = c2.get_type();
        let lc = |t: CurveType| t == CurveType::Line || t == CurveType::Circle;
        if !lc(t1) || !lc(t2) {
            self.sq.push(sq_dist);
            self.done = true;
            self.parallel = true;
            return Ok(());
        }
        if t1 != t2 {
            let reversed = t1 != CurveType::Circle;
            let ponc = if !reversed { c1.value(ut11)? } else { c2.value(ut21)? };
            let l = if !reversed { c2.line()? } else { c1.line()? };
            let mut e = ExtPElC::new();
            if !reversed {
                e.perform_lin(&ponc, &l, precision::confusion(), ut21, ut22);
            } else {
                e.perform_lin(&ponc, &l, precision::confusion(), ut11, ut12);
            }
            if e.is_done() {
                self.sq.push(sq_dist);
            } else {
                self.parallel = false;
            }
            return Ok(());
        }
        if t1 == CurveType::Line {
            let first_inf = precision::is_infinite(ut11) && precision::is_infinite(ut12);
            let last_inf = precision::is_infinite(ut21) && precision::is_infinite(ut22);
            if first_inf || last_inf {
                self.sq.push(sq_dist);
                return Ok(());
            }
            self.parallel = false;
            let lin1 = c1.line()?;
            let lin2 = c2.line()?;
            let opposite = lin1.direction().dot(lin2.direction()) < 0.0;
            let mut range2 = BndRange::new(ut21, ut22).map_err(|_| Error::Construction("Bnd_Range"))?;
            let mut proj = BndRange::default();
            if precision::is_infinite(ut11) {
                proj.add(if opposite { precision::infinite() } else { -precision::infinite() });
            } else {
                proj.add(elclib::parameter_lin(&lin2, &elclib::value_lin(ut11, &lin1)));
            }
            if precision::is_infinite(ut12) {
                proj.add(if opposite { -precision::infinite() } else { precision::infinite() });
            } else {
                proj.add(elclib::parameter_lin(&lin2, &elclib::value_lin(ut12, &lin1)));
            }
            range2.common(&proj);
            if range2.delta() > precision::confusion() {
                self.clear_solutions();
                self.sq.push(sq_dist);
                self.parallel = true;
            } else if !range2.is_void() {
                self.clear_solutions();
                let (a, b) = range2.get_bounds().expect("non-void range");
                let par2 = 0.5 * (a + b);
                let p = elclib::value_lin(par2, &lin2);
                let pp2 = POnCurv::new(par2, p);
                let par1 = elclib::parameter_lin(&lin1, &p);
                let p1 = elclib::value_lin(par1, &lin1);
                self.points.push((POnCurv::new(par1, p1), pp2));
                self.sq.push(sq_dist);
            } else {
                let (dmin, imin) = self.min_end_dist();
                let pts = self.end_points(imin);
                self.clear_solutions();
                self.points.push(pts);
                self.sq.push(dmin);
            }
            return Ok(());
        }
        // Two circles.
        self.parallel = false;
        let work_circ = c2.circle()?;
        let period = PI + PI;
        let p12 = c1.value(ut12)?;
        let (p11, vtg1) = c1.d1(ut11)?;
        let range = BndRange::new(ut21, ut22).map_err(|_| Error::Construction("Bnd_Range"))?;
        let mut proj_rng1 = BndRange::default();
        let prec = occt_math::epsilon(c1.circle()?.radius()).max_std(occt_math::epsilon(c2.circle()?.radius()));
        let par1 = elclib::in_period(elclib::parameter_circ(&work_circ, &p11), ut21, ut21 + period);
        let vtg2 = c2.dn(par1, 1)?;
        let opposite = vtg1.dot(&vtg2) < 0.0;
        let mut par2 = elclib::in_period(elclib::parameter_circ(&work_circ, &p12), ut21, ut21 + period);
        if opposite {
            if range.delta() > precision::angular() && (par1 - par2) < precision::angular() {
                par2 -= period;
            }
        } else if range.delta() > precision::angular() && (par2 - par1) < precision::angular() {
            par2 += period;
        }
        let mut min_sq = f64::MAX;
        if opposite && par1 <= ut21 + precision::p_confusion() {
            proj_rng1.add(par1);
            proj_rng1.add(par2);
        } else {
            proj_rng1.add(par1 - period);
            proj_rng1.add(par2 - period);
        }
        let circ1 = c1.circle()?;
        for _ in 0..3 {
            let mut rng = proj_rng1;
            rng.common(&range);
            if rng.delta() > precision::confusion() {
                let par = rng.get_intermediate_point(0.5).expect("non-void");
                let pc2 = elclib::value_circ(par, &work_circ);
                let mut e = ExtPElC::new();
                e.perform_circ(&pc2, &circ1, precision::confusion(), ut11, ut12)?;
                let n = e.nb_ext()?;
                if n < 1 {
                    continue;
                }
                let mut min_sqd = e.square_distance(1)?;
                for k in 2..=n {
                    min_sqd = min_sqd.min_std(e.square_distance(k)?);
                }
                if min_sqd <= min_sq + (1. + min_sqd) * prec {
                    self.clear_solutions();
                    self.sq.push(min_sqd);
                    self.parallel = true;
                    let delta = min_sqd - sq_dist;
                    let sqd = min_sqd.max_std(sq_dist);
                    if delta * delta < 4.0 * sqd * precision::square_confusion() {
                        break;
                    }
                }
            } else if !rng.is_void() {
                let par = rng.get_intermediate_point(0.5).expect("non-void");
                let pc2 = elclib::value_circ(par, &work_circ);
                let pp2 = POnCurv::new(par, pc2);
                let mut e = ExtPElC::new();
                e.perform_circ(&pc2, &circ1, precision::confusion(), ut11, ut12)?;
                let mut found = !self.parallel;
                if !found {
                    for k in 1..=e.nb_ext()? {
                        if e.square_distance(k)? < min_sq {
                            found = true;
                            break;
                        }
                    }
                }
                if found {
                    self.clear_solutions();
                    self.parallel = false;
                    for k in 1..=e.nb_ext()? {
                        self.points.push((e.point(k)?, pp2));
                        self.sq.push(e.square_distance(k)?);
                        min_sq = min_sq.min_std(e.square_distance(k)?);
                    }
                }
            } else {
                self.parallel = false;
                let (dmin, imin) = self.min_end_dist();
                if dmin <= min_sq + (1. + dmin) * prec {
                    let pts = self.end_points(imin);
                    self.clear_solutions();
                    self.points.push(pts);
                    self.sq.push(dmin);
                    min_sq = min_sq.min_std(dmin);
                }
            }
            proj_rng1.shift(PI);
        }
        Ok(())
    }

    fn filter_push(
        &mut self,
        mut u: f64,
        mut u2: f64,
        sq: &dyn Fn() -> Result<f64>,
        p1: Pnt,
        p2: Pnt,
        ranges: [f64; 4],
    ) -> Result<()> {
        let [ut11, ut12, ut21, ut22] = ranges;
        if tool_is_periodic(self.c1)? {
            u = elclib::in_period(u, ut11, ut11 + self.c1.period()?);
        }
        if tool_is_periodic(self.c2)? {
            u2 = elclib::in_period(u2, ut21, ut21 + self.c2.period()?);
        }
        if u >= ut11 - REAL_EPSILON && u <= ut12 + REAL_EPSILON && u2 >= ut21 - REAL_EPSILON && u2 <= ut22 + REAL_EPSILON
        {
            self.sq.push(sq()?);
            self.points.push((POnCurv::new(u, p1), POnCurv::new(u2, p2)));
        }
        Ok(())
    }

    fn prepare_results_elc(&mut self, alg: &ExtElC, inverse: bool, ut11: f64, ut12: f64, ut21: f64, ut22: f64) -> Result<()> {
        self.done = alg.done;
        if !self.done {
            return Ok(());
        }
        self.parallel = alg.parallel;
        if self.parallel {
            return self.prepare_parallel_result(ut11, ut12, ut21, ut22, alg.par_sq);
        }
        for (k, (a, b)) in alg.pts.iter().enumerate() {
            // (P1, P2) are (line, other); inverse stores them as (other, line).
            let (u, u2, p1, p2) = if !inverse {
                (a.parameter(), b.parameter(), a.value(), b.value())
            } else {
                (b.parameter(), a.parameter(), b.value(), a.value())
            };
            let v = alg.sq[k];
            self.filter_push(u, u2, &|| Ok(v), p1, p2, [ut11, ut12, ut21, ut22])?;
        }
        Ok(())
    }

    fn prepare_results_ecc(&mut self, alg: &GenExtCC<'_, C1, C2>, ut11: f64, ut12: f64, ut21: f64, ut22: f64) -> Result<()> {
        self.done = alg.is_done();
        if !self.done {
            return Ok(());
        }
        self.parallel = alg.is_parallel()?;
        if self.parallel {
            return self.prepare_parallel_result(ut11, ut12, ut21, ut22, alg.square_distance(1)?);
        }
        for i in 1..=alg.nb_ext()? {
            let (a, b) = alg.points(i)?;
            // SquareDistance evaluates both curves: only for the solutions kept, as OCCT does.
            self.filter_push(a.parameter(), b.parameter(), &|| alg.square_distance(i), a.value(), b.value(), [ut11, ut12, ut21, ut22])?;
        }
        Ok(())
    }
}

/// GeomAPI_ExtremaCurveCurve
pub struct ExtremaCurveCurve {
    c1: HCurve,
    c2: HCurve,
    a1: GeomAdaptorCurve,
    a2: GeomAdaptorCurve,
    done: bool,
    ext_done: bool,
    index: i32,
    parallel: bool,
    sq: Vec<f64>,
    points: Vec<(POnCurv, POnCurv)>,
    dist: [f64; 4],
    ends: [Pnt; 4],
    total: Option<(bool, f64, [Pnt; 2], [f64; 2])>,
}

impl ExtremaCurveCurve {
    /// GeomAPI_ExtremaCurveCurve(C1, C2)
    pub fn new(c1: &HCurve, c2: &HCurve) -> Result<Self> {
        let a1 = GeomAdaptorCurve::new(c1)?;
        let a2 = GeomAdaptorCurve::new(c2)?;
        let (u1, u2, v1, v2) = (a1.first_parameter(), a1.last_parameter(), a2.first_parameter(), a2.last_parameter());
        Self::run(c1, c2, a1, a2, u1, u2, v1, v2)
    }
    /// GeomAPI_ExtremaCurveCurve(C1, C2, U1min, U1max, U2min, U2max)
    pub fn with_ranges(c1: &HCurve, c2: &HCurve, u1min: f64, u1max: f64, u2min: f64, u2max: f64) -> Result<Self> {
        let a1 = GeomAdaptorCurve::new(c1)?;
        let a2 = GeomAdaptorCurve::new(c2)?;
        Self::run(c1, c2, a1, a2, u1min, u1max, u2min, u2max)
    }

    fn run(
        c1: &HCurve,
        c2: &HCurve,
        a1: GeomAdaptorCurve,
        a2: GeomAdaptorCurve,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
    ) -> Result<Self> {
        let tol = precision::p_confusion();
        let (done, sq, points, parallel, dist, ends) = {
            let e = ExtCC::with_ranges(&a1, &a2, u1, u2, v1, v2, tol, tol)?;
            let (d, p) = e.trimmed_square_distances();
            let parallel = if e.is_done() { e.is_parallel()? } else { false };
            (e.is_done(), e.sq.clone(), e.points.clone(), parallel, d, p)
        };
        let mut r = ExtremaCurveCurve {
            c1: c1.clone(),
            c2: c2.clone(),
            a1,
            a2,
            done: done && !sq.is_empty(),
            ext_done: done,
            index: 0,
            parallel,
            sq,
            points,
            dist,
            ends,
            total: None,
        };
        if r.done {
            let mut dmin = r.sq[0];
            r.index = 1;
            for i in 2..=r.sq.len() {
                if r.sq[i - 1] < dmin {
                    dmin = r.sq[i - 1];
                    r.index = i as i32;
                }
            }
        }
        Ok(r)
    }

    /// Extrema().IsParallel() (false when Extrema_ExtCC is not done, where OCCT throws).
    pub fn is_parallel(&self) -> bool {
        self.parallel
    }
    /// Extrema().IsDone()
    pub fn is_ext_done(&self) -> bool {
        self.ext_done
    }
    pub fn nb_extrema(&self) -> i32 {
        if self.done {
            self.sq.len() as i32
        } else {
            0
        }
    }
    fn pair(&self, i: i32) -> Result<(POnCurv, POnCurv)> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("GeomAPI_ExtremaCurveCurve"));
        }
        self.points.get((i - 1) as usize).copied().ok_or(Error::OutOfRange("Extrema_ExtCC::Points"))
    }
    pub fn points(&self, i: i32) -> Result<(Pnt, Pnt)> {
        let (a, b) = self.pair(i)?;
        Ok((a.value(), b.value()))
    }
    pub fn parameters(&self, i: i32) -> Result<(f64, f64)> {
        let (a, b) = self.pair(i)?;
        Ok((a.parameter(), b.parameter()))
    }
    pub fn distance(&self, i: i32) -> Result<f64> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("GeomAPI_ExtremaCurveCurve::Distance"));
        }
        Ok(self.sq[(i - 1) as usize].sqrt())
    }
    pub fn nearest_points(&self) -> Result<(Pnt, Pnt)> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ExtremaCurveCurve::NearestPoints"));
        }
        self.points(self.index)
    }
    pub fn lower_distance_parameters(&self) -> Result<(f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ExtremaCurveCurve::LowerDistanceParameters"));
        }
        self.parameters(self.index)
    }
    pub fn lower_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ExtremaCurveCurve::LowerDistance"));
        }
        Ok(self.sq[(self.index - 1) as usize].sqrt())
    }

    /// TotalLowerDistance, TotalNearestPoints, TotalLowerDistanceParameters: (is-infinite, distance, points,
    /// parameters). Points and parameters are meaningless when infinite (OCCT returns false).
    pub fn total(&mut self) -> Result<(bool, f64, [Pnt; 2], [f64; 2])> {
        if let Some(t) = self.total {
            return Ok(t);
        }
        let t = self.total_perform()?;
        self.total = Some(t);
        Ok(t)
    }

    fn total_perform(&self) -> Result<(bool, f64, [Pnt; 2], [f64; 2])> {
        let u11 = self.a1.first_parameter();
        let u12 = self.a1.last_parameter();
        let u21 = self.a2.first_parameter();
        let u22 = self.a2.last_parameter();
        let inf = precision::is_infinite;
        let infinite = inf(u11) && inf(u12) && inf(u21) && inf(u22);
        let mut pts = [Pnt::default(); 2];
        let mut pars = [0.0; 2];
        // ExtCC::IsParallel throws NotDone when not done.
        if infinite {
            if !self.ext_done {
                return Err(Error::NotDone("Extrema_ExtCC::IsParallel"));
            }
            if self.parallel {
                let ponc1 = self.a1.value(0.)?;
                let proj = ProjectPointOnCurve::new(&ponc1, &self.c2)?;
                return Ok((true, proj.lower_distance()?, pts, pars));
            }
        }
        let mut total = f64::MAX;
        if self.done && !self.parallel {
            let (a, b) = self.points(self.index)?;
            pts = [a, b];
            let (x, y) = self.parameters(self.index)?;
            pars = [x, y];
            total = self.sq[(self.index - 1) as usize].sqrt();
            if total <= precision::confusion() {
                return Ok((false, total, pts, pars));
            }
        }
        let [d11, d12, d21, d22] = self.dist;
        let [p11, p12, p21, p22] = self.ends;
        let total2 = total * total;
        let cand = [(d11, p11, p21, u11, u21), (d12, p11, p22, u11, u22), (d21, p12, p21, u12, u21), (d22, p12, p22, u12, u22)];
        for (d, a, b, ua, ub) in cand {
            if total2 > d {
                total = d.sqrt();
                pts = [a, b];
                pars = [ua, ub];
                if total <= precision::confusion() {
                    return Ok((false, total, pts, pars));
                }
            }
        }
        let projs = [(u11, p11, true), (u12, p12, true), (u21, p21, false), (u22, p22, false)];
        for (k, (u, p, on_first)) in projs.into_iter().enumerate() {
            if inf(u) {
                continue;
            }
            let proj = if on_first {
                ProjectPointOnCurve::with_range(&p, &self.c2, u21, u22)?
            } else {
                ProjectPointOnCurve::with_range(&p, &self.c1, u11, u12)?
            };
            if proj.nb_points() > 0 {
                let dmin = proj.lower_distance()?;
                if total > dmin {
                    total = dmin;
                    if on_first {
                        pts = [p, proj.nearest_point()?];
                        pars = [u, proj.lower_distance_parameter()?];
                    } else {
                        pts = [proj.nearest_point()?, p];
                        pars = [proj.lower_distance_parameter()?, u];
                    }
                    if k < 3 && total <= precision::confusion() {
                        return Ok((false, total, pts, pars));
                    }
                }
            }
        }
        Ok((false, total, pts, pars))
    }
}
