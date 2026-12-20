//! Extrema_ExtCC2d (Extrema_ExtCC2d.cxx): extrema between two 2D curves, and Geom2dAPI_ExtremaCurveCurve.
//!
//! A pair of elementary curves goes to Extrema_ExtElC2d when OCCT has a closed form for it (line/anything conic,
//! circle/anything conic, in either order with `inverse`), everything else to Extrema_ECC2d (Extrema_GGenExtCC on
//! the curves' whole parameter ranges, [`GenExtCC`] with 2D curves). Results are then brought into the periods
//! of periodic curves and filtered to the requested ranges. Unlike the 3D Extrema_ExtCC there is no end-point or
//! parallel post-processing: a parallel result from Extrema_ExtElC2d has no solutions.

use occt_geom::geom2d::HCurve2d;
use occt_geom::{CurveType, Geom2dAdaptorCurve};
use occt_gp::{elclib, precision, Pnt2d};
use std::f64::consts::PI;

use crate::curve::{Curve2, Cv2};
use crate::ext_elc2d::ExtElC2d;
use crate::extrema2d::POnCurv2d;
use crate::gen_ext_cc::GenExtCC;
use crate::{Error, Result};

/// Extrema_ExtCC2d
pub struct ExtCC2d<'a, C2: Curve2 + ?Sized> {
    c2: &'a C2,
    v1: f64,
    v2: f64,
    tol: [f64; 2],
    is_find_single_solution: bool,
    done: bool,
    is_par: bool,
    inverse: bool,
    sq: Vec<f64>,
    points: Vec<(POnCurv2d, POnCurv2d)>,
    dist: [f64; 4],
    p1f: Pnt2d,
    p1l: Pnt2d,
    p2f: Pnt2d,
    p2l: Pnt2d,
}

impl<'a, C2: Curve2 + ?Sized> ExtCC2d<'a, C2> {
    /// Initialize(C2, V1, V2, TolC1, TolC2)
    pub fn initialize(c2: &'a C2, v1: f64, v2: f64, tol1: f64, tol2: f64) -> Self {
        ExtCC2d {
            c2,
            v1,
            v2,
            tol: [tol1, tol2],
            is_find_single_solution: false,
            done: false,
            is_par: false,
            inverse: false,
            sq: Vec::new(),
            points: Vec::new(),
            dist: [0.0; 4],
            p1f: Pnt2d::default(),
            p1l: Pnt2d::default(),
            p2f: Pnt2d::default(),
            p2l: Pnt2d::default(),
        }
    }

    /// Extrema_ExtCC2d(C1, C2, U1, U2, V1, V2, TolC1, TolC2)
    pub fn with_ranges<C1: Curve2 + ?Sized>(
        c1: &C1,
        c2: &'a C2,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
        tol1: f64,
        tol2: f64,
    ) -> Result<Self> {
        let mut e = Self::initialize(c2, v1, v2, tol1, tol2);
        e.perform(c1, u1, u2)?;
        Ok(e)
    }

    /// Extrema_ExtCC2d(C1, C2, TolC1, TolC2)
    pub fn new<C1: Curve2 + ?Sized>(c1: &C1, c2: &'a C2, tol1: f64, tol2: f64) -> Result<Self> {
        let mut e = Self::initialize(c2, c2.first_parameter(), c2.last_parameter(), tol1, tol2);
        e.perform(c1, c1.first_parameter(), c1.last_parameter())?;
        Ok(e)
    }

    pub fn set_single_solution_flag(&mut self, f: bool) {
        self.is_find_single_solution = f;
    }
    pub fn single_solution_flag(&self) -> bool {
        self.is_find_single_solution
    }

    /// Perform(C1, U1, U2)
    pub fn perform<C1: Curve2 + ?Sized>(&mut self, c1: &C1, u1: f64, u2: f64) -> Result<()> {
        self.points.clear();
        self.sq.clear();
        let c2 = self.c2;
        let type1 = c1.get_type();
        let type2 = c2.get_type();
        let tol = self.tol[0].min(self.tol[1]);
        self.inverse = false;
        self.is_par = false;
        let (u11, u12, u21, u22) = (u1, u2, self.v1, self.v2);
        self.p1f = c1.value(u11)?;
        self.p1l = c1.value(u12)?;
        self.p2f = c2.value(u21)?;
        self.p2l = c2.value(u22)?;
        let _ = tol; // the line/line and line/circle tolerances are not used by Extrema_ExtElC2d
        let tp = 2.0 * PI;
        use CurveType as T;
        // (period of C1, period of C2) for the ECC branches of the elementary switch.
        let period2 = |c2: &C2| -> Result<f64> { Ok(if c2.is_periodic()? { c2.period()? } else { 0.0 }) };
        match (type1, type2) {
            (T::Circle, T::Line) => {
                self.inverse = true;
                let a = ExtElC2d::lin_circ(&c2.line()?, &c1.circle()?);
                self.results_elc(&a, u11, u12, u21, u22, tp, 0.0)
            }
            (T::Circle, T::Circle) => {
                let a = ExtElC2d::circ_circ(&c1.circle()?, &c2.circle()?);
                self.results_elc(&a, u11, u12, u21, u22, tp, tp)
            }
            (T::Circle, T::Ellipse) => {
                let a = ExtElC2d::circ_elips(&c1.circle()?, &c2.ellipse()?)?;
                self.results_elc(&a, u11, u12, u21, u22, tp, tp)
            }
            (T::Circle, T::Parabola) => {
                let a = ExtElC2d::circ_parab(&c1.circle()?, &c2.parabola()?)?;
                self.results_elc(&a, u11, u12, u21, u22, tp, 0.0)
            }
            (T::Circle, T::Hyperbola) => {
                let a = ExtElC2d::circ_hypr(&c1.circle()?, &c2.hyperbola()?)?;
                self.results_elc(&a, u11, u12, u21, u22, tp, 0.0)
            }
            (T::Circle, _) => {
                let p2 = period2(c2)?;
                self.ecc(c1, u11, u12, u21, u22, tp, p2)
            }
            (T::Ellipse, T::Line) => {
                self.inverse = true;
                let a = ExtElC2d::lin_elips(&c2.line()?, &c1.ellipse()?);
                self.results_elc(&a, u11, u12, u21, u22, tp, 0.0)
            }
            (T::Ellipse, T::Circle) => {
                self.inverse = true;
                let a = ExtElC2d::circ_elips(&c2.circle()?, &c1.ellipse()?)?;
                self.results_elc(&a, u11, u12, u21, u22, tp, tp)
            }
            (T::Ellipse, T::Ellipse) => self.ecc(c1, u11, u12, u21, u22, tp, tp),
            (T::Ellipse, T::Parabola | T::Hyperbola) => self.ecc(c1, u11, u12, u21, u22, tp, 0.0),
            (T::Ellipse, _) => {
                let p2 = period2(c2)?;
                self.ecc(c1, u11, u12, u21, u22, tp, p2)
            }
            (T::Parabola | T::Hyperbola, T::Line) => {
                self.inverse = true;
                let a = if type1 == T::Parabola {
                    ExtElC2d::lin_parab(&c2.line()?, &c1.parabola()?)
                } else {
                    ExtElC2d::lin_hypr(&c2.line()?, &c1.hyperbola()?)
                };
                self.results_elc(&a, u11, u12, u21, u22, 0.0, 0.0)
            }
            (T::Parabola | T::Hyperbola, T::Circle) => {
                self.inverse = true;
                let a = if type1 == T::Parabola {
                    ExtElC2d::circ_parab(&c2.circle()?, &c1.parabola()?)?
                } else {
                    ExtElC2d::circ_hypr(&c2.circle()?, &c1.hyperbola()?)?
                };
                self.results_elc(&a, u11, u12, u21, u22, 0.0, tp)
            }
            (T::Parabola | T::Hyperbola, T::Ellipse) => self.ecc(c1, u11, u12, u21, u22, 0.0, tp),
            (T::Parabola | T::Hyperbola, T::Parabola | T::Hyperbola) => self.ecc(c1, u11, u12, u21, u22, 0.0, 0.0),
            (T::Parabola | T::Hyperbola, _) => {
                let p2 = period2(c2)?;
                self.ecc(c1, u11, u12, u21, u22, 0.0, p2)
            }
            (T::Line, T::Line) => {
                let a = ExtElC2d::lin_lin(&c1.line()?, &c2.line()?)?;
                self.results_elc(&a, u11, u12, u21, u22, 0.0, 0.0)
            }
            (T::Line, T::Circle) => {
                let a = ExtElC2d::lin_circ(&c1.line()?, &c2.circle()?);
                self.results_elc(&a, u11, u12, u21, u22, 0.0, tp)
            }
            (T::Line, T::Ellipse) => {
                let a = ExtElC2d::lin_elips(&c1.line()?, &c2.ellipse()?);
                self.results_elc(&a, u11, u12, u21, u22, 0.0, tp)
            }
            (T::Line, T::Parabola) => {
                let a = ExtElC2d::lin_parab(&c1.line()?, &c2.parabola()?);
                self.results_elc(&a, u11, u12, u21, u22, 0.0, 0.0)
            }
            (T::Line, T::Hyperbola) => {
                let a = ExtElC2d::lin_hypr(&c1.line()?, &c2.hyperbola()?);
                self.results_elc(&a, u11, u12, u21, u22, 0.0, 0.0)
            }
            (T::Line, _) => {
                let p2 = period2(c2)?;
                self.ecc(c1, u11, u12, u21, u22, 0.0, p2)
            }
            _ => {
                let p1 = if c1.is_periodic()? { c1.period()? } else { 0.0 };
                let p2 = period2(c2)?;
                self.ecc(c1, u11, u12, u21, u22, p1, p2)
            }
        }
    }

    fn ecc<C1: Curve2 + ?Sized>(
        &mut self,
        c1: &C1,
        u11: f64,
        u12: f64,
        u21: f64,
        u22: f64,
        per1: f64,
        per2: f64,
    ) -> Result<()> {
        let (w1, w2) = (Cv2(c1), Cv2(self.c2));
        let mut alg = GenExtCC::new(&w1, &w2, c1.first_parameter(), c1.last_parameter(), self.c2.first_parameter(), self.c2.last_parameter());
        alg.set_single_solution_flag(self.is_find_single_solution);
        alg.perform()?;
        self.done = alg.is_done();
        if self.done {
            self.is_par = alg.is_parallel()?;
            for i in 1..=alg.nb_ext()? {
                let (pu, pv) = alg.parameters(i)?;
                // AlgExt.Points(i, P1, P2) evaluates both points for every solution, kept or not.
                let (q1, q2) = (c1.value(pu)?, self.c2.value(pv)?);
                let mut u = pu;
                if per1 != 0.0 {
                    u = elclib::in_period(u, u11, u11 + per1);
                }
                let mut u2 = pv;
                if per2 != 0.0 {
                    u2 = elclib::in_period(u2, u21, u21 + per2);
                }
                let pc = precision::p_confusion();
                if u >= u11 - pc && u <= u12 + pc && u2 >= u21 - pc && u2 <= u22 + pc {
                    let val = alg.square_distance(i)?;
                    let p1 = POnCurv2d::new(u, q1);
                    let p2 = POnCurv2d::new(u2, q2);
                    self.sq.push(val);
                    self.points.push((p1, p2));
                }
            }
            self.end_dists();
        }
        Ok(())
    }

    fn end_dists(&mut self) {
        self.dist = [
            self.p1f.square_distance(&self.p2f),
            self.p1f.square_distance(&self.p2l),
            self.p1l.square_distance(&self.p2f),
            self.p1l.square_distance(&self.p2l),
        ];
    }

    fn results_elc(&mut self, alg: &ExtElC2d, u11: f64, u12: f64, u21: f64, u22: f64, per1: f64, per2: f64) -> Result<()> {
        self.done = alg.is_done();
        // OCCT asks IsParallel before testing IsDone: StdFail_NotDone when the closed form failed.
        self.is_par = alg.is_parallel()?;
        if self.done {
            if !self.is_par {
                for i in 1..=alg.nb_ext()? {
                    let (p1, p2) = alg.points(i)?;
                    let (u, u2);
                    if !self.inverse {
                        let mut a = p1.parameter();
                        if per1 != 0.0 {
                            a = elclib::in_period(a, u11, u11 + per1);
                        }
                        let mut b = p2.parameter();
                        if per2 != 0.0 {
                            b = elclib::in_period(b, u21, u21 + per2);
                        }
                        u = a;
                        u2 = b;
                    } else {
                        let mut b = p1.parameter();
                        if per2 != 0.0 {
                            b = elclib::in_period(b, u21, u21 + per2);
                        }
                        let mut a = p2.parameter();
                        if per1 != 0.0 {
                            a = elclib::in_period(a, u11, u11 + per1);
                        }
                        u = a;
                        u2 = b;
                    }
                    let pc = precision::p_confusion();
                    if u >= u11 - pc && u <= u12 + pc && u2 >= u21 - pc && u2 <= u22 + pc {
                        self.sq.push(alg.square_distance(i)?);
                        if !self.inverse {
                            self.points.push((POnCurv2d::new(u, p1.value()), POnCurv2d::new(u2, p2.value())));
                        } else {
                            self.points.push((POnCurv2d::new(u, p2.value()), POnCurv2d::new(u2, p1.value())));
                        }
                    }
                }
            }
            self.end_dists();
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCC2d::IsParallel"));
        }
        Ok(self.is_par)
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCC2d::NbExt"));
        }
        Ok(self.sq.len() as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCC2d::SquareDistance"));
        }
        if n < 1 || n > self.sq.len() as i32 {
            return Err(Error::OutOfRange("Extrema_ExtCC2d::SquareDistance"));
        }
        Ok(self.sq[(n - 1) as usize])
    }
    pub fn points(&self, n: i32) -> Result<(POnCurv2d, POnCurv2d)> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCC2d::Points"));
        }
        if n < 1 || n > self.sq.len() as i32 {
            return Err(Error::OutOfRange("Extrema_ExtCC2d::Points"));
        }
        Ok(self.points[(n - 1) as usize])
    }
    /// TrimmedSquareDistances: (dist11, dist12, dist21, dist22) and (P11, P12, P21, P22). The distances are
    /// set only when done (OCCT leaves them uninitialised otherwise).
    pub fn trimmed_square_distances(&self) -> ([f64; 4], [Pnt2d; 4]) {
        (self.dist, [self.p1f, self.p1l, self.p2f, self.p2l])
    }
}

/// Geom2dAPI_ExtremaCurveCurve
pub struct ExtremaCurveCurve2d {
    done: bool,
    index: i32,
    sq: Vec<f64>,
    points: Vec<(POnCurv2d, POnCurv2d)>,
    nb: i32,
}

impl ExtremaCurveCurve2d {
    /// Geom2dAPI_ExtremaCurveCurve(C1, C2, U1min, U1max, U2min, U2max)
    pub fn new(c1: &HCurve2d, c2: &HCurve2d, u1min: f64, u1max: f64, u2min: f64, u2max: f64) -> Result<Self> {
        let a1 = Geom2dAdaptorCurve::with_bounds(c1, u1min, u1max)?;
        let a2 = Geom2dAdaptorCurve::with_bounds(c2, u2min, u2max)?;
        let ext = ExtCC2d::new(&a1, &a2, 1.0e-10, 1.0e-10)?;
        let done = ext.is_done() && ext.nb_ext()? > 0;
        let mut r = ExtremaCurveCurve2d { done, index: 0, sq: Vec::new(), points: Vec::new(), nb: 0 };
        if ext.is_done() {
            r.nb = ext.nb_ext()?;
            r.sq = ext.sq.clone();
            r.points = ext.points.clone();
        }
        if done {
            let mut dmin = ext.square_distance(1)?;
            r.index = 1;
            for i in 2..=ext.nb_ext()? {
                let d = ext.square_distance(i)?;
                if d < dmin {
                    dmin = d;
                    r.index = i;
                }
            }
        }
        Ok(r)
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_extrema(&self) -> i32 {
        if self.done {
            self.nb
        } else {
            0
        }
    }
    pub fn points(&self, i: i32) -> Result<(Pnt2d, Pnt2d)> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("Geom2dAPI_ExtremaCurveCurve::Points"));
        }
        let (a, b) = self.points[(i - 1) as usize];
        Ok((a.value(), b.value()))
    }
    pub fn parameters(&self, i: i32) -> Result<(f64, f64)> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("Geom2dAPI_ExtremaCurveCurve::Parameters"));
        }
        let (a, b) = self.points[(i - 1) as usize];
        Ok((a.parameter(), b.parameter()))
    }
    pub fn distance(&self, i: i32) -> Result<f64> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("Geom2dAPI_ExtremaCurveCurve::Distance"));
        }
        Ok(self.sq[(i - 1) as usize].sqrt())
    }
    pub fn nearest_points(&self) -> Result<(Pnt2d, Pnt2d)> {
        if !self.done {
            return Err(Error::NotDone("Geom2dAPI_ExtremaCurveCurve::NearestPoints"));
        }
        self.points(self.index)
    }
    pub fn lower_distance_parameters(&self) -> Result<(f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("Geom2dAPI_ExtremaCurveCurve::LowerDistanceParameters"));
        }
        self.parameters(self.index)
    }
    pub fn lower_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("Geom2dAPI_ExtremaCurveCurve::LowerDistance"));
        }
        Ok(self.sq[(self.index - 1) as usize].sqrt())
    }
}
