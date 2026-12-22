//! math_TrigonometricFunctionRoots (OCCT 8.0.2 `math_TrigonometricFunctionRoots.cxx/.lxx`) and
//! math_TrigonometricEquationFunction (`math_TrigonometricEquationFunction.hxx`): the roots of
//! a cos^2 x + 2 b cos x sin x + c cos x + d sin x + e = 0 on [InfBound, SupBound] via the tangent half-angle
//! quartic, each root polished by Newton.

use crate::error::{not_done_if, Error, Result};
use crate::function::{Function, FunctionWithDerivative};
use crate::poly::{epsilon, DirectPolynomialRoots};
use crate::roots1d::NewtonFunctionRoot;
use std::f64::consts::PI as M_PI;

const PCONFUSION: f64 = 1.0e-7 * 0.01;

/// math_TrigonometricEquationFunction
#[derive(Clone, Copy, Debug)]
pub struct TrigonometricEquationFunction {
    aa: f64,
    bb: f64,
    cc: f64,
    dd: f64,
    ee: f64,
}

impl TrigonometricEquationFunction {
    pub fn new(a: f64, b: f64, c: f64, d: f64, e: f64) -> Self {
        TrigonometricEquationFunction { aa: a, bb: b, cc: c, dd: d, ee: e }
    }
}

impl Function for TrigonometricEquationFunction {
    #[inline]
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        let (sn, cn) = occt_libm::sin_cos(x);
        *f = cn * (self.aa * cn + (self.bb + self.bb) * sn + self.cc) + self.dd * sn + self.ee;
        true
    }
}

impl FunctionWithDerivative for TrigonometricEquationFunction {
    #[inline]
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        let (sn, cn) = occt_libm::sin_cos(x);
        *d = -self.aa * cn * sn + self.bb * (cn * cn - sn * sn);
        *d += *d;
        *d += -self.cc * sn + self.dd * cn;
        true
    }
    #[inline]
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        let (sn, cn) = occt_libm::sin_cos(x);
        let aacn = self.aa * cn;
        let bbsn = self.bb * sn;
        *f = aacn * cn + bbsn * (cn + cn) + self.cc * cn + self.dd * sn + self.ee;
        *d = -aacn * sn + self.bb * (cn * cn - sn * sn);
        *d += *d;
        *d += -self.cc * sn + self.dd * cn;
        true
    }
}

/// math_TrigonometricFunctionRoots
#[derive(Clone, Debug)]
pub struct TrigonometricFunctionRoots {
    nb_sol: i32,
    /// Sol(1..4); one spare slot because OCCT's insertion shifts into Sol(NbSol + 1).
    sol: [f64; 6],
    infinite_status: bool,
    done: bool,
}

impl TrigonometricFunctionRoots {
    /// math_TrigonometricFunctionRoots(A, B, C, D, E, InfBound, SupBound)
    #[allow(clippy::too_many_arguments)]
    pub fn new(a: f64, b: f64, c: f64, d: f64, e: f64, inf_bound: f64, sup_bound: f64) -> Self {
        let mut s = TrigonometricFunctionRoots { nb_sol: -1, sol: [0.0; 6], infinite_status: false, done: false };
        s.perform(a, b, c, d, e, inf_bound, sup_bound);
        s
    }
    /// math_TrigonometricFunctionRoots(D, E, InfBound, SupBound): d sin x + e = 0.
    pub fn new_de(d: f64, e: f64, inf_bound: f64, sup_bound: f64) -> Self {
        Self::new(0.0, 0.0, 0.0, d, e, inf_bound, sup_bound)
    }
    /// math_TrigonometricFunctionRoots(C, D, E, InfBound, SupBound): c cos x + d sin x + e = 0.
    pub fn new_cde(c: f64, d: f64, e: f64, inf_bound: f64, sup_bound: f64) -> Self {
        Self::new(0.0, 0.0, c, d, e, inf_bound, sup_bound)
    }

    #[allow(clippy::too_many_arguments)]
    fn perform(&mut self, a: f64, b: f64, c: f64, d: f64, e: f64, inf_bound: f64, sup_bound: f64) {
        let mut j: usize = 0;
        let mut nzer: usize;
        let nit = 10;
        let (delta, modv, my_borne_inf);
        let eps = 1.5e-12;
        let tol1 = 1.0e-15;
        let mut ko = [0.0f64; 6];
        let mut zer = [0.0f64; 5];
        self.infinite_status = false;
        self.done = true;
        let depi = M_PI + M_PI;
        if inf_bound <= -f64::MAX && sup_bound >= f64::MAX {
            my_borne_inf = 0.0;
            delta = depi;
            modv = 0.0;
        } else if sup_bound >= f64::MAX {
            my_borne_inf = inf_bound;
            delta = depi;
            modv = my_borne_inf / depi;
        } else if inf_bound <= -f64::MAX {
            my_borne_inf = sup_bound - depi;
            delta = depi;
            modv = my_borne_inf / depi;
        } else {
            my_borne_inf = inf_bound;
            let mut dl = sup_bound - inf_bound;
            modv = inf_bound / depi;
            if (sup_bound - inf_bound) > depi {
                dl = depi;
            }
            delta = dl;
        }
        let sol = &mut self.sol;

        if a.abs() <= eps && b.abs() <= eps {
            if c.abs() <= eps {
                if d.abs() <= eps {
                    if e.abs() <= eps {
                        self.infinite_status = true;
                    } else {
                        self.nb_sol = 0;
                    }
                    return;
                }
                self.nb_sol = 0;
                let aa = -e / d;
                if aa.abs() > 1. {
                    return;
                }
                zer[1] = aa.asin();
                zer[2] = M_PI - zer[1];
                nzer = 2;
                for i in 1..=nzer {
                    if zer[i] <= -eps {
                        zer[i] = depi - zer[i].abs();
                    }
                    zer[i] += modv.trunc() * depi;
                    let x = zer[i] - my_borne_inf;
                    if x > -epsilon(delta) && x < delta + epsilon(delta) {
                        self.nb_sol += 1;
                        sol[self.nb_sol as usize] = zer[i];
                    }
                }
                return;
            } else if d.abs() <= eps {
                self.nb_sol = 0;
                let aa = -e / c;
                if aa.abs() > 1. {
                    return;
                }
                zer[1] = aa.acos();
                zer[2] = -zer[1];
                nzer = 2;
                for i in 1..=nzer {
                    if zer[i] <= -eps {
                        zer[i] = depi - zer[i].abs();
                    }
                    zer[i] += modv.trunc() * 2. * M_PI;
                    let x = zer[i] - my_borne_inf;
                    if x >= -epsilon(delta) && x <= delta + epsilon(delta) {
                        self.nb_sol += 1;
                        sol[self.nb_sol as usize] = zer[i];
                    }
                }
                return;
            } else {
                let aa = e - c;
                let bb = 2.0 * d;
                let cc = e + c;
                let resol = DirectPolynomialRoots::quadratic(aa, bb, cc);
                if !resol.is_done() {
                    self.done = false;
                    return;
                } else if !resol.infinite_roots() {
                    nzer = resol.nb_solutions() as usize;
                    for i in 1..=nzer {
                        zer[i] = resol.value(i as i32).unwrap();
                    }
                } else {
                    self.infinite_status = true;
                    return;
                }
            }
        } else {
            if a.abs() <= eps && e.abs() <= eps {
                if c.abs() <= eps {
                    nzer = 2;
                    zer[1] = 0.0;
                    zer[2] = M_PI;
                    let aa = -d / (b * 2.);
                    if aa.abs() <= 1.0 + PCONFUSION {
                        nzer = 4;
                        if aa >= 1.0 {
                            zer[3] = 0.0;
                            zer[4] = 0.0;
                        } else if aa <= -1.0 {
                            zer[3] = M_PI;
                            zer[4] = M_PI;
                        } else {
                            zer[3] = aa.acos();
                            zer[4] = depi - zer[3];
                        }
                    }
                    self.nb_sol = 0;
                    self.push_clamped(&mut zer, nzer, my_borne_inf, modv, delta, inf_bound, sup_bound, depi, eps);
                    return;
                }
                if d.abs() <= eps {
                    nzer = 2;
                    zer[1] = M_PI / 2.0;
                    zer[2] = M_PI * 3.0 / 2.0;
                    let aa = -c / (b * 2.);
                    if aa.abs() <= 1.0 + PCONFUSION {
                        nzer = 4;
                        if aa >= 1.0 {
                            zer[3] = M_PI / 2.0;
                            zer[4] = M_PI / 2.0;
                        } else if aa <= -1.0 {
                            zer[3] = M_PI * 3.0 / 2.0;
                            zer[4] = M_PI * 3.0 / 2.0;
                        } else {
                            zer[3] = aa.asin();
                            zer[4] = M_PI - zer[3];
                        }
                    }
                    self.nb_sol = 0;
                    self.push_clamped(&mut zer, nzer, my_borne_inf, modv, delta, inf_bound, sup_bound, depi, eps);
                    return;
                }
            }
            ko[1] = a - c + e;
            ko[2] = 2.0 * d - 4.0 * b;
            ko[3] = 2.0 * e - 2.0 * a;
            ko[4] = 4.0 * b + 2.0 * d;
            ko[5] = a + c + e;
            loop {
                let mut bko = false;
                let resol4 = DirectPolynomialRoots::quartic(ko[1], ko[2], ko[3], ko[4], ko[5]);
                if !resol4.is_done() {
                    self.done = false;
                    return;
                } else if !resol4.infinite_roots() {
                    nzer = resol4.nb_solutions() as usize;
                    for i in 1..=nzer {
                        zer[i] = resol4.value(i as i32).unwrap();
                    }
                } else {
                    self.infinite_status = true;
                    return;
                }
                loop {
                    let mut triok = true;
                    for i in 1..nzer {
                        if zer[i] > zer[i + 1] {
                            zer.swap(i, i + 1);
                            triok = false;
                        }
                    }
                    if triok {
                        break;
                    }
                }
                for i in 1..nzer {
                    if (zer[i + 1] - zer[i]).abs() < eps {
                        let qw = zer[i + 1];
                        let va = ko[4] + qw * (2.0 * ko[3] + qw * (3.0 * ko[2] + qw * (4.0 * ko[1])));
                        if va.abs() > eps {
                            bko = true;
                            break;
                        }
                    }
                }
                if bko {
                    for k in ko[1..=5].iter_mut() {
                        *k *= 0.0001;
                    }
                } else {
                    break;
                }
            }
        }

        let supm_infs100 = (sup_bound - inf_bound) * 0.01;
        self.nb_sol = 0;
        let sol = &mut self.sol;
        for i in 1..=nzer {
            let mut teta = zer[i].atan();
            teta += teta;
            if zer[i] <= -eps {
                teta = depi - teta.abs();
            }
            teta += modv.trunc() * depi;
            if teta - my_borne_inf < 0. {
                teta += depi;
            }
            let x = teta - my_borne_inf;
            if x >= -epsilon(delta) && x <= delta + epsilon(delta) {
                let mut teta_newton = teta;
                let mut my_f = TrigonometricEquationFunction::new(a, b, c, d, e);
                let resol = NewtonFunctionRoot::new(&mut my_f, teta, tol1, eps, nit);
                if resol.is_done() {
                    teta_newton = resol.root().unwrap();
                }
                let delta_newton = teta_newton - teta;
                if !(delta_newton > supm_infs100 || delta_newton < -supm_infs100) {
                    teta = teta_newton;
                }
                let mut flag4 = false;
                let nb = self.nb_sol as usize;
                for k in 1..=nb {
                    if teta < sol[k] {
                        for l in k..=nb {
                            j = nb - l + k;
                            sol[j + 1] = sol[j];
                        }
                        sol[k] = teta;
                        self.nb_sol += 1;
                        flag4 = true;
                        break;
                    }
                }
                if !flag4 {
                    self.nb_sol += 1;
                    sol[self.nb_sol as usize] = teta;
                }
            }
        }
        if self.nb_sol < 4 {
            let start_index = self.nb_sol + 1;
            for sol_it in start_index..=4 {
                let teta = M_PI + modv.trunc() * 2.0 * M_PI;
                let x = teta - my_borne_inf;
                if x >= -epsilon(delta) && x <= delta + epsilon(delta) && (a - c + e).abs() <= eps {
                    let mut flag4 = false;
                    let nb = self.nb_sol as usize;
                    for k in 1..=nb {
                        j = k;
                        if teta < sol[k] {
                            flag4 = true;
                            break;
                        }
                        if sol_it == start_index && (teta - sol[k]).abs() <= eps {
                            return;
                        }
                    }
                    if !flag4 {
                        self.nb_sol += 1;
                        sol[self.nb_sol as usize] = teta;
                    } else {
                        for k in j..=nb {
                            let i = nb - k + j;
                            sol[i + 1] = sol[i];
                        }
                        sol[j] = teta;
                        self.nb_sol += 1;
                    }
                }
            }
        }
    }

    /// The A = E = 0 branches: keep the candidates inside the range, clamped to the bounds.
    #[allow(clippy::too_many_arguments)]
    fn push_clamped(
        &mut self,
        zer: &mut [f64; 5],
        nzer: usize,
        my_borne_inf: f64,
        modv: f64,
        delta: f64,
        inf_bound: f64,
        sup_bound: f64,
        depi: f64,
        eps: f64,
    ) {
        for i in 1..=nzer {
            if zer[i] <= my_borne_inf - eps {
                zer[i] += depi;
            }
            zer[i] += modv.trunc() * 2. * M_PI;
            let x = zer[i] - my_borne_inf;
            if x >= -PCONFUSION && x <= delta + PCONFUSION {
                if zer[i] < inf_bound {
                    zer[i] = inf_bound;
                }
                if zer[i] > sup_bound {
                    zer[i] = sup_bound;
                }
                self.nb_sol += 1;
                self.sol[self.nb_sol as usize] = zer[i];
            }
        }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn infinite_roots(&self) -> bool {
        self.infinite_status
    }
    /// NbSolutions(): StdFail_InfiniteSolutions / StdFail_NotDone as in OCCT.
    pub fn nb_solutions(&self) -> Result<i32> {
        if self.infinite_status {
            return Err(Error::InfiniteSolutions);
        }
        not_done_if(!self.done)?;
        Ok(self.nb_sol)
    }
    /// Value(Index), 1-based.
    pub fn value(&self, index: i32) -> Result<f64> {
        if self.infinite_status {
            return Err(Error::InfiniteSolutions);
        }
        not_done_if(!self.done)?;
        if index > self.nb_sol || index < 1 {
            return Err(Error::Range);
        }
        Ok(self.sol[index as usize])
    }
}
