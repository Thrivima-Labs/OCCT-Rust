//! math_FunctionSetRoot (OCCT 8.0.2 `math_FunctionSetRoot.cxx/.hxx`): solves F(X) = 0 for a set of functions
//! with derivatives by Newton steps (Gauss, SVD or Gauss least squares by shape of the Jacobian), falling back to
//! the gradient of |F|^2/2, with line searches (Brent) and handling of the bounds of the domain.
//!
//! Every branch, counter and stopping test of OCCT is kept, so the iterates are the same bits.

use crate::error::{not_done_if, Result};
use crate::function::{Function, FunctionSetWithDerivatives};
use crate::linalg::{Gauss, GaussLeastSquare, Svd};
use crate::matrix::Matrix;
use crate::minimum1d::BrentMinimum;
use crate::vector::{IntegerVector, Vector};

const PRECISION_INFINITE: f64 = 2.0e100;
const SQUARE_CONFUSION: f64 = 1.0e-7 * 1.0e-7;

#[inline]
fn is_infinite(r: f64) -> bool {
    r.abs() >= 0.5 * PRECISION_INFINITE
}

/// MyDirFunction's state (P0, Dir, P, FV); the function set is passed alongside.
struct DirData {
    p0: Vector,
    dir: Vector,
    p: Vector,
    fv: Vector,
}

impl DirData {
    fn initialize(&mut self, p0: &Vector, dir: &Vector) {
        self.p0.assign(p0);
        self.dir.assign(dir);
    }
    /// MyDirFunction::Value(x, fval)
    fn value<F: FunctionSetWithDerivatives + ?Sized>(&mut self, f: &mut F, x: f64, fval: &mut f64) -> bool {
        let lo = self.p.lower();
        for i in lo..=self.p.upper() {
            let p = self.dir[i];
            self.p[i] = p * x + self.p0[i];
        }
        if f.value(&self.p, &mut self.fv) {
            for &v in self.fv.as_slice() {
                if v <= -1.0e+100 || v >= 1.0e+100 {
                    return false;
                }
            }
            *fval = 0.5 * self.fv.norm2();
            return true;
        }
        false
    }
}

/// MyDirFunction::Value(Sol, FF, DF, GH, F2, Gnr1)
fn dir_values<F: FunctionSetWithDerivatives + ?Sized>(
    f: &mut F,
    sol: &Vector,
    ff: &mut Vector,
    df: &mut Matrix,
    gh: &mut Vector,
    f2: &mut f64,
    gnr1: &mut f64,
) -> bool {
    if f.values(sol, ff, df) {
        for &v in ff.as_slice() {
            if v < 0. {
                if v <= -1.0e+100 {
                    return false;
                }
            } else if v >= 1.0e+100 {
                return false;
            }
        }
        *f2 = 0.5 * ff.norm2();
        gh.set_tmat_vec(df, ff);
        for &g in gh.as_slice() {
            if is_infinite(g) {
                return false;
            }
        }
        *gnr1 = gh.norm2();
        return true;
    }
    false
}

/// The line function x -> |F(P0 + x Dir)|^2 / 2 as a math_Function for Brent.
struct DirFn<'a, F: FunctionSetWithDerivatives + ?Sized> {
    d: &'a mut DirData,
    f: &'a mut F,
}

impl<F: FunctionSetWithDerivatives + ?Sized> Function for DirFn<'_, F> {
    fn value(&mut self, x: f64, fval: &mut f64) -> bool {
        self.d.value(self.f, x, fval)
    }
}

/// MinimizeDirection from 3 points.
#[allow(clippy::too_many_arguments)]
fn minimize_direction3<F: FunctionSetWithDerivatives + ?Sized>(
    p0: &Vector,
    p1: &Vector,
    p2: &Vector,
    f1: f64,
    delta: &mut Vector,
    tol: &Vector,
    d: &mut DirData,
    f: &mut F,
) -> bool {
    let mut tol1d = 2.1f64;
    let eps = 1.0e-16;
    for ii in 1..=tol.length() {
        let invnorme = delta[ii].abs();
        if invnorme > eps {
            tol1d = tol1d.min(tol[ii] / invnorme);
        }
    }
    if tol1d > 1.9 {
        return false;
    }
    tol1d /= 3.;
    delta.assign(&p1.subtracted(p0));
    let mut invnorme = delta.norm();
    if invnorme <= eps {
        return false;
    }
    invnorme = 1.0 / invnorme;
    d.initialize(p1, delta);
    let ax = -1.;
    let bx = 0.;
    let cx = p2.subtracted(p1).norm() * invnorme;
    if cx < 1.0e-2 {
        return false;
    }
    let mut sol = BrentMinimum::new(tol1d, 100, tol1d);
    sol.perform(&mut DirFn { d, f }, ax, bx, cx);
    if sol.is_done() {
        let tsol = sol.location().unwrap();
        if sol.minimum().unwrap() < f1 {
            delta.multiply(tsol);
            return true;
        }
    }
    false
}

/// MinimizeDirection from 2 points and a derivative.
#[allow(clippy::too_many_arguments)]
fn minimize_direction2<F: FunctionSetWithDerivatives + ?Sized>(
    p: &Vector,
    dir: &mut Vector,
    pvalue: f64,
    pdir_value: f64,
    gradient: &Vector,
    dgradient: &Vector,
    tol: &Vector,
    d: &mut DirData,
    f: &mut F,
) -> bool {
    if is_infinite(pvalue) || is_infinite(pdir_value) {
        return false;
    }
    let mut good = false;
    let eps = 1.0e-20;
    let mut tol1d = 1.1f64;
    let mut result = pvalue;
    for ii in 1..=tol.length() {
        let absdir = dir[ii].abs();
        if absdir > eps {
            tol1d = tol1d.min(tol[ii] / absdir);
        }
    }
    if tol1d > 0.9 {
        return false;
    }
    let mut tsol;
    let df1 = gradient.dot(dir);
    let df2 = dgradient.dot(dir);
    if df1 < -eps && df2 > eps {
        tsol = -df1 / (df2 - df1);
    } else {
        let cx = pvalue;
        let bx = df1;
        let ax = pdir_value - (bx + cx);
        if ax.abs() <= eps {
            if bx.abs() >= eps {
                tsol = -cx / bx;
            } else {
                tsol = 0.;
            }
        } else {
            let mut delta = bx * bx - 4. * ax * cx;
            if delta > 1.0e-9 {
                delta = delta.sqrt();
                tsol = -(bx + delta);
                let tsolbis = delta - bx;
                if tsolbis.abs() < tsol.abs() {
                    tsol = tsolbis;
                }
                tsol /= 2. * ax;
            } else {
                tsol = -(0.5 * bx) / ax;
            }
        }
    }
    if tsol.abs() >= 1. {
        return false;
    }
    d.initialize(p, dir);
    let mut fsol = 0.0;
    d.value(f, tsol, &mut fsol);
    if fsol < pvalue {
        good = true;
        result = fsol;
    }
    if fsol > 0.2 * pvalue && tol1d < 0.5 {
        let (ax, bx, cx) = if tsol < 0. { (tsol, 0.0, 1.0) } else { (0.0, tsol, 1.0) };
        let mut sol = BrentMinimum::new(tol1d, 100, tol1d);
        sol.perform(&mut DirFn { d: &mut *d, f: &mut *f }, ax, bx, cx);
        if sol.is_done() && sol.minimum().unwrap() <= result {
            tsol = sol.location().unwrap();
            good = true;
            result = sol.minimum().unwrap();
            if gradient.norm2() > 1.0 / SQUARE_CONFUSION && tsol > ax && tsol < cx {
                sol.perform(&mut DirFn { d: &mut *d, f: &mut *f }, ax, (ax + tsol) / 2.0, tsol);
                if sol.is_done() && sol.minimum().unwrap() <= result {
                    tsol = sol.location().unwrap();
                    good = true;
                    result = sol.minimum().unwrap();
                }
                sol.perform(&mut DirFn { d: &mut *d, f: &mut *f }, tsol, (cx + tsol) / 2.0, cx);
                if sol.is_done() && sol.minimum().unwrap() <= result {
                    tsol = sol.location().unwrap();
                    good = true;
                    // OCCT assigns Result here too; it is not read afterwards.
                }
            }
        }
    }
    if good {
        dir.multiply(tsol);
    }
    good
}

/// SearchDirection without constraints.
fn search_direction(
    df: &Matrix,
    gh: &Vector,
    ff: &Vector,
    mut change_direction: bool,
    inv_length_max: &Vector,
    direction: &mut Vector,
    dy: &mut f64,
) {
    let ninc = df.col_number();
    let neq = df.row_number();
    let eps = 1.0e-32;
    if !change_direction {
        if ninc == neq {
            for i in ff.lower()..=ff.upper() {
                direction[i] = -ff[i];
            }
            let solut = Gauss::new(df, 1.0e-9).expect("square");
            if solut.is_done() {
                solut.solve_in_place(direction).unwrap();
            } else {
                let mut svd = Svd::new(df);
                if svd.is_done() {
                    svd.solve(&ff.multiplied(-1.0), direction, 1.0e-6).unwrap();
                } else {
                    change_direction = true;
                }
            }
        } else if ninc > neq {
            let mut svd = Svd::new(df);
            if svd.is_done() {
                svd.solve(&ff.multiplied(-1.0), direction, 1.0e-6).unwrap();
            } else {
                change_direction = true;
            }
        } else {
            let solut = GaussLeastSquare::new(df, 1.0e-20);
            if solut.is_done() {
                solut.solve(&ff.multiplied(-1.0), direction).unwrap();
            } else {
                change_direction = true;
            }
        }
    }
    let lo = direction.lower();
    let mut ratio = (direction[lo] * inv_length_max[lo]).abs();
    for i in lo + 1..=direction.upper() {
        ratio = ratio.max((direction[i] * inv_length_max[i]).abs());
    }
    if ratio > 1. {
        *direction /= ratio;
    }
    *dy = direction.dot(gh);
    if *dy >= -eps {
        change_direction = true;
    }
    if change_direction {
        for i in direction.lower()..=direction.upper() {
            direction[i] = -gh[i];
        }
        *dy = -gh.norm2();
    }
}

/// SearchDirection along a boundary (some unknowns fixed by `constraints`).
#[allow(clippy::too_many_arguments)]
fn search_direction_constrained(
    df: &Matrix,
    gh: &Vector,
    ff: &Vector,
    constraints: &IntegerVector,
    change_direction: bool,
    inv_length_max: &Vector,
    direction: &mut Vector,
    dy: &mut f64,
) {
    let ninc = df.col_number();
    let neq = df.row_number();
    let mut cons = 0;
    for i in 1..=ninc {
        if constraints[i] != 0 {
            cons += 1;
        }
    }
    if cons == 0 {
        search_direction(df, gh, ff, change_direction, inv_length_max, direction, dy);
    } else if cons == ninc {
        direction.init(0.0);
        *dy = 0.;
    } else {
        let mut df2 = Matrix::new(1, neq, 1, ninc - cons);
        let mut my_gh = Vector::new(1, ninc - cons);
        let mut my_direction = Vector::new(1, ninc - cons);
        // OCCT sizes MyInvLengthMax with Ninc and fills its first Ninc - Cons items.
        let mut my_inv_length_max = Vector::new(1, ninc);
        let mut k = 1;
        for i in 1..=ninc {
            if constraints[i] == 0 {
                my_gh[k] = gh[i];
                my_inv_length_max[k] = inv_length_max[i];
                my_direction[k] = direction[i];
                for j in 1..=neq {
                    df2[(j, k)] = df[(j, i)];
                }
                k += 1;
            }
        }
        search_direction(&df2, &my_gh, ff, change_direction, &my_inv_length_max, &mut my_direction, dy);
        // ChangeDirection is passed by value in OCCT, so the caller's flag decides here.
        let mut k = 1;
        for i in 1..=ninc {
            if constraints[i] == 0 {
                if !change_direction {
                    direction[i] = my_direction[k];
                } else {
                    direction[i] = -gh[i];
                }
                k += 1;
            } else {
                direction[i] = 0.0;
            }
        }
    }
}

/// Bounds(): trims Sol into [InfBound, SupBound]; Delta = Sol - SolSave; returns whether a bound was hit.
#[allow(clippy::too_many_arguments)]
fn bounds(
    inf_bound: &Vector,
    sup_bound: &Vector,
    tol: &Vector,
    sol: &mut Vector,
    sol_save: &Vector,
    constraints: &mut IntegerVector,
    delta: &mut Vector,
    is_new_sol: &mut bool,
) -> bool {
    let mut out = false;
    let ninc = sol.length();
    let mut monratio = 1.0f64;
    *is_new_sol = true;
    for i in 1..=ninc {
        constraints[i] = 0;
        delta[i] = sol[i] - sol_save[i];
        if inf_bound[i] == sup_bound[i] {
            constraints[i] = 1;
            out = true;
        } else if sol[i] < inf_bound[i] {
            constraints[i] = 1;
            out = true;
            if -delta[i] > tol[i] {
                monratio = monratio.min((inf_bound[i] - sol_save[i]) / delta[i]);
            }
        } else if sol[i] > sup_bound[i] {
            constraints[i] = 1;
            out = true;
            if delta[i] > tol[i] {
                monratio = monratio.min((sup_bound[i] - sol_save[i]) / delta[i]);
            }
        }
    }
    if out {
        if monratio == 0.0 {
            *is_new_sol = false;
            sol.assign(sol_save);
            delta.init(0.0);
        } else {
            delta.multiply(monratio);
            sol.assign(&sol_save.added(delta));
            for i in 1..=ninc {
                if sol[i] < inf_bound[i] {
                    sol[i] = inf_bound[i];
                    delta[i] = sol[i] - sol_save[i];
                } else if sol[i] > sup_bound[i] {
                    sol[i] = sup_bound[i];
                    delta[i] = sol[i] - sol_save[i];
                }
            }
        }
    }
    out
}

/// math_FunctionSetRoot
#[derive(Clone, Debug)]
pub struct FunctionSetRoot {
    delta: Vector,
    sol: Vector,
    df: Matrix,
    tol: Vector,
    done: bool,
    kount: i32,
    state: i32,
    itermax: i32,
    inf_bound: Vector,
    sup_bound: Vector,
    sol_save: Vector,
    gh: Vector,
    dh: Vector,
    dh_save: Vector,
    ff: Vector,
    previous_solution: Vector,
    save: Vector,
    is_divergent: bool,
}

impl FunctionSetRoot {
    /// math_FunctionSetRoot(F, NbIterations = 100): tolerances to set with `set_tolerance`.
    pub fn new<F: FunctionSetWithDerivatives + ?Sized>(f: &F, nb_iterations: i32) -> Self {
        let nv = f.nb_variables();
        let ne = f.nb_equations();
        FunctionSetRoot {
            delta: Vector::new(1, nv),
            sol: Vector::new(1, nv),
            df: Matrix::new(1, ne, 1, nv),
            tol: Vector::new(1, nv),
            done: false,
            kount: 0,
            state: 0,
            itermax: nb_iterations,
            inf_bound: Vector::with_value(1, nv, -f64::MAX),
            sup_bound: Vector::with_value(1, nv, f64::MAX),
            sol_save: Vector::new(1, nv),
            gh: Vector::new(1, nv),
            dh: Vector::new(1, nv),
            dh_save: Vector::new(1, nv),
            ff: Vector::new(1, ne),
            previous_solution: Vector::new(1, nv),
            save: Vector::new(0, nb_iterations),
            is_divergent: false,
        }
    }
    /// math_FunctionSetRoot(F, Tolerance, NbIterations = 100)
    pub fn with_tolerance<F: FunctionSetWithDerivatives + ?Sized>(f: &F, tolerance: &Vector, nb_iterations: i32) -> Self {
        let mut s = Self::new(f, nb_iterations);
        s.set_tolerance(tolerance);
        s
    }
    pub fn set_tolerance(&mut self, tolerance: &Vector) {
        for i in 1..=self.tol.length() {
            self.tol[i] = tolerance[i];
        }
    }
    /// The default IsSolutionReached: |Delta(i)| <= Tol(i) for all i.
    fn is_solution_reached(&self) -> bool {
        for i in 1..=self.sol.length() {
            if self.delta[i].abs() > self.tol[i] {
                return false;
            }
        }
        true
    }
    /// Perform(F, StartingPoint, StopOnDivergent = false): unbounded.
    pub fn perform<F: FunctionSetWithDerivatives + ?Sized>(&mut self, f: &mut F, start: &Vector, stop_on_divergent: bool) {
        let inf = self.inf_bound.clone();
        let sup = self.sup_bound.clone();
        self.perform_bounded(f, start, &inf, &sup, stop_on_divergent);
    }

    /// Perform(F, StartingPoint, InfBound, SupBound, StopOnDivergent = false). Panics where OCCT raises
    /// Standard_DimensionError (no equations, or a size mismatch).
    pub fn perform_bounded<F: FunctionSetWithDerivatives + ?Sized>(
        &mut self,
        f: &mut F,
        start: &Vector,
        inf: &Vector,
        sup: &Vector,
        stop_on_divergent: bool,
    ) {
        let ninc = f.nb_variables();
        let neq = f.nb_equations();
        assert!(
            !(neq <= 0 || start.length() != ninc || inf.length() != ninc || sup.length() != ninc),
            "Standard_DimensionError: math_FunctionSetRoot::Perform"
        );
        let mut change_direction = false;
        let mut sort;
        let mut is_new_sol = false;
        let mut good;
        let mut verif;
        let mut stop;
        let eps_sqrt = 1.0e-16;
        let eps = 1.0e-32;
        let eps2 = 1.0e-64;
        let progres = 0.005;
        let mut f2 = 0.0f64;
        let mut previous_minimum;
        let mut dy = 0.0f64;
        let mut old_f;
        let mut ambda;
        let mut ambda2;
        let mut gnr1 = 0.0f64;
        let mut oldgr;
        let mut inv_length_max = Vector::new(1, ninc);
        let mut a_constraints = IntegerVector::new(1, ninc);
        for i in 1..=ninc {
            let s = sup[i].min(PRECISION_INFINITE);
            let n = inf[i].max(-PRECISION_INFINITE);
            inv_length_max[i] = 1. / ((s - n) / 4.).max(1.0e-9);
        }
        let mut dd = DirData {
            p0: Vector::new(1, ninc),
            dir: Vector::new(1, ninc),
            p: Vector::new(1, ninc),
            fv: Vector::new(1, neq),
        };
        let mut descente_iter;
        self.done = false;
        self.sol.assign(start);
        self.kount = 0;
        self.is_divergent = false;
        for i in 1..=ninc {
            self.is_divergent = self.is_divergent || self.sol[i] < inf[i] || self.sol[i] > sup[i];
        }
        if stop_on_divergent && self.is_divergent {
            return;
        }
        for i in 1..=ninc {
            if self.sol[i] <= inf[i] {
                self.sol[i] = inf[i];
            } else if self.sol[i] > sup[i] {
                self.sol[i] = sup[i];
            }
        }
        macro_rules! fdir_values {
            () => {
                dir_values(f, &self.sol, &mut self.ff, &mut self.df, &mut self.gh, &mut f2, &mut gnr1)
            };
        }
        macro_rules! divergence_check {
            () => {
                for i in 1..=ninc {
                    self.is_divergent = self.is_divergent || self.sol[i] < inf[i] || self.sol[i] > sup[i];
                }
                if stop_on_divergent && self.is_divergent {
                    return;
                }
            };
        }
        // Return with Done = false and the state number (when not stopped on divergence).
        macro_rules! fail_return {
            () => {{
                self.done = false;
                if !stop_on_divergent || !self.is_divergent {
                    self.state = f.get_state_number();
                }
                return;
            }};
        }
        // Return with Done = true, after updating F at Sol (jgv 31.08.2011).
        macro_rules! done_return {
            () => {{
                self.done = false;
                if !stop_on_divergent || !self.is_divergent {
                    self.done = true;
                    f.value(&self.sol, &mut self.ff);
                    self.state = f.get_state_number();
                }
                return;
            }};
        }
        if !fdir_values!() {
            fail_return!();
        }
        ambda2 = gnr1;
        self.save[0] = f2.max(eps_sqrt);
        let a_tol_func = crate::poly::epsilon(f2);
        if f2 <= eps || gnr1 <= eps2 {
            self.done = false;
            if !stop_on_divergent || !self.is_divergent {
                self.done = true;
                self.state = f.get_state_number();
            }
            return;
        }
        self.kount = 1;
        while self.kount <= self.itermax {
            previous_minimum = f2;
            oldgr = gnr1;
            self.previous_solution.assign(&self.sol);
            self.sol_save.assign(&self.sol);
            search_direction(&self.df, &self.gh, &self.ff, change_direction, &inv_length_max, &mut self.dh, &mut dy);
            if dy.abs() <= eps {
                done_return!();
            }
            if change_direction {
                ambda = ambda2 / dy.abs().sqrt();
                if ambda > 1.0 {
                    ambda = 1.0;
                }
            } else {
                ambda = 1.0;
                ambda2 = 0.5 * ambda / self.dh.norm();
            }
            for i in self.sol.lower()..=self.sol.upper() {
                self.sol[i] += ambda * self.dh[i];
            }
            divergence_check!();
            sort = bounds(
                inf,
                sup,
                &self.tol,
                &mut self.sol,
                &self.sol_save,
                &mut a_constraints,
                &mut self.delta,
                &mut is_new_sol,
            );
            self.dh_save.assign(&self.gh);
            if is_new_sol && !fdir_values!() {
                fail_return!();
            }
            if f2 <= eps || gnr1 <= eps2 {
                done_return!();
            }
            if sort || (f2 / previous_minimum > progres) {
                dy = self.gh.dot(&self.dh);
                old_f = previous_minimum;
                stop = false;
                good = false;
                descente_iter = 0;
                let mut sortbis;
                if !sort {
                    while (f2 / previous_minimum > progres) && !stop {
                        if f2 < old_f && dy < 0.0 {
                            descente_iter += 1;
                            self.sol_save.assign(&self.sol);
                            old_f = f2;
                            for i in self.sol.lower()..=self.sol.upper() {
                                self.sol[i] += ambda * self.dh[i];
                            }
                            divergence_check!();
                            stop = bounds(
                                inf,
                                sup,
                                &self.tol,
                                &mut self.sol,
                                &self.sol_save,
                                &mut a_constraints,
                                &mut self.delta,
                                &mut is_new_sol,
                            );
                            ambda *= 1.7;
                        } else {
                            if f2 >= old_f || f2 >= previous_minimum {
                                good = false;
                                if descente_iter == 0 {
                                    descente_iter += 1;
                                    good = minimize_direction2(
                                        &self.sol_save,
                                        &mut self.delta,
                                        old_f,
                                        f2,
                                        &self.dh_save,
                                        &self.gh,
                                        &self.tol,
                                        &mut dd,
                                        f,
                                    );
                                } else if change_direction || descente_iter > 1 || old_f > previous_minimum {
                                    descente_iter += 1;
                                    good = minimize_direction3(
                                        &self.previous_solution,
                                        &self.sol_save,
                                        &self.sol,
                                        old_f,
                                        &mut self.delta,
                                        &self.tol,
                                        &mut dd,
                                        f,
                                    );
                                }
                                if !good {
                                    self.sol.assign(&self.sol_save);
                                    f2 = old_f;
                                } else {
                                    self.sol.assign(&self.sol_save.added(&self.delta));
                                    divergence_check!();
                                    // Overwritten below (OCCT sets Sort, then rejects the boundary point).
                                    let _ = bounds(
                                        inf,
                                        sup,
                                        &self.tol,
                                        &mut self.sol,
                                        &self.sol_save,
                                        &mut a_constraints,
                                        &mut self.delta,
                                        &mut is_new_sol,
                                    );
                                }
                                sort = false;
                            }
                            stop = true;
                        }
                        self.dh_save.assign(&self.gh);
                        if is_new_sol && !fdir_values!() {
                            fail_return!();
                        }
                        dy = self.gh.dot(&self.dh);
                        if dy.abs() <= eps {
                            if f2 > old_f {
                                self.sol.assign(&self.sol_save);
                            }
                            done_return!();
                        }
                        if descente_iter >= 100 {
                            stop = true;
                        }
                    }
                }
                if sort {
                    stop = f2 > 1.001 * old_f;
                    sortbis = sort;
                    descente_iter = 0;
                    while sortbis && ((f2 < old_f) || (descente_iter == 0)) && !stop {
                        descente_iter += 1;
                        self.sol_save.assign(&self.sol);
                        old_f = f2;
                        search_direction_constrained(
                            &self.df,
                            &self.gh,
                            &self.ff,
                            &a_constraints,
                            change_direction,
                            &inv_length_max,
                            &mut self.dh,
                            &mut dy,
                        );
                        if dy < -eps {
                            if change_direction {
                                ambda = ambda2 / (-dy).sqrt();
                                if ambda > 1.0 {
                                    ambda = 1.0;
                                }
                            } else {
                                ambda = 1.0;
                                // OCCT stores this and overwrites it below without reading it.
                                #[allow(unused_assignments)]
                                {
                                    ambda2 = 0.5 * ambda / self.dh.norm();
                                }
                            }
                            for i in self.sol.lower()..=self.sol.upper() {
                                self.sol[i] += ambda * self.dh[i];
                            }
                            divergence_check!();
                            sortbis = bounds(
                                inf,
                                sup,
                                &self.tol,
                                &mut self.sol,
                                &self.sol_save,
                                &mut a_constraints,
                                &mut self.delta,
                                &mut is_new_sol,
                            );
                            self.dh_save.assign(&self.gh);
                            if is_new_sol && !fdir_values!() {
                                fail_return!();
                            }
                            ambda2 = gnr1;
                        } else {
                            stop = true;
                        }
                        while (f2 / previous_minimum > progres) && (f2 < old_f) && !stop {
                            descente_iter += 1;
                            if f2 < old_f && dy < 0.0 {
                                self.sol_save.assign(&self.sol);
                                old_f = f2;
                                for i in self.sol.lower()..=self.sol.upper() {
                                    self.sol[i] += ambda * self.dh[i];
                                }
                                divergence_check!();
                                sortbis = bounds(
                                    inf,
                                    sup,
                                    &self.tol,
                                    &mut self.sol,
                                    &self.sol_save,
                                    &mut a_constraints,
                                    &mut self.delta,
                                    &mut is_new_sol,
                                );
                            }
                            self.dh_save.assign(&self.gh);
                            if is_new_sol && !fdir_values!() {
                                fail_return!();
                            }
                            ambda2 = gnr1;
                            dy = self.gh.dot(&self.dh);
                            stop = (dy >= 0.) || (descente_iter >= 10) || sortbis;
                        }
                        stop = (dy >= 0.) || (descente_iter >= 10);
                    }
                    if ((f2 / previous_minimum > progres) && (f2 >= old_f)) || (f2 >= previous_minimum) {
                        good = minimize_direction2(
                            &self.sol_save,
                            &mut self.delta,
                            old_f,
                            f2,
                            &self.dh_save,
                            &self.gh,
                            &self.tol,
                            &mut dd,
                            f,
                        );
                        if !good {
                            self.sol.assign(&self.sol_save);
                        } else {
                            self.sol.assign(&self.sol_save.added(&self.delta));
                            divergence_check!();
                            let _ = bounds(
                                inf,
                                sup,
                                &self.tol,
                                &mut self.sol,
                                &self.sol_save,
                                &mut a_constraints,
                                &mut self.delta,
                                &mut is_new_sol,
                            );
                            if is_new_sol && !fdir_values!() {
                                fail_return!();
                            }
                        }
                        dy = self.gh.dot(&self.dh);
                    }
                }
                let _ = (good, sort);
            }
            // Stopping tests.
            let k = self.kount;
            self.save[k] = f2;
            if change_direction {
                verif = true;
            } else {
                verif = false;
                if k > 1 {
                    if self.save[k - 1] < 1.0e-4 * self.save[k - 2] {
                        verif = true;
                    }
                } else {
                    verif = f2 < 1.0e-6 * self.save[0];
                }
            }
            if verif {
                for i in self.delta.lower()..=self.delta.upper() {
                    self.delta[i] = self.previous_solution[i] - self.sol[i];
                }
                if self.is_solution_reached() {
                    if previous_minimum < f2 {
                        self.sol.assign(&self.sol_save);
                    }
                    done_return!();
                }
            }
            if (f2 - previous_minimum) <= a_tol_func {
                if k > 5 {
                    if f2 >= 0.95 * self.save[k - 5] {
                        if !change_direction {
                            change_direction = true;
                        } else {
                            self.done = false;
                            if !stop_on_divergent || !self.is_divergent {
                                self.done = true;
                                self.state = f.get_state_number();
                            }
                            return;
                        }
                    } else {
                        change_direction = false;
                    }
                } else {
                    change_direction = false;
                }
                if (gnr1 > 0.9 * oldgr) && (f2 > 0.5 * previous_minimum) {
                    change_direction = true;
                }
                if !change_direction && !verif {
                    for i in self.delta.lower()..=self.delta.upper() {
                        self.delta[i] = self.previous_solution[i] - self.sol[i];
                    }
                    if self.is_solution_reached() {
                        done_return!();
                    }
                }
            } else if !change_direction {
                change_direction = true;
                self.sol.assign(&self.previous_solution);
                if !fdir_values!() {
                    fail_return!();
                }
            } else {
                if !stop_on_divergent || !self.is_divergent {
                    self.state = f.get_state_number();
                }
                return;
            }
            self.kount += 1;
        }
        if !stop_on_divergent || !self.is_divergent {
            self.state = f.get_state_number();
        }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.kount)
    }
    pub fn state_number(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.state)
    }
    pub fn root(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.sol)
    }
    pub fn derivative(&self) -> Result<&Matrix> {
        not_done_if(!self.done)?;
        Ok(&self.df)
    }
    pub fn function_set_errors(&self) -> Result<&Vector> {
        not_done_if(!self.done)?;
        Ok(&self.delta)
    }
    pub fn is_divergent(&self) -> bool {
        self.is_divergent
    }
}
