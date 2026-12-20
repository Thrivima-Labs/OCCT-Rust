//! math_GlobOptMin (OCCT 8.0.2 FoundationClasses/TKMath/math/math_GlobOptMin.cxx): global minimum of a
//! Lipschitz function on a box, by the Evtushenko / Shubert-Piyavsky covering with local polishing
//! (math_NewtonMinimum, then math_BFGS, then math_Powell).
//!
//! The function is passed to each call instead of being held (OCCT keeps a pointer). OCCT picks the local solvers
//! by `dynamic_cast` on the function; here the caller says what the function provides with [`FuncKind`].
//!
//! Above 200 stored solutions OCCT switches `isStored` to a cell filter whose answer is always "not stored"
//! (it only fills the filter): that branch returns `false` here too, without the filter.

use occt_gp::precision;
use occt_math::{Bfgs, Matrix, MultipleVarFunctionWithHessian, NewtonMinimum, Powell, Vector};

/// What the function implements (OCCT's dynamic_cast targets).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FuncKind {
    /// math_MultipleVarFunction only: Powell.
    Value,
    /// math_MultipleVarFunctionWithGradient: BFGS then Powell.
    Gradient,
    /// math_MultipleVarFunctionWithHessian: Newton, BFGS, Powell.
    Hessian,
}

#[inline]
fn min(a: f64, b: f64) -> f64 {
    // std::min
    if b < a {
        b
    } else {
        a
    }
}
#[inline]
fn max(a: f64, b: f64) -> f64 {
    // std::max
    if a < b {
        b
    } else {
        a
    }
}

fn distance_to_border(x: &Vector, lo: &Vector, hi: &Vector) -> f64 {
    let mut d = f64::MAX;
    for i in lo.lower()..=lo.upper() {
        let d1 = (x[i] - lo[i]).abs();
        let d2 = (x[i] - hi[i]).abs();
        d = min(d, min(d1, d2));
    }
    d
}

/// math_VectorBase::Divided: multiplied by the inverse.
#[inline]
fn divided(v: &Vector, s: f64) -> Vector {
    v.multiplied(1.0 / s)
}

pub struct GlobOptMin {
    kind: FuncKind,
    n: i32,
    a: Vector,
    b: Vector,
    glob_a: Vector,
    glob_b: Vector,
    tol: f64,
    same_tol: f64,
    c: f64,
    init_c: f64,
    is_find_single_solution: bool,
    functional_minimal_value: f64,
    is_const_locked: bool,
    done: bool,
    y: Vec<f64>,
    sol_count: i32,
    z: f64,
    e1: f64,
    e2: f64,
    e3: f64,
    x: Vector,
    tmp: Vector,
    v: Vector,
    max_v: Vector,
    last_step: f64,
    min_cell_filter_sol: i32,
    cont: i32,
    f: f64,
}

impl GlobOptMin {
    /// math_GlobOptMin(theFunc, theA, theB, theC, theDiscretizationTol, theSameTol)
    pub fn new<F: MultipleVarFunctionWithHessian + ?Sized>(
        func: &mut F,
        kind: FuncKind,
        a: &Vector,
        b: &Vector,
        c: f64,
        discretization_tol: f64,
        same_tol: f64,
    ) -> GlobOptMin {
        let n = func.nb_variables();
        let mut g = GlobOptMin {
            kind,
            n,
            a: Vector::new(1, n),
            b: Vector::new(1, n),
            glob_a: Vector::new(1, n),
            glob_b: Vector::new(1, n),
            tol: discretization_tol,
            same_tol,
            c,
            init_c: c,
            is_find_single_solution: false,
            functional_minimal_value: -precision::infinite(),
            is_const_locked: false,
            done: false,
            y: Vec::new(),
            sol_count: 0,
            z: -1.0,
            e1: 0.0,
            e2: 0.0,
            e3: 0.0,
            x: Vector::new(1, n),
            tmp: Vector::new(1, n),
            v: Vector::new(1, n),
            max_v: Vector::new(1, n),
            last_step: 0.0,
            min_cell_filter_sol: 0,
            cont: 2,
            f: precision::infinite(),
        };
        for i in 1..=n {
            g.glob_a[i] = a[i];
            g.glob_b[i] = b[i];
            g.a[i] = a[i];
            g.b[i] = b[i];
        }
        for i in 1..=n {
            g.max_v[i] = (g.b[i] - g.a[i]) / 3.0;
        }
        let max_square_search_sol = 200;
        let sol_nb = 3.0f64.powf(n as f64) as i32;
        g.min_cell_filter_sol = (2 * sol_nb).max(max_square_search_sol);
        g.compute_init_sol(func);
        g.done = false;
        g
    }

    pub fn set_local_params(&mut self, la: &Vector, lb: &Vector) {
        self.z = -1.0;
        for i in 1..=self.n {
            self.a[i] = la[i];
            self.b[i] = lb[i];
        }
        for i in 1..=self.n {
            self.max_v[i] = (self.b[i] - self.a[i]) / 3.0;
        }
        self.done = false;
    }

    pub fn set_tol(&mut self, discretization_tol: f64, same_tol: f64) {
        self.tol = discretization_tol;
        self.same_tol = same_tol;
    }
    pub fn set_continuity(&mut self, c: i32) {
        self.cont = c;
    }
    pub fn set_functional_minimal_value(&mut self, v: f64) {
        self.functional_minimal_value = v;
    }
    pub fn set_lip_const_state(&mut self, f: bool) {
        self.is_const_locked = f;
    }
    pub fn get_f(&self) -> f64 {
        self.f
    }
    pub fn nb_extrema(&self) -> i32 {
        self.sol_count
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// Points(theIndex, theSol)
    pub fn point(&self, index: i32) -> Vector {
        let mut s = Vector::new(1, self.n);
        for j in 1..=self.n {
            s[j] = self.y[((index - 1) * self.n + j - 1) as usize];
        }
        s
    }

    pub fn perform<F: MultipleVarFunctionWithHessian + ?Sized>(&mut self, func: &mut F, single: bool) {
        self.done = false;
        let mut min_length = f64::MAX;
        let mut max_length = -f64::MAX;
        for i in 1..=self.n {
            let cur = self.b[i] - self.a[i];
            if cur < min_length {
                min_length = cur;
            }
            if cur > max_length {
                max_length = cur;
            }
            self.v[i] = 0.0;
        }
        if min_length < precision::p_confusion() {
            return;
        }
        if !self.is_const_locked {
            self.compute_initial_values(func);
        }
        self.e1 = min_length * self.tol;
        self.e2 = max_length * self.tol;
        self.is_find_single_solution = single;
        if single {
            self.e3 = 0.0;
        } else if self.c > 1.0 {
            self.e3 = -max_length * self.tol / 4.0;
        } else {
            self.e3 = -max_length * self.tol * self.c / 4.0;
        }
        if self.check_functional_stop_criteria() {
            self.done = true;
            return;
        }
        self.last_step = 0.0;
        self.compute_global_extremum(func, self.n);
        self.done = true;
    }

    /// computeLocalExtremum(thePnt, theVal, theOutPnt). With `alias`, thePnt and theOutPnt are the same vector
    /// (ComputeInitSol): each solver then starts where the previous one stopped.
    fn compute_local_extremum<F: MultipleVarFunctionWithHessian + ?Sized>(
        &self,
        func: &mut F,
        pnt: &Vector,
        val: &mut f64,
        out: &mut Vector,
        alias: bool,
    ) -> bool {
        let mut start = pnt.clone();
        if self.cont >= 2 && self.kind == FuncKind::Hessian {
            let mut nm = NewtonMinimum::new(func, precision::confusion(), 40, 1.0e-6, true);
            nm.set_boundary(&self.glob_a, &self.glob_b);
            nm.perform(func, &start);
            if nm.is_done() {
                out.assign(nm.location().expect("done"));
                *val = nm.minimum().expect("done");
                if alias {
                    start.assign(out);
                }
                if self.is_inside(out) {
                    return true;
                }
            }
        }
        if self.cont >= 1 && self.kind != FuncKind::Value {
            let mut bfgs = Bfgs::new(func.nb_variables(), 1.0e-8, 200, 1.0e-12);
            bfgs.set_boundary(&self.glob_a, &self.glob_b);
            bfgs.perform(func, &start);
            if bfgs.is_done() {
                out.assign(bfgs.location().expect("done"));
                *val = bfgs.minimum().expect("done");
                if alias {
                    start.assign(out);
                }
                if self.is_inside(out) {
                    return true;
                }
            }
        }
        let mut m = Matrix::with_value(1, self.n, 1, self.n, 0.0);
        for i in 1..=self.n {
            m[(i, i)] = 1.0;
        }
        let mut powell = Powell::new(func, 1e-10, 200, 1.0e-12);
        powell.perform(func, &start, &m);
        if powell.is_done() {
            out.assign(powell.location().expect("done"));
            *val = powell.minimum().expect("done");
            if self.is_inside(out) {
                return true;
            }
        }
        false
    }

    fn compute_initial_values<F: MultipleVarFunctionWithHessian + ?Sized>(&mut self, func: &mut F) {
        let min_lc = 0.01;
        let max_lc = 1000.;
        let min_eps = 0.1;
        let max_eps = 100.;
        let mut cur_pnt;
        let mut cur_val = f64::MAX;
        let mut lip_const = 0.0f64;
        let mut prev_val_diag = 0.0;
        let pnt_nb = 13;
        func.value(&self.a, &mut prev_val_diag);
        let mut prev_val_proj = prev_val_diag;
        let ba = self.b.subtracted(&self.a);
        let step = ba.norm() / pnt_nb as f64;
        let param_step = divided(&ba, pnt_nb as f64);
        for i in 1..=pnt_nb {
            cur_pnt = self.a.added(&param_step.multiplied(i as f64));
            func.value(&cur_pnt, &mut cur_val);
            lip_const = max((cur_val - prev_val_diag).abs(), lip_const);
            prev_val_diag = cur_val;
            cur_pnt[1] = self.a[1];
            func.value(&cur_pnt, &mut cur_val);
            lip_const = max((cur_val - prev_val_proj).abs(), lip_const);
            prev_val_proj = cur_val;
        }
        self.c = self.init_c;
        lip_const *= (self.n as f64).sqrt() / step;
        if lip_const < self.c * min_eps {
            self.c = max(lip_const * min_eps, min_lc);
        } else if lip_const > self.c * max_eps {
            self.c = min(self.c * max_eps, max_lc);
        }
    }

    fn compute_global_extremum<F: MultipleVarFunctionWithHessian + ?Sized>(&mut self, func: &mut F, j: i32) {
        let mut d = f64::MAX;
        let mut prev_val;
        let mut val = f64::MAX;
        let mut is_inside;
        let mut is_reached = false;
        self.x[j] = self.a[j] + self.e1;
        while !is_reached {
            if self.x[j] > self.b[j] {
                self.x[j] = self.b[j];
                is_reached = true;
            }
            if self.check_functional_stop_criteria() {
                return;
            }
            if j == 1 {
                is_inside = false;
                prev_val = d;
                func.value(&self.x, &mut d);
                let r1 = (d + self.z * self.c * self.last_step - self.f) * self.z;
                let r2 = ((d + prev_val - self.c * self.last_step) * 0.5 - self.f) * self.z;
                let r = min(r1, r2);
                if r > self.e3 {
                    let save = self.x[1];
                    let mut param = (2.0 * self.x[1] - self.v[1]) * 0.5 + (prev_val - d) * 0.5 / self.c;
                    if precision::is_infinite(prev_val) {
                        param = self.x[1] - self.v[1] * 0.5;
                    }
                    self.x[1] = param;
                    let mut aval = 0.0;
                    func.value(&self.x, &mut aval);
                    self.x[1] = save;
                    if (aval < d && aval < prev_val) || distance_to_border(&self.x, &self.a, &self.b) < self.e1 {
                        let x = self.x.clone();
                        let mut tmp = self.tmp.clone();
                        is_inside = self.compute_local_extremum(func, &x, &mut val, &mut tmp, false);
                        self.tmp = tmp;
                    }
                }
                let use_local = is_inside && (val < d);
                let best_value = if use_local { val } else { d };
                let best_point = if use_local { self.tmp.clone() } else { self.x.clone() };
                self.check_add_candidate(&best_point, best_value);
                if self.check_functional_stop_criteria() {
                    return;
                }
                self.v[1] = min(self.e2 + (self.f - d).abs() / self.c, self.max_v[1]);
                self.last_step = self.v[1];
            } else {
                self.v[j] = f64::MAX / 2.0;
                self.compute_global_extremum(func, j - 1);
                for i in 1..j {
                    self.v[i] = 0.0;
                }
            }
            if j < self.n {
                let upper = max(self.v[j], self.e2);
                if self.v[j + 1] > upper {
                    if upper > self.max_v[j + 1] {
                        self.v[j + 1] = self.max_v[j + 1];
                    } else {
                        self.v[j + 1] = upper;
                    }
                }
            }
            self.x[j] += self.v[j];
        }
    }

    fn is_inside(&self, p: &Vector) -> bool {
        for i in 1..=self.n {
            if p[i] < self.glob_a[i] || p[i] > self.glob_b[i] {
                return false;
            }
        }
        true
    }

    fn is_stored(&self, p: &Vector) -> bool {
        let tol = self.b.subtracted(&self.a).multiplied(self.same_tol);
        if self.sol_count < self.min_cell_filter_sol {
            for i in 0..self.sol_count {
                let mut same = true;
                for j in 1..=self.n {
                    if (p[j] - self.y[(i * self.n + j - 1) as usize]).abs() > tol[j] {
                        same = false;
                        break;
                    }
                }
                if same {
                    return true;
                }
            }
        }
        false
    }

    fn check_functional_stop_criteria(&self) -> bool {
        self.is_find_single_solution && (self.f - self.functional_minimal_value).abs() < self.same_tol * 0.01
    }

    fn compute_init_sol<F: MultipleVarFunctionWithHessian + ?Sized>(&mut self, func: &mut F) {
        let mut val = 0.0;
        let mut pnt = self.glob_a.added(&self.glob_b).multiplied(0.5);
        func.value(&pnt, &mut val);
        self.check_add_candidate(&pnt, val);
        for i in 1..=3 {
            pnt = self.a.added(&divided(&self.b.subtracted(&self.a).multiplied((i - 1) as f64), 2.0));
            let start = pnt.clone();
            if self.compute_local_extremum(func, &start, &mut val, &mut pnt, true) {
                self.check_add_candidate(&pnt, val);
            }
        }
    }

    fn check_add_candidate(&mut self, p: &Vector, value: f64) {
        if (value - self.f).abs() < self.same_tol * 0.01 && !self.is_find_single_solution && !self.is_stored(p) {
            if (value - self.f) * self.z > 0.0 {
                self.f = value;
            }
            for j in 1..=self.n {
                self.y.push(p[j]);
            }
            self.sol_count += 1;
        }
        let delta = (value - self.f) * self.z;
        if delta > self.same_tol * 0.01 || (delta > 0.0 && self.is_find_single_solution) {
            self.f = value;
            self.y.clear();
            for j in 1..=self.n {
                self.y.push(p[j]);
            }
            self.sol_count = 1;
        }
    }
}
