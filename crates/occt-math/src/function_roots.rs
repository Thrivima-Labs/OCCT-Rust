//! math_FunctionRoots (OCCT 8.0.2 `math_FunctionRoots.cxx`, the active MATH_FUNCTIONROOTS_NEWCODE path): all
//! roots of f(x) = K on [A, B] by sampling, Brent refinement with a final Newton polish on sign changes, zero
//! samples, end points, and a finer search near sampled extrema that may touch the axis.

use crate::error::{not_done_if, Error, Result};
use crate::function::{Function, FunctionWithDerivative};
use crate::roots1d::BracketedRoot;

const ITMAX: i32 = 100;
const EPSEPS: f64 = 2e-14;

/// DerivFunction: f' seen as a math_Function.
struct DerivFunction<'a, F: FunctionWithDerivative + ?Sized> {
    f: &'a mut F,
}

impl<F: FunctionWithDerivative + ?Sized> Function for DerivFunction<'_, F> {
    fn value(&mut self, x: f64, fval: &mut f64) -> bool {
        self.f.derivative(x, fval)
    }
}

fn append_root<F: FunctionWithDerivative + ?Sized>(
    sol: &mut Vec<f64>,
    states: &mut Vec<i32>,
    x: f64,
    f: &mut F,
    dx: f64,
) {
    let n = sol.len();
    let mut t = 0.0;
    if n == 0 {
        sol.push(x);
        f.value(x, &mut t);
        states.push(f.get_state_number());
    } else {
        let mut i = 1;
        let mut pl = n + 1;
        while i <= n {
            t = sol[i - 1];
            if t >= x {
                pl = i;
                i = n;
            }
            if (x - t).abs() <= dx {
                pl = 0;
                i = n;
            }
            i += 1;
        }
        if pl > n {
            sol.push(x);
            f.value(x, &mut t);
            states.push(f.get_state_number());
        } else if pl > 0 {
            sol.insert(pl - 1, x);
            f.value(x, &mut t);
            states.insert(pl - 1, f.get_state_number());
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn solve<F: FunctionWithDerivative + ?Sized>(
    f: &mut F,
    k: f64,
    x1: f64,
    y1: f64,
    x2: f64,
    y2: f64,
    tol: f64,
    dx: f64,
    sol: &mut Vec<f64>,
    states: &mut Vec<i32>,
) {
    let tols2 = 0.5 * tol;
    let (mut d, mut e) = (0.0f64, 0.0f64);
    let mut a = x1;
    let mut b = x2;
    let mut c = x2;
    let mut fa = y1;
    let mut fb = y2;
    let mut fc = y2;
    for _iter in 1..=ITMAX {
        if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = EPSEPS * b.abs() + tols2;
        let xm = 0.5 * (c - b);
        if xm.abs() < tol1 || fb == 0.0 {
            // A few Newton iterations to polish.
            let mut xp = b;
            let (mut yp, mut dp) = (0.0, 0.0);
            let mut itern = 5;
            loop {
                let mut ok = f.values(xp, &mut yp, &mut dp);
                if ok {
                    ok = false;
                    if dp > 1e-10 || dp < -1e-10 {
                        xp -= (yp - k) / dp;
                    }
                    if xp <= x2 && xp >= x1 {
                        f.value(xp, &mut yp);
                        yp -= k;
                        if yp.abs() < fb.abs() {
                            b = xp;
                            fb = yp;
                            ok = true;
                        }
                    }
                }
                itern -= 1;
                if !(ok && itern >= 0) {
                    break;
                }
            }
            append_root(sol, states, b, f, dx);
            return;
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q);
            if a == c {
                p = xm * s;
                p += p;
                q = 1.0 - s;
            } else {
                q = fa / fc;
                let r = fb / fc;
                p = s * ((xm + xm) * q * (q - r) - (b - a) * (r - 1.0));
                q = (q - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            }
            p = p.abs();
            let min1 = 3.0 * xm * q - (tol1 * q).abs();
            let min2 = (e * q).abs();
            if (p + p) < (if min1 < min2 { min1 } else { min2 }) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        if d.abs() > tol1 {
            b += d;
        } else if xm >= 0.0 {
            b += tol1.abs();
        } else {
            b += -tol1.abs();
        }
        f.value(b, &mut fb);
        fb -= k;
    }
}

/// math_FunctionRoots
#[derive(Clone, Debug)]
pub struct FunctionRoots {
    done: bool,
    all_null: bool,
    sol: Vec<f64>,
    states: Vec<i32>,
}

impl FunctionRoots {
    /// math_FunctionRoots(F, A, B, NbSample, EpsX = 0, EpsF = 0, EpsNull = 0, K = 0)
    #[allow(clippy::too_many_arguments)]
    pub fn new<F: FunctionWithDerivative + ?Sized>(
        f: &mut F,
        a: f64,
        b: f64,
        nb_sample: i32,
        eps_x_in: f64,
        eps_f: f64,
        eps_null: f64,
        k: f64,
    ) -> Self {
        let mut r = FunctionRoots { done: true, all_null: false, sol: Vec::new(), states: Vec::new() };
        let (sol, states) = (&mut r.sol, &mut r.states);
        let mut x0 = a;
        let mut xn = b;
        let mut n = nb_sample;
        if b < a {
            x0 = b;
            xn = a;
        }
        n *= 2;
        if n < 20 {
            n = 20;
        }
        let mut eps_x = eps_x_in;
        let delta_u = x0.abs() + xn.abs();
        let neps_x = 0.0000000001 * delta_u;
        if eps_x < neps_x {
            eps_x = neps_x;
        }
        let nu = n as usize;
        let mut x = x0;
        let dx = (xn - x0) / n as f64;
        let mut ptrval = vec![0.0f64; nu + 1];
        let mut nvalid: i32 = -1;
        let mut aux = 0.0;
        for _i in 0..=n {
            if x > xn {
                x = xn;
            }
            if f.value(x, &mut aux) {
                nvalid += 1;
                ptrval[nvalid as usize] = aux - k;
            }
            x += dx;
        }
        if nvalid < n {
            r.done = false;
            return r;
        }
        let mut all_null = true;
        let mut i = 0;
        while all_null && i <= nu {
            if ptrval[i] > eps_null || ptrval[i] < -eps_null {
                all_null = false;
            }
            i += 1;
        }
        r.all_null = all_null;
        if all_null {
            return r;
        }
        let tol = eps_x;
        // Strict sign changes between samples.
        x = x0;
        for i in 0..nu {
            let ip1 = i + 1;
            let mut x2 = x + dx;
            if x2 > xn {
                x2 = xn;
            }
            if ptrval[i] < 0.0 {
                if ptrval[ip1] > 0.0 {
                    solve(f, k, x, ptrval[i], x2, ptrval[ip1], tol, neps_x, sol, states);
                }
            } else if ptrval[ip1] < 0.0 {
                solve(f, k, x, ptrval[i], x2, ptrval[ip1], tol, neps_x, sol, states);
            }
            x += dx;
        }
        // Samples where f = K exactly.
        for i in 0..=nu {
            if ptrval[i] == 0.0 {
                let mut x = x0 + i as f64 * dx;
                if x > xn {
                    x = xn;
                }
                let mut u0 = dx * 0.5;
                let mut u1 = x + u0;
                u0 += x;
                if u0 < x0 {
                    u0 = x0;
                }
                if u0 > xn {
                    u0 = xn;
                }
                if u1 < x0 {
                    u1 = x0;
                }
                if u1 > xn {
                    u1 = xn;
                }
                let (mut y0, mut y1) = (0.0, 0.0);
                f.value(u0, &mut y0);
                y0 -= k;
                f.value(u1, &mut y1);
                y1 -= k;
                if y0 * y1 < 0.0 {
                    solve(f, k, u0, y0, u1, y1, tol, neps_x, sol, states);
                } else if y0 != 0.0 || y1 != 0.0 {
                    append_root(sol, states, x, f, neps_x);
                }
            }
        }
        // End points.
        if ptrval[0] <= eps_f && ptrval[0] >= -eps_f {
            append_root(sol, states, x0, f, neps_x);
        }
        if ptrval[nu] <= eps_f && ptrval[nu] >= -eps_f {
            append_root(sol, states, xn, f, neps_x);
        }
        // Sampled extrema (positive minimum or negative maximum) that may reach the axis.
        let majdx = 5.0 * dx;
        let mut im1 = 0usize;
        let mut ip1 = 2usize;
        let mut xm = x0 + dx;
        let (mut ym, mut dym) = (0.0, 0.0);
        for i in 1..nu {
            let mut rediscr = false;
            if xm > xn {
                xm = xn;
            }
            if ptrval[i] > 0.0 {
                if ptrval[im1] > ptrval[i] && ptrval[ip1] > ptrval[i] {
                    let mut xm1 = xm - dx;
                    if xm1 < x0 {
                        xm1 = x0;
                    }
                    f.values(xm1, &mut ym, &mut dym);
                    ym -= k;
                    if dym < -1e-10 || dym > 1e-10 {
                        let t = ym / dym;
                        if t < majdx && t > -majdx {
                            rediscr = true;
                        }
                    }
                    if !rediscr {
                        let mut xp1 = xm + dx;
                        if xp1 > xn {
                            xp1 = xn;
                        }
                        f.values(xp1, &mut ym, &mut dym);
                        ym -= k;
                        if dym < -1e-10 || dym > 1e-10 {
                            let t = ym / dym;
                            if t < majdx && t > -majdx {
                                rediscr = true;
                            }
                        }
                    }
                }
            } else if ptrval[i] < 0.0 && ptrval[im1] < ptrval[i] && ptrval[ip1] < ptrval[i] {
                // OCCT estimates from x(i-1) twice here (the second was meant to be x(i+1)).
                for _ in 0..2 {
                    if rediscr {
                        break;
                    }
                    let mut xm1 = xm - dx;
                    if xm1 < x0 {
                        xm1 = x0;
                    }
                    f.values(xm1, &mut ym, &mut dym);
                    ym -= k;
                    if dym > 1e-10 || dym < -1e-10 {
                        let t = ym / dym;
                        if t < majdx && t > -majdx {
                            rediscr = true;
                        }
                    }
                }
            }
            if rediscr {
                let mut x0r = xm - dx;
                let mut x3 = xm + dx;
                if x0r < x0 {
                    x0r = x0;
                }
                if x3 > xn {
                    x3 = xn;
                }
                let (mut sol_x1, mut sol_x2) = (0., 0.);
                let (mut val1, mut val2) = (0., 0.);
                let (mut der1, mut der2) = (0., 0.);
                let mut is_sol1 = false;
                let mut is_sol2 = false;
                // Minimum of |F| between x0 and x3 as a zero of F'.
                let br = BracketedRoot::new(&mut DerivFunction { f: &mut *f }, x0r, x3, eps_x_in, 100, 1.0e-12);
                if br.is_done() {
                    sol_x1 = br.root().unwrap();
                    f.value(sol_x1, &mut val1);
                    val1 = val1.abs();
                    if val1 < eps_f {
                        is_sol1 = true;
                        der1 = br.value().unwrap();
                    }
                }
                // Golden section search for the extremum between x0 and x3.
                let rr = 0.61803399;
                let cc = 1.0 - rr;
                let tol_cr = neps_x * 10.0;
                let mut f0 = ptrval[im1];
                let mut f3 = ptrval[ip1];
                let recherche_minimum = f0 > 0.0;
                let (mut x1, mut x2);
                if (x3 - xm).abs() > (x0r - xm).abs() {
                    x1 = xm;
                    x2 = xm + cc * (x3 - xm);
                } else {
                    x2 = xm;
                    x1 = xm - cc * (xm - x0r);
                }
                let (mut f1, mut f2) = (0.0, 0.0);
                f.value(x1, &mut f1);
                f1 -= k;
                f.value(x2, &mut f2);
                f2 -= k;
                let tol_x = 0.001 * neps_x;
                while (x3 - x0r).abs() > tol_cr * (x1.abs() + x2.abs()) && (x1 - x2).abs() > tol_x {
                    let go_right = if recherche_minimum { f2 < f1 } else { f2 > f1 };
                    if go_right {
                        x0r = x1;
                        x1 = x2;
                        x2 = rr * x1 + cc * x3;
                        f0 = f1;
                        f1 = f2;
                        f.value(x2, &mut f2);
                        f2 -= k;
                    } else {
                        x3 = x2;
                        x2 = x1;
                        x1 = rr * x2 + cc * x0r;
                        f3 = f2;
                        f2 = f1;
                        f.value(x1, &mut f1);
                        f1 -= k;
                    }
                    if f1 * f0 < 0.0 {
                        solve(f, k, x0r, f0, x1, f1, tol, neps_x, sol, states);
                    }
                    if f2 * f3 < 0.0 {
                        solve(f, k, x2, f2, x3, f3, tol, neps_x, sol, states);
                    }
                }
                if (recherche_minimum && f1 < f2) || (!recherche_minimum && f1 > f2) {
                    if f1.abs() < eps_f {
                        is_sol2 = true;
                        sol_x2 = x1;
                        val2 = f1.abs();
                    }
                } else if f2.abs() < eps_f {
                    is_sol2 = true;
                    sol_x2 = x2;
                    val2 = f2.abs();
                }
                if is_sol1 && is_sol2 {
                    if val2 - val1 > eps_f {
                        append_root(sol, states, sol_x1, f, neps_x);
                    } else if val1 - val2 > eps_f {
                        append_root(sol, states, sol_x2, f, neps_x);
                    } else {
                        der1 = der1.abs();
                        f.derivative(sol_x2, &mut der2);
                        der2 = der2.abs();
                        if der1 < der2 {
                            append_root(sol, states, sol_x1, f, neps_x);
                        } else {
                            append_root(sol, states, sol_x2, f, neps_x);
                        }
                    }
                } else if is_sol1 {
                    append_root(sol, states, sol_x1, f, neps_x);
                } else if is_sol2 {
                    append_root(sol, states, sol_x2, f, neps_x);
                }
            }
            xm += dx;
            im1 += 1;
            ip1 += 1;
        }
        r
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// IsAllNull(): the function stays within EpsNull of K at every sample.
    pub fn is_all_null(&self) -> Result<bool> {
        not_done_if(!self.done)?;
        Ok(self.all_null)
    }
    pub fn nb_solutions(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.sol.len() as i32)
    }
    /// Value(i), 1-based.
    pub fn value(&self, i: i32) -> Result<f64> {
        not_done_if(!self.done)?;
        if i < 1 || i as usize > self.sol.len() {
            return Err(Error::Range);
        }
        Ok(self.sol[(i - 1) as usize])
    }
    /// StateNumber(i), 1-based.
    pub fn state_number(&self, i: i32) -> Result<i32> {
        not_done_if(!self.done)?;
        if i < 1 || i as usize > self.states.len() {
            return Err(Error::Range);
        }
        Ok(self.states[(i - 1) as usize])
    }
    pub fn roots(&self) -> &[f64] {
        &self.sol
    }
}
