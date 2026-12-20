//! One-dimensional minimisation of OCCT 8.0.2 math: math_BracketMinimum (`math_BracketMinimum.cxx/.lxx`) and
//! math_BrentMinimum (`math_BrentMinimum.cxx/.lxx`).

use crate::error::{not_done_if, Result};
use crate::function::Function;

const PRECISION_INFINITE: f64 = 2.0e100;
const PRECISION_PCONFUSION: f64 = 1.0e-7 * 0.01;

const GOLD: f64 = 1.618034;
const GLIMIT: f64 = 100.0;
const TINY: f64 = 1.0e-20;

/// math_BracketMinimum: finds a < b < c (or c < b < a) with f(b) below f(a) and f(c).
#[derive(Clone, Debug)]
pub struct BracketMinimum {
    done: bool,
    ax: f64,
    bx: f64,
    cx: f64,
    fax: f64,
    fbx: f64,
    fcx: f64,
    left: f64,
    right: f64,
    is_limited: bool,
    has_fa: bool,
    has_fb: bool,
}

impl BracketMinimum {
    /// math_BracketMinimum(A, B): set up, call `perform` later (after SetLimits/SetFA/SetFB if wanted).
    pub fn new(a: f64, b: f64) -> Self {
        BracketMinimum {
            done: false,
            ax: a,
            bx: b,
            cx: 0.,
            fax: 0.,
            fbx: 0.,
            fcx: 0.,
            left: -PRECISION_INFINITE,
            right: PRECISION_INFINITE,
            is_limited: false,
            has_fa: false,
            has_fb: false,
        }
    }
    /// math_BracketMinimum(F, A, B): runs at once.
    pub fn with_function<F: Function + ?Sized>(f: &mut F, a: f64, b: f64) -> Self {
        let mut s = Self::new(a, b);
        s.perform(f);
        s
    }
    /// math_BracketMinimum(F, A, B, FA)
    pub fn with_fa<F: Function + ?Sized>(f: &mut F, a: f64, b: f64, fa: f64) -> Self {
        let mut s = Self::new(a, b);
        s.set_fa(fa);
        s.perform(f);
        s
    }
    /// math_BracketMinimum(F, A, B, FA, FB)
    pub fn with_fa_fb<F: Function + ?Sized>(f: &mut F, a: f64, b: f64, fa: f64, fb: f64) -> Self {
        let mut s = Self::new(a, b);
        s.set_fa(fa);
        s.set_fb(fb);
        s.perform(f);
        s
    }
    pub fn set_limits(&mut self, left: f64, right: f64) {
        self.left = left;
        self.right = right;
        self.is_limited = true;
    }
    pub fn set_fa(&mut self, v: f64) {
        self.fax = v;
        self.has_fa = true;
    }
    pub fn set_fb(&mut self, v: f64) {
        self.fbx = v;
        self.has_fb = true;
    }
    #[inline]
    fn limited(&self, v: f64) -> f64 {
        if v < self.left {
            self.left
        } else if v > self.right {
            self.right
        } else {
            v
        }
    }
    /// LimitAndMayBeSwap(F, a, b, fb, c, fc)
    fn limit_and_swap<F: Function + ?Sized>(
        &self,
        f: &mut F,
        a: f64,
        b: &mut f64,
        fb: &mut f64,
        c: &mut f64,
        fc: &mut f64,
    ) -> bool {
        *c = self.limited(*c);
        if (*b - *c).abs() < PRECISION_PCONFUSION {
            return false;
        }
        if !f.value(*c, fc) {
            return false;
        }
        if (a - *b) * (*b - *c) < 0.0 {
            std::mem::swap(b, c);
            std::mem::swap(fb, fc);
        }
        true
    }
    pub fn perform<F: Function + ?Sized>(&mut self, f: &mut F) {
        self.done = false;
        let lambda = GOLD;
        if !self.has_fa && !f.value(self.ax, &mut self.fax) {
            return;
        }
        if !self.has_fb && !f.value(self.bx, &mut self.fbx) {
            return;
        }
        if self.fbx > self.fax {
            std::mem::swap(&mut self.ax, &mut self.bx);
            std::mem::swap(&mut self.fbx, &mut self.fax);
        }
        self.cx = self.bx + lambda * (self.bx - self.ax);
        if self.is_limited {
            let (ax, mut bx, mut fbx, mut cx, mut fcx) = (self.ax, self.bx, self.fbx, self.cx, self.fcx);
            let ok = self.limit_and_swap(f, ax, &mut bx, &mut fbx, &mut cx, &mut fcx);
            (self.bx, self.fbx, self.cx, self.fcx) = (bx, fbx, cx, fcx);
            if !ok {
                return;
            }
        } else if !f.value(self.cx, &mut self.fcx) {
            return;
        }
        let mut fu = 0.0;
        while self.fbx > self.fcx {
            let (ax, bx, cx) = (self.ax, self.bx, self.cx);
            let r = (bx - ax) * (self.fbx - self.fcx);
            let q = (bx - cx) * (self.fbx - self.fax);
            let qr = q - r;
            let m = if (qr).abs() > TINY { qr.abs() } else { TINY };
            let sgn = if qr > 0.0 { m.abs() } else { -m.abs() };
            let mut u = bx - ((bx - cx) * q - (bx - ax) * r) / (2.0 * sgn);
            let mut ulim = bx + GLIMIT * (cx - bx);
            if self.is_limited {
                ulim = self.limited(ulim);
            }
            if (bx - u) * (u - cx) > 0.0 {
                if !f.value(u, &mut fu) {
                    return;
                }
                if fu < self.fcx {
                    self.ax = self.bx;
                    self.bx = u;
                    self.fax = self.fbx;
                    self.fbx = fu;
                    self.done = true;
                    return;
                } else if fu > self.fbx {
                    self.cx = u;
                    self.fcx = fu;
                    self.done = true;
                    return;
                }
                u = cx + lambda * (cx - bx);
                if self.is_limited {
                    let (mut c, mut fc) = (self.cx, self.fcx);
                    let ok = self.limit_and_swap(f, bx, &mut c, &mut fc, &mut u, &mut fu);
                    (self.cx, self.fcx) = (c, fc);
                    if !ok {
                        return;
                    }
                } else if !f.value(u, &mut fu) {
                    return;
                }
            } else if (cx - u) * (u - ulim) > 0.0 {
                if !f.value(u, &mut fu) {
                    return;
                }
            } else if (u - ulim) * (ulim - cx) >= 0.0 {
                u = ulim;
                if !f.value(u, &mut fu) {
                    return;
                }
            } else {
                u = cx + GOLD * (cx - bx);
                if self.is_limited {
                    let (mut c, mut fc) = (self.cx, self.fcx);
                    let ok = self.limit_and_swap(f, bx, &mut c, &mut fc, &mut u, &mut fu);
                    (self.cx, self.fcx) = (c, fc);
                    if !ok {
                        return;
                    }
                } else if !f.value(u, &mut fu) {
                    return;
                }
            }
            self.ax = self.bx;
            self.bx = self.cx;
            self.cx = u;
            self.fax = self.fbx;
            self.fbx = self.fcx;
            self.fcx = fu;
        }
        self.done = true;
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// Values(A, B, C)
    pub fn values(&self) -> Result<(f64, f64, f64)> {
        not_done_if(!self.done)?;
        Ok((self.ax, self.bx, self.cx))
    }
    /// FunctionValues(FA, FB, FC)
    pub fn function_values(&self) -> Result<(f64, f64, f64)> {
        not_done_if(!self.done)?;
        Ok((self.fax, self.fbx, self.fcx))
    }
}

const CGOLD: f64 = 0.3819660;

/// math_BrentMinimum: Brent's parabolic interpolation / golden section minimisation on a bracket.
#[derive(Clone, Debug)]
pub struct BrentMinimum {
    a: f64,
    b: f64,
    x: f64,
    fx: f64,
    fv: f64,
    fw: f64,
    xtol: f64,
    epsz: f64,
    done: bool,
    iter: i32,
    itermax: i32,
    has_f: bool,
}

impl BrentMinimum {
    /// math_BrentMinimum(TolX, NbIterations = 100, ZEPS = 1e-12)
    pub fn new(tol_x: f64, nb_iterations: i32, zeps: f64) -> Self {
        BrentMinimum {
            a: 0.,
            b: 0.,
            x: 0.,
            fx: 0.,
            fv: 0.,
            fw: 0.,
            xtol: tol_x,
            epsz: zeps,
            done: false,
            iter: 0,
            itermax: nb_iterations,
            has_f: false,
        }
    }
    /// math_BrentMinimum(TolX, Fbx, NbIterations, ZEPS): f(Bx) is known.
    pub fn with_fbx(tol_x: f64, fbx: f64, nb_iterations: i32, zeps: f64) -> Self {
        let mut s = Self::new(tol_x, nb_iterations, zeps);
        s.fx = fbx;
        s.has_f = true;
        s
    }
    #[inline]
    fn is_solution_reached(&self) -> bool {
        let two_tol = 2.0 * (self.xtol * self.x.abs() + self.epsz);
        (self.x <= (two_tol + self.a)) && (self.x >= (self.b - two_tol))
    }
    /// Perform(F, Ax, Bx, Cx)
    pub fn perform<F: Function + ?Sized>(&mut self, f: &mut F, ax: f64, bx: f64, cx: f64) {
        let mut e = 0.0f64;
        let mut d = f64::MAX;
        let mut fu = 0.0;
        self.a = if ax < cx { ax } else { cx };
        self.b = if ax > cx { ax } else { cx };
        self.x = bx;
        let mut w = bx;
        let mut v = bx;
        if !self.has_f && !f.value(self.x, &mut self.fx) {
            return;
        }
        self.fw = self.fx;
        self.fv = self.fx;
        self.iter = 1;
        while self.iter <= self.itermax {
            let x = self.x;
            let xm = 0.5 * (self.a + self.b);
            let tol1 = self.xtol * x.abs() + self.epsz;
            let tol2 = 2.0 * tol1;
            if self.is_solution_reached() {
                self.done = true;
                return;
            }
            if e.abs() > tol1 {
                let r = (x - w) * (self.fx - self.fv);
                let mut q = (x - v) * (self.fx - self.fw);
                let mut p = (x - v) * q - (x - w) * r;
                q = 2.0 * (q - r);
                if q > 0.0 {
                    p = -p;
                }
                q = q.abs();
                let etemp = e;
                e = d;
                if p.abs() >= (0.5 * q * etemp).abs() || p <= q * (self.a - x) || p >= q * (self.b - x) {
                    e = if x >= xm { self.a - x } else { self.b - x };
                    d = CGOLD * e;
                } else {
                    d = p / q;
                    let u = x + d;
                    if u - self.a < tol2 || self.b - u < tol2 {
                        d = tol1.copysign(xm - x);
                    }
                }
            } else {
                e = if x >= xm { self.a - x } else { self.b - x };
                d = CGOLD * e;
            }
            let u = if d.abs() >= tol1 { x + d } else { x + tol1.copysign(d) };
            if !f.value(u, &mut fu) {
                return;
            }
            if fu <= self.fx {
                if u >= x {
                    self.a = x;
                } else {
                    self.b = x;
                }
                v = w;
                w = self.x;
                self.x = u;
                self.fv = self.fw;
                self.fw = self.fx;
                self.fx = fu;
            } else {
                if u < x {
                    self.a = u;
                } else {
                    self.b = u;
                }
                if fu <= self.fw || w == x {
                    v = w;
                    w = u;
                    self.fv = self.fw;
                    self.fw = fu;
                } else if fu <= self.fv || v == x || v == w {
                    v = u;
                    self.fv = fu;
                }
            }
            self.iter += 1;
        }
        self.done = false;
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn location(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.x)
    }
    pub fn minimum(&self) -> Result<f64> {
        not_done_if(!self.done)?;
        Ok(self.fx)
    }
    pub fn nb_iterations(&self) -> Result<i32> {
        not_done_if(!self.done)?;
        Ok(self.iter)
    }
}
