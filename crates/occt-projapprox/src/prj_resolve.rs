//! ProjLib_PrjFunc and ProjLib_PrjResolve (ModelingData/TKGeomBase/ProjLib/ProjLib_PrjFunc.cxx,
//! ProjLib_PrjResolve.cxx): solves the normal-projection equations `(S(u,v) - C(t)) . S_u = 0`,
//! `(S(u,v) - C(t)) . S_v = 0` with one of `(t, u, v)` held fixed, via `math_NewtonFunctionSetRoot`
//! falling back to `math_FunctionSetRoot`.

use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_gp::{Pnt2d, Vec3};
use occt_math::{FunctionSet, FunctionSetRoot, FunctionSetWithDerivatives, Matrix, NewtonFunctionSetRoot, Vector};

use crate::app_cont::cmin;
use crate::{Error, Result};

/// ProjLib_PrjFunc.
pub struct PrjFunc<'a> {
    curve: &'a CurveAdaptor,
    surface: &'a SurfaceAdaptor,
    t: f64,
    u: f64,
    v: f64,
    fix: i32,
    norm: f64,
    pub err: Option<Error>,
}

impl<'a> PrjFunc<'a> {
    pub fn new(curve: &'a CurveAdaptor, fix_val: f64, surface: &'a SurfaceAdaptor, fix: i32) -> Result<Self> {
        let norm = cmin(1.0, cmin(surface.u_resolution(1.0)?, surface.v_resolution(1.0)?));
        let mut s = PrjFunc { curve, surface, t: 0.0, u: 0.0, v: 0.0, fix, norm, err: None };
        match fix {
            1 => s.t = fix_val,
            2 => s.u = fix_val,
            3 => s.v = fix_val,
            _ => return Err(Error::Construction("ProjLib_PrjFunc: invalid Fix")),
        }
        Ok(s)
    }

    pub fn solution(&self) -> Pnt2d {
        match self.fix {
            1 => Pnt2d::new(self.u, self.v),
            2 => Pnt2d::new(self.t, self.v),
            3 => Pnt2d::new(self.t, self.u),
            _ => Pnt2d::new(0.0, 0.0),
        }
    }
}

impl FunctionSet for PrjFunc<'_> {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn nb_equations(&self) -> i32 {
        2
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let mut d = Matrix::new(1, 2, 1, 2);
        self.values(x, f, &mut d)
    }
}

impl FunctionSetWithDerivatives for PrjFunc<'_> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 2);
        self.values(x, &mut f, d)
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let (t, u, v) = match self.fix {
            1 => (self.t, x[1], x[2]),
            2 => (x[1], self.u, x[2]),
            3 => (x[1], x[2], self.v),
            _ => return false,
        };
        let cd = match self.curve.d1(t) {
            Ok(v) => v,
            Err(e) => {
                self.err = Some(e.into());
                return false;
            }
        };
        let sd = match self.surface.d2(u, v) {
            Ok(v) => v,
            Err(e) => {
                self.err = Some(e.into());
                return false;
            }
        };
        let vec = Vec3::from_points(&cd.p, &sd.p);
        f[1] = vec.dot(&sd.d1u) * self.norm;
        f[2] = vec.dot(&sd.d1v) * self.norm;
        match self.fix {
            1 => {
                d[(1, 1)] = (sd.d1u.square_magnitude() + vec.dot(&sd.d2u)) * self.norm;
                d[(1, 2)] = (sd.d1v.dot(&sd.d1u) + vec.dot(&sd.d2uv)) * self.norm;
                d[(2, 1)] = d[(1, 2)];
                d[(2, 2)] = (sd.d1v.square_magnitude() + vec.dot(&sd.d2v)) * self.norm;
            }
            2 => {
                d[(1, 1)] = ((-cd.d1).dot(&sd.d1u)) * self.norm;
                d[(1, 2)] = (sd.d1v.dot(&sd.d1u) + vec.dot(&sd.d2uv)) * self.norm;
                d[(2, 1)] = ((-cd.d1).dot(&sd.d1v)) * self.norm;
                d[(2, 2)] = (sd.d1v.square_magnitude() + vec.dot(&sd.d2v)) * self.norm;
            }
            3 => {
                d[(1, 1)] = (-cd.d1).dot(&sd.d1u) * self.norm;
                d[(1, 2)] = (sd.d1u.square_magnitude() + vec.dot(&sd.d2u)) * self.norm;
                d[(2, 1)] = (-cd.d1).dot(&sd.d1v) * self.norm;
                d[(2, 2)] = (sd.d1v.dot(&sd.d1u) + vec.dot(&sd.d2uv)) * self.norm;
            }
            _ => return false,
        }
        self.u = u;
        self.v = v;
        self.t = t;
        true
    }
}

/// ProjLib_PrjResolve.
pub struct PrjResolve<'a> {
    curve: &'a CurveAdaptor,
    surface: &'a SurfaceAdaptor,
    done: bool,
    solution: Pnt2d,
    fix: i32,
}

impl<'a> PrjResolve<'a> {
    pub fn new(curve: &'a CurveAdaptor, surface: &'a SurfaceAdaptor, fix: i32) -> Result<Self> {
        if !(1..=3).contains(&fix) {
            return Err(Error::Construction("ProjLib_PrjResolve: invalid Fix"));
        }
        Ok(PrjResolve { curve, surface, done: false, solution: Pnt2d::new(0.0, 0.0), fix })
    }

    pub fn perform(
        &mut self,
        t: f64,
        u: f64,
        v: f64,
        tol2d: Pnt2d,
        inf: Pnt2d,
        sup: Pnt2d,
        func_tol: f64,
        _strict_inside: bool,
    ) -> Result<()> {
        self.done = false;
        let ext_u = 10.0 * tol2d.x();
        let ext_v = 10.0 * tol2d.y();
        let mut tol = Vector::new(1, 2);
        let mut start = Vector::new(1, 2);
        let mut b_inf = Vector::new(1, 2);
        let mut b_sup = Vector::new(1, 2);
        b_inf[1] = inf.x() - ext_u;
        b_inf[2] = inf.y() - ext_v;
        b_sup[1] = sup.x() + ext_u;
        b_sup[2] = sup.y() + ext_v;
        tol[1] = tol2d.x();
        tol[2] = tol2d.y();

        let fix_val = match self.fix {
            1 => {
                start[1] = u;
                start[2] = v;
                t
            }
            2 => {
                start[1] = t;
                start[2] = v;
                u
            }
            _ => {
                start[1] = t;
                start[2] = u;
                v
            }
        };

        let mut f = PrjFunc::new(self.curve, fix_val, self.surface, self.fix)?;
        let mut sr = NewtonFunctionSetRoot::with_tolerance(&f, &tol, func_tol, 100);
        sr.perform_bounded(&mut f, &start, &b_inf, &b_sup);
        if !sr.is_done() {
            let mut s1 = FunctionSetRoot::with_tolerance(&f, &tol, 100);
            s1.perform_bounded(&mut f, &start, &b_inf, &b_sup, true);
            if !s1.is_done() {
                return Ok(());
            }
        }

        self.solution = f.solution();
        self.done = true;

        let extra_u = 2.0 * tol2d.x();
        let extra_v = 2.0 * tol2d.y();
        if self.solution.x() > inf.x() - tol2d.x() && self.solution.x() < inf.x() {
            self.solution.set_x(inf.x());
        }
        if self.solution.x() > sup.x() && self.solution.x() < sup.x() + tol2d.x() {
            self.solution.set_x(sup.x());
        }
        if self.solution.y() > inf.y() - tol2d.y() && self.solution.y() < inf.y() {
            self.solution.set_y(inf.y());
        }
        if self.solution.y() > sup.y() && self.solution.y() < sup.y() + tol2d.y() {
            self.solution.set_y(sup.y());
        }
        if self.solution.x() < inf.x() - extra_u
            || self.solution.x() > sup.x() + extra_u
            || self.solution.y() < inf.y() - extra_v
            || self.solution.y() > sup.y() + extra_v
        {
            self.done = false;
        } else if func_tol > 0.0 {
            let mut x = Vector::new(1, 2);
            let mut fval = Vector::new(1, 2);
            x[1] = self.solution.x();
            x[2] = self.solution.y();
            f.value(&x, &mut fval);
            if !sr.is_done() && (fval[1] * fval[1] + fval[2] * fval[2]) > func_tol {
                self.done = false;
            }
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn solution(&self) -> Result<Pnt2d> {
        if !self.done {
            return Err(Error::NotDone("ProjLib_PrjResolve::Solution"));
        }
        Ok(self.solution)
    }
}
