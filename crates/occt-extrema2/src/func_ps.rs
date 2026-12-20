//! Extrema_FuncPSNorm (Extrema_FuncPSNorm.cxx): the gradient of the square distance from a point to a surface,
//! F(u, v) = (PS . dS/du, PS . dS/dv), with its Jacobian, for math_FunctionSetRoot. GetStateNumber records the
//! last evaluated point as a solution unless one within Precision::PConfusion() (in UV) is already recorded.

use occt_brepadaptor::SurfaceAdaptor;
use occt_extrema::POnSurf;
use occt_gp::{precision, Pnt, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Matrix, Vector};

use crate::Error;

/// Extrema_FuncPSNorm on one surface.
pub struct FuncPSNorm<'a> {
    pub s: &'a SurfaceAdaptor,
    pub p: Pnt,
    u: f64,
    v: f64,
    ps: Pnt,
    pub sq_dist: Vec<f64>,
    pub points: Vec<POnSurf>,
    /// The first evaluation error (OCCT would have thrown out of the solver).
    pub err: Option<Error>,
    /// Surface evaluations made (D1 by Value, D2 by Values/Derivatives).
    pub nb_d1: u64,
    pub nb_d2: u64,
}

impl<'a> FuncPSNorm<'a> {
    pub fn new(p: Pnt, s: &'a SurfaceAdaptor) -> Self {
        FuncPSNorm {
            s,
            p,
            u: 0.0,
            v: 0.0,
            ps: Pnt::default(),
            sq_dist: Vec::new(),
            points: Vec::new(),
            err: None,
            nb_d1: 0,
            nb_d2: 0,
        }
    }
    /// SetPoint: also clears the solutions.
    pub fn set_point(&mut self, p: Pnt) {
        self.p = p;
        self.sq_dist.clear();
        self.points.clear();
    }
    pub fn nb_ext(&self) -> usize {
        self.sq_dist.len()
    }
}

impl FunctionSet for FuncPSNorm<'_> {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn nb_equations(&self) -> i32 {
        2
    }
    fn value(&mut self, uv: &Vector, f: &mut Vector) -> bool {
        self.u = uv[1];
        self.v = uv[2];
        self.nb_d1 += 1;
        let d = match self.s.d1(self.u, self.v) {
            Ok(d) => d,
            Err(e) => {
                self.err.get_or_insert(e.into());
                return false;
            }
        };
        self.ps = d.p;
        let pps = Vec3::from_points(&self.p, &self.ps);
        f[1] = pps.dot(&d.d1u);
        f[2] = pps.dot(&d.d1v);
        true
    }
    fn get_state_number(&mut self) -> i32 {
        let tol2d = precision::p_confusion() * precision::p_confusion();
        for pt in &self.points {
            let (au, av) = pt.parameter();
            if (self.u - au) * (self.u - au) + (self.v - av) * (self.v - av) <= tol2d {
                return 0;
            }
        }
        self.sq_dist.push(self.ps.square_distance(&self.p));
        self.points.push(POnSurf::new(self.u, self.v, self.ps));
        0
    }
}

impl FunctionSetWithDerivatives for FuncPSNorm<'_> {
    fn derivatives(&mut self, uv: &Vector, df: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 2);
        self.values(uv, &mut f, df)
    }
    fn values(&mut self, uv: &Vector, f: &mut Vector, df: &mut Matrix) -> bool {
        self.u = uv[1];
        self.v = uv[2];
        self.nb_d2 += 1;
        let d = match self.s.d2(self.u, self.v) {
            Ok(d) => d,
            Err(e) => {
                self.err.get_or_insert(e.into());
                return false;
            }
        };
        self.ps = d.p;
        let pps = Vec3::from_points(&self.p, &self.ps);
        df[(1, 1)] = d.d1u.square_magnitude() + pps.dot(&d.d2u);
        df[(1, 2)] = d.d1v.dot(&d.d1u) + pps.dot(&d.d2uv);
        df[(2, 1)] = df[(1, 2)];
        df[(2, 2)] = d.d1v.square_magnitude() + pps.dot(&d.d2v);
        f[1] = pps.dot(&d.d1u);
        f[2] = pps.dot(&d.d1v);
        true
    }
}
