//! Port of IntImp_ZerImpFunc.gxx/.lxx as IntPatch_TheSurfFunction (ThePSurface = Adaptor3d_Surface,
//! TheISurface = IntSurf_Quadric): F(u, v) = Quadric.Distance(S(u, v)), with its gradient in (u, v), and the
//! tangent direction of the intersection at the last point.
//!
//! As in OCCT, IsTangent after Value() (no derivatives) reuses the gradient of the last Derivatives/Values call
//! (zero before any). The surface evaluations return `Result`; the first error is kept (`take_error`).

use crate::adaptor::Surface;
use crate::intsurf::quadric::Quadric;
use crate::intsurf::quadric_tool;
use crate::{Error, Result};
use occt_gp::{Dir2d, Pnt, Vec3, XY};
use occt_math::function::{FunctionSet, FunctionSetWithDerivatives};
use occt_math::{Matrix, Vector};

const EPS_ANG2: f64 = 1.0e-16;
const TOLPETIT: f64 = 1.0e-16;

/// IntPatch_TheSurfFunction
pub struct SurfFunction<'a> {
    surf: Option<&'a Surface>,
    func: Quadric,
    u: f64,
    v: f64,
    tol: f64,
    pntsol: Pnt,
    valf: f64,
    computed: bool,
    tangent: bool,
    tgdu: f64,
    tgdv: f64,
    gradient: Vec3,
    derived: bool,
    d1u: Vec3,
    d1v: Vec3,
    d3d: Vec3,
    d2d: Dir2d,
    err: Option<Error>,
}

/// gp_Dir2d(X, Y) with No_Exception: kept as is when the square norm is within Resolution of 1, else divided by
/// the norm (NaN for a null vector: the ConstructionError check is compiled out).
fn dir2d_nc(x: f64, y: f64) -> Dir2d {
    let sq = x * x + y * y;
    let res = occt_gp::gp::resolution();
    if sq >= 1.0 - res && sq <= 1.0 + res {
        return Dir2d::from_xy_unchecked(XY::new(x, y));
    }
    let d = sq.sqrt();
    Dir2d::from_xy_unchecked(XY::new(x / d, y / d))
}

impl<'a> SurfFunction<'a> {
    /// IntImp_ZerImpFunc(IS)
    pub fn new(is: &Quadric) -> Self {
        SurfFunction {
            surf: None,
            func: *is,
            u: 0.0,
            v: 0.0,
            tol: 0.0,
            pntsol: Pnt::default(),
            valf: 0.0,
            computed: false,
            tangent: false,
            tgdu: 0.0,
            tgdv: 0.0,
            gradient: Vec3::default(),
            derived: false,
            d1u: Vec3::default(),
            d1v: Vec3::default(),
            d3d: Vec3::default(),
            d2d: Dir2d::default(),
            err: None,
        }
    }
    /// IntImp_ZerImpFunc(PS, IS)
    pub fn with_surface(ps: &'a Surface, is: &Quadric) -> Self {
        let mut f = Self::new(is);
        f.surf = Some(ps);
        f
    }
    /// Set(PS)
    pub fn set_surface(&mut self, ps: &'a Surface) {
        self.surf = Some(ps);
    }
    pub fn set_implicit_surface(&mut self, is: &Quadric) {
        self.func = *is;
    }
    /// Set(Tol)
    pub fn set_tolerance(&mut self, tol: f64) {
        self.tol = tol;
    }
    pub fn root(&self) -> f64 {
        self.valf
    }
    pub fn tolerance(&self) -> f64 {
        self.tol
    }
    pub fn point(&self) -> &Pnt {
        &self.pntsol
    }
    pub fn isurface(&self) -> &Quadric {
        &self.func
    }
    pub fn psurface(&self) -> Option<&'a Surface> {
        self.surf
    }
    pub fn take_error(&mut self) -> Option<Error> {
        self.err.take()
    }

    fn s(&self) -> Result<&'a Surface> {
        self.surf.ok_or(Error::Failure("IntImp_ZerImpFunc: no surface"))
    }

    pub fn try_value(&mut self, u: f64, v: f64) -> Result<f64> {
        self.u = u;
        self.v = v;
        self.pntsol = self.s()?.value(u, v)?;
        self.valf = quadric_tool::value(&self.func, self.pntsol.x(), self.pntsol.y(), self.pntsol.z());
        self.computed = false;
        self.derived = false;
        Ok(self.valf)
    }
    fn d1(&mut self) -> Result<()> {
        let d = self.s()?.d1(self.u, self.v)?;
        self.pntsol = d.p;
        self.d1u = d.d1u;
        self.d1v = d.d1v;
        Ok(())
    }
    pub fn try_derivatives(&mut self, u: f64, v: f64) -> Result<(f64, f64)> {
        self.u = u;
        self.v = v;
        self.d1()?;
        self.gradient = quadric_tool::gradient(&self.func, self.pntsol.x(), self.pntsol.y(), self.pntsol.z());
        self.computed = false;
        self.derived = true;
        Ok((self.d1u.dot(&self.gradient), self.d1v.dot(&self.gradient)))
    }
    pub fn try_values(&mut self, u: f64, v: f64) -> Result<(f64, f64, f64)> {
        self.u = u;
        self.v = v;
        self.d1()?;
        let (val, grad) = quadric_tool::value_and_gradient(&self.func, self.pntsol.x(), self.pntsol.y(), self.pntsol.z());
        self.valf = val;
        self.gradient = grad;
        self.computed = false;
        self.derived = true;
        Ok((self.valf, self.d1u.dot(&self.gradient), self.d1v.dot(&self.gradient)))
    }

    /// IsTangent()
    pub fn is_tangent(&mut self) -> Result<bool> {
        if !self.computed {
            self.computed = true;
            if !self.derived {
                self.d1()?;
                self.derived = true;
            }
            self.tgdu = self.gradient.dot(&self.d1v);
            self.tgdv = -self.gradient.dot(&self.d1u);
            let n2grad = self.gradient.square_magnitude();
            let n2grad_eps_ang2 = n2grad * EPS_ANG2;
            let n2d1u = self.d1u.square_magnitude();
            let n2d1v = self.d1v.square_magnitude();
            self.tangent = (self.tgdu * self.tgdu <= n2grad_eps_ang2 * n2d1v)
                && (self.tgdv * self.tgdv <= n2grad_eps_ang2 * n2d1u);
            if !self.tangent {
                self.d3d.set_linear_form_a2(self.tgdu, &self.d1u, self.tgdv, &self.d1v);
                self.d2d = dir2d_nc(self.tgdu, self.tgdv);
                if self.d3d.magnitude() <= TOLPETIT {
                    self.tangent = true;
                }
            }
        }
        Ok(self.tangent)
    }
    /// Direction3d(): UndefinedDerivative when tangent.
    pub fn direction_3d(&mut self) -> Result<Vec3> {
        if self.is_tangent()? {
            return Err(Error::Failure("StdFail_UndefinedDerivative: IntImp_ZerImpFunc::Direction3d"));
        }
        Ok(self.d3d)
    }
    /// Direction2d(): UndefinedDerivative when tangent.
    pub fn direction_2d(&mut self) -> Result<Dir2d> {
        if self.is_tangent()? {
            return Err(Error::Failure("StdFail_UndefinedDerivative: IntImp_ZerImpFunc::Direction2d"));
        }
        Ok(self.d2d)
    }

    fn keep<T>(&mut self, r: Result<T>) -> Option<T> {
        match r {
            Ok(v) => Some(v),
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                None
            }
        }
    }
}

impl FunctionSet for SurfFunction<'_> {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn nb_equations(&self) -> i32 {
        1
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let r = self.try_value(x[1], x[2]);
        match self.keep(r) {
            Some(v) => {
                f[1] = v;
                true
            }
            None => false,
        }
    }
}

impl FunctionSetWithDerivatives for SurfFunction<'_> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let r = self.try_derivatives(x[1], x[2]);
        match self.keep(r) {
            Some((a, b)) => {
                d[(1, 1)] = a;
                d[(1, 2)] = b;
                true
            }
            None => false,
        }
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let r = self.try_values(x[1], x[2]);
        match self.keep(r) {
            Some((v, a, b)) => {
                f[1] = v;
                d[(1, 1)] = a;
                d[(1, 2)] = b;
                true
            }
            None => false,
        }
    }
}
