//! GeomLProp_CLProps2d (GeomLProp_CLProps.hxx, LProp_CurveUtils.hxx): local properties of a Geom2d curve (tangent,
//! curvature, normal) as BRepClass_Intersector::LocalGeometry uses them. The derivatives come from the curve itself
//! (Geom2d_Curve::D1/D2/D3, not an adaptor), and asking for a higher order re-evaluates every derivative at that order
//! (EnsureDeriv), as OCCT does: Curvature then reads the D1/D2 of the last evaluation.

use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_gp::{Dir2d, Pnt2d, Vec2d};

use crate::util::{dir2d_nc, REAL_LAST};
use crate::{Error, Result};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Status {
    Undecided,
    Undefined,
    Defined,
}

/// GeomLProp_CLProps2d(C, U, N, Resolution)
pub struct CLProps2d<'a> {
    curve: &'a HCurve2d,
    u: f64,
    der_order: i32,
    cn: i32,
    lin_tol: f64,
    pnt: Pnt2d,
    deriv: [Vec2d; 3],
    curvature: f64,
    tangent_status: Status,
    sig_order: i32,
}

impl<'a> CLProps2d<'a> {
    pub fn new(curve: &'a HCurve2d, u: f64, n: i32, resolution: f64) -> Result<Self> {
        let mut p = CLProps2d {
            curve,
            u: REAL_LAST,
            der_order: n,
            cn: 4,
            lin_tol: resolution,
            pnt: Pnt2d::default(),
            deriv: [Vec2d::default(); 3],
            curvature: 0.0,
            tangent_status: Status::Undecided,
            sig_order: 0,
        };
        p.set_parameter(u)?;
        Ok(p)
    }

    fn eval(&mut self, order: i32) -> Result<()> {
        let c = &**self.curve;
        match order {
            0 => self.pnt = c.d0(self.u)?,
            1 => {
                let r = c.d1(self.u)?;
                self.pnt = r.p;
                self.deriv[0] = r.d1;
            }
            2 => {
                let r = c.d2(self.u)?;
                self.pnt = r.p;
                self.deriv[0] = r.d1;
                self.deriv[1] = r.d2;
            }
            3 => {
                let r = c.d3(self.u)?;
                self.pnt = r.p;
                self.deriv[0] = r.d1;
                self.deriv[1] = r.d2;
                self.deriv[2] = r.d3;
            }
            _ => {}
        }
        Ok(())
    }

    /// SetParameter(U)
    pub fn set_parameter(&mut self, u: f64) -> Result<()> {
        self.u = u;
        self.eval(self.der_order)?;
        self.tangent_status = Status::Undecided;
        Ok(())
    }

    /// EnsureDeriv: raise the evaluation order to `req` (re-evaluating everything) and return that derivative.
    fn ensure(&mut self, req: i32) -> Result<Vec2d> {
        if self.der_order < req {
            self.der_order = req;
            self.eval(req)?;
        }
        Ok(self.deriv[req as usize - 1])
    }

    /// IsTangentDefined()
    pub fn is_tangent_defined(&mut self) -> Result<bool> {
        if self.tangent_status == Status::Undefined {
            return Ok(false);
        }
        if self.tangent_status >= Status::Defined {
            return Ok(true);
        }
        let tol_sq = self.lin_tol * self.lin_tol;
        let mut order = 0;
        while order < 4 {
            order += 1;
            if self.cn >= order {
                let v = match order {
                    1 => self.ensure(1)?,
                    2 => self.ensure(2)?,
                    3 => self.ensure(3)?,
                    _ => {
                        self.tangent_status = Status::Undefined;
                        return Ok(false);
                    }
                };
                if v.square_magnitude() > tol_sq {
                    self.sig_order = order;
                    self.tangent_status = Status::Defined;
                    return Ok(true);
                }
            } else {
                self.tangent_status = Status::Undefined;
                return Ok(false);
            }
        }
        Ok(false)
    }

    /// Tangent(D): LProp_NotDefined when the tangent is not defined.
    pub fn tangent(&mut self) -> Result<Dir2d> {
        if !self.is_tangent_defined()? {
            return Err(Error::LPropNotDefined);
        }
        if self.sig_order == 1 {
            let d = self.deriv[0];
            return Ok(dir2d_nc(d.x(), d.y()));
        }
        const DIVISION_FACTOR: f64 = 1.0e-3;
        const MIN_STEP: f64 = 1.0e-7;
        let c = &**self.curve;
        let usup = c.last_parameter();
        let uinf = c.first_parameter();
        let du = if usup >= REAL_LAST || uinf <= -REAL_LAST { 0.0 } else { usup - uinf };
        let delta = (du * DIVISION_FACTOR).max(MIN_STEP);
        let mut v = self.deriv[self.sig_order as usize - 1];
        let other = if self.u - uinf < delta { self.u + delta } else { self.u - delta };
        let p1 = c.d0(self.u.min(other))?;
        let p2 = c.d0(self.u.max(other))?;
        let chord = Vec2d::from_points(&p1, &p2);
        if v.dot(&chord) < 0.0 {
            v = v.reversed();
        }
        Ok(dir2d_nc(v.x(), v.y()))
    }

    /// Curvature(); RealLast() when the first significant derivative is not D1.
    pub fn curvature(&mut self) -> Result<f64> {
        let _ = self.is_tangent_defined()?;
        if self.sig_order > 1 {
            return Ok(REAL_LAST);
        }
        let tol_sq = self.lin_tol * self.lin_tol;
        let d1 = self.deriv[0];
        let d2 = self.deriv[1];
        let dd1 = d1.square_magnitude();
        let dd2 = d2.square_magnitude();
        self.curvature = if dd2 <= tol_sq {
            0.0
        } else {
            let n = d1.cross_square_magnitude(&d2);
            let t = n / dd1 / dd2;
            if t <= tol_sq {
                0.0
            } else {
                n.sqrt() / dd1 / dd1.sqrt()
            }
        };
        Ok(self.curvature)
    }

    /// Normal(N): LProp_NotDefined when the curvature is null or infinite.
    pub fn normal(&mut self) -> Result<Dir2d> {
        let k = self.curvature()?;
        if k == REAL_LAST || k.abs() <= self.lin_tol {
            return Err(Error::LPropNotDefined);
        }
        let d1 = self.deriv[0];
        let d2 = self.deriv[1];
        let a = d1.dot(&d1);
        let b = d1.dot(&d2);
        let n = d2.multiplied(a).subtracted(&d1.multiplied(b));
        Ok(dir2d_nc(n.x(), n.y()))
    }
}
