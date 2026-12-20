//! GeomLib_MakeCurvefromApprox (GeomLib_MakeCurvefromApprox.cxx): B-spline curves from an AdvApprox result.
//!
//! The `Raise_if` checks are compiled out of release OCCT; the port keeps them as `Err` (OutOfRange / NotDone),
//! which OCCT would turn into out-of-range reads.

use crate::adv_approx::ApproxAFunction;
use crate::error::{Error, Result};
use occt_geom::geom2d::BSplineCurve2d;
use occt_geom::BSplineCurve;
use occt_gp::{Pnt, Pnt2d};

/// GeomLib_MakeCurvefromApprox
pub struct MakeCurveFromApprox<'a> {
    approx: &'a ApproxAFunction,
}

impl<'a> MakeCurveFromApprox<'a> {
    pub fn new(approx: &'a ApproxAFunction) -> Self {
        MakeCurveFromApprox { approx }
    }
    pub fn is_done(&self) -> bool {
        self.approx.is_done()
    }
    pub fn nb_1d_spaces(&self) -> i32 {
        self.approx.num_sub_spaces(1).unwrap_or(0)
    }
    pub fn nb_2d_spaces(&self) -> i32 {
        self.approx.num_sub_spaces(2).unwrap_or(0)
    }
    pub fn nb_3d_spaces(&self) -> i32 {
        self.approx.num_sub_spaces(3).unwrap_or(0)
    }

    fn check(&self, ok: bool, done: bool) -> Result<()> {
        if !ok {
            return Err(Error::OutOfRange(" GeomLib_MakeCurvefromApprox : Curve2d"));
        }
        if !done {
            return Err(Error::NotDone(" GeomLib_MakeCurvefromApprox : Curve2d"));
        }
        Ok(())
    }

    /// Curve2d(Index2d)
    pub fn curve2d(&self, index2d: i32) -> Result<BSplineCurve2d> {
        self.check(index2d >= 1 && index2d <= self.nb_2d_spaces(), self.is_done())?;
        let poles = self.approx.poles2d(index2d);
        Ok(BSplineCurve2d::new(poles, self.approx.knots().to_vec(), self.approx.multiplicities().to_vec(), self.approx.degree(), false)?)
    }

    /// Curve2d(Index1d, Index2d): the 2D poles divided by the 1D "weights".
    pub fn curve2d_weighted(&self, index1d: i32, index2d: i32) -> Result<BSplineCurve2d> {
        self.check(
            index1d >= 1 && index1d <= self.nb_1d_spaces() && index2d >= 1 && index2d <= self.nb_2d_spaces(),
            self.is_done() || self.approx.has_result(),
        )?;
        let mut poles = self.approx.poles2d(index2d);
        let w = self.approx.poles1d(index1d);
        for (p, &w) in poles.iter_mut().zip(w.iter()) {
            *p = Pnt2d::new(p.x() / w, p.y() / w);
        }
        Ok(BSplineCurve2d::new(poles, self.approx.knots().to_vec(), self.approx.multiplicities().to_vec(), self.approx.degree(), false)?)
    }

    /// Curve2dFromTwo1d(Index1d, Index2d): a 2D curve from two 1D subspaces (X from the first, Y the second).
    pub fn curve2d_from_two_1d(&self, index1d: i32, index2d: i32) -> Result<BSplineCurve2d> {
        self.check(
            index1d >= 1 && index1d <= self.nb_1d_spaces() && index2d >= 1 && index2d <= self.nb_1d_spaces(),
            self.is_done() || self.approx.has_result(),
        )?;
        let p2 = self.approx.poles1d(index2d);
        let p1 = self.approx.poles1d(index1d);
        let poles: Vec<Pnt2d> = p1.iter().zip(p2.iter()).map(|(&x, &y)| Pnt2d::new(x, y)).collect();
        Ok(BSplineCurve2d::new(poles, self.approx.knots().to_vec(), self.approx.multiplicities().to_vec(), self.approx.degree(), false)?)
    }

    /// Curve(Index3d)
    pub fn curve(&self, index3d: i32) -> Result<BSplineCurve> {
        self.check(index3d >= 1 && index3d <= self.nb_3d_spaces(), self.is_done() || self.approx.has_result())?;
        let poles = self.approx.poles(index3d);
        Ok(BSplineCurve::new(poles, self.approx.knots().to_vec(), self.approx.multiplicities().to_vec(), self.approx.degree(), false)?)
    }

    /// Curve(Index1d, Index3d): the 3D poles divided by the 1D "weights".
    pub fn curve_weighted(&self, index1d: i32, index3d: i32) -> Result<BSplineCurve> {
        self.check(index1d >= 1 && index1d <= self.nb_1d_spaces() && index3d >= 1 && index3d <= self.nb_3d_spaces(), self.is_done())?;
        let mut poles = self.approx.poles(index3d);
        let w = self.approx.poles1d(index1d);
        for (p, &w) in poles.iter_mut().zip(w.iter()) {
            *p = Pnt::new(p.x() / w, p.y() / w, p.z() / w);
        }
        Ok(BSplineCurve::new(poles, self.approx.knots().to_vec(), self.approx.multiplicities().to_vec(), self.approx.degree(), false)?)
    }
}
