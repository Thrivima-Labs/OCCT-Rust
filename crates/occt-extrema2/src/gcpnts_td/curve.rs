//! The curve interface GCPnts and CPnts are templated on (Adaptor3d_Curve and Adaptor2d_Curve2d, resolved by
//! GCPnts_TCurveTypes.hxx). One trait serves both: OCCT itself lifts 2D points and vectors to `gp_Pnt(x, y, 0)` /
//! `gp_Vec(x, y, 0)` in every GCPnts routine that does geometry (TangentialDeflection, UniformDeflection,
//! QuasiUniformDeflection, CPnts_UniformDeflection), and where it keeps the 2D type (lengths of 2D vectors and
//! distances between 2D points) the 3D computation with z = 0 gives the same bits: `x*x + y*y + 0*0` equals
//! `x*x + y*y` and the square root is the same.
//!
//! Evaluation can raise (offset curves: Geom_UndefinedDerivative), so everything returns `Result`.

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor};
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{CurveType, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomCurve, Shape};
use occt_gp::{Pnt, Vec3, XYZ};

use std::borrow::Borrow;

use crate::Result;

/// What GCPnts reads from a curve's Handle(Geom_BezierCurve) / Handle(Geom_BSplineCurve).
#[derive(Clone, Copy, Debug)]
pub struct PolyFacts {
    pub nb_poles: i32,
    pub degree: i32,
    pub rational: bool,
    /// The Geom curve's own FirstParameter (B-spline: first knot; Bezier: 0).
    pub first_parameter: f64,
}

/// Adaptor3d_Curve / Adaptor2d_Curve2d as GCPnts sees them (2D lifted to z = 0).
pub trait GcCurve {
    /// true for Adaptor3d_Curve, false for Adaptor2d_Curve2d (CPnts picks f3d/f2d by it; results are the same).
    const IS_3D: bool;
    fn first_parameter(&self) -> f64;
    fn last_parameter(&self) -> f64;
    fn get_type(&self) -> CurveType;
    fn nb_intervals(&self, s: Shape) -> Result<i32>;
    /// The `nb_intervals(s) + 1` bounds.
    fn intervals(&self, s: Shape) -> Result<Vec<f64>>;
    fn resolution(&self, r: f64) -> Result<f64>;
    fn is_periodic(&self) -> Result<bool>;
    /// The adaptor's IsRational.
    fn is_rational(&self) -> Result<bool>;
    /// The adaptor's Degree.
    fn degree(&self) -> Result<i32>;
    /// The adaptor's NbPoles.
    fn nb_poles(&self) -> Result<i32>;
    fn circle_radius(&self) -> Result<f64>;
    fn d0(&self, u: f64) -> Result<Pnt>;
    fn d1(&self, u: f64) -> Result<(Pnt, Vec3)>;
    fn d2(&self, u: f64) -> Result<(Pnt, Vec3, Vec3)>;
    /// The adaptor's DN.
    fn dn(&self, u: f64, n: i32) -> Result<Vec3>;
    /// Handle(Geom_BezierCurve) of the adaptor.
    fn bezier_facts(&self) -> Result<PolyFacts>;
    /// Handle(Geom_BSplineCurve) of the adaptor.
    fn bspline_facts(&self) -> Result<PolyFacts>;
    /// `Bezier()->DN(u, n)` on the Geom curve.
    fn bezier_dn(&self, u: f64, n: i32) -> Result<Vec3>;
    /// `BSpline()->DN(u, n)` on the Geom curve.
    fn bspline_dn(&self, u: f64, n: i32) -> Result<Vec3>;
}

#[inline]
fn p2(p: occt_gp::Pnt2d) -> Pnt {
    Pnt(XYZ::new(p.x(), p.y(), 0.0))
}
#[inline]
fn v2(v: occt_gp::Vec2d) -> Vec3 {
    Vec3(XYZ::new(v.x(), v.y(), 0.0))
}

macro_rules! impl_3d {
    ($t:ty, $res:expr) => {
        impl GcCurve for $t {
            const IS_3D: bool = true;
            #[inline]
            fn first_parameter(&self) -> f64 {
                <$t>::first_parameter(self)
            }
            #[inline]
            fn last_parameter(&self) -> f64 {
                <$t>::last_parameter(self)
            }
            #[inline]
            fn get_type(&self) -> CurveType {
                <$t>::get_type(self)
            }
            fn nb_intervals(&self, s: Shape) -> Result<i32> {
                Ok(<$t>::nb_intervals(self, s)?)
            }
            fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
                Ok(<$t>::intervals(self, s)?)
            }
            fn resolution(&self, r: f64) -> Result<f64> {
                let f: fn(&$t, f64) -> Result<f64> = $res;
                f(self, r)
            }
            fn is_periodic(&self) -> Result<bool> {
                Ok(<$t>::is_periodic(self)?)
            }
            fn is_rational(&self) -> Result<bool> {
                #[allow(clippy::useless_conversion, clippy::needless_question_mark)]
                Ok(<$t>::is_rational(self).to_res()?)
            }
            fn degree(&self) -> Result<i32> {
                Ok(<$t>::degree(self)?)
            }
            fn nb_poles(&self) -> Result<i32> {
                Ok(<$t>::nb_poles(self)?)
            }
            fn circle_radius(&self) -> Result<f64> {
                Ok(<$t>::circle(self)?.radius())
            }
            #[inline]
            fn d0(&self, u: f64) -> Result<Pnt> {
                Ok(<$t>::d0(self, u)?)
            }
            #[inline]
            fn d1(&self, u: f64) -> Result<(Pnt, Vec3)> {
                let r = <$t>::d1(self, u)?;
                Ok((r.p, r.d1))
            }
            #[inline]
            fn d2(&self, u: f64) -> Result<(Pnt, Vec3, Vec3)> {
                let r = <$t>::d2(self, u)?;
                Ok((r.p, r.d1, r.d2))
            }
            fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
                Ok(<$t>::dn(self, u, n)?)
            }
            fn bezier_facts(&self) -> Result<PolyFacts> {
                let b = <$t>::bezier(self)?;
                let b: &occt_geom::BezierCurve = b.borrow();
                Ok(PolyFacts {
                    nb_poles: b.nb_poles(),
                    degree: b.degree(),
                    rational: b.is_rational(),
                    first_parameter: GeomCurve::first_parameter(b),
                })
            }
            fn bspline_facts(&self) -> Result<PolyFacts> {
                let b = <$t>::bspline(self)?;
                let b: &occt_geom::BSplineCurve = b.borrow();
                Ok(PolyFacts {
                    nb_poles: b.nb_poles(),
                    degree: b.degree(),
                    rational: b.is_rational(),
                    first_parameter: GeomCurve::first_parameter(b),
                })
            }
            fn bezier_dn(&self, u: f64, n: i32) -> Result<Vec3> {
                let b = <$t>::bezier(self)?;
                let b: &occt_geom::BezierCurve = b.borrow();
                Ok(GeomCurve::dn(b, u, n)?)
            }
            fn bspline_dn(&self, u: f64, n: i32) -> Result<Vec3> {
                let b = <$t>::bspline(self)?;
                let b: &occt_geom::BSplineCurve = b.borrow();
                Ok(GeomCurve::dn(b, u, n)?)
            }
        }
    };
}

/// Lets `is_rational` returning `bool` or `Result<bool>` share one macro.
trait ToRes<T> {
    fn to_res(self) -> Result<T>;
}
impl ToRes<bool> for bool {
    fn to_res(self) -> Result<bool> {
        Ok(self)
    }
}
impl<E: Into<crate::Error>> ToRes<bool> for std::result::Result<bool, E> {
    fn to_res(self) -> Result<bool> {
        self.map_err(Into::into)
    }
}

impl_3d!(GeomAdaptorCurve, |c, r| Ok(GeomAdaptorCurve::resolution(c, r)));
impl_3d!(CurveAdaptor, |c, r| Ok(CurveAdaptor::resolution(c, r)?));

macro_rules! impl_2d {
    ($t:ty, $bz:expr, $bs:expr) => {
        impl GcCurve for $t {
            const IS_3D: bool = false;
            #[inline]
            fn first_parameter(&self) -> f64 {
                <$t>::first_parameter(self)
            }
            #[inline]
            fn last_parameter(&self) -> f64 {
                <$t>::last_parameter(self)
            }
            #[inline]
            fn get_type(&self) -> CurveType {
                <$t>::get_type(self)
            }
            fn nb_intervals(&self, s: Shape) -> Result<i32> {
                Ok(<$t>::nb_intervals(self, s)?)
            }
            fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
                Ok(<$t>::intervals(self, s)?)
            }
            fn resolution(&self, r: f64) -> Result<f64> {
                Ok(<$t>::resolution(self, r))
            }
            fn is_periodic(&self) -> Result<bool> {
                Ok(<$t>::is_periodic(self)?)
            }
            fn is_rational(&self) -> Result<bool> {
                #[allow(clippy::useless_conversion, clippy::needless_question_mark)]
                Ok(<$t>::is_rational(self).to_res()?)
            }
            fn degree(&self) -> Result<i32> {
                Ok(<$t>::degree(self)?)
            }
            fn nb_poles(&self) -> Result<i32> {
                Ok(<$t>::nb_poles(self)?)
            }
            fn circle_radius(&self) -> Result<f64> {
                Ok(<$t>::circle(self)?.radius())
            }
            #[inline]
            fn d0(&self, u: f64) -> Result<Pnt> {
                Ok(p2(<$t>::d0(self, u)?))
            }
            #[inline]
            fn d1(&self, u: f64) -> Result<(Pnt, Vec3)> {
                let r = <$t>::d1(self, u)?;
                Ok((p2(r.p), v2(r.d1)))
            }
            #[inline]
            fn d2(&self, u: f64) -> Result<(Pnt, Vec3, Vec3)> {
                let r = <$t>::d2(self, u)?;
                Ok((p2(r.p), v2(r.d1), v2(r.d2)))
            }
            fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
                Ok(v2(<$t>::dn(self, u, n)?))
            }
            fn bezier_facts(&self) -> Result<PolyFacts> {
                let b = $bz(self)?;
                Ok(PolyFacts {
                    nb_poles: b.nb_poles(),
                    degree: b.degree(),
                    rational: b.is_rational(),
                    first_parameter: GeomCurve2d::first_parameter(b),
                })
            }
            fn bspline_facts(&self) -> Result<PolyFacts> {
                let b = $bs(self)?;
                Ok(PolyFacts {
                    nb_poles: b.nb_poles(),
                    degree: b.degree(),
                    rational: b.is_rational(),
                    first_parameter: GeomCurve2d::first_parameter(b),
                })
            }
            fn bezier_dn(&self, u: f64, n: i32) -> Result<Vec3> {
                Ok(v2(GeomCurve2d::dn($bz(self)?, u, n)?))
            }
            fn bspline_dn(&self, u: f64, n: i32) -> Result<Vec3> {
                Ok(v2(GeomCurve2d::dn($bs(self)?, u, n)?))
            }
        }
    };
}

fn g2_bz(c: &Geom2dAdaptorCurve) -> Result<&occt_geom::geom2d::BezierCurve2d> {
    c.bezier().ok_or(crate::Error::NoSuchObject("Geom2dAdaptor_Curve::Bezier"))
}
fn g2_bs(c: &Geom2dAdaptorCurve) -> Result<&occt_geom::geom2d::BSplineCurve2d> {
    c.bspline().ok_or(crate::Error::NoSuchObject("Geom2dAdaptor_Curve::BSpline"))
}
fn a2_bz(c: &Curve2dAdaptor) -> Result<&occt_geom::geom2d::BezierCurve2d> {
    Ok(c.bezier()?)
}
fn a2_bs(c: &Curve2dAdaptor) -> Result<&occt_geom::geom2d::BSplineCurve2d> {
    Ok(c.bspline()?)
}

impl_2d!(Geom2dAdaptorCurve, g2_bz, g2_bs);
impl_2d!(Curve2dAdaptor, a2_bz, a2_bs);
