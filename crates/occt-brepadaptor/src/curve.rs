//! Adaptor3d_Curve as a closed enum, and GeomAdaptor_TransformedCurve.
//!
//! Port of Adaptor3d_Curve.hxx and GeomAdaptor_TransformedCurve.cxx (TKG3d). The variants are the 3D curve
//! adaptors of TKG3d/TKBRep: GeomAdaptor_Curve, Adaptor3d_CurveOnSurface, GeomAdaptor_TransformedCurve (the base
//! of BRepAdaptor_Curve, which is carried with its edge) and BRepAdaptor_CompCurve.

use crate::brep::BRepAdaptorCurve;
use crate::comp_curve::CompCurve;
use crate::curve_on_surface::CurveOnSurface;
use crate::error::{Error, Result};
use occt_geom::{
    BSplineCurve, BezierCurve, CurveD1, CurveD2, CurveD3, CurveType, GeomAdaptorCurve, HCurve, OffsetCurve, Shape,
};
use occt_gp::{Circ, Elips, Hypr, Lin, Parab, Pnt, Trsf, TrsfForm, Vec3};

/// GeomAdaptor_TransformedCurve: a 3D curve or a curve on surface, evaluated then moved by a transformation.
#[derive(Clone, Debug, Default)]
pub struct TransformedCurve {
    pub(crate) curve: GeomAdaptorCurve,
    pub(crate) con_surf: Option<Box<CurveOnSurface>>,
    pub(crate) trsf: Trsf,
}

impl TransformedCurve {
    /// GeomAdaptor_TransformedCurve(C, Trsf).
    pub fn new(c: &HCurve, trsf: &Trsf) -> Result<TransformedCurve> {
        Ok(TransformedCurve { curve: GeomAdaptorCurve::new(c)?, con_surf: None, trsf: *trsf })
    }
    /// GeomAdaptor_TransformedCurve(C, First, Last, Trsf).
    pub fn with_bounds(c: &HCurve, first: f64, last: f64, trsf: &Trsf) -> Result<TransformedCurve> {
        Ok(TransformedCurve { curve: GeomAdaptorCurve::with_bounds(c, first, last)?, con_surf: None, trsf: *trsf })
    }
    /// A curve on surface moved by a transformation (LoadCurveOnSurface + SetTrsf).
    pub fn on_surface(cs: CurveOnSurface, trsf: &Trsf) -> TransformedCurve {
        TransformedCurve { curve: GeomAdaptorCurve::default(), con_surf: Some(Box::new(cs)), trsf: *trsf }
    }
    pub fn set_trsf(&mut self, t: &Trsf) {
        self.trsf = *t;
    }
    pub fn trsf(&self) -> &Trsf {
        &self.trsf
    }
    pub fn is_3d_curve(&self) -> bool {
        self.con_surf.is_none()
    }
    pub fn is_curve_on_surface(&self) -> bool {
        self.con_surf.is_some()
    }
    /// Curve(): the GeomAdaptor_Curve (empty for a curve on surface).
    pub fn curve(&self) -> &GeomAdaptorCurve {
        &self.curve
    }
    /// CurveOnSurface().
    pub fn curve_on_surface(&self) -> Option<&CurveOnSurface> {
        self.con_surf.as_deref()
    }
    pub fn first_parameter(&self) -> f64 {
        match &self.con_surf {
            None => self.curve.first_parameter(),
            Some(c) => c.first_parameter(),
        }
    }
    pub fn last_parameter(&self) -> f64 {
        match &self.con_surf {
            None => self.curve.last_parameter(),
            Some(c) => c.last_parameter(),
        }
    }
    pub fn continuity(&self) -> Result<Shape> {
        match &self.con_surf {
            None => Ok(self.curve.continuity()?),
            Some(c) => c.continuity(),
        }
    }
    pub fn nb_intervals(&self, s: Shape) -> Result<i32> {
        match &self.con_surf {
            None => Ok(self.curve.nb_intervals(s)?),
            Some(c) => c.nb_intervals(s),
        }
    }
    pub fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        match &self.con_surf {
            None => Ok(self.curve.intervals(s)?),
            Some(c) => c.intervals(s),
        }
    }
    /// Trim: a new transformed curve on the sub-range, same transformation.
    pub fn trim(&self, first: f64, last: f64, tol: f64) -> Result<TransformedCurve> {
        let mut r = TransformedCurve { trsf: self.trsf, ..Default::default() };
        match &self.con_surf {
            None => {
                let c = self.curve.curve().ok_or(Error::NullObject("GeomAdaptor_TransformedCurve::Trim"))?;
                r.curve.load_with_bounds(c, first, last)?;
            }
            Some(c) => r.con_surf = Some(Box::new(c.trim(first, last, tol)?)),
        }
        Ok(r)
    }
    pub fn is_closed(&self) -> Result<bool> {
        match &self.con_surf {
            None => Ok(self.curve.is_closed()?),
            Some(c) => c.is_closed(),
        }
    }
    pub fn is_periodic(&self) -> Result<bool> {
        match &self.con_surf {
            None => Ok(self.curve.is_periodic()?),
            Some(c) => c.is_periodic(),
        }
    }
    pub fn period(&self) -> Result<f64> {
        match &self.con_surf {
            None => Ok(self.curve.period()?),
            Some(c) => c.period(),
        }
    }
    pub fn resolution(&self, r3d: f64) -> Result<f64> {
        match &self.con_surf {
            None => Ok(self.curve.resolution(r3d)),
            Some(c) => c.resolution(r3d),
        }
    }
    pub fn get_type(&self) -> CurveType {
        match &self.con_surf {
            None => self.curve.get_type(),
            Some(c) => c.get_type(),
        }
    }
    pub fn line(&self) -> Result<Lin> {
        let l = match &self.con_surf {
            None => self.curve.line()?,
            Some(c) => c.line()?,
        };
        Ok(l.transformed(&self.trsf))
    }
    pub fn circle(&self) -> Result<Circ> {
        let c = match &self.con_surf {
            None => self.curve.circle()?,
            Some(c) => c.circle()?,
        };
        Ok(c.transformed(&self.trsf))
    }
    pub fn ellipse(&self) -> Result<Elips> {
        let c = match &self.con_surf {
            None => self.curve.ellipse()?,
            Some(c) => c.ellipse()?,
        };
        Ok(c.transformed(&self.trsf))
    }
    pub fn hyperbola(&self) -> Result<Hypr> {
        let c = match &self.con_surf {
            None => self.curve.hyperbola()?,
            Some(c) => c.hyperbola()?,
        };
        Ok(c.transformed(&self.trsf))
    }
    pub fn parabola(&self) -> Result<Parab> {
        let c = match &self.con_surf {
            None => self.curve.parabola()?,
            Some(c) => c.parabola()?,
        };
        Ok(c.transformed(&self.trsf))
    }
    pub fn degree(&self) -> Result<i32> {
        match &self.con_surf {
            None => Ok(self.curve.degree()?),
            Some(c) => c.degree(),
        }
    }
    pub fn is_rational(&self) -> Result<bool> {
        match &self.con_surf {
            None => Ok(self.curve.is_rational()),
            Some(c) => c.is_rational(),
        }
    }
    pub fn nb_poles(&self) -> Result<i32> {
        match &self.con_surf {
            None => Ok(self.curve.nb_poles()?),
            Some(c) => c.nb_poles(),
        }
    }
    pub fn nb_knots(&self) -> Result<i32> {
        match &self.con_surf {
            None => Ok(self.curve.nb_knots()?),
            Some(c) => c.nb_knots(),
        }
    }
    pub fn bezier(&self) -> Result<BezierCurve> {
        let b = match &self.con_surf {
            None => self.curve.bezier()?.clone(),
            Some(c) => c.bezier()?,
        };
        if self.trsf.form() == TrsfForm::Identity {
            return Ok(b);
        }
        let mut b = b;
        occt_geom::GeomCurve::transform(&mut b, &self.trsf)?;
        Ok(b)
    }
    pub fn bspline(&self) -> Result<BSplineCurve> {
        let b = match &self.con_surf {
            None => self.curve.bspline()?.clone(),
            Some(c) => c.bspline()?,
        };
        if self.trsf.form() == TrsfForm::Identity {
            return Ok(b);
        }
        let mut b = b;
        occt_geom::GeomCurve::transform(&mut b, &self.trsf)?;
        Ok(b)
    }
    pub fn offset_curve(&self) -> Result<OffsetCurve> {
        if !self.is_3d_curve() || self.curve.get_type() != CurveType::OffsetCurve {
            return Err(Error::NoSuchObject("GeomAdaptor_TransformedCurve::OffsetCurve"));
        }
        let mut o = self.curve.offset_curve()?.clone();
        if self.trsf.form() != TrsfForm::Identity {
            occt_geom::GeomCurve::transform(&mut o, &self.trsf)?;
        }
        Ok(o)
    }
    pub fn d0(&self, u: f64) -> Result<Pnt> {
        let mut p = match &self.con_surf {
            None => self.curve.d0(u)?,
            Some(c) => c.d0(u)?,
        };
        p.transform(&self.trsf);
        Ok(p)
    }
    pub fn d1(&self, u: f64) -> Result<CurveD1> {
        let mut r = match &self.con_surf {
            None => self.curve.d1(u)?,
            Some(c) => c.d1(u)?,
        };
        r.p.transform(&self.trsf);
        r.d1.transform(&self.trsf);
        Ok(r)
    }
    pub fn d2(&self, u: f64) -> Result<CurveD2> {
        let mut r = match &self.con_surf {
            None => self.curve.d2(u)?,
            Some(c) => c.d2(u)?,
        };
        r.p.transform(&self.trsf);
        r.d1.transform(&self.trsf);
        r.d2.transform(&self.trsf);
        Ok(r)
    }
    pub fn d3(&self, u: f64) -> Result<CurveD3> {
        let mut r = match &self.con_surf {
            None => self.curve.d3(u)?,
            Some(c) => c.d3(u)?,
        };
        r.p.transform(&self.trsf);
        r.d1.transform(&self.trsf);
        r.d2.transform(&self.trsf);
        r.d3.transform(&self.trsf);
        Ok(r)
    }
    pub fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        let mut v = match &self.con_surf {
            None => self.curve.dn(u, n)?,
            Some(c) => c.dn(u, n)?,
        };
        v.transform(&self.trsf);
        Ok(v)
    }
}

/// An Adaptor3d_Curve.
#[derive(Clone, Debug)]
pub enum CurveAdaptor {
    /// GeomAdaptor_Curve.
    Geom(GeomAdaptorCurve),
    /// Adaptor3d_CurveOnSurface.
    OnSurface(Box<CurveOnSurface>),
    /// GeomAdaptor_TransformedCurve.
    Transformed(Box<TransformedCurve>),
    /// BRepAdaptor_Curve.
    BRep(Box<BRepAdaptorCurve>),
    /// BRepAdaptor_CompCurve.
    Comp(Box<CompCurve>),
}

impl From<GeomAdaptorCurve> for CurveAdaptor {
    fn from(c: GeomAdaptorCurve) -> Self {
        CurveAdaptor::Geom(c)
    }
}
impl From<CurveOnSurface> for CurveAdaptor {
    fn from(c: CurveOnSurface) -> Self {
        CurveAdaptor::OnSurface(Box::new(c))
    }
}
impl From<BRepAdaptorCurve> for CurveAdaptor {
    fn from(c: BRepAdaptorCurve) -> Self {
        CurveAdaptor::BRep(Box::new(c))
    }
}
impl From<CompCurve> for CurveAdaptor {
    fn from(c: CompCurve) -> Self {
        CurveAdaptor::Comp(Box::new(c))
    }
}

macro_rules! dispatch {
    ($self:ident, $c:ident => $geom:expr, $other:expr) => {
        match $self {
            CurveAdaptor::Geom($c) => $geom,
            CurveAdaptor::OnSurface($c) => $other,
            CurveAdaptor::Transformed($c) => $other,
            CurveAdaptor::BRep($c) => $other,
            CurveAdaptor::Comp($c) => $other,
        }
    };
}

impl CurveAdaptor {
    pub fn first_parameter(&self) -> f64 {
        dispatch!(self, c => c.first_parameter(), c.first_parameter())
    }
    pub fn last_parameter(&self) -> f64 {
        dispatch!(self, c => c.last_parameter(), c.last_parameter())
    }
    pub fn continuity(&self) -> Result<Shape> {
        dispatch!(self, c => Ok(c.continuity()?), c.continuity())
    }
    pub fn nb_intervals(&self, s: Shape) -> Result<i32> {
        dispatch!(self, c => Ok(c.nb_intervals(s)?), c.nb_intervals(s))
    }
    pub fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        dispatch!(self, c => Ok(c.intervals(s)?), c.intervals(s))
    }
    pub fn trim(&self, first: f64, last: f64, tol: f64) -> Result<CurveAdaptor> {
        Ok(match self {
            CurveAdaptor::Geom(c) => CurveAdaptor::Geom(c.trim(first, last, tol)?),
            CurveAdaptor::OnSurface(c) => CurveAdaptor::OnSurface(Box::new(c.trim(first, last, tol)?)),
            CurveAdaptor::Transformed(c) => CurveAdaptor::Transformed(Box::new(c.trim(first, last, tol)?)),
            CurveAdaptor::BRep(c) => CurveAdaptor::BRep(Box::new(c.trim(first, last, tol)?)),
            CurveAdaptor::Comp(c) => CurveAdaptor::Comp(Box::new(c.trim(first, last, tol)?)),
        })
    }
    pub fn is_closed(&self) -> Result<bool> {
        dispatch!(self, c => Ok(c.is_closed()?), c.is_closed())
    }
    pub fn is_periodic(&self) -> Result<bool> {
        dispatch!(self, c => Ok(c.is_periodic()?), c.is_periodic())
    }
    pub fn period(&self) -> Result<f64> {
        dispatch!(self, c => Ok(c.period()?), c.period())
    }
    pub fn resolution(&self, r3d: f64) -> Result<f64> {
        dispatch!(self, c => Ok(c.resolution(r3d)), c.resolution(r3d))
    }
    pub fn get_type(&self) -> CurveType {
        dispatch!(self, c => c.get_type(), c.get_type())
    }
    pub fn line(&self) -> Result<Lin> {
        dispatch!(self, c => Ok(c.line()?), c.line())
    }
    pub fn circle(&self) -> Result<Circ> {
        dispatch!(self, c => Ok(c.circle()?), c.circle())
    }
    pub fn ellipse(&self) -> Result<Elips> {
        dispatch!(self, c => Ok(c.ellipse()?), c.ellipse())
    }
    pub fn hyperbola(&self) -> Result<Hypr> {
        dispatch!(self, c => Ok(c.hyperbola()?), c.hyperbola())
    }
    pub fn parabola(&self) -> Result<Parab> {
        dispatch!(self, c => Ok(c.parabola()?), c.parabola())
    }
    pub fn degree(&self) -> Result<i32> {
        dispatch!(self, c => Ok(c.degree()?), c.degree())
    }
    pub fn is_rational(&self) -> Result<bool> {
        dispatch!(self, c => Ok(c.is_rational()), c.is_rational())
    }
    pub fn nb_poles(&self) -> Result<i32> {
        dispatch!(self, c => Ok(c.nb_poles()?), c.nb_poles())
    }
    pub fn nb_knots(&self) -> Result<i32> {
        dispatch!(self, c => Ok(c.nb_knots()?), c.nb_knots())
    }
    pub fn bezier(&self) -> Result<BezierCurve> {
        dispatch!(self, c => Ok(c.bezier()?.clone()), c.bezier())
    }
    pub fn bspline(&self) -> Result<BSplineCurve> {
        dispatch!(self, c => Ok(c.bspline()?.clone()), c.bspline())
    }
    #[inline]
    pub fn d0(&self, u: f64) -> Result<Pnt> {
        dispatch!(self, c => Ok(c.d0(u)?), c.d0(u))
    }
    #[inline]
    pub fn value(&self, u: f64) -> Result<Pnt> {
        self.d0(u)
    }
    #[inline]
    pub fn d1(&self, u: f64) -> Result<CurveD1> {
        dispatch!(self, c => Ok(c.d1(u)?), c.d1(u))
    }
    #[inline]
    pub fn d2(&self, u: f64) -> Result<CurveD2> {
        dispatch!(self, c => Ok(c.d2(u)?), c.d2(u))
    }
    #[inline]
    pub fn d3(&self, u: f64) -> Result<CurveD3> {
        dispatch!(self, c => Ok(c.d3(u)?), c.d3(u))
    }
    pub fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        dispatch!(self, c => Ok(c.dn(u, n)?), c.dn(u, n))
    }
}
