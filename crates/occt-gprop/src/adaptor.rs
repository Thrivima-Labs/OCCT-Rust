//! Private stand-ins for the adaptors BRepGProp evaluates through, limited to what it calls (type, bounds, D0/D1):
//!
//! - `SurfaceAdaptor`: BRepAdaptor_Surface = GeomAdaptor_TransformedSurface over GeomAdaptor_Surface
//!   (ModelingData/TKBRep/BRepAdaptor/BRepAdaptor_Surface.cxx, TKG3d/GeomAdaptor/GeomAdaptor_TransformedSurface.cxx,
//!   GeomAdaptor_Surface.cxx: load, EvalD0, EvalD1, RebuildCache, selectTrimSpans; Geom_ExtrusionUtils.pxx and
//!   Geom_RevolutionUtils.pxx for swept surfaces).
//! - `Curve2dAdaptor`: Geom2dAdaptor_Curve (TKG2d/Geom2dAdaptor/Geom2dAdaptor_Curve.cxx: load, EvalD0, EvalD1,
//!   RebuildCache, IsBoundary).
//!
//! Follow-up: occt-geom is getting the full GeomAdaptor_Surface and Geom2dAdaptor_Curve (another contributor's
//! work in progress); once they land, these private copies should be replaced by them.
//!
//! OCCT 8 evaluates elementary kinds with ElSLib/ElCLib on the gp value, Bezier and B-spline kinds through a
//! BSplSLib/BSplCLib cache of the current span (B-splines evaluate locally, `LocalD1`, exactly at a trim bound that
//! is a knot), and swept surfaces through a GeomAdaptor_Curve of their basis (so a B-spline basis evaluates through
//! its own cache). The cache is a `RefCell`, as `GeomAdaptorCurve` in occt-geom does: an adaptor is `Send`, not
//! `Sync`, like OCCT's (one per thread).

use std::cell::RefCell;

use occt_bspl::bsplclib as bsc;
use occt_bspl::cache::CurveCache;
use occt_bspl::scache::SurfaceCache;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{BSplineSurface, BezierSurface, GeomAdaptorCurve, GeomSurface, HSurface, Surface};
use occt_gp::{
    elclib, elslib, precision, Ax1, Circ2d, Cone, Cylinder, Elips2d, Hypr2d, Lin2d, Parab2d, Pln,
    Pnt, Pnt2d, Sphere, Torus, Trsf, TrsfForm, Vec2d, Vec3, XY, XYZ,
};

use crate::Error;

type Result<T> = std::result::Result<T, Error>;

fn geom(e: occt_geom::Error) -> Error {
    Error::Geom(e)
}

/// GeomAbs_SurfaceType.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SurfaceType {
    Plane,
    Cylinder,
    Cone,
    Sphere,
    Torus,
    BezierSurface,
    BSplineSurface,
    SurfaceOfRevolution,
    SurfaceOfExtrusion,
    OffsetSurface,
    OtherSurface,
}

/// GeomAbs_CurveType (2D).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveType {
    Line,
    Circle,
    Ellipse,
    Hyperbola,
    Parabola,
    BezierCurve,
    BSplineCurve,
    OffsetCurve,
    OtherCurve,
}

#[derive(Debug)]
enum SurfData {
    Plane(Pln),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
    Bezier(RefCell<Option<Box<SurfaceCache>>>),
    BSpline(RefCell<Option<Box<SurfaceCache>>>),
    Extrusion { basis: GeomAdaptorCurve, dir: XYZ },
    Revolution { basis: GeomAdaptorCurve, axis: Ax1 },
    Other,
}

/// BRepAdaptor_Surface: a face's surface restricted to its UV bounds, evaluated in the face's location.
#[derive(Debug)]
pub struct SurfaceAdaptor {
    /// The surface GeomAdaptor_Surface keeps (the basis of a rectangular trimmed surface).
    surface: HSurface,
    kind: SurfaceType,
    data: SurfData,
    u_first: f64,
    u_last: f64,
    v_first: f64,
    v_last: f64,
    trsf: Trsf,
}

/// PosTol of GeomAdaptor_Surface.cxx / Geom2dAdaptor_Curve.cxx.
const POS_TOL: f64 = precision::p_confusion() * 0.5;

impl SurfaceAdaptor {
    /// GeomAdaptor_TransformedSurface::Load(S, UFirst, ULast, VFirst, VLast, Trsf) with TolU = TolV = 0.
    pub fn new(
        s: &HSurface,
        u_first: f64,
        u_last: f64,
        v_first: f64,
        v_last: f64,
        trsf: Trsf,
    ) -> Result<Self> {
        let mut s = s.clone();
        // GeomAdaptor_Surface::load: a rectangular trimmed surface is replaced by its basis (recursively).
        while let Surface::RectangularTrimmed(t) = &*s {
            let b = t.basis_surface().clone();
            s = b;
        }
        let (kind, data) = match &*s {
            Surface::Plane(p) => (SurfaceType::Plane, SurfData::Plane(p.pln())),
            Surface::Cylinder(c) => (SurfaceType::Cylinder, SurfData::Cylinder(c.cylinder())),
            Surface::Cone(c) => (
                SurfaceType::Cone,
                SurfData::Cone(c.cone().map_err(Error::Geom)?),
            ),
            Surface::Sphere(c) => (SurfaceType::Sphere, SurfData::Sphere(c.sphere())),
            Surface::Torus(c) => (
                SurfaceType::Torus,
                SurfData::Torus(c.torus().map_err(Error::Geom)?),
            ),
            Surface::Bezier(_) => (
                SurfaceType::BezierSurface,
                SurfData::Bezier(RefCell::new(None)),
            ),
            Surface::BSpline(_) => (
                SurfaceType::BSplineSurface,
                SurfData::BSpline(RefCell::new(None)),
            ),
            Surface::LinearExtrusion(e) => {
                let basis = GeomAdaptorCurve::with_bounds(e.basis_curve(), u_first, u_last)
                    .map_err(geom)?;
                (
                    SurfaceType::SurfaceOfExtrusion,
                    SurfData::Extrusion {
                        basis,
                        dir: e.direction().xyz(),
                    },
                )
            }
            Surface::Revolution(r) => {
                let basis = GeomAdaptorCurve::with_bounds(r.basis_curve(), v_first, v_last)
                    .map_err(geom)?;
                (
                    SurfaceType::SurfaceOfRevolution,
                    SurfData::Revolution {
                        basis,
                        axis: r.axis(),
                    },
                )
            }
            Surface::Offset(_) => (SurfaceType::OffsetSurface, SurfData::Other),
            Surface::RectangularTrimmed(_) => unreachable!("unwrapped above"),
        };
        Ok(SurfaceAdaptor {
            surface: s,
            kind,
            data,
            u_first,
            u_last,
            v_first,
            v_last,
            trsf,
        })
    }

    #[inline]
    pub fn get_type(&self) -> SurfaceType {
        self.kind
    }
    /// GeomSurfaceOriginal: the untransformed surface.
    #[inline]
    pub fn surface(&self) -> &HSurface {
        &self.surface
    }
    #[inline]
    pub fn first_u_parameter(&self) -> f64 {
        self.u_first
    }
    #[inline]
    pub fn last_u_parameter(&self) -> f64 {
        self.u_last
    }
    #[inline]
    pub fn first_v_parameter(&self) -> f64 {
        self.v_first
    }
    #[inline]
    pub fn last_v_parameter(&self) -> f64 {
        self.v_last
    }

    pub fn bspline(&self) -> Option<&BSplineSurface> {
        match &*self.surface {
            Surface::BSpline(b) => Some(b),
            _ => None,
        }
    }
    pub fn bezier(&self) -> Option<&BezierSurface> {
        match &*self.surface {
            Surface::Bezier(b) => Some(b),
            _ => None,
        }
    }
    /// The basis curve of a surface of linear extrusion (GeomAdaptor_Curve of it).
    pub fn extrusion_basis(&self) -> Option<&GeomAdaptorCurve> {
        match &self.data {
            SurfData::Extrusion { basis, .. } => Some(basis),
            _ => None,
        }
    }
    pub fn plane(&self) -> Option<&Pln> {
        match &self.data {
            SurfData::Plane(p) => Some(p),
            _ => None,
        }
    }
    pub fn cylinder(&self) -> Option<&Cylinder> {
        match &self.data {
            SurfData::Cylinder(p) => Some(p),
            _ => None,
        }
    }
    pub fn cone(&self) -> Option<&Cone> {
        match &self.data {
            SurfData::Cone(p) => Some(p),
            _ => None,
        }
    }
    pub fn sphere(&self) -> Option<&Sphere> {
        match &self.data {
            SurfData::Sphere(p) => Some(p),
            _ => None,
        }
    }
    pub fn torus(&self) -> Option<&Torus> {
        match &self.data {
            SurfData::Torus(p) => Some(p),
            _ => None,
        }
    }

    fn rebuild_cache(
        &self,
        cache: &RefCell<Option<Box<SurfaceCache>>>,
        u: f64,
        v: f64,
    ) -> Result<()> {
        let mut slot = cache.borrow_mut();
        match &*self.surface {
            Surface::Bezier(bz) => {
                let (du, dv) = (bz.u_degree(), bz.v_degree());
                let (fu, fv) = (bsc::flat_bezier_knots(du), bsc::flat_bezier_knots(dv));
                let w = if bz.is_u_rational() || bz.is_v_rational() {
                    Some(bz.weights())
                } else {
                    None
                };
                let c = slot.get_or_insert_with(|| {
                    Box::new(SurfaceCache::new(du, false, fu, dv, false, fv, w.is_some()))
                });
                c.build_cache(u, v, fu, fv, bz.poles(), bz.nb_v_poles() as usize, w)
                    .map_err(Error::Bspl)?;
            }
            Surface::BSpline(bs) => {
                let (fu, fv) = (bs.u_knot_sequence(), bs.v_knot_sequence());
                let w = bs.weights_opt();
                let c = slot.get_or_insert_with(|| {
                    Box::new(SurfaceCache::new(
                        bs.u_degree(),
                        bs.is_u_periodic(),
                        fu,
                        bs.v_degree(),
                        bs.is_v_periodic(),
                        fv,
                        w.is_some(),
                    ))
                });
                c.build_cache(u, v, fu, fv, bs.poles(), bs.nb_v_poles() as usize, w)
                    .map_err(Error::Bspl)?;
            }
            _ => {}
        }
        Ok(())
    }

    /// GeomAdaptor_Surface::EvalD1 (untransformed).
    fn eval_d1_local(&self, uu: f64, vv: f64) -> Result<(Pnt, Vec3, Vec3)> {
        // TolU = TolV = 0: a parameter snaps to a bound only when equal to it.
        let (mut usid, mut vsid) = (0, 0);
        let (mut u, mut v) = (uu, vv);
        if (uu - self.u_first).abs() <= 0.0 {
            usid = 1;
            u = self.u_first;
        } else if (uu - self.u_last).abs() <= 0.0 {
            usid = -1;
            u = self.u_last;
        }
        if (vv - self.v_first).abs() <= 0.0 {
            vsid = 1;
            v = self.v_first;
        } else if (vv - self.v_last).abs() <= 0.0 {
            vsid = -1;
            v = self.v_last;
        }
        Ok(match &self.data {
            SurfData::Plane(p) => elslib::d1_pln(u, v, p),
            SurfData::Cylinder(p) => elslib::d1_cylinder(u, v, p),
            SurfData::Cone(p) => elslib::d1_cone(u, v, p),
            SurfData::Sphere(p) => elslib::d1_sphere(u, v, p),
            SurfData::Torus(p) => elslib::d1_torus(u, v, p),
            SurfData::Bezier(cache) => {
                if cache.borrow().is_none() {
                    self.rebuild_cache(cache, uu, vv)?;
                }
                let r = cache.borrow().as_ref().expect("cache").d1(uu, vv);
                (
                    Pnt::new(r[0][0], r[0][1], r[0][2]),
                    Vec3::new(r[1][0], r[1][1], r[1][2]),
                    Vec3::new(r[2][0], r[2][1], r[2][2]),
                )
            }
            SurfData::BSpline(cache) => {
                let bs = self.bspline().expect("B-spline");
                if usid != 0 || vsid != 0 {
                    if let Some((u2, v2, s)) = select_trim_spans(bs, u, v, usid, vsid)? {
                        let r = bs.local_d1(u2, v2, s.0, s.1, s.2, s.3).map_err(geom)?;
                        return Ok((r.p, r.d1u, r.d1v));
                    }
                }
                let valid = matches!(cache.borrow().as_ref(), Some(c) if c.is_cache_valid(uu, vv));
                if !valid {
                    self.rebuild_cache(cache, uu, vv)?;
                }
                let r = cache.borrow().as_ref().expect("cache").d1(uu, vv);
                (
                    Pnt::new(r[0][0], r[0][1], r[0][2]),
                    Vec3::new(r[1][0], r[1][1], r[1][2]),
                    Vec3::new(r[2][0], r[2][1], r[2][2]),
                )
            }
            SurfData::Extrusion { basis, dir } => {
                // Geom_ExtrusionUtils::D1 (CalculateD1)
                let c = basis.d1(u).map_err(geom)?;
                (Pnt(c.p.xyz() + v * *dir), c.d1, Vec3(*dir))
            }
            SurfData::Revolution { basis, axis } => {
                // Geom_RevolutionUtils::D1 (CalculateD1)
                let c = basis.d1(v).map_err(geom)?;
                let mut p = c.p;
                let cq = c.p.xyz() - axis.location().xyz();
                let mut d1u = Vec3(axis.direction().xyz().crossed(cq));
                if d1u.square_magnitude() < precision::square_confusion() {
                    d1u = Vec3::new(0.0, 0.0, 0.0);
                }
                let mut rot = Trsf::default();
                rot.set_rotation(axis, u);
                p.transform(&rot);
                d1u.transform(&rot);
                let mut d1v = c.d1;
                d1v.transform(&rot);
                (p, d1u, d1v)
            }
            SurfData::Other => {
                let r = self.surface.d1(u, v).map_err(geom)?;
                (r.p, r.d1u, r.d1v)
            }
        })
    }

    /// The point and first derivatives as [`d1`](Self::d1) gives them, but a B-spline surface's
    /// inside its bounds evaluated on its own spans (not a port; `vinert_full`). The adaptor keeps
    /// one span's polynomial cache, rebuilt whenever a point falls in another span: integration
    /// nodes across a surface with hundreds of knots fall in a new span almost every time, and
    /// the rebuild costs several evaluations.
    pub fn d1_spanwise(&self, u: f64, v: f64) -> Result<(Pnt, Vec3, Vec3)> {
        if let (SurfData::BSpline(_), Some(bs)) = (&self.data, self.bspline()) {
            if u > self.u_first && u < self.u_last && v > self.v_first && v < self.v_last {
                let r = occt_geom::GeomSurface::d1(bs, u, v).map_err(geom)?;
                let (mut p, mut du, mut dv) = (r.p, r.d1u, r.d1v);
                if self.trsf.form() != TrsfForm::Identity {
                    p.transform(&self.trsf);
                    du.transform(&self.trsf);
                    dv.transform(&self.trsf);
                }
                return Ok((p, du, dv));
            }
        }
        self.d1(u, v)
    }

    /// GeomAdaptor_TransformedSurface::EvalD1: the point and first derivatives, transformed by the location.
    #[inline]
    pub fn d1(&self, u: f64, v: f64) -> Result<(Pnt, Vec3, Vec3)> {
        let (mut p, mut du, mut dv) = self.eval_d1_local(u, v)?;
        if self.trsf.form() != TrsfForm::Identity {
            p.transform(&self.trsf);
            du.transform(&self.trsf);
            dv.transform(&self.trsf);
        }
        Ok((p, du, dv))
    }

    /// GeomAdaptor_TransformedSurface::EvalD0 (GeomAdaptor_Surface::EvalD0 does not snap to the bounds).
    pub fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        let mut p = match &self.data {
            SurfData::Plane(p) => elslib::value_pln(u, v, p),
            SurfData::Cylinder(p) => elslib::value_cylinder(u, v, p),
            SurfData::Cone(p) => elslib::value_cone(u, v, p),
            SurfData::Sphere(p) => elslib::value_sphere(u, v, p),
            SurfData::Torus(p) => elslib::value_torus(u, v, p),
            _ => self.eval_d0_other(u, v)?,
        };
        if self.trsf.form() != TrsfForm::Identity {
            p.transform(&self.trsf);
        }
        Ok(p)
    }

    fn eval_d0_other(&self, u: f64, v: f64) -> Result<Pnt> {
        match &self.data {
            SurfData::Bezier(cache) => {
                if cache.borrow().is_none() {
                    self.rebuild_cache(cache, u, v)?;
                }
                let r = cache.borrow().as_ref().expect("cache").d0(u, v);
                Ok(Pnt::new(r[0], r[1], r[2]))
            }
            SurfData::BSpline(cache) => {
                let valid = matches!(cache.borrow().as_ref(), Some(c) if c.is_cache_valid(u, v));
                if !valid {
                    self.rebuild_cache(cache, u, v)?;
                }
                let r = cache.borrow().as_ref().expect("cache").d0(u, v);
                Ok(Pnt::new(r[0], r[1], r[2]))
            }
            SurfData::Extrusion { basis, dir } => {
                let c = basis.d0(u).map_err(geom)?;
                Ok(Pnt(c.xyz() + v * *dir))
            }
            SurfData::Revolution { basis, axis } => {
                let mut p = basis.d0(v).map_err(geom)?;
                let mut rot = Trsf::default();
                rot.set_rotation(axis, u);
                p.transform(&rot);
                Ok(p)
            }
            _ => self.surface.d0(u, v).map_err(geom),
        }
    }
}

/// selectSpan of GeomAdaptor_Surface.cxx (OCCT's branches kept, including the ones with the same result).
#[allow(clippy::if_same_then_else)]
fn select_span(side: i32, lf: i32, ll: i32, first_knot: i32, last_knot: i32) -> (i32, i32) {
    if lf != ll {
        if lf < first_knot {
            (first_knot, first_knot + 1)
        } else if ll > last_knot {
            (last_knot - 1, last_knot)
        } else if lf >= last_knot - 1 {
            (last_knot - 1, last_knot)
        } else if ll <= first_knot + 1 {
            (first_knot, first_knot + 1)
        } else if lf > ll {
            (ll - 1, ll)
        } else {
            (lf, ll)
        }
    } else if lf <= first_knot {
        (first_knot, first_knot + 1)
    } else if ll >= last_knot {
        (last_knot - 1, last_knot)
    } else if side == -1 {
        (lf - 1, ll)
    } else {
        (lf, ll + 1)
    }
}

/// selectTrimSpan: (parameter, first span, last span).
#[allow(clippy::too_many_arguments)]
fn select_trim_span(
    p: f64,
    lf: i32,
    ll: i32,
    side: i32,
    fk: i32,
    lk: i32,
    knots: &[f64],
    periodic: bool,
) -> (f64, i32, i32) {
    let (mut p, mut lf, mut ll) = (p, lf, ll);
    if periodic && lf == ll && (lf == fk || lf == lk) {
        if side < 0 {
            lf = lk;
            ll = lk;
            p = knots[(lk - 1) as usize];
        } else if side > 0 {
            lf = fk;
            ll = fk;
            p = knots[(fk - 1) as usize];
        }
    }
    let (a, b) = select_span(side, lf, ll, fk, lk);
    (p, a, b)
}

/// selectTrimSpans: when (u, v) is at a knot in either direction, the parameters and spans for LocalD*.
type Spans = (i32, i32, i32, i32);
fn select_trim_spans(
    bs: &BSplineSurface,
    u: f64,
    v: f64,
    usid: i32,
    vsid: i32,
) -> Result<Option<(f64, f64, Spans)>> {
    let (uf, ul) = bs.locate_u(u, 0.0, false).map_err(geom)?;
    let (vf, vl) = bs.locate_v(v, 0.0, false).map_err(geom)?;
    if !(uf == ul || vf == vl) {
        return Ok(None);
    }
    let (u2, a, b) = select_trim_span(
        u,
        uf,
        ul,
        usid,
        bs.first_u_knot_index(),
        bs.last_u_knot_index(),
        bs.u_knots(),
        bs.is_u_periodic(),
    );
    let (v2, c, d) = select_trim_span(
        v,
        vf,
        vl,
        vsid,
        bs.first_v_knot_index(),
        bs.last_v_knot_index(),
        bs.v_knots(),
        bs.is_v_periodic(),
    );
    Ok(Some((u2, v2, (a, b, c, d))))
}

// -------------------------------------------------------------------------------------------- 2D curves

#[derive(Debug)]
enum C2Data {
    Line(Lin2d),
    Circle(Circ2d),
    Ellipse(Elips2d),
    Hyperbola(Hypr2d),
    Parabola(Parab2d),
    Bezier(RefCell<Option<Box<CurveCache<2>>>>),
    BSpline(RefCell<Option<Box<CurveCache<2>>>>),
    Other,
}

/// Geom2dAdaptor_Curve.
#[derive(Debug)]
pub struct Curve2dAdaptor {
    /// The loaded curve (the basis of a trimmed curve).
    curve: HCurve2d,
    kind: CurveType,
    data: C2Data,
    first: f64,
    last: f64,
}

#[inline]
fn p2(a: [f64; 2]) -> Pnt2d {
    Pnt2d(XY::new(a[0], a[1]))
}
#[inline]
fn v2(a: [f64; 2]) -> Vec2d {
    Vec2d(XY::new(a[0], a[1]))
}

impl Curve2dAdaptor {
    /// Geom2dAdaptor_Curve::Load(C, UFirst, ULast) (a trimmed curve is replaced by its basis).
    pub fn new(c: &HCurve2d, first: f64, last: f64) -> Curve2dAdaptor {
        let mut c = c.clone();
        while let Curve2d::Trimmed(t) = &*c {
            let b = t.basis_curve().clone();
            c = b;
        }
        let (kind, data) = match &*c {
            Curve2d::Line(l) => (CurveType::Line, C2Data::Line(l.lin2d())),
            Curve2d::Circle(l) => (CurveType::Circle, C2Data::Circle(l.circ2d())),
            Curve2d::Ellipse(l) => (CurveType::Ellipse, C2Data::Ellipse(l.elips2d())),
            Curve2d::Hyperbola(l) => (CurveType::Hyperbola, C2Data::Hyperbola(l.hypr2d())),
            Curve2d::Parabola(l) => (CurveType::Parabola, C2Data::Parabola(l.parab2d())),
            Curve2d::Bezier(_) => (CurveType::BezierCurve, C2Data::Bezier(RefCell::new(None))),
            Curve2d::BSpline(_) => (CurveType::BSplineCurve, C2Data::BSpline(RefCell::new(None))),
            Curve2d::Offset(_) => (CurveType::OffsetCurve, C2Data::Other),
            Curve2d::Trimmed(_) => unreachable!("unwrapped above"),
        };
        Curve2dAdaptor {
            curve: c,
            kind,
            data,
            first,
            last,
        }
    }

    #[inline]
    pub fn get_type(&self) -> CurveType {
        self.kind
    }
    #[inline]
    pub fn curve(&self) -> &HCurve2d {
        &self.curve
    }
    #[inline]
    pub fn first_parameter(&self) -> f64 {
        self.first
    }
    #[inline]
    pub fn last_parameter(&self) -> f64 {
        self.last
    }
    pub fn line(&self) -> Option<&Lin2d> {
        match &self.data {
            C2Data::Line(l) => Some(l),
            _ => None,
        }
    }

    fn rebuild_cache(&self, cache: &RefCell<Option<Box<CurveCache<2>>>>, u: f64) -> Result<()> {
        let mut slot = cache.borrow_mut();
        match &*self.curve {
            Curve2d::Bezier(bz) => {
                let deg = bz.degree();
                let flat = bsc::flat_bezier_knots(deg);
                let w = bz.weights_opt();
                let c = slot.get_or_insert_with(|| {
                    Box::new(CurveCache::new(deg, false, flat, w.is_some()))
                });
                c.build_cache(u, flat, bz.poles_xy(), w)
                    .map_err(Error::Bspl)?;
            }
            Curve2d::BSpline(bs) => {
                let flat = bs.knot_sequence();
                let w = bs.weights_opt();
                let c = slot.get_or_insert_with(|| {
                    Box::new(CurveCache::new(
                        bs.degree(),
                        bs.is_periodic(),
                        flat,
                        w.is_some(),
                    ))
                });
                c.build_cache(u, flat, bs.poles_xy(), w)
                    .map_err(Error::Bspl)?;
            }
            _ => {}
        }
        Ok(())
    }

    /// Geom2dAdaptor_Curve::IsBoundary
    fn is_boundary(&self, u: f64) -> Option<(i32, i32)> {
        let Curve2d::BSpline(bs) = &*self.curve else {
            return None;
        };
        if u == self.first {
            let (mut s, mut f) = bs.locate_u(self.first, POS_TOL, false);
            if s < 1 {
                s = 1;
            }
            if s >= f {
                f = s + 1;
            }
            Some((s, f))
        } else if u == self.last {
            let (mut s, mut f) = bs.locate_u(self.last, POS_TOL, false);
            if f > bs.nb_knots() {
                f = bs.nb_knots();
            }
            if s >= f {
                s = f - 1;
            }
            Some((s, f))
        } else {
            None
        }
    }

    /// Geom2dAdaptor_Curve::EvalD1
    pub fn d1(&self, u: f64) -> Result<(Pnt2d, Vec2d)> {
        Ok(match &self.data {
            C2Data::Line(l) => elclib::d1_lin2d(u, l),
            C2Data::Circle(c) => elclib::d1_circ2d(u, c),
            C2Data::Ellipse(c) => elclib::d1_elips2d(u, c),
            C2Data::Hyperbola(c) => elclib::d1_hypr2d(u, c),
            C2Data::Parabola(c) => elclib::d1_parab2d(u, c),
            C2Data::Bezier(cache) => {
                if cache.borrow().is_none() {
                    self.rebuild_cache(cache, u)?;
                }
                let (p, d) = cache.borrow().as_ref().expect("cache").d1(u);
                (p2(p), v2(d))
            }
            C2Data::BSpline(cache) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    let Curve2d::BSpline(bs) = &*self.curve else {
                        unreachable!()
                    };
                    let r = bs.local_d1(u, s, f).map_err(geom)?;
                    return Ok((r.p, r.d1));
                }
                let valid = matches!(cache.borrow().as_ref(), Some(c) if c.is_cache_valid(u));
                if !valid {
                    self.rebuild_cache(cache, u)?;
                }
                let (p, d) = cache.borrow().as_ref().expect("cache").d1(u);
                (p2(p), v2(d))
            }
            C2Data::Other => {
                let r = self.curve.d1(u).map_err(geom)?;
                (r.p, r.d1)
            }
        })
    }

    /// Geom2dAdaptor_Curve::EvalD0
    pub fn d0(&self, u: f64) -> Result<Pnt2d> {
        Ok(match &self.data {
            C2Data::Line(l) => elclib::value_lin2d(u, l),
            C2Data::Circle(c) => elclib::value_circ2d(u, c),
            C2Data::Ellipse(c) => elclib::value_elips2d(u, c),
            C2Data::Hyperbola(c) => elclib::value_hypr2d(u, c),
            C2Data::Parabola(c) => elclib::value_parab2d(u, c),
            C2Data::Bezier(cache) => {
                if cache.borrow().is_none() {
                    self.rebuild_cache(cache, u)?;
                }
                p2(cache.borrow().as_ref().expect("cache").d0(u))
            }
            C2Data::BSpline(cache) => {
                if let Some((s, f)) = self.is_boundary(u) {
                    let Curve2d::BSpline(bs) = &*self.curve else {
                        unreachable!()
                    };
                    return bs.local_d0(u, s, f).map_err(geom);
                }
                let valid = matches!(cache.borrow().as_ref(), Some(c) if c.is_cache_valid(u));
                if !valid {
                    self.rebuild_cache(cache, u)?;
                }
                p2(cache.borrow().as_ref().expect("cache").d0(u))
            }
            C2Data::Other => self.curve.d0(u).map_err(geom)?,
        })
    }
}
