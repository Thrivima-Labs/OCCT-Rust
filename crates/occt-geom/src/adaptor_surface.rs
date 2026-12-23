//! GeomAdaptor_Surface (ModelingData/TKG3d/GeomAdaptor/GeomAdaptor_Surface.hxx/.cxx, with the swept evaluations of
//! Geom/Geom_ExtrusionUtils.pxx and Geom/Geom_RevolutionUtils.pxx on a GeomAdaptor_Curve of the basis, and
//! Geom/Geom_OffsetSurfaceUtils.pxx on a GeomAdaptor_Surface of the basis): a Geom surface seen through the
//! Adaptor3d_Surface interface, restricted to `[UFirst, ULast] x [VFirst, VLast]`, with OCCT 8's evaluation paths:
//!
//! - planes, cylinders, cones, spheres and tori evaluate the gp value with ElSLib;
//! - Bezier surfaces through a BSplSLib_Cache built on the first evaluation (one patch, never rebuilt until the
//!   surface is reloaded) for D0..D2, and through Geom for D3/DN;
//! - B-spline surfaces through a BSplSLib_Cache of the current patch, rebuilt when (U, V) leaves it, for D0..D2;
//!   D1/D2/D3/DN within the tolerance of a bound evaluate locally on the knot spans chosen by `selectTrimSpans`
//!   (only when the parameter is exactly at a knot), D3/DN otherwise go to Geom;
//! - extrusions and revolutions on a GeomAdaptor_Curve of the basis curve, restricted to the U (extrusion) or V
//!   (revolution) bounds, so B-spline profiles evaluate through the curve cache;
//! - offset surfaces through Geom (its evaluation representation, the equivalent surface, at the unsnapped
//!   parameters) when Geom_OffsetSurface::Surface gives one, otherwise by Geom_OffsetSurfaceUtils on an adaptor of
//!   the basis.
//!
//! D1..DN first snap a parameter within ToleranceU/V of a bound onto it (the "side"); D0 does not.
//!
//! Reloading the same surface (the same `Arc`) only changes the bounds and tolerances: as in OCCT, the evaluation
//! data (the patch cache, the basis-curve adaptor of a swept surface, the basis adaptor of an offset surface) is
//! kept, so a swept or offset surface keeps evaluating its basis on the bounds of the first load. A rectangular
//! trimmed surface is replaced by its basis (recursively) through Load(basis, bounds), which resets the tolerances.
//!
//! Interior mutability and `Clone` (ShallowCopy) follow `adaptor.rs`: the caches sit in `RefCell`s, the adaptor
//! is `Send` but not `Sync`, and a clone shares the geometry and starts with empty caches.
//!
//! Not ported: OCCT 8's EvalRep hooks of Bezier, B-spline, extrusion and revolution surfaces (null unless a caller
//! sets an evaluation representation, which the Geom port cannot; the offset surface's, always set when it has an
//! equivalent surface, is ported), and the private IfUVBound/Span helpers, which OCCT 8 no longer calls. The osculating-surface branch of
//! the offset evaluation behaves as in occt-geom's Geom_OffsetSurface (Error::NotImplemented at a singular point
//! of a basis with a degenerate boundary).
//!
//! Errors: OCCT's explicit throws become `Err` under the same conditions (Load's bounds check, the Plane .. Torus,
//! degree/pole/knot, Bezier/BSpline, AxeOfRevolution/Direction/BasisCurve/BasisSurface/OffsetValue accessors on
//! the wrong type, the G1/G2 interval requests of offsets, failed swept/offset evaluations). UPeriod/VPeriod's
//! check is compiled out of release OCCT; here they fail like Geom_Surface's on a non-periodic surface.

use std::cell::{Cell, Ref, RefCell};
use std::sync::Arc;

use occt_bspl::scache::SurfaceCache;
use occt_gp::{elslib, precision, Ax1, Cone, Cylinder, Dir, Pln, Pnt, Sphere, Torus, Trsf, Vec3, XYZ};

use crate::bspline_curve::{pnt, vec3};
use crate::offset_surface::eval::{self, OffsetBasis};
use crate::{
    BSplineSurface, BezierSurface, CurveType, Error, GeomAdaptorCurve, GeomSurface, HSurface, OffsetSurface, Result,
    Shape, SurfD1, SurfD2, SurfD3, Surface,
};

/// GeomAbs_SurfaceType.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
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

impl SurfaceType {
    /// The OCCT enum value (GeomAbs_Plane = 0 ... GeomAbs_OtherSurface = 10).
    pub fn as_i32(self) -> i32 {
        self as i32
    }
}

type Cache = RefCell<Option<Box<SurfaceCache>>>;

#[derive(Debug)]
struct BSplineSlot {
    last_slot: Cell<usize>,
    fallback: Cache,
}

impl BSplineSlot {
    #[inline]
    fn new() -> Self {
        Self { last_slot: Cell::new(usize::MAX), fallback: RefCell::new(None) }
    }
}

/// GeomAdaptor_Surface::OffsetData.
#[derive(Debug)]
struct OffsetData {
    basis: GeomAdaptorSurface,
    /// Geom_OffsetSurface holds an evaluation representation (its equivalent surface): evaluation then goes to
    /// Geom at the unsnapped parameters, as OCCT's hasEvalRep branch does.
    eval_rep: bool,
    offset: f64,
    /// Geom_OffsetSurface holds an osculating surface (its use at singular points is not ported).
    osculating: bool,
}

/// GeomAdaptor_Surface::SurfaceDataVariant.
#[derive(Debug)]
enum SurfaceData {
    None,
    Plane(Pln),
    Cylinder(Cylinder),
    Cone(Cone),
    Sphere(Sphere),
    Torus(Torus),
    Extrusion { basis: Box<GeomAdaptorCurve>, direction: XYZ },
    Revolution { basis: Box<GeomAdaptorCurve>, axis: Ax1 },
    Offset(Box<OffsetData>),
    Bezier(Cache),
    BSpline(BSplineSlot),
}

/// GeomAdaptor_Surface.
#[derive(Debug)]
pub struct GeomAdaptorSurface {
    surface: Option<HSurface>,
    u_first: f64,
    u_last: f64,
    v_first: f64,
    v_last: f64,
    tol_u: f64,
    tol_v: f64,
    surface_type: SurfaceType,
    data: SurfaceData,
}

const _: () = {
    const fn assert_send<T: Send>() {}
    assert_send::<GeomAdaptorSurface>();
};

impl Default for GeomAdaptorSurface {
    /// GeomAdaptor_Surface(): no surface, OtherSurface, zero bounds and tolerances.
    fn default() -> Self {
        GeomAdaptorSurface {
            surface: None,
            u_first: 0.0,
            u_last: 0.0,
            v_first: 0.0,
            v_last: 0.0,
            tol_u: 0.0,
            tol_v: 0.0,
            surface_type: SurfaceType::OtherSurface,
            data: SurfaceData::None,
        }
    }
}

impl Clone for GeomAdaptorSurface {
    /// GeomAdaptor_Surface::ShallowCopy: the geometry is shared, the caches start empty, basis adaptors are
    /// shallow-copied too.
    fn clone(&self) -> Self {
        let data = match &self.data {
            SurfaceData::None => SurfaceData::None,
            SurfaceData::Plane(p) => SurfaceData::Plane(*p),
            SurfaceData::Cylinder(c) => SurfaceData::Cylinder(*c),
            SurfaceData::Cone(c) => SurfaceData::Cone(*c),
            SurfaceData::Sphere(s) => SurfaceData::Sphere(*s),
            SurfaceData::Torus(t) => SurfaceData::Torus(*t),
            SurfaceData::Extrusion { basis, direction } => {
                SurfaceData::Extrusion { basis: basis.clone(), direction: *direction }
            }
            SurfaceData::Revolution { basis, axis } => SurfaceData::Revolution { basis: basis.clone(), axis: *axis },
            SurfaceData::Offset(o) => SurfaceData::Offset(Box::new(OffsetData {
                basis: o.basis.clone(),
                eval_rep: o.eval_rep,
                offset: o.offset,
                osculating: o.osculating,
            })),
            SurfaceData::Bezier(_) => SurfaceData::Bezier(RefCell::new(None)),
            SurfaceData::BSpline(_) => SurfaceData::BSpline(BSplineSlot::new()),
        };
        GeomAdaptorSurface {
            surface: self.surface.clone(),
            u_first: self.u_first,
            u_last: self.u_last,
            v_first: self.v_first,
            v_last: self.v_last,
            tol_u: self.tol_u,
            tol_v: self.tol_v,
            surface_type: self.surface_type,
            data,
        }
    }
}

/// selectSpan: the knot span (first, last) for a local evaluation on `side` of a located parameter. The branches
/// follow OCCT's one by one (some give the same span).
#[allow(clippy::if_same_then_else)]
fn select_span(side: i32, located_first: i32, located_last: i32, first_knot: i32, last_knot: i32) -> (i32, i32) {
    if located_first != located_last {
        // not a knot
        if located_first < first_knot {
            (first_knot, first_knot + 1)
        } else if located_last > last_knot {
            (last_knot - 1, last_knot)
        } else if located_first >= last_knot - 1 {
            (last_knot - 1, last_knot)
        } else if located_last <= first_knot + 1 {
            (first_knot, first_knot + 1)
        } else if located_first > located_last {
            (located_last - 1, located_last)
        } else {
            (located_first, located_last)
        }
    } else if located_first <= first_knot {
        (first_knot, first_knot + 1)
    } else if located_last >= last_knot {
        (last_knot - 1, last_knot)
    } else if side == -1 {
        (located_first - 1, located_last)
    } else {
        (located_first, located_last + 1)
    }
}

/// selectTrimSpan: remaps a seam point of a periodic direction to the end of the period the side selects, then
/// selectSpan.
fn select_trim_span(
    parameter: &mut f64,
    located: (i32, i32),
    side: i32,
    first_knot: i32,
    last_knot: i32,
    knots: &[f64],
    periodic: bool,
) -> (i32, i32) {
    let (mut lf, mut ll) = located;
    if periodic && lf == ll && (lf == first_knot || lf == last_knot) {
        if side < 0 {
            lf = last_knot;
            ll = last_knot;
            *parameter = knots[(last_knot - 1) as usize];
        } else if side > 0 {
            lf = first_knot;
            ll = first_knot;
            *parameter = knots[(first_knot - 1) as usize];
        }
    }
    select_span(side, lf, ll, first_knot, last_knot)
}

/// selectTrimSpans: the local spans (UFirst, ULast, VFirst, VLast) when U or V is exactly at a knot (no snapping of
/// nearby samples), with `u` / `v` moved to the seam end the sides select; None otherwise.
fn select_trim_spans(
    s: &BSplineSurface,
    u: &mut f64,
    v: &mut f64,
    u_side: i32,
    v_side: i32,
) -> Result<Option<(i32, i32, i32, i32)>> {
    let lu = s.locate_u(*u, 0.0, false)?;
    let lv = s.locate_v(*v, 0.0, false)?;
    if lu.0 != lu.1 && lv.0 != lv.1 {
        return Ok(None);
    }
    let (u1, u2) =
        select_trim_span(u, lu, u_side, s.first_u_knot_index(), s.last_u_knot_index(), s.u_knots(), s.is_u_periodic());
    let (v1, v2) =
        select_trim_span(v, lv, v_side, s.first_v_knot_index(), s.last_v_knot_index(), s.v_knots(), s.is_v_periodic());
    Ok(Some((u1, u2, v1, v2)))
}

/// LocalContinuity (GeomAdaptor_Surface.cxx's own copy: CN when Index2 == Index1).
fn local_continuity(degree: i32, tk: &[f64], tm: &[i32], p_first: f64, p_last: f64, periodic: bool) -> Shape {
    let nb = tk.len() as i32;
    let k = |i: i32| tk[(i - 1) as usize];
    let m = |i: i32| tm[(i - 1) as usize];
    let (mut index1, new_first) = occt_bspl::bsplclib::locate_parameter_knots(tk, p_first, periodic, 1, nb);
    let (mut index2, new_last) = occt_bspl::bsplclib::locate_parameter_knots(tk, p_last, periodic, 1, nb);
    const EPS_KNOT: f64 = precision::p_confusion();
    // OCCT reads TK(Index1 + 1) unguarded; LocateParameter keeps Index1 below Nb, the guard only keeps Rust safe.
    if index1 < nb && (new_first - k(index1 + 1)).abs() < EPS_KNOT {
        index1 += 1;
    }
    if (new_last - k(index2)).abs() < EPS_KNOT {
        index2 -= 1;
    }
    if periodic && index1 == nb {
        index1 = 1;
    }
    // A first bound at the last knot of a non-periodic direction leaves Index1 = Nb: OCCT then reads TM(Nb + 1)
    // past the array (undefined behaviour, kept out of the goldens); here the interval holds no knot: CN.
    if index2 != index1 && index1 < nb {
        let mut mult_max = m(index1 + 1);
        for i in index1 + 1..=index2 {
            if m(i) > mult_max {
                mult_max = m(i);
            }
        }
        mult_max = degree - mult_max;
        if mult_max <= 0 {
            return Shape::C0;
        }
        match mult_max {
            1 => return Shape::C1,
            2 => return Shape::C2,
            3 => return Shape::C3,
            _ => {}
        }
    }
    Shape::CN
}

/// The continuity an offset surface asks of its basis for intervals of continuity `s`.
fn offset_base_shape(s: Shape, who: &'static str) -> Result<Shape> {
    match s {
        Shape::G1 | Shape::G2 => Err(Error::Domain(who)),
        Shape::C0 => Ok(Shape::C1),
        Shape::C1 => Ok(Shape::C2),
        Shape::C2 => Ok(Shape::C3),
        Shape::C3 | Shape::CN => Ok(Shape::CN),
    }
}

/// The continuity of an offset surface from its basis's.
fn offset_continuity(s: Shape) -> Shape {
    match s {
        Shape::CN | Shape::C3 => Shape::CN,
        Shape::G2 | Shape::C2 => Shape::C1,
        Shape::G1 | Shape::C1 | Shape::C0 => Shape::C0,
    }
}

#[inline(always)]
fn zero() -> Vec3 {
    Vec3::new(0.0, 0.0, 0.0)
}

#[inline(always)]
fn rotation(axis: &Ax1, u: f64) -> Trsf {
    let mut t = Trsf::default();
    t.set_rotation(axis, u);
    t
}

#[inline(always)]
fn rotated(v: XYZ, t: &Trsf) -> Vec3 {
    let mut v = Vec3(v);
    v.transform(t);
    v
}

/// Geom_RevolutionUtils's D1U before rotation: Dir ^ CQ, zeroed below Precision::SquareConfusion.
#[inline(always)]
fn rev_d1u(dir: XYZ, cq: XYZ) -> XYZ {
    let d = dir.crossed(cq);
    if d.square_modulus() < precision::square_confusion() {
        XYZ::new(0.0, 0.0, 0.0)
    } else {
        d
    }
}

/// BSplSLib_Cache::D2's [P, D1U, D1V, D2U, D2V, D2UV].
#[inline]
fn d2_of(r: [[f64; 3]; 6]) -> SurfD2 {
    SurfD2 { p: pnt(r[0]), d1u: vec3(r[1]), d1v: vec3(r[2]), d2u: vec3(r[3]), d2v: vec3(r[4]), d2uv: vec3(r[5]) }
}

impl GeomAdaptorSurface {
    /// GeomAdaptor_Surface(S): Load(S).
    pub fn new(s: &HSurface) -> Result<GeomAdaptorSurface> {
        let mut a = GeomAdaptorSurface::default();
        a.load(s)?;
        Ok(a)
    }

    /// GeomAdaptor_Surface(S, UFirst, ULast, VFirst, VLast, TolU, TolV).
    pub fn with_bounds(
        s: &HSurface,
        u_first: f64,
        u_last: f64,
        v_first: f64,
        v_last: f64,
        tol_u: f64,
        tol_v: f64,
    ) -> Result<GeomAdaptorSurface> {
        let mut a = GeomAdaptorSurface::default();
        a.load_with_bounds(s, u_first, u_last, v_first, v_last, tol_u, tol_v)?;
        Ok(a)
    }

    /// GeomAdaptor_Surface::Load(S): the surface's own bounds, tolerances 0.
    pub fn load(&mut self, s: &HSurface) -> Result<()> {
        let (u1, u2, v1, v2) = s.bounds();
        self.load_impl(s, u1, u2, v1, v2, 0.0, 0.0)
    }

    /// GeomAdaptor_Surface::Load(S, UFirst, ULast, VFirst, VLast, TolU, TolV): Standard_ConstructionError when
    /// UFirst > ULast or VFirst > VLast.
    #[allow(clippy::too_many_arguments)]
    pub fn load_with_bounds(
        &mut self,
        s: &HSurface,
        u_first: f64,
        u_last: f64,
        v_first: f64,
        v_last: f64,
        tol_u: f64,
        tol_v: f64,
    ) -> Result<()> {
        if u_first > u_last || v_first > v_last {
            return Err(Error::Construction("GeomAdaptor_Surface::Load"));
        }
        self.load_impl(s, u_first, u_last, v_first, v_last, tol_u, tol_v)
    }

    /// GeomAdaptor_Surface::load. After an error the adaptor is in an unspecified state, as in OCCT.
    #[allow(clippy::too_many_arguments)]
    fn load_impl(
        &mut self,
        s: &HSurface,
        u_first: f64,
        u_last: f64,
        v_first: f64,
        v_last: f64,
        tol_u: f64,
        tol_v: f64,
    ) -> Result<()> {
        self.tol_u = tol_u;
        self.tol_v = tol_v;
        self.u_first = u_first;
        self.u_last = u_last;
        self.v_first = v_first;
        self.v_last = v_last;
        if matches!(&self.surface, Some(cur) if Arc::ptr_eq(cur, s)) {
            return Ok(());
        }
        self.surface = Some(s.clone());
        self.data = SurfaceData::None;
        match &**s {
            Surface::RectangularTrimmed(t) => {
                let b = t.basis_surface().clone();
                self.load_with_bounds(&b, u_first, u_last, v_first, v_last, 0.0, 0.0)?;
            }
            Surface::Plane(p) => {
                self.surface_type = SurfaceType::Plane;
                self.data = SurfaceData::Plane(p.pln());
            }
            Surface::Cylinder(c) => {
                self.surface_type = SurfaceType::Cylinder;
                self.data = SurfaceData::Cylinder(c.cylinder());
            }
            Surface::Cone(c) => {
                self.surface_type = SurfaceType::Cone;
                self.data = SurfaceData::Cone(c.cone()?);
            }
            Surface::Sphere(sp) => {
                self.surface_type = SurfaceType::Sphere;
                self.data = SurfaceData::Sphere(sp.sphere());
            }
            Surface::Torus(t) => {
                self.surface_type = SurfaceType::Torus;
                self.data = SurfaceData::Torus(t.torus()?);
            }
            Surface::Revolution(r) => {
                self.surface_type = SurfaceType::SurfaceOfRevolution;
                let basis = GeomAdaptorCurve::with_bounds(r.basis_curve(), self.v_first, self.v_last)?;
                self.data = SurfaceData::Revolution { basis: Box::new(basis), axis: r.axis() };
            }
            Surface::LinearExtrusion(e) => {
                self.surface_type = SurfaceType::SurfaceOfExtrusion;
                let basis = GeomAdaptorCurve::with_bounds(e.basis_curve(), self.u_first, self.u_last)?;
                self.data = SurfaceData::Extrusion { basis: Box::new(basis), direction: e.direction().xyz() };
            }
            Surface::Bezier(_) => {
                self.surface_type = SurfaceType::BezierSurface;
                self.data = SurfaceData::Bezier(RefCell::new(None));
            }
            Surface::BSpline(_) => {
                self.surface_type = SurfaceType::BSplineSurface;
                self.data = SurfaceData::BSpline(BSplineSlot::new());
            }
            Surface::Offset(o) => {
                self.surface_type = SurfaceType::OffsetSurface;
                let (uf, ul, vf, vl, tu, tv) =
                    (self.u_first, self.u_last, self.v_first, self.v_last, self.tol_u, self.tol_v);
                let basis = GeomAdaptorSurface::with_bounds(o.basis_surface(), uf, ul, vf, vl, tu, tv)?;
                // OCCT also builds an adaptor of Surface() (the equivalent) here, but Geom_OffsetSurface always
                // holds that surface as its EvalRepresentation, so the hasEvalRep branch runs first and the
                // equivalent adaptor is never evaluated: it is not built.
                self.data = SurfaceData::Offset(Box::new(OffsetData {
                    basis,
                    eval_rep: o.eval_representation().is_some(),
                    offset: o.offset(),
                    osculating: o.has_osculating_surface(),
                }));
            }
        }
        Ok(())
    }

    // ------------------------------------------------------------------------------------------- accessors

    /// GeomAdaptor_Surface::Surface: the loaded surface (the basis of a rectangular trimmed surface).
    pub fn surface(&self) -> Option<&HSurface> {
        self.surface.as_ref()
    }
    pub fn first_u_parameter(&self) -> f64 {
        self.u_first
    }
    pub fn last_u_parameter(&self) -> f64 {
        self.u_last
    }
    pub fn first_v_parameter(&self) -> f64 {
        self.v_first
    }
    pub fn last_v_parameter(&self) -> f64 {
        self.v_last
    }
    /// (UFirst, ULast, VFirst, VLast).
    pub fn bounds(&self) -> (f64, f64, f64, f64) {
        (self.u_first, self.u_last, self.v_first, self.v_last)
    }
    pub fn tolerance_u(&self) -> f64 {
        self.tol_u
    }
    pub fn tolerance_v(&self) -> f64 {
        self.tol_v
    }
    pub fn get_type(&self) -> SurfaceType {
        self.surface_type
    }

    fn geom(&self) -> Result<&Surface> {
        self.surface.as_deref().ok_or(Error::NoSuchObject("GeomAdaptor_Surface: no surface"))
    }
    fn geom_arc(&self) -> Result<&HSurface> {
        self.surface.as_ref().ok_or(Error::NoSuchObject("GeomAdaptor_Surface: no surface"))
    }
    fn bspline_ref(&self) -> Option<&BSplineSurface> {
        match self.surface.as_deref() {
            Some(Surface::BSpline(b)) if self.surface_type == SurfaceType::BSplineSurface => Some(b),
            _ => None,
        }
    }
    fn bezier_ref(&self) -> Option<&BezierSurface> {
        match self.surface.as_deref() {
            Some(Surface::Bezier(b)) if self.surface_type == SurfaceType::BezierSurface => Some(b),
            _ => None,
        }
    }
    fn offset_ref(&self) -> Option<&OffsetSurface> {
        match self.surface.as_deref() {
            Some(Surface::Offset(o)) if self.surface_type == SurfaceType::OffsetSurface => Some(o),
            _ => None,
        }
    }

    /// GeomAdaptor_Surface::UContinuity.
    pub fn u_continuity(&self) -> Result<Shape> {
        match (&self.data, self.surface_type) {
            (SurfaceData::BSpline(_), _) => {
                let b = self.bspline_ref().expect("B-spline type");
                let periodic = self.is_u_periodic();
                Ok(local_continuity(b.u_degree(), b.u_knots(), b.u_multiplicities(), self.u_first, self.u_last, periodic))
            }
            (SurfaceData::Offset(_), _) => Ok(offset_continuity(self.basis_surface()?.u_continuity()?)),
            (SurfaceData::Extrusion { basis, .. }, _) => basis.continuity(),
            (_, SurfaceType::OtherSurface) => Err(Error::NoSuchObject("GeomAdaptor_Surface::UContinuity")),
            _ => Ok(Shape::CN),
        }
    }

    /// GeomAdaptor_Surface::VContinuity.
    pub fn v_continuity(&self) -> Result<Shape> {
        match (&self.data, self.surface_type) {
            (SurfaceData::BSpline(_), _) => {
                let b = self.bspline_ref().expect("B-spline type");
                let periodic = self.is_v_periodic();
                Ok(local_continuity(b.v_degree(), b.v_knots(), b.v_multiplicities(), self.v_first, self.v_last, periodic))
            }
            (SurfaceData::Offset(_), _) => Ok(offset_continuity(self.basis_surface()?.v_continuity()?)),
            (SurfaceData::Revolution { basis, .. }, _) => basis.continuity(),
            (_, SurfaceType::OtherSurface) => Err(Error::NoSuchObject("GeomAdaptor_Surface::VContinuity")),
            _ => Ok(Shape::CN),
        }
    }

    /// The adaptor of the B-spline's iso curve at its first V knot (U intervals) or first U knot (V intervals),
    /// restricted to this adaptor's bounds.
    fn bspline_iso_adaptor(&self, b: &BSplineSurface, along_u: bool) -> Result<GeomAdaptorCurve> {
        if along_u {
            let iso = b.v_iso_check(b.v_knot(b.first_v_knot_index())?, true)?;
            GeomAdaptorCurve::with_bounds(&Arc::new(iso), self.u_first, self.u_last)
        } else {
            let iso = b.u_iso_check(b.u_knot(b.first_u_knot_index())?, true)?;
            GeomAdaptorCurve::with_bounds(&Arc::new(iso), self.v_first, self.v_last)
        }
    }

    /// A fresh adaptor of a swept surface's basis curve on the U (extrusion) or V (revolution) bounds, when it is a
    /// B-spline.
    fn swept_bspline_adaptor(&self, along_u: bool) -> Result<Option<GeomAdaptorCurve>> {
        let (c, f, l) = match (self.geom()?, along_u) {
            (Surface::LinearExtrusion(e), true) => (e.basis_curve(), self.u_first, self.u_last),
            (Surface::Revolution(r), false) => (r.basis_curve(), self.v_first, self.v_last),
            _ => return Ok(None),
        };
        let a = GeomAdaptorCurve::with_bounds(c, f, l)?;
        Ok(if a.get_type() == CurveType::BSplineCurve { Some(a) } else { None })
    }

    fn offset_basis(&self) -> &GeomAdaptorSurface {
        match &self.data {
            SurfaceData::Offset(o) => &o.basis,
            _ => unreachable!("offset type without offset data"),
        }
    }

    /// GeomAdaptor_Surface::NbUIntervals.
    pub fn nb_u_intervals(&self, s: Shape) -> Result<i32> {
        match self.surface_type {
            SurfaceType::BSplineSurface => {
                let b = self.bspline_ref().expect("B-spline type");
                self.bspline_iso_adaptor(b, true)?.nb_intervals(s)
            }
            SurfaceType::SurfaceOfExtrusion => match self.swept_bspline_adaptor(true)? {
                Some(a) => a.nb_intervals(s),
                None => Ok(1),
            },
            SurfaceType::OffsetSurface => {
                let base = offset_base_shape(s, "GeomAdaptor_Curve::NbUIntervals")?;
                self.offset_basis().nb_u_intervals(base)
            }
            _ => Ok(1),
        }
    }

    /// GeomAdaptor_Surface::NbVIntervals.
    pub fn nb_v_intervals(&self, s: Shape) -> Result<i32> {
        match self.surface_type {
            SurfaceType::BSplineSurface => {
                let b = self.bspline_ref().expect("B-spline type");
                self.bspline_iso_adaptor(b, false)?.nb_intervals(s)
            }
            SurfaceType::SurfaceOfRevolution => match self.swept_bspline_adaptor(false)? {
                Some(a) => a.nb_intervals(s),
                None => Ok(1),
            },
            SurfaceType::OffsetSurface => {
                let base = offset_base_shape(s, "GeomAdaptor_Curve::NbVIntervals")?;
                self.offset_basis().nb_v_intervals(base)
            }
            _ => Ok(1),
        }
    }

    /// GeomAdaptor_Surface::UIntervals: the `NbUIntervals(S) + 1` bounds (OCCT fills the caller's array).
    pub fn u_intervals(&self, s: Shape) -> Result<Vec<f64>> {
        match self.surface_type {
            SurfaceType::BSplineSurface => {
                let b = self.bspline_ref().expect("B-spline type");
                return self.bspline_iso_adaptor(b, true)?.intervals(s);
            }
            SurfaceType::SurfaceOfExtrusion => {
                if let Some(a) = self.swept_bspline_adaptor(true)? {
                    return a.intervals(s);
                }
            }
            SurfaceType::OffsetSurface => {
                let base = offset_base_shape(s, "GeomAdaptor_Curve::UIntervals")?;
                return self.offset_basis().u_intervals(base);
            }
            _ => {}
        }
        Ok(vec![self.u_first, self.u_last])
    }

    /// GeomAdaptor_Surface::VIntervals.
    pub fn v_intervals(&self, s: Shape) -> Result<Vec<f64>> {
        match self.surface_type {
            SurfaceType::BSplineSurface => {
                let b = self.bspline_ref().expect("B-spline type");
                return self.bspline_iso_adaptor(b, false)?.intervals(s);
            }
            SurfaceType::SurfaceOfRevolution => {
                if let Some(a) = self.swept_bspline_adaptor(false)? {
                    return a.intervals(s);
                }
            }
            SurfaceType::OffsetSurface => {
                let base = offset_base_shape(s, "GeomAdaptor_Curve::VIntervals")?;
                return self.offset_basis().v_intervals(base);
            }
            _ => {}
        }
        Ok(vec![self.v_first, self.v_last])
    }

    /// GeomAdaptor_Surface::UTrim: an adaptor of the same surface on [First, Last] x [VFirst, VLast] with
    /// ToleranceU = Tol (Load's check applies).
    pub fn u_trim(&self, first: f64, last: f64, tol: f64) -> Result<GeomAdaptorSurface> {
        GeomAdaptorSurface::with_bounds(self.geom_arc()?, first, last, self.v_first, self.v_last, tol, self.tol_v)
    }

    /// GeomAdaptor_Surface::VTrim.
    pub fn v_trim(&self, first: f64, last: f64, tol: f64) -> Result<GeomAdaptorSurface> {
        GeomAdaptorSurface::with_bounds(self.geom_arc()?, self.u_first, self.u_last, first, last, self.tol_u, tol)
    }

    /// GeomAdaptor_Surface::IsUClosed: the surface is U-closed and the bounds cover its U range (its period).
    pub fn is_u_closed(&self) -> bool {
        let Some(s) = self.surface.as_deref() else { return false };
        if !s.is_u_closed() {
            return false;
        }
        let (u1, u2, _, _) = s.bounds();
        if s.is_u_periodic() {
            return ((u1 - u2).abs() - (self.u_first - self.u_last).abs()).abs() < precision::p_confusion();
        }
        (u1 - self.u_first).abs() < precision::p_confusion() && (u2 - self.u_last).abs() < precision::p_confusion()
    }

    /// GeomAdaptor_Surface::IsVClosed.
    pub fn is_v_closed(&self) -> bool {
        let Some(s) = self.surface.as_deref() else { return false };
        if !s.is_v_closed() {
            return false;
        }
        let (_, _, v1, v2) = s.bounds();
        if s.is_v_periodic() {
            return ((v1 - v2).abs() - (self.v_first - self.v_last).abs()).abs() < precision::p_confusion();
        }
        (v1 - self.v_first).abs() < precision::p_confusion() && (v2 - self.v_last).abs() < precision::p_confusion()
    }

    /// GeomAdaptor_Surface::IsUPeriodic: the loaded (basis) surface's.
    pub fn is_u_periodic(&self) -> bool {
        self.surface.as_deref().is_some_and(|s| s.is_u_periodic())
    }
    /// GeomAdaptor_Surface::IsVPeriodic.
    pub fn is_v_periodic(&self) -> bool {
        self.surface.as_deref().is_some_and(|s| s.is_v_periodic())
    }
    /// GeomAdaptor_Surface::UPeriod: the loaded surface's UPeriod.
    pub fn u_period(&self) -> Result<f64> {
        self.geom()?.u_period()
    }
    /// GeomAdaptor_Surface::VPeriod.
    pub fn v_period(&self) -> Result<f64> {
        self.geom()?.v_period()
    }

    /// 2 asin(Res), or 2 pi when Res > 1: the elementary resolutions of UResolution / VResolution.
    #[inline]
    fn angular_resolution(r3d: f64, r: f64) -> f64 {
        let res = if r > precision::confusion() { r3d / (2. * r) } else { 0. };
        if res <= 1. {
            2. * res.asin()
        } else {
            2. * std::f64::consts::PI
        }
    }

    /// GeomAdaptor_Surface::UResolution.
    pub fn u_resolution(&self, r3d: f64) -> f64 {
        match &self.data {
            SurfaceData::Extrusion { basis, .. } => basis.resolution(r3d),
            SurfaceData::Torus(t) => Self::angular_resolution(r3d, t.major_radius() + t.minor_radius()),
            SurfaceData::Sphere(s) => Self::angular_resolution(r3d, s.radius()),
            SurfaceData::Cylinder(c) => Self::angular_resolution(r3d, c.radius()),
            SurfaceData::Cone(c) => {
                if self.v_last - self.v_first > 1.0e10 {
                    // Not truly bounded => unknown resolution
                    return precision::parametric(r3d);
                }
                // The radii of the Geom_Circle iso curves VIso(VLast) and VIso(VFirst).
                let (pos, rr, ang) = (c.position(), c.ref_radius(), c.semi_angle());
                let rayon1 = elslib::cone_v_iso(pos, rr, ang, self.v_last).radius();
                let rayon2 = elslib::cone_v_iso(pos, rr, ang, self.v_first).radius();
                let r = if rayon1 > rayon2 { rayon1 } else { rayon2 };
                if r > precision::confusion() {
                    r3d / r
                } else {
                    0.
                }
            }
            SurfaceData::Plane(_) => r3d,
            SurfaceData::Bezier(_) => self.bezier_ref().expect("Bezier type").resolution(r3d).0,
            SurfaceData::BSpline(_) => self.bspline_ref().expect("B-spline type").resolution(r3d).0,
            SurfaceData::Offset(o) => o.basis.u_resolution(r3d),
            _ => precision::parametric(r3d),
        }
    }

    /// GeomAdaptor_Surface::VResolution.
    pub fn v_resolution(&self, r3d: f64) -> f64 {
        match &self.data {
            SurfaceData::Revolution { basis, .. } => basis.resolution(r3d),
            SurfaceData::Torus(t) => Self::angular_resolution(r3d, t.minor_radius()),
            SurfaceData::Sphere(s) => Self::angular_resolution(r3d, s.radius()),
            SurfaceData::Extrusion { .. } | SurfaceData::Cylinder(_) | SurfaceData::Cone(_) | SurfaceData::Plane(_) => {
                r3d
            }
            SurfaceData::Bezier(_) => self.bezier_ref().expect("Bezier type").resolution(r3d).1,
            SurfaceData::BSpline(_) => self.bspline_ref().expect("B-spline type").resolution(r3d).1,
            SurfaceData::Offset(o) => o.basis.v_resolution(r3d),
            _ => precision::parametric(r3d),
        }
    }

    /// GeomAdaptor_Surface::Plane.
    pub fn plane(&self) -> Result<Pln> {
        match &self.data {
            SurfaceData::Plane(p) => Ok(*p),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Surface::Plane")),
        }
    }
    /// GeomAdaptor_Surface::Cylinder.
    pub fn cylinder(&self) -> Result<Cylinder> {
        match &self.data {
            SurfaceData::Cylinder(c) => Ok(*c),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Surface::Cylinder")),
        }
    }
    /// GeomAdaptor_Surface::Cone.
    pub fn cone(&self) -> Result<Cone> {
        match &self.data {
            SurfaceData::Cone(c) => Ok(*c),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Surface::Cone")),
        }
    }
    /// GeomAdaptor_Surface::Sphere.
    pub fn sphere(&self) -> Result<Sphere> {
        match &self.data {
            SurfaceData::Sphere(s) => Ok(*s),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Surface::Sphere")),
        }
    }
    /// GeomAdaptor_Surface::Torus.
    pub fn torus(&self) -> Result<Torus> {
        match &self.data {
            SurfaceData::Torus(t) => Ok(*t),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Surface::Torus")),
        }
    }

    /// GeomAdaptor_Surface::UDegree (B-spline, Bezier, or the basis curve of an extrusion).
    pub fn u_degree(&self) -> Result<i32> {
        if let Some(b) = self.bspline_ref() {
            Ok(b.u_degree())
        } else if let Some(b) = self.bezier_ref() {
            Ok(b.u_degree())
        } else if let SurfaceData::Extrusion { basis, .. } = &self.data {
            basis.degree()
        } else {
            Err(Error::NoSuchObject("GeomAdaptor_Surface::UDegree"))
        }
    }
    /// GeomAdaptor_Surface::NbUPoles.
    pub fn nb_u_poles(&self) -> Result<i32> {
        if let Some(b) = self.bspline_ref() {
            Ok(b.nb_u_poles())
        } else if let Some(b) = self.bezier_ref() {
            Ok(b.nb_u_poles())
        } else if let SurfaceData::Extrusion { basis, .. } = &self.data {
            basis.nb_poles()
        } else {
            Err(Error::NoSuchObject("GeomAdaptor_Surface::NbUPoles"))
        }
    }
    /// GeomAdaptor_Surface::VDegree (B-spline, Bezier, or the basis curve of a revolution).
    pub fn v_degree(&self) -> Result<i32> {
        if let Some(b) = self.bspline_ref() {
            Ok(b.v_degree())
        } else if let Some(b) = self.bezier_ref() {
            Ok(b.v_degree())
        } else if let SurfaceData::Revolution { basis, .. } = &self.data {
            basis.degree()
        } else {
            Err(Error::NoSuchObject("GeomAdaptor_Surface::VDegree"))
        }
    }
    /// GeomAdaptor_Surface::NbVPoles.
    pub fn nb_v_poles(&self) -> Result<i32> {
        if let Some(b) = self.bspline_ref() {
            Ok(b.nb_v_poles())
        } else if let Some(b) = self.bezier_ref() {
            Ok(b.nb_v_poles())
        } else if let SurfaceData::Revolution { basis, .. } = &self.data {
            basis.nb_poles()
        } else {
            Err(Error::NoSuchObject("GeomAdaptor_Surface::NbVPoles"))
        }
    }
    /// GeomAdaptor_Surface::NbUKnots (B-spline, or the basis curve of an extrusion).
    pub fn nb_u_knots(&self) -> Result<i32> {
        if let Some(b) = self.bspline_ref() {
            Ok(b.nb_u_knots())
        } else if let SurfaceData::Extrusion { basis, .. } = &self.data {
            basis.nb_knots()
        } else {
            Err(Error::NoSuchObject("GeomAdaptor_Surface::NbUKnots"))
        }
    }
    /// GeomAdaptor_Surface::NbVKnots (B-spline only).
    pub fn nb_v_knots(&self) -> Result<i32> {
        self.bspline_ref().map(|b| b.nb_v_knots()).ok_or(Error::NoSuchObject("GeomAdaptor_Surface::NbVKnots"))
    }
    /// GeomAdaptor_Surface::IsURational.
    pub fn is_u_rational(&self) -> bool {
        if let Some(b) = self.bspline_ref() {
            b.is_u_rational()
        } else if let Some(b) = self.bezier_ref() {
            b.is_u_rational()
        } else {
            false
        }
    }
    /// GeomAdaptor_Surface::IsVRational.
    pub fn is_v_rational(&self) -> bool {
        if let Some(b) = self.bspline_ref() {
            b.is_v_rational()
        } else if let Some(b) = self.bezier_ref() {
            b.is_v_rational()
        } else {
            false
        }
    }
    /// GeomAdaptor_Surface::Bezier.
    pub fn bezier(&self) -> Result<&BezierSurface> {
        self.bezier_ref().ok_or(Error::NoSuchObject("GeomAdaptor_Surface::Bezier"))
    }
    /// GeomAdaptor_Surface::BSpline.
    pub fn bspline(&self) -> Result<&BSplineSurface> {
        self.bspline_ref().ok_or(Error::NoSuchObject("GeomAdaptor_Surface::BSpline"))
    }
    /// GeomAdaptor_Surface::AxeOfRevolution.
    pub fn axe_of_revolution(&self) -> Result<Ax1> {
        match self.surface.as_deref() {
            Some(Surface::Revolution(r)) if self.surface_type == SurfaceType::SurfaceOfRevolution => Ok(r.axis()),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Surface::AxeOfRevolution")),
        }
    }
    /// GeomAdaptor_Surface::Direction.
    pub fn direction(&self) -> Result<Dir> {
        match self.surface.as_deref() {
            Some(Surface::LinearExtrusion(e)) if self.surface_type == SurfaceType::SurfaceOfExtrusion => {
                Ok(*e.direction())
            }
            _ => Err(Error::NoSuchObject("GeomAdaptor_Surface::Direction")),
        }
    }
    /// GeomAdaptor_Surface::BasisCurve: a new adaptor of the swept surface's basis curve on its own range.
    pub fn basis_curve(&self) -> Result<GeomAdaptorCurve> {
        match (self.surface.as_deref(), self.surface_type) {
            (Some(Surface::LinearExtrusion(e)), SurfaceType::SurfaceOfExtrusion) => {
                GeomAdaptorCurve::new(e.basis_curve())
            }
            (Some(Surface::Revolution(r)), SurfaceType::SurfaceOfRevolution) => GeomAdaptorCurve::new(r.basis_curve()),
            _ => Err(Error::NoSuchObject("GeomAdaptor_Surface::BasisCurve")),
        }
    }
    /// GeomAdaptor_Surface::BasisSurface: a new adaptor of the offset surface's basis on this adaptor's bounds
    /// (tolerances 0).
    pub fn basis_surface(&self) -> Result<GeomAdaptorSurface> {
        let o = self.offset_ref().ok_or(Error::NoSuchObject("GeomAdaptor_Surface::BasisSurface"))?;
        GeomAdaptorSurface::with_bounds(o.basis_surface(), self.u_first, self.u_last, self.v_first, self.v_last, 0., 0.)
    }
    /// GeomAdaptor_Surface::OffsetValue.
    pub fn offset_value(&self) -> Result<f64> {
        self.offset_ref().map(|o| o.offset()).ok_or(Error::NoSuchObject("GeomAdaptor_Surface::BasisSurface"))
    }

    // ------------------------------------------------------------------------------------------- evaluation

    /// GeomAdaptor_Surface::RebuildCache (Bezier / B-spline).
    fn rebuild_cache(&self, cache: &Cache, u: f64, v: f64) -> Result<()> {
        let mut slot = cache.borrow_mut();
        if let Some(bz) = self.bezier_ref() {
            let (du, dv) = (bz.u_degree(), bz.v_degree());
            let (fu, fv) = (bz.u_knot_sequence(), bz.v_knot_sequence());
            // Geom_BezierSurface::Weights(): null unless rational.
            let rational = bz.is_u_rational() || bz.is_v_rational();
            let w = if rational { Some(bz.weights()) } else { None };
            let c = slot.get_or_insert_with(|| Box::new(SurfaceCache::new(du, false, fu, dv, false, fv, rational)));
            c.build_cache(u, v, fu, fv, bz.poles(), bz.nb_v_poles() as usize, w)?;
        } else if let Some(bs) = self.bspline_ref() {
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
            c.build_cache(u, v, fu, fv, bs.poles(), bs.nb_v_poles() as usize, w)?;
        }
        Ok(())
    }

    /// The Bezier cache, built on first use (never checked for validity: one patch).
    fn bezier_cache<'a>(&self, cache: &'a Cache, u: f64, v: f64) -> Result<Ref<'a, SurfaceCache>> {
        if cache.borrow().is_none() {
            self.rebuild_cache(cache, u, v)?;
        }
        Ok(Ref::map(cache.borrow(), |c| &**c.as_ref().expect("cache built")))
    }

    /// The B-spline patch cache valid at (u, v), rebuilt when (u, v) leaves the cached patch.
    fn bspline_cache<'a>(&self, cache: &'a Cache, u: f64, v: f64) -> Result<Ref<'a, SurfaceCache>> {
        let valid = matches!(cache.borrow().as_ref(), Some(c) if c.is_cache_valid(u, v));
        if !valid {
            self.rebuild_cache(cache, u, v)?;
        }
        Ok(Ref::map(cache.borrow(), |c| &**c.as_ref().expect("cache built")))
    }

    #[inline]
    fn with_bspline_cache<R>(
        &self,
        slot: &BSplineSlot,
        u: f64,
        v: f64,
        f: impl FnOnce(&SurfaceCache) -> R,
    ) -> Result<R> {
        let bs = self.bspline_ref().expect("B-spline type");
        if let Some(c) = bs.patch_cache(u, v, &slot.last_slot)? {
            return Ok(f(c));
        }
        Ok(f(&*self.bspline_cache(&slot.fallback, u, v)?))
    }

    /// The parameters snapped onto a bound within ToleranceU/V, with the sides (1 = first, -1 = last, 0 = none).
    #[inline]
    fn sides(&self, uu: f64, vv: f64) -> (f64, f64, i32, i32) {
        let (mut u, mut v, mut us, mut vs) = (uu, vv, 0, 0);
        if (uu - self.u_first).abs() <= self.tol_u {
            us = 1;
            u = self.u_first;
        } else if (uu - self.u_last).abs() <= self.tol_u {
            us = -1;
            u = self.u_last;
        }
        if (vv - self.v_first).abs() <= self.tol_v {
            vs = 1;
            v = self.v_first;
        } else if (vv - self.v_last).abs() <= self.tol_v {
            vs = -1;
            v = self.v_last;
        }
        (u, v, us, vs)
    }

    /// GeomAdaptor_Surface::EvalD0 (Value / D0): no snapping onto the bounds.
    #[inline]
    pub fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        match &self.data {
            SurfaceData::Plane(p) => Ok(elslib::d0_pln(u, v, p)),
            SurfaceData::Cylinder(c) => Ok(elslib::d0_cylinder(u, v, c)),
            SurfaceData::Cone(c) => Ok(elslib::d0_cone(u, v, c)),
            SurfaceData::Sphere(s) => Ok(elslib::d0_sphere(u, v, s)),
            SurfaceData::Torus(t) => Ok(elslib::d0_torus(u, v, t)),
            SurfaceData::Bezier(cache) => Ok(pnt(self.bezier_cache(cache, u, v)?.d0(u, v))),
            SurfaceData::BSpline(cache) => Ok(pnt(self.with_bspline_cache(cache, u, v, |c| c.d0(u, v))?)),
            SurfaceData::Extrusion { basis, direction } => {
                let c = basis.d0(u)?;
                Ok(Pnt(c.xyz() + v * *direction))
            }
            SurfaceData::Revolution { basis, axis } => {
                let mut p = basis.d0(v)?;
                p.transform(&rotation(axis, u));
                Ok(p)
            }
            SurfaceData::Offset(o) => {
                if o.eval_rep {
                    self.geom()?.d0(u, v)
                } else {
                    eval::evaluate_d0(u, v, &o.basis, o.offset, o.osculating)?.ok_or(Error::UndefinedValue)
                }
            }
            SurfaceData::None => self.geom()?.d0(u, v),
        }
    }

    /// Adaptor3d_Surface::Value.
    #[inline]
    pub fn value(&self, u: f64, v: f64) -> Result<Pnt> {
        self.d0(u, v)
    }

    /// GeomAdaptor_Surface::EvalD1.
    #[inline]
    pub fn d1(&self, uu: f64, vv: f64) -> Result<SurfD1> {
        let (mut u, mut v, us, vs) = self.sides(uu, vv);
        let (p, d1u, d1v) = match &self.data {
            SurfaceData::Plane(pl) => elslib::d1_pln(u, v, pl),
            SurfaceData::Cylinder(c) => elslib::d1_cylinder(u, v, c),
            SurfaceData::Cone(c) => elslib::d1_cone(u, v, c),
            SurfaceData::Sphere(s) => elslib::d1_sphere(u, v, s),
            SurfaceData::Torus(t) => elslib::d1_torus(u, v, t),
            SurfaceData::Bezier(cache) => {
                let [p, a, b] = self.bezier_cache(cache, uu, vv)?.d1(uu, vv);
                (pnt(p), vec3(a), vec3(b))
            }
            SurfaceData::BSpline(cache) => {
                let bs = self.bspline_ref().expect("B-spline type");
                if us != 0 || vs != 0 {
                    if let Some((u1, u2, v1, v2)) = select_trim_spans(bs, &mut u, &mut v, us, vs)? {
                        return bs.local_d1(u, v, u1, u2, v1, v2);
                    }
                }
                let [p, a, b] = self.with_bspline_cache(cache, uu, vv, |c| c.d1(uu, vv))?;
                (pnt(p), vec3(a), vec3(b))
            }
            SurfaceData::Extrusion { basis, direction } => {
                let c = basis.d1(u)?;
                (Pnt(c.p.xyz() + v * *direction), c.d1, Vec3(*direction))
            }
            SurfaceData::Revolution { basis, axis } => {
                let c = basis.d1(v)?;
                let cq = c.p.xyz() - axis.location().xyz();
                let d1u = rev_d1u(axis.direction().xyz(), cq);
                let r = rotation(axis, u);
                let mut p = c.p;
                p.transform(&r);
                (p, rotated(d1u, &r), rotated(c.d1.xyz(), &r))
            }
            SurfaceData::Offset(o) => {
                return if o.eval_rep {
                    self.geom()?.d1(uu, vv)
                } else {
                    eval::evaluate_d1(u, v, &o.basis, o.offset, o.osculating)?.ok_or(Error::UndefinedDerivative)
                }
            }
            SurfaceData::None => return self.geom()?.d1(u, v),
        };
        Ok(SurfD1 { p, d1u, d1v })
    }

    /// The point of [`d1`](Self::d1), to the last bit, without its tangents where they are not needed for it.
    #[inline]
    pub fn d1_point(&self, u: f64, v: f64) -> Result<Pnt> {
        if let SurfaceData::BSpline(cache) = &self.data {
            let (_, _, us, vs) = self.sides(u, v);
            if us == 0 && vs == 0 {
                return Ok(pnt(self.with_bspline_cache(cache, u, v, |c| c.d1_point(u, v))?));
            }
        }
        Ok(self.d1(u, v)?.p)
    }

    /// GeomAdaptor_Surface::EvalD2.
    pub fn d2(&self, uu: f64, vv: f64) -> Result<SurfD2> {
        let (mut u, mut v, us, vs) = self.sides(uu, vv);
        match &self.data {
            SurfaceData::Plane(pl) => {
                let (p, d1u, d1v) = elslib::d1_pln(u, v, pl);
                Ok(SurfD2 { p, d1u, d1v, d2u: zero(), d2v: zero(), d2uv: zero() })
            }
            SurfaceData::Cylinder(c) => Ok(elslib::d2_cylinder(u, v, c).into()),
            SurfaceData::Cone(c) => Ok(elslib::d2_cone(u, v, c).into()),
            SurfaceData::Sphere(s) => Ok(elslib::d2_sphere(u, v, s).into()),
            SurfaceData::Torus(t) => Ok(elslib::d2_torus(u, v, t).into()),
            SurfaceData::Bezier(cache) => Ok(d2_of(self.bezier_cache(cache, uu, vv)?.d2(uu, vv))),
            SurfaceData::BSpline(cache) => {
                let bs = self.bspline_ref().expect("B-spline type");
                if us != 0 || vs != 0 {
                    if let Some((u1, u2, v1, v2)) = select_trim_spans(bs, &mut u, &mut v, us, vs)? {
                        return bs.local_d2(u, v, u1, u2, v1, v2);
                    }
                }
                Ok(d2_of(self.with_bspline_cache(cache, uu, vv, |c| c.d2(uu, vv))?))
            }
            SurfaceData::Extrusion { basis, direction } => {
                let c = basis.d2(u)?;
                Ok(SurfD2 {
                    p: Pnt(c.p.xyz() + v * *direction),
                    d1u: c.d1,
                    d1v: Vec3(*direction),
                    d2u: c.d2,
                    d2v: zero(),
                    d2uv: zero(),
                })
            }
            SurfaceData::Revolution { basis, axis } => {
                let c = basis.d2(v)?;
                let cq = c.p.xyz() - axis.location().xyz();
                let dir = axis.direction().xyz();
                let d1u = rev_d1u(dir, cq);
                let d2u = dir.dot(cq) * dir - cq;
                let d2uv = dir.crossed(c.d1.xyz());
                let r = rotation(axis, u);
                let mut p = c.p;
                p.transform(&r);
                Ok(SurfD2 {
                    p,
                    d1u: rotated(d1u, &r),
                    d1v: rotated(c.d1.xyz(), &r),
                    d2u: rotated(d2u, &r),
                    d2v: rotated(c.d2.xyz(), &r),
                    d2uv: rotated(d2uv, &r),
                })
            }
            SurfaceData::Offset(o) => {
                if o.eval_rep {
                    self.geom()?.d2(uu, vv)
                } else {
                    eval::evaluate_d2(u, v, &o.basis, o.offset, o.osculating)?.ok_or(Error::UndefinedDerivative)
                }
            }
            SurfaceData::None => self.geom()?.d2(u, v),
        }
    }

    /// GeomAdaptor_Surface::EvalD3 (Bezier surfaces go to Geom, B-splines to Geom or the local evaluation).
    pub fn d3(&self, uu: f64, vv: f64) -> Result<SurfD3> {
        let (mut u, mut v, us, vs) = self.sides(uu, vv);
        match &self.data {
            SurfaceData::Plane(pl) => {
                let (p, d1u, d1v) = elslib::d1_pln(u, v, pl);
                Ok(SurfD3 {
                    p,
                    d1u,
                    d1v,
                    d2u: zero(),
                    d2v: zero(),
                    d2uv: zero(),
                    d3u: zero(),
                    d3v: zero(),
                    d3uuv: zero(),
                    d3uvv: zero(),
                })
            }
            SurfaceData::Cylinder(c) => Ok(elslib::d3_cylinder(u, v, c).into()),
            SurfaceData::Cone(c) => Ok(elslib::d3_cone(u, v, c).into()),
            SurfaceData::Sphere(s) => Ok(elslib::d3_sphere(u, v, s).into()),
            SurfaceData::Torus(t) => Ok(elslib::d3_torus(u, v, t).into()),
            SurfaceData::BSpline(_) => {
                let bs = self.bspline_ref().expect("B-spline type");
                if us != 0 || vs != 0 {
                    if let Some((u1, u2, v1, v2)) = select_trim_spans(bs, &mut u, &mut v, us, vs)? {
                        return bs.local_d3(u, v, u1, u2, v1, v2);
                    }
                }
                bs.d3(u, v)
            }
            SurfaceData::Extrusion { basis, direction } => {
                let c = basis.d3(u)?;
                Ok(SurfD3 {
                    p: Pnt(c.p.xyz() + v * *direction),
                    d1u: c.d1,
                    d1v: Vec3(*direction),
                    d2u: c.d2,
                    d2v: zero(),
                    d2uv: zero(),
                    d3u: c.d3,
                    d3v: zero(),
                    d3uuv: zero(),
                    d3uvv: zero(),
                })
            }
            SurfaceData::Revolution { basis, axis } => {
                let c = basis.d3(v)?;
                let cq = c.p.xyz() - axis.location().xyz();
                let dir = axis.direction().xyz();
                let d1u = rev_d1u(dir, cq);
                let d2u = dir.dot(cq) * dir - cq;
                let d2uv = dir.crossed(c.d1.xyz());
                let d3u = -d1u;
                let d3uuv = dir.dot(c.d1.xyz()) * dir - c.d1.xyz();
                let d3uvv = dir.crossed(c.d2.xyz());
                let r = rotation(axis, u);
                let mut p = c.p;
                p.transform(&r);
                Ok(SurfD3 {
                    p,
                    d1u: rotated(d1u, &r),
                    d1v: rotated(c.d1.xyz(), &r),
                    d2u: rotated(d2u, &r),
                    d2v: rotated(c.d2.xyz(), &r),
                    d2uv: rotated(d2uv, &r),
                    d3u: rotated(d3u, &r),
                    d3v: rotated(c.d3.xyz(), &r),
                    d3uuv: rotated(d3uuv, &r),
                    d3uvv: rotated(d3uvv, &r),
                })
            }
            SurfaceData::Offset(o) => {
                if o.eval_rep {
                    self.geom()?.d3(uu, vv)
                } else {
                    eval::evaluate_d3(u, v, &o.basis, o.offset, o.osculating)?.ok_or(Error::UndefinedDerivative)
                }
            }
            SurfaceData::Bezier(_) | SurfaceData::None => self.geom()?.d3(u, v),
        }
    }

    /// GeomAdaptor_Surface::EvalDN. The elementary kinds follow ElSLib::DN and the swept and offset kinds their
    /// utilities, with no check of the orders (as in OCCT); Bezier and B-spline surfaces check them like Geom.
    pub fn dn(&self, uu: f64, vv: f64, nu: i32, nv: i32) -> Result<Vec3> {
        let (mut u, mut v, us, vs) = self.sides(uu, vv);
        match &self.data {
            SurfaceData::BSpline(_) => {
                let bs = self.bspline_ref().expect("B-spline type");
                if us != 0 || vs != 0 {
                    if let Some((u1, u2, v1, v2)) = select_trim_spans(bs, &mut u, &mut v, us, vs)? {
                        return bs.local_dn(u, v, u1, u2, v1, v2, nu, nv);
                    }
                }
                bs.dn(u, v, nu, nv)
            }
            SurfaceData::Extrusion { basis, direction } => {
                // Geom_ExtrusionUtils::DN / CalculateDN.
                Ok(if nv == 0 {
                    basis.dn(u, nu)?
                } else if nu == 0 && nv == 1 {
                    Vec3(*direction)
                } else {
                    zero()
                })
            }
            SurfaceData::Revolution { basis, axis } => {
                let c = if nu == 0 {
                    basis.dn(v, nv)?.xyz()
                } else if nv == 0 {
                    basis.d0(v)?.xyz() - axis.location().xyz()
                } else {
                    basis.dn(v, nv)?.xyz()
                };
                // Geom_RevolutionUtils::CalculateDN
                let r = rotation(axis, u);
                let res = if nu == 0 {
                    c
                } else {
                    let dir = axis.direction().xyz();
                    match nu % 4 {
                        1 => dir.crossed(c),
                        2 => dir.dot(c) * dir - c,
                        3 => dir.crossed(c) * (-1.0),
                        _ => c - dir.dot(c) * dir,
                    }
                };
                Ok(rotated(res, &r))
            }
            SurfaceData::Offset(o) => {
                if o.eval_rep {
                    self.geom()?.dn(uu, vv, nu, nv)
                } else {
                    eval::evaluate_dn(u, v, nu, nv, &o.basis, o.offset, o.osculating)?.ok_or(Error::UndefinedDerivative)
                }
            }
            SurfaceData::Plane(p) => Ok(elslib::dn_pln(u, v, p, nu, nv)),
            SurfaceData::Cylinder(c) => Ok(elslib::dn_cylinder(u, v, c, nu, nv)),
            SurfaceData::Cone(c) => Ok(elslib::dn_cone(u, v, c, nu, nv)),
            SurfaceData::Sphere(s) => Ok(elslib::dn_sphere(u, v, s, nu, nv)),
            SurfaceData::Torus(t) => Ok(elslib::dn_torus(u, v, t, nu, nv)),
            SurfaceData::Bezier(_) | SurfaceData::None => self.geom()?.dn(u, v, nu, nv),
        }
    }
}

/// Geom_OffsetSurfaceUtils instantiated with a GeomAdaptor_Surface basis: Bounds are the adaptor's bounds, and
/// evaluation goes through the adaptor (its caches, its local evaluation at the bounds).
impl OffsetBasis for GeomAdaptorSurface {
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        GeomAdaptorSurface::d1(self, u, v)
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        GeomAdaptorSurface::d2(self, u, v)
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        GeomAdaptorSurface::d3(self, u, v)
    }
    #[inline]
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        GeomAdaptorSurface::dn(self, u, v, nu, nv)
    }
    #[inline]
    fn bounds(&self) -> (f64, f64, f64, f64) {
        GeomAdaptorSurface::bounds(self)
    }
    #[inline]
    fn is_u_periodic(&self) -> bool {
        GeomAdaptorSurface::is_u_periodic(self)
    }
    #[inline]
    fn is_v_periodic(&self) -> bool {
        GeomAdaptorSurface::is_v_periodic(self)
    }
}
