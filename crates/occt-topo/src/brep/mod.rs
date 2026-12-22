//! BRep (ModelingData/TKBRep/BRep): the geometric data of vertices, edges and faces and its representations.
//!
//! | OCCT | Rust |
//! |---|---|
//! | BRep_TVertex | [`TVertex`] |
//! | BRep_TEdge | [`TEdge`] |
//! | BRep_TFace | [`TFace`] (triangulations not ported) |
//! | BRep_CurveRepresentation, BRep_GCurve, BRep_Curve3D, BRep_CurveOnSurface, BRep_CurveOnClosedSurface, BRep_CurveOn2Surfaces | [`CurveRepresentation`] |
//! | BRep_PointRepresentation, BRep_PointOnCurve, BRep_PointOnCurveOnSurface, BRep_PointOnSurface | [`PointRepresentation`] |
//! | BRep_Builder | `builder` (methods on [`crate::Builder`]) |
//! | BRep_Tool | [`tool`] |
//!
//! OCCT's class hierarchy of representations is a closed set, so it becomes an enum; the virtual predicates
//! (`IsCurve3D`, `IsCurveOnSurface(S, L)`, ...) are methods with OCCT's answers per kind. Geometry is shared by
//! `Arc` like OCCT's handles, and compared by pointer where OCCT compares handles (`S == mySurface`).
//! The polygon representations (BRep_Polygon3D, BRep_PolygonOnSurface, ..., meshing data) are not ported.

pub mod builder;
pub mod tool;

use crate::top_loc::Location;
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{HCurve, HSurface};
use occt_gp::precision;
use occt_gp::{Pnt, Pnt2d};
use std::sync::Arc;

pub use occt_geom::Shape as Continuity;

/// Handle equality: both null, or the same object.
#[inline]
pub(crate) fn same<T>(a: Option<&Arc<T>>, b: Option<&Arc<T>>) -> bool {
    match (a, b) {
        (None, None) => true,
        (Some(x), Some(y)) => Arc::ptr_eq(x, y),
        _ => false,
    }
}

/// The parameter range of a BRep_GCurve and its location.
#[derive(Clone, Debug)]
pub struct GCurve {
    pub location: Location,
    pub first: f64,
    pub last: f64,
}

/// BRep_CurveRepresentation and its concrete kinds.
#[derive(Clone, Debug)]
pub enum CurveRepresentation {
    /// BRep_Curve3D: the 3D curve (null for a degenerated edge).
    Curve3D { g: GCurve, curve: Option<HCurve> },
    /// BRep_CurveOnSurface: a pcurve on a surface, with the UV points of its ends.
    CurveOnSurface { g: GCurve, pcurve: HCurve2d, surface: Option<HSurface>, uv1: Pnt2d, uv2: Pnt2d },
    /// BRep_CurveOnClosedSurface: the two pcurves of a seam edge.
    CurveOnClosedSurface {
        g: GCurve,
        pcurve: HCurve2d,
        pcurve2: HCurve2d,
        surface: Option<HSurface>,
        continuity: Continuity,
        uv1: Pnt2d,
        uv2: Pnt2d,
        uv21: Pnt2d,
        uv22: Pnt2d,
    },
    /// BRep_CurveOn2Surfaces: the continuity of the edge between two surfaces (a "regularity").
    CurveOn2Surfaces {
        location: Location,
        surface: Option<HSurface>,
        surface2: Option<HSurface>,
        location2: Location,
        continuity: Continuity,
    },
}

const ORIGIN2D: Pnt2d = Pnt2d::new(0., 0.);

impl CurveRepresentation {
    /// `new BRep_Curve3D(C, L)`: the range is the curve's (RealFirst/RealLast for a null curve).
    pub fn new_curve3d(c: Option<HCurve>, l: Location) -> Self {
        use occt_geom::GeomCurve;
        let (first, last) = match &c {
            None => (precision::REAL_FIRST, precision::REAL_LAST),
            Some(c) => (c.first_parameter(), c.last_parameter()),
        };
        CurveRepresentation::Curve3D { g: GCurve { location: l, first, last }, curve: c }
    }
    /// `new BRep_CurveOnSurface(PC, S, L)`: the range is the pcurve's; the UV points are (0, 0) until SetRange.
    pub fn new_curve_on_surface(pc: HCurve2d, s: Option<HSurface>, l: Location) -> Self {
        let (first, last) = (pc.first_parameter(), pc.last_parameter());
        CurveRepresentation::CurveOnSurface {
            g: GCurve { location: l, first, last },
            pcurve: pc,
            surface: s,
            uv1: ORIGIN2D,
            uv2: ORIGIN2D,
        }
    }
    /// `new BRep_CurveOnClosedSurface(PC1, PC2, S, L, C)`.
    pub fn new_curve_on_closed_surface(
        pc1: HCurve2d,
        pc2: HCurve2d,
        s: Option<HSurface>,
        l: Location,
        c: Continuity,
    ) -> Self {
        let (first, last) = (pc1.first_parameter(), pc1.last_parameter());
        CurveRepresentation::CurveOnClosedSurface {
            g: GCurve { location: l, first, last },
            pcurve: pc1,
            pcurve2: pc2,
            surface: s,
            continuity: c,
            uv1: ORIGIN2D,
            uv2: ORIGIN2D,
            uv21: ORIGIN2D,
            uv22: ORIGIN2D,
        }
    }

    /// The BRep_GCurve part (None for CurveOn2Surfaces, which is not a GCurve).
    #[inline]
    pub fn gcurve(&self) -> Option<&GCurve> {
        match self {
            CurveRepresentation::Curve3D { g, .. }
            | CurveRepresentation::CurveOnSurface { g, .. }
            | CurveRepresentation::CurveOnClosedSurface { g, .. } => Some(g),
            CurveRepresentation::CurveOn2Surfaces { .. } => None,
        }
    }
    #[inline]
    fn gcurve_mut(&mut self) -> Option<&mut GCurve> {
        match self {
            CurveRepresentation::Curve3D { g, .. }
            | CurveRepresentation::CurveOnSurface { g, .. }
            | CurveRepresentation::CurveOnClosedSurface { g, .. } => Some(g),
            CurveRepresentation::CurveOn2Surfaces { .. } => None,
        }
    }
    #[inline]
    pub fn is_gcurve(&self) -> bool {
        self.gcurve().is_some()
    }
    /// BRep_CurveRepresentation::Location
    #[inline]
    pub fn location(&self) -> &Location {
        match self {
            CurveRepresentation::CurveOn2Surfaces { location, .. } => location,
            _ => &self.gcurve().unwrap().location,
        }
    }
    /// BRep_CurveRepresentation::Location(L)
    pub fn set_location(&mut self, l: Location) {
        match self {
            CurveRepresentation::CurveOn2Surfaces { location, .. } => *location = l,
            _ => self.gcurve_mut().unwrap().location = l,
        }
    }
    /// IsCurve3D
    #[inline]
    pub fn is_curve3d(&self) -> bool {
        matches!(self, CurveRepresentation::Curve3D { .. })
    }
    /// IsCurveOnSurface() (true for the closed kind too, a subclass in OCCT).
    #[inline]
    pub fn is_curve_on_surface(&self) -> bool {
        matches!(self, CurveRepresentation::CurveOnSurface { .. } | CurveRepresentation::CurveOnClosedSurface { .. })
    }
    /// IsCurveOnClosedSurface
    #[inline]
    pub fn is_curve_on_closed_surface(&self) -> bool {
        matches!(self, CurveRepresentation::CurveOnClosedSurface { .. })
    }
    /// IsRegularity() (BRep_CurveOnClosedSurface and BRep_CurveOn2Surfaces).
    #[inline]
    pub fn is_regularity(&self) -> bool {
        matches!(self, CurveRepresentation::CurveOnClosedSurface { .. } | CurveRepresentation::CurveOn2Surfaces { .. })
    }
    /// IsCurveOnSurface(S, L): same surface handle and same location.
    pub fn is_curve_on_surface_sl(&self, s: Option<&HSurface>, l: &Location) -> bool {
        match self {
            CurveRepresentation::CurveOnSurface { g, surface, .. }
            | CurveRepresentation::CurveOnClosedSurface { g, surface, .. } => {
                same(surface.as_ref(), s) && g.location == *l
            }
            _ => false,
        }
    }
    /// IsRegularity(S1, S2, L1, L2).
    pub fn is_regularity_ssll(&self, s1: Option<&HSurface>, s2: Option<&HSurface>, l1: &Location, l2: &Location) -> bool {
        match self {
            CurveRepresentation::CurveOnClosedSurface { g, surface, .. } => {
                same(surface.as_ref(), s1) && same(surface.as_ref(), s2) && g.location == *l1 && g.location == *l2
            }
            CurveRepresentation::CurveOn2Surfaces { location, surface, surface2, location2, .. } => {
                same(surface.as_ref(), s1) && same(surface2.as_ref(), s2) && location == l1 && location2 == l2
            }
            _ => false,
        }
    }
    /// Curve3D() (None for the other kinds, where OCCT raises).
    pub fn curve3d(&self) -> Option<&HCurve> {
        match self {
            CurveRepresentation::Curve3D { curve, .. } => curve.as_ref(),
            _ => None,
        }
    }
    /// PCurve()
    pub fn pcurve(&self) -> Option<&HCurve2d> {
        match self {
            CurveRepresentation::CurveOnSurface { pcurve, .. } | CurveRepresentation::CurveOnClosedSurface { pcurve, .. } => {
                Some(pcurve)
            }
            _ => None,
        }
    }
    /// PCurve2()
    pub fn pcurve2(&self) -> Option<&HCurve2d> {
        match self {
            CurveRepresentation::CurveOnClosedSurface { pcurve2, .. } => Some(pcurve2),
            _ => None,
        }
    }
    /// Surface()
    pub fn surface(&self) -> Option<&HSurface> {
        match self {
            CurveRepresentation::CurveOnSurface { surface, .. }
            | CurveRepresentation::CurveOnClosedSurface { surface, .. }
            | CurveRepresentation::CurveOn2Surfaces { surface, .. } => surface.as_ref(),
            _ => None,
        }
    }
    /// Surface2() (the surface itself for a closed-surface representation).
    pub fn surface2(&self) -> Option<&HSurface> {
        match self {
            CurveRepresentation::CurveOnClosedSurface { surface, .. } => surface.as_ref(),
            CurveRepresentation::CurveOn2Surfaces { surface2, .. } => surface2.as_ref(),
            _ => None,
        }
    }
    /// Location2() (the location itself for a closed-surface representation).
    pub fn location2(&self) -> &Location {
        match self {
            CurveRepresentation::CurveOn2Surfaces { location2, .. } => location2,
            _ => self.location(),
        }
    }
    /// Continuity() (C0 where OCCT raises).
    pub fn continuity(&self) -> Continuity {
        match self {
            CurveRepresentation::CurveOnClosedSurface { continuity, .. }
            | CurveRepresentation::CurveOn2Surfaces { continuity, .. } => *continuity,
            _ => Continuity::C0,
        }
    }
    /// Continuity(C)
    pub fn set_continuity(&mut self, c: Continuity) {
        if let CurveRepresentation::CurveOnClosedSurface { continuity, .. }
        | CurveRepresentation::CurveOn2Surfaces { continuity, .. } = self
        {
            *continuity = c;
        }
    }
    /// Curve3D(C) on a BRep_Curve3D.
    pub fn set_curve3d(&mut self, c: Option<HCurve>) {
        if let CurveRepresentation::Curve3D { curve, .. } = self {
            *curve = c;
        }
    }
    /// BRep_GCurve::Range
    #[inline]
    pub fn range(&self) -> (f64, f64) {
        let g = self.gcurve().expect("BRep_GCurve");
        (g.first, g.last)
    }
    /// BRep_GCurve::SetRange: sets both ends, then Update.
    pub fn set_range(&mut self, first: f64, last: f64) {
        if let Some(g) = self.gcurve_mut() {
            g.first = first;
            g.last = last;
            self.update();
        }
    }
    /// BRep_GCurve::First(F)
    pub fn set_first(&mut self, f: f64) {
        if let Some(g) = self.gcurve_mut() {
            g.first = f;
            self.update();
        }
    }
    /// BRep_GCurve::Last(L)
    pub fn set_last(&mut self, l: f64) {
        if let Some(g) = self.gcurve_mut() {
            g.last = l;
            self.update();
        }
    }
    /// BRep_GCurve::Update: the curve-on-surface kinds recompute the UV points of the finite ends (pcurve2 first
    /// for the closed kind, as OCCT). An evaluation error leaves the point as it was.
    fn update(&mut self) {
        match self {
            CurveRepresentation::CurveOnSurface { g, pcurve, uv1, uv2, .. } => {
                update_uv(pcurve, g.first, g.last, uv1, uv2);
            }
            CurveRepresentation::CurveOnClosedSurface { g, pcurve, pcurve2, uv1, uv2, uv21, uv22, .. } => {
                update_uv(pcurve2, g.first, g.last, uv21, uv22);
                update_uv(pcurve, g.first, g.last, uv1, uv2);
            }
            _ => {}
        }
    }
    /// SetUVPoints
    pub fn set_uv_points(&mut self, p1: Pnt2d, p2: Pnt2d) {
        if let CurveRepresentation::CurveOnSurface { uv1, uv2, .. } | CurveRepresentation::CurveOnClosedSurface { uv1, uv2, .. } =
            self
        {
            *uv1 = p1;
            *uv2 = p2;
        }
    }
    /// SetUVPoints2
    pub fn set_uv_points2(&mut self, p1: Pnt2d, p2: Pnt2d) {
        if let CurveRepresentation::CurveOnClosedSurface { uv21, uv22, .. } = self {
            *uv21 = p1;
            *uv22 = p2;
        }
    }
    /// UVPoints
    pub fn uv_points(&self) -> (Pnt2d, Pnt2d) {
        match self {
            CurveRepresentation::CurveOnSurface { uv1, uv2, .. } | CurveRepresentation::CurveOnClosedSurface { uv1, uv2, .. } => {
                (*uv1, *uv2)
            }
            _ => (ORIGIN2D, ORIGIN2D),
        }
    }
    /// UVPoints2
    pub fn uv_points2(&self) -> (Pnt2d, Pnt2d) {
        match self {
            CurveRepresentation::CurveOnClosedSurface { uv21, uv22, .. } => (*uv21, *uv22),
            _ => (ORIGIN2D, ORIGIN2D),
        }
    }
    /// BRep_GCurve::D0 / BRep_Curve3D::D0 / BRep_CurveOnSurface::D0: the 3D point at `u` (location applied for the
    /// curve-on-surface kinds only, as OCCT).
    pub fn d0(&self, u: f64) -> Option<Pnt> {
        use occt_geom::{GeomCurve, GeomSurface};
        match self {
            CurveRepresentation::Curve3D { curve, .. } => curve.as_ref()?.value(u).ok(),
            CurveRepresentation::CurveOnSurface { g, pcurve, surface, .. }
            | CurveRepresentation::CurveOnClosedSurface { g, pcurve, surface, .. } => {
                let p2 = pcurve.value(u).ok()?;
                let p = surface.as_ref()?.value(p2.x(), p2.y()).ok()?;
                Some(p.transformed(g.location.transformation()))
            }
            CurveRepresentation::CurveOn2Surfaces { .. } => None,
        }
    }
    /// Copy(): the representation with its own range and UV points (geometry shared).
    pub fn copy(&self) -> CurveRepresentation {
        self.clone()
    }
}

fn update_uv(pc: &HCurve2d, f: f64, l: f64, p1: &mut Pnt2d, p2: &mut Pnt2d) {
    if !precision::is_negative_infinite(f) {
        if let Ok(p) = pc.d0(f) {
            *p1 = p;
        }
    }
    if !precision::is_positive_infinite(l) {
        if let Ok(p) = pc.d0(l) {
            *p2 = p;
        }
    }
}

/// BRep_PointRepresentation and its kinds: the parameter of a vertex on a curve, a pcurve or a surface.
#[derive(Clone, Debug)]
pub enum PointRepresentation {
    /// BRep_PointOnCurve
    OnCurve { parameter: f64, curve: Option<HCurve>, location: Location },
    /// BRep_PointOnCurveOnSurface
    OnCurveOnSurface { parameter: f64, pcurve: Option<HCurve2d>, surface: Option<HSurface>, location: Location },
    /// BRep_PointOnSurface
    OnSurface { parameter: f64, parameter2: f64, surface: Option<HSurface>, location: Location },
}

impl PointRepresentation {
    #[inline]
    pub fn parameter(&self) -> f64 {
        match self {
            PointRepresentation::OnCurve { parameter, .. }
            | PointRepresentation::OnCurveOnSurface { parameter, .. }
            | PointRepresentation::OnSurface { parameter, .. } => *parameter,
        }
    }
    pub fn set_parameter(&mut self, p: f64) {
        match self {
            PointRepresentation::OnCurve { parameter, .. }
            | PointRepresentation::OnCurveOnSurface { parameter, .. }
            | PointRepresentation::OnSurface { parameter, .. } => *parameter = p,
        }
    }
    /// Parameter2 (0 where OCCT raises).
    pub fn parameter2(&self) -> f64 {
        match self {
            PointRepresentation::OnSurface { parameter2, .. } => *parameter2,
            _ => 0.0,
        }
    }
    pub fn set_parameter2(&mut self, p: f64) {
        if let PointRepresentation::OnSurface { parameter2, .. } = self {
            *parameter2 = p;
        }
    }
    pub fn location(&self) -> &Location {
        match self {
            PointRepresentation::OnCurve { location, .. }
            | PointRepresentation::OnCurveOnSurface { location, .. }
            | PointRepresentation::OnSurface { location, .. } => location,
        }
    }
    /// IsPointOnCurve(C, L)
    pub fn is_point_on_curve(&self, c: Option<&HCurve>, l: &Location) -> bool {
        matches!(self, PointRepresentation::OnCurve { curve, location, .. } if same(curve.as_ref(), c) && location == l)
    }
    /// IsPointOnCurveOnSurface(PC, S, L)
    pub fn is_point_on_curve_on_surface(&self, pc: Option<&HCurve2d>, s: Option<&HSurface>, l: &Location) -> bool {
        matches!(self, PointRepresentation::OnCurveOnSurface { pcurve, surface, location, .. }
            if same(pcurve.as_ref(), pc) && same(surface.as_ref(), s) && location == l)
    }
    /// IsPointOnSurface(S, L)
    pub fn is_point_on_surface(&self, s: Option<&HSurface>, l: &Location) -> bool {
        matches!(self, PointRepresentation::OnSurface { surface, location, .. } if same(surface.as_ref(), s) && location == l)
    }
}

/// BRep_TVertex: point, tolerance, and parameters on curves/surfaces.
#[derive(Clone, Debug)]
pub struct TVertex {
    pub pnt: Pnt,
    pub tolerance: f64,
    pub points: Vec<PointRepresentation>,
}

impl Default for TVertex {
    /// `new BRep_TVertex()`: tolerance RealEpsilon.
    fn default() -> Self {
        TVertex { pnt: Pnt::new(0., 0., 0.), tolerance: precision::REAL_EPSILON, points: Vec::new() }
    }
}

impl TVertex {
    /// BRep_TVertex::UpdateTolerance: only increases.
    #[inline]
    pub fn update_tolerance(&mut self, t: f64) {
        if t > self.tolerance {
            self.tolerance = t;
        }
    }
    /// BRep_TVertex::EmptyCopy: point and tolerance, no point representations.
    pub(crate) fn empty_copy(&self) -> TVertex {
        TVertex { pnt: self.pnt, tolerance: self.tolerance, points: Vec::new() }
    }
}

const PARAMETER_MASK: i32 = 1;
const RANGE_MASK: i32 = 2;
const DEGENERATED_MASK: i32 = 4;

/// Cache key for `BRep_Tool::curve_on_plane` results on a `TEdge`.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) struct PlaneCurveKey {
    pub(crate) c3d_ptr: usize,
    pub(crate) first_bits: u64,
    pub(crate) last_bits: u64,
    pub(crate) is_identity: bool,
    pub(crate) trsf_bits: [u64; 12],
    pub(crate) plane_bits: [u64; 12],
}

#[derive(Default)]
pub(crate) struct PlaneCurveCache(std::sync::Mutex<Vec<(PlaneCurveKey, HCurve2d)>>);

impl Clone for PlaneCurveCache {
    fn clone(&self) -> Self {
        PlaneCurveCache::default()
    }
}

impl std::fmt::Debug for PlaneCurveCache {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("PlaneCurveCache")
    }
}

impl PlaneCurveCache {
    #[inline]
    pub(crate) fn get(&self, key: &PlaneCurveKey) -> Option<HCurve2d> {
        let g = self.0.lock().unwrap();
        for (k, c) in g.iter() {
            if k == key {
                return Some(c.clone());
            }
        }
        None
    }
    #[inline]
    pub(crate) fn insert(&self, key: PlaneCurveKey, pc: HCurve2d) {
        let mut g = self.0.lock().unwrap();
        for (k, c) in g.iter_mut() {
            if *k == key {
                *c = pc;
                return;
            }
        }
        if g.len() >= 4 {
            g.remove(0);
        }
        g.push((key, pc));
    }
    #[inline]
    pub(crate) fn clear(&self) {
        if let Ok(mut g) = self.0.lock() {
            if !g.is_empty() {
                g.clear();
            }
        }
    }
}

/// BRep_TEdge: tolerance, SameParameter/SameRange/Degenerated flags and the curve representations.
#[derive(Clone, Debug)]
pub struct TEdge {
    pub tolerance: f64,
    flags: i32,
    pub curves: Vec<CurveRepresentation>,
    pub(crate) plane_cache: PlaneCurveCache,
}

impl Default for TEdge {
    /// `new BRep_TEdge()`: tolerance RealEpsilon, SameParameter and SameRange set.
    fn default() -> Self {
        TEdge {
            tolerance: precision::REAL_EPSILON,
            flags: PARAMETER_MASK | RANGE_MASK,
            curves: Vec::new(),
            plane_cache: PlaneCurveCache::default(),
        }
    }
}

impl TEdge {
    #[inline]
    pub fn update_tolerance(&mut self, t: f64) {
        if t > self.tolerance {
            self.tolerance = t;
        }
    }
    #[inline]
    fn set(&mut self, m: i32, s: bool) {
        if s {
            self.flags |= m;
        } else {
            self.flags &= !m;
        }
    }
    #[inline]
    pub fn same_parameter(&self) -> bool {
        self.flags & PARAMETER_MASK != 0
    }
    #[inline]
    pub fn set_same_parameter(&mut self, s: bool) {
        self.set(PARAMETER_MASK, s)
    }
    #[inline]
    pub fn same_range(&self) -> bool {
        self.flags & RANGE_MASK != 0
    }
    #[inline]
    pub fn set_same_range(&mut self, s: bool) {
        self.set(RANGE_MASK, s)
    }
    #[inline]
    pub fn degenerated(&self) -> bool {
        self.flags & DEGENERATED_MASK != 0
    }
    #[inline]
    pub fn set_degenerated(&mut self, s: bool) {
        self.set(DEGENERATED_MASK, s)
    }
    /// BRep_TEdge::EmptyCopy: tolerance, copies of the GCurve and CurveOn2Surfaces representations, flags.
    pub(crate) fn empty_copy(&self) -> TEdge {
        TEdge {
            tolerance: self.tolerance,
            flags: self.flags,
            curves: self.curves.iter().map(|c| c.copy()).collect(),
            plane_cache: PlaneCurveCache::default(),
        }
    }
}

/// BRep_TFace: surface, its location, tolerance, NaturalRestriction (triangulations not ported).
#[derive(Clone, Debug)]
pub struct TFace {
    pub surface: Option<HSurface>,
    pub location: Location,
    pub tolerance: f64,
    pub natural_restriction: bool,
}

impl Default for TFace {
    fn default() -> Self {
        TFace { surface: None, location: Location::default(), tolerance: precision::REAL_EPSILON, natural_restriction: false }
    }
}

impl TFace {
    /// BRep_TFace::EmptyCopy: surface, location, tolerance (NaturalRestriction is not copied).
    pub(crate) fn empty_copy(&self) -> TFace {
        TFace {
            surface: self.surface.clone(),
            location: self.location.clone(),
            tolerance: self.tolerance,
            natural_restriction: false,
        }
    }
}
