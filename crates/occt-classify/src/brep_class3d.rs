//! 3D point-in-solid classification: BRepClass3d_SolidClassifier, BRepClass3d_SClassifier,
//! BRepClass3d_SolidExplorer, BRepClass3d_BndBoxTree (the point and line selectors), with the pieces they call:
//! IntCurvesFace_Intersector (line case), BRepTopAdaptor_TopolTool (Classify) and BRepClass_FacePassiveClassifier.
//!
//! OCCT state that leaks from one point to the next is kept, so a classifier must be fed the same point sequence
//! as OCCT's to agree:
//! - the explorer's `myParamOnEdge` (stepped 0.512345, 0.4, 0.6, ... when no face gives a good segment) and the
//!   intersectors rebuilt unrestricted by the `aTestInvert` pass stay for the next points;
//! - each intersector's TopolTool builds its BRepTopAdaptor_FClass2d on first use, with the tolerance of that first
//!   call (0 from Perform, 1e-7 from ClassifyUVPoint), and keeps it;
//! - IntCurvesFace_Intersector::IsParallel is only written when the line meets the surface nowhere;
//! - SClassifier's face is not cleared when a point is found ON by the vertex/edge selector.

use std::cell::OnceCell;

use occt_bnd::BndBox;
use occt_brepadaptor::BRepAdaptorCurve;
use occt_extrema::curve_tool::CurveTool;
use occt_extrema::{ExtPC, ExtPElC, ExtPS};
use occt_geom::{BSplineCurve, BezierCurve, CurveType, GeomAdaptorSurface, GeomSurface, Shape as Cont};
use occt_gp::{elclib, precision, Circ, Dir, Elips, Hypr, Lin, Lin2d, Parab, Pnt, Pnt2d, Vec3, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum, State};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_tools::{IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, MapOfShape};
use occt_topo::topods::{Edge, Face, Shape, Vertex};

use crate::brep_class::{BRepClassEdge, FClass2d as PassiveClassifier, FaceClassifier};
use crate::ext_cc::ext_cc_line;
use crate::fclass2d::FClass2d;
use crate::int_curve_surface::{LineSurfInter, SurfacePolyhedron, TransitionOnCurve};
use crate::ubtree::{BullardGenerator, Selector, UBTree, UBTreeFiller};
use crate::util::{
    brep_adaptor_curve2d, dir2d_nc, dir_nc, nearest_point_on_surface_fallback, BRepAdaptorSurface, REAL_LAST,
};
use crate::{Error, Result};

// ------------------------------------------------------------------------------------------ edge curve tool

fn ext_err(e: occt_brepadaptor::Error) -> occt_extrema::Error {
    match e {
        occt_brepadaptor::Error::Geom(g) => occt_extrema::Error::Geom(g),
        occt_brepadaptor::Error::Gp(g) => occt_extrema::Error::Gp(g),
        occt_brepadaptor::Error::NoSuchObject(m) => occt_extrema::Error::NoSuchObject(m),
        occt_brepadaptor::Error::NotImplemented(m) => occt_extrema::Error::NotImplemented(m),
        occt_brepadaptor::Error::Domain(m) => occt_extrema::Error::Domain(m),
        occt_brepadaptor::Error::OutOfRange(m) => occt_extrema::Error::OutOfRange(m),
        occt_brepadaptor::Error::Construction(m) => occt_extrema::Error::Construction(m),
        _ => occt_extrema::Error::NoSuchObject("BRepAdaptor_Curve"),
    }
}

/// A BRepAdaptor_Curve seen through Extrema's curve tool (the B-spline/Bezier forms are moved once, up front).
pub struct EdgeCurve {
    c: BRepAdaptorCurve,
    bspline: Option<BSplineCurve>,
    bezier: Option<BezierCurve>,
}

impl EdgeCurve {
    pub fn new(e: &Edge) -> Result<EdgeCurve> {
        let c = BRepAdaptorCurve::new(e)?;
        let bspline = if c.get_type() == CurveType::BSplineCurve { Some(c.bspline()?) } else { None };
        let bezier = if c.get_type() == CurveType::BezierCurve { Some(c.bezier()?) } else { None };
        Ok(EdgeCurve { c, bspline, bezier })
    }
}

type ER<T> = occt_extrema::Result<T>;

impl CurveTool for EdgeCurve {
    fn first_parameter(&self) -> f64 {
        self.c.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.c.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.c.get_type()
    }
    fn nb_intervals(&self, s: Cont) -> ER<i32> {
        self.c.nb_intervals(s).map_err(ext_err)
    }
    fn intervals(&self, s: Cont) -> ER<Vec<f64>> {
        self.c.intervals(s).map_err(ext_err)
    }
    fn is_periodic(&self) -> ER<bool> {
        self.c.is_periodic().map_err(ext_err)
    }
    fn period(&self) -> ER<f64> {
        self.c.period().map_err(ext_err)
    }
    fn resolution(&self, r3d: f64) -> f64 {
        self.c.resolution(r3d).unwrap_or(0.0)
    }
    fn value(&self, u: f64) -> ER<Pnt> {
        self.c.d0(u).map_err(ext_err)
    }
    fn d1(&self, u: f64) -> ER<(Pnt, Vec3)> {
        let r = self.c.d1(u).map_err(ext_err)?;
        Ok((r.p, r.d1))
    }
    fn d2(&self, u: f64) -> ER<(Pnt, Vec3, Vec3)> {
        let r = self.c.d2(u).map_err(ext_err)?;
        Ok((r.p, r.d1, r.d2))
    }
    fn dn(&self, u: f64, n: i32) -> ER<Vec3> {
        self.c.dn(u, n).map_err(ext_err)
    }
    fn line(&self) -> ER<Lin> {
        self.c.line().map_err(ext_err)
    }
    fn circle(&self) -> ER<Circ> {
        self.c.circle().map_err(ext_err)
    }
    fn ellipse(&self) -> ER<Elips> {
        self.c.ellipse().map_err(ext_err)
    }
    fn hyperbola(&self) -> ER<Hypr> {
        self.c.hyperbola().map_err(ext_err)
    }
    fn parabola(&self) -> ER<Parab> {
        self.c.parabola().map_err(ext_err)
    }
    fn bezier(&self) -> ER<&BezierCurve> {
        self.bezier.as_ref().ok_or(occt_extrema::Error::NoSuchObject("BRepAdaptor_Curve::Bezier"))
    }
    fn bspline(&self) -> ER<&BSplineCurve> {
        self.bspline.as_ref().ok_or(occt_extrema::Error::NoSuchObject("BRepAdaptor_Curve::BSpline"))
    }
}

// ------------------------------------------------------------------------------------------ TopolTool

/// BRepTopAdaptor_TopolTool, the part Classify uses: the FClass2d built on first use with that call's tolerance.
pub struct TopolTool {
    face: Face,
    fclass: Option<FClass2d>,
    /// True if an earlier `CurvesFaceIntersector::perform` would have called `classify(_, 0.0)`
    /// (preserving OCCT's first-call tolerance for lazy `FClass2d` construction).
    seen_perform_hit: bool,
}

impl TopolTool {
    pub fn new(f: &Face) -> TopolTool {
        TopolTool { face: f.oriented(Orientation::Forward), fclass: None, seen_perform_hit: false }
    }
    /// Classify(P, Tol, RecadreOnPeriodic = true)
    pub fn classify(&mut self, p: &Pnt2d, tol: f64) -> Result<State> {
        if self.fclass.is_none() {
            let init_tol = if self.seen_perform_hit { 0.0 } else { tol };
            self.fclass = Some(FClass2d::new(&self.face, init_tol)?);
        }
        self.fclass.as_ref().expect("built").perform(p, true)
    }
}

// ------------------------------------------------------------------------------------------ IntCurvesFace_Intersector

/// Fast 3D ray-vs-AABB slab test over `[tmin, tmax]`.
#[inline]
fn ray3d_hits_aabb(l: &Lin, b: &[f64; 6], mut tmin: f64, mut tmax: f64, pad: f64) -> bool {
    let o = l.location();
    let d = l.direction();
    let oc = [o.x(), o.y(), o.z()];
    let dc = [d.x(), d.y(), d.z()];
    for axis in 0..3 {
        let dir = dc[axis];
        let bmin = b[axis] - pad;
        let bmax = b[axis + 3] + pad;
        if dir.abs() < 1e-15 {
            if oc[axis] < bmin || oc[axis] > bmax {
                return false;
            }
        } else {
            let inv = 1.0 / dir;
            let mut t1 = (bmin - oc[axis]) * inv;
            let mut t2 = (bmax - oc[axis]) * inv;
            if t1 > t2 {
                std::mem::swap(&mut t1, &mut t2);
            }
            if t1 > tmin {
                tmin = t1;
            }
            if t2 < tmax {
                tmax = t2;
            }
            if tmax < tmin {
                return false;
            }
        }
    }
    true
}

#[inline]
fn pnt3d_in_aabb(p: &Pnt, b: &[f64; 6], pad: f64) -> bool {
    p.x() >= b[0] - pad
        && p.x() <= b[3] + pad
        && p.y() >= b[1] - pad
        && p.y() <= b[4] + pad
        && p.z() >= b[2] - pad
        && p.z() <= b[5] + pad
}

/// IntCurvesFace_Intersector for straight lines. `new` is the UseBToler = false, Tol = 0 form BRepClass3d_SolidExplorer
/// builds; `with_tolerance` takes OCCT's Tol and UseBToler (LocOpe_CSIntersector builds it with UseBToler = true).
/// Analytic surfaces use IntAna; non-analytic surfaces (and near-flat cones) use a lazily cached UV
/// `SurfacePolyhedron` with Möller–Trumbore seeding and Newton-Raphson refinement.
pub struct CurvesFaceIntersector {
    face: Face,
    restr: bool,
    surf: BRepAdaptorSurface,
    topol: TopolTool,
    needs_polyhedron: bool,
    polyhedron: OnceCell<SurfacePolyhedron>,
    face_bbox: Option<Option<[f64; 6]>>,
    face_tol: f64,
    transformed_ga: Option<GeomAdaptorSurface>,
    done: bool,
    pts: Vec<(Pnt, f64, f64, f64, TransitionOnCurve)>,
    states: Vec<i32>,
    parallel: bool,
    tol: f64,
    use_btoler: bool,
}

impl CurvesFaceIntersector {
    /// IntCurvesFace_Intersector(Face, aTol, aRestr, UseBToler)
    pub fn with_tolerance(face: &Face, tol: f64, restr: bool, use_btoler: bool) -> Result<CurvesFaceIntersector> {
        let mut it = CurvesFaceIntersector::new(face, restr)?;
        it.tol = tol;
        it.use_btoler = use_btoler;
        Ok(it)
    }

    /// IntCurvesFace_Intersector(Face, Tol, aRestr, UseBToler = false)
    pub fn new(face: &Face, restr: bool) -> Result<CurvesFaceIntersector> {
        let surf = BRepAdaptorSurface::new(face, restr)?;
        let topol = TopolTool::new(face);
        let t = surf.get_type();
        use occt_geom::SurfaceType as ST;
        let needs_polyhedron = match t {
            ST::Plane | ST::Cylinder | ST::Sphere | ST::Torus => false,
            ST::Cone => {
                let correction = 1.0e5 * precision::angular();
                surf.cone()
                    .map(|cn| cn.semi_angle().abs() >= std::f64::consts::PI / 2.0 - correction)
                    .unwrap_or(true)
            }
            _ => true,
        };
        let face_tol = bt::tolerance_face(face);
        Ok(CurvesFaceIntersector {
            face: face.clone(),
            restr,
            surf,
            topol,
            needs_polyhedron,
            polyhedron: OnceCell::new(),
            face_bbox: None,
            face_tol,
            transformed_ga: None,
            done: false,
            pts: Vec::new(),
            states: Vec::new(),
            parallel: false,
            tol: 0.0,
            use_btoler: false,
        })
    }

    fn ensure_polyhedron(&self) -> Result<Option<&SurfacePolyhedron>> {
        if !self.needs_polyhedron {
            return Ok(None);
        }
        if let Some(p) = self.polyhedron.get() {
            return Ok(Some(p));
        }
        let built = SurfacePolyhedron::build(&self.surf)?;
        let _ = self.polyhedron.set(built);
        Ok(self.polyhedron.get())
    }

    /// Lazily computed conservative 3D AABB of the face (only when `restr == true` and finite).
    fn face_bbox(&mut self) -> Option<[f64; 6]> {
        if let Some(cached) = self.face_bbox {
            return cached;
        }
        let bb = if !self.restr {
            None
        } else {
            let mut b = BndBox::default();
            if occt_bnd::brep_bnd_lib::add(self.face.as_shape(), &mut b, false).is_ok() && !b.is_void() && !b.is_whole() {
                if let Ok((x0, y0, z0, x1, y1, z1)) = b.get() {
                    if x0.is_finite() && y0.is_finite() && z0.is_finite() && x1.is_finite() && y1.is_finite() && z1.is_finite() {
                        Some([x0, y0, z0, x1, y1, z1])
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else {
                None
            }
        };
        self.face_bbox = Some(bb);
        bb
    }

    fn transformed_geom_adaptor(&mut self) -> Result<&GeomAdaptorSurface> {
        if self.transformed_ga.is_none() {
            let f_fwd = self.face.oriented(Orientation::Forward);
            let gs = bt::surface_transformed(&f_fwd)?
                .ok_or(Error::NoSuchObject("OtherSegment: no surface"))?;
            self.transformed_ga = Some(GeomAdaptorSurface::new(&gs)?);
        }
        Ok(self.transformed_ga.as_ref().expect("populated"))
    }

    /// When skipping `perform` via 3D AABB rejection, preserve OCCT's `parallel` flag update
    /// for elementary surfaces (cheap dot-product test, zero FClass2d build).
    #[inline]
    fn update_parallel_if_skipped(&mut self, l: &Lin) {
        if self.surf.get_type() == occt_geom::SurfaceType::Plane {
            if let Ok(pln) = self.surf.plane() {
                let n = pln.axis().direction();
                let denom = l.direction().dot(n);
                if denom.abs() <= 1.0e-12 {
                    self.parallel = true;
                } else if !self.topol.seen_perform_hit && self.topol.fclass.is_none() {
                    let o = l.location();
                    let po = pln.location();
                    let w = ((po.x() - o.x()) * n.x() + (po.y() - o.y()) * n.y() + (po.z() - o.z()) * n.z()) / denom;
                    let hp = elclib::value_lin(w, l);
                    let (u, v) = occt_gp::elslib::parameters_pln(&pln, &hp);
                    const TOL_TANG: f64 = 1.0e-8;
                    if (self.surf.first_u_parameter() - u) < TOL_TANG
                        && (u - self.surf.last_u_parameter()) < TOL_TANG
                        && (self.surf.first_v_parameter() - v) < TOL_TANG
                        && (v - self.surf.last_v_parameter()) < TOL_TANG
                    {
                        self.topol.seen_perform_hit = true;
                    }
                }
            }
        }
    }

    /// Perform(L, ParMin, ParMax)
    pub fn perform(&mut self, l: &Lin, par_min: f64, par_max: f64) -> Result<()> {
        self.done = true;
        self.pts.clear();
        self.states.clear();
        let hics = if let Some(poly) = self.ensure_polyhedron()? {
            poly.intersect_line(l, &self.surf, par_min, par_max)?
        } else {
            LineSurfInter::perform(l, &self.surf)?
        };
        self.internal_call(&hics, par_min, par_max)
    }

    /// Perform(HCurve, ParMin, ParMax) with the curve a Geom_Circle (parameters on [0, 2 PI]).
    pub fn perform_circle(&mut self, c: &Circ, par_min: f64, par_max: f64) -> Result<()> {
        self.done = true;
        self.pts.clear();
        self.states.clear();
        if self.needs_polyhedron {
            return Err(Error::NotImplemented(
                "IntCurvesFace_Intersector: a circle against a face that needs a polyhedron",
            ));
        }
        let hics = LineSurfInter::perform_circle(c, &self.surf)?;
        self.internal_call(&hics, par_min, par_max)
    }

    /// The 2D classification tolerances of InternalCall: (mintol2d, maxtol2d, maxtol3d) from the face's and its
    /// edges' tolerances through the surface resolution, never below Tol.
    fn boundary_tolerances(&self) -> (f64, f64, f64) {
        let res = |r: f64| Ok::<f64, std::convert::Infallible>(self.surf.u_resolution(r).max(self.surf.v_resolution(r)));
        match boundary_tolerances(&self.face, res, self.tol) {
            Ok(t) => t,
            Err(never) => match never {},
        }
    }

    fn classify_with_boundary_tolerance(
        &mut self,
        puv: &Pnt2d,
        p3d: &Pnt,
        tols: (f64, f64, f64),
        additional: &mut Option<TopolTool>,
    ) -> Result<State> {
        classify_with_boundary_tolerance(&self.face, &mut self.topol, puv, p3d, tols, additional)
    }

    fn internal_call(&mut self, hics: &LineSurfInter, parinf: f64, parsup: f64) -> Result<()> {
        if hics.done && !hics.points.is_empty() {
            let tols = if self.use_btoler { Some(self.boundary_tolerances()) } else { None };
            if !self.use_btoler {
                self.topol.seen_perform_hit = true;
            }
            let mut additional: Option<TopolTool> = None;
            for p in hics.points.iter().rev() {
                let w = p.w;
                let puv = Pnt2d::new(p.u, p.v);
                let st = match tols {
                    Some(t) => self.classify_with_boundary_tolerance(&puv, &p.p, t, &mut additional)?,
                    None => {
                        if w < parinf || w > parsup {
                            continue;
                        }
                        self.topol.classify(&puv, 0.0)?
                    }
                };
                if w < parinf || w > parsup {
                    continue;
                }
                if st == State::In || st == State::On {
                    let mut tr = p.trans;
                    if tr != TransitionOnCurve::Tangent && self.face.orientation() == Orientation::Reversed {
                        tr = if tr == TransitionOnCurve::In {
                            TransitionOnCurve::Out
                        } else {
                            TransitionOnCurve::In
                        };
                    }
                    let ist = if st == State::In { 0 } else { 1 };
                    let b = self.pts.iter().position(|q| q.3 >= w).unwrap_or(self.pts.len());
                    self.pts.insert(b, (p.p, p.u, p.v, w, tr));
                    self.states.insert(b, ist);
                }
            }
        } else if hics.done {
            self.parallel = hics.parallel;
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_pnt(&self) -> usize {
        self.pts.len()
    }
    pub fn u_parameter(&self, i: usize) -> f64 {
        self.pts[i - 1].1
    }
    pub fn v_parameter(&self, i: usize) -> f64 {
        self.pts[i - 1].2
    }
    pub fn pnt(&self, i: usize) -> Pnt {
        self.pts[i - 1].0
    }
    pub fn w_parameter(&self, i: usize) -> f64 {
        self.pts[i - 1].3
    }
    pub fn transition(&self, i: usize) -> TransitionOnCurve {
        self.pts[i - 1].4
    }
    pub fn state(&self, i: usize) -> State {
        if self.states[i - 1] == 0 {
            State::In
        } else {
            State::On
        }
    }
    pub fn is_parallel(&self) -> bool {
        self.parallel
    }
    /// Bounding(): the polyhedron's box, void for the analytic surfaces.
    pub fn bounding(&self) -> BndBox {
        self.ensure_polyhedron()
            .ok()
            .flatten()
            .map_or_else(BndBox::default, |p| p.bounding())
    }
    pub fn face(&self) -> &Face {
        &self.face
    }
    /// ClassifyUVPoint(Puv)
    pub fn classify_uv_point(&mut self, p: &Pnt2d) -> Result<State> {
        self.topol.classify(p, 1e-7)
    }
}

/// Port of `IntCurvesFace_ShapeIntersector`: intersects a straight line against every face
/// of a shape and returns the hits ordered by line parameter `w`.
pub struct ShapeIntersector {
    inter: Vec<CurvesFaceIntersector>,
    hits: Vec<(f64, Pnt, f64, f64, usize)>,
    done: bool,
}

impl Default for ShapeIntersector {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeIntersector {
    pub fn new() -> Self {
        Self {
            inter: Vec::new(),
            hits: Vec::new(),
            done: false,
        }
    }

    /// `IntCurvesFace_ShapeIntersector::Load(S, Tol)`.
    pub fn load(&mut self, shape: &Shape, tol: f64) -> Result<()> {
        self.inter.clear();
        self.hits.clear();
        self.done = false;
        let mut ex = Explorer::find(shape, ShapeEnum::Face);
        while ex.more() {
            let f = Face::from_shape_unchecked(ex.current().clone());
            ex.next();
            self.inter
                .push(CurvesFaceIntersector::with_tolerance(&f, tol, true, true)?);
        }
        Ok(())
    }

    fn ray_hits_aabb(line: &Lin, par_min: f64, par_max: f64, bb: [f64; 6], pad: f64) -> bool {
        let o = line.location();
        let d = line.direction();
        let org = [o.x(), o.y(), o.z()];
        let dir = [d.x(), d.y(), d.z()];
        let mut tmin = par_min;
        let mut tmax = par_max;
        for a in 0..3 {
            let lo = bb[a] - pad;
            let hi = bb[a + 3] + pad;
            if dir[a].abs() < 1e-15 {
                if org[a] < lo || org[a] > hi {
                    return false;
                }
            } else {
                let inv = 1.0 / dir[a];
                let mut t0 = (lo - org[a]) * inv;
                let mut t1 = (hi - org[a]) * inv;
                if t0 > t1 {
                    std::mem::swap(&mut t0, &mut t1);
                }
                tmin = tmin.max(t0);
                tmax = tmax.min(t1);
                if tmin > tmax {
                    return false;
                }
            }
        }
        true
    }

    /// `IntCurvesFace_ShapeIntersector::Perform(L, PInf, PSup)`.
    pub fn perform(&mut self, line: &Lin, par_min: f64, par_max: f64) -> Result<()> {
        self.hits.clear();
        self.done = false;
        for idx in 0..self.inter.len() {
            let pad = self.inter[idx].tol.max(self.inter[idx].face_tol).max(1e-5) * 2.0;
            if let Some(bb) = self.inter[idx].face_bbox() {
                if !Self::ray_hits_aabb(line, par_min, par_max, bb, pad) {
                    continue;
                }
            }
            self.inter[idx].perform(line, par_min, par_max)?;
            let n = self.inter[idx].nb_pnt();
            for i in 1..=n {
                self.hits.push((
                    self.inter[idx].w_parameter(i),
                    self.inter[idx].pnt(i),
                    self.inter[idx].u_parameter(i),
                    self.inter[idx].v_parameter(i),
                    idx,
                ));
            }
        }
        self.hits.sort_by(|a, b| a.0.total_cmp(&b.0));
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_pnt(&self) -> usize {
        self.hits.len()
    }
    pub fn w_parameter(&self, i: usize) -> f64 {
        self.hits[i - 1].0
    }
    pub fn pnt(&self, i: usize) -> Pnt {
        self.hits[i - 1].1
    }
    pub fn u_parameter(&self, i: usize) -> f64 {
        self.hits[i - 1].2
    }
    pub fn v_parameter(&self, i: usize) -> f64 {
        self.hits[i - 1].3
    }
    pub fn face(&self, i: usize) -> &Face {
        self.inter[self.hits[i - 1].4].face()
    }
}

// ------------------------------------------------------------------------------------------ BndBoxTree selectors

/// BRepClass3d_BndBoxTreeSelectorPoint
struct SelectorPoint<'a> {
    map: &'a IndexedMapOfShape,
    p: Pnt,
    stop: bool,
}

impl Selector for SelectorPoint<'_> {
    fn reject(&self, b: &BndBox) -> bool {
        b.is_out_pnt(&self.p)
    }
    fn stop(&self) -> bool {
        self.stop
    }
    fn accept(&mut self, obj: i32) -> Result<bool> {
        if obj as usize > self.map.extent() {
            return Ok(false);
        }
        let shp = self.map.find_key(obj as usize);
        match shp.shape_type() {
            ShapeEnum::Edge => {
                let e = Edge::from_shape_unchecked(shp.clone());
                let mut tsq = bt::tolerance_edge(&e);
                tsq *= tsq;
                let c = EdgeCurve::new(&e)?;
                let (f, l) = bt::range(&e);
                let ext = ExtPC::with_range(&self.p, &c, f, l, 1.0e-10)?;
                if ext.is_done() {
                    let n = ext.nb_ext()?;
                    for i in 1..=n {
                        if ext.square_distance(i)? < tsq {
                            self.stop = true;
                            return Ok(true);
                        }
                    }
                }
            }
            ShapeEnum::Vertex => {
                let v = Vertex::from_shape_unchecked(shp.clone());
                let vp = bt::pnt(&v);
                let mut tsq = bt::tolerance_vertex(&v);
                tsq *= tsq;
                if vp.square_distance(&self.p) < tsq {
                    self.stop = true;
                    return Ok(true);
                }
            }
            _ => {}
        }
        Ok(false)
    }
}

/// BRepClass3d_BndBoxTreeSelectorLine
struct SelectorLine<'a> {
    map: &'a IndexedMapOfShape,
    l: Lin,
    lc_first: f64,
    lc_last: f64,
    ep: Vec<(Edge, f64, f64)>,
    vp: Vec<(Vertex, f64)>,
    is_valid: bool,
}

impl Selector for SelectorLine<'_> {
    fn reject(&self, b: &BndBox) -> bool {
        b.is_out_lin(&self.l)
    }
    fn stop(&self) -> bool {
        false
    }
    fn accept(&mut self, obj: i32) -> Result<bool> {
        if obj as usize > self.map.extent() {
            return Ok(false);
        }
        let shp = self.map.find_key(obj as usize);
        match shp.shape_type() {
            ShapeEnum::Edge => {
                let e = Edge::from_shape_unchecked(shp.clone());
                let mut tsq = bt::tolerance_edge(&e);
                tsq *= tsq;
                let c = EdgeCurve::new(&e)?;
                let (f, l) = bt::range(&e);
                let ext = ext_cc_line(&c, &self.l, f, l, self.lc_first, self.lc_last)?;
                if ext.done {
                    if ext.parallel {
                        self.is_valid = false;
                    } else if !ext.sq.is_empty() {
                        let mut inside = false;
                        for (i, sq) in ext.sq.iter().enumerate() {
                            if *sq < tsq {
                                let (p1, p2) = &ext.pts[i];
                                self.ep.push((e.clone(), p1.parameter(), p2.parameter()));
                                inside = true;
                            }
                        }
                        if inside {
                            return Ok(true);
                        }
                    }
                }
            }
            ShapeEnum::Vertex => {
                let v = Vertex::from_shape_unchecked(shp.clone());
                let mut tsq = bt::tolerance_vertex(&v);
                tsq *= tsq;
                let mut ext = ExtPElC::new();
                ext.perform_lin(
                    &bt::pnt(&v),
                    &self.l,
                    precision::confusion(),
                    -precision::infinite(),
                    precision::infinite(),
                );
                if ext.is_done() && ext.nb_ext()? > 0 && ext.square_distance(1)? < tsq {
                    let pp = ext.point(1)?;
                    self.vp.push((v, pp.parameter()));
                    return Ok(true);
                }
            }
            _ => {}
        }
        Ok(false)
    }
}

// ------------------------------------------------------------------------------------------ helpers

/// gp_Dir::Crossed without the zero check.
fn dir_crossed(a: &Dir, b: &Dir) -> Dir {
    let c = a.xyz().crossed(b.xyz());
    let d = c.modulus();
    Dir::from_xyz_unchecked(c.divided(d))
}

/// FaceNormal: the normal of BRep_Tool::Surface(F) (the moved copy) at (U, V), reversed for a reversed face.
fn face_normal(f: &Face, u: f64, v: f64) -> Result<Option<Dir>> {
    let s = bt::surface_transformed(f)?.ok_or(Error::NoSuchObject("FaceNormal: no surface"))?;
    let r = s.d1(u, v)?;
    let n = r.d1u.crossed(&r.d1v);
    if n.magnitude() <= occt_gp::gp::resolution() {
        return Ok(None);
    }
    let m = n.magnitude();
    let n = Vec3::new(n.x() / m, n.y() / m, n.z() / m);
    let mut dn = dir_nc(n.x(), n.y(), n.z());
    if f.orientation() == Orientation::Reversed {
        dn = dn.reversed();
    }
    Ok(Some(dn))
}

/// GetNormalOnFaceBound
fn normal_on_face_bound(e: &Edge, f: &Face, param: f64) -> Result<Option<Dir>> {
    let (c2d, first, last, _) = bt::curve_on_surface(e, f);
    let Some(c2d) = c2d else { return Ok(None) };
    if param < first || param > last {
        return Ok(None);
    }
    use occt_geom::geom2d::GeomCurve2d;
    let p = c2d.d0(param)?;
    face_normal(f, p.x(), p.y())
}

/// GetTransi: 1 with the transition, 0 or -1 when undecided.
fn get_transi(f1: &Face, f2: &Face, e: &Edge, param: f64, l: &Lin) -> Result<(i32, TransitionOnCurve)> {
    let mut trans = TransitionOnCurve::Tangent;
    let Some(nf1) = normal_on_face_bound(e, f1, param)? else {
        return Ok((-1, trans));
    };
    let Some(nf2) = normal_on_face_bound(e, f2, param)? else {
        return Ok((-1, trans));
    };
    let ldir = l.direction();
    let ang = precision::angular();
    if ldir.dot(&nf1).abs() < ang || ldir.dot(&nf2).abs() < ang {
        return Ok((-1, trans));
    }
    if nf1.is_parallel(&nf2, ang) {
        let ang_d = nf1.dot(ldir);
        if ang_d.abs() < ang {
            return Ok((-1, trans));
        } else if ang_d > 0.0 {
            trans = TransitionOnCurve::Out;
        } else {
            trans = TransitionOnCurve::In;
        }
        return Ok((1, trans));
    }
    let n: XYZ = dir_crossed(&nf1, &nf2).xyz();
    let pl = n.crossed(ldir.xyz()).crossed(n);
    let proj = dir_nc(pl.x, pl.y, pl.z);
    let fad = nf1.dot(&proj);
    let sad = nf2.dot(&proj);
    if fad < -ang && sad < -ang {
        trans = TransitionOnCurve::In;
    } else if fad > ang && sad > ang {
        trans = TransitionOnCurve::Out;
    } else {
        return Ok((0, trans));
    }
    Ok((1, trans))
}

/// Trans(parmin, tran, state)
fn trans(parmin: f64, tran: &mut TransitionOnCurve, state: &mut i32) {
    if parmin < 0.0 {
        *tran = if *tran == TransitionOnCurve::Out { TransitionOnCurve::In } else { TransitionOnCurve::Out };
    }
    *state = if *tran == TransitionOnCurve::Out { 3 } else { 4 };
}

/// GetAddToParam
fn get_add_to_param(l: &Lin, p: f64, b: &BndBox) -> f64 {
    let Ok((xmin, ymin, zmin, xmax, ymax, zmax)) = b.get() else {
        return 0.0;
    };
    let x = [xmin, xmax];
    let y = [ymin, ymax];
    let z = [zmin, zmax];
    let mut par = p;
    let loc = l.location();
    for xi in x {
        for yj in y {
            for zk in z {
                let dx = (xi - loc.x()).abs();
                let dy = (yj - loc.y()).abs();
                let dz = (zk - loc.z()).abs();
                if dx < 1.0e20 && dy < 1.0e20 && dz < 1.0e20 {
                    let pp = elclib::parameter_lin(l, &Pnt::new(xi, yj, zk));
                    if pp > par {
                        par = pp;
                    }
                } else {
                    return 1.0e20;
                }
            }
        }
    }
    par - p
}

// ------------------------------------------------------------------------------------------ SolidExplorer

/// A point found in a face: the point, its (u, v) and the surface's D1U, D1V there.
pub type FacePoint = (Pnt, f64, f64, Vec3, Vec3);

/// BRepClass3d_SolidExplorer
pub struct SolidExplorer {
    shape: Shape,
    reject: bool,
    first_face: i32,
    param_on_edge: f64,
    faces: IndexedMapOfShape,
    inters: Vec<CurvesFaceIntersector>,
    /// Cached faces in `Explorer::find(&shape, Face)` order, with their 1-based index into `inters`.
    face_list: Vec<(Face, usize)>,
    /// Cached faces grouped by shell, with their 1-based index into `inters`.
    shell_faces_cached: Vec<Vec<(Face, usize)>>,
    /// Lazily built Edge -> Face adjacency map (only built when a ray hits an edge in `SelectorLine`).
    map_ef: Option<IndexedDataMapOfShapeListOfShape>,
    map_ev: IndexedMapOfShape,
    tree: UBTree,
}

impl SolidExplorer {
    /// BRepClass3d_SolidExplorer(S) = InitShape(S)
    pub fn new(s: &Shape) -> Result<SolidExplorer> {
        let mut me = SolidExplorer {
            shape: s.clone(),
            reject: true,
            first_face: 0,
            param_on_edge: 0.512345,
            faces: IndexedMapOfShape::new(),
            inters: Vec::new(),
            face_list: Vec::new(),
            shell_faces_cached: Vec::new(),
            map_ef: None,
            map_ev: IndexedMapOfShape::new(),
            tree: UBTree::default(),
        };
        let mut ex = Explorer::find(s, ShapeEnum::Face);
        while ex.more() {
            let f = Face::from_shape_unchecked(ex.current().clone());
            let it = CurvesFaceIntersector::new(&f, true)?;
            let k = me.faces.find_index(f.as_shape());
            let ii = if k == 0 {
                me.faces.add(f.as_shape());
                me.inters.push(it);
                me.inters.len()
            } else {
                me.inters[k - 1] = it;
                k
            };
            me.face_list.push((f, ii));
            me.reject = false;
            ex.next();
        }
        let mut exs = Explorer::find(s, ShapeEnum::Shell);
        while exs.more() {
            let mut v = Vec::new();
            let mut exf = Explorer::find(exs.current(), ShapeEnum::Face);
            while exf.more() {
                let f = Face::from_shape_unchecked(exf.current().clone());
                let ii = me.faces.find_index(f.as_shape());
                v.push((f, ii));
                exf.next();
            }
            me.shell_faces_cached.push(v);
            exs.next();
        }
        let mut exf = Explorer::find(s, ShapeEnum::Face);
        while exf.more() {
            let f = exf.current().clone();
            let of = f.orientation();
            if of != Orientation::Internal && of != Orientation::External {
                let mut exe = Explorer::find(&f, ShapeEnum::Edge);
                while exe.more() {
                    let e = exe.current();
                    let oe = e.orientation();
                    if oe != Orientation::Internal
                        && oe != Orientation::External
                        && !bt::degenerated(&Edge::from_shape_unchecked(e.clone()))
                    {
                        top_exp::map_shapes_all(e, &mut me.map_ev, true, true);
                    }
                    exe.next();
                }
            }
            exf.next();
        }
        let mut filler = UBTreeFiller::default();
        for i in 1..=me.map_ev.extent() {
            let mut b = BndBox::default();
            occt_bnd::brep_bnd_lib::add(me.map_ev.find_key(i), &mut b, true)?;
            filler.add(i as i32, b);
        }
        filler.fill(&mut me.tree);
        Ok(me)
    }

    pub fn shape(&self) -> &Shape {
        &self.shape
    }
    pub fn reject(&self) -> bool {
        self.reject
    }
    pub fn first_face(&self) -> i32 {
        self.first_face
    }
    pub fn param_on_edge(&self) -> f64 {
        self.param_on_edge
    }

    fn inter_index(&self, f: &Face) -> usize {
        self.faces.find_index(f.as_shape())
    }

    fn ensure_map_ef(&mut self) -> &IndexedDataMapOfShapeListOfShape {
        if self.map_ef.is_none() {
            let mut map_ef = IndexedDataMapOfShapeListOfShape::new();
            top_exp::map_shapes_and_ancestors(&self.shape, ShapeEnum::Edge, ShapeEnum::Face, &mut map_ef);
            self.map_ef = Some(map_ef);
        }
        self.map_ef.as_ref().expect("populated")
    }

    /// ClassifyUVPoint(Intersector, Surf, P2d)
    fn classify_uv_point(&mut self, ii: usize, surf: &BRepAdaptorSurface, p: &Pnt2d) -> Result<State> {
        let p3 = surf.value(p.x(), p.y())?;
        let mut sel = SelectorPoint { map: &self.map_ev, p: p3, stop: false };
        if self.tree.select(&mut sel)? > 0 {
            return Ok(State::On);
        }
        self.inters[ii - 1].classify_uv_point(p)
    }

    /// FindAPointInTheFace(F, P, u, v, param, D1U, D1V)
    #[allow(clippy::while_immutable_condition)]
    pub fn find_a_point_in_the_face(face0: &Face, param: f64) -> Result<Option<FacePoint>> {
        let face = face0.oriented(Orientation::Forward);
        let mut fclass: Option<FClass2d> = None;
        let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let edge = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            let Some(c) = brep_adaptor_curve2d(&edge, &face)? else {
                continue;
            };
            let r = c.d1((c.last_parameter() - c.first_parameter()) * param + c.first_parameter())?;
            let (mut p, mut t) = (r.p, r.d1);
            let (x, y) = (t.x(), t.y());
            if edge.orientation() == Orientation::Forward {
                t = occt_gp::Vec2d::new(-y, x);
            } else {
                t = occt_gp::Vec2d::new(y, -x);
            }
            let mut param_init = precision::infinite();
            let tol_init = 0.00001;
            let mut exist = false;
            let mut fc = PassiveClassifier::default();
            let m = t.magnitude();
            t = occt_gp::Vec2d::new(t.x() / m, t.y() / m);
            p = Pnt2d::new(p.x() + tol_init * t.x(), p.y() + tol_init * t.y());
            fc.reset(&Lin2d::new(p, dir2d_nc(t.x(), t.y())), param_init, f64::EPSILON);
            let mut nb_edges = 0;
            let mut oex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
            while oex.more() {
                let other = Edge::from_shape_unchecked(oex.current().clone());
                if other.orientation() != Orientation::External && !other.as_shape().is_equal(edge.as_shape()) {
                    let ae = BRepClassEdge::new(&other, &face);
                    fc.compare(&ae, other.orientation())?;
                    if fc.closest_intersection() != 0 && param_init > fc.parameter() {
                        param_init = fc.parameter();
                        exist = true;
                    }
                }
                oex.next();
                nb_edges += 1;
            }
            if nb_edges == 1 {
                let ae = BRepClassEdge::new(&edge, &face);
                fc.compare(&ae, edge.orientation())?;
                if fc.closest_intersection() != 0 && param_init > fc.parameter() {
                    param_init = fc.parameter();
                    exist = true;
                }
            }
            // OCCT's `while (APointExist)`: the flag never changes in the loop, every exit is a return.
            let mut shrink_iters = 0usize;
            while exist {
                shrink_iters += 1;
                param_init *= 0.41234;
                if !param_init.is_finite() || shrink_iters > 200 {
                    return Ok(None);
                }
                let u = p.x() + param_init * t.x();
                let v = p.y() + param_init * t.y();
                if fclass.is_none() {
                    fclass = Some(FClass2d::new(&face, precision::confusion())?);
                }
                let st = fclass.as_ref().expect("built").perform(&Pnt2d::new(u, v), true)?;
                if st != State::In {
                    return Ok(None);
                }
                let s = BRepAdaptorSurface::new(&face, false)?;
                let (ap, d1u, d1v) = s.d1(u, v)?;
                if d1u.cross_magnitude(&d1v) > occt_gp::gp::resolution() {
                    return Ok(Some((ap, u, v, d1u, d1v)));
                }
                if param_init < precision::p_confusion() {
                    return Ok(None);
                }
            }
        }
        Ok(None)
    }

    /// PointInTheFace(Face, APoint, u, v, param, IndexPoint, surf, U1, V1, U2, V2, D1U, D1V)
    #[allow(clippy::too_many_arguments)]
    fn point_in_the_face(
        &mut self,
        face: &Face,
        apoint: &mut Pnt,
        u_: &mut f64,
        v_: &mut f64,
        index_point: &mut i32,
        surf: &BRepAdaptorSurface,
        (u1, v1, u2, v2): (f64, f64, f64, f64),
        d1: &mut (Vec3, Vec3),
    ) -> Result<bool> {
        let mut du = (u2 - u1) / 6.0;
        let mut dv = (v2 - v1) / 6.0;
        if du < 1e-12 {
            du = 1e-12;
        }
        if dv < 1e-12 {
            dv = 1e-12;
        }
        let not_uper = !surf.is_u_periodic();
        let not_vper = !surf.is_v_periodic();
        let mut nb = 0i32;
        let ii = self.inter_index(face);
        if ii != 0 {
            let mut inside = true;
            if not_uper {
                inside = *u_ >= u1 && *u_ <= u2;
            }
            if not_vper {
                inside &= *v_ >= v1 && *v_ <= v2;
            }
            if inside && self.classify_uv_point(ii, surf, &Pnt2d::new(*u_, *v_))? == State::In {
                let (pp, a, b) = surf.d1(*u_, *v_)?;
                *d1 = (a, b);
                if pp.square_distance(apoint) < precision::confusion() * precision::confusion() {
                    return Ok(true);
                }
            }
            macro_rules! try_uv {
                ($u:expr, $v:expr) => {{
                    nb += 1;
                    if nb >= *index_point && self.classify_uv_point(ii, surf, &Pnt2d::new($u, $v))? == State::In {
                        *u_ = $u;
                        *v_ = $v;
                        let (pp, a, b) = surf.d1($u, $v)?;
                        *apoint = pp;
                        *d1 = (a, b);
                        *index_point = nb;
                        return Ok(true);
                    }
                }};
            }
            let mid_u = (u1 + u2) * 0.5;
            let mid_v = (v1 + v2) * 0.5;
            let mut u = du + mid_u;
            let mut u_steps = 0usize;
            while u < u2 && u_steps < 64 {
                u_steps += 1;
                let mut v = dv + mid_v;
                let mut v_steps = 0usize;
                while v < v2 && v_steps < 64 {
                    v_steps += 1;
                    try_uv!(u, v);
                    v += dv;
                }
                u += du;
            }
            let mut u = -du + mid_u;
            let mut u_steps = 0usize;
            while u > u1 && u_steps < 64 {
                u_steps += 1;
                let mut v = -dv + mid_v;
                let mut v_steps = 0usize;
                while v > v1 && v_steps < 64 {
                    v_steps += 1;
                    try_uv!(u, v);
                    v -= dv;
                }
                u -= du;
            }
            let mut u = -du + mid_u;
            let mut u_steps = 0usize;
            while u > u1 && u_steps < 64 {
                u_steps += 1;
                let mut v = dv + mid_v;
                let mut v_steps = 0usize;
                while v < v2 && v_steps < 64 {
                    v_steps += 1;
                    try_uv!(u, v);
                    v += dv;
                }
                u -= du;
            }
            let mut u = du + mid_u;
            let mut u_steps = 0usize;
            while u < u2 && u_steps < 64 {
                u_steps += 1;
                let mut v = -dv + mid_v;
                let mut v_steps = 0usize;
                while v > v1 && v_steps < 64 {
                    v_steps += 1;
                    try_uv!(u, v);
                    v -= dv;
                }
                u += du;
            }
            du = (u2 - u1) / 37.0;
            dv = (v2 - v1) / 37.0;
            if du < 1e-12 {
                du = 1e-12;
            }
            if dv < 1e-12 {
                dv = 1e-12;
            }
            let mut u = du + u1;
            let mut u_steps = 0usize;
            while u < u2 && u_steps < 128 {
                u_steps += 1;
                let mut v = dv + v1;
                let mut v_steps = 0usize;
                while v < v2 && v_steps < 128 {
                    v_steps += 1;
                    try_uv!(u, v);
                    v += dv;
                }
                u += du;
            }
            let u = (u1 + u2) * 0.5;
            let v = (v1 + v2) * 0.5;
            try_uv!(u, v);
            *index_point = nb;
        }
        match Self::find_a_point_in_the_face(face, self.param_on_edge)? {
            Some((p, u, v, a, b)) => {
                *apoint = p;
                *u_ = u;
                *v_ = v;
                *d1 = (a, b);
                Ok(true)
            }
            None => Ok(false),
        }
    }

    /// Segment(P, L, Par)
    pub fn segment(&mut self, p: &Pnt) -> Result<(i32, Lin, f64)> {
        self.first_face = 0;
        self.other_segment(p)
    }

    /// OtherSegment(P, L, Par): the flag (0 segment found, 1 on a face, 2 degenerate face, 3 on the surface outside
    /// the face), the line and its length. OCCT leaves L and Par unwritten on some returns; they come back as the
    /// values passed in (`l0`, `par0`).
    pub fn other_segment(&mut self, p: &Pnt) -> Result<(i32, Lin, f64)> {
        self.other_segment_from(p, Lin::default(), 0.0)
    }

    fn other_segment_from(&mut self, p: &Pnt, mut l: Lin, mut par_out: f64) -> Result<(i32, Lin, f64)> {
        let tol_u = precision::p_confusion();
        let tol_v = tol_u;
        let mut apoint = Pnt::default();
        let mut d1 = (Vec3::default(), Vec3::default());
        let mut maxscal = 0.0;
        let mut ptfound = false;
        let mut index_point = 0i32;
        let mut nb_ok = 0;
        let mut restr = true;
        let mut test_invert = false;
        let mut outer_iters = 0usize;
        loop {
            outer_iters += 1;
            if outer_iters > 64 {
                return Ok((0, Self::bidon(p), 1.0));
            }
            self.first_face += 1;
            let nb_faces = self.face_list.len() as i32;
            let start_idx = (self.first_face - 1).max(0) as usize;
            for face_idx in start_idx..self.face_list.len() {
                let (face0, k) = (self.face_list[face_idx].0.clone(), self.face_list[face_idx].1);
                if test_invert {
                    let cls = FClass2d::new(&face0, precision::confusion())?;
                    if cls.perform_infinite_point()? == State::In {
                        restr = false;
                        if k != 0 {
                            self.inters[k - 1] = CurvesFaceIntersector::new(&face0, false)?;
                        }
                    } else {
                        restr = true;
                    }
                }
                let surf = if k != 0 && self.inters[k - 1].restr == restr {
                    self.inters[k - 1].surf.clone()
                } else {
                    BRepAdaptorSurface::new(&face0, restr)?
                };
                let (u1, v1, u2, v2) = (
                    surf.first_u_parameter(),
                    surf.first_v_parameter(),
                    surf.last_u_parameter(),
                    surf.last_v_parameter(),
                );
                let face = face0.oriented(Orientation::Forward);
                let eps = precision::p_confusion();
                let eps_u = (eps * u2.abs().max(u1.abs())).max(eps);
                let eps_v = (eps * v2.abs().max(v1.abs())).max(eps);
                if (u2 - u1).abs() < eps_u || (v2 - v1).abs() < eps_v {
                    return Ok((2, l, par_out));
                }
                let svparam = self.param_on_edge;
                let inf_flag = precision::is_infinite(u1)
                    || precision::is_infinite(v1)
                    || precision::is_infinite(u2)
                    || precision::is_infinite(v2);
                let mut u = (u1 + u2) * 0.5;
                let mut v = (v1 + v2) * 0.5;
                let nearest: Option<(f64, f64, Pnt, f64)> = {
                    let ga = if k != 0 {
                        self.inters[k - 1].transformed_geom_adaptor()?
                    } else {
                        unreachable!("all faces in face_list have k != 0")
                    };
                    match ExtPS::new(p, ga, tol_u, tol_v) {
                        Ok(ext) => {
                            if ext.is_done() && ext.nb_ext()? > 0 {
                                let mut i_near = 1;
                                let mut d2min = ext.square_distance(1)?;
                                let iend = ext.nb_ext()?;
                                for i in 2..=iend {
                                    let (ux, vx) = ext.point(i)?.parameter();
                                    if ux >= u1 && ux <= u2 && vx >= v1 && vx <= v2 {
                                        let d2 = ext.square_distance(i)?;
                                        if d2 < d2min {
                                            d2min = d2;
                                            i_near = i;
                                        }
                                    }
                                }
                                let px = ext.point(i_near)?;
                                let (au, av) = px.parameter();
                                Some((au, av, px.value(), d2min))
                            } else {
                                None
                            }
                        }
                        Err(occt_extrema::Error::NotImplemented(_)) => {
                            nearest_point_on_surface_fallback(p, ga, u1, u2, v1, v2, tol_u, tol_v)?
                        }
                        Err(e) => return Err(e.into()),
                    }
                };
                if let Some((au, av, ap, d2min)) = nearest {
                    if d2min < 1.0e-24 {
                        if inf_flag {
                            return Ok((1, l, par_out));
                        }
                        let mut c2 = FaceClassifier::new();
                        c2.perform(&face, &Pnt2d::new(au, av), precision::p_confusion(), false, 0.1)?;
                        let st = c2.state();
                        if st == State::In || st == State::On {
                            return Ok((1, l, par_out));
                        }
                        return Ok((3, l, par_out));
                    }
                    if inf_flag {
                        let vv = Vec3::from_points(p, &ap);
                        par_out = vv.magnitude();
                        l = Lin::from_pnt_dir(*p, dir_nc(vv.x(), vv.y(), vv.z()));
                        return Ok((0, l, par_out));
                    }
                    u = au;
                    v = av;
                    apoint = ap;
                }
                loop {
                    index_point += 1;
                    if self.point_in_the_face(
                        &face,
                        &mut apoint,
                        &mut u,
                        &mut v,
                        &mut index_point,
                        &surf,
                        (u1, v1, u2, v2),
                        &mut d1,
                    )? {
                        nb_ok += 1;
                        let vv = Vec3::from_points(p, &apoint);
                        let par = vv.magnitude();
                        if par > occt_gp::gp::resolution()
                            && d1.0.magnitude() > occt_gp::gp::resolution()
                            && d1.1.magnitude() > occt_gp::gp::resolution()
                        {
                            let norm = d1.0.crossed(&d1.1);
                            let mut tt = norm.magnitude();
                            if tt > occt_gp::gp::resolution() {
                                tt = norm.dot(&vv).abs() / (tt * par);
                                if tt > maxscal {
                                    maxscal = tt;
                                    l = Lin::from_pnt_dir(*p, dir_nc(vv.x(), vv.y(), vv.z()));
                                    par_out = par;
                                    ptfound = true;
                                    if maxscal > 0.2 {
                                        self.param_on_edge = svparam;
                                        return Ok((0, l, par_out));
                                    }
                                }
                            }
                        }
                    }
                    if !(index_point < 200 && nb_ok < 16) {
                        break;
                    }
                }
                self.param_on_edge = svparam;
                if maxscal > 0.2 {
                    return Ok((0, l, par_out));
                }
                index_point = 0;
                // OCCT reads More() before the loop's Next(), so this is always true.
            }
            if nb_faces == 0 {
                self.reject = true;
                return Ok((0, l, 0.0));
            }
            if ptfound {
                return Ok((0, l, par_out));
            }
            self.first_face = 0;
            let pe = self.param_on_edge;
            self.param_on_edge = if pe == 0.512345 {
                0.4
            } else if pe == 0.4 {
                0.6
            } else if pe == 0.6 {
                0.3
            } else if pe == 0.3 {
                0.7
            } else if pe == 0.7 {
                0.2
            } else if pe == 0.2 {
                0.8
            } else if pe == 0.8 {
                0.1
            } else if pe == 0.1 {
                0.9
            } else {
                let h = pe * 0.5;
                if !h.is_finite() || h < 0.0001 {
                    self.param_on_edge = h;
                    return Ok((0, Self::bidon(p), 1.0));
                }
                h
            };
            test_invert = true;
        }
    }

    fn bidon(p: &Pnt) -> Lin {
        Lin::from_pnt_dir(*p, Dir::DX)
    }
}

// ------------------------------------------------------------------------------------------ Intersector3d

/// BRepClass3d_Intersector3d: the nearest point (W > -Tol) where a line meets a face, classified with
/// BRepClass_FaceClassifier. As in OCCT, `done` and `has_a_point` are never cleared by a later Perform, and a
/// tangent transition on a reversed face becomes In.
#[derive(Clone, Debug)]
pub struct Intersector3d {
    pub u: f64,
    pub v: f64,
    pub w: f64,
    pub pnt: Pnt,
    pub transition: TransitionOnCurve,
    pub state: State,
    pub face: Option<Face>,
    pub done: bool,
    pub has_a_point: bool,
}

impl Default for Intersector3d {
    fn default() -> Self {
        Intersector3d {
            u: 0.0,
            v: 0.0,
            w: 0.0,
            pnt: Pnt::default(),
            transition: TransitionOnCurve::Tangent,
            state: State::Unknown,
            face: None,
            done: false,
            has_a_point: false,
        }
    }
}

impl Intersector3d {
    /// Perform(L, Prm, Tol, Face)
    pub fn perform(&mut self, l: &Lin, tol: f64, face: &Face) -> Result<()> {
        let surface = BRepAdaptorSurface::new(face, true)?;
        let is_uper = surface.is_u_periodic();
        let is_vper = surface.is_v_periodic();
        let uperiod = if is_uper { surface.u_period()? } else { 0.0 };
        let vperiod = if is_vper { surface.v_period()? } else { 0.0 };
        let (u1, u2) = (surface.first_u_parameter(), surface.last_u_parameter());
        let (v1, v2) = (surface.first_v_parameter(), surface.last_v_parameter());
        let hics = LineSurfInter::perform(l, &surface)?;
        // One classifier for all the points: its 2D classifier keeps state between Performs.
        let mut c2 = FaceClassifier::new();
        self.w = REAL_LAST;
        if hics.done {
            for p in hics.points.iter().rev() {
                let (x, y) = (p.u, p.v);
                let (mut px, mut py) = (x, y);
                if is_uper {
                    let mut n1 = 0i32;
                    if x > u2 {
                        n1 = ((x - u1) / uperiod) as i32;
                    }
                    if x < u1 {
                        n1 = ((x - u2) / uperiod) as i32;
                    }
                    px = x - uperiod * n1 as f64;
                }
                if is_vper {
                    let mut n2 = 0i32;
                    if y > v2 {
                        n2 = ((y - v1) / vperiod) as i32;
                    }
                    if y < v1 {
                        n2 = ((y - v2) / vperiod) as i32;
                    }
                    py = y - vperiod * n2 as f64;
                }
                c2.perform(face, &Pnt2d::new(px, py), tol, false, 0.1)?;
                let st = c2.state();
                if (st == State::In || st == State::On) && self.w > p.w && p.w > -tol {
                    self.has_a_point = true;
                    self.u = p.u;
                    self.v = p.v;
                    self.w = p.w;
                    self.transition = p.trans;
                    self.pnt = p.p;
                    self.state = st;
                    self.face = Some(face.clone());
                    if face.orientation() == Orientation::Reversed {
                        self.transition = if self.transition == TransitionOnCurve::In {
                            TransitionOnCurve::Out
                        } else {
                            TransitionOnCurve::In
                        };
                    }
                }
                self.done = true;
            }
        }
        Ok(())
    }
}

/// BRepClass3d_SolidPassiveClassifier
#[derive(Clone, Debug)]
pub struct SolidPassiveClassifier {
    is_set: bool,
    lin: Lin,
    param: f64,
    tolerance: f64,
    state: State,
    has_intersect: bool,
    face: Option<Face>,
    intersector: Intersector3d,
}

impl Default for SolidPassiveClassifier {
    fn default() -> Self {
        SolidPassiveClassifier {
            is_set: false,
            lin: Lin::default(),
            param: 0.0,
            tolerance: 0.0,
            state: State::Unknown,
            has_intersect: false,
            face: None,
            intersector: Intersector3d::default(),
        }
    }
}

impl SolidPassiveClassifier {
    /// Reset(L, P, Tol)
    pub fn reset(&mut self, l: &Lin, tol: f64) {
        self.lin = *l;
        self.param = REAL_LAST;
        self.tolerance = tol;
        self.state = State::Unknown;
        self.is_set = true;
    }
    /// Compare(Face, Orientation)
    pub fn compare(&mut self, face: &Face) -> Result<()> {
        if !self.is_set {
            return Ok(());
        }
        self.has_intersect = false;
        self.intersector.perform(&self.lin, self.tolerance, face)?;
        if self.intersector.done && self.intersector.has_a_point {
            self.has_intersect = true;
            if self.intersector.w < self.param {
                self.param = self.intersector.w;
                self.face = self.intersector.face.clone();
                if self.param.abs() <= self.tolerance {
                    self.state = State::On;
                } else if self.intersector.transition == TransitionOnCurve::Out {
                    self.state = State::In;
                } else if self.intersector.transition == TransitionOnCurve::In {
                    self.state = State::Out;
                }
            }
        }
        Ok(())
    }
    pub fn parameter(&self) -> f64 {
        self.param
    }
    pub fn has_intersection(&self) -> bool {
        self.has_intersect
    }
    pub fn state(&self) -> State {
        self.state
    }
    pub fn face(&self) -> Option<&Face> {
        self.face.as_ref()
    }
    pub fn intersector(&self) -> &Intersector3d {
        &self.intersector
    }
}

// ------------------------------------------------------------------------------------------ SolidClassifier

/// BRepClass3d_SolidClassifier (with BRepClass3d_SClassifier).
pub struct SolidClassifier {
    pub explorer: SolidExplorer,
    state: i32,
    face: Option<Face>,
}

impl SolidClassifier {
    /// BRepClass3d_SolidClassifier(S)
    pub fn new(s: &Shape) -> Result<SolidClassifier> {
        Ok(SolidClassifier { explorer: SolidExplorer::new(s)?, state: 0, face: None })
    }

    /// BRepClass3d_SolidClassifier::Load(S)
    pub fn load(&mut self, s: &Shape) -> Result<()> {
        self.explorer = SolidExplorer::new(s)?;
        self.state = 0;
        self.face = None;
        Ok(())
    }

    /// The raw SClassifier state: 0 none, 1 rejected/faulty, 2 on, 3 in, 4 out.
    pub fn raw_state(&self) -> i32 {
        self.state
    }
    pub fn state(&self) -> State {
        match self.state {
            2 => State::On,
            3 => State::In,
            _ => State::Out,
        }
    }
    pub fn rejected(&self) -> bool {
        self.state == 1
    }
    pub fn is_on_a_face(&self) -> bool {
        self.state == 2
    }
    pub fn face(&self) -> Option<&Face> {
        self.face.as_ref()
    }

    /// Perform(P, Tol)
    pub fn perform(&mut self, p: &Pnt, tol: f64) -> Result<()> {
        self.perform_inner(p, tol, false)?;
        if self.state == 1 {
            // Standard OCCT loop rejected the point (e.g. a point on the axis of a thin spherical
            // cap, paraboloid tip, or flat cone where a ray toward the planar base has a pole/apex
            // vertex strictly behind `p` at |lp| <= parmin). Retry while ignoring faults strictly
            // behind the ray direction relative to `parmin`, restoring `param_on_edge` afterwards
            // so caller-visible explorer state stays consistent.
            let saved_pe = self.explorer.param_on_edge;
            let saved_ff = self.explorer.first_face;
            let saved_face = self.face.clone();
            self.perform_inner(p, tol, true)?;
            self.explorer.param_on_edge = saved_pe;
            if self.state == 1 {
                self.explorer.first_face = saved_ff;
                self.face = saved_face;
            }
        }
        Ok(())
    }

    fn perform_inner(&mut self, p: &Pnt, tol: f64, directional_fault: bool) -> Result<()> {
        let se = &mut self.explorer;
        if se.reject {
            self.state = 3;
            return Ok(());
        }
        {
            let mut sel = SelectorPoint { map: &se.map_ev, p: *p, stop: false };
            if se.tree.select(&mut sel)? > 0 {
                self.state = 2;
                return Ok(());
            }
        }
        self.face = None;
        self.state = 0;
        let mut faulty = true;
        let mut ind_face = 0;
        let mut l = Lin::default();
        let mut par = 0.0;
        let n_shells = se.shell_faces_cached.len();
        while faulty {
            let (flag, nl, npar) = if ind_face == 0 {
                se.first_face = 0;
                se.other_segment_from(p, l, par)?
            } else {
                se.other_segment_from(p, l, par)?
            };
            l = nl;
            par = npar;
            let cur = se.first_face;
            if cur > ind_face {
                ind_face = cur;
            } else {
                self.state = 1;
                return Ok(());
            }
            match flag {
                1 => {
                    self.state = 2;
                    return Ok(());
                }
                2 => {
                    self.state = 4;
                    return Ok(());
                }
                3 => continue,
                _ => {}
            }
            faulty = false;
            let mut parmin = REAL_LAST;
            let mut near_fault_any = REAL_LAST;
            let mut near_fault_pos = REAL_LAST;
            let mut near_fault_neg = REAL_LAST;
            let (sels, sel_ep, sel_vp) = {
                let mut sel = SelectorLine {
                    map: &se.map_ev,
                    l,
                    lc_first: -precision::p_confusion(),
                    lc_last: par,
                    ep: Vec::new(),
                    vp: Vec::new(),
                    is_valid: true,
                };
                let sels = se.tree.select(&mut sel)?;
                (sels, sel.ep, sel.vp)
            };
            let record_fault = |lp: f64, any: &mut f64, pos: &mut f64, neg: &mut f64| {
                if lp.abs() < any.abs() {
                    *any = lp;
                }
                let pconf = precision::p_confusion();
                if lp >= -pconf && lp.abs() < pos.abs() {
                    *pos = lp;
                }
                if lp <= pconf && lp.abs() < neg.abs() {
                    *neg = lp;
                }
            };
            if sels > 0 {
                let mut lv = MapOfShape::new();
                for (v, lp) in &sel_vp {
                    lv.add(v.as_shape());
                    record_fault(*lp, &mut near_fault_any, &mut near_fault_pos, &mut near_fault_neg);
                }
                if !sel_ep.is_empty() {
                    let map_ef = se.ensure_map_ef();
                    for (ee, param, lpar) in &sel_ep {
                        let ffs = map_ef.seek(ee.as_shape()).ok_or(Error::NoSuchObject("mapEF.FindFromKey"))?;
                        if ffs.len() != 2 {
                            continue;
                        }
                        let f1 = Face::from_shape_unchecked(ffs[0].clone());
                        let f2 = Face::from_shape_unchecked(ffs[1].clone());
                        let (v1, v2) = top_exp::vertices(ee, false);
                        if lv.contains(v1.as_shape()) || lv.contains(v2.as_shape()) {
                            continue;
                        }
                        let (tst, mut tran) = get_transi(&f1, &f2, ee, *param, &l)?;
                        if tst == 1 && lpar.abs() < parmin.abs() {
                            parmin = *lpar;
                            trans(parmin, &mut tran, &mut self.state);
                        } else {
                            record_fault(*lpar, &mut near_fault_any, &mut near_fault_pos, &mut near_fault_neg);
                        }
                    }
                }
            }
            'shells: for sh_idx in 0..n_shells {
                if faulty {
                    break;
                }
                let n_sh_faces = se.shell_faces_cached[sh_idx].len();
                for fi in 0..n_sh_faces {
                    if faulty {
                        break;
                    }
                    let ii = se.shell_faces_cached[sh_idx][fi].1;
                    if ii == 0 {
                        continue;
                    }
                    let add_w0 = (10.0 * tol).max(0.01 * par);
                    let min_w = -add_w0;
                    let face_pad = tol.max(se.inters[ii - 1].face_tol).max(1.0e-4) * 2.0 + 1.0e-4;
                    if let Some(ref fbb) = se.inters[ii - 1].face_bbox() {
                        if !ray3d_hits_aabb(&l, fbb, min_w, par * 10.0, face_pad) && !pnt3d_in_aabb(p, fbb, face_pad) {
                            // Preserve OCCT's `parallel` flag update for analytic planes/cylinders when skipping.
                            se.inters[ii - 1].update_parallel_if_skipped(&l);
                            continue;
                        }
                    }
                    let mut add_w = add_w0;
                    let boxf = se.inters[ii - 1].bounding();
                    if !boxf.is_void() && !boxf.is_whole() {
                        add_w = add_w.max(get_add_to_param(&l, par, &boxf));
                    }
                    let max_w = (par * 10.0).min(par + add_w);
                    se.inters[ii - 1].perform(&l, min_w, max_w)?;
                    let it = &se.inters[ii - 1];
                    if it.is_done() {
                        if it.nb_pnt() == 0 && it.is_parallel() {
                            let f = &se.shell_faces_cached[sh_idx][fi].0;
                            let bas = BRepAdaptorSurface::new(f, false)?;
                            let ta = bas.transformed_adaptor()?;
                            let proj_hit: Option<(f64, f64, f64)> =
                                match ExtPS::new(p, &ta, precision::p_confusion(), precision::p_confusion()) {
                                    Ok(proj) => {
                                        if proj.is_done() && proj.nb_ext()? > 0 {
                                            let mut indmin = 0;
                                            let mut d = REAL_LAST;
                                            for i in 1..=proj.nb_ext()? {
                                                if proj.square_distance(i)? < d {
                                                    d = proj.square_distance(i)?;
                                                    indmin = i;
                                                }
                                            }
                                            if indmin > 0 {
                                                let (au, av) = proj.point(indmin)?.parameter();
                                                Some((au, av, d))
                                            } else {
                                                None
                                            }
                                        } else {
                                            None
                                        }
                                    }
                                    Err(occt_extrema::Error::NotImplemented(_)) => {
                                        let (fu1, fu2, fv1, fv2) = occt_bnd::brep_bnd_lib::uv_bounds(f)
                                            .unwrap_or((
                                                ta.first_u_parameter(),
                                                ta.last_u_parameter(),
                                                ta.first_v_parameter(),
                                                ta.last_v_parameter(),
                                            ));
                                        nearest_point_on_surface_fallback(
                                            p,
                                            &ta,
                                            fu1,
                                            fu2,
                                            fv1,
                                            fv2,
                                            precision::p_confusion(),
                                            precision::p_confusion(),
                                        )?
                                        .map(|(au, av, _, d)| (au, av, d))
                                    }
                                    Err(e) => return Err(e.into()),
                                };
                            if let Some((au, av, d)) = proj_hit {
                                if d <= tol * tol {
                                    let st = se.inters[ii - 1].classify_uv_point(&Pnt2d::new(au, av))?;
                                    if st == State::In || st == State::On {
                                        self.state = 2;
                                        self.face = Some(se.shell_faces_cached[sh_idx][fi].0.clone());
                                        parmin = 0.0;
                                        break;
                                    }
                                }
                            }
                        }
                        let it = &se.inters[ii - 1];
                        for i in 1..=it.nb_pnt() {
                            if it.w_parameter(i).abs() < parmin.abs() - precision::p_confusion() {
                                parmin = it.w_parameter(i);
                                let st = it.state(i);
                                if parmin.abs() <= tol {
                                    self.state = 2;
                                    self.face = Some(se.shell_faces_cached[sh_idx][fi].0.clone());
                                    break;
                                } else if st == State::In {
                                    let mut tran = it.transition(i);
                                    if tran == TransitionOnCurve::Tangent {
                                        continue;
                                    }
                                    trans(parmin, &mut tran, &mut self.state);
                                    self.face = Some(se.shell_faces_cached[sh_idx][fi].0.clone());
                                } else if st == State::On {
                                    faulty = true;
                                    break;
                                }
                            }
                        }
                        if self.state == 2 {
                            break;
                        }
                    } else {
                        self.state = 1;
                    }
                }
                if self.state == 2 {
                    break 'shells;
                }
            }
            let near_fault = if directional_fault {
                if parmin >= 0.0 { near_fault_pos } else { near_fault_neg }
            } else {
                near_fault_any
            };
            if near_fault != REAL_LAST && parmin.abs() >= near_fault.abs() - precision::p_confusion() {
                faulty = true;
            }
        }
        Ok(())
    }

    /// PerformInfinitePoint(Tol)
    pub fn perform_infinite_point(&mut self) -> Result<()> {
        let se = &mut self.explorer;
        if se.reject {
            self.state = 3;
            return Ok(());
        }
        let mut rng = BullardGenerator::default();
        self.face = None;
        self.state = 2;
        let faces: Vec<(Face, usize)> = se.shell_faces_cached.iter().flatten().cloned().collect();
        let n_shells = se.shell_faces_cached.len();
        for _itry in 0..10 {
            for (af, a_ii) in &faces {
                if *a_ii == 0 {
                    continue;
                }
                let mut a_state = State::Out;
                let mut a_trans = TransitionOnCurve::Tangent;
                let a_param = 0.1 + 0.8 * rng.next_real();
                let Some((apoint, au, av, _, _)) = SolidExplorer::find_a_point_in_the_face(af, a_param)? else {
                    continue;
                };
                let Some(dn) = face_normal(af, au, av)? else {
                    continue;
                };
                let lin = Lin::from_pnt_dir(apoint, dn.reversed());
                let mut parmin = REAL_LAST;
                for sh_idx in 0..n_shells {
                    let n_sh_faces = se.shell_faces_cached[sh_idx].len();
                    for fi in 0..n_sh_faces {
                        let ii = se.shell_faces_cached[sh_idx][fi].1;
                        if ii == 0 {
                            continue;
                        }
                        let face_pad = se.inters[ii - 1].face_tol.max(1.0e-4) * 2.0 + 1.0e-4;
                        if let Some(ref fbb) = se.inters[ii - 1].face_bbox() {
                            if !ray3d_hits_aabb(&lin, fbb, -REAL_LAST, parmin, face_pad) {
                                continue;
                            }
                        }
                        se.inters[ii - 1].perform(&lin, -REAL_LAST, parmin)?;
                        let it = &se.inters[ii - 1];
                        if it.is_done() && it.nb_pnt() > 0 {
                            let mut imin = 1;
                            for i in 2..=it.nb_pnt() {
                                if it.w_parameter(i) < it.w_parameter(imin) {
                                    imin = i;
                                }
                            }
                            parmin = it.w_parameter(imin);
                            a_state = it.state(imin);
                            a_trans = it.transition(imin);
                        }
                    }
                }
                if a_state == State::In {
                    if a_trans == TransitionOnCurve::Out {
                        self.state = 3;
                        return Ok(());
                    } else if a_trans == TransitionOnCurve::In {
                        self.state = 4;
                        return Ok(());
                    }
                }
            }
        }
        Ok(())
    }
}

/// IntCurvesFace_Intersector::InternalCall's 2D classification tolerances with UseBToler: (mintol2d, maxtol2d,
/// maxtol3d) from the face's and its edges' tolerances through the surface resolution (`res`, the larger of the U
/// and V resolutions of a 3D length), never below `tol`.
pub fn boundary_tolerances<E>(
    face: &Face,
    res: impl Fn(f64) -> std::result::Result<f64, E>,
    tol: f64,
) -> std::result::Result<(f64, f64, f64), E> {
    let mut mintol3d = bt::tolerance_face(face);
    let mut maxtol3d = mintol3d;
    let mut exp = Explorer::new(face.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
    while exp.more() {
        let curtol = bt::tolerance_edge(&Edge::from_shape_unchecked(exp.current().clone()));
        mintol3d = mintol3d.min(curtol);
        maxtol3d = maxtol3d.max(curtol);
        exp.next();
    }
    Ok((res(mintol3d)?.max(tol), res(maxtol3d)?.max(tol), maxtol3d))
}

/// The UseBToler classification of one hit: OUT at the boundary tolerance of the closest edges is looked at again
/// with the largest edge tolerance, and kept ON only when an edge's 3D curve passes within it.
pub fn classify_with_boundary_tolerance(
    face: &Face,
    topol: &mut TopolTool,
    puv: &Pnt2d,
    p3d: &Pnt,
    tols: (f64, f64, f64),
    additional: &mut Option<TopolTool>,
) -> Result<State> {
    let (mintol2d, maxtol2d, maxtol3d) = tols;
    let mut st = topol.classify(puv, mintol2d)?;
    if st == State::Out && maxtol2d > mintol2d {
        let add = additional.get_or_insert_with(|| TopolTool::new(face));
        st = add.classify(puv, maxtol2d)?;
        if st == State::On {
            st = State::Out;
            let mut exp = Explorer::new(face.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
            while exp.more() {
                let e = Edge::from_shape_unchecked(exp.current().clone());
                exp.next();
                let Ok((Some(c), f, l)) = bt::curve_transformed(&e) else { continue };
                if let Ok(proj) = occt_extrema::geom_api::ProjectPointOnCurve::with_range(p3d, &c, f, l) {
                    if proj.nb_points() > 0 && proj.lower_distance()? <= maxtol3d {
                        st = State::On;
                        break;
                    }
                }
            }
        }
    }
    Ok(st)
}
