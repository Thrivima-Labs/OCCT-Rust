//! BRepExtrema (ModelingAlgorithms/TKTopAlgo/BRepExtrema): the minimum distance between two shapes.
//!
//! Ported files: BRepExtrema_SupportType.hxx, BRepExtrema_SolutionElem.hxx, BRepExtrema_ExtPC.cxx,
//! BRepExtrema_ExtPF.cxx, BRepExtrema_ExtCC.cxx, BRepExtrema_ExtCF.cxx, BRepExtrema_ExtFF.cxx,
//! BRepExtrema_DistanceSS.cxx/.hxx, BRepExtrema_DistShapeShape.cxx/.hxx (single-threaded execution of OCCT's task
//! split, which the results depend on: `DistShapeShape::set_nb_threads` gives the thread pool size OCCT's
//! OSD_ThreadPool::DefaultPool() would report). BRepExtrema_Poly (meshes), the proximity / self-intersection tools
//! and the triangle sets are not ported: shapes here carry no triangulation.
//!
//! The point/curve, point/surface, curve/curve, curve/surface and surface/surface extrema are occt-extrema's
//! Extrema_ExtPC and this crate's ExtPS / ExtCC / ExtCS / ExtSS; the face and solid classifiers are occt-classify's;
//! BRepBndLib::Add is `brep_bnd::add` (occt-bnd's, with every surface kind's box).

use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface, CurveAdaptor, SurfaceAdaptor};
use occt_bnd::BndBox;
use occt_classify::brep_class::FaceClassifier;
use occt_classify::fclass2d::FClass2d;
use occt_extrema::{ExtPC as ExtremaExtPC, POnCurv, POnSurf};
use occt_geom::{Curve, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface, Shape as Cont, Surface};
use occt_gp::{precision, Pnt, Pnt2d};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Face, IndexedMapOfShape, Shape, ShapeEnum, State, Vertex};
use std::sync::Arc;

use crate::curve::AdCurve;
use crate::ext_cc::ExtCC as ExtremaExtCC;
use crate::ext_cs::ExtCS as ExtremaExtCS;
use crate::ext_ps::ExtPS as ExtremaExtPS;
use crate::ext_ss::ExtSS as ExtremaExtSS;
use crate::gen_ext_ps::{ExtAlgo, ExtFlag};
use crate::{Error, Result};

fn cls(e: occt_classify::Error) -> Error {
    match e {
        occt_classify::Error::NotImplemented(m) => Error::NotImplemented(m),
        e => Error::Classify(e),
    }
}
fn bld(e: occt_brepbuilder::Error) -> Error {
    match e {
        occt_brepbuilder::Error::NotImplemented(m) => Error::NotImplemented(m),
        occt_brepbuilder::Error::NotDone(m) => Error::NotDone(m),
        occt_brepbuilder::Error::Construction(m) => Error::Construction(m),
        occt_brepbuilder::Error::Domain(m) => Error::Domain(m),
        _ => Error::Failure("occt-brepbuilder"),
    }
}

// ------------------------------------------------------------------------------------------------ SolutionElem

/// BRepExtrema_SupportType.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SupportType {
    IsVertex = 0,
    IsOnEdge = 1,
    IsInFace = 2,
}

/// BRepExtrema_SolutionElem: a point of a solution on one shape and the sub-shape it lies on.
#[derive(Clone, Debug)]
pub struct SolutionElem {
    dist: f64,
    point: Pnt,
    kind: SupportType,
    support: Shape,
    par1: f64,
    par2: f64,
}

impl SolutionElem {
    fn vertex(dist: f64, point: Pnt, v: &Vertex) -> Self {
        SolutionElem { dist, point, kind: SupportType::IsVertex, support: v.as_shape().clone(), par1: 0., par2: 0. }
    }
    fn edge(dist: f64, point: Pnt, e: &Edge, t: f64) -> Self {
        SolutionElem { dist, point, kind: SupportType::IsOnEdge, support: e.as_shape().clone(), par1: t, par2: 0. }
    }
    fn face(dist: f64, point: Pnt, f: &Face, u: f64, v: f64) -> Self {
        SolutionElem { dist, point, kind: SupportType::IsInFace, support: f.as_shape().clone(), par1: u, par2: v }
    }
    pub fn dist(&self) -> f64 {
        self.dist
    }
    pub fn point(&self) -> Pnt {
        self.point
    }
    pub fn support_kind(&self) -> SupportType {
        self.kind
    }
    /// The vertex, edge or face the point lies on.
    pub fn support(&self) -> &Shape {
        &self.support
    }
    pub fn edge_parameter(&self) -> f64 {
        self.par1
    }
    pub fn face_parameter(&self) -> (f64, f64) {
        (self.par1, self.par2)
    }
}

// ------------------------------------------------------------------------------------------------ BRepExtrema_Ext*

fn edge_curve(e: &Edge) -> Result<AdCurve> {
    AdCurve::new(CurveAdaptor::BRep(Box::new(BRepAdaptorCurve::new(e)?)))
}

/// `std::min(BRep_Tool::Tolerance(E), Confusion)` then `std::max(C.Resolution(Tol), PConfusion)`.
fn edge_tol(e: &Edge, c: &AdCurve) -> Result<f64> {
    let t = bt::tolerance_edge(e).min(precision::confusion());
    let r = c.adaptor().resolution(t)?;
    Ok(if r < precision::p_confusion() { precision::p_confusion() } else { r })
}

/// BRepExtrema_ExtPC: Extrema_ExtPC between a point and an edge's BRepAdaptor_Curve on the edge's range.
pub struct ExtPC {
    done: bool,
    sq: Vec<f64>,
    pts: Vec<POnCurv>,
}

impl ExtPC {
    /// BRepExtrema_ExtPC(V, E).
    pub fn new(v: &Vertex, e: &Edge) -> Result<ExtPC> {
        Self::with_point(&bt::pnt(v), e)
    }
    /// The same with the vertex's point given (BRepExtrema builds vertices on the fly for PERFORM_C0).
    pub fn with_point(p: &Pnt, e: &Edge) -> Result<ExtPC> {
        if !bt::is_geometric_edge(e) {
            return Ok(ExtPC { done: false, sq: vec![], pts: vec![] });
        }
        let hc = edge_curve(e)?;
        let tol = edge_tol(e, &hc)?;
        let (u1, u2) = bt::range(e);
        let mut x = ExtremaExtPC::initialized(&hc, u1, u2, tol)?;
        x.perform(p)?;
        let done = x.is_done();
        let (mut sq, mut pts) = (vec![], vec![]);
        if done {
            for i in 1..=x.nb_ext()? {
                sq.push(x.square_distance(i)?);
                pts.push(x.point(i)?);
            }
        }
        Ok(ExtPC { done, sq, pts })
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtPC::NbExt"));
        }
        Ok(self.sq.len() as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        self.sq.get((n - 1) as usize).copied().ok_or(Error::OutOfRange("BRepExtrema_ExtPC::SquareDistance"))
    }
    pub fn parameter(&self, n: i32) -> Result<f64> {
        Ok(self.pts.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtPC::Parameter"))?.parameter())
    }
    pub fn point(&self, n: i32) -> Result<Pnt> {
        Ok(self.pts.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtPC::Point"))?.value())
    }
}

/// BRepTools::UVBounds(F).
fn uv_bounds(f: &Face) -> Result<(f64, f64, f64, f64)> {
    Ok(occt_bnd::brep_bnd_lib::uv_bounds(f)?)
}

/// BRepExtrema_ExtPF: Extrema_ExtPS on the face's unrestricted BRepAdaptor_Surface over its UV bounds, keeping
/// the solutions BRepClass_FaceClassifier finds IN or ON the face.
pub struct ExtPF {
    sq: Vec<f64>,
    pts: Vec<POnSurf>,
    done: bool,
}

impl ExtPF {
    /// BRepExtrema_ExtPF(V, F, Flag, Algo).
    pub fn new(v: &Vertex, f: &Face, flag: ExtFlag, algo: ExtAlgo) -> Result<ExtPF> {
        Self::with_point(&bt::pnt(v), f, flag, algo)
    }
    /// The same with the vertex's point given.
    pub fn with_point(p: &Pnt, f: &Face, flag: ExtFlag, algo: ExtAlgo) -> Result<ExtPF> {
        let surf = BRepAdaptorSurface::new(f, false)?.to_surface();
        let tol = bt::tolerance_face(f).min(precision::confusion());
        let tu = surf.u_resolution(tol)?.max(precision::p_confusion());
        let tv = surf.v_resolution(tol)?.max(precision::p_confusion());
        let (u1, u2, v1, v2) = uv_bounds(f)?;
        let mut x = ExtremaExtPS::empty(&surf);
        x.set_flag(flag);
        x.set_algo(algo);
        x.initialize(&surf, u1, u2, v1, v2, tu, tv)?;
        let mut r = ExtPF { sq: vec![], pts: vec![], done: false };
        x.perform(p)?;
        r.done = x.is_done();
        if r.done {
            let mut classifier = FaceClassifier::new();
            let ftol = bt::tolerance_face(f);
            for i in 1..=x.nb_ext()? {
                let pt = x.point(i)?;
                let (u, v) = pt.parameter();
                classifier.perform(f, &Pnt2d::new(u, v), ftol, false, 0.1).map_err(cls)?;
                let st = classifier.state();
                if st == State::On || st == State::In {
                    r.sq.push(x.square_distance(i)?);
                    r.pts.push(pt);
                }
            }
        }
        Ok(r)
    }
    /// IsDone: Extrema_ExtPS's.
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> i32 {
        self.sq.len() as i32
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        self.sq.get((n - 1) as usize).copied().ok_or(Error::OutOfRange("BRepExtrema_ExtPF::SquareDistance"))
    }
    pub fn parameter(&self, n: i32) -> Result<(f64, f64)> {
        Ok(self.pts.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtPF::Parameter"))?.parameter())
    }
    pub fn point(&self, n: i32) -> Result<Pnt> {
        Ok(self.pts.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtPF::Point"))?.value())
    }
}

/// BRepExtrema_ExtCC: Extrema_ExtCC between two edges' BRepAdaptor_Curves on their ranges.
pub struct ExtCC {
    done: bool,
    parallel: bool,
    sq: Vec<f64>,
    pts: Vec<(POnCurv, POnCurv)>,
    /// TrimmedSquareDistances (dist11, dist12, dist21, dist22) and the end points.
    pub trimmed: ([f64; 4], [Pnt; 4]),
}

impl ExtCC {
    /// BRepExtrema_ExtCC(E1, E2).
    pub fn new(e1: &Edge, e2: &Edge) -> Result<ExtCC> {
        let mut r = ExtCC { done: false, parallel: false, sq: vec![], pts: vec![], trimmed: ([0.; 4], [Pnt::default(); 4]) };
        if !bt::is_geometric_edge(e2) || !bt::is_geometric_edge(e1) {
            return Ok(r);
        }
        let c2 = edge_curve(e2)?;
        let tol2 = edge_tol(e2, &c2)?;
        let (v1, v2) = bt::range(e2);
        let c1 = edge_curve(e1)?;
        let tol1 = edge_tol(e1, &c1)?;
        let (u1, u2) = bt::range(e1);
        let x = ExtremaExtCC::with_ranges(&c1, &c2, u1, u2, v1, v2, tol1, tol2)?;
        r.done = x.is_done();
        if r.done {
            r.parallel = x.is_parallel()?;
            let n = x.nb_ext()?;
            for i in 1..=n {
                r.sq.push(x.square_distance(i)?);
            }
            if !r.parallel {
                for i in 1..=n {
                    r.pts.push(x.points(i)?);
                }
            }
        }
        r.trimmed = x.trimmed_square_distances();
        Ok(r)
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCC::IsParallel"));
        }
        Ok(self.parallel)
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCC::NbExt"));
        }
        Ok(self.sq.len() as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        self.sq.get((n - 1) as usize).copied().ok_or(Error::OutOfRange("BRepExtrema_ExtCC::SquareDistance"))
    }
    fn pt(&self, n: i32) -> Result<&(POnCurv, POnCurv)> {
        self.pts.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtCC::Points"))
    }
    pub fn parameter_on_e1(&self, n: i32) -> Result<f64> {
        Ok(self.pt(n)?.0.parameter())
    }
    pub fn point_on_e1(&self, n: i32) -> Result<Pnt> {
        Ok(self.pt(n)?.0.value())
    }
    pub fn parameter_on_e2(&self, n: i32) -> Result<f64> {
        Ok(self.pt(n)?.1.parameter())
    }
    pub fn point_on_e2(&self, n: i32) -> Result<Pnt> {
        Ok(self.pt(n)?.1.value())
    }
}

/// `std::min(Tol, Confusion)`, then the smaller of the U / V resolutions, at least PConfusion.
fn face_res_tol(f: &Face, s: &SurfaceAdaptor) -> Result<f64> {
    let t = bt::tolerance_face(f).min(precision::confusion());
    let t = s.u_resolution(t)?.min(s.v_resolution(t)?);
    Ok(t.max(precision::p_confusion()))
}

/// BRepExtrema_ExtCF: Extrema_ExtCS between an edge and a face's restricted BRepAdaptor_Surface, keeping the
/// solutions BRepTopAdaptor_FClass2d finds IN or ON the face.
pub struct ExtCF {
    done: bool,
    parallel: bool,
    sq: Vec<f64>,
    pc: Vec<POnCurv>,
    ps: Vec<POnSurf>,
}

impl ExtCF {
    /// BRepExtrema_ExtCF(E, F).
    pub fn new(e: &Edge, f: &Face) -> Result<ExtCF> {
        let mut r = ExtCF { done: false, parallel: false, sq: vec![], pc: vec![], ps: vec![] };
        let surf = BRepAdaptorSurface::new(f, true)?.to_surface();
        if !bt::is_geometric_edge(e) {
            return Ok(r);
        }
        let ac = edge_curve(e)?;
        let tol_s = face_res_tol(f, &surf)?;
        let tol_c = edge_tol(e, &ac)?;
        let (u1, u2, v1, v2) = uv_bounds(f)?;
        let mut x = ExtremaExtCS::initialize(&surf, u1, u2, v1, v2, tol_c, tol_s)?;
        let (c1, c2) = bt::range(e);
        let curv = edge_curve(e)?;
        x.perform(&curv, c1, c2)?;
        r.done = x.is_done();
        if !r.done {
            return Ok(r);
        }
        r.parallel = x.is_parallel()?;
        if r.parallel {
            r.sq.push(x.square_distance(1)?);
        } else {
            let classifier = FClass2d::new(f, bt::tolerance_face(f)).map_err(cls)?;
            for i in 1..=x.nb_ext()? {
                let (p1, p2) = x.points(i)?;
                let (u, v) = p2.parameter();
                let st = classifier.perform(&Pnt2d::new(u, v), false).map_err(cls)?;
                if st == State::On || st == State::In {
                    r.sq.push(x.square_distance(i)?);
                    r.pc.push(p1);
                    r.ps.push(p2);
                }
            }
        }
        Ok(r)
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> bool {
        self.parallel
    }
    pub fn nb_ext(&self) -> i32 {
        self.sq.len() as i32
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        self.sq.get((n - 1) as usize).copied().ok_or(Error::OutOfRange("BRepExtrema_ExtCF::SquareDistance"))
    }
    pub fn parameter_on_edge(&self, n: i32) -> Result<f64> {
        Ok(self.pc.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtCF::ParameterOnEdge"))?.parameter())
    }
    pub fn point_on_edge(&self, n: i32) -> Result<Pnt> {
        Ok(self.pc.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtCF::PointOnEdge"))?.value())
    }
    pub fn parameter_on_face(&self, n: i32) -> Result<(f64, f64)> {
        Ok(self.ps.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtCF::ParameterOnFace"))?.parameter())
    }
    pub fn point_on_face(&self, n: i32) -> Result<Pnt> {
        Ok(self.ps.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtCF::PointOnFace"))?.value())
    }
}

/// BRepExtrema_ExtFF: Extrema_ExtSS between two faces' restricted BRepAdaptor_Surfaces, keeping the solutions
/// BRepClass_FaceClassifier finds IN or ON both faces.
pub struct ExtFF {
    done: bool,
    parallel: bool,
    sq: Vec<f64>,
    p1: Vec<POnSurf>,
    p2: Vec<POnSurf>,
}

impl ExtFF {
    /// BRepExtrema_ExtFF(F1, F2).
    pub fn new(f1: &Face, f2: &Face) -> Result<ExtFF> {
        let mut r = ExtFF { done: false, parallel: false, sq: vec![], p1: vec![], p2: vec![] };
        let s2 = BRepAdaptorSurface::new(f2, true)?.to_surface();
        let tol = face_res_tol(f2, &s2)?;
        let b2 = uv_bounds(f2)?;
        let s1 = BRepAdaptorSurface::new(f1, true)?.to_surface();
        let tol1 = face_res_tol(f1, &s1)?;
        let b1 = uv_bounds(f1)?;
        let x = ExtremaExtSS::with_ranges(&s1, &s2, [b1.0, b1.1, b1.2, b1.3], [b2.0, b2.1, b2.2, b2.3], tol1, tol)?;
        r.done = x.is_done();
        if !r.done {
            return Ok(r);
        }
        r.parallel = x.is_parallel()?;
        if r.parallel {
            r.sq.push(x.square_distance(1)?);
        } else {
            let mut classifier = FaceClassifier::new();
            let tol2 = bt::tolerance_face(f2);
            for i in 1..=x.nb_ext()? {
                let (p1, p2) = x.points(i)?;
                let (u, v) = p1.parameter();
                // OCCT classifies on F1 with the parametric tolerance Tol1, on F2 with the face's tolerance.
                classifier.perform(f1, &Pnt2d::new(u, v), tol1, false, 0.1).map_err(cls)?;
                let st1 = classifier.state();
                if st1 == State::On || st1 == State::In {
                    let (u, v) = p2.parameter();
                    classifier.perform(f2, &Pnt2d::new(u, v), tol2, false, 0.1).map_err(cls)?;
                    let st2 = classifier.state();
                    if st2 == State::On || st2 == State::In {
                        r.sq.push(x.square_distance(i)?);
                        r.p1.push(p1);
                        r.p2.push(p2);
                    }
                }
            }
        }
        Ok(r)
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> bool {
        self.parallel
    }
    pub fn nb_ext(&self) -> i32 {
        self.sq.len() as i32
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        self.sq.get((n - 1) as usize).copied().ok_or(Error::OutOfRange("BRepExtrema_ExtFF::SquareDistance"))
    }
    pub fn parameter_on_face1(&self, n: i32) -> Result<(f64, f64)> {
        Ok(self.p1.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtFF::ParameterOnFace1"))?.parameter())
    }
    pub fn parameter_on_face2(&self, n: i32) -> Result<(f64, f64)> {
        Ok(self.p2.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtFF::ParameterOnFace2"))?.parameter())
    }
    pub fn point_on_face1(&self, n: i32) -> Result<Pnt> {
        Ok(self.p1.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtFF::PointOnFace1"))?.value())
    }
    pub fn point_on_face2(&self, n: i32) -> Result<Pnt> {
        Ok(self.p2.get((n - 1) as usize).ok_or(Error::OutOfRange("BRepExtrema_ExtFF::PointOnFace2"))?.value())
    }
}

// ------------------------------------------------------------------------------------------------ DistanceSS

type Seq = Vec<SolutionElem>;

/// TRI_SOLUTION: true when no stored solution point is within Precision::Confusion of `pt`.
fn tri_solution(seq: &Seq, pt: &Pnt) -> bool {
    for s in seq {
        let d = s.point.distance(pt);
        if d <= precision::confusion() {
            return false;
        }
    }
    true
}

/// MIN_SOLUTION.
fn min_solution(s1: &Seq, s2: &Seq, dst_ref: f64, eps: f64, o1: &mut Seq, o2: &mut Seq) {
    for (a, b) in s1.iter().zip(s2.iter()) {
        if (a.dist - dst_ref).abs() < eps {
            o1.push(a.clone());
            o2.push(b.clone());
        }
    }
}

/// isOnBoundary.
fn is_on_boundary(e: &Edge, sol: &Pnt, param: f64, ptol: f64) -> Result<bool> {
    let mut it = occt_topo::topods::Iterator::of(e.as_shape());
    while it.more() {
        let v = Vertex::from_shape_unchecked(it.value().clone());
        let vp = bt::parameter(&v, e)?;
        if (vp - param).abs() < ptol && bt::pnt(&v).distance(sol) < bt::tolerance_vertex(&v) {
            return Ok(true);
        }
        it.next();
    }
    Ok(false)
}

/// The eight corners of a box in TRIM_INFINIT_EDGE / TRIM_INFINIT_FACE's order.
fn box_corners(b: &BndBox) -> Result<[Pnt; 8]> {
    let (xmin, ymin, zmin, xmax, ymax, zmax) = b.get().map_err(|_| Error::Construction("Bnd_Box is void"))?;
    Ok([
        Pnt::new(xmin, ymin, zmin),
        Pnt::new(xmin, ymax, zmin),
        Pnt::new(xmin, ymax, zmax),
        Pnt::new(xmin, ymin, zmax),
        Pnt::new(xmax, ymax, zmin),
        Pnt::new(xmax, ymax, zmax),
        Pnt::new(xmax, ymin, zmax),
        Pnt::new(xmax, ymin, zmin),
    ])
}

/// TRIM_INFINIT_EDGE: replaces an edge on an infinite curve by one trimmed to the other edge's box.
fn trim_infinit_edge(s1: &Edge, s2: &Edge) -> Result<(Option<Edge>, bool, bool)> {
    if bt::degenerated(s1) || bt::degenerated(s2) {
        return Ok((None, false, false));
    }
    let (c1, _, f1, l1) = curve_of(s1)?;
    let (c2, _, f2, l2) = curve_of(s2)?;
    let inf = precision::is_infinite;
    if inf(f1) && inf(l1) && inf(f2) && inf(l2) {
        return Ok((None, false, false));
    }
    let (mut umin, mut umax) = (0., 0.);
    let (mut bumin, mut bumax) = (false, false);
    let (mut t1, mut t2) = (false, false);
    let pc: HCurve;
    if c1.is_some() && (inf(f1) || inf(l1)) {
        pc = c1.clone().unwrap();
        t1 = true;
        if !inf(f1) {
            bumin = true;
            umin = f1;
        } else if !inf(l1) {
            bumax = true;
            umax = l1;
        }
    } else if c2.is_some() && (inf(f2) || inf(l2)) {
        pc = c2.clone().unwrap();
        t2 = true;
        if !inf(f2) {
            bumin = true;
            umin = f2;
        } else if !inf(l2) {
            bumax = true;
            umax = l2;
        }
    } else {
        return Ok((None, false, false));
    }
    let mut ebox = BndBox::new();
    if t1 {
        crate::brep_bnd::add(s2.as_shape(), &mut ebox)?;
    }
    if t2 {
        crate::brep_bnd::add(s1.as_shape(), &mut ebox)?;
    }
    let pts = box_corners(&ebox)?;
    let mut arr = [0.0; 8];
    for i in 0..8 {
        // GeomAPI_ProjectPointOnCurve(P, C) then Perform(P_i) on the same curve and range.
        let proj = occt_extrema::geom_api::ProjectPointOnCurve::new(&pts[i], &pc)?;
        arr[i] = proj.lower_distance_parameter()?;
    }
    if !bumin {
        umin = arr[0];
    }
    if !bumax {
        umax = arr[0];
    }
    for &u in &arr {
        if u < umin {
            umin = u;
        } else if u > umax {
            umax = u;
        }
    }
    let tol = if t1 {
        bt::tolerance_edge(s1)
    } else if t2 {
        bt::tolerance_edge(s2)
    } else {
        precision::confusion()
    };
    let eps_u = GeomAdaptorCurve::new(&pc)?.resolution(3. * tol);
    if (umin - umax).abs() < eps_u {
        umin -= eps_u;
        umax += eps_u;
    }
    let tc: HCurve = Arc::new(Curve::Trimmed(occt_geom::TrimmedCurve::new(pc, umin, umax, true, true)?));
    let me = occt_brepbuilder::make_edge::MakeEdge::curve(&tc).map_err(bld)?;
    let e = me.edge().map_err(bld)?.clone();
    Ok((Some(e), t1, t2))
}

/// BRep_Tool::Curve(E, First, Last): the edge's 3D curve moved by its location.
fn curve_of(e: &Edge) -> Result<(Option<HCurve>, (), f64, f64)> {
    let (c, f, l) = bt::curve_transformed(e)?;
    Ok((c, (), f, l))
}

/// TRIM_INFINIT_FACE: replaces a face on an infinite surface by one trimmed to the edge's box.
fn trim_infinit_face(s1: &Shape, s2: &Shape) -> Result<Option<Face>> {
    let (e, f) = match (s1.shape_type(), s2.shape_type()) {
        (ShapeEnum::Edge, ShapeEnum::Face) => (Edge::from_shape_unchecked(s1.clone()), Face::from_shape_unchecked(s2.clone())),
        (ShapeEnum::Face, ShapeEnum::Edge) => (Edge::from_shape_unchecked(s2.clone()), Face::from_shape_unchecked(s1.clone())),
        _ => return Ok(None),
    };
    if bt::degenerated(&e) {
        return Ok(None);
    }
    let psurf = match bt::surface_transformed(&f)? {
        Some(s) => s,
        None => return Err(Error::NotImplemented("TRIM_INFINIT_FACE: face without a surface")),
    };
    let restrict = bt::natural_restriction(&f);
    let inf = precision::is_infinite;
    let (mut umin, mut umax, mut vmin, mut vmax) = (f64::MAX, -f64::MAX, f64::MAX, -f64::MAX);
    let (mut bumin, mut bumax, mut bvmin, mut bvmax) = (false, false, false, false);
    let mut is_trim = false;
    if restrict {
        let (u1, u2, v1, v2) = psurf.bounds();
        if inf(u1) {
            is_trim = true;
        } else {
            umin = u1;
            bumin = true;
        }
        if inf(u2) {
            is_trim = true;
        } else {
            umax = u2;
            bumax = true;
        }
        if inf(v1) {
            is_trim = true;
        } else {
            vmin = v1;
            bvmin = true;
        }
        if inf(v2) {
            is_trim = true;
        } else {
            vmax = v2;
            bvmax = true;
        }
    } else {
        let (u1, u2, v1, v2) = uv_bounds(&f)?;
        if inf(u1) && inf(u2) && inf(v1) && inf(v2) {
            is_trim = true;
        }
    }
    if !is_trim {
        return Ok(None);
    }
    let mut ebox = BndBox::new();
    crate::brep_bnd::add(e.as_shape(), &mut ebox)?;
    if ebox.is_whole() {
        return Ok(None);
    }
    let pts = box_corners(&ebox)?;
    // arrU / arrV are uninitialised in OCCT where a projection is not done; the oracle keeps such cases out.
    let mut au = [0.0; 8];
    let mut av = [0.0; 8];
    let mut proj = crate::ext_ps::ProjectPointOnSurf::new(&pts[0], &psurf, ExtAlgo::Grad)?;
    for i in 0..8 {
        if i > 0 {
            proj.perform(&pts[i])?;
        }
        if proj.is_done() {
            let (u, v) = proj.lower_distance_parameters()?;
            au[i] = u;
            av[i] = v;
        } else {
            return Err(Error::NotImplemented("TRIM_INFINIT_FACE: projection not done (uninitialised in OCCT)"));
        }
    }
    if !bumin {
        umin = au[0];
    }
    if !bumax {
        umax = au[0];
    }
    if !bvmin {
        vmin = av[0];
    }
    if !bvmax {
        vmax = av[0];
    }
    for i in 0..8 {
        let u = au[i];
        if u < umin {
            umin = u;
        } else if u > umax {
            umax = u;
        }
        let v = av[i];
        if v < vmin {
            vmin = v;
        } else if v > vmax {
            vmax = v;
        }
    }
    let gas = GeomAdaptorSurface::new(&psurf)?;
    let tol = bt::tolerance_face(&f);
    let eps_u = gas.u_resolution(3. * tol);
    if (umin - umax).abs() < eps_u {
        umin -= eps_u;
        umax += eps_u;
    }
    let eps_v = gas.v_resolution(3. * tol);
    if (vmin - vmax).abs() < eps_v {
        vmin -= eps_v;
        vmax += eps_v;
    }
    let ts: HSurface = Arc::new(Surface::RectangularTrimmed(occt_geom::RectangularTrimmedSurface::new(
        psurf, umin, umax, vmin, vmax, true, true,
    )?));
    let mf = occt_brepbuilder::make_face::MakeFace::surface(&ts, precision::confusion()).map_err(bld)?;
    Ok(Some(mf.face_result().map_err(bld)?.clone()))
}

/// BRepExtrema_DistanceSS: the minimum distance between two sub-shapes (vertex, edge or face), improving on a
/// reference distance.
pub struct DistanceSS {
    seq1: Seq,
    seq2: Seq,
    dst_ref: f64,
    modif: bool,
    eps: f64,
    flag: ExtFlag,
    algo: ExtAlgo,
}

impl DistanceSS {
    /// BRepExtrema_DistanceSS(S1, S2, B1, B2, DstRef, Deflection, ExtFlag, ExtAlgo).
    pub fn new(s1: &Shape, s2: &Shape, b1: &BndBox, b2: &BndBox, dst_ref: f64, eps: f64, flag: ExtFlag, algo: ExtAlgo) -> Result<Self> {
        let mut d = DistanceSS { seq1: vec![], seq2: vec![], dst_ref, modif: false, eps, flag, algo };
        d.perform(s1, s2, b1, b2)?;
        Ok(d)
    }
    pub fn is_done(&self) -> bool {
        self.modif
    }
    pub fn dist_value(&self) -> f64 {
        self.dst_ref
    }
    pub fn seq1_value(&self) -> &[SolutionElem] {
        &self.seq1
    }
    pub fn seq2_value(&self) -> &[SolutionElem] {
        &self.seq2
    }

    fn perform(&mut self, s1: &Shape, s2: &Shape, b1: &BndBox, b2: &BndBox) -> Result<()> {
        self.seq1.clear();
        self.seq2.clear();
        self.modif = false;
        let bb = b1.distance(b2);
        if bb - self.dst_ref > self.eps {
            return Ok(());
        }
        let (mut q1, mut q2) = (vec![], vec![]);
        let v = |s: &Shape| Vertex::from_shape_unchecked(s.clone());
        let e = |s: &Shape| Edge::from_shape_unchecked(s.clone());
        let f = |s: &Shape| Face::from_shape_unchecked(s.clone());
        match (s1.shape_type(), s2.shape_type()) {
            (ShapeEnum::Vertex, ShapeEnum::Vertex) => self.vv(&v(s1), &v(s2), &mut q1, &mut q2),
            (ShapeEnum::Vertex, ShapeEnum::Edge) => self.ve(&v(s1), &e(s2), &mut q1, &mut q2)?,
            (ShapeEnum::Vertex, ShapeEnum::Face) => self.vf(&v(s1), &f(s2), &mut q1, &mut q2)?,
            (ShapeEnum::Edge, ShapeEnum::Vertex) => self.ve(&v(s2), &e(s1), &mut q2, &mut q1)?,
            (ShapeEnum::Edge, ShapeEnum::Edge) => {
                let (mut e1, mut e2) = (e(s1), e(s2));
                let (te, t1, t2) = trim_infinit_edge(&e1, &e2)?;
                if t1 {
                    e1 = te.clone().unwrap();
                }
                if t2 {
                    e2 = te.unwrap();
                }
                self.ee(&e1, &e2, &mut q1, &mut q2)?
            }
            (ShapeEnum::Edge, ShapeEnum::Face) => {
                let e1 = e(s1);
                let f2 = trim_infinit_face(s1, s2)?.unwrap_or_else(|| f(s2));
                self.ef(&e1, &f2, &mut q1, &mut q2)?
            }
            (ShapeEnum::Face, ShapeEnum::Vertex) => self.vf(&v(s2), &f(s1), &mut q2, &mut q1)?,
            (ShapeEnum::Face, ShapeEnum::Edge) => {
                let e2 = e(s2);
                let f1 = trim_infinit_face(s1, s2)?.unwrap_or_else(|| f(s1));
                self.ef(&e2, &f1, &mut q2, &mut q1)?
            }
            (ShapeEnum::Face, ShapeEnum::Face) => self.ff(&f(s1), &f(s2), &mut q1, &mut q2)?,
            _ => {}
        }
        self.seq1 = q1;
        self.seq2 = q2;
        Ok(())
    }

    fn accept(&self, d: f64) -> bool {
        (d < self.dst_ref - self.eps) || ((d - self.dst_ref).abs() < self.eps)
    }

    fn vv(&mut self, s1: &Vertex, s2: &Vertex, q1: &mut Seq, q2: &mut Seq) {
        let p1 = bt::pnt(s1);
        let p2 = bt::pnt(s2);
        let dst = p1.distance(&p2);
        if self.accept(dst) {
            if self.dst_ref > dst {
                self.dst_ref = dst;
            }
            self.modif = true;
            q1.push(SolutionElem::vertex(dst, p1, s1));
            q2.push(SolutionElem::vertex(dst, p2, s2));
        }
    }

    fn ve(&mut self, s1: &Vertex, s2: &Edge, q1: &mut Seq, q2: &mut Seq) -> Result<()> {
        if bt::degenerated(s2) {
            return Ok(());
        }
        let ext = ExtPC::new(s1, s2)?;
        let n = if ext.is_done() { ext.nb_ext()? } else { 0 };
        if n > 0 {
            let mut dmin = ext.square_distance(1)?;
            for i in 2..=n {
                let s = ext.square_distance(i)?;
                if s < dmin {
                    dmin = s;
                }
            }
            let dmin = dmin.sqrt();
            if self.accept(dmin) {
                let p1 = bt::pnt(s1);
                let epsp = precision::p_confusion();
                for i in 1..=n {
                    if (dmin - ext.square_distance(i)?.sqrt()).abs() < self.eps {
                        let pt = ext.point(i)?;
                        if tri_solution(q2, &pt) {
                            let t = ext.parameter(i)?;
                            if !is_on_boundary(s2, &pt, t, epsp)? {
                                if self.dst_ref > dmin {
                                    self.dst_ref = dmin;
                                }
                                self.modif = true;
                                q1.push(SolutionElem::vertex(dmin, p1, s1));
                                q2.push(SolutionElem::edge(dmin, pt, s2, t));
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn vf(&mut self, s1: &Vertex, s2: &Face, q1: &mut Seq, q2: &mut Seq) -> Result<()> {
        let ext = ExtPF::new(s1, s2, self.flag, self.algo)?;
        let n = if ext.is_done() { ext.nb_ext() } else { 0 };
        if n > 0 {
            let mut dmin = ext.square_distance(1)?;
            for i in 2..=n {
                let s = ext.square_distance(i)?;
                if s < dmin {
                    dmin = s;
                }
            }
            let dmin = dmin.sqrt();
            if self.accept(dmin) {
                let p1 = bt::pnt(s1);
                let mut classifier = FaceClassifier::new();
                let tol = bt::tolerance_face(s2);
                for i in 1..=n {
                    if (dmin - ext.square_distance(i)?.sqrt()).abs() < self.eps {
                        let pt = ext.point(i)?;
                        if tri_solution(q2, &pt) {
                            let (u, v) = ext.parameter(i)?;
                            classifier.perform(s2, &Pnt2d::new(u, v), tol, false, 0.1).map_err(cls)?;
                            if classifier.state() == State::In {
                                if self.dst_ref > dmin {
                                    self.dst_ref = dmin;
                                }
                                self.modif = true;
                                q1.push(SolutionElem::vertex(dmin, p1, s1));
                                q2.push(SolutionElem::face(dmin, pt, s2, u, v));
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn ee(&mut self, s1: &Edge, s2: &Edge, q1: &mut Seq, q2: &mut Seq) -> Result<()> {
        if bt::degenerated(s1) || bt::degenerated(s2) {
            return Ok(());
        }
        let dst_ref0 = self.dst_ref;
        let ext = ExtCC::new(s1, s2)?;
        let n = if ext.is_done() {
            if ext.is_parallel()? {
                0
            } else {
                ext.nb_ext()?
            }
        } else {
            0
        };
        if n > 0 {
            let mut dmin = ext.square_distance(1)?;
            for i in 2..=n {
                let s = ext.square_distance(i)?;
                if s < dmin {
                    dmin = s;
                }
            }
            let dmin = dmin.sqrt();
            if self.accept(dmin) {
                let epsp = precision::p_confusion();
                for i in 1..=n {
                    if (dmin - ext.square_distance(i)?.sqrt()).abs() < self.eps {
                        let pt1 = ext.point_on_e1(i)?;
                        let pt2 = ext.point_on_e2(i)?;
                        if tri_solution(q1, &pt1) || tri_solution(q2, &pt2) {
                            let t1 = ext.parameter_on_e1(i)?;
                            let t2 = ext.parameter_on_e2(i)?;
                            if !is_on_boundary(s1, &pt1, t1, epsp)? && !is_on_boundary(s2, &pt2, t2, epsp)? {
                                if self.dst_ref > dmin {
                                    self.dst_ref = dmin;
                                }
                                self.modif = true;
                                q1.push(SolutionElem::edge(dmin, pt1, s1, t1));
                                q2.push(SolutionElem::edge(dmin, pt2, s2, t2));
                            }
                        }
                    }
                }
            }
        }
        let (mut sol1, mut sol2) = (vec![], vec![]);
        let mut mref = self.dst_ref;
        perform_c0(s1, s2, &mut sol1, &mut sol2, dst_ref0, &mut mref, self.eps)?;
        self.dst_ref = mref;
        let (mut m1, mut m2) = (vec![], vec![]);
        if !sol1.is_empty() && !sol2.is_empty() {
            min_solution(&sol1, &sol2, self.dst_ref, self.eps, &mut m1, &mut m2);
        }
        if !m1.is_empty() && !m2.is_empty() {
            for (a, b) in m1.iter().zip(m2.iter()) {
                if tri_solution(q1, &a.point) || tri_solution(q2, &b.point) {
                    q1.push(a.clone());
                    q2.push(b.clone());
                    self.modif = true;
                }
            }
        }
        Ok(())
    }

    fn ef(&mut self, s1: &Edge, s2: &Face, q1: &mut Seq, q2: &mut Seq) -> Result<()> {
        if bt::degenerated(s1) {
            return Ok(());
        }
        let mut classifier = FaceClassifier::new();
        let ext = ExtCF::new(s1, s2)?;
        let n = if ext.is_done() {
            if ext.is_parallel() {
                0
            } else {
                ext.nb_ext()
            }
        } else {
            0
        };
        if n > 0 {
            let mut dmin = ext.square_distance(1)?;
            for i in 2..=n {
                let s = ext.square_distance(i)?;
                if s < dmin {
                    dmin = s;
                }
            }
            let dmin = dmin.sqrt();
            if self.accept(dmin) {
                let tol = bt::tolerance_face(s2);
                let epsp = precision::p_confusion();
                for i in 1..=n {
                    if (dmin - ext.square_distance(i)?.sqrt()).abs() < self.eps {
                        let pt1 = ext.point_on_edge(i)?;
                        let pt2 = ext.point_on_face(i)?;
                        if tri_solution(q1, &pt1) || tri_solution(q2, &pt2) {
                            let t1 = ext.parameter_on_edge(i)?;
                            if !is_on_boundary(s1, &pt1, t1, epsp)? {
                                let (u, v) = ext.parameter_on_face(i)?;
                                classifier.perform(s2, &Pnt2d::new(u, v), tol, false, 0.1).map_err(cls)?;
                                if classifier.state() == State::In {
                                    if self.dst_ref > dmin {
                                        self.dst_ref = dmin;
                                    }
                                    self.modif = true;
                                    q1.push(SolutionElem::edge(dmin, pt1, s1, t1));
                                    q2.push(SolutionElem::face(dmin, pt2, s2, u, v));
                                }
                            }
                        }
                    }
                }
            }
        }
        let (pc, _, first, last) = curve_of(s1)?;
        let pc = match pc {
            Some(c) => c,
            None => return Ok(()),
        };
        if pc.continuity() == Cont::C0 {
            let (mut sol1, mut sol2) = (vec![], vec![]);
            let ac = GeomAdaptorCurve::with_bounds(&pc, first, last)?;
            let inter = ac.intervals(Cont::C1)?;
            let tol = bt::tolerance_face(s2);
            for &par in &inter {
                let pnt = ac.value(par)?;
                let epf = ExtPF::with_point(&pnt, s2, ExtFlag::MinMax, ExtAlgo::Grad)?;
                let n = if epf.is_done() { epf.nb_ext() } else { 0 };
                if n > 0 {
                    let mut dmin = epf.square_distance(1)?;
                    for ii in 2..=n {
                        let s = epf.square_distance(ii)?;
                        if s < dmin {
                            dmin = s;
                        }
                    }
                    let dmin = dmin.sqrt();
                    if self.accept(dmin) {
                        for ii in 1..=n {
                            if (dmin - epf.square_distance(ii)?.sqrt()).abs() < self.eps {
                                let (u, v) = epf.parameter(ii)?;
                                classifier.perform(s2, &Pnt2d::new(u, v), tol, false, 0.1).map_err(cls)?;
                                if classifier.state() == State::In {
                                    if self.dst_ref > dmin {
                                        self.dst_ref = dmin;
                                    }
                                    self.modif = true;
                                    sol1.push(SolutionElem::edge(dmin, pnt, s1, par));
                                    sol2.push(SolutionElem::face(dmin, epf.point(ii)?, s2, u, v));
                                }
                            }
                        }
                    }
                }
            }
            let (mut m1, mut m2) = (vec![], vec![]);
            if !sol1.is_empty() && !sol2.is_empty() {
                min_solution(&sol1, &sol2, self.dst_ref, self.eps, &mut m1, &mut m2);
            }
            if !m1.is_empty() && !m2.is_empty() {
                q1.extend(m1);
                q2.extend(m2);
            }
        }
        Ok(())
    }

    fn ff(&mut self, s1: &Face, s2: &Face, q1: &mut Seq, q2: &mut Seq) -> Result<()> {
        let ext = ExtFF::new(s1, s2)?;
        let n = if ext.is_done() {
            if ext.is_parallel() {
                0
            } else {
                ext.nb_ext()
            }
        } else {
            0
        };
        if n > 0 {
            let mut dmin = ext.square_distance(1)?;
            for i in 2..=n {
                let s = ext.square_distance(i)?;
                if s < dmin {
                    dmin = s;
                }
            }
            let dmin = dmin.sqrt();
            if self.accept(dmin) {
                let tol1 = bt::tolerance_face(s1);
                let tol2 = bt::tolerance_face(s2);
                let mut classifier = FaceClassifier::new();
                for i in 1..=n {
                    if (dmin - ext.square_distance(i)?.sqrt()).abs() < self.eps {
                        let pt1 = ext.point_on_face1(i)?;
                        let pt2 = ext.point_on_face2(i)?;
                        if tri_solution(q1, &pt1) || tri_solution(q2, &pt2) {
                            let (u1, v1) = ext.parameter_on_face1(i)?;
                            classifier.perform(s1, &Pnt2d::new(u1, v1), tol1, false, 0.1).map_err(cls)?;
                            if classifier.state() == State::In {
                                let (u2, v2) = ext.parameter_on_face2(i)?;
                                classifier.perform(s2, &Pnt2d::new(u2, v2), tol2, false, 0.1).map_err(cls)?;
                                if classifier.state() == State::In {
                                    if self.dst_ref > dmin {
                                        self.dst_ref = dmin;
                                    }
                                    self.modif = true;
                                    q1.push(SolutionElem::face(dmin, pt1, s1, u1, v1));
                                    q2.push(SolutionElem::face(dmin, pt2, s2, u2, v2));
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

/// PERFORM_C0: the C1 breaks of a C0 edge curve projected on the other edge, and against its own breaks.
fn perform_c0(s1: &Edge, s2: &Edge, sol1: &mut Seq, sol2: &mut Seq, dst_ref: f64, mdst_ref: &mut f64, eps: f64) -> Result<()> {
    if bt::degenerated(s1) || bt::degenerated(s2) {
        return Ok(());
    }
    for ie in 0..2 {
        let (e, eo) = if ie == 0 { (s1, s2) } else { (s2, s1) };
        let (pc, _, first, last) = curve_of(e)?;
        let (pco, _, fo, lo) = curve_of(eo)?;
        let pc = match pc {
            Some(c) => c,
            None => return Ok(()),
        };
        if pc.continuity() != Cont::C0 {
            continue;
        }
        let epsp = precision::p_confusion();
        let ac = GeomAdaptorCurve::with_bounds(&pc, first, last)?;
        let inter = ac.intervals(Cont::C1)?;
        let pco = pco.ok_or(Error::NotImplemented("PERFORM_C0: other edge without a 3D curve (null handle in OCCT)"))?;
        let aco = GeomAdaptorCurve::with_bounds(&pco, fo, lo)?;
        let inter_o = aco.intervals(Cont::C1)?;
        let (udeb, ufin) = bt::range(eo);
        for &par in &inter {
            let pnt = ac.value(par)?;
            let ext = ExtPC::with_point(&pnt, eo)?;
            let n = if ext.is_done() { ext.nb_ext()? } else { 0 };
            if n > 0 {
                let mut dmin = ext.square_distance(1)?;
                for ii in 2..=n {
                    let s = ext.square_distance(ii)?;
                    if s < dmin {
                        dmin = s;
                    }
                }
                let dmin = dmin.sqrt();
                if (dmin < dst_ref - eps) || ((dmin - dst_ref).abs() < eps) {
                    for ii in 1..=n {
                        if (dmin - ext.square_distance(ii)?.sqrt()).abs() < eps {
                            let pt = ext.point(ii)?;
                            let tri = if ie == 0 { tri_solution(sol2, &pt) } else { tri_solution(sol1, &pt) };
                            if tri {
                                let t = ext.parameter(ii)?;
                                if ((t - udeb).abs() >= epsp) && ((t - ufin).abs() > epsp) {
                                    if *mdst_ref > dmin {
                                        *mdst_ref = dmin;
                                    }
                                    let a = SolutionElem::edge(dmin, pnt, e, par);
                                    let b = SolutionElem::edge(dmin, pt, eo, t);
                                    if ie == 0 {
                                        sol1.push(a);
                                        sol2.push(b);
                                    } else {
                                        sol1.push(b);
                                        sol2.push(a);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            for &po in &inter_o {
                let pnto = aco.value(po)?;
                let dst = pnt.distance(&pnto);
                if (dst < dst_ref - eps) || ((dst - dst_ref).abs() < eps) {
                    if *mdst_ref > dst {
                        *mdst_ref = dst;
                    }
                    let a = SolutionElem::edge(dst, pnt, e, par);
                    let b = SolutionElem::edge(dst, pnto, eo, po);
                    if ie == 0 {
                        sol1.push(a);
                        sol2.push(b);
                    } else {
                        sol1.push(b);
                        sol2.push(a);
                    }
                }
            }
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------------ DistShapeShape

/// BRepExtrema_CheckPair.
#[derive(Clone, Copy)]
struct CheckPair {
    i1: usize,
    i2: usize,
    dist: f64,
}

/// One task's ThreadSolution entry.
struct TaskSol {
    s1: Seq,
    s2: Seq,
    dist: f64,
}

/// BRepExtrema_DistShapeShape: the minimum distance between two shapes and the solution pairs. Run
/// single-threaded (OCCT's default, SetMultiThread(false)) over OCCT's task split for `nb_threads` threads.
pub struct DistShapeShape {
    dist_ref: f64,
    done: bool,
    sol1: Seq,
    sol2: Seq,
    inner_sol: bool,
    eps: f64,
    shape1: Shape,
    shape2: Shape,
    map_v1: IndexedMapOfShape,
    map_v2: IndexedMapOfShape,
    map_e1: IndexedMapOfShape,
    map_e2: IndexedMapOfShape,
    map_f1: IndexedMapOfShape,
    map_f2: IndexedMapOfShape,
    init_s1: bool,
    init_s2: bool,
    flag: ExtFlag,
    algo: ExtAlgo,
    bv1: Vec<BndBox>,
    bv2: Vec<BndBox>,
    be1: Vec<BndBox>,
    be2: Vec<BndBox>,
    bf1: Vec<BndBox>,
    bf2: Vec<BndBox>,
    nb_threads: usize,
    solid_tol: f64,
}

impl Default for DistShapeShape {
    fn default() -> Self {
        DistShapeShape {
            dist_ref: 0.,
            done: false,
            sol1: vec![],
            sol2: vec![],
            inner_sol: false,
            eps: precision::confusion(),
            shape1: Shape::default(),
            shape2: Shape::default(),
            map_v1: IndexedMapOfShape::new(),
            map_v2: IndexedMapOfShape::new(),
            map_e1: IndexedMapOfShape::new(),
            map_e2: IndexedMapOfShape::new(),
            map_f1: IndexedMapOfShape::new(),
            map_f2: IndexedMapOfShape::new(),
            init_s1: false,
            init_s2: false,
            flag: ExtFlag::MinMax,
            algo: ExtAlgo::Grad,
            bv1: vec![],
            bv2: vec![],
            be1: vec![],
            be2: vec![],
            bf1: vec![],
            bf2: vec![],
            nb_threads: 1,
            solid_tol: 0.001,
        }
    }
}

/// The solids whose inside counts: the shape itself, or every solid of a compound. A boolean hands over a
/// compound, and what lies inside one of its solids is at distance 0 all the same. (OCCT looks at the type of
/// the shape alone and measures to the skin of such a compound.)
fn solids_of(s: &Shape) -> Vec<Shape> {
    let mut out = vec![];
    match s.shape_type() {
        ShapeEnum::Solid | ShapeEnum::CompSolid => out.push(s.clone()),
        ShapeEnum::Compound => {
            let mut ex = Explorer::find(s, ShapeEnum::Solid);
            while ex.more() {
                out.push(ex.current().clone());
                ex.next();
            }
        }
        _ => {}
    }
    out
}

fn decomposition(s: &Shape, mv: &mut IndexedMapOfShape, me: &mut IndexedMapOfShape, mf: &mut IndexedMapOfShape) {
    mv.clear();
    me.clear();
    mf.clear();
    occt_topo::top_exp::map_shapes(s, ShapeEnum::Vertex, mv);
    occt_topo::top_exp::map_shapes(s, ShapeEnum::Edge, me);
    occt_topo::top_exp::map_shapes(s, ShapeEnum::Face, mf);
}

fn box_calculation(m: &IndexedMapOfShape) -> Result<Vec<BndBox>> {
    let mut v = Vec::with_capacity(m.extent());
    for i in 1..=m.extent() {
        let mut b = BndBox::new();
        crate::brep_bnd::add(m.find_key(i), &mut b)?;
        v.push(b);
    }
    Ok(v)
}

/// `(int)std::ceil((double)a / b)`.
fn ceil_div(a: usize, b: usize) -> usize {
    (a as f64 / b as f64).ceil() as usize
}

/// The IndexBand split of DistanceVertVert / DistanceMapMap: bands of `1..=count`.
fn bands(count: usize, nb_threads: usize) -> Vec<(usize, usize)> {
    let min_task = if count < 10 { count } else { 10 };
    let mut nb_tasks = nb_threads;
    let mut task = ceil_div(count, nb_tasks);
    if task < min_task {
        task = min_task;
        nb_tasks = ceil_div(count, task);
    }
    let mut out = Vec::with_capacity(nb_tasks);
    let mut first = 1usize;
    for _ in 0..nb_tasks {
        if count < first + task - 1 {
            task = count + 1 - first;
        }
        out.push((first, first + task - 1));
        first += task;
    }
    out
}

impl DistShapeShape {
    /// BRepExtrema_DistShapeShape(S1, S2, F, A) on `nb_threads` threads' task split.
    pub fn new(s1: &Shape, s2: &Shape, flag: ExtFlag, algo: ExtAlgo, nb_threads: usize) -> Result<Self> {
        let mut d = DistShapeShape { flag, algo, nb_threads, ..Default::default() };
        d.load_s1(s1);
        d.load_s2(s2);
        d.perform()?;
        Ok(d)
    }
    /// BRepExtrema_DistShapeShape(S1, S2, Deflection, F, A).
    pub fn with_deflection(s1: &Shape, s2: &Shape, defl: f64, flag: ExtFlag, algo: ExtAlgo, nb_threads: usize) -> Result<Self> {
        let mut d = DistShapeShape { eps: defl, flag, algo, nb_threads, ..Default::default() };
        d.load_s1(s1);
        d.load_s2(s2);
        d.perform()?;
        Ok(d)
    }
    /// Distance between two shapes using a custom tolerance for the solid-containment check
    /// (defaults to OCCT's `0.001` in [`Self::new`]; pass `precision::confusion()` for exact
    /// solid-to-solid distance when gaps may be smaller than `1e-3`).
    pub fn with_solid_tolerance(
        s1: &Shape,
        s2: &Shape,
        solid_tol: f64,
        flag: ExtFlag,
        algo: ExtAlgo,
        nb_threads: usize,
    ) -> Result<Self> {
        let mut d = DistShapeShape { flag, algo, nb_threads, solid_tol, ..Default::default() };
        d.load_s1(s1);
        d.load_s2(s2);
        d.perform()?;
        Ok(d)
    }
    /// Set the tolerance used by the solid-containment check (`SolidTreatment`).
    pub fn set_solid_tolerance(&mut self, tol: f64) {
        self.solid_tol = tol;
    }
    /// The thread pool size OCCT's task split assumes (OSD_ThreadPool::DefaultPool()->NbThreads()).
    pub fn set_nb_threads(&mut self, n: usize) {
        self.nb_threads = n.max(1);
    }
    pub fn set_deflection(&mut self, d: f64) {
        self.eps = d;
    }
    /// Stored, but not passed on: OCCT's DistanceFunctor builds BRepExtrema_DistanceSS with the default
    /// MinMax / Grad (kept).
    pub fn set_flag(&mut self, f: ExtFlag) {
        self.flag = f;
    }
    pub fn set_algo(&mut self, a: ExtAlgo) {
        self.algo = a;
    }
    pub fn load_s1(&mut self, s: &Shape) {
        self.shape1 = s.clone();
        self.init_s1 = false;
        decomposition(s, &mut self.map_v1, &mut self.map_e1, &mut self.map_f1);
    }
    pub fn load_s2(&mut self, s: &Shape) {
        self.shape2 = s.clone();
        self.init_s2 = false;
        decomposition(s, &mut self.map_v2, &mut self.map_e2, &mut self.map_f2);
    }

    fn merge(&mut self, sols: Vec<TaskSol>, keep_min: bool) {
        for t in sols {
            if t.dist < self.dist_ref - self.eps {
                self.sol1 = t.s1;
                self.sol2 = t.s2;
                self.dist_ref = t.dist;
            } else if (t.dist - self.dist_ref).abs() < self.eps {
                self.sol1.extend(t.s1);
                self.sol2.extend(t.s2);
                if keep_min {
                    if self.dist_ref > t.dist {
                        self.dist_ref = t.dist;
                    }
                } else {
                    self.dist_ref = t.dist;
                }
            }
        }
    }

    fn distance_vert_vert(&mut self, m1: &IndexedMapOfShape, m2: &IndexedMapOfShape) {
        let count2 = m2.extent();
        let mut sols = vec![];
        for (first, last) in bands(m1.extent(), self.nb_threads) {
            let mut t = TaskSol { s1: vec![], s2: vec![], dist: self.dist_ref };
            for i1 in first..=last {
                let v1 = Vertex::from_shape_unchecked(m1.find_key(i1).clone());
                let p1 = bt::pnt(&v1);
                for i2 in 1..=count2 {
                    let v2 = Vertex::from_shape_unchecked(m2.find_key(i2).clone());
                    let p2 = bt::pnt(&v2);
                    let d = p1.distance(&p2);
                    if d < t.dist - self.eps {
                        t.s1.clear();
                        t.s2.clear();
                        t.s1.push(SolutionElem::vertex(d, p1, &v1));
                        t.s2.push(SolutionElem::vertex(d, p2, &v2));
                        t.dist = d;
                    } else if (d - t.dist).abs() < self.eps {
                        t.s1.push(SolutionElem::vertex(d, p1, &v1));
                        t.s2.push(SolutionElem::vertex(d, p2, &v2));
                        if t.dist > d {
                            t.dist = d;
                        }
                    }
                }
            }
            sols.push(t);
        }
        self.merge(sols, false);
    }

    fn distance_map_map(&mut self, which: (u8, u8)) -> Result<()> {
        let (m1, b1) = self.map_and_boxes(1, which.0);
        let (m2, b2) = self.map_and_boxes(2, which.1);
        let (c1, c2) = (m1.extent(), m2.extent());
        if c1 == 0 || c2 == 0 {
            return Ok(());
        }
        // DistancePairFunctor: the box pairs within the reference distance, band by band.
        let mut pairs = vec![];
        for (first, last) in bands(c1, self.nb_threads) {
            for i1 in first..=last {
                for i2 in 1..=b2.len() {
                    let (x1, x2) = (&b1[i1 - 1], &b2[i2 - 1]);
                    if x1.is_void() || x2.is_void() {
                        continue;
                    }
                    let d = x1.distance(x2);
                    if d - self.dist_ref < self.eps {
                        pairs.push(CheckPair { i1, i2, dist: d });
                    }
                }
            }
        }
        if pairs.is_empty() {
            return Ok(());
        }
        // std::stable_sort by distance.
        pairs.sort_by(|a, b| if a.dist < b.dist { std::cmp::Ordering::Less } else if b.dist < a.dist { std::cmp::Ordering::Greater } else { std::cmp::Ordering::Equal });
        let map_size = pairs.len();
        let nb_tasks = if map_size < self.nb_threads { map_size } else { self.nb_threads };
        let task_size = ceil_div(map_size, nb_tasks);
        let last_row = if map_size % nb_tasks == 0 { nb_tasks } else { map_size % nb_tasks };
        let mut arrays: Vec<Vec<CheckPair>> = (0..nb_tasks).map(|j| Vec::with_capacity(if j >= last_row { task_size - 1 } else { task_size })).collect();
        for i in 0..task_size {
            for (j, arr) in arrays.iter_mut().enumerate() {
                let len = if j >= last_row { task_size - 1 } else { task_size };
                if i < len {
                    arr.push(pairs[i * nb_tasks + j]);
                } else {
                    break;
                }
            }
        }
        // DistanceFunctor.
        let mut sols = vec![];
        for arr in &arrays {
            let mut t = TaskSol { s1: vec![], s2: vec![], dist: self.dist_ref };
            for p in arr {
                if p.dist > t.dist + self.eps {
                    break;
                }
                let tool = DistanceSS::new(
                    m1.find_key(p.i1),
                    m2.find_key(p.i2),
                    &b1[p.i1 - 1],
                    &b2[p.i2 - 1],
                    t.dist,
                    self.eps,
                    ExtFlag::MinMax,
                    ExtAlgo::Grad,
                )?;
                let d = tool.dist_value();
                if tool.is_done() {
                    if d < t.dist - self.eps {
                        t.s1 = tool.seq1.clone();
                        t.s2 = tool.seq2.clone();
                        t.dist = tool.dist_value();
                    } else if (d - t.dist).abs() < self.eps {
                        t.s1.extend(tool.seq1.iter().cloned());
                        t.s2.extend(tool.seq2.iter().cloned());
                        if t.dist > d {
                            t.dist = d;
                        }
                    }
                }
            }
            sols.push(t);
        }
        self.merge(sols, true);
        Ok(())
    }

    fn map_and_boxes(&self, side: u8, kind: u8) -> (IndexedMapOfShape, Vec<BndBox>) {
        match (side, kind) {
            (1, b'v') => (self.map_v1.clone(), self.bv1.clone()),
            (1, b'e') => (self.map_e1.clone(), self.be1.clone()),
            (1, _) => (self.map_f1.clone(), self.bf1.clone()),
            (_, b'v') => (self.map_v2.clone(), self.bv2.clone()),
            (_, b'e') => (self.map_e2.clone(), self.be2.clone()),
            _ => (self.map_f2.clone(), self.bf2.clone()),
        }
    }

    /// SolidTreatment: a vertex of the other shape IN the solid gives distance 0.
    fn solid_treatment(&mut self, shape: &Shape, vmap: &IndexedMapOfShape) -> Result<()> {
        let map_size = vmap.extent();
        let min_task = 3usize;
        let mut nb_tasks = self.nb_threads * 10;
        let mut task = ceil_div(map_size, nb_tasks);
        if task < min_task {
            task = min_task;
            nb_tasks = ceil_div(map_size, task);
        }
        let mut arrays: Vec<Vec<Vertex>> = vec![vec![]; nb_tasks];
        for i in 1..=map_size {
            arrays[(i - 1) / task].push(Vertex::from_shape_unchecked(vmap.find_key(i).clone()));
        }
        let tolerance = self.solid_tol;
        for arr in &arrays {
            // Each task builds its classifier, then checks IsDone before each vertex: a task run after the
            // inner point was found stops at once.
            let mut classifier = occt_classify::brep_class3d::SolidClassifier::new(shape).map_err(cls)?;
            for v in arr {
                if self.done {
                    break;
                }
                let p = bt::pnt(v);
                classifier.perform(&p, tolerance).map_err(cls)?;
                if classifier.state() == State::In {
                    self.inner_sol = true;
                    self.dist_ref = 0.;
                    self.done = true;
                    self.sol1.push(SolutionElem::vertex(0., p, v));
                    self.sol2.push(SolutionElem::vertex(0., p, v));
                    break;
                }
            }
        }
        Ok(())
    }

    /// Perform: true when a solution was found.
    pub fn perform(&mut self) -> Result<bool> {
        self.done = false;
        self.inner_sol = false;
        self.sol1.clear();
        self.sol2.clear();
        if self.shape1.is_null() || self.shape2.is_null() {
            return Ok(false);
        }
        for (shape, vmap) in [(self.shape1.clone(), self.map_v2.clone()), (self.shape2.clone(), self.map_v1.clone())] {
            for s in solids_of(&shape) {
                if !self.inner_sol {
                    self.solid_treatment(&s, &vmap)?;
                }
            }
        }
        if !self.inner_sol {
            if !self.init_s1 {
                self.bv1 = box_calculation(&self.map_v1)?;
                self.be1 = box_calculation(&self.map_e1)?;
                self.bf1 = box_calculation(&self.map_f1)?;
                self.init_s1 = true;
            }
            if !self.init_s2 {
                self.bv2 = box_calculation(&self.map_v2)?;
                self.be2 = box_calculation(&self.map_e2)?;
                self.bf2 = box_calculation(&self.map_f2)?;
                self.init_s2 = true;
            }
            if self.map_v1.extent() > 0 && self.map_v2.extent() > 0 {
                let v1 = Vertex::from_shape_unchecked(self.map_v1.find_key(1).clone());
                let v2 = Vertex::from_shape_unchecked(self.map_v2.find_key(1).clone());
                self.dist_ref = bt::pnt(&v1).distance(&bt::pnt(&v2));
            } else {
                self.dist_ref = 1.0e30;
            }
            let (mv1, mv2) = (self.map_v1.clone(), self.map_v2.clone());
            self.distance_vert_vert(&mv1, &mv2);
            self.distance_map_map((b'v', b'e'))?;
            self.distance_map_map((b'e', b'v'))?;
            self.distance_map_map((b'v', b'f'))?;
            self.distance_map_map((b'f', b'v'))?;
            self.distance_map_map((b'e', b'e'))?;
            self.distance_map_map((b'e', b'f'))?;
            self.distance_map_map((b'f', b'e'))?;
            if self.dist_ref.abs() > self.eps {
                self.distance_map_map((b'f', b'f'))?;
            }
            // Sergey KHROMOV's removal loop: `Remove(i)` then `i++` skips the element after each removed one.
            let mut i = 1usize;
            while i <= self.sol1.len() {
                if self.sol1[i - 1].dist > self.dist_ref + self.eps {
                    self.sol1.remove(i - 1);
                    self.sol2.remove(i - 1);
                }
                i += 1;
            }
            self.done = !self.sol1.is_empty();
        }
        Ok(self.done)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_solution(&self) -> i32 {
        self.sol1.len() as i32
    }
    /// Value: StdFail_NotDone when there is no solution.
    pub fn value(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("BRepExtrema_DistShapeShape::Value"));
        }
        Ok(self.dist_ref)
    }
    pub fn inner_solution(&self) -> bool {
        self.inner_sol
    }
    fn sol(&self, side: u8, n: i32) -> Result<&SolutionElem> {
        let s = if side == 1 { &self.sol1 } else { &self.sol2 };
        if n < 1 {
            return Err(Error::OutOfRange("NCollection_Sequence::Value"));
        }
        s.get((n - 1) as usize).ok_or(Error::OutOfRange("NCollection_Sequence::Value"))
    }
    pub fn point_on_shape1(&self, n: i32) -> Result<Pnt> {
        Ok(self.sol(1, n)?.point)
    }
    pub fn point_on_shape2(&self, n: i32) -> Result<Pnt> {
        Ok(self.sol(2, n)?.point)
    }
    pub fn support_type_shape1(&self, n: i32) -> Result<SupportType> {
        Ok(self.sol(1, n)?.kind)
    }
    pub fn support_type_shape2(&self, n: i32) -> Result<SupportType> {
        Ok(self.sol(2, n)?.kind)
    }
    pub fn support_on_shape1(&self, n: i32) -> Result<Shape> {
        if !self.done {
            return Err(Error::NotDone("BRepExtrema_DistShapeShape::SupportOnShape1"));
        }
        Ok(self.sol(1, n)?.support.clone())
    }
    pub fn support_on_shape2(&self, n: i32) -> Result<Shape> {
        if !self.done {
            return Err(Error::NotDone("BRepExtrema_DistShapeShape::SupportOnShape2"));
        }
        Ok(self.sol(2, n)?.support.clone())
    }
    fn par_on_edge(&self, side: u8, n: i32) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("BRepExtrema_DistShapeShape::ParOnEdge"));
        }
        let s = self.sol(side, n)?;
        if s.kind != SupportType::IsOnEdge {
            return Err(Error::TypeMismatch("BRepExtrema_UnCompatibleShape: ParOnEdge without EDGE"));
        }
        Ok(s.par1)
    }
    fn par_on_face(&self, side: u8, n: i32) -> Result<(f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("BRepExtrema_DistShapeShape::ParOnFace"));
        }
        let s = self.sol(side, n)?;
        if s.kind != SupportType::IsInFace {
            return Err(Error::TypeMismatch("BRepExtrema_UnCompatibleShape: ParOnFace without FACE"));
        }
        Ok((s.par1, s.par2))
    }
    pub fn par_on_edge_s1(&self, n: i32) -> Result<f64> {
        self.par_on_edge(1, n)
    }
    pub fn par_on_edge_s2(&self, n: i32) -> Result<f64> {
        self.par_on_edge(2, n)
    }
    pub fn par_on_face_s1(&self, n: i32) -> Result<(f64, f64)> {
        self.par_on_face(1, n)
    }
    pub fn par_on_face_s2(&self, n: i32) -> Result<(f64, f64)> {
        self.par_on_face(2, n)
    }
    /// The solutions on shape 1 and 2 (BRepExtrema's sequences).
    pub fn solutions(&self) -> (&[SolutionElem], &[SolutionElem]) {
        (&self.sol1, &self.sol2)
    }
}
