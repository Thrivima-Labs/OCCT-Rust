//! BRepLib_MakeVertex, BRepLib_MakeEdge and BRepBuilderAPI_MakeEdge (TKTopAlgo/BRepLib/BRepLib_MakeEdge.cxx).
//!
//! An edge on a 3D curve (or on a pcurve and a surface) between parameters, points or vertices. Trimmed curves are
//! unwrapped to their basis; periodic curves have the range adjusted (ElCLib::AdjustPeriodic); vertices given are
//! projected (end points within the vertex tolerance first, then Extrema_ExtPC). Failures are OCCT's
//! BRepLib_EdgeError values.

use crate::error::{Error, Result};
use crate::precision::precision;
use occt_brepadaptor::{Curve2dAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_extrema::curve_tool::CurveTool;
use occt_extrema::ext_pc::ExtPC;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{
    BSplineCurve, BezierCurve, Circle, Curve, CurveType, Ellipse, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve,
    GeomSurface, HCurve, HSurface, Hyperbola, Line, Parabola, Shape,
};
use occt_gp::{elclib, gp, precision as prec, Circ, Elips, Hypr, Lin, Parab, Pnt, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Location, Orientation, Vertex};
use std::sync::Arc;

/// BRepLib_MakeVertex(P): a vertex with tolerance BRepLib::Precision.
pub struct MakeVertex;
impl MakeVertex {
    #[allow(clippy::new_ret_no_self)]
    pub fn new(p: &Pnt) -> Vertex {
        Builder.make_vertex(p, precision())
    }
}

/// BRepLib_EdgeError.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeError {
    EdgeDone,
    PointProjectionFailed,
    ParameterOutOfRange,
    DifferentPointsOnClosedCurve,
    PointWithInfiniteParameter,
    DifferentsPointAndParameter,
    LineThroughIdenticPoints,
}

/// BRepLib_MakeEdge / BRepBuilderAPI_MakeEdge.
#[derive(Clone, Debug)]
pub struct MakeEdge {
    edge: Edge,
    vertex1: Vertex,
    vertex2: Vertex,
    error: EdgeError,
    done: bool,
}

impl Default for MakeEdge {
    /// BRepLib_MakeEdge(): not done, PointProjectionFailed.
    fn default() -> Self {
        MakeEdge {
            edge: Edge::default(),
            vertex1: Vertex::default(),
            vertex2: Vertex::default(),
            error: EdgeError::PointProjectionFailed,
            done: false,
        }
    }
}

/// Adaptor3d_CurveOnSurface seen by Extrema_ExtPC (the B-spline / Bezier it builds on planes kept alive here).
struct CosTool {
    c: CurveOnSurface,
    bs: Option<BSplineCurve>,
    bz: Option<BezierCurve>,
}

impl CurveTool for CosTool {
    fn first_parameter(&self) -> f64 {
        self.c.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.c.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.c.get_type()
    }
    fn nb_intervals(&self, s: Shape) -> occt_extrema::Result<i32> {
        self.c.nb_intervals(s).map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::NbIntervals"))
    }
    fn intervals(&self, s: Shape) -> occt_extrema::Result<Vec<f64>> {
        self.c.intervals(s).map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::Intervals"))
    }
    fn is_periodic(&self) -> occt_extrema::Result<bool> {
        self.c.is_periodic().map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::IsPeriodic"))
    }
    fn period(&self) -> occt_extrema::Result<f64> {
        self.c.period().map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::Period"))
    }
    fn resolution(&self, r3d: f64) -> f64 {
        self.c.resolution(r3d).unwrap_or(0.0)
    }
    fn value(&self, u: f64) -> occt_extrema::Result<Pnt> {
        self.c.d0(u).map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::Value"))
    }
    fn d1(&self, u: f64) -> occt_extrema::Result<(Pnt, Vec3)> {
        let d = self.c.d1(u).map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::D1"))?;
        Ok((d.p, d.d1))
    }
    fn d2(&self, u: f64) -> occt_extrema::Result<(Pnt, Vec3, Vec3)> {
        let d = self.c.d2(u).map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::D2"))?;
        Ok((d.p, d.d1, d.d2))
    }
    fn dn(&self, u: f64, n: i32) -> occt_extrema::Result<Vec3> {
        self.c.dn(u, n).map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::DN"))
    }
    fn line(&self) -> occt_extrema::Result<Lin> {
        self.c.line().map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::Line"))
    }
    fn circle(&self) -> occt_extrema::Result<Circ> {
        self.c.circle().map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::Circle"))
    }
    fn ellipse(&self) -> occt_extrema::Result<Elips> {
        self.c.ellipse().map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::Ellipse"))
    }
    fn hyperbola(&self) -> occt_extrema::Result<Hypr> {
        self.c.hyperbola().map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::Hyperbola"))
    }
    fn parabola(&self) -> occt_extrema::Result<Parab> {
        self.c.parabola().map_err(|_| occt_extrema::Error::NotImplemented("CurveOnSurface::Parabola"))
    }
    fn bezier(&self) -> occt_extrema::Result<&BezierCurve> {
        self.bz.as_ref().ok_or(occt_extrema::Error::NotImplemented("CurveOnSurface::Bezier"))
    }
    fn bspline(&self) -> occt_extrema::Result<&BSplineCurve> {
        self.bs.as_ref().ok_or(occt_extrema::Error::NotImplemented("CurveOnSurface::BSpline"))
    }
}

/// The closest of Extrema_ExtPC's solutions: (index, square distance), index 0 when none.
fn closest<C: CurveTool + ?Sized>(e: &ExtPC<'_, C>) -> Result<(i32, f64)> {
    let (mut index, mut dist2) = (0, f64::MAX);
    if e.is_done() {
        for i in 1..=e.nb_ext()? {
            let d = e.square_distance(i)?;
            if d < dist2 {
                index = i;
                dist2 = d;
            }
        }
    }
    Ok((index, dist2))
}

/// Project (static, 3D): the parameter of the vertex on the curve.
fn project(c: &HCurve, v: &Vertex) -> Result<Option<f64>> {
    let mut eps2 = bt::tolerance_vertex(v);
    eps2 *= eps2;
    let p = bt::pnt(v);
    let gac = GeomAdaptorCurve::new(c)?;
    let p1 = gac.d0(gac.first_parameter())?;
    let p2 = gac.d0(gac.last_parameter())?;
    let d1 = p1.square_distance(&p);
    let d2 = p2.square_distance(&p);
    if d1 < d2 && d1 <= eps2 {
        return Ok(Some(gac.first_parameter()));
    } else if d2 < d1 && d2 <= eps2 {
        return Ok(Some(gac.last_parameter()));
    }
    let ext = ExtPC::new(&p, &gac, 1.0e-10)?;
    let (index, dist2) = closest(&ext)?;
    if index != 0 && dist2 <= eps2 {
        return Ok(Some(ext.point(index)?.parameter()));
    }
    Ok(None)
}

/// Project (static, on a surface): the parameter of the vertex on the pcurve.
fn project_on_surface(c: &HCurve2d, s: &HSurface, v: &Vertex) -> Result<Option<f64>> {
    let p = bt::pnt(v);
    let mut eps2 = bt::tolerance_vertex(v);
    eps2 *= eps2;
    let hc = occt_geom::Geom2dAdaptorCurve::new(c)?;
    let hs = GeomAdaptorSurface::new(s)?;
    let acos = CurveOnSurface::new(Curve2dAdaptor::Geom(hc), SurfaceAdaptor::Geom(hs))?;
    let p1 = acos.d0(acos.first_parameter())?;
    let p2 = acos.d0(acos.last_parameter())?;
    let d1 = p1.square_distance(&p);
    let d2 = p2.square_distance(&p);
    if d1 < d2 && d1 <= eps2 {
        return Ok(Some(acos.first_parameter()));
    } else if d2 < d1 && d2 <= eps2 {
        return Ok(Some(acos.last_parameter()));
    }
    let (bs, bz) = match acos.get_type() {
        CurveType::BSplineCurve => (acos.bspline().ok(), None),
        CurveType::BezierCurve => (None, acos.bezier().ok()),
        _ => (None, None),
    };
    let tool = CosTool { c: acos, bs, bz };
    let ext = ExtPC::new(&p, &tool, 1.0e-10)?;
    let (index, _) = closest(&ext)?;
    if index != 0 {
        let poc = ext.point(index)?;
        if p.square_distance(&poc.value()) <= prec::square_confusion() {
            return Ok(Some(poc.parameter()));
        }
    }
    Ok(None)
}

fn new_vertex(p: &Pnt, tol: f64) -> Vertex {
    Builder.make_vertex(p, tol)
}

/// Two vertices on P1, P2 with tolerance BRepLib::Precision (one when the points are closer than it).
fn vertices_of(p1: &Pnt, p2: &Pnt) -> (Vertex, Vertex) {
    let tol = precision();
    let v1 = new_vertex(p1, tol);
    let v2 = if p1.distance(p2) < tol { v1.clone() } else { new_vertex(p2, tol) };
    (v1, v2)
}

impl MakeEdge {
    fn fail(e: EdgeError) -> MakeEdge {
        MakeEdge { error: e, ..Default::default() }
    }

    // ---- from vertices / points: a line

    /// BRepLib_MakeEdge(V1, V2): the segment between two vertices.
    pub fn from_vertices(v1: &Vertex, v2: &Vertex) -> Result<MakeEdge> {
        let p1 = bt::pnt(v1);
        let p2 = bt::pnt(v2);
        let l = p1.distance(&p2);
        if l <= gp::resolution() {
            return Ok(MakeEdge::fail(EdgeError::LineThroughIdenticPoints));
        }
        let gl: HCurve = Arc::new(Curve::Line(Line::from_lin(&Lin::from_pnt_dir(p1, occt_gp::Dir::from_vec(Vec3::from_points(&p1, &p2))?))));
        Self::curve_vertices_params(&gl, v1, v2, 0., l)
    }
    /// BRepLib_MakeEdge(P1, P2).
    pub fn from_points(p1: &Pnt, p2: &Pnt) -> Result<MakeEdge> {
        let l = p1.distance(p2);
        if l <= gp::resolution() {
            return Ok(MakeEdge::fail(EdgeError::LineThroughIdenticPoints));
        }
        let gl: HCurve = Arc::new(Curve::Line(Line::from_lin(&Lin::from_pnt_dir(*p1, occt_gp::Dir::from_vec(Vec3::from_points(p1, p2))?))));
        Self::curve_points_params(&gl, p1, p2, 0., l)
    }

    // ---- gp curves (made into Geom curves)

    pub fn line(l: &Lin) -> HCurve {
        Arc::new(Curve::Line(Line::from_lin(l)))
    }
    pub fn circle(c: &Circ) -> HCurve {
        Arc::new(Curve::Circle(Circle::from_circ(c)))
    }
    pub fn ellipse(e: &Elips) -> HCurve {
        Arc::new(Curve::Ellipse(Ellipse::from_elips(e)))
    }
    pub fn hyperbola(h: &Hypr) -> HCurve {
        Arc::new(Curve::Hyperbola(Hyperbola::from_hypr(h)))
    }
    pub fn parabola(p: &Parab) -> HCurve {
        Arc::new(Curve::Parabola(Parabola::from_parab(p)))
    }

    // ---- Geom curves

    /// Init(C): the whole curve.
    pub fn curve(c: &HCurve) -> Result<MakeEdge> {
        Self::curve_params(c, c.first_parameter(), c.last_parameter())
    }
    /// Init(C, p1, p2).
    pub fn curve_params(c: &HCurve, p1: f64, p2: f64) -> Result<MakeEdge> {
        Self::curve_vertices_params(c, &Vertex::default(), &Vertex::default(), p1, p2)
    }
    /// Init(C, P1, P2).
    pub fn curve_points(c: &HCurve, p1: &Pnt, p2: &Pnt) -> Result<MakeEdge> {
        let (v1, v2) = vertices_of(p1, p2);
        Self::curve_vertices(c, &v1, &v2)
    }
    /// Init(C, V1, V2): the parameters by projecting the vertices.
    pub fn curve_vertices(c: &HCurve, v1: &Vertex, v2: &Vertex) -> Result<MakeEdge> {
        let p1 = if v1.is_null() {
            c.first_parameter()
        } else {
            match project(c, v1)? {
                Some(p) => p,
                None => return Ok(MakeEdge::fail(EdgeError::PointProjectionFailed)),
            }
        };
        let p2 = if v2.is_null() {
            c.last_parameter()
        } else {
            match project(c, v2)? {
                Some(p) => p,
                None => return Ok(MakeEdge::fail(EdgeError::PointProjectionFailed)),
            }
        };
        Self::curve_vertices_params(c, v1, v2, p1, p2)
    }
    /// Init(C, P1, P2, p1, p2).
    pub fn curve_points_params(c: &HCurve, p1: &Pnt, p2: &Pnt, pp1: f64, pp2: f64) -> Result<MakeEdge> {
        let (v1, v2) = vertices_of(p1, p2);
        Self::curve_vertices_params(c, &v1, &v2, pp1, pp2)
    }

    /// Init(C, V1, V2, p1, p2): the general case.
    pub fn curve_vertices_params(cc: &HCurve, vv1: &Vertex, vv2: &Vertex, pp1: f64, pp2: f64) -> Result<MakeEdge> {
        let mut c = cc.clone();
        while let Curve::Trimmed(t) = &*c {
            c = t.basis_curve().clone();
        }
        let (mut p1, mut p2) = (pp1, pp2);
        let cf = c.first_parameter();
        let cl = c.last_parameter();
        let epsilon = prec::p_confusion();
        let periodic = c.is_periodic();
        let aca = GeomAdaptorCurve::new(&c)?;
        let (mut v1, mut v2);
        if periodic {
            (p1, p2) = elclib::adjust_periodic(cf, cl, epsilon, p1, p2);
            v1 = vv1.clone();
            v2 = vv2.clone();
        } else {
            if p1 < p2 {
                v1 = vv1.clone();
                v2 = vv2.clone();
            } else {
                v2 = vv1.clone();
                v1 = vv2.clone();
                std::mem::swap(&mut p1, &mut p2);
            }
            if cf - p1 > epsilon || p2 - cl > epsilon {
                return Ok(MakeEdge::fail(EdgeError::ParameterOutOfRange));
            }
            if p2 - p1 <= gp::resolution() {
                return Ok(MakeEdge::fail(EdgeError::LineThroughIdenticPoints));
            }
        }
        let p1inf = prec::is_negative_infinite(p1);
        let p2inf = prec::is_positive_infinite(p2);
        let mut pt1 = Pnt::default();
        let mut pt2 = Pnt::default();
        if !p1inf {
            pt1 = aca.d0(p1)?;
        }
        if !p2inf {
            pt2 = aca.d0(p2)?;
        }
        let preci = precision();
        let mut closed = false;
        let mut degenerated = false;
        if !p1inf && !p2inf {
            closed = pt1.distance(&pt2) <= preci;
        }
        if closed {
            if v1.is_null() && v2.is_null() {
                v1 = new_vertex(&pt1, preci);
                v2 = v1.clone();
            } else if v1.is_null() {
                v1 = v2.clone();
            } else if v2.is_null() {
                v2 = v1.clone();
            } else if !v1.is_same(v2.as_shape()) || pt1.distance(&bt::pnt(&v1)) > preci.max(bt::tolerance_vertex(&v1)) {
                return Ok(MakeEdge::fail(EdgeError::DifferentPointsOnClosedCurve));
            } else {
                let pm = aca.d0((p1 + p2) / 2.)?;
                if pt1.distance(&pm) < preci {
                    degenerated = true;
                }
            }
        } else {
            if p1inf {
                if !v1.is_null() {
                    return Ok(MakeEdge::fail(EdgeError::PointWithInfiniteParameter));
                }
            } else if v1.is_null() {
                v1 = new_vertex(&pt1, preci);
            } else if pt1.distance(&bt::pnt(&v1)) > preci.max(bt::tolerance_vertex(&v1)) {
                return Ok(MakeEdge::fail(EdgeError::DifferentsPointAndParameter));
            }
            if p2inf {
                if !v2.is_null() {
                    return Ok(MakeEdge::fail(EdgeError::PointWithInfiniteParameter));
                }
            } else if v2.is_null() {
                v2 = new_vertex(&pt2, preci);
            } else if pt2.distance(&bt::pnt(&v2)) > preci.max(bt::tolerance_vertex(&v2)) {
                return Ok(MakeEdge::fail(EdgeError::DifferentsPointAndParameter));
            }
        }
        v1.set_orientation(Orientation::Forward);
        v2.set_orientation(Orientation::Reversed);
        let b = Builder;
        let e = b.make_edge(Some(c), preci);
        if !v1.is_null() {
            b.add(e.as_shape(), v1.as_shape())?;
        }
        if !v2.is_null() {
            b.add(e.as_shape(), v2.as_shape())?;
        }
        b.range(&e, p1, p2, false)?;
        b.degenerated(&e, degenerated)?;
        e.set_closed(closed);
        Ok(MakeEdge { edge: e, vertex1: v1, vertex2: v2, error: EdgeError::EdgeDone, done: true })
    }

    // ---- pcurve on a surface

    /// Init(C, S): the whole pcurve.
    pub fn pcurve(c: &HCurve2d, s: &HSurface) -> Result<MakeEdge> {
        Self::pcurve_params(c, s, c.first_parameter(), c.last_parameter())
    }
    /// Init(C, S, p1, p2).
    pub fn pcurve_params(c: &HCurve2d, s: &HSurface, p1: f64, p2: f64) -> Result<MakeEdge> {
        Self::pcurve_vertices_params(c, s, &Vertex::default(), &Vertex::default(), p1, p2)
    }
    /// Init(C, S, P1, P2).
    pub fn pcurve_points(c: &HCurve2d, s: &HSurface, p1: &Pnt, p2: &Pnt) -> Result<MakeEdge> {
        let (v1, v2) = vertices_of(p1, p2);
        Self::pcurve_vertices(c, s, &v1, &v2)
    }
    /// Init(C, S, V1, V2).
    pub fn pcurve_vertices(c: &HCurve2d, s: &HSurface, v1: &Vertex, v2: &Vertex) -> Result<MakeEdge> {
        let p1 = if v1.is_null() {
            c.first_parameter()
        } else {
            match project_on_surface(c, s, v1)? {
                Some(p) => p,
                None => return Ok(MakeEdge::fail(EdgeError::PointProjectionFailed)),
            }
        };
        let p2 = if v2.is_null() {
            c.last_parameter()
        } else {
            match project_on_surface(c, s, v2)? {
                Some(p) => p,
                None => return Ok(MakeEdge::fail(EdgeError::PointProjectionFailed)),
            }
        };
        Self::pcurve_vertices_params(c, s, v1, v2, p1, p2)
    }
    /// Init(C, S, P1, P2, p1, p2).
    pub fn pcurve_points_params(c: &HCurve2d, s: &HSurface, p1: &Pnt, p2: &Pnt, pp1: f64, pp2: f64) -> Result<MakeEdge> {
        let (v1, v2) = vertices_of(p1, p2);
        Self::pcurve_vertices_params(c, s, &v1, &v2, pp1, pp2)
    }

    /// Init(C, S, V1, V2, p1, p2): an edge with only a pcurve (no 3D curve); reversed when p1 > p2 on a
    /// non-periodic pcurve.
    pub fn pcurve_vertices_params(
        cc: &HCurve2d,
        s: &HSurface,
        vv1: &Vertex,
        vv2: &Vertex,
        pp1: f64,
        pp2: f64,
    ) -> Result<MakeEdge> {
        let mut c = cc.clone();
        while let Curve2d::Trimmed(t) = &*c {
            c = t.basis_curve().clone();
        }
        let (mut p1, mut p2) = (pp1, pp2);
        let cf = c.first_parameter();
        let cl = c.last_parameter();
        let epsilon = prec::p_confusion();
        let periodic = c.is_periodic();
        let (mut v1, mut v2);
        let mut reverse = false;
        if periodic {
            (p1, p2) = elclib::adjust_periodic(cf, cl, epsilon, p1, p2);
            v1 = vv1.clone();
            v2 = vv2.clone();
        } else {
            if p1 < p2 {
                v1 = vv1.clone();
                v2 = vv2.clone();
            } else {
                v2 = vv1.clone();
                v1 = vv2.clone();
                std::mem::swap(&mut p1, &mut p2);
                reverse = true;
            }
            if cf - p1 > epsilon || p2 - cl > epsilon {
                return Ok(MakeEdge::fail(EdgeError::ParameterOutOfRange));
            }
        }
        let p1inf = prec::is_negative_infinite(p1);
        let p2inf = prec::is_positive_infinite(p2);
        let mut pt1 = Pnt::default();
        let mut pt2 = Pnt::default();
        if !p1inf {
            let q = c.d0(p1)?;
            pt1 = s.d0(q.x(), q.y())?;
        }
        if !p2inf {
            let q = c.d0(p2)?;
            pt2 = s.d0(q.x(), q.y())?;
        }
        let preci = precision();
        let mut closed = false;
        if !p1inf && !p2inf {
            closed = pt1.distance(&pt2) <= preci;
        }
        if closed {
            if v1.is_null() && v2.is_null() {
                v1 = new_vertex(&pt1, preci);
                v2 = v1.clone();
            } else if v1.is_null() {
                v1 = v2.clone();
            } else if v2.is_null() {
                v2 = v1.clone();
            } else if !v1.is_same(v2.as_shape()) || pt1.distance(&bt::pnt(&v1)) > preci.max(bt::tolerance_vertex(&v1)) {
                return Ok(MakeEdge::fail(EdgeError::DifferentPointsOnClosedCurve));
            }
        } else {
            if p1inf {
                if !v1.is_null() {
                    return Ok(MakeEdge::fail(EdgeError::PointWithInfiniteParameter));
                }
            } else if v1.is_null() {
                v1 = new_vertex(&pt1, preci);
            } else if pt1.distance(&bt::pnt(&v1)) > preci.max(bt::tolerance_vertex(&v1)) {
                return Ok(MakeEdge::fail(EdgeError::DifferentsPointAndParameter));
            }
            if p2inf {
                if !v2.is_null() {
                    return Ok(MakeEdge::fail(EdgeError::PointWithInfiniteParameter));
                }
            } else if v2.is_null() {
                v2 = new_vertex(&pt2, preci);
            } else if pt2.distance(&bt::pnt(&v2)) > preci.max(bt::tolerance_vertex(&v2)) {
                return Ok(MakeEdge::fail(EdgeError::DifferentsPointAndParameter));
            }
        }
        v1.set_orientation(Orientation::Forward);
        v2.set_orientation(Orientation::Reversed);
        let b = Builder;
        let mut e = b.make_edge_empty();
        b.update_edge_pcurve(&e, Some(c), Some(s), &Location::default(), preci)?;
        if !v1.is_null() {
            b.add(e.as_shape(), v1.as_shape())?;
        }
        if !v2.is_null() {
            b.add(e.as_shape(), v2.as_shape())?;
        }
        b.range(&e, p1, p2, false)?;
        if reverse {
            e.set_orientation(Orientation::Reversed);
        }
        Ok(MakeEdge { edge: e, vertex1: v1, vertex2: v2, error: EdgeError::EdgeDone, done: true })
    }

    // ---- results

    pub fn is_done(&self) -> bool {
        self.done
    }
    /// Error().
    pub fn error(&self) -> EdgeError {
        self.error
    }
    /// Edge() (StdFail_NotDone when not done).
    pub fn edge(&self) -> Result<&Edge> {
        if self.done {
            Ok(&self.edge)
        } else {
            Err(Error::NotDone("BRep_API: command not done"))
        }
    }
    /// Vertex1() / Vertex2() (StdFail_NotDone when not done).
    pub fn vertex1(&self) -> Result<&Vertex> {
        self.edge().map(|_| &self.vertex1)
    }
    pub fn vertex2(&self) -> Result<&Vertex> {
        self.edge().map(|_| &self.vertex2)
    }
}
