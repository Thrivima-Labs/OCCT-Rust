//! BRepLib_MakeEdge's vertex projections (the static `Project` functions of BRepLib_MakeEdge.cxx) on the
//! Extrema_ExtPC of this crate, which has the GCPnts branch occt-extrema lacks.
//!
//! occt-brepbuilder's [`MakeEdge`] (finished, not edited here) returns `Err(NotImplemented)` when a projection
//! needs Extrema_CurveTool::DeflCurvIntervals's GCPnts_TangentialDeflection branch (offset curves, curves on
//! surfaces with one C2 interval). [`MakeEdgeP`] runs the constructors that project vertices: it projects here and
//! hands the parameters to occt-brepbuilder's general constructors, exactly the call sequence of BRepLib_MakeEdge's
//! Init(C, V1, V2) and Init(C, S, V1, V2). The other constructors do not project and are occt-brepbuilder's.
//!
//! Follow-up: once occt-extrema has the GCPnts branch, this module goes away.

use occt_brepadaptor::{Curve2dAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_brepbuilder::{precision, MakeEdge};
use occt_extrema::CurveTool;
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{
    BSplineCurve, BezierCurve, CurveType, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, HCurve, HSurface, Shape,
};
use occt_gp::{precision as prec, Circ, Elips, Hypr, Lin, Parab, Pnt, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Vertex};

use crate::extrema::ExtPC;
use crate::Result;

/// Adaptor errors as Extrema sees them (OCCT: the same exception unwinding through Extrema_ExtPC).
fn ad(e: occt_brepadaptor::Error) -> occt_extrema::Error {
    use occt_brepadaptor::Error as A;
    use occt_extrema::Error as X;
    match e {
        A::Geom(g) => X::Geom(g),
        A::Gp(g) => X::Gp(g),
        A::NoSuchObject(m) => X::NoSuchObject(m),
        A::NotImplemented(m) => X::NotImplemented(m),
        A::Domain(m) => X::Domain(m),
        A::OutOfRange(m) => X::OutOfRange(m),
        A::Construction(m) => X::Construction(m),
        A::NullObject(m) | A::Failure(m) => X::NotDone(m),
        A::Topo(_) | A::Bnd(_) => X::NotDone("Adaptor3d_CurveOnSurface"),
    }
}

/// Adaptor3d_CurveOnSurface seen by Extrema_ExtPC (the B-spline / Bezier it builds kept alive here).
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
        self.c.nb_intervals(s).map_err(ad)
    }
    fn intervals(&self, s: Shape) -> occt_extrema::Result<Vec<f64>> {
        self.c.intervals(s).map_err(ad)
    }
    fn is_periodic(&self) -> occt_extrema::Result<bool> {
        self.c.is_periodic().map_err(ad)
    }
    fn period(&self) -> occt_extrema::Result<f64> {
        self.c.period().map_err(ad)
    }
    /// Extrema_CurveTool::Resolution has no error path here; the adaptor's never fails on the curves
    /// MakeEdge builds (it is the same fallback as occt-brepbuilder's).
    fn resolution(&self, r3d: f64) -> f64 {
        self.c.resolution(r3d).unwrap_or(0.0)
    }
    fn value(&self, u: f64) -> occt_extrema::Result<Pnt> {
        self.c.d0(u).map_err(ad)
    }
    fn d1(&self, u: f64) -> occt_extrema::Result<(Pnt, Vec3)> {
        let d = self.c.d1(u).map_err(ad)?;
        Ok((d.p, d.d1))
    }
    fn d2(&self, u: f64) -> occt_extrema::Result<(Pnt, Vec3, Vec3)> {
        let d = self.c.d2(u).map_err(ad)?;
        Ok((d.p, d.d1, d.d2))
    }
    fn dn(&self, u: f64, n: i32) -> occt_extrema::Result<Vec3> {
        self.c.dn(u, n).map_err(ad)
    }
    fn line(&self) -> occt_extrema::Result<Lin> {
        self.c.line().map_err(ad)
    }
    fn circle(&self) -> occt_extrema::Result<Circ> {
        self.c.circle().map_err(ad)
    }
    fn ellipse(&self) -> occt_extrema::Result<Elips> {
        self.c.ellipse().map_err(ad)
    }
    fn hyperbola(&self) -> occt_extrema::Result<Hypr> {
        self.c.hyperbola().map_err(ad)
    }
    fn parabola(&self) -> occt_extrema::Result<Parab> {
        self.c.parabola().map_err(ad)
    }
    fn bezier(&self) -> occt_extrema::Result<&BezierCurve> {
        self.bz.as_ref().ok_or(occt_extrema::Error::NoSuchObject("Adaptor3d_CurveOnSurface::Bezier"))
    }
    fn bspline(&self) -> occt_extrema::Result<&BSplineCurve> {
        self.bs.as_ref().ok_or(occt_extrema::Error::NoSuchObject("Adaptor3d_CurveOnSurface::BSpline"))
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
pub fn project(c: &HCurve, v: &Vertex) -> Result<Option<f64>> {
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
pub fn project_on_surface(c: &HCurve2d, s: &HSurface, v: &Vertex) -> Result<Option<f64>> {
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

/// Two vertices on P1, P2 with tolerance BRepLib::Precision (one when the points are closer than it).
fn vertices_of(p1: &Pnt, p2: &Pnt) -> (Vertex, Vertex) {
    let tol = precision();
    let v1 = Builder.make_vertex(p1, tol);
    let v2 = if p1.distance(p2) < tol { v1.clone() } else { Builder.make_vertex(p2, tol) };
    (v1, v2)
}

/// The BRepLib_MakeEdge constructors that project vertices, on this crate's Extrema_ExtPC.
pub struct MakeEdgeP;

impl MakeEdgeP {
    /// Init(C, V1, V2): the parameters by projecting the vertices (PointProjectionFailed when one does not
    /// project: BRepLib_MakeEdge() state, not done).
    pub fn curve_vertices(c: &HCurve, v1: &Vertex, v2: &Vertex) -> Result<MakeEdge> {
        let p1 = if v1.is_null() {
            c.first_parameter()
        } else {
            match project(c, v1)? {
                Some(p) => p,
                None => return Ok(MakeEdge::default()),
            }
        };
        let p2 = if v2.is_null() {
            c.last_parameter()
        } else {
            match project(c, v2)? {
                Some(p) => p,
                None => return Ok(MakeEdge::default()),
            }
        };
        Ok(MakeEdge::curve_vertices_params(c, v1, v2, p1, p2)?)
    }
    /// Init(C, P1, P2).
    pub fn curve_points(c: &HCurve, p1: &Pnt, p2: &Pnt) -> Result<MakeEdge> {
        let (v1, v2) = vertices_of(p1, p2);
        Self::curve_vertices(c, &v1, &v2)
    }
    /// Init(C, S, V1, V2).
    pub fn pcurve_vertices(c: &HCurve2d, s: &HSurface, v1: &Vertex, v2: &Vertex) -> Result<MakeEdge> {
        let p1 = if v1.is_null() {
            c.first_parameter()
        } else {
            match project_on_surface(c, s, v1)? {
                Some(p) => p,
                None => return Ok(MakeEdge::default()),
            }
        };
        let p2 = if v2.is_null() {
            c.last_parameter()
        } else {
            match project_on_surface(c, s, v2)? {
                Some(p) => p,
                None => return Ok(MakeEdge::default()),
            }
        };
        Ok(MakeEdge::pcurve_vertices_params(c, s, v1, v2, p1, p2)?)
    }
    /// Init(C, S, P1, P2).
    pub fn pcurve_points(c: &HCurve2d, s: &HSurface, p1: &Pnt, p2: &Pnt) -> Result<MakeEdge> {
        let (v1, v2) = vertices_of(p1, p2);
        Self::pcurve_vertices(c, s, &v1, &v2)
    }
}

