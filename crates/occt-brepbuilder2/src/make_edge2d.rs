//! BRepLib_MakeEdge2d / BRepBuilderAPI_MakeEdge2d (TKTopAlgo/BRepLib/BRepLib_MakeEdge2d.cxx): an edge holding only
//! a 2D curve on BRepLib::Plane() (the XOY plane; changing that plane is not ported). Vertices are projected on the
//! plane to get their UV points.

use crate::error::Result;
use occt_brepbuilder::EdgeError;
use occt_classify::ext_pc2d::ExtPC2d;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{CurveType, Geom2dAdaptorCurve, HSurface, Plane, Surface};
use occt_gp::{elclib, elslib, gp, precision as prec, Ax2d, Ax3, Dir2d, Pnt, Pnt2d, Vec2d};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Location, Orientation, Vertex};
use std::sync::Arc;

/// BRepLib::Plane(): the default XOY plane.
fn plane() -> Ax3 {
    Ax3::default()
}

/// The one Geom_Plane handle of BRepLib::Plane(): every edge shares it (BRepTools::Write lists it once).
fn plane_surface() -> HSurface {
    static PLANE: std::sync::OnceLock<HSurface> = std::sync::OnceLock::new();
    PLANE.get_or_init(|| Arc::new(Surface::Plane(Plane::new(plane())))).clone()
}

fn point(p: &Pnt2d) -> Pnt {
    elslib::plane_value(p.x(), p.y(), &plane())
}

fn project_vertex(v: &Vertex) -> Pnt2d {
    let p = bt::pnt(v);
    let (u, vv) = elslib::plane_parameters(&plane(), &p);
    Pnt2d::new(u, vv)
}

/// Project(C, V, p): None when the extrema fail (PointProjectionFailed). An extrema done with no solution leaves
/// the parameter uninitialised in OCCT (undefined behaviour): Err(NotImplemented) here.
fn project(c: &HCurve2d, v: &Vertex) -> Result<Option<f64>> {
    let p = project_vertex(v);
    let ac = Geom2dAdaptorCurve::new(c)?;
    match ac.get_type() {
        CurveType::Line => Ok(Some(elclib::line_parameter_2d(ac.line()?.position(), &p))),
        CurveType::Circle => Ok(Some(elclib::circle_parameter_2d(ac.circle()?.position(), &p))),
        _ => {
            let ext = ExtPC2d::new(&p, &ac, 1.0e-10)?;
            if !ext.is_done() {
                return Ok(None);
            }
            let n = ext.nb_ext()?;
            let mut d2 = prec::REAL_LAST;
            let mut par = None;
            for i in 1..=n {
                let dd2 = ext.square_distance(i)?;
                if dd2 < d2 {
                    d2 = dd2;
                    par = Some(ext.point(i)?.parameter());
                }
            }
            par.map(Some).ok_or(crate::Error::NotImplemented("BRepLib_MakeEdge2d: projection with no extremum (OCCT reads an uninitialised parameter)"))
        }
    }
}

/// The result of BRepLib_MakeEdge2d: the error, and when done the edge and its two vertices.
#[derive(Clone, Debug)]
pub struct MakeEdge2d {
    pub error: EdgeError,
    pub edge: Option<Edge>,
    pub vertex1: Vertex,
    pub vertex2: Vertex,
}

impl MakeEdge2d {
    fn failed(error: EdgeError) -> MakeEdge2d {
        MakeEdge2d { error, edge: None, vertex1: Vertex::default(), vertex2: Vertex::default() }
    }

    pub fn is_done(&self) -> bool {
        self.edge.is_some()
    }

    fn line(p1: &Pnt2d, p2: &Pnt2d) -> Result<Option<(HCurve2d, f64)>> {
        let l = p1.distance(p2);
        if l <= gp::resolution() {
            return Ok(None);
        }
        let d = Dir2d::from_vec(&Vec2d::from_points(p1, p2))?;
        Ok(Some((Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(*p1, d)))), l)))
    }

    /// MakeEdge2d(V1, V2): the segment between the projections of the vertices.
    pub fn from_vertices(v1: &Vertex, v2: &Vertex) -> Result<MakeEdge2d> {
        let p1 = project_vertex(v1);
        let p2 = project_vertex(v2);
        match Self::line(&p1, &p2)? {
            None => Ok(Self::failed(EdgeError::LineThroughIdenticPoints)),
            Some((gl, l)) => Self::curve_vertices_params(&gl, v1, v2, 0., l),
        }
    }

    /// MakeEdge2d(P1, P2).
    pub fn from_points(p1: &Pnt2d, p2: &Pnt2d) -> Result<MakeEdge2d> {
        match Self::line(p1, p2)? {
            None => Ok(Self::failed(EdgeError::LineThroughIdenticPoints)),
            Some((gl, l)) => Self::curve_points_params(&gl, p1, p2, 0., l),
        }
    }

    /// Init(C).
    pub fn curve(c: &HCurve2d) -> Result<MakeEdge2d> {
        Self::curve_params(c, c.first_parameter(), c.last_parameter())
    }

    /// Init(C, p1, p2).
    pub fn curve_params(c: &HCurve2d, p1: f64, p2: f64) -> Result<MakeEdge2d> {
        Self::curve_vertices_params(c, &Vertex::default(), &Vertex::default(), p1, p2)
    }

    fn vertices_of(p1: &Pnt2d, p2: &Pnt2d) -> (Vertex, Vertex) {
        let b = Builder;
        let v1 = b.make_vertex(&point(p1), prec::confusion());
        let v2 = if p1.distance(p2) < prec::confusion() { v1.clone() } else { b.make_vertex(&point(p2), prec::confusion()) };
        (v1, v2)
    }

    /// Init(C, P1, P2).
    pub fn curve_points(c: &HCurve2d, p1: &Pnt2d, p2: &Pnt2d) -> Result<MakeEdge2d> {
        let (v1, v2) = Self::vertices_of(p1, p2);
        Self::curve_vertices(c, &v1, &v2)
    }

    /// Init(C, V1, V2): the parameters by projecting the vertices.
    pub fn curve_vertices(c: &HCurve2d, v1: &Vertex, v2: &Vertex) -> Result<MakeEdge2d> {
        let p1 = if v1.is_null() {
            c.first_parameter()
        } else {
            match project(c, v1)? {
                Some(p) => p,
                None => return Ok(Self::failed(EdgeError::PointProjectionFailed)),
            }
        };
        let p2 = if v2.is_null() {
            c.last_parameter()
        } else {
            match project(c, v2)? {
                Some(p) => p,
                None => return Ok(Self::failed(EdgeError::PointProjectionFailed)),
            }
        };
        Self::curve_vertices_params(c, v1, v2, p1, p2)
    }

    /// Init(C, P1, P2, p1, p2).
    pub fn curve_points_params(c: &HCurve2d, p1: &Pnt2d, p2: &Pnt2d, u1: f64, u2: f64) -> Result<MakeEdge2d> {
        let (v1, v2) = Self::vertices_of(p1, p2);
        Self::curve_vertices_params(c, &v1, &v2, u1, u2)
    }

    /// Init(C, V1, V2, p1, p2).
    pub fn curve_vertices_params(cc: &HCurve2d, vv1: &Vertex, vv2: &Vertex, pp1: f64, pp2: f64) -> Result<MakeEdge2d> {
        let mut c = cc.clone();
        while let Curve2d::Trimmed(t) = c.as_ref() {
            c = t.basis_curve().clone();
        }
        let (mut p1, mut p2) = (pp1, pp2);
        let cf = c.first_parameter();
        let cl = c.last_parameter();
        let epsilon = prec::confusion();
        let (mut v1, mut v2);
        if c.is_periodic() {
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
                return Ok(Self::failed(EdgeError::ParameterOutOfRange));
            }
        }
        let p1inf = prec::is_negative_infinite(p1);
        let p2inf = prec::is_positive_infinite(p2);
        let mut pp1 = Pnt2d::new(0., 0.);
        let mut pp2 = Pnt2d::new(0., 0.);
        if !p1inf {
            pp1 = c.value(p1)?;
        }
        if !p2inf {
            pp2 = c.value(p2)?;
        }
        let preci = prec::confusion();
        let b = Builder;
        let closed = !p1inf && !p2inf && pp1.distance(&pp2) <= preci;
        if closed {
            if v1.is_null() && v2.is_null() {
                v1 = b.make_vertex(&point(&pp1), preci);
                v2 = v1.clone();
            } else if v1.is_null() {
                v1 = v2.clone();
            } else if v2.is_null() {
                v2 = v1.clone();
            } else if !v1.is_same(v2.as_shape()) || point(&pp1).distance(&bt::pnt(&v1)) > preci {
                return Ok(Self::failed(EdgeError::DifferentPointsOnClosedCurve));
            }
        } else {
            if p1inf {
                if !v1.is_null() {
                    return Ok(Self::failed(EdgeError::PointWithInfiniteParameter));
                }
            } else if v1.is_null() {
                v1 = b.make_vertex(&point(&pp1), preci);
            }
            if p2inf {
                if !v2.is_null() {
                    return Ok(Self::failed(EdgeError::PointWithInfiniteParameter));
                }
            } else if v2.is_null() {
                v2 = b.make_vertex(&point(&pp2), preci);
            }
        }
        if !v1.is_null() {
            v1.set_orientation(Orientation::Forward);
        }
        if !v2.is_null() {
            v2.set_orientation(Orientation::Reversed);
        }
        let e = b.make_edge_empty();
        b.update_edge_pcurve(&e, Some(c), Some(&plane_surface()), &Location::default(), preci)?;
        if !v1.is_null() {
            b.add(e.as_shape(), v1.as_shape())?;
        }
        if !v2.is_null() {
            b.add(e.as_shape(), v2.as_shape())?;
        }
        b.range(&e, p1, p2, false)?;
        Ok(MakeEdge2d { error: EdgeError::EdgeDone, edge: Some(e), vertex1: v1, vertex2: v2 })
    }
}
