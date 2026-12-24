//! B-rep assembly of the regions and envelopes this crate computes.

use crate::fit::{fit_curve, CurveFit};
use crate::motion::{cross, scale, V3};
use crate::planar::{Boundary, EdgeGeom, Frame, P2};
use crate::EnvelopeError;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_geom::{BSplineCurve, Circle, Curve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_prim::prism::MakePrism;
use occt_topo::{Builder, Edge, Face, Shape, Vertex, Wire};
use std::sync::Arc;

pub(crate) fn pnt(p: V3) -> Pnt {
    Pnt::new(p[0], p[1], p[2])
}

pub(crate) fn dir(v: V3) -> Result<Dir, EnvelopeError> {
    Dir::new(v[0], v[1], v[2]).map_err(|e| EnvelopeError::Kernel(format!("direction: {e}")))
}

fn kernel<E: std::fmt::Display>(what: &str) -> impl Fn(E) -> EnvelopeError + '_ {
    move |e| EnvelopeError::Kernel(format!("{what}: {e}"))
}

/// The OCCT B-spline curve of a fit.
pub(crate) fn bspline_curve(f: &CurveFit<3>) -> Result<HCurve, EnvelopeError> {
    let poles: Vec<Pnt> = f.poles.iter().map(|p| pnt(*p)).collect();
    let c = BSplineCurve::new(poles, f.knots.clone(), f.mults.clone(), f.degree as i32, false)
        .map_err(kernel("B-spline curve"))?;
    Ok(Arc::new(Curve::BSpline(c)))
}

/// The largest deviation any fitted curve of a planar region had from its exact curve.
#[derive(Clone, Copy, Debug, Default)]
pub struct FitReport {
    pub max_error: f64,
    pub curves: usize,
}

/// The face of a planar region in its frame's plane, with its fits' report.
pub fn planar_faces(b: &Boundary, frame: &Frame, tol: f64) -> Result<(Vec<Face>, FitReport), EnvelopeError> {
    let mut report = FitReport::default();
    let n = frame.normal;
    let mut wires: Vec<(Wire, f64, Vec<P2>)> = Vec::new();
    for lp in &b.loops {
        let verts: Vec<Vertex> =
            lp.iter().map(|e| Builder.make_vertex(&pnt(frame.to3(e.start)), 1e-7)).collect();
        let mut edges: Vec<Edge> = Vec::new();
        for (k, e) in lp.iter().enumerate() {
            let v1 = &verts[k];
            let v2 = &verts[(k + 1) % verts.len()];
            let edge = match e.geom {
                EdgeGeom::Line => MakeEdge::from_vertices(v1, v2).map_err(kernel("line edge"))?.edge().map_err(kernel("line edge"))?.clone(),
                EdgeGeom::Arc { c, r, a0, a1 } => {
                    let (nn, s) = if a1 >= a0 { (n, 1.0) } else { (scale(n, -1.0), -1.0) };
                    let ax = Ax2::new(pnt(frame.to3(c)), dir(nn)?, dir(frame.ex)?).map_err(kernel("arc axes"))?;
                    let circ: HCurve = Arc::new(Curve::Circle(Circle::new(ax, r).map_err(kernel("circle"))?));
                    MakeEdge::curve_vertices_params(&circ, v1, v2, s * a0, s * a1)
                        .map_err(kernel("arc edge"))?
                        .edge()
                        .map_err(kernel("arc edge"))?
                        .clone()
                }
                EdgeGeom::Curve => {
                    let f = |w: f64| frame.to3(b.eval(e, w));
                    let fit = fit_curve::<3>(&f, 0.0, 1.0, tol, 8).map_err(|x| EnvelopeError::Approximation(x.0))?;
                    report.max_error = report.max_error.max(fit.error);
                    report.curves += 1;
                    let c = bspline_curve(&fit)?;
                    MakeEdge::curve_vertices_params(&c, v1, v2, 0.0, 1.0)
                        .map_err(kernel("curve edge"))?
                        .edge()
                        .map_err(kernel("curve edge"))?
                        .clone()
                }
            };
            edges.push(edge);
        }
        let w = MakeWire::from_edges(&edges).map_err(kernel("wire"))?.wire().map_err(kernel("wire"))?.clone();
        let area = b.loop_area(lp);
        // a polygon through points along the loop, for nesting
        let mut poly = Vec::new();
        for e in lp {
            for j in 0..16 {
                poly.push(b.eval(e, j as f64 / 16.0));
            }
        }
        wires.push((w, area, poly));
    }
    let plane: HSurface = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(pnt(frame.origin), dir(n)?, dir(frame.ex)?).map_err(kernel("plane axes"))?,
    )));
    let outers: Vec<usize> = (0..wires.len()).filter(|&i| wires[i].1 > 0.0).collect();
    if outers.is_empty() {
        return Err(EnvelopeError::Topology("the region has no outer boundary".into()));
    }
    // each hole belongs to the smallest outer boundary round it (the boundary's loops do not
    // cross, so the outers round a point are nested)
    let mut holes: Vec<Vec<usize>> = vec![Vec::new(); outers.len()];
    for (i, (_, a, poly)) in wires.iter().enumerate() {
        if *a >= 0.0 {
            continue;
        }
        let owner = (0..outers.len())
            .filter(|&k| inside(&wires[outers[k]].2, poly[0]))
            .min_by(|&x, &y| wires[outers[x]].1.total_cmp(&wires[outers[y]].1))
            .ok_or_else(|| EnvelopeError::Topology("a hole lies outside every outer boundary".into()))?;
        holes[owner].push(i);
    }
    let mut faces = Vec::new();
    for (k, &o) in outers.iter().enumerate() {
        let mut mf = MakeFace::surface_wire(&plane, &wires[o].0, true).map_err(kernel("face"))?;
        for &h in &holes[k] {
            mf.add(&wires[h].0).map_err(kernel("hole"))?;
        }
        faces.push(mf.face_result().map_err(kernel("face"))?.clone());
    }
    Ok((faces, report))
}

fn inside(poly: &[P2], x: P2) -> bool {
    let mut c = false;
    for i in 0..poly.len() {
        let a = poly[i];
        let b = poly[(i + 1) % poly.len()];
        if (a[1] > x[1]) != (b[1] > x[1]) && x[0] < a[0] + (x[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]) {
            c = !c;
        }
    }
    c
}

/// The solid of planar faces carried from `z0` to `z1` along their frame's normal: one solid,
/// or a compound of the solids when the region is in pieces.
pub fn extrude(faces: &[Face], frame: &Frame, z0: f64, z1: f64) -> Result<Shape, EnvelopeError> {
    let solids = faces.iter().map(|f| extrude_one(f, frame, z0, z1)).collect::<Result<Vec<_>, _>>()?;
    if solids.len() == 1 {
        return Ok(solids.into_iter().next().unwrap());
    }
    let bld = Builder;
    let c = bld.make_compound();
    let cs = c.as_shape().clone();
    for s in &solids {
        bld.add(&cs, s).map_err(kernel("compound"))?;
    }
    Ok(cs)
}

fn extrude_one(face: &Face, frame: &Frame, z0: f64, z1: f64) -> Result<Shape, EnvelopeError> {
    let n = frame.normal;
    let moved = if z0 != 0.0 {
        let mut t = occt_gp::Trsf::new();
        t.set_translation(&Vec3::new(n[0] * z0, n[1] * z0, n[2] * z0));
        let tr = occt_brepbuilder2::modifier::Transform::new(face.as_shape(), &t, true).map_err(kernel("move"))?;
        tr.shape().map_err(kernel("move"))?.clone()
    } else {
        face.as_shape().clone()
    };
    let d = z1 - z0;
    let p = MakePrism::new(&moved, &Vec3::new(n[0] * d, n[1] * d, n[2] * d), false, true).map_err(kernel("prism"))?;
    let s = p.shape.clone();
    let _ = cross;
    Ok(s)
}
