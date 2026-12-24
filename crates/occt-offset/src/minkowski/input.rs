//! Reads a convex solid into its Gauss map: the great-circle arcs of its cylinder faces and sharp
//! edges, each with its core segment and radius. Planar faces, sphere patches and sharp vertices
//! need no record of their own: they are the vertices and regions the arcs bound, and a region's
//! core point is the end of the core segment of every arc round it.

use std::f64::consts::TAU;

use occt_geom::{Curve, GeomCurve, Surface};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Face, IndexedMapOfShape, Orientation, Shape, ShapeEnum, Vertex};

use super::vec3::*;
use super::{MinkowskiError, MinkowskiResult};

/// The normals of a segment-cored feature: a counterclockwise arc about `pole` from `start`.
#[derive(Debug, Clone)]
pub(super) struct GaussArc {
    pub pole: V3,
    pub start: V3,
    pub sweep: f64,
    /// Core segment ends: `lo` lies towards `-pole`, `hi` towards `+pole`.
    pub lo: V3,
    pub hi: V3,
    pub radius: f64,
}

impl GaussArc {
    pub fn end(&self) -> V3 {
        turn(self.start, self.pole, self.sweep)
    }

    fn flipped(&self) -> GaussArc {
        GaussArc {
            pole: scale(self.pole, -1.0),
            start: self.end(),
            sweep: self.sweep,
            lo: self.hi,
            hi: self.lo,
            radius: self.radius,
        }
    }
}

/// A convex solid as the overlay needs it.
#[derive(Debug, Clone)]
pub(super) struct Body {
    pub name: String,
    pub arcs: Vec<GaussArc>,
    /// The sphere of a body with no arcs (a ball): its whole Gauss sphere is one region.
    pub ball: Option<(V3, f64)>,
    /// Bounding-box diagonal.
    pub size: f64,
    /// Positional tolerance: the input's own vertex tolerance, at least `1e-9 * size`.
    pub tol: f64,
}

#[derive(Debug, Clone, Copy)]
enum Geo {
    Plane {
        n: V3,
        p: V3,
    },
    /// `pole = x × y`: normals turn counterclockwise about it as `u` grows.
    Cylinder {
        o: V3,
        axis: V3,
        pole: V3,
        r: f64,
    },
    Sphere {
        c: V3,
        r: f64,
    },
}

impl Geo {
    fn outward(&self, p: V3) -> Option<V3> {
        match *self {
            Geo::Plane { n, .. } => Some(n),
            Geo::Cylinder { o, axis, .. } => {
                let q = sub(p, o);
                unit(sub(q, scale(axis, dot(q, axis))))
            }
            Geo::Sphere { c, .. } => unit(sub(p, c)),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Geo::Plane { .. } => "plane",
            Geo::Cylinder { .. } => "cylinder",
            Geo::Sphere { .. } => "sphere",
        }
    }
}

fn surface_name(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "a plane",
        Surface::Cylinder(_) => "a cylinder",
        Surface::Cone(_) => "a cone",
        Surface::Sphere(_) => "a sphere",
        Surface::Torus(_) => "a torus",
        Surface::Bezier(_) => "a Bezier surface",
        Surface::BSpline(_) => "a B-spline surface",
        Surface::RectangularTrimmed(_) => "a trimmed surface",
        Surface::Offset(_) => "an offset surface",
        Surface::LinearExtrusion(_) => "a surface of linear extrusion",
        Surface::Revolution(_) => "a surface of revolution",
    }
}

fn curve_name(c: &Curve) -> &'static str {
    match c {
        Curve::Line(_) => "line",
        Curve::Circle(_) => "circle",
        Curve::Ellipse(_) => "ellipse",
        Curve::Hyperbola(_) => "hyperbola",
        Curve::Parabola(_) => "parabola",
        Curve::Bezier(_) => "Bezier curve",
        Curve::BSpline(_) => "B-spline curve",
        Curve::Trimmed(_) => "trimmed curve",
        Curve::Offset(_) => "offset curve",
    }
}

fn basis_surface(s: &Surface) -> &Surface {
    match s {
        Surface::RectangularTrimmed(rt) => basis_surface(rt.basis_surface().as_ref()),
        other => other,
    }
}

fn basis_curve(c: &Curve) -> &Curve {
    match c {
        Curve::Trimmed(tc) => basis_curve(tc.basis_curve().as_ref()),
        other => other,
    }
}

fn construction(name: &str, what: &str) -> MinkowskiError {
    MinkowskiError::Construction(format!("{name}: {what}"))
}

/// The face's surface as one of the three supported kinds, with its outward orientation.
fn face_geo(f: &Face, fi: usize, name: &str) -> MinkowskiResult<Geo> {
    let s = bt::surface_transformed(f)
        .map_err(|_| construction(name, "a face surface could not be placed"))?
        .ok_or_else(|| construction(name, "a face has no surface"))?;
    let sign = if f.orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    let frame = |ax: &occt_gp::Ax3| {
        let x = of_dir(ax.x_direction());
        let y = of_dir(ax.y_direction());
        (
            of_pnt(ax.location()),
            of_dir(ax.direction()),
            x,
            y,
            cross(x, y),
        )
    };
    match basis_surface(&s) {
        Surface::Plane(pl) => {
            let (o, _, _, _, xy) = frame(pl.position());
            Ok(Geo::Plane {
                n: scale(xy, sign),
                p: o,
            })
        }
        Surface::Cylinder(cy) => {
            let (o, axis, _, _, xy) = frame(cy.position());
            // The natural normal of a cylinder or sphere is outward when its frame is direct.
            if sign * dot(xy, axis) < 0.0 {
                return Err(MinkowskiError::NonConvex(format!(
                    "{name}: face {fi} is the inside of a cylinder (a concave round)"
                )));
            }
            Ok(Geo::Cylinder {
                o,
                axis,
                pole: xy,
                r: cy.radius(),
            })
        }
        Surface::Sphere(sp) => {
            let (o, axis, _, _, xy) = frame(sp.position());
            if sign * dot(xy, axis) < 0.0 {
                return Err(MinkowskiError::NonConvex(format!(
                    "{name}: face {fi} is the inside of a sphere (a concave round)"
                )));
            }
            Ok(Geo::Sphere {
                c: o,
                r: sp.radius(),
            })
        }
        other => Err(MinkowskiError::UnsupportedFace(format!(
            "{name}: face {fi} is {}; only planes, circular cylinders and spheres are supported",
            surface_name(other)
        ))),
    }
}

struct EdgeInfo {
    edge: Edge,
    /// (face index, the edge's orientation in that face)
    uses: Vec<(usize, Orientation)>,
}

/// Reads `shape`, which must hold exactly one closed shell bounding a convex solid.
pub(super) fn analyse(shape: &Shape, name: &str) -> MinkowskiResult<Body> {
    let mut shells = 0;
    let mut ex = Explorer::find(shape, ShapeEnum::Shell);
    while ex.more() {
        shells += 1;
        ex.next();
    }
    if shells != 1 {
        return Err(construction(
            name,
            &format!("expected one closed shell, found {shells}"),
        ));
    }

    let mut fmap = IndexedMapOfShape::new();
    let mut faces: Vec<Face> = Vec::new();
    let mut ex = Explorer::find(shape, ShapeEnum::Face);
    while ex.more() {
        if fmap.add(ex.current()) > faces.len() {
            faces.push(
                Face::try_from(ex.current().clone())
                    .map_err(|_| construction(name, "a face is not a face"))?,
            );
        }
        ex.next();
    }
    let geos = faces
        .iter()
        .enumerate()
        .map(|(i, f)| face_geo(f, i, name))
        .collect::<MinkowskiResult<Vec<_>>>()?;

    let mut points: Vec<V3> = Vec::new();
    let mut vtol: f64 = 0.0;
    let mut ex = Explorer::find(shape, ShapeEnum::Vertex);
    while ex.more() {
        if let Ok(v) = Vertex::try_from(ex.current().clone()) {
            points.push(of_pnt(&bt::pnt(&v)));
            vtol = vtol.max(bt::tolerance_vertex(&v));
        }
        ex.next();
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut grow = |p: V3, r: f64| {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k] - r);
            hi[k] = hi[k].max(p[k] + r);
        }
    };
    for &p in &points {
        grow(p, 0.0);
    }
    for g in &geos {
        if let Geo::Sphere { c, r } = *g {
            grow(c, r);
        }
    }
    let size = dist(lo, hi);
    if !size.is_finite() || size <= 0.0 {
        return Err(construction(name, "empty or unbounded shape"));
    }
    let tol = vtol.max(1e-9 * size);

    let mut emap = IndexedMapOfShape::new();
    let mut edges: Vec<EdgeInfo> = Vec::new();
    let mut face_edges: Vec<Vec<usize>> = vec![Vec::new(); faces.len()];
    for (fi, f) in faces.iter().enumerate() {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let k = emap.add(ex.current()) - 1;
            if k == edges.len() {
                edges.push(EdgeInfo {
                    edge: Edge::try_from(ex.current().clone())
                        .map_err(|_| construction(name, "an edge is not an edge"))?,
                    uses: Vec::new(),
                });
            }
            edges[k].uses.push((fi, ex.current().orientation()));
            face_edges[fi].push(k);
            ex.next();
        }
    }

    let mut arcs: Vec<GaussArc> = Vec::new();
    let mut samples = points.clone();
    for info in &edges {
        let e = &info.edge;
        if bt::degenerated(e) {
            continue;
        }
        let (c, t0, t1) = bt::curve_transformed(e)
            .map_err(|_| construction(name, "an edge curve could not be placed"))?;
        let c = c.ok_or_else(|| construction(name, "an edge has no 3D curve"))?;
        let curve = basis_curve(&c);
        let tm = 0.5 * (t0 + t1);
        let d1 = curve
            .d1(tm)
            .map_err(|_| construction(name, "an edge curve could not be evaluated"))?;
        let p = of_pnt(&d1.p);
        samples.push(p);
        let u = &info.uses;
        if u.len() == 2 && u[0].0 == u[1].0 {
            // A seam inside one cylinder or sphere face: smooth, no arc of its own.
            if let Geo::Plane { .. } = geos[u[0].0] {
                return Err(construction(name, "a planar face has a seam edge"));
            }
            continue;
        }
        if u.len() != 2 {
            return Err(construction(
                name,
                &format!(
                    "an edge bounds {} faces: not a closed manifold shell",
                    u.len()
                ),
            ));
        }
        let (f1, o1) = u[0];
        let f2 = u[1].0;
        let n1 = geos[f1]
            .outward(p)
            .ok_or_else(|| construction(name, "a normal is undefined on an edge"))?;
        let n2 = geos[f2]
            .outward(p)
            .ok_or_else(|| construction(name, "a normal is undefined on an edge"))?;
        let cr = cross(n1, n2);
        let s = norm(cr);
        if s < 1e-7 && dot(n1, n2) > 0.0 {
            continue; // smooth: no Gauss arc of its own
        }
        let mut t =
            unit(of_vec(&d1.d1)).ok_or_else(|| construction(name, "an edge has a zero tangent"))?;
        if o1 == Orientation::Reversed {
            t = scale(t, -1.0);
        }
        if dot(cr, t) <= 0.0 {
            return Err(MinkowskiError::NonConvex(format!(
                "{name}: the edge between face {f1} ({}) and face {f2} ({}) at ({:.6}, {:.6}, \
                 {:.6}) is concave",
                geos[f1].name(),
                geos[f2].name(),
                p[0],
                p[1],
                p[2]
            )));
        }
        if !matches!(curve, Curve::Line(_)) {
            return Err(MinkowskiError::UnsupportedEdge(format!(
                "{name}: the sharp edge between face {f1} ({}) and face {f2} ({}) is a {}; a \
                 sharp edge must be a straight line (its core would be neither a point nor a \
                 segment)",
                geos[f1].name(),
                geos[f2].name(),
                curve_name(curve)
            )));
        }
        let pole = scale(cr, 1.0 / s);
        let a = of_pnt(&curve.d0(t0).map_err(|_| construction(name, "bad edge"))?);
        let b = of_pnt(&curve.d0(t1).map_err(|_| construction(name, "bad edge"))?);
        let (lo, hi) = if dot(sub(b, a), pole) >= 0.0 {
            (a, b)
        } else {
            (b, a)
        };
        arcs.push(GaussArc {
            pole,
            start: n1,
            sweep: s.atan2(dot(n1, n2)),
            lo,
            hi,
            radius: 0.0,
        });
    }

    for (fi, g) in geos.iter().enumerate() {
        match *g {
            Geo::Cylinder { o, axis, pole, r } => arcs.push(cylinder_arc(
                &edges,
                &face_edges[fi],
                (o, axis, pole, r),
                fi,
                tol,
                name,
            )?),
            Geo::Sphere { c, r } => {
                check_sphere_patch(&edges, &face_edges[fi], c, r, fi, tol, name)?
            }
            Geo::Plane { n, p } => {
                for &q in &samples {
                    if dot(n, sub(q, p)) > tol {
                        return Err(MinkowskiError::NonConvex(format!(
                            "{name}: the plane of face {fi} cuts the solid (a point lies {:.3e} \
                             beyond it)",
                            dot(n, sub(q, p))
                        )));
                    }
                }
            }
        }
    }

    let arcs = merge_arcs(arcs, tol);
    let ball = if arcs.is_empty() {
        let mut ball: Option<(V3, f64)> = None;
        for g in &geos {
            let Geo::Sphere { c, r } = *g else {
                return Err(construction(name, "a solid with no rounds or edges"));
            };
            match ball {
                None => ball = Some((c, r)),
                Some((c0, r0)) if dist(c, c0) <= tol && (r - r0).abs() <= tol => {}
                Some(_) => {
                    return Err(MinkowskiError::InconsistentCores(format!(
                        "{name}: sphere faces with different centres or radii meet smoothly"
                    )))
                }
            }
        }
        ball
    } else {
        None
    };
    Ok(Body {
        name: name.to_string(),
        arcs,
        ball,
        size,
        tol,
    })
}

fn of_vec(v: &occt_gp::Vec3) -> V3 {
    [v.x(), v.y(), v.z()]
}

/// The Gauss arc of a cylinder patch bounded by two rulings and two cross-section circles.
fn cylinder_arc(
    edges: &[EdgeInfo],
    ids: &[usize],
    (o, axis, pole, r): (V3, V3, V3, f64),
    fi: usize,
    tol: f64,
    name: &str,
) -> MinkowskiResult<GaussArc> {
    let bad = |why: &str| {
        MinkowskiError::UnsupportedFace(format!(
            "{name}: cylinder face {fi} {why}; a cylinder patch must be bounded by two rulings \
             and two cross-section circles"
        ))
    };
    let along = |p: V3| dot(sub(p, o), axis);
    let off_axis = |p: V3| {
        let q = sub(p, o);
        norm(sub(q, scale(axis, dot(q, axis))))
    };
    let normal_at = |p: V3| {
        let q = sub(p, o);
        unit(sub(q, scale(axis, dot(q, axis))))
    };
    let (mut vmin, mut vmax) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut range: Option<(V3, f64)> = None;
    for &k in ids {
        let e = &edges[k].edge;
        if bt::degenerated(e) {
            continue;
        }
        let (c, t0, t1) = bt::curve_transformed(e).map_err(|_| bad("has an unplaced edge"))?;
        let c = c.ok_or_else(|| bad("has an edge with no curve"))?;
        let curve = basis_curve(&c);
        let a = of_pnt(&curve.d0(t0).map_err(|_| bad("has a bad edge"))?);
        let b = of_pnt(&curve.d0(t1).map_err(|_| bad("has a bad edge"))?);
        for p in [a, b] {
            vmin = vmin.min(along(p));
            vmax = vmax.max(along(p));
        }
        match curve {
            Curve::Line(l) => {
                let d = of_dir(l.position().direction());
                if norm(cross(d, axis)) > 1e-9 || (off_axis(a) - r).abs() > tol {
                    return Err(bad("has a straight edge that is not a ruling"));
                }
            }
            Curve::Circle(ci) => {
                let ax = ci.position();
                let n = of_dir(ax.direction());
                let c0 = of_pnt(ax.location());
                if norm(cross(n, axis)) > 1e-9
                    || off_axis(c0) > tol
                    || (ci.radius() - r).abs() > tol
                {
                    return Err(bad("has a circular edge that is not a cross-section"));
                }
                // The edge's circle turns counterclockwise about its own normal.
                let (from, sweep) = if dot(n, pole) > 0.0 {
                    (a, t1 - t0)
                } else {
                    (b, t1 - t0)
                };
                let from = normal_at(from).ok_or_else(|| bad("has a point on its axis"))?;
                range = Some((from, sweep));
            }
            other => {
                return Err(bad(&format!("has a {} edge", curve_name(other))));
            }
        }
    }
    let (start, sweep) = range.ok_or_else(|| bad("has no cross-section circle"))?;
    // A cylinder closed round its axis (a capsule's) has a whole great circle of normals.
    let sweep = if sweep >= TAU - 1e-9 { TAU } else { sweep };
    let pa = add(o, scale(axis, vmin));
    let pb = add(o, scale(axis, vmax));
    let (lo, hi) = if dot(axis, pole) > 0.0 {
        (pa, pb)
    } else {
        (pb, pa)
    };
    Ok(GaussArc {
        pole,
        start,
        sweep,
        lo,
        hi,
        radius: r,
    })
}

/// A sphere patch must be bounded by great circles of its own sphere (or be the whole sphere).
fn check_sphere_patch(
    edges: &[EdgeInfo],
    ids: &[usize],
    c: V3,
    r: f64,
    fi: usize,
    tol: f64,
    name: &str,
) -> MinkowskiResult<()> {
    for &k in ids {
        let e = &edges[k].edge;
        if bt::degenerated(e) {
            continue;
        }
        let (cv, _, _) = bt::curve_transformed(e)
            .map_err(|_| construction(name, "an edge curve could not be placed"))?;
        let cv = cv.ok_or_else(|| construction(name, "an edge has no 3D curve"))?;
        let ok = match basis_curve(&cv) {
            Curve::Circle(ci) => {
                dist(of_pnt(ci.position().location()), c) <= tol && (ci.radius() - r).abs() <= tol
            }
            _ => false,
        };
        if !ok {
            return Err(MinkowskiError::UnsupportedFace(format!(
                "{name}: sphere face {fi} has a boundary edge that is not a great circle of its \
                 sphere"
            )));
        }
    }
    Ok(())
}

/// Joins arcs that are one feature split in two: the same normals with collinear touching cores
/// (an edge or a cylinder cut across), or the same core with consecutive normals (a cylinder cut
/// along a ruling). The overlay needs each feature once.
fn merge_arcs(mut arcs: Vec<GaussArc>, tol: f64) -> Vec<GaussArc> {
    let ang = 1e-9;
    let same_dir = |a: V3, b: V3| dist(a, b) <= ang * 10.0;
    loop {
        let mut merged = false;
        'outer: for i in 0..arcs.len() {
            for j in (i + 1)..arcs.len() {
                let a = &arcs[i];
                let b0 = &arcs[j];
                if (a.radius - b0.radius).abs() > tol {
                    continue;
                }
                let b = if same_dir(a.pole, b0.pole) {
                    b0.clone()
                } else if same_dir(a.pole, scale(b0.pole, -1.0)) {
                    b0.flipped()
                } else {
                    continue;
                };
                let on_line = |p: V3| norm(cross(sub(p, a.lo), a.pole)) <= tol;
                if same_dir(a.start, b.start)
                    && (a.sweep - b.sweep).abs() <= ang * 10.0
                    && on_line(b.lo)
                    && on_line(b.hi)
                {
                    let mut m = a.clone();
                    if dot(b.lo, a.pole) < dot(m.lo, a.pole) {
                        m.lo = b.lo;
                    }
                    if dot(b.hi, a.pole) > dot(m.hi, a.pole) {
                        m.hi = b.hi;
                    }
                    arcs[i] = m;
                    arcs.remove(j);
                    merged = true;
                    break 'outer;
                }
                if dist(a.lo, b.lo) <= tol && dist(a.hi, b.hi) <= tol {
                    let (first, second) = if same_dir(a.end(), b.start) {
                        (a.clone(), b)
                    } else if same_dir(b.end(), a.start) {
                        (b, a.clone())
                    } else {
                        continue;
                    };
                    let joint = first.end();
                    let others = arcs
                        .iter()
                        .enumerate()
                        .filter(|&(k, g)| {
                            k != i
                                && k != j
                                && (same_dir(g.start, joint) || same_dir(g.end(), joint))
                        })
                        .count();
                    if others > 0 || first.sweep + second.sweep > TAU + 1e-9 {
                        continue;
                    }
                    let mut m = first;
                    m.sweep += second.sweep;
                    if m.sweep >= TAU - 1e-9 {
                        m.sweep = TAU;
                    }
                    arcs[i] = m;
                    arcs.remove(j);
                    merged = true;
                    break 'outer;
                }
            }
        }
        if !merged {
            return arcs;
        }
    }
}
