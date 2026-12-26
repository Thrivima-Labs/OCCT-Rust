//! The region of its own surface that a tool face sweeps when the motion keeps that surface:
//! a cylinder about the line a screw turns about and slides along (whatever its rise), or any
//! surface of revolution about the line of a motion that only turns. Such a face slides within
//! itself throughout; it has no characteristic curve, and what it sweeps is a region of its
//! surface bounded by the edges the rest of the sweep leaves free there (the caps' edges at the
//! start and the end, and the ends of the sheets).
//!
//! The region may wind round the axis several times (a screw's thread is a helical band), so it
//! is built in the surface's own parameters with the angle `u` unwound along each boundary loop:
//! the free edges are inverted onto the surface (exactly, by the elementary surface's own
//! inverse), their parameter curves fitted in the edges' own lengths and checked in space. The
//! loops bound a plane region, split along lines `u = c + kP` (`P` the period, `c` chosen as far
//! as can be from every vertex and every turning point of `u`, so each cut crosses the boundary
//! cleanly) into pieces each less than one period wide, each placed in one period and built as a
//! face of the surface with those parameter curves. The pieces, folded into one period, must not
//! overlap: a band whose turns overlap (a lead shorter than the band) passes over its own
//! earlier part, and is refused.

use crate::error::{cons, Result, SweepError};
use crate::v3::*;
use occt_approx::interpolate::Interpolator;
use occt_bop::bopalgo::Splitter;
use occt_brepbuilder::{MakeEdge, MakeVertex, MakeWire};
use occt_geom::geom2d::{BSplineCurve2d, Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{BSplineCurve, Curve, GeomCurve, GeomSurface, HCurve, HSurface, Surface};
use occt_gp::{Ax1, Ax2d, Dir2d, Pnt, Pnt2d, Trsf};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum, Vertex, Wire};
use std::sync::Arc as Rc;

/// An elementary surface of revolution, placed in the world.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Elem {
    Cyl(occt_gp::cylinder::Cylinder),
    Cone(occt_gp::cone::Cone),
    Sphere(occt_gp::sphere::Sphere),
    Torus(occt_gp::torus::Torus),
}

impl Elem {
    /// The face's surface (its location applied), when it is a cylinder, cone, sphere or torus.
    pub fn of_face(face: &Face) -> Option<Elem> {
        use occt_geom::SurfaceType as T;
        let sa = occt_brepadaptor::BRepAdaptorSurface::new(face, true).ok()?;
        match sa.get_type() {
            T::Cylinder => sa.cylinder().ok().map(Elem::Cyl),
            T::Cone => sa.cone().ok().map(Elem::Cone),
            T::Sphere => sa.sphere().ok().map(Elem::Sphere),
            T::Torus => sa.torus().ok().map(Elem::Torus),
            _ => None,
        }
    }

    fn axis(&self) -> Ax1 {
        match self {
            Elem::Cyl(c) => *c.axis(),
            Elem::Cone(c) => *c.axis(),
            Elem::Sphere(s) => *s.position().axis(),
            Elem::Torus(t) => *t.axis(),
        }
    }

    /// Whether every motion about `axis` (turning only, unless `slides`) keeps the surface: a
    /// cylinder about that line for any, a cone, sphere or torus about it (a sphere centred on
    /// it) for one that only turns. Decided on the surfaces' own data, to rounding.
    pub fn kept_by(&self, axis: &Ax1, slides: bool, scale: f64) -> bool {
        if slides && !matches!(self, Elem::Cyl(_)) {
            return false;
        }
        let (o, d) = (from_pnt(axis.location()), from_dir(axis.direction()));
        let on_line = |p: V3| norm(cross(sub(p, o), d)) <= 1e-12 * scale;
        if let Elem::Sphere(s) = self {
            return on_line(from_pnt(s.location()));
        }
        let a = self.axis();
        let (p, e) = (from_pnt(a.location()), from_dir(a.direction()));
        norm(cross(e, d)) <= 1e-12 && on_line(p)
    }

    pub fn transformed(&self, t: &Trsf) -> Elem {
        match self {
            Elem::Cyl(c) => Elem::Cyl(c.transformed(t)),
            Elem::Cone(c) => Elem::Cone(c.transformed(t)),
            Elem::Sphere(s) => Elem::Sphere(s.transformed(t)),
            Elem::Torus(x) => Elem::Torus(x.transformed(t)),
        }
    }

    /// The surface's own parameters of a point on it (its inverse, exact).
    pub fn params(&self, p: V3) -> V2 {
        use occt_gp::elslib as el;
        let p = pnt(p);
        let (u, v) = match self {
            Elem::Cyl(c) => el::parameters_cylinder(c, &p),
            Elem::Cone(c) => el::parameters_cone(c, &p),
            Elem::Sphere(s) => el::parameters_sphere(s, &p),
            Elem::Torus(t) => el::parameters_torus(t, &p),
        };
        [u, v]
    }

    fn surface(&self) -> HSurface {
        use occt_geom::elementary::*;
        Rc::new(match self {
            Elem::Cyl(c) => Surface::Cylinder(CylindricalSurface::from_cylinder(c)),
            Elem::Cone(c) => Surface::Cone(ConicalSurface::from_cone(c)),
            Elem::Sphere(s) => Surface::Sphere(SphericalSurface::from_sphere(s)),
            Elem::Torus(t) => Surface::Torus(ToroidalSurface::from_torus(t)),
        })
    }

    fn vper(&self) -> Option<f64> {
        matches!(self, Elem::Torus(_)).then_some(2.0 * std::f64::consts::PI)
    }

    /// Whether `p` is on the surface to `tol`.
    pub fn holds(&self, p: V3, tol: f64) -> bool {
        let uv = self.params(p);
        let s = self.surface();
        s.d0(uv[0], uv[1])
            .map(|q| norm(sub(from_pnt(&q), p)) <= tol)
            .unwrap_or(false)
    }
}

/// One stretch of a loop in unwound parameters: the curve over `[0, 1]`.
struct Seg {
    c2: BSplineCurve2d,
    a: V2,
    b: V2,
}

/// `x` moved by whole periods to lie nearest `near`.
fn unwind(x: f64, near: f64, per: Option<f64>) -> f64 {
    match per {
        Some(p) => x + p * ((near - x) / p).round(),
        None => x,
    }
}

/// The parameter curve of `edge` (traversed `rev`ersed or not) from `start` (the unwound
/// parameters of its first point) on, fitted to `tol` in space.
fn fit_edge(el: &Elem, edge: &Edge, rev: bool, start: V2, tol: f64) -> Result<Seg> {
    const PER: f64 = 2.0 * std::f64::consts::PI;
    let (Some(c), a, b) = bt::curve_transformed(edge).map_err(cons("band edge"))? else {
        return Err(SweepError::Construction("a band edge has no curve".into()));
    };
    let (ta, tb) = if rev { (b, a) } else { (a, b) };
    let at = |s: f64| -> Result<V3> {
        c.d0(ta + (tb - ta) * s)
            .map(|p| from_pnt(&p))
            .map_err(cons("band edge"))
    };
    let surf = el.surface();
    let vper = el.vper();
    let mut n = 16;
    loop {
        let ss: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
        let mut uv: Vec<[f64; 2]> = Vec::with_capacity(n + 1);
        let mut prev = start;
        for (i, &s) in ss.iter().enumerate() {
            let q = el.params(at(s)?);
            let w = if i == 0 {
                start
            } else {
                [
                    unwind(q[0], prev[0], Some(PER)),
                    unwind(q[1], prev[1], vper),
                ]
            };
            uv.push(w);
            prev = w;
        }
        let r = Interpolator::<2>::with_parameters(&uv, &ss, false, 1e-15)
            .ok()
            .and_then(|mut it| {
                it.perform().ok()?;
                it.result().cloned()
            })
            .ok_or_else(|| SweepError::Construction("a band edge's parameter curve".into()))?;
        let c2 = BSplineCurve2d::new(
            r.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(),
            r.knots.clone(),
            r.mults.clone(),
            r.degree,
            false,
        )
        .map_err(cons("band edge"))?;
        // in space, between the samples
        let mut err = 0.0f64;
        for i in 0..n {
            let s = (ss[i] + ss[i + 1]) * 0.5;
            let w = c2.d0(s).map_err(cons("band edge"))?;
            let p = surf.d0(w.x(), w.y()).map_err(cons("band edge"))?;
            err = err.max(norm(sub(from_pnt(&p), at(s)?)));
        }
        if err <= tol {
            let b = uv[n];
            return Ok(Seg { c2, a: start, b });
        }
        if n >= 4096 {
            return Err(SweepError::Construction(format!(
                "a band edge's parameter curve does not fit ({err:.1e})"
            )));
        }
        n *= 2;
    }
}

/// The faces of the region `edges` (free edges on the surface `el`, in the world) bound, oriented
/// with `sign` (the kept face's orientation against the surface's own normal), and the largest
/// tolerance they took.
pub(crate) fn band_faces(
    el: &Elem,
    sign: f64,
    edges: &[Edge],
    fit_tol: f64,
    scale: f64,
) -> Result<(Vec<Shape>, f64)> {
    const PER: f64 = 2.0 * std::f64::consts::PI;
    let mut shapes: Vec<Shape> = edges.iter().map(|e| e.as_shape().clone()).collect();
    let wires = occt_shapeanalysis::shape_analysis::free_bounds::FreeBounds::connect_edges_to_wires(
        &mut shapes,
        fit_tol.max(1e-7 * scale),
        false,
    );
    // the loops in unwound parameters
    let mut loops: Vec<Vec<Seg>> = Vec::new();
    for w in &wires {
        let w = Wire::from_shape_unchecked(w.clone());
        if !bt::is_closed(w.as_shape()) {
            return Err(SweepError::Envelope(
                "the boundary a face sweeps on its surface does not close".into(),
            ));
        }
        let mut ex = occt_brepadaptor::WireExplorer::new(&w).map_err(cons("band wire"))?;
        let mut segs: Vec<Seg> = Vec::new();
        while ex.more() {
            let e = ex.current().clone();
            // (the edge's own orientation in the wire: `WireExplorer::orientation` is the current
            // vertex's in the edge, which says nothing for an edge closed on one vertex)
            let rev = e.as_shape().orientation() == Orientation::Reversed;
            let first = {
                let (Some(c), a, b) = bt::curve_transformed(&e).map_err(cons("band edge"))? else {
                    return Err(SweepError::Construction("a band edge has no curve".into()));
                };
                from_pnt(&c.d0(if rev { b } else { a }).map_err(cons("band edge"))?)
            };
            let q = el.params(first);
            let start = match segs.last() {
                Some(s) => [
                    unwind(q[0], s.b[0], Some(PER)),
                    unwind(q[1], s.b[1], el.vper()),
                ],
                None => q,
            };
            segs.push(fit_edge(el, &e, rev, start, fit_tol)?);
            ex.next().map_err(cons("band wire"))?;
        }
        let (Some(f), Some(l)) = (segs.first(), segs.last()) else {
            continue;
        };
        // a loop that comes back a whole turn round winds round the axis (a band closed into a
        // ring): not taken
        if (l.b[0] - f.a[0]).abs() > 0.5 * PER
            || el.vper().is_some_and(|p| (l.b[1] - f.a[1]).abs() > 0.5 * p)
        {
            return Err(SweepError::Envelope(
                "a face's sweep on its surface closes round the axis; the general route does not build such rings yet".into(),
            ));
        }
        // the stretches meet exactly: each starts where the one before ends
        let n = segs.len();
        for i in 0..n {
            let j = (i + 1) % n;
            let gap = norm2(sub2(segs[i].b, segs[j].a));
            if gap > 1e-6 {
                return Err(SweepError::Construction(format!(
                    "a band's boundary does not close in its parameters ({gap:.1e})"
                )));
            }
            segs[j].a = segs[i].b;
        }
        loops.push(segs);
    }
    if loops.is_empty() {
        return Err(SweepError::Construction(
            "a face's sweep on its surface left no boundary".into(),
        ));
    }
    // where to cut: as far as can be from every vertex and every turning point of u
    let mut crit: Vec<f64> = Vec::new();
    let (mut umin, mut umax, mut vmin, mut vmax) = (
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    );
    for s in loops.iter().flatten() {
        crit.push(s.a[0]);
        let m = 64;
        let us: Vec<V2> = (0..=m)
            .map(|i| {
                s.c2.d0(i as f64 / m as f64)
                    .map(|p| [p.x(), p.y()])
                    .map_err(cons("band edge"))
            })
            .collect::<Result<_>>()?;
        for w in us.windows(3) {
            if (w[1][0] - w[0][0]) * (w[2][0] - w[1][0]) <= 0.0 {
                crit.push(w[1][0]);
            }
        }
        for p in &us {
            umin = umin.min(p[0]);
            umax = umax.max(p[0]);
            vmin = vmin.min(p[1]);
            vmax = vmax.max(p[1]);
        }
    }
    let mut folded: Vec<f64> = crit.iter().map(|u| u.rem_euclid(PER)).collect();
    folded.sort_by(f64::total_cmp);
    let mut c0 = folded[0] - 0.5 * PER;
    let mut best = -1.0;
    for i in 0..folded.len() {
        let (a, b) = (
            folded[i],
            if i + 1 < folded.len() {
                folded[i + 1]
            } else {
                folded[0] + PER
            },
        );
        if b - a > best {
            best = b - a;
            c0 = 0.5 * (a + b);
        }
    }
    let k0 = ((umin - c0) / PER).floor() as i64;
    let k1 = ((umax - c0) / PER).floor() as i64;
    // the region in a plane standing for the parameters, z = 0
    let bld = Builder;
    let mut pwires: Vec<Shape> = Vec::new();
    for segs in &loops {
        let verts: Vec<Vertex> = segs
            .iter()
            .map(|s| MakeVertex::new(&Pnt::new(s.a[0], s.a[1], 0.0)))
            .collect();
        let mut mw = MakeWire::new();
        for (i, s) in segs.iter().enumerate() {
            let c3 = BSplineCurve::new(
                s.c2.poles()
                    .iter()
                    .map(|p| Pnt::new(p.x(), p.y(), 0.0))
                    .collect(),
                s.c2.knots().to_vec(),
                s.c2.multiplicities().to_vec(),
                s.c2.degree(),
                false,
            )
            .map_err(cons("band region"))?;
            let hc: HCurve = Rc::new(Curve::BSpline(c3));
            let me = MakeEdge::curve_vertices_params(
                &hc,
                &verts[i],
                &verts[(i + 1) % segs.len()],
                0.0,
                1.0,
            )
            .map_err(cons("band region"))?;
            mw.add_edge(me.edge().map_err(cons("band region"))?)
                .map_err(cons("band region"))?;
        }
        pwires.push(mw.wire().map_err(cons("band region"))?.as_shape().clone());
    }
    let region = crate::general::planar_regions([0.0; 3], [0.0, 0.0, 1.0], &pwires, scale)?;
    let pieces: Vec<Face> = if k1 > k0 {
        let span = vmax - vmin + 1.0;
        let tools: Vec<Shape> = (k0 + 1..=k1)
            .map(|k| {
                let c = c0 + k as f64 * PER;
                MakeEdge::from_points(
                    &Pnt::new(c, vmin - span, 0.0),
                    &Pnt::new(c, vmax + span, 0.0),
                )
                .and_then(|m| m.edge().cloned())
                .map(|e| e.as_shape().clone())
                .map_err(cons("band cut"))
            })
            .collect::<Result<_>>()?;
        let mut sp = Splitter::new();
        sp.set_arguments(region.clone());
        sp.set_tools(tools);
        sp.perform();
        if sp.has_errors() {
            return Err(SweepError::Construction(
                "a face's sweep on its surface could not be cut into periods".into(),
            ));
        }
        let mut out = Vec::new();
        let mut ex = Explorer::find(sp.shape(), ShapeEnum::Face);
        while ex.more() {
            out.push(Face::from_shape_unchecked(ex.current().clone()));
            ex.next();
        }
        out
    } else {
        region
            .iter()
            .map(|f| Face::from_shape_unchecked(f.clone()))
            .collect()
    };
    // each piece's period, from a point inside it
    let mut placed: Vec<(Face, i64)> = Vec::new();
    for f in pieces {
        let uv = crate::occlusion::interior_points(&f, 1)?[0];
        let sa = occt_brepadaptor::BRepAdaptorSurface::new(&f, true).map_err(cons("band piece"))?;
        let p = sa
            .transformed()
            .d1(uv[0], uv[1])
            .map_err(cons("band piece"))?
            .p;
        let k = ((p.x() - c0) / PER).floor() as i64;
        placed.push((f, k));
    }
    // folded into one period, the pieces must not overlap
    let area = |s: &Shape| -> Result<f64> {
        Ok(occt_gprop::surface_properties_eps(s, 1e-9, false)
            .map_err(cons("band area"))?
            .0
            .mass()
            .abs())
    };
    let shifted = |f: &Face, k: i64| -> Shape {
        let mut t = Trsf::new();
        t.set_translation(&occt_gp::Vec3::new(-(k as f64) * PER, 0.0, 0.0));
        f.as_shape().moved(&Location::new(&t))
    };
    let total: f64 = placed
        .iter()
        .map(|(f, _)| area(f.as_shape()))
        .sum::<Result<f64>>()?;
    for i in 0..placed.len() {
        for j in i + 1..placed.len() {
            if placed[i].1 == placed[j].1 {
                continue;
            }
            let mut op = occt_bop::Common::new(
                shifted(&placed[i].0, placed[i].1),
                shifted(&placed[j].0, placed[j].1),
            );
            op.build();
            if !op.is_done() {
                return Err(SweepError::Construction(
                    "the turns of a face's sweep on its surface could not be compared".into(),
                ));
            }
            if area(op.shape())? > 1e-9 * total {
                return Err(SweepError::Envelope(
                    "a face's sweep on its surface overlaps itself from one turn to the next (the motion passes over its own earlier part); the general route does not sweep such motions".into(),
                ));
            }
        }
    }
    // the faces on the surface
    let hs = el.surface();
    let vtol = fit_tol.max(1e-7 * scale);
    let mut verts: Vec<(V3, Vertex)> = Vec::new();
    let mut vertex_at = |uv: V2| -> Result<Vertex> {
        let p = from_pnt(&hs.d0(uv[0], uv[1]).map_err(cons("band vertex"))?);
        if let Some((_, v)) = verts.iter().find(|(q, _)| norm(sub(*q, p)) <= vtol) {
            return Ok(v.clone());
        }
        let v = MakeVertex::new(&pnt(p));
        verts.push((p, v.clone()));
        Ok(v)
    };
    let mut out = Vec::new();
    let mut max_tol = fit_tol;
    for (pf, k) in &placed {
        let du = -(*k as f64) * PER;
        let face = bld.make_face(Some(hs.clone()), fit_tol);
        let mut wex = Explorer::find(pf.as_shape(), ShapeEnum::Wire);
        let mut wires: Vec<(Wire, f64)> = Vec::new();
        while wex.more() {
            let pw = Wire::from_shape_unchecked(wex.current().clone());
            wex.next();
            let w = bld.make_wire();
            let mut ex = occt_brepadaptor::WireExplorer::new(&pw).map_err(cons("band wire"))?;
            let mut area2 = 0.0;
            while ex.more() {
                let pe = ex.current().clone();
                let o = pe.as_shape().orientation();
                ex.next().map_err(cons("band wire"))?;
                let (Some(c), a, b) = bt::curve_transformed(&pe).map_err(cons("band edge"))? else {
                    return Err(SweepError::Construction("a band piece's edge".into()));
                };
                let c2: Curve2d =
                    match &*c {
                        Curve::BSpline(bs) => Curve2d::BSpline(
                            BSplineCurve2d::new(
                                bs.poles()
                                    .iter()
                                    .map(|p| Pnt2d::new(p.x() + du, p.y()))
                                    .collect(),
                                bs.knots().to_vec(),
                                bs.multiplicities().to_vec(),
                                bs.degree(),
                                false,
                            )
                            .map_err(cons("band edge"))?,
                        ),
                        Curve::Line(l) => {
                            let lin = l.lin();
                            let (p, d) = (*lin.location(), *lin.direction());
                            Curve2d::Line(Line2d::new(Ax2d::new(
                                Pnt2d::new(p.x() + du, p.y()),
                                Dir2d::new(d.x(), d.y()).map_err(cons("band edge"))?,
                            )))
                        }
                        _ => return Err(SweepError::Construction(
                            "a band piece's edge is neither a stretch of its boundary nor a cut"
                                .into(),
                        )),
                    };
                let at = |t: f64| -> Result<V2> {
                    c2.d0(t).map(|p| [p.x(), p.y()]).map_err(cons("band edge"))
                };
                let (pa, pb) = (at(a)?, at(b)?);
                // the shoelace sum of the stretch, in the wire's direction
                let m = 16;
                let mut prev = if o == Orientation::Reversed { pb } else { pa };
                for i in 1..=m {
                    let s = i as f64 / m as f64;
                    let t = if o == Orientation::Reversed {
                        b + (a - b) * s
                    } else {
                        a + (b - a) * s
                    };
                    let q = at(t)?;
                    area2 += cross2(prev, q);
                    prev = q;
                }
                let hc2: HCurve2d = Rc::new(c2);
                let (va, vb) = (vertex_at(pa)?, vertex_at(pb)?);
                let me = MakeEdge::pcurve_vertices_params(&hc2, &hs, &va, &vb, a, b)
                    .map_err(cons("band edge"))?;
                let e = me.edge().map_err(cons("band edge"))?.clone();
                let es = if o == Orientation::Reversed {
                    e.as_shape().reversed()
                } else {
                    e.as_shape().clone()
                };
                bld.add(w.as_shape(), &es).map_err(cons("band wire"))?;
            }
            wires.push((w, area2));
        }
        // the outer loop runs counterclockwise in the parameters, holes clockwise
        let outer = (0..wires.len())
            .max_by(|&i, &j| wires[i].1.abs().total_cmp(&wires[j].1.abs()))
            .ok_or_else(|| SweepError::Construction("a band piece has no boundary".into()))?;
        for (i, (w, a2)) in wires.iter().enumerate() {
            let ccw = *a2 > 0.0;
            let want = i == outer;
            let ws = if ccw == want {
                w.as_shape().clone()
            } else {
                w.as_shape().reversed()
            };
            bld.add(face.as_shape(), &ws).map_err(cons("band face"))?;
        }
        occt_brepbuilder2::brep_lib::curves::build_curves3d(
            face.as_shape(),
            1e-2 * fit_tol,
            occt_geom::Shape::C1,
            14,
            64,
        )
        .map_err(cons("band curves"))?;
        let mut ee = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while ee.more() {
            let e = Edge::from_shape_unchecked(ee.current().clone());
            max_tol = max_tol.max(bt::tolerance_edge(&e));
            ee.next();
        }
        out.push(if sign < 0.0 {
            face.as_shape().reversed()
        } else {
            face.as_shape().clone()
        });
    }
    Ok((out, max_tol))
}
