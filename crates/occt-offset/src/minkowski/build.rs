//! Builds the sum's solid from the labelled overlay, with direct topology.
//!
//! With `c_f`, `R_f` the core point and radius on overlay face `f` and `n_v` the direction of
//! overlay vertex `v`, the sum has:
//! - a vertex `c_f + R_f n_v` for each corner of each face (one vertex `c_f` when `R_f = 0`);
//! - a planar face at each overlay vertex where three or more arcs meet, the polygon of the
//!   corners of the faces round it;
//! - a cylinder (axis from the right face's core to the left face's, radius `R`) on each arc with
//!   `R > 0`, else a sharp edge;
//! - a sphere patch (centre `c_f`, radius `R_f`) on each face with `R_f > 0`, bounded by circles.
//!
//! Every edge is made once, from the overlay cell it belongs to, and shared by the faces on both
//! sides, so the shell is closed by construction.

use std::collections::HashMap;
use std::sync::Arc;

use occt_brepbuilder::MakeEdge;
use occt_geom::{Circle, Curve, CylindricalSurface, Plane, SphericalSurface, Surface};
use occt_gp::{precision, Ax2, Ax3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeOneAxis;
use occt_shapefix::edge::ShapeFixEdge;
use occt_topo::{Builder, Edge, Explorer, Face, Shape, ShapeEnum, Shell, Solid, Vertex};

use super::input::Body;
use super::overlay::Overlay;
use super::vec3::*;
use super::{MinkowskiError, MinkowskiResult};

fn fail(what: &str) -> MinkowskiError {
    MinkowskiError::Construction(what.to_string())
}

/// Two balls (bodies with no arcs) sum to the ball of the summed centres and radii.
pub(super) fn ball_sum(a: &Body, b: &Body) -> MinkowskiResult<Shape> {
    let ((ca, ra), (cb, rb)) = (
        a.ball
            .ok_or_else(|| fail("a body has no Gauss arcs and is not a ball"))?,
        b.ball
            .ok_or_else(|| fail("a body has no Gauss arcs and is not a ball"))?,
    );
    let solid = MakeOneAxis::sphere_center(pnt(add(ca, cb)), ra + rb)
        .solid()
        .map_err(|_| fail("the summed ball could not be made"))?;
    Ok(solid.into_shape())
}

/// A sum vertex: overlay face and vertex, or the face alone where its radius is zero.
type Key = (usize, usize);
const SHARP: usize = usize::MAX;

struct Maker<'a> {
    ov: &'a Overlay,
    tol: f64,
    bb: Builder,
    etol: f64,
    vertices: HashMap<Key, Vertex>,
    lines: HashMap<(Key, Key), Edge>,
    circles: HashMap<(usize, usize), Edge>,
}

impl Maker<'_> {
    fn key(&self, f: usize, v: usize) -> Key {
        if self.ov.radius[f] <= self.tol {
            (f, SHARP)
        } else {
            (f, v)
        }
    }

    fn position(&self, k: Key) -> V3 {
        let (f, v) = k;
        if v == SHARP {
            self.ov.point[f]
        } else {
            add(self.ov.point[f], scale(self.ov.verts[v], self.ov.radius[f]))
        }
    }

    fn vertex(&mut self, k: Key) -> Vertex {
        if let Some(v) = self.vertices.get(&k) {
            return v.clone();
        }
        let v = self.bb.make_vertex(&pnt(self.position(k)), self.etol);
        self.vertices.insert(k, v.clone());
        v
    }

    /// The straight edge from `a` to `b`, oriented that way.
    fn line(&mut self, a: Key, b: Key) -> MinkowskiResult<Shape> {
        if a == b {
            return Err(fail("an edge of the sum has one vertex at both ends"));
        }
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        let e = match self.lines.get(&(lo, hi)) {
            Some(e) => e.clone(),
            None => {
                let (vl, vh) = (self.vertex(lo), self.vertex(hi));
                let e = MakeEdge::from_vertices(&vl, &vh)
                    .and_then(|m| m.edge().cloned())
                    .map_err(|_| fail("a straight edge could not be made"))?;
                self.lines.insert((lo, hi), e.clone());
                e
            }
        };
        Ok(if a == lo {
            e.as_shape().clone()
        } else {
            e.as_shape().reversed()
        })
    }

    /// The circle of face `f` over arc `k`, along the arc (`forward`) or against it.
    fn circle(&mut self, f: usize, k: usize, forward: bool) -> MinkowskiResult<Shape> {
        let e = match self.circles.get(&(f, k)) {
            Some(e) => e.clone(),
            None => {
                let arc = &self.ov.arcs[k];
                let (pole, sweep, from, to) = (arc.pole, arc.sweep, arc.from, arc.to);
                let x = self.ov.arc_start(k);
                let ax = Ax2::new(
                    pnt(self.ov.point[f]),
                    dir(pole).ok_or_else(|| fail("bad arc pole"))?,
                    dir(x).ok_or_else(|| fail("bad arc start"))?,
                )
                .map_err(|_| fail("bad circle frame"))?;
                let c = Circle::new(ax, self.ov.radius[f]).map_err(|_| fail("bad circle"))?;
                let (va, vb) = (self.vertex((f, from)), self.vertex((f, to)));
                let e = MakeEdge::curve_vertices_params(
                    &Arc::new(Curve::Circle(c)),
                    &va,
                    &vb,
                    0.0,
                    sweep,
                )
                .and_then(|m| m.edge().cloned())
                .map_err(|_| fail("a circular edge could not be made"))?;
                self.circles.insert((f, k), e.clone());
                e
            }
        };
        Ok(if forward {
            e.as_shape().clone()
        } else {
            e.as_shape().reversed()
        })
    }

    fn face(&self, surf: Surface, edges: &[Shape], sfe: &mut ShapeFixEdge) -> Face {
        let wire = self.bb.make_wire();
        for e in edges {
            let _ = self.bb.add(wire.as_shape(), e);
        }
        wire.as_shape().set_closed(true);
        let f = self.bb.make_face(Some(Arc::new(surf)), self.etol);
        let _ = self.bb.add(f.as_shape(), wire.as_shape());
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if let Ok(e) = Edge::try_from(ex.current().clone()) {
                let _ = sfe.fix_add_pcurve_face(&e, &f, false, self.etol);
                let _ = sfe.fix_same_parameter_face(&e, &f, self.etol);
            }
            ex.next();
        }
        f
    }
}

/// The sum's solid.
pub(super) fn solid(ov: &Overlay, tol: f64, size: f64) -> MinkowskiResult<Shape> {
    let mut mk = Maker {
        ov,
        tol,
        bb: Builder,
        etol: precision::confusion().max(tol),
        vertices: HashMap::new(),
        lines: HashMap::new(),
        circles: HashMap::new(),
    };
    let mut sfe = ShapeFixEdge::new();
    let shell: Shell = mk.bb.make_shell();
    let mut faces: Vec<Face> = Vec::new();

    // Planar faces: the outgoing half-edge `out[i]` has face `f_i` on its left, so the polygon's
    // corners in counterclockwise order are the faces in that order, and the edge for `out[i]`
    // runs from the corner of `f_{i-1}` to that of `f_i`.
    for v in 0..ov.verts.len() {
        let hs = &ov.out[v];
        if hs.len() < 3 {
            // Two arcs on one great circle: the features on both sides meet along one line.
            continue;
        }
        let keys: Vec<Key> = hs.iter().map(|&h| mk.key(ov.face_of[h], v)).collect();
        let mut edges = Vec::with_capacity(keys.len());
        for i in 0..keys.len() {
            edges.push(mk.line(keys[(i + keys.len() - 1) % keys.len()], keys[i])?);
        }
        let n = dir(ov.verts[v]).ok_or_else(|| fail("bad normal"))?;
        let plane = Plane::from_pnt_dir(pnt(mk.position(keys[0])), n);
        faces.push(mk.face(Surface::Plane(plane), &edges, &mut sfe));
    }

    // Cylinders: round the arc from the right face's circle, counterclockwise seen from outside.
    for k in 0..ov.arcs.len() {
        let (l, r) = (ov.face_of[2 * k], ov.face_of[2 * k + 1]);
        let rad = ov.radius[l];
        if rad <= tol {
            continue;
        }
        let (from, to, sweep) = (ov.arcs[k].from, ov.arcs[k].to, ov.arcs[k].sweep);
        let edges = [
            mk.circle(r, k, true)?,
            mk.line(mk.key(r, to), mk.key(l, to))?,
            mk.circle(l, k, false)?,
            mk.line(mk.key(l, from), mk.key(r, from))?,
        ];
        // The seam goes opposite the patch so that no pcurve has to cross it.
        let away = scale(ov.arc_point(k, 0.5 * sweep), -1.0);
        let ax = Ax3::new(
            pnt(ov.point[r]),
            dir(ov.arcs[k].pole).ok_or_else(|| fail("bad axis"))?,
            dir(away).ok_or_else(|| fail("bad axis"))?,
        )
        .map_err(|_| fail("bad cylinder frame"))?;
        let cyl = CylindricalSurface::new(ax, rad).map_err(|_| fail("bad cylinder"))?;
        faces.push(mk.face(Surface::Cylinder(cyl), &edges, &mut sfe));
    }

    // Sphere patches over the overlay faces with a radius.
    for f in 0..ov.faces.len() {
        let rad = ov.radius[f];
        if rad <= tol {
            continue;
        }
        let mut loop_he = Vec::new();
        let mut h = ov.faces[f];
        loop {
            loop_he.push(h);
            h = ov.next[h];
            if h == ov.faces[f] {
                break;
            }
        }
        let mut samples = Vec::new();
        for &h in &loop_he {
            let k = h / 2;
            for i in 0..4 {
                samples.push(ov.arc_point(k, ov.arcs[k].sweep * i as f64 / 4.0));
            }
        }
        let m = unit(samples.iter().fold([0.0; 3], |s, &w| add(s, w)))
            .ok_or_else(|| fail("a sphere patch has no mean direction"))?;
        // Poles and seam away from the patch: the poles on the great circle normal to its mean
        // direction, as far from the patch as that circle allows; the seam opposite the patch.
        let e1 = any_ortho(m);
        let e2 = cross(m, e1);
        let mut best = (f64::INFINITY, e1);
        for i in 0..90 {
            let t = std::f64::consts::PI * i as f64 / 90.0;
            let z = add(scale(e1, t.cos()), scale(e2, t.sin()));
            let worst = samples
                .iter()
                .map(|&w| dot(w, z).abs())
                .fold(0.0f64, f64::max);
            if worst < best.0 {
                best = (worst, z);
            }
        }
        let ax = Ax3::new(
            pnt(ov.point[f]),
            dir(best.1).ok_or_else(|| fail("bad sphere axis"))?,
            dir(scale(m, -1.0)).ok_or_else(|| fail("bad sphere axis"))?,
        )
        .map_err(|_| fail("bad sphere frame"))?;
        let sph = SphericalSurface::new(ax, rad).map_err(|_| fail("bad sphere"))?;
        let mut edges = Vec::with_capacity(loop_he.len());
        for &h in &loop_he {
            edges.push(mk.circle(f, h / 2, h.is_multiple_of(2))?);
        }
        faces.push(mk.face(Surface::Sphere(sph), &edges, &mut sfe));
    }

    for f in &faces {
        mk.bb
            .add(shell.as_shape(), f.as_shape())
            .map_err(|_| fail("a face could not join the shell"))?;
    }
    shell.as_shape().set_closed(true);
    let solid: Solid = mk.bb.make_solid();
    mk.bb
        .add(solid.as_shape(), shell.as_shape())
        .map_err(|_| fail("the shell could not make a solid"))?;
    let shape = solid.into_shape();
    let vol = brep_gprop::volume_properties(&shape, false, false)
        .map_err(|_| fail("the result has no volume"))?
        .mass();
    if vol <= tol * size * size {
        return Err(fail("the result is not a positive solid"));
    }
    Ok(shape)
}
