//! The tool as the sweep sees it: its faces with exact evaluators, and its edges with the faces
//! on either side.

use crate::error::{Result, SweepError};
use crate::v3::*;
use occt_classify::fclass2d::FClass2d;
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{GeomCurve, GeomSurface, HCurve, HSurface};
use occt_gp::{Pnt2d, Trsf};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Edge, Face, IndexedMapOfShape, Orientation, Shape, ShapeEnum, State};

pub(crate) struct FaceGeom {
    pub face: Face,
    surf: HSurface,
    tr: Option<Trsf>,
    /// +1 when the surface normal `Su × Sv` points out of the solid, −1 otherwise.
    sign: f64,
    /// (u0, u1, v0, v1): the face's parameter bounds.
    pub ub: [f64; 4],
    pub uper: Option<f64>,
    pub vper: Option<f64>,
    cls: FClass2d,
}

/// Point and first and second derivatives of a face's surface, in world coordinates.
#[derive(Clone, Copy, Debug)]
pub(crate) struct D2 {
    pub p: V3,
    pub su: V3,
    pub sv: V3,
    pub suu: V3,
    pub suv: V3,
    pub svv: V3,
}

impl FaceGeom {
    fn new(face: &Face) -> Result<FaceGeom> {
        let (Some(surf), loc) = bt::surface(face) else {
            return Err(SweepError::BadTool(
                "a face of the tool has no surface".into(),
            ));
        };
        let t = *loc.transformation();
        let tr = if loc.is_identity() { None } else { Some(t) };
        let sign = if face.as_shape().orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let (u0, u1, v0, v1) = occt_bnd::brep_bnd_lib::uv_bounds(face)
            .map_err(|e| SweepError::BadTool(format!("a face's parameter bounds: {e}")))?;
        let uper = if surf.is_u_periodic() {
            surf.u_period().ok()
        } else {
            None
        };
        let vper = if surf.is_v_periodic() {
            surf.v_period().ok()
        } else {
            None
        };
        let cls = FClass2d::new(face, 1e-9)
            .map_err(|e| SweepError::BadTool(format!("a face's classifier: {e}")))?;
        Ok(FaceGeom {
            face: face.clone(),
            surf,
            tr,
            sign,
            ub: [u0, u1, v0, v1],
            uper,
            vper,
            cls,
        })
    }

    #[inline]
    fn tp(&self, p: occt_gp::Pnt) -> V3 {
        match &self.tr {
            Some(t) => from_pnt(&p.transformed(t)),
            None => from_pnt(&p),
        }
    }
    #[inline]
    fn tv(&self, v: occt_gp::Vec3) -> V3 {
        match &self.tr {
            Some(t) => from_vec(&v.transformed(t)),
            None => from_vec(&v),
        }
    }

    pub fn point(&self, u: f64, v: f64) -> V3 {
        match self.surf.d0(u, v) {
            Ok(p) => self.tp(p),
            Err(_) => [f64::NAN; 3],
        }
    }

    pub fn d1(&self, u: f64, v: f64) -> (V3, V3, V3) {
        match self.surf.d1(u, v) {
            Ok(d) => (self.tp(d.p), self.tv(d.d1u), self.tv(d.d1v)),
            Err(_) => ([f64::NAN; 3], [f64::NAN; 3], [f64::NAN; 3]),
        }
    }

    pub fn d2(&self, u: f64, v: f64) -> D2 {
        match self.surf.d2(u, v) {
            Ok(d) => D2 {
                p: self.tp(d.p),
                su: self.tv(d.d1u),
                sv: self.tv(d.d1v),
                suu: self.tv(d.d2u),
                suv: self.tv(d.d2uv),
                svv: self.tv(d.d2v),
            },
            Err(_) => D2 {
                p: [f64::NAN; 3],
                su: [0.0; 3],
                sv: [0.0; 3],
                suu: [0.0; 3],
                suv: [0.0; 3],
                svv: [0.0; 3],
            },
        }
    }

    /// Outward normal, not normalized.
    pub fn normal(&self, u: f64, v: f64) -> V3 {
        let (_, su, sv) = self.d1(u, v);
        mul(cross(su, sv), self.sign)
    }

    pub fn sign(&self) -> f64 {
        self.sign
    }

    /// Whether `(u, v)` lies in the face (or on its boundary).
    pub fn inside(&self, u: f64, v: f64) -> bool {
        matches!(
            self.cls.perform(&Pnt2d::new(u, v), true),
            Ok(State::In) | Ok(State::On)
        )
    }
}

pub(crate) struct EdgeGeom {
    pub edge: Edge,
    curve: Option<HCurve>,
    tr: Option<Trsf>,
    pub t0: f64,
    pub t1: f64,
    pub degenerate: bool,
    /// The solid is smooth across the edge (a seam, or two faces meeting tangentially): its
    /// shadow can only bound the tool's shadow where a characteristic curve of a face beside it
    /// ends on it, so it is no candidate itself.
    pub smooth: bool,
    /// Faces on either side, each with the edge's curve on it.
    pub sides: Vec<(usize, HCurve2d)>,
}

impl EdgeGeom {
    pub fn point(&self, t: f64) -> V3 {
        let Some(c) = &self.curve else {
            return [f64::NAN; 3];
        };
        match c.d0(t) {
            Ok(p) => match &self.tr {
                Some(tr) => from_pnt(&p.transformed(tr)),
                None => from_pnt(&p),
            },
            Err(_) => [f64::NAN; 3],
        }
    }

    /// The edge's curve in world coordinates.
    pub fn world_curve(&self) -> Option<occt_geom::Curve> {
        let c = self.curve.as_ref()?;
        match &self.tr {
            Some(tr) => c.transformed(tr).ok(),
            None => Some((**c).clone()),
        }
    }

    /// The edge's point and derivative (world coordinates).
    pub fn d1(&self, t: f64) -> (V3, V3) {
        let Some(c) = &self.curve else {
            return ([f64::NAN; 3], [f64::NAN; 3]);
        };
        match c.d1(t) {
            Ok(d) => match &self.tr {
                Some(tr) => (
                    from_pnt(&d.p.transformed(tr)),
                    from_vec(&d.d1.transformed(tr)),
                ),
                None => (from_pnt(&d.p), from_vec(&d.d1)),
            },
            Err(_) => ([f64::NAN; 3], [f64::NAN; 3]),
        }
    }
}

/// A pcurve's point and derivative.
pub(crate) fn uv_d1(c: &HCurve2d, t: f64) -> (V2, V2) {
    match c.d1(t) {
        Ok(d) => ([d.p.x(), d.p.y()], [d.d1.x(), d.d1.y()]),
        Err(_) => ([f64::NAN; 2], [f64::NAN; 2]),
    }
}

pub(crate) fn uv_on(c: &HCurve2d, t: f64) -> V2 {
    match c.d0(t) {
        Ok(p) => [p.x(), p.y()],
        Err(_) => [f64::NAN; 2],
    }
}

fn is_smooth(faces: &[FaceGeom], e: &EdgeGeom) -> bool {
    match e.sides.len() {
        // a seam: one face on both sides
        1 => bt::is_closed_on_face(&e.edge, &faces[e.sides[0].0].face),
        2 => {
            let (fa, ca) = (&faces[e.sides[0].0], &e.sides[0].1);
            let (fb, cb) = (&faces[e.sides[1].0], &e.sides[1].1);
            (0..=8).all(|k| {
                let t = e.t0 + (e.t1 - e.t0) * (0.05 + 0.9 * k as f64 / 8.0);
                let ua = uv_on(ca, t);
                let ub = uv_on(cb, t);
                let na = unit(fa.normal(ua[0], ua[1]));
                let nb = unit(fb.normal(ub[0], ub[1]));
                norm(sub(na, nb)) < 1e-7
            })
        }
        _ => false,
    }
}

pub(crate) struct Tool {
    /// The solid itself (for exact membership tests).
    pub shape: Shape,
    pub faces: Vec<FaceGeom>,
    pub edges: Vec<EdgeGeom>,
    /// Diagonal of the tool's bounding box: the length scale of every tolerance.
    pub scale: f64,
}

/// One wire of a face in boundary order: each edge (as the wire holds it) with the parameter
/// points where it starts and ends.
fn wire_ends(wire: &occt_topo::Wire, face: &Face) -> Vec<(Edge, Pnt2d, Pnt2d)> {
    let mut out = Vec::new();
    if let Ok(mut wex) = occt_brepadaptor::WireExplorer::with_face(wire, face) {
        while wex.more() {
            let e = wex.current().clone();
            let (pc, a, b, _) = bt::curve_on_surface(&e, face);
            if let Some(pc) = pc {
                if let (Ok(pa), Ok(pb)) = (pc.value(a), pc.value(b)) {
                    let (s, t) = if e.orientation() == Orientation::Reversed {
                        (pb, pa)
                    } else {
                        (pa, pb)
                    };
                    out.push((e, s, t));
                }
            }
            if wex.next().is_err() {
                break;
            }
        }
    }
    out
}

/// Where a loop jumps in parameter space from `q` to `p` across a singular line of the surface
/// (every point between them is the same 3D point: a pole, an apex), with no degenerate edge
/// to carry it.
fn singular_gap(surf: &HSurface, q: Pnt2d, p: Pnt2d, tol: f64) -> bool {
    let (dx, dy) = (p.x() - q.x(), p.y() - q.y());
    if dx.hypot(dy) <= 1e-9 {
        return false;
    }
    let (Ok(a), Ok(b)) = (surf.value(q.x(), q.y()), surf.value(p.x(), p.y())) else {
        return false;
    };
    if a.distance(&b) > tol {
        return false;
    }
    [0.25, 0.5, 0.75].iter().all(|w| {
        surf.value(q.x() + w * dx, q.y() + w * dy)
            .is_ok_and(|m| m.distance(&a) <= tol)
    })
}

/// The tool, with the degenerate edges its faces lack put in.
///
/// A face whose boundary runs into a pole along one meridian and out along another, with no
/// degenerate edge between, has a loop that jumps in parameter space; classification in
/// parameter space closes it with a chord (misplacing a whole corner of the face), and the face
/// cannot be split. The missing edge is the straight parameter line across the jump, on the
/// pole's vertex: what `ShapeFix_Wire::FixDegenerated` would add.
pub(crate) fn healed(shape: &Shape) -> Result<Shape> {
    let bld = occt_topo::Builder;
    let mut reshape = occt_brepbuilder2::reshape::ReShape::new();
    let mut changed = false;
    let mut fx = Explorer::find(shape, ShapeEnum::Face);
    while fx.more() {
        let face = Face::from_shape_unchecked(fx.current().oriented(Orientation::Forward));
        fx.next();
        let (Some(surf), loc) = bt::surface(&face) else {
            continue;
        };
        let tol = bt::tolerance_face(&face).max(1e-7);
        let mut wires = Vec::new();
        let mut face_changed = false;
        let mut wx = Explorer::find(face.as_shape(), ShapeEnum::Wire);
        while wx.more() {
            let wire = occt_topo::Wire::from_shape_unchecked(wx.current().clone());
            wx.next();
            let ends = wire_ends(&wire, &face);
            let n = ends.len();
            let mut edges: Vec<Edge> = Vec::new();
            let mut gaps = false;
            for i in 0..n {
                edges.push(ends[i].0.clone());
                let (q, p) = (ends[i].2, ends[(i + 1) % n].1);
                if n > 1 && singular_gap(&surf, q, p, tol) {
                    let v = occt_topo::top_exp::last_vertex(&ends[i].0, true);
                    let len = (p.x() - q.x()).hypot(p.y() - q.y());
                    let dir = occt_gp::Dir2d::new((p.x() - q.x()) / len, (p.y() - q.y()) / len)
                        .map_err(|e| SweepError::BadTool(format!("{e}")))?;
                    let line = occt_geom::geom2d::Line2d::new(occt_gp::Ax2d::new(q, dir));
                    let de = bld.make_edge_empty();
                    let mut vf = v.clone();
                    vf.set_orientation(Orientation::Forward);
                    let mut vr = v.clone();
                    vr.set_orientation(Orientation::Reversed);
                    let fail =
                        |e: occt_topo::Error| SweepError::BadTool(format!("healing a pole: {e}"));
                    bld.add(de.as_shape(), vf.as_shape()).map_err(fail)?;
                    bld.add(de.as_shape(), vr.as_shape()).map_err(fail)?;
                    bld.update_edge_pcurve_face(
                        &de,
                        Some(std::sync::Arc::new(occt_geom::geom2d::Curve2d::Line(line))),
                        &face,
                        tol,
                    )
                    .map_err(fail)?;
                    bld.degenerated(&de, true).map_err(fail)?;
                    bld.range(&de, 0.0, len, false).map_err(fail)?;
                    edges.push(de);
                    gaps = true;
                }
            }
            if gaps {
                let nw = bld.make_wire();
                for e in &edges {
                    bld.add(nw.as_shape(), e.as_shape())
                        .map_err(|e| SweepError::BadTool(format!("{e}")))?;
                }
                wires.push(nw.as_shape().oriented(wire.as_shape().orientation()));
                face_changed = true;
            } else {
                wires.push(wire.as_shape().clone());
            }
        }
        if face_changed {
            let nf = bld.make_face_loc(Some(surf), &loc, bt::tolerance_face(&face));
            for w in &wires {
                bld.add(nf.as_shape(), w)
                    .map_err(|e| SweepError::BadTool(format!("{e}")))?;
            }
            reshape.replace(face.as_shape(), nf.as_shape());
            changed = true;
        }
    }
    if !changed {
        return Ok(shape.clone());
    }
    reshape
        .apply(shape, ShapeEnum::Shape)
        .map_err(|e| SweepError::BadTool(format!("healing the tool: {e}")))
}

impl Tool {
    pub fn new(shape: &Shape) -> Result<Tool> {
        let mut fmap = IndexedMapOfShape::new();
        occt_topo::top_exp::map_shapes(shape, ShapeEnum::Face, &mut fmap);
        if fmap.extent() == 0 {
            return Err(SweepError::BadTool("the tool has no faces".into()));
        }
        let mut faces = Vec::new();
        let mut emap = IndexedMapOfShape::new();
        let mut edges: Vec<EdgeGeom> = Vec::new();
        for i in 1..=fmap.extent() {
            let face = Face::from_shape_unchecked(fmap.find_key(i).clone());
            let fi = faces.len();
            faces.push(FaceGeom::new(&face)?);
            let mut ex = Explorer::find(face.as_shape(), ShapeEnum::Edge);
            while ex.more() {
                let e = Edge::from_shape_unchecked(ex.current().clone());
                let k = emap.find_index(e.as_shape());
                let idx = if k == 0 {
                    emap.add(e.as_shape());
                    let (c, loc, mut t0, mut t1) = bt::curve(&e);
                    if c.is_none() {
                        // a degenerate edge: no 3D curve, and the range is its pcurves' (a
                        // null 3D representation can carry any range at all)
                        (t0, t1) = bt::range(&e);
                    }
                    let tr = if loc.is_identity() {
                        None
                    } else {
                        Some(*loc.transformation())
                    };
                    edges.push(EdgeGeom {
                        edge: e.clone(),
                        curve: c,
                        tr,
                        t0,
                        t1,
                        degenerate: bt::degenerated(&e),
                        smooth: false,
                        sides: Vec::new(),
                    });
                    edges.len() - 1
                } else {
                    k - 1
                };
                if !edges[idx].sides.iter().any(|(f, _)| *f == fi) {
                    let (pc, _, _, _) = bt::curve_on_surface(&e, &face);
                    if let Some(pc) = pc {
                        edges[idx].sides.push((fi, pc));
                    }
                }
                ex.next();
            }
        }
        for e in edges.iter_mut() {
            e.smooth = e.degenerate || is_smooth(&faces, e);
        }
        let mut bb = occt_bnd::BndBox::new();
        occt_bnd::brep_bnd_lib::add(shape, &mut bb, false)
            .map_err(|e| SweepError::BadTool(format!("bounding box: {e}")))?;
        let (x0, y0, z0, x1, y1, z1) = bb
            .get()
            .map_err(|e| SweepError::BadTool(format!("bounding box: {e}")))?;
        let scale = ((x1 - x0).powi(2) + (y1 - y0).powi(2) + (z1 - z0).powi(2)).sqrt();
        if !(scale.is_finite() && scale > 0.0) {
            return Err(SweepError::BadTool("the tool has no extent".into()));
        }
        Ok(Tool {
            shape: shape.clone(),
            faces,
            edges,
            scale,
        })
    }

    /// Points spread over the tool's faces and edges (for clearance checks, never for geometry).
    pub fn samples(&self, n: usize) -> Vec<V3> {
        let mut out = Vec::new();
        for f in &self.faces {
            let [u0, u1, v0, v1] = f.ub;
            for i in 0..=n {
                for j in 0..=n {
                    let u = u0 + (u1 - u0) * i as f64 / n as f64;
                    let v = v0 + (v1 - v0) * j as f64 / n as f64;
                    if f.inside(u, v) {
                        let p = f.point(u, v);
                        if p[0].is_finite() {
                            out.push(p);
                        }
                    }
                }
            }
        }
        for e in &self.edges {
            if e.degenerate {
                continue;
            }
            for i in 0..=4 * n {
                let p = e.point(e.t0 + (e.t1 - e.t0) * i as f64 / (4 * n) as f64);
                if p[0].is_finite() {
                    out.push(p);
                }
            }
        }
        out
    }

    /// The least and greatest values of `l · x` over the tool, solved exactly: a solid's
    /// extreme along a direction is on a face where the normal is along it (the gradient of
    /// `l · S(u, v)` vanishes), on an edge where its tangent is square to it, or at a vertex.
    /// Each is refined by Newton's method from the best of a grid of samples, so the extent is
    /// found to rounding wherever the grid lands in the extreme's basin; it is never less than
    /// the samples' extent.
    pub fn extent_along(&self, l: V3) -> (f64, f64) {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        let n = 16;
        for f in &self.faces {
            let [u0, u1, v0, v1] = f.ub;
            let mut best = [(f64::INFINITY, [0.0; 2]), (f64::NEG_INFINITY, [0.0; 2])];
            for i in 0..=n {
                for j in 0..=n {
                    let u = u0 + (u1 - u0) * i as f64 / n as f64;
                    let v = v0 + (v1 - v0) * j as f64 / n as f64;
                    if !f.inside(u, v) {
                        continue;
                    }
                    let h = dot(l, f.point(u, v));
                    if !h.is_finite() {
                        continue;
                    }
                    if h < best[0].0 {
                        best[0] = (h, [u, v]);
                    }
                    if h > best[1].0 {
                        best[1] = (h, [u, v]);
                    }
                }
            }
            for (k, (h0, uv0)) in best.into_iter().enumerate() {
                if !h0.is_finite() {
                    continue;
                }
                let mut h = h0;
                let mut uv = uv0;
                // Newton on the gradient of l·S, kept where it improves and stays on the face
                for _ in 0..30 {
                    let d = f.d2(uv[0], uv[1]);
                    let (gu, gv) = (dot(l, d.su), dot(l, d.sv));
                    let (huu, huv, hvv) = (dot(l, d.suu), dot(l, d.suv), dot(l, d.svv));
                    let det = huu * hvv - huv * huv;
                    if det.abs() < 1e-300 {
                        break;
                    }
                    let du = -(hvv * gu - huv * gv) / det;
                    let dv = -(huu * gv - huv * gu) / det;
                    let nuv = [uv[0] + du, uv[1] + dv];
                    if !f.inside(nuv[0], nuv[1]) {
                        break;
                    }
                    let nh = dot(l, f.point(nuv[0], nuv[1]));
                    let better = if k == 0 { nh <= h } else { nh >= h };
                    if !better || !nh.is_finite() {
                        break;
                    }
                    let small = (du.abs() + dv.abs()) <= 1e-15 * (1.0 + uv[0].abs() + uv[1].abs());
                    uv = nuv;
                    h = nh;
                    if small {
                        break;
                    }
                }
                lo = lo.min(h);
                hi = hi.max(h);
            }
        }
        for e in &self.edges {
            if e.degenerate {
                continue;
            }
            let m = 4 * n;
            let tt = |i: usize| e.t0 + (e.t1 - e.t0) * i as f64 / m as f64;
            let mut best = [(f64::INFINITY, 0usize), (f64::NEG_INFINITY, 0usize)];
            for i in 0..=m {
                let h = dot(l, e.point(tt(i)));
                if !h.is_finite() {
                    continue;
                }
                if h < best[0].0 {
                    best[0] = (h, i);
                }
                if h > best[1].0 {
                    best[1] = (h, i);
                }
            }
            for (k, (h0, i0)) in best.into_iter().enumerate() {
                if !h0.is_finite() {
                    continue;
                }
                // golden-section search on the bracket around the best sample
                let sgn = if k == 0 { 1.0 } else { -1.0 };
                let (mut a, mut b) = (tt(i0.saturating_sub(1)), tt((i0 + 1).min(m)));
                let g = 0.5 * (5f64.sqrt() - 1.0);
                let fx = |t: f64| sgn * dot(l, e.point(t));
                let mut c = b - g * (b - a);
                let mut dd = a + g * (b - a);
                let (mut fc, mut fd) = (fx(c), fx(dd));
                for _ in 0..80 {
                    if fc < fd {
                        b = dd;
                        dd = c;
                        fd = fc;
                        c = b - g * (b - a);
                        fc = fx(c);
                    } else {
                        a = c;
                        c = dd;
                        fc = fd;
                        dd = a + g * (b - a);
                        fd = fx(dd);
                    }
                }
                let hb = sgn * fc.min(fd);
                let h = if k == 0 { h0.min(hb) } else { h0.max(hb) };
                lo = lo.min(h);
                hi = hi.max(h);
            }
        }
        (lo, hi)
    }
}
