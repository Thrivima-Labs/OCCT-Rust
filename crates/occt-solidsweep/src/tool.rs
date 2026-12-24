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
            return Err(SweepError::BadTool("a face of the tool has no surface".into()));
        };
        let t = loc.transformation().clone();
        let tr = if loc.is_identity() { None } else { Some(t) };
        let sign = if face.as_shape().orientation() == Orientation::Reversed { -1.0 } else { 1.0 };
        let (u0, u1, v0, v1) = occt_bnd::brep_bnd_lib::uv_bounds(face)
            .map_err(|e| SweepError::BadTool(format!("a face's parameter bounds: {e}")))?;
        let uper = if surf.is_u_periodic() { surf.u_period().ok() } else { None };
        let vper = if surf.is_v_periodic() { surf.v_period().ok() } else { None };
        let cls = FClass2d::new(face, 1e-9)
            .map_err(|e| SweepError::BadTool(format!("a face's classifier: {e}")))?;
        Ok(FaceGeom { face: face.clone(), surf, tr, sign, ub: [u0, u1, v0, v1], uper, vper, cls })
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
            Err(_) => D2 { p: [f64::NAN; 3], su: [0.0; 3], sv: [0.0; 3], suu: [0.0; 3], suv: [0.0; 3], svv: [0.0; 3] },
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
        matches!(self.cls.perform(&Pnt2d::new(u, v), true), Ok(State::In) | Ok(State::On))
    }

    pub fn is_plane(&self) -> bool {
        matches!(&*self.surf, occt_geom::Surface::Plane(_))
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
        let Some(c) = &self.curve else { return [f64::NAN; 3] };
        match c.d0(t) {
            Ok(p) => match &self.tr {
                Some(tr) => from_pnt(&p.transformed(tr)),
                None => from_pnt(&p),
            },
            Err(_) => [f64::NAN; 3],
        }
    }
    pub fn tangent(&self, t: f64) -> V3 {
        let Some(c) = &self.curve else { return [f64::NAN; 3] };
        match c.d1(t) {
            Ok(d) => match &self.tr {
                Some(tr) => from_vec(&d.d1.transformed(tr)),
                None => from_vec(&d.d1),
            },
            Err(_) => [f64::NAN; 3],
        }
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
    pub faces: Vec<FaceGeom>,
    pub edges: Vec<EdgeGeom>,
    /// Diagonal of the tool's bounding box: the length scale of every tolerance.
    pub scale: f64,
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
                    let (c, loc, t0, t1) = bt::curve(&e);
                    let tr = if loc.is_identity() { None } else { Some(loc.transformation().clone()) };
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
        let (x0, y0, z0, x1, y1, z1) =
            bb.get().map_err(|e| SweepError::BadTool(format!("bounding box: {e}")))?;
        let scale = ((x1 - x0).powi(2) + (y1 - y0).powi(2) + (z1 - z0).powi(2)).sqrt();
        if !(scale.is_finite() && scale > 0.0) {
            return Err(SweepError::BadTool("the tool has no extent".into()));
        }
        Ok(Tool { faces, edges, scale })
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
}
