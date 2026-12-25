// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_FixSmallFace.{hxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_FixSmallFace.{hxx,cxx}`: detect and remove spot and strip faces.

use occt_bnd::brep_bnd_lib;
use occt_bnd::BndBox;
use occt_geom::GeomCurve;
use occt_gp::{precision, Pnt};
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Builder, Compound, Edge, Face, Shape, ShapeEnum, Vertex};

use crate::root::ShapeFixRoot;

/// `ShapeFix_FixSmallFace`.
#[derive(Clone)]
pub struct ShapeFixFixSmallFace {
    pub root: ShapeFixRoot,
    shape: Shape,
    result: Shape,
    status: i32,
}

impl Default for ShapeFixFixSmallFace {
    fn default() -> Self {
        Self {
            root: ShapeFixRoot::new(),
            shape: Shape::default(),
            result: Shape::default(),
            status: encode_status(Status::Ok),
        }
    }
}

impl ShapeFixFixSmallFace {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn init(&mut self, shape: &Shape) {
        self.shape = shape.clone();
        self.result = shape.clone();
        if self.root.context().is_none() {
            self.root.set_context(Some(ShapeBuildReShape::new()));
        }
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.root.set_precision(preci);
    }

    pub fn set_context(&mut self, ctx: Option<ShapeBuildReShape>) {
        self.root.set_context(ctx);
    }

    /// Returns the resulting shape (`myResult`).
    #[allow(clippy::misnamed_getters)]
    pub fn shape(&self) -> &Shape {
        &self.result
    }

    pub fn status(&self, s: Status) -> bool {
        decode_status(self.status, s)
    }

    /// `ShapeFix_FixSmallFace::Perform`.
    pub fn perform(&mut self) {
        self.status = encode_status(Status::Ok);
        let _ = self.fix_spot_face();
        let _ = self.fix_strip_face(self.status(Status::Done));
    }

    fn is_spot_face(&self, face: &Face, tol: f64) -> bool {
        let mut bb = BndBox::new();
        if brep_bnd_lib::add(face.as_shape(), &mut bb, false).is_err() {
            return false;
        }
        let Ok((x1, y1, z1, x2, y2, z2)) = bb.get() else {
            return false;
        };
        let dx = x2 - x1;
        let dy = y2 - y1;
        let dz = z2 - z1;
        (dx * dx + dy * dy + dz * dz).sqrt() <= tol
    }

    fn is_strip_face(&self, face: &Face, tol: f64) -> Option<(Edge, Edge)> {
        let mut long_edges = Vec::new();
        let mut exp_e = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while exp_e.more() {
            if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                let (c3d, _, f, l) = bt::curve(&e);
                if let Some(c) = c3d {
                    let (Ok(p1), Ok(p2)) = (c.value(f), c.value(l)) else {
                        exp_e.next();
                        continue;
                    };
                    let d = p1.distance(&p2);
                    if d > tol {
                        long_edges.push(e);
                    }
                }
            }
            exp_e.next();
        }
        if long_edges.len() == 2 {
            let e1 = &long_edges[0];
            let e2 = &long_edges[1];
            let Ok((Some(c1), f1, l1)) = bt::curve_transformed(e1) else {
                return None;
            };
            let Ok((Some(c2), f2, l2)) = bt::curve_transformed(e2) else {
                return None;
            };
            let (Ok(p1a), Ok(p1b), Ok(p2a), Ok(p2b)) =
                (c1.value(f1), c1.value(l1), c2.value(f2), c2.value(l2))
            else {
                return None;
            };
            let close_dir = p1a.distance(&p2a) <= tol && p1b.distance(&p2b) <= tol;
            let close_rev = p1a.distance(&p2b) <= tol && p1b.distance(&p2a) <= tol;
            if close_dir || close_rev {
                return Some((e1.clone(), e2.clone()));
            }
        }
        None
    }

    /// `ShapeFix_FixSmallFace::FixSpotFace`.
    pub fn fix_spot_face(&mut self) -> Shape {
        let tol = if self.root.precision() > 0.0 {
            self.root.precision()
        } else {
            precision::confusion()
        };
        let mut faces = Vec::new();
        let mut exp_f = Explorer::find(&self.shape, ShapeEnum::Face);
        while exp_f.more() {
            if let Ok(f) = Face::try_from(exp_f.current().clone()) {
                faces.push(f);
            }
            exp_f.next();
        }
        let mut changed = false;
        for f in &faces {
            if self.is_spot_face(f, tol) {
                let mut fc = f.clone();
                if self.replace_vertices_in_case_of_spot(&mut fc, tol) {
                    self.remove_faces_in_case_of_spot(f);
                    changed = true;
                    self.status |= encode_status(Status::Done1);
                }
            }
        }
        if changed {
            if let Some(ctx) = self.root.context_mut() {
                self.result = ctx.apply(&self.shape, ShapeEnum::Shape);
            }
        }
        self.result.clone()
    }

    /// `ShapeFix_FixSmallFace::ReplaceVerticesInCaseOfSpot`.
    pub fn replace_vertices_in_case_of_spot(&mut self, face: &mut Face, tol: f64) -> bool {
        let mut verts = Vec::new();
        let mut exp_v = Explorer::find(face.as_shape(), ShapeEnum::Vertex);
        while exp_v.more() {
            if let Ok(v) = Vertex::try_from(exp_v.current().clone()) {
                verts.push(v);
            }
            exp_v.next();
        }
        if verts.is_empty() {
            return false;
        }
        let mut sx = 0.0;
        let mut sy = 0.0;
        let mut sz = 0.0;
        for v in &verts {
            let p = bt::pnt(v);
            sx += p.x();
            sy += p.y();
            sz += p.z();
        }
        let n = verts.len() as f64;
        let avg = Pnt::new(sx / n, sy / n, sz / n);
        let new_v = Builder.make_vertex(&avg, tol.max(precision::confusion()));
        if let Some(ctx) = self.root.context_mut() {
            for v in &verts {
                let mut nv = new_v.clone();
                nv.set_orientation(v.as_shape().orientation());
                ctx.replace(v.as_shape(), nv.as_shape());
            }
        }
        true
    }

    /// `ShapeFix_FixSmallFace::RemoveFacesInCaseOfSpot`.
    pub fn remove_faces_in_case_of_spot(&mut self, face: &Face) -> bool {
        if let Some(ctx) = self.root.context_mut() {
            ctx.remove(face.as_shape());
            true
        } else {
            false
        }
    }

    /// `ShapeFix_FixSmallFace::FixStripFace`.
    pub fn fix_strip_face(&mut self, was_done: bool) -> Shape {
        let tol = if self.root.precision() > 0.0 {
            self.root.precision()
        } else {
            precision::confusion()
        };
        let mut faces = Vec::new();
        let mut exp_f = Explorer::find(&self.result, ShapeEnum::Face);
        while exp_f.more() {
            if let Ok(f) = Face::try_from(exp_f.current().clone()) {
                faces.push(f);
            }
            exp_f.next();
        }
        let mut changed = was_done;
        for f in &faces {
            if let Some((mut e1, mut e2)) = self.is_strip_face(f, tol) {
                let mut fc = f.clone();
                if self.replace_in_case_of_strip(&mut fc, &mut e1, &mut e2, tol) {
                    self.remove_faces_in_case_of_strip(f);
                    changed = true;
                    self.status |= encode_status(Status::Done2);
                }
            }
        }
        if changed {
            if let Some(ctx) = self.root.context_mut() {
                self.result = ctx.apply(&self.shape, ShapeEnum::Shape);
            }
        }
        self.result.clone()
    }

    /// `ShapeFix_FixSmallFace::ReplaceInCaseOfStrip`.
    pub fn replace_in_case_of_strip(
        &mut self,
        _face: &mut Face,
        e1: &mut Edge,
        e2: &mut Edge,
        _tol: f64,
    ) -> bool {
        if let Some(ctx) = self.root.context_mut() {
            let mut r = e1.clone();
            r.set_orientation(e2.as_shape().orientation());
            ctx.replace(e2.as_shape(), r.as_shape());
            true
        } else {
            false
        }
    }

    /// `ShapeFix_FixSmallFace::RemoveFacesInCaseOfStrip`.
    pub fn remove_faces_in_case_of_strip(&mut self, face: &Face) -> bool {
        if let Some(ctx) = self.root.context_mut() {
            ctx.remove(face.as_shape());
            true
        } else {
            false
        }
    }

    /// `ShapeFix_FixSmallFace::SplitOneFace`.
    pub fn split_one_face(&self, _face: &mut Face, _splitted: &mut Compound) -> bool {
        false
    }

    /// `ShapeFix_FixSmallFace::FixFace`.
    pub fn fix_face(&self, face: &Face) -> Face {
        face.clone()
    }

    /// `ShapeFix_FixSmallFace::FixShape`.
    pub fn fix_shape(&self) -> Shape {
        self.result.clone()
    }

    /// `ShapeFix_FixSmallFace::FixPinFace`.
    pub fn fix_pin_face(&self, _face: &mut Face) -> bool {
        false
    }
}
