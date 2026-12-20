//! Port of `BRepOffset_Inter3d.hxx` / `BRepOffset_Inter3d.cxx`.
//!
//! Computes 3D face-face intersections between offset faces using
//! `occt-inttools::FaceFace` and stores resulting section edges in `AsDes`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;

use occt_bop::ShapeKey;
use occt_gp::precision;
use occt_inttools::face_face::FaceFace;
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Face, Shape};

use crate::shape_maps::{AsDes, Image};
use crate::tool;

/// Port of `BRepOffset_Inter3d`.
pub struct Inter3d {
    as_des: AsDes,
    touched: HashSet<ShapeKey>,
    done_pairs: HashSet<(ShapeKey, ShapeKey)>,
    new_edges: Vec<Shape>,
    side: i32,
    tol: f64,
}

impl Inter3d {
    pub fn new(as_des: AsDes, side: i32, tol: f64) -> Self {
        Self {
            as_des,
            touched: HashSet::new(),
            done_pairs: HashSet::new(),
            new_edges: Vec::new(),
            side,
            tol: tol.max(precision::confusion()),
        }
    }

    pub fn as_des(&self) -> &AsDes {
        &self.as_des
    }

    pub fn as_des_mut(&mut self) -> &mut AsDes {
        &mut self.as_des
    }

    pub fn into_as_des(self) -> AsDes {
        self.as_des
    }

    pub fn new_edges(&self) -> &[Shape] {
        &self.new_edges
    }

    pub fn touched_faces(&self) -> &HashSet<ShapeKey> {
        &self.touched
    }

    pub fn is_done(&self, f1: &Face, f2: &Face) -> bool {
        let k1 = ShapeKey(f1.as_shape().clone());
        let k2 = ShapeKey(f2.as_shape().clone());
        self.done_pairs.contains(&(k1.clone(), k2.clone()))
            || self.done_pairs.contains(&(k2, k1))
    }

    /// Intersect two offset faces using `occt-inttools::FaceFace`.
    pub fn intersect_faces(&mut self, f1: &Face, f2: &Face) -> Vec<Shape> {
        let mut created = Vec::new();
        if f1.is_same(f2.as_shape()) || self.is_done(f1, f2) {
            return created;
        }
        let k1 = ShapeKey(f1.as_shape().clone());
        let k2 = ShapeKey(f2.as_shape().clone());
        self.done_pairs.insert((k1.clone(), k2.clone()));

        // Quick bounding box rejection.
        let b1 = tool::face_bbox(f1, self.tol);
        let b2 = tool::face_bbox(f2, self.tol);
        if b1.is_out(&b2) {
            return created;
        }

        let mut ff = FaceFace::new();
        ff.set_parameters(true, true, true, self.tol);
        let mut ctx = occt_inttools::Context::new();
        if ff.perform(f1, f2, &mut ctx).is_err() || !ff.is_done() {
            return created;
        }

        let bb = Builder;
        let Ok(curves) = ff.lines() else {
            return created;
        };
        for curve in curves {
            let Some(c3d) = curve.curve() else {
                continue;
            };
            let Ok(Some((f, l, _, _))) = curve.bounds() else {
                continue;
            };
            let edge = bb.make_edge(Some(c3d.clone()), self.tol);
            let _ = bb.range(&edge, f, l, false);
            if let Some(c2d1) = curve.first_curve2d() {
                let _ = bb.update_edge_pcurve_face(&edge, Some(c2d1.clone()), f1, self.tol);
            }
            if let Some(c2d2) = curve.second_curve2d() {
                let _ = bb.update_edge_pcurve_face(&edge, Some(c2d2.clone()), f2, self.tol);
            }
            let es = edge.as_shape().clone();
            self.as_des.add(f1.as_shape(), &es);
            self.as_des.add(f2.as_shape(), &es);
            self.new_edges.push(es.clone());
            self.touched.insert(k1.clone());
            self.touched.insert(k2.clone());
            created.push(es);
        }

        let _ = (self.side, bt::tolerance_face(f1));
        created
    }

    /// Port of `BRepOffset_Inter3d::Compute` — intersect all candidate pairs in `faces`.
    pub fn compute_faces(&mut self, faces: &[Face], _init_offset_face: &Image) {
        for i in 0..faces.len() {
            for j in (i + 1)..faces.len() {
                let _ = self.intersect_faces(&faces[i], &faces[j]);
            }
        }
    }

    /// Store an existing common edge between two faces in `AsDes`.
    pub fn store(&mut self, f1: &Face, f2: &Face, edge: &Edge) {
        let es = edge.as_shape();
        self.as_des.add(f1.as_shape(), es);
        self.as_des.add(f2.as_shape(), es);
        self.touched.insert(ShapeKey(f1.as_shape().clone()));
        self.touched.insert(ShapeKey(f2.as_shape().clone()));
        self.new_edges.push(es.clone());
    }
}
