// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_FaceConnect.{hxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_FaceConnect.{hxx,cxx}`: rebuild connectivity between faces in a shell.

use std::collections::HashMap;

use occt_gp::precision;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisEdge;
use occt_shapeanalysis::shape_build::ShapeBuildEdge;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::{Builder, Edge, Face, Orientation, Shape, ShapeEnum, Shell, Wire};

fn shape_key(s: &Shape) -> (usize, usize) {
    (s.tshape_addr(), s.location().hash_code() as usize)
}

/// `ShapeFix_FaceConnect`.
#[derive(Clone, Default)]
pub struct ShapeFixFaceConnect {
    connected: HashMap<(usize, usize), Vec<Face>>,
    ori_free_edges: HashMap<(usize, usize), Vec<Edge>>,
    res_free_edges: HashMap<(usize, usize), Vec<Edge>>,
    res_shar_edges: HashMap<(usize, usize), Vec<Edge>>,
}

impl ShapeFixFaceConnect {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ShapeFix_FaceConnect::Clear`.
    pub fn clear(&mut self) {
        self.connected.clear();
        self.ori_free_edges.clear();
        self.res_free_edges.clear();
        self.res_shar_edges.clear();
    }

    /// `ShapeFix_FaceConnect::Add(aFirst, aSecond)`.
    pub fn add(&mut self, first: &Face, second: &Face) -> bool {
        if first.is_null() || second.is_null() || first.as_shape().is_same(second.as_shape()) {
            return false;
        }
        let k1 = shape_key(first.as_shape());
        let list = self.connected.entry(k1).or_default();
        if list
            .iter()
            .any(|f| f.as_shape().is_same(second.as_shape()))
        {
            return false;
        }
        list.push(second.clone());
        true
    }

    /// `ShapeFix_FaceConnect::Build(shell, sewtoler, fixtoler)`.
    ///
    /// Rebuilds shared edges between adjacent faces recorded via `add` using `sewtoler` for
    /// matching and `fixtoler` for tolerance clamping.
    pub fn build(&mut self, shell: &Shell, sewtoler: f64, fixtoler: f64) -> Shell {
        if self.connected.is_empty() {
            return shell.clone();
        }
        let tol = sewtoler.max(precision::confusion());
        let b = Builder;
        let new_shell = b.make_shell();
        let sae = ShapeAnalysisEdge::new();
        let mut faces: Vec<Face> = Vec::new();
        let mut exp_f = Explorer::find(shell.as_shape(), ShapeEnum::Face);
        while exp_f.more() {
            if let Ok(f) = Face::try_from(exp_f.current().clone()) {
                faces.push(f);
            }
            exp_f.next();
        }

        // Map free edges by midpoint for sewing matching within sewtoler.
        let mut edge_to_face: HashMap<(usize, usize), Face> = HashMap::new();
        let mut all_edges: Vec<Edge> = Vec::new();
        for f in &faces {
            let mut exp_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
            while exp_e.more() {
                if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                    let ek = shape_key(e.as_shape());
                    edge_to_face.entry(ek).or_insert_with(|| f.clone());
                    all_edges.push(e);
                }
                exp_e.next();
            }
        }

        // Update vertex tolerances on connected boundary edges where endpoints lie within sewtoler.
        let mut replaced: HashMap<(usize, usize), Edge> = HashMap::new();
        for i in 0..all_edges.len() {
            for j in (i + 1)..all_edges.len() {
                let e1 = &all_edges[i];
                let e2 = &all_edges[j];
                if e1.as_shape().is_same(e2.as_shape()) {
                    continue;
                }
                let (v1a, v1b) = top_exp::vertices(e1, false);
                let (v2a, v2b) = top_exp::vertices(e2, false);
                let p1a = bt::pnt(&v1a);
                let p1b = bt::pnt(&v1b);
                let p2a = bt::pnt(&v2a);
                let p2b = bt::pnt(&v2b);
                let direct = p1a.distance(&p2a) <= tol && p1b.distance(&p2b) <= tol;
                let rev = p1a.distance(&p2b) <= tol && p1b.distance(&p2a) <= tol;
                if direct || rev {
                    let (mut va, mut vb) = (v1a.clone(), v1b.clone());
                    let da = p1a.distance(if direct { &p2a } else { &p2b });
                    let db = p1b.distance(if direct { &p2b } else { &p2a });
                    if da > bt::tolerance_vertex(&va) && da <= fixtoler.max(tol) {
                        let _ = b.update_vertex_tol(&va, da * 1.0001);
                    }
                    if db > bt::tolerance_vertex(&vb) && db <= fixtoler.max(tol) {
                        let _ = b.update_vertex_tol(&vb, db * 1.0001);
                    }
                    va.set_orientation(if direct {
                        Orientation::Forward
                    } else {
                        Orientation::Reversed
                    });
                    vb.set_orientation(if direct {
                        Orientation::Reversed
                    } else {
                        Orientation::Forward
                    });
                    let mut e2_new = ShapeBuildEdge.copy_replace_vertices(
                        e2,
                        va.as_shape(),
                        vb.as_shape(),
                    );
                    e2_new.set_orientation(e2.as_shape().orientation());
                    let _ = sae.has_curve3d(&e2_new);
                    replaced.insert(shape_key(e2.as_shape()), e2_new);
                }
            }
        }

        for f in &faces {
            if replaced.is_empty() {
                let _ = b.add(new_shell.as_shape(), f.as_shape());
                continue;
            }
            let nf = f.as_shape().empty_copied();
            let mut exp_w = Explorer::find(f.as_shape(), ShapeEnum::Wire);
            while exp_w.more() {
                if let Ok(w) = Wire::try_from(exp_w.current().clone()) {
                    let nw = b.make_wire();
                    let mut exp_e = Explorer::find(w.as_shape(), ShapeEnum::Edge);
                    while exp_e.more() {
                        if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                            let ek = shape_key(e.as_shape());
                            if let Some(re) = replaced.get(&ek) {
                                let _ = b.add(nw.as_shape(), re.as_shape());
                            } else {
                                let _ = b.add(nw.as_shape(), e.as_shape());
                            }
                        }
                        exp_e.next();
                    }
                    let _ = b.add(&nf, nw.as_shape());
                }
                exp_w.next();
            }
            let _ = b.add(new_shell.as_shape(), &nf);
        }

        new_shell.set_closed(bt::is_closed(new_shell.as_shape()));
        self.clear();
        new_shell
    }
}
