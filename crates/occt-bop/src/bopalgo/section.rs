//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_Section.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;

use occt_bopds::{GlueEnum, PaveFiller};
use occt_topo::{Builder as BRepBuilder, Explorer, Shape, ShapeEnum};

use crate::bopalgo::builder::Builder;
use crate::error::{BopAlertKind, BopReport};
use crate::history::History;
use crate::shape_ext::{map_shapes_and_ancestors, map_shapes_type, IndexedDataMap, IndexedSet, ShapeKey};
use crate::tools;

/// Computes intersection curves and vertices between arguments (`BOPAlgo_Section`).
pub struct Section {
    pub(crate) builder: Builder,
}

impl Default for Section {
    fn default() -> Self {
        Self::new()
    }
}

impl Section {
    pub fn new() -> Self {
        Self {
            builder: Builder::new(),
        }
    }

    pub fn clear(&mut self) {
        self.builder.clear();
    }

    pub fn add_argument(&mut self, s: Shape) {
        self.builder.add_argument(s);
    }

    pub fn set_arguments(&mut self, ls: Vec<Shape>) {
        self.builder.set_arguments(ls);
    }

    pub fn arguments(&self) -> &[Shape] {
        self.builder.arguments()
    }

    pub fn set_run_parallel(&mut self, flag: bool) {
        self.builder.set_run_parallel(flag);
    }

    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.builder.set_fuzzy_value(fuzz);
    }

    pub fn set_non_destructive(&mut self, flag: bool) {
        self.builder.set_non_destructive(flag);
    }

    pub fn set_glue(&mut self, glue: GlueEnum) {
        self.builder.set_glue(glue);
    }

    pub fn set_use_obb(&mut self, use_obb: bool) {
        self.builder.set_use_obb(use_obb);
    }

    pub fn set_to_fill_history(&mut self, flag: bool) {
        self.builder.set_to_fill_history(flag);
    }

    pub fn shape(&self) -> &Shape {
        self.builder.shape()
    }

    pub fn report(&self) -> &BopReport {
        self.builder.report()
    }

    pub fn has_errors(&self) -> bool {
        self.builder.has_errors()
    }

    pub fn has_warnings(&self) -> bool {
        self.builder.has_warnings()
    }

    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.builder.modified(s)
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.builder.generated(s)
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.builder.is_deleted(s)
    }

    pub fn has_modified(&self) -> bool {
        self.builder.has_modified()
    }

    pub fn has_generated(&self) -> bool {
        self.builder.has_generated()
    }

    pub fn has_deleted(&self) -> bool {
        self.builder.has_deleted()
    }

    pub fn history(&mut self) -> Option<&History> {
        self.builder.history()
    }

    pub fn perform(&mut self) {
        self.builder.report.clear();
        let mut pf = PaveFiller::new();
        pf.set_arguments(self.builder.arguments.clone());
        pf.set_run_parallel(self.builder.run_parallel);
        pf.set_fuzzy_value(self.builder.fuzzy_value);
        pf.set_non_destructive(self.builder.non_destructive);
        pf.set_glue(self.builder.glue);
        pf.set_use_obb(self.builder.use_obb);
        pf.perform();
        self.perform_with_filler(pf);
    }

    pub fn perform_with_filler(&mut self, pf: PaveFiller) {
        self.builder.report.clear();
        self.builder.pave_filler = Some(pf);
        self.perform_internal_1();
    }

    fn check_data(&mut self) {
        if self.builder.arguments.is_empty() {
            self.builder.report.add_error(BopAlertKind::TooFewArguments);
            return;
        }
        self.builder.check_filler();
    }

    fn perform_internal_1(&mut self) {
        self.check_data();
        if self.has_errors() {
            return;
        }
        self.builder.prepare();
        if self.has_errors() {
            return;
        }
        self.builder.context = occt_inttools::Context::new();

        self.builder.fill_images_vertices();
        self.builder.build_result(ShapeEnum::Vertex);
        self.builder.fill_images_edges();
        self.builder.build_result(ShapeEnum::Edge);

        self.build_section();
        if self.has_errors() {
            return;
        }
        self.builder.prepare_history();
        if self.has_errors() {
            return;
        }
        self.builder.post_treat();
    }

    fn build_section(&mut self) {
        self.builder.report.clear();
        let bb = BRepBuilder;
        let rc1 = tools::make_container(ShapeEnum::Compound);

        let Some(ref pf) = self.builder.pave_filler else {
            return;
        };
        let ds = pf.ds();
        let nb = ds.nb_source_shapes();

        // 1. Face section vertices, IN new/interfered vertices, section edges.
        for i in 0..nb {
            let si = ds.shape_info(i as i32);
            if si.shape_type() != ShapeEnum::Face {
                continue;
            }
            if let Some(fi) = ds.face_info(i as i32) {
                for &nv in fi.vertices_sc() {
                    let _ = bb.add(&rc1, ds.shape(nv));
                }
                for &nv in fi.vertices_in() {
                    if nv >= 0 && (ds.is_new_shape(nv) || ds.has_interf_one(nv)) {
                        let _ = bb.add(&rc1, ds.shape(nv));
                    }
                }
                for pb in fi.pave_blocks_sc().iter() {
                    let ne = pb.borrow().edge();
                    let _ = bb.add(&rc1, ds.shape(ne));
                }
            }
        }

        // 2. Common blocks between an edge and a face.
        for lpb in ds.pave_blocks_pool() {
            for pb in lpb {
                if let Some(cb) = ds.common_block(pb) {
                    if !cb.borrow().faces().is_empty() {
                        let pbr = cb.borrow().pave_block1().clone();
                        let ne = pbr.borrow().edge();
                        let _ = bb.add(&rc1, ds.shape(ne));
                    }
                }
            }
        }

        // 3. Boundaries shared by >1 arguments.
        let mut msi: IndexedDataMap<ShapeKey, i32> = IndexedDataMap::new();
        let mut seen_args: HashSet<ShapeKey> = HashSet::new();
        for sa in &self.builder.arguments {
            if !seen_args.insert(ShapeKey(sa.clone())) {
                continue;
            }
            let mut ls = Vec::new();
            let mut fence = HashSet::new();
            for t in [ShapeEnum::Edge, ShapeEnum::Vertex] {
                let mut exp = Explorer::find(sa, t);
                while exp.more() {
                    let s = exp.current();
                    if fence.insert(ShapeKey(s.clone())) {
                        ls.push(s.clone());
                    }
                    exp.next();
                }
            }
            let mut ms: IndexedSet<ShapeKey> = IndexedSet::new();
            for s in &ls {
                if let Some(im) = self.builder.images.get(&ShapeKey(s.clone())) {
                    for s_im in im {
                        map_shapes_type(s_im, ShapeEnum::Vertex, &mut ms);
                        map_shapes_type(s_im, ShapeEnum::Edge, &mut ms);
                    }
                } else {
                    map_shapes_type(s, ShapeEnum::Vertex, &mut ms);
                    map_shapes_type(s, ShapeEnum::Edge, &mut ms);
                }
            }
            for sk in ms.iter() {
                if let Some(cnt) = msi.get_mut(sk) {
                    *cnt += 1;
                } else {
                    msi.add(sk.clone(), 1);
                }
            }
        }

        // 4. Build final compound.
        let mut mve: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        map_shapes_and_ancestors(&rc1, ShapeEnum::Vertex, ShapeEnum::Edge, &mut mve);

        for i in 0..msi.len() {
            let (vk, &cnt) = msi.get_index(i).unwrap();
            if cnt > 1 {
                map_shapes_and_ancestors(&vk.0, ShapeEnum::Vertex, ShapeEnum::Edge, &mut mve);
            }
        }

        let rc = tools::make_container(ShapeEnum::Compound);
        let mut fence: HashSet<ShapeKey> = HashSet::new();
        for i in 0..mve.len() {
            let (vk, le) = mve.get_index(i).unwrap();
            if le.is_empty() {
                if fence.insert(vk.clone()) {
                    let _ = bb.add(&rc, &vk.0);
                }
            } else {
                for e in le {
                    if fence.insert(ShapeKey(e.clone())) {
                        let _ = bb.add(&rc, e);
                    }
                }
            }
        }

        self.builder.shape_state.shape = rc;
    }
}
