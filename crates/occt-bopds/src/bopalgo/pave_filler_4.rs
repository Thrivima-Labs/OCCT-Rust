//! Port of `BOPAlgo_PaveFiller_4.cxx` (OCCT 8.0.2): Vertex/Face intersections.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::collections::{BTreeSet, HashMap, HashSet};

use occt_topo::ShapeEnum;

use crate::bopalgo::pave_filler::{GlueEnum, PaveFiller};
use crate::bopds::{InterfVF, Pair, SubIterator};

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::PerformVF`.
    pub(crate) fn perform_vf(&mut self) {
        let pairs = {
            let (Some(ds), Some(iter)) = (&self.ds, &mut self.iterator) else {
                return;
            };
            iter.collect_pairs(ds, ShapeEnum::Vertex, ShapeEnum::Face)
        };

        if self.glue == GlueEnum::Full {
            for (nv, nf) in pairs {
                if !self.ds().is_sub_shape(nv, nf) {
                    self.ds_mut().change_face_info(nf);
                }
            }
            return;
        }

        if pairs.is_empty() {
            self.treat_vertices_ee();
            return;
        }

        struct VfTask {
            nvx: i32,
            nf: i32,
            v: occt_topo::Vertex,
            f: occt_topo::Face,
        }
        let mut tasks: Vec<VfTask> = Vec::new();
        let mut mvf_pairs: HashMap<Pair, BTreeSet<i32>> = HashMap::new();

        for (nv, nf) in pairs {
            if self.ds().is_sub_shape(nv, nf) || self.ds().has_interf(nv, nf) {
                continue;
            }
            self.ds_mut().change_face_info(nf);
            if self.ds().has_interf_shape_sub_shapes(nv, nf, true) {
                continue;
            }
            let nvx = self.ds().get_same_domain_index(nv);
            let pair = Pair::from_indices(nvx, nf);
            if let Some(mv) = mvf_pairs.get_mut(&pair) {
                mv.insert(nv);
                continue;
            }
            let mut mv = BTreeSet::new();
            mv.insert(nv);
            mvf_pairs.insert(pair, mv);

            let (Some(v), Some(f)) = (
                self.ds().shape(nvx).as_vertex(),
                self.ds().shape(nf).as_face(),
            ) else {
                continue;
            };
            tasks.push(VfTask { nvx, nf, v, f });
        }

        let fuzz = self.options.fuzzy_value();
        for task in tasks {
            let res = self.context.compute_vf(&task.v, &task.f, fuzz);
            let Ok((flag, u, v, tol_v_new)) = res else {
                self.add_intersection_failed_warning();
                continue;
            };
            if flag != 0 {
                continue;
            }

            let pair = Pair::from_indices(task.nvx, task.nf);
            let mv = mvf_pairs.get(&pair).cloned().unwrap_or_default();
            let mut last_nvx = task.nvx;
            for nv in mv {
                let mut vf = InterfVF::default();
                vf.set_indices(nv, task.nf);
                vf.set_uv(u, v);
                self.ds_mut().add_interf(nv, task.nf);
                last_nvx = self.update_vertex(nv, tol_v_new);
                if self.ds().is_new_shape(last_nvx) {
                    vf.set_index_new(last_nvx);
                }
                self.ds_mut().change_interf_vf().push(vf);
            }
            self.ds_mut()
                .change_face_info(task.nf)
                .change_vertices_in()
                .insert(last_nvx);
        }

        self.treat_vertices_ee();
    }

    /// `BOPAlgo_PaveFiller::TreatVerticesEE`.
    pub(crate) fn treat_vertices_ee(&mut self) {
        let mut liv: Vec<i32> = Vec::new();
        let mut lif: Vec<i32> = Vec::new();
        let mut mi: HashSet<i32> = HashSet::new();
        {
            let ds = self.ds();
            for ee in ds.interf_ee() {
                if let Some(nv) = ee.get_index_new() {
                    if mi.insert(nv) {
                        liv.push(nv);
                    }
                }
            }
            if liv.is_empty() {
                return;
            }
            for nf in 0..ds.nb_source_shapes() as i32 {
                if ds.shape_info(nf).shape_type() == ShapeEnum::Face {
                    lif.push(nf);
                }
            }
            if lif.is_empty() {
                return;
            }
        }

        let mut it = SubIterator::new();
        it.set_sub_set1(&lif);
        it.set_sub_set2(&liv);
        it.prepare(self.ds());
        it.initialize();

        let fuzz = self.options.fuzzy_value();
        while it.more() {
            let (nv, nf) = it.value(self.ds());
            it.next();
            let on_contains = self
                .ds_mut()
                .change_face_info(nf)
                .vertices_on()
                .contains(&nv);
            if on_contains {
                continue;
            }
            let (Some(v), Some(f)) = (
                self.ds().shape(nv).as_vertex(),
                self.ds().shape(nf).as_face(),
            ) else {
                continue;
            };
            if let Ok((0, u, v_p, _)) = self.context.compute_vf(&v, &f, fuzz) {
                let mut vf = InterfVF::default();
                vf.set_indices(nv, nf);
                vf.set_uv(u, v_p);
                self.ds_mut().change_interf_vf().push(vf);
                self.ds_mut().add_interf(nv, nf);
                self.ds_mut()
                    .change_face_info(nf)
                    .change_vertices_in()
                    .insert(nv);
            }
        }
    }
}
