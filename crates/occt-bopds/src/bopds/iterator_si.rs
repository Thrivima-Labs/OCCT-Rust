//! Port of `BOPDS_IteratorSI.{hxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_inttools::Context;
use occt_topo::ShapeEnum;

use crate::bopds::ds::DS;
use crate::bopds::iterator::Iterator;
use crate::bopds::pair::Pair;
use crate::bopds::tools::Tools;
use crate::boptools::box_tree::BoxTree;

/// Self-intersection bounding-box iterator (`BOPDS_IteratorSI`).
#[derive(Default)]
pub struct IteratorSI {
    inner: Iterator,
}

impl IteratorSI {
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    pub fn set_run_parallel(&mut self, flag: bool) {
        self.inner.set_run_parallel(flag);
    }

    #[inline]
    pub fn run_parallel(&self) -> bool {
        self.inner.run_parallel()
    }

    #[inline]
    pub fn expected_length(&self) -> usize {
        self.inner.expected_length()
    }

    #[inline]
    pub fn initialize(&mut self, t1: ShapeEnum, t2: ShapeEnum) {
        self.inner.initialize(t1, t2);
    }

    #[inline]
    pub fn more(&self) -> bool {
        self.inner.more()
    }

    #[inline]
    pub fn next(&mut self) {
        self.inner.next();
    }

    #[inline]
    pub fn value(&self, ds: &DS) -> (i32, i32) {
        self.inner.value(ds)
    }

    pub fn collect_pairs(&mut self, ds: &DS, t1: ShapeEnum, t2: ShapeEnum) -> Vec<(i32, i32)> {
        self.inner.collect_pairs(ds, t1, t2)
    }

    /// Clears lists for interference types strictly above `level`.
    pub fn update_by_level_of_check(&mut self, level: i32) {
        let nb = DS::nb_interf_types();
        let start = (level + 1).max(0) as usize;
        let lists = self.inner.lists_mut();
        for i in start..nb {
            lists[i].clear();
        }
    }

    pub fn prepare(
        &mut self,
        ds: &DS,
        _ctx: Option<&mut Context>,
        _check_obb: bool,
        _fuzzy_value: f64,
    ) {
        for list in self.inner.lists_mut() {
            list.clear();
        }
        self.inner.set_use_ext(false);

        let nb_s = ds.nb_source_shapes();
        let mut bb_tree = BoxTree::with_capacity(nb_s);
        for i in 0..nb_s as i32 {
            let si = ds.shape_info(i);
            if !si.is_interfering() {
                continue;
            }
            bb_tree.add_bnd(i, si.bnd_box());
        }
        bb_tree.build();

        let mut raw_pairs = Vec::new();
        BoxTree::select_pairs(&bb_tree, &bb_tree, true, &mut raw_pairs);

        let lists = self.inner.lists_mut();
        for (id1, id2) in raw_pairs {
            let si1 = ds.shape_info(id1);
            let si2 = ds.shape_info(id2);
            let t1 = si1.shape_type();
            let t2 = si2.shape_type();
            let it1 = Tools::type_to_integer_one(t1);
            let it2 = Tools::type_to_integer_one(t2);
            if (it1 < it2 && si1.has_sub_shape(id2)) || (it1 > it2 && si2.has_sub_shape(id1)) {
                continue;
            }
            let ix = Tools::type_to_integer(t1, t2);
            if ix >= 0 {
                lists[ix as usize].push(Pair::from_indices(id1.min(id2), id1.max(id2)));
            }
        }
    }
}
