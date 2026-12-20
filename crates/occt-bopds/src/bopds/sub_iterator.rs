//! Port of `BOPDS_SubIterator.{hxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::collections::HashSet;

use crate::bopds::ds::DS;
use crate::bopds::pair::Pair;
use crate::bopds::tools::Tools;
use crate::boptools::box_tree::BoxTree;

/// Computes bounding-box-overlapping pairs between two sub-sets of DS indices
/// (`BOPDS_SubIterator`).
#[derive(Default)]
pub struct SubIterator {
    list: Vec<Pair>,
    cursor: usize,
    sub_set1: Vec<i32>,
    sub_set2: Vec<i32>,
}

impl SubIterator {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn set_sub_set1(&mut self, li: &[i32]) {
        self.sub_set1 = li.to_vec();
    }

    pub fn sub_set1(&self) -> &[i32] {
        &self.sub_set1
    }

    pub fn set_sub_set2(&mut self, li: &[i32]) {
        self.sub_set2 = li.to_vec();
    }

    pub fn sub_set2(&self) -> &[i32] {
        &self.sub_set2
    }

    pub fn initialize(&mut self) {
        self.list.sort();
        self.cursor = 0;
    }

    #[inline]
    pub fn more(&self) -> bool {
        self.cursor < self.list.len()
    }

    #[inline]
    pub fn next(&mut self) {
        self.cursor += 1;
    }

    #[inline]
    pub fn value(&self, ds: &DS) -> (i32, i32) {
        let (n1, n2) = self.list[self.cursor].indices();
        let it1 = Tools::type_to_integer_one(ds.shape_info(n1).shape_type());
        let it2 = Tools::type_to_integer_one(ds.shape_info(n2).shape_type());
        if it1 < it2 {
            (n2, n1)
        } else {
            (n1, n2)
        }
    }

    #[inline]
    pub fn expected_length(&self) -> usize {
        self.list.len()
    }

    pub fn prepare(&mut self, ds: &DS) {
        self.list.clear();
        self.cursor = 0;
        if self.sub_set1.is_empty() || self.sub_set2.is_empty() {
            return;
        }

        let mut trees = [
            BoxTree::with_capacity(self.sub_set1.len()),
            BoxTree::with_capacity(self.sub_set2.len()),
        ];
        for (idx, subset) in [&self.sub_set1, &self.sub_set2].iter().enumerate() {
            for &ns in *subset {
                let si = ds.shape_info(ns);
                trees[idx].add_bnd(ns, si.bnd_box());
            }
            trees[idx].build();
        }

        let mut raw_pairs = Vec::new();
        BoxTree::select_pairs(&trees[0], &trees[1], false, &mut raw_pairs);

        let mut fence: HashSet<Pair> = HashSet::new();
        for (id1, id2) in raw_pairs {
            if id1 == id2 {
                continue;
            }
            let dspair = Pair::from_indices(id1.min(id2), id1.max(id2));
            if !fence.insert(dspair) {
                continue;
            }
            let si1 = ds.shape_info(id1);
            let si2 = ds.shape_info(id2);
            let it1 = Tools::type_to_integer_one(si1.shape_type());
            let it2 = Tools::type_to_integer_one(si2.shape_type());
            if (it1 < it2 && si1.has_sub_shape(id2)) || (it1 > it2 && si2.has_sub_shape(id1)) {
                continue;
            }
            self.list.push(dspair);
        }
    }
}
