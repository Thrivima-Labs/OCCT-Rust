//! Port of `BOPDS_Iterator.{hxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::collections::{BTreeSet, HashSet};

use occt_inttools::Context;
use occt_topo::ShapeEnum;

use crate::bopds::ds::DS;
use crate::bopds::pair::Pair;
use crate::bopds::tools::Tools;
use crate::boptools::box_tree::{BoxTree, BvhBox3};

/// Computes bounding-box-overlapping pairs of BRep sub-shapes between different arguments
/// (`BOPDS_Iterator`).
pub struct Iterator {
    lists: Vec<Vec<Pair>>,
    ext_lists: Vec<Vec<Pair>>,
    current_pairs: Vec<Pair>,
    cursor: usize,
    run_parallel: bool,
    use_ext: bool,
}

impl Default for Iterator {
    fn default() -> Self {
        Self::new()
    }
}

impl Iterator {
    pub const fn nb_ext_interfs() -> usize {
        4
    }

    pub fn new() -> Self {
        Self {
            lists: (0..DS::nb_interf_types()).map(|_| Vec::new()).collect(),
            ext_lists: (0..Self::nb_ext_interfs()).map(|_| Vec::new()).collect(),
            current_pairs: Vec::new(),
            cursor: 0,
            run_parallel: false,
            use_ext: false,
        }
    }

    #[inline]
    pub fn set_run_parallel(&mut self, flag: bool) {
        self.run_parallel = flag;
    }

    #[inline]
    pub fn run_parallel(&self) -> bool {
        self.run_parallel
    }

    #[inline]
    pub fn expected_length(&self) -> usize {
        self.current_pairs.len()
    }

    pub fn block_length(&self) -> usize {
        let nb = self.expected_length();
        if nb <= 1 {
            1
        } else {
            (0.5 * nb as f64) as usize
        }
    }

    /// Initializes iteration over interfering pairs of types `(t1, t2)`.
    pub fn initialize(&mut self, t1: ShapeEnum, t2: ShapeEnum) {
        self.current_pairs.clear();
        self.cursor = 0;
        let ix = Tools::type_to_integer(t1, t2);
        if ix >= 0 {
            let ixu = ix as usize;
            let pairs = if self.use_ext && ixu < Self::nb_ext_interfs() {
                &mut self.ext_lists[ixu]
            } else {
                &mut self.lists[ixu]
            };
            pairs.sort();
            self.current_pairs = pairs.clone();
        }
    }

    #[inline]
    pub fn more(&self) -> bool {
        self.cursor < self.current_pairs.len()
    }

    #[inline]
    pub fn next(&mut self) {
        self.cursor += 1;
    }

    /// Returns `(i1, i2)` ordered so that the higher-enum (lower-dim: vertex > edge > face) comes first,
    /// matching `BOPDS_Iterator::Value`.
    #[inline]
    pub fn value(&self, ds: &DS) -> (i32, i32) {
        let (n1, n2) = self.current_pairs[self.cursor].indices();
        let it1 = Tools::type_to_integer_one(ds.shape_info(n1).shape_type());
        let it2 = Tools::type_to_integer_one(ds.shape_info(n2).shape_type());
        if it1 < it2 {
            (n2, n1)
        } else {
            (n1, n2)
        }
    }

    /// Collects all pairs for `(t1, t2)` ordered as `value(ds)` returns them.
    pub fn collect_pairs(&mut self, ds: &DS, t1: ShapeEnum, t2: ShapeEnum) -> Vec<(i32, i32)> {
        self.initialize(t1, t2);
        let mut out = Vec::with_capacity(self.expected_length());
        while self.more() {
            out.push(self.value(ds));
            self.next();
        }
        out
    }

    /// Clears and computes bounding-box intersections between different arguments.
    pub fn prepare(
        &mut self,
        ds: &DS,
        _ctx: Option<&mut Context>,
        _check_obb: bool,
        _fuzzy_value: f64,
    ) {
        for list in &mut self.lists {
            list.clear();
        }
        self.current_pairs.clear();
        self.cursor = 0;
        self.use_ext = false;
        self.intersect(ds, _check_obb, _fuzzy_value);
    }

    fn intersect(&mut self, ds: &DS, _check_obb: bool, _fuzzy_value: f64) {
        let nb = ds.nb_source_shapes();
        let mut box_tree = BoxTree::with_capacity(nb);
        for i in 0..nb as i32 {
            let si = ds.shape_info(i);
            if !si.has_brep() {
                continue;
            }
            box_tree.add_bnd(i, si.bnd_box());
        }
        box_tree.build();

        let mut raw_pairs = Vec::new();
        BoxTree::select_pairs(&box_tree, &box_tree, true, &mut raw_pairs);

        let nb_pairs = raw_pairs.len();
        let mut i_pair = 0usize;
        let nb_r = ds.nb_ranges();

        for i_r in 0..nb_r {
            let range = ds.range(i_r);
            while i_pair < nb_pairs {
                let (id1, id2) = raw_pairs[i_pair];
                if !range.contains(id1) {
                    break;
                }
                i_pair += 1;
                if range.contains(id2) {
                    continue;
                }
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
                    self.lists[ix as usize].push(Pair::from_indices(id1.min(id2), id1.max(id2)));
                }
            }
        }
    }

    /// Updates the tree with increased boxes for `indices` and intersects them against the tree.
    pub fn intersect_ext(&mut self, ds: &DS, indices: &BTreeSet<i32>) {
        for list in &mut self.ext_lists {
            list.clear();
        }
        let nb = ds.nb_source_shapes();
        let mut box_tree = BoxTree::with_capacity(nb);
        let mut queries: Vec<(i32, BvhBox3)> = Vec::with_capacity(indices.len());

        for i in 0..nb as i32 {
            let si = ds.shape_info(i);
            if !si.is_interfering() || si.shape_type() == ShapeEnum::Solid {
                continue;
            }
            if indices.contains(&i) {
                let n_vsd = ds.get_same_domain_index(i);
                let si_sd = ds.shape_info(n_vsd);
                if let Some(bvh) = BvhBox3::from_bnd(si_sd.bnd_box()) {
                    box_tree.add(i, bvh);
                    queries.push((i, bvh));
                }
            } else {
                box_tree.add_bnd(i, si.bnd_box());
            }
        }

        box_tree.build();

        let mut fence: HashSet<Pair> = HashSet::new();
        let mut selected = Vec::new();
        for (i, qbox) in queries {
            selected.clear();
            box_tree.select_box(&qbox, &mut selected);
            if selected.is_empty() {
                continue;
            }
            let si = ds.shape_info(i);
            let rank_i = ds.rank(i);
            let ti = si.shape_type();
            let iti = Tools::type_to_integer_one(ti);
            for &j in &selected {
                let rank_j = ds.rank(j);
                if rank_i == rank_j {
                    continue;
                }
                let sj = ds.shape_info(j);
                let tj = sj.shape_type();
                let itj = Tools::type_to_integer_one(tj);
                if (iti < itj && si.has_sub_shape(j)) || (iti > itj && sj.has_sub_shape(i)) {
                    continue;
                }
                let pair = Pair::from_indices(i, j);
                if fence.insert(pair) {
                    let ix = Tools::type_to_integer(ti, tj);
                    if ix >= 0 && (ix as usize) < Self::nb_ext_interfs() {
                        self.ext_lists[ix as usize].push(pair);
                    }
                }
            }
        }

        self.use_ext = true;
    }

    pub(crate) fn lists_mut(&mut self) -> &mut [Vec<Pair>] {
        &mut self.lists
    }

    pub(crate) fn set_use_ext(&mut self, use_ext: bool) {
        self.use_ext = use_ext;
    }
}
