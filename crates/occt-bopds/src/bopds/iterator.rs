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
        let nb_r = ds.nb_ranges();
        if nb_r < 2 {
            return;
        }

        // Collect (shape_index, BvhBox3) per argument range along with each range's union bbox.
        let mut range_items: Vec<Vec<(i32, BvhBox3)>> = Vec::with_capacity(nb_r);
        let mut range_boxes: Vec<BvhBox3> = Vec::with_capacity(nb_r);
        for i_r in 0..nb_r {
            let range = ds.range(i_r);
            let first = range.first();
            let last = range.last();
            let cap = (last - first + 1).max(0) as usize;
            let mut items = Vec::with_capacity(cap);
            let mut rbox = BvhBox3::invalid();
            for i in first..=last {
                let si = ds.shape_info(i);
                if !si.has_brep() {
                    continue;
                }
                if let Some(bvh) = BvhBox3::from_bnd(si.bnd_box()) {
                    rbox.combine(&bvh);
                    items.push((i, bvh));
                }
            }
            range_items.push(items);
            range_boxes.push(rbox);
        }

        // Coarse argument-level BVH filter: only inspect range pairs (r1 < r2) whose union boxes overlap.
        let mut arg_pairs: Vec<(i32, i32)> = Vec::new();
        if nb_r == 2 {
            if !range_boxes[0].is_out(&range_boxes[1]) {
                arg_pairs.push((0, 1));
            }
        } else {
            let mut arg_tree = BoxTree::with_capacity(nb_r);
            for (r, rbox) in range_boxes.iter().enumerate() {
                if rbox.is_valid {
                    arg_tree.add(r as i32, *rbox);
                }
            }
            arg_tree.build();
            BoxTree::select_pairs(&arg_tree, &arg_tree, true, &mut arg_pairs);
        }

        if arg_pairs.is_empty() {
            return;
        }

        // Lazily build per-range sub-shape BVH trees only when queried or paired against large ranges.
        let mut trees: Vec<Option<BoxTree>> = (0..nb_r).map(|_| None).collect();
        let build_tree = |r: usize,
                          trees: &mut [Option<BoxTree>],
                          range_items: &[Vec<(i32, BvhBox3)>]| {
            if trees[r].is_none() {
                let items = &range_items[r];
                let mut tree = BoxTree::with_capacity(items.len());
                for &(id, bvh) in items {
                    tree.add(id, bvh);
                }
                tree.build();
                trees[r] = Some(tree);
            }
        };

        let mut raw_pairs: Vec<(i32, i32)> = Vec::new();
        let mut selected: Vec<i32> = Vec::new();

        for (r1_i, r2_i) in arg_pairs {
            let r1 = r1_i as usize;
            let r2 = r2_i as usize;
            let n1 = range_items[r1].len();
            let n2 = range_items[r2].len();
            if n1 == 0 || n2 == 0 {
                continue;
            }

            raw_pairs.clear();
            const DIRECT_THRESHOLD: usize = 16;
            if n1 <= DIRECT_THRESHOLD && n2 <= DIRECT_THRESHOLD {
                for &(id1, b1) in &range_items[r1] {
                    for &(id2, b2) in &range_items[r2] {
                        if !b1.is_out(&b2) {
                            raw_pairs.push((id1, id2));
                        }
                    }
                }
            } else if n2 <= DIRECT_THRESHOLD && n1 > n2 {
                build_tree(r1, &mut trees, &range_items);
                let t1 = trees[r1].as_ref().unwrap();
                for &(id2, b2) in &range_items[r2] {
                    selected.clear();
                    t1.select_box(&b2, &mut selected);
                    for &id1 in &selected {
                        raw_pairs.push((id1, id2));
                    }
                }
            } else if n1 <= DIRECT_THRESHOLD && n2 > n1 {
                build_tree(r2, &mut trees, &range_items);
                let t2 = trees[r2].as_ref().unwrap();
                for &(id1, b1) in &range_items[r1] {
                    selected.clear();
                    t2.select_box(&b1, &mut selected);
                    for &id2 in &selected {
                        raw_pairs.push((id1, id2));
                    }
                }
            } else {
                build_tree(r1, &mut trees, &range_items);
                build_tree(r2, &mut trees, &range_items);
                let t1 = trees[r1].as_ref().unwrap();
                let t2 = trees[r2].as_ref().unwrap();
                BoxTree::select_pairs(t1, t2, false, &mut raw_pairs);
            }

            for &(id1, id2) in &raw_pairs {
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
