//! Port of `BOPTools_BoxTree.hxx`, `BOPTools_BoxSelector.hxx`, and `BOPTools_PairSelector.hxx`
//! (OCCT 8.0.2), using an AABB BVH tree matching `Bnd_Tools::Bnd2BVH` and exact overlap rules.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_bnd::BndBox;

/// Axis-aligned bounding box for BVH traversal (`BVH_Box<double, 3>`).
#[derive(Debug, Clone, Copy)]
pub struct BvhBox3 {
    pub cmin: [f64; 3],
    pub cmax: [f64; 3],
    pub is_valid: bool,
}

impl Default for BvhBox3 {
    fn default() -> Self {
        Self::invalid()
    }
}

impl BvhBox3 {
    #[inline]
    pub const fn invalid() -> Self {
        Self {
            cmin: [f64::MAX; 3],
            cmax: [-f64::MAX; 3],
            is_valid: false,
        }
    }

    #[inline]
    pub fn from_minmax(cmin: [f64; 3], cmax: [f64; 3]) -> Self {
        Self {
            cmin,
            cmax,
            is_valid: true,
        }
    }

    /// `Bnd_Tools::Bnd2BVH(const Bnd_Box&)`.
    #[inline]
    pub fn from_bnd(bx: &BndBox) -> Option<Self> {
        if bx.is_void() {
            return None;
        }
        let (x0, y0, z0, x1, y1, z1) = bx.get().ok()?;
        Some(Self::from_minmax([x0, y0, z0], [x1, y1, z1]))
    }

    #[inline]
    pub fn combine(&mut self, other: &Self) {
        if !other.is_valid {
            return;
        }
        if !self.is_valid {
            *self = *other;
            return;
        }
        for i in 0..3 {
            if other.cmin[i] < self.cmin[i] {
                self.cmin[i] = other.cmin[i];
            }
            if other.cmax[i] > self.cmax[i] {
                self.cmax[i] = other.cmax[i];
            }
        }
    }

    /// Exact match of `BVH_Box<double, 3>::IsOut`.
    #[inline]
    pub fn is_out_minmax(&self, omin: [f64; 3], omax: [f64; 3]) -> bool {
        if !self.is_valid {
            return true;
        }
        self.cmin[0] > omax[0]
            || self.cmax[0] < omin[0]
            || self.cmin[1] > omax[1]
            || self.cmax[1] < omin[1]
            || self.cmin[2] > omax[2]
            || self.cmax[2] < omin[2]
    }

    #[inline]
    pub fn is_out(&self, other: &Self) -> bool {
        if !self.is_valid || !other.is_valid {
            return true;
        }
        self.is_out_minmax(other.cmin, other.cmax)
    }

    /// Exact match of `BVH_Box<double, 3>::Contains(cmin, cmax, hasOverlap)`.
    #[inline]
    pub fn contains_minmax(&self, omin: [f64; 3], omax: [f64; 3]) -> (bool, bool) {
        if !self.is_valid {
            return (false, false);
        }
        let has_overlap = !self.is_out_minmax(omin, omax);
        if !has_overlap {
            return (false, false);
        }
        let is_inside = self.cmin[0] <= omin[0]
            && self.cmax[0] >= omax[0]
            && self.cmin[1] <= omin[1]
            && self.cmax[1] >= omax[1]
            && self.cmin[2] <= omin[2]
            && self.cmax[2] >= omax[2];
        (is_inside, true)
    }

    #[inline]
    fn center_axis(&self, axis: usize) -> f64 {
        0.5 * (self.cmin[axis] + self.cmax[axis])
    }
}

#[derive(Debug, Clone)]
struct BvhNode {
    cmin: [f64; 3],
    cmax: [f64; 3],
    /// For leaf: start index in `items` and count (`count > 0`).
    /// For internal: left child node index, right child is `right`, `count == 0`.
    first_or_left: usize,
    right: usize,
    count: usize,
}

#[derive(Debug, Clone, Copy)]
struct BoxItem {
    element: i32,
    bvh: BvhBox3,
}

/// Binary BVH tree storing `(element_id, BvhBox3)` entries (`BOPTools_BoxTree`).
#[derive(Debug, Clone, Default)]
pub struct BoxTree {
    items: Vec<BoxItem>,
    nodes: Vec<BvhNode>,
}

impl BoxTree {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_capacity(n: usize) -> Self {
        Self {
            items: Vec::with_capacity(n),
            nodes: Vec::new(),
        }
    }

    pub fn clear(&mut self) {
        self.items.clear();
        self.nodes.clear();
    }

    pub fn add(&mut self, element: i32, bvh: BvhBox3) {
        self.items.push(BoxItem { element, bvh });
    }

    pub fn add_bnd(&mut self, element: i32, bx: &BndBox) {
        if let Some(bvh) = BvhBox3::from_bnd(bx) {
            self.add(element, bvh);
        }
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    pub fn build(&mut self) {
        self.nodes.clear();
        if self.items.is_empty() {
            return;
        }
        let n = self.items.len();
        self.nodes.reserve(2 * n);
        self.build_range(0, n);
    }

    fn build_range(&mut self, start: usize, end: usize) -> usize {
        let mut bbox = BvhBox3::invalid();
        let mut cbox = BvhBox3::invalid();
        for it in &self.items[start..end] {
            bbox.combine(&it.bvh);
            let cx = it.bvh.center_axis(0);
            let cy = it.bvh.center_axis(1);
            let cz = it.bvh.center_axis(2);
            cbox.combine(&BvhBox3::from_minmax([cx, cy, cz], [cx, cy, cz]));
        }

        let count = end - start;
        let node_idx = self.nodes.len();
        self.nodes.push(BvhNode {
            cmin: bbox.cmin,
            cmax: bbox.cmax,
            first_or_left: start,
            right: 0,
            count,
        });

        if count <= 4 {
            return node_idx;
        }

        let ext = [
            cbox.cmax[0] - cbox.cmin[0],
            cbox.cmax[1] - cbox.cmin[1],
            cbox.cmax[2] - cbox.cmin[2],
        ];
        let axis = if ext[0] >= ext[1] && ext[0] >= ext[2] {
            0
        } else if ext[1] >= ext[2] {
            1
        } else {
            2
        };

        if ext[axis] <= 0.0 || !ext[axis].is_finite() {
            return node_idx;
        }

        let mid = (start + end) / 2;
        self.items[start..end].select_nth_unstable_by(mid - start, |a, b| {
            a.bvh
                .center_axis(axis)
                .partial_cmp(&b.bvh.center_axis(axis))
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        let left = self.build_range(start, mid);
        let right = self.build_range(mid, end);
        self.nodes[node_idx].first_or_left = left;
        self.nodes[node_idx].right = right;
        self.nodes[node_idx].count = 0;
        node_idx
    }

    /// Selects all element IDs whose boxes overlap `query_box` (`BOPTools_BoxSelector`).
    pub fn select_box(&self, query_box: &BvhBox3, out: &mut Vec<i32>) {
        if self.nodes.is_empty() || !query_box.is_valid {
            return;
        }
        let mut stack = Vec::with_capacity(64);
        stack.push((0usize, false));
        while let Some((node_idx, parent_inside)) = stack.pop() {
            let node = &self.nodes[node_idx];
            let is_inside = if parent_inside {
                true
            } else {
                let (ins, overlap) = query_box.contains_minmax(node.cmin, node.cmax);
                if !overlap {
                    continue;
                }
                ins
            };
            if node.count > 0 {
                let end = node.first_or_left + node.count;
                for it in &self.items[node.first_or_left..end] {
                    if is_inside || !query_box.is_out(&it.bvh) {
                        out.push(it.element);
                    }
                }
            } else {
                stack.push((node.right, is_inside));
                stack.push((node.first_or_left, is_inside));
            }
        }
    }

    /// Selects all overlapping pairs between `tree1` and `tree2` (`BOPTools_PairSelector`).
    pub fn select_pairs(tree1: &BoxTree, tree2: &BoxTree, same: bool, out: &mut Vec<(i32, i32)>) {
        if tree1.nodes.is_empty() || tree2.nodes.is_empty() {
            return;
        }
        let mut stack = Vec::with_capacity(64);
        stack.push((0usize, 0usize));
        while let Some((n1, n2)) = stack.pop() {
            let node1 = &tree1.nodes[n1];
            let node2 = &tree2.nodes[n2];
            if BvhBox3::from_minmax(node1.cmin, node1.cmax).is_out_minmax(node2.cmin, node2.cmax) {
                continue;
            }
            let leaf1 = node1.count > 0;
            let leaf2 = node2.count > 0;
            if leaf1 && leaf2 {
                let e1 = node1.first_or_left + node1.count;
                let e2 = node2.first_or_left + node2.count;
                for i1 in node1.first_or_left..e1 {
                    let it1 = &tree1.items[i1];
                    let j_start = if same && n1 == n2 {
                        i1 + 1
                    } else {
                        node2.first_or_left
                    };
                    for i2 in j_start..e2 {
                        if same && i1 >= i2 {
                            continue;
                        }
                        let it2 = &tree2.items[i2];
                        if !it1.bvh.is_out(&it2.bvh) {
                            if same {
                                if it1.element == it2.element {
                                    continue;
                                }
                                let (a, b) = if it1.element < it2.element {
                                    (it1.element, it2.element)
                                } else {
                                    (it2.element, it1.element)
                                };
                                out.push((a, b));
                            } else {
                                out.push((it1.element, it2.element));
                            }
                        }
                    }
                }
            } else if leaf1 {
                stack.push((n1, node2.right));
                stack.push((n1, node2.first_or_left));
            } else if leaf2 {
                stack.push((node1.right, n2));
                stack.push((node1.first_or_left, n2));
            } else if same && n1 == n2 {
                stack.push((node1.right, node2.right));
                stack.push((node1.first_or_left, node2.right));
                stack.push((node1.first_or_left, node2.first_or_left));
            } else {
                stack.push((node1.right, node2.right));
                stack.push((node1.right, node2.first_or_left));
                stack.push((node1.first_or_left, node2.right));
                stack.push((node1.first_or_left, node2.first_or_left));
            }
        }
        out.sort_unstable();
    }
}
