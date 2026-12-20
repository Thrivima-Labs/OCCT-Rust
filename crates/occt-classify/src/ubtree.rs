//! NCollection_UBTree (unbalanced binary tree of bounding boxes), NCollection_UBTreeFiller (random insertion
//! order from std::mt19937 with its default seed) and math_BullardGenerator. The tree's shape decides the order in
//! which a selector meets the objects, which BRepClass3d's line selector keeps, so all three are faithful.

use occt_bnd::BndBox;

/// std::mt19937 (32-bit Mersenne Twister).
pub struct Mt19937 {
    mt: [u32; 624],
    idx: usize,
}

impl Mt19937 {
    pub fn new(seed: u32) -> Self {
        let mut mt = [0u32; 624];
        mt[0] = seed;
        for i in 1..624 {
            mt[i] = 1812433253u32.wrapping_mul(mt[i - 1] ^ (mt[i - 1] >> 30)).wrapping_add(i as u32);
        }
        Mt19937 { mt, idx: 624 }
    }
    pub fn next_u32(&mut self) -> u32 {
        if self.idx >= 624 {
            for i in 0..624 {
                let y = (self.mt[i] & 0x8000_0000) | (self.mt[(i + 1) % 624] & 0x7fff_ffff);
                let mut v = self.mt[(i + 397) % 624] ^ (y >> 1);
                if y & 1 != 0 {
                    v ^= 0x9908_b0df;
                }
                self.mt[i] = v;
            }
            self.idx = 0;
        }
        let mut y = self.mt[self.idx];
        self.idx += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }
}

/// math_BullardGenerator (xorshift-like 32-bit generator).
#[derive(Clone, Debug)]
pub struct BullardGenerator {
    hi: u32,
    lo: u32,
}

impl Default for BullardGenerator {
    fn default() -> Self {
        Self::new(1)
    }
}

impl BullardGenerator {
    pub fn new(seed: u32) -> Self {
        BullardGenerator { hi: seed, lo: seed ^ 0x4961_6E42 }
    }
    pub fn next_int(&mut self) -> u32 {
        self.hi = (self.hi >> 2).wrapping_add(self.hi << 2);
        self.hi = self.hi.wrapping_add(self.lo);
        self.lo = self.lo.wrapping_add(self.hi);
        self.hi
    }
    pub fn next_real(&mut self) -> f64 {
        self.next_int() as f64 / 0xFFFF_FFFFu32 as f64
    }
}

#[derive(Clone, Debug)]
struct Node {
    bnd: BndBox,
    obj: i32,
    children: Option<usize>,
}

/// NCollection_UBTree<int, Bnd_Box>
#[derive(Clone, Debug, Default)]
pub struct UBTree {
    nodes: Vec<Node>,
}

/// NCollection_UBTree::Selector
pub trait Selector {
    fn reject(&self, b: &BndBox) -> bool;
    fn accept(&mut self, obj: i32) -> crate::Result<bool>;
    fn stop(&self) -> bool;
}

impl UBTree {
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }
    pub fn clear(&mut self) {
        self.nodes.clear();
    }

    /// Add(Obj, Bnd)
    pub fn add(&mut self, obj: i32, bnd: &BndBox) {
        if self.nodes.is_empty() {
            self.nodes.push(Node { bnd: *bnd, obj, children: None });
            return;
        }
        let mut br = 0usize;
        let mut out_of_branch = self.nodes[br].bnd.is_out(bnd);
        loop {
            if out_of_branch || self.nodes[br].children.is_none() {
                let mut nb = *bnd;
                nb.add(&self.nodes[br].bnd);
                // Gemmate: child 0 takes this node's content, child 1 the new object.
                let c0 = Node { bnd: self.nodes[br].bnd, obj: self.nodes[br].obj, children: self.nodes[br].children };
                let c1 = Node { bnd: *bnd, obj, children: None };
                let k = self.nodes.len();
                self.nodes.push(c0);
                self.nodes.push(c1);
                let n = &mut self.nodes[br];
                n.children = Some(k);
                n.bnd = nb;
                n.obj = 0;
                break;
            }
            self.nodes[br].bnd.add(bnd);
            let k = self.nodes[br].children.expect("branch");
            let is_out = [self.nodes[k].bnd.is_out(bnd), self.nodes[k + 1].bnd.is_out(bnd)];
            let mut best = 0;
            if is_out[0] != is_out[1] {
                best = if is_out[0] { 1 } else { 0 };
            } else {
                let mut u0 = *bnd;
                u0.add(&self.nodes[k].bnd);
                let mut u1 = *bnd;
                u1.add(&self.nodes[k + 1].bnd);
                if u0.square_extent() > u1.square_extent() {
                    best = 1;
                }
            }
            out_of_branch = is_out[best];
            br = k + best;
        }
    }

    /// Select(Selector): the number of accepted objects.
    pub fn select<S: Selector>(&self, sel: &mut S) -> crate::Result<i32> {
        if self.nodes.is_empty() {
            return Ok(0);
        }
        let mut stack = vec![0usize];
        let mut n = 0;
        while let Some(i) = stack.pop() {
            let node = &self.nodes[i];
            if sel.reject(&node.bnd) {
                continue;
            }
            match node.children {
                None => {
                    if sel.accept(node.obj)? {
                        n += 1;
                    }
                    if sel.stop() {
                        break;
                    }
                }
                Some(k) => {
                    stack.push(k + 1);
                    stack.push(k);
                }
            }
        }
        Ok(n)
    }
}

/// NCollection_UBTreeFiller (full random)
pub struct UBTreeFiller {
    seq: Vec<(i32, BndBox)>,
    gen: Mt19937,
}

impl Default for UBTreeFiller {
    fn default() -> Self {
        UBTreeFiller { seq: Vec::new(), gen: Mt19937::new(5489) }
    }
}

impl UBTreeFiller {
    pub fn add(&mut self, obj: i32, b: BndBox) {
        self.seq.push((obj, b));
    }
    /// Fill(): adds the objects in random order.
    pub fn fill(&mut self, tree: &mut UBTree) -> usize {
        let n = self.seq.len();
        for i in (1..=n).rev() {
            let ind = (self.gen.next_u32() % i as u32) as usize;
            let (o, b) = self.seq[ind];
            tree.add(o, &b);
            self.seq[ind] = self.seq[i - 1];
        }
        self.seq.clear();
        n
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mt19937_reference_value() {
        // The C++ standard requires the 10000th output of a default-seeded mt19937 to be 4123659995.
        let mut g = Mt19937::new(5489);
        let mut v = 0;
        for _ in 0..10000 {
            v = g.next_u32();
        }
        assert_eq!(v, 4123659995);
    }
}
