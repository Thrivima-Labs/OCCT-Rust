//! NCollection_UBTree (unbalanced binary tree of bounding volumes) and NCollection_UBTreeFiller (Fisher-Yates
//! insertion order from std::mt19937 with its default seed 5489). The tree's shape decides the order in which a
//! selector meets the objects, which Extrema_GenExtPS's sphere selectors keep (ties go to the first one met), so
//! both are reproduced exactly. Generic over the bounding type (Bnd_Sphere here, Bnd_Box elsewhere).

/// The bounding-volume operations NCollection_UBTree needs.
pub trait UBBnd: Clone {
    fn is_out(&self, o: &Self) -> bool;
    fn add(&mut self, o: &Self);
    fn square_extent(&self) -> f64;
}

impl UBBnd for occt_bnd::BndSphere {
    fn is_out(&self, o: &Self) -> bool {
        occt_bnd::BndSphere::is_out(self, o)
    }
    fn add(&mut self, o: &Self) {
        occt_bnd::BndSphere::add(self, o)
    }
    fn square_extent(&self) -> f64 {
        occt_bnd::BndSphere::square_extent(self)
    }
}

impl UBBnd for occt_bnd::BndBox {
    fn is_out(&self, o: &Self) -> bool {
        occt_bnd::BndBox::is_out(self, o)
    }
    fn add(&mut self, o: &Self) {
        occt_bnd::BndBox::add(self, o)
    }
    fn square_extent(&self) -> f64 {
        occt_bnd::BndBox::square_extent(self)
    }
}

/// std::mt19937 (32-bit Mersenne Twister).
#[derive(Clone)]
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

#[derive(Clone, Debug)]
struct Node<B> {
    bnd: B,
    obj: i32,
    children: Option<usize>,
}

/// NCollection_UBTree<int, B>
#[derive(Clone, Debug)]
pub struct UBTree<B> {
    nodes: Vec<Node<B>>,
}

impl<B> Default for UBTree<B> {
    fn default() -> Self {
        UBTree { nodes: Vec::new() }
    }
}

/// NCollection_UBTree::Selector
pub trait Selector<B> {
    fn reject(&mut self, b: &B) -> bool;
    fn accept(&mut self, obj: i32) -> bool;
    fn stop(&self) -> bool {
        false
    }
}

impl<B: UBBnd> UBTree<B> {
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Add(Obj, Bnd)
    pub fn add(&mut self, obj: i32, bnd: &B) {
        if self.nodes.is_empty() {
            self.nodes.push(Node { bnd: bnd.clone(), obj, children: None });
            return;
        }
        let mut br = 0usize;
        let mut out_of_branch = self.nodes[br].bnd.is_out(bnd);
        loop {
            if out_of_branch || self.nodes[br].children.is_none() {
                let mut nb = bnd.clone();
                nb.add(&self.nodes[br].bnd);
                // Gemmate: child 0 takes this node's content, child 1 the new object.
                let c0 = Node { bnd: self.nodes[br].bnd.clone(), obj: self.nodes[br].obj, children: self.nodes[br].children };
                let c1 = Node { bnd: bnd.clone(), obj, children: None };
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
                let mut u0 = bnd.clone();
                u0.add(&self.nodes[k].bnd);
                let mut u1 = bnd.clone();
                u1.add(&self.nodes[k + 1].bnd);
                if u0.square_extent() > u1.square_extent() {
                    best = 1;
                }
            }
            out_of_branch = is_out[best];
            br = k + best;
        }
    }

    /// Select(Selector): the number of accepted objects (depth first, child 0 before child 1).
    pub fn select<S: Selector<B>>(&self, sel: &mut S) -> i32 {
        if self.nodes.is_empty() {
            return 0;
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
                    if sel.accept(node.obj) {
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
        n
    }
}

/// NCollection_UBTreeFiller (full random).
pub struct UBTreeFiller<B> {
    seq: Vec<(i32, B)>,
    gen: Mt19937,
}

impl<B: UBBnd> Default for UBTreeFiller<B> {
    fn default() -> Self {
        UBTreeFiller { seq: Vec::new(), gen: Mt19937::new(5489) }
    }
}

impl<B: UBBnd> UBTreeFiller<B> {
    pub fn add(&mut self, obj: i32, b: B) {
        self.seq.push((obj, b));
    }
    /// Fill(): adds the objects in Fisher-Yates random order.
    pub fn fill(&mut self, tree: &mut UBTree<B>) -> usize {
        let n = self.seq.len();
        for i in (1..=n).rev() {
            let ind = (self.gen.next_u32() % i as u32) as usize;
            let (o, b) = self.seq[ind].clone();
            tree.add(o, &b);
            self.seq[ind] = self.seq[i - 1].clone();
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
        let mut g = Mt19937::new(5489);
        let mut v = 0;
        for _ in 0..10000 {
            v = g.next_u32();
        }
        assert_eq!(v, 4123659995);
    }
}
