//! Port of `ShapeExtend_WireData.{hxx,cxx}`.

use std::collections::HashSet;

use occt_brepadaptor::WireExplorer;
use occt_brepbuilder::MakeWire;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::topods::{Edge, Face, Iterator as TIter, Shape, Wire};
use occt_topo::{Builder, IndexedMapOfShape, Orientation, ShapeEnum};

/// `ShapeExtend_WireData`: ordered list of edges representing a wire, with seam detection and
/// non-manifold edge handling.
///
/// Indices follow OCCT's 1-based convention (`1..=nb_edges()`). Negative indices passed to
/// [`WireData::edge`] return the corresponding edge reversed.
#[derive(Clone, Debug)]
pub struct WireData {
    edges: Vec<Shape>,
    nonmanifold_edges: Vec<Shape>,
    seam_f: i32,
    seam_r: i32,
    seams: Vec<i32>,
    seams_cache: HashSet<i32>,
    manifold_mode: bool,
}

impl Default for WireData {
    fn default() -> Self {
        Self::new()
    }
}

impl WireData {
    pub fn new() -> Self {
        Self {
            edges: Vec::new(),
            nonmanifold_edges: Vec::new(),
            seam_f: -1,
            seam_r: -1,
            seams: Vec::new(),
            seams_cache: HashSet::new(),
            manifold_mode: true,
        }
    }

    pub fn from_wire(wire: &Wire, chained: bool, the_manifold: bool) -> (Self, bool) {
        let mut wd = Self::new();
        let ok = wd.init_wire(wire, chained, the_manifold);
        (wd, ok)
    }

    pub fn clear(&mut self) {
        self.edges.clear();
        self.nonmanifold_edges.clear();
        self.seam_f = -1;
        self.seam_r = -1;
        self.seams.clear();
        self.seams_cache.clear();
        self.manifold_mode = true;
    }

    pub fn init_from(&mut self, other: &WireData) {
        self.clear();
        let nb = other.nb_edges();
        for i in 1..=nb {
            self.add_edge(&other.edge(i), 0);
        }
        let nb_nm = other.nb_non_manifold_edges();
        for i in 1..=nb_nm {
            self.add_edge(&other.nonmanifold_edge(i), 0);
        }
        self.manifold_mode = other.manifold_mode;
    }

    pub fn init_wire(&mut self, wire: &Wire, chained: bool, the_manifold: bool) -> bool {
        self.clear();
        self.manifold_mode = the_manifold;
        let mut ok = true;
        let mut v_last = Shape::default();
        let mut it = TIter::new(wire.as_shape(), true, true);
        while it.more() {
            let e = it.value().clone();
            it.next();
            let ori = e.orientation();
            if ori != Orientation::Reversed && ori != Orientation::Forward {
                self.nonmanifold_edges.push(e);
                continue;
            }
            let mut v1 = Shape::default();
            let mut v2 = Shape::default();
            let mut itv = TIter::new(&e, true, true);
            while itv.more() {
                let v = itv.value().clone();
                itv.next();
                if v.orientation() == Orientation::Forward {
                    v1 = v;
                } else if v.orientation() == Orientation::Reversed {
                    v2 = v;
                }
            }
            if !v_last.is_null() && !v_last.is_same(&v1) && the_manifold {
                ok = false;
                if !chained {
                    break;
                }
            }
            v_last = v2;
            if wire.as_shape().orientation() == Orientation::Reversed {
                self.edges.insert(0, e);
            } else {
                self.edges.push(e);
            }
        }

        if !self.manifold_mode {
            let nm: Vec<Shape> = std::mem::take(&mut self.nonmanifold_edges);
            self.edges.extend(nm);
        }
        if ok || chained {
            return ok;
        }

        self.clear();
        let mut we = match WireExplorer::new(wire) {
            Ok(w) => w,
            Err(_) => return ok,
        };
        while we.more() {
            self.edges.push(we.current().as_shape().clone());
            let _ = we.next();
        }
        ok
    }

    pub fn compute_seams(&mut self, enforce: bool) {
        if self.seam_f >= 0 && !enforce {
            return;
        }
        self.seams.clear();
        self.seam_f = 0;
        self.seam_r = 0;
        let nb = self.edges.len();
        let mut me = IndexedMapOfShape::new();
        let mut se = vec![0i32; nb + 1];

        for i in 1..=nb {
            let s = &self.edges[i - 1];
            if s.orientation() == Orientation::Reversed {
                let num = me.add(s);
                se[num] = i as i32;
            }
        }

        for i in 1..=nb {
            let s = &self.edges[i - 1];
            if s.orientation() == Orientation::Reversed {
                continue;
            }
            let num = me.find_index(s);
            if num == 0 {
                continue;
            }
            if self.seam_f == 0 {
                self.seam_f = i as i32;
                self.seam_r = se[num];
            } else {
                self.seams.push(i as i32);
                self.seams.push(se[num]);
            }
        }

        self.seams_cache.clear();
        for &idx in &self.seams {
            self.seams_cache.insert(idx);
        }
    }

    pub fn set_last(&mut self, num: i32) {
        if num == 0 {
            return;
        }
        let nb = self.edges.len() as i32;
        for _ in (num + 1..=nb).rev() {
            if let Some(edge) = self.edges.pop() {
                self.edges.insert(0, edge);
            }
        }
        self.seam_f = -1;
    }

    pub fn set_degenerated_last(&mut self) {
        let nb = self.nb_edges();
        for i in 1..=nb {
            let e = self.edge(i);
            if bt::degenerated(&e) {
                self.set_last(i);
                return;
            }
        }
    }

    pub fn add_edge(&mut self, edge: &Edge, atnum: i32) {
        let s = edge.as_shape();
        if s.orientation() != Orientation::Reversed
            && s.orientation() != Orientation::Forward
            && self.manifold_mode
        {
            self.nonmanifold_edges.push(s.clone());
            return;
        }
        if s.is_null() {
            return;
        }
        if atnum == 0 {
            self.edges.push(s.clone());
        } else {
            self.edges.insert((atnum - 1) as usize, s.clone());
        }
        self.seam_f = -1;
    }

    pub fn add_wire(&mut self, wire: &Wire, atnum: i32) {
        if wire.as_shape().is_null() {
            return;
        }
        let mut n = atnum;
        let mut nm_edges = Vec::new();
        let mut it = TIter::new(wire.as_shape(), true, true);
        while it.more() {
            let edge = it.value().clone();
            it.next();
            let ori = edge.orientation();
            if ori != Orientation::Reversed && ori != Orientation::Forward {
                if self.manifold_mode {
                    self.nonmanifold_edges.push(edge);
                } else {
                    nm_edges.push(edge);
                }
                continue;
            }
            if n == 0 {
                self.edges.push(edge);
            } else {
                self.edges.insert((n - 1) as usize, edge);
                n += 1;
            }
        }
        self.edges.extend(nm_edges);
        self.seam_f = -1;
    }

    pub fn add_wire_data(&mut self, wire: &WireData, atnum: i32) {
        let mut nm_edges = Vec::new();
        let mut n = atnum;
        for i in 1..=wire.nb_edges() {
            let ae = wire.edge(i);
            let ori = ae.as_shape().orientation();
            if ori == Orientation::Internal || ori == Orientation::External {
                nm_edges.push(ae.as_shape().clone());
                continue;
            }
            if n == 0 {
                self.edges.push(ae.as_shape().clone());
            } else {
                self.edges.insert((n - 1) as usize, ae.as_shape().clone());
                n += 1;
            }
        }
        self.edges.extend(nm_edges);
        for i in 1..=wire.nb_non_manifold_edges() {
            if self.manifold_mode {
                self.nonmanifold_edges.push(wire.nonmanifold_edge(i).as_shape().clone());
            } else {
                // Faithful OCCT quirk (ShapeExtend_WireData.cxx:373/377): calls Edge(i) instead of NonmanifoldEdge(i).
                let ae = wire.edge(i);
                if n == 0 {
                    self.edges.push(ae.as_shape().clone());
                } else {
                    self.edges.insert((n - 1) as usize, ae.as_shape().clone());
                    n += 1;
                }
            }
        }
        self.seam_f = -1;
    }

    pub fn add_shape(&mut self, shape: &Shape, atnum: i32) {
        match shape.shape_type() {
            ShapeEnum::Edge => {
                if let Ok(e) = Edge::try_from(shape.clone()) {
                    self.add_edge(&e, atnum);
                }
            }
            ShapeEnum::Wire => {
                if let Ok(w) = Wire::try_from(shape.clone()) {
                    self.add_wire(&w, atnum);
                }
            }
            _ => {}
        }
    }

    pub fn add_oriented_edge(&mut self, edge: &Edge, mode: i32) {
        if edge.as_shape().is_null() || mode < 0 {
            return;
        }
        let mut e = edge.clone();
        if mode == 1 || mode == 3 {
            e.reverse();
        }
        self.add_edge(&e, mode / 2);
    }

    pub fn add_oriented_wire(&mut self, wire: &Wire, mode: i32) {
        if wire.as_shape().is_null() || mode < 0 {
            return;
        }
        let mut w = wire.clone();
        if mode == 1 || mode == 3 {
            w.reverse();
        }
        self.add_wire(&w, mode / 2);
    }

    pub fn add_oriented_shape(&mut self, shape: &Shape, mode: i32) {
        match shape.shape_type() {
            ShapeEnum::Edge => {
                if let Ok(e) = Edge::try_from(shape.clone()) {
                    self.add_oriented_edge(&e, mode);
                }
            }
            ShapeEnum::Wire => {
                if let Ok(w) = Wire::try_from(shape.clone()) {
                    self.add_oriented_wire(&w, mode);
                }
            }
            _ => {}
        }
    }

    pub fn remove(&mut self, num: i32) {
        let idx = if num > 0 { num } else { self.nb_edges() };
        self.edges.remove((idx - 1) as usize);
        self.seam_f = -1;
    }

    pub fn set(&mut self, edge: &Edge, num: i32) {
        let s = edge.as_shape();
        if s.orientation() != Orientation::Reversed
            && s.orientation() != Orientation::Forward
            && self.manifold_mode
        {
            if (num as usize) <= self.nonmanifold_edges.len() {
                self.nonmanifold_edges[(num - 1) as usize] = s.clone();
            } else {
                self.nonmanifold_edges.push(s.clone());
            }
        } else {
            let idx = if num > 0 { num } else { self.nb_edges() };
            self.edges[(idx - 1) as usize] = s.clone();
        }
        self.seam_f = -1;
    }

    pub fn reverse(&mut self) {
        let nb = self.edges.len();
        for i in 0..nb / 2 {
            let j = nb - 1 - i;
            self.edges[i].reverse();
            self.edges[j].reverse();
            self.edges.swap(i, j);
        }
        if nb % 2 == 1 {
            self.edges[nb / 2].reverse();
        }
        self.seam_f = -1;
    }

    pub fn reverse_on_face(&mut self, face: &Face) {
        self.reverse();
        if face.as_shape().is_null() {
            return;
        }
        self.compute_seams(true);
        if self.seam_f > 0 {
            let s = self.edges[(self.seam_f - 1) as usize].clone();
            swap_seam(&s, face);
        }
        if self.seam_r > 0 {
            let s = self.edges[(self.seam_r - 1) as usize].clone();
            swap_seam(&s, face);
        }
        let seams = self.seams.clone();
        for idx in seams {
            let s = self.edges[(idx - 1) as usize].clone();
            swap_seam(&s, face);
        }
        self.seam_f = -1;
    }

    #[inline]
    pub fn nb_edges(&self) -> i32 {
        self.edges.len() as i32
    }

    pub fn edge(&self, num: i32) -> Edge {
        if num < 0 {
            let mut e = self.edge(-num);
            e.reverse();
            return e;
        }
        self.edges[(num - 1) as usize].clone().try_into().expect("WireData contains edges")
    }

    #[inline]
    pub fn nb_non_manifold_edges(&self) -> i32 {
        self.nonmanifold_edges.len() as i32
    }

    pub fn nonmanifold_edge(&self, num: i32) -> Edge {
        if num < 0 {
            return Edge::default();
        }
        self.nonmanifold_edges[(num - 1) as usize]
            .clone()
            .try_into()
            .expect("WireData nonmanifold contains edges")
    }

    pub fn index(&mut self, edge: &Edge) -> i32 {
        let nb = self.nb_edges();
        for i in 1..=nb {
            let ei = self.edge(i);
            if ei.as_shape().is_same(edge.as_shape())
                && (ei.as_shape().orientation() == edge.as_shape().orientation() || !self.is_seam(i))
            {
                return i;
            }
        }
        0
    }

    pub fn is_seam(&mut self, num: i32) -> bool {
        if self.seam_f < 0 {
            self.compute_seams(false);
        }
        if self.seam_f == 0 {
            return false;
        }
        if num == self.seam_f || num == self.seam_r {
            return true;
        }
        self.seams_cache.contains(&num)
    }

    pub fn wire(&self) -> Wire {
        let b = Builder;
        let w = b.make_wire();
        let mut is_manifold = true;
        let nb = self.nb_edges();
        for i in 1..=nb {
            let ae = self.edge(i);
            let ori = ae.as_shape().orientation();
            if ori != Orientation::Forward && ori != Orientation::Reversed {
                is_manifold = false;
            }
            let _ = b.add(w.as_shape(), ae.as_shape());
        }
        if is_manifold {
            let (vf, vl) = top_exp::wire_vertices(&w);
            if !vf.as_shape().is_null() && !vl.as_shape().is_null() && vf.as_shape().is_same(vl.as_shape()) {
                let w2 = w.clone();
                w2.set_closed(true);
                if self.manifold_mode {
                    for i in 1..=self.nb_non_manifold_edges() {
                        let _ = b.add(w2.as_shape(), self.nonmanifold_edge(i).as_shape());
                    }
                }
                return w2;
            }
        }
        if self.manifold_mode {
            for i in 1..=self.nb_non_manifold_edges() {
                let _ = b.add(w.as_shape(), self.nonmanifold_edge(i).as_shape());
            }
        }
        w
    }

    pub fn wire_api_make(&self) -> Wire {
        let mut mw = MakeWire::new();
        for i in 1..=self.nb_edges() {
            let _ = mw.add_edge(&self.edge(i));
        }
        if self.manifold_mode {
            for i in 1..=self.nb_non_manifold_edges() {
                let _ = mw.add_edge(&self.nonmanifold_edge(i));
            }
        }
        mw.wire().cloned().unwrap_or_default()
    }

    pub fn nonmanifold_edges(&self) -> &[Shape] {
        &self.nonmanifold_edges
    }

    pub fn manifold_mode(&self) -> bool {
        self.manifold_mode
    }

    pub fn set_manifold_mode(&mut self, mode: bool) {
        self.manifold_mode = mode;
    }
}

fn swap_seam(s: &Shape, f: &Face) {
    let Ok(mut e) = Edge::try_from(s.clone()) else { return };
    if e.as_shape().is_null() || f.as_shape().is_null() {
        return;
    }
    if e.as_shape().orientation() == Orientation::Reversed {
        return;
    }
    let mut the_face = f.clone();
    the_face.set_orientation(Orientation::Forward);

    let (c2df, uff, ulf) = match bt::curve_on_surface(&e, &the_face) {
        (Some(c), f1, l1, _) => (c, f1, l1),
        (None, _, _, _) => return,
    };
    e.set_orientation(Orientation::Reversed);
    let c2dr = match bt::curve_on_surface(&e, &the_face) {
        (Some(c), _, _, _) => c,
        (None, _, _, _) => return,
    };
    e.set_orientation(Orientation::Forward);
    let b = Builder;
    let _ = b.update_edge_pcurves_face(&e, Some(c2dr), Some(c2df), &the_face, 0.0);
    let _ = b.range_face(&e, &the_face, uff, ulf);
}
