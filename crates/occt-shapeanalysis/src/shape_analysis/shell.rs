//! Port of `ShapeAnalysis_Shell.{hxx,cxx}`.

use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Compound, IndexedMapOfShape, Orientation, Shape, ShapeEnum};

/// `ShapeAnalysis_Shell`: checks oriented shells for bad (duplicate-orientation) and free edges.
#[derive(Clone, Default)]
pub struct ShapeAnalysisShell {
    shells: IndexedMapOfShape,
    bad: IndexedMapOfShape,
    free: IndexedMapOfShape,
    conex: bool,
}

fn check_edges(
    shape: &Shape,
    bads: &mut IndexedMapOfShape,
    dirs: &mut IndexedMapOfShape,
    revs: &mut IndexedMapOfShape,
    ints: &mut IndexedMapOfShape,
) -> bool {
    let mut res = false;
    if shape.shape_type() != ShapeEnum::Edge {
        let mut it = TIter::new(shape, true, true);
        while it.more() {
            if check_edges(it.value(), bads, dirs, revs, ints) {
                res = true;
            }
            it.next();
        }
    } else if let Ok(e) = shape.clone().try_into() {
        if bt::degenerated(&e) {
            return false;
        }
        let ori = shape.orientation();
        if ori == Orientation::Forward {
            if dirs.find_index(shape) == 0 {
                dirs.add(shape);
            } else {
                bads.add(shape);
                res = true;
            }
        }
        if ori == Orientation::Reversed {
            if revs.find_index(shape) == 0 {
                revs.add(shape);
            } else {
                bads.add(shape);
                res = true;
            }
        }
        if ori == Orientation::Internal && ints.find_index(shape) == 0 {
            ints.add(shape);
        }
    }
    res
}

impl ShapeAnalysisShell {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.shells.clear();
        self.bad.clear();
        self.free.clear();
        self.conex = false;
    }

    pub fn load_shells(&mut self, shape: &Shape) {
        if shape.is_null() {
            return;
        }
        if shape.shape_type() == ShapeEnum::Shell {
            self.shells.add(shape);
        } else {
            let mut exs = Explorer::find(shape, ShapeEnum::Shell);
            while exs.more() {
                self.shells.add(exs.current());
                exs.next();
            }
        }
    }

    pub fn check_oriented_shells(&mut self, shape: &Shape, also_free: bool, check_internal_edges: bool) -> bool {
        self.conex = false;
        if shape.is_null() {
            return false;
        }
        let mut res = false;
        let mut dirs = IndexedMapOfShape::new();
        let mut revs = IndexedMapOfShape::new();
        let mut ints = IndexedMapOfShape::new();
        let mut exs = Explorer::find(shape, ShapeEnum::Shell);
        while exs.more() {
            let sh = exs.current();
            if check_edges(sh, &mut self.bad, &mut dirs, &mut revs, &mut ints) {
                let prev = self.shells.extent();
                self.shells.add(sh);
                if self.shells.extent() > prev {
                    res = true;
                }
            }
            exs.next();
        }

        if !also_free {
            return res;
        }

        for i in 1..=dirs.extent() {
            let sh = dirs.find_key(i);
            if !self.bad.contains(sh) {
                if !revs.contains(sh) {
                    if check_internal_edges {
                        if !ints.contains(sh) {
                            self.free.add(sh);
                        } else {
                            self.conex = true;
                        }
                    } else {
                        self.free.add(sh);
                    }
                } else {
                    self.conex = true;
                }
            } else {
                self.conex = true;
            }
        }

        for i in 1..=revs.extent() {
            let sh = revs.find_key(i);
            if !self.bad.contains(sh) {
                if !dirs.contains(sh) {
                    if check_internal_edges {
                        if !ints.contains(sh) {
                            self.free.add(sh);
                        } else {
                            self.conex = true;
                        }
                    } else {
                        self.free.add(sh);
                    }
                } else {
                    self.conex = true;
                }
            } else {
                self.conex = true;
            }
        }

        res
    }

    pub fn is_loaded(&self, shape: &Shape) -> bool {
        if shape.is_null() {
            return false;
        }
        self.shells.contains(shape)
    }

    pub fn nb_loaded(&self) -> usize {
        self.shells.extent()
    }

    /// 1-based lookup.
    pub fn loaded(&self, num: usize) -> &Shape {
        self.shells.find_key(num)
    }

    pub fn has_bad_edges(&self) -> bool {
        self.bad.extent() > 0
    }

    pub fn bad_edges(&self) -> Compound {
        let b = Builder;
        let c = b.make_compound();
        for i in 1..=self.bad.extent() {
            let _ = b.add(c.as_shape(), self.bad.find_key(i));
        }
        c
    }

    pub fn bad_edges_list(&self) -> Vec<Shape> {
        (1..=self.bad.extent()).map(|i| self.bad.find_key(i).clone()).collect()
    }

    pub fn has_free_edges(&self) -> bool {
        self.free.extent() > 0
    }

    pub fn free_edges(&self) -> Compound {
        let b = Builder;
        let c = b.make_compound();
        for i in 1..=self.free.extent() {
            let _ = b.add(c.as_shape(), self.free.find_key(i));
        }
        c
    }

    pub fn free_edges_list(&self) -> Vec<Shape> {
        (1..=self.free.extent()).map(|i| self.free.find_key(i).clone()).collect()
    }

    pub fn has_connected_edges(&self) -> bool {
        self.conex
    }
}
