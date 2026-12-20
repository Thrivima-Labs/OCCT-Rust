//! BRepGProp_Domain (ModelingAlgorithms/TKTopAlgo/BRepGProp/BRepGProp_Domain.cxx/.lxx): the edges of a face
//! (explored on the face oriented FORWARD) that bound its integration domain.

use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Edge, Face};

/// BRepGProp_Domain. As in OCCT, `next` skips INTERNAL and EXTERNAL edges but `init` / `reinit` do not skip the
/// first one.
#[derive(Default)]
pub struct Domain {
    explorer: Option<Explorer>,
}

impl Domain {
    /// BRepGProp_Domain(F)
    pub fn new(f: &Face) -> Domain {
        let mut d = Domain::default();
        d.init_face(f);
        d
    }
    /// Init(F)
    pub fn init_face(&mut self, f: &Face) {
        let ff = f.oriented(Orientation::Forward);
        self.explorer = Some(Explorer::find(&ff, ShapeEnum::Edge));
    }
    /// Init(): ReInit of the explorer.
    pub fn init(&mut self) {
        if let Some(e) = &mut self.explorer {
            e.reinit();
        }
    }
    /// More()
    #[inline]
    pub fn more(&self) -> bool {
        self.explorer.as_ref().is_some_and(|e| e.more())
    }
    /// Value()
    pub fn value(&self) -> Edge {
        Edge::from_shape_unchecked(self.explorer.as_ref().expect("domain").current().clone())
    }
    /// Next()
    pub fn next(&mut self) {
        let Some(e) = &mut self.explorer else { return };
        e.next();
        while e.more() {
            let o = e.current().orientation();
            if o == Orientation::Forward || o == Orientation::Reversed {
                return;
            }
            e.next();
        }
    }
}
