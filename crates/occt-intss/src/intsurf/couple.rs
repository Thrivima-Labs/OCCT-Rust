//! Port of IntSurf_Couple.hxx/.lxx: a pair of integers.

/// IntSurf_Couple.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Couple {
    first: i32,
    second: i32,
}

impl Couple {
    pub fn new(index1: i32, index2: i32) -> Couple {
        Couple { first: index1, second: index2 }
    }
    pub fn first(&self) -> i32 {
        self.first
    }
    pub fn second(&self) -> i32 {
        self.second
    }
}
