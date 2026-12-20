//! Port of `BOPDS_Pair.hxx` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::cmp::Ordering;
use std::hash::{Hash, Hasher};

/// Unordered pair of indices of interfering shapes.
#[derive(Debug, Clone, Copy)]
pub struct Pair {
    index1: i32,
    index2: i32,
}

impl Default for Pair {
    fn default() -> Self {
        Self::new()
    }
}

impl Pair {
    #[inline]
    pub fn new() -> Self {
        Self {
            index1: -1,
            index2: -1,
        }
    }

    #[inline]
    pub fn from_indices(index1: i32, index2: i32) -> Self {
        Self { index1, index2 }
    }

    #[inline]
    pub fn set_indices(&mut self, index1: i32, index2: i32) {
        self.index1 = index1;
        self.index2 = index2;
    }

    #[inline]
    pub fn indices(&self) -> (i32, i32) {
        (self.index1, self.index2)
    }

    #[inline]
    pub fn is_equal(&self, other: &Self) -> bool {
        (self.index1 == other.index1 && self.index2 == other.index2)
            || (self.index1 == other.index2 && self.index2 == other.index1)
    }
}

impl PartialEq for Pair {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.is_equal(other)
    }
}

impl Eq for Pair {}

impl Hash for Pair {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        let (a, b) = if self.index1 > self.index2 {
            (self.index2, self.index1)
        } else {
            (self.index1, self.index2)
        };
        a.hash(state);
        b.hash(state);
    }
}

impl PartialOrd for Pair {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Faithful to `BOPDS_Pair::operator<` (compares ordered `(myIndex1, myIndex2)`).
impl Ord for Pair {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        if self.index1 != other.index1 {
            self.index1.cmp(&other.index1)
        } else {
            self.index2.cmp(&other.index2)
        }
    }
}
