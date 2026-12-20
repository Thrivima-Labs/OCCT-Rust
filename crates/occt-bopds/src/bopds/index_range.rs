//! Port of `BOPDS_IndexRange.{hxx,lxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

/// Inclusive range of two DS shape indices.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct IndexRange {
    first: i32,
    last: i32,
}

impl IndexRange {
    #[inline]
    pub fn new() -> Self {
        Self { first: 0, last: 0 }
    }

    #[inline]
    pub fn from_indices(first: i32, last: i32) -> Self {
        Self { first, last }
    }

    #[inline]
    pub fn set_first(&mut self, first: i32) {
        self.first = first;
    }

    #[inline]
    pub fn set_last(&mut self, last: i32) {
        self.last = last;
    }

    #[inline]
    pub fn first(&self) -> i32 {
        self.first
    }

    #[inline]
    pub fn last(&self) -> i32 {
        self.last
    }

    #[inline]
    pub fn set_indices(&mut self, first: i32, last: i32) {
        self.first = first;
        self.last = last;
    }

    #[inline]
    pub fn indices(&self) -> (i32, i32) {
        (self.first, self.last)
    }

    #[inline]
    pub fn contains(&self, index: i32) -> bool {
        index >= self.first && index <= self.last
    }
}
