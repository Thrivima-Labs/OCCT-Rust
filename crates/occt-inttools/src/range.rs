//! Port of `IntTools_Range.{hxx,cxx}` (OCCT 8.0.2).

/// Describes a 1D parameter range `[first, last]`.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Range {
    my_first: f64,
    my_last: f64,
}

impl Range {
    #[inline]
    pub fn empty() -> Self {
        Self { my_first: 0.0, my_last: 0.0 }
    }

    #[inline]
    pub fn new(first: f64, last: f64) -> Self {
        Self { my_first: first, my_last: last }
    }

    #[inline]
    pub fn set_first(&mut self, first: f64) {
        self.my_first = first;
    }

    #[inline]
    pub fn set_last(&mut self, last: f64) {
        self.my_last = last;
    }

    #[inline]
    pub fn first(&self) -> f64 {
        self.my_first
    }

    #[inline]
    pub fn last(&self) -> f64 {
        self.my_last
    }

    #[inline]
    pub fn range(&self) -> (f64, f64) {
        (self.my_first, self.my_last)
    }
}
