//! Port of `BOPDS_Pave.{hxx,lxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::cmp::Ordering;
use std::hash::{Hash, Hasher};

/// Vertex index and parameter on an edge (`BOPDS_Pave`).
#[derive(Debug, Clone, Copy)]
pub struct Pave {
    index: i32,
    parameter: f64,
}

impl Default for Pave {
    fn default() -> Self {
        Self::new()
    }
}

impl Pave {
    #[inline]
    pub fn new() -> Self {
        Self {
            index: -1,
            parameter: 99.0,
        }
    }

    #[inline]
    pub fn from(index: i32, parameter: f64) -> Self {
        Self { index, parameter }
    }

    #[inline]
    pub fn set_index(&mut self, index: i32) {
        self.index = index;
    }

    #[inline]
    pub fn index(&self) -> i32 {
        self.index
    }

    #[inline]
    pub fn set_parameter(&mut self, parameter: f64) {
        self.parameter = parameter;
    }

    #[inline]
    pub fn parameter(&self) -> f64 {
        self.parameter
    }

    #[inline]
    pub fn contents(&self) -> (i32, f64) {
        (self.index, self.parameter)
    }

    /// Faithful to `BOPDS_Pave::IsLess`: compares parameter only.
    #[inline]
    pub fn is_less(&self, other: &Self) -> bool {
        self.parameter < other.parameter
    }

    /// Faithful to `BOPDS_Pave::IsEqual`: compares both index and parameter.
    #[inline]
    pub fn is_equal(&self, other: &Self) -> bool {
        self.index == other.index && self.parameter == other.parameter
    }
}

impl PartialEq for Pave {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.is_equal(other)
    }
}

impl Eq for Pave {}

impl Hash for Pave {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.index.hash(state);
        // Match IEEE-754 equality semantics where -0.0 == +0.0.
        let bits = if self.parameter == 0.0 {
            0.0_f64.to_bits()
        } else {
            self.parameter.to_bits()
        };
        bits.hash(state);
    }
}

impl PartialOrd for Pave {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        self.parameter.partial_cmp(&other.parameter)
    }
}
