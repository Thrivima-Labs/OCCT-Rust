//! Port of `BOPDS_Tools.{hxx,lxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_topo::ShapeEnum;

/// Auxiliary static functions of the package `BOPDS`.
pub struct Tools;

impl Tools {
    /// Returns true if the type corresponds to a shape having boundary representation.
    #[inline]
    pub fn has_brep(t: ShapeEnum) -> bool {
        matches!(t, ShapeEnum::Vertex | ShapeEnum::Edge | ShapeEnum::Face)
    }

    /// Returns true if the type can participate in an interference.
    #[inline]
    pub fn is_interfering(t: ShapeEnum) -> bool {
        Self::has_brep(t) || t == ShapeEnum::Solid
    }

    /// Converts a single shape type to an integer code.
    #[inline]
    pub fn type_to_integer_one(t: ShapeEnum) -> i32 {
        match t {
            ShapeEnum::Compound => 0,
            ShapeEnum::CompSolid => 1,
            ShapeEnum::Solid => 2,
            ShapeEnum::Shell => 3,
            ShapeEnum::Face => 4,
            ShapeEnum::Wire => 5,
            ShapeEnum::Edge => 6,
            ShapeEnum::Vertex => 7,
            ShapeEnum::Shape => 8,
        }
    }

    /// Converts a combination of two shape types to an interference-type index (`0..=9`, or `-1`).
    #[inline]
    pub fn type_to_integer(t1: ShapeEnum, t2: ShapeEnum) -> i32 {
        let it1 = Self::type_to_integer_one(t1);
        let it2 = Self::type_to_integer_one(t2);
        let ix = it2 * 10 + it1;
        match ix {
            77 => 0,       // VV
            76 | 67 => 1,  // VE
            66 => 2,       // EE
            74 | 47 => 3,  // VF
            64 | 46 => 4,  // EF
            44 => 5,       // FF
            72 | 27 => 6,  // VZ
            62 | 26 => 7,  // EZ
            42 | 24 => 8,  // FZ
            22 => 9,       // ZZ
            _ => -1,
        }
    }
}
