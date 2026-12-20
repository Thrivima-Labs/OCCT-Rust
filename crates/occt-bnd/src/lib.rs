//! Port of OCCT 8.0.2 bounding volumes: Bnd (TKMath), BndLib / GeomBndLib (TKGeomBase) and BRepBndLib (TKTopAlgo).
//!
//! Boxes are plain `Copy` values; every computation keeps OCCT's operation order so that results (including the
//! enlargement by tolerances) are bit-identical with OCCT 8.0.2. See docs/occt-bnd.md.
// Kept as OCCT writes them: constants with OCCT's digits, index loops over parallel arrays, OCCT's argument lists.
#![allow(clippy::excessive_precision, clippy::needless_range_loop, clippy::too_many_arguments)]

pub mod util;
pub mod error;
pub mod bndlib;
pub mod geom_bnd_lib;
pub mod geom_bnd_lib2d;
pub mod geom_bnd_surface;
pub mod brep_bnd_lib;
pub mod bnd_box;
pub mod bnd_box2d;

pub use bnd_box::BndBox;
pub use error::{Error, Result};
pub use bnd_box2d::BndBox2d;
pub mod real;
pub mod bnd_b2;
pub mod bnd_b3;
pub mod bnd_sphere;
pub mod bnd_range;

pub use bnd_b2::{BndB2, BndB2d, BndB2f};
pub use bnd_b3::{BndB3, BndB3d, BndB3f};
pub use bnd_range::BndRange;
pub use bnd_sphere::BndSphere;
