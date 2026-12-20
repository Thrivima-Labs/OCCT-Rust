// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Pure-Rust CAD file I/O (STEP AP214/AP242 and STL) for occt-rs.

//! Pure-Rust CAD file I/O for `occt-topo::Shape`:
//! - **STL** (binary and ASCII) reading, B-Rep sewing (`stl_to_shape`), and tessellated writing
//! - **STEP** (ISO 10303-21 AP214/AP242) reading (`read_step`) and writing (`write_step`)

pub mod error;
pub mod step_read;
pub mod step_write;
pub mod stl;

pub use error::{IoError, Result};
pub use step_read::{read_step, StepImport};
pub use step_write::write_step;
pub use stl::{read_stl, stl_to_shape, write_stl_ascii, write_stl_binary, StlMesh, StlTriangle};
