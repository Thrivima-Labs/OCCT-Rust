//! occt-prim: OCCT 8.0.2 TKPrim in Rust: the primitive solids (BRepPrim, BRepPrimAPI) and the linear and rotational
//! sweeps (BRepSweep, Sweep) that extrude and revolve vertices, edges, wires, faces and shells.
//!
//! Every construction follows OCCT's operation order, so the shapes come out with the same sub-shapes in the same
//! order, the same sharing, orientations, locations, flags, tolerances, curves, pcurves and surfaces, bit for bit
//! (see docs/occt-prim.md and tests/).

pub mod error;
pub mod builder;
pub mod wedge;
pub mod one_axis;
pub mod sweep;
pub mod prism;
pub mod revol;
pub mod api;
pub mod ellipsoid;
pub mod slab;

pub use error::{Error, Result};
pub use ellipsoid::MakeEllipsoid;
pub use revol::MakeRevol;
pub use slab::MakeSlab;
