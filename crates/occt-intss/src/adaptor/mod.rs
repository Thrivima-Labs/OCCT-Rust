//! Ports of the Adaptor3d pieces the intersection algorithms use that no finished crate has:
//! Adaptor3d_HVertex, Adaptor3d_TopolTool and Adaptor3d_HSurfaceTool.
//!
//! The surface is occt-brepadaptor's `SurfaceAdaptor` (Adaptor3d_Surface); domain arcs are `HCurve2d`
//! (`Arc<Curve2dAdaptor>`, Handle(Adaptor2d_Curve2d)); identity comparisons use `Arc::ptr_eq`.

pub mod hsurface_tool;
pub mod hvertex;
mod int_tools_sampling;
pub mod topol_tool;

pub use hvertex::{HVertex, HVertexHandle};

/// Handle(Adaptor2d_Curve2d).
pub type HCurve2d = std::sync::Arc<occt_brepadaptor::Curve2dAdaptor>;
/// Adaptor3d_Surface (used through a reference where OCCT passes a handle).
pub type Surface = occt_brepadaptor::SurfaceAdaptor;
