//! occt-feat: OCCT 8.0.2 TKFeat in Rust: BRepFeat_MakePrism (a prism feature by a length, up to a face, from a face
//! to a face, through all, to the end), BRepFeat_MakeRevol (the same with a revolution), the BRepFeat_Form
//! reconstruction they end with, and the LocOpe pieces they
//! use. The partial Boolean (BRepFeat_Builder) is `occt_bop::bopalgo::FeatBuilder`. See docs/occt-feat.md.

pub mod brepfeat;
pub mod error;
pub mod form;
pub mod locope;
pub mod make_prism;
pub mod make_revol;
pub mod pipe;

pub use error::{Error, Result};
pub use form::{Form, PerfSelection, StatusError};
pub use make_prism::MakePrism;
pub use make_revol::MakeRevol;
pub use pipe::MakePipe;
