//! occt-classify: a port of OCCT 8.0.2 point classification.
//!
//! - 2D point in face: BRepClass_FaceClassifier, BRepClass_FClassifier, BRepClass_FaceExplorer, BRepClass_Edge,
//!   BRepClass_Intersector, BRepClass_FClass2dOfFClassifier (TopClass_FaceClassifier.pxx,
//!   TopClass_Classifier2d.pxx), TopTrans_CurveTransition.
//! - BRepTopAdaptor_FClass2d (polygon classifier, CSLib_Class2d).
//! - 3D point in solid: BRepClass3d_SolidClassifier, SClassifier, SolidExplorer, Intersector3d,
//!   SolidPassiveClassifier, IntCurvesFace_Intersector, IntCurveSurface_HInter (analytic surfaces).
//!
//! See docs/occt-classify.md.

pub mod brep_class;
pub mod brep_class3d;
pub mod error;
pub mod ext_cc;
pub mod ext_pc2d;
pub mod extrema2d;
pub mod fclass2d;
pub mod int_curve_surface;
pub mod lprop;
pub mod top_trans;
pub mod ubtree;
pub mod util;

pub use error::{Error, Result};
