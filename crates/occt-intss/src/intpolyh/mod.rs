//! Port of OCCT IntPolyh (ModelingAlgorithms/TKGeomAlgo/IntPolyh): triangulated surfaces, refinement and
//! triangle interference for the start points of IntPatch_PrmPrmIntersection.
//!
//! Entry point: [`PolyhIntersection`] (IntPolyh_Intersection) with `new` (NbSU/NbSV), `new_default` (10 x 10)
//! and `with_params` (given sampling parameters); results through `is_done`, `nb_section_lines`,
//! `nb_points_in_line`, `get_line_point`, `nb_tangent_zones`, `get_tangent_zone_point` (1-based, as OCCT).
//!
//! Files: IntPolyh_Point/Edge/Couple/StartPoint/SectionLine/Array*.hxx -> types.rs; IntPolyh_Triangle ->
//! triangle.rs; IntPolyh_Tools (+ IntCurveSurface_ThePolyhedronOfHInter's deflection) -> tools.rs;
//! IntPolyh_MaillageAffinage -> maillage.rs; IntPolyh_Intersection -> intersection.rs; GeomGridEval (private
//! copy of occt-extrema2's) -> grid_eval.rs.

mod grid_eval;
pub mod intersection;
pub mod maillage;
pub mod tools;
pub mod triangle;
pub mod types;

pub use intersection::{PassInfo, PolyhIntersection, PolyhPoint};
pub use maillage::{MaillageAffinage, Mesh};
pub use triangle::Triangle;
pub use types::{Couple, Edge, Point, PointNormal, SectionLine, StartPoint};
