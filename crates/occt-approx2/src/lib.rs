//! Port of OCCT 8.0.2 approximation layers on top of occt-approx: AdvApprox (TKG3d), Approx_SameParameter,
//! Approx_CurveOnSurface, Approx_Curve3d/2d, part of GeomLib (TKGeomBase), PLib_JacobiPolynomial/HermitJacobi,
//! math_Uzawa and AppParCurves_ResolConstraint. See docs/occt-approx2.md (what is not ported yet is listed there).
//!
//! Every routine keeps OCCT's operation order, branches and iteration tests, so results (and iteration counts, cut
//! positions) match OCCT bit for bit. OCCT exceptions become `Err(Error)` under the same conditions.

#![allow(
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    clippy::many_single_char_names,
    clippy::explicit_counter_loop,
    clippy::manual_memcpy,
    clippy::int_plus_one,
    clippy::type_complexity,
    clippy::needless_late_init
)]

pub mod error;
pub(crate) mod plib_jacobi_data;

pub use error::{Error, Result};
pub mod adv_approx;
pub mod plib_jacobi;
pub mod geomlib;
pub mod extrema_pc;
pub mod approx_same_parameter;
pub mod approx_curve_on_surface;
pub mod approx_curve;
pub mod offset_iso;
pub mod plib_hermit_jacobi;
pub mod math_uzawa;
pub mod resol_constraint;
