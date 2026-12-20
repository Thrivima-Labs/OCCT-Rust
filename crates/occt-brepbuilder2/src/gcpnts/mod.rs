//! GCPnts and CPnts (TKGeomBase): points on curves by arc length and by deflection.
//!
//! Ported files: GCPnts_TCurveTypes.hxx, GCPnts_DistFunction(.cxx/2d), GCPnts_AbscissaPoint, GCPnts_UniformAbscissa,
//! GCPnts_QuasiUniformAbscissa, GCPnts_UniformDeflection, GCPnts_QuasiUniformDeflection,
//! GCPnts_TangentialDeflection, CPnts_AbscissaPoint, CPnts_MyGaussFunction, CPnts_MyRootFunction,
//! CPnts_UniformDeflection; math_PSO, math_PSOParticlesPool, math_BullardGenerator (TKMath, used by
//! TangentialDeflection's fallback, not in occt-math).

pub mod abscissa;
pub mod curve;
pub mod deflection;
pub mod pso;
pub mod tangential;
pub mod uniform_abscissa;

pub use abscissa::{AbscissaPoint, CPntsAbscissaPoint};
pub use curve::{GcCurve, PolyFacts};
pub use deflection::{CPntsUniformDeflection, QuasiUniformDeflection, UniformDeflection};
pub use tangential::TangentialDeflection;
pub use uniform_abscissa::{QuasiUniformAbscissa, UniformAbscissa};
