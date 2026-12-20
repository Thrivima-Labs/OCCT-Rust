//! Port of OCCT IntWalk: PWalking (parametric/parametric marching) and IWalking (implicit/parametric).

pub mod pwalking;
mod pwalking_extrema;

pub use pwalking::{PWalking, StatusDeflection};

/// IntWalk_TheFunctionOfTheInt2S (IntImp_ZerParFunc instantiated on Adaptor3d_Surface).
pub type TheFunctionOfTheInt2S<'a> = crate::intimp::ZerParFunc<'a>;
/// IntWalk_TheInt2S (IntImp_Int2S instantiated on Adaptor3d_Surface).
pub type TheInt2S<'a> = crate::intimp::Int2S<'a>;

pub mod iwalking;
pub mod iwalking_line;

pub use iwalking::{IWLine, IWalking};
