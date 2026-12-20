//! IntPatch_TheIWalking and its IWLine: IntWalk_IWalking instantiated with IntPatch_TheSurfFunction (the port is
//! generic over `IWFunction`; see crate::intwalk::iwalking).

pub use crate::intwalk::iwalking::{CountingFunction, IWFunction, IWLine, IWalking};

/// IntPatch_TheIWalking
pub type TheIWalking = IWalking;
/// IntPatch_TheIWLineOfTheIWalking
pub type TheIWLineOfTheIWalking = IWLine;
