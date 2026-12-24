//! The OCCT exceptions TKFeat raises, and the errors of the layers below, as `Result` errors.

/// The OCCT exception an operation raises, or an error from a layer below.
#[derive(Debug, Clone)]
pub enum Error {
    /// Standard_ConstructionError (a null or face-less From / Until, a base edge not in the profile, ...).
    Construction(&'static str),
    /// StdFail_NotDone, Standard_NullObject and the like, from a step OCCT would crash or throw in.
    NotDone(&'static str),
    /// An error from a layer below, with its message.
    Layer(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Construction(m) => write!(f, "Standard_ConstructionError: {m}"),
            Error::NotDone(m) => write!(f, "StdFail_NotDone: {m}"),
            Error::Layer(m) => write!(f, "{m}"),
        }
    }
}

impl std::error::Error for Error {}

macro_rules! from_layer {
    ($($t:ty),*) => {
        $(impl From<$t> for Error {
            fn from(e: $t) -> Self {
                Error::Layer(e.to_string())
            }
        })*
    };
}

from_layer!(
    occt_gp::Error,
    occt_geom::Error,
    occt_topo::Error,
    occt_extrema::Error,
    occt_classify::Error,
    occt_check::Error,
    occt_prim::Error,
    occt_brepbuilder::Error,
    occt_brepbuilder2::Error,
    occt_extrema2::Error,
    occt_brepfill::Error
);

pub type Result<T> = std::result::Result<T, Error>;
