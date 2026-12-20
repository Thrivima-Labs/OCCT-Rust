//! OCCT exceptions raised by the 2D intersection code, as a plain error enum.

/// An OCCT exception, raised under the conditions of the OCCT source. Checks that release OCCT compiles out
/// (`*_Raise_if` in .cxx files) are not raised; checks in inline header code (which the caller compiles) are.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// Standard_DomainError (IntRes2d_Domain / Transition / Segment accessors).
    Domain(&'static str),
    /// StdFail_NotDone.
    NotDone,
    /// Standard_ConstructionError.
    Construction(&'static str),
    /// Standard_OutOfRange.
    OutOfRange(&'static str),
    /// A path of OCCT this port does not cover yet (see docs/occt-int2d.md).
    NotImplemented(&'static str),
    /// An exception from gp.
    Gp(occt_gp::Error),
    /// An exception from Geom2d / Geom2dAdaptor.
    Geom(occt_geom::Error),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Domain(m) => write!(f, "Standard_DomainError: {m}"),
            Error::NotDone => write!(f, "StdFail_NotDone"),
            Error::Construction(m) => write!(f, "Standard_ConstructionError: {m}"),
            Error::OutOfRange(m) => write!(f, "Standard_OutOfRange: {m}"),
            Error::NotImplemented(m) => write!(f, "not ported: {m}"),
            Error::Gp(e) => write!(f, "{e}"),
            Error::Geom(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        Error::Gp(e)
    }
}

impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        Error::Geom(e)
    }
}

pub type Result<T> = std::result::Result<T, Error>;
