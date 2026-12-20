//! The OCCT exceptions IntAna and IntAna2d throw explicitly (the only ones a release OCCT build raises).

/// OCCT exceptions as values.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Error {
    /// StdFail_NotDone
    NotDone,
    /// Standard_DomainError
    Domain,
    /// Standard_OutOfRange
    OutOfRange,
    /// An exception from gp (e.g. gp_VectorWithNullMagnitude in gp_Vec2d::Angle, which OCCT throws unconditionally).
    Gp(occt_gp::Error),
}

impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        Error::Gp(e)
    }
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::NotDone => write!(f, "StdFail_NotDone"),
            Error::Domain => write!(f, "Standard_DomainError"),
            Error::OutOfRange => write!(f, "Standard_OutOfRange"),
            Error::Gp(e) => write!(f, "{e:?}"),
        }
    }
}

impl std::error::Error for Error {}

pub type Result<T> = std::result::Result<T, Error>;
