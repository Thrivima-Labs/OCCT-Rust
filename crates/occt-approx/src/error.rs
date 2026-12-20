//! OCCT exceptions raised by the approximation packages, as a plain error enum.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// StdFail_NotDone
    NotDone(&'static str),
    /// Standard_ConstructionError
    Construction(&'static str),
    /// Standard_OutOfRange
    OutOfRange(&'static str),
    /// Standard_DimensionError
    Dimension(&'static str),
    /// Standard_DomainError
    Domain(&'static str),
    /// Standard_NoSuchObject
    NoSuchObject(&'static str),
    /// Standard_NotImplemented, or an OCCT branch this port does not have.
    NotImplemented(&'static str),
    /// Standard_Failure (plain)
    Failure(&'static str),
    Gp(occt_gp::Error),
    Geom(occt_geom::Error),
    Bspl(occt_bspl::Error),
    Math(occt_math::Error),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::NotDone(m) => write!(f, "StdFail_NotDone: {m}"),
            Error::Construction(m) => write!(f, "Standard_ConstructionError: {m}"),
            Error::OutOfRange(m) => write!(f, "Standard_OutOfRange: {m}"),
            Error::Dimension(m) => write!(f, "Standard_DimensionError: {m}"),
            Error::Domain(m) => write!(f, "Standard_DomainError: {m}"),
            Error::NoSuchObject(m) => write!(f, "Standard_NoSuchObject: {m}"),
            Error::NotImplemented(m) => write!(f, "Standard_NotImplemented: {m}"),
            Error::Failure(m) => write!(f, "Standard_Failure: {m}"),
            Error::Gp(e) => write!(f, "{e}"),
            Error::Geom(e) => write!(f, "{e}"),
            Error::Bspl(e) => write!(f, "{e:?}"),
            Error::Math(e) => write!(f, "{e:?}"),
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
impl From<occt_bspl::Error> for Error {
    fn from(e: occt_bspl::Error) -> Self {
        Error::Bspl(e)
    }
}
impl From<occt_math::Error> for Error {
    fn from(e: occt_math::Error) -> Self {
        Error::Math(e)
    }
}

pub type Result<T> = std::result::Result<T, Error>;
