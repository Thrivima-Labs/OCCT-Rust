//! OCCT exceptions raised by Geom/Geom2d, as a plain error enum.

/// An OCCT exception. Raised under the same conditions as the OCCT source (see docs/occt-geom.md for the
/// places where the release OCCT library compiles the check out).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// Geom_UndefinedDerivative / Geom2d_UndefinedDerivative.
    UndefinedDerivative,
    /// Geom_UndefinedValue / Geom2d_UndefinedValue.
    UndefinedValue,
    /// Standard_ConstructionError.
    Construction(&'static str),
    /// Standard_OutOfRange.
    OutOfRange(&'static str),
    /// Standard_RangeError.
    Range(&'static str),
    /// Standard_DomainError.
    Domain(&'static str),
    /// Standard_NoSuchObject.
    NoSuchObject(&'static str),
    /// Standard_DimensionError.
    Dimension(&'static str),
    /// Standard_NotImplemented.
    NotImplemented(&'static str),
    /// Standard_Failure.
    Failure(&'static str),
    /// An exception from gp.
    Gp(occt_gp::Error),
    /// An exception from PLib/BSplCLib/BSplSLib.
    Bspl(occt_bspl::Error),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::UndefinedDerivative => write!(f, "Geom_UndefinedDerivative"),
            Error::UndefinedValue => write!(f, "Geom_UndefinedValue"),
            Error::Construction(m) => write!(f, "Standard_ConstructionError: {m}"),
            Error::OutOfRange(m) => write!(f, "Standard_OutOfRange: {m}"),
            Error::Range(m) => write!(f, "Standard_RangeError: {m}"),
            Error::Domain(m) => write!(f, "Standard_DomainError: {m}"),
            Error::NoSuchObject(m) => write!(f, "Standard_NoSuchObject: {m}"),
            Error::Dimension(m) => write!(f, "Standard_DimensionError: {m}"),
            Error::NotImplemented(m) => write!(f, "Standard_NotImplemented: {m}"),
            Error::Failure(m) => write!(f, "Standard_Failure: {m}"),
            Error::Gp(e) => write!(f, "{e}"),
            Error::Bspl(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        Error::Gp(e)
    }
}

impl From<occt_bspl::Error> for Error {
    fn from(e: occt_bspl::Error) -> Self {
        Error::Bspl(e)
    }
}

/// Result with a Geom [`Error`].
pub type Result<T> = std::result::Result<T, Error>;
