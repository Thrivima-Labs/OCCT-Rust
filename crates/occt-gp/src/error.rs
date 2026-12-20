//! OCCT exceptions raised by gp, as a plain error enum.
//!
//! OCCT raises `Standard_ConstructionError`, `Standard_OutOfRange`, `Standard_DomainError`,
//! `gp_VectorWithNullMagnitude` and `Standard_NumericError` from `*_Raise_if` macros. The port returns
//! `Err(Error::...)` under exactly the same conditions as the macro's condition. Note that a Release build of OCCT
//! defines `No_Exception`, which compiles these checks out of the library's `.cxx` files (but not out of inline header
//! code compiled by the caller); see docs/occt-gp.md.

/// An OCCT exception.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// Standard_ConstructionError (null vector, zero radius, ...).
    Construction(&'static str),
    /// Standard_OutOfRange (index outside 1..=3, ...).
    OutOfRange(&'static str),
    /// Standard_DomainError.
    Domain(&'static str),
    /// gp_VectorWithNullMagnitude (angle with a null vector, ...).
    VectorWithNullMagnitude(&'static str),
    /// Standard_NumericError.
    Numeric(&'static str),
    /// Standard_NotImplemented.
    NotImplemented(&'static str),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Construction(m) => write!(f, "Standard_ConstructionError: {m}"),
            Error::OutOfRange(m) => write!(f, "Standard_OutOfRange: {m}"),
            Error::Domain(m) => write!(f, "Standard_DomainError: {m}"),
            Error::VectorWithNullMagnitude(m) => write!(f, "gp_VectorWithNullMagnitude: {m}"),
            Error::Numeric(m) => write!(f, "Standard_NumericError: {m}"),
            Error::NotImplemented(m) => write!(f, "Standard_NotImplemented: {m}"),
        }
    }
}

impl std::error::Error for Error {}

/// Result with a gp [`Error`].
pub type Result<T> = std::result::Result<T, Error>;
