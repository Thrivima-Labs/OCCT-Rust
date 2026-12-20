//! OCCT exceptions raised by `math` (Standard_DimensionError, math_NotSquare, math_SingularMatrix, StdFail_NotDone,
//! Standard_DivideByZero, Standard_NullValue, Standard_RangeError, StdFail_InfiniteSolutions,
//! Standard_NotImplemented) as one error enum.

use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// Standard_DimensionError
    Dimension,
    /// math_NotSquare
    NotSquare,
    /// math_SingularMatrix
    SingularMatrix,
    /// StdFail_NotDone: a result was asked of an algorithm that is not done.
    NotDone,
    /// Standard_DivideByZero
    DivideByZero,
    /// Standard_NullValue
    NullValue,
    /// Standard_RangeError / Standard_OutOfRange
    Range,
    /// StdFail_InfiniteSolutions
    InfiniteSolutions,
    /// Standard_NotImplemented
    NotImplemented,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let s = match self {
            Error::Dimension => "Standard_DimensionError",
            Error::NotSquare => "math_NotSquare",
            Error::SingularMatrix => "math_SingularMatrix",
            Error::NotDone => "StdFail_NotDone",
            Error::DivideByZero => "Standard_DivideByZero",
            Error::NullValue => "Standard_NullValue",
            Error::Range => "Standard_RangeError",
            Error::InfiniteSolutions => "StdFail_InfiniteSolutions",
            Error::NotImplemented => "Standard_NotImplemented",
        };
        f.write_str(s)
    }
}

impl std::error::Error for Error {}

pub type Result<T> = std::result::Result<T, Error>;

/// math_Status
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    Ok,
    TooManyIterations,
    FunctionError,
    DirectionSearchError,
    NotBracketed,
}

#[inline]
pub(crate) fn not_done_if(cond: bool) -> Result<()> {
    if cond {
        Err(Error::NotDone)
    } else {
        Ok(())
    }
}
