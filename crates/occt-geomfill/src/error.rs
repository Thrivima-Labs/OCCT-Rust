//! Error types for `occt-geomfill`.

use std::fmt;

/// Errors matching OCCT exceptions thrown in `Law`, `AppBlend`, and `GeomFill`.
#[derive(Debug, Clone)]
pub enum Error {
    /// `Standard_ConstructionError`
    Construction(&'static str),
    /// `Standard_OutOfRange`
    OutOfRange(&'static str),
    /// `Standard_DomainError`
    Domain(&'static str),
    /// `Standard_NoSuchObject`
    NoSuchObject(&'static str),
    /// `StdFail_NotDone`
    NotDone(&'static str),
    /// `Standard_NotImplemented`
    NotImplemented(&'static str),
    /// `Standard_NullObject`
    NullObject(&'static str),
    /// `Standard_Failure`
    Failure(&'static str),
    /// `gp` error
    Gp(occt_gp::Error),
    /// `math` error
    Math(occt_math::Error),
    /// `BSplCLib` / `BSplSLib` error
    Bspl(occt_bspl::Error),
    /// `Geom` error
    Geom(occt_geom::Error),
    /// `Approx` error
    Approx(occt_approx::Error),
    /// `Approx2` / `GeomLib` error
    Approx2(occt_approx2::Error),
    /// `Extrema` error
    Extrema(occt_extrema::Error),
    /// `Extrema2` error
    Extrema2(occt_extrema2::Error),
    /// `ProjApprox` error
    ProjApprox(occt_projapprox::Error),
    /// `BRepBuilder2` error
    BRepBuilder2(occt_brepbuilder2::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Construction(s) => write!(f, "ConstructionError: {s}"),
            Error::OutOfRange(s) => write!(f, "OutOfRange: {s}"),
            Error::Domain(s) => write!(f, "DomainError: {s}"),
            Error::NoSuchObject(s) => write!(f, "NoSuchObject: {s}"),
            Error::NotDone(s) => write!(f, "NotDone: {s}"),
            Error::NotImplemented(s) => write!(f, "NotImplemented: {s}"),
            Error::NullObject(s) => write!(f, "NullObject: {s}"),
            Error::Failure(s) => write!(f, "Failure: {s}"),
            Error::Gp(e) => write!(f, "gp: {e}"),
            Error::Math(e) => write!(f, "math: {e}"),
            Error::Bspl(e) => write!(f, "bspl: {e}"),
            Error::Geom(e) => write!(f, "geom: {e}"),
            Error::Approx(e) => write!(f, "approx: {e}"),
            Error::Approx2(e) => write!(f, "approx2: {e}"),
            Error::Extrema(e) => write!(f, "extrema: {e}"),
            Error::Extrema2(e) => write!(f, "extrema2: {e}"),
            Error::ProjApprox(e) => write!(f, "projapprox: {e}"),
            Error::BRepBuilder2(e) => write!(f, "brepbuilder2: {e}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        Error::Gp(e)
    }
}
impl From<occt_math::Error> for Error {
    fn from(e: occt_math::Error) -> Self {
        Error::Math(e)
    }
}
impl From<occt_bspl::Error> for Error {
    fn from(e: occt_bspl::Error) -> Self {
        Error::Bspl(e)
    }
}
impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        Error::Geom(e)
    }
}
impl From<occt_approx::Error> for Error {
    fn from(e: occt_approx::Error) -> Self {
        Error::Approx(e)
    }
}
impl From<occt_approx2::Error> for Error {
    fn from(e: occt_approx2::Error) -> Self {
        Error::Approx2(e)
    }
}
impl From<occt_extrema::Error> for Error {
    fn from(e: occt_extrema::Error) -> Self {
        Error::Extrema(e)
    }
}
impl From<occt_extrema2::Error> for Error {
    fn from(e: occt_extrema2::Error) -> Self {
        Error::Extrema2(e)
    }
}
impl From<occt_projapprox::Error> for Error {
    fn from(e: occt_projapprox::Error) -> Self {
        Error::ProjApprox(e)
    }
}
impl From<occt_brepbuilder2::Error> for Error {
    fn from(e: occt_brepbuilder2::Error) -> Self {
        Error::BRepBuilder2(e)
    }
}

pub type Result<T> = std::result::Result<T, Error>;
