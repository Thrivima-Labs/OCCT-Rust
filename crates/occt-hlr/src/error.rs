//! Error types for `occt-hlr`.

use std::fmt;

/// Result type returned by fallible `occt-hlr` operations.
pub type Result<T> = std::result::Result<T, Error>;

/// Errors matching OCCT exceptions and explicit deferred branches.
#[derive(Clone, Debug)]
pub enum Error {
    /// `Standard_OutOfRange` / invalid index or parameter.
    OutOfRange(&'static str),
    /// `Standard_DomainError` / invalid domain or geometry configuration.
    DomainError(&'static str),
    /// `Standard_ConstructionError` / degenerate construction.
    ConstructionError(&'static str),
    /// `Standard_NotImplemented` / deferred branch (documented in `docs/occt-hlr.md`).
    NotImplemented(&'static str),
    /// `StdFail_NotDone` / algorithm did not complete.
    NotDone(&'static str),
    /// `Standard_NoSuchObject` / missing entry.
    NoSuchObject(&'static str),
    /// Propagated error from `occt-gp`.
    Gp(occt_gp::Error),
    /// Propagated error from `occt-math`.
    Math(occt_math::Error),
    /// Propagated error from `occt-geom`.
    Geom(occt_geom::Error),
    /// Propagated error from `occt-topo`.
    Topo(occt_topo::Error),
    /// Propagated error from `occt-int2d`.
    Int2d(occt_int2d::Error),
    /// Propagated error from `occt-intana`.
    IntAna(occt_intana::Error),
    /// Propagated error from `occt-intss`.
    IntSs(occt_intss::Error),
    /// Propagated error from `occt-extrema`.
    Extrema(occt_extrema::Error),
    /// Propagated error from `occt-brepbuilder`.
    BRepBuilder(occt_brepbuilder::Error),
    /// Propagated error from `occt-classify`.
    Classify(occt_classify::Error),
    /// Propagated error from `occt-brepadaptor`.
    BRepAdaptor(occt_brepadaptor::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::OutOfRange(s) => write!(f, "OutOfRange: {s}"),
            Error::DomainError(s) => write!(f, "DomainError: {s}"),
            Error::ConstructionError(s) => write!(f, "ConstructionError: {s}"),
            Error::NotImplemented(s) => write!(f, "NotImplemented: {s}"),
            Error::NotDone(s) => write!(f, "NotDone: {s}"),
            Error::NoSuchObject(s) => write!(f, "NoSuchObject: {s}"),
            Error::Gp(e) => write!(f, "Gp: {e}"),
            Error::Math(e) => write!(f, "Math: {e}"),
            Error::Geom(e) => write!(f, "Geom: {e}"),
            Error::Topo(e) => write!(f, "Topo: {e}"),
            Error::Int2d(e) => write!(f, "Int2d: {e}"),
            Error::IntAna(e) => write!(f, "IntAna: {e}"),
            Error::IntSs(e) => write!(f, "IntSs: {e}"),
            Error::Extrema(e) => write!(f, "Extrema: {e}"),
            Error::BRepBuilder(e) => write!(f, "BRepBuilder: {e}"),
            Error::Classify(e) => write!(f, "Classify: {e}"),
            Error::BRepAdaptor(e) => write!(f, "BRepAdaptor: {e}"),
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
impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        Error::Geom(e)
    }
}
impl From<occt_topo::Error> for Error {
    fn from(e: occt_topo::Error) -> Self {
        Error::Topo(e)
    }
}
impl From<occt_int2d::Error> for Error {
    fn from(e: occt_int2d::Error) -> Self {
        Error::Int2d(e)
    }
}
impl From<occt_intana::Error> for Error {
    fn from(e: occt_intana::Error) -> Self {
        Error::IntAna(e)
    }
}
impl From<occt_intss::Error> for Error {
    fn from(e: occt_intss::Error) -> Self {
        Error::IntSs(e)
    }
}
impl From<occt_extrema::Error> for Error {
    fn from(e: occt_extrema::Error) -> Self {
        Error::Extrema(e)
    }
}
impl From<occt_brepbuilder::Error> for Error {
    fn from(e: occt_brepbuilder::Error) -> Self {
        Error::BRepBuilder(e)
    }
}
impl From<occt_classify::Error> for Error {
    fn from(e: occt_classify::Error) -> Self {
        Error::Classify(e)
    }
}
impl From<occt_brepadaptor::Error> for Error {
    fn from(e: occt_brepadaptor::Error) -> Self {
        Error::BRepAdaptor(e)
    }
}
