//! Error types for `occt-offset`.
//!
//! Port of `BRepOffset_Error.hxx` and `BRepOffsetSimple_Status` from
//! `BRepOffset_MakeSimpleOffset.hxx`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::fmt;

/// Port of `BRepOffset_Error`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum OffsetError {
    #[default]
    NoError = 0,
    UnknownError = 1,
    BadNormalsOnGeometry = 2,
    C0Geometry = 3,
    NullOffset = 4,
    NotConnectedShell = 5,
    CannotTrimEdges = 6,
    CannotFuseVertices = 7,
    CannotExtentEdge = 8,
    UserBreak = 9,
    MixedConnectivity = 10,
}

impl OffsetError {
    /// Human-readable message for the error code.
    pub fn as_str(self) -> &'static str {
        match self {
            OffsetError::NoError => "No error",
            OffsetError::UnknownError => "Unknown error",
            OffsetError::BadNormalsOnGeometry => "Bad normals on geometry",
            OffsetError::C0Geometry => "C0 geometry",
            OffsetError::NullOffset => "Null offset",
            OffsetError::NotConnectedShell => "Not connected shell",
            OffsetError::CannotTrimEdges => "Cannot trim edges",
            OffsetError::CannotFuseVertices => "Cannot fuse vertices",
            OffsetError::CannotExtentEdge => "Cannot extend edge",
            OffsetError::UserBreak => "User break",
            OffsetError::MixedConnectivity => "Mixed connectivity",
        }
    }
}

/// Port of `BRepOffsetSimple_Status`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum SimpleOffsetStatus {
    #[default]
    Ok = 0,
    NullInputShape = 1,
    ErrorOffsetComputation = 2,
    ErrorWallFaceComputation = 3,
    ErrorInvalidNbShells = 4,
    ErrorNonClosedShell = 5,
}

impl SimpleOffsetStatus {
    /// Matches `BRepOffset_MakeSimpleOffset::GetErrorMessage`.
    pub fn message(self) -> &'static str {
        match self {
            SimpleOffsetStatus::Ok => "",
            SimpleOffsetStatus::NullInputShape => "Null input shape",
            SimpleOffsetStatus::ErrorOffsetComputation => "Error during offset construction",
            SimpleOffsetStatus::ErrorWallFaceComputation => "Error during building wall face",
            SimpleOffsetStatus::ErrorInvalidNbShells => "Result contains two or more shells",
            SimpleOffsetStatus::ErrorNonClosedShell => "Result shell is not closed",
        }
    }
}

/// Fallible error type returned by `occt-offset` APIs.
#[derive(Debug, Clone)]
pub enum Error {
    Offset(OffsetError),
    Simple(SimpleOffsetStatus),
    NotDone(&'static str),
    Construction(&'static str),
    NotImplemented(&'static str),
    Geom(occt_geom::Error),
    Gp(occt_gp::Error),
    Topo(occt_topo::Error),
    BRepAdaptor(occt_brepadaptor::Error),
    BRepBuilder(occt_brepbuilder::Error),
    BRepBuilder2(occt_brepbuilder2::Error),
    Bop(occt_bop::Error),
    Prim(occt_prim::Error),
    /// An error of another crate the offset algorithms call, with its message.
    Other(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Offset(e) => write!(f, "offset error: {}", e.as_str()),
            Error::Simple(e) => write!(f, "simple offset error: {}", e.message()),
            Error::NotDone(m) => write!(f, "not done: {m}"),
            Error::Construction(m) => write!(f, "construction error: {m}"),
            Error::NotImplemented(m) => write!(f, "not implemented: {m}"),
            Error::Geom(e) => write!(f, "geom: {e}"),
            Error::Gp(e) => write!(f, "gp: {e}"),
            Error::Topo(e) => write!(f, "topo: {e}"),
            Error::BRepAdaptor(e) => write!(f, "brepadaptor: {e}"),
            Error::BRepBuilder(e) => write!(f, "brepbuilder: {e}"),
            Error::BRepBuilder2(e) => write!(f, "brepbuilder2: {e}"),
            Error::Bop(e) => write!(f, "bop: {e}"),
            Error::Prim(e) => write!(f, "prim: {e}"),
            Error::Other(m) => write!(f, "{m}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        Error::Geom(e)
    }
}
impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        Error::Gp(e)
    }
}
impl From<occt_topo::Error> for Error {
    fn from(e: occt_topo::Error) -> Self {
        Error::Topo(e)
    }
}
impl From<occt_brepadaptor::Error> for Error {
    fn from(e: occt_brepadaptor::Error) -> Self {
        Error::BRepAdaptor(e)
    }
}
impl From<occt_brepbuilder::Error> for Error {
    fn from(e: occt_brepbuilder::Error) -> Self {
        Error::BRepBuilder(e)
    }
}
impl From<occt_brepbuilder2::Error> for Error {
    fn from(e: occt_brepbuilder2::Error) -> Self {
        Error::BRepBuilder2(e)
    }
}
impl From<occt_bop::Error> for Error {
    fn from(e: occt_bop::Error) -> Self {
        Error::Bop(e)
    }
}
impl From<occt_prim::Error> for Error {
    fn from(e: occt_prim::Error) -> Self {
        Error::Prim(e)
    }
}

macro_rules! from_other {
    ($($t:ty => $name:literal),* $(,)?) => {
        $(impl From<$t> for Error {
            fn from(e: $t) -> Self {
                Error::Other(format!(concat!($name, ": {}"), e))
            }
        })*
    };
}
from_other!(
    occt_geomfill::Error => "geomfill",
    occt_approx2::Error => "approx2",
    occt_gprop::Error => "gprop",
    occt_bnd::Error => "bnd",
    occt_bopds::Error => "bopds",
    occt_classify::Error => "classify",
    occt_inttools::Error => "inttools",
    occt_sewing::Error => "sewing",
    occt_int2d::Error => "int2d",
    occt_geomint::Error => "geomint",
);

pub type Result<T> = std::result::Result<T, Error>;
