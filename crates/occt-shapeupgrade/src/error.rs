//! Error types for `occt-shapeupgrade`.

use std::fmt;

/// Errors returned by `occt-shapeupgrade` operations.
#[derive(Debug, Clone)]
pub enum Error {
    Gp(occt_gp::Error),
    Bspl(occt_bspl::Error),
    Geom(occt_geom::Error),
    Topo(occt_topo::Error),
    GProp(occt_gprop::Error),
    BRepBuilder(occt_brepbuilder::Error),
    BRepBuilder2(occt_brepbuilder2::Error),
    ShapeAnalysis(occt_shapeanalysis::Error),
    ShapeFix(occt_shapefix::Error),
    Bop(occt_bop::Error),
    InvalidInput(&'static str),
    Construction(&'static str),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Gp(e) => write!(f, "gp: {e}"),
            Error::Bspl(e) => write!(f, "bspl: {e}"),
            Error::Geom(e) => write!(f, "geom: {e}"),
            Error::Topo(e) => write!(f, "topo: {e}"),
            Error::GProp(e) => write!(f, "gprop: {e}"),
            Error::BRepBuilder(e) => write!(f, "brepbuilder: {e}"),
            Error::BRepBuilder2(e) => write!(f, "brepbuilder2: {e}"),
            Error::ShapeAnalysis(e) => write!(f, "shapeanalysis: {e}"),
            Error::ShapeFix(e) => write!(f, "shapefix: {e}"),
            Error::Bop(e) => write!(f, "bop: {e}"),
            Error::InvalidInput(msg) => write!(f, "invalid input: {msg}"),
            Error::Construction(msg) => write!(f, "construction error: {msg}"),
        }
    }
}

impl std::error::Error for Error {}

macro_rules! impl_from {
    ($src:ty, $var:ident) => {
        impl From<$src> for Error {
            fn from(e: $src) -> Self {
                Error::$var(e)
            }
        }
    };
}

impl_from!(occt_gp::Error, Gp);
impl_from!(occt_bspl::Error, Bspl);
impl_from!(occt_geom::Error, Geom);
impl_from!(occt_topo::Error, Topo);
impl_from!(occt_gprop::Error, GProp);
impl_from!(occt_brepbuilder::Error, BRepBuilder);
impl_from!(occt_brepbuilder2::Error, BRepBuilder2);
impl_from!(occt_shapeanalysis::Error, ShapeAnalysis);
impl_from!(occt_shapefix::Error, ShapeFix);
impl_from!(occt_bop::Error, Bop);

pub type Result<T> = std::result::Result<T, Error>;
