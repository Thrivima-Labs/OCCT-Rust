//! Error type for `occt-bopds`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    Construction(&'static str),
    Domain(&'static str),
    OutOfRange(&'static str),
    NotDone(&'static str),
    NoSuchObject(&'static str),
    NotImplemented(&'static str),
    Failure(String),
}

pub type Result<T> = std::result::Result<T, Error>;

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Construction(s) => write!(f, "ConstructionError: {s}"),
            Error::Domain(s) => write!(f, "DomainError: {s}"),
            Error::OutOfRange(s) => write!(f, "OutOfRange: {s}"),
            Error::NotDone(s) => write!(f, "NotDone: {s}"),
            Error::NoSuchObject(s) => write!(f, "NoSuchObject: {s}"),
            Error::NotImplemented(s) => write!(f, "NotImplemented: {s}"),
            Error::Failure(s) => write!(f, "Failure: {s}"),
        }
    }
}

impl std::error::Error for Error {}

macro_rules! impl_from_err {
    ($ty:ty, $prefix:expr) => {
        impl From<$ty> for Error {
            fn from(e: $ty) -> Self {
                Error::Failure(format!("{}: {e}", $prefix))
            }
        }
    };
}

impl_from_err!(occt_gp::Error, "gp");
impl_from_err!(occt_math::Error, "math");
impl_from_err!(occt_geom::Error, "geom");
impl_from_err!(occt_topo::Error, "topo");
impl_from_err!(occt_bnd::Error, "bnd");
impl_from_err!(occt_gprop::Error, "gprop");
impl_from_err!(occt_brepadaptor::Error, "brepadaptor");
impl_from_err!(occt_extrema::Error, "extrema");
impl_from_err!(occt_extrema2::Error, "extrema2");
impl_from_err!(occt_int2d::Error, "int2d");
impl_from_err!(occt_intana::Error, "intana");
impl_from_err!(occt_intss::Error, "intss");
impl_from_err!(occt_geomint::Error, "geomint");
impl_from_err!(occt_classify::Error, "classify");
impl_from_err!(occt_approx::Error, "approx");
impl_from_err!(occt_approx2::Error, "approx2");
impl_from_err!(occt_projapprox::Error, "projapprox");
impl_from_err!(occt_brepbuilder::Error, "brepbuilder");
impl_from_err!(occt_brepbuilder2::Error, "brepbuilder2");
impl_from_err!(occt_inttools::Error, "inttools");
