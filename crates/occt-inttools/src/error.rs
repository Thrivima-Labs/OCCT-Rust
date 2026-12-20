//! Error type for `occt-inttools`.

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

impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        Error::Failure(format!("gp: {e}"))
    }
}

impl From<occt_math::Error> for Error {
    fn from(e: occt_math::Error) -> Self {
        Error::Failure(format!("math: {e}"))
    }
}

impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        Error::Failure(format!("geom: {e}"))
    }
}

impl From<occt_topo::Error> for Error {
    fn from(e: occt_topo::Error) -> Self {
        Error::Failure(format!("topo: {e}"))
    }
}

impl From<occt_bnd::Error> for Error {
    fn from(e: occt_bnd::Error) -> Self {
        Error::Failure(format!("bnd: {e}"))
    }
}

impl From<occt_gprop::Error> for Error {
    fn from(e: occt_gprop::Error) -> Self {
        Error::Failure(format!("gprop: {e}"))
    }
}

impl From<occt_brepadaptor::Error> for Error {
    fn from(e: occt_brepadaptor::Error) -> Self {
        Error::Failure(format!("brepadaptor: {e}"))
    }
}

impl From<occt_extrema::Error> for Error {
    fn from(e: occt_extrema::Error) -> Self {
        match e {
            occt_extrema::Error::NotImplemented(s) => Error::NotImplemented(s),
            other => Error::Failure(format!("extrema: {other}")),
        }
    }
}

impl From<occt_extrema2::Error> for Error {
    fn from(e: occt_extrema2::Error) -> Self {
        match e {
            occt_extrema2::Error::NotImplemented(s) => Error::NotImplemented(s),
            other => Error::Failure(format!("extrema2: {other}")),
        }
    }
}

impl From<occt_int2d::Error> for Error {
    fn from(e: occt_int2d::Error) -> Self {
        match e {
            occt_int2d::Error::NotImplemented(s) => Error::NotImplemented(s),
            other => Error::Failure(format!("int2d: {other}")),
        }
    }
}

impl From<occt_intana::Error> for Error {
    fn from(e: occt_intana::Error) -> Self {
        Error::Failure(format!("intana: {e}"))
    }
}

impl From<occt_intss::Error> for Error {
    fn from(e: occt_intss::Error) -> Self {
        match e {
            occt_intss::Error::NotImplemented(s) => Error::NotImplemented(s),
            other => Error::Failure(format!("intss: {other}")),
        }
    }
}

impl From<occt_geomint::Error> for Error {
    fn from(e: occt_geomint::Error) -> Self {
        match e {
            occt_geomint::Error::NotImplemented(s) => Error::NotImplemented(s),
            other => Error::Failure(format!("geomint: {other}")),
        }
    }
}

impl From<occt_classify::Error> for Error {
    fn from(e: occt_classify::Error) -> Self {
        match e {
            occt_classify::Error::NotImplemented(s) => Error::NotImplemented(s),
            other => Error::Failure(format!("classify: {other}")),
        }
    }
}

impl From<occt_approx2::Error> for Error {
    fn from(e: occt_approx2::Error) -> Self {
        Error::Failure(format!("approx2: {e}"))
    }
}

impl From<occt_projapprox::Error> for Error {
    fn from(e: occt_projapprox::Error) -> Self {
        Error::Failure(format!("projapprox: {e}"))
    }
}

impl From<occt_brepbuilder::Error> for Error {
    fn from(e: occt_brepbuilder::Error) -> Self {
        Error::Failure(format!("brepbuilder: {e}"))
    }
}

impl From<occt_brepbuilder2::Error> for Error {
    fn from(e: occt_brepbuilder2::Error) -> Self {
        Error::Failure(format!("brepbuilder2: {e}"))
    }
}
