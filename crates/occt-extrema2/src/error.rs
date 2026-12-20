//! OCCT exceptions raised by the extrema algorithms, as `Err` values.

/// An OCCT exception. Each variant is the exception class; the string names the place that raises it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Error {
    /// StdFail_NotDone
    NotDone(&'static str),
    /// Standard_OutOfRange
    OutOfRange(&'static str),
    /// Standard_NoSuchObject
    NoSuchObject(&'static str),
    /// Standard_NotImplemented, or a branch of OCCT this port does not have yet.
    NotImplemented(&'static str),
    /// Standard_DomainError
    Domain(&'static str),
    /// Standard_TypeMismatch
    TypeMismatch(&'static str),
    /// Standard_ConstructionError
    Construction(&'static str),
    /// StdFail_InfiniteSolutions
    InfiniteSolutions(&'static str),
    /// Standard_Failure
    Failure(&'static str),
    Gp(occt_gp::Error),
    Geom(occt_geom::Error),
    Math(occt_math::Error),
    Bspl(occt_bspl::Error),
    Extrema(occt_extrema::Error),
    Adaptor(occt_brepadaptor::Error),
    Topo(occt_topo::Error),
    Intana(occt_intana::Error),
    Bnd(occt_bnd::Error),
    Classify(occt_classify::Error),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}
impl std::error::Error for Error {}

macro_rules! from {
    ($t:ty, $v:ident) => {
        impl From<$t> for Error {
            fn from(e: $t) -> Self {
                Error::$v(e)
            }
        }
    };
}
from!(occt_gp::Error, Gp);
from!(occt_geom::Error, Geom);
from!(occt_math::Error, Math);
from!(occt_bspl::Error, Bspl);
from!(occt_brepadaptor::Error, Adaptor);
from!(occt_topo::Error, Topo);
from!(occt_intana::Error, Intana);
from!(occt_bnd::Error, Bnd);
from!(occt_classify::Error, Classify);

impl From<occt_extrema::Error> for Error {
    fn from(e: occt_extrema::Error) -> Self {
        match e {
            occt_extrema::Error::NotDone(m) => Error::NotDone(m),
            occt_extrema::Error::OutOfRange(m) => Error::OutOfRange(m),
            occt_extrema::Error::NotImplemented(m) => Error::NotImplemented(m),
            o => Error::Extrema(o),
        }
    }
}

/// Back into occt-extrema's error, for code that runs inside occt-extrema's generic algorithms.
#[allow(dead_code)]
pub(crate) fn to_ext(e: Error) -> occt_extrema::Error {
    match e {
        Error::NotDone(m) => occt_extrema::Error::NotDone(m),
        Error::OutOfRange(m) => occt_extrema::Error::OutOfRange(m),
        Error::NoSuchObject(m) => occt_extrema::Error::NoSuchObject(m),
        Error::NotImplemented(m) => occt_extrema::Error::NotImplemented(m),
        Error::Domain(m) => occt_extrema::Error::Domain(m),
        Error::TypeMismatch(m) => occt_extrema::Error::TypeMismatch(m),
        Error::Construction(m) => occt_extrema::Error::Construction(m),
        Error::Gp(e) => occt_extrema::Error::Gp(e),
        Error::Geom(e) => occt_extrema::Error::Geom(e),
        Error::Math(e) => occt_extrema::Error::Math(e),
        Error::Extrema(e) => e,
        _ => occt_extrema::Error::NotImplemented("occt-extrema2 error"),
    }
}

pub type Result<T> = std::result::Result<T, Error>;
