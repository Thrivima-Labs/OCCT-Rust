//! OCCT exceptions raised by the packages ported here, as a plain error enum.

#[derive(Clone, Debug)]
pub enum Error {
    /// StdFail_NotDone
    NotDone(&'static str),
    /// Standard_ConstructionError
    Construction(&'static str),
    /// Standard_OutOfRange
    OutOfRange(&'static str),
    /// Standard_DimensionError
    Dimension(&'static str),
    /// Standard_DomainError
    Domain(&'static str),
    /// Standard_NoSuchObject
    NoSuchObject(&'static str),
    /// Standard_NullObject
    NullObject(&'static str),
    /// Standard_NotImplemented, or an OCCT branch this port does not have (or a crate below does not have).
    NotImplemented(&'static str),
    /// Standard_Failure (plain)
    Failure(&'static str),
    Gp(occt_gp::Error),
    Geom(occt_geom::Error),
    Bspl(occt_bspl::Error),
    Math(occt_math::Error),
    Extrema(occt_extrema::Error),
    Extrema2(occt_extrema2::Error),
    Adaptor(occt_brepadaptor::Error),
    Approx(occt_approx::Error),
    Approx2(occt_approx2::Error),
    BRepBuilder2(occt_brepbuilder2::Error),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for Error {}

impl Error {
    /// True when the failure is a branch that is not ported (here or below), not an OCCT exception.
    pub fn is_not_implemented(&self) -> bool {
        match self {
            Error::NotImplemented(_)
            | Error::Geom(occt_geom::Error::NotImplemented(_))
            | Error::Extrema(occt_extrema::Error::NotImplemented(_))
            | Error::Adaptor(occt_brepadaptor::Error::NotImplemented(_)) => true,
            Error::Approx2(e) => e.is_not_implemented(),
            _ => false,
        }
    }
}

macro_rules! from_err {
    ($t:ty, $v:ident) => {
        impl From<$t> for Error {
            fn from(e: $t) -> Self {
                Error::$v(e)
            }
        }
    };
}
from_err!(occt_gp::Error, Gp);
from_err!(occt_geom::Error, Geom);
from_err!(occt_bspl::Error, Bspl);
from_err!(occt_math::Error, Math);
from_err!(occt_extrema::Error, Extrema);
from_err!(occt_extrema2::Error, Extrema2);
from_err!(occt_brepadaptor::Error, Adaptor);
from_err!(occt_approx::Error, Approx);
from_err!(occt_approx2::Error, Approx2);
from_err!(occt_brepbuilder2::Error, BRepBuilder2);

pub type Result<T> = std::result::Result<T, Error>;
