//! OCCT exceptions raised by GeomInt / ApproxInt, as `Err` values.

/// An OCCT exception. Each variant is the exception class; the string names the place that raises it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Error {
    /// StdFail_NotDone
    NotDone(&'static str),
    /// Standard_OutOfRange
    OutOfRange(&'static str),
    /// Standard_DomainError
    Domain(&'static str),
    /// Standard_ConstructionError
    Construction(&'static str),
    /// Standard_Failure
    Failure(&'static str),
    /// Standard_NotImplemented, or a branch that needs code not ported yet.
    NotImplemented(&'static str),
    Gp(occt_gp::Error),
    Geom(occt_geom::Error),
    Math(occt_math::Error),
    Bspl(occt_bspl::Error),
    Adaptor(occt_brepadaptor::Error),
    Intss(occt_intss::Error),
    Approx(occt_approx::Error),
    Approx2(occt_approx2::Error),
    Extrema(occt_extrema::Error),
    Extrema2(occt_extrema2::Error),
    Int2d(occt_int2d::Error),
}

impl Error {
    /// True when the error stands for code not ported yet (in this crate or a dependency).
    pub fn is_not_implemented(&self) -> bool {
        match self {
            Error::NotImplemented(_) => true,
            Error::Intss(occt_intss::Error::NotImplemented(_)) => true,
            Error::Approx(occt_approx::Error::NotImplemented(_)) => true,
            Error::Extrema(e) => format!("{e:?}").starts_with("NotImplemented"),
            Error::Extrema2(e) => format!("{e:?}").starts_with("NotImplemented"),
            Error::Approx2(e) => format!("{e:?}").starts_with("NotImplemented"),
            _ => false,
        }
    }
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
from!(occt_intss::Error, Intss);
from!(occt_approx::Error, Approx);
from!(occt_approx2::Error, Approx2);
from!(occt_extrema::Error, Extrema);
from!(occt_extrema2::Error, Extrema2);
from!(occt_int2d::Error, Int2d);

impl From<occt_projapprox::Error> for Error {
    fn from(e: occt_projapprox::Error) -> Self {
        match e {
            occt_projapprox::Error::NotDone(s) => Error::NotDone(s),
            occt_projapprox::Error::Construction(s) => Error::Construction(s),
            occt_projapprox::Error::OutOfRange(s) => Error::OutOfRange(s),
            occt_projapprox::Error::Dimension(s) => Error::Failure(s),
            occt_projapprox::Error::Domain(s) => Error::Domain(s),
            occt_projapprox::Error::NoSuchObject(s) => Error::Failure(s),
            occt_projapprox::Error::NullObject(s) => Error::Failure(s),
            occt_projapprox::Error::NotImplemented(s) => Error::NotImplemented(s),
            occt_projapprox::Error::Failure(s) => Error::Failure(s),
            occt_projapprox::Error::Gp(e) => Error::Gp(e),
            occt_projapprox::Error::Geom(e) => Error::Geom(e),
            occt_projapprox::Error::Bspl(e) => Error::Bspl(e),
            occt_projapprox::Error::Math(e) => Error::Math(e),
            occt_projapprox::Error::Extrema(e) => Error::Extrema(e),
            occt_projapprox::Error::Extrema2(e) => Error::Extrema2(e),
            occt_projapprox::Error::Adaptor(e) => Error::Adaptor(e),
            occt_projapprox::Error::Approx(e) => Error::Approx(e),
            occt_projapprox::Error::Approx2(e) => Error::Approx2(e),
            occt_projapprox::Error::BRepBuilder2(e) => {
                if format!("{e:?}").starts_with("NotImplemented") {
                    Error::NotImplemented("occt-projapprox: BRepBuilder2 not implemented")
                } else {
                    Error::Failure("occt-projapprox: BRepBuilder2 error")
                }
            }
        }
    }
}

pub type Result<T> = std::result::Result<T, Error>;
