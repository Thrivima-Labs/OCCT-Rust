//! Errors: OCCT's exceptions as `Err` values (the crate's own, and those of the layers below).

use std::fmt;

#[derive(Debug, Clone)]
pub enum Error {
    /// StdFail_NotDone: the result of an algorithm that did not succeed.
    NotDone(&'static str),
    NullObject(&'static str),
    /// Standard_ConstructionError.
    Construction(&'static str),
    Domain(&'static str),
    OutOfRange(&'static str),
    NoSuchObject(&'static str),
    /// Standard_NotImplemented, or a branch whose dependency is not ported yet.
    NotImplemented(&'static str),
    Failure(&'static str),
    Geom(occt_geom::Error),
    Gp(occt_gp::Error),
    Math(occt_math::Error),
    Topo(occt_topo::Error),
    Bnd(occt_bnd::Error),
    Extrema(occt_extrema::Error),
    Adaptor(occt_brepadaptor::Error),
    Classify(occt_classify::Error),
    Builder(occt_brepbuilder::Error),
    Approx2(occt_approx2::Error),
    Check(occt_check::Error),
    /// An error from a [`crate::modifier::nurbs_convert::PCurveProjector`] given by a crate above this one.
    Projection(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}
impl std::error::Error for Error {}

macro_rules! from_err {
    ($t:ty, $v:ident) => {
        impl From<$t> for Error {
            fn from(e: $t) -> Self {
                Error::$v(e)
            }
        }
    };
}
from_err!(occt_geom::Error, Geom);
from_err!(occt_gp::Error, Gp);
from_err!(occt_math::Error, Math);
from_err!(occt_topo::Error, Topo);
from_err!(occt_bnd::Error, Bnd);
from_err!(occt_extrema::Error, Extrema);
from_err!(occt_brepadaptor::Error, Adaptor);
from_err!(occt_classify::Error, Classify);
from_err!(occt_brepbuilder::Error, Builder);
from_err!(occt_approx2::Error, Approx2);
from_err!(occt_check::Error, Check);

pub type Result<T> = std::result::Result<T, Error>;
