//! Errors: OCCT's exceptions (StdFail_NotDone from a builder that is not done, Standard_* from the layers below).

use std::fmt;

#[derive(Debug, Clone)]
pub enum Error {
    /// StdFail_NotDone: the result of a builder that did not succeed.
    NotDone(&'static str),
    NullObject(&'static str),
    Construction(&'static str),
    Domain(&'static str),
    NotImplemented(&'static str),
    Failure(&'static str),
    Geom(occt_geom::Error),
    Gp(occt_gp::Error),
    Topo(occt_topo::Error),
    Bnd(occt_bnd::Error),
    Extrema(occt_extrema::Error),
    Adaptor(occt_brepadaptor::Error),
    Classify(occt_classify::Error),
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
from_err!(occt_topo::Error, Topo);
from_err!(occt_bnd::Error, Bnd);
from_err!(occt_extrema::Error, Extrema);
from_err!(occt_brepadaptor::Error, Adaptor);
from_err!(occt_classify::Error, Classify);

pub type Result<T> = std::result::Result<T, Error>;
