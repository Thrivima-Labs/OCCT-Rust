//! Errors: OCCT's exceptions as `Err` values (this crate's own, and those of the layers below).

use std::fmt;

#[derive(Debug, Clone)]
pub enum Error {
    /// Standard_NoSuchObject (a map lookup of a key that is not there, as OCCT's FindFromKey / DataMap::Find throw).
    NoSuchObject(&'static str),
    /// Standard_OutOfRange (the query accessors with a bad index: compiled out of release OCCT, see the docs).
    OutOfRange(&'static str),
    /// Standard_NullObject (GeomAdaptor_Curve::Load of a null curve, a null pcurve dereferenced).
    NullObject(&'static str),
    /// Standard_ConstructionError (Bnd_Box2d::Get on a void box).
    Construction(&'static str),
    /// Standard_NotImplemented, or a branch whose dependency is not ported yet.
    NotImplemented(&'static str),
    Geom(occt_geom::Error),
    Topo(occt_topo::Error),
    Bnd(occt_bnd::Error),
    Extrema(occt_extrema::Error),
    Classify(occt_classify::Error),
    Approx2(occt_approx2::Error),
    Builder(occt_brepbuilder2::Error),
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
from_err!(occt_topo::Error, Topo);
from_err!(occt_bnd::Error, Bnd);
from_err!(occt_extrema::Error, Extrema);
from_err!(occt_classify::Error, Classify);
from_err!(occt_approx2::Error, Approx2);
from_err!(occt_brepbuilder2::Error, Builder);

impl Error {
    /// True for an error that stands for a part of OCCT not ported (here or in a crate below): such an error must
    /// surface, never be swallowed the way OCCT's try/catch blocks swallow its exceptions.
    pub fn is_gap(&self) -> bool {
        let s = format!("{self:?}");
        s.contains("NotImplemented") || s.contains("not ported")
    }
}

pub type Result<T> = std::result::Result<T, Error>;
