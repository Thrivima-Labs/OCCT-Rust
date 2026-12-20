//! Errors of the checks.
//!
//! OCCT's analyzer catches every `Standard_Failure` raised while it checks a sub-shape in context and records
//! `BRepCheck_CheckFail` instead; only the construction of the analyzer (each result's `Minimum`) lets an exception
//! escape. The port keeps the two apart:
//!
//! - [`Error::Failure`] is an OCCT exception: inside the analyzer it becomes `CheckFail`, exactly where OCCT catches.
//! - [`Error::NotImplemented`] is a path of OCCT that this port (or a crate below it) does not cover. It is never
//!   turned into a status: the whole analysis stops with it, so a result that cannot follow OCCT is never reported.

/// An error of a check.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// An OCCT exception (Standard_Failure and its subclasses), with the class or the raising function.
    Failure(&'static str),
    /// A path not ported (see docs/occt-check.md).
    NotImplemented(&'static str),
}

pub type Result<T> = std::result::Result<T, Error>;

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Failure(m) => write!(f, "OCCT exception: {m}"),
            Error::NotImplemented(m) => write!(f, "not ported: {m}"),
        }
    }
}

impl std::error::Error for Error {}

impl Error {
    pub fn is_not_implemented(&self) -> bool {
        matches!(self, Error::NotImplemented(_))
    }
}

impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        match e {
            occt_gp::Error::NotImplemented(m) => Error::NotImplemented(m),
            _ => Error::Failure("gp"),
        }
    }
}

impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        match e {
            occt_geom::Error::NotImplemented(m) => Error::NotImplemented(m),
            occt_geom::Error::Gp(g) => g.into(),
            _ => Error::Failure("Geom"),
        }
    }
}

impl From<occt_topo::Error> for Error {
    fn from(_: occt_topo::Error) -> Self {
        Error::Failure("TopoDS / BRep_Tool")
    }
}

impl From<occt_bnd::Error> for Error {
    fn from(_: occt_bnd::Error) -> Self {
        Error::Failure("Bnd")
    }
}

impl From<occt_math::Error> for Error {
    fn from(e: occt_math::Error) -> Self {
        match e {
            occt_math::Error::NotImplemented => Error::NotImplemented("math"),
            _ => Error::Failure("math"),
        }
    }
}

impl From<occt_extrema::Error> for Error {
    fn from(e: occt_extrema::Error) -> Self {
        match e {
            occt_extrema::Error::NotImplemented(m) => Error::NotImplemented(m),
            occt_extrema::Error::Gp(g) => g.into(),
            occt_extrema::Error::Geom(g) => g.into(),
            occt_extrema::Error::Math(m) => m.into(),
            _ => Error::Failure("Extrema / ProjLib"),
        }
    }
}

impl From<occt_int2d::Error> for Error {
    fn from(e: occt_int2d::Error) -> Self {
        match e {
            occt_int2d::Error::NotImplemented(m) => Error::NotImplemented(m),
            occt_int2d::Error::Gp(g) => g.into(),
            occt_int2d::Error::Geom(g) => g.into(),
            _ => Error::Failure("Geom2dInt"),
        }
    }
}

impl From<occt_brepadaptor::Error> for Error {
    fn from(e: occt_brepadaptor::Error) -> Self {
        match e {
            occt_brepadaptor::Error::NotImplemented(m) => Error::NotImplemented(m),
            occt_brepadaptor::Error::Geom(g) => g.into(),
            occt_brepadaptor::Error::Gp(g) => g.into(),
            occt_brepadaptor::Error::Topo(t) => t.into(),
            occt_brepadaptor::Error::Bnd(b) => b.into(),
            _ => Error::Failure("BRepAdaptor / Adaptor3d"),
        }
    }
}

impl From<occt_classify::Error> for Error {
    fn from(e: occt_classify::Error) -> Self {
        use occt_classify::Error as C;
        match e {
            C::NotImplemented(m) => Error::NotImplemented(m),
            C::Gp(g) => g.into(),
            C::Geom(g) => g.into(),
            C::Math(m) => m.into(),
            C::Topo(t) => t.into(),
            C::Bnd(b) => b.into(),
            C::Extrema(x) => x.into(),
            C::Int2d(i) => i.into(),
            C::BRepAdaptor(b) => b.into(),
            _ => Error::Failure("BRepClass / BRepClass3d"),
        }
    }
}
