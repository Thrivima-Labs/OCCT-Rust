//! OCCT exceptions raised by TKPrim, as `Result` errors.

/// The OCCT exception a construction raises.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    /// Standard_DomainError (degenerated box or wedge, cone with null height, missing sub-shape, ...).
    Domain(&'static str),
    /// Standard_ConstructionError (null sweep vector, ...).
    Construction(&'static str),
    /// Standard_NoSuchObject (sweeping a solid, ...).
    NoSuchObject(&'static str),
    /// A path of OCCT the port does not have (named); OCCT would go on.
    NotImplemented(&'static str),
    /// An error from the topology layer.
    Topo(occt_topo::Error),
    /// An error from the geometry layer.
    Geom(occt_geom::Error),
    /// An error from gp.
    Gp(occt_gp::Error),
    /// An error from the adaptors (GeomAdaptor_SurfaceOfRevolution, BRepAdaptor_Curve).
    Adaptor(occt_brepadaptor::Error),
    /// An error from a shape modification (BRepBuilderAPI_GTransform).
    Modify(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Domain(m) => write!(f, "Standard_DomainError: {m}"),
            Error::Construction(m) => write!(f, "Standard_ConstructionError: {m}"),
            Error::NoSuchObject(m) => write!(f, "Standard_NoSuchObject: {m}"),
            Error::NotImplemented(m) => write!(f, "not ported: {m}"),
            Error::Topo(e) => write!(f, "{e}"),
            Error::Geom(e) => write!(f, "{e}"),
            Error::Gp(e) => write!(f, "{e}"),
            Error::Adaptor(e) => write!(f, "{e}"),
            Error::Modify(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<occt_topo::Error> for Error {
    fn from(e: occt_topo::Error) -> Self {
        Error::Topo(e)
    }
}
impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        Error::Geom(e)
    }
}
impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        Error::Gp(e)
    }
}

impl From<occt_brepadaptor::Error> for Error {
    fn from(e: occt_brepadaptor::Error) -> Self {
        Error::Adaptor(e)
    }
}

impl From<occt_brepbuilder2::Error> for Error {
    fn from(e: occt_brepbuilder2::Error) -> Self {
        Error::Modify(e.to_string())
    }
}

pub type Result<T> = std::result::Result<T, Error>;
