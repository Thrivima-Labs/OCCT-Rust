//! OCCT exceptions raised by the topology layer, as a plain error enum.

/// An OCCT exception.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// TopoDS_FrozenShape: the shape is not Free (it was added to another shape).
    FrozenShape(&'static str),
    /// TopoDS_UnCompatibleShapes: e.g. a face added to a wire.
    UnCompatibleShapes(&'static str),
    /// TopoDS_LockedShape: BRep_Builder refuses to modify a Locked shape.
    LockedShape(&'static str),
    /// Standard_DomainError (e.g. a location with scaling given to `Shape::location_checked`).
    Domain(&'static str),
    /// Standard_TypeMismatch (TopoDS::Edge on a face, ...).
    TypeMismatch(&'static str),
    /// Standard_NullObject.
    NullObject(&'static str),
    /// Standard_NoSuchObject.
    NoSuchObject(&'static str),
    /// Standard_ConstructionError.
    Construction(&'static str),
    /// Standard_Failure raised by text I/O (BRepTools::Read).
    Format(&'static str),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::FrozenShape(m) => write!(f, "TopoDS_FrozenShape: {m}"),
            Error::UnCompatibleShapes(m) => write!(f, "TopoDS_UnCompatibleShapes: {m}"),
            Error::LockedShape(m) => write!(f, "TopoDS_LockedShape: {m}"),
            Error::Domain(m) => write!(f, "Standard_DomainError: {m}"),
            Error::TypeMismatch(m) => write!(f, "Standard_TypeMismatch: {m}"),
            Error::NullObject(m) => write!(f, "Standard_NullObject: {m}"),
            Error::NoSuchObject(m) => write!(f, "Standard_NoSuchObject: {m}"),
            Error::Construction(m) => write!(f, "Standard_ConstructionError: {m}"),
            Error::Format(m) => write!(f, "Standard_Failure: {m}"),
        }
    }
}

impl std::error::Error for Error {}

pub type Result<T> = std::result::Result<T, Error>;
