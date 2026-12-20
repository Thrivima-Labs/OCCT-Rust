//! OCCT exceptions raised by the bounding-box code, as `Err` values.

/// The exceptions Bnd/BndLib/BRepBndLib raise (in release OCCT too: explicit `throw`s).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// Standard_ConstructionError("Bnd_Box is void") from Get/CornerMin/CornerMax.
    VoidBox,
    /// Standard_Failure("BndLib::bad parameter"): both parameters infinite on the same side.
    BadParameter,
    /// Another Standard_Failure (named).
    Failure(&'static str),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::VoidBox => f.write_str("Bnd_Box is void"),
            Error::BadParameter => f.write_str("BndLib::bad parameter"),
            Error::Failure(s) => f.write_str(s),
        }
    }
}
impl std::error::Error for Error {}

impl From<crate::bnd_box::VoidBox> for Error {
    fn from(_: crate::bnd_box::VoidBox) -> Self {
        Error::VoidBox
    }
}

pub type Result<T> = std::result::Result<T, Error>;
