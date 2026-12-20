//! Error types for `occt-brepfill`.
//!
//! Ported from OCCT 8.0.2 `ModelingAlgorithms/TKBool/BRepFill` and
//! `ModelingAlgorithms/TKOffset/BRepOffsetAPI` exception conditions.

use std::fmt;

/// Errors matching OCCT exceptions thrown in `BRepFill` and `BRepOffsetAPI`.
#[derive(Debug, Clone)]
pub enum Error {
    /// `Standard_ConstructionError`
    Construction(&'static str),
    /// `Standard_OutOfRange`
    OutOfRange(&'static str),
    /// `Standard_DomainError`
    Domain(&'static str),
    /// `Standard_NoSuchObject`
    NoSuchObject(&'static str),
    /// `StdFail_NotDone`
    NotDone(&'static str),
    /// `Standard_NotImplemented`
    NotImplemented(&'static str),
    /// `Standard_NullObject`
    NullObject(&'static str),
    /// `Standard_Failure`
    Failure(&'static str),
    /// `Standard_TypeMismatch`
    TypeMismatch(&'static str),
    /// `gp` error
    Gp(occt_gp::Error),
    /// `math` error
    Math(occt_math::Error),
    /// `BSplCLib` / `BSplSLib` error
    Bspl(occt_bspl::Error),
    /// `Geom` error
    Geom(occt_geom::Error),
    /// `TopoDS` / `BRep` error
    Topo(occt_topo::Error),
    /// `BRepBuilder` error
    BRepBuilder(occt_brepbuilder::Error),
    /// `BRepBuilder2` error
    BRepBuilder2(occt_brepbuilder2::Error),
    /// `BRepAdaptor` error
    BRepAdaptor(occt_brepadaptor::Error),
    /// `Approx` error
    Approx(occt_approx::Error),
    /// `Approx2` / `GeomLib` error
    Approx2(occt_approx2::Error),
    /// `Extrema` error
    Extrema(occt_extrema::Error),
    /// `Extrema2` error
    Extrema2(occt_extrema2::Error),
    /// `ProjApprox` error
    ProjApprox(occt_projapprox::Error),
    /// `GeomFill` error
    GeomFill(occt_geomfill::Error),
    /// `Check` error
    Check(occt_check::Error),
    /// `BRepClass3d` error
    Classify(occt_classify::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Construction(s) => write!(f, "ConstructionError: {s}"),
            Error::OutOfRange(s) => write!(f, "OutOfRange: {s}"),
            Error::Domain(s) => write!(f, "DomainError: {s}"),
            Error::NoSuchObject(s) => write!(f, "NoSuchObject: {s}"),
            Error::NotDone(s) => write!(f, "NotDone: {s}"),
            Error::NotImplemented(s) => write!(f, "NotImplemented: {s}"),
            Error::NullObject(s) => write!(f, "NullObject: {s}"),
            Error::Failure(s) => write!(f, "Failure: {s}"),
            Error::TypeMismatch(s) => write!(f, "TypeMismatch: {s}"),
            Error::Gp(e) => write!(f, "gp: {e}"),
            Error::Math(e) => write!(f, "math: {e}"),
            Error::Bspl(e) => write!(f, "bspl: {e}"),
            Error::Geom(e) => write!(f, "geom: {e}"),
            Error::Topo(e) => write!(f, "topo: {e}"),
            Error::BRepBuilder(e) => write!(f, "brepbuilder: {e}"),
            Error::BRepBuilder2(e) => write!(f, "brepbuilder2: {e}"),
            Error::BRepAdaptor(e) => write!(f, "brepadaptor: {e}"),
            Error::Approx(e) => write!(f, "approx: {e}"),
            Error::Approx2(e) => write!(f, "approx2: {e}"),
            Error::Extrema(e) => write!(f, "extrema: {e}"),
            Error::Extrema2(e) => write!(f, "extrema2: {e}"),
            Error::ProjApprox(e) => write!(f, "projapprox: {e}"),
            Error::GeomFill(e) => write!(f, "geomfill: {e}"),
            Error::Check(e) => write!(f, "check: {e}"),
            Error::Classify(e) => write!(f, "classify: {e}"),
        }
    }
}

impl std::error::Error for Error {}

macro_rules! impl_from_err {
    ($src:ty, $variant:ident) => {
        impl From<$src> for Error {
            fn from(e: $src) -> Self {
                Error::$variant(e)
            }
        }
    };
}

impl_from_err!(occt_gp::Error, Gp);
impl_from_err!(occt_math::Error, Math);
impl_from_err!(occt_bspl::Error, Bspl);
impl_from_err!(occt_geom::Error, Geom);
impl_from_err!(occt_topo::Error, Topo);
impl_from_err!(occt_brepbuilder::Error, BRepBuilder);
impl_from_err!(occt_brepbuilder2::Error, BRepBuilder2);
impl_from_err!(occt_brepadaptor::Error, BRepAdaptor);
impl_from_err!(occt_approx::Error, Approx);
impl_from_err!(occt_approx2::Error, Approx2);
impl_from_err!(occt_extrema::Error, Extrema);
impl_from_err!(occt_extrema2::Error, Extrema2);
impl_from_err!(occt_projapprox::Error, ProjApprox);
impl_from_err!(occt_geomfill::Error, GeomFill);
impl_from_err!(occt_check::Error, Check);
impl_from_err!(occt_classify::Error, Classify);

pub type Result<T> = std::result::Result<T, Error>;
