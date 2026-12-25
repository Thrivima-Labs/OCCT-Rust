//! Port of OCCT 8.0.2's global properties of shapes: GProp_GProps / GProp_PrincipalProps
//! (ModelingData/TKGeomBase/GProp) and BRepGProp (ModelingAlgorithms/TKTopAlgo/BRepGProp):
//! length, area and volume, centre of mass, matrix of inertia and principal properties of edges, faces and solids
//! read from B-Rep, computed with OCCT's Gauss (fixed order and adaptive) and Gauss-Kronrod integrations.
//!
//! - [`gprops`]: GProp_GProps (Add with density, Huygens), GProp_PrincipalProps.
//! - [`brep_gprop`]: BRepGProp::LinearProperties, SurfaceProperties, VolumeProperties, VolumePropertiesGK.
//! - [`face`], [`domain`]: BRepGProp_Face (integration orders, knots, normals), BRepGProp_Domain.
//! - [`gauss`]: BRepGProp_Gauss (the four Compute variants), with BRepGProp_Sinert / BRepGProp_Vinert in [`inert`].
//! - [`vinert_gk`]: BRepGProp_VinertGK with BRepGProp_TFunction / BRepGProp_UFunction.
//! - [`cinert`]: BRepGProp_Cinert / BRepGProp_EdgeTool over the BRepAdaptor_Curve stand-in of [`curve_adaptor`].
//! - [`adaptor`], [`bnd2d`]: private stand-ins for GeomAdaptor_Surface, Geom2dAdaptor_Curve, Bnd_Box2d,
//!   BndLib_Add2dCurve and BRepTools::UVBounds (see docs/occt-gprop.md for the follow-ups).
//!
//! Not ported: the triangulation paths (BRepGProp_MeshProps, BRepGProp_MeshCinert; `UseTriangulation = true`, faces
//! without a surface, edges without geometry), and VolumePropertiesGK with `OnlyClosed = true` (it needs
//! BRepCheck_Shell). Those return `Error::NotImplemented`.

pub mod adaptor;
pub mod bnd2d;
pub mod brep_gprop;
pub mod cinert;
pub mod curve_adaptor;
pub mod domain;
pub mod face;
pub mod gauss;
pub mod gprops;
pub mod inert;
pub mod vinert_full;
pub mod vinert_gk;
pub mod volume_memo;

pub use brep_gprop::{
    linear_properties, surface_properties, surface_properties_eps, surface_properties_full,
    volume_properties, volume_properties_eps, volume_properties_full, volume_properties_gk,
    volume_properties_gk_plane,
};
pub use gprops::{GProps, PrincipalProps};
pub use volume_memo::VolumeMemo;

/// An OCCT exception raised on the BRepGProp paths, or a path this port does not cover.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Error {
    /// Standard_DomainError.
    Domain(&'static str),
    /// math_NotDone / StdFail_NotDone.
    NotDone(&'static str),
    /// Standard_ConstructionError.
    Construction(&'static str),
    /// Standard_NullObject.
    NullObject(&'static str),
    /// A path of OCCT this port does not cover.
    NotImplemented(&'static str),
    /// An exception from gp.
    Gp(occt_gp::Error),
    /// An exception from Geom / Geom2d.
    Geom(occt_geom::Error),
    /// An exception from BSplCLib / BSplSLib.
    Bspl(occt_bspl::Error),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Domain(m) => write!(f, "Standard_DomainError: {m}"),
            Error::NotDone(m) => write!(f, "StdFail_NotDone: {m}"),
            Error::Construction(m) => write!(f, "Standard_ConstructionError: {m}"),
            Error::NullObject(m) => write!(f, "Standard_NullObject: {m}"),
            Error::NotImplemented(m) => write!(f, "not ported: {m}"),
            Error::Gp(e) => write!(f, "{e:?}"),
            Error::Geom(e) => write!(f, "{e}"),
            Error::Bspl(e) => write!(f, "{e:?}"),
        }
    }
}

impl std::error::Error for Error {}

pub type Result<T> = std::result::Result<T, Error>;
