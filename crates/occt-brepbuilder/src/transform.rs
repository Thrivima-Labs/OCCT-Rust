//! BRepBuilderAPI_Transform (TKTopAlgo/BRepBuilderAPI/BRepBuilderAPI_Transform.cxx): a rigid transformation
//! without copying the geometry is a location put on the shape (TopoDS_Shape::Moved).
//!
//! Not ported: the BRepTools_TrsfModification path (copied geometry, negative transformations, scalings), which
//! rebuilds the shape through BRepTools_Modifier: Err(NotImplemented).

use crate::error::{Error, Result};
use occt_gp::Trsf;
use occt_topo::{Location, Shape};

/// TopLoc_Location::ScalePrec().
const SCALE_PREC: f64 = 1.0e-14;

/// BRepBuilderAPI_Transform(S, T, theCopyGeom, theCopyMesh = false).
pub fn transform(s: &Shape, t: &Trsf, copy_geom: bool) -> Result<Shape> {
    let use_modif = copy_geom || t.is_negative() || ((t.scale_factor().abs() - 1.).abs() > SCALE_PREC);
    if use_modif {
        return Err(Error::NotImplemented("BRepBuilderAPI_Transform: BRepTools_TrsfModification"));
    }
    Ok(s.moved(&Location::new(t)))
}
