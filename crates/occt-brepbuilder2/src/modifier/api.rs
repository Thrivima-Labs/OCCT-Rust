//! BRepBuilderAPI_ModifyShape, BRepBuilderAPI_Transform and BRepBuilderAPI_Copy.

use occt_gp::Trsf;
use occt_topo::{Location, Shape};

use super::modification::{CopyModification, TrsfModification};
use super::modifier::Modifier;
use crate::{Error, Result};

/// TopLoc_Location::ScalePrec().
const SCALE_PREC: f64 = 1.0e-14;

/// BRepBuilderAPI_Transform(S, T, copyGeom): a location move when T is a rigid motion and no copy is asked,
/// otherwise BRepTools_Modifier with BRepTools_TrsfModification.
pub struct Transform {
    shape: Shape,
    done: bool,
    use_modif: bool,
    location: Location,
    modifier: Modifier,
}

impl Transform {
    pub fn new(s: &Shape, t: &Trsf, copy_geom: bool) -> Result<Transform> {
        let use_modif = copy_geom || t.is_negative() || (t.scale_factor().abs() - 1.0).abs() > SCALE_PREC;
        if use_modif {
            if s.is_null() {
                return Err(Error::NullObject("BRepBuilderAPI_ModifyShape::DoModif"));
            }
            let mut modifier = Modifier::new(s);
            modifier.perform(&TrsfModification::new(t))?;
            let shape = if modifier.is_done() { modifier.modified_shape(s)?.clone() } else { Shape::default() };
            Ok(Transform { shape, done: modifier.is_done(), use_modif, location: Location::default(), modifier })
        } else {
            let location = Location::new(t);
            Ok(Transform { shape: s.moved(&location), done: true, use_modif, location, modifier: Modifier::default() })
        }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// Shape() (StdFail_NotDone when not done).
    pub fn shape(&self) -> Result<&Shape> {
        if self.done {
            Ok(&self.shape)
        } else {
            Err(Error::NotDone("BRep_API: command not done"))
        }
    }
    /// ModifiedShape(S).
    pub fn modified_shape(&self, s: &Shape) -> Result<Shape> {
        if self.use_modif {
            Ok(self.modifier.modified_shape(s)?.clone())
        } else {
            Ok(s.moved(&self.location))
        }
    }
}

/// BRepBuilderAPI_Copy(S, copyGeom).
pub struct Copy {
    shape: Shape,
    done: bool,
    modifier: Modifier,
}

impl Copy {
    pub fn new(s: &Shape, copy_geom: bool) -> Result<Copy> {
        if s.is_null() {
            return Err(Error::NullObject("BRepBuilderAPI_ModifyShape::DoModif"));
        }
        let mut modifier = Modifier::new(s);
        modifier.perform(&CopyModification { copy_geom })?;
        let shape = if modifier.is_done() { modifier.modified_shape(s)?.clone() } else { Shape::default() };
        Ok(Copy { shape, done: modifier.is_done(), modifier })
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn shape(&self) -> Result<&Shape> {
        if self.done {
            Ok(&self.shape)
        } else {
            Err(Error::NotDone("BRep_API: command not done"))
        }
    }
    pub fn modified_shape(&self, s: &Shape) -> Result<Shape> {
        Ok(self.modifier.modified_shape(s)?.clone())
    }
}
