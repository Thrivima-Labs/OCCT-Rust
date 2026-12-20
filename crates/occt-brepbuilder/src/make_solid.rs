//! BRepLib_MakeSolid / BRepBuilderAPI_MakeSolid (TKTopAlgo/BRepLib/BRepLib_MakeSolid.cxx): a solid from shells,
//! or from the shells of a solid and more.
//!
//! Not ported: MakeSolid(CompSolid). It keeps the faces met once in a NCollection_Map keyed by TShape address and
//! builds the shell in that map's iteration order, so even OCCT's own result changes from run to run.

use crate::error::Result;
use occt_topo::{Builder, Explorer, Shape, ShapeEnum, Shell, Solid};

#[derive(Clone, Debug)]
pub struct MakeSolid {
    solid: Solid,
}

impl MakeSolid {
    /// MakeSolid(): an empty solid (done).
    pub fn new() -> MakeSolid {
        MakeSolid { solid: Builder.make_solid() }
    }
    /// MakeSolid(S1[, S2[, S3]]).
    pub fn from_shells(shells: &[Shell]) -> Result<MakeSolid> {
        let mut m = Self::new();
        for s in shells {
            m.add(s)?;
        }
        Ok(m)
    }
    /// MakeSolid(So[, S]): the shells of `so` (TopExp_Explorer order), then `s`.
    pub fn from_solid(so: &Solid, s: Option<&Shell>) -> Result<MakeSolid> {
        let m = Self::new();
        let mut ex = Explorer::find(so.as_shape(), ShapeEnum::Shell);
        while ex.more() {
            Builder.add(m.solid.as_shape(), ex.current())?;
            ex.next();
        }
        if let Some(s) = s {
            Builder.add(m.solid.as_shape(), s.as_shape())?;
        }
        Ok(m)
    }
    /// Add(S).
    pub fn add(&mut self, s: &Shell) -> Result<()> {
        Builder.add(self.solid.as_shape(), s.as_shape())?;
        Ok(())
    }
    pub fn solid(&self) -> &Solid {
        &self.solid
    }
    pub fn shape(&self) -> &Shape {
        self.solid.as_shape()
    }
}

impl Default for MakeSolid {
    fn default() -> Self {
        Self::new()
    }
}
