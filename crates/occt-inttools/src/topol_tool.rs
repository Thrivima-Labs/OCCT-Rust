//! Port of `IntTools_TopolTool.{hxx,cxx}` (OCCT 8.0.2).
//!
//! In OCCT the class overrides the virtual sampling methods of `Adaptor3d_TopolTool`, so the
//! overrides also reach code that only sees the base class (IntPatch). The overrides therefore live
//! in occt-intss's `TopolTool`, made by `TopolTool::new_int_tools`; this type is that tool.

use occt_brepadaptor::SurfaceAdaptor;
use occt_gp::{Pnt, Pnt2d};
use occt_intss::adaptor::topol_tool::TopolTool as BaseTopolTool;

use crate::error::Result;

/// Port of `IntTools_TopolTool`: an `Adaptor3d_TopolTool` with surface-adaptive sample counts.
#[derive(Clone)]
pub struct TopolTool<'a> {
    pub base: BaseTopolTool<'a>,
}

impl<'a> TopolTool<'a> {
    pub fn new(surface: &'a SurfaceAdaptor) -> Result<Self> {
        Ok(Self { base: BaseTopolTool::new_int_tools(surface)? })
    }

    pub fn initialize(&mut self, surface: &'a SurfaceAdaptor) -> Result<()> {
        Ok(self.base.initialize(surface)?)
    }

    pub fn compute_sample_points(&mut self) -> Result<()> {
        Ok(self.base.compute_sample_points()?)
    }

    pub fn nb_samples_u(&mut self) -> Result<i32> {
        Ok(self.base.nb_samples_u()?)
    }

    pub fn nb_samples_v(&mut self) -> Result<i32> {
        Ok(self.base.nb_samples_v()?)
    }

    pub fn nb_samples(&mut self) -> Result<i32> {
        Ok(self.base.nb_samples()?)
    }

    pub fn sample_point(&mut self, index: i32) -> Result<(Pnt2d, Pnt)> {
        Ok(self.base.sample_point(index)?)
    }

    pub fn sample_pnts(&mut self, defl: f64, nu_min: i32, nv_min: i32) -> Result<()> {
        Ok(self.base.sample_pnts(defl, nu_min, nv_min)?)
    }
}
