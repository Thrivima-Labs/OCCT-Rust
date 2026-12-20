//! gp_Parab: a parabola (ported from gp_Parab.hxx, gp_Parab.cxx).

use crate::error::{Error, Result};
use crate::precision::REAL_LAST;
use crate::{Ax1, Ax2, Lin, Pnt};

/// gp_Parab: apex and plane from an Ax2 (X direction = symmetry axis), focal length.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Parab {
    pub(crate) pos: Ax2,
    pub(crate) focal_length: f64,
}

impl Default for Parab {
    fn default() -> Self {
        Parab { pos: Ax2::default(), focal_length: REAL_LAST }
    }
}

impl_moves!(Parab, [focal_length]);

impl Parab {
    /// gp_Parab(A2, Focal): Err when Focal < 0.
    pub fn new(a2: Ax2, focal: f64) -> Result<Parab> {
        if focal < 0.0 {
            return Err(Error::Construction("gp_Parab() - focal length should be >= 0"));
        }
        Ok(Parab { pos: a2, focal_length: focal })
    }
    /// gp_Parab(D, F): from a directrix and a focus; Err when the focus is on the directrix.
    pub fn from_directrix_focus(d: &Ax1, f: &Pnt) -> Result<Parab> {
        let droite = Lin::new(*d);
        let focal_length = droite.distance(f) / 2.;
        let ax = *droite.normal(f)?.position();
        let ay = *droite.position();
        let dd = *ax.direction();
        let pos = Ax2::new(
            Pnt::new(f.x() - focal_length * dd.x(), f.y() - focal_length * dd.y(), f.z() - focal_length * dd.z()),
            ax.direction().crossed(ay.direction())?,
            *ax.direction(),
        )?;
        Ok(Parab { pos, focal_length })
    }
    #[inline]
    pub fn set_axis(&mut self, a1: &Ax1) -> Result<()> {
        self.pos.set_axis(a1)
    }
    pub fn set_focal(&mut self, f: f64) -> Result<()> {
        if f < 0.0 {
            return Err(Error::Construction("gp_Parab::SetFocal() - focal length should be >= 0"));
        }
        self.focal_length = f;
        Ok(())
    }
    #[inline]
    pub fn set_location(&mut self, p: Pnt) {
        self.pos.set_location(p);
    }
    #[inline]
    pub fn set_position(&mut self, a2: Ax2) {
        self.pos = a2;
    }
    #[inline]
    pub fn axis(&self) -> &Ax1 {
        self.pos.axis()
    }
    /// gp_Parab::Directrix
    pub fn directrix(&self) -> Ax1 {
        let p = self.pos.location();
        let d = self.pos.x_direction();
        let f = self.focal_length;
        Ax1::new(Pnt::new(p.x() - f * d.x(), p.y() - f * d.y(), p.z() - f * d.z()), *self.pos.y_direction())
    }
    #[inline]
    pub fn focal(&self) -> f64 {
        self.focal_length
    }
    /// gp_Parab::Focus
    pub fn focus(&self) -> Pnt {
        let p = self.pos.location();
        let d = self.pos.x_direction();
        let f = self.focal_length;
        Pnt::new(p.x() + f * d.x(), p.y() + f * d.y(), p.z() + f * d.z())
    }
    #[inline]
    pub fn location(&self) -> &Pnt {
        self.pos.location()
    }
    #[inline]
    pub fn parameter(&self) -> f64 {
        2.0 * self.focal_length
    }
    #[inline]
    pub fn position(&self) -> &Ax2 {
        &self.pos
    }
    #[inline]
    pub fn x_axis(&self) -> Ax1 {
        Ax1::new(*self.pos.location(), *self.pos.x_direction())
    }
    #[inline]
    pub fn y_axis(&self) -> Ax1 {
        Ax1::new(*self.pos.location(), *self.pos.y_direction())
    }
}
