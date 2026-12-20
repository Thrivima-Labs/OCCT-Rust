//! Port of GeomAPI_IntSS.hxx and GeomAPI_IntSS.lxx.

use crate::error::Result;
use crate::int_ss::IntSS;
use occt_geom::{HCurve, HSurface};

/// GeomAPI_IntSS
#[derive(Default)]
pub struct GeomApiIntSS {
    intersec: IntSS,
}

impl GeomApiIntSS {
    pub fn new() -> Self {
        GeomApiIntSS { intersec: IntSS::new() }
    }

    pub fn from_surfaces(s1: &HSurface, s2: &HSurface, tol: f64) -> Result<Self> {
        let mut s = Self::new();
        s.perform(s1, s2, tol)?;
        Ok(s)
    }

    pub fn perform(&mut self, s1: &HSurface, s2: &HSurface, tol: f64) -> Result<()> {
        self.intersec.perform(s1, s2, tol, true, false, false)
    }

    pub fn is_done(&self) -> bool {
        self.intersec.is_done()
    }

    pub fn nb_lines(&self) -> usize {
        self.intersec.nb_lines()
    }

    pub fn line(&self, index: usize) -> Result<&HCurve> {
        self.intersec.line(index)
    }

    pub fn inner(&self) -> &IntSS {
        &self.intersec
    }
}
