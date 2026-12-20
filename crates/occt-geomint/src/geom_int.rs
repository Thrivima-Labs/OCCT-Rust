//! Port of GeomInt.cxx and GeomInt_ParameterAndOrientation.cxx.

use occt_topo::top_abs::Orientation;

/// C `modf(x, &intpart)`: returns fractional part and sets integer part (truncation toward zero).
#[inline]
fn modf(x: f64) -> (f64, f64) {
    let i = x.trunc();
    (x - i, i)
}

/// GeomInt::AdjustPeriodic(thePar, theParMin, theParMax, thePeriod, theNewPar, theOffset, theEps).
/// Returns `(adjusted, new_par, offset)`.
pub fn adjust_periodic(par: f64, par_min: f64, par_max: f64, period: f64, eps: f64) -> (bool, f64, f64) {
    let mut offset = 0.0;
    let mut new_par = par;
    let b_min = par_min - par > eps;
    let b_max = par - par_max > eps;
    if b_min || b_max {
        let dp = if b_min { par_max - par } else { par_min - par };
        let (_, nb_per) = modf(dp / period);
        offset = nb_per * period;
        new_par += offset;
    }
    (offset > 0.0, new_par, offset)
}

/// GeomInt_ParameterAndOrientation
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ParameterAndOrientation {
    prm: f64,
    or1: Orientation,
    or2: Orientation,
}

impl Default for ParameterAndOrientation {
    fn default() -> Self {
        ParameterAndOrientation {
            prm: 0.0,
            or1: Orientation::Forward,
            or2: Orientation::Forward,
        }
    }
}

impl ParameterAndOrientation {
    pub fn new(prm: f64, or1: Orientation, or2: Orientation) -> Self {
        ParameterAndOrientation { prm, or1, or2 }
    }
    pub fn set_orientation1(&mut self, or1: Orientation) {
        self.or1 = or1;
    }
    pub fn set_orientation2(&mut self, or2: Orientation) {
        self.or2 = or2;
    }
    pub fn parameter(&self) -> f64 {
        self.prm
    }
    pub fn orientation1(&self) -> Orientation {
        self.or1
    }
    pub fn orientation2(&self) -> Orientation {
        self.or2
    }
}
