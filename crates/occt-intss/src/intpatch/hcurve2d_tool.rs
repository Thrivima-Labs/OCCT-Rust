//! Port of IntPatch_HCurve2dTool.hxx/.lxx/.cxx: static access to an Adaptor2d_Curve2d for the IntPatch
//! templates. The accessors are the `Curve2dAdaptor` methods themselves; NbSamples is the one with logic.

use crate::adaptor::hsurface_tool::real_to_int_x86;
use crate::adaptor::HCurve2d;
use crate::Result;
use occt_geom::CurveType;

/// IntPatch_HCurve2dTool::NbSamples(C, U0, U1): 2 for a line, 3 + poles for a Bezier, knots x degree scaled to
/// [U0, U1] for a B-spline (at least 2), 25 otherwise; at most 50.
pub fn nb_samples(c: &HCurve2d, u0: f64, u1: f64) -> Result<i32> {
    let mut nbs: f64;
    match c.get_type() {
        CurveType::Line => return Ok(2),
        CurveType::BezierCurve => nbs = (3 + c.nb_poles()?) as f64,
        CurveType::BSplineCurve => {
            nbs = c.nb_knots()? as f64;
            nbs *= c.degree()? as f64;
            nbs *= u1 - u0;
            nbs /= c.last_parameter() - c.first_parameter();
            if nbs < 2.0 {
                nbs = 2.0;
            }
        }
        _ => return Ok(25),
    }
    if nbs > 50.0 {
        return Ok(50);
    }
    Ok(real_to_int_x86(nbs))
}
