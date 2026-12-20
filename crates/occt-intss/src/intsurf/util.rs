//! Port of IntSurf.hxx/.cxx: IntSurf::MakeTransition and IntSurf::SetPeriod.

use super::transition::{Situation, Transition, TypeTrans};
use crate::adaptor::Surface;
use crate::Result;
use occt_gp::precision;
use occt_gp::{Dir, Vec3};

/// IntSurf::MakeTransition(TgFirst, TgSecond, Normal) -> (TFirst, TSecond). The transitions are updated in
/// place as in OCCT (SetValue keeps the fields a given form does not set).
pub fn make_transition(
    tg_first: &Vec3,
    tg_second: &Vec3,
    normale: &Dir,
    t_first: &mut Transition,
    t_second: &mut Transition,
) {
    let pvect = tg_second.crossed(tg_first);
    let n_tg_second = tg_second.magnitude();
    let n_tg_first = tg_first.magnitude();
    let n_tg_second_n_tg_first_angular = n_tg_second * n_tg_first * precision::angular();
    if n_tg_first <= precision::confusion() {
        t_first.set_value_type(true, TypeTrans::Undecided);
        t_second.set_value_type(true, TypeTrans::Undecided);
    } else if n_tg_second <= precision::confusion() || pvect.magnitude() <= n_tg_second_n_tg_first_angular {
        t_first.set_value_touch(true, Situation::Unknown, tg_first.dot(tg_second) < 0.0);
        t_second.set_value_touch(true, Situation::Unknown, tg_first.dot(tg_second) < 0.0);
    } else {
        let mut yu = pvect.dot(&Vec3::from_dir(normale));
        yu /= n_tg_second * n_tg_first;
        if yu > 0.0001 {
            t_first.set_value_type(false, TypeTrans::In);
            t_second.set_value_type(false, TypeTrans::Out);
        } else if yu < -0.0001 {
            t_first.set_value_type(false, TypeTrans::Out);
            t_second.set_value_type(false, TypeTrans::In);
        } else {
            t_first.set_value_type(true, TypeTrans::Undecided);
            t_second.set_value_type(true, TypeTrans::Undecided);
        }
    }
}

/// IntSurf::SetPeriod: [U period of S1, V period of S1, U of S2, V of S2], 0 where not periodic.
pub fn set_period(first: &Surface, second: &Surface) -> Result<[f64; 4]> {
    Ok([
        if first.is_u_periodic()? { first.u_period()? } else { 0.0 },
        if first.is_v_periodic()? { first.v_period()? } else { 0.0 },
        if second.is_u_periodic()? { second.u_period()? } else { 0.0 },
        if second.is_v_periodic()? { second.v_period()? } else { 0.0 },
    ])
}
