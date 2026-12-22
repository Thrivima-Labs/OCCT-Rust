// Copyright (c) 1995-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_ChPlnCon.{hxx,cxx}`.

use std::f64::consts::FRAC_PI_2;

use occt_gp::{elclib, elslib, precision, Circ, Cone, Dir, Pln};
use occt_topo::Orientation;

use crate::chfids::{ChFiDSSurfData, ChamfMode};
use crate::chfikpart::ch_asym_pln_con::make_ch_asym_pln_con;
use crate::chfikpart::fcts::ChFiKPartDS;
use crate::error::Result;

/// Port of `ChFiKPart_MakeChamfer` (plane / cone, circular spine).
#[allow(clippy::too_many_arguments)]
pub fn make_chamfer_pln_con(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    mode: ChamfMode,
    pln: &Pln,
    con: &Cone,
    fu: f64,
    lu: f64,
    or1: Orientation,
    or2: Orientation,
    the_dis1: f64,
    the_dis2: f64,
    spine: &Circ,
    first: f64,
    ofpl: Orientation,
    plandab: bool,
) -> Result<bool> {
    let angcon = con.semi_angle();

    let (mut dis1, mut dis2) = (the_dis1, the_dis2);
    let alpha = FRAC_PI_2 - angcon;
    let cos_half_alpha = occt_libm::cos(alpha / 2.0);
    if mode == ChamfMode::ConstThroatChamfer {
        dis1 = the_dis1 / cos_half_alpha;
        dis2 = dis1;
    } else if mode == ChamfMode::ConstThroatWithPenetrationChamfer {
        let a_dis1 = the_dis1.min(the_dis2);
        let a_dis2 = the_dis1.max(the_dis2);
        let dis1dis1 = a_dis1 * a_dis1;
        let dis2dis2 = a_dis2 * a_dis2;
        let (sin_alpha, cos_alpha) = occt_libm::sin_cos(alpha);
        let cotan_alpha = cos_alpha / sin_alpha;
        dis1 = (dis2dis2 - dis1dis1).sqrt() - a_dis1 * cotan_alpha;
        let cos_beta = (1.0 - dis1dis1 / dis2dis2).sqrt() * cos_alpha + a_dis1 / a_dis2 * sin_alpha;
        let full_dist1 = a_dis2 / cos_beta;
        dis2 = full_dist1 - a_dis1 / sin_alpha;
    }

    let sincon = occt_libm::sin(angcon).abs();
    let pos_pl = pln.position();
    let mut dpl = pos_pl.x_direction().crossed(pos_pl.y_direction())?;
    if or1 == Orientation::Reversed {
        dpl.reverse();
    }

    let or_pt = *con.location();
    let (u, v) = elslib::plane_parameters(pos_pl, &or_pt);
    let _or_pt = elslib::plane_value(u, v, pos_pl);

    let (pt_sp, _dsp) = elclib::circle_d1(first, spine.position(), spine.radius());
    let (u, v) = elslib::cone_parameters(con.position(), con.ref_radius(), con.semi_angle(), &pt_sp);
    let (_pt_con, deru, derv) = elslib::cone_d1(u, v, con.position(), con.ref_radius(), con.semi_angle());
    let mut dcon = Dir::from_vec(deru.crossed(&derv))?;
    if or2 == Orientation::Reversed {
        dcon.reverse();
    }

    let ouvert = dpl.dot(&dcon) >= 0.0;
    let angle = if !ouvert {
        if (dis1 - dis2 * sincon).abs() > precision::confusion() {
            let abscos = (dis2 - dis1 * sincon).abs();
            ((dis1 * occt_libm::cos(angcon)) / abscos).atan()
        } else {
            angcon
        }
    } else {
        ((dis1 * occt_libm::cos(angcon)) / (dis2 + dis1 * sincon)).atan()
    };

    make_ch_asym_pln_con(
        dstr, data, pln, con, fu, lu, or1, or2, dis2, angle, spine, first, ofpl, plandab, false,
    )
}
