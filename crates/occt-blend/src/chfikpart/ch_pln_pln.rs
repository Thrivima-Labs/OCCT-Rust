// Copyright (c) 1995-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_ChPlnPln.{hxx,cxx}`.

use std::f64::consts::FRAC_PI_2;

use occt_geom::geom2d::{Curve2d, Line2d};
use occt_geom::{Curve, Line, Plane, Surface};
use occt_gp::{elclib, elslib, precision, Ax3, Dir, Dir2d, Lin, Lin2d, Pln, Pnt, Pnt2d, Vec3};
use occt_intana::QuadQuadGeo;
use occt_topo::Orientation;

use crate::chfids::{ChFiDSSurfData, ChamfMode};
use crate::chfikpart::fcts::ChFiKPartDS;
use crate::error::Result;

/// Port of `ChFiKPart_MakeChamfer` (plane / plane).
#[allow(clippy::too_many_arguments)]
pub fn make_chamfer_pln_pln(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    mode: ChamfMode,
    pl1: &Pln,
    pl2: &Pln,
    or1: Orientation,
    or2: Orientation,
    the_dis1: f64,
    the_dis2: f64,
    spine: &Lin,
    first: f64,
    of1: Orientation,
) -> Result<bool> {
    let pos1 = pl1.position();
    let mut d1 = pos1.x_direction().crossed(pos1.y_direction())?;
    if or1 == Orientation::Reversed {
        d1.reverse();
    }
    let pos2 = pl2.position();
    let mut d2 = pos2.x_direction().crossed(pos2.y_direction())?;
    if or2 == Orientation::Reversed {
        d2.reverse();
    }

    let l_int = QuadQuadGeo::pln_pln(pl1, pl2, precision::angular(), precision::confusion());
    if !l_int.is_done() {
        return Ok(false);
    }
    let l1 = l_int.line(1)?;
    let fint = elclib::line_parameter(l1.position(), &elclib::line_value(first, spine.position()));
    let p = elclib::line_value(fint, l1.position());

    let lin_ax1 = *spine.direction();
    let mut vec_transl1 = lin_ax1.crossed(&d1)?;
    if vec_transl1.dot(&d2) <= 0.0 {
        vec_transl1.reverse();
    }

    let mut vec_transl2 = lin_ax1.crossed(&d2)?;
    if vec_transl2.dot(&d1) <= 0.0 {
        vec_transl2.reverse();
    }

    let (mut dis1, mut dis2) = (the_dis1, the_dis2);
    let alpha = vec_transl1.angle(&vec_transl2);
    let cos_half_alpha = (alpha / 2.0).cos();
    if mode == ChamfMode::ConstThroatChamfer {
        dis1 = the_dis1 / cos_half_alpha;
        dis2 = dis1;
    } else if mode == ChamfMode::ConstThroatWithPenetrationChamfer {
        let a_dis1 = the_dis1.min(the_dis2);
        let a_dis2 = the_dis1.max(the_dis2);
        let dis1dis1 = a_dis1 * a_dis1;
        let dis2dis2 = a_dis2 * a_dis2;
        let sin_alpha = alpha.sin();
        let cos_alpha = alpha.cos();
        let cotan_alpha = cos_alpha / sin_alpha;
        dis1 = (dis2dis2 - dis1dis1).sqrt() - a_dis1 * cotan_alpha;
        let cos_beta = (1.0 - dis1dis1 / dis2dis2).sqrt() * cos_alpha + a_dis1 / a_dis2 * sin_alpha;
        let full_dist1 = a_dis2 / cos_beta;
        dis2 = full_dist1 - a_dis1 / sin_alpha;
    }
    let _ = FRAC_PI_2;

    let p1 = Pnt::new(
        p.x() + dis1 * vec_transl1.x(),
        p.y() + dis1 * vec_transl1.y(),
        p.z() + dis1 * vec_transl1.z(),
    );
    let p2 = Pnt::new(
        p.x() + dis2 * vec_transl2.x(),
        p.y() + dis2 * vec_transl2.y(),
        p.z() + dis2 * vec_transl2.z(),
    );
    let po = Pnt::new(
        (p1.x() + p2.x()) / 2.0,
        (p1.y() + p2.y()) / 2.0,
        (p1.z() + p2.z()) / 2.0,
    );

    let pp = elclib::line_value(fint + 10.0, l1.position());
    let p22 = Pnt::new(
        pp.x() + dis2 * vec_transl2.x(),
        pp.y() + dis2 * vec_transl2.y(),
        pp.z() + dis2 * vec_transl2.z(),
    );

    let v1 = Dir::new(p2.x() - p1.x(), p2.y() - p1.y(), p2.z() - p1.z())?;
    let v2 = Dir::new(p22.x() - p1.x(), p22.y() - p1.y(), p22.z() - p1.z())?;
    let axis_plan = v1.crossed(&v2)?;

    let xdir = lin_ax1;
    let mut plan_ax3 = Ax3::new(po, axis_plan, xdir)?;
    if plan_ax3.y_direction().dot(&d2) >= 0.0 {
        plan_ax3.y_reverse();
    }

    let gpl = Plane::new(plan_ax3);
    let norplch = gpl
        .pln()
        .position()
        .x_direction()
        .crossed(gpl.pln().position().y_direction())?;
    data.change_surf(dstr.add_surface(Surface::Plane(gpl)));

    let mut norpl = pos1.x_direction().crossed(pos1.y_direction())?;
    let mut norface1 = norpl;
    if of1 == Orientation::Reversed {
        norface1.reverse();
    }

    let dir_ch12 = Dir::from_vec(Vec3::from_points(&p1, &p2))?;
    let mut toreverse = norplch.dot(&norface1) <= 0.0;
    if vec_transl1.dot(&dir_ch12) > 0.0 {
        toreverse = !toreverse;
    }
    *data.change_orientation() = if toreverse {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };

    // Face 1.
    let g_lin_pln1 = Curve::Line(Line::from_lin(&Lin::from_pnt_dir(p1, xdir)));
    let (u, v) = elslib::plane_parameters(pos1, &p1);
    let dir2d_pln = Dir2d::new(xdir.dot(pos1.x_direction()), xdir.dot(pos1.y_direction()))?;
    let g_lin2d_pln1 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(u, v), dir2d_pln)));

    let (u, v) = elslib::plane_parameters(&plan_ax3, &p1);
    let g_lin2d_pln_ch1 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(u, v), Dir2d::DX)));

    let mut toreverse = norplch.dot(&norpl) <= 0.0;
    if vec_transl1.dot(&dir_ch12) > 0.0 {
        toreverse = !toreverse;
    }
    let trans1 = if toreverse {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    let idx1 = dstr.add_curve(Some(g_lin_pln1));
    data.change_interference_on_s1()
        .set_interference(idx1, trans1, Some(g_lin2d_pln1), Some(g_lin2d_pln_ch1));

    // Face 2.
    let g_lin_pln2 = Curve::Line(Line::from_lin(&Lin::from_pnt_dir(p2, xdir)));
    let (u, v) = elslib::plane_parameters(pos2, &p2);
    let dir2d_pln = Dir2d::new(xdir.dot(pos2.x_direction()), xdir.dot(pos2.y_direction()))?;
    let g_lin2d_pln2 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(u, v), dir2d_pln)));

    let (u, v) = elslib::plane_parameters(&plan_ax3, &p2);
    let g_lin2d_pln_ch2 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(u, v), Dir2d::DX)));

    norpl = pos2.x_direction().crossed(pos2.y_direction())?;
    let mut toreverse = norplch.dot(&norpl) <= 0.0;
    if vec_transl2.dot(&dir_ch12) < 0.0 {
        toreverse = !toreverse;
    }
    let trans2 = if toreverse {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };
    let idx2 = dstr.add_curve(Some(g_lin_pln2));
    data.change_interference_on_s2()
        .set_interference(idx2, trans2, Some(g_lin2d_pln2), Some(g_lin2d_pln_ch2));

    Ok(true)
}
