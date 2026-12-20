// Copyright (c) 1994-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_Rotule.{hxx,cxx}`.

use std::f64::consts::FRAC_PI_2;
use std::f64::consts::PI;

use occt_geom::geom2d::{Circle2d, Curve2d, Line2d};
use occt_geom::{Circle, Curve, Surface, ToroidalSurface};
use occt_gp::{elclib, elslib, precision, Ax22d, Ax3, Dir, Dir2d, Lin2d, Pln, Pnt, Pnt2d};
use occt_intana::QuadQuadGeo;
use occt_topo::Orientation;

use crate::chfids::ChFiDSSurfData;
use crate::chfikpart::fcts::ChFiKPartDS;
use crate::error::Result;

/// Port of `ChFiKPart_MakeRotule`.
#[allow(clippy::too_many_arguments)]
pub fn make_rotule(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    pl: &Pln,
    pl1: &Pln,
    pl2: &Pln,
    opl: Orientation,
    opl1: Orientation,
    opl2: Orientation,
    r: f64,
    ofpl: Orientation,
) -> Result<bool> {
    let pos = pl.position();
    let dpl_nat = pos.x_direction().crossed(pos.y_direction())?;
    let mut dpl = dpl_nat;
    let mut dfpl = dpl_nat;
    if opl == Orientation::Reversed {
        dpl.reverse();
    }
    if ofpl == Orientation::Reversed {
        dfpl.reverse();
    }
    let pos1 = pl1.position();
    let mut dpl1 = pos1.x_direction().crossed(pos1.y_direction())?;
    if opl1 == Orientation::Reversed {
        dpl1.reverse();
    }
    let pos2 = pl2.position();
    let mut dpl2 = pos2.x_direction().crossed(pos2.y_direction())?;
    if opl2 == Orientation::Reversed {
        dpl2.reverse();
    }

    let alpha = dpl1.angle(&dpl2);
    let l_int = QuadQuadGeo::pln_pln(pl1, pl2, precision::angular(), precision::confusion());
    if !l_int.is_done() {
        return Ok(false);
    }
    let l1 = l_int.line(1)?;
    let pcirc = elclib::line_value(elclib::line_parameter(l1.position(), pl.location()), l1.position());
    let ptor = Pnt::new(
        pcirc.x() + r * dpl.x(),
        pcirc.y() + r * dpl.y(),
        pcirc.z() + r * dpl.z(),
    );

    let mut ppos = Ax3::new(ptor, dpl.reversed(), dpl1)?;
    if ppos.y_direction().dot(&dpl2) < 0.0 {
        ppos.y_reverse();
    }
    let gtor = Surface::Torus(ToroidalSurface::new(ppos, r, r)?);
    data.change_surf(dstr.add_surface(gtor));

    let (mut pp, du, dv) = elslib::torus_d1(0.0, FRAC_PI_2, &ppos, r, r);
    let drot = Dir::from_vec(du.crossed(&dv))?;
    let reversecur = drot.dot(&dpl_nat) <= 0.0;
    let reversefil = drot.dot(&dfpl) <= 0.0;
    *data.change_orientation() = if reversefil {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };

    let mut circ_ax2 = ppos.ax2()?;
    circ_ax2.set_location(pcirc);
    let gc = Curve::Circle(Circle::new(circ_ax2, r)?);
    let (u, v) = elslib::plane_parameters(pl.position(), &pcirc);
    let p2dcirc = Pnt2d::new(u, v);
    let dx2d = Dir2d::new(dpl1.dot(pos.x_direction()), dpl1.dot(pos.y_direction()))?;
    let dy2d = Dir2d::new(
        ppos.y_direction().dot(pos.x_direction()),
        ppos.y_direction().dot(pos.y_direction()),
    )?;
    let circ2dax = Ax22d::new(p2dcirc, dx2d, dy2d);
    let gc2d = Curve2d::Circle(Circle2d::from_ax22d(circ2dax, r)?);
    let gl2d = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(0.0, FRAC_PI_2), Dir2d::DX)));
    let trans = if reversecur {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    let c_idx1 = dstr.add_curve(Some(gc));
    data.change_interference_on_s1()
        .set_interference(c_idx1, trans, Some(gc2d), Some(gl2d));

    let gl2dcoin = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(0.0, PI), Dir2d::DX)));
    let c_idx2 = dstr.add_curve(None);
    data.change_interference_on_s2()
        .set_interference(c_idx2, trans, None, Some(gl2dcoin));

    data.vertex_mut(true, 1).set_point(pp);
    pp = elslib::torus_d0(alpha, FRAC_PI_2, &ppos, r, r);
    data.vertex_mut(false, 1).set_point(pp);
    data.change_interference_on_s1().set_first_parameter(0.0);
    data.change_interference_on_s1().set_last_parameter(alpha);
    data.change_interference_on_s2().set_first_parameter(0.0);
    data.change_interference_on_s2().set_last_parameter(alpha);
    Ok(true)
}
