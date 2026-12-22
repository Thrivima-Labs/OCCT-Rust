// Copyright (c) 1994-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_FilPlnPln.{hxx,cxx}`.

use occt_geom::geom2d::{Curve2d, Line2d};
use occt_geom::{Curve, CylindricalSurface, Line, Surface};
use occt_gp::{elclib, elslib, precision, Ax3, Dir, Dir2d, Lin, Lin2d, Pln, Pnt, Pnt2d, Vec3};
use occt_intana::QuadQuadGeo;
use occt_topo::Orientation;

use crate::chfids::ChFiDSSurfData;
use crate::chfikpart::fcts::ChFiKPartDS;
use crate::error::Result;

/// Port of `ChFiKPart_MakeFillet` (plane / plane).
#[allow(clippy::too_many_arguments)]
pub fn make_fillet_pln_pln(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    pl1: &Pln,
    pl2: &Pln,
    or1: Orientation,
    or2: Orientation,
    radius: f64,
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
    let pv = elclib::line_value(
        elclib::line_parameter(l1.position(), &elclib::line_value(first, spine.position())),
        l1.position(),
    );
    let axis_cylinder = *spine.direction();
    let ang = d1.angle(&d2);
    let v = Vec3::from_xyz(d1.xyz()).added(&Vec3::from_xyz(d2.xyz()));
    let s = Dir::from_vec(v)?;
    let fac = radius / occt_libm::cos(ang / 2.0);
    let c = Pnt::new(
        pv.x() + fac * s.x(),
        pv.y() + fac * s.y(),
        pv.z() + fac * s.z(),
    );
    let xdir = d1.reversed();
    let mut cyl_ax3 = Ax3::new(c, axis_cylinder, xdir)?;
    if cyl_ax3.y_direction().dot(&d2) >= 0.0 {
        cyl_ax3.y_reverse();
    }
    let gcyl = Surface::Cylinder(CylindricalSurface::new(cyl_ax3, radius)?);
    data.change_surf(dstr.add_surface(gcyl));

    let (p, deru, derv) = elslib::cylinder_d1(0.0, 0.0, &cyl_ax3, radius);
    let norcyl = Dir::from_vec(deru.crossed(&derv))?;
    let norpl = pos1.x_direction().crossed(pos1.y_direction())?;
    let mut norface = norpl;
    if of1 == Orientation::Reversed {
        norface.reverse();
    }
    *data.change_orientation() = if norcyl.dot(&norface) <= 0.0 {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };

    // Face 1.
    let (u, v) = elslib::plane_parameters(pos1, &p);
    let p2d_pln = Pnt2d::new(u, v);
    let dir2d_pln = Dir2d::new(
        axis_cylinder.dot(pos1.x_direction()),
        axis_cylinder.dot(pos1.y_direction()),
    )?;
    let g_lin2d_pln1 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p2d_pln, dir2d_pln)));
    let g_lin_pln1 = Curve::Line(Line::from_lin(&Lin::from_pnt_dir(p, axis_cylinder)));
    let g_lin2d_cyl1 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DY)));
    let trans1 = if norcyl.dot(&norpl) <= 0.0 {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };
    let idx1 = dstr.add_curve(Some(g_lin_pln1));
    data.change_interference_on_s1()
        .set_interference(idx1, trans1, Some(g_lin2d_pln1), Some(g_lin2d_cyl1));

    // Face 2.
    let (p2, deru, derv) = elslib::cylinder_d1(ang, 0.0, &cyl_ax3, radius);
    let norcyl = Dir::from_vec(deru.crossed(&derv))?;
    let norpl = pos2.x_direction().crossed(pos2.y_direction())?;
    let toreverse = norcyl.dot(&norpl) <= 0.0;
    let (u, v) = elslib::plane_parameters(pos2, &p2);
    let p2d_pln = Pnt2d::new(u, v);
    let dir2d_pln = Dir2d::new(
        axis_cylinder.dot(pos2.x_direction()),
        axis_cylinder.dot(pos2.y_direction()),
    )?;
    let g_lin2d_pln2 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p2d_pln, dir2d_pln)));
    let g_lin_pln2 = Curve::Line(Line::from_lin(&Lin::from_pnt_dir(p2, axis_cylinder)));
    let g_lin2d_cyl2 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(ang, 0.0), Dir2d::DY)));
    let trans2 = if toreverse {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    let idx2 = dstr.add_curve(Some(g_lin_pln2));
    data.change_interference_on_s2()
        .set_interference(idx2, trans2, Some(g_lin2d_pln2), Some(g_lin2d_cyl2));
    Ok(true)
}
