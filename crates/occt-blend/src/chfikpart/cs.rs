// Copyright (c) 1994-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_CS.{hxx,cxx}`.

use occt_brepadaptor::SurfaceAdaptor;
use occt_gp::{elclib, Ax2, Ax3, Circ, Cylinder, Dir, Pnt, Pnt2d, Vec3};

use crate::error::Result;

/// Port of `ChFiKPart_CornerSpine`.
/// Returns `(cyl, circ, first, last)`.
pub fn corner_spine(
    s1: &SurfaceAdaptor,
    s2: &SurfaceAdaptor,
    p1s1: Pnt2d,
    p1s2: Pnt2d,
    p2s2: Pnt2d,
    r: f64,
) -> Result<(Cylinder, Circ, f64, f64)> {
    let binding = s1.plane()?;
    let ax = binding.position();
    let v1 = Vec3::from_xyz(ax.x_direction().xyz());
    let v2 = Vec3::from_xyz(ax.y_direction().xyz());
    let occt_geom::SurfD1 { p, d1u: du, d1v: dv } = s2.d1(p1s2.x(), p1s2.y())?;
    let p_s1 = s1.value(p1s1.x(), p1s1.y())?;
    let v_raw = Vec3::from_points(&p, &p_s1);
    let mut v = v1.multiplied(v_raw.dot(&v1)).added(&v2.multiplied(v_raw.dot(&v2)));
    v.normalize()?;
    let p2 = s2.value(p2s2.x(), p2s2.y())?;
    let vorien = Vec3::from_points(&p, &p2);
    let mut dx = Dir::from_vec(v)?;
    let cent = if v.dot(&vorien) >= 0.0 {
        dx.reverse();
        Pnt::new(p.x() + r * v.x(), p.y() + r * v.y(), p.z() + r * v.z())
    } else {
        Pnt::new(p.x() - r * v.x(), p.y() - r * v.y(), p.z() - r * v.z())
    };
    let dy_raw = Dir::from_vec(Vec3::from_points(&cent, &p2))?;
    let dy = dx.crossed(&dy_raw)?.crossed(&dx)?;
    let n_circ = dx.crossed(&dy)?;
    let circ_ax2 = Ax2::new(cent, n_circ, dx)?;
    let mut cyl_ax3 = Ax3::from_ax2(&circ_ax2);
    if du.crossed(&dv).dot(&Vec3::from_xyz(dx.xyz())) < 0.0 {
        cyl_ax3.z_reverse();
    }
    let first = 0.0;
    let last = elclib::circle_parameter(&circ_ax2, &p2);
    let circ = Circ::new(circ_ax2, r)?;
    let cyl = Cylinder::new(cyl_ax3, r)?;
    Ok((cyl, circ, first, last))
}
