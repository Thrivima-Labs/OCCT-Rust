// Copyright (c) 1994-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_FilPlnCon.{hxx,cxx}`.

use std::f64::consts::{FRAC_PI_2, PI};

use occt_geom::geom2d::{Circle2d, Curve2d, Line2d};
use occt_geom::{Circle, Curve, SphericalSurface, Surface, ToroidalSurface};
use occt_gp::{
    elclib, elslib, precision, Ax22d, Ax3, Circ, Cone, Dir, Dir2d, Lin2d, Pln, Pnt, Pnt2d, Vec2d, Vec3,
};
use occt_intana::QuadQuadGeo;
use occt_topo::Orientation;

use crate::chfids::ChFiDSSurfData;
use crate::chfikpart::fcts::ChFiKPartDS;
use crate::error::Result;

/// Port of `ChFiKPart_MakeFillet` (plane / cone along a circular spine).
#[allow(clippy::too_many_arguments)]
pub fn make_fillet_pln_con(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    pln: &Pln,
    con: &Cone,
    fu: f64,
    lu: f64,
    or1: Orientation,
    or2: Orientation,
    radius: f64,
    spine: &Circ,
    first: f64,
    ofpl: Orientation,
    plandab: bool,
) -> Result<bool> {
    let mut c1sphere = false;
    let pos_pl = pln.position();
    let dpnat = pos_pl.x_direction().crossed(pos_pl.y_direction())?;
    let mut dp = dpnat;
    let mut df = dpnat;
    if or1 == Orientation::Reversed {
        dp.reverse();
    }
    if ofpl == Orientation::Reversed {
        df.reverse();
    }
    let or_raw = *con.location();
    let (u0, v0) = elslib::plane_parameters(pos_pl, &or_raw);
    let c2d_pln = Pnt2d::new(u0, v0);
    let c_pln = elslib::plane_d0(u0, v0, pos_pl);
    let or = Pnt::new(
        c_pln.x() + radius * dp.x(),
        c_pln.y() + radius * dp.y(),
        c_pln.z() + radius * dp.z(),
    );

    let (pt_sp, d_sp) = elclib::circle_d1(first, spine.position(), spine.radius());
    let c_int = QuadQuadGeo::pln_cone(pln, con, precision::angular(), precision::confusion());
    if !c_int.is_done() {
        return Ok(false);
    }
    let c1 = c_int.circle(1)?;
    let pv = elclib::circle_value(elclib::circle_parameter(c1.position(), &pt_sp), c1.position(), c1.radius());
    let dx = Dir::from_vec(Vec3::from_points(&c_pln, &pv))?;
    let dy = Dir::from_vec(d_sp)?;

    let (uc, vc) = elslib::cone_parameters(con.position(), con.ref_radius(), con.semi_angle(), &pv);
    let (_pt_con, vu, vv) = elslib::cone_d1(uc, vc, con.position(), con.ref_radius(), con.semi_angle());
    let mut dc = Dir::from_vec(vu.crossed(&vv))?;
    if or2 == Orientation::Reversed {
        dc.reverse();
    }
    let mut dz = dp;

    let pp_tmp = Pnt::new(pv.x() + dc.x(), pv.y() + dc.y(), pv.z() + dc.z());
    let (up, vp) = elslib::plane_parameters(pos_pl, &pp_tmp);
    let pp_on_pln = elslib::plane_d0(up, vp, pos_pl);
    let ddp = Dir::from_vec(Vec3::from_points(&pv, &pp_on_pln))?;
    let mut ddc = Dir::from_vec(vv)?;
    if ddc.dot(&dp) < 0.0 {
        ddc.reverse();
    }
    let ang = ddp.angle(&ddc);
    let rabio = radius / (ang / 2.0).tan();
    let maxrad = c_pln.distance(&pv);
    let dedans = dx.dot(&dc) <= 0.0;
    let rad = if dedans {
        if !plandab {
            dz.reverse();
        }
        let r = maxrad - rabio;
        if r.abs() <= precision::confusion() {
            c1sphere = true;
        } else if r < 0.0 {
            return Ok(false);
        }
        r
    } else {
        if plandab {
            dz.reverse();
        }
        maxrad + rabio
    };

    let mut fil_ax3 = Ax3::new(or, dz, dx)?;
    if fil_ax3.y_direction().dot(&dy) <= 0.0 {
        fil_ax3.y_reverse();
    }
    if c1sphere {
        let gsph = Surface::Sphere(SphericalSurface::new(fil_ax3, radius)?);
        data.change_surf(dstr.add_surface(gsph));
    } else {
        let gtor = Surface::Torus(ToroidalSurface::new(fil_ax3, rad, radius)?);
        data.change_surf(dstr.add_surface(gtor));
    }

    let mut p = Pnt::new(
        c_pln.x() + rad * dx.x(),
        c_pln.y() + rad * dx.y(),
        c_pln.z() + rad * dx.z(),
    );
    let (v_fil, nor_fil) = if c1sphere {
        // Faithful OCCT quirk (FilPlnCon.cxx:183): uses `rad` (near zero) instead of `radius`.
        let (us, vs) = elslib::sphere_parameters(&fil_ax3, rad, &p);
        let (_, deru, derv) = elslib::sphere_d1(us, vs, &fil_ax3, rad);
        (vs, Dir::from_vec(deru.crossed(&derv))?)
    } else {
        let (ut, mut vt) = elslib::torus_parameters(&fil_ax3, rad, radius, &p);
        let (_, deru, derv) = elslib::torus_d1(ut, vt, &fil_ax3, rad, radius);
        if !plandab && ang < FRAC_PI_2 && dedans {
            vt += 2.0 * PI;
        }
        (vt, Dir::from_vec(deru.crossed(&derv))?)
    };
    let p2d_fil = Pnt2d::new(0.0, v_fil);
    *data.change_orientation() = if nor_fil.dot(&df) <= 0.0 {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };

    // Plane face.
    let mut circ_ax2 = fil_ax3.ax2()?;
    let (g_circ_pln, g_circ2d_pln) = if !c1sphere {
        let (up, vp) = elslib::plane_parameters(pos_pl, &p);
        let p2d_pln = Pnt2d::new(up, vp);
        let d2d = Dir2d::new(
            d_sp.dot(&Vec3::from_xyz(pos_pl.x_direction().xyz())),
            d_sp.dot(&Vec3::from_xyz(pos_pl.y_direction().xyz())),
        )?;
        let ax2d_pln = Ax22d::new(
            c2d_pln,
            Dir2d::from_vec(&Vec2d::from_points(&c2d_pln, &p2d_pln))?,
            d2d,
        );
        let gc2d = Curve2d::Circle(Circle2d::from_ax22d(ax2d_pln, rad)?);
        circ_ax2.set_location(c_pln);
        let gc = Curve::Circle(Circle::new(circ_ax2, rad)?);
        (Some(gc), Some(gc2d))
    } else {
        (None, None)
    };
    let g_lin2d_fil1 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p2d_fil, Dir2d::DX)));
    let toreverse = nor_fil.dot(&dpnat) <= 0.0;
    let trans1 = if (toreverse && plandab) || (!toreverse && !plandab) {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    let idx1 = dstr.add_curve(g_circ_pln);
    if plandab {
        data.change_interference_on_s1()
            .set_interference(idx1, trans1, g_circ2d_pln, Some(g_lin2d_fil1));
    } else {
        data.change_interference_on_s2()
            .set_interference(idx1, trans1, g_circ2d_pln, Some(g_lin2d_fil1));
    }

    // Conic face.
    p = Pnt::new(
        pv.x() + rabio * ddc.x(),
        pv.y() + rabio * ddc.y(),
        pv.z() + rabio * ddc.z(),
    );
    let (v_fil2, nor_fil2) = if c1sphere {
        let (us, vs) = elslib::sphere_parameters(&fil_ax3, radius, &p);
        let (_, deru, derv) = elslib::sphere_d1(us, vs, &fil_ax3, radius);
        (vs, Dir::from_vec(deru.crossed(&derv))?)
    } else {
        let (ut, mut vt) = elslib::torus_parameters(&fil_ax3, rad, radius, &p);
        let (_, deru, derv) = elslib::torus_d1(ut, vt, &fil_ax3, rad, radius);
        if plandab && ang < FRAC_PI_2 && dedans {
            vt += 2.0 * PI;
        }
        (vt, Dir::from_vec(deru.crossed(&derv))?)
    };
    let g_lin2d_fil2 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(0.0, v_fil2), Dir2d::DX)));
    let (mut uc, vc) = elslib::cone_parameters(con.position(), con.ref_radius(), con.semi_angle(), &p);
    let tol = precision::p_confusion();
    let careaboutsens = (lu - fu - 2.0 * PI).abs() < tol;
    if uc >= fu - tol && uc < fu {
        uc = fu;
    }
    if uc <= lu + tol && uc > lu {
        uc = lu;
    }
    if uc < fu || uc > lu {
        uc = elclib::in_period(uc, fu, fu + 2.0 * PI);
    }
    let (_, deru, derv) = elslib::cone_d1(uc, vc, con.position(), con.ref_radius(), con.semi_angle());
    let nor_con = Dir::from_vec(deru.crossed(&derv))?;
    let mut d2d_con = Dir2d::DX;
    if deru.dot(&Vec3::from_xyz(dy.xyz())) < 0.0 {
        d2d_con.reverse();
        if careaboutsens && (fu - uc).abs() < tol {
            uc = lu;
        }
    } else if careaboutsens && (lu - uc).abs() < tol {
        uc = fu;
    }
    let g_lin2d_con = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(uc, vc), d2d_con)));
    let scal = Vec3::from_xyz(dp.xyz()).dot(&Vec3::from_points(&pv, &p));
    let pp = Pnt::new(
        c_pln.x() + scal * dp.x(),
        c_pln.y() + scal * dp.y(),
        c_pln.z() + scal * dp.z(),
    );
    circ_ax2.set_location(pp);
    let g_circ_con = Curve::Circle(Circle::new(circ_ax2, p.distance(&pp))?);
    let toreverse = nor_fil2.dot(&nor_con) <= 0.0;
    let trans2 = if (toreverse && plandab) || (!toreverse && !plandab) {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };
    let idx2 = dstr.add_curve(Some(g_circ_con));
    if plandab {
        data.change_interference_on_s2()
            .set_interference(idx2, trans2, Some(g_lin2d_con), Some(g_lin2d_fil2));
    } else {
        data.change_interference_on_s1()
            .set_interference(idx2, trans2, Some(g_lin2d_con), Some(g_lin2d_fil2));
    }
    Ok(true)
}
