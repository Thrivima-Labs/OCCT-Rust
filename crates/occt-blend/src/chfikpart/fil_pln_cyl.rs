// Copyright (c) 1994-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_FilPlnCyl.{hxx,cxx}`.

use std::f64::consts::{FRAC_PI_2, PI};

use occt_geom::geom2d::{Circle2d, Curve2d, Line2d};
use occt_geom::{Circle, Curve, CylindricalSurface, Line, SphericalSurface, Surface, ToroidalSurface};
use occt_gp::{
    elclib, elslib, precision, Ax22d, Ax3, Circ, Cylinder, Dir, Dir2d, Lin, Lin2d, Pln,
    Pnt, Pnt2d, Vec2d, Vec3,
};
use occt_intana::QuadQuadGeo;
use occt_topo::Orientation;

use crate::chfids::ChFiDSSurfData;
use crate::chfikpart::fcts::{in_period, ChFiKPartDS};
use crate::error::Result;

fn reverse_ori(o: Orientation) -> Orientation {
    match o {
        Orientation::Forward => Orientation::Reversed,
        Orientation::Reversed => Orientation::Forward,
        other => other,
    }
}

/// Port of `ChFiKPart_MakeFillet` (plane / cylinder along a line spine).
#[allow(clippy::too_many_arguments)]
pub fn make_fillet_pln_cyl_lin(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    pln: &Pln,
    cyl: &Cylinder,
    fu: f64,
    lu: f64,
    or1: Orientation,
    or2: Orientation,
    radius: f64,
    spine: &Lin,
    first: f64,
    ofpl: Orientation,
    plandab: bool,
) -> Result<bool> {
    let ax_pln = pln.position();
    let nor_pln = ax_pln.x_direction().crossed(ax_pln.y_direction())?;
    let mut nor_f = nor_pln;
    let ax_cyl = cyl.position();
    if or1 == Orientation::Reversed {
        nor_f.reverse();
    }
    let plan_offset = pln.translated(&Vec3::from_xyz(nor_f.xyz()).multiplied(radius));

    let mut r_off = cyl.radius();
    if (or2 == Orientation::Forward && cyl.direct())
        || (or2 == Orientation::Reversed && !cyl.direct())
    {
        r_off += radius;
    } else if radius < r_off {
        r_off -= radius;
    } else {
        return Ok(false);
    }
    let cyl_offset = Cylinder::new(*cyl.position(), r_off)?;
    let l_int = QuadQuadGeo::pln_cylinder(
        &plan_offset,
        &cyl_offset,
        precision::angular(),
        precision::confusion(),
        0.0,
    );
    if !l_int.is_done() {
        return Ok(false);
    }
    let or_spine = elclib::line_value(first, spine.position());
    let l1 = l_int.line(1)?;
    let mut dir_fillet = *l1.direction();
    let p1 = elclib::line_value(elclib::line_parameter(l1.position(), &or_spine), l1.position());
    let or_fillet = if l_int.nb_solutions()? == 2 {
        let l2 = l_int.line(2)?;
        let p2 = elclib::line_value(elclib::line_parameter(l2.position(), &or_spine), l2.position());
        if p1.square_distance(&or_spine) < p2.square_distance(&or_spine) {
            p1
        } else {
            p2
        }
    } else {
        p1
    };

    if dir_fillet.dot(spine.direction()) < 0.0 {
        dir_fillet.reverse();
    }

    let (mut u_on_cyl, v_on_cyl) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &or_fillet);
    let tesp = precision::confusion();
    if u_on_cyl < fu - tesp || u_on_cyl > lu + tesp {
        u_on_cyl = elclib::in_period(u_on_cyl, fu, fu + 2.0 * PI);
    }
    let (u_on_pln, v_on_pln) = elslib::plane_parameters(ax_pln, &or_fillet);

    let (x_dir, other_dir) = if plandab {
        let p_cyl = elslib::cylinder_d0(u_on_cyl, v_on_cyl, cyl.position(), cyl.radius());
        (
            Vec3::from_xyz(nor_f.reversed().xyz()),
            Vec3::from_points(&or_fillet, &p_cyl).normalized()?,
        )
    } else {
        let p_cyl = elslib::cylinder_d0(u_on_cyl, v_on_cyl, cyl.position(), cyl.radius());
        (
            Vec3::from_points(&or_fillet, &p_cyl).normalized()?,
            Vec3::from_xyz(nor_f.reversed().xyz()),
        )
    };
    let mut ax_fil = Ax3::new(or_fillet, dir_fillet, Dir::from_vec(x_dir)?)?;
    if x_dir.crossed(&other_dir).dot(&Vec3::from_xyz(dir_fillet.xyz())) < 0.0 {
        ax_fil.y_reverse();
    }
    let fillet = Surface::Cylinder(CylindricalSurface::new(ax_fil, radius)?);
    data.change_surf(dstr.add_surface(fillet));

    // Edge plane-Fillet.
    let v_pln_2d = Dir2d::new(
        dir_fillet.dot(ax_pln.x_direction()),
        dir_fillet.dot(ax_pln.y_direction()),
    )?;
    let lin2d_pln = Lin2d::new(Pnt2d::new(u_on_pln, v_on_pln), v_pln_2d);
    let p_on_pln = elslib::plane_d0(u_on_pln, v_on_pln, ax_pln);
    let c3d = Lin::from_pnt_dir(p_on_pln, dir_fillet);
    let (mut u_on_fillet, v) = elslib::cylinder_parameters(&ax_fil, radius, &p_on_pln);
    if u_on_fillet > PI {
        u_on_fillet = 0.0;
    }
    let l_on_fillet = Lin2d::new(Pnt2d::new(u_on_fillet, v), Dir2d::DY);
    let l3d = Curve::Line(Line::from_lin(&c3d));
    let l_fac = Curve2d::Line(Line2d::from_lin2d(&lin2d_pln));
    let l_fil = Curve2d::Line(Line2d::from_lin2d(&l_on_fillet));
    let (_p, deru, derv) = elslib::cylinder_d1(u_on_fillet, v, &ax_fil, radius);
    let nor_fil = Dir::from_vec(deru.crossed(&derv))?;
    let toreverse = nor_fil.dot(&nor_pln) <= 0.0;
    *data.change_orientation() = if toreverse { reverse_ori(ofpl) } else { ofpl };

    let trans1 = if (toreverse && plandab) || (!toreverse && !plandab) {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };
    let idx1 = dstr.add_curve(Some(l3d));
    if plandab {
        data.change_interference_on_s1()
            .set_interference(idx1, trans1, Some(l_fac), Some(l_fil));
    } else {
        data.change_interference_on_s2()
            .set_interference(idx1, trans1, Some(l_fac), Some(l_fil));
    }

    // Edge cylinder-Fillet.
    let mut dpc = Dir2d::DY;
    if dir_fillet.dot(ax_cyl.direction()) < 0.0 {
        dpc.reverse();
    }
    let lin2d_cyl = Lin2d::new(Pnt2d::new(u_on_cyl, v_on_cyl), dpc);
    let p_on_cyl = elslib::cylinder_d0(u_on_cyl, v_on_cyl, ax_cyl, cyl.radius());
    let c3d = Lin::from_pnt_dir(p_on_cyl, dir_fillet);
    let (mut u_on_fillet, v) = elslib::cylinder_parameters(&ax_fil, radius, &p_on_cyl);
    if u_on_fillet > PI {
        u_on_fillet = 0.0;
    }
    let l_on_fillet = Lin2d::new(Pnt2d::new(u_on_fillet, v), Dir2d::DY);
    let l3d = Curve::Line(Line::from_lin(&c3d));
    let l_fac = Curve2d::Line(Line2d::from_lin2d(&lin2d_cyl));
    let l_fil = Curve2d::Line(Line2d::from_lin2d(&l_on_fillet));
    let (_p, deru, derv) = elslib::cylinder_d1(u_on_fillet, v, &ax_fil, radius);
    let nor_fil = Dir::from_vec(deru.crossed(&derv))?;
    let (_p, deru, derv) = elslib::cylinder_d1(u_on_cyl, v_on_cyl, ax_cyl, cyl.radius());
    let nor_cyl = Dir::from_vec(deru.crossed(&derv))?;
    let toreverse = nor_fil.dot(&nor_cyl) <= 0.0;
    let trans2 = if (toreverse && plandab) || (!toreverse && !plandab) {
        Orientation::Forward
    } else {
        Orientation::Reversed
    };
    let idx2 = dstr.add_curve(Some(l3d));
    if plandab {
        data.change_interference_on_s2()
            .set_interference(idx2, trans2, Some(l_fac), Some(l_fil));
    } else {
        data.change_interference_on_s1()
            .set_interference(idx2, trans2, Some(l_fac), Some(l_fil));
    }
    Ok(true)
}

/// Port of `ChFiKPart_MakeFillet` (plane / cylinder along a circular spine).
#[allow(clippy::too_many_arguments)]
pub fn make_fillet_pln_cyl_circ(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    pln: &Pln,
    cyl: &Cylinder,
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
    let or_raw = *cyl.location();
    let (u0, v0) = elslib::plane_parameters(pos_pl, &or_raw);
    let c2d_pln = Pnt2d::new(u0, v0);
    let c_pln = elslib::plane_d0(u0, v0, pos_pl);
    let or = Pnt::new(
        c_pln.x() + radius * dp.x(),
        c_pln.y() + radius * dp.y(),
        c_pln.z() + radius * dp.z(),
    );

    let acote = 1.0e-7;
    let (mut pt_sp, mut d_sp) = elclib::circle_d1(first, spine.position(), spine.radius());
    let (mut u, v) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &pt_sp);
    if u.abs() < acote || (u - 2.0 * PI).abs() < acote {
        let (pt_sp2, _) = elclib::circle_d1(first + 0.2, spine.position(), spine.radius());
        let (u2, _) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &pt_sp2);
        if (u2 - u).abs() > PI {
            u = 2.0 * PI - u;
            pt_sp = elslib::cylinder_d0(u, v, cyl.position(), cyl.radius());
            let pr = elclib::circle_parameter(spine.position(), &pt_sp);
            let (_, d_sp_new) = elclib::circle_d1(pr, spine.position(), spine.radius());
            d_sp = d_sp_new;
        }
    }
    let dx_raw = Dir::from_vec(Vec3::from_points(&or, &pt_sp))?;
    let dx = dp.crossed(&dx_raw.crossed(&dp)?)?;
    let dy = Dir::from_vec(d_sp)?;
    let (_pt_cyl, vu, vv) = elslib::cylinder_d1(u, v, cyl.position(), cyl.radius());
    let mut dc = Dir::from_vec(vu.crossed(&vv))?;
    if or2 == Orientation::Reversed {
        dc.reverse();
    }
    let mut dz = dp;
    let cylrad = cyl.radius();
    let dedans = dx.dot(&dc) <= 0.0;
    let rad = if dedans {
        if !plandab {
            dz.reverse();
        }
        let r = cylrad - radius;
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
        cylrad + radius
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
    let u_fil = 0.0;
    let v_fil = if (dedans && plandab) || (!dedans && !plandab) {
        if c1sphere {
            -FRAC_PI_2
        } else {
            3.0 * FRAC_PI_2
        }
    } else {
        FRAC_PI_2
    };
    let mut nor_fil = if c1sphere {
        let _ = elslib::sphere_d1(u_fil, v_fil, &fil_ax3, cylrad);
        let mut nf = fil_ax3.x_direction().crossed(fil_ax3.y_direction())?;
        if v_fil < 0.0 {
            nf.reverse();
        }
        nf
    } else {
        let (_, deru, derv) = elslib::torus_d1(u_fil, v_fil, &fil_ax3, rad, radius);
        Dir::from_vec(deru.crossed(&derv))?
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
        let (up, vp) = elslib::plane_parameters(pos_pl, &p);
        let p2d_pln = Pnt2d::new(up, vp);
        let pbid = Pnt2d::new(0.0, 0.0);
        if plandab {
            data.set_2d_points(p2d_pln, p2d_pln, pbid, pbid);
        } else {
            data.set_2d_points(pbid, pbid, p2d_pln, p2d_pln);
        }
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

    // Cylindrical face.
    p = Pnt::new(
        or.x() + cylrad * dx.x(),
        or.y() + cylrad * dx.y(),
        or.z() + cylrad * dx.z(),
    );
    let v_fil2 = if dedans {
        if plandab && !c1sphere {
            2.0 * PI
        } else {
            0.0
        }
    } else {
        PI
    };
    let p2d_fil2 = Pnt2d::new(0.0, v_fil2);
    nor_fil = if c1sphere {
        let (_, deru, derv) = elslib::sphere_d1(0.0, v_fil2, &fil_ax3, cylrad);
        Dir::from_vec(deru.crossed(&derv))?
    } else {
        let (_, deru, derv) = elslib::torus_d1(0.0, v_fil2, &fil_ax3, rad, radius);
        Dir::from_vec(deru.crossed(&derv))?
    };
    let g_lin2d_fil2 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p2d_fil2, Dir2d::DX)));
    let (mut uc, vc) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &p);
    let tol = precision::p_confusion();
    let careaboutsens = (lu - fu - 2.0 * PI).abs() < tol;
    if uc >= fu - tol && uc < fu {
        uc = fu;
    }
    if uc <= lu + tol && uc > lu {
        uc = lu;
    }
    if uc < fu || uc > lu {
        uc = in_period(uc, fu, fu + 2.0 * PI, tol);
    }
    let (_, deru, derv) = elslib::cylinder_d1(uc, vc, cyl.position(), cyl.radius());
    let norcyl = Dir::from_vec(deru.crossed(&derv))?;
    let mut d2d_cyl = Dir2d::DX;
    if deru.dot(&Vec3::from_xyz(dy.xyz())) < 0.0 {
        d2d_cyl.reverse();
        if careaboutsens && (fu - uc).abs() < tol {
            uc = lu;
        }
    } else if careaboutsens && (lu - uc).abs() < tol {
        uc = fu;
    }
    let g_lin2d_cyl = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(uc, vc), d2d_cyl)));
    circ_ax2.set_location(or);
    let g_circ_cyl = Curve::Circle(Circle::new(circ_ax2, cylrad)?);
    let toreverse = nor_fil.dot(&norcyl) <= 0.0;
    let trans2 = if (toreverse && plandab) || (!toreverse && !plandab) {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };
    let idx2 = dstr.add_curve(Some(g_circ_cyl));
    if plandab {
        data.change_interference_on_s2()
            .set_interference(idx2, trans2, Some(g_lin2d_cyl), Some(g_lin2d_fil2));
    } else {
        data.change_interference_on_s1()
            .set_interference(idx2, trans2, Some(g_lin2d_cyl), Some(g_lin2d_fil2));
    }
    Ok(true)
}
