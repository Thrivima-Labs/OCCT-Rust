// Copyright (c) 1998-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_ChAsymPlnCon.{hxx,cxx}`.

use std::f64::consts::{FRAC_PI_2, PI};

use occt_geom::geom2d::{Circle2d, Curve2d, Line2d};
use occt_geom::{Circle, ConicalSurface, Curve, CylindricalSurface, Surface};
use occt_gp::{
    elclib, elslib, precision, Ax22d, Ax3, Circ, Cone, Dir, Dir2d, Lin2d, Pln,
    Pnt, Pnt2d, Vec2d, Vec3,
};
use occt_topo::Orientation;

use crate::chfids::ChFiDSSurfData;
use crate::chfikpart::fcts::ChFiKPartDS;
use crate::error::Result;

/// Port of `ChFiKPart_MakeChAsym` (plane / cone, circular spine).
#[allow(clippy::too_many_arguments)]
pub fn make_ch_asym_pln_con(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    pln: &Pln,
    con: &Cone,
    fu: f64,
    lu: f64,
    or1: Orientation,
    or2: Orientation,
    dis_arg: f64,
    angle: f64,
    spine: &Circ,
    first: f64,
    ofpl: Orientation,
    plandab: bool,
    dis_on_p: bool,
) -> Result<bool> {
    let pos_pl = pln.position();
    let mut dpl = pos_pl.x_direction().crossed(pos_pl.y_direction())?;
    let mut norf = dpl;
    if ofpl == Orientation::Reversed {
        norf.reverse();
    }
    if or1 == Orientation::Reversed {
        dpl.reverse();
    }

    let mut or_pt = *con.location();
    let (u, v) = elslib::plane_parameters(pos_pl, &or_pt);
    let pt2d_pln = Pnt2d::new(u, v);
    or_pt = elslib::plane_value(u, v, pos_pl);
    let pt_pl = or_pt;

    let (pt_sp, dsp) = elclib::circle_d1(first, spine.position(), spine.radius());
    let dx = Dir::from_vec(Vec3::from_points(&pt_pl, &pt_sp))?;

    let (u, v) = elslib::cone_parameters(con.position(), con.ref_radius(), con.semi_angle(), &pt_sp);
    let (_pt_con, deru, derv) =
        elslib::cone_d1(u, v, con.position(), con.ref_radius(), con.semi_angle());
    let mut dcon = Dir::from_vec(deru.crossed(&derv))?;
    if or2 == Orientation::Reversed {
        dcon.reverse();
    }

    let dedans = dx.dot(&dcon) <= 0.0;
    let ouvert = dpl.dot(&dcon) >= 0.0;

    let ang_con = con.semi_angle();
    let move_dist;
    let chamf_rad;
    let mut semi_angl;
    let mut pointu = false;
    let dis;
    let mut iscylinder = false;
    let mut is_con_par = false;

    if (plandab && dis_on_p) || (!plandab && !dis_on_p) {
        let tgang = angle.tan();
        let tg_con = ang_con.tan().abs();
        if ouvert {
            move_dist = dis_arg * tgang / (1.0 - tg_con * tgang);
            let dis11 = move_dist * tg_con;
            dis = dis_arg + dis11;
        } else {
            move_dist = dis_arg * tgang / (1.0 + tg_con * tgang);
            let dis11 = move_dist * tg_con;
            dis = dis_arg - dis11;
        }

        if dedans {
            chamf_rad = spine.radius() - dis_arg;
            if chamf_rad.abs() < precision::confusion() {
                pointu = true;
            }
            if chamf_rad < 0.0 {
                return Ok(false);
            }
            semi_angl = FRAC_PI_2 - angle;
        } else {
            chamf_rad = spine.radius() + dis_arg;
            semi_angl = angle - FRAC_PI_2;
        }

        if ouvert && ang_con.abs() - semi_angl.abs() > -precision::confusion() {
            return Ok(false);
        }
    } else {
        let dis1;
        let (sin_con, cos_con) = occt_libm::sin_cos(ang_con);
        move_dist = dis_arg * cos_con;
        if ouvert {
            let mut sa = ang_con.abs() + angle;
            if (FRAC_PI_2 - sa) < precision::confusion() {
                return Ok(false);
            }
            dis1 = move_dist * sa.tan() - dis_arg * sin_con.abs();
            if !dedans {
                sa = -sa;
            }
            semi_angl = sa;
        } else {
            let mut sa = ang_con.abs() - angle;
            if sa.abs() < precision::confusion() {
                iscylinder = true;
                dis1 = dis_arg * sin_con.abs();
            } else {
                dis1 = dis_arg * sin_con.abs() - move_dist * sa.tan();
            }
            if sa > precision::confusion() {
                is_con_par = true;
            }
            if dedans {
                sa = -sa;
            }
            semi_angl = sa;
        }

        if dedans {
            chamf_rad = spine.radius() - dis1;
            if chamf_rad.abs() < precision::confusion() {
                pointu = true;
            }
            if chamf_rad < 0.0 {
                return Ok(false);
            }
        } else {
            chamf_rad = spine.radius() + dis1;
        }

        dis = if ouvert {
            dis1 + dis_arg * sin_con.abs()
        } else {
            dis1 - dis_arg * sin_con.abs()
        };
    }

    or_pt = Pnt::new(
        or_pt.x() + move_dist * dpl.x(),
        or_pt.y() + move_dist * dpl.y(),
        or_pt.z() + move_dist * dpl.z(),
    );

    let mut chamf_ax3 = Ax3::new(pt_pl, dpl, dx)?;

    if iscylinder {
        let mut gcyl = CylindricalSurface::new(chamf_ax3, chamf_rad)?;
        if !plandab {
            let mut c = gcyl.cylinder();
            c.v_reverse();
            gcyl = CylindricalSurface::from_cylinder(&c);
            chamf_ax3 = *gcyl.position();
        }
        if Vec3::from_xyz(chamf_ax3.y_direction().xyz()).dot(&dsp) <= 0.0 {
            chamf_ax3.y_reverse();
            gcyl.set_position(chamf_ax3);
        }
        data.change_surf(dstr.add_surface(Surface::Cylinder(gcyl)));

        let mut torevcha = !chamf_ax3.direct();
        let mut cylaxe = *chamf_ax3.direction();
        torevcha = (torevcha && !plandab) || (!torevcha && plandab);
        if torevcha {
            cylaxe.reverse();
        }
        let toreverse = norf.dot(&cylaxe) < 0.0;
        *data.change_orientation() = if (toreverse && dedans) || (!toreverse && !dedans) {
            Orientation::Reversed
        } else {
            Orientation::Forward
        };

        // Plane face.
        let mut cir_ax2 = chamf_ax3.ax2()?;
        cir_ax2.set_location(pt_pl);
        let pt = Pnt::new(
            pt_pl.x() + chamf_rad * dx.x(),
            pt_pl.y() + chamf_rad * dx.y(),
            pt_pl.z() + chamf_rad * dx.z(),
        );
        let g_cir_pln = Curve::Circle(Circle::new(cir_ax2, chamf_rad)?);
        let (u, v) = elslib::plane_parameters(pos_pl, &pt);
        let p2d_pln = Pnt2d::new(u, v);
        let d2d = Dir2d::new(
            dsp.dot(&Vec3::from_xyz(pos_pl.x_direction().xyz())),
            dsp.dot(&Vec3::from_xyz(pos_pl.y_direction().xyz())),
        )?;
        let vx = Dir2d::from_vec(&Vec2d::from_points(&pt2d_pln, &p2d_pln))?;
        let g_cir2d_pln = Curve2d::Circle(Circle2d::from_ax22d(
            Ax22d::new(pt2d_pln, vx, d2d),
            chamf_rad,
        )?);

        let g_lin2d_ch1 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX)));
        let norpl = pos_pl.x_direction().crossed(pos_pl.y_direction())?;
        let mut toreverse = norpl.dot(&cylaxe) < 0.0;
        toreverse = (toreverse && plandab) || (!toreverse && !plandab);
        let trans = if (toreverse && dedans) || (!toreverse && !dedans) {
            Orientation::Forward
        } else {
            Orientation::Reversed
        };

        let idx_pln = dstr.add_curve(Some(g_cir_pln));
        if plandab {
            data.change_interference_on_s1().set_interference(
                idx_pln,
                trans,
                Some(g_cir2d_pln),
                Some(g_lin2d_ch1),
            );
        } else {
            data.change_interference_on_s2().set_interference(
                idx_pln,
                trans,
                Some(g_cir2d_pln),
                Some(g_lin2d_ch1),
            );
        }

        // Conical face.
        let rad = if dedans {
            chamf_rad + dis
        } else {
            chamf_rad - dis
        };
        cir_ax2.set_location(or_pt);
        let g_cir_con = Curve::Circle(Circle::new(cir_ax2, rad)?);

        let v_ch = if plandab {
            (dis * dis + move_dist * move_dist).sqrt()
        } else {
            -(dis * dis + move_dist * move_dist).sqrt()
        };
        let p2dch = Pnt2d::new(0.0, v_ch);
        let g_lin2d_ch2 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p2dch, Dir2d::DX)));

        let pt = Pnt::new(
            or_pt.x() + rad * dx.x(),
            or_pt.y() + rad * dx.y(),
            or_pt.z() + rad * dx.z(),
        );
        let (mut u, v) =
            elslib::cone_parameters(con.position(), con.ref_radius(), con.semi_angle(), &pt);
        let tol = precision::p_confusion();
        if u >= 2.0 * PI - tol && u <= 2.0 * PI {
            u = 0.0;
        }
        if u >= fu - tol && u < fu {
            u = fu;
        }
        if u <= lu + tol && u > lu {
            u = lu;
        }
        if u < fu || u > lu {
            u = elclib::in_period(u, fu, fu + 2.0 * PI);
        }
        let (_pt, deru, derv) =
            elslib::cone_d1(u, v, con.position(), con.ref_radius(), con.semi_angle());
        let d2d_con = if deru.dot(&dsp) <= 0.0 {
            Dir2d::DX.reversed()
        } else {
            Dir2d::DX
        };
        let g_lin2d_con = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(u, v), d2d_con)));

        let norcon = Dir::from_vec(deru.crossed(&derv))?;
        let mut dir_con = *con.position().direction();
        if ang_con > precision::confusion() {
            dir_con.reverse();
        }
        let torevcon = norcon.dot(&dir_con) < 0.0;
        let trans = if (torevcon && dedans) || (!torevcon && !dedans) {
            Orientation::Reversed
        } else {
            Orientation::Forward
        };

        let idx_con = dstr.add_curve(Some(g_cir_con));
        if plandab {
            data.change_interference_on_s2().set_interference(
                idx_con,
                trans,
                Some(g_lin2d_con),
                Some(g_lin2d_ch2),
            );
        } else {
            data.change_interference_on_s1().set_interference(
                idx_con,
                trans,
                Some(g_lin2d_con),
                Some(g_lin2d_ch2),
            );
        }
    } else {
        let mut gcon = ConicalSurface::new(chamf_ax3, semi_angl, chamf_rad)?;
        if !plandab {
            let mut c = gcon.cone()?;
            c.v_reverse();
            gcon = ConicalSurface::from_cone(&c);
            chamf_ax3 = *gcon.position();
            semi_angl = gcon.semi_angle();
        }
        if Vec3::from_xyz(chamf_ax3.y_direction().xyz()).dot(&dsp) <= 0.0 {
            chamf_ax3.y_reverse();
            gcon.set_position(chamf_ax3);
        }
        let gcon_dir = *gcon.position().direction();
        data.change_surf(dstr.add_surface(Surface::Cone(gcon)));

        let v_ch = if plandab {
            (dis * dis + move_dist * move_dist).sqrt()
        } else {
            -(dis * dis + move_dist * move_dist).sqrt()
        };
        let (_p, deru, derv) = elslib::cone_d1(0.0, v_ch, &chamf_ax3, chamf_rad, semi_angl);
        let mut norchamf = Dir::from_vec(deru.crossed(&derv))?;

        let mut toreverse = norf.dot(&norchamf) < 0.0;
        if is_con_par {
            toreverse = !toreverse;
        }
        *data.change_orientation() = if toreverse {
            Orientation::Reversed
        } else {
            Orientation::Forward
        };

        // Plane face.
        let mut g_cir_pln: Option<Curve> = None;
        let mut g_cir2d_pln: Option<Curve2d> = None;
        let mut cir_ax2 = chamf_ax3.ax2()?;
        cir_ax2.set_location(pt_pl);

        if !pointu {
            let pt = Pnt::new(
                pt_pl.x() + chamf_rad * dx.x(),
                pt_pl.y() + chamf_rad * dx.y(),
                pt_pl.z() + chamf_rad * dx.z(),
            );
            g_cir_pln = Some(Curve::Circle(Circle::new(cir_ax2, chamf_rad)?));

            let (u, v) = elslib::plane_parameters(pos_pl, &pt);
            let p2d_pln = Pnt2d::new(u, v);
            let d2d = Dir2d::new(
                dsp.dot(&Vec3::from_xyz(pos_pl.x_direction().xyz())),
                dsp.dot(&Vec3::from_xyz(pos_pl.y_direction().xyz())),
            )?;
            let vx = Dir2d::from_vec(&Vec2d::from_points(&pt2d_pln, &p2d_pln))?;
            g_cir2d_pln = Some(Curve2d::Circle(Circle2d::from_ax22d(
                Ax22d::new(pt2d_pln, vx, d2d),
                chamf_rad,
            )?));
        }

        let (_pt, deru, derv) = elslib::cone_d1(0.0, 0.0, &chamf_ax3, chamf_rad, semi_angl);
        let g_lin2d_ch1 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX)));

        let norpl = pos_pl.x_direction().crossed(pos_pl.y_direction())?;
        if !pointu {
            norchamf = Dir::from_vec(deru.crossed(&derv))?;
        }
        let mut toreverse = norchamf.dot(&norpl) <= 0.0;
        if is_con_par {
            toreverse = !toreverse;
        }
        let trans = if (toreverse && plandab) || (!toreverse && !plandab) {
            Orientation::Forward
        } else {
            Orientation::Reversed
        };

        let idx_pln = dstr.add_curve(g_cir_pln);
        if plandab {
            data.change_interference_on_s1()
                .set_interference(idx_pln, trans, g_cir2d_pln, Some(g_lin2d_ch1));
        } else {
            data.change_interference_on_s2()
                .set_interference(idx_pln, trans, g_cir2d_pln, Some(g_lin2d_ch1));
        }

        // Conical face.
        let rad = if dedans {
            chamf_rad + dis
        } else {
            chamf_rad - dis
        };
        cir_ax2.set_location(or_pt);
        let g_cir_con = Curve::Circle(Circle::new(cir_ax2, rad)?);

        let p2dch = Pnt2d::new(0.0, v_ch);
        let (_pt, deru, derv) = elslib::cone_d1(0.0, v_ch, &chamf_ax3, chamf_rad, semi_angl);
        let g_lin2d_ch2 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p2dch, Dir2d::DX)));

        norchamf = Dir::from_vec(deru.crossed(&derv))?;

        let pt = Pnt::new(
            or_pt.x() + rad * dx.x(),
            or_pt.y() + rad * dx.y(),
            or_pt.z() + rad * dx.z(),
        );
        let (mut u, v) =
            elslib::cone_parameters(con.position(), con.ref_radius(), con.semi_angle(), &pt);
        let tol = precision::p_confusion();
        if u >= 2.0 * PI - tol && u <= 2.0 * PI {
            u = 0.0;
        }
        if u >= fu - tol && u < fu {
            u = fu;
        }
        if u <= lu + tol && u > lu {
            u = lu;
        }
        if u < fu || u > lu {
            u = elclib::in_period(u, fu, fu + 2.0 * PI);
        }
        let (_pt, deru, derv) =
            elslib::cone_d1(u, v, con.position(), con.ref_radius(), con.semi_angle());
        let d2d_con = if deru.dot(&dsp) <= 0.0 {
            Dir2d::DX.reversed()
        } else {
            Dir2d::DX
        };
        let g_lin2d_con = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(u, v), d2d_con)));

        let norcon = Dir::from_vec(deru.crossed(&derv))?;
        let mut dir_con = *con.position().direction();
        let mut dir_chamf = gcon_dir;
        if ang_con > precision::confusion() {
            dir_con.reverse();
        }
        if semi_angl > precision::confusion() {
            dir_chamf.reverse();
        }
        let torevcon = norcon.dot(&dir_con) > 0.0;
        let torevcha = norchamf.dot(&dir_chamf) > 0.0;
        let toreverse = (torevcon && !torevcha) || (!torevcon && torevcha);
        let trans = if (toreverse && plandab) || (!toreverse && !plandab) {
            Orientation::Reversed
        } else {
            Orientation::Forward
        };

        let idx_con = dstr.add_curve(Some(g_cir_con));
        if plandab {
            data.change_interference_on_s2().set_interference(
                idx_con,
                trans,
                Some(g_lin2d_con),
                Some(g_lin2d_ch2),
            );
        } else {
            data.change_interference_on_s1().set_interference(
                idx_con,
                trans,
                Some(g_lin2d_con),
                Some(g_lin2d_ch2),
            );
        }
    }

    Ok(true)
}
