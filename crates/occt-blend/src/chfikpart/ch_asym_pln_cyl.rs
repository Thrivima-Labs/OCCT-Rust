// Copyright (c) 1998-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart/ChFiKPart_ComputeData_ChAsymPlnCyl.{hxx,cxx}`.

use std::f64::consts::PI;

use occt_geom::geom2d::{Circle2d, Curve2d, Line2d};
use occt_geom::{Circle, ConicalSurface, Curve, Line, Plane, Surface};
use occt_gp::{
    elclib, elslib, precision, Ax1, Ax22d, Ax3, Circ, Cylinder, Dir, Dir2d, Lin,
    Lin2d, Pln, Pnt, Pnt2d, Vec2d, Vec3, XYZ,
};
use occt_topo::Orientation;

use crate::chfids::ChFiDSSurfData;
use crate::chfikpart::fcts::{in_period, ChFiKPartDS};
use crate::error::Result;

/// Port of `ChFiKPart_MakeChAsym` (plane / cylinder, circular spine).
#[allow(clippy::too_many_arguments)]
pub fn make_ch_asym_pln_cyl_circ(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    pln: &Pln,
    cyl: &Cylinder,
    fu: f64,
    lu: f64,
    or1: Orientation,
    or2: Orientation,
    dis: f64,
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

    let mut or_pt = *cyl.location();
    let (u, v) = elslib::plane_parameters(pos_pl, &or_pt);
    let pt2d_pln = Pnt2d::new(u, v);
    or_pt = elslib::plane_value(u, v, pos_pl);
    let pt_pl = or_pt;

    let (pt_sp, dsp) = elclib::circle_d1(first, spine.position(), spine.radius());
    let dx = Dir::from_vec(Vec3::from_points(&or_pt, &pt_sp))?;
    let dy = Dir::from_vec(dsp)?;
    let (u, v) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &pt_sp);
    let (_pt_cyl, vu, vv) = elslib::cylinder_d1(u, v, cyl.position(), cyl.radius());
    let mut dcyl = Dir::from_vec(vu.crossed(&vv))?;
    if or2 == Orientation::Reversed {
        dcyl.reverse();
    }
    let dedans = dcyl.dot(&dx) <= 0.0;

    let mut pointu = false;
    let (dis1, dis2) = if (plandab && dis_on_p) || (!plandab && !dis_on_p) {
        let cos_np_cyl = dpl.dot(&dcyl);
        let sin_np_cyl = (1.0 - cos_np_cyl * cos_np_cyl).sqrt();
        (dis, dis / (sin_np_cyl / angle.tan() - cos_np_cyl))
    } else {
        let cos_np_cyl = dpl.dot(&dcyl);
        let sin_np_cyl = (1.0 - cos_np_cyl * cos_np_cyl).sqrt();
        (dis / (sin_np_cyl / angle.tan() - cos_np_cyl), dis)
    };

    or_pt = Pnt::new(
        or_pt.x() + dis2 * dpl.x(),
        or_pt.y() + dis2 * dpl.y(),
        or_pt.z() + dis2 * dpl.z(),
    );

    let vec1 = Dir::new(
        or_pt.x() - pt_pl.x(),
        or_pt.y() - pt_pl.y(),
        or_pt.z() - pt_pl.z(),
    )?;
    let pt = Pnt::new(
        or_pt.x() + dis1 * pos_pl.x_direction().x(),
        or_pt.y() + dis1 * pos_pl.x_direction().y(),
        or_pt.z() + dis1 * pos_pl.x_direction().z(),
    );
    let vec2 = Dir::new(pt.x() - pt_pl.x(), pt.y() - pt_pl.y(), pt.z() - pt_pl.z())?;

    let rad;
    if dedans {
        rad = cyl.radius() - dis1;
        if rad.abs() <= precision::confusion() {
            pointu = true;
        }
        if rad < 0.0 {
            return Ok(false);
        }
    } else {
        rad = cyl.radius() + dis1;
        dpl = dpl.reversed();
    }
    let con_rad = cyl.radius();
    let mut semi_angl = vec1.angle(&vec2);
    let mut con_ax3 = Ax3::new(or_pt, dpl, dx)?;

    let mut gcon = ConicalSurface::new(con_ax3, semi_angl, con_rad)?;

    if (dedans && !plandab) || (!dedans && plandab) {
        let mut c = gcon.cone()?;
        c.v_reverse();
        gcon = ConicalSurface::from_cone(&c);
        con_ax3 = *gcon.position();
        semi_angl = gcon.semi_angle();
    }
    if Vec3::from_xyz(con_ax3.y_direction().xyz()).dot(&dsp) <= 0.0 {
        con_ax3.y_reverse();
        gcon.set_position(con_ax3);
    }

    data.change_surf(dstr.add_surface(Surface::Cone(gcon)));

    let (_pt, deru, derv) = elslib::cone_d1(0.0, 0.0, &con_ax3, con_rad, semi_angl);
    let mut nor_con = Dir::from_vec(deru.crossed(&derv))?;
    *data.change_orientation() = if nor_con.dot(&norf) <= 0.0 {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };

    // Plane face.
    let mut g_cir_pln: Option<Curve> = None;
    let mut g_cir2d_pln: Option<Curve2d> = None;
    let mut cir_ax2 = con_ax3.ax2()?;
    cir_ax2.set_location(pt_pl);

    if !pointu {
        g_cir_pln = Some(Curve::Circle(Circle::new(cir_ax2, rad)?));
        let (u, v) = elslib::plane_parameters(pos_pl, &pt);
        let p2d_pln = Pnt2d::new(u, v);
        let d2d = Dir2d::new(
            dsp.dot(&Vec3::from_xyz(pos_pl.x_direction().xyz())),
            dsp.dot(&Vec3::from_xyz(pos_pl.y_direction().xyz())),
        )?;
        let vx = Dir2d::from_vec(&Vec2d::from_points(&pt2d_pln, &p2d_pln))?;
        let ax2d_pln = Ax22d::new(pt2d_pln, vx, d2d);
        g_cir2d_pln = Some(Curve2d::Circle(Circle2d::from_ax22d(ax2d_pln, rad)?));
    }

    let v_ch = if plandab {
        -(dis1 * dis1 + dis2 * dis2).sqrt()
    } else {
        (dis1 * dis1 + dis2 * dis2).sqrt()
    };
    let p2dch = Pnt2d::new(0.0, v_ch);
    let (_pt, _deru, _derv) = elslib::cone_d1(0.0, v_ch, &con_ax3, con_rad, semi_angl);
    let g_lin2d_ch1 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p2dch, Dir2d::DX)));

    let norpl = pos_pl.x_direction().crossed(pos_pl.y_direction())?;
    let toreverse = nor_con.dot(&norpl) <= 0.0;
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

    // Cylindrical face.
    cir_ax2.set_location(or_pt);
    let g_cir_cyl = Curve::Circle(Circle::new(cir_ax2, con_rad)?);

    let p2dch = Pnt2d::new(0.0, 0.0);
    let (_pt, deru, derv) = elslib::cone_d1(0.0, 0.0, &con_ax3, con_rad, semi_angl);
    let g_lin2d_ch2 = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p2dch, Dir2d::DX)));

    nor_con = Dir::from_vec(deru.crossed(&derv))?;

    let pt = Pnt::new(
        or_pt.x() + con_rad * dx.x(),
        or_pt.y() + con_rad * dx.y(),
        or_pt.z() + con_rad * dx.z(),
    );
    let (mut u, v) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &pt);
    let tol = precision::p_confusion();
    let careaboutsens = (lu - fu - 2.0 * PI).abs() < tol;
    if u >= fu - tol && u < fu {
        u = fu;
    }
    if u <= lu + tol && u > lu {
        u = lu;
    }
    if u < fu || u > lu {
        u = in_period(u, fu, fu + 2.0 * PI, tol);
    }

    let (_pt, deru, derv) = elslib::cylinder_d1(u, v, cyl.position(), cyl.radius());
    let norcyl = Dir::from_vec(deru.crossed(&derv))?;
    let mut d2d_cyl = Dir2d::DX;
    if deru.dot(&Vec3::from_xyz(dy.xyz())) < 0.0 {
        d2d_cyl.reverse();
        if careaboutsens && (fu - u).abs() < tol {
            u = lu;
        }
    } else if careaboutsens && (lu - u).abs() < tol {
        u = fu;
    }
    let g_lin2d_cyl = Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(Pnt2d::new(u, v), d2d_cyl)));

    let toreverse = nor_con.dot(&norcyl) <= 0.0;
    let trans = if (toreverse && plandab) || (!toreverse && !plandab) {
        Orientation::Reversed
    } else {
        Orientation::Forward
    };

    let idx_cyl = dstr.add_curve(Some(g_cir_cyl));
    if plandab {
        data.change_interference_on_s2()
            .set_interference(idx_cyl, trans, Some(g_lin2d_cyl), Some(g_lin2d_ch2));
    } else {
        data.change_interference_on_s1()
            .set_interference(idx_cyl, trans, Some(g_lin2d_cyl), Some(g_lin2d_ch2));
    }

    Ok(true)
}

/// Port of `ChFiKPart_MakeChAsym` (plane / cylinder, linear spine).
#[allow(clippy::too_many_arguments)]
pub fn make_ch_asym_pln_cyl_lin(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    pln: &Pln,
    cyl: &Cylinder,
    _fu: f64,
    _lu: f64,
    or1: Orientation,
    or2: Orientation,
    dis: f64,
    angle: f64,
    spine: &Lin,
    first: f64,
    ofpl: Orientation,
    plandab: bool,
    dis_on_p: bool,
) -> Result<bool> {
    let or_spine = elclib::line_value(first, spine.position());
    let xdir = *spine.direction();
    let ax_pln = pln.position();
    let nor_pln = ax_pln.x_direction().crossed(ax_pln.y_direction())?;
    let mut nor_f = nor_pln;
    if or1 == Orientation::Reversed {
        nor_f.reverse();
    }

    let ax_cyl = cyl.position();
    let loc = ax_cyl.location();
    let loc_sp = Vec3::from_points(loc, &or_spine);
    // Faithful OCCT quirk (`ChAsymPlnCyl.cxx:416`): `gp_XYZ::Multiplied(const gp_XYZ&)` is
    // elementwise multiplication, NOT dot product. Preserved verbatim for 0-ULP parity.
    let d = ax_cyl.direction().xyz();
    let elem = XYZ::new(
        loc_sp.x() * d.x(),
        loc_sp.y() * d.y(),
        loc_sp.z() * d.z(),
    );
    let temp = XYZ::new(d.x() * elem.x(), d.y() * elem.y(), d.z() * elem.z());
    let or_cyl = Pnt::from_xyz(loc.xyz() + temp);

    let mut tmp = Vec3::from_points(&or_spine, &or_cyl);
    if (or2 == Orientation::Forward && cyl.direct())
        || (or2 == Orientation::Reversed && !cyl.direct())
    {
        tmp.reverse();
    }

    let mut vec_transl_pln = Vec3::from_xyz(xdir.crossed(&nor_pln)?.xyz());
    if vec_transl_pln.dot(&tmp) <= 0.0 {
        vec_transl_pln.reverse();
    }

    let vec_transl_cyl = Vec3::from_points(&or_spine, &or_cyl);

    let dir_s_or_c = vec_transl_cyl.normalized()?;
    let cos_a1 = dir_s_or_c.dot(&vec_transl_pln.normalized()?);
    let sin_a1 = (1.0 - cos_a1 * cos_a1).sqrt();
    let mut dis1 = 0.0;
    let mut dis2;
    let ray = cyl.radius();
    let is_dis_on_p = (plandab && dis_on_p) || (!plandab && !dis_on_p);

    if is_dis_on_p {
        dis1 = dis;
        let sin_al = angle.sin();
        let cos_al = angle.cos();
        let h = dis1 * sin_al;
        let cos_ah_oc = cos_a1 * sin_al + sin_a1 * cos_al;
        let mut sin_ah_oc = sin_a1 * sin_al - cos_a1 * cos_al;
        if cos_a1 > 0.0 {
            sin_ah_oc = -sin_ah_oc;
        }
        let temp1 = h / ray;
        let temp2 = sin_ah_oc * sin_ah_oc + temp1 * cos_ah_oc;
        dis2 = temp2 + temp1 * (cos_ah_oc - temp1);
        if dis2 < -1.0e-9 {
            return Ok(false);
        } else if dis2 < 1.0e-9 {
            dis2 = ray * (2.0 * temp2).sqrt();
        } else {
            dis2 = ray * (2.0 * (temp2 - sin_ah_oc * dis2.sqrt())).sqrt();
        }
    } else {
        dis2 = dis;
    }

    let alpha = 2.0 * (dis2 * 0.5 / ray).asin();
    let mut vec_temp = vec_transl_cyl.reversed();
    let d_transl_cyl = Dir::from_vec(vec_transl_cyl)?;
    if xdir.crossed(&d_transl_cyl)?.dot(&nor_f) < 0.0 {
        vec_temp.rotate(&Ax1::new(or_cyl, xdir), alpha);
    } else {
        vec_temp.rotate(&Ax1::new(or_cyl, xdir.reversed()), alpha);
    }

    let p_on_cyl = Pnt::from_xyz(or_cyl.xyz() + vec_temp.xyz());
    let (u_on_cyl, v_on_cyl) = elslib::cylinder_parameters(ax_cyl, cyl.radius(), &p_on_cyl);
    let (p_on_cyl, du_on_cyl, dv_on_cyl) =
        elslib::cylinder_d1(u_on_cyl, v_on_cyl, ax_cyl, cyl.radius());

    if !is_dis_on_p {
        let mut corde = Vec3::from_points(&p_on_cyl, &or_spine);
        let t_cyl = du_on_cyl.crossed(&dv_on_cyl);
        let mut t_cyl = Vec3::from_xyz(xdir.xyz()).crossed(&t_cyl);
        t_cyl.normalize()?;
        corde.normalize()?;
        let cos_cor_tan = t_cyl.dot(&corde);
        let tg_cor_tan = 1.0 / (cos_cor_tan * cos_cor_tan);
        let tg_cor_tan = (tg_cor_tan - 1.0).sqrt();

        let tg_ang = angle.tan();
        let tg_ang = (tg_ang + tg_cor_tan) / (1.0 - tg_ang * tg_cor_tan);

        let cos_a11 = dis2 / (2.0 * ray);
        let mut sin_a11 = (1.0 - cos_a11 * cos_a11).sqrt();
        if cos_a1 > 0.0 {
            sin_a11 = -sin_a11;
        }
        let denom = (sin_a1 + cos_a1 * tg_ang) * cos_a11 - (cos_a1 - sin_a1 * tg_ang) * sin_a11;
        dis1 = (dis2 * tg_ang) / denom;
    }

    vec_transl_pln.multiply(dis1);
    let p_on_pln = Pnt::from_xyz(or_spine.xyz() + vec_transl_pln.xyz());

    let (u_on_pln, v_on_pln) = elslib::plane_parameters(ax_pln, &p_on_pln);
    let p_on_pln = elslib::plane_value(u_on_pln, v_on_pln, ax_pln);

    let mut ydir = Vec3::from_points(&p_on_pln, &p_on_cyl);
    if !plandab {
        ydir.reverse();
    }
    let zdir = Dir::from_vec(Vec3::from_xyz(xdir.xyz()).crossed(&ydir))?;
    let ax_ch = Ax3::new(p_on_pln, zdir, xdir)?;

    let chamfer = Plane::new(ax_ch);
    data.change_surf(dstr.add_surface(Surface::Plane(chamfer)));

    // Plane-chamfer edge.
    let v_pln_2d = Dir2d::new(xdir.dot(ax_pln.x_direction()), xdir.dot(ax_pln.y_direction()))?;
    let lin2d_pln = Lin2d::new(Pnt2d::new(u_on_pln, v_on_pln), v_pln_2d);
    let p_on_pln = elslib::plane_value(u_on_pln, v_on_pln, ax_pln);
    let c3d = Lin::from_pnt_dir(p_on_pln, xdir);
    let (u, v_on_chamfer) = elslib::plane_parameters(&ax_ch, &p_on_pln);
    let l_on_chamfer = Lin2d::new(Pnt2d::new(u, v_on_chamfer), Dir2d::DX);

    let nor_fil = *ax_ch.direction();
    let mut toreverse = nor_fil.dot(&nor_pln) <= 0.0;
    let dir_pln_cyl = Dir::from_vec(Vec3::from_points(&p_on_pln, &p_on_cyl))?;
    let dir_spln = Dir::from_vec(Vec3::from_points(&or_spine, &p_on_pln))?;
    let pos_chamf_pln = dir_pln_cyl.dot(&dir_spln) > 0.0;
    if !is_dis_on_p && pos_chamf_pln {
        toreverse = !toreverse;
    }

    *data.change_orientation() = if toreverse {
        ofpl.reverse()
    } else {
        ofpl
    };

    let mut trans = Orientation::Forward;
    if (!plandab && toreverse) || (plandab && !toreverse) {
        trans = Orientation::Reversed;
    }
    let idx1 = dstr.add_curve(Some(Curve::Line(Line::from_lin(&c3d))));
    let l_fac = Some(Curve2d::Line(Line2d::from_lin2d(&lin2d_pln)));
    let l_fil = Some(Curve2d::Line(Line2d::from_lin2d(&l_on_chamfer)));
    if plandab {
        data.change_interference_on_s1()
            .set_interference(idx1, trans, l_fac, l_fil);
    } else {
        data.change_interference_on_s2()
            .set_interference(idx1, trans, l_fac, l_fil);
    }

    // Cylinder-chamfer edge.
    let mut v_cyl_2d = Dir2d::DY;
    if xdir.dot(ax_cyl.direction()) < 0.0 {
        v_cyl_2d.reverse();
    }
    let lin2d_cyl = Lin2d::new(Pnt2d::new(u_on_cyl, v_on_cyl), v_cyl_2d);
    let p_on_cyl = elslib::cylinder_value(u_on_cyl, v_on_cyl, ax_cyl, cyl.radius());
    let c3d = Lin::from_pnt_dir(p_on_cyl, xdir);
    let (u, v_on_chamfer) = elslib::plane_parameters(&ax_ch, &p_on_cyl);
    let l_on_chamfer = Lin2d::new(Pnt2d::new(u, v_on_chamfer), Dir2d::DX);

    let (_p_on_cyl, deru, derv) = elslib::cylinder_d1(u_on_cyl, v_on_cyl, ax_cyl, cyl.radius());
    let nor_cyl = Dir::from_vec(deru.crossed(&derv))?;
    let dir_scyl = Dir::from_vec(Vec3::from_points(&or_spine, &p_on_cyl))?;
    let pos_chamf_cyl = dir_pln_cyl.dot(&dir_scyl) < 0.0;
    let mut toreverse = nor_fil.dot(&nor_cyl) <= 0.0;
    if is_dis_on_p && pos_chamf_cyl {
        toreverse = !toreverse;
    }

    let mut trans = Orientation::Reversed;
    if (!plandab && toreverse) || (plandab && !toreverse) {
        trans = Orientation::Forward;
    }
    let idx2 = dstr.add_curve(Some(Curve::Line(Line::from_lin(&c3d))));
    let l_fac = Some(Curve2d::Line(Line2d::from_lin2d(&lin2d_cyl)));
    let l_fil = Some(Curve2d::Line(Line2d::from_lin2d(&l_on_chamfer)));
    if plandab {
        data.change_interference_on_s2()
            .set_interference(idx2, trans, l_fac, l_fil);
    } else {
        data.change_interference_on_s1()
            .set_interference(idx2, trans, l_fac, l_fil);
    }

    Ok(true)
}
