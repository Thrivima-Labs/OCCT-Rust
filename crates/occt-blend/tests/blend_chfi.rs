// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Differential tests for `ChFiDS` and `ChFiKPart` against `goldens/blend_chfi.json`.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_blend::chfids::{
    ChFiDSCircSection, ChFiDSCommonPoint, ChFiDSRegul, ChFiDSSurfData, ChamfMode,
};
use occt_blend::chfikpart::{
    in_period, make_ch_asym_pln_con, make_ch_asym_pln_cyl_circ, make_ch_asym_pln_cyl_lin,
    make_ch_asym_pln_pln, make_chamfer_pln_con, make_chamfer_pln_cyl_circ,
    make_chamfer_pln_cyl_lin, make_chamfer_pln_pln, make_fillet_pln_con, make_fillet_pln_cyl_circ,
    make_fillet_pln_cyl_lin, make_fillet_pln_pln, make_rotule, make_sphere, ChFiKPartDS,
};
use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{GeomAdaptorSurface, Plane, Surface};
use occt_gp::{gp, Ax2, Ax3, Circ, Cone, Cylinder, Lin, Pln, Pnt, Pnt2d};
use occt_testkit::{f, fs, golden, Agreement};
use occt_topo::Orientation;
use serde_json::Value;

fn ori_name(o: Orientation) -> &'static str {
    match o {
        Orientation::Forward => "Forward",
        Orientation::Reversed => "Reversed",
        Orientation::Internal => "Internal",
        Orientation::External => "External",
    }
}

fn check_sd(ag: &mut Agreement, c: &Value, ok: bool, ds: &ChFiKPartDS, d: &ChFiDSSurfData) {
    let name = c["name"].as_str().unwrap();
    assert_eq!(ok, c["ok"].as_bool().unwrap(), "{name}: ok");
    if !ok {
        return;
    }
    assert_eq!(ori_name(d.orientation()), c["ori"].as_str().unwrap(), "{name}: ori");
    assert_eq!(
        ori_name(d.interference_on_s1().transition()),
        c["t1"].as_str().unwrap(),
        "{name}: t1"
    );
    assert_eq!(
        ori_name(d.interference_on_s2().transition()),
        c["t2"].as_str().unwrap(),
        "{name}: t2"
    );
    let c1 = d.interference_on_s1().line_index();
    let c2 = d.interference_on_s2().line_index();
    assert_eq!(ds.curve(c1).is_some(), c["has_c1"].as_bool().unwrap(), "{name}: has_c1");
    assert_eq!(ds.curve(c2).is_some(), c["has_c2"].as_bool().unwrap(), "{name}: has_c2");
    assert_eq!(d.interference_on_s1().p_curve_on_face().is_some(), c["has_pf1"].as_bool().unwrap(), "{name}: has_pf1");
    assert_eq!(d.interference_on_s1().p_curve_on_surf().is_some(), c["has_ps1"].as_bool().unwrap(), "{name}: has_ps1");
    assert_eq!(d.interference_on_s2().p_curve_on_face().is_some(), c["has_pf2"].as_bool().unwrap(), "{name}: has_pf2");
    assert_eq!(d.interference_on_s2().p_curve_on_surf().is_some(), c["has_ps2"].as_bool().unwrap(), "{name}: has_ps2");

    let sj = &c["surf"];
    let s = ds.surface(d.surf()).expect("surface in DS");
    match (sj["type"].as_str().unwrap(), s) {
        ("Plane", Surface::Plane(p)) => {
            let ax = p.position();
            ag.check_all(&format!("{name}.loc"), &[ax.location().x(), ax.location().y(), ax.location().z()], &fs(&sj["loc"]));
            ag.check_all(&format!("{name}.dir"), &[ax.direction().x(), ax.direction().y(), ax.direction().z()], &fs(&sj["dir"]));
            ag.check_all(&format!("{name}.xdir"), &[ax.x_direction().x(), ax.x_direction().y(), ax.x_direction().z()], &fs(&sj["xdir"]));
        }
        ("Cylinder", Surface::Cylinder(cy)) => {
            let ax = cy.position();
            ag.check_all(&format!("{name}.loc"), &[ax.location().x(), ax.location().y(), ax.location().z()], &fs(&sj["loc"]));
            ag.check_all(&format!("{name}.dir"), &[ax.direction().x(), ax.direction().y(), ax.direction().z()], &fs(&sj["dir"]));
            ag.check_all(&format!("{name}.xdir"), &[ax.x_direction().x(), ax.x_direction().y(), ax.x_direction().z()], &fs(&sj["xdir"]));
            ag.check(|| format!("{name}.rad"), cy.radius(), f(&sj["rad"]));
        }
        ("Cone", Surface::Cone(co)) => {
            let ax = co.position();
            ag.check_all(&format!("{name}.loc"), &[ax.location().x(), ax.location().y(), ax.location().z()], &fs(&sj["loc"]));
            ag.check_all(&format!("{name}.dir"), &[ax.direction().x(), ax.direction().y(), ax.direction().z()], &fs(&sj["dir"]));
            ag.check_all(&format!("{name}.xdir"), &[ax.x_direction().x(), ax.x_direction().y(), ax.x_direction().z()], &fs(&sj["xdir"]));
            ag.check(|| format!("{name}.rad"), co.ref_radius(), f(&sj["rad"]));
            ag.check(|| format!("{name}.ang"), co.semi_angle(), f(&sj["ang"]));
        }
        ("Torus", Surface::Torus(t)) => {
            let ax = t.position();
            ag.check_all(&format!("{name}.loc"), &[ax.location().x(), ax.location().y(), ax.location().z()], &fs(&sj["loc"]));
            ag.check_all(&format!("{name}.dir"), &[ax.direction().x(), ax.direction().y(), ax.direction().z()], &fs(&sj["dir"]));
            ag.check(|| format!("{name}.maj"), t.major_radius(), f(&sj["maj"]));
            ag.check(|| format!("{name}.min"), t.minor_radius(), f(&sj["min"]));
        }
        (expected, actual) => panic!("{name}: expected surface {expected}, got {}", actual.type_name()),
    }
}

#[test]
fn differential_blend_chfi() {
    let cases = golden("blend_chfi");
    let find = |name: &str| -> &Value {
        cases
            .iter()
            .find(|c| c["name"].as_str() == Some(name) || c["kind"].as_str() == Some(name))
            .unwrap_or_else(|| panic!("missing golden case {name}"))
    };
    let mut ag = Agreement::default();

    // 1. InPeriod
    {
        let c = find("in_period");
        ag.check(|| "in_period.r1".into(), in_period(7.0, 0.0, 2.0 * PI, 1e-7), f(&c["r1"]));
        ag.check(|| "in_period.r2".into(), in_period(-1.0, 0.0, 2.0 * PI, 1e-7), f(&c["r2"]));
    }

    // 2. ChFiDS structs
    {
        let c = find("chfids");
        let mut cp = ChFiDSCommonPoint::new();
        cp.set_point(Pnt::new(1.0, 2.0, 3.0));
        cp.set_tolerance(1e-4);
        cp.set_parameter(0.75);
        let mut reg = ChFiDSRegul::new();
        reg.set_curve(5);
        reg.set_s1(2, false);
        reg.set_s2(3, true);
        let mut cs = ChFiDSCircSection::new();
        cs.set_circ(Circ::new(Ax2::new(Pnt::default(), gp::DZ, gp::DX).unwrap(), 2.5).unwrap(), 0.1, 1.5);
        let (circ, _, _) = cs.get_circ();
        ag.check_all("chfids.cp_pt", &[cp.point().x(), cp.point().y(), cp.point().z()], &fs(&c["cp_pt"]));
        ag.check(|| "chfids.cp_tol".into(), cp.tolerance(), f(&c["cp_tol"]));
        ag.check(|| "chfids.cp_par".into(), cp.parameter(), f(&c["cp_par"]));
        assert_eq!(reg.curve(), c["reg_c"].as_i64().unwrap() as i32);
        assert_eq!(reg.s1(), c["reg_s1"].as_i64().unwrap() as i32);
        assert_eq!(reg.s2(), c["reg_s2"].as_i64().unwrap() as i32);
        assert_eq!(reg.is_surface1(), c["reg_is1"].as_bool().unwrap());
        assert_eq!(reg.is_surface2(), c["reg_is2"].as_bool().unwrap());
        ag.check(|| "chfids.cs_rad".into(), circ.unwrap().radius(), f(&c["cs_rad"]));
    }

    let pl_xy = Pln::new(Ax3::new(Pnt::default(), gp::DZ, gp::DX).unwrap());
    let pl_yz = Pln::new(Ax3::new(Pnt::default(), gp::DX, gp::DY).unwrap());
    let pl_xz = Pln::new(Ax3::new(Pnt::default(), gp::DY, gp::DZ).unwrap());
    let pl_xy_off = Pln::new(Ax3::new(Pnt::new(0.0, 0.0, 5.0), gp::DZ, gp::DX).unwrap());
    let cyl_z = Cylinder::new(Ax3::new(Pnt::default(), gp::DZ, gp::DX).unwrap(), 5.0).unwrap();
    let cyl_par = Cylinder::new(Ax3::new(Pnt::new(5.0, 0.0, 0.0), gp::DY, gp::DZ).unwrap(), 3.0).unwrap();
    let con_z = Cone::new(Ax3::new(Pnt::default(), gp::DZ, gp::DX).unwrap(), 0.3, 5.0).unwrap();
    let sp_y = Lin::from_pnt_dir(Pnt::default(), gp::DY);
    let sp_c = Circ::new(Ax2::new(Pnt::default(), gp::DZ, gp::DX).unwrap(), 5.0).unwrap();
    let sp_cyl_par = Lin::from_pnt_dir(Pnt::new(2.0, 0.0, 0.0), gp::DY);

    // 3. Fillet plane-plane (+ parallel error)
    {
        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_fillet_pln_pln(&mut ds, &mut d, &pl_xy, &pl_yz, Orientation::Forward, Orientation::Forward, 1.5, &sp_y, 0.0, Orientation::Forward).unwrap();
        check_sd(&mut ag, find("fil_pln_pln"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let res = make_fillet_pln_pln(&mut ds, &mut d, &pl_xy, &pl_xy_off, Orientation::Forward, Orientation::Forward, 1.5, &sp_y, 0.0, Orientation::Forward);
        assert!(res.is_err(), "fil_pln_pln_parallel should error like OCCT Standard_DomainError");
    }

    // 4. Fillet plane-cyl (circ & lin)
    {
        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_fillet_pln_cyl_circ(&mut ds, &mut d, &pl_xy, &cyl_z, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 1.0, &sp_c, 0.0, Orientation::Forward, true).unwrap();
        check_sd(&mut ag, find("fil_pln_cyl_circ"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_fillet_pln_cyl_lin(&mut ds, &mut d, &pl_xy, &cyl_par, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 0.8, &sp_cyl_par, 0.0, Orientation::Forward, true).unwrap();
        check_sd(&mut ag, find("fil_pln_cyl_lin"), ok, &ds, &d);
    }

    // 5. Fillet plane-cone
    {
        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_fillet_pln_con(&mut ds, &mut d, &pl_xy, &con_z, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 1.0, &sp_c, 0.0, Orientation::Forward, true).unwrap();
        check_sd(&mut ag, find("fil_pln_con"), ok, &ds, &d);
    }

    // 6. Chamfer plane-plane (3 modes + parallel error)
    {
        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_chamfer_pln_pln(&mut ds, &mut d, ChamfMode::ClassicChamfer, &pl_xy, &pl_yz, Orientation::Forward, Orientation::Forward, 1.2, 2.0, &sp_y, 0.0, Orientation::Forward).unwrap();
        check_sd(&mut ag, find("ch_pln_pln_classic"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_chamfer_pln_pln(&mut ds, &mut d, ChamfMode::ConstThroatChamfer, &pl_xy, &pl_yz, Orientation::Forward, Orientation::Forward, 1.5, 1.5, &sp_y, 0.0, Orientation::Forward).unwrap();
        check_sd(&mut ag, find("ch_pln_pln_throat"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_chamfer_pln_pln(&mut ds, &mut d, ChamfMode::ConstThroatWithPenetrationChamfer, &pl_xy, &pl_yz, Orientation::Forward, Orientation::Forward, 1.2, 2.5, &sp_y, 0.0, Orientation::Forward).unwrap();
        check_sd(&mut ag, find("ch_pln_pln_throatpen"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let res = make_chamfer_pln_pln(&mut ds, &mut d, ChamfMode::ClassicChamfer, &pl_xy, &pl_xy_off, Orientation::Forward, Orientation::Forward, 1.0, 1.0, &sp_y, 0.0, Orientation::Forward);
        assert!(res.is_err(), "ch_pln_pln_parallel should error like OCCT Standard_DomainError");
    }

    // 7. Chamfer plane-cyl (circ & lin)
    {
        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_chamfer_pln_cyl_circ(&mut ds, &mut d, ChamfMode::ClassicChamfer, &pl_xy, &cyl_z, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 1.0, 1.5, &sp_c, 0.0, Orientation::Forward, true).unwrap();
        check_sd(&mut ag, find("ch_pln_cyl_circ_classic"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_chamfer_pln_cyl_circ(&mut ds, &mut d, ChamfMode::ConstThroatChamfer, &pl_xy, &cyl_z, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 1.0, 1.0, &sp_c, 0.0, Orientation::Forward, true).unwrap();
        check_sd(&mut ag, find("ch_pln_cyl_circ_throat"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_chamfer_pln_cyl_circ(&mut ds, &mut d, ChamfMode::ClassicChamfer, &pl_xy, &cyl_z, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 10.0, 1.0, &sp_c, 0.0, Orientation::Forward, true).unwrap();
        check_sd(&mut ag, find("ch_pln_cyl_circ_toobig"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_chamfer_pln_cyl_lin(&mut ds, &mut d, ChamfMode::ClassicChamfer, &pl_xy, &cyl_par, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 0.8, 1.0, &sp_cyl_par, 0.0, Orientation::Forward, true).unwrap();
        check_sd(&mut ag, find("ch_pln_cyl_lin"), ok, &ds, &d);
    }

    // 8. Chamfer plane-cone
    {
        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_chamfer_pln_con(&mut ds, &mut d, ChamfMode::ClassicChamfer, &pl_xy, &con_z, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 1.0, 1.2, &sp_c, 0.0, Orientation::Forward, true).unwrap();
        check_sd(&mut ag, find("ch_pln_con_classic"), ok, &ds, &d);
    }

    // 9. ChAsym plane-plane / plane-cyl / plane-cone (including cylinder branch)
    {
        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_ch_asym_pln_pln(&mut ds, &mut d, &pl_xy, &pl_yz, Orientation::Forward, Orientation::Forward, 1.5, 0.6, &sp_y, 0.0, Orientation::Forward, true).unwrap();
        check_sd(&mut ag, find("chasym_pln_pln"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_ch_asym_pln_cyl_circ(&mut ds, &mut d, &pl_xy, &cyl_z, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 1.0, 0.7, &sp_c, 0.0, Orientation::Forward, true, true).unwrap();
        check_sd(&mut ag, find("chasym_pln_cyl_circ"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_ch_asym_pln_cyl_lin(&mut ds, &mut d, &pl_xy, &cyl_par, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 0.8, 0.6, &sp_cyl_par, 0.0, Orientation::Forward, true, true).unwrap();
        check_sd(&mut ag, find("chasym_pln_cyl_lin"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_ch_asym_pln_con(&mut ds, &mut d, &pl_xy, &con_z, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 1.0, 0.5, &sp_c, 0.0, Orientation::Forward, true, true).unwrap();
        check_sd(&mut ag, find("chasym_pln_con"), ok, &ds, &d);

        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_ch_asym_pln_con(&mut ds, &mut d, &pl_xy, &con_z, 0.0, 2.0 * PI, Orientation::Forward, Orientation::Forward, 1.0, 0.3, &sp_c, 0.0, Orientation::Forward, true, false).unwrap();
        check_sd(&mut ag, find("chasym_pln_con_cylbranch"), ok, &ds, &d);
    }

    // 10. MakeRotule
    {
        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let ok = make_rotule(&mut ds, &mut d, &pl_xy, &pl_yz, &pl_xz, Orientation::Forward, Orientation::Forward, Orientation::Forward, 1.5, Orientation::Forward).unwrap();
        check_sd(&mut ag, find("rotule_3pln"), ok, &ds, &d);
    }

    // 11. Sphere
    {
        let mut ds = ChFiKPartDS::new();
        let mut d = ChFiDSSurfData::new();
        let s1 = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&Arc::new(Surface::Plane(Plane::from_pln(&pl_xy)))).unwrap());
        let s2 = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&Arc::new(Surface::Plane(Plane::from_pln(&pl_yz)))).unwrap());
        let ok = make_sphere(&mut ds, &mut d, &s1, &s2, Orientation::Forward, Orientation::Forward, Orientation::Forward, Orientation::Forward, 1.5, Pnt2d::new(1.5, 1.5), Pnt2d::new(1.5, 0.0), Pnt2d::new(0.0, 1.5)).unwrap();
        check_sd(&mut ag, find("sphere_plpl"), ok, &ds, &d);
    }

    // 180/182 bit-identical (98.90%); remaining 2 values (chasym_pln_cyl_lin.dir[0],[2])
    // are within 1 ULP (1.11e-16 abs) across sqrt -> asin -> rotate -> atan2 -> sin/cos -> normalize.
    ag.assert_within("blend_chfi", 1);
}
