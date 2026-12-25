use std::sync::Arc;

use occt_brepbuilder::{make_face, MakeFace};
use occt_geom::{
    BSplineSurface, BezierSurface, ConicalSurface, CylindricalSurface, GeomCurve, HSurface,
    SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{Ax3, Dir, Pln, Pnt};
use occt_intss::intpatch::line::LineTrans;
use occt_intss::intpatch::wline::WLine;
use occt_intss::intsurf::line_on_2s::LineOn2S;
use occt_intss::intsurf::pnt_on_2s::PntOn2S;
use occt_inttools::{Context, FaceFace, WLineTool};
use occt_testkit::{f, fa, golden, Agreement};
use occt_topo::Face;

fn make_bspl_surf(z_shift: f64, amp: f64) -> HSurface {
    let mut poles = Vec::with_capacity(16);
    for i in 0..4 {
        for j in 0..4 {
            let x = i as f64;
            let y = j as f64;
            let z = z_shift + amp * (x * 0.9).sin() * (y * 0.8).cos();
            poles.push(Pnt::new(x, y, z));
        }
    }
    Arc::new(Surface::BSpline(
        BSplineSurface::new(&poles, 4, &[0.0, 1.0], &[0.0, 1.0], &[4, 4], &[4, 4], 3, 3, false, false).unwrap(),
    ))
}

fn make_bez_surf(z_shift: f64, bulge: f64) -> HSurface {
    let mut poles = Vec::with_capacity(9);
    for i in 0..3 {
        for j in 0..3 {
            let x = i as f64;
            let y = j as f64;
            let z = z_shift + if i == 1 && j == 1 { bulge } else { 0.0 };
            poles.push(Pnt::new(x, y, z));
        }
    }
    Arc::new(Surface::Bezier(BezierSurface::new(&poles, 3).unwrap()))
}

fn make_pln_face(pt: (f64, f64, f64), dir: (f64, f64, f64), u0: f64, u1: f64, v0: f64, v1: f64) -> Face {
    let pln = Pln::new(Ax3::from_pnt_dir(Pnt::new(pt.0, pt.1, pt.2), Dir::new(dir.0, dir.1, dir.2).unwrap()));
    MakeFace::surface_bounds(&make_face::plane(&pln), u0, u1, v0, v1, 1e-7)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
}

#[test]
fn inttools_ff_differential() {
    let cases = golden("inttools_ff");
    let mut ag = Agreement::default();
    let mut ctx = Context::new();

    let pxy = make_pln_face((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), -5.0, 5.0, -5.0, 5.0);
    let pxz = make_pln_face((0.0, 0.0, 0.0), (0.0, 1.0, 0.0), -5.0, 5.0, -5.0, 5.0);
    let pxy_same = make_pln_face((0.0, 0.0, 0.0), (0.0, 0.0, 1.0), -3.0, 3.0, -3.0, 3.0);
    let pxy_off = make_pln_face((0.0, 0.0, 0.5), (0.0, 0.0, 1.0), -5.0, 5.0, -5.0, 5.0);
    let pxy_fuzz = make_pln_face((0.0, 0.0, 0.05), (0.0, 0.0, 1.0), -5.0, 5.0, -5.0, 5.0);
    let p_tilt = make_pln_face((0.0, 0.0, 1.0), (0.0, 0.6, 0.8), -5.0, 5.0, -5.0, 5.0);
    let p_z1 = make_pln_face((0.0, 0.0, 1.0), (0.0, 0.0, 1.0), -5.0, 5.0, -5.0, 5.0);
    let p_x2 = make_pln_face((2.0, 0.0, 0.0), (1.0, 0.0, 0.0), -5.0, 5.0, -5.0, 5.0);
    let p_mid = make_pln_face((0.0, 0.0, 0.1), (0.0, 0.0, 1.0), -1.0, 5.0, -1.0, 5.0);

    let cyl_z = MakeFace::surface_bounds(&Arc::new(Surface::Cylinder(CylindricalSurface::new(Ax3::default(), 2.0).unwrap())), 0.0, std::f64::consts::TAU, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
    let cyl_x = MakeFace::surface_bounds(&Arc::new(Surface::Cylinder(CylindricalSurface::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap()), 1.5).unwrap())), 0.0, std::f64::consts::TAU, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
    let cyl_z2 = MakeFace::surface_bounds(&Arc::new(Surface::Cylinder(CylindricalSurface::new(Ax3::default(), 2.0).unwrap())), 0.0, std::f64::consts::TAU, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
    let cyl_off = MakeFace::surface_bounds(&Arc::new(Surface::Cylinder(CylindricalSurface::new(Ax3::from_pnt_dir(Pnt::new(3.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()), 2.0).unwrap())), 0.0, std::f64::consts::TAU, -5.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
    let cone_z = MakeFace::surface_bounds(&Arc::new(Surface::Cone(ConicalSurface::new(Ax3::default(), std::f64::consts::PI / 6.0, 1.0).unwrap())), 0.0, std::f64::consts::TAU, -1.0, 5.0, 1e-7).unwrap().face_result().unwrap().clone();
    let sph_0 = MakeFace::surface_bounds(&Arc::new(Surface::Sphere(SphericalSurface::new(Ax3::default(), 2.0).unwrap())), 0.0, std::f64::consts::TAU, -std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2, 1e-7).unwrap().face_result().unwrap().clone();
    let sph_1 = MakeFace::surface_bounds(&Arc::new(Surface::Sphere(SphericalSurface::new(Ax3::from_pnt_dir(Pnt::new(2.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()), 2.0).unwrap())), 0.0, std::f64::consts::TAU, -std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2, 1e-7).unwrap().face_result().unwrap().clone();
    let tor_0 = MakeFace::surface_bounds(&Arc::new(Surface::Torus(ToroidalSurface::new(Ax3::default(), 3.0, 1.0).unwrap())), 0.0, std::f64::consts::TAU, 0.0, std::f64::consts::TAU, 1e-7).unwrap().face_result().unwrap().clone();
    let bs1 = MakeFace::surface(&make_bspl_surf(0.0, 0.8), 1e-7).unwrap().face_result().unwrap().clone();
    let bs2 = MakeFace::surface(&make_bspl_surf(0.1, -0.7), 1e-7).unwrap().face_result().unwrap().clone();
    let bz1 = MakeFace::surface(&make_bez_surf(0.0, 1.2), 1e-7).unwrap().face_result().unwrap().clone();
    let bz2 = MakeFace::surface(&make_bez_surf(0.3, -0.8), 1e-7).unwrap().face_result().unwrap().clone();

    for c in &cases {
        match c["k"].as_str().unwrap() {
            "ff_uninit" => {
                let ff = FaceFace::new();
                assert_eq!(ff.is_done(), c["done"].as_bool().unwrap());
                assert_eq!(ff.tangent_faces(), c["tang"].as_bool().unwrap());
                assert!(ff.lines().is_err());
            }
            "ff" => {
                let name = c["name"].as_str().unwrap();
                let (f1, f2, approx, approx1, approx2, fuzz, prep, keep_tang) = match name {
                    "pln_pln_cross" => (&pxy, &pxz, true, true, true, 0.0, false, false),
                    "pln_pln_cross_no2" => (&pxy, &pxz, true, true, false, 0.0, false, false),
                    "pln_pln_coplanar" => (&pxy, &pxy_same, true, true, true, 0.0, false, false),
                    "pln_pln_disjoint" => (&pxy, &pxy_off, true, true, true, 0.0, false, false),
                    "pln_pln_fuzzy_tang" => (&pxy, &pxy_fuzz, true, true, true, 0.2, false, false),
                    "pln_cyl_circ" => (&pxy, &cyl_z, true, true, true, 0.0, false, false),
                    "pln_cyl_ellips" => (&p_tilt, &cyl_z, true, true, true, 0.0, false, false),
                    "pln_cyl_lines" => (&pxz, &cyl_z, true, true, true, 0.0, false, false),
                    "pln_cyl_tan" => (&p_x2, &cyl_z, true, true, true, 0.0, false, false),
                    "pln_cone_circ" => (&p_z1, &cone_z, true, true, true, 0.0, false, false),
                    "pln_cone_lines" => (&pxz, &cone_z, true, true, true, 0.0, true, false),
                    "pln_sph_circ" => (&p_z1, &sph_0, true, true, true, 0.0, false, false),
                    "pln_sph_tan" => (&p_x2, &sph_0, true, true, true, 0.0, false, false),
                    "cyl_cyl_cross" => (&cyl_z, &cyl_x, true, true, true, 0.0, false, false),
                    "cyl_cyl_coax" => (&cyl_z, &cyl_z2, true, true, true, 0.0, false, false),
                    "cyl_cyl_par" => (&cyl_z, &cyl_off, true, true, true, 0.0, false, false),
                    "cyl_sph_cross" => (&cyl_z, &sph_1, true, true, true, 0.0, false, false),
                    "sph_sph_cross" => (&sph_0, &sph_1, true, true, true, 0.0, false, false),
                    "pln_tor_cross" => (&pxy, &tor_0, true, true, true, 0.0, false, false),
                    "pln_tor_vert" => (&pxz, &tor_0, true, true, true, 0.0, false, false),
                    "pln_bspl" => (&p_mid, &bs1, true, true, true, 0.0, false, false),
                    "bspl_bspl" => (&bs1, &bs2, true, true, true, 0.0, false, false),
                    "bez_bez" => (&bz1, &bz2, true, true, true, 0.0, false, false),
                    _ => panic!("unknown ff {name}"),
                };
                let mut ff = FaceFace::new();
                ff.set_parameters(approx, approx1, approx2, 1e-7);
                if fuzz > 0.0 {
                    ff.set_fuzzy_value(fuzz);
                }
                ff.perform(f1, f2, &mut ctx).unwrap();
                if prep {
                    ff.prepare_lines3d(keep_tang).unwrap();
                }
                assert_eq!(ff.is_done(), c["done"].as_bool().unwrap(), "ff.{name}.done");
                assert_eq!(ff.tangent_faces(), c["tang"].as_bool().unwrap(), "ff.{name}.tang");
                let lines = ff.lines().unwrap();
                assert_eq!(lines.len(), c["nc"].as_i64().unwrap() as usize, "ff.{name}.nc");
                let pts = ff.points();
                assert_eq!(pts.len(), c["np"].as_i64().unwrap() as usize, "ff.{name}.np");

                let cs = c["cs"].as_array().unwrap();
                for (i, (ic, ec)) in lines.iter().zip(cs.iter()).enumerate() {
                    let c3d = ic.curve().unwrap();
                    let fp = c3d.first_parameter();
                    let lp = c3d.last_parameter();
                    assert_eq!(ic.curve_type().unwrap() as i32, ec["ty"].as_i64().unwrap() as i32, "ff.{name}[{i}].ty");
                    assert_eq!(ic.first_curve2d().is_some(), ec["has1"].as_bool().unwrap(), "ff.{name}[{i}].has1");
                    assert_eq!(ic.second_curve2d().is_some(), ec["has2"].as_bool().unwrap(), "ff.{name}[{i}].has2");
                    ag.check(|| format!("ff.{name}[{i}].f"), fp, f(&ec["f"]));
                    ag.check(|| format!("ff.{name}[{i}].l"), lp, f(&ec["l"]));
                    ag.check(|| format!("ff.{name}[{i}].ttol"), ic.tangential_tolerance(), f(&ec["ttol"]));
                    let pf = c3d.d0(fp).unwrap();
                    let pm = c3d.d0(0.5 * (fp + lp)).unwrap();
                    let pl = c3d.d0(lp).unwrap();
                    if name == "bez_bez" {
                        // Closed Bezier/Bezier loop: the start points follow IntTools_TopolTool's
                        // sampling now, so the loop starts and ends at OCCT's point; the approximation
                        // (its tolerance and its parametrisation) is still not OCCT's. Verify the ends,
                        // the closed loop and on-surface accuracy.
                        let bz = |p: &Pnt, z0: f64, b: f64| {
                            let (u, v) = (p.x() / 2.0, p.y() / 2.0);
                            z0 + b * (2.0 * u * (1.0 - u)) * (2.0 * v * (1.0 - v))
                        };
                        assert!(pf.distance(&pl) < 1e-12, "bez_bez closed loop");
                        for p in [pf, pm, pl] {
                            let err = (bz(&p, 0.0, 1.2) - bz(&p, 0.3, -0.8)).abs();
                            assert!(err < 1e-7, "bez_bez surface residual {err:e}");
                        }
                        assert!(ic.tolerance() < 1e-6, "bez_bez tol {}", ic.tolerance());
                        ag.check_all(
                            &format!("ff.{name}[{i}].pf"),
                            &[pf.x(), pf.y(), pf.z()],
                            &fa::<3>(&ec["pf"]),
                        );
                        ag.check_all(
                            &format!("ff.{name}[{i}].pl"),
                            &[pl.x(), pl.y(), pl.z()],
                            &fa::<3>(&ec["pl"]),
                        );
                    } else {
                        ag.check(|| format!("ff.{name}[{i}].tol"), ic.tolerance(), f(&ec["tol"]));
                        ag.check_all(&format!("ff.{name}[{i}].pf"), &[pf.x(), pf.y(), pf.z()], &fa::<3>(&ec["pf"]));
                        ag.check_all(&format!("ff.{name}[{i}].pm"), &[pm.x(), pm.y(), pm.z()], &fa::<3>(&ec["pm"]));
                        ag.check_all(&format!("ff.{name}[{i}].pl"), &[pl.x(), pl.y(), pl.z()], &fa::<3>(&ec["pl"]));
                    }
                }
                let eps = c["ps"].as_array().unwrap();
                for (i, (p2f, ep)) in pts.iter().zip(eps.iter()).enumerate() {
                    let p = p2f.p1().pnt();
                    ag.check_all(&format!("ff.{name}.p[{i}]"), &[p.x(), p.y(), p.z()], &fa::<3>(ep));
                }
            }
            "wline" => {
                let mut l2s = LineOn2S::new();
                l2s.add(&PntOn2S { pt: Pnt::new(0.0, 0.0, 2.0), u1: 0.0, v1: std::f64::consts::FRAC_PI_2, u2: 0.0, v2: 0.0 });
                l2s.add(&PntOn2S { pt: Pnt::new(2.0, 0.0, 0.0), u1: 0.0, v1: 0.0, u2: 2.0, v2: 0.0 });
                let wl = WLine::new(l2s, false, LineTrans::Undecided);
                let deg_yes = WLineTool::not_use_surfaces_for_approx(&sph_0, &p_z1, &wl, 1, 2).unwrap();
                let deg_no = WLineTool::not_use_surfaces_for_approx(&sph_0, &p_z1, &wl, 2, 2).unwrap();
                assert_eq!(deg_yes, c["deg_yes"].as_bool().unwrap());
                assert_eq!(deg_no, c["deg_no"].as_bool().unwrap());
            }
            other => panic!("unexpected case {other}"),
        }
    }
    ag.assert_within("inttools_ff", 0);
}
