use std::sync::Arc;

use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface};
use occt_brepbuilder::{make_face, MakeEdge, MakeFace, MakeVertex, MakeWire};
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{
    BSplineCurve, BSplineSurface, Circle, ConicalSurface, Curve, CylindricalSurface, Ellipse,
    GeomCurve, HCurve, HSurface, Line, SphericalSurface, Surface, ToroidalSurface, TrimmedCurve,
};
use occt_gp::{Ax2, Ax3, Circ, Dir, Dir2d, Lin, Pln, Pnt, Pnt2d};
use occt_inttools::int_tools;
use occt_inttools::{
    Curve3d, CurveRangeSample, FClass2d, MarkedRangeSet, Root, ShrunkRange, SurfaceRangeSample,
    Tools, TopolTool,
};
use occt_testkit::{f, fa, golden, Agreement};
use occt_topo::Builder;
use occt_topo::{Edge, Face};

fn make_bspl_curve(bump: bool) -> HCurve {
    let poles = vec![
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(1.0, if bump { 1.5 } else { 0.5 }, 0.25),
        Pnt::new(2.0, if bump { -1.0 } else { 0.8 }, 0.5),
        Pnt::new(3.0, 0.0, 1.0),
    ];
    Arc::new(Curve::BSpline(
        BSplineCurve::new(poles, vec![0.0, 1.0], vec![4, 4], 3, false).unwrap(),
    ))
}

fn make_bspl_surface() -> HSurface {
    let mut poles = Vec::with_capacity(16);
    for i in 0..4 {
        for j in 0..4 {
            let x = i as f64;
            let y = j as f64;
            let z = 0.4 * (x * 0.9).sin() * (y * 0.7).cos();
            poles.push(Pnt::new(x, y, z));
        }
    }
    Arc::new(Surface::BSpline(
        BSplineSurface::new(&poles, 4, &[0.0, 1.0], &[0.0, 1.0], &[4, 4], &[4, 4], 3, 3, false, false).unwrap(),
    ))
}

fn make_rect_face(x0: f64, y0: f64, x1: f64, y1: f64, z: f64) -> Face {
    let pln = Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, z), Dir::new(0.0, 0.0, 1.0).unwrap()));
    MakeFace::surface_bounds(&make_face::plane(&pln), x0, x1, y0, y1, 1e-7)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
}

fn make_face_with_hole() -> Face {
    let pln = Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()));
    let hs = make_face::plane(&pln);
    let e0 = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(10.0, 0.0, 0.0)).unwrap().edge().unwrap().clone();
    let e1 = MakeEdge::from_points(&Pnt::new(10.0, 0.0, 0.0), &Pnt::new(10.0, 10.0, 0.0)).unwrap().edge().unwrap().clone();
    let e2 = MakeEdge::from_points(&Pnt::new(10.0, 10.0, 0.0), &Pnt::new(0.0, 10.0, 0.0)).unwrap().edge().unwrap().clone();
    let e3 = MakeEdge::from_points(&Pnt::new(0.0, 10.0, 0.0), &Pnt::new(0.0, 0.0, 0.0)).unwrap().edge().unwrap().clone();
    let wo = MakeWire::from_edges(&[e0, e1, e2, e3]).unwrap().wire().unwrap().clone();
    let mut mf = MakeFace::surface_wire(&hs, &wo, true).unwrap();
    let h0 = MakeEdge::from_points(&Pnt::new(3.0, 3.0, 0.0), &Pnt::new(3.0, 7.0, 0.0)).unwrap().edge().unwrap().clone();
    let h1 = MakeEdge::from_points(&Pnt::new(3.0, 7.0, 0.0), &Pnt::new(7.0, 7.0, 0.0)).unwrap().edge().unwrap().clone();
    let h2 = MakeEdge::from_points(&Pnt::new(7.0, 7.0, 0.0), &Pnt::new(7.0, 3.0, 0.0)).unwrap().edge().unwrap().clone();
    let h3 = MakeEdge::from_points(&Pnt::new(7.0, 3.0, 0.0), &Pnt::new(3.0, 3.0, 0.0)).unwrap().edge().unwrap().clone();
    let wi = MakeWire::from_edges(&[h0, h1, h2, h3]).unwrap().wire().unwrap().clone();
    mf.add(&wi).unwrap();
    mf.face_result().unwrap().clone()
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * ((self.next() >> 11) as f64 * (1.0 / 9007199254740992.0))
    }
}

#[test]
fn inttools_core_differential() {
    let cases = golden("inttools_core");
    let mut ag = Agreement::default();
    let mut rng = Rng(0x1770015C07E0001);

    for c in &cases {
        match c["k"].as_str().unwrap() {
            "mrs" => {
                let mut mrs = MarkedRangeSet::from_boundaries(0.0, 10.0, 0);
                mrs.insert_range(2.0, 4.0, 2);
                mrs.insert_range(6.0, 8.0, 1);
                mrs.insert_range(3.0, 5.0, 2);
                assert_eq!(mrs.length(), c["n"].as_i64().unwrap() as i32);
                assert_eq!(mrs.get_index(3.5), c["idx"].as_i64().unwrap() as i32);
                for (i, item) in c["rs"].as_array().unwrap().iter().enumerate() {
                    let r = mrs.range(i as i32 + 1);
                    ag.check(|| format!("mrs[{i}].f"), r.first(), f(&item["f"]));
                    ag.check(|| format!("mrs[{i}].l"), r.last(), f(&item["l"]));
                    assert_eq!(mrs.flag(i as i32 + 1), item["fl"].as_i64().unwrap() as i32);
                }
            }
            "sample" => {
                let mut crs = CurveRangeSample::new(2);
                crs.set_range_index(3);
                let r = crs.get_range(0.0, 10.0, 4);
                let srs = SurfaceRangeSample::new(1, 2, 1, 2);
                let ru = srs.get_range_u(0.0, 8.0, 3);
                let rv = srs.get_range_v(-2.0, 6.0, 5);
                ag.check_all("sample.r", &[r.first(), r.last()], &fa::<2>(&c["r"]));
                ag.check_all("sample.ru", &[ru.first(), ru.last()], &fa::<2>(&c["ru"]));
                ag.check_all("sample.rv", &[rv.first(), rv.last()], &fa::<2>(&c["rv"]));
            }
            "roots" => {
                let vals = [3.0, 1.0, 1.0001, 1.0002, 2.0, 2.0001];
                let types = [0, 0, 0, 0, 1, 2];
                let f1s = [1.0, -1.0, 1.0, 1.0, 0.0, 0.5];
                let f2s = [-1.0, 1.0, -1.0, -1.0, 0.0, 0.0];
                let mut seq = Vec::new();
                for i in 0..6 {
                    let mut rt = Root::new(vals[i], types[i]);
                    rt.set_interval(vals[i] - 0.1, vals[i] + 0.1, f1s[i], f2s[i]);
                    seq.push(rt);
                }
                int_tools::remove_identical_roots(&mut seq, 1e-2);
                int_tools::sort_roots(&mut seq, 1e-2);
                int_tools::find_root_states(&mut seq, 1e-6);
                let items = c["items"].as_array().unwrap();
                assert_eq!(seq.len(), items.len());
                for (i, item) in items.iter().enumerate() {
                    ag.check(|| format!("roots[{i}]"), seq[i].root(), f(&item["r"]));
                    assert_eq!(seq[i].root_type(), item["t"].as_i64().unwrap() as i32);
                    assert_eq!(seq[i].state_before() as i32, item["sb"].as_i64().unwrap() as i32);
                    assert_eq!(seq[i].state_after() as i32, item["sa"].as_i64().unwrap() as i32);
                }
            }
            "statics" => {
                let e_lin = MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(3.0, 4.0, 0.0)).unwrap().edge().unwrap().clone();
                let circ = Circ::new(Ax2::new(Pnt::new(1.0, 2.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(), 2.5).unwrap();
                let e_circ = MakeEdge::curve_params(&MakeEdge::circle(&circ), 0.0, std::f64::consts::PI).unwrap().edge().unwrap().clone();
                let bs = make_bspl_curve(true);
                let e_bs = MakeEdge::curve(&bs).unwrap().edge().unwrap().clone();
                let lens = [
                    int_tools::length(&e_lin).unwrap(),
                    int_tools::length(&e_circ).unwrap(),
                    int_tools::length(&e_bs).unwrap(),
                ];
                ag.check_all("statics.len", &lens, &fa::<3>(&c["len"]));

                let gl: HCurve = Arc::new(Curve::Line(Line::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap())));
                let gc: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&circ)));
                let ge: HCurve = Arc::new(Curve::Ellipse(Ellipse::new(Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(), 4.0, 2.0).unwrap()));
                let (st_l, par_l) = int_tools::parameter(&Pnt::new(2.5, 1.0, 0.0), &gl).unwrap();
                let (st_c, par_c) = int_tools::parameter(&Pnt::new(1.0, 4.5, 0.0), &gc).unwrap();
                let (st_e, par_e) = int_tools::parameter(&Pnt::new(0.0, 2.0, 0.0), &ge).unwrap();
                let (st_b, par_b) = int_tools::parameter(&bs.d0(0.35).unwrap(), &bs).unwrap();
                let exp_pst: Vec<i32> = c["pst"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect();
                assert_eq!(vec![st_l, st_c, st_e, st_b], exp_pst);
                ag.check_all("statics.par", &[par_l, par_c, par_e, par_b], &fa::<4>(&c["par"]));

                let (rs_l, rad_l) = int_tools::get_radius(&BRepAdaptorCurve::new(&e_lin).unwrap(), 0.0, 5.0).unwrap();
                let (rs_c, rad_c) = int_tools::get_radius(&BRepAdaptorCurve::new(&e_circ).unwrap(), 0.0, std::f64::consts::PI).unwrap();
                let (rs_b, rad_b) = int_tools::get_radius(&BRepAdaptorCurve::new(&e_bs).unwrap(), 0.1, 0.6).unwrap();
                let exp_rst: Vec<i32> = c["rst"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect();
                assert_eq!(vec![rs_l, rs_c, rs_b], exp_rst);
                ag.check_all("statics.rad", &[rad_l, rad_c, rad_b], &fa::<3>(&c["rad"]));
            }
            "sr" => {
                let name = c["name"].as_str().unwrap();
                let (e, t1, t2): (Edge, f64, f64) = match name {
                    "line" => (MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(2.0, 0.0, 0.0)).unwrap().edge().unwrap().clone(), 0.0, 2.0),
                    "circ" => {
                        let circ = Circ::new(Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(), 1.5).unwrap();
                        (MakeEdge::curve_params(&MakeEdge::circle(&circ), 0.0, std::f64::consts::PI).unwrap().edge().unwrap().clone(), 0.0, std::f64::consts::PI)
                    }
                    "bspl" => (MakeEdge::curve(&make_bspl_curve(true)).unwrap().edge().unwrap().clone(), 0.0, 1.0),
                    "short" => (MakeEdge::from_points(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(0.05, 0.0, 0.0)).unwrap().edge().unwrap().clone(), 0.0, 0.05),
                    _ => panic!("unknown sr {name}"),
                };
                let bac = BRepAdaptorCurve::new(&e).unwrap();
                let v1 = MakeVertex::new(&bac.geom_curve().value(t1).unwrap());
                let v2 = MakeVertex::new(&bac.geom_curve().value(t2).unwrap());
                let b = Builder;
                b.update_vertex_tol(&v1, 0.05).unwrap();
                b.update_vertex_tol(&v2, 0.05).unwrap();
                let mut sr = ShrunkRange::new();
                sr.set_data(e, t1, t2, v1, v2);
                sr.perform().unwrap();
                assert_eq!(sr.is_done(), c["done"].as_bool().unwrap(), "sr.{name}.done");
                let (s1, s2) = sr.shrunk_range();
                ag.check_all(&format!("sr.{name}.s"), &[s1, s2], &fa::<2>(&c["s"]));
                ag.check(|| format!("sr.{name}.len"), sr.length(), f(&c["len"]));
            }
            "tools_num" => {
                let i = c["i"].as_i64().unwrap();
                let x1 = rng.uniform(-2.0, 2.0);
                let y1 = rng.uniform(-2.0, 2.0);
                let z1 = rng.uniform(-2.0, 2.0);
                let dx = rng.uniform(-0.2, 0.2);
                let dy = rng.uniform(-0.2, 0.2);
                let dz = rng.uniform(-0.2, 0.2);
                let r1 = rng.uniform(0.01, 0.2);
                let r2 = rng.uniform(0.01, 0.2);
                let m1 = rng.uniform(-5.0, 0.0);
                let m2 = rng.uniform(1.0, 10.0);
                let ang = rng.uniform(0.1, std::f64::consts::FRAC_PI_2);
                let p1 = Pnt::new(x1, y1, z1);
                let p2 = Pnt::new(p1.x() + dx, p1.y() + dy, p1.z() + dz);
                let cvv = Tools::compute_vv(&MakeVertex::new(&p1), &MakeVertex::new(&p2));
                assert_eq!(cvv, c["cvv"].as_i64().unwrap() as i32, "cvv.{i}");
                let mid = Tools::intermediate_point(m1, m2);
                let ir = Tools::compute_int_range(r1, r2, ang);
                ag.check(|| format!("tools.mid.{i}"), mid, f(&c["mid"]));
                ag.check(|| format!("tools.ir.{i}"), ir, f(&c["ir"]));
            }
            "segpln" => {
                let pln = Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 1.0), Dir::new(0.0, 0.0, 1.0).unwrap()));
                let lin = Lin::new(occt_gp::Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 1.0, 1.0).unwrap()));
                let (st, pr, tp, tol_out, tpmin, tpmax) = Tools::seg_pln(&lin, 0.0, 5.0, 1e-4, &pln, 1e-4);
                assert_eq!(st, c["st"].as_i64().unwrap() as i32);
                ag.check_all("segpln.p", &[pr.x(), pr.y(), pr.z()], &fa::<3>(&c["p"]));
                ag.check_all("segpln.v", &[tp, tol_out, tpmin, tpmax], &fa::<4>(&c["v"]));
            }
            "tools_misc" => {
                let gc: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&Circ::new(Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(), 2.0).unwrap())));
                let ic_c = Curve3d::new(Some(gc), None, None, 1e-4, 1e-4);
                let sc_out = Tools::split_curve(&ic_c).unwrap();
                assert_eq!(sc_out.len(), c["split_ok"].as_i64().unwrap() as usize);

                let l1: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(Arc::new(Curve::Line(Line::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap()))), 0.0, 2.0, true, true).unwrap()));
                let l2: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(Arc::new(Curve::Line(Line::from_pnt_dir(Pnt::new(0.0, 1.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap()))), 0.0, 2.0, true, true).unwrap()));
                let l3: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(Arc::new(Curve::Line(Line::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 1.0, 0.0).unwrap()))), 0.0, 2.0, true, true).unwrap()));
                let mut lin_in = vec![
                    Curve3d::new(Some(l1), None, None, 0.0, 0.0),
                    Curve3d::new(Some(l2), None, None, 0.0, 0.0),
                    Curve3d::new(Some(l3), None, None, 0.0, 0.0),
                ];
                let lin_out = Tools::reject_lines(&mut lin_in).unwrap();
                assert_eq!(lin_out.len(), c["rej_n"].as_i64().unwrap() as usize);

                let gpln = make_face::plane(&Pln::new(Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap())));
                let g3d: HCurve = Arc::new(Curve::Line(Line::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap())));
                let g2d: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, 0.0), Dir2d::new(1.0, 0.0).unwrap())));
                let ct = Tools::compute_tolerance(&g3d, &g2d, &gpln, 0.0, 5.0, 1e-7).unwrap();
                assert_eq!(ct.is_some(), c["ct_ok"].as_bool().unwrap());
                if let Some((md, mp)) = ct {
                    ag.check_all("tools_misc.ct", &[md, mp], &fa::<2>(&c["ct"]));
                }

                let frect = make_rect_face(0.0, 0.0, 5.0, 5.0, 0.0);
                let clf_in = Tools::classify_point_by_face(&frect, &Pnt2d::new(2.5, 2.5)).unwrap() as i32;
                let clf_out = Tools::classify_point_by_face(&frect, &Pnt2d::new(6.0, 2.5)).unwrap() as i32;
                let exp: Vec<i32> = c["clf"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect();
                assert_eq!(vec![clf_in, clf_out], exp);
            }
            "topol" => {
                let name = c["name"].as_str().unwrap();
                let face = match name {
                    "plane" => make_rect_face(0.0, 0.0, 4.0, 4.0, 0.0),
                    "cyl" => MakeFace::surface_bounds(&Arc::new(Surface::Cylinder(CylindricalSurface::new(Ax3::default(), 2.0).unwrap())), 0.0, std::f64::consts::PI, 0.0, 10.0, 1e-6).unwrap().face_result().unwrap().clone(),
                    "cone" => MakeFace::surface_bounds(&Arc::new(Surface::Cone(ConicalSurface::new(Ax3::default(), std::f64::consts::PI / 6.0, 1.0).unwrap())), 0.0, std::f64::consts::PI, 0.0, 5.0, 1e-6).unwrap().face_result().unwrap().clone(),
                    "sphere" => MakeFace::surface_bounds(&Arc::new(Surface::Sphere(SphericalSurface::new(Ax3::default(), 3.0).unwrap())), 0.0, std::f64::consts::PI, -std::f64::consts::FRAC_PI_4, std::f64::consts::FRAC_PI_4, 1e-6).unwrap().face_result().unwrap().clone(),
                    "torus" => MakeFace::surface_bounds(&Arc::new(Surface::Torus(ToroidalSurface::new(Ax3::default(), 5.0, 1.0).unwrap())), 0.0, std::f64::consts::PI, 0.0, std::f64::consts::PI, 1e-6).unwrap().face_result().unwrap().clone(),
                    "bspl" => MakeFace::surface(&make_bspl_surface(), 1e-6).unwrap().face_result().unwrap().clone(),
                    _ => panic!("unknown topol {name}"),
                };
                let bas = BRepAdaptorSurface::new(&face, false).unwrap();
                let sa = bas.to_surface();
                let mut tt = TopolTool::new(&sa).unwrap();
                tt.compute_sample_points().unwrap();
                let nu = tt.nb_samples_u().unwrap();
                let nv = tt.nb_samples_v().unwrap();
                assert_eq!(nu, c["nu"].as_i64().unwrap() as i32, "topol.{name}.nu");
                assert_eq!(nv, c["nv"].as_i64().unwrap() as i32, "topol.{name}.nv");
                let (sp1, _) = tt.sample_point(1).unwrap();
                let (spm, _) = tt.sample_point((nu * nv + 1) / 2).unwrap();
                ag.check_all(&format!("topol.{name}.sp1"), &[sp1.x(), sp1.y()], &fa::<2>(&c["sp1"]));
                ag.check_all(&format!("topol.{name}.spm"), &[spm.x(), spm.y()], &fa::<2>(&c["spm"]));
            }
            "fclass" => {
                let fc1 = FClass2d::new(&make_rect_face(0.0, 0.0, 5.0, 5.0, 0.0), 1e-7).unwrap();
                let fc2 = FClass2d::new(&make_face_with_hole(), 1e-7).unwrap();
                let fcyl = MakeFace::surface_bounds(&Arc::new(Surface::Cylinder(CylindricalSurface::new(Ax3::default(), 2.0).unwrap())), 0.0, std::f64::consts::PI, 0.0, 4.0, 1e-7).unwrap().face_result().unwrap().clone();
                let fc3 = FClass2d::new(&fcyl, 1e-7).unwrap();
                let r1 = vec![
                    fc1.perform(&Pnt2d::new(2.0, 2.0)).unwrap() as i32,
                    fc1.perform(&Pnt2d::new(-1.0, 2.0)).unwrap() as i32,
                    fc1.perform(&Pnt2d::new(0.0, 2.5)).unwrap() as i32,
                    fc1.test_on_restriction(&Pnt2d::new(0.0, 2.5), 1e-4).unwrap() as i32,
                    fc1.perform_infinite_point().unwrap() as i32,
                    fc1.is_hole() as i32,
                ];
                let e1: Vec<i32> = c["rect"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect();
                assert_eq!(r1, e1, "fclass.rect");
                let r2 = vec![
                    fc2.perform(&Pnt2d::new(1.0, 1.0)).unwrap() as i32,
                    fc2.perform(&Pnt2d::new(5.0, 5.0)).unwrap() as i32,
                    fc2.perform(&Pnt2d::new(9.0, 9.0)).unwrap() as i32,
                    fc2.perform_infinite_point().unwrap() as i32,
                    fc2.is_hole() as i32,
                ];
                let e2: Vec<i32> = c["hole"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect();
                assert_eq!(r2, e2, "fclass.hole");
                let r3 = vec![
                    fc3.perform(&Pnt2d::new(1.0, 2.0)).unwrap() as i32,
                    fc3.perform(&Pnt2d::new(1.0 + 2.0 * std::f64::consts::PI, 2.0)).unwrap() as i32,
                    fc3.perform(&Pnt2d::new(1.0, 5.0)).unwrap() as i32,
                ];
                let e3: Vec<i32> = c["cyl"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap() as i32).collect();
                assert_eq!(r3, e3, "fclass.cyl");
            }
            other => panic!("unexpected case {other}"),
        }
    }
    ag.assert_within("inttools_core", 0);
}
