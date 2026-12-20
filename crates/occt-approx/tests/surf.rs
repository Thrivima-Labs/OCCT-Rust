//! GeomAPI_PointsToBSplineSurface against goldens/approx_surf.json (oracle/approx_surf.cpp).

mod common;
use common::{int, ints};
use occt_approx::bspl_compute_line::ParametrizationType;
use occt_approx::points_to_bspline::Shape;
use occt_approx::points_to_bspline_surface::{approximate, approximate_z, interpolate, interpolate_z};
use occt_geom::surface::GeomSurface;
use occt_testkit::{f, fs, golden, Agreement};

#[test]
fn points_to_bspline_surface() {
    let mut agr = Agreement::default();
    let (mut n, mut done, mut errs, mut ints_ok) = (0, 0, 0, 0u64);
    let mut per_cases = 0;
    for c in golden("approx_surf") {
        n += 1;
        let (form, nu, nv) = (int(&c["form"]), int(&c["nu"]) as usize, int(&c["nv"]) as usize);
        let pts = fs(&c["pts"]);
        let grid: Vec<Vec<[f64; 3]>> = (0..nu).map(|i| (0..nv).map(|j| { let k = 3 * (i * nv + j); [pts[k], pts[k + 1], pts[k + 2]] }).collect()).collect();
        let z: Vec<Vec<f64>> = grid.iter().map(|r| r.iter().map(|p| p[2]).collect()).collect();
        let (dmin, dmax, cont, tol) = (int(&c["dmin"]), int(&c["dmax"]), Shape::from_i32(int(&c["cont"])), f(&c["tol"]));
        let par = ParametrizationType::from_i32(int(&c["par"]));
        let per = int(&c["per"]) != 0;
        let (x0, dx, y0, dy) = (f(&c["x0"]), f(&c["dx"]), f(&c["y0"]), f(&c["dy"]));
        let r = match form {
            0 => approximate(&grid, par, dmin, dmax, cont, tol, per),
            1 => interpolate(&grid, par, per),
            2 => approximate_z(&z, x0, dx, y0, dy, dmin, dmax, cont, tol),
            _ => interpolate_z(&z, x0, dx, y0, dy),
        };
        if c.get("e").is_some() {
            assert!(r.is_err(), "case {n}: OCCT threw, Rust did not");
            errs += 1;
            continue;
        }
        let s = match r {
            Ok(s) => s,
            Err(e) => panic!("case {n}: Rust error {e:?}, OCCT did not throw"),
        };
        done += 1;
        per_cases += per as i32;
        let p: Vec<f64> = s.poles().iter().flat_map(|q| [q.x(), q.y(), q.z()]).collect();
        agr.check_all(&format!("case {n} poles"), &p, &fs(&c["poles"]));
        agr.check_all(&format!("case {n} uk"), s.u_knots(), &fs(&c["uk"]));
        agr.check_all(&format!("case {n} vk"), s.v_knots(), &fs(&c["vk"]));
        assert_eq!(s.nb_v_poles(), int(&c["nvp"]), "case {n} nvp");
        assert_eq!(s.u_multiplicities(), ints(&c["um"]).as_slice(), "case {n} um");
        assert_eq!(s.v_multiplicities(), ints(&c["vm"]).as_slice(), "case {n} vm");
        assert_eq!(s.u_degree(), int(&c["ud"]), "case {n} ud");
        assert_eq!(s.v_degree(), int(&c["vd"]), "case {n} vd");
        assert_eq!(s.is_u_periodic() as i32, int(&c["up"]), "case {n} up");
        ints_ok += 5 + (s.u_multiplicities().len() + s.v_multiplicities().len()) as u64;
    }
    println!("points_to_bspline_surface: {n} cases, {done} surfaces ({per_cases} periodic), {errs} OCCT throws agreed, {ints_ok} integers equal");
    agr.assert_within("GeomAPI_PointsToBSplineSurface", 0);
}

