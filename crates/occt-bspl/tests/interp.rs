//! BSplCLib::BuildSchoenbergPoints, BuildBSpMatrix, FactorBandedMatrix, SolveBandedSystem and Interpolate against
//! OCCT 8.0.2 (goldens/bspl_interp.json, oracle/bspl_interp.cpp).

mod common;
use common::*;
use occt_bspl::bsplclib as b;
use occt_testkit::{fs, golden, Agreement};

#[test]
fn interpolation() {
    let names = ["Schoenberg points", "BuildBSpMatrix", "FactorBandedMatrix", "SolveBandedSystem", "SolveBandedSystem rational", "Interpolate"];
    let mut ag: Vec<Agreement> = names.iter().map(|_| Agreement::default()).collect();
    let (mut ncase, mut nfail) = (0, 0);
    for case in golden("bspl_interp") {
        ncase += 1;
        let deg = case["deg"].as_i64().unwrap() as i32;
        let fk = fs(&case["flat"]);
        let prm = fs(&case["params"]);
        let co = ints(&case["contact"]);
        let gi = ints(&case["ints"]);
        let np = prm.len();
        let mut sch = vec![0.0; np];
        b::build_schoenberg_points(deg, &fk, &mut sch);
        ag[0].check_all("schoenberg", &sch, &fs(&case["schoenberg"]));

        let band = (2 * deg + 1) as usize;
        let mut m = vec![0.0; np * band];
        let (ub, lb) = b::build_bsp_matrix(&prm, &co, &fk, deg, &mut m).unwrap();
        assert_eq!([gi[0], gi[1], gi[2]], [0, ub, lb]);
        ag[1].check_all("built", &m, &fs(&case["built"]));
        let f = b::factor_banded_matrix(&mut m, ub, lb);
        match f {
            Ok(()) => assert_eq!(gi[3], 0),
            Err(p) => {
                assert_eq!((gi[3], gi[4]), (1, p));
                nfail += 1;
            }
        }
        ag[2].check_all("factored", &m, &fs(&case["factored"]));

        let rhs = fs(&case["rhs"]);
        let sol = fs(&case["sol"]);
        let mut at = 0;
        let mut gk = 5;
        for dim in 1..=4usize {
            let mut a = rhs[at..at + np * dim].to_vec();
            if f.is_ok() {
                assert_eq!(b::solve_banded_system(&m, ub, lb, dim, &mut a), gi[gk]);
                ag[3].check_all("solve", &a, &sol[at..at + np * dim]);
            }
            gk += 1;
            at += np * dim;
        }
        let (rp, rw, rsol) = (fs(&case["rp"]), fs(&case["rw"]), fs(&case["rsol"]));
        for hom in 0..2 {
            let mut p = rp[hom * np * 3..(hom + 1) * np * 3].to_vec();
            let mut w = rw[hom * np..(hom + 1) * np].to_vec();
            if f.is_ok() {
                assert_eq!(b::solve_banded_system_rational(&m, ub, lb, hom == 1, 3, &mut p, &mut w), gi[gk]);
                let base = hom * np * 4;
                ag[4].check_all("solve rational poles", &p, &rsol[base..base + np * 3]);
                ag[4].check_all("solve rational weights", &w, &rsol[base + np * 3..base + np * 4]);
            }
            gk += 1;
        }

        let ip = fs(&case["ip"]);
        let mut a = rhs[at..at + np * 2].to_vec();
        at += np * 2;
        let ok = b::interpolate(deg, &fk, &prm, &co, 2, &mut a).is_ok();
        assert_eq!(ok as i32, gi[gk]);
        if ok {
            ag[5].check_all("interpolate 2d", &a, &ip[..np * 2]);
        }
        let mut p = rhs[at..at + np * 3].to_vec();
        let mut w = rhs[at + np * 3..at + np * 4].to_vec();
        at += np * 4;
        let ok = b::interpolate_rational(deg, &fk, &prm, &co, 3, &mut p, &mut w).is_ok();
        assert_eq!(ok as i32, gi[gk + 2]);
        if ok {
            ag[5].check_all("interpolate rational poles", &p, &ip[np * 2..np * 5]);
            ag[5].check_all("interpolate rational weights", &w, &ip[np * 5..np * 6]);
        }
        let mut g: Vec<[f64; 3]> = rhs[at..at + np * 3].chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        let ok = b::interpolate_poles(deg, &fk, &prm, &co, &mut g).is_ok();
        assert_eq!(ok as i32, gi[gk + 4]);
        if ok {
            let flat: Vec<f64> = g.iter().flatten().copied().collect();
            ag[5].check_all("interpolate gp_Pnt", &flat, &ip[np * 6..np * 9]);
        }
    }
    for (a, name) in ag.iter().zip(names) {
        a.assert_within(name, 0);
    }
    eprintln!("{ncase} interpolation cases, {nfail} singular factorisations");
}
