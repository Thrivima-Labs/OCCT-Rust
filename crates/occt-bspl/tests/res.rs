//! BSplCLib::Resolution, EvalBsplineBasis, the flat-knot Eval (no extrapolation) and BSplSLib::Resolution against
//! OCCT 8.0.2 (goldens/bspl_res.json, oracle/bspl_res.cpp).

mod common;
use common::*;
use occt_bspl::bsplclib as b;
use occt_bspl::bsplslib::{self as sl, Surface};
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;

fn eval_poles(c: &C, dim: usize) -> Vec<f64> {
    let np = c.p3.len();
    let n = if c.periodic { np + c.deg as usize } else { np };
    let mut p = Vec::new();
    for i in 0..n {
        for k in 0..dim {
            p.push(c.p3[i % np][k % 3] + if k >= 3 { 1.5 * k as f64 } else { 0.0 });
        }
    }
    p
}

fn eval_weights(c: &C) -> Vec<f64> {
    let np = c.p3.len();
    let n = if c.periodic { np + c.deg as usize } else { np };
    let w = c.w.as_ref().unwrap();
    (0..n).map(|i| w[i % np]).collect()
}

fn b_(v: &Value) -> bool {
    v.as_bool().unwrap()
}

#[test]
fn resolution_and_basis() {
    let names = ["curve Resolution", "EvalBsplineBasis", "Eval", "Eval rational", "Eval point", "surface Resolution"];
    let mut ag: Vec<Agreement> = names.iter().map(|_| Agreement::default()).collect();
    let mut nints = 0usize;
    let mut ncurve = 0usize;
    for case in golden("bspl_res") {
        if case["kind"] == "surface" {
            let um = ints(&case["umults"]);
            let vm = ints(&case["vmults"]);
            let uk = fs(&case["uknots"]);
            let vk = fs(&case["vknots"]);
            let poles: Vec<[f64; 3]> = fs(&case["poles"]).chunks(3).map(|p| [p[0], p[1], p[2]]).collect();
            let w = fs(&case["weights"]);
            let (ur, vr) = (b_(&case["urat"]), b_(&case["vrat"]));
            let s = Surface {
                poles: &poles,
                nb_v: case["nv"].as_u64().unwrap() as usize,
                weights: if ur || vr { Some(&w) } else { None },
                uknots: &uk,
                vknots: &vk,
                umults: Some(&um),
                vmults: Some(&vm),
                udegree: case["udeg"].as_i64().unwrap() as i32,
                vdegree: case["vdeg"].as_i64().unwrap() as i32,
                urational: ur,
                vrational: vr,
                uperiodic: b_(&case["uper"]),
                vperiodic: b_(&case["vper"]),
            };
            let (ut, vt) = sl::resolution(&s, &um, &vm, f(&case["tol"]));
            ag[5].check_all("surface resolution", &[ut, vt], &fs(&case["res"]));
            continue;
        }
        let n = ncurve;
        ncurve += 1;
        let c = curve(&case);
        let (deg, per) = (c.deg, c.periodic);
        let rational = b_(&case["rational"]);
        let fk = fs(&case["flat"]);
        let tol = f(&case["tol"]);
        let np = c.p3.len();
        let wt = c.w.as_deref().unwrap();
        let w = if rational { Some(wt) } else { None };

        let mut res = Vec::new();
        for dim in 1..=5usize {
            let mut p = Vec::new();
            for i in 0..np {
                for k in 0..dim {
                    p.push(c.p3[i][k % 3] * if k >= 3 { 0.7 } else { 1.0 });
                }
            }
            res.push(b::resolution(&p, dim, np as i32, w, &fk, deg, tol));
        }
        res.push(b::resolution_poles(&c.p2, w, &fk, deg, tol));
        res.push(b::resolution_poles(&c.p3, w, &fk, deg, tol));
        ag[0].check_all("resolution", &res, &fs(&case["res"]));

        let gi = ints(&case["ints"]);
        let gbasis = fs(&case["basis"]);
        let (gev, gevr, gevw, gpts) = (fs(&case["ev"]), fs(&case["evr"]), fs(&case["evw"]), fs(&case["pts"]));
        let (mut ii, mut ib, mut ie, mut ir, mut iw, mut ip) = (0, 0, 0, 0, 0, 0);
        let order = deg + 1;
        for &u in &fs(&case["u"]) {
            for req in [0, 1, 2, deg + 1] {
                if req > deg + 1 || (req == 1 && !n.is_multiple_of(2)) || (req == 2 && n.is_multiple_of(2)) {
                    continue;
                }
                let lr = if req >= order { order - 1 } else { req };
                let len = (lr as usize + 1) * order as usize;
                let mut basis = vec![0.0; len];
                let r = b::eval_bspline_basis(req, order, &fk, u, per && req % 2 == 1, &mut basis, order as usize);
                let (code, first) = (gi[ii], gi[ii + 1]);
                ii += 2;
                nints += 2;
                match r {
                    Ok(fi) => {
                        assert_eq!((0, first), (code, fi), "EvalBsplineBasis first index, u={u}");
                        ag[1].check_all("basis", &basis, &gbasis[ib..ib + len]);
                    }
                    Err(e) => assert_eq!(e, code, "EvalBsplineBasis error code"),
                }
                ib += len;
            }
            for dim in 1..=4usize {
                let p = eval_poles(&c, dim);
                let pw = eval_weights(&c);
                for req in [0, 1, deg + 1] {
                    if (req == 1 && deg <= 1) || (dim != 3 && req > 1) {
                        continue;
                    }
                    let em = [gi[ii], gi[ii + 1]];
                    ii += 2;
                    let lr = if req >= order { deg } else { req } as usize;
                    let mut out = vec![0.0; (lr + 1) * dim];
                    b::eval_extrap(u, per, req, em, deg, &fk, dim, &p, &mut out).unwrap();
                    ag[2].check_all("eval", &out, &gev[ie..ie + out.len()]);
                    ie += out.len();
                    let mut pr = vec![0.0; (lr + 1) * dim];
                    let mut wr = vec![0.0; (lr + 1) * dim];
                    b::eval_extrap_rational(u, per, req, em, deg, &fk, dim, &p, &pw, &mut pr, &mut wr).unwrap();
                    ag[3].check_all("eval rational poles", &pr, &gevr[ir..ir + pr.len()]);
                    ir += pr.len();
                    ag[3].check_all("eval rational weights", &wr[..lr + 1], &gevw[iw..iw + lr + 1]);
                    iw += lr + 1;
                }
            }
            let p3: Vec<[f64; 3]> = eval_poles(&c, 3).chunks(3).map(|p| [p[0], p[1], p[2]]).collect();
            let p2: Vec<[f64; 2]> = eval_poles(&c, 2).chunks(2).map(|p| [p[0], p[1]]).collect();
            let pw = eval_weights(&c);
            for hom in [false, true] {
                let (a, wa) = b::eval_point(u, per, hom, [deg, deg], deg, &fk, &p3, &pw).unwrap();
                let (bb, wb) = b::eval_point(u, per, hom, [deg, deg], deg, &fk, &p2, &pw).unwrap();
                ag[4].check_all("eval point", &[a[0], a[1], a[2], wa, bb[0], bb[1], wb], &gpts[ip..ip + 7]);
                ip += 7;
            }
        }
        assert_eq!((ii, ib, ie, ir, iw, ip), (gi.len(), gbasis.len(), gev.len(), gevr.len(), gevw.len(), gpts.len()));
    }
    for (a, name) in ag.iter().zip(names) {
        a.assert_within(name, 0);
    }
    println!("{ncurve} curves, {nints} integer results exact");
}
