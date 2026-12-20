//! BSplSLib and BSplSLib_Cache against OCCT 8.0.2 (goldens/bspl_surf.json, oracle/bspl_surf.cpp).

mod common;
use common::*;
use occt_bspl::bsplslib::{self as sl, Surface};
use occt_bspl::scache::SurfaceCache;
use occt_testkit::{fs, golden, Agreement};
use serde_json::Value;

fn i(v: &Value) -> i32 {
    v.as_i64().unwrap() as i32
}

fn grid(v: &Value) -> Vec<[f64; 3]> {
    fs(v).chunks(3).map(|p| [p[0], p[1], p[2]]).collect()
}

fn wo(rat: bool, v: &mut [f64]) -> Option<&mut [f64]> {
    if rat {
        Some(v)
    } else {
        None
    }
}

#[test]
fn surfaces() {
    let names = ["D0..D3", "flat knots", "homogeneous", "DN", "old cache", "BSplSLib_Cache", "modification"];
    let mut ag: Vec<Agreement> = names.iter().map(|_| Agreement::default()).collect();
    let mut nmod = [0usize; 4];
    for case in golden("bspl_surf") {
        let (ud, vd) = (i(&case["udeg"]), i(&case["vdeg"]));
        let (up, vp) = (case["uper"].as_bool().unwrap(), case["vper"].as_bool().unwrap());
        let uk = fs(&case["uknots"]);
        let vk = fs(&case["vknots"]);
        let um = ints(&case["umults"]);
        let vm = ints(&case["vmults"]);
        let uf = fs(&case["uflat"]);
        let vf = fs(&case["vflat"]);
        let nv = case["nv"].as_u64().unwrap() as usize;
        let poles = grid(&case["poles"]);
        let w = case.get("weights").map(fs);
        let rat = w.is_some();
        let nu = poles.len() / nv;
        let s = Surface {
            poles: &poles,
            nb_v: nv,
            weights: w.as_deref(),
            uknots: &uk,
            vknots: &vk,
            umults: Some(&um),
            vmults: Some(&vm),
            udegree: ud,
            vdegree: vd,
            urational: rat,
            vrational: rat,
            uperiodic: up,
            vperiodic: vp,
        };
        let sf = Surface { uknots: &uf, vknots: &vf, umults: None, vmults: None, ..s };
        let tag = format!("deg {ud}x{vd} per {up}/{vp} rat {rat}");
        let uv = fs(&case["uv"]);
        let (mut ev, mut fl, mut hom, mut dn) = (vec![], vec![], vec![], vec![]);
        let dnn = ints(&case["dnn"]);
        let mut dk = 0;
        for (k, p) in uv.chunks(2).enumerate() {
            let (u, v) = (p[0], p[1]);
            push(&mut ev, sl::d0(u, v, 0, 0, &s).unwrap());
            for x in sl::d1(u, v, 0, 0, &s).unwrap() {
                push(&mut ev, x);
            }
            for x in sl::d2(u, v, 0, 0, &s).unwrap() {
                push(&mut ev, x);
            }
            for x in sl::d3(u, v, 0, 0, &s).unwrap() {
                push(&mut ev, x);
            }
            push(&mut fl, sl::d0(u, v, 0, 0, &sf).unwrap());
            for x in sl::d2(u, v, 0, 0, &sf).unwrap() {
                push(&mut fl, x);
            }
            let (p0, w0) = sl::homogeneous_d0(u, v, 0, 0, &s).unwrap();
            push(&mut hom, p0);
            hom.push(w0);
            let (n, d) = sl::homogeneous_d1(u, v, 0, 0, &s).unwrap();
            for x in n {
                push(&mut hom, x);
            }
            push(&mut hom, d);
            if k < 4 {
                for _ in 0..3 {
                    let (a, b) = (dnn[dk], dnn[dk + 1]);
                    dk += 2;
                    push(&mut dn, sl::dn(u, v, a, b, 0, 0, &s).unwrap());
                }
            }
        }
        ag[0].check_all(&tag, &ev, &fs(&case["ev"]));
        ag[1].check_all(&tag, &fl, &fs(&case["fl"]));
        ag[2].check_all(&tag, &hom, &fs(&case["hom"]));
        ag[3].check_all(&tag, &dn, &fs(&case["dn"]));
        if let (Some(w), Some(isr)) = (&w, case.get("isr")) {
            let isr = ints(isr);
            for q in isr.chunks(5) {
                if q[0] == 0 {
                    continue;
                }
                assert_eq!(sl::is_rational(w, nv, q[0], q[1], q[2], q[3], 0.0) as i32, q[4], "IsRational {q:?}");
            }
        }

        // old cache
        let sp = ints(&case["ospan"]);
        let (su, sv) = (sp[0] as usize, sp[1] as usize);
        let (u0, ul, v0, vl) = (uf[su - 1], uf[su] - uf[su - 1], vf[sv - 1], vf[sv] - vf[sv - 1]);
        let (mn, mx) = (ud.min(vd) as usize, ud.max(vd) as usize);
        let mut cp = vec![[0.0; 3]; (mx + 1) * (mn + 1)];
        let mut cw = vec![0.0; (mx + 1) * (mn + 1)];
        sl::build_cache(u0, v0, ul, vl, up, vp, ud, vd, su as i32, sv as i32, &uf, &vf, &poles, nv, w.as_deref(), &mut cp, wo(rat, &mut cw)).unwrap();
        let mut oc: Vec<f64> = cp.as_flattened().to_vec();
        if rat {
            oc.extend_from_slice(&cw);
        }
        let cwo = if rat { Some(&cw[..]) } else { None };
        for p in fs(&case["ouv"]).chunks(2) {
            let (u, v) = (p[0], p[1]);
            push(&mut oc, sl::cache_d0(u, v, ud, vd, u0, v0, ul, vl, &cp, cwo));
            for x in sl::cache_d1(u, v, ud, vd, u0, v0, ul, vl, &cp, cwo) {
                push(&mut oc, x);
            }
            for x in sl::cache_d2(u, v, ud, vd, u0, v0, ul, vl, &cp, cwo) {
                push(&mut oc, x);
            }
        }
        ag[4].check_all(&tag, &oc, &fs(&case["old"]));

        // BSplSLib_Cache
        let mut c = SurfaceCache::new(ud, up, &uf, vd, vp, &vf, rat);
        let mut sc = vec![];
        for p in uv.chunks(2) {
            let (u, v) = (p[0], p[1]);
            if !c.is_cache_valid(u, v) {
                c.build_cache(u, v, &uf, &vf, &poles, nv, w.as_deref()).unwrap();
            }
            push(&mut sc, c.d0(u, v));
            for x in c.d1(u, v) {
                push(&mut sc, x);
            }
            // OCCT's D2 output order is P, Vu, Vv, Vuu, Vvv, Vuv: same as ours.
            for x in c.d2(u, v) {
                push(&mut sc, x);
            }
        }
        ag[5].check_all(&tag, &sc, &fs(&case["sc"]));

        // modification
        let udir = case["udir"].as_bool().unwrap();
        let (deg, per, k, m) = if udir { (ud, up, &uk, &um) } else { (vd, vp, &vk, &vm) };
        let nk = k.len();
        let mdim = |n_dir: usize| if udir { (n_dir, nv) } else { (nu, n_dir) };
        let a = &mut ag[6];
        {
            let ak = fs(&case["ak"]);
            let am = ints(&case["am"]);
            let (nbp, nbk) = occt_bspl::bsplclib::prepare_insert_knots(deg, per, k, m, &ak, Some(&am), 0.0, true).unwrap();
            let (rows, cols) = mdim(nbp as usize);
            let mut np = vec![[0.0; 3]; rows * cols];
            let mut nw = vec![0.0; rows * cols];
            let mut kk = vec![0.0; nbk as usize];
            let mut mm = vec![0; nbk as usize];
            sl::insert_knots(udir, deg, per, &poles, nv, w.as_deref(), k, m, &ak, Some(&am), &mut np, cols, wo(rat, &mut nw), &mut kk, &mut mm, 0.0, true);
            a.check_all("InsertKnots", np.as_flattened(), &fs(&case["ins_p"]));
            a.check_all("InsertKnots k", &kk, &fs(&case["ins_k"]));
            assert_eq!(mm, ints(&case["ins_m"]));
            if rat {
                a.check_all("InsertKnots w", &nw, &fs(&case["ins_w"]));
            }
            nmod[0] += 1;
        }
        if case.get("id_d").is_some() {
            let nd = i(&case["id_d"]);
            let (f, l) = if per { (1, nk as i32) } else { (occt_bspl::bsplclib::first_u_knot_index(deg, m), occt_bspl::bsplclib::last_u_knot_index(deg, m)) };
            let n_dir = (if udir { nu } else { nv }) + ((nd - deg) * (l - f)) as usize;
            let nnk = occt_bspl::bsplclib::increase_degree_count_knots(deg, nd, per, m) as usize;
            let (rows, cols) = mdim(n_dir);
            let mut np = vec![[0.0; 3]; rows * cols];
            let mut nw = vec![0.0; rows * cols];
            let mut kk = vec![0.0; nnk];
            let mut mm = vec![0; nnk];
            sl::increase_degree(udir, deg, nd, per, &poles, nv, w.as_deref(), k, m, &mut np, cols, wo(rat, &mut nw), &mut kk, &mut mm);
            a.check_all("IncreaseDegree", np.as_flattened(), &fs(&case["id_p"]));
            a.check_all("IncreaseDegree k", &kk, &fs(&case["id_k"]));
            assert_eq!(mm, ints(&case["id_m"]));
            if rat {
                a.check_all("IncreaseDegree w", &nw, &fs(&case["id_w"]));
            }
            nmod[1] += 1;
        }
        if case.get("rk_i").is_some() {
            let (idx, mult) = (i(&case["rk_i"]), i(&case["rk_m"]));
            let first = if per { 1 } else { occt_bspl::bsplclib::first_u_knot_index(deg, m) + 1 };
            let last = if per { nk as i32 } else { occt_bspl::bsplclib::last_u_knot_index(deg, m) - 1 };
            let the = if per && idx == first { last } else { idx };
            let n_dir = (if udir { nu } else { nv }) - (m[the as usize - 1] - mult) as usize;
            let nnk = if mult > 0 { nk } else { nk - 1 };
            let (rows, cols) = mdim(n_dir);
            let mut np = vec![[0.0; 3]; rows * cols];
            let mut nw = vec![0.0; rows * cols];
            let mut kk = vec![0.0; nnk];
            let mut mm = vec![0; nnk];
            let ok = sl::remove_knot(udir, idx, mult, deg, per, &poles, nv, w.as_deref(), k, m, &mut np, cols, wo(rat, &mut nw), &mut kk, &mut mm, 1e300);
            assert_eq!(ok, case["rk_ok"].as_bool().unwrap());
            if ok {
                a.check_all("RemoveKnot", np.as_flattened(), &fs(&case["rk_p"]));
                a.check_all("RemoveKnot k", &kk, &fs(&case["rk_k"]));
                assert_eq!(mm, ints(&case["rk_mu"]));
                if rat {
                    a.check_all("RemoveKnot w", &nw, &fs(&case["rk_w"]));
                }
                nmod[2] += 1;
            }
        }
        if per {
            let (nbk, nbp) = occt_bspl::bsplclib::prepare_unperiodize(deg, m);
            let (rows, cols) = mdim(nbp as usize);
            let mut np = vec![[0.0; 3]; rows * cols];
            let mut nw = vec![0.0; rows * cols];
            let mut kk = vec![0.0; nbk as usize];
            let mut mm = vec![0; nbk as usize];
            sl::unperiodize(udir, deg, m, k, &poles, nv, w.as_deref(), &mut mm, &mut kk, &mut np, cols, wo(rat, &mut nw));
            a.check_all("Unperiodize", np.as_flattened(), &fs(&case["up_p"]));
            a.check_all("Unperiodize k", &kk, &fs(&case["up_k"]));
            assert_eq!(mm, ints(&case["up_m"]));
            if rat {
                a.check_all("Unperiodize w", &nw, &fs(&case["up_w"]));
            }
            nmod[3] += 1;
        }
    }
    eprintln!("surface modifications: insert {} degree {} remove {} unperiodize {}", nmod[0], nmod[1], nmod[2], nmod[3]);
    for (a, n) in ag.iter().zip(names) {
        a.assert_within(&format!("BSplSLib {n}"), 0);
    }
}
