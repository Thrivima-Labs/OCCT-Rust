//! BSplCLib curve modification against OCCT 8.0.2 (goldens/bspl_modify.json, oracle/bspl_modify.cpp).

mod common;
use common::*;
use occt_bspl::bsplclib as b;
use occt_testkit::{f, fs, golden, Agreement};

fn i(v: &serde_json::Value) -> i32 {
    v.as_i64().unwrap() as i32
}

fn wo(rat: bool, v: &mut [f64]) -> Option<&mut [f64]> {
    if rat {
        Some(v)
    } else {
        None
    }
}

#[test]
fn modification() {
    let mut a = Agreement::default();
    let mut counts = [0usize; 8];
    for case in golden("bspl_modify") {
        if case["kind"] == "bezier" {
            let poles = fs(&case["poles"]);
            let p3: Vec<[f64; 3]> = poles.chunks(3).map(|p| [p[0], p[1], p[2]]).collect();
            let w = case.get("weights").map(fs);
            let nd = i(&case["nd"]);
            let mut np = vec![[0.0; 3]; nd as usize + 1];
            let mut nw = vec![0.0; nd as usize + 1];
            b::bezier_increase_degree(nd, &p3, w.as_deref(), &mut np, if w.is_some() { Some(&mut nw) } else { None });
            a.check_all("bezier IncreaseDegree", np.as_flattened(), &fs(&case["np"]));
            if w.is_some() {
                a.check_all("bezier IncreaseDegree w", &nw, &fs(&case["nw"]));
            }
            counts[7] += 1;
            continue;
        }
        let c = curve(&case);
        let (d, per) = (c.deg, c.periodic);
        if std::env::var("BSPL_DEBUG").is_ok() {
            eprintln!("case deg {} periodic {} knots {:?} mults {:?}", d, per, c.knots, c.mults);
        }
        let (k, m) = (&c.knots[..], &c.mults[..]);
        let w = c.w.as_deref();
        let rat = w.is_some();
        let np = c.p3.len();
        let nk = k.len();

        // InsertKnots
        let ak = fs(&case["ak"]);
        let am = ints(&case["am"]);
        let add = case["add"].as_bool().unwrap();
        let flat = case["flatadd"].as_bool().unwrap();
        let amo = if flat { None } else { Some(&am[..]) };
        let prep = b::prepare_insert_knots(d, per, k, m, &ak, amo, 0.0, add);
        assert_eq!(prep.is_some(), case["ins_ok"].as_bool().unwrap());
        if let Some((nbp, nbk)) = prep {
            let mut p = vec![[0.0; 3]; nbp as usize];
            let mut nw = vec![0.0; nbp as usize];
            let mut kk = vec![0.0; nbk as usize];
            let mut mm = vec![0; nbk as usize];
            b::insert_knots_poles(d, per, &c.p3, w, k, m, &ak, amo, &mut p, wo(rat, &mut nw), &mut kk, &mut mm, 0.0, add);
            a.check_all("InsertKnots poles", p.as_flattened(), &fs(&case["ins_p"]));
            a.check_all("InsertKnots knots", &kk, &fs(&case["ins_k"]));
            assert_eq!(mm, ints(&case["ins_m"]));
            if rat {
                a.check_all("InsertKnots weights", &nw, &fs(&case["ins_w"]));
            }
            counts[0] += 1;
        }
        // InsertKnot
        {
            let um = i(&case["ik_m"]);
            let n = np + um as usize;
            let mut p = vec![[0.0; 3]; n];
            let mut nw = vec![0.0; n];
            b::insert_knot(f(&case["ik_u"]), um, d, per, &c.p3, w, k, m, &mut p, wo(rat, &mut nw));
            a.check_all("InsertKnot poles", p.as_flattened(), &fs(&case["ik_p"]));
            if rat {
                a.check_all("InsertKnot weights", &nw, &fs(&case["ik_w"]));
            }
            counts[1] += 1;
        }
        if case.get("rm_i").is_some() {
            let (ki, target) = (i(&case["rm_i"]), i(&case["rm_m"]));
            let n = np + (target - m[ki as usize - 1]) as usize;
            let mut p = vec![[0.0; 3]; n];
            let mut nw = vec![0.0; n];
            b::raise_multiplicity(ki, target, d, per, &c.p3, w, k, m, &mut p, wo(rat, &mut nw));
            a.check_all("RaiseMultiplicity poles", p.as_flattened(), &fs(&case["rm_p"]));
            if rat {
                a.check_all("RaiseMultiplicity weights", &nw, &fs(&case["rm_w"]));
            }
            counts[2] += 1;
        }
        if case.get("rk_i").is_some() {
            let (idx, mult) = (i(&case["rk_i"]), i(&case["rk_m"]));
            let first = if per { 1 } else { b::first_u_knot_index(d, m) + 1 };
            let last = if per { nk as i32 } else { b::last_u_knot_index(d, m) - 1 };
            let the = if per && idx == first { last } else { idx };
            let nnp = np - (m[the as usize - 1] - mult) as usize;
            let nnk = if mult > 0 { nk } else { nk - 1 };
            let mut p = vec![[0.0; 3]; nnp];
            let mut nw = vec![0.0; nnp];
            let mut kk = vec![0.0; nnk];
            let mut mm = vec![0; nnk];
            let ok = b::remove_knot_poles(idx, mult, d, per, &c.p3, w, k, m, &mut p, wo(rat, &mut nw), &mut kk, &mut mm, f(&case["rk_tol"]));
            assert_eq!(ok, case["rk_ok"].as_bool().unwrap(), "RemoveKnot ok");
            if ok {
                a.check_all("RemoveKnot poles", p.as_flattened(), &fs(&case["rk_p"]));
                a.check_all("RemoveKnot knots", &kk, &fs(&case["rk_k"]));
                assert_eq!(mm, ints(&case["rk_mu"]));
                if rat {
                    a.check_all("RemoveKnot weights", &nw, &fs(&case["rk_w"]));
                }
                counts[3] += 1;
            }
        }
        if case.get("id_d").is_some() {
            let nd = i(&case["id_d"]);
            let (fi, li) = if per { (1, nk as i32) } else { (b::first_u_knot_index(d, m), b::last_u_knot_index(d, m)) };
            let nnp = np + ((nd - d) * (li - fi)) as usize;
            let nnk = b::increase_degree_count_knots(d, nd, per, m) as usize;
            let mut p = vec![[0.0; 3]; nnp];
            let mut nw = vec![0.0; nnp];
            let mut kk = vec![0.0; nnk];
            let mut mm = vec![0; nnk];
            b::increase_degree_poles(d, nd, per, &c.p3, w, k, m, &mut p, wo(rat, &mut nw), &mut kk, &mut mm);
            a.check_all("IncreaseDegree poles", p.as_flattened(), &fs(&case["id_p"]));
            a.check_all("IncreaseDegree knots", &kk, &fs(&case["id_k"]));
            assert_eq!(mm, ints(&case["id_m"]));
            if rat {
                a.check_all("IncreaseDegree weights", &nw, &fs(&case["id_w"]));
            }
            counts[4] += 1;
        }
        if per {
            let (nbk, nbp) = b::prepare_unperiodize(d, m);
            let mut p = vec![[0.0; 3]; nbp as usize];
            let mut nw = vec![0.0; nbp as usize];
            let mut kk = vec![0.0; nbk as usize];
            let mut mm = vec![0; nbk as usize];
            b::unperiodize_poles(d, m, k, &c.p3, w, &mut mm, &mut kk, &mut p, wo(rat, &mut nw));
            a.check_all("Unperiodize poles", p.as_flattened(), &fs(&case["up_p"]));
            a.check_all("Unperiodize knots", &kk, &fs(&case["up_k"]));
            assert_eq!(mm, ints(&case["up_m"]));
            if rat {
                a.check_all("Unperiodize weights", &nw, &fs(&case["up_w"]));
            }
            counts[5] += 1;
        }
        {
            let tu = fs(&case["tr_u"]);
            let (nbk, nbp) = b::prepare_trimming(d, per, k, m, tu[0], tu[1]);
            let mut p = vec![[0.0; 3]; nbp as usize];
            let mut nw = vec![0.0; nbp as usize];
            let mut kk = vec![0.0; nbk as usize];
            let mut mm = vec![0; nbk as usize];
            let r = b::trimming_poles(d, per, k, m, &c.p3, w, tu[0], tu[1], &mut kk, &mut mm, &mut p, wo(rat, &mut nw));
            assert_eq!(r.is_ok(), case["tr_ok"].as_bool().unwrap(), "Trimming ok");
            if r.is_ok() {
                a.check_all("Trimming poles", p.as_flattened(), &fs(&case["tr_p"]));
                a.check_all("Trimming knots", &kk, &fs(&case["tr_k"]));
                assert_eq!(mm, ints(&case["tr_m"]));
                if rat {
                    a.check_all("Trimming weights", &nw, &fs(&case["tr_w"]));
                }
                counts[6] += 1;
            }
        }
    }
    eprintln!("insert {} insert1 {} raise {} remove {} degree {} unperiodize {} trim {} bezier {}", counts[0], counts[1], counts[2], counts[3], counts[4], counts[5], counts[6], counts[7]);
    a.assert_within("BSplCLib modification", 0);
}
