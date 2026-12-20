//! BSplCLib_Cache and BSplCLib::BuildCache/CacheD0..D3 against OCCT 8.0.2 (goldens/bspl_cache.json).

mod common;
use common::*;
use occt_bspl::bsplclib as b;
use occt_bspl::cache::CurveCache;
use occt_testkit::{fs, golden, Agreement};

#[test]
fn curve_cache() {
    let (mut a3, mut a2, mut ao) = (Agreement::default(), Agreement::default(), Agreement::default());
    for case in golden("bspl_cache") {
        let c = curve(&case);
        let w = c.w.as_deref();
        let flat = fs(&case["flat"]);
        let mut c3 = CurveCache::<3>::new(c.deg, c.periodic, &flat, w.is_some());
        let mut c2 = CurveCache::<2>::new(c.deg, c.periodic, &flat, w.is_some());
        let (mut r3, mut r2) = (vec![], vec![]);
        for u in fs(&case["u"]) {
            if !c3.is_cache_valid(u) {
                c3.build_cache(u, &flat, &c.p3, w).unwrap();
            }
            if !c2.is_cache_valid(u) {
                c2.build_cache(u, &flat, &c.p2, w).unwrap();
            }
            push(&mut r3, c3.d0(u));
            let (p, v) = c3.d1(u);
            push(&mut r3, p);
            push(&mut r3, v);
            let (p, v1, v2) = c3.d2(u);
            for x in [p, v1, v2] {
                push(&mut r3, x);
            }
            let (p, v1, v2, v3) = c3.d3(u);
            for x in [p, v1, v2, v3] {
                push(&mut r3, x);
            }
            push(&mut r2, c2.d0(u));
            let (p, v) = c2.d1(u);
            push(&mut r2, p);
            push(&mut r2, v);
            let (p, v1, v2) = c2.d2(u);
            for x in [p, v1, v2] {
                push(&mut r2, x);
            }
            let (p, v1, v2, v3) = c2.d3(u);
            for x in [p, v1, v2, v3] {
                push(&mut r2, x);
            }
        }
        let tag = format!("deg {} periodic {} rational {}", c.deg, c.periodic, w.is_some());
        a3.check_all(&format!("cache3 {tag}"), &r3, &fs(&case["r3"]));
        a2.check_all(&format!("cache2 {tag}"), &r2, &fs(&case["r2"]));

        // Old API
        let s = case["span"].as_i64().unwrap() as usize;
        let (start, len) = (flat[s - 1], flat[s] - flat[s - 1]);
        let n = (c.deg + 1) as usize;
        let mut cp = vec![[0.0; 3]; n];
        let mut cw = vec![0.0; n];
        b::build_cache(start, len, c.periodic, c.deg, &flat, &c.p3, w, &mut cp, if w.is_some() { Some(&mut cw) } else { None })
            .unwrap();
        let mut old: Vec<f64> = cp.as_flattened().to_vec();
        if w.is_some() {
            old.extend_from_slice(&cw);
        }
        let pw = if w.is_some() { Some(&cw[..]) } else { None };
        for u in fs(&case["ou"]) {
            push(&mut old, b::cache_d0(u, c.deg, start, len, &cp, pw));
            let (p, v) = b::cache_d1(u, c.deg, start, len, &cp, pw);
            push(&mut old, p);
            push(&mut old, v);
            let (p, v1, v2) = b::cache_d2(u, c.deg, start, len, &cp, pw);
            for x in [p, v1, v2] {
                push(&mut old, x);
            }
            let (p, v1, v2, v3) = b::cache_d3(u, c.deg, start, len, &cp, pw);
            for x in [p, v1, v2, v3] {
                push(&mut old, x);
            }
        }
        ao.check_all(&format!("old {tag}"), &old, &fs(&case["old"]));
    }
    a3.assert_within("BSplCLib_Cache 3D", 0);
    a2.assert_within("BSplCLib_Cache 2D", 0);
    ao.assert_within("BSplCLib::BuildCache/CacheD0..D3", 0);
}
