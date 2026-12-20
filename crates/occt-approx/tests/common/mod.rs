//! Shared golden readers for the occt-approx tests.
#![allow(dead_code)]

use occt_approx::line_tool::{MultiLine, MultiPointConstraint};
use occt_testkit::fs;
use serde_json::Value;

pub fn ints(v: &Value) -> Vec<i32> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i32).collect()
}

pub fn int(v: &Value) -> i32 {
    v.as_i64().unwrap() as i32
}

/// The MultiLine of apx::ML::json.
pub fn multiline(c: &Value) -> MultiLine {
    let (n3, n2) = (int(&c["n3"]), int(&c["n2"]));
    let pts = fs(&c["pts"]);
    let nc = (3 * n3 + 2 * n2) as usize;
    let np = pts.len() / nc;
    let (tg, tv, cg, cv) = (ints(&c["tg"]), fs(&c["tv"]), ints(&c["cg"]), fs(&c["cv"]));
    let mut ml = MultiLine::new(np as i32).unwrap();
    let set = |m: &mut MultiPointConstraint, v: &[f64], curv: bool| {
        let mut o = 0;
        for i in 1..=n3 {
            let t = [v[o], v[o + 1], v[o + 2]];
            if curv { m.set_curv(i, t).unwrap() } else { m.set_tang(i, t).unwrap() }
            o += 3;
        }
        for i in 1..=n2 {
            let t = [v[o], v[o + 1]];
            if curv { m.set_curv2d(n3 + i, t).unwrap() } else { m.set_tang2d(n3 + i, t).unwrap() }
            o += 2;
        }
    };
    for j in 1..=np {
        let mut m = MultiPointConstraint::new(n3, n2);
        let mut o = (j - 1) * nc;
        for i in 1..=n3 {
            m.mp.set_point(i, [pts[o], pts[o + 1], pts[o + 2]]);
            o += 3;
        }
        for i in 1..=n2 {
            m.mp.set_point2d(n3 + i, [pts[o], pts[o + 1]]);
            o += 2;
        }
        for (k, &g) in tg.iter().enumerate() {
            if g as usize == j {
                set(&mut m, &tv[k * nc..(k + 1) * nc], false);
            }
        }
        for (k, &g) in cg.iter().enumerate() {
            if g as usize == j {
                set(&mut m, &cv[k * nc..(k + 1) * nc], true);
            }
        }
        ml.set_value(j as i32, m).unwrap();
    }
    ml
}
