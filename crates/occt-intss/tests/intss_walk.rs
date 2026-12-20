//! IntWalk_PWalking and IntWalk_TheInt2S against goldens/intss_walk.json (oracle/intss_walk.cpp): walks on surface
//! pairs weighted to the hard cases (tangency, seams, poles and apexes, singular cylinder pairs, several-branch
//! free-form pairs, trimmed and bounded boxes), PutToBoundary + SeekAdditionalPoints after each walk,
//! PerformFirstPoint, Int2S::Perform with and without ChoixIso, and the minimisation helpers. Every flag, point
//! count and surface evaluation count must match; every double is compared in ulps. See docs/intss/walk.md.
use occt_geom::bezier_surface::BezierSurface;
use occt_geom::bspline_surface::BSplineSurface;
use occt_geom::surface::Surface as GSurface;
use occt_geom::{ConicalSurface, CylindricalSurface, GeomAdaptorSurface, Plane, SphericalSurface, ToroidalSurface};
use occt_gp::{Ax3, Dir, Pnt};
use occt_intss::adaptor::Surface;
use occt_intss::intimp::{eval, ConstIsoparametric, Int2S};
use occt_intss::intsurf::LineOn2S;
use occt_intss::intwalk::PWalking;
use occt_testkit::{f, fa, fs, golden, Agreement};
use serde_json::Value;
use std::sync::Arc;

fn ax3(v: &Value) -> Ax3 {
    let a = fs(v);
    Ax3::new(
        Pnt::new(a[0], a[1], a[2]),
        Dir::new(a[3], a[4], a[5]).unwrap(),
        Dir::new(a[6], a[7], a[8]).unwrap(),
    )
    .unwrap()
}

fn poles(v: &Value) -> Vec<Pnt> {
    fs(v).chunks(3).map(|c| Pnt::new(c[0], c[1], c[2])).collect()
}
fn ints(v: &Value) -> Vec<i32> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i32).collect()
}
fn int(v: &Value) -> i64 {
    v.as_i64().unwrap_or_else(|| panic!("not an integer: {v}"))
}

/// The adaptor the oracle built: GeomAdaptor_Surface(S) or GeomAdaptor_Surface(S, U1, U2, V1, V2).
fn surf(v: &Value) -> Surface {
    let g = match v["k"].as_str().unwrap() {
        "pln" => GSurface::Plane(Plane::new(ax3(&v["ax"]))),
        "cyl" => GSurface::Cylinder(CylindricalSurface::new(ax3(&v["ax"]), f(&v["r"])).unwrap()),
        "con" => GSurface::Cone(ConicalSurface::new(ax3(&v["ax"]), f(&v["ang"]), f(&v["r"])).unwrap()),
        "sph" => GSurface::Sphere(SphericalSurface::new(ax3(&v["ax"]), f(&v["r"])).unwrap()),
        "tor" => GSurface::Torus(ToroidalSurface::new(ax3(&v["ax"]), f(&v["r"]), f(&v["r2"])).unwrap()),
        "bsp" => {
            let p = poles(&v["p"]);
            let nv = int(&v["nv"]) as usize;
            let (uk, vk, um, vm) = (fs(&v["uk"]), fs(&v["vk"]), ints(&v["um"]), ints(&v["vm"]));
            let (ud, vd, up) = (int(&v["ud"]) as i32, int(&v["vd"]) as i32, int(&v["up"]) != 0);
            GSurface::BSpline(if v.get("w").is_some() {
                BSplineSurface::new_rational(&p, &fs(&v["w"]), nv, &uk, &vk, &um, &vm, ud, vd, up, false).unwrap()
            } else {
                BSplineSurface::new(&p, nv, &uk, &vk, &um, &vm, ud, vd, up, false).unwrap()
            })
        }
        "bez" => {
            let p = poles(&v["p"]);
            let nv = int(&v["nv"]) as usize;
            GSurface::Bezier(if v.get("w").is_some() {
                BezierSurface::new_rational(&p, &fs(&v["w"]), nv).unwrap()
            } else {
                BezierSurface::new(&p, nv).unwrap()
            })
        }
        k => panic!("surface kind {k}"),
    };
    let h = Arc::new(g);
    let a = match v.get("b") {
        Some(b) => {
            let b = fa::<4>(b);
            GeomAdaptorSurface::with_bounds(&h, b[0], b[1], b[2], b[3], 0.0, 0.0).unwrap()
        }
        None => GeomAdaptorSurface::new(&h).unwrap(),
    };
    Surface::from(a)
}

fn line_values(l: &LineOn2S) -> Vec<f64> {
    let mut v = Vec::with_capacity(7 * l.nb_points() as usize);
    for p in l.points() {
        let (x, y, z) = p.value().coord();
        let (a, b, c, d) = p.parameters();
        v.extend_from_slice(&[x, y, z, a, b, c, d]);
    }
    v
}
fn counts() -> Vec<f64> {
    eval::counts().iter().map(|&c| c as f64).collect()
}

/// Tallies of one kind of record: cases, those agreeing on every flag and count, and the doubles.
#[derive(Default)]
struct Tally {
    cases: u64,
    same_flags: u64,
    same_counts: u64,
    errors_agreed: u64,
    nums: Agreement,
    first_bad: Vec<String>,
}
impl Tally {
    fn flag_mismatch(&mut self, msg: String) {
        if self.first_bad.len() < 8 {
            self.first_bad.push(msg);
        }
    }
}

/// Compares a line point by point; on a length or value mismatch, reports the first point that differs.
fn cmp_line(t: &mut Tally, what: &str, i: usize, rust: &[f64], occt: &[f64]) -> bool {
    if rust.len() != occt.len() {
        let first = rust.iter().zip(occt).position(|(a, b)| a != b).map(|k| k / 7 + 1);
        t.flag_mismatch(format!(
            "case {i} {what}: {} points vs {} (first differing point {first:?})",
            rust.len() / 7,
            occt.len() / 7
        ));
        return false;
    }
    t.nums.check_all(&format!("case {i} {what}"), rust, occt);
    true
}

fn walk(i: usize, c: &Value, t: &mut Tally) {
    let s1 = surf(&c["s1"]);
    let s2 = surf(&c["s2"]);
    let [tt, ep, df, inc] = fa::<4>(&c["prm"]);
    let st = fa::<4>(&c["st"]);
    eval::reset_counts();
    let run = || -> occt_intss::Result<(PWalking<'_>, Vec<f64>)> {
        let pw = if int(&c["ctor"]) == 1 {
            PWalking::with_start(&s1, &s2, tt, ep, df, inc, st[0], st[1], st[2], st[3])?
        } else {
            let mut pw = PWalking::new(&s1, &s2, tt, ep, df, inc)?;
            match c.get("bd") {
                Some(b) => {
                    let b = fa::<8>(b);
                    pw.perform_bounded(&st, b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7])?
                }
                None => pw.perform(&st)?,
            }
            pw
        };
        Ok((pw, counts()))
    };
    t.cases += 1;
    let (mut pw, cnt) = match run() {
        Ok(x) => x,
        Err(e) => {
            if c.get("e").is_some() {
                t.errors_agreed += 1;
                t.same_flags += 1;
                t.same_counts += 1;
            } else {
                t.flag_mismatch(format!("case {i}: rust error {e:?}, OCCT none"));
            }
            return;
        }
    };
    if c.get("e").is_some() {
        t.flag_mismatch(format!("case {i}: OCCT raised, rust did not"));
        return;
    }
    let mut flags_ok = pw.is_done() == (int(&c["done"]) != 0);
    let counts_ok = cnt == fs(&c["cnt"]);
    if !counts_ok {
        t.flag_mismatch(format!("case {i}: walk evaluation counts {cnt:?} vs {:?}", fs(&c["cnt"])));
    }
    if pw.is_done() && flags_ok {
        let (td, ti) = pw.tangent_at_line().unwrap();
        let r = [
            pw.nb_points().unwrap() as i64,
            pw.is_closed().unwrap() as i64,
            pw.tangent_at_first().unwrap() as i64,
            pw.tangent_at_last().unwrap() as i64,
            ti as i64,
        ];
        let o = [int(&c["n"]), int(&c["cl"]), int(&c["tf"]), int(&c["tl"]), int(&c["ti"])];
        if r != o {
            flags_ok = false;
            t.flag_mismatch(format!("case {i}: n/closed/tgfirst/tglast/tgindex {r:?} vs {o:?}"));
        }
        t.nums.check_all(&format!("case {i} td"), &[td.x(), td.y(), td.z()], &fs(&c["td"]));
        let ms: Vec<f64> = (0..4).map(|k| pw.max_step(k).unwrap()).collect();
        t.nums.check_all(&format!("case {i} maxstep"), &ms, &fs(&c["ms"]));
        flags_ok &= cmp_line(t, "line", i, &line_values(pw.line().unwrap()), &fs(&c["pts"]));
        if let Some(want) = c.get("sapn") {
            eval::reset_counts();
            let ptb = pw.put_to_boundary(&s1, &s2);
            let sap = ptb.and_then(|p| pw.seek_additional_points(&s1, &s2, int(want) as i32).map(|s| (p, s)));
            match sap {
                Ok((p, s)) => {
                    if (p as i64, s as i64) != (int(&c["ptb"]), int(&c["sap"])) {
                        flags_ok = false;
                        t.flag_mismatch(format!("case {i}: PutToBoundary/SeekAdditionalPoints {p}/{s}"));
                    }
                    if counts() != fs(&c["cnt2"]) {
                        t.flag_mismatch(format!("case {i}: boundary counts {:?} vs {:?}", counts(), fs(&c["cnt2"])));
                    }
                    flags_ok &= cmp_line(t, "line2", i, &line_values(pw.line().unwrap()), &fs(&c["pts2"]));
                }
                Err(e) => {
                    flags_ok = false;
                    t.flag_mismatch(format!("case {i}: boundary error {e:?}"));
                }
            }
        }
    } else if !flags_ok {
        t.flag_mismatch(format!("case {i}: IsDone {} vs {}", pw.is_done(), c["done"]));
    }
    t.same_flags += flags_ok as u64;
    t.same_counts += counts_ok as u64;
}

fn first(i: usize, c: &Value, t: &mut Tally) {
    let s1 = surf(&c["s1"]);
    let s2 = surf(&c["s2"]);
    let st = fa::<4>(&c["st"]);
    t.cases += 1;
    eval::reset_counts();
    let r = PWalking::new(&s1, &s2, 1e-7, 1e-6, 0.01, 0.05).and_then(|mut pw| pw.perform_first_point(&st));
    match (r, c.get("e")) {
        (Err(_), Some(_)) => {
            t.errors_agreed += 1;
            t.same_flags += 1;
            t.same_counts += 1;
        }
        (Ok(p), None) => {
            let ok = p.is_some() == (int(&c["ok"]) != 0);
            t.same_flags += ok as u64;
            if !ok {
                t.flag_mismatch(format!("case {i}: first point {}", p.is_some()));
            }
            if counts() == fs(&c["cnt"]) {
                t.same_counts += 1;
            } else {
                t.flag_mismatch(format!("case {i}: first counts {:?} vs {:?}", counts(), fs(&c["cnt"])));
            }
            if let (Some(p), true) = (p, ok) {
                let (x, y, z) = p.value().coord();
                let (a, b, cc, d) = p.parameters();
                t.nums.check_all(&format!("case {i} first"), &[x, y, z, a, b, cc, d], &fs(&c["p"]));
            }
        }
        (r, _) => t.flag_mismatch(format!("case {i}: first error {:?} vs {}", r.err(), c.get("e").is_some())),
    }
}

fn int2s(i: usize, c: &Value, t: &mut Tally) {
    let s1 = surf(&c["s1"]);
    let s2 = surf(&c["s2"]);
    let st = fa::<4>(&c["st"]);
    let k = int(&c["k"]);
    t.cases += 1;
    eval::reset_counts();
    let r = (|| -> occt_intss::Result<(ConstIsoparametric, Int2S<'_>)> {
        let mut it = Int2S::new(&s1, &s2, f(&c["tt"]))?;
        let mut root = it.new_solver();
        let iso = if k < 0 {
            it.perform(&st, &mut root)?
        } else {
            it.perform_iso(&st, &mut root, ConstIsoparametric::from_index(k as usize))?
        };
        Ok((iso, it))
    })();
    let (iso, it) = match (r, c.get("e")) {
        (Ok(x), None) => x,
        (Err(_), Some(_)) => {
            t.errors_agreed += 1;
            t.same_flags += 1;
            t.same_counts += 1;
            return;
        }
        (r, _) => {
            t.flag_mismatch(format!("case {i}: int2s error {:?} vs {}", r.err(), c.get("e").is_some()));
            return;
        }
    };
    let mut ok = iso.index() as i64 == int(&c["iso"]) && it.is_empty() == (int(&c["empty"]) != 0);
    if ok && !it.is_empty() {
        let p = it.point().unwrap();
        let (x, y, z) = p.value().coord();
        let (a, b, cc, d) = p.parameters();
        t.nums.check_all(&format!("case {i} i2s point"), &[x, y, z, a, b, cc, d], &fs(&c["p"]));
        let tg = it.is_tangent().unwrap();
        ok &= tg == (int(&c["tg"]) != 0);
        if ok && !tg {
            let d = it.direction().unwrap();
            let d1 = it.direction_on_s1().unwrap();
            let d2 = it.direction_on_s2().unwrap();
            t.nums.check_all(
                &format!("case {i} i2s dir"),
                &[d.x(), d.y(), d.z(), d1.x(), d1.y(), d2.x(), d2.y()],
                &fs(&c["d"]),
            );
        }
    }
    if !ok {
        t.flag_mismatch(format!("case {i}: int2s iso/empty/tangent differ"));
    }
    t.same_flags += ok as u64;
    if counts() == fs(&c["cnt"]) {
        t.same_counts += 1;
    } else {
        t.flag_mismatch(format!("case {i}: int2s counts {:?} vs {:?}", counts(), fs(&c["cnt"])));
    }
}

fn helper(i: usize, c: &Value, t: &mut Tally) {
    let s1 = surf(&c["s1"]);
    let s2 = surf(&c["s2"]);
    let inp = fa::<4>(&c["in"]);
    t.cases += 1;
    let pw = PWalking::new(&s1, &s2, 1e-7, 1e-6, 0.01, 0.05).unwrap();
    eval::reset_counts();
    let op = c["op"].as_str().unwrap();
    let r: occt_intss::Result<(bool, Vec<f64>)> = match op {
        "dmg" => {
            let mut a = inp;
            let step = [1e-4; 4];
            let s0 = (int(&c["step"]) != 0).then_some(&step);
            pw.distance_minimize_by_gradient(&s1, &s2, &mut a, s0).map(|ok| (ok, a.to_vec()))
        }
        "dme" => {
            let (mut u, mut v) = (inp[0], inp[1]);
            let step = [0.5, 0.7];
            let s0 = (int(&c["step"]) != 0).then_some(&step);
            let p0 = eval::value(&s2, inp[2], inp[3]).unwrap();
            pw.distance_minimize_by_extrema(&s1, &p0, &mut u, &mut v, s0).map(|ok| (ok, vec![u, v]))
        }
        _ => {
            let mut a = inp;
            pw.handle_single_singular_point(&s1, &s2, f(&c["tol"]), &mut a).map(|ok| (ok, a.to_vec()))
        }
    };
    match (r, c.get("e")) {
        (Ok((ok, out)), None) => {
            let same = ok as i64 == int(&c["ok"]);
            t.same_flags += same as u64;
            if !same {
                t.flag_mismatch(format!("case {i}: {op} ok {ok}"));
            }
            t.nums.check_all(&format!("case {i} {op}"), &out, &fs(&c["out"]));
            if counts() == fs(&c["cnt"]) {
                t.same_counts += 1;
            } else {
                t.flag_mismatch(format!("case {i}: {op} counts {:?} vs {:?}", counts(), fs(&c["cnt"])));
            }
        }
        (Err(_), Some(_)) => {
            t.errors_agreed += 1;
            t.same_flags += 1;
            t.same_counts += 1;
        }
        (r, _) => t.flag_mismatch(format!("case {i}: {op} error {:?} vs {}", r.err(), c.get("e").is_some())),
    }
}

fn report(name: &str, t: &Tally) {
    eprintln!(
        "{name}: {} cases, flags equal {}, evaluation counts equal {}, errors agreed {}",
        t.cases, t.same_flags, t.same_counts, t.errors_agreed
    );
    for m in &t.first_bad {
        eprintln!("  {m}");
    }
}

fn run(name: &str) {
    let cases = golden(name);
    let (mut w, mut fp, mut is, mut hp) = (Tally::default(), Tally::default(), Tally::default(), Tally::default());
    for (i, c) in cases.iter().enumerate() {
        match c["op"].as_str().unwrap() {
            "walk" => walk(i, c, &mut w),
            "first" => first(i, c, &mut fp),
            "i2s" => int2s(i, c, &mut is),
            _ => helper(i, c, &mut hp),
        }
    }
    for (what, t) in [("PWalking", &w), ("PerformFirstPoint", &fp), ("Int2S", &is), ("minimisers", &hp)] {
        let what = format!("{name} {what}");
        report(&what, t);
        t.nums.assert_within(&what, 0);
        assert_eq!(t.same_flags, t.cases, "{what}: flags differ");
        assert_eq!(t.same_counts, t.cases, "{what}: evaluation counts differ");
    }
}

#[test]
fn intss_walk() {
    run("intss_walk");
}

/// Tangent and nearly tangent pairs, equal-radii cylinders, apexes, trimmed and bounded boxes, the start-point
/// constructor (oracle/bin/intss_walk 12 hard).
#[test]
fn intss_walk_hard() {
    run("intss_walk_hard");
}
