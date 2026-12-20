//! Pairs written by OCCT 8.0.2 (oracle/shapediff.cpp, goldens/shapediff.json): each pair must get the verdict the
//! oracle states, the differences must carry the numbers the oracle changed, and the measures shapediff reports
//! for each side must equal OCCT's own (BRepGProp, BRepBndLib on the same read-back shape) to 0 ulps.

use occt_shapediff::{compare_texts, Category, Options, Report, Verdict};
use occt_testkit::{f, golden, ulps};
use serde_json::Value;

fn verdict(name: &str) -> Verdict {
    match name {
        "IDENTICAL" => Verdict::Identical,
        "EQUIVALENT" => Verdict::Equivalent,
        _ => Verdict::Different,
    }
}

/// Every measure shapediff computed for one side, against the oracle's; returns how many numbers were compared.
fn check_measures(label: &str, r: &occt_shapediff::Measures, m: &Value) -> usize {
    let mut n = 0;
    let mut eq = |what: &str, rust: f64, occt: f64| {
        assert!(ulps(rust, occt) == 0, "{label}: {what}: shapediff {rust:e} vs OCCT {occt:e} ({} ulps)", ulps(rust, occt));
        n += 1;
    };
    let v = r.volume.as_ref().unwrap_or_else(|| panic!("{label}: volume not computed: {:?}", r.errors));
    eq("volume", v.0, f(&m["volume"]));
    for k in 0..3 {
        eq("volume centre", v.1[k], f(&m["volume_centre"][k]));
    }
    for k in 0..9 {
        eq("inertia", v.2[k], f(&m["inertia"][k]));
    }
    let a = r.area.as_ref().unwrap_or_else(|| panic!("{label}: area not computed: {:?}", r.errors));
    eq("area", a.0, f(&m["area"]));
    for k in 0..3 {
        eq("area centre", a.1[k], f(&m["area_centre"][k]));
    }
    eq("length", r.length.unwrap_or_else(|| panic!("{label}: length not computed: {:?}", r.errors)), f(&m["length"]));
    // BRepBndLib is ported for faces on elementary surfaces and edges on elementary curves only: compared when
    // shapediff could compute it.
    if let Some(b) = r.bbox {
        for k in 0..6 {
            eq("bbox", b[k], f(&m["bbox"][k]));
        }
    }
    n
}

fn at15(x: f64) -> f64 {
    occt_shapediff::fmt::g(x, 15).parse().unwrap()
}

fn has(r: &Report, cat: Category, pred: impl Fn(&occt_shapediff::Difference) -> bool) -> bool {
    r.differences.iter().any(|d| d.category == cat && pred(d))
}

#[test]
fn oracle_pairs_get_the_expected_verdicts_and_numbers() {
    let cases = golden("shapediff");
    let opts = Options::default();
    let (mut n, mut measured, mut bbox_sides) = (0, 0, 0);
    for c in &cases {
        let base = c["base"].as_str().unwrap();
        let kind = c["kind"].as_str().unwrap();
        let label = format!("{base} {kind} {}", c.get("eps").map(|e| e.to_string()).unwrap_or_default());
        let r = compare_texts(c["a"].as_str().unwrap(), c["b"].as_str().unwrap(), &opts).unwrap();
        let want = verdict(c["expect"].as_str().unwrap());
        assert_eq!(r.verdict, want, "{label}:\n{}", r.text());

        measured += check_measures(&format!("{label} A"), &r.measures_a, &c["ma"]);
        measured += check_measures(&format!("{label} B"), &r.measures_b, &c["mb"]);
        bbox_sides += r.measures_a.bbox.is_some() as usize + r.measures_b.bbox.is_some() as usize;

        // The differences name what was changed, with the oracle's numbers.
        match kind {
            "identical" => assert!(r.differences.is_empty() && r.order_differs == 0, "{label}"),
            "reordered" => {
                // Only the whole-shape sums may round differently (summed in another order).
                assert!(r.differences.iter().all(|d| d.category == Category::Measure && !d.beyond), "{label}:\n{}", r.text());
                assert!(r.order_differs > 0, "{label}: children order not noted");
            }
            "vertex" => {
                // Vertex points go through the text at 15 significant digits.
                let (before, after) = (f(&c["before"]), at15(f(&c["after"])));
                assert!(
                    has(&r, Category::Vertex, |d| d.a == Some(before) && d.b == Some(after)),
                    "{label}: no vertex difference {before:e} -> {after:e}:\n{}",
                    r.text()
                );
                // The vertex moved alone: everything else is untouched, its edges' curves too.
                assert!(r.of(Category::Geometry).is_empty() && r.of(Category::Structure).is_empty(), "{label}");
            }
            "surface" => {
                let p = c["param"].as_str().unwrap();
                if p != "plane" && p != "translated" {
                    let (before, after) = (f(&c["before"]), f(&c["after"]));
                    assert!(
                        has(&r, Category::Geometry, |d| d.a == Some(before) && d.b == Some(after)),
                        "{label}: no surface difference {before:e} -> {after:e}:\n{}",
                        r.text()
                    );
                } else {
                    assert!(!r.of(Category::Geometry).is_empty(), "{label}: surface change not reported");
                }
                let eps = f(&c["eps"]);
                // The sampled distance sees the move: of the size of eps (pcurves stay, the surface moves).
                assert!(r.max_face_distance > 0.0 && r.max_face_distance <= 30.0 * eps, "{label}: {}", r.max_face_distance);
                assert!(r.max_face_distance >= 0.1 * eps, "{label}: {}", r.max_face_distance);
            }
            "face_missing" => {
                // The face goes with its wires; its edges and vertices stay, shared with the neighbours (a single
                // face shape keeps nothing).
                let faces = r.unmatched_a.iter().filter(|u| u.starts_with("face")).count();
                assert_eq!(faces, 1, "{label}:\n{}", r.text());
                let face = c["face"].as_u64().unwrap() as usize + 1;
                assert!(r.unmatched_a.contains(&format!("face {face}")), "{label}: {:?}", r.unmatched_a);
                assert!(r.unmatched_b.is_empty(), "{label}:\n{}", r.text());
            }
            "face_reversed" => {
                assert!(r.unmatched_a.is_empty() && r.unmatched_b.is_empty(), "{label}");
                assert!(
                    has(&r, Category::Orientation, |d| d.what.contains(&format!("face {}", c["face"].as_u64().unwrap() + 1))),
                    "{label}: no face orientation difference:\n{}",
                    r.text()
                );
            }
            "larger_box" => {
                let eps = f(&c["eps"]);
                assert!(r.unmatched_a.is_empty() && r.structure_equal, "{label}");
                // The top vertices move by eps along the box's height direction (0.2, 0.3, 0.9)/|.|: the largest
                // coordinate change is eps * 0.9/|(0.2, 0.3, 0.9)|.
                let worst = r.of(Category::Vertex).iter().map(|d| d.abs).fold(0.0, f64::max);
                let z = eps * 0.9 / (0.2f64 * 0.2 + 0.3 * 0.3 + 0.9 * 0.9).sqrt();
                assert!((worst - z).abs() < 1e-12, "{label}: largest vertex difference {worst:e} vs {z:e}");
                assert!((r.max_face_distance - eps).abs() < 1e-9, "{label}: {}", r.max_face_distance);
            }
            "moved" => {
                let eps = f(&c["eps"]) * 3f64.sqrt();
                assert!((r.max_face_distance - eps).abs() < 1e-11, "{label}: {}", r.max_face_distance);
                assert!((r.max_edge_distance - eps).abs() < 1e-11, "{label}: {}", r.max_edge_distance);
            }
            _ => panic!("unknown case kind {kind}"),
        }
        n += 1;
    }
    println!("oracle pairs: {n} verdicts as expected; {measured} measures equal to OCCT's at 0 ulps ({bbox_sides} sides with a box)");
    assert!(n >= 90);
}

#[test]
fn json_report_carries_the_verdict_and_numbers() {
    let cases = golden("shapediff");
    let c = cases.iter().find(|c| c["base"] == "box" && c["kind"] == "larger_box").unwrap();
    let r = compare_texts(c["a"].as_str().unwrap(), c["b"].as_str().unwrap(), &Options::default()).unwrap();
    let j = r.json(10);
    assert_eq!(j["verdict"], "DIFFERENT");
    assert!(j["differences"].as_array().unwrap().len() <= 10);
    let v = &j["measures"]["a"]["volume"];
    assert_eq!(f(v), f(&c["ma"]["volume"]));
}
