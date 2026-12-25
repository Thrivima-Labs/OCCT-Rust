//! Grown holes at the sizes where they close (docs/STATUS.md, "Holes narrower than the
//! tolerance"): a drilled plate and a blind-bored block grown by their hole's radius times
//! 1 ± 10^k, built, written to STEP and read back, against their closed forms.
//!
//! Our reader alone is not the judge, so each file is also checked as text, the way any reader
//! takes it: no circle in it is narrower than the uncertainty it declares (a reader may merge
//! such a circle's points), and each torus is written as one, a degenerate one with the part
//! the face is on, so that its pole is known. With `BREP_BENCH_MASS` set to brep-bench's mass
//! program (harness/mass), each file is measured by it too.

use std::f64::consts::PI;

use occt_bop::Cut;
use occt_check::analyzer::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::brep_gprop;
use occt_io::step_read::read_step;
use occt_io::step_write::write_step;
use occt_offset::api::MakeOffsetShape;
use occt_offset::{JoinType, OffsetMode};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::Shape;

fn grown(solid: &Shape, g: f64) -> Shape {
    let mut mo = MakeOffsetShape::new();
    mo.perform_by_join(
        solid,
        g,
        1e-7,
        OffsetMode::Skin,
        true,
        false,
        JoinType::Arc,
        false,
    );
    assert!(mo.is_done(), "grown by {g}: refused");
    mo.shape().clone()
}

fn vol_area(s: &Shape) -> (f64, f64) {
    let v = brep_gprop::volume_properties(s, false, false)
        .unwrap()
        .mass();
    let a = brep_gprop::surface_properties(s, false).unwrap().mass();
    (v, a)
}

/// The arguments of each `NAME(...)` entity in a STEP file's text.
fn entities<'a>(text: &'a str, name: &str) -> Vec<&'a str> {
    let key = format!("= {name}(");
    text.lines()
        .filter_map(|l| {
            l.find(&key)
                .map(|i| &l[i + key.len()..l.rfind(')').unwrap_or(l.len())])
        })
        .collect()
}

fn reals(args: &str) -> Vec<f64> {
    args.split(',')
        .filter_map(|a| a.trim().parse::<f64>().ok())
        .collect()
}

/// The file as any reader takes it: what `entities` says about its circles and tori.
fn check_text(label: &str, text: &str) {
    let unc = text
        .find("LENGTH_MEASURE(")
        .map(|i| &text[i + 15..])
        .and_then(|t| t[..t.find(')').unwrap()].parse::<f64>().ok())
        .expect("an uncertainty");
    for c in entities(text, "CIRCLE") {
        let r = *reals(c).last().unwrap();
        assert!(
            r > unc,
            "{label}: a circle of radius {r:e}, under the file's uncertainty {unc:e}"
        );
    }
    assert!(
        entities(text, "SURFACE_OF_REVOLUTION").is_empty(),
        "{label}: a torus written as a surface of revolution"
    );
    for t in entities(text, "TOROIDAL_SURFACE") {
        let v = reals(t);
        assert!(
            v[0] > v[1],
            "{label}: TOROIDAL_SURFACE whose tube reaches its axis: {t}"
        );
    }
    for t in entities(text, "DEGENERATE_TOROIDAL_SURFACE") {
        let v = reals(t);
        assert!(
            v[0] <= v[1],
            "{label}: DEGENERATE_TOROIDAL_SURFACE whose tube misses its axis: {t}"
        );
    }
}

/// `shape` against its closed form (`v`, `a`): volume to `dv` and area to `da` of them, valid,
/// and the same through STEP and back, by our reader and, where it is named, by brep-bench's.
fn check(label: &str, shape: &Shape, v: f64, a: f64, dv: f64, da: f64) {
    let chk = Analyzer::new(shape, true).unwrap();
    assert!(chk.is_valid_shape().unwrap(), "{label}: not valid");
    let (sv, sa) = vol_area(shape);
    assert!(
        (sv / v - 1.0).abs() < dv,
        "{label}: volume {sv} against {v}"
    );
    assert!((sa / a - 1.0).abs() < da, "{label}: area {sa} against {a}");

    let text = write_step(shape, label).unwrap();
    check_text(label, &text);
    let back = read_step(text.as_bytes()).unwrap();
    assert_eq!(
        back.solids.len(),
        1,
        "{label}: read back as {} solids",
        back.solids.len()
    );
    let chk = Analyzer::new(&back.solids[0], true).unwrap();
    assert!(
        chk.is_valid_shape().unwrap(),
        "{label}: not valid read back"
    );
    let (rv, ra) = vol_area(&back.solids[0]);
    assert!(
        (rv / v - 1.0).abs() < dv,
        "{label}: volume read back {rv} against {v}"
    );
    assert!(
        (ra / a - 1.0).abs() < da,
        "{label}: area read back {ra} against {a}"
    );

    if let Ok(mass) = std::env::var("BREP_BENCH_MASS") {
        let path = std::env::temp_dir().join(format!("hair-{}-{label}.step", std::process::id()));
        std::fs::write(&path, &text).unwrap();
        let out = std::process::Command::new(mass)
            .arg(&path)
            .output()
            .unwrap();
        let _ = std::fs::remove_file(&path);
        let said = String::from_utf8_lossy(&out.stdout);
        let field = |k: &str| -> f64 {
            let t = &said[said.find(&format!("\"{k}\":")).expect(k) + k.len() + 3..];
            t[..t.find([',', '}']).unwrap()].trim().parse().unwrap()
        };
        let (hv, ha) = (field("volume"), field("area"));
        assert!(
            (hv / v - 1.0).abs() < dv,
            "{label}: the harness's volume {hv} against {v}"
        );
        assert!(
            (ha / a - 1.0).abs() < da,
            "{label}: the harness's area {ha} against {a}"
        );
    }
}

/// brep-bench offset/plate-drilled-off-center-grown's closed form.
fn plate_measures(l: f64, w: f64, t: f64, r: f64, g: f64) -> (f64, f64) {
    let u = r.min(g);
    let q = ((g - u) * (g + u)).max(0.0).sqrt();
    let phi = (u / g).min(1.0).asin();
    let v0 = l * w * t
        + 2.0 * g * (l * w + w * t + t * l)
        + PI * g * g * (l + w + t)
        + 4.0 * PI * g.powi(3) / 3.0;
    let a0 = 2.0 * (l * w + w * t + t * l) + 2.0 * PI * g * (l + w + t) + 4.0 * PI * g * g;
    (
        v0 - PI * (r - u).powi(2) * t
            - 2.0
                * PI
                * (r * r * g - r * (u * q + g * g * phi) + 2.0 * (g.powi(3) - q.powi(3)) / 3.0),
        a0 - 2.0 * PI * r * r + 2.0 * PI * (r - u) * t + 4.0 * PI * g * (r * phi - (g - q)),
    )
}

/// brep-bench offset/blind-bored-block-grown's closed form, unrounded.
fn bored_measures(l: f64, w: f64, h: f64, d: f64, depth: f64, g: f64) -> (f64, f64) {
    let r = d / 2.0;
    let u = r.min((g * g - (g - depth).max(0.0).powi(2)).sqrt());
    let rho = r - u;
    let q = (g * g - u * u).max(0.0).sqrt();
    let phi = (u / g).min(1.0).asin();
    let v0 = l * w * h
        + 2.0 * g * (l * w + w * h + h * l)
        + PI * g * g * (l + w + h)
        + 4.0 * PI * g.powi(3) / 3.0;
    let a0 = 2.0 * (l * w + w * h + h * l) + 2.0 * PI * g * (l + w + h) + 4.0 * PI * g * g;
    (
        v0 - PI * rho * rho * depth
            - 2.0
                * PI
                * (g * (r * u - u * u / 2.0)
                    - r * (u * q + g * g * phi) / 2.0
                    - (q.powi(3) - g.powi(3)) / 3.0),
        a0 - PI * r * r
            + PI * rho * rho
            + 2.0 * PI * g * (r * phi - g * (1.0 - phi.cos()))
            + 2.0 * PI * (r - g).max(0.0) * (depth - g).max(0.0),
    )
}

/// The growths each test takes, as growth / radius - 1, and the volume each must keep to: 1e-9
/// where the hole is kept, `CLOSING_BOUND` (1e-7) where it is narrower than the tolerance and
/// closed. Areas to 1e-6, brep-bench's grade (closing moves them by under 1e-7 here).
const STEPS: [(f64, f64); 8] = [
    (-1e-12, 1e-7),
    (-1e-8, 1e-7),
    (-1e-7, 1e-7),
    (-1e-6, 1e-9),
    (-1e-3, 1e-9),
    (1e-12, 1e-9),
    (1e-3, 1e-9),
    (1e-2, 1e-9),
];

fn drilled_plate(x: f64, y: f64) -> Shape {
    let plate = MakeBox::from_corners(&Pnt::new(-10.0, -10.0, 0.0), &Pnt::new(10.0, 10.0, 4.0))
        .solid()
        .unwrap()
        .into_shape();
    let drill = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(x, y, -1.0), Dir::DZ, Dir::DX).unwrap(),
        3.0,
        6.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut cut = Cut::new(plate, drill);
    cut.build();
    cut.shape().clone()
}

#[test]
fn drilled_plate_grown_by_about_its_hole() {
    for (tag, x, y) in [("centred", 0.0, 0.0), ("off", 3.5, -1.75)] {
        let drilled = drilled_plate(x, y);
        for (s, dv) in STEPS {
            let g = 3.0 * (1.0 + s);
            let (v, a) = plate_measures(20.0, 20.0, 4.0, 3.0, g);
            check(
                &format!("plate-{tag}-{s:e}"),
                &grown(&drilled, g),
                v,
                a,
                dv,
                1e-6,
            );
        }
    }
}

#[test]
fn blind_bore_grown_by_about_its_radius() {
    let block = MakeBox::from_corners(&Pnt::new(-10.0, -10.0, 0.0), &Pnt::new(10.0, 10.0, 10.0))
        .solid()
        .unwrap()
        .into_shape();
    let bore = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(0.0, 0.0, 2.0), Dir::DZ, Dir::DX).unwrap(),
        3.0,
        9.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut cut = Cut::new(block, bore);
    cut.build();
    let bored = cut.shape().clone();
    for (s, dv) in STEPS {
        let g = 3.0 * (1.0 + s);
        let (v, a) = bored_measures(20.0, 20.0, 10.0, 6.0, 8.0, g);
        check(&format!("bore-{s:e}"), &grown(&bored, g), v, a, dv, 1e-6);
    }
}
