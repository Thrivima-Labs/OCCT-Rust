//! Shared by the occt-approx2 tests: the edge-on-face inputs of oracle/approx2_common.hxx (an edge with a 3D curve
//! and a pcurve, and its face, as BRepTools text) and comparisons of result curves with ax2::putC2d / putC3d.
#![allow(dead_code, unused_imports)]

use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{BSplineCurve, HCurve, HSurface};
pub use occt_testkit::{f, fs, golden, Agreement};
use occt_topo::brep::tool;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Edge, Face};
use serde_json::Value;

pub fn ints(v: &Value) -> Vec<i32> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i32).collect()
}
pub fn int(v: &Value) -> i64 {
    v.as_i64().unwrap()
}

/// The edge's 3D curve on [a, b], its pcurve on [f, l] and the face's surface.
pub struct EdgeIn {
    pub c3d: HCurve,
    pub a: f64,
    pub b: f64,
    pub c2d: HCurve2d,
    pub f: f64,
    pub l: f64,
    pub s: HSurface,
}

impl EdgeIn {
    pub fn new(case: &Value) -> EdgeIn {
        let sh = occt_shapediff::read_text(case["in"].as_str().unwrap()).expect("input compound");
        let mut it = TIter::of(&sh);
        let e = Edge::from_shape_unchecked(it.value().clone());
        it.next();
        let fc = Face::from_shape_unchecked(it.value().clone());
        let (c3d, _loc, a, b) = tool::curve(&e);
        let (c2d, f, l, _) = tool::curve_on_surface(&e, &fc);
        let (s, _) = tool::surface(&fc);
        EdgeIn { c3d: c3d.expect("c3d"), a, b, c2d: c2d.expect("c2d"), f, l, s: s.expect("surface") }
    }
}

fn type_code(c: &Curve2d) -> i64 {
    match c {
        Curve2d::BSpline(_) => 0,
        Curve2d::Bezier(_) => 1,
        Curve2d::Line(_) => 2,
        Curve2d::Circle(_) => 3,
        Curve2d::Trimmed(_) => 4,
        _ => 5,
    }
}

/// A 2D result curve against putC2d's record; structural mismatches go to `fails`.
pub fn cmp_c2d(ag: &mut Agreement, what: &str, rust: Option<&Curve2d>, occt: &Value, fails: &mut Vec<String>) {
    let c = match (rust, occt.is_null()) {
        (None, true) => return,
        (Some(c), false) => c,
        (r, _) => {
            fails.push(format!("{what}: curve presence rust {} occt {}", r.is_some(), !occt.is_null()));
            return;
        }
    };
    if type_code(c) != int(&occt["t"]) {
        fails.push(format!("{what}: type rust {} occt {}", type_code(c), occt["t"]));
        return;
    }
    let r = fs(&occt["r"]);
    ag.check_all(&format!("{what}.range"), &[c.first_parameter(), c.last_parameter()], &r);
    if let Curve2d::BSpline(b) = c {
        if b.degree() as i64 != int(&occt["d"]) || b.multiplicities() != ints(&occt["m"]).as_slice() {
            fails.push(format!("{what}: degree/mults rust {} {:?} occt {} {}", b.degree(), b.multiplicities(), occt["d"], occt["m"]));
            return;
        }
        ag.check_all(&format!("{what}.knots"), b.knots(), &fs(&occt["k"]));
        let p: Vec<f64> = b.poles_xy().iter().flat_map(|p| [p[0], p[1]]).collect();
        ag.check_all(&format!("{what}.poles"), &p, &fs(&occt["p"]));
        if b.is_rational() != (int(&occt["rat"]) != 0) {
            fails.push(format!("{what}: rational"));
            return;
        }
        if b.is_rational() {
            ag.check_all(&format!("{what}.weights"), &b.weights(), &fs(&occt["w"]));
        }
    }
    let (mut ff, mut ll) = (r[0], r[1]);
    if occt_gp::precision::is_infinite(ff) {
        ff = -10.;
    }
    if occt_gp::precision::is_infinite(ll) {
        ll = 10.;
    }
    let mut v = Vec::new();
    for i in 0..=8 {
        let p = c.value(ff + (ll - ff) * i as f64 / 8.0).unwrap();
        v.push(p.x());
        v.push(p.y());
    }
    ag.check_all(&format!("{what}.values"), &v, &fs(&occt["v"]));
}

pub fn cmp_c3d(ag: &mut Agreement, what: &str, rust: Option<&BSplineCurve>, occt: &Value, fails: &mut Vec<String>) {
    let b = match (rust, occt.is_null()) {
        (None, true) => return,
        (Some(c), false) => c,
        (r, _) => {
            fails.push(format!("{what}: curve presence rust {} occt {}", r.is_some(), !occt.is_null()));
            return;
        }
    };
    if b.degree() as i64 != int(&occt["d"]) || b.multiplicities() != ints(&occt["m"]).as_slice() {
        fails.push(format!("{what}: degree/mults rust {} {:?} occt {} {}", b.degree(), b.multiplicities(), occt["d"], occt["m"]));
        return;
    }
    ag.check_all(&format!("{what}.knots"), b.knots(), &fs(&occt["k"]));
    let p: Vec<f64> = b.poles().iter().flat_map(|p| [p.x(), p.y(), p.z()]).collect();
    ag.check_all(&format!("{what}.poles"), &p, &fs(&occt["p"]));
    if b.is_rational() != (int(&occt["rat"]) != 0) {
        fails.push(format!("{what}: rational"));
    } else if b.is_rational() {
        ag.check_all(&format!("{what}.weights"), &b.weights(), &fs(&occt["w"]));
    }
}

/// The pcurve of a pcurve-only edge on a plane (oracle approx2_geomlib pc2).
pub fn pcurve_only(case: &Value) -> HCurve2d {
    let sh = occt_shapediff::read_text(case["in"].as_str().unwrap()).expect("input compound");
    let mut it = TIter::of(&sh);
    let e = Edge::from_shape_unchecked(it.value().clone());
    it.next();
    let fc = Face::from_shape_unchecked(it.value().clone());
    tool::curve_on_surface(&e, &fc).0.expect("pcurve")
}

fn type_code3(c: &occt_geom::Curve) -> i64 {
    use occt_geom::Curve as C;
    match c {
        C::BSpline(_) => 0,
        C::Bezier(_) => 1,
        C::Line(_) => 2,
        C::Circle(_) => 3,
        C::Ellipse(_) => 4,
        C::Hyperbola(_) => 5,
        C::Parabola(_) => 6,
        C::Trimmed(_) => 7,
        C::Offset(_) => 8,
    }
}

/// Any 3D curve against ax2::putCurve3.
pub fn cmp_curve3(ag: &mut Agreement, what: &str, rust: Option<&occt_geom::Curve>, occt: &Value, fails: &mut Vec<String>) {
    use occt_geom::GeomCurve;
    let c = match (rust, occt.is_null()) {
        (None, true) => return,
        (Some(c), false) => c,
        (r, _) => {
            fails.push(format!("{what}: curve presence rust {} occt {}", r.is_some(), !occt.is_null()));
            return;
        }
    };
    if type_code3(c) != int(&occt["t"]) {
        fails.push(format!("{what}: type rust {} occt {}", type_code3(c), occt["t"]));
        return;
    }
    let r = fs(&occt["r"]);
    ag.check_all(&format!("{what}.range"), &[c.first_parameter(), c.last_parameter()], &r);
    if let occt_geom::Curve::BSpline(b) = c {
        cmp_c3d(ag, what, Some(b), occt, fails);
    }
    let (mut ff, mut ll) = (r[0], r[1]);
    if occt_gp::precision::is_infinite(ff) {
        ff = -10.;
    }
    if occt_gp::precision::is_infinite(ll) {
        ll = 10.;
    }
    let mut v = Vec::new();
    for i in 0..=8 {
        let p = c.d0(ff + (ll - ff) * i as f64 / 8.0).unwrap();
        v.extend([p.x(), p.y(), p.z()]);
    }
    ag.check_all(&format!("{what}.values"), &v, &fs(&occt["v"]));
}
