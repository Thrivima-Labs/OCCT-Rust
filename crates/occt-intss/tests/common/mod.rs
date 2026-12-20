//! Shared helpers of the occt-intss tests (docs/intss/model.md): surfaces rebuilt from the JSON written by
//! oracle/intss_common.hxx, a dump of any port `Line` in the same JSON form as the oracle's `iss::line`, and two
//! comparers: exact (discrete parts equal, values through `Agreement`) and tolerance mode (vertex sets and points
//! within a distance, with the measured maxima).
#![allow(dead_code)]

use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{
    BSplineSurface, BezierSurface, ConicalSurface, CylindricalSurface, GeomAdaptorSurface, Plane, SphericalSurface,
    Surface as GeomSurface, ToroidalSurface,
};
use occt_gp::{Ax3, Dir, Pnt, XYZ};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::adaptor::{HCurve2d, HVertexHandle};
use occt_intss::intpatch::line::{IType, Line};
use occt_intss::intpatch::point::Point;
use occt_intss::intsurf::{LineOn2S, Transition, TypeTrans};
use occt_testkit::{f, fs, Agreement};
use serde_json::{json, Value};
use std::sync::Arc;

// ------------------------------------------------------------------------------------------------------------
// Surfaces
// ------------------------------------------------------------------------------------------------------------

pub fn i(v: &Value) -> i64 {
    v.as_i64().unwrap_or_else(|| f(v) as i64)
}
pub fn bo(v: &Value) -> bool {
    i(v) != 0
}
pub fn pnt(v: &[f64]) -> Pnt {
    Pnt::new(v[0], v[1], v[2])
}

/// gp_Ax3(P, gp_Dir(N), gp_Dir(Vx)) (+ YReverse) from the raw inputs `[p3, n3, x3, ind]`.
pub fn ax3(v: &Value) -> Ax3 {
    let a = fs(v);
    let n = Dir::new(a[3], a[4], a[5]).unwrap();
    let x = Dir::new(a[6], a[7], a[8]).unwrap();
    let mut ax = Ax3::new(pnt(&a[0..3]), n, x).unwrap();
    if a[9] != 0.0 {
        ax.y_reverse();
    }
    ax
}

/// The Geom surface of an `iss::Surf` JSON.
pub fn geom_surface(j: &Value) -> GeomSurface {
    let k = j["k"].as_str().unwrap();
    match k {
        "pln" => GeomSurface::Plane(Plane::new(ax3(&j["ax"]))),
        "cyl" => GeomSurface::Cylinder(CylindricalSurface::new(ax3(&j["ax"]), f(&j["r"])).unwrap()),
        "con" => GeomSurface::Cone(ConicalSurface::new(ax3(&j["ax"]), f(&j["ang"]), f(&j["r"])).unwrap()),
        "sph" => GeomSurface::Sphere(SphericalSurface::new(ax3(&j["ax"]), f(&j["r"])).unwrap()),
        "tor" => GeomSurface::Torus(ToroidalSurface::new(ax3(&j["ax"]), f(&j["r"]), f(&j["r2"])).unwrap()),
        "bsp" | "bez" => {
            let nv = i(&j["nv"]) as usize;
            let p = fs(&j["p"]);
            let poles: Vec<Pnt> = p.chunks(3).map(pnt).collect();
            let w = j.get("w").map(fs);
            if k == "bez" {
                GeomSurface::Bezier(match w {
                    Some(w) => BezierSurface::new_rational(&poles, &w, nv).unwrap(),
                    None => BezierSurface::new(&poles, nv).unwrap(),
                })
            } else {
                let ints = |v: &Value| v.as_array().unwrap().iter().map(|x| i(x) as i32).collect::<Vec<i32>>();
                let (uk, vk) = (fs(&j["uk"]), fs(&j["vk"]));
                let (um, vm) = (ints(&j["um"]), ints(&j["vm"]));
                let (ud, vd, up) = (i(&j["ud"]) as i32, i(&j["vd"]) as i32, bo(&j["up"]));
                GeomSurface::BSpline(match w {
                    Some(w) => BSplineSurface::new_rational(&poles, &w, nv, &uk, &vk, &um, &vm, ud, vd, up, false).unwrap(),
                    None => BSplineSurface::new(&poles, nv, &uk, &vk, &um, &vm, ud, vd, up, false).unwrap(),
                })
            }
        }
        _ => panic!("surface kind {k}"),
    }
}

/// The adaptor of an `iss::Surf` JSON: GeomAdaptor_Surface(S) or GeomAdaptor_Surface(S, u1, u2, v1, v2) with
/// tolerances 0. Build its topology tool with `TopolTool::new(&surface)`.
pub fn surface(j: &Value) -> SurfaceAdaptor {
    let s = Arc::new(geom_surface(j));
    let a = match j.get("b") {
        Some(b) => {
            let b = fs(b);
            GeomAdaptorSurface::with_bounds(&s, b[0], b[1], b[2], b[3], 0.0, 0.0).unwrap()
        }
        None => GeomAdaptorSurface::new(&s).unwrap(),
    };
    SurfaceAdaptor::Geom(a)
}

/// The arc of index `k` of a tool (as the oracle numbers them); `None` for a negative index.
pub fn arc(t: &TopolTool, k: i64) -> Option<HCurve2d> {
    if k < 0 {
        None
    } else {
        Some(t.arcs()[k as usize].clone())
    }
}

/// A transition from `[type, tangent, situation, opposite]` as the oracle's recipes build them.
pub fn transition(v: &Value) -> Transition {
    let a: Vec<i64> = v.as_array().unwrap().iter().map(i).collect();
    let mut t = Transition::default();
    match a[0] {
        0 => t.set_value_type(a[1] != 0, TypeTrans::In),
        1 => t.set_value_type(a[1] != 0, TypeTrans::Out),
        2 => t.set_value_touch(a[1] != 0, situation(a[2]), a[3] != 0),
        _ => {}
    }
    t
}
pub fn situation(k: i64) -> occt_intss::intsurf::Situation {
    use occt_intss::intsurf::Situation::*;
    [Inside, Outside, Unknown][k as usize]
}
pub fn type_trans(k: i64) -> TypeTrans {
    [TypeTrans::In, TypeTrans::Out, TypeTrans::Touch, TypeTrans::Undecided][k as usize]
}

/// A LineOn2S from 7 numbers per point.
pub fn line_on_2s(v: &[f64]) -> LineOn2S {
    let mut l = LineOn2S::new();
    for c in v.chunks(7) {
        let mut p = occt_intss::intsurf::PntOn2S::new();
        p.set_value(&pnt(c), c[3], c[4], c[5], c[6]);
        l.add(&p);
    }
    l
}

// ------------------------------------------------------------------------------------------------------------
// Dump (the oracle's iss::line, in Rust)
// ------------------------------------------------------------------------------------------------------------

fn n(x: f64) -> Value {
    if x.is_nan() {
        json!("nan")
    } else if x.is_infinite() {
        json!(if x > 0.0 { "inf" } else { "-inf" })
    } else {
        json!(x)
    }
}
fn ns(v: &[f64]) -> Value {
    Value::Array(v.iter().map(|x| n(*x)).collect())
}
fn xyz(x: XYZ) -> [f64; 3] {
    let (a, b, c) = x.coord();
    [a, b, c]
}

pub fn arc_index(t: Option<&TopolTool>, a: Option<&HCurve2d>) -> i64 {
    match (a, t) {
        (None, _) => -1,
        (Some(_), None) => -2,
        (Some(a), Some(t)) => t.arc_index(a).map(|k| k as i64).unwrap_or(-2),
    }
}

pub fn trans_json(t: &Transition) -> Value {
    let ty = t.transition_type() as i64;
    let tg = if t.transition_type() == TypeTrans::Undecided { -1 } else { t.is_tangent().unwrap() as i64 };
    let si = if t.transition_type() == TypeTrans::Touch { t.situation().unwrap() as i64 } else { -1 };
    let op = if t.transition_type() == TypeTrans::Touch { t.is_opposite().unwrap() as i64 } else { -1 };
    json!([ty, tg, si, op])
}

fn hv_json(v: Option<&HVertexHandle>) -> Value {
    match v {
        None => Value::Null,
        Some(v) => ns(&[v.pnt.x(), v.pnt.y(), v.ori as i64 as f64]),
    }
}

pub fn side_json(p: &Point, first: bool, t: Option<&TopolTool>) -> Value {
    let on = if first { p.is_on_dom_s1() } else { p.is_on_dom_s2() };
    let vx = if first { p.is_vertex_on_s1() } else { p.is_vertex_on_s2() };
    let mut m = serde_json::Map::new();
    m.insert("on".into(), json!(on as i64));
    m.insert("vx".into(), json!(vx as i64));
    if on {
        let (a, pa, tl, ta) = if first {
            (p.arc_on_s1().unwrap(), p.parameter_on_arc1().unwrap(), p.transition_line_arc1().unwrap(), p.transition_on_s1().unwrap())
        } else {
            (p.arc_on_s2().unwrap(), p.parameter_on_arc2().unwrap(), p.transition_line_arc2().unwrap(), p.transition_on_s2().unwrap())
        };
        m.insert("arc".into(), json!(arc_index(t, a)));
        m.insert("pa".into(), n(pa));
        m.insert("tl".into(), trans_json(tl));
        m.insert("ta".into(), trans_json(ta));
    }
    if vx {
        let v = if first { p.vertex_on_s1().unwrap() } else { p.vertex_on_s2().unwrap() };
        m.insert("hv".into(), hv_json(v));
    }
    Value::Object(m)
}

pub fn point_json(p: &Point, t1: Option<&TopolTool>, t2: Option<&TopolTool>) -> Value {
    let q = p.value();
    let (u1, v1, u2, v2) = p.parameters();
    json!({
        "p": ns(&[q.x(), q.y(), q.z(), u1, v1, u2, v2]),
        "par": n(p.parameter_on_line()),
        "tol": n(p.tolerance()),
        "tg": p.is_tangency_point() as i64,
        "mu": p.is_multiple() as i64,
        "s1": side_json(p, true, t1),
        "s2": side_json(p, false, t2),
    })
}

fn pts_json(c: &LineOn2S) -> Value {
    let mut v = Vec::new();
    for p in c.points() {
        let (u1, v1, u2, v2) = p.parameters();
        v.extend_from_slice(&[p.value().x(), p.value().y(), p.value().z(), u1, v1, u2, v2]);
    }
    ns(&v)
}

/// The oracle's "fi"/"li": 0 without a first/last point, the index, or -1 when it is out of range.
fn ends(l: &Line) -> (i64, i64) {
    let nb = l.nb_vertex();
    let (fi, li) = l.first_last_indices();
    let e = |has: bool, k: i32| if !has { 0 } else if k >= 1 && k <= nb { k as i64 } else { -1 };
    (e(l.has_first_point(), fi), e(l.has_last_point(), li))
}

/// The port line in the oracle's JSON form (see oracle/intss_common.hxx, iss::line).
pub fn line_json(l: &Line, t1: Option<&TopolTool>, t2: Option<&TopolTool>) -> Value {
    let mut m = serde_json::Map::new();
    m.insert("type".into(), json!(l.arc_type() as i64));
    m.insert("tg".into(), json!(l.is_tangent() as i64));
    m.insert("t1".into(), json!(l.transition_on_s1() as i64));
    m.insert("t2".into(), json!(l.transition_on_s2() as i64));
    m.insert("s1".into(), json!(l.situation_s1().map(|s| s as i64).unwrap_or(-1)));
    m.insert("s2".into(), json!(l.situation_s2().map(|s| s as i64).unwrap_or(-1)));
    m.insert(
        "iso".into(),
        json!([l.is_u_iso_on_s1() as i64, l.is_v_iso_on_s1() as i64, l.is_u_iso_on_s2() as i64, l.is_v_iso_on_s2() as i64]),
    );
    let ax2 = |a: &occt_gp::Ax2| {
        let mut v = Vec::new();
        v.extend_from_slice(&xyz(a.location().xyz()));
        v.extend_from_slice(&xyz(a.direction().xyz()));
        v.extend_from_slice(&xyz(a.x_direction().xyz()));
        v.extend_from_slice(&xyz(a.y_direction().xyz()));
        ns(&v)
    };
    match l {
        Line::G(g) => match g.arc_type() {
            IType::Lin => {
                let li = g.line().unwrap();
                let mut v = xyz(li.location().xyz()).to_vec();
                v.extend_from_slice(&xyz(li.direction().xyz()));
                m.insert("geom".into(), ns(&v));
            }
            IType::Circle => {
                let c = g.circle().unwrap();
                m.insert("geom".into(), ax2(c.position()));
                m.insert("r".into(), ns(&[c.radius()]));
            }
            IType::Ellipse => {
                let c = g.ellipse().unwrap();
                m.insert("geom".into(), ax2(c.position()));
                m.insert("r".into(), ns(&[c.major_radius(), c.minor_radius()]));
            }
            IType::Parabola => {
                let c = g.parabola().unwrap();
                m.insert("geom".into(), ax2(c.position()));
                m.insert("r".into(), ns(&[c.focal()]));
            }
            _ => {
                let c = g.hyperbola().unwrap();
                m.insert("geom".into(), ax2(c.position()));
                m.insert("r".into(), ns(&[c.major_radius(), c.minor_radius()]));
            }
        },
        Line::A(a) => match (a.first_parameter(), a.last_parameter()) {
            (Ok((f1, i1)), Ok((l1, i2))) => {
                m.insert("first".into(), ns(&[f1, i1 as i64 as f64]));
                m.insert("last".into(), ns(&[l1, i2 as i64 as f64]));
            }
            _ => {
                m.insert("first".into(), Value::Null);
                m.insert("last".into(), Value::Null);
            }
        },
        Line::R(r) => {
            if r.is_arc_on_s1() {
                m.insert("a1".into(), json!(arc_index(t1, r.arc_on_s1())));
            }
            if r.is_arc_on_s2() {
                m.insert("a2".into(), json!(arc_index(t2, r.arc_on_s2())));
            }
            let (p1, p2) = r.param_on_s1();
            m.insert("pr1".into(), ns(&[p1, p2]));
            let (p1, p2) = r.param_on_s2();
            m.insert("pr2".into(), ns(&[p1, p2]));
            if let Some(c) = r.curve() {
                m.insert("pts".into(), pts_json(c));
            }
        }
        Line::W(w) => {
            m.insert("per".into(), ns(&[w.u1_period(), w.v1_period(), w.u2_period(), w.v2_period()]));
            if w.has_arc_on_s1() {
                m.insert("a1".into(), json!(arc_index(t1, w.get_arc_on_s1())));
            }
            if w.has_arc_on_s2() {
                m.insert("a2".into(), json!(arc_index(t2, w.get_arc_on_s2())));
            }
            m.insert("way".into(), json!(w.get_creating_way() as i64));
            m.insert("purge".into(), json!(w.is_purging_allowed() as i64));
            m.insert("pts".into(), pts_json(w.curve()));
        }
    }
    let (fi, li) = ends(l);
    m.insert("fi".into(), json!(fi));
    m.insert("li".into(), json!(li));
    m.insert("vtx".into(), Value::Array(l.vertices().iter().map(|p| point_json(p, t1, t2)).collect()));
    Value::Object(m)
}

// ------------------------------------------------------------------------------------------------------------
// Comparers
// ------------------------------------------------------------------------------------------------------------

/// Keys whose numbers are discrete (flags, types, indices, transitions): compared exactly.
const DISCRETE: &[&str] = &[
    "type", "tg", "t1", "t2", "s1", "s2", "iso", "on", "vx", "arc", "tl", "ta", "mu", "fi", "li", "a1", "a2", "way",
    "purge", "first_inc",
];

/// Compares a port JSON with the oracle's: structure, discrete numbers and array lengths exactly (mismatches are
/// returned as paths), other numbers through `agr` (ulps). The last element of "first"/"last" (IsIncluded) and
/// of "hv" (orientation) are compared as values: they are 0/1 and integers, so any difference shows as huge ulps.
pub fn compare_json(port: &Value, occt: &Value, path: &str, agr: &mut Agreement, bad: &mut Vec<String>) {
    let key = path.rsplit('.').next().unwrap_or("");
    let key = key.split('[').next().unwrap_or("");
    let discrete = DISCRETE.contains(&key);
    match (port, occt) {
        (Value::Object(a), Value::Object(b)) => {
            let mut keys: Vec<&String> = a.keys().chain(b.keys()).collect();
            keys.sort();
            keys.dedup();
            for k in keys {
                match (a.get(k), b.get(k)) {
                    (Some(x), Some(y)) => compare_json(x, y, &format!("{path}.{k}"), agr, bad),
                    _ => bad.push(format!("{path}.{k}: present on one side only")),
                }
            }
        }
        (Value::Array(a), Value::Array(b)) => {
            if a.len() != b.len() {
                bad.push(format!("{path}: length {} vs occt {}", a.len(), b.len()));
                return;
            }
            for (k, (x, y)) in a.iter().zip(b).enumerate() {
                compare_json(x, y, &format!("{path}[{k}]"), agr, bad);
            }
        }
        (Value::Null, Value::Null) => {}
        (x, y) if (x.is_number() || x.is_string()) && (y.is_number() || y.is_string()) => {
            let (fx, fy) = (f(x), f(y));
            if discrete {
                if fx != fy {
                    bad.push(format!("{path}: {fx} vs occt {fy}"));
                }
            } else {
                agr.check(|| path.to_string(), fx, fy);
            }
        }
        _ => bad.push(format!("{path}: {port} vs occt {occt}")),
    }
}

/// Exact comparison of a port line with an OCCT line JSON: `Err` lists the discrete mismatches.
pub fn compare_line(
    l: &Line,
    occt: &Value,
    t1: Option<&TopolTool>,
    t2: Option<&TopolTool>,
    agr: &mut Agreement,
) -> Result<(), Vec<String>> {
    let port = line_json(l, t1, t2);
    let mut bad = Vec::new();
    compare_json(&port, occt, "line", agr, &mut bad);
    if bad.is_empty() {
        Ok(())
    } else {
        Err(bad)
    }
}

/// The measured distances of a tolerance-mode comparison.
#[derive(Debug, Default, Clone)]
pub struct TolReport {
    /// Same line type, same number of vertices (and of points for point lines).
    pub same_counts: bool,
    /// The largest distance from an OCCT vertex to the nearest port vertex, and back.
    pub max_vertex_dist: f64,
    /// The largest distance from an OCCT line point to the port polyline's nearest point, and back.
    pub max_point_dist: f64,
    /// The largest difference of vertex parameters on the line (sorted), when the counts agree.
    pub max_param_diff: f64,
}

impl TolReport {
    pub fn within(&self, tol: f64) -> bool {
        self.max_vertex_dist <= tol && self.max_point_dist <= tol
    }
}

fn xyzs(v: &Value, stride: usize) -> Vec<[f64; 3]> {
    fs(v).chunks(stride).map(|c| [c[0], c[1], c[2]]).collect()
}
fn d3(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}
fn hausdorff(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    let one = |a: &[[f64; 3]], b: &[[f64; 3]]| {
        a.iter().map(|p| b.iter().map(|q| d3(p, q)).fold(f64::INFINITY, f64::min)).fold(0.0, f64::max)
    };
    if a.is_empty() && b.is_empty() {
        return 0.0;
    }
    one(a, b).max(one(b, a))
}

/// Tolerance-mode comparison of a port line with an OCCT line JSON, for where bit identity breaks: the vertex
/// sets and the WLine/RLine points are matched by nearest distance (both ways) and the maxima reported.
pub fn compare_line_tol(l: &Line, occt: &Value) -> TolReport {
    let port = line_json(l, None, None);
    let vtx = |j: &Value| -> Vec<[f64; 3]> {
        j["vtx"].as_array().unwrap().iter().map(|v| { let p = fs(&v["p"]); [p[0], p[1], p[2]] }).collect()
    };
    let (pv, ov) = (vtx(&port), vtx(occt));
    let pts = |j: &Value| j.get("pts").map(|p| xyzs(p, 7)).unwrap_or_default();
    let (pp, op) = (pts(&port), pts(occt));
    let mut r = TolReport {
        same_counts: port["type"] == occt["type"] && pv.len() == ov.len() && pp.len() == op.len(),
        max_vertex_dist: hausdorff(&pv, &ov),
        max_point_dist: hausdorff(&pp, &op),
        max_param_diff: 0.0,
    };
    if pv.len() == ov.len() {
        let par = |j: &Value| -> Vec<f64> {
            let mut v: Vec<f64> = j["vtx"].as_array().unwrap().iter().map(|v| f(&v["par"])).collect();
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            v
        };
        r.max_param_diff = par(&port).iter().zip(par(occt)).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
    }
    r
}
