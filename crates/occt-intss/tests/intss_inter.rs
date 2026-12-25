//! IntPatch_Intersection against OCCT 8.0.2: goldens/intss_inter_{gg,inf,gp,pp,aux}.json from
//! oracle/intss_inter.cpp (see there for the case format). Every case compares the throw, IsDone, IsEmpty,
//! TangentFaces, OppositeFaces (with their throws), the isolated points and every line in full (common::line_json:
//! type, transitions, iso flags, geometry, arcs, WLine/RLine points, first/last indices and every vertex with all
//! its fields). Long point lists are reduced as the oracle reduces them (every k-th point, the count and an FNV-1a
//! hash of all bits). Results are reported per path (GeomGeom, GeomParam, ParamParam, collinear lines); cases whose
//! path needs an engine not ported yet (`Err(NotImplemented)`) are counted as pending.

mod common;

use common::{compare_json, line_json, point_json};
use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{
    BSplineCurve, BezierCurve, Circle, Curve, Ellipse, GeomAdaptorSurface, Line as GLin, OffsetSurface,
    Surface as GeomSurf, SurfaceOfLinearExtrusion, SurfaceOfRevolution, TrimmedCurve,
};
use occt_gp::{Ax1, Ax2, Dir, Pnt};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::intsurf::PntOn2S;
use occt_intss::intpatch::intersection::{self, Intersection, Path};
use occt_intss::{Error, Result};
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;
use std::collections::BTreeMap;
use std::sync::Arc;

// ------------------------------------------------------------------------------------------------------------
// Surfaces (intss_common.hxx kinds via common::geom_surface, plus extrusion / revolution / offset)
// ------------------------------------------------------------------------------------------------------------

fn dir(v: &[f64]) -> Dir {
    Dir::new(v[0], v[1], v[2]).unwrap()
}

fn curve(j: &Value) -> Curve {
    match j["k"].as_str().unwrap() {
        "lin" => GLin::from_pnt_dir(common::pnt(&fs(&j["p"])), dir(&fs(&j["d"]))).into(),
        "cir" | "eli" => {
            let a = fs(&j["ax"]);
            let ax = Ax2::new(common::pnt(&a[0..3]), dir(&a[3..6]), dir(&a[6..9])).unwrap();
            if j["k"] == "cir" {
                Circle::new(ax, f(&j["r"])).unwrap().into()
            } else {
                Ellipse::new(ax, f(&j["r"]), f(&j["r2"])).unwrap().into()
            }
        }
        "bsc" => {
            let poles: Vec<Pnt> = fs(&j["p"]).chunks(3).map(common::pnt).collect();
            let kn = fs(&j["kn"]);
            let m: Vec<i32> = j["m"].as_array().unwrap().iter().map(|x| common::i(x) as i32).collect();
            let (deg, per) = (common::i(&j["deg"]) as i32, common::bo(&j["per"]));
            match j.get("w") {
                Some(w) => BSplineCurve::new_rational(poles, fs(w), kn, m, deg, per, true).unwrap().into(),
                None => BSplineCurve::new(poles, kn, m, deg, per).unwrap().into(),
            }
        }
        "bzc" => {
            let poles: Vec<Pnt> = fs(&j["p"]).chunks(3).map(common::pnt).collect();
            match j.get("w") {
                Some(w) => BezierCurve::new_rational(poles, fs(w)).unwrap().into(),
                None => BezierCurve::new(poles).unwrap().into(),
            }
        }
        "trm" => {
            let u = fs(&j["u"]);
            TrimmedCurve::new(Arc::new(curve(&j["c"])), u[0], u[1], true, true).unwrap().into()
        }
        k => panic!("curve kind {k}"),
    }
}

fn geom(j: &Value) -> GeomSurf {
    match j["k"].as_str().unwrap() {
        "ext" => SurfaceOfLinearExtrusion::new(curve(&j["c"]), dir(&fs(&j["d"]))).into(),
        "rev" => {
            let a = fs(&j["ax"]);
            SurfaceOfRevolution::new(curve(&j["c"]), &Ax1::new(common::pnt(&a[0..3]), dir(&a[3..6]))).into()
        }
        "off" => OffsetSurface::new(Arc::new(geom(&j["s"])), f(&j["o"]), false).unwrap().into(),
        _ => common::geom_surface(j),
    }
}

fn surface(j: &Value) -> SurfaceAdaptor {
    let s = Arc::new(geom(j));
    let a = match j.get("b") {
        Some(b) => {
            let b = fs(b);
            GeomAdaptorSurface::with_bounds(&s, b[0], b[1], b[2], b[3], 0.0, 0.0).unwrap()
        }
        None => GeomAdaptorSurface::new(&s).unwrap(),
    };
    SurfaceAdaptor::Geom(a)
}

// ------------------------------------------------------------------------------------------------------------
// The oracle's reduction of long point lists
// ------------------------------------------------------------------------------------------------------------

const FULL: usize = 80;

fn reduce(mut l: Value) -> Value {
    let Some(p) = l.get("pts") else { return l };
    let v = fs(p);
    let n = v.len() / 7;
    if n <= FULL {
        return l;
    }
    let k = n.div_ceil(FULL);
    let mut h: u64 = 0xcbf29ce484222325;
    let mut kept = Vec::new();
    for q in 0..n {
        let a = &v[7 * q..7 * q + 7];
        for x in a {
            let bits = x.to_bits();
            for byte in 0..8 {
                h ^= (bits >> (8 * byte)) & 0xff;
                h = h.wrapping_mul(0x100000001b3);
            }
        }
        if q % k == 0 || q == n - 1 {
            kept.extend_from_slice(a);
        }
    }
    let m = l.as_object_mut().unwrap();
    m.insert("pts".into(), serde_json::to_value(kept).unwrap());
    m.insert("npts".into(), Value::from(n as i64));
    m.insert("ph".into(), serde_json::json!([h >> 32, h & 0xffff_ffff]));
    l
}

// ------------------------------------------------------------------------------------------------------------
// Comparison
// ------------------------------------------------------------------------------------------------------------

fn acc(r: Result<bool>) -> i64 {
    match r {
        Ok(b) => b as i64,
        Err(_) => -1,
    }
}

#[derive(Default)]
struct PathStats {
    cases: usize,
    agreed: usize,
    same_lines: usize,
    lines: usize,
    vertices: usize,
    wpoints: usize,
    root_duplicates: usize,
    agr: Agreement,
    bad: Vec<String>,
}

#[derive(Default)]
struct Totals {
    cases: usize,
    throws_agreed: usize,
    pending: BTreeMap<String, usize>,
    paths: BTreeMap<String, PathStats>,
}

fn path_name(p: Path) -> &'static str {
    match p {
        Path::GeomGeom => "GeomGeom",
        Path::GeomParam => "GeomParam",
        Path::ParamParam => "ParamParam",
        Path::Collinear => "Collinear",
        Path::SelfInt => "Self",
        Path::None => "None",
    }
}

fn perform<'a>(c: &Value, ii: &mut Intersection, s1: &'a SurfaceAdaptor, d1: &mut TopolTool<'a>, s2: &'a SurfaceAdaptor, d2: &mut TopolTool<'a>) -> Result<()> {
    let (ta, tt) = (f(&c["ta"]), f(&c["tt"]));
    let (gi, kr, pw) = (common::bo(&c["gi"]), common::bo(&c["kr"]), common::bo(&c["pw"]));
    if let Some(t) = c.get("tol") {
        let t = fs(t);
        ii.set_tolerances(ta, tt, t[0], t[1]);
    }
    match common::i(&c["ov"]) {
        0 => ii.perform(s1, d1, s2, d2, ta, tt, gi, kr, pw),
        1 => ii.perform_with_points(s1, d1, s2, d2, ta, tt, &mut Vec::new(), gi, kr, pw),
        3 => ii.perform_self(s1, d1, ta, tt),
        4 => {
            let mut lp: Vec<PntOn2S> = c["lp"]
                .as_array()
                .unwrap()
                .iter()
                .map(|q| {
                    let q = fs(q);
                    let mut p = PntOn2S::new();
                    p.set_value(&Pnt::new(q[0], q[1], q[2]), q[3], q[4], q[5], q[6]);
                    p
                })
                .collect();
            ii.perform_with_points(s1, d1, s2, d2, ta, tt, &mut lp, gi, kr, pw)
        }
        _ => {
            let st = fs(&c["st"]);
            ii.perform_start(s1, d1, s2, d2, st[0], st[1], st[2], st[3], ta, tt)
        }
    }
}

/// Whether the only difference is duplicate roots that the PutPointsOnLine departure leaves out: every line's
/// vertices are vertices of the golden's line (bit for bit), and every vertex of the golden's line lies within
/// the tolerance SearchOnBoundaries gives new points, min(1000 TolArc, 0.005), of one of ours.
fn vertices_on_duplicates(c: &Value, ii: &Intersection, d1: &TopolTool, d2: &TopolTool) -> bool {
    let tol = (1000.0 * f(&c["ta"])).min(0.005);
    let ol = c["lines"].as_array().unwrap();
    if ol.len() != ii.sequence_of_line().len() {
        return false;
    }
    let xyz = |v: &Value| {
        let p = fs(&v["p"]);
        [p[0], p[1], p[2]]
    };
    let dist = |a: [f64; 3], b: [f64; 3]| ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    for (l, o) in ii.sequence_of_line().iter().zip(ol) {
        let mine = line_json(l, Some(d1), Some(d2));
        let (Some(ours), Some(theirs)) = (mine["vtx"].as_array(), o["vtx"].as_array()) else { return false };
        let ours: Vec<[f64; 3]> = ours.iter().map(xyz).collect();
        let theirs: Vec<[f64; 3]> = theirs.iter().map(xyz).collect();
        if !ours.iter().all(|p| theirs.contains(p)) || !theirs.iter().all(|q| ours.iter().any(|p| dist(*p, *q) <= tol)) {
            return false;
        }
    }
    true
}

fn run(name: &str) -> Totals {
    let mut t = Totals::default();
    for (ic, c) in golden(name).iter().enumerate() {
        t.cases += 1;
        if std::env::var("INTER_TRACE").is_ok() {
            eprintln!("{name}#{ic}");
        }
        let s1 = surface(&c["s1"]);
        let s2 = surface(&c["s2"]);
        let mut d1 = TopolTool::new(&s1).unwrap();
        let mut d2 = TopolTool::new(&s2).unwrap();
        let mut ii = Intersection::new();
        let res = perform(c, &mut ii, &s1, &mut d1, &s2, &mut d2);
        let pname = path_name(ii.path()).to_string();
        if let Err(Error::NotImplemented(w)) = res {
            *t.pending.entry(w.to_string()).or_default() += 1;
            continue;
        }
        let ps = t.paths.entry(pname).or_default();
        ps.cases += 1;
        let tag = format!("{name}#{ic} ({} {}, mode {})", c["s1"]["k"], c["s2"]["k"], c["mode"]);
        match (&res, c.get("e").is_some()) {
            (Err(_), true) => {
                t.throws_agreed += 1;
                ps.agreed += 1;
                continue;
            }
            (Err(e), false) => {
                ps.bad.push(format!("{tag}: rust Err {e:?}, OCCT did not throw"));
                continue;
            }
            (Ok(()), true) => {
                ps.bad.push(format!("{tag}: OCCT threw, rust Ok"));
                continue;
            }
            _ => {}
        }
        let mut bad = Vec::new();
        let mut agr = Agreement::default();
        // the self-intersection numbers the arcs of both sides on D1
        let d2 = if common::i(&c["ov"]) == 3 { &d1 } else { &d2 };
        let eq = |w: &str, a: i64, b: i64, bad: &mut Vec<String>| {
            if a != b {
                bad.push(format!("{w}: rust {a} occt {b}"));
            }
        };
        eq("dn", ii.is_done() as i64, common::i(&c["dn"]), &mut bad);
        eq("em", acc(ii.is_empty()), common::i(&c["em"]), &mut bad);
        eq("tg", acc(ii.tangent_faces()), common::i(&c["tg"]), &mut bad);
        eq("op", acc(ii.opposite_faces()), common::i(&c["op"]), &mut bad);
        if ii.is_done() && common::i(&c["dn"]) == 1 {
            let op = c["pts"].as_array().unwrap();
            let ol = c["lines"].as_array().unwrap();
            eq("nbpts", ii.points().len() as i64, op.len() as i64, &mut bad);
            eq("nblines", ii.sequence_of_line().len() as i64, ol.len() as i64, &mut bad);
            let types = |v: &[Value]| v.iter().map(|l| common::i(&l["type"])).collect::<Vec<_>>();
            let port: Vec<Value> = ii.sequence_of_line().iter().map(|l| reduce(line_json(l, Some(&d1), Some(d2)))).collect();
            if types(&port) == types(ol) {
                ps.same_lines += 1;
            }
            for (k, (p, o)) in ii.points().iter().zip(op).enumerate() {
                compare_json(&point_json(p, Some(&d1), Some(d2)), o, &format!("pt{}", k + 1), &mut agr, &mut bad);
            }
            for (k, (l, o)) in ii.sequence_of_line().iter().zip(ol).enumerate() {
                ps.lines += 1;
                ps.vertices += l.nb_vertex() as usize;
                if let Some(w) = l.as_wline() {
                    ps.wpoints += w.nb_pnts() as usize;
                }
                let mut pj = port[k].clone();
                let mut oj = o.clone();
                let (ph, oh) = (pj.as_object_mut().unwrap().remove("ph"), oj.as_object_mut().unwrap().remove("ph"));
                if ph != oh {
                    bad.push(format!("L{}.ph: point hash differs", k + 1));
                }
                compare_json(&pj, &oj, &format!("L{}", k + 1), &mut agr, &mut bad);
            }
        }
        if bad.is_empty() && agr.max_ulps == 0 {
            ps.agreed += 1;
        } else if ii.is_done()
            && common::i(&c["dn"]) == 1
            && !bad.is_empty()
            && bad.iter().all(|b| {
                let what = b.split(':').next().unwrap_or("");
                what.contains(".vtx") || what.ends_with(".fi") || what.ends_with(".li")
            })
            && vertices_on_duplicates(c, &ii, &d1, d2)
        {
            // the PutPointsOnLine departure (occt-inttools/tests/ff_tangent_corner.rs)
            ps.root_duplicates += 1;
            continue;
        }
        for b in bad {
            ps.bad.push(format!("{tag}: {b}"));
        }
        if agr.max_ulps > ps.agr.max_ulps {
            ps.agr.max_ulps = agr.max_ulps;
            ps.agr.max_abs = agr.max_abs;
            ps.agr.worst = format!("{tag}: {}", agr.worst);
        }
        ps.agr.compared += agr.compared;
        ps.agr.exact += agr.exact;
    }
    eprintln!("{name}: {} cases, {} throws agreed", t.cases, t.throws_agreed);
    for (w, n) in &t.pending {
        eprintln!("  pending ({n} cases): {w}");
    }
    for (p, s) in &t.paths {
        eprintln!(
            "  {p}: {} cases, {} agree fully, {} with duplicate roots left out, {} same line count/types, {} lines, {} vertices, {} WLine points; {} values, {} bit-identical, worst {} ulps {}",
            s.cases, s.agreed, s.root_duplicates, s.same_lines, s.lines, s.vertices, s.wpoints, s.agr.compared, s.agr.exact, s.agr.max_ulps, s.agr.worst
        );
        for b in s.bad.iter().take(12) {
            eprintln!("    {b}");
        }
        if s.bad.len() > 12 {
            eprintln!("    ... {} mismatches", s.bad.len());
        }
    }
    t
}

fn check(name: &str, t: &Totals) {
    for (p, s) in &t.paths {
        assert!(s.bad.is_empty(), "{name} {p}: {} mismatches", s.bad.len());
        if s.agr.compared > 0 {
            s.agr.assert_within(&format!("{name} {p}"), 0);
        }
    }
}

#[test]
fn inter_geom_geom() {
    let t = run("intss_inter_gg");
    check("intss_inter_gg", &t);
}

#[test]
fn inter_infinite() {
    let t = run("intss_inter_inf");
    check("intss_inter_inf", &t);
}

#[test]
fn inter_geom_param() {
    let t = run("intss_inter_gp");
    check("intss_inter_gp", &t);
}

#[test]
fn inter_param_param() {
    let t = run("intss_inter_pp");
    check("intss_inter_pp", &t);
}

/// DefineUVMaxStep, CheckSingularPoints both ways, PrepareSurfaces (bounds of every resulting surface).
#[test]
fn inter_aux() {
    let mut agr = Agreement::default();
    let mut bad = Vec::new();
    let mut n = 0;
    for (ic, c) in golden("intss_inter_aux").iter().enumerate() {
        n += 1;
        let s1 = surface(&c["s1"]);
        let s2 = surface(&c["s2"]);
        let mut d1 = TopolTool::new(&s1).unwrap();
        let mut d2 = TopolTool::new(&s2).unwrap();
        let tol = f(&c["tol"]);
        let cs = (|| -> Result<(f64, f64, f64, f64, f64)> {
            let (b1, x1) = intersection::check_singular_points(&s1, &mut d1, &s2, false)?;
            let (b2, x2) = intersection::check_singular_points(&s2, &mut d2, &s1, false)?;
            let st = intersection::define_uv_max_step(&s1, &mut d1, &s2, &mut d2, false)?;
            Ok((b1 as i32 as f64, x1, b2 as i32 as f64, x2, st))
        })();
        match (cs, c.get("cse").is_some()) {
            (Ok((b1, x1, b2, x2, st)), false) => {
                agr.check_all(&format!("aux#{ic}.cs"), &[b1, x1, b2, x2, st], &[fs(&c["cs1"]), fs(&c["cs2"]), vec![f(&c["step"])]].concat());
            }
            (Err(_), true) => {}
            (r, _) => bad.push(format!("aux#{ic}: check singular points rust {r:?}, occt {}", c.get("cse").is_some())),
        }
        match (intersection::prepare_surfaces(&s1, &d1, &s2, &d2, tol), c.get("pse").is_some()) {
            (Ok((v1, v2)), false) => {
                for (v, key) in [(v1, "ps1"), (v2, "ps2")] {
                    let b: Vec<f64> = v
                        .iter()
                        .flat_map(|s| [s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter()])
                        .collect();
                    let o = fs(&c[key]);
                    if b.len() != o.len() {
                        bad.push(format!("aux#{ic}.{key}: {} surfaces, occt {}", b.len() / 4, o.len() / 4));
                    } else {
                        agr.check_all(&format!("aux#{ic}.{key}"), &b, &o);
                    }
                }
            }
            (Err(_), true) => {}
            (r, _) => bad.push(format!("aux#{ic}: prepare surfaces rust {:?}, occt {}", r.map(|_| ()), c.get("pse").is_some())),
        }
    }
    eprintln!("intss_inter_aux: {n} cases, {} values, {} bit-identical, worst {} ulps {}", agr.compared, agr.exact, agr.max_ulps, agr.worst);
    for b in bad.iter().take(20) {
        eprintln!("  {b}");
    }
    assert!(bad.is_empty(), "{} mismatches", bad.len());
    agr.assert_within("intss_inter_aux", 0);
}
