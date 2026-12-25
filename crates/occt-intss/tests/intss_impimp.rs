//! IntPatch_ImpImpIntersection against OCCT 8.0.2: goldens/intss_impimp{,_ct,_cycy,_cycy2}.json from
//! oracle/intss_impimp.cpp (see there for the case format). Every case compares the status, the accessors (with
//! their throws), the isolated points and every line: type, transitions, iso flags, the GLine geometry, the ALine
//! bounds, the RLine arcs and polygon, the WLine points, periods and arcs, the first/last indices and every vertex
//! (point, the parameters on both surfaces and on the line, tolerance, tangency, multiplicity, and per side the
//! arc by index, parameter on the arc, both transitions and the vertex).

use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{ConicalSurface, CylindricalSurface, GeomAdaptorSurface, Plane, SphericalSurface, Surface, ToroidalSurface};
use occt_gp::{Ax2, Ax3, Dir, Pnt};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::intpatch::impimp::{ImpImpIntersection, IntStatus};
use occt_intss::intpatch::line::Line;
use occt_intss::intpatch::point::Point;
use occt_intss::intsurf::line_on_2s::LineOn2S;
use occt_intss::intsurf::transition::{Transition, TypeTrans};
use occt_intss::{Error, Result};
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;
use std::sync::Arc;

fn frame(a: &[f64]) -> Ax3 {
    let mut ax = Ax3::new(
        Pnt::new(a[0], a[1], a[2]),
        Dir::new(a[3], a[4], a[5]).unwrap(),
        Dir::new(a[6], a[7], a[8]).unwrap(),
    )
    .unwrap();
    if a[9] != 0.0 {
        ax.y_reverse();
    }
    ax
}

/// intss_common.hxx's surface JSON as GeomAdaptor_Surface (natural bounds, or "b" with tolerances 0).
fn surface(j: &Value) -> SurfaceAdaptor {
    let ax = frame(&fs(&j["ax"]));
    let s = match j["k"].as_str().unwrap() {
        "pln" => Surface::Plane(Plane::new(ax)),
        "cyl" => Surface::Cylinder(CylindricalSurface::new(ax, f(&j["r"])).unwrap()),
        "con" => Surface::Cone(ConicalSurface::new(ax, f(&j["ang"]), f(&j["r"])).unwrap()),
        "sph" => Surface::Sphere(SphericalSurface::new(ax, f(&j["r"])).unwrap()),
        "tor" => Surface::Torus(ToroidalSurface::new(ax, f(&j["r"]), f(&j["r2"])).unwrap()),
        k => panic!("surface kind {k}"),
    };
    let h = Arc::new(s);
    let g = if j.get("b").is_some() {
        let b = fs(&j["b"]);
        GeomAdaptorSurface::with_bounds(&h, b[0], b[1], b[2], b[3], 0.0, 0.0).unwrap()
    } else {
        GeomAdaptorSurface::new(&h).unwrap()
    };
    SurfaceAdaptor::Geom(g)
}

/// Comparison state: float agreement plus the discrete mismatches (with the case that shows them first).
#[derive(Default)]
struct Cmp {
    agr: Agreement,
    bad: Vec<String>,
}

impl Cmp {
    fn eq<T: PartialEq + std::fmt::Debug>(&mut self, what: &str, rust: T, occt: T) {
        if rust != occt {
            self.bad.push(format!("{what}: rust {rust:?} occt {occt:?}"));
        }
    }
    fn num(&mut self, what: &str, rust: f64, occt: &Value) {
        self.agr.check(|| what.to_string(), rust, f(occt));
    }
    fn nums(&mut self, what: &str, rust: &[f64], occt: &Value) {
        let o = fs(occt);
        if o.len() != rust.len() {
            self.bad.push(format!("{what}: {} values, occt {}", rust.len(), o.len()));
            return;
        }
        self.agr.check_all(what, rust, &o);
    }
}

fn int(v: &Value) -> i64 {
    v.as_i64().unwrap_or_else(|| panic!("not an int: {v}"))
}

fn trans(t: &Transition) -> [i64; 4] {
    let ty = t.transition_type();
    let tg = if ty == TypeTrans::Undecided { -1 } else { t.is_tangent().unwrap() as i64 };
    let (si, op) = if ty == TypeTrans::Touch {
        (t.situation().unwrap() as i64, t.is_opposite().unwrap() as i64)
    } else {
        (-1, -1)
    };
    [ty as i64, tg, si, op]
}

fn ints4(v: &Value) -> [i64; 4] {
    let a: Vec<i64> = v.as_array().unwrap().iter().map(int).collect();
    [a[0], a[1], a[2], a[3]]
}

fn arc_index(d: &TopolTool, a: Option<&occt_intss::adaptor::HCurve2d>) -> i64 {
    match a {
        None => -1,
        Some(a) => d.arc_index(a).map_or(-2, |k| k as i64),
    }
}

fn side(c: &mut Cmp, w: &str, p: &Point, first: bool, d: &TopolTool, o: &Value) {
    let on = if first { p.is_on_dom_s1() } else { p.is_on_dom_s2() };
    let vx = if first { p.is_vertex_on_s1() } else { p.is_vertex_on_s2() };
    c.eq(&format!("{w}.on"), on as i64, int(&o["on"]));
    c.eq(&format!("{w}.vx"), vx as i64, int(&o["vx"]));
    if on && int(&o["on"]) == 1 {
        let (arc, tl, ta, pa) = if first {
            (p.arc_on_s1().unwrap(), p.transition_line_arc1().unwrap(), p.transition_on_s1().unwrap(), p.parameter_on_arc1().unwrap())
        } else {
            (p.arc_on_s2().unwrap(), p.transition_line_arc2().unwrap(), p.transition_on_s2().unwrap(), p.parameter_on_arc2().unwrap())
        };
        c.eq(&format!("{w}.arc"), arc_index(d, arc), int(&o["arc"]));
        c.num(&format!("{w}.pa"), pa, &o["pa"]);
        c.eq(&format!("{w}.tl"), trans(tl), ints4(&o["tl"]));
        c.eq(&format!("{w}.ta"), trans(ta), ints4(&o["ta"]));
    }
    if vx && int(&o["vx"]) == 1 {
        let v = if first { p.vertex_on_s1().unwrap() } else { p.vertex_on_s2().unwrap() };
        match (v, o["hv"].is_null()) {
            (None, true) => {}
            (Some(v), false) => {
                let q = v.value();
                c.nums(&format!("{w}.hv"), &[q.x(), q.y(), v.orientation() as i32 as f64], &o["hv"]);
            }
            (v, _) => c.bad.push(format!("{w}.hv: rust {:?} occt {}", v.is_some(), o["hv"])),
        }
    }
}

fn point(c: &mut Cmp, w: &str, p: &Point, d1: &TopolTool, d2: &TopolTool, o: &Value) {
    let q = p.value();
    let (u1, v1, u2, v2) = p.parameters();
    c.nums(&format!("{w}.p"), &[q.x(), q.y(), q.z(), u1, v1, u2, v2], &o["p"]);
    c.num(&format!("{w}.par"), p.parameter_on_line(), &o["par"]);
    c.num(&format!("{w}.tol"), p.tolerance(), &o["tol"]);
    c.eq(&format!("{w}.tg"), p.is_tangency_point() as i64, int(&o["tg"]));
    c.eq(&format!("{w}.mu"), p.is_multiple() as i64, int(&o["mu"]));
    side(c, &format!("{w}.s1"), p, true, d1, &o["s1"]);
    side(c, &format!("{w}.s2"), p, false, d2, &o["s2"]);
}

fn ax2(a: &Ax2) -> Vec<f64> {
    let (l, d, x, y) = (a.location(), a.direction(), a.x_direction(), a.y_direction());
    vec![l.x(), l.y(), l.z(), d.x(), d.y(), d.z(), x.x(), x.y(), x.z(), y.x(), y.y(), y.z()]
}

fn pts(l: &LineOn2S) -> Vec<f64> {
    let mut v = Vec::with_capacity(7 * l.nb_points() as usize);
    for p in l.points() {
        let q = p.value();
        let (u1, v1, u2, v2) = p.parameters();
        v.extend_from_slice(&[q.x(), q.y(), q.z(), u1, v1, u2, v2]);
    }
    v
}

fn line(c: &mut Cmp, w: &str, l: &Line, d1: &TopolTool, d2: &TopolTool, o: &Value) -> Result<()> {
    c.eq(&format!("{w}.type"), l.arc_type() as i64, int(&o["type"]));
    if l.arc_type() as i64 != int(&o["type"]) {
        return Ok(());
    }
    c.eq(&format!("{w}.tg"), l.is_tangent() as i64, int(&o["tg"]));
    c.eq(&format!("{w}.t1"), l.transition_on_s1() as i64, int(&o["t1"]));
    c.eq(&format!("{w}.t2"), l.transition_on_s2() as i64, int(&o["t2"]));
    let s1 = if l.transition_on_s1() == TypeTrans::Touch { l.situation_s1()? as i64 } else { -1 };
    let s2 = if l.transition_on_s2() == TypeTrans::Touch { l.situation_s2()? as i64 } else { -1 };
    c.eq(&format!("{w}.s1"), s1, int(&o["s1"]));
    c.eq(&format!("{w}.s2"), s2, int(&o["s2"]));
    let iso = [l.is_u_iso_on_s1() as i64, l.is_v_iso_on_s1() as i64, l.is_u_iso_on_s2() as i64, l.is_v_iso_on_s2() as i64];
    c.eq(&format!("{w}.iso"), iso, ints4(&o["iso"]));
    match l {
        Line::G(g) => {
            let (geom, r) = match l.arc_type() {
                occt_intss::intpatch::line::IType::Lin => {
                    let ln = g.line()?;
                    let (p, d) = (ln.location(), ln.direction());
                    (vec![p.x(), p.y(), p.z(), d.x(), d.y(), d.z()], None)
                }
                occt_intss::intpatch::line::IType::Circle => {
                    let ci = g.circle()?;
                    (ax2(ci.position()), Some(vec![ci.radius()]))
                }
                occt_intss::intpatch::line::IType::Ellipse => {
                    let e = g.ellipse()?;
                    (ax2(e.position()), Some(vec![e.major_radius(), e.minor_radius()]))
                }
                occt_intss::intpatch::line::IType::Parabola => {
                    let p = g.parabola()?;
                    (ax2(p.position()), Some(vec![p.focal()]))
                }
                _ => {
                    let h = g.hyperbola()?;
                    (ax2(h.position()), Some(vec![h.major_radius(), h.minor_radius()]))
                }
            };
            c.nums(&format!("{w}.geom"), &geom, &o["geom"]);
            if let Some(r) = r {
                c.nums(&format!("{w}.r"), &r, &o["r"]);
            }
        }
        Line::A(a) => match (a.first_parameter(), a.last_parameter()) {
            (Ok((f1, i1)), Ok((l1, i2))) => {
                c.nums(&format!("{w}.first"), &[f1, i1 as i32 as f64], &o["first"]);
                c.nums(&format!("{w}.last"), &[l1, i2 as i32 as f64], &o["last"]);
            }
            _ => c.eq(&format!("{w}.first(null)"), true, o["first"].is_null()),
        },
        Line::R(rl) => {
            let a1 = if rl.is_arc_on_s1() { Some(arc_index(d1, rl.arc_on_s1())) } else { None };
            let a2 = if rl.is_arc_on_s2() { Some(arc_index(d2, rl.arc_on_s2())) } else { None };
            c.eq(&format!("{w}.a1"), a1, o.get("a1").map(int));
            c.eq(&format!("{w}.a2"), a2, o.get("a2").map(int));
            let (p1, p2) = rl.param_on_s1();
            c.nums(&format!("{w}.pr1"), &[p1, p2], &o["pr1"]);
            let (p1, p2) = rl.param_on_s2();
            c.nums(&format!("{w}.pr2"), &[p1, p2], &o["pr2"]);
            c.eq(&format!("{w}.haspoly"), rl.has_polygon(), o.get("pts").is_some());
            if let (Some(cv), Some(op)) = (rl.curve(), o.get("pts")) {
                c.nums(&format!("{w}.pts"), &pts(cv), op);
            }
        }
        Line::W(wl) => {
            let per = [wl.u1_period(), wl.v1_period(), wl.u2_period(), wl.v2_period()];
            c.nums(&format!("{w}.per"), &per, &o["per"]);
            let a1 = if wl.has_arc_on_s1() { Some(arc_index(d1, wl.get_arc_on_s1())) } else { None };
            let a2 = if wl.has_arc_on_s2() { Some(arc_index(d2, wl.get_arc_on_s2())) } else { None };
            c.eq(&format!("{w}.a1"), a1, o.get("a1").map(int));
            c.eq(&format!("{w}.a2"), a2, o.get("a2").map(int));
            c.eq(&format!("{w}.way"), wl.get_creating_way() as i64, int(&o["way"]));
            c.eq(&format!("{w}.purge"), wl.is_purging_allowed() as i64, int(&o["purge"]));
            c.nums(&format!("{w}.pts"), &pts(wl.curve()), &o["pts"]);
        }
    }
    // first/last: 0 when absent, the index, -1 when out of range
    let nb = l.nb_vertex();
    let (fi, li) = l.first_last_indices();
    let idx = |has: bool, k: i32| if !has { 0 } else if k >= 1 && k <= nb { k as i64 } else { -1 };
    c.eq(&format!("{w}.fi"), idx(l.has_first_point(), fi), int(&o["fi"]));
    c.eq(&format!("{w}.li"), idx(l.has_last_point(), li), int(&o["li"]));
    let ov = o["vtx"].as_array().unwrap();
    c.eq(&format!("{w}.nbvtx"), nb as usize, ov.len());
    for (k, (v, ov)) in l.vertices().iter().zip(ov).enumerate() {
        point(c, &format!("{w}.v{}", k + 1), v, d1, d2, ov);
    }
    Ok(())
}

fn acc(r: Result<bool>) -> i64 {
    match r {
        Ok(b) => b as i64,
        Err(_) => -1,
    }
}

/// Whether a case is a cylinder and a sphere inside the domain of the IntAna departure (docs/STATUS.md):
/// the centre within the tangential tolerance of the axis. OCCT asks for it to be on the axis exactly (which
/// rounding can defeat even where this distance comes out 0) and for the radii to compare exactly.
fn cyl_sph_departure(c: &Value, tt: f64) -> bool {
    let (j1, j2) = (&c["s1"], &c["s2"]);
    let (jc, js) = match (j1["k"].as_str().unwrap(), j2["k"].as_str().unwrap()) {
        ("cyl", "sph") => (j1, j2),
        ("sph", "cyl") => (j2, j1),
        _ => return false,
    };
    let (a, b) = (fs(&jc["ax"]), fs(&js["ax"]));
    let v = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let n = (a[3] * a[3] + a[4] * a[4] + a[5] * a[5]).sqrt();
    let s = (v[0] * a[3] + v[1] * a[4] + v[2] * a[5]) / n;
    let off = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2] - s * s)
        .max(0.0)
        .sqrt();
    off <= tt
}

#[derive(Default)]
struct Totals {
    cases: usize,
    agreed: usize,
    throws: usize,
    lines: usize,
    vertices: usize,
    wpoints: usize,
    departures: usize,
    bad: Vec<String>,
    agr: Agreement,
}

fn run(name: &str, max_ulps: u64) {
    let mut t = Totals::default();
    for (ic, c) in golden(name).iter().enumerate() {
        t.cases += 1;
        if std::env::var("IMPIMP_TRACE").is_ok() {
            eprintln!("{name}#{ic}");
        }
        let s1 = surface(&c["s1"]);
        let s2 = surface(&c["s2"]);
        let mut d1 = TopolTool::new(&s1).unwrap();
        let mut d2 = TopolTool::new(&s2).unwrap();
        let (ta, tt, kr) = (f(&c["ta"]), f(&c["tt"]), int(&c["kr"]) == 1);
        let mut ii = ImpImpIntersection::new();
        let res = ii.perform(&s1, &mut d1, &s2, &mut d2, ta, tt, kr);
        let mut cmp = Cmp::default();
        match res {
            Err(Error::NotImplemented(w)) => {
                t.bad.push(format!("{name}#{ic}: not implemented: {w}"));
                continue;
            }
            Err(e) => {
                if c.get("e").is_some() {
                    t.throws += 1;
                    t.agreed += 1;
                } else {
                    t.bad.push(format!("{name}#{ic}: rust Err {e:?}, OCCT did not throw"));
                }
                continue;
            }
            Ok(()) => {
                if c.get("e").is_some() {
                    t.bad.push(format!("{name}#{ic}: OCCT threw, rust Ok"));
                    continue;
                }
            }
        }
        let st = match ii.get_status() {
            IntStatus::Ok => 0,
            IntStatus::InfiniteSectionCurve => 1,
            IntStatus::Fail => 2,
        };
        cmp.eq("st", st, int(&c["st"]));
        cmp.eq("dn", ii.is_done() as i64, int(&c["dn"]));
        cmp.eq("em", acc(ii.is_empty()), int(&c["em"]));
        cmp.eq("tg", acc(ii.tangent_faces()), int(&c["tg"]));
        cmp.eq("op", acc(ii.opposite_faces()), int(&c["op"]));
        if ii.is_done() && int(&c["dn"]) == 1 {
            let op = c["pts"].as_array().unwrap();
            let ol = c["lines"].as_array().unwrap();
            cmp.eq("nbpts", ii.nb_pnts().unwrap() as usize, op.len());
            cmp.eq("nblines", ii.nb_lines().unwrap() as usize, ol.len());
            for (k, (p, o)) in ii.points().iter().zip(op).enumerate() {
                point(&mut cmp, &format!("pt{}", k + 1), p, &d1, &d2, o);
            }
            for (k, (l, o)) in ii.lines().iter().zip(ol).enumerate() {
                t.lines += 1;
                t.vertices += l.nb_vertex() as usize;
                if let Line::W(w) = l {
                    t.wpoints += w.nb_pnts() as usize;
                }
                if let Err(e) = line(&mut cmp, &format!("L{}", k + 1), l, &d1, &d2, o) {
                    cmp.bad.push(format!("L{}: rust Err {e:?}", k + 1));
                }
            }
        }
        if cmp.bad.is_empty() && cmp.agr.max_ulps == 0 {
            t.agreed += 1;
        } else if cyl_sph_departure(c, tt) {
            // a deliberate departure: covered by occt-intana/tests/cylinder_sphere_tolerant.rs
            t.departures += 1;
            continue;
        }
        for b in cmp.bad {
            t.bad.push(format!("{name}#{ic} (mode {}): {b}", c["mode"]));
        }
        if cmp.agr.max_ulps > 0 {
            let w = format!("{name}#{ic} (mode {}): {}", c["mode"], cmp.agr.worst);
            if cmp.agr.max_ulps > t.agr.max_ulps {
                t.agr.max_ulps = cmp.agr.max_ulps;
                t.agr.max_abs = cmp.agr.max_abs;
                t.agr.worst = w;
            }
        }
        t.agr.compared += cmp.agr.compared;
        t.agr.exact += cmp.agr.exact;
    }
    eprintln!(
        "{name}: {} cases, {} agree fully, {} throws agreed, {} lines, {} vertices, {} WLine points, {} differ by the cylinder/sphere departure",
        t.cases, t.agreed, t.throws, t.lines, t.vertices, t.wpoints, t.departures
    );
    for b in t.bad.iter().take(25) {
        eprintln!("  {b}");
    }
    if !t.bad.is_empty() {
        eprintln!("  ... {} discrete mismatches", t.bad.len());
    }
    t.agr.assert_within(name, max_ulps);
    assert!(t.bad.is_empty(), "{name}: {} discrete mismatches", t.bad.len());
}

#[test]
fn impimp_pln_cyl_sph() {
    run("intss_impimp", 0);
}

#[test]
fn impimp_cone_torus() {
    run("intss_impimp_ct", 0);
}

#[test]
fn impimp_cyl_cyl() {
    run("intss_impimp_cycy", 0);
}

#[test]
fn impimp_cyl_cyl_2() {
    run("intss_impimp_cycy2", 0);
}
