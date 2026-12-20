//! The structural fingerprint of a shape (the Rust twin of oracle/prim_fp.hxx) and the golden comparison.
//!
//! Ids are first-seen indices in the same visiting order as the oracle, so equal JSON means equal structure,
//! sharing, orientations, locations, flags and geometry.
#![allow(dead_code)]

use occt_geom::geom2d::Curve2d;
use occt_geom::{Curve, GeomCurve, GeomSurface, Surface};
use occt_gp::{Ax2, Ax22d, Ax3, Dir, Pnt};
use occt_testkit::{f, Agreement};
use occt_topo::brep::{CurveRepresentation, PointRepresentation};
use occt_topo::topods::Iterator as TIterator;
use occt_topo::{top_exp, Explorer, IndexedMapOfShape, Location, Shape, ShapeEnum};
use serde_json::{json, Value};
use std::collections::HashMap;

fn n(x: f64) -> Value {
    if x.is_nan() {
        json!("nan")
    } else if x.is_infinite() {
        json!(if x > 0. { "inf" } else { "-inf" })
    } else {
        json!(x)
    }
}

#[derive(Default)]
struct W(Vec<Value>);
impl W {
    fn k(&mut self, s: &str) {
        self.0.push(json!(s));
    }
    fn n(&mut self, x: f64) {
        self.0.push(n(x));
    }
    fn i(&mut self, x: i64) {
        self.0.push(json!(x));
    }
    fn raw(&mut self, v: Value) {
        self.0.push(v);
    }
    fn xyz(&mut self, x: f64, y: f64, z: f64) {
        self.n(x);
        self.n(y);
        self.n(z);
    }
    fn pnt(&mut self, p: &Pnt) {
        self.xyz(p.x(), p.y(), p.z());
    }
    fn dir(&mut self, d: &Dir) {
        self.xyz(d.x(), d.y(), d.z());
    }
    fn ax2(&mut self, a: &Ax2) {
        self.pnt(a.location());
        self.dir(a.direction());
        self.dir(a.x_direction());
        self.dir(a.y_direction());
    }
    fn ax3(&mut self, a: &Ax3) {
        self.pnt(a.location());
        self.dir(a.direction());
        self.dir(a.x_direction());
        self.dir(a.y_direction());
    }
    fn ax22d(&mut self, a: &Ax22d) {
        self.n(a.location().x());
        self.n(a.location().y());
        self.n(a.x_direction().x());
        self.n(a.x_direction().y());
        self.n(a.y_direction().x());
        self.n(a.y_direction().y());
    }
    fn arr(self) -> Value {
        Value::Array(self.0)
    }
}

#[derive(Default)]
struct Fp {
    tsh: HashMap<usize, i64>,
    dat: HashMap<usize, i64>,
    c3: HashMap<usize, i64>,
    c2: HashMap<usize, i64>,
    su: HashMap<usize, i64>,
    locs: Vec<Location>,
    ts: Vec<Value>,
    locj: Vec<Value>,
    c3j: Vec<Value>,
    c2j: Vec<Value>,
    sj: Vec<Value>,
}

fn curve(c: &Curve) -> Value {
    let mut w = W::default();
    match c {
        Curve::Line(l) => {
            w.k("L");
            w.pnt(l.position().location());
            w.dir(l.position().direction());
        }
        Curve::Circle(ci) => {
            w.k("C");
            w.ax2(ci.position());
            w.n(ci.radius());
        }
        Curve::Ellipse(e) => {
            w.k("E");
            w.ax2(e.position());
            w.n(e.major_radius());
            w.n(e.minor_radius());
        }
        Curve::Trimmed(t) => {
            w.k("T");
            w.raw(curve(t.basis_curve()));
            w.n(t.first_parameter());
            w.n(t.last_parameter());
        }
        Curve::BSpline(b) => {
            w.k("B");
            w.i(b.degree() as i64);
            w.i(b.is_periodic() as i64);
            w.i(b.is_rational() as i64);
            w.i(b.nb_poles() as i64);
            w.i(b.nb_knots() as i64);
            for p in b.poles() {
                w.pnt(p);
            }
            for x in b.weights() {
                w.n(x);
            }
            for (k, m) in b.knots().iter().zip(b.multiplicities()) {
                w.n(*k);
                w.i(*m as i64);
            }
        }
        Curve::Bezier(z) => {
            w.k("Z");
            w.i(z.nb_poles() as i64);
            let wt = z.weights();
            for (p, x) in z.poles().iter().zip(wt) {
                w.pnt(p);
                w.n(x);
            }
        }
        _ => {
            w.k("?");
        }
    }
    w.arr()
}

fn pcurve(c: &Curve2d) -> Value {
    let mut w = W::default();
    match c {
        Curve2d::Line(l) => {
            w.k("L");
            w.n(l.location().x());
            w.n(l.location().y());
            w.n(l.direction().x());
            w.n(l.direction().y());
        }
        Curve2d::Circle(ci) => {
            w.k("C");
            w.ax22d(ci.position());
            w.n(ci.radius());
        }
        Curve2d::Ellipse(e) => {
            w.k("E");
            w.ax22d(e.position());
            w.n(e.major_radius());
            w.n(e.minor_radius());
        }
        Curve2d::Trimmed(t) => {
            use occt_geom::geom2d::GeomCurve2d;
            w.k("T");
            w.raw(pcurve(t.basis_curve()));
            w.n(t.first_parameter());
            w.n(t.last_parameter());
        }
        Curve2d::BSpline(b) => {
            use occt_geom::geom2d::GeomCurve2d;
            w.k("B");
            w.i(b.degree() as i64);
            w.i(b.is_periodic() as i64);
            w.i(b.is_rational() as i64);
            w.i(b.nb_poles() as i64);
            w.i(b.nb_knots() as i64);
            for p in b.poles() {
                w.n(p.x());
                w.n(p.y());
            }
            for x in b.weights() {
                w.n(x);
            }
            for (k, m) in b.knots().iter().zip(b.multiplicities()) {
                w.n(*k);
                w.i(*m as i64);
            }
        }
        Curve2d::Bezier(z) => {
            w.k("Z");
            w.i(z.nb_poles() as i64);
            let wt = z.weights();
            for (p, x) in z.poles().iter().zip(wt) {
                w.n(p.x());
                w.n(p.y());
                w.n(x);
            }
        }
        _ => {
            w.k("?");
        }
    }
    w.arr()
}

fn surface(s: &Surface) -> Value {
    let mut w = W::default();
    match s {
        Surface::Plane(p) => {
            w.k("P");
            w.ax3(p.position());
        }
        Surface::Cylinder(c) => {
            w.k("Y");
            w.ax3(c.position());
            w.n(c.radius());
        }
        Surface::Cone(k) => {
            w.k("K");
            w.ax3(k.position());
            w.n(k.semi_angle());
            w.n(k.ref_radius());
        }
        Surface::Sphere(sp) => {
            w.k("S");
            w.ax3(sp.position());
            w.n(sp.radius());
        }
        Surface::Torus(t) => {
            w.k("O");
            w.ax3(t.position());
            w.n(t.major_radius());
            w.n(t.minor_radius());
        }
        Surface::LinearExtrusion(x) => {
            w.k("X");
            w.raw(curve(x.basis_curve()));
            w.dir(x.direction());
        }
        Surface::Revolution(r) => {
            w.k("R");
            w.raw(curve(r.basis_curve()));
            w.pnt(r.location());
            w.dir(r.direction());
        }
        Surface::RectangularTrimmed(rt) => {
            let (u1, u2, v1, v2) = rt.bounds();
            w.k("RT");
            w.raw(surface(rt.basis_surface()));
            w.n(u1);
            w.n(u2);
            w.n(v1);
            w.n(v2);
        }
        _ => {
            w.k("?");
        }
    }
    w.arr()
}

impl Fp {
    fn did(&mut self, p: usize) -> i64 {
        let k = self.dat.len() as i64;
        *self.dat.entry(p).or_insert(k)
    }
    fn lid(&mut self, l: &Location) -> i64 {
        if let Some(i) = self.locs.iter().position(|x| x.is_equal(l)) {
            return i as i64;
        }
        let mut w = W::default();
        let items: Vec<(usize, i32)> = l.items().map(|(d, p)| (std::sync::Arc::as_ptr(d) as usize, p)).collect();
        for (d, p) in items {
            let id = self.did(d);
            w.raw(json!([id, p]));
        }
        let t = l.transformation();
        for r in 1..=3 {
            for c in 1..=4 {
                w.n(t.value(r, c).unwrap());
            }
        }
        self.locs.push(l.clone());
        self.locj.push(w.arr());
        self.locs.len() as i64 - 1
    }
    fn c3id(&mut self, c: Option<&occt_geom::HCurve>) -> i64 {
        let Some(c) = c else { return -1 };
        let p = std::sync::Arc::as_ptr(c) as usize;
        if let Some(i) = self.c3.get(&p) {
            return *i;
        }
        let id = self.c3j.len() as i64;
        self.c3.insert(p, id);
        self.c3j.push(curve(c));
        id
    }
    fn c2id(&mut self, c: Option<&occt_geom::geom2d::HCurve2d>) -> i64 {
        let Some(c) = c else { return -1 };
        let p = std::sync::Arc::as_ptr(c) as usize;
        if let Some(i) = self.c2.get(&p) {
            return *i;
        }
        let id = self.c2j.len() as i64;
        self.c2.insert(p, id);
        self.c2j.push(pcurve(c));
        id
    }
    fn sid(&mut self, s: Option<&occt_geom::HSurface>) -> i64 {
        let Some(s) = s else { return -1 };
        let p = std::sync::Arc::as_ptr(s) as usize;
        if let Some(i) = self.su.get(&p) {
            return *i;
        }
        let id = self.sj.len() as i64;
        self.su.insert(p, id);
        self.sj.push(surface(s));
        id
    }
    fn reff(&mut self, s: &Shape) -> Value {
        let t = self.visit(s);
        let l = self.lid(s.location());
        json!([t, s.orientation() as i64, l])
    }
    fn visit(&mut self, s: &Shape) -> i64 {
        let ts = s.tshape().expect("non-null shape").clone();
        let p = std::sync::Arc::as_ptr(&ts) as usize;
        if let Some(i) = self.tsh.get(&p) {
            return *i;
        }
        let id = self.ts.len() as i64;
        self.tsh.insert(p, id);
        self.ts.push(Value::Null);
        let mut ch = W::default();
        let mut it = TIterator::new(s, false, false);
        while it.more() {
            let c = it.value().clone();
            let r = self.reff(&c);
            ch.raw(r);
            it.next();
        }
        let flags = (ts.free() as i64)
            | (ts.modified() as i64) << 1
            | (ts.checked() as i64) << 2
            | (ts.orientable() as i64) << 3
            | (ts.closed() as i64) << 4
            | (ts.infinite() as i64) << 5
            | (ts.convex() as i64) << 6
            | (ts.locked() as i64) << 7;
        let mut r = serde_json::Map::new();
        r.insert("t".into(), json!(s.shape_type() as i64));
        r.insert("f".into(), json!(flags));
        r.insert("ch".into(), ch.arr());
        match s.shape_type() {
            ShapeEnum::Vertex => {
                let tv = ts.vertex_data().unwrap().clone();
                let mut v = W::default();
                v.pnt(&tv.pnt);
                v.n(tv.tolerance);
                let mut prs = W::default();
                for pr in &tv.points {
                    let mut q = W::default();
                    match pr {
                        PointRepresentation::OnCurve { parameter, curve, location } => {
                            q.k("PC");
                            q.n(*parameter);
                            let c = self.c3id(curve.as_ref());
                            q.i(c);
                            let l = self.lid(location);
                            q.i(l);
                        }
                        PointRepresentation::OnCurveOnSurface { parameter, pcurve, surface, location } => {
                            q.k("PCS");
                            q.n(*parameter);
                            let c = self.c2id(pcurve.as_ref());
                            q.i(c);
                            let s = self.sid(surface.as_ref());
                            q.i(s);
                            let l = self.lid(location);
                            q.i(l);
                        }
                        PointRepresentation::OnSurface { parameter, parameter2, surface, location } => {
                            q.k("PS");
                            q.n(*parameter);
                            q.n(*parameter2);
                            let s = self.sid(surface.as_ref());
                            q.i(s);
                            let l = self.lid(location);
                            q.i(l);
                        }
                    }
                    prs.raw(q.arr());
                }
                v.raw(prs.arr());
                r.insert("v".into(), v.arr());
            }
            ShapeEnum::Edge => {
                let te = ts.edge_data().unwrap().clone();
                let mut e = W::default();
                e.n(te.tolerance);
                e.i(te.same_parameter() as i64);
                e.i(te.same_range() as i64);
                e.i(te.degenerated() as i64);
                let mut crs = W::default();
                for cr in &te.curves {
                    let mut q = W::default();
                    match cr {
                        CurveRepresentation::Curve3D { g, curve } => {
                            q.k("C3");
                            let l = self.lid(&g.location);
                            q.i(l);
                            q.n(g.first);
                            q.n(g.last);
                            let c = self.c3id(curve.as_ref());
                            q.i(c);
                        }
                        CurveRepresentation::CurveOnClosedSurface {
                            g,
                            pcurve,
                            pcurve2,
                            surface,
                            continuity,
                            uv1,
                            uv2,
                            uv21,
                            uv22,
                        } => {
                            q.k("CC");
                            let l = self.lid(&g.location);
                            q.i(l);
                            q.n(g.first);
                            q.n(g.last);
                            let a = self.c2id(Some(pcurve));
                            q.i(a);
                            let b = self.c2id(Some(pcurve2));
                            q.i(b);
                            let s = self.sid(surface.as_ref());
                            q.i(s);
                            q.i(*continuity as i64);
                            for p in [uv1, uv2, uv21, uv22] {
                                q.n(p.x());
                                q.n(p.y());
                            }
                        }
                        CurveRepresentation::CurveOnSurface { g, pcurve, surface, uv1, uv2 } => {
                            q.k("CS");
                            let l = self.lid(&g.location);
                            q.i(l);
                            q.n(g.first);
                            q.n(g.last);
                            let a = self.c2id(Some(pcurve));
                            q.i(a);
                            let s = self.sid(surface.as_ref());
                            q.i(s);
                            for p in [uv1, uv2] {
                                q.n(p.x());
                                q.n(p.y());
                            }
                        }
                        CurveRepresentation::CurveOn2Surfaces { location, surface, surface2, location2, continuity } => {
                            q.k("R");
                            let l = self.lid(location);
                            q.i(l);
                            let s1 = self.sid(surface.as_ref());
                            q.i(s1);
                            let s2 = self.sid(surface2.as_ref());
                            q.i(s2);
                            let l2 = self.lid(location2);
                            q.i(l2);
                            q.i(*continuity as i64);
                        }
                    }
                    crs.raw(q.arr());
                }
                e.raw(crs.arr());
                r.insert("e".into(), e.arr());
            }
            ShapeEnum::Face => {
                let tf = ts.face_data().unwrap().clone();
                let mut fw = W::default();
                let s = self.sid(tf.surface.as_ref());
                fw.i(s);
                let l = self.lid(&tf.location);
                fw.i(l);
                fw.n(tf.tolerance);
                fw.i(tf.natural_restriction as i64);
                r.insert("fa".into(), fw.arr());
            }
            _ => {}
        }
        self.ts[id as usize] = Value::Object(r);
        id
    }
}

/// The fingerprint of a shape (null: JSON null).
pub fn fp(s: &Shape) -> Value {
    if s.is_null() {
        return Value::Null;
    }
    let mut f = Fp::default();
    let root = f.reff(s);
    let mut ex = W::default();
    for t in [ShapeEnum::Vertex, ShapeEnum::Edge, ShapeEnum::Wire, ShapeEnum::Face, ShapeEnum::Shell, ShapeEnum::Solid] {
        let mut k = 0;
        let mut e = Explorer::find(s, t);
        while e.more() {
            k += 1;
            e.next();
        }
        let mut m = IndexedMapOfShape::new();
        top_exp::map_shapes(s, t, &mut m);
        ex.i(k);
        ex.i(m.extent() as i64);
    }
    json!({"root": root, "ts": f.ts, "locs": f.locj, "c3": f.c3j, "c2": f.c2j, "s": f.sj, "ex": ex.arr()})
}

/// Golden comparison: structure, strings and integers exactly; numbers by ulps into `agr` (the caller asserts the
/// budget). Returns the first structural mismatch.
pub fn compare(rust: &Value, occt: &Value, path: &str, agr: &mut Agreement) -> Result<(), String> {
    match (rust, occt) {
        (Value::Array(a), Value::Array(b)) => {
            if a.len() != b.len() {
                return Err(format!("{path}: length {} vs {}\n rust {}\n occt {}", a.len(), b.len(), short(rust), short(occt)));
            }
            for (i, (x, y)) in a.iter().zip(b).enumerate() {
                compare(x, y, &format!("{path}[{i}]"), agr)?;
            }
            Ok(())
        }
        (Value::Object(a), Value::Object(b)) => {
            let mut ka: Vec<_> = a.keys().collect();
            let mut kb: Vec<_> = b.keys().collect();
            ka.sort();
            kb.sort();
            if ka != kb {
                return Err(format!("{path}: keys {ka:?} vs {kb:?}"));
            }
            for k in ka {
                compare(&a[k], &b[k], &format!("{path}.{k}"), agr)?;
            }
            Ok(())
        }
        (Value::Number(_), Value::Number(_))
        | (Value::Number(_), Value::String(_))
        | (Value::String(_), Value::Number(_)) => {
            let is_num_str = |v: &Value| matches!(v, Value::String(s) if s == "inf" || s == "-inf" || s == "nan");
            if matches!(rust, Value::String(_)) && !is_num_str(rust) || matches!(occt, Value::String(_)) && !is_num_str(occt) {
                return Err(format!("{path}: {rust} vs {occt}"));
            }
            agr.check(|| path.to_string(), f(rust), f(occt));
            Ok(())
        }
        (Value::String(a), Value::String(b)) => {
            let num = |s: &str| s == "inf" || s == "-inf" || s == "nan";
            if num(a) && num(b) {
                agr.check(|| path.to_string(), f(rust), f(occt));
                Ok(())
            } else if a == b {
                Ok(())
            } else {
                Err(format!("{path}: {a:?} vs {b:?}"))
            }
        }
        (a, b) if a == b => Ok(()),
        _ => Err(format!("{path}: {} vs {}", short(rust), short(occt))),
    }
}

fn short(v: &Value) -> String {
    let s = v.to_string();
    if s.len() > 400 {
        format!("{}...", &s[..400])
    } else {
        s
    }
}

/// Reads golden input numbers.
pub fn nums(v: &Value) -> Vec<f64> {
    v.as_array().expect("in").iter().map(f).collect()
}

pub fn ax2(v: &[f64]) -> Ax2 {
    Ax2::new(
        Pnt::new(v[0], v[1], v[2]),
        Dir::new(v[3], v[4], v[5]).unwrap(),
        Dir::new(v[6], v[7], v[8]).unwrap(),
    )
    .unwrap()
}

/// Totals over a golden file.
#[derive(Default)]
pub struct Tally {
    pub cases: usize,
    pub shapes: usize,
    pub errors_agreed: usize,
    pub brep_read: usize,
    pub agr: Agreement,
    pub failures: Vec<String>,
}

impl Tally {
    /// Checks one case: `made` is the port's result for the case's inputs.
    pub fn check(&mut self, case: &Value, made: Result<Shape, String>) {
        self.cases += 1;
        let name = format!("{} {}", case["kind"].as_str().unwrap_or("?"), case["in"]);
        match (made, case.get("err")) {
            (Err(_), Some(_)) => self.errors_agreed += 1,
            (Err(e), None) => self.failures.push(format!("{name}: port failed ({e}), OCCT built it")),
            (Ok(_), Some(_)) => self.failures.push(format!("{name}: OCCT threw, the port built it")),
            (Ok(s), None) => {
                self.shapes += 1;
                if let Err(e) = compare(&fp(&s), &case["fp"], "fp", &mut self.agr) {
                    self.failures.push(format!("{name}: {e}"));
                }
            }
        }
        if let (Some(text), Some(fpr)) = (case.get("brep").and_then(|t| t.as_str()), case.get("fpr")) {
            match occt_topo::brep_tools::read(text) {
                Ok(r) => {
                    self.brep_read += 1;
                    if let Err(e) = compare(&fp(&r.shape), fpr, "fpr", &mut self.agr) {
                        self.failures.push(format!("{name} (brep read back): {e}"));
                    }
                }
                Err(e) => self.failures.push(format!("{name}: occt-topo cannot read the .brep: {e}")),
            }
        }
    }
    pub fn finish(&self, what: &str) {
        println!(
            "{what}: {} cases, {} shapes compared, {} OCCT errors reproduced, {} .brep texts read back; {} numbers, {} bit-identical, max {} ulps",
            self.cases, self.shapes, self.errors_agreed, self.brep_read, self.agr.compared, self.agr.exact, self.agr.max_ulps
        );
        let show: usize = std::env::var("PRIM_SHOW").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
        for f in self.failures.iter().take(show) {
            println!("FAIL {}", if f.len() > 700 { &f[..700] } else { f });
        }
        assert!(self.failures.is_empty(), "{} failing cases", self.failures.len());
        assert_eq!(self.agr.max_ulps, 0, "worst: {}", self.agr.worst);
    }
}
