//! Shared helpers for the occt-topo golden tests: datums rebuilt from the oracle's specs, ids for TShapes and
//! datums (assigned in first-seen order on both sides), and shape/location descriptions in the oracle's format.
#![allow(dead_code)]

use occt_gp::{Ax1, Dir, Pnt, Trsf, Vec3};
use occt_testkit::{f, Agreement};
use occt_topo::{Datum3D, Location, Shape};
use serde_json::Value;
use std::collections::HashMap;
use std::sync::Arc;

/// topo_common.hxx DatumSpec::make.
pub fn datum_trsf(v: &Value) -> Trsf {
    let a: Vec<f64> = v.as_array().unwrap().iter().map(f).collect();
    let mut r = Trsf::new();
    r.set_rotation(&Ax1::new(Pnt::new(a[0], a[1], a[2]), Dir::new(a[3], a[4], a[5]).unwrap()), a[6]);
    let mut t = Trsf::new();
    t.set_translation(&Vec3::new(a[7], a[8], a[9]));
    let mut x = t.multiplied(&r);
    if a[10] != 0.0 {
        let mut sc = Trsf::new();
        sc.set_scale(&Pnt::new(0., 0., 0.), a[10]).unwrap();
        x = x.multiplied(&sc);
    }
    x
}

/// The 15 numbers the oracle prints for a gp_Trsf: HVectorialPart (row major), TranslationPart, ScaleFactor, Form.
pub fn trsf_values(t: &Trsf) -> Vec<f64> {
    let m = t.h_vectorial_part();
    let p = t.translation_part();
    let mut v = Vec::with_capacity(14);
    for r in 0..3 {
        for c in 0..3 {
            v.push(m.m[r][c]);
        }
    }
    v.extend([p.x, p.y, p.z, t.scale_factor(), t.form() as i32 as f64]);
    v
}

pub fn check_trsf(ag: &mut Agreement, what: &str, t: &Trsf, golden: &Value) {
    let g: Vec<f64> = golden.as_array().unwrap().iter().map(f).collect();
    ag.check_all(what, &trsf_values(t), &g);
}

/// Ids by pointer, in first-seen order (like Ids in topo_common.hxx).
#[derive(Default)]
pub struct Ids {
    pub tshape: HashMap<usize, i64>,
    pub datum: HashMap<usize, i64>,
}

impl Ids {
    pub fn tid(&mut self, s: &Shape) -> i64 {
        if s.is_null() {
            return -1;
        }
        let n = self.tshape.len() as i64;
        *self.tshape.entry(s.tshape_addr()).or_insert(n)
    }
    pub fn add_datum(&mut self, d: &Arc<Datum3D>) -> i64 {
        let n = self.datum.len() as i64;
        *self.datum.entry(Arc::as_ptr(d) as usize).or_insert(n)
    }
    pub fn did(&self, d: &Arc<Datum3D>) -> i64 {
        *self.datum.get(&(Arc::as_ptr(d) as usize)).expect("unknown datum")
    }
    pub fn loc(&self, l: &Location) -> Value {
        Value::Array(l.items().map(|(d, p)| serde_json::json!([self.did(d), p])).collect())
    }
    pub fn shape(&mut self, s: &Shape) -> Value {
        let t = self.tid(s);
        serde_json::json!([t, s.orientation() as i32, self.loc(s.location())])
    }
}

/// A location from the oracle's item list (head = rightmost factor), rebuilt as a product of powered datums.
pub fn loc_from_items(items: &Value, datums: &[Arc<Datum3D>]) -> Location {
    let mut l = Location::default();
    for it in items.as_array().unwrap().iter().rev() {
        let d = &datums[it[0].as_u64().unwrap() as usize];
        let p = it[1].as_i64().unwrap() as i32;
        l = l.multiplied(&Location::from_datum(d).powered(p));
    }
    l
}

/// topo_common.hxx flags(): Free 1, Modified 2, Checked 4, Orientable 8, Closed 16, Infinite 32, Convex 64, Locked 128.
pub fn flags(s: &Shape) -> u64 {
    (s.free() as u64)
        | (s.modified() as u64) << 1
        | (s.checked() as u64) << 2
        | (s.orientable() as u64) << 3
        | (s.closed() as u64) << 4
        | (s.infinite() as u64) << 5
        | (s.convex() as u64) << 6
        | (s.locked() as u64) << 7
}

pub fn u(v: &Value) -> usize {
    v.as_u64().unwrap() as usize
}
