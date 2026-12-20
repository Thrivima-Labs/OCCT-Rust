#![allow(dead_code)]
use occt_testkit::fs;
use serde_json::Value;

pub struct C {
    pub deg: i32,
    pub periodic: bool,
    pub knots: Vec<f64>,
    pub mults: Vec<i32>,
    pub p3: Vec<[f64; 3]>,
    pub p2: Vec<[f64; 2]>,
    pub p1: Vec<f64>,
    pub w: Option<Vec<f64>>,
}

pub fn curve(c: &Value) -> C {
    let poles = fs(&c["poles"]);
    let p3: Vec<[f64; 3]> = poles.chunks(3).map(|p| [p[0], p[1], p[2]]).collect();
    C {
        deg: c["deg"].as_i64().unwrap() as i32,
        periodic: c["periodic"].as_bool().unwrap(),
        knots: fs(&c["knots"]),
        mults: c["mults"].as_array().unwrap().iter().map(|m| m.as_i64().unwrap() as i32).collect(),
        p2: p3.iter().map(|p| [p[0], p[1]]).collect(),
        p1: p3.iter().map(|p| p[0]).collect(),
        p3,
        w: c.get("weights").map(fs),
    }
}

pub fn push<const D: usize>(o: &mut Vec<f64>, a: [f64; D]) {
    o.extend_from_slice(&a);
}

pub fn ints(v: &Value) -> Vec<i32> {
    v.as_array().unwrap().iter().map(|m| m.as_i64().unwrap() as i32).collect()
}
