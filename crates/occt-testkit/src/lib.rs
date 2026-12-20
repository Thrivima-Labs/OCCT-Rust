//! Differential testing against OCCT 8.0.2: load a golden written by an `oracle/` program and compare floats.
//!
//! A golden is `{"oracle": name, "occt": "8.0.2", "cases": [...]}`; doubles are printed with `%.17g`, so parsing
//! one gives back the exact bits OCCT computed. Non-finite values are the strings `"inf"`, `"-inf"`, `"nan"`.

use serde_json::Value;
use std::path::PathBuf;

/// The repository root (where `goldens/` lives).
pub fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The cases of `goldens/<name>.json`. Panics with how to make it when it is missing.
pub fn golden(name: &str) -> Vec<Value> {
    let p = root().join("goldens").join(format!("{name}.json"));
    let text = std::fs::read_to_string(&p).unwrap_or_else(|e| {
        panic!("{}: {e}. Make it: make -C oracle && oracle/bin/{name} > goldens/{name}.json", p.display())
    });
    let v: Value = serde_json::from_str(&text).expect("golden JSON");
    v["cases"].as_array().expect("cases").clone()
}

/// A double from a golden value.
pub fn f(v: &Value) -> f64 {
    match v {
        Value::Number(n) => n.as_f64().unwrap(),
        Value::String(s) if s == "inf" => f64::INFINITY,
        Value::String(s) if s == "-inf" => f64::NEG_INFINITY,
        Value::String(s) if s == "nan" => f64::NAN,
        _ => panic!("not a number: {v}"),
    }
}

/// A list of doubles.
pub fn fs(v: &Value) -> Vec<f64> {
    v.as_array().expect("array").iter().map(f).collect()
}

/// A fixed-size array of doubles.
pub fn fa<const N: usize>(v: &Value) -> [f64; N] {
    let x = fs(v);
    x.try_into().unwrap_or_else(|x: Vec<f64>| panic!("expected {N} numbers, got {}", x.len()))
}

/// Distance in units in the last place: 0 means bit-identical (+0 and -0 count as equal; NaN equals NaN).
pub fn ulps(a: f64, b: f64) -> u64 {
    if a == b || (a.is_nan() && b.is_nan()) {
        return 0;
    }
    if a.is_nan() || b.is_nan() || a.is_infinite() || b.is_infinite() {
        return u64::MAX;
    }
    let key = |x: f64| {
        let i = x.to_bits() as i64;
        if i < 0 { i64::MIN - i } else { i }
    };
    key(a).abs_diff(key(b))
}

/// Tracks the worst disagreement over a run of comparisons, so a test can report it and assert a budget.
#[derive(Default, Debug)]
pub struct Agreement {
    pub compared: u64,
    pub exact: u64,
    pub max_ulps: u64,
    pub max_abs: f64,
    pub worst: String,
}

impl Agreement {
    pub fn check(&mut self, what: impl FnOnce() -> String, rust: f64, occt: f64) {
        self.compared += 1;
        let u = ulps(rust, occt);
        if u == 0 {
            self.exact += 1;
        }
        let abs = (rust - occt).abs();
        if u > self.max_ulps {
            self.max_ulps = u;
            self.max_abs = abs;
            self.worst = format!("{}: rust {rust:e} occt {occt:e}", what());
        }
    }
    pub fn check_all(&mut self, what: &str, rust: &[f64], occt: &[f64]) {
        assert_eq!(rust.len(), occt.len(), "{what}: length");
        for (i, (r, o)) in rust.iter().zip(occt).enumerate() {
            self.check(|| format!("{what}[{i}]"), *r, *o);
        }
    }
    /// Prints the summary (visible with --nocapture) and fails when the worst case is over `max_ulps`.
    pub fn assert_within(&self, name: &str, max_ulps: u64) {
        eprintln!(
            "{name}: {} compared, {} bit-identical ({:.2}%), worst {} ulps ({:e} abs) {}",
            self.compared,
            self.exact,
            100.0 * self.exact as f64 / self.compared.max(1) as f64,
            self.max_ulps,
            self.max_abs,
            self.worst
        );
        assert!(self.compared > 0, "{name}: nothing compared");
        assert!(self.max_ulps <= max_ulps, "{name}: worst {} ulps > {max_ulps}: {}", self.max_ulps, self.worst);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ulps_counts_representable_steps() {
        assert_eq!(ulps(1.0, 1.0), 0);
        assert_eq!(ulps(0.0, -0.0), 0);
        assert_eq!(ulps(1.0, f64::from_bits(1.0f64.to_bits() + 1)), 1);
        assert_eq!(ulps(-1e-300, 1e-300), 2 * 1e-300f64.to_bits());
    }
}
