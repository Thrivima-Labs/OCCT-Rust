//! Shared by the occt-extrema2 tests: the record format of oracle/extrema2_common.hxx (ba::Rec), compared value by
//! value; mismatching records are counted and the first ones printed, so one run reports every failure kind.
#![allow(dead_code)]

pub mod count3d;
pub mod curves;
pub mod curves2d;

pub use occt_testkit::{fs, golden, Agreement};
use occt_extrema2::Result;
use serde_json::Value;

#[derive(Default)]
pub struct Rec {
    pub v: Vec<f64>,
    pub x: Vec<i64>,
    pub id: i64,
    /// A query hit a branch the port does not have (Error::NotImplemented): the record is skipped.
    pub ni: bool,
}

impl Rec {
    pub fn q(&mut self, f: impl FnOnce(&mut Vec<f64>) -> Result<()>) {
        let me = self.id;
        self.id += 1;
        let mut tmp = Vec::new();
        match f(&mut tmp) {
            Ok(()) => self.v.extend(tmp),
            Err(e) => {
                if matches!(e, occt_extrema2::Error::NotImplemented(_)) {
                    self.ni = true;
                }
                if std::env::var_os("E2_DEBUG").is_some() {
                    eprintln!("query {me}: {e:?}");
                }
                self.x.push(me)
            }
        }
    }
}

/// Totals over a test: records, values, failing queries agreed, records that disagree.
#[derive(Default)]
pub struct Tally {
    pub t: Agreement,
    pub recs: u64,
    pub errors: u64,
    pub bad: u64,
    pub printed: u64,
}

impl Tally {
    pub fn check(&mut self, r: &Rec, what: &str, g: &Value) {
        self.recs += 1;
        let gx: Vec<i64> = g["x"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect();
        let gv = fs(&g["v"]);
        let structural = r.x == gx && r.v.len() == gv.len();
        let identical = structural && r.v.iter().zip(&gv).all(|(a, b)| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()));
        if !identical && self.printed < 25 {
            self.printed += 1;
            eprintln!("MISMATCH {what}: x rust {:?} occt {:?}; {} vs {} values", r.x, gx, r.v.len(), gv.len());
            let n = r.v.len().min(gv.len());
            if let Some(i) = (0..n).find(|&i| r.v[i].to_bits() != gv[i].to_bits()) {
                let lo = i.saturating_sub(3);
                eprintln!("  first diff at {i}: rust {:?}\n  occt {:?}", &r.v[lo..(i + 6).min(r.v.len())], &gv[lo..(i + 6).min(gv.len())]);
            }
        }
        if !structural {
            self.bad += 1;
            return;
        }
        self.errors += gx.len() as u64;
        self.t.check_all(what, &r.v, &gv);
    }
    pub fn finish(&self, name: &str) {
        eprintln!("{name}: {} records, {} bad, {} OCCT throws agreed", self.recs, self.bad, self.errors);
        assert_eq!(self.bad, 0, "{name}: {} records disagree", self.bad);
        self.t.assert_within(name, 0);
    }
}

pub fn ints(v: &Value) -> Vec<i64> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect()
}
