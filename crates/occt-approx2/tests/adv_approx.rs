//! AdvApprox_ApproxAFunction against goldens/approx2_adv.json (oracle/approx2_adv.cpp): results, and the number
//! of evaluator calls (the iteration count of the cutting loop and of each SimpleApprox).
mod common;
use common::*;
use occt_approx2::adv_approx::{ApproxAFunction, Cutting, DichoCutting, EvaluatorFunction, PrefAndRec, PrefCutting};
use occt_geom::Shape;
use serde_json::Value;

/// ax2::Fn, the same arithmetic.
#[derive(Clone)]
struct Fn {
    kind: i32,
    p: [f64; 5],
}

impl Fn {
    fn eval(&self, t: f64, order: i32) -> Option<f64> {
        let [a, b, c, d, e] = self.p;
        Some(match self.kind {
            0 => match order {
                0 => ((d * t + c) * t + b) * t + a,
                1 => (3.0 * d * t + 2.0 * c) * t + b,
                _ => 6.0 * d * t + 2.0 * c,
            },
            1 => {
                let x = b * t + c;
                match order {
                    0 => a * occt_libm::sin(x),
                    1 => a * b * occt_libm::cos(x),
                    _ => -a * b * b * occt_libm::sin(x),
                }
            }
            2 => {
                let u = t - c;
                let q = 1.0 + b * u * u;
                match order {
                    0 => a / q,
                    1 => -2.0 * a * b * u / (q * q),
                    _ => a * (6.0 * b * b * u * u - 2.0 * b) / (q * q * q),
                }
            }
            3 => {
                let x = (b * t).exp();
                match order {
                    0 => a * x,
                    1 => a * b * x,
                    _ => a * b * b * x,
                }
            }
            4 => {
                let u = t - c;
                let s = if u < 0. { -1.0 } else { 1.0 };
                let w = u.abs();
                match order {
                    0 => a * w.powf(d),
                    1 => a * d * s * w.powf(d - 1.0),
                    _ => a * d * (d - 1.0) * w.powf(d - 2.0),
                }
            }
            5 => {
                let x = t - c + b;
                let r = x.sqrt();
                match order {
                    0 => a * r,
                    1 => a * 0.5 / r,
                    _ => -a * 0.25 / (r * x),
                }
            }
            6 => {
                if t > c {
                    return None;
                }
                match order {
                    0 => b * t + a,
                    1 => b,
                    _ => 0.0,
                }
            }
            _ => {
                let th = occt_libm::tanh(b * (t - c));
                match order {
                    0 => a * th + e * t,
                    1 => a * b * (1.0 - th * th) + e,
                    _ => -2.0 * a * b * b * th * (1.0 - th * th),
                }
            }
        })
    }
}

struct FnEval {
    fns: Vec<Fn>,
    calls: u64,
}

impl EvaluatorFunction for FnEval {
    fn evaluate(&mut self, dimension: i32, _se: [f64; 2], parameter: f64, deriv: i32, result: &mut [f64]) -> occt_approx2::Result<i32> {
        self.calls += 1;
        for (r, f) in result.iter_mut().zip(&self.fns).take(dimension as usize) {
            match f.eval(parameter, deriv) {
                Some(v) => *r = v,
                None => return Ok(1),
            }
        }
        Ok(0)
    }
}

fn fns(v: &Value) -> Vec<Fn> {
    fs(v).chunks(6).map(|c| Fn { kind: c[0] as i32, p: [c[1], c[2], c[3], c[4], c[5]] }).collect()
}

#[test]
fn approx_a_function_matches_occt() {
    let cases = golden("approx2_adv");
    let mut ag = Agreement::default();
    let mut fails = Vec::new();
    let (mut flags, mut thrown, mut calls_eq, mut knots_total) = (0, 0, 0, 0usize);
    let conts = [Shape::C0, Shape::C1, Shape::C2, Shape::C3, Shape::G1];
    for (ci, c) in cases.iter().enumerate() {
        let n = ints(&c["n"]);
        let fl = fs(&c["fl"]);
        let prm = ints(&c["prm"]);
        let (cuts, rec) = (fs(&c["cuts"]), fs(&c["rec"]));
        let mut ev = FnEval { fns: fns(&c["fn"]), calls: 0 };
        let what = format!("case {ci}");
        let tool: Result<Box<dyn Cutting>, _> = match prm[3] {
            0 | 1 => Ok(Box::new(DichoCutting) as Box<dyn Cutting>),
            2 => Ok(Box::new(PrefCutting::new(&cuts)) as Box<dyn Cutting>),
            _ => PrefAndRec::new(&rec, &cuts, f(&c["w"])).map(|t| Box::new(t) as Box<dyn Cutting>),
        };
        let res = tool.and_then(|t| {
            ApproxAFunction::with_cutting(
                n[0],
                n[1],
                n[2],
                &fs(&c["t1"]),
                &fs(&c["t2"]),
                &fs(&c["t3"]),
                fl[0],
                fl[1],
                conts[prm[0] as usize],
                prm[1],
                prm[2],
                &mut ev,
                t.as_ref(),
            )
        });
        let a = match res {
            Err(e) => {
                if c.get("x").is_some() {
                    thrown += 1;
                    if ev.calls != int(&c["calls"]) as u64 {
                        fails.push(format!("{what}: calls before the throw rust {} occt {}", ev.calls, c["calls"]));
                    }
                } else {
                    fails.push(format!("{what}: rust error {e:?}"));
                }
                continue;
            }
            Ok(a) => a,
        };
        if c.get("x").is_some() {
            fails.push(format!("{what}: occt threw"));
            continue;
        }
        if ev.calls == int(&c["calls"]) as u64 {
            calls_eq += 1;
        } else {
            fails.push(format!("{what}: evaluator calls rust {} occt {}", ev.calls, c["calls"]));
        }
        if a.is_done() != (int(&c["done"]) != 0) || a.has_result() != (int(&c["hr"]) != 0) {
            fails.push(format!("{what}: done/hr rust {} {} occt {} {}", a.is_done(), a.has_result(), c["done"], c["hr"]));
            continue;
        }
        flags += 1;
        if !a.has_result() {
            continue;
        }
        if a.degree() as i64 != int(&c["deg"]) || a.multiplicities() != ints(&c["m"]).as_slice() {
            fails.push(format!("{what}: degree/mults rust {} {:?} occt {} {}", a.degree(), a.multiplicities(), c["deg"], c["m"]));
            continue;
        }
        knots_total += a.knots().len();
        ag.check_all(&format!("{what}.k"), a.knots(), &fs(&c["k"]));
        let mut p1 = Vec::new();
        for s in 1..=n[0] {
            p1.extend(a.poles1d(s));
        }
        let mut p2 = Vec::new();
        for s in 1..=n[1] {
            p2.extend(a.poles2d(s).iter().flat_map(|p| [p.x(), p.y()]));
        }
        let mut p3 = Vec::new();
        for s in 1..=n[2] {
            p3.extend(a.poles(s).iter().flat_map(|p| [p.x(), p.y(), p.z()]));
        }
        ag.check_all(&format!("{what}.p1"), &p1, &fs(&c["p1"]));
        ag.check_all(&format!("{what}.p2"), &p2, &fs(&c["p2"]));
        ag.check_all(&format!("{what}.p3"), &p3, &fs(&c["p3"]));
        let (mut me, mut ae) = (Vec::new(), Vec::new());
        for d in 1..=3 {
            for s in 1..=n[d as usize - 1] {
                me.push(a.max_error(d, s).unwrap());
                ae.push(a.average_error(d, s).unwrap());
            }
        }
        ag.check_all(&format!("{what}.me"), &me, &fs(&c["me"]));
        ag.check_all(&format!("{what}.ae"), &ae, &fs(&c["ae"]));
    }
    eprintln!(
        "adv_approx: {} cases, flags agreed {flags}, both threw {thrown}, evaluator call counts equal {calls_eq}, {knots_total} knots",
        cases.len()
    );
    for x in fails.iter().take(20) {
        eprintln!("FAIL {x}");
    }
    assert!(fails.is_empty(), "{} failures", fails.len());
    ag.assert_within("adv_approx", 0);
}
