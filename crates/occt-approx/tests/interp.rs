//! GeomAPI_Interpolate / Geom2dAPI_Interpolate against goldens/approx_interp.json (oracle/approx_interp.cpp).

use occt_approx::Interpolator;
use occt_geom::geom2d::{BSplineCurve2d, GeomCurve2d};
use occt_geom::{BSplineCurve, GeomCurve};
use occt_gp::{Pnt, Pnt2d};
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;

fn ints(v: &Value) -> Vec<i32> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i32).collect()
}

fn chunk<const D: usize>(v: &[f64]) -> Vec<[f64; D]> {
    v.chunks(D).map(|c| c.try_into().unwrap()).collect()
}

/// Runs one case; Err(stage) like the oracle's "e".
type Fit = (i32, bool, Vec<f64>, Vec<f64>, Vec<i32>);

fn run<const D: usize>(c: &Value) -> Result<Option<Fit>, i64> {
    let pts = chunk::<D>(&fs(&c["pts"]));
    let per = c["per"].as_i64().unwrap() != 0;
    let tol = f(&c["tol"]);
    let mut it = match c.get("par") {
        Some(p) => Interpolator::<D>::with_parameters(&pts, &fs(p), per, tol),
        None => Interpolator::<D>::new(&pts, per, tol),
    }
    .map_err(|_| 1)?;
    let sc = c["sc"].as_i64().unwrap() != 0;
    let tan = chunk::<D>(&fs(&c["tan"]));
    match c["load"].as_i64().unwrap() {
        1 => it.load_ends(tan[0], tan[1], sc).map_err(|_| 2)?,
        2 => {
            let fl: Vec<bool> = ints(&c["fl"]).iter().map(|&x| x != 0).collect();
            it.load(&tan, &fl, sc).map_err(|_| 2)?
        }
        _ => {}
    }
    it.perform().map_err(|_| 3)?;
    let Some(r) = it.result() else { return Ok(None) };
    // Build the Geom curve as OCCT's Curve() returns it (stage 4 throws never happen: Perform checked it).
    let (poles, knots, mults, deg, cper) = if D == 3 {
        let c = BSplineCurve::new(r.poles.iter().map(|p| Pnt::new(p[0], p[1], p[2])).collect(), r.knots.clone(), r.mults.clone(), r.degree, r.periodic).map_err(|_| 4)?;
        (c.poles().iter().flat_map(|p| [p.x(), p.y(), p.z()]).collect(), c.knots().to_vec(), c.multiplicities().to_vec(), c.degree(), c.is_periodic())
    } else {
        let c = BSplineCurve2d::new(r.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(), r.knots.clone(), r.mults.clone(), r.degree, r.periodic).map_err(|_| 4)?;
        (c.poles().iter().flat_map(|p| [p.x(), p.y()]).collect(), c.knots().to_vec(), c.multiplicities().to_vec(), c.degree(), c.is_periodic())
    };
    Ok(Some((deg, cper, poles, knots, mults)))
}

#[test]
fn interpolate() {
    let mut agr = [Agreement::default(), Agreement::default()];
    let (mut errs, mut ub, mut done) = (0, 0, 0);
    for c in golden("approx_interp") {
        if c.get("ub").is_some() {
            ub += 1;
            continue;
        }
        let d = c["d"].as_i64().unwrap();
        let r = if d == 3 { run::<3>(&c) } else { run::<2>(&c) };
        match (r, c.get("e")) {
            (Err(s), Some(e)) => {
                assert_eq!(s, e.as_i64().unwrap(), "error stage: {c}");
                errs += 1;
            }
            (Ok(_), Some(_)) | (Err(_), None) => panic!("error disagreement ({:?}): {c}", c.get("e")),
            (Ok(None), None) => assert_eq!(c["done"].as_i64(), Some(0), "{c}"),
            (Ok(Some((deg, cper, poles, knots, mults))), None) => {
                done += 1;
                assert_eq!(c["done"].as_i64(), Some(1));
                assert_eq!(deg as i64, c["deg"].as_i64().unwrap(), "{c}");
                assert_eq!(cper as i64, c["cper"].as_i64().unwrap());
                assert_eq!(mults, ints(&c["mults"]), "{c}");
                let a = &mut agr[(d - 2) as usize];
                a.check_all("poles", &poles, &fs(&c["poles"]));
                a.check_all("knots", &knots, &fs(&c["knots"]));
            }
        }
    }
    eprintln!("interpolate: {done} curves, {errs} errors agreed, {ub} OCCT-UB cases skipped");
    agr[0].assert_within("Geom2dAPI_Interpolate", 0);
    agr[1].assert_within("GeomAPI_Interpolate", 0);
}
