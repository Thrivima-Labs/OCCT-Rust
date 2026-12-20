//! Geom2dAPI_InterCurveCurve / Geom2dInt_GInter against goldens/int2d_ginter.json (oracle/int2d_ginter.cpp) and
//! goldens/int2d_polypoly.json (oracle/int2d_polypoly.cpp, freeform pairs through IntCurve_IntPolyPolyGen).
mod common;
use common::*;
use occt_int2d::InterCurveCurve;
use occt_testkit::golden;

#[test]
fn ginter() {
    run("int2d_ginter");
}

#[test]
fn polypoly() {
    run("int2d_polypoly");
}

fn run(name: &str) {
    let mut chk = Check::default();
    for (n, case) in golden(name).iter().enumerate() {
        let c1 = geom2d_curve(&case["c1"]);
        let c2 = geom2d_curve(&case["c2"]);
        let tol = num(&case["t"]);
        let r = InterCurveCurve::new(&c1, &c2, tol);
        let id = format!("case {n} k{}-{}", case["c1"][0], case["c2"][0]);
        chk.compare(&id, case, r.as_ref().map(|i| &**i.intersector()).map_err(|e| e.to_string()));
    }
    chk.finish(name, 0);
}

/// INT2D_CASE=n prints one case (debugging aid).
#[test]
fn ginter_one() {
    let Ok(n) = std::env::var("INT2D_CASE") else { return };
    let n: usize = n.parse().unwrap();
    let name = std::env::var("INT2D_GOLDEN").unwrap_or_else(|_| "int2d_ginter".into());
    let case = &golden(&name)[n];
    let c1 = geom2d_curve(&case["c1"]);
    let c2 = geom2d_curve(&case["c2"]);
    let r = InterCurveCurve::new(&c1, &c2, num(&case["t"]));
    eprintln!("occt: {case}");
    match r {
        Ok(i) => {
            let g = i.intersector();
            eprintln!("rust done {}", g.is_done());
            for p in g.points() {
                eprintln!("  p {:?}", point(p));
            }
            for s in g.segments() {
                eprintln!("  s {s:?}");
            }
        }
        Err(e) => eprintln!("rust err {e}"),
    }
}
