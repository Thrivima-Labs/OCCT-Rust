//! IntPatch_TheSOnBounds (IntStart_SearchOnBoundaries) against goldens/intss_tools_sob.json
//! (oracle/intss_tools_sob.cpp).
mod intss_tools_common;
use intss_tools_common::*;
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::intpatch::arc_function::ArcFunction;
use occt_intss::intstart::search_on_boundaries::{PathPoint, SearchOnBoundaries};

fn path_point(t: &mut Vec<f64>, p: &PathPoint, tt: &TopolTool) -> occt_intss::Result<()> {
    let ai = tt.arc_index(p.arc()).map(|i| i as f64).unwrap_or(-1.0);
    put!(t, *p.value(), p.tolerance(), p.is_new() as i32 as f64, ai, p.parameter());
    if !p.is_new() {
        put!(t, p.vertex()?.value());
    }
    Ok(())
}

#[test]
fn search_on_boundaries() {
    let mut agr = Agreement::default();
    let (mut n, mut fails, mut pts, mut segs, mut errs) = (0, 0, 0, 0, 0);
    let mut first_err = None;
    let only: Option<usize> = std::env::var("SOB_CASE").ok().and_then(|v| v.parse().ok());
    for (ci, c) in golden("intss_tools_sob").into_iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        if std::env::var("SOB_TRACE").is_ok() {
            eprintln!("case {ci} {} q{}", c["name"], c["q"]["k"]);
        }
        n += 1;
        let b = fs(&c["b"]);
        let a = surface(c["brep"].as_str().unwrap(), &b);
        let q = &c["q"];
        let quad = quadric(q["k"].as_i64().unwrap(), &fs(&q["a"]), &fs(&q["r"]));
        let tol = fs(&c["tol"]);
        let mut rec = Rec::default();
        rec.q(|t| {
            let mut tt = TopolTool::new(&a)?;
            let mut f = ArcFunction::new();
            f.set_quadric(&quad);
            f.set_surface(&a);
            let mut sob = SearchOnBoundaries::new();
            let r = sob.perform(&mut f, &mut tt, tol[0], tol[1], false);
            if let Err(e) = r {
                errs += 1;
                first_err.get_or_insert(format!("{} {:?}", c["name"], e));
                return Err(e);
            }
            put!(t, sob.is_done() as i32 as f64);
            put!(t, sob.all_arc_solution()? as i32 as f64, sob.nb_points() as f64, sob.nb_segments() as f64);
            pts += sob.nb_points();
            segs += sob.nb_segments();
            for p in sob.points() {
                path_point(t, p, &tt)?;
            }
            for s in sob.segments() {
                let ai = tt.arc_index(s.curve()).map(|i| i as f64).unwrap_or(-1.0);
                put!(t, ai, s.has_first_point() as i32 as f64, s.has_last_point() as i32 as f64);
                if let Some(p) = &s.first {
                    path_point(t, p, &tt)?;
                }
                if let Some(p) = &s.last {
                    path_point(t, p, &tt)?;
                }
            }
            Ok(())
        });
        fails += rec.check(&c, &mut agr, &format!("sob {} q{}", c["name"], q["k"]));
    }
    eprintln!("search_on_boundaries: {n} cases, {pts} points, {segs} segments, {fails} failing cases agreed, {errs} Rust errors {first_err:?}");
    agr.assert_within("search_on_boundaries", 0);
}
