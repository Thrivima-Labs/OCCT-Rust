//! IntPatch_TheSearchInside (IntStart_SearchInside) with IntPatch_TheSurfFunction (IntImp_ZerImpFunc) against
//! goldens/intss_tools_inside.json (oracle/intss_tools_inside.cpp).
mod intss_tools_common;
use intss_tools_common::*;
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::intpatch::surf_function::SurfFunction;
use occt_intss::intstart::search_inside::SearchInside;

fn points(t: &mut Vec<f64>, si: &SearchInside) -> occt_intss::Result<()> {
    put!(t, si.is_done() as i32 as f64, si.nb_points()? as f64);
    for p in si.points() {
        put!(t, *p.value(), p.u_parameter(), p.v_parameter(), *p.direction(), *p.direction_2d());
    }
    Ok(())
}

#[test]
fn search_inside() {
    let mut agr = Agreement::default();
    let (mut n, mut fails, mut pts) = (0, 0, 0);
    for c in golden("intss_tools_inside") {
        n += 1;
        let b = fs(&c["b"]);
        let a = surface(c["brep"].as_str().unwrap(), &b);
        let q = &c["q"];
        let quad = quadric(q["k"].as_i64().unwrap(), &fs(&q["a"]), &fs(&q["r"]));
        let tol = fs(&c["tol"]);
        let mut rec = Rec::default();
        rec.q(|t| {
            let mut tt = TopolTool::new(&a)?;
            let mut f = SurfFunction::with_surface(&a, &quad);
            f.set_tolerance(tol[0]);
            let mut si = SearchInside::new();
            si.perform(&mut f, &a, &mut tt, tol[0])?;
            pts += si.nb_points()?;
            points(t, &si)
        });
        rec.q(|t| {
            let mut f = SurfFunction::new(&quad);
            f.set_tolerance(tol[0]);
            let mut si = SearchInside::new();
            si.perform_from(&mut f, &a, tol[1], tol[2])?;
            points(t, &si)
        });
        fails += rec.check(&c, &mut agr, &format!("inside {} q{}", c["name"], q["k"]));
    }
    eprintln!("search_inside: {n} cases, {pts} interior points, {fails} failing queries agreed");
    agr.assert_within("search_inside", 0);
}
