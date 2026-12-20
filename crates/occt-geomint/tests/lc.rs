mod common;

use common::build_surface;
use occt_geom::GeomAdaptorSurface;
use occt_geomint::{line_tool, LineConstructor};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::adaptor::Surface;
use occt_intss::intpatch::intersection::Intersection;
use occt_intss::intpatch::line::IType;
use occt_testkit::{f, fa, golden, Agreement};

#[test]
fn line_constructor_and_tool_match_occt() {
    let mut agr = Agreement::default();
    let mut cases = 0;
    for c in golden("geomint_lc") {
        if c["op"] != "lc" { continue; }
        cases += 1;
        let tag = c["tag"].as_str().unwrap();
        let hs1 = Surface::Geom(GeomAdaptorSurface::new(&build_surface(&c["s1"])).unwrap());
        let hs2 = Surface::Geom(GeomAdaptorSurface::new(&build_surface(&c["s2"])).unwrap());
        let mut d1 = TopolTool::new(&hs1).unwrap();
        let mut d2 = TopolTool::new(&hs2).unwrap();
        let mut inter = Intersection::new();
        inter.set_tolerances(1e-7, 1e-7, 0.001, 0.1);
        inter.perform(&hs1, &mut d1, &hs2, &mut d2, 1e-7, 1e-7, true, false, true).unwrap();
        assert!(inter.is_done(), "lc {tag} inter not done");
        let exp_lines = c["lines"].as_array().unwrap();
        assert_eq!(inter.nb_lines().unwrap() as usize, exp_lines.len(), "lc {tag} nb_lines");

        let mut lc = LineConstructor::new();
        for (i, el) in exp_lines.iter().enumerate() {
            let l = inter.line((i + 1) as i32).unwrap();
            lc.perform(l, &d1, &d2, &hs1, &hs2).unwrap();
            assert_eq!(l.base().arc_type() as i32, el["ty"].as_i64().unwrap() as i32, "lc {tag}[{i}] ty");
            assert_eq!(line_tool::nb_vertex(l), el["nv"].as_i64().unwrap() as i32, "lc {tag}[{i}] nv");
            agr.check(|| format!("lc {tag}[{i}] fp"), line_tool::first_parameter(l).unwrap(), f(&el["fp"]));
            agr.check(|| format!("lc {tag}[{i}] lp"), line_tool::last_parameter(l).unwrap(), f(&el["lp"]));
            assert_eq!(lc.is_done(), el["done"].as_bool().unwrap(), "lc {tag}[{i}] done");
            if lc.is_done() {
                let eparts = el["parts"].as_array().unwrap();
                assert_eq!(lc.nb_parts().unwrap(), eparts.len(), "lc {tag}[{i}] nb_parts");
                for (pi, ep) in eparts.iter().enumerate() {
                    let (wf, wl) = lc.part(pi + 1).unwrap();
                    agr.check_all("part", &[wf, wl], &fa::<2>(ep));
                }
                if l.base().arc_type() == IType::Walking {
                    let (dec, seq) = line_tool::decomposition_of_wline(l.as_wline().unwrap(), &hs1, &hs2, 2e-7, &lc).unwrap();
                    assert_eq!(dec, el["dec"].as_bool().unwrap(), "lc {tag}[{i}] dec");
                    assert_eq!(seq.len(), el["dlen"].as_i64().unwrap() as usize, "lc {tag}[{i}] dlen");
                    let edpts = el["dpts"].as_array().unwrap();
                    for (k, ed) in edpts.iter().enumerate() {
                        assert_eq!(seq[k].nb_pnts(), ed.as_i64().unwrap() as i32, "lc {tag}[{i}] dpts[{k}]");
                    }
                }
            }
        }
    }
    assert!(cases > 0);
    agr.assert_within("line_constructor_and_tool", 0);
}
