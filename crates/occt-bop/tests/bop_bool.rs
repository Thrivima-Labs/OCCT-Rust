//! Differential tests for `occt-bop` (`BOPAlgo_{BOP,Builder,Section,Splitter,CellsBuilder}`,
//! `BRepAlgoAPI_*`, and `History`) against `goldens/bop_bool.json` (OCCT 8.0.2,
//! `SetRunParallel(false)`).

#![allow(clippy::mutable_key_type)]

use occt_bop::{
    Bop, Builder, BuilderAlgo, CellsBuilder, Common, Cut, Fuse, History, Operation, Section,
    SectionApi, ShapeKey, Splitter, SplitterApi,
};
use occt_brepbuilder::make_face::{plane as mk_plane, MakeFace};
use occt_brepbuilder2::modifier::Transform as BRepTransform;
use occt_check::Analyzer;
use occt_gp::{Ax1, Ax2, Dir, Pln, Pnt, Trsf};
use occt_gprop::{linear_properties, surface_properties, volume_properties};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_shapediff::{compare_texts, Options as DiffOptions};
use occt_testkit::golden;
use occt_topo::{Explorer, Shape, ShapeEnum};
use serde_json::Value;
use std::collections::HashSet;

fn mk_box(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> Shape {
    MakeBox::from_corners(&Pnt::new(x0, y0, z0), &Pnt::new(x1, y1, z1))
        .solid()
        .unwrap()
        .into_shape()
}

fn mk_cyl(ox: f64, oy: f64, oz: f64, r: f64, h: f64) -> Shape {
    let ax = Ax2::from_pnt_dir(Pnt::new(ox, oy, oz), Dir::new(0.0, 0.0, 1.0).unwrap());
    MakeOneAxis::cylinder_axes(ax, r, h)
        .solid()
        .unwrap()
        .into_shape()
}

fn mk_sphere(cx: f64, cy: f64, cz: f64, r: f64) -> Shape {
    let ax = Ax2::from_pnt_dir(Pnt::new(cx, cy, cz), Dir::new(0.0, 0.0, 1.0).unwrap());
    MakeOneAxis::sphere_axes(ax, r)
        .solid()
        .unwrap()
        .into_shape()
}

fn mk_cone(ox: f64, oy: f64, oz: f64, r1: f64, r2: f64, h: f64) -> Shape {
    let ax = Ax2::from_pnt_dir(Pnt::new(ox, oy, oz), Dir::new(0.0, 0.0, 1.0).unwrap());
    MakeOneAxis::cone_axes(ax, r1, r2, h)
        .unwrap()
        .solid()
        .unwrap()
        .into_shape()
}

fn mk_rot_cyl() -> Shape {
    let cyl0 = mk_cyl(0.0, 0.0, -3.0, 2.0, 16.0);
    let ax = Ax1::new(Pnt::new(0.0, 0.0, 5.0), Dir::new(0.0, 1.0, 0.0).unwrap());
    let tr = Trsf::rotation(&ax, 0.7);
    BRepTransform::new(&cyl0, &tr, true)
        .unwrap()
        .shape()
        .unwrap()
        .clone()
}

fn count_shapes(s: &Shape, t: ShapeEnum) -> usize {
    if s.is_null() {
        return 0;
    }
    let mut seen: HashSet<ShapeKey> = HashSet::new();
    let mut exp = Explorer::find(s, t);
    while exp.more() {
        seen.insert(ShapeKey(exp.current().clone()));
        exp.next();
    }
    seen.len()
}

#[derive(Default, Debug, PartialEq, Eq)]
struct HistSummary {
    vm: usize,
    vg: usize,
    vd: usize,
    em: usize,
    eg: usize,
    ed: usize,
    fm: usize,
    fg: usize,
    fd: usize,
    sm: usize,
    sg: usize,
    sd: usize,
}

fn summarize_history(inputs: &[Shape], h: Option<&History>) -> HistSummary {
    let mut hs = HistSummary::default();
    let Some(h) = h else {
        return hs;
    };
    let types = [
        ShapeEnum::Vertex,
        ShapeEnum::Edge,
        ShapeEnum::Face,
        ShapeEnum::Solid,
    ];
    for inp in inputs {
        if inp.is_null() {
            continue;
        }
        for (ti, &t) in types.iter().enumerate() {
            let mut seen: HashSet<ShapeKey> = HashSet::new();
            let mut exp = Explorer::find(inp, t);
            while exp.more() {
                let sub = exp.current().clone();
                exp.next();
                if !seen.insert(ShapeKey(sub.clone())) {
                    continue;
                }
                let nm = h.modified(&sub).len();
                let ng = h.generated(&sub).len();
                let nd = usize::from(h.is_removed(&sub));
                match ti {
                    0 => {
                        hs.vm += nm;
                        hs.vg += ng;
                        hs.vd += nd;
                    }
                    1 => {
                        hs.em += nm;
                        hs.eg += ng;
                        hs.ed += nd;
                    }
                    2 => {
                        hs.fm += nm;
                        hs.fg += ng;
                        hs.fd += nd;
                    }
                    3 => {
                        hs.sm += nm;
                        hs.sg += ng;
                        hs.sd += nd;
                    }
                    _ => unreachable!(),
                }
            }
        }
    }
    hs
}

fn find_case<'a>(cases: &'a [Value], name: &str) -> &'a Value {
    cases
        .iter()
        .find(|c| c["name"].as_str() == Some(name))
        .unwrap_or_else(|| panic!("missing golden case: {name}"))
}

fn ulp_diff(a: f64, b: f64) -> u64 {
    if a == b {
        return 0;
    }
    if a.is_nan() && b.is_nan() {
        return 0;
    }
    let ua = a.to_bits() as i64;
    let ub = b.to_bits() as i64;
    let oa = if ua < 0 { i64::MIN - ua } else { ua };
    let ob = if ub < 0 { i64::MIN - ub } else { ub };
    (oa as i128 - ob as i128).unsigned_abs() as u64
}

struct Stats {
    total: usize,
    topo_exact: usize,
    err_exact: usize,
    check_exact: usize,
    check_not_impl: usize,
    hist_exact: usize,
    max_vol_abs: f64,
    max_area_abs: f64,
    max_len_abs: f64,
    max_vol_ulp: u64,
    max_area_ulp: u64,
    shapediff_total: usize,
    shapediff_identical: usize,
    shapediff_equivalent: usize,
    shapediff_different: usize,
    shapediff_max_face_dist: f64,
    failures: Vec<String>,
}

impl Stats {
    fn new() -> Self {
        Self {
            total: 0,
            topo_exact: 0,
            err_exact: 0,
            check_exact: 0,
            check_not_impl: 0,
            hist_exact: 0,
            max_vol_abs: 0.0,
            max_area_abs: 0.0,
            max_len_abs: 0.0,
            max_vol_ulp: 0,
            max_area_ulp: 0,
            shapediff_total: 0,
            shapediff_identical: 0,
            shapediff_equivalent: 0,
            shapediff_different: 0,
            shapediff_max_face_dist: 0.0,
            failures: Vec::new(),
        }
    }
}

fn check_case(
    st: &mut Stats,
    cases: &[Value],
    name: &str,
    has_err: bool,
    res: &Shape,
    inputs: &[Shape],
    hist: Option<&History>,
) {
    st.total += 1;
    let c = find_case(cases, name);
    let exp_err = c["err"].as_bool().unwrap();
    let exp_sol = c["solids"].as_u64().unwrap() as usize;
    let exp_sh = c["shells"].as_u64().unwrap() as usize;
    let exp_f = c["faces"].as_u64().unwrap() as usize;
    let exp_e = c["edges"].as_u64().unwrap() as usize;
    let exp_v = c["verts"].as_u64().unwrap() as usize;
    let exp_valid = c["valid"].as_bool().unwrap();
    let exp_vol = c["vol"].as_f64().unwrap();
    let exp_area = c["area"].as_f64().unwrap();
    let exp_len = c["len"].as_f64().unwrap();
    let eh = &c["hist"];
    let exp_hs = HistSummary {
        vm: eh["vm"].as_u64().unwrap() as usize,
        vg: eh["vg"].as_u64().unwrap() as usize,
        vd: eh["vd"].as_u64().unwrap() as usize,
        em: eh["em"].as_u64().unwrap() as usize,
        eg: eh["eg"].as_u64().unwrap() as usize,
        ed: eh["ed"].as_u64().unwrap() as usize,
        fm: eh["fm"].as_u64().unwrap() as usize,
        fg: eh["fg"].as_u64().unwrap() as usize,
        fd: eh["fd"].as_u64().unwrap() as usize,
        sm: eh["sm"].as_u64().unwrap() as usize,
        sg: eh["sg"].as_u64().unwrap() as usize,
        sd: eh["sd"].as_u64().unwrap() as usize,
    };

    if has_err == exp_err {
        st.err_exact += 1;
    } else {
        st.failures
            .push(format!("{name}: err got={has_err} exp={exp_err}"));
    }

    let got_sol = count_shapes(res, ShapeEnum::Solid);
    let got_sh = count_shapes(res, ShapeEnum::Shell);
    let got_f = count_shapes(res, ShapeEnum::Face);
    let got_e = count_shapes(res, ShapeEnum::Edge);
    let got_v = count_shapes(res, ShapeEnum::Vertex);

    let topo_ok = (got_sol, got_sh, got_f, got_e, got_v)
        == (exp_sol, exp_sh, exp_f, exp_e, exp_v);
    if topo_ok {
        st.topo_exact += 1;
    } else {
        st.failures.push(format!(
            "{name}: topo got=({got_sol},{got_sh},{got_f},{got_e},{got_v}) exp=({exp_sol},{exp_sh},{exp_f},{exp_e},{exp_v})"
        ));
    }

    let mut got_vol = 0.0;
    let mut got_area = 0.0;
    let mut got_len = 0.0;
    let mut got_valid = false;
    let mut check_skipped = false;
    if !res.is_null() {
        if got_sol > 0 {
            got_vol = volume_properties(res, false, false)
                .map(|g| g.mass())
                .unwrap_or(f64::NAN);
        }
        if got_f > 0 {
            got_area = surface_properties(res, false)
                .map(|g| g.mass())
                .unwrap_or(f64::NAN);
        }
        if got_e > 0 {
            got_len = linear_properties(res, false)
                .map(|g| g.mass())
                .unwrap_or(f64::NAN);
        }
        match Analyzer::new(res, true).and_then(|a| a.is_valid_shape()) {
            Ok(v) => got_valid = v,
            Err(e) => {
                let msg = format!("{e:?}");
                if msg.contains("NotImplemented") {
                    check_skipped = true;
                    st.check_not_impl += 1;
                    println!("  check {name}: SKIPPED (upstream occt-check {e})");
                } else {
                    st.failures
                        .push(format!("{name}: check unexpected err={e:?}"));
                }
            }
        }
    }

    if !check_skipped {
        if got_valid == exp_valid {
            st.check_exact += 1;
        } else {
            st.failures
                .push(format!("{name}: valid got={got_valid} exp={exp_valid}"));
        }
    }

    let dv = (got_vol - exp_vol).abs();
    let da = (got_area - exp_area).abs();
    let dl = (got_len - exp_len).abs();
    let uv = ulp_diff(got_vol, exp_vol);
    let ua = ulp_diff(got_area, exp_area);
    st.max_vol_abs = st.max_vol_abs.max(dv);
    st.max_area_abs = st.max_area_abs.max(da);
    st.max_len_abs = st.max_len_abs.max(dl);
    st.max_vol_ulp = st.max_vol_ulp.max(uv);
    st.max_area_ulp = st.max_area_ulp.max(ua);

    if dv > 1e-4 {
        st.failures.push(format!(
            "{name}: vol got={got_vol:.6} exp={exp_vol:.6} diff={dv:.3e}"
        ));
    }
    if da > 1e-4 {
        st.failures.push(format!(
            "{name}: area got={got_area:.6} exp={exp_area:.6} diff={da:.3e}"
        ));
    }

    let got_hs = summarize_history(inputs, hist);
    if got_hs == exp_hs {
        st.hist_exact += 1;
    } else {
        st.failures.push(format!(
            "{name}: hist got={got_hs:?} exp={exp_hs:?}"
        ));
    }

    if let Some(occt_brep) = c.get("brep").and_then(|v| v.as_str()) {
        if !res.is_null() && topo_ok {
            let port_brep = occt_shapediff::brep_write::write(res);
            let opts = DiffOptions::default();
            if let Ok(r) = compare_texts(occt_brep, &port_brep, &opts) {
                st.shapediff_total += 1;
                st.shapediff_max_face_dist =
                    st.shapediff_max_face_dist.max(r.max_face_distance);
                match r.verdict {
                    occt_shapediff::Verdict::Identical => st.shapediff_identical += 1,
                    occt_shapediff::Verdict::Equivalent => st.shapediff_equivalent += 1,
                    occt_shapediff::Verdict::Different => st.shapediff_different += 1,
                }
                println!(
                    "  shapediff {name}: {:?} max_face_dist={:.3e}",
                    r.verdict, r.max_face_distance
                );
            }
        }
    }
}

fn run_all_ops(
    st: &mut Stats,
    cases: &[Value],
    prefix: &str,
    s1: &Shape,
    s2: &Shape,
) {
    for (suffix, op) in [
        ("fuse", Operation::Fuse),
        ("cut", Operation::Cut),
        ("common", Operation::Common),
    ] {
        let mut bop = Bop::new();
        bop.set_run_parallel(false);
        bop.set_operation(op);
        bop.add_argument(s1.clone());
        bop.add_tool(s2.clone());
        bop.perform();
        let err = bop.has_errors();
        let res = bop.shape().clone();
        let hist = bop.history().cloned();
        check_case(
            st,
            cases,
            &format!("{prefix}_{suffix}"),
            err,
            &res,
            &[s1.clone(), s2.clone()],
            hist.as_ref(),
        );
    }

    {
        let mut sec = Section::new();
        sec.set_run_parallel(false);
        sec.add_argument(s1.clone());
        sec.add_argument(s2.clone());
        sec.perform();
        let err = sec.has_errors();
        let res = sec.shape().clone();
        let hist = sec.history().cloned();
        check_case(
            st,
            cases,
            &format!("{prefix}_section"),
            err,
            &res,
            &[s1.clone(), s2.clone()],
            hist.as_ref(),
        );
    }

    {
        let mut sp = Splitter::new();
        sp.set_run_parallel(false);
        sp.add_argument(s1.clone());
        sp.add_tool(s2.clone());
        sp.perform();
        let err = sp.has_errors();
        let res = sp.shape().clone();
        let hist = sp.history().cloned();
        check_case(
            st,
            cases,
            &format!("{prefix}_splitter"),
            err,
            &res,
            &[s1.clone(), s2.clone()],
            hist.as_ref(),
        );
    }
}

#[test]
fn bop_bool_differential() {
    let cases = golden("bop_bool");
    let mut st = Stats::new();

    let b1 = mk_box(0.0, 0.0, 0.0, 10.0, 10.0, 10.0);
    let b2 = mk_box(5.0, 5.0, 5.0, 15.0, 15.0, 15.0);
    run_all_ops(&mut st, &cases, "box_overlap", &b1, &b2);

    let bp2 = mk_box(6.0, 0.0, 0.0, 14.0, 10.0, 10.0);
    run_all_ops(&mut st, &cases, "box_partial", &b1, &bp2);

    let bc2 = mk_box(10.0, 0.0, 0.0, 20.0, 10.0, 10.0);
    run_all_ops(&mut st, &cases, "box_coincident", &b1, &bc2);

    let box_h = mk_box(-5.0, -5.0, 0.0, 5.0, 5.0, 10.0);
    let cyl_h = mk_cyl(0.0, 0.0, -2.0, 2.5, 14.0);
    run_all_ops(&mut st, &cases, "cyl_through_box", &box_h, &cyl_h);

    let cyl_boss = mk_cyl(0.0, 0.0, 10.0, 2.5, 6.0);
    run_all_ops(&mut st, &cases, "cyl_boss_box", &box_h, &cyl_boss);

    let sph = mk_sphere(0.0, 0.0, 0.0, 5.0);
    let cone = mk_cone(0.0, 0.0, -6.0, 4.0, 1.0, 12.0);
    run_all_ops(&mut st, &cases, "sphere_cone", &sph, &cone);

    let sph2 = mk_sphere(5.0, 5.0, 5.0, 6.0);
    run_all_ops(&mut st, &cases, "box_sphere", &b1, &sph2);

    let cyl_rot = mk_rot_cyl();
    for (suffix, op) in [
        ("cut", Operation::Cut),
        ("fuse", Operation::Fuse),
        ("common", Operation::Common),
    ] {
        let mut bop = Bop::new();
        bop.set_run_parallel(false);
        bop.set_operation(op);
        bop.add_argument(box_h.clone());
        bop.add_tool(cyl_rot.clone());
        bop.perform();
        let err = bop.has_errors();
        let res = bop.shape().clone();
        let hist = bop.history().cloned();
        check_case(
            &mut st,
            &cases,
            &format!("rot_cyl_box_{suffix}"),
            err,
            &res,
            &[box_h.clone(), cyl_rot.clone()],
            hist.as_ref(),
        );
    }

    let bd2 = mk_box(20.0, 0.0, 0.0, 25.0, 5.0, 5.0);
    run_all_ops(&mut st, &cases, "disjoint", &b1, &bd2);

    // Three boxes
    let mb1 = mk_box(0.0, 0.0, 0.0, 10.0, 10.0, 10.0);
    let mb2 = mk_box(5.0, 0.0, 0.0, 15.0, 10.0, 10.0);
    let mb3 = mk_box(10.0, 0.0, 0.0, 20.0, 10.0, 10.0);
    {
        let mut bop = Bop::new();
        bop.set_run_parallel(false);
        bop.set_operation(Operation::Fuse);
        bop.set_arguments(vec![mb1.clone(), mb2.clone()]);
        bop.set_tools(vec![mb3.clone()]);
        bop.perform();
        let err = bop.has_errors();
        let res = bop.shape().clone();
        let hist = bop.history().cloned();
        check_case(
            &mut st,
            &cases,
            "three_boxes_fuse",
            err,
            &res,
            &[mb1.clone(), mb2.clone(), mb3.clone()],
            hist.as_ref(),
        );
    }
    {
        let mut bop = Bop::new();
        bop.set_run_parallel(false);
        bop.set_operation(Operation::Cut);
        bop.set_arguments(vec![mb1.clone()]);
        bop.set_tools(vec![mb2.clone(), mb3.clone()]);
        bop.perform();
        let err = bop.has_errors();
        let res = bop.shape().clone();
        let hist = bop.history().cloned();
        check_case(
            &mut st,
            &cases,
            "three_boxes_cut",
            err,
            &res,
            &[mb1.clone(), mb2.clone(), mb3.clone()],
            hist.as_ref(),
        );
    }

    // GF and CellsBuilder
    {
        let mut gf = Builder::new();
        gf.set_run_parallel(false);
        gf.add_argument(b1.clone());
        gf.add_argument(b2.clone());
        gf.perform();
        let err = gf.has_errors();
        let res = gf.shape().clone();
        let hist = gf.history().cloned();
        check_case(
            &mut st,
            &cases,
            "box_box_gf",
            err,
            &res,
            &[b1.clone(), b2.clone()],
            hist.as_ref(),
        );
    }
    {
        let mut cb = CellsBuilder::new();
        cb.set_run_parallel(false);
        cb.add_argument(b1.clone());
        cb.add_argument(b2.clone());
        cb.perform();
        cb.add_to_result(&[b1.clone(), b2.clone()], &[], 1, true);
        let err = cb.has_errors();
        let res = cb.shape().clone();
        let hist = cb.history().cloned();
        check_case(
            &mut st,
            &cases,
            "box_box_cells_common",
            err,
            &res,
            &[b1.clone(), b2.clone()],
            hist.as_ref(),
        );
    }
    {
        let mut cb = CellsBuilder::new();
        cb.set_run_parallel(false);
        cb.add_argument(b1.clone());
        cb.add_argument(b2.clone());
        cb.perform();
        cb.add_to_result(std::slice::from_ref(&b1), std::slice::from_ref(&b2), 0, false);
        let err = cb.has_errors();
        let res = cb.shape().clone();
        let hist = cb.history().cloned();
        check_case(
            &mut st,
            &cases,
            "box_box_cells_cut",
            err,
            &res,
            &[b1.clone(), b2.clone()],
            hist.as_ref(),
        );
    }

    // Error cases
    {
        let mut bop = Bop::new();
        bop.set_run_parallel(false);
        bop.set_operation(Operation::Fuse);
        bop.perform();
        check_case(&mut st, &cases, "err_too_few_args", bop.has_errors(), bop.shape(), &[], None);
    }
    {
        let mut bop = Bop::new();
        bop.set_run_parallel(false);
        bop.set_operation(Operation::Unknown);
        bop.add_argument(b1.clone());
        bop.add_tool(b2.clone());
        bop.perform();
        check_case(&mut st, &cases, "err_unknown_op", bop.has_errors(), bop.shape(), &[], None);
    }
    {
        let mut bop = Bop::new();
        bop.set_run_parallel(false);
        bop.set_operation(Operation::Fuse);
        bop.add_argument(b1.clone());
        bop.add_tool(Shape::default());
        bop.perform();
        check_case(&mut st, &cases, "err_null_input", bop.has_errors(), bop.shape(), &[], None);
    }
    {
        let pln = Pln::from_pnt_dir(Pnt::new(0.0, 0.0, 5.0), Dir::new(0.0, 0.0, 1.0).unwrap());
        let face = MakeFace::surface_bounds(&mk_plane(&pln), 0.0, 10.0, 0.0, 10.0, 1e-7)
            .unwrap()
            .face_result()
            .unwrap()
            .clone()
            .into_shape();
        let mut bop = Bop::new();
        bop.set_run_parallel(false);
        bop.set_operation(Operation::Fuse);
        bop.add_argument(b1.clone());
        bop.add_tool(face);
        bop.perform();
        check_case(&mut st, &cases, "err_bop_not_allowed", bop.has_errors(), bop.shape(), &[], None);
    }

    println!(
        "\nbop_bool summary: total={} err_exact={} topo_exact={} check_exact={} check_not_impl={} hist_exact={} max_vol_abs={:.3e} (ulp={}) max_area_abs={:.3e} (ulp={}) max_len_abs={:.3e}",
        st.total,
        st.err_exact,
        st.topo_exact,
        st.check_exact,
        st.check_not_impl,
        st.hist_exact,
        st.max_vol_abs,
        st.max_vol_ulp,
        st.max_area_abs,
        st.max_area_ulp,
        st.max_len_abs,
    );
    println!(
        "shapediff summary: total={} identical={} equivalent={} different={} max_face_dist={:.3e}",
        st.shapediff_total,
        st.shapediff_identical,
        st.shapediff_equivalent,
        st.shapediff_different,
        st.shapediff_max_face_dist,
    );
    if !st.failures.is_empty() {
        for f in &st.failures {
            println!("FAIL: {f}");
        }
        panic!("{} failures out of {} cases", st.failures.len(), st.total);
    }
}

#[test]
fn brepalgoapi_wrappers_agree() {
    let b1 = mk_box(0.0, 0.0, 0.0, 10.0, 10.0, 10.0);
    let b2 = mk_box(5.0, 5.0, 5.0, 15.0, 15.0, 15.0);
    let inputs = [b1.clone(), b2.clone()];

    // Fuse wrapper
    let mut f = Fuse::empty();
    f.inner_mut().set_run_parallel(false);
    f.inner_mut().set_arguments(vec![b1.clone()]);
    f.inner_mut().set_tools(vec![b2.clone()]);
    f.build();
    assert!(!f.has_errors());
    assert_eq!(count_shapes(f.shape(), ShapeEnum::Face), 12);
    let fv = volume_properties(f.shape(), false, false).unwrap().mass();
    assert!((fv - 1875.0).abs() < 1e-9);
    let fh = f.history().cloned();
    let fhs = summarize_history(&inputs, fh.as_ref());
    let cases = golden("bop_bool");
    let exp = find_case(&cases, "box_overlap_fuse");
    let eh = &exp["hist"];
    assert_eq!(
        (fhs.vm, fhs.vg, fhs.vd, fhs.em, fhs.eg, fhs.ed, fhs.fm, fhs.fg, fhs.fd, fhs.sm, fhs.sg, fhs.sd),
        (
            eh["vm"].as_u64().unwrap() as usize,
            eh["vg"].as_u64().unwrap() as usize,
            eh["vd"].as_u64().unwrap() as usize,
            eh["em"].as_u64().unwrap() as usize,
            eh["eg"].as_u64().unwrap() as usize,
            eh["ed"].as_u64().unwrap() as usize,
            eh["fm"].as_u64().unwrap() as usize,
            eh["fg"].as_u64().unwrap() as usize,
            eh["fd"].as_u64().unwrap() as usize,
            eh["sm"].as_u64().unwrap() as usize,
            eh["sg"].as_u64().unwrap() as usize,
            eh["sd"].as_u64().unwrap() as usize,
        )
    );

    // Cut wrapper
    let c = Cut::new(b1.clone(), b2.clone());
    assert!(!c.has_errors());
    let cv = volume_properties(c.shape(), false, false).unwrap().mass();
    assert!((cv - 875.0).abs() < 1e-9);

    // Common wrapper
    let cm = Common::new(b1.clone(), b2.clone());
    assert!(!cm.has_errors());
    let cmv = volume_properties(cm.shape(), false, false).unwrap().mass();
    assert!((cmv - 125.0).abs() < 1e-9);

    // SectionApi wrapper
    let mut sec = SectionApi::new(b1.clone(), b2.clone(), false);
    sec.set_run_parallel(false);
    sec.build();
    assert!(!sec.has_errors());
    assert_eq!(count_shapes(sec.shape(), ShapeEnum::Edge), 6);

    // SplitterApi wrapper
    let mut sp = SplitterApi::new();
    sp.set_run_parallel(false);
    sp.set_arguments(vec![b1.clone()]);
    sp.set_tools(vec![b2.clone()]);
    sp.build();
    assert!(!sp.has_errors());
    assert_eq!(count_shapes(sp.shape(), ShapeEnum::Solid), 2);

    // BuilderAlgo wrapper (General Fuse)
    let mut ba = BuilderAlgo::new();
    ba.set_run_parallel(false);
    ba.set_arguments(vec![b1.clone(), b2.clone()]);
    ba.build();
    assert!(!ba.has_errors());
    assert_eq!(count_shapes(ba.shape(), ShapeEnum::Solid), 3);

    // History::merge round-trip: Fuse(b1, b2) followed by Cut(fused, b3)
    let b3 = mk_box(12.0, 12.0, 12.0, 20.0, 20.0, 20.0);
    let c2 = Cut::new(f.shape().clone(), b3.clone());
    assert!(!c2.has_errors());
    let mut merged = f.history().unwrap().clone();
    merged.merge(c2.history().unwrap());
    let mhs = summarize_history(&[b1, b2, b3], Some(&merged));
    assert!(mhs.fm > 0 && mhs.sd > 0);
}
