//! Differential tests for `BOPAlgo_PaveFiller` against `goldens/bopds_filler.json`
//! (OCCT 8.0.2, `SetRunParallel(false)`).

use occt_bopds::PaveFiller;
use occt_geom::{CurveType, GeomCurve};
use occt_gp::{Ax2, Dir, Pnt};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_testkit::{golden, Agreement};
use occt_topo::{Shape, ShapeEnum};
use serde_json::Value;

fn find_case<'a>(cases: &'a [Value], name: &str) -> &'a Value {
    cases
        .iter()
        .find(|c| c["name"].as_str() == Some(name))
        .unwrap_or_else(|| panic!("missing golden case: {name}"))
}

fn mk_box(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> Shape {
    MakeBox::from_corners(&Pnt::new(x0, y0, z0), &Pnt::new(x1, y1, z1))
        .solid()
        .unwrap()
        .into_shape()
}

fn mk_cyl(ox: f64, oy: f64, oz: f64, r: f64, h: f64) -> Shape {
    let ax = Ax2::from_pnt_dir(Pnt::new(ox, oy, oz), Dir::new(0.0, 0.0, 1.0).unwrap());
    MakeOneAxis::cylinder_axes(ax, r, h).solid().unwrap().into_shape()
}

fn mk_sphere(cx: f64, cy: f64, cz: f64, r: f64) -> Shape {
    let ax = Ax2::from_pnt_dir(Pnt::new(cx, cy, cz), Dir::new(0.0, 0.0, 1.0).unwrap());
    MakeOneAxis::sphere_axes(ax, r).solid().unwrap().into_shape()
}

fn mk_cone(ox: f64, oy: f64, oz: f64, r1: f64, r2: f64, h: f64) -> Shape {
    let ax = Ax2::from_pnt_dir(Pnt::new(ox, oy, oz), Dir::new(0.0, 0.0, 1.0).unwrap());
    MakeOneAxis::cone_axes(ax, r1, r2, h)
        .unwrap()
        .solid()
        .unwrap()
        .into_shape()
}

fn curve_type_name(t: CurveType) -> &'static str {
    match t {
        CurveType::Line => "Line",
        CurveType::Circle => "Circle",
        CurveType::Ellipse => "Ellipse",
        CurveType::Hyperbola => "Hyperbola",
        CurveType::Parabola => "Parabola",
        CurveType::BezierCurve => "BezierCurve",
        CurveType::BSplineCurve => "BSplineCurve",
        CurveType::OffsetCurve => "OffsetCurve",
        CurveType::OtherCurve => "OtherCurve",
    }
}

fn run_and_report(cases: &[Value], name: &str, args: Vec<Shape>, fuzzy: f64) -> Vec<String> {
    let c = find_case(cases, name);
    let mut pf = PaveFiller::new();
    pf.set_run_parallel(false);
    if fuzzy > 0.0 {
        pf.set_fuzzy_value(fuzzy);
    }
    pf.set_arguments(args);
    pf.perform();

    let mut diffs = Vec::new();
    let exp_err = c["has_errors"].as_bool().unwrap();
    let exp_warn = c["has_warnings"].as_bool().unwrap();
    if pf.has_errors() != exp_err {
        diffs.push(format!("{name}: has_errors got={} exp={exp_err}", pf.has_errors()));
    }
    if pf.has_warnings() != exp_warn {
        diffs.push(format!("{name}: has_warnings got={} exp={exp_warn}", pf.has_warnings()));
    }
    if exp_err || pf.has_errors() {
        return diffs;
    }

    let ds = pf.ds();
    let nb_src = ds.nb_source_shapes();
    let nb_all = ds.nb_shapes();
    let split_edges = (nb_src..nb_all)
        .filter(|&i| ds.shape_info(i as i32).shape_type() == ShapeEnum::Edge)
        .count();

    let n_vv = ds.interf_vv().len();
    let n_ve = ds.interf_ve().len();
    let n_ee = ds.interf_ee().len();
    let n_vf = ds.interf_vf().len();
    let n_ef = ds.interf_ef().len();
    let n_ff = ds.interf_ff().len();
    let mut n_ff_tangent = 0usize;
    let mut n_ff_curves = 0usize;
    let mut n_ff_points = 0usize;
    let mut ff_summary = Vec::new();
    let mut rep = Agreement::default();
    for ff in ds.interf_ff() {
        let (mut n1, mut n2) = ff.indices();
        if n1 > n2 {
            std::mem::swap(&mut n1, &mut n2);
        }
        let nc = ff.curves().len();
        let np = ff.points().len();
        n_ff_curves += nc;
        n_ff_points += np;
        if ff.tangent_faces() {
            n_ff_tangent += 1;
        }
        ff_summary.push((n1, n2, nc, np));
    }
    ff_summary.sort();

    let mut n_pb = 0usize;
    let mut seen_cb: std::collections::BTreeSet<u64> = std::collections::BTreeSet::new();
    let mut n_cb_edge = 0usize;
    let mut n_cb_face = 0usize;
    for i in 0..nb_src as i32 {
        if ds.shape_info(i).shape_type() == ShapeEnum::Edge && ds.has_pave_blocks(i) {
            let pbs = ds.pave_blocks(i);
            n_pb += pbs.len();
            for pb in pbs {
                if let Some(cb) = ds.common_block(pb) {
                    if seen_cb.insert(cb.id()) {
                        if cb.borrow().pave_blocks().len() > 1 {
                            n_cb_edge += 1;
                        }
                        if !cb.borrow().faces().is_empty() {
                            n_cb_face += 1;
                        }
                    }
                }
            }
        }
    }

    let mut n_fi = 0usize;
    let (mut vin, mut von, mut vsc) = (0usize, 0usize, 0usize);
    let (mut pbin, mut pbon, mut pbsc) = (0usize, 0usize, 0usize);
    for i in 0..nb_src as i32 {
        if ds.shape_info(i).shape_type() == ShapeEnum::Face && ds.has_face_info(i) {
            n_fi += 1;
            let fi = ds.face_info(i).unwrap();
            vin += fi.vertices_in().len();
            von += fi.vertices_on().len();
            vsc += fi.vertices_sc().len();
            pbin += fi.pave_blocks_in().len();
            pbon += fi.pave_blocks_on().len();
            pbsc += fi.pave_blocks_sc().len();
        }
    }

    macro_rules! cmp_i {
        ($field:expr, $got:expr) => {
            let exp = c[$field].as_u64().unwrap() as usize;
            if $got != exp {
                diffs.push(format!("{name}: {} got={} exp={exp}", $field, $got));
            }
        };
    }
    cmp_i!("nb_source", nb_src);
    cmp_i!("nb_shapes", nb_all);
    cmp_i!("split_edges", split_edges);
    cmp_i!("n_vv", n_vv);
    cmp_i!("n_ve", n_ve);
    cmp_i!("n_ee", n_ee);
    cmp_i!("n_vf", n_vf);
    cmp_i!("n_ef", n_ef);
    cmp_i!("n_ff", n_ff);
    cmp_i!("n_ff_tangent", n_ff_tangent);
    cmp_i!("n_ff_curves", n_ff_curves);
    cmp_i!("n_ff_points", n_ff_points);
    cmp_i!("n_pb", n_pb);
    cmp_i!("n_cb", seen_cb.len());
    cmp_i!("n_cb_edge", n_cb_edge);
    cmp_i!("n_cb_face", n_cb_face);
    cmp_i!("n_fi", n_fi);

    let ev: Vec<usize> = c["fi_verts"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap() as usize).collect();
    if vec![vin, von, vsc] != ev {
        diffs.push(format!("{name}: fi_verts got={:?} exp={:?}", vec![vin, von, vsc], ev));
    }
    let epb: Vec<usize> = c["fi_pbs"].as_array().unwrap().iter().map(|v| v.as_u64().unwrap() as usize).collect();
    if vec![pbin, pbon, pbsc] != epb {
        diffs.push(format!("{name}: fi_pbs got={:?} exp={:?}", vec![pbin, pbon, pbsc], epb));
    }

    let exp_vv: Vec<(i32, i32, i32)> = c["vv"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| {
            (
                a[0].as_i64().unwrap() as i32,
                a[1].as_i64().unwrap() as i32,
                a[2].as_i64().unwrap() as i32,
            )
        })
        .collect();
    let mut vv_list: Vec<(i32, i32, i32)> = ds
        .interf_vv()
        .iter()
        .map(|vv| {
            let (mut n1, mut n2) = vv.indices();
            if n1 > n2 {
                std::mem::swap(&mut n1, &mut n2);
            }
            (n1, n2, vv.index_new())
        })
        .collect();
    vv_list.sort();
    if vv_list != exp_vv {
        diffs.push(format!("{name}: vv got={vv_list:?} exp={exp_vv:?}"));
    }

    let exp_ve = c["ve"].as_array().unwrap();
    let mut ve_list: Vec<(i32, i32, f64)> = ds
        .interf_ve()
        .iter()
        .map(|ve| {
            let (n1, n2) = ve.indices();
            (n1, n2, ve.parameter())
        })
        .collect();
    ve_list.sort_by(|a, b| (a.0, a.1).cmp(&(b.0, b.1)).then(a.2.total_cmp(&b.2)));
    if ve_list.len() == exp_ve.len() {
        for (i, &(n1, n2, t)) in ve_list.iter().enumerate() {
            let en1 = exp_ve[i][0].as_i64().unwrap() as i32;
            let en2 = exp_ve[i][1].as_i64().unwrap() as i32;
            let et = exp_ve[i][2].as_f64().unwrap();
            if n1 != en1 || n2 != en2 {
                diffs.push(format!("{name}: ve[{i}] idx got=({n1},{n2}) exp=({en1},{en2})"));
            } else {
                rep.check(|| format!("{name}.ve[{i}].t"), t, et);
            }
        }
    }

    let exp_ff: Vec<(i32, i32, usize, usize)> = c["ff"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| {
            (
                a[0].as_i64().unwrap() as i32,
                a[1].as_i64().unwrap() as i32,
                a[2].as_u64().unwrap() as usize,
                a[3].as_u64().unwrap() as usize,
            )
        })
        .collect();
    if ff_summary != exp_ff {
        diffs.push(format!("{name}: ff got={ff_summary:?} exp={exp_ff:?}"));
    }

    // Check curve types/bounds/samples if curve counts match
    let exp_curves = c["curves"].as_array().unwrap();
    if n_ff_curves == exp_curves.len() {
        let mut idx = 0;
        for ff in ds.interf_ff() {
            for nc in ff.curves() {
                if idx >= exp_curves.len() {
                    break;
                }
                let ec = &exp_curves[idx];
                let ic = nc.curve();
                let ty = ic.curve_type().map(curve_type_name).unwrap_or("Null");
                if ty != ec["type"].as_str().unwrap() {
                    diffs.push(format!("{name}: curve[{idx}] type got={ty} exp={}", ec["type"]));
                }
                if ic.has_bounds() == ec["bounded"].as_bool().unwrap() && ic.has_bounds() {
                    if let (Ok(Some((f, l, _, _))), Some(c3d)) = (ic.bounds(), ic.curve()) {
                        rep.check(|| format!("{name}.c[{idx}].first"), f, ec["first"].as_f64().unwrap());
                        rep.check(|| format!("{name}.c[{idx}].last"), l, ec["last"].as_f64().unwrap());
                        rep.check(|| format!("{name}.c[{idx}].tol"), ic.tolerance(), ec["tol"].as_f64().unwrap());
                        let es: Vec<f64> = ec["samples"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
                        let mut gs = Vec::new();
                        for frac in [0.25, 0.5, 0.75] {
                            let t = f + frac * (l - f);
                            if let Ok(pm) = c3d.d0(t) {
                                gs.extend_from_slice(&[pm.x(), pm.y(), pm.z()]);
                            }
                        }
                        if gs.len() == es.len() {
                            rep.check_all(&format!("{name}.c[{idx}].samples"), &gs, &es);
                        }
                    }
                }
                idx += 1;
            }
        }
        if rep.max_ulps > 0 {
            diffs.push(format!(
                "{name}: values max_ulps={} (compared={}, exact={}, worst={})",
                rep.max_ulps, rep.compared, rep.exact, rep.worst
            ));
        }
        println!(
            "  [{name}] values: compared={}, exact={}, max_ulps={}",
            rep.compared, rep.exact, rep.max_ulps
        );
    }

    diffs
}

#[test]
fn bopds_filler_matches_occt() {
    let cases = golden("bopds_filler");
    let tests: Vec<(&str, Vec<Shape>, f64)> = vec![
        ("box_box_overlap", vec![mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0), mk_box(0.5, 0.5, 0.5, 1.5, 1.5, 1.5)], 0.0),
        ("box_box_partial", vec![mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0), mk_box(0.5, 0.0, 0.0, 1.5, 1.0, 1.0)], 0.0),
        ("cyl_through_box", vec![mk_box(-1.0, -1.0, 0.0, 1.0, 1.0, 1.0), mk_cyl(0.0, 0.0, -0.5, 0.3, 2.0)], 0.0),
        ("sphere_cone", vec![mk_sphere(0.0, 0.0, 0.0, 1.0), mk_cone(0.0, 0.0, -1.0, 1.2, 0.2, 2.0)], 0.0),
        ("coincident_faces", vec![mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0), mk_box(1.0, 0.0, 0.0, 2.0, 1.0, 1.0)], 0.0),
        ("tangent_cyl_box", vec![mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0), mk_cyl(0.5, 0.5, -0.5, 0.5, 2.0)], 0.0),
        ("disjoint_boxes", vec![mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0), mk_box(5.0, 5.0, 5.0, 6.0, 6.0, 6.0)], 0.0),
        (
            "multi_arg_three",
            vec![
                mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0),
                mk_box(0.5, 0.5, 0.5, 1.5, 1.5, 1.5),
                mk_box(0.25, 0.25, 0.25, 1.25, 1.25, 1.25),
            ],
            0.0,
        ),
        ("fuzzy_near_touch", vec![mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0), mk_box(1.0 + 1e-4, 0.0, 0.0, 2.0 + 1e-4, 1.0, 1.0)], 1e-3),
        ("box_sphere", vec![mk_box(-1.0, -1.0, 0.0, 1.0, 1.0, 1.0), mk_sphere(0.0, 0.0, 0.0, 0.8)], 0.0),
        (
            "box_rotated_cyl",
            vec![
                mk_box(-1.0, -1.0, -1.0, 1.0, 1.0, 1.0),
                MakeOneAxis::cylinder_axes(
                    Ax2::from_pnt_dir(
                        Pnt::new(0.0, 0.0, -1.5),
                        Dir::new(0.3, 0.4, 0.8660254037844386).unwrap(),
                    ),
                    0.4,
                    3.0,
                )
                .solid()
                .unwrap()
                .into_shape(),
            ],
            0.0,
        ),
        ("far_from_origin", vec![mk_box(1e6, 0.0, 0.0, 1e6 + 1.0, 1.0, 1.0), mk_box(1e6 + 0.5, 0.5, 0.5, 1e6 + 1.5, 1.5, 1.5)], 0.0),
        ("err_too_few_args", vec![mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0)], 0.0),
        ("err_null_input", vec![mk_box(0.0, 0.0, 0.0, 1.0, 1.0, 1.0), Shape::default()], 0.0),
    ];

    let mut all_diffs = Vec::new();
    for (name, args, fuzzy) in tests {
        let diffs = run_and_report(&cases, name, args, fuzzy);
        if diffs.is_empty() {
            println!("OK   {name}");
        } else {
            println!("DIFF {name}:");
            for d in &diffs {
                println!("     {d}");
            }
            all_diffs.extend(diffs);
        }
    }
    assert!(all_diffs.is_empty(), "PaveFiller diffs:\n{}", all_diffs.join("\n"));
}

#[test]
fn process_de_clears_reference_for_unsplit_degenerated_edges() {
    let args = vec![
        mk_sphere(0.0, 0.0, 0.0, 1.0),
        mk_cone(0.0, 0.0, -1.0, 1.2, 0.2, 2.0),
    ];
    let mut pf = PaveFiller::new();
    pf.set_arguments(args);
    pf.perform();
    assert!(!pf.has_errors(), "unexpected PaveFiller errors");
    let ds = pf.ds();
    let mut degen_count = 0;
    let mut cleared_count = 0;
    for i in 0..ds.nb_source_shapes() as i32 {
        let si = ds.shape_info(i);
        if si.shape_type() != ShapeEnum::Edge {
            continue;
        }
        let edge = occt_topo::Edge::from_shape_unchecked(si.shape_unwrap().clone());
        if !occt_topo::brep::tool::degenerated(&edge) {
            continue;
        }
        degen_count += 1;
        if ds.pave_blocks(i).is_empty() {
            cleared_count += 1;
            assert!(
                !si.has_reference(),
                "unsplit degenerated edge {i} still has reference {}",
                si.reference()
            );
        }
    }
    assert!(degen_count > 0, "expected degenerated pole edges on sphere/cone");
    assert!(
        cleared_count > 0,
        "expected at least one unsplit degenerated pole edge whose reference was cleared"
    );
}
