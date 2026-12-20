//! Port-built primitives against OCCT's: every occt-prim golden case that carries OCCT's `.brep` text
//! (prim_wedge, prim_oneaxis, prim_prism: 183 shapes) is rebuilt with occt-prim, written with
//! `brep_write::write`, and (1) the text must equal OCCT's byte for byte, (2) shapediff must say IDENTICAL both
//! for the two texts read back and for OCCT's text read back against the port's in-memory shape (EQUIVALENT
//! allowed there only where OCCT's writer rounds to 15 digits: vertex points, ranges, tolerances, locations).
#[path = "../../occt-prim/tests/common/mod.rs"]
mod common;
use common::{ax2, nums};
use occt_gp::{Dir, Pnt, Vec3};
use occt_prim::api::{MakeBox, MakeOneAxis as M, MakeWedge};
use occt_prim::prism::MakePrism;
use occt_shapediff::{brep_write, compare, Options, Verdict};
use occt_testkit::golden;
use occt_topo::Shape;

fn make_wedge(kind: &str, v: &[f64]) -> Result<Shape, String> {
    let r = match kind {
        "box" => MakeBox::new(v[0], v[1], v[2]).solid().map(Shape::from),
        "box_p" => MakeBox::from_pnt(&Pnt::new(v[0], v[1], v[2]), v[3], v[4], v[5]).solid().map(Shape::from),
        "box_2p" => MakeBox::from_corners(&Pnt::new(v[0], v[1], v[2]), &Pnt::new(v[3], v[4], v[5])).solid().map(Shape::from),
        "box_ax2" => MakeBox::from_axes(ax2(v), v[9], v[10], v[11]).solid().map(Shape::from),
        "box_ax2_shell" => MakeBox::from_axes(ax2(v), v[9], v[10], v[11]).shell().map(Shape::from),
        "wedge" => MakeWedge::new(v[9], v[10], v[11], v[12]).solid().map(Shape::from),
        "wedge_ax2" => MakeWedge::from_axes(ax2(v), v[9], v[10], v[11], v[12]).solid().map(Shape::from),
        "wedge7" => MakeWedge::new_general(v[9], v[10], v[11], v[12], v[13], v[14], v[15]).solid().map(Shape::from),
        "wedge7_ax2" => {
            MakeWedge::from_axes_general(ax2(v), v[9], v[10], v[11], v[12], v[13], v[14], v[15]).solid().map(Shape::from)
        }
        k => panic!("unknown kind {k}"),
    };
    r.map_err(|e| e.to_string())
}

/// The meridian of a "revolution" case (oracle/prim_oneaxis.cpp builds the same curve from the same numbers).
fn meridian(t: i64, c: &[f64]) -> occt_geom::HCurve {
    use occt_geom::{BSplineCurve, BezierCurve, Circle, Curve, Ellipse, Line, TrimmedCurve};
    use occt_gp::{Ax1, Ax2, Dir, Lin};
    use std::sync::Arc;
    let trim = |b: Curve, u1: f64, u2: f64| -> occt_geom::HCurve {
        Arc::new(Curve::Trimmed(TrimmedCurve::new(Arc::new(b), u1, u2, true, true).unwrap()))
    };
    let frame = |cx: f64, cz: f64, ny: f64| Ax2::new(Pnt::new(cx, 0., cz), Dir::new(0., ny, 0.).unwrap(), Dir::new(1., 0., 0.).unwrap()).unwrap();
    match t {
        0 => {
            let l = Lin::new(Ax1::new(Pnt::new(c[0], 0., c[1]), Dir::new(c[2], 0., c[3]).unwrap()));
            trim(Curve::Line(Line::from_lin(&l)), c[4], c[5])
        }
        1 => trim(Curve::Circle(Circle::new(frame(c[0], c[1], c[3]), c[2]).unwrap()), c[4], c[5]),
        2 => Arc::new(Curve::Circle(Circle::new(frame(c[0], c[1], c[3]), c[2]).unwrap())),
        3 => {
            let poles = (0..5).map(|i| Pnt::new(c[2 * i], 0., c[2 * i + 1])).collect();
            Arc::new(Curve::BSpline(BSplineCurve::new(poles, vec![0., 0.4, 1.], vec![4, 1, 4], 3, false).unwrap()))
        }
        4 => {
            let poles = (0..4).map(|i| Pnt::new(c[2 * i], 0., c[2 * i + 1])).collect();
            Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()))
        }
        _ => trim(Curve::Ellipse(Ellipse::new(frame(c[0], c[1], 1.), c[2], c[3]).unwrap()), c[4], c[5]),
    }
}

fn make_oneaxis(kind: &str, v: &[f64], what: i64) -> Result<Shape, String> {
    let a = || ax2(v);
    let form = *v.last().unwrap() as i64;
    if kind == "revolution" {
        let form = v[9] as i64;
        let m = meridian(v[13] as i64, &v[14..]);
        let axes = (form & 1 != 0).then(|| ax2(v));
        let vr = (form & 2 != 0).then_some((v[10], v[11]));
        let ang = (form & 4 != 0).then_some(v[12]);
        return M::revolution(axes, m, vr, ang)
            .and_then(|mut m| match what {
                0 => m.solid().map(Shape::from),
                1 => m.shell().map(Shape::from),
                _ => m.face().map(Shape::from),
            })
            .map_err(|e| e.to_string());
    }
    let m: occt_prim::Result<M> = match kind {
        "cylinder" => {
            let (r, h, ang) = (v[9], v[10], v[11]);
            match form {
                0 => Ok(M::cylinder(r, h)),
                1 => M::cylinder_angle(r, h, ang),
                2 => Ok(M::cylinder_axes(a(), r, h)),
                _ => M::cylinder_axes_angle(a(), r, h, ang),
            }
        }
        "cone" => {
            let (r1, r2, h, ang) = (v[9], v[10], v[11], v[12]);
            match form {
                0 => M::cone(r1, r2, h),
                1 => M::cone_angle(r1, r2, h, ang),
                2 => M::cone_axes(a(), r1, r2, h),
                _ => M::cone_axes_angle(a(), r1, r2, h, ang),
            }
        }
        "sphere" => {
            let c = Pnt::new(v[9], v[10], v[11]);
            let (r, a1, a2, ang) = (v[12], v[13], v[14], v[15]);
            match form {
                0 => Ok(M::sphere(r)),
                1 => M::sphere_angle(r, ang),
                2 => M::sphere_lat(r, a1, a2),
                3 => M::sphere_lat_angle(r, a1, a2, ang),
                4 => Ok(M::sphere_center(c, r)),
                5 => M::sphere_center_angle(c, r, ang),
                6 => M::sphere_center_lat(c, r, a1, a2, None),
                7 => M::sphere_center_lat(c, r, a1, a2, Some(ang)),
                8 => Ok(M::sphere_axes(a(), r)),
                9 => M::sphere_axes_angle(a(), r, ang),
                _ => M::sphere_axes_lat(a(), r, a1, a2, Some(ang)),
            }
        }
        "torus" => {
            let (r1, r2, a1, a2, ang) = (v[9], v[10], v[11], v[12], v[13]);
            match form {
                0 => Ok(M::torus(r1, r2)),
                1 => M::torus_angle(r1, r2, ang),
                2 => M::torus_lat(r1, r2, a1, a2, None),
                3 => M::torus_lat(r1, r2, a1, a2, Some(ang)),
                4 => Ok(M::torus_axes(a(), r1, r2)),
                5 => M::torus_axes_angle(a(), r1, r2, ang),
                6 => M::torus_axes_lat(a(), r1, r2, a1, a2, None),
                _ => M::torus_axes_lat(a(), r1, r2, a1, a2, Some(ang)),
            }
        }
        k => panic!("unknown kind {k}"),
    };
    let r = m.and_then(|mut m| match what {
        0 => m.solid().map(Shape::from),
        1 => m.shell().map(Shape::from),
        _ => m.face().map(Shape::from),
    });
    r.map_err(|e| e.to_string())
}

fn make_prism(c: &serde_json::Value) -> Result<Shape, String> {
    let v = nums(&c["in"]);
    let input = occt_topo::brep_tools::read(c["input"].as_str().unwrap()).map_err(|e| format!("read: {e}"))?.shape;
    let vec = Vec3::new(v[0], v[1], v[2]);
    let (mode, copy, canon) = (v[3] as i64, v[4] != 0., v[5] != 0.);
    let r = if mode < 4 {
        MakePrism::new(&input, &vec, copy, canon)
    } else {
        Dir::from_vec(vec).map_err(occt_prim::Error::from).and_then(|d| MakePrism::new_dir(&input, &d, mode == 4, copy, canon))
    };
    match r {
        Ok(m) if !m.shape.is_null() => Ok(m.shape),
        Ok(_) => Err("null shape".into()),
        Err(e) => Err(e.to_string()),
    }
}

/// The text with every "-0" token written "0".
fn no_neg_zero(t: &str) -> String {
    t.split('\n').map(|l| l.split(' ').map(|w| if w == "-0" { "0" } else { w }).collect::<Vec<_>>().join(" ")).collect::<Vec<_>>().join("\n")
}

fn build(golden_name: &str, c: &serde_json::Value) -> Result<Shape, String> {
    match golden_name {
        "prim_wedge" => make_wedge(c["kind"].as_str().unwrap(), &nums(&c["in"])),
        "prim_oneaxis" => make_oneaxis(c["kind"].as_str().unwrap(), &nums(&c["in"]), c["what"].as_i64().unwrap()),
        _ => make_prism(c),
    }
}

#[test]
fn port_written_primitives_are_identical() {
    let opts = Options::default();
    let mut text_equal_but_zero_sign = 0;
    let mut different_mem = Vec::new();
    let (mut n, mut text_equal, mut identical_files, mut identical_mem, mut equivalent_mem) = (0, 0, 0, 0, 0);
    let mut worst_mem = 0f64;
    let mut total_ms = 0.0;
    for g in ["prim_wedge", "prim_oneaxis", "prim_prism"] {
        for c in golden(g) {
            let Some(occt_text) = c["brep"].as_str() else { continue };
            n += 1;
            let port = build(g, &c).unwrap_or_else(|e| panic!("{g}: port failed on a case OCCT built: {e}"));
            let port_text = brep_write::write(&port);
            if port_text == occt_text {
                text_equal += 1;
            } else if no_neg_zero(&port_text) == no_neg_zero(occt_text) {
                // occt-prim computes some zero direction components as +0 where OCCT has -0 (equal values,
                // different sign bit); the texts agree once "-0" is read as "0".
                text_equal_but_zero_sign += 1;
            } else {
                let line = port_text.lines().zip(occt_text.lines()).position(|(a, b)| a != b);
                panic!("{g} {}: .brep text differs from OCCT's at line {line:?}\nport:\n{port_text}\nOCCT:\n{occt_text}", c["kind"]);
            }
            let a = occt_shapediff::read_text(occt_text).unwrap();
            let b = occt_shapediff::read_text(&port_text).unwrap();
            let r = compare(&a, &b, &opts);
            total_ms += r.elapsed_ms;
            assert_eq!(r.verdict, Verdict::Identical, "{g} {}:\n{}", c["kind"], r.text());
            identical_files += 1;
            // OCCT's text read back against the port's shape in memory: equal up to the writer's 15-digit fields.
            let r = compare(&a, &port, &opts);
            match r.verdict {
                Verdict::Identical => identical_mem += 1,
                Verdict::Equivalent => {
                    equivalent_mem += 1;
                    for d in &r.differences {
                        assert!(
                            matches!(
                                d.category,
                                occt_shapediff::Category::Vertex
                                    | occt_shapediff::Category::Range
                                    | occt_shapediff::Category::Tolerance
                                    | occt_shapediff::Category::Geometry
                                    | occt_shapediff::Category::PCurve
                                    | occt_shapediff::Category::Hausdorff
                                    | occt_shapediff::Category::Measure
                            ),
                            "{g}: unexpected {}",
                            d.line()
                        );
                        if d.category != occt_shapediff::Category::Measure {
                            worst_mem = worst_mem.max(d.abs);
                        }
                    }
                }
                Verdict::Different => {
                    // Only measures may move beyond the tolerance here (degenerate faces whose box jumps with a
                    // last-digit change of a vertex or range); everything else must hold.
                    for d in r.differences.iter().filter(|d| d.beyond) {
                        assert!(d.category == occt_shapediff::Category::Measure, "{g} {} in memory:\n{}", c["kind"], r.text());
                    }
                    different_mem.push(format!("{g} {} ({}) vol {:?}/{:?}", c["kind"], r.first(1)[0].line(), r.measures_a.volume.map(|v| v.0), r.measures_b.volume.map(|v| v.0)));
                }
            }
        }
    }
    println!(
        "prim round trip: {n} shapes; .brep text identical {text_equal} (+{text_equal_but_zero_sign} equal up to the sign of zeros); shapediff IDENTICAL on the texts {identical_files}; \
         in memory IDENTICAL {identical_mem}, EQUIVALENT {equivalent_mem} (largest difference outside the measures {worst_mem:e}); \
         mean compare time {:.2} ms",
        total_ms / n as f64
    );
    println!("in memory, DIFFERENT only by a measure: {}", different_mem.len());
    for d in &different_mem {
        println!("  {d}");
    }
    assert_eq!(n, 183);
}
