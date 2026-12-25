//! BRepPrimAPI_MakeRevol against OCCT 8.0.2 (goldens/prim_revol.json, from oracle/prim_revol.cpp): every case's
//! IsDone, counts, validity, FirstShape / LastShape sizes, Generated / IsDeleted, volume and area, and the result's
//! .brep compared by shapediff (no difference beyond its equivalence allowed).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::make_polygon::MakePolygon;
use occt_brepbuilder::make_wire::MakeWire;
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_check::Analyzer;
use occt_geom::{BezierCurve, Curve, HSurface, Plane, Surface};
use occt_gp::{Ax1, Ax2, Circ, Dir, Pln, Pnt, Trsf, Vec3};
use occt_gprop::{surface_properties, volume_properties};
use occt_prim::MakeRevol;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::{top_exp, Builder, Edge, Face, Location, Shape, ShapeEnum};

fn d(x: f64, y: f64, z: f64) -> Dir {
    Dir::new(x, y, z).unwrap()
}

const NY: (f64, f64, f64) = (0.0, -1.0, 0.0);

fn ny() -> Dir {
    d(NY.0, NY.1, NY.2)
}

fn plane(o: Pnt, n: Dir) -> HSurface {
    Arc::new(Surface::Plane(Plane::from_pln(&Pln::from_pnt_dir(o, n))))
}

fn plane_face(o: Pnt, n: Dir, w: &occt_topo::Wire) -> Face {
    MakeFace::surface_wire(&plane(o, n), w, true).unwrap().face_result().unwrap().clone()
}

fn polygon(pts: &[Pnt], n: Dir) -> Face {
    let w = MakePolygon::from_points(pts, true).unwrap().wire().unwrap().clone();
    plane_face(pts[0], n, &w)
}

fn rect(x0: f64, x1: f64, z0: f64, z1: f64) -> Face {
    let p = |x, z| Pnt::new(x, 0.0, z);
    polygon(&[p(x0, z0), p(x1, z0), p(x1, z1), p(x0, z1)], ny())
}

fn seg(a: Pnt, b: Pnt) -> Edge {
    MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone()
}

fn from_edges(es: &[Edge], o: Pnt, n: Dir) -> Face {
    plane_face(o, n, MakeWire::from_edges(es).unwrap().wire().unwrap())
}

fn disk(c: Pnt, n: Dir, r: f64) -> Face {
    let circ = Circ::new(Ax2::from_pnt_dir(c, n), r).unwrap();
    let e = MakeEdge::curve(&MakeEdge::circle(&circ)).unwrap().edge().unwrap().clone();
    plane_face(c, n, MakeWire::from_edges(&[e]).unwrap().wire().unwrap())
}

/// The profile and axis a case name stands for (as oracle/prim_revol.cpp builds them).
fn input(name: &str) -> (Shape, Ax1, f64) {
    let z = Ax1::new(Pnt::new(0.0, 0.0, 0.0), d(0.0, 0.0, 1.0));
    let deg: f64 = name.rsplit('_').next().unwrap().parse().unwrap_or(0.0);
    let p = Pnt::new;
    let prof: Shape = match name {
        n if n.starts_with("rect_off_") => rect(5.0, 20.0, 0.0, 4.0).into_shape(),
        n if n.starts_with("rect_on_axis_") => rect(0.0, 10.0, 0.0, 6.0).into_shape(),
        n if n.starts_with("tri_cone_") => polygon(&[p(0., 0., 0.), p(10., 0., 0.), p(0., 0., 10.)], ny()).into_shape(),
        "tri_off_250" => polygon(&[p(5., 0., 0.), p(12., 0., 0.), p(5., 0., 7.)], ny()).into_shape(),
        n if n.starts_with("fan_") => polygon(&[p(0., 0., 0.), p(6., 0., 2.), p(6., 0., 6.)], ny()).into_shape(),
        n if n.starts_with("torus_flip_") => disk(p(15., 0., 5.), d(0., 1., 0.), 3.0).into_shape(),
        n if n.starts_with("torus_") => disk(p(15., 0., 5.), ny(), 3.0).into_shape(),
        n if n.starts_with("sphere_") => {
            let c = Circ::new(Ax2::new(p(0., 0., 0.), ny(), d(0., 0., -1.)).unwrap(), 5.0).unwrap();
            let arc = MakeEdge::curve_params(&MakeEdge::circle(&c), 0.0, PI).unwrap().edge().unwrap().clone();
            from_edges(&[arc, seg(p(0., 0., 5.), p(0., 0., -5.))], p(0., 0., 0.), ny()).into_shape()
        }
        n if n.starts_with("bezier_") => {
            let bz = BezierCurve::new(vec![p(15., 0., 0.), p(20., 0., 4.), p(12., 0., 8.)]).unwrap();
            let bz = MakeEdge::curve(&Arc::new(Curve::Bezier(bz))).unwrap().edge().unwrap().clone();
            let es = [seg(p(5., 0., 0.), p(15., 0., 0.)), bz, seg(p(12., 0., 8.), p(5., 0., 8.)), seg(p(5., 0., 8.), p(5., 0., 0.))];
            from_edges(&es, p(5., 0., 0.), ny()).into_shape()
        }
        n if n.starts_with("hole_") => {
            let f = rect(10.0, 20.0, -5.0, 5.0);
            let circ = Circ::new(Ax2::from_pnt_dir(p(15., 0., 0.), ny()), 2.0).unwrap();
            let ce = MakeEdge::curve(&MakeEdge::circle(&circ)).unwrap().edge().unwrap().clone();
            let mut hw = MakeWire::from_edges(&[ce]).unwrap().wire().unwrap().clone();
            hw.reverse();
            MakeFace::face_wire(&f, &hw).unwrap().face_result().unwrap().clone().into_shape()
        }
        "skew_axis_120" => {
            return (rect(5.0, 20.0, 0.0, 4.0).into_shape(), Ax1::new(p(0., -1., 0.), d(0., 0., 1.)), 120.0);
        }
        "tilted_axis_80" => {
            return (rect(5.0, 20.0, 0.0, 4.0).into_shape(), Ax1::new(p(1., 0., -2.), d(0.2, 0., 1.)), 80.0);
        }
        "rect_located_90" => {
            let mut t = Trsf::default();
            t.set_translation(&Vec3::new(0.0, 0.0, 3.0));
            rect(5.0, 20.0, 0.0, 4.0).into_shape().moved(&Location::new(&t))
        }
        "wire_open_180" => {
            MakePolygon::from_points(&[p(5., 0., 0.), p(10., 0., 5.), p(10., 0., 10.)], false).unwrap().wire().unwrap().clone().into_shape()
        }
        "edge_300" => seg(p(3., 0., 0.), p(8., 0., 6.)).into_shape(),
        "edge_on_axis_end_360" => seg(p(0., 0., 0.), p(8., 0., 6.)).into_shape(),
        "vertex_90" => Builder.make_vertex(&p(7., 0., 2.), occt_gp::precision::confusion()).into_shape(),
        "crossing_axis" => return (rect(-5.0, 5.0, 0.0, 4.0).into_shape(), z, 90.0),
        _ => panic!("unknown case {name}"),
    };
    (prof, z, deg)
}

fn count(s: &Shape, t: ShapeEnum) -> i64 {
    if s.is_null() {
        return 0;
    }
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent() as i64
}

fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / a.abs().max(b.abs())
    }
}

#[test]
fn make_revol_matches_occt() {
    let g = occt_testkit::golden("prim_revol");
    let cases = &g;
    let mut failures = Vec::new();
    for c in cases {
        let name = c["name"].as_str().unwrap();
        assert!(c.get("e").is_none(), "{name}: OCCT threw");
        let copy = name.starts_with("copy_");
        let (prof, ax, deg) = input(name.trim_start_matches("copy_"));
        let mr = MakeRevol::new(&prof, &ax, deg * PI / 180.0, copy);
        let (done, r, first, last) = match &mr {
            Ok(m) if m.is_done() => (true, m.shape().clone(), m.first_shape().cloned().unwrap_or_default(), m.last_shape().cloned().unwrap_or_default()),
            _ => (false, Shape::default(), Shape::default(), Shape::default()),
        };
        if let Err(e) = &mr {
            println!("{name}: {e}");
        }
        let mut got = vec![
            ("done", done as i64),
            ("null", r.is_null() as i64),
            ("solids", count(&r, ShapeEnum::Solid)),
            ("shells", count(&r, ShapeEnum::Shell)),
            ("faces", count(&r, ShapeEnum::Face)),
            ("edges", count(&r, ShapeEnum::Edge)),
            ("verts", count(&r, ShapeEnum::Vertex)),
            ("first_faces", count(&first, ShapeEnum::Face)),
            ("first_edges", count(&first, ShapeEnum::Edge)),
            ("last_faces", count(&last, ShapeEnum::Face)),
            ("last_edges", count(&last, ShapeEnum::Edge)),
        ];
        let (mut vol, mut area) = (0.0, 0.0);
        if !r.is_null() {
            got.push(("valid", Analyzer::new(&r, true).unwrap().is_valid_shape().unwrap() as i64));
            vol = volume_properties(&r, false, false).unwrap().mass();
            area = surface_properties(&r, false).unwrap().mass();
        } else {
            got.push(("valid", 0));
        }
        for (k, v) in &got {
            let want = c[k].as_i64().unwrap();
            if *v != want {
                failures.push(format!("{name}: {k} {v}, OCCT {want}"));
            }
        }
        if let Ok(m) = &mr {
            let mut gen = String::new();
            for t in [ShapeEnum::Edge, ShapeEnum::Vertex] {
                let mut ex = occt_topo::Explorer::find(&prof, t);
                while ex.more() {
                    let s = ex.current();
                    gen += &format!("{}{} ", m.generated(s).len(), if m.is_deleted(s) { "d" } else { "" });
                    ex.next();
                }
            }
            if gen != c["gen"].as_str().unwrap() {
                failures.push(format!("{name}: Generated/IsDeleted {gen:?}, OCCT {}", c["gen"]));
            }
        }
        let brep = c["brep"].as_str().unwrap();
        // occt-gprop's integration of a full-turn surface of revolution (bezier_360) differs from OCCT's by 4e-11
        // even on OCCT's own shape read back: the volume and area are held to 1e-12 against occt-gprop on that
        // shape, and to 1e-9 against OCCT's numbers.
        let (rv, ra) = if brep.is_empty() {
            (0.0, 0.0)
        } else {
            let s = occt_topo::brep_tools::read(brep).unwrap().shape;
            (volume_properties(&s, false, false).unwrap().mass(), surface_properties(&s, false).unwrap().mass())
        };
        if rel(vol, rv) > 1e-12 || rel(area, ra) > 1e-12 {
            failures.push(format!("{name}: volume {vol} area {area}, on OCCT's shape {rv} {ra}"));
        }
        if rel(vol, c["vol"].as_f64().unwrap()) > 1e-9 || rel(area, c["area"].as_f64().unwrap()) > 1e-9 {
            failures.push(format!("{name}: volume {vol} area {area}, OCCT {} {}", c["vol"], c["area"]));
        }
        if !brep.is_empty() && !r.is_null() {
            let port = occt_shapediff::brep_write::write(&r);
            if let Ok(dir) = std::env::var("REVOL_DUMP") {
                std::fs::write(format!("{dir}/{name}.occt.brep"), brep).unwrap();
                std::fs::write(format!("{dir}/{name}.port.brep"), &port).unwrap();
            }
            let rep = occt_shapediff::compare_texts(brep, &port, &occt_shapediff::Options::default()).unwrap();
            println!("{name}: {:?}", rep.verdict);
            let beyond: Vec<_> = rep.differences.iter().filter(|df| df.beyond).collect();
            if !rep.unmatched_a.is_empty() || !rep.unmatched_b.is_empty() || !beyond.is_empty() {
                for df in beyond.iter().take(4) {
                    println!("  {df:?}");
                }
                failures.push(format!("{name}: shape differs from OCCT's ({:?})", rep.verdict));
            }
        }
    }
    assert!(failures.is_empty(), "{} failures:\n{}", failures.len(), failures.join("\n"));
}

