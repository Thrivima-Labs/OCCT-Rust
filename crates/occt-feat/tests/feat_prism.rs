//! BRepFeat_MakePrism against goldens/feat_prism.json (oracle/feat_prism.cpp): prisms up to faces of the basis
//! shape and up to unbounded planes, from a face to a face, by a length, through all, to the end and up to a
//! height; fused, cut and alone. Each case is rebuilt here from its name.

#![allow(clippy::mutable_key_type)]

use std::collections::HashSet;
use std::sync::Arc;

use occt_bop::{Cut, Fuse, ShapeKey};
use occt_brepadaptor::BRepAdaptorSurface;
use occt_brepbuilder::make_polygon::MakePolygon;
use occt_brepbuilder::make_wire::MakeWire;
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_check::Analyzer;
use occt_feat::MakePrism;
use occt_geom::{HSurface, Plane, Surface, SurfaceType};
use occt_gp::{Ax2, Circ, Dir, Pln, Pnt, Vec3};
use occt_gprop::{surface_properties, volume_properties};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism as SweepPrism;
use occt_testkit::golden;
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Explorer, Face, Shape, ShapeEnum, Vertex};
use serde_json::Value;

fn d(x: f64, y: f64, z: f64) -> Dir {
    Dir::new(x, y, z).unwrap()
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

fn disk(c: Pnt, n: Dir, r: f64) -> Face {
    let circ = Circ::new(Ax2::from_pnt_dir(c, n), r).unwrap();
    let e = MakeEdge::curve(&MakeEdge::circle(&circ)).unwrap().edge().unwrap().clone();
    let w = MakeWire::from_edges(&[e]).unwrap().wire().unwrap().clone();
    plane_face(c, n, &w)
}

fn unbounded_plane(o: Pnt, n: Dir) -> Face {
    MakeFace::surface(&plane(o, n), occt_gp::precision::confusion()).unwrap().face_result().unwrap().clone()
}

fn faces(s: &Shape, keep: impl Fn(&Face) -> bool) -> Vec<Face> {
    let mut v = Vec::new();
    let mut e = Explorer::find(s, ShapeEnum::Face);
    while e.more() {
        let f = Face::from_shape_unchecked(e.current().clone());
        if keep(&f) {
            v.push(f);
        }
        e.next();
    }
    v
}

fn compound(fs: &[Face]) -> Shape {
    let b = Builder;
    let c = b.make_compound();
    for f in fs {
        b.add(c.as_shape(), f.as_shape()).unwrap();
    }
    c.into_shape()
}

fn surf(f: &Face) -> BRepAdaptorSurface {
    BRepAdaptorSurface::new(f, true).unwrap()
}

fn flat_at(f: &Face, k: usize, v: f64) -> bool {
    if surf(f).get_type() != SurfaceType::Plane {
        return false;
    }
    let mut e = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
    while e.more() {
        let p = bt::pnt(&Vertex::from_shape_unchecked(e.current().clone()));
        let c = [p.x(), p.y(), p.z()];
        if (c[k] - v).abs() > 1e-9 {
            return false;
        }
        e.next();
    }
    true
}

fn slanted(f: &Face) -> bool {
    let a = surf(f);
    if a.get_type() != SurfaceType::Plane {
        return false;
    }
    let pln = a.plane().unwrap();
    let n = pln.axis().direction();
    n.x().abs() > 1e-9 && n.z().abs() > 1e-9
}

fn sphere_of(f: &Face, r: f64) -> bool {
    let a = surf(f);
    a.get_type() == SurfaceType::Sphere && (a.sphere().unwrap().radius() - r).abs() < 1e-9
}

fn box_corners(a: Pnt, b: Pnt) -> Shape {
    MakeBox::from_corners(&a, &b).solid().unwrap().into_shape()
}

fn extrude(f: &Face, v: Vec3) -> Shape {
    SweepPrism::new(f.as_shape(), &v, false, true).unwrap().shape
}

fn gabled_frame() -> Shape {
    let frame = box_corners(Pnt::new(0.0, 0.0, 0.0), Pnt::new(36.0, 20.0, 30.0));
    let sec: Vec<Pnt> = [(4.0, 4.0), (32.0, 4.0), (32.0, 20.0), (20.0, 25.0), (4.0, 13.0)]
        .iter()
        .map(|&(x, z)| Pnt::new(x, -1.0, z))
        .collect();
    let opening = extrude(&polygon(&sec, d(0.0, 1.0, 0.0)), Vec3::new(0.0, 22.0, 0.0));
    Cut::new(frame, opening).shape().clone()
}

fn hollow_dome() -> Shape {
    let z = d(0.0, 0.0, 1.0);
    let plate = MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, -2.0), z), 20.0, 2.0)
        .solid()
        .unwrap()
        .into_shape();
    let half = |r: f64| {
        MakeOneAxis::sphere_center_lat(Pnt::new(0.0, 0.0, 0.0), r, 0.0, std::f64::consts::PI / 2.0, None)
            .unwrap()
            .solid()
            .unwrap()
            .into_shape()
    };
    let outer = Fuse::new(plate, half(20.0)).shape().clone();
    Cut::new(outer, half(18.0)).shape().clone()
}

fn c_bracket() -> Shape {
    let sec: Vec<Pnt> = [(0.0, 0.0), (40.0, 0.0), (40.0, 6.0), (6.0, 6.0), (6.0, 24.0), (40.0, 24.0), (40.0, 30.0), (0.0, 30.0)]
        .iter()
        .map(|&(x, z)| Pnt::new(x, -10.0, z))
        .collect();
    extrude(&polygon(&sec, d(0.0, 1.0, 0.0)), Vec3::new(0.0, 20.0, 0.0))
}

fn voided_block() -> Shape {
    let block = box_corners(Pnt::new(-20.0, -20.0, -20.0), Pnt::new(20.0, 20.0, 20.0));
    let ball = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 0.0), 13.0).solid().unwrap().into_shape();
    Cut::new(block, ball).shape().clone()
}

fn cube20() -> Shape {
    box_corners(Pnt::new(0.0, 0.0, 0.0), Pnt::new(20.0, 20.0, 20.0))
}

fn square_at(z: f64, lo: f64, hi: f64) -> Face {
    polygon(&[Pnt::new(lo, lo, z), Pnt::new(hi, lo, z), Pnt::new(hi, hi, z), Pnt::new(lo, hi, z)], d(0.0, 0.0, 1.0))
}

fn top_of(s: &Shape, z: f64) -> Face {
    faces(s, |f| flat_at(f, 2, z)).remove(0)
}

/// Runs the case named `name` as oracle/feat_prism.cpp does.
fn run(name: &str) -> occt_feat::Result<MakePrism> {
    let z = d(0.0, 0.0, 1.0);
    if let Some(rest) = name.strip_prefix("gable_x") {
        let fr = gabled_frame();
        let floor = top_of(&fr, 4.0);
        let sl = faces(&fr, slanted);
        if rest == "18_alone" {
            let mut mp = MakePrism::new(&fr, disk(Pnt::new(18.0, 10.0, 4.0), z, 4.0).as_shape(), Some(&floor), &z, 2, false);
            mp.perform_until(&compound(&sl))?;
            return Ok(mp);
        }
        let (x, which) = rest.split_once('_').unwrap();
        let x: f64 = x.parse().unwrap();
        let until = if which == "left" { sl[0].as_shape().clone() } else { compound(&sl) };
        let mut mp = MakePrism::new(&fr, disk(Pnt::new(x, 10.0, 4.0), z, 4.0).as_shape(), Some(&floor), &z, 1, false);
        mp.perform_until(&until)?;
        return Ok(mp);
    }
    if let Some(r) = name.strip_prefix("dome_r") {
        let r: f64 = r.parse().unwrap();
        let dm = hollow_dome();
        let inner = faces(&dm, |f| sphere_of(f, 18.0)).remove(0);
        let mut mp = MakePrism::new(&dm, disk(Pnt::new(0.0, 0.0, 0.0), z, r).as_shape(), None, &z, 1, false);
        mp.perform_until(inner.as_shape())?;
        return Ok(mp);
    }
    if let Some(h) = name.strip_prefix("pad_h") {
        let h: f64 = h.parse().unwrap();
        let cyl = MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(-20.0, 0.0, 0.0), d(1.0, 0.0, 0.0)), 10.0, 40.0)
            .solid()
            .unwrap()
            .into_shape();
        let side = faces(&cyl, |f| surf(f).get_type() == SurfaceType::Cylinder).remove(0);
        let mut mp = MakePrism::new(&cyl, square_at(15.0, -h, h).as_shape(), None, &d(0.0, 0.0, -1.0), 1, false);
        mp.perform_until(side.as_shape())?;
        return Ok(mp);
    }
    if let Some(lean) = name.strip_prefix("vent_from_top_lean") {
        let a = lean.parse::<f64>().unwrap() * std::f64::consts::PI / 180.0;
        let b = voided_block();
        let ball = faces(&b, |f| sphere_of(f, 13.0)).remove(0);
        let top = top_of(&b, 20.0);
        let ax = d(a.sin(), 0.0, a.cos());
        let mut mp = MakePrism::new(&b, disk(Pnt::new(0.0, 0.0, 0.0), ax, 5.0).as_shape(), None, &ax, 0, false);
        mp.perform_from_until(top.as_shape(), ball.as_shape())?;
        return Ok(mp);
    }
    if let Some(lean) = name.strip_prefix("vent_lean") {
        let a = lean.parse::<f64>().unwrap() * std::f64::consts::PI / 180.0;
        let b = voided_block();
        let ball = faces(&b, |f| sphere_of(f, 13.0)).remove(0);
        let ax = d(a.sin(), 0.0, a.cos());
        let c = Pnt::new(30.0 * ax.x(), 0.0, 30.0 * ax.z());
        let mut mp = MakePrism::new(&b, disk(c, ax, 5.0).as_shape(), None, &ax.reversed(), 0, false);
        mp.perform_until(ball.as_shape())?;
        return Ok(mp);
    }
    let mp = match name {
        "arm_hole" => {
            let br = c_bracket();
            let top = top_of(&br, 30.0);
            let under = top_of(&br, 24.0);
            let mut mp = MakePrism::new(&br, disk(Pnt::new(28.0, 0.0, 30.0), z, 4.0).as_shape(), Some(&top), &z.reversed(), 0, false);
            mp.perform_until(under.as_shape())?;
            mp
        }
        "arm_post_from_until" => {
            let br = c_bracket();
            let low = top_of(&br, 6.0);
            let under = top_of(&br, 24.0);
            let mut mp = MakePrism::new(&br, disk(Pnt::new(20.0, 0.0, 15.0), z, 3.0).as_shape(), None, &z, 1, false);
            mp.perform_from_until(low.as_shape(), under.as_shape())?;
            mp
        }
        "arm_thru_all" | "arm_until_end" => {
            let br = c_bracket();
            let mut mp = MakePrism::new(&br, disk(Pnt::new(28.0, 0.0, 15.0), z, 4.0).as_shape(), None, &z, 0, false);
            if name == "arm_thru_all" {
                mp.perform_thru_all()?;
            } else {
                mp.perform_until_end()?;
            }
            mp
        }
        "box_boss_length" | "box_hole_length" | "box_boss_until_plane" | "box_hole_until_plane" | "box_boss_until_height" => {
            let bx = cube20();
            let top = top_of(&bx, 20.0);
            let boss = name.starts_with("box_boss");
            let dir = if boss { z } else { z.reversed() };
            let mut mp = MakePrism::new(&bx, square_at(20.0, 5.0, 15.0).as_shape(), Some(&top), &dir, if boss { 1 } else { 0 }, false);
            match name {
                "box_boss_length" | "box_hole_length" => mp.perform_length(7.0)?,
                "box_boss_until_plane" => mp.perform_until(unbounded_plane(Pnt::new(0.0, 0.0, 30.0), d(0.2, 0.0, 1.0)).as_shape())?,
                "box_hole_until_plane" => mp.perform_until(unbounded_plane(Pnt::new(0.0, 0.0, 8.0), d(0.1, 0.2, 1.0)).as_shape())?,
                _ => mp.perform_until_height(unbounded_plane(Pnt::new(0.0, 0.0, 30.0), z).as_shape(), 4.0)?,
            }
            mp
        }
        "box_boss_from_until_planes" => {
            let bx = cube20();
            let mut mp = MakePrism::new(&bx, square_at(25.0, 5.0, 15.0).as_shape(), None, &z, 1, false);
            mp.perform_from_until(
                unbounded_plane(Pnt::new(0.0, 0.0, 18.0), d(0.0, 0.1, 1.0)).as_shape(),
                unbounded_plane(Pnt::new(0.0, 0.0, 32.0), d(0.2, 0.0, 1.0)).as_shape(),
            )?;
            mp
        }
        _ => panic!("unknown case {name}"),
    };
    Ok(mp)
}

fn count(s: &Shape, t: ShapeEnum) -> usize {
    if s.is_null() {
        return 0;
    }
    let mut seen = HashSet::new();
    let mut e = Explorer::find(s, t);
    while e.more() {
        seen.insert(ShapeKey(e.current().clone()));
        e.next();
    }
    seen.len()
}

fn int(c: &Value, k: &str) -> i64 {
    c[k].as_i64().unwrap_or_else(|| panic!("{k} in {}", c["name"]))
}

fn rel(a: f64, b: f64) -> f64 {
    if a == b {
        0.0
    } else {
        (a - b).abs() / a.abs().max(b.abs())
    }
}

#[test]
fn make_prism_against_occt() {
    let cases = golden("feat_prism");
    let mut failures = Vec::new();
    let (mut worst_vol, mut worst_area) = (0.0f64, 0.0f64);
    let mut tolerance_only = 0;
    for c in cases.iter() {
        let name = c["name"].as_str().unwrap();
        let mp = match run(name) {
            Ok(mp) => mp,
            Err(e) => {
                failures.push(format!("{name}: error {e}"));
                continue;
            }
        };
        assert!(c.get("e").is_none(), "{name}: OCCT threw");
        let r = if mp.is_done() { mp.shape().clone() } else { Shape::default() };
        let mut got = vec![
            ("done", mp.is_done() as i64),
            ("status", mp.current_status_error() as i64),
            ("solids", count(&r, ShapeEnum::Solid) as i64),
            ("shells", count(&r, ShapeEnum::Shell) as i64),
            ("faces", count(&r, ShapeEnum::Face) as i64),
            ("edges", count(&r, ShapeEnum::Edge) as i64),
            ("verts", count(&r, ShapeEnum::Vertex) as i64),
            ("first", if mp.is_done() { mp.form.first_shape().len() as i64 } else { 0 }),
            ("last", if mp.is_done() { mp.form.last_shape().len() as i64 } else { 0 }),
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
            if *v != int(c, k) {
                failures.push(format!("{name}: {k} {v}, OCCT {}", int(c, k)));
            }
        }
        let (rv, ra) = (rel(vol, c["vol"].as_f64().unwrap()), rel(area, c["area"].as_f64().unwrap()));
        worst_vol = worst_vol.max(rv);
        worst_area = worst_area.max(ra);
        if rv > 1e-12 || ra > 1e-12 {
            failures.push(format!("{name}: volume {vol} area {area}, OCCT {} {}", c["vol"], c["area"]));
        }
        let brep = c["brep"].as_str().unwrap();
        if !brep.is_empty() && !r.is_null() {
            let port = occt_shapediff::brep_write::write(&r);
            if let Ok(dir) = std::env::var("FEAT_DUMP") {
                std::fs::write(format!("{dir}/{name}.occt.brep"), brep).unwrap();
                std::fs::write(format!("{dir}/{name}.port.brep"), &port).unwrap();
            }
            let rep = occt_shapediff::compare_texts(brep, &port, &occt_shapediff::Options::default()).unwrap();
            println!("{name}: {:?} max face distance {:.3e}", rep.verdict, rep.max_face_distance);
            // The Boolean operations below the feature raise a few vertex and edge tolerances to 2e-7 where OCCT
            // keeps 1e-7 (docs/occt-bop.md, the occt-bopds tolerance follow-up): those, and the bounding box they
            // widen, are the only differences beyond shapediff's equivalence allowed.
            use occt_shapediff::Category as K;
            let other: Vec<_> = rep
                .differences
                .iter()
                .filter(|df| df.beyond && !(df.category == K::Tolerance || (df.category == K::Measure && df.what.starts_with("bbox"))))
                .collect();
            if !rep.unmatched_a.is_empty() || !rep.unmatched_b.is_empty() || !other.is_empty() {
                for df in other.iter().take(6) {
                    println!("  {df:?}");
                }
                failures.push(format!("{name}: shape differs from OCCT's beyond tolerances"));
            }
            if rep.verdict == occt_shapediff::Verdict::Different {
                tolerance_only += 1;
            }
        }
    }
    println!("worst relative volume {worst_vol:.3e}, area {worst_area:.3e}; {tolerance_only} differ in tolerances only");
    assert!(failures.is_empty(), "{} failures:\n{}", failures.len(), failures.join("\n"));
}
