//! BRepFeat_MakePrism against goldens/feat_prism.json (oracle/feat_prism.cpp): prisms up to faces of the basis
//! shape and up to unbounded planes, from a face to a face, by a length, through all, to the end and up to a
//! height; fused, cut and alone. Each case is rebuilt here from its name.

mod common;

use common::*;
use occt_bop::{Cut, Fuse};
use occt_feat::MakePrism;
use occt_geom::SurfaceType;
use occt_gp::{Ax2, Pnt, Vec3};
use occt_prim::api::MakeOneAxis;
use occt_testkit::golden;
use occt_topo::{Face, Shape};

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

#[test]
fn make_prism_against_occt() {
    let mut tally = Tally::default();
    for c in golden("feat_prism").iter() {
        let name = c["name"].as_str().unwrap();
        match run(name) {
            Ok(mp) => tally.check(
                c,
                &Outcome {
                    done: mp.is_done(),
                    status: mp.current_status_error() as i64,
                    shape: mp.shape().clone(),
                    first: mp.form.first_shape().len(),
                    last: mp.form.last_shape().len(),
                },
            ),
            Err(e) => tally.failures.push(format!("{name}: error {e}")),
        }
    }
    tally.finish();
}
