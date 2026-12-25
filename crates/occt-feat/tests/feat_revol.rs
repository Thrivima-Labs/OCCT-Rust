//! BRepFeat_MakeRevol against goldens/feat_revol.json (oracle/feat_revol.cpp): a rib turned about the z axis up
//! to stops (planes through the axis, balls, two at once), from stop to stop, by an angle, a full turn and up to a
//! stop within an angle; fused, cut and alone. Each case is rebuilt here from its name.

mod common;

use std::f64::consts::PI;

use common::*;
use occt_bop::Fuse;
use occt_feat::MakeRevol;
use occt_geom::SurfaceType;
use occt_gp::{Ax1, Ax2, Pnt};
use occt_prim::api::MakeOneAxis;
use occt_testkit::golden;
use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, Face, Shape, ShapeEnum, Vertex};

fn axis() -> Ax1 {
    Ax1::new(Pnt::new(0.0, 0.0, 0.0), d(0.0, 0.0, 1.0))
}

fn cylinder(r: f64, h: f64) -> Shape {
    MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), d(0.0, 0.0, 1.0)), r, h)
        .solid()
        .unwrap()
        .into_shape()
}

fn hub() -> Shape {
    cylinder(10.0, 10.0)
}

fn stop_at(from_deg: f64) -> Shape {
    let a = from_deg.to_radians();
    let ax = Ax2::new(Pnt::new(0.0, 0.0, 0.0), d(0.0, 0.0, 1.0), d(a.cos(), a.sin(), 0.0)).unwrap();
    MakeOneAxis::cylinder_axes_angle(ax, 25.0, 10.0, 15f64.to_radians()).unwrap().solid().unwrap().into_shape()
}

fn half_plane_face(s: &Shape, deg: f64) -> Face {
    let (sn, c) = deg.to_radians().sin_cos();
    faces(s, |f| {
        if surf(f).get_type() != SurfaceType::Plane {
            return false;
        }
        let mut e = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
        while e.more() {
            let p = bt::pnt(&Vertex::from_shape_unchecked(e.current().clone()));
            if (p.x() * sn - p.y() * c).abs() > 1e-9 || p.x() * c + p.y() * sn < -1e-9 {
                return false;
            }
            e.next();
        }
        true
    })
    .remove(0)
}

fn ball_at(deg: f64, r: f64) -> Shape {
    let a = deg.to_radians();
    MakeOneAxis::sphere_center(Pnt::new(12.5 * a.cos(), 12.5 * a.sin(), 2.0), r).solid().unwrap().into_shape()
}

fn spheres(s: &Shape) -> Vec<Face> {
    faces(s, |f| surf(f).get_type() == SurfaceType::Sphere)
}

fn rib_profile() -> Face {
    polygon(
        &[Pnt::new(5.0, 0.0, 0.0), Pnt::new(20.0, 0.0, 0.0), Pnt::new(20.0, 0.0, 4.0), Pnt::new(5.0, 0.0, 4.0)],
        d(0.0, -1.0, 0.0),
    )
}

fn groove_profile() -> Face {
    polygon(
        &[Pnt::new(15.0, 0.0, 7.0), Pnt::new(20.0, 0.0, 7.0), Pnt::new(20.0, 0.0, 12.0), Pnt::new(15.0, 0.0, 12.0)],
        d(0.0, -1.0, 0.0),
    )
}

fn fuse(a: Shape, b: Shape) -> Shape {
    Fuse::new(a, b).shape().clone()
}

fn rib(base: &Shape, mode: i32) -> MakeRevol {
    MakeRevol::new(base, rib_profile().as_shape(), None, &axis(), mode, false)
}

/// Runs the case named `name` as oracle/feat_revol.cpp does.
fn run(name: &str) -> occt_feat::Result<MakeRevol> {
    if let Some(deg) = name.strip_prefix("rib_stop") {
        let deg: f64 = deg.parse().unwrap();
        let base = fuse(hub(), stop_at(deg));
        let mut mr = rib(&base, 1);
        mr.perform_until(half_plane_face(&base, deg).as_shape())?;
        return Ok(mr);
    }
    if let Some(r) = name.strip_prefix("rib_ball_r") {
        let base = fuse(hub(), ball_at(120.0, r.parse().unwrap()));
        let mut mr = rib(&base, 1);
        mr.perform_until(spheres(&base)[0].as_shape())?;
        return Ok(mr);
    }
    let mr = match name {
        "rib_two_stops" => {
            let base = fuse(fuse(hub(), stop_at(100.0)), stop_at(230.0));
            let mut mr = rib(&base, 1);
            mr.perform_until(&compound(&[half_plane_face(&base, 100.0), half_plane_face(&base, 230.0)]))?;
            mr
        }
        "rib_from_until_planes" => {
            let base = fuse(fuse(hub(), stop_at(-60.0)), stop_at(100.0));
            let mut mr = rib(&base, 1);
            mr.perform_from_until(half_plane_face(&base, -45.0).as_shape(), half_plane_face(&base, 100.0).as_shape())?;
            mr
        }
        "rib_from_until_balls" => {
            let base = fuse(fuse(hub(), ball_at(-50.0, 4.0)), ball_at(110.0, 4.0));
            let b = spheres(&base);
            let (mut from, mut until) = (b[0].clone(), b[1].clone());
            let mut e = Explorer::find(b[0].as_shape(), ShapeEnum::Vertex);
            while e.more() {
                if bt::pnt(&Vertex::from_shape_unchecked(e.current().clone())).y() > 0.0 {
                    std::mem::swap(&mut from, &mut until);
                }
                e.next();
            }
            let mut mr = rib(&base, 1);
            mr.perform_from_until(from.as_shape(), until.as_shape())?;
            mr
        }
        "rib_angle90" => {
            let mut mr = rib(&hub(), 1);
            mr.perform_angle(PI / 2.0)?;
            mr
        }
        "groove_angle135" => {
            let mut mr = MakeRevol::new(&cylinder(25.0, 10.0), groove_profile().as_shape(), None, &axis(), 0, false);
            mr.perform_angle(135f64.to_radians())?;
            mr
        }
        "rib_alone_angle45" => {
            let mut mr = rib(&hub(), 2);
            mr.perform_angle(PI / 4.0)?;
            mr
        }
        "rib_thru_all" => {
            let mut mr = rib(&hub(), 1);
            mr.perform_thru_all()?;
            mr
        }
        "rib_until_angle_plane" => {
            let base = fuse(hub(), stop_at(120.0));
            let mut mr = rib(&base, 1);
            mr.perform_until_angle(half_plane_face(&base, 120.0).as_shape(), 150f64.to_radians())?;
            mr
        }
        "rib_until_angle_ball" => {
            let base = fuse(hub(), ball_at(120.0, 4.0));
            let mut mr = rib(&base, 1);
            mr.perform_until_angle(spheres(&base)[0].as_shape(), 170f64.to_radians())?;
            mr
        }
        "groove_until_plane" => {
            let a = 100f64.to_radians();
            let mut mr = MakeRevol::new(&cylinder(25.0, 10.0), groove_profile().as_shape(), None, &axis(), 0, false);
            mr.perform_until(unbounded_plane(Pnt::new(0.0, 0.0, 0.0), d(-a.sin(), a.cos(), 0.0)).as_shape())?;
            mr
        }
        _ => panic!("unknown case {name}"),
    };
    Ok(mr)
}

#[test]
fn make_revol_against_occt() {
    let mut tally = Tally::default();
    for c in golden("feat_revol").iter() {
        let name = c["name"].as_str().unwrap();
        match run(name) {
            Ok(mr) => tally.check(
                c,
                &Outcome {
                    done: mr.is_done(),
                    status: mr.current_status_error() as i64,
                    shape: mr.shape().clone(),
                    first: mr.form.first_shape().len(),
                    last: mr.form.last_shape().len(),
                },
            ),
            Err(e) => tally.failures.push(format!("{name}: error {e}")),
        }
    }
    tally.finish();
}
