//! BRepFeat_MakePipe against goldens/feat_pipe.json (oracle/feat_pipe.cpp): ribs, a groove and a boss swept along
//! a line, an L and an arc on a block, fused, cut and alone, and the up-to / from-until forms OCCT throws on.
//! Each case is rebuilt here from its name.

mod common;

use std::sync::Arc;

use common::*;
use occt_bop::Fuse;
use occt_brepbuilder::{MakeEdge, MakeWire};
use occt_feat::MakePipe;
use occt_geom::{Circle, Curve, TrimmedCurve};
use occt_gp::{Ax2, Circ, Pnt};
use occt_testkit::golden;
use occt_topo::{Face, Shape, Wire};

fn block() -> Shape {
    box_corners(Pnt::new(0.0, 0.0, 0.0), Pnt::new(40.0, 40.0, 10.0))
}

fn wall(x0: f64, x1: f64) -> Shape {
    box_corners(Pnt::new(x0, 0.0, 0.0), Pnt::new(x1, 40.0, 25.0))
}

fn wire(edges: &[occt_topo::Edge]) -> Wire {
    MakeWire::from_edges(edges).unwrap().wire().unwrap().clone()
}

fn segment(a: Pnt, b: Pnt) -> occt_topo::Edge {
    MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone()
}

fn line_spine(a: Pnt, b: Pnt) -> Wire {
    wire(&[segment(a, b)])
}

fn l_spine() -> Wire {
    let c = Circ::new(Ax2::new(Pnt::new(25.0, 13.0, 10.0), d(0.0, 0.0, 1.0), d(0.0, -1.0, 0.0)).unwrap(), 5.0).unwrap();
    wire(&[
        segment(Pnt::new(5.0, 8.0, 10.0), Pnt::new(25.0, 8.0, 10.0)),
        arc_edge(&c),
        segment(Pnt::new(30.0, 13.0, 10.0), Pnt::new(30.0, 34.0, 10.0)),
    ])
}

/// GC_MakeArcOfCircle(C, 0, PI / 2, true) as an edge
fn arc_edge(c: &Circ) -> occt_topo::Edge {
    let basis: occt_geom::HCurve = Arc::new(Curve::Circle(Circle::from_circ(c)));
    let arc: occt_geom::HCurve =
        Arc::new(Curve::Trimmed(TrimmedCurve::new(basis, 0.0, std::f64::consts::FRAC_PI_2, true, true).unwrap()));
    MakeEdge::curve(&arc).unwrap().edge().unwrap().clone()
}

/// GC_MakeArcOfCircle(circle about (5, 5, 10) of radius 25, 0, PI / 2, true)
fn arc_spine() -> Wire {
    let c = Circ::new(Ax2::from_pnt_dir(Pnt::new(5.0, 5.0, 10.0), d(0.0, 0.0, 1.0)), 25.0).unwrap();
    wire(&[arc_edge(&c)])
}

fn rect_x(x: f64, y0: f64, y1: f64, z0: f64, z1: f64) -> Face {
    polygon(
        &[Pnt::new(x, y0, z0), Pnt::new(x, y1, z0), Pnt::new(x, y1, z1), Pnt::new(x, y0, z1)],
        d(1.0, 0.0, 0.0),
    )
}

fn block_face_x(s: &Shape, x: f64) -> Face {
    faces(s, |f| flat_at(f, 0, x)).remove(0)
}

fn fuse(a: Shape, b: Shape) -> Shape {
    Fuse::new(a, b).shape().clone()
}

fn run(name: &str) -> occt_feat::Result<MakePipe> {
    let line = |x0: f64| line_spine(Pnt::new(x0, 20.0, 10.0), Pnt::new(45.0, 20.0, 10.0));
    let mut mp;
    match name {
        "rib_line" | "rib_line_alone" => {
            let mode = if name == "rib_line" { 1 } else { 2 };
            let spine = line_spine(Pnt::new(5.0, 20.0, 10.0), Pnt::new(35.0, 20.0, 10.0));
            mp = MakePipe::new(&block(), rect_x(5.0, 18.0, 22.0, 8.0, 13.0).as_shape(), None, &spine, mode, false);
            mp.perform()?;
        }
        "rib_l" => {
            mp = MakePipe::new(&block(), rect_x(5.0, 6.0, 10.0, 8.0, 13.0).as_shape(), None, &l_spine(), 1, false);
            mp.perform()?;
        }
        "groove_arc" => {
            let prof = polygon(
                &[Pnt::new(28.0, 5.0, 7.0), Pnt::new(32.0, 5.0, 7.0), Pnt::new(32.0, 5.0, 12.0), Pnt::new(28.0, 5.0, 12.0)],
                d(0.0, 1.0, 0.0),
            );
            mp = MakePipe::new(&block(), prof.as_shape(), None, &arc_spine(), 0, false);
            mp.perform()?;
        }
        "boss_arc" => {
            let prof = disk(Pnt::new(30.0, 5.0, 10.0), d(0.0, 1.0, 0.0), 3.0);
            mp = MakePipe::new(&block(), prof.as_shape(), None, &arc_spine(), 1, false);
            mp.perform()?;
        }
        "rib_until_wall" | "groove_until_wall" => {
            let base = fuse(block(), wall(30.0, 34.0));
            let (mode, z0, z1, x) = if name == "rib_until_wall" { (1, 8.0, 13.0, 30.0) } else { (0, 7.0, 12.0, 34.0) };
            mp = MakePipe::new(&base, rect_x(5.0, 18.0, 22.0, z0, z1).as_shape(), None, &line(5.0), mode, false);
            mp.perform_until(block_face_x(&base, x).as_shape())?;
        }
        "rib_from_until_walls" => {
            let base = fuse(fuse(block(), wall(8.0, 12.0)), wall(30.0, 34.0));
            mp = MakePipe::new(&base, rect_x(2.0, 18.0, 22.0, 8.0, 13.0).as_shape(), None, &line(2.0), 1, false);
            mp.perform_from_until(block_face_x(&base, 12.0).as_shape(), block_face_x(&base, 30.0).as_shape())?;
        }
        _ => panic!("unknown case {name}"),
    }
    Ok(mp)
}

#[test]
fn make_pipe_against_occt() {
    let mut tally = Tally::default();
    let mut n = 0;
    for c in golden("feat_pipe").iter() {
        let name = c["name"].as_str().unwrap();
        n += 1;
        if c.get("e").is_some() {
            // OCCT throws: so must the port (the same Standard_DomainError from GeomConvert)
            match run(name) {
                Err(e) => println!("{name}: error as OCCT: {e}"),
                Ok(_) => tally.failures.push(format!("{name}: OCCT throws, the port does not")),
            }
            continue;
        }
        if name == "rib_l" {
            continue; // the deliberate departure, checked in rib_along_an_l_keeps_every_face
        }
        match run(name) {
            Ok(mp) => tally.check(
                c,
                &Outcome {
                    done: mp.is_done(),
                    status: mp.form.current_status_error() as i64,
                    shape: mp.shape().clone(),
                    first: mp.form.first_shape().len(),
                    last: mp.form.last_shape().len(),
                },
            ),
            Err(e) => tally.failures.push(format!("{name}: error {e}")),
        }
    }
    assert_eq!(n, 8);
    tally.finish();
}

/// The L-shaped rib (rounded corner): OCCT's LocOpe_Pipe drops one plane face of each side of the rib (its result
/// is empty, see the golden); the port keeps them. The rib covers x[5, 25] x y[6, 10], the quarter ring of radii 3
/// and 7 about (25, 13), and x[28, 32] x y[13, 34], 3 high above the block.
#[test]
fn rib_along_an_l_keeps_every_face() {
    use std::f64::consts::PI;
    let c = golden("feat_pipe").iter().find(|c| c["name"] == "rib_l").unwrap().clone();
    assert_eq!(int(&c, "faces"), 0, "OCCT's result is empty");
    let mp = run("rib_l").unwrap();
    assert!(mp.is_done());
    let r = mp.shape();
    assert_eq!(count(r, occt_topo::ShapeEnum::Solid), 1);
    let vol = occt_gprop::volume_properties(r, false, false).unwrap().mass();
    let area = occt_gprop::surface_properties(r, false).unwrap().mass();
    let exp_vol = 16000.0 + 3.0 * (164.0 + 10.0 * PI);
    let exp_area = 4800.0 + 3.0 * (90.0 + 5.0 * PI);
    assert!(rel(vol, exp_vol) < 1e-9, "volume {vol}, expected {exp_vol}");
    assert!(rel(area, exp_area) < 1e-9, "area {area}, expected {exp_area}");
    assert!(occt_check::Analyzer::new(r, true).unwrap().is_valid_shape().unwrap());
}
