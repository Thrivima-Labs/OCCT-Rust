//! A Boolean run on several threads gives the shape that it gives on one, to the last bit.

use occt_bop::{Bop, Defeaturing, Operation, RemoveFeatures};
use occt_bopds::bopalgo::Options;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::volume_properties;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Shape, Vertex};

fn block(a: [f64; 3], b: [f64; 3]) -> Shape {
    let (a, b) = (Pnt::new(a[0], a[1], a[2]), Pnt::new(b[0], b[1], b[2]));
    MakeBox::from_corners(&a, &b).solid().unwrap().into_shape()
}

fn cylinder(o: [f64; 3], d: [f64; 3], r: f64, h: f64) -> Shape {
    let ax = Ax2::from_pnt_dir(Pnt::new(o[0], o[1], o[2]), Dir::new(d[0], d[1], d[2]).unwrap());
    MakeOneAxis::cylinder_axes(ax, r, h).solid().unwrap().into_shape()
}

/// The faces' edge counts, then the exact place and tolerance of every vertex, then the exact volume.
fn fingerprint(s: &Shape) -> Vec<u64> {
    let mut out = Vec::new();
    for f in Explorer::new(s, ShapeEnum::Face, ShapeEnum::Shape) {
        out.push(Explorer::new(&f, ShapeEnum::Edge, ShapeEnum::Shape).count() as u64);
    }
    for v in Explorer::new(s, ShapeEnum::Vertex, ShapeEnum::Shape) {
        let v = Vertex::from_shape_unchecked(v.clone());
        let p = bt::pnt(&v);
        out.extend([p.x(), p.y(), p.z(), bt::tolerance_vertex(&v)].map(f64::to_bits));
    }
    out.push(volume_properties(s, false, false).unwrap().mass().to_bits());
    out
}

fn run(op: Operation, arg: &Shape, tools: &[Shape], parallel: bool) -> Vec<u64> {
    let mut bop = Bop::new();
    bop.set_run_parallel(parallel);
    bop.set_operation(op);
    bop.add_argument(arg.clone());
    for t in tools {
        bop.add_tool(t.clone());
    }
    bop.perform();
    assert!(!bop.has_errors());
    fingerprint(bop.shape())
}

#[test]
fn threads_do_not_change_the_result() {
    occt_parallel::set_threads(8);
    let plate = || block([0.0; 3], [40.0, 40.0, 10.0]);
    let holes = || -> Vec<Shape> {
        (0..16)
            .map(|i| cylinder([5.0 + 10.0 * (i % 4) as f64, 5.0 + 10.0 * (i / 4) as f64, -1.0], [0.0, 0.0, 1.0], 3.0, 12.0))
            .collect()
    };
    let bar = || cylinder([0.0; 3], [1.0, 0.0, 0.0], 20.0, 100.0);
    let slanted = || -> Vec<Shape> {
        (0..5)
            .map(|i| {
                let (s, c) = (i as f64 * 0.4).sin_cos();
                cylinder([15.0 + 16.0 * i as f64, -40.0 * c, -40.0 * s], [0.15, c, s], 4.0, 90.0)
            })
            .collect()
    };
    for op in [Operation::Cut, Operation::Fuse, Operation::Common] {
        // New shapes for every run: a Boolean may raise the tolerances of its arguments.
        assert_eq!(run(op, &plate(), &holes(), false), run(op, &plate(), &holes(), true), "plate");
        assert_eq!(run(op, &bar(), &slanted(), false), run(op, &bar(), &slanted(), true), "bar");
    }
}

/// A CNC batch, as the raster and dome cases cut it: the same plate and tools read afresh, cut twice
/// on one thread and twice on eight; all four results equal to the last bit.
#[test]
fn a_cnc_batch_cut_twice_on_one_and_on_many_threads() {
    occt_parallel::set_threads(8);
    let read = |text: &str| -> (Shape, Vec<Shape>) {
        let all = occt_topo::brep_tools::read(text).unwrap().shape;
        let mut it = occt_topo::topods::Iterator::new(&all, true, true);
        let plate = it.value().clone();
        it.next();
        let mut tools = Vec::new();
        while it.more() {
            tools.push(it.value().clone());
            it.next();
        }
        (plate, tools)
    };
    for text in [
        include_str!("data/raster_six_sweeps.brep"),
        include_str!("data/raster_two_sweeps_tangent_strip.brep"),
        include_str!("data/dome_seam_pair.brep"),
    ] {
        let runs: Vec<Vec<u64>> = [false, false, true, true]
            .into_iter()
            .map(|parallel| {
                let (plate, tools) = read(text);
                run(Operation::Cut, &plate, &tools, parallel)
            })
            .collect();
        assert!(runs.windows(2).all(|w| w[0] == w[1]));
    }
}

#[test]
fn new_algorithms_follow_the_global_mode() {
    assert!(Options::get_parallel_mode());
    for mode in [false, true] {
        Options::set_parallel_mode(mode);
        assert_eq!(Defeaturing::new().run_parallel(), mode);
        assert_eq!(RemoveFeatures::new().run_parallel(), mode);
    }
}
