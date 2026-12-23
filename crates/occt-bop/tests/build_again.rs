//! `build` after a constructor that has built already, as in OCCT-style code: the work is done once, and done again
//! only when a shape or an option has changed.

use std::panic::{catch_unwind, AssertUnwindSafe};

use occt_bop::{Common, Cut, Fuse, SectionApi};
use occt_gp::Pnt;
use occt_gprop::volume_properties;
use occt_prim::api::MakeBox;
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Builder, Shape, Vertex};

fn block(a: [f64; 3], b: [f64; 3]) -> Shape {
    let (a, b) = (Pnt::new(a[0], a[1], a[2]), Pnt::new(b[0], b[1], b[2]));
    MakeBox::from_corners(&a, &b).solid().unwrap().into_shape()
}

fn volume(s: &Shape) -> f64 {
    volume_properties(s, false, false).unwrap().mass()
}

fn assert_volume(s: &Shape, v: f64) {
    assert!((volume(s) - v).abs() < 1e-9 * v, "{} instead of {v}", volume(s));
}

/// A 10 x 10 x 10 block and a 5 x 5 x 5 one that covers a corner of it.
fn two_blocks() -> (Shape, Shape) {
    (block([0.0; 3], [10.0; 3]), block([5.0; 3], [12.0; 3]))
}

#[test]
fn the_same_job_is_done_once() {
    let (a, b) = two_blocks();
    macro_rules! check {
        ($op:ident, $v:expr) => {
            let mut op = $op::new(a.clone(), b.clone());
            let made = op.shape().clone();
            let faces: Vec<Shape> = Explorer::new(&a, ShapeEnum::Face, ShapeEnum::Shape).collect();
            let history: Vec<Vec<Shape>> = faces.iter().map(|f| op.modified(f).to_vec()).collect();
            op.build();
            assert!(op.is_done());
            assert!(op.shape().is_equal(&made), "the result was made anew");
            assert_eq!(faces.iter().map(|f| op.modified(f).to_vec()).collect::<Vec<_>>(), history);
            assert_volume(op.shape(), $v);
        };
    }
    check!(Cut, 875.0);
    check!(Fuse, 1000.0 + 343.0 - 125.0);
    check!(Common, 125.0);
}

#[test]
fn threads_are_no_reason_to_build_again() {
    let (a, b) = two_blocks();
    let mut cut = Cut::new(a, b);
    let made = cut.shape().clone();
    for parallel in [true, false] {
        cut.inner_mut().set_run_parallel(parallel);
        cut.build();
        assert!(cut.shape().is_equal(&made));
    }
}

#[test]
fn another_option_or_tool_builds_again() {
    let (a, b) = two_blocks();
    let mut cut = Cut::new(a.clone(), b.clone());
    let made = cut.shape().clone();
    cut.inner_mut().set_fuzzy_value(1e-5);
    cut.build();
    assert!(!cut.shape().is_partner(&made));
    assert_volume(cut.shape(), 875.0);

    let made = cut.shape().clone();
    cut.inner_mut().set_tools(vec![block([8.0; 3], [12.0; 3])]);
    cut.build();
    assert!(!cut.shape().is_partner(&made));
    assert_volume(cut.shape(), 992.0);
}

#[test]
fn a_change_inside_a_shape_builds_again() {
    // Another block is put into the compound that the cut was given.
    let (a, b) = two_blocks();
    let all = Builder.make_compound().into_shape();
    Builder.add(&all, &a).unwrap();
    let mut cut = Cut::new(all.clone(), b);
    assert_volume(cut.shape(), 875.0);
    Builder.add(&all, &block([20.0; 3], [22.0; 3])).unwrap();
    cut.build();
    assert_volume(cut.shape(), 883.0);

    // A vertex of the tool gets a larger tolerance.
    let (a, b) = two_blocks();
    let mut cut = Cut::new(a, b.clone());
    let made = cut.shape().clone();
    let v = Vertex::from_shape_unchecked(Explorer::find(&b, ShapeEnum::Vertex).current().clone());
    Builder.update_vertex_tol(&v, 1e-4).unwrap();
    assert_eq!(bt::tolerance_vertex(&v), 1e-4);
    cut.build();
    assert!(!cut.shape().is_partner(&made));
}

#[test]
fn a_locked_argument_builds_again() {
    // It makes the operation non-destructive.
    let (a, b) = two_blocks();
    let mut cut = Cut::new(a.clone(), b);
    let made = cut.shape().clone();
    a.set_locked(true);
    cut.build();
    assert!(!cut.shape().is_partner(&made));
}

#[test]
fn a_change_of_the_result_builds_again() {
    // Whoever has it may change it; `build` makes it as it was.
    let vertices = |s: &Shape| Explorer::new(s, ShapeEnum::Vertex, ShapeEnum::Shape).collect::<Vec<_>>();
    let (a, b) = two_blocks();
    let old = [vertices(&a), vertices(&b)].concat();
    let mut cut = Cut::new(a, b);
    let made = cut.shape().clone();
    // One that the cut has made: the others belong to the blocks too.
    let v = vertices(&made).into_iter().find(|v| !old.iter().any(|o| o.is_partner(v))).unwrap();
    Builder.update_vertex_tol(&Vertex::from_shape_unchecked(v), 0.1).unwrap();
    cut.build();
    assert!(!cut.shape().is_partner(&made));
    assert!(vertices(cut.shape()).into_iter().all(|v| bt::tolerance_vertex(&Vertex::from_shape_unchecked(v)) < 1e-5));
}

#[test]
fn a_section_is_done_once() {
    let (a, b) = two_blocks();
    let mut section = SectionApi::new(a, b.clone(), true);
    let made = section.shape().clone();
    let count = |s: &Shape| Explorer::new(s, ShapeEnum::Edge, ShapeEnum::Shape).count();
    assert_eq!(count(&made), 6);
    section.build();
    assert!(section.shape().is_equal(&made), "the result was made anew");
    section.set_compute_pcurve_on1(false);
    section.build();
    assert!(!section.shape().is_partner(&made));
    let made = section.shape().clone();
    b.set_locked(true);
    section.build();
    assert!(!section.shape().is_partner(&made));
    assert_eq!(count(section.shape()), 6);
}

#[test]
fn a_panic_leaves_nothing_behind() {
    let (a, b) = two_blocks();
    let mut cut = Cut::new(a, b.clone());
    // A tool that nobody can read any more: a thread has panicked while it changed a vertex.
    let broken = block([5.0; 3], [12.0; 3]);
    let vertex = Explorer::find(&broken, ShapeEnum::Vertex).current().tshape().unwrap().clone();
    let changed = std::thread::spawn(move || {
        let _data = vertex.vertex_data_mut();
        panic!("on purpose");
    });
    assert!(changed.join().is_err());
    cut.inner_mut().set_tools(vec![broken]);
    assert!(catch_unwind(AssertUnwindSafe(|| cut.build())).is_err());
    cut.inner_mut().set_tools(vec![b]);
    cut.build();
    assert!(cut.is_done());
    assert_volume(cut.shape(), 875.0);
}

#[test]
fn a_failed_build_stays_failed_until_something_changes() {
    let (a, b) = two_blocks();
    let mut cut = Cut::empty();
    cut.inner_mut().set_arguments(vec![a]);
    cut.build();
    assert!(!cut.is_done() && cut.has_errors());
    cut.build();
    assert!(!cut.is_done() && cut.has_errors());
    cut.inner_mut().set_tools(vec![b]);
    cut.build();
    assert!(cut.is_done() && !cut.has_errors());
    assert_volume(cut.shape(), 875.0);
}
