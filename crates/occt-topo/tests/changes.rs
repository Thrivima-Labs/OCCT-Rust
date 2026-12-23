//! `changes` and `Shape::changed_since`: every change in place counts, whoever makes it, and nothing else does.

use occt_gp::Pnt;
use occt_topo::topods::{changes, Builder, Shape};
use occt_topo::Location;

/// A compound of two edges that share a vertex, and that vertex.
fn corner() -> (Shape, Shape) {
    let b = Builder;
    let v = |x: f64| b.make_vertex(&Pnt::new(x, 0.0, 0.0), 1e-7).into_shape();
    let (v0, v1, v2) = (v(0.0), v(1.0), v(2.0));
    let (e1, e2) = (b.make_edge_empty().into_shape(), b.make_edge_empty().into_shape());
    for (e, p, q) in [(&e1, &v0, &v1), (&e2, &v1, &v2)] {
        b.add(e, p).unwrap();
        b.add(e, &q.reversed()).unwrap();
    }
    let c = b.make_compound().into_shape();
    b.add(&c, &e1).unwrap();
    b.add(&c, &e2).unwrap();
    (c, v1)
}

#[test]
fn every_change_in_place_counts() {
    let (c, shared) = corner();
    let mut n = changes();
    let mut counts = |what: &str| {
        assert!(c.changed_since(n), "{what} was not counted");
        n = changes();
        assert!(!c.changed_since(n));
    };
    let v = occt_topo::Vertex::from_shape_unchecked(shared.clone());
    Builder.update_vertex_tol(&v, 1e-3).unwrap();
    counts("a larger tolerance, through another handle on the vertex,");
    let e = occt_topo::Edge::from_shape_unchecked(c.tshape().unwrap().children()[0].clone());
    Builder.update_edge_tol(&e, 1e-3).unwrap();
    counts("a larger tolerance of an edge");
    Builder.remove(&c, e.as_shape()).unwrap();
    counts("a child less");
    Builder.add(&c, e.as_shape()).unwrap();
    counts("a child more");
    Builder.add(&c, &shared).unwrap();
    counts("a child that is in it already");
    c.set_closed(true);
    counts("a flag");
    shared.set_locked(true);
    counts("a lock on a vertex");
}

#[test]
fn a_change_counts_when_it_is_made() {
    // Not when it begins: who looks at the shape until then still sees what it was.
    let (c, shared) = corner();
    let mut data = shared.tshape().unwrap().vertex_data_mut().unwrap();
    let n = changes();
    data.tolerance = 1e-3;
    assert!(!c.changed_since(n));
    drop(data);
    assert!(c.changed_since(n));
}

#[test]
fn flags_set_by_two_threads_do_not_undo_each_other() {
    let (c, _) = corner();
    let toggle = |set: fn(&Shape, bool), get: fn(&Shape) -> bool| {
        for i in 0..50_000 {
            set(&c, i % 2 == 0);
            assert_eq!(get(&c), i % 2 == 0);
        }
    };
    std::thread::scope(|scope| {
        scope.spawn(|| toggle(Shape::set_closed, Shape::closed));
        scope.spawn(|| toggle(Shape::set_infinite, Shape::infinite));
    });
}

#[test]
fn nothing_else_counts() {
    let (c, _) = corner();
    let n = changes();
    assert!(!Shape::default().changed_since(0));
    // Handles on the shape are not the shape.
    let mut other = c.reversed();
    other.move_(&Location::default());
    assert!(!other.changed_since(n));
    // Notes about how it is used, and a flag set to what it is already.
    c.set_checked(true);
    c.set_free(true);
    c.set_locked(false);
    c.set_closed(c.closed());
    assert!(!c.changed_since(n));
    // Changes to something that is no part of it.
    let (d, _) = corner();
    d.set_closed(true);
    assert!(d.changed_since(n) && !c.changed_since(n));
}
