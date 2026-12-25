//! A solid whose face carries an internal edge (a Boolean leaves such edges dangling inside a
//! face, as OCCT does) is written to STEP without it: the face bounds hold only the edges that
//! bound, each used by two faces, and the solid reads back closed with its volume. (The edge here
//! floats free inside its face, which BRepCheck, OCCT's too, does not accept; Booleans leave them
//! hanging from a vertex of the boundary. A solid with such edges, valid, round-trips in
//! occt-solidsweep's tests.)
//!
//! Also: the file's uncertainty carries the largest edge tolerance, and the reader starts edges
//! and vertices from it.

use occt_brepbuilder::MakeEdge;
use occt_gp::Pnt;
use occt_gprop::volume_properties;
use occt_io::{read_step, write_step};
use occt_prim::api::MakeBox;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Builder;
use occt_topo::{Face, Orientation, Shape, ShapeEnum};

fn closed(s: &Shape) -> bool {
    let mut ex = Explorer::find(s, ShapeEnum::Shell);
    let mut n = 0;
    while ex.more() {
        if !occt_topo::brep::tool::is_closed(ex.current()) {
            return false;
        }
        n += 1;
        ex.next();
    }
    n > 0
}

/// How many ORIENTED_EDGEs use each EDGE_CURVE of a STEP text.
fn edge_uses(step: &str) -> Vec<usize> {
    let mut uses: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
    for line in step.lines() {
        if let Some(i) = line.find("EDGE_CURVE(") {
            if line.contains("ORIENTED_EDGE") {
                continue;
            }
            let id = line[..i].trim().trim_end_matches('=').trim();
            uses.entry(id).or_insert(0);
        }
    }
    for line in step.lines() {
        if let Some(i) = line.find("ORIENTED_EDGE('',*,*,") {
            let rest = &line[i + "ORIENTED_EDGE('',*,*,".len()..];
            let id = rest.split(',').next().unwrap().trim();
            if let Some(n) = uses.get_mut(id) {
                *n += 1;
            }
        }
    }
    uses.into_values().collect()
}

#[test]
fn internal_edges_are_left_out_of_the_face_bounds() {
    let cube = MakeBox::new(4.0, 3.0, 2.0).solid().unwrap().into_shape();
    let b = Builder;
    let shell = b.make_shell().into_shape();
    let mut ex = Explorer::find(&cube, ShapeEnum::Face);
    let mut first = true;
    while ex.more() {
        let f = Face::from_shape_unchecked(ex.current().clone());
        ex.next();
        if first {
            // the bottom face (z = 0) gets a wire of one internal edge, dangling inside it
            first = false;
            let inner = MakeEdge::from_points(&Pnt::new(1.0, 1.0, 0.0), &Pnt::new(2.0, 1.5, 0.0))
                .unwrap()
                .edge()
                .unwrap()
                .clone();
            let w = b.make_wire();
            b.add(
                w.as_shape(),
                &inner.as_shape().oriented(Orientation::Internal),
            )
            .unwrap();
            // the same face, on its surface and with its wires, plus the internal one
            let (surf, loc) = occt_topo::brep::tool::surface(&f);
            let nf = b.make_face_loc(surf, &loc, occt_topo::brep::tool::tolerance_face(&f));
            let fwd = f.as_shape().oriented(Orientation::Forward);
            let mut it = occt_topo::topods::Iterator::of(&fwd);
            while it.more() {
                b.add(nf.as_shape(), it.value()).unwrap();
                it.next();
            }
            if std::env::var_os("TMPNOW").is_none() {
                b.add(nf.as_shape(), w.as_shape()).unwrap();
            }
            b.add(&shell, &nf.as_shape().oriented(f.as_shape().orientation()))
                .unwrap();
        } else {
            b.add(&shell, f.as_shape()).unwrap();
        }
    }
    let solid = b.make_solid().into_shape();
    b.add(&solid, &shell).unwrap();
    let step = write_step(&solid, "box with an internal edge").unwrap();
    // every edge written is used by two face bounds
    assert!(
        edge_uses(&step).iter().all(|&n| n == 2),
        "{:?}",
        edge_uses(&step)
    );
    let back = read_step(step.as_bytes()).unwrap();
    assert!(closed(&back.shape), "the solid read back");
    let v = volume_properties(&back.shape, false, false).unwrap().mass();
    assert!((v - 24.0).abs() < 1e-9, "volume {v}");
}

#[test]
fn the_largest_edge_tolerance_travels_as_the_files_uncertainty() {
    let cube = MakeBox::new(4.0, 3.0, 2.0).solid().unwrap().into_shape();
    let mut ex = Explorer::find(&cube, ShapeEnum::Edge);
    let e = occt_topo::Edge::from_shape_unchecked(ex.current().clone());
    Builder.update_edge_tol(&e, 2.5e-5).unwrap();
    ex.next();
    let step = write_step(&cube, "box with a wide edge").unwrap();
    assert!(
        step.contains("LENGTH_MEASURE(2.5E-5)"),
        "{}",
        step.lines().find(|l| l.contains("UNCERTAINTY")).unwrap()
    );
    let back = read_step(step.as_bytes()).unwrap();
    let mut ex = Explorer::find(&back.shape, ShapeEnum::Edge);
    while ex.more() {
        let e = occt_topo::Edge::from_shape_unchecked(ex.current().clone());
        assert!(occt_topo::brep::tool::tolerance_edge(&e) >= 2.5e-5);
        ex.next();
    }
}
