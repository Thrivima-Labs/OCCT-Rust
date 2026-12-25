//! `brep_write::write_exact` reads back bit for bit: the text written again is the same (up to the
//! sign of a zero in an axis direction), and every vertex point, edge range and tolerance read back
//! is the same double. `write` (OCCT's own
//! format, 15 figures for the topology's numbers) does not carry 2π a few ulps off.

use occt_gp::{Ax1, Ax2, Dir, Pnt, Trsf, Vec3};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_shapediff::{brep_write, read_text};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Edge, Location, Shape, ShapeEnum, Vertex};

/// Every number the topology carries, in exploration order, as bits.
fn numbers(s: &Shape) -> Vec<u64> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(s, ShapeEnum::Vertex);
    while ex.more() {
        let v = Vertex::from_shape_unchecked(ex.current().clone());
        let p = bt::pnt(&v);
        out.extend([p.x(), p.y(), p.z(), bt::tolerance_vertex(&v)].map(f64::to_bits));
        ex.next();
    }
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        let (a, b) = bt::range(&e);
        out.extend([a, b, bt::tolerance_edge(&e)].map(f64::to_bits));
        ex.next();
    }
    out
}

/// The text's numbers, with `-0` as `0`: the reader rebuilds an axis's directions from two of
/// them, as OCCT's does, and a zero component can come back with the other sign (an equal value).
fn unsigned_zeros(text: &str) -> Vec<String> {
    text.split_whitespace()
        .map(|w| {
            if w == "-0" {
                "0".to_string()
            } else {
                w.to_string()
            }
        })
        .collect()
}

fn shapes() -> Vec<(&'static str, Shape)> {
    let at = Ax2::from_pnt_dir(Pnt::new(10.0, 0.0, 0.0), Dir::DZ);
    let torus = MakeOneAxis::torus_axes(at, 1.0, 0.4)
        .solid()
        .unwrap()
        .into_shape();
    // the torus with its edges' ranges a few ulps past 2π
    let two_pi = 2.0 * std::f64::consts::PI;
    let off = MakeOneAxis::torus_axes(at, 1.0, 0.4)
        .solid()
        .unwrap()
        .into_shape();
    let mut ex = Explorer::find(&off, ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        let last = f64::from_bits(two_pi.to_bits() + 4);
        occt_topo::topods::Builder
            .range(&e, 0.0, last, false)
            .unwrap();
        ex.next();
    }
    let mut t = Trsf::new();
    t.set_rotation(
        &Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ),
        (-140f64).to_radians(),
    );
    let mut t2 = Trsf::new();
    t2.set_translation(&Vec3::new(0.1, 1.0 / 3.0, -2.0f64.sqrt()));
    let boxed = MakeBox::from_corners(
        &Pnt::new(-0.3, 1.0 / 7.0, 0.0),
        &Pnt::new(4.0, 3.1, 2.0f64.sqrt()),
    )
    .solid()
    .unwrap()
    .into_shape();
    vec![
        ("box", boxed.clone()),
        ("box moved", boxed.located(Location::new(&t2))),
        (
            "cylinder",
            MakeOneAxis::cylinder(1.0 / 3.0, 2.0)
                .solid()
                .unwrap()
                .into_shape(),
        ),
        (
            "cone",
            MakeOneAxis::cone(1.0, 0.1, 3.0)
                .unwrap()
                .solid()
                .unwrap()
                .into_shape(),
        ),
        (
            "sphere",
            MakeOneAxis::sphere(std::f64::consts::E)
                .solid()
                .unwrap()
                .into_shape(),
        ),
        ("torus", torus.clone()),
        ("torus turned", torus.located(Location::new(&t))),
        ("torus with its ranges 4 ulps past 2π", off),
    ]
}

#[test]
fn every_number_reads_back_bit_for_bit() {
    for (what, s) in shapes() {
        let text = brep_write::write_exact(&s);
        let back = read_text(&text).unwrap();
        assert_eq!(
            unsigned_zeros(&brep_write::write_exact(&back)),
            unsigned_zeros(&text),
            "{what}: the text written again differs"
        );
        assert_eq!(
            numbers(&back),
            numbers(&s),
            "{what}: a number read back differs"
        );
    }
}

#[test]
fn occts_format_rounds_the_ranges() {
    let (_, off) = shapes().pop().unwrap();
    let back = read_text(&brep_write::write(&off)).unwrap();
    assert_ne!(numbers(&back), numbers(&off));
}
