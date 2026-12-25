//! Faces turning about one axis where one is a surface of revolution whose basis curve leaves the meridian
//! plane: its meridian is fitted, and the faces meet along parallels (`coaxial`).

use occt_geom::Curve;
use occt_inttools::{Context, FaceFace};
use occt_topo::{Face, Shape};

fn faces(text: &str) -> (Face, Face) {
    let pair: Shape = occt_topo::brep_tools::read(text).unwrap().shape;
    let mut it = occt_topo::topods::Iterator::new(&pair, true, true);
    let f1 = Face::from_shape_unchecked(it.value().clone());
    it.next();
    let f2 = Face::from_shape_unchecked(it.value().clone());
    (f1, f2)
}

/// From the five-axis dome (brep-bench cnc/five-axis-dome), cut in sequence: a torus face (R 44, r 4, the
/// inner upper quarter of its tube) left by a ball-end pass, and the face a later pass's tool sweeps with
/// the seam circle between its ball and its shank (a circle of radius 4 square to the radius, 44 from
/// the axis) turned about the same axis. The two meet only along the circle rho = 44, h = 4 that bounds
/// both, where they are tangent. OCCT 8.0.2 walks the tangency and returns eight curves, five of them
/// out of tolerance by 0.02 to 21.6 mm; the boolean then merged a dozen vertices into one of tolerance 58.
#[test]
fn torus_and_swung_seam_meet_on_their_common_parallel() {
    let (f1, f2) = faces(include_str!("data/dome_torus_and_swung_seam.brep"));
    let mut ctx = Context::new();
    let mut ff = FaceFace::new();
    ff.set_parameters(true, true, true, 1e-7);
    ff.perform(&f1, &f2, &mut ctx).unwrap();
    assert!(ff.is_done());
    let lines = ff.lines().unwrap();
    assert_eq!(lines.len(), 1, "one parallel");
    assert!(
        lines[0].tolerance() <= 1e-9,
        "tolerance {}",
        lines[0].tolerance()
    );
    let c = lines[0].curve().unwrap();
    let Curve::Trimmed(t) = c.as_ref() else {
        panic!("not a trimmed curve: {c:?}")
    };
    let Curve::Circle(circle) = t.basis_curve().as_ref() else {
        panic!("not a circle")
    };
    let g = circle.circ();
    assert!((g.radius() - 44.0).abs() <= 1e-9, "radius {}", g.radius());
    // The common axis runs through the origin along (0.2079, -0.9781, 0): the circle sits 4 along it.
    let o = g.location();
    let h = (o.x() * o.x() + o.y() * o.y() + o.z() * o.z()).sqrt();
    assert!((h - 4.0).abs() <= 1e-9, "height {h}");
}
