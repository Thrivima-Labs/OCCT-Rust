//! FaceFace on the ball-swept cylinders of two consecutive moves of a ball-end mill (a raster pass,
//! 50 -> 45 -> 40 along x with the height changing). The cylinders have equal radii and axes that meet at
//! the joint, so they cross in an ellipse through the corners where each one's end meets its side
//! generators, and they touch there. The roots found on a side generator at the corner, where it touches
//! the other cylinder, lie 3.6e-6 from the corner vertex; OCCT 8.0.2 put both on the ellipse, which came
//! out in four pieces, two of them 1.2e-6 long, and the boolean of the two moves lost its joint. The root
//! is the corner's contact and the ellipse ends there (departure, docs/STATUS.md).

use occt_geom::GeomCurve;
use occt_inttools::{Context, FaceFace};
use occt_topo::{Face, Shape, ShapeEnum};

#[test]
fn ellipse_through_the_tangent_corners_has_no_micro_pieces() {
    let pair: Shape =
        occt_topo::brep_tools::read(include_str!("data/ball_sweeps_joint_cylinders.brep"))
            .unwrap()
            .shape;
    let mut it = occt_topo::topods::Iterator::new(&pair, true, true);
    let f1 = Face::from_shape_unchecked(it.value().clone());
    it.next();
    let f2 = Face::from_shape_unchecked(it.value().clone());
    let mut ctx = Context::new();
    let mut ff = FaceFace::new();
    ff.set_parameters(true, true, true, 1e-7);
    ff.perform(&f1, &f2, &mut ctx).unwrap();
    assert!(ff.is_done());
    let lines = ff.lines().unwrap();
    assert_eq!(lines.len(), 2, "the ellipse's two arcs inside both faces");
    // the corners of the faces at the joint
    let mut corners = Vec::new();
    for f in [&f1, &f2] {
        let mut ex = occt_topo::top_exp::Explorer::find(f.as_shape(), ShapeEnum::Vertex);
        while ex.more() {
            let v = occt_topo::topods::vertex(ex.current()).unwrap();
            corners.push(occt_topo::brep::tool::pnt(&v));
            ex.next();
        }
    }
    for c in lines {
        let g = c.curve().unwrap();
        let (a, b) = (g.first_parameter(), g.last_parameter());
        assert!(b - a > 1.0, "a piece of parameter length {:e}", b - a);
        // each arc ends at a corner, to the faces' tolerance
        let near = |p: occt_gp::Pnt| {
            corners
                .iter()
                .map(|q| q.distance(&p))
                .fold(f64::MAX, f64::min)
        };
        let d = near(g.value(a).unwrap()).min(near(g.value(b).unwrap()));
        assert!(d < 1e-6, "an end {d:e} from the nearest corner");
    }
}
