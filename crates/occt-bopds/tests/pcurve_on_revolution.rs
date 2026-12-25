//! An edge projected onto a surface of revolution near the parallel along which the surface is singular.
//!
//! The face is the seam circle of a ball-end cutter (radius 4, centred 44 from the trunnion axis, in the plane
//! normal to the radial direction) swung about that axis: its tangent runs along the turning direction at
//! v = pi/2 and 3 pi/2, so dS/du and dS/dv are parallel along those two parallels. The edge is an arc of a
//! circle of radius 44 about another axis, starting on one of the singular parallels; the whole face and the
//! arc lie on the sphere of radius sqrt(44^2 + 4^2), so the arc is on the face. OCCT 8.0.2's projection loses
//! itself there and returns a pcurve 8.0 away from the arc (the same in BOPTools_AlgoTools2D::Make2D);
//! projecting through the meridian finds it to 1e-5.
use std::sync::Arc;

use occt_bopds::boptools::algo_tools_2d::AlgoTools2D;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{Circle, Curve, GeomCurve, GeomSurface, HCurve, Surface};
use occt_gp::{Ax2, Dir, Pnt};
use occt_topo::{Face, ShapeEnum};

fn swung_seam_face() -> Face {
    let text = include_str!("data/swung_seam_piece.brep");
    let s = occt_topo::brep_tools::read(text).expect("brep").shape;
    let mut ex = occt_topo::Explorer::new(&s, ShapeEnum::Face, ShapeEnum::Shape);
    while ex.more() {
        let f = Face::from_shape_unchecked(ex.current().clone());
        if let (Some(su), _) = occt_topo::brep::tool::surface(&f) {
            if matches!(su.as_ref(), Surface::Revolution(_)) {
                return f;
            }
        }
        ex.next();
    }
    panic!("no surface of revolution in the piece");
}

#[test]
fn arc_from_the_singular_parallel_projects_onto_the_face() {
    let face = swung_seam_face();
    let ax = Ax2::new(
        Pnt::new(0.0, -4.0, 0.0),
        Dir::new(0.0, -1.0, 0.0).unwrap(),
        Dir::new(0.998_629_534_754_573_9, 0.0, 0.052_335_956_242_943_966).unwrap(),
    )
    .unwrap();
    let c: HCurve = Arc::new(Curve::Circle(Circle::new(ax, 44.0).unwrap()));
    let (t1, t2) = (1.145_215_587_557_071_5, 1.147_030_969_647_27);
    let edge = occt_brepbuilder::MakeEdge::curve_params(&c, t1, t2)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let mut ctx = occt_inttools::Context::new();
    let (pc, f, l, tol) = AlgoTools2D::curve_on_surface(&edge, &face, &mut ctx).expect("pcurve");
    assert!(tol < 1.0e-4, "pcurve tolerance {tol:e}");
    // The pcurve's points are on the arc, checked independently of the tolerance computation.
    let (surf, _) = occt_topo::brep::tool::surface(&face);
    let surf = surf.unwrap();
    for k in 0..=20 {
        let t = f + (l - f) * k as f64 / 20.0;
        let uv = pc.value(t).unwrap();
        let d = surf
            .value(uv.x(), uv.y())
            .unwrap()
            .distance(&c.value(t).unwrap());
        assert!(d < 1.0e-4, "at {t}: {d:e} off the arc");
    }
}
