//! What comes out for an edge and a face does not depend on the edges that the same context has seen before. Threads
//! share the edges of a boolean among them, so otherwise it would depend on which thread was quicker.

use std::sync::Arc;

use occt_brepadaptor::SurfaceAdaptor;
use occt_brepbuilder::{make_face, MakeEdge, MakeFace};
use occt_extrema2::bnd_surface::surface_box;
use occt_geom::{
    BSplineCurve, BSplineSurface, BezierSurface, Curve, GeomAdaptorSurface, HSurface, OffsetSurface, Surface, SurfaceOfLinearExtrusion,
    SurfaceOfRevolution,
};
use occt_gp::{Ax1, Ax3, Cone, Cylinder, Dir, Pln, Pnt, Sphere, Torus};
use occt_inttools::{Context, EdgeFace, Range};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Explorer, Face, ShapeEnum, Vertex};

/// Numbers that look random and are the same every time.
struct Dice(u64);

impl Dice {
    fn roll(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

const KNOTS: [f64; 4] = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
const MULTS: [i32; 4] = [4, 1, 1, 4];

/// The height of the waves at x and y, both from 0 to 10.
fn wave(x: f64, y: f64) -> f64 {
    1.5 * (0.7 * x).sin() * (0.5 * y).cos()
}

fn wavy_surface() -> HSurface {
    let pole = |i, j| Pnt::new(2.0 * i as f64, 2.0 * j as f64, wave(2.0 * i as f64, 2.0 * j as f64));
    let poles: Vec<Pnt> = (0..36).map(|k| pole(k / 6, k % 6)).collect();
    let s = BSplineSurface::new(&poles, 6, &KNOTS, &KNOTS, &MULTS, &MULTS, 3, 3, false, false).unwrap();
    Arc::new(Surface::BSpline(s))
}

/// A line of the waves, moved along y.
fn corrugated_surface() -> HSurface {
    let poles = (0..6).map(|i| Pnt::new(2.0 * i as f64, 0.0, wave(2.0 * i as f64, 0.0))).collect();
    let line = BSplineCurve::new(poles, KNOTS.to_vec(), MULTS.to_vec(), 3, false).unwrap();
    Arc::new(Surface::LinearExtrusion(SurfaceOfLinearExtrusion::new(Arc::new(Curve::BSpline(line)), Dir::DY)))
}

/// Lines through the face and along it, with the tolerances of an imported part or one that was cut before.
fn lines(seed: u64) -> Vec<Edge> {
    let mut dice = Dice(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1);
    for _ in 0..5 {
        dice.roll();
    }
    let line = |i: usize| {
        let mut end = |z: f64| {
            let (x, y) = (0.5 + 9.0 * dice.roll(), 0.5 + 9.0 * dice.roll());
            Pnt::new(x, y, if i.is_multiple_of(2) { 1.4 * (dice.roll() - 0.5) } else { z })
        };
        let (a, b) = (end(-3.0), end(3.0));
        let e = MakeEdge::from_points(&a, &b).unwrap().edge().unwrap().clone();
        let tolerance = [1e-7, 1e-3, 1e-5, 2e-2, 1e-4, 1e-1][i % 6];
        Builder.update_edge_tol(&e, tolerance).unwrap();
        for v in Explorer::new(e.as_shape(), ShapeEnum::Vertex, ShapeEnum::Shape) {
            Builder.update_vertex_tol(&Vertex::from_shape_unchecked(v), tolerance).unwrap();
        }
        e
    };
    (0..24).map(line).collect()
}

/// The parameters on the edge of all common parts.
fn common_parts(e: &Edge, f: &Face, context: &mut Context) -> Vec<[f64; 3]> {
    let mut both = EdgeFace::new();
    both.set_edge(e.clone());
    both.set_face(f.clone());
    let (first, last) = bt::range(e);
    both.set_range(Range::new(first, last));
    both.perform(context).unwrap();
    assert!(both.is_done());
    let parts = both.common_parts().iter();
    parts.map(|c| (c.range1_bounds(), c.vertex_parameter1())).map(|((a, b), v)| [a, b, v]).collect()
}

#[test]
fn an_edge_comes_out_the_same_after_other_edges() {
    let wavy = MakeFace::surface(&wavy_surface(), 1e-7).unwrap();
    let corrugated = MakeFace::surface_bounds(&corrugated_surface(), 0.0, 1.0, 0.0, 10.0, 1e-7).unwrap();
    for (name, face) in [("wavy", wavy), ("corrugated", corrugated)] {
        let face = face.face_result().unwrap();
        let mut parts = 0;
        // With the boxes as the first edge needed them, one line of each of these came out different on the wavy face.
        for seed in [5, 62, 67, 72, 75, 82] {
            let mut context = Context::new();
            for (i, e) in lines(seed).iter().enumerate() {
                let alone = common_parts(e, face, &mut Context::new());
                assert_eq!(common_parts(e, face, &mut context), alone, "line {i} of {seed}, {name} face");
                parts += alone.len();
            }
        }
        assert!(parts > 100, "only {parts} common parts with the {name} face");
    }
}

/// The boxes of a face are kept without a tolerance and enlarged when they are used. That gives the same as to ask for
/// them with the tolerance.
#[test]
fn a_box_takes_the_tolerance_last() {
    let ax = Ax3::new(Pnt::new(1.0, -2.0, 0.5), Dir::new(0.2, 0.3, 1.0).unwrap(), Dir::DX).unwrap();
    let Surface::LinearExtrusion(corrugated) = &*corrugated_surface() else { unreachable!() };
    let bezier: Vec<Pnt> = (0..12).map(|k| Pnt::new((k / 4) as f64, (k % 4) as f64, ((k * k) % 5) as f64)).collect();
    let bezier = BezierSurface::new(&bezier, 4).unwrap();
    let surfaces = [
        make_face::plane(&Pln::new(ax)),
        make_face::cylinder(&Cylinder::new(ax, 3.0).unwrap()),
        make_face::cone(&Cone::new(ax, 0.4, 2.0).unwrap()),
        make_face::sphere(&Sphere::new(ax, 3.0).unwrap()),
        make_face::torus(&Torus::new(ax, 4.0, 1.0).unwrap()),
        Arc::new(Surface::Bezier(bezier)),
        wavy_surface(),
        corrugated_surface(),
        Arc::new(Surface::Revolution(SurfaceOfRevolution::new(corrugated.basis_curve().clone(), &Ax1::new(Pnt::new(0.0, 0.0, -9.0), Dir::DX)))),
        Arc::new(Surface::Offset(OffsetSurface::new(wavy_surface(), 0.3, false).unwrap())),
    ];
    let mut dice = Dice(9);
    for s in surfaces {
        let s = SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&s).unwrap());
        for _ in 0..40 {
            let [u1, v1, du, dv] = [(); 4].map(|_| 0.05 + 0.45 * dice.roll());
            let size = |tolerance| surface_box(&s, u1, u1 + du, v1, v1 + dv, tolerance).unwrap();
            for tolerance in [1e-7, 1e-3, 0.4, 20.0] {
                let mut enlarged = size(0.0);
                enlarged.enlarge(tolerance);
                assert_eq!(enlarged, size(tolerance), "{:?}", s.get_type());
            }
        }
    }
}
