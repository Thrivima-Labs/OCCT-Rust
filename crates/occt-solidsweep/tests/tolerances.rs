//! The tolerances a swept solid carries are honest: every edge's 3D curve lies within the edge's
//! tolerance of each of its pcurves on its surfaces, measured far more densely than `BRepCheck`
//! samples (it takes 23 points and misses peaks between them). Under-stated tolerances leave a
//! Boolean downstream working with gaps it was not told of.

use occt_bop::Fuse;
use occt_brepadaptor::BRepAdaptorCurve;
use occt_gp::{Ax1, Ax2, Dir, Pnt, Vec3};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_solidsweep::{sweep_cut, sweep_solid, sweep_within, Motion};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Edge, Face, Orientation, Shape, ShapeEnum};
use std::f64::consts::PI;

/// The largest ratio, over every edge side of `s`, of the deviation between the 3D curve and the
/// curve on the surface (4000 points) to the edge's tolerance.
fn worst_deviation_over_tolerance(s: &Shape) -> f64 {
    let mut worst = 0.0f64;
    let mut fx = Explorer::find(s, ShapeEnum::Face);
    while fx.more() {
        let f = Face::from_shape_unchecked(fx.current().clone());
        fx.next();
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            if bt::degenerated(&e) {
                continue;
            }
            let mut sides = vec![e.clone()];
            if bt::is_closed_on_face(&e, &f) {
                sides.push(Edge::from_shape_unchecked(
                    e.as_shape().oriented(Orientation::Reversed),
                ));
                sides.push(Edge::from_shape_unchecked(
                    e.as_shape().oriented(Orientation::Forward),
                ));
            }
            let c3 = BRepAdaptorCurve::new(&e).unwrap();
            let (a, z) = (c3.first_parameter(), c3.last_parameter());
            for side in &sides {
                let cs = BRepAdaptorCurve::on_face(side, &f).unwrap();
                let mut dev = 0.0f64;
                for i in 0..=4000 {
                    let t = a + (z - a) * i as f64 / 4000.0;
                    dev = dev.max(c3.d0(t).unwrap().distance(&cs.d0(t).unwrap()));
                }
                worst = worst.max(dev / bt::tolerance_edge(&e));
            }
        }
    }
    worst
}

fn fuse(a: Shape, b: Shape) -> Shape {
    let mut f = Fuse::new(a, b);
    f.build();
    assert!(f.is_done() && !f.has_errors());
    f.shape().clone()
}

fn valid(s: &Shape) -> bool {
    occt_check::Analyzer::new(s, true)
        .unwrap()
        .is_valid_shape()
        .unwrap()
}

/// A bull-nose mill swung partway: its round is a torus whose characteristic curves and sweeps
/// are fitted, and whose fits' deviations from their pcurves ran up to 3.6 times the tolerances
/// the edges carried.
#[test]
fn bull_nose_swung_partway_carries_honest_tolerances() {
    let (c, rr, corner, h) = (10.0, 1.0, 0.3, 0.7);
    let z0 = -0.5;
    let at = |z: f64| Ax2::from_pnt_dir(Pnt::new(c, 0.0, z), Dir::DZ);
    let shank = MakeOneAxis::cylinder_axes(at(z0 + corner), rr, h)
        .solid()
        .unwrap()
        .into_shape();
    let end = MakeOneAxis::cylinder_axes(at(z0), rr - corner, corner)
        .solid()
        .unwrap()
        .into_shape();
    let round = MakeOneAxis::torus_axes(at(z0 + corner), rr - corner, corner)
        .solid()
        .unwrap()
        .into_shape();
    let tool = fuse(fuse(shank, end), round);
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let s = sweep_solid(&tool, &Motion::turn(axis), 0.0, 170f64.to_radians()).unwrap();
    let w = worst_deviation_over_tolerance(&s);
    eprintln!("bull nose swung: worst deviation / tolerance {w:.3}");
    assert!(w <= 1.0, "an edge deviates {w:.3} times its tolerance");
}

/// A drum lying 2e-6° off edge-on to a slide that pushes it through a plate: the ends of its
/// shadow are half-ellipses 5e-8 wide. With honest tolerances on those slivers the swept solid
/// passes the B-rep check and the cut is built (it was refused as unorientable), within the
/// edges' tolerance of the closed form.
#[test]
fn drum_a_hair_off_edge_on_pushed_through_a_plate() {
    let (rho, len, h, off_deg) = (1.5, 4.0, 2.0, 2e-6f64);
    let lean = (90.0 - off_deg).to_radians();
    let axis = Dir::new(lean.sin(), 0.0, lean.cos()).unwrap();
    let drum =
        MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(-2.0, 0.0, -4.0), axis), rho, len)
            .solid()
            .unwrap()
            .into_shape();
    let plate = MakeBox::from_corners(&Pnt::new(-6.0, -3.0, 0.0), &Pnt::new(6.0, 3.0, h))
        .solid()
        .unwrap()
        .into_shape();
    let motion = Motion::slide(Vec3::new(0.0, 0.0, 10.0));
    let prism = sweep_within(&plate, &drum, &motion, 0.0, 1.0).unwrap();
    let w = worst_deviation_over_tolerance(&prism);
    assert!(w <= 1.0, "an edge deviates {w:.3} times its tolerance");
    let cut = sweep_cut(&plate, &drum, &motion, 0.0, 1.0).unwrap();
    assert!(valid(&cut));
    // the shadow along the slide: a 2ρ-wide strip of length L·sin(lean) and two half-ellipses
    // of half-widths ρ and ρ·cos(lean)
    let off = off_deg.to_radians();
    let expected = 12.0 * 6.0 * h - h * (2.0 * rho * len * off.cos() + PI * rho * rho * off.sin());
    let v = occt_gprop::volume_properties_eps(&cut, 1e-10, false, false)
        .unwrap()
        .0
        .mass();
    let tol = bt::tolerance_edge(&{
        let mut ex = Explorer::find(&prism, ShapeEnum::Edge);
        let mut worst = Edge::from_shape_unchecked(ex.current().clone());
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            if bt::tolerance_edge(&e) > bt::tolerance_edge(&worst) {
                worst = e;
            }
            ex.next();
        }
        worst
    });
    eprintln!("drum a hair off edge-on: cut {v} vs {expected}, largest edge tolerance {tol:e}");
    // within the largest tolerance times the area the slide sweeps (the shadow's boundary times
    // the plate's thickness)
    let boundary = 2.0 * len + 2.0 * PI * rho;
    assert!(
        (v - expected).abs() <= tol * boundary * h,
        "{v} vs {expected}"
    );
}
