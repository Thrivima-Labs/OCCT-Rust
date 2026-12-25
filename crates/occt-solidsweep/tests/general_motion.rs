//! The general route: motions whose twist changes as they run, against closed forms.

use occt_geom::{BezierCurve, Curve, GeomCurve, HCurve};
use occt_gp::{Ax1, Dir, Pnt, Vec3};
use occt_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::MakeOneAxis;
use occt_solidsweep::{
    general_cuts, sweep_solid_general, Composed, PathMotion, PathOrientation, Steady,
};
use occt_topo::Shape;
use std::f64::consts::PI;
use std::sync::Arc;

fn vol(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-10, false, false)
        .unwrap()
        .0
        .mass()
}
fn area(s: &Shape) -> f64 {
    surface_properties_eps(s, 1e-10, false).unwrap().0.mass()
}
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// Length of the trochoid c(t) = (5 cos πt + 25t, 5 sin πt, 0), t in [0, 1], by Gauss–Legendre.
fn trochoid_length() -> f64 {
    let f = |t: f64| (625.0 - 250.0 * PI * (PI * t).sin() + 25.0 * PI * PI).sqrt();
    let (n, mut s) = (2000, 0.0);
    let g = [-0.577_350_269_189_625_8, 0.577_350_269_189_625_8];
    for i in 0..n {
        let (a, b) = (i as f64 / n as f64, (i + 1) as f64 / n as f64);
        for x in g {
            s += 0.5 * (b - a) * f(0.5 * (a + b) + 0.5 * (b - a) * x);
        }
    }
    s
}

/// A ball on an arm, turned half a turn about z as the axis slides along x: a rolling motion,
/// not a screw. Its centre runs a curtate trochoid tighter nowhere than 1.75, so the sweep is the
/// tube of radius 1 about that path with a half ball at each end.
#[test]
fn ball_turned_while_slid_is_a_tube_round_a_trochoid() {
    let ball = MakeOneAxis::sphere_center(Pnt::new(5.0, 0.0, 0.0), 1.0)
        .solid()
        .unwrap()
        .into_shape();
    let z = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let m = Composed::new().then(Steady::Turn { axis: z }, PI).then(
        Steady::Slide {
            direction: Vec3::new(25.0, 0.0, 0.0),
        },
        1.0,
    );
    let t = std::time::Instant::now();
    let s = sweep_solid_general(&ball, &m, 0.0, 1.0).unwrap_or_else(|e| panic!("{e}"));
    eprintln!("ball turned while slid {:?}", t.elapsed());
    let l = trochoid_length();
    let (ve, ae) = (PI * l + 4.0 * PI / 3.0, 2.0 * PI * l + 4.0 * PI);
    let (v, a) = (vol(&s), area(&s));
    eprintln!(
        "ball turned while slid: volume {v} vs {ve} ({:.2e}); area {a} vs {ae} ({:.2e})",
        rel(v, ve),
        rel(a, ae)
    );
    assert!(rel(v, ve) < 1e-7 && rel(a, ae) < 1e-7);
}

/// A ball whose centre rides a cubic Bézier curve, the frame turning with the curve's tangent:
/// the sweep is the tube of radius 1 about the curve (which bends nowhere tighter than 7.5)
/// with a half ball at each end, whatever the frame does.
#[test]
fn ball_carried_along_a_spline_is_a_tube_round_it() {
    let poles: Vec<Pnt> = [(0.0, 0.0), (10.0, 0.0), (20.0, 20.0), (30.0, 20.0)]
        .iter()
        .map(|&(x, y)| Pnt::new(x, y, 0.0))
        .collect();
    let curve: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
    let ball = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 0.0), 1.0)
        .solid()
        .unwrap()
        .into_shape();
    let m = PathMotion::new(
        curve.clone(),
        PathOrientation::Follow {
            up: Dir::new(0.0, 0.0, 1.0).unwrap(),
        },
    );
    let t = std::time::Instant::now();
    let s = sweep_solid_general(&ball, &m, 0.0, 1.0).unwrap_or_else(|e| panic!("{e}"));
    eprintln!("ball carried along a spline {:?}", t.elapsed());
    // the curve's length by Gauss–Legendre on its exact derivative
    let (n, mut l) = (2000, 0.0);
    let g = [-0.577_350_269_189_625_8, 0.577_350_269_189_625_8];
    for i in 0..n {
        let (a, b) = (i as f64 / n as f64, (i + 1) as f64 / n as f64);
        for x in g {
            let d = curve.d1(0.5 * (a + b) + 0.5 * (b - a) * x).unwrap().d1;
            l += 0.5 * (b - a) * d.magnitude();
        }
    }
    let (ve, ae) = (PI * l + 4.0 * PI / 3.0, 2.0 * PI * l + 4.0 * PI);
    let (v, a) = (vol(&s), area(&s));
    eprintln!(
        "ball carried along a spline: volume {v} vs {ve} ({:.2e}); area {a} vs {ae} ({:.2e})",
        rel(v, ve),
        rel(a, ae)
    );
    assert!(rel(v, ve) < 1e-7 && rel(a, ae) < 1e-7);
}

/// A ball turned a turn and a quarter while its axis slides by less than the ball's width: its
/// path comes back over its own start, so the envelope's sheets pass through the tube already
/// swept. The volume certificate cannot see that (the sheets wind twice round the region swept
/// twice); the check that the result holds the tool at every instant must refuse it.
#[test]
fn ball_whose_path_comes_back_over_itself_is_refused() {
    let ball = MakeOneAxis::sphere_center(Pnt::new(5.0, 0.0, 0.0), 1.0)
        .solid()
        .unwrap()
        .into_shape();
    let z = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let m = Composed::new()
        .then(Steady::Turn { axis: z }, 2.5 * PI)
        .then(
            Steady::Slide {
                direction: Vec3::new(1.0, 0.0, 0.0),
            },
            1.0,
        );
    match sweep_solid_general(&ball, &m, 0.0, 1.0) {
        Ok(s) => panic!("a sweep over itself was built (volume {})", vol(&s)),
        Err(e) => eprintln!("refused: {e}"),
    }
}

fn block(a: f64) -> Shape {
    occt_prim::api::MakeBox::from_corners(&Pnt::new(-a, -a, -a), &Pnt::new(a, a, a))
        .solid()
        .unwrap()
        .into_shape()
}

/// The quarter circle of radius 5 about (0, 5) from (0, 0), running along +x, to (5, 5).
fn quarter_circle() -> HCurve {
    let circ = occt_geom::Circle::new(
        occt_gp::Ax2::new(
            Pnt::new(0.0, 5.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap(),
        5.0,
    )
    .unwrap();
    let tc =
        occt_geom::TrimmedCurve::new(Arc::new(Curve::Circle(circ)), -PI / 2.0, 0.0, true, true)
            .unwrap();
    Arc::new(Curve::Trimmed(tc))
}

/// A 4 × 4 × 4 box carried round a quarter circle without turning: its top and bottom slide in
/// their own planes throughout, and its sides lie along the path where it starts (two of them)
/// and where it ends (the other two). Each plane region it sweeps has the area of the square
/// plus the width it shows the path, `∫ 4 (|cos θ| + |sin θ|) 5 dθ = 40`.
#[test]
fn box_carried_round_an_arc_without_turning() {
    let m = PathMotion::new(quarter_circle(), PathOrientation::Fixed);
    let s = sweep_solid_general(&block(2.0), &m, -PI / 2.0, 0.0).unwrap_or_else(|e| panic!("{e}"));
    let (v, ve) = (vol(&s), 4.0 * (16.0 + 40.0));
    eprintln!("box round an arc: volume {v} vs {ve} ({:.2e})", rel(v, ve));
    assert!(rel(v, ve) < 1e-7);
}

/// An upright cylinder (radius 1, height 4) carried round the same arc: its discs slide in
/// their planes, and at the end one of its two characteristic lines lies on its seam.
#[test]
fn cylinder_carried_round_an_arc_without_turning() {
    let cyl = MakeOneAxis::cylinder_axes(
        occt_gp::Ax2::new(
            Pnt::new(0.0, 0.0, -2.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap(),
        1.0,
        4.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let m = PathMotion::new(quarter_circle(), PathOrientation::Fixed);
    let s = sweep_solid_general(&cyl, &m, -PI / 2.0, 0.0).unwrap_or_else(|e| panic!("{e}"));
    // the disc's area and its width 2 along the arc's length
    let (v, ve) = (vol(&s), 4.0 * (PI + 2.0 * 5.0 * PI / 2.0));
    eprintln!(
        "cylinder round an arc: volume {v} vs {ve} ({:.2e})",
        rel(v, ve)
    );
    assert!(rel(v, ve) < 1e-7);
}

/// A line 10 long along x and the quarter circle of radius 5 turning left from its end, as one
/// rational quadratic B-spline whose speed jumps at the joint (t = 1).
fn line_and_arc() -> HCurve {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let poles = vec![
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(5.0, 0.0, 0.0),
        Pnt::new(10.0, 0.0, 0.0),
        Pnt::new(15.0, 0.0, 0.0),
        Pnt::new(15.0, 5.0, 0.0),
    ];
    let c = occt_geom::BSplineCurve::new_rational(
        poles,
        vec![1.0, 1.0, 1.0, h, 1.0],
        vec![0.0, 1.0, 2.0],
        vec![3, 2, 3],
        2,
        false,
        true,
    )
    .unwrap();
    Arc::new(Curve::BSpline(c))
}

/// A ball of radius 2 carried along the line and the arc, either way: the tube round the path
/// with a half ball at each end. The path's speed jumps at the joint, where the motion is cut.
#[test]
fn ball_along_a_line_and_an_arc() {
    let ball = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 0.0), 2.0)
        .solid()
        .unwrap()
        .into_shape();
    let ve = 4.0 * PI * (10.0 + 2.5 * PI) + 32.0 * PI / 3.0;
    let up = Dir::new(0.0, 0.0, 1.0).unwrap();
    for o in [PathOrientation::Fixed, PathOrientation::Follow { up }] {
        let m = PathMotion::new(line_and_arc(), o);
        let t = std::time::Instant::now();
        let s = sweep_solid_general(&ball, &m, 0.0, 2.0).unwrap_or_else(|e| panic!("{o:?}: {e}"));
        let v = vol(&s);
        eprintln!(
            "ball along a line and an arc, {o:?}: {:?}, volume {v} vs {ve} ({:.2e})",
            t.elapsed(),
            rel(v, ve)
        );
        assert!(rel(v, ve) < 1e-7);
    }
}

/// The 4 × 4 × 4 box along the line and the arc. Not turning, its plane regions are the square,
/// the line's 4 × 10 and the arc's 40. Following the path, it slides and then turns about the
/// arc's centre: what the slide and the turn sweep on their own, less the box where they meet.
#[test]
fn box_along_a_line_and_an_arc() {
    let m = PathMotion::new(line_and_arc(), PathOrientation::Fixed);
    let s = sweep_solid_general(&block(2.0), &m, 0.0, 2.0).unwrap_or_else(|e| panic!("{e}"));
    let (v, ve) = (vol(&s), 4.0 * (16.0 + 40.0 + 40.0));
    eprintln!(
        "box along a line and an arc, fixed: volume {v} vs {ve} ({:.2e})",
        rel(v, ve)
    );
    assert!(rel(v, ve) < 1e-7);

    let up = Dir::new(0.0, 0.0, 1.0).unwrap();
    let m = PathMotion::new(line_and_arc(), PathOrientation::Follow { up });
    let s = sweep_solid_general(&block(2.0), &m, 0.0, 2.0).unwrap_or_else(|e| panic!("{e}"));
    let slid = occt_solidsweep::sweep_solid(
        &block(2.0),
        &occt_solidsweep::Motion::slide(Vec3::new(1.0, 0.0, 0.0)),
        0.0,
        10.0,
    )
    .unwrap();
    let at_joint = occt_prim::api::MakeBox::from_corners(
        &Pnt::new(8.0, -2.0, -2.0),
        &Pnt::new(12.0, 2.0, 2.0),
    )
    .solid()
    .unwrap()
    .into_shape();
    let turned = occt_solidsweep::sweep_solid(
        &at_joint,
        &occt_solidsweep::Motion::turn(Ax1::new(
            Pnt::new(10.0, 5.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
        )),
        0.0,
        PI / 2.0,
    )
    .unwrap();
    let (v, ve) = (vol(&s), vol(&slid) + vol(&turned) - 64.0);
    eprintln!(
        "box along a line and an arc, following: volume {v} vs {ve} ({:.2e})",
        rel(v, ve)
    );
    assert!(rel(v, ve) < 1e-7);
}

/// The bull-nose mill of brep-bench's bull-nose-along-line-arc-line (radius 2, its bottom corner
/// rounded to 0.5, from z = −1.5 to 5), upright at the origin.
fn bull_nose() -> Shape {
    use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
    use occt_geom::{Circle, HSurface, Plane, Surface};
    use occt_gp::{Ax2, Ax3, D};
    let (radius, round, bottom, top) = (2.0, 0.5, -1.5, 5.0);
    let flat = radius - round;
    let p = [
        Pnt::new(0.0, 0.0, bottom),
        Pnt::new(flat, 0.0, bottom),
        Pnt::new(radius, 0.0, bottom + round),
        Pnt::new(radius, 0.0, top),
        Pnt::new(0.0, 0.0, top),
    ];
    let circ: HCurve = Arc::new(Curve::Circle(
        Circle::new(
            Ax2::from_pnt_d_d(Pnt::new(flat, 0.0, bottom + round), D::NY, D::X),
            round,
        )
        .unwrap(),
    ));
    let e = [
        MakeEdge::from_points(&p[0], &p[1])
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
        MakeEdge::curve_points_params(&circ, &p[1], &p[2], 1.5 * PI, 2.0 * PI)
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
        MakeEdge::from_points(&p[2], &p[3])
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
        MakeEdge::from_points(&p[3], &p[4])
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
        MakeEdge::from_points(&p[4], &p[0])
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
    ];
    let wire = MakeWire::from_edges(&e).unwrap().wire().unwrap().clone();
    let pl: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_d_d(
        Pnt::new(0.0, 0.0, 0.0),
        D::NY,
        D::X,
    ))));
    let half = MakeFace::surface_wire(&pl, &wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    occt_prim::revol::MakeRevol::new(half.as_shape(), &Ax1::from_d(D::Z), 2.0 * PI, true)
        .unwrap()
        .shape()
        .clone()
}

/// brep-bench's bull-nose-along-line-arc-line as one path: a line to (20, 0), a quarter circle
/// about (20, 10) to (30, 10) and a line to (30, 30), as one B-spline with the frame following
/// (so the arc is a turn). The three steady pieces meet tangent, their caps at the joints are
/// dropped and the rest sewn (no Boolean between them); the block less the sweep against the
/// case's closed form.
#[test]
fn bull_nose_along_a_line_an_arc_and_a_line() {
    let h = std::f64::consts::FRAC_1_SQRT_2;
    let poles = [
        (0.0, 0.0),
        (10.0, 0.0),
        (20.0, 0.0),
        (30.0, 0.0),
        (30.0, 10.0),
        (30.0, 20.0),
        (30.0, 30.0),
    ]
    .iter()
    .map(|&(x, y)| Pnt::new(x, y, 0.0))
    .collect();
    let c = occt_geom::BSplineCurve::new_rational(
        poles,
        vec![1.0, 1.0, 1.0, h, 1.0, 1.0, 1.0],
        vec![0.0, 1.0, 2.0, 3.0],
        vec![3, 2, 2, 3],
        2,
        false,
        true,
    )
    .unwrap();
    let up = Dir::new(0.0, 0.0, 1.0).unwrap();
    let m = PathMotion::new(Arc::new(Curve::BSpline(c)), PathOrientation::Follow { up });
    let block = occt_prim::api::MakeBox::from_corners(
        &Pnt::new(-10.0, -10.0, -10.0),
        &Pnt::new(40.0, 40.0, 0.0),
    )
    .solid()
    .unwrap()
    .into_shape();
    let t = std::time::Instant::now();
    let cut = occt_solidsweep::sweep_cut_general(&block, &bull_nose(), &m, 0.0, 3.0)
        .unwrap_or_else(|e| panic!("{e}"));
    let (v, ve) = (vol(&cut), 24653.516723445);
    eprintln!(
        "bull-nose along a line, an arc and a line: {:?}, volume {v} vs {ve} ({:.2e})",
        t.elapsed(),
        rel(v, ve)
    );
    assert!(rel(v, ve) < 1e-9);
}

/// A ball screwed round an axis at a lead that grows as it climbs (6 at the start, 0.6 more each
/// turn, one and a half turns at radius 10): a tube round the centre's path, πρ²L + 4πρ³/3, with
/// L = ∫ √(R² + rise′(t)²) dt (the path's curvature stays far below 1/ρ and its turns are more
/// than 2ρ apart, so the tube meets itself nowhere).
#[test]
fn ball_screwed_at_a_growing_lead_is_a_tube_round_its_path() {
    let tp = 2.0 * PI;
    let (c1, c2) = (6.0 / tp, 0.3 / (tp * tp));
    let m = occt_solidsweep::VariableScrew::new(Ax1::from_d(occt_gp::D::Z), vec![0.0, c1, c2]);
    let ball = MakeOneAxis::sphere_center(Pnt::new(10.0, 0.0, 0.0), 2.0)
        .solid()
        .unwrap()
        .into_shape();
    let t1 = 3.0 * PI;
    let n = 2000;
    let h = t1 / n as f64;
    // Simpson's rule on a smooth integrand
    let f = |t: f64| (100.0 + (c1 + 2.0 * c2 * t).powi(2)).sqrt();
    let mut l = f(0.0) + f(t1);
    for k in 1..n {
        l += f(k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 };
    }
    l *= h / 3.0;
    let s = sweep_solid_general(&ball, &m, 0.0, t1).unwrap_or_else(|e| panic!("{e}"));
    let (v, ve) = (vol(&s), 4.0 * PI * l + 32.0 * PI / 3.0);
    eprintln!(
        "ball screwed at a growing lead: volume {v} vs {ve} ({:.2e})",
        rel(v, ve)
    );
    assert!(rel(v, ve) < 1e-7);
}

/// brep-bench's square-thread-at-a-growing-lead with its whole bar (4..12 × −8..8 × −1..1): the
/// circles of radius 12 to 14.4 about the axis meet the bar twice (either side of its far end),
/// so some world points are passed through twice. The envelope's volume integral counts those
/// twice and agrees with its own solid, but the solid misses the tool's points near the faces
/// y = ±8: refused, never returned.
#[test]
fn bar_whose_orbits_meet_it_twice_is_refused_at_a_growing_lead() {
    let tp = 2.0 * PI;
    let m = occt_solidsweep::VariableScrew::new(
        Ax1::from_d(occt_gp::D::Z),
        vec![0.0, 6.0 / tp, 0.3 / (tp * tp)],
    );
    let bar = occt_prim::api::MakeBox::from_corners(
        &Pnt::new(4.0, -8.0, -1.0),
        &Pnt::new(12.0, 8.0, 1.0),
    )
    .solid()
    .unwrap()
    .into_shape();
    let r = sweep_solid_general(&bar, &m, -PI / 2.0, 0.0);
    assert!(
        matches!(&r, Err(occt_solidsweep::SweepError::Envelope(_))),
        "{:?}",
        r.map(|s| vol(&s))
    );
}

/// The S of brep-bench's key-carried-along-a-spline (the Bézier through (0, 0), (10, 0),
/// (20, 20), (30, 20)), which inflects at t = 1/2.
fn s_curve() -> HCurve {
    let poles = [(0.0, 0.0), (10.0, 0.0), (20.0, 20.0), (30.0, 20.0)]
        .iter()
        .map(|&(x, y)| Pnt::new(x, y, 0.0))
        .collect();
    Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()))
}

/// A D-shaped prism carried along the S with the frame that follows it, up to the inflection:
/// the cylinder of radius 1.5 about z (z from −1.5 to 2.5) cut flat at y = 0.8, so its flat side
/// faces the inside of the bend, where the flat side's characteristic line (x = 0) bounds the
/// sweep, and its round side the outside. At the inflection the frame stops turning and the flat
/// side lies along the path: its characteristic line there is the limit from inside the range,
/// that of the twist's rate. The swept plan is bounded by the offset curves at +0.8 and −1.5
/// (the paths of (0, 0.8) and (0, −1.5)), the D's back half at the start and its front half at
/// the end; its area, by Green's theorem on those curves, times the height 4 is the volume.
#[test]
fn d_prism_carried_along_a_spline_to_its_inflection() {
    let curve = s_curve();
    let up = Dir::new(0.0, 0.0, 1.0).unwrap();
    let m = PathMotion::new(curve.clone(), PathOrientation::Follow { up });
    let tool = d_prism();
    let t = std::time::Instant::now();
    let s = sweep_solid_general(&tool, &m, 0.0, 0.5).unwrap_or_else(|e| panic!("{e}"));
    let took = t.elapsed();

    // ½ ∮ (x dy − y dx) along the offset curve at distance d to the left, over [a, b]
    let offset = |d: f64, a: f64, b: f64| -> f64 {
        let (n, mut acc) = (400, 0.0);
        let gl = [
            (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
            (-0.538_469_310_105_683, 0.478_628_670_499_366_5),
            (0.0, 0.568_888_888_888_888_9),
            (0.538_469_310_105_683, 0.478_628_670_499_366_5),
            (0.906_179_845_938_664, 0.236_926_885_056_189_1),
        ];
        for i in 0..n {
            let (u, v) = (
                a + (b - a) * i as f64 / n as f64,
                a + (b - a) * (i + 1) as f64 / n as f64,
            );
            for (x, w) in gl {
                let t = 0.5 * (u + v) + 0.5 * (v - u) * x;
                let d2 = curve.d2(t).unwrap();
                let (c, dc, ddc) = (d2.p, d2.d1, d2.d2);
                let sp = (dc.x() * dc.x() + dc.y() * dc.y()).sqrt();
                // the left normal and its derivative
                let (nx, ny) = (-dc.y() / sp, dc.x() / sp);
                let dsp = (dc.x() * ddc.x() + dc.y() * ddc.y()) / sp;
                let dnx = -ddc.y() / sp + dc.y() * dsp / (sp * sp);
                let dny = ddc.x() / sp - dc.x() * dsp / (sp * sp);
                let (px, py) = (c.x() + d * nx, c.y() + d * ny);
                let (dpx, dpy) = (dc.x() + d * dnx, dc.y() + d * dny);
                acc += w * 0.5 * (v - u) * 0.5 * (px * dpy - py * dpx);
            }
        }
        acc
    };
    // ½ ∮ along the D's outline at the frame of t, from angle a to angle b of its arc (counter-
    // clockwise) and back along its flat side to the start: as a function of the frame
    let frame = |t: f64| -> ([f64; 2], [f64; 2], [f64; 2]) {
        let d = curve.d1(t).unwrap();
        let sp = (d.d1.x() * d.d1.x() + d.d1.y() * d.d1.y()).sqrt();
        let x = [d.d1.x() / sp, d.d1.y() / sp];
        ([d.p.x(), d.p.y()], x, [-x[1], x[0]])
    };
    let place = |t: f64, q: [f64; 2]| -> [f64; 2] {
        let (o, x, y) = frame(t);
        [
            o[0] + q[0] * x[0] + q[1] * y[0],
            o[1] + q[0] * x[1] + q[1] * y[1],
        ]
    };
    // a polygon-and-arc boundary piece: ½ ∫ (x dy − y dx) of the arc of radius 1.5 about the
    // frame's origin from angle a to b, and of a straight segment
    let arc = |t: f64, a: f64, b: f64| -> f64 {
        let (o, x, _) = frame(t);
        let th = x[1].atan2(x[0]);
        let r = 1.5;
        // x = o + r(cos φ, sin φ): ½ (x dy − y dx) = ½ (r² + r (o₀ cos φ + o₁ sin φ)) dφ
        let (pa, pb) = (a + th, b + th);
        0.5 * (r * r * (pb - pa)
            + r * (o[0] * (pb.sin() - pa.sin()) - o[1] * (pb.cos() - pa.cos())))
    };
    let seg = |p: [f64; 2], q: [f64; 2]| 0.5 * (p[0] * q[1] - p[1] * q[0]);
    let (yc, xc) = (0.8f64, (1.5f64 * 1.5 - 0.8 * 0.8).sqrt());
    let phi = yc.atan2(xc); // the corner (xc, 0.8) at angle φ, the other at π − φ
                            // counter-clockwise: the outer offset forward, the D's front half at the end (from (0, −1.5)
                            // round to (xc, 0.8), then the flat to (0, 0.8)), the inner offset backward, the back half at
                            // the start (from (0, 0.8) along the flat to (−xc, 0.8), round to (0, −1.5))
    let area = offset(-1.5, 0.0, 0.5)
        + arc(0.5, -PI / 2.0, phi)
        + seg(place(0.5, [xc, yc]), place(0.5, [0.0, yc]))
        - offset(yc, 0.0, 0.5)
        + seg(place(0.0, [0.0, yc]), place(0.0, [-xc, yc]))
        + arc(0.0, PI - phi, 1.5 * PI);
    let (v, ve) = (vol(&s), 4.0 * area);
    eprintln!(
        "D prism to the inflection: {v} vs {ve} ({:.1e}), {took:.2?}",
        rel(v, ve)
    );
    assert!(rel(v, ve) < 1e-6, "{v} vs {ve}");
}

/// The cylinder of radius 1.5 about z (z from −1.5 to 2.5) cut flat at y = 0.8.
fn d_prism() -> Shape {
    let up = Dir::new(0.0, 0.0, 1.0).unwrap();
    let cyl = occt_prim::api::MakeOneAxis::cylinder_axes(
        occt_gp::Ax2::new(
            Pnt::new(0.0, 0.0, -1.5),
            up,
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap(),
        1.5,
        4.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let half = occt_prim::api::MakeBox::from_corners(
        &Pnt::new(-3.0, -3.0, -3.0),
        &Pnt::new(3.0, 0.8, 3.0),
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut op = occt_bop::Common::new(cyl, half);
    op.build();
    op.shape().clone()
}

/// Where the S stops turning (t = 1/2) the general sweep is cut only for a tool with a face that
/// the bare slide there keeps within itself: the D-shaped prism's flat side and the key's sides
/// lie along the path then, while the bull-nose's faces are round or kept in their planes, and
/// its sweep runs through in one piece (cut there, it was swept twice and united, 6× the work).
#[test]
fn the_s_is_cut_at_its_inflection_only_for_tools_with_sides_along_it() {
    let up = Dir::new(0.0, 0.0, 1.0).unwrap();
    let m = PathMotion::new(s_curve(), PathOrientation::Follow { up });
    let key = occt_prim::api::MakeBox::from_corners(
        &Pnt::new(-1.5, -0.8, -1.5),
        &Pnt::new(1.5, 0.8, 2.5),
    )
    .solid()
    .unwrap()
    .into_shape();
    let one = |v: Vec<f64>| v.len() == 1 && (v[0] - 0.5).abs() < 1e-12;
    assert!(general_cuts(&bull_nose(), &m, 0.0, 1.0).unwrap().is_empty());
    assert!(one(general_cuts(&d_prism(), &m, 0.0, 1.0).unwrap()));
    assert!(one(general_cuts(&key, &m, 0.0, 1.0).unwrap()));
    // away from the stop nothing is cut
    assert!(general_cuts(&key, &m, 0.0, 0.4).unwrap().is_empty());
}

/// ∫ f over [a, b] by 32 panels of 8-point Gauss–Legendre (f smooth on [a, b]).
fn gauss8(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const X: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const W: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let n = 32;
    let h = (b - a) / n as f64;
    let mut acc = 0.0;
    for i in 0..n {
        let c = a + h * (i as f64 + 0.5);
        for k in 0..4 {
            acc += W[k] * (f(c - 0.5 * h * X[k]) + f(c + 0.5 * h * X[k]));
        }
    }
    0.5 * h * acc
}

/// brep-bench's square thread at a growing lead, its tool alone: the bar `x ≥ 4`, `|z| ≤ 1`
/// within the cylinder `r ≤ 6` about the screw's axis, screwed one turn at a lead growing 0.3 a
/// turn. The cylinder slides within itself under every screw about its axis (whatever the rise):
/// its face sweeps a helical band of the cylinder, no sheet. In cylinder coordinates the bar at
/// radius `r = 4 / cos α` spans the angles `|φ| ≤ α` and the heights `|z| ≤ 1`, so the point
/// `(r, φ, z)` is swept when `|z − ρ(t)| ≤ 1` for some `t` within `α` of `φ` (the turns do not
/// overlap): with `ρ` increasing, the heights `[ρ(a) − 1, ρ(b) + 1]` over the turns
/// `[a, b] = [max(t0, φ − α), min(t1, φ + α)]`. Integrated over `φ` piecewise (polynomial on
/// each piece) and over `α` (smooth), against the general sweep's band, sheets and flux.
#[test]
fn cylinder_sided_bar_screwed_at_a_growing_lead() {
    let tp = 2.0 * PI;
    let (c1, c2) = (6.0 / tp, 0.3 / (tp * tp));
    let rho = |t: f64| c1 * t + c2 * t * t;
    let bar = occt_prim::api::MakeBox::from_corners(
        &Pnt::new(4.0, -8.0, -1.0),
        &Pnt::new(12.0, 8.0, 1.0),
    )
    .solid()
    .unwrap()
    .into_shape();
    let within = MakeOneAxis::cylinder_axes(
        occt_gp::Ax2::new(Pnt::new(0.0, 0.0, -10.0), Dir::DZ, Dir::DX).unwrap(),
        6.0,
        20.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut op = occt_bop::Common::new(bar, within);
    op.build();
    let tool = op.shape().clone();
    let m = occt_solidsweep::VariableScrew::new(Ax1::from_d(occt_gp::D::Z), vec![0.0, c1, c2]);
    let (t0, t1) = (0.0, tp);
    let t = std::time::Instant::now();
    let s = sweep_solid_general(&tool, &m, t0, t1).unwrap_or_else(|e| panic!("{e}"));
    let took = t.elapsed();
    let g = |al: f64| -> f64 {
        let h = |a: f64, b: f64| rho(b) - rho(a) + 2.0;
        gauss8(&|p| h(t0, p + al), t0 - al, t0 + al)
            + gauss8(&|p| h(p - al, p + al), t0 + al, t1 - al)
            + gauss8(&|p| h(p - al, t1), t1 - al, t1 + al)
    };
    let amax = (4.0f64 / 6.0).acos();
    let ve = gauss8(
        &|al: f64| {
            let r = 4.0 / al.cos();
            let dr = 4.0 * al.sin() / (al.cos() * al.cos());
            r * dr * g(al)
        },
        0.0,
        amax,
    );
    let v = vol(&s);
    eprintln!(
        "cylinder-sided bar at a growing lead: {v} vs {ve} ({:.1e}), {took:.2?}",
        rel(v, ve)
    );
    assert!(rel(v, ve) < 1e-7, "{v} vs {ve}");
}
