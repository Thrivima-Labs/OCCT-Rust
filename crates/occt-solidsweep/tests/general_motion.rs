//! The general route: motions whose twist changes as they run, against closed forms.

use occt_geom::{BezierCurve, Curve, GeomCurve, HCurve};
use occt_gp::{Ax1, Dir, Pnt, Vec3};
use occt_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::MakeOneAxis;
use occt_solidsweep::{sweep_solid_general, Composed, PathMotion, PathOrientation, Steady};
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
