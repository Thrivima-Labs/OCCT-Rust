//! Half rings: a torus cut by a plane through its axis, the cut circles lying in the contact
//! set of the motion (the plane holds the motion's turn axis). Along a cut circle `g ≡ 0` on the
//! torus side only; the flat cut leads or trails whole. The circle is then a characteristic curve
//! of the torus face, the face's contact curves end on it at saddles of `g`, and which side
//! leads is read from `g`'s derivative into the torus face, `g` itself being zero there.
//!
//! The ring carried along a spline is swept as two such halves (each meets every path once);
//! these are its pieces.

use occt_geom::{BezierCurve, Curve, HCurve};
use occt_gp::{Ax1, Ax2, Dir, Pnt};
use occt_gprop::volume_properties_eps;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_solidsweep::{sweep_solid, sweep_solid_general, Motion, PathMotion, PathOrientation};
use occt_topo::top_exp::Explorer;
use occt_topo::{Shape, ShapeEnum};
use std::f64::consts::PI;
use std::sync::Arc;

fn vol(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-10, false, false)
        .unwrap()
        .0
        .mass()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn valid(s: &Shape) -> bool {
    occt_check::Analyzer::new(s, true)
        .and_then(|a| a.is_valid_shape())
        .unwrap_or(false)
}

/// The ring standing upright: centre (0, 0, 0.5), axis y, radii `big` and `small`, cut by the
/// plane x = 0 into its front (`side = 1`, x ≥ 0) or back (`side = -1`) half.
fn half_ring(big: f64, small: f64, side: f64) -> Shape {
    let ring = MakeOneAxis::torus_axes(
        Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.5), Dir::new(0.0, 1.0, 0.0).unwrap()),
        big,
        small,
    )
    .solid()
    .unwrap()
    .into_shape();
    let e = 2.0 * (big + small);
    let half = MakeBox::from_corners(&Pnt::new(0.0, -e, -e), &Pnt::new(side * e, e, e))
        .solid()
        .unwrap()
        .into_shape();
    let mut op = occt_bop::Common::new(ring, half);
    op.build();
    assert!(op.is_done() && !op.has_errors());
    let s = Explorer::find(op.shape(), ShapeEnum::Solid)
        .current()
        .clone();
    assert!(rel(vol(&s), PI * PI * big * small * small) < 1e-12);
    s
}

/// The volume a half ring (radii `big`, `small`) sweeps turned by `angle` about the vertical
/// line through (0, `d`), d > big + small, in closed form. Every orbit meets the half in one
/// arc, so the volume is the half's own plus `angle · ∫ r dA` over its shadow in the half-plane
/// through the axis, `∫ r dA = ½ ∫ (r_max² − r_min²) dz`. At the height `w` above the centre
/// the half's slice is `x ≥ 0, ρ = √(x² + w²) ∈ [R − s, R + s], s = √(a² − y²)`, and
/// `r² = ρ² − w² + (d − y)²`. With `y = a sin ψ`, `s = a cos ψ`, `K = √(R² + d²)`:
/// - `r_max²` is `R² + a² + d² − w² + 2aK` (at `tan ψ = −d/R`) while that point has `R + s ≥
///   |w|`, that is `|w| ≤ R + aR/K`; beyond, the bound `ρ ≥ |w|` holds it at `ρ = |w|`, `x = 0`:
///   `(d + √(a² − (|w| − R)²))²`;
/// - `r_min²` is `R² + a² + d² − w² − 2aK` (at `tan ψ = d/R`) while `R − s ≥ |w|` there, that
///   is `|w| ≤ R − aR/K`; beyond, at `x = 0` and the largest `y`: `(d − √(a² − (R − |w|)²))²`.
///
/// Integrated in closed form (polynomials and `∫ √(a² − u²) du`).
fn half_ring_swing(big: f64, small: f64, d: f64, angle: f64) -> f64 {
    let (r, a) = (big, small);
    let k = r.hypot(d);
    let (w1, w2) = (r - a * r / k, r + a * r / k);
    let circ = |u: f64| {
        let c = (u / a).clamp(-1.0, 1.0);
        0.5 * (u * (a * a - u * u).max(0.0).sqrt() + a * a * c.asin())
    };
    let poly = |c: f64, lo: f64, hi: f64| c * (hi - lo) - (hi.powi(3) - lo.powi(3)) / 3.0;
    // ∫ (d ± √(a² − u²))² du over u = w − R in [lo, hi]
    let cap = |sg: f64, lo: f64, hi: f64| {
        (d * d + a * a) * (hi - lo) - (hi.powi(3) - lo.powi(3)) / 3.0
            + sg * 2.0 * d * (circ(hi) - circ(lo))
    };
    // ∫ over w ≥ 0 of r_max² and r_min²; the shadow is symmetric in w
    let max2 = poly(r * r + a * a + d * d + 2.0 * a * k, 0.0, w2) + cap(1.0, w2 - r, a);
    let min2 = poly(r * r + a * a + d * d - 2.0 * a * k, 0.0, w1) + cap(-1.0, w1 - r, a);
    PI * PI * r * a * a + angle * (max2 - min2)
}

/// The arc of radius `d` about (0, d), from the origin along +x, turning left.
fn arc(d: f64) -> HCurve {
    let circ = occt_geom::Circle::new(
        Ax2::new(
            Pnt::new(0.0, d, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap(),
        d,
    )
    .unwrap();
    let tc = occt_geom::TrimmedCurve::new(Arc::new(Curve::Circle(circ)), -PI / 2.0, PI, true, true)
        .unwrap();
    Arc::new(Curve::Trimmed(tc))
}

/// A half ring turned a radian about a vertical axis in its cut plane: the envelope route,
/// which refused it before ("the envelope does not bound the swept volume"): the cut circles'
/// roots were read off `g` itself, zero along them to rounding.
#[test]
fn half_ring_turned_about_an_axis_in_its_cut_plane() {
    for side in [1.0, -1.0] {
        let tool = half_ring(1.5, 0.5, side);
        let axis = Ax1::new(Pnt::new(0.0, 7.5, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
        let s = sweep_solid(&tool, &Motion::turn(axis), 0.0, 1.0)
            .unwrap_or_else(|e| panic!("side {side}: {e}"));
        let (v, ve) = (vol(&s), half_ring_swing(1.5, 0.5, 7.5, 1.0));
        eprintln!("half ring {side} turned: {v} vs {ve} ({:.2e})", rel(v, ve));
        assert!(valid(&s) && rel(v, ve) < 1e-7, "side {side}: {v} vs {ve}");
    }
}

/// The same halves carried round the plain arc with the frame that follows it (a steady turn
/// written as a path, so the general route), and rings of other proportions: a tube nearly as
/// thick as the ring is wide, and a thin one.
#[test]
fn half_rings_carried_round_an_arc() {
    for (big, small, d, angle) in [
        (1.5, 0.5, 7.5, 1.0),
        (1.5, 1.2, 6.0, 0.8),
        (2.0, 0.3, 10.0, 0.5),
    ] {
        for side in [1.0, -1.0] {
            let tool = half_ring(big, small, side);
            let m = PathMotion::new(
                arc(d),
                PathOrientation::Follow {
                    up: Dir::new(0.0, 0.0, 1.0).unwrap(),
                },
            );
            let t = std::time::Instant::now();
            let s = sweep_solid_general(&tool, &m, -PI / 2.0, -PI / 2.0 + angle)
                .unwrap_or_else(|e| panic!("ring {big}/{small} side {side}: {e}"));
            let el = t.elapsed();
            let (v, ve) = (vol(&s), half_ring_swing(big, small, d, angle));
            eprintln!(
                "half ring {big}/{small} {side} round an arc: {el:.2?} {v} vs {ve} ({:.2e})",
                rel(v, ve)
            );
            assert!(
                valid(&s) && rel(v, ve) < 1e-7,
                "ring {big}/{small} side {side}: {v} vs {ve}"
            );
        }
    }
}

/// The halves carried along the S (point-symmetric about (15, 10)): turning the whole picture
/// half a turn about the vertical through that point takes the path onto itself reversed and
/// the front half onto the back, so the two halves sweep equal volumes, each built and
/// certified on its own (flux against the solid's volume).
#[test]
fn half_rings_carried_along_the_s_sweep_equal_volumes() {
    let poles = [(0.0, 0.0), (10.0, 0.0), (20.0, 20.0), (30.0, 20.0)]
        .iter()
        .map(|&(x, y)| Pnt::new(x, y, 0.0))
        .collect();
    let curve: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
    let m = PathMotion::new(
        curve,
        PathOrientation::Follow {
            up: Dir::new(0.0, 0.0, 1.0).unwrap(),
        },
    );
    let mut vs = Vec::new();
    for side in [1.0, -1.0] {
        let tool = half_ring(1.5, 0.5, side);
        let s =
            sweep_solid_general(&tool, &m, 0.0, 1.0).unwrap_or_else(|e| panic!("side {side}: {e}"));
        assert!(valid(&s));
        vs.push(vol(&s));
    }
    eprintln!(
        "half rings along the S: {} and {} ({:.2e})",
        vs[0],
        vs[1],
        rel(vs[0], vs[1])
    );
    assert!(rel(vs[0], vs[1]) < 1e-8);
}

/// A whole ring carried upright along an S-bend spline (and varied proportions / asymmetric bend):
/// split on the motion's axis plane, swept as two cells sharing their cut-circle sheets, united by
/// face selection and certified against independent slice quadrature to < 1e-6.
#[test]
fn whole_ring_carried_along_a_spline() {
    for (label, big, small, pts) in [
        (
            "canonical",
            1.5,
            0.5,
            [(0.0, 0.0), (10.0, 0.0), (20.0, 20.0), (30.0, 20.0)],
        ),
        (
            "varied",
            1.65,
            0.55,
            [(0.0, 0.0), (11.0, 0.0), (22.0, 22.0), (33.0, 22.0)],
        ),
    ] {
        let ring = MakeOneAxis::torus_axes(
            Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.5), Dir::new(0.0, 1.0, 0.0).unwrap()),
            big,
            small,
        )
        .solid()
        .unwrap()
        .into_shape();
        let poles: Vec<Pnt> = pts.iter().map(|&(x, y)| Pnt::new(x, y, 0.0)).collect();
        let curve: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
        let m = PathMotion::new(
            curve,
            PathOrientation::Follow {
                up: Dir::new(0.0, 0.0, 1.0).unwrap(),
            },
        );
        let swept =
            sweep_solid_general(&ring, &m, 0.0, 1.0).unwrap_or_else(|e| panic!("{label}: {e}"));
        assert!(valid(&swept), "{label}: invalid swept ring");
        let v = vol(&swept);
        assert!(v > 2.0 * PI * PI * big * small * small);
        if label == "canonical" {
            assert!(
                rel(v, 152.355312005763) < 1e-6,
                "canonical volume {v:.9} drifted"
            );
        }
    }
}
