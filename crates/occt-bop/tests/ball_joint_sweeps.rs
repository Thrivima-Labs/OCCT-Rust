//! A ball-end mill slid along three moves of a raster pass, cut from the plate at once. At each
//! joint the ball swept by one move (a cylinder) meets the next move's ball (a sphere centred on
//! that cylinder's axis only to rounding) along a circle they touch along. OCCT 8.0.2 tests the
//! centre for being on the axis exactly and marched that pair instead, which gave a section
//! curve of tolerance 4.6: a vertex put on it grew to 4.2 and swallowed the others, and the cut
//! came out invalid (see docs/STATUS.md, "Deliberate departures").

use occt_check::Analyzer;
use occt_gprop::volume_properties_eps;
use occt_topo::Shape;

fn volume(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-9, false, false)
        .unwrap()
        .0
        .mass()
}

fn is_valid(s: &Shape) -> bool {
    Analyzer::new(s, true)
        .and_then(|a| a.is_valid_shape())
        .unwrap_or(false)
}

fn solids(s: &Shape) -> usize {
    let mut n = 0;
    let mut ex = occt_topo::top_exp::Explorer::find(s, occt_topo::ShapeEnum::Solid);
    while ex.more() {
        n += 1;
        ex.next();
    }
    n
}

#[test]
fn three_ball_sweeps_cut_at_once_match_one_at_a_time() {
    let all = occt_topo::brep_tools::read(include_str!("data/raster_ball_joints_on_plate.brep"))
        .unwrap()
        .shape;
    let mut it = occt_topo::topods::Iterator::new(&all, true, true);
    let plate = it.value().clone();
    it.next();
    let mut tools = Vec::new();
    while it.more() {
        tools.push(it.value().clone());
        it.next();
    }
    assert_eq!(tools.len(), 3);

    let op = occt_bop::Cut::new_multi(vec![plate.clone()], tools.clone());
    assert!(op.is_done());
    let at_once = op.shape().clone();
    assert!(is_valid(&at_once), "the cut at once is invalid");
    assert_eq!(solids(&at_once), 1);

    let mut one_by_one = plate.clone();
    for t in &tools {
        one_by_one = occt_bop::Cut::new(one_by_one, t.clone()).shape().clone();
        assert!(is_valid(&one_by_one), "a cut one at a time is invalid");
    }
    let (a, b) = (volume(&at_once), volume(&one_by_one));
    assert!((a - b).abs() <= 1e-9 * b, "at once {a}, one at a time {b}");
    assert!(
        volume(&plate) - a > 100.0,
        "the moves removed only {}",
        volume(&plate) - a
    );
}

/// Two consecutive moves of the same pass (50 -> 45 -> 40 along x, the height following the surface),
/// checked by identities that need no oracle: vol(A) + vol(B) = vol(A | B) + vol(A & B) and
/// vol(A - B) = vol(A) - vol(A & B), each result valid. The ball cylinders touch at the joint's corners;
/// the section ellipse used to end in micro pieces there and the common of the two came out empty, in
/// OCCT 8.0.2 too (see occt-inttools/tests/ff_tangent_corner.rs).
#[test]
fn two_consecutive_ball_sweeps_keep_the_volume_identities() {
    let all = occt_topo::brep_tools::read(include_str!("data/raster_ball_sweeps_joint.brep"))
        .unwrap()
        .shape;
    let mut it = occt_topo::topods::Iterator::new(&all, true, true);
    let a = it.value().clone();
    it.next();
    let b = it.value().clone();
    let fuse = occt_bop::Fuse::new(a.clone(), b.clone()).shape().clone();
    let common = occt_bop::Common::new(a.clone(), b.clone()).shape().clone();
    let cut = occt_bop::Cut::new(a.clone(), b.clone()).shape().clone();
    let cut21 = occt_bop::Cut::new(b.clone(), a.clone()).shape().clone();
    for (name, s) in [
        ("fuse", &fuse),
        ("common", &common),
        ("cut", &cut),
        ("cut21", &cut21),
    ] {
        assert!(is_valid(s), "the {name} is invalid");
    }
    assert_eq!(solids(&fuse), 1);
    let (va, vb, vf, vc) = (volume(&a), volume(&b), volume(&fuse), volume(&common));
    let tol = 1e-7 * va.max(vb);
    // the two moves share the mill at the joint, so their common is at least most of it
    assert!(vc > 800.0, "common {vc}");
    assert!(
        (va + vb - vf - vc).abs() <= tol,
        "A {va} + B {vb} != fuse {vf} + common {vc}"
    );
    assert!(
        (volume(&cut) - (va - vc)).abs() <= tol,
        "A - B {} != A {va} - common {vc}",
        volume(&cut)
    );
    assert!(
        (volume(&cut21) - (vb - vc)).abs() <= tol,
        "B - A {} != B {vb} - common {vc}",
        volume(&cut21)
    );

    // and both moves cut from a plate at once, as the raster does, equal the cuts one at a time
    let plate = occt_prim::api::MakeBox::from_corners(
        &occt_gp::Pnt::new(0.0, 0.0, -20.0),
        &occt_gp::Pnt::new(100.0, 80.0, 0.0),
    )
    .solid()
    .unwrap()
    .into_shape();
    let at_once = occt_bop::Cut::new_multi(vec![plate.clone()], vec![a.clone(), b.clone()])
        .shape()
        .clone();
    let one_by_one = occt_bop::Cut::new(occt_bop::Cut::new(plate.clone(), a).shape().clone(), b)
        .shape()
        .clone();
    assert!(is_valid(&at_once) && is_valid(&one_by_one));
    let (m, s) = (volume(&at_once), volume(&one_by_one));
    assert!((m - s).abs() <= 1e-9 * s, "at once {m}, one at a time {s}");
}
