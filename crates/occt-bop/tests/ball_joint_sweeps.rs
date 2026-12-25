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
