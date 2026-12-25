//! A block cut by the solid swept by a bull-nose mill sliding 20 along x (as `occt_solidsweep::sweep_solid`
//! writes it). The sweep's round is a cylinder along x whose B-spline edges stray from their pcurves by about
//! 3.7e-7 at OCCT's 23 samples, above the 1.09e-7 they carry, so the block's top splits them into edges that
//! need more. BOPTools_AlgoTools::CorrectTolerances raises them with BRepLib_ValidateEdge, to 3.84393954420489e-7
//! in OCCT 8.0.2; a sparser check left them at 3.04e-7 and the result failed the checker
//! (InvalidCurveOnSurface).

use occt_bop::Cut;
use occt_check::Analyzer;
use occt_gp::Pnt;
use occt_prim::api::MakeBox;
use occt_topo::{Shape, ShapeEnum};

fn is_valid(s: &Shape) -> bool {
    Analyzer::new(s, true)
        .and_then(|a| a.is_valid_shape())
        .unwrap_or(false)
}

fn edge_tolerances(s: &Shape) -> Vec<f64> {
    let mut m = occt_topo::top_tools::IndexedMapOfShape::new();
    occt_topo::top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    let mut t: Vec<f64> = (1..=m.extent())
        .map(|i| {
            occt_topo::brep::tool::tolerance_edge(&occt_topo::topods::edge(m.find_key(i)).unwrap())
        })
        .collect();
    t.sort_by(|a, b| a.partial_cmp(b).unwrap());
    t
}

#[test]
fn cut_by_a_bull_nose_slide_raises_the_split_edges_as_occt_does() {
    let block = MakeBox::from_corners(&Pnt::new(-10.0, -10.0, -10.0), &Pnt::new(40.0, 40.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    let sweep = occt_topo::brep_tools::read(include_str!("data/bull_nose_slide_sweep.brep"))
        .unwrap()
        .shape;
    let cut = Cut::new(block, sweep);
    assert!(cut.is_done());
    let r = cut.shape();
    assert!(is_valid(r), "the cut fails the checker");
    let t = edge_tolerances(r);
    assert_eq!(t.len(), 37);
    // OCCT's result (its BRep file keeps 15 digits): four split edges of the round at 3.84393954420489e-7, the
    // sweep's two torus edges at 4.07606750023416e-7 and the two section ends at 5e-6.
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-14 * b;
    assert_eq!(
        t.iter().filter(|&&x| near(x, 3.84393954420489e-7)).count(),
        4,
        "{t:?}"
    );
    assert_eq!(
        t.iter().filter(|&&x| near(x, 4.07606750023416e-7)).count(),
        2,
        "{t:?}"
    );
    assert_eq!(t.iter().filter(|&&x| near(x, 5e-6)).count(), 2, "{t:?}");
}

#[test]
fn cut_by_a_t_slot_cutter_turning_a_corner_is_valid() {
    // OCCT 8.0.2's (and 7.9.3's) cut is a valid solid of volume 151161.4160; with the split edges left short of
    // their pcurves the checker found the faces unorientable.
    let read = |s: &str| occt_topo::brep_tools::read(s).unwrap().shape;
    let work = read(include_str!("data/t_slot_corner_work.brep"));
    let swept = read(include_str!("data/t_slot_corner_swept.brep"));
    let cut = Cut::new(work, swept);
    assert!(cut.is_done());
    assert!(is_valid(cut.shape()), "the cut fails the checker");
    let v = occt_gprop::volume_properties_eps(cut.shape(), 1e-9, false, false)
        .unwrap()
        .0
        .mass();
    assert!((v - 151_161.415_986).abs() < 1e-3, "volume {v}");
}
