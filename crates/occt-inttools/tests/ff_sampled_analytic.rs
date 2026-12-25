//! FaceFace on a cylinder and a sphere of the same radius, tangent along a circle where a ball's
//! sweep ends: IntPatch returns the section as analytic lines, which ALineToWLine samples into
//! walking lines. Their points are exact, so the tangency passes that make up for the walk's
//! uncertainty must leave them alone; when they thinned the points near the tangent ends the
//! approximation came out ten times looser than OCCT's (3.2e-3 for 2.9e-4).

use occt_inttools::{Context, FaceFace};
use occt_topo::{Face, Shape};

fn faces(text: &str) -> (Face, Face) {
    let pair: Shape = occt_topo::brep_tools::read(text).unwrap().shape;
    let mut it = occt_topo::topods::Iterator::new(&pair, true, true);
    let f1 = Face::from_shape_unchecked(it.value().clone());
    it.next();
    let f2 = Face::from_shape_unchecked(it.value().clone());
    (f1, f2)
}

fn curve_tolerances(text: &str) -> Vec<f64> {
    let (f1, f2) = faces(text);
    let mut ctx = Context::new();
    let mut ff = FaceFace::new();
    ff.set_parameters(true, true, true, 1e-7);
    ff.perform(&f1, &f2, &mut ctx).unwrap();
    assert!(ff.is_done());
    ff.lines().unwrap().iter().map(|c| c.tolerance()).collect()
}

/// A closed section: OCCT 8.0.2 approximates it to 2.899e-4.
#[test]
fn sampled_analytic_loop_keeps_its_points() {
    let tols = curve_tolerances(include_str!("data/sweep_end_sphere_loop.brep"));
    assert_eq!(tols.len(), 1);
    assert!(tols[0] < 3.0e-4, "tolerance {:e}", tols[0]);
}

/// Two arcs between the same two points: OCCT 8.0.2 gives 8.06e-5 for both.
#[test]
fn sampled_analytic_arcs_keep_their_points() {
    let tols = curve_tolerances(include_str!("data/sweep_end_sphere_pair.brep"));
    assert_eq!(tols.len(), 2);
    for t in tols {
        assert!(t < 9.0e-5, "tolerance {t:e}");
    }
}

/// A cylinder and a sphere meeting near the sphere's pole, along a curve that runs nearly along
/// the cylinder's axis: the analytic line's parameter (an angle of the cylinder) hardly turns
/// there, so the two vertices of the section were closer than ALineToWLine's parameter tolerance
/// and nothing was put between them. The chord came out with a tolerance of 4.65e-4 (OCCT 8.0.2
/// too) and its pcurve on the sphere sagged out of the face.
#[test]
fn sampled_analytic_fast_stretch_gets_points() {
    let tols = curve_tolerances(include_str!("data/cylinder_sphere_near_pole.brep"));
    assert_eq!(tols.len(), 1);
    assert!(tols[0] < 1.0e-7, "tolerance {:e}", tols[0]);
}
