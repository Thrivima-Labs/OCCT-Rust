//! The start points of IntPatch's walks, which FaceFace takes from IntPolyh on a grid of sample
//! points of each face. OCCT's IntTools_FaceFace hands IntPatch IntTools_TopolTools, whose
//! sampling overrides Adaptor3d_TopolTool's.

use occt_geom::GeomCurve;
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

/// Two bull-nose corner tori that touch along the floor they both end on. IntPatch starts its
/// walks from IntPolyh's points on a grid that IntTools_TopolTool sizes (50 x 10 on these tori);
/// with Adaptor3d_TopolTool's 15 x 15 one piece of the section was never walked. OCCT 8.0.2 gives
/// four curves, the last from (18.4842, 3.8332, 41.0021) to (18.1614, 5.4793, 41).
#[test]
fn tori_sections_start_from_int_tools_samples() {
    let (f1, f2) = faces(include_str!("data/groove_plunge_tori.brep"));
    let mut ctx = Context::new();
    let mut ff = FaceFace::new();
    ff.set_parameters(true, true, true, 1e-7);
    ff.perform(&f1, &f2, &mut ctx).unwrap();
    assert!(ff.is_done());
    let lines = ff.lines().unwrap();
    assert_eq!(lines.len(), 4);
    let c = lines[3].curve().unwrap();
    let (a, b) = (
        c.d0(c.first_parameter()).unwrap(),
        c.d0(c.last_parameter()).unwrap(),
    );
    let near =
        |p: &occt_gp::Pnt, q: [f64; 3]| p.distance(&occt_gp::Pnt::new(q[0], q[1], q[2])) < 1e-4;
    assert!(near(&a, [18.4842, 3.8332, 41.0021]), "start {a:?}");
    assert!(near(&b, [18.1614, 5.4793, 41.0]), "end {b:?}");
}
