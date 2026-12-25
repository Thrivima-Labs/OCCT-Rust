//! ShapeAnalysis_Wire::CheckSelfIntersectingEdge against `goldens/shapeanalysis_selfedge.json`: every edge of
//! planar faces bounded by looped, turning-back and random Beziers. The pcurve goes through Geom2dInt_GInter on
//! the one curve (its self-intersections), not through a curve-against-itself intersection.

use occt_shapeanalysis::shape_analysis::{outer_wire, ShapeAnalysisWire};
use occt_shapeanalysis::shape_extend::Status;
use occt_testkit::{golden, Agreement};
use occt_topo::{brep_tools, Face};

#[test]
fn check_self_intersecting_edge() {
    let mut agr = Agreement::default();
    let (mut edges, mut crossing) = (0, 0);
    for c in golden("shapeanalysis_selfedge") {
        let name = c["name"].as_str().unwrap();
        let face = Face::try_from(brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape).unwrap();
        let mut saw = ShapeAnalysisWire::from_wire_face(&outer_wire(&face), &face, 1e-6);
        for (i, want) in c["edges"].as_array().unwrap().iter().enumerate() {
            let want: Vec<f64> = want.as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
            let (res, p2, p3) = saw.check_self_intersecting_edge_pts(i as i32 + 1);
            let flags = [
                f64::from(u8::from(res)),
                f64::from(u8::from(saw.last_check_status(Status::Done1))),
                f64::from(u8::from(saw.last_check_status(Status::Fail1))),
                f64::from(u8::from(saw.last_check_status(Status::Fail2))),
                p2.len() as f64,
            ];
            assert_eq!(flags[..], want[..5], "{name} edge {}", i + 1);
            let got: Vec<f64> = p2
                .iter()
                .zip(&p3)
                .flat_map(|(a, b)| [a.param_on_first(), a.param_on_second(), b.x(), b.y(), b.z()])
                .collect();
            agr.check_all(&format!("{name} edge {}", i + 1), &got, &want[5..]);
            edges += 1;
            crossing += usize::from(res);
        }
    }
    assert!(edges > 100 && crossing > 10, "{edges} edges, {crossing} crossing");
    agr.assert_within("check_self_intersecting_edge", 0);
}
