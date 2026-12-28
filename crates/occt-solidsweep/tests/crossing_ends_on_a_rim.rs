//! Two halves of an upright ring carried along an S: at the end of the path the sheet one half's side sweeps comes
//! out through the end torus of the other. The two faces cross along a curve from one saddle point of the contact
//! to the other, tangent to the torus face's own edge there, and the curve runs out on that edge 0.03 short of the
//! saddle. The end is 2e-7 from the edge, whose tolerance is 5e-7, but beside its curve in the parameter plane, so
//! it was called outside the face, got no vertex, and the crossing (4.7 long) was dropped without a word. OCCT
//! 8.0.2 drops it too.

use std::sync::Arc;

use occt_bop::brepalgoapi::SectionApi;
use occt_geom::{BezierCurve, Curve, GeomCurve, HCurve, Surface};
use occt_gp::{Ax2, Dir, Pnt};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_solidsweep::{sweep_solid_general, PathMotion, PathOrientation};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Face, Shape, ShapeEnum};

fn half_ring(side: f64) -> Shape {
    let at = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.5), Dir::DY);
    let ring = MakeOneAxis::torus_axes(at, 1.5, 0.5).solid().unwrap().into_shape();
    let mut half = MakeBox::from_corners(&Pnt::new(0.0, -4.0, -4.0), &Pnt::new(side * 4.0, 4.0, 4.0));
    let mut op = occt_bop::Common::new(ring, half.solid().unwrap().into_shape());
    op.build();
    Explorer::find(op.shape(), ShapeEnum::Solid).current().clone()
}

fn faces(s: &Shape, wanted: impl Fn(&Surface) -> bool) -> Vec<Shape> {
    let (mut v, mut ex) = (Vec::new(), Explorer::find(s, ShapeEnum::Face));
    while ex.more() {
        let f = Face::try_from(ex.current().clone()).unwrap();
        if bt::surface(&f).0.is_some_and(|s| wanted(&s)) {
            v.push(ex.current().clone());
        }
        ex.next();
    }
    v
}

fn ends(s: &Shape) -> Vec<(Pnt, Pnt, f64)> {
    let (mut v, mut ex) = (Vec::new(), Explorer::find(s, ShapeEnum::Edge));
    while ex.more() {
        let (c, a, b) = bt::curve_transformed(&Edge::try_from(ex.current().clone()).unwrap()).unwrap();
        ex.next();
        let c = c.unwrap();
        let at: Vec<Pnt> = (0..=400).map(|k| c.value(a + (b - a) * f64::from(k) / 400.0).unwrap()).collect();
        v.push((at[0], at[400], at.windows(2).map(|w| w[0].distance(&w[1])).sum()));
    }
    v
}

#[test]
fn the_sheet_comes_out_through_the_end() {
    let poles = [(0.0, 0.0), (10.0, 0.0), (20.0, 20.0), (30.0, 20.0)];
    let poles = poles.iter().map(|&(x, y)| Pnt::new(x, y, 0.0)).collect();
    let curve: HCurve = Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
    let along = PathMotion::new(curve, PathOrientation::Follow { up: Dir::DZ });
    let front = sweep_solid_general(&half_ring(1.0), &along, 0.0, 1.0).unwrap();
    let back = sweep_solid_general(&half_ring(-1.0), &along, 0.0, 1.0).unwrap();

    // the saddles: where the ring's cut circle, at the end of the path, is touched top and bottom
    let saddles = [2.0980580675690916, -1.0980580675690916].map(|z| Pnt::new(30.0, 20.49029033784546, z));
    let (sheets, ends_there) = (faces(&front, |s| matches!(s, Surface::BSpline(_))), faces(&back, |s| matches!(s, Surface::Torus(_))));
    let mut crossed = 0;
    for a in &sheets {
        for b in &ends_there {
            let op = SectionApi::new(a.clone(), b.clone(), true);
            let edges = ends(op.shape());
            // the crossing itself, from one saddle nearly to the other
            let near = |p: &Pnt| saddles.iter().any(|s| s.distance(p) < 0.05);
            let long: Vec<_> = edges.iter().filter(|(p, q, l)| *l > 4.0 && *l < 5.0 && near(p) && near(q)).collect();
            if long.is_empty() {
                continue;
            }
            crossed += 1;
            // where it is handed over to the torus face's own edge is free, as they run within tolerance there: the way
            // from saddle to saddle is not
            let all: f64 = edges.iter().map(|e| e.2).sum();
            assert!((all - 4.7208).abs() < 5e-4, "{edges:?}");
            // and what is left of the way there, along the torus face's own edge: a chain without a gap
            for s in &saddles {
                assert!(edges.iter().any(|(p, q, _)| p.distance(s) < 1e-5 || q.distance(s) < 1e-5), "{edges:?}");
            }
            let open = |p: &Pnt| edges.iter().filter(|(a, b, _)| a.distance(p) < 1e-5 || b.distance(p) < 1e-5).count() == 1;
            let loose: Vec<&Pnt> = edges.iter().flat_map(|(p, q, _)| [p, q]).filter(|p| open(p)).collect();
            assert!(loose.iter().all(|p| near(p)), "{edges:?}");
            assert!(loose.len() <= 2, "a gap in the chain: {edges:?}");
        }
    }
    assert_eq!(crossed, 1, "the sheet's way out through the end torus is lost");
}
