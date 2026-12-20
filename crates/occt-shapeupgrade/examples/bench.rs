//! Single-threaded benchmark matching `oracle/shapeupgrade_bench.cpp`.

use std::f64::consts::PI;
use std::sync::Arc;
use std::time::Instant;

use occt_bop::brepalgoapi::Fuse;
use occt_brepbuilder::make_edge::MakeEdge;
use occt_brepbuilder::make_face::MakeFace;
use occt_brepbuilder::make_wire::MakeWire;
use occt_geom::{BSplineCurve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Circ, Dir, Pln, Pnt};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_shapeupgrade::{
    c0_bspline_to_sequence_of_c1_bspline_curve_3d, RemoveInternalWires, ShapeDivideAngle,
    UnifySameDomain,
};
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::{top_exp, Shape, ShapeEnum};

fn count(s: &Shape, t: ShapeEnum) -> u64 {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent() as u64
}

fn bench<F: FnMut() -> u64>(name: &str, iters: usize, mut f: F) {
    let mut best = f64::INFINITY;
    let mut chk = 0u64;
    for _ in 0..5 {
        let t0 = Instant::now();
        let mut s = 0u64;
        for _ in 0..iters {
            s = s.wrapping_add(f());
        }
        let ns = t0.elapsed().as_secs_f64() * 1e9 / iters as f64;
        if ns < best {
            best = ns;
        }
        chk = s;
    }
    println!("{name:<24} {best:10.1} {chk}");
}

fn main() {
    let b1: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 0.0), 10.0, 10.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let b2: Shape = MakeBox::from_pnt(&Pnt::new(10.0, 0.0, 0.0), 10.0, 10.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let mut fb = Fuse::new(b1, b2);
    fb.build();
    let fused_boxes = fb.shape().clone();

    let lb1: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 0.0), 20.0, 5.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let lb2: Shape = MakeBox::from_pnt(&Pnt::new(0.0, 5.0, 0.0), 5.0, 15.0, 10.0)
        .solid()
        .unwrap()
        .into();
    let mut fl = Fuse::new(lb1, lb2);
    fl.build();
    let l_bracket = fl.shape().clone();

    let ax1 = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let ax2 = Ax2::new(
        Pnt::new(0.0, 0.0, 0.0),
        Dir::new(0.0, 0.0, 1.0).unwrap(),
        Dir::new(-1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    let mut fc = Fuse::new(
        MakeOneAxis::cylinder_axes_angle(ax1, 5.0, 10.0, PI)
            .unwrap()
            .solid()
            .unwrap()
            .into(),
        MakeOneAxis::cylinder_axes_angle(ax2, 5.0, 10.0, PI)
            .unwrap()
            .solid()
            .unwrap()
            .into(),
    );
    fc.build();
    let cyl_halves = fc.shape().clone();

    let pln = Pln::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let s: HSurface = Arc::new(Surface::Plane(Plane::from_pln(&pln)));
    let pts = [
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(100.0, 0.0, 0.0),
        Pnt::new(100.0, 100.0, 0.0),
        Pnt::new(0.0, 100.0, 0.0),
    ];
    let mut mw = MakeWire::new();
    for i in 0..4 {
        let e = MakeEdge::from_points(&pts[i], &pts[(i + 1) % 4])
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let mut mf = MakeFace::surface_wire(&s, mw.wire().unwrap(), true).unwrap();
    let radii = [1.0, 3.0, 8.0];
    let cx = [20.0, 50.0, 75.0];
    for i in 0..3 {
        let ax = Ax2::from_pnt_dir(Pnt::new(cx[i], 50.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
        let c = Circ::new(ax, radii[i]).unwrap();
        let hc: HCurve = MakeEdge::circle(&c);
        let e = MakeEdge::curve(&hc).unwrap().edge().unwrap().clone();
        let mut hmw = MakeWire::new();
        hmw.add_edge(&e).unwrap();
        let hw = hmw.wire().unwrap().reversed();
        mf.add(&hw).unwrap();
    }
    let plate: Shape = mf.face_result().unwrap().clone().into();

    let cyl: Shape = MakeOneAxis::cylinder(5.0, 10.0).solid().unwrap().into();

    let c0 = BSplineCurve::new(
        vec![
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(1.0, 2.0, 0.0),
            Pnt::new(2.0, 0.0, 0.0),
            Pnt::new(3.0, 0.0, 1.0),
            Pnt::new(4.0, 2.0, 1.0),
            Pnt::new(5.0, 0.0, 1.0),
            Pnt::new(6.0, 1.0, 0.0),
        ],
        vec![0.0, 1.0, 2.0],
        vec![4, 3, 4],
        3,
        false,
    )
    .unwrap();

    bench("unify_fused_boxes", 50, || {
        let mut u = UnifySameDomain::from_shape(fused_boxes.clone(), true, true, false);
        u.build();
        count(u.shape(), ShapeEnum::Face) * 100 + count(u.shape(), ShapeEnum::Edge)
    });
    bench("unify_l_bracket", 50, || {
        let mut u = UnifySameDomain::from_shape(l_bracket.clone(), true, true, false);
        u.build();
        count(u.shape(), ShapeEnum::Face) * 100 + count(u.shape(), ShapeEnum::Edge)
    });
    bench("unify_cyl_halves", 50, || {
        let mut u = UnifySameDomain::from_shape(cyl_halves.clone(), true, true, false);
        u.build();
        count(u.shape(), ShapeEnum::Face) * 100 + count(u.shape(), ShapeEnum::Edge)
    });
    bench("remove_internal_wires", 200, || {
        let mut r = RemoveInternalWires::from_shape(plate.clone());
        r.set_min_area(50.0);
        r.perform();
        count(r.get_result(), ShapeEnum::Wire)
    });
    bench("divide_angle_cyl", 200, || {
        let mut d = ShapeDivideAngle::from_shape(PI / 2.0, cyl.clone());
        d.perform(true);
        count(d.result(), ShapeEnum::Face)
    });
    bench("c0_to_c1_3d", 2000, || {
        c0_bspline_to_sequence_of_c1_bspline_curve_3d(&c0)
            .unwrap()
            .map(|v| v.len() as u64)
            .unwrap_or(0)
    });
}
