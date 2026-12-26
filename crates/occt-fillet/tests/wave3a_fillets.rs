use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use occt_bop::interference::boundary_normals;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeVertex, MakeWire};
use occt_brepbuilder2::brep_lib::regularity::SLProps;
use occt_extrema2::brep_extrema::DistShapeShape;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_fillet::MakeFillet;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{Circle, Curve, GeomSurface, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt};
use occt_prim::MakeRevol;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{edge as to_edge, face as to_face};
use occt_topo::{Edge, IndexedMapOfShape, Shape, ShapeEnum};

fn all_edges(s: &Shape) -> Vec<Edge> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_edge(map.find_key(i)).ok())
        .filter(|e| !bt::degenerated(e))
        .collect()
}

#[test]
fn diag_turned_rim_torus_b31() {
    let major = 23.756359346389196_f64;
    let tube = 3.192440839842468_f64;
    let r_fil = 0.47542468288582385_f64;

    let p0 = Pnt::new(major, 0.0, 0.0);
    let p1 = Pnt::new(major + tube, 0.0, 0.0);
    let p2 = Pnt::new(major, 0.0, tube);

    let e1 = MakeEdge::from_points(&p0, &p1).unwrap().edge().unwrap().clone();
    let ax_arc = Ax2::new(p0, Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    let circ = Arc::new(Curve::Circle(Circle::new(ax_arc, tube).unwrap()));
    let e2 = MakeEdge::curve_params(&circ, 0.0, FRAC_PI_2).unwrap().edge().unwrap().clone();
    let e3 = MakeEdge::from_points(&p2, &p0).unwrap().edge().unwrap().clone();

    let mut mw = MakeWire::new();
    mw.add_edge(&e1).unwrap();
    mw.add_edge(&e2).unwrap();
    mw.add_edge(&e3).unwrap();
    let pln_xz = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
    )));
    let prof = MakeFace::surface_wire(&pln_xz, mw.wire().unwrap(), true).unwrap().face_result().unwrap().clone();

    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let solid = MakeRevol::new(prof.as_shape(), &axis, 2.0 * PI, false).unwrap().shape().clone();

    let pick = Pnt::new(-21.734970606409274, 15.932008166454246, 0.0);
    let v_pick = MakeVertex::new(&pick).into_shape();
    let mut target_e = None;
    let mut best_d = f64::INFINITY;
    for e in all_edges(&solid) {
        if let Ok(dist) = DistShapeShape::new(e.as_shape(), &v_pick, ExtFlag::Min, ExtAlgo::Grad, 1) {
            if let Ok(d) = dist.value() {
                if d < best_d {
                    best_d = d;
                    target_e = Some(e);
                }
            }
        }
    }
    let target_e = target_e.unwrap();
    eprintln!("Picked edge dist={best_d:.3e}");

    let mut mk = MakeFillet::new(solid);
    mk.add_radius(r_fil, &target_e);
    mk.build();
    assert!(mk.is_done(), "fillet build failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap().clone();

    let pt0 = Pnt::new(14.280977236428559, 22.241304263634653, 0.0);
    let norms = boundary_normals(&res, &[pt0], 1e-6).unwrap();
    eprintln!("boundary_normals at pt0 = {:?}", norms);

    let v0 = MakeVertex::new(&pt0).into_shape();
    let mut ex = Explorer::find(&res, ShapeEnum::Face);
    let mut idx = 0;
    while ex.more() {
        let f = to_face(ex.current()).unwrap();
        let (surf_opt, loc) = bt::surface(&f);
        let d_obj = DistShapeShape::new(f.as_shape(), &v0, ExtFlag::Min, ExtAlgo::Grad, 1).ok();
        let d = d_obj.as_ref().and_then(|dd| dd.value().ok());
        let sname = match surf_opt.as_ref().map(|s| s.as_ref()) {
            Some(Surface::Plane(pl)) => {
                eprintln!("  Plane dir={:?}", pl.axis().direction());
                "Plane"
            }
            Some(Surface::Cylinder(_)) => "Cylinder",
            Some(Surface::Torus(_)) => "Torus",
            Some(Surface::BSpline(_)) => "BSpline",
            Some(Surface::Sphere(_)) => "Sphere",
            Some(Surface::Revolution(_)) => "Revolution",
            _ => "Other",
        };
        eprintln!("Face {idx}: {sname} ori={:?} dist={:?} loc_id={}", f.orientation(), d, loc.is_identity());
        if let (Some(surf), Some(dv), Some(dd)) = (surf_opt, d, d_obj) {
            if dv < 1e-2 {
                eprintln!("  nb_sol={:?} support_type={:?}", dd.nb_solution(), dd.support_type_shape1(1));
                if let Ok(uv) = dd.par_on_face_s1(1) {
                    eprintln!("  par_on_face_s1={:?}", uv);
                }
                if let Ok(t) = dd.par_on_edge_s1(1) {
                    eprintln!("  par_on_edge_s1={:?}", t);
                }
                if let Ok(s1) = dd.support_on_shape1(1) {
                    eprintln!("  support_on_shape1={:?}", s1.shape_type());
                    if let Ok(e) = to_edge(&s1) {
                        let (pc, fp, lp, _) = bt::curve_on_surface(&e, &f);
                        eprintln!("  edge pcurve={:?} range=[{fp},{lp}]", pc.is_some());
                        if let (Some(pc), Ok(t)) = (pc, dd.par_on_edge_s1(1)) {
                            if let Ok(uv) = pc.value(t) {
                                eprintln!("  pc(t) = ({}, {}) -> S(uv)={:?}", uv.x(), uv.y(), surf.value(uv.x(), uv.y()));
                                let pr = SLProps::new(&surf, uv.x(), uv.y(), 1, 1e-9).ok().and_then(|p| p.normal());
                                eprintln!("  SLProps at pc(t) = {:?}", pr);
                            }
                        }
                    }
                }
                if let Surface::BSpline(bs) = surf.as_ref() {
                    let (u0, u1, v0b, v1b) = bs.bounds();
                    eprintln!("  BSpline bounds: u=[{u0},{u1}] v=[{v0b},{v1b}]");
                    let mut best = (f64::INFINITY, 0.0, 0.0);
                    for iu in 0..=4000 {
                        let u = u0 + (u1 - u0) * (iu as f64 / 4000.0);
                        for &v in &[v0b, v1b] {
                            if let Ok(q) = bs.d0(u, v) {
                                let dd = q.distance(&pt0);
                                if dd < best.0 { best = (dd, u, v); }
                            }
                        }
                    }
                    eprintln!("  Closest boundary on BSpline: d={:.3e} at u={:.6}, v={:.6}", best.0, best.1, best.2);
                    if let Ok(props) = SLProps::new(&surf, best.1, best.2, 1, 1e-9) {
                        eprintln!("  SLProps normal at closest: {:?}", props.normal());
                    }
                }
            }
        }
        idx += 1;
        ex.next();
    }
    assert!(norms[0].is_some(), "pt0 normal was None!");
}

#[test]
fn diag_edge_turning_convex_to_concave() {
    use occt_bop::Fuse;
    use occt_gprop::brep_gprop;
    use occt_prim::api::MakeBox;

    let block = MakeBox::from_corners(&Pnt::new(-10.0, -10.0, 0.0), &Pnt::new(10.0, 10.0, 10.0))
        .solid()
        .unwrap()
        .into_shape();
    let boss = MakeBox::from_corners(&Pnt::new(5.0, -5.0, 10.0), &Pnt::new(15.0, 5.0, 15.0))
        .solid()
        .unwrap()
        .into_shape();
    let base = Fuse::new(block, boss).shape().clone();

    let pick_edge = |pt: Pnt| -> Edge {
        let v = MakeVertex::new(&pt).into_shape();
        all_edges(&base)
            .into_iter()
            .min_by(|a, b| {
                let da = DistShapeShape::new(a.as_shape(), &v, ExtFlag::Min, ExtAlgo::Grad, 1)
                    .ok()
                    .and_then(|d| d.value().ok())
                    .unwrap_or(f64::INFINITY);
                let db = DistShapeShape::new(b.as_shape(), &v, ExtFlag::Min, ExtAlgo::Grad, 1)
                    .ok()
                    .and_then(|d| d.value().ok())
                    .unwrap_or(f64::INFINITY);
                da.partial_cmp(&db).unwrap()
            })
            .unwrap()
    };

    let r = 1.0;
    let e1 = pick_edge(Pnt::new(7.5, -5.0, 10.0));
    let e2 = pick_edge(Pnt::new(7.5, 5.0, 10.0));
    let e3 = pick_edge(Pnt::new(10.0, 0.0, 10.0));

    let mut mk = MakeFillet::new(base.clone());
    mk.add_radius(r, &e1);
    mk.add_radius(r, &e2);
    mk.add_radius(r, &e3);
    mk.build();
    assert!(mk.is_done(), "failed: {:?}", mk.last_error());
    let res = mk.shape().unwrap().clone();
    let vol = brep_gprop::volume_properties(&res, false, false).unwrap().mass();
    let area = brep_gprop::surface_properties(&res, false).unwrap().mass();
    let want_v = 4500.0 + 20.0 * r * r * (1.0 - std::f64::consts::FRAC_PI_4);
    let want_a = 1900.0 + 20.0 * r * (FRAC_PI_2 - 2.0) + 6.0 * r * r * (1.0 - std::f64::consts::FRAC_PI_4);
    eprintln!("edge_turning concave: vol={vol:.9} want={want_v:.9} diff={:+.6}", vol - want_v);
    eprintln!("edge_turning concave: area={area:.9} want={want_a:.9} diff={:+.6}", area - want_a);
    let mut ex = Explorer::find(&res, ShapeEnum::Face);
    let mut counts = std::collections::BTreeMap::<&'static str, usize>::new();
    while ex.more() {
        let f = to_face(ex.current()).unwrap();
        let sname = match bt::surface(&f).0.as_ref().map(|s| s.as_ref()) {
            Some(Surface::Plane(_)) => "Plane",
            Some(Surface::Cylinder(_)) => "Cylinder",
            Some(Surface::Torus(_)) => "Torus",
            Some(Surface::Sphere(_)) => "Sphere",
            Some(Surface::BSpline(_)) => "BSpline",
            _ => "Other",
        };
        *counts.entry(sname).or_default() += 1;
        ex.next();
    }
    eprintln!("  face types: {:?}", counts);

    assert!((vol - want_v).abs() < 1e-5, "vol diff={}", vol - want_v);
    assert!((area - want_a).abs() < 1e-5, "area diff={}", area - want_a);
}

#[test]
fn diag_dies_out_both_and_sloped_conic() {
    use occt_bop::{Cut, Fuse};
    use occt_geom::GeomCurve;
    use occt_prim::api::{MakeBox, MakeOneAxis};
    use occt_prim::prism::MakePrism;
    use occt_gp::Vec3;

    // 1. dies-out both=true (convex)
    let a = 5.0;
    let block = MakeBox::from_corners(&Pnt::new(-6.0, -12.0, -6.0), &Pnt::new(16.0, 6.0, 12.0))
        .solid()
        .unwrap()
        .into_shape();
    let w = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(a, 0.0, -7.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
        a,
        20.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let t = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(a, -13.0, 0.0), Dir::new(0.0, 1.0, 0.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
        a,
        20.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let w_box = MakeBox::from_corners(&Pnt::new(0.0, 0.0, -7.0), &Pnt::new(10.0, 7.0, 13.0))
        .solid()
        .unwrap()
        .into_shape();
    let t_box = MakeBox::from_corners(&Pnt::new(0.0, -13.0, -7.0), &Pnt::new(10.0, 7.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    let c1 = Fuse::new(w, w_box).shape().clone();
    let c2 = Fuse::new(t, t_box).shape().clone();
    let cutters = Fuse::new(c1, c2).shape().clone();
    let base = Cut::new(block, cutters).shape().clone();

    let pick = Pnt::new(5.0, -5.0, 5.0);
    let v_pick = MakeVertex::new(&pick).into_shape();
    let edges = all_edges(&base);
    let mut cyl_edges = Vec::new();
    for e in &edges {
        if let Ok(dist) = DistShapeShape::new(e.as_shape(), &v_pick, ExtFlag::Min, ExtAlgo::Grad, 1) {
            if let Ok(d) = dist.value() {
                if d < 3.0 {
                    let (v0, v1) = top_exp::vertices(e, false);
                    eprintln!("  dies_out edge near pick: d={d:.4} v0={:?} v1={:?}", bt::pnt(&v0), bt::pnt(&v1));
                    cyl_edges.push((d, e.clone()));
                }
            }
        }
    }
    cyl_edges.sort_by(|a, b| a.0.total_cmp(&b.0));
    let target = cyl_edges[0].1.clone();
    let mut mk = MakeFillet::new(base);
    mk.add_radius(2.0, &target);
    mk.build();
    eprintln!("dies_out both=true result: done={} err={:?}", mk.is_done(), mk.last_error());

    // 2. sloped_rim 4-conic circle (using BezierCurve::new_rational like adapter!)
    use occt_geom::BezierCurve;
    let p_a = Pnt::new(-9.0, 9.0, 0.0);
    let p_b = Pnt::new(9.0, 9.0, 0.0);
    let p_c = Pnt::new(9.0, 9.0, 7.5 - 9.0 / 4.0);
    let p_d = Pnt::new(-9.0, 9.0, 7.5 + 9.0 / 4.0);
    let mut mw_b = MakeWire::new();
    for (q0, q1) in [(p_a, p_b), (p_b, p_c), (p_c, p_d), (p_d, p_a)] {
        mw_b.add_edge(MakeEdge::from_points(&q0, &q1).unwrap().edge().unwrap()).unwrap();
    }
    let pln_b = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 9.0, 0.0), Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
    )));
    let f_b = MakeFace::surface_wire(&pln_b, mw_b.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
    let sblock = MakePrism::new(f_b.as_shape(), &Vec3::new(0.0, -18.0, 0.0), false, true).unwrap().shape.clone();

    let r = 3.0;
    let w_q = std::f64::consts::FRAC_1_SQRT_2;
    let quads = [
        (Pnt::new(r, 0.0, 0.0), Pnt::new(r, r, 0.0), Pnt::new(0.0, r, 0.0)),
        (Pnt::new(0.0, r, 0.0), Pnt::new(-r, r, 0.0), Pnt::new(-r, 0.0, 0.0)),
        (Pnt::new(-r, 0.0, 0.0), Pnt::new(-r, -r, 0.0), Pnt::new(0.0, -r, 0.0)),
        (Pnt::new(0.0, -r, 0.0), Pnt::new(r, -r, 0.0), Pnt::new(r, 0.0, 0.0)),
    ];
    let mut mw_c = MakeWire::new();
    for (qa, qm, qb) in quads {
        let c = Arc::new(Curve::Bezier(
            BezierCurve::new_rational(vec![qa, qm, qb], vec![1.0, w_q, 1.0]).unwrap(),
        ));
        mw_c.add_edge(MakeEdge::curve(&c).unwrap().edge().unwrap()).unwrap();
    }
    let pln_xy = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
    )));
    let f_c = MakeFace::surface_wire(&pln_xy, mw_c.wire().unwrap(), true).unwrap().face_result().unwrap().clone();
    let boss = MakePrism::new(f_c.as_shape(), &Vec3::new(0.0, 0.0, 16.0), false, true).unwrap().shape.clone();
    let sloped_base = Fuse::new(sblock, boss).shape().clone();

    let mut rim_edges = Vec::new();
    for e in all_edges(&sloped_base) {
        if let Ok((Some(c), a, b)) = bt::curve_transformed(&e) {
            if let Ok(pm) = c.d0(0.5 * (a + b)) {
                let z_exp = 7.5 - pm.x() / 4.0;
                if (pm.z() - z_exp).abs() < 1e-3 && (pm.x().hypot(pm.y()) - r).abs() < 1e-2 {
                    rim_edges.push(e);
                }
            }
        }
    }
    eprintln!("sloped_rim 4-conic (Bezier) found {} rim edges", rim_edges.len());
    let mut mk2 = MakeFillet::new(sloped_base);
    mk2.add_radius(1.0, &rim_edges[0]);
    mk2.build();
    eprintln!("sloped_rim 4-conic (Bezier, 1 seed) result: done={} err={:?}", mk2.is_done(), mk2.last_error());
}

#[test]
fn turned_wall_curved_rim_riding() {
    use occt_bop::{Cut, Fuse};
    use occt_prim::api::{MakeBox, MakeOneAxis};

    let drum = MakeOneAxis::cylinder_axes(
        Ax2::new(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap(),
        8.0,
        9.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let bar = MakeOneAxis::cylinder_axes(
        Ax2::new(
            Pnt::new(-12.0, 0.0, 3.25),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
            Dir::new(0.0, 1.0, 0.0).unwrap(),
        )
        .unwrap(),
        2.5,
        24.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let plate = MakeBox::from_corners(&Pnt::new(-12.0, -12.0, -4.0), &Pnt::new(12.0, 12.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();

    // Concave hole rim in turned wall
    let hole_base =
        Cut::new(Fuse::new(plate, drum.clone()).shape().clone(), bar.clone()).shape().clone();
    let pick_hole = Pnt::new(0.0, 8.0, 0.0);
    let v_p = MakeVertex::new(&pick_hole).into_shape();
    let e_hole = all_edges(&hole_base)
        .into_iter()
        .min_by(|a, b| {
            let da = DistShapeShape::new(a.as_shape(), &v_p, ExtFlag::Min, ExtAlgo::Grad, 1)
                .ok()
                .and_then(|d| d.value().ok())
                .unwrap_or(1e9);
            let db = DistShapeShape::new(b.as_shape(), &v_p, ExtFlag::Min, ExtAlgo::Grad, 1)
                .ok()
                .and_then(|d| d.value().ok())
                .unwrap_or(1e9);
            da.total_cmp(&db)
        })
        .unwrap();
    let mut mk_h = MakeFillet::new(hole_base);
    mk_h.add_radius(1.5, &e_hole);
    mk_h.build();
    assert!(mk_h.is_done(), "turned-wall HOLE failed: {:?}", mk_h.last_error());
    assert!(
        occt_gprop::brep_gprop::volume_properties(mk_h.shape().unwrap(), true, false)
            .unwrap()
            .mass()
            > 3825.0
    );

    // Convex rod root in turned wall
    let rod_base = Fuse::new(drum, bar).shape().clone();
    let e_rod = all_edges(&rod_base)
        .into_iter()
        .min_by(|a, b| {
            let da = DistShapeShape::new(a.as_shape(), &v_p, ExtFlag::Min, ExtAlgo::Grad, 1)
                .ok()
                .and_then(|d| d.value().ok())
                .unwrap_or(1e9);
            let db = DistShapeShape::new(b.as_shape(), &v_p, ExtFlag::Min, ExtAlgo::Grad, 1)
                .ok()
                .and_then(|d| d.value().ok())
                .unwrap_or(1e9);
            da.total_cmp(&db)
        })
        .unwrap();
    let mut mk_r = MakeFillet::new(rod_base);
    mk_r.add_radius(1.5, &e_rod);
    mk_r.build();
    assert!(mk_r.is_done(), "turned-wall ROD failed: {:?}", mk_r.last_error());
    assert!(
        occt_gprop::brep_gprop::volume_properties(mk_r.shape().unwrap(), true, false)
            .unwrap()
            .mass()
            < 1950.0
    );
}

#[test]
fn diag_crowned_bar_wider() {
    use occt_bop::{Common, Fuse};
    use occt_prim::api::{MakeBox, MakeOneAxis};

    let b = 1.5_f64;
    let rc = 3.0_f64;
    let zc = 2.5_f64;
    let long = 14.0_f64;
    let z_edge = zc + (rc * rc - b * b).sqrt();

    let blk = MakeBox::from_corners(&Pnt::new(0.0, -b, 0.0), &Pnt::new(long, b, zc + rc + 1.0))
        .solid()
        .unwrap()
        .into_shape();
    let crown_cyl = MakeOneAxis::cylinder_axes(
        Ax2::new(
            Pnt::new(-1.0, 0.0, zc),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
            Dir::new(0.0, 1.0, 0.0).unwrap(),
        )
        .unwrap(),
        rc,
        long + 2.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let lower_blk = MakeBox::from_corners(&Pnt::new(0.0, -b, 0.0), &Pnt::new(long, b, zc))
        .solid()
        .unwrap()
        .into_shape();
    let bar = Fuse::new(lower_blk, Common::new(blk, crown_cyl).shape().clone()).shape().clone();
    let hub = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap(),
        4.0,
        3.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let base = Fuse::new(bar, hub).shape().clone();

    let pick = |s: &Shape, pt: Pnt| -> Edge {
        let vp = MakeVertex::new(&pt).into_shape();
        all_edges(s)
            .into_iter()
            .min_by(|a, b| {
                let da = DistShapeShape::new(a.as_shape(), &vp, ExtFlag::Min, ExtAlgo::Grad, 1).ok().and_then(|d| d.value().ok()).unwrap_or(1e9);
                let db = DistShapeShape::new(b.as_shape(), &vp, ExtFlag::Min, ExtAlgo::Grad, 1).ok().and_then(|d| d.value().ok()).unwrap_or(1e9);
                da.total_cmp(&db)
            })
            .unwrap()
    };

    // Call 1: wall rounds rw = 0.8
    let x_wall = (16.0_f64 - b * b).sqrt();
    let e_w1 = pick(&base, Pnt::new(x_wall, b, 1.5));
    let e_w2 = pick(&base, Pnt::new(x_wall, -b, 1.5));
    let mut mk1 = MakeFillet::new(base);
    mk1.add_radius(0.8, &e_w1);
    mk1.add_radius(0.8, &e_w2);
    mk1.build();
    assert!(mk1.is_done(), "call 1 failed: {:?}", mk1.last_error());
    let s1 = mk1.shape().unwrap().clone();

    // Call 2: end top arc ra = 0.8
    let e_end = pick(&s1, Pnt::new(long, 0.0, zc + rc));
    let mut mk2 = MakeFillet::new(s1);
    mk2.add_radius(0.8, &e_end);
    mk2.build();
    assert!(mk2.is_done(), "call 2 failed: {:?}", mk2.last_error());
    let s2 = mk2.shape().unwrap().clone();

    // Call 3: side rounds rb = 0.6 (two-calls exact)
    let es1 = pick(&s2, Pnt::new(7.0, b, z_edge));
    let es2 = pick(&s2, Pnt::new(7.0, -b, z_edge));
    let mut mk3 = MakeFillet::new(s2);
    mk3.add_radius(0.6, &es1);
    mk3.add_radius(0.6, &es2);
    mk3.build();
    assert!(mk3.is_done(), "call 3 rb=0.6 failed: {:?}", mk3.last_error());
    let vol3 = occt_gprop::brep_gprop::volume_properties(mk3.shape().unwrap(), true, false)
        .unwrap()
        .mass();
    assert!((vol3 - 339.573197287).abs() < 1e-4, "vol3={vol3}");
}

#[test]
fn sphere_cyl_off_axis_pole_touch() {
    use occt_bop::{Cut, Fuse};
    use occt_geom::GeomCurve;
    use occt_prim::api::MakeOneAxis;

    let dz = Dir::new(0.0, 0.0, 1.0).unwrap();
    let dx = Dir::new(1.0, 0.0, 0.0).unwrap();
    let sph = MakeOneAxis::sphere_axes(Ax2::new(Pnt::new(0.0, 0.0, 0.0), dz, dx).unwrap(), 10.0)
        .solid()
        .unwrap()
        .clone()
        .into_shape();
    let cyl = MakeOneAxis::cylinder_axes(
        Ax2::new(Pnt::new(4.0, 0.0, -14.0), dz, dx).unwrap(),
        3.0,
        28.0,
    )
    .solid()
    .unwrap()
    .clone()
    .into_shape();

    for (label, base) in [
        ("cut", Cut::new(sph.clone(), cyl.clone()).shape().clone()),
        ("fuse", Fuse::new(sph.clone(), cyl.clone()).shape().clone()),
    ] {
        // Pick the upper intersection edge near (7, 0, sqrt(51))
        let target = Pnt::new(7.0, 0.0, 51.0_f64.sqrt());
        let mut best_e = None;
        let mut best_d = f64::INFINITY;
        let mut ex = Explorer::find(&base, ShapeEnum::Edge);
        while ex.more() {
            let e = to_edge(ex.current()).unwrap().clone();
            if let Ok((Some(c), t0, t1)) = bt::curve_transformed(&e) {
                if let Ok(pm) = c.d0(0.5 * (t0 + t1)) {
                    if pm.z() > 5.0 {
                        let d0 = c.d0(t0).unwrap().distance(&target);
                        let d1 = c.d0(t1).unwrap().distance(&target);
                        let d = d0.min(d1);
                        if d < best_d {
                            best_d = d;
                            best_e = Some(e);
                        }
                    }
                }
            }
            ex.next();
        }
        let mut mk = MakeFillet::new(base);
        mk.add_radius(1.0, best_e.as_ref().unwrap());
        mk.build();
        assert!(mk.is_done(), "[{label}] failed: {:?}", mk.last_error());
    }
}


