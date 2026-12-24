//! Edge blends with non-circular sections (`MakeFillet::add_section`): conic, elliptic
//! (asymmetric), curvature-continuous and caller-defined Bézier sections. Not in OCCT, whose blends
//! are always circular, so the references are closed forms; where a section reduces to the circular
//! round, the result is checked against `add_radius` on the same edge. Also the variable radius
//! made as the envelope of its rolling balls (`VariableSection::Envelope`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_bop::{Common, Cut};
use occt_fillet::{BlendSection, FilletShape, MakeFillet, VariableSection};
use occt_geom::{GeomCurve, Plane, Surface};
use occt_gp::{Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{edge as to_edge, face as to_face, vertex as to_vertex};
use occt_topo::{Edge, Face, IndexedMapOfShape, Shape, ShapeEnum};

fn edges(s: &Shape) -> Vec<Edge> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut map);
    (1..=map.extent())
        .filter_map(|i| to_edge(map.find_key(i)).ok())
        .filter(|e| !bt::degenerated(e))
        .collect()
}

fn faces(s: &Shape) -> Vec<Face> {
    let mut map = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut map);
    (1..=map.extent()).filter_map(|i| to_face(map.find_key(i)).ok()).collect()
}

fn edge_mid(e: &Edge) -> Pnt {
    let (Some(c), a, b) = bt::curve_transformed(e).unwrap() else {
        panic!("edge without curve")
    };
    c.value(0.5 * (a + b)).unwrap()
}

fn edge_at(s: &Shape, p: Pnt) -> Edge {
    edges(s)
        .into_iter()
        .find(|e| edge_mid(e).distance(&p) < 1e-6)
        .unwrap_or_else(|| panic!("no edge with midpoint {p:?}"))
}

/// The edge whose every point satisfies `pred` (checked at its ends and middle).
fn edge_where(s: &Shape, pred: impl Fn(&Pnt) -> bool) -> Edge {
    edges(s)
        .into_iter()
        .find(|e| {
            let (Some(c), a, b) = bt::curve_transformed(e).unwrap() else { return false };
            [a, 0.5 * (a + b), b].iter().all(|&t| pred(&c.value(t).unwrap()))
        })
        .expect("no such edge")
}

/// The face all of whose vertices satisfy `pred`.
fn face_where(s: &Shape, pred: impl Fn(&Pnt) -> bool) -> Face {
    faces(s)
        .into_iter()
        .find(|f| {
            let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
            let mut any = false;
            while ex.more() {
                any = true;
                if !pred(&bt::pnt(&to_vertex(ex.current()).unwrap())) {
                    return false;
                }
                ex.next();
            }
            any
        })
        .expect("no such face")
}

fn vol_area(s: &Shape) -> (f64, f64) {
    let (vp, _) = brep_gprop::volume_properties_gk(s, 1e-9, false, true, false, false, false).unwrap();
    let (sp, _) = brep_gprop::surface_properties_eps(s, 1e-9, false).unwrap();
    (vp.mass(), sp.mass())
}

fn assert_valid(label: &str, s: &Shape) {
    let ana = match Analyzer::new(s, true) {
        Ok(a) => a,
        Err(occt_check::Error::NotImplemented(_)) => Analyzer::new(s, false).unwrap(),
        Err(e) => panic!("{label}: {e}"),
    };
    assert!(ana.is_valid(s).unwrap(), "{label}: invalid result");
}

fn assert_close(label: &str, got: f64, want: f64, rel: f64) {
    assert!(
        (got - want).abs() <= rel * want.abs().max(1e-300),
        "{label}: got {got}, want {want} (rel err {:e})",
        (got - want).abs() / want.abs()
    );
}

fn section_blend(s: &Shape, e: &Edge, sec: BlendSection, d1: f64, d2: f64, f: Option<&Face>) -> Shape {
    let mut mk = MakeFillet::new(s.clone());
    mk.add_section(sec, d1, d2, e, f).unwrap();
    mk.build();
    assert!(mk.is_done(), "section blend failed: {:?}", mk.last_error());
    mk.shape().unwrap().clone()
}

fn block() -> Shape {
    MakeBox::new(20.0, 10.0, 10.0).solid().unwrap().as_shape().clone()
}

fn cylinder(r: f64, h: f64) -> Shape {
    let ax2 = Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap())
        .unwrap();
    MakeOneAxis::cylinder_axes(ax2, r, h).solid().unwrap().as_shape().clone()
}

fn top_rim(s: &Shape, r: f64, h: f64) -> Edge {
    edge_where(s, |p| (p.z() - h).abs() < 1e-7 && ((p.x().hypot(p.y())) - r).abs() < 1e-7)
}

/// Extrude a polygon in the plane z = 0 along +z.
fn prism_xy(pts: &[(f64, f64)], h: f64) -> Shape {
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
        let e = MakeEdge::from_points(&Pnt::new(a.0, a.1, 0.0), &Pnt::new(b.0, b.1, 0.0)).unwrap().edge().unwrap().clone();
        mw.add_edge(&e).unwrap();
    }
    let w = mw.wire().unwrap().clone();
    let ax3 = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    let pln = Arc::new(Surface::Plane(Plane::new(ax3)));
    let f = MakeFace::surface_wire(&pln, &w, true).unwrap().face_result().unwrap().clone();
    MakePrism::new(f.as_shape(), &Vec3::new(0.0, 0.0, h), false, true).unwrap().shape
}

/// Bernstein coefficients of the degree-n polynomial with power coefficients `c`.
fn bernstein(c: &[f64]) -> Vec<f64> {
    let n = c.len() - 1;
    let binom = |n: usize, k: usize| -> f64 { (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64) };
    (0..=n).map(|i| (0..=i).map(|k| binom(i, k) / binom(n, k) * c[k]).sum()).collect()
}

#[test]
fn conic_parabola_on_a_block_edge() {
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let r = section_blend(&b, &e, BlendSection::Conic { rho: 0.5 }, 3.0, 3.0, None);
    assert_valid("conic", &r);
    let (v, a) = vol_area(&r);
    assert_close("conic volume", v, 1985.0, 1e-9);
    assert_close("conic area", a, 967.0 + 15.0 * 2f64.sqrt() * (1.0 + 2f64.sqrt()).ln(), 1e-9);
}

#[test]
fn curvature_continuous_quartic_on_a_block_edge() {
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let r = section_blend(&b, &e, BlendSection::Curvature, 3.0, 3.0, None);
    assert_valid("g2", &r);
    let (v, a) = vol_area(&r);
    assert_close("g2 volume", v, 1991.0, 1e-9);
    assert_close("g2 area", a, 989.543_194_396_835_3, 1e-9);
}

#[test]
fn parabolic_blend_on_a_cylinder_rim() {
    let c = cylinder(5.0, 10.0);
    let e = top_rim(&c, 5.0, 10.0);
    let r = section_blend(&c, &e, BlendSection::Conic { rho: 0.5 }, 2.0, 2.0, None);
    assert_valid("parabolic rim", &r);
    let (v, a) = vol_area(&r);
    assert_close("parabolic rim volume", v, 766.129_728_455_431, 1e-9);
    assert_close("parabolic rim area", a, 446.199_358_258_659_23, 1e-9);
}

#[test]
fn elliptic_round_on_a_cylinder_rim_at_two_scales() {
    for scale in [1.0, 0.01] {
        let c = cylinder(5.0 * scale, 10.0 * scale);
        let e = top_rim(&c, 5.0 * scale, 10.0 * scale);
        let top = face_where(&c, |p| (p.z() - 10.0 * scale).abs() < 1e-9 * scale.max(1e-3));
        let r = section_blend(&c, &e, BlendSection::Elliptic, 1.0 * scale, 3.0 * scale, Some(&top));
        assert_valid("elliptic rim", &r);
        let (v, a) = vol_area(&r);
        assert_close("elliptic rim volume", v, 766.075_973_464_239_6 * scale.powi(3), 1e-9);
        assert_close("elliptic rim area", a, 448.137_747_251_428_27 * scale.powi(2), 1e-9);
        // The setbacks land where asked: the top is left a disk of radius 4 (scaled).
        let top_after = face_where(&r, |p| (p.z() - 10.0 * scale).abs() < 1e-9 * scale.max(1e-3));
        let (sp, _) = brep_gprop::surface_properties_eps(top_after.as_shape(), 1e-9, false).unwrap();
        assert_close("elliptic rim top", sp.mass(), PI * 16.0 * scale * scale, 1e-9);
    }
}

#[test]
fn asymmetric_round_follows_its_reference_face() {
    // Quarter ellipse at a square edge: removed section area d1·d2·(1 − π/4) either way round, but
    // the top keeps 20 − d_top of its length.
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let top = face_where(&b, |p| (p.z() - 10.0).abs() < 1e-9);
    let end = face_where(&b, |p| (p.x() - 20.0).abs() < 1e-9);
    for (rf, d_top) in [(&top, 1.0), (&end, 3.0)] {
        let r = section_blend(&b, &e, BlendSection::Elliptic, 1.0, 3.0, Some(rf));
        assert_valid("asymmetric", &r);
        let (v, _) = vol_area(&r);
        assert_close("asymmetric volume", v, 2000.0 - 10.0 * 3.0 * (1.0 - PI / 4.0), 1e-9);
        let top_after = face_where(&r, |p| (p.z() - 10.0).abs() < 1e-9);
        let (sp, _) = brep_gprop::surface_properties_eps(top_after.as_shape(), 1e-9, false).unwrap();
        assert_close("asymmetric top", sp.mass(), 10.0 * (20.0 - d_top), 1e-9);
    }
}

#[test]
fn elliptic_with_equal_setbacks_is_the_circular_round_at_any_angle() {
    // Regular hexagonal prism: its sides meet at 120°, so the round of radius r sets back r/√3.
    let hex: Vec<(f64, f64)> = (0..6).map(|k| {
        let t = PI / 3.0 * k as f64;
        (6.0 * t.cos(), 6.0 * t.sin())
    }).collect();
    let p = prism_xy(&hex, 10.0);
    let e = edge_at(&p, Pnt::new(6.0, 0.0, 5.0));
    let r_round = 1.5;
    let d = r_round / 3f64.sqrt();
    let ell = section_blend(&p, &e, BlendSection::Elliptic, d, d, None);
    let mut mk = MakeFillet::new(p.clone());
    mk.add_radius(r_round, &e);
    mk.build();
    assert!(mk.is_done());
    let circ = mk.shape().unwrap().clone();
    assert_valid("hex elliptic", &ell);
    let (ve, ae) = vol_area(&ell);
    let (vc, ac) = vol_area(&circ);
    assert_close("hex volume vs round", ve, vc, 1e-9);
    assert_close("hex area vs round", ae, ac, 1e-9);
}

#[test]
fn concave_conic_fills_an_inside_edge() {
    // L-shaped block, inside edge along y at (x, z) = (6, 4): a parabola with setbacks 2 adds the
    // corner's triangle less the parabolic segment, 2 − (2/3)·2, along 10.
    let pts = [(0.0, 0.0), (20.0, 0.0), (20.0, 4.0), (6.0, 4.0), (6.0, 12.0), (0.0, 12.0)];
    let l = prism_xy(&pts, 10.0);
    let v0 = vol_area(&l).0;
    let e = edge_at(&l, Pnt::new(6.0, 4.0, 5.0));
    let r = section_blend(&l, &e, BlendSection::Conic { rho: 0.5 }, 2.0, 2.0, None);
    assert_valid("concave conic", &r);
    assert_close("concave conic volume", vol_area(&r).0, v0 + 10.0 * (2.0 / 3.0), 1e-9);
    let r = section_blend(&l, &e, BlendSection::Curvature, 2.0, 2.0, None);
    assert_valid("concave g2", &r);
    // Quartic section on a square corner of setback d: the area between it and the corner is 0.1·d².
    assert_close("concave g2 volume", vol_area(&r).0, v0 + 10.0 * 0.1 * 4.0, 1e-9);
}

#[test]
fn bezier_section_with_zero_end_curvature() {
    // fillet/polynomial-round-with-zero-end-curvature: the degree-7 section
    // X(t) = t − 9/5 t⁵ + 2t⁶ − 4/7 t⁷, Y(t) = 2t³ − t⁴, (x, y) = (10 − 3X(1) + 3X(t), 3Y(t)),
    // on the upright edge at (10, 0) of the block [0,10]×[0,8]×[0,6].
    let b = MakeBox::new(10.0, 8.0, 6.0).solid().unwrap().as_shape().clone();
    let e = edge_at(&b, Pnt::new(10.0, 0.0, 3.0));
    let bottom = face_where(&b, |p| p.y().abs() < 1e-9);
    let xc = [0.0, 1.0, 0.0, 0.0, 0.0, -9.0 / 5.0, 2.0, -4.0 / 7.0];
    let yc = [0.0, 0.0, 0.0, 2.0, -1.0, 0.0, 0.0, 0.0];
    let a1: f64 = xc.iter().sum();
    let (bx, by) = (bernstein(&xc), bernstein(&yc));
    // Contact coordinates: along y = 0 away from the edge, a = 1 − X/X(1); along x = 10, b = Y.
    let poles: Vec<(f64, f64)> = bx.iter().zip(&by).map(|(&x, &y)| (1.0 - x / a1, y)).collect();
    let sec = BlendSection::Bezier { poles, weights: None };
    let r = section_blend(&b, &e, sec, 3.0 * a1, 3.0, Some(&bottom));
    assert_valid("polynomial", &r);
    let (v, a) = vol_area(&r);
    assert_close("polynomial volume", v, 475.663_636_363_636_4, 1e-9);
    assert_close("polynomial area", a, 369.925_974_025_974, 1e-9);
}

#[test]
fn section_blend_refuses_what_it_cannot_make() {
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let mut mk = MakeFillet::new(b.clone());
    assert!(mk.add_section(BlendSection::Conic { rho: 1.2 }, 3.0, 3.0, &e, None).is_err());
    assert!(mk.add_section(BlendSection::Conic { rho: 0.5 }, -1.0, 3.0, &e, None).is_err());
    // A tangent-free Bézier is not a blend.
    let kinked = BlendSection::Bezier { poles: vec![(1.0, 0.0), (0.5, 0.5), (0.0, 1.0)], weights: None };
    assert!(mk.add_section(kinked, 3.0, 3.0, &e, None).is_err());
    // Setbacks past the faces.
    let mut mk = MakeFillet::new(b.clone());
    mk.add_section(BlendSection::Curvature, 30.0, 3.0, &e, None).unwrap();
    mk.build();
    assert!(!mk.is_done());
}

fn ball(r: f64) -> Shape {
    MakeOneAxis::sphere(r).solid().unwrap().as_shape().clone()
}

/// The positive octant of the spherical wall 2 ≤ |p| ≤ 8.
fn hollow_octant() -> Shape {
    let shell = Cut::new(ball(8.0), ball(2.0));
    assert!(shell.is_done() && !shell.has_errors());
    let oct = Common::new(shell.shape().clone(), MakeBox::new(9.0, 9.0, 9.0).solid().unwrap().as_shape().clone());
    assert!(oct.is_done() && !oct.has_errors());
    oct.shape().clone()
}

fn octant_round(vs: VariableSection) -> Shape {
    // fillet/spherical-octant-variable-round: the +z radial edge between x = 0 and y = 0, balls of
    // radius r = z/√2 centred r from both planes, run out to both spheres.
    let o = hollow_octant();
    let e = edge_where(&o, |p| p.x().abs() < 1e-9 && p.y().abs() < 1e-9 && p.z() > 1.0);
    let (Some(c), a, _) = bt::curve_transformed(&e).unwrap() else { panic!() };
    let z_first = c.value(a).unwrap().z();
    let (r_first, r_last) = if z_first < 5.0 { (2.0, 8.0) } else { (8.0, 2.0) };
    let mut mk = MakeFillet::new(o);
    mk.add_variable_linear(r_first / 2f64.sqrt(), r_last / 2f64.sqrt(), &e);
    mk.set_variable_section(1, vs).unwrap();
    mk.build();
    assert!(mk.is_done(), "octant round failed: {:?}", mk.last_error());
    mk.shape().unwrap().clone()
}

#[test]
fn variable_round_as_the_envelope_of_its_balls() {
    let r = octant_round(VariableSection::Envelope);
    assert_valid("octant envelope", &r);
    let (v, a) = vol_area(&r);
    // 168Ω and 68Ω + 30P, Ω = π − √3β, P = 3π/2 − 2 atan(1/√2) + β, β = acos(1/√3).
    let beta = (1.0 / 3f64.sqrt()).acos();
    let omega = PI - 3f64.sqrt() * beta;
    let perim = 1.5 * PI - 2.0 * (1.0 / 2f64.sqrt()).atan() + beta;
    assert_close("octant envelope volume", v, 168.0 * omega, 1e-9);
    assert_close("octant envelope area", a, 68.0 * omega + 30.0 * perim, 1e-9);
    // OCCT's circles square to the spine cut deeper: the balls poke through them. (Its tool, swept
    // past the spheres, used to get caps wound clockwise in (u, v) and the cut left the solid open.)
    let occt = octant_round(VariableSection::SpineNormal);
    assert_valid("octant spine-normal", &occt);
    let (v_occt, _) = vol_area(&occt);
    assert!(v_occt < v - 1e-3, "spine-normal {v_occt} vs envelope {v}");
}

#[test]
fn envelope_needs_a_linear_radius_on_a_straight_edge() {
    let c = cylinder(5.0, 10.0);
    let e = top_rim(&c, 5.0, 10.0);
    let mut mk = MakeFillet::new(c);
    mk.add_variable_linear(1.0, 2.0, &e);
    mk.set_variable_section(1, VariableSection::Envelope).unwrap();
    mk.build();
    assert!(!mk.is_done());
    let b = block();
    let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
    let mut mk = MakeFillet::new(b);
    mk.add_variable(1.0, 2.0, &e); // OCCT's S-shaped law
    mk.set_variable_section(1, VariableSection::Envelope).unwrap();
    mk.build();
    assert!(!mk.is_done());
}



#[test]
fn fillet_shape_modes_are_occts_circle() {
    // OCCT 8.0.2 golden (BRepFilletAPI_MakeFillet(box 20×10×10, mode).Add(3, top/end edge)): all three
    // ChFi3d_FilletShape modes approximate the same circular section and give the same solid.
    for mode in [FilletShape::Rational, FilletShape::QuasiAngular, FilletShape::Polynomial] {
        let b = block();
        let e = edge_at(&b, Pnt::new(20.0, 5.0, 10.0));
        let mut mk = MakeFillet::with_shape(b, mode);
        mk.add_radius(3.0, &e);
        mk.build();
        assert!(mk.is_done());
        let (v, a) = vol_area(mk.shape().unwrap());
        assert_close("mode volume", v, 1_980.685_834_705_77, 1e-11);
        assert_close("mode area", a, 983.261_056_745_001, 1e-11);
    }
}
