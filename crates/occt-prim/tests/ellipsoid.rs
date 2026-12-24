//! MakeEllipsoid against closed forms: volume 4πabc/3, inertia V(b² + c²)/5 and so on, and the area by Legendre's
//! formula with Carlson's symmetric integrals (no closed form exists for a triaxial ellipsoid's area).

use occt_check::Analyzer;
use occt_geom::Surface;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::MakeEllipsoid;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{top_exp, Face, IndexedMapOfShape, Shape, ShapeEnum};
use std::f64::consts::{FRAC_PI_2, PI};

/// Carlson's R_F(x, y, z) by duplication.
fn rf(mut x: f64, mut y: f64, mut z: f64) -> f64 {
    loop {
        let l = (x * y).sqrt() + (y * z).sqrt() + (z * x).sqrt();
        x = 0.25 * (x + l);
        y = 0.25 * (y + l);
        z = 0.25 * (z + l);
        let m = (x + y + z) / 3.0;
        let (dx, dy, dz) = (1.0 - x / m, 1.0 - y / m, 1.0 - z / m);
        if dx.abs().max(dy.abs()).max(dz.abs()) < 1e-6 {
            let e2 = dx * dy - dz * dz;
            let e3 = dx * dy * dz;
            return (1.0 - e2 / 10.0 + e3 / 14.0 + e2 * e2 / 24.0 - 3.0 * e2 * e3 / 44.0)
                / m.sqrt();
        }
    }
}

/// Carlson's R_D(x, y, z) by duplication.
fn rd(mut x: f64, mut y: f64, mut z: f64) -> f64 {
    let (mut sum, mut fac) = (0.0, 1.0);
    loop {
        let l = (x * y).sqrt() + (y * z).sqrt() + (z * x).sqrt();
        sum += fac / (z.sqrt() * (z + l));
        fac *= 0.25;
        x = 0.25 * (x + l);
        y = 0.25 * (y + l);
        z = 0.25 * (z + l);
        let m = (x + y + 3.0 * z) / 5.0;
        let (dx, dy, dz) = (1.0 - x / m, 1.0 - y / m, 1.0 - z / m);
        if dx.abs().max(dy.abs()).max(dz.abs()) < 1e-6 {
            let ea = dx * dy;
            let eb = dz * dz;
            let ec = ea - eb;
            let ed = ea - 6.0 * eb;
            let ee = ed + ec + ec;
            let s = 1.0
                + ed * (-3.0 / 14.0 + 9.0 / 88.0 * ed - 4.5 / 26.0 * dz * ee)
                + dz * (ee / 6.0 + dz * (-9.0 / 22.0 * ec + dz * 3.0 / 26.0 * ea));
            return 3.0 * sum + fac * s / (m * m.sqrt());
        }
    }
}

/// The area of the ellipsoid with semi-axes a ≥ b ≥ c (c < a): Legendre's
/// 2πc² + 2πab/sin φ · (E(φ, k) sin²φ + F(φ, k) cos²φ), cos φ = c/a, k² = a²(b² − c²)/(b²(a² − c²)).
fn ellipsoid_area(a: f64, b: f64, c: f64) -> f64 {
    let phi = (c / a).acos();
    let k2 = a * a * (b * b - c * c) / (b * b * (a * a - c * c));
    let (s, co) = phi.sin_cos();
    let y = 1.0 - k2 * s * s;
    let f = s * rf(co * co, y, 1.0);
    let e = f - k2 / 3.0 * s * s * s * rd(co * co, y, 1.0);
    2.0 * PI * c * c + 2.0 * PI * a * b / s * (e * s * s + f * co * co)
}

fn rel(got: f64, want: f64) -> f64 {
    ((got - want) / want).abs()
}

fn valid(shape: &Shape) -> bool {
    Analyzer::new(shape, true)
        .and_then(|a| a.is_valid_shape())
        .unwrap_or(false)
}

fn faces(shape: &Shape) -> Vec<Face> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(shape, ShapeEnum::Face);
    while ex.more() {
        out.push(Face::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    out
}

/// Faces, edges and vertices, as OCCT's TopExp::MapShapes counts them.
fn fev(shape: &Shape) -> (usize, usize, usize) {
    let count = |t: ShapeEnum| {
        let mut m = IndexedMapOfShape::new();
        top_exp::map_shapes(shape, t, &mut m);
        m.extent()
    };
    (
        count(ShapeEnum::Face),
        count(ShapeEnum::Edge),
        count(ShapeEnum::Vertex),
    )
}

/// OCCT 8.0.2's BRepBuilderAPI_GTransform of BRepPrimAPI_MakeSphere(1, v1, v2, angle) by diag(a, b, c), the way
/// OCCT makes an ellipsoid: the same topology (oracle: a1-scratch/ell/ell.cpp). OCCT's own BRepGProp on that
/// shape is off by 1.7e-7 in area even with eps = 1e-12, so the measures are checked against closed forms.
#[test]
fn topology_is_occts_gtransformed_sphere() {
    let e = || MakeEllipsoid::new(6.0, 4.0, 3.0).unwrap();
    assert_eq!(fev(&e().shape().unwrap()), (1, 3, 2));
    assert_eq!(
        fev(&e().between_planes(0.0, 3.0).unwrap().shape().unwrap()),
        (2, 3, 2)
    );
    let f = || MakeEllipsoid::new(4.0, 3.0, 2.0).unwrap();
    assert_eq!(
        fev(&f().between_planes(-1.0, 1.5).unwrap().shape().unwrap()),
        (3, 3, 2)
    );
    assert_eq!(
        fev(&f().with_angle(FRAC_PI_2).unwrap().shape().unwrap()),
        (3, 5, 2)
    );
}

#[test]
fn carlson_area_reduces_to_the_sphere_and_matches_the_bench_value() {
    // a prolate-ish limit check: a = b = c gives 4πr² (taken as the limit b → c)
    let r = ellipsoid_area(2.0, 1.0 + 1e-9, 1.0);
    let prolate = {
        // prolate spheroid a > b = c: 2πb² + 2πab·asin(e)/e, e² = 1 − b²/a²
        let e = (1.0f64 - 0.25).sqrt();
        2.0 * PI + 2.0 * PI * 2.0 * e.asin() / e
    };
    assert!(rel(r, prolate) < 1e-8, "{r} vs {prolate}");
    // the bench's value for (6, 4, 3), from Legendre's form with SciPy's integrals
    assert!(rel(ellipsoid_area(6.0, 4.0, 3.0), 231.24821501597344) < 1e-13);
}

#[test]
fn ellipsoid_is_exact() {
    let (a, b, c) = (6.0, 4.0, 3.0);
    let shape = MakeEllipsoid::new(a, b, c).unwrap().shape().unwrap();
    assert!(valid(&shape));
    let fs = faces(&shape);
    assert_eq!(fs.len(), 1);
    match bt::surface(&fs[0]).0.as_deref() {
        Some(Surface::BSpline(s)) => assert!(s.is_u_rational() || s.is_v_rational()),
        other => panic!("not a rational B-spline: {other:?}"),
    }
    let (vp, _) = volume_properties_eps(&shape, 1e-12, false, false).unwrap();
    let (sp, _) = surface_properties_eps(&shape, 1e-12, false).unwrap();
    let v = 4.0 * PI * a * b * c / 3.0;
    assert!(rel(vp.mass(), v) < 1e-10, "volume {}", vp.mass());
    assert!(
        rel(sp.mass(), ellipsoid_area(a, b, c)) < 1e-10,
        "area {}",
        sp.mass()
    );
    let m = vp.matrix_of_inertia();
    let want = [
        v * (b * b + c * c) / 5.0,
        v * (a * a + c * c) / 5.0,
        v * (a * a + b * b) / 5.0,
    ];
    for (i, w) in want.iter().enumerate() {
        let got = m.value(i as i32 + 1, i as i32 + 1).unwrap();
        assert!(rel(got, *w) < 1e-10, "I{i}{i} {got} vs {w}");
    }
    let g = vp.centre_of_mass();
    assert!(g.x().abs() + g.y().abs() + g.z().abs() < 1e-10);
}

#[test]
fn ellipsoid_placed_on_a_frame() {
    let (a, b, c) = (5.0, 2.0, 1.5);
    let axes = Ax2::new(
        Pnt::new(1.0, -2.0, 3.0),
        Dir::new(1.0, 1.0, 1.0).unwrap(),
        Dir::new(1.0, -1.0, 0.0).unwrap(),
    )
    .unwrap();
    let shape = MakeEllipsoid::from_axes(axes, a, b, c)
        .unwrap()
        .shape()
        .unwrap();
    assert!(valid(&shape));
    let (vp, _) = volume_properties_eps(&shape, 1e-12, false, false).unwrap();
    assert!(rel(vp.mass(), 4.0 * PI * a * b * c / 3.0) < 1e-10);
    assert!(vp.centre_of_mass().distance(&Pnt::new(1.0, -2.0, 3.0)) < 1e-9);
    let (sp, _) = surface_properties_eps(&shape, 1e-12, false).unwrap();
    assert!(rel(sp.mass(), ellipsoid_area(a, b, c)) < 1e-10);
}

#[test]
fn ellipsoid_halved_by_its_equator() {
    let (a, b, c) = (6.0, 4.0, 3.0);
    let shape = MakeEllipsoid::new(a, b, c)
        .unwrap()
        .between_planes(0.0, c)
        .unwrap()
        .shape()
        .unwrap();
    assert!(valid(&shape));
    assert_eq!(faces(&shape).len(), 2);
    let (vp, _) = volume_properties_eps(&shape, 1e-12, false, false).unwrap();
    let (sp, _) = surface_properties_eps(&shape, 1e-12, false).unwrap();
    let v = 2.0 * PI * a * b * c / 3.0;
    assert!(rel(vp.mass(), v) < 1e-10, "volume {}", vp.mass());
    assert!(
        rel(sp.mass(), 0.5 * ellipsoid_area(a, b, c) + PI * a * b) < 1e-10,
        "area {}",
        sp.mass()
    );
    assert!((vp.centre_of_mass().z() - 3.0 * c / 8.0).abs() < 1e-10);
}

#[test]
fn ellipsoid_slab_and_wedge() {
    let (a, b, c) = (4.0, 3.0, 2.0);
    // between z = −1 and z = 1.5: V = πab ∫(1 − z²/c²) dz
    let (z1, z2) = (-1.0, 1.5);
    let slab = MakeEllipsoid::new(a, b, c)
        .unwrap()
        .between_planes(z1, z2)
        .unwrap()
        .shape()
        .unwrap();
    assert!(valid(&slab));
    assert_eq!(faces(&slab).len(), 3);
    let prim = |z: f64| z - z * z * z / (3.0 * c * c);
    let (vp, _) = volume_properties_eps(&slab, 1e-12, false, false).unwrap();
    assert!(
        rel(vp.mass(), PI * a * b * (prim(z2) - prim(z1))) < 1e-10,
        "slab {}",
        vp.mass()
    );
    // a quarter by the parametric angle π/2: the region x, y ≥ 0, a quarter of the volume
    let wedge = MakeEllipsoid::new(a, b, c)
        .unwrap()
        .with_angle(FRAC_PI_2)
        .unwrap()
        .shape()
        .unwrap();
    assert!(valid(&wedge));
    let (vp, _) = volume_properties_eps(&wedge, 1e-12, false, false).unwrap();
    assert!(
        rel(vp.mass(), PI * a * b * c / 3.0) < 1e-10,
        "wedge {}",
        vp.mass()
    );
}

#[test]
fn bad_limits_are_refused() {
    assert!(MakeEllipsoid::new(1.0, 0.0, 1.0).is_err());
    assert!(MakeEllipsoid::new(1.0, 2.0, 3.0)
        .unwrap()
        .between_planes(1.0, 0.5)
        .is_err());
    assert!(MakeEllipsoid::new(1.0, 2.0, 3.0)
        .unwrap()
        .between_planes(-4.0, 1.0)
        .is_err());
    assert!(MakeEllipsoid::new(1.0, 2.0, 3.0)
        .unwrap()
        .with_angle(7.0)
        .is_err());
}
