//! Tools with cylinders slid along the cylinders' own axes: each such face sweeps a region of its
//! own surface, built exactly on that surface.

use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::MakeOneAxis;
use occt_solidsweep::{sweep_solid, Motion};
use occt_topo::Shape;
use std::collections::BTreeMap;
use std::f64::consts::PI;

fn vol(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-10, false, false)
        .unwrap()
        .0
        .mass()
}
fn area(s: &Shape) -> f64 {
    surface_properties_eps(s, 1e-10, false).unwrap().0.mass()
}
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}
/// How many faces of each surface type.
fn face_types(s: &Shape) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    let mut ex = occt_topo::top_exp::Explorer::find(s, occt_topo::ShapeEnum::Face);
    while ex.more() {
        let f = occt_topo::Face::from_shape_unchecked(ex.current().clone());
        let sa = occt_brepadaptor::BRepAdaptorSurface::new(&f, true).unwrap();
        *out.entry(format!("{:?}", sa.get_type())).or_insert(0) += 1;
        ex.next();
    }
    out
}
fn types(list: &[(&str, usize)]) -> BTreeMap<String, usize> {
    list.iter().map(|(k, n)| (k.to_string(), *n)).collect()
}

/// A cylinder slid either way along its axis, upright and leaning: a longer cylinder, three
/// faces (the side one face with its seam).
#[test]
fn cylinder_slid_along_its_axis() {
    let (r, h, l) = (3.0, 27.0, 10.0);
    for dir in [[0.0, 0.0, 1.0], [1.0, -2.0, 0.5]] {
        let n: f64 = dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2];
        let d = [dir[0] / n.sqrt(), dir[1] / n.sqrt(), dir[2] / n.sqrt()];
        let ax = Ax2::from_pnt_dir(
            Pnt::new(1.0, 2.0, -3.0),
            Dir::new(d[0], d[1], d[2]).unwrap(),
        );
        let c = MakeOneAxis::cylinder_axes(ax, r, h)
            .solid()
            .unwrap()
            .into_shape();
        for sg in [-1.0, 1.0] {
            let v = Vec3::new(sg * l * d[0], sg * l * d[1], sg * l * d[2]);
            let s = sweep_solid(&c, &Motion::slide(v), 0.0, 1.0).unwrap_or_else(|e| panic!("{e}"));
            assert!(rel(vol(&s), PI * r * r * (h + l)) < 1e-10, "{}", vol(&s));
            assert!(
                rel(area(&s), 2.0 * PI * r * (h + l) + 2.0 * PI * r * r) < 1e-10,
                "{}",
                area(&s)
            );
            assert_eq!(face_types(&s), types(&[("Cylinder", 1), ("Plane", 2)]));
        }
    }
}

/// A quarter of a cylinder slid along its axis: the side face is bounded by two lines of the
/// cylinder, which the slide carries along themselves, and meets the flat faces through the axis
/// (themselves sliding within their planes) there.
#[test]
fn quarter_cylinder_slid_along_its_axis() {
    let (r, h, l) = (2.5, 8.0, 3.5);
    let c = MakeOneAxis::cylinder_angle(r, h, 0.5 * PI)
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
    for sg in [-1.0, 1.0] {
        let s = sweep_solid(&c, &Motion::slide(Vec3::new(0.0, 0.0, sg * l)), 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{e}"));
        let hl = h + l;
        assert!(rel(vol(&s), 0.25 * PI * r * r * hl) < 1e-10, "{}", vol(&s));
        let ae = 0.5 * PI * r * hl + 2.0 * r * hl + 2.0 * 0.25 * PI * r * r;
        assert!(rel(area(&s), ae) < 1e-10, "{} vs {ae}", area(&s));
        assert_eq!(face_types(&s), types(&[("Cylinder", 1), ("Plane", 4)]));
    }
}

/// A ball-end mill (a half ball under a cylinder) plunged and raised along its axis: the same
/// mill with its shank longer by the stroke, as one half ball, one cylinder and one disc.
#[test]
fn ball_end_mill_plunged_and_raised() {
    let (r, h, l) = (3.0, 27.0, 10.0);
    let ball = MakeOneAxis::sphere_center(Pnt::new(-5.0, 0.0, 8.0), r)
        .solid()
        .unwrap()
        .into_shape();
    let shank = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(Pnt::new(-5.0, 0.0, 8.0), Dir::new(0.0, 0.0, 1.0).unwrap()),
        r,
        h,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut op = occt_bop::Fuse::new(ball, shank);
    op.build();
    assert!(op.is_done());
    let mill = op.shape().clone();
    let v0 = vol(&mill);
    let a0 = area(&mill);
    for sg in [-1.0, 1.0] {
        let t = std::time::Instant::now();
        let s = sweep_solid(&mill, &Motion::slide(Vec3::new(0.0, 0.0, sg * l)), 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{e}"));
        eprintln!("mill slid {sg}: {:?}", t.elapsed());
        assert!(rel(vol(&s), v0 + PI * r * r * l) < 1e-10, "{}", vol(&s));
        assert!(rel(area(&s), a0 + 2.0 * PI * r * l) < 1e-10, "{}", area(&s));
        assert_eq!(
            face_types(&s),
            types(&[("Cylinder", 1), ("Plane", 1), ("Sphere", 1)])
        );
    }
}

/// A bull-nose mill (radius 2, its bottom corner rounded to 0.5) slid level. Each characteristic
/// curve on the corner's quarter torus ends on the circle where the torus meets the flat bottom,
/// at the torus's own `v` bound `−π/2`; this direction puts one end a rounding below it, which
/// was read as crossing the torus's `v` seam (a seam the quarter torus does not span), and the
/// slide was refused. The convex closed form: the tool's volume plus the slide's length times the
/// silhouette's area.
#[test]
fn bull_nose_slid_level_where_a_curve_ends_a_rounding_off_its_face() {
    let c = Pnt::new(0.0, 0.0, -1.5);
    let drum = MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(c, Dir::DZ), 2.0, 6.5)
        .solid()
        .unwrap()
        .into_shape();
    let mut rim = Vec::new();
    let mut ex = occt_topo::top_exp::Explorer::find(&drum, occt_topo::ShapeEnum::Edge);
    while ex.more() {
        let e = occt_topo::Edge::from_shape_unchecked(ex.current().clone());
        let (a, b) = occt_topo::brep::tool::range(&e);
        let m = occt_topo::brep::tool::curve(&e).0.unwrap();
        let m = occt_geom::GeomCurve::d0(&*m, 0.5 * (a + b)).unwrap();
        if (m.z() + 1.5).abs() < 1e-9
            && (m.x().hypot(m.y()) - 2.0).abs() < 1e-9
            && !rim
                .iter()
                .any(|r: &occt_topo::Edge| r.as_shape().is_same(e.as_shape()))
        {
            rim.push(e);
        }
        ex.next();
    }
    let mut f = occt_fillet::MakeFillet::new(drum);
    for e in &rim {
        f.add_radius(0.5, e);
    }
    f.build();
    let mill = f.shape().unwrap().clone();
    // the corner's profile, a square of side r less a quarter disc, turned about the axis
    let r: f64 = 0.5;
    let cut = r * r * (1.0 - PI / 4.0);
    let moment = 1.75 * r * r - (1.5 + 4.0 * r / (3.0 * PI)) * PI * r * r / 4.0;
    let v0 = PI * 4.0 * 6.5 - 2.0 * PI * moment;
    assert!(rel(vol(&mill), v0) < 1e-10, "{} vs {v0}", vol(&mill));
    let silhouette = 4.0 * 6.5 - 2.0 * cut;
    for len in [3.0, 1.0] {
        let d = [0.8265881946023534, -0.5628072108138116];
        let v = Vec3::new(len * d[0], len * d[1], 0.0);
        let s = sweep_solid(&mill, &Motion::slide(v), 0.0, 1.0).unwrap_or_else(|e| panic!("{e}"));
        let n = (d[0] * d[0] + d[1] * d[1]).sqrt();
        let ve = v0 + len * n * silhouette;
        assert!(rel(vol(&s), ve) < 1e-9, "{len}: {} vs {ve}", vol(&s));
    }
}
