//! Tools with flat faces the motion keeps in their own planes (a box's face parallel to a slide,
//! an end disc square to a turn's axis): such a face sweeps a region of its plane, built as a
//! face of the swept solid.

use occt_bop::Fuse;
use occt_gp::{Ax1, Ax2, Dir, Pnt, Vec3};
use occt_gprop::volume_properties_eps;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_solidsweep::{sweep_solid, Motion};
use occt_topo::Shape;
use std::f64::consts::PI;

fn vol(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-10, false, false)
        .unwrap()
        .0
        .mass()
}
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}
fn closed(s: &Shape) -> bool {
    let mut ex = occt_topo::top_exp::Explorer::find(s, occt_topo::ShapeEnum::Shell);
    let mut n = 0;
    while ex.more() {
        if !occt_topo::brep::tool::is_closed(ex.current()) {
            return false;
        }
        n += 1;
        ex.next();
    }
    n == 1
}
fn boxed(a: [f64; 3], b: [f64; 3]) -> Shape {
    MakeBox::from_corners(&Pnt::new(a[0], a[1], a[2]), &Pnt::new(b[0], b[1], b[2]))
        .solid()
        .unwrap()
        .into_shape()
}
fn fuse(a: Shape, b: Shape) -> Shape {
    let mut f = Fuse::new(a, b);
    f.build();
    assert!(f.is_done() && !f.has_errors());
    f.shape().clone()
}
fn z_axis() -> Ax1 {
    Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ)
}
fn check(what: &str, s: &Shape, expected: f64, t: std::time::Duration) {
    let v = vol(s);
    eprintln!(
        "{what}: volume {v} vs {expected} ({:.2e}) in {t:?}",
        rel(v, expected)
    );
    assert!(rel(v, expected) < 1e-8, "{what}");
    assert!(closed(s), "{what}: one closed shell");
}

/// A box slid along its top and bottom faces (and not square to any side): a hexagonal prism.
#[test]
fn box_slid_along_its_face_is_a_hexagonal_prism() {
    let (a, b, h) = (10.0, 6.0, 4.0);
    let (dx, dy) = (8.0, 5.0);
    let tool = boxed([0.0; 3], [a, b, h]);
    let t = std::time::Instant::now();
    let s = sweep_solid(&tool, &Motion::slide(Vec3::new(dx, dy, 0.0)), 0.0, 1.0).unwrap();
    let el = t.elapsed();
    check(
        "box slid along its face",
        &s,
        (a * b + a * dy + b * dx) * h,
        el,
    );
}

/// A square bar standing on an edge, turned a quarter about an axis square to its end faces:
/// each orbit meets its section once, so the end faces sweep `A + θ (r_max² − r_min²) / 2`.
#[test]
fn square_bar_on_its_edge_turned_a_quarter() {
    // the section is the square with corners (4, 0), (6, ±2), (8, 0)
    let side = 8f64.sqrt();
    let h = 3.0;
    let bar = MakeBox::from_axes(
        Ax2::new(
            Pnt::new(4.0, 0.0, 0.0),
            Dir::DZ,
            Dir::new(1.0, -1.0, 0.0).unwrap(),
        )
        .unwrap(),
        side,
        side,
        h,
    )
    .solid()
    .unwrap()
    .into_shape();
    let th = 0.5 * PI;
    let t = std::time::Instant::now();
    let s = sweep_solid(&bar, &Motion::turn(z_axis()), 0.0, th).unwrap();
    let el = t.elapsed();
    check(
        "square bar turned a quarter",
        &s,
        (8.0 + 0.5 * th * (64.0 - 16.0)) * h,
        el,
    );
}

/// A bar whose outer face is square to the radius, turned most of the way round: the orbits
/// just inside its outer corners meet it twice (near each corner), and the sweep fills the
/// circular cap between the outer face and the corners' orbit too. The layered route builds it,
/// with the end faces' regions as walls.
#[test]
fn bar_with_its_outer_face_square_to_the_radius_swung_partway() {
    let (r_in, r_out, w, h) = (10.0, 11.0, 1.0, 1.2);
    let bar = boxed([r_in, -0.5 * w, -0.5 * h], [r_out, 0.5 * w, 0.5 * h]);
    let th = 170f64.to_radians();
    let t = std::time::Instant::now();
    let s = sweep_solid(&bar, &Motion::turn(z_axis()), 0.0, th).unwrap();
    let el = t.elapsed();
    let rc2 = r_out * r_out + 0.25 * w * w;
    let alpha = 2.0 * (0.5 * w / rc2.sqrt()).asin();
    let cap = 0.5 * rc2 * (alpha - alpha.sin());
    let area = (r_out - r_in) * w + 0.5 * th * (rc2 - r_in * r_in) + cap;
    check("bar swung partway", &s, area * h, el);
}

/// A V-bit (a cone standing on its apex, its flat top level) slid along its top: the cone and its
/// shadow, a triangle, swept along the slide. The cone's apex is a degenerate edge.
#[test]
fn v_bit_slid_along_its_top() {
    let (r, hgt, l) = (5.0, 5.0, 15.0);
    let cone = MakeOneAxis::cone_axes(
        Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, -2.0), Dir::DZ),
        0.0,
        r,
        hgt,
    )
    .unwrap()
    .solid()
    .unwrap()
    .into_shape();
    let t = std::time::Instant::now();
    let s = sweep_solid(&cone, &Motion::slide(Vec3::new(l, 0.0, 0.0)), 0.0, 1.0).unwrap();
    let el = t.elapsed();
    check(
        "v-bit slid along its top",
        &s,
        PI * r * r * hgt / 3.0 + l * r * hgt,
        el,
    );
}

/// A bull-nose mill (flat end, round corner) off the axis, turned partway about an axis parallel
/// to its own: its end discs slide within themselves, and the end circle is tangent to the turn
/// at two points, one of them where the round corner's seam meets it.
#[test]
fn bull_nose_swung_partway_about_a_parallel_axis() {
    let (c, rr, corner, h) = (10.0, 1.0, 0.3, 0.7);
    let z0 = -0.5;
    let at = |z: f64| Ax2::from_pnt_dir(Pnt::new(c, 0.0, z), Dir::DZ);
    let shank = MakeOneAxis::cylinder_axes(at(z0 + corner), rr, h)
        .solid()
        .unwrap()
        .into_shape();
    let end = MakeOneAxis::cylinder_axes(at(z0), rr - corner, corner)
        .solid()
        .unwrap()
        .into_shape();
    let round = MakeOneAxis::torus_axes(at(z0 + corner), rr - corner, corner)
        .solid()
        .unwrap()
        .into_shape();
    let tool = fuse(fuse(shank, end), round);
    let th = 170f64.to_radians();
    let t = std::time::Instant::now();
    let s = sweep_solid(&tool, &Motion::turn(z_axis()), 0.0, th).unwrap();
    let el = t.elapsed();
    // each orbit meets the tool's section (a disc about the tool's axis) once: the sweep is the
    // tool and θ times its shadow's first moment, c times the shadow's area
    let quarter = 0.25 * PI * corner * corner;
    let shadow = 2.0 * rr * h + 2.0 * ((rr - corner) * corner + quarter);
    let ring = PI
        * (((rr - corner).powi(2) + corner * corner) * corner - corner.powi(3) / 3.0
            + 2.0 * (rr - corner) * quarter);
    let tool_v = PI * rr * rr * h + ring;
    check("bull nose swung partway", &s, tool_v + th * c * shadow, el);
}

/// A disc with a shank standing on it, slid sideways: the disc's top is a face with a hole that
/// the shank fills, and it sweeps a region with a hole the shank's sweep fills.
#[test]
fn stepped_pin_slid_sideways() {
    let (r1, h1, r2, h2, l) = (3.0, 1.0, 1.0, 2.0, 10.0);
    let disc =
        MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), r1, h1)
            .solid()
            .unwrap()
            .into_shape();
    let shank =
        MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, h1), Dir::DZ), r2, h2)
            .solid()
            .unwrap()
            .into_shape();
    let tool = fuse(disc, shank);
    let t = std::time::Instant::now();
    let s = sweep_solid(&tool, &Motion::slide(Vec3::new(l, 0.0, 0.0)), 0.0, 1.0).unwrap();
    let el = t.elapsed();
    check(
        "stepped pin slid sideways",
        &s,
        PI * (r1 * r1 * h1 + r2 * r2 * h2) + l * (2.0 * r1 * h1 + 2.0 * r2 * h2),
        el,
    );
}

/// The same V-bit read from a `.brep` file, where its apex (a degenerate edge with no 3D curve)
/// carries an unbounded 3D range: the edge's range is its pcurves'.
#[test]
fn v_bit_read_from_a_file_slid_along_its_top() {
    let cone = occt_topo::brep_tools::read(V_BIT).unwrap().shape;
    let (r, hgt, l) = (5.0, 5.0, 15.0);
    let t = std::time::Instant::now();
    let s = sweep_solid(&cone, &Motion::slide(Vec3::new(l, 0.0, 0.0)), 0.0, 1.0).unwrap();
    let el = t.elapsed();
    check(
        "v-bit from a file slid along its top",
        &s,
        PI * r * r * hgt / 3.0 + l * r * hgt,
        el,
    );
}

const V_BIT: &str = r#"
CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds 5
1 0 7.0710678118654746 1 0 
2 0 0 1 0 -0 1 4.9999999999999991
1 6.2831853071795862 -0 0 1 
1 0 -0 0 1 
1 0 0 1 0 
Curves 2
2 5 0 3 0 0 1 1 0 -0 -0 1 0 4.9999999999999991
1 5 0 -2 0.70710678118654746 -1.7319121124709863e-16 0.70710678118654757 
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 2
3 5 0 -2 0 0 1 1 0 0 0 1 0 0
0.78539816339744817
1 5 0 3 0 0 1 1 0 0 0 1 0 
Triangulations 0

TShapes 11
Ve
1e-07
10 -1.22464679914735e-15 3
0 0

0101101
*
Ed
 1e-07 1 1 0
1  1 0 0 6.28318530717959
2  1 1 0 0 6.28318530717959
2  2 2 0 0 6.28318530717959
0

0101000
+11 0 -11 0 *
Ve
1e-07
5 0 -2
0 0

0101101
*
Ed
 1e-07 1 1 0
1  2 0 0 7.07106781186547
3  3 4CN 1 0 0 7.07106781186547
0

0101000
-11 0 +9 0 *
Ed
 1e-07 1 1 1
2  5 1 0 0 6.28318530717959
0

0101000
+9 0 -9 0 *
Wi

0101100
-10 0 +8 0 +7 0 -8 0 *
Fa
0  1e-07 1 0

0111000
+6 0 *
Wi

0101100
+10 0 *
Fa
0  1e-07 2 0

0111000
+4 0 *
Sh

0101100
+5 0 +3 0 *
So

1100000
+2 0 *

+1 0 "#;

/// A box slid along each of the planes of its faces and along its edges, the slide given both
/// exactly and as the trigonometry of its angles leaves it (components of 1e-16 for zeros): the
/// faces in the slide's plane sweep hexagons (or slide along their own edges), and the solid is
/// the zonotope `abc + |dx| bc + |dy| ca + |dz| ab`.
#[test]
fn box_slid_in_the_planes_of_its_faces() {
    let (a, b, c) = (10.0, 6.0, 4.0);
    let tool = boxed([0.0; 3], [a, b, c]);
    let s98 = 98f64.sqrt();
    let by_angles = |lean: f64, turn: f64| {
        let (l, t) = (lean.to_radians(), turn.to_radians());
        [
            s98 * l.sin() * t.cos(),
            s98 * l.sin() * t.sin(),
            s98 * l.cos(),
        ]
    };
    let mut slides = vec![
        [8.0, 5.0, 0.0],
        [0.0, 5.0, 3.0],
        [8.0, 0.0, 3.0],
        [-8.0, 0.0, 3.0],
        [0.0, -5.0, -3.0],
        [0.0, 0.0, 9.0],
        [9.0, 0.0, 0.0],
        [0.0, -9.0, 0.0],
    ];
    for (lean, turn) in [
        (90.0, 32.0),
        (72.0, 0.0),
        (72.0, 90.0),
        (72.0, 180.0),
        (72.0, 270.0),
        (0.0, 32.0),
        (180.0, 32.0),
        (90.0, 90.0),
        (90.0, 180.0),
    ] {
        slides.push(by_angles(lean, turn));
    }
    for d in slides {
        let t = std::time::Instant::now();
        let s = sweep_solid(&tool, &Motion::slide(Vec3::new(d[0], d[1], d[2])), 0.0, 1.0)
            .unwrap_or_else(|e| panic!("slide {d:?}: {e}"));
        let el = t.elapsed();
        let ve = a * b * c + d[0].abs() * b * c + d[1].abs() * c * a + d[2].abs() * a * b;
        check(&format!("box slid along {d:?}"), &s, ve, el);
    }
}
