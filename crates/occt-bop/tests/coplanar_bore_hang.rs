//! Regression tests for stacked-boss + orthogonal rib + coplanar through-bore Cut.
//!
//! Covers the exact geometry pattern that previously hung in BOP / PostTreatFF:
//! 1. Base planar block (Top@190, extrude 6 mm) fused with vertical plate (Front@-150, extrude 8 mm)
//! 2. Cylindrical boss (Front@-150, extrude add 42 mm flip=true -> y=150..192)
//! 3. Second concentric/coaxial boss (Front@-192, extrude add 3.5 mm flip=true -> y=192..195.5)
//! 4. Orthogonal gusset/rib (Right@-4, extrude add 8 mm -> x=-4..+4, intersecting boss/plate)
//! 5. Concentric through-hole cylinder (Front@-150, extrude remove 45.5 mm flip=true -> y=150..195.5)

use occt_bop::{Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{Plane, Surface};
use occt_gp::{Ax2, Ax3, Circ, Dir, Pnt, Vec3};
use occt_gprop::volume_properties;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_topo::Shape;
use std::sync::Arc;
use std::time::{Duration, Instant};

#[derive(Clone, Copy)]
struct Frame {
    origin: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    n: [f64; 3],
}

impl Frame {
    const FRONT: Self = Self {
        origin: [0.0, 0.0, 0.0],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 0.0, 1.0],
        n: [0.0, -1.0, 0.0],
    };
    const RIGHT: Self = Self {
        origin: [0.0, 0.0, 0.0],
        x: [0.0, 1.0, 0.0],
        y: [0.0, 0.0, 1.0],
        n: [1.0, 0.0, 0.0],
    };

    fn offset(self, d: f64) -> Self {
        Self {
            origin: [
                self.origin[0] + self.n[0] * d,
                self.origin[1] + self.n[1] * d,
                self.origin[2] + self.n[2] * d,
            ],
            ..self
        }
    }

    fn to_world(self, p: [f64; 2]) -> Pnt {
        Pnt::new(
            self.origin[0] + self.x[0] * p[0] + self.y[0] * p[1],
            self.origin[1] + self.x[1] * p[0] + self.y[1] * p[1],
            self.origin[2] + self.x[2] * p[0] + self.y[2] * p[1],
        )
    }

    fn ax2_at(&self, c: [f64; 2]) -> Ax2 {
        let p = self.to_world(c);
        let n = Dir::new(self.n[0], self.n[1], self.n[2]).unwrap();
        let x = Dir::new(self.x[0], self.x[1], self.x[2]).unwrap();
        Ax2::new(p, n, x).unwrap()
    }
}

fn vol_of(s: &Shape) -> f64 {
    volume_properties(s, false, false)
        .map(|p| p.mass())
        .unwrap_or(f64::NAN)
}

fn extrude_poly(frame: Frame, pts: &[[f64; 2]], depth: f64, flip: bool) -> Shape {
    let mut mw = MakeWire::new();
    for i in 0..pts.len() {
        let p1 = frame.to_world(pts[i]);
        let p2 = frame.to_world(pts[(i + 1) % pts.len()]);
        let e = MakeEdge::from_points(&p1, &p2)
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        mw.add_edge(&e).unwrap();
    }
    let w = mw.wire().unwrap().clone();
    let pln = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(
        &frame.ax2_at([0.0, 0.0]),
    ))));
    let f = MakeFace::surface_wire(&pln, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let sign = if flip { -1.0 } else { 1.0 };
    let vec = Vec3::new(
        frame.n[0] * depth * sign,
        frame.n[1] * depth * sign,
        frame.n[2] * depth * sign,
    );
    MakePrism::new(f.as_shape(), &vec, false, true)
        .unwrap()
        .shape
}

fn extrude_circle(frame: Frame, center: [f64; 2], r: f64, depth: f64, flip: bool) -> Shape {
    let ax2 = frame.ax2_at(center);
    let circ = Circ::new(ax2, r).unwrap();
    let hc = MakeEdge::circle(&circ);
    let e = MakeEdge::curve(&hc).unwrap().edge().unwrap().clone();
    let mut mw = MakeWire::new();
    mw.add_edge(&e).unwrap();
    let w = mw.wire().unwrap().clone();
    let pln = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(
        &frame.ax2_at([0.0, 0.0]),
    ))));
    let f = MakeFace::surface_wire(&pln, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let sign = if flip { -1.0 } else { 1.0 };
    let vec = Vec3::new(
        frame.n[0] * depth * sign,
        frame.n[1] * depth * sign,
        frame.n[2] * depth * sign,
    );
    MakePrism::new(f.as_shape(), &vec, false, true)
        .unwrap()
        .shape
}

fn mk_cyl_y(cx: f64, y0: f64, cz: f64, r: f64, h: f64) -> Shape {
    let ax = Ax2::new(
        Pnt::new(cx, y0, cz),
        Dir::new(0.0, 1.0, 0.0).unwrap(),
        Dir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .unwrap();
    MakeOneAxis::cylinder_axes(ax, r, h)
        .solid()
        .unwrap()
        .into_shape()
}

fn mk_box(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> Shape {
    MakeBox::from_corners(&Pnt::new(x0, y0, z0), &Pnt::new(x1, y1, z1))
        .solid()
        .unwrap()
        .into_shape()
}

fn checked_fuse(a: Shape, b: Shape, label: &str) -> Shape {
    let t0 = Instant::now();
    let mut f = Fuse::new(a, b);
    f.build();
    assert!(
        t0.elapsed() < Duration::from_secs(5),
        "{label}: Fuse exceeded 5s budget"
    );
    assert!(f.is_done() && !f.has_errors(), "{label}: Fuse failed");
    f.shape().clone()
}

fn checked_cut(a: Shape, b: Shape, label: &str) -> Shape {
    let t0 = Instant::now();
    let mut c = Cut::new(a, b);
    c.build();
    assert!(
        t0.elapsed() < Duration::from_secs(5),
        "{label}: Cut exceeded 5s budget"
    );
    assert!(c.is_done() && !c.has_errors(), "{label}: Cut failed");
    c.shape().clone()
}

#[test]
fn stacked_boss_rib_coplanar_bore_prim_variants() {
    let cases = [
        ("collar_smaller", 20.0, 15.0, 10.0, 155.0, 142.0, 150.0),
        ("collar_larger", 20.0, 25.0, 10.0, 155.0, 142.0, 150.0),
        ("collar_equal", 20.0, 20.0, 10.0, 155.0, 142.0, 150.0),
        ("rib_tangent_to_bore_seam", 20.0, 15.0, 4.0, 155.0, 142.0, 150.0),
        ("boss_tangent_top", 20.0, 15.0, 10.0, 170.0, 142.0, 150.0),
        ("boss_crosses_top", 20.0, 15.0, 10.0, 180.0, 142.0, 150.0),
        ("plate_overlaps_boss", 20.0, 15.0, 10.0, 155.0, 150.0, 158.0),
    ];

    for (name, boss_r, collar_r, bore_r, boss_z, py0, py1) in cases {
        let base = mk_box(-40.0, 140.0, 190.0, 40.0, 195.0, 196.0);
        let plate = mk_box(-35.0, py0, 120.0, 35.0, py1, 190.0);
        let body = checked_fuse(base, plate, &format!("{name}/plate"));

        let boss = mk_cyl_y(0.0, 150.0, boss_z, boss_r, 42.0);
        let body = checked_fuse(body, boss, &format!("{name}/boss"));

        let collar = mk_cyl_y(0.0, 192.0, boss_z, collar_r, 3.5);
        let body = checked_fuse(body, collar, &format!("{name}/collar"));

        let rib = mk_box(-4.0, 150.0, boss_z - 5.0, 4.0, 192.0, 190.0);
        let body = checked_fuse(body, rib, &format!("{name}/rib"));

        let vol_before = vol_of(&body);
        let bore = mk_cyl_y(0.0, 150.0, boss_z, bore_r, 45.5);
        let bore_vol = vol_of(&bore);
        let body = checked_cut(body, bore, &format!("{name}/bore"));

        let vol_after = vol_of(&body);
        let expected = vol_before - bore_vol;
        assert!(
            (vol_after - expected).abs() < 1e-2,
            "{name}: expected vol {expected:.3}, got {vol_after:.3}"
        );
        let valid = Analyzer::new(&body, true)
            .and_then(|a| a.is_valid_shape())
            .unwrap_or(false);
        assert!(valid, "{name}: resulting solid is invalid");
    }
}

#[test]
fn stacked_boss_sloped_gusset_and_prism_cylinders_terminate_promptly() {
    // 5-line sloped gusset on Right@-4 + MakePrism cylinders (exercises seam + coplanar caps)
    let t0 = Instant::now();
    let base = mk_box(-40.0, 140.0, 190.0, 40.0, 195.0, 196.0);
    let plate = mk_box(-35.0, 142.0, 120.0, 35.0, 150.0, 190.0);
    let body = checked_fuse(base, plate, "sloped/plate");

    let boss = extrude_circle(Frame::FRONT.offset(-150.0), [0.0, 155.0], 20.0, 42.0, true);
    let body = checked_fuse(body, boss, "sloped/boss");

    let collar = extrude_circle(Frame::FRONT.offset(-192.0), [0.0, 155.0], 15.0, 3.5, true);
    let body = checked_fuse(body, collar, "sloped/collar");

    let rib = extrude_poly(
        Frame::RIGHT.offset(-4.0),
        &[
            [150.0, 140.0],
            [192.0, 140.0],
            [192.0, 162.0],
            [160.0, 190.0],
            [150.0, 190.0],
        ],
        8.0,
        false,
    );
    let body = checked_fuse(body, rib, "sloped/rib");

    let bore = extrude_circle(Frame::FRONT.offset(-150.0), [0.0, 155.0], 10.0, 45.5, true);
    let body = checked_cut(body, bore, "sloped/bore");

    let _ = Analyzer::new(&body, true);
    assert!(
        t0.elapsed() < Duration::from_secs(5),
        "sloped gusset + prism cylinders exceeded 5s budget"
    );
}
