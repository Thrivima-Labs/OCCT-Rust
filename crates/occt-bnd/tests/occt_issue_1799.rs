//! Regression tests for OCCT #1799: bounding box of a Bezier surface on a sub-range
//! `[u1, u2] x [v1, v2]` must be strictly conservative (using exact de Casteljau subdivision
//! control-net convex hull, never a point sample grid that can miss interior bulges/extrema).

use std::sync::Arc;

use occt_bnd::geom_bnd_surface::{add_surface, add_surface_range, bezier_surface_box, surface_box};
use occt_bnd::BndBox;
use occt_geom::{
    BezierSurface, GeomAdaptorSurface, GeomSurface, RectangularTrimmedSurface, Surface,
};
use occt_gp::Pnt;

fn bulging_bicubic_bezier_surface() -> BezierSurface {
    // 4x4 bicubic Bezier patch over [0, 1] x [0, 1]:
    // x = 3 * u, y = 3 * v, and z has a strong interior bulge (corners & boundary at z = 0,
    // interior poles at z = 12.0 so S(0.5, 0.5).z > corners of any symmetric sub-patch).
    let z_grid = [
        [0.0, 0.0, 0.0, 0.0],
        [0.0, 12.0, 12.0, 0.0],
        [0.0, 12.0, 12.0, 0.0],
        [0.0, 0.0, 0.0, 0.0],
    ];
    let mut poles = Vec::with_capacity(16);
    for (i, row) in z_grid.iter().enumerate() {
        for (j, &z) in row.iter().enumerate() {
            poles.push(Pnt::new(i as f64, j as f64, z));
        }
    }
    BezierSurface::new(&poles, 4).expect("bicubic Bezier surface")
}

fn assert_box_contains_surface_patch(
    bz: &BezierSurface,
    b: &BndBox,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
    n: usize,
) {
    let (xmin, ymin, zmin, xmax, ymax, zmax) = b.get().expect("non-void box");
    let eps = 1e-11;
    for i in 0..=n {
        let u = u1 + (u2 - u1) * (i as f64 / n as f64);
        for j in 0..=n {
            let v = v1 + (v2 - v1) * (j as f64 / n as f64);
            let p = bz.d0(u, v).expect("eval");
            assert!(
                p.x() >= xmin - eps
                    && p.x() <= xmax + eps
                    && p.y() >= ymin - eps
                    && p.y() <= ymax + eps
                    && p.z() >= zmin - eps
                    && p.z() <= zmax + eps,
                "surface point ({}, {}, {}) at ({u}, {v}) outside box ({xmin}..{xmax}, {ymin}..{ymax}, {zmin}..{zmax})",
                p.x(),
                p.y(),
                p.z()
            );
        }
    }
}

#[test]
fn occt_issue_1799_bezier_surface_subrange_strictly_conservative_on_interior_bulge() {
    let bz = bulging_bicubic_bezier_surface();
    let (u1, u2, v1, v2) = (0.2, 0.8, 0.2, 0.8);

    // Peak at (0.5, 0.5) bulges well above the sub-patch corners.
    let corner_z = bz.d0(u1, v1).unwrap().z();
    let peak_z = bz.d0(0.5, 0.5).unwrap().z();
    assert!(peak_z > corner_z + 2.0, "test patch must bulge strongly in interior");

    let b = bezier_surface_box(&bz, u1, u2, v1, v2, 0.0).unwrap();
    let (xmin, ymin, zmin, xmax, ymax, zmax) = b.get().unwrap();

    // Strictly conservative: every point on a dense 101x101 grid (including the exact interior peak)
    // must lie inside the box with zero tolerance enlargement.
    assert!(zmax >= peak_z - 1e-12, "box zmax {zmax} missed interior peak {peak_z}");
    assert_box_contains_surface_patch(&bz, &b, u1, u2, v1, v2, 100);

    // Strictly tighter than the full [0, 1] x [0, 1] control net box.
    let full = bezier_surface_box(&bz, 0.0, 1.0, 0.0, 1.0, 0.0).unwrap();
    let (fxmin, fymin, fzmin, fxmax, fymax, fzmax) = full.get().unwrap();
    assert!(xmin > fxmin + 0.5 && xmax < fxmax - 0.5);
    assert!(ymin > fymin + 0.5 && ymax < fymax - 0.5);
    assert!(zmin > fzmin + 0.5 && zmax < fzmax - 2.0);

    // Verify through GeomAdaptorSurface / surface_box / add_surface_range / RectangularTrimmedSurface.
    let hs = Arc::new(Surface::Bezier(bz.clone()));
    let ga = GeomAdaptorSurface::new(&hs).unwrap();
    let b_adapt = surface_box(&ga, u1, u2, v1, v2, 0.0).unwrap();
    assert_eq!(b_adapt.get().unwrap(), (xmin, ymin, zmin, xmax, ymax, zmax));

    let mut b_add = BndBox::new();
    add_surface_range(&ga, u1, u2, v1, v2, 0.0, &mut b_add).unwrap();
    assert_eq!(b_add.get().unwrap(), (xmin, ymin, zmin, xmax, ymax, zmax));

    let rts = Arc::new(Surface::RectangularTrimmed(
        RectangularTrimmedSurface::new(hs, u1, u2, v1, v2, true, true).unwrap(),
    ));
    let ga_trim = GeomAdaptorSurface::new(&rts).unwrap();
    let mut b_trim = BndBox::new();
    add_surface(&ga_trim, 0.0, &mut b_trim).unwrap();
    assert_eq!(b_trim.get().unwrap(), (xmin, ymin, zmin, xmax, ymax, zmax));
}

#[test]
fn occt_issue_1799_rational_bezier_surface_and_degenerate_subranges() {
    let base = bulging_bicubic_bezier_surface();
    let weights = [
        1.0, 1.0, 1.0, 1.0, //
        1.0, 4.0, 2.0, 1.0, //
        1.0, 2.0, 5.0, 1.0, //
        1.0, 1.0, 1.0, 1.0,
    ];
    let rbz = BezierSurface::new_rational(base.poles(), &weights, 4).unwrap();

    for &(u1, u2, v1, v2) in &[
        (0.15, 0.75, 0.25, 0.85),
        (0.0, 0.4, 0.6, 1.0),
        (0.5, 0.5, 0.2, 0.8),
        (0.3, 0.7, 0.5, 0.5),
        (0.4, 0.4, 0.6, 0.6),
    ] {
        let b = bezier_surface_box(&rbz, u1, u2, v1, v2, 0.0).unwrap();
        assert_box_contains_surface_patch(&rbz, &b, u1, u2, v1, v2, 60);
    }
}
