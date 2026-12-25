//! FaceFace on a cylinder and sphere whose analytic intersection (`IntAna_Curve`) crosses
//! both faces' boundaries near a turning point of the cylinder's angle parameter.
//!
//! Near the turning point `|dP/dθ|` blows up (`dv/dθ → ∞`), so two boundary crossings
//! separated by 3–4 µm in space (`~0.0033 mm` and `~0.0040 mm`) lie only `~6.7e-6 < PCONFUSION`
//! (`1e-5`) apart in the `ALine` parameter. OCCT 8.0.2's `IntPatch_ALine::ComputeVertexParameters`
//! checked only `|p1 - p2| < PCONFUSION` and collapsed the two distinct vertices into one,
//! leaving the entire section outside one face's domain so `LineConstructor` dropped it.
//! With the 3D distance guard (companion to `ALineToWLine::MakeWLine`'s departure), both
//! vertices remain distinct and `FaceFace` recovers the exact bridging section curve.

use occt_brepbuilder::MakeFace;
use occt_geom::{CylindricalSurface, GeomCurve, HSurface, SphericalSurface, Surface};
use occt_gp::{Ax3, Dir, Pnt};
use occt_inttools::{Context, FaceFace};
use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

#[test]
fn cylinder_sphere_section_near_aline_turning_point_keeps_both_boundary_vertices() {
    let f73_surf: HSurface = Arc::new(Surface::Cylinder(
        CylindricalSurface::new(
            Ax3::new(
                Pnt::new(75.0, 6.0, -3.815961999),
                Dir::new(0.999842046, 0.0, -0.017773094).unwrap(),
                Dir::new(0.0, -1.0, 0.0).unwrap(),
            )
            .unwrap(),
            3.0,
        )
        .unwrap(),
    ));
    let f73 = MakeFace::surface_bounds(&f73_surf, 0.0, PI, -5.000789894, 0.0, 1e-9)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();

    let f117_surf: HSurface = Arc::new(Surface::Sphere(
        SphericalSurface::new(
            Ax3::new(
                Pnt::new(75.0, 8.0, -4.351141009),
                Dir::new(0.0, -1.0, 0.0).unwrap(),
                Dir::new(-1.0, 0.0, 0.0).unwrap(),
            )
            .unwrap(),
            3.0,
        )
        .unwrap(),
    ));
    let f117 = MakeFace::surface_bounds(&f117_surf, 1.547785783, PI, -FRAC_PI_2, FRAC_PI_2, 1e-9)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();

    let mut ctx = Context::new();
    let mut ff = FaceFace::new();
    ff.set_parameters(true, true, true, 1e-7);
    ff.perform(&f73, &f117, &mut ctx).unwrap();
    assert!(ff.is_done());
    let lines = ff.lines().unwrap();
    assert_eq!(lines.len(), 1, "expected 1 bridging curve on F73/F117");
    let c = lines[0].curve().unwrap();
    let p_a = c.value(c.first_parameter()).unwrap();
    let p_b = c.value(c.last_parameter()).unwrap();
    let chord = p_a.distance(&p_b);
    assert!(
        (chord - 0.00333).abs() < 2e-4,
        "unexpected chord length {chord:.6} on F73/F117"
    );

    // Second pair from the same raster valley: sphere F84 vs cylinder F110.
    let f84_surf: HSurface = Arc::new(Surface::Sphere(
        SphericalSurface::new(
            Ax3::new(
                Pnt::new(70.0, 6.0, -3.727082492),
                Dir::new(0.0, 1.0, 0.0).unwrap(),
                Dir::new(1.0, 0.0, 0.0).unwrap(),
            )
            .unwrap(),
            3.0,
        )
        .unwrap(),
    ));
    let f84 = MakeFace::surface_bounds(&f84_surf, 1.588570356, 1.622338311, -FRAC_PI_2, FRAC_PI_2, 1e-9)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let f110_surf: HSurface = Arc::new(Surface::Cylinder(
        CylindricalSurface::new(
            Ax3::new(
                Pnt::new(70.0, 8.0, -4.236067977),
                Dir::new(-0.999735269, 0.0, 0.023008514).unwrap(),
                Dir::new(0.0, 1.0, 0.0).unwrap(),
            )
            .unwrap(),
            3.0,
        )
        .unwrap(),
    ));
    let f110 = MakeFace::surface_bounds(&f110_surf, 0.0, PI, -5.001324005, 0.0, 1e-9)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();

    let mut ff2 = FaceFace::new();
    ff2.set_parameters(true, true, true, 1e-7);
    ff2.perform(&f84, &f110, &mut ctx).unwrap();
    assert!(ff2.is_done());
    let lines2 = ff2.lines().unwrap();
    assert_eq!(lines2.len(), 1, "expected 1 bridging curve on F84/F110");
    let c2 = lines2[0].curve().unwrap();
    let chord2 = c2
        .value(c2.first_parameter())
        .unwrap()
        .distance(&c2.value(c2.last_parameter()).unwrap());
    assert!(
        chord2 > 0.002 && chord2 < 0.01,
        "unexpected chord length {chord2:.6} on F84/F110"
    );
}
