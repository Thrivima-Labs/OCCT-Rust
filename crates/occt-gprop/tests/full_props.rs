//! `volume_properties_full` (all ten values in one Gauss–Kronrod pass) on every shape of the gprop
//! goldens: its values against the independent adaptive Gauss integration
//! (`volume_properties_eps`, pushed to 1e-12), and its cost against the Gauss–Kronrod volume alone.
//!
//! OCCT's own `VolumePropertiesGK` is not the reference: with the centre and inertia flags it costs
//! hundreds of times the volume, and on B-spline faces with a C0 V knot (bsurf_face8, 11,
//! bsurf_natural8, 9, 11) it converges on values up to 1e-3 off, at any tolerance.

use std::time::{Duration, Instant};

use occt_gprop::*;
use occt_testkit::golden;

#[test]
fn full_properties_are_accurate_at_the_cost_of_the_volume() {
    let (mut ran, mut t_full, mut t_vol) = (0, Duration::ZERO, Duration::ZERO);
    let mut worst = (0.0f64, String::new());
    for c in &golden("gprop") {
        let name = c["name"].as_str().unwrap();
        if c["curve_on_plane"].as_bool().unwrap() {
            continue;
        }
        let Ok(shape) = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).map(|r| r.shape)
        else {
            continue;
        };
        let t = Instant::now();
        let (g, err) = volume_properties_full(&shape, 1e-9, false).unwrap();
        t_full += t.elapsed();
        let t = Instant::now();
        volume_properties_gk(&shape, 1e-9, false, true, false, false, false).unwrap();
        t_vol += t.elapsed();
        assert!(err.is_finite() && err >= 0.0, "{name}: error {err}");
        let (r, _) = volume_properties_eps(&shape, 1e-12, false, false).unwrap();
        let mass = r.mass();
        if mass.abs() < 1e-9 {
            continue;
        }
        let (c0, c1) = (g.centre_of_mass(), r.centre_of_mass());
        let (m, m1) = (g.matrix_of_inertia(), r.matrix_of_inertia());
        let inertia_scale = (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| m1.m[i][j].abs())
            .fold(0.0, f64::max);
        let length = (inertia_scale / mass.abs()).sqrt();
        let mut dev = ((g.mass() - mass) / mass).abs();
        dev = dev.max(c0.distance(&c1) / length);
        for i in 0..3 {
            for j in 0..3 {
                dev = dev.max((m.m[i][j] - m1.m[i][j]).abs() / inertia_scale);
            }
        }
        if dev > worst.0 {
            worst = (dev, name.to_string());
        }
        ran += 1;
    }
    eprintln!(
        "full properties: {ran} shapes, worst deviation {:.3e} ({}), {t_full:?} against {t_vol:?} for the volume alone",
        worst.0, worst.1
    );
    assert!(ran > 100, "only {ran} shapes compared");
    assert!(worst.0 <= 1e-8, "deviation {:.3e} on {}", worst.0, worst.1);
    // all ten values cost less than OCCT's rule takes for the volume alone (0.08 s against 0.6 s)
    assert!(
        t_full <= 2 * t_vol + Duration::from_millis(50),
        "{t_full:?} against {t_vol:?}"
    );
}
