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

#[test]
fn surface_properties_full_agree_with_the_adaptive_rule() {
    // The same faces' area, centre and inertia against OCCT's adaptive Gauss rule pushed to 1e-12.
    let (mut ran, mut worst) = (0, (0.0f64, String::new()));
    let (mut t_full, mut t_eps) = (Duration::ZERO, Duration::ZERO);
    for c in &golden("gprop") {
        let name = c["name"].as_str().unwrap();
        let Ok(shape) = occt_topo::brep_tools::read(c["brep"].as_str().unwrap()).map(|r| r.shape)
        else {
            continue;
        };
        let t = Instant::now();
        let Ok((g, err)) = surface_properties_full(&shape, 1e-9, false) else {
            continue;
        };
        t_full += t.elapsed();
        assert!(err.is_finite() && err >= 0.0, "{name}: error {err}");
        let t = Instant::now();
        let (r, _) = surface_properties_eps(&shape, 1e-12, false).unwrap();
        t_eps += t.elapsed();
        let area = r.mass();
        if area.abs() < 1e-9 {
            continue;
        }
        let (m, m1) = (g.matrix_of_inertia(), r.matrix_of_inertia());
        let inertia_scale = (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| m1.m[i][j].abs())
            .fold(0.0, f64::max);
        let length = (inertia_scale / area.abs()).sqrt();
        let mut dev = ((g.mass() - area) / area).abs();
        dev = dev.max(g.centre_of_mass().distance(&r.centre_of_mass()) / length);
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
        "surface properties: {ran} shapes, worst deviation {:.3e} ({}), {t_full:?} against {t_eps:?}",
        worst.0, worst.1
    );
    assert!(ran > 100, "only {ran} shapes compared");
    assert!(worst.0 <= 1e-8, "deviation {:.3e} on {}", worst.0, worst.1);
}

#[test]
fn many_knots_cost_what_the_shape_costs() {
    // A degree 7 patch, then the same surface with 300 × 150 more knots (simple, so C6 across
    // them): the same properties, and not a cost per knot. Split at every knot, the knotted
    // patch took over a hundred times as long.
    use occt_gp::Pnt;
    let poles: Vec<Pnt> = (0..8)
        .flat_map(|i| {
            (0..8).map(move |j| {
                let (x, y) = (i as f64 * 10.0 / 7.0, j as f64 * 6.0 / 7.0);
                Pnt::new(x, y, 2.0 + (0.9 * x).sin() * (0.7 * y).cos())
            })
        })
        .collect();
    let plain = occt_geom::BSplineSurface::new(
        &poles,
        8,
        &[0., 1.],
        &[0., 1.],
        &[8, 8],
        &[8, 8],
        7,
        7,
        false,
        false,
    )
    .unwrap();
    let mut knotted = plain.clone();
    let uk: Vec<f64> = (1..=300).map(|i| i as f64 / 301.0).collect();
    let vk: Vec<f64> = (1..=150).map(|i| (i as f64 / 151.0).powf(1.3)).collect();
    knotted
        .insert_u_knots(&uk, &vec![1; uk.len()], 1e-12, false)
        .unwrap();
    knotted
        .insert_v_knots(&vk, &vec![1; vk.len()], 1e-12, false)
        .unwrap();
    let face = |s: occt_geom::BSplineSurface| {
        occt_topo::Builder
            .make_face(
                Some(std::sync::Arc::new(occt_geom::Surface::BSpline(s))),
                1e-7,
            )
            .into_shape()
    };
    let (a, b) = (face(plain), face(knotted));
    let close = |x: f64, y: f64| (x - y).abs() <= 1e-10 * x.abs().max(y.abs());
    let t = Instant::now();
    let (va, _) = volume_properties_full(&a, 1e-9, false).unwrap();
    let (sa, _) = surface_properties_full(&a, 1e-9, false).unwrap();
    let t_plain = t.elapsed();
    let t = Instant::now();
    let (vb, _) = volume_properties_full(&b, 1e-9, false).unwrap();
    let (sb, _) = surface_properties_full(&b, 1e-9, false).unwrap();
    let t_knotted = t.elapsed();
    eprintln!("plain {t_plain:?}, knotted {t_knotted:?}");
    assert!(
        close(va.mass(), vb.mass()),
        "{} vs {}",
        va.mass(),
        vb.mass()
    );
    assert!(
        close(sa.mass(), sb.mass()),
        "{} vs {}",
        sa.mass(),
        sb.mass()
    );
    let (ca, cb) = (sa.centre_of_mass(), sb.centre_of_mass());
    assert!(ca.distance(&cb) <= 1e-10 * 10.0, "{ca:?} vs {cb:?}");
    assert!(
        t_knotted <= 20 * t_plain + Duration::from_millis(100),
        "{t_knotted:?} against {t_plain:?}"
    );
}

/// A spline of forty spans one way and one the other, trimmed by an ellipse that lies askew: measured in
/// the direction that costs less it must come to what the independent integration finds, turned over or not.
#[test]
fn a_face_of_many_spans_is_measured_across_them() {
    use occt_geom::geom2d::{Curve2d, Ellipse2d, HCurve2d};
    use occt_geom::{BSplineSurface, HSurface, Surface};
    use occt_gp::{Ax22d, Dir2d, Pnt, Pnt2d};
    use occt_topo::Builder;
    use occt_topo::top_abs::Orientation;
    use occt_topo::top_loc::Location;

    const SPANS: usize = 40;
    let (rows, cols) = (SPANS + 3, 3);
    let mut poles = Vec::new();
    for i in 0..rows {
        for j in 0..cols {
            let (x, y) = (i as f64, 6.0 * j as f64);
            poles.push(Pnt::new(x, y + 0.3 * (0.7 * x).cos(), 9.0 + (0.9 * x).sin() - 0.1 * y * (y - 11.0)));
        }
    }
    let knots: Vec<f64> = (0..=SPANS).map(|k| k as f64).collect();
    let mut mults = vec![1; SPANS + 1];
    (mults[0], mults[SPANS]) = (4, 4);
    let long = BSplineSurface::new(&poles, cols, &knots, &[0.0, 1.0], &mults, &[3, 3], 3, 2, false, false).unwrap();
    let mut wide = long.clone();
    wide.exchange_uv();
    let bb = Builder;
    let mut long_face = None;
    let (mut seen, mut areas) = (Vec::new(), Vec::new());
    for (surf, at, dir) in [(&long, (20.0, 0.5), (1.0, 0.012)), (&wide, (0.5, 20.0), (0.012, 1.0))] {
        let surf: HSurface = HSurface::new(Surface::BSpline(surf.clone()));
        let axes = Ax22d::from_pnt_dir(Pnt2d::new(at.0, at.1), Dir2d::new(dir.0, dir.1).unwrap(), true);
        let round: HCurve2d = HCurve2d::new(Curve2d::Ellipse(Ellipse2d::from_ax22d(axes, 17.3, 0.2).unwrap()));
        let face = bb.make_face(Some(surf.clone()), 1e-7);
        let edge = bb.make_edge(None, 1e-7);
        bb.update_edge_pcurve(&edge, Some(round), Some(&surf), &Location::default(), 1e-7).unwrap();
        bb.range(&edge, 0.0, 2.0 * std::f64::consts::PI, false).unwrap();
        let wire = bb.make_wire();
        bb.add(wire.as_shape(), edge.as_shape()).unwrap();
        bb.add(face.as_shape(), wire.as_shape()).unwrap();
        for way in [Orientation::Forward, Orientation::Reversed] {
            let f = face.as_shape().oriented(way);
            long_face.get_or_insert(f.clone());
            let (full, _) = volume_properties_full(&f, 1e-10, false).unwrap();
            let a = full.mass();
            let (skin, _) = surface_properties_full(&f, 1e-10, false).unwrap();
            areas.push((skin.mass(), skin.centre_of_mass()));
            // (The reference stops too early where the many spans lie along V.)
            if seen.is_empty() {
                let (by_eps, _) = volume_properties_eps(&f, 1e-12, false, false).unwrap();
                let (b, c, d) = (by_eps.mass(), full.centre_of_mass(), by_eps.centre_of_mass());
                assert!(a.abs() > 10.0 && (a - b).abs() < 1e-10 * b.abs(), "{a} against {b}");
                assert!(c.distance(&d) < 1e-8, "{c:?} against {d:?}");
            }
            seen.push(a);
        }
    }
    // Exchanging U and V turns the face over.
    for (got, sign) in seen.iter().zip([1.0, -1.0, -1.0, 1.0]) {
        assert!((got - sign * seen[0]).abs() < 1e-11 * seen[0].abs(), "{seen:?}");
    }
    let (skin, _) = surface_properties_eps(&long_face.unwrap(), 1e-9, false).unwrap();
    for (area, centre) in areas {
        assert!((area - skin.mass()).abs() < 1e-7 * skin.mass(), "area {area} against {}", skin.mass());
        assert!(centre.distance(&skin.centre_of_mass()) < 1e-6, "{centre:?}");
    }
}
