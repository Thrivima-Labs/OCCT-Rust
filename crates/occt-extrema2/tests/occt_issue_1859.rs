//! Regression tests for OCCT #1859: ExtElC / ExtCC for two coaxial circles in distinct
//! parallel planes (e.g., top & bottom rims of a hole through a plate) must use an exact O(1)
//! analytical solution rather than falling through to slow global optimization.

use std::f64::consts::PI;
use std::sync::Arc;
use std::time::Instant;

use occt_extrema::ExtPElC;
use occt_extrema2::ext_cc::{ExtCC, ExtremaCurveCurve};
use occt_extrema2::ext_elc::ExtElC;
use occt_geom::{Circle, Curve, GeomAdaptorCurve, HCurve};
use occt_gp::{elclib, precision, Ax2, Circ, Dir, Pnt};

#[test]
fn occt_issue_1859_parallel_coaxial_circles_same_radius() {
    // Top and bottom rims of a radius-5 hole through a thickness-10 plate.
    let c1 = Circ::new(Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(), 5.0).unwrap();
    let c2 = Circ::new(Ax2::new(Pnt::new(0.0, 0.0, 10.0), Dir::DZ, Dir::DX).unwrap(), 5.0).unwrap();

    let elc = ExtElC::circ_circ(&c1, &c2).unwrap();
    assert!(elc.done);
    assert!(elc.parallel);
    assert!((elc.par_sq - 100.0).abs() < 1e-12, "expected dz^2 = 100, got {}", elc.par_sq);

    // Full ExtCC and GeomAPI_ExtremaCurveCurve.
    let h1: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&c1)));
    let h2: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&c2)));
    let a1 = GeomAdaptorCurve::new(&h1).unwrap();
    let a2 = GeomAdaptorCurve::new(&h2).unwrap();

    let t0 = Instant::now();
    let iterations = 100;
    for _ in 0..iterations {
        let ext = ExtCC::new(&a1, &a2, precision::p_confusion(), precision::p_confusion()).unwrap();
        assert!(ext.is_done());
        assert!(ext.is_parallel().unwrap());
        assert_eq!(ext.nb_ext().unwrap(), 1);
        assert!((ext.square_distance(1).unwrap() - 100.0).abs() < 1e-11);
    }
    let avg_ms = t0.elapsed().as_secs_f64() * 1000.0 / iterations as f64;
    assert!(avg_ms < 0.1, "expected O(1) < 0.1 ms/call, got {avg_ms:.4} ms/call");

    let api = ExtremaCurveCurve::new(&h1, &h2).unwrap();
    assert!(api.is_ext_done());
    assert!(api.is_parallel());
    assert!((api.lower_distance().unwrap() - 10.0).abs() < 1e-11);
}

#[test]
fn occt_issue_1859_parallel_coaxial_circles_opposite_normals_and_different_radii() {
    // Coaxial circles in parallel planes with different radii (r1 = 5, r2 = 8, dz = 4)
    // and opposite axis orientations (+Z vs -Z).
    let c1 = Circ::new(Ax2::new(Pnt::new(1.0, 2.0, 0.0), Dir::DZ, Dir::DX).unwrap(), 5.0).unwrap();
    let c2 = Circ::new(
        Ax2::new(Pnt::new(1.0, 2.0, 4.0), Dir::DZ.reversed(), Dir::DX).unwrap(),
        8.0,
    )
    .unwrap();

    let expected_min_sq = (5.0_f64 - 8.0).powi(2) + 4.0_f64.powi(2); // 9 + 16 = 25
    let expected_max_sq = (5.0_f64 + 8.0).powi(2) + 4.0_f64.powi(2); // 169 + 16 = 185

    let elc = ExtElC::circ_circ(&c1, &c2).unwrap();
    assert!(elc.done);
    assert!(elc.parallel);
    assert!((elc.par_sq - expected_min_sq).abs() < 1e-12);

    // Check point-to-circle analytical min and max distances match exact formulas.
    let p_on_c2 = elclib::value_circ(0.7, &c2);
    let mut pe = ExtPElC::new();
    pe.perform_circ(&p_on_c2, &c1, precision::confusion(), 0.0, 2.0 * PI).unwrap();
    assert_eq!(pe.nb_ext().unwrap(), 2);
    let mut sqs = [pe.square_distance(1).unwrap(), pe.square_distance(2).unwrap()];
    sqs.sort_by(f64::total_cmp);
    assert!((sqs[0] - expected_min_sq).abs() < 1e-11);
    assert!((sqs[1] - expected_max_sq).abs() < 1e-11);

    // ExtCC with opposite normals and aligned X-axes must still detect parallel cleanly.
    let h1: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&c1)));
    let h2: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&c2)));
    let a1 = GeomAdaptorCurve::new(&h1).unwrap();
    let a2 = GeomAdaptorCurve::new(&h2).unwrap();

    let ext = ExtCC::new(&a1, &a2, precision::p_confusion(), precision::p_confusion()).unwrap();
    assert!(ext.is_done());
    assert!(ext.is_parallel().unwrap());
    assert_eq!(ext.nb_ext().unwrap(), 1);
    assert!((ext.square_distance(1).unwrap() - expected_min_sq).abs() < 1e-11);
}

#[test]
fn occt_issue_1859_tilted_coaxial_circles_speed_and_accuracy() {
    let axis_dir = Dir::new(1.0, 2.0, 3.0).unwrap();
    let o1 = Pnt::new(-3.0, 4.0, 5.0);
    let dz = 7.5;
    let o2 = Pnt::from_xyz(o1.xyz() + axis_dir.xyz() * dz);
    let c1 = Circ::new(Ax2::from_pnt_dir(o1, axis_dir), 3.0).unwrap();
    let c2 = Circ::new(Ax2::from_pnt_dir(o2, axis_dir), 6.0).unwrap();

    let expected_sq = (3.0_f64 - 6.0).powi(2) + dz * dz; // 9 + 56.25 = 65.25
    let h1: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&c1)));
    let h2: HCurve = Arc::new(Curve::Circle(Circle::from_circ(&c2)));
    let a1 = GeomAdaptorCurve::new(&h1).unwrap();
    let a2 = GeomAdaptorCurve::new(&h2).unwrap();

    // The best of some runs: a single one also measures what else the machine is doing.
    let run = || {
        let t0 = Instant::now();
        let ext = ExtCC::new(&a1, &a2, precision::p_confusion(), precision::p_confusion()).unwrap();
        (t0.elapsed().as_secs_f64() * 1000.0, ext)
    };
    let (mut elapsed_ms, ext) = run();
    for _ in 0..9 {
        elapsed_ms = elapsed_ms.min(run().0);
    }

    assert!(ext.is_done());
    assert!(ext.is_parallel().unwrap());
    assert!((ext.square_distance(1).unwrap() - expected_sq).abs() < 1e-11);
    assert!(elapsed_ms < 0.1, "expected < 0.1 ms, took {elapsed_ms:.4} ms");
}
