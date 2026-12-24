use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_geom::geom2d::{Circle2d, Curve2d};
use occt_geom::{BSplineSurface, Surface};
use occt_gp::{Ax2d, Dir2d, Pnt, Pnt2d};
use occt_mesh::{IncrementalMesh, Parameters, STATUS_FAILURE};

fn make_curved_bicubic_bspline_face(
    scale: f64,
    height: f64,
    u_max: f64,
    v_max: f64,
) -> occt_topo::Face {
    let mut poles = Vec::with_capacity(16);
    for i in 0..4 {
        let u = i as f64 / 3.0;
        for j in 0..4 {
            let v = j as f64 / 3.0;
            let x = u * scale;
            let y = v * scale;
            let z = height
                * ((u * PI).sin() * (v * PI).sin()
                    + 0.35 * (2.0 * u * PI).sin() * (v - 0.5));
            poles.push(Pnt::new(x, y, z));
        }
    }
    let surf = BSplineSurface::new(
        &poles,
        4,
        &[0.0, u_max],
        &[0.0, v_max],
        &[4, 4],
        &[4, 4],
        3,
        3,
        false,
        false,
    )
    .expect("BSplineSurface::new");
    let hs = Arc::new(Surface::BSpline(surf));
    MakeFace::surface(&hs, 1e-6)
        .expect("MakeFace::surface")
        .face_result()
        .expect("face_result")
        .clone()
}

fn make_multispan_curved_bspline_face(scale: f64, height: f64) -> occt_topo::Face {
    // 6x6 poles, degree 3x3, knots [0, 0.33, 0.67, 1.0], mults [4, 1, 1, 4]
    let mut poles = Vec::with_capacity(36);
    for i in 0..6 {
        let u = i as f64 / 5.0;
        for j in 0..6 {
            let v = j as f64 / 5.0;
            let x = u * scale;
            let y = v * scale;
            let z = height * (2.0 * PI * u).sin() * (2.0 * PI * v).cos();
            poles.push(Pnt::new(x, y, z));
        }
    }
    let surf = BSplineSurface::new(
        &poles,
        6,
        &[0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0],
        &[0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0],
        &[4, 1, 1, 4],
        &[4, 1, 1, 4],
        3,
        3,
        false,
        false,
    )
    .expect("BSplineSurface::new multispan");
    let hs = Arc::new(Surface::BSpline(surf));
    MakeFace::surface(&hs, 1e-6)
        .expect("MakeFace::surface")
        .face_result()
        .expect("face_result")
        .clone()
}

fn make_trimmed_circle_on_bspline_face(scale: f64, height: f64) -> occt_topo::Face {
    let mut poles = Vec::with_capacity(16);
    for i in 0..4 {
        let u = i as f64 / 3.0;
        for j in 0..4 {
            let v = j as f64 / 3.0;
            let x = u * scale;
            let y = v * scale;
            let z = height * (u * PI).sin() * (v * PI).sin();
            poles.push(Pnt::new(x, y, z));
        }
    }
    let surf = BSplineSurface::new(
        &poles,
        4,
        &[0.0, 1.0],
        &[0.0, 1.0],
        &[4, 4],
        &[4, 4],
        3,
        3,
        false,
        false,
    )
    .expect("BSplineSurface::new");
    let hs = Arc::new(Surface::BSpline(surf));
    let c2d = Arc::new(Curve2d::Circle(
        Circle2d::new(&Ax2d::new(Pnt2d::new(0.5, 0.5), Dir2d::DX), 0.35, true).unwrap(),
    ));
    let e = MakeEdge::pcurve(&c2d, &hs)
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let mut mw = MakeWire::new();
    mw.add_edge(&e).unwrap();
    let w = mw.wire().unwrap().clone();
    let f = MakeFace::surface_wire(&hs, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let _ = occt_brepbuilder2::brep_lib::curves::build_curves3d(
        f.as_shape(),
        1e-6,
        occt_topo::brep::Continuity::C1,
        14,
        16,
    );
    f
}

fn make_bspline_saddle_face() -> occt_topo::Face {
    // Classic 4x4 bicubic saddle/arch face (often used in OCCT bug reports)
    let mut poles = Vec::with_capacity(16);
    for i in 0..4 {
        let x = i as f64 * 10.0;
        for j in 0..4 {
            let y = j as f64 * 10.0;
            let z = if (i == 1 || i == 2) && (j == 1 || j == 2) {
                10.0
            } else {
                0.0
            };
            poles.push(Pnt::new(x, y, z));
        }
    }
    let surf = BSplineSurface::new(
        &poles,
        4,
        &[0.0, 1.0],
        &[0.0, 1.0],
        &[4, 4],
        &[4, 4],
        3,
        3,
        false,
        false,
    )
    .unwrap();
    let hs = Arc::new(Surface::BSpline(surf));
    MakeFace::surface(&hs, 1e-6)
        .unwrap()
        .face_result()
        .unwrap()
        .clone()
}

#[test]
fn occt_issue_1906_coarse_bspline_face_triangulation() {
    let cases: Vec<(&str, occt_topo::Face)> = vec![
        ("unit_10x10_dome", make_curved_bicubic_bspline_face(10.0, 3.0, 1.0, 1.0)),
        ("scaled_param_10x10", make_curved_bicubic_bspline_face(10.0, 3.0, 10.0, 10.0)),
        ("small_2x2_dome", make_curved_bicubic_bspline_face(2.0, 0.8, 1.0, 1.0)),
        ("large_50x50_wave", make_curved_bicubic_bspline_face(50.0, 12.0, 1.0, 1.0)),
        ("multispan_20x20", make_multispan_curved_bspline_face(20.0, 5.0)),
        ("trimmed_circle_10x10", make_trimmed_circle_on_bspline_face(10.0, 4.0)),
        ("saddle_30x30_h10", make_bspline_saddle_face()),
    ];

    for (label, face) in &cases {
        for &ang in &[0.5, 1.0, 2.0] {
            for &defl in &[0.1, 1.0, 2.0, 5.0, 10.0, 50.0] {
                let mesher = IncrementalMesh::new(face.as_shape(), defl, false, ang);
                assert!(mesher.is_done(), "{label} defl={defl} ang={ang}: is_done() must be true");
                let status = mesher.status_flags();
                let tri = mesher.result().triangulation_for_face(face);
                let nt = tri.as_ref().map(|t| t.nb_triangles()).unwrap_or(0);
                if (status & STATUS_FAILURE) != 0 || nt == 0 {
                    println!("FAIL {label} defl={defl} ang={ang}: status={status} tris={nt}");
                }
                assert_eq!(
                    status & STATUS_FAILURE,
                    0,
                    "{label} defl={defl} ang={ang}: unexpected STATUS_FAILURE (status={status})"
                );
                let tri = tri.unwrap_or_else(|| {
                    panic!("{label} defl={defl} ang={ang}: missing triangulation")
                });
                assert!(
                    tri.nb_triangles() > 0,
                    "{label} defl={defl} ang={ang}: expected non-empty triangulation"
                );
                assert!(
                    tri.nb_nodes() >= 3,
                    "{label} defl={defl} ang={ang}: expected >= 3 nodes"
                );
            }
        }
        // Also test with relative = true
        for &defl in &[0.05, 0.2, 0.5, 1.0] {
            let params = Parameters {
                deflection: defl,
                angle: 0.5,
                relative: true,
                ..Parameters::default()
            };
            let mesher = IncrementalMesh::with_parameters(face.as_shape(), params);
            let status = mesher.status_flags();
            let tri = mesher.result().triangulation_for_face(face);
            assert_eq!(status & STATUS_FAILURE, 0, "{label} rel defl={defl}: status={status}");
            assert!(
                tri.as_ref().is_some_and(|t| t.nb_triangles() > 0),
                "{label} rel defl={defl}: empty triangulation"
            );
        }
    }
}

/// A narrow patch at the axis of a spindle torus (minor radius a hair over the
/// major), with the radii and UV box of a face from an Onshape -> HOOPS
/// Exchange STEP export. OCCT 7.9.3 and 8.0.2 size the U grid from the major
/// radius (323 m), not the patch's real distance to the axis (0.03 mm), give it
/// ~16 million U steps and never finish. Deliberate divergence from OCCT.
#[test]
fn spindle_torus_patch_at_the_axis_meshes_quickly() {
    use occt_geom::ToroidalSurface;
    use occt_gp::Ax3;
    let (big_r, r) = (322_863.708_159_297, 322_863.738_422_838);
    let tor = ToroidalSurface::new(Ax3::default(), big_r, r).unwrap();
    let hs = Arc::new(Surface::Torus(tor));
    let face = MakeFace::surface_bounds(
        &hs,
        1.56671773447,
        3.14293388321,
        3.14163176803,
        3.14163180682,
        1e-7,
    )
    .unwrap()
    .face_result()
    .unwrap()
    .clone();
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let t0 = std::time::Instant::now();
        let mesher = IncrementalMesh::new(face.as_shape(), 0.05, false, 0.25);
        let nt = mesher
            .result()
            .triangulation_for_face(&face)
            .map(|t| t.nb_triangles())
            .unwrap_or(0);
        let _ = tx.send((t0.elapsed(), mesher.status_flags(), nt));
    });
    let (took, status, nt) = rx
        .recv_timeout(std::time::Duration::from_secs(30))
        .expect("meshing the spindle patch did not finish in 30 s");
    println!("spindle patch: {took:?}, status {status}, {nt} triangles");
    assert_eq!(status & STATUS_FAILURE, 0, "status={status}");
    assert!(nt > 0, "the patch is meshed");
}
