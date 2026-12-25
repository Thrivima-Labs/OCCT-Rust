// Copyright (c) 2013 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 ModelingAlgorithms/TKMesh.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Planar faces whose outer wire has zero-angle cusps where arcs touch tangentially: two radius 3 arcs
//! meet in the middle, and each touches the radius 9 arc from inside at an end (brep-bench
//! cnc/pocket-with-an-island, faces 1177 and 1178 of 1184).
//!
//! BRepMesh_Delaun::meshPolygon replaces a frontier link after a `Glued` touch and then tests the
//! following links against the replacing link. The port kept testing them against the old link, found
//! the same `PointOnSegment` touch on every pass and spun for minutes (683 s for the whole part). The
//! BREP texts are the faces as occt-rs exports them; the counts are OCCT 8.0.2's
//! `BRepMesh_IncrementalMesh(face, 0.19519221325657435, false, 0.2, false)` on the same text.

use std::sync::mpsc;
use std::thread;
use std::time::{Duration, Instant};

use occt_mesh::IncrementalMesh;
use occt_topo::brep_tools;
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Face;

/// The bench runner's deflection for this part: 1e-3 of its bounding box diagonal.
const LIN_DEFL: f64 = 0.19519221325657435;
const ANG_DEFL: f64 = 0.2;

/// Far above the ~1 ms the face takes, far below the minutes the stale-link loop took.
const TIME_LIMIT: Duration = Duration::from_secs(10);

const FACE_LOWER_CUSP: &str = r#"
CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds 1
1 -5.5511151231257827e-17 0 1 0 
Curves 5
2 54 55.000000000000007 -6 0 0 1 -1 3.6739403974420594e-16 0 -3.6739403974420594e-16 -1 0 3
2 60 55 -6 0 0 1 1 -2.4492935982947064e-16 0 2.4492935982947064e-16 1 -0 3
1 60 52 -6 1 0 0 
2 66 55 -6 0 0 1 1 -2.4492935982947064e-16 0 2.4492935982947064e-16 1 -0 3
2 60 55 -6 0 0 1 -1 7.894919286223335e-16 0 -7.894919286223335e-16 -1 0 9
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 2
1 63 49 -6 0 0 -1 -1 0 0 0 1 0 
2 60 55 -6 0 0 1 -1 7.894919286223335e-16 0 -7.894919286223335e-16 -1 0 9
Triangulations 0

TShapes 12
Ve
1e-07
51 55 -6
0 0

0101101
*
Ve
1e-07
57 55 -6
0 0

0101101
*
Ed
 1e-07 1 1 0
1  1 0 3.67394039744206e-16 3.14159265358979
0

0101000
+12 0 -11 0 *
Ve
1e-07
60 52 -6
0 0

0101101
*
Ed
 1e-07 1 1 0
1  2 0 3.14159265358979 4.71238898038469
0

0101000
+11 0 -9 0 *
Ve
1e-07
66 52 -6
0 0

0101101
*
Ed
 1e-07 1 1 0
1  3 0 0 6
0

0101000
+9 0 -7 0 *
Ve
1e-07
69 55 -6
0 0

0101101
*
Ed
 1e-07 1 1 0
1  4 0 4.71238898038469 6.28318530717959
0

0101000
+7 0 -5 0 *
Ed
 1e-07 1 1 0
1  5 0 0 3.14159265358979
2  1 2 0 0 3.14159265358979
0

0101000
+12 0 -5 0 *
Wi

0101100
+10 0 +8 0 +6 0 +4 0 -3 0 *
Fa
0  1e-07 1 0

0101000
+2 0 *

-1 0 "#;

const FACE_UPPER_CUSP: &str = r#"
CASCADE Topology V3, (c) Open Cascade
Locations 0
Curve2ds 1
1 5.5511151231257827e-17 0 1 0 
Curves 5
2 66 55 -6 0 0 1 1 -2.4492935982947064e-16 0 2.4492935982947064e-16 1 -0 3
1 60 58 -6 1 0 0 
2 60 55 -6 0 0 1 1 -2.4492935982947064e-16 0 2.4492935982947064e-16 1 -0 3
2 54 55.000000000000007 -6 0 0 1 -1 3.6739403974420594e-16 0 -3.6739403974420594e-16 -1 0 3
2 60 55 -6 0 0 1 1 0 -0 -0 1 0 9
Polygon3D 0
PolygonOnTriangulations 0
Surfaces 2
1 57.000000000000007 60.999999999999993 -6 0 0 -1 -1 0 0 0 1 0 
2 60 55 -6 0 0 1 1 0 -0 -0 1 0 9
Triangulations 0

TShapes 12
Ve
1e-07
69 55 -6
0 0

0101101
*
Ve
1e-07
66 58 -6
0 0

0101101
*
Ed
 1e-07 1 1 0
1  1 0 2.44929359829471e-16 1.5707963267949
0

0101000
+12 0 -11 0 *
Ve
1e-07
60 58 -6
0 0

0101101
*
Ed
 1e-07 1 1 0
1  2 0 0 6
0

0101000
+9 0 -11 0 *
Ve
1e-07
57 55 -6
0 0

0101101
*
Ed
 1e-07 1 1 0
1  3 0 1.5707963267949 3.14159265358979
0

0101000
+9 0 -7 0 *
Ve
1e-07
51 55 -6
0 0

0101101
*
Ed
 1e-07 1 1 0
1  4 0 3.67394039744206e-16 3.14159265358979
0

0101000
+5 0 -7 0 *
Ed
 1e-07 1 1 0
1  5 0 0 3.14159265358979
2  1 2 0 0 3.14159265358979
0

0101000
+12 0 -5 0 *
Wi

0101100
+10 0 -8 0 +6 0 -4 0 -3 0 *
Fa
0  1e-07 1 0

0101000
+2 0 *

-1 0 "#;

/// Meshes the single face in `brep` on a worker thread so that a regression fails on time instead of
/// hanging the test run. Returns (nodes, triangles, elapsed).
fn mesh_face(brep: &'static str) -> (usize, usize, Duration) {
    let (tx, rx) = mpsc::channel();
    thread::spawn(move || {
        let shape = brep_tools::read(brep).expect("read BREP").shape;
        let ex = Explorer::find(&shape, ShapeEnum::Face);
        assert!(ex.more(), "no face in the BREP");
        let face = Face::from_shape_unchecked(ex.current().clone());
        let t0 = Instant::now();
        let mesh = IncrementalMesh::new(&shape, LIN_DEFL, false, ANG_DEFL);
        let elapsed = t0.elapsed();
        let tri = mesh
            .result()
            .triangulation_for_face(&face)
            .expect("face triangulated");
        for t in &tri.triangles {
            assert!(
                t.iter().all(|&n| n >= 1 && n <= tri.nb_nodes()),
                "node index out of range: {t:?}"
            );
            assert!(
                t[0] != t[1] && t[1] != t[2] && t[2] != t[0],
                "degenerate triangle {t:?}"
            );
        }
        let _ = tx.send((tri.nb_nodes(), tri.nb_triangles(), elapsed));
    });
    match rx.recv_timeout(TIME_LIMIT) {
        Ok(r) => r,
        Err(mpsc::RecvTimeoutError::Timeout) => {
            panic!("meshing the cusp face took over {TIME_LIMIT:?}")
        }
        Err(mpsc::RecvTimeoutError::Disconnected) => panic!("meshing the cusp face panicked"),
    }
}

#[test]
fn cusp_face_lower_meshes_fast_and_whole() {
    let (nodes, tris, elapsed) = mesh_face(FACE_LOWER_CUSP);
    assert!(elapsed < TIME_LIMIT, "took {elapsed:?}");
    // OCCT 8.0.2: 97 nodes, 93 triangles. It leaves open the two slivers at the outer cusps, where the
    // radius 3 arcs touch the radius 9 arc from inside. A full triangulation of a 97-gon has 95, and
    // that is what covering the face up to its rim gives (docs/STATUS.md, "Triangles that close").
    assert_eq!((nodes, tris), (97, 95));
}

#[test]
fn cusp_face_upper_meshes_fast_and_matches_occt() {
    let (nodes, tris, elapsed) = mesh_face(FACE_UPPER_CUSP);
    assert!(elapsed < TIME_LIMIT, "took {elapsed:?}");
    // OCCT 8.0.2: 97 nodes, 95 triangles.
    assert_eq!((nodes, tris), (97, 95));
}
