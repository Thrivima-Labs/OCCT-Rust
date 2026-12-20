// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Regression test for upstream OCCT #1841:
// STEP round-trip of a box fused with a sphere must preserve the spherical protrusion
// (exact volume, bounding box extending to sphere apex, and valid BRepCheck).

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::Fuse;
use occt_check::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::volume_properties;
use occt_io::{read_step, write_step};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::Shape;

fn assert_brep_valid(shape: &Shape, geom_controls: bool, label: &str) {
    let analyzer = Analyzer::new(shape, geom_controls).unwrap_or_else(|e| {
        panic!("{label}: Analyzer::new failed: {e:?}");
    });
    let valid = analyzer.is_valid_shape().unwrap_or_else(|e| {
        panic!("{label}: is_valid_shape failed: {e:?}");
    });
    if !valid {
        let mut diag = String::new();
        for i in 1..=analyzer.extent() {
            let k = analyzer.find_key(i);
            if let Some(res) = analyzer.result_at(i) {
                let st = res.status();
                if st.iter().any(|s| *s != occt_check::Status::NoError) {
                    diag.push_str(&format!("\n  {:?} {:?}: {st:?}", k.shape_type(), k.orientation()));
                }
                for (ctx, lst) in res.base().contexts() {
                    if lst.iter().any(|s| *s != occt_check::Status::NoError) {
                        diag.push_str(&format!(
                            "\n  {:?} {:?} in {:?}: {lst:?}",
                            k.shape_type(),
                            k.orientation(),
                            ctx.shape_type()
                        ));
                    }
                }
            }
        }
        panic!("{label}: BRepCheck_Analyzer reported invalid shape:{diag}");
    }
}

fn check_box_sphere_fuse_roundtrip(
    sph_ax: Ax2,
    radius: f64,
    geom_controls: bool,
    label: &str,
) {
    let box_shape = MakeBox::new(20.0, 20.0, 20.0).solid().unwrap().into_shape();
    let sphere_shape = MakeOneAxis::sphere_axes(sph_ax, radius)
        .solid()
        .unwrap()
        .into_shape();

    let fuse = Fuse::new(box_shape, sphere_shape);
    assert!(
        fuse.is_done() && !fuse.has_errors(),
        "{label}: Fuse failed: {:?}",
        fuse.report()
    );
    let orig = fuse.shape().clone();
    assert_brep_valid(&orig, geom_controls, &format!("{label} orig"));

    let orig_vol = volume_properties(&orig, false, false).unwrap().mass();
    let mut orig_box = BndBox::new();
    brep_bnd_lib::add(&orig, &mut orig_box, true).unwrap();
    let (oxmin, oymin, ozmin, oxmax, oymax, ozmax) = orig_box.get().unwrap();

    let step = write_step(&orig, label).expect("write_step");
    let imp = read_step(step.as_bytes()).expect("read_step");
    assert!(imp.warnings.is_empty(), "{label} warnings: {:?}", imp.warnings);
    assert_eq!(imp.solids.len(), 1, "{label}: expected 1 solid");

    let imp_vol = volume_properties(&imp.shape, false, false).unwrap().mass();
    let rel_err = (imp_vol - orig_vol).abs() / orig_vol.abs().max(1.0);
    assert!(
        rel_err < 1e-5,
        "{label}: volume mismatch: orig={orig_vol}, imp={imp_vol}, rel_err={rel_err}"
    );

    let mut imp_box = BndBox::new();
    brep_bnd_lib::add(&imp.shape, &mut imp_box, true).unwrap();
    let (ixmin, iymin, izmin, ixmax, iymax, izmax) = imp_box.get().unwrap();

    for (name, o, i) in [
        ("xmin", oxmin, ixmin),
        ("ymin", oymin, iymin),
        ("zmin", ozmin, izmin),
        ("xmax", oxmax, ixmax),
        ("ymax", oymax, iymax),
        ("zmax", ozmax, izmax),
    ] {
        assert!(
            (o - i).abs() < 1e-2,
            "{label}: bbox {name} mismatch: orig={o}, imp={i}"
        );
    }

    assert_brep_valid(&imp.shape, geom_controls, &format!("{label} roundtrip"));
}

#[test]
fn occt_issue_1841_sphere_protrusion_on_face_edge_and_corner() {
    let z = Dir::new(0.0, 0.0, 1.0).unwrap();
    let x = Dir::new(1.0, 0.0, 0.0).unwrap();

    // 1. Sphere centered on +Z face (north pole protrusion reaching z = 26).
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(10.0, 10.0, 20.0), z, x).unwrap(),
        6.0,
        true,
        "sphere_on_top_face",
    );

    // 2. Sphere centered on +X face (protrusion crosses seam U=0, reaches x = 26).
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(20.0, 10.0, 10.0), z, x).unwrap(),
        6.0,
        true,
        "sphere_on_x_face",
    );

    // 3. Sphere centered on -X face (protrusion at U=PI, reaches x = -6).
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(0.0, 10.0, 10.0), z, x).unwrap(),
        6.0,
        true,
        "sphere_on_neg_x_face",
    );

    // 4. Sphere centered on +Y face (seam U=0 lies right on the box face y=20, reaches y = 26).
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(10.0, 20.0, 10.0), z, x).unwrap(),
        6.0,
        true,
        "sphere_on_y_face",
    );

    // 5. Sphere centered on -Z face (south pole protrusion reaching z = -6).
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(10.0, 10.0, 0.0), z, x).unwrap(),
        6.0,
        true,
        "sphere_on_bottom_face",
    );

    // 6. Shallow spherical cap protruding out of +X face (free-form pcurve crossing seam U=0, reaches x = 24).
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(18.0, 10.0, 10.0), z, x).unwrap(),
        6.0,
        false,
        "sphere_shallow_cap_x",
    );

    // 7. Shallow spherical cap protruding out of +Z face (circle at v > 0, reaches z = 24).
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(10.0, 10.0, 18.0), z, x).unwrap(),
        6.0,
        true,
        "sphere_shallow_cap_z",
    );

    // 8. Sphere centered near edge (20, 20, 10) (protrudes past two faces).
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(20.0, 20.0, 10.0), z, x).unwrap(),
        6.0,
        true,
        "sphere_on_edge",
    );

    // 9. Sphere centered at corner (20, 20, 20) (protrudes past three faces).
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(20.0, 20.0, 20.0), z, x).unwrap(),
        6.0,
        true,
        "sphere_on_corner",
    );

    // 10. Tilted sphere axis on +X face (non-axis-aligned SPHERICAL_SURFACE placement).
    let tilted_z = Dir::new(1.0, 1.0, 1.0).unwrap();
    let tilted_x = Dir::new(1.0, -1.0, 0.0).unwrap();
    check_box_sphere_fuse_roundtrip(
        Ax2::new(Pnt::new(20.0, 10.0, 10.0), tilted_z, tilted_x).unwrap(),
        6.0,
        false,
        "sphere_tilted_on_x_face",
    );
}
