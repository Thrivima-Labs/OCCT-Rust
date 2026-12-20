// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Pure-Rust CAD file I/O (STEP AP214/AP242 and STL) integration tests for occt-rs.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_brepbuilder::{MakeEdge, MakeFace, MakePolygon, MakeWire};
use occt_check::Analyzer;
use occt_geom::{BSplineCurve, BSplineSurface, Circle, Curve, GeomSurface, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_gprop::{surface_properties, volume_properties};
use occt_io::{
    read_step, read_stl, stl_to_shape, write_step, write_stl_ascii, write_stl_binary, StlTriangle,
};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_prim::MakeRevol;
use occt_topo::top_exp::map_shapes;
use occt_topo::{Builder, IndexedMapOfShape, Location, Shape, ShapeEnum};

fn count_unique(shape: &Shape, kind: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    map_shapes(shape, kind, &mut m);
    m.extent()
}

fn shape_volume(shape: &Shape) -> f64 {
    volume_properties(shape, false, false)
        .expect("volume_properties")
        .mass()
}

fn shape_area(shape: &Shape) -> f64 {
    surface_properties(shape, false)
        .expect("surface_properties")
        .mass()
}

fn assert_brep_valid(shape: &Shape, label: &str) {
    let analyzer = Analyzer::new(shape, true).unwrap_or_else(|e| {
        panic!("{label}: BRepCheck_Analyzer::new failed: {e:?}");
    });
    let valid = analyzer.is_valid_shape().unwrap_or_else(|e| {
        panic!("{label}: BRepCheck_Analyzer::is_valid_shape failed: {e:?}");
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

fn assert_close(actual: f64, expected: f64, rel_tol: f64, label: &str) {
    let abs_tol = rel_tol * expected.abs().max(1.0);
    assert!(
        (actual - expected).abs() <= abs_tol,
        "{label}: actual={actual}, expected={expected}, diff={}, tol={abs_tol}",
        (actual - expected).abs()
    );
}

// ============================================================================
// STL Tests
// ============================================================================

#[test]
fn stl_binary_and_ascii_roundtrip_box_and_cylinder() {
    // 1. Box 10 x 20 x 30 -> exact volume 6000, 12 triangles (2 per face).
    let box_shape = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().into_shape();

    let bin_bytes = write_stl_binary(&box_shape, 0.1, 0.5).expect("write_stl_binary box");
    let bin_mesh = read_stl(&bin_bytes).expect("read_stl binary box");
    assert_eq!(bin_mesh.triangles.len(), 12, "box should have 12 triangles");
    let (bmin, bmax) = bin_mesh.bounding_box().unwrap();
    assert_close(bmin[0], 0.0, 1e-5, "box bin xmin");
    assert_close(bmin[1], 0.0, 1e-5, "box bin ymin");
    assert_close(bmin[2], 0.0, 1e-5, "box bin zmin");
    assert_close(bmax[0], 10.0, 1e-5, "box bin xmax");
    assert_close(bmax[1], 20.0, 1e-5, "box bin ymax");
    assert_close(bmax[2], 30.0, 1e-5, "box bin zmax");
    assert_close(bin_mesh.signed_volume(), 6000.0, 1e-5, "box bin volume");

    let ascii_str = write_stl_ascii(&box_shape, "test_box", 0.1, 0.5).expect("write_stl_ascii box");
    assert!(ascii_str.starts_with("solid test_box"));
    assert!(ascii_str.trim_end().ends_with("endsolid test_box"));
    let ascii_mesh = read_stl(ascii_str.as_bytes()).expect("read_stl ascii box");
    assert_eq!(ascii_mesh.triangles.len(), bin_mesh.triangles.len());
    assert_close(ascii_mesh.signed_volume(), 6000.0, 1e-5, "box ascii volume");

    // 2. Binary STL whose 80-byte header starts with "solid " must STILL be detected as binary!
    let mut tricky_bin = bin_bytes.clone();
    tricky_bin[..6].copy_from_slice(b"solid ");
    let tricky_mesh = read_stl(&tricky_bin).expect("read_stl binary with 'solid ' header");
    assert_eq!(tricky_mesh.triangles.len(), 12);
    assert_close(tricky_mesh.signed_volume(), 6000.0, 1e-5, "tricky bin volume");

    // 3. Cylinder R=5, H=20 -> volume = PI * 25 * 20 = 500*PI.
    let cyl_shape = MakeOneAxis::cylinder(5.0, 20.0).solid().unwrap().into_shape();
    let cyl_bin = write_stl_binary(&cyl_shape, 0.05, 0.2).expect("write_stl_binary cyl");
    let cyl_ascii = write_stl_ascii(&cyl_shape, "cyl", 0.05, 0.2).expect("write_stl_ascii cyl");
    let cyl_bin_mesh = read_stl(&cyl_bin).expect("read_stl bin cyl");
    let cyl_ascii_mesh = read_stl(cyl_ascii.as_bytes()).expect("read_stl ascii cyl");

    assert!(cyl_bin_mesh.triangles.len() >= 24);
    assert_eq!(cyl_bin_mesh.triangles.len(), cyl_ascii_mesh.triangles.len());
    let (cmin, cmax) = cyl_bin_mesh.bounding_box().unwrap();
    assert_close(cmin[0], -5.0, 0.01, "cyl xmin");
    assert_close(cmax[0], 5.0, 0.01, "cyl xmax");
    assert_close(cmin[2], 0.0, 1e-5, "cyl zmin");
    assert_close(cmax[2], 20.0, 1e-5, "cyl zmax");
    let expected_cyl_vol = PI * 25.0 * 20.0;
    assert_close(cyl_bin_mesh.signed_volume(), expected_cyl_vol, 0.02, "cyl bin volume");
    assert_close(cyl_ascii_mesh.signed_volume(), expected_cyl_vol, 0.02, "cyl ascii volume");
}

#[test]
fn stl_skips_degenerate_triangles_and_sews_box_to_solid() {
    // Build a 10x10x10 cube STL + inject a zero-area degenerate triangle, verify read_stl skips it
    // and stl_to_shape builds a valid closed Solid of exact volume 1000.0.
    let cube = MakeBox::new(10.0, 10.0, 10.0).solid().unwrap().into_shape();
    let mut ascii = write_stl_ascii(&cube, "cube10", 0.1, 0.5).unwrap();
    let degen_facet = "\
  facet normal 0 0 1
    outer loop
      vertex 1 1 1
      vertex 1 1 1
      vertex 2 2 2
    endloop
  endfacet
";
    let insert_pos = ascii.rfind("endsolid").unwrap();
    ascii.insert_str(insert_pos, degen_facet);

    let mesh = read_stl(ascii.as_bytes()).expect("read_stl with degenerate triangle");
    assert_eq!(mesh.triangles.len(), 12, "degenerate triangle must be skipped");

    let sewn = stl_to_shape(&mesh, 1e-3).expect("stl_to_shape cube10");
    assert_eq!(sewn.shape_type(), ShapeEnum::Solid, "closed STL should produce a Solid");
    assert_close(shape_volume(&sewn), 1000.0, 1e-5, "stl_to_shape cube10 volume");
    assert_close(shape_area(&sewn), 600.0, 1e-5, "stl_to_shape cube10 area");
    assert_brep_valid(&sewn, "stl_to_shape cube10");

    // Also test direct manual StlMesh with a degenerate triangle passed directly to stl_to_shape.
    let mut mesh2 = mesh.clone();
    mesh2.triangles.push(StlTriangle {
        normal: [0.0, 0.0, 0.0],
        v: [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
    });
    let sewn2 = stl_to_shape(&mesh2, 1e-3).expect("stl_to_shape skipping collinear tri");
    assert_eq!(sewn2.shape_type(), ShapeEnum::Solid);
    assert_close(shape_volume(&sewn2), 1000.0, 1e-5, "stl_to_shape cube10 #2 volume");
}

// ============================================================================
// STEP AP214/AP242 Round-Trip Tests
// ============================================================================

#[test]
fn step_roundtrip_box() {
    let orig = MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().into_shape();
    let step = write_step(&orig, "box_10x20x30").expect("write_step box");
    let imp = read_step(step.as_bytes()).expect("read_step box");

    assert_close(imp.unit_scale_mm, 1.0, 1e-12, "unit scale mm");
    assert_eq!(imp.solids.len(), 1);
    assert!(imp.warnings.is_empty(), "warnings: {:?}", imp.warnings);
    assert_eq!(count_unique(&imp.shape, ShapeEnum::Face), 6);
    assert_eq!(count_unique(&imp.shape, ShapeEnum::Edge), 12);
    assert_eq!(count_unique(&imp.shape, ShapeEnum::Vertex), 8);
    assert_close(shape_volume(&imp.shape), 6000.0, 1e-6, "box STEP volume");
    assert_brep_valid(&imp.shape, "STEP box");
}

#[test]
fn step_roundtrip_cylinder() {
    let r = 8.0;
    let h = 25.0;
    let orig = MakeOneAxis::cylinder(r, h).solid().unwrap().into_shape();
    let expected_vol = PI * r * r * h;

    let step = write_step(&orig, "cylinder").expect("write_step cylinder");
    let imp = read_step(step.as_bytes()).expect("read_step cylinder");

    assert_eq!(imp.solids.len(), 1);
    assert!(imp.warnings.is_empty(), "warnings: {:?}", imp.warnings);
    assert_eq!(count_unique(&imp.shape, ShapeEnum::Face), 3);
    assert_eq!(count_unique(&imp.shape, ShapeEnum::Edge), 3);
    assert_close(shape_volume(&imp.shape), expected_vol, 1e-5, "cylinder STEP volume");
    assert_brep_valid(&imp.shape, "STEP cylinder");
}

#[test]
fn step_roundtrip_cone_frustum_sphere_torus() {
    // 1. Cone frustum (R1=10, R2=4, H=15)
    let r1 = 10.0_f64;
    let r2 = 4.0_f64;
    let h = 15.0_f64;
    let frustum = MakeOneAxis::cone(r1, r2, h).unwrap().solid().unwrap().into_shape();
    let expected_frustum = PI * h / 3.0 * (r1 * r1 + r1 * r2 + r2 * r2);
    let step_f = write_step(&frustum, "frustum").expect("write_step frustum");
    let imp_f = read_step(step_f.as_bytes()).expect("read_step frustum");
    assert_eq!(imp_f.solids.len(), 1);
    assert_close(shape_volume(&imp_f.shape), expected_frustum, 1e-4, "frustum STEP volume");
    assert_brep_valid(&imp_f.shape, "STEP frustum");

    // 2. Sharp cone (R1=10, R2=0, H=18)
    let cone = MakeOneAxis::cone(10.0, 0.0, 18.0).unwrap().solid().unwrap().into_shape();
    let expected_cone = PI * 100.0 * 18.0 / 3.0;
    let step_c = write_step(&cone, "cone").expect("write_step cone");
    let imp_c = read_step(step_c.as_bytes()).expect("read_step cone");
    assert_eq!(imp_c.solids.len(), 1);
    assert_close(shape_volume(&imp_c.shape), expected_cone, 1e-4, "cone STEP volume");
    assert_brep_valid(&imp_c.shape, "STEP cone");

    // 3. Sphere (R=12)
    let rs = 12.0_f64;
    let sphere = MakeOneAxis::sphere(rs).solid().unwrap().into_shape();
    let expected_sphere = 4.0 / 3.0 * PI * rs.powi(3);
    let step_s = write_step(&sphere, "sphere").expect("write_step sphere");
    let imp_s = read_step(step_s.as_bytes()).expect("read_step sphere");
    assert_eq!(imp_s.solids.len(), 1);
    assert_close(shape_volume(&imp_s.shape), expected_sphere, 1e-4, "sphere STEP volume");
    assert_brep_valid(&imp_s.shape, "STEP sphere");

    // 4. Torus (R_major=20, R_minor=5)
    let rmaj = 20.0_f64;
    let rmin = 5.0_f64;
    let torus = MakeOneAxis::torus(rmaj, rmin).solid().unwrap().into_shape();
    let expected_torus = 2.0 * PI * PI * rmaj * rmin * rmin;
    let step_t = write_step(&torus, "torus").expect("write_step torus");
    let imp_t = read_step(step_t.as_bytes()).expect("read_step torus");
    assert_eq!(imp_t.solids.len(), 1);
    assert_close(shape_volume(&imp_t.shape), expected_torus, 1e-4, "torus STEP volume");
    assert_brep_valid(&imp_t.shape, "STEP torus");
}

#[test]
fn step_roundtrip_revolved_hollow_tube() {
    // Rectangle in XZ plane from x in [5, 10], z in [0, 20], revolved 360 deg around Z axis.
    // Exact volume = PI * (10^2 - 5^2) * 20 = 1500 * PI.
    let poly = MakePolygon::from_points(
        &[
            Pnt::new(5.0, 0.0, 0.0),
            Pnt::new(10.0, 0.0, 0.0),
            Pnt::new(10.0, 0.0, 20.0),
            Pnt::new(5.0, 0.0, 20.0),
        ],
        true,
    )
    .unwrap();
    let xz_plane = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(
        &Ax2::new(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(0.0, -1.0, 0.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap(),
    ))));
    let profile = MakeFace::surface_wire(&xz_plane, poly.wire().unwrap(), true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();

    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let revol = MakeRevol::full(profile.as_shape(), &axis, false).expect("MakeRevol hollow tube");
    let orig = revol.shape().clone();
    let expected_vol = PI * (100.0 - 25.0) * 20.0;
    assert_close(shape_volume(&orig), expected_vol, 1e-5, "orig revolved tube volume");

    let step = write_step(&orig, "hollow_tube").expect("write_step hollow_tube");
    let imp = read_step(step.as_bytes()).expect("read_step hollow_tube");

    assert_eq!(imp.solids.len(), 1);
    assert!(imp.warnings.is_empty(), "warnings: {:?}", imp.warnings);
    assert_close(shape_volume(&imp.shape), expected_vol, 1e-4, "revolved tube STEP volume");
    assert_brep_valid(&imp.shape, "STEP hollow tube");
}

#[test]
fn step_roundtrip_plate_with_circular_hole() {
    // 40 x 40 square plate at z=0 with central circular hole R=8, extruded along +Z by 10.
    // Exact volume = (40*40 - PI*8^2) * 10 = (1600 - 64*PI) * 10.
    let outer = MakePolygon::from_points(
        &[
            Pnt::new(-20.0, -20.0, 0.0),
            Pnt::new(20.0, -20.0, 0.0),
            Pnt::new(20.0, 20.0, 0.0),
            Pnt::new(-20.0, 20.0, 0.0),
        ],
        true,
    )
    .unwrap()
    .wire()
    .unwrap()
    .clone();

    let circ = Arc::new(Curve::Circle(
        Circle::new(occt_gp::gp::XOY, 8.0).unwrap(),
    ));
    let hole_edge = MakeEdge::curve(&circ).unwrap().edge().unwrap().clone();
    // Reverse circle edge so the hole wire is CW in XY plane (+Z normal).
    let hole_wire = MakeWire::from_edges(&[hole_edge.reversed()])
        .unwrap()
        .wire()
        .unwrap()
        .clone();

    let xy_plane = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&occt_gp::gp::XOY))));
    let mut mf = MakeFace::surface_wire(&xy_plane, &outer, true).unwrap();
    mf.add(&hole_wire).unwrap();
    let plate_face = mf.face_result().unwrap().clone();

    let prism = MakePrism::new(plate_face.as_shape(), &Vec3::new(0.0, 0.0, 10.0), false, true)
        .expect("MakePrism plate with hole");
    let orig = prism.shape.clone();
    let expected_vol = (1600.0 - 64.0 * PI) * 10.0;
    assert_close(shape_volume(&orig), expected_vol, 1e-5, "orig plate volume");

    let step = write_step(&orig, "plate_with_hole").expect("write_step plate");
    assert!(step.contains("FACE_OUTER_BOUND"));
    assert!(step.contains("FACE_BOUND"));

    let imp = read_step(step.as_bytes()).expect("read_step plate");
    assert_eq!(imp.solids.len(), 1);
    assert!(imp.warnings.is_empty(), "warnings: {:?}", imp.warnings);
    assert_close(shape_volume(&imp.shape), expected_vol, 1e-4, "plate STEP volume");
    assert_brep_valid(&imp.shape, "STEP plate with hole");
}

#[test]
fn step_roundtrip_multi_solid_compound_and_inch_units_and_assembly() {
    // 1. Multi-solid Compound round-trip
    let b1 = MakeBox::new(10.0, 10.0, 10.0).solid().unwrap().into_shape();
    let b2 = MakeBox::from_pnt(&Pnt::new(30.0, 0.0, 0.0), 5.0, 6.0, 8.0)
        .solid()
        .unwrap()
        .into_shape();
    let comp = Builder.make_compound();
    Builder.add(comp.as_shape(), &b1).unwrap();
    Builder.add(comp.as_shape(), &b2).unwrap();

    let step_comp = write_step(comp.as_shape(), "two_boxes").expect("write_step compound");
    let imp_comp = read_step(step_comp.as_bytes()).expect("read_step compound");
    assert_eq!(imp_comp.solids.len(), 2);
    assert_close(shape_volume(&imp_comp.shape), 1000.0 + 240.0, 1e-5, "compound volume");

    // 2. External STEP snippet with INCH units (CONVERSION_BASED_UNIT('INCH', ...))
    //    Take a 1 x 2 x 3 inch box -> must scale by 25.4x to 25.4 x 50.8 x 76.2 mm!
    let unit_box = MakeBox::new(1.0, 2.0, 3.0).solid().unwrap().into_shape();
    let mm_step = write_step(&unit_box, "inch_box").unwrap();
    // Replace the SI mm length unit with a CONVERSION_BASED_UNIT('INCH', ...) + /* comment */
    let inch_step = mm_step.replace(
        "( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )",
        "/* inch unit override */\n( CONVERSION_BASED_UNIT('INCH',#9001) LENGTH_UNIT() NAMED_UNIT(#9002) );\n#9001 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE(25.4),#9003);\n#9002 = DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n#9003 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) )",
    );

    let imp_inch = read_step(inch_step.as_bytes()).expect("read_step inch box");
    assert_close(imp_inch.unit_scale_mm, 25.4, 1e-9, "inch unit_scale_mm");
    let expected_mm_vol = 1.0 * 2.0 * 3.0 * 25.4_f64.powi(3);
    assert_close(shape_volume(&imp_inch.shape), expected_mm_vol, 1e-4, "inch box volume in mm^3");

    let mut bbox = BndBox::new();
    brep_bnd_lib::add(&imp_inch.shape, &mut bbox, true).unwrap();
    let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().unwrap();
    assert_close(xmax - xmin, 25.4, 1e-4, "inch box dx");
    assert_close(ymax - ymin, 50.8, 1e-4, "inch box dy");
    assert_close(zmax - zmin, 76.2, 1e-4, "inch box dz");
    assert_brep_valid(&imp_inch.shape, "STEP inch box");

    // 3. Assembly placement via NEXT_ASSEMBLY_USAGE_OCCURRENCE + ITEM_DEFINED_TRANSFORMATION
    let small_box = MakeBox::new(10.0, 10.0, 10.0).solid().unwrap().into_shape();
    let base_step = write_step(&small_box, "part_box").unwrap();
    // Inject a parent assembly product with two placed occurrences at (0,0,0) and (50,0,0).
    let asm_tail = "\
#8001 = PRODUCT('asm','asm','',(#3));
#8002 = PRODUCT_DEFINITION_FORMATION('','',#8001);
#8003 = PRODUCT_DEFINITION('design','',#8002,#6);
#8004 = PRODUCT_DEFINITION_SHAPE('','',#8003);
#8005 = CARTESIAN_POINT('',(0.,0.,0.));
#8006 = DIRECTION('',(0.,0.,1.));
#8007 = DIRECTION('',(1.,0.,0.));
#8008 = AXIS2_PLACEMENT_3D('',#8005,#8006,#8007);
#8009 = SHAPE_REPRESENTATION('asm',(#8008),#13);
#8010 = SHAPE_DEFINITION_REPRESENTATION(#8004,#8009);
#8011 = CARTESIAN_POINT('',(50.,0.,0.));
#8012 = AXIS2_PLACEMENT_3D('',#8011,#8006,#8007);
#8013 = ITEM_DEFINED_TRANSFORMATION('trsf','',#8008,#8012);
#8014 = NEXT_ASSEMBLY_USAGE_OCCURRENCE('occ1','occ1','',#8003,#7,$);
#8015 = PRODUCT_DEFINITION_SHAPE('','',#8014);
#8016 = ( REPRESENTATION_RELATIONSHIP('','',#15,#8009) REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#8013) SHAPE_REPRESENTATION_RELATIONSHIP() );
#8017 = CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#8016,#8015);
";
    // Find the ADVANCED_BREP_SHAPE_REPRESENTATION id in base_step to wire #8016 cleanly.
    let rep_id_line = base_step
        .lines()
        .find(|l| l.contains("ADVANCED_BREP_SHAPE_REPRESENTATION"))
        .unwrap();
    let rep_id_str = rep_id_line.split('=').next().unwrap().trim();
    let asm_tail_wired = asm_tail.replace("#15", rep_id_str);
    let asm_step = base_step.replace("ENDSEC;\nEND-ISO-10303-21;", &format!("{asm_tail_wired}ENDSEC;\nEND-ISO-10303-21;"));

    let imp_asm = read_step(asm_step.as_bytes()).expect("read_step assembly");
    assert_eq!(imp_asm.solids.len(), 1);
    let mut abox = BndBox::new();
    brep_bnd_lib::add(&imp_asm.shape, &mut abox, true).unwrap();
    let (axmin, _, _, axmax, _, _) = abox.get().unwrap();
    assert_close(axmin, 50.0, 1e-4, "assembly translated xmin");
    assert_close(axmax, 60.0, 1e-4, "assembly translated xmax");
    assert_close(shape_volume(&imp_asm.shape), 1000.0, 1e-5, "assembly solid volume");
}

#[test]
fn step_roundtrip_bspline_curve_and_surface() {
    // Build a curved rational B-spline surface patch (3x3 degree-2 NURBS dome) + B-spline boundary edges.
    let poles = vec![
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(0.0, 5.0, 1.0),
        Pnt::new(0.0, 10.0, 0.0),
        Pnt::new(5.0, 0.0, 1.0),
        Pnt::new(5.0, 5.0, 4.0),
        Pnt::new(5.0, 10.0, 1.0),
        Pnt::new(10.0, 0.0, 0.0),
        Pnt::new(10.0, 5.0, 1.0),
        Pnt::new(10.0, 10.0, 0.0),
    ];
    let weights = vec![1.0, 1.0, 1.0, 1.0, 1.5, 1.0, 1.0, 1.0, 1.0];
    let knots = [0.0, 1.0];
    let mults = [3, 3];
    let nurbs = BSplineSurface::new_rational(
        &poles, &weights, 3, &knots, &knots, &mults, &mults, 2, 2, false, false,
    )
    .expect("BSplineSurface::new_rational");
    let surf: Arc<Surface> = Arc::new(Surface::BSpline(nurbs.clone()));

    let orig_face = MakeFace::surface(&surf, 1e-7)
        .expect("MakeFace BSplineSurface")
        .face_result()
        .unwrap()
        .clone();
    let orig_area = shape_area(orig_face.as_shape());
    let orig_center = nurbs.d0(0.5, 0.5).unwrap();

    // Also build a planar face bounded by a rational B-spline curve + 3 lines to test B-spline curve edges.
    let curve_poles = vec![
        Pnt::new(0.0, 0.0, 0.0),
        Pnt::new(5.0, 3.0, 0.0),
        Pnt::new(10.0, 0.0, 0.0),
    ];
    let curve_weights = vec![1.0, 1.25, 1.0];
    let bsc = BSplineCurve::new_rational(
        curve_poles,
        curve_weights,
        vec![0.0, 1.0],
        vec![3, 3],
        2,
        false,
        true,
    )
    .unwrap();
    let e_bs = MakeEdge::curve(&Arc::new(Curve::BSpline(bsc)))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e_r = MakeEdge::from_points(&Pnt::new(10.0, 0.0, 0.0), &Pnt::new(10.0, -5.0, 0.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e_b = MakeEdge::from_points(&Pnt::new(10.0, -5.0, 0.0), &Pnt::new(0.0, -5.0, 0.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let e_l = MakeEdge::from_points(&Pnt::new(0.0, -5.0, 0.0), &Pnt::new(0.0, 0.0, 0.0))
        .unwrap()
        .edge()
        .unwrap()
        .clone();
    let w = MakeWire::from_edges(&[e_bs, e_r, e_b, e_l])
        .unwrap()
        .wire()
        .unwrap()
        .clone();
    let pln = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&occt_gp::gp::XOY))));
    let curve_face = MakeFace::surface_wire(&pln, &w, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let orig_curve_face_area = shape_area(curve_face.as_shape());

    // Round-trip the rational NURBS surface patch.
    let step_surf = write_step(orig_face.as_shape(), "nurbs_patch").expect("write_step nurbs");
    assert!(step_surf.contains("RATIONAL_B_SPLINE_SURFACE"));
    assert!(step_surf.contains("RATIONAL_B_SPLINE_CURVE") || step_surf.contains("B_SPLINE_CURVE_WITH_KNOTS"));

    let imp_surf = read_step(step_surf.as_bytes()).expect("read_step nurbs");
    assert!(imp_surf.warnings.is_empty(), "warnings: {:?}", imp_surf.warnings);
    assert_eq!(count_unique(&imp_surf.shape, ShapeEnum::Face), 1);
    assert_close(shape_area(&imp_surf.shape), orig_area, 1e-4, "NURBS patch STEP area");

    // Verify the imported surface evaluates identically at (0.5, 0.5).
    let ex = occt_topo::Explorer::find(&imp_surf.shape, ShapeEnum::Face);
    let imp_face = occt_topo::Face::from_shape_unchecked(ex.current().clone());
    let (s_opt, _) = occt_topo::brep::tool::surface(&imp_face);
    let imp_center = s_opt.unwrap().d0(0.5, 0.5).unwrap();
    assert!(
        imp_center.distance(&orig_center) < 1e-6,
        "NURBS center mismatch: orig={orig_center:?}, imp={imp_center:?}"
    );

    // Round-trip the face with rational B-spline edge.
    let step_curve = write_step(curve_face.as_shape(), "bspline_edge_face").expect("write_step bsc");
    assert!(step_curve.contains("RATIONAL_B_SPLINE_CURVE"));
    let imp_curve = read_step(step_curve.as_bytes()).expect("read_step bsc");
    assert!(imp_curve.warnings.is_empty(), "warnings: {:?}", imp_curve.warnings);
    assert_close(
        shape_area(&imp_curve.shape),
        orig_curve_face_area,
        1e-4,
        "rational B-spline curve face area",
    );

    // Also test a translated B-spline surface face (verifying Location handling).
    let mut trsf = Trsf::new();
    trsf.set_translation(&Vec3::new(0.0, 0.0, 15.0));
    let moved_face = orig_face.moved(&Location::new(&trsf));
    let step_moved = write_step(moved_face.as_shape(), "moved_nurbs").unwrap();
    let imp_moved = read_step(step_moved.as_bytes()).unwrap();
    let ex2 = occt_topo::Explorer::find(&imp_moved.shape, ShapeEnum::Face);
    let mf2 = occt_topo::Face::from_shape_unchecked(ex2.current().clone());
    let imp_c2 = occt_topo::brep::tool::surface(&mf2).0.unwrap().d0(0.5, 0.5).unwrap();
    assert_close(imp_c2.z(), orig_center.z() + 15.0, 1e-6, "moved NURBS z");
}

#[test]
fn step_external_seamless_cylinder_ellipse_and_mapped_item() {
    // 1. Hand-crafted external AP214 STEP cylinder with NO seam edge (two separate circular
    //    FACE_BOUNDs on the CYLINDRICAL_SURFACE), plus /* comments */, SI_UNIT in metres,
    //    and MAPPED_ITEM instancing a second copy translated by (0, 0, 0.05 m = 50 mm).
    let seamless_cyl_step = r#"ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('seam-less cylinder + MAPPED_ITEM in metres'),'2;1');
FILE_NAME('cyl_m.step','2026-01-01T00:00:00',('test'),('test'),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));
ENDSEC;
DATA;
/* Unit = METRE -> 1000 mm */
#1 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT($,.METRE.) );
#2 = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );
#3 = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2)) REPRESENTATION_CONTEXT('ctx','3D') );
#10 = CARTESIAN_POINT('',(0.,0.,0.));
#11 = CARTESIAN_POINT('',(0.,0.,0.02));
#12 = CARTESIAN_POINT('',(0.01,0.,0.));
#13 = CARTESIAN_POINT('',(0.01,0.,0.02));
#14 = DIRECTION('',(0.,0.,1.));
#15 = DIRECTION('',(1.,0.,0.));
#16 = AXIS2_PLACEMENT_3D('',#10,#14,#15);
#17 = AXIS2_PLACEMENT_3D('',#11,#14,#15);
#20 = VERTEX_POINT('',#12);
#21 = VERTEX_POINT('',#13);
#22 = CIRCLE('',#16,0.01);
#23 = CIRCLE('',#17,0.01);
#24 = EDGE_CURVE('',#20,#20,#22,.T.);
#25 = EDGE_CURVE('',#21,#21,#23,.T.);
/* Bottom planar face (normal -Z, same_sense = .F.) */
#30 = PLANE('',#16);
#31 = ORIENTED_EDGE('',*,*,#24,.F.);
#32 = EDGE_LOOP('',(#31));
#33 = FACE_OUTER_BOUND('',#32,.T.);
#34 = ADVANCED_FACE('',(#33),#30,.F.);
/* Top planar face (normal +Z, same_sense = .T.) */
#40 = PLANE('',#17);
#41 = ORIENTED_EDGE('',*,*,#25,.T.);
#42 = EDGE_LOOP('',(#41));
#43 = FACE_OUTER_BOUND('',#42,.T.);
#44 = ADVANCED_FACE('',(#43),#40,.T.);
/* Lateral cylindrical face with TWO separate circular bounds (NO seam edge!) */
#50 = CYLINDRICAL_SURFACE('',#16,0.01);
#51 = ORIENTED_EDGE('',*,*,#24,.T.);
#52 = EDGE_LOOP('',(#51));
#53 = FACE_BOUND('',#52,.T.);
#54 = ORIENTED_EDGE('',*,*,#25,.F.);
#55 = EDGE_LOOP('',(#54));
#56 = FACE_BOUND('',#55,.T.);
#57 = ADVANCED_FACE('',(#53,#56),#50,.T.);
#60 = CLOSED_SHELL('',(#34,#44,#57));
#61 = MANIFOLD_SOLID_BREP('cyl_m',#60);
#70 = ADVANCED_BREP_SHAPE_REPRESENTATION('part',(#16,#61),#3);
/* Root assembly instancing #70 twice via MAPPED_ITEM */
#80 = REPRESENTATION_MAP(#16,#70);
#81 = CARTESIAN_POINT('',(0.05,0.,0.));
#82 = AXIS2_PLACEMENT_3D('',#81,#14,#15);
#83 = MAPPED_ITEM('inst1',#80,#16);
#84 = MAPPED_ITEM('inst2',#80,#82);
#85 = SHAPE_REPRESENTATION('root_asm',(#16,#83,#84),#3);
ENDSEC;
END-ISO-10303-21;
"#;

    let imp = read_step(seamless_cyl_step.as_bytes()).expect("read_step seamless metre cylinder");
    assert_close(imp.unit_scale_mm, 1000.0, 1e-9, "metre unit scale");
    assert_eq!(imp.solids.len(), 2, "expected 2 MAPPED_ITEM solid instances");
    // Each cylinder has R=10 mm, H=20 mm -> vol = PI * 100 * 20 = 2000*PI. Two instances = 4000*PI.
    let single_vol = PI * 100.0 * 20.0;
    assert_close(shape_volume(&imp.solids[0]), single_vol, 1e-4, "inst1 cylinder vol");
    assert_close(shape_volume(&imp.solids[1]), single_vol, 1e-4, "inst2 cylinder vol");
    assert_close(shape_volume(&imp.shape), 2.0 * single_vol, 1e-4, "total assembly vol");
    assert_brep_valid(&imp.solids[0], "seamless STEP cylinder");

    // 2. Ellipse face + SurfaceOfLinearExtrusion + SurfaceOfRevolution round-trip
    let ell = Arc::new(Curve::Ellipse(
        occt_geom::Ellipse::new(occt_gp::gp::XOY, 12.0, 6.0).unwrap(),
    ));
    let ell_edge = MakeEdge::curve(&ell).unwrap().edge().unwrap().clone();
    let ell_wire = MakeWire::from_edges(&[ell_edge]).unwrap().wire().unwrap().clone();
    let xy = Arc::new(Surface::Plane(Plane::new(Ax3::from_ax2(&occt_gp::gp::XOY))));
    let ell_face = MakeFace::surface_wire(&xy, &ell_wire, true)
        .unwrap()
        .face_result()
        .unwrap()
        .clone();
    let ell_prism = MakePrism::new(ell_face.as_shape(), &Vec3::new(0.0, 0.0, 10.0), false, true)
        .expect("MakePrism ellipse");
    let expected_ell_vol = PI * 12.0 * 6.0 * 10.0;
    let ell_step = write_step(&ell_prism.shape, "elliptic_prism").expect("write_step ellipse");
    assert!(ell_step.contains("ELLIPSE"));
    assert!(ell_step.contains("SURFACE_OF_LINEAR_EXTRUSION"));
    let imp_ell = read_step(ell_step.as_bytes()).expect("read_step ellipse");
    assert_eq!(imp_ell.solids.len(), 1);
    assert_close(shape_volume(&imp_ell.shape), expected_ell_vol, 1e-3, "elliptic prism STEP vol");
}

