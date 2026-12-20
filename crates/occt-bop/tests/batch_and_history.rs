//! Integration tests for batched multi-tool booleans (`Cut::new_multi`, `Fuse::new_multi`,
//! `Fuse::batch`, `Common::new_multi`) and exact persistent topological history
//! (`modified`, `generated`, `is_deleted`).

#![allow(clippy::mutable_key_type)]

use std::collections::HashSet;
use std::f64::consts::PI;
use std::time::Instant;

use occt_bop::{Common, Cut, Fuse, ShapeKey};
use occt_check::Analyzer;
use occt_gp::{Ax2, Dir, Pnt};
use occt_gprop::volume_properties;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::brep::tool as brep_tool;
use occt_topo::{Explorer, Shape, ShapeEnum, Vertex};

fn mk_box(x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) -> Shape {
    MakeBox::from_corners(&Pnt::new(x0, y0, z0), &Pnt::new(x1, y1, z1))
        .solid()
        .unwrap()
        .into_shape()
}

fn mk_cyl(ox: f64, oy: f64, oz: f64, r: f64, h: f64) -> Shape {
    let ax = Ax2::from_pnt_dir(Pnt::new(ox, oy, oz), Dir::new(0.0, 0.0, 1.0).unwrap());
    MakeOneAxis::cylinder_axes(ax, r, h)
        .solid()
        .unwrap()
        .into_shape()
}

fn collect_faces(s: &Shape) -> Vec<Shape> {
    let mut out = Vec::new();
    let mut seen: HashSet<ShapeKey> = HashSet::new();
    let mut exp = Explorer::find(s, ShapeEnum::Face);
    while exp.more() {
        let f = exp.current().clone();
        if seen.insert(ShapeKey(f.clone())) {
            out.push(f);
        }
        exp.next();
    }
    out
}

fn count_shapes(s: &Shape, t: ShapeEnum) -> usize {
    let mut seen: HashSet<ShapeKey> = HashSet::new();
    let mut exp = Explorer::find(s, t);
    while exp.more() {
        seen.insert(ShapeKey(exp.current().clone()));
        exp.next();
    }
    seen.len()
}

fn face_z_bounds(face: &Shape) -> (f64, f64) {
    let mut zmin = f64::INFINITY;
    let mut zmax = f64::NEG_INFINITY;
    let mut exp = Explorer::find(face, ShapeEnum::Vertex);
    while exp.more() {
        if let Ok(v) = Vertex::try_from(exp.current().clone()) {
            let z = brep_tool::pnt(&v).z();
            zmin = zmin.min(z);
            zmax = zmax.max(z);
        }
        exp.next();
    }
    (zmin, zmax)
}

#[test]
fn cut_multi_16_through_holes_on_plate() {
    let plate = mk_box(-60.0, -60.0, 0.0, 60.0, 60.0, 10.0);
    let n_holes = 16usize;
    let bolt_r = 40.0_f64;
    let hole_r = 3.0_f64;
    let tools: Vec<Shape> = (0..n_holes)
        .map(|i| {
            let ang = 2.0 * PI * (i as f64) / (n_holes as f64);
            mk_cyl(bolt_r * ang.cos(), bolt_r * ang.sin(), -2.0, hole_r, 14.0)
        })
        .collect();

    let expected_vol = 120.0 * 120.0 * 10.0 - (n_holes as f64) * PI * hole_r * hole_r * 10.0;

    let t_batch = Instant::now();
    let batch = Cut::new_multi(vec![plate.clone()], tools.clone());
    let batch_ms = t_batch.elapsed().as_secs_f64() * 1e3;

    assert!(batch.is_done(), "Cut::new_multi failed: {:?}", batch.report());
    assert!(!batch.has_errors(), "Cut::new_multi errors: {:?}", batch.report());
    assert_eq!(count_shapes(batch.shape(), ShapeEnum::Solid), 1);
    assert_eq!(count_shapes(batch.shape(), ShapeEnum::Face), 6 + n_holes);

    let batch_vol = volume_properties(batch.shape(), false, false)
        .unwrap()
        .mass();
    assert!(
        (batch_vol - expected_vol).abs() < 1e-4,
        "batch_vol={batch_vol} expected={expected_vol}"
    );
    let valid = Analyzer::new(batch.shape(), true)
        .unwrap()
        .is_valid_shape()
        .unwrap();
    assert!(valid, "Cut::new_multi produced invalid solid");

    // Compare against 16 sequential Cuts.
    let t_seq = Instant::now();
    let mut acc = plate;
    for tool in tools {
        let c = Cut::new(acc, tool);
        assert!(c.is_done() && !c.has_errors());
        acc = c.shape().clone();
    }
    let seq_ms = t_seq.elapsed().as_secs_f64() * 1e3;
    let seq_vol = volume_properties(&acc, false, false).unwrap().mass();
    assert!((seq_vol - expected_vol).abs() < 1e-4);

    let speedup = seq_ms / batch_ms.max(1e-6);
    println!(
        "16-hole plate Cut: batch={batch_ms:.2}ms seq={seq_ms:.2}ms speedup={speedup:.2}x"
    );
    assert!(
        batch_ms < seq_ms,
        "expected Cut::new_multi ({batch_ms:.2}ms) to be faster than sequential ({seq_ms:.2}ms)"
    );
}

#[test]
fn fuse_multi_12_bosses_on_disc() {
    let disc_r = 50.0_f64;
    let disc_h = 8.0_f64;
    let disc = mk_cyl(0.0, 0.0, 0.0, disc_r, disc_h);

    let n_bosses = 12usize;
    let ring_r = 35.0_f64;
    let boss_r = 4.0_f64;
    let boss_h = 12.0_f64;
    // Bosses overlap disc by 2mm in Z (z = 6..18) for clean solid boolean union.
    let bosses: Vec<Shape> = (0..n_bosses)
        .map(|i| {
            let ang = 2.0 * PI * (i as f64) / (n_bosses as f64);
            mk_cyl(ring_r * ang.cos(), ring_r * ang.sin(), disc_h - 2.0, boss_r, boss_h)
        })
        .collect();

    let added_h = boss_h - 2.0;
    let expected_vol = PI * disc_r * disc_r * disc_h
        + (n_bosses as f64) * PI * boss_r * boss_r * added_h;

    let t_batch = Instant::now();
    let fused = Fuse::new_multi(vec![disc.clone()], bosses.clone());
    let batch_ms = t_batch.elapsed().as_secs_f64() * 1e3;

    assert!(fused.is_done(), "Fuse::new_multi failed: {:?}", fused.report());
    assert!(!fused.has_errors(), "Fuse::new_multi errors: {:?}", fused.report());
    assert_eq!(count_shapes(fused.shape(), ShapeEnum::Solid), 1);

    let batch_vol = volume_properties(fused.shape(), false, false)
        .unwrap()
        .mass();
    assert!(
        (batch_vol - expected_vol).abs() < 1e-4,
        "batch_vol={batch_vol} expected={expected_vol}"
    );
    let valid = Analyzer::new(fused.shape(), true)
        .unwrap()
        .is_valid_shape()
        .unwrap();
    assert!(valid, "Fuse::new_multi produced invalid solid");

    // Also verify Fuse::batch produces the same volume.
    let mut all_shapes = Vec::with_capacity(1 + bosses.len());
    all_shapes.push(disc.clone());
    all_shapes.extend(bosses.iter().cloned());
    let batched = Fuse::batch(all_shapes);
    assert!(batched.is_done() && !batched.has_errors());
    let batched_vol = volume_properties(batched.shape(), false, false)
        .unwrap()
        .mass();
    assert!((batched_vol - expected_vol).abs() < 1e-4);

    // Compare against 12 sequential Fuses.
    let t_seq = Instant::now();
    let mut acc = disc;
    for boss in bosses {
        let f = Fuse::new(acc, boss);
        assert!(f.is_done() && !f.has_errors());
        acc = f.shape().clone();
    }
    let seq_ms = t_seq.elapsed().as_secs_f64() * 1e3;
    let seq_vol = volume_properties(&acc, false, false).unwrap().mass();
    assert!((seq_vol - expected_vol).abs() < 1e-4);

    let speedup = seq_ms / batch_ms.max(1e-6);
    println!(
        "12-boss disc Fuse: batch={batch_ms:.2}ms seq={seq_ms:.2}ms speedup={speedup:.2}x"
    );
    assert!(
        batch_ms < seq_ms,
        "expected Fuse::new_multi ({batch_ms:.2}ms) to be faster than sequential ({seq_ms:.2}ms)"
    );
}

#[test]
fn overlapping_multi_tools_cut_fuse_common() {
    // 1. Cut two overlapping cylinders from a box (figure-8 through-slot).
    let plate = mk_box(-20.0, -20.0, 0.0, 20.0, 20.0, 10.0);
    let c1 = mk_cyl(-3.0, 0.0, -2.0, 5.0, 14.0);
    let c2 = mk_cyl(3.0, 0.0, -2.0, 5.0, 14.0);
    let cut_batch = Cut::new_multi(vec![plate.clone()], vec![c1.clone(), c2.clone()]);
    assert!(cut_batch.is_done() && !cut_batch.has_errors());
    assert!(Analyzer::new(cut_batch.shape(), true).unwrap().is_valid_shape().unwrap());
    let vol_batch = volume_properties(cut_batch.shape(), false, false).unwrap().mass();

    let seq1 = Cut::new(plate.clone(), c1.clone());
    let seq2 = Cut::new(seq1.shape().clone(), c2.clone());
    let vol_seq = volume_properties(seq2.shape(), false, false).unwrap().mass();
    assert!(
        (vol_batch - vol_seq).abs() < 1e-5,
        "overlapping cut batch={vol_batch} seq={vol_seq}"
    );

    // 2. Fuse 8 overlapping ribs onto a block via Fuse::batch.
    let base = mk_box(-30.0, -30.0, 0.0, 30.0, 30.0, 5.0);
    let mut shapes = vec![base];
    for i in 0..4 {
        let x = -18.0 + (i as f64) * 12.0;
        shapes.push(mk_box(x - 1.5, -25.0, 3.0, x + 1.5, 25.0, 15.0));
    }
    for j in 0..4 {
        let y = -18.0 + (j as f64) * 12.0;
        shapes.push(mk_box(-25.0, y - 1.5, 3.0, 25.0, y + 1.5, 15.0));
    }
    let fused = Fuse::batch(shapes);
    assert!(fused.is_done() && !fused.has_errors());
    assert_eq!(count_shapes(fused.shape(), ShapeEnum::Solid), 1);
    assert!(Analyzer::new(fused.shape(), true).unwrap().is_valid_shape().unwrap());
    // Analytical volume: base 60*60*5 = 18000; grid above z=5 (height 10):
    // 4 x-ribs (50*3*10 = 1500 each -> 6000) + 4 y-ribs (6000) - 16 overlaps (3*3*10 = 90 each -> 1440) = 10560
    let expected_grid_vol = 18000.0 + 10560.0;
    let grid_vol = volume_properties(fused.shape(), false, false).unwrap().mass();
    assert!(
        (grid_vol - expected_grid_vol).abs() < 1e-4,
        "grid_vol={grid_vol} expected={expected_grid_vol}"
    );

    // 3. Common::new_multi: box ∩ (c1 ∪ c2) = figure-8 plug inside plate.
    let cm = Common::new_multi(vec![plate], vec![c1, c2]);
    assert!(cm.is_done() && !cm.has_errors());
    assert!(Analyzer::new(cm.shape(), true).unwrap().is_valid_shape().unwrap());
    let cm_vol = volume_properties(cm.shape(), false, false).unwrap().mass();
    let plate_vol = 40.0 * 40.0 * 10.0;
    assert!(
        ((vol_batch + cm_vol) - plate_vol).abs() < 1e-4,
        "cut+common={} plate={plate_vol}",
        vol_batch + cm_vol
    );

    // 4. Fuse::batch with single shape passthrough.
    let solo = mk_box(0.0, 0.0, 0.0, 5.0, 5.0, 5.0);
    let solo_faces = collect_faces(&solo);
    let fb1 = Fuse::batch(vec![solo]);
    assert!(fb1.is_done() && !fb1.has_errors());
    for f in &solo_faces {
        assert!(!fb1.is_deleted(f));
        assert!(fb1.modified(f).is_empty());
    }
}

#[test]
fn topological_history_box_cut_by_cylinder() {
    // Through-hole cut: cylinder protrudes past both top (z=10) and bottom (z=0) faces.
    let bx = mk_box(-10.0, -10.0, 0.0, 10.0, 10.0, 10.0);
    let cyl = mk_cyl(0.0, 0.0, -2.0, 3.0, 14.0);
    let box_faces = collect_faces(&bx);
    let cyl_faces = collect_faces(&cyl);
    assert_eq!(box_faces.len(), 6);
    assert_eq!(cyl_faces.len(), 3);

    let cut = Cut::new(bx.clone(), cyl.clone());
    assert!(cut.is_done() && !cut.has_errors());
    assert!(cut.has_modified());
    assert!(cut.has_deleted());

    let res_faces: HashSet<ShapeKey> = collect_faces(cut.shape())
        .into_iter()
        .map(ShapeKey)
        .collect();
    assert_eq!(res_faces.len(), 7);

    // Check box faces: top (z=10) & bottom (z=0) are modified (have holes); 4 side faces untouched.
    let mut n_box_modified = 0;
    let mut n_box_untouched = 0;
    for f in &box_faces {
        let (zmin, zmax) = face_z_bounds(f);
        let is_cap = (zmax - zmin).abs() < 1e-6;
        if is_cap {
            assert!(!cut.is_deleted(f), "top/bottom face must not be deleted");
            let mods = cut.modified(f);
            assert_eq!(mods.len(), 1, "top/bottom face should produce 1 modified face with hole");
            assert!(res_faces.contains(&ShapeKey(mods[0].clone())));
            assert!(!mods[0].is_same(f));
            // Section edges (hole rims) are generated on the top/bottom faces.
            assert!(!cut.generated(f).is_empty());
            n_box_modified += 1;
        } else {
            assert!(!cut.is_deleted(f), "side face must not be deleted");
            assert!(cut.modified(f).is_empty(), "untouched side face has empty modified()");
            assert!(
                res_faces.contains(&ShapeKey(f.clone())),
                "untouched side face must survive identically in result"
            );
            n_box_untouched += 1;
        }
    }
    assert_eq!(n_box_modified, 2);
    assert_eq!(n_box_untouched, 4);

    // Check cylinder faces: cylindrical wall is modified (trimmed to z=0..10),
    // top/bottom cap faces (at z=-2 and z=12) are deleted.
    let mut n_cyl_modified = 0;
    let mut n_cyl_deleted = 0;
    for f in &cyl_faces {
        let (zmin, zmax) = face_z_bounds(f);
        let is_cap = (zmax - zmin).abs() < 1e-6;
        if is_cap {
            assert!(cut.is_deleted(f), "external cylinder cap must be deleted");
            assert!(cut.modified(f).is_empty());
            n_cyl_deleted += 1;
        } else {
            assert!(!cut.is_deleted(f), "cylindrical bore wall must not be deleted");
            let mods = cut.modified(f);
            assert_eq!(mods.len(), 1, "cylinder wall should map to 1 bore face");
            assert!(res_faces.contains(&ShapeKey(mods[0].clone())));
            n_cyl_modified += 1;
        }
    }
    assert_eq!(n_cyl_modified, 1);
    assert_eq!(n_cyl_deleted, 2);

    // Also test deleted interior face: cut away the entire right half of a box with a larger box.
    let b_left = mk_box(0.0, 0.0, 0.0, 10.0, 10.0, 10.0);
    let b_cutter = mk_box(5.0, -5.0, -5.0, 15.0, 15.0, 15.0);
    let b_left_faces = collect_faces(&b_left);
    let half_cut = Cut::new(b_left, b_cutter);
    assert!(half_cut.is_done() && !half_cut.has_errors());
    let mut deleted_count = 0;
    let mut untouched_count = 0;
    let mut modified_count = 0;
    for f in &b_left_faces {
        if half_cut.is_deleted(f) {
            assert!(half_cut.modified(f).is_empty());
            deleted_count += 1;
        } else if !half_cut.modified(f).is_empty() {
            modified_count += 1;
        } else {
            untouched_count += 1;
        }
    }
    // Right face (x=10) deleted (1), left face (x=0) untouched (1), 4 side faces trimmed (4).
    assert_eq!(deleted_count, 1, "face inside cutter must be deleted");
    assert_eq!(untouched_count, 1, "far face must survive untouched");
    assert_eq!(modified_count, 4, "4 side faces must be trimmed/modified");
}

#[test]
fn plate_32_holes_16_bosses_benchmark() {
    // 200x200x10 plate with 16 fused cylindrical bosses (outer ring) and 32 cut through-holes
    // (inner grid / ring): tests high-face-count multi-boolean scaling (batched & sequential).
    let plate = mk_box(-100.0, -100.0, 0.0, 100.0, 100.0, 10.0);
    let n_bosses = 16usize;
    let boss_ring = 80.0_f64;
    let boss_r = 5.0_f64;
    let boss_h = 12.0_f64; // z = 8..20, overlaps plate by 2mm
    let bosses: Vec<Shape> = (0..n_bosses)
        .map(|i| {
            let ang = 2.0 * PI * (i as f64) / (n_bosses as f64);
            mk_cyl(
                boss_ring * ang.cos(),
                boss_ring * ang.sin(),
                8.0,
                boss_r,
                boss_h,
            )
        })
        .collect();

    let n_holes = 32usize;
    let hole_r = 3.0_f64;
    let holes: Vec<Shape> = (0..n_holes)
        .map(|i| {
            let row = i / 8;
            let col = i % 8;
            let x = -52.5 + (col as f64) * 15.0;
            let y = -22.5 + (row as f64) * 15.0;
            mk_cyl(x, y, -2.0, hole_r, 14.0)
        })
        .collect();

    let expected_vol = 200.0 * 200.0 * 10.0
        + (n_bosses as f64) * PI * boss_r * boss_r * 10.0
        - (n_holes as f64) * PI * hole_r * hole_r * 10.0;

    // 1. Batched: Fuse::new_multi + Cut::new_multi
    let t_batch = Instant::now();
    let fused = Fuse::new_multi(vec![plate.clone()], bosses.clone());
    assert!(fused.is_done() && !fused.has_errors(), "batch fuse failed");
    let cut = Cut::new_multi(vec![fused.shape().clone()], holes.clone());
    assert!(cut.is_done() && !cut.has_errors(), "batch cut failed");
    let batch_ms = t_batch.elapsed().as_secs_f64() * 1e3;

    let batch_vol = volume_properties(cut.shape(), false, false).unwrap().mass();
    assert!(
        (batch_vol - expected_vol).abs() < 1e-3,
        "batch_vol={batch_vol} expected={expected_vol}"
    );
    assert_eq!(count_shapes(cut.shape(), ShapeEnum::Solid), 1);

    // 2. Sequential: 16 Fuses then 32 Cuts (high-face-count sequential booleans)
    let t_seq = Instant::now();
    let mut acc = plate;
    for b in &bosses {
        let f = Fuse::new(acc, b.clone());
        assert!(f.is_done() && !f.has_errors(), "seq fuse failed");
        acc = f.shape().clone();
    }
    for h in &holes {
        let c = Cut::new(acc, h.clone());
        assert!(c.is_done() && !c.has_errors(), "seq cut failed");
        acc = c.shape().clone();
    }
    let seq_ms = t_seq.elapsed().as_secs_f64() * 1e3;
    let seq_vol = volume_properties(&acc, false, false).unwrap().mass();
    assert!(
        (seq_vol - expected_vol).abs() < 1e-3,
        "seq_vol={seq_vol} expected={expected_vol}"
    );

    println!(
        "32-hole + 16-boss plate: batch={batch_ms:.2}ms seq={seq_ms:.2}ms speedup={:.2}x",
        seq_ms / batch_ms.max(1e-6)
    );
}
