use occt_brepbuilder::make_face::{plane, MakeFace};
use occt_brepbuilder::make_polygon::MakePolygon;
use occt_brepbuilder2::modifier::api::Transform as BRepTransform;
use occt_gp::{Ax2, Ax3, Dir, Pln, Pnt, Trsf, Vec3};
use occt_hlr::hlralgo::Projector;
use occt_hlr::hlrbrep::{HlrAlgo, HlrToShape};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_testkit::golden;
use occt_topo::topods::{Builder, Shape};

fn make_prism() -> Shape {
    let mut poly = MakePolygon::new();
    poly.add_point(&Pnt::new(0.0, 0.0, 0.0)).unwrap();
    poly.add_point(&Pnt::new(10.0, 0.0, 0.0)).unwrap();
    poly.add_point(&Pnt::new(10.0, 4.0, 0.0)).unwrap();
    poly.add_point(&Pnt::new(4.0, 4.0, 0.0)).unwrap();
    poly.add_point(&Pnt::new(4.0, 9.0, 0.0)).unwrap();
    poly.add_point(&Pnt::new(0.0, 9.0, 0.0)).unwrap();
    poly.close().unwrap();
    let pln = plane(&Pln::new(Ax3::default()));
    let mf = MakeFace::surface_wire(&pln, poly.wire().unwrap(), true).unwrap();
    let face = mf.face_result().unwrap().as_shape().clone();
    MakePrism::new(&face, &Vec3::new(0.0, 0.0, 12.0), false, true).unwrap().prism.shape().unwrap()
}

fn make_compound() -> Shape {
    let b = Builder;
    let comp = b.make_compound();
    let cs = comp.as_shape().clone();
    let box1 = MakeBox::new(10.0, 8.0, 6.0).solid().unwrap().as_shape().clone();
    b.add(&cs, &box1).unwrap();
    let mut t1 = Trsf::new();
    t1.set_translation_part(&Vec3::new(14.0, 2.0, 0.0));
    let cyl = MakeOneAxis::cylinder(3.0, 12.0).solid().unwrap().as_shape().clone();
    let tr_cyl = BRepTransform::new(&cyl, &t1, true).unwrap();
    let cyl_t = tr_cyl.shape().unwrap();
    b.add(&cs, cyl_t).unwrap();
    let mut t2 = Trsf::new();
    t2.set_translation_part(&Vec3::new(-6.0, 10.0, 3.0));
    let box2 = MakeBox::new(5.0, 5.0, 8.0).solid().unwrap().as_shape().clone();
    let tr_box2 = BRepTransform::new(&box2, &t2, true).unwrap();
    let box2_t = tr_box2.shape().unwrap();
    b.add(&cs, box2_t).unwrap();
    cs
}

fn pt_to_seg_dist(px: f64, py: f64, s: &[f64; 4]) -> f64 {
    let dx = s[2] - s[0];
    let dy = s[3] - s[1];
    let l2 = dx * dx + dy * dy;
    if l2 <= 1e-30 {
        return ((px - s[0]).powi(2) + (py - s[1]).powi(2)).sqrt();
    }
    let t = (((px - s[0]) * dx + (py - s[1]) * dy) / l2).clamp(0.0, 1.0);
    let qx = s[0] + t * dx;
    let qy = s[1] + t * dy;
    ((px - qx).powi(2) + (py - qy).powi(2)).sqrt()
}

fn seg_hausdorff(got: &[[f64; 4]], exp: &[[f64; 4]]) -> f64 {
    if got.is_empty() && exp.is_empty() {
        return 0.0;
    }
    if got.is_empty() || exp.is_empty() {
        return f64::INFINITY;
    }
    let mut max_d = 0.0_f64;
    for a in got {
        for k in 0..=4 {
            let t = k as f64 * 0.25;
            let (px, py) = (a[0] + (a[2] - a[0]) * t, a[1] + (a[3] - a[1]) * t);
            let m = exp.iter().map(|b| pt_to_seg_dist(px, py, b)).fold(f64::INFINITY, f64::min);
            if m > max_d { max_d = m; }
        }
    }
    for b in exp {
        for k in 0..=4 {
            let t = k as f64 * 0.25;
            let (px, py) = (b[0] + (b[2] - b[0]) * t, b[1] + (b[3] - b[1]) * t);
            let m = got.iter().map(|a| pt_to_seg_dist(px, py, a)).fold(f64::INFINITY, f64::min);
            if m > max_d { max_d = m; }
        }
    }
    max_d
}

fn make_proj(view: &str) -> Projector {
    match view {
        "front" => Projector::from_ax2(&Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap()),
        "top" => Projector::from_ax2(&Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap()),
        "iso" => Projector::from_ax2(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 1.0, 1.0).unwrap())),
        "oblique" => Projector::from_ax2(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.3, -2.1, 0.7).unwrap())),
        "persp_iso" => Projector::from_ax2_perspective(&Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 1.0, 1.0).unwrap()), 100.0),
        other => panic!("unknown view {other}"),
    }
}

#[test]
fn hlr_exact_differential() {
    let g = golden("hlr_exact");
    let cases = &g;

    let shapes = [
        ("box", MakeBox::new(10.0, 20.0, 30.0).solid().unwrap().as_shape().clone()),
        ("cylinder", MakeOneAxis::cylinder(5.0, 15.0).solid().unwrap().as_shape().clone()),
        ("cone", MakeOneAxis::cone(6.0, 2.0, 12.0).unwrap().solid().unwrap().as_shape().clone()),
        ("sphere", MakeOneAxis::sphere(8.0).solid().unwrap().as_shape().clone()),
        ("torus", MakeOneAxis::torus(10.0, 3.0).solid().unwrap().as_shape().clone()),
        ("prism", make_prism()),
        ("compound", make_compound()),
    ];

    for c in cases {
        let sname = c["shape"].as_str().unwrap();
        let vname = c["view"].as_str().unwrap();
        let shape = &shapes.iter().find(|(n, _)| *n == sname).unwrap().1;

        let mut algo = HlrAlgo::new();
        algo.add(shape.clone(), 1);
        algo.set_projector(make_proj(vname));
        algo.update().unwrap();
        algo.hide();

        let h2s = HlrToShape::new(&algo);
        let buckets = [
            ("v", h2s.v_compound()),
            ("h", h2s.h_compound()),
            ("rg1_v", h2s.rg1_line_v_compound()),
            ("rg1_h", h2s.rg1_line_h_compound()),
            ("rgn_v", h2s.rgn_line_v_compound()),
            ("rgn_h", h2s.rgn_line_h_compound()),
            ("out_v", h2s.out_line_v_compound()),
            ("out_h", h2s.out_line_h_compound()),
            ("iso_v", h2s.iso_line_v_compound()),
            ("iso_h", h2s.iso_line_h_compound()),
        ];

        let got_summary: Vec<(&str, usize)> = buckets.iter().map(|(n, e)| (*n, e.len())).filter(|x| x.1 > 0).collect();
        let exp_summary: Vec<(&str, u64)> = buckets
            .iter()
            .map(|(n, _)| (*n, c["counts"][*n].as_u64().unwrap()))
            .filter(|x| x.1 > 0)
            .collect();
        let mut hd_v = f64::NAN;
        let mut hd_h = f64::NAN;
        for (bn, be) in &buckets {
            if *bn == "v" || *bn == "h" {
                let got_segs: Vec<[f64; 4]> = be
                    .iter()
                    .map(|e| [e.p_start.x(), e.p_start.y(), e.p_end.x(), e.p_end.y()])
                    .collect();
                let exp_segs: Vec<[f64; 4]> = c["buckets"][*bn]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|je| {
                        let p1 = occt_testkit::fa::<2>(&je["p1"]);
                        let p2 = occt_testkit::fa::<2>(&je["p2"]);
                        [p1[0], p1[1], p2[0], p2[1]]
                    })
                    .collect();
                let hd = seg_hausdorff(&got_segs, &exp_segs);
                if *bn == "v" { hd_v = hd; } else { hd_h = hd; }
            }
        }
        println!(
            "exact {:8} {:9}: hd_v={:.3e} hd_h={:.3e} got={:?} exp={:?}",
            sname, vname, hd_v, hd_h, got_summary, exp_summary
        );
        if sname == "box" {
            assert!(hd_v < 1e-12 && hd_h < 1e-12, "box {vname} Hausdorff too large: v={hd_v} h={hd_h}");
        }
    }
}
