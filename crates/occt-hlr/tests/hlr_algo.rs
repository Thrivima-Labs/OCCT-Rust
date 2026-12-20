use occt_gp::{Ax1, Ax2, Dir, Pnt, Trsf, Vec3};
use occt_hlr::hlralgo::{
    decode_min_max, encode_min_max, enlarge_min_max, init_min_max, size_box, update_min_max,
    EdgeIterator, EdgeStatus, Interval, Intervals, MinMaxIndices, Projector,
};
use occt_testkit::{f, fa, golden, Agreement};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * ((self.next() >> 11) as f64 * (1.0 / 9007199254740992.0))
    }
}

#[test]
fn hlr_algo_differential() {
    let g = golden("hlr_algo");
    let cases = &g;

    let mut rng = Rng(0xCAFEBABE12340001);
    let mut pts = Vec::new();
    for _ in 0..6 {
        pts.push(Pnt::new(
            rng.uniform(-10.0, 10.0),
            rng.uniform(-10.0, 10.0),
            rng.uniform(-10.0, 10.0),
        ));
    }

    let front = Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, -1.0, 0.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    let top = Ax2::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap(), Dir::new(1.0, 0.0, 0.0).unwrap()).unwrap();
    let iso = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(1.0, 1.0, 1.0).unwrap());
    let obl = Ax2::from_pnt_dir(Pnt::new(1.5, -2.0, 0.5), Dir::new(1.3, -2.1, 0.7).unwrap());
    let mut tr = Trsf::new();
    tr.set_rotation(&Ax1::new(Pnt::new(1.0, 2.0, 3.0), Dir::new(0.3, -0.5, 0.8).unwrap()), 0.75);
    tr.set_translation_part(&Vec3::new(-4.0, 3.0, -2.0));

    let mut ag_proj = Agreement::default();
    let mut ag_mm = Agreement::default();
    let mut ag_intrv = Agreement::default();
    let mut ag_es = Agreement::default();

    for c in cases {
        match c["kind"].as_str().unwrap() {
            "projector" => {
                let name = c["name"].as_str().unwrap();
                let pr = match name {
                    "front" => Projector::from_ax2(&front),
                    "top" => Projector::from_ax2(&top),
                    "iso" => Projector::from_ax2(&iso),
                    "oblique" => Projector::from_ax2(&obl),
                    "iso_persp" => Projector::from_ax2_perspective(&iso, 50.0),
                    "trsf_ortho" => Projector::from_trsf(tr, false, 0.0),
                    "trsf_persp" => Projector::from_trsf(tr, true, 80.0),
                    other => panic!("unknown projector case {other}"),
                };
                assert_eq!(pr.perspective(), c["persp"].as_bool().unwrap());
                let (d1, d2, d3) = pr.directions();
                let ed1 = fa::<2>(&c["d1"]);
                let ed2 = fa::<2>(&c["d2"]);
                let ed3 = fa::<2>(&c["d3"]);
                ag_proj.check(|| name.to_string(), d1.x(), ed1[0]);
                ag_proj.check(|| name.to_string(), d1.y(), ed1[1]);
                ag_proj.check(|| name.to_string(), d2.x(), ed2[0]);
                ag_proj.check(|| name.to_string(), d2.y(), ed2[1]);
                ag_proj.check(|| name.to_string(), d3.x(), ed3[0]);
                ag_proj.check(|| name.to_string(), d3.y(), ed3[1]);

                for (i, cp) in c["pts"].as_array().unwrap().iter().enumerate() {
                    let p = pts[i];
                    let p2 = pr.project_2d(&p);
                    let (x, y, z) = pr.project_xyz(&p);
                    let v = Vec3::new(1.5, -0.7, 2.3);
                    let (p2d1, vd1) = pr.project_d1(&p, &v);
                    let ray = pr.shoot(p2.x(), p2.y());
                    let ep2 = fa::<2>(&cp["p2"]);
                    let exyz = fa::<3>(&cp["xyz"]);
                    let ed1p = fa::<2>(&cp["d1p"]);
                    let ed1v = fa::<2>(&cp["d1v"]);
                    let esl = fa::<3>(&cp["shoot_loc"]);
                    let esd = fa::<3>(&cp["shoot_dir"]);
                    ag_proj.check(|| name.to_string(), p2.x(), ep2[0]);
                    ag_proj.check(|| name.to_string(), p2.y(), ep2[1]);
                    ag_proj.check(|| name.to_string(), x, exyz[0]);
                    ag_proj.check(|| name.to_string(), y, exyz[1]);
                    ag_proj.check(|| name.to_string(), z, exyz[2]);
                    ag_proj.check(|| name.to_string(), p2d1.x(), ed1p[0]);
                    ag_proj.check(|| name.to_string(), p2d1.y(), ed1p[1]);
                    ag_proj.check(|| name.to_string(), vd1.x(), ed1v[0]);
                    ag_proj.check(|| name.to_string(), vd1.y(), ed1v[1]);
                    ag_proj.check(|| name.to_string(), ray.location().x(), esl[0]);
                    ag_proj.check(|| name.to_string(), ray.location().y(), esl[1]);
                    ag_proj.check(|| name.to_string(), ray.location().z(), esl[2]);
                    ag_proj.check(|| name.to_string(), ray.direction().x(), esd[0]);
                    ag_proj.check(|| name.to_string(), ray.direction().y(), esd[1]);
                    ag_proj.check(|| name.to_string(), ray.direction().z(), esd[2]);
                }
            }
            "minmax" => {
                let mut tot_min = [0.0; 16];
                let mut tot_max = [0.0; 16];
                init_min_max(1.0e50, &mut tot_min, &mut tot_max);
                let mut mrng = Rng(0x123456789ABCDEF0);
                for _ in 0..12 {
                    let x = mrng.uniform(-10.0, 10.0);
                    let y = mrng.uniform(-10.0, 10.0);
                    let z = mrng.uniform(-10.0, 10.0);
                    update_min_max(x, y, z, &mut tot_min, &mut tot_max);
                }
                enlarge_min_max(0.05, &mut tot_min, &mut tot_max);
                let emin = fa::<16>(&c["tot_min"]);
                let emax = fa::<16>(&c["tot_max"]);
                for i in 0..16 {
                    ag_mm.check(|| "tot_min".to_string(), tot_min[i], emin[i]);
                    ag_mm.check(|| "tot_max".to_string(), tot_max[i], emax[i]);
                }
                let mut i_min = MinMaxIndices::default();
                let mut i_max = MinMaxIndices::default();
                for i in 0..8 {
                    i_min.min[i] = (tot_min[i] * 100.0).floor() as i32;
                    i_min.max[i] = (tot_min[i + 8] * 100.0).floor() as i32;
                    i_max.min[i] = (tot_max[i] * 100.0).ceil() as i32;
                    i_max.max[i] = (tot_max[i + 8] * 100.0).ceil() as i32;
                }
                let mut enc = MinMaxIndices::default();
                let mut d_min = MinMaxIndices::default();
                let mut d_max = MinMaxIndices::default();
                encode_min_max(&i_min, &i_max, &mut enc);
                decode_min_max(&enc, &mut d_min, &mut d_max);
                let sz = size_box(&i_min, &i_max);
                ag_mm.check(|| "size".to_string(), sz, f(&c["size"]));
                let edmin = fa::<16>(&c["dec_min"]);
                let edmax = fa::<16>(&c["dec_max"]);
                for i in 0..8 {
                    ag_mm.check(|| "dmin".to_string(), d_min.min[i] as f64, edmin[i]);
                    ag_mm.check(|| "dmin".to_string(), d_min.max[i] as f64, edmin[i + 8]);
                    ag_mm.check(|| "dmax".to_string(), d_max.min[i] as f64, edmax[i]);
                    ag_mm.check(|| "dmax".to_string(), d_max.max[i] as f64, edmax[i + 8]);
                }
            }
            "intrv" => {
                let mut a = Intervals::from_interval(Interval::new(0.0, 10.0));
                a.subtract_interval(&Interval::new(2.0, 3.5));
                a.subtract_interval(&Interval::new(6.0, 8.0));
                a.intersect(&Intervals::from_interval(Interval::new(1.0, 9.0)));
                let expected = c["intervals"].as_array().unwrap();
                assert_eq!(a.nb_intervals(), expected.len());
                for (i, iv) in expected.iter().enumerate() {
                    let e = fa::<2>(iv);
                    let (s, _, t, _) = a.value(i + 1).bounds();
                    ag_intrv.check(|| "start".to_string(), s, e[0]);
                    ag_intrv.check(|| "end".to_string(), t, e[1]);
                }
            }
            "edge_status" => {
                let mut es = EdgeStatus::new(0.0, 1.0e-7, 1.0, 1.0e-7);
                es.hide(0.1, 1.0e-7, 0.3, 1.0e-7, false, false);
                es.hide(0.25, 1.0e-7, 0.5, 1.0e-7, false, false);
                es.hide(0.7, 1.0e-7, 0.9, 1.0e-7, false, false);
                assert_eq!(es.all_visible(), c["all_vis"].as_bool().unwrap());
                assert_eq!(es.all_hidden(), c["all_hid"].as_bool().unwrap());
                let mut it = EdgeIterator::new();
                let mut vis = Vec::new();
                it.init_visible(&es);
                while it.more_visible() {
                    let (p1, _, p2, _) = it.visible(&es);
                    vis.push(p1);
                    vis.push(p2);
                    it.next_visible();
                }
                let mut hid = Vec::new();
                it.init_hidden(&es);
                while it.more_hidden() {
                    let (p1, _, p2, _) = it.hidden();
                    hid.push(p1);
                    hid.push(p2);
                    it.next_hidden(&es);
                }
                let evis = occt_testkit::fs(&c["vis"]);
                let ehid = occt_testkit::fs(&c["hid"]);
                assert_eq!(vis.len(), evis.len());
                assert_eq!(hid.len(), ehid.len());
                ag_es.check_all("vis", &vis, &evis);
                ag_es.check_all("hid", &hid, &ehid);
            }
            other => panic!("unknown kind {other}"),
        }
    }

    ag_mm.assert_within("hlr_algo/minmax", 0);
    ag_intrv.assert_within("hlr_algo/intrv", 0);
    ag_es.assert_within("hlr_algo/edge_status", 0);
    ag_proj.assert_within("hlr_algo/projector", 4);
}
