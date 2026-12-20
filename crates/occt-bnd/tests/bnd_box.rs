//! Bnd_Box / Bnd_Box2d against goldens/bnd_box.json (oracle/bnd_box.cpp).
mod common;
use common::*;
use occt_gp::{Ax1, Lin, Lin2d, Pln};

#[test]
fn bnd_box() {
    run("bnd_box", 0, |op, rd| {
        let mut v = Vec::new();
        match op {
            "state" => {
                let b = rd.box3();
                let t = rd.n();
                raw3(&mut v, &b);
                v.extend_from_slice(&[b.get_x_min(), b.get_x_max(), b.get_y_min(), b.get_y_max(), b.get_z_min(), b.get_z_max()]);
                for x in [b.is_void(), b.is_whole(), b.is_open(), b.is_x_thin(t), b.is_y_thin(t), b.is_z_thin(t), b.is_thin(t), b.has_finite_part()] {
                    v.push(bf(x));
                }
                v.push(b.square_extent());
                match b.center() {
                    Some(c) => v.extend_from_slice(&[c.x(), c.y(), c.z()]),
                    None => v.extend_from_slice(&[f64::NAN; 3]),
                }
                raw3(&mut v, &b.finite_part());
            }
            "get" => {
                let b = rd.box3();
                let (x0, y0, z0, x1, y1, z1) = b.get().map_err(|_| ())?;
                let c0 = b.corner_min().map_err(|_| ())?;
                let c1 = b.corner_max().map_err(|_| ())?;
                v.extend_from_slice(&[x0, y0, z0, x1, y1, z1, c0.x(), c0.y(), c0.z(), c1.x(), c1.y(), c1.z()]);
            }
            "transformed" => {
                let b = rd.box3();
                let t = rd.trsf();
                raw3(&mut v, &b.transformed(&t));
            }
            "add_box" => {
                let mut a = rd.box3();
                let b = rd.box3();
                a.add(&b);
                raw3(&mut v, &a);
            }
            "is_out_box" => {
                let a = rd.box3();
                let b = rd.box3();
                v.extend_from_slice(&[bf(a.is_out(&b)), bf(b.is_out(&a)), a.distance(&b)]);
            }
            "is_out_box_trsf" => {
                let a = rd.box3();
                let b = rd.box3();
                let t = rd.trsf();
                let t2 = rd.trsf();
                v.extend_from_slice(&[bf(a.is_out_trsf(&b, &t)), bf(a.is_out_trsf2(&t, &b, &t2))]);
            }
            "is_out_pnt" => {
                let a = rd.box3();
                v.push(bf(a.is_out_pnt(&rd.pnt())));
            }
            "is_out_lin" => {
                let a = rd.box3();
                let p = rd.pnt();
                let d = rd.dir();
                v.push(bf(a.is_out_lin(&Lin::new(Ax1::new(p, d)))));
            }
            "is_out_pln" => {
                let a = rd.box3();
                let p = rd.pnt();
                let d = rd.dir();
                v.push(bf(a.is_out_pln(&Pln::from_pnt_dir(p, d))));
            }
            "is_out_seg_dir" => {
                let a = rd.box3();
                let p = rd.pnt();
                let p2 = rd.pnt();
                let d = rd.dir();
                v.push(bf(a.is_out_segment_dir(&p, &p2, &d)));
            }
            "state2" => {
                let b = rd.box2();
                raw2(&mut v, &b);
                v.extend_from_slice(&[b.get_x_min(), b.get_x_max(), b.get_y_min(), b.get_y_max()]);
                v.push(bf(b.is_void()));
                v.push(bf(b.is_whole()));
                v.push(b.square_extent());
                match b.center() {
                    Some(c) => v.extend_from_slice(&[c.x(), c.y()]),
                    None => v.extend_from_slice(&[f64::NAN; 2]),
                }
            }
            "get2" => {
                let (x0, y0, x1, y1) = rd.box2().get().map_err(|_| ())?;
                v.extend_from_slice(&[x0, y0, x1, y1]);
            }
            "transformed2" => {
                let b = rd.box2();
                let t = rd.trsf2();
                raw2(&mut v, &b.transformed(&t));
            }
            "add_box2" => {
                let mut a = rd.box2();
                let b = rd.box2();
                a.add(&b);
                raw2(&mut v, &a);
            }
            "is_out_box2" => {
                let a = rd.box2();
                let b = rd.box2();
                v.extend_from_slice(&[bf(a.is_out(&b)), bf(b.is_out(&a)), a.distance(&b)]);
            }
            "is_out_box2_trsf" => {
                let a = rd.box2();
                let b = rd.box2();
                let t = rd.trsf2();
                let t2 = rd.trsf2();
                v.extend_from_slice(&[bf(a.is_out_trsf(&b, &t)), bf(a.is_out_trsf2(&t, &b, &t2))]);
            }
            "is_out2" => {
                let a = rd.box2();
                let p = rd.pnt2();
                let p2 = rd.pnt2();
                let d = rd.dir2();
                v.extend_from_slice(&[bf(a.is_out_pnt(&p)), bf(a.is_out_lin(&Lin2d::new(p, d))), bf(a.is_out_segment(&p, &p2))]);
            }
            o => panic!("unknown op {o}"),
        }
        Ok(v)
    });
}
