//! BndLib::Add on gp curves and surfaces against goldens/bnd_lib.json (oracle/bnd_lib.cpp).
mod common;
use common::*;
use occt_bnd::bndlib as bl;
use occt_gp::{Ax1, Ax2, Ax22d, Ax3, Circ, Circ2d, Cone, Cylinder, Elips, Elips2d, Hypr, Hypr2d, Lin, Lin2d, Parab, Parab2d, Sphere, Torus};

fn ax2(rd: &mut Rd) -> Ax2 {
    let p = rd.pnt();
    let n = rd.dir();
    let x = rd.dir();
    Ax2::new(p, n, x).unwrap()
}
fn ax3(rd: &mut Rd) -> Ax3 {
    let p = rd.pnt();
    let n = rd.dir();
    let x = rd.dir();
    let mut a = Ax3::new(p, n, x).unwrap();
    if rd.n() != 0.0 {
        a.y_reverse();
    }
    a
}
fn ax22(rd: &mut Rd) -> Ax22d {
    let p = rd.pnt2();
    let d = rd.dir2();
    Ax22d::from_pnt_dir(p, d, rd.n() != 0.0)
}
fn ok<T, E>(r: std::result::Result<T, E>) -> Result<T, ()> {
    r.map_err(|_| ())
}

#[test]
fn bnd_lib() {
    run("bnd_lib", 0, |op, rd| {
        let mut v = Vec::new();
        match op {
            "lin" => {
                let mut b = rd.box3();
                let l = Lin::new(Ax1::new(rd.pnt(), rd.dir()));
                let (p1, p2, t) = (rd.n(), rd.n(), rd.n());
                ok(bl::add_lin(&l, p1, p2, t, &mut b))?;
                raw3(&mut v, &b);
            }
            "lin2d" => {
                let mut b = rd.box2();
                let p = rd.pnt2();
                let l = Lin2d::new(p, rd.dir2());
                let (p1, p2, t) = (rd.n(), rd.n(), rd.n());
                ok(bl::add_lin2d(&l, p1, p2, t, &mut b))?;
                raw2(&mut v, &b);
            }
            "circ" | "elips" => {
                let mut b = rd.box3();
                let a = ax2(rd);
                let (r1, r2, u1, u2, t, full) = (rd.n(), rd.n(), rd.n(), rd.n(), rd.n(), rd.n() != 0.0);
                if op == "circ" {
                    let c = ok(Circ::new(a, r1))?;
                    ok(if full { bl::add_circ(&c, t, &mut b) } else { bl::add_circ_range(&c, u1, u2, t, &mut b) })?;
                } else {
                    let c = ok(Elips::new(a, r1, r2))?;
                    ok(if full { bl::add_elips(&c, t, &mut b) } else { bl::add_elips_range(&c, u1, u2, t, &mut b) })?;
                }
                raw3(&mut v, &b);
            }
            "circ2d" | "elips2d" => {
                let mut b = rd.box2();
                let a = ax22(rd);
                let (r1, r2, u1, u2, t, full) = (rd.n(), rd.n(), rd.n(), rd.n(), rd.n(), rd.n() != 0.0);
                if op == "circ2d" {
                    let c = ok(Circ2d::from_ax22d(&a, r1))?;
                    if full { bl::add_circ2d(&c, t, &mut b) } else { bl::add_circ2d_range(&c, u1, u2, t, &mut b) }
                } else {
                    let c = ok(Elips2d::from_ax22d(&a, r1, r2))?;
                    if full { bl::add_elips2d(&c, t, &mut b) } else { bl::add_elips2d_range(&c, u1, u2, t, &mut b) }
                }
                raw2(&mut v, &b);
            }
            "parab" | "hypr" => {
                let mut b = rd.box3();
                let a = ax2(rd);
                let (f, r2, p1, p2, t) = (rd.n(), rd.n(), rd.n(), rd.n(), rd.n());
                if op == "parab" {
                    ok(bl::add_parab(&ok(Parab::new(a, f))?, p1, p2, t, &mut b))?;
                } else {
                    ok(bl::add_hypr(&ok(Hypr::new(a, f, r2))?, p1, p2, t, &mut b))?;
                }
                raw3(&mut v, &b);
            }
            "parab2d" | "hypr2d" => {
                let mut b = rd.box2();
                let a = ax22(rd);
                let (f, r2, p1, p2, t) = (rd.n(), rd.n(), rd.n(), rd.n(), rd.n());
                if op == "parab2d" {
                    ok(bl::add_parab2d(&ok(Parab2d::from_ax22d(&a, f))?, p1, p2, t, &mut b))?;
                } else {
                    ok(bl::add_hypr2d(&ok(Hypr2d::from_ax22d(&a, f, r2))?, p1, p2, t, &mut b))?;
                }
                raw2(&mut v, &b);
            }
            "cylinder" | "cone" => {
                let mut b = rd.box3();
                let a = ax3(rd);
                let (r, ang, u1, u2, v1, v2, t, vonly) = (rd.n(), rd.n(), rd.n(), rd.n(), rd.n(), rd.n(), rd.n(), rd.n() != 0.0);
                if op == "cylinder" {
                    let s = ok(Cylinder::new(a, r))?;
                    ok(if vonly { bl::add_cylinder_v(&s, v1, v2, t, &mut b) } else { bl::add_cylinder(&s, u1, u2, v1, v2, t, &mut b) })?;
                } else {
                    let s = ok(Cone::new(a, ang, r))?;
                    ok(if vonly { bl::add_cone_v(&s, v1, v2, t, &mut b) } else { bl::add_cone(&s, u1, u2, v1, v2, t, &mut b) })?;
                }
                raw3(&mut v, &b);
            }
            "sphere" | "torus" => {
                let mut b = rd.box3();
                let a = ax3(rd);
                let (r, ri, u1, u2, v1, v2, t, full) = (rd.n(), rd.n(), rd.n(), rd.n(), rd.n(), rd.n(), rd.n(), rd.n() != 0.0);
                if op == "sphere" {
                    let s = ok(Sphere::new(a, r))?;
                    if full {
                        bl::add_sphere(&s, t, &mut b)
                    } else {
                        ok(bl::add_sphere_range(&s, u1, u2, v1, v2, t, &mut b))?
                    }
                } else {
                    let s = ok(Torus::new(a, r, ri))?;
                    if full {
                        bl::add_torus(&s, t, &mut b)
                    } else {
                        ok(bl::add_torus_range(&s, u1, u2, v1, v2, t, &mut b))?
                    }
                }
                raw3(&mut v, &b);
            }
            o => panic!("{o}"),
        }
        Ok(v)
    });
}
