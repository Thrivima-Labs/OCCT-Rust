//! ElCLib against OCCT 8.0.2 goldens (oracle/gp_elclib.cpp).

mod common;
use common::{run, In, R, UNKNOWN};
use common::{Out, Put};
use occt_gp::elclib as el;
use occt_gp::{
    Ax22d, Ax2d, Circ, Circ2d, Dir2d, Elips, Elips2d, Hypr, Hypr2d, Lin, Lin2d, Parab, Parab2d,
    Pnt2d, Vec2d, XY,
};

impl Put for XY {
    fn put(&self, o: &mut Out) {
        o.0.extend([self.x, self.y]);
    }
}
impl Put for Pnt2d {
    fn put(&self, o: &mut Out) {
        self.0.put(o)
    }
}
impl Put for Vec2d {
    fn put(&self, o: &mut Out) {
        self.0.put(o)
    }
}
impl Put for Dir2d {
    fn put(&self, o: &mut Out) {
        self.xy().put(o)
    }
}

/// 2D readers (layouts of oracle/gp2d.cpp).
fn pnt2d(i: &mut In) -> Pnt2d {
    Pnt2d::new(i.f(), i.f())
}
fn dir2d(i: &mut In) -> Dir2d {
    Dir2d::from_xy_unchecked(XY::new(i.f(), i.f()))
}
fn ax2d(i: &mut In) -> Ax2d {
    let p = pnt2d(i);
    Ax2d::new(p, dir2d(i))
}
fn ax22d(i: &mut In) -> Ax22d {
    let (p, x, y) = (pnt2d(i), dir2d(i), dir2d(i));
    Ax22d::from_parts_unchecked(p, x, y)
}

fn eval(op: &str, i: &mut In) -> R {
    match op {
        "in_period" => {
            let (u, f, l) = (i.f(), i.f(), i.f());
            out!(el::in_period(u, f, l))
        }
        "adjust_periodic" => {
            let (f, l, p, u1, u2) = (i.f(), i.f(), i.f(), i.f(), i.f());
            let (a, b) = el::adjust_periodic(f, l, p, u1, u2);
            out!(a, b)
        }
        "line_value" => {
            let (u, a) = (i.f(), i.ax1());
            out!(el::line_value(u, &a))
        }
        "line_d1" => {
            let (u, a) = (i.f(), i.ax1());
            let (p, v) = el::line_d1(u, &a);
            out!(p, v)
        }
        "line_dn" => {
            let (u, a, n) = (i.f(), i.ax1(), i.int());
            out!(el::line_dn(u, &a, n))
        }
        "line_parameter" => {
            let (a, p) = (i.ax1(), i.pnt());
            out!(el::line_parameter(&a, &p))
        }
        "circle_value" | "circle_d1" | "circle_d2" | "circle_d3" => {
            let (u, a, r) = (i.f(), i.ax2(), i.f());
            match op {
                "circle_value" => out!(el::circle_value(u, &a, r)),
                "circle_d1" => {
                    let (p, v) = el::circle_d1(u, &a, r);
                    out!(p, v)
                }
                "circle_d2" => {
                    let (p, v, v2) = el::circle_d2(u, &a, r);
                    out!(p, v, v2)
                }
                _ => {
                    let (p, v, v2, v3) = el::circle_d3(u, &a, r);
                    out!(p, v, v2, v3)
                }
            }
        }
        "circle_dn" => {
            let (u, a, r, n) = (i.f(), i.ax2(), i.f(), i.int());
            out!(el::circle_dn(u, &a, r, n))
        }
        "circle_parameter" => {
            let (a, p) = (i.ax2(), i.pnt());
            out!(el::circle_parameter(&a, &p))
        }
        "ellipse_value" | "ellipse_d1" | "ellipse_d2" | "ellipse_d3" | "hyperbola_value"
        | "hyperbola_d1" | "hyperbola_d2" | "hyperbola_d3" => {
            let (u, a, r1, r2) = (i.f(), i.ax2(), i.f(), i.f());
            match op {
                "ellipse_value" => out!(el::ellipse_value(u, &a, r1, r2)),
                "hyperbola_value" => out!(el::hyperbola_value(u, &a, r1, r2)),
                "ellipse_d1" | "hyperbola_d1" => {
                    let f = if op == "ellipse_d1" {
                        el::ellipse_d1
                    } else {
                        el::hyperbola_d1
                    };
                    let (p, v) = f(u, &a, r1, r2);
                    out!(p, v)
                }
                "ellipse_d2" | "hyperbola_d2" => {
                    let f = if op == "ellipse_d2" {
                        el::ellipse_d2
                    } else {
                        el::hyperbola_d2
                    };
                    let (p, v, v2) = f(u, &a, r1, r2);
                    out!(p, v, v2)
                }
                _ => {
                    let f = if op == "ellipse_d3" {
                        el::ellipse_d3
                    } else {
                        el::hyperbola_d3
                    };
                    let (p, v, v2, v3) = f(u, &a, r1, r2);
                    out!(p, v, v2, v3)
                }
            }
        }
        "ellipse_dn" | "hyperbola_dn" => {
            let (u, a, r1, r2, n) = (i.f(), i.ax2(), i.f(), i.f(), i.int());
            let f = if op == "ellipse_dn" {
                el::ellipse_dn
            } else {
                el::hyperbola_dn
            };
            out!(f(u, &a, r1, r2, n))
        }
        "ellipse_parameter" | "hyperbola_parameter" => {
            let (a, r1, r2, p) = (i.ax2(), i.f(), i.f(), i.pnt());
            let f = if op == "ellipse_parameter" {
                el::ellipse_parameter
            } else {
                el::hyperbola_parameter
            };
            out!(f(&a, r1, r2, &p))
        }
        "parabola_value" | "parabola_d1" | "parabola_d2" => {
            let (u, a, fo) = (i.f(), i.ax2(), i.f());
            match op {
                "parabola_value" => out!(el::parabola_value(u, &a, fo)),
                "parabola_d1" => {
                    let (p, v) = el::parabola_d1(u, &a, fo);
                    out!(p, v)
                }
                _ => {
                    let (p, v, v2) = el::parabola_d2(u, &a, fo);
                    out!(p, v, v2)
                }
            }
        }
        "parabola_dn" => {
            let (u, a, fo, n) = (i.f(), i.ax2(), i.f(), i.int());
            out!(el::parabola_dn(u, &a, fo, n))
        }
        "parabola_parameter" => {
            let (a, p) = (i.ax2(), i.pnt());
            out!(el::parabola_parameter(&a, &p))
        }
        "lin_all" => {
            let (u, l, p) = (i.f(), Lin::new(i.ax1()), i.pnt());
            let (p1, v1) = el::d1_lin(u, &l);
            out!(
                el::value_lin(u, &l),
                p1,
                v1,
                el::dn_lin(u, &l, 1),
                el::dn_lin(u, &l, 2),
                el::parameter_lin(&l, &p)
            )
        }
        "circ_all" => {
            let (u, a, r) = (i.f(), i.ax2(), i.f());
            let c = Circ::new(a, r)?;
            let p = i.pnt();
            let (p1, a1) = el::d1_circ(u, &c);
            let (p2, b1, b2) = el::d2_circ(u, &c);
            let (p3, c1, c2, c3) = el::d3_circ(u, &c);
            let (n1, n4, t) = (
                el::dn_circ(u, &c, 1),
                el::dn_circ(u, &c, 4),
                el::parameter_circ(&c, &p),
            );
            out!(
                el::value_circ(u, &c),
                p1,
                a1,
                p2,
                b1,
                b2,
                p3,
                c1,
                c2,
                c3,
                n1,
                n4,
                t
            )
        }
        "elips_all" | "hypr_all" => {
            let (u, a, r1, r2) = (i.f(), i.ax2(), i.f(), i.f());
            if op == "elips_all" {
                let e = Elips::new(a, r1, r2)?;
                let p = i.pnt();
                let (p1, a1) = el::d1_elips(u, &e);
                let (p2, b1, b2) = el::d2_elips(u, &e);
                let (p3, c1, c2, c3) = el::d3_elips(u, &e);
                let (n1, n2, t) = (
                    el::dn_elips(u, &e, 2),
                    el::dn_elips(u, &e, 7),
                    el::parameter_elips(&e, &p),
                );
                out!(
                    el::value_elips(u, &e),
                    p1,
                    a1,
                    p2,
                    b1,
                    b2,
                    p3,
                    c1,
                    c2,
                    c3,
                    n1,
                    n2,
                    t
                )
            } else {
                let h = Hypr::new(a, r1, r2)?;
                let p = i.pnt();
                let (p1, a1) = el::d1_hypr(u, &h);
                let (p2, b1, b2) = el::d2_hypr(u, &h);
                let (p3, c1, c2, c3) = el::d3_hypr(u, &h);
                let (n1, n2, t) = (
                    el::dn_hypr(u, &h, 3),
                    el::dn_hypr(u, &h, 4),
                    el::parameter_hypr(&h, &p),
                );
                out!(
                    el::value_hypr(u, &h),
                    p1,
                    a1,
                    p2,
                    b1,
                    b2,
                    p3,
                    c1,
                    c2,
                    c3,
                    n1,
                    n2,
                    t
                )
            }
        }
        "parab_all" => {
            let (u, a, f) = (i.f(), i.ax2(), i.f());
            let q = Parab::new(a, f)?;
            let p = i.pnt();
            let (p1, a1) = el::d1_parab(u, &q);
            let (p2, b1, b2) = el::d2_parab(u, &q);
            let (n1, n2, t) = (
                el::dn_parab(u, &q, 1),
                el::dn_parab(u, &q, 2),
                el::parameter_parab(&q, &p),
            );
            out!(el::value_parab(u, &q), p1, a1, p2, b1, b2, n1, n2, t)
        }
        // ---------------------------------------------------------------- 2D
        "line_value_2d" | "line_d1_2d" => {
            let (u, a) = (i.f(), ax2d(i));
            if op == "line_value_2d" {
                out!(el::line_value_2d(u, &a))
            } else {
                let (p, v) = el::line_d1_2d(u, &a);
                out!(p, v)
            }
        }
        "line_dn_2d" => {
            let (u, a, n) = (i.f(), ax2d(i), i.int());
            out!(el::line_dn_2d(u, &a, n))
        }
        "line_parameter_2d" => {
            let (a, p) = (ax2d(i), pnt2d(i));
            out!(el::line_parameter_2d(&a, &p))
        }
        "circle_value_2d" | "circle_d1_2d" | "circle_d2_2d" | "circle_d3_2d" => {
            let (u, a, r) = (i.f(), ax22d(i), i.f());
            match op {
                "circle_value_2d" => out!(el::circle_value_2d(u, &a, r)),
                "circle_d1_2d" => {
                    let (p, v) = el::circle_d1_2d(u, &a, r);
                    out!(p, v)
                }
                "circle_d2_2d" => {
                    let (p, v, v2) = el::circle_d2_2d(u, &a, r);
                    out!(p, v, v2)
                }
                _ => {
                    let (p, v, v2, v3) = el::circle_d3_2d(u, &a, r);
                    out!(p, v, v2, v3)
                }
            }
        }
        "circle_dn_2d" => {
            let (u, a, r, n) = (i.f(), ax22d(i), i.f(), i.int());
            out!(el::circle_dn_2d(u, &a, r, n))
        }
        "circle_parameter_2d" => {
            let (a, p) = (ax22d(i), pnt2d(i));
            out!(el::circle_parameter_2d(&a, &p))
        }
        "ellipse_value_2d" | "ellipse_d1_2d" | "ellipse_d2_2d" | "ellipse_d3_2d"
        | "hyperbola_value_2d" | "hyperbola_d1_2d" | "hyperbola_d2_2d" | "hyperbola_d3_2d" => {
            let (u, a, r1, r2) = (i.f(), ax22d(i), i.f(), i.f());
            let ell = op.starts_with("ellipse");
            match &op[op.find('_').unwrap() + 1..] {
                "value_2d" => out!(if ell {
                    el::ellipse_value_2d(u, &a, r1, r2)
                } else {
                    el::hyperbola_value_2d(u, &a, r1, r2)
                }),
                "d1_2d" => {
                    let f = if ell {
                        el::ellipse_d1_2d
                    } else {
                        el::hyperbola_d1_2d
                    };
                    let (p, v) = f(u, &a, r1, r2);
                    out!(p, v)
                }
                "d2_2d" => {
                    let f = if ell {
                        el::ellipse_d2_2d
                    } else {
                        el::hyperbola_d2_2d
                    };
                    let (p, v, v2) = f(u, &a, r1, r2);
                    out!(p, v, v2)
                }
                _ => {
                    let f = if ell {
                        el::ellipse_d3_2d
                    } else {
                        el::hyperbola_d3_2d
                    };
                    let (p, v, v2, v3) = f(u, &a, r1, r2);
                    out!(p, v, v2, v3)
                }
            }
        }
        "ellipse_dn_2d" | "hyperbola_dn_2d" => {
            let (u, a, r1, r2, n) = (i.f(), ax22d(i), i.f(), i.f(), i.int());
            let f = if op == "ellipse_dn_2d" {
                el::ellipse_dn_2d
            } else {
                el::hyperbola_dn_2d
            };
            out!(f(u, &a, r1, r2, n))
        }
        "ellipse_parameter_2d" => {
            let (a, r1, r2, p) = (ax22d(i), i.f(), i.f(), pnt2d(i));
            out!(el::ellipse_parameter_2d(&a, r1, r2, &p)?)
        }
        "hyperbola_parameter_2d" => {
            let (a, r1, r2, p) = (ax22d(i), i.f(), i.f(), pnt2d(i));
            out!(el::hyperbola_parameter_2d(&a, r1, r2, &p))
        }
        "parabola_value_2d" | "parabola_d1_2d" | "parabola_d2_2d" => {
            let (u, a, fo) = (i.f(), ax22d(i), i.f());
            match op {
                "parabola_value_2d" => out!(el::parabola_value_2d(u, &a, fo)),
                "parabola_d1_2d" => {
                    let (p, v) = el::parabola_d1_2d(u, &a, fo);
                    out!(p, v)
                }
                _ => {
                    let (p, v, v2) = el::parabola_d2_2d(u, &a, fo);
                    out!(p, v, v2)
                }
            }
        }
        "parabola_dn_2d" => {
            let (u, a, fo, n) = (i.f(), ax22d(i), i.f(), i.int());
            out!(el::parabola_dn_2d(u, &a, fo, n))
        }
        "parabola_parameter_2d" => {
            let (a, p) = (ax22d(i), pnt2d(i));
            out!(el::parabola_parameter_2d(&a, &p))
        }
        "to3d_pnt" => {
            let (pos, p) = (i.ax2(), pnt2d(i));
            out!(el::to3d_pnt(&pos, &p))
        }
        "to3d_vec" => {
            let pos = i.ax2();
            let v = Vec2d::new(i.f(), i.f());
            out!(el::to3d_vec(&pos, &v))
        }
        "to3d_dir" => {
            let (pos, d) = (i.ax2(), dir2d(i));
            out!(el::to3d_dir(&pos, &d))
        }
        "to3d_ax1" => {
            let (pos, a) = (i.ax2(), ax2d(i));
            out!(el::to3d_ax1(&pos, &a))
        }
        "to3d_ax2" => {
            let (pos, a) = (i.ax2(), ax22d(i));
            out!(el::to3d_ax2(&pos, &a))
        }
        "lin2d_all" => {
            let (pos, u) = (i.ax2(), i.f());
            let l = Lin2d::from_ax2d(ax2d(i));
            let p = pnt2d(i);
            let (p1, a1) = el::d1_lin2d(u, &l);
            out!(
                *el::to3d_lin(&pos, &l).position(),
                el::value_lin2d(u, &l),
                p1,
                a1,
                el::dn_lin2d(u, &l, 1),
                el::parameter_lin2d(&l, &p)
            )
        }
        "circ2d_all" => {
            let (pos, u, a, r) = (i.ax2(), i.f(), ax22d(i), i.f());
            let c = Circ2d::from_ax22d(&a, r)?;
            let p = pnt2d(i);
            let (p1, a1) = el::d1_circ2d(u, &c);
            let (p2, b1, b2) = el::d2_circ2d(u, &c);
            let (p3, c1, c2, c3) = el::d3_circ2d(u, &c);
            let c3d = el::to3d_circ(&pos, &c);
            let mut o = out!(
                *c3d.position(),
                c3d.radius(),
                el::value_circ2d(u, &c),
                p1,
                a1,
                p2,
                b1,
                b2,
                p3,
                c1,
                c2,
                c3
            )?;
            o.extend(out!(el::dn_circ2d(u, &c, 5), el::parameter_circ2d(&c, &p))?);
            Ok(o)
        }
        "elips2d_all" | "hypr2d_all" => {
            let (pos, u, a, r1, r2) = (i.ax2(), i.f(), ax22d(i), i.f(), i.f());
            if op == "elips2d_all" {
                let e = Elips2d::from_ax22d(&a, r1, r2)?;
                let p = pnt2d(i);
                let (p1, a1) = el::d1_elips2d(u, &e);
                let (p2, b1, b2) = el::d2_elips2d(u, &e);
                let (p3, c1, c2, c3) = el::d3_elips2d(u, &e);
                let e3 = el::to3d_elips(&pos, &e);
                let mut o = out!(
                    *e3.position(),
                    e3.major_radius(),
                    e3.minor_radius(),
                    el::value_elips2d(u, &e),
                    p1,
                    a1,
                    p2,
                    b1,
                    b2
                )?;
                o.extend(out!(
                    p3,
                    c1,
                    c2,
                    c3,
                    el::dn_elips2d(u, &e, 3),
                    el::parameter_elips2d(&e, &p)?
                )?);
                Ok(o)
            } else {
                let h = Hypr2d::from_ax22d(&a, r1, r2)?;
                let p = pnt2d(i);
                let (p1, a1) = el::d1_hypr2d(u, &h);
                let (p2, b1, b2) = el::d2_hypr2d(u, &h);
                let (p3, c1, c2, c3) = el::d3_hypr2d(u, &h);
                let h3 = el::to3d_hypr(&pos, &h);
                let mut o = out!(
                    *h3.position(),
                    h3.major_radius(),
                    h3.minor_radius(),
                    el::value_hypr2d(u, &h),
                    p1,
                    a1,
                    p2,
                    b1,
                    b2
                )?;
                o.extend(out!(
                    p3,
                    c1,
                    c2,
                    c3,
                    el::dn_hypr2d(u, &h, 2),
                    el::parameter_hypr2d(&h, &p)
                )?);
                Ok(o)
            }
        }
        "parab2d_all" => {
            let (pos, u, a, fo) = (i.ax2(), i.f(), ax22d(i), i.f());
            let q = Parab2d::from_ax22d(&a, fo)?;
            let p = pnt2d(i);
            let (p1, a1) = el::d1_parab2d(u, &q);
            let (p2, b1, b2) = el::d2_parab2d(u, &q);
            let q3 = el::to3d_parab(&pos, &q);
            let mut o = out!(
                *q3.position(),
                q3.focal(),
                el::value_parab2d(u, &q),
                p1,
                a1,
                p2,
                b1,
                b2
            )?;
            o.extend(out!(
                el::dn_parab2d(u, &q, 1),
                el::dn_parab2d(u, &q, 2),
                el::parameter_parab2d(&q, &p)
            )?);
            Ok(o)
        }
        _ => Err(UNKNOWN),
    }
}

#[test]
fn elclib_goldens() {
    run("gp_elclib", eval, |_| 0);
}
