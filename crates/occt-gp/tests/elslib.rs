//! ElSLib against OCCT 8.0.2 goldens (oracle/gp_elslib.cpp).

mod common;
use common::{run, In, R, UNKNOWN};
use occt_gp::elslib::{self as es, SurfD2, SurfD3};
use occt_gp::{Circ, Cone, Cylinder, Lin, Pln, Sphere, Torus};

fn d2(d: SurfD2) -> R {
    out!(d.p, d.vu, d.vv, d.vuu, d.vvv, d.vuv)
}
fn d3(d: SurfD3) -> R {
    out!(d.p, d.vu, d.vv, d.vuu, d.vvv, d.vuv, d.vuuu, d.vvvv, d.vuuv, d.vuvv)
}

fn lin(l: Lin) -> R {
    out!(*l.position())
}
fn circ(c: Circ) -> R {
    out!(*c.position(), c.radius())
}

/// value, D0, D1, DN(1,1), DN(2,3), Parameters, D2, D3 of one surface, in the oracle's order.
macro_rules! surf_all {
    ($s:expr, $u:expr, $v:expr, $p:expr, $val:path, $d0:path, $d1:path, $dn:path, $par:path, $d2:path, $d3:path) => {{
        let s = $s;
        let (p1, a, b) = $d1($u, $v, &s);
        let (pu, pv) = $par(&s, &$p);
        let mut o = out!(
            $val($u, $v, &s),
            $d0($u, $v, &s),
            p1,
            a,
            b,
            $dn($u, $v, &s, 1, 1),
            $dn($u, $v, &s, 2, 3),
            pu,
            pv
        )?;
        o.extend(d2($d2($u, $v, &s))?);
        o.extend(d3($d3($u, $v, &s))?);
        Ok(o)
    }};
}

fn eval(op: &str, i: &mut In) -> R {
    if let Some(iso) = op.strip_suffix("_iso") {
        let a = i.ax3();
        return match iso {
            "plane_u" => lin(es::plane_u_iso(&a, i.f())),
            "plane_v" => lin(es::plane_v_iso(&a, i.f())),
            "cylinder_u" => {
                let r = i.f();
                lin(es::cylinder_u_iso(&a, r, i.f()))
            }
            "cylinder_v" => {
                let r = i.f();
                circ(es::cylinder_v_iso(&a, r, i.f()))
            }
            "cone_u" | "cone_v" => {
                let (r, s, t) = (i.f(), i.f(), i.f());
                if iso == "cone_u" {
                    lin(es::cone_u_iso(&a, r, s, t))
                } else {
                    circ(es::cone_v_iso(&a, r, s, t))
                }
            }
            "sphere_u" | "sphere_v" => {
                let (r, t) = (i.f(), i.f());
                circ(if iso == "sphere_u" {
                    es::sphere_u_iso(&a, r, t)
                } else {
                    es::sphere_v_iso(&a, r, t)
                })
            }
            "torus_u" | "torus_v" => {
                let (r1, r2, t) = (i.f(), i.f(), i.f());
                circ(if iso == "torus_u" {
                    es::torus_u_iso(&a, r1, r2, t)
                } else {
                    es::torus_v_iso(&a, r1, r2, t)
                })
            }
            _ => Err(UNKNOWN),
        };
    }
    if let Some(surf) = op.strip_suffix("_all") {
        let (u, v, a) = (i.f(), i.f(), i.ax3());
        return match surf {
            "pln" => {
                let s = Pln::new(a);
                let p = i.pnt();
                let (p1, du, dv) = es::d1_pln(u, v, &s);
                let (pu, pv) = es::parameters_pln(&s, &p);
                out!(
                    es::value_pln(u, v, &s),
                    es::d0_pln(u, v, &s),
                    p1,
                    du,
                    dv,
                    es::dn_pln(u, v, &s, 1, 0),
                    es::dn_pln(u, v, &s, 0, 1),
                    pu,
                    pv
                )
            }
            "cone" => {
                let (r, sa) = (i.f(), i.f());
                let s = Cone::new(a, sa, r)?;
                let p = i.pnt();
                surf_all!(
                    s,
                    u,
                    v,
                    p,
                    es::value_cone,
                    es::d0_cone,
                    es::d1_cone,
                    es::dn_cone,
                    es::parameters_cone,
                    es::d2_cone,
                    es::d3_cone
                )
            }
            "cylinder" => {
                let s = Cylinder::new(a, i.f())?;
                let p = i.pnt();
                surf_all!(
                    s,
                    u,
                    v,
                    p,
                    es::value_cylinder,
                    es::d0_cylinder,
                    es::d1_cylinder,
                    es::dn_cylinder,
                    es::parameters_cylinder,
                    es::d2_cylinder,
                    es::d3_cylinder
                )
            }
            "sphere" => {
                let s = Sphere::new(a, i.f())?;
                let p = i.pnt();
                surf_all!(
                    s,
                    u,
                    v,
                    p,
                    es::value_sphere,
                    es::d0_sphere,
                    es::d1_sphere,
                    es::dn_sphere,
                    es::parameters_sphere,
                    es::d2_sphere,
                    es::d3_sphere
                )
            }
            "torus" => {
                let (r1, r2) = (i.f(), i.f());
                let s = Torus::new(a, r1, r2)?;
                let p = i.pnt();
                surf_all!(
                    s,
                    u,
                    v,
                    p,
                    es::value_torus,
                    es::d0_torus,
                    es::d1_torus,
                    es::dn_torus,
                    es::parameters_torus,
                    es::d2_torus,
                    es::d3_torus
                )
            }
            _ => Err(UNKNOWN),
        };
    }
    let (surf, what) = op.split_once('_').ok_or(UNKNOWN)?;
    if what == "parameters" {
        let a = i.ax3();
        let (u, v) = match surf {
            "plane" => es::plane_parameters(&a, &i.pnt()),
            "cylinder" => {
                let r = i.f();
                es::cylinder_parameters(&a, r, &i.pnt())
            }
            "cone" => {
                let (r, s) = (i.f(), i.f());
                es::cone_parameters(&a, r, s, &i.pnt())
            }
            "sphere" => {
                let r = i.f();
                es::sphere_parameters(&a, r, &i.pnt())
            }
            "torus" => {
                let (r1, r2) = (i.f(), i.f());
                es::torus_parameters(&a, r1, r2, &i.pnt())
            }
            _ => return Err(UNKNOWN),
        };
        return out!(u, v);
    }
    let (u, v, a) = (i.f(), i.f(), i.ax3());
    match surf {
        "plane" => match what {
            "value" => out!(es::plane_value(u, v, &a)),
            "d0" => out!(es::plane_d0(u, v, &a)),
            "d1" => {
                let (p, du, dv) = es::plane_d1(u, v, &a);
                out!(p, du, dv)
            }
            "dn" => {
                let (nu, nv) = (i.int(), i.int());
                out!(es::plane_dn(u, v, &a, nu, nv))
            }
            _ => Err(UNKNOWN),
        },
        "cone" => {
            let (r, s) = (i.f(), i.f());
            match what {
                "value" => out!(es::cone_value(u, v, &a, r, s)),
                "d0" => out!(es::cone_d0(u, v, &a, r, s)),
                "d1" => {
                    let (p, du, dv) = es::cone_d1(u, v, &a, r, s);
                    out!(p, du, dv)
                }
                "d2" => d2(es::cone_d2(u, v, &a, r, s)),
                "d3" => d3(es::cone_d3(u, v, &a, r, s)),
                "dn" => {
                    let (nu, nv) = (i.int(), i.int());
                    out!(es::cone_dn(u, v, &a, r, s, nu, nv))
                }
                _ => Err(UNKNOWN),
            }
        }
        "cylinder" | "sphere" => {
            let r = i.f();
            let cyl = surf == "cylinder";
            match what {
                "value" => out!(if cyl {
                    es::cylinder_value(u, v, &a, r)
                } else {
                    es::sphere_value(u, v, &a, r)
                }),
                "d0" => out!(if cyl {
                    es::cylinder_d0(u, v, &a, r)
                } else {
                    es::sphere_d0(u, v, &a, r)
                }),
                "d1" => {
                    let (p, du, dv) = if cyl {
                        es::cylinder_d1(u, v, &a, r)
                    } else {
                        es::sphere_d1(u, v, &a, r)
                    };
                    out!(p, du, dv)
                }
                "d2" => d2(if cyl {
                    es::cylinder_d2(u, v, &a, r)
                } else {
                    es::sphere_d2(u, v, &a, r)
                }),
                "d3" => d3(if cyl {
                    es::cylinder_d3(u, v, &a, r)
                } else {
                    es::sphere_d3(u, v, &a, r)
                }),
                "dn" => {
                    let (nu, nv) = (i.int(), i.int());
                    out!(if cyl {
                        es::cylinder_dn(u, v, &a, r, nu, nv)
                    } else {
                        es::sphere_dn(u, v, &a, r, nu, nv)
                    })
                }
                _ => Err(UNKNOWN),
            }
        }
        "torus" => {
            let (r1, r2) = (i.f(), i.f());
            match what {
                "value" => out!(es::torus_value(u, v, &a, r1, r2)),
                "d0" => out!(es::torus_d0(u, v, &a, r1, r2)),
                "d1" => {
                    let (p, du, dv) = es::torus_d1(u, v, &a, r1, r2);
                    out!(p, du, dv)
                }
                "d2" => d2(es::torus_d2(u, v, &a, r1, r2)),
                "d3" => d3(es::torus_d3(u, v, &a, r1, r2)),
                "dn" => {
                    let (nu, nv) = (i.int(), i.int());
                    out!(es::torus_dn(u, v, &a, r1, r2, nu, nv))
                }
                _ => Err(UNKNOWN),
            }
        }
        _ => Err(UNKNOWN),
    }
}

#[test]
fn elslib_goldens() {
    run("gp_elslib", eval, |_| 0);
}
