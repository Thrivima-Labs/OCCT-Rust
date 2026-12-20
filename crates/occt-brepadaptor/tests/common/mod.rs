//! Shared by the occt-brepadaptor tests: the record format and the query sequences of oracle/badapt_common.hxx,
//! mirrored query by query.
#![allow(dead_code)]

use occt_brepadaptor::{CurveAdaptor, Result, SurfaceAdaptor};
use occt_geom::{BSplineCurve, BezierCurve, CurveType, Shape, SurfaceType};
use occt_gp::{Ax1, Ax2, Ax3, Pnt, Vec3};
pub use occt_testkit::{fs, golden, Agreement};
use occt_topo::{top_exp, Explorer, IndexedMapOfShape, ShapeEnum};
use serde_json::Value;

pub trait Put {
    fn put(&self, o: &mut Vec<f64>);
}
impl Put for f64 {
    fn put(&self, o: &mut Vec<f64>) {
        o.push(*self);
    }
}
impl Put for Pnt {
    fn put(&self, o: &mut Vec<f64>) {
        o.extend([self.x(), self.y(), self.z()]);
    }
}
impl Put for Vec3 {
    fn put(&self, o: &mut Vec<f64>) {
        o.extend([self.x(), self.y(), self.z()]);
    }
}
impl Put for occt_gp::Dir {
    fn put(&self, o: &mut Vec<f64>) {
        o.extend([self.x(), self.y(), self.z()]);
    }
}
impl Put for Ax1 {
    fn put(&self, o: &mut Vec<f64>) {
        self.location().put(o);
        self.direction().put(o);
    }
}
impl Put for Ax2 {
    fn put(&self, o: &mut Vec<f64>) {
        self.location().put(o);
        self.direction().put(o);
        self.x_direction().put(o);
        self.y_direction().put(o);
    }
}
impl Put for Ax3 {
    fn put(&self, o: &mut Vec<f64>) {
        self.location().put(o);
        self.direction().put(o);
        self.x_direction().put(o);
        self.y_direction().put(o);
    }
}
#[macro_export]
macro_rules! put {
    ($o:expr, $($x:expr),+) => {{ $( $crate::common::Put::put(&$x, $o); )+ }};
}

/// One record: values of the queries that returned, ids of those that failed.
#[derive(Default)]
pub struct Rec {
    pub v: Vec<f64>,
    pub x: Vec<i64>,
    pub id: i64,
}

impl Rec {
    pub fn q(&mut self, f: impl FnOnce(&mut Vec<f64>) -> Result<()>) {
        let me = self.id;
        self.id += 1;
        let mut tmp = Vec::new();
        match f(&mut tmp) {
            Ok(()) => self.v.extend(tmp),
            Err(e) => {
                if std::env::var_os("BADAPT_DEBUG").is_some() {
                    eprintln!("query {me}: {e:?}");
                }
                self.x.push(me)
            }
        }
    }
    /// Compares with the golden record: the same failing queries, then every value.
    pub fn check(&self, t: &mut Agreement, errors: &mut u64, what: &str, g: &Value) {
        let gx: Vec<i64> = g["x"].as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect();
        assert_eq!(self.x, gx, "{what}: failing queries differ (rust {:?}, occt {:?})", self.x, gx);
        *errors += gx.len() as u64;
        let gv = fs(&g["v"]);
        assert_eq!(self.v.len(), gv.len(), "{what}: value count (rust {}, occt {})", self.v.len(), gv.len());
        t.check_all(what, &self.v, &gv);
    }
}

pub fn ints(v: &Value) -> Vec<i64> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect()
}

pub fn clamp_lo(f: f64) -> f64 {
    if occt_gp::precision::is_infinite(f) || f < -1e3 {
        -10.0
    } else {
        f
    }
}
pub fn clamp_hi(l: f64) -> f64 {
    if occt_gp::precision::is_infinite(l) || l > 1e3 {
        10.0
    } else {
        l
    }
}
pub const SHAPES: [Shape; 5] = [Shape::C0, Shape::C1, Shape::C2, Shape::C3, Shape::CN];

fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}

pub fn put_bspline(o: &mut Vec<f64>, c: &BSplineCurve) -> Result<()> {
    put!(o, c.degree() as f64, c.nb_poles() as f64, c.nb_knots() as f64, b(c.is_rational()), b(occt_geom::GeomCurve::is_periodic(c)));
    for i in 1..=c.nb_poles() {
        put!(o, c.pole(i)?, c.weight(i)?);
    }
    for i in 1..=c.nb_knots() {
        put!(o, c.knot(i)?, c.multiplicity(i)? as f64);
    }
    Ok(())
}
pub fn put_bezier(o: &mut Vec<f64>, c: &BezierCurve) -> Result<()> {
    put!(o, c.degree() as f64, c.nb_poles() as f64, b(c.is_rational()));
    for i in 1..=c.nb_poles() {
        put!(o, c.pole(i)?, c.weight(i)?);
    }
    Ok(())
}

/// curveQueries.
pub fn curve_queries(r: &mut Rec, c: &CurveAdaptor, other: bool) {
    let (f, l) = (c.first_parameter(), c.last_parameter());
    r.q(|o| {
        put!(o, f, l);
        Ok(())
    });
    r.q(|o| {
        put!(o, c.continuity()?.as_i32() as f64);
        Ok(())
    });
    for s in SHAPES {
        r.q(|o| {
            let n = c.nb_intervals(s)?;
            let t = c.intervals(s)?;
            o.push(n as f64);
            o.extend(t);
            Ok(())
        });
    }
    let mut per = false;
    r.q(|o| {
        put!(o, b(c.is_closed()?));
        Ok(())
    });
    r.q(|o| {
        per = c.is_periodic()?;
        put!(o, b(per));
        Ok(())
    });
    if per {
        r.q(|o| {
            put!(o, c.period()?);
            Ok(())
        });
    }
    let ty = c.get_type();
    r.q(|o| {
        put!(o, ty.as_i32() as f64);
        Ok(())
    });
    r.q(|o| {
        put!(o, c.resolution(1e-3)?);
        Ok(())
    });
    let (a, bb) = (clamp_lo(f), clamp_hi(l));
    for k in 0..=4 {
        let t = a + (bb - a) * k as f64 / 4.0;
        r.q(|o| {
            put!(o, c.d0(t)?);
            Ok(())
        });
        r.q(|o| {
            let d = c.d1(t)?;
            put!(o, d.p, d.d1);
            Ok(())
        });
        r.q(|o| {
            let d = c.d2(t)?;
            put!(o, d.p, d.d1, d.d2);
            Ok(())
        });
        r.q(|o| {
            let d = c.d3(t)?;
            put!(o, d.p, d.d1, d.d2, d.d3);
            Ok(())
        });
        for n in 1..=4 {
            r.q(|o| {
                put!(o, c.dn(t, n)?);
                Ok(())
            });
        }
    }
    if !other {
        match ty {
            CurveType::Line => r.q(|o| {
                put!(o, *c.line()?.position());
                Ok(())
            }),
            CurveType::Circle => r.q(|o| {
                let x = c.circle()?;
                put!(o, *x.position(), x.radius());
                Ok(())
            }),
            CurveType::Ellipse => r.q(|o| {
                let x = c.ellipse()?;
                put!(o, *x.position(), x.major_radius(), x.minor_radius());
                Ok(())
            }),
            CurveType::Hyperbola => r.q(|o| {
                let x = c.hyperbola()?;
                put!(o, *x.position(), x.major_radius(), x.minor_radius());
                Ok(())
            }),
            CurveType::Parabola => r.q(|o| {
                let x = c.parabola()?;
                put!(o, *x.position(), x.focal());
                Ok(())
            }),
            CurveType::BSplineCurve => {
                r.q(|o| {
                    put!(o, c.degree()? as f64, b(c.is_rational()?), c.nb_poles()? as f64, c.nb_knots()? as f64);
                    Ok(())
                });
                r.q(|o| put_bspline(o, &c.bspline()?));
            }
            CurveType::BezierCurve => {
                r.q(|o| {
                    put!(o, c.degree()? as f64, b(c.is_rational()?), c.nb_poles()? as f64);
                    Ok(())
                });
                r.q(|o| put_bezier(o, &c.bezier()?));
            }
            _ => {}
        }
        let (t1, t2) = (a + (bb - a) * 0.2, bb - (bb - a) * 0.35);
        r.q(|o| {
            let h = c.trim(t1, t2, 1e-9)?;
            let m = 0.5 * (h.first_parameter() + h.last_parameter());
            let d = h.d1(m)?;
            put!(o, h.first_parameter(), h.last_parameter(), d.p, d.d1, h.get_type().as_i32() as f64);
            Ok(())
        });
    }
}

fn put_surf_data(r: &mut Rec, s: &SurfaceAdaptor, ty: SurfaceType) {
    match ty {
        SurfaceType::Plane => r.q(|o| {
            put!(o, *s.plane()?.position());
            Ok(())
        }),
        SurfaceType::Cylinder => r.q(|o| {
            let x = s.cylinder()?;
            put!(o, *x.position(), x.radius());
            Ok(())
        }),
        SurfaceType::Cone => r.q(|o| {
            let x = s.cone()?;
            put!(o, *x.position(), x.ref_radius(), x.semi_angle());
            Ok(())
        }),
        SurfaceType::Sphere => r.q(|o| {
            let x = s.sphere()?;
            put!(o, *x.position(), x.radius());
            Ok(())
        }),
        SurfaceType::Torus => r.q(|o| {
            let x = s.torus()?;
            put!(o, *x.position(), x.major_radius(), x.minor_radius());
            Ok(())
        }),
        SurfaceType::BSplineSurface => r.q(|o| {
            put!(
                o,
                s.u_degree()? as f64,
                s.v_degree()? as f64,
                s.nb_u_poles()? as f64,
                s.nb_v_poles()? as f64,
                b(s.is_u_rational()?),
                b(s.is_v_rational()?)
            );
            let bs = s.bspline()?;
            put!(o, bs.pole(1, 1)?, bs.pole(bs.nb_u_poles(), bs.nb_v_poles())?, bs.u_knot(1)?, bs.v_knot(bs.nb_v_knots())?);
            Ok(())
        }),
        SurfaceType::SurfaceOfExtrusion => r.q(|o| {
            put!(o, s.direction()?);
            Ok(())
        }),
        SurfaceType::SurfaceOfRevolution => r.q(|o| {
            put!(o, s.axe_of_revolution()?);
            Ok(())
        }),
        _ => {}
    }
}

/// surfQueries.
pub fn surf_queries(r: &mut Rec, s: &SurfaceAdaptor) {
    let (fu, lu, fv, lv) = (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter());
    r.q(|o| {
        put!(o, fu, lu, fv, lv);
        Ok(())
    });
    r.q(|o| {
        put!(o, s.u_continuity()?.as_i32() as f64, s.v_continuity()?.as_i32() as f64);
        Ok(())
    });
    for sh in SHAPES {
        r.q(|o| {
            let n = s.nb_u_intervals(sh)?;
            let t = s.u_intervals(sh)?;
            o.push(n as f64);
            o.extend(t);
            Ok(())
        });
        r.q(|o| {
            let n = s.nb_v_intervals(sh)?;
            let t = s.v_intervals(sh)?;
            o.push(n as f64);
            o.extend(t);
            Ok(())
        });
    }
    let (mut up, mut vp) = (false, false);
    r.q(|o| {
        put!(o, b(s.is_u_closed()?), b(s.is_v_closed()?));
        Ok(())
    });
    r.q(|o| {
        up = s.is_u_periodic()?;
        vp = s.is_v_periodic()?;
        put!(o, b(up), b(vp));
        Ok(())
    });
    if up {
        r.q(|o| {
            put!(o, s.u_period()?);
            Ok(())
        });
    }
    if vp {
        r.q(|o| {
            put!(o, s.v_period()?);
            Ok(())
        });
    }
    let ty = s.get_type().unwrap_or(SurfaceType::OtherSurface);
    r.q(|o| {
        put!(o, s.get_type()?.as_i32() as f64);
        Ok(())
    });
    r.q(|o| {
        put!(o, s.u_resolution(1e-3)?, s.v_resolution(1e-3)?);
        Ok(())
    });
    let (a, bb, c, d) = (clamp_lo(fu), clamp_hi(lu), clamp_lo(fv), clamp_hi(lv));
    for i in 0..=3 {
        for j in 0..=3 {
            let u = a + (bb - a) * i as f64 / 3.0;
            let v = c + (d - c) * j as f64 / 3.0;
            r.q(|o| {
                put!(o, s.d0(u, v)?);
                Ok(())
            });
            r.q(|o| {
                let x = s.d1(u, v)?;
                put!(o, x.p, x.d1u, x.d1v);
                Ok(())
            });
            r.q(|o| {
                let x = s.d2(u, v)?;
                put!(o, x.p, x.d1u, x.d1v, x.d2u, x.d2v, x.d2uv);
                Ok(())
            });
            r.q(|o| {
                let x = s.d3(u, v)?;
                put!(o, x.p, x.d1u, x.d1v, x.d2u, x.d2v, x.d2uv, x.d3u, x.d3v, x.d3uuv, x.d3uvv);
                Ok(())
            });
            for (nu, nv) in [(1, 0), (0, 1), (1, 1), (0, 2), (3, 1)] {
                r.q(|o| {
                    put!(o, s.dn(u, v, nu, nv)?);
                    Ok(())
                });
            }
        }
    }
    put_surf_data(r, s, ty);
    let (u1, u2) = (a + (bb - a) * 0.25, bb - (bb - a) * 0.3);
    let (v1, v2) = (c + (d - c) * 0.1, d - (d - c) * 0.45);
    r.q(|o| {
        let h = s.u_trim(u1, u2, 1e-9)?;
        let mu = 0.5 * (h.first_u_parameter() + h.last_u_parameter());
        let mv = 0.5 * (clamp_lo(h.first_v_parameter()) + clamp_hi(h.last_v_parameter()));
        put!(o, h.first_u_parameter(), h.last_u_parameter(), h.first_v_parameter(), h.last_v_parameter(), h.d0(mu, mv)?);
        put!(o, h.get_type()?.as_i32() as f64);
        Ok(())
    });
    r.q(|o| {
        let h = s.v_trim(v1, v2, 1e-9)?;
        let mu = 0.5 * (clamp_lo(h.first_u_parameter()) + clamp_hi(h.last_u_parameter()));
        let mv = 0.5 * (h.first_v_parameter() + h.last_v_parameter());
        put!(o, h.first_u_parameter(), h.last_u_parameter(), h.first_v_parameter(), h.last_v_parameter(), h.d0(mu, mv)?);
        put!(o, h.get_type()?.as_i32() as f64);
        Ok(())
    });
}

/// TopExp::MapShapes(S, EDGE).
pub fn edge_map(s: &occt_topo::Shape) -> IndexedMapOfShape {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut m);
    m
}

/// The sub-shapes of a kind in TopExp_Explorer order.
pub fn explore(s: &occt_topo::Shape, k: ShapeEnum) -> Vec<occt_topo::Shape> {
    let mut v = Vec::new();
    let mut ex = Explorer::find(s, k);
    while ex.more() {
        v.push(ex.current().clone());
        ex.next();
    }
    v
}
