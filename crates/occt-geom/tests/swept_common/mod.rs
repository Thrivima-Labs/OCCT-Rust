//! Builds curves and surfaces from the encodings of oracle/geom_swept_common.hxx, and flattens results in its
//! output layout (putCurve, putD3, putProps, putGTrsf2d).
#![allow(dead_code)]

use std::sync::Arc;

use crate::common::In;
use occt_geom::*;
use occt_gp::GTrsf2d;

pub fn build_curve(i: &mut In) -> Result<Curve> {
    Ok(match i.int() {
        0 => Line::new(i.ax1()).into(),
        1 => {
            let a = i.ax2();
            Circle::new(a, i.f())?.into()
        }
        2 => {
            let a = i.ax2();
            let (r1, r2) = (i.f(), i.f());
            Ellipse::new(a, r1, r2)?.into()
        }
        3 => {
            let a = i.ax2();
            let (r1, r2) = (i.f(), i.f());
            Hyperbola::new(a, r1, r2)?.into()
        }
        4 => {
            let a = i.ax2();
            Parabola::new(a, i.f())?.into()
        }
        5 => {
            let (u1, u2, s, adj) = (i.f(), i.f(), i.bool(), i.bool());
            let b = build_curve(i)?;
            TrimmedCurve::new(Arc::new(b), u1, u2, s, adj)?.into()
        }
        6 => {
            let (off, d, nc) = (i.f(), i.dir(), i.bool());
            let b = build_curve(i)?;
            OffsetCurve::new(Arc::new(b), off, d, nc)?.into()
        }
        7 => {
            let (deg, per, rat, nk) = (i.int(), i.bool(), i.bool(), i.int() as usize);
            let knots: Vec<f64> = (0..nk).map(|_| i.f()).collect();
            let mults = i.ints(nk);
            let np = i.int() as usize;
            let poles = i.pnts(np);
            if rat {
                let w: Vec<f64> = (0..np).map(|_| i.f()).collect();
                BSplineCurve::new_rational(poles, w, knots, mults, deg, per, true)?.into()
            } else {
                BSplineCurve::new(poles, knots, mults, deg, per)?.into()
            }
        }
        8 => {
            let (np, rat) = (i.int() as usize, i.bool());
            let poles = i.pnts(np);
            if rat {
                let w: Vec<f64> = (0..np).map(|_| i.f()).collect();
                BezierCurve::new_rational(poles, w)?.into()
            } else {
                BezierCurve::new(poles)?.into()
            }
        }
        k => panic!("curve code {k} not supported"),
    })
}

pub fn build_surface(i: &mut In) -> Result<Surface> {
    Ok(match i.int() {
        10 => Plane::new(i.ax3()).into(),
        11 => {
            let a = i.ax3();
            CylindricalSurface::new(a, i.f())?.into()
        }
        12 => {
            let a = i.ax3();
            let (g, r) = (i.f(), i.f());
            ConicalSurface::new(a, g, r)?.into()
        }
        13 => {
            let a = i.ax3();
            SphericalSurface::new(a, i.f())?.into()
        }
        14 => {
            let a = i.ax3();
            let (r1, r2) = (i.f(), i.f());
            ToroidalSurface::new(a, r1, r2)?.into()
        }
        20 => {
            let d = i.dir();
            SurfaceOfLinearExtrusion::new(build_curve(i)?, d).into()
        }
        21 => {
            let a = i.ax1();
            SurfaceOfRevolution::new(build_curve(i)?, &a).into()
        }
        30 => {
            let mode = i.int();
            let (u1, u2, v1, v2, us, vs) = (i.f(), i.f(), i.f(), i.f(), i.bool(), i.bool());
            let b = Arc::new(build_surface(i)?);
            match mode {
                0 => RectangularTrimmedSurface::new(b, u1, u2, v1, v2, us, vs)?,
                1 => RectangularTrimmedSurface::new_one_direction(b, u1, u2, true, us)?,
                _ => RectangularTrimmedSurface::new_one_direction(b, v1, v2, false, vs)?,
            }
            .into()
        }
        40 => {
            let (off, nc) = (i.f(), i.bool());
            let b = build_surface(i)?;
            OffsetSurface::new(Arc::new(b), off, nc)?.into()
        }
        50 => {
            let (ud, vd, up, vp, rat) = (i.int(), i.int(), i.bool(), i.bool(), i.bool());
            let nuk = i.int() as usize;
            let uk: Vec<f64> = (0..nuk).map(|_| i.f()).collect();
            let um = i.ints(nuk);
            let nvk = i.int() as usize;
            let vk: Vec<f64> = (0..nvk).map(|_| i.f()).collect();
            let vm = i.ints(nvk);
            let (nu, nv) = (i.int() as usize, i.int() as usize);
            let poles = i.pnts(nu * nv);
            if rat {
                let w: Vec<f64> = (0..nu * nv).map(|_| i.f()).collect();
                BSplineSurface::new_rational(&poles, &w, nv, &uk, &vk, &um, &vm, ud, vd, up, vp)?.into()
            } else {
                BSplineSurface::new(&poles, nv, &uk, &vk, &um, &vm, ud, vd, up, vp)?.into()
            }
        }
        51 => {
            let (nu, nv, rat) = (i.int() as usize, i.int() as usize, i.bool());
            let poles = i.pnts(nu * nv);
            if rat {
                let w: Vec<f64> = (0..nu * nv).map(|_| i.f()).collect();
                BezierSurface::new_rational(&poles, &w, nv)?.into()
            } else {
                BezierSurface::new(&poles, nv)?.into()
            }
        }
        k => panic!("surface code {k} not supported"),
    })
}

pub fn curve_code(c: &Curve) -> f64 {
    match c {
        Curve::Line(_) => 0.,
        Curve::Circle(_) => 1.,
        Curve::Ellipse(_) => 2.,
        Curve::Hyperbola(_) => 3.,
        Curve::Parabola(_) => 4.,
        Curve::Trimmed(_) => 5.,
        Curve::Offset(_) => 6.,
        Curve::BSpline(_) => 7.,
        Curve::Bezier(_) => 8.,
    }
}

pub fn put_curve(o: &mut Vec<f64>, c: &Curve) -> Result<()> {
    o.extend([curve_code(c), c.first_parameter(), c.last_parameter()]);
    for t in [0.3, 1.1, -0.7] {
        let d = c.d1(t)?;
        o.extend([d.p.x(), d.p.y(), d.p.z(), d.d1.x(), d.d1.y(), d.d1.z()]);
    }
    Ok(())
}

fn v3(o: &mut Vec<f64>, v: occt_gp::Vec3) {
    o.extend([v.x(), v.y(), v.z()]);
}

pub fn put_d1(o: &mut Vec<f64>, d: &SurfD1) {
    o.extend([d.p.x(), d.p.y(), d.p.z()]);
    v3(o, d.d1u);
    v3(o, d.d1v);
}

pub fn put_d3(o: &mut Vec<f64>, d: &SurfD3) {
    o.extend([d.p.x(), d.p.y(), d.p.z()]);
    for v in [d.d1u, d.d1v, d.d2u, d.d2v, d.d2uv, d.d3u, d.d3v, d.d3uuv, d.d3uvv] {
        v3(o, v);
    }
}

pub fn put_vec(o: &mut Vec<f64>, v: occt_gp::Vec3) {
    v3(o, v)
}

pub fn put_props(o: &mut Vec<f64>, s: &Surface) -> Result<()> {
    let (u1, u2, v1, v2) = s.bounds();
    let b = |x: bool| if x { 1.0 } else { 0.0 };
    o.extend([u1, u2, v1, v2]);
    o.extend([b(s.is_u_closed()), b(s.is_v_closed()), b(s.is_u_periodic()), b(s.is_v_periodic())]);
    o.extend([s.continuity().as_i32() as f64, b(s.is_cnu(1)?), b(s.is_cnv(2)?)]);
    o.push(if s.is_u_periodic() { s.u_period()? } else { 0.0 });
    o.push(if s.is_v_periodic() { s.v_period()? } else { 0.0 });
    Ok(())
}

pub fn put_gtrsf2d(o: &mut Vec<f64>, g: &GTrsf2d) {
    for i in 1..=2 {
        for j in 1..=3 {
            o.push(g.value(i, j).unwrap());
        }
    }
}
