//! BRepPrimAPI_MakeCylinder, MakeCone, MakeSphere and MakeTorus against goldens/prim_oneaxis.json
//! (oracle/prim_oneaxis.cpp).
mod common;
use common::*;
use occt_gp::Pnt;
use occt_prim::api::MakeOneAxis as M;
use occt_testkit::golden;
use occt_topo::Shape;

/// The meridian of a "revolution" case (oracle/prim_oneaxis.cpp builds the same curve from the same numbers).
fn meridian(t: i64, c: &[f64]) -> occt_geom::HCurve {
    use occt_geom::{BSplineCurve, BezierCurve, Circle, Curve, Ellipse, Line, TrimmedCurve};
    use occt_gp::{Ax1, Ax2, Dir, Lin};
    use std::sync::Arc;
    let trim = |b: Curve, u1: f64, u2: f64| -> occt_geom::HCurve {
        Arc::new(Curve::Trimmed(TrimmedCurve::new(Arc::new(b), u1, u2, true, true).unwrap()))
    };
    let frame = |cx: f64, cz: f64, ny: f64| Ax2::new(Pnt::new(cx, 0., cz), Dir::new(0., ny, 0.).unwrap(), Dir::new(1., 0., 0.).unwrap()).unwrap();
    match t {
        0 => {
            let l = Lin::new(Ax1::new(Pnt::new(c[0], 0., c[1]), Dir::new(c[2], 0., c[3]).unwrap()));
            trim(Curve::Line(Line::from_lin(&l)), c[4], c[5])
        }
        1 => trim(Curve::Circle(Circle::new(frame(c[0], c[1], c[3]), c[2]).unwrap()), c[4], c[5]),
        2 => Arc::new(Curve::Circle(Circle::new(frame(c[0], c[1], c[3]), c[2]).unwrap())),
        3 => {
            let poles = (0..5).map(|i| Pnt::new(c[2 * i], 0., c[2 * i + 1])).collect();
            Arc::new(Curve::BSpline(BSplineCurve::new(poles, vec![0., 0.4, 1.], vec![4, 1, 4], 3, false).unwrap()))
        }
        4 => {
            let poles = (0..4).map(|i| Pnt::new(c[2 * i], 0., c[2 * i + 1])).collect();
            Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()))
        }
        _ => trim(Curve::Ellipse(Ellipse::new(frame(c[0], c[1], 1.), c[2], c[3]).unwrap()), c[4], c[5]),
    }
}

fn make(kind: &str, v: &[f64], what: i64) -> Result<Shape, String> {
    let a = || ax2(v);
    let form = *v.last().unwrap() as i64;
    if kind == "revolution" {
        let form = v[9] as i64;
        let m = meridian(v[13] as i64, &v[14..]);
        let axes = (form & 1 != 0).then(|| ax2(v));
        let vr = (form & 2 != 0).then_some((v[10], v[11]));
        let ang = (form & 4 != 0).then_some(v[12]);
        return M::revolution(axes, m, vr, ang)
            .and_then(|mut m| match what {
                0 => m.solid().map(Shape::from),
                1 => m.shell().map(Shape::from),
                _ => m.face().map(Shape::from),
            })
            .map_err(|e| e.to_string());
    }
    let m: occt_prim::Result<M> = match kind {
        "cylinder" => {
            let (r, h, ang) = (v[9], v[10], v[11]);
            match form {
                0 => Ok(M::cylinder(r, h)),
                1 => M::cylinder_angle(r, h, ang),
                2 => Ok(M::cylinder_axes(a(), r, h)),
                _ => M::cylinder_axes_angle(a(), r, h, ang),
            }
        }
        "cone" => {
            let (r1, r2, h, ang) = (v[9], v[10], v[11], v[12]);
            match form {
                0 => M::cone(r1, r2, h),
                1 => M::cone_angle(r1, r2, h, ang),
                2 => M::cone_axes(a(), r1, r2, h),
                _ => M::cone_axes_angle(a(), r1, r2, h, ang),
            }
        }
        "sphere" => {
            let c = Pnt::new(v[9], v[10], v[11]);
            let (r, a1, a2, ang) = (v[12], v[13], v[14], v[15]);
            match form {
                0 => Ok(M::sphere(r)),
                1 => M::sphere_angle(r, ang),
                2 => M::sphere_lat(r, a1, a2),
                3 => M::sphere_lat_angle(r, a1, a2, ang),
                4 => Ok(M::sphere_center(c, r)),
                5 => M::sphere_center_angle(c, r, ang),
                6 => M::sphere_center_lat(c, r, a1, a2, None),
                7 => M::sphere_center_lat(c, r, a1, a2, Some(ang)),
                8 => Ok(M::sphere_axes(a(), r)),
                9 => M::sphere_axes_angle(a(), r, ang),
                _ => M::sphere_axes_lat(a(), r, a1, a2, Some(ang)),
            }
        }
        "torus" => {
            let (r1, r2, a1, a2, ang) = (v[9], v[10], v[11], v[12], v[13]);
            match form {
                0 => Ok(M::torus(r1, r2)),
                1 => M::torus_angle(r1, r2, ang),
                2 => M::torus_lat(r1, r2, a1, a2, None),
                3 => M::torus_lat(r1, r2, a1, a2, Some(ang)),
                4 => Ok(M::torus_axes(a(), r1, r2)),
                5 => M::torus_axes_angle(a(), r1, r2, ang),
                6 => M::torus_axes_lat(a(), r1, r2, a1, a2, None),
                _ => M::torus_axes_lat(a(), r1, r2, a1, a2, Some(ang)),
            }
        }
        k => panic!("unknown kind {k}"),
    };
    let r = m.and_then(|mut m| match what {
        0 => m.solid().map(Shape::from),
        1 => m.shell().map(Shape::from),
        _ => m.face().map(Shape::from),
    });
    r.map_err(|e| e.to_string())
}

#[test]
fn cylinder_cone_sphere_torus() {
    let mut t = Tally::default();
    for c in golden("prim_oneaxis") {
        let v = nums(&c["in"]);
        t.check(&c, make(c["kind"].as_str().unwrap(), &v, c["what"].as_i64().unwrap()));
    }
    t.finish("prim_oneaxis");
}
