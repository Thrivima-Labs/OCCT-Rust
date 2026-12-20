//! Geom2d elementary curves and trimmed curves against OCCT 8.0.2 goldens (oracle/geom2d.cpp).

mod common;
mod geom2d_common;

use common::{run, In, R, UNKNOWN};
use geom2d_common::{curve_op, In2d};
use occt_geom::geom2d::*;

fn elementary(op: &str, i: &mut In) -> R {
    if let Some(r) = curve_op(op, i) {
        return r;
    }
    match op {
        "circle_new" => {
            let (x, r, s) = (i.ax2d(), i.f(), i.bool());
            let c = Circle2d::new(&x, r, s)?;
            out!(*c.position(), c.radius())
        }
        "ellipse_new" => {
            let (x, a, b, s) = (i.ax2d(), i.f(), i.f(), i.bool());
            let e = Ellipse2d::new(&x, a, b, s)?;
            out!(*e.position(), e.major_radius(), e.minor_radius(), e.eccentricity(), e.focal(), e.focus1(), e.focus2(), e.parameter())
        }
        "ellipse_directrix" => {
            let (x, a, b) = (i.ax22d(), i.f(), i.f());
            let e = Ellipse2d::from_ax22d(x, a, b)?;
            out!(e.directrix1()?, e.directrix2()?)
        }
        "hyperbola_new" => {
            let (x, a, b, s) = (i.ax2d(), i.f(), i.f(), i.bool());
            let h = Hyperbola2d::new(&x, a, b, s)?;
            out!(*h.position(), h.major_radius(), h.minor_radius(), h.focal(), h.focus1(), h.focus2())
        }
        "hyperbola_extra" => {
            let (x, a, b) = (i.ax22d(), i.f(), i.f());
            let h = Hyperbola2d::from_ax22d(x, a, b)?;
            out!(h.eccentricity()?, h.parameter()?, h.asymptote1()?, h.asymptote2()?, h.directrix1()?, h.directrix2()?)
        }
        "parabola_new" => {
            let (x, f, s) = (i.ax2d(), i.f(), i.bool());
            let p = Parabola2d::new(&x, f, s)?;
            out!(*p.position(), p.focal(), p.focus(), p.directrix(), p.parameter())
        }
        "parabola_df" => {
            let (x, f) = (i.ax2d(), i.pnt2d());
            let p = Parabola2d::from_directrix_focus(&x, &f);
            out!(*p.position(), p.focal())
        }
        "line_dist" => {
            let (x, p) = (i.ax2d(), i.pnt2d());
            out!(Line2d::new(x).distance(&p))
        }
        "conic_axes" => {
            let (x, r) = (i.ax22d(), i.f());
            let c = Circle2d::from_ax22d(x, r)?;
            out!(c.x_axis(), c.y_axis())
        }
        _ => Err(UNKNOWN),
    }
}

#[test]
fn geom2d_elementary_and_trimmed() {
    run("geom2d", elementary, |_| 0);
}
