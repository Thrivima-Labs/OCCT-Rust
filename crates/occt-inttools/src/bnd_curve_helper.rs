//! Helper implementing `BndLib_Add3dCurve::Add` over `occt_brepadaptor::CurveAdaptor`
//! (since `occt-bnd::geom_bnd_lib::add_curve_range` accepts `GeomAdaptorCurve`).

use occt_bnd::geom_bnd_lib;
use occt_bnd::BndBox;
use occt_brepadaptor::CurveAdaptor;
use occt_geom::{CurveType, GeomAdaptorCurve};
use occt_gp::{precision, Pnt, TrsfForm};

use crate::error::Result;

/// An edge with a curve of its own that its location moves.
fn is_moved(c: &CurveAdaptor) -> bool {
    matches!(c, CurveAdaptor::BRep(bac) if bac.is_3d_curve() && bac.trsf().form() != TrsfForm::Identity)
}

/// Port of `BndLib_Add3dCurve::Add(C, UMin, UMax, Tol, B)`.
pub(crate) fn add_curve_adaptor_range(
    c: &CurveAdaptor,
    u_min: f64,
    u_max: f64,
    tol: f64,
    b: &mut BndBox,
) -> Result<()> {
    match c.get_type() {
        CurveType::Line => {
            let l = c.line()?;
            let bx = geom_bnd_lib::line_box(&l, u_min, u_max, tol)?;
            b.add(&bx);
            return Ok(());
        }
        CurveType::Circle => {
            let ci = c.circle()?;
            let bx = geom_bnd_lib::circle_arc_box(&ci, u_min, u_max, tol);
            b.add(&bx);
            return Ok(());
        }
        CurveType::Ellipse => {
            let el = c.ellipse()?;
            let bx = geom_bnd_lib::ellipse_arc_box(&el, u_min, u_max, tol);
            b.add(&bx);
            return Ok(());
        }
        CurveType::Hyperbola => {
            let hy = c.hyperbola()?;
            let bx = geom_bnd_lib::hyperbola_box(&hy, u_min, u_max, tol)?;
            b.add(&bx);
            return Ok(());
        }
        CurveType::Parabola => {
            let pa = c.parabola()?;
            let bx = geom_bnd_lib::parabola_box(&pa, u_min, u_max, tol)?;
            b.add(&bx);
            return Ok(());
        }
        // A moved edge gives its curve already moved. Points taken along it are no bound for it.
        CurveType::BezierCurve if is_moved(c) => {
            b.add(&geom_bnd_lib::bezier_box(&c.bezier()?, u_min, u_max, tol)?);
            return Ok(());
        }
        CurveType::BSplineCurve if is_moved(c) => {
            b.add(&geom_bnd_lib::bspline_box(&c.bspline()?, u_min, u_max, tol)?);
            return Ok(());
        }
        _ => {}
    }

    match c {
        CurveAdaptor::BRep(bac) if is_moved(c) && c.get_type() == CurveType::OffsetCurve => {
            b.add(&geom_bnd_lib::offset_box(&bac.offset_curve()?, u_min, u_max, tol)?);
            return Ok(());
        }
        CurveAdaptor::Geom(gac) => {
            geom_bnd_lib::add_curve_range(gac, u_min, u_max, tol, b)?;
            return Ok(());
        }
        CurveAdaptor::BRep(bac)
            if bac.is_3d_curve() && bac.trsf().form() == occt_gp::TrsfForm::Identity =>
        {
            geom_bnd_lib::add_curve_range(bac.geom_curve(), u_min, u_max, tol, b)?;
            return Ok(());
        }
        _ => {}
    }

    // Fallback: points along the curve, widened by how far it leaves the chords between them.
    let a_first = u_min;
    let a_last = u_max;
    if precision::is_infinite(a_first) || precision::is_infinite(a_last) {
        b.set_whole();
        return Ok(());
    }
    let nb_p = match c.get_type() {
        CurveType::BezierCurve => c.bezier().map(|bz| bz.nb_poles()).unwrap_or(33),
        CurveType::BSplineCurve => c.bspline().map(|bs| bs.nb_poles()).unwrap_or(33),
        _ => 33,
    };
    let n = nb_p.max(2);
    let dt = (a_last - a_first) / ((n - 1) as f64);
    let mut sag = 0.0f64;
    let mut last: Option<(f64, Pnt)> = None;
    for i in 0..n {
        let u = if i == n - 1 { a_last } else { a_first + (i as f64) * dt };
        let p = c.value(u)?;
        if let Some((v, q)) = last {
            let m = c.value((u + v) / 2.0)?;
            sag = sag.max(m.distance(&Pnt::from_xyz((p.xyz() + q.xyz()) * 0.5)));
        }
        b.add_pnt(&p);
        last = Some((u, p));
    }
    b.enlarge(tol + 2.0 * sag);
    Ok(())
}

/// Port of `BndLib_Add3dCurve::Add(C, Tol, B)`.
#[allow(dead_code)]
pub(crate) fn add_curve_adaptor(c: &CurveAdaptor, tol: f64, b: &mut BndBox) -> Result<()> {
    add_curve_adaptor_range(c, c.first_parameter(), c.last_parameter(), tol, b)
}

/// Port of `BndLib_Add3dCurve::Add` for a `GeomAdaptorCurve` with range.
#[allow(dead_code)]
pub(crate) fn add_geom_curve_range(
    gac: &GeomAdaptorCurve,
    u_min: f64,
    u_max: f64,
    tol: f64,
    b: &mut BndBox,
) -> Result<()> {
    geom_bnd_lib::add_curve_range(gac, u_min, u_max, tol, b)?;
    Ok(())
}
