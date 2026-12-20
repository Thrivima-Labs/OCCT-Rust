//! Private helpers ported from lower OCCT layers that are not yet exposed by
//! finished crates (recorded as follow-ups in `docs/occt-inttools.md`):
//! - `find_valid_range`: `BRepLib_1.cxx` (`BRepLib::FindValidRange`)
//! - `gce_make_circ_3p`: `gce_MakeCirc.cxx` (`gce_MakeCirc(P1, P2, P3)`)
//! - `cmin` / `cmax` matching C++ `std::min` / `std::max` NaN semantics.

use occt_brepadaptor::CurveAdaptor;
use occt_extrema2::ext_elc::ExtElC;
use occt_geom::{CurveType, GeomAdaptorCurve};
use occt_gp::{gp, precision, Ax1, Ax2, Circ, Dir, Lin, Pnt, Vec3, XYZ};

#[inline]
pub(crate) fn cmin(a: f64, b: f64) -> f64 {
    if b < a { b } else { a }
}

#[inline]
pub(crate) fn cmax(a: f64, b: f64) -> f64 {
    if a < b { b } else { a }
}

#[inline]
pub(crate) fn dir_nc(x: f64, y: f64, z: f64) -> Dir {
    Dir::from_xyz_unchecked(XYZ::new(x, y, z))
}

/// Port of `gce_MakeCirc(P1, P2, P3)` from `gce_MakeCirc.cxx`.
/// Returns `Ok(circ)` on `gce_Done`, or `Err(status)` where status is:
/// - 1: `gce_ConfusedPoints`
/// - 2: `gce_ColinearPoints`
/// - 3: `gce_IntersectionError`
pub(crate) fn gce_make_circ_3p(p1: &Pnt, p2: &Pnt, p3: &Pnt) -> std::result::Result<Circ, i32> {
    let a_resolution = gp::resolution();
    let dist1 = p1.distance(p2);
    let dist2 = p1.distance(p3);
    let dist3 = p2.distance(p3);
    if dist1 < a_resolution && dist2 < a_resolution && dist3 < a_resolution {
        let ax2 = Ax2::new(*p1, dir_nc(1.0, 0.0, 0.0), dir_nc(0.0, 0.0, 1.0))
            .unwrap_or_else(|_| Ax2::default());
        return Circ::new(ax2, 0.0).map_err(|_| 3);
    }
    if dist1 < a_resolution || dist2 < a_resolution {
        return Err(1); // gce_ConfusedPoints
    }
    let (x1, y1, z1) = p1.coord();
    let (x2, y2, z2) = p2.coord();
    let (x3, y3, z3) = p3.coord();
    let mut dir1 = Dir::new(x2 - x1, y2 - y1, z2 - z1).map_err(|_| 2)?;
    let vdir2 = Vec3::new(x3 - x2, y3 - y2, z3 - z2);
    let an_ax1 = Ax1::new(*p1, dir1);
    let a_l12 = Lin::new(an_ax1);
    if a_l12.distance(p3) < a_resolution {
        return Err(2); // gce_ColinearPoints
    }
    let vdir1 = Vec3::from_dir(&dir1);
    let vdir3 = vdir1.crossed(&vdir2);
    if vdir3.square_magnitude() < a_resolution {
        return Err(2); // gce_ColinearPoints
    }
    let dir3 = Dir::from_vec(vdir3).map_err(|_| 2)?;
    let d1 = dir1.crossed(&dir3).map_err(|_| 3)?;
    let l1 = Lin::new(Ax1::new(Pnt::from_xyz((p1.xyz() + p2.xyz()).divided(2.0)), d1));
    let d2 = vdir2.crossed(&Vec3::from_dir(&dir3));
    let d2 = Dir::from_vec(d2).map_err(|_| 3)?;
    let l2 = Lin::new(Ax1::new(Pnt::from_xyz((p3.xyz() + p2.xyz()).divided(2.0)), d2));

    let distmin = ExtElC::lin_lin(&l1, &l2);
    if !distmin.done || distmin.parallel || distmin.pts.is_empty() {
        return Err(3); // gce_IntersectionError
    }
    let mut the_dist = f64::MAX;
    let mut p_int = Pnt::default();
    for (i, (pon1, pon2)) in distmin.pts.iter().enumerate() {
        if distmin.sq[i] < the_dist {
            the_dist = distmin.sq[i];
            p_int = Pnt::from_xyz((pon1.value().xyz() + pon2.value().xyz()).divided(2.0));
        }
    }
    let d_1 = p1.distance(&p_int);
    let d_2 = p2.distance(&p_int);
    let d_3 = p3.distance(&p_int);
    let (px, py, pz) = p_int.coord();
    if d_1 < a_resolution {
        let ax2 = Ax2::new(p_int, dir_nc(1.0, 0.0, 0.0), dir_nc(0.0, 0.0, 1.0))
            .unwrap_or_else(|_| Ax2::default());
        return Circ::new(ax2, 0.0).map_err(|_| 3);
    }
    dir1 = Dir::new(x1 - px, y1 - py, z1 - pz).map_err(|_| 3)?;
    let ax2 = Ax2::new(p_int, dir3, dir1).map_err(|_| 3)?;
    Circ::new(ax2, (d_1 + d_2 + d_3) / 3.0).map_err(|_| 3)
}

/// Port of `findNearestValidPoint` from `BRepLib_1.cxx`.
#[allow(clippy::too_many_arguments)]
fn find_nearest_valid_point(
    curve: &CurveAdaptor,
    the_first: f64,
    the_last: f64,
    is_first: bool,
    vert_pnt: &Pnt,
    the_tol: f64,
    the_eps: f64,
) -> Option<f64> {
    let (a_start_u, an_end_u) = if is_first {
        (the_first, the_last)
    } else {
        (the_last, the_first)
    };
    let mut a_p = curve.value(a_start_u).ok()?;
    let a_sq_tol = the_tol * the_tol;
    if a_p.square_distance(vert_pnt) > a_sq_tol {
        return None;
    }

    let mut a_step = curve.resolution(the_tol).ok()? * 1.01;
    if a_step < the_eps {
        a_step = the_eps;
    }
    let mut a_d1_mag = 0.0;
    let mut a_type = curve.get_type();
    if a_type == CurveType::OffsetCurve {
        if let CurveAdaptor::Geom(g) = curve {
            if let Ok(off) = g.offset_curve() {
                let base = off.basis_curve().clone();
                if let Ok(gac) = GeomAdaptorCurve::new(&base) {
                    a_type = gac.get_type();
                }
            }
        } else if let CurveAdaptor::BRep(b) = curve {
            if let Ok(off) = b.offset_curve() {
                let base = off.basis_curve().clone();
                if let Ok(gac) = GeomAdaptorCurve::new(&base) {
                    a_type = gac.get_type();
                }
            }
        }
    }
    if a_type == CurveType::BezierCurve || a_type == CurveType::BSplineCurve {
        let r1 = curve.resolution(1.0).ok()?;
        a_d1_mag = 1.0 / r1 * 0.01;
        a_d1_mag *= a_d1_mag;
    }
    if !is_first {
        a_step = -a_step;
    }
    let mut is_out = false;
    let mut an_u_in = a_start_u;
    let mut an_u_out = an_u_in;
    while !is_out {
        an_u_in = an_u_out;
        an_u_out += a_step;
        if (is_first && an_u_out > an_end_u) || (!is_first && an_u_out < an_end_u) {
            a_p = curve.value(an_end_u).ok()?;
            is_out = a_p.square_distance(vert_pnt) > a_sq_tol;
            if !is_out {
                return None;
            }
            an_u_out = an_end_u;
            break;
        }
        if a_d1_mag > 0.0 {
            let mut a_step_local = a_step;
            loop {
                let d1r = curve.d1(an_u_out).ok()?;
                a_p = d1r.p;
                is_out = a_p.square_distance(vert_pnt) > a_sq_tol;
                if !is_out && d1r.d1.square_magnitude() < a_d1_mag {
                    a_step_local *= 2.0;
                    an_u_out += a_step_local;
                    if (is_first && an_u_out < an_end_u) || (!is_first && an_u_out > an_end_u) {
                        continue;
                    }
                    an_u_out = an_end_u;
                    a_p = curve.value(an_u_out).ok()?;
                    is_out = a_p.square_distance(vert_pnt) > a_sq_tol;
                    if !is_out {
                        return None;
                    }
                }
                break;
            }
        } else {
            a_p = curve.value(an_u_out).ok()?;
        }
        if !is_out {
            is_out = a_p.square_distance(vert_pnt) > a_sq_tol;
        }
    }

    let mut a_delta = (an_u_out - an_u_in).abs();
    while a_delta > the_eps {
        let a_mid_u = (an_u_in + an_u_out) * 0.5;
        a_p = curve.value(a_mid_u).ok()?;
        is_out = a_p.square_distance(vert_pnt) > a_sq_tol;
        if is_out {
            an_u_out = a_mid_u;
        } else {
            an_u_in = a_mid_u;
        }
        a_delta = (an_u_out - an_u_in).abs();
    }
    Some((an_u_in + an_u_out) * 0.5)
}

/// Port of `BRepLib::FindValidRange` from `BRepLib_1.cxx`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn find_valid_range(
    curve: &CurveAdaptor,
    tol_e: f64,
    par_v1: f64,
    pnt_v1: &Pnt,
    tol_v1: f64,
    par_v2: f64,
    pnt_v2: &Pnt,
    tol_v2: f64,
) -> Option<(f64, f64)> {
    if par_v2 - par_v1 < precision::p_confusion() {
        return None;
    }
    let is_inf_v1 = precision::is_infinite(par_v1);
    let is_inf_v2 = precision::is_infinite(par_v2);
    let mut max_par = 0.0;
    if !is_inf_v1 {
        max_par = par_v1.abs();
    }
    if !is_inf_v2 {
        max_par = cmax(max_par, par_v2.abs());
    }
    let res = curve.resolution(tol_e).unwrap_or(0.0);
    let an_eps = cmax(cmax(res * 0.1, occt_bspl::epsilon(max_par)), precision::p_confusion());

    let the_first = if is_inf_v1 {
        par_v1
    } else {
        let f = find_nearest_valid_point(curve, par_v1, par_v2, true, pnt_v1, tol_v1, an_eps)?;
        if par_v2 - f < an_eps {
            return None;
        }
        f
    };

    let the_last = if is_inf_v2 {
        par_v2
    } else {
        let l = find_nearest_valid_point(curve, par_v1, par_v2, false, pnt_v2, tol_v2, an_eps)?;
        if l - par_v1 < an_eps {
            return None;
        }
        l
    };

    if the_first > the_last {
        return None;
    }
    Some((the_first, the_last))
}
