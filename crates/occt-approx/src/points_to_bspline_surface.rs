//! GeomAPI_PointsToBSplineSurface: a B-spline surface through or near a grid of points, by two passes of
//! Approx_BSplComputeLine (the V curves of every grid column together, then the U curves through their poles).
//! The Variational forms (Weight1/2/3, AppDef_Variational) are not ported.

use crate::app_par_curves::{Constraint, MultiBSpCurve};
use crate::bspl_compute_line::{BSplComputeLine, ParametrizationType};
use crate::error::Result;
use crate::least_square::LeastSquare;
use crate::line_tool::{MultiLine, MultiPointConstraint};
use crate::points_to_bspline::Shape;
use occt_bspl::bsplclib;
use occt_geom::BSplineSurface;
use occt_gp::Pnt;
use occt_math::Vector;

/// hasMeaningfulSpan (gp::Resolution() = DBL_MIN, squared as OCCT does)
fn has_meaningful_span(span: f64) -> bool {
    let res = f64::MIN_POSITIVE;
    span * span > res * res
}

/// The computers of both passes; OCCT sets the continuity on the first one only (the second keeps the
/// constructor's default).
fn computer(dmin: i32, dmax: i32, tol3d: f64, par: ParametrizationType, cont: Option<Shape>) -> BSplComputeLine {
    let nbit = 2;
    let use_squares = tol3d <= 1.0e-3;
    let mut c = BSplComputeLine::new(dmin, dmax, tol3d, tol3d, nbit, true, par, use_squares);
    if let Some(cont) = cont {
        c.set_continuity(cont.continuity());
    }
    c
}

/// Curve(i, Poles) of a 3D MultiBSpCurve.
fn curve_poles(c: &MultiBSpCurve, i: i32) -> Vec<[f64; 3]> {
    c.curve.curve3(i)
}

/// A MultiPointConstraint of 3D points (`MP(n, 0)` + SetPoint).
fn mpc3(points: &[[f64; 3]]) -> MultiPointConstraint {
    let mut mp = MultiPointConstraint::new(points.len() as i32, 0);
    for (k, p) in points.iter().enumerate() {
        mp.mp.set_point(k as i32 + 1, *p);
    }
    mp
}

/// BuildParameters(Line, ParType, Pars): 1-based parameters of the line's multipoints.
fn build_parameters(line: &MultiLine, par: ParametrizationType) -> Vec<f64> {
    let last_p = line.points.len();
    let nb_p3d = line.points.first().map_or(0, |m| m.mp.nb_points()) as usize;
    let mut pars = vec![0.0; last_p + 1];
    let (first_p, lp) = (1usize, last_p);
    if lp - first_p + 1 == 2 {
        pars[first_p] = 0.0;
        pars[lp] = 1.0;
    } else if par == ParametrizationType::ChordLength || par == ParametrizationType::Centripetal {
        pars[first_p] = 0.0;
        for i in first_p + 1..=lp {
            let (a, b) = (&line.points[i - 2].mp.p3, &line.points[i - 1].mp.p3);
            let mut dist = 0.0;
            for j in 0..nb_p3d {
                let (dx, dy, dz) = (a[j][0] - b[j][0], a[j][1] - b[j][1], a[j][2] - b[j][2]);
                dist += dx * dx + dy * dy + dz * dz;
            }
            dist = dist.sqrt();
            pars[i] = if par == ParametrizationType::ChordLength { pars[i - 1] + dist } else { pars[i - 1] + dist.sqrt() };
        }
        if has_meaningful_span(pars[lp]) {
            for i in first_p..=lp {
                pars[i] /= pars[lp];
            }
        } else {
            for i in first_p..=lp {
                pars[i] = (i as f64 - first_p as f64) / ((lp - first_p) as f64);
            }
        }
    } else {
        for i in first_p..=lp {
            pars[i] = (i as f64 - first_p as f64) / (lp as f64 - first_p as f64);
        }
    }
    pars
}

/// BuildPeriodicTangent: the mean of the start tangent of a fit through the first points and the end tangent of
/// a fit through the last ones (at most 9 each), per 3D curve.
fn build_periodic_tangent(line: &MultiLine, pars: &[f64]) -> Result<Vec<f64>> {
    let (firstpt, lastpt) = (1i32, line.points.len() as i32);
    let nbpoints = lastpt - firstpt + 1;
    let nnp = nbpoints.min(9);
    let nnpol = nnp;
    let lastp = lastpt.min(firstpt + nnp - 1);
    let cons = if nnp <= 4 { Constraint::PassPoint } else { Constraint::TangencyPoint };
    let nb_p3d = line.points[0].mp.nb_points();
    let nbp = (3 * nb_p3d) as usize;
    let mut v1 = vec![0.0; nbp];
    let mut v2 = vec![0.0; nbp];
    let mut p1 = Vector::new(firstpt, lastp);
    for i in firstpt..=lastp {
        p1[i] = pars[i as usize];
    }
    let mut sq1 = LeastSquare::new(line, firstpt, lastp, cons, cons, nnpol);
    sq1.perform(&p1);
    let c1 = sq1.bezier_value()?;
    for i in 1..=nb_p3d {
        let (_, d) = c1.d1_3(i, 0.0)?;
        let j = (3 * (i - 1)) as usize;
        v1[j..j + 3].copy_from_slice(&d);
    }
    let firstp = firstpt.max(lastpt - nnp + 1);
    if firstp == firstpt && lastp == lastpt {
        for i in 1..=nb_p3d {
            let (_, d) = c1.d1_3(i, 1.0)?;
            let j = (3 * (i - 1)) as usize;
            v2[j..j + 3].copy_from_slice(&d);
        }
    } else {
        let mut sq2 = LeastSquare::new(line, firstp, lastpt, cons, cons, nnpol);
        let mut p2 = Vector::new(firstp, lastpt);
        for i in firstp..=lastpt {
            p2[i] = pars[i as usize];
        }
        sq2.perform(&p2);
        let c2 = sq2.bezier_value()?;
        for i in 1..=nb_p3d {
            let (_, d) = c2.d1_3(i, 1.0)?;
            let j = (3 * (i - 1)) as usize;
            v2[j..j + 3].copy_from_slice(&d);
        }
    }
    // theTang = 0.5 * (V1 + V2)
    Ok(v1.iter().zip(&v2).map(|(a, b)| 0.5 * (a + b)).collect())
}

/// Init(Points, ParType, DegMin, DegMax, Continuity, Tol3D, thePeriodic): `points[i][j]` is Points(i + 1, j + 1)
/// (rows along U, columns along V). Tol3D <= 0 interpolates (Interpolate calls it with degrees 3, C2, -1).
pub fn approximate(points: &[Vec<[f64; 3]>], par: ParametrizationType, dmin: i32, dmax: i32, cont: Shape, tol3d: f64, periodic: bool) -> Result<BSplineSurface> {
    let rows = points.len();
    let cols = points.first().map_or(0, |r| r.len());
    let add = if periodic { 2 } else { 1 };
    let mut line = MultiLine::new(cols as i32)?;
    for j in 0..cols {
        let mut col: Vec<[f64; 3]> = (0..rows).map(|i| points[i][j]).collect();
        if periodic {
            col.push(points[0][j]);
        }
        debug_assert_eq!(col.len(), rows + add - 1);
        line.set_value(j as i32 + 1, mpc3(&col))?;
    }
    let mut comp = computer(dmin, dmax, tol3d, par, Some(cont));
    if tol3d <= 0.0 {
        comp.interpol(&line)?;
    } else {
        comp.perform(&line)?;
    }
    let the_curve = comp.value().clone();
    let vdegree = the_curve.degree();
    let nb_vpoles = the_curve.nb_poles();
    let vknots = the_curve.knots().to_vec();
    let vmults = the_curve.multiplicities().to_vec();
    let nbisosu = (rows + add - 1) as i32;
    let mut line2 = MultiLine::new(nbisosu)?;
    for i in 1..=nbisosu {
        line2.set_value(i, mpc3(&curve_poles(&the_curve, i)))?;
    }
    let mut comp2 = computer(dmin, dmax, tol3d, par, None);
    let n2 = line2.points.len();
    if tol3d <= 0.0 {
        if periodic {
            comp2.set_periodic(true);
        }
        comp2.interpol(&line2)?;
    } else {
        if periodic && n2 > 2 {
            comp2.set_periodic(true);
            let pars = build_parameters(&line2, par);
            let tang = build_periodic_tangent(&line2, &pars)?;
            for ind in [1, n2 as i32] {
                let poles = curve_poles(&the_curve, ind);
                let mut mp = mpc3(&poles);
                for j in 1..=poles.len() as i32 {
                    let k = (3 * (j - 1)) as usize;
                    mp.set_tang(j, [tang[k], tang[k + 1], tang[k + 2]])?;
                }
                line2.set_value(ind, mp)?;
            }
        }
        comp2.perform(&line2)?;
    }
    let the_curve2 = comp2.value();
    let udegree = the_curve2.degree();
    let nb_upoles = the_curve2.nb_poles() as usize;
    let nbv = nb_vpoles as usize;
    let mut grid = vec![Pnt::new(0.0, 0.0, 0.0); nb_upoles * nbv];
    for j in 1..=nbv {
        let p2 = curve_poles(the_curve2, j as i32);
        for i in 1..=nb_upoles {
            let p = p2[i - 1];
            grid[(i - 1) * nbv + (j - 1)] = Pnt::new(p[0], p[1], p[2]);
        }
    }
    let mut s = BSplineSurface::new(&grid, nbv, the_curve2.knots(), &vknots, the_curve2.multiplicities(), &vmults, udegree, vdegree, false, false)?;
    if periodic && n2 > 2 {
        s.set_u_periodic();
    }
    Ok(s)
}

/// Interpolate(Points, ParType, thePeriodic)
pub fn interpolate(points: &[Vec<[f64; 3]>], par: ParametrizationType, periodic: bool) -> Result<BSplineSurface> {
    approximate(points, par, 3, 3, Shape::C2, -1.0, periodic)
}

/// IncreaseDegree of the segment [a, a + length] to `degree`, then InsertKnots of the fit's knots: the X (or
/// Y) coordinates of the poles of a function graph, and the knots mapped onto [a, a + length].
fn linear_poles(a: f64, length: f64, c: &MultiBSpCurve) -> (Vec<f64>, Vec<f64>, Vec<i32>) {
    let degree = c.degree();
    let nk = c.knots().len();
    let temp_poles = [a, a + length];
    let temp_knots = [0., 1.];
    let temp_mults = [2, 2];
    let mut new_temp_poles = vec![0.0; (degree + 1).max(0) as usize];
    let mut new_temp_knots = [0.0; 2];
    let mut new_temp_mults = [0; 2];
    bsplclib::increase_degree(1, degree, false, 1, &temp_poles, &temp_knots, &temp_mults, &mut new_temp_poles, &mut new_temp_knots, &mut new_temp_mults);
    let mut out = vec![0.0; c.nb_poles() as usize];
    let mut knots = vec![0.0; nk];
    let mut mults = vec![0; nk];
    bsplclib::insert_knots(
        degree,
        false,
        1,
        &new_temp_poles,
        &new_temp_knots,
        &new_temp_mults,
        c.knots(),
        Some(c.multiplicities()),
        &mut out,
        &mut knots,
        &mut mults,
        occt_bspl::epsilon(1.0),
        true,
    );
    for k in knots.iter_mut() {
        *k = a + length * *k;
    }
    (out, knots, mults)
}

/// The 2D-point line of a function graph: multipoint j holds (0, z) for every curve.
fn graph_line(columns: &[Vec<f64>]) -> Result<MultiLine> {
    let mut line = MultiLine::new(columns.len() as i32)?;
    for (j, col) in columns.iter().enumerate() {
        let mut mp = MultiPointConstraint::new(0, col.len() as i32);
        for (i, z) in col.iter().enumerate() {
            mp.mp.set_point2d(i as i32 + 1, [0.0, *z]);
        }
        line.set_value(j as i32 + 1, mp)?;
    }
    Ok(line)
}

fn uniform_params(n: usize) -> Vector {
    let mut p = Vector::new(1, n as i32);
    let span = n as i32 - 1;
    for j in 1..=n as i32 {
        p[j] = if span > 0 { (j - 1) as f64 / span as f64 } else { 0.0 };
    }
    p
}

/// Init(ZPoints, X0, dX, Y0, dY, DegMin, DegMax, Continuity, Tol3D): `z[i][j]` is ZPoints(i + 1, j + 1), the
/// height above (X0 + i dX, Y0 + j dY). Tol3D <= 0 interpolates.
#[allow(clippy::too_many_arguments)]
pub fn approximate_z(z: &[Vec<f64>], x0: f64, dx: f64, y0: f64, dy: f64, dmin: i32, dmax: i32, cont: Shape, tol3d: f64) -> Result<BSplineSurface> {
    let rows = z.len();
    let cols = z.first().map_or(0, |r| r.len());
    let columns: Vec<Vec<f64>> = (0..cols).map(|j| (0..rows).map(|i| z[i][j]).collect()).collect();
    let line = graph_line(&columns)?;
    let mut comp = BSplComputeLine::with_parameters(&uniform_params(cols), dmin, dmax, tol3d, tol3d, 0, true, true);
    comp.set_continuity(cont.continuity());
    if tol3d <= 0.0 {
        comp.interpol(&line)?;
    } else {
        comp.perform(&line)?;
    }
    let the_curve = comp.value().clone();
    let vdegree = the_curve.degree();
    let nbv = the_curve.nb_poles() as usize;
    let (ypoles, vknots, vmults) = linear_poles(y0, dy * (cols as f64 - 1.0), &the_curve);
    let nbisosu = rows;
    let iso: Vec<Vec<f64>> = (1..=nbisosu as i32).map(|i| the_curve.curve.curve2(i).iter().map(|p| p[1]).collect()).collect();
    let line2 = graph_line(&iso)?;
    let mut comp2 = BSplComputeLine::with_parameters(&uniform_params(nbisosu), dmin, dmax, tol3d, tol3d, 0, true, true);
    if tol3d <= 0.0 {
        comp2.interpol(&line2)?;
    } else {
        comp2.perform(&line2)?;
    }
    let the_curve2 = comp2.value();
    let udegree = the_curve2.degree();
    let nbu = the_curve2.nb_poles() as usize;
    let (xpoles, uknots, umults) = linear_poles(x0, dx * (rows as f64 - 1.0), the_curve2);
    let mut grid = vec![Pnt::new(0.0, 0.0, 0.0); nbu * nbv];
    for j in 1..=nbv {
        let p2 = the_curve2.curve.curve2(j as i32);
        for i in 1..=nbu {
            grid[(i - 1) * nbv + (j - 1)] = Pnt::new(xpoles[i - 1], ypoles[j - 1], p2[i - 1][1]);
        }
    }
    Ok(BSplineSurface::new(&grid, nbv, &uknots, &vknots, &umults, &vmults, udegree, vdegree, false, false)?)
}

/// Interpolate(ZPoints, X0, dX, Y0, dY)
pub fn interpolate_z(z: &[Vec<f64>], x0: f64, dx: f64, y0: f64, dy: f64) -> Result<BSplineSurface> {
    approximate_z(z, x0, dx, y0, dy, 3, 3, Shape::C2, -1.0)
}
