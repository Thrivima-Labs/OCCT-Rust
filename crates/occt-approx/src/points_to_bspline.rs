//! GeomAPI_PointsToBSpline / Geom2dAPI_PointsToBSpline: a B-spline approximating points within a tolerance
//! (AppDef_BSplineCompute = Approx_BSplComputeLine on an AppDef_MultiLine of one curve).
//!
//! Not ported: the (W1, W2, W3) smoothing-criterion constructors, which go through AppDef_Variational.

use crate::app_par_curves::MultiBSpCurve;
use crate::bspl_compute_line::{Attempt, BSplComputeLine, ParametrizationType};
use crate::error::{Error, Result};
use crate::line_tool::MultiLine;
use occt_bspl::bsplclib;
use occt_geom::geom2d::BSplineCurve2d;
use occt_geom::BSplineCurve;
use occt_gp::{Pnt, Pnt2d};
use occt_math::Vector;

/// GeomAbs_Shape
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Shape {
    C0,
    G1,
    C1,
    G2,
    C2,
    C3,
    CN,
}

impl Shape {
    pub fn from_i32(v: i32) -> Shape {
        [Shape::C0, Shape::G1, Shape::C1, Shape::G2, Shape::C2, Shape::C3, Shape::CN][v.clamp(0, 6) as usize]
    }
    /// The SetContinuity value of the PointsToBSpline Init functions.
    pub(crate) fn continuity(self) -> i32 {
        match self {
            Shape::C0 => 0,
            Shape::G1 | Shape::C1 => 1,
            Shape::G2 | Shape::C2 => 2,
            _ => 3,
        }
    }
}

/// The fitted curve, before it is made a Geom curve.
#[derive(Clone, Debug, PartialEq)]
pub struct Fitted<const D: usize> {
    pub poles: Vec<[f64; D]>,
    pub knots: Vec<f64>,
    pub mults: Vec<i32>,
    pub degree: i32,
    /// The approximation's state: IsAllApproximated, IsToleranceReached, Error.
    pub all_approximated: bool,
    pub tolerance_reached: bool,
    pub error3d: f64,
    pub error2d: f64,
    /// Compute attempts in order (not part of OCCT's interface).
    pub trace: Vec<Attempt>,
}

fn line_of<const D: usize>(points: &[[f64; D]]) -> MultiLine {
    match D {
        3 => MultiLine::from_points3d(&points.iter().map(|p| [p[0], p[1], p[2]]).collect::<Vec<_>>()),
        2 => MultiLine::from_points2d(&points.iter().map(|p| [p[0], p[1]]).collect::<Vec<_>>()),
        _ => unreachable!("dimension 2 or 3"),
    }
}

fn curve_of<const D: usize>(c: &MultiBSpCurve) -> Vec<[f64; D]> {
    let mut out = Vec::new();
    for mp in &c.curve.poles {
        let mut p = [0.0; D];
        if D == 3 {
            p.copy_from_slice(&mp.p3[0][..D]);
        } else {
            p.copy_from_slice(&mp.p2[0][..D]);
        }
        out.push(p);
    }
    out
}

fn fitted<const D: usize>(comp: &BSplComputeLine, knots: Vec<f64>) -> Fitted<D> {
    let c = comp.value();
    let (e3, e2) = comp.error();
    Fitted {
        poles: curve_of::<D>(c),
        knots,
        mults: c.multiplicities().to_vec(),
        degree: c.degree(),
        all_approximated: comp.is_all_approximated(),
        tolerance_reached: comp.is_tolerance_reached(),
        error3d: e3,
        error2d: e2,
        trace: comp.trace.clone(),
    }
}

/// Init(Points, ParType, DegMin, DegMax, Continuity, Tol): `tol` is Tol3D for 3D points, Tol2D for 2D points.
pub fn approximate<const D: usize>(points: &[[f64; D]], par_type: ParametrizationType, deg_min: i32, deg_max: i32, continuity: Shape, tol: f64) -> Result<Fitted<D>> {
    let nbit = 2;
    let use_squares = tol <= 1.0e-3;
    let (t3, t2) = if D == 3 { (tol, 0.0) } else { (0.0, tol) };
    let mut comp = BSplComputeLine::new(deg_min, deg_max, t3, t2, nbit, true, par_type, use_squares);
    comp.set_continuity(continuity.continuity());
    comp.perform(&line_of(points))?;
    let k = comp.value().knots().to_vec();
    Ok(fitted(&comp, k))
}

/// Init(Points, Params, DegMin, DegMax, Continuity, Tol): None when the parameter span is not meaningful
/// (IsDone false); Standard_OutOfRange when the lengths differ. GeomAPI maps the knots back onto the given
/// parameter range; Geom2dAPI keeps them on [0, 1] (as OCCT does).
pub fn approximate_with_parameters<const D: usize>(points: &[[f64; D]], params: &[f64], deg_min: i32, deg_max: i32, continuity: Shape, tol: f64) -> Result<Option<Fitted<D>>> {
    if params.len() != points.len() {
        return Err(Error::OutOfRange("GeomAPI_PointsToBSpline::Init() - invalid input"));
    }
    let nbp = params.len() as i32;
    let mut the_params = Vector::new(1, nbp);
    the_params[1] = 0.;
    the_params[nbp] = 1.;
    let uf = params[0];
    let ul = params[params.len() - 1] - uf;
    // hasMeaningfulSpan: gp::Resolution() = DBL_MIN
    let res = f64::MIN_POSITIVE;
    if ul * ul <= res * res {
        return Ok(None);
    }
    for i in 2..nbp {
        the_params[i] = (params[(i - 1) as usize] - uf) / ul;
    }
    let (t3, t2) = if D == 3 { (tol, 0.0) } else { (0.0, tol) };
    let mut comp = BSplComputeLine::new(deg_min, deg_max, t3, t2, 0, true, ParametrizationType::IsoParametric, true);
    comp.set_parameters(&the_params);
    comp.set_continuity(continuity.continuity());
    comp.perform(&line_of(points))?;
    let mut knots = comp.value().knots().to_vec();
    if D == 3 {
        bsplclib::reparametrize(params[0], params[params.len() - 1], &mut knots);
    }
    Ok(Some(fitted(&comp, knots)))
}

/// Geom2dAPI_PointsToBSpline::Init(YValues, X0, DX, DegMin, DegMax, Continuity, Tol2D): the graph of a function
/// sampled at X0 + i·DX; the X coordinates of the poles are the degree-elevated, knot-refined line.
pub fn approximate_values(yvalues: &[f64], x0: f64, dx: f64, deg_min: i32, deg_max: i32, continuity: Shape, tol2d: f64) -> Result<Fitted<2>> {
    let (lower, upper) = (1i32, yvalues.len() as i32);
    let n = yvalues.len();
    let length = dx * (upper - lower) as f64;
    let a_denominator = x0 + length;
    let a_param_span = upper - lower;
    let res = f64::MIN_POSITIVE;
    let mut param = Vector::new(lower, upper);
    let mut points = vec![[0.0; 2]; n];
    for i in lower..=upper {
        if a_denominator * a_denominator > res * res {
            param[i] = (x0 + (i - lower) as f64 * dx) / a_denominator;
        } else {
            param[i] = if a_param_span > 0 { (i - lower) as f64 / a_param_span as f64 } else { 0.0 };
        }
        points[(i - 1) as usize] = [0.0, yvalues[(i - 1) as usize]];
    }
    let mut comp = BSplComputeLine::with_parameters(&param, deg_min, deg_max, 0.0, tol2d, 0, true, true);
    comp.set_continuity(continuity.continuity());
    comp.perform(&line_of(&points))?;
    let c = comp.value().clone();
    let degree = c.degree();
    let mut poles = curve_of::<2>(&c);
    let nk = c.knots().len();
    let temp_poles = [x0, x0 + length];
    let temp_knots = [0., 1.];
    let temp_mults = [2, 2];
    let mut new_temp_poles = vec![0.0; (degree + 1).max(0) as usize];
    let mut new_temp_knots = [0.0; 2];
    let mut new_temp_mults = [0; 2];
    bsplclib::increase_degree(1, degree, false, 1, &temp_poles, &temp_knots, &temp_mults, &mut new_temp_poles, &mut new_temp_knots, &mut new_temp_mults);
    let mut xpoles = vec![0.0; poles.len()];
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
        &mut xpoles,
        &mut knots,
        &mut mults,
        occt_bspl::epsilon(1.0),
        true,
    );
    for k in knots.iter_mut() {
        *k = x0 + length * *k;
    }
    for (p, x) in poles.iter_mut().zip(&xpoles) {
        p[0] = *x;
    }
    let (e3, e2) = comp.error();
    Ok(Fitted {
        poles,
        knots,
        mults,
        degree,
        all_approximated: comp.is_all_approximated(),
        tolerance_reached: comp.is_tolerance_reached(),
        error3d: e3,
        error2d: e2,
        trace: comp.trace.clone(),
    })
}

/// The Geom_BSplineCurve OCCT builds from a fit (Standard_ConstructionError and friends become Err).
pub fn curve3d(f: &Fitted<3>) -> Result<BSplineCurve> {
    Ok(BSplineCurve::new(f.poles.iter().map(|p| Pnt::new(p[0], p[1], p[2])).collect(), f.knots.clone(), f.mults.clone(), f.degree, false)?)
}

/// The Geom2d_BSplineCurve OCCT builds from a fit.
pub fn curve2d(f: &Fitted<2>) -> Result<BSplineCurve2d> {
    Ok(BSplineCurve2d::new(f.poles.iter().map(|p| Pnt2d::new(p[0], p[1])).collect(), f.knots.clone(), f.mults.clone(), f.degree, false)?)
}
