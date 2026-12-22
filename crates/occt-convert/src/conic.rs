//! Convert_ConicToBSplineCurve and its conic converters (Circle, Ellipse, Hyperbola, Parabola), with
//! Convert_ParameterisationType and the polynomial approximation of the circle
//! (TKMath/Convert: Convert_ConicToBSplineCurve.cxx, Convert_CircleToBSplineCurve.cxx,
//! Convert_EllipseToBSplineCurve.cxx, Convert_HyperbolaToBSplineCurve.cxx, Convert_ParabolaToBSplineCurve.cxx,
//! Convert_PolynomialCosAndSin.cxx, Convert_ParameterisationType.hxx).
//!
//! OCCT's 1-based arrays are `Vec`s; accessors that take an index (`pole`, `weight`, `knot`, `multiplicity`)
//! keep OCCT's 1-based index and its Standard_OutOfRange.

use crate::trig::{cos1, sin_cos};
use occt_bspl::{bsplclib, plib};
use occt_geom::{Error, Result};
use occt_gp::{gp2d, precision, Circ2d, Elips2d, Hypr2d, Parab2d, Pnt2d, Trsf2d, XY};
use std::f64::consts::PI;

/// Convert_ParameterisationType: how a circle or ellipse is parametrised as a rational B-spline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ParameterisationType {
    /// Quadratic arcs, as many as needed (one per 1.2 * delta / PI, plus one).
    TgtThetaOver2,
    /// One quadratic arc (delta < 0.9999 PI).
    TgtThetaOver2_1,
    /// Two quadratic arcs (delta < 1.9999 PI).
    TgtThetaOver2_2,
    /// Three quadratic arcs.
    TgtThetaOver2_3,
    /// Four quadratic arcs.
    TgtThetaOver2_4,
    /// Degree 6, one span, angle-like parametrisation.
    QuasiAngular,
    /// Degree 4, two spans, C1.
    RationalC1,
    /// Polynomial (non-rational) approximation of degree 7.
    Polynomial,
}

impl ParameterisationType {
    /// The value from OCCT's enum order (0 = TgtThetaOver2 .. 7 = Polynomial).
    pub fn from_index(i: i32) -> Option<Self> {
        use ParameterisationType::*;
        Some(match i {
            0 => TgtThetaOver2,
            1 => TgtThetaOver2_1,
            2 => TgtThetaOver2_2,
            3 => TgtThetaOver2_3,
            4 => TgtThetaOver2_4,
            5 => QuasiAngular,
            6 => RationalC1,
            7 => Polynomial,
            _ => return None,
        })
    }
}

/// The result of Convert_ConicToBSplineCurve::BuildCosAndSin: a rational B-spline of (cos, sin), as
/// numerators over a denominator (the weights).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CosAndSin {
    pub cos_numerator: Vec<f64>,
    pub sin_numerator: Vec<f64>,
    pub denominator: Vec<f64>,
    pub degree: i32,
    pub knots: Vec<f64>,
    pub mults: Vec<i32>,
}

/// Convert_ConicToBSplineCurve: the 2D B-spline of a conic (poles in the conic's plane), built by the
/// converters [`ConicToBSplineCurve::circle`], `ellipse`, `hyperbola`, `parabola` and their arc forms.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ConicToBSplineCurve {
    pub poles: Vec<Pnt2d>,
    pub weights: Vec<f64>,
    pub knots: Vec<f64>,
    pub mults: Vec<i32>,
    pub degree: i32,
    pub periodic: bool,
}

#[inline]
fn check_index(i: i32, len: usize, what: &'static str) -> Result<usize> {
    if i < 1 || i as usize > len {
        Err(Error::OutOfRange(what))
    } else {
        Ok(i as usize - 1)
    }
}

impl ConicToBSplineCurve {
    pub fn degree(&self) -> i32 {
        self.degree
    }
    pub fn nb_poles(&self) -> i32 {
        self.poles.len() as i32
    }
    pub fn nb_knots(&self) -> i32 {
        self.knots.len() as i32
    }
    pub fn is_periodic(&self) -> bool {
        self.periodic
    }
    pub fn pole(&self, i: i32) -> Result<Pnt2d> {
        Ok(self.poles[check_index(i, self.poles.len(), "Convert_ConicToBSplineCurve::Pole: Index out of range")?])
    }
    pub fn weight(&self, i: i32) -> Result<f64> {
        Ok(self.weights[check_index(i, self.poles.len(), "Convert_ConicToBSplineCurve::Weight: Index out of range")?])
    }
    pub fn knot(&self, i: i32) -> Result<f64> {
        Ok(self.knots[check_index(i, self.knots.len(), "Convert_ConicToBSplineCurve::Knot: Index out of range")?])
    }
    pub fn multiplicity(&self, i: i32) -> Result<i32> {
        Ok(self.mults[check_index(i, self.knots.len(), "Convert_ConicToBSplineCurve::Multiplicity: Index out of range")?])
    }

    /// Convert_CircleToBSplineCurve(C, Parameterisation): the whole circle. TgtThetaOver2 and RationalC1 give a
    /// periodic curve, the others a non-periodic one over [0, 2PI].
    pub fn circle(c: &Circ2d, p: ParameterisationType) -> Result<Self> {
        Self::full_conic(c.x_axis(), c.y_axis(), c.radius(), c.radius(), p)
    }

    /// Convert_CircleToBSplineCurve(C, U1, U2, Parameterisation): the arc [U1, U2]. Standard_DomainError when
    /// U2 - U1 is not in ]0, 2PI + PConfusion].
    pub fn circle_arc(c: &Circ2d, u1: f64, u2: f64, p: ParameterisationType) -> Result<Self> {
        let delta = u2 - u1;
        let eps = precision::p_confusion();
        if (delta > (2. * PI + eps)) || (delta <= 0.0e0) {
            return Err(Error::Domain("Convert_CircleToBSplineCurve"));
        }
        Self::arc_conic(c.x_axis(), c.y_axis(), c.radius(), c.radius(), u1, u2, p)
    }

    /// Convert_EllipseToBSplineCurve(E, Parameterisation).
    pub fn ellipse(e: &Elips2d, p: ParameterisationType) -> Result<Self> {
        Self::full_conic(e.x_axis(), e.y_axis(), e.major_radius(), e.minor_radius(), p)
    }

    /// Convert_EllipseToBSplineCurve(E, U1, U2, Parameterisation). The Standard_DomainError on the range
    /// (compiled out of release OCCT) is raised.
    pub fn ellipse_arc(e: &Elips2d, u1: f64, u2: f64, p: ParameterisationType) -> Result<Self> {
        let tol = precision::p_confusion();
        let delta = u2 - u1;
        if (delta > (2. * PI + tol)) || (delta <= 0.0e0) {
            return Err(Error::Domain("Convert_EllipseToBSplineCurve"));
        }
        Self::arc_conic(e.x_axis(), e.y_axis(), e.major_radius(), e.minor_radius(), u1, u2, p)
    }

    fn full_conic(xa: gp2d::Ax2d, ya: gp2d::Ax2d, r_maj: f64, r_min: f64, p: ParameterisationType) -> Result<Self> {
        use ParameterisationType::*;
        let mut me = ConicToBSplineCurve::default();
        let cs = if p != TgtThetaOver2 && p != RationalC1 {
            me.periodic = false;
            build_cos_and_sin_range(p, 0., 2. * PI)?
        } else {
            me.periodic = true;
            build_cos_and_sin(p)?
        };
        me.fill(xa, ya, r_maj, r_min, cs);
        Ok(me)
    }

    fn arc_conic(xa: gp2d::Ax2d, ya: gp2d::Ax2d, r_maj: f64, r_min: f64, u1: f64, u2: f64, p: ParameterisationType) -> Result<Self> {
        let mut me = ConicToBSplineCurve { periodic: false, ..Default::default() };
        let cs = build_cos_and_sin_range(p, u1, u2)?;
        me.fill(xa, ya, r_maj, r_min, cs);
        Ok(me)
    }

    fn fill(&mut self, xa: gp2d::Ax2d, ya: gp2d::Ax2d, r_maj: f64, r_min: f64, cs: CosAndSin) {
        let ox = *xa.direction();
        let oy = *ya.direction();
        let mut trsf = Trsf2d::default();
        trsf.set_transformation(&xa, &gp2d::OX2D);
        let value = if ox.x() * oy.y() - ox.y() * oy.x() > 0.0e0 { r_min } else { -r_min };
        self.poles = (0..cs.cos_numerator.len())
            .map(|ii| {
                let mut p = Pnt2d::new(r_maj * cs.cos_numerator[ii], value * cs.sin_numerator[ii]);
                p.transform(&trsf);
                p
            })
            .collect();
        self.weights = cs.denominator;
        self.degree = cs.degree;
        self.knots = cs.knots;
        self.mults = cs.mults;
    }

    /// Convert_HyperbolaToBSplineCurve(H, U1, U2): an exact rational quadratic arc. The Standard_DomainError
    /// for |U2 - U1| < Epsilon(0) (compiled out of release OCCT) is raised.
    pub fn hyperbola(h: &Hypr2d, u1: f64, u2: f64) -> Result<Self> {
        if (u2 - u1).abs() < occt_bspl::epsilon(0.) {
            return Err(Error::Domain("Convert_HyperbolaToBSplineCurve"));
        }
        let uf = u1.min(u2);
        let ul = u1.max(u2);
        let r = h.major_radius();
        let rr = h.minor_radius();
        let ox = *h.axis().x_direction();
        let oy = *h.axis().y_direction();
        let s = if ox.x() * oy.y() - ox.y() * oy.x() > 0. { 1. } else { -1. };
        let weights = vec![1., occt_libm::cosh((ul - uf) / 2.), 1.];
        let delta = occt_libm::sinh(ul - uf);
        let x = r * (occt_libm::sinh(ul) - occt_libm::sinh(uf)) / delta;
        let y = s * rr * (occt_libm::cosh(ul) - occt_libm::cosh(uf)) / delta;
        let mut poles = vec![
            Pnt2d::new(r * occt_libm::cosh(uf), s * rr * occt_libm::sinh(uf)),
            Pnt2d::new(x, y),
            Pnt2d::new(r * occt_libm::cosh(ul), s * rr * occt_libm::sinh(ul)),
        ];
        let mut trsf = Trsf2d::default();
        trsf.set_transformation(&h.axis().x_axis(), &gp2d::OX2D);
        for p in &mut poles {
            p.transform(&trsf);
        }
        Ok(ConicToBSplineCurve { poles, weights, knots: vec![uf, ul], mults: vec![3, 3], degree: 2, periodic: false })
    }

    /// Convert_ParabolaToBSplineCurve(Prb, U1, U2): an exact quadratic arc. The Standard_DomainError for
    /// |U2 - U1| < Epsilon(0) (compiled out of release OCCT) is raised.
    pub fn parabola(prb: &Parab2d, u1: f64, u2: f64) -> Result<Self> {
        if (u2 - u1).abs() < occt_bspl::epsilon(0.) {
            return Err(Error::Domain("Convert_ParabolaToBSplineCurve"));
        }
        let uf = u1.min(u2);
        let ul = u1.max(u2);
        let p = prb.parameter();
        let ox = *prb.axis().x_direction();
        let oy = *prb.axis().y_direction();
        let s = if ox.x() * oy.y() - ox.y() * oy.x() > 0. { 1. } else { -1. };
        let mut poles = vec![
            Pnt2d::new((uf * uf) / (2. * p), s * uf),
            Pnt2d::new((uf * ul) / (2. * p), s * (uf + ul) / 2.),
            Pnt2d::new((ul * ul) / (2. * p), s * ul),
        ];
        let mut trsf = Trsf2d::default();
        trsf.set_transformation(&prb.axis().x_axis(), &gp2d::OX2D);
        for q in &mut poles {
            q.transform(&trsf);
        }
        Ok(ConicToBSplineCurve { poles, weights: vec![1., 1., 1.], knots: vec![uf, ul], mults: vec![3, 3], degree: 2, periodic: false })
    }
}

/// Convert_CosAndSinEvalFunction for RationalC1: a quadratic 2D B-spline.
fn cos_and_sin_rational_c1(parameter: f64, eval_degree: i32, eval_poles: &[[f64; 2]], eval_knots: &[f64], eval_mults: &[i32]) -> Result<[f64; 2]> {
    Ok(bsplclib::d0::<[f64; 2], 2>(parameter, 0, eval_degree, false, eval_poles, None, eval_knots, Some(eval_mults))?)
}

/// Convert_CosAndSinEvalFunction for QuasiAngular: a cubic 2D polynomial in Parameter / 2.
fn cos_and_sin_quasi_angular(parameter: f64, eval_degree: i32, eval_poles: &[[f64; 2]]) -> [f64; 2] {
    let mut coeffs = [0.0f64; 8];
    for (i, p) in eval_poles.iter().enumerate() {
        coeffs[2 * i] = p[0];
        coeffs[2 * i + 1] = p[1];
    }
    let param = parameter * 0.5e0;
    let mut result = [0.0; 2];
    plib::no_derivative_eval_polynomial(param, eval_degree, 2, eval_degree << 1, &coeffs, &mut result);
    result
}

/// AlgorithmicCosAndSin: interpolates (s^2 - c^2, 2sc, s^2 + c^2) of the evaluator at the Schoenberg points.
fn algorithmic_cos_and_sin(
    degree: i32,
    flat_knots: &[f64],
    eval: &dyn Fn(f64) -> Result<[f64; 2]>,
    cos_numerator: &mut [f64],
    sin_numerator: &mut [f64],
    denominator: &mut [f64],
) -> Result<()> {
    let order = degree + 1;
    let num_poles = flat_knots.len() as i32 - order;
    if num_poles as usize != cos_numerator.len() || num_poles as usize != sin_numerator.len() || num_poles as usize != denominator.len() {
        return Err(Error::Construction("AlgorithmicCosAndSin"));
    }
    let n = num_poles as usize;
    let mut parameters = vec![0.0; n];
    let mut poles_array = vec![[0.0f64; 3]; n];
    let contact_order_array = vec![0i32; n];
    bsplclib::build_schoenberg_points(degree, flat_knots, &mut parameters);
    for ii in 0..n {
        let result = eval(parameters[ii])?;
        poles_array[ii][0] = result[1] * result[1] - result[0] * result[0];
        poles_array[ii][1] = 2.0e0 * result[1] * result[0];
        poles_array[ii][2] = result[1] * result[1] + result[0] * result[0];
    }
    bsplclib::interpolate_poles::<[f64; 3], 3>(degree, flat_knots, &parameters, &contact_order_array, &mut poles_array)?;
    for ii in 0..n {
        let inverse = 1.0e0 / poles_array[ii][2];
        cos_numerator[ii] = poles_array[ii][0] * inverse;
        sin_numerator[ii] = poles_array[ii][1] * inverse;
        denominator[ii] = poles_array[ii][2];
    }
    Ok(())
}

/// Convert_ConicToBSplineCurve::BuildCosAndSin(Parameterisation, UFirst, ULast, ...): cos and sin over
/// [UFirst, ULast] as a rational B-spline. Standard_ConstructionError for TgtThetaOver2_1 over more than
/// 0.9999 PI and TgtThetaOver2_2 over more than 1.9999 PI.
pub fn build_cos_and_sin_range(parameterisation: ParameterisationType, u_first: f64, u_last: f64) -> Result<CosAndSin> {
    use ParameterisationType::*;
    let delta = u_last - u_first;
    let mut num_poles: i32 = 0;
    let mut num_knots: i32 = 1;
    let num_spans: i32;
    let mut order: i32 = 0;
    let mut degree: i32 = 0;
    let mut tgt_theta_flag = false;
    let mut alpha = 0.0;
    match parameterisation {
        TgtThetaOver2 => {
            num_spans = (1.2 * delta / PI).trunc() as i32 + 1;
            tgt_theta_flag = true;
        }
        TgtThetaOver2_1 => {
            num_spans = 1;
            if delta > 0.9999 * PI {
                return Err(Error::Construction("Convert_ConicToBSplineCurve::BuildCosAndSin"));
            }
            tgt_theta_flag = true;
        }
        TgtThetaOver2_2 => {
            num_spans = 2;
            if delta > 1.9999 * PI {
                return Err(Error::Construction("Convert_ConicToBSplineCurve::BuildCosAndSin"));
            }
            tgt_theta_flag = true;
        }
        TgtThetaOver2_3 => {
            num_spans = 3;
            tgt_theta_flag = true;
        }
        TgtThetaOver2_4 => {
            num_spans = 4;
            tgt_theta_flag = true;
        }
        QuasiAngular => {
            num_poles = 7;
            degree = 6;
            num_spans = 1;
            num_knots = 2;
            order = degree + 1;
        }
        RationalC1 => {
            degree = 4;
            order = degree + 1;
            num_poles = 8;
            num_knots = 3;
            num_spans = 2;
        }
        Polynomial => {
            degree = 7;
            num_poles = 8;
            num_knots = 2;
            num_spans = 1;
        }
    }
    if tgt_theta_flag {
        alpha = delta / (2.0e0 * num_spans as f64);
        degree = 2;
        num_poles = 2 * num_spans + 1;
    }
    let np = num_poles.max(0) as usize;
    let nk = (num_spans + 1).max(0) as usize;
    let mut out = CosAndSin {
        cos_numerator: vec![0.0; np],
        sin_numerator: vec![0.0; np],
        denominator: vec![0.0; np],
        degree,
        knots: vec![0.0; nk],
        mults: vec![0; nk],
    };
    if tgt_theta_flag {
        let mut param = u_first;
        let (s, c) = sin_cos(u_first);
        out.cos_numerator[0] = c;
        out.sin_numerator[0] = s;
        out.denominator[0] = 1.0e0;
        out.knots[0] = param;
        out.mults[0] = degree + 1;
        let direct = cos1(alpha);
        let inverse = 1.0e0 / direct;
        for ii in 1..=num_spans as usize {
            let (s1, c1) = sin_cos(param + alpha);
            out.cos_numerator[2 * ii - 1] = inverse * c1;
            out.sin_numerator[2 * ii - 1] = inverse * s1;
            out.denominator[2 * ii - 1] = direct;
            let (s2, c2) = sin_cos(param + 2. * alpha);
            out.cos_numerator[2 * ii] = c2;
            out.sin_numerator[2 * ii] = s2;
            out.denominator[2 * ii] = 1.0e0;
            out.knots[ii] = param + 2. * alpha;
            out.mults[ii] = 2;
            param += 2. * alpha;
        }
        out.mults[num_spans as usize] = degree + 1;
    } else if parameterisation != Polynomial {
        alpha = u_last - u_first;
        alpha *= 0.5e0;
        let mut beta = u_last + u_first;
        beta *= 0.5e0;
        let (sin_beta, cos_beta) = sin_cos(beta);
        let num_flat_knots = (num_poles + order) as usize;
        let mut flat_knots = vec![0.0; num_flat_knots];
        let mut temp_poles = [[0.0f64; 2]; 4];
        let mut temp_knots = [0.0f64; 3];
        let mut temp_mults = [0i32; 3];
        let temp_degree;
        for ii in 1..=order as usize {
            flat_knots[ii - 1] = -alpha;
            flat_knots[ii - 1 + num_poles as usize] = alpha;
        }
        out.knots[0] = u_first;
        out.knots[num_knots as usize - 1] = u_last;
        out.mults[0] = order;
        out.mults[num_knots as usize - 1] = order;
        let quasi = parameterisation == QuasiAngular;
        if quasi {
            let alpha_2 = alpha * 0.5e0;
            let mut p_param = -1.0e0 / (alpha_2 * alpha_2);
            if alpha_2 < PI * 0.5e0 {
                if alpha_2 < 1.0e-7 {
                    p_param = -6.0 / 15.0;
                } else {
                    let tan_alpha_2 = alpha_2.tan();
                    let mut value1 = 3.0e0 * (tan_alpha_2 - alpha_2);
                    value1 = alpha_2 / value1;
                    p_param += value1;
                }
            }
            let q_param = (1.0e0 / 3.0e0) + p_param;
            temp_degree = 3;
            temp_poles[0][0] = 0.0e0;
            temp_poles[1][0] = 1.0e0;
            temp_poles[2][0] = 0.0e0;
            temp_poles[3][0] = q_param;
            temp_poles[0][1] = 1.0e0;
            temp_poles[1][1] = 0.0e0;
            temp_poles[2][1] = p_param;
            temp_poles[3][1] = 0.0e0;
        } else {
            // RationalC1
            for ii in (order + 1)..=num_poles {
                flat_knots[ii as usize - 1] = 0.0e0;
            }
            out.knots[1] = u_first + alpha;
            out.mults[1] = degree - 1;
            temp_degree = 2;
            let alpha_2 = alpha * 0.5e0;
            let alpha_4 = alpha * 0.25e0;
            let tan_alpha_2 = alpha_2.tan();
            let mut jj = 1usize;
            for ii in 1..=2usize {
                temp_poles[ii][1] = 1.0e0 + alpha_4 * tan_alpha_2;
                temp_poles[jj - 1][1] = 1.0e0;
                jj += 3;
            }
            temp_poles[0][0] = -tan_alpha_2;
            temp_poles[1][0] = alpha_4 - tan_alpha_2;
            temp_poles[2][0] = -alpha_4 + tan_alpha_2;
            temp_poles[3][0] = tan_alpha_2;
            temp_knots = [-alpha, 0.0e0, alpha];
            temp_mults = [temp_degree + 1, 1, temp_degree + 1];
        }
        let eval = |t: f64| -> Result<[f64; 2]> {
            if quasi {
                Ok(cos_and_sin_quasi_angular(t, temp_degree, &temp_poles))
            } else {
                cos_and_sin_rational_c1(t, temp_degree, &temp_poles, &temp_knots, &temp_mults)
            }
        };
        algorithmic_cos_and_sin(degree, &flat_knots, &eval, &mut out.cos_numerator, &mut out.sin_numerator, &mut out.denominator)?;
        for ii in 0..np {
            let value1 = cos_beta * out.cos_numerator[ii] - sin_beta * out.sin_numerator[ii];
            let value2 = sin_beta * out.cos_numerator[ii] + cos_beta * out.sin_numerator[ii];
            out.cos_numerator[ii] = value1;
            out.sin_numerator[ii] = value2;
        }
    } else {
        out.knots[0] = 0.;
        out.knots[num_knots as usize - 1] = 1.;
        out.mults[0] = num_poles;
        out.mults[num_knots as usize - 1] = num_poles;
        build_polynomial_cos_and_sin(u_first, u_last, num_poles, &mut out.cos_numerator, &mut out.sin_numerator, &mut out.denominator)?;
    }
    Ok(out)
}

/// Convert_ConicToBSplineCurve::BuildCosAndSin(Parameterisation, ...): the periodic B-spline of the whole
/// circle. Only TgtThetaOver2 and RationalC1; the others raise Standard_ConstructionError.
pub fn build_cos_and_sin(parameterisation: ParameterisationType) -> Result<CosAndSin> {
    use ParameterisationType::*;
    if parameterisation != TgtThetaOver2 && parameterisation != RationalC1 {
        return Err(Error::Construction("Convert_ConicToBSplineCurve::BuildCosAndSin"));
    }
    if parameterisation == TgtThetaOver2 {
        let t = build_cos_and_sin_range(TgtThetaOver2_3, 0.0e0, 2. * PI)?;
        let n = t.cos_numerator.len() - 1;
        let degree = t.degree;
        return Ok(CosAndSin {
            cos_numerator: t.cos_numerator[..n].to_vec(),
            sin_numerator: t.sin_numerator[..n].to_vec(),
            denominator: t.denominator[..n].to_vec(),
            degree,
            knots: t.knots,
            mults: vec![degree; t.mults.len()],
        });
    }
    // RationalC1
    let t = build_cos_and_sin_range(RationalC1, 0.0e0, PI)?;
    let temp_degree = t.degree;
    let degree = 4;
    let num_knots = 5;
    let num_flat_knots = ((degree - 1) * num_knots + 2 * 2) as usize;
    let num_poles = num_flat_knots - degree as usize - 1;
    let num_periodic_poles = num_poles - 2;
    let mut flat_knots = vec![0.0; num_flat_knots];
    let half_pi = PI * 0.5e0;
    let mut index = 0usize;
    for _ in 1..=2 {
        flat_knots[index] = -half_pi;
        index += 1;
    }
    for ii in 1..=num_knots {
        for _ in 1..=(degree - 1) {
            flat_knots[index] = (ii - 1) as f64 * half_pi;
            index += 1;
        }
    }
    for _ in 1..=2 {
        flat_knots[index] = 2. * PI + half_pi;
        index += 1;
    }
    let knots: Vec<f64> = (1..=num_knots).map(|ii| (ii - 1) as f64 * half_pi).collect();
    let mults = vec![degree - 1; num_knots as usize];
    let mut parameters = vec![0.0; num_poles];
    let mut poles_array = vec![[0.0f64; 3]; num_poles];
    let contact_order_array = vec![0i32; num_poles];
    bsplclib::build_schoenberg_points(degree, &flat_knots, &mut parameters);
    let mut inverse = 1.0e0;
    for ii in 0..num_poles {
        let mut param = parameters[ii];
        if param > PI {
            inverse = -1.0e0;
            param -= PI;
        }
        let value1 = bsplclib::d0::<f64, 1>(param, 0, temp_degree, false, &t.cos_numerator, Some(&t.denominator), &t.knots, Some(&t.mults))?[0];
        let value2 = bsplclib::d0::<f64, 1>(param, 0, temp_degree, false, &t.sin_numerator, Some(&t.denominator), &t.knots, Some(&t.mults))?[0];
        let value3 = bsplclib::d0::<f64, 1>(param, 0, temp_degree, false, &t.denominator, None, &t.knots, Some(&t.mults))?[0];
        poles_array[ii] = [value1 * value3 * inverse, value2 * value3 * inverse, value3];
    }
    bsplclib::interpolate_poles::<[f64; 3], 3>(degree, &flat_knots, &parameters, &contact_order_array, &mut poles_array)?;
    let mut out = CosAndSin {
        cos_numerator: vec![0.0; num_periodic_poles],
        sin_numerator: vec![0.0; num_periodic_poles],
        denominator: vec![0.0; num_periodic_poles],
        degree,
        knots,
        mults,
    };
    for ii in 0..num_periodic_poles {
        let inv = 1.0e0 / poles_array[ii][2];
        out.cos_numerator[ii] = poles_array[ii][0] * inv;
        out.sin_numerator[ii] = poles_array[ii][1] * inv;
        out.denominator[ii] = poles_array[ii][2];
    }
    Ok(out)
}

/// Convert_PolynomialCosAndSin.cxx `Locate`: bisection for the parameter where the polynomial circle reaches
/// the angle `angfin`.
fn locate(angfin: f64, tpoles: &[[f64; 2]], umin_: f64, umax_: f64) -> Result<f64> {
    let mut umin = umin_;
    let mut umax = umax_;
    let ptol = precision::angular();
    let utol = precision::p_confusion();
    while (umax - umin).abs() >= utol {
        let ptest = (umax + umin) / 2.;
        let valp = bsplclib::bezier_d0::<[f64; 2], 2>(ptest, tpoles, None)?;
        let mut theta = valp[1].atan2(valp[0]);
        if theta < 0. {
            theta += 2. * PI;
        }
        if (theta - angfin).abs() < ptol {
            return Ok(ptest);
        }
        if theta < angfin {
            umin = ptest;
        } else if theta > angfin {
            umax = ptest;
        }
    }
    Ok((umin + umax) / 2.)
}

/// BuildPolynomialCosAndSin (Convert_PolynomialCosAndSin.cxx): a degree-7 polynomial approximation of the arc
/// [UFirst, ULast] of the unit circle, trimmed from a fixed approximation of the whole circle.
pub fn build_polynomial_cos_and_sin(
    u_first: f64,
    u_last: f64,
    num_poles: i32,
    cos_numerator: &mut [f64],
    sin_numerator: &mut [f64],
    denominator: &mut [f64],
) -> Result<()> {
    let pi2 = 2. * PI;
    let degree = num_poles - 1;
    let mut loc_u_first = u_first;
    while loc_u_first > pi2 {
        loc_u_first -= pi2;
    }
    while loc_u_first < -pi2 {
        loc_u_first += pi2;
    }
    let delta = u_last - u_first;
    let middle = 0.5e0 * delta;
    let angle = middle - PI;
    let mut tpoles = [
        Pnt2d::new(1., 0.),
        Pnt2d::new(1., 1.013854),
        Pnt2d::new(-0.199043, 1.871905),
        Pnt2d::new(-1.937729, 1.057323),
        Pnt2d::new(-1.937729, -1.057323),
        Pnt2d::new(-0.199043, -1.871905),
        Pnt2d::new(1., -1.013854),
        Pnt2d::new(1., 0.),
    ];
    let mut t = Trsf2d::default();
    t.set_rotation(&gp2d::ORIGIN2D, angle);
    for ii in 0..num_poles as usize {
        tpoles[ii].transform(&t);
    }
    let mut t_min = 1.0e0 - (delta * 1.3e0 / PI);
    t_min *= 0.5e0;
    t_min = t_min.max(0.0e0);
    let mut t_max = 1.0e0 + (delta * 1.3e0 / PI);
    t_max *= 0.5e0;
    t_max = t_max.min(1.0e0);
    let tp: Vec<[f64; 2]> = tpoles.iter().map(|p| [p.x(), p.y()]).collect();
    let trim_max = locate(delta, &tp, t_min, t_max)?;
    let trim_min = 1.0e0 - trim_max;
    let the_knots = [0.0e0, 1.0e0];
    let the_mults = [degree + 1, degree + 1];
    let mut new_knots = [0.0; 2];
    let mut new_mults = [0i32; 2];
    let mut ntp = vec![[0.0f64; 2]; 8];
    bsplclib::trimming_poles::<[f64; 2], 2>(degree, false, &the_knots, &the_mults, &tp, None, trim_min, trim_max, &mut new_knots, &mut new_mults, &mut ntp, None)?;
    let mut new_tpoles: Vec<Pnt2d> = ntp.iter().map(|p| Pnt2d::new(p[0], p[1])).collect();
    let (sin_d, cos_d) = sin_cos(delta);
    let mut pdeb = Pnt2d::new(1., 0.);
    let mut pfin = Pnt2d::new(cos_d, sin_d);
    let n = num_poles as usize;
    let mut dtg = new_tpoles[0].distance(&new_tpoles[1]);
    new_tpoles[0] = pdeb;
    let mut the_xy = XY::new(0., dtg);
    *pdeb.change_coord() += the_xy;
    new_tpoles[1] = pdeb;
    dtg = new_tpoles[n - 1].distance(&new_tpoles[n - 2]);
    new_tpoles[n - 1] = pfin;
    the_xy.set_coord(dtg * sin_d, -dtg * cos_d);
    *pfin.change_coord() += the_xy;
    new_tpoles[n - 2] = pfin;
    t.set_rotation(&gp2d::ORIGIN2D, loc_u_first);
    for ii in 0..n {
        new_tpoles[ii].transform(&t);
    }
    for ii in 0..n {
        cos_numerator[ii] = new_tpoles[ii].x();
        sin_numerator[ii] = new_tpoles[ii].y();
        denominator[ii] = 1.;
    }
    Ok(())
}
