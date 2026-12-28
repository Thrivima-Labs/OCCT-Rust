//! Geom_BezierCurve (Geom_BezierCurve.cxx). Evaluation goes through BSplCLib's Bezier syntax, as OCCT 8 does;
//! the optional GeomEval "evaluation representation" is not ported (see bspline_curve.rs).

use std::sync::OnceLock;

use occt_bspl::bsplclib as bsc;
use occt_bspl::{plib, MAX_DEGREE};
use occt_gp::{gp, precision, Pnt, Trsf, Vec3};

use crate::bspline_curve::{pnt, vec3};
use crate::{CurveD1, CurveD2, CurveD3, Error, GeomCurve, Result, Shape};

/// Geom_BezierCurve: parameter range [0, 1], degree = NbPoles - 1.
#[derive(Clone, Debug)]
pub struct BezierCurve {
    poles: Vec<Pnt>,
    weights: Option<Vec<f64>>,
    closed: bool,
    max_deriv_inv: OnceLock<f64>,
}

impl PartialEq for BezierCurve {
    fn eq(&self, o: &Self) -> bool {
        self.poles == o.poles && self.weights == o.weights
    }
}

/// `Rational(W)` of Geom_BezierCurve.cxx.
fn rational(w: &[f64]) -> bool {
    for i in 0..w.len().saturating_sub(1) {
        if (w[i] - w[i + 1]).abs() > gp::resolution() {
            return true;
        }
    }
    false
}

impl BezierCurve {
    /// Geom_BezierCurve(Poles): Standard_ConstructionError unless 2 <= NbPoles <= MaxDegree + 1.
    pub fn new(poles: Vec<Pnt>) -> Result<BezierCurve> {
        if poles.len() < 2 || poles.len() > MAX_DEGREE + 1 {
            return Err(Error::Construction("Geom_BezierCurve"));
        }
        Ok(Self::init(poles, None))
    }

    /// Geom_BezierCurve(Poles, Weights): rational when the weights are not all equal.
    pub fn new_rational(poles: Vec<Pnt>, weights: Vec<f64>) -> Result<BezierCurve> {
        let n = poles.len();
        if !(2..=MAX_DEGREE + 1).contains(&n) || weights.len() != n {
            return Err(Error::Construction("Geom_BezierCurve"));
        }
        if weights.iter().any(|&w| w <= gp::resolution()) {
            return Err(Error::Construction("Geom_BezierCurve"));
        }
        if rational(&weights) {
            Ok(Self::init(poles, Some(weights)))
        } else {
            Ok(Self::init(poles, None))
        }
    }

    /// Exact rational Bézier curve for Hartmann's order-`order` G^n corner blend section with
    /// thumbweight `w < 1` between the legs `apex -> a` and `apex -> b` (E. Hartmann, "Parametric
    /// G^n blending of curves and surfaces", The Visual Computer 17, 2001):
    ///
    /// `P(t) = apex + α(t)(a − apex) + β(t)(b − apex)`
    /// with `α = f·(1 − p₁)`, `β = (1 − f)·p₂`, `f = (1−t)^(n+1)/((1−t)^(n+1) + t^(n+1))`,
    /// `p₁ = t/(1 − w + wt)`, `p₂ = t(1 − w)/(1 − wt)`.
    ///
    /// Clearing denominators produces a rational curve of degree `order + 3`; for `order >= 3`,
    /// the homogeneous control polygon is degree-elevated `order - 2` times so every weight is
    /// strictly positive while remaining mathematically exact.
    pub fn hartmann_gn(a: Pnt, apex: Pnt, b: Pnt, order: u32, w: f64) -> Result<BezierCurve> {
        if !w.is_finite() || w >= 1.0 - gp::resolution() {
            return Err(Error::Construction("Geom_BezierCurve::hartmann_gn"));
        }
        let c = 1.0 - w;
        let m = (order as usize)
            .checked_add(1)
            .ok_or(Error::Construction("Geom_BezierCurve::hartmann_gn"))?;
        let d = m + 2;
        let final_deg = if order >= 2 { 2 * order as usize + 1 } else { d };
        if final_deg > MAX_DEGREE {
            return Err(Error::Construction("Geom_BezierCurve::hartmann_gn"));
        }

        // Polynomial coefficients in the basis (1-t)^(d-i) * t^i.
        let mut w_poly = vec![0.0_f64; d + 1];
        w_poly[0] += c;
        w_poly[1] += 1.0 + c * c;
        w_poly[2] += c;
        w_poly[m] += c;
        w_poly[m + 1] += 1.0 + c * c;
        w_poly[m + 2] += c;

        let mut na_poly = vec![0.0_f64; d + 1];
        na_poly[0] = c;
        na_poly[1] = c * c;

        let mut nb_poly = vec![0.0_f64; d + 1];
        nb_poly[m + 1] = c * c;
        nb_poly[m + 2] = c;

        // Convert to Bernstein homogeneous control points Q_i = (W_i * P_i, W_i).
        let mut binom = vec![1.0_f64; d + 1];
        for i in 1..=d {
            binom[i] = binom[i - 1] * (d - i + 1) as f64 / i as f64;
        }
        let mut q: Vec<[f64; 4]> = (0..=d)
            .map(|i| {
                let na = na_poly[i];
                let nb = nb_poly[i];
                let napex = w_poly[i] - na - nb;
                let inv = 1.0 / binom[i];
                [
                    (na * a.x() + napex * apex.x() + nb * b.x()) * inv,
                    (na * a.y() + napex * apex.y() + nb * b.y()) * inv,
                    (na * a.z() + napex * apex.z() + nb * b.z()) * inv,
                    w_poly[i] * inv,
                ]
            })
            .collect();

        // Exact homogeneous degree elevation until all Bernstein weights are strictly positive.
        let mut cur_deg = d;
        while q.iter().any(|p| p[3] <= gp::resolution()) {
            if cur_deg >= MAX_DEGREE {
                return Err(Error::Construction("Geom_BezierCurve::hartmann_gn"));
            }
            let next_deg = cur_deg + 1;
            let mut next_q = vec![[0.0; 4]; next_deg + 1];
            next_q[0] = q[0];
            next_q[next_deg] = q[cur_deg];
            for i in 1..next_deg {
                let alpha = i as f64 / next_deg as f64;
                let beta = 1.0 - alpha;
                for k in 0..4 {
                    next_q[i][k] = alpha * q[i - 1][k] + beta * q[i][k];
                }
            }
            q = next_q;
            cur_deg = next_deg;
        }

        let w0 = q[0][3];
        let mut poles = Vec::with_capacity(q.len());
        let mut weights = Vec::with_capacity(q.len());
        for p in &q {
            let wi = p[3];
            poles.push(Pnt::new(p[0] / wi, p[1] / wi, p[2] / wi));
            weights.push(wi / w0);
        }
        Self::new_rational(poles, weights)
    }

    /// `init`: closedness, poles, weights (dropped when they turn out equal).
    fn init(poles: Vec<Pnt>, weights: Option<Vec<f64>>) -> BezierCurve {
        let closed = poles[0].distance(&poles[poles.len() - 1]) <= precision::confusion();
        let weights = weights.filter(|w| rational(w));
        BezierCurve { poles, weights, closed, max_deriv_inv: OnceLock::new() }
    }

    pub fn max_degree() -> i32 {
        MAX_DEGREE as i32
    }
    pub fn degree(&self) -> i32 {
        self.poles.len() as i32 - 1
    }
    pub fn nb_poles(&self) -> i32 {
        self.poles.len() as i32
    }
    pub fn is_rational(&self) -> bool {
        self.weights.is_some()
    }
    #[inline(always)]
    pub fn weights_opt(&self) -> Option<&[f64]> {
        self.weights.as_deref()
    }
    pub fn pole(&self, index: i32) -> Result<Pnt> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom_BezierCurve::Pole"));
        }
        Ok(self.poles[(index - 1) as usize])
    }
    pub fn poles(&self) -> &[Pnt] {
        &self.poles
    }
    pub fn weight(&self, index: i32) -> Result<f64> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom_BezierCurve::Weight"));
        }
        Ok(self.weights.as_ref().map_or(1.0, |w| w[(index - 1) as usize]))
    }
    pub fn weights(&self) -> Vec<f64> {
        self.weights.clone().unwrap_or_else(|| vec![1.0; self.poles.len()])
    }
    pub fn start_point(&self) -> Pnt {
        self.poles[0]
    }
    pub fn end_point(&self) -> Pnt {
        self.poles[self.poles.len() - 1]
    }
    /// Geom_BezierCurve::KnotSequence: the flat knots of the equivalent B-spline (0 and 1, Degree+1 times each).
    pub fn knot_sequence(&self) -> &'static [f64] {
        bsc::flat_bezier_knots(self.degree())
    }

    /// Geom_BezierCurve::Increase(Degree).
    pub fn increase(&mut self, deg: i32) -> Result<()> {
        if deg == self.degree() {
            return Ok(());
        }
        if deg < self.degree() || deg > MAX_DEGREE as i32 {
            return Err(Error::Construction("Geom_BezierCurve::Increase"));
        }
        let n = (deg + 1) as usize;
        let mut npoles = vec![Pnt::default(); n];
        let mut nweights = self.weights.as_ref().map(|_| vec![0.0; n]);
        bsc::bezier_increase_degree::<Pnt, 3>(deg, &self.poles, self.weights_opt(), &mut npoles, nweights.as_deref_mut());
        *self = Self::init(npoles, nweights);
        Ok(())
    }

    /// Geom_BezierCurve::InsertPoleAfter(Index, P, Weight = 1).
    pub fn insert_pole_after(&mut self, index: i32, p: Pnt, weight: f64) -> Result<()> {
        let nbpoles = self.nb_poles();
        if nbpoles > MAX_DEGREE as i32 || weight <= gp::resolution() {
            return Err(Error::Construction("Geom_BezierCurve::InsertPoleAfter"));
        }
        if index < 0 || index > nbpoles {
            return Err(Error::OutOfRange("Geom_BezierCurve::InsertPoleAfter"));
        }
        let mut npoles = self.poles.clone();
        npoles.insert(index as usize, p);
        let rat = self.is_rational() || (weight - 1.).abs() > gp::resolution();
        if rat {
            let mut nw = self.weights();
            nw.insert(index as usize, weight);
            *self = Self::init(npoles, Some(nw));
        } else {
            *self = Self::init(npoles, None);
        }
        Ok(())
    }
    /// Geom_BezierCurve::InsertPoleBefore(Index, P, Weight = 1).
    pub fn insert_pole_before(&mut self, index: i32, p: Pnt, weight: f64) -> Result<()> {
        self.insert_pole_after(index - 1, p, weight)
    }
    /// Geom_BezierCurve::RemovePole.
    pub fn remove_pole(&mut self, index: i32) -> Result<()> {
        let nbpoles = self.nb_poles();
        if nbpoles <= 2 {
            return Err(Error::Construction("Geom_BezierCurve::RemovePole"));
        }
        if index < 1 || index > nbpoles {
            return Err(Error::OutOfRange("Geom_BezierCurve::RemovePole"));
        }
        let mut npoles = self.poles.clone();
        npoles.remove((index - 1) as usize);
        let nw = self.weights.clone().map(|mut w| {
            w.remove((index - 1) as usize);
            w
        });
        *self = Self::init(npoles, nw);
        Ok(())
    }

    /// Geom_BezierCurve::Segment(U1, U2): the arc [U1, U2] reparametrised on [0, 1].
    pub fn segment(&mut self, u1: f64, u2: f64) -> Result<()> {
        self.closed = self.d0(u1)?.distance(&self.d0(u2)?).abs() <= precision::confusion();
        let deg = self.degree();
        let n = self.poles.len();
        let mut coeffs = vec![[0.0; 3]; n];
        let mut wcoeffs = self.weights.as_ref().map(|_| vec![0.0; n]);
        bsc::build_cache::<Pnt, 3>(0.0, 1.0, false, deg, self.knot_sequence(), &self.poles, self.weights_opt(), &mut coeffs, wcoeffs.as_deref_mut())?;
        let mut flat: Vec<f64> = coeffs.iter().flat_map(|c| c.iter().copied()).collect();
        plib::trimming(u1, u2, 3, &mut flat, wcoeffs.as_deref_mut())?;
        let mut fp = vec![0.0; 3 * n];
        let mut nw = self.weights.clone();
        plib::coefficients_poles(3, &flat, wcoeffs.as_deref(), &mut fp, nw.as_deref_mut());
        for (i, p) in self.poles.iter_mut().enumerate() {
            *p = Pnt::new(fp[3 * i], fp[3 * i + 1], fp[3 * i + 2]);
        }
        self.weights = nw;
        self.max_deriv_inv = OnceLock::new();
        Ok(())
    }

    /// Geom_BezierCurve::SetPole(Index, P).
    pub fn set_pole(&mut self, index: i32, p: Pnt) -> Result<()> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom_BezierCurve::SetPole"));
        }
        self.poles[(index - 1) as usize] = p;
        if index == 1 || index == self.nb_poles() {
            self.closed = self.poles[0].distance(&self.poles[self.poles.len() - 1]) <= precision::confusion();
        }
        self.max_deriv_inv = OnceLock::new();
        Ok(())
    }
    /// Geom_BezierCurve::SetPole(Index, P, Weight).
    pub fn set_pole_weight(&mut self, index: i32, p: Pnt, w: f64) -> Result<()> {
        self.set_pole(index, p)?;
        self.set_weight(index, w)
    }
    /// Geom_BezierCurve::SetWeight.
    pub fn set_weight(&mut self, index: i32, weight: f64) -> Result<()> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom_BezierCurve::SetWeight"));
        }
        if weight <= gp::resolution() {
            return Err(Error::Construction("Geom_BezierCurve::SetWeight"));
        }
        let wasrat = self.is_rational();
        if !wasrat && (weight - 1.).abs() <= gp::resolution() {
            return Ok(());
        }
        let mut w = self.weights();
        w[(index - 1) as usize] = weight;
        self.weights = if wasrat && !rational(&w) { None } else { Some(w) };
        self.max_deriv_inv = OnceLock::new();
        Ok(())
    }

    /// Geom_BezierCurve::Resolution.
    pub fn resolution(&self, tolerance3d: f64) -> f64 {
        let inv = *self.max_deriv_inv.get_or_init(|| {
            bsc::resolution_poles::<Pnt, 3>(&self.poles, self.weights_opt(), self.knot_sequence(), self.degree(), 1.0)
        });
        tolerance3d * inv
    }
}

impl GeomCurve for BezierCurve {
    #[inline]
    fn d0(&self, u: f64) -> Result<Pnt> {
        Ok(pnt(bsc::bezier_d0::<Pnt, 3>(u, &self.poles, self.weights_opt())?))
    }
    #[inline]
    fn d1(&self, u: f64) -> Result<CurveD1> {
        let (p, v1) = bsc::bezier_d1::<Pnt, 3>(u, &self.poles, self.weights_opt())?;
        Ok(CurveD1 { p: pnt(p), d1: vec3(v1) })
    }
    #[inline]
    fn d2(&self, u: f64) -> Result<CurveD2> {
        let (p, v1, v2) = bsc::bezier_d2::<Pnt, 3>(u, &self.poles, self.weights_opt())?;
        Ok(CurveD2 { p: pnt(p), d1: vec3(v1), d2: vec3(v2) })
    }
    #[inline]
    fn d3(&self, u: f64) -> Result<CurveD3> {
        let (p, v1, v2, v3) = bsc::bezier_d3::<Pnt, 3>(u, &self.poles, self.weights_opt())?;
        Ok(CurveD3 { p: pnt(p), d1: vec3(v1), d2: vec3(v2), d3: vec3(v3) })
    }
    /// BSplCLib::DN on knots {0, 1} with multiplicities Degree+1, from span 0.
    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        let deg = self.degree();
        Ok(vec3(bsc::dn::<Pnt, 3>(u, n, 0, deg, false, &self.poles, self.weights_opt(), &[0.0, 1.0], Some(&[deg + 1, deg + 1]))?))
    }
    fn first_parameter(&self) -> f64 {
        0.0
    }
    fn last_parameter(&self) -> f64 {
        1.0
    }
    fn is_closed(&self) -> bool {
        self.closed
    }
    fn is_periodic(&self) -> bool {
        false
    }
    fn continuity(&self) -> Shape {
        Shape::CN
    }
    fn is_cn(&self, _n: i32) -> Result<bool> {
        Ok(true)
    }
    fn reversed_parameter(&self, u: f64) -> f64 {
        1. - u
    }
    fn reverse(&mut self) {
        self.poles.reverse();
        if let Some(w) = &mut self.weights {
            w.reverse();
        }
        self.max_deriv_inv = OnceLock::new();
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        for p in &mut self.poles {
            p.transform(t);
        }
        self.max_deriv_inv = OnceLock::new();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hartmann_eval_exact(a: Pnt, apex: Pnt, b: Pnt, order: u32, w: f64, t: f64) -> Pnt {
        let m = order as i32 + 1;
        let s = 1.0 - t;
        let sm = s.powi(m);
        let tm = t.powi(m);
        let f = sm / (sm + tm);
        let p1 = t / (1.0 - w + w * t);
        let p2 = t * (1.0 - w) / (1.0 - w * t);
        let alpha = f * (1.0 - p1);
        let beta = (1.0 - f) * p2;
        Pnt::new(
            apex.x() + alpha * (a.x() - apex.x()) + beta * (b.x() - apex.x()),
            apex.y() + alpha * (a.y() - apex.y()) + beta * (b.y() - apex.y()),
            apex.z() + alpha * (a.z() - apex.z()) + beta * (b.z() - apex.z()),
        )
    }

    #[test]
    fn hartmann_gn_matches_exact_formula() {
        let a = Pnt::new(0.0, -14.0, 0.0);
        let apex = Pnt::new(8.192051968129526, 0.0, 0.0);
        let b = Pnt::new(0.0, 14.0, 0.0);
        for &(order, w) in &[
            (1u32, 0.25),
            (2, -0.24085078201981652),
            (2, 0.4),
            (3, -0.3065041064038968),
            (3, 0.5),
            (4, -0.5),
            (5, 0.1),
        ] {
            let curve = BezierCurve::hartmann_gn(a, apex, b, order, w).unwrap();
            assert!(curve.weights().iter().all(|&wi| wi > 0.0));
            for k in 0..=40 {
                let t = k as f64 / 40.0;
                let got = curve.d0(t).unwrap();
                let want = hartmann_eval_exact(a, apex, b, order, w, t);
                assert!(
                    got.distance(&want) < 1e-12,
                    "order={order} w={w} t={t}: got={got:?} want={want:?} dist={}",
                    got.distance(&want)
                );
            }
            // Endpoint tangents lie along apex->a and apex->b; curvature vanishes at endpoints for order >= 2.
            let d2_0 = curve.d2(0.0).unwrap();
            let d2_1 = curve.d2(1.0).unwrap();
            let leg_a = Vec3::from_points(&a, &apex).normalized().unwrap();
            let leg_b = Vec3::from_points(&apex, &b).normalized().unwrap();
            assert!(d2_0.d1.normalized().unwrap().crossed(&leg_a).magnitude() < 1e-12);
            assert!(d2_1.d1.normalized().unwrap().crossed(&leg_b).magnitude() < 1e-12);
            if order >= 2 {
                assert!(d2_0.d1.crossed(&d2_0.d2).magnitude() < 1e-10);
                assert!(d2_1.d1.crossed(&d2_1.d2).magnitude() < 1e-10);
            }
        }
        assert!(BezierCurve::hartmann_gn(a, apex, b, 2, 1.0).is_err());
        assert!(BezierCurve::hartmann_gn(a, apex, b, 2, 1.5).is_err());
    }
}
