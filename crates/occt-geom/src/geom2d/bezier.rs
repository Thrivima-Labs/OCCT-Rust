//! Geom2d_BezierCurve (Geom2d_BezierCurve.cxx).
//!
//! Evaluation goes through BSplCLib's Bezier entry points (one span on [0, 1]), like OCCT 8. The optional
//! evaluation representation (Geom2dEval_RepCurveDesc) is not ported. Poles are kept as `[f64; 2]` for occt-bspl
//! (see `bspline.rs`).

use std::sync::OnceLock;

use occt_bspl::bsplclib as bsc;
use occt_bspl::{plib, MAX_DEGREE};
use occt_gp::{gp, Pnt2d, Trsf2d, Vec2d};

use super::bspline::{pnt, vec2, xy};
use crate::bspline_curve::weights_rational;
use crate::geom2d::GeomCurve2d;
use crate::{Curve2dD1, Curve2dD2, Curve2dD3, Error, Result, Shape};

/// Geom2d_BezierCurve: a polynomial or rational Bezier curve on [0, 1].
#[derive(Clone, Debug)]
pub struct BezierCurve2d {
    poles: Vec<[f64; 2]>,
    /// The weights when rational (OCCT keeps unit weights otherwise and passes `NoWeights`).
    weights: Option<Vec<f64>>,
    closed: bool,
    /// myMaxDerivInv, computed on the first Resolution call.
    max_deriv_inv: OnceLock<f64>,
}

impl PartialEq for BezierCurve2d {
    fn eq(&self, o: &Self) -> bool {
        self.poles == o.poles && self.weights == o.weights && self.closed == o.closed
    }
}

impl BezierCurve2d {
    /// Geom2d_BezierCurve(Poles): 2 to MaxDegree + 1 poles.
    pub fn new(poles: Vec<Pnt2d>) -> Result<BezierCurve2d> {
        if poles.len() < 2 || poles.len() > MAX_DEGREE + 1 {
            return Err(Error::Construction("Geom2d_BezierCurve: bad number of poles"));
        }
        Ok(Self::init(poles.iter().map(xy).collect(), None))
    }

    /// Geom2d_BezierCurve(Poles, Weights): rational unless all weights are equal within gp::Resolution.
    pub fn new_rational(poles: Vec<Pnt2d>, weights: &[f64]) -> Result<BezierCurve2d> {
        let n = poles.len();
        if !(2..=MAX_DEGREE + 1).contains(&n) {
            return Err(Error::Construction("Geom2d_BezierCurve: bad number of poles"));
        }
        if weights.len() != n {
            return Err(Error::Construction("Geom2d_BezierCurve: Weights and Poles array size mismatch"));
        }
        if weights.iter().any(|&w| w <= gp::resolution()) {
            return Err(Error::Construction("Geom2d_BezierCurve: Weights values too small"));
        }
        Ok(Self::init(poles.iter().map(xy).collect(), Some(weights.to_vec())))
    }

    /// `init`: the closed flag from the end poles; rational only when the weights differ.
    fn init(poles: Vec<[f64; 2]>, weights: Option<Vec<f64>>) -> BezierCurve2d {
        let closed = pnt(poles[0]).distance(&pnt(poles[poles.len() - 1])) <= gp::resolution();
        let weights = weights.filter(|w| weights_rational(w));
        BezierCurve2d { poles, weights, closed, max_deriv_inv: OnceLock::new() }
    }

    /// Geom2d_BezierCurve::MaxDegree.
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
    /// The `Weights()` pointer OCCT passes to BSplCLib (None = NoWeights).
    #[inline(always)]
    pub fn weights_opt(&self) -> Option<&[f64]> {
        self.weights.as_deref()
    }
    /// The poles as BSplCLib reads them (no copy).
    #[inline(always)]
    pub fn poles_xy(&self) -> &[[f64; 2]] {
        &self.poles
    }
    /// Geom2d_BezierCurve::Pole (1-based).
    pub fn pole(&self, index: i32) -> Result<Pnt2d> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom2d_BezierCurve::Pole"));
        }
        Ok(pnt(self.poles[(index - 1) as usize]))
    }
    pub fn poles(&self) -> Vec<Pnt2d> {
        self.poles.iter().map(|&c| pnt(c)).collect()
    }
    /// Geom2d_BezierCurve::Weight (1 when not rational).
    pub fn weight(&self, index: i32) -> Result<f64> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom2d_BezierCurve::Weight"));
        }
        Ok(self.weights.as_ref().map_or(1.0, |w| w[(index - 1) as usize]))
    }
    pub fn weights(&self) -> Vec<f64> {
        self.weights.clone().unwrap_or_else(|| vec![1.0; self.poles.len()])
    }
    pub fn start_point(&self) -> Pnt2d {
        pnt(self.poles[0])
    }
    pub fn end_point(&self) -> Pnt2d {
        pnt(self.poles[self.poles.len() - 1])
    }
    /// Geom2d_BezierCurve::KnotSequence: the flat Bezier knots (0 and 1, Degree + 1 times each).
    pub fn knot_sequence(&self) -> &'static [f64] {
        bsc::flat_bezier_knots(self.degree())
    }

    /// Geom2d_BezierCurve::Increase: raises the degree (Standard_ConstructionError, compiled out of release OCCT,
    /// when lowering or above MaxDegree).
    pub fn increase(&mut self, deg: i32) -> Result<()> {
        if deg == self.degree() {
            return Ok(());
        }
        if deg < self.degree() || deg > MAX_DEGREE as i32 {
            return Err(Error::Construction("Geom2d_BezierCurve::Increase"));
        }
        let d = self.degree();
        let mut npoles = vec![[0.0; 2]; (deg + 1) as usize];
        let mut nknots = [0.0; 2];
        let mut nmults = [0; 2];
        let mut nweights = self.weights.as_ref().map(|_| vec![0.0; (deg + 1) as usize]);
        bsc::increase_degree_poles::<[f64; 2], 2>(
            d,
            deg,
            false,
            &self.poles,
            self.weights_opt(),
            &[0.0, 1.0],
            &[d + 1, d + 1],
            &mut npoles,
            nweights.as_deref_mut(),
            &mut nknots,
            &mut nmults,
        );
        *self = Self::init(npoles, nweights);
        Ok(())
    }

    /// Geom2d_BezierCurve::InsertPoleAfter (its checks are Raise_if, compiled out of release OCCT).
    pub fn insert_pole_after(&mut self, index: i32, p: Pnt2d, weight: f64) -> Result<()> {
        let nbpoles = self.poles.len();
        if nbpoles > MAX_DEGREE || weight <= gp::resolution() {
            return Err(Error::Construction("Geom2d_BezierCurve::InsertPoleAfter"));
        }
        if index < 0 || index as usize > nbpoles {
            return Err(Error::OutOfRange("Geom2d_BezierCurve::InsertPoleAfter"));
        }
        let index = index as usize;
        let mut npoles = Vec::with_capacity(nbpoles + 1);
        npoles.extend_from_slice(&self.poles[..index]);
        npoles.push(xy(&p));
        npoles.extend_from_slice(&self.poles[index..]);
        let rat = self.is_rational() || (weight - 1.).abs() > gp::resolution();
        let nweights = rat.then(|| {
            let w = self.weights();
            let mut nw = Vec::with_capacity(nbpoles + 1);
            nw.extend_from_slice(&w[..index]);
            nw.push(weight);
            nw.extend_from_slice(&w[index..]);
            nw
        });
        *self = Self::init(npoles, nweights);
        Ok(())
    }
    /// Geom2d_BezierCurve::InsertPoleBefore.
    pub fn insert_pole_before(&mut self, index: i32, p: Pnt2d, weight: f64) -> Result<()> {
        self.insert_pole_after(index - 1, p, weight)
    }
    /// Geom2d_BezierCurve::RemovePole (its checks are Raise_if, compiled out of release OCCT).
    pub fn remove_pole(&mut self, index: i32) -> Result<()> {
        let nbpoles = self.poles.len();
        if nbpoles <= 2 {
            return Err(Error::Construction("Geom2d_BezierCurve::RemovePole"));
        }
        if index < 1 || index as usize > nbpoles {
            return Err(Error::OutOfRange("Geom2d_BezierCurve::RemovePole"));
        }
        let i = (index - 1) as usize;
        let mut npoles = self.poles.clone();
        npoles.remove(i);
        let nweights = self.weights.clone().map(|mut w| {
            w.remove(i);
            w
        });
        *self = Self::init(npoles, nweights);
        Ok(())
    }

    /// Geom2d_BezierCurve::Segment: the curve restricted to [U1, U2], reparametrized on [0, 1] (power-basis
    /// coefficients via BuildCache, PLib::Trimming, back to poles). The rational flag is kept as it was.
    pub fn segment(&mut self, u1: f64, u2: f64) -> Result<()> {
        self.closed = self.d0(u1)?.distance(&self.d0(u2)?).abs() <= gp::resolution();
        let n = self.poles.len();
        let deg = self.degree();
        let mut coeffs = vec![[0.0; 2]; n];
        let mut wcoeffs = self.weights.as_ref().map(|_| vec![0.0; n]);
        bsc::build_cache::<[f64; 2], 2>(
            0.0,
            1.0,
            false,
            deg,
            bsc::flat_bezier_knots(deg),
            &self.poles,
            self.weights_opt(),
            &mut coeffs,
            wcoeffs.as_deref_mut(),
        )?;
        let mut flat: Vec<f64> = coeffs.iter().flatten().copied().collect();
        plib::trimming(u1, u2, 2, &mut flat, wcoeffs.as_deref_mut())?;
        let mut fpoles = vec![0.0; 2 * n];
        plib::coefficients_poles(2, &flat, wcoeffs.as_deref(), &mut fpoles, self.weights.as_deref_mut());
        for (c, f) in self.poles.iter_mut().zip(fpoles.as_chunks::<2>().0) {
            *c = *f;
        }
        self.max_deriv_inv = OnceLock::new();
        Ok(())
    }

    /// Geom2d_BezierCurve::SetPole.
    pub fn set_pole(&mut self, index: i32, p: Pnt2d) -> Result<()> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom2d_BezierCurve::SetPole"));
        }
        let n = self.poles.len();
        self.poles[(index - 1) as usize] = xy(&p);
        if index == 1 || index as usize == n {
            self.closed = pnt(self.poles[0]).distance(&pnt(self.poles[n - 1])) <= gp::resolution();
        }
        self.max_deriv_inv = OnceLock::new();
        Ok(())
    }
    /// Geom2d_BezierCurve::SetPole(Index, P, Weight).
    pub fn set_pole_weight(&mut self, index: i32, p: Pnt2d, weight: f64) -> Result<()> {
        self.set_pole(index, p)?;
        self.set_weight(index, weight)
    }
    /// Geom2d_BezierCurve::SetWeight.
    pub fn set_weight(&mut self, index: i32, weight: f64) -> Result<()> {
        if index < 1 || index > self.nb_poles() {
            return Err(Error::OutOfRange("Geom2d_BezierCurve::SetWeight"));
        }
        if weight <= gp::resolution() {
            return Err(Error::Construction("Geom2d_BezierCurve::SetWeight"));
        }
        let was_rational = self.is_rational();
        if !was_rational && (weight - 1.).abs() <= gp::resolution() {
            return Ok(());
        }
        let mut w = self.weights();
        w[(index - 1) as usize] = weight;
        self.weights = if was_rational && !weights_rational(&w) { None } else { Some(w) };
        self.max_deriv_inv = OnceLock::new();
        Ok(())
    }

    /// Geom2d_BezierCurve::Resolution: the parametric tolerance matching `tolerance_uv`.
    pub fn resolution(&self, tolerance_uv: f64) -> f64 {
        let inv = *self.max_deriv_inv.get_or_init(|| {
            bsc::resolution_poles::<[f64; 2], 2>(&self.poles, self.weights_opt(), self.knot_sequence(), self.degree(), 1.0)
        });
        tolerance_uv * inv
    }
}

impl GeomCurve2d for BezierCurve2d {
    fn d0(&self, u: f64) -> Result<Pnt2d> {
        Ok(pnt(bsc::bezier_d0::<[f64; 2], 2>(u, &self.poles, self.weights_opt())?))
    }
    fn d1(&self, u: f64) -> Result<Curve2dD1> {
        let (p, v1) = bsc::bezier_d1::<[f64; 2], 2>(u, &self.poles, self.weights_opt())?;
        Ok(Curve2dD1 { p: pnt(p), d1: vec2(v1) })
    }
    fn d2(&self, u: f64) -> Result<Curve2dD2> {
        let (p, v1, v2) = bsc::bezier_d2::<[f64; 2], 2>(u, &self.poles, self.weights_opt())?;
        Ok(Curve2dD2 { p: pnt(p), d1: vec2(v1), d2: vec2(v2) })
    }
    fn d3(&self, u: f64) -> Result<Curve2dD3> {
        let (p, v1, v2, v3) = bsc::bezier_d3::<[f64; 2], 2>(u, &self.poles, self.weights_opt())?;
        Ok(Curve2dD3 { p: pnt(p), d1: vec2(v1), d2: vec2(v2), d3: vec2(v3) })
    }
    /// Geom2d_BezierCurve::EvalDN: BSplCLib::DN on the knots (0, 1) with multiplicities Degree + 1.
    fn dn(&self, u: f64, n: i32) -> Result<Vec2d> {
        if n < 1 {
            return Err(Error::UndefinedDerivative);
        }
        let d = self.degree();
        Ok(vec2(bsc::dn::<[f64; 2], 2>(u, n, 0, d, false, &self.poles, self.weights_opt(), &[0.0, 1.0], Some(&[d + 1, d + 1]))?))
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
    fn transform(&mut self, t: &Trsf2d) -> Result<()> {
        for c in &mut self.poles {
            let mut p = pnt(*c);
            p.transform(t);
            *c = xy(&p);
        }
        self.max_deriv_inv = OnceLock::new();
        Ok(())
    }
}
