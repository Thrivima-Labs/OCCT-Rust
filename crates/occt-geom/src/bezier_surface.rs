//! Geom_BezierSurface (Geom_BezierSurface.cxx).
//!
//! Poles and weights are row-major `nb_u x nb_v` grids (row = U index); API indices are 1-based like OCCT's.
//! Evaluation calls occt_bspl::bsplslib with the knots {0, 1} and multiplicities {deg+1, deg+1}, exactly as
//! OCCT 8.0.2 does. OCCT 8's optional GeomEval evaluation representation is not ported (null by default).

use std::sync::OnceLock;

use occt_bspl::bsplslib::{self as sl, Surface as SlSurface};
use occt_bspl::{bsplclib as cl, MAX_DEGREE};
use occt_gp::{gp, precision, Pnt, Trsf, Vec3, XYZ};

use crate::bspline_surface::surf_util as su;
use crate::bspline_surface::{d1_of, d2_of, d3_of, pnt_of, vec_of};
use crate::{BezierCurve, Curve, Error, GeomSurface, Result, Shape, SurfD1, SurfD2, SurfD3};

const KNOTS: [f64; 2] = [0.0, 1.0];

/// Geom_BezierSurface.
#[derive(Clone, Debug)]
pub struct BezierSurface {
    poles: Vec<Pnt>,
    nb_v: usize,
    /// Always `nb_u x nb_v`; all 1 when not rational.
    weights: Vec<f64>,
    urational: bool,
    vrational: bool,
    max_deriv_inv: OnceLock<(f64, f64)>,
}

impl BezierSurface {
    /// Geom_BezierSurface(SurfacePoles): `poles` row-major with `nb_v` columns.
    pub fn new(poles: &[Pnt], nb_v: usize) -> Result<BezierSurface> {
        let nb_u = Self::dims(poles, nb_v)?;
        let m = MAX_DEGREE + 1;
        if nb_u < 2 || nb_u > m || nb_v < 2 || nb_v > m {
            return Err(Error::Construction("Geom_BezierSurface"));
        }
        Ok(Self::init(poles.to_vec(), nb_v, None))
    }

    /// Geom_BezierSurface(SurfacePoles, PoleWeights).
    pub fn new_rational(poles: &[Pnt], weights: &[f64], nb_v: usize) -> Result<BezierSurface> {
        let nb_u = Self::dims(poles, nb_v)?;
        let m = MAX_DEGREE + 1;
        if nb_u < 2 || nb_u > m || nb_v < 2 || nb_v > m || weights.len() != poles.len() {
            return Err(Error::Construction("Geom_BezierSurface"));
        }
        if weights.iter().any(|&w| w <= gp::resolution()) {
            return Err(Error::Construction("Geom_BezierSurface"));
        }
        let (ur, vr) = su::rational(weights, nb_v);
        Ok(Self::init(poles.to_vec(), nb_v, if ur || vr { Some(weights.to_vec()) } else { None }))
    }

    fn dims(poles: &[Pnt], nb_v: usize) -> Result<usize> {
        if nb_v == 0 || !poles.len().is_multiple_of(nb_v) {
            return Err(Error::Dimension("Geom_BezierSurface: poles grid"));
        }
        Ok(poles.len() / nb_v)
    }

    /// Geom_BezierSurface::init.
    fn init(poles: Vec<Pnt>, nb_v: usize, weights: Option<Vec<f64>>) -> BezierSurface {
        let n = poles.len();
        let mut s = BezierSurface { poles, nb_v, weights: vec![1.0; n], urational: false, vrational: false, max_deriv_inv: OnceLock::new() };
        if let Some(w) = weights {
            (s.urational, s.vrational) = su::rational(&w, nb_v);
            if s.rat() {
                s.weights = w;
            }
        }
        s
    }

    #[inline]
    fn rat(&self) -> bool {
        self.urational || self.vrational
    }
    #[inline]
    fn nb_u(&self) -> usize {
        self.poles.len() / self.nb_v
    }
    fn invalidate(&mut self) {
        self.max_deriv_inv = OnceLock::new();
    }
    fn unit_weights(&mut self) {
        self.weights = vec![1.0; self.poles.len()];
    }
    /// Recomputes the rational flags; unit weights when no longer rational.
    fn after_weights(&mut self) {
        (self.urational, self.vrational) = su::rational(&self.weights, self.nb_v);
        if !self.rat() {
            self.unit_weights();
        }
        self.invalidate();
    }

    fn umults(&self) -> [i32; 2] {
        let m = self.nb_u() as i32;
        [m, m]
    }
    fn vmults(&self) -> [i32; 2] {
        let m = self.nb_v as i32;
        [m, m]
    }

    #[inline]
    fn with_sl<R>(&self, f: impl FnOnce(&SlSurface<'_, Pnt>) -> R) -> R {
        let um = self.umults();
        let vm = self.vmults();
        let s = SlSurface {
            poles: &self.poles,
            nb_v: self.nb_v,
            weights: if self.rat() { Some(&self.weights) } else { None },
            uknots: &KNOTS,
            vknots: &KNOTS,
            umults: Some(&um),
            vmults: Some(&vm),
            udegree: self.u_degree(),
            vdegree: self.v_degree(),
            urational: self.urational,
            vrational: self.vrational,
            uperiodic: false,
            vperiodic: false,
        };
        f(&s)
    }

    pub fn max_degree() -> i32 {
        MAX_DEGREE as i32
    }
    pub fn u_degree(&self) -> i32 {
        self.nb_u() as i32 - 1
    }
    pub fn v_degree(&self) -> i32 {
        self.nb_v as i32 - 1
    }
    pub fn nb_u_poles(&self) -> i32 {
        self.nb_u() as i32
    }
    pub fn nb_v_poles(&self) -> i32 {
        self.nb_v as i32
    }
    pub fn is_u_rational(&self) -> bool {
        self.urational
    }
    pub fn is_v_rational(&self) -> bool {
        self.vrational
    }
    pub fn poles(&self) -> &[Pnt] {
        &self.poles
    }
    /// The weight grid (all 1 when not rational).
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }
    pub fn pole(&self, ui: i32, vi: i32) -> Result<Pnt> {
        self.check_index(ui, vi)?;
        Ok(self.poles[self.at(ui, vi)])
    }
    pub fn weight(&self, ui: i32, vi: i32) -> Result<f64> {
        self.check_index(ui, vi)?;
        Ok(if self.rat() { self.weights[self.at(ui, vi)] } else { 1.0 })
    }
    /// UKnots / VKnots: {0, 1}.
    pub fn u_knots(&self) -> [f64; 2] {
        KNOTS
    }
    pub fn v_knots(&self) -> [f64; 2] {
        KNOTS
    }
    pub fn u_multiplicities(&self) -> [i32; 2] {
        self.umults()
    }
    pub fn v_multiplicities(&self) -> [i32; 2] {
        self.vmults()
    }
    /// UKnotSequence: BSplCLib::FlatBezierKnots(UDegree).
    pub fn u_knot_sequence(&self) -> &'static [f64] {
        cl::flat_bezier_knots(self.u_degree())
    }
    pub fn v_knot_sequence(&self) -> &'static [f64] {
        cl::flat_bezier_knots(self.v_degree())
    }

    #[inline]
    fn at(&self, ui: i32, vi: i32) -> usize {
        (ui - 1) as usize * self.nb_v + (vi - 1) as usize
    }
    fn check_index(&self, ui: i32, vi: i32) -> Result<()> {
        if ui < 1 || ui > self.nb_u_poles() || vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BezierSurface"));
        }
        Ok(())
    }

    /// Geom_BezierSurface::ExchangeUV.
    pub fn exchange_uv(&mut self) {
        let (nb_u, nb_v) = (self.nb_u(), self.nb_v);
        let mut np = Vec::with_capacity(self.poles.len());
        let mut nw = Vec::with_capacity(self.poles.len());
        for i in 0..nb_v {
            for j in 0..nb_u {
                np.push(self.poles[j * nb_v + i]);
                nw.push(self.weights[j * nb_v + i]);
            }
        }
        self.poles = np;
        self.nb_v = nb_u;
        if self.rat() {
            self.weights = nw;
        } else {
            self.unit_weights();
        }
        std::mem::swap(&mut self.urational, &mut self.vrational);
        self.invalidate();
    }

    /// Geom_BezierSurface::Increase(UDeg, VDeg).
    pub fn increase(&mut self, udeg: i32, vdeg: i32) -> Result<()> {
        let maxd = MAX_DEGREE as i32;
        if udeg < self.u_degree() || udeg > maxd || vdeg < self.v_degree() || vdeg > maxd {
            return Err(Error::Construction("Geom_BezierSurface::Increase"));
        }
        let (old_u, old_v) = (self.u_degree(), self.v_degree());
        if udeg == old_u && vdeg == old_v {
            return Ok(());
        }
        let rat = self.rat();
        let mut nk = [0.0; 2];
        let mut nm = [0; 2];
        if udeg > old_u {
            let n = (udeg as usize + 1) * self.nb_v;
            let mut np = vec![Pnt::default(); n];
            let mut nw = vec![0.0; if rat { n } else { 0 }];
            let um = self.umults();
            sl::increase_degree(
                true,
                old_u,
                udeg,
                false,
                &self.poles,
                self.nb_v,
                if rat { Some(&self.weights) } else { None },
                &KNOTS,
                &um,
                &mut np,
                self.nb_v,
                if rat { Some(&mut nw) } else { None },
                &mut nk,
                &mut nm,
            );
            self.poles = np;
            if rat {
                self.weights = nw;
            }
        }
        if vdeg > old_v {
            let nbv = vdeg as usize + 1;
            let n = (udeg as usize + 1) * nbv;
            let mut np = vec![Pnt::default(); n];
            let mut nw = vec![0.0; if rat { n } else { 0 }];
            let vm = self.vmults();
            // OCCT passes UKnots() here too (both are {0, 1}).
            sl::increase_degree(
                false,
                old_v,
                vdeg,
                false,
                &self.poles,
                self.nb_v,
                if rat { Some(&self.weights) } else { None },
                &KNOTS,
                &vm,
                &mut np,
                nbv,
                if rat { Some(&mut nw) } else { None },
                &mut nk,
                &mut nm,
            );
            self.poles = np;
            self.nb_v = nbv;
            if rat {
                self.weights = nw;
            }
        }
        if rat {
            self.after_weights();
        } else {
            self.unit_weights();
            self.invalidate();
        }
        Ok(())
    }

    /// Geom_BezierSurface::InsertPoleColAfter(VIndex, CPoles[, CPoleWeights]).
    pub fn insert_pole_col_after(&mut self, vi: i32, cpoles: &[Pnt], cw: Option<&[f64]>) -> Result<()> {
        if vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BezierSurface::InsertPoleColAfter"));
        }
        let nb_u = self.nb_u();
        if cpoles.len() != nb_u || cw.is_some_and(|w| w.len() != cpoles.len()) {
            return Err(Error::Construction("Geom_BezierSurface::InsertPoleColAfter"));
        }
        if cw.is_some_and(|w| w.iter().any(|&x| x <= gp::resolution())) {
            return Err(Error::Construction("Geom_BezierSurface::InsertPoleColAfter"));
        }
        let nv = self.nb_v + 1;
        let ins = vi as usize; // 0-based column of the new poles
        let mut np = Vec::with_capacity(nb_u * nv);
        let mut nw = Vec::with_capacity(nb_u * nv);
        for i in 0..nb_u {
            for j in 0..nv {
                if j < ins {
                    np.push(self.poles[i * self.nb_v + j]);
                    nw.push(self.weights[i * self.nb_v + j]);
                } else if j == ins {
                    np.push(cpoles[i]);
                    nw.push(cw.map_or(1.0, |w| w[i]));
                } else {
                    np.push(self.poles[i * self.nb_v + j - 1]);
                    nw.push(self.weights[i * self.nb_v + j - 1]);
                }
            }
        }
        self.finish_insert(np, nv, nw, cw.is_some());
        Ok(())
    }
    pub fn insert_pole_col_before(&mut self, vi: i32, cpoles: &[Pnt], cw: Option<&[f64]>) -> Result<()> {
        self.insert_pole_col_after(vi - 1, cpoles, cw)
    }

    /// Geom_BezierSurface::InsertPoleRowAfter(UIndex, CPoles[, CPoleWeights]).
    pub fn insert_pole_row_after(&mut self, ui: i32, cpoles: &[Pnt], cw: Option<&[f64]>) -> Result<()> {
        if ui < 1 || ui > self.nb_u_poles() {
            return Err(Error::OutOfRange("Geom_BezierSurface::InsertPoleRowAfter"));
        }
        let nb_v = self.nb_v;
        if cpoles.len() != nb_v || cw.is_some_and(|w| w.len() != cpoles.len()) {
            return Err(Error::Construction("Geom_BezierSurface::InsertPoleRowAfter"));
        }
        if cw.is_some_and(|w| w.iter().any(|&x| x <= gp::resolution())) {
            return Err(Error::Construction("Geom_BezierSurface::InsertPoleRowAfter"));
        }
        let ins = ui as usize * nb_v;
        let mut np = self.poles.clone();
        let mut nw = self.weights.clone();
        np.splice(ins..ins, cpoles.iter().copied());
        nw.splice(ins..ins, (0..nb_v).map(|j| cw.map_or(1.0, |w| w[j])));
        self.finish_insert(np, nb_v, nw, cw.is_some());
        Ok(())
    }
    pub fn insert_pole_row_before(&mut self, ui: i32, cpoles: &[Pnt], cw: Option<&[f64]>) -> Result<()> {
        self.insert_pole_row_after(ui - 1, cpoles, cw)
    }

    fn finish_insert(&mut self, np: Vec<Pnt>, nv: usize, nw: Vec<f64>, with_weights: bool) {
        let rat = self.rat();
        self.poles = np;
        self.nb_v = nv;
        if with_weights {
            self.weights = nw;
            self.after_weights();
        } else {
            // Without weights: the new poles get weight 1 when rational, flags unchanged (as OCCT).
            if rat {
                self.weights = nw;
            } else {
                self.unit_weights();
            }
            self.invalidate();
        }
    }

    /// Geom_BezierSurface::RemovePoleCol.
    pub fn remove_pole_col(&mut self, vi: i32) -> Result<()> {
        if vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BezierSurface::RemovePoleCol"));
        }
        if self.nb_v <= 2 {
            return Err(Error::Construction("Geom_BezierSurface::RemovePoleCol"));
        }
        let nb_u = self.nb_u();
        let (mut np, mut nw) = (Vec::new(), Vec::new());
        for i in 0..nb_u {
            for j in 0..self.nb_v {
                if j != (vi - 1) as usize {
                    np.push(self.poles[i * self.nb_v + j]);
                    nw.push(self.weights[i * self.nb_v + j]);
                }
            }
        }
        self.finish_remove(np, self.nb_v - 1, nw);
        Ok(())
    }
    /// Geom_BezierSurface::RemovePoleRow.
    pub fn remove_pole_row(&mut self, ui: i32) -> Result<()> {
        if ui < 1 || ui > self.nb_u_poles() {
            return Err(Error::OutOfRange("Geom_BezierSurface::RemovePoleRow"));
        }
        if self.nb_u() <= 2 {
            return Err(Error::Construction("Geom_BezierSurface::RemovePoleRow"));
        }
        let mut np = self.poles.clone();
        let mut nw = self.weights.clone();
        let r = (ui - 1) as usize * self.nb_v..ui as usize * self.nb_v;
        np.drain(r.clone());
        nw.drain(r);
        self.finish_remove(np, self.nb_v, nw);
        Ok(())
    }
    fn finish_remove(&mut self, np: Vec<Pnt>, nv: usize, nw: Vec<f64>) {
        let rat = self.rat();
        self.poles = np;
        self.nb_v = nv;
        if rat {
            self.weights = nw;
            self.after_weights();
        } else {
            self.unit_weights();
            self.invalidate();
        }
    }

    /// Geom_BezierSurface::Segment(U1, U2, V1, V2): the rational flags are not recomputed, as in OCCT.
    pub fn segment(&mut self, u1: f64, u2: f64, v1: f64, v2: f64) -> Result<()> {
        let rat = self.rat();
        let (ud, vd) = (self.u_degree(), self.v_degree());
        let (mind, maxd) = (ud.min(vd), ud.max(vd));
        let (nr, nc) = (maxd as usize + 1, mind as usize + 1);
        let mut cp = vec![[0.0f64; 3]; nr * nc];
        let mut cw = vec![0.0; if rat { nr * nc } else { 0 }];
        sl::build_cache(
            0.5,
            0.5,
            0.5,
            0.5,
            false,
            false,
            ud,
            vd,
            0,
            0,
            cl::flat_bezier_knots(ud),
            cl::flat_bezier_knots(vd),
            &self.poles,
            self.nb_v,
            if rat { Some(&self.weights) } else { None },
            &mut cp,
            if rat { Some(&mut cw) } else { None },
        )?;
        let mut c: Vec<XYZ> = cp.iter().map(|a| XYZ::new(a[0], a[1], a[2])).collect();
        // When udeg <= vdeg the cache holds u and v swapped: transpose to (UDeg+1) x (VDeg+1).
        let ncols = vd as usize + 1;
        if ud <= vd {
            let (r2, c2) = (ud as usize + 1, vd as usize + 1);
            let mut t = vec![XYZ::default(); r2 * c2];
            let mut tw = vec![0.0; if rat { r2 * c2 } else { 0 }];
            for ii in 0..r2 {
                for jj in 0..c2 {
                    t[ii * c2 + jj] = c[jj * nc + ii];
                    if rat {
                        tw[ii * c2 + jj] = cw[jj * nc + ii];
                    }
                }
            }
            c = t;
            cw = tw;
        }
        let (uf, ul, vf, vl) = (2. * (u1 - 0.5), 2. * (u2 - 0.5), 2. * (v1 - 0.5), 2. * (v2 - 0.5));
        let mut out = vec![XYZ::default(); c.len()];
        if rat {
            su::u_trimming(uf, ul, &mut c, ncols, Some(&mut cw));
            su::v_trimming(vf, vl, &mut c, ncols, Some(&mut cw));
            let mut w = self.weights.clone();
            su::coefficients_poles(&c, Some(&cw), &mut out, Some(&mut w), ncols);
            self.weights = w;
        } else {
            su::u_trimming(uf, ul, &mut c, ncols, None);
            su::v_trimming(vf, vl, &mut c, ncols, None);
            su::coefficients_poles(&c, None, &mut out, None, ncols);
        }
        self.poles = out.into_iter().map(Pnt::from_xyz).collect();
        self.invalidate();
        Ok(())
    }

    /// Geom_BezierSurface::SetPole(UIndex, VIndex, P).
    pub fn set_pole(&mut self, ui: i32, vi: i32, p: Pnt) -> Result<()> {
        self.check_index(ui, vi)?;
        let k = self.at(ui, vi);
        self.poles[k] = p;
        self.invalidate();
        Ok(())
    }
    /// Geom_BezierSurface::SetPole(UIndex, VIndex, P, Weight).
    pub fn set_pole_weight(&mut self, ui: i32, vi: i32, p: Pnt, w: f64) -> Result<()> {
        if w <= gp::resolution() {
            return Err(Error::Construction("Geom_BezierSurface::SetPole"));
        }
        self.check_index(ui, vi)?;
        let k = self.at(ui, vi);
        self.poles[k] = p;
        self.set_weight(ui, vi, w)
    }
    /// Geom_BezierSurface::SetPoleCol(VIndex, CPoles[, CPoleWeights]) with CPoles indexed from `lower`.
    pub fn set_pole_col(&mut self, vi: i32, lower: i32, cpoles: &[Pnt], cw: Option<&[f64]>) -> Result<()> {
        if vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BezierSurface::SetPoleCol"));
        }
        let n = self.nb_u_poles();
        let upper = lower + cpoles.len() as i32 - 1;
        if lower < 1 || lower > n || upper < 1 || upper > n || cw.is_some_and(|w| w.len() != cpoles.len()) {
            return Err(Error::Construction("Geom_BezierSurface::SetPoleCol"));
        }
        for (k, p) in cpoles.iter().enumerate() {
            let idx = self.at(lower + k as i32, vi);
            self.poles[idx] = *p;
        }
        match cw {
            Some(w) => self.set_weight_col(vi, lower, w),
            None => {
                self.invalidate();
                Ok(())
            }
        }
    }
    /// Geom_BezierSurface::SetPoleRow(UIndex, CPoles[, CPoleWeights]).
    pub fn set_pole_row(&mut self, ui: i32, lower: i32, cpoles: &[Pnt], cw: Option<&[f64]>) -> Result<()> {
        if ui < 1 || ui > self.nb_u_poles() {
            return Err(Error::OutOfRange("Geom_BezierSurface::SetPoleRow"));
        }
        let n = self.nb_v_poles();
        let upper = lower + cpoles.len() as i32 - 1;
        if lower < 1 || lower > n || upper < 1 || upper > n || cw.is_some_and(|w| w.len() != cpoles.len()) {
            return Err(Error::Construction("Geom_BezierSurface::SetPoleRow"));
        }
        for (k, p) in cpoles.iter().enumerate() {
            let idx = self.at(ui, lower + k as i32);
            self.poles[idx] = *p;
        }
        match cw {
            Some(w) => self.set_weight_row(ui, lower, w),
            None => {
                self.invalidate();
                Ok(())
            }
        }
    }

    /// Geom_BezierSurface::SetWeight.
    pub fn set_weight(&mut self, ui: i32, vi: i32, w: f64) -> Result<()> {
        if w <= gp::resolution() {
            return Err(Error::Construction("Geom_BezierSurface::SetWeight"));
        }
        self.check_index(ui, vi)?;
        if !self.rat() && (w - 1.).abs() <= gp::resolution() {
            return Ok(());
        }
        let k = self.at(ui, vi);
        if (w - self.weights[k]).abs() > gp::resolution() {
            self.weights[k] = w;
            (self.urational, self.vrational) = su::rational(&self.weights, self.nb_v);
            if !self.rat() {
                self.unit_weights();
            }
        }
        self.invalidate();
        Ok(())
    }
    /// Geom_BezierSurface::SetWeightCol (CPoleWeights indexed from `lower`; OCCT checks only the length, then
    /// writes rows `lower..`, so `lower` must be 1 for a full column).
    pub fn set_weight_col(&mut self, vi: i32, lower: i32, cw: &[f64]) -> Result<()> {
        if vi < 1 || vi > self.nb_v_poles() {
            return Err(Error::OutOfRange("Geom_BezierSurface::SetWeightCol"));
        }
        if cw.len() != self.nb_u() {
            return Err(Error::Construction("Geom_BezierSurface::SetWeightCol"));
        }
        for (k, &w) in cw.iter().enumerate() {
            if w <= gp::resolution() {
                return Err(Error::Construction("Geom_BezierSurface::SetWeightCol"));
            }
            let idx = self.at(lower + k as i32, vi);
            self.weights[idx] = w;
        }
        self.after_weights();
        Ok(())
    }
    /// Geom_BezierSurface::SetWeightRow.
    pub fn set_weight_row(&mut self, ui: i32, lower: i32, cw: &[f64]) -> Result<()> {
        if ui < 1 || ui > self.nb_u_poles() {
            return Err(Error::OutOfRange("Geom_BezierSurface::SetWeightRow"));
        }
        let n = self.nb_v_poles();
        let upper = lower + cw.len() as i32 - 1;
        if lower < 1 || lower > n || upper < 1 || upper > n {
            return Err(Error::Construction("Geom_BezierSurface::SetWeightRow"));
        }
        for (k, &w) in cw.iter().enumerate() {
            if w <= gp::resolution() {
                return Err(Error::Construction("Geom_BezierSurface::SetWeightRow"));
            }
            let idx = self.at(ui, lower + k as i32);
            self.weights[idx] = w;
        }
        self.after_weights();
        Ok(())
    }

    /// Geom_BezierSurface::Resolution -> (UTolerance, VTolerance).
    pub fn resolution(&self, tolerance3d: f64) -> (f64, f64) {
        let (mu, mv) = *self.max_deriv_inv.get_or_init(|| {
            let um = self.umults();
            let vm = self.vmults();
            self.with_sl(|s| sl::resolution(s, &um, &vm, 1.))
        });
        (tolerance3d * mu, tolerance3d * mv)
    }

    fn iso_data(&self, p: f64, is_u: bool) -> (Vec<Pnt>, Vec<f64>) {
        let (m, d) = if is_u { (self.umults(), self.u_degree()) } else { (self.vmults(), self.v_degree()) };
        let w = if self.rat() { Some(&self.weights[..]) } else { None };
        su::iso(p, is_u, &self.poles, self.nb_v, w, &KNOTS, Some(&m), d, false)
    }
}

impl GeomSurface for BezierSurface {
    #[inline]
    fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        Ok(pnt_of(self.with_sl(|s| sl::d0(u, v, 1, 1, s))?))
    }
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        Ok(d1_of(self.with_sl(|s| sl::d1(u, v, 1, 1, s))?))
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        Ok(d2_of(self.with_sl(|s| sl::d2(u, v, 1, 1, s))?))
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        Ok(d3_of(self.with_sl(|s| sl::d3(u, v, 0, 0, s))?))
    }
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        if nu + nv < 1 || nu < 0 || nv < 0 {
            return Err(Error::UndefinedDerivative);
        }
        Ok(vec_of(self.with_sl(|s| sl::dn(u, v, nu, nv, 0, 0, s))?))
    }
    fn bounds(&self) -> (f64, f64, f64, f64) {
        (0.0, 1.0, 0.0, 1.0)
    }
    fn is_u_closed(&self) -> bool {
        let last = self.nb_u() - 1;
        (0..self.nb_v).all(|j| self.poles[j].distance(&self.poles[last * self.nb_v + j]) <= precision::confusion())
    }
    fn is_v_closed(&self) -> bool {
        let nv = self.nb_v;
        (0..self.nb_u()).all(|i| self.poles[i * nv].distance(&self.poles[i * nv + nv - 1]) <= precision::confusion())
    }
    fn is_u_periodic(&self) -> bool {
        false
    }
    fn is_v_periodic(&self) -> bool {
        false
    }
    /// Geom_BezierSurface::UIso: a Geom_BezierCurve along V, rational only when the surface is U-rational.
    fn u_iso(&self, u: f64) -> Result<Curve> {
        let (cp, cw) = self.iso_data(u, true);
        let c = if self.urational { BezierCurve::new_rational(cp, cw)? } else { BezierCurve::new(cp)? };
        Ok(Curve::Bezier(c))
    }
    fn v_iso(&self, v: f64) -> Result<Curve> {
        let (cp, cw) = self.iso_data(v, false);
        let c = if self.vrational { BezierCurve::new_rational(cp, cw)? } else { BezierCurve::new(cp)? };
        Ok(Curve::Bezier(c))
    }
    fn continuity(&self) -> Shape {
        Shape::CN
    }
    fn is_cnu(&self, _n: i32) -> Result<bool> {
        Ok(true)
    }
    fn is_cnv(&self, _n: i32) -> Result<bool> {
        Ok(true)
    }
    fn u_reverse(&mut self) {
        let (nu, nv) = (self.nb_u(), self.nb_v);
        for c in 0..nv {
            for r in 0..nu / 2 {
                self.poles.swap(r * nv + c, (nu - 1 - r) * nv + c);
                self.weights.swap(r * nv + c, (nu - 1 - r) * nv + c);
            }
        }
        self.invalidate();
    }
    fn v_reverse(&mut self) {
        let nv = self.nb_v;
        for r in 0..self.nb_u() {
            self.poles[r * nv..(r + 1) * nv].reverse();
            self.weights[r * nv..(r + 1) * nv].reverse();
        }
        self.invalidate();
    }
    fn u_reversed_parameter(&self, u: f64) -> f64 {
        1. - u
    }
    fn v_reversed_parameter(&self, v: f64) -> f64 {
        1. - v
    }
    fn transform(&mut self, t: &Trsf) -> Result<()> {
        for p in &mut self.poles {
            p.transform(t);
        }
        self.invalidate();
        Ok(())
    }
}
