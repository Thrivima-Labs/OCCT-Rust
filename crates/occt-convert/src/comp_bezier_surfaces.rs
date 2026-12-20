//! GeomConvert_CompBezierSurfacesToBSplineSurface: a grid of non-rational Bezier patches joined into one
//! B-spline surface (ModelingData/TKGeomBase/GeomConvert/GeomConvert_CompBezierSurfacesToBSplineSurface.cxx).
//!
//! The patches are given row-major: `nb_v` patches per U row. OCCT raises its input patches' degrees in place;
//! here the inputs are left alone.

use occt_geom::{BSplineSurface, BezierSurface, Curve, Error, GeomCurve, GeomSurface, Result};
use occt_gp::{precision, Pnt};

#[derive(Clone, Debug)]
pub struct CompBezierSurfacesToBSplineSurface {
    pub u_degree: i32,
    pub v_degree: i32,
    /// Row-major, `nb_v_poles` per U row.
    pub poles: Vec<Pnt>,
    pub nb_u_poles: usize,
    pub nb_v_poles: usize,
    pub u_knots: Vec<f64>,
    pub v_knots: Vec<f64>,
    pub u_mults: Vec<i32>,
    pub v_mults: Vec<i32>,
    pub done: bool,
}

fn check_grid(beziers: &[BezierSurface], nb_v: usize) -> Result<usize> {
    if nb_v == 0 || beziers.is_empty() || !beziers.len().is_multiple_of(nb_v) {
        return Err(Error::Dimension("GeomConvert_CompBezierSurfacesToBSplineSurface: patch grid"));
    }
    Ok(beziers.len() / nb_v)
}

/// Point and first derivative of an iso curve.
fn iso_d1(c: &Curve, u: f64) -> Result<(Pnt, f64)> {
    let d = c.d1(u)?;
    Ok((d.p, d.d1.magnitude()))
}

/// The knot sequence of one direction from the arc lengths and end speeds of the iso curves at 0.3 through the
/// middle row or column of patches.
fn chord_knots(isos: &[Curve]) -> Result<Vec<f64>> {
    let n = isos.len() + 1;
    let mut k = vec![0.0; n];
    let first = &isos[0];
    let p1 = first.value(0.)?;
    let p2 = first.value(0.5)?;
    let (p3, mut v1) = iso_d1(first, 1.)?;
    let mut l1 = p1.distance(&p2) + p2.distance(&p3);
    k[1] = l1;
    if (v1 > 1000. * l1) || (v1 < l1 * 1.0e-3) {
        v1 = l1;
    }
    for ii in 2..n {
        let second = &isos[ii - 1];
        let (p1, mut v2) = iso_d1(second, 0.)?;
        let p2 = second.value(0.5)?;
        let (p3, mut v3) = iso_d1(second, 1.)?;
        let l2 = p1.distance(&p2) + p2.distance(&p3);
        if (v2 > 1000. * l2) || (v2 < l2 * 1.0e-3) {
            v2 = l2;
        }
        if (v3 > 1000. * l2) || (v3 < l2 * 1.0e-3) {
            v3 = l2;
        }
        let mut ratio = 1.;
        if (v1 > precision::confusion()) && (v2 > precision::confusion()) {
            ratio = v2 / v1;
        }
        if (ratio < precision::confusion()) || (ratio > 1. / precision::confusion()) {
            ratio = 1.;
        }
        let val = k[ii - 1];
        k[ii] = val + ratio * (val - k[ii - 2]);
        l1 = l2;
        v1 = v3;
    }
    let _ = l1;
    Ok(k)
}

impl CompBezierSurfacesToBSplineSurface {
    fn empty(u_knots: Vec<f64>, v_knots: Vec<f64>) -> Self {
        CompBezierSurfacesToBSplineSurface {
            u_degree: 1,
            v_degree: 1,
            poles: Vec::new(),
            nb_u_poles: 0,
            nb_v_poles: 0,
            u_knots,
            v_knots,
            u_mults: Vec::new(),
            v_mults: Vec::new(),
            done: true,
        }
    }

    /// GeomConvert_CompBezierSurfacesToBSplineSurface(Beziers): knots 0, 1, 2, ...
    pub fn new(beziers: &[BezierSurface], nb_v: usize) -> Result<Self> {
        let nb_u = check_grid(beziers, nb_v)?;
        let mut s = Self::empty((0..=nb_u).map(|i| i as f64).collect(), (0..=nb_v).map(|i| i as f64).collect());
        s.perform(beziers, nb_v)?;
        Ok(s)
    }

    /// GeomConvert_CompBezierSurfacesToBSplineSurface(Beziers, Tolerance, RemoveKnots): knots from the patches'
    /// chord lengths, then the inner knots removed as far as `tolerance` allows.
    pub fn with_tolerance(beziers: &[BezierSurface], nb_v: usize, tolerance: f64, remove_knots: bool) -> Result<Self> {
        let nb_u = check_grid(beziers, nb_v)?;
        let jj = nb_v.div_ceil(2);
        let u_isos: Vec<Curve> = (0..nb_u).map(|i| beziers[i * nb_v + jj - 1].v_iso(0.3)).collect::<Result<_>>()?;
        let u_knots = chord_knots(&u_isos)?;
        let ii = nb_u.div_ceil(2);
        let v_isos: Vec<Curve> = (0..nb_v).map(|j| beziers[(ii - 1) * nb_v + j].u_iso(0.3)).collect::<Result<_>>()?;
        let v_knots = chord_knots(&v_isos)?;
        let mut s = Self::empty(u_knots, v_knots);
        s.perform(beziers, nb_v)?;
        let mut surface = s.surface()?;
        let minus = if remove_knots { 0 } else { 1 };
        let mut mult_u = 0;
        for ii in (2..s.u_knots.len() as i32).rev() {
            let mut ok = true;
            let mut tol = tolerance / 2.;
            mult_u = s.u_mults[(ii - 1) as usize] - 1;
            while ok && mult_u > minus {
                ok = surface.remove_u_knot(ii, mult_u, tol)?;
                mult_u -= 1;
                tol /= 2.;
            }
        }
        // OCCT tests multU (not multV) here: the V knots are only reduced when the U pass stopped early.
        for ii in (2..s.v_knots.len() as i32).rev() {
            let mut ok = true;
            let mut tol = tolerance / 2.;
            let mut mult_v = s.v_mults[(ii - 1) as usize] - 1;
            while ok && mult_u > minus {
                if mult_v < 0 {
                    // RemoveVKnot with a negative multiplicity succeeds without change: OCCT loops forever.
                    return Err(Error::Failure("GeomConvert_CompBezierSurfacesToBSplineSurface: endless knot removal"));
                }
                ok = surface.remove_v_knot(ii, mult_v, tol)?;
                mult_v -= 1;
                tol /= 2.;
            }
        }
        s.take(&surface);
        s.u_knots = surface.u_knots().to_vec();
        s.v_knots = surface.v_knots().to_vec();
        Ok(s)
    }

    /// GeomConvert_CompBezierSurfacesToBSplineSurface(Beziers, UKnots, VKnots, UContinuity, VContinuity,
    /// Tolerance); continuities 0..=3 (C0..C3), anything else a construction error. `done` is false when a
    /// knot could not be removed.
    pub fn with_knots(beziers: &[BezierSurface], nb_v: usize, u_knots: &[f64], v_knots: &[f64], u_continuity: i32, v_continuity: i32, tolerance: f64) -> Result<Self> {
        let nb_u = check_grid(beziers, nb_v)?;
        if u_knots.len() != nb_u + 1 || v_knots.len() != nb_v + 1 {
            return Err(Error::Dimension("GeomConvert_CompBezierSurfacesToBSplineSurface: knots"));
        }
        let mut s = Self::empty(u_knots.to_vec(), v_knots.to_vec());
        s.perform(beziers, nb_v)?;
        if !(0..=3).contains(&u_continuity) {
            return Err(Error::Construction("GeomConvert_CompBezierSurfacesToBSpl:: UContinuity error"));
        }
        if !(0..=3).contains(&v_continuity) {
            return Err(Error::Construction("GeomConvert_CompBezierSurfacesToBSpl:: VContinuity error"));
        }
        let (decu, decv) = (u_continuity, v_continuity);
        if decu > 0 || decv > 0 {
            let mult_u = s.u_degree - decu;
            if mult_u <= 0 && s.u_knots.len() > 2 {
                return Err(Error::Construction("GeomConvert_CompBezierSurfacesToBSpl:: UContinuity or Udeg error"));
            }
            let mult_v = s.v_degree - decv;
            if mult_v <= 0 && s.v_knots.len() > 2 {
                return Err(Error::Construction("GeomConvert_CompBezierSurfacesToBSpl:: VContinuity or Vdeg error"));
            }
            let mut surface = s.surface()?;
            if decu > 0 {
                for ii in 2..s.u_knots.len() as i32 {
                    if !surface.remove_u_knot(ii, mult_u, tolerance)? {
                        s.done = false;
                    }
                }
            }
            if decv > 0 {
                for ii in 2..s.v_knots.len() as i32 {
                    if !surface.remove_v_knot(ii, mult_v, tolerance)? {
                        s.done = false;
                    }
                }
            }
            s.take(&surface);
        }
        Ok(s)
    }

    fn surface(&self) -> Result<BSplineSurface> {
        BSplineSurface::new(&self.poles, self.nb_v_poles, &self.u_knots, &self.v_knots, &self.u_mults, &self.v_mults, self.u_degree, self.v_degree, false, false)
    }

    fn take(&mut self, s: &BSplineSurface) {
        self.poles = s.poles().to_vec();
        self.nb_u_poles = s.nb_u_poles() as usize;
        self.nb_v_poles = s.nb_v_poles() as usize;
        self.u_mults = s.u_multiplicities().to_vec();
        self.v_mults = s.v_multiplicities().to_vec();
    }

    /// Perform: raise every patch to the common degrees and average the shared boundary poles.
    fn perform(&mut self, beziers: &[BezierSurface], nb_v: usize) -> Result<()> {
        let nb_u = beziers.len() / nb_v;
        let mut rational = false;
        self.u_degree = 1;
        self.v_degree = 1;
        for b in beziers {
            if b.is_u_rational() || b.is_v_rational() {
                rational = true;
            }
            self.u_degree = self.u_degree.max(b.u_degree());
            self.v_degree = self.v_degree.max(b.v_degree());
        }
        if rational {
            // Standard_NotImplemented_Raise_if (compiled out of release OCCT, which drops the weights).
            return Err(Error::NotImplemented("CompBezierSurfacesToBSpl : rational !"));
        }
        let (ud, vd) = (self.u_degree as usize, self.v_degree as usize);
        let nup = (ud + 1) * nb_u + 2 - self.u_knots.len();
        let nvp = (vd + 1) * nb_v + 2 - self.v_knots.len();
        let mut poles = vec![Pnt::default(); nup * nvp];
        let at = |u: usize, v: usize| (u - 1) * nvp + (v - 1);
        for iu in 1..=nb_u {
            let u_index = (iu - 1) * ud + 1;
            for iv in 1..=nb_v {
                let mut patch = beziers[(iu - 1) * nb_v + iv - 1].clone();
                let v_index = (iv - 1) * vd + 1;
                patch.increase(self.u_degree, self.v_degree)?;
                let pp = |u: usize, v: usize| patch.poles()[(u - 1) * (vd + 1) + (v - 1)];
                let udeb = if iu == 1 { 1 } else { 2 };
                let vdeb = if iv == 1 { 1 } else { 2 };
                let mut uindex = u_index + udeb - 1;
                for upol in udeb..=ud + 1 {
                    let mut vindex = v_index + vdeb - 1;
                    for vpol in vdeb..=vd + 1 {
                        poles[at(uindex, vindex)] = pp(upol, vpol);
                        vindex += 1;
                    }
                    uindex += 1;
                }
                if udeb == 2 {
                    let mut vindex = v_index + vdeb - 1;
                    for vpol in vdeb..=vd + 1 {
                        *poles[at(u_index, vindex)].change_coord() += pp(1, vpol).xyz();
                        vindex += 1;
                    }
                }
                if vdeb == 2 {
                    let mut uindex = u_index + udeb - 1;
                    for upol in udeb..=ud + 1 {
                        *poles[at(uindex, v_index)].change_coord() += pp(upol, 1).xyz();
                        uindex += 1;
                    }
                }
                if udeb == 2 && vdeb == 2 {
                    *poles[at(u_index, v_index)].change_coord() += pp(1, 1).xyz();
                }
            }
        }
        let mut u_index = ud + 1;
        for _ in 2..self.u_knots.len() {
            for vpol in 1..=nvp {
                poles[at(u_index, vpol)].change_coord().multiply(0.5);
            }
            u_index += ud;
        }
        let mut v_index = vd + 1;
        for _ in 2..self.v_knots.len() {
            for upol in 1..=nup {
                poles[at(upol, v_index)].change_coord().multiply(0.5);
            }
            v_index += vd;
        }
        self.poles = poles;
        self.nb_u_poles = nup;
        self.nb_v_poles = nvp;
        let mut um = vec![self.u_degree; self.u_knots.len()];
        um[0] = self.u_degree + 1;
        *um.last_mut().unwrap() = self.u_degree + 1;
        let mut vm = vec![self.v_degree; self.v_knots.len()];
        vm[0] = self.v_degree + 1;
        *vm.last_mut().unwrap() = self.v_degree + 1;
        self.u_mults = um;
        self.v_mults = vm;
        Ok(())
    }
}
