//! AppParCurves (TKGeomBase/AppParCurves): AppParCurves.cxx (BernsteinMatrix, Bernstein,
//! SecondDerivativeBernstein, SplineFunction), AppParCurves_Constraint, AppParCurves_ConstraintCouple,
//! AppParCurves_MultiPoint, AppParCurves_MultiCurve, AppParCurves_MultiBSpCurve.
//!
//! A MultiPoint is a set of 3D points followed by 2D points (OCCT numbers them 1..nbP for 3D and nbP+1..nbP+nbP2d
//! for 2D; the accessors keep that numbering). Points are stored as `[f64; 3]` / `[f64; 2]`.

use crate::error::{Error, Result};
use occt_bspl::bsplclib;
use occt_math::{IntegerVector, Matrix, Vector};

/// AppParCurves_Constraint (the order matters: OCCT compares with `>=`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Default)]
pub enum Constraint {
    #[default]
    NoConstraint = 0,
    PassPoint = 1,
    TangencyPoint = 2,
    CurvaturePoint = 3,
}

impl Constraint {
    pub fn from_i32(v: i32) -> Constraint {
        match v {
            0 => Constraint::NoConstraint,
            1 => Constraint::PassPoint,
            2 => Constraint::TangencyPoint,
            _ => Constraint::CurvaturePoint,
        }
    }
}

/// AppParCurves_ConstraintCouple.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ConstraintCouple {
    pub index: i32,
    pub constraint: Constraint,
}

impl Default for ConstraintCouple {
    fn default() -> Self {
        ConstraintCouple { index: -1, constraint: Constraint::NoConstraint }
    }
}

impl ConstraintCouple {
    pub fn new(index: i32, constraint: Constraint) -> Self {
        ConstraintCouple { index, constraint }
    }
}

/// AppParCurves_MultiPoint.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MultiPoint {
    pub p3: Vec<[f64; 3]>,
    pub p2: Vec<[f64; 2]>,
}

impl MultiPoint {
    /// MultiPoint(NbPoles, NbPoles2d): points at the origin.
    pub fn new(nb3d: i32, nb2d: i32) -> Self {
        MultiPoint { p3: vec![[0.0; 3]; nb3d.max(0) as usize], p2: vec![[0.0; 2]; nb2d.max(0) as usize] }
    }
    pub fn nb_points(&self) -> i32 {
        self.p3.len() as i32
    }
    pub fn nb_points2d(&self) -> i32 {
        self.p2.len() as i32
    }
    /// Dimension(Index): 3 or 2 (Standard_OutOfRange outside 0..nbP+nbP2d, as OCCT's inline check).
    pub fn dimension(&self, index: i32) -> Result<i32> {
        if index < 0 || index > self.nb_points() + self.nb_points2d() {
            return Err(Error::OutOfRange("AppParCurves_MultiPoint::Dimension"));
        }
        Ok(if index <= self.nb_points() { 3 } else { 2 })
    }
    pub fn point(&self, index: i32) -> [f64; 3] {
        self.p3[(index - 1) as usize]
    }
    pub fn set_point(&mut self, index: i32, p: [f64; 3]) {
        self.p3[(index - 1) as usize] = p;
    }
    /// Point2d(Index), Index in nbP+1 ..= nbP+nbP2d.
    pub fn point2d(&self, index: i32) -> [f64; 2] {
        self.p2[(index - 1 - self.nb_points()) as usize]
    }
    pub fn set_point2d(&mut self, index: i32, p: [f64; 2]) {
        let n = self.nb_points();
        self.p2[(index - 1 - n) as usize] = p;
    }
    /// Transform(CuIndex, x, dx, y, dy, z, dz)
    pub fn transform(&mut self, cu: i32, x: f64, dx: f64, y: f64, dy: f64, z: f64, dz: f64) -> Result<()> {
        if self.dimension(cu)? != 3 {
            return Err(Error::OutOfRange("AppParCurves_MultiPoint::Transform"));
        }
        let p = self.point(cu);
        self.set_point(cu, [x + p[0] * dx, y + p[1] * dy, z + p[2] * dz]);
        Ok(())
    }
    pub fn transform2d(&mut self, cu: i32, x: f64, dx: f64, y: f64, dy: f64) -> Result<()> {
        if self.dimension(cu)? != 2 {
            return Err(Error::OutOfRange("AppParCurves_MultiPoint::Transform2d"));
        }
        let p = self.point2d(cu);
        self.set_point2d(cu, [x + p[0] * dx, y + p[1] * dy]);
        Ok(())
    }
}

/// AppParCurves_MultiCurve: the poles (MultiPoints) of a set of Bezier curves of one degree.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MultiCurve {
    pub poles: Vec<MultiPoint>,
}

impl MultiCurve {
    pub fn new(nb_pol: i32) -> Self {
        MultiCurve { poles: vec![MultiPoint::default(); nb_pol.max(0) as usize] }
    }
    pub fn nb_curves(&self) -> i32 {
        match self.poles.first() {
            None => 0,
            Some(mp) => mp.nb_points() + mp.nb_points2d(),
        }
    }
    pub fn nb_poles(&self) -> i32 {
        self.poles.len() as i32
    }
    pub fn degree(&self) -> i32 {
        self.poles.len() as i32 - 1
    }
    pub fn dimension(&self, index: i32) -> Result<i32> {
        let mp = &self.poles[0];
        if index <= 0 || index > mp.nb_points() + mp.nb_points2d() {
            return Err(Error::OutOfRange("AppParCurves_MultiCurve::Dimension"));
        }
        mp.dimension(index)
    }
    pub fn set_value(&mut self, index: i32, mp: MultiPoint) -> Result<()> {
        if index <= 0 || index > self.nb_poles() {
            return Err(Error::OutOfRange("AppParCurves_MultiCurve::SetValue"));
        }
        self.poles[(index - 1) as usize] = mp;
        Ok(())
    }
    pub fn value(&self, index: i32) -> &MultiPoint {
        &self.poles[(index - 1) as usize]
    }
    /// Curve(CuIndex, TabPnt) for a 3D curve.
    pub fn curve3(&self, cu: i32) -> Vec<[f64; 3]> {
        self.poles.iter().map(|m| m.point(cu)).collect()
    }
    /// Curve(CuIndex, TabPnt2d) for a 2D curve.
    pub fn curve2(&self, cu: i32) -> Vec<[f64; 2]> {
        self.poles.iter().map(|m| m.point2d(cu)).collect()
    }
    pub fn pole(&self, cu: i32, nieme: i32) -> [f64; 3] {
        self.poles[(nieme - 1) as usize].point(cu)
    }
    pub fn pole2d(&self, cu: i32, nieme: i32) -> [f64; 2] {
        self.poles[(nieme - 1) as usize].point2d(cu)
    }
    pub fn transform(&mut self, cu: i32, x: f64, dx: f64, y: f64, dy: f64, z: f64, dz: f64) -> Result<()> {
        if self.dimension(cu)? != 3 {
            return Err(Error::OutOfRange("AppParCurves_MultiCurve::Transform"));
        }
        for p in &mut self.poles {
            p.transform(cu, x, dx, y, dy, z, dz)?;
        }
        Ok(())
    }
    pub fn transform2d(&mut self, cu: i32, x: f64, dx: f64, y: f64, dy: f64) -> Result<()> {
        if self.dimension(cu)? != 2 {
            return Err(Error::OutOfRange("AppParCurves_MultiCurve::Transform2d"));
        }
        for p in &mut self.poles {
            p.transform2d(cu, x, dx, y, dy)?;
        }
        Ok(())
    }
    fn check(&self, cu: i32, dim: i32) -> Result<()> {
        if self.dimension(cu)? != dim {
            return Err(Error::OutOfRange("AppParCurves_MultiCurve: dimension"));
        }
        Ok(())
    }
    /// Value(CuIndex, U, Pt) (Bezier).
    pub fn value3(&self, cu: i32, u: f64) -> Result<[f64; 3]> {
        self.check(cu, 3)?;
        Ok(bsplclib::bezier_d0(u, &self.curve3(cu), None)?)
    }
    pub fn value2(&self, cu: i32, u: f64) -> Result<[f64; 2]> {
        self.check(cu, 2)?;
        Ok(bsplclib::bezier_d0(u, &self.curve2(cu), None)?)
    }
    pub fn d1_3(&self, cu: i32, u: f64) -> Result<([f64; 3], [f64; 3])> {
        self.check(cu, 3)?;
        Ok(bsplclib::bezier_d1(u, &self.curve3(cu), None)?)
    }
    pub fn d1_2(&self, cu: i32, u: f64) -> Result<([f64; 2], [f64; 2])> {
        self.check(cu, 2)?;
        Ok(bsplclib::bezier_d1(u, &self.curve2(cu), None)?)
    }
    pub fn d2_3(&self, cu: i32, u: f64) -> Result<([f64; 3], [f64; 3], [f64; 3])> {
        self.check(cu, 3)?;
        Ok(bsplclib::bezier_d2(u, &self.curve3(cu), None)?)
    }
    pub fn d2_2(&self, cu: i32, u: f64) -> Result<([f64; 2], [f64; 2], [f64; 2])> {
        self.check(cu, 2)?;
        Ok(bsplclib::bezier_d2(u, &self.curve2(cu), None)?)
    }
}

/// AppParCurves_MultiBSpCurve: a MultiCurve with knots and multiplicities.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MultiBSpCurve {
    pub curve: MultiCurve,
    pub knots: Option<Vec<f64>>,
    pub mults: Option<Vec<i32>>,
    degree: i32,
}

fn compute_degree(mults: &[i32], nb_poles: i32) -> i32 {
    mults.iter().sum::<i32>() - nb_poles - 1
}

impl MultiBSpCurve {
    pub fn new(nb_pol: i32) -> Self {
        MultiBSpCurve { curve: MultiCurve::new(nb_pol), knots: None, mults: None, degree: 0 }
    }
    /// MultiBSpCurve(MultiCurve, Knots, Mults)
    pub fn from_curve(sc: MultiCurve, knots: &[f64], mults: &[i32]) -> Self {
        let degree = compute_degree(mults, sc.nb_poles());
        MultiBSpCurve { curve: sc, knots: Some(knots.to_vec()), mults: Some(mults.to_vec()), degree }
    }
    pub fn set_knots(&mut self, k: &[f64]) {
        self.knots = Some(k.to_vec());
    }
    pub fn set_multiplicities(&mut self, m: &[i32]) {
        self.degree = compute_degree(m, self.curve.nb_poles());
        self.mults = Some(m.to_vec());
    }
    pub fn knots(&self) -> &[f64] {
        self.knots.as_deref().unwrap_or(&[])
    }
    pub fn multiplicities(&self) -> &[i32] {
        self.mults.as_deref().unwrap_or(&[])
    }
    pub fn degree(&self) -> i32 {
        self.degree
    }
    pub fn nb_poles(&self) -> i32 {
        self.curve.nb_poles()
    }
    pub fn nb_curves(&self) -> i32 {
        self.curve.nb_curves()
    }
    pub fn value3(&self, cu: i32, u: f64) -> Result<[f64; 3]> {
        self.curve.check(cu, 3)?;
        Ok(bsplclib::d0(u, 0, self.degree, false, &self.curve.curve3(cu), None, self.knots(), Some(self.multiplicities()))?)
    }
    pub fn value2(&self, cu: i32, u: f64) -> Result<[f64; 2]> {
        self.curve.check(cu, 2)?;
        Ok(bsplclib::d0(u, 0, self.degree, false, &self.curve.curve2(cu), None, self.knots(), Some(self.multiplicities()))?)
    }
    pub fn d1_3(&self, cu: i32, u: f64) -> Result<([f64; 3], [f64; 3])> {
        self.curve.check(cu, 3)?;
        Ok(bsplclib::d1(u, 0, self.degree, false, &self.curve.curve3(cu), None, self.knots(), Some(self.multiplicities()))?)
    }
    pub fn d1_2(&self, cu: i32, u: f64) -> Result<([f64; 2], [f64; 2])> {
        self.curve.check(cu, 2)?;
        Ok(bsplclib::d1(u, 0, self.degree, false, &self.curve.curve2(cu), None, self.knots(), Some(self.multiplicities()))?)
    }
    pub fn d2_3(&self, cu: i32, u: f64) -> Result<([f64; 3], [f64; 3], [f64; 3])> {
        self.curve.check(cu, 3)?;
        Ok(bsplclib::d2(u, 0, self.degree, false, &self.curve.curve3(cu), None, self.knots(), Some(self.multiplicities()))?)
    }
    pub fn d2_2(&self, cu: i32, u: f64) -> Result<([f64; 2], [f64; 2], [f64; 2])> {
        self.curve.check(cu, 2)?;
        Ok(bsplclib::d2(u, 0, self.degree, false, &self.curve.curve2(cu), None, self.knots(), Some(self.multiplicities()))?)
    }
}

/// The de Casteljau-like recurrence shared by the Bernstein routines: B(1..=nb-1) of degree nb-2 at u0.
#[inline]
fn bernstein_base(b: &mut [f64], nb_poles: i32, u0: f64) {
    // b is 1-based: b[0] unused.
    b[1] = 1.0;
    for id in 2..=nb_poles - 1 {
        let id = id as usize;
        let mut y0 = b[1];
        let mut y1 = u0 * y0;
        b[1] = y0 - y1;
        for j in 2..id {
            let xs = y1;
            y0 = b[j];
            y1 = u0 * y0;
            b[j] = y0 - y1 + xs;
        }
        b[id] = y1;
    }
}

/// AppParCurves::BernsteinMatrix
pub fn bernstein_matrix(nb_poles: i32, u: &Vector, a: &mut Matrix) {
    let mut b = vec![0.0f64; nb_poles.max(2) as usize];
    let n = nb_poles;
    for i in u.lower()..=u.upper() {
        let u0 = u[i];
        let u1 = 1. - u0;
        bernstein_base(&mut b, n, u0);
        a[(i, 1)] = u1 * b[1];
        a[(i, n)] = u0 * b[(n - 1) as usize];
        for j in 2..=n - 1 {
            a[(i, j)] = u1 * b[j as usize] + u0 * b[(j - 1) as usize];
        }
    }
}

/// AppParCurves::Bernstein: values and first derivatives.
pub fn bernstein(nb_poles: i32, u: &Vector, a: &mut Matrix, da: &mut Matrix) {
    let mut b = vec![0.0f64; nb_poles.max(2) as usize];
    let n = nb_poles;
    let ndeg = n - 1;
    for i in u.lower()..=u.upper() {
        let u0 = u[i];
        let u1 = 1. - u0;
        bernstein_base(&mut b, n, u0);
        da[(i, 1)] = -ndeg as f64 * b[1];
        da[(i, n)] = ndeg as f64 * b[(n - 1) as usize];
        a[(i, 1)] = u1 * b[1];
        a[(i, n)] = u0 * b[(n - 1) as usize];
        for j in 2..=n - 1 {
            let bj = b[j as usize];
            let bj1 = b[(j - 1) as usize];
            da[(i, j)] = ndeg as f64 * (bj1 - bj);
            a[(i, j)] = u1 * bj + u0 * bj1;
        }
    }
}

/// AppParCurves::SecondDerivativeBernstein
pub fn second_derivative_bernstein(u: f64, dda: &mut Vector) {
    let nb_poles = dda.length();
    let deg = nb_poles - 1;
    let n4 = (deg * (deg - 1)) as f64;
    let l = dda.lower();
    let at = |i: i32, v: f64, d: &mut Vector| d[l + i - 1] = v;
    if deg == 1 {
        at(1, 0.0, dda);
        at(2, 0.0, dda);
    } else if deg == 2 {
        at(1, 2.0, dda);
        at(2, -4.0, dda);
        at(3, 2.0, dda);
    } else {
        let mut b = vec![0.0f64; deg as usize];
        b[1] = 1.;
        for id in 2..=deg - 1 {
            let id = id as usize;
            let mut y0 = b[1];
            let mut y1 = u * y0;
            b[1] = y0 - y1;
            for j in 2..id {
                let xs = y1;
                y0 = b[j];
                y1 = u * y0;
                b[j] = y0 - y1 + xs;
            }
            b[id] = y1;
        }
        let d = deg as usize;
        at(1, n4 * b[1], dda);
        at(2, n4 * (-2.0 * b[1] + b[2]), dda);
        at(deg, n4 * (b[d - 2] - 2.0 * b[d - 1]), dda);
        at(deg + 1, n4 * b[d - 1], dda);
        for j in 2..=deg - 2 {
            let j = j as usize;
            at(j as i32 + 1, n4 * (b[j - 1] - 2.0 * b[j] + b[j + 1]), dda);
        }
    }
}

/// AppParCurves::SplineFunction: B-spline basis values A and derivatives DA at the parameters, and the index of
/// the first non-zero function (minus one) per row.
pub fn spline_function(nbpoles: i32, deg: i32, parameters: &Vector, flatknots: &Vector, a: &mut Matrix, da: &mut Matrix, index: &mut IntegerVector) {
    let deg1 = deg + 1;
    let fk = flatknots.as_slice();
    let fl = flatknots.lower();
    let k = |i: i32| fk[(i - fl) as usize];
    let mut locpoles = vec![0.0f64; (deg1 + 1) as usize];
    let mut locdpoles = vec![0.0f64; (deg1 + 1) as usize];
    for i in parameters.lower()..=parameters.upper() {
        let u = parameters[i];
        // BSplCLib::LocateParameter on the flat knots (lower bound 1 in OCCT: indices are 1-based).
        let (kindex, _newu) = bsplclib::locate_parameter_flat(deg, fk, u, false, deg1, nbpoles + 1);
        let oldkindex = kindex;
        index[i] = kindex - deg - 1;
        locpoles[1] = 1.0;
        for qq in 2..=deg {
            locpoles[qq as usize] = 0.0;
            for pp in 1..=qq - 1 {
                let inverse = 1.0 / (k(kindex + pp) - k(kindex - qq + pp + 1));
                let saved = (u - k(kindex - qq + pp + 1)) * inverse * locpoles[pp as usize];
                locpoles[pp as usize] *= (k(kindex + pp) - u) * inverse;
                locpoles[pp as usize] += locpoles[qq as usize];
                locpoles[qq as usize] = saved;
            }
        }
        let qq = deg + 1;
        for pp in 1..=deg as usize {
            locdpoles[pp] = locpoles[pp];
        }
        let mut locqq = 0.0;
        let mut locdqq = 0.0;
        for pp in 1..=deg {
            let p = pp as usize;
            let inverse = 1.0 / (k(kindex + pp) - k(kindex - qq + pp + 1));
            let mut saved = (u - k(kindex - qq + pp + 1)) * inverse * locpoles[p];
            locpoles[p] *= (k(kindex + pp) - u) * inverse;
            locpoles[p] += locqq;
            locqq = saved;
            let local_inverse = deg as f64 * inverse;
            saved = local_inverse * locdpoles[p];
            locdpoles[p] *= -local_inverse;
            locdpoles[p] += locdqq;
            locdqq = saved;
        }
        locpoles[qq as usize] = locqq;
        locdpoles[qq as usize] = locdqq;
        for j in 1..=deg1 {
            let theindex = j + oldkindex - deg1;
            a[(i, theindex)] = locpoles[j as usize];
            da[(i, theindex)] = locdpoles[j as usize];
        }
        for j in 1..oldkindex - deg {
            a[(i, j)] = 0.0;
            da[(i, j)] = 0.0;
        }
        for j in oldkindex + 1..=nbpoles {
            a[(i, j)] = 0.0;
            da[(i, j)] = 0.0;
        }
    }
}
