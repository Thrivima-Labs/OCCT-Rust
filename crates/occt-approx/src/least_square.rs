//! AppParCurves_LeastSquare.gxx: least-squares fit of Bezier or B-spline poles to a MultiLine, with point,
//! tangency and curvature constraints at the ends. Generic over the line tool (OCCT instantiates it as
//! AppDef_TheLeastSquares, AppDef_ParLeastSquareOf*, AppDef_BSpParLeastSquareOf*, and the GeomInt/BRepApprox
//! ones); ported once.
//!
//! Faithful quirk: `perform` without lambdas does not return after the plain (non-tangency) resolution: it
//! falls through to the block solve of the tangency case and overwrites the free poles with that second
//! solution, as OCCT does.

use crate::app_par_curves::{bernstein, spline_function, Constraint, MultiBSpCurve, MultiCurve, MultiPoint};
use crate::error::{Error, Result};
use crate::line_tool::MultiLineTool;
use occt_math::recipes::{dactcl_decompose, dactcl_solve};
use occt_math::{Householder, IntegerVector, Matrix, Vector};

const DACTCL_PIVOT: f64 = 1.0e-20;

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn dot2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// CheckTangents (3D points): reverses every tangent if one 3D tangent points against the chord.
fn check_tangents3(p1: &[[f64; 3]], p2: &[[f64; 3]], t3: &mut [[f64; 3]], t2: &mut [[f64; 2]]) {
    if t3.len() != p1.len() {
        return;
    }
    let mut change = false;
    for i in 0..p1.len() {
        let v1 = [p2[i][0] - p1[i][0], p2[i][1] - p1[i][1], p2[i][2] - p1[i][2]];
        if dot3(v1, t3[i]) < 0.0 {
            change = true;
            break;
        }
    }
    if !change {
        return;
    }
    for t in t3.iter_mut() {
        *t = [-t[0], -t[1], -t[2]];
    }
    for t in t2.iter_mut() {
        *t = [-t[0], -t[1]];
    }
}

/// CheckTangents (2D points): reverses each 2D tangent pointing against its chord.
fn check_tangents2(p1: &[[f64; 2]], p2: &[[f64; 2]], t2: &mut [[f64; 2]]) {
    for i in 0..p1.len() {
        let v1 = [p2[i][0] - p1[i][0], p2[i][1] - p1[i][1]];
        if dot2(v1, t2[i]) < 0.0 {
            t2[i] = [-t2[i][0], -t2[i][1]];
        }
    }
}

/// AppParCurves_LeastSquare
#[derive(Clone, Debug)]
pub struct LeastSquare {
    first_constraint: Constraint,
    last_constraint: Constraint,
    scu: MultiBSpCurve,
    mypoles: Matrix,
    a: Matrix,
    da: Matrix,
    b2: Matrix,
    mypoints: Matrix,
    vflatknots: Vector,
    vec1t: Vector,
    vec1c: Vector,
    vec2t: Vector,
    vec2c: Vector,
    the_error: Matrix,
    myindex: IntegerVector,
    lambda1: f64,
    lambda2: f64,
    myknots: Option<Vec<f64>>,
    mymults: Option<Vec<i32>>,
    nbpoles: i32,
    deg: i32,
    nb_p: i32,
    nb_p2d: i32,
    na: i32,
    nlignes: i32,
    ninc: i32,
    resinit: i32,
    resfin: i32,
    first_p: i32,
    last_p: i32,
    myfirstp: i32,
    mylastp: i32,
    done: bool,
    iscalculated: bool,
    isready: bool,
}

fn the_first_point(c: Constraint, p: i32) -> i32 {
    if c == Constraint::NoConstraint {
        p
    } else {
        p + 1
    }
}
fn the_last_point(c: Constraint, p: i32) -> i32 {
    if c == Constraint::NoConstraint {
        p
    } else {
        p - 1
    }
}

impl LeastSquare {
    fn alloc<L: MultiLineTool>(ssp: &L, first_point: i32, last_point: i32, fc: Constraint, lc: Constraint, nb_pol: i32, flat_len: i32) -> Self {
        let ncol = ssp.nb_p3d() * 3 + ssp.nb_p2d() * 2;
        let tf = the_first_point(fc, first_point);
        let tl = the_last_point(lc, last_point);
        LeastSquare {
            first_constraint: fc,
            last_constraint: lc,
            scu: MultiBSpCurve::new(nb_pol),
            mypoles: Matrix::new(1, nb_pol, 1, ncol),
            a: Matrix::new(first_point, last_point, 1, nb_pol),
            da: Matrix::new(first_point, last_point, 1, nb_pol),
            b2: Matrix::new(tf, tf.max(tl), 1, ncol),
            mypoints: Matrix::new(first_point, last_point, 1, ncol),
            vflatknots: Vector::new(1, flat_len),
            vec1t: Vector::new(1, ncol),
            vec1c: Vector::new(1, ncol),
            vec2t: Vector::new(1, ncol),
            vec2c: Vector::new(1, ncol),
            the_error: Matrix::with_value(first_point, last_point, 1, ssp.nb_p3d() + ssp.nb_p2d(), 0.0),
            myindex: IntegerVector::with_value(first_point, last_point, 0),
            lambda1: 0.0,
            lambda2: 0.0,
            myknots: None,
            mymults: None,
            nbpoles: nb_pol,
            deg: 0,
            nb_p: 0,
            nb_p2d: 0,
            na: 0,
            nlignes: 0,
            ninc: 0,
            resinit: 0,
            resfin: 0,
            first_p: 0,
            last_p: 0,
            myfirstp: 0,
            mylastp: 0,
            done: false,
            iscalculated: false,
            isready: false,
        }
    }

    /// LeastSquare(SSP, FirstPoint, LastPoint, FirstCons, LastCons, NbPol): Bezier, Perform not called.
    pub fn new<L: MultiLineTool>(ssp: &L, first_point: i32, last_point: i32, fc: Constraint, lc: Constraint, nb_pol: i32) -> Self {
        let mut s = Self::alloc(ssp, first_point, last_point, fc, lc, nb_pol, 1);
        s.init(ssp, first_point, last_point);
        s
    }

    /// LeastSquare(SSP, FirstPoint, LastPoint, FirstCons, LastCons, Parameters, NbPol): Bezier, performed.
    pub fn with_parameters<L: MultiLineTool>(ssp: &L, first_point: i32, last_point: i32, fc: Constraint, lc: Constraint, parameters: &Vector, nb_pol: i32) -> Self {
        let mut s = Self::new(ssp, first_point, last_point, fc, lc, nb_pol);
        s.perform(parameters);
        s
    }

    /// LeastSquare(SSP, Knots, Mults, FirstPoint, LastPoint, FirstCons, LastCons, NbPol): B-spline.
    pub fn new_bspline<L: MultiLineTool>(ssp: &L, knots: &[f64], mults: &[i32], first_point: i32, last_point: i32, fc: Constraint, lc: Constraint, nb_pol: i32) -> Self {
        let flat_len: i32 = mults.iter().sum();
        let mut s = Self::alloc(ssp, first_point, last_point, fc, lc, nb_pol, flat_len);
        s.myknots = Some(knots.to_vec());
        s.mymults = Some(mults.to_vec());
        s.scu.set_knots(knots);
        s.scu.set_multiplicities(mults);
        s.init(ssp, first_point, last_point);
        s
    }

    /// The B-spline constructor with Parameters: performed.
    pub fn new_bspline_with_parameters<L: MultiLineTool>(
        ssp: &L,
        knots: &[f64],
        mults: &[i32],
        first_point: i32,
        last_point: i32,
        fc: Constraint,
        lc: Constraint,
        parameters: &Vector,
        nb_pol: i32,
    ) -> Self {
        let mut s = Self::new_bspline(ssp, knots, mults, first_point, last_point, fc, lc, nb_pol);
        s.perform(parameters);
        s
    }

    fn init<L: MultiLineTool>(&mut self, ssp: &L, first_point: i32, last_point: i32) {
        self.iscalculated = false;
        self.isready = true;
        self.myfirstp = first_point;
        self.mylastp = last_point;
        self.first_p = the_first_point(self.first_constraint, self.myfirstp);
        self.last_p = the_last_point(self.last_constraint, self.mylastp);

        self.nb_p2d = ssp.nb_p2d();
        self.nb_p = ssp.nb_p3d();
        let (nb_p, nb_p2d) = (self.nb_p, self.nb_p2d);
        let mut tab_p = vec![[0.0; 3]; nb_p as usize];
        let mut tab_p2d = vec![[0.0; 2]; nb_p2d as usize];

        self.deg = self.nbpoles - 1;
        if let (Some(mults), Some(knots)) = (&self.mymults, &self.myknots) {
            let sum: i32 = mults.iter().sum();
            self.deg = sum - self.nbpoles - 1;
            let mut k = 1;
            for (i, &kn) in knots.iter().enumerate() {
                for _ in 1..=mults[i] {
                    self.vflatknots[k] = kn;
                    k += 1;
                }
            }
        }

        let mut fc = self.first_constraint;
        let mut v1t = std::mem::replace(&mut self.vec1t, Vector::new(1, 1));
        let mut v1c = std::mem::replace(&mut self.vec1c, Vector::new(1, 1));
        self.affect(ssp, first_point, &mut fc, &mut v1t, &mut v1c);
        self.first_constraint = fc;
        self.vec1t = v1t;
        self.vec1c = v1c;
        let mut lc = self.last_constraint;
        let mut v2t = std::mem::replace(&mut self.vec2t, Vector::new(1, 1));
        let mut v2c = std::mem::replace(&mut self.vec2c, Vector::new(1, 1));
        self.affect(ssp, last_point, &mut lc, &mut v2t, &mut v2c);
        self.last_constraint = lc;
        self.vec2t = v2t;
        self.vec2c = v2c;

        for j in self.myfirstp..=self.mylastp {
            let mut i2 = 1;
            ssp.value(j, &mut tab_p, &mut tab_p2d);
            for p in &tab_p {
                self.mypoints[(j, i2)] = p[0];
                self.mypoints[(j, i2 + 1)] = p[1];
                self.mypoints[(j, i2 + 2)] = p[2];
                i2 += 3;
            }
            for p in &tab_p2d {
                self.mypoints[(j, i2)] = p[0];
                self.mypoints[(j, i2 + 1)] = p[1];
                i2 += 2;
            }
        }

        let mut pole1 = MultiPoint::new(nb_p, nb_p2d);
        let mut pole_n = MultiPoint::new(nb_p, nb_p2d);
        let ncol = self.mypoles.col_number();
        let fcn = self.first_constraint;
        let lcn = self.last_constraint;
        let is_pt = |c: Constraint| c == Constraint::PassPoint || c == Constraint::TangencyPoint || c == Constraint::CurvaturePoint;
        if is_pt(fcn) {
            let mut i2 = 1;
            for i in 1..=nb_p {
                let p = [self.mypoints[(self.myfirstp, i2)], self.mypoints[(self.myfirstp, i2 + 1)], self.mypoints[(self.myfirstp, i2 + 2)]];
                pole1.set_point(i, p);
                i2 += 3;
            }
            for i in 1..=nb_p2d {
                let p = [self.mypoints[(self.myfirstp, i2)], self.mypoints[(self.myfirstp, i2 + 1)]];
                pole1.set_point2d(i + nb_p, p);
                i2 += 2;
            }
            for i in 1..=ncol {
                self.mypoles[(1, i)] = self.mypoints[(self.myfirstp, i)];
            }
        }
        if is_pt(lcn) {
            let mut i2 = 1;
            for i in 1..=nb_p {
                let p = [self.mypoints[(self.mylastp, i2)], self.mypoints[(self.mylastp, i2 + 1)], self.mypoints[(self.mylastp, i2 + 2)]];
                pole_n.set_point(i, p);
                i2 += 3;
            }
            for i in 1..=nb_p2d {
                let p = [self.mypoints[(self.mylastp, i2)], self.mypoints[(self.mylastp, i2 + 1)]];
                pole_n.set_point2d(i + nb_p, p);
                i2 += 2;
            }
            for i in 1..=ncol {
                self.mypoles[(self.nbpoles, i)] = self.mypoints[(self.mylastp, i)];
            }
        }

        let nbpoles = self.nbpoles;
        // The resinit/resfin table. OCCT's branches for Tangency/Curvature first use `if` (not `else if`)
        // for the Pass/Tangency tests: the outcome is the same as a plain match.
        self.resinit = match fcn {
            Constraint::NoConstraint => 1,
            Constraint::PassPoint => 2,
            Constraint::TangencyPoint => 3,
            Constraint::CurvaturePoint => 4,
        };
        let _ = self.scu.curve.set_value(1, pole1);
        match lcn {
            Constraint::NoConstraint => self.resfin = nbpoles,
            Constraint::PassPoint => {
                self.resfin = nbpoles - 1;
                let _ = self.scu.curve.set_value(nbpoles, pole_n);
            }
            Constraint::TangencyPoint => {
                self.resfin = nbpoles - 2;
                let _ = self.scu.curve.set_value(nbpoles, pole_n);
            }
            Constraint::CurvaturePoint => {
                self.resfin = nbpoles - 3;
                let _ = self.scu.curve.set_value(nbpoles, pole_n);
            }
        }

        let nincx = self.resfin - self.resinit + 1;
        if nincx < 1 {
            self.isready = false;
            return;
        }
        let neq = self.last_p - self.first_p + 1;
        self.na = 3 * nb_p + 2 * nb_p2d;
        self.nlignes = self.na * neq;
        self.ninc = self.na * nincx;
        if self.first_constraint >= Constraint::TangencyPoint {
            self.ninc += 1;
        }
        if self.last_constraint >= Constraint::TangencyPoint {
            self.ninc += 1;
        }
    }

    /// Affect: reads the tangent (and curvature) at `index`, downgrading the constraint when the line has none.
    fn affect<L: MultiLineTool>(&self, ssp: &L, index: i32, cons: &mut Constraint, vt: &mut Vector, vc: &mut Vector) {
        if *cons < Constraint::TangencyPoint {
            return;
        }
        let (nb_p, nb_p2d) = (self.nb_p, self.nb_p2d);
        let mut tab_v = vec![[0.0; 3]; nb_p.max(1) as usize];
        let mut tab_v2d = vec![[0.0; 2]; nb_p2d.max(1) as usize];
        let tv = |v: &mut Vec<[f64; 3]>| if nb_p == 0 { 0 } else { v.len() };
        let _ = tv;
        let (n3, n2) = (nb_p as usize, nb_p2d as usize);
        let mut ok = false;
        if *cons == Constraint::CurvaturePoint {
            ok = ssp.curvature(index, &mut tab_v[..n3], &mut tab_v2d[..n2]);
            if !ok {
                *cons = Constraint::TangencyPoint;
            }
            if ok {
                let mut i2 = 1;
                for v in &tab_v[..n3] {
                    vc[i2] = v[0];
                    vc[i2 + 1] = v[1];
                    vc[i2 + 2] = v[2];
                    i2 += 3;
                }
                for v in &tab_v2d[..n2] {
                    vc[i2] = v[0];
                    vc[i2 + 1] = v[1];
                    i2 += 2;
                }
            }
        }
        let _ = ok;
        if *cons >= Constraint::TangencyPoint {
            let ok = ssp.tangency(index, &mut tab_v[..n3], &mut tab_v2d[..n2]);
            if !ok {
                *cons = Constraint::PassPoint;
            }
            if ok {
                let mut a1 = vec![[0.0; 3]; nb_p.max(1) as usize];
                let mut a2 = vec![[0.0; 3]; nb_p.max(1) as usize];
                let (i_a, i_b) = if index < ssp.last_point() { (index, index + 1) } else { (index - 1, index) };
                if nb_p != 0 {
                    let mut dummy: [[f64; 2]; 0] = [];
                    ssp.value(i_a, &mut a1[..n3], &mut dummy);
                    ssp.value(i_b, &mut a2[..n3], &mut dummy);
                    // OCCT passes the full TabV (length mynbP == nbP here).
                    check_tangents3(&a1[..n3], &a2[..n3], &mut tab_v[..n3], &mut tab_v2d);
                } else if nb_p2d != 0 {
                    let mut b1 = vec![[0.0; 2]; n2];
                    let mut b2 = vec![[0.0; 2]; n2];
                    ssp.value(i_a, &mut [], &mut b1);
                    ssp.value(i_b, &mut [], &mut b2);
                    check_tangents2(&b1, &b2, &mut tab_v2d[..n2]);
                }
                let mut i2 = 1;
                for v in &tab_v[..n3] {
                    vt[i2] = v[0];
                    vt[i2 + 1] = v[1];
                    vt[i2 + 2] = v[2];
                    i2 += 3;
                }
                for v in &tab_v2d[..n2] {
                    vt[i2] = v[0];
                    vt[i2 + 1] = v[1];
                    i2 += 2;
                }
            }
        }
    }

    fn compute_function(&mut self, parameters: &Vector) {
        if self.myknots.is_none() {
            bernstein(self.nbpoles, parameters, &mut self.a, &mut self.da);
        } else {
            spline_function(self.nbpoles, self.deg, parameters, &self.vflatknots, &mut self.a, &mut self.da, &mut self.myindex);
        }
    }

    /// Perform(Parameters)
    pub fn perform(&mut self, parameters: &Vector) {
        self.done = false;
        if !self.isready {
            return;
        }
        let nbpoles = self.nbpoles;
        let nbpol1 = nbpoles - 1;
        let ninc1 = self.ninc - 1;
        self.iscalculated = false;
        self.compute_function(parameters);
        let (fc, lc) = (self.first_constraint, self.last_constraint);
        let ncol = self.b2.col_number();
        if fc != Constraint::TangencyPoint && lc != Constraint::TangencyPoint {
            if fc == Constraint::NoConstraint {
                if lc == Constraint::NoConstraint {
                    match Householder::new(&self.a, &self.mypoints, 1.0e-20) {
                        Ok(h) if h.is_done() => {
                            self.done = true;
                            if let Ok(v) = h.all_values() {
                                self.mypoles.assign(v);
                            }
                        }
                        _ => self.done = false,
                    }
                    return;
                } else {
                    for j in self.first_p..=self.last_p {
                        let ad1 = self.a[(j, nbpoles)];
                        for i in 1..=ncol {
                            self.b2[(j, i)] = self.mypoints[(j, i)] - ad1 * self.mypoles[(nbpoles, i)];
                        }
                    }
                }
            } else if fc == Constraint::PassPoint {
                if lc == Constraint::NoConstraint {
                    for j in self.first_p..=self.last_p {
                        let a0 = self.a[(j, 1)];
                        for i in 1..=ncol {
                            self.b2[(j, i)] = self.mypoints[(j, i)] - a0 * self.mypoles[(1, i)];
                        }
                    }
                } else if lc == Constraint::PassPoint {
                    for j in self.first_p..=self.last_p {
                        let a0 = self.a[(j, 1)];
                        let ad1 = self.a[(j, nbpoles)];
                        for i in 1..=ncol {
                            self.b2[(j, i)] = self.mypoints[(j, i)] - a0 * self.mypoles[(1, i)] - ad1 * self.mypoles[(nbpoles, i)];
                        }
                    }
                }
            }
            let nincx = self.resfin - self.resinit + 1;
            if nincx < 1 {
                self.done = true;
                return;
            }
            let mut index = IntegerVector::new(1, nincx);
            self.search_index(&mut index);
            let mut mytab = Matrix::with_value(self.resinit, self.resfin, 1, ncol, 0.0);
            let mut the_aa = Vector::with_value(1, index[nincx], 0.0);
            let mut my_tabb = Vector::with_value(1, nincx, 0.0);
            self.make_taa_mat(&mut the_aa, &mut mytab);
            dactcl_decompose(&mut the_aa, &index, DACTCL_PIVOT);
            for j in 1..=ncol {
                let mut kk2 = 1;
                for i in self.resinit..=self.resfin {
                    my_tabb[kk2] = mytab[(i, j)];
                    kk2 += 1;
                }
                dactcl_solve(&the_aa, &mut my_tabb, &index, DACTCL_PIVOT);
                let mut i2 = 1;
                for k in self.resinit..=self.resfin {
                    self.mypoles[(k, j)] = my_tabb[i2];
                    i2 += 1;
                }
            }
            self.done = true;
        }

        // Tangency case (reached by every constraint combination but NoConstraint/NoConstraint).
        let nincx = self.resfin - self.resinit + 1;
        let nincx2 = 2 * nincx;
        let ninc = self.ninc;
        let mut internal_index = IntegerVector::new(1, nincx.max(1));
        if nincx >= 1 {
            let mut ii = IntegerVector::new(1, nincx);
            self.search_index(&mut ii);
            internal_index = ii;
        }
        let mut index = IntegerVector::new(1, ninc);
        let mut l = 1;
        if self.resinit <= self.resfin {
            for j in 0..=self.na - 1 {
                let deport = j * internal_index[nincx];
                for i in 1..=nincx {
                    index[l] = internal_index[i] + deport;
                    l += 1;
                }
            }
        }
        if self.resinit > self.resfin {
            index[1] = 1;
        }
        if ninc1 > 1 && fc >= Constraint::TangencyPoint && lc >= Constraint::TangencyPoint {
            index[ninc1] = index[ninc1 - 1] + ninc1;
        }
        if fc >= Constraint::TangencyPoint || lc >= Constraint::TangencyPoint {
            index[ninc] = index[ninc - 1] + ninc;
        }
        let mut the_a = Vector::with_value(1, index[ninc], 0.0);
        let mut my_tab = Vector::with_value(1, ninc, 0.0);
        self.make_taa_vec(&mut the_a, &mut my_tab);
        let _ = dactcl_decompose(&mut the_a, &index, DACTCL_PIVOT);
        let error = dactcl_solve(&the_a, &mut my_tab, &index, DACTCL_PIVOT);
        if error == 0 {
            self.done = true;
        }
        if fc >= Constraint::TangencyPoint && lc >= Constraint::TangencyPoint {
            self.lambda1 = my_tab[ninc1];
            self.lambda2 = my_tab[ninc];
        } else if fc >= Constraint::TangencyPoint {
            self.lambda1 = my_tab[ninc];
        } else if lc >= Constraint::TangencyPoint {
            self.lambda2 = my_tab[ninc];
        }
        let (l1, l2) = (self.lambda1, self.lambda2);
        let mut k = 1;
        let mut i2 = 1;
        for _ci in 1..=self.nb_p {
            let (k1, k2) = (k + 1, k + 2);
            for j in self.resinit..=self.resfin {
                self.mypoles[(j, k)] = my_tab[i2];
                self.mypoles[(j, k1)] = my_tab[i2 + nincx];
                self.mypoles[(j, k2)] = my_tab[i2 + nincx2];
                i2 += 1;
            }
            if fc >= Constraint::TangencyPoint {
                for kk in [k, k1, k2] {
                    self.mypoles[(2, kk)] = self.mypoints[(self.myfirstp, kk)] + l1 * self.vec1t[kk];
                }
            }
            if lc >= Constraint::TangencyPoint {
                for kk in [k, k1, k2] {
                    self.mypoles[(nbpol1, kk)] = self.mypoints[(self.mylastp, kk)] - l2 * self.vec2t[kk];
                }
            }
            k += 3;
            i2 += nincx2;
        }
        for _ci in 1..=self.nb_p2d {
            let k1 = k + 1;
            for j in self.resinit..=self.resfin {
                self.mypoles[(j, k)] = my_tab[i2];
                self.mypoles[(j, k1)] = my_tab[i2 + nincx];
                i2 += 1;
            }
            if fc >= Constraint::TangencyPoint {
                for kk in [k, k1] {
                    self.mypoles[(2, kk)] = self.mypoints[(self.myfirstp, kk)] + l1 * self.vec1t[kk];
                }
            }
            if lc >= Constraint::TangencyPoint {
                for kk in [k, k1] {
                    self.mypoles[(nbpol1, kk)] = self.mypoints[(self.mylastp, kk)] - l2 * self.vec2t[kk];
                }
            }
            k += 2;
            i2 += nincx;
        }
    }

    /// Perform(Parameters, V1t, V2t, l1, l2): tangency at both ends with the given vectors.
    pub fn perform_tangents(&mut self, parameters: &Vector, v1t: &Vector, v2t: &Vector, l1: f64, l2: f64) {
        self.done = false;
        if !self.isready {
            return;
        }
        let (lower1, lower2) = (v1t.lower(), v2t.lower());
        self.resinit = 3;
        self.resfin = self.nbpoles - 2;
        let nincx = self.resfin - self.resinit + 1;
        self.ninc = self.na * nincx + 2;
        self.first_constraint = Constraint::TangencyPoint;
        self.last_constraint = Constraint::TangencyPoint;
        for i in 1..=self.vec1t.upper() {
            self.vec1t[i] = v1t[i + lower1 - 1];
            self.vec2t[i] = v2t[i + lower2 - 1];
        }
        self.perform_lambdas(parameters, l1, l2);
    }

    /// Perform(Parameters, V1t, V2t, V1c, V2c, l1, l2): curvature at both ends.
    pub fn perform_curvatures(&mut self, parameters: &Vector, v1t: &Vector, v2t: &Vector, v1c: &Vector, v2c: &Vector, l1: f64, l2: f64) {
        self.done = false;
        if !self.isready {
            return;
        }
        let (lower1, lower2) = (v1t.lower(), v2t.lower());
        let (lowc1, lowc2) = (v1c.lower(), v2c.lower());
        self.resinit = 4;
        self.resfin = self.nbpoles - 3;
        let nincx = self.resfin - self.resinit + 1;
        self.ninc = self.na * nincx + 2;
        self.first_constraint = Constraint::CurvaturePoint;
        self.last_constraint = Constraint::CurvaturePoint;
        for i in 1..=self.vec1t.upper() {
            self.vec1t[i] = v1t[i + lower1 - 1];
            self.vec2t[i] = v2t[i + lower2 - 1];
            self.vec1c[i] = v1c[i + lowc1 - 1];
            self.vec2c[i] = v2c[i + lowc2 - 1];
        }
        self.perform_lambdas(parameters, l1, l2);
    }

    /// Perform(Parameters, l1, l2): the tangent lengths are given.
    pub fn perform_lambdas(&mut self, parameters: &Vector, l1: f64, l2: f64) {
        self.done = false;
        if !self.isready {
            return;
        }
        let (fc, lc) = (self.first_constraint, self.last_constraint);
        if fc < Constraint::TangencyPoint && lc < Constraint::TangencyPoint {
            self.perform(parameters);
            return;
        }
        self.iscalculated = false;
        self.lambda1 = l1;
        self.lambda2 = l2;
        let deg = self.deg as f64;
        let l11 = deg * l1;
        let l22 = deg * l2;
        let nbpoles = self.nbpoles;
        self.compute_function(parameters);
        let ncol = self.mypoles.col_number();
        if fc >= Constraint::TangencyPoint {
            for i in 1..=ncol {
                self.mypoles[(2, i)] = self.mypoints[(self.myfirstp, i)] + l1 * self.vec1t[i];
            }
        }
        if fc == Constraint::CurvaturePoint {
            for i in 1..=ncol {
                self.mypoles[(3, i)] = 2.0 * self.mypoles[(2, i)] - self.mypoles[(1, i)] + l11 * l11 * self.vec1c[i] / (deg * (deg - 1.0));
            }
        }
        if lc >= Constraint::TangencyPoint {
            for i in 1..=ncol {
                self.mypoles[(nbpoles - 1, i)] = self.mypoints[(self.mylastp, i)] - l2 * self.vec2t[i];
            }
        }
        if lc == Constraint::CurvaturePoint {
            for i in 1..=ncol {
                self.mypoles[(nbpoles - 2, i)] = 2.0 * self.mypoles[(nbpoles - 1, i)] - self.mypoles[(nbpoles, i)] + l22 * l22 * self.vec2c[i] / (deg * (deg - 1.0));
            }
        }
        if self.resinit > self.resfin {
            self.done = true;
            return;
        }
        let (fp, lp) = (self.first_p, self.last_p);
        // B2 = points minus the contribution of the fixed poles, in OCCT's operation order per case.
        let fixed: &[i32] = match (fc, lc) {
            (Constraint::NoConstraint, Constraint::TangencyPoint) => &[-1, -2],
            (Constraint::NoConstraint, Constraint::CurvaturePoint) => &[-1, -2, -3],
            (Constraint::PassPoint, Constraint::TangencyPoint) => &[1, -1, -2],
            (Constraint::PassPoint, Constraint::CurvaturePoint) => &[1, -1, -2, -3],
            (Constraint::TangencyPoint, Constraint::NoConstraint) => &[1, 2],
            (Constraint::TangencyPoint, Constraint::PassPoint) => &[1, -1, 2],
            (Constraint::TangencyPoint, Constraint::TangencyPoint) => &[1, -1, 2, -2],
            (Constraint::CurvaturePoint, Constraint::NoConstraint) => &[1, 2, 3],
            (Constraint::CurvaturePoint, Constraint::PassPoint) => &[1, 2, 3, -1],
            (Constraint::CurvaturePoint, Constraint::TangencyPoint) => &[1, 2, 3, -1, -2],
            (Constraint::CurvaturePoint, Constraint::CurvaturePoint) => &[1, 2, 3, -1, -2, -3],
            // TangencyPoint/CurvaturePoint has no branch in OCCT: B2 keeps its previous values.
            _ => &[],
        };
        if !fixed.is_empty() {
            for j in fp..=lp {
                let cols: Vec<(f64, i32)> = fixed
                    .iter()
                    .map(|&c| {
                        let pole = if c > 0 { c } else { nbpoles + 1 + c };
                        (self.a[(j, pole)], pole)
                    })
                    .collect();
                for i in 1..=ncol {
                    let mut v = self.mypoints[(j, i)];
                    for &(aj, pole) in &cols {
                        v -= aj * self.mypoles[(pole, i)];
                    }
                    self.b2[(j, i)] = v;
                }
            }
        }
        let nincx = self.resfin - self.resinit + 1;
        let mut mytab = Matrix::with_value(self.resinit, self.resfin, 1, ncol, 0.0);
        let mut index = IntegerVector::new(1, nincx);
        self.search_index(&mut index);
        let mut aa = Vector::with_value(1, index[nincx], 0.0);
        self.make_taa_mat(&mut aa, &mut mytab);
        let mut my_tabb = Vector::with_value(1, nincx, 0.0);
        dactcl_decompose(&mut aa, &index, DACTCL_PIVOT);
        for j in 1..=ncol {
            let mut kk2 = 1;
            for i in self.resinit..=self.resfin {
                my_tabb[kk2] = mytab[(i, j)];
                kk2 += 1;
            }
            dactcl_solve(&aa, &mut my_tabb, &index, DACTCL_PIVOT);
            let mut i2 = 1;
            for k in self.resinit..=self.resfin {
                self.mypoles[(k, j)] = my_tabb[i2];
                i2 += 1;
            }
        }
        self.done = true;
    }

    /// Error(F, MaxE3d, MaxE2d): StdFail_NotDone when not done.
    pub fn error(&mut self) -> Result<(f64, f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("AppParCurves_LeastSquare::Error"));
        }
        let mut max3 = 0.0f64;
        let mut max2 = 0.0f64;
        let mut f = 0.0;
        let mut i2 = 1;
        let nbpoles = self.nbpoles;
        let mut px = vec![0.0; nbpoles as usize + 1];
        let mut py = vec![0.0; nbpoles as usize + 1];
        let mut pz = vec![0.0; nbpoles as usize + 1];
        for k in 1..=self.nb_p + self.nb_p2d {
            let (i21, i22) = (i2 + 1, i2 + 2);
            let is3 = k <= self.nb_p;
            for i in 1..=nbpoles {
                px[i as usize] = self.mypoles[(i, i2)];
                py[i as usize] = self.mypoles[(i, i21)];
                if is3 {
                    pz[i as usize] = self.mypoles[(i, i22)];
                }
            }
            for i in self.first_p..=self.last_p {
                let (mut aa, mut bb, mut cc) = (0.0, 0.0, 0.0);
                let indexdeb = self.myindex[i] + 1;
                let indexfin = indexdeb + self.deg;
                for j in indexdeb..=indexfin {
                    let aij = self.a[(i, j)];
                    aa += aij * px[j as usize];
                    bb += aij * py[j as usize];
                    if is3 {
                        cc += aij * pz[j as usize];
                    }
                }
                let fx = aa - self.mypoints[(i, i2)];
                let fy = bb - self.mypoints[(i, i21)];
                let mut fi = fx * fx + fy * fy;
                if is3 {
                    let fz = cc - self.mypoints[(i, i22)];
                    fi += fz * fz;
                    if fi > max3 {
                        max3 = fi;
                    }
                } else if fi > max2 {
                    max2 = fi;
                }
                self.the_error[(i, k)] = fi;
                f += fi;
            }
            i2 += if is3 { 3 } else { 2 };
        }
        Ok((f, max3.sqrt(), max2.sqrt()))
    }

    /// ErrorGradient(Grad, F, MaxE3d, MaxE2d)
    pub fn error_gradient(&mut self, grad: &mut Vector) -> Result<(f64, f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("AppParCurves_LeastSquare::ErrorGradient"));
        }
        let mut max3 = 0.0f64;
        let mut max2 = 0.0f64;
        let mut f = 0.0;
        let mut i2 = 1;
        let nbpoles = self.nbpoles;
        let mut px = vec![0.0; nbpoles as usize + 1];
        let mut py = vec![0.0; nbpoles as usize + 1];
        let mut pz = vec![0.0; nbpoles as usize + 1];
        for k in grad.lower()..=grad.upper() {
            grad[k] = 0.0;
        }
        for k in 1..=self.nb_p + self.nb_p2d {
            let (i21, i22) = (i2 + 1, i2 + 2);
            let is3 = k <= self.nb_p;
            for i in 1..=nbpoles {
                px[i as usize] = self.mypoles[(i, i2)];
                py[i as usize] = self.mypoles[(i, i21)];
                if is3 {
                    pz[i as usize] = self.mypoles[(i, i22)];
                }
            }
            for i in self.first_p..=self.last_p {
                let (mut aa, mut bb, mut cc, mut daa, mut dbb, mut dcc) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                let indexdeb = self.myindex[i] + 1;
                let indexfin = indexdeb + self.deg;
                for j in indexdeb..=indexfin {
                    let aij = self.a[(i, j)];
                    let daij = self.da[(i, j)];
                    aa += aij * px[j as usize];
                    daa += daij * px[j as usize];
                    bb += aij * py[j as usize];
                    dbb += daij * py[j as usize];
                    if is3 {
                        cc += aij * pz[j as usize];
                        dcc += daij * pz[j as usize];
                    }
                }
                let fx = aa - self.mypoints[(i, i2)];
                let fy = bb - self.mypoints[(i, i2 + 1)];
                let mut fi = fx * fx + fy * fy;
                let mut gr = 2.0 * (daa * fx + dbb * fy);
                if is3 {
                    let fz = cc - self.mypoints[(i, i2 + 2)];
                    fi += fz * fz;
                    gr += 2.0 * dcc * fz;
                    if fi > max3 {
                        max3 = fi;
                    }
                } else if fi > max2 {
                    max2 = fi;
                }
                self.the_error[(i, k)] = fi;
                grad[i] += gr;
                f += fi;
            }
            i2 += if is3 { 3 } else { 2 };
        }
        Ok((f, max3.sqrt(), max2.sqrt()))
    }

    /// Distance(): the square roots of the last errors (taken once).
    pub fn distance(&mut self) -> &Matrix {
        if !self.iscalculated {
            for i in self.myfirstp..=self.mylastp {
                for j in 1..=self.nb_p + self.nb_p2d {
                    self.the_error[(i, j)] = self.the_error[(i, j)].sqrt();
                }
            }
            self.iscalculated = true;
        }
        &self.the_error
    }

    pub fn first_lambda(&self) -> f64 {
        self.lambda1
    }
    pub fn last_lambda(&self) -> f64 {
        self.lambda2
    }
    pub fn is_done(&self) -> bool {
        self.done
    }

    /// BezierValue(): Standard_NoSuchObject for a B-spline fit.
    pub fn bezier_value(&mut self) -> Result<MultiCurve> {
        if self.myknots.is_some() {
            return Err(Error::NoSuchObject("AppParCurves_LeastSquare::BezierValue"));
        }
        Ok(self.bspline_value()?.curve.clone())
    }

    /// BSplineValue(): StdFail_NotDone when not done.
    pub fn bspline_value(&mut self) -> Result<&MultiBSpCurve> {
        if !self.done {
            return Err(Error::NotDone("AppParCurves_LeastSquare::BSplineValue"));
        }
        let npoints = self.nb_p + self.nb_p2d;
        let mut ideb = self.resinit;
        let mut ifin = self.resfin;
        if ideb >= 2 {
            ideb = 2;
        }
        if ifin <= self.nbpoles - 1 {
            ifin = self.nbpoles - 1;
        }
        for i in ideb..=ifin {
            let mut j2 = 1;
            let mut mpole = MultiPoint::new(self.nb_p, self.nb_p2d);
            for j in 1..=self.nb_p {
                mpole.set_point(j, [self.mypoles[(i, j2)], self.mypoles[(i, j2 + 1)], self.mypoles[(i, j2 + 2)]]);
                j2 += 3;
            }
            for j in self.nb_p + 1..=npoints {
                mpole.set_point2d(j, [self.mypoles[(i, j2)], self.mypoles[(i, j2 + 1)]]);
                j2 += 2;
            }
            let _ = self.scu.curve.set_value(i, mpole);
        }
        Ok(&self.scu)
    }

    pub fn function_matrix(&self) -> Result<&Matrix> {
        if !self.done {
            return Err(Error::NotDone("AppParCurves_LeastSquare::FunctionMatrix"));
        }
        Ok(&self.a)
    }
    pub fn derivative_function_matrix(&self) -> Result<&Matrix> {
        if !self.done {
            return Err(Error::NotDone("AppParCurves_LeastSquare::DerivativeFunctionMatrix"));
        }
        Ok(&self.da)
    }
    /// FunctionMatrix without the done check (OCCT's BSpFunction reads it through its own accessor).
    pub fn a_matrix(&self) -> &Matrix {
        &self.a
    }
    pub fn da_matrix(&self) -> &Matrix {
        &self.da
    }
    pub fn points(&self) -> &Matrix {
        &self.mypoints
    }
    pub fn poles(&self) -> &Matrix {
        &self.mypoles
    }
    pub fn k_index(&self) -> &IntegerVector {
        &self.myindex
    }
    pub fn first_constraint(&self) -> Constraint {
        self.first_constraint
    }
    pub fn last_constraint(&self) -> Constraint {
        self.last_constraint
    }

    /// MakeTAA(TheA, myTAB): the full system with the tangency unknowns (vectors).
    fn make_taa_vec(&self, the_a: &mut Vector, my_tab: &mut Vector) {
        let (fc, lc) = (self.first_constraint, self.last_constraint);
        let tan1 = fc >= Constraint::TangencyPoint;
        let tan2 = lc >= Constraint::TangencyPoint;
        let mut xx = 0.0;
        let mut yy = 0.0;
        let nincx = self.resfin - self.resinit + 1;
        let neq = self.last_p - self.first_p + 1;
        let ninc = self.ninc;
        let ninc1 = if tan1 && tan2 { ninc - 1 } else { ninc };
        let myfirst = self.a.lower_row();
        let mylast = myfirst + self.nlignes - 1;
        let (mut taf1, mut taf2, mut taf3, mut tab1, mut tab2) = (0.0, 0.0, 0.0, 0.0, 0.0);
        let na1 = self.na - 1;
        let (mut v1, mut v2) = (0.0, 0.0);
        let mut my_b = Vector::with_value(myfirst, mylast, 0.0);
        let mut my_v1 = Vector::with_value(myfirst, mylast, 0.0);
        let mut my_v2 = Vector::with_value(myfirst, mylast, 0.0);
        let mut the_v1 = Vector::with_value(1, ninc, 0.0);
        let mut the_v2 = Vector::with_value(1, ninc, 0.0);
        let nbpoles = self.nbpoles;
        let (mf, ml) = (self.myfirstp, self.mylastp);
        for i in self.first_p..=self.last_p {
            let ai2 = self.a[(i, 2)];
            let aid = self.a[(i, nbpoles - 1)];
            if fc >= Constraint::PassPoint {
                xx = self.a[(i, 1)];
            }
            if tan1 {
                xx += ai2;
            }
            if lc >= Constraint::PassPoint {
                yy = self.a[(i, nbpoles)];
            }
            if tan2 {
                yy += aid;
            }
            let mut i2 = 1;
            let mut nrow = myfirst - self.first_p;
            for _ci in 1..=self.nb_p {
                let (i21, i22) = (i2 + 1, i2 + 2);
                let ix = i + nrow;
                let iy = ix + neq;
                let iz = iy + neq;
                if tan1 {
                    my_v1[ix] = ai2 * self.vec1t[i2];
                    my_v1[iy] = ai2 * self.vec1t[i21];
                    my_v1[iz] = ai2 * self.vec1t[i22];
                }
                if tan2 {
                    my_v2[ix] = -aid * self.vec2t[i2];
                    my_v2[iy] = -aid * self.vec2t[i21];
                    my_v2[iz] = -aid * self.vec2t[i22];
                }
                let p = &self.mypoints;
                my_b[ix] = p[(i, i2)] - xx * p[(mf, i2)] - yy * p[(ml, i2)];
                my_b[iy] = p[(i, i21)] - xx * p[(mf, i21)] - yy * p[(ml, i21)];
                my_b[iz] = p[(i, i22)] - xx * p[(mf, i22)] - yy * p[(ml, i22)];
                i2 += 3;
                nrow += 3 * neq;
            }
            for _ci in 1..=self.nb_p2d {
                let i21 = i2 + 1;
                let ix = i + nrow;
                let iy = ix + neq;
                if tan1 {
                    my_v1[ix] = ai2 * self.vec1t[i2];
                    my_v1[iy] = ai2 * self.vec1t[i21];
                }
                if tan2 {
                    my_v2[ix] = -aid * self.vec2t[i2];
                    my_v2[iy] = -aid * self.vec2t[i21];
                }
                let p = &self.mypoints;
                my_b[ix] = p[(i, i2)] - xx * p[(mf, i2)] - yy * p[(ml, i2)];
                my_b[iy] = p[(i, i21)] - xx * p[(mf, i21)] - yy * p[(ml, i21)];
                nrow += 2 * neq;
                i2 += 2;
            }
        }
        for k in self.first_p..=self.last_p {
            let indexdeb = self.myindex[k] + 1;
            let indexfin = indexdeb + self.deg;
            let jinit = self.resinit.max(indexdeb);
            let jfin = self.resfin.min(indexfin);
            let k1 = k + myfirst - self.first_p;
            for i in 0..=na1 {
                let nb = i * neq + k1;
                if tan1 {
                    v1 = my_v1[nb];
                }
                if tan2 {
                    v2 = my_v2[nb];
                }
                let b = my_b[nb];
                let inc = i * nincx - self.resinit + 1;
                for j in jinit..=jfin {
                    let akj = self.a[(k, j)];
                    let u = j + inc;
                    if tan1 {
                        the_v1[u] += akj * v1;
                    }
                    if tan2 {
                        the_v2[u] += akj * v2;
                    }
                    my_tab[u] += akj * b;
                }
                if tan1 {
                    taf1 += v1 * v1;
                    tab1 += v1 * b;
                }
                if tan2 {
                    taf2 += v2 * v2;
                    tab2 += v2 * b;
                }
                if tan1 && tan2 {
                    taf3 += v1 * v2;
                }
            }
        }
        if tan1 {
            the_v1[ninc1] = taf1;
            my_tab[ninc1] = tab1;
        }
        if tan2 {
            the_v2[ninc] = taf2;
            my_tab[ninc] = tab2;
        }
        if tan1 && tan2 {
            the_v2[ninc1] = taf3;
        }
        if self.resinit <= self.resfin {
            let mut index = IntegerVector::new(1, nincx);
            self.search_index(&mut index);
            let mut aa = Vector::new(1, index[nincx]);
            self.make_taa_only(&mut aa);
            let mut kk = 1;
            for _k in 1..=self.na {
                for i in 1..=aa.length() {
                    the_a[kk] = aa[i];
                    kk += 1;
                }
            }
        }
        let length = the_a.length();
        if tan1 && tan2 {
            for j in 1..=ninc1 {
                the_a[length - 2 * ninc + j + 1] = the_v1[j];
            }
            for j in 1..=ninc {
                the_a[length - ninc + j] = the_v2[j];
            }
        } else if tan1 {
            for j in 1..=ninc {
                the_a[length - ninc + j] = the_v1[j];
            }
        } else if tan2 {
            for j in 1..=ninc {
                the_a[length - ninc + j] = the_v2[j];
            }
        }
    }

    /// The packed lower triangle of TheA by knot spans (shared tail of both MakeTAA(AA...) forms).
    fn pack(&self, the_a: &Matrix, aa: &mut Vector) {
        let deg = self.deg;
        let mut i2 = 1;
        let mut iinit = self.resinit;
        let mut jinit = self.resinit;
        let mut ifin = self.resfin.min(deg + 1);
        let len = match &self.myknots {
            Some(k) => k.len() as i32,
            None => 2,
        };
        for k in 2..=len {
            for i in iinit..=ifin {
                for j in jinit..=i {
                    aa[i2] = the_a[(i, j)];
                    i2 += 1;
                }
            }
            if let Some(m) = &self.mymults {
                iinit = ifin + 1;
                let d = ifin + m[(k - 1) as usize];
                ifin = d.min(self.resfin);
                jinit = self.resinit.max(d - deg);
            }
        }
    }

    /// MakeTAA(AA, myTAB): normal matrix (packed) and right-hand sides per column.
    fn make_taa_mat(&self, aa: &mut Vector, my_tab: &mut Matrix) {
        let mut the_a = Matrix::new(self.resinit, self.resfin, self.resinit, self.resfin);
        the_a.init(0.0);
        let ncol = self.b2.col_number();
        for k in self.first_p..=self.last_p {
            let indexdeb = self.myindex[k] + 1;
            let indexfin = indexdeb + self.deg;
            let jinit = self.resinit.max(indexdeb);
            let jfin = self.resfin.min(indexfin);
            for i in jinit..=jfin {
                let akj = self.a[(k, i)];
                for j in jinit..=i {
                    the_a[(i, j)] += self.a[(k, j)] * akj;
                }
                for j in 1..=ncol {
                    my_tab[(i, j)] += akj * self.b2[(k, j)];
                }
            }
        }
        self.pack(&the_a, aa);
    }

    /// MakeTAA(AA)
    fn make_taa_only(&self, aa: &mut Vector) {
        let mut the_a = Matrix::with_value(self.resinit, self.resfin, self.resinit, self.resfin, 0.0);
        for k in self.first_p..=self.last_p {
            let indexdeb = self.myindex[k] + 1;
            let indexfin = indexdeb + self.deg;
            let jinit = self.resinit.max(indexdeb);
            let jfin = self.resfin.min(indexfin);
            for i in jinit..=jfin {
                let akj = self.a[(k, i)];
                for j in jinit..=i {
                    the_a[(i, j)] += self.a[(k, j)] * akj;
                }
            }
        }
        self.pack(&the_a, aa);
    }

    /// SearchIndex: the skyline column ends of the packed normal matrix.
    fn search_index(&self, index: &mut IntegerVector) {
        let nincx = self.resfin - self.resinit + 1;
        index[1] = 1;
        match (&self.myknots, &self.mymults) {
            (Some(knots), Some(mults)) => {
                let deg = self.deg;
                let mut i2 = 1;
                let mut iinit = self.resinit;
                let mut jinit = self.resinit;
                let mut ifin = self.resfin.min(deg + 1);
                let len = knots.len() as i32;
                for k in 2..=len {
                    for i in iinit..=ifin {
                        if jinit <= i && i2 != 1 {
                            index[i2] = index[i2 - 1] + i - jinit + 1;
                        }
                        i2 += 1;
                    }
                    iinit = ifin + 1;
                    let d = ifin + mults[(k - 1) as usize];
                    ifin = d.min(self.resfin);
                    jinit = self.resinit.max(d - deg);
                }
            }
            _ => {
                if self.resinit <= self.resfin {
                    let mut l = 1;
                    for i in 2..=nincx {
                        l += 1;
                        index[l] = index[l - 1] + i;
                    }
                }
            }
        }
    }
}
