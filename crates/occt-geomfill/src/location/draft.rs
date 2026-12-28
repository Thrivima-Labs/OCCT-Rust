//! Port of OCCT 8.0.2 `GeomFill_Tensor`, `GeomFill_FunctionDraft`,
//! and `GeomFill_LocationDraft`.

use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_extrema2::curve::AdCurve;
use occt_extrema2::int_cs::HInter;
use occt_geom::{Curve, GeomAdaptorCurve, GeomAdaptorSurface, Line, Shape};
use occt_gp::{Ax1, Dir, Mat, Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::function::{FunctionSet, FunctionSetWithDerivatives};
use occt_math::linalg::Gauss;
use occt_math::{Matrix, NewtonFunctionSetRoot, Vector};
use std::sync::Arc;

use crate::location::LocationLaw;
use crate::trihedron::{DraftTrihedron, TrihedronLaw};
use crate::{Error, Result};

/// Port of `GeomFill_Tensor` (1-based indexing `(row, col, mat)`).
#[derive(Clone, Debug)]
pub struct Tensor {
    nb_row: usize,
    nb_col: usize,
    nb_mat: usize,
    tab: Vec<f64>,
}

impl Tensor {
    pub fn new(nb_row: usize, nb_col: usize, nb_mat: usize) -> Self {
        Self { nb_row, nb_col, nb_mat, tab: vec![0.0; nb_row * nb_col * nb_mat] }
    }

    pub fn init(&mut self, initial_value: f64) {
        self.tab.fill(initial_value);
    }

    #[inline]
    fn idx(&self, row: usize, col: usize, mat: usize) -> usize {
        ((mat - 1) * self.nb_col + (col - 1)) * self.nb_row + (row - 1)
    }

    #[inline]
    pub fn set(&mut self, row: usize, col: usize, mat: usize, val: f64) {
        let i = self.idx(row, col, mat);
        self.tab[i] = val;
    }

    #[inline]
    pub fn get(&self, row: usize, col: usize, mat: usize) -> f64 {
        self.tab[self.idx(row, col, mat)]
    }

    /// `GeomFill_Tensor::Multiply(Right, Product)`: `Product(i, j) = sum_k T(i, j, k) * Right(k)`.
    pub fn multiply(&self, right: &Vector, product: &mut Matrix) {
        for i in 1..=self.nb_row {
            for j in 1..=self.nb_col {
                let mut sum = 0.0;
                for k in 1..=self.nb_mat {
                    sum += self.get(i, j, k) * right[k as i32];
                }
                product[(i as i32, j as i32)] = sum;
            }
        }
    }
}

/// Port of `GeomFill_FunctionDraft`.
pub struct FunctionDraft<'a> {
    the_surface: &'a GeomAdaptorSurface,
    the_curve: &'a GeomAdaptorCurve,
}

impl<'a> FunctionDraft<'a> {
    pub fn new(s: &'a GeomAdaptorSurface, c: &'a GeomAdaptorCurve) -> Self {
        Self { the_surface: s, the_curve: c }
    }

    pub fn deriv_t(
        &self,
        c: &GeomAdaptorCurve,
        param: f64,
        w: f64,
        dn: &Vec3,
        teta: f64,
        f: &mut Vector,
    ) -> bool {
        let Ok(c1) = c.d1(param) else { return false };
        let st = occt_libm::sin(teta);
        f[1] = c1.d1.x() + w * dn.x() * st;
        f[2] = c1.d1.y() + w * dn.y() * st;
        f[3] = c1.d1.z() + w * dn.z() * st;
        true
    }

    pub fn deriv2_t(
        &self,
        c: &GeomAdaptorCurve,
        param: f64,
        w: f64,
        d2n: &Vec3,
        teta: f64,
        f: &mut Vector,
    ) -> bool {
        let Ok(c2) = c.d2(param) else { return false };
        let st = occt_libm::sin(teta);
        f[1] = c2.d2.x() + w * d2n.x() * st;
        f[2] = c2.d2.y() + w * d2n.y() * st;
        f[3] = c2.d2.z() + w * d2n.z() * st;
        true
    }

    pub fn deriv_tx(&self, dn: &Vec3, teta: f64, d: &mut Matrix) -> bool {
        let st = occt_libm::sin(teta);
        d[(1, 1)] = dn.x() * st;
        d[(1, 2)] = 0.0;
        d[(1, 3)] = 0.0;
        d[(2, 1)] = dn.y() * st;
        d[(2, 2)] = 0.0;
        d[(2, 3)] = 0.0;
        d[(3, 1)] = dn.z() * st;
        d[(3, 2)] = 0.0;
        d[(3, 3)] = 0.0;
        true
    }

    pub fn deriv2_x(&self, x: &Vector, t: &mut Tensor) -> bool {
        let Ok(s2) = self.the_surface.d2(x[2], x[3]) else { return false };
        t.init(0.0);
        let d2u = [s2.d2u.x(), s2.d2u.y(), s2.d2u.z()];
        let d2uv = [s2.d2uv.x(), s2.d2uv.y(), s2.d2uv.z()];
        let d2v = [s2.d2v.x(), s2.d2v.y(), s2.d2v.z()];
        for i in 1..=3 {
            t.set(i, 2, 2, -d2u[i - 1]);
            t.set(i, 2, 3, -d2uv[i - 1]);
            t.set(i, 3, 2, -d2uv[i - 1]);
            t.set(i, 3, 3, -d2v[i - 1]);
        }
        true
    }
}

impl FunctionSet for FunctionDraft<'_> {
    fn nb_variables(&self) -> i32 {
        3
    }
    fn nb_equations(&self) -> i32 {
        3
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let Ok(p) = self.the_curve.d0(x[1]) else { return false };
        let Ok(p1) = self.the_surface.d0(x[2], x[3]) else { return false };
        f[1] = p.x() - p1.x();
        f[2] = p.y() - p1.y();
        f[3] = p.z() - p1.z();
        true
    }
}

impl FunctionSetWithDerivatives for FunctionDraft<'_> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let Ok(c1) = self.the_curve.d1(x[1]) else { return false };
        let Ok(s1) = self.the_surface.d1(x[2], x[3]) else { return false };
        d[(1, 1)] = c1.d1.x();
        d[(2, 1)] = c1.d1.y();
        d[(3, 1)] = c1.d1.z();
        d[(1, 2)] = -s1.d1u.x();
        d[(2, 2)] = -s1.d1u.y();
        d[(3, 2)] = -s1.d1u.z();
        d[(1, 3)] = -s1.d1v.x();
        d[(2, 3)] = -s1.d1v.y();
        d[(3, 3)] = -s1.d1v.z();
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let Ok(c1) = self.the_curve.d1(x[1]) else { return false };
        let Ok(s1) = self.the_surface.d1(x[2], x[3]) else { return false };
        f[1] = c1.p.x() - s1.p.x();
        f[2] = c1.p.y() - s1.p.y();
        f[3] = c1.p.z() - s1.p.z();
        d[(1, 1)] = c1.d1.x();
        d[(2, 1)] = c1.d1.y();
        d[(3, 1)] = c1.d1.z();
        d[(1, 2)] = -s1.d1u.x();
        d[(2, 2)] = -s1.d1u.y();
        d[(3, 2)] = -s1.d1u.z();
        d[(1, 3)] = -s1.d1v.x();
        d[(2, 3)] = -s1.d1v.y();
        d[(3, 3)] = -s1.d1v.z();
        true
    }
}

/// Port of `GeomFill_LocationDraft`.
pub struct LocationDraft {
    trans: Mat,
    my_law: DraftTrihedron,
    my_surf: Option<GeomAdaptorSurface>,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
    my_dir: Dir,
    my_angle: f64,
    my_nb_pts: usize,
    my_poles2d: Vec<Pnt2d>,
    intersec: bool,
    with_trans: bool,
}

impl LocationDraft {
    pub fn new(direction: &Dir, angle: f64) -> Result<Self> {
        let my_law = DraftTrihedron::new(&Vec3::from_dir(direction), angle)?;
        let my_nb_pts = 41usize;
        Ok(Self {
            trans: Mat::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0),
            my_law,
            my_surf: None,
            my_curve: None,
            my_trimmed: None,
            my_dir: *direction,
            my_angle: angle,
            my_nb_pts,
            my_poles2d: vec![Pnt2d::new(0.0, 0.0); 2 * my_nb_pts],
            intersec: false,
            with_trans: false,
        })
    }

    pub fn set_stop_surf(&mut self, surf: &GeomAdaptorSurface) -> Result<()> {
        self.my_surf = Some(surf.clone());
        self.prepare()
    }

    pub fn set_angle(&mut self, angle: f64) -> Result<()> {
        self.my_angle = angle;
        self.my_law.set_angle(angle);
        self.prepare()
    }

    pub fn is_intersec(&self) -> bool {
        self.intersec
    }

    pub fn direction(&self) -> &Dir {
        &self.my_dir
    }

    fn prepare(&mut self) -> Result<()> {
        let (Some(ref surf), Some(ref curve)) = (self.my_surf.clone(), self.my_curve.clone()) else {
            self.intersec = false;
            return Ok(());
        };
        self.intersec = true;
        let f = curve.first_parameter();
        let l = curve.last_parameter();
        let n = self.my_nb_pts;
        for ii in 1..=n {
            let t = ((n - ii) as f64 * f + (ii - 1) as f64 * l) / (n - 1) as f64;
            let p = curve.d0(t)?;
            let Some(t0) = self.my_law.d0(t)? else {
                self.intersec = false;
                continue;
            };
            let (s, c) = occt_libm::sin_cos(self.my_angle);
            let d = t0.binormal.multiplied(c).added(&t0.normal.multiplied(s));
            let lin = Line::new(Ax1::new(p, Dir::from_vec(d)?));
            let ac = GeomAdaptorCurve::new(&Arc::new(Curve::Line(lin)))?;
            let adc = AdCurve::new(CurveAdaptor::Geom(ac))?;
            let sa = SurfaceAdaptor::Geom(surf.clone());
            let inter = HInter::perform(&adc, &sa)?;
            if !inter.points.is_empty() {
                let mut p1 = inter.points[0];
                for p2 in &inter.points[1..] {
                    if p1.w > p2.w {
                        p1 = *p2;
                    }
                }
                self.my_poles2d[2 * ii - 2] = Pnt2d::new(p1.w, t);
                self.my_poles2d[2 * ii - 1] = Pnt2d::new(p1.u, p1.v);
            } else {
                self.intersec = false;
            }
        }
        Ok(())
    }

    fn seed_for_param(&self, param: f64) -> (f64, f64, f64) {
        let mut ii = 1usize; // 1-based like OCCT
        let max_i = 2 * self.my_nb_pts;
        while ii < max_i && self.my_poles2d[ii - 1].y() < param {
            ii += 2;
        }
        if ii < max_i && self.my_poles2d[ii - 1].y() != param {
            let t1 = self.my_poles2d[ii - 1].y();
            let t2 = self.my_poles2d[ii - 3].y();
            let pt1 = (param - t1) / (t2 - t1);
            let t2p = (t2 - param) / (t2 - t1);
            let w0 = self.my_poles2d[ii - 3].x() * pt1 + self.my_poles2d[ii - 1].x() * t2p;
            let u0 = self.my_poles2d[ii - 2].x() * pt1 + self.my_poles2d[ii].x() * t2p;
            let v0 = self.my_poles2d[ii - 2].y() * pt1 + self.my_poles2d[ii].y() * t2p;
            (w0, u0, v0)
        } else if ii < max_i && self.my_poles2d[ii - 1].y() == param {
            (
                self.my_poles2d[ii - 1].x(),
                self.my_poles2d[ii].x(),
                self.my_poles2d[ii].y(),
            )
        } else {
            (0.0, 0.0, 0.0)
        }
    }
}

impl LocationLaw for LocationDraft {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        let ok = self.my_law.set_curve(c)?;
        self.prepare()?;
        Ok(ok)
    }

    fn get_curve(&self) -> Option<&GeomAdaptorCurve> {
        self.my_curve.as_ref()
    }

    fn set_trsf(&mut self, transfo: &Mat) {
        self.trans = *transfo;
        let mut aux = Mat::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
        aux.subtract(transfo);
        self.with_trans = false;
        for ii in 1..=3 {
            for jj in 1..=3 {
                if aux.value(ii, jj).unwrap_or(0.0).abs() > 1.0e-14 {
                    self.with_trans = true;
                    return;
                }
            }
        }
    }

    fn d0(&mut self, param: f64) -> Result<Option<(Mat, Vec3)>> {
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
        let p = trimmed.d0(param)?;
        let v = Vec3::from_xyz(p.xyz());
        let Some(t0) = self.my_law.d0(param)? else {
            return Ok(None);
        };
        let mut m = Mat::from_cols(t0.normal.xyz(), t0.binormal.xyz(), t0.tangent.xyz());
        if self.with_trans {
            m.multiply(&self.trans);
        }
        Ok(Some((m, v)))
    }

    fn d0_2d(&mut self, param: f64, poles2d: &mut [Pnt2d]) -> Result<Option<(Mat, Vec3)>> {
        let curve = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
        let p = curve.d0(param)?;
        let v = Vec3::from_xyz(p.xyz());
        let Some(t0) = self.my_law.d0(param)? else {
            return Ok(None);
        };
        let mut m = Mat::from_cols(t0.normal.xyz(), t0.binormal.xyz(), t0.tangent.xyz());
        if self.with_trans {
            m.multiply(&self.trans);
        }
        if self.intersec {
            let surf = self.my_surf.as_ref().unwrap();
            let (s, c) = occt_libm::sin_cos(self.my_angle);
            let d = t0.binormal.multiplied(c).added(&t0.normal.multiplied(s));
            let lin = Line::new(Ax1::new(p, Dir::from_vec(d)?));
            let g = GeomAdaptorCurve::new(&Arc::new(Curve::Line(lin)))?;
            let (w0, u0, v0) = self.seed_for_param(param);
            let mut x = Vector::new(1, 3);
            x[1] = w0;
            x[2] = u0;
            x[3] = v0;
            let xtol = Vector::with_value(1, 3, 1.0e-5);
            let mut e = FunctionDraft::new(surf, &g);
            let mut solver = NewtonFunctionSetRoot::with_tolerance(&e, &xtol, 1.0e-7, 100);
            solver.perform(&mut e, &x);
            if !solver.is_done() {
                return Ok(None);
            }
            let r = solver.root()?;
            poles2d[0] = Pnt2d::new(r[2], r[3]);
            poles2d[1] = Pnt2d::new(r[1], param);
        }
        Ok(Some((m, v)))
    }

    fn d1(
        &mut self,
        param: f64,
        poles2d: &mut [Pnt2d],
        dpoles2d: &mut [Vec2d],
    ) -> Result<Option<(Mat, Vec3, Mat, Vec3)>> {
        let curve = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
        let c1 = curve.d1(param)?;
        let v = Vec3::from_xyz(c1.p.xyz());
        let dv = c1.d1;
        let Some(t1) = self.my_law.d1(param)? else {
            return Ok(None);
        };
        let mut m = Mat::from_cols(t1.normal.xyz(), t1.binormal.xyz(), t1.tangent.xyz());
        let mut dm = Mat::from_cols(t1.dnormal.xyz(), t1.dbinormal.xyz(), t1.dtangent.xyz());
        if self.with_trans {
            m.multiply(&self.trans);
            dm.multiply(&self.trans);
        }
        if self.intersec {
            let surf = self.my_surf.as_ref().unwrap();
            let (s, c) = occt_libm::sin_cos(self.my_angle);
            let d = t1.binormal.multiplied(c).added(&t1.normal.multiplied(s));
            let lin = Line::new(Ax1::new(c1.p, Dir::from_vec(d)?));
            let g = GeomAdaptorCurve::new(&Arc::new(Curve::Line(lin)))?;
            let (w0, u0, v0) = self.seed_for_param(param);
            let mut x = Vector::new(1, 3);
            x[1] = w0;
            x[2] = u0;
            x[3] = v0;
            let xtol = Vector::with_value(1, 3, 1.0e-4);
            let mut e = FunctionDraft::new(surf, &g);
            let mut solver = NewtonFunctionSetRoot::with_tolerance(&e, &xtol, 1.0e-6, 100);
            solver.perform(&mut e, &x);
            if !solver.is_done() {
                return Ok(None);
            }
            let r = solver.root()?;
            poles2d[0] = Pnt2d::new(r[2], r[3]);
            poles2d[1] = Pnt2d::new(r[1], param);

            let mut dedt = Vector::with_value(1, 3, 0.0);
            e.deriv_t(trimmed, param, r[1], &t1.dnormal, self.my_angle, &mut dedt);
            let mut dedx = Matrix::new(1, 3, 1, 3);
            e.derivatives(r, &mut dedx);
            let ga = Gauss::new(&dedx, 1.0e-20)?;
            if ga.is_done() {
                let mut neg = Vector::new(1, 3);
                for i in 1..=3 {
                    neg[i] = -dedt[i];
                }
                let mut dsdt = Vector::with_value(1, 3, 0.0);
                ga.solve(&neg, &mut dsdt)?;
                dpoles2d[0] = Vec2d::new(dsdt[2], dsdt[3]);
                dpoles2d[1] = Vec2d::new(dsdt[1], 1.0);
            }
        }
        Ok(Some((m, v, dm, dv)))
    }

    fn d2(
        &mut self,
        param: f64,
        poles2d: &mut [Pnt2d],
        dpoles2d: &mut [Vec2d],
        d2poles2d: &mut [Vec2d],
    ) -> Result<Option<(Mat, Vec3, Mat, Vec3, Mat, Vec3)>> {
        let curve = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
        let c2 = curve.d2(param)?;
        let v = Vec3::from_xyz(c2.p.xyz());
        let dv = c2.d1;
        let d2v = c2.d2;
        let Some(t2) = self.my_law.d2(param)? else {
            return Ok(None);
        };
        let mut m = Mat::from_cols(t2.normal.xyz(), t2.binormal.xyz(), t2.tangent.xyz());
        let mut dm = Mat::from_cols(t2.dnormal.xyz(), t2.dbinormal.xyz(), t2.dtangent.xyz());
        let mut d2m = Mat::from_cols(t2.d2normal.xyz(), t2.d2binormal.xyz(), t2.d2tangent.xyz());
        if self.with_trans {
            m.multiply(&self.trans);
            dm.multiply(&self.trans);
            d2m.multiply(&self.trans);
        }
        if self.intersec {
            let surf = self.my_surf.as_ref().unwrap();
            let (s, c) = occt_libm::sin_cos(self.my_angle);
            let d = t2.binormal.multiplied(c).added(&t2.normal.multiplied(s));
            let lin = Line::new(Ax1::new(c2.p, Dir::from_vec(d)?));
            let g = GeomAdaptorCurve::new(&Arc::new(Curve::Line(lin)))?;
            let (w0, u0, v0) = self.seed_for_param(param);
            let mut x = Vector::new(1, 3);
            x[1] = w0;
            x[2] = u0;
            x[3] = v0;
            let xtol = Vector::with_value(1, 3, 1.0e-4);
            let mut e = FunctionDraft::new(surf, &g);
            let mut solver = NewtonFunctionSetRoot::with_tolerance(&e, &xtol, 1.0e-6, 150);
            solver.perform(&mut e, &x);
            if solver.is_done() {
                let r = solver.root()?;
                poles2d[0] = Pnt2d::new(r[2], r[3]);
                poles2d[1] = Pnt2d::new(r[1], param);

                let mut dedt = Vector::with_value(1, 3, 0.0);
                e.deriv_t(trimmed, param, r[1], &t2.dnormal, self.my_angle, &mut dedt);
                let mut dedx = Matrix::new(1, 3, 1, 3);
                e.derivatives(r, &mut dedx);
                let mut dsdt = Vector::with_value(1, 3, 0.0);
                let ga = Gauss::new(&dedx, 1.0e-20)?;
                if ga.is_done() {
                    let mut neg = Vector::new(1, 3);
                    for i in 1..=3 {
                        neg[i] = -dedt[i];
                    }
                    ga.solve(&neg, &mut dsdt)?;
                    dpoles2d[0] = Vec2d::new(dsdt[2], dsdt[3]);
                    dpoles2d[1] = Vec2d::new(dsdt[1], 1.0);
                }

                let mut d2edx2 = Tensor::new(3, 3, 3);
                e.deriv2_x(r, &mut d2edx2);
                let mut d2edt2 = Vector::with_value(1, 3, 0.0);
                e.deriv2_t(trimmed, param, r[1], &t2.d2normal, self.my_angle, &mut d2edt2);
                let mut d2edtdx = Matrix::new(1, 3, 1, 3);
                e.deriv_tx(&t2.dnormal, self.my_angle, &mut d2edtdx);
                let mut at = Matrix::new(1, 3, 1, 3);
                d2edx2.multiply(&dsdt, &mut at);

                let ga1 = Gauss::new(&dedx, 1.0e-20)?;
                if !ga1.is_done() {
                    return Ok(None);
                }
                let mut rhs = Vector::with_value(1, 3, 0.0);
                for i in 1..=3 {
                    let mut s1 = 0.0;
                    let mut s2 = 0.0;
                    for j in 1..=3 {
                        s1 += at[(i, j)] * dsdt[j];
                        s2 += d2edtdx[(i, j)] * dsdt[j];
                    }
                    rhs[i] = -s1 - 2.0 * s2 - d2edt2[i];
                }
                let mut d2sdt2 = Vector::with_value(1, 3, 0.0);
                ga1.solve(&rhs, &mut d2sdt2)?;
                d2poles2d[0] = Vec2d::new(d2sdt2[2], d2sdt2[3]);
                d2poles2d[1] = Vec2d::new(d2sdt2[1], 0.0);
            }
        }
        Ok(Some((m, v, dm, dv, d2m, d2v)))
    }

    fn has_first_restriction(&self) -> bool {
        false
    }

    fn has_last_restriction(&self) -> bool {
        self.intersec
    }

    fn trace_number(&self) -> i32 {
        if self.intersec { 1 } else { 0 }
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        self.my_law.nb_intervals(s)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        self.my_law.intervals(t, s)
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        self.my_law.set_interval(first, last)?;
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
        self.my_trimmed = Some(c.trim(first, last, 0.0)?);
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_domain(&self) -> (f64, f64) {
        match self.my_curve {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn resolution(&self, index: i32, tol: f64) -> Result<(f64, f64)> {
        if index == 1 {
            let surf = self.my_surf.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
            Ok((surf.u_resolution(tol), surf.v_resolution(tol)))
        } else {
            Ok((tol, tol))
        }
    }

    fn get_maximal_norm(&self) -> f64 {
        1.0
    }

    fn get_average_law(&mut self) -> Result<(Mat, Vec3)> {
        let avg = self.my_law.get_average_law()?;
        let am = Mat::from_cols(avg.tangent.xyz(), avg.normal.xyz(), avg.binormal.xyz());
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
        let mut av = Vec3::default();
        let f = trimmed.first_parameter();
        let l = trimmed.last_parameter();
        let delta = (l - f) / 10.0;
        let mut u = f;
        for _ in 0..=10 {
            av += Vec3::from_xyz(trimmed.d0(u)?.xyz());
            u += delta;
        }
        av.divide(11.0);
        Ok((am, av))
    }

    fn is_translation(&self) -> (bool, f64) {
        (self.my_law.is_constant(), 0.0)
    }

    fn is_rotation(&self) -> (bool, f64) {
        let Some(ref c) = self.my_curve else {
            return (false, 0.0);
        };
        if c.get_type() == occt_geom::CurveType::Circle {
            (self.my_law.is_only_by_3d_curve(), 0.0)
        } else {
            (false, 0.0)
        }
    }

    fn rotation_centre(&self) -> Result<Pnt> {
        let c = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_LocationDraft"))?;
        Ok(*c.circle()?.location())
    }
}
