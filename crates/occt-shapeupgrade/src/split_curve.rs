//! Port of:
//! - `ShapeUpgrade_SplitCurve.{hxx,cxx}`
//! - `ShapeUpgrade_SplitCurve2d.{hxx,cxx}`
//! - `ShapeUpgrade_SplitCurve2dContinuity.{hxx,cxx}`
//! - `ShapeUpgrade_SplitCurve3d.{hxx,cxx}`
//! - `ShapeUpgrade_SplitCurve3dContinuity.{hxx,cxx}`

use std::sync::Arc;

use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, OffsetCurve2d, TrimmedCurve2d};
use occt_geom::{Curve, GeomCurve, HCurve, OffsetCurve, Shape as GeomAbsShape, TrimmedCurve};
use occt_gp::precision;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisCurve;
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status};

/// Continuity ordering helper matching OCCT's `GeomAbs_Shape` comparison.
#[inline]
pub(crate) fn continuity_rank(c: GeomAbsShape) -> i32 {
    match c {
        GeomAbsShape::C0 => 0,
        GeomAbsShape::G1 => 1,
        GeomAbsShape::C1 => 2,
        GeomAbsShape::G2 => 3,
        GeomAbsShape::C2 => 4,
        GeomAbsShape::C3 => 5,
        GeomAbsShape::CN => 6,
    }
}

#[inline]
fn criterion_to_cont_order(c: GeomAbsShape) -> i32 {
    match c {
        GeomAbsShape::C0 => 0,
        GeomAbsShape::C1 => 1,
        GeomAbsShape::C2 => 2,
        GeomAbsShape::C3 => 3,
        GeomAbsShape::CN => 4,
        _ => 1,
    }
}

/// Port of `ShapeUpgrade_SplitCurve`.
#[derive(Clone, Debug, Default)]
pub struct SplitCurve {
    pub split_values: Vec<f64>,
    pub nb_curves: usize,
    pub status: i32,
}

impl SplitCurve {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn init(&mut self, first: f64, last: f64) {
        self.status = encode_status(Status::Ok);
        self.nb_curves = 1;
        self.split_values = vec![first, last];
    }

    pub fn set_split_values(&mut self, split_values: &[f64]) {
        if split_values.is_empty() || self.split_values.is_empty() {
            return;
        }
        let prec = precision::p_confusion();
        let mut first = self.split_values[0];
        let mut i = 0_usize;
        let len = split_values.len();
        let mut k = 1_usize;
        while k < self.split_values.len() {
            let last = self.split_values[k];
            while i < len {
                let sv = split_values[i];
                if (first + prec) >= sv {
                    i += 1;
                    continue;
                }
                if (last - prec) <= sv {
                    break;
                }
                self.split_values.insert(k, sv);
                k += 1;
                i += 1;
            }
            first = last;
            k += 1;
        }
    }

    pub fn split_values(&self) -> &[f64] {
        &self.split_values
    }

    pub fn status(&self, status: Status) -> bool {
        decode_status(self.status, status)
    }

    pub fn status_flags(&self) -> i32 {
        self.status
    }
}

/// Port of `ShapeUpgrade_SplitCurve3d` and `ShapeUpgrade_SplitCurve3dContinuity`.
#[derive(Clone, Debug)]
pub struct SplitCurve3d {
    pub base: SplitCurve,
    pub curve: Option<HCurve>,
    pub resulting_curves: Vec<HCurve>,
    pub criterion: Option<GeomAbsShape>,
    pub tolerance: f64,
    pub cont: i32,
}

impl Default for SplitCurve3d {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitCurve3d {
    pub fn new() -> Self {
        Self {
            base: SplitCurve::new(),
            curve: None,
            resulting_curves: Vec::new(),
            criterion: None,
            tolerance: precision::confusion(),
            cont: 1,
        }
    }

    pub fn new_continuity() -> Self {
        Self {
            base: SplitCurve::new(),
            curve: None,
            resulting_curves: Vec::new(),
            criterion: Some(GeomAbsShape::C1),
            tolerance: precision::confusion(),
            cont: 1,
        }
    }

    pub fn init_full(&mut self, c: HCurve) {
        let f = c.first_parameter();
        let l = c.last_parameter();
        self.init(c, f, l);
    }

    pub fn init(&mut self, c: HCurve, first: f64, last: f64) {
        let copy: Curve = (*c).clone();
        self.curve = Some(Arc::new(copy));

        let prec = precision::p_confusion();
        let mut first_par = first;
        let mut last_par = last;
        let basis_curve = match self.curve.as_deref() {
            Some(Curve::Trimmed(tc)) => tc.basis_curve(),
            Some(other) => other,
            None => return,
        };
        if !ShapeAnalysisCurve::is_periodic(self.curve.as_ref().unwrap()) {
            let fp = basis_curve.first_parameter();
            let lp = basis_curve.last_parameter();
            if (first_par - fp).abs() < prec {
                first_par = fp;
            }
            if (last_par - lp).abs() < prec {
                last_par = lp;
            }
            if first_par < fp {
                first_par = fp;
            }
            if last_par > lp {
                last_par = lp;
            }
            if (last_par - first_par) < prec {
                last_par = first_par + 2.0 * prec;
            }
        }

        self.base.init(first_par, last_par);
        self.base.nb_curves = 1;
        self.resulting_curves.clear();
    }

    pub fn set_split_values(&mut self, vals: &[f64]) {
        self.base.set_split_values(vals);
    }

    pub fn split_values(&self) -> &[f64] {
        self.base.split_values()
    }

    pub fn set_criterion(&mut self, criterion: GeomAbsShape) {
        self.criterion = Some(criterion);
        self.cont = criterion_to_cont_order(criterion);
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance = tol;
    }

    pub fn status(&self, status: Status) -> bool {
        self.base.status(status)
    }

    pub fn status_flags(&self) -> i32 {
        self.base.status
    }

    pub fn get_curve(&self) -> Option<&HCurve> {
        self.curve.as_ref()
    }

    pub fn get_curves(&self) -> &[HCurve] {
        &self.resulting_curves
    }

    pub fn perform(&mut self, segment: bool) {
        self.compute();
        self.build(segment);
    }

    pub fn compute(&mut self) {
        let Some(criterion) = self.criterion else {
            self.base.status = encode_status(Status::Ok);
            return;
        };
        let Some(curve_arc) = self.curve.clone() else {
            self.base.status = encode_status(Status::Ok);
            return;
        };
        let prec = precision::p_confusion();
        let mut first = self.base.split_values[0];
        let mut last = *self.base.split_values.last().unwrap();

        if continuity_rank(curve_arc.continuity()) < continuity_rank(criterion) {
            self.base.status = encode_status(Status::Done2);
        }
        if self.base.split_values.len() > 2 {
            self.base.status = encode_status(Status::Done1);
        }

        match curve_arc.as_ref() {
            Curve::Trimmed(tc) => {
                let mut spc = SplitCurve3d::new_continuity();
                spc.init(tc.basis_curve().clone(), first, last);
                spc.set_split_values(&self.base.split_values);
                spc.set_tolerance(self.tolerance);
                spc.set_criterion(criterion);
                spc.compute();
                self.base.split_values = spc.base.split_values;
                self.base.status |= spc.base.status;
                return;
            }
            Curve::Offset(oc) => {
                let bas_crit = match criterion {
                    GeomAbsShape::C2 => GeomAbsShape::C3,
                    GeomAbsShape::C3 | GeomAbsShape::CN => GeomAbsShape::CN,
                    _ => GeomAbsShape::C2,
                };
                let mut spc = SplitCurve3d::new_continuity();
                spc.init(oc.basis_curve().clone(), first, last);
                spc.set_split_values(&self.base.split_values);
                spc.set_tolerance(self.tolerance);
                spc.set_criterion(bas_crit);
                spc.compute();
                self.base.split_values = spc.base.split_values;
                self.base.status |= spc.base.status;
                return;
            }
            _ => {}
        }

        let mut bspline = match curve_arc.as_ref() {
            Curve::BSpline(bs) => bs.clone(),
            _ => return,
        };

        self.base.nb_curves = 1;
        let deg = bspline.degree();
        if bspline.nb_knots() <= 2 {
            return;
        }
        let first_ind = bspline.first_u_knot_index() + 1;
        let mut last_ind = bspline.last_u_knot_index() - 1;
        let mut j = 1_usize;
        while j < self.base.split_values.len() {
            last = self.base.split_values[j];
            let mut iknot = first_ind;
            while iknot <= last_ind {
                let valknot = match bspline.knot(iknot) {
                    Ok(k) => k,
                    Err(_) => break,
                };
                if valknot <= first + prec {
                    iknot += 1;
                    continue;
                }
                if valknot > last - prec {
                    break;
                }
                let mult = bspline.multiplicity(iknot).unwrap_or(0);
                let mut cont = deg - mult;
                if cont < self.cont {
                    let new_mult = (deg - self.cont).max(0);
                    let mut corrected = bspline
                        .remove_knot(iknot, new_mult, self.tolerance)
                        .unwrap_or(false);
                    if corrected && new_mult > 0 {
                        cont = deg - bspline.multiplicity(iknot).unwrap_or(deg);
                        corrected = cont >= self.cont;
                    }
                    if corrected {
                        self.base.status |= encode_status(Status::Done3);
                        if new_mult == 0 {
                            last_ind = bspline.last_u_knot_index() - 1;
                            iknot -= 1;
                        }
                    } else {
                        let k_val = bspline.knot(iknot).unwrap_or(valknot);
                        self.base.split_values.insert(j, k_val);
                        j += 1;
                        self.base.nb_curves += 1;
                    }
                }
                iknot += 1;
            }
            first = last;
            j += 1;
        }

        self.curve = Some(Arc::new(Curve::BSpline(bspline)));
        if self.base.split_values.len() > 2 {
            self.base.status = encode_status(Status::Done1);
        }
    }

    pub fn build(&mut self, segment: bool) {
        let Some(curve_arc) = self.curve.clone() else {
            self.resulting_curves.clear();
            return;
        };
        let prec = precision::p_confusion();
        let mut first = self.base.split_values[0];
        let mut last = *self.base.split_values.last().unwrap();

        if self.base.split_values.len() > 2 {
            self.base.status = encode_status(Status::Done1);
        }

        match curve_arc.as_ref() {
            Curve::Trimmed(tc) => {
                let mut spc = SplitCurve3d::new();
                spc.init(tc.basis_curve().clone(), first, last);
                spc.set_split_values(&self.base.split_values);
                spc.build(segment);
                self.base.nb_curves = spc.resulting_curves.len();
                if self.base.nb_curves == 1 {
                    if let Ok(nt) =
                        TrimmedCurve::new(spc.resulting_curves[0].clone(), first, last, true, false)
                    {
                        self.resulting_curves = vec![Arc::new(Curve::Trimmed(nt))];
                    } else {
                        self.resulting_curves = spc.resulting_curves;
                    }
                } else {
                    self.resulting_curves = spc.resulting_curves;
                }
                self.base.status |= spc.base.status;
                return;
            }
            Curve::Offset(oc) => {
                let mut spc = SplitCurve3d::new();
                spc.init(oc.basis_curve().clone(), first, last);
                spc.set_split_values(&self.base.split_values);
                spc.build(segment);
                self.base.nb_curves = spc.resulting_curves.len();
                let mut res = Vec::with_capacity(self.base.nb_curves);
                for c in &spc.resulting_curves {
                    if let Ok(no) = OffsetCurve::new(c.clone(), oc.offset(), *oc.direction(), true) {
                        res.push(Arc::new(Curve::Offset(no)));
                    } else {
                        res.push(c.clone());
                    }
                }
                self.resulting_curves = res;
                self.base.status |= spc.base.status;
                return;
            }
            _ => {}
        }

        if !ShapeAnalysisCurve::is_periodic(&curve_arc) {
            let fp = curve_arc.first_parameter();
            let lp = curve_arc.last_parameter();
            if (first - fp).abs() < prec {
                first = fp;
            }
            if (last - lp).abs() < prec {
                last = lp;
            }
            if first < fp {
                first = fp;
                self.base.split_values[0] = first;
            }
            if last > lp {
                last = lp;
                let n = self.base.split_values.len();
                self.base.split_values[n - 1] = last;
            }
        }

        self.base.nb_curves = self.base.split_values.len().saturating_sub(1);
        self.resulting_curves = Vec::with_capacity(self.base.nb_curves);

        if self.base.nb_curves == 1 {
            if (curve_arc.first_parameter() - first).abs() < prec
                && (curve_arc.last_parameter() - last).abs() < prec
            {
                self.resulting_curves.push(curve_arc);
                return;
            } else if !segment
                || !matches!(curve_arc.as_ref(), Curve::BSpline(_) | Curve::Bezier(_))
                || !self.status(Status::Done2)
            {
                if let Ok(tc) = TrimmedCurve::new(curve_arc.clone(), first, last, true, false) {
                    self.resulting_curves.push(Arc::new(Curve::Trimmed(tc)));
                } else {
                    self.resulting_curves.push(curve_arc);
                }
                return;
            }
        }

        if let Curve::BSpline(bs) = curve_arc.as_ref() {
            let first_ind = bs.first_u_knot_index();
            let last_ind = bs.last_u_knot_index();
            let mut j = first_ind;
            for ii in 0..self.base.split_values.len() {
                let spval = self.base.split_values[ii];
                while j <= last_ind {
                    let kj = bs.knot(j).unwrap_or(spval);
                    if spval > kj + prec {
                        j += 1;
                        continue;
                    }
                    if spval < kj - prec {
                        break;
                    }
                    self.base.split_values[ii] = kj;
                    j += 1;
                }
                if j >= last_ind {
                    break;
                }
            }
        }

        for i in 0..self.base.nb_curves {
            let f_i = self.base.split_values[i];
            let l_i = self.base.split_values[i + 1];
            if segment {
                let seg = match curve_arc.as_ref() {
                    Curve::BSpline(bs) => {
                        let mut c = bs.clone();
                        if c.segment(f_i, l_i, prec).is_ok() {
                            self.base.status |= encode_status(Status::Done3);
                            Some(Arc::new(Curve::BSpline(c)))
                        } else {
                            None
                        }
                    }
                    Curve::Bezier(bz) => {
                        let mut c = bz.clone();
                        if c.segment(f_i, l_i).is_ok() {
                            self.base.status |= encode_status(Status::Done3);
                            Some(Arc::new(Curve::Bezier(c)))
                        } else {
                            None
                        }
                    }
                    _ => None,
                };
                if let Some(c) = seg {
                    self.resulting_curves.push(c);
                } else if let Ok(tc) = TrimmedCurve::new(curve_arc.clone(), f_i, l_i, true, false) {
                    self.resulting_curves.push(Arc::new(Curve::Trimmed(tc)));
                } else {
                    self.resulting_curves.push(curve_arc.clone());
                }
            } else if let Ok(tc) = TrimmedCurve::new(curve_arc.clone(), f_i, l_i, true, false) {
                self.resulting_curves.push(Arc::new(Curve::Trimmed(tc)));
            } else {
                self.resulting_curves.push(curve_arc.clone());
            }
        }
    }
}

/// Port of `ShapeUpgrade_SplitCurve3dContinuity`.
#[derive(Clone, Debug)]
pub struct SplitCurve3dContinuity(pub SplitCurve3d);

impl Default for SplitCurve3dContinuity {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitCurve3dContinuity {
    pub fn new() -> Self {
        Self(SplitCurve3d::new_continuity())
    }
    pub fn init_full(&mut self, c: HCurve) {
        self.0.init_full(c);
    }
    pub fn init(&mut self, c: HCurve, first: f64, last: f64) {
        self.0.init(c, first, last);
    }
    pub fn set_criterion(&mut self, criterion: GeomAbsShape) {
        self.0.set_criterion(criterion);
    }
    pub fn set_tolerance(&mut self, tol: f64) {
        self.0.set_tolerance(tol);
    }
    pub fn set_split_values(&mut self, vals: &[f64]) {
        self.0.set_split_values(vals);
    }
    pub fn compute(&mut self) {
        self.0.compute();
    }
    pub fn build(&mut self, segment: bool) {
        self.0.build(segment);
    }
    pub fn perform(&mut self, segment: bool) {
        self.0.perform(segment);
    }
    pub fn split_values(&self) -> &[f64] {
        self.0.split_values()
    }
    pub fn get_curve(&self) -> Option<&HCurve> {
        self.0.get_curve()
    }
    pub fn get_curves(&self) -> &[HCurve] {
        self.0.get_curves()
    }
    pub fn status(&self, status: Status) -> bool {
        self.0.status(status)
    }
}

/// Port of `ShapeUpgrade_SplitCurve2d` and `ShapeUpgrade_SplitCurve2dContinuity`.
#[derive(Clone, Debug)]
pub struct SplitCurve2d {
    pub base: SplitCurve,
    pub curve: Option<HCurve2d>,
    pub resulting_curves: Vec<HCurve2d>,
    pub criterion: Option<GeomAbsShape>,
    pub tolerance: f64,
    pub cont: i32,
}

impl Default for SplitCurve2d {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitCurve2d {
    pub fn new() -> Self {
        Self {
            base: SplitCurve::new(),
            curve: None,
            resulting_curves: Vec::new(),
            criterion: None,
            tolerance: precision::p_confusion(),
            cont: 1,
        }
    }

    pub fn new_continuity() -> Self {
        Self {
            base: SplitCurve::new(),
            curve: None,
            resulting_curves: Vec::new(),
            criterion: Some(GeomAbsShape::C1),
            tolerance: precision::p_confusion(),
            cont: 1,
        }
    }

    pub fn init_full(&mut self, c: HCurve2d) {
        let f = c.first_parameter();
        let l = c.last_parameter();
        self.init(c, f, l);
    }

    pub fn init(&mut self, c: HCurve2d, first: f64, last: f64) {
        let copy: Curve2d = (*c).clone();
        self.curve = Some(Arc::new(copy));

        let prec = precision::p_confusion();
        let mut first_par = first;
        let mut last_par = last;
        let basis_curve = match self.curve.as_deref() {
            Some(Curve2d::Trimmed(tc)) => tc.basis_curve(),
            Some(other) => other,
            None => return,
        };
        if !ShapeAnalysisCurve::is_periodic_2d(self.curve.as_ref().unwrap()) {
            let fp = basis_curve.first_parameter();
            let lp = basis_curve.last_parameter();
            if (first_par - fp).abs() < prec {
                first_par = fp;
            }
            if (last_par - lp).abs() < prec {
                last_par = lp;
            }
            if first_par < fp {
                first_par = fp;
            }
            if last_par > lp {
                last_par = lp;
            }
            if (last_par - first_par) < prec {
                last_par = first_par + 2.0 * prec;
            }
        }

        self.base.init(first_par, last_par);
        self.base.nb_curves = 1;
        self.resulting_curves.clear();
    }

    pub fn set_split_values(&mut self, vals: &[f64]) {
        self.base.set_split_values(vals);
    }

    pub fn split_values(&self) -> &[f64] {
        self.base.split_values()
    }

    pub fn set_criterion(&mut self, criterion: GeomAbsShape) {
        self.criterion = Some(criterion);
        self.cont = criterion_to_cont_order(criterion);
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance = tol;
    }

    pub fn status(&self, status: Status) -> bool {
        self.base.status(status)
    }

    pub fn status_flags(&self) -> i32 {
        self.base.status
    }

    pub fn get_curves(&self) -> &[HCurve2d] {
        &self.resulting_curves
    }

    pub fn perform(&mut self, segment: bool) {
        self.compute();
        self.build(segment);
    }

    pub fn compute(&mut self) {
        let Some(criterion) = self.criterion else {
            self.base.status = encode_status(Status::Ok);
            return;
        };
        let Some(curve_arc) = self.curve.clone() else {
            self.base.status = encode_status(Status::Ok);
            return;
        };
        let prec = precision::p_confusion();
        let mut first = self.base.split_values[0];
        let mut last = *self.base.split_values.last().unwrap();

        if continuity_rank(curve_arc.continuity()) < continuity_rank(criterion) {
            self.base.status = encode_status(Status::Done2);
        }
        if self.base.split_values.len() > 2 {
            self.base.status = encode_status(Status::Done1);
        }

        match curve_arc.as_ref() {
            Curve2d::Trimmed(tc) => {
                let mut spc = SplitCurve2d::new_continuity();
                spc.init(tc.basis_curve().clone(), first, last);
                spc.set_split_values(&self.base.split_values);
                spc.set_tolerance(self.tolerance);
                spc.set_criterion(criterion);
                spc.compute();
                self.base.split_values = spc.base.split_values;
                self.base.status |= spc.base.status;
                return;
            }
            Curve2d::Offset(oc) => {
                let bas_crit = match criterion {
                    GeomAbsShape::C2 => GeomAbsShape::C3,
                    GeomAbsShape::C3 | GeomAbsShape::CN => GeomAbsShape::CN,
                    _ => GeomAbsShape::C2,
                };
                let mut spc = SplitCurve2d::new_continuity();
                spc.init(oc.basis_curve().clone(), first, last);
                spc.set_split_values(&self.base.split_values);
                spc.set_tolerance(self.tolerance);
                spc.set_criterion(bas_crit);
                spc.compute();
                self.base.split_values = spc.base.split_values;
                self.base.status |= spc.base.status;
                return;
            }
            _ => {}
        }

        let mut bspline = match curve_arc.as_ref() {
            Curve2d::BSpline(bs) => bs.clone(),
            _ => return,
        };

        self.base.nb_curves = 1;
        let deg = bspline.degree();
        if bspline.nb_knots() <= 2 {
            return;
        }
        let first_ind = bspline.first_u_knot_index() + 1;
        let last_ind = bspline.last_u_knot_index() - 1;
        let mut iknot = first_ind;
        let mut j = 1_usize;
        while j < self.base.split_values.len() {
            last = self.base.split_values[j];
            while iknot <= last_ind {
                let valknot = match bspline.knot(iknot) {
                    Ok(k) => k,
                    Err(_) => break,
                };
                if valknot <= first + prec {
                    iknot += 1;
                    continue;
                }
                if valknot >= last - prec {
                    break;
                }
                let mult = bspline.multiplicity(iknot).unwrap_or(0);
                let mut cont = deg - mult;
                if cont < self.cont {
                    let new_mult = (deg - self.cont).max(0);
                    let mut corrected = bspline
                        .remove_knot(iknot, new_mult, self.tolerance)
                        .unwrap_or(false);
                    if corrected && new_mult > 0 {
                        cont = deg - bspline.multiplicity(iknot).unwrap_or(deg);
                        corrected = cont >= self.cont;
                    }
                    if corrected {
                        self.base.status |= encode_status(Status::Done3);
                    } else {
                        let k_val = bspline.knot(iknot).unwrap_or(valknot);
                        self.base.split_values.insert(j, k_val);
                        j += 1;
                        self.base.nb_curves += 1;
                    }
                }
                iknot += 1;
            }
            first = last;
            j += 1;
        }

        self.curve = Some(Arc::new(Curve2d::BSpline(bspline)));
        if self.base.split_values.len() > 2 {
            self.base.status = encode_status(Status::Done1);
        }
    }

    pub fn build(&mut self, segment: bool) {
        let Some(curve_arc) = self.curve.clone() else {
            self.resulting_curves.clear();
            return;
        };
        let prec = precision::p_confusion();
        let first = self.base.split_values[0];
        let last = *self.base.split_values.last().unwrap();

        if self.base.split_values.len() > 2 {
            self.base.status = encode_status(Status::Done1);
        }

        match curve_arc.as_ref() {
            Curve2d::Trimmed(tc) => {
                let mut spc = SplitCurve2d::new();
                spc.init(tc.basis_curve().clone(), first, last);
                spc.set_split_values(&self.base.split_values);
                spc.build(segment);
                self.base.nb_curves = spc.resulting_curves.len();
                if self.base.nb_curves == 1 {
                    if let Ok(nt) =
                        TrimmedCurve2d::new(spc.resulting_curves[0].clone(), first, last, true, false)
                    {
                        self.resulting_curves = vec![Arc::new(Curve2d::Trimmed(nt))];
                    } else {
                        self.resulting_curves = spc.resulting_curves;
                    }
                } else {
                    self.resulting_curves = spc.resulting_curves;
                }
                self.base.status |= spc.base.status;
                return;
            }
            Curve2d::Offset(oc) => {
                let mut spc = SplitCurve2d::new();
                spc.init(oc.basis_curve().clone(), first, last);
                spc.set_split_values(&self.base.split_values);
                spc.build(segment);
                self.base.nb_curves = spc.resulting_curves.len();
                let mut res = Vec::with_capacity(self.base.nb_curves);
                for c in &spc.resulting_curves {
                    if let Ok(no) = OffsetCurve2d::new(c.clone(), oc.offset(), true) {
                        res.push(Arc::new(Curve2d::Offset(no)));
                    } else {
                        res.push(c.clone());
                    }
                }
                self.resulting_curves = res;
                self.base.status |= spc.base.status;
                return;
            }
            _ => {}
        }

        self.base.nb_curves = self.base.split_values.len().saturating_sub(1);
        self.resulting_curves = Vec::with_capacity(self.base.nb_curves);

        if self.base.nb_curves == 1 {
            if (curve_arc.first_parameter() - first).abs() < prec
                && (curve_arc.last_parameter() - last).abs() < prec
            {
                self.resulting_curves.push(curve_arc);
                return;
            } else if !segment
                || !matches!(curve_arc.as_ref(), Curve2d::BSpline(_) | Curve2d::Bezier(_))
                || !self.status(Status::Done2)
            {
                let seg = match curve_arc.as_ref() {
                    Curve2d::BSpline(bs) => {
                        let mut c = bs.clone();
                        if c.segment(first, last, prec).is_ok() {
                            Some(Arc::new(Curve2d::BSpline(c)))
                        } else {
                            None
                        }
                    }
                    Curve2d::Bezier(bz) => {
                        let mut c = bz.clone();
                        if c.segment(first, last).is_ok() {
                            Some(Arc::new(Curve2d::Bezier(c)))
                        } else {
                            None
                        }
                    }
                    _ => None,
                };
                if let Some(c) = seg {
                    self.resulting_curves.push(c);
                } else if let Ok(tc) = TrimmedCurve2d::new(curve_arc.clone(), first, last, true, false) {
                    self.resulting_curves.push(Arc::new(Curve2d::Trimmed(tc)));
                } else {
                    self.resulting_curves.push(curve_arc);
                }
                return;
            }
        }

        if let Curve2d::BSpline(bs) = curve_arc.as_ref() {
            let first_ind = bs.first_u_knot_index();
            let last_ind = bs.last_u_knot_index();
            let mut j = first_ind;
            for ii in 0..self.base.split_values.len() {
                let spval = self.base.split_values[ii];
                while j <= last_ind {
                    let kj = bs.knot(j).unwrap_or(spval);
                    if spval > kj + prec {
                        j += 1;
                        continue;
                    }
                    if spval < kj - prec {
                        break;
                    }
                    self.base.split_values[ii] = kj;
                    j += 1;
                }
                if j >= last_ind {
                    break;
                }
            }
        }

        for i in 0..self.base.nb_curves {
            let f_i = self.base.split_values[i];
            let l_i = self.base.split_values[i + 1];
            if segment {
                let seg = match curve_arc.as_ref() {
                    Curve2d::BSpline(bs) => {
                        let mut c = bs.clone();
                        if c.segment(f_i, l_i, prec).is_ok() {
                            self.base.status |= encode_status(Status::Done3);
                            Some(Arc::new(Curve2d::BSpline(c)))
                        } else {
                            None
                        }
                    }
                    Curve2d::Bezier(bz) => {
                        let mut c = bz.clone();
                        if c.segment(f_i, l_i).is_ok() {
                            self.base.status |= encode_status(Status::Done3);
                            Some(Arc::new(Curve2d::Bezier(c)))
                        } else {
                            None
                        }
                    }
                    _ => None,
                };
                if let Some(c) = seg {
                    self.resulting_curves.push(c);
                } else if let Ok(tc) = TrimmedCurve2d::new(curve_arc.clone(), f_i, l_i, true, false) {
                    self.resulting_curves.push(Arc::new(Curve2d::Trimmed(tc)));
                } else {
                    self.resulting_curves.push(curve_arc.clone());
                }
            } else if let Ok(tc) = TrimmedCurve2d::new(curve_arc.clone(), f_i, l_i, true, false) {
                self.resulting_curves.push(Arc::new(Curve2d::Trimmed(tc)));
            } else {
                self.resulting_curves.push(curve_arc.clone());
            }
        }
    }
}

/// Port of `ShapeUpgrade_SplitCurve2dContinuity`.
#[derive(Clone, Debug)]
pub struct SplitCurve2dContinuity(pub SplitCurve2d);

impl Default for SplitCurve2dContinuity {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitCurve2dContinuity {
    pub fn new() -> Self {
        Self(SplitCurve2d::new_continuity())
    }
    pub fn init_full(&mut self, c: HCurve2d) {
        self.0.init_full(c);
    }
    pub fn init(&mut self, c: HCurve2d, first: f64, last: f64) {
        self.0.init(c, first, last);
    }
    pub fn set_criterion(&mut self, criterion: GeomAbsShape) {
        self.0.set_criterion(criterion);
    }
    pub fn set_tolerance(&mut self, tol: f64) {
        self.0.set_tolerance(tol);
    }
    pub fn set_split_values(&mut self, vals: &[f64]) {
        self.0.set_split_values(vals);
    }
    pub fn compute(&mut self) {
        self.0.compute();
    }
    pub fn build(&mut self, segment: bool) {
        self.0.build(segment);
    }
    pub fn perform(&mut self, segment: bool) {
        self.0.perform(segment);
    }
    pub fn split_values(&self) -> &[f64] {
        self.0.split_values()
    }
    pub fn get_curves(&self) -> &[HCurve2d] {
        self.0.get_curves()
    }
    pub fn status(&self, status: Status) -> bool {
        self.0.status(status)
    }
}
