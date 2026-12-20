// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BRepBlend/`:
//! - `BRepBlend_CurvPointRadInv.cxx`
//! - `BRepBlend_SurfPointConstRadInv.cxx`
//! - `BRepBlend_SurfPointEvolRadInv.cxx`
//! - `BRepBlend_SurfCurvConstRadInv.cxx`
//! - `BRepBlend_SurfCurvEvolRadInv.cxx`

use std::sync::Arc;

use occt_blend::blend::{BlendCurvPointFuncInv, BlendSurfCurvFuncInv, BlendSurfPointFuncInv};
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geomfill::law::{LawFunc, LawFunction};
use occt_gp::{Pnt, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Matrix, Vector};

use crate::error::Result;

/// Helper: `vec.set_linear_form(a, v1, b, v2)` matching `gp_Vec::SetLinearForm`.
#[inline]
fn lin2(a: f64, v1: Vec3, b: f64, v2: Vec3) -> Vec3 {
    Vec3::new(
        a * v1.x() + b * v2.x(),
        a * v1.y() + b * v2.y(),
        a * v1.z() + b * v2.z(),
    )
}

#[inline]
fn lin2_add(a: f64, v1: Vec3, b: f64, v2: Vec3, v3: Vec3) -> Vec3 {
    Vec3::new(
        a * v1.x() + b * v2.x() + v3.x(),
        a * v1.y() + b * v2.y() + v3.y(),
        a * v1.z() + b * v2.z() + v3.z(),
    )
}

#[inline]
fn xyz_lin2(a: f64, v1: Vec3, b: f64, v2: Vec3) -> Vec3 {
    Vec3::new(
        a * v1.x() + b * v2.x(),
        a * v1.y() + b * v2.y(),
        a * v1.z() + b * v2.z(),
    )
}

#[inline]
fn dot_p(a: Vec3, p: Pnt) -> f64 {
    a.x() * p.x() + a.y() * p.y() + a.z() * p.z()
}

/// Port of `BRepBlend_CurvPointRadInv`.
#[derive(Clone)]
pub struct CurvPointRadInv {
    curv1: Arc<CurveAdaptor>,
    curv2: Arc<CurveAdaptor>,
    point: Pnt,
    choix: i32,
}

impl CurvPointRadInv {
    pub fn new(c1: Arc<CurveAdaptor>, c2: Arc<CurveAdaptor>) -> Self {
        Self {
            curv1: c1,
            curv2: c2,
            point: Pnt::default(),
            choix: 0,
        }
    }

    pub fn set_choix(&mut self, choix: i32) {
        self.choix = choix;
    }

    pub fn set_point(&mut self, p: Pnt) {
        self.point = p;
    }

    pub fn choix(&self) -> i32 {
        self.choix
    }
}

impl FunctionSet for CurvPointRadInv {
    fn nb_variables(&self) -> i32 {
        2
    }

    fn nb_equations(&self) -> i32 {
        2
    }

    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let Ok(c1) = self.curv1.d1(x[1]) else {
            return false;
        };
        let Ok(nplan) = c1.d1.normalized() else {
            return false;
        };
        let the_d = -(dot_p(nplan, c1.p));
        let Ok(c2) = self.curv2.d1(x[2]) else {
            return false;
        };
        f[1] = dot_p(nplan, self.point) + the_d;
        f[2] = dot_p(nplan, c2.p) + the_d;
        true
    }
}

impl FunctionSetWithDerivatives for CurvPointRadInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let Ok(c1) = self.curv1.d2(x[1]) else {
            return false;
        };
        let normd1cur1 = c1.d1.magnitude();
        if normd1cur1 == 0.0 {
            return false;
        }
        let unsurnormd1cur1 = 1.0 / normd1cur1;
        let nplan = c1.d1.scaled(unsurnormd1cur1);
        let dnplan = lin2(-nplan.dot(&c1.d2), nplan, 1.0, c1.d2).scaled(unsurnormd1cur1);
        let dthe_d = -nplan.dot(&c1.d1) - dot_p(dnplan, c1.p);
        d[(1, 1)] = dot_p(dnplan, self.point) + dthe_d;
        d[(1, 2)] = 0.0;
        let Ok(c2) = self.curv2.d1(x[2]) else {
            return false;
        };
        d[(2, 1)] = dot_p(dnplan, c2.p) + dthe_d;
        d[(2, 2)] = nplan.dot(&c2.d1);
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.value(x, f) && self.derivatives(x, d)
    }
}

impl BlendCurvPointFuncInv for CurvPointRadInv {
    fn set_point(&mut self, p: Pnt) {
        self.point = p;
    }

    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        tolerance[1] = self.curv1.resolution(tol).unwrap_or(tol);
        tolerance[2] = self.curv2.resolution(tol).unwrap_or(tol);
    }

    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        inf_bound[1] = self.curv1.first_parameter();
        sup_bound[1] = self.curv1.last_parameter();
        inf_bound[2] = self.curv2.first_parameter();
        sup_bound[2] = self.curv2.last_parameter();
    }

    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let mut valsol = Vector::new(1, 2);
        if !self.value(sol, &mut valsol) {
            return false;
        }
        valsol[1].abs() <= tol && valsol[2].abs() <= tol
    }
}

/// Port of `BRepBlend_SurfPointConstRadInv`.
#[derive(Clone)]
pub struct SurfPointConstRadInv {
    surf: Arc<SurfaceAdaptor>,
    curv: Arc<CurveAdaptor>,
    point: Pnt,
    ray: f64,
    choix: i32,
}

impl SurfPointConstRadInv {
    pub fn new(s: Arc<SurfaceAdaptor>, c: Arc<CurveAdaptor>) -> Self {
        Self {
            surf: s,
            curv: c,
            point: Pnt::default(),
            ray: 0.0,
            choix: 0,
        }
    }

    pub fn set_radius(&mut self, r: f64, choix: i32) {
        self.choix = choix;
        self.ray = match choix {
            1 | 2 => -r.abs(),
            3 | 4 => r.abs(),
            _ => -r.abs(),
        };
    }

    pub fn set_point(&mut self, p: Pnt) {
        self.point = p;
    }

    pub fn ray(&self) -> f64 {
        self.ray
    }
}

impl FunctionSet for SurfPointConstRadInv {
    fn nb_variables(&self) -> i32 {
        3
    }

    fn nb_equations(&self) -> i32 {
        3
    }

    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let Ok(c1) = self.curv.d1(x[1]) else {
            return false;
        };
        let Ok(nplan) = c1.d1.normalized() else {
            return false;
        };
        let the_d = -dot_p(nplan, c1.p);

        let Ok(s1) = self.surf.d1(x[2], x[3]) else {
            return false;
        };
        f[1] = dot_p(nplan, self.point) + the_d;
        f[2] = dot_p(nplan, s1.p) + the_d;
        let mut ns = s1.d1u.crossed(&s1.d1v);
        let norm = nplan.crossed(&ns).magnitude();
        if norm == 0.0 {
            return false;
        }
        let unsurnorm = 1.0 / norm;
        ns = xyz_lin2(nplan.dot(&ns), nplan, -1.0, ns);
        ns = ns.scaled(unsurnorm);
        let mut ref_v = Vec3::from_points(&self.point, &s1.p);
        ref_v = lin2(self.ray, ns, 1.0, ref_v);
        f[3] = ref_v.square_magnitude() - self.ray * self.ray;
        true
    }
}

impl FunctionSetWithDerivatives for SurfPointConstRadInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let Ok(c1) = self.curv.d2(x[1]) else {
            return false;
        };
        let normd1cur = c1.d1.magnitude();
        if normd1cur == 0.0 {
            return false;
        }
        let unsurnormd1cur = 1.0 / normd1cur;
        let nplan = c1.d1.scaled(unsurnormd1cur);
        let dnplan = lin2(-nplan.dot(&c1.d2), nplan, 1.0, c1.d2).scaled(unsurnormd1cur);
        let dthe_d = -nplan.dot(&c1.d1) - dot_p(dnplan, c1.p);
        d[(1, 1)] = dot_p(dnplan, self.point) + dthe_d;
        d[(1, 2)] = 0.0;
        d[(1, 3)] = 0.0;

        let Ok(s1) = self.surf.d2(x[2], x[3]) else {
            return false;
        };
        d[(2, 1)] = dot_p(dnplan, s1.p) + dthe_d;
        d[(2, 2)] = nplan.dot(&s1.d1u);
        d[(2, 3)] = nplan.dot(&s1.d1v);

        let nsurf = s1.d1u.crossed(&s1.d1v);
        let dunsurf = s1.d2u.crossed(&s1.d1v).added(&s1.d1u.crossed(&s1.d2uv));
        let dvnsurf = s1.d1u.crossed(&s1.d2v).added(&s1.d2uv.crossed(&s1.d1v));

        let nplancrosnsurf = nplan.crossed(&nsurf);
        let dwnplancrosnsurf = dnplan.crossed(&nsurf);
        let dunplancrosnsurf = nplan.crossed(&dunsurf);
        let dvnplancrosnsurf = nplan.crossed(&dvnsurf);

        let norm2 = nplancrosnsurf.square_magnitude();
        let norm = norm2.sqrt();
        if norm == 0.0 {
            return false;
        }
        let unsurnorm = 1.0 / norm;
        let raysurnorm = self.ray * unsurnorm;
        let unsurnorm2 = unsurnorm * unsurnorm;
        let raysurnorm2 = self.ray * unsurnorm2;
        let dwnorm = unsurnorm * nplancrosnsurf.dot(&dwnplancrosnsurf);
        let dunorm = unsurnorm * nplancrosnsurf.dot(&dunplancrosnsurf);
        let dvnorm = unsurnorm * nplancrosnsurf.dot(&dvnplancrosnsurf);

        let nplandotnsurf = nplan.dot(&nsurf);
        let dwnplandotnsurf = dnplan.dot(&nsurf);
        let dunplandotnsurf = nplan.dot(&dunsurf);
        let dvnplandotnsurf = nplan.dot(&dvnsurf);

        let temp = lin2(nplandotnsurf, nplan, -1.0, nsurf);
        let dwtemp = lin2(nplandotnsurf, dnplan, dwnplandotnsurf, nplan);
        let dutemp = lin2(dunplandotnsurf, nplan, -1.0, dunsurf);
        let dvtemp = lin2(dvnplandotnsurf, nplan, -1.0, dvnsurf);

        let corde = Vec3::from_points(&self.point, &s1.p);
        let mut ref_v = lin2(raysurnorm, temp, 1.0, corde);
        let dwref = lin2(raysurnorm, dwtemp, -raysurnorm2 * dwnorm, temp);
        let duref = lin2_add(raysurnorm, dutemp, -raysurnorm2 * dunorm, temp, s1.d1u);
        let dvref = lin2_add(raysurnorm, dvtemp, -raysurnorm2 * dvnorm, temp, s1.d1v);

        ref_v = ref_v.added(&ref_v);
        d[(3, 1)] = ref_v.dot(&dwref);
        d[(3, 2)] = ref_v.dot(&duref);
        d[(3, 3)] = ref_v.dot(&dvref);
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.value(x, f) && self.derivatives(x, d)
    }
}

impl BlendSurfPointFuncInv for SurfPointConstRadInv {
    fn set_point(&mut self, p: Pnt) {
        self.point = p;
    }

    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        tolerance[1] = self.curv.resolution(tol).unwrap_or(tol);
        tolerance[2] = self.surf.u_resolution(tol).unwrap_or(tol);
        tolerance[3] = self.surf.v_resolution(tol).unwrap_or(tol);
    }

    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        inf_bound[1] = self.curv.first_parameter();
        sup_bound[1] = self.curv.last_parameter();
        inf_bound[2] = self.surf.first_u_parameter();
        sup_bound[2] = self.surf.last_u_parameter();
        inf_bound[3] = self.surf.first_v_parameter();
        sup_bound[3] = self.surf.last_v_parameter();
    }

    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let mut valsol = Vector::new(1, 3);
        if !self.value(sol, &mut valsol) {
            return false;
        }
        valsol[1].abs() <= tol
            && valsol[2].abs() <= tol
            && valsol[3].abs() <= 2.0 * tol * self.ray.abs()
    }
}

/// Port of `BRepBlend_SurfPointEvolRadInv`.
pub struct SurfPointEvolRadInv {
    surf: Arc<SurfaceAdaptor>,
    curv: Arc<CurveAdaptor>,
    tevol: LawFunc,
    point: Pnt,
    sg1: f64,
    choix: i32,
}

impl SurfPointEvolRadInv {
    pub fn new(
        s: Arc<SurfaceAdaptor>,
        c: Arc<CurveAdaptor>,
        evol: LawFunc,
    ) -> Self {
        Self {
            surf: s,
            curv: c,
            tevol: evol,
            point: Pnt::default(),
            sg1: -1.0,
            choix: 0,
        }
    }

    pub fn set(&mut self, choix: i32) {
        self.choix = choix;
        self.sg1 = match choix {
            1 | 2 => -1.0,
            3 | 4 => 1.0,
            _ => -1.0,
        };
    }

    pub fn set_point(&mut self, p: Pnt) {
        self.point = p;
    }

    pub fn choix(&self) -> i32 {
        self.choix
    }
}

impl FunctionSet for SurfPointEvolRadInv {
    fn nb_variables(&self) -> i32 {
        3
    }

    fn nb_equations(&self) -> i32 {
        3
    }

    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let Ok(rv) = self.tevol.value(x[1]) else {
            return false;
        };
        let ray = self.sg1 * rv;
        let mut tmp = SurfPointConstRadInv::new(self.surf.clone(), self.curv.clone());
        tmp.ray = ray;
        tmp.point = self.point;
        tmp.value(x, f)
    }
}

impl FunctionSetWithDerivatives for SurfPointEvolRadInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 3);
        self.values(x, &mut f, d)
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let (rval, rder) = match self.tevol.d1(x[1]) {
            Ok(v) => v,
            Err(_) => return false,
        };
        let ray = self.sg1 * rval;
        let dray = self.sg1 * rder;
        let mut tmp = SurfPointConstRadInv::new(self.surf.clone(), self.curv.clone());
        tmp.ray = ray;
        tmp.point = self.point;
        if !tmp.values(x, f, d) {
            return false;
        }
        // Account for dr/dw term in dF3/dw.
        let Ok(c1) = self.curv.d1(x[1]) else {
            return false;
        };
        let Ok(nplan) = c1.d1.normalized() else {
            return false;
        };
        let Ok(s1) = self.surf.d1(x[2], x[3]) else {
            return false;
        };
        let ns0 = s1.d1u.crossed(&s1.d1v);
        let norm = nplan.crossed(&ns0).magnitude();
        if norm == 0.0 {
            return false;
        }
        let ns = lin2(nplan.dot(&ns0), nplan, -1.0, ns0).scaled(1.0 / norm);
        let ref_v = lin2(ray, ns, 1.0, Vec3::from_points(&self.point, &s1.p));
        let extra = 2.0 * (ref_v.dot(&ns) - ray) * dray;
        d[(3, 1)] += extra;
        true
    }
}

/// Port of `BRepBlend_SurfCurvConstRadInv`.
#[derive(Clone)]
pub struct SurfCurvConstRadInv {
    surf: Arc<SurfaceAdaptor>,
    curv: Arc<CurveAdaptor>,
    rst: Option<Arc<Curve2dAdaptor>>,
    ray: f64,
    choix: i32,
}

impl SurfCurvConstRadInv {
    pub fn new(s: Arc<SurfaceAdaptor>, c: Arc<CurveAdaptor>) -> Self {
        Self {
            surf: s,
            curv: c,
            rst: None,
            ray: 0.0,
            choix: 0,
        }
    }

    pub fn set_radius(&mut self, r: f64, choix: i32) {
        self.choix = choix;
        self.ray = match choix {
            1 | 2 => -r.abs(),
            3 | 4 => r.abs(),
            _ => -r.abs(),
        };
    }

    pub fn set_rst(&mut self, rst: Arc<Curve2dAdaptor>) {
        self.rst = Some(rst);
    }

    pub fn ray(&self) -> f64 {
        self.ray
    }

    pub fn eval_rst_d1(&self, w: f64) -> Result<Pnt> {
        let rst = self
            .rst
            .as_ref()
            .ok_or(occt_blend::Error::NoSuchObject("no rst curve"))
            .map_err(|e| crate::error::Error::Message(e.to_string()))?;
        let p2 = rst.value(w)?;
        Ok(self.surf.value(p2.x(), p2.y())?)
    }
}

impl FunctionSet for SurfCurvConstRadInv {
    fn nb_variables(&self) -> i32 {
        3
    }

    fn nb_equations(&self) -> i32 {
        3
    }

    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let Some(rst) = self.rst.as_ref() else {
            return false;
        };
        let Ok(p2) = rst.value(x[3]) else {
            return false;
        };
        let Ok(pt) = self.surf.value(p2.x(), p2.y()) else {
            return false;
        };
        let mut sp = SurfPointConstRadInv::new(self.surf.clone(), self.curv.clone());
        sp.ray = self.ray;
        sp.point = pt;
        sp.value(x, f)
    }
}

impl FunctionSetWithDerivatives for SurfCurvConstRadInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 3);
        self.values(x, &mut f, d)
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let Some(rst) = self.rst.as_ref() else {
            return false;
        };
        let Ok(r1) = rst.d1(x[3]) else {
            return false;
        };
        let Ok(s1) = self.surf.d1(r1.p.x(), r1.p.y()) else {
            return false;
        };
        let mut sp = SurfPointConstRadInv::new(self.surf.clone(), self.curv.clone());
        sp.ray = self.ray;
        sp.point = s1.p;
        if !sp.values(x, f, d) {
            return false;
        }
        // Approximate d/dw_rst along tangent using central differences on the last column.
        let eps = 1e-7;
        let mut xm = x.clone();
        xm[3] = x[3] - eps;
        let mut xp = x.clone();
        xp[3] = x[3] + eps;
        let (mut fm, mut fp) = (Vector::new(1, 3), Vector::new(1, 3));
        if self.value(&xm, &mut fm) && self.value(&xp, &mut fp) {
            for i in 1..=3 {
                d[(i, 3)] = (fp[i] - fm[i]) / (2.0 * eps);
            }
        }
        true
    }
}

impl BlendSurfCurvFuncInv for SurfCurvConstRadInv {
    #[allow(clippy::arc_with_non_send_sync)]
    fn set_curve(&mut self, rst: Curve2dAdaptor) {
        self.rst = Some(Arc::new(rst));
    }

    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        tolerance[1] = self.curv.resolution(tol).unwrap_or(tol);
        tolerance[2] = self.surf.u_resolution(tol).unwrap_or(tol);
        tolerance[3] = self.surf.v_resolution(tol).unwrap_or(tol);
    }

    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        inf_bound[1] = self.curv.first_parameter();
        sup_bound[1] = self.curv.last_parameter();
        inf_bound[2] = self.surf.first_u_parameter();
        sup_bound[2] = self.surf.last_u_parameter();
        inf_bound[3] = self.surf.first_v_parameter();
        sup_bound[3] = self.surf.last_v_parameter();
    }

    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let mut valsol = Vector::new(1, 3);
        if !self.value(sol, &mut valsol) {
            return false;
        }
        valsol[1].abs() <= tol
            && valsol[2].abs() <= tol
            && valsol[3].abs() <= 2.0 * tol * self.ray.abs()
    }
}

/// Port of `BRepBlend_SurfCurvEvolRadInv`.
pub struct SurfCurvEvolRadInv {
    surf: Arc<SurfaceAdaptor>,
    curv: Arc<CurveAdaptor>,
    rst: Option<Arc<Curve2dAdaptor>>,
    tevol: LawFunc,
    choix: i32,
}

impl SurfCurvEvolRadInv {
    pub fn new(
        s: Arc<SurfaceAdaptor>,
        c: Arc<CurveAdaptor>,
        evol: LawFunc,
    ) -> Self {
        Self {
            surf: s,
            curv: c,
            rst: None,
            tevol: evol,
            choix: 0,
        }
    }

    pub fn set(&mut self, choix: i32) {
        self.choix = choix;
    }

    pub fn set_rst(&mut self, rst: Arc<Curve2dAdaptor>) {
        self.rst = Some(rst);
    }

    pub fn choix(&self) -> i32 {
        self.choix
    }
}

impl FunctionSet for SurfCurvEvolRadInv {
    fn nb_variables(&self) -> i32 {
        3
    }

    fn nb_equations(&self) -> i32 {
        3
    }

    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let Some(rst) = self.rst.as_ref() else {
            return false;
        };
        let Ok(p2) = rst.value(x[3]) else {
            return false;
        };
        let Ok(pt) = self.surf.value(p2.x(), p2.y()) else {
            return false;
        };
        let mut sp = SurfPointEvolRadInv::new(
            self.surf.clone(),
            self.curv.clone(),
            self.tevol.clone(),
        );
        sp.set(self.choix);
        sp.set_point(pt);
        sp.value(x, f)
    }
}

impl FunctionSetWithDerivatives for SurfCurvEvolRadInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let eps = 1e-7;
        for j in 1..=3 {
            let (mut xm, mut xp) = (x.clone(), x.clone());
            xm[j] = x[j] - eps;
            xp[j] = x[j] + eps;
            let (mut fm, mut fp) = (Vector::new(1, 3), Vector::new(1, 3));
            if !self.value(&xm, &mut fm) || !self.value(&xp, &mut fp) {
                return false;
            }
            for i in 1..=3 {
                d[(i, j)] = (fp[i] - fm[i]) / (2.0 * eps);
            }
        }
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.value(x, f) && self.derivatives(x, d)
    }
}
