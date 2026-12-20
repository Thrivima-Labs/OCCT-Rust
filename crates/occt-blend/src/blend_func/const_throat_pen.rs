// Copyright (c) 2015-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/`:
//! `BlendFunc_ConstThroatWithPenetration.{hxx,cxx}` and
//! `BlendFunc_ConstThroatWithPenetrationInv.{hxx,cxx}`.

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::Shape as GeomAbsShape;
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Gauss, Matrix, Vector};

use crate::blend::{BlendAppFunction, BlendFuncInv, BlendFunction, BlendPoint};
use crate::blend_func::const_throat::{BlendFuncConstThroat, BlendFuncConstThroatInv};
use crate::blend_func::corde::set_linear_form_2;
use crate::blend_func::gen_chamfer::{gen_chamfer_section_d0, gen_chamfer_section_d1};
use crate::error::{Error, Result};

/// Port of `BlendFunc_ConstThroatWithPenetration`.
#[derive(Clone)]
pub struct BlendFuncConstThroatWithPenetration {
    pub inner: BlendFuncConstThroat,
}

impl BlendFuncConstThroatWithPenetration {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        Self {
            inner: BlendFuncConstThroat::new(surf1, surf2, c),
        }
    }

    pub fn set(&mut self, a_throat: f64, dist2: f64, choix: i32) {
        self.inner.set(a_throat, dist2, choix);
    }
}

impl FunctionSet for BlendFuncConstThroatWithPenetration {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let s = &mut self.inner;
        s.pts1 = s.base.surf1.value(x.value(1), x.value(2)).unwrap();
        s.pts2 = s.base.surf2.value(x.value(3), x.value(4)).unwrap();

        *f.value_mut(1) = s.nplan.xyz().dot(s.pts1.xyz()) + s.the_d;
        *f.value_mut(2) = s.nplan.xyz().dot(s.pts2.xyz()) + s.the_d;

        let vref = Vec3::from_points(&s.ptgui, &s.pts1);
        *f.value_mut(3) = vref.square_magnitude() - s.throat * s.throat;

        let vec12 = Vec3::from_points(&s.pts1, &s.pts2);
        *f.value_mut(4) = vref.dot(&vec12);
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncConstThroatWithPenetration {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let s = &mut self.inner;
        let r1 = s.base.surf1.d1(x.value(1), x.value(2)).unwrap();
        s.pts1 = r1.p;
        s.d1u1 = r1.d1u;
        s.d1v1 = r1.d1v;
        let r2 = s.base.surf2.d1(x.value(3), x.value(4)).unwrap();
        s.pts2 = r2.p;
        s.d1u2 = r2.d1u;
        s.d1v2 = r2.d1v;

        let vref = Vec3::from_points(&s.ptgui, &s.pts1);
        let vec12 = Vec3::from_points(&s.pts1, &s.pts2);

        *d.value_mut(1, 1) = s.nplan.dot(&s.d1u1);
        *d.value_mut(1, 2) = s.nplan.dot(&s.d1v1);
        *d.value_mut(1, 3) = 0.0;
        *d.value_mut(1, 4) = 0.0;
        *d.value_mut(2, 1) = 0.0;
        *d.value_mut(2, 2) = 0.0;
        *d.value_mut(2, 3) = s.nplan.dot(&s.d1u2);
        *d.value_mut(2, 4) = s.nplan.dot(&s.d1v2);
        *d.value_mut(3, 1) = 2.0 * vref.dot(&s.d1u1);
        *d.value_mut(3, 2) = 2.0 * vref.dot(&s.d1v1);
        *d.value_mut(3, 3) = 0.0;
        *d.value_mut(3, 4) = 0.0;
        *d.value_mut(4, 1) = s.d1u1.dot(&vec12) - vref.dot(&s.d1u1);
        *d.value_mut(4, 2) = s.d1v1.dot(&vec12) - vref.dot(&s.d1v1);
        *d.value_mut(4, 3) = vref.dot(&s.d1u2);
        *d.value_mut(4, 4) = vref.dot(&s.d1v2);
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let val = self.value(x, f);
        val && self.derivatives(x, d)
    }
}

impl BlendAppFunction for BlendFuncConstThroatWithPenetration {
    fn set_param(&mut self, param: f64) {
        self.inner.set_param(param);
    }
    fn set_bounds(&mut self, first: f64, last: f64) {
        self.inner.set_bounds(first, last);
    }
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        self.inner.get_tolerance(tolerance, tol);
    }
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        self.inner.get_bounds(inf_bound, sup_bound);
    }
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let mut secmember = Vector::new(1, 4);
        let mut valsol = Vector::new(1, 4);
        let mut gradsol = Matrix::new(1, 4, 1, 4);
        self.value(sol, &mut valsol);
        self.derivatives(sol, &mut gradsol);
        let s = &mut self.inner;
        s.base.tol = tol;

        if valsol.value(1).abs() <= tol
            && valsol.value(2).abs() <= tol
            && valsol.value(3).abs() <= tol * tol
            && valsol.value(4).abs() <= tol
        {
            let dnplan = set_linear_form_2(
                1.0 / s.normtg,
                s.d2gui,
                -(1.0 / s.normtg) * s.nplan.dot(&s.d2gui),
                s.nplan,
            );
            let temp1 = Vec3::from_xyz(s.pts1.xyz().subtracted(s.ptgui.xyz()));
            let temp2 = Vec3::from_xyz(s.pts2.xyz().subtracted(s.ptgui.xyz()));
            let temp3 = Vec3::from_xyz(s.pts2.xyz().subtracted(s.pts1.xyz()));
            let r1 = s.base.surf1.d1(sol.value(1), sol.value(2)).unwrap();
            s.pts1 = r1.p;
            s.d1u1 = r1.d1u;
            s.d1v1 = r1.d1v;
            let r2 = s.base.surf2.d1(sol.value(3), sol.value(4)).unwrap();
            s.pts2 = r2.p;
            s.d1u2 = r2.d1u;
            s.d1v2 = r2.d1v;

            *secmember.value_mut(1) = s.nplan.dot(&s.d1gui) - dnplan.dot(&temp1);
            *secmember.value_mut(2) = s.nplan.dot(&s.d1gui) - dnplan.dot(&temp2);
            *secmember.value_mut(3) = 2.0 * s.d1gui.dot(&temp1);
            *secmember.value_mut(4) = s.d1gui.dot(&temp3);

            s.istangent = true;
            if let Ok(resol) = Gauss::new(&gradsol, 1.0e-14) {
                if resol.is_done() {
                    let mut ans = Vector::new(1, secmember.length());
                    if resol.solve(&secmember, &mut ans).is_ok() {
                        s.tg1 = set_linear_form_2(ans.value(1), s.d1u1, ans.value(2), s.d1v1);
                        s.tg2 = set_linear_form_2(ans.value(3), s.d1u2, ans.value(4), s.d1v2);
                        s.tg12d = Vec2d::new(ans.value(1), ans.value(2));
                        s.tg22d = Vec2d::new(ans.value(3), ans.value(4));
                        s.istangent = false;
                    }
                }
            }
            s.base.distmin = s.base.distmin.min(s.pts1.distance(&s.pts2));
            return true;
        }
        false
    }
    fn get_minimal_distance(&self) -> Result<f64> {
        self.inner.get_minimal_distance()
    }
    fn pnt1(&self) -> &Pnt {
        &self.inner.pts1
    }
    fn pnt2(&self) -> &Pnt {
        &self.inner.pts2
    }
    fn is_rational(&self) -> bool {
        false
    }
    fn get_section_size(&self) -> f64 {
        panic!("NotImplemented: BlendFunc_ConstThroatWithPenetration::GetSectionSize()")
    }
    fn get_minimal_weight(&self, weights: &mut [f64]) {
        self.inner.get_minimal_weight(weights);
    }
    fn nb_intervals(&self, s: GeomAbsShape) -> i32 {
        self.inner.nb_intervals(s)
    }
    fn intervals(&self, t: &mut [f64], s: GeomAbsShape) {
        self.inner.intervals(t, s);
    }
    fn get_shape(&self) -> (i32, i32, i32, i32) {
        self.inner.get_shape()
    }
    fn get_tolerance_uv(&self, bound_tol: f64, surf_tol: f64, angle_tol: f64, tol_3d: &mut Vector) {
        self.inner.get_tolerance_uv(bound_tol, surf_tol, angle_tol, tol_3d);
    }
    fn knots(&self, t_knots: &mut [f64]) {
        self.inner.knots(t_knots);
    }
    fn mults(&self, t_mults: &mut [i32]) {
        self.inner.mults(t_mults);
    }
    fn section_d1(
        &mut self,
        p: &BlendPoint,
        poles: &mut [Pnt],
        dp_oles: &mut [Vec3],
        poles_2d: &mut [Pnt2d],
        dp_oles_2d: &mut [Vec2d],
        weights: &mut [f64],
        d_weights: &mut [f64],
    ) -> bool {
        let tol = self.inner.base.tol;
        gen_chamfer_section_d1(
            self,
            tol,
            p,
            poles,
            dp_oles,
            poles_2d,
            dp_oles_2d,
            weights,
            d_weights,
        )
    }
    fn section_d0(
        &mut self,
        p: &BlendPoint,
        poles: &mut [Pnt],
        poles_2d: &mut [Pnt2d],
        weights: &mut [f64],
    ) {
        gen_chamfer_section_d0(self, p, poles, poles_2d, weights);
    }
    fn resolution(&self, ic2d: i32, tol: f64) -> (f64, f64) {
        self.inner.resolution(ic2d, tol)
    }
}

impl BlendFunction for BlendFuncConstThroatWithPenetration {
    fn point_on_s1(&self) -> &Pnt {
        &self.inner.pts1
    }
    fn point_on_s2(&self) -> &Pnt {
        &self.inner.pts2
    }
    fn is_tangency_point(&self) -> bool {
        self.inner.istangent
    }
    fn tangent_on_s1(&self) -> Result<&Vec3> {
        if self.inner.istangent {
            return Err(Error::DomainError(
                "BlendFunc_ConstThroatWithPenetration::TangentOnS1",
            ));
        }
        Ok(&self.inner.tg1)
    }
    fn tangent_2d_on_s1(&self) -> Result<&Vec2d> {
        if self.inner.istangent {
            return Err(Error::DomainError(
                "BlendFunc_ConstThroatWithPenetration::Tangent2dOnS1",
            ));
        }
        Ok(&self.inner.tg12d)
    }
    fn tangent_on_s2(&self) -> Result<&Vec3> {
        if self.inner.istangent {
            return Err(Error::DomainError(
                "BlendFunc_ConstThroatWithPenetration::TangentOnS2",
            ));
        }
        Ok(&self.inner.tg2)
    }
    fn tangent_2d_on_s2(&self) -> Result<&Vec2d> {
        if self.inner.istangent {
            return Err(Error::DomainError(
                "BlendFunc_ConstThroatWithPenetration::Tangent2dOnS2",
            ));
        }
        Ok(&self.inner.tg22d)
    }
    fn tangent(&self, u1: f64, v1: f64, u2: f64, v2: f64) -> (Vec3, Vec3, Vec3, Vec3) {
        self.inner.tangent(u1, v1, u2, v2)
    }
}

/// Port of `BlendFunc_ConstThroatWithPenetrationInv`.
#[derive(Clone)]
pub struct BlendFuncConstThroatWithPenetrationInv {
    pub inner: BlendFuncConstThroatInv,
}

impl BlendFuncConstThroatWithPenetrationInv {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        Self {
            inner: BlendFuncConstThroatInv::new(surf1, surf2, c),
        }
    }

    pub fn set(&mut self, a_throat: f64, dist2: f64, choix: i32) {
        self.inner.set(a_throat, dist2, choix);
    }
}

impl FunctionSet for BlendFuncConstThroatWithPenetrationInv {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let s = &mut self.inner;
        let cs = s.base.csurf.as_ref().expect("csurf not set");
        let Ok(occt_geom::Curve2dD1 { p: p2d, d1: _v2d }) = cs.d1(x.value(1)) else {
            return false;
        };
        s.param = x.value(2);
        let occt_geom::CurveD2 { p: pt, d1, d2 } = s.base.curv.d2(s.param).unwrap();
        s.ptgui = pt;
        s.d1gui = d1;
        s.d2gui = d2;
        s.normtg = s.d1gui.magnitude();
        s.nplan = s.d1gui.normalized().unwrap();
        s.the_d = -s.nplan.xyz().dot(s.ptgui.xyz());

        let (u1, v1, u2, v2) = if s.base.first {
            (p2d.x(), p2d.y(), x.value(3), x.value(4))
        } else {
            (x.value(3), x.value(4), p2d.x(), p2d.y())
        };
        s.pts1 = s.base.surf1.value(u1, v1).unwrap();
        s.pts2 = s.base.surf2.value(u2, v2).unwrap();

        *f.value_mut(1) = s.nplan.xyz().dot(s.pts1.xyz()) + s.the_d;
        *f.value_mut(2) = s.nplan.xyz().dot(s.pts2.xyz()) + s.the_d;

        let vref = Vec3::from_points(&s.ptgui, &s.pts1);
        *f.value_mut(3) = vref.square_magnitude() - s.throat * s.throat;

        let vec12 = Vec3::from_points(&s.pts1, &s.pts2);
        *f.value_mut(4) = vref.dot(&vec12);
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncConstThroatWithPenetrationInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let s = &mut self.inner;
        let cs = s.base.csurf.as_ref().expect("csurf not set");
        let Ok(occt_geom::Curve2dD1 { p: p2d, d1: v2d }) = cs.d1(x.value(1)) else {
            return false;
        };
        s.param = x.value(2);
        let occt_geom::CurveD2 { p: pt, d1, d2 } = s.base.curv.d2(s.param).unwrap();
        s.ptgui = pt;
        s.d1gui = d1;
        s.d2gui = d2;
        s.normtg = s.d1gui.magnitude();
        s.nplan = s.d1gui.normalized().unwrap();
        s.the_d = -s.nplan.xyz().dot(s.ptgui.xyz());

        let dnplan = set_linear_form_2(
            1.0 / s.normtg,
            s.d2gui,
            -(1.0 / s.normtg) * s.nplan.dot(&s.d2gui),
            s.nplan,
        );
        // Faithful order: OCCT reads cached pts1/pts2 before evaluating surf1/surf2 D1.
        let temp1 = Vec3::from_xyz(s.pts1.xyz().subtracted(s.ptgui.xyz()));
        let temp2 = Vec3::from_xyz(s.pts2.xyz().subtracted(s.ptgui.xyz()));
        let temp3 = Vec3::from_xyz(s.pts2.xyz().subtracted(s.pts1.xyz()));

        let (u1, v1, u2, v2) = if s.base.first {
            (p2d.x(), p2d.y(), x.value(3), x.value(4))
        } else {
            (x.value(3), x.value(4), p2d.x(), p2d.y())
        };
        let r1 = s.base.surf1.d1(u1, v1).unwrap();
        s.pts1 = r1.p;
        s.d1u1 = r1.d1u;
        s.d1v1 = r1.d1v;
        let r2 = s.base.surf2.d1(u2, v2).unwrap();
        s.pts2 = r2.p;
        s.d1u2 = r2.d1u;
        s.d1v2 = r2.d1v;

        if s.base.first {
            let temp = set_linear_form_2(v2d.x(), s.d1u1, v2d.y(), s.d1v1);
            *d.value_mut(1, 1) = s.nplan.dot(&temp);
            *d.value_mut(2, 1) = 0.0;
            *d.value_mut(3, 1) = 2.0 * temp1.dot(&temp);
            *d.value_mut(4, 1) = temp.dot(&temp3) - temp.dot(&temp1);

            *d.value_mut(1, 3) = 0.0;
            *d.value_mut(1, 4) = 0.0;
            *d.value_mut(2, 3) = s.nplan.dot(&s.d1u2);
            *d.value_mut(2, 4) = s.nplan.dot(&s.d1v2);
            *d.value_mut(3, 3) = 0.0;
            *d.value_mut(3, 4) = 0.0;
            *d.value_mut(4, 3) = temp1.dot(&s.d1u2);
            *d.value_mut(4, 4) = temp1.dot(&s.d1v2);
        } else {
            let temp = set_linear_form_2(v2d.x(), s.d1u2, v2d.y(), s.d1v2);
            *d.value_mut(1, 1) = 0.0;
            *d.value_mut(2, 1) = s.nplan.dot(&temp);
            *d.value_mut(3, 1) = 0.0;
            *d.value_mut(4, 1) = temp1.dot(&temp);

            *d.value_mut(1, 3) = s.nplan.dot(&s.d1u1);
            *d.value_mut(1, 4) = s.nplan.dot(&s.d1v1);
            *d.value_mut(2, 3) = 0.0;
            *d.value_mut(2, 4) = 0.0;
            *d.value_mut(3, 3) = 2.0 * temp1.dot(&s.d1u1);
            *d.value_mut(3, 4) = 2.0 * temp1.dot(&s.d1v1);
            *d.value_mut(4, 3) = s.d1u1.dot(&temp3) - s.d1u1.dot(&temp1);
            *d.value_mut(4, 4) = s.d1v1.dot(&temp3) - s.d1v1.dot(&temp1);
        }

        *d.value_mut(1, 2) = dnplan.dot(&temp1) - s.nplan.dot(&s.d1gui);
        *d.value_mut(2, 2) = dnplan.dot(&temp2) - s.nplan.dot(&s.d1gui);
        *d.value_mut(3, 2) = -2.0 * s.d1gui.dot(&temp1);
        *d.value_mut(4, 2) = -s.d1gui.dot(&temp3);
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.value(x, f);
        self.derivatives(x, d);
        true
    }
}

impl BlendFuncInv for BlendFuncConstThroatWithPenetrationInv {
    fn set_curve(&mut self, on_first: bool, c_on_surf: Curve2dAdaptor) {
        self.inner.set_curve(on_first, c_on_surf);
    }
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        self.inner.get_tolerance(tolerance, tol);
    }
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        self.inner.get_bounds(inf_bound, sup_bound);
    }
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let mut valsol = Vector::new(1, 4);
        self.value(sol, &mut valsol);
        valsol.value(1).abs() <= tol
            && valsol.value(2).abs() <= tol
            && valsol.value(3).abs() <= tol * tol
            && valsol.value(4).abs() <= tol
    }
}
