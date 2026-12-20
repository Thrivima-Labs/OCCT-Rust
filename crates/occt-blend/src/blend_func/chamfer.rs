// Copyright (c) 1996-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/`:
//! `BlendFunc_Chamfer.{hxx,cxx}` and `BlendFunc_ChamfInv.{hxx,cxx}`.

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::Shape as GeomAbsShape;
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Matrix, Vector};

use crate::blend::{BlendAppFunction, BlendFuncInv, BlendFunction, BlendPoint};
use crate::blend_func::corde::{set_linear_form_2, BlendFuncCorde};
use crate::blend_func::gen_chamfer::{
    gen_chamfer_section_d0, gen_chamfer_section_d1, BlendFuncGenChamfInv, BlendFuncGenChamfer,
};
use crate::error::{Error, Result};

/// Port of `BlendFunc_Chamfer`.
#[derive(Clone)]
pub struct BlendFuncChamfer {
    pub base: BlendFuncGenChamfer,
    corde1: BlendFuncCorde,
    corde2: BlendFuncCorde,
}

impl BlendFuncChamfer {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, cg: CurveAdaptor) -> Self {
        let corde1 = BlendFuncCorde::new(surf1.clone(), cg.clone());
        let corde2 = BlendFuncCorde::new(surf2.clone(), cg.clone());
        Self {
            base: BlendFuncGenChamfer::new(surf1, surf2, cg),
            corde1,
            corde2,
        }
    }

    pub fn set(&mut self, dist1: f64, dist2: f64, choix: i32) {
        self.corde1.set_dist(dist1);
        self.corde2.set_dist(dist2);
        self.base.choix = choix;
    }
}

impl FunctionSet for BlendFuncChamfer {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let mut x2 = Vector::new(1, 2);
        let mut f2 = Vector::new(1, 2);
        *x2.value_mut(1) = x.value(1);
        *x2.value_mut(2) = x.value(2);
        self.corde1.value(&x2, &mut f2);
        *f.value_mut(1) = f2.value(1);
        *f.value_mut(2) = f2.value(2);

        *x2.value_mut(1) = x.value(3);
        *x2.value_mut(2) = x.value(4);
        self.corde2.value(&x2, &mut f2);
        *f.value_mut(3) = f2.value(1);
        *f.value_mut(4) = f2.value(2);
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncChamfer {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut x2 = Vector::new(1, 2);
        let mut d2 = Matrix::new(1, 2, 1, 2);
        *x2.value_mut(1) = x.value(1);
        *x2.value_mut(2) = x.value(2);
        self.corde1.derivatives(&x2, &mut d2);
        for i in 1..3 {
            for j in 1..3 {
                *d.value_mut(i, j) = d2.value(i, j);
                *d.value_mut(i, j + 2) = 0.0;
            }
        }
        *x2.value_mut(1) = x.value(3);
        *x2.value_mut(2) = x.value(4);
        self.corde2.derivatives(&x2, &mut d2);
        for i in 1..3 {
            for j in 1..3 {
                *d.value_mut(i + 2, j + 2) = d2.value(i, j);
                *d.value_mut(i + 2, j) = 0.0;
            }
        }
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let val = self.value(x, f);
        val && self.derivatives(x, d)
    }
}

impl BlendAppFunction for BlendFuncChamfer {
    fn set_param(&mut self, param: f64) {
        let _ = self.corde1.set_param(param);
        let _ = self.corde2.set_param(param);
    }
    fn set_bounds(&mut self, first: f64, last: f64) {
        self.base.set_bounds(first, last);
    }
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        self.base.get_tolerance(tolerance, tol);
    }
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        self.base.get_bounds(inf_bound, sup_bound);
    }
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let mut sol1 = Vector::new(1, 2);
        let mut sol2 = Vector::new(1, 2);
        *sol1.value_mut(1) = sol.value(1);
        *sol1.value_mut(2) = sol.value(2);
        *sol2.value_mut(1) = sol.value(3);
        *sol2.value_mut(2) = sol.value(4);
        let mut issol = self.corde1.is_solution(&sol1, tol);
        issol = issol && self.corde2.is_solution(&sol2, tol);
        self.base.tol = tol;
        if issol {
            self.base.distmin = self
                .base
                .distmin
                .min(self.corde1.point_on_s().distance(self.corde2.point_on_s()));
        }
        issol
    }
    fn get_minimal_distance(&self) -> Result<f64> {
        Ok(self.base.get_minimal_distance())
    }
    fn pnt1(&self) -> &Pnt {
        self.corde1.point_on_s()
    }
    fn pnt2(&self) -> &Pnt {
        self.corde2.point_on_s()
    }
    fn is_rational(&self) -> bool {
        false
    }
    fn get_section_size(&self) -> f64 {
        panic!("NotImplemented: BlendFunc_Chamfer::GetSectionSize()")
    }
    fn get_minimal_weight(&self, weights: &mut [f64]) {
        self.base.get_minimal_weight(weights);
    }
    fn nb_intervals(&self, s: GeomAbsShape) -> i32 {
        self.base.nb_intervals(s)
    }
    fn intervals(&self, t: &mut [f64], s: GeomAbsShape) {
        self.base.intervals(t, s);
    }
    fn get_shape(&self) -> (i32, i32, i32, i32) {
        self.base.get_shape()
    }
    fn get_tolerance_uv(&self, bound_tol: f64, surf_tol: f64, angle_tol: f64, tol_3d: &mut Vector) {
        self.base.get_tolerance_uv(bound_tol, surf_tol, angle_tol, tol_3d);
    }
    fn knots(&self, t_knots: &mut [f64]) {
        self.base.knots(t_knots);
    }
    fn mults(&self, t_mults: &mut [i32]) {
        self.base.mults(t_mults);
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
        let tol = self.base.tol;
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
        self.base.resolution(ic2d, tol)
    }
}

impl BlendFunction for BlendFuncChamfer {
    fn point_on_s1(&self) -> &Pnt {
        self.corde1.point_on_s()
    }
    fn point_on_s2(&self) -> &Pnt {
        self.corde2.point_on_s()
    }
    fn is_tangency_point(&self) -> bool {
        self.corde1.is_tangency_point() && self.corde2.is_tangency_point()
    }
    fn tangent_on_s1(&self) -> Result<&Vec3> {
        self.corde1.tangent_on_s()
    }
    fn tangent_2d_on_s1(&self) -> Result<&Vec2d> {
        self.corde1.tangent_2d_on_s()
    }
    fn tangent_on_s2(&self) -> Result<&Vec3> {
        self.corde2.tangent_on_s()
    }
    fn tangent_2d_on_s2(&self) -> Result<&Vec2d> {
        self.corde2.tangent_2d_on_s()
    }
    fn tangent(&self, u1: f64, v1: f64, u2: f64, v2: f64) -> (Vec3, Vec3, Vec3, Vec3) {
        let nplan = *self.corde1.n_plan();
        let occt_geom::SurfD1 { p: _, d1u: d1u1, d1v: d1v1 } = self.base.surf1.d1(u1, v1).unwrap();
        let nm_f = d1u1.crossed(&d1v1);
        let occt_geom::SurfD1 { p: _, d1u: d1u2, d1v: d1v2 } = self.base.surf2.d1(u2, v2).unwrap();
        let nm_l = d1u2.crossed(&d1v2);

        let mut tg_f = nplan.crossed(&nm_f).normalized().unwrap();
        let mut tg_l = nplan.crossed(&nm_l).normalized().unwrap();
        let c = self.base.choix;
        let mut rev_f = false;
        let mut rev_l = false;
        if c == 2 || c == 5 {
            rev_f = true;
            rev_l = true;
        }
        if c == 4 || c == 7 {
            rev_l = true;
        }
        if c == 3 || c == 8 {
            rev_f = true;
        }
        if rev_f {
            tg_f.reverse();
        }
        if rev_l {
            tg_l.reverse();
        }
        (tg_f, tg_l, nm_f, nm_l)
    }
}

/// Port of `BlendFunc_ChamfInv`.
#[derive(Clone)]
pub struct BlendFuncChamfInv {
    pub base: BlendFuncGenChamfInv,
    corde1: BlendFuncCorde,
    corde2: BlendFuncCorde,
}

impl BlendFuncChamfInv {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        let corde1 = BlendFuncCorde::new(surf1.clone(), c.clone());
        let corde2 = BlendFuncCorde::new(surf2.clone(), c.clone());
        Self {
            base: BlendFuncGenChamfInv::new(surf1, surf2, c),
            corde1,
            corde2,
        }
    }

    pub fn set(&mut self, dist1: f64, dist2: f64, choix: i32) {
        self.base.choix = choix;
        let (dis1, dis2) = match choix {
            1 | 2 => (-dist1, -dist2),
            3 | 4 => (dist1, -dist2),
            5 | 6 => (dist1, dist2),
            7 | 8 => (-dist1, dist2),
            _ => (-dist1, -dist2),
        };
        self.corde1.set_dist(dis1);
        self.corde2.set_dist(dis2);
    }

    pub fn get_section_size(&self) -> Result<f64> {
        Err(Error::NotImplemented("BlendFunc_Chamfer::GetSectionSize()"))
    }
}

impl FunctionSet for BlendFuncChamfInv {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let cs = self.base.csurf.as_ref().expect("csurf not set");
        let Ok(occt_geom::Curve2dD1 { p: p2d, d1: _v2d }) = cs.d1(x.value(1)) else {
            return false;
        };
        let _ = self.corde1.set_param(x.value(2));
        let _ = self.corde2.set_param(x.value(2));
        let mut x1 = Vector::new(1, 2);
        let mut x2 = Vector::new(1, 2);
        let mut f1 = Vector::new(1, 2);
        let mut f2 = Vector::new(1, 2);
        *x1.value_mut(1) = p2d.x();
        *x1.value_mut(2) = p2d.y();
        *x2.value_mut(1) = x.value(3);
        *x2.value_mut(2) = x.value(4);
        if self.base.first {
            self.corde1.value(&x1, &mut f1);
            self.corde2.value(&x2, &mut f2);
        } else {
            self.corde1.value(&x2, &mut f1);
            self.corde2.value(&x1, &mut f2);
        }
        *f.value_mut(1) = f1.value(1);
        *f.value_mut(2) = f1.value(2);
        *f.value_mut(3) = f2.value(1);
        *f.value_mut(4) = f2.value(2);
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncChamfInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let cs = self.base.csurf.as_ref().expect("csurf not set");
        let Ok(occt_geom::Curve2dD1 { p: p2d, d1: v2d }) = cs.d1(x.value(1)) else {
            return false;
        };
        let _ = self.corde1.set_param(x.value(2));
        let _ = self.corde2.set_param(x.value(2));
        let mut x1 = Vector::new(1, 2);
        let mut x2 = Vector::new(1, 2);
        let mut d1 = Matrix::new(1, 2, 1, 2);
        let mut d2 = Matrix::new(1, 2, 1, 2);
        *x1.value_mut(1) = p2d.x();
        *x1.value_mut(2) = p2d.y();
        *x2.value_mut(1) = x.value(3);
        *x2.value_mut(2) = x.value(4);

        let (ptgui, nplan, df1, df2, pts, d1u, d1v);
        if self.base.first {
            ptgui = *self.corde1.point_on_guide();
            nplan = *self.corde1.n_plan();
            self.corde2.derivatives(&x2, &mut d2);
            df1 = self.corde1.der_f_guide(&x1).unwrap();
            df2 = self.corde2.der_f_guide(&x2).unwrap();
            let r = self.base.surf1.d1(x1.value(1), x1.value(2)).unwrap();
            pts = r.p;
            d1u = r.d1u;
            d1v = r.d1v;
        } else {
            ptgui = *self.corde2.point_on_guide();
            nplan = *self.corde2.n_plan();
            self.corde1.derivatives(&x2, &mut d1);
            df1 = self.corde1.der_f_guide(&x2).unwrap();
            df2 = self.corde2.der_f_guide(&x1).unwrap();
            let r = self.base.surf2.d1(x1.value(1), x1.value(2)).unwrap();
            pts = r.p;
            d1u = r.d1u;
            d1v = r.d1v;
        }

        let temp = set_linear_form_2(v2d.x(), d1u, v2d.y(), d1v);
        if self.base.first {
            *d.value_mut(1, 1) = nplan.dot(&temp);
            *d.value_mut(2, 1) = 2.0 * Vec3::from_points(&ptgui, &pts).dot(&temp);
            *d.value_mut(3, 1) = 0.0;
            *d.value_mut(4, 1) = 0.0;
        } else {
            *d.value_mut(1, 1) = 0.0;
            *d.value_mut(2, 1) = 0.0;
            *d.value_mut(3, 1) = nplan.dot(&temp);
            *d.value_mut(4, 1) = 2.0 * Vec3::from_points(&ptgui, &pts).dot(&temp);
        }

        *d.value_mut(1, 2) = df1.x();
        *d.value_mut(2, 2) = df1.y();
        *d.value_mut(3, 2) = df2.x();
        *d.value_mut(4, 2) = df2.y();

        if self.base.first {
            for i in 1..3 {
                for j in 3..5 {
                    *d.value_mut(i, j) = 0.0;
                    *d.value_mut(i + 2, j) = d2.value(i, j - 2);
                }
            }
        } else {
            for i in 1..3 {
                for j in 3..5 {
                    *d.value_mut(i, j) = d1.value(i, j - 2);
                    *d.value_mut(i + 2, j) = 0.0;
                }
            }
        }
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.value(x, f);
        self.derivatives(x, d);
        true
    }
}

impl BlendFuncInv for BlendFuncChamfInv {
    fn set_curve(&mut self, on_first: bool, c_on_surf: Curve2dAdaptor) {
        self.base.set_curve(on_first, c_on_surf);
    }
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        self.base.get_tolerance(tolerance, tol);
    }
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        self.base.get_bounds(inf_bound, sup_bound);
    }
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let cs = self.base.csurf.as_ref().expect("csurf not set");
        let Ok(occt_geom::Curve2dD1 { p: p2d, d1: _v2d }) = cs.d1(sol.value(1)) else {
            return false;
        };
        let mut sol1 = Vector::new(1, 2);
        let mut sol2 = Vector::new(1, 2);
        *sol1.value_mut(1) = p2d.x();
        *sol1.value_mut(2) = p2d.y();
        *sol2.value_mut(1) = sol.value(3);
        *sol2.value_mut(2) = sol.value(4);
        if self.base.first {
            self.corde1.is_solution(&sol1, tol) && self.corde2.is_solution(&sol2, tol)
        } else {
            self.corde1.is_solution(&sol2, tol) && self.corde2.is_solution(&sol1, tol)
        }
    }
}
