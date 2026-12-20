// Copyright (c) 2015-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/`:
//! `BlendFunc_GenChamfer.{hxx,cxx}` and `BlendFunc_GenChamfInv.{hxx,cxx}`.

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::Shape as GeomAbsShape;
use occt_gp::{Dir, Lin, Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{Matrix, Vector};

use crate::blend::{BlendFunction, BlendPoint};
use crate::blend_func::next_shape;

/// Shared base state for `BlendFunc_GenChamfer` subclasses.
#[derive(Clone)]
pub struct BlendFuncGenChamfer {
    pub surf1: SurfaceAdaptor,
    pub surf2: SurfaceAdaptor,
    pub curv: CurveAdaptor,
    pub choix: i32,
    pub tol: f64,
    pub distmin: f64,
}

impl BlendFuncGenChamfer {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, curv: CurveAdaptor) -> Self {
        Self {
            surf1,
            surf2,
            curv,
            choix: 0,
            tol: 0.0,
            distmin: f64::MAX,
        }
    }

    pub fn nb_variables(&self) -> i32 {
        4
    }

    pub fn nb_equations(&self) -> i32 {
        4
    }

    pub fn set_bounds(&mut self, _first: f64, _last: f64) {}

    pub fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        *tolerance.value_mut(1) = self.surf1.u_resolution(tol).unwrap_or(0.0);
        *tolerance.value_mut(2) = self.surf1.v_resolution(tol).unwrap_or(0.0);
        *tolerance.value_mut(3) = self.surf2.u_resolution(tol).unwrap_or(0.0);
        *tolerance.value_mut(4) = self.surf2.v_resolution(tol).unwrap_or(0.0);
    }

    pub fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        *inf_bound.value_mut(1) = self.surf1.first_u_parameter();
        *inf_bound.value_mut(2) = self.surf1.first_v_parameter();
        *inf_bound.value_mut(3) = self.surf2.first_u_parameter();
        *inf_bound.value_mut(4) = self.surf2.first_v_parameter();
        *sup_bound.value_mut(1) = self.surf1.last_u_parameter();
        *sup_bound.value_mut(2) = self.surf1.last_v_parameter();
        *sup_bound.value_mut(3) = self.surf2.last_u_parameter();
        *sup_bound.value_mut(4) = self.surf2.last_v_parameter();

        for i in 1..=4 {
            let inf = inf_bound.value(i);
            let sup = sup_bound.value(i);
            if !occt_gp::precision::is_infinite(inf) && !occt_gp::precision::is_infinite(sup) {
                let range = sup - inf;
                *inf_bound.value_mut(i) = inf - range;
                *sup_bound.value_mut(i) = sup + range;
            }
        }
    }

    pub fn get_minimal_distance(&self) -> f64 {
        self.distmin
    }

    pub fn section_lin(&self, u1: f64, v1: f64, u2: f64, v2: f64) -> Option<(f64, f64, Lin)> {
        let pts1 = self.surf1.value(u1, v1).ok()?;
        let pts2 = self.surf2.value(u2, v2).ok()?;
        let dir = Dir::from_vec(Vec3::from_points(&pts1, &pts2)).ok()?;
        let c = Lin::from_pnt_dir(pts1, dir);
        let pfin = occt_gp::elclib::line_parameter(c.position(), &pts2);
        Some((0.0, pfin, c))
    }

    pub fn is_rational(&self) -> bool {
        false
    }

    pub fn get_minimal_weight(&self, weights: &mut [f64]) {
        weights.fill(1.0);
    }

    pub fn nb_intervals(&self, s: GeomAbsShape) -> i32 {
        self.curv.nb_intervals(next_shape(s)).unwrap_or(1)
    }

    pub fn intervals(&self, t: &mut [f64], s: GeomAbsShape) {
        if let Ok(iv) = self.curv.intervals(next_shape(s)) { let n = t.len().min(iv.len()); t[..n].copy_from_slice(&iv[..n]); }
    }

    pub fn get_shape(&self) -> (i32, i32, i32, i32) {
        (2, 2, 1, 2)
    }

    pub fn get_tolerance_uv(
        &self,
        bound_tol: f64,
        _surf_tol: f64,
        _angle_tol: f64,
        tol_3d: &mut Vector,
    ) {
        for i in tol_3d.lower()..=tol_3d.upper() {
            *tol_3d.value_mut(i) = bound_tol;
        }
    }

    pub fn knots(&self, t_knots: &mut [f64]) {
        t_knots[0] = 0.0;
        t_knots[1] = 1.0;
    }

    pub fn mults(&self, t_mults: &mut [i32]) {
        t_mults[0] = 2;
        t_mults[1] = 2;
    }

    pub fn resolution(&self, ic2d: i32, tol: f64) -> (f64, f64) {
        if ic2d == 1 {
            (self.surf1.u_resolution(tol).unwrap_or(0.0), self.surf1.v_resolution(tol).unwrap_or(0.0))
        } else {
            (self.surf2.u_resolution(tol).unwrap_or(0.0), self.surf2.v_resolution(tol).unwrap_or(0.0))
        }
    }
}

/// Shared implementation of `BlendFunc_GenChamfer::Section` (D1 and D0).
#[allow(clippy::too_many_arguments)]
pub(crate) fn gen_chamfer_section_d1<F: BlendFunction>(
    f: &mut F,
    tol: f64,
    p: &BlendPoint,
    poles: &mut [Pnt],
    dp_oles: &mut [Vec3],
    poles_2d: &mut [Pnt2d],
    dp_oles_2d: &mut [Vec2d],
    weights: &mut [f64],
    d_weights: &mut [f64],
) -> bool {
    let mut sol = Vector::new(1, 4);
    let mut valsol = Vector::new(1, 4);
    let mut gradsol = Matrix::new(1, 4, 1, 4);

    let prm = p.parameter();
    let upp = poles.len() - 1;
    let upp2d = poles_2d.len() - 1;

    let (u1, v1) = p.parameters_on_s1().unwrap_or((0.0, 0.0));
    let (u2, v2) = p.parameters_on_s2().unwrap_or((0.0, 0.0));
    *sol.value_mut(1) = u1;
    *sol.value_mut(2) = v1;
    *sol.value_mut(3) = u2;
    *sol.value_mut(4) = v2;

    f.set_param(prm);
    let _ = f.values(&sol, &mut valsol, &mut gradsol);
    let _ = f.is_solution(&sol, tol);

    let istgt = f.is_tangency_point();
    poles_2d[0] = Pnt2d::new(sol.value(1), sol.value(2));
    poles_2d[upp2d] = Pnt2d::new(sol.value(3), sol.value(4));
    if !istgt {
        let t1 = *f.tangent_2d_on_s1().unwrap();
        let t2 = *f.tangent_2d_on_s2().unwrap();
        dp_oles_2d[0] = Vec2d::new(t1.x(), t1.y());
        dp_oles_2d[upp2d] = Vec2d::new(t2.x(), t2.y());
    }
    poles[0] = *f.point_on_s1();
    poles[upp] = *f.point_on_s2();
    weights[0] = 1.0;
    weights[upp] = 1.0;
    if !istgt {
        dp_oles[0] = *f.tangent_on_s1().unwrap();
        dp_oles[upp] = *f.tangent_on_s2().unwrap();
        d_weights[0] = 0.0;
        d_weights[upp] = 0.0;
    }
    !istgt
}

pub(crate) fn gen_chamfer_section_d0<F: BlendFunction>(
    f: &mut F,
    p: &BlendPoint,
    poles: &mut [Pnt],
    poles_2d: &mut [Pnt2d],
    weights: &mut [f64],
) {
    let prm = p.parameter();
    let upp = poles.len() - 1;
    let upp2d = poles_2d.len() - 1;
    let mut x = Vector::new(1, 4);
    let mut fv = Vector::new(1, 4);
    let (u1, v1) = p.parameters_on_s1().unwrap_or((0.0, 0.0));
    let (u2, v2) = p.parameters_on_s2().unwrap_or((0.0, 0.0));
    *x.value_mut(1) = u1;
    *x.value_mut(2) = v1;
    *x.value_mut(3) = u2;
    *x.value_mut(4) = v2;
    poles_2d[0] = Pnt2d::new(u1, v1);
    poles_2d[upp2d] = Pnt2d::new(u2, v2);
    f.set_param(prm);
    let _ = f.value(&x, &mut fv);
    poles[0] = *f.point_on_s1();
    poles[upp] = *f.point_on_s2();
    weights[0] = 1.0;
    weights[upp] = 1.0;
}

/// Shared base state for `BlendFunc_GenChamfInv` subclasses.
#[derive(Clone)]
pub struct BlendFuncGenChamfInv {
    pub surf1: SurfaceAdaptor,
    pub surf2: SurfaceAdaptor,
    pub curv: CurveAdaptor,
    pub csurf: Option<Curve2dAdaptor>,
    pub choix: i32,
    pub first: bool,
}

impl BlendFuncGenChamfInv {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, curv: CurveAdaptor) -> Self {
        Self {
            surf1,
            surf2,
            curv,
            csurf: None,
            choix: 0,
            first: false,
        }
    }

    pub fn nb_variables(&self) -> i32 {
        4
    }

    pub fn nb_equations(&self) -> i32 {
        4
    }

    pub fn set_curve(&mut self, on_first: bool, c: Curve2dAdaptor) {
        self.first = on_first;
        self.csurf = Some(c);
    }

    pub fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        let cs = self.csurf.as_ref().expect("csurf not set");
        *tolerance.value_mut(1) = cs.resolution(tol);
        *tolerance.value_mut(2) = self.curv.resolution(tol).unwrap_or(0.0);
        if self.first {
            *tolerance.value_mut(3) = self.surf2.u_resolution(tol).unwrap_or(0.0);
            *tolerance.value_mut(4) = self.surf2.v_resolution(tol).unwrap_or(0.0);
        } else {
            *tolerance.value_mut(3) = self.surf1.u_resolution(tol).unwrap_or(0.0);
            *tolerance.value_mut(4) = self.surf1.v_resolution(tol).unwrap_or(0.0);
        }
    }

    pub fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        let cs = self.csurf.as_ref().expect("csurf not set");
        *inf_bound.value_mut(1) = cs.first_parameter();
        *inf_bound.value_mut(2) = self.curv.first_parameter();
        *sup_bound.value_mut(1) = cs.last_parameter();
        *sup_bound.value_mut(2) = self.curv.last_parameter();

        let s = if self.first { &self.surf2 } else { &self.surf1 };
        *inf_bound.value_mut(3) = s.first_u_parameter();
        *inf_bound.value_mut(4) = s.first_v_parameter();
        *sup_bound.value_mut(3) = s.last_u_parameter();
        *sup_bound.value_mut(4) = s.last_v_parameter();

        for i in 3..=4 {
            let inf = inf_bound.value(i);
            let sup = sup_bound.value(i);
            if !occt_gp::precision::is_infinite(inf) && !occt_gp::precision::is_infinite(sup) {
                let range = sup - inf;
                *inf_bound.value_mut(i) = inf - range;
                *sup_bound.value_mut(i) = sup + range;
            }
        }
    }
}
