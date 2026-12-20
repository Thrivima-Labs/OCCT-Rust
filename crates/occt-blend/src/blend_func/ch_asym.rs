// Copyright (c) 1998-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/`:
//! `BlendFunc_ChAsym.{hxx,cxx}` and `BlendFunc_ChAsymInv.{hxx,cxx}`.

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::Shape as GeomAbsShape;
use occt_gp::{Dir, Lin, Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Gauss, Matrix, Svd, Vector};

use crate::blend::{BlendAppFunction, BlendFuncInv, BlendFunction, BlendPoint};
use crate::blend_func::corde::set_linear_form_2;
use crate::blend_func::next_shape;
use crate::error::{Error, Result};

/// Port of `BlendFunc_ChAsym`.
#[derive(Clone)]
pub struct BlendFuncChAsym {
    surf1: SurfaceAdaptor,
    surf2: SurfaceAdaptor,
    curv: CurveAdaptor,
    tcurv: CurveAdaptor,
    param: f64,
    dist1: f64,
    angle: f64,
    tgang: f64,
    nplan: Vec3,
    pt1: Pnt,
    tg1: Vec3,
    pt2: Pnt,
    tg2: Vec3,
    tg12d: Vec2d,
    tg22d: Vec2d,
    tsurf1: Vec3,
    fx: Vector,
    dx: Matrix,
    istangent: bool,
    choix: i32,
    distmin: f64,
}

impl BlendFuncChAsym {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        let tcurv = c.clone();
        Self {
            surf1,
            surf2,
            curv: c,
            tcurv,
            param: 0.0,
            dist1: f64::MAX,
            angle: f64::MAX,
            tgang: f64::MAX,
            nplan: Vec3::default(),
            pt1: Pnt::default(),
            tg1: Vec3::default(),
            pt2: Pnt::default(),
            tg2: Vec3::default(),
            tg12d: Vec2d::new(0.0, 0.0),
            tg22d: Vec2d::new(0.0, 0.0),
            tsurf1: Vec3::default(),
            fx: Vector::new(1, 4),
            dx: Matrix::new(1, 4, 1, 4),
            istangent: true,
            choix: 0,
            distmin: f64::MAX,
        }
    }

    pub fn set(&mut self, dist1: f64, angle: f64, choix: i32) {
        self.dist1 = dist1.abs();
        self.angle = angle;
        self.tgang = angle.tan();
        self.choix = choix;
    }

    pub fn section_lin(&self, u1: f64, v1: f64, u2: f64, v2: f64) -> Option<(f64, f64, Lin)> {
        let pt1 = self.surf1.value(u1, v1).ok()?;
        let pt2 = self.surf2.value(u2, v2).ok()?;
        let dir = Dir::from_vec(Vec3::from_points(&pt1, &pt2)).ok()?;
        let c = Lin::from_pnt_dir(pt1, dir);
        let pfin = occt_gp::elclib::line_parameter(c.position(), &pt2);
        Some((0.0, pfin, c))
    }

    fn compute_values(&mut self, x: &Vector, deg_f: i32, deg_l: i32) -> bool {
        if deg_f > deg_l {
            return false;
        }
        let occt_geom::CurveD1 { p: ptgui, d1: d1gui } = self.tcurv.d1(self.param).unwrap();
        self.nplan = d1gui.normalized().unwrap();
        let mut np = self.nplan;
        if self.choix % 2 != 0 {
            np.reverse();
        }

        let (d1u1, d1v1, d2u1, d2v1, d2uv1, d1u2, d1v2);
        if deg_f == 0 && deg_l == 0 {
            let r1 = self.surf1.d1(x.value(1), x.value(2)).unwrap();
            self.pt1 = r1.p;
            d1u1 = r1.d1u;
            d1v1 = r1.d1v;
            d2u1 = Vec3::default();
            d2v1 = Vec3::default();
            d2uv1 = Vec3::default();
            self.pt2 = self.surf2.value(x.value(3), x.value(4)).unwrap();
            d1u2 = Vec3::default();
            d1v2 = Vec3::default();
        } else {
            let r1 = self.surf1.d2(x.value(1), x.value(2)).unwrap();
            self.pt1 = r1.p;
            d1u1 = r1.d1u;
            d1v1 = r1.d1v;
            d2u1 = r1.d2u;
            d2v1 = r1.d2v;
            d2uv1 = r1.d2uv;
            let r2 = self.surf2.d1(x.value(3), x.value(4)).unwrap();
            self.pt2 = r2.p;
            d1u2 = r2.d1u;
            d1v2 = r2.d1v;
        }

        let nsurf1 = d1u1.crossed(&d1v1);
        self.tsurf1 = nsurf1.crossed(&np);
        let nps1 = Vec3::from_points(&ptgui, &self.pt1);
        let s1s2 = Vec3::from_points(&self.pt1, &self.pt2);
        let p_sca_inv = 1.0 / self.tsurf1.dot(&s1s2);
        let f4 = np.dot(&self.tsurf1.crossed(&s1s2)) * p_sca_inv;

        if deg_f == 0 {
            let dist = ptgui.xyz().dot(np.xyz());
            *self.fx.value_mut(1) = self.pt1.xyz().dot(np.xyz()) - dist;
            *self.fx.value_mut(2) = self.pt2.xyz().dot(np.xyz()) - dist;
            *self.fx.value_mut(3) = self.dist1 * self.dist1 - nps1.square_magnitude();
            *self.fx.value_mut(4) = self.tgang - f4;
        }

        if deg_l == 1 {
            let d1utsurf1 = d2u1
                .crossed(&d1v1)
                .added(&d1u1.crossed(&d2uv1))
                .crossed(&np);
            let d1vtsurf1 = d2uv1
                .crossed(&d1v1)
                .added(&d1u1.crossed(&d2v1))
                .crossed(&np);

            *self.dx.value_mut(1, 1) = np.dot(&d1u1);
            *self.dx.value_mut(1, 2) = np.dot(&d1v1);
            *self.dx.value_mut(1, 3) = 0.0;
            *self.dx.value_mut(1, 4) = 0.0;

            *self.dx.value_mut(2, 1) = 0.0;
            *self.dx.value_mut(2, 2) = 0.0;
            *self.dx.value_mut(2, 3) = np.dot(&d1u2);
            *self.dx.value_mut(2, 4) = np.dot(&d1v2);

            let temp_vec = nps1.multiplied(-2.0);
            *self.dx.value_mut(3, 1) = d1u1.dot(&temp_vec);
            *self.dx.value_mut(3, 2) = d1v1.dot(&temp_vec);
            *self.dx.value_mut(3, 3) = 0.0;
            *self.dx.value_mut(3, 4) = 0.0;

            let mut temp = f4 * (d1utsurf1.dot(&s1s2) - self.tsurf1.dot(&d1u1));
            temp += np.dot(&self.tsurf1.crossed(&d1u1).subtracted(&d1utsurf1.crossed(&s1s2)));
            *self.dx.value_mut(4, 1) = temp * p_sca_inv;

            let mut temp = f4 * (d1vtsurf1.dot(&s1s2) - self.tsurf1.dot(&d1v1));
            temp += np.dot(&self.tsurf1.crossed(&d1v1).subtracted(&d1vtsurf1.crossed(&s1s2)));
            *self.dx.value_mut(4, 2) = temp * p_sca_inv;

            let temp = f4 * self.tsurf1.dot(&d1u2) - np.dot(&self.tsurf1.crossed(&d1u2));
            *self.dx.value_mut(4, 3) = temp * p_sca_inv;

            let temp = f4 * self.tsurf1.dot(&d1v2) - np.dot(&self.tsurf1.crossed(&d1v2));
            *self.dx.value_mut(4, 4) = temp * p_sca_inv;
        }
        true
    }
}

impl FunctionSet for BlendFuncChAsym {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let ok = self.compute_values(x, 0, 0);
        *f = self.fx.clone();
        ok
    }
}

impl FunctionSetWithDerivatives for BlendFuncChAsym {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let ok = self.compute_values(x, 1, 1);
        *d = self.dx.clone();
        ok
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let ok = self.compute_values(x, 0, 1);
        *f = self.fx.clone();
        *d = self.dx.clone();
        ok
    }
}

impl BlendAppFunction for BlendFuncChAsym {
    fn set_param(&mut self, param: f64) {
        self.param = param;
    }
    fn set_bounds(&mut self, first: f64, last: f64) {
        if let Ok(t) = self.curv.trim(first, last, 1.0e-12) {
            self.tcurv = t;
        }
    }
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        *tolerance.value_mut(1) = self.surf1.u_resolution(tol).unwrap_or(0.0);
        *tolerance.value_mut(2) = self.surf1.v_resolution(tol).unwrap_or(0.0);
        *tolerance.value_mut(3) = self.surf2.u_resolution(tol).unwrap_or(0.0);
        *tolerance.value_mut(4) = self.surf2.v_resolution(tol).unwrap_or(0.0);
    }
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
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
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let mut valsol = Vector::new(1, 4);
        let mut secmember = Vector::new(1, 4);
        let mut gradsol = Matrix::new(1, 4, 1, 4);

        let occt_geom::CurveD2 { p: ptgui, d1: d1gui, d2: d2gui } = self.tcurv.d2(self.param).unwrap();
        let mut normg = d1gui.magnitude();
        let mut np = d1gui.normalized().unwrap();
        let mut dnp = d2gui.subtracted(&np.multiplied(np.dot(&d2gui))).divided(normg);
        if self.choix % 2 != 0 {
            np.reverse();
            dnp.reverse();
            normg = -normg;
        }
        let occt_geom::SurfD1 { p: pt1, d1u: d1u1, d1v: d1v1 } = self.surf1.d1(sol.value(1), sol.value(2)).unwrap();
        self.pt1 = pt1;
        let nsurf1 = d1u1.crossed(&d1v1);
        self.tsurf1 = nsurf1.crossed(&np);
        let dwtsurf1 = nsurf1.crossed(&dnp);

        let occt_geom::SurfD1 { p: pt2, d1u: d1u2, d1v: d1v2 } = self.surf2.d1(sol.value(3), sol.value(4)).unwrap();
        self.pt2 = pt2;

        let pguis1 = Vec3::from_points(&ptgui, &self.pt1);
        let pguis2 = Vec3::from_points(&ptgui, &self.pt2);
        let s1s2 = Vec3::from_points(&self.pt1, &self.pt2);
        let p_sca_inv = 1.0 / self.tsurf1.dot(&s1s2);
        let maxpiv = 1.0e-9;
        let nordu1 = d1u1.magnitude();
        let nordv1 = d1v1.magnitude();
        let temp = 2.0 * (nordu1 + nordv1) * s1s2.magnitude() + 2.0 * nordu1 * nordv1;

        self.values(sol, &mut valsol, &mut gradsol);

        if valsol.value(1).abs() < tol
            && valsol.value(2).abs() < tol
            && valsol.value(3).abs() < 2.0 * self.dist1 * tol
            && valsol.value(4).abs() < tol * (1.0 + self.tgang) * p_sca_inv.abs() * temp
        {
            *secmember.value_mut(1) = normg - dnp.dot(&pguis1);
            *secmember.value_mut(2) = normg - dnp.dot(&pguis2);
            *secmember.value_mut(3) = -2.0 * d1gui.dot(&pguis1);

            let cross_vec = self.tsurf1.crossed(&s1s2);
            let f4 = np.dot(&cross_vec) * p_sca_inv;
            let mut t = dnp.dot(&cross_vec) + np.dot(&dwtsurf1.crossed(&s1s2));
            t -= f4 * dwtsurf1.dot(&s1s2);
            *secmember.value_mut(4) = p_sca_inv * t;

            self.istangent = true;
            if let Ok(resol) = Gauss::new(&gradsol, maxpiv) {
                if resol.is_done() {
                    let mut ans = Vector::new(1, secmember.length());
                    if resol.solve(&secmember, &mut ans).is_ok() {
                        secmember = ans;
                        self.istangent = false;
                    }
                }
            }
            if self.istangent {
                let mut sing_rs = Svd::new(&gradsol);
                if sing_rs.is_done() {
                        let dedt = secmember.clone();
                        let mut ans = Vector::new(1, dedt.length());
                        if sing_rs.solve(&dedt, &mut ans, 1.0e-6).is_ok() {
                            secmember = ans;
                            self.istangent = false;
                        }
                }
            }

            if !self.istangent {
                self.tg1 = set_linear_form_2(secmember.value(1), d1u1, secmember.value(2), d1v1);
                self.tg2 = set_linear_form_2(secmember.value(3), d1u2, secmember.value(4), d1v2);
                self.tg12d = Vec2d::new(secmember.value(1), secmember.value(2));
                self.tg22d = Vec2d::new(secmember.value(3), secmember.value(4));
            }
            self.distmin = self.distmin.min(self.pt1.distance(&self.pt2));
            return true;
        }
        self.istangent = true;
        false
    }
    fn get_minimal_distance(&self) -> Result<f64> {
        Ok(self.distmin)
    }
    fn pnt1(&self) -> &Pnt {
        &self.pt1
    }
    fn pnt2(&self) -> &Pnt {
        &self.pt2
    }
    fn is_rational(&self) -> bool {
        false
    }
    fn get_section_size(&self) -> f64 {
        panic!("NotImplemented: BlendFunc_ChAsym::GetSectionSize()")
    }
    fn get_minimal_weight(&self, weights: &mut [f64]) {
        weights.fill(1.0);
    }
    fn nb_intervals(&self, s: GeomAbsShape) -> i32 {
        self.curv.nb_intervals(next_shape(s)).unwrap_or(1)
    }
    fn intervals(&self, t: &mut [f64], s: GeomAbsShape) {
        if let Ok(iv) = self.curv.intervals(next_shape(s)) { let n = t.len().min(iv.len()); t[..n].copy_from_slice(&iv[..n]); }
    }
    fn get_shape(&self) -> (i32, i32, i32, i32) {
        (2, 2, 1, 2)
    }
    fn get_tolerance_uv(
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
    fn knots(&self, t_knots: &mut [f64]) {
        t_knots[0] = 0.0;
        t_knots[1] = 1.0;
    }
    fn mults(&self, t_mults: &mut [i32]) {
        t_mults[0] = 2;
        t_mults[1] = 2;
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
        let mut sol = Vector::new(1, 4);
        let mut valsol = Vector::new(1, 4);
        let mut secmember = Vector::new(1, 4);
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
        self.set_param(prm);

        poles_2d[0] = Pnt2d::new(u1, v1);
        poles_2d[upp2d] = Pnt2d::new(u2, v2);
        poles[0] = self.pt1;
        poles[upp] = self.pt2;
        weights[0] = 1.0;
        weights[upp] = 1.0;

        let occt_geom::CurveD2 { p: ptgui, d1: d1gui, d2: d2gui } = self.tcurv.d2(self.param).unwrap();
        let mut normg = d1gui.magnitude();
        let mut np = d1gui.normalized().unwrap();
        let mut dnp = d2gui.subtracted(&np.multiplied(np.dot(&d2gui))).divided(normg);
        if self.choix % 2 != 0 {
            np.reverse();
            dnp.reverse();
            normg = -normg;
        }
        let occt_geom::SurfD1 { p: pt1, d1u: d1u1, d1v: d1v1 } = self.surf1.d1(u1, v1).unwrap();
        self.pt1 = pt1;
        let nsurf1 = d1u1.crossed(&d1v1);
        self.tsurf1 = nsurf1.crossed(&np);
        let dwtsurf1 = nsurf1.crossed(&dnp);
        let occt_geom::SurfD1 { p: pt2, d1u: d1u2, d1v: d1v2 } = self.surf2.d1(u2, v2).unwrap();
        self.pt2 = pt2;

        let pguis1 = Vec3::from_points(&ptgui, &self.pt1);
        let pguis2 = Vec3::from_points(&ptgui, &self.pt2);
        let s1s2 = Vec3::from_points(&self.pt1, &self.pt2);
        let p_sca_inv = 1.0 / self.tsurf1.dot(&s1s2);
        let maxpiv = 1.0e-9;

        self.values(&sol, &mut valsol, &mut gradsol);

        *secmember.value_mut(1) = normg - dnp.dot(&pguis1);
        *secmember.value_mut(2) = normg - dnp.dot(&pguis2);
        *secmember.value_mut(3) = -2.0 * d1gui.dot(&pguis1);
        let cross_vec = self.tsurf1.crossed(&s1s2);
        let f4 = np.dot(&cross_vec) * p_sca_inv;
        let mut t = dnp.dot(&cross_vec) + np.dot(&dwtsurf1.crossed(&s1s2));
        t -= f4 * dwtsurf1.dot(&s1s2);
        *secmember.value_mut(4) = p_sca_inv * t;

        self.istangent = true;
        if let Ok(resol) = Gauss::new(&gradsol, maxpiv) {
            if resol.is_done() {
                let mut ans = Vector::new(1, secmember.length());
                    if resol.solve(&secmember, &mut ans).is_ok() {
                    secmember = ans;
                    self.istangent = false;
                }
            }
        }
        if self.istangent {
            let mut sing_rs = Svd::new(&gradsol);
                if sing_rs.is_done() {
                    let dedt = secmember.clone();
                    let mut ans = Vector::new(1, dedt.length());
                        if sing_rs.solve(&dedt, &mut ans, 1.0e-6).is_ok() {
                        secmember = ans;
                        self.istangent = false;
                    }
            }
        }
        if !self.istangent {
            self.tg1 = set_linear_form_2(secmember.value(1), d1u1, secmember.value(2), d1v1);
            self.tg2 = set_linear_form_2(secmember.value(3), d1u2, secmember.value(4), d1v2);
            self.tg12d = Vec2d::new(secmember.value(1), secmember.value(2));
            self.tg22d = Vec2d::new(secmember.value(3), secmember.value(4));
        }
        self.distmin = self.distmin.min(self.pt1.distance(&self.pt2));

        if !self.istangent {
            dp_oles_2d[0] = self.tg12d;
            dp_oles_2d[upp2d] = self.tg22d;
            dp_oles[0] = self.tg1;
            dp_oles[upp] = self.tg2;
            d_weights[0] = 0.0;
            d_weights[upp] = 0.0;
        }
        !self.istangent
    }
    fn section_d0(
        &mut self,
        p: &BlendPoint,
        poles: &mut [Pnt],
        poles_2d: &mut [Pnt2d],
        weights: &mut [f64],
    ) {
        let upp = poles.len() - 1;
        let upp2d = poles_2d.len() - 1;
        let (u1, v1) = p.parameters_on_s1().unwrap_or((0.0, 0.0));
        let (u2, v2) = p.parameters_on_s2().unwrap_or((0.0, 0.0));
        let prm = p.parameter();
        let mut x = Vector::new(1, 4);
        let mut fv = Vector::new(1, 4);
        *x.value_mut(1) = u1;
        *x.value_mut(2) = v1;
        *x.value_mut(3) = u2;
        *x.value_mut(4) = v2;
        poles_2d[0] = Pnt2d::new(u1, v1);
        poles_2d[upp2d] = Pnt2d::new(u2, v2);
        self.set_param(prm);
        self.value(&x, &mut fv);
        poles[0] = self.pt1;
        poles[upp] = self.pt2;
        weights[0] = 1.0;
        weights[upp] = 1.0;
    }
    fn resolution(&self, ic2d: i32, tol: f64) -> (f64, f64) {
        if ic2d == 1 {
            (self.surf1.u_resolution(tol).unwrap_or(0.0), self.surf1.v_resolution(tol).unwrap_or(0.0))
        } else {
            (self.surf2.u_resolution(tol).unwrap_or(0.0), self.surf2.v_resolution(tol).unwrap_or(0.0))
        }
    }
}

impl BlendFunction for BlendFuncChAsym {
    fn point_on_s1(&self) -> &Pnt {
        &self.pt1
    }
    fn point_on_s2(&self) -> &Pnt {
        &self.pt2
    }
    fn is_tangency_point(&self) -> bool {
        self.istangent
    }
    fn tangent_on_s1(&self) -> Result<&Vec3> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_ChAsym::TangentOnS1"));
        }
        Ok(&self.tg1)
    }
    fn tangent_2d_on_s1(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_ChAsym::Tangent2dOnS1"));
        }
        Ok(&self.tg12d)
    }
    fn tangent_on_s2(&self) -> Result<&Vec3> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_ChAsym::TangentOnS2"));
        }
        Ok(&self.tg2)
    }
    fn tangent_2d_on_s2(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_ChAsym::Tangent2dOnS2"));
        }
        Ok(&self.tg22d)
    }
    fn twist_on_s1(&self) -> bool {
        self.tg1.dot(&self.nplan) < 0.0
    }
    fn twist_on_s2(&self) -> bool {
        self.tg2.dot(&self.nplan) < 0.0
    }
    fn tangent(&self, u1: f64, v1: f64, u2: f64, v2: f64) -> (Vec3, Vec3, Vec3, Vec3) {
        let occt_geom::CurveD1 { p: _, d1: d1gui } = self.tcurv.d1(self.param).unwrap();
        let np = d1gui.normalized().unwrap();
        let occt_geom::SurfD1 { p: _, d1u: d1u1, d1v: d1v1 } = self.surf1.d1(u1, v1).unwrap();
        let nm_f = d1u1.crossed(&d1v1);
        let occt_geom::SurfD1 { p: _, d1u: d1u2, d1v: d1v2 } = self.surf2.d1(u2, v2).unwrap();
        let nm_l = d1u2.crossed(&d1v2);
        let mut tg_f = np.crossed(&nm_f).normalized().unwrap();
        let mut tg_l = np.crossed(&nm_l).normalized().unwrap();
        let c = self.choix;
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

/// Port of `BlendFunc_ChAsymInv`.
#[derive(Clone)]
pub struct BlendFuncChAsymInv {
    surf1: SurfaceAdaptor,
    surf2: SurfaceAdaptor,
    dist1: f64,
    angle: f64,
    tgang: f64,
    curv: CurveAdaptor,
    csurf: Option<Curve2dAdaptor>,
    choix: i32,
    first: bool,
    fx: Vector,
    dx: Matrix,
}

impl BlendFuncChAsymInv {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        Self {
            surf1,
            surf2,
            dist1: f64::MAX,
            angle: f64::MAX,
            tgang: f64::MAX,
            curv: c,
            csurf: None,
            choix: 0,
            first: false,
            fx: Vector::new(1, 4),
            dx: Matrix::new(1, 4, 1, 4),
        }
    }

    pub fn set(&mut self, dist1: f64, angle: f64, choix: i32) {
        self.dist1 = dist1.abs();
        self.angle = angle;
        self.tgang = angle.tan();
        self.choix = choix;
    }

    fn compute_values(&mut self, x: &Vector, deg_f: i32, deg_l: i32) -> bool {
        if deg_f > deg_l {
            return false;
        }
        let cs = self.csurf.as_ref().expect("csurf not set");
        let (ptgui, d1gui, nplan, dnplan, normg, pts1, pts2, d1u1, d1v1, d2u1, d2v1, d2uv1, d1u2, d1v2, v2d);

        if deg_f == 0 && deg_l == 0 {
            let occt_geom::CurveD1 { p: pg, d1 } = self.curv.d1(x.value(2)).unwrap();
            ptgui = pg;
            d1gui = d1;
            let mut np = d1gui.normalized().unwrap();
            if self.choix % 2 != 0 {
                np.reverse();
            }
            nplan = np;
            dnplan = Vec3::default();
            normg = 0.0;
            let pt2d = cs.value(x.value(1)).unwrap();
            v2d = Vec2d::new(0.0, 0.0);
            if self.first {
                let r1 = self.surf1.d1(pt2d.x(), pt2d.y()).unwrap();
                pts1 = r1.p;
                d1u1 = r1.d1u;
                d1v1 = r1.d1v;
                pts2 = self.surf2.value(x.value(3), x.value(4)).unwrap();
                d1u2 = Vec3::default();
                d1v2 = Vec3::default();
            } else {
                let r1 = self.surf1.d1(x.value(3), x.value(4)).unwrap();
                pts1 = r1.p;
                d1u1 = r1.d1u;
                d1v1 = r1.d1v;
                pts2 = self.surf2.value(pt2d.x(), pt2d.y()).unwrap();
                d1u2 = Vec3::default();
                d1v2 = Vec3::default();
            }
            d2u1 = Vec3::default();
            d2v1 = Vec3::default();
            d2uv1 = Vec3::default();
        } else {
            let occt_geom::CurveD2 { p: pg, d1, d2 } = self.curv.d2(x.value(2)).unwrap();
            ptgui = pg;
            d1gui = d1;
            let mut np = d1gui.normalized().unwrap();
            let mut ng = d1gui.magnitude();
            let mut dnp = d2.subtracted(&np.multiplied(np.dot(&d2))).divided(ng);
            if self.choix % 2 != 0 {
                np.reverse();
                dnp.reverse();
                ng = -ng;
            }
            nplan = np;
            dnplan = dnp;
            normg = ng;
            let occt_geom::Curve2dD1 { p: pt2d, d1: v } = cs.d1(x.value(1)).unwrap();
            v2d = v;
            if self.first {
                let r1 = self.surf1.d2(pt2d.x(), pt2d.y()).unwrap();
                pts1 = r1.p;
                d1u1 = r1.d1u;
                d1v1 = r1.d1v;
                d2u1 = r1.d2u;
                d2v1 = r1.d2v;
                d2uv1 = r1.d2uv;
                let r2 = self.surf2.d1(x.value(3), x.value(4)).unwrap();
                pts2 = r2.p;
                d1u2 = r2.d1u;
                d1v2 = r2.d1v;
            } else {
                let r1 = self.surf1.d2(x.value(3), x.value(4)).unwrap();
                pts1 = r1.p;
                d1u1 = r1.d1u;
                d1v1 = r1.d1v;
                d2u1 = r1.d2u;
                d2v1 = r1.d2v;
                d2uv1 = r1.d2uv;
                let r2 = self.surf2.d1(pt2d.x(), pt2d.y()).unwrap();
                pts2 = r2.p;
                d1u2 = r2.d1u;
                d1v2 = r2.d1v;
            }
        }

        let nps1 = Vec3::from_points(&ptgui, &pts1);
        let s1s2 = Vec3::from_points(&pts1, &pts2);
        let nsurf1 = d1u1.crossed(&d1v1);
        let tsurf1 = nsurf1.crossed(&nplan);
        let p_sca_inv = 1.0 / s1s2.dot(&tsurf1);
        let f4 = nplan.dot(&tsurf1.crossed(&s1s2)) * p_sca_inv;

        if deg_f == 0 {
            let dist = ptgui.xyz().dot(nplan.xyz());
            *self.fx.value_mut(1) = pts1.xyz().dot(nplan.xyz()) - dist;
            *self.fx.value_mut(2) = pts2.xyz().dot(nplan.xyz()) - dist;
            *self.fx.value_mut(3) = self.dist1 * self.dist1 - nps1.square_magnitude();
            *self.fx.value_mut(4) = self.tgang - f4;
        }

        if deg_l == 1 {
            let nps2 = Vec3::from_points(&ptgui, &pts2);
            let dwtsurf1 = nsurf1.crossed(&dnplan);
            if self.first {
                let dw1pts1 = set_linear_form_2(v2d.x(), d1u1, v2d.y(), d1v1);
                let dw1du1 = set_linear_form_2(v2d.x(), d2u1, v2d.y(), d2uv1);
                let dw1dv1 = set_linear_form_2(v2d.x(), d2uv1, v2d.y(), d2v1);
                let dw1csurf = dw1du1
                    .crossed(&d1v1)
                    .added(&d1u1.crossed(&dw1dv1))
                    .crossed(&nplan);

                *self.dx.value_mut(1, 1) = nplan.dot(&dw1pts1);
                *self.dx.value_mut(1, 2) = dnplan.dot(&nps1) - normg;
                *self.dx.value_mut(1, 3) = 0.0;
                *self.dx.value_mut(1, 4) = 0.0;

                *self.dx.value_mut(2, 1) = 0.0;
                *self.dx.value_mut(2, 2) = dnplan.dot(&nps2) - normg;
                *self.dx.value_mut(2, 3) = nplan.dot(&d1u2);
                *self.dx.value_mut(2, 4) = nplan.dot(&d1v2);

                let temp_vec = nps1.multiplied(2.0);
                *self.dx.value_mut(3, 1) = -dw1pts1.dot(&temp_vec);
                *self.dx.value_mut(3, 2) = d1gui.dot(&temp_vec);
                *self.dx.value_mut(3, 3) = 0.0;
                *self.dx.value_mut(3, 4) = 0.0;

                let mut temp = f4 * (dw1csurf.dot(&s1s2) - tsurf1.dot(&dw1pts1));
                temp += nplan.dot(&tsurf1.crossed(&dw1pts1).subtracted(&dw1csurf.crossed(&s1s2)));
                *self.dx.value_mut(4, 1) = p_sca_inv * temp;

                // Faithful OCCT quirk (BlendFunc_ChAsymInv.cxx:292): uses tempVec (2*nps1) instead of tsurf1.Crossed(s1s2).
                let mut temp = f4 * dwtsurf1.dot(&s1s2);
                temp -= dnplan.dot(&temp_vec) + nplan.dot(&dwtsurf1.crossed(&s1s2));
                *self.dx.value_mut(4, 2) = p_sca_inv * temp;

                let temp = f4 * tsurf1.dot(&d1u2) - nplan.dot(&tsurf1.crossed(&d1u2));
                *self.dx.value_mut(4, 3) = p_sca_inv * temp;
                let temp = f4 * tsurf1.dot(&d1v2) - nplan.dot(&tsurf1.crossed(&d1v2));
                *self.dx.value_mut(4, 4) = p_sca_inv * temp;
            } else {
                let d1utsurf1 = d2u1
                    .crossed(&d1v1)
                    .added(&d1u1.crossed(&d2uv1))
                    .crossed(&nplan);
                let d1vtsurf1 = d2uv1
                    .crossed(&d1v1)
                    .added(&d1u1.crossed(&d2v1))
                    .crossed(&nplan);
                let dw2pts2 = set_linear_form_2(v2d.x(), d1u2, v2d.y(), d1v2);

                *self.dx.value_mut(1, 1) = 0.0;
                *self.dx.value_mut(1, 2) = dnplan.dot(&nps1) - normg;
                *self.dx.value_mut(1, 3) = nplan.dot(&d1u1);
                *self.dx.value_mut(1, 4) = nplan.dot(&d1v1);

                *self.dx.value_mut(2, 1) = nplan.dot(&dw2pts2);
                *self.dx.value_mut(2, 2) = dnplan.dot(&nps2) - normg;
                *self.dx.value_mut(2, 3) = 0.0;
                *self.dx.value_mut(2, 4) = 0.0;

                let mut temp_vec = nps1.multiplied(2.0);
                *self.dx.value_mut(3, 1) = 0.0;
                *self.dx.value_mut(3, 2) = d1gui.dot(&temp_vec);
                temp_vec.reverse();
                *self.dx.value_mut(3, 3) = d1u1.dot(&temp_vec);
                *self.dx.value_mut(3, 4) = d1v1.dot(&temp_vec);

                let temp = f4 * tsurf1.dot(&dw2pts2) - nplan.dot(&tsurf1.crossed(&dw2pts2));
                *self.dx.value_mut(4, 1) = p_sca_inv * temp;

                // Faithful OCCT quirk (BlendFunc_ChAsymInv.cxx:328): uses tempVec (-2*nps1) instead of tsurf1.Crossed(s1s2).
                let mut temp = f4 * dwtsurf1.dot(&s1s2);
                temp -= dnplan.dot(&temp_vec) + nplan.dot(&dwtsurf1.crossed(&s1s2));
                *self.dx.value_mut(4, 2) = p_sca_inv * temp;

                let mut temp = f4 * (d1utsurf1.dot(&s1s2) - tsurf1.dot(&d1u1));
                temp += nplan.dot(&tsurf1.crossed(&d1u1).subtracted(&d1utsurf1.crossed(&s1s2)));
                *self.dx.value_mut(4, 3) = p_sca_inv * temp;

                let mut temp = f4 * (d1vtsurf1.dot(&s1s2) - tsurf1.dot(&d1v1));
                temp += nplan.dot(&tsurf1.crossed(&d1v1).subtracted(&d1vtsurf1.crossed(&s1s2)));
                *self.dx.value_mut(4, 4) = p_sca_inv * temp;
            }
        }
        true
    }
}

impl FunctionSet for BlendFuncChAsymInv {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let ok = self.compute_values(x, 0, 0);
        *f = self.fx.clone();
        ok
    }
}

impl FunctionSetWithDerivatives for BlendFuncChAsymInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let ok = self.compute_values(x, 1, 1);
        *d = self.dx.clone();
        ok
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let ok = self.compute_values(x, 0, 1);
        *f = self.fx.clone();
        *d = self.dx.clone();
        ok
    }
}

impl BlendFuncInv for BlendFuncChAsymInv {
    fn set_curve(&mut self, on_first: bool, c_on_surf: Curve2dAdaptor) {
        self.first = on_first;
        self.csurf = Some(c_on_surf);
    }
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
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
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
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
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let cs = self.csurf.as_ref().expect("csurf not set");
        let mut valsol = Vector::new(1, 4);
        let occt_geom::CurveD1 { p: _ptgui, d1: d1gui } = self.curv.d1(sol.value(2)).unwrap();
        let nplan = d1gui.normalized().unwrap();
        let pt2d = cs.value(sol.value(1)).unwrap();
        let (pts1, d1u1, d1v1, pts2) = if self.first {
            let r1 = self.surf1.d1(pt2d.x(), pt2d.y()).unwrap();
            let p2 = self.surf2.value(sol.value(3), sol.value(4)).unwrap();
            (r1.p, r1.d1u, r1.d1v, p2)
        } else {
            let r1 = self.surf1.d1(sol.value(3), sol.value(4)).unwrap();
            let p2 = self.surf2.value(pt2d.x(), pt2d.y()).unwrap();
            (r1.p, r1.d1u, r1.d1v, p2)
        };
        let nsurf1 = d1u1.crossed(&d1v1);
        let tsurf1 = nsurf1.crossed(&nplan);
        let s1s2 = Vec3::from_points(&pts1, &pts2);
        let p_sca_inv = 1.0 / tsurf1.dot(&s1s2);
        let nordu1 = d1u1.magnitude();
        let nordv1 = d1v1.magnitude();
        let temp = 2.0 * (nordu1 + nordv1) * s1s2.magnitude() + 2.0 * nordu1 * nordv1;
        self.value(sol, &mut valsol);
        valsol.value(1).abs() < tol
            && valsol.value(2).abs() < tol
            && valsol.value(3).abs() < 2.0 * self.dist1 * tol
            && valsol.value(4).abs() < tol * (1.0 + self.tgang) * p_sca_inv.abs() * temp
    }
}
