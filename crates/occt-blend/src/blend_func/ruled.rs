// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/`:
//! `BlendFunc_Ruled.{hxx,cxx}` and `BlendFunc_RuledInv.{hxx,cxx}`.

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::Shape as GeomAbsShape;
use occt_gp::{Ax1, Dir, Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Gauss, Matrix, Vector};

use crate::blend::{BlendAppFunction, BlendFuncInv, BlendFunction, BlendPoint};
use crate::blend_func::corde::set_linear_form_2;
use crate::blend_func::next_shape;
use crate::error::{Error, Result};

/// Port of `BlendFunc_Ruled`.
#[derive(Clone)]
pub struct BlendFuncRuled {
    surf1: SurfaceAdaptor,
    surf2: SurfaceAdaptor,
    curv: CurveAdaptor,
    pts1: Pnt,
    pts2: Pnt,
    istangent: bool,
    tg1: Vec3,
    tg12d: Vec2d,
    tg2: Vec3,
    tg22d: Vec2d,
    ptgui: Pnt,
    d1gui: Vec3,
    d2gui: Vec3,
    nplan: Vec3,
    normtg: f64,
    the_d: f64,
    distmin: f64,
}

impl BlendFuncRuled {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        Self {
            surf1,
            surf2,
            curv: c,
            pts1: Pnt::default(),
            pts2: Pnt::default(),
            istangent: true,
            tg1: Vec3::default(),
            tg12d: Vec2d::new(0.0, 0.0),
            tg2: Vec3::default(),
            tg22d: Vec2d::new(0.0, 0.0),
            ptgui: Pnt::default(),
            d1gui: Vec3::default(),
            d2gui: Vec3::default(),
            nplan: Vec3::default(),
            normtg: 0.0,
            the_d: 0.0,
            distmin: f64::MAX,
        }
    }

    pub fn axe_rot(&mut self, prm: f64) -> Result<Ax1> {
        let occt_geom::CurveD2 { p: pt, d1, d2 } = self.curv.d2(prm)?;
        self.ptgui = pt;
        self.d1gui = d1;
        self.d2gui = d2;
        self.normtg = self.d1gui.magnitude();
        self.nplan = self.d1gui.normalized()?;
        let dnplan = set_linear_form_2(
            1.0 / self.normtg,
            self.d2gui,
            -(1.0 / self.normtg) * self.nplan.dot(&self.d2gui),
            self.nplan,
        );
        let dirax = Dir::from_vec(self.nplan.crossed(&dnplan))?;
        let dn_norm = dnplan.normalized()?;
        let oriax = Pnt::from_xyz(
            self.ptgui
                .xyz()
                .added(dn_norm.xyz().multiplied(self.normtg / dnplan.magnitude())),
        );
        Ok(Ax1::new(oriax, dirax))
    }
}

#[inline]
fn set_linear_form_3(a1: f64, v1: Vec3, a2: f64, v2: Vec3, a3: f64, v3: Vec3) -> Vec3 {
    Vec3::new(
        a1 * v1.x() + a2 * v2.x() + a3 * v3.x(),
        a1 * v1.y() + a2 * v2.y() + a3 * v3.y(),
        a1 * v1.z() + a2 * v2.z() + a3 * v3.z(),
    )
}

impl FunctionSet for BlendFuncRuled {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let occt_geom::SurfD1 { p: pts1, d1u: d1u1, d1v: d1v1 } = self.surf1.d1(x.value(1), x.value(2)).unwrap();
        let occt_geom::SurfD1 { p: pts2, d1u: d1u2, d1v: d1v2 } = self.surf2.d1(x.value(3), x.value(4)).unwrap();
        self.pts1 = pts1;
        self.pts2 = pts2;
        let temp = Vec3::from_points(&self.pts1, &self.pts2);
        let ns1 = d1u1.crossed(&d1v1);
        let ns2 = d1u2.crossed(&d1v2);
        let norm1 = self.nplan.crossed(&ns1).magnitude();
        let norm2 = self.nplan.crossed(&ns2).magnitude();
        let nor1 = set_linear_form_2(self.nplan.dot(&ns1) / norm1, self.nplan, -1.0 / norm1, ns1);
        let nor2 = set_linear_form_2(self.nplan.dot(&ns2) / norm2, self.nplan, -1.0 / norm2, ns2);

        *f.value_mut(1) = self.nplan.xyz().dot(self.pts1.xyz()) + self.the_d;
        *f.value_mut(2) = self.nplan.xyz().dot(self.pts2.xyz()) + self.the_d;
        *f.value_mut(3) = temp.dot(&nor1);
        *f.value_mut(4) = temp.dot(&nor2);
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncRuled {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 4);
        self.values(x, &mut f, d)
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let occt_geom::SurfD2 { p: pts1, d1u: d1u1, d1v: d1v1, d2u: d2u1, d2v: d2v1, d2uv: d2uv1 } = self.surf1.d2(x.value(1), x.value(2)).unwrap();
        let occt_geom::SurfD2 { p: pts2, d1u: d1u2, d1v: d1v2, d2u: d2u2, d2v: d2v2, d2uv: d2uv2 } = self.surf2.d2(x.value(3), x.value(4)).unwrap();
        self.pts1 = pts1;
        self.pts2 = pts2;

        let p1p2 = Vec3::from_points(&self.pts1, &self.pts2);
        let ns1 = d1u1.crossed(&d1v1);
        let ns2 = d1u2.crossed(&d1v2);
        let ncrossns1 = self.nplan.crossed(&ns1);
        let ncrossns2 = self.nplan.crossed(&ns2);
        let norm1 = ncrossns1.magnitude();
        let norm2 = ncrossns2.magnitude();
        let ndotns1 = self.nplan.dot(&ns1);
        let ndotns2 = self.nplan.dot(&ns2);

        let nor1 = set_linear_form_2(ndotns1 / norm1, self.nplan, -1.0 / norm1, ns1);
        let nor2 = set_linear_form_2(ndotns2 / norm2, self.nplan, -1.0 / norm2, ns2);

        *f.value_mut(1) = self.nplan.xyz().dot(self.pts1.xyz()) + self.the_d;
        *f.value_mut(2) = self.nplan.xyz().dot(self.pts2.xyz()) + self.the_d;
        *f.value_mut(3) = p1p2.dot(&nor1);
        *f.value_mut(4) = p1p2.dot(&nor2);

        *d.value_mut(1, 1) = self.nplan.dot(&d1u1);
        *d.value_mut(1, 2) = self.nplan.dot(&d1v1);
        *d.value_mut(1, 3) = 0.0;
        *d.value_mut(1, 4) = 0.0;
        *d.value_mut(2, 1) = 0.0;
        *d.value_mut(2, 2) = 0.0;
        *d.value_mut(2, 3) = self.nplan.dot(&d1u2);
        *d.value_mut(2, 4) = self.nplan.dot(&d1v2);

        // d(nor1)/du1
        let temp = d2u1.crossed(&d1v1).added(&d1u1.crossed(&d2uv1));
        let grosterme = ncrossns1.dot(&self.nplan.crossed(&temp)) / norm1 / norm1;
        let resul = set_linear_form_3(
            -(grosterme * ndotns1 - self.nplan.dot(&temp)) / norm1,
            self.nplan,
            grosterme / norm1,
            ns1,
            -1.0 / norm1,
            temp,
        );
        *d.value_mut(3, 1) = -(d1u1.dot(&nor1)) + p1p2.dot(&resul);

        // d(nor1)/dv1
        let temp = d2uv1.crossed(&d1v1).added(&d1u1.crossed(&d2v1));
        let grosterme = ncrossns1.dot(&self.nplan.crossed(&temp)) / norm1 / norm1;
        let resul = set_linear_form_3(
            -(grosterme * ndotns1 - self.nplan.dot(&temp)) / norm1,
            self.nplan,
            grosterme / norm1,
            ns1,
            -1.0 / norm1,
            temp,
        );
        *d.value_mut(3, 2) = -(d1v1.dot(&nor1)) + p1p2.dot(&resul);

        *d.value_mut(3, 3) = d1u2.dot(&nor1);
        *d.value_mut(3, 4) = d1v2.dot(&nor1);

        *d.value_mut(4, 1) = -(d1u1.dot(&nor2));
        *d.value_mut(4, 2) = -(d1v1.dot(&nor2));

        // d(nor2)/du2
        let temp = d2u2.crossed(&d1v2).added(&d1u2.crossed(&d2uv2));
        let grosterme = ncrossns2.dot(&self.nplan.crossed(&temp)) / norm2 / norm2;
        let resul = set_linear_form_3(
            -(grosterme * ndotns2 - self.nplan.dot(&temp)) / norm2,
            self.nplan,
            grosterme / norm2,
            ns2,
            -1.0 / norm2,
            temp,
        );
        *d.value_mut(4, 3) = d1u2.dot(&nor2) + p1p2.dot(&resul);

        // d(nor2)/dv2
        let temp = d2uv2.crossed(&d1v2).added(&d1u2.crossed(&d2v2));
        let grosterme = ncrossns2.dot(&self.nplan.crossed(&temp)) / norm2 / norm2;
        let resul = set_linear_form_3(
            -(grosterme * ndotns2 - self.nplan.dot(&temp)) / norm2,
            self.nplan,
            grosterme / norm2,
            ns2,
            -1.0 / norm2,
            temp,
        );
        *d.value_mut(4, 4) = d1v2.dot(&nor2) + p1p2.dot(&resul);
        true
    }
}

impl BlendAppFunction for BlendFuncRuled {
    fn set_param(&mut self, param: f64) {
        let occt_geom::CurveD2 { p: pt, d1, d2 } = self.curv.d2(param).unwrap();
        self.ptgui = pt;
        self.d1gui = d1;
        self.d2gui = d2;
        self.normtg = self.d1gui.magnitude();
        self.nplan = self.d1gui.normalized().unwrap();
        self.the_d = -self.nplan.xyz().dot(self.ptgui.xyz());
        self.istangent = true;
    }
    fn set_bounds(&mut self, _first: f64, _last: f64) {
        panic!("NotImplemented: BlendFunc_Ruled::Set(First, Last)");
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
        self.values(sol, &mut valsol, &mut gradsol);

        if valsol.value(1).abs() <= tol
            && valsol.value(2).abs() <= tol
            && valsol.value(3).abs() <= tol
            && valsol.value(4).abs() <= tol
        {
            let occt_geom::SurfD1 { p: pts1, d1u: d1u1, d1v: d1v1 } = self.surf1.d1(sol.value(1), sol.value(2)).unwrap();
            let occt_geom::SurfD1 { p: pts2, d1u: d1u2, d1v: d1v2 } = self.surf2.d1(sol.value(3), sol.value(4)).unwrap();
            self.pts1 = pts1;
            self.pts2 = pts2;
            let dnplan = set_linear_form_2(
                1.0 / self.normtg,
                self.d2gui,
                -(1.0 / self.normtg) * self.nplan.dot(&self.d2gui),
                self.nplan,
            );
            *secmember.value_mut(1) = self.normtg - dnplan.dot(&Vec3::from_points(&self.ptgui, &self.pts1));
            *secmember.value_mut(2) = self.normtg - dnplan.dot(&Vec3::from_points(&self.ptgui, &self.pts2));

            let p1p2 = Vec3::from_points(&self.pts1, &self.pts2);
            let ns = d1u1.crossed(&d1v1);
            let ncrossns = self.nplan.crossed(&ns);
            let ndotns = self.nplan.dot(&ns);
            let norm = ncrossns.magnitude();
            let grosterme = ncrossns.dot(&dnplan.crossed(&ns)) / norm / norm;
            let temp = set_linear_form_3(
                (dnplan.dot(&ns) - grosterme * ndotns) / norm,
                self.nplan,
                ndotns / norm,
                dnplan,
                grosterme / norm,
                ns,
            );
            *secmember.value_mut(3) = -temp.dot(&p1p2);

            let ns = d1u2.crossed(&d1v2);
            let ncrossns = self.nplan.crossed(&ns);
            let ndotns = self.nplan.dot(&ns);
            let norm = ncrossns.magnitude();
            let grosterme = ncrossns.dot(&dnplan.crossed(&ns)) / norm / norm;
            let temp = set_linear_form_3(
                (dnplan.dot(&ns) - grosterme * ndotns) / norm,
                self.nplan,
                ndotns / norm,
                dnplan,
                grosterme / norm,
                ns,
            );
            *secmember.value_mut(4) = -temp.dot(&p1p2);

            self.istangent = true;
            if let Ok(resol) = Gauss::new(&gradsol, 1.0e-14) {
                if resol.is_done() {
                    let mut ans = Vector::new(1, secmember.length());
                    if resol.solve(&secmember, &mut ans).is_ok() {
                        self.tg1 = set_linear_form_2(ans.value(1), d1u1, ans.value(2), d1v1);
                        self.tg2 = set_linear_form_2(ans.value(3), d1u2, ans.value(4), d1v2);
                        self.tg12d = Vec2d::new(ans.value(1), ans.value(2));
                        self.tg22d = Vec2d::new(ans.value(3), ans.value(4));
                        self.istangent = false;
                    }
                }
            }
            return true;
        }
        self.istangent = true;
        false
    }
    fn get_minimal_distance(&self) -> Result<f64> {
        Ok(self.distmin)
    }
    fn pnt1(&self) -> &Pnt {
        &self.pts1
    }
    fn pnt2(&self) -> &Pnt {
        &self.pts2
    }
    fn is_rational(&self) -> bool {
        false
    }
    fn get_section_size(&self) -> f64 {
        panic!("NotImplemented: BlendFunc_Ruled::GetSectionSize()")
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
        t_knots[t_knots.len() - 1] = 1.0;
    }
    fn mults(&self, t_mults: &mut [i32]) {
        t_mults[0] = 2;
        t_mults[t_mults.len() - 1] = 2;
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
        poles[0] = *p.point_on_s1();
        poles[1] = *p.point_on_s2();
        let (u1, v1) = p.parameters_on_s1().unwrap_or((0.0, 0.0));
        poles_2d[0] = Pnt2d::new(u1, v1);
        let (u2, v2) = p.parameters_on_s2().unwrap_or((0.0, 0.0));
        poles_2d[1] = Pnt2d::new(u2, v2);
        weights[0] = 1.0;
        weights[1] = 1.0;
        if !p.is_tangency_point() {
            dp_oles[0] = *p.tangent_on_s1().unwrap();
            dp_oles[1] = *p.tangent_on_s2().unwrap();
            dp_oles_2d[0] = p.tangent_2d_on_s1().unwrap();
            dp_oles_2d[1] = p.tangent_2d_on_s2().unwrap();
            d_weights[0] = 0.0;
            d_weights[1] = 0.0;
            return true;
        }
        false
    }
    fn section_d0(
        &mut self,
        p: &BlendPoint,
        poles: &mut [Pnt],
        poles_2d: &mut [Pnt2d],
        weights: &mut [f64],
    ) {
        poles[0] = *p.point_on_s1();
        poles[1] = *p.point_on_s2();
        let (u1, v1) = p.parameters_on_s1().unwrap_or((0.0, 0.0));
        poles_2d[0] = Pnt2d::new(u1, v1);
        let (u2, v2) = p.parameters_on_s2().unwrap_or((0.0, 0.0));
        poles_2d[1] = Pnt2d::new(u2, v2);
        weights[0] = 1.0;
        weights[1] = 1.0;
    }
    fn resolution(&self, ic2d: i32, tol: f64) -> (f64, f64) {
        if ic2d == 1 {
            (self.surf1.u_resolution(tol).unwrap_or(0.0), self.surf1.v_resolution(tol).unwrap_or(0.0))
        } else {
            (self.surf2.u_resolution(tol).unwrap_or(0.0), self.surf2.v_resolution(tol).unwrap_or(0.0))
        }
    }
}

impl BlendFunction for BlendFuncRuled {
    fn point_on_s1(&self) -> &Pnt {
        &self.pts1
    }
    fn point_on_s2(&self) -> &Pnt {
        &self.pts2
    }
    fn is_tangency_point(&self) -> bool {
        self.istangent
    }
    fn tangent_on_s1(&self) -> Result<&Vec3> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_Ruled::TangentOnS1"));
        }
        Ok(&self.tg1)
    }
    fn tangent_2d_on_s1(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_Ruled::Tangent2dOnS1"));
        }
        Ok(&self.tg12d)
    }
    fn tangent_on_s2(&self) -> Result<&Vec3> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_Ruled::TangentOnS2"));
        }
        Ok(&self.tg2)
    }
    fn tangent_2d_on_s2(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_Ruled::Tangent2dOnS2"));
        }
        Ok(&self.tg22d)
    }
    fn tangent(&self, u1: f64, v1: f64, u2: f64, v2: f64) -> (Vec3, Vec3, Vec3, Vec3) {
        let occt_geom::SurfD1 { p: _, d1u, d1v } = self.surf2.d1(u2, v2).unwrap();
        let nm_l = d1u.crossed(&d1v);
        let occt_geom::SurfD1 { p: _, d1u, d1v } = self.surf1.d1(u1, v1).unwrap();
        let nm_f = d1u.crossed(&d1v);
        let tg = Vec3::from_points(&self.pts1, &self.pts2);
        (tg, tg, nm_f, nm_l)
    }
}

/// Port of `BlendFunc_RuledInv`.
#[derive(Clone)]
pub struct BlendFuncRuledInv {
    surf1: SurfaceAdaptor,
    surf2: SurfaceAdaptor,
    curv: CurveAdaptor,
    csurf: Option<Curve2dAdaptor>,
    first: bool,
}

impl BlendFuncRuledInv {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        Self {
            surf1,
            surf2,
            curv: c,
            csurf: None,
            first: false,
        }
    }
}

impl FunctionSet for BlendFuncRuledInv {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let cs = self.csurf.as_ref().expect("csurf not set");
        let occt_geom::CurveD1 { p: ptcur, d1: d1cur } = self.curv.d1(x.value(2)).unwrap();
        let nplan = d1cur.normalized().unwrap().xyz();
        let the_d = -nplan.dot(ptcur.xyz());
        let pt2d = cs.value(x.value(1)).unwrap();

        let (pts1, d1u1, d1v1, pts2, d1u2, d1v2) = if self.first {
            let r1 = self.surf1.d1(pt2d.x(), pt2d.y()).unwrap();
            let r2 = self.surf2.d1(x.value(3), x.value(4)).unwrap();
            (r1.p, r1.d1u, r1.d1v, r2.p, r2.d1u, r2.d1v)
        } else {
            let r1 = self.surf1.d1(x.value(3), x.value(4)).unwrap();
            let r2 = self.surf2.d1(pt2d.x(), pt2d.y()).unwrap();
            (r1.p, r1.d1u, r1.d1v, r2.p, r2.d1u, r2.d1v)
        };
        let temp = pts2.xyz().subtracted(pts1.xyz());
        let ns1_raw = d1u1.crossed(&d1v1).xyz();
        let ns2_raw = d1u2.crossed(&d1v2).xyz();
        let norm1 = nplan.crossed(ns1_raw).modulus();
        let norm2 = nplan.crossed(ns2_raw).modulus();
        let ns1 = nplan
            .multiplied(nplan.dot(ns1_raw) / norm1)
            .added(ns1_raw.multiplied(-1.0 / norm1));
        let ns2 = nplan
            .multiplied(nplan.dot(ns2_raw) / norm2)
            .added(ns2_raw.multiplied(-1.0 / norm2));

        *f.value_mut(1) = nplan.dot(pts1.xyz()) + the_d;
        *f.value_mut(2) = nplan.dot(pts2.xyz()) + the_d;
        *f.value_mut(3) = temp.dot(ns1);
        *f.value_mut(4) = temp.dot(ns2);
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncRuledInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 4);
        self.values(x, &mut f, d)
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let cs = self.csurf.as_ref().expect("csurf not set");
        let occt_geom::CurveD2 { p: ptcur, d1: d1cur, d2: d2cur } = self.curv.d2(x.value(2)).unwrap();
        let normtgcur = d1cur.magnitude();
        let nplan = d1cur.normalized().unwrap();
        let the_d = -nplan.xyz().dot(ptcur.xyz());
        let dnplan = set_linear_form_2(
            1.0 / normtgcur,
            d2cur,
            -(1.0 / normtgcur) * nplan.dot(&d2cur),
            nplan,
        );
        let occt_geom::Curve2dD1 { p: p2d, d1: v2d } = cs.d1(x.value(1)).unwrap();

        let (pts1, d1u1, d1v1, d2u1, d2v1, d2uv1, pts2, d1u2, d1v2, d2u2, d2v2, d2uv2, dpdt, p1p2);
        if self.first {
            let r1 = self.surf1.d2(p2d.x(), p2d.y()).unwrap();
            let r2 = self.surf2.d2(x.value(3), x.value(4)).unwrap();
            pts1 = r1.p; d1u1 = r1.d1u; d1v1 = r1.d1v; d2u1 = r1.d2u; d2v1 = r1.d2v; d2uv1 = r1.d2uv;
            pts2 = r2.p; d1u2 = r2.d1u; d1v2 = r2.d1v; d2u2 = r2.d2u; d2v2 = r2.d2v; d2uv2 = r2.d2uv;
            dpdt = set_linear_form_2(v2d.x(), d1u1, v2d.y(), d1v1);
            p1p2 = Vec3::from_points(&pts1, &pts2);
            *d.value_mut(1, 1) = dpdt.dot(&nplan);
            *d.value_mut(1, 2) = dnplan.xyz().dot(pts1.xyz().subtracted(ptcur.xyz())) - normtgcur;
            *d.value_mut(1, 3) = 0.0;
            *d.value_mut(1, 4) = 0.0;
            *d.value_mut(2, 1) = 0.0;
            *d.value_mut(2, 2) = dnplan.xyz().dot(pts2.xyz().subtracted(ptcur.xyz())) - normtgcur;
            *d.value_mut(2, 3) = d1u2.dot(&nplan);
            *d.value_mut(2, 4) = d1v2.dot(&nplan);
        } else {
            let r1 = self.surf1.d2(x.value(3), x.value(4)).unwrap();
            let r2 = self.surf2.d2(p2d.x(), p2d.y()).unwrap();
            pts1 = r1.p; d1u1 = r1.d1u; d1v1 = r1.d1v; d2u1 = r1.d2u; d2v1 = r1.d2v; d2uv1 = r1.d2uv;
            pts2 = r2.p; d1u2 = r2.d1u; d1v2 = r2.d1v; d2u2 = r2.d2u; d2v2 = r2.d2v; d2uv2 = r2.d2uv;
            dpdt = set_linear_form_2(v2d.x(), d1u2, v2d.y(), d1v2);
            p1p2 = Vec3::from_points(&pts1, &pts2);
            *d.value_mut(1, 1) = 0.0;
            *d.value_mut(1, 2) = dnplan.xyz().dot(pts1.xyz().subtracted(ptcur.xyz())) - normtgcur;
            *d.value_mut(1, 3) = d1u1.dot(&nplan);
            *d.value_mut(1, 4) = d1v1.dot(&nplan);
            *d.value_mut(2, 1) = dpdt.dot(&nplan);
            *d.value_mut(2, 2) = dnplan.xyz().dot(pts2.xyz().subtracted(ptcur.xyz())) - normtgcur;
            *d.value_mut(2, 3) = 0.0;
            *d.value_mut(2, 4) = 0.0;
        }

        let ns1 = d1u1.crossed(&d1v1);
        let ns2 = d1u2.crossed(&d1v2);
        let ncrossns1 = nplan.crossed(&ns1);
        let ncrossns2 = nplan.crossed(&ns2);
        let norm1 = ncrossns1.magnitude();
        let norm2 = ncrossns2.magnitude();
        let ndotns1 = nplan.dot(&ns1);
        let ndotns2 = nplan.dot(&ns2);
        let nor1 = set_linear_form_2(ndotns1 / norm1, nplan, -1.0 / norm1, ns1);
        let nor2 = set_linear_form_2(ndotns2 / norm2, nplan, -1.0 / norm2, ns2);

        *f.value_mut(1) = nplan.xyz().dot(pts1.xyz()) + the_d;
        *f.value_mut(2) = nplan.xyz().dot(pts2.xyz()) + the_d;
        *f.value_mut(3) = p1p2.dot(&nor1);
        *f.value_mut(4) = p1p2.dot(&nor2);

        if self.first {
            *d.value_mut(3, 3) = d1u2.dot(&nor1);
            *d.value_mut(3, 4) = d1v2.dot(&nor1);
            *d.value_mut(4, 1) = -dpdt.dot(&nor2);
        } else {
            *d.value_mut(3, 1) = dpdt.dot(&nor1);
            *d.value_mut(4, 3) = -d1u1.dot(&nor2);
            *d.value_mut(4, 4) = -d1v1.dot(&nor2);
        }

        // d(nor1)/du1
        let temp = d2u1.crossed(&d1v1).added(&d1u1.crossed(&d2uv1));
        let grosterme = ncrossns1.dot(&nplan.crossed(&temp)) / norm1 / norm1;
        let resul1 = set_linear_form_3(
            -(grosterme * ndotns1 - nplan.dot(&temp)) / norm1,
            nplan,
            grosterme / norm1,
            ns1,
            -1.0 / norm1,
            temp,
        );
        // d(nor1)/dv1
        let temp = d2uv1.crossed(&d1v1).added(&d1u1.crossed(&d2v1));
        let grosterme = ncrossns1.dot(&nplan.crossed(&temp)) / norm1 / norm1;
        let resul2 = set_linear_form_3(
            -(grosterme * ndotns1 - nplan.dot(&temp)) / norm1,
            nplan,
            grosterme / norm1,
            ns1,
            -1.0 / norm1,
            temp,
        );

        if self.first {
            let r = set_linear_form_2(v2d.x(), resul1, v2d.y(), resul2);
            *d.value_mut(3, 1) = p1p2.dot(&r) - dpdt.dot(&nor1);
        } else {
            *d.value_mut(3, 3) = -(d1u1.dot(&nor1)) + p1p2.dot(&resul1);
            *d.value_mut(3, 4) = -(d1v1.dot(&nor1)) + p1p2.dot(&resul2);
        }

        // d(nor2)/du2
        let temp = d2u2.crossed(&d1v2).added(&d1u2.crossed(&d2uv2));
        let grosterme = ncrossns2.dot(&nplan.crossed(&temp)) / norm2 / norm2;
        let resul1 = set_linear_form_3(
            -(grosterme * ndotns2 - nplan.dot(&temp)) / norm2,
            nplan,
            grosterme / norm2,
            ns2,
            -1.0 / norm2,
            temp,
        );
        // d(nor2)/dv2
        let temp = d2uv2.crossed(&d1v2).added(&d1u2.crossed(&d2v2));
        let grosterme = ncrossns2.dot(&nplan.crossed(&temp)) / norm2 / norm2;
        let resul2 = set_linear_form_3(
            -(grosterme * ndotns2 - nplan.dot(&temp)) / norm2,
            nplan,
            grosterme / norm2,
            ns2,
            -1.0 / norm2,
            temp,
        );

        if self.first {
            *d.value_mut(4, 3) = d1u2.dot(&nor2) + p1p2.dot(&resul1);
            *d.value_mut(4, 4) = d1v2.dot(&nor2) + p1p2.dot(&resul2);
        } else {
            let r = set_linear_form_2(v2d.x(), resul1, v2d.y(), resul2);
            *d.value_mut(4, 1) = p1p2.dot(&r) + dpdt.dot(&nor2);
        }

        // d/dw
        let grosterme = ncrossns1.dot(&dnplan.crossed(&ns1)) / norm1 / norm1;
        let resul1 = set_linear_form_3(
            -(grosterme * ndotns1 - dnplan.dot(&ns1)) / norm1,
            nplan,
            ndotns1 / norm1,
            dnplan,
            grosterme / norm1,
            ns1,
        );
        let grosterme = ncrossns2.dot(&dnplan.crossed(&ns2)) / norm2 / norm2;
        let resul2 = set_linear_form_3(
            -(grosterme * ndotns2 - dnplan.dot(&ns2)) / norm2,
            nplan,
            ndotns2 / norm2,
            dnplan,
            grosterme / norm2,
            ns2,
        );
        *d.value_mut(3, 2) = p1p2.dot(&resul1);
        *d.value_mut(4, 2) = p1p2.dot(&resul2);
        true
    }
}

impl BlendFuncInv for BlendFuncRuledInv {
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
        let mut valsol = Vector::new(1, 4);
        self.value(sol, &mut valsol);
        valsol.value(1).abs() <= tol
            && valsol.value(2).abs() <= tol
            && valsol.value(3).abs() <= tol
            && valsol.value(4).abs() <= tol
    }
}
