// Copyright (c) 2015-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/`:
//! `BlendFunc_ConstThroat.{hxx,cxx}` and `BlendFunc_ConstThroatInv.{hxx,cxx}`.

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geom::Shape as GeomAbsShape;
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Gauss, Matrix, Vector};

use crate::blend::{BlendAppFunction, BlendFuncInv, BlendFunction, BlendPoint};
use crate::blend_func::corde::set_linear_form_2;
use crate::blend_func::gen_chamfer::{
    gen_chamfer_section_d0, gen_chamfer_section_d1, BlendFuncGenChamfInv, BlendFuncGenChamfer,
};
use crate::error::{Error, Result};

/// Port of `BlendFunc_ConstThroat`.
#[derive(Clone)]
pub struct BlendFuncConstThroat {
    pub base: BlendFuncGenChamfer,
    pub pts1: Pnt,
    pub pts2: Pnt,
    pub d1u1: Vec3,
    pub d1v1: Vec3,
    pub d1u2: Vec3,
    pub d1v2: Vec3,
    pub istangent: bool,
    pub tg1: Vec3,
    pub tg12d: Vec2d,
    pub tg2: Vec3,
    pub tg22d: Vec2d,
    pub param: f64,
    pub throat: f64,
    pub ptgui: Pnt,
    pub nplan: Vec3,
    pub normtg: f64,
    pub the_d: f64,
    pub d1gui: Vec3,
    pub d2gui: Vec3,
}

impl BlendFuncConstThroat {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        Self {
            base: BlendFuncGenChamfer::new(surf1, surf2, c),
            pts1: Pnt::default(),
            pts2: Pnt::default(),
            d1u1: Vec3::default(),
            d1v1: Vec3::default(),
            d1u2: Vec3::default(),
            d1v2: Vec3::default(),
            istangent: false,
            tg1: Vec3::default(),
            tg12d: Vec2d::new(0.0, 0.0),
            tg2: Vec3::default(),
            tg22d: Vec2d::new(0.0, 0.0),
            param: 0.0,
            throat: 0.0,
            ptgui: Pnt::default(),
            nplan: Vec3::default(),
            normtg: 0.0,
            the_d: 0.0,
            d1gui: Vec3::default(),
            d2gui: Vec3::default(),
        }
    }

    pub fn set(&mut self, a_throat: f64, _dist2: f64, choix: i32) {
        self.throat = a_throat;
        self.base.choix = choix;
    }
}

impl FunctionSet for BlendFuncConstThroat {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        self.pts1 = self.base.surf1.value(x.value(1), x.value(2)).unwrap();
        self.pts2 = self.base.surf2.value(x.value(3), x.value(4)).unwrap();

        *f.value_mut(1) = self.nplan.xyz().dot(self.pts1.xyz()) + self.the_d;
        *f.value_mut(2) = self.nplan.xyz().dot(self.pts2.xyz()) + self.the_d;

        let ptmid = Pnt::from_xyz(self.pts1.xyz().added(self.pts2.xyz()).divided(2.0));
        let vmid = Vec3::from_points(&self.ptgui, &ptmid);
        *f.value_mut(3) = vmid.square_magnitude() - self.throat * self.throat;

        let vref1 = Vec3::from_points(&self.ptgui, &self.pts1);
        let vref2 = Vec3::from_points(&self.ptgui, &self.pts2);
        *f.value_mut(4) = vref1.square_magnitude() - vref2.square_magnitude();
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncConstThroat {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let r1 = self.base.surf1.d1(x.value(1), x.value(2)).unwrap();
        self.pts1 = r1.p;
        self.d1u1 = r1.d1u;
        self.d1v1 = r1.d1v;
        let r2 = self.base.surf2.d1(x.value(3), x.value(4)).unwrap();
        self.pts2 = r2.p;
        self.d1u2 = r2.d1u;
        self.d1v2 = r2.d1v;

        let mid_v = Vec3::from_xyz(
            self.pts1
                .xyz()
                .added(self.pts2.xyz())
                .divided(2.0)
                
                .subtracted(self.ptgui.xyz()),
        );
        let vref1 = Vec3::from_points(&self.ptgui, &self.pts1);
        let vref2 = Vec3::from_points(&self.ptgui, &self.pts2);

        *d.value_mut(1, 1) = self.nplan.dot(&self.d1u1);
        *d.value_mut(1, 2) = self.nplan.dot(&self.d1v1);
        *d.value_mut(1, 3) = 0.0;
        *d.value_mut(1, 4) = 0.0;
        *d.value_mut(2, 1) = 0.0;
        *d.value_mut(2, 2) = 0.0;
        *d.value_mut(2, 3) = self.nplan.dot(&self.d1u2);
        *d.value_mut(2, 4) = self.nplan.dot(&self.d1v2);
        *d.value_mut(3, 1) = mid_v.dot(&self.d1u1);
        *d.value_mut(3, 2) = mid_v.dot(&self.d1v1);
        *d.value_mut(3, 3) = mid_v.dot(&self.d1u2);
        *d.value_mut(3, 4) = mid_v.dot(&self.d1v2);
        *d.value_mut(4, 1) = 2.0 * vref1.dot(&self.d1u1);
        *d.value_mut(4, 2) = 2.0 * vref1.dot(&self.d1v1);
        *d.value_mut(4, 3) = -2.0 * vref2.dot(&self.d1u2);
        *d.value_mut(4, 4) = -2.0 * vref2.dot(&self.d1v2);
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let val = self.value(x, f);
        val && self.derivatives(x, d)
    }
}

impl BlendAppFunction for BlendFuncConstThroat {
    fn set_param(&mut self, param: f64) {
        self.param = param;
        let occt_geom::CurveD2 { p: pt, d1, d2 } = self.base.curv.d2(param).unwrap();
        self.ptgui = pt;
        self.d1gui = d1;
        self.d2gui = d2;
        self.normtg = self.d1gui.magnitude();
        self.nplan = self.d1gui.normalized().unwrap();
        self.the_d = -self.nplan.xyz().dot(self.ptgui.xyz());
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
        let mut secmember = Vector::new(1, 4);
        let mut valsol = Vector::new(1, 4);
        let mut gradsol = Matrix::new(1, 4, 1, 4);
        self.value(sol, &mut valsol);
        self.derivatives(sol, &mut gradsol);
        self.base.tol = tol;

        if valsol.value(1).abs() <= tol
            && valsol.value(2).abs() <= tol
            && valsol.value(3).abs() <= tol * tol
            && valsol.value(4).abs() <= tol * tol
        {
            let dnplan = set_linear_form_2(
                1.0 / self.normtg,
                self.d2gui,
                -(1.0 / self.normtg) * self.nplan.dot(&self.d2gui),
                self.nplan,
            );
            let temp1 = Vec3::from_xyz(self.pts1.xyz().subtracted(self.ptgui.xyz()));
            let temp2 = Vec3::from_xyz(self.pts2.xyz().subtracted(self.ptgui.xyz()));
            let tempmid = Vec3::from_xyz(
                self.pts1
                    .xyz()
                    .added(self.pts2.xyz())
                    .divided(2.0)
                    
                    .subtracted(self.ptgui.xyz()),
            );
            let r1 = self.base.surf1.d1(sol.value(1), sol.value(2)).unwrap();
            self.pts1 = r1.p;
            self.d1u1 = r1.d1u;
            self.d1v1 = r1.d1v;
            let r2 = self.base.surf2.d1(sol.value(3), sol.value(4)).unwrap();
            self.pts2 = r2.p;
            self.d1u2 = r2.d1u;
            self.d1v2 = r2.d1v;

            *secmember.value_mut(1) = self.nplan.dot(&self.d1gui) - dnplan.dot(&temp1);
            *secmember.value_mut(2) = self.nplan.dot(&self.d1gui) - dnplan.dot(&temp2);
            *secmember.value_mut(3) = 2.0 * self.d1gui.dot(&tempmid);
            *secmember.value_mut(4) =
                2.0 * self.d1gui.dot(&temp2) - 2.0 * self.d1gui.dot(&temp1);

            self.istangent = true;
            if let Ok(resol) = Gauss::new(&gradsol, 1.0e-14) {
                if resol.is_done() {
                    let mut ans = Vector::new(1, secmember.length());
                    if resol.solve(&secmember, &mut ans).is_ok() {
                        self.tg1 =
                            set_linear_form_2(ans.value(1), self.d1u1, ans.value(2), self.d1v1);
                        self.tg2 =
                            set_linear_form_2(ans.value(3), self.d1u2, ans.value(4), self.d1v2);
                        self.tg12d = Vec2d::new(ans.value(1), ans.value(2));
                        self.tg22d = Vec2d::new(ans.value(3), ans.value(4));
                        self.istangent = false;
                    }
                }
            }
            self.base.distmin = self.base.distmin.min(self.pts1.distance(&self.pts2));
            return true;
        }
        false
    }
    fn get_minimal_distance(&self) -> Result<f64> {
        Ok(self.base.get_minimal_distance())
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
        panic!("NotImplemented: BlendFunc_ConstThroat::GetSectionSize()")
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

impl BlendFunction for BlendFuncConstThroat {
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
            return Err(Error::DomainError("BlendFunc_ConstThroat::TangentOnS1"));
        }
        Ok(&self.tg1)
    }
    fn tangent_2d_on_s1(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_ConstThroat::Tangent2dOnS1"));
        }
        Ok(&self.tg12d)
    }
    fn tangent_on_s2(&self) -> Result<&Vec3> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_ConstThroat::TangentOnS2"));
        }
        Ok(&self.tg2)
    }
    fn tangent_2d_on_s2(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_ConstThroat::Tangent2dOnS2"));
        }
        Ok(&self.tg22d)
    }
    fn tangent(&self, u1: f64, v1: f64, u2: f64, v2: f64) -> (Vec3, Vec3, Vec3, Vec3) {
        let occt_geom::SurfD1 { p: _, d1u, d1v } = self.base.surf1.d1(u1, v1).unwrap();
        let nm_f = d1u.crossed(&d1v);
        let occt_geom::SurfD1 { p: _, d1u, d1v } = self.base.surf2.d1(u2, v2).unwrap();
        let nm_l = d1u.crossed(&d1v);
        let mut tg_f = self.nplan.crossed(&nm_f).normalized().unwrap();
        let mut tg_l = self.nplan.crossed(&nm_l).normalized().unwrap();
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

/// Port of `BlendFunc_ConstThroatInv`.
#[derive(Clone)]
pub struct BlendFuncConstThroatInv {
    pub base: BlendFuncGenChamfInv,
    pub pts1: Pnt,
    pub pts2: Pnt,
    pub d1u1: Vec3,
    pub d1v1: Vec3,
    pub d1u2: Vec3,
    pub d1v2: Vec3,
    pub param: f64,
    pub throat: f64,
    pub sign1: f64,
    pub sign2: f64,
    pub ptgui: Pnt,
    pub nplan: Vec3,
    pub normtg: f64,
    pub the_d: f64,
    pub d1gui: Vec3,
    pub d2gui: Vec3,
}

impl BlendFuncConstThroatInv {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        Self {
            base: BlendFuncGenChamfInv::new(surf1, surf2, c),
            pts1: Pnt::default(),
            pts2: Pnt::default(),
            d1u1: Vec3::default(),
            d1v1: Vec3::default(),
            d1u2: Vec3::default(),
            d1v2: Vec3::default(),
            param: 0.0,
            throat: 0.0,
            sign1: -1.0,
            sign2: -1.0,
            ptgui: Pnt::default(),
            nplan: Vec3::default(),
            normtg: 0.0,
            the_d: 0.0,
            d1gui: Vec3::default(),
            d2gui: Vec3::default(),
        }
    }

    pub fn set(&mut self, a_throat: f64, _dist2: f64, choix: i32) {
        self.throat = a_throat;
        self.base.choix = choix;
        match choix {
            1 | 2 => {
                self.sign1 = -1.0;
                self.sign2 = -1.0;
            }
            3 | 4 => {
                self.sign1 = 1.0;
                self.sign2 = -1.0;
            }
            5 | 6 => {
                self.sign1 = 1.0;
                self.sign2 = 1.0;
            }
            7 | 8 => {
                self.sign1 = -1.0;
                self.sign2 = 1.0;
            }
            _ => {
                self.sign1 = -1.0;
                self.sign2 = -1.0;
            }
        }
    }
}

impl FunctionSet for BlendFuncConstThroatInv {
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
        self.param = x.value(2);
        let occt_geom::CurveD2 { p: pt, d1, d2 } = self.base.curv.d2(self.param).unwrap();
        self.ptgui = pt;
        self.d1gui = d1;
        self.d2gui = d2;
        self.normtg = self.d1gui.magnitude();
        self.nplan = self.d1gui.normalized().unwrap();
        self.the_d = -self.nplan.xyz().dot(self.ptgui.xyz());

        let (u1, v1, u2, v2) = if self.base.first {
            (p2d.x(), p2d.y(), x.value(3), x.value(4))
        } else {
            (x.value(3), x.value(4), p2d.x(), p2d.y())
        };
        self.pts1 = self.base.surf1.value(u1, v1).unwrap();
        self.pts2 = self.base.surf2.value(u2, v2).unwrap();

        *f.value_mut(1) = self.nplan.xyz().dot(self.pts1.xyz()) + self.the_d;
        *f.value_mut(2) = self.nplan.xyz().dot(self.pts2.xyz()) + self.the_d;

        let ptmid = Pnt::from_xyz(self.pts1.xyz().added(self.pts2.xyz()).divided(2.0));
        let vmid = Vec3::from_points(&self.ptgui, &ptmid);
        *f.value_mut(3) = vmid.square_magnitude() - self.throat * self.throat;

        let vref1 = Vec3::from_points(&self.ptgui, &self.pts1);
        let vref2 = Vec3::from_points(&self.ptgui, &self.pts2);
        *f.value_mut(4) = vref1.square_magnitude() - vref2.square_magnitude();
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncConstThroatInv {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let cs = self.base.csurf.as_ref().expect("csurf not set");
        let Ok(occt_geom::Curve2dD1 { p: p2d, d1: v2d }) = cs.d1(x.value(1)) else {
            return false;
        };
        self.param = x.value(2);
        let occt_geom::CurveD2 { p: pt, d1, d2 } = self.base.curv.d2(self.param).unwrap();
        self.ptgui = pt;
        self.d1gui = d1;
        self.d2gui = d2;
        self.normtg = self.d1gui.magnitude();
        self.nplan = self.d1gui.normalized().unwrap();
        self.the_d = -self.nplan.xyz().dot(self.ptgui.xyz());

        let dnplan = set_linear_form_2(
            1.0 / self.normtg,
            self.d2gui,
            -(1.0 / self.normtg) * self.nplan.dot(&self.d2gui),
            self.nplan,
        );
        // Faithful order: OCCT reads cached pts1/pts2 before evaluating surf1/surf2 D1.
        let temp1 = Vec3::from_xyz(self.pts1.xyz().subtracted(self.ptgui.xyz()));
        let temp2 = Vec3::from_xyz(self.pts2.xyz().subtracted(self.ptgui.xyz()));
        let tempmid = Vec3::from_xyz(
            self.pts1
                .xyz()
                .added(self.pts2.xyz())
                .divided(2.0)
                
                .subtracted(self.ptgui.xyz()),
        );

        let (u1, v1, u2, v2) = if self.base.first {
            (p2d.x(), p2d.y(), x.value(3), x.value(4))
        } else {
            (x.value(3), x.value(4), p2d.x(), p2d.y())
        };
        let r1 = self.base.surf1.d1(u1, v1).unwrap();
        self.pts1 = r1.p;
        self.d1u1 = r1.d1u;
        self.d1v1 = r1.d1v;
        let r2 = self.base.surf2.d1(u2, v2).unwrap();
        self.pts2 = r2.p;
        self.d1u2 = r2.d1u;
        self.d1v2 = r2.d1v;

        let mid_cur = Vec3::from_xyz(
            self.pts1
                .xyz()
                .added(self.pts2.xyz())
                .divided(2.0)
                
                .subtracted(self.ptgui.xyz()),
        );

        if self.base.first {
            let temp = set_linear_form_2(v2d.x(), self.d1u1, v2d.y(), self.d1v1);
            let vp1 = Vec3::from_points(&self.ptgui, &self.pts1);
            let vp2 = Vec3::from_points(&self.ptgui, &self.pts2);
            *d.value_mut(1, 1) = self.nplan.dot(&temp);
            *d.value_mut(2, 1) = 0.0;
            *d.value_mut(3, 1) = vp1.dot(&temp);
            *d.value_mut(4, 1) = 2.0 * vp1.dot(&temp);

            *d.value_mut(1, 3) = 0.0;
            *d.value_mut(1, 4) = 0.0;
            *d.value_mut(2, 3) = self.nplan.dot(&self.d1u2);
            *d.value_mut(2, 4) = self.nplan.dot(&self.d1v2);
            *d.value_mut(3, 3) = mid_cur.dot(&self.d1u2);
            *d.value_mut(3, 4) = mid_cur.dot(&self.d1v2);
            *d.value_mut(4, 3) = -2.0 * vp2.dot(&self.d1u2);
            *d.value_mut(4, 4) = -2.0 * vp2.dot(&self.d1v2);
        } else {
            let temp = set_linear_form_2(v2d.x(), self.d1u2, v2d.y(), self.d1v2);
            let vp1 = Vec3::from_points(&self.ptgui, &self.pts1);
            let vp2 = Vec3::from_points(&self.ptgui, &self.pts2);
            *d.value_mut(1, 1) = 0.0;
            *d.value_mut(2, 1) = self.nplan.dot(&temp);
            *d.value_mut(3, 1) = vp2.dot(&temp);
            *d.value_mut(4, 1) = -2.0 * vp2.dot(&temp);

            *d.value_mut(1, 3) = self.nplan.dot(&self.d1u1);
            *d.value_mut(1, 4) = self.nplan.dot(&self.d1v1);
            *d.value_mut(2, 3) = 0.0;
            *d.value_mut(2, 4) = 0.0;
            *d.value_mut(3, 3) = mid_cur.dot(&self.d1u1);
            *d.value_mut(3, 4) = mid_cur.dot(&self.d1v1);
            *d.value_mut(4, 3) = 2.0 * vp1.dot(&self.d1u1);
            *d.value_mut(4, 4) = 2.0 * vp1.dot(&self.d1v1);
        }

        *d.value_mut(1, 2) = dnplan.dot(&temp1) - self.nplan.dot(&self.d1gui);
        *d.value_mut(2, 2) = dnplan.dot(&temp2) - self.nplan.dot(&self.d1gui);
        *d.value_mut(3, 2) = -2.0 * self.d1gui.dot(&tempmid);
        *d.value_mut(4, 2) = 2.0 * self.d1gui.dot(&temp1) - 2.0 * self.d1gui.dot(&temp2);
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.value(x, f);
        self.derivatives(x, d);
        true
    }
}

impl BlendFuncInv for BlendFuncConstThroatInv {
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
        let mut valsol = Vector::new(1, 4);
        self.value(sol, &mut valsol);
        valsol.value(1).abs() <= tol
            && valsol.value(2).abs() <= tol
            && valsol.value(3).abs() <= tol * tol
            && valsol.value(4).abs() <= tol * tol
    }
}
