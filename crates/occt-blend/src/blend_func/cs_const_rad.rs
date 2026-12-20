// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/BlendFunc_CSConstRad.{hxx,cxx}`.

use std::f64::consts::PI;

use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_convert::ParameterisationType;
use occt_geom::Shape as GeomAbsShape;
use occt_gp::{Ax2, Circ, Dir, Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Gauss, Matrix, Vector};

use crate::blend::{BlendAppFunction, BlendCSFunction, BlendPoint};
use crate::blend_func::const_rad_inv::{set_linear_form_3, set_linear_form_4};
use crate::blend_func::corde::set_linear_form_2;
use crate::blend_func::geom_fill_circle;
use crate::blend_func::{get_minimal_weights, get_shape, next_shape, SectionShape};
use crate::error::{Error, Result};

/// Port of `BlendFunc_CSConstRad`.
#[derive(Clone)]
pub struct BlendFuncCSConstRad {
    surf: SurfaceAdaptor,
    curv: CurveAdaptor,
    guide: CurveAdaptor,
    pts: Pnt,
    ptc: Pnt,
    pt2d: Pnt2d,
    prmc: f64,
    istangent: bool,
    tgs: Vec3,
    tg2d: Vec2d,
    tgc: Vec3,
    ray: f64,
    choix: i32,
    ptgui: Pnt,
    d1gui: Vec3,
    d2gui: Vec3,
    nplan: Vec3,
    normtg: f64,
    the_d: f64,
    maxang: f64,
    minang: f64,
    my_s_shape: SectionShape,
    my_t_conv: ParameterisationType,
}

impl BlendFuncCSConstRad {
    pub fn new(surf: SurfaceAdaptor, curv: CurveAdaptor, guide: CurveAdaptor) -> Self {
        Self {
            surf,
            curv,
            guide,
            pts: Pnt::default(),
            ptc: Pnt::default(),
            pt2d: Pnt2d::new(0.0, 0.0),
            prmc: 0.0,
            istangent: true,
            tgs: Vec3::default(),
            tg2d: Vec2d::new(0.0, 0.0),
            tgc: Vec3::default(),
            ray: 0.0,
            choix: 0,
            ptgui: Pnt::default(),
            d1gui: Vec3::default(),
            d2gui: Vec3::default(),
            nplan: Vec3::default(),
            normtg: 0.0,
            the_d: 0.0,
            maxang: f64::MIN,
            minang: f64::MAX,
            my_s_shape: SectionShape::Rational,
            my_t_conv: ParameterisationType::TgtThetaOver2,
        }
    }

    pub fn set(&mut self, radius: f64, choix: i32) {
        self.choix = choix;
        self.ray = -radius.abs();
    }

    pub fn set_section_shape(&mut self, type_section: SectionShape) {
        self.my_s_shape = type_section;
    }

    pub fn section_circ(&mut self, param: f64, u: f64, v: f64, w: f64) -> (f64, f64, Circ) {
        let occt_geom::CurveD1 { p: ptgui, d1: d1gui } = self.guide.d1(param).unwrap();
        self.ptgui = ptgui;
        self.d1gui = d1gui;
        self.nplan = self.d1gui.normalized().unwrap();
        let occt_geom::SurfD1 { p: pts, d1u: d1u1, d1v: d1v1 } = self.surf.d1(u, v).unwrap();
        self.pts = pts;
        self.ptc = self.curv.value(w).unwrap();
        let ns = d1u1.crossed(&d1v1);
        let norm = self.nplan.crossed(&ns).magnitude();
        let ns = set_linear_form_2(self.nplan.dot(&ns) / norm, self.nplan, -1.0 / norm, ns);
        let center = Pnt::from_xyz(self.pts.xyz().added(ns.xyz().multiplied(self.ray)));
        let n_dir = if self.choix % 2 == 0 {
            self.nplan
        } else {
            self.nplan.reversed()
        };
        let ax2 = Ax2::new(
            center,
            Dir::from_vec(n_dir).unwrap(),
            Dir::from_vec(ns).unwrap(),
        )
        .unwrap();
        let c = Circ::new(ax2, self.ray.abs()).unwrap();
        let pfin = occt_gp::elclib::circle_parameter(c.position(), &self.ptc);
        (0.0, pfin, c)
    }

    pub fn tangent_s(&self, u: f64, v: f64) -> (Vec3, Vec3) {
        let occt_geom::SurfD1 { p: bid, d1u, d1v } = self.surf.d1(u, v).unwrap();
        let ns = d1u.crossed(&d1v);
        let nm_s = ns;
        let norm = self.nplan.crossed(&ns).magnitude();
        let ns = set_linear_form_2(self.nplan.dot(&ns) / norm, self.nplan, -1.0 / norm, ns);
        let center = Pnt::from_xyz(bid.xyz().added(ns.xyz().multiplied(self.ray)));
        let mut tg_s = self.nplan.crossed(&Vec3::from_points(&center, &bid));
        if self.choix % 2 == 1 {
            tg_s.reverse();
        }
        (tg_s, nm_s)
    }
}

impl FunctionSet for BlendFuncCSConstRad {
    fn nb_variables(&self) -> i32 {
        3
    }
    fn nb_equations(&self) -> i32 {
        3
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let occt_geom::SurfD1 { p: pts, d1u: d1u1, d1v: d1v1 } = self.surf.d1(x.value(1), x.value(2)).unwrap();
        self.pts = pts;
        self.ptc = self.curv.value(x.value(3)).unwrap();
        *f.value_mut(1) = self.nplan.xyz().dot(self.pts.xyz()) + self.the_d;
        *f.value_mut(2) = self.nplan.xyz().dot(self.ptc.xyz()) + self.the_d;

        let ns = d1u1.crossed(&d1v1);
        let norm = self.nplan.crossed(&ns).magnitude();
        let ns = set_linear_form_2(self.nplan.dot(&ns) / norm, self.nplan, -1.0 / norm, ns);
        let vref = set_linear_form_2(self.ray, ns, 1.0, Vec3::from_points(&self.ptc, &self.pts));
        *f.value_mut(3) = vref.square_magnitude() - self.ray * self.ray;
        self.pt2d = Pnt2d::new(x.value(1), x.value(2));
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncCSConstRad {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 3);
        self.values(x, &mut f, d)
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let occt_geom::SurfD2 { p: pts, d1u: d1u1, d1v: d1v1, d2u: d2u1, d2v: d2v1, d2uv: d2uv1 } = self.surf.d2(x.value(1), x.value(2)).unwrap();
        let occt_geom::CurveD1 { p: ptc, d1 } = self.curv.d1(x.value(3)).unwrap();
        self.pts = pts;
        self.ptc = ptc;

        *f.value_mut(1) = self.nplan.xyz().dot(self.pts.xyz()) + self.the_d;
        *f.value_mut(2) = self.nplan.xyz().dot(self.ptc.xyz()) + self.the_d;

        *d.value_mut(1, 1) = self.nplan.dot(&d1u1);
        *d.value_mut(1, 2) = self.nplan.dot(&d1v1);
        *d.value_mut(1, 3) = 0.0;
        *d.value_mut(2, 1) = 0.0;
        *d.value_mut(2, 2) = 0.0;
        *d.value_mut(2, 3) = self.nplan.dot(&d1);

        let ns = d1u1.crossed(&d1v1);
        let ncrossns = self.nplan.crossed(&ns);
        let norm = ncrossns.magnitude();
        let ndotns = self.nplan.dot(&ns);

        let vref_n = set_linear_form_2(ndotns, self.nplan, -1.0, ns)
            .divided(norm)
            ;
        let vref = set_linear_form_2(self.ray, vref_n, 1.0, Vec3::from_points(&self.ptc, &self.pts));
        *f.value_mut(3) = vref.square_magnitude() - self.ray * self.ray;

        let temp = d2u1.crossed(&d1v1).added(&d1u1.crossed(&d2uv1));
        let grosterme = ncrossns.dot(&self.nplan.crossed(&temp)) / norm / norm;
        let resul = set_linear_form_4(
            -self.ray / norm * (grosterme * ndotns - self.nplan.dot(&temp)),
            self.nplan,
            self.ray * grosterme / norm,
            ns,
            -self.ray / norm,
            temp,
            d1u1,
        );
        *d.value_mut(3, 1) = 2.0 * resul.dot(&vref);

        let temp = d2uv1.crossed(&d1v1).added(&d1u1.crossed(&d2v1));
        let grosterme = ncrossns.dot(&self.nplan.crossed(&temp)) / norm / norm;
        let resul = set_linear_form_4(
            -self.ray / norm * (grosterme * ndotns - self.nplan.dot(&temp)),
            self.nplan,
            self.ray * grosterme / norm,
            ns,
            -self.ray / norm,
            temp,
            d1v1,
        );
        *d.value_mut(3, 2) = 2.0 * resul.dot(&vref);
        *d.value_mut(3, 3) = -2.0 * d1.dot(&vref);
        self.pt2d = Pnt2d::new(x.value(1), x.value(2));
        true
    }
}

impl BlendAppFunction for BlendFuncCSConstRad {
    fn set_param(&mut self, param: f64) {
        let occt_geom::CurveD2 { p: pt, d1, d2 } = self.guide.d2(param).unwrap();
        self.ptgui = pt;
        self.d1gui = d1;
        self.d2gui = d2;
        self.normtg = self.d1gui.magnitude();
        self.nplan = self.d1gui.normalized().unwrap();
        self.the_d = -self.nplan.xyz().dot(self.ptgui.xyz());
    }
    fn set_bounds(&mut self, _first: f64, _last: f64) {
        panic!("NotImplemented: BlendFunc_CSConstRad::Set(First, Last)");
    }
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        *tolerance.value_mut(1) = self.surf.u_resolution(tol).unwrap_or(0.0);
        *tolerance.value_mut(2) = self.surf.v_resolution(tol).unwrap_or(0.0);
        *tolerance.value_mut(3) = self.curv.resolution(tol).unwrap_or(0.0);
    }
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        *inf_bound.value_mut(1) = self.surf.first_u_parameter();
        *inf_bound.value_mut(2) = self.surf.first_v_parameter();
        *inf_bound.value_mut(3) = self.curv.first_parameter();
        *sup_bound.value_mut(1) = self.surf.last_u_parameter();
        *sup_bound.value_mut(2) = self.surf.last_v_parameter();
        *sup_bound.value_mut(3) = self.curv.last_parameter();
        for i in 1..=2 {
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
        let mut valsol = Vector::new(1, 3);
        let mut secmember = Vector::new(1, 3);
        let mut gradsol = Matrix::new(1, 3, 1, 3);
        self.values(sol, &mut valsol, &mut gradsol);
        if valsol.value(1).abs() <= tol
            && valsol.value(2).abs() <= tol
            && valsol.value(3).abs() <= tol * tol
        {
            self.pt2d = Pnt2d::new(sol.value(1), sol.value(2));
            self.prmc = sol.value(3);
            let occt_geom::SurfD1 { p: pts, d1u: d1u1, d1v: d1v1 } = self.surf.d1(sol.value(1), sol.value(2)).unwrap();
            let occt_geom::CurveD1 { p: ptc, d1 } = self.curv.d1(sol.value(3)).unwrap();
            self.pts = pts;
            self.ptc = ptc;
            let dnplan = set_linear_form_2(
                1.0 / self.normtg,
                self.d2gui,
                -(1.0 / self.normtg) * self.nplan.dot(&self.d2gui),
                self.nplan,
            );
            let temp1 = Vec3::from_xyz(self.pts.xyz().subtracted(self.ptgui.xyz()));
            *secmember.value_mut(1) = self.normtg - dnplan.dot(&temp1);
            let temp2 = Vec3::from_xyz(self.ptc.xyz().subtracted(self.ptgui.xyz()));
            *secmember.value_mut(2) = self.normtg - dnplan.dot(&temp2);

            let ns = d1u1.crossed(&d1v1);
            let ncrossns = self.nplan.crossed(&ns);
            let ndotns = self.nplan.dot(&ns);
            let norm = ncrossns.magnitude();
            let grosterme = ncrossns.dot(&dnplan.crossed(&ns)) / norm / norm;
            let temp = set_linear_form_3(
                self.ray / norm * (dnplan.dot(&ns) - grosterme * ndotns),
                self.nplan,
                self.ray * ndotns / norm,
                dnplan,
                self.ray * grosterme / norm,
                ns,
            );
            let ns = set_linear_form_2(ndotns / norm, self.nplan, -1.0 / norm, ns);
            let resul = set_linear_form_2(self.ray, ns, 1.0, Vec3::from_points(&self.ptc, &self.pts));
            *secmember.value_mut(3) = -2.0 * temp.dot(&resul);

            self.istangent = true;
            if let Ok(resol) = Gauss::new(&gradsol, 1.0e-14) {
                if resol.is_done() {
                    let mut ans = Vector::new(1, secmember.length());
                    if resol.solve(&secmember, &mut ans).is_ok() {
                        self.tgs = set_linear_form_2(ans.value(1), d1u1, ans.value(2), d1v1);
                        self.tgc = d1.multiplied(ans.value(3));
                        self.tg2d = Vec2d::new(ans.value(1), ans.value(2));
                        self.istangent = false;
                    }
                }
            }
            let ns2 = resul.normalized().unwrap().reversed();
            let cosa = ns.dot(&ns2);
            let mut sina = self.nplan.dot(&ns.crossed(&ns2));
            if self.choix % 2 != 0 {
                sina = -sina;
            }
            let mut angle = cosa.acos();
            if sina < 0.0 {
                angle = 2.0 * PI - angle;
            }
            if angle > self.maxang {
                self.maxang = angle;
            }
            if angle < self.minang {
                self.minang = angle;
            }
            return true;
        }
        self.istangent = true;
        false
    }
    fn get_minimal_distance(&self) -> Result<f64> {
        Err(Error::NotImplemented("Blend_CSFunction::GetMinimalDistance"))
    }
    fn pnt1(&self) -> &Pnt {
        &self.pts
    }
    fn pnt2(&self) -> &Pnt {
        &self.ptc
    }
    fn is_rational(&self) -> bool {
        self.my_s_shape == SectionShape::Rational || self.my_s_shape == SectionShape::QuasiAngular
    }
    fn get_section_size(&self) -> f64 {
        self.maxang * self.ray.abs()
    }
    fn get_minimal_weight(&self, weights: &mut [f64]) {
        get_minimal_weights(
            self.my_s_shape,
            get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
            self.minang,
            self.maxang,
            weights,
        );
    }
    fn nb_intervals(&self, s: GeomAbsShape) -> i32 {
        self.curv.nb_intervals(next_shape(s)).unwrap_or(1)
    }
    fn intervals(&self, t: &mut [f64], s: GeomAbsShape) {
        if let Ok(iv) = self.curv.intervals(next_shape(s)) { let n = t.len().min(iv.len()); t[..n].copy_from_slice(&iv[..n]); }
    }
    fn get_shape(&self) -> (i32, i32, i32, i32) {
        let (np, nk, deg, _) = get_shape(self.my_s_shape, self.maxang, self.my_t_conv);
        (np, nk, deg, 1)
    }
    fn get_tolerance_uv(
        &self,
        bound_tol: f64,
        surf_tol: f64,
        angle_tol: f64,
        tol_3d: &mut Vector,
    ) {
        let low = tol_3d.lower();
        let up = tol_3d.upper();
        let tol = geom_fill_circle::get_tolerance(
            get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
            self.minang,
            self.ray.abs(),
            angle_tol,
            surf_tol,
        );
        for i in low..=up {
            *tol_3d.value_mut(i) = surf_tol;
        }
        let inner = tol.min(surf_tol);
        *tol_3d.value_mut(low + 1) = inner;
        *tol_3d.value_mut(up - 1) = inner;
        let bound = tol.min(bound_tol);
        *tol_3d.value_mut(low) = bound;
        *tol_3d.value_mut(up) = bound;
    }
    fn knots(&self, t_knots: &mut [f64]) {
        geom_fill_circle::knots(get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3, t_knots);
    }
    fn mults(&self, t_mults: &mut [i32]) {
        geom_fill_circle::mults(get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3, t_mults);
    }
    fn section_d0(
        &mut self,
        p: &BlendPoint,
        poles: &mut [Pnt],
        poles_2d: &mut [Pnt2d],
        weights: &mut [f64],
    ) {
        let prm = p.parameter();
        let upp = poles.len() - 1;
        let occt_geom::CurveD1 { p: ptgui, d1: d1gui } = self.guide.d1(prm).unwrap();
        self.ptgui = ptgui;
        self.d1gui = d1gui;
        self.nplan = self.d1gui.normalized().unwrap();
        let (u1, v1) = p.parameters_on_s().unwrap();
        let w = p.parameter_on_c().unwrap();
        let occt_geom::SurfD1 { p: pts, d1u: d1u1, d1v: d1v1 } = self.surf.d1(u1, v1).unwrap();
        self.pts = pts;
        self.ptc = self.curv.value(w).unwrap();
        poles_2d[0] = Pnt2d::new(u1, v1);
        if self.my_s_shape == SectionShape::Linear {
            poles[0] = self.pts;
            poles[upp] = self.ptc;
            weights[0] = 1.0;
            weights[upp] = 1.0;
            return;
        }
        let ns = d1u1.crossed(&d1v1);
        let norm = self.nplan.crossed(&ns).magnitude();
        let ns = set_linear_form_2(self.nplan.dot(&ns) / norm, self.nplan, -1.0 / norm, ns);
        let center = Pnt::from_xyz(self.pts.xyz().added(ns.xyz().multiplied(self.ray)));
        let ns2 = Vec3::from_points(&center, &self.ptc).normalized().unwrap();
        if self.choix % 2 != 0 {
            self.nplan.reverse();
        }
        geom_fill_circle::get_circle(
            get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
            &ns,
            &ns2,
            &self.nplan,
            &self.pts,
            &self.ptc,
            self.ray.abs(),
            &center,
            poles,
            weights,
        );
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
        let mut sol = Vector::new(1, 3);
        let mut valsol = Vector::new(1, 3);
        let mut secmember = Vector::new(1, 3);
        let mut gradsol = Matrix::new(1, 3, 1, 3);
        let prm = p.parameter();
        let upp = poles.len() - 1;

        let occt_geom::CurveD2 { p: ptgui, d1: d1gui, d2: d2gui } = self.guide.d2(prm).unwrap();
        self.ptgui = ptgui;
        self.d1gui = d1gui;
        self.d2gui = d2gui;
        self.normtg = self.d1gui.magnitude();
        self.nplan = self.d1gui.normalized().unwrap();
        let mut dnplan = set_linear_form_2(
            1.0 / self.normtg,
            self.d2gui,
            -(1.0 / self.normtg) * self.nplan.dot(&self.d2gui),
            self.nplan,
        );

        let (u1, v1) = p.parameters_on_s().unwrap();
        let w = p.parameter_on_c().unwrap();
        *sol.value_mut(1) = u1;
        *sol.value_mut(2) = v1;
        *sol.value_mut(3) = w;
        self.values(&sol, &mut valsol, &mut gradsol);

        let occt_geom::SurfD2 { p: pts, d1u: d1u1, d1v: d1v1, d2u: d2u1, d2v: d2v1, d2uv: d2uv1 } = self.surf.d2(u1, v1).unwrap();
        let occt_geom::CurveD1 { p: ptc, d1 } = self.curv.d1(w).unwrap();
        self.pts = pts;
        self.ptc = ptc;

        let temp1 = Vec3::from_xyz(self.pts.xyz().subtracted(self.ptgui.xyz()));
        *secmember.value_mut(1) = self.normtg - dnplan.dot(&temp1);
        let temp2 = Vec3::from_xyz(self.ptc.xyz().subtracted(self.ptgui.xyz()));
        *secmember.value_mut(2) = self.normtg - dnplan.dot(&temp2);

        let ns = d1u1.crossed(&d1v1);
        let ncrossns = self.nplan.crossed(&ns);
        let ndotns = self.nplan.dot(&ns);
        let norm = ncrossns.magnitude();
        let grosterme = ncrossns.dot(&dnplan.crossed(&ns)) / norm / norm;
        let mut dnw = set_linear_form_3(
            (dnplan.dot(&ns) - grosterme * ndotns) / norm,
            self.nplan,
            ndotns / norm,
            dnplan,
            grosterme / norm,
            ns,
        );
        let temp = set_linear_form_2(ndotns / norm, self.nplan, -1.0 / norm, ns);
        let resul = set_linear_form_2(self.ray, temp, 1.0, Vec3::from_points(&self.ptc, &self.pts));
        *secmember.value_mut(3) = -2.0 * self.ray * dnw.dot(&resul);

        let mut istgt = true;
        let mut ns_out = set_linear_form_2(ndotns / norm, self.nplan, -1.0 / norm, ns);
        let mut ns2 = resul.normalized().unwrap().reversed();
        let mut dn2w = Vec3::default();

        if let Ok(resol) = Gauss::new(&gradsol, 1.0e-14) {
            if resol.is_done() {
                let mut ans = Vector::new(1, secmember.length());
                    if resol.solve(&secmember, &mut ans).is_ok() {
                    secmember = ans;
                    self.tgs = set_linear_form_2(secmember.value(1), d1u1, secmember.value(2), d1v1);
                    self.tgc = d1.multiplied(secmember.value(3));

                    let temp = d2u1.crossed(&d1v1).added(&d1u1.crossed(&d2uv1));
                    let grosterme = ncrossns.dot(&self.nplan.crossed(&temp)) / norm / norm;
                    let resulu = set_linear_form_3(
                        -(grosterme * ndotns - self.nplan.dot(&temp)) / norm,
                        self.nplan,
                        grosterme / norm,
                        ns,
                        -1.0 / norm,
                        temp,
                    );
                    let temp = d2uv1.crossed(&d1v1).added(&d1u1.crossed(&d2v1));
                    let grosterme = ncrossns.dot(&self.nplan.crossed(&temp)) / norm / norm;
                    let resulv = set_linear_form_3(
                        -(grosterme * ndotns - self.nplan.dot(&temp)) / norm,
                        self.nplan,
                        grosterme / norm,
                        ns,
                        -1.0 / norm,
                        temp,
                    );
                    dnw = set_linear_form_3(
                        secmember.value(1),
                        resulu,
                        secmember.value(2),
                        resulv,
                        1.0,
                        dnw,
                    );
                    ns_out = set_linear_form_2(ndotns / norm, self.nplan, -1.0 / norm, ns);
                    let d2 = set_linear_form_3(self.ray, dnw, -1.0, self.tgc, 1.0, self.tgs)
                        .divided(resul.magnitude())
                        ;
                    ns2 = resul.normalized().unwrap().reversed();
                    dn2w = set_linear_form_2(ns2.dot(&d2), ns2, -1.0, d2);
                    istgt = false;
                }
            }
        }
        poles_2d[0] = Pnt2d::new(u1, v1);
        if !istgt {
            dp_oles_2d[0] = Vec2d::new(secmember.value(1), secmember.value(2));
        }
        if self.my_s_shape == SectionShape::Linear {
            poles[0] = self.pts;
            poles[upp] = self.ptc;
            weights[0] = 1.0;
            weights[upp] = 1.0;
            if !istgt {
                dp_oles[0] = self.tgs;
                dp_oles[upp] = self.tgc;
                d_weights[0] = 0.0;
                d_weights[upp] = 0.0;
            }
            return !istgt;
        }
        let center = Pnt::from_xyz(self.pts.xyz().added(ns_out.xyz().multiplied(self.ray)));
        let tgct = if !istgt {
            self.tgs.added(&dnw.multiplied(self.ray))
        } else {
            Vec3::default()
        };
        if self.choix % 2 != 0 {
            self.nplan.reverse();
            dnplan.reverse();
        }
        if !istgt {
            geom_fill_circle::get_circle_d1(
                get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
                &ns_out,
                &ns2,
                &dnw,
                &dn2w,
                &self.nplan,
                &dnplan,
                &self.pts,
                &self.ptc,
                &self.tgs,
                &self.tgc,
                self.ray.abs(),
                0.0,
                &center,
                &tgct,
                poles,
                dp_oles,
                weights,
                d_weights,
            )
        } else {
            geom_fill_circle::get_circle(
                get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
                &ns_out,
                &ns2,
                &self.nplan,
                &self.pts,
                &self.ptc,
                self.ray.abs(),
                &center,
                poles,
                weights,
            );
            false
        }
    }
    fn resolution(&self, _ic2d: i32, tol: f64) -> (f64, f64) {
        (self.surf.u_resolution(tol).unwrap_or(0.0), self.surf.v_resolution(tol).unwrap_or(0.0))
    }
}

impl BlendCSFunction for BlendFuncCSConstRad {
    fn point_on_s(&self) -> &Pnt {
        &self.pts
    }
    fn point_on_c(&self) -> &Pnt {
        &self.ptc
    }
    fn pnt2d(&self) -> &Pnt2d {
        &self.pt2d
    }
    fn parameter_on_c(&self) -> f64 {
        self.prmc
    }
    fn is_tangency_point(&self) -> bool {
        self.istangent
    }
    fn tangent_on_s(&self) -> Result<&Vec3> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_CSConstRad::TangentOnS"));
        }
        Ok(&self.tgs)
    }
    fn tangent_2d(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_CSConstRad::Tangent2d"));
        }
        Ok(&self.tg2d)
    }
    fn tangent_on_c(&self) -> Result<&Vec3> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_CSConstRad::TangentOnC"));
        }
        Ok(&self.tgc)
    }
    fn tangent(&self, _u: f64, _v: f64, _w: f64) -> (Vec3, Vec3, Vec3) {
        let (tgs, nms) = self.tangent_s(_u, _v);
        (tgs, self.tgc, nms)
    }
}
