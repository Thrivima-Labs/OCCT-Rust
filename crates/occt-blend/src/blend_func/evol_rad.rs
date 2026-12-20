// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/BlendFunc_EvolRad.{hxx,cxx}`.

use std::f64::consts::PI;

use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_convert::ParameterisationType;
use occt_geom::Shape as GeomAbsShape;
use occt_geomfill::law::{LawFunc, LawFunction};
use occt_gp::{Ax2, Circ, Dir, Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Gauss, Matrix, Svd, Vector};

use crate::blend::{BlendAppFunction, BlendFunction, BlendPoint};
use crate::blend_func::const_rad::{mat_add, mat_mul_vec, mat_scale, vec_add, vec_neg};
use crate::blend_func::const_rad_inv::{set_linear_form_3, set_linear_form_4};
use crate::blend_func::corde::set_linear_form_2;
use crate::blend_func::geom_fill_circle;
use crate::blend_func::tensor::BlendFuncTensor;
use crate::blend_func::{compute_d_normal, compute_normal, get_minimal_weights, get_shape, next_shape, SectionShape};
use crate::error::{Error, Result};

const EPS: f64 = 1.0e-15;

fn fusionne_intervalles(i1: &[f64], i2: &[f64]) -> Vec<f64> {
    let mut seq = Vec::with_capacity(i1.len() + i2.len());
    let mut ind1 = 0;
    let mut ind2 = 0;
    let epspar = occt_gp::precision::p_confusion() * 0.99;

    while ind1 < i1.len() && ind2 < i2.len() {
        let v1 = i1[ind1];
        let v2 = i2[ind2];
        if (v1 - v2).abs() <= epspar {
            seq.push((v1 + v2) / 2.0);
            ind1 += 1;
            ind2 += 1;
        } else if v1 < v2 {
            seq.push(v1);
            ind1 += 1;
        } else {
            seq.push(v2);
            ind2 += 1;
        }
    }
    while ind1 < i1.len() {
        seq.push(i1[ind1]);
        ind1 += 1;
    }
    while ind2 < i2.len() {
        seq.push(i2[ind2]);
        ind2 += 1;
    }
    seq
}

/// Port of `BlendFunc_EvolRad`.
#[derive(Clone)]
pub struct BlendFuncEvolRad {
    surf1: SurfaceAdaptor,
    surf2: SurfaceAdaptor,
    curv: CurveAdaptor,
    tcurv: CurveAdaptor,
    fevol: LawFunc,
    tevol: LawFunc,
    pts1: Pnt,
    pts2: Pnt,
    istangent: bool,
    tg1: Vec3,
    tg12d: Vec2d,
    tg2: Vec3,
    tg22d: Vec2d,
    param: f64,
    sg1: f64,
    sg2: f64,
    choix: i32,
    my_x_order: i32,
    my_t_order: i32,
    xval: Vector,
    tval: f64,
    e: Vector,
    dedx: Matrix,
    dedt: Vector,
    d2edx2: BlendFuncTensor,
    d2edxdt: Matrix,
    d2edt2: Vector,
    nsurf1: Vec3,
    dns1u1: Vec3,
    dns1v1: Vec3,
    nsurf2: Vec3,
    dns1u2: Vec3,
    dns1v2: Vec3,
    dn1w: Vec3,
    dn2w: Vec3,
    d2n1w: Vec3,
    d2n2w: Vec3,
    dndu1: Vec3,
    dndv1: Vec3,
    dndu2: Vec3,
    dndv2: Vec3,
    d2ndu1: Vec3,
    d2ndv1: Vec3,
    d2nduv1: Vec3,
    d2ndu2: Vec3,
    d2ndv2: Vec3,
    d2nduv2: Vec3,
    d2ndtu1: Vec3,
    d2ndtv1: Vec3,
    d2ndtu2: Vec3,
    d2ndtv2: Vec3,
    nplan: Vec3,
    dnplan: Vec3,
    d2nplan: Vec3,
    d1u1: Vec3,
    d1v1: Vec3,
    d1u2: Vec3,
    d1v2: Vec3,
    d2u1: Vec3,
    d2v1: Vec3,
    d2uv1: Vec3,
    d2u2: Vec3,
    d2v2: Vec3,
    d2uv2: Vec3,
    d1gui: Vec3,
    d2gui: Vec3,
    d3gui: Vec3,
    ptgui: Pnt,
    invnormtg: f64,
    ray: f64,
    dray: f64,
    d2ray: f64,
    maxang: f64,
    minang: f64,
    lengthmin: f64,
    lengthmax: f64,
    distmin: f64,
    my_s_shape: SectionShape,
    my_t_conv: ParameterisationType,
}

impl BlendFuncEvolRad {
    pub fn new(
        surf1: SurfaceAdaptor,
        surf2: SurfaceAdaptor,
        c: CurveAdaptor,
        law: LawFunc,
    ) -> Self {
        let tcurv = c.clone();
        let tevol = law.clone();
        let mut xval = Vector::new(1, 4);
        for i in 1..=4 {
            *xval.value_mut(i) = -9.876e100;
        }
        Self {
            surf1,
            surf2,
            curv: c,
            tcurv,
            fevol: law,
            tevol,
            pts1: Pnt::default(),
            pts2: Pnt::default(),
            istangent: true,
            tg1: Vec3::default(),
            tg12d: Vec2d::new(0.0, 0.0),
            tg2: Vec3::default(),
            tg22d: Vec2d::new(0.0, 0.0),
            param: 0.0,
            sg1: 1.0,
            sg2: 1.0,
            choix: 0,
            my_x_order: -1,
            my_t_order: -1,
            xval,
            tval: -9.876e100,
            e: Vector::new(1, 4),
            dedx: Matrix::new(1, 4, 1, 4),
            dedt: Vector::new(1, 4),
            d2edx2: BlendFuncTensor::new(4, 4, 4),
            d2edxdt: Matrix::new(1, 4, 1, 4),
            d2edt2: Vector::new(1, 4),
            nsurf1: Vec3::default(),
            dns1u1: Vec3::default(),
            dns1v1: Vec3::default(),
            nsurf2: Vec3::default(),
            dns1u2: Vec3::default(),
            dns1v2: Vec3::default(),
            dn1w: Vec3::default(),
            dn2w: Vec3::default(),
            d2n1w: Vec3::default(),
            d2n2w: Vec3::default(),
            dndu1: Vec3::default(),
            dndv1: Vec3::default(),
            dndu2: Vec3::default(),
            dndv2: Vec3::default(),
            d2ndu1: Vec3::default(),
            d2ndv1: Vec3::default(),
            d2nduv1: Vec3::default(),
            d2ndu2: Vec3::default(),
            d2ndv2: Vec3::default(),
            d2nduv2: Vec3::default(),
            d2ndtu1: Vec3::default(),
            d2ndtv1: Vec3::default(),
            d2ndtu2: Vec3::default(),
            d2ndtv2: Vec3::default(),
            nplan: Vec3::default(),
            dnplan: Vec3::default(),
            d2nplan: Vec3::default(),
            d1u1: Vec3::default(),
            d1v1: Vec3::default(),
            d1u2: Vec3::default(),
            d1v2: Vec3::default(),
            d2u1: Vec3::default(),
            d2v1: Vec3::default(),
            d2uv1: Vec3::default(),
            d2u2: Vec3::default(),
            d2v2: Vec3::default(),
            d2uv2: Vec3::default(),
            d1gui: Vec3::default(),
            d2gui: Vec3::default(),
            d3gui: Vec3::default(),
            ptgui: Pnt::default(),
            invnormtg: 0.0,
            ray: 0.0,
            dray: 0.0,
            d2ray: 0.0,
            maxang: f64::MIN,
            minang: f64::MAX,
            lengthmin: f64::MAX,
            lengthmax: f64::MIN,
            distmin: f64::MAX,
            my_s_shape: SectionShape::Rational,
            my_t_conv: ParameterisationType::TgtThetaOver2,
        }
    }

    pub fn set(&mut self, choix: i32) {
        self.choix = choix;
        match choix {
            1 | 2 => {
                self.sg1 = -1.0;
                self.sg2 = -1.0;
            }
            3 | 4 => {
                self.sg1 = 1.0;
                self.sg2 = -1.0;
            }
            5 | 6 => {
                self.sg1 = 1.0;
                self.sg2 = 1.0;
            }
            7 | 8 => {
                self.sg1 = -1.0;
                self.sg2 = 1.0;
            }
            _ => {
                self.sg1 = -1.0;
                self.sg2 = -1.0;
            }
        }
    }

    pub fn set_section_shape(&mut self, type_section: SectionShape) {
        self.my_s_shape = type_section;
    }

    pub fn section_circ(
        &mut self,
        param: f64,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
    ) -> (f64, f64, Circ) {
        let mut x = Vector::new(1, 4);
        *x.value_mut(1) = u1;
        *x.value_mut(2) = v1;
        *x.value_mut(3) = u2;
        *x.value_mut(4) = v2;
        self.compute_values(&x, 0, true, param);
        let mut ns1 = self.nsurf1;
        let mut np = self.nplan;
        let mut norm1 = self.nplan.crossed(&ns1).magnitude();
        if norm1 < EPS {
            norm1 = 1.0;
        }
        ns1 = set_linear_form_2(self.nplan.dot(&ns1) / norm1, self.nplan, -1.0 / norm1, ns1);
        let center = Pnt::from_xyz(
            self.pts1
                .xyz()
                .added(ns1.xyz().multiplied(self.sg1 * self.ray)),
        );
        if self.sg1 > 0.0 {
            ns1.reverse();
        }
        if self.choix % 2 != 0 {
            np.reverse();
        }
        let ax2 = Ax2::new(
            center,
            Dir::from_vec(np).unwrap(),
            Dir::from_vec(ns1).unwrap(),
        )
        .unwrap();
        let mut c = Circ::new(ax2, self.ray.abs()).unwrap();
        let pdeb = 0.0;
        let mut pfin = occt_gp::elclib::circle_parameter(c.position(), &self.pts2);
        if pfin > 1.5 * PI {
            np.reverse();
            let ax2 = Ax2::new(
                center,
                Dir::from_vec(np).unwrap(),
                Dir::from_vec(ns1).unwrap(),
            )
            .unwrap();
            c.set_position(ax2);
            pfin = occt_gp::elclib::circle_parameter(c.position(), &self.pts2);
        }
        if pfin < occt_gp::precision::p_confusion() {
            pfin += occt_gp::precision::p_confusion();
        }
        (pdeb, pfin, c)
    }

    pub fn compute_values(&mut self, x: &Vector, order: i32, by_param: bool, param: f64) -> bool {
        let t = if by_param { param } else { self.param };

        let mut my_x_ok = order <= self.my_x_order;
        let mut ii = 1;
        while ii <= x.length() && my_x_ok {
            my_x_ok = x.value(ii) == self.xval.value(ii);
            ii += 1;
        }
        let t_ok = t == self.tval && (order <= self.my_t_order || !by_param);
        if my_x_ok && t_ok {
            return true;
        }

        if !t_ok {
            self.tval = t;
            self.my_t_order = if by_param { order } else { 0 };
            match self.my_t_order {
                0 => {
                    let occt_geom::CurveD1 { p: pt, d1 } = self.tcurv.d1(t).unwrap();
                    self.ptgui = pt;
                    self.d1gui = d1;
                    self.nplan = self.d1gui.normalized().unwrap();
                    self.ray = self.tevol.value(t).unwrap();
                }
                1 => {
                    let occt_geom::CurveD2 { p: pt, d1, d2 } = self.tcurv.d2(t).unwrap();
                    self.ptgui = pt;
                    self.d1gui = d1;
                    self.d2gui = d2;
                    self.nplan = self.d1gui.normalized().unwrap();
                    self.invnormtg = 1.0 / self.d1gui.magnitude();
                    self.dnplan = set_linear_form_2(
                        self.invnormtg,
                        self.d2gui,
                        -self.invnormtg * self.nplan.dot(&self.d2gui),
                        self.nplan,
                    );
                    let (r, dr) = self.tevol.d1(t).unwrap();
                    self.ray = r;
                    self.dray = dr;
                }
                2 => {
                    let occt_geom::CurveD3 { p: pt, d1, d2, d3 } = self.tcurv.d3(t).unwrap();
                    self.ptgui = pt;
                    self.d1gui = d1;
                    self.d2gui = d2;
                    self.d3gui = d3;
                    self.nplan = self.d1gui.normalized().unwrap();
                    self.invnormtg = 1.0 / self.d1gui.magnitude();
                    self.dnplan = set_linear_form_2(
                        self.invnormtg,
                        self.d2gui,
                        -self.invnormtg * self.nplan.dot(&self.d2gui),
                        self.nplan,
                    );
                    let dinvnormtg =
                        -self.nplan.dot(&self.d2gui) * self.invnormtg * self.invnormtg;
                    let d2np_tmp =
                        set_linear_form_2(self.invnormtg, self.d3gui, dinvnormtg, self.d2gui);
                    let aux = dinvnormtg * self.nplan.dot(&self.d2gui)
                        + self.invnormtg * (self.dnplan.dot(&self.d2gui) + self.nplan.dot(&self.d3gui));
                    self.d2nplan = set_linear_form_4(
                        -self.invnormtg * self.nplan.dot(&self.d2gui),
                        self.dnplan,
                        -aux,
                        self.nplan,
                        1.0,
                        d2np_tmp,
                        Vec3::default(),
                    );
                    let (r, dr, d2r) = self.tevol.d2(t).unwrap();
                    self.ray = r;
                    self.dray = dr;
                    self.d2ray = d2r;
                }
                _ => return false,
            }
        }

        let mut d3u1 = Vec3::default();
        let mut d3v1 = Vec3::default();
        let mut d3uuv1 = Vec3::default();
        let mut d3uvv1 = Vec3::default();
        let mut d3u2 = Vec3::default();
        let mut d3v2 = Vec3::default();
        let mut d3uuv2 = Vec3::default();
        let mut d3uvv2 = Vec3::default();
        let need_d3 = order == 2 && !my_x_ok;

        if !my_x_ok || need_d3 {
            self.xval = x.clone();
            self.my_x_order = order;
            match self.my_x_order {
                0 => {
                    let r1 = self.surf1.d1(x.value(1), x.value(2)).unwrap();
                    self.pts1 = r1.p; self.d1u1 = r1.d1u; self.d1v1 = r1.d1v;
                    self.nsurf1 = self.d1u1.crossed(&self.d1v1);
                    let r2 = self.surf2.d1(x.value(3), x.value(4)).unwrap();
                    self.pts2 = r2.p; self.d1u2 = r2.d1u; self.d1v2 = r2.d1v;
                    self.nsurf2 = self.d1u2.crossed(&self.d1v2);
                }
                1 => {
                    let r1 = self.surf1.d2(x.value(1), x.value(2)).unwrap();
                    self.pts1 = r1.p; self.d1u1 = r1.d1u; self.d1v1 = r1.d1v;
                    self.d2u1 = r1.d2u; self.d2v1 = r1.d2v; self.d2uv1 = r1.d2uv;
                    self.nsurf1 = self.d1u1.crossed(&self.d1v1);
                    self.dns1u1 = self.d2u1.crossed(&self.d1v1).added(&self.d1u1.crossed(&self.d2uv1));
                    self.dns1v1 = self.d2uv1.crossed(&self.d1v1).added(&self.d1u1.crossed(&self.d2v1));

                    let r2 = self.surf2.d2(x.value(3), x.value(4)).unwrap();
                    self.pts2 = r2.p; self.d1u2 = r2.d1u; self.d1v2 = r2.d1v;
                    self.d2u2 = r2.d2u; self.d2v2 = r2.d2v; self.d2uv2 = r2.d2uv;
                    self.nsurf2 = self.d1u2.crossed(&self.d1v2);
                    self.dns1u2 = self.d2u2.crossed(&self.d1v2).added(&self.d1u2.crossed(&self.d2uv2));
                    self.dns1v2 = self.d2uv2.crossed(&self.d1v2).added(&self.d1u2.crossed(&self.d2v2));
                }
                2 => {
                    let r1 = self.surf1.d3(x.value(1), x.value(2)).unwrap();
                    self.pts1 = r1.p; self.d1u1 = r1.d1u; self.d1v1 = r1.d1v;
                    self.d2u1 = r1.d2u; self.d2v1 = r1.d2v; self.d2uv1 = r1.d2uv;
                    d3u1 = r1.d3u; d3v1 = r1.d3v; d3uuv1 = r1.d3uuv; d3uvv1 = r1.d3uvv;
                    self.nsurf1 = self.d1u1.crossed(&self.d1v1);
                    self.dns1u1 = self.d2u1.crossed(&self.d1v1).added(&self.d1u1.crossed(&self.d2uv1));
                    self.dns1v1 = self.d2uv1.crossed(&self.d1v1).added(&self.d1u1.crossed(&self.d2v1));

                    let r2 = self.surf2.d3(x.value(3), x.value(4)).unwrap();
                    self.pts2 = r2.p; self.d1u2 = r2.d1u; self.d1v2 = r2.d1v;
                    self.d2u2 = r2.d2u; self.d2v2 = r2.d2v; self.d2uv2 = r2.d2uv;
                    d3u2 = r2.d3u; d3v2 = r2.d3v; d3uuv2 = r2.d3uuv; d3uvv2 = r2.d3uvv;
                    self.nsurf2 = self.d1u2.crossed(&self.d1v2);
                    self.dns1u2 = self.d2u2.crossed(&self.d1v2).added(&self.d1u2.crossed(&self.d2uv2));
                    self.dns1v2 = self.d2uv2.crossed(&self.d1v2).added(&self.d1u2.crossed(&self.d2v2));
                }
                _ => return false,
            }

            if self.nsurf1.magnitude() < EPS {
                let p = Pnt2d::new(x.value(1), x.value(2));
                if order == 0 {
                    if let Some(n) = compute_normal(&self.surf1, &p) {
                        self.nsurf1 = n;
                    }
                } else if let Some((n, du, dv)) = compute_d_normal(&self.surf1, &p) {
                    self.nsurf1 = n;
                    self.dns1u1 = du;
                    self.dns1v1 = dv;
                }
            }
            if self.nsurf2.magnitude() < EPS {
                let p = Pnt2d::new(x.value(3), x.value(4));
                if order == 0 {
                    if let Some(n) = compute_normal(&self.surf2, &p) {
                        self.nsurf2 = n;
                    }
                } else if let Some((n, du, dv)) = compute_d_normal(&self.surf2, &p) {
                    self.nsurf2 = n;
                    self.dns1u2 = du;
                    self.dns1v2 = dv;
                }
            }
        }

        // Order 0
        let ray1 = self.sg1 * self.ray;
        let ray2 = self.sg2 * self.ray;
        let the_d = -self.nplan.xyz().dot(self.ptgui.xyz());
        *self.e.value_mut(1) =
            (self.nplan.x() * (self.pts1.x() + self.pts2.x())
                + self.nplan.y() * (self.pts1.y() + self.pts2.y())
                + self.nplan.z() * (self.pts1.z() + self.pts2.z()))
                / 2.0
                + the_d;

        let ncrossns1 = self.nplan.crossed(&self.nsurf1);
        let ncrossns2 = self.nplan.crossed(&self.nsurf2);
        let mut invnorm1 = ncrossns1.magnitude();
        let mut invnorm2 = ncrossns2.magnitude();
        invnorm1 = if invnorm1 > EPS { 1.0 / invnorm1 } else { 1.0 };
        invnorm2 = if invnorm2 > EPS { 1.0 / invnorm2 } else { 1.0 };

        let ndotns1 = self.nplan.dot(&self.nsurf1);
        let ndotns2 = self.nplan.dot(&self.nsurf2);

        let mut n1 = set_linear_form_2(ndotns1, self.nplan, -1.0, self.nsurf1);
        n1.multiply(invnorm1);
        let mut n2 = set_linear_form_2(ndotns2, self.nplan, -1.0, self.nsurf2);
        n2.multiply(invnorm2);

        let resul = set_linear_form_3(
            ray1,
            n1,
            -ray2,
            n2,
            1.0,
            Vec3::from_points(&self.pts2, &self.pts1),
        );
        *self.e.value_mut(2) = resul.x();
        *self.e.value_mut(3) = resul.y();
        *self.e.value_mut(4) = resul.z();

        if order >= 1 {
            *self.dedx.value_mut(1, 1) = self.nplan.dot(&self.d1u1) / 2.0;
            *self.dedx.value_mut(1, 2) = self.nplan.dot(&self.d1v1) / 2.0;
            *self.dedx.value_mut(1, 3) = self.nplan.dot(&self.d1u2) / 2.0;
            *self.dedx.value_mut(1, 4) = self.nplan.dot(&self.d1v2) / 2.0;

            let cube1 = invnorm1 * invnorm1 * invnorm1;
            let grosterme = -ncrossns1.dot(&self.nplan.crossed(&self.dns1u1)) * cube1;
            self.dndu1 = set_linear_form_3(
                grosterme * ndotns1 + invnorm1 * self.nplan.dot(&self.dns1u1),
                self.nplan,
                -grosterme,
                self.nsurf1,
                -invnorm1,
                self.dns1u1,
            );
            let resul = set_linear_form_2(ray1, self.dndu1, 1.0, self.d1u1);
            *self.dedx.value_mut(2, 1) = resul.x();
            *self.dedx.value_mut(3, 1) = resul.y();
            *self.dedx.value_mut(4, 1) = resul.z();

            let grosterme = -ncrossns1.dot(&self.nplan.crossed(&self.dns1v1)) * cube1;
            self.dndv1 = set_linear_form_3(
                grosterme * ndotns1 + invnorm1 * self.nplan.dot(&self.dns1v1),
                self.nplan,
                -grosterme,
                self.nsurf1,
                -invnorm1,
                self.dns1v1,
            );
            let resul = set_linear_form_2(ray1, self.dndv1, 1.0, self.d1v1);
            *self.dedx.value_mut(2, 2) = resul.x();
            *self.dedx.value_mut(3, 2) = resul.y();
            *self.dedx.value_mut(4, 2) = resul.z();

            let cube2 = invnorm2 * invnorm2 * invnorm2;
            let grosterme = -ncrossns2.dot(&self.nplan.crossed(&self.dns1u2)) * cube2;
            self.dndu2 = set_linear_form_3(
                grosterme * ndotns2 + invnorm2 * self.nplan.dot(&self.dns1u2),
                self.nplan,
                -grosterme,
                self.nsurf2,
                -invnorm2,
                self.dns1u2,
            );
            let resul = set_linear_form_2(-ray2, self.dndu2, -1.0, self.d1u2);
            *self.dedx.value_mut(2, 3) = resul.x();
            *self.dedx.value_mut(3, 3) = resul.y();
            *self.dedx.value_mut(4, 3) = resul.z();

            let grosterme = -ncrossns2.dot(&self.nplan.crossed(&self.dns1v2)) * cube2;
            self.dndv2 = set_linear_form_3(
                grosterme * ndotns2 + invnorm2 * self.nplan.dot(&self.dns1v2),
                self.nplan,
                -grosterme,
                self.nsurf2,
                -invnorm2,
                self.dns1v2,
            );
            let resul = set_linear_form_2(-ray2, self.dndv2, -1.0, self.d1v2);
            *self.dedx.value_mut(2, 4) = resul.x();
            *self.dedx.value_mut(3, 4) = resul.y();
            *self.dedx.value_mut(4, 4) = resul.z();

            if by_param {
                let temp = Vec3::from_xyz(
                    self.pts1
                        .xyz()
                        .added(self.pts2.xyz())
                        .divided(2.0)
                        
                        .subtracted(self.ptgui.xyz()),
                );
                let grosterme =
                    ncrossns1.dot(&self.dnplan.crossed(&self.nsurf1)) * invnorm1 * invnorm1;
                self.dn1w = set_linear_form_3(
                    (self.dnplan.dot(&self.nsurf1) - grosterme * ndotns1) * invnorm1,
                    self.nplan,
                    ndotns1 * invnorm1,
                    self.dnplan,
                    grosterme * invnorm1,
                    self.nsurf1,
                );
                let grosterme =
                    ncrossns2.dot(&self.dnplan.crossed(&self.nsurf2)) * invnorm2 * invnorm2;
                self.dn2w = set_linear_form_3(
                    (self.dnplan.dot(&self.nsurf2) - grosterme * ndotns2) * invnorm2,
                    self.nplan,
                    ndotns2 * invnorm2,
                    self.dnplan,
                    grosterme * invnorm2,
                    self.nsurf2,
                );
                *self.dedt.value_mut(1) = self.dnplan.dot(&temp) - 1.0 / self.invnormtg;
                let temp2 = set_linear_form_2(ray2, self.dn2w, self.sg2 * self.dray, n2);
                let resul = set_linear_form_3(ray1, self.dn1w, self.sg1 * self.dray, n1, -1.0, temp2);
                *self.dedt.value_mut(2) = resul.x();
                *self.dedt.value_mut(3) = resul.y();
                *self.dedt.value_mut(4) = resul.z();
            }

            if order == 2 {
                self.d2edx2.init(0.0);
                self.d2edx2.set_value(1, 1, 1, self.nplan.dot(&self.d2u1) / 2.0);
                let v = self.nplan.dot(&self.d2uv1) / 2.0;
                self.d2edx2.set_value(1, 2, 1, v);
                self.d2edx2.set_value(1, 1, 2, v);
                self.d2edx2.set_value(1, 2, 2, self.nplan.dot(&self.d2v1) / 2.0);
                self.d2edx2.set_value(1, 3, 3, self.nplan.dot(&self.d2u2) / 2.0);
                let v = self.nplan.dot(&self.d2uv2) / 2.0;
                self.d2edx2.set_value(1, 4, 3, v);
                self.d2edx2.set_value(1, 3, 4, v);
                self.d2edx2.set_value(1, 4, 4, self.nplan.dot(&self.d2v2) / 2.0);

                // Surface 1
                let carre = invnorm1 * invnorm1;
                let cube = carre * invnorm1;
                let d2ns1u1 = set_linear_form_3(
                    1.0,
                    d3u1.crossed(&self.d1v1),
                    2.0,
                    self.d2u1.crossed(&self.d2uv1),
                    1.0,
                    self.d1u1.crossed(&d3uuv1),
                );
                let d_prim = ncrossns1.dot(&self.nplan.crossed(&self.dns1u1));
                let smallterm = -2.0 * d_prim * cube;
                let d_secn = ncrossns1.dot(&self.nplan.crossed(&d2ns1u1))
                    + self.nplan.crossed(&self.dns1u1).square_magnitude();
                let grosterme = (3.0 * d_prim * d_prim * carre - d_secn) * cube;
                let temp = set_linear_form_2(grosterme * ndotns1, self.nplan, -grosterme, self.nsurf1);
                let p1 = self.nplan.dot(&self.dns1u1);
                let p2 = self.nplan.dot(&d2ns1u1);
                self.d2ndu1 = set_linear_form_3(
                    invnorm1 * p2 + smallterm * p1,
                    self.nplan,
                    -smallterm,
                    self.dns1u1,
                    -invnorm1,
                    d2ns1u1,
                )
                .added(&temp);
                let resul = set_linear_form_2(ray1, self.d2ndu1, 1.0, self.d2u1);
                self.d2edx2.set_value(2, 1, 1, resul.x());
                self.d2edx2.set_value(3, 1, 1, resul.y());
                self.d2edx2.set_value(4, 1, 1, resul.z());

                let d2ns1uv1 = d3uuv1
                    .crossed(&self.d1v1)
                    .added(&self.d2u1.crossed(&self.d2v1))
                    .added(&self.d1u1.crossed(&d3uvv1));
                let mut uterm = ncrossns1.dot(&self.nplan.crossed(&self.dns1u1));
                let mut vterm = ncrossns1.dot(&self.nplan.crossed(&self.dns1v1));
                let d_secn = self.nplan.crossed(&self.dns1v1).dot(&self.nplan.crossed(&self.dns1u1))
                    + ncrossns1.dot(&self.nplan.crossed(&d2ns1uv1));
                let grosterme = (3.0 * uterm * vterm * carre - d_secn) * cube;
                uterm *= -cube;
                vterm *= -cube;
                let p1 = self.nplan.dot(&self.dns1u1);
                let p2 = self.nplan.dot(&self.dns1v1);
                let temp = set_linear_form_3(
                    grosterme * ndotns1,
                    self.nplan,
                    -grosterme,
                    self.nsurf1,
                    -invnorm1,
                    d2ns1uv1,
                );
                self.d2nduv1 = set_linear_form_3(
                    invnorm1 * self.nplan.dot(&d2ns1uv1) + uterm * p2 + vterm * p1,
                    self.nplan,
                    -uterm,
                    self.dns1v1,
                    -vterm,
                    self.dns1u1,
                )
                .added(&temp);
                let resul = set_linear_form_2(ray1, self.d2nduv1, 1.0, self.d2uv1);
                self.d2edx2.set_value(2, 2, 1, resul.x());
                self.d2edx2.set_value(2, 1, 2, resul.x());
                self.d2edx2.set_value(3, 2, 1, resul.y());
                self.d2edx2.set_value(3, 1, 2, resul.y());
                self.d2edx2.set_value(4, 2, 1, resul.z());
                self.d2edx2.set_value(4, 1, 2, resul.z());

                let d2ns1v1 = set_linear_form_3(
                    1.0,
                    self.d1u1.crossed(&d3v1),
                    2.0,
                    self.d2uv1.crossed(&self.d2v1),
                    1.0,
                    d3uvv1.crossed(&self.d1v1),
                );
                let d_prim = ncrossns1.dot(&self.nplan.crossed(&self.dns1v1));
                let smallterm = -2.0 * d_prim * cube;
                let d_secn = ncrossns1.dot(&self.nplan.crossed(&d2ns1v1))
                    + self.nplan.crossed(&self.dns1v1).square_magnitude();
                let grosterme = (3.0 * d_prim * d_prim * carre - d_secn) * cube;
                let p1 = self.nplan.dot(&self.dns1v1);
                let p2 = self.nplan.dot(&d2ns1v1);
                let temp = set_linear_form_2(grosterme * ndotns1, self.nplan, -grosterme, self.nsurf1);
                self.d2ndv1 = set_linear_form_3(
                    invnorm1 * p2 + smallterm * p1,
                    self.nplan,
                    -smallterm,
                    self.dns1v1,
                    -invnorm1,
                    d2ns1v1,
                )
                .added(&temp);
                let resul = set_linear_form_2(ray1, self.d2ndv1, 1.0, self.d2v1);
                self.d2edx2.set_value(2, 2, 2, resul.x());
                self.d2edx2.set_value(3, 2, 2, resul.y());
                self.d2edx2.set_value(4, 2, 2, resul.z());

                // Surface 2
                let carre = invnorm2 * invnorm2;
                let cube = carre * invnorm2;
                let d2ns1u2 = set_linear_form_3(
                    1.0,
                    d3u2.crossed(&self.d1v2),
                    2.0,
                    self.d2u2.crossed(&self.d2uv2),
                    1.0,
                    self.d1u2.crossed(&d3uuv2),
                );
                let d_prim = ncrossns2.dot(&self.nplan.crossed(&self.dns1u2));
                let smallterm = -2.0 * d_prim * cube;
                let d_secn = ncrossns2.dot(&self.nplan.crossed(&d2ns1u2))
                    + self.nplan.crossed(&self.dns1u2).square_magnitude();
                let grosterme = (3.0 * d_prim * d_prim * carre - d_secn) * cube;
                let temp = set_linear_form_2(grosterme * ndotns2, self.nplan, -grosterme, self.nsurf2);
                let p1 = self.nplan.dot(&self.dns1u2);
                let p2 = self.nplan.dot(&d2ns1u2);
                self.d2ndu2 = set_linear_form_3(
                    invnorm2 * p2 + smallterm * p1,
                    self.nplan,
                    -smallterm,
                    self.dns1u2,
                    -invnorm2,
                    d2ns1u2,
                )
                .added(&temp);
                let resul = set_linear_form_2(-ray2, self.d2ndu2, -1.0, self.d2u2);
                self.d2edx2.set_value(2, 3, 3, resul.x());
                self.d2edx2.set_value(3, 3, 3, resul.y());
                self.d2edx2.set_value(4, 3, 3, resul.z());

                let d2ns1uv2 = d3uuv2
                    .crossed(&self.d1v2)
                    .added(&self.d2u2.crossed(&self.d2v2))
                    .added(&self.d1u2.crossed(&d3uvv2));
                let mut uterm = ncrossns2.dot(&self.nplan.crossed(&self.dns1u2));
                let mut vterm = ncrossns2.dot(&self.nplan.crossed(&self.dns1v2));
                let d_secn = self.nplan.crossed(&self.dns1v2).dot(&self.nplan.crossed(&self.dns1u2))
                    + ncrossns2.dot(&self.nplan.crossed(&d2ns1uv2));
                let grosterme = (3.0 * uterm * vterm * carre - d_secn) * cube;
                uterm *= -cube;
                vterm *= -cube;
                let p1 = self.nplan.dot(&self.dns1u2);
                let p2 = self.nplan.dot(&self.dns1v2);
                let temp = set_linear_form_3(
                    grosterme * ndotns2,
                    self.nplan,
                    -grosterme,
                    self.nsurf2,
                    -invnorm2,
                    d2ns1uv2,
                );
                self.d2nduv2 = set_linear_form_3(
                    invnorm2 * self.nplan.dot(&d2ns1uv2) + uterm * p2 + vterm * p1,
                    self.nplan,
                    -uterm,
                    self.dns1v2,
                    -vterm,
                    self.dns1u2,
                )
                .added(&temp);
                let resul = set_linear_form_2(-ray2, self.d2nduv2, -1.0, self.d2uv2);
                self.d2edx2.set_value(2, 4, 3, resul.x());
                self.d2edx2.set_value(2, 3, 4, resul.x());
                self.d2edx2.set_value(3, 4, 3, resul.y());
                self.d2edx2.set_value(3, 3, 4, resul.y());
                self.d2edx2.set_value(4, 4, 3, resul.z());
                self.d2edx2.set_value(4, 3, 4, resul.z());

                let d2ns1v2 = set_linear_form_3(
                    1.0,
                    self.d1u2.crossed(&d3v2),
                    2.0,
                    self.d2uv2.crossed(&self.d2v2),
                    1.0,
                    d3uvv2.crossed(&self.d1v2),
                );
                let d_prim = ncrossns2.dot(&self.nplan.crossed(&self.dns1v2));
                let smallterm = -2.0 * d_prim * cube;
                let d_secn = ncrossns2.dot(&self.nplan.crossed(&d2ns1v2))
                    + self.nplan.crossed(&self.dns1v2).square_magnitude();
                let grosterme = (3.0 * d_prim * d_prim * carre - d_secn) * cube;
                let p1 = self.nplan.dot(&self.dns1v2);
                let p2 = self.nplan.dot(&d2ns1v2);
                let temp = set_linear_form_2(grosterme * ndotns2, self.nplan, -grosterme, self.nsurf2);
                self.d2ndv2 = set_linear_form_3(
                    invnorm2 * p2 + smallterm * p1,
                    self.nplan,
                    -smallterm,
                    self.dns1v2,
                    -invnorm2,
                    d2ns1v2,
                )
                .added(&temp);
                let resul = set_linear_form_2(-ray2, self.d2ndv2, -1.0, self.d2v2);
                self.d2edx2.set_value(2, 4, 4, resul.x());
                self.d2edx2.set_value(3, 4, 4, resul.y());
                self.d2edx2.set_value(4, 4, 4, resul.z());

                if by_param {
                    *self.d2edxdt.value_mut(1, 1) = self.dnplan.dot(&self.d1u1) / 2.0;
                    *self.d2edxdt.value_mut(1, 2) = self.dnplan.dot(&self.d1v1) / 2.0;
                    *self.d2edxdt.value_mut(1, 3) = self.dnplan.dot(&self.d1u2) / 2.0;
                    *self.d2edxdt.value_mut(1, 4) = self.dnplan.dot(&self.d1v2) / 2.0;

                    let carre = invnorm1 * invnorm1;
                    let cube = carre * invnorm1;
                    let tterm = ncrossns1.dot(&self.dnplan.crossed(&self.nsurf1));
                    let smallterm = -tterm * cube;
                    let uterm_raw = ncrossns1.dot(&self.nplan.crossed(&self.dns1u1));
                    let d_secn = self.nplan.crossed(&self.dns1u1).dot(&self.dnplan.crossed(&self.nsurf1))
                        + ncrossns1.dot(&self.dnplan.crossed(&self.dns1u1));
                    let grosterme = (3.0 * uterm_raw * tterm * carre - d_secn) * cube;
                    let uterm = -uterm_raw * cube;
                    let p1 = self.dnplan.dot(&self.nsurf1);
                    let p2 = self.nplan.dot(&self.dns1u1);
                    let p12 = self.dnplan.dot(&self.dns1u1);
                    self.d2ndtu1 = set_linear_form_3(
                        invnorm1 * p12 + smallterm * p2 + uterm * p1 + grosterme * ndotns1,
                        self.nplan,
                        invnorm1 * p2 + uterm * ndotns1,
                        self.dnplan,
                        -smallterm,
                        self.dns1u1,
                    )
                    .subtracted(&self.nsurf1.multiplied(grosterme));
                    let resul = set_linear_form_2(ray1, self.d2ndtu1, self.sg1 * self.dray, self.dndu1);
                    *self.d2edxdt.value_mut(2, 1) = resul.x();
                    *self.d2edxdt.value_mut(3, 1) = resul.y();
                    *self.d2edxdt.value_mut(4, 1) = resul.z();

                    let uterm_raw = ncrossns1.dot(&self.nplan.crossed(&self.dns1v1));
                    let d_secn = self.nplan.crossed(&self.dns1v1).dot(&self.dnplan.crossed(&self.nsurf1))
                        + ncrossns1.dot(&self.dnplan.crossed(&self.dns1v1));
                    let grosterme = (3.0 * uterm_raw * tterm * carre - d_secn) * cube;
                    let uterm = -uterm_raw * cube;
                    let p2 = self.nplan.dot(&self.dns1v1);
                    let p12 = self.dnplan.dot(&self.dns1v1);
                    self.d2ndtv1 = set_linear_form_3(
                        invnorm1 * p12 + uterm * p1 + smallterm * p2 + grosterme * ndotns1,
                        self.nplan,
                        invnorm1 * p2 + uterm * ndotns1,
                        self.dnplan,
                        -smallterm,
                        self.dns1v1,
                    )
                    .subtracted(&self.nsurf1.multiplied(grosterme));
                    let resul = set_linear_form_2(ray1, self.d2ndtv1, self.sg1 * self.dray, self.dndv1);
                    *self.d2edxdt.value_mut(2, 2) = resul.x();
                    *self.d2edxdt.value_mut(3, 2) = resul.y();
                    *self.d2edxdt.value_mut(4, 2) = resul.z();

                    let carre = invnorm2 * invnorm2;
                    let cube = carre * invnorm2;
                    let tterm = ncrossns2.dot(&self.dnplan.crossed(&self.nsurf2));
                    let smallterm = -tterm * cube;
                    let uterm_raw = ncrossns2.dot(&self.nplan.crossed(&self.dns1u2));
                    let d_secn = self.nplan.crossed(&self.dns1u2).dot(&self.dnplan.crossed(&self.nsurf2))
                        + ncrossns2.dot(&self.dnplan.crossed(&self.dns1u2));
                    let grosterme = (3.0 * uterm_raw * tterm * carre - d_secn) * cube;
                    let uterm = -uterm_raw * cube;
                    let p1 = self.dnplan.dot(&self.nsurf2);
                    let p2 = self.nplan.dot(&self.dns1u2);
                    let p12 = self.dnplan.dot(&self.dns1u2);
                    self.d2ndtu2 = set_linear_form_3(
                        invnorm2 * p12 + smallterm * p2 + uterm * p1 + grosterme * ndotns2,
                        self.nplan,
                        invnorm2 * p2 + uterm * ndotns2,
                        self.dnplan,
                        -smallterm,
                        self.dns1u2,
                    )
                    .subtracted(&self.nsurf2.multiplied(grosterme));
                    let resul = set_linear_form_2(-ray2, self.d2ndtu2, -self.sg2 * self.dray, self.dndu2);
                    *self.d2edxdt.value_mut(2, 3) = resul.x();
                    *self.d2edxdt.value_mut(3, 3) = resul.y();
                    *self.d2edxdt.value_mut(4, 3) = resul.z();

                    let uterm_raw = ncrossns2.dot(&self.nplan.crossed(&self.dns1v2));
                    let d_secn = self.nplan.crossed(&self.dns1v2).dot(&self.dnplan.crossed(&self.nsurf2))
                        + ncrossns2.dot(&self.dnplan.crossed(&self.dns1v2));
                    let grosterme = (3.0 * uterm_raw * tterm * carre - d_secn) * cube;
                    let uterm = -uterm_raw * cube;
                    let p2 = self.nplan.dot(&self.dns1v2);
                    let p12 = self.dnplan.dot(&self.dns1v2);
                    self.d2ndtv2 = set_linear_form_3(
                        invnorm2 * p12 + smallterm * p2 + uterm * p1 + grosterme * ndotns2,
                        self.nplan,
                        invnorm2 * p2 + uterm * ndotns2,
                        self.dnplan,
                        -smallterm,
                        self.dns1v2,
                    )
                    .subtracted(&self.nsurf2.multiplied(grosterme));
                    let resul = set_linear_form_2(-ray2, self.d2ndtv2, -self.sg2 * self.dray, self.dndv2);
                    *self.d2edxdt.value_mut(2, 4) = resul.x();
                    *self.d2edxdt.value_mut(3, 4) = resul.y();
                    *self.d2edxdt.value_mut(4, 4) = resul.z();

                    // Double derivation on t
                    let carre = invnorm1 * invnorm1;
                    let cube = carre * invnorm1;
                    let d_prim = ncrossns1.dot(&self.dnplan.crossed(&self.nsurf1));
                    let smallterm = -2.0 * d_prim * cube;
                    let d_secn = self.dnplan.crossed(&self.nsurf1).square_magnitude()
                        + ncrossns1.dot(&self.d2nplan.crossed(&self.nsurf1));
                    let grosterme = (3.0 * d_prim * d_prim * carre - d_secn) * cube;
                    let p1 = self.dnplan.dot(&self.nsurf1);
                    let p2 = self.d2nplan.dot(&self.nsurf1);
                    let temp = set_linear_form_2(grosterme * ndotns1, self.nplan, -grosterme, self.nsurf1);
                    self.d2n1w = set_linear_form_3(
                        smallterm * p1 + invnorm1 * p2,
                        self.nplan,
                        smallterm * ndotns1 + 2.0 * invnorm1 * p1,
                        self.dnplan,
                        ndotns1 * invnorm1,
                        self.d2nplan,
                    )
                    .added(&temp);

                    let carre = invnorm2 * invnorm2;
                    let cube = carre * invnorm2;
                    let d_prim = ncrossns2.dot(&self.dnplan.crossed(&self.nsurf2));
                    let smallterm = -2.0 * d_prim * cube;
                    let d_secn = self.dnplan.crossed(&self.nsurf2).square_magnitude()
                        + ncrossns2.dot(&self.d2nplan.crossed(&self.nsurf2));
                    let grosterme = (3.0 * d_prim * d_prim * carre - d_secn) * cube;
                    let p1 = self.dnplan.dot(&self.nsurf2);
                    let p2 = self.d2nplan.dot(&self.nsurf2);
                    let temp = set_linear_form_2(grosterme * ndotns2, self.nplan, -grosterme, self.nsurf2);
                    self.d2n2w = set_linear_form_3(
                        smallterm * p1 + invnorm2 * p2,
                        self.nplan,
                        smallterm * ndotns2 + 2.0 * invnorm2 * p1,
                        self.dnplan,
                        ndotns2 * invnorm2,
                        self.d2nplan,
                    )
                    .added(&temp);

                    let temp = Vec3::from_xyz(
                        self.pts1
                            .xyz()
                            .added(self.pts2.xyz())
                            .divided(2.0)
                            
                            .subtracted(self.ptgui.xyz()),
                    );
                    *self.d2edt2.value_mut(1) =
                        self.d2nplan.dot(&temp)
                            - 2.0 * self.dnplan.dot(&self.d1gui)
                            - self.nplan.dot(&self.d2gui);
                    let r1 = set_linear_form_3(
                        ray1,
                        self.d2n1w,
                        2.0 * self.sg1 * self.dray,
                        self.dn1w,
                        self.sg1 * self.d2ray,
                        n1,
                    );
                    let r2 = set_linear_form_3(
                        ray2,
                        self.d2n2w,
                        2.0 * self.sg2 * self.dray,
                        self.dn2w,
                        self.sg2 * self.d2ray,
                        n2,
                    );
                    let resul = r1.subtracted(&r2);
                    *self.d2edt2.value_mut(2) = resul.x();
                    *self.d2edt2.value_mut(3) = resul.y();
                    *self.d2edt2.value_mut(4) = resul.z();
                }
            }
        }
        true
    }
}

impl FunctionSet for BlendFuncEvolRad {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let ok = self.compute_values(x, 0, false, 0.0);
        *f = self.e.clone();
        ok
    }
}

impl FunctionSetWithDerivatives for BlendFuncEvolRad {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let ok = self.compute_values(x, 1, false, 0.0);
        *d = self.dedx.clone();
        ok
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let ok = self.compute_values(x, 1, false, 0.0);
        *f = self.e.clone();
        *d = self.dedx.clone();
        ok
    }
}

impl BlendAppFunction for BlendFuncEvolRad {
    fn set_param(&mut self, param: f64) {
        self.param = param;
    }
    fn set_bounds(&mut self, first: f64, last: f64) {
        if let Ok(t) = self.curv.trim(first, last, 1.0e-12) {
            self.tcurv = t;
        }
        if let Ok(tl) = self.fevol.trim(first, last, 1.0e-12) {
            self.tevol = tl;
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
        let param = self.param;
        let ok = self.compute_values(sol, 1, true, param);
        if self.e.value(1).abs() <= tol
            && self.e.value(2) * self.e.value(2)
                + self.e.value(3) * self.e.value(3)
                + self.e.value(4) * self.e.value(4)
                <= tol * tol
        {
            let mut ns1 = self.nsurf1;
            let mut ns2 = self.nsurf2;
            let mut norm = self.nplan.crossed(&ns1).magnitude();
            if norm < EPS {
                norm = 1.0;
            }
            ns1 = set_linear_form_2(self.nplan.dot(&ns1) / norm, self.nplan, -1.0 / norm, ns1);
            let mut norm = self.nplan.crossed(&ns2).magnitude();
            if norm < EPS {
                norm = 1.0;
            }
            ns2 = set_linear_form_2(self.nplan.dot(&ns2) / norm, self.nplan, -1.0 / norm, ns2);

            let maxpiv = 1.0e-14;
            self.istangent = true;
            if let Ok(resol) = Gauss::new(&self.dedx, maxpiv) {
                if resol.is_done() {
                    let mut tolerances = Vector::new(1, 4);
                    self.get_tolerance(&mut tolerances, tol);
                    let neg_dedt = vec_neg(&self.dedt);
                    let mut solution = Vector::new(1, neg_dedt.length());
                    if resol.solve(&neg_dedt, &mut solution).is_ok() {
                        let controle = vec_add(&self.dedt, &mat_mul_vec(&self.dedx, &solution));
                        if controle.value(1).abs() <= tolerances.value(1)
                            && controle.value(2).abs() <= tolerances.value(2)
                            && controle.value(3).abs() <= tolerances.value(3)
                            && controle.value(4).abs() <= tolerances.value(4)
                        {
                            self.tg1 = set_linear_form_2(
                                solution.value(1),
                                self.d1u1,
                                solution.value(2),
                                self.d1v1,
                            );
                            self.tg2 = set_linear_form_2(
                                solution.value(3),
                                self.d1u2,
                                solution.value(4),
                                self.d1v2,
                            );
                            self.tg12d = Vec2d::new(solution.value(1), solution.value(2));
                            self.tg22d = Vec2d::new(solution.value(3), solution.value(4));
                            self.istangent = false;
                        }
                    }
                }
            }

            if self.sg1 > 0.0 {
                ns1.reverse();
            }
            if self.sg2 > 0.0 {
                ns2.reverse();
            }
            let mut cosa = ns1.dot(&ns2);
            let mut sina = self.nplan.dot(&ns1.crossed(&ns2));
            if self.choix % 2 != 0 {
                sina = -sina;
            }
            if cosa > 1.0 {
                cosa = 1.0;
                sina = 0.0;
            }
            let mut angle = cosa.acos();
            if sina < 0.0 {
                if cosa > 0.0 {
                    angle = -angle;
                } else {
                    angle = 2.0 * PI - angle;
                }
            }
            let abs_ang = angle.abs();
            if abs_ang > self.maxang {
                self.maxang = abs_ang;
            }
            if abs_ang < self.minang {
                self.minang = abs_ang;
            }
            let arc = (angle * self.ray).abs();
            if arc < self.lengthmin {
                self.lengthmin = arc;
            }
            if arc > self.lengthmax {
                self.lengthmax = arc;
            }
            self.distmin = self.distmin.min(self.pts1.distance(&self.pts2));
            return ok;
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
        self.my_s_shape == SectionShape::Rational || self.my_s_shape == SectionShape::QuasiAngular
    }
    fn get_section_size(&self) -> f64 {
        self.lengthmax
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
        let nb_c = self.curv.nb_intervals(next_shape(s)).unwrap_or(1);
        let nb_l = self.fevol.nb_intervals(s).unwrap_or(1);
        if nb_l == 1 {
            return nb_c;
        }
        let ic = self.curv.intervals(next_shape(s)).unwrap_or_default();
        let mut il = vec![0.0; (nb_l + 1) as usize];
        let _ = self.fevol.intervals(&mut il, s);
        (fusionne_intervalles(&ic, &il).len() - 1) as i32
    }
    fn intervals(&self, t: &mut [f64], s: GeomAbsShape) {
        let _nb_c = self.curv.nb_intervals(next_shape(s)).unwrap_or(1);
        let nb_l = self.fevol.nb_intervals(s).unwrap_or(1);
        if nb_l == 1 {
            if let Ok(iv) = self.curv.intervals(next_shape(s)) { let n = t.len().min(iv.len()); t[..n].copy_from_slice(&iv[..n]); }
        } else {
            let ic = self.curv.intervals(next_shape(s)).unwrap_or_default();
            let mut il = vec![0.0; (nb_l + 1) as usize];
            let _ = self.fevol.intervals(&mut il, s);
            let merged = fusionne_intervalles(&ic, &il);
            for (dst, src) in t.iter_mut().zip(merged.iter()) {
                *dst = *src;
            }
        }
    }
    fn get_shape(&self) -> (i32, i32, i32, i32) {
        let (np, nk, deg, _) = get_shape(self.my_s_shape, self.maxang, self.my_t_conv);
        (np, nk, deg, 2)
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
        let rayon = self.lengthmin / self.maxang;
        let tol = geom_fill_circle::get_tolerance(
            get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
            self.maxang,
            rayon,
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
        let upp2d = poles_2d.len() - 1;
        let (u1, v1) = p.parameters_on_s1().unwrap();
        let (u2, v2) = p.parameters_on_s2().unwrap();
        let mut x = Vector::new(1, 4);
        *x.value_mut(1) = u1;
        *x.value_mut(2) = v1;
        *x.value_mut(3) = u2;
        *x.value_mut(4) = v2;
        self.compute_values(&x, 0, true, prm);
        self.distmin = self.distmin.min(self.pts1.distance(&self.pts2));
        let mut ns1 = self.nsurf1;
        let mut ns2 = self.nsurf2;
        let mut np = self.nplan;

        poles_2d[0] = Pnt2d::new(u1, v1);
        poles_2d[upp2d] = Pnt2d::new(u2, v2);
        if self.my_s_shape == SectionShape::Linear {
            poles[0] = self.pts1;
            poles[upp] = self.pts2;
            weights[0] = 1.0;
            weights[upp] = 1.0;
            return;
        }
        let mut norm1 = self.nplan.crossed(&ns1).magnitude();
        let mut norm2 = self.nplan.crossed(&ns2).magnitude();
        if norm1 < EPS {
            norm1 = 1.0;
        }
        if norm2 < EPS {
            norm2 = 1.0;
        }
        ns1 = set_linear_form_2(self.nplan.dot(&ns1) / norm1, self.nplan, -1.0 / norm1, ns1);
        ns2 = set_linear_form_2(self.nplan.dot(&ns2) / norm2, self.nplan, -1.0 / norm2, ns2);
        let center = Pnt::from_xyz(
            self.pts1
                .xyz()
                .added(ns1.xyz().multiplied(self.sg1 * self.ray)),
        );
        if self.sg1 > 0.0 {
            ns1.reverse();
        }
        if self.sg2 > 0.0 {
            ns2.reverse();
        }
        if self.choix % 2 != 0 {
            np.reverse();
        }
        geom_fill_circle::get_circle(
            get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
            &ns1,
            &ns2,
            &np,
            &self.pts1,
            &self.pts2,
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
        let prm = p.parameter();
        let upp = poles.len() - 1;
        let upp2d = poles_2d.len() - 1;
        let mut istgt = true;
        let (u1, v1) = p.parameters_on_s1().unwrap();
        let (u2, v2) = p.parameters_on_s2().unwrap();
        let mut sol = Vector::new(1, 4);
        *sol.value_mut(1) = u1;
        *sol.value_mut(2) = v1;
        *sol.value_mut(3) = u2;
        *sol.value_mut(4) = v2;

        self.compute_values(&sol, 1, true, prm);
        self.distmin = self.distmin.min(self.pts1.distance(&self.pts2));
        let mut ns1 = self.nsurf1;
        let mut ns2 = self.nsurf2;
        let mut np = self.nplan;
        let mut dnp = self.dnplan;
        let mut rayprim = self.dray;
        let mut secmember = Vector::new(1, 4);
        let neg_dedt = vec_neg(&self.dedt);

        if !self.pts1.is_equal(&self.pts2, 1.0e-4) {
            if let Ok(resol) = Gauss::new(&self.dedx, 1.0e-9) {
                if resol.is_done() {
                    let mut ans = Vector::new(1, neg_dedt.length());
                    if resol.solve(&neg_dedt, &mut ans).is_ok() {
                        secmember = ans;
                        istgt = false;
                    }
                }
            }
        }
        if istgt {
            let mut sing_rs = Svd::new(&self.dedx);
                if sing_rs.is_done() {
                    let mut ans = Vector::new(1, neg_dedt.length());
                        if sing_rs.solve(&neg_dedt, &mut ans, 1.0e-6).is_ok() {
                        secmember = ans;
                        istgt = false;
                    }
            }
        }
        let mut dnorm1w = Vec3::default();
        let mut dnorm2w = Vec3::default();
        if !istgt {
            self.tg1 = set_linear_form_2(secmember.value(1), self.d1u1, secmember.value(2), self.d1v1);
            self.tg2 = set_linear_form_2(secmember.value(3), self.d1u2, secmember.value(4), self.d1v2);
            dnorm1w = set_linear_form_4(
                secmember.value(1),
                self.dndu1,
                secmember.value(2),
                self.dndv1,
                1.0,
                self.dn1w,
                Vec3::default(),
            );
            dnorm2w = set_linear_form_4(
                secmember.value(3),
                self.dndu2,
                secmember.value(4),
                self.dndv2,
                1.0,
                self.dn2w,
                Vec3::default(),
            );
        }
        poles_2d[0] = Pnt2d::new(u1, v1);
        poles_2d[upp2d] = Pnt2d::new(u2, v2);
        if !istgt {
            dp_oles_2d[0] = Vec2d::new(secmember.value(1), secmember.value(2));
            dp_oles_2d[upp2d] = Vec2d::new(secmember.value(3), secmember.value(4));
        }
        if self.my_s_shape == SectionShape::Linear {
            poles[0] = self.pts1;
            poles[upp] = self.pts2;
            weights[0] = 1.0;
            weights[upp] = 1.0;
            if !istgt {
                dp_oles[0] = self.tg1;
                dp_oles[upp] = self.tg2;
                d_weights[0] = 0.0;
                d_weights[upp] = 0.0;
            }
            return !istgt;
        }
        let mut norm1 = self.nplan.crossed(&ns1).magnitude();
        let mut norm2 = self.nplan.crossed(&ns2).magnitude();
        if norm1 < EPS {
            norm1 = 1.0;
        }
        if norm2 < EPS {
            norm2 = 1.0;
        }
        ns1 = set_linear_form_2(self.nplan.dot(&ns1) / norm1, self.nplan, -1.0 / norm1, ns1);
        ns2 = set_linear_form_2(self.nplan.dot(&ns2) / norm2, self.nplan, -1.0 / norm2, ns2);
        let center = Pnt::from_xyz(
            self.pts1
                .xyz()
                .added(ns1.xyz().multiplied(self.sg1 * self.ray)),
        );
        let tgc = if !istgt {
            set_linear_form_3(
                self.sg1 * self.ray,
                dnorm1w,
                self.sg1 * self.dray,
                ns1,
                1.0,
                self.tg1,
            )
        } else {
            Vec3::default()
        };
        if self.sg1 > 0.0 {
            ns1.reverse();
            if !istgt {
                dnorm1w.reverse();
            }
        }
        if self.sg2 > 0.0 {
            ns2.reverse();
            if !istgt {
                dnorm2w.reverse();
            }
        }
        if self.choix % 2 != 0 {
            np.reverse();
            dnp.reverse();
        }
        if self.ray < 0.0 {
            rayprim = -rayprim;
        }
        if !istgt {
            geom_fill_circle::get_circle_d1(
                get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
                &ns1,
                &ns2,
                &dnorm1w,
                &dnorm2w,
                &np,
                &dnp,
                &self.pts1,
                &self.pts2,
                &self.tg1,
                &self.tg2,
                self.ray.abs(),
                rayprim,
                &center,
                &tgc,
                poles,
                dp_oles,
                weights,
                d_weights,
            )
        } else {
            geom_fill_circle::get_circle(
                get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
                &ns1,
                &ns2,
                &np,
                &self.pts1,
                &self.pts2,
                self.ray.abs(),
                &center,
                poles,
                weights,
            );
            false
        }
    }
    fn section(
        &mut self,
        p: &BlendPoint,
        poles: &mut [Pnt],
        dp_oles: &mut [Vec3],
        d2_poles: &mut [Vec3],
        poles_2d: &mut [Pnt2d],
        dp_oles_2d: &mut [Vec2d],
        d2_poles_2d: &mut [Vec2d],
        weights: &mut [f64],
        d_weights: &mut [f64],
        d2_weights: &mut [f64],
    ) -> bool {
        let prm = p.parameter();
        let upp = poles.len() - 1;
        let upp2d = poles_2d.len() - 1;
        let mut istgt = true;
        let (u1, v1) = p.parameters_on_s1().unwrap();
        let (u2, v2) = p.parameters_on_s2().unwrap();
        let mut x = Vector::new(1, 4);
        *x.value_mut(1) = u1;
        *x.value_mut(2) = v1;
        *x.value_mut(3) = u2;
        *x.value_mut(4) = v2;
        self.compute_values(&x, 2, true, prm);
        self.distmin = self.distmin.min(self.pts1.distance(&self.pts2));
        let mut ns1 = self.nsurf1;
        let mut ns2 = self.nsurf2;
        let mut np = self.nplan;
        let mut dnp = self.dnplan;
        let mut d2np = self.d2nplan;
        let mut rayprim = self.dray;
        let mut raysecn = self.d2ray;
        let mut sol = Vector::new(1, 4);
        let mut secmember = Vector::new(1, 4);
        let mut d2dxdsdt = Matrix::new(1, 4, 1, 4);
        let neg_dedt = vec_neg(&self.dedt);

        if !self.pts1.is_equal(&self.pts2, 1.0e-4) {
            if let Ok(resol) = Gauss::new(&self.dedx, 1.0e-9) {
                if resol.is_done() {
                    let mut ans = Vector::new(1, neg_dedt.length());
                    if resol.solve(&neg_dedt, &mut ans).is_ok() {
                        sol = ans;
                        self.d2edx2.multiply(&sol, &mut d2dxdsdt);
                        let sum_m = mat_add(&mat_scale(&self.d2edxdt, 2.0), &d2dxdsdt);
                        let rhs = vec_neg(&vec_add(&self.d2edt2, &mat_mul_vec(&sum_m, &sol)));
                        let mut ans2 = Vector::new(1, rhs.length());
                    if resol.solve(&rhs, &mut ans2).is_ok() {
                            secmember = ans2;
                            istgt = false;
                        }
                    }
                }
            }
        }
        if istgt {
            let mut sing_rs = Svd::new(&self.dedx);
                if sing_rs.is_done() {
                    let mut ans = Vector::new(1, neg_dedt.length());
                        if sing_rs.solve(&neg_dedt, &mut ans, 1.0e-6).is_ok() {
                        sol = ans;
                        self.d2edx2.multiply(&sol, &mut d2dxdsdt);
                        let sum_m = mat_add(&mat_scale(&self.d2edxdt, 2.0), &d2dxdsdt);
                        let vbis = vec_neg(&vec_add(&self.d2edt2, &mat_mul_vec(&sum_m, &sol)));
                        let mut ans2 = Vector::new(1, vbis.length());
                        if sing_rs.solve(&vbis, &mut ans2, 1.0e-6).is_ok() {
                            secmember = ans2;
                            istgt = false;
                        }
                    }
            }
        }
        let mut dnorm1w = Vec3::default();
        let mut dnorm2w = Vec3::default();
        let mut d2norm1w = Vec3::default();
        let mut d2norm2w = Vec3::default();
        let mut dtg1 = Vec3::default();
        let mut dtg2 = Vec3::default();
        if !istgt {
            self.tg1 = set_linear_form_2(sol.value(1), self.d1u1, sol.value(2), self.d1v1);
            self.tg2 = set_linear_form_2(sol.value(3), self.d1u2, sol.value(4), self.d1v2);
            dnorm1w = set_linear_form_4(
                sol.value(1),
                self.dndu1,
                sol.value(2),
                self.dndv1,
                1.0,
                self.dn1w,
                Vec3::default(),
            );
            dnorm2w = set_linear_form_4(
                sol.value(3),
                self.dndu2,
                sol.value(4),
                self.dndv2,
                1.0,
                self.dn2w,
                Vec3::default(),
            );
            let temp = set_linear_form_3(
                sol.value(1) * sol.value(1),
                self.d2u1,
                2.0 * sol.value(1) * sol.value(2),
                self.d2uv1,
                sol.value(2) * sol.value(2),
                self.d2v1,
            );
            dtg1 = set_linear_form_4(
                secmember.value(1),
                self.d1u1,
                secmember.value(2),
                self.d1v1,
                1.0,
                temp,
                Vec3::default(),
            );
            let temp = set_linear_form_3(
                sol.value(3) * sol.value(3),
                self.d2u2,
                2.0 * sol.value(3) * sol.value(4),
                self.d2uv2,
                sol.value(4) * sol.value(4),
                self.d2v2,
            );
            dtg2 = set_linear_form_4(
                secmember.value(3),
                self.d1u2,
                secmember.value(4),
                self.d1v2,
                1.0,
                temp,
                Vec3::default(),
            );
            let temp = set_linear_form_3(
                sol.value(1) * sol.value(1),
                self.d2ndu1,
                2.0 * sol.value(1) * sol.value(2),
                self.d2nduv1,
                sol.value(2) * sol.value(2),
                self.d2ndv1,
            );
            let tempbis = set_linear_form_4(
                2.0 * sol.value(1),
                self.d2ndtu1,
                2.0 * sol.value(2),
                self.d2ndtv1,
                1.0,
                self.d2n1w,
                Vec3::default(),
            );
            d2norm1w = set_linear_form_4(
                secmember.value(1),
                self.dndu1,
                secmember.value(2),
                self.dndv1,
                1.0,
                temp.added(&tempbis),
                Vec3::default(),
            );
            let temp = set_linear_form_3(
                sol.value(3) * sol.value(3),
                self.d2ndu2,
                2.0 * sol.value(3) * sol.value(4),
                self.d2nduv2,
                sol.value(4) * sol.value(4),
                self.d2ndv2,
            );
            let tempbis = set_linear_form_4(
                2.0 * sol.value(3),
                self.d2ndtu2,
                2.0 * sol.value(4),
                self.d2ndtv2,
                1.0,
                self.d2n2w,
                Vec3::default(),
            );
            d2norm2w = set_linear_form_4(
                secmember.value(3),
                self.dndu2,
                secmember.value(4),
                self.dndv2,
                1.0,
                temp.added(&tempbis),
                Vec3::default(),
            );
        }
        poles_2d[0] = Pnt2d::new(u1, v1);
        poles_2d[upp2d] = Pnt2d::new(u2, v2);
        if !istgt {
            dp_oles_2d[0] = Vec2d::new(sol.value(1), sol.value(2));
            dp_oles_2d[upp2d] = Vec2d::new(sol.value(3), sol.value(4));
            d2_poles_2d[0] = Vec2d::new(secmember.value(1), secmember.value(2));
            d2_poles_2d[upp2d] = Vec2d::new(secmember.value(3), secmember.value(4));
        }
        if self.my_s_shape == SectionShape::Linear {
            poles[0] = self.pts1;
            poles[upp] = self.pts2;
            weights[0] = 1.0;
            weights[upp] = 1.0;
            if !istgt {
                dp_oles[0] = self.tg1;
                dp_oles[upp] = self.tg2;
                d2_poles[0] = dtg1;
                d2_poles[upp] = dtg2;
                d_weights[0] = 0.0;
                d_weights[upp] = 0.0;
                d2_weights[0] = 0.0;
                d2_weights[upp] = 0.0;
            }
            return !istgt;
        }
        let mut norm1 = self.nplan.crossed(&ns1).magnitude();
        let mut norm2 = self.nplan.crossed(&ns2).magnitude();
        if norm1 < EPS {
            norm1 = 1.0;
        }
        if norm2 < EPS {
            norm2 = 1.0;
        }
        ns1 = set_linear_form_2(self.nplan.dot(&ns1) / norm1, self.nplan, -1.0 / norm1, ns1);
        ns2 = set_linear_form_2(self.nplan.dot(&ns2) / norm2, self.nplan, -1.0 / norm2, ns2);
        let center = Pnt::from_xyz(
            self.pts1
                .xyz()
                .added(ns1.xyz().multiplied(self.sg1 * self.ray)),
        );
        let (tgc, dtgc) = if !istgt {
            let tgc = set_linear_form_3(
                self.sg1 * self.ray,
                dnorm1w,
                self.sg1 * self.dray,
                ns1,
                1.0,
                self.tg1,
            );
            let mut dtgc = set_linear_form_3(
                self.sg1 * self.ray,
                d2norm1w,
                2.0 * self.sg1 * self.dray,
                dnorm1w,
                self.sg1 * self.d2ray,
                ns1,
            );
            dtgc = dtgc.added(&dtg1);
            (tgc, dtgc)
        } else {
            (Vec3::default(), Vec3::default())
        };
        if self.sg1 > 0.0 {
            ns1.reverse();
            if !istgt {
                dnorm1w.reverse();
                d2norm1w.reverse();
            }
        }
        if self.sg2 > 0.0 {
            ns2.reverse();
            if !istgt {
                dnorm2w.reverse();
                d2norm2w.reverse();
            }
        }
        if self.choix % 2 != 0 {
            np.reverse();
            dnp.reverse();
            d2np.reverse();
        }
        if self.ray < 0.0 {
            rayprim = -rayprim;
            raysecn = -raysecn;
        }
        if !istgt {
            geom_fill_circle::get_circle_d2(
                get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
                &ns1,
                &ns2,
                &dnorm1w,
                &dnorm2w,
                &d2norm1w,
                &d2norm2w,
                &np,
                &dnp,
                &d2np,
                &self.pts1,
                &self.pts2,
                &self.tg1,
                &self.tg2,
                &dtg1,
                &dtg2,
                self.ray.abs(),
                rayprim,
                raysecn,
                &center,
                &tgc,
                &dtgc,
                poles,
                dp_oles,
                d2_poles,
                weights,
                d_weights,
                d2_weights,
            )
        } else {
            geom_fill_circle::get_circle(
                get_shape(self.my_s_shape, self.maxang, self.my_t_conv).3,
                &ns1,
                &ns2,
                &self.nplan,
                &self.pts1,
                &self.pts2,
                self.ray.abs(),
                &center,
                poles,
                weights,
            );
            false
        }
    }
    fn resolution(&self, ic2d: i32, tol: f64) -> (f64, f64) {
        if ic2d == 1 {
            (self.surf1.u_resolution(tol).unwrap_or(0.0), self.surf1.v_resolution(tol).unwrap_or(0.0))
        } else {
            (self.surf2.u_resolution(tol).unwrap_or(0.0), self.surf2.v_resolution(tol).unwrap_or(0.0))
        }
    }
}

impl BlendFunction for BlendFuncEvolRad {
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
            return Err(Error::DomainError("BlendFunc_EvolRad::TangentOnS1"));
        }
        Ok(&self.tg1)
    }
    fn tangent_2d_on_s1(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_EvolRad::Tangent2dOnS1"));
        }
        Ok(&self.tg12d)
    }
    fn tangent_on_s2(&self) -> Result<&Vec3> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_EvolRad::TangentOnS2"));
        }
        Ok(&self.tg2)
    }
    fn tangent_2d_on_s2(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_EvolRad::Tangent2dOnS2"));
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
        let (mut ns1, nm_f, nm_l) = if u1 != self.xval.value(1)
            || v1 != self.xval.value(2)
            || u2 != self.xval.value(3)
            || v2 != self.xval.value(4)
        {
            let occt_geom::SurfD1 { p: _, d1u, d1v } = self.surf1.d1(u1, v1).unwrap();
            let ns = d1u.crossed(&d1v);
            let occt_geom::SurfD1 { p: _, d1u: d1u2, d1v: d1v2 } = self.surf2.d1(u2, v2).unwrap();
            let nml = d1u2.crossed(&d1v2);
            (ns, ns, nml)
        } else {
            (self.nsurf1, self.nsurf1, self.nsurf2)
        };
        let mut invnorm1 = self.nplan.crossed(&ns1).magnitude();
        invnorm1 = if invnorm1 < EPS { 1.0 } else { 1.0 / invnorm1 };
        ns1 = set_linear_form_2(self.nplan.dot(&ns1) * invnorm1, self.nplan, -invnorm1, ns1);
        let center = Pnt::from_xyz(
            self.pts1
                .xyz()
                .added(ns1.xyz().multiplied(self.sg1 * self.ray)),
        );
        let mut tg_f = self.nplan.crossed(&Vec3::from_points(&center, &self.pts1));
        let mut tg_l = self.nplan.crossed(&Vec3::from_points(&center, &self.pts2));
        if self.choix % 2 == 1 {
            tg_f.reverse();
            tg_l.reverse();
        }
        (tg_f, tg_l, nm_f, nm_l)
    }
}
