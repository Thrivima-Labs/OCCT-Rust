// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BRepBlend/`:
//! - `BRepBlend_RstRstConstRad.cxx`
//! - `BRepBlend_RstRstEvolRad.cxx`
//! - `BRepBlend_SurfRstConstRad.cxx`
//! - `BRepBlend_SurfRstEvolRad.cxx`

use std::sync::Arc;

use occt_blend::blend::BlendPoint;
use occt_blend::blend_func::SectionShape;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_geomfill::law::{LawFunc, LawFunction};
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Matrix, Vector};

use crate::error::Result;

/// Helper for 2D vector linear combination.
#[inline]
fn dot_p(a: Vec3, p: Pnt) -> f64 {
    a.x() * p.x() + a.y() * p.y() + a.z() * p.z()
}

/// Port of `BRepBlend_RstRstConstRad`.
pub struct RstRstConstRad {
    surf1: Arc<SurfaceAdaptor>,
    rst1: Arc<Curve2dAdaptor>,
    surf2: Arc<SurfaceAdaptor>,
    rst2: Arc<Curve2dAdaptor>,
    curv: Arc<CurveAdaptor>,
    ray: f64,
    choix: i32,
    s_shape: SectionShape,
    pts1: Pnt,
    pts2: Pnt,
    pt2d1: Pnt2d,
    pt2d2: Pnt2d,
    d1u1: Vec3,
    d1v1: Vec3,
    d1u2: Vec3,
    d1v2: Vec3,
    nplan: Vec3,
    maxang: f64,
    minang: f64,
}

impl RstRstConstRad {
    pub fn new(
        surf1: Arc<SurfaceAdaptor>,
        rst1: Arc<Curve2dAdaptor>,
        surf2: Arc<SurfaceAdaptor>,
        rst2: Arc<Curve2dAdaptor>,
        curv: Arc<CurveAdaptor>,
    ) -> Self {
        Self {
            surf1,
            rst1,
            surf2,
            rst2,
            curv,
            ray: 0.0,
            choix: 0,
            s_shape: SectionShape::Rational,
            pts1: Pnt::default(),
            pts2: Pnt::default(),
            pt2d1: Pnt2d::default(),
            pt2d2: Pnt2d::default(),
            d1u1: Vec3::default(),
            d1v1: Vec3::default(),
            d1u2: Vec3::default(),
            d1v2: Vec3::default(),
            nplan: Vec3::default(),
            maxang: 0.0,
            minang: 0.0,
        }
    }

    pub fn set_radius(&mut self, radius: f64, choix: i32) {
        self.choix = choix;
        self.ray = match choix {
            1 | 2 => -radius.abs(),
            3 | 4 => radius.abs(),
            _ => -radius.abs(),
        };
    }

    pub fn set_section_shape(&mut self, s: SectionShape) {
        self.s_shape = s;
    }

    pub fn section_shape(&self) -> SectionShape {
        self.s_shape
    }

    pub fn set_param(&mut self, param: f64) -> Result<()> {
        let c = self.curv.d1(param)?;
        self.nplan = c.d1.normalized()?;
        Ok(())
    }

    pub fn set_bounds(&mut self, _first: f64, _last: f64) {
        self.minang = std::f64::consts::PI / 6.0;
        self.maxang = std::f64::consts::PI / 2.0;
    }

    pub fn point_on_rst1(&self) -> Pnt {
        self.pts1
    }

    pub fn point_on_rst2(&self) -> Pnt {
        self.pts2
    }

    pub fn pnt2d_on_rst1(&self) -> Pnt2d {
        self.pt2d1
    }

    pub fn pnt2d_on_rst2(&self) -> Pnt2d {
        self.pt2d2
    }

    pub fn blend_point(&self, param: f64, x: &Vector) -> BlendPoint {
        BlendPoint::new_rst_rst(
            self.pts1,
            self.pts2,
            param,
            self.pt2d1.x(),
            self.pt2d1.y(),
            self.pt2d2.x(),
            self.pt2d2.y(),
            x[1],
            x[2],
        )
    }

    pub fn eval_at(&mut self, param: f64, w1: f64, w2: f64) -> Result<(f64, f64)> {
        let c = self.curv.d1(param)?;
        let nplan = c.d1.normalized()?;
        let d = -dot_p(nplan, c.p);
        let p21 = self.rst1.value(w1)?;
        let p22 = self.rst2.value(w2)?;
        let s1 = self.surf1.d1(p21.x(), p21.y())?;
        let s2 = self.surf2.d1(p22.x(), p22.y())?;
        self.nplan = nplan;
        self.pt2d1 = p21;
        self.pt2d2 = p22;
        self.pts1 = s1.p;
        self.pts2 = s2.p;
        self.d1u1 = s1.d1u;
        self.d1v1 = s1.d1v;
        self.d1u2 = s2.d1u;
        self.d1v2 = s2.d1v;
        Ok((dot_p(nplan, s1.p) + d, dot_p(nplan, s2.p) + d))
    }

    pub fn get_minimal_norm(&self) -> f64 {
        self.ray.abs() * occt_libm::sin(self.minang).abs()
    }
}

impl FunctionSet for RstRstConstRad {
    fn nb_variables(&self) -> i32 {
        2
    }

    fn nb_equations(&self) -> i32 {
        2
    }

    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let Ok(p21) = self.rst1.value(x[1]) else {
            return false;
        };
        let Ok(p22) = self.rst2.value(x[2]) else {
            return false;
        };
        let Ok(s1) = self.surf1.value(p21.x(), p21.y()) else {
            return false;
        };
        let Ok(s2) = self.surf2.value(p22.x(), p22.y()) else {
            return false;
        };
        self.pt2d1 = p21;
        self.pt2d2 = p22;
        self.pts1 = s1;
        self.pts2 = s2;
        f[1] = self.nplan.dot(&Vec3::from_points(&Pnt::new(0.0, 0.0, 0.0), &s1));
        f[2] = self.nplan.dot(&Vec3::from_points(&Pnt::new(0.0, 0.0, 0.0), &s2));
        true
    }
}

impl FunctionSetWithDerivatives for RstRstConstRad {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let Ok(r1) = self.rst1.d1(x[1]) else {
            return false;
        };
        let Ok(r2) = self.rst2.d1(x[2]) else {
            return false;
        };
        let Ok(s1) = self.surf1.d1(r1.p.x(), r1.p.y()) else {
            return false;
        };
        let Ok(s2) = self.surf2.d1(r2.p.x(), r2.p.y()) else {
            return false;
        };
        let dp1 = s1.d1u.scaled(r1.d1.x()).added(&s1.d1v.scaled(r1.d1.y()));
        let dp2 = s2.d1u.scaled(r2.d1.x()).added(&s2.d1v.scaled(r2.d1.y()));
        d[(1, 1)] = self.nplan.dot(&dp1);
        d[(1, 2)] = 0.0;
        d[(2, 1)] = 0.0;
        d[(2, 2)] = self.nplan.dot(&dp2);
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.value(x, f) && self.derivatives(x, d)
    }
}

/// Port of `BRepBlend_RstRstEvolRad`.
pub struct RstRstEvolRad {
    inner: RstRstConstRad,
    tevol: LawFunc,
}

impl RstRstEvolRad {
    pub fn new(
        surf1: Arc<SurfaceAdaptor>,
        rst1: Arc<Curve2dAdaptor>,
        surf2: Arc<SurfaceAdaptor>,
        rst2: Arc<Curve2dAdaptor>,
        curv: Arc<CurveAdaptor>,
        evol: LawFunc,
    ) -> Self {
        Self {
            inner: RstRstConstRad::new(surf1, rst1, surf2, rst2, curv),
            tevol: evol,
        }
    }

    pub fn set_param(&mut self, param: f64, choix: i32) -> Result<()> {
        let r = self
            .tevol
            .value(param)
            .map_err(|e| crate::error::Error::Message(e.to_string()))?;
        self.inner.set_radius(r, choix);
        self.inner.set_param(param)
    }

    pub fn inner(&self) -> &RstRstConstRad {
        &self.inner
    }

    pub fn inner_mut(&mut self) -> &mut RstRstConstRad {
        &mut self.inner
    }
}

/// Port of `BRepBlend_SurfRstConstRad`.
pub struct SurfRstConstRad {
    surf: Arc<SurfaceAdaptor>,
    surf_rst: Arc<SurfaceAdaptor>,
    rst: Arc<Curve2dAdaptor>,
    curv: Arc<CurveAdaptor>,
    ray: f64,
    choix: i32,
    nplan: Vec3,
    the_d: f64,
    pts: Pnt,
    ptrst: Pnt,
    pt2d_rst: Pnt2d,
    tg2d: Vec2d,
}

impl SurfRstConstRad {
    pub fn new(
        surf: Arc<SurfaceAdaptor>,
        surf_rst: Arc<SurfaceAdaptor>,
        rst: Arc<Curve2dAdaptor>,
        curv: Arc<CurveAdaptor>,
    ) -> Self {
        Self {
            surf,
            surf_rst,
            rst,
            curv,
            ray: 0.0,
            choix: 0,
            nplan: Vec3::default(),
            the_d: 0.0,
            pts: Pnt::default(),
            ptrst: Pnt::default(),
            pt2d_rst: Pnt2d::default(),
            tg2d: Vec2d::default(),
        }
    }

    pub fn set_radius(&mut self, radius: f64, choix: i32) {
        self.choix = choix;
        self.ray = match choix {
            1 | 2 => -radius.abs(),
            3 | 4 => radius.abs(),
            _ => -radius.abs(),
        };
    }

    pub fn set_param(&mut self, param: f64) -> Result<()> {
        let c = self.curv.d1(param)?;
        self.nplan = c.d1.normalized()?;
        self.the_d = -dot_p(self.nplan, c.p);
        Ok(())
    }

    pub fn point_on_s(&self) -> Pnt {
        self.pts
    }

    pub fn point_on_rst(&self) -> Pnt {
        self.ptrst
    }

    pub fn pnt2d_on_rst(&self) -> Pnt2d {
        self.pt2d_rst
    }

    pub fn tangent2d_on_s(&self) -> Vec2d {
        self.tg2d
    }

    pub fn choix(&self) -> i32 {
        self.choix
    }
}

impl FunctionSet for SurfRstConstRad {
    fn nb_variables(&self) -> i32 {
        3
    }

    fn nb_equations(&self) -> i32 {
        3
    }

    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let Ok(s1) = self.surf.d1(x[1], x[2]) else {
            return false;
        };
        let Ok(p2) = self.rst.value(x[3]) else {
            return false;
        };
        let Ok(pr) = self.surf_rst.value(p2.x(), p2.y()) else {
            return false;
        };
        self.pts = s1.p;
        self.pt2d_rst = p2;
        self.ptrst = pr;
        f[1] = dot_p(self.nplan, s1.p) + self.the_d;
        f[2] = dot_p(self.nplan, pr) + self.the_d;
        let ns0 = s1.d1u.crossed(&s1.d1v);
        let norm = self.nplan.crossed(&ns0).magnitude();
        if norm == 0.0 {
            return false;
        }
        let ns = self
            .nplan
            .scaled(self.nplan.dot(&ns0))
            .subtracted(&ns0)
            .scaled(1.0 / norm);
        let ref_v = Vec3::from_points(&pr, &s1.p).added(&ns.scaled(self.ray));
        f[3] = ref_v.square_magnitude() - self.ray * self.ray;
        true
    }
}

impl FunctionSetWithDerivatives for SurfRstConstRad {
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

/// Port of `BRepBlend_SurfRstEvolRad`.
pub struct SurfRstEvolRad {
    inner: SurfRstConstRad,
    tevol: LawFunc,
}

impl SurfRstEvolRad {
    pub fn new(
        surf: Arc<SurfaceAdaptor>,
        surf_rst: Arc<SurfaceAdaptor>,
        rst: Arc<Curve2dAdaptor>,
        curv: Arc<CurveAdaptor>,
        evol: LawFunc,
    ) -> Self {
        Self {
            inner: SurfRstConstRad::new(surf, surf_rst, rst, curv),
            tevol: evol,
        }
    }

    pub fn set_param(&mut self, param: f64, choix: i32) -> Result<()> {
        let r = self
            .tevol
            .value(param)
            .map_err(|e| crate::error::Error::Message(e.to_string()))?;
        self.inner.set_radius(r, choix);
        self.inner.set_param(param)
    }

    pub fn inner(&self) -> &SurfRstConstRad {
        &self.inner
    }

    pub fn inner_mut(&mut self) -> &mut SurfRstConstRad {
        &mut self.inner
    }
}
