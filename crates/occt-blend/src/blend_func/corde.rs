// Copyright (c) 1996-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/BlendFunc_Corde.{hxx,cxx}`.

use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_gp::{Pnt, Vec2d, Vec3};
use occt_math::{Gauss, Matrix, Vector};

use crate::error::{Error, Result};

/// Port of `BlendFunc_Corde`.
/// Evaluates the distance constraint along a plane orthogonal to a guide curve.
#[derive(Clone)]
pub struct BlendFuncCorde {
    surf: SurfaceAdaptor,
    guide: CurveAdaptor,
    pts: Pnt,
    tg2d: Vec2d,
    tgs: Vec3,
    ptgui: Pnt,
    d1gui: Vec3,
    d2gui: Vec3,
    nplan: Vec3,
    dis: f64,
    normtg: f64,
    the_d: f64,
    istangent: bool,
}

impl BlendFuncCorde {
    /// `BlendFunc_Corde::BlendFunc_Corde(S, CG)`.
    pub fn new(surf: SurfaceAdaptor, guide: CurveAdaptor) -> Self {
        Self {
            surf,
            guide,
            pts: Pnt::default(),
            tg2d: Vec2d::new(0.0, 0.0),
            tgs: Vec3::default(),
            ptgui: Pnt::default(),
            d1gui: Vec3::default(),
            d2gui: Vec3::default(),
            nplan: Vec3::default(),
            dis: 0.0,
            normtg: 0.0,
            the_d: 0.0,
            istangent: false,
        }
    }

    /// `BlendFunc_Corde::SetDist(Dist)`.
    pub fn set_dist(&mut self, dist: f64) {
        self.dis = dist;
    }

    /// `BlendFunc_Corde::SetParam(Param)`.
    pub fn set_param(&mut self, param: f64) -> Result<()> {
        let occt_geom::CurveD2 { p: pt, d1, d2 } = self.guide.d2(param)?;
        self.ptgui = pt;
        self.d1gui = d1;
        self.d2gui = d2;
        self.normtg = self.d1gui.magnitude();
        self.nplan = self.d1gui.normalized()?;
        self.the_d = -self.nplan.xyz().dot(self.ptgui.xyz());
        Ok(())
    }

    /// `BlendFunc_Corde::Value(X, F)`.
    pub fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let Ok(occt_geom::SurfD1 { p: pts, d1u: _d1u, d1v: _d1v }) = self.surf.d1(x.value(1), x.value(2)) else {
            return false;
        };
        self.pts = pts;
        *f.value_mut(1) = self.nplan.xyz().dot(self.pts.xyz()) + self.the_d;
        let vref = Vec3::from_points(&self.ptgui, &self.pts);
        *f.value_mut(2) = vref.square_magnitude() - self.dis * self.dis;
        true
    }

    /// `BlendFunc_Corde::Derivatives(X, D)`.
    pub fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let Ok(occt_geom::SurfD1 { p: pts, d1u, d1v }) = self.surf.d1(x.value(1), x.value(2)) else {
            return false;
        };
        self.pts = pts;
        *d.value_mut(1, 1) = self.nplan.dot(&d1u);
        *d.value_mut(1, 2) = self.nplan.dot(&d1v);
        let vref = Vec3::from_points(&self.ptgui, &self.pts);
        *d.value_mut(2, 1) = 2.0 * vref.dot(&d1u);
        *d.value_mut(2, 2) = 2.0 * vref.dot(&d1v);
        true
    }

    /// `BlendFunc_Corde::PointOnS()`.
    pub fn point_on_s(&self) -> &Pnt {
        &self.pts
    }

    /// `BlendFunc_Corde::PointOnGuide()`.
    pub fn point_on_guide(&self) -> &Pnt {
        &self.ptgui
    }

    /// `BlendFunc_Corde::NPlan()`.
    pub fn n_plan(&self) -> &Vec3 {
        &self.nplan
    }

    /// `BlendFunc_Corde::IsTangencyPoint()`.
    pub fn is_tangency_point(&self) -> bool {
        self.istangent
    }

    /// `BlendFunc_Corde::TangentOnS()`.
    pub fn tangent_on_s(&self) -> Result<&Vec3> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_Corde::TangentOnS"));
        }
        Ok(&self.tgs)
    }

    /// `BlendFunc_Corde::Tangent2dOnS()`.
    pub fn tangent_2d_on_s(&self) -> Result<&Vec2d> {
        if self.istangent {
            return Err(Error::DomainError("BlendFunc_Corde::Tangent2dOnS"));
        }
        Ok(&self.tg2d)
    }

    /// `BlendFunc_Corde::DerFguide(Sol, DerF)`.
    pub fn der_f_guide(&mut self, sol: &Vector) -> Result<Vec2d> {
        let occt_geom::SurfD1 { p: pts, d1u: _d1u, d1v: _d1v } = self.surf.d1(sol.value(1), sol.value(2))?;
        self.pts = pts;
        let dnplan = set_linear_form_2(
            1.0 / self.normtg,
            self.d2gui,
            -(1.0 / self.normtg) * self.nplan.dot(&self.d2gui),
            self.nplan,
        );
        let temp = Vec3::from_xyz(self.pts.xyz().subtracted(self.ptgui.xyz()));
        Ok(Vec2d::new(
            dnplan.dot(&temp) - self.nplan.dot(&self.d1gui),
            -2.0 * self.d1gui.dot(&temp),
        ))
    }

    /// `BlendFunc_Corde::IsSolution(Sol, Tol)`.
    pub fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let mut secmember = Vector::new(1, 2);
        let mut valsol = Vector::new(1, 2);
        let mut gradsol = Matrix::new(1, 2, 1, 2);

        self.value(sol, &mut valsol);
        self.derivatives(sol, &mut gradsol);
        if valsol.value(1).abs() <= tol && valsol.value(2).abs() <= tol * tol {
            let Ok(occt_geom::SurfD1 { p: pts, d1u, d1v }) = self.surf.d1(sol.value(1), sol.value(2)) else {
                self.istangent = true;
                return false;
            };
            self.pts = pts;
            let dnplan = set_linear_form_2(
                1.0 / self.normtg,
                self.d2gui,
                -(1.0 / self.normtg) * self.nplan.dot(&self.d2gui),
                self.nplan,
            );
            let temp = Vec3::from_xyz(self.pts.xyz().subtracted(self.ptgui.xyz()));
            *secmember.value_mut(1) = self.nplan.dot(&self.d1gui) - dnplan.dot(&temp);
            *secmember.value_mut(2) = 2.0 * self.d1gui.dot(&temp);

            if let Ok(resol) = Gauss::new(&gradsol, 1.0e-14) {
                if resol.is_done() {
                    let mut ans = Vector::new(1, secmember.length());
                    if resol.solve(&secmember, &mut ans).is_ok() {
                        secmember = ans;
                        self.tgs = set_linear_form_2(
                            secmember.value(1),
                            d1u,
                            secmember.value(2),
                            d1v,
                        );
                        self.tg2d = Vec2d::new(secmember.value(1), secmember.value(2));
                        self.istangent = false;
                        return true;
                    }
                }
            }
            self.istangent = true;
            return true;
        }
        false
    }
}

#[inline]
pub(crate) fn set_linear_form_2(a1: f64, v1: Vec3, a2: f64, v2: Vec3) -> Vec3 {
    Vec3::new(
        a1 * v1.x() + a2 * v2.x(),
        a1 * v1.y() + a2 * v2.y(),
        a1 * v1.z() + a2 * v2.z(),
    )
}
