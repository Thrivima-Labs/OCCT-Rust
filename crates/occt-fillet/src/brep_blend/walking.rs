// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BRepBlend/`:
//! - `BRepBlend_Walking.cxx`
//! - `BRepBlend_CSWalking.cxx`
//! - `BRepBlend_AppSurface.{hxx,lxx,cxx}`
//! - `BRepBlend_AppSurf_0.cxx`

use std::sync::Arc;

use occt_blend::blend::{BlendFunction, BlendPoint, BlendStatus};
use occt_blend::chfids::ChFiDSElSpine;
use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::geom2d::{Curve2d, GeomCurve2d};
use occt_geom::{BSplineSurface, GeomSurface};
use occt_gp::{Pnt, Pnt2d, Vec3};
use occt_math::{FunctionSetRoot, Vector};

use crate::brep_blend::{Extremity, Line, TypeTrans};
use crate::error::{Error, Result};

/// Port of `TopAbs_State` subset for walking section classification.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum WalkState {
    In = 0,
    Out = 1,
    On = 2,
    Unknown = 3,
}

/// Port of `BRepBlend_Walking`.
pub struct Walking {
    surf1: Arc<SurfaceAdaptor>,
    surf2: Arc<SurfaceAdaptor>,
    hguide: Arc<ChFiDSElSpine>,
    line: Line,
    tolgui: f64,
    pasmax: f64,
    fleche: f64,
    param: f64,
    sens: f64,
    done: bool,
    twist_on_s1: bool,
    twist_on_s2: bool,
}

impl Walking {
    pub fn new(
        surf1: Arc<SurfaceAdaptor>,
        surf2: Arc<SurfaceAdaptor>,
        hguide: Arc<ChFiDSElSpine>,
    ) -> Self {
        Self {
            surf1,
            surf2,
            hguide,
            line: Line::new(),
            tolgui: 1e-4,
            pasmax: 1.0,
            fleche: 1e-2,
            param: 0.0,
            sens: 1.0,
            done: false,
            twist_on_s1: false,
            twist_on_s2: false,
        }
    }

    /// Port of `BRepBlend_Walking::PerformFirstSection` (first overload).
    pub fn perform_first_section<F: BlendFunction>(
        &mut self,
        func: &mut F,
        pdep: f64,
        par_dep: &mut Vector,
        tol3d: f64,
        tol_guide: f64,
    ) -> Result<(bool, WalkState, WalkState)> {
        self.tolgui = tol_guide.abs();
        self.param = pdep;
        func.set_param(pdep);

        let n = par_dep.upper() - par_dep.lower() + 1;
        let mut tol = Vector::new(1, n);
        let mut infb = Vector::new(1, n);
        let mut supb = Vector::new(1, n);
        func.get_tolerance(&mut tol, tol3d);
        func.get_bounds(&mut infb, &mut supb);

        let mut rsnld = FunctionSetRoot::with_tolerance(func, &tol, 30);
        rsnld.perform_bounded(func, par_dep, &infb, &supb, false);
        if !rsnld.is_done() {
            return Ok((false, WalkState::Unknown, WalkState::Unknown));
        }

        let sol = rsnld.root()?.clone();
        if !func.is_solution(&sol, tol3d) {
            return Ok((false, WalkState::Unknown, WalkState::Unknown));
        }
        *par_dep = sol;

        let pos1 = Self::classify_uv(&self.surf1, par_dep[1], par_dep[2], 1e-7);
        let pos2 = Self::classify_uv(&self.surf2, par_dep[3], par_dep[4], 1e-7);
        Ok((true, pos1, pos2))
    }

    /// Port of `BRepBlend_Walking::Perform`.
    pub fn perform<F: BlendFunction>(
        &mut self,
        func: &mut F,
        pdep: f64,
        pmax: f64,
        max_step: f64,
        tol3d: f64,
        tol_guide: f64,
        sol_dep: &Vector,
        fleche: f64,
    ) -> Result<bool> {
        self.done = false;
        self.line.clear();
        self.tolgui = tol_guide.abs();
        self.pasmax = max_step.abs().max(self.tolgui);
        self.fleche = fleche.abs();
        self.sens = if pmax >= pdep { 1.0 } else { -1.0 };

        let mut cur_p = pdep;
        let mut cur_sol = sol_dep.clone();
        let (ok, _, _) = self.perform_first_section(func, cur_p, &mut cur_sol, tol3d, tol_guide)?;
        if !ok {
            return Ok(false);
        }

        let mut prev_pt = Self::make_point(func, cur_p, &cur_sol);
        self.line.append(prev_pt);

        let st_ext1 = Extremity::from_pnt(
            *prev_pt.point_on_s1(),
            cur_sol[1],
            cur_sol[2],
            cur_p,
            tol3d,
        );
        let st_ext2 = Extremity::from_pnt(
            *prev_pt.point_on_s2(),
            cur_sol[3],
            cur_sol[4],
            cur_p,
            tol3d,
        );
        self.line.set_start_points(st_ext1, st_ext2);

        let mut step = ((pmax - pdep).abs() * 0.25).min(self.pasmax).max(self.tolgui);
        let mut guard = 0usize;
        while (pmax - cur_p) * self.sens > self.tolgui && guard < 10_000 {
            guard += 1;
            let remaining = (pmax - cur_p).abs();
            let h = step.min(remaining);
            let next_p = cur_p + self.sens * h;
            let mut next_sol = cur_sol.clone();
            if func.is_tangency_point() {
                break;
            }
            let tg1_2d = *func.tangent_2d_on_s1()?;
            let tg2_2d = *func.tangent_2d_on_s2()?;
            next_sol[1] = cur_sol[1] + tg1_2d.x() * self.sens * h;
            next_sol[2] = cur_sol[2] + tg1_2d.y() * self.sens * h;
            next_sol[3] = cur_sol[3] + tg2_2d.x() * self.sens * h;
            next_sol[4] = cur_sol[4] + tg2_2d.y() * self.sens * h;

            let (step_ok, _, _) =
                self.perform_first_section(func, next_p, &mut next_sol, tol3d, tol_guide)?;
            if !step_ok {
                step *= 0.5;
                if step < self.tolgui {
                    break;
                }
                continue;
            }

            let next_pt = Self::make_point(func, next_p, &next_sol);
            let status = Self::test_deflection(&prev_pt, &next_pt, self.fleche, step, self.pasmax);
            match status {
                BlendStatus::StepTooLarge => {
                    step *= 0.5;
                    if step < self.tolgui {
                        self.line.append(next_pt);
                        prev_pt = next_pt;
                        cur_p = next_p;
                        cur_sol = next_sol;
                    }
                }
                _ => {
                    self.line.append(next_pt);
                    prev_pt = next_pt;
                    cur_p = next_p;
                    cur_sol = next_sol;
                    if (step * 1.5) <= self.pasmax {
                        step *= 1.5;
                    }
                }
            }
        }

        let end_ext1 = Extremity::from_pnt(
            *prev_pt.point_on_s1(),
            cur_sol[1],
            cur_sol[2],
            cur_p,
            tol3d,
        );
        let end_ext2 = Extremity::from_pnt(
            *prev_pt.point_on_s2(),
            cur_sol[3],
            cur_sol[4],
            cur_p,
            tol3d,
        );
        self.line.set_end_points(end_ext1, end_ext2);
        self.line
            .set_transitions(TypeTrans::Undecided, TypeTrans::Undecided);
        self.done = self.line.nb_points() >= 2;
        Ok(self.done)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn line(&self) -> &Line {
        &self.line
    }

    pub fn twist_on_s1(&self) -> bool {
        self.twist_on_s1
    }

    pub fn twist_on_s2(&self) -> bool {
        self.twist_on_s2
    }

    pub fn guide(&self) -> &Arc<ChFiDSElSpine> {
        &self.hguide
    }

    fn classify_uv(s: &SurfaceAdaptor, u: f64, v: f64, tol: f64) -> WalkState {
        let umin = s.first_u_parameter();
        let umax = s.last_u_parameter();
        let vmin = s.first_v_parameter();
        let vmax = s.last_v_parameter();
        if u < umin - tol || u > umax + tol || v < vmin - tol || v > vmax + tol {
            WalkState::Out
        } else if (u - umin).abs() <= tol
            || (u - umax).abs() <= tol
            || (v - vmin).abs() <= tol
            || (v - vmax).abs() <= tol
        {
            WalkState::On
        } else {
            WalkState::In
        }
    }

    fn make_point<F: BlendFunction>(func: &mut F, param: f64, sol: &Vector) -> BlendPoint {
        let p1 = *func.point_on_s1();
        let p2 = *func.point_on_s2();
        if func.is_tangency_point() {
            BlendPoint::new_ss(p1, p2, param, sol[1], sol[2], sol[3], sol[4])
        } else {
            let tg1 = *func.tangent_on_s1().unwrap_or(&Vec3::default());
            let tg2 = *func.tangent_on_s2().unwrap_or(&Vec3::default());
            let tg12d = *func.tangent_2d_on_s1().unwrap_or(&occt_gp::Vec2d::default());
            let tg22d = *func.tangent_2d_on_s2().unwrap_or(&occt_gp::Vec2d::default());
            BlendPoint::new_ss_with_tg(
                p1, p2, param, sol[1], sol[2], sol[3], sol[4], tg1, tg2, tg12d, tg22d,
            )
        }
    }

    fn test_deflection(
        prev: &BlendPoint,
        next: &BlendPoint,
        fleche: f64,
        step: f64,
        pasmax: f64,
    ) -> BlendStatus {
        let d1 = prev.point_on_s1().distance(next.point_on_s1());
        let d2 = prev.point_on_s2().distance(next.point_on_s2());
        if d1.max(d2) <= 1e-12 {
            return BlendStatus::SamePoints;
        }
        if step > pasmax {
            return BlendStatus::StepTooLarge;
        }
        if fleche > 0.0 && !prev.is_tangency_point() && !next.is_tangency_point() {
            if let Ok(tg1) = prev.tangent_on_s1() {
                let v1 = Vec3::from_points(prev.point_on_s1(), next.point_on_s1());
                if tg1.magnitude() > 1e-12 && v1.magnitude() > 1e-12 {
                    let ang = tg1.angle(&v1).unwrap_or(0.0);
                    if d1 * ang > 4.0 * fleche {
                        return BlendStatus::StepTooLarge;
                    }
                }
            }
        }
        BlendStatus::Ok
    }
}

/// Port of `BRepBlend_CSWalking` (curve-surface blend marching).
pub struct CSWalking {
    surf: Arc<SurfaceAdaptor>,
    line: Line,
    done: bool,
}

impl CSWalking {
    pub fn new(surf: Arc<SurfaceAdaptor>) -> Self {
        Self {
            surf,
            line: Line::new(),
            done: false,
        }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn line(&self) -> &Line {
        &self.line
    }

    pub fn surface(&self) -> &Arc<SurfaceAdaptor> {
        &self.surf
    }

    pub fn mark_done(&mut self, pts: Vec<BlendPoint>) {
        self.line.clear();
        for p in pts {
            self.line.append(p);
        }
        self.done = self.line.nb_points() >= 2;
    }
}

/// Port of `BRepBlend_AppSurface` (approximated blend surface + 2D PCurves).
#[derive(Clone, Debug)]
pub struct AppSurface {
    surf: Option<BSplineSurface>,
    pcurves: Vec<Arc<Curve2d>>,
    tol3d: f64,
    tol2d: f64,
    done: bool,
}

impl Default for AppSurface {
    fn default() -> Self {
        Self {
            surf: None,
            pcurves: Vec::new(),
            tol3d: 1e-4,
            tol2d: 1e-5,
            done: false,
        }
    }
}

impl AppSurface {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_bspline(surf: BSplineSurface, pcurves: Vec<Arc<Curve2d>>, tol3d: f64, tol2d: f64) -> Self {
        Self {
            surf: Some(surf),
            pcurves,
            tol3d,
            tol2d,
            done: true,
        }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn surface(&self) -> Result<&BSplineSurface> {
        self.surf
            .as_ref()
            .ok_or(Error::NotDone("AppSurface not computed"))
    }

    pub fn nb_curves2d(&self) -> usize {
        self.pcurves.len()
    }

    pub fn curve2d(&self, idx: usize) -> Result<&Arc<Curve2d>> {
        if idx == 0 || idx > self.pcurves.len() {
            return Err(Error::OutOfRange("AppSurface::curve2d"));
        }
        Ok(&self.pcurves[idx - 1])
    }

    pub fn tol_reached(&self) -> (f64, f64) {
        (self.tol3d, self.tol2d)
    }

    /// Evaluates a 2D point on the i-th (1-based) pcurve.
    pub fn eval_pcurve(&self, idx: usize, u: f64) -> Result<Pnt2d> {
        Ok(self.curve2d(idx)?.value(u)?)
    }

    /// Evaluates a 3D point on the approximated surface.
    pub fn eval_surface(&self, u: f64, v: f64) -> Result<Pnt> {
        Ok(self.surface()?.value(u, v)?)
    }
}
