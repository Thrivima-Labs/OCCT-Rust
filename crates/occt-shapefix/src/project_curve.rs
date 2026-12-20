// Port of OCCT 8.0.2 TKShHealing/ShapeConstruct/ShapeConstruct_ProjectCurveOnSurface.{hxx,cxx} (core subset)
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Private helper implementing the core of `ShapeConstruct_ProjectCurveOnSurface` used by
//! `ShapeFix_Edge::FixAddPCurve`.
//!
//! Uses `occt-projapprox::projected_curve::ProjectedCurve` and `ShapeAnalysisSurface` for analytic
//! and ProjLib projection, plus `Geom2dApiInterpolate` fallback for sampled UV projection.

use std::sync::Arc;

use occt_approx::interpolate::Geom2dApiInterpolate;
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{
    Curve, GeomAdaptorCurve, GeomCurve, GeomSurface, HCurve, HSurface, Surface, TrimmedCurve,
};
use occt_gp::{precision, Dir2d, Pnt2d, Vec2d};
use occt_projapprox::geom_proj_lib;
use occt_projapprox::projected_curve::ProjectedCurve;
use occt_shapeanalysis::shape_analysis::{adjust_by_period, ShapeAnalysisSurface};
use occt_shapeanalysis::shape_extend::{decode_status, encode_status, Status};

/// `ShapeConstruct_ProjectCurveOnSurface` (core subset for `ShapeFix_Edge`).
pub struct ProjectCurveOnSurface {
    surf: Option<HSurface>,
    preci: f64,
    status: i32,
    build_curve_mode: bool,
    adjust_over_db_mode: i32,
}

impl Clone for ProjectCurveOnSurface {
    fn clone(&self) -> Self {
        Self {
            surf: self.surf.clone(),
            preci: self.preci,
            status: self.status,
            build_curve_mode: self.build_curve_mode,
            adjust_over_db_mode: self.adjust_over_db_mode,
        }
    }
}

impl Default for ProjectCurveOnSurface {
    fn default() -> Self {
        Self {
            surf: None,
            preci: precision::confusion(),
            status: encode_status(Status::Ok),
            build_curve_mode: false,
            adjust_over_db_mode: 0,
        }
    }
}

impl ProjectCurveOnSurface {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn init_surface(&mut self, surf: HSurface, preci: f64) {
        self.surf = Some(surf);
        self.preci = preci;
        self.status = encode_status(Status::Ok);
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.preci = preci;
    }

    pub fn set_build_curve_mode(&mut self, mode: bool) {
        self.build_curve_mode = mode;
    }

    pub fn set_adjust_over_db_mode(&mut self, mode: i32) {
        self.adjust_over_db_mode = mode;
    }

    pub fn status(&self, st: Status) -> bool {
        decode_status(self.status, st)
    }

    /// `ShapeConstruct_ProjectCurveOnSurface::Perform`.
    pub fn perform(
        &mut self,
        c3d: &HCurve,
        first: f64,
        last: f64,
        _tol_first: f64,
        _tol_last: f64,
    ) -> Option<HCurve2d> {
        self.status = encode_status(Status::Ok);
        let surf = self.surf.clone()?;

        // 1. Try analytic projection (planes & elementary surfaces via ProjLib).
        let is_bounded =
            !precision::is_infinite(c3d.first_parameter()) && !precision::is_infinite(c3d.last_parameter());
        let c3d_trim: HCurve = if is_bounded {
            c3d.clone()
        } else {
            Arc::new(Curve::Trimmed(
                TrimmedCurve::new(c3d.clone(), first, last, true, true).ok()?,
            ))
        };

        if let Some(c2d) = self.project_analytic(&c3d_trim, &surf) {
            self.status |= encode_status(Status::Done1);
            return Some(c2d);
        }

        // 2. Try ProjLib_ProjectedCurve directly on the surface.
        if let Some(c2d) = self.perform_by_proj_lib(c3d, first, last) {
            return Some(c2d);
        }

        // 3. Fallback: sample 3D curve, project points to UV using ShapeAnalysisSurface,
        //    unwrap periodic jumps, and interpolate via Geom2dAPI_Interpolate.
        let mut sas_mut = ShapeAnalysisSurface::new(surf);
        let ncontrol = 23usize;
        let mut pts2d: Vec<Pnt2d> = Vec::with_capacity(ncontrol);
        let mut params: Vec<f64> = Vec::with_capacity(ncontrol);
        let (uf, ul, vf, vl) = sas_mut.bounds();
        let u_per = sas_mut.surface().is_u_periodic();
        let v_per = sas_mut.surface().is_v_periodic();
        let u_period = if u_per { ul - uf } else { 0.0 };
        let v_period = if v_per { vl - vf } else { 0.0 };

        for i in 0..ncontrol {
            let t = if i == 0 {
                first
            } else if i == ncontrol - 1 {
                last
            } else {
                first + (last - first) * (i as f64) / ((ncontrol - 1) as f64)
            };
            let p3 = c3d.value(t).ok()?;
            let mut uv = if i == 0 {
                sas_mut.value_of_uv(p3, self.preci)
            } else {
                sas_mut.next_value_of_uv(pts2d[i - 1], p3, self.preci, self.preci * 100.0)
            };
            if i > 0 {
                let prev = pts2d[i - 1];
                if u_per && u_period > 0.0 {
                    uv.set_x(uv.x() + adjust_by_period(uv.x(), prev.x(), u_period));
                }
                if v_per && v_period > 0.0 {
                    uv.set_y(uv.y() + adjust_by_period(uv.y(), prev.y(), v_period));
                }
            }
            pts2d.push(uv);
            params.push(t);
        }

        // Check if points form a 2D line.
        if let Some(line) = fit_line_2d(&pts2d, self.preci) {
            self.status |= encode_status(Status::Done2);
            return Some(line);
        }

        if let Ok(mut interp) =
            Geom2dApiInterpolate::new(&pts2d, false, precision::p_confusion())
        {
            if interp.perform().is_ok() && interp.is_done() {
                if let Ok(bs) = interp.curve() {
                    self.status |= encode_status(Status::Done2);
                    return Some(Arc::new(Curve2d::BSpline(bs.clone())));
                }
            }
        }

        self.status |= encode_status(Status::Fail1);
        None
    }

    /// `ShapeConstruct_ProjectCurveOnSurface::PerformByProjLib`.
    pub fn perform_by_proj_lib(&mut self, c3d: &HCurve, first: f64, last: f64) -> Option<HCurve2d> {
        let surf = self.surf.as_ref()?;
        let sas = ShapeAnalysisSurface::new(surf.clone());
        let s_adapt = SurfaceAdaptor::Geom(sas.adaptor3d().clone());
        let Ok(mut gac) = GeomAdaptorCurve::new(c3d) else {
            return None;
        };
        let _ = gac.load_with_bounds(c3d, first, last);
        let c_adapt = CurveAdaptor::Geom(gac);
        let proj = ProjectedCurve::with_default_tolerance(&s_adapt, &c_adapt).ok()?;
        if !proj.is_done() {
            self.status = encode_status(Status::Fail2);
            return None;
        }
        let c2d = proj.make_curve().ok()?;
        self.status = encode_status(Status::Done1);
        Some(c2d)
    }

    fn project_analytic(&self, c3d: &HCurve, surf: &HSurface) -> Option<HCurve2d> {
        let plane = match surf.as_ref() {
            Surface::Plane(p) => Some(*p),
            Surface::RectangularTrimmed(rts) => match rts.basis_surface().as_ref() {
                Surface::Plane(p) => Some(*p),
                _ => None,
            },
            Surface::Offset(os) => match os.basis_surface().as_ref() {
                Surface::Plane(p) => Some(*p),
                _ => None,
            },
            _ => None,
        }?;

        let pos = plane.position();
        let proj_c = geom_proj_lib::project_on_plane(c3d, pos, pos.direction(), true)
            .ok()
            .flatten()?;
        let sas = ShapeAnalysisSurface::new(surf.clone());
        let s_adapt = SurfaceAdaptor::Geom(sas.adaptor3d().clone());
        let gac = GeomAdaptorCurve::new(&proj_c).ok()?;
        let c_adapt = CurveAdaptor::Geom(gac);
        let proj = ProjectedCurve::with_default_tolerance(&s_adapt, &c_adapt).ok()?;
        if !proj.is_done() {
            return None;
        }
        let res = proj.make_curve().ok()?;
        if let Curve2d::Trimmed(tc) = res.as_ref() {
            return Some(tc.basis_curve().clone());
        }
        Some(res)
    }
}

fn fit_line_2d(pts: &[Pnt2d], tol: f64) -> Option<HCurve2d> {
    if pts.len() < 2 {
        return None;
    }
    let p0 = pts[0];
    let p1 = pts[pts.len() - 1];
    let dx = p1.x() - p0.x();
    let dy = p1.y() - p0.y();
    let len = (dx * dx + dy * dy).sqrt();
    if len <= precision::confusion() {
        return None;
    }
    let dir = Vec2d::new(dx / len, dy / len);
    let nx = -dir.y();
    let ny = dir.x();
    for p in pts {
        let d = ((p.x() - p0.x()) * nx + (p.y() - p0.y()) * ny).abs();
        if d > tol.max(precision::p_confusion()) {
            return None;
        }
    }
    let d2 = Dir2d::new(dir.x(), dir.y()).ok()?;
    let l = Line2d::new(occt_gp::Ax2d::new(p0, d2));
    Some(Arc::new(Curve2d::Line(l)))
}
