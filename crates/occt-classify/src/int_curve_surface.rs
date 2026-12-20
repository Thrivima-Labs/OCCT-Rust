//! IntCurveSurface_HInter::Perform(curve, surface) for a straight line (an unbounded Geom_Line in a
//! GeomAdaptor_Curve) against a face's BRepAdaptor_Surface, the call IntCurvesFace_Intersector makes for analytic
//! surfaces: IntCurveSurface_Inter.pxx (Perform, PerformBounds, PerformConicSurfLine, AppendIntAna) and
//! IntCurveSurface_InterUtils.pxx (ProcessIntAna, ProcessLinTorus, ComputeAppendPoint, ComputeTransitions,
//! ComputeParamsOnQuadric, DecomposeSurfaceIntervals, ClampUVParameters), with IntCurveSurface_Intersection::Append.
//!
//! Planes, cylinders, spheres, tori and cones (not near-flat ones) are solved with IntAna. The polyhedral path
//! (other surfaces, and cones with a half-angle near pi/2) needs Intf_Tool and the polyhedron: not ported,
//! `Error::NotImplemented`.

use occt_geom::SurfaceType;
use occt_gp::{elclib, elslib, precision, Lin, Pnt, Vec3};
use occt_intana::{IntConicQuad, IntLinTorus, Quadric};
use std::f64::consts::PI;

use crate::util::BRepAdaptorSurface;
use crate::{Error, Result};

const THE_TOLTANGENCY: f64 = 0.00000001;
const THE_TOLERANCE_ANGULAIRE: f64 = 1.0e-12;

/// IntCurveSurface_TransitionOnCurve
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TransitionOnCurve {
    Tangent,
    In,
    Out,
}

/// IntCurveSurface_IntersectionPoint
#[derive(Clone, Copy, Debug)]
pub struct CSPoint {
    pub p: Pnt,
    pub u: f64,
    pub v: f64,
    pub w: f64,
    pub trans: TransitionOnCurve,
}

/// IntCurveSurface_HInter (the line case).
#[derive(Clone, Debug, Default)]
pub struct LineSurfInter {
    pub done: bool,
    pub parallel: bool,
    pub points: Vec<CSPoint>,
}

#[inline]
fn param_equal(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-8
}

impl LineSurfInter {
    /// IntCurveSurface_Intersection::Append(Point): skips a point equal in (u, v, w) and transition to a kept one.
    fn append(&mut self, p: CSPoint) {
        for q in &self.points {
            if param_equal(p.u, q.u) && param_equal(p.v, q.v) && param_equal(p.w, q.w) && p.trans == q.trans {
                return;
            }
        }
        self.points.push(p);
    }

    /// Perform(curve, surface) with the curve an unbounded line.
    pub fn perform(line: &Lin, s: &BRepAdaptorSurface) -> Result<LineSurfInter> {
        let mut me = LineSurfInter { done: true, ..Default::default() };
        // DecomposeSurfaceIntervals: the elementary surfaces have one C2 interval.
        let (mut u1, mut u2, mut v1, mut v2) =
            (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter());
        // ClampUVParameters (the bounds only feed the polyhedral path).
        const LIM: f64 = 1.0e50;
        if u1 < -LIM {
            u1 = -LIM;
        }
        if u2 > LIM {
            u2 = LIM;
        }
        if v1 < -LIM {
            v1 = -LIM;
        }
        if v2 > LIM {
            v2 = LIM;
        }
        let _ = (u1, u2, v1, v2);
        match s.get_type() {
            SurfaceType::Plane => {
                let ana = IntConicQuad::lin_pln(line, &s.plane()?, THE_TOLERANCE_ANGULAIRE, 0.0, 0.0);
                me.append_int_ana(line, s, &ana)?;
            }
            SurfaceType::Cylinder => {
                let ana = IntConicQuad::lin_quadric(line, &Quadric::from_cylinder(&s.cylinder()?));
                me.append_int_ana(line, s, &ana)?;
            }
            SurfaceType::Sphere => {
                let ana = IntConicQuad::lin_quadric(line, &Quadric::from_sphere(&s.sphere()?));
                me.append_int_ana(line, s, &ana)?;
            }
            SurfaceType::Torus => {
                let it = IntLinTorus::new(line, &s.torus()?);
                if !it.is_done() {
                    return Err(Error::NotImplemented("IntCurveSurface: line/torus polyhedral fallback"));
                }
                let mut pts = Vec::new();
                for i in 1..=it.nb_points()? {
                    let w = it.param_on_line(i)?;
                    let (fi, theta) = it.param_on_torus(i)?;
                    if let Some(p) = compute_append_point(line, w, s, fi, theta)? {
                        pts.push(p);
                    }
                }
                for p in pts {
                    me.append(p);
                }
            }
            SurfaceType::Cone => {
                let correction = 1.0e5 * precision::angular();
                let cn = s.cone()?;
                if cn.semi_angle().abs() < PI / 2.0 - correction {
                    let ana = IntConicQuad::lin_quadric(line, &Quadric::from_cone(&cn));
                    me.append_int_ana(line, s, &ana)?;
                } else {
                    return Err(Error::NotImplemented("IntCurveSurface: polyhedral path (near-flat cone)"));
                }
            }
            _ => return Err(Error::NotImplemented("IntCurveSurface: polyhedral path (non-analytic surface)")),
        }
        Ok(me)
    }

    /// AppendIntAna with ProcessIntAna.
    fn append_int_ana(&mut self, line: &Lin, s: &BRepAdaptorSurface, ana: &IntConicQuad) -> Result<()> {
        if !ana.is_done() {
            return Ok(());
        }
        if ana.is_in_quadric()? || ana.is_parallel()? {
            self.parallel = true;
            return Ok(());
        }
        let mut pts = Vec::new();
        for i in 1..=ana.nb_points()? {
            let p = *ana.point(i)?;
            let w = ana.param_on_conic(i)?;
            let (u, v) = params_on_quadric(s, &p)?;
            if let Some(pt) = compute_append_point(line, w, s, u, v)? {
                pts.push(pt);
            }
        }
        for p in pts {
            self.append(p);
        }
        Ok(())
    }
}

/// ComputeParamsOnQuadric
fn params_on_quadric(s: &BRepAdaptorSurface, p: &Pnt) -> Result<(f64, f64)> {
    Ok(match s.get_type() {
        SurfaceType::Plane => elslib::parameters_pln(&s.plane()?, p),
        SurfaceType::Cylinder => elslib::parameters_cylinder(&s.cylinder()?, p),
        SurfaceType::Cone => elslib::parameters_cone(&s.cone()?, p),
        SurfaceType::Sphere => elslib::parameters_sphere(&s.sphere()?, p),
        // OCCT leaves u, v uninitialised here; no caller reaches it.
        _ => (0.0, 0.0),
    })
}

/// ComputeAppendPoint for the unbounded line.
fn compute_append_point(line: &Lin, lw: f64, s: &BRepAdaptorSurface, su: f64, sv: f64) -> Result<Option<CSPoint>> {
    let w0 = -precision::infinite();
    let w1 = precision::infinite();
    let u0 = s.first_u_parameter();
    let u1 = s.last_u_parameter();
    let v0 = s.first_v_parameter();
    let v1 = s.last_v_parameter();
    let (w, mut u, mut v) = (lw, su, sv);
    if (w0 - w) >= THE_TOLTANGENCY || (w - w1) >= THE_TOLTANGENCY {
        return Ok(None);
    }
    let st = s.get_type();
    if s.is_u_periodic() || st == SurfaceType::Cylinder || st == SurfaceType::Cone || st == SurfaceType::Sphere {
        u = elclib::in_period(u, u0, u0 + s.u_period()?);
    }
    if s.is_v_periodic() {
        v = elclib::in_period(v, v0, v0 + s.v_period()?);
    }
    if (u0 - u) >= THE_TOLTANGENCY || (u - u1) >= THE_TOLTANGENCY {
        return Ok(None);
    }
    if (v0 - v) >= THE_TOLTANGENCY || (v - v1) >= THE_TOLTANGENCY {
        return Ok(None);
    }
    let trans = compute_transitions(line, w, s, u, v)?;
    let p = elclib::value_lin(w, line);
    Ok(Some(CSPoint { p, u, v, w, trans }))
}

fn scale_direction(v: &mut Vec3) -> bool {
    let scale = v.x().abs().max(v.y().abs()).max(v.z().abs());
    if scale == 0.0 {
        return false;
    }
    *v = Vec3::new(v.x() / scale, v.y() / scale, v.z() / scale);
    true
}

/// ComputeTransitions
fn compute_transitions(line: &Lin, w: f64, s: &BRepAdaptorSurface, u: f64, v: f64) -> Result<TransitionOnCurve> {
    let (_, mut d1u, mut d1v) = s.d1(u, v)?;
    if !scale_direction(&mut d1u) || !scale_direction(&mut d1v) {
        return Ok(TransitionOnCurve::Tangent);
    }
    let mut nsurf = d1u.crossed(&d1v);
    let (_, mut dc) = elclib::line_d1(w, line.position());
    if scale_direction(&mut nsurf) && scale_direction(&mut dc) {
        let dot = nsurf.dot(&dc);
        let sq_tol =
            THE_TOLERANCE_ANGULAIRE * THE_TOLERANCE_ANGULAIRE * nsurf.square_magnitude() * dc.square_magnitude();
        if dot * dot > sq_tol {
            Ok(if dot < 0.0 { TransitionOnCurve::In } else { TransitionOnCurve::Out })
        } else {
            Ok(TransitionOnCurve::Tangent)
        }
    } else {
        Ok(TransitionOnCurve::Tangent)
    }
}
