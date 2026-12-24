//! Port of `GeomFill_Pipe` (OCCT 8.0.2 `TKGeomAlgo/GeomFill/GeomFill_Pipe.cxx`), the "type 4" pipe:
//! a circular section of radius `R` rolled along a path between two curves (the rolling-ball tube
//! `BRepOffset_Offset` puts on an edge between two offset faces).
//!
//! The particular cases (`KPartT4`) are ported: three parallel lines of the same length give a
//! cylinder, three coaxial circles of the same opening a torus. The general case, a B-spline
//! approximated through `GeomFill_CircularBlendFunc` and `Approx_SweepApproximation`, is not ported
//! yet and answers `Error::NotImplemented`.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_geom::adaptor::{CurveType, GeomAdaptorCurve};
use occt_geom::{
    CylindricalSurface, HSurface, RectangularTrimmedSurface, Surface, ToroidalSurface,
};
use occt_gp::{elclib, precision, Ax1, Ax3, Dir, Lin, Torus, Vec3};

use crate::{Error, Result};

/// `GeomFill_PipeStatus`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PipeStatus {
    /// `GeomFill_PipeOk`
    Ok,
    /// `GeomFill_PipeNotOk`
    NotOk,
    /// `GeomFill_PlaneNotIntersectGuide`
    PlaneNotIntersectGuide,
    /// `GeomFill_ImpossibleContact`
    ImpossibleContact,
}

/// `GeomFill_Pipe` built by `Init(Path, Curve1, Curve2, Radius)` (type 4).
pub struct Pipe {
    path: GeomAdaptorCurve,
    first_sect: GeomAdaptorCurve,
    last_sect: GeomAdaptorCurve,
    radius: f64,
    surface: Option<HSurface>,
    exch_uv: bool,
    error: f64,
    status: PipeStatus,
}

impl Pipe {
    /// `GeomFill_Pipe(Path, Curve1, Curve2, Radius)` on 3D curve adaptors (each with its range).
    pub fn new(
        path: GeomAdaptorCurve,
        curve1: GeomAdaptorCurve,
        curve2: GeomAdaptorCurve,
        radius: f64,
    ) -> Self {
        Self {
            path,
            first_sect: curve1,
            last_sect: curve2,
            radius,
            surface: None,
            exch_uv: false,
            error: 0.0,
            status: PipeStatus::NotOk,
        }
    }

    /// `Perform(Tol, Polynomial, Conti, ...)` for type 4: the particular cases, else the
    /// approximated circular blend (not ported).
    pub fn perform(&mut self, _tol: f64, polynomial: bool) -> Result<()> {
        if self.status == PipeStatus::ImpossibleContact {
            return Ok(());
        }
        // OCCT's Perform(Tol, ...) tries KPartT4 whatever `Polynomial` says; only the
        // approximation honours it.
        let _ = polynomial;
        if self.kpart_t4()? {
            return Ok(());
        }
        Err(Error::NotImplemented(
            "GeomFill_Pipe: the circular blend between curves other than parallel lines or coaxial circles (GeomFill_CircularBlendFunc) is not ported",
        ))
    }

    pub fn is_done(&self) -> bool {
        self.surface.is_some()
    }

    pub fn surface(&self) -> Option<&HSurface> {
        self.surface.as_ref()
    }

    pub fn exchange_uv(&self) -> bool {
        self.exch_uv
    }

    pub fn error_on_surf(&self) -> f64 {
        self.error
    }

    pub fn status(&self) -> PipeStatus {
        self.status
    }

    /// `GeomFill_Pipe::KPartT4`.
    fn kpart_t4(&mut self) -> Result<bool> {
        let (tp, t1, t2) = (
            self.path.get_type(),
            self.first_sect.get_type(),
            self.last_sect.get_type(),
        );
        if tp == CurveType::Line && t1 == CurveType::Line && t2 == CurveType::Line {
            let a0 = *self.path.line()?.position();
            let a1 = *self.first_sect.line()?.position();
            let a2 = *self.last_sect.line()?.position();
            let (d0, d1, d2) = (*a0.direction(), *a1.direction(), *a2.direction());
            if !d0.is_equal(&d1, precision::angular()) || !d1.is_equal(&d2, precision::angular()) {
                return Ok(false);
            }
            let l0 = self.path.last_parameter() - self.path.first_parameter();
            let l1 = self.first_sect.last_parameter() - self.first_sect.first_parameter();
            let l2 = self.last_sect.last_parameter() - self.last_sect.first_parameter();
            if (l1 - l0).abs() > precision::confusion() || (l2 - l0).abs() > precision::confusion()
            {
                return Ok(false);
            }
            let p0 = self.path.value(self.path.first_parameter())?;
            let p1 = self.first_sect.value(self.first_sect.first_parameter())?;
            let p2 = self.last_sect.value(self.last_sect.first_parameter())?;
            let v1 = Dir::from_vec(Vec3::from_points(&p0, &p1))?;
            let v2 = Dir::from_vec(Vec3::from_points(&p0, &p2))?;
            if v1.dot(&d0).abs() > precision::confusion()
                || v2.dot(&d0).abs() > precision::confusion()
            {
                return Ok(false);
            }
            let zref = v1.crossed(&v2)?;
            let mut axis = Ax3::new(*a0.location(), d0, v1)?;
            if zref.dot(&d0) < 0.0 {
                axis.y_reverse();
            }
            // rotate the surface to set the iso U = 0 not in the result
            axis.rotate(&Ax1::new(p0, zref), -PI / 2.0);
            let cyl: HSurface = Arc::new(Surface::Cylinder(CylindricalSurface::new(
                axis,
                self.radius,
            )?));
            let alpha = v1.angle_with_ref(&v2, &zref);
            let trimmed = RectangularTrimmedSurface::new(
                cyl,
                PI / 2.0,
                PI / 2.0 + alpha,
                self.path.first_parameter(),
                self.path.last_parameter(),
                true,
                true,
            )?;
            self.surface = Some(Arc::new(Surface::RectangularTrimmed(trimmed)));
            self.status = PipeStatus::Ok;
            return Ok(true);
        }
        if tp == CurveType::Circle && t1 == CurveType::Circle && t2 == CurveType::Circle {
            let alp0 = self.path.first_parameter() - self.path.last_parameter();
            let alp1 = self.first_sect.first_parameter() - self.first_sect.last_parameter();
            let alp2 = self.last_sect.first_parameter() - self.last_sect.last_parameter();
            if (alp0 - alp1).abs() > precision::angular()
                || (alp0 - alp2).abs() > precision::angular()
            {
                return Ok(false);
            }
            let ci = self.path.circle()?;
            let a0 = *ci.position();
            let a1 = *self.first_sect.circle()?.position();
            let a2 = *self.last_sect.circle()?.position();
            let (d0, d1, d2) = (*a0.direction(), *a1.direction(), *a2.direction());
            let p0 = self.path.value(self.path.first_parameter())?;
            let p1 = self.first_sect.value(self.first_sect.first_parameter())?;
            let p2 = self.last_sect.value(self.last_sect.first_parameter())?;
            if !d0.is_equal(&d1, precision::angular()) || !d1.is_equal(&d2, precision::angular()) {
                return Ok(false);
            }
            let l = Lin::new(*a0.axis());
            if !l.contains(a1.location(), precision::confusion())
                || !l.contains(a2.location(), precision::confusion())
            {
                return Ok(false);
            }
            let v1 = Dir::from_vec(Vec3::from_points(&p0, &p1))?;
            let v2 = Dir::from_vec(Vec3::from_points(&p0, &p2))?;
            // gp_Vec converts to gp_Dir in V1.Dot(YRef): the test is on the unit tangent
            let yref = Dir::from_vec(elclib::circle_dn(
                self.path.first_parameter(),
                &a0,
                ci.radius(),
                1,
            ))?;
            if v1.dot(&yref).abs() > precision::confusion()
                || v2.dot(&yref).abs() > precision::confusion()
            {
                return Ok(false);
            }
            let mut t = Torus::new(Ax3::from_ax2(&a0), ci.radius(), self.radius)?;
            let xref = Dir::from_vec(Vec3::from_points(a0.location(), &p0))?;
            let mut vv1 = v1.angle_with_ref(&xref, &yref);
            let mut vv2 = v2.angle_with_ref(&xref, &yref);
            let delta_v = v2.angle_with_ref(&v1, &yref);
            if delta_v < 0.0 {
                t.v_reverse();
                vv1 = -vv1;
                vv2 = 2.0 * PI + vv1 - delta_v;
            }
            let tor: HSurface = Arc::new(Surface::Torus(ToroidalSurface::from_torus(&t)));
            let trimmed = RectangularTrimmedSurface::new(
                tor,
                self.path.first_parameter(),
                self.path.last_parameter(),
                vv1,
                vv2,
                true,
                true,
            )?;
            self.surface = Some(Arc::new(Surface::RectangularTrimmed(trimmed)));
            self.exch_uv = true;
            self.status = PipeStatus::Ok;
            return Ok(true);
        }
        Ok(false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_geom::{Circle, Curve, GeomSurface, HCurve, Line};
    use occt_gp::{Ax2, Pnt};

    fn hc(c: Curve, a: f64, b: f64) -> GeomAdaptorCurve {
        let c: HCurve = Arc::new(c);
        GeomAdaptorCurve::with_bounds(&c, a, b).unwrap()
    }

    /// Three parallel lines of one length: a quarter of the cylinder of radius 1 about the path.
    #[test]
    fn kpart_t4_lines_give_a_cylinder() {
        let line = |x: f64, z: f64| Curve::Line(Line::new(Ax1::new(Pnt::new(x, 0.0, z), Dir::DY)));
        let mut p = Pipe::new(
            hc(line(0.0, 0.0), 0.0, 8.0),
            hc(line(0.0, -1.0), 0.0, 8.0),
            hc(line(-1.0, 0.0), 0.0, 8.0),
            1.0,
        );
        p.perform(1e-4, false).unwrap();
        assert!(p.is_done());
        let s = p.surface().unwrap();
        let (u1, u2, v1, v2) = s.bounds();
        assert!((u2 - u1 - PI / 2.0).abs() < 1e-12, "a quarter turn");
        for (u, v) in [(u1, v1), (u2, v2), (0.5 * (u1 + u2), 0.5 * (v1 + v2))] {
            let q = s.value(u, v).unwrap();
            assert!(
                (q.x().hypot(q.z()) - 1.0).abs() < 1e-12,
                "on the radius-1 tube"
            );
        }
        let a = s.value(u1, v1).unwrap();
        let b = s.value(u2, v1).unwrap();
        assert!(
            a.distance(&Pnt::new(0.0, 0.0, -1.0)) < 1e-12
                || a.distance(&Pnt::new(-1.0, 0.0, 0.0)) < 1e-12
        );
        assert!(
            b.distance(&Pnt::new(0.0, 0.0, -1.0)) < 1e-12
                || b.distance(&Pnt::new(-1.0, 0.0, 0.0)) < 1e-12
        );
    }

    /// Three coaxial circles: a part of a torus, its u and v exchanged.
    #[test]
    fn kpart_t4_circles_give_a_torus() {
        let circ = |r: f64, z: f64| {
            Curve::Circle(
                Circle::new(
                    Ax2::new(Pnt::new(0.0, 0.0, z), Dir::DZ, Dir::DX).unwrap(),
                    r,
                )
                .unwrap(),
            )
        };
        let mut p = Pipe::new(
            hc(circ(5.0, 0.0), 0.0, 2.0 * PI),
            hc(circ(5.0, 1.0), 0.0, 2.0 * PI),
            hc(circ(6.0, 0.0), 0.0, 2.0 * PI),
            1.0,
        );
        p.perform(1e-4, false).unwrap();
        assert!(p.is_done());
        assert!(p.exchange_uv());
        let s = p.surface().unwrap();
        let (u1, u2, v1, v2) = s.bounds();
        for (u, v) in [(u1, v1), (u2, v2), (0.5 * (u1 + u2), 0.5 * (v1 + v2))] {
            let q = s.value(u, v).unwrap();
            let d = (q.x().hypot(q.y()) - 5.0).hypot(q.z());
            assert!(
                (d - 1.0).abs() < 1e-12,
                "on the tube of radius 1 about the circle of radius 5"
            );
        }
    }
}
