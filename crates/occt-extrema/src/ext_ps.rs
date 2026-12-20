//! Extrema_ExtPS (ModelingData/TKGeomBase/Extrema/Extrema_ExtPS.cxx) on a GeomAdaptor_Surface, and
//! GeomAPI_ProjectPointOnSurf (ModelingAlgorithms/TKGeomAlgo/GeomAPI).
//!
//! Ported: planes, cylinders, cones, spheres and tori (Extrema_ExtPElS), with TreatSolution's moving of the
//! solutions into the periods and filtering by the bounds. Not ported: extrusion and revolution surfaces
//! (Extrema_ExtPExtS / ExtPRevS) and the other kinds (Extrema_GenExtPS): `Err(NotImplemented)`. Initialize's
//! IsoIsDeg sampling only sizes GenExtPS's grid, so it is not run for the elementary kinds.

use occt_geom::{GeomAdaptorSurface, GeomSurface, HSurface, SurfaceType};
use occt_gp::{elclib, precision, Pnt};

use crate::ext_pels::ExtPElS;
use crate::{Error, POnSurf, Result};

/// Extrema_ExtPS
#[derive(Clone, Debug)]
pub struct ExtPS {
    done: bool,
    uinf: f64,
    usup: f64,
    vinf: f64,
    vsup: f64,
    tolu: f64,
    tolv: f64,
    points: Vec<POnSurf>,
    sq_dist: Vec<f64>,
}

impl ExtPS {
    /// Extrema_ExtPS(P, S, TolU, TolV): on the adaptor's bounds.
    pub fn new(p: &Pnt, s: &GeomAdaptorSurface, tol_u: f64, tol_v: f64) -> Result<Self> {
        Self::with_bounds(
            p,
            s,
            s.first_u_parameter(),
            s.last_u_parameter(),
            s.first_v_parameter(),
            s.last_v_parameter(),
            tol_u,
            tol_v,
        )
    }

    /// Extrema_ExtPS(P, S, Uinf, Usup, Vinf, Vsup, TolU, TolV)
    #[allow(clippy::too_many_arguments)]
    pub fn with_bounds(
        p: &Pnt,
        s: &GeomAdaptorSurface,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
        tol_u: f64,
        tol_v: f64,
    ) -> Result<Self> {
        // Initialize: infinite bounds become +-1e10.
        let fix = |x: f64, neg: bool| {
            if neg && precision::is_negative_infinite(x) {
                -1e10
            } else if !neg && precision::is_positive_infinite(x) {
                1e10
            } else {
                x
            }
        };
        let mut e = ExtPS {
            done: false,
            uinf: fix(uinf, true),
            usup: fix(usup, false),
            vinf: fix(vinf, true),
            vsup: fix(vsup, false),
            tolu: tol_u,
            tolv: tol_v,
            points: Vec::new(),
            sq_dist: Vec::new(),
        };
        e.perform(p, s)?;
        Ok(e)
    }

    /// Perform(P)
    pub fn perform(&mut self, p: &Pnt, s: &GeomAdaptorSurface) -> Result<()> {
        self.points.clear();
        self.sq_dist.clear();
        let mut ext = ExtPElS::new();
        let tol = precision::confusion();
        match s.get_type() {
            SurfaceType::Cylinder => ext.perform_cylinder(p, &s.cylinder()?, tol)?,
            SurfaceType::Plane => ext.perform_plane(p, &s.plane()?, tol),
            SurfaceType::Cone => ext.perform_cone(p, &s.cone()?, tol)?,
            SurfaceType::Sphere => ext.perform_sphere(p, &s.sphere()?, tol)?,
            SurfaceType::Torus => ext.perform_torus(p, &s.torus()?, tol)?,
            SurfaceType::SurfaceOfExtrusion => return Err(Error::NotImplemented("Extrema_ExtPExtS")),
            SurfaceType::SurfaceOfRevolution => return Err(Error::NotImplemented("Extrema_ExtPRevS")),
            _ => return Err(Error::NotImplemented("Extrema_GenExtPS")),
        }
        self.done = ext.is_done();
        if self.done {
            for i in 1..=ext.nb_ext()? {
                self.treat_solution(s, &ext.point(i)?, ext.square_distance(i)?)?;
            }
        }
        Ok(())
    }

    /// TreatSolution(PS, Val)
    fn treat_solution(&mut self, s: &GeomAdaptorSurface, ps: &POnSurf, val: f64) -> Result<()> {
        let (mut u, mut v) = ps.parameter();
        if s.is_u_periodic() {
            let per = s.u_period()?;
            u = elclib::in_period(u, self.uinf, self.uinf + per);
            if u > self.usup + self.tolu {
                u -= per;
            }
            if u < self.uinf - self.tolu {
                u += per;
            }
        }
        if s.is_v_periodic() {
            let per = s.v_period()?;
            v = elclib::in_period(v, self.vinf, self.vinf + per);
            if v > self.vsup + self.tolv {
                v -= per;
            }
            if v < self.vinf - self.tolv {
                v += per;
            }
        }
        if (self.uinf - u) <= self.tolu && (u - self.usup) <= self.tolu && (self.vinf - v) <= self.tolv && (v - self.vsup) <= self.tolv {
            self.points.push(POnSurf::new(u, v, ps.value()));
            self.sq_dist.push(val);
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtPS::NbExt"));
        }
        Ok(self.sq_dist.len() as i32)
    }
    fn check(&self, n: i32) -> Result<usize> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPS"));
        }
        Ok(n as usize - 1)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        Ok(self.sq_dist[self.check(n)?])
    }
    pub fn point(&self, n: i32) -> Result<POnSurf> {
        Ok(self.points[self.check(n)?])
    }
}

/// GeomAPI_ProjectPointOnSurf (the results copied out of its Extrema_ExtPS).
#[derive(Clone, Debug, Default)]
pub struct ProjectPointOnSurf {
    done: bool,
    index: usize,
    sq_dist: Vec<f64>,
    points: Vec<POnSurf>,
}

impl ProjectPointOnSurf {
    /// GeomAPI_ProjectPointOnSurf(P, Surface): the surface's bounds, tolerance Precision::Confusion().
    pub fn new(p: &Pnt, surface: &HSurface) -> Result<Self> {
        Self::with_tolerance(p, surface, precision::confusion())
    }

    /// GeomAPI_ProjectPointOnSurf(P, Surface, Tolerance)
    pub fn with_tolerance(p: &Pnt, surface: &HSurface, tol: f64) -> Result<Self> {
        let (u1, u2, v1, v2) = surface.bounds();
        Self::with_bounds_tol(p, surface, u1, u2, v1, v2, tol)
    }

    /// GeomAPI_ProjectPointOnSurf(P, Surface, Umin, Usup, Vmin, Vsup): tolerance Precision::PConfusion().
    pub fn with_bounds(p: &Pnt, surface: &HSurface, umin: f64, usup: f64, vmin: f64, vsup: f64) -> Result<Self> {
        Self::with_bounds_tol(p, surface, umin, usup, vmin, vsup, precision::p_confusion())
    }

    /// GeomAPI_ProjectPointOnSurf(P, Surface, Umin, Usup, Vmin, Vsup, Tolerance)
    #[allow(clippy::too_many_arguments)]
    pub fn with_bounds_tol(
        p: &Pnt,
        surface: &HSurface,
        umin: f64,
        usup: f64,
        vmin: f64,
        vsup: f64,
        tol: f64,
    ) -> Result<Self> {
        let a = GeomAdaptorSurface::with_bounds(surface, umin, usup, vmin, vsup, 0.0, 0.0)?;
        let ext = ExtPS::with_bounds(p, &a, umin, usup, vmin, vsup, tol, tol)?;
        let mut r = ProjectPointOnSurf { done: ext.is_done() && ext.nb_ext()? > 0, ..Default::default() };
        if r.done {
            let n = ext.nb_ext()?;
            let mut dmin = ext.square_distance(1)?;
            r.index = 1;
            for i in 1..=n {
                let d = ext.square_distance(i)?;
                r.sq_dist.push(d);
                r.points.push(ext.point(i)?);
                if i >= 2 && d < dmin {
                    dmin = d;
                    r.index = i as usize;
                }
            }
        }
        Ok(r)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_points(&self) -> i32 {
        if self.done {
            self.sq_dist.len() as i32
        } else {
            0
        }
    }
    fn check(&self, i: i32) -> Result<usize> {
        if i < 1 || i > self.nb_points() {
            return Err(Error::OutOfRange("GeomAPI_ProjectPointOnSurf"));
        }
        Ok(i as usize - 1)
    }
    pub fn point(&self, i: i32) -> Result<Pnt> {
        Ok(self.points[self.check(i)?].value())
    }
    pub fn parameters(&self, i: i32) -> Result<(f64, f64)> {
        Ok(self.points[self.check(i)?].parameter())
    }
    pub fn distance(&self, i: i32) -> Result<f64> {
        Ok(self.sq_dist[self.check(i)?].sqrt())
    }
    pub fn nearest_point(&self) -> Result<Pnt> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ProjectPointOnSurf::NearestPoint"));
        }
        Ok(self.points[self.index - 1].value())
    }
    pub fn lower_distance_parameters(&self) -> Result<(f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ProjectPointOnSurf::LowerDistanceParameters"));
        }
        Ok(self.points[self.index - 1].parameter())
    }
    pub fn lower_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ProjectPointOnSurf::LowerDistance"));
        }
        Ok(self.sq_dist[self.index - 1].sqrt())
    }
}
