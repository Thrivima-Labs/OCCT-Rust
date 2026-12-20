//! ProjLib_ProjectedCurve (ModelingData/TKGeomBase/ProjLib/ProjLib_ProjectedCurve.cxx) on planes and elementary
//! surfaces, and Geom2dAdaptor::MakeCurve on its result.
//!
//! Ported: the closed-form projections of lines and conics (ProjLib_Plane / _Cylinder / _Cone / _Sphere / _Torus),
//! the pole projection of B-spline and Bezier curves on planes (the first branch of ProjLib_ComputeApprox::Perform),
//! and the moving of the result into the surface's periods. Not ported: the approximations (ProjLib_ComputeApprox's
//! other branches, ProjLib_ComputeApproxOnPolarSurface, ProjLib_CompProjectedCurve), which give
//! `Err(NotImplemented)` where OCCT would approximate.

use std::sync::Arc;

use occt_geom::geom2d::{
    BSplineCurve2d, BezierCurve2d, Circle2d, Curve2d, Ellipse2d, GeomCurve2d, HCurve2d, Hyperbola2d, Line2d,
    Parabola2d, TrimmedCurve2d,
};
use occt_geom::{CurveType, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, SurfaceType};
use occt_gp::{precision, Ax3, Circ2d, Elips2d, Hypr2d, Lin2d, Parab2d, Pnt, Pnt2d};

use super::{
    project_cone, project_cylinder, project_plane, project_sphere, project_torus, sphere_set_in_bounds, Elementary,
    Projector,
};
use crate::{Error, Result};

/// The PlaneProjector of ProjLib_ComputeApprox.cxx: (P - O).X, (P - O).Y with the components written out.
struct PlaneProjector {
    ox: f64,
    oy: f64,
    oz: f64,
    dxx: f64,
    dxy: f64,
    dxz: f64,
    dyx: f64,
    dyy: f64,
    dyz: f64,
}

impl PlaneProjector {
    fn new(pos: &Ax3) -> Self {
        let l = pos.location();
        let x = pos.x_direction();
        let y = pos.y_direction();
        PlaneProjector {
            ox: l.x(),
            oy: l.y(),
            oz: l.z(),
            dxx: x.x(),
            dxy: x.y(),
            dxz: x.z(),
            dyx: y.x(),
            dyy: y.y(),
            dyz: y.z(),
        }
    }
    #[inline]
    fn project(&self, p: &Pnt) -> Pnt2d {
        let dx = p.x() - self.ox;
        let dy = p.y() - self.oy;
        let dz = p.z() - self.oz;
        Pnt2d::new(dx * self.dxx + dy * self.dxy + dz * self.dxz, dx * self.dyx + dy * self.dyy + dz * self.dyz)
    }
}

/// The static Project(ProjLib_Projector&, C) of ProjLib_ProjectedCurve.cxx: the curve as a line or conic, if it is one.
fn elementary(c: &GeomAdaptorCurve) -> Result<Option<Elementary>> {
    Ok(match c.get_type() {
        CurveType::Line => Some(Elementary::Line(c.line()?)),
        CurveType::Circle => Some(Elementary::Circle(c.circle()?)),
        CurveType::Ellipse => Some(Elementary::Ellipse(c.ellipse()?)),
        CurveType::Hyperbola => Some(Elementary::Hyperbola(c.hyperbola()?)),
        CurveType::Parabola => Some(Elementary::Parabola(c.parabola()?)),
        _ => None,
    })
}

/// ProjLib_ProjectedCurve: the result of the projection of a 3D curve on a surface's parametric space.
#[derive(Clone, Debug)]
pub struct ProjectedCurve {
    first: f64,
    last: f64,
    tolerance: f64,
    result: Projector,
}

impl ProjectedCurve {
    /// ProjLib_ProjectedCurve(S, C, Tol): Load(S), then Perform(C).
    pub fn new(s: &GeomAdaptorSurface, c: &GeomAdaptorCurve, tol: f64) -> Result<Self> {
        let tolerance = tol.max(precision::confusion());
        let mut pc = ProjectedCurve { first: c.first_parameter(), last: c.last_parameter(), tolerance, result: Projector::default() };
        pc.perform(s, c)?;
        Ok(pc)
    }

    /// ProjLib_ProjectedCurve(S, C): the tolerance is Precision::Confusion().
    pub fn with_default_tolerance(s: &GeomAdaptorSurface, c: &GeomAdaptorCurve) -> Result<Self> {
        Self::new(s, c, precision::confusion())
    }

    fn perform(&mut self, s: &GeomAdaptorSurface, c: &GeomAdaptorCurve) -> Result<()> {
        self.tolerance = self.tolerance.max(precision::confusion());
        let stype = s.get_type();
        let ctype = c.get_type();
        let el = elementary(c)?;
        self.result = match stype {
            SurfaceType::Plane => match &el {
                Some(e) => project_plane(&s.plane()?, e)?,
                None => Projector::init(),
            },
            SurfaceType::Cylinder => match &el {
                Some(e) => project_cylinder(&s.cylinder()?, e)?,
                None => Projector::init(),
            },
            SurfaceType::Cone => match &el {
                Some(e) => project_cone(&s.cone()?, e)?,
                None => Projector::init(),
            },
            SurfaceType::Sphere => {
                let mut p = match &el {
                    Some(e) => project_sphere(&s.sphere()?, e)?,
                    None => Projector::init(),
                };
                if p.is_done() {
                    sphere_set_in_bounds(&mut p, c.first_parameter())?;
                } else {
                    return Err(Error::NotImplemented("ProjLib_ProjectedCurve: trimming at sphere poles + approximation"));
                }
                p
            }
            SurfaceType::Torus => match &el {
                Some(e) => project_torus(&s.torus()?, e)?,
                None => Projector::init(),
            },
            _ => {
                return Err(Error::NotImplemented("ProjLib_ProjectedCurve: projection on a non-elementary surface"));
            }
        };

        if !self.result.is_done() {
            // ProjLib_ComputeApprox: only its plane + B-spline / Bezier branches (projection of the poles).
            match (stype, ctype) {
                (SurfaceType::Plane, CurveType::BSplineCurve) => {
                    let bs = c.bspline()?;
                    let proj = PlaneProjector::new(s.plane()?.position());
                    let poles: Vec<Pnt2d> = bs.poles().iter().map(|p| proj.project(p)).collect();
                    let knots = bs.knots().to_vec();
                    let mults = bs.multiplicities().to_vec();
                    let b2 = if bs.is_rational() {
                        BSplineCurve2d::new_rational(poles, bs.weights(), knots, mults, bs.degree(), bs.is_periodic())?
                    } else {
                        BSplineCurve2d::new(poles, knots, mults, bs.degree(), bs.is_periodic())?
                    };
                    self.result.done();
                    self.result.set_type(CurveType::BSplineCurve);
                    self.result.set_bspline(Some(Arc::new(Curve2d::BSpline(b2))));
                    if c.is_periodic()? {
                        self.result.set_periodic();
                    }
                }
                (SurfaceType::Plane, CurveType::BezierCurve) => {
                    let bz = c.bezier()?;
                    let proj = PlaneProjector::new(s.plane()?.position());
                    let poles: Vec<Pnt2d> = bz.poles().iter().map(|p| proj.project(p)).collect();
                    let b2 = if bz.is_rational() {
                        BezierCurve2d::new_rational(poles, &bz.weights())?
                    } else {
                        BezierCurve2d::new(poles)?
                    };
                    self.result.done();
                    self.result.set_type(CurveType::BezierCurve);
                    self.result.set_bezier(Some(Arc::new(Curve2d::Bezier(b2))));
                }
                _ => {
                    return Err(Error::NotImplemented("ProjLib_ProjectedCurve: ProjLib_ComputeApprox approximation"));
                }
            }
        }

        // Moves the result into the surface's periods (lines only: B-spline results come from planes here).
        let is_periodic = [s.is_u_periodic(), s.is_v_periodic()];
        if self.result.is_done() && (is_periodic[0] || is_periodic[1]) {
            let first_par = [s.first_u_parameter(), s.first_v_parameter()];
            let mut period = [0.0, 0.0];
            if is_periodic[0] {
                period[0] = s.u_period()?;
            }
            if is_periodic[1] {
                period[1] = s.v_period()?;
            }
            for (idx, &periodic) in is_periodic.iter().enumerate() {
                if !periodic {
                    continue;
                }
                if self.result.get_type() == CurveType::BSplineCurve {
                    return Err(Error::NotImplemented("ProjLib_ProjectedCurve: B-spline result on a periodic surface"));
                }
                if self.result.get_type() == CurveType::Line {
                    let t1 = c.first_parameter();
                    let t2 = c.last_parameter();
                    if idx == 0 {
                        self.result.u_frame(t1, t2, first_par[0], period[0]);
                    } else {
                        self.result.v_frame(t1, t2, first_par[1], period[1]);
                    }
                }
            }
        }
        Ok(())
    }

    pub fn first_parameter(&self) -> f64 {
        self.first
    }
    pub fn last_parameter(&self) -> f64 {
        self.last
    }
    pub fn get_tolerance(&self) -> f64 {
        self.tolerance
    }
    pub fn get_type(&self) -> CurveType {
        self.result.get_type()
    }
    pub fn is_done(&self) -> bool {
        self.result.is_done()
    }
    /// IsPeriodic: the projector's flag.
    pub fn is_periodic(&self) -> bool {
        self.result.is_periodic()
    }
    pub fn projector(&self) -> &Projector {
        &self.result
    }
    pub fn line(&self) -> Result<Lin2d> {
        self.result.line()
    }
    pub fn circle(&self) -> Result<Circ2d> {
        self.result.circle()
    }
    pub fn ellipse(&self) -> Result<Elips2d> {
        self.result.ellipse()
    }
    pub fn hyperbola(&self) -> Result<Hypr2d> {
        self.result.hyperbola()
    }
    pub fn parabola(&self) -> Result<Parab2d> {
        self.result.parabola()
    }
    /// Bezier(): Standard_NoSuchObject unless the result is a Bezier curve.
    pub fn bezier(&self) -> Result<HCurve2d> {
        if self.result.get_type() != CurveType::BezierCurve {
            return Err(Error::NoSuchObject("ProjLib_ProjectedCurve:Bezier"));
        }
        self.result.bezier().cloned().ok_or(Error::NoSuchObject("ProjLib_ProjectedCurve:Bezier"))
    }
    /// BSpline(): Standard_NoSuchObject unless the result is a B-spline curve.
    pub fn bspline(&self) -> Result<HCurve2d> {
        if self.result.get_type() != CurveType::BSplineCurve {
            return Err(Error::NoSuchObject("ProjLib_ProjectedCurve:BSpline"));
        }
        self.result.bspline().cloned().ok_or(Error::NoSuchObject("ProjLib_ProjectedCurve:BSpline"))
    }

    /// Geom2dAdaptor::MakeCurve(*this): the Geom2d curve of the result, trimmed to the 3D curve's range when it
    /// differs from the 2D curve's.
    pub fn make_curve(&self) -> Result<HCurve2d> {
        let c2d: HCurve2d = match self.get_type() {
            CurveType::Line => Arc::new(Curve2d::Line(Line2d::from_lin2d(&self.line()?))),
            CurveType::Circle => Arc::new(Curve2d::Circle(Circle2d::from_circ2d(&self.circle()?))),
            CurveType::Ellipse => Arc::new(Curve2d::Ellipse(Ellipse2d::from_elips2d(&self.ellipse()?))),
            CurveType::Parabola => Arc::new(Curve2d::Parabola(Parabola2d::from_parab2d(&self.parabola()?))),
            CurveType::Hyperbola => Arc::new(Curve2d::Hyperbola(Hyperbola2d::from_hypr2d(&self.hyperbola()?))),
            CurveType::BezierCurve => self.bezier()?,
            CurveType::BSplineCurve => self.bspline()?,
            CurveType::OffsetCurve => return Err(Error::Domain("Geom2dAdaptor::MakeCurve, Not Geom2dAdaptor_Curve")),
            _ => return Err(Error::Domain("Geom2dAdaptor::MakeCurve, OtherCurve")),
        };
        let (hf, hl) = (self.first, self.last);
        let (cf, cl) = (c2d.first_parameter(), c2d.last_parameter());
        if hf != cf || hl != cl {
            let t = if c2d.is_periodic() || (hf >= cf && hl <= cl) {
                TrimmedCurve2d::new(c2d, hf, hl, true, false)?
            } else {
                let tf = if hf < cf { cf } else { hf };
                let tl = if cl < hl { cl } else { hl };
                TrimmedCurve2d::new(c2d, tf, tl, true, true)?
            };
            return Ok(Arc::new(Curve2d::Trimmed(t)));
        }
        Ok(c2d)
    }
}
