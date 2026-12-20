//! Port of `HLRBRep_Surface.{hxx,lxx,cxx}`.

use crate::hlralgo::Projector;
use crate::hlrbrep::curve::HlrCurve;
use crate::{Error, Result};
use occt_brepadaptor::brep::BRepAdaptorSurface;
use occt_geom::{SurfD1, SurfD2, SurfaceType};
use occt_gp::{Cone, Cylinder, Dir, Pln, Pnt, Sphere, Torus, Vec3};
use occt_topo::topods::Face;

/// `HLRBRep_Surface`.
#[derive(Clone, Debug)]
pub struct HlrSurface {
    pub my_surf: Option<BRepAdaptorSurface>,
    pub my_type: SurfaceType,
    pub my_proj: Option<Projector>,
}

impl Default for HlrSurface {
    fn default() -> Self { Self::new() }
}

impl HlrSurface {
    pub fn new() -> Self {
        Self { my_surf: None, my_type: SurfaceType::OtherSurface, my_proj: None }
    }

    pub fn set_projector(&mut self, p: Projector) { self.my_proj = Some(p); }

    pub fn set_face(&mut self, f: &Face) -> Result<()> {
        let s = BRepAdaptorSurface::new(f, true)?;
        let typ = s.get_type();
        self.my_type = match typ {
            SurfaceType::Plane
            | SurfaceType::Cylinder
            | SurfaceType::Cone
            | SurfaceType::Sphere
            | SurfaceType::Torus
            | SurfaceType::BSplineSurface => typ,
            SurfaceType::BezierSurface => {
                if s.surface().u_degree().unwrap_or(0) == 1 && s.surface().v_degree().unwrap_or(0) == 1 {
                    SurfaceType::Plane
                } else {
                    typ
                }
            }
            _ => SurfaceType::OtherSurface,
        };
        self.my_surf = Some(s);
        Ok(())
    }

    #[inline] pub fn get_type(&self) -> SurfaceType { self.my_type }

    pub fn value(&self, u: f64, v: f64) -> Result<Pnt> {
        let s = self.my_surf.as_ref().ok_or(Error::DomainError("HLRBRep_Surface::Value"))?;
        Ok(s.d0(u, v)?)
    }

    pub fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let s = self.my_surf.as_ref().ok_or(Error::DomainError("HLRBRep_Surface::D1"))?;
        Ok(s.d1(u, v)?)
    }

    pub fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        let s = self.my_surf.as_ref().ok_or(Error::DomainError("HLRBRep_Surface::D2"))?;
        Ok(s.d2(u, v)?)
    }

    pub fn plane(&self) -> Result<Pln> {
        let s = self.my_surf.as_ref().ok_or(Error::DomainError("HLRBRep_Surface::Plane"))?;
        if s.get_type() == SurfaceType::BezierSurface {
            let d = s.d1(0.5, 0.5)?;
            let n = d.d1u.crossed(&d.d1v);
            Ok(Pln::from_pnt_dir(d.p, Dir::from_xyz(n.xyz())?))
        } else {
            Ok(s.plane()?)
        }
    }

    pub fn cylinder(&self) -> Result<Cylinder> {
        let s = self.my_surf.as_ref().ok_or(Error::DomainError("HLRBRep_Surface::Cylinder"))?;
        Ok(s.cylinder()?)
    }

    pub fn cone(&self) -> Result<Cone> {
        let s = self.my_surf.as_ref().ok_or(Error::DomainError("HLRBRep_Surface::Cone"))?;
        Ok(s.cone()?)
    }

    pub fn sphere(&self) -> Result<Sphere> {
        let s = self.my_surf.as_ref().ok_or(Error::DomainError("HLRBRep_Surface::Sphere"))?;
        Ok(s.sphere()?)
    }

    pub fn torus(&self) -> Result<Torus> {
        let s = self.my_surf.as_ref().ok_or(Error::DomainError("HLRBRep_Surface::Torus"))?;
        Ok(s.torus()?)
    }

    pub fn is_side(&self, _tol_f: f64, toler: f64) -> bool {
        let Some(proj) = self.my_proj.as_ref() else { return false };
        match self.my_type {
            SurfaceType::Plane => {
                let Ok(pl) = self.plane() else { return false };
                let ax = pl.axis();
                let mut pt = *ax.location();
                let mut d = Vec3::from_dir(ax.direction());
                pt.transform(proj.transformation());
                d.transform(proj.transformation());
                let r = if proj.perspective() {
                    let focus = proj.focus().unwrap_or(0.0);
                    d.z() * focus - (d.x() * pt.x() + d.y() * pt.y() + d.z() * pt.z())
                } else {
                    d.z()
                };
                r.abs() < toler
            }
            SurfaceType::Cylinder => {
                if proj.perspective() { return false; }
                let Ok(cyl) = self.cylinder() else { return false };
                let mut d = Vec3::from_dir(cyl.axis().direction());
                d.transform(proj.transformation());
                (d.x() * d.x() + d.y() * d.y()).sqrt() < toler
            }
            SurfaceType::Cone => {
                if !proj.perspective() { return false; }
                let Ok(con) = self.cone() else { return false };
                let mut pt = con.apex();
                pt.transform(proj.transformation());
                let focus = proj.focus().unwrap_or(0.0);
                pt.is_equal(&Pnt::new(0.0, 0.0, focus), 0.001)
            }
            _ => false,
        }
    }

    pub fn is_above(&self, back: bool, a: &HlrCurve, tol: f64) -> bool {
        if self.my_type != SurfaceType::Plane { return false; }
        let Ok(pl) = self.plane() else { return false };
        let (ca, cb, cc, cd) = pl.coefficients();
        let u1 = a.first_parameter_3d();
        let u2 = a.last_parameter_3d();
        let test_u = |u: f64| -> bool {
            let Ok(p) = a.value_3d(u) else { return false };
            let mut dd = ca * p.x() + cb * p.y() + cc * p.z() + cd;
            if back { dd = -dd; }
            dd >= -tol
        };
        if !test_u(u1) { return false; }
        if a.get_type() != occt_geom::CurveType::Line {
            let nb_pnt = 30usize;
            let step = (u2 - u1) / (nb_pnt + 1) as f64;
            let mut u = u1;
            for _ in 1..=nb_pnt {
                u += step;
                if !test_u(u) { return false; }
            }
        }
        test_u(u2)
    }
}
