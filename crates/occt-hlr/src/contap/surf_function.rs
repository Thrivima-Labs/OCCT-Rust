//! Port of `Contap_SurfFunction.{hxx,lxx,cxx}`.

use crate::contap::{hcont_tool, surf_props, TFunction};
use crate::{Error, Result};
use occt_gp::gp;
use occt_gp::{Dir, Dir2d, Pnt, Vec3};
use occt_intss::adaptor::Surface;
use occt_intss::intwalk::iwalking::IWFunction;
use occt_math::function::{FunctionSet, FunctionSetWithDerivatives};
use occt_math::{Matrix, Vector};
use std::f64::consts::PI;

/// `Contap_SurfFunction`.
pub struct SurfFunction<'a> {
    my_surf: Option<&'a Surface>,
    my_mean: f64,
    my_type: TFunction,
    my_dir: Dir,
    my_eye: Pnt,
    my_ang: f64,
    my_cos_ang: f64,
    tol: f64,
    solpt: Pnt,
    valf: f64,
    u_sol: f64,
    v_sol: f64,
    fpu: f64,
    fpv: f64,
    d2d: Dir2d,
    d3d: Vec3,
    tangent: bool,
    computed: bool,
    derived: bool,
    last_err: Option<occt_intss::Error>,
}

impl<'a> Default for SurfFunction<'a> {
    fn default() -> Self {
        Self::new()
    }
}

impl<'a> SurfFunction<'a> {
    pub fn new() -> Self {
        Self {
            my_surf: None,
            my_mean: 1.0,
            my_type: TFunction::ContourStd,
            my_dir: Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0)),
            my_eye: Pnt::new(0.0, 0.0, 0.0),
            my_ang: 0.0,
            my_cos_ang: 0.0,
            tol: 1.0e-6,
            solpt: Pnt::new(0.0, 0.0, 0.0),
            valf: 0.0,
            u_sol: 0.0,
            v_sol: 0.0,
            fpu: 0.0,
            fpv: 0.0,
            d2d: Dir2d::from_xy_unchecked(occt_gp::XY::new(1.0, 0.0)),
            d3d: Vec3::new(0.0, 0.0, 0.0),
            tangent: false,
            computed: false,
            derived: false,
            last_err: None,
        }
    }

    pub fn set_surface(&mut self, s: &'a Surface) {
        self.my_surf = Some(s);
        let nbs = hcont_tool::nb_sample_points(s);
        if nbs > 0 {
            self.my_mean = 0.0;
            for i in 1..=nbs {
                let (u, v) = hcont_tool::sample_point(s, i);
                if let Ok((pt, norm)) = surf_props::normale(s, u, v) {
                    self.solpt = pt;
                    self.my_mean += norm.magnitude();
                }
            }
            self.my_mean /= nbs as f64;
            if self.my_mean == 0.0 {
                self.my_mean = 1.0;
            }
        }
        self.computed = false;
        self.derived = false;
    }

    pub fn set_dir(&mut self, d: &Vec3) {
        self.my_dir = Dir::from_xyz(d.xyz()).unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0)));
        self.my_type = TFunction::ContourStd;
        self.computed = false;
        self.derived = false;
    }

    pub fn set_dir_angle(&mut self, d: &Vec3, angle: f64) {
        self.my_dir = Dir::from_xyz(d.xyz()).unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0)));
        self.my_ang = angle;
        self.my_cos_ang = occt_libm::cos(PI * 0.5 + angle);
        self.my_type = TFunction::DraftStd;
        self.computed = false;
        self.derived = false;
    }

    pub fn set_eye(&mut self, eye: Pnt) {
        self.my_eye = eye;
        self.my_type = TFunction::ContourPrs;
        self.computed = false;
        self.derived = false;
    }

    pub fn set_tolerance(&mut self, tol: f64) { self.tol = tol; }
    #[inline] pub fn function_type(&self) -> TFunction { self.my_type }
    #[inline] pub fn surface(&self) -> Option<&'a Surface> { self.my_surf }
    #[inline] pub fn direction(&self) -> Dir { self.my_dir }
    #[inline] pub fn eye(&self) -> Pnt { self.my_eye }
    #[inline] pub fn angle(&self) -> f64 { self.my_ang }
    #[inline] pub fn root(&self) -> f64 { self.valf }
    #[inline] pub fn tolerance(&self) -> f64 { self.tol }
    #[inline] pub fn point(&self) -> Pnt { self.solpt }

    pub fn is_tangent(&mut self) -> Result<bool> {
        if !self.computed {
            self.computed = true;
            let s = self.my_surf.ok_or(Error::DomainError("Contap_SurfFunction::IsTangent"))?;
            let my_dir_v = Vec3::from_dir(&self.my_dir);
            if !self.derived {
                let (pt, mut norm, dnu, dnv) = surf_props::norm_and_dn(s, self.u_sol, self.v_sol)?;
                self.solpt = pt;
                match self.my_type {
                    TFunction::ContourStd => {
                        self.fpu = dnu.dot(&my_dir_v) / self.my_mean;
                        self.fpv = dnv.dot(&my_dir_v) / self.my_mean;
                    }
                    TFunction::ContourPrs => {
                        let ep = Vec3::from_points(&self.my_eye, &self.solpt);
                        self.fpu = dnu.dot(&ep) / self.my_mean;
                        self.fpv = dnv.dot(&ep) / self.my_mean;
                    }
                    TFunction::DraftStd => {
                        let _ = norm.normalize();
                        self.fpu = (dnu.dot(&my_dir_v) - self.my_cos_ang * dnu.dot(&norm)) / self.my_mean;
                        self.fpv = (dnv.dot(&my_dir_v) - self.my_cos_ang * dnv.dot(&norm)) / self.my_mean;
                    }
                    TFunction::DraftPrs => {}
                }
                self.derived = true;
            }
            self.tangent = false;
            let d = (self.fpu * self.fpu + self.fpv * self.fpv).sqrt();
            if d <= gp::resolution() {
                self.tangent = true;
            } else {
                self.d2d = Dir2d::new(-self.fpv, self.fpu)?;
                let sd = s.d1(self.u_sol, self.v_sol)?;
                self.solpt = sd.p;
                let xyz = sd.d1u.xyz().multiplied(-self.fpv).added(sd.d1v.xyz().multiplied(self.fpu));
                self.d3d = Vec3::from_xyz(xyz);
                if self.d3d.magnitude() <= self.tol {
                    self.tangent = true;
                }
            }
        }
        Ok(self.tangent)
    }

    pub fn direction_3d(&mut self) -> Result<Vec3> {
        if self.is_tangent()? {
            return Err(Error::DomainError("Contap_SurfFunction::Direction3d"));
        }
        Ok(self.d3d)
    }

    pub fn direction_2d(&mut self) -> Result<Dir2d> {
        if self.is_tangent()? {
            return Err(Error::DomainError("Contap_SurfFunction::Direction2d"));
        }
        Ok(self.d2d)
    }
}

impl<'a> FunctionSet for SurfFunction<'a> {
    fn nb_variables(&self) -> i32 { 2 }
    fn nb_equations(&self) -> i32 { 1 }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        self.u_sol = x[1];
        self.v_sol = x[2];
        let s = match self.my_surf { Some(s) => s, None => return false };
        let (pt, norm) = match surf_props::normale(s, self.u_sol, self.v_sol) {
            Ok(v) => v,
            Err(_) => {
                self.last_err = Some(occt_intss::Error::Domain("Contap_SurfFunction::Value"));
                return false;
            }
        };
        self.solpt = pt;
        let my_dir_v = Vec3::from_dir(&self.my_dir);
        let val = match self.my_type {
            TFunction::ContourStd => norm.dot(&my_dir_v) / self.my_mean,
            TFunction::ContourPrs => norm.dot(&Vec3::from_points(&self.my_eye, &self.solpt)) / self.my_mean,
            TFunction::DraftStd => (norm.dot(&my_dir_v) - self.my_cos_ang * norm.magnitude()) / self.my_mean,
            TFunction::DraftPrs => 0.0,
        };
        self.valf = val;
        f[1] = val;
        self.computed = false;
        self.derived = false;
        true
    }
}

impl<'a> FunctionSetWithDerivatives for SurfFunction<'a> {
    fn derivatives(&mut self, x: &Vector, grad: &mut Matrix) -> bool {
        self.u_sol = x[1];
        self.v_sol = x[2];
        let s = match self.my_surf { Some(s) => s, None => return false };
        let (pt, mut norm, dnu, dnv) = match surf_props::norm_and_dn(s, self.u_sol, self.v_sol) {
            Ok(v) => v,
            Err(_) => {
                self.last_err = Some(occt_intss::Error::Domain("Contap_SurfFunction::Derivatives"));
                return false;
            }
        };
        self.solpt = pt;
        let my_dir_v = Vec3::from_dir(&self.my_dir);
        match self.my_type {
            TFunction::ContourStd => {
                grad[(1, 1)] = dnu.dot(&my_dir_v) / self.my_mean;
                grad[(1, 2)] = dnv.dot(&my_dir_v) / self.my_mean;
            }
            TFunction::ContourPrs => {
                let ep = Vec3::from_points(&self.my_eye, &self.solpt);
                grad[(1, 1)] = dnu.dot(&ep) / self.my_mean;
                grad[(1, 2)] = dnv.dot(&ep) / self.my_mean;
            }
            TFunction::DraftStd => {
                let _ = norm.normalize();
                grad[(1, 1)] = (dnu.dot(&my_dir_v) - self.my_cos_ang * dnu.dot(&norm)) / self.my_mean;
                grad[(1, 2)] = (dnv.dot(&my_dir_v) - self.my_cos_ang * dnv.dot(&norm)) / self.my_mean;
            }
            TFunction::DraftPrs => {}
        }
        self.fpu = grad[(1, 1)];
        self.fpv = grad[(1, 2)];
        self.computed = false;
        self.derived = true;
        true
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, grad: &mut Matrix) -> bool {
        self.u_sol = x[1];
        self.v_sol = x[2];
        let s = match self.my_surf { Some(s) => s, None => return false };
        let (pt, mut norm, dnu, dnv) = match surf_props::norm_and_dn(s, self.u_sol, self.v_sol) {
            Ok(v) => v,
            Err(_) => {
                self.last_err = Some(occt_intss::Error::Domain("Contap_SurfFunction::Values"));
                return false;
            }
        };
        self.solpt = pt;
        let my_dir_v = Vec3::from_dir(&self.my_dir);
        match self.my_type {
            TFunction::ContourStd => {
                f[1] = norm.dot(&my_dir_v) / self.my_mean;
                grad[(1, 1)] = dnu.dot(&my_dir_v) / self.my_mean;
                grad[(1, 2)] = dnv.dot(&my_dir_v) / self.my_mean;
            }
            TFunction::ContourPrs => {
                let ep = Vec3::from_points(&self.my_eye, &self.solpt);
                f[1] = norm.dot(&ep) / self.my_mean;
                grad[(1, 1)] = dnu.dot(&ep) / self.my_mean;
                grad[(1, 2)] = dnv.dot(&ep) / self.my_mean;
            }
            TFunction::DraftStd => {
                f[1] = (norm.dot(&my_dir_v) - self.my_cos_ang * norm.magnitude()) / self.my_mean;
                let _ = norm.normalize();
                grad[(1, 1)] = (dnu.dot(&my_dir_v) - self.my_cos_ang * dnu.dot(&norm)) / self.my_mean;
                grad[(1, 2)] = (dnv.dot(&my_dir_v) - self.my_cos_ang * dnv.dot(&norm)) / self.my_mean;
            }
            TFunction::DraftPrs => {}
        }
        self.valf = f[1];
        self.fpu = grad[(1, 1)];
        self.fpv = grad[(1, 2)];
        self.computed = false;
        self.derived = true;
        true
    }
}

impl<'a> IWFunction<'a> for SurfFunction<'a> {
    type Dup = SurfFunction<'a>;
    fn root(&self) -> f64 { self.valf }
    fn tolerance(&self) -> f64 { self.tol }
    fn point(&self) -> Pnt { self.solpt }
    fn is_tangent(&mut self) -> occt_intss::Result<bool> {
        SurfFunction::is_tangent(self).map_err(|_| occt_intss::Error::Domain("Contap_SurfFunction::IsTangent"))
    }
    fn direction_3d(&mut self) -> occt_intss::Result<Vec3> {
        SurfFunction::direction_3d(self).map_err(|_| occt_intss::Error::Domain("Contap_SurfFunction::Direction3d"))
    }
    fn direction_2d(&mut self) -> occt_intss::Result<Dir2d> {
        SurfFunction::direction_2d(self).map_err(|_| occt_intss::Error::Domain("Contap_SurfFunction::Direction2d"))
    }
    fn psurface(&self) -> Option<&'a Surface> { self.my_surf }
    fn set_psurface(&mut self, ps: &'a Surface) { self.set_surface(ps); }
    fn take_error(&mut self) -> Option<occt_intss::Error> { self.last_err.take() }
    fn duplicate(&self) -> Self::Dup {
        Self {
            my_surf: self.my_surf,
            my_mean: self.my_mean,
            my_type: self.my_type,
            my_dir: self.my_dir,
            my_eye: self.my_eye,
            my_ang: self.my_ang,
            my_cos_ang: self.my_cos_ang,
            tol: self.tol,
            solpt: self.solpt,
            valf: self.valf,
            u_sol: self.u_sol,
            v_sol: self.v_sol,
            fpu: self.fpu,
            fpv: self.fpv,
            d2d: self.d2d,
            d3d: self.d3d,
            tangent: self.tangent,
            computed: self.computed,
            derived: self.derived,
            last_err: None,
        }
    }
}
