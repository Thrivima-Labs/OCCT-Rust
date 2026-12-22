//! Port of `Contap_ArcFunction.{hxx,lxx,cxx}`.

use crate::contap::{hcont_tool, surf_props, TFunction};
use occt_gp::{Dir, Pnt, Vec3};
use occt_intss::adaptor::{HCurve2d, Surface};
use occt_math::function::{Function, FunctionWithDerivative};
use std::f64::consts::PI;

/// `Contap_ArcFunction`.
pub struct ArcFunction<'a> {
    my_surf: Option<&'a Surface>,
    my_arc: Option<HCurve2d>,
    my_mean: f64,
    my_type: TFunction,
    my_dir: Dir,
    my_eye: Pnt,
    my_cos_ang: f64,
    solpt: Pnt,
    seqpt: Vec<Pnt>,
}

impl<'a> Default for ArcFunction<'a> {
    fn default() -> Self {
        Self::new()
    }
}

impl<'a> ArcFunction<'a> {
    pub fn new() -> Self {
        Self {
            my_surf: None,
            my_arc: None,
            my_mean: 1.0,
            my_type: TFunction::ContourStd,
            my_dir: Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0)),
            my_eye: Pnt::new(0.0, 0.0, 0.0),
            my_cos_ang: 0.0,
            solpt: Pnt::new(0.0, 0.0, 0.0),
            seqpt: Vec::new(),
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
    }

    pub fn set_arc(&mut self, a: HCurve2d) { self.my_arc = Some(a); }
    pub fn set_dir(&mut self, d: &Vec3) {
        self.my_dir = Dir::from_xyz(d.xyz()).unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0)));
        self.my_type = TFunction::ContourStd;
    }
    pub fn set_dir_angle(&mut self, d: &Vec3, angle: f64) {
        self.my_dir = Dir::from_xyz(d.xyz()).unwrap_or_else(|_| Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0)));
        self.my_cos_ang = occt_libm::cos(PI * 0.5 + angle);
        self.my_type = TFunction::DraftStd;
    }
    pub fn set_eye(&mut self, eye: Pnt) {
        self.my_eye = eye;
        self.my_type = TFunction::ContourPrs;
    }
    #[inline] pub fn arc(&self) -> Option<&HCurve2d> { self.my_arc.as_ref() }
    #[inline] pub fn surface(&self) -> Option<&'a Surface> { self.my_surf }
    #[inline] pub fn valpoint(&self, index_1based: usize) -> Pnt { self.seqpt[index_1based - 1] }
    #[inline] pub fn last_computed_point(&self) -> Pnt { self.solpt }

    pub fn nb_samples(&self) -> usize {
        let su = self.my_surf.map_or(2, |s| hcont_tool::nb_samples_u(s, 0.0, 0.0));
        let sv = self.my_surf.map_or(2, |s| hcont_tool::nb_samples_v(s, 0.0, 0.0));
        let sa = self.my_arc.as_ref().map_or(2, hcont_tool::nb_samples_on_arc);
        su.max(sv).max(sa)
    }

    pub fn reset_points(&mut self) {
        self.seqpt.clear();
    }
}

impl<'a> Function for ArcFunction<'a> {
    fn value(&mut self, u: f64, f: &mut f64) -> bool {
        let Some(s) = self.my_surf else { return false };
        let Some(arc) = self.my_arc.as_ref() else { return false };
        let Ok(pt2d) = arc.value(u) else { return false };
        let Ok((pt, norm)) = surf_props::normale(s, pt2d.x(), pt2d.y()) else { return false };
        self.solpt = pt;
        let my_dir_v = Vec3::from_dir(&self.my_dir);
        *f = match self.my_type {
            TFunction::ContourStd => norm.dot(&my_dir_v) / self.my_mean,
            TFunction::ContourPrs => norm.dot(&Vec3::from_points(&self.my_eye, &self.solpt)) / self.my_mean,
            TFunction::DraftStd => (norm.dot(&my_dir_v) - self.my_cos_ang * norm.magnitude()) / self.my_mean,
            TFunction::DraftPrs => 0.0,
        };
        true
    }

    fn get_state_number(&mut self) -> i32 {
        self.seqpt.push(self.solpt);
        self.seqpt.len() as i32
    }
}

impl<'a> FunctionWithDerivative for ArcFunction<'a> {
    fn derivative(&mut self, u: f64, d: &mut f64) -> bool {
        let Some(s) = self.my_surf else { return false };
        let Some(arc) = self.my_arc.as_ref() else { return false };
        let Ok(c1) = arc.d1(u) else { return false };
        let Ok((pt, mut norm, dnu, dnv)) = surf_props::norm_and_dn(s, c1.p.x(), c1.p.y()) else { return false };
        self.solpt = pt;
        let my_dir_v = Vec3::from_dir(&self.my_dir);
        let (dfu, dfv) = match self.my_type {
            TFunction::ContourStd => (dnu.dot(&my_dir_v) / self.my_mean, dnv.dot(&my_dir_v) / self.my_mean),
            TFunction::ContourPrs => {
                let ep = Vec3::from_points(&self.my_eye, &self.solpt);
                (dnu.dot(&ep) / self.my_mean, dnv.dot(&ep) / self.my_mean)
            }
            TFunction::DraftStd => {
                let _ = norm.normalize();
                (
                    (dnu.dot(&my_dir_v) - self.my_cos_ang * dnu.dot(&norm)) / self.my_mean,
                    (dnv.dot(&my_dir_v) - self.my_cos_ang * dnv.dot(&norm)) / self.my_mean,
                )
            }
            TFunction::DraftPrs => (0.0, 0.0),
        };
        *d = c1.d1.x() * dfu + c1.d1.y() * dfv;
        true
    }

    fn values(&mut self, u: f64, f: &mut f64, d: &mut f64) -> bool {
        let Some(s) = self.my_surf else { return false };
        let Some(arc) = self.my_arc.as_ref() else { return false };
        let Ok(c1) = arc.d1(u) else { return false };
        let Ok((pt, mut norm, dnu, dnv)) = surf_props::norm_and_dn(s, c1.p.x(), c1.p.y()) else { return false };
        self.solpt = pt;
        let my_dir_v = Vec3::from_dir(&self.my_dir);
        let (fv, dfu, dfv) = match self.my_type {
            TFunction::ContourStd => (
                norm.dot(&my_dir_v) / self.my_mean,
                dnu.dot(&my_dir_v) / self.my_mean,
                dnv.dot(&my_dir_v) / self.my_mean,
            ),
            TFunction::ContourPrs => {
                let ep = Vec3::from_points(&self.my_eye, &self.solpt);
                (norm.dot(&ep) / self.my_mean, dnu.dot(&ep) / self.my_mean, dnv.dot(&ep) / self.my_mean)
            }
            TFunction::DraftStd => {
                let fv = (norm.dot(&my_dir_v) - self.my_cos_ang * norm.magnitude()) / self.my_mean;
                let _ = norm.normalize();
                (
                    fv,
                    (dnu.dot(&my_dir_v) - self.my_cos_ang * dnu.dot(&norm)) / self.my_mean,
                    (dnv.dot(&my_dir_v) - self.my_cos_ang * dnv.dot(&norm)) / self.my_mean,
                )
            }
            TFunction::DraftPrs => (0.0, 0.0, 0.0),
        };
        *f = fv;
        *d = c1.d1.x() * dfu + c1.d1.y() * dfv;
        true
    }
}
