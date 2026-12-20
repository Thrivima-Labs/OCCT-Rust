//! Port of `ShapeExtend_CompositeSurface.{hxx,cxx}`.

use std::sync::Arc;

use occt_geom::{GeomSurface, HSurface, SurfD1, SurfD2, SurfD3};
use occt_gp::{Pnt, Pnt2d, precision, Trsf, Trsf2d, Vec2d, Vec3};

use super::Parametrisation;
use crate::{Error, Result};

/// `ShapeExtend_CompositeSurface`: a grid of `Geom_Surface` patches combined into a single
/// parametric surface. Patch indices `(i, j)` follow OCCT's 1-based convention
/// (`1..=nb_u_patches()`, `1..=nb_v_patches()`).
#[derive(Clone, Debug, Default)]
pub struct CompositeSurface {
    patches: Vec<Vec<HSurface>>,
    u_joints: Vec<f64>,
    v_joints: Vec<f64>,
    u_closed: bool,
    v_closed: bool,
}

#[inline]
fn limit_value(par: f64) -> f64 {
    if precision::is_infinite(par) {
        if par < 0.0 { -10000.0 } else { 10000.0 }
    } else {
        par
    }
}

fn get_limited_bounds(surf: &HSurface) -> (f64, f64, f64, f64) {
    let (u1, u2, v1, v2) = surf.bounds();
    (limit_value(u1), limit_value(u2), limit_value(v1), limit_value(v2))
}

impl CompositeSurface {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_grid(grid: Vec<Vec<HSurface>>, param: Parametrisation) -> (Self, bool) {
        let mut s = Self::new();
        let ok = s.init_param(grid, param);
        (s, ok)
    }

    pub fn from_grid_joints(
        grid: Vec<Vec<HSurface>>,
        u_joints: &[f64],
        v_joints: &[f64],
    ) -> (Self, bool) {
        let mut s = Self::new();
        let ok = s.init_joints(grid, u_joints, v_joints);
        (s, ok)
    }

    pub fn init_param(&mut self, grid: Vec<Vec<HSurface>>, param: Parametrisation) -> bool {
        if grid.is_empty() || grid[0].is_empty() {
            return false;
        }
        self.patches = grid;
        self.compute_joint_values(param);
        self.check_connectivity(precision::confusion())
    }

    pub fn init_joints(
        &mut self,
        grid: Vec<Vec<HSurface>>,
        u_joints: &[f64],
        v_joints: &[f64],
    ) -> bool {
        if grid.is_empty() || grid[0].is_empty() {
            return false;
        }
        self.patches = grid;
        let mut ok = true;
        if !self.set_u_joint_values(u_joints) || !self.set_v_joint_values(v_joints) {
            ok = false;
            self.compute_joint_values(Parametrisation::Natural);
        }
        if self.check_connectivity(precision::confusion()) {
            ok
        } else {
            false
        }
    }

    #[inline]
    pub fn nb_u_patches(&self) -> usize {
        self.patches.len()
    }

    #[inline]
    pub fn nb_v_patches(&self) -> usize {
        if self.patches.is_empty() { 0 } else { self.patches[0].len() }
    }

    /// 1-based patch lookup.
    #[inline]
    pub fn patch(&self, i: usize, j: usize) -> &HSurface {
        &self.patches[i - 1][j - 1]
    }

    pub fn patches(&self) -> &[Vec<HSurface>] {
        &self.patches
    }

    pub fn u_joint_values(&self) -> &[f64] {
        &self.u_joints
    }

    pub fn v_joint_values(&self) -> &[f64] {
        &self.v_joints
    }

    /// 1-based joint value lookup.
    #[inline]
    pub fn u_joint_value(&self, i: usize) -> f64 {
        self.u_joints[i - 1]
    }

    #[inline]
    pub fn v_joint_value(&self, i: usize) -> f64 {
        self.v_joints[i - 1]
    }

    pub fn set_u_joint_values(&mut self, u_joints: &[f64]) -> bool {
        let nb_u = self.nb_u_patches();
        if u_joints.len() != nb_u + 1 {
            return false;
        }
        let mut vals = Vec::with_capacity(nb_u + 1);
        for i in 0..=nb_u {
            vals.push(u_joints[i]);
            if i > 0 && u_joints[i] - u_joints[i - 1] < precision::p_confusion() {
                return false;
            }
        }
        self.u_joints = vals;
        true
    }

    pub fn set_v_joint_values(&mut self, v_joints: &[f64]) -> bool {
        let nb_v = self.nb_v_patches();
        if v_joints.len() != nb_v + 1 {
            return false;
        }
        let mut vals = Vec::with_capacity(nb_v + 1);
        for i in 0..=nb_v {
            vals.push(v_joints[i]);
            if i > 0 && v_joints[i] - v_joints[i - 1] < precision::p_confusion() {
                return false;
            }
        }
        self.v_joints = vals;
        true
    }

    pub fn set_u_first_value(&mut self, u_first: f64) {
        if self.u_joints.is_empty() {
            return;
        }
        let shift = u_first - self.u_joints[0];
        for v in &mut self.u_joints {
            *v += shift;
        }
    }

    pub fn set_v_first_value(&mut self, v_first: f64) {
        if self.v_joints.is_empty() {
            return;
        }
        let shift = v_first - self.v_joints[0];
        for v in &mut self.v_joints {
            *v += shift;
        }
    }

    /// 1-based U patch index.
    pub fn locate_u_parameter(&self, u: f64) -> usize {
        let nb_patch = self.nb_u_patches();
        for i in 2..=nb_patch {
            if u < self.u_joints[i - 1] {
                return i - 1;
            }
        }
        nb_patch
    }

    /// 1-based V patch index.
    pub fn locate_v_parameter(&self, v: f64) -> usize {
        let nb_patch = self.nb_v_patches();
        for i in 2..=nb_patch {
            if v < self.v_joints[i - 1] {
                return i - 1;
            }
        }
        nb_patch
    }

    pub fn locate_uv_point(&self, pnt: Pnt2d) -> (usize, usize) {
        (self.locate_u_parameter(pnt.x()), self.locate_v_parameter(pnt.y()))
    }

    pub fn patch_at(&self, u: f64, v: f64) -> &HSurface {
        self.patch(self.locate_u_parameter(u), self.locate_v_parameter(v))
    }

    pub fn u_local_to_global(&self, i: usize, j: usize, u: f64) -> f64 {
        let (u1, u2, _, _) = self.patch(i, j).bounds();
        let scale = (self.u_joints[i] - self.u_joints[i - 1]) / (u2 - u1);
        u * scale + (self.u_joints[i - 1] - u1 * scale)
    }

    pub fn v_local_to_global(&self, i: usize, j: usize, v: f64) -> f64 {
        let (_, _, v1, v2) = self.patch(i, j).bounds();
        let scale = (self.v_joints[j] - self.v_joints[j - 1]) / (v2 - v1);
        v * scale + (self.v_joints[j - 1] - v1 * scale)
    }

    pub fn local_to_global(&self, i: usize, j: usize, uv: Pnt2d) -> Pnt2d {
        let (u1, u2, v1, v2) = self.patch(i, j).bounds();
        let scaleu = (self.u_joints[i] - self.u_joints[i - 1]) / (u2 - u1);
        let scalev = (self.v_joints[j] - self.v_joints[j - 1]) / (v2 - v1);
        Pnt2d::new(
            uv.x() * scaleu + (self.u_joints[i - 1] - u1 * scaleu),
            uv.y() * scalev + (self.v_joints[j - 1] - v1 * scalev),
        )
    }

    pub fn u_global_to_local(&self, i: usize, j: usize, u: f64) -> f64 {
        let (u1, u2, _, _) = self.patch(i, j).bounds();
        let scale = (u2 - u1) / (self.u_joints[i] - self.u_joints[i - 1]);
        u * scale + (u1 - self.u_joints[i - 1] * scale)
    }

    pub fn v_global_to_local(&self, i: usize, j: usize, v: f64) -> f64 {
        let (_, _, v1, v2) = self.patch(i, j).bounds();
        let scale = (v2 - v1) / (self.v_joints[j] - self.v_joints[j - 1]);
        v * scale + (v1 - self.v_joints[j - 1] * scale)
    }

    pub fn global_to_local(&self, i: usize, j: usize, uv: Pnt2d) -> Pnt2d {
        let (u1, u2, v1, v2) = self.patch(i, j).bounds();
        let scaleu = (u2 - u1) / (self.u_joints[i] - self.u_joints[i - 1]);
        let scalev = (v2 - v1) / (self.v_joints[j] - self.v_joints[j - 1]);
        Pnt2d::new(
            uv.x() * scaleu + (u1 - self.u_joints[i - 1] * scaleu),
            uv.y() * scalev + (v1 - self.v_joints[j - 1] * scalev),
        )
    }

    pub fn global_to_local_transformation(&self, i: usize, j: usize) -> Result<(bool, f64, Trsf2d)> {
        let (u1, u2, v1, v2) = self.patch(i, j).bounds();
        let scaleu = (u2 - u1) / (self.u_joints[i] - self.u_joints[i - 1]);
        let scalev = (v2 - v1) / (self.v_joints[j] - self.v_joints[j - 1]);
        let shift = Vec2d::new(u1 / scaleu - self.u_joints[i - 1], v1 / scalev - self.v_joints[j - 1]);
        let u_fact = scaleu / scalev;
        let mut t_shift = Trsf2d::default();
        let mut t_scale = Trsf2d::default();
        if shift.x() != 0.0 || shift.y() != 0.0 {
            t_shift.set_translation(&shift);
        }
        if scalev != 1.0 {
            t_scale.set_scale(&Pnt2d::new(0.0, 0.0), scalev);
        }
        let trsf = t_scale.multiplied(&t_shift);
        let changed = u_fact != 1.0 || trsf.form() != occt_gp::TrsfForm::Identity;
        Ok((changed, u_fact, trsf))
    }

    pub fn compute_joint_values(&mut self, param: Parametrisation) {
        let nb_u = self.nb_u_patches();
        let nb_v = self.nb_v_patches();
        self.u_joints = vec![0.0; nb_u + 1];
        self.v_joints = vec![0.0; nb_v + 1];

        if param == Parametrisation::Natural {
            let mut u = 0.0;
            for i in 1..=nb_u {
                let (u1, u2, _, _) = self.patch(i, 1).bounds();
                if i == 1 {
                    u = u1;
                    self.u_joints[0] = u;
                }
                u += u2 - u1;
                self.u_joints[i] = u;
            }
            let mut v = 0.0;
            for i in 1..=nb_v {
                let (_, _, v1, v2) = self.patch(1, i).bounds();
                if i == 1 {
                    v = v1;
                    self.v_joints[0] = v;
                }
                v += v2 - v1;
                self.v_joints[i] = v;
            }
        } else {
            let mut stepu = 1.0;
            let mut stepv = 1.0;
            if param == Parametrisation::Unitary {
                stepu /= nb_u as f64;
                stepv /= nb_v as f64;
            }
            for i in 0..=nb_u {
                self.u_joints[i] = i as f64 * stepu;
            }
            for i in 0..=nb_v {
                self.v_joints[i] = i as f64 * stepv;
            }
        }
    }

    pub fn check_connectivity(&mut self, prec: f64) -> bool {
        const NPOINTS: usize = 23;
        let mut ok = true;
        let nb_u = self.nb_u_patches();
        let nb_v = self.nb_v_patches();

        // Check in U direction
        let mut j = nb_u;
        for i in 1..=nb_u {
            let mut maxdist2 = 0.0;
            for k in 1..=nb_v {
                let sj = self.patch(j, k);
                let si = self.patch(i, k);
                let (_, uj2, vj1, vj2) = get_limited_bounds(sj);
                let (ui1, _, vi1, vi2) = get_limited_bounds(si);
                let stepj = (vj2 - vj1) / (NPOINTS - 1) as f64;
                let stepi = (vi2 - vi1) / (NPOINTS - 1) as f64;
                for isample in 0..NPOINTS {
                    let parj = vj1 + stepj * isample as f64;
                    let pari = vi1 + stepi * isample as f64;
                    if let (Ok(pj), Ok(pi)) = (sj.value(uj2, parj), si.value(ui1, pari)) {
                        let dist2 = pj.square_distance(&pi);
                        if maxdist2 < dist2 {
                            maxdist2 = dist2;
                        }
                    }
                }
            }
            if i == 1 {
                self.u_closed = maxdist2 <= prec * prec;
            } else if maxdist2 > prec * prec {
                ok = false;
            }
            j = i;
        }

        // Check in V direction
        let mut j = nb_v;
        for i in 1..=nb_v {
            let mut maxdist2 = 0.0;
            for k in 1..=nb_u {
                let sj = self.patch(k, j);
                let si = self.patch(k, i);
                let (uj1, uj2, _, vj2) = get_limited_bounds(sj);
                let (ui1, ui2, vi1, _) = get_limited_bounds(si);
                let stepj = (uj2 - uj1) / (NPOINTS - 1) as f64;
                let stepi = (ui2 - ui1) / (NPOINTS - 1) as f64;
                for isample in 0..NPOINTS {
                    let parj = uj1 + stepj * isample as f64;
                    let pari = ui1 + stepi * isample as f64;
                    if let (Ok(pj), Ok(pi)) = (sj.value(parj, vj2), si.value(pari, vi1)) {
                        let dist2 = pj.square_distance(&pi);
                        if maxdist2 < dist2 {
                            maxdist2 = dist2;
                        }
                    }
                }
            }
            if i == 1 {
                self.v_closed = maxdist2 <= prec * prec;
            } else if maxdist2 > prec * prec {
                ok = false;
            }
            j = i;
        }
        ok
    }

    pub fn value_pnt2d(&self, pnt: Pnt2d) -> Result<Pnt> {
        self.d0(pnt.x(), pnt.y())
    }

    pub fn d0(&self, u: f64, v: f64) -> Result<Pnt> {
        let i = self.locate_u_parameter(u);
        let j = self.locate_v_parameter(v);
        let uv = self.global_to_local(i, j, Pnt2d::new(u, v));
        Ok(self.patch(i, j).d0(uv.x(), uv.y())?)
    }

    pub fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        let i = self.locate_u_parameter(u);
        let j = self.locate_v_parameter(v);
        let uv = self.global_to_local(i, j, Pnt2d::new(u, v));
        Ok(self.patch(i, j).d1(uv.x(), uv.y())?)
    }

    pub fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        let i = self.locate_u_parameter(u);
        let j = self.locate_v_parameter(v);
        let uv = self.global_to_local(i, j, Pnt2d::new(u, v));
        Ok(self.patch(i, j).d2(uv.x(), uv.y())?)
    }

    pub fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        let i = self.locate_u_parameter(u);
        let j = self.locate_v_parameter(v);
        let uv = self.global_to_local(i, j, Pnt2d::new(u, v));
        Ok(self.patch(i, j).d3(uv.x(), uv.y())?)
    }

    pub fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        let i = self.locate_u_parameter(u);
        let j = self.locate_v_parameter(v);
        let uv = self.global_to_local(i, j, Pnt2d::new(u, v));
        Ok(self.patch(i, j).dn(uv.x(), uv.y(), nu, nv)?)
    }

    pub fn bounds(&self) -> (f64, f64, f64, f64) {
        (
            self.u_joint_value(1),
            self.u_joint_value(self.nb_u_patches() + 1),
            self.v_joint_value(1),
            self.v_joint_value(self.nb_v_patches() + 1),
        )
    }

    pub fn is_u_closed(&self) -> bool {
        self.u_closed
    }

    pub fn is_v_closed(&self) -> bool {
        self.v_closed
    }

    pub fn is_u_periodic(&self) -> bool {
        false
    }

    pub fn is_v_periodic(&self) -> bool {
        false
    }

    pub fn continuity(&self) -> occt_geom::Shape {
        occt_geom::Shape::C0
    }

    pub fn is_cnu(&self, n: i32) -> bool {
        n <= 0
    }

    pub fn is_cnv(&self, n: i32) -> bool {
        n <= 0
    }

    pub fn transform(&mut self, t: &Trsf) -> Result<()> {
        for row in &mut self.patches {
            for p in row.iter_mut() {
                let mut s = (**p).clone();
                s.transform(t)?;
                *p = Arc::new(s);
            }
        }
        Ok(())
    }

    pub fn copy_surface(&self) -> Self {
        if self.patches.is_empty() {
            return Self::new();
        }
        let patches: Vec<Vec<HSurface>> = self
            .patches
            .iter()
            .map(|row| row.iter().map(|s| Arc::new((**s).clone())).collect())
            .collect();
        let (surf, _) = Self::from_grid(patches, Parametrisation::Natural);
        surf
    }

    pub fn u_iso_unsupported(&self) -> Error {
        Error::NotImplemented("ShapeExtend_CompositeSurface::UIso returns null handle")
    }
}
