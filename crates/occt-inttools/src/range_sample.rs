//! Port of:
//! - `IntTools_BaseRangeSample.{hxx,cxx}`
//! - `IntTools_CurveRangeSample.{hxx,cxx}`
//! - `IntTools_SurfaceRangeSample.{hxx,lxx,cxx}`
//! - `IntTools_CurveRangeLocalizeData.{hxx,cxx}`
//! - `IntTools_SurfaceRangeLocalizeData.{hxx,lxx,cxx}`
//!   (OCCT 8.0.2).

use std::collections::{HashMap, HashSet};

use occt_bnd::BndBox;
use occt_gp::{precision, Pnt};

use crate::range::Range;

/// Port of `IntTools_CurveRangeSample` (inherits `IntTools_BaseRangeSample`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct CurveRangeSample {
    my_depth: i32,
    my_index: i32,
}

impl CurveRangeSample {
    pub fn empty() -> Self {
        Self { my_depth: 0, my_index: 0 }
    }

    pub fn new(index: i32) -> Self {
        Self { my_depth: 0, my_index: index }
    }

    pub fn with_depth(index: i32, depth: i32) -> Self {
        Self { my_depth: depth, my_index: index }
    }

    #[inline]
    pub fn set_depth(&mut self, depth: i32) {
        self.my_depth = depth;
    }

    #[inline]
    pub fn get_depth(&self) -> i32 {
        self.my_depth
    }

    #[inline]
    pub fn set_range_index(&mut self, index: i32) {
        self.my_index = index;
    }

    #[inline]
    pub fn get_range_index(&self) -> i32 {
        self.my_index
    }

    #[inline]
    pub fn is_equal(&self, other: &Self) -> bool {
        self.my_index == other.my_index && self.my_depth == other.my_depth
    }

    pub fn get_range(&self, first: f64, last: f64, nb_sample: i32) -> Range {
        let diff_c = last - first;
        if self.my_depth <= 0 {
            Range::new(first, last)
        } else {
            let tmp = (nb_sample as f64).powf(self.my_depth as f64);
            let local_diff = diff_c / tmp;
            let first_c = first + (self.my_index as f64) * local_diff;
            let last_c = first_c + local_diff;
            Range::new(first_c, last_c)
        }
    }

    #[inline]
    pub fn get_range_index_deeper(&self, nb_sample: i32) -> i32 {
        self.my_index * nb_sample
    }
}

/// Port of `IntTools_SurfaceRangeSample`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct SurfaceRangeSample {
    my_range_u: CurveRangeSample,
    my_range_v: CurveRangeSample,
}

impl SurfaceRangeSample {
    pub fn empty() -> Self {
        Self::default()
    }

    pub fn new(index_u: i32, depth_u: i32, index_v: i32, depth_v: i32) -> Self {
        Self {
            my_range_u: CurveRangeSample::with_depth(index_u, depth_u),
            my_range_v: CurveRangeSample::with_depth(index_v, depth_v),
        }
    }

    pub fn from_ranges(range_u: CurveRangeSample, range_v: CurveRangeSample) -> Self {
        Self { my_range_u: range_u, my_range_v: range_v }
    }

    #[inline]
    pub fn set_ranges(&mut self, u: CurveRangeSample, v: CurveRangeSample) {
        self.my_range_u = u;
        self.my_range_v = v;
    }

    #[inline]
    pub fn get_ranges(&self) -> (CurveRangeSample, CurveRangeSample) {
        (self.my_range_u, self.my_range_v)
    }

    #[inline]
    pub fn set_indexes(&mut self, iu: i32, iv: i32) {
        self.my_range_u.set_range_index(iu);
        self.my_range_v.set_range_index(iv);
    }

    #[inline]
    pub fn get_indexes(&self) -> (i32, i32) {
        (self.my_range_u.get_range_index(), self.my_range_v.get_range_index())
    }

    #[inline]
    pub fn get_depths(&self) -> (i32, i32) {
        (self.my_range_u.get_depth(), self.my_range_v.get_depth())
    }

    #[inline]
    pub fn set_sample_range_u(&mut self, u: CurveRangeSample) {
        self.my_range_u = u;
    }

    #[inline]
    pub fn get_sample_range_u(&self) -> &CurveRangeSample {
        &self.my_range_u
    }

    #[inline]
    pub fn set_sample_range_v(&mut self, v: CurveRangeSample) {
        self.my_range_v = v;
    }

    #[inline]
    pub fn get_sample_range_v(&self) -> &CurveRangeSample {
        &self.my_range_v
    }

    #[inline]
    pub fn set_index_u(&mut self, iu: i32) {
        self.my_range_u.set_range_index(iu);
    }

    #[inline]
    pub fn get_index_u(&self) -> i32 {
        self.my_range_u.get_range_index()
    }

    #[inline]
    pub fn set_index_v(&mut self, iv: i32) {
        self.my_range_v.set_range_index(iv);
    }

    #[inline]
    pub fn get_index_v(&self) -> i32 {
        self.my_range_v.get_range_index()
    }

    #[inline]
    pub fn set_depth_u(&mut self, du: i32) {
        self.my_range_u.set_depth(du);
    }

    #[inline]
    pub fn get_depth_u(&self) -> i32 {
        self.my_range_u.get_depth()
    }

    #[inline]
    pub fn set_depth_v(&mut self, dv: i32) {
        self.my_range_v.set_depth(dv);
    }

    #[inline]
    pub fn get_depth_v(&self) -> i32 {
        self.my_range_v.get_depth()
    }

    #[inline]
    pub fn get_range_u(&self, first_u: f64, last_u: f64, nb_u: i32) -> Range {
        self.my_range_u.get_range(first_u, last_u, nb_u)
    }

    #[inline]
    pub fn get_range_v(&self, first_v: f64, last_v: f64, nb_v: i32) -> Range {
        self.my_range_v.get_range(first_v, last_v, nb_v)
    }

    #[inline]
    pub fn is_equal(&self, other: &Self) -> bool {
        self.my_range_u.is_equal(&other.my_range_u) && self.my_range_v.is_equal(&other.my_range_v)
    }

    #[inline]
    pub fn get_range_index_u_deeper(&self, nb_u: i32) -> i32 {
        self.my_range_u.get_range_index_deeper(nb_u)
    }

    #[inline]
    pub fn get_range_index_v_deeper(&self, nb_v: i32) -> i32 {
        self.my_range_v.get_range_index_deeper(nb_v)
    }
}

/// Port of `IntTools_CurveRangeLocalizeData`.
#[derive(Debug, Clone)]
pub struct CurveRangeLocalizeData {
    my_nb_sample_c: i32,
    my_min_range_c: f64,
    my_map_range_out: HashSet<CurveRangeSample>,
    my_map_box: HashMap<CurveRangeSample, BndBox>,
}

impl CurveRangeLocalizeData {
    pub fn new(nb_sample: i32, min_range: f64) -> Self {
        Self {
            my_nb_sample_c: nb_sample,
            my_min_range_c: min_range,
            my_map_range_out: HashSet::new(),
            my_map_box: HashMap::new(),
        }
    }

    #[inline]
    pub fn get_nb_sample(&self) -> i32 {
        self.my_nb_sample_c
    }

    #[inline]
    pub fn get_min_range(&self) -> f64 {
        self.my_min_range_c
    }

    pub fn add_out_range(&mut self, range: CurveRangeSample) {
        self.my_map_range_out.insert(range);
        self.my_map_box.remove(&range);
    }

    pub fn add_box(&mut self, range: CurveRangeSample, b: BndBox) {
        self.my_map_box.insert(range, b);
    }

    pub fn find_box(&self, range: &CurveRangeSample) -> Option<BndBox> {
        self.my_map_box.get(range).copied()
    }

    pub fn is_range_out(&self, range: &CurveRangeSample) -> bool {
        self.my_map_range_out.contains(range)
    }

    pub fn list_range_out(&self) -> Vec<CurveRangeSample> {
        self.my_map_range_out.iter().copied().collect()
    }
}

/// Port of `IntTools_SurfaceRangeLocalizeData`.
/// Grid indices (`set_u_param`, `get_u_param`, `set_grid_point`, etc.) are 1-based, matching OCCT.
#[derive(Debug, Clone)]
pub struct SurfaceRangeLocalizeData {
    my_nb_sample_u: i32,
    my_nb_sample_v: i32,
    my_min_range_u: f64,
    my_min_range_v: f64,
    my_map_range_out: HashSet<SurfaceRangeSample>,
    my_map_box: HashMap<SurfaceRangeSample, BndBox>,
    my_u_params: Option<Vec<f64>>,
    my_v_params: Option<Vec<f64>>,
    my_grid_points: Option<Vec<Pnt>>, // row-major (u-1)*nv + (v-1)
    my_u_ind_min: i32,
    my_u_ind_max: i32,
    my_v_ind_min: i32,
    my_v_ind_max: i32,
    my_deflection: f64,
    my_bending: Option<Bending>,
}

/// How much a spline surface bends, for the boxes of its parts.
#[derive(Debug, Clone, Copy)]
pub struct Bending {
    /// The largest second derivatives along u and v.
    pub uu: f64,
    pub vv: f64,
    /// The widest steps of the grid of points the boxes are made of.
    pub step_u: f64,
    pub step_v: f64,
}

impl Default for SurfaceRangeLocalizeData {
    fn default() -> Self {
        Self::empty()
    }
}

impl SurfaceRangeLocalizeData {
    pub fn empty() -> Self {
        Self {
            my_nb_sample_u: 1,
            my_nb_sample_v: 1,
            my_min_range_u: 0.0,
            my_min_range_v: 0.0,
            my_map_range_out: HashSet::new(),
            my_map_box: HashMap::new(),
            my_u_params: None,
            my_v_params: None,
            my_grid_points: None,
            my_u_ind_min: 0,
            my_u_ind_max: 0,
            my_v_ind_min: 0,
            my_v_ind_max: 0,
            my_deflection: 0.0,
            my_bending: None,
        }
    }

    pub fn new(nb_u: i32, nb_v: i32, min_u: f64, min_v: f64) -> Self {
        Self {
            my_nb_sample_u: nb_u,
            my_nb_sample_v: nb_v,
            my_min_range_u: min_u,
            my_min_range_v: min_v,
            ..Self::empty()
        }
    }

    #[inline]
    pub fn get_nb_sample_u(&self) -> i32 {
        self.my_nb_sample_u
    }

    #[inline]
    pub fn get_nb_sample_v(&self) -> i32 {
        self.my_nb_sample_v
    }

    #[inline]
    pub fn get_min_range_u(&self) -> f64 {
        self.my_min_range_u
    }

    #[inline]
    pub fn get_min_range_v(&self) -> f64 {
        self.my_min_range_v
    }

    pub fn add_out_range(&mut self, range: SurfaceRangeSample) {
        self.my_map_range_out.insert(range);
    }

    pub fn add_box(&mut self, range: SurfaceRangeSample, b: BndBox) {
        self.my_map_box.insert(range, b);
    }

    pub fn find_box(&self, range: &SurfaceRangeSample) -> Option<BndBox> {
        self.my_map_box.get(range).copied()
    }

    pub fn is_range_out(&self, range: &SurfaceRangeSample) -> bool {
        self.my_map_range_out.contains(range)
    }

    pub fn list_range_out(&self) -> Vec<SurfaceRangeSample> {
        self.my_map_range_out.iter().copied().collect()
    }

    pub fn remove_range_out_all(&mut self) {
        self.my_map_range_out.clear();
    }

    pub(crate) fn set_bending(&mut self, bending: Bending) {
        self.my_bending = Some(bending);
    }

    pub(crate) fn bending(&self) -> Option<Bending> {
        self.my_bending
    }

    #[inline]
    pub fn set_grid_deflection(&mut self, deflection: f64) {
        self.my_deflection = deflection;
    }

    #[inline]
    pub fn get_grid_deflection(&self) -> f64 {
        self.my_deflection
    }

    pub fn set_range_u_grid(&mut self, nb_u_grid: i32) {
        self.my_u_ind_min = 0;
        self.my_u_ind_max = 0;
        self.my_v_ind_min = 0;
        self.my_v_ind_max = 0;
        let nu = nb_u_grid.max(0) as usize;
        if self.my_u_params.as_ref().is_none_or(|u| u.len() != nu) {
            self.my_u_params = Some(vec![0.0; nu]);
            if let Some(ref v) = self.my_v_params {
                self.my_grid_points = Some(vec![Pnt::default(); nu * v.len()]);
            }
        }
    }

    pub fn set_range_v_grid(&mut self, nb_v_grid: i32) {
        self.my_u_ind_min = 0;
        self.my_u_ind_max = 0;
        self.my_v_ind_min = 0;
        self.my_v_ind_max = 0;
        let nv = nb_v_grid.max(0) as usize;
        if self.my_v_params.as_ref().is_none_or(|v| v.len() != nv) {
            self.my_v_params = Some(vec![0.0; nv]);
            if let Some(ref u) = self.my_u_params {
                self.my_grid_points = Some(vec![Pnt::default(); u.len() * nv]);
            }
        }
    }

    #[inline]
    pub fn get_range_u_grid(&self) -> i32 {
        self.my_u_params.as_ref().map_or(0, |v| v.len() as i32)
    }

    #[inline]
    pub fn get_range_v_grid(&self) -> i32 {
        self.my_v_params.as_ref().map_or(0, |v| v.len() as i32)
    }

    #[inline]
    pub fn set_u_param(&mut self, index: i32, u: f64) {
        if let Some(ref mut v) = self.my_u_params {
            v[(index - 1) as usize] = u;
        }
    }

    #[inline]
    pub fn get_u_param(&self, index: i32) -> f64 {
        self.my_u_params.as_ref().unwrap()[(index - 1) as usize]
    }

    #[inline]
    pub fn set_v_param(&mut self, index: i32, v: f64) {
        if let Some(ref mut vp) = self.my_v_params {
            vp[(index - 1) as usize] = v;
        }
    }

    #[inline]
    pub fn get_v_param(&self, index: i32) -> f64 {
        self.my_v_params.as_ref().unwrap()[(index - 1) as usize]
    }

    #[inline]
    pub fn set_grid_point(&mut self, u_index: i32, v_index: i32, p: Pnt) {
        let nv = self.my_v_params.as_ref().unwrap().len();
        if let Some(ref mut g) = self.my_grid_points {
            g[(u_index - 1) as usize * nv + (v_index - 1) as usize] = p;
        }
    }

    #[inline]
    pub fn get_grid_point(&self, u_index: i32, v_index: i32) -> &Pnt {
        let nv = self.my_v_params.as_ref().unwrap().len();
        &self.my_grid_points.as_ref().unwrap()[(u_index - 1) as usize * nv + (v_index - 1) as usize]
    }

    pub fn set_frame(&mut self, umin: f64, umax: f64, vmin: f64, vmax: f64) {
        self.my_u_ind_min = 0;
        self.my_u_ind_max = 0;
        self.my_v_ind_min = 0;
        self.my_v_ind_max = 0;
        let (Some(ref u_params), Some(ref v_params)) = (&self.my_u_params, &self.my_v_params)
        else {
            return;
        };

        let a_len_u = u_params.len() as i32;
        for i in 1..=a_len_u {
            if self.my_u_ind_min == 0 && umin < u_params[(i - 1) as usize] {
                self.my_u_ind_min = i;
            }
            let a_lm_i = a_len_u - i + 1;
            if self.my_u_ind_max == 0 && umax > u_params[(a_lm_i - 1) as usize] {
                self.my_u_ind_max = a_lm_i;
            }
        }
        if self.my_u_ind_min == 0 {
            self.my_u_ind_min = a_len_u + 1;
        }

        let a_len_v = v_params.len() as i32;
        for i in 1..=a_len_v {
            if self.my_v_ind_min == 0 && vmin < v_params[(i - 1) as usize] {
                self.my_v_ind_min = i;
            }
            let a_lm_i = a_len_v - i + 1;
            if self.my_v_ind_max == 0 && vmax > v_params[(a_lm_i - 1) as usize] {
                self.my_v_ind_max = a_lm_i;
            }
        }
        if self.my_v_ind_min == 0 {
            self.my_v_ind_min = a_len_v + 1;
        }
    }

    #[inline]
    pub fn get_nb_u_points_in_frame(&self) -> i32 {
        self.my_u_ind_max - self.my_u_ind_min + 1
    }

    #[inline]
    pub fn get_nb_v_points_in_frame(&self) -> i32 {
        self.my_v_ind_max - self.my_v_ind_min + 1
    }

    pub fn get_point_in_frame(&self, u_index: i32, v_index: i32) -> Pnt {
        let a_frm_u = u_index + self.my_u_ind_min - 1;
        let a_frm_v = v_index + self.my_v_ind_min - 1;
        if self.my_grid_points.is_none()
            || a_frm_u > self.my_u_ind_max
            || a_frm_v > self.my_v_ind_max
        {
            return Pnt::new(0.0, 0.0, 0.0);
        }
        *self.get_grid_point(a_frm_u, a_frm_v)
    }

    pub fn get_u_param_in_frame(&self, index: i32) -> f64 {
        let a_frm = index + self.my_u_ind_min - 1;
        if self.my_u_params.is_none() || a_frm > self.my_u_ind_max {
            return precision::infinite();
        }
        self.get_u_param(a_frm)
    }

    pub fn get_v_param_in_frame(&self, index: i32) -> f64 {
        let a_frm = index + self.my_v_ind_min - 1;
        if self.my_v_params.is_none() || a_frm > self.my_v_ind_max {
            return precision::infinite();
        }
        self.get_v_param(a_frm)
    }

    pub fn clear_grid(&mut self) {
        self.my_deflection = 0.0;
        self.my_u_ind_min = 0;
        self.my_u_ind_max = 0;
        self.my_v_ind_min = 0;
        self.my_v_ind_max = 0;
        self.my_u_params = None;
        self.my_v_params = None;
        self.my_grid_points = None;
    }
}
