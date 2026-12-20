//! The MultiLine tool the approximation generics are instantiated with (OCCT's `ToolLine` / `LineTool` template
//! argument), and its AppDef instantiation: AppDef_MultiPointConstraint, AppDef_MultiLine, AppDef_MyLineTool
//! (TKGeomBase/AppDef).
//!
//! OCCT's tool has three overloads of Value/Tangency/Curvature (3D only, 2D only, both); the generics call the one
//! matching which point kinds exist. For AppDef the three fill the same arrays, so the trait has one method each
//! that fills both slices (either may be empty).

use crate::app_par_curves::MultiPoint;
use crate::error::{Error, Result};

/// Approx_Status
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ApproxStatus {
    PointsAdded,
    NoPointsAdded,
    NoApproximation,
}

/// The MultiLine tool interface (AppDef_MyLineTool's static functions, on the line itself).
pub trait MultiLineTool: Clone {
    fn first_point(&self) -> i32;
    fn last_point(&self) -> i32;
    fn nb_p3d(&self) -> i32;
    fn nb_p2d(&self) -> i32;
    /// Value(ML, MPointIndex, tabPt, tabPt2d): the points of multipoint `i`.
    fn value(&self, i: i32, p3: &mut [[f64; 3]], p2: &mut [[f64; 2]]);
    /// Tangency(ML, MPointIndex, tabV, tabV2d): false when the multipoint has no tangents.
    fn tangency(&self, i: i32, v3: &mut [[f64; 3]], v2: &mut [[f64; 2]]) -> bool;
    /// Curvature(ML, MPointIndex, tabV, tabV2d)
    fn curvature(&self, i: i32, v3: &mut [[f64; 3]], v2: &mut [[f64; 2]]) -> bool;
    fn what_status(&self, i1: i32, i2: i32) -> ApproxStatus;
    fn make_ml_between(&self, i1: i32, i2: i32, nbpmin: i32) -> Self;
    fn make_ml_one_more_point(&self, i1: i32, i2: i32, indbad: i32, other: &mut Self) -> bool;
}

/// AppDef_MultiPointConstraint: a MultiPoint with optional tangents and curvatures.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MultiPointConstraint {
    pub mp: MultiPoint,
    pub tang: Option<Vec<[f64; 3]>>,
    pub tang2d: Option<Vec<[f64; 2]>>,
    pub curv: Option<Vec<[f64; 3]>>,
    pub curv2d: Option<Vec<[f64; 2]>>,
}

impl MultiPointConstraint {
    pub fn new(nb3d: i32, nb2d: i32) -> Self {
        MultiPointConstraint { mp: MultiPoint::new(nb3d, nb2d), ..Default::default() }
    }
    pub fn from_points(p3: Vec<[f64; 3]>, p2: Vec<[f64; 2]>) -> Self {
        MultiPointConstraint { mp: MultiPoint { p3, p2 }, ..Default::default() }
    }
    pub fn nb_points(&self) -> i32 {
        self.mp.nb_points()
    }
    pub fn nb_points2d(&self) -> i32 {
        self.mp.nb_points2d()
    }
    pub fn set_tang(&mut self, index: i32, t: [f64; 3]) -> Result<()> {
        let n = self.nb_points();
        let v = self.tang.get_or_insert_with(|| vec![[0.0; 3]; n as usize]);
        if index <= 0 || index > n {
            return Err(Error::OutOfRange("AppDef_MultiPointConstraint::SetTang"));
        }
        v[(index - 1) as usize] = t;
        Ok(())
    }
    pub fn set_tang2d(&mut self, index: i32, t: [f64; 2]) -> Result<()> {
        let (n, n2) = (self.nb_points(), self.nb_points2d());
        let v = self.tang2d.get_or_insert_with(|| vec![[0.0; 2]; n2 as usize]);
        if index <= n || index > n + n2 {
            return Err(Error::OutOfRange("AppDef_MultiPointConstraint::SetTang2d"));
        }
        v[(index - n - 1) as usize] = t;
        Ok(())
    }
    pub fn set_curv(&mut self, index: i32, t: [f64; 3]) -> Result<()> {
        let n = self.nb_points();
        let v = self.curv.get_or_insert_with(|| vec![[0.0; 3]; n as usize]);
        if index <= 0 || index > n {
            return Err(Error::OutOfRange("AppDef_MultiPointConstraint::SetCurv"));
        }
        v[(index - 1) as usize] = t;
        Ok(())
    }
    pub fn set_curv2d(&mut self, index: i32, t: [f64; 2]) -> Result<()> {
        let (n, n2) = (self.nb_points(), self.nb_points2d());
        let v = self.curv2d.get_or_insert_with(|| vec![[0.0; 2]; n2 as usize]);
        if index <= n || index > n + n2 {
            return Err(Error::OutOfRange("AppDef_MultiPointConstraint::SetCurv2d"));
        }
        v[(index - n - 1) as usize] = t;
        Ok(())
    }
    pub fn is_tangency_point(&self) -> bool {
        !(self.tang.is_none() && self.tang2d.is_none())
    }
    pub fn is_curvature_point(&self) -> bool {
        !(self.curv.is_none() && self.curv2d.is_none())
    }
}

/// AppDef_MultiLine: the multipoints, numbered from 1.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MultiLine {
    pub points: Vec<MultiPointConstraint>,
}

impl MultiLine {
    /// AppDef_MultiLine(NbMult): Standard_ConstructionError for NbMult < 0.
    pub fn new(nb_mult: i32) -> Result<Self> {
        if nb_mult < 0 {
            return Err(Error::Construction("AppDef_MultiLine"));
        }
        Ok(MultiLine { points: vec![MultiPointConstraint::default(); nb_mult as usize] })
    }
    pub fn from_points3d(p: &[[f64; 3]]) -> Self {
        MultiLine { points: p.iter().map(|x| MultiPointConstraint::from_points(vec![*x], vec![])).collect() }
    }
    pub fn from_points2d(p: &[[f64; 2]]) -> Self {
        MultiLine { points: p.iter().map(|x| MultiPointConstraint::from_points(vec![], vec![*x])).collect() }
    }
    pub fn nb_multi_points(&self) -> i32 {
        self.points.len() as i32
    }
    pub fn set_value(&mut self, index: i32, mp: MultiPointConstraint) -> Result<()> {
        if index <= 0 || index > self.nb_multi_points() {
            return Err(Error::OutOfRange("AppDef_MultiLine::SetValue"));
        }
        self.points[(index - 1) as usize] = mp;
        Ok(())
    }
    pub fn value(&self, index: i32) -> &MultiPointConstraint {
        &self.points[(index - 1) as usize]
    }
}

impl MultiLineTool for MultiLine {
    fn first_point(&self) -> i32 {
        1
    }
    fn last_point(&self) -> i32 {
        self.nb_multi_points()
    }
    fn nb_p2d(&self) -> i32 {
        self.value(1).nb_points2d()
    }
    fn nb_p3d(&self) -> i32 {
        self.value(1).nb_points()
    }
    fn value(&self, i: i32, p3: &mut [[f64; 3]], p2: &mut [[f64; 2]]) {
        let m = &self.value(i).mp;
        for (d, s) in p3.iter_mut().zip(&m.p3) {
            *d = *s;
        }
        for (d, s) in p2.iter_mut().zip(&m.p2) {
            *d = *s;
        }
    }
    fn tangency(&self, i: i32, v3: &mut [[f64; 3]], v2: &mut [[f64; 2]]) -> bool {
        let m = self.value(i);
        if !m.is_tangency_point() {
            return false;
        }
        // OCCT dereferences tabTang/tabTang2d without a null check when the point kind exists; a multipoint with
        // only one kind of tangents set would crash there. Missing ones read as zero here.
        if let Some(t) = &m.tang {
            for (d, s) in v3.iter_mut().zip(t) {
                *d = *s;
            }
        }
        if let Some(t) = &m.tang2d {
            for (d, s) in v2.iter_mut().zip(t) {
                *d = *s;
            }
        }
        true
    }
    fn curvature(&self, i: i32, v3: &mut [[f64; 3]], v2: &mut [[f64; 2]]) -> bool {
        let m = self.value(i);
        if !m.is_curvature_point() {
            return false;
        }
        if let Some(t) = &m.curv {
            for (d, s) in v3.iter_mut().zip(t) {
                *d = *s;
            }
        }
        if let Some(t) = &m.curv2d {
            for (d, s) in v2.iter_mut().zip(t) {
                *d = *s;
            }
        }
        true
    }
    fn what_status(&self, _i1: i32, _i2: i32) -> ApproxStatus {
        ApproxStatus::NoPointsAdded
    }
    fn make_ml_between(&self, _i1: i32, _i2: i32, _nbpmin: i32) -> Self {
        self.clone()
    }
    fn make_ml_one_more_point(&self, _i1: i32, _i2: i32, _indbad: i32, _other: &mut Self) -> bool {
        false
    }
}
