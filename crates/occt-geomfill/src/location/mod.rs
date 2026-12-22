//! Port of OCCT 8.0.2 `GeomFill_LocationLaw`, `GeomFill_CurveAndTrihedron`,
//! `GeomFill_LocationDraft`, `GeomFill_FunctionDraft`, `GeomFill_Tensor`,
//! and `GeomFill_LocFunction`.

pub mod draft;
pub mod guide;
pub use draft::{FunctionDraft, LocationDraft, Tensor};
pub use guide::{GuideTrihedron, LocationGuide};

use occt_approx2::geomlib::tools::fuse_intervals;
use occt_geom::{CurveType, GeomAdaptorCurve, Shape};
use occt_gp::precision::p_confusion;
use occt_gp::{Mat, Pnt, Pnt2d, Vec2d, Vec3};

use crate::trihedron::{PipeError, TrihedronLaw};
use crate::{Error, Result};

/// Port of `GeomFill_LocationLaw`.
pub trait LocationLaw {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool>;
    fn get_curve(&self) -> Option<&GeomAdaptorCurve>;
    fn set_trsf(&mut self, transfo: &Mat);

    fn d0(&mut self, param: f64) -> Result<Option<(Mat, Vec3)>>;
    fn d0_2d(&mut self, param: f64, _poles2d: &mut [Pnt2d]) -> Result<Option<(Mat, Vec3)>> {
        self.d0(param)
    }
    fn d1(
        &mut self,
        _param: f64,
        _poles2d: &mut [Pnt2d],
        _dpoles2d: &mut [Vec2d],
    ) -> Result<Option<(Mat, Vec3, Mat, Vec3)>> {
        Err(Error::NotImplemented("GeomFill_LocationLaw::d1"))
    }
    fn d2(
        &mut self,
        _param: f64,
        _poles2d: &mut [Pnt2d],
        _dpoles2d: &mut [Vec2d],
        _d2poles2d: &mut [Vec2d],
    ) -> Result<Option<(Mat, Vec3, Mat, Vec3, Mat, Vec3)>> {
        Err(Error::NotImplemented("GeomFill_LocationLaw::d2"))
    }

    fn has_first_restriction(&self) -> bool {
        false
    }
    fn has_last_restriction(&self) -> bool {
        false
    }
    fn trace_number(&self) -> i32 {
        0
    }
    fn nb_2d_curves(&self) -> i32 {
        let mut n = self.trace_number();
        if self.has_first_restriction() {
            n += 1;
        }
        if self.has_last_restriction() {
            n += 1;
        }
        n
    }
    fn error_status(&self) -> PipeError {
        PipeError::PipeOk
    }
    fn nb_intervals(&self, s: Shape) -> Result<i32>;
    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()>;
    fn set_interval(&mut self, first: f64, last: f64) -> Result<()>;
    fn get_interval(&self) -> (f64, f64);
    fn get_domain(&self) -> (f64, f64);
    fn resolution(&self, _index: i32, _tol: f64) -> Result<(f64, f64)> {
        Err(Error::NotImplemented("GeomFill_LocationLaw::resolution"))
    }
    fn set_tolerance(&mut self, _tol3d: f64, _tol2d: f64) {}
    fn get_maximal_norm(&self) -> f64;
    fn get_average_law(&mut self) -> Result<(Mat, Vec3)>;
    fn is_translation(&self) -> (bool, f64) {
        (false, 0.0)
    }
    fn is_rotation(&self) -> (bool, f64) {
        (false, 0.0)
    }
    fn rotation_centre(&self) -> Result<Pnt> {
        Err(Error::NotImplemented("GeomFill_LocationLaw::rotation"))
    }
}

/// Port of `GeomFill_CurveAndTrihedron`.
pub struct CurveAndTrihedron {
    my_law: Box<dyn TrihedronLaw>,
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
    trans: Mat,
    with_trans: bool,
}

impl CurveAndTrihedron {
    pub fn new(trihedron: Box<dyn TrihedronLaw>) -> Self {
        Self {
            my_law: trihedron,
            my_curve: None,
            my_trimmed: None,
            trans: Mat::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0),
            with_trans: false,
        }
    }

    pub fn trihedron_law(&self) -> &dyn TrihedronLaw {
        self.my_law.as_ref()
    }

    pub fn trihedron_law_mut(&mut self) -> &mut dyn TrihedronLaw {
        self.my_law.as_mut()
    }
}

impl LocationLaw for CurveAndTrihedron {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        self.my_law.set_curve(c)
    }

    fn get_curve(&self) -> Option<&GeomAdaptorCurve> {
        self.my_curve.as_ref()
    }

    fn set_trsf(&mut self, transfo: &Mat) {
        self.trans = *transfo;
        let mut aux = Mat::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
        aux.subtract(transfo);
        self.with_trans = false;
        for ii in 1..=3 {
            for jj in 1..=3 {
                if aux.value(ii, jj).unwrap_or(0.0).abs() > 1.0e-14 {
                    self.with_trans = true;
                    return;
                }
            }
        }
    }

    fn d0(&mut self, param: f64) -> Result<Option<(Mat, Vec3)>> {
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_CurveAndTrihedron"))?;
        let p = trimmed.d0(param)?;
        let v = Vec3::from_xyz(p.xyz());
        let Some(t0) = self.my_law.d0(param)? else {
            return Ok(None);
        };
        let mut m = Mat::from_cols(t0.normal.xyz(), t0.binormal.xyz(), t0.tangent.xyz());
        if self.with_trans {
            m.multiply(&self.trans);
        }
        Ok(Some((m, v)))
    }

    fn d1(
        &mut self,
        param: f64,
        _poles2d: &mut [Pnt2d],
        _dpoles2d: &mut [Vec2d],
    ) -> Result<Option<(Mat, Vec3, Mat, Vec3)>> {
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_CurveAndTrihedron"))?;
        let c1 = trimmed.d1(param)?;
        let v = Vec3::from_xyz(c1.p.xyz());
        let dv = c1.d1;
        let Some(t1) = self.my_law.d1(param)? else {
            return Ok(None);
        };
        let mut m = Mat::from_cols(t1.normal.xyz(), t1.binormal.xyz(), t1.tangent.xyz());
        let mut dm = Mat::from_cols(t1.dnormal.xyz(), t1.dbinormal.xyz(), t1.dtangent.xyz());
        if self.with_trans {
            m.multiply(&self.trans);
            dm.multiply(&self.trans);
        }
        Ok(Some((m, v, dm, dv)))
    }

    fn d2(
        &mut self,
        param: f64,
        _poles2d: &mut [Pnt2d],
        _dpoles2d: &mut [Vec2d],
        _d2poles2d: &mut [Vec2d],
    ) -> Result<Option<(Mat, Vec3, Mat, Vec3, Mat, Vec3)>> {
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_CurveAndTrihedron"))?;
        let c2 = trimmed.d2(param)?;
        let v = Vec3::from_xyz(c2.p.xyz());
        let dv = c2.d1;
        let d2v = c2.d2;
        let Some(t2) = self.my_law.d2(param)? else {
            return Ok(None);
        };
        let mut m = Mat::from_cols(t2.normal.xyz(), t2.binormal.xyz(), t2.tangent.xyz());
        let mut dm = Mat::from_cols(t2.dnormal.xyz(), t2.dbinormal.xyz(), t2.dtangent.xyz());
        let mut d2m = Mat::from_cols(t2.d2normal.xyz(), t2.d2binormal.xyz(), t2.d2tangent.xyz());
        if self.with_trans {
            m.multiply(&self.trans);
            dm.multiply(&self.trans);
            d2m.multiply(&self.trans);
        }
        Ok(Some((m, v, dm, dv, d2m, d2v)))
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_CurveAndTrihedron"))?;
        let nb_sec = trimmed.nb_intervals(s)?;
        let nb_law = self.my_law.nb_intervals(s)?;
        if nb_sec == 1 {
            return Ok(nb_law);
        }
        if nb_law == 1 {
            return Ok(nb_sec);
        }
        let int_c = trimmed.intervals(s)?;
        let mut int_l = vec![0.0; (nb_law + 1) as usize];
        self.my_law.intervals(&mut int_l, s)?;
        let inter = fuse_intervals(&int_c, &int_l, p_confusion() * 0.99, false);
        Ok(inter.len() as i32 - 1)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_CurveAndTrihedron"))?;
        let nb_sec = trimmed.nb_intervals(s)?;
        let nb_law = self.my_law.nb_intervals(s)?;
        if nb_sec == 1 {
            self.my_law.intervals(t, s)?;
            return Ok(());
        }
        if nb_law == 1 {
            let int_c = trimmed.intervals(s)?;
            t[..int_c.len()].copy_from_slice(&int_c);
            return Ok(());
        }
        let int_c = trimmed.intervals(s)?;
        let mut int_l = vec![0.0; (nb_law + 1) as usize];
        self.my_law.intervals(&mut int_l, s)?;
        let inter = fuse_intervals(&int_c, &int_l, p_confusion() * 0.99, false);
        t[..inter.len()].copy_from_slice(&inter);
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        self.my_law.set_interval(first, last)?;
        let c = self
            .my_curve
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_CurveAndTrihedron"))?;
        self.my_trimmed = Some(c.trim(first, last, 0.0)?);
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_domain(&self) -> (f64, f64) {
        match self.my_curve {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_maximal_norm(&self) -> f64 {
        1.0
    }

    fn get_average_law(&mut self) -> Result<(Mat, Vec3)> {
        // Faithful OCCT quirk: GetAverageLaw uses SetCols(V1, V2, V3) whereas D0/D1/D2 use SetCols(V2, V3, V1).
        let avg = self.my_law.get_average_law()?;
        let am = Mat::from_cols(avg.tangent.xyz(), avg.normal.xyz(), avg.binormal.xyz());
        let trimmed = self
            .my_trimmed
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_CurveAndTrihedron"))?;
        let mut av = Vec3::default();
        let f = trimmed.first_parameter();
        let l = trimmed.last_parameter();
        let delta = (l - f) / 10.0;
        let mut u = f;
        for _ in 0..=10 {
            av += Vec3::from_xyz(trimmed.d0(u)?.xyz());
            u += delta;
        }
        av.divide(11.0);
        Ok((am, av))
    }

    fn is_translation(&self) -> (bool, f64) {
        let Some(ref c) = self.my_curve else {
            return (false, 0.0);
        };
        if c.get_type() == CurveType::Line {
            (self.my_law.is_constant() || self.my_law.is_only_by_3d_curve(), 0.0)
        } else {
            (false, 0.0)
        }
    }

    fn is_rotation(&self) -> (bool, f64) {
        let Some(ref c) = self.my_curve else {
            return (false, 0.0);
        };
        if c.get_type() == CurveType::Circle {
            (self.my_law.is_only_by_3d_curve(), 0.0)
        } else {
            (false, 0.0)
        }
    }

    fn rotation_centre(&self) -> Result<Pnt> {
        let c = self
            .my_curve
            .as_ref()
            .ok_or(Error::NullObject("GeomFill_CurveAndTrihedron"))?;
        Ok(*c.circle()?.location())
    }
}
