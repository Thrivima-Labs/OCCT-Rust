//! GCPnts_UniformAbscissa and GCPnts_QuasiUniformAbscissa: points at (approximately) equal arc length.

use occt_geom::{CurveType, Shape};
use occt_gp::precision;

use super::abscissa::{AbsType, AbscissaPoint};
use super::curve::GcCurve;
use crate::{Error, Result};

/// GetParameterLengthRatio (Bezier/B-spline: the adaptor's DN(0, 1), at parameter 0 whatever the range).
fn parameter_length_ratio<C: GcCurve + ?Sized>(c: &C) -> Result<f64> {
    Ok(match c.get_type() {
        CurveType::Circle => c.circle_radius()?,
        CurveType::Line => 1.0,
        CurveType::BezierCurve | CurveType::BSplineCurve => {
            if !c.is_rational()? {
                c.dn(0.0, 1)?.magnitude()
            } else {
                f64::MAX
            }
        }
        _ => f64::MAX,
    })
}

fn abs_type<C: GcCurve + ?Sized>(c: &C) -> Result<AbsType> {
    if c.nb_intervals(Shape::C1)? > 1 {
        return Ok(AbsType::AbsComposite);
    }
    Ok(match c.get_type() {
        CurveType::Line | CurveType::Circle => AbsType::LengthParametrized,
        CurveType::BezierCurve => {
            let b = c.bezier_facts()?;
            if b.nb_poles == 2 && !b.rational {
                AbsType::LengthParametrized
            } else {
                AbsType::Parametrized
            }
        }
        CurveType::BSplineCurve => {
            let b = c.bspline_facts()?;
            if b.nb_poles == 2 && !b.rational {
                AbsType::LengthParametrized
            } else {
                AbsType::Parametrized
            }
        }
        _ => AbsType::Parametrized,
    })
}

/// `Perform` of GCPnts_UniformAbscissa.cxx: `params` is the 1-based array (index 0 unused).
fn perform<C: GcCurve + ?Sized>(
    params: &mut [f64],
    c: &C,
    abscissa: f64,
    u1: f64,
    u2: f64,
    total: f64,
    nb_points: &mut i32,
    eps: f64,
    finder_calls: &mut i32,
) -> Result<bool> {
    let len = params.len() as i32 - 1;
    let mut local_done = true;
    let uu1 = u1.min(u2);
    let uu2 = u1.max(u2);
    *nb_points = 0;
    let mut delta = (abscissa / total) * (uu2 - uu1);
    let mut index = 1usize;
    params[index] = uu1;
    let mut not_done = true;
    while not_done {
        let mut ui = params[index] + delta;
        if ui > uu2 {
            ui = uu2;
        }
        *finder_calls += 1;
        let finder = AbscissaPoint::with_guess_tol(c, abscissa, params[index], ui, eps)?;
        if finder.is_done() {
            index += 1;
            let ui = finder.parameter()?;
            if (ui - uu2).abs() <= eps {
                params[index] = uu2;
                not_done = false;
            } else if ui < uu2 {
                params[index] = ui;
            } else {
                params[index] = uu2;
                not_done = false;
            }
            not_done = not_done && (index as i32 + 1 <= len);
        } else {
            local_done = false;
            not_done = true;
            delta -= delta / 10.;
            if delta <= precision::p_confusion() {
                break;
            }
        }
    }
    *nb_points = index as i32;
    Ok(local_done)
}

fn perform_length_parametrized<C: GcCurve + ?Sized>(
    params: &mut [f64],
    c: &C,
    abscissa: f64,
    u1: f64,
    u2: f64,
    total: f64,
    nb_points: &mut i32,
    eps: f64,
) -> Result<bool> {
    let len = params.len() as i32 - 1;
    let mut uu1 = u1.min(u2);
    let mut uu2 = u1.max(u2);
    let ratio = parameter_length_ratio(c)?;
    if abscissa < 0.0 {
        uu2 = u1.min(u2);
        uu1 = u1.max(u2);
    }
    let delta = (abscissa / total) * (uu2 - uu1);
    let mut index = 1usize;
    *nb_points = 0;
    params[index] = uu1;
    let mut not_done = true;
    while not_done {
        index += 1;
        let ui = params[index - 1] + delta;
        if (ui - uu2).abs() <= eps {
            params[index] = uu2;
            not_done = false;
        } else if ui < uu2 {
            params[index] = ui;
        } else {
            not_done = false;
            if (params[index - 1] - uu2).abs() * ratio / abscissa < 0.1 {
                params[index - 1] = uu2;
                index -= 1;
            } else {
                params[index] = uu2;
            }
        }
        not_done = (index as i32 + 1 <= len) && not_done;
    }
    *nb_points = index as i32;
    Ok(true)
}

/// GCPnts_UniformAbscissa.
#[derive(Clone, Debug, Default)]
pub struct UniformAbscissa {
    done: bool,
    nb_points: i32,
    abscissa: f64,
    /// 1-based (index 0 unused); its length is OCCT's array length + 1.
    params: Vec<f64>,
    /// GCPnts_AbscissaPoint runs in the parametrized path (not an OCCT accessor).
    pub finder_calls: i32,
}

impl UniformAbscissa {
    /// GCPnts_UniformAbscissa(C, Abscissa, U1, U2, Toler) (Initialize with an abscissa).
    pub fn with_abscissa<C: GcCurve + ?Sized>(c: &C, abscissa: f64, u1: f64, u2: f64, tol: f64) -> Result<Self> {
        let mut s = Self { abscissa, ..Default::default() };
        let eps = c.resolution(tol.max(precision::confusion()))?;
        let l = AbscissaPoint::length(c, u1, u2, Some(eps))?;
        if l <= precision::confusion() {
            return Ok(s);
        }
        let size_r = l / abscissa.abs() + 5.;
        if size_r >= i32::MAX as f64 {
            return Ok(s);
        }
        let size = size_r as i32;
        s.params = vec![0.0; size as usize + 1];
        s.run(c, abscissa, u1, u2, l, eps)?;
        Ok(s)
    }
    /// GCPnts_UniformAbscissa(C, Abscissa, Toler) on the curve's range.
    pub fn with_abscissa_all<C: GcCurve + ?Sized>(c: &C, abscissa: f64, tol: f64) -> Result<Self> {
        Self::with_abscissa(c, abscissa, c.first_parameter(), c.last_parameter(), tol)
    }
    /// GCPnts_UniformAbscissa(C, NbPoints, U1, U2, Toler).
    pub fn with_nb_points<C: GcCurve + ?Sized>(c: &C, nb_points: i32, u1: f64, u2: f64, tol: f64) -> Result<Self> {
        if nb_points <= 1 {
            // Standard_ConstructionError_Raise_if: compiled out in release OCCT, kept here.
            return Err(Error::Construction("GCPnts_UniformAbscissa::Initialize - number of points should be >= 2"));
        }
        let mut s = Self::default();
        let eps = c.resolution(tol.max(precision::confusion()))?;
        let l = AbscissaPoint::length(c, u1, u2, Some(eps))?;
        if l <= precision::confusion() {
            return Ok(s);
        }
        let abscissa = l / (nb_points - 1) as f64;
        s.abscissa = abscissa;
        let size = nb_points + 5;
        s.params = vec![0.0; size as usize + 1];
        s.run(c, abscissa, u1, u2, l, eps)?;
        Ok(s)
    }
    /// GCPnts_UniformAbscissa(C, NbPoints, Toler) on the curve's range.
    pub fn with_nb_points_all<C: GcCurve + ?Sized>(c: &C, nb_points: i32, tol: f64) -> Result<Self> {
        Self::with_nb_points(c, nb_points, c.first_parameter(), c.last_parameter(), tol)
    }
    fn run<C: GcCurve + ?Sized>(&mut self, c: &C, abscissa: f64, u1: f64, u2: f64, l: f64, eps: f64) -> Result<()> {
        self.nb_points = 0;
        self.done = match abs_type(c)? {
            AbsType::LengthParametrized => {
                perform_length_parametrized(&mut self.params, c, abscissa, u1, u2, l, &mut self.nb_points, eps)?
            }
            AbsType::Parametrized | AbsType::AbsComposite => {
                perform(&mut self.params, c, abscissa, u1, u2, l, &mut self.nb_points, eps, &mut self.finder_calls)?
            }
        };
        Ok(())
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// NbPoints(): StdFail_NotDone when not done (a header check, kept in release OCCT).
    pub fn nb_points(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_UniformAbscissa::NbPoints"));
        }
        Ok(self.nb_points)
    }
    /// NbPoints as stored, whatever IsDone says.
    pub fn nb_points_raw(&self) -> i32 {
        self.nb_points
    }
    pub fn parameter(&self, i: i32) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_UniformAbscissa::Parameter"));
        }
        Ok(self.params[i as usize])
    }
    pub fn abscissa(&self) -> f64 {
        self.abscissa
    }
}

/// GCPnts_QuasiUniformAbscissa.
#[derive(Clone, Debug, Default)]
pub struct QuasiUniformAbscissa {
    done: bool,
    nb_points: i32,
    params: Vec<f64>,
}

impl QuasiUniformAbscissa {
    /// GCPnts_QuasiUniformAbscissa(C, NbPoints, U1, U2).
    pub fn new<C: GcCurve + ?Sized>(c: &C, nb_points: i32, u1: f64, u2: f64) -> Result<Self> {
        let mut s = Self::default();
        let t = c.get_type();
        if t != CurveType::BezierCurve && t != CurveType::BSplineCurve {
            let ua = UniformAbscissa::with_nb_points(c, nb_points, u1, u2, -1.0)?;
            s.done = ua.is_done();
            // NbPoints/Parameter are inline with a StdFail_NotDone Raise_if, compiled out in the .cxx: when the
            // abscissa run is not done, OCCT copies its (zero) count without throwing.
            s.nb_points = ua.nb_points_raw();
            s.params = vec![0.0; s.nb_points as usize + 1];
            for i in 1..=s.nb_points {
                s.params[i as usize] = ua.params[i as usize];
            }
            return Ok(s);
        }
        if nb_points <= 1 {
            return Err(Error::Construction("GCPnts_QuasiUniformAbscissa::Initialize(), number of points should be >= 2"));
        }
        s.nb_points = nb_points;
        let mut length = 0.0;
        let du = (u2 - u1) / (2 * nb_points - 1) as f64;
        let n2 = 2 * nb_points as usize;
        let mut lp = vec![(0.0f64, 0.0f64); n2 + 1];
        let mut p1 = c.d0(u1)?;
        for i in 0..n2 {
            let p2 = c.d0(u1 + i as f64 * du)?;
            let d = p1.distance(&p2);
            length += d;
            lp[i + 1] = (length, u1 + (i as f64 * du));
            p1 = p2;
        }
        s.params = vec![0.0; nb_points as usize + 1];
        if length == 0.0 {
            let step = (u2 - u1) / (nb_points - 1) as f64;
            s.params[1] = u1;
            for i in 2..nb_points {
                s.params[i as usize] = u1 + step * (i - 1) as f64;
            }
        } else {
            let dcorde = length / (nb_points - 1) as f64;
            let mut corde = dcorde;
            let mut index = 1usize;
            s.params[1] = u1;
            for i in 2..nb_points {
                while lp[index].0 < corde {
                    index += 1;
                }
                let alpha = (corde - lp[index - 1].0) / (lp[index].0 - lp[index - 1].0);
                let u = lp[index - 1].1 + alpha * (lp[index].1 - lp[index - 1].1);
                s.params[i as usize] = u;
                corde = i as f64 * dcorde;
            }
        }
        s.params[nb_points as usize] = u2;
        s.done = true;
        Ok(s)
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_points(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_QuasiUniformAbscissa::NbPoints"));
        }
        Ok(self.nb_points)
    }
    pub fn parameter(&self, i: i32) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GCPnts_QuasiUniformAbscissa::Parameter"));
        }
        Ok(self.params[i as usize])
    }
}
