//! Approx_CurvlinFunc and Approx_CurvilinearParameter (ModelingData/TKGeomBase/Approx/Approx_CurvlinFunc.cxx,
//! Approx_CurvilinearParameter.cxx): arc-length reparametrisation of a 3D curve, a curve on a surface, or a
//! curve on two surfaces, and its B-spline approximation via AdvApprox_ApproxAFunction.

use std::cell::Cell;

use occt_approx2::adv_approx::{ApproxAFunction, EvaluatorFunction, PrefAndRec};
use occt_approx2::geomlib::tools::fuse_intervals;
use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_brepbuilder2::gcpnts::{AbscissaPoint, GcCurve, PolyFacts};
use occt_geom::geom2d::BSplineCurve2d;
use occt_geom::{BSplineCurve, CurveType, GeomCurve, Shape};
use occt_gp::{precision, Pnt, Vec3};

use crate::app_cont::cmax;
use crate::{Error, Result};

/// Newtype implementing `GcCurve` for `occt_brepadaptor::CurveOnSurface` (kept private here because
/// `occt-brepbuilder2` does not implement `GcCurve` for `CurveOnSurface`).
struct CosGc<'a>(&'a CurveOnSurface);

impl GcCurve for CosGc<'_> {
    const IS_3D: bool = true;
    fn first_parameter(&self) -> f64 {
        self.0.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.0.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.0.get_type()
    }
    fn nb_intervals(&self, s: Shape) -> occt_brepbuilder2::Result<i32> {
        self.0.nb_intervals(s).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn intervals(&self, s: Shape) -> occt_brepbuilder2::Result<Vec<f64>> {
        self.0.intervals(s).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn resolution(&self, r: f64) -> occt_brepbuilder2::Result<f64> {
        self.0.resolution(r).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn is_periodic(&self) -> occt_brepbuilder2::Result<bool> {
        self.0.is_periodic().map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn is_rational(&self) -> occt_brepbuilder2::Result<bool> {
        self.0.is_rational().map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn degree(&self) -> occt_brepbuilder2::Result<i32> {
        self.0.degree().map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn nb_poles(&self) -> occt_brepbuilder2::Result<i32> {
        self.0.nb_poles().map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn circle_radius(&self) -> occt_brepbuilder2::Result<f64> {
        self.0.circle().map(|c| c.radius()).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn d0(&self, u: f64) -> occt_brepbuilder2::Result<Pnt> {
        self.0.d0(u).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn d1(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3)> {
        self.0.d1(u).map(|r| (r.p, r.d1)).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn d2(&self, u: f64) -> occt_brepbuilder2::Result<(Pnt, Vec3, Vec3)> {
        self.0.d2(u).map(|r| (r.p, r.d1, r.d2)).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        self.0.dn(u, n).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn bezier_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        let b = self.0.bezier().map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))?;
        Ok(PolyFacts {
            nb_poles: b.nb_poles(),
            degree: b.degree(),
            rational: b.is_rational(),
            first_parameter: b.first_parameter(),
        })
    }
    fn bspline_facts(&self) -> occt_brepbuilder2::Result<PolyFacts> {
        let b = self.0.bspline().map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))?;
        Ok(PolyFacts {
            nb_poles: b.nb_poles(),
            degree: b.degree(),
            rational: b.is_rational(),
            first_parameter: b.first_parameter(),
        })
    }
    fn bezier_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        self.0.bezier().and_then(|b| b.dn(u, n).map_err(Into::into)).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
    fn bspline_dn(&self, u: f64, n: i32) -> occt_brepbuilder2::Result<Vec3> {
        self.0.bspline().and_then(|b| b.dn(u, n).map_err(Into::into)).map_err(|e| occt_brepbuilder2::Error::Failure(leak_static(e)))
    }
}

fn leak_static(_e: occt_brepadaptor::Error) -> &'static str {
    "CurveOnSurface evaluation error"
}

fn cubic(x: f64, xi: &[f64; 4], yi: &[f64; 4]) -> f64 {
    let i1 = (yi[0] - yi[1]) / (xi[0] - xi[1]);
    let i2 = (yi[1] - yi[2]) / (xi[1] - xi[2]);
    let i3 = (yi[2] - yi[3]) / (xi[2] - xi[3]);
    let i21 = (i1 - i2) / (xi[0] - xi[2]);
    let i22 = (i2 - i3) / (xi[1] - xi[3]);
    let i31 = (i21 - i22) / (xi[0] - xi[3]);
    yi[0] + (x - xi[0]) * (i1 + (x - xi[1]) * (i21 + (x - xi[2]) * i31))
}

fn find_four_points(
    mut n_interval: i32,
    si: &[f64],
    ui: &[f64],
    prev_s: f64,
    prev_u: f64,
) -> Result<([f64; 4], [f64; 4])> {
    let nb_int = si.len() as i32 - 1;
    if nb_int < 3 {
        return Err(Error::Construction("Approx_CurvlinFunc::GetUParameter"));
    }
    if n_interval < 1 {
        n_interval = 1;
    } else if n_interval > nb_int - 2 {
        n_interval = nb_int - 2;
    }
    let mut xi = [0.0; 4];
    let mut yi = [0.0; 4];
    for i in 0..4usize {
        let idx = (n_interval - 1) as usize + i;
        xi[i] = si[idx];
        yi[i] = ui[idx];
    }
    for i in 0..3usize {
        if xi[i] < prev_s && prev_s < xi[i + 1] {
            for j in 0..i {
                xi[j] = xi[j + 1];
                yi[j] = yi[j + 1];
            }
            xi[i] = prev_s;
            yi[i] = prev_u;
            break;
        }
    }
    Ok((xi, yi))
}

/// Approx_CurvlinFunc.
#[derive(Clone, Debug)]
pub struct CurvlinFunc {
    c3d: Option<CurveAdaptor>,
    c2d1: Option<Curve2dAdaptor>,
    c2d2: Option<Curve2dAdaptor>,
    surf1: Option<SurfaceAdaptor>,
    surf2: Option<SurfaceAdaptor>,
    case: i32,
    first_s: f64,
    last_s: f64,
    first_u1: f64,
    last_u1: f64,
    first_u2: f64,
    last_u2: f64,
    length: f64,
    length1: f64,
    length2: f64,
    tol_len: f64,
    si_1: Vec<f64>,
    ui_1: Vec<f64>,
    si_2: Vec<f64>,
    ui_2: Vec<f64>,
    prev_s: Cell<f64>,
    prev_u: Cell<f64>,
}

impl CurvlinFunc {
    /// Approx_CurvlinFunc(C, Tol)
    pub fn from_curve3d(c: &CurveAdaptor, tol: f64) -> Result<Self> {
        let mut s = Self {
            c3d: Some(c.clone()),
            c2d1: None,
            c2d2: None,
            surf1: None,
            surf2: None,
            case: 1,
            first_s: 0.0,
            last_s: 1.0,
            first_u1: 0.0,
            last_u1: 0.0,
            first_u2: 0.0,
            last_u2: 0.0,
            length: 0.0,
            length1: 0.0,
            length2: 0.0,
            tol_len: tol,
            si_1: Vec::new(),
            ui_1: Vec::new(),
            si_2: Vec::new(),
            ui_2: Vec::new(),
            prev_s: Cell::new(0.0),
            prev_u: Cell::new(0.0),
        };
        s.init()?;
        Ok(s)
    }

    /// Approx_CurvlinFunc(C2D, S, Tol)
    pub fn from_curve_on_surface(c2d: &Curve2dAdaptor, surf: &SurfaceAdaptor, tol: f64) -> Result<Self> {
        let mut s = Self {
            c3d: None,
            c2d1: Some(c2d.clone()),
            c2d2: None,
            surf1: Some(surf.clone()),
            surf2: None,
            case: 2,
            first_s: 0.0,
            last_s: 1.0,
            first_u1: 0.0,
            last_u1: 0.0,
            first_u2: 0.0,
            last_u2: 0.0,
            length: 0.0,
            length1: 0.0,
            length2: 0.0,
            tol_len: tol,
            si_1: Vec::new(),
            ui_1: Vec::new(),
            si_2: Vec::new(),
            ui_2: Vec::new(),
            prev_s: Cell::new(0.0),
            prev_u: Cell::new(0.0),
        };
        s.init()?;
        Ok(s)
    }

    /// Approx_CurvlinFunc(C2D1, C2D2, S1, S2, Tol)
    pub fn from_curve_on_two_surfaces(
        c2d1: &Curve2dAdaptor,
        c2d2: &Curve2dAdaptor,
        s1: &SurfaceAdaptor,
        s2: &SurfaceAdaptor,
        tol: f64,
    ) -> Result<Self> {
        let mut s = Self {
            c3d: None,
            c2d1: Some(c2d1.clone()),
            c2d2: Some(c2d2.clone()),
            surf1: Some(s1.clone()),
            surf2: Some(s2.clone()),
            case: 3,
            first_s: 0.0,
            last_s: 1.0,
            first_u1: 0.0,
            last_u1: 0.0,
            first_u2: 0.0,
            last_u2: 0.0,
            length: 0.0,
            length1: 0.0,
            length2: 0.0,
            tol_len: tol,
            si_1: Vec::new(),
            ui_1: Vec::new(),
            si_2: Vec::new(),
            ui_2: Vec::new(),
            prev_s: Cell::new(0.0),
            prev_u: Cell::new(0.0),
        };
        s.init()?;
        Ok(s)
    }

    fn init(&mut self) -> Result<()> {
        match self.case {
            1 => {
                let c = self.c3d.clone().unwrap();
                let (si, ui) = self.init_curve(&c)?;
                self.si_1 = si;
                self.ui_1 = ui;
                self.first_u1 = c.first_parameter();
                self.last_u1 = c.last_parameter();
                self.first_u2 = 0.0;
                self.last_u2 = 0.0;
            }
            2 => {
                let cos = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                let (si, ui) = self.init_curve(&CosGc(&cos))?;
                self.si_1 = si;
                self.ui_1 = ui;
                self.first_u1 = cos.first_parameter();
                self.last_u1 = cos.last_parameter();
                self.first_u2 = 0.0;
                self.last_u2 = 0.0;
            }
            _ => {
                let cos1 = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                let (si1, ui1) = self.init_curve(&CosGc(&cos1))?;
                self.si_1 = si1;
                self.ui_1 = ui1;
                self.first_u1 = cos1.first_parameter();
                self.last_u1 = cos1.last_parameter();
                let cos2 = CurveOnSurface::new(self.c2d2.clone().unwrap(), self.surf2.clone().unwrap())?;
                let (si2, ui2) = self.init_curve(&CosGc(&cos2))?;
                self.si_2 = si2;
                self.ui_2 = ui2;
                self.first_u2 = cos2.first_parameter();
                self.last_u2 = cos2.last_parameter();
            }
        }
        self.compute_length()?;
        Ok(())
    }

    fn init_curve<C: GcCurve + ?Sized>(&self, c: &C) -> Result<(Vec<f64>, Vec<f64>)> {
        let first_u = c.first_parameter();
        let last_u = c.last_parameter();
        let nb_int = 10usize;
        let nb_int_c3 = c.nb_intervals(Shape::C3)? as usize;
        let disc = if nb_int_c3 > 1 { c.intervals(Shape::C3)? } else { vec![first_u, last_u] };
        let total = nb_int_c3 * nb_int;
        let mut ui = vec![0.0; total + 1];
        let mut si = vec![0.0; total + 1];
        ui[0] = first_u;
        si[0] = 0.0;
        let mut i = 1usize;
        for j in 0..nb_int_c3 {
            let step = (disc[j + 1] - disc[j]) / nb_int as f64;
            for _ in 0..nb_int {
                ui[i] = ui[i - 1] + step;
                si[i] = si[i - 1] + AbscissaPoint::length(c, ui[i - 1], ui[i], Some(self.tol_len))?;
                i += 1;
            }
        }
        let len = si[total];
        for v in &mut si {
            *v /= len;
        }
        self.prev_s.set(self.first_s);
        self.prev_u.set(first_u);
        Ok((si, ui))
    }

    fn compute_length(&mut self) -> Result<()> {
        match self.case {
            1 => {
                let c = self.c3d.as_ref().unwrap();
                self.length = AbscissaPoint::length(c, c.first_parameter(), c.last_parameter(), Some(self.tol_len))?;
                self.length1 = 0.0;
                self.length2 = 0.0;
            }
            2 => {
                let cos = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                self.length =
                    AbscissaPoint::length(&CosGc(&cos), cos.first_parameter(), cos.last_parameter(), Some(self.tol_len))?;
                self.length1 = 0.0;
                self.length2 = 0.0;
            }
            _ => {
                let cos1 = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                self.length1 = AbscissaPoint::length(
                    &CosGc(&cos1),
                    cos1.first_parameter(),
                    cos1.last_parameter(),
                    Some(self.tol_len),
                )?;
                let cos2 = CurveOnSurface::new(self.c2d2.clone().unwrap(), self.surf2.clone().unwrap())?;
                self.length2 = AbscissaPoint::length(
                    &CosGc(&cos2),
                    cos2.first_parameter(),
                    cos2.last_parameter(),
                    Some(self.tol_len),
                )?;
                self.length = (self.length1 + self.length2) / 2.0;
            }
        }
        Ok(())
    }

    pub fn set_tol(&mut self, tol: f64) {
        self.tol_len = tol;
    }
    pub fn first_parameter(&self) -> f64 {
        self.first_s
    }
    pub fn last_parameter(&self) -> f64 {
        self.last_s
    }
    pub fn get_length(&self) -> f64 {
        self.length
    }

    pub fn nb_intervals(&self, s: Shape) -> Result<i32> {
        match self.case {
            1 => Ok(self.c3d.as_ref().unwrap().nb_intervals(s)?),
            2 => {
                let cos = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                Ok(cos.nb_intervals(s)?)
            }
            _ => {
                let cos1 = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                let t1 = cos1.intervals(s)?;
                let cos2 = CurveOnSurface::new(self.c2d2.clone().unwrap(), self.surf2.clone().unwrap())?;
                let t2 = cos2.intervals(s)?;
                let f = fuse_intervals(&t1, &t2, precision::p_confusion(), false);
                Ok(f.len() as i32 - 1)
            }
        }
    }

    pub fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        let mut t = match self.case {
            1 => self.c3d.as_ref().unwrap().intervals(s)?,
            2 => {
                let cos = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                cos.intervals(s)?
            }
            _ => {
                let cos1 = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                let t1 = cos1.intervals(s)?;
                let cos2 = CurveOnSurface::new(self.c2d2.clone().unwrap(), self.surf2.clone().unwrap())?;
                let t2 = cos2.intervals(s)?;
                fuse_intervals(&t1, &t2, precision::p_confusion(), false)
            }
        };
        for item in &mut t {
            *item = self.get_s_parameter(*item)?;
        }
        Ok(t)
    }

    pub fn trim(&mut self, first: f64, last: f64, tol: f64) -> Result<()> {
        if first < 0.0 || last > 1.0 {
            return Err(Error::OutOfRange("Approx_CurvlinFunc::Trim"));
        }
        if (last - first) < tol {
            return Ok(());
        }
        match self.case {
            1 => {
                let c = self.c3d.as_ref().unwrap().trim(self.first_u1, self.last_u1, tol)?;
                let fu = self.get_u_parameter(&c, first, 1)?;
                let lu = self.get_u_parameter(&c, last, 1)?;
                self.c3d = Some(c.trim(fu, lu, tol)?);
            }
            3 => {
                let cos2 = CurveOnSurface::new(self.c2d2.clone().unwrap(), self.surf2.clone().unwrap())?
                    .trim(self.first_u2, self.last_u2, tol)?;
                let fu = self.get_u_parameter(&CosGc(&cos2), first, 1)?;
                let lu = self.get_u_parameter(&CosGc(&cos2), last, 1)?;
                let cos2 = cos2.trim(fu, lu, tol)?;
                self.c2d2 = cos2.get_curve().cloned();
                self.surf2 = cos2.get_surface().cloned();

                let cos1 = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?
                    .trim(self.first_u1, self.last_u1, tol)?;
                let fu = self.get_u_parameter(&CosGc(&cos1), first, 1)?;
                let lu = self.get_u_parameter(&CosGc(&cos1), last, 1)?;
                let cos1 = cos1.trim(fu, lu, tol)?;
                self.c2d1 = cos1.get_curve().cloned();
                self.surf1 = cos1.get_surface().cloned();
            }
            _ => {
                let cos1 = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?
                    .trim(self.first_u1, self.last_u1, tol)?;
                let fu = self.get_u_parameter(&CosGc(&cos1), first, 1)?;
                let lu = self.get_u_parameter(&CosGc(&cos1), last, 1)?;
                let cos1 = cos1.trim(fu, lu, tol)?;
                self.c2d1 = cos1.get_curve().cloned();
                self.surf1 = cos1.get_surface().cloned();
            }
        }
        self.first_s = first;
        self.last_s = last;
        Ok(())
    }

    pub fn get_s_parameter(&self, u: f64) -> Result<f64> {
        match self.case {
            1 => {
                let c = self.c3d.as_ref().unwrap();
                Ok(self.first_s + AbscissaPoint::length(c, c.first_parameter(), u, Some(self.tol_len))? / self.length)
            }
            2 => {
                let cos = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                Ok(self.first_s
                    + AbscissaPoint::length(&CosGc(&cos), cos.first_parameter(), u, Some(self.tol_len))? / self.length)
            }
            _ => {
                let cos1 = CurveOnSurface::new(self.c2d1.clone().unwrap(), self.surf1.clone().unwrap())?;
                let s1 = self.first_s
                    + AbscissaPoint::length(&CosGc(&cos1), cos1.first_parameter(), u, Some(self.tol_len))?
                        / self.length1;
                let cos2 = CurveOnSurface::new(self.c2d2.clone().unwrap(), self.surf2.clone().unwrap())?;
                let s2 = self.first_s
                    + AbscissaPoint::length(&CosGc(&cos2), cos2.first_parameter(), u, Some(self.tol_len))?
                        / self.length2;
                Ok((s1 + s2) / 2.0)
            }
        }
    }

    pub fn get_u_parameter<C: GcCurve + ?Sized>(&self, c: &C, s: f64, num_curve: i32) -> Result<f64> {
        if !(0.0..=1.0).contains(&s) {
            return Err(Error::Construction("Approx_CurvlinFunc::GetUParameter"));
        }
        let (init_u, init_s, length) = if num_curve == 1 {
            (&self.ui_1, &self.si_1, if self.case == 3 { self.length1 } else { self.length })
        } else {
            (&self.ui_2, &self.si_2, self.length2)
        };
        let nb_int = init_u.len() as i32 - 1;
        let n_interval = if s == 1.0 {
            nb_int - 1
        } else {
            let mut found = nb_int;
            for i in 0..nb_int {
                if init_s[i as usize] <= s && s < init_s[i as usize + 1] {
                    found = i;
                    break;
                }
            }
            found
        };
        let ni = n_interval as usize;
        if s == init_s[ni] {
            return Ok(init_u[ni]);
        }
        if s == init_s[ni + 1] {
            return Ok(init_u[ni + 1]);
        }
        let base = init_u[ni];
        let delta_s = (s - init_s[ni]) * length;
        let (xi, yi) = find_four_points(n_interval, init_s, init_u, self.prev_s.get(), self.prev_u.get())?;
        let u_guess = cubic(s, &xi, &yi);
        let u = AbscissaPoint::with_guess_tol(c, delta_s, base, u_guess, self.tol_len)?.parameter()?;
        self.prev_s.set(s);
        self.prev_u.set(u);
        Ok(u)
    }

    pub fn eval_case1(&self, s: f64, order: i32, result: &mut [f64; 3]) -> Result<bool> {
        if self.case != 1 {
            return Err(Error::Construction("Approx_CurvlinFunc::EvalCase1"));
        }
        let c = self.c3d.as_ref().unwrap();
        let u = self.get_u_parameter(c, s, 1)?;
        match order {
            0 => {
                let p = c.d0(u)?;
                *result = [p.x(), p.y(), p.z()];
            }
            1 => {
                let d = c.d1(u)?;
                let mag = d.d1.magnitude();
                let du_ds = self.length / mag;
                let dc_ds = d.d1 * du_ds;
                *result = [dc_ds.x(), dc_ds.y(), dc_ds.z()];
            }
            2 => {
                let d = c.d2(u)?;
                let mag = d.d1.magnitude();
                let du_ds = self.length / mag;
                let d2u_ds2 = -self.length * d.d1.dot(&d.d2) * du_ds / (mag * mag * mag);
                let d2c_ds2 = d.d2 * du_ds * du_ds + d.d1 * d2u_ds2;
                *result = [d2c_ds2.x(), d2c_ds2.y(), d2c_ds2.z()];
            }
            _ => {
                *result = [0.0; 3];
                return Ok(false);
            }
        }
        Ok(true)
    }

    pub fn eval_case2(&self, s: f64, order: i32, result: &mut [f64; 5]) -> Result<bool> {
        if self.case != 2 {
            return Err(Error::Construction("Approx_CurvlinFunc::EvalCase2"));
        }
        self.eval_cur_on_sur(s, order, result, 1)
    }

    pub fn eval_case3(&mut self, s: f64, order: i32, result: &mut [f64; 7]) -> Result<bool> {
        if self.case != 3 {
            return Err(Error::Construction("Approx_CurvlinFunc::EvalCase3"));
        }
        let mut r1 = [0.0; 5];
        let mut r2 = [0.0; 5];
        let mut done = self.eval_cur_on_sur(s, order, &mut r1, 1)?;
        done = self.eval_cur_on_sur(s, order, &mut r2, 2)? && done;
        result[0] = r1[0];
        result[1] = r1[1];
        result[2] = r2[0];
        result[3] = r2[1];
        result[4] = 0.5 * (r1[2] + r2[2]);
        result[5] = 0.5 * (r1[3] + r2[3]);
        result[6] = 0.5 * (r1[4] + r2[4]);
        Ok(done)
    }

    fn eval_cur_on_sur(&self, s: f64, order: i32, result: &mut [f64; 5], num_curve: i32) -> Result<bool> {
        let (cur2d, surf, length) = match num_curve {
            1 => (
                self.c2d1.as_ref().unwrap(),
                self.surf1.as_ref().unwrap(),
                if self.case == 3 { self.length1 } else { self.length },
            ),
            2 => (self.c2d2.as_ref().unwrap(), self.surf2.as_ref().unwrap(), self.length2),
            _ => return Err(Error::Construction("Approx_CurvlinFunc::EvalCurOnSur")),
        };
        let cos = CurveOnSurface::new(cur2d.clone(), surf.clone())?;
        let u = self.get_u_parameter(&CosGc(&cos), s, num_curve)?;
        match order {
            0 => {
                let c2d = cur2d.d0(u)?;
                let c = surf.d0(c2d.x(), c2d.y())?;
                *result = [c2d.x(), c2d.y(), c.x(), c.y(), c.z()];
            }
            1 => {
                let r2 = cur2d.d1(u)?;
                let dv_du = r2.d1.x();
                let dw_du = r2.d1.y();
                let rs = surf.d1(r2.p.x(), r2.p.y())?;
                let dc_du = rs.d1u * dv_du + rs.d1v * dw_du;
                let mag = dc_du.magnitude();
                let du_ds = length / mag;
                let dv_ds = dv_du * du_ds;
                let dw_ds = dw_du * du_ds;
                let dc_ds = dc_du * du_ds;
                *result = [dv_ds, dw_ds, dc_ds.x(), dc_ds.y(), dc_ds.z()];
            }
            2 => {
                let r2 = cur2d.d2(u)?;
                let dv_du = r2.d1.x();
                let dw_du = r2.d1.y();
                let d2v_du2 = r2.d2.x();
                let d2w_du2 = r2.d2.y();
                let rs = surf.d2(r2.p.x(), r2.p.y())?;
                let dc_du = rs.d1u * dv_du + rs.d1v * dw_du;
                let d2c_du2 = (rs.d2u * dv_du + rs.d2uv * dw_du) * dv_du
                    + rs.d1u * d2v_du2
                    + (rs.d2uv * dv_du + rs.d2v * dw_du) * dw_du
                    + rs.d1v * d2w_du2;
                let mag = dc_du.magnitude();
                let du_ds = length / mag;
                let d2u_ds2 = -length * dc_du.dot(&d2c_du2) * du_ds / (mag * mag * mag);
                let dv_ds = dv_du * du_ds;
                let dw_ds = dw_du * du_ds;
                let d2v_ds2 = (d2v_du2 * du_ds) * du_ds + dv_du * d2u_ds2;
                let d2w_ds2 = (d2w_du2 * du_ds) * du_ds + dw_du * d2u_ds2;
                // OCCT recomputes d2u_ds2 here (without the `length / mag` factor) and never uses it.
                let _d2u_ds2 = -dc_du.dot(&d2c_du2) * du_ds / (mag * mag);
                let d2c_ds2 = (rs.d2u * dv_ds + rs.d2uv * dw_ds) * dv_ds
                    + rs.d1u * d2v_ds2
                    + (rs.d2v * dw_ds + rs.d2uv * dv_ds) * dw_ds
                    + rs.d1v * d2w_ds2;
                *result = [d2v_ds2, d2w_ds2, d2c_ds2.x(), d2c_ds2.y(), d2c_ds2.z()];
            }
            _ => {
                *result = [0.0; 5];
                return Ok(false);
            }
        }
        Ok(true)
    }
}

// ------------------------------------------------------------------------------------------ evaluators

struct EvalCurv {
    fonct: CurvlinFunc,
    start_end_sav: [f64; 2],
    calls: usize,
}

impl EvaluatorFunction for EvalCurv {
    fn evaluate(
        &mut self,
        dimension: i32,
        start_end: [f64; 2],
        param: f64,
        order: i32,
        result: &mut [f64],
    ) -> occt_approx2::Result<i32> {
        self.calls += 1;
        let mut error_code = 0;
        if dimension != 3 {
            error_code = 1;
        }
        if param < start_end[0] || param > start_end[1] {
            error_code = 2;
        }
        if start_end[0] != self.start_end_sav[0] || start_end[1] != self.start_end_sav[1] {
            self.fonct.trim(start_end[0], start_end[1], precision::confusion()).map_err(|_| {
                occt_approx2::Error::Failure("Approx_CurvlinFunc::Trim failed")
            })?;
            self.start_end_sav = start_end;
        }
        let mut res = [0.0; 3];
        match self.fonct.eval_case1(param, order, &mut res) {
            Ok(true) => {}
            _ => error_code = 3,
        }
        result[..3].copy_from_slice(&res);
        Ok(error_code)
    }
}

struct EvalCurvOnSurf {
    fonct: CurvlinFunc,
    start_end_sav: [f64; 2],
    calls: usize,
}

impl EvaluatorFunction for EvalCurvOnSurf {
    fn evaluate(
        &mut self,
        dimension: i32,
        start_end: [f64; 2],
        param: f64,
        order: i32,
        result: &mut [f64],
    ) -> occt_approx2::Result<i32> {
        self.calls += 1;
        let mut error_code = 0;
        if dimension != 5 {
            error_code = 1;
        }
        if param < start_end[0] || param > start_end[1] {
            error_code = 2;
        }
        if start_end[0] != self.start_end_sav[0] || start_end[1] != self.start_end_sav[1] {
            self.fonct.trim(start_end[0], start_end[1], precision::confusion()).map_err(|_| {
                occt_approx2::Error::Failure("Approx_CurvlinFunc::Trim failed")
            })?;
            self.start_end_sav = start_end;
        }
        let mut res = [0.0; 5];
        match self.fonct.eval_case2(param, order, &mut res) {
            Ok(true) => {}
            _ => error_code = 3,
        }
        result[..5].copy_from_slice(&res);
        Ok(error_code)
    }
}

struct EvalCurvOn2Surf {
    fonct: CurvlinFunc,
    calls: usize,
}

impl EvaluatorFunction for EvalCurvOn2Surf {
    fn evaluate(
        &mut self,
        dimension: i32,
        start_end: [f64; 2],
        param: f64,
        order: i32,
        result: &mut [f64],
    ) -> occt_approx2::Result<i32> {
        self.calls += 1;
        let mut error_code = 0;
        if dimension != 7 {
            error_code = 1;
        }
        if param < start_end[0] || param > start_end[1] {
            error_code = 2;
        }
        let mut res = [0.0; 7];
        match self.fonct.eval_case3(param, order, &mut res) {
            Ok(true) => {}
            _ => error_code = 3,
        }
        result[..7].copy_from_slice(&res);
        Ok(error_code)
    }
}

// ------------------------------------------------------------------------------------------ Approx_CurvilinearParameter

/// Approx_CurvilinearParameter.
#[derive(Clone, Debug)]
pub struct CurvilinearParameter {
    done: bool,
    has_result: bool,
    curve3d: Option<BSplineCurve>,
    curve2d1: Option<BSplineCurve2d>,
    curve2d2: Option<BSplineCurve2d>,
    max_error3d: f64,
    max_error2d1: f64,
    max_error2d2: f64,
    /// Not in OCCT: evaluator calls (iteration trace).
    pub evaluator_calls: usize,
}

impl CurvilinearParameter {
    fn tolerance_computation(c2d: &Curve2dAdaptor, s: &SurfaceAdaptor, max_number: i32, tol: f64) -> Result<(f64, f64)> {
        let first_u = c2d.first_parameter();
        let last_u = c2d.last_parameter();
        let mut max_ds_dv = 1.0f64;
        let mut max_ds_dw = 1.0f64;
        for i in 1..=max_number {
            let u = first_u + (i - 1) as f64 * (last_u - first_u) / (max_number - 1) as f64;
            let p2d = c2d.value(u)?;
            let rs = s.d1(p2d.x(), p2d.y())?;
            max_ds_dv = cmax(max_ds_dv, rs.d1u.magnitude());
            max_ds_dw = cmax(max_ds_dw, rs.d1v.magnitude());
        }
        Ok((tol / (4.0 * max_ds_dv), tol / (4.0 * max_ds_dw)))
    }

    /// Approx_CurvilinearParameter(C3D, Tol, Order, MaxDegree, MaxSegments)
    pub fn from_curve3d(
        c3d: &CurveAdaptor,
        tol: f64,
        order: Shape,
        max_degree: i32,
        max_segments: i32,
    ) -> Result<Self> {
        let fonct = CurvlinFunc::from_curve3d(c3d, tol / 10.0)?;
        let first_s = fonct.first_parameter();
        let last_s = fonct.last_parameter();
        let c2 = fonct.intervals(Shape::C2)?;
        let c3 = fonct.intervals(Shape::C3)?;
        let cut_tool = PrefAndRec::new(&c2, &c3, 5.0)?;
        let mut ev = EvalCurv { fonct, start_end_sav: [first_s, last_s], calls: 0 };
        let approx = ApproxAFunction::with_cutting(
            0,
            0,
            1,
            &[],
            &[],
            &[tol],
            first_s,
            last_s,
            order,
            max_degree,
            max_segments,
            &mut ev,
            &cut_tool,
        )?;
        let done = approx.is_done();
        let has_result = approx.has_result();
        let curve3d = if has_result {
            Some(BSplineCurve::new(
                approx.poles(1),
                approx.knots().to_vec(),
                approx.multiplicities().to_vec(),
                approx.degree(),
                false,
            )?)
        } else {
            None
        };
        let max_error3d = approx.max_error(3, 1)?;
        Ok(CurvilinearParameter {
            done,
            has_result,
            curve3d,
            curve2d1: None,
            curve2d2: None,
            max_error3d,
            max_error2d1: 0.0,
            max_error2d2: 0.0,
            evaluator_calls: ev.calls,
        })
    }

    /// Approx_CurvilinearParameter(C2D, Surf, Tol, Order, MaxDegree, MaxSegments)
    pub fn from_curve_on_surface(
        c2d: &Curve2dAdaptor,
        surf: &SurfaceAdaptor,
        tol: f64,
        order: Shape,
        max_degree: i32,
        max_segments: i32,
    ) -> Result<Self> {
        let _ = Self::tolerance_computation(c2d, surf, 10, tol)?;
        // OCCT overwrites TolV, TolW with Tol right after ToleranceComputation.
        let one_d_tol = [tol, tol];
        let three_d_tol = [tol / 2.0];
        let fonct = CurvlinFunc::from_curve_on_surface(c2d, surf, tol / 20.0)?;
        let first_s = fonct.first_parameter();
        let last_s = fonct.last_parameter();
        let c2 = fonct.intervals(Shape::C2)?;
        let c3 = fonct.intervals(Shape::C3)?;
        let cut_tool = PrefAndRec::new(&c2, &c3, 5.0)?;
        let mut ev = EvalCurvOnSurf { fonct, start_end_sav: [first_s, last_s], calls: 0 };
        let approx = ApproxAFunction::with_cutting(
            2,
            0,
            1,
            &one_d_tol,
            &[],
            &three_d_tol,
            first_s,
            last_s,
            order,
            max_degree,
            max_segments,
            &mut ev,
            &cut_tool,
        )?;
        let done = approx.is_done();
        let has_result = approx.has_result();
        let (curve3d, curve2d1) = if has_result {
            let p3 = approx.poles(1);
            let px = approx.poles1d(1);
            let py = approx.poles1d(2);
            let p2: Vec<_> = px.iter().zip(py.iter()).map(|(&x, &y)| occt_gp::Pnt2d::new(x, y)).collect();
            let knots = approx.knots().to_vec();
            let mults = approx.multiplicities().to_vec();
            let deg = approx.degree();
            (
                Some(BSplineCurve::new(p3, knots.clone(), mults.clone(), deg, false)?),
                Some(BSplineCurve2d::new(p2, knots, mults, deg, false)?),
            )
        } else {
            (None, None)
        };
        let max_error2d1 = cmax(approx.max_error(1, 1)?, approx.max_error(1, 2)?);
        let max_error3d = approx.max_error(3, 1)?;
        Ok(CurvilinearParameter {
            done,
            has_result,
            curve3d,
            curve2d1,
            curve2d2: None,
            max_error3d,
            max_error2d1,
            max_error2d2: 0.0,
            evaluator_calls: ev.calls,
        })
    }

    /// Approx_CurvilinearParameter(C2D1, Surf1, C2D2, Surf2, Tol, Order, MaxDegree, MaxSegments)
    pub fn from_curve_on_two_surfaces(
        c2d1: &Curve2dAdaptor,
        surf1: &SurfaceAdaptor,
        c2d2: &Curve2dAdaptor,
        surf2: &SurfaceAdaptor,
        tol: f64,
        order: Shape,
        max_degree: i32,
        max_segments: i32,
    ) -> Result<Self> {
        let (tv1, tw1) = Self::tolerance_computation(c2d1, surf1, 10, tol)?;
        let (tv2, tw2) = Self::tolerance_computation(c2d2, surf2, 10, tol)?;
        let one_d_tol = [tv1, tw1, tv2, tw2];
        let three_d_tol = [tol / 2.0];
        let fonct = CurvlinFunc::from_curve_on_two_surfaces(c2d1, c2d2, surf1, surf2, tol / 20.0)?;
        let first_s = fonct.first_parameter();
        let last_s = fonct.last_parameter();
        let c2 = fonct.intervals(Shape::C2)?;
        let c3 = fonct.intervals(Shape::C3)?;
        let cut_tool = PrefAndRec::new(&c2, &c3, 5.0)?;
        let mut ev = EvalCurvOn2Surf { fonct, calls: 0 };
        let approx = ApproxAFunction::with_cutting(
            4,
            0,
            1,
            &one_d_tol,
            &[],
            &three_d_tol,
            first_s,
            last_s,
            order,
            max_degree,
            max_segments,
            &mut ev,
            &cut_tool,
        )?;
        let done = approx.is_done();
        let has_result = approx.has_result();
        let (curve3d, curve2d1, curve2d2) = if has_result {
            let p3 = approx.poles(1);
            let px1 = approx.poles1d(1);
            let py1 = approx.poles1d(2);
            let p21: Vec<_> = px1.iter().zip(py1.iter()).map(|(&x, &y)| occt_gp::Pnt2d::new(x, y)).collect();
            let px2 = approx.poles1d(3);
            let py2 = approx.poles1d(4);
            let p22: Vec<_> = px2.iter().zip(py2.iter()).map(|(&x, &y)| occt_gp::Pnt2d::new(x, y)).collect();
            let knots = approx.knots().to_vec();
            let mults = approx.multiplicities().to_vec();
            let deg = approx.degree();
            (
                Some(BSplineCurve::new(p3, knots.clone(), mults.clone(), deg, false)?),
                Some(BSplineCurve2d::new(p21, knots.clone(), mults.clone(), deg, false)?),
                Some(BSplineCurve2d::new(p22, knots, mults, deg, false)?),
            )
        } else {
            (None, None, None)
        };
        let max_error2d1 = cmax(approx.max_error(1, 1)?, approx.max_error(1, 2)?);
        let max_error2d2 = cmax(approx.max_error(1, 3)?, approx.max_error(1, 4)?);
        let max_error3d = approx.max_error(3, 1)?;
        Ok(CurvilinearParameter {
            done,
            has_result,
            curve3d,
            curve2d1,
            curve2d2,
            max_error3d,
            max_error2d1,
            max_error2d2,
            evaluator_calls: ev.calls,
        })
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn has_result(&self) -> bool {
        self.has_result
    }
    pub fn curve3d(&self) -> Option<&BSplineCurve> {
        self.curve3d.as_ref()
    }
    pub fn curve2d1(&self) -> Option<&BSplineCurve2d> {
        self.curve2d1.as_ref()
    }
    pub fn curve2d2(&self) -> Option<&BSplineCurve2d> {
        self.curve2d2.as_ref()
    }
    pub fn max_error3d(&self) -> f64 {
        self.max_error3d
    }
    pub fn max_error2d1(&self) -> f64 {
        self.max_error2d1
    }
    pub fn max_error2d2(&self) -> f64 {
        self.max_error2d2
    }
}
