//! Extrema_LocateExtPC and Extrema_LocateExtPC2d: the extremum of the distance from a point to a curve nearest to
//! a starting parameter. Port of Extrema_GLocateExtPC.hxx and Extrema_GenLocateExtPC.hxx as instantiated by
//! Extrema_LocateExtPC.hxx (3D: occt-extrema's ExtPC / FuncExtPC) and Extrema_LocateExtPC2d.hxx (2D: this crate's
//! ExtPC2d / FuncExtPC2d). One template body, generated twice by a macro.
//!
//! Elementary curves go through Extrema_ExtPC (initialised with TolF = the curve's resolution of
//! Precision::Confusion) and keep the solution nearest to U0 (the last one on ties); Bezier curves through
//! math_FunctionRoot on Extrema_GFuncExtPC over the whole range; B-spline / offset / other curves through
//! math_FunctionRoot on the C2 interval holding U0, then OCCT's outward search over the neighbouring intervals.
//!
//! OCCT's GLocateExtPC constructors leave `myDone` uninitialised, but every Perform branch assigns it.

use crate::ext_pc2d::{ExtPC2d, FuncExtPC2d};
use crate::extrema2d::POnCurv2d;
use occt_extrema::ext_pc::{ExtPC, FuncExtPC};
use occt_extrema::pon::POnCurv;

macro_rules! locate_ext_pc {
    ($modname:ident, $Tool:path, $Pnt:ty, $Vec:ty, $POn:ident, $ExtPC:ident, $Func:ident, $name:literal) => {
        pub mod $modname {
            #[allow(unused_imports)]
            use super::*;
            use crate::{Error, Result};
            use occt_geom::{CurveType, Shape};
            use occt_gp::precision;
            use occt_math::{Function, FunctionRoot};
            #[allow(unused_imports)]
            use $Tool as Tool;

            type Pnt = $Pnt;
            type V = $Vec;
            type POn = $POn;

            /// Extrema_GenLocateExtPC: math_FunctionRoot on Extrema_GFuncExtPC from U0, kept when |F| < 1e-7.
            pub struct GenLocateExtPC<'a, C: Tool + ?Sized> {
                done: bool,
                tol_u: f64,
                umin: f64,
                usup: f64,
                f: Option<$Func<'a, C>>,
            }

            impl<'a, C: Tool + ?Sized> Default for GenLocateExtPC<'a, C> {
                fn default() -> Self {
                    GenLocateExtPC { done: false, tol_u: 0.0, umin: 0.0, usup: 0.0, f: None }
                }
            }

            impl<'a, C: Tool + ?Sized> GenLocateExtPC<'a, C> {
                /// Extrema_GenLocateExtPC(P, C, U0, Umin, Usup, TolU)
                pub fn new(p: &Pnt, c: &'a C, u0: f64, umin: f64, usup: f64, tol_u: f64) -> Result<Self> {
                    let mut r = Self::default();
                    r.initialize(c, umin, usup, tol_u)?;
                    r.perform(p, u0)?;
                    Ok(r)
                }
                /// Initialize(C, Umin, Usup, TolU): myF.Initialize(C) (SearchOfTolerance on a free-form curve).
                pub fn initialize(&mut self, c: &'a C, umin: f64, usup: f64, tol_u: f64) -> Result<()> {
                    self.done = false;
                    match self.f.as_mut() {
                        Some(f) => f.initialize(c)?,
                        None => self.f = Some($Func::new(Pnt::default(), c)?),
                    }
                    self.umin = umin;
                    self.usup = usup;
                    self.tol_u = tol_u;
                    Ok(())
                }
                /// Perform(P, U0)
                pub fn perform(&mut self, p: &Pnt, u0: f64) -> Result<()> {
                    let f = self.f.as_mut().ok_or(Error::NotDone("Extrema_GenLocateExtPC: not initialised"))?;
                    f.set_point(*p);
                    let s = FunctionRoot::new_bounded(f, u0, self.tol_u, self.umin, self.usup, 100);
                    if let Some(e) = f.take_error() {
                        return Err(e.into());
                    }
                    self.done = s.is_done();
                    if self.done {
                        if f.nb_ext() < 1 {
                            return Err(Error::OutOfRange("Extrema_GenLocateExtPC::Point"));
                        }
                        let uu = f.point(1).parameter();
                        let mut ff = 0.0;
                        let ok = f.value(uu, &mut ff);
                        if let Some(e) = f.take_error() {
                            return Err(e.into());
                        }
                        if ok {
                            if ff.abs() >= 1.0e-07 {
                                self.done = false;
                            }
                        } else {
                            self.done = false;
                        }
                    }
                    Ok(())
                }
                pub fn is_done(&self) -> bool {
                    self.done
                }
                pub fn square_distance(&self) -> Result<f64> {
                    if !self.done {
                        return Err(Error::NotDone("Extrema_GenLocateExtPC::SquareDistance"));
                    }
                    Ok(self.f.as_ref().expect("done").square_distance(1))
                }
                pub fn is_min(&self) -> Result<bool> {
                    if !self.done {
                        return Err(Error::NotDone("Extrema_GenLocateExtPC::IsMin"));
                    }
                    Ok(self.f.as_ref().expect("done").is_min(1))
                }
                pub fn point(&self) -> Result<POn> {
                    if !self.done {
                        return Err(Error::NotDone("Extrema_GenLocateExtPC::Point"));
                    }
                    Ok(self.f.as_ref().expect("done").point(1))
                }
            }

            /// Extrema_GLocateExtPC
            pub struct LocateExtPC<'a, C: Tool + ?Sized> {
                c: &'a C,
                typ: CurveType,
                umin: f64,
                usup: f64,
                tol: f64,
                done: bool,
                dist2: f64,
                is_min: bool,
                pp: POn,
                loc: GenLocateExtPC<'a, C>,
                ext: Option<$ExtPC<'a, C>>,
                numberext: i32,
            }

            impl<'a, C: Tool + ?Sized> LocateExtPC<'a, C> {
                /// Initialize(C, Umin, Usup, TolF)
                pub fn initialize(c: &'a C, umin: f64, usup: f64, tol_f: f64) -> Result<Self> {
                    let typ = c.get_type();
                    let tolu = c.resolution(precision::confusion());
                    let mut loc = GenLocateExtPC::default();
                    let mut ext = None;
                    if matches!(
                        typ,
                        CurveType::BSplineCurve | CurveType::BezierCurve | CurveType::OffsetCurve | CurveType::OtherCurve
                    ) {
                        loc.initialize(c, umin, usup, tolu)?;
                    } else {
                        ext = Some($ExtPC::initialized(c, umin, usup, tolu)?);
                    }
                    Ok(LocateExtPC {
                        c,
                        typ,
                        umin,
                        usup,
                        tol: tol_f,
                        done: false,
                        dist2: 0.0,
                        is_min: false,
                        pp: POn::default(),
                        loc,
                        ext,
                        numberext: 0,
                    })
                }
                /// The constructor (P, C, U0, Umin, Usup, TolF)
                pub fn with_range(p: &Pnt, c: &'a C, u0: f64, umin: f64, usup: f64, tol_f: f64) -> Result<Self> {
                    let mut r = Self::initialize(c, umin, usup, tol_f)?;
                    r.perform(p, u0)?;
                    Ok(r)
                }
                /// The constructor (P, C, U0, TolF)
                pub fn new(p: &Pnt, c: &'a C, u0: f64, tol_f: f64) -> Result<Self> {
                    Self::with_range(p, c, u0, c.first_parameter(), c.last_parameter(), tol_f)
                }

                fn take_loc(&mut self) -> Result<()> {
                    self.pp = self.loc.point()?;
                    self.is_min = self.loc.is_min()?;
                    self.dist2 = self.loc.square_distance()?;
                    Ok(())
                }

                /// Perform(P, U0)
                pub fn perform(&mut self, p: &Pnt, u0: f64) -> Result<()> {
                    match self.typ {
                        CurveType::OtherCurve | CurveType::OffsetCurve | CurveType::BSplineCurve => {
                            self.perform_free(p, u0)
                        }
                        CurveType::BezierCurve => {
                            self.loc.perform(p, u0)?;
                            self.done = self.loc.is_done();
                            Ok(())
                        }
                        _ => {
                            let ext = self.ext.as_mut().expect("elementary");
                            ext.perform(p)?;
                            self.numberext = 0;
                            let mut val_u2 = f64::MAX;
                            if ext.is_done() {
                                for i in 1..=ext.nb_ext()? {
                                    let par = ext.point(i)?.parameter();
                                    let val_u = (par - u0).abs();
                                    if val_u <= val_u2 {
                                        val_u2 = val_u;
                                        self.numberext = i;
                                        self.done = true;
                                    }
                                }
                            }
                            if self.numberext == 0 {
                                self.done = false;
                            }
                            Ok(())
                        }
                    }
                }

                fn perform_free(&mut self, p: &Pnt, u0: f64) -> Result<()> {
                    let c = self.c;
                    let n = c.nb_intervals(Shape::C2)?;
                    let inter = c.intervals(Shape::C2)?;
                    let ti = |i: i32| inter[(i - 1) as usize];
                    let mut local_u0 = u0;
                    if local_u0 < self.umin {
                        local_u0 = self.umin;
                    } else if local_u0 > self.usup {
                        local_u0 = self.usup;
                    }
                    let (mut uinf, mut usup) = (0.0, 0.0);
                    let mut found = false;
                    let mut it = 1;
                    while !found && it <= n {
                        uinf = super::max_std(ti(it), self.umin);
                        usup = super::min_std(ti(it + 1), self.usup);
                        if local_u0 >= uinf && local_u0 < usup {
                            found = true;
                        }
                        it += 1;
                    }
                    if found {
                        it -= 1;
                    }
                    self.loc.initialize(c, uinf, usup, self.tol)?;
                    self.loc.perform(p, local_u0)?;
                    self.done = self.loc.is_done();
                    if self.done {
                        return self.take_loc();
                    }
                    let mut k = 1;
                    let (mut i1, mut i2) = (it, it);
                    let dot = |q: &Pnt, v: &V| V::from_points(p, q).dot(v);
                    let (p1, v1) = c.d1(uinf)?;
                    let mut s2inf = dot(&p1, &v1);
                    let (p1, v1) = c.d1(usup)?;
                    let mut s1sup = dot(&p1, &v1);
                    while !self.done && i2 > 0 && i1 <= n {
                        i1 = it + k;
                        i2 = it - k;
                        if i1 <= n {
                            uinf = super::max_std(ti(i1), self.umin);
                            usup = super::min_std(ti(i1 + 1), self.usup);
                            if uinf < usup {
                                let (p1, v1) = c.d1(uinf)?;
                                let s2sup = dot(&p1, &v1);
                                if precision::is_infinite(s2sup) || precision::is_infinite(s1sup) {
                                    break;
                                }
                                if s1sup * s2sup <= f64::EPSILON {
                                    self.done = true;
                                    self.pp = POn::new(uinf, p1);
                                    self.is_min = s1sup <= 0.0;
                                    self.dist2 = p.square_distance(&p1);
                                    break;
                                }
                                let (p1, v1) = c.d1(usup)?;
                                s1sup = dot(&p1, &v1);
                                self.loc.initialize(c, uinf, usup, self.tol)?;
                                self.loc.perform(p, (uinf + usup) * 0.5)?;
                                self.done = self.loc.is_done();
                                if self.done {
                                    self.take_loc()?;
                                    break;
                                }
                            }
                        }
                        if i2 > 0 {
                            uinf = super::max_std(ti(i2), self.umin);
                            usup = super::min_std(ti(i2 + 1), self.usup);
                            if uinf < usup {
                                let (p1, v1) = c.d1(usup)?;
                                let s1inf = dot(&p1, &v1);
                                if precision::is_infinite(s2inf) || precision::is_infinite(s1inf) {
                                    break;
                                }
                                if s1inf * s2inf <= f64::EPSILON {
                                    self.done = true;
                                    self.pp = POn::new(usup, p1);
                                    self.is_min = s1inf <= 0.0;
                                    self.dist2 = p.square_distance(&p1);
                                    break;
                                }
                                let (p1, v1) = c.d1(uinf)?;
                                s2inf = dot(&p1, &v1);
                                self.loc.initialize(c, uinf, usup, self.tol)?;
                                self.loc.perform(p, (uinf + usup) * 0.5)?;
                                self.done = self.loc.is_done();
                                if self.done {
                                    self.take_loc()?;
                                    break;
                                }
                            }
                        }
                        k += 1;
                    }
                    Ok(())
                }

                pub fn is_done(&self) -> bool {
                    self.done
                }
                fn not_done(&self) -> Result<()> {
                    if self.done {
                        Ok(())
                    } else {
                        Err(Error::NotDone($name))
                    }
                }
                pub fn square_distance(&self) -> Result<f64> {
                    self.not_done()?;
                    Ok(match self.typ {
                        CurveType::BezierCurve => self.loc.square_distance()?,
                        CurveType::BSplineCurve | CurveType::OffsetCurve | CurveType::OtherCurve => self.dist2,
                        _ => {
                            if self.numberext != 0 {
                                self.ext.as_ref().expect("elementary").square_distance(self.numberext)?
                            } else {
                                0.0
                            }
                        }
                    })
                }
                pub fn is_min(&self) -> Result<bool> {
                    self.not_done()?;
                    Ok(match self.typ {
                        CurveType::BezierCurve => self.loc.is_min()?,
                        CurveType::BSplineCurve | CurveType::OffsetCurve | CurveType::OtherCurve => self.is_min,
                        _ => self.numberext != 0 && self.ext.as_ref().expect("elementary").is_min(self.numberext)?,
                    })
                }
                pub fn point(&self) -> Result<POn> {
                    self.not_done()?;
                    Ok(match self.typ {
                        CurveType::BezierCurve => self.loc.point()?,
                        CurveType::BSplineCurve | CurveType::OffsetCurve | CurveType::OtherCurve => self.pp,
                        _ => self.ext.as_ref().expect("elementary").point(self.numberext)?,
                    })
                }
            }
        }
    };
}

/// std::max / std::min
#[inline]
fn max_std(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}
#[inline]
fn min_std(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

locate_ext_pc!(d3, occt_extrema::curve_tool::CurveTool, occt_gp::Pnt, occt_gp::Vec3, POnCurv, ExtPC, FuncExtPC, "Extrema_LocateExtPC");
locate_ext_pc!(
    d2,
    crate::extrema2d::Curve2dTool,
    occt_gp::Pnt2d,
    occt_gp::Vec2d,
    POnCurv2d,
    ExtPC2d,
    FuncExtPC2d,
    "Extrema_LocateExtPC2d"
);

pub use d2::{GenLocateExtPC as GenLocateExtPC2d, LocateExtPC as LocateExtPC2d};
pub use d3::{GenLocateExtPC, LocateExtPC};
