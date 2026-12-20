//! Point/curve extrema on an Adaptor3d_Curve, as Approx_SameParameter uses them: Extrema_ExtPC (occt-extrema's
//! generic `ExtPC` through [`AdaptorTool`]) and Extrema_LocateExtPC.
//!
//! Port of Extrema_GLocateExtPC.hxx and Extrema_GenLocateExtPC.hxx as instantiated by Extrema_LocateExtPC.hxx.
//! Private to this crate: it belongs in occt-extrema (occt-check carries another private copy; see
//! docs/occt-approx2.md, follow-ups). Elementary curves go through Extrema_ExtPC and keep the solution nearest to
//! U0; free-form curves through math_FunctionRoot on Extrema_GFuncExtPC per C2 interval with OCCT's neighbour
//! search.

use crate::error::{Error, Result};
use occt_brepadaptor::CurveAdaptor;
use occt_extrema::curve_tool::CurveTool;
use occt_extrema::ext_pc::{ExtPC, FuncExtPC};
use occt_extrema::pon::POnCurv;
use occt_geom::{BSplineCurve, BezierCurve, CurveType, Shape as Cont};
use occt_gp::{precision, Circ, Elips, Hypr, Lin, Parab, Pnt, Vec3};
use occt_math::{Function, FunctionRoot};

fn ext_err(e: occt_brepadaptor::Error) -> occt_extrema::Error {
    match e {
        occt_brepadaptor::Error::Geom(g) => occt_extrema::Error::Geom(g),
        occt_brepadaptor::Error::Gp(g) => occt_extrema::Error::Gp(g),
        occt_brepadaptor::Error::NoSuchObject(m) => occt_extrema::Error::NoSuchObject(m),
        occt_brepadaptor::Error::NotImplemented(m) => occt_extrema::Error::NotImplemented(m),
        occt_brepadaptor::Error::Domain(m) => occt_extrema::Error::Domain(m),
        occt_brepadaptor::Error::OutOfRange(m) => occt_extrema::Error::OutOfRange(m),
        occt_brepadaptor::Error::Construction(m) => occt_extrema::Error::Construction(m),
        _ => occt_extrema::Error::NoSuchObject("Adaptor3d_Curve"),
    }
}

/// An Adaptor3d_Curve seen through Extrema_CurveTool (the B-spline / Bezier forms are taken once, up front).
pub struct AdaptorTool<'a> {
    c: &'a CurveAdaptor,
    bspline: Option<BSplineCurve>,
    bezier: Option<BezierCurve>,
}

impl<'a> AdaptorTool<'a> {
    pub fn new(c: &'a CurveAdaptor) -> Result<Self> {
        let bspline = if c.get_type() == CurveType::BSplineCurve { Some(c.bspline()?) } else { None };
        let bezier = if c.get_type() == CurveType::BezierCurve { Some(c.bezier()?) } else { None };
        Ok(AdaptorTool { c, bspline, bezier })
    }
}

type ER<T> = occt_extrema::Result<T>;

impl CurveTool for AdaptorTool<'_> {
    fn first_parameter(&self) -> f64 {
        self.c.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.c.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.c.get_type()
    }
    fn nb_intervals(&self, s: Cont) -> ER<i32> {
        self.c.nb_intervals(s).map_err(ext_err)
    }
    fn intervals(&self, s: Cont) -> ER<Vec<f64>> {
        self.c.intervals(s).map_err(ext_err)
    }
    fn is_periodic(&self) -> ER<bool> {
        self.c.is_periodic().map_err(ext_err)
    }
    fn period(&self) -> ER<f64> {
        self.c.period().map_err(ext_err)
    }
    fn resolution(&self, r3d: f64) -> f64 {
        self.c.resolution(r3d).unwrap_or(0.0)
    }
    fn value(&self, u: f64) -> ER<Pnt> {
        self.c.d0(u).map_err(ext_err)
    }
    fn d1(&self, u: f64) -> ER<(Pnt, Vec3)> {
        let r = self.c.d1(u).map_err(ext_err)?;
        Ok((r.p, r.d1))
    }
    fn d2(&self, u: f64) -> ER<(Pnt, Vec3, Vec3)> {
        let r = self.c.d2(u).map_err(ext_err)?;
        Ok((r.p, r.d1, r.d2))
    }
    fn dn(&self, u: f64, n: i32) -> ER<Vec3> {
        self.c.dn(u, n).map_err(ext_err)
    }
    fn line(&self) -> ER<Lin> {
        self.c.line().map_err(ext_err)
    }
    fn circle(&self) -> ER<Circ> {
        self.c.circle().map_err(ext_err)
    }
    fn ellipse(&self) -> ER<Elips> {
        self.c.ellipse().map_err(ext_err)
    }
    fn hyperbola(&self) -> ER<Hypr> {
        self.c.hyperbola().map_err(ext_err)
    }
    fn parabola(&self) -> ER<Parab> {
        self.c.parabola().map_err(ext_err)
    }
    fn bezier(&self) -> ER<&BezierCurve> {
        self.bezier.as_ref().ok_or(occt_extrema::Error::NoSuchObject("Adaptor3d_Curve::Bezier"))
    }
    fn bspline(&self) -> ER<&BSplineCurve> {
        self.bspline.as_ref().ok_or(occt_extrema::Error::NoSuchObject("Adaptor3d_Curve::BSpline"))
    }
}

/// Extrema_GenLocateExtPC: math_FunctionRoot on the extremum function from U0, kept when |F| < 1e-7.
struct GenLocate {
    done: bool,
    tol_u: f64,
    umin: f64,
    usup: f64,
    /// (SquareDistance(1), Point(1), IsMin(1)) of the function after the root search.
    sol: Option<(f64, POnCurv, bool)>,
}

impl GenLocate {
    fn new() -> Self {
        GenLocate { done: false, tol_u: 0., umin: 0., usup: 0., sol: None }
    }
    fn initialize(&mut self, umin: f64, usup: f64, tol_u: f64) {
        self.done = false;
        self.umin = umin;
        self.usup = usup;
        self.tol_u = tol_u;
    }
    fn perform(&mut self, tool: &AdaptorTool, p: &Pnt, u0: f64) -> Result<()> {
        // myF.Initialize(C) then SetPoint(P): a fresh function each time is the same state.
        let mut f = FuncExtPC::new(*p, tool)?;
        f.set_point(*p);
        let s = FunctionRoot::new_bounded(&mut f, u0, self.tol_u, self.umin, self.usup, 100);
        if let Some(e) = f.take_error() {
            return Err(e.into());
        }
        self.done = s.is_done();
        self.sol = None;
        if self.done {
            if f.nb_ext() < 1 {
                // OCCT would read past an empty sequence here.
                return Err(Error::Failure("Extrema_GenLocateExtPC: no solution recorded"));
            }
            let pp = f.point(1);
            let sq = f.square_distance(1);
            let is_min = f.is_min(1);
            let mut ff = 0.;
            let ok = f.value(pp.parameter(), &mut ff);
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
            self.sol = Some((sq, pp, is_min));
        }
        Ok(())
    }
}

/// Extrema_LocateExtPC
pub struct LocateExtPC<'a> {
    tool: AdaptorTool<'a>,
    typ: CurveType,
    umin: f64,
    usup: f64,
    tol: f64,
    done: bool,
    dist2: f64,
    is_min: bool,
    pp: POnCurv,
    loc: GenLocate,
    tolu: f64,
}

impl<'a> LocateExtPC<'a> {
    /// Initialize(C, Umin, Usup, TolF)
    pub fn new(c: &'a CurveAdaptor, umin: f64, usup: f64, tol_f: f64) -> Result<Self> {
        let tool = AdaptorTool::new(c)?;
        let typ = c.get_type();
        let tolu = tool.resolution(precision::confusion());
        let mut loc = GenLocate::new();
        if matches!(typ, CurveType::BSplineCurve | CurveType::BezierCurve | CurveType::OffsetCurve | CurveType::OtherCurve) {
            loc.initialize(umin, usup, tolu);
        }
        Ok(LocateExtPC {
            tool,
            typ,
            umin,
            usup,
            tol: tol_f,
            done: false,
            dist2: 0.,
            is_min: false,
            pp: POnCurv::default(),
            loc,
            tolu,
        })
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    /// SquareDistance() (StdFail_NotDone when not done).
    pub fn square_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("Extrema_LocateExtPC"));
        }
        Ok(self.dist2)
    }
    pub fn is_min(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("Extrema_LocateExtPC"));
        }
        Ok(self.is_min)
    }
    pub fn point(&self) -> Result<POnCurv> {
        if !self.done {
            return Err(Error::NotDone("Extrema_LocateExtPC"));
        }
        Ok(self.pp)
    }

    /// Perform(P, U0)
    pub fn perform(&mut self, p: &Pnt, u0: f64) -> Result<()> {
        match self.typ {
            CurveType::OtherCurve | CurveType::OffsetCurve | CurveType::BSplineCurve => self.perform_free(p, u0),
            CurveType::BezierCurve => {
                self.loc.perform(&self.tool, p, u0)?;
                self.done = self.loc.done;
                if let (true, Some((sq, pp, m))) = (self.done, self.loc.sol) {
                    self.dist2 = sq;
                    self.pp = pp;
                    self.is_min = m;
                }
                Ok(())
            }
            _ => {
                let mut ext = ExtPC::initialized(&self.tool, self.umin, self.usup, self.tolu)?;
                ext.perform(p)?;
                let mut numberext = 0;
                let mut val_u2 = precision::REAL_LAST;
                if ext.is_done() {
                    for i in 1..=ext.nb_ext()? {
                        let par = ext.point(i)?.parameter();
                        let val_u = (par - u0).abs();
                        if val_u <= val_u2 {
                            val_u2 = val_u;
                            numberext = i;
                            self.done = true;
                        }
                    }
                }
                if numberext == 0 {
                    self.done = false;
                } else {
                    self.dist2 = ext.square_distance(numberext)?;
                    self.is_min = ext.is_min(numberext)?;
                    self.pp = ext.point(numberext)?;
                }
                Ok(())
            }
        }
    }

    fn take_loc(&mut self) {
        let (sq, pp, is_min) = self.loc.sol.expect("done");
        self.pp = pp;
        self.is_min = is_min;
        self.dist2 = sq;
    }

    fn perform_free(&mut self, p: &Pnt, u0: f64) -> Result<()> {
        let n = self.tool.nb_intervals(Cont::C2)?;
        let the_inter = self.tool.intervals(Cont::C2)?; // theInter(i) = the_inter[i - 1]
        let ti = |i: i32| the_inter[(i - 1) as usize];
        let mut local_u0 = u0;
        if local_u0 < self.umin {
            local_u0 = self.umin;
        } else if local_u0 > self.usup {
            local_u0 = self.usup;
        }
        let (mut myintuinf, mut myintusup) = (0., 0.);
        let mut found = false;
        let mut inter = 1;
        while !found && inter <= n {
            myintuinf = ti(inter).max(self.umin);
            myintusup = ti(inter + 1).min(self.usup);
            if local_u0 >= myintuinf && local_u0 < myintusup {
                found = true;
            }
            inter += 1;
        }
        if found {
            inter -= 1;
        }
        self.loc.initialize(myintuinf, myintusup, self.tol);
        self.loc.perform(&self.tool, p, local_u0)?;
        self.done = self.loc.done;
        if self.done {
            self.take_loc();
            return Ok(());
        }
        let mut k = 1;
        let mut i1 = inter;
        let mut i2 = inter;
        let dot = |pp: &Pnt, v: &Vec3| Vec3::from_points(p, pp).dot(v);
        let (p1, v1) = self.tool.d1(myintuinf)?;
        let mut s2inf = dot(&p1, &v1);
        let (p1, v1) = self.tool.d1(myintusup)?;
        let mut s1sup = dot(&p1, &v1);
        while !self.done && i2 > 0 && i1 <= n {
            i1 = inter + k;
            i2 = inter - k;
            if i1 <= n {
                myintuinf = ti(i1).max(self.umin);
                myintusup = ti(i1 + 1).min(self.usup);
                if myintuinf < myintusup {
                    let (p1, v1) = self.tool.d1(myintuinf)?;
                    let s2sup = dot(&p1, &v1);
                    if precision::is_infinite(s2sup) || precision::is_infinite(s1sup) {
                        break;
                    }
                    if s1sup * s2sup <= precision::REAL_EPSILON {
                        self.done = true;
                        self.pp = POnCurv::new(myintuinf, p1);
                        self.is_min = s1sup <= 0.0;
                        self.dist2 = p.square_distance(&p1);
                        break;
                    }
                    let (p1, v1) = self.tool.d1(myintusup)?;
                    s1sup = dot(&p1, &v1);
                    self.loc.initialize(myintuinf, myintusup, self.tol);
                    self.loc.perform(&self.tool, p, (myintuinf + myintusup) * 0.5)?;
                    self.done = self.loc.done;
                    if self.done {
                        self.take_loc();
                        break;
                    }
                }
            }
            if i2 > 0 {
                myintuinf = ti(i2).max(self.umin);
                myintusup = ti(i2 + 1).min(self.usup);
                if myintuinf < myintusup {
                    let (p1, v1) = self.tool.d1(myintusup)?;
                    let s1inf = dot(&p1, &v1);
                    if precision::is_infinite(s2inf) || precision::is_infinite(s1inf) {
                        break;
                    }
                    if s1inf * s2inf <= precision::REAL_EPSILON {
                        self.done = true;
                        self.pp = POnCurv::new(myintusup, p1);
                        self.is_min = s1inf <= 0.0;
                        self.dist2 = p.square_distance(&p1);
                        break;
                    }
                    let (p1, v1) = self.tool.d1(myintuinf)?;
                    s2inf = dot(&p1, &v1);
                    self.loc.initialize(myintuinf, myintusup, self.tol);
                    self.loc.perform(&self.tool, p, (myintuinf + myintusup) * 0.5)?;
                    self.done = self.loc.done;
                    if self.done {
                        self.take_loc();
                        break;
                    }
                }
            }
            k += 1;
        }
        Ok(())
    }
}

/// Extrema_ExtPC(P, C, Uinf, Usup, TolF) on an adaptor: (IsDone, [(parameter, point, square distance)]).
pub fn ext_pc(p: &Pnt, c: &CurveAdaptor, uinf: f64, usup: f64, tol_f: f64) -> Result<(bool, Vec<(f64, Pnt, f64)>)> {
    let tool = AdaptorTool::new(c)?;
    let ext = ExtPC::with_range(p, &tool, uinf, usup, tol_f)?;
    if !ext.is_done() {
        return Ok((false, Vec::new()));
    }
    let n = ext.nb_ext()?;
    let mut v = Vec::with_capacity(n as usize);
    for i in 1..=n {
        let pt = ext.point(i)?;
        v.push((pt.parameter(), pt.value(), ext.square_distance(i)?));
    }
    Ok((true, v))
}
