//! Extrema_ExtCS (Extrema_ExtCS.cxx): curve/surface extrema, dispatching to Extrema_ExtElCS for the analytic
//! pairs and to Extrema_GenExtCS otherwise; GeomAPI_ExtremaCurveSurface on top. The bounding box of the line
//! branch (BndLib_AddSurface::Add = GeomBndLib_Surface::Add) is computed here for elementary and B-spline
//! surfaces (the poles path); other surfaces return `Error::NotImplemented`.

use occt_brepadaptor::SurfaceAdaptor;
use occt_extrema::{POnCurv, POnSurf};
use occt_geom::{CurveType, GeomAdaptorCurve, GeomAdaptorSurface, HCurve, HSurface, SurfaceType};
use occt_gp::{elclib, elslib, precision, Pnt};

use crate::curve::Curve3;
use crate::ext_elcs::ExtElCS;
use crate::ext_ps::ExtPS;
use crate::gen_ext_cs::GenExtCS;
use crate::gen_ext_ps::{ExtAlgo, ExtFlag};
use crate::{Error, Result};

pub(crate) use crate::bnd_surface::surface_box;

/// Extrema_ExtCS
pub struct ExtCS<'a> {
    s: &'a SurfaceAdaptor,
    done: bool,
    is_par: bool,
    uinf: f64,
    usup: f64,
    vinf: f64,
    vsup: f64,
    tol_c: f64,
    tol_s: f64,
    ucinf: f64,
    ucsup: f64,
    stype: SurfaceType,
    sq: Vec<f64>,
    pc: Vec<POnCurv>,
    ps: Vec<POnSurf>,
}

impl<'a> ExtCS<'a> {
    /// Extrema_ExtCS(C, S, TolC, TolS): the whole ranges.
    pub fn new<C: Curve3 + ?Sized>(c: &C, s: &'a SurfaceAdaptor, tol_c: f64, tol_s: f64) -> Result<Self> {
        let mut e = Self::initialize(s, s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter(), tol_c, tol_s)?;
        e.perform(c, c.first_parameter(), c.last_parameter())?;
        Ok(e)
    }

    /// Extrema_ExtCS(C, S, UCinf, UCsup, Uinf, Usup, Vinf, Vsup, TolC, TolS)
    pub fn with_ranges<C: Curve3 + ?Sized>(
        c: &C,
        s: &'a SurfaceAdaptor,
        ucinf: f64,
        ucsup: f64,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
        tol_c: f64,
        tol_s: f64,
    ) -> Result<Self> {
        let mut e = Self::initialize(s, uinf, usup, vinf, vsup, tol_c, tol_s)?;
        e.perform(c, ucinf, ucsup)?;
        Ok(e)
    }

    /// Initialize(S, Uinf, Usup, Vinf, Vsup, TolC, TolS)
    pub fn initialize(s: &'a SurfaceAdaptor, uinf: f64, usup: f64, vinf: f64, vsup: f64, tol_c: f64, tol_s: f64) -> Result<Self> {
        Ok(ExtCS {
            s,
            done: false,
            is_par: false,
            uinf,
            usup,
            vinf,
            vsup,
            tol_c,
            tol_s,
            ucinf: 0.0,
            ucsup: 0.0,
            stype: s.get_type()?,
            sq: vec![],
            pc: vec![],
            ps: vec![],
        })
    }

    /// Perform(C, Uinf, Usup)
    pub fn perform<C: Curve3 + ?Sized>(&mut self, c: &C, uinf: f64, usup: f64) -> Result<()> {
        self.ucinf = uinf;
        self.ucsup = usup;
        self.ps.clear();
        self.pc.clear();
        self.sq.clear();
        let mut nbt = 12;
        let (mut nbu, mut nbv) = (10, 10);
        let ctype = c.get_type();
        self.done = false;
        let s = self.s;
        let ext_el: Option<ExtElCS> = match ctype {
            CurveType::Line => {
                let l = c.line()?;
                let mut el = None;
                let generic = match self.stype {
                    SurfaceType::Sphere => {
                        el = Some(ExtElCS::lin_sphere(&l, &s.sphere()?)?);
                        false
                    }
                    SurfaceType::Cylinder => {
                        el = Some(ExtElCS::lin_cylinder(&l, &s.cylinder()?)?);
                        false
                    }
                    SurfaceType::Plane => {
                        let e = ExtElCS::lin_pln(&l, &s.plane()?);
                        let par = e.is_parallel()?;
                        el = Some(e);
                        !par
                    }
                    _ => true,
                };
                if generic {
                    return self.line_generic(c, &l, nbt, &mut nbu, &mut nbv);
                }
                el
            }
            CurveType::Circle if self.stype == SurfaceType::Cylinder => Some(ExtElCS::circ_cylinder(&c.circle()?, &s.cylinder()?)?),
            CurveType::Circle if self.stype == SurfaceType::Plane => Some(ExtElCS::circ_pln(&c.circle()?, &s.plane()?)?),
            CurveType::Circle if self.stype == SurfaceType::Sphere => Some(ExtElCS::circ_sphere(&c.circle()?, &s.sphere()?)?),
            CurveType::Hyperbola if self.stype == SurfaceType::Plane => Some(ExtElCS::hypr_pln(&c.hyperbola()?, &s.plane()?)),
            _ => None,
        };
        if let Some(el) = ext_el {
            if el.is_done() {
                self.done = true;
                self.is_par = el.is_parallel()?;
                if self.is_par {
                    self.sq.push(el.square_distance(1)?);
                } else {
                    let nb = el.nb_ext()?;
                    for i in 1..=nb {
                        let (pc, ps) = el.points(i)?;
                        let (u, v) = ps.parameter();
                        self.add_solution(c, pc.parameter(), u, v, pc.value(), ps.value(), el.square_distance(i)?)?;
                    }
                    if self.sq.is_empty() && nb > 0 {
                        self.add_end_points(c)?;
                    }
                }
            }
            return Ok(());
        }

        let mut ext = GenExtCS::initialize(s, nbu, nbv, self.tol_s)?;
        if ctype == CurveType::Hyperbola {
            let tmin = (-20.0f64).max(c.first_parameter());
            let tmax = 20.0f64.min(c.last_parameter());
            ext.perform_range(c, nbt, tmin, tmax, self.tol_c)?;
        } else {
            if (ctype == CurveType::Circle && nbt < 13) || (ctype == CurveType::BSplineCurve && nbt < 13) {
                nbt = 13;
            }
            ext.perform(c, nbt, self.tol_c)?;
        }
        self.done = ext.is_done();
        if !self.done {
            return Ok(());
        }
        for i in 1..=ext.nb_ext()? {
            let pc = ext.point_on_curve(i)?;
            let ps = ext.point_on_surface(i)?;
            let (u, v) = ps.parameter();
            self.add_solution(c, pc.parameter(), u, v, pc.value(), ps.value(), ext.square_distance(i)?)?;
        }
        let sol_number = self.sq.len();
        let nbi = c.nb_intervals(occt_geom::Shape::C1)?;
        if nbi > 1 {
            let sharp = c.intervals(occt_geom::Shape::C1)?;
            let mut proj = ExtPS::empty(s);
            proj.initialize(s, s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter(), self.tol_s, self.tol_s)?;
            // SharpPoints(2 .. Upper - 1): the interior C1 breaks.
            for i in 2..(nbi + 1) as usize {
                let t = sharp[i - 1];
                let p = c.value(t)?;
                proj.perform(&p)?;
                if !proj.is_done() {
                    continue;
                }
                let nbp = proj.nb_ext()?;
                let mut jmin = 0;
                let mut min = f64::MAX;
                for j in 1..=nbp {
                    let d = proj.square_distance(j)?;
                    if d < min {
                        min = d;
                        jmin = j;
                    }
                }
                if jmin != 0 {
                    let q = proj.point(jmin)?;
                    let (u, v) = q.parameter();
                    self.add_solution(c, t, u, v, p, q.value(), min)?;
                }
            }
        }
        let n = self.sq.len();
        if n > sol_number + 2 {
            let (mut imin, mut imax) = (sol_number, n - 1);
            for i in sol_number..n {
                if self.sq[i] < self.sq[imin] {
                    imin = i;
                }
                if self.sq[i] > self.sq[imax] {
                    imax = i;
                }
            }
            let (dmin, dmax) = (self.sq[imin], self.sq[imax]);
            let (cmin, cmax) = (self.pc[imin], self.pc[imax]);
            let (smin, smax) = (self.ps[imin], self.ps[imax]);
            self.sq.truncate(sol_number);
            self.pc.truncate(sol_number);
            self.ps.truncate(sol_number);
            self.sq.extend([dmin, dmax]);
            self.pc.extend([cmin, cmax]);
            self.ps.extend([smin, smax]);
        }
        Ok(())
    }

    /// The line branch for torus, cone, free-form and other surfaces (and a non-parallel plane).
    fn line_generic<C: Curve3 + ?Sized>(&mut self, c: &C, l: &occt_gp::Lin, nbt: i32, nbu: &mut i32, nbv: &mut i32) -> Result<()> {
        let s = self.s;
        let (mut cfirst, mut clast) = (self.ucinf, self.ucsup);
        let (uf, ul, vf, vl) = (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter());
        if !(precision::is_infinite(uf) || precision::is_infinite(ul) || precision::is_infinite(vf) || precision::is_infinite(vl)) {
            let (mut tmin, mut tmax) = (precision::infinite(), -precision::infinite());
            let b = surface_box(s, uf, ul, vf, vl, precision::confusion())?;
            let (xmin, ymin, zmin, xmax, ymax, zmax) = b.get().map_err(|_| Error::Construction("Bnd_Box::Get: void box"))?;
            let pts = [
                Pnt::new(xmin, ymin, zmin),
                Pnt::new(xmax, ymin, zmin),
                Pnt::new(xmin, ymax, zmin),
                Pnt::new(xmax, ymax, zmin),
                Pnt::new(xmin, ymin, zmax),
                Pnt::new(xmax, ymin, zmax),
                Pnt::new(xmin, ymax, zmax),
                Pnt::new(xmax, ymax, zmax),
            ];
            for p in &pts {
                let t = elclib::parameter_lin(l, p);
                tmin = if tmin < t { tmin } else { t };
                tmax = if t < tmax { tmax } else { t };
            }
            cfirst = if cfirst < tmin { tmin } else { cfirst };
            clast = if tmax < clast { tmax } else { clast };
        }
        if s.is_u_periodic()? {
            *nbu = 13;
        }
        if s.is_v_periodic()? {
            *nbv = 13;
        }
        if clast - cfirst <= precision::confusion() {
            let cpar = (cfirst + clast) / 2.0;
            let pm = c.value(cpar)?;
            let e = ExtPS::with_bounds(&pm, s, uf, ul, vf, vl, self.tol_s, self.tol_s, ExtFlag::Min, ExtAlgo::Grad)?;
            self.done = e.is_done();
            if self.done {
                for i in 1..=e.nb_ext()? {
                    let q = e.point(i)?;
                    let (u, v) = q.parameter();
                    // OCCT passes PC.Value() of a default Extrema_POnCurv: the origin.
                    self.add_solution(c, cpar, u, v, POnCurv::default().value(), q.value(), e.square_distance(i)?)?;
                }
            }
            return Ok(());
        }
        let mut ext = GenExtCS::initialize_range(s, *nbu, *nbv, uf, ul, vf, vl, self.tol_s)?;
        ext.perform_range(c, nbt, cfirst, clast, self.tol_c)?;
        self.done = ext.is_done();
        if self.done {
            for i in 1..=ext.nb_ext()? {
                let pc = ext.point_on_curve(i)?;
                let ps = ext.point_on_surface(i)?;
                let (u, v) = ps.parameter();
                self.add_solution(c, pc.parameter(), u, v, pc.value(), ps.value(), ext.square_distance(i)?)?;
            }
        }
        Ok(())
    }

    /// The end points of the curve projected on the quadric, when the analytic result was all filtered out.
    fn add_end_points<C: Curve3 + ?Sized>(&mut self, c: &C) -> Result<()> {
        let s = self.s;
        let t = [self.ucinf, self.ucsup];
        let mut pon_c = [Pnt::default(); 2];
        let mut pon_s = [Pnt::default(); 2];
        let mut uu = [0.0; 2];
        let mut vv = [0.0; 2];
        let mut dist = [-1.0, -1.0];
        for i in 0..2 {
            if precision::is_infinite(t[i]) {
                continue;
            }
            pon_c[i] = c.value(t[i])?;
            let (u, v, p) = match self.stype {
                SurfaceType::Plane => {
                    let q = s.plane()?;
                    let (u, v) = elslib::parameters_pln(&q, &pon_c[i]);
                    (u, v, elslib::value_pln(u, v, &q))
                }
                SurfaceType::Sphere => {
                    let q = s.sphere()?;
                    let (u, v) = elslib::parameters_sphere(&q, &pon_c[i]);
                    (u, v, elslib::value_sphere(u, v, &q))
                }
                SurfaceType::Cylinder => {
                    let q = s.cylinder()?;
                    let (u, v) = elslib::parameters_cylinder(&q, &pon_c[i]);
                    (u, v, elslib::value_cylinder(u, v, &q))
                }
                SurfaceType::Torus => {
                    let q = s.torus()?;
                    let (u, v) = elslib::parameters_torus(&q, &pon_c[i]);
                    (u, v, elslib::value_torus(u, v, &q))
                }
                SurfaceType::Cone => {
                    let q = s.cone()?;
                    let (u, v) = elslib::parameters_cone(&q, &pon_c[i]);
                    (u, v, elslib::value_cone(u, v, &q))
                }
                _ => continue,
            };
            uu[i] = u;
            vv[i] = v;
            pon_s[i] = p;
            dist[i] = pon_c[i].square_distance(&pon_s[i]);
        }
        let mut add = [false, false];
        if dist[0] >= 0.0 && dist[1] >= 0.0 {
            let diff: f64 = dist[0] - dist[1];
            if diff.abs() < precision::confusion() {
                add = [true, true];
            } else if diff < 0.0 {
                add[0] = true;
            } else {
                add[1] = true;
            }
        } else if dist[0] >= 0.0 {
            add[0] = true;
        } else if dist[1] >= 0.0 {
            add[1] = true;
        }
        for i in 0..2 {
            if add[i] {
                self.add_solution(c, t[i], uu[i], vv[i], pon_c[i], pon_s[i], dist[i])?;
            }
        }
        Ok(())
    }

    /// AddSolution: brings periodic parameters into the ranges, keeps the solution if inside them and new.
    fn add_solution<C: Curve3 + ?Sized>(&mut self, c: &C, at: f64, au: f64, av: f64, p_on_c: Pnt, p_on_s: Pnt, sq: f64) -> Result<bool> {
        let (mut t, mut u, mut v) = (at, au, av);
        if c.is_periodic()? {
            t = elclib::in_period(t, self.ucinf, self.ucinf + c.period()?);
        }
        if self.s.is_u_periodic()? {
            u = elclib::in_period(u, self.uinf, self.uinf + self.s.u_period()?);
        }
        if self.s.is_v_periodic()? {
            v = elclib::in_period(v, self.vinf, self.vinf + self.s.v_period()?);
        }
        if (self.ucinf - t) <= self.tol_c
            && (t - self.ucsup) <= self.tol_c
            && (self.uinf - u) <= self.tol_s
            && (u - self.usup) <= self.tol_s
            && (self.vinf - v) <= self.tol_s
            && (v - self.vsup) <= self.tol_s
        {
            for j in 0..self.sq.len() {
                let tj = self.pc[j].parameter();
                let (uj, vj) = self.ps[j].parameter();
                if (t - tj).abs() <= self.tol_c && (u - uj).abs() <= self.tol_s && (v - vj).abs() <= self.tol_s {
                    return Ok(false);
                }
            }
            self.sq.push(sq);
            self.pc.push(POnCurv::new(t, p_on_c));
            self.ps.push(POnSurf::new(u, v, p_on_s));
            return Ok(true);
        }
        Ok(false)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCS::IsParallel"));
        }
        Ok(self.is_par)
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCS::NbExt"));
        }
        Ok(self.sq.len() as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtCS::SquareDistance"));
        }
        Ok(self.sq[n as usize - 1])
    }
    pub fn points(&self, n: i32) -> Result<(POnCurv, POnSurf)> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtCS::Points"));
        }
        if n < 1 || n as usize > self.pc.len() {
            return Err(Error::OutOfRange("Extrema_ExtCS::Points"));
        }
        Ok((self.pc[n as usize - 1], self.ps[n as usize - 1]))
    }
}

/// GeomAPI_ExtremaCurveSurface (tolerances PConfusion).
pub struct ExtremaCurveSurface {
    done: bool,
    index: i32,
    nb: i32,
    sq: Vec<f64>,
    pts: Vec<(POnCurv, POnSurf)>,
}

impl ExtremaCurveSurface {
    /// GeomAPI_ExtremaCurveSurface(Curve, Surface)
    pub fn new(curve: &HCurve, surface: &HSurface) -> Result<Self> {
        let c = GeomAdaptorCurve::new(curve)?;
        let s: SurfaceAdaptor = GeomAdaptorSurface::new(surface)?.into();
        let tol = precision::p_confusion();
        let mut e = ExtCS::initialize(&s, s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter(), tol, tol)?;
        e.perform(&c, c.first_parameter(), c.last_parameter())?;
        Self::finish(&e)
    }

    /// GeomAPI_ExtremaCurveSurface(Curve, Surface, Wmin, Wmax, Umin, Umax, Vmin, Vmax)
    pub fn with_bounds(curve: &HCurve, surface: &HSurface, wmin: f64, wmax: f64, umin: f64, umax: f64, vmin: f64, vmax: f64) -> Result<Self> {
        let c = GeomAdaptorCurve::with_bounds(curve, wmin, wmax)?;
        let s: SurfaceAdaptor = GeomAdaptorSurface::with_bounds(surface, umin, umax, vmin, vmax, 0.0, 0.0)?.into();
        let tol = precision::p_confusion();
        let mut e = ExtCS::initialize(&s, umin, umax, vmin, vmax, tol, tol)?;
        e.perform(&c, wmin, wmax)?;
        Self::finish(&e)
    }

    fn finish(e: &ExtCS) -> Result<Self> {
        let done = e.is_done() && (e.is_parallel()? || e.nb_ext()? > 0);
        let mut r = ExtremaCurveSurface { done, index: 0, nb: 0, sq: vec![], pts: vec![] };
        if done {
            r.nb = e.nb_ext()?;
            let mut dmin = e.square_distance(1)?;
            r.index = 1;
            for i in 2..=r.nb {
                let d = e.square_distance(i)?;
                if d < dmin {
                    dmin = d;
                    r.index = i;
                }
            }
            r.sq = e.sq.clone();
            for i in 0..e.pc.len() {
                r.pts.push((e.pc[i], e.ps[i]));
            }
        }
        Ok(r)
    }

    pub fn nb_extrema(&self) -> i32 {
        if self.done {
            self.nb
        } else {
            0
        }
    }
    fn pt(&self, i: i32) -> Result<(POnCurv, POnSurf)> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("GeomAPI_ExtremaCurveCurve::Points"));
        }
        self.pts.get(i as usize - 1).copied().ok_or(Error::OutOfRange("Extrema_ExtCS::Points"))
    }
    pub fn points(&self, i: i32) -> Result<(Pnt, Pnt)> {
        let (a, b) = self.pt(i)?;
        Ok((a.value(), b.value()))
    }
    pub fn parameters(&self, i: i32) -> Result<(f64, f64, f64)> {
        let (a, b) = self.pt(i)?;
        let (u, v) = b.parameter();
        Ok((a.parameter(), u, v))
    }
    pub fn distance(&self, i: i32) -> Result<f64> {
        if i < 1 || i > self.nb_extrema() {
            return Err(Error::OutOfRange("GeomAPI_ExtremaCurveCurve::Distance"));
        }
        Ok(self.sq[i as usize - 1].sqrt())
    }
    pub fn nearest_points(&self) -> Result<(Pnt, Pnt)> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ExtremaCurveSurface::NearestPoints"));
        }
        self.points(self.index)
    }
    pub fn lower_distance_parameters(&self) -> Result<(f64, f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ExtremaCurveSurface::LowerDistanceParameters"));
        }
        self.parameters(self.index)
    }
    pub fn lower_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ExtremaCurveSurface::LowerDistance"));
        }
        Ok(self.sq[self.index as usize - 1].sqrt())
    }
}
