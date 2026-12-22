//! Extrema_ExtPExtS, Extrema_ExtPRevS, the full Extrema_ExtPS dispatcher and GeomAPI_ProjectPointOnSurf over
//! every surface kind (elementary through Extrema_ExtPElS, extrusions and revolutions analytically when their basis
//! curve is a line or a conic in the right position, everything else through Extrema_GenExtPS).

use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor, SurfaceOfLinearExtrusionAdaptor, SurfaceOfRevolutionAdaptor};
use occt_extrema::{ExtPElC, ExtPElS, POnSurf};
use occt_geom::{CurveType, GeomAdaptorSurface, HSurface, SurfaceType};
use occt_gp::precision::REAL_SMALL as RESOLUTION;
use occt_gp::{elclib, precision, Ax1, Ax2, Dir, Lin, Pln, Pnt, Trsf, Vec3};
use occt_math::{FunctionSet, FunctionSetRoot, Vector};
use std::f64::consts::PI;

use crate::func_ps::FuncPSNorm;
use crate::gen_ext_ps::{ExtAlgo, ExtFlag, GenExtPS};
use crate::{Error, Result};

fn is_conic_or_line(t: CurveType) -> bool {
    matches!(t, CurveType::Line | CurveType::Circle | CurveType::Ellipse | CurveType::Hyperbola | CurveType::Parabola)
}

/// The static PerformExtPElC of ExtPExtS/ExtPRevS.
fn perform_ext_pelc(e: &mut ExtPElC, p: &Pnt, c: &CurveAdaptor, tol: f64) -> Result<()> {
    let inf = precision::infinite();
    match c.get_type() {
        CurveType::Hyperbola => e.perform_hypr(p, &c.hyperbola()?, tol, -inf, inf)?,
        CurveType::Line => e.perform_lin(p, &c.line()?, tol, -inf, inf),
        CurveType::Circle => e.perform_circ(p, &c.circle()?, tol, 0.0, 2.0 * PI)?,
        CurveType::Ellipse => e.perform_elips(p, &c.ellipse()?, tol, 0.0, 2.0 * PI)?,
        CurveType::Parabola => e.perform_parab(p, &c.parabola()?, tol, -inf, inf)?,
        _ => {}
    }
    Ok(())
}

fn is_original_pnt(p: &Pnt, points: &[POnSurf]) -> bool {
    !points.iter().any(|q| q.value().is_equal(p, precision::confusion()))
}

// ---------------------------------------------------------------------------------------------------------------
// Extrema_ExtPExtS
// ---------------------------------------------------------------------------------------------------------------

/// Extrema_ExtPExtS: point / surface of linear extrusion.
#[derive(Clone, Debug)]
pub struct ExtPExtS {
    uinf: f64,
    usup: f64,
    tolu: f64,
    vinf: f64,
    vsup: f64,
    tolv: f64,
    s: SurfaceAdaptor,
    c: CurveAdaptor,
    position: Ax2,
    /// myDirection is a gp_Vec in OCCT: every use as a gp_Dir normalises it again (`ndir`), which can move its
    /// last bits; the dot products use it as it is (`direction`).
    direction: Dir,
    ndir: Dir,
    analytic: bool,
    done: bool,
    sq_dist: Vec<f64>,
    points: Vec<POnSurf>,
    ext_ps: GenExtPS,
}

impl ExtPExtS {
    /// Extrema_ExtPExtS(P, S, Umin, Usup, Vmin, Vsup, TolU, TolV)
    pub fn new(p: &Pnt, s: SurfaceOfLinearExtrusionAdaptor, umin: f64, usup: f64, vmin: f64, vsup: f64, tolu: f64, tolv: f64) -> Result<Self> {
        let c = s.basis_curve().clone();
        let direction = s.direction();
        let position = get_position_ext(&c)?;
        let ndir = Dir::from_vec(Vec3(direction.xyz()))?;
        let analytic = is_conic_or_line(c.get_type()) && position.direction().dot(&ndir).abs() > RESOLUTION;
        let s = SurfaceAdaptor::Extrusion(Box::new(s));
        let mut e = ExtPExtS {
            uinf: umin,
            usup,
            tolu,
            vinf: vmin,
            vsup,
            tolv,
            s,
            c,
            position,
            direction,
            ndir,
            analytic,
            done: false,
            sq_dist: Vec::new(),
            points: Vec::new(),
            ext_ps: GenExtPS::new(),
        };
        if !analytic {
            e.ext_ps.initialize(&e.s, 32, 32, umin, usup, vmin, vsup, tolu, tolv)?;
        }
        e.perform(p)?;
        Ok(e)
    }

    /// The surface the extrema are computed on.
    pub fn surface(&self) -> &SurfaceAdaptor {
        &self.s
    }

    fn get_value(&self, u: f64) -> Result<Pnt> {
        Ok(match self.c.get_type() {
            CurveType::Line => elclib::value_lin(u, &self.c.line()?),
            CurveType::Circle => elclib::value_circ(u, &self.c.circle()?),
            CurveType::Ellipse => elclib::value_elips(u, &self.c.ellipse()?),
            CurveType::Hyperbola => elclib::value_hypr(u, &self.c.hyperbola()?),
            CurveType::Parabola => elclib::value_parab(u, &self.c.parabola()?),
            _ => Pnt::default(),
        })
    }

    /// MakePreciser
    fn make_preciser(&self, u: &mut f64, p: &Pnt, is_min: bool, sect: &Ax2) -> Result<()> {
        if *u > self.usup {
            *u = self.usup;
        } else if *u < self.uinf {
            *u = self.uinf;
        } else {
            let mut step = (self.usup - self.uinf) / 30.;
            let pe = project_pnt(sect, &self.ndir, &self.get_value(*u)?);
            let pprev = project_pnt(sect, &self.ndir, &self.get_value(*u - step)?);
            let mut pnext = project_pnt(sect, &self.ndir, &self.get_value(*u + step)?);
            let mut d2e = p.square_distance(&pe);
            let mut d2next = p.square_distance(&pnext);
            let d2prev = p.square_distance(&pprev);
            let mut not_found = if is_min { d2e > d2prev || d2e > d2next } else { d2e < d2prev || d2e < d2next };
            if not_found && (d2e < d2next && is_min) {
                step = -step;
                d2next = d2prev;
                pnext = pprev;
            }
            let _ = pnext;
            while not_found {
                *u += step;
                if *u > self.usup {
                    *u = self.usup;
                    break;
                }
                if *u < self.uinf {
                    *u = self.uinf;
                    break;
                }
                d2e = d2next;
                pnext = project_pnt(sect, &self.ndir, &self.get_value(*u + step)?);
                d2next = p.square_distance(&pnext);
                not_found = if is_min { d2e > d2next } else { d2e < d2next };
            }
        }
        Ok(())
    }

    /// Perform(P)
    pub fn perform(&mut self, p: &Pnt) -> Result<()> {
        const NB_EXT_MAX: usize = 4;
        self.done = false;
        self.sq_dist.clear();
        self.points.clear();
        if !self.analytic {
            self.ext_ps.perform(&self.s, p)?;
            self.done = self.ext_ps.is_done();
            return Ok(());
        }
        let pp = project_pnt(&self.position, &self.ndir, p);
        let mut an_ext = ExtPElC::new();
        perform_ext_pelc(&mut an_ext, &pp, &self.c, self.tolu)?;
        if !an_ext.is_done() {
            return Ok(());
        }
        let sect = Ax2::from_pnt_dir(*p, self.ndir);
        let is_simple = Vec3(self.direction.xyz()).is_parallel(&Vec3(self.position.direction().xyz()), precision::angular())?;
        let nb = an_ext.nb_ext()?;
        let mut tol = Vector::new(1, 2);
        tol[1] = self.tolu;
        tol[2] = self.tolv;
        let mut uvinf = Vector::new(1, 2);
        let mut uvsup = Vector::new(1, 2);
        uvinf[1] = self.uinf;
        uvinf[2] = self.vinf;
        uvsup[1] = self.usup;
        uvsup[2] = self.vsup;
        let dirv = Vec3(self.direction.xyz());
        let s = self.s.clone();
        let mut f = FuncPSNorm::new(*p, &s);
        for i in 1..=nb {
            let poc = an_ext.point(i)?;
            let mut u = poc.parameter();
            if self.c.is_periodic()? {
                let u2 = u;
                u = elclib::adjust_periodic(self.uinf, self.uinf + 2. * PI, precision::p_confusion(), u, u2).0;
            }
            let mut e = poc.value();
            let mut pe = project_pnt(&sect, &self.ndir, &e);
            if is_simple {
                let v = Vec3::from_points(&e, &pe).dot(&dirv);
                self.points.push(POnSurf::new(u, v, pe));
                self.sq_dist.push(an_ext.square_distance(i)?);
                if self.points.len() == NB_EXT_MAX {
                    break;
                }
            } else {
                f.set_point(*p);
                let is_min = an_ext.is_min(i)?;
                self.make_preciser(&mut u, p, is_min, &sect)?;
                e = self.get_value(u)?;
                pe = project_pnt(&sect, &self.ndir, &e);
                let v = Vec3::from_points(&e, &pe).dot(&dirv);
                let mut uv = Vector::new(1, 2);
                uv[1] = u;
                uv[2] = v;
                let mut fsr = FunctionSetRoot::with_tolerance(&f, &tol, 100);
                fsr.perform_bounded(&mut f, &uv, &uvinf, &uvsup, false);
                if let Some(e) = f.err.take() {
                    return Err(e);
                }
                for k in 0..f.nb_ext() {
                    if is_original_pnt(&f.points[k].value(), &self.points) {
                        self.points.push(f.points[k]);
                        self.sq_dist.push(f.sq_dist[k]);
                        if self.points.len() == NB_EXT_MAX {
                            break;
                        }
                    }
                }
                if self.points.len() == NB_EXT_MAX {
                    break;
                }
                f.set_point(*p);
                u *= -1.;
                self.make_preciser(&mut u, p, is_min, &sect)?;
                e = self.get_value(u)?;
                pe = project_pnt(&sect, &self.ndir, &e);
                let v = Vec3::from_points(&e, &pe).dot(&dirv);
                uv[1] = u;
                uv[2] = v;
                fsr.perform_bounded(&mut f, &uv, &uvinf, &uvsup, false);
                if let Some(e) = f.err.take() {
                    return Err(e);
                }
                let nbk = f.nb_ext();
                for k in 0..nbk {
                    if f.sq_dist[k] > precision::confusion() * precision::confusion() {
                        let dist = f.sq_dist[k].sqrt();
                        let mut vals = Vector::new(1, 2);
                        let (pu, pv) = f.points[k].parameter();
                        uv[1] = pu;
                        uv[2] = pv;
                        f.value(&uv, &mut vals);
                        if let Some(e) = f.err.take() {
                            return Err(e);
                        }
                        let d = s.d1(pu, pv)?;
                        let mdu = d.d1u.magnitude();
                        let mdv = d.d1v.magnitude();
                        let au = vals[1].abs();
                        let av = vals[2].abs();
                        if mdu > precision::p_confusion() && au / dist / mdu > precision::p_confusion() {
                            continue;
                        }
                        if mdv > precision::p_confusion() && av / dist / mdv > precision::p_confusion() {
                            continue;
                        }
                    }
                    if is_original_pnt(&f.points[k].value(), &self.points) {
                        self.points.push(f.points[k]);
                        self.sq_dist.push(f.sq_dist[k]);
                        if self.points.len() == NB_EXT_MAX {
                            break;
                        }
                    }
                }
                if self.points.len() == NB_EXT_MAX {
                    break;
                }
            }
        }
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtPExtS::NbExt"));
        }
        if self.analytic {
            Ok(self.points.len() as i32)
        } else {
            self.ext_ps.nb_ext()
        }
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPExtS::SquareDistance"));
        }
        if self.analytic {
            Ok(self.sq_dist[n as usize - 1])
        } else {
            self.ext_ps.square_distance(n)
        }
    }
    pub fn point(&self, n: i32) -> Result<POnSurf> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPExtS::Point"));
        }
        if self.analytic {
            Ok(self.points[n as usize - 1])
        } else {
            self.ext_ps.point(n)
        }
    }
    /// Surface evaluations of the generic path (Value, D1, D2).
    pub fn nb_evals(&self) -> (u64, u64, u64) {
        self.ext_ps.nb_evals
    }
}

fn project_pnt(plane: &Ax2, dir: &Dir, p: &Pnt) -> Pnt {
    let po = Vec3::from_points(p, plane.location());
    let mut alpha = po.dot(&Vec3(plane.direction().xyz()));
    alpha /= dir.dot(plane.direction());
    Pnt(p.xyz().added(dir.xyz().multiplied(alpha)))
}

/// GetPosition of ExtPExtS.
fn get_position_ext(c: &CurveAdaptor) -> Result<Ax2> {
    Ok(match c.get_type() {
        CurveType::Line => {
            let l = c.line()?;
            let pln = Pln::from_pnt_dir(*l.location(), *l.direction());
            Ax2::new(*pln.location(), *pln.position().direction(), *pln.position().x_direction())?
        }
        CurveType::Circle => *c.circle()?.position(),
        CurveType::Ellipse => *c.ellipse()?.position(),
        CurveType::Hyperbola => *c.hyperbola()?.position(),
        CurveType::Parabola => *c.parabola()?.position(),
        _ => Ax2::default(),
    })
}

// ---------------------------------------------------------------------------------------------------------------
// Extrema_ExtPRevS
// ---------------------------------------------------------------------------------------------------------------

/// Extrema_ExtPRevS: point / surface of revolution.
#[derive(Clone, Debug)]
pub struct ExtPRevS {
    vinf: f64,
    vsup: f64,
    tolv: f64,
    s: SurfaceAdaptor,
    c: CurveAdaptor,
    axis: Ax1,
    position: Ax2,
    analytic: bool,
    done: bool,
    sq_dist: Vec<f64>,
    points: Vec<POnSurf>,
    ext_ps: GenExtPS,
}

impl ExtPRevS {
    /// Extrema_ExtPRevS(P, S, Umin, Usup, Vmin, Vsup, TolU, TolV)
    pub fn new(p: &Pnt, s: SurfaceOfRevolutionAdaptor, umin: f64, usup: f64, vmin: f64, vsup: f64, tolu: f64, tolv: f64) -> Result<Self> {
        let c = s.basis_curve().clone();
        let axis = s.axe_of_revolution();
        let position = get_position_rev(&c, &axis)?;
        let analytic = is_analytic_rev(c.get_type(), &position, &axis);
        let s = SurfaceAdaptor::Revolution(Box::new(s));
        let mut e = ExtPRevS {
            vinf: vmin,
            vsup,
            tolv,
            s,
            c,
            axis,
            position,
            analytic,
            done: false,
            sq_dist: Vec::new(),
            points: Vec::new(),
            ext_ps: GenExtPS::new(),
        };
        if !analytic {
            let nbu = 32;
            let mut nbv = 32;
            if e.has_singularity()? {
                nbv = 100;
            }
            e.ext_ps.initialize(&e.s, nbu, nbv, umin, usup, vmin, vsup, tolu, tolv)?;
        }
        e.perform(p)?;
        Ok(e)
    }

    pub fn surface(&self) -> &SurfaceAdaptor {
        &self.s
    }

    fn has_singularity(&self) -> Result<bool> {
        let l = Lin::new(self.axis);
        let p = self.c.value(self.c.first_parameter())?;
        if l.square_distance(&p) < precision::square_confusion() {
            return Ok(true);
        }
        let p = self.c.value(self.c.last_parameter())?;
        Ok(l.square_distance(&p) < precision::square_confusion())
    }

    fn is_extremum(&self, u: f64, v: f64, p: &Pnt, is_vsup: bool, is_min: bool) -> Result<(bool, Pnt, f64)> {
        let s = &self.s;
        let e = s.value(u, v)?;
        let d2 = p.square_distance(&e);
        let vo = if is_vsup { v - 1. } else { v + 1. };
        let r = if is_min {
            d2 < p.square_distance(&s.value(u + 1., v)?)
                && d2 < p.square_distance(&s.value(u - 1., v)?)
                && d2 < p.square_distance(&s.value(u, vo)?)
        } else {
            d2 > p.square_distance(&s.value(u + 1., v)?)
                && d2 > p.square_distance(&s.value(u - 1., v)?)
                && d2 > p.square_distance(&s.value(u, vo)?)
        };
        Ok((r, e, d2))
    }

    /// Perform(P)
    pub fn perform(&mut self, p: &Pnt) -> Result<()> {
        self.done = false;
        self.sq_dist.clear();
        self.points.clear();
        if !self.analytic {
            self.ext_ps.perform(&self.s, p)?;
            self.done = self.ext_ps.is_done();
            return Ok(());
        }
        let ax = self.axis;
        let dir = Vec3(ax.direction().xyz());
        let z = Vec3(self.position.direction().xyz());
        let o = *ax.location();
        let opdir = Vec3::from_points(&o, p).dot(&dir);
        let pp = p.translated(&dir.multiplied(-opdir));
        if o.is_equal(&pp, precision::confusion()) {
            return Ok(());
        }
        let mut u;
        let ppp;
        let oppz = Vec3::from_points(&o, &pp).dot(&z);
        if oppz.abs() <= RESOLUTION {
            ppp = pp;
            u = 0.;
        } else {
            ppp = pp.translated(&z.multiplied(-oppz));
            if o.is_equal(&ppp, precision::confusion()) {
                u = PI / 2.;
            } else {
                u = Vec3::from_points(&o, &ppp).angle_with_ref(&Vec3::from_points(&o, &pp), &dir)?;
            }
        }
        let oppp = Vec3::from_points(&o, &ppp);
        let mut opq = Vec3::from_points(&o, &self.s.value(PI / 2., 0.)?);
        if u != PI / 2. {
            if opq.magnitude().abs() <= RESOLUTION {
                opq = Vec3::from_points(&o, &self.s.value(PI / 2., self.c.last_parameter() / 10.)?);
            }
            if oppp.angle_with_ref(&opq, &dir)? < 0. {
                u += PI;
            }
        }
        let mut t = Trsf::default();
        t.set_rotation(&ax, -u);
        let mut p1 = p.transformed(&t);
        let mut an_ext = ExtPElC::new();
        perform_ext_pelc(&mut an_ext, &p1, &self.c, self.tolv)?;
        if an_ext.is_done() {
            self.done = true;
            self.collect(&an_ext, u, p)?;
        }
        t.set_rotation(&ax, PI);
        p1 = p1.transformed(&t);
        let mut an_ext = ExtPElC::new();
        perform_ext_pelc(&mut an_ext, &p1, &self.c, self.tolv)?;
        if an_ext.is_done() {
            self.done = true;
            u += PI;
            self.collect(&an_ext, u, p)?;
        }
        Ok(())
    }

    fn collect(&mut self, an_ext: &ExtPElC, u: f64, p: &Pnt) -> Result<()> {
        let conic = matches!(self.c.get_type(), CurveType::Circle | CurveType::Ellipse);
        for i in 1..=an_ext.nb_ext()? {
            let poc = an_ext.point(i)?;
            let mut v = poc.parameter();
            let e;
            let d2;
            if v > self.vsup {
                let mut new_v = self.vsup;
                if conic {
                    new_v = elclib::in_period(v, self.vinf, self.vinf + 2. * PI);
                    if new_v > self.vsup {
                        new_v -= 2. * PI;
                        if new_v + self.tolv < self.vinf {
                            new_v = self.vsup;
                        } else if new_v < self.vinf {
                            new_v = self.vinf;
                        }
                    }
                }
                v = new_v;
                let (ok, pe, dd) = self.is_extremum(u, v, p, true, an_ext.is_min(i)?)?;
                if !ok {
                    continue;
                }
                e = pe;
                d2 = dd;
            } else if v < self.vinf {
                let mut new_v = self.vinf;
                if conic {
                    new_v = elclib::in_period(v, self.vsup - 2. * PI, self.vsup);
                    if new_v < self.vinf {
                        new_v += 2. * PI;
                        if new_v - self.tolv > self.vsup {
                            new_v = self.vinf;
                        } else if new_v > self.vsup {
                            new_v = self.vsup;
                        }
                    }
                }
                v = new_v;
                let (ok, pe, dd) = self.is_extremum(u, v, p, false, an_ext.is_min(i)?)?;
                if !ok {
                    continue;
                }
                e = pe;
                d2 = dd;
            } else {
                e = self.s.value(u, v)?;
                d2 = p.square_distance(&e);
            }
            if is_original_pnt(&e, &self.points) {
                // OCCT keeps the results in fixed arrays of 8.
                if self.points.len() >= 8 {
                    return Err(Error::Failure("Extrema_ExtPRevS: more than 8 extrema (OCCT overflows its array)"));
                }
                self.points.push(POnSurf::new(u, v, e));
                self.sq_dist.push(d2);
            }
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtPRevS::NbExt"));
        }
        if self.analytic {
            Ok(self.points.len() as i32)
        } else {
            self.ext_ps.nb_ext()
        }
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPRevS::SquareDistance"));
        }
        if self.analytic {
            Ok(self.sq_dist[n as usize - 1])
        } else {
            self.ext_ps.square_distance(n)
        }
    }
    pub fn point(&self, n: i32) -> Result<POnSurf> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPRevS::Point"));
        }
        if self.analytic {
            Ok(self.points[n as usize - 1])
        } else {
            self.ext_ps.point(n)
        }
    }
    pub fn nb_evals(&self) -> (u64, u64, u64) {
        self.ext_ps.nb_evals
    }
}

/// GetPosition of ExtPRevS.
fn get_position_rev(c: &CurveAdaptor, axe: &Ax1) -> Result<Ax2> {
    Ok(match c.get_type() {
        CurveType::Line => {
            let l = c.line()?;
            let mut n = *axe.direction();
            if n.is_parallel(l.direction(), precision::angular()) {
                let mut oo = Vec3::from_points(l.location(), axe.location());
                if oo.magnitude() <= RESOLUTION {
                    oo = Vec3::from_points(l.location(), &elclib::value_lin(100., &l));
                    if n.is_parallel(&Dir::from_vec(oo)?, precision::angular()) {
                        return Ok(Ax2::default());
                    }
                }
                n.cross(&Dir::from_vec(oo)?)?;
            } else {
                n.cross(l.direction())?;
            }
            Ax2::new(*l.location(), n, *l.direction())?
        }
        CurveType::Circle => *c.circle()?.position(),
        CurveType::Ellipse => *c.ellipse()?.position(),
        CurveType::Hyperbola => *c.hyperbola()?.position(),
        CurveType::Parabola => *c.parabola()?.position(),
        _ => Ax2::default(),
    })
}

fn is_analytic_rev(t: CurveType, pos: &Ax2, axe: &Ax1) -> bool {
    if !is_conic_or_line(t) {
        return false;
    }
    let pl = Pln::from_pnt_dir(*pos.location(), *pos.direction());
    let p1 = *axe.location();
    let dist = 100.;
    let dist2 = dist * dist;
    let threshold = precision::angular() * precision::angular() * dist2;
    let p2 = Pnt(axe.location().xyz().added(axe.direction().xyz().multiplied(dist)));
    pl.square_distance(&p1) < threshold && pl.square_distance(&p2) < threshold
}

// ---------------------------------------------------------------------------------------------------------------
// Extrema_ExtPS
// ---------------------------------------------------------------------------------------------------------------

/// The GeomAbs_IsoType of IsoIsDeg.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Iso {
    U,
    V,
}

fn iso_is_deg(s: &SurfaceAdaptor, param: f64, it: Iso, tol_min: f64, tol_max: f64) -> Result<bool> {
    let (u1, u2, v1, v2) = (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter());
    let mut along = true;
    if it == Iso::V {
        if !precision::is_infinite(u1) && !precision::is_infinite(u2) {
            let step = (u2 - u1) / 10.;
            if step < precision::p_confusion() {
                return Ok(false);
            }
            let mut d1max: f64 = 0.;
            let mut t = u1;
            while t <= u2 {
                let d = s.d1(t, param)?;
                d1max = d1max.max(d.d1u.magnitude());
                t += step;
            }
            if d1max > tol_max || d1max < tol_min {
                along = false;
            }
        }
    } else if !precision::is_infinite(v1) && !precision::is_infinite(v2) {
        let step = (v2 - v1) / 10.;
        if step < precision::p_confusion() {
            return Ok(false);
        }
        let mut d1max: f64 = 0.;
        let mut t = v1;
        while t <= v2 {
            let d = s.d1(param, t)?;
            d1max = d1max.max(d.d1v.magnitude());
            t += step;
        }
        if d1max > tol_max || d1max < tol_min {
            along = false;
        }
    }
    Ok(along)
}

/// Extrema_ExtPS over any surface adaptor.
#[derive(Clone, Debug)]
pub struct ExtPS {
    s: SurfaceAdaptor,
    done: bool,
    uinf: f64,
    usup: f64,
    vinf: f64,
    vsup: f64,
    tolu: f64,
    tolv: f64,
    ty: SurfaceType,
    ext_pels: ExtPElS,
    ext_ps: GenExtPS,
    ext_ps_init: bool,
    ext_pexts: Option<ExtPExtS>,
    ext_prevs: Option<ExtPRevS>,
    points: Vec<POnSurf>,
    sq_dist: Vec<f64>,
    /// Surface D1 evaluations made by IsoIsDeg.
    pub nb_iso_evals: u64,
}

impl ExtPS {
    /// Extrema_ExtPS(P, S, TolU, TolV, F, A)
    pub fn new(p: &Pnt, s: &SurfaceAdaptor, tolu: f64, tolv: f64, f: ExtFlag, a: ExtAlgo) -> Result<Self> {
        let (u1, u2, v1, v2) = (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter());
        Self::with_bounds(p, s, u1, u2, v1, v2, tolu, tolv, f, a)
    }

    /// Extrema_ExtPS(P, S, Uinf, Usup, Vinf, Vsup, TolU, TolV, F, A)
    pub fn with_bounds(
        p: &Pnt,
        s: &SurfaceAdaptor,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
        tolu: f64,
        tolv: f64,
        f: ExtFlag,
        a: ExtAlgo,
    ) -> Result<Self> {
        let mut e = Self::empty(s);
        e.ext_ps.set_flag(f);
        e.ext_ps.set_algo(a);
        e.initialize(s, uinf, usup, vinf, vsup, tolu, tolv)?;
        e.perform(p)?;
        Ok(e)
    }

    /// Extrema_ExtPS() then SetFlag/SetAlgo: call `initialize` next.
    pub fn empty(s: &SurfaceAdaptor) -> Self {
        ExtPS {
            s: s.clone(),
            done: false,
            uinf: 0.,
            usup: 0.,
            vinf: 0.,
            vsup: 0.,
            tolu: 0.,
            tolv: 0.,
            ty: SurfaceType::OtherSurface,
            ext_pels: ExtPElS::new(),
            ext_ps: GenExtPS::new(),
            ext_ps_init: false,
            ext_pexts: None,
            ext_prevs: None,
            points: Vec::new(),
            sq_dist: Vec::new(),
            nb_iso_evals: 0,
        }
    }

    pub fn set_flag(&mut self, f: ExtFlag) {
        self.ext_ps.set_flag(f);
    }
    pub fn set_algo(&mut self, a: ExtAlgo) {
        self.ext_ps.set_algo(a);
    }

    /// Initialize(S, Uinf, Usup, Vinf, Vsup, TolU, TolV)
    pub fn initialize(&mut self, s: &SurfaceAdaptor, uinf: f64, usup: f64, vinf: f64, vsup: f64, tolu: f64, tolv: f64) -> Result<()> {
        self.s = s.clone();
        self.uinf = if precision::is_negative_infinite(uinf) { -1e10 } else { uinf };
        self.usup = if precision::is_positive_infinite(usup) { 1e10 } else { usup };
        self.vinf = if precision::is_negative_infinite(vinf) { -1e10 } else { vinf };
        self.vsup = if precision::is_positive_infinite(vsup) { 1e10 } else { vsup };
        self.tolu = tolu;
        self.tolv = tolv;
        self.ty = s.get_type()?;
        self.ext_ps_init = false;
        self.ext_pexts = None;
        self.ext_prevs = None;
        Ok(())
    }

    fn ensure_gen_ext_ps(&mut self) -> Result<()> {
        if self.ext_ps_init {
            return Ok(());
        }
        let is_b = self.ty == SurfaceType::BSplineSurface || self.ty == SurfaceType::BezierSurface;
        let mut nbu = if is_b { 44 } else { 32 };
        let mut nbv = nbu;
        let (mut bu, mut bv) = (false, false);
        if self.ty != SurfaceType::Plane {
            bu = iso_is_deg(&self.s, self.uinf, Iso::U, 0., 1.0e-9)? || iso_is_deg(&self.s, self.usup, Iso::U, 0., 1.0e-9)?;
            bv = iso_is_deg(&self.s, self.vinf, Iso::V, 0., 1.0e-9)? || iso_is_deg(&self.s, self.vsup, Iso::V, 0., 1.0e-9)?;
        }
        if bu {
            nbu = 300;
        }
        if bv {
            nbv = 300;
        }
        self.ext_ps.initialize(&self.s, nbu, nbv, self.uinf, self.usup, self.vinf, self.vsup, self.tolu, self.tolv)?;
        self.ext_ps_init = true;
        Ok(())
    }

    fn treat_solution(&mut self, ps: &POnSurf, val: f64) -> Result<()> {
        let (mut u, mut v) = ps.parameter();
        if self.s.is_u_periodic()? {
            let per = self.s.u_period()?;
            u = elclib::in_period(u, self.uinf, self.uinf + per);
            if u > self.usup + self.tolu {
                u -= per;
            }
            if u < self.uinf - self.tolu {
                u += per;
            }
        }
        if self.s.is_v_periodic()? {
            let per = self.s.v_period()?;
            v = elclib::in_period(v, self.vinf, self.vinf + per);
            if v > self.vsup + self.tolv {
                v -= per;
            }
            if v < self.vinf - self.tolv {
                v += per;
            }
        }
        if (self.uinf - u) <= self.tolu && (u - self.usup) <= self.tolu && (self.vinf - v) <= self.tolv && (v - self.vsup) <= self.tolv {
            self.points.push(POnSurf::new(u, v, ps.value()));
            self.sq_dist.push(val);
        }
        Ok(())
    }

    /// Perform(P)
    pub fn perform(&mut self, p: &Pnt) -> Result<()> {
        self.points.clear();
        self.sq_dist.clear();
        let conf = precision::confusion();
        match self.ty {
            SurfaceType::Cylinder => self.ext_pels.perform_cylinder(p, &self.s.cylinder()?, conf)?,
            SurfaceType::Plane => self.ext_pels.perform_plane(p, &self.s.plane()?, conf),
            SurfaceType::Cone => self.ext_pels.perform_cone(p, &self.s.cone()?, conf)?,
            SurfaceType::Sphere => self.ext_pels.perform_sphere(p, &self.s.sphere()?, conf)?,
            SurfaceType::Torus => self.ext_pels.perform_torus(p, &self.s.torus()?, conf)?,
            SurfaceType::SurfaceOfExtrusion => {
                match &mut self.ext_pexts {
                    None => {
                        let a = SurfaceOfLinearExtrusionAdaptor::new(self.s.basis_curve()?, self.s.direction()?);
                        self.ext_pexts =
                            Some(ExtPExtS::new(p, a, self.uinf, self.usup, self.vinf, self.vsup, self.tolu, self.tolv)?);
                    }
                    Some(e) => e.perform(p)?,
                }
                let e = self.ext_pexts.take().unwrap();
                let r = self.collect(e.is_done(), |i| Ok((e.point(i)?, e.square_distance(i)?)), || e.nb_ext());
                self.ext_pexts = Some(e);
                return r;
            }
            SurfaceType::SurfaceOfRevolution => {
                match &mut self.ext_prevs {
                    None => {
                        let a = SurfaceOfRevolutionAdaptor::new(self.s.basis_curve()?, &self.s.axe_of_revolution()?)?;
                        self.ext_prevs =
                            Some(ExtPRevS::new(p, a, self.uinf, self.usup, self.vinf, self.vsup, self.tolu, self.tolv)?);
                    }
                    Some(e) => e.perform(p)?,
                }
                let e = self.ext_prevs.take().unwrap();
                let r = self.collect(e.is_done(), |i| Ok((e.point(i)?, e.square_distance(i)?)), || e.nb_ext());
                self.ext_prevs = Some(e);
                return r;
            }
            _ => {
                self.ensure_gen_ext_ps()?;
                self.ext_ps.perform(&self.s, p)?;
                let e = std::mem::take(&mut self.ext_ps);
                let r = self.collect(e.is_done(), |i| Ok((e.point(i)?, e.square_distance(i)?)), || e.nb_ext());
                self.ext_ps = e;
                return r;
            }
        }
        let e = std::mem::take(&mut self.ext_pels);
        let r = self.collect(
            e.is_done(),
            |i| Ok((e.point(i).map_err(Error::from)?, e.square_distance(i).map_err(Error::from)?)),
            || e.nb_ext().map_err(Error::from),
        );
        self.ext_pels = e;
        r
    }

    fn collect(
        &mut self,
        done: bool,
        get: impl Fn(i32) -> Result<(POnSurf, f64)>,
        nb: impl Fn() -> Result<i32>,
    ) -> Result<()> {
        self.done = done;
        if done {
            for i in 1..=nb()? {
                let (pt, d) = get(i)?;
                self.treat_solution(&pt, d)?;
            }
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtPS::NbExt"));
        }
        Ok(self.sq_dist.len() as i32)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPS::SquareDistance"));
        }
        Ok(self.sq_dist[n as usize - 1])
    }
    pub fn point(&self, n: i32) -> Result<POnSurf> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPS::Point"));
        }
        Ok(self.points[n as usize - 1])
    }

    /// Surface evaluations made by the generic searches (Value, D1, D2), summed over the inner algorithms.
    pub fn nb_evals(&self) -> (u64, u64, u64) {
        let mut r = self.ext_ps.nb_evals;
        if let Some(e) = &self.ext_pexts {
            let x = e.nb_evals();
            r = (r.0 + x.0, r.1 + x.1, r.2 + x.2);
        }
        if let Some(e) = &self.ext_prevs {
            let x = e.nb_evals();
            r = (r.0 + x.0, r.1 + x.1, r.2 + x.2);
        }
        r
    }
}

// ---------------------------------------------------------------------------------------------------------------
// GeomAPI_ProjectPointOnSurf
// ---------------------------------------------------------------------------------------------------------------

/// GeomAPI_ProjectPointOnSurf on every surface kind, with the projection algorithm (Extrema_ExtAlgo).
#[derive(Clone, Debug)]
pub struct ProjectPointOnSurf {
    ext: ExtPS,
    done: bool,
    index: i32,
}

impl ProjectPointOnSurf {
    /// GeomAPI_ProjectPointOnSurf(P, Surface, Algo): the surface's bounds, tolerance Precision::Confusion().
    pub fn new(p: &Pnt, surface: &HSurface, algo: ExtAlgo) -> Result<Self> {
        Self::with_tolerance(p, surface, precision::confusion(), algo)
    }
    /// GeomAPI_ProjectPointOnSurf(P, Surface, Tolerance, Algo)
    pub fn with_tolerance(p: &Pnt, surface: &HSurface, tol: f64, algo: ExtAlgo) -> Result<Self> {
        let (u1, u2, v1, v2) = occt_geom::GeomSurface::bounds(surface.as_ref());
        Self::with_bounds_tol(p, surface, u1, u2, v1, v2, tol, algo)
    }
    /// GeomAPI_ProjectPointOnSurf(P, Surface, Umin, Usup, Vmin, Vsup, Algo): tolerance Precision::PConfusion().
    pub fn with_bounds(p: &Pnt, surface: &HSurface, umin: f64, usup: f64, vmin: f64, vsup: f64, algo: ExtAlgo) -> Result<Self> {
        Self::with_bounds_tol(p, surface, umin, usup, vmin, vsup, precision::p_confusion(), algo)
    }
    /// GeomAPI_ProjectPointOnSurf(P, Surface, Umin, Usup, Vmin, Vsup, Tolerance, Algo)
    pub fn with_bounds_tol(
        p: &Pnt,
        surface: &HSurface,
        umin: f64,
        usup: f64,
        vmin: f64,
        vsup: f64,
        tol: f64,
        algo: ExtAlgo,
    ) -> Result<Self> {
        let a = SurfaceAdaptor::Geom(GeomAdaptorSurface::with_bounds(surface, umin, usup, vmin, vsup, 0.0, 0.0)?);
        let mut ext = ExtPS::empty(&a);
        ext.set_algo(algo);
        ext.initialize(&a, umin, usup, vmin, vsup, tol, tol)?;
        ext.perform(p)?;
        let mut r = ProjectPointOnSurf { ext, done: false, index: 0 };
        r.init()?;
        Ok(r)
    }

    /// Perform(P) on the surface already loaded.
    pub fn perform(&mut self, p: &Pnt) -> Result<()> {
        self.ext.perform(p)?;
        self.init()
    }

    /// The private Init(): the index of the smallest distance.
    fn init(&mut self) -> Result<()> {
        self.done = self.ext.is_done() && self.ext.nb_ext()? > 0;
        if self.done {
            let mut dmin = self.ext.square_distance(1)?;
            self.index = 1;
            for i in 2..=self.ext.nb_ext()? {
                let d = self.ext.square_distance(i)?;
                if d < dmin {
                    dmin = d;
                    self.index = i;
                }
            }
        }
        Ok(())
    }

    pub fn extrema(&self) -> &ExtPS {
        &self.ext
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_points(&self) -> i32 {
        if self.done {
            self.ext.nb_ext().unwrap_or(0)
        } else {
            0
        }
    }
    fn check(&self, i: i32) -> Result<()> {
        if i < 1 || i > self.nb_points() {
            return Err(Error::OutOfRange("GeomAPI_ProjectPointOnSurf"));
        }
        Ok(())
    }
    pub fn point(&self, i: i32) -> Result<Pnt> {
        self.check(i)?;
        Ok(self.ext.point(i)?.value())
    }
    pub fn parameters(&self, i: i32) -> Result<(f64, f64)> {
        self.check(i)?;
        Ok(self.ext.point(i)?.parameter())
    }
    pub fn distance(&self, i: i32) -> Result<f64> {
        self.check(i)?;
        Ok(self.ext.square_distance(i)?.sqrt())
    }
    pub fn nearest_point(&self) -> Result<Pnt> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ProjectPointOnSurf::NearestPoint"));
        }
        Ok(self.ext.point(self.index)?.value())
    }
    pub fn lower_distance_parameters(&self) -> Result<(f64, f64)> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ProjectPointOnSurf::LowerDistanceParameters"));
        }
        Ok(self.ext.point(self.index)?.parameter())
    }
    pub fn lower_distance(&self) -> Result<f64> {
        if !self.done {
            return Err(Error::NotDone("GeomAPI_ProjectPointOnSurf::LowerDistance"));
        }
        Ok(self.ext.square_distance(self.index)?.sqrt())
    }
}
