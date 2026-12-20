//! Extrema_ExtElCS (Extrema_ExtElCS.cxx): extrema between an elementary curve and an elementary surface, for the
//! pairs Extrema_ExtCS uses (line/plane, line/cylinder, line/sphere, circle/plane, circle/cylinder, circle/sphere,
//! hyperbola/plane). Line/cone, line/torus, circle/cone and circle/torus throw Standard_NotImplemented in OCCT
//! too.

use occt_extrema::{ExtPElC, ExtPElS, POnCurv, POnSurf};
use occt_gp::{elclib, elslib, precision, Circ, Cylinder, Dir, Hypr, Lin, Pln, Sphere, Vec3};
use occt_intana::{IntConicQuad, QuadQuadGeo, Quadric, ResultType};
use std::f64::consts::PI;

use crate::ext_elc::ExtElC;
use crate::{Error, Result};

/// Extrema_ExtElCS. `sq`, `p1`, `p2` are OCCT's arrays (their allocated length can exceed `nb_ext`).
#[derive(Clone, Debug, Default)]
pub struct ExtElCS {
    done: bool,
    is_par: bool,
    nb_ext: i32,
    sq: Vec<f64>,
    p1: Vec<POnCurv>,
    p2: Vec<POnSurf>,
}

fn arrays(n: usize) -> (Vec<f64>, Vec<POnCurv>, Vec<POnSurf>) {
    (vec![0.0; n], vec![POnCurv::default(); n], vec![POnSurf::default(); n])
}

impl ExtElCS {
    /// Perform(gp_Lin, gp_Pln)
    pub fn lin_pln(c: &Lin, s: &Pln) -> ExtElCS {
        let mut r = ExtElCS { done: true, ..Default::default() };
        if c.direction().is_normal(s.axis().direction(), precision::angular()) {
            r.sq = vec![s.square_distance_lin(c)];
            r.is_par = true;
            r.nb_ext = 1;
        }
        r
    }

    /// Perform(gp_Lin, gp_Cylinder)
    pub fn lin_cylinder(c: &Lin, s: &Cylinder) -> Result<ExtElCS> {
        let mut r = ExtElCS::default();
        let pos = *s.position();
        let mut is_parallel = false;
        let radius = s.radius();
        let extrem = ExtElC::lin_lin(&Lin::new(*pos.axis()), c);
        if extrem.parallel {
            is_parallel = true;
        } else {
            let (pc1, pc2) = extrem.pts[0];
            let pon_axis = pc1.value();
            let pc = pc2.value();
            if radius - pon_axis.distance(&pc) > precision::p_confusion() {
                let q = Quadric::from_cylinder(s);
                let inters = IntConicQuad::lin_quadric(c, &q);
                if inters.is_done() && inters.is_in_quadric()? {
                    is_parallel = true;
                } else if inters.is_done() {
                    r.nb_ext = inters.nb_points()?;
                    if r.nb_ext > 0 {
                        (r.sq, r.p1, r.p2) = arrays(r.nb_ext as usize + 2);
                        for i in 1..=r.nb_ext {
                            let p_int = *inters.point(i)?;
                            let w = inters.param_on_conic(i)?;
                            r.p1[i as usize - 1] = POnCurv::new(w, p_int);
                            let (u, v) = elslib::cylinder_parameters(&pos, radius, &p_int);
                            r.p2[i as usize - 1] = POnSurf::new(u, v, p_int);
                        }
                    }
                }
            } else {
                let mut ex = ExtPElS::new();
                ex.perform_cylinder(&pc, s, precision::confusion())?;
                if ex.is_done() {
                    r.nb_ext = ex.nb_ext()?;
                    (r.sq, r.p1, r.p2) = arrays(r.nb_ext as usize);
                    for i in 1..=r.nb_ext {
                        let ps = ex.point(i)?;
                        r.p1[i as usize - 1] = pc2;
                        r.p2[i as usize - 1] = ps;
                        r.sq[i as usize - 1] = pc2.value().square_distance(&ps.value());
                    }
                }
            }
            r.done = true;
        }
        if is_parallel {
            let a_dist = extrem_min_sq(&extrem);
            let a_dist = a_dist.sqrt() - radius;
            r.sq = vec![a_dist * a_dist];
            r.done = true;
            r.is_par = true;
            r.nb_ext = 1;
        }
        Ok(r)
    }

    /// Perform(gp_Lin, gp_Sphere)
    pub fn lin_sphere(c: &Lin, s: &Sphere) -> Result<ExtElCS> {
        let mut r = ExtElCS::default();
        let mut start = 0;
        let center = *s.location();
        let mut extrem = ExtPElC::new();
        extrem.perform_lin(&center, c, precision::angular(), -f64::MAX, f64::MAX);
        if extrem.is_done() && extrem.nb_ext()? > 0 {
            let pc1 = extrem.point(1)?;
            if pc1.value().distance(&center) <= s.radius() {
                let inter = IntConicQuad::lin_quadric(c, &Quadric::from_sphere(s));
                if inter.is_done() {
                    r.nb_ext = inter.nb_points()?;
                    start = r.nb_ext;
                    (r.sq, r.p1, r.p2) = arrays(r.nb_ext as usize + 2);
                    for i in 1..=r.nb_ext {
                        let p = *inter.point(i)?;
                        let cp = POnCurv::new(inter.param_on_conic(i)?, p);
                        let (u, v) = elslib::parameters_sphere(s, &p);
                        let sp = POnSurf::new(u, v, p);
                        r.p1[i as usize - 1] = cp;
                        r.p2[i as usize - 1] = sp;
                        r.sq[i as usize - 1] = cp.value().square_distance(&sp.value());
                    }
                }
            }
            let mut ex = ExtPElS::new();
            ex.perform_sphere(&pc1.value(), s, precision::confusion())?;
            if ex.is_done() {
                if start == 0 {
                    r.nb_ext = ex.nb_ext()?;
                    (r.sq, r.p1, r.p2) = arrays(r.nb_ext as usize);
                } else {
                    r.nb_ext += ex.nb_ext()?;
                }
                for i in start + 1..=r.nb_ext {
                    let ps = ex.point(i - start)?;
                    let k = i as usize - 1;
                    if k >= r.sq.len() {
                        // OCCT writes past the NbExt + 2 array here (never seen: a sphere gives at most 2).
                        return Err(Error::OutOfRange("Extrema_ExtElCS (line/sphere)"));
                    }
                    r.p1[k] = pc1;
                    r.p2[k] = ps;
                    r.sq[k] = pc1.value().square_distance(&ps.value());
                }
            }
        }
        r.done = true;
        Ok(r)
    }

    /// Perform(gp_Circ, gp_Pln)
    pub fn circ_pln(c: &Circ, s: &Pln) -> Result<ExtElCS> {
        let mut r = ExtElCS { done: true, ..Default::default() };
        let pos = *c.position();
        let ncirc = *pos.direction();
        let npln = *s.axis().direction();
        let mut is_parallel = false;
        if ncirc.is_parallel(&npln, precision::angular()) {
            is_parallel = true;
        } else {
            let ext_line = ncirc.crossed(&npln)?;
            let ext_line = ext_line.crossed(&ncirc)?;
            let xdir = *pos.x_direction();
            let mut t = [0.0; 2];
            t[0] = xdir.angle_with_ref(&ext_line, &ncirc);
            if t[0] < 0.0 {
                t[0] += PI;
            }
            t[1] = t[0] + PI;
            r.nb_ext = 2;
            let inter = IntConicQuad::circ_pln(c, s, precision::angular(), precision::confusion());
            if inter.is_done() && inter.is_in_quadric()? {
                is_parallel = true;
            } else if inter.is_done() && inter.nb_points()? > 1 {
                r.nb_ext += inter.nb_points()?;
            }
            if !is_parallel {
                (r.sq, r.p1, r.p2) = arrays(r.nb_ext as usize);
                let spos = *s.position();
                for i in 0..2 {
                    let pc = elclib::circle_value(t[i], c.position(), c.radius());
                    r.p1[i] = POnCurv::new(t[i], pc);
                    let (u, v) = elslib::plane_parameters(&spos, &pc);
                    let pp = elslib::plane_value(u, v, &spos);
                    r.p2[i] = POnSurf::new(u, v, pp);
                    r.sq[i] = pc.square_distance(&pp);
                }
                if r.nb_ext > 2 {
                    for i in 1..=inter.nb_points()? {
                        let tt = inter.param_on_conic(i)?;
                        let pc = elclib::circle_value(tt, c.position(), c.radius());
                        let k = i as usize + 1;
                        r.p1[k] = POnCurv::new(tt, pc);
                        let (u, v) = elslib::plane_parameters(&spos, &pc);
                        let pp = elslib::plane_value(u, v, &spos);
                        r.p2[k] = POnSurf::new(u, v, pp);
                        r.sq[k] = pc.square_distance(&pp);
                    }
                }
            }
        }
        if is_parallel {
            r.sq = vec![s.square_distance(c.location())];
            r.is_par = true;
            r.nb_ext = 1;
        }
        Ok(r)
    }

    /// Perform(gp_Circ, gp_Cylinder)
    pub fn circ_cylinder(c: &Circ, s: &Cylinder) -> Result<ExtElCS> {
        let mut r = ExtElCS::default();
        let axis = Lin::new(*s.axis());
        let ext = ExtElC::lin_circ(&axis, c)?;
        if !ext.done {
            return Ok(r);
        }
        let mut is_parallel = false;
        if ext.parallel {
            is_parallel = true;
        } else {
            let nb = ext.sq.len();
            let mut cur = 0usize;
            let tol_conf = precision::confusion();
            let cyl_rad = s.radius();
            let q = Quadric::from_cylinder(s);
            let inter = IntConicQuad::circ_quadric(c, &q);
            let mut nb_inter = 0;
            if inter.is_done() && inter.is_in_quadric()? {
                is_parallel = true;
            } else if inter.is_done() {
                nb_inter = inter.nb_points()?;
            }
            if !is_parallel {
                r.nb_ext = 2 * nb as i32 + nb_inter;
                (r.sq, r.p1, r.p2) = arrays(r.nb_ext as usize);
                for i in 0..nb {
                    let sq = ext.sq[i];
                    let dist = sq.sqrt();
                    let (pon_axis, pon_circ) = ext.pts[i];
                    if sq <= tol_conf * tol_conf {
                        r.nb_ext -= 2;
                        continue;
                    }
                    let dir = Dir::from_xyz(pon_axis.value().xyz().subtracted(pon_circ.value().xyz()))?;
                    let shift = [dist + cyl_rad, dist - cyl_rad];
                    for sh in shift {
                        let mut v = Vec3::from_dir(&dir);
                        v.multiply(sh);
                        let p = pon_circ.value().translated(&v);
                        let (u, vv) = elslib::parameters_cylinder(s, &p);
                        r.p1[cur] = pon_circ;
                        r.p2[cur] = POnSurf::new(u, vv, p);
                        r.sq[cur] = sh * sh;
                        cur += 1;
                    }
                }
                for i in 1..=nb_inter {
                    let p = *inter.point(i)?;
                    let u = elclib::parameter_circ(c, &p);
                    let (su, sv) = elslib::parameters_cylinder(s, &p);
                    r.p1[cur] = POnCurv::new(u, p);
                    r.p2[cur] = POnSurf::new(su, sv, p);
                    r.sq[cur] = 0.0;
                    cur += 1;
                }
            }
        }
        r.done = true;
        if is_parallel {
            r.is_par = true;
            r.nb_ext = 1;
            let d = extrem_min_sq(&ext).sqrt() - s.radius();
            r.sq = vec![d * d];
        }
        Ok(r)
    }

    /// Perform(gp_Circ, gp_Sphere)
    pub fn circ_sphere(c: &Circ, s: &Sphere) -> Result<ExtElCS> {
        let mut r = ExtElCS::default();
        if Lin::new(*c.axis()).square_distance(s.location()) < precision::square_confusion() {
            r.is_par = true;
            r.done = true;
            r.nb_ext = 1;
            let sq_loc = c.location().square_distance(s.location());
            let sq = sq_loc + c.radius() * c.radius();
            let d = sq.sqrt() - s.radius();
            r.sq = vec![d * d];
            return Ok(r);
        }
        let cpln = Pln::from_pnt_dir(*c.location(), *c.axis().direction());
        let inter = QuadQuadGeo::pln_sphere(&cpln, s);
        if !inter.is_done() {
            return Ok(r);
        }
        if inter.type_inter()? != ResultType::Circle {
            r.nb_ext = 1;
            r.done = true;
            let t = elclib::parameter_circ(c, s.location());
            let pc = elclib::value_circ(t, c);
            let (u, v) = elslib::parameters_sphere(s, &pc);
            let ps = elslib::value_sphere(u, v, s);
            r.p1 = vec![POnCurv::new(t, pc)];
            r.p2 = vec![POnSurf::new(u, v, ps)];
            r.sq = vec![pc.square_distance(&ps)];
            return Ok(r);
        }
        let cint = inter.circle(1)?;
        let ext = ExtElC::circ_circ(c, &cint)?;
        if !(ext.done && !ext.parallel && !ext.sq.is_empty()) {
            return Ok(r);
        }
        r.done = true;
        let mut min_sq = f64::MAX;
        for &d in &ext.sq {
            if d < min_sq {
                min_sq = d;
            }
        }
        let sols: Vec<usize> = (0..ext.sq.len()).filter(|&i| ext.sq[i] - min_sq < precision::square_confusion()).collect();
        r.nb_ext = sols.len() as i32;
        for i in sols {
            let (p1, _) = ext.pts[i];
            let (u, v) = elslib::parameters_sphere(s, &p1.value());
            let ps = elslib::value_sphere(u, v, s);
            r.p1.push(p1);
            r.p2.push(POnSurf::new(u, v, ps));
            r.sq.push(p1.value().square_distance(&ps));
        }
        Ok(r)
    }

    /// Perform(gp_Hypr, gp_Pln)
    pub fn hypr_pln(c: &Hypr, s: &Pln) -> ExtElCS {
        let mut r = ExtElCS { done: true, ..Default::default() };
        let pos = *c.position();
        let nhypr = *pos.direction();
        let npln = *s.axis().direction();
        if nhypr.is_parallel(&npln, precision::angular()) {
            r.sq = vec![s.square_distance(c.location())];
            r.is_par = true;
            r.nb_ext = 1;
        } else {
            let xdir = *pos.x_direction();
            let ydir = *pos.y_direction();
            let a = c.minor_radius() * npln.dot(&ydir);
            let b = c.major_radius() * npln.dot(&xdir);
            if b.abs() > a.abs() {
                let t = -0.5 * ((a + b) / (b - a)).ln();
                let ph = elclib::hyperbola_value(t, &pos, c.major_radius(), c.minor_radius());
                r.p1 = vec![POnCurv::new(t, ph)];
                r.sq = vec![s.square_distance(&ph)];
                let spos = *s.position();
                let (u, v) = elslib::plane_parameters(&spos, &ph);
                let pp = elslib::plane_value(u, v, &spos);
                r.p2 = vec![POnSurf::new(u, v, pp)];
                r.nb_ext = 1;
            }
        }
        r
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtElCS::NbExt"));
        }
        Ok(self.nb_ext)
    }
    pub fn is_parallel(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtElCS::IsParallel"));
        }
        Ok(self.is_par)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtElCS::SquareDistance"));
        }
        Ok(self.sq[n as usize - 1])
    }
    pub fn points(&self, n: i32) -> Result<(POnCurv, POnSurf)> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtElCS::Points"));
        }
        // A parallel result has no points (OCCT dereferences a null array: an access violation).
        if self.p1.len() < n as usize {
            return Err(Error::OutOfRange("Extrema_ExtElCS::Points (no point arrays)"));
        }
        Ok((self.p1[n as usize - 1], self.p2[n as usize - 1]))
    }
}

/// The smallest of Extrema_ExtElC's SquareDistance(1..NbExt) (1 when parallel).
fn extrem_min_sq(e: &ExtElC) -> f64 {
    if e.parallel {
        return e.par_sq;
    }
    let mut d = e.sq[0];
    for &x in &e.sq[1..] {
        if x < d {
            d = x;
        }
    }
    d
}
