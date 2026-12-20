//! Extrema_ExtPElC (ModelingData/TKGeomBase/Extrema/Extrema_ExtPElC.cxx): extrema of the distance between a point and
//! an elementary curve (line, circle, ellipse, hyperbola, parabola), in closed form or with OCCT's polynomial and
//! trigonometric root finders.

use std::f64::consts::PI;

use occt_gp::{elclib, gp, precision, Circ, Dir, Elips, Hypr, Lin, Parab, Pnt, Vec3};
use occt_math::{DirectPolynomialRoots, TrigonometricFunctionRoots};

use crate::pon::POnCurv;
use crate::{Error, Result};

/// Extrema_ExtPElC: up to 4 extrema.
#[derive(Clone, Debug, Default)]
pub struct ExtPElC {
    done: bool,
    nb_ext: usize,
    sq_dist: [f64; 4],
    is_min: [bool; 4],
    point: [POnCurv; 4],
}

/// gp_Vec(gp_Dir) of an axis direction.
#[inline]
fn v(d: &Dir) -> Vec3 {
    Vec3::from_dir(d)
}

/// The projection of P on the plane through O normal to Axe (`P.Translated(Axe * -(OP . Axe))`).
#[inline]
fn project_on_plane(p: &Pnt, o: &Pnt, axe: &Vec3) -> Pnt {
    let trsl = axe.multiplied(-(Vec3::from_points(o, p).dot(axe)));
    p.translated(&trsl)
}

impl ExtPElC {
    pub fn new() -> ExtPElC {
        ExtPElC { sq_dist: [f64::MAX; 4], ..Default::default() }
    }

    /// Perform(P, gp_Lin, Tol, Uinf, Usup)
    pub fn perform_lin(&mut self, p: &Pnt, l: &Lin, tol: f64, uinf: f64, usup: f64) {
        self.done = false;
        self.nb_ext = 0;
        let v1 = v(l.direction());
        let or = *l.location();
        let vv = Vec3::from_points(&or, p);
        let my_dist = v1.dot(&vv);
        if my_dist >= uinf - tol && my_dist <= usup + tol {
            let my_p = or.translated(&v1.multiplied(my_dist));
            self.sq_dist[0] = p.square_distance(&my_p);
            self.point[0] = POnCurv::new(my_dist, my_p);
            self.is_min[0] = true;
            self.nb_ext = 1;
            self.done = true;
        }
    }

    /// Perform(P, gp_Circ, Tol, Uinf, Usup)
    pub fn perform_circ(&mut self, p: &Pnt, c: &Circ, tol: f64, uinf: f64, usup: f64) -> Result<()> {
        self.done = false;
        self.nb_ext = 0;
        let o = *c.location();
        let axe = v(c.axis().direction());
        let pp = project_on_plane(p, &o, &axe);
        let opp = Vec3::from_points(&o, &pp);
        if opp.magnitude() < tol {
            return Ok(());
        }
        // gp_Dir::AngleWithRef(gp_Dir(OPp), gp_Dir(Axe)): the vectors are converted (normalized) to gp_Dir.
        let mut usol = [0.0f64; 2];
        usol[0] = c.x_axis().direction().angle_with_ref(&Dir::from_vec(opp)?, &Dir::from_vec(axe)?);
        let ang_tol = precision::angular();
        if usol[0] + PI < ang_tol {
            usol[0] = -PI;
        } else if usol[0] - PI > -ang_tol {
            usol[0] = PI;
        }
        usol[1] = usol[0] + PI;

        let ar = c.radius();
        let mut tolu = precision::infinite();
        if ar > gp::resolution() {
            tolu = tol / ar;
        }
        // AdjustPeriodic writes both U1 (myuinf) and U2: the second call sees the first's myuinf.
        let (myuinf, u0) = elclib::adjust_periodic(uinf, uinf + 2.0 * PI, tolu, uinf, usol[0]);
        usol[0] = u0;
        let (_, u1) = elclib::adjust_periodic(uinf, uinf + 2.0 * PI, tolu, myuinf, usol[1]);
        usol[1] = u1;
        if (usol[0] - 2.0 * PI - uinf) < tolu && (usol[0] - 2.0 * PI - uinf) > -tolu {
            usol[0] = uinf;
        }
        if (usol[1] - 2.0 * PI - uinf) < tolu && (usol[1] - 2.0 * PI - uinf) > -tolu {
            usol[1] = uinf;
        }
        for (no_sol, &us) in usol.iter().enumerate() {
            if (uinf - us) < tolu && (us - usup) < tolu {
                let cu = elclib::value_circ(us, c);
                self.sq_dist[self.nb_ext] = cu.square_distance(p);
                self.is_min[self.nb_ext] = no_sol == 0;
                self.point[self.nb_ext] = POnCurv::new(us, cu);
                self.nb_ext += 1;
            }
        }
        self.done = true;
        Ok(())
    }

    /// Perform(P, gp_Elips, Tol, Uinf, Usup)
    pub fn perform_elips(&mut self, p: &Pnt, c: &Elips, tol: f64, uinf: f64, usup: f64) -> Result<()> {
        self.done = false;
        self.nb_ext = 0;
        let o = *c.location();
        let axe = v(c.axis().direction());
        let pp = project_on_plane(p, &o, &axe);
        let a = c.major_radius();
        let b = c.minor_radius();
        let opp = Vec3::from_points(&o, &pp);
        let opp_magn = opp.magnitude();
        if opp_magn < tol && (a - b).abs() < tol {
            return Ok(());
        }
        let x = opp.dot(&v(c.x_axis().direction()));
        let y = opp.dot(&v(c.y_axis().direction()));
        let ko2 = (b * b - a * a) / 2.0;
        let mut ko3 = -b * y;
        let ko4 = a * x;
        if ko3.abs() < 1.0e-16 * ko2.abs().max(ko3.abs()) {
            ko3 = 0.0;
        }
        let sol = TrigonometricFunctionRoots::new(0.0, ko2, ko3, ko4, 0.0, uinf, usup);
        if !sol.is_done() {
            return Ok(());
        }
        let nb_sol = sol.nb_solutions()?;
        for no_sol in 1..=nb_sol {
            let us = sol.value(no_sol)?;
            let cu = elclib::value_elips(us, c);
            self.sq_dist[self.nb_ext] = cu.square_distance(p);
            self.point[self.nb_ext] = POnCurv::new(us, cu);
            let cu2 = elclib::value_elips(us + 0.1, c);
            self.is_min[self.nb_ext] = self.sq_dist[self.nb_ext] < cu2.square_distance(p);
            self.nb_ext += 1;
        }
        self.done = true;
        Ok(())
    }

    /// Perform(P, gp_Hypr, Tol, Uinf, Usup)
    pub fn perform_hypr(&mut self, p: &Pnt, c: &Hypr, tol: f64, uinf: f64, usup: f64) -> Result<()> {
        self.done = false;
        self.nb_ext = 0;
        let o = *c.location();
        let axe = v(c.axis().direction());
        let pp = project_on_plane(p, &o, &axe);
        let tol2 = tol * tol;
        let r = c.major_radius();
        let rr = c.minor_radius();
        let opp = Vec3::from_points(&o, &pp);
        let x = opp.dot(&v(c.x_axis().direction()));
        let y = opp.dot(&v(c.y_axis().direction()));
        let c1 = (r * r + rr * rr) / 4.0;
        let sol = DirectPolynomialRoots::quartic(c1, -(x * r + y * rr) / 2.0, 0.0, (x * r - y * rr) / 2.0, -c1);
        if !sol.is_done() {
            return Ok(());
        }
        let nb_sol = sol.nb_solutions();
        let mut tb_ext = [Pnt::default(); 4];
        for no_sol in 1..=nb_sol {
            let vs = sol.value(no_sol)?;
            if vs > 0.0 {
                let us = vs.ln();
                if us >= uinf && us <= usup {
                    let cu = elclib::value_hypr(us, c);
                    let deja = tb_ext[..self.nb_ext].iter().any(|t| t.square_distance(&cu) < tol2);
                    if !deja {
                        let n = self.nb_ext;
                        tb_ext[n] = cu;
                        self.sq_dist[n] = cu.square_distance(p);
                        self.is_min[n] = self.sq_dist[n] < p.square_distance(&elclib::value_hypr(us + 1.0, c));
                        self.point[n] = POnCurv::new(us, cu);
                        self.nb_ext += 1;
                    }
                }
            }
        }
        self.done = true;
        Ok(())
    }

    /// Perform(P, gp_Parab, Tol, Uinf, Usup) (Tol is unused, as in OCCT).
    pub fn perform_parab(&mut self, p: &Pnt, c: &Parab, _tol: f64, uinf: f64, usup: f64) -> Result<()> {
        self.done = false;
        self.nb_ext = 0;
        let o = *c.location();
        let axe = v(c.axis().direction());
        let pp = project_on_plane(p, &o, &axe);
        let f = c.focal();
        let opp = Vec3::from_points(&o, &pp);
        let x = opp.dot(&v(c.x_axis().direction()));
        let y = opp.dot(&v(c.y_axis().direction()));
        let sol = DirectPolynomialRoots::cubic(1.0 / (4.0 * f), 0.0, 2.0 * f - x, -2.0 * f * y);
        if !sol.is_done() {
            return Ok(());
        }
        let nb_sol = sol.nb_solutions();
        let mut tb_ext = [Pnt::default(); 3];
        for no_sol in 1..=nb_sol {
            let us = sol.value(no_sol)?;
            if us >= uinf && us <= usup {
                let cu = elclib::value_parab(us, c);
                let deja = tb_ext[..self.nb_ext].iter().any(|t| t.square_distance(&cu) < precision::square_confusion());
                if !deja {
                    let n = self.nb_ext;
                    tb_ext[n] = cu;
                    self.sq_dist[n] = cu.square_distance(p);
                    self.is_min[n] = self.sq_dist[n] < p.square_distance(&elclib::value_parab(us + 1.0, c));
                    self.point[n] = POnCurv::new(us, cu);
                    self.nb_ext += 1;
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
            return Err(Error::NotDone("Extrema_ExtPElC::NbExt"));
        }
        Ok(self.nb_ext as i32)
    }
    fn check(&self, n: i32) -> Result<usize> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPElC"));
        }
        Ok(n as usize - 1)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        Ok(self.sq_dist[self.check(n)?])
    }
    pub fn is_min(&self, n: i32) -> Result<bool> {
        Ok(self.is_min[self.check(n)?])
    }
    pub fn point(&self, n: i32) -> Result<POnCurv> {
        Ok(self.point[self.check(n)?])
    }
}
