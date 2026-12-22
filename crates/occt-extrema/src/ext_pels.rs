//! Extrema_ExtPElS (ModelingData/TKGeomBase/Extrema/Extrema_ExtPElS.cxx): extrema of the distance between a point and
//! an elementary surface (plane, cylinder, cone, sphere, torus), in closed form.

use std::f64::consts::PI;

use occt_gp::{elslib, Cone, Cylinder, Dir, Pln, Pnt, Sphere, Torus, Vec3};
use occt_math::epsilon;

use crate::pon::POnSurf;
use crate::{Error, Result};

/// ExtPElS_MyEps = Epsilon(2 * M_PI)
#[inline]
fn my_eps() -> f64 {
    epsilon(2.0 * PI)
}

/// Extrema_ExtPElS: up to 4 extrema.
#[derive(Clone, Debug, Default)]
pub struct ExtPElS {
    done: bool,
    nb_ext: usize,
    sq_dist: [f64; 4],
    point: [POnSurf; 4],
}

impl ExtPElS {
    pub fn new() -> ExtPElS {
        ExtPElS { sq_dist: [f64::MAX; 4], ..Default::default() }
    }

    /// Perform(P, gp_Cylinder, Tol)
    pub fn perform_cylinder(&mut self, p: &Pnt, s: &Cylinder, tol: f64) -> Result<()> {
        self.done = false;
        self.nb_ext = 0;
        let pos = s.position();
        let o = *pos.location();
        let oz = Vec3::from_dir(pos.direction());
        let v = Vec3::from_points(&o, p).dot(&oz);
        let pp = p.translated(&oz.multiplied(-v));
        let opp = Vec3::from_points(&o, &pp);
        if opp.magnitude() < tol {
            return Ok(());
        }
        let my_z = Vec3::from_dir(&pos.x_direction().crossed(pos.y_direction())?);
        let mut u1 = Vec3::from_dir(pos.x_direction()).angle_with_ref(&opp, &my_z)?;
        if u1 > -my_eps() && u1 < my_eps() {
            u1 = 0.0;
        }
        let u2 = u1 + PI;
        if u1 < 0.0 {
            u1 += 2.0 * PI;
        }
        let ps = elslib::value_cylinder(u1, v, s);
        self.sq_dist[0] = ps.square_distance(p);
        self.point[0] = POnSurf::new(u1, v, ps);
        let ps = elslib::value_cylinder(u2, v, s);
        self.sq_dist[1] = ps.square_distance(p);
        self.point[1] = POnSurf::new(u2, v, ps);
        self.nb_ext = 2;
        self.done = true;
        Ok(())
    }

    /// Perform(P, gp_Cone, Tol)
    pub fn perform_cone(&mut self, p: &Pnt, s: &Cone, tol: f64) -> Result<()> {
        self.done = false;
        self.nb_ext = 0;
        let m = s.apex();
        let pos = s.position();
        let o = *pos.location();
        let mut a = s.semi_angle();
        let oz = Vec3::from_dir(pos.direction());
        let my_z = Vec3::from_dir(&pos.x_direction().crossed(pos.y_direction())?);
        let mp = Vec3::from_points(&m, p);
        let l2 = mp.square_magnitude();
        let vm = -(s.ref_radius() / occt_libm::sin(a));
        if l2 < tol * tol {
            self.sq_dist[0] = l2;
            self.point[0] = POnSurf::new(0.0, vm, m);
            self.nb_ext = 1;
            self.done = true;
            return Ok(());
        }
        let dir_z = if m.square_distance(&o) < tol * tol {
            if a < 0.0 {
                -oz
            } else {
                oz
            }
        } else {
            Vec3::from_points(&m, &o)
        };
        let zp = Vec3::from_points(&o, p).dot(&oz);
        let pp = p.translated(&oz.multiplied(-zp));
        let opp = Vec3::from_points(&o, &pp);
        if opp.square_magnitude() < tol * tol {
            return Ok(());
        }
        let same = dir_z.dot(&mp) >= 0.0;
        let mut u1 = Vec3::from_dir(pos.x_direction()).angle_with_ref(&opp, &my_z)?;
        if u1 > -my_eps() && u1 < my_eps() {
            u1 = 0.0;
        }
        if !same {
            u1 += PI;
        }
        let mut u2 = u1 + PI;
        if u1 < 0.0 {
            u1 += 2.0 * PI;
        }
        if u2 > 2.0 * PI {
            u2 -= 2.0 * PI;
        }
        let mut b = mp.angle(&dir_z)?;
        a = a.abs();
        let l = l2.sqrt();
        let (mut v1, mut v2);
        if !same {
            b = PI - b;
            v1 = -l * occt_libm::cos(b - a);
            v2 = -l * occt_libm::cos(b + a);
        } else {
            v1 = l * occt_libm::cos(b - a);
            v2 = l * occt_libm::cos(b + a);
        }
        let sense = oz.dot(&Vec3::from_dir(&Dir::from_vec(dir_z)?));
        v1 *= sense;
        v2 *= sense;
        v1 += vm;
        v2 += vm;
        let ps = elslib::value_cone(u1, v1, s);
        self.sq_dist[0] = ps.square_distance(p);
        self.point[0] = POnSurf::new(u1, v1, ps);
        let ps = elslib::value_cone(u2, v2, s);
        self.sq_dist[1] = ps.square_distance(p);
        self.point[1] = POnSurf::new(u2, v2, ps);
        self.nb_ext = 2;
        self.done = true;
        Ok(())
    }

    /// Perform(P, gp_Sphere, Tol)
    pub fn perform_sphere(&mut self, p: &Pnt, s: &Sphere, tol: f64) -> Result<()> {
        self.done = false;
        self.nb_ext = 0;
        let pos = s.position();
        let op = Vec3::from_points(pos.location(), p);
        if op.square_magnitude() < tol * tol {
            return Ok(());
        }
        let o = *pos.location();
        let oz = Vec3::from_dir(pos.direction());
        let zp = op.dot(&oz);
        let pp = p.translated(&oz.multiplied(-zp));
        let opp = Vec3::from_points(&o, &pp);
        let (mut u1, u2, mut v);
        if opp.square_magnitude() < tol * tol {
            u1 = 0.0;
            u2 = 0.0;
            v = if zp < 0.0 { -PI / 2.0 } else { PI / 2.0 };
        } else {
            let my_z = Vec3::from_dir(&pos.x_direction().crossed(pos.y_direction())?);
            u1 = Vec3::from_dir(pos.x_direction()).angle_with_ref(&opp, &my_z)?;
            if u1 > -my_eps() && u1 < my_eps() {
                u1 = 0.0;
            }
            u2 = u1 + PI;
            if u1 < 0.0 {
                u1 += 2.0 * PI;
            }
            v = op.angle(&opp)?;
            if zp < 0.0 {
                v = -v;
            }
        }
        let ps = elslib::value_sphere(u1, v, s);
        self.sq_dist[0] = ps.square_distance(p);
        self.point[0] = POnSurf::new(u1, v, ps);
        let ps = elslib::value_sphere(u2, -v, s);
        self.sq_dist[1] = ps.square_distance(p);
        self.point[1] = POnSurf::new(u2, -v, ps);
        self.nb_ext = 2;
        self.done = true;
        Ok(())
    }

    /// Perform(P, gp_Torus, Tol)
    pub fn perform_torus(&mut self, p: &Pnt, s: &Torus, tol: f64) -> Result<()> {
        let tol2 = tol * tol;
        self.done = false;
        self.nb_ext = 0;
        let pos = s.position();
        let o = *pos.location();
        let oz = Vec3::from_dir(pos.direction());
        let pp = p.translated(&oz.multiplied(-(Vec3::from_points(&o, p).dot(&Vec3::from_dir(pos.direction())))));
        let mut opp = Vec3::from_points(&o, &pp);
        let r2 = opp.square_magnitude();
        if r2 < tol2 {
            return Ok(());
        }
        let my_z = Vec3::from_dir(&pos.x_direction().crossed(pos.y_direction())?);
        let mut u1 = Vec3::from_dir(pos.x_direction()).angle_with_ref(&opp, &my_z)?;
        if u1 > -my_eps() && u1 < my_eps() {
            u1 = 0.0;
        }
        let u2 = u1 + PI;
        if u1 < 0.0 {
            u1 += 2.0 * PI;
        }
        let r = r2.sqrt();
        let oo1 = opp.divided(r).multiplied(s.major_radius());
        let oo2 = oo1.multiplied(-1.0);
        let o1 = o.translated(&oo1);
        let o2 = o.translated(&oo2);
        if o1.square_distance(p) < tol2 || o2.square_distance(p) < tol2 {
            return Ok(());
        }
        let mut v1 = opp.angle_with_ref(&Vec3::from_points(&o1, p), &opp.crossed(&oz))?;
        if v1 > -my_eps() && v1 < my_eps() {
            v1 = 0.0;
        }
        opp.reverse();
        let mut v2 = opp.angle_with_ref(&Vec3::from_points(p, &o2), &opp.crossed(&oz))?;
        if v2 > -my_eps() && v2 < my_eps() {
            v2 = 0.0;
        }
        if v1 < 0.0 {
            v1 += 2.0 * PI;
        }
        if v2 < 0.0 {
            v2 += 2.0 * PI;
        }
        let pts = [(u1, v1), (u1, v1 + PI), (u2, v2), (u2, v2 + PI)];
        for (i, (u, v)) in pts.into_iter().enumerate() {
            let ps = elslib::value_torus(u, v, s);
            self.sq_dist[i] = ps.square_distance(p);
            self.point[i] = POnSurf::new(u, v, ps);
        }
        self.nb_ext = 4;
        self.done = true;
        Ok(())
    }

    /// Perform(P, gp_Pln, Tol) (Tol unused)
    pub fn perform_plane(&mut self, p: &Pnt, s: &Pln, _tol: f64) {
        self.done = false;
        self.nb_ext = 0;
        let o = *s.location();
        let oz = Vec3::from_dir(s.axis().direction());
        let v = Vec3::from_points(&o, p).dot(&oz);
        let pp = p.translated(&oz.multiplied(-v));
        let (u, v) = elslib::parameters_pln(s, p);
        self.sq_dist[0] = pp.square_distance(p);
        self.point[0] = POnSurf::new(u, v, pp);
        self.nb_ext = 1;
        self.done = true;
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_ExtPElS::NbExt"));
        }
        Ok(self.nb_ext as i32)
    }
    fn check(&self, n: i32) -> Result<usize> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_ExtPElS"));
        }
        Ok(n as usize - 1)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        Ok(self.sq_dist[self.check(n)?])
    }
    pub fn point(&self, n: i32) -> Result<POnSurf> {
        Ok(self.point[self.check(n)?])
    }
}
