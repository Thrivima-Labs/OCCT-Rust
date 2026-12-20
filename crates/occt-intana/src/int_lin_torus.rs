//! IntAna_IntLinTorus (IntAna_IntLinTorus.hxx/.lxx/.cxx): line / torus, a quartic in the line parameter. Roots
//! whose point is not on the torus (squared distance > 1e-10 after projection) are dropped; if all are dropped the
//! result is not done.

use crate::error::{Error, Result};
use occt_gp::{elclib, elslib, Lin, Pnt, Torus, Trsf, Vec3};
use occt_math::poly::DirectPolynomialRoots;

/// IntAna_IntLinTorus
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntLinTorus {
    done: bool,
    nbpt: i32,
    the_point: [Pnt; 4],
    the_param: [f64; 4],
    the_fi: [f64; 4],
    the_theta: [f64; 4],
}

impl Default for IntLinTorus {
    fn default() -> Self {
        IntLinTorus {
            done: false,
            nbpt: 0,
            the_point: [Pnt::default(); 4],
            the_param: [0.0; 4],
            the_fi: [0.0; 4],
            the_theta: [0.0; 4],
        }
    }
}

impl IntLinTorus {
    /// IntAna_IntLinTorus(L, T)
    pub fn new(l: &Lin, t: &Torus) -> IntLinTorus {
        let mut s = IntLinTorus::default();
        s.perform(l, t);
        s
    }
    /// Perform(L, T)
    pub fn perform(&mut self, l: &Lin, t: &Torus) {
        let pl = *l.location();
        let mut dl = *l.direction();
        // Re-parametrise the line from the point nearest to the torus centre.
        let tor_loc = *t.location();
        let param_of_new_pl = Vec3::from_points(&pl, &tor_loc).dot(&Vec3(dl.xyz()));
        let mut new_pl = Pnt(pl.xyz() + dl.xyz() * param_of_new_pl);
        let mut trsf = Trsf::default();
        trsf.set_transformation_to(t.position());
        new_pl.transform(&trsf);
        dl.transform(&trsf);

        let (x1, y1, z1) = (dl.x(), dl.y(), dl.z());
        let (x0, y0, z0) = (new_pl.x(), new_pl.y(), new_pl.z());
        let r = t.major_radius();
        let r2 = r * r;
        let rr = t.minor_radius();
        let rr2 = rr * rr;

        let a = x1 * x1 + y1 * y1 + z1 * z1;
        let b = 2.0 * (x1 * x0 + y1 * y0 + z1 * z0);
        let c = x0 * x0 + y0 * y0 + z0 * z0 - (r2 + rr2);

        let a4 = a * a;
        let a3 = 2.0 * a * b;
        let a2 = 2.0 * a * c + 4.0 * r2 * z1 * z1 + b * b;
        let a1 = 2.0 * b * c + 8.0 * r2 * z1 * z0;
        let a0 = c * c + 4.0 * r2 * (z0 * z0 - rr2);

        let mdpr = DirectPolynomialRoots::quartic(a4, a3, a2, a1, a0);
        if mdpr.is_done() {
            let mut nbsolvalid = 0usize;
            let n = mdpr.nb_solutions();
            let mut nb_bad_sol = 0;
            for &root in mdpr.roots() {
                let t_ = root + param_of_new_pl;
                let p_sol_l = elclib::value_lin(t_, l);
                let (u, v) = elslib::parameters_torus(t, &p_sol_l);
                let p_sol_t = elslib::value_torus(u, v, t);
                if p_sol_t.square_distance(&p_sol_l) > 0.0000000001 {
                    nb_bad_sol += 1;
                } else {
                    self.the_param[nbsolvalid] = t_;
                    self.the_fi[nbsolvalid] = u;
                    self.the_theta[nbsolvalid] = v;
                    self.the_point[nbsolvalid] = p_sol_l;
                    nbsolvalid += 1;
                }
            }
            if n > 0 && nbsolvalid == 0 && nb_bad_sol == n {
                self.nbpt = 0;
                self.done = false;
            } else {
                self.nbpt = nbsolvalid as i32;
                self.done = true;
            }
        } else {
            self.nbpt = 0;
            self.done = false;
        }
    }
    /// IsDone()
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// NbPoints()
    #[inline]
    pub fn nb_points(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(self.nbpt)
    }
    fn index(&self, i: i32) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone);
        }
        if i <= 0 || i > self.nbpt {
            return Err(Error::OutOfRange);
        }
        Ok((i - 1) as usize)
    }
    /// Value(Index)
    #[inline]
    pub fn value(&self, i: i32) -> Result<&Pnt> {
        Ok(&self.the_point[self.index(i)?])
    }
    /// ParamOnLine(Index)
    #[inline]
    pub fn param_on_line(&self, i: i32) -> Result<f64> {
        Ok(self.the_param[self.index(i)?])
    }
    /// ParamOnTorus(Index) -> (FI, THETA)
    #[inline]
    pub fn param_on_torus(&self, i: i32) -> Result<(f64, f64)> {
        let k = self.index(i)?;
        Ok((self.the_fi[k], self.the_theta[k]))
    }
}
