//! IntSurf_Quadric (copied from occt-intss, which depends on this crate): an elementary surface (plane, cylinder, sphere, cone, torus) with the
//! implicit-function queries the intersection algorithms use (signed distance, gradient, normal, parameters).


use occt_geom::SurfaceType;
use occt_gp::{elclib, elslib, Ax3, Cone, Cylinder, Dir, Lin, Pln, Pnt, Sphere, Torus, Vec3, XYZ};

/// gp::Resolution()
const RESOLUTION: f64 = occt_gp::precision::REAL_SMALL;

/// IntSurf_Quadric.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quadric {
    ax3: Ax3,
    lin: Lin,
    typ: SurfaceType,
    prm1: f64,
    prm2: f64,
    prm3: f64,
    prm4: f64,
    ax3direc: bool,
}

impl Default for Quadric {
    /// IntSurf_Quadric(): GeomAbs_OtherSurface.
    fn default() -> Self {
        Quadric {
            ax3: Ax3::default(),
            lin: Lin::default(),
            typ: SurfaceType::OtherSurface,
            prm1: 0.0,
            prm2: 0.0,
            prm3: 0.0,
            prm4: 0.0,
            ax3direc: false,
        }
    }
}

/// The cone's test before gp_Vec::Normalize (squared magnitude against gp::Resolution()^2).
fn normalize_or_zero(v: &mut Vec3) {
    if v.square_magnitude() > RESOLUTION * RESOLUTION {
        let d = v.magnitude();
        v.divide(d);
    } else {
        v.set_coord(0.0, 0.0, 0.0);
    }
}

/// The cylinder / sphere / torus gradient: the vector divided by its magnitude, zero at or below 1e-14.
#[inline]
fn unit_or_zero(xyz: XYZ) -> Vec3 {
    let mut grad = Vec3(xyz);
    let n = grad.magnitude();
    if n > 1e-14 {
        grad.divide(n);
    } else {
        grad.set_coord(0.0, 0.0, 0.0);
    }
    grad
}

impl Quadric {
    pub fn from_plane(p: &Pln) -> Quadric {
        let mut q = Quadric::default();
        q.set_plane(p);
        q
    }
    pub fn from_cylinder(c: &Cylinder) -> Quadric {
        let mut q = Quadric::default();
        q.set_cylinder(c);
        q
    }
    pub fn from_sphere(s: &Sphere) -> Quadric {
        let mut q = Quadric::default();
        q.set_sphere(s);
        q
    }
    pub fn from_cone(c: &Cone) -> Quadric {
        let mut q = Quadric::default();
        q.set_cone(c);
        q
    }
    pub fn from_torus(t: &Torus) -> Quadric {
        let mut q = Quadric::default();
        q.set_torus(t);
        q
    }

    /// SetValue(gp_Pln). Leaves `lin` as it was (OCCT does too; no query of a plane reads it).
    pub fn set_plane(&mut self, p: &Pln) {
        self.typ = SurfaceType::Plane;
        self.ax3 = *p.position();
        self.ax3direc = self.ax3.direct();
        let (a, b, c, d) = p.coefficients();
        self.prm1 = a;
        self.prm2 = b;
        self.prm3 = c;
        self.prm4 = d;
    }
    pub fn set_cylinder(&mut self, c: &Cylinder) {
        self.typ = SurfaceType::Cylinder;
        self.ax3 = *c.position();
        self.ax3direc = self.ax3.direct();
        self.lin.set_position(*self.ax3.axis());
        self.prm1 = c.radius();
        self.prm2 = 0.0;
        self.prm3 = 0.0;
        self.prm4 = 0.0;
    }
    pub fn set_sphere(&mut self, s: &Sphere) {
        self.typ = SurfaceType::Sphere;
        self.ax3 = *s.position();
        self.ax3direc = self.ax3.direct();
        self.lin.set_position(*self.ax3.axis());
        self.prm1 = s.radius();
        self.prm2 = 0.0;
        self.prm3 = 0.0;
        self.prm4 = 0.0;
    }
    pub fn set_cone(&mut self, c: &Cone) {
        self.typ = SurfaceType::Cone;
        self.ax3 = *c.position();
        self.ax3direc = self.ax3.direct();
        self.lin.set_position(*self.ax3.axis());
        self.prm1 = c.ref_radius();
        self.prm2 = c.semi_angle();
        self.prm3 = occt_libm::cos(self.prm2);
        self.prm4 = 0.0;
    }
    pub fn set_torus(&mut self, t: &Torus) {
        self.typ = SurfaceType::Torus;
        self.ax3 = *t.position();
        self.ax3direc = self.ax3.direct();
        self.lin.set_position(*self.ax3.axis());
        self.prm1 = t.major_radius();
        self.prm2 = t.minor_radius();
        self.prm3 = 0.0;
        self.prm4 = 0.0;
    }

    /// The torus code shared by Distance, Gradient, ValAndGrad and Normale: (OZ, PT) with PT the point of the
    /// major circle in P's meridian half-plane (the X direction when P projects onto the centre).
    #[inline]
    fn torus_pt(&self, p: &Pnt) -> (Vec3, Pnt) {
        let o = *self.ax3.location();
        let oz = Vec3::from_dir(self.ax3.direction());
        let pp = p.translated(&oz.multiplied(-(Vec3::from_points(&o, p).dot(&oz))));
        let dopp = if o.square_distance(&pp) < 1e-14 {
            *self.ax3.x_direction()
        } else {
            // gp_Dir(gp_Vec(O, Pp)): the square distance is >= 1e-14, so this cannot fail.
            Dir::from_vec(Vec3::from_points(&o, &pp)).unwrap_or(*self.ax3.x_direction())
        };
        let pt = Pnt(o.xyz() + dopp.xyz() * self.prm1);
        (oz, pt)
    }

    fn cylinder_foot(&self, p: &Pnt) -> XYZ {
        let mut pp = self.lin.location().xyz();
        pp += elclib::parameter_lin(&self.lin, p) * self.lin.direction().xyz();
        pp
    }

    /// Distance(P): the signed distance (plane: the plane equation; cone: divided by cos of the semi-angle).
    pub fn distance(&self, p: &Pnt) -> f64 {
        match self.typ {
            SurfaceType::Plane => self.prm1 * p.x() + self.prm2 * p.y() + self.prm3 * p.z() + self.prm4,
            SurfaceType::Cylinder => self.lin.distance(p) - self.prm1,
            SurfaceType::Sphere => self.lin.location().distance(p) - self.prm1,
            SurfaceType::Cone => {
                let dist = self.lin.distance(p);
                let (u, v) = elslib::cone_parameters(&self.ax3, self.prm1, self.prm2, p);
                let pp = elslib::cone_value(u, v, &self.ax3, self.prm1, self.prm2);
                let distp = self.lin.distance(&pp);
                (dist - distp) / self.prm3
            }
            SurfaceType::Torus => {
                let (_, pt) = self.torus_pt(p);
                p.distance(&pt) - self.prm2
            }
            _ => 0.0,
        }
    }

    /// Gradient(P).
    pub fn gradient(&self, p: &Pnt) -> Vec3 {
        match self.typ {
            SurfaceType::Plane => Vec3::new(self.prm1, self.prm2, self.prm3),
            SurfaceType::Cylinder => unit_or_zero(p.xyz() - self.cylinder_foot(p)),
            SurfaceType::Sphere => unit_or_zero(p.xyz() - self.lin.location().xyz()),
            SurfaceType::Cone => {
                let (u, v) = elslib::cone_parameters(&self.ax3, self.prm1, self.prm2, p);
                let (_, d1u, d1v) = elslib::cone_d1(u, v, &self.ax3, self.prm1, self.prm2);
                let mut grad = d1u.crossed(&d1v);
                if !self.ax3direc {
                    grad.reverse();
                }
                normalize_or_zero(&mut grad);
                grad
            }
            SurfaceType::Torus => {
                let (_, pt) = self.torus_pt(p);
                unit_or_zero(p.xyz() - pt.xyz())
            }
            _ => Vec3::default(),
        }
    }

    /// ValAndGrad(P) -> (Dist, Grad).
    pub fn val_and_grad(&self, p: &Pnt) -> (f64, Vec3) {
        match self.typ {
            SurfaceType::Plane => (
                self.prm1 * p.x() + self.prm2 * p.y() + self.prm3 * p.z() + self.prm4,
                Vec3::new(self.prm1, self.prm2, self.prm3),
            ),
            SurfaceType::Cylinder => {
                let dist = self.lin.distance(p) - self.prm1;
                (dist, unit_or_zero(p.xyz() - self.cylinder_foot(p)))
            }
            SurfaceType::Sphere => {
                let dist = self.lin.location().distance(p) - self.prm1;
                (dist, unit_or_zero(p.xyz() - self.lin.location().xyz()))
            }
            SurfaceType::Cone => {
                let dist = self.lin.distance(p);
                let (u, v) = elslib::cone_parameters(&self.ax3, self.prm1, self.prm2, p);
                let (pp, d1u, d1v) = elslib::cone_d1(u, v, &self.ax3, self.prm1, self.prm2);
                let distp = self.lin.distance(&pp);
                let dist = (dist - distp) / self.prm3;
                let mut grad = d1u.crossed(&d1v);
                if !self.ax3direc {
                    grad.reverse();
                }
                normalize_or_zero(&mut grad);
                (dist, grad)
            }
            SurfaceType::Torus => {
                let (_, pt) = self.torus_pt(p);
                let dist = p.distance(&pt) - self.prm2;
                (dist, unit_or_zero(p.xyz() - pt.xyz()))
            }
            // OCCT leaves Dist and Grad untouched for another type.
            _ => (0.0, Vec3::default()),
        }
    }

}
