//! Port of `Contap_ContAna.{hxx,lxx,cxx}`.

use crate::{Error, Result};
use occt_geom::CurveType;
use occt_gp::{Ax2, Circ, Cone, Cylinder, Dir, Lin, Pnt, Sphere};
use std::f64::consts::PI;

const TOL_PETIT: f64 = 1.0e-8;

/// `Contap_ContAna`.
#[derive(Clone, Debug)]
pub struct ContAna {
    done: bool,
    nb_sol: usize,
    typ_l: CurveType,
    pt1: Pnt,
    pt2: Pnt,
    pt3: Pnt,
    pt4: Pnt,
    dir1: Dir,
    dir2: Dir,
    dir3: Dir,
    dir4: Dir,
    prm: f64,
}

impl Default for ContAna {
    fn default() -> Self {
        Self::new()
    }
}

impl ContAna {
    pub fn new() -> Self {
        let z = Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0));
        let o = Pnt::new(0.0, 0.0, 0.0);
        Self {
            done: false,
            nb_sol: 0,
            typ_l: CurveType::OtherCurve,
            pt1: o,
            pt2: o,
            pt3: o,
            pt4: o,
            dir1: z,
            dir2: z,
            dir3: z,
            dir4: z,
            prm: 0.0,
        }
    }

    #[inline] pub fn is_done(&self) -> bool { self.done }

    #[inline]
    pub fn nb_contours(&self) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone("Contap_ContAna::NbContours"));
        }
        Ok(self.nb_sol)
    }

    #[inline]
    pub fn type_contour(&self) -> Result<CurveType> {
        if !self.done {
            return Err(Error::NotDone("Contap_ContAna::TypeContour"));
        }
        Ok(self.typ_l)
    }

    pub fn circle(&self) -> Result<Circ> {
        if !self.done {
            return Err(Error::NotDone("Contap_ContAna::Circle"));
        }
        if self.typ_l != CurveType::Circle || self.nb_sol == 0 {
            return Err(Error::DomainError("Contap_ContAna::Circle"));
        }
        let ax2 = Ax2::new(self.pt1, self.dir1, self.dir2)?;
        Ok(Circ::new(ax2, self.prm)?)
    }

    pub fn line(&self, index_1based: usize) -> Result<Lin> {
        if !self.done {
            return Err(Error::NotDone("Contap_ContAna::Line"));
        }
        if self.typ_l != CurveType::Line || self.nb_sol == 0 {
            return Err(Error::DomainError("Contap_ContAna::Line"));
        }
        match index_1based {
            1 if index_1based <= self.nb_sol => Ok(Lin::new(occt_gp::Ax1::new(self.pt1, self.dir1))),
            2 if index_1based <= self.nb_sol => Ok(Lin::new(occt_gp::Ax1::new(self.pt2, self.dir2))),
            3 if index_1based <= self.nb_sol => Ok(Lin::new(occt_gp::Ax1::new(self.pt3, self.dir3))),
            4 if index_1based <= self.nb_sol => Ok(Lin::new(occt_gp::Ax1::new(self.pt4, self.dir4))),
            _ => Err(Error::OutOfRange("Contap_ContAna::Line")),
        }
    }

    pub fn perform_sphere_dir(&mut self, s: &Sphere, d: &Dir) {
        self.done = false;
        self.typ_l = CurveType::Circle;
        self.pt1 = *s.location();
        self.dir1 = *d;
        let xax = s.x_axis();
        let xdir = *xax.direction();
        if d.dot(&xdir).abs() < 0.9999999999999 {
            self.dir2 = d.crossed(&xdir).unwrap();
        } else {
            let yax = s.y_axis();
            self.dir2 = d.crossed(yax.direction()).unwrap();
        }
        self.prm = s.radius();
        self.nb_sol = 1;
        self.done = true;
    }

    pub fn perform_sphere_dir_angle(&mut self, s: &Sphere, d: &Dir, angle: f64) {
        self.done = false;
        self.typ_l = CurveType::Circle;
        self.dir1 = *d;
        let xax = s.x_axis();
        let xdir = *xax.direction();
        if d.dot(&xdir).abs() < 0.9999999999999 {
            self.dir2 = d.crossed(&xdir).unwrap();
        } else {
            let yax = s.y_axis();
            self.dir2 = d.crossed(yax.direction()).unwrap();
        }
        let alpha = if s.direct() { angle } else { -angle };
        let (sin_alpha, cos_alpha) = occt_libm::sin_cos(alpha);
        let xyz = s.location().xyz().subtracted(d.xyz().multiplied(s.radius() * sin_alpha));
        self.pt1 = Pnt::from_xyz(xyz);
        self.prm = s.radius() * cos_alpha;
        self.nb_sol = 1;
        self.done = true;
    }

    pub fn perform_sphere_eye(&mut self, s: &Sphere, eye: &Pnt) {
        self.done = false;
        let radius = s.radius();
        let dist = eye.distance(s.location());
        if dist <= radius {
            self.nb_sol = 0;
        } else {
            self.prm = radius * (1.0 - radius * radius / (dist * dist)).sqrt();
            if self.prm < TOL_PETIT {
                self.nb_sol = 0;
            } else {
                let locxyz = s.location().xyz();
                self.dir1 = Dir::from_xyz(eye.xyz().subtracted(locxyz)).unwrap();
                self.pt1 = Pnt::from_xyz(locxyz.added(self.dir1.xyz().multiplied(radius * radius / dist)));
                let xax = s.x_axis();
                let xdir = *xax.direction();
                if self.dir1.dot(&xdir).abs() < 0.9999999999999 {
                    self.dir2 = self.dir1.crossed(&xdir).unwrap();
                } else {
                    let yax = s.y_axis();
                    self.dir2 = self.dir1.crossed(yax.direction()).unwrap();
                }
                self.nb_sol = 1;
                self.typ_l = CurveType::Circle;
            }
        }
        self.done = true;
    }

    pub fn perform_cylinder_dir(&mut self, c: &Cylinder, d: &Dir) {
        self.done = false;
        let mut normale = c.position().direction().xyz().crossed(d.xyz());
        if normale.modulus() <= 1e-15 {
            self.nb_sol = 0;
        } else {
            let _ = normale.normalize();
            self.typ_l = CurveType::Line;
            self.dir1 = *c.position().direction();
            self.dir2 = self.dir1;
            self.pt1 = Pnt::from_xyz(c.location().xyz().added(normale.multiplied(c.radius())));
            self.pt2 = Pnt::from_xyz(c.location().xyz().subtracted(normale.multiplied(c.radius())));
            self.nb_sol = 2;
        }
        self.done = true;
    }

    pub fn perform_cylinder_dir_angle(&mut self, c: &Cylinder, d: &Dir, angle: f64) {
        self.done = false;
        let mut coefcos = d.dot(c.position().x_direction());
        let mut coefsin = d.dot(c.position().y_direction());
        let coefcst = occt_libm::cos(PI * 0.5 + angle);
        let norm1 = coefcos * coefcos + coefsin * coefsin;
        let norm2 = norm1.sqrt();
        if coefcst.abs() < norm2 {
            self.typ_l = CurveType::Line;
            self.nb_sol = 2;
            self.dir1 = *c.position().direction();
            self.dir2 = self.dir1;
            if !c.direct() {
                coefcos = -coefcos;
                coefsin = -coefsin;
            }
            self.prm = (norm1 - coefcst * coefcst).sqrt();
            let cost0 = (coefcos * coefcst - coefsin * self.prm) / norm1;
            let cost1 = (coefcos * coefcst + coefsin * self.prm) / norm1;
            let sint0 = (coefcos * self.prm + coefsin * coefcst) / norm1;
            let sint1 = (-coefcos * self.prm + coefsin * coefcst) / norm1;
            let xdir = c.position().x_direction().xyz();
            let ydir = c.position().y_direction().xyz();
            let d0 = xdir.multiplied(cost0).added(ydir.multiplied(sint0)).multiplied(c.radius());
            let d1 = xdir.multiplied(cost1).added(ydir.multiplied(sint1)).multiplied(c.radius());
            self.pt1 = Pnt::from_xyz(c.location().xyz().added(d0));
            self.pt2 = Pnt::from_xyz(c.location().xyz().added(d1));
        } else {
            self.nb_sol = 0;
        }
        self.done = true;
    }

    pub fn perform_cylinder_eye(&mut self, c: &Cylinder, eye: &Pnt) {
        self.done = false;
        let radius = c.radius();
        let theaxis = Lin::new(*c.axis());
        let dist = theaxis.distance(eye);
        if dist <= radius {
            self.nb_sol = 0;
        } else {
            self.typ_l = CurveType::Line;
            self.prm = radius * (1.0 - radius * radius / (dist * dist)).sqrt();
            self.dir1 = *c.axis().direction();
            self.dir2 = self.dir1;
            let nlin = theaxis.normal(eye).unwrap();
            let axeye = *nlin.direction();
            let axeye_xyz = axeye.xyz();
            let normale = theaxis.direction().xyz().crossed(axeye_xyz);
            let p_base = c.location().xyz().added(axeye_xyz.multiplied(radius * radius / dist));
            self.pt2 = Pnt::from_xyz(p_base.subtracted(normale.multiplied(self.prm)));
            self.pt1 = Pnt::from_xyz(p_base.added(normale.multiplied(self.prm)));
            self.nb_sol = 2;
        }
        self.done = true;
    }

    pub fn perform_cone_dir(&mut self, c: &Cone, d: &Dir) {
        self.done = false;
        let tgtalpha = c.semi_angle().tan();
        let coefcos = d.dot(c.position().x_direction());
        let coefsin = d.dot(c.position().y_direction());
        let coefcst = d.dot(c.axis().direction()) * tgtalpha;
        let norm1 = coefcos * coefcos + coefsin * coefsin;
        let norm2 = norm1.sqrt();
        if coefcst.abs() < norm2 {
            self.typ_l = CurveType::Line;
            self.nb_sol = 2;
            let apex = c.apex();
            self.prm = (norm1 - coefcst * coefcst).sqrt();
            let cost0 = (coefcos * coefcst - coefsin * self.prm) / norm1;
            let cost1 = (coefcos * coefcst + coefsin * self.prm) / norm1;
            let sint0 = (coefcos * self.prm + coefsin * coefcst) / norm1;
            let sint1 = (-coefcos * self.prm + coefsin * coefcst) / norm1;
            let xdir = c.position().x_direction().xyz();
            let ydir = c.position().y_direction().xyz();
            let zdir = c.axis().direction().xyz();
            let d0 = xdir.multiplied(cost0).added(ydir.multiplied(sint0)).added(zdir.multiplied(1.0 / tgtalpha));
            self.dir1 = Dir::from_xyz(d0).unwrap();
            self.pt1 = Pnt::from_xyz(apex.xyz().added(d0));
            let d1 = xdir.multiplied(cost1).added(ydir.multiplied(sint1)).added(zdir.multiplied(1.0 / tgtalpha));
            self.dir2 = Dir::from_xyz(d1).unwrap();
            self.pt2 = Pnt::from_xyz(apex.xyz().added(d1));
        } else {
            self.nb_sol = 0;
        }
        self.done = true;
    }

    pub fn perform_cone_dir_angle(&mut self, c: &Cone, d: &Dir, angle: f64) {
        self.done = false;
        self.nb_sol = 0;
        let ang = c.semi_angle();
        let (sina, cosa) = occt_libm::sin_cos(ang);
        let coefcos = d.dot(c.position().x_direction());
        let coefsin = d.dot(c.position().y_direction());
        let coefcst1 = occt_libm::cos(PI * 0.5 + angle);
        let norm1 = coefcos * coefcos + coefsin * coefsin;
        let norm2 = norm1.sqrt();
        let coefnz = d.dot(c.axis().direction()) * sina;

        let mut compute_pair = |coefcst: f64, z_scale: f64| -> (Pnt, Dir, Pnt, Dir) {
            let prm = (norm1 - coefcst * coefcst).sqrt();
            self.prm = prm;
            let cost0 = (coefcos * coefcst - coefsin * prm) / norm1;
            let cost1 = (coefcos * coefcst + coefsin * prm) / norm1;
            let sint0 = (coefcos * prm + coefsin * coefcst) / norm1;
            let sint1 = (-coefcos * prm + coefsin * coefcst) / norm1;
            let xdir = c.position().x_direction().xyz();
            let ydir = c.position().y_direction().xyz();
            let mut zdir = c.axis().direction().xyz();
            if !c.direct() {
                zdir = zdir.reversed();
            }
            let apex = c.apex().xyz();
            let d0 = xdir.multiplied(cost0).added(ydir.multiplied(sint0)).added(zdir.multiplied(z_scale));
            let d1 = xdir.multiplied(cost1).added(ydir.multiplied(sint1)).added(zdir.multiplied(z_scale));
            (
                Pnt::from_xyz(apex.added(d0)),
                Dir::from_xyz(d0).unwrap(),
                Pnt::from_xyz(apex.added(d1)),
                Dir::from_xyz(d1).unwrap(),
            )
        };

        let coefcst_pos = (coefcst1 + coefnz) / cosa;
        if coefcst_pos.abs() < norm2 {
            self.typ_l = CurveType::Line;
            self.nb_sol += 2;
            let (p1, d1, p2, d2) = compute_pair(coefcst_pos, cosa / sina);
            self.pt1 = p1;
            self.dir1 = d1;
            self.pt2 = p2;
            self.dir2 = d2;
        }
        let coefcst_neg = (coefcst1 - coefnz) / cosa;
        if coefcst_neg.abs() < norm2 {
            self.typ_l = CurveType::Line;
            self.nb_sol += 2;
            let (p3, d3, p4, d4) = compute_pair(coefcst_neg, -cosa / sina);
            self.pt3 = p3;
            self.dir3 = d3;
            self.pt4 = p4;
            self.dir4 = d4;
            if self.nb_sol == 2 {
                self.pt1 = self.pt3;
                self.pt2 = self.pt4;
                self.dir1 = self.dir3;
                self.dir2 = self.dir4;
            }
        }
        self.done = true;
    }

    pub fn perform_cone_eye(&mut self, c: &Cone, eye: &Pnt) {
        self.done = false;
        let tgtalpha = c.semi_angle().tan();
        let apex = c.apex();
        let apexeye = eye.xyz().subtracted(apex.xyz());
        let coefcos = apexeye.dot(c.position().x_direction().xyz());
        let coefsin = apexeye.dot(c.position().y_direction().xyz());
        let coefcst = apexeye.dot(c.axis().direction().xyz()) * tgtalpha;
        let norm1 = coefcos * coefcos + coefsin * coefsin;
        let norm2 = norm1.sqrt();
        if coefcst.abs() < norm2 {
            self.typ_l = CurveType::Line;
            self.nb_sol = 2;
            self.prm = (norm1 - coefcst * coefcst).sqrt();
            let cost0 = (coefcos * coefcst - coefsin * self.prm) / norm1;
            let cost1 = (coefcos * coefcst + coefsin * self.prm) / norm1;
            let sint0 = (coefcos * self.prm + coefsin * coefcst) / norm1;
            let sint1 = (-coefcos * self.prm + coefsin * coefcst) / norm1;
            let xdir = c.position().x_direction().xyz();
            let ydir = c.position().y_direction().xyz();
            let zdir = c.axis().direction().xyz();
            let d0 = xdir.multiplied(cost0).added(ydir.multiplied(sint0)).added(zdir.multiplied(1.0 / tgtalpha));
            self.dir1 = Dir::from_xyz(d0).unwrap();
            self.pt1 = Pnt::from_xyz(apex.xyz().added(d0));
            let d1 = xdir.multiplied(cost1).added(ydir.multiplied(sint1)).added(zdir.multiplied(1.0 / tgtalpha));
            self.dir2 = Dir::from_xyz(d1).unwrap();
            self.pt2 = Pnt::from_xyz(apex.xyz().added(d1));
        } else {
            self.nb_sol = 0;
        }
        self.done = true;
    }
}
