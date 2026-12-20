//! Port of `HLRBRep_Curve.{hxx,lxx,cxx}`.

use crate::hlralgo::{update_min_max, Projector};
use crate::{Error, Result};
use occt_brepadaptor::brep::BRepAdaptorCurve;
use occt_geom::CurveType;
use occt_gp::{gp, precision, Ax1, Ax22d, Circ2d, Dir, Dir2d, Elips2d, Lin, Lin2d, Pnt, Pnt2d, Vec2d, Vec3};
use occt_topo::topods::Edge;

/// `HLRBRep_Curve`: 3D edge curve projected into 2D by an [`HLRAlgo_Projector`].
#[derive(Clone, Debug)]
pub struct HlrCurve {
    pub my_curve: Option<BRepAdaptorCurve>,
    pub my_type: CurveType,
    pub my_proj: Projector,
    pub my_ox: f64,
    pub my_oz: f64,
    pub my_vx: f64,
    pub my_vz: f64,
    pub my_of: f64,
}

impl Default for HlrCurve {
    fn default() -> Self {
        Self::new()
    }
}

impl HlrCurve {
    pub fn new() -> Self {
        Self {
            my_curve: None,
            my_type: CurveType::OtherCurve,
            my_proj: Projector::default(),
            my_ox: 0.0,
            my_oz: 0.0,
            my_vx: 0.0,
            my_vz: 0.0,
            my_of: 0.0,
        }
    }

    pub fn set_projector(&mut self, p: Projector) { self.my_proj = p; }

    pub fn set_edge(&mut self, e: &Edge) -> Result<()> {
        self.my_curve = Some(BRepAdaptorCurve::new(e)?);
        Ok(())
    }

    #[inline] pub fn get_type(&self) -> CurveType { self.my_type }

    #[inline]
    pub fn first_parameter(&self) -> f64 {
        let Some(c) = self.my_curve.as_ref() else { return 0.0 };
        self.parameter_2d(c.first_parameter())
    }

    #[inline]
    pub fn last_parameter(&self) -> f64 {
        let Some(c) = self.my_curve.as_ref() else { return 0.0 };
        self.parameter_2d(c.last_parameter())
    }

    #[inline]
    pub fn first_parameter_3d(&self) -> f64 {
        self.my_curve.as_ref().map_or(0.0, |c| c.first_parameter())
    }

    #[inline]
    pub fn last_parameter_3d(&self) -> f64 {
        self.my_curve.as_ref().map_or(0.0, |c| c.last_parameter())
    }

    pub fn parameter_2d(&self, p3d: f64) -> f64 {
        match self.my_type {
            CurveType::Line => {
                if self.my_proj.perspective() {
                    let fm_oz = self.my_of - self.my_oz;
                    self.my_of * p3d * (self.my_vx * fm_oz + self.my_ox * self.my_vz)
                        / (fm_oz * (fm_oz - p3d * self.my_vz))
                } else {
                    p3d * self.my_vx
                }
            }
            CurveType::Ellipse => p3d + self.my_ox,
            _ => p3d,
        }
    }

    pub fn parameter_3d(&self, p2d: f64) -> f64 {
        if self.my_type == CurveType::Line {
            if self.my_proj.perspective() {
                let fm_oz = self.my_of - self.my_oz;
                p2d * fm_oz * fm_oz
                    / (fm_oz * (self.my_of * self.my_vx + p2d * self.my_vz)
                        + self.my_of * self.my_ox * self.my_vz)
            } else if self.my_vx <= gp::resolution() {
                p2d
            } else {
                p2d / self.my_vx
            }
        } else if self.my_type == CurveType::Ellipse {
            p2d - self.my_ox
        } else {
            p2d
        }
    }

    pub fn update(&mut self, tot_min: &mut [f64; 16], tot_max: &mut [f64; 16]) -> Result<f64> {
        let curve = self.my_curve.as_ref().ok_or(Error::DomainError("HLRBRep_Curve::Update"))?;
        let typ = curve.get_type();
        self.my_type = CurveType::OtherCurve;
        let dz = Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0));

        match typ {
            CurveType::Line => self.my_type = CurveType::Line,
            CurveType::Circle => {
                if !self.my_proj.perspective() {
                    let circ = curve.circle()?;
                    let mut d1 = *circ.axis().direction();
                    d1.transform(self.my_proj.transformation());
                    if d1.is_parallel(&dz, precision::angular()) {
                        self.my_type = CurveType::Circle;
                    } else if d1.dot(&dz).abs() < precision::angular() * 10.0 {
                        self.my_type = CurveType::OtherCurve;
                    } else {
                        self.my_type = CurveType::Ellipse;
                        let d3 = d1.crossed(&dz)?;
                        let xax = circ.x_axis();
                        let mut d2 = *xax.direction();
                        d2.transform(self.my_proj.transformation());
                        self.my_ox = d3.angle_with_ref(&d2, &d1);
                    }
                }
            }
            CurveType::Ellipse => {
                if !self.my_proj.perspective() {
                    let elips = curve.ellipse()?;
                    let mut d1 = *elips.axis().direction();
                    d1.transform(self.my_proj.transformation());
                    if d1.is_parallel(&dz, precision::angular()) {
                        self.my_ox = 0.0;
                        self.my_type = CurveType::Ellipse;
                    }
                }
            }
            CurveType::BezierCurve => {
                if curve.degree().unwrap_or(0) == 1 {
                    self.my_type = CurveType::Line;
                } else if !self.my_proj.perspective() {
                    self.my_type = typ;
                }
            }
            CurveType::BSplineCurve if !self.my_proj.perspective() => {
                self.my_type = typ;
            }
            _ => {}
        }

        if self.my_type == CurveType::Line {
            let mut l3d = 1.0;
            let l = if curve.get_type() == CurveType::Line {
                curve.line()?
            } else {
                let d1 = curve.d1(0.0)?;
                l3d = d1.p.distance(&curve.d0(1.0)?);
                Lin::new(Ax1::new(d1.p, Dir::from_xyz(d1.d1.xyz())?))
            };
            let mut p = *l.location();
            let mut v = Vec3::from_dir(l.direction());
            p.transform(self.my_proj.transformation());
            v.transform(self.my_proj.transformation());
            if self.my_proj.perspective() {
                let (mut f, mut vfx) = self.d1_raw(0.0)?;
                let _ = vfx.normalize();
                self.my_vx = (vfx.x() * v.x() + vfx.y() * v.y()) * l3d;
                let ll = -(vfx.x() * f.x() + vfx.y() * f.y());
                f = Pnt2d::new(f.x() + vfx.x() * ll, f.y() + vfx.y() * ll);
                self.my_ox = vfx.x() * (p.x() - f.x()) + vfx.y() * (p.y() - f.y());
                let focus = self.my_proj.focus()?;
                let mut vfz = Vec3::new(-f.x(), -f.y(), focus);
                self.my_of = vfz.magnitude();
                vfz.divide(self.my_of);
                self.my_vz = vfz.dot(&v) * l3d;
                self.my_oz = vfz.dot(&Vec3::new(p.x() - f.x(), p.y() - f.y(), p.z()));
            } else {
                self.my_vx = (v.x() * v.x() + v.y() * v.y()).sqrt() * l3d;
            }
        }
        self.update_min_max(tot_min, tot_max)
    }

    pub fn update_min_max(&self, tot_min: &mut [f64; 16], tot_max: &mut [f64; 16]) -> Result<f64> {
        let curve = self.my_curve.as_ref().ok_or(Error::DomainError("HLRBRep_Curve::UpdateMinMax"))?;
        let mut a = curve.first_parameter();
        let b = curve.last_parameter();
        let mut tol_min_max = 0.0;
        let (mut x, mut y, mut z) = self.my_proj.project_xyz(&curve.d0(a)?);
        update_min_max(x, y, z, tot_min, tot_max);

        if self.my_type != CurveType::Line {
            let nb_pnt = 30usize;
            let step = (b - a) / (nb_pnt + 1) as f64;
            let (mut xb, mut yb, mut zb) = (0.0, 0.0, 0.0);
            for i in 1..=nb_pnt {
                a += step;
                let (xa, ya, za) = (xb, yb, zb);
                xb = x;
                yb = y;
                zb = z;
                let p = self.my_proj.project_xyz(&curve.d0(a)?);
                x = p.0;
                y = p.1;
                z = p.2;
                update_min_max(x, y, z, tot_min, tot_max);
                if i >= 2 {
                    let mut dx1 = x - xa;
                    let mut dy1 = y - ya;
                    let mut dz1 = z - za;
                    let dd1 = (dx1 * dx1 + dy1 * dy1 + dz1 * dz1).sqrt();
                    if dd1 > 0.0 {
                        let dx2 = xb - xa;
                        let dy2 = yb - ya;
                        let dz2 = zb - za;
                        let dd2 = (dx2 * dx2 + dy2 * dy2 + dz2 * dz2).sqrt();
                        if dd2 > 0.0 {
                            let p_proj = (dx1 * dx2 + dy1 * dy2 + dz1 * dz2) / (dd1 * dd2);
                            dx1 = xa + p_proj * dx1 - xb;
                            dy1 = ya + p_proj * dy1 - yb;
                            dz1 = za + p_proj * dz1 - zb;
                            let d = (dx1 * dx1 + dy1 * dy1 + dz1 * dz1).sqrt();
                            if d > tol_min_max {
                                tol_min_max = d;
                            }
                        }
                    }
                }
            }
        }
        let (x2, y2, z2) = self.my_proj.project_xyz(&curve.d0(b)?);
        update_min_max(x2, y2, z2, tot_min, tot_max);
        Ok(tol_min_max)
    }

    #[inline]
    pub fn value_3d(&self, u: f64) -> Result<Pnt> {
        let curve = self.my_curve.as_ref().ok_or(Error::DomainError("HLRBRep_Curve::Value3D"))?;
        Ok(curve.d0(u)?)
    }

    #[inline]
    pub fn z(&self, u: f64) -> Result<f64> {
        let mut p = self.value_3d(u)?;
        p.transform(self.my_proj.transformation());
        Ok(p.z())
    }

    #[inline]
    pub fn d0(&self, u: f64) -> Result<Pnt2d> {
        let p3d = self.value_3d(u)?;
        Ok(self.my_proj.project_2d(&p3d))
    }

    pub fn d1_raw(&self, u: f64) -> Result<(Pnt2d, Vec2d)> {
        let curve = self.my_curve.as_ref().ok_or(Error::DomainError("HLRBRep_Curve::D1"))?;
        let d = curve.d1(u)?;
        let (mut p3d, mut v13d) = (d.p, d.d1);
        if self.my_proj.perspective() {
            p3d.transform(self.my_proj.transformation());
            v13d.transform(self.my_proj.transformation());
            let f = self.my_proj.focus()?;
            let r = 1.0 - p3d.z() / f;
            let e = v13d.z() / (f * r * r);
            Ok((
                Pnt2d::new(p3d.x() / r, p3d.y() / r),
                Vec2d::new(v13d.x() / r + p3d.x() * e, v13d.y() / r + p3d.y() * e),
            ))
        } else {
            Ok(self.my_proj.project_d1(&p3d, &v13d))
        }
    }

    pub fn d2_raw(&self, u: f64) -> Result<(Pnt2d, Vec2d, Vec2d)> {
        let curve = self.my_curve.as_ref().ok_or(Error::DomainError("HLRBRep_Curve::D2"))?;
        let d = curve.d2(u)?;
        let (mut p3d, mut v13d, mut v23d) = (d.p, d.d1, d.d2);
        p3d.transform(self.my_proj.transformation());
        v13d.transform(self.my_proj.transformation());
        v23d.transform(self.my_proj.transformation());
        if self.my_proj.perspective() {
            let f = self.my_proj.focus()?;
            let r = 1.0 - p3d.z() / f;
            let q = f * r * r;
            let e = v13d.z() / q;
            let c = e * v13d.z() / (f * r);
            Ok((
                Pnt2d::new(p3d.x() / r, p3d.y() / r),
                Vec2d::new(v13d.x() / r + p3d.x() * e, v13d.y() / r + p3d.y() * e),
                Vec2d::new(
                    v23d.x() / r + 2.0 * v13d.x() * e + p3d.x() * v23d.z() / q + 2.0 * p3d.x() * c,
                    v23d.y() / r + 2.0 * v13d.y() * e + p3d.y() * v23d.z() / q + 2.0 * p3d.y() * c,
                ),
            ))
        } else {
            Ok((
                Pnt2d::new(p3d.x(), p3d.y()),
                Vec2d::new(v13d.x(), v13d.y()),
                Vec2d::new(v23d.x(), v23d.y()),
            ))
        }
    }

    pub fn resolution(&self, tol3d: f64) -> f64 {
        self.my_curve.as_ref().map_or(tol3d, |c| c.resolution(tol3d).unwrap_or(tol3d))
    }

    pub fn line(&self) -> Result<Lin2d> {
        let curve = self.my_curve.as_ref().ok_or(Error::DomainError("HLRBRep_Curve::Line"))?;
        let (p3d, d3d) = if curve.get_type() == CurveType::Line {
            let l = curve.line()?;
            (*l.location(), Vec3::from_dir(l.direction()))
        } else {
            let d = curve.d1(0.0)?;
            (d.p, d.d1)
        };
        let (p2d, v2d) = self.my_proj.project_d1(&p3d, &d3d);
        let dir2d = Dir2d::new(v2d.x(), v2d.y())?;
        Ok(Lin2d::new(p2d, dir2d))
    }

    pub fn circle(&self) -> Result<Circ2d> {
        let curve = self.my_curve.as_ref().ok_or(Error::DomainError("HLRBRep_Curve::Circle"))?;
        let c3d = curve.circle()?;
        let mut p = *c3d.location();
        p.transform(self.my_proj.transformation());
        let xax = c3d.x_axis();
        let yax = c3d.y_axis();
        let mut xdir = Vec3::from_dir(xax.direction());
        xdir.transform(self.my_proj.transformation());
        let mut ydir = Vec3::from_dir(yax.direction());
        ydir.transform(self.my_proj.transformation());
        let ax = Ax22d::new(
            Pnt2d::new(p.x(), p.y()),
            Dir2d::new(xdir.x(), xdir.y())?,
            Dir2d::new(ydir.x(), ydir.y())?,
        );
        Ok(Circ2d::from_ax22d(&ax, c3d.radius())?)
    }

    pub fn ellipse(&self) -> Result<Elips2d> {
        let curve = self.my_curve.as_ref().ok_or(Error::DomainError("HLRBRep_Curve::Ellipse"))?;
        match curve.get_type() {
            CurveType::Circle => {
                let c3d = curve.circle()?;
                let mut p = *c3d.location();
                p.transform(self.my_proj.transformation());
                let mut d1 = *c3d.axis().direction();
                d1.transform(self.my_proj.transformation());
                let dz = Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0));
                let d3 = d1.crossed(&dz)?;
                let x_axis_2d = Dir2d::new(d3.x(), d3.y())?;
                let y_vec = d1.crossed(&d3)?;
                let y_axis_2d = Dir2d::new(y_vec.x(), y_vec.y())?;
                let maj = c3d.radius();
                let min = maj * d1.dot(&dz).abs();
                let ax = Ax22d::new(Pnt2d::new(p.x(), p.y()), x_axis_2d, y_axis_2d);
                Ok(Elips2d::from_ax22d(&ax, maj, min)?)
            }
            CurveType::Ellipse => {
                let e3d = curve.ellipse()?;
                let mut p = *e3d.location();
                p.transform(self.my_proj.transformation());
                let xax = e3d.x_axis();
                let yax = e3d.y_axis();
                let mut xdir = Vec3::from_dir(xax.direction());
                xdir.transform(self.my_proj.transformation());
                let mut ydir = Vec3::from_dir(yax.direction());
                ydir.transform(self.my_proj.transformation());
                let ax = Ax22d::new(
                    Pnt2d::new(p.x(), p.y()),
                    Dir2d::new(xdir.x(), xdir.y())?,
                    Dir2d::new(ydir.x(), ydir.y())?,
                );
                Ok(Elips2d::from_ax22d(&ax, e3d.major_radius(), e3d.minor_radius())?)
            }
            _ => Err(Error::DomainError("HLRBRep_Curve::Ellipse")),
        }
    }

    pub fn tangent(&self, at_start: bool) -> Result<(Pnt2d, Dir2d)> {
        let curve = self.my_curve.as_ref().ok_or(Error::DomainError("HLRBRep_Curve::Tangent"))?;
        let u = if at_start { curve.first_parameter() } else { curve.last_parameter() };
        let (p, v1) = self.d1_raw(u)?;
        if v1.magnitude() > gp::resolution() {
            Ok((p, Dir2d::new(v1.x(), v1.y())?))
        } else {
            let (_, _, v2) = self.d2_raw(u)?;
            if v2.magnitude() > gp::resolution() {
                Ok((p, Dir2d::new(v2.x(), v2.y())?))
            } else {
                Err(Error::DomainError("HLRBRep_Curve::Tangent"))
            }
        }
    }
}
