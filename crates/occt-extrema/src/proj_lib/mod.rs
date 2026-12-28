//! ProjLib (ModelingData/TKGeomBase/ProjLib): projection of 3D curves into the parametric space of surfaces.
//!
//! - [`Projector`] = ProjLib_Projector (the result: a 2D line or conic, or a Bezier/B-spline, with Done/Periodic).
//! - [`project_plane`], [`project_cylinder`], [`project_cone`], [`project_sphere`], [`project_torus`] =
//!   ProjLib_Plane / _Cylinder / _Cone / _Sphere / _Torus: the closed-form projections of lines and conics.
//! - [`project_on_plane::ProjectOnPlane`] = ProjLib_ProjectOnPlane (3D projection along a direction onto a plane).
//! - [`projected_curve::ProjectedCurve`] = ProjLib_ProjectedCurve on planes and elementary surfaces.

pub mod project_on_plane;
pub mod projected_curve;

use std::f64::consts::PI;

use occt_geom::geom2d::HCurve2d;
use occt_geom::CurveType;
use occt_gp::{
    elclib, elslib, precision, Ax22d, Ax2d, Circ, Circ2d, Cone, Cylinder, Dir, Dir2d, Elips, Elips2d, Hypr,
    Hypr2d, Lin, Lin2d, Parab, Parab2d, Pln, Pnt, Pnt2d, Sphere, Torus, Trsf2d, Vec2d, Vec3,
};

use crate::{Error, Result};

/// ProjLib_Projector: the result of a projection.
#[derive(Clone, Debug)]
pub struct Projector {
    pub(crate) ty: CurveType,
    pub(crate) done: bool,
    pub(crate) periodic: bool,
    pub(crate) lin: Lin2d,
    pub(crate) circ: Option<Circ2d>,
    pub(crate) elips: Option<Elips2d>,
    pub(crate) hypr: Option<Hypr2d>,
    pub(crate) parab: Option<Parab2d>,
    pub(crate) bezier: Option<HCurve2d>,
    pub(crate) bspline: Option<HCurve2d>,
}

impl Default for Projector {
    /// ProjLib_Projector(): BSplineCurve type, not done.
    fn default() -> Self {
        Projector {
            ty: CurveType::BSplineCurve,
            done: false,
            periodic: false,
            lin: Lin2d::default(),
            circ: None,
            elips: None,
            hypr: None,
            parab: None,
            bezier: None,
            bspline: None,
        }
    }
}

impl Projector {
    /// The Init of the analytic projectors: OtherCurve, not done, not periodic.
    fn init() -> Projector {
        Projector { ty: CurveType::OtherCurve, ..Default::default() }
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn done(&mut self) {
        self.done = true;
    }
    pub fn get_type(&self) -> CurveType {
        self.ty
    }
    pub fn set_type(&mut self, t: CurveType) {
        self.ty = t;
    }
    pub fn is_periodic(&self) -> bool {
        self.periodic
    }
    pub fn set_periodic(&mut self) {
        self.periodic = true;
    }
    pub fn line(&self) -> Result<Lin2d> {
        if self.ty != CurveType::Line {
            return Err(Error::NoSuchObject("ProjLib_Projector::Line"));
        }
        Ok(self.lin)
    }
    pub fn circle(&self) -> Result<Circ2d> {
        match (self.ty, self.circ) {
            (CurveType::Circle, Some(c)) => Ok(c),
            _ => Err(Error::NoSuchObject("ProjLib_Projector::Circle")),
        }
    }
    pub fn ellipse(&self) -> Result<Elips2d> {
        match (self.ty, self.elips) {
            (CurveType::Ellipse, Some(c)) => Ok(c),
            _ => Err(Error::NoSuchObject("ProjLib_Projector::Ellipse")),
        }
    }
    pub fn hyperbola(&self) -> Result<Hypr2d> {
        match (self.ty, self.hypr) {
            (CurveType::Hyperbola, Some(c)) => Ok(c),
            _ => Err(Error::NoSuchObject("ProjLib_Projector::Hyperbola")),
        }
    }
    pub fn parabola(&self) -> Result<Parab2d> {
        match (self.ty, self.parab) {
            (CurveType::Parabola, Some(c)) => Ok(c),
            _ => Err(Error::NoSuchObject("ProjLib_Projector::Parabola")),
        }
    }
    /// The Bezier result (a `Curve2d::Bezier`).
    pub fn bezier(&self) -> Option<&HCurve2d> {
        self.bezier.as_ref()
    }
    /// The B-spline result (a `Curve2d::BSpline`).
    pub fn bspline(&self) -> Option<&HCurve2d> {
        self.bspline.as_ref()
    }
    pub fn set_bezier(&mut self, c: Option<HCurve2d>) {
        self.bezier = c;
    }
    pub fn set_bspline(&mut self, c: Option<HCurve2d>) {
        self.bspline = c;
    }

    /// UFrame(CFirst, CLast, UFirst, Period): moves a line's first point into the U period.
    pub fn u_frame(&mut self, cfirst: f64, _clast: f64, ufirst: f64, period: f64) {
        if self.ty == CurveType::Line {
            let pfirst = elclib::value_lin2d(cfirst, &self.lin);
            let u = pfirst.x();
            let new_u = elclib::in_period(u, ufirst, ufirst + period);
            self.lin.translate(&Vec2d::new(new_u - u, 0.0));
        }
    }

    /// VFrame(CFirst, CLast, VFirst, Period)
    pub fn v_frame(&mut self, cfirst: f64, _clast: f64, vfirst: f64, period: f64) {
        if self.ty == CurveType::Line {
            let pfirst = elclib::value_lin2d(cfirst, &self.lin);
            let v = pfirst.y();
            let new_v = elclib::in_period(v, vfirst, vfirst + period);
            self.lin.translate(&Vec2d::new(0.0, new_v - v));
        }
    }
}

/// A line or conic to project (the overloads of ProjLib_Projector::Project).
#[derive(Clone, Copy, Debug)]
pub enum Elementary {
    Line(Lin),
    Circle(Circ),
    Ellipse(Elips),
    Parabola(Parab),
    Hyperbola(Hypr),
}

// ------------------------------------------------------------------------------------------------ ProjLib_Plane

fn eval_pnt2d_pln(p: &Pnt, pl: &Pln) -> Pnt2d {
    let op = Vec3::from_points(pl.location(), p);
    Pnt2d::new(
        op.dot(&Vec3::from_dir(pl.position().x_direction())),
        op.dot(&Vec3::from_dir(pl.position().y_direction())),
    )
}

fn eval_dir2d_pln(d: &Dir, pl: &Pln) -> Result<Dir2d> {
    Ok(Dir2d::new(d.dot(pl.position().x_direction()), d.dot(pl.position().y_direction()))?)
}

fn ax22d_pln(pos: &occt_gp::Ax2, loc: &Pnt, pl: &Pln) -> Result<Ax22d> {
    let p2d = eval_pnt2d_pln(loc, pl);
    let x2d = eval_dir2d_pln(pos.x_direction(), pl)?;
    let y2d = eval_dir2d_pln(pos.y_direction(), pl)?;
    Ok(Ax22d::new(p2d, x2d, y2d))
}

/// ProjLib_Plane(Pl, C): the projection of a line or conic lying in (or parallel to) the plane, in the plane's
/// (X, Y) coordinates.
pub fn project_plane(pl: &Pln, c: &Elementary) -> Result<Projector> {
    let mut r = Projector::init();
    match c {
        Elementary::Line(l) => {
            r.ty = CurveType::Line;
            r.lin = Lin2d::new(eval_pnt2d_pln(l.location(), pl), eval_dir2d_pln(l.direction(), pl)?);
            r.done = true;
        }
        Elementary::Circle(c) => {
            r.ty = CurveType::Circle;
            let ax = ax22d_pln(c.position(), c.location(), pl)?;
            r.circ = Some(Circ2d::from_ax22d(&ax, c.radius())?);
            r.periodic = true;
            r.done = true;
        }
        Elementary::Ellipse(e) => {
            r.ty = CurveType::Ellipse;
            let ax = ax22d_pln(e.position(), e.location(), pl)?;
            r.elips = Some(Elips2d::from_ax22d(&ax, e.major_radius(), e.minor_radius())?);
            r.periodic = true;
            r.done = true;
        }
        Elementary::Parabola(p) => {
            r.ty = CurveType::Parabola;
            let ax = ax22d_pln(p.position(), p.location(), pl)?;
            r.parab = Some(Parab2d::from_ax22d(&ax, p.focal())?);
            r.done = true;
        }
        Elementary::Hyperbola(h) => {
            r.ty = CurveType::Hyperbola;
            let ax = ax22d_pln(h.position(), h.location(), pl)?;
            r.hypr = Some(Hypr2d::from_ax22d(&ax, h.major_radius(), h.minor_radius())?);
            r.done = true;
        }
    }
    Ok(r)
}

// --------------------------------------------------------------------------------------------- ProjLib_Cylinder

fn eval_pnt2d_cyl(p: &Pnt, cy: &Cylinder) -> Pnt2d {
    let op = Vec3::from_points(cy.location(), p);
    let x = op.dot(&Vec3::from_dir(cy.position().x_direction()));
    let y = op.dot(&Vec3::from_dir(cy.position().y_direction()));
    let z = op.dot(&Vec3::from_dir(cy.position().direction()));
    let u = if x.abs() > precision::p_confusion() || y.abs() > precision::p_confusion() { y.atan2(x) } else { 0.0 };
    Pnt2d::new(u, z)
}

/// ProjLib_Cylinder(Cyl, C): lines parallel to the axis and circles normal to it become 2D lines; ellipses are left to
/// the approximation (as OCCT 8 does); parabolas and hyperbolas give OtherCurve.
pub fn project_cylinder(cyl: &Cylinder, c: &Elementary) -> Result<Projector> {
    let mut r = Projector::init();
    match c {
        Elementary::Line(l) => {
            let a = precision::angular();
            if l.direction().xyz().cross_square_magnitude(cyl.position().direction().xyz()) > a * a {
                return Ok(r);
            }
            r.ty = CurveType::Line;
            let mut p2d = eval_pnt2d_cyl(l.location(), cyl);
            if p2d.x() < 0.0 {
                p2d.set_x(p2d.x() + 2.0 * PI);
            }
            let signe = l.direction().dot(cyl.position().direction());
            let signe = if signe > 0.0 { 1.0 } else { -1.0 };
            r.lin = Lin2d::new(p2d, Dir2d::new(0.0, signe)?);
            r.done = true;
        }
        Elementary::Circle(c) => {
            let cyl_pos = cyl.position();
            let circ_pos = c.position();
            let a = precision::angular();
            if cyl_pos.direction().xyz().cross_square_magnitude(circ_pos.direction().xyz()) > a * a {
                return Ok(r);
            }
            r.ty = CurveType::Line;
            let zcyl = cyl_pos.x_direction().crossed(cyl_pos.y_direction())?;
            let u = cyl_pos.x_direction().angle_with_ref(circ_pos.x_direction(), &zcyl);
            let op = Vec3::from_points(cyl.location(), c.location());
            let v = op.dot(&Vec3::from_dir(cyl_pos.direction()));
            let p2d1 = Pnt2d::new(u, v);
            let d2d = if zcyl.dot(circ_pos.direction()) > 0.0 { Dir2d::new(1.0, 0.0)? } else { Dir2d::new(-1.0, 0.0)? };
            r.lin = Lin2d::new(p2d1, d2d);
            r.done = true;
        }
        Elementary::Ellipse(_) => {}
        Elementary::Parabola(_) | Elementary::Hyperbola(_) => r.ty = CurveType::OtherCurve,
    }
    Ok(r)
}

// ------------------------------------------------------------------------------------------------- ProjLib_Cone

/// ProjLib_Cone(Co, C): rulings become vertical 2D lines, circles normal to the axis horizontal ones.
pub fn project_cone(cone: &Cone, c: &Elementary) -> Result<Projector> {
    let mut r = Projector::init();
    match c {
        Elementary::Line(l) => {
            let mut pnt = *l.location();
            let apex = cone.apex();
            let mut delta_v = 0.0;
            if pnt.is_equal(&apex, precision::confusion()) {
                pnt.translate(&Vec3(l.direction().xyz()));
                delta_v = 1.0;
            }
            let (u, v) = elslib::cone_parameters(cone.position(), cone.ref_radius(), cone.semi_angle(), &pnt);
            let d1 = elslib::cone_d1(u, v, cone.position(), cone.ref_radius(), cone.semi_angle());
            let dv = Dir::from_vec(d1.2)?;
            if dv.is_parallel(l.direction(), precision::angular()) {
                r.ty = CurveType::Line;
                let sign = 1.0f64.copysign(l.direction().dot(&dv));
                r.lin = Lin2d::new(Pnt2d::new(u, v - delta_v * sign), Dir2d::new(0.0, sign)?);
                r.done = true;
            }
        }
        Elementary::Circle(c) => {
            r.ty = CurveType::Line;
            let cone_pos = cone.position();
            // gp_Ax3 CircPos = C.Position(): the Ax2's directions.
            let circ_pos = c.position();
            if !cone_pos.direction().is_parallel(circ_pos.direction(), precision::angular()) {
                r.done = false;
                return Ok(r);
            }
            let zcone = cone_pos.x_direction().crossed(cone_pos.y_direction())?;
            let zcir = circ_pos.x_direction().crossed(circ_pos.y_direction())?;
            let x = cone_pos.x_direction().dot(circ_pos.x_direction());
            let y = cone_pos.y_direction().dot(circ_pos.x_direction());
            let z = Vec3::from_points(cone.location(), c.location()).dot(&Vec3::from_dir(cone_pos.direction()));
            let mut u = if x.abs() <= precision::angular() && y.abs() <= precision::angular() {
                0.0
            } else if -cone.ref_radius() > z * cone.semi_angle().tan() {
                (-y).atan2(-x)
            } else {
                y.atan2(x)
            };
            if u < 0.0 {
                u += 2.0 * PI;
            }
            let v = z / occt_libm::cos(cone.semi_angle());
            let d2d = if zcone.dot(&zcir) > 0.0 { Dir2d::new(1.0, 0.0)? } else { Dir2d::new(-1.0, 0.0)? };
            r.lin = Lin2d::new(Pnt2d::new(u, v), d2d);
            r.done = true;
        }
        Elementary::Ellipse(_) | Elementary::Parabola(_) | Elementary::Hyperbola(_) => r.ty = CurveType::OtherCurve,
    }
    Ok(r)
}

// ----------------------------------------------------------------------------------------------- ProjLib_Sphere

fn eval_pnt2d_sph(p: &Vec3, sp: &Sphere) -> Pnt2d {
    let x = p.dot(&Vec3::from_dir(sp.position().x_direction()));
    let y = p.dot(&Vec3::from_dir(sp.position().y_direction()));
    let mut z = p.dot(&Vec3::from_dir(sp.position().direction()));
    let u = if x.abs() > precision::p_confusion() || y.abs() > precision::p_confusion() {
        elclib::in_period(y.atan2(x), 0.0, 2.0 * PI)
    } else {
        0.0
    };
    z = z.clamp(-1.0, 1.0);
    Pnt2d::new(u, z.asin())
}

/// ProjLib_Sphere(Sp, C): circles that are U or V isolines become 2D lines; other kinds give OtherCurve.
pub fn project_sphere(sp: &Sphere, c: &Elementary) -> Result<Projector> {
    let mut r = Projector::init();
    let Elementary::Circle(c) = c else {
        r.ty = CurveType::OtherCurve;
        return Ok(r);
    };
    let o = *sp.location();
    let xc = *c.position().x_direction();
    let yc = *c.position().y_direction();
    let zc = xc.crossed(&yc)?;
    let xs = *sp.position().x_direction();
    let ys = *sp.position().y_direction();
    let zs = *sp.position().direction();
    let tol = precision::confusion();
    let is_iso_u = zc.is_normal(&zs, tol) && o.is_equal(c.location(), tol);
    let is_iso_v = xc.is_normal(&zs, tol) && yc.is_normal(&zs, tol);
    let mut p2d1 = Pnt2d::default();
    let mut d2d = Dir2d::default();
    if is_iso_u {
        r.ty = CurveType::Line;
        p2d1 = eval_pnt2d_sph(&Vec3::from_dir(&xc), sp);
        let mut p2d2 = eval_pnt2d_sph(&Vec3::from_dir(&yc), sp);
        if (p2d1.y() - PI / 2.0).abs() < precision::p_confusion() || (p2d1.y() + PI / 2.0).abs() < precision::p_confusion() {
            p2d1.set_x(p2d2.x());
        } else if ((p2d1.x() - p2d2.x()).abs() - PI).abs() < precision::p_confusion() {
            p2d2.set_x(p2d1.x());
            if p2d2.y() < 0.0 {
                p2d2.set_y(-PI - p2d2.y());
            } else {
                p2d2.set_y(PI - p2d2.y());
            }
        } else {
            p2d2.set_x(p2d1.x());
        }
        d2d = Dir2d::from_vec(&Vec2d::from_points(&p2d1, &p2d2))?;
        r.done = true;
    } else if is_iso_v {
        r.ty = CurveType::Line;
        let xs_ys = xs.crossed(&ys)?;
        let mut u = xs.angle_with_ref(&xc, &xs_ys);
        if u < 0.0 {
            u += 2.0 * PI;
        }
        let z = Vec3::from_points(&o, c.location()).dot(&Vec3::from_dir(&zs));
        let v = (z / sp.radius()).asin();
        p2d1 = Pnt2d::new(u, v);
        d2d = Dir2d::new(xc.crossed(&yc)?.dot(&xs_ys), 0.0)?;
        r.done = true;
    }
    r.lin = Lin2d::new(p2d1, d2d);
    Ok(r)
}

/// ProjLib_Sphere::SetInBounds(U): moves the line into V in [-pi/2, pi/2] (mirroring over a pole) and U in
/// [0, 2pi).
pub fn sphere_set_in_bounds(r: &mut Projector, u: f64) -> Result<()> {
    if !r.done {
        return Err(Error::NotDone("ProjLib_Sphere:SetInBounds"));
    }
    let y = elclib::value_lin2d(u, &r.lin).y();
    let new_y = elclib::in_period(y, -PI, PI);
    r.lin.translate(&Vec2d::new(0.0, new_y - y));
    let p = elclib::value_lin2d(u, &r.lin);
    let tol = 1.0e-7;
    let d2d = *r.lin.direction();
    let dy = Dir2d::new(0.0, 1.0)?;
    let dx = Dir2d::new(1.0, 0.0)?;
    let axis = if (p.y() - PI / 2.0 > tol) || ((p.y() - PI / 2.0).abs() < tol && d2d.is_equal(&dy, tol)) {
        Ax2d::new(Pnt2d::new(0.0, PI / 2.0), dx)
    } else if (p.y() + PI / 2.0 < -tol) || ((p.y() + PI / 2.0).abs() < tol && d2d.is_opposite(&dy, tol)) {
        Ax2d::new(Pnt2d::new(0.0, -PI / 2.0), dx)
    } else {
        return Ok(());
    };
    let mut trsf = Trsf2d::default();
    trsf.set_mirror_ax2d(&axis);
    r.lin.transform(&trsf);
    r.lin.translate(&Vec2d::new(PI, 0.0));
    let x = elclib::value_lin2d(u, &r.lin).x();
    let new_x = elclib::in_period(x, 0.0, 2.0 * PI);
    r.lin.translate(&Vec2d::new(new_x - x, 0.0));
    Ok(())
}

// ------------------------------------------------------------------------------------------------ ProjLib_Torus

fn eval_pnt2d_tor(ve: &Vec3, to: &Torus) -> Pnt2d {
    let x = ve.dot(&Vec3::from_dir(to.position().x_direction()));
    let y = ve.dot(&Vec3::from_dir(to.position().y_direction()));
    let u = if x.abs() > precision::p_confusion() || y.abs() > precision::p_confusion() { y.atan2(x) } else { 0.0 };
    Pnt2d::new(u, 0.0)
}

/// ProjLib_Torus(To, C): circles that are U or V isolines become 2D lines; other kinds give OtherCurve.
pub fn project_torus(to: &Torus, c: &Elementary) -> Result<Projector> {
    let mut r = Projector::init();
    let Elementary::Circle(c) = c else {
        r.ty = CurveType::OtherCurve;
        return Ok(r);
    };
    r.ty = CurveType::Line;
    let xc = Vec3::from_dir(c.position().x_direction());
    let yc = Vec3::from_dir(c.position().y_direction());
    let xt = Vec3::from_dir(to.position().x_direction());
    let yt = Vec3::from_dir(to.position().y_direction());
    let zt = Vec3::from_dir(to.position().direction());
    let oc = Vec3::from_points(to.location(), c.location());
    if oc.magnitude() < precision::confusion()
        || c.position().direction().is_parallel(to.position().direction(), precision::angular())
    {
        let mut p1 = eval_pnt2d_tor(&xc, to);
        let mut p2 = eval_pnt2d_tor(&yc, to);
        let mut z = oc.dot(&Vec3::from_dir(to.position().direction()));
        z /= to.minor_radius();
        let mut v = if z > 1.0 {
            PI / 2.0
        } else if z < -1.0 {
            -PI / 2.0
        } else {
            z.asin()
        };
        if c.radius() < to.major_radius() {
            v = PI - v;
        } else if v < 0.0 {
            v += 2.0 * PI;
        }
        p1.set_y(v);
        p2.set_y(v);
        let mut v2d = Vec2d::from_points(&p1, &p2);
        if (p1.x() - p2.x()).abs() > PI {
            v2d.reverse();
        }
        let d2 = Dir2d::from_vec(&v2d)?;
        if p1.x() < 0.0 {
            p1.set_x(2.0 * PI + p1.x());
        }
        r.lin = Lin2d::new(p1, d2);
    } else {
        let mut u = xt.angle_with_ref(&oc, &xt.crossed(&yt))?;
        if u < 0.0 {
            u += 2.0 * PI;
        }
        let mut v1 = oc.angle_with_ref(&xc, &oc.crossed(&zt))?;
        if v1 < 0.0 {
            v1 += 2.0 * PI;
        }
        let mut d2 = Dir2d::new(0.0, 1.0)?;
        if oc.crossed(&zt).dot(&xc.crossed(&yc)) < 0.0 {
            d2.reverse();
        }
        r.lin = Lin2d::new(Pnt2d::new(u, v1), d2);
    }
    r.done = true;
    Ok(r)
}
