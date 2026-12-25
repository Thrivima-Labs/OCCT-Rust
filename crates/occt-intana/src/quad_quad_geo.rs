//! IntAna_QuadQuadGeo (IntAna_QuadQuadGeo.hxx/.lxx/.cxx, IntAna_ResultType.hxx): intersections of two natural
//! quadrics (plane, cylinder, cone, sphere, torus) whose result is a set of conics, points or lines. When it is
//! not, the result type is `NoGeometricSolution` and the caller goes to IntAna_IntQuadQuad.
//!
//! Also holds the file's static helpers AxeOperator, DirToAx2, EstimDist and RefineDir, and the two bits of other
//! packages EstimDist calls (gce_MakePln from three points, ProjLib::Project(gp_Pln, gp_Lin)).

use crate::ana2d::AnaIntersection;
use crate::error::{Error, Result};
use crate::int_conic_quad::IntConicQuad;
use crate::util::{ax2, ax3, crossed, dir, dir2d, dir_v, epsilon, lin_normal, sin_alone, sin_cos, vec_angle};
use occt_gp::precision::{self, REAL_EPSILON, REAL_SMALL};
use occt_gp::{
    elclib, elslib, Ax1, Ax2, Circ, Cone, Cylinder, Dir, Elips, Hypr, Lin, Lin2d, Parab, Pln, Pnt, Pnt2d, Sphere,
    Torus, Vec2d, Vec3, XYZ,
};
use occt_math::poly::DirectPolynomialRoots;
use std::f64::consts::PI;


/// IntAna_ResultType
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum ResultType {
    Point = 0,
    Line = 1,
    Circle = 2,
    PointAndCircle = 3,
    Ellipse = 4,
    Parabola = 5,
    Hyperbola = 6,
    Empty = 7,
    Same = 8,
    NoGeometricSolution = 9,
}

// ------------------------------------------------------------------------------------------------------------
// AxeOperator
// ------------------------------------------------------------------------------------------------------------

/// AxeOperator: relative position of two axes.
struct AxeOperator {
    ptintersect: Pnt,
    axe1: Ax1,
    axe2: Ax1,
    thedistance: f64,
    theparallel: bool,
    thecoplanar: bool,
    #[allow(dead_code)]
    thenormal: bool,
    eps_distance: f64,
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn det33(a11: f64, a12: f64, a13: f64, a21: f64, a22: f64, a23: f64, a31: f64, a32: f64, a33: f64) -> f64 {
    a11 * (a22 * a33 - a32 * a23) - a21 * (a12 * a33 - a32 * a13) + a31 * (a12 * a23 - a22 * a13)
}

impl AxeOperator {
    fn new(a1: &Ax1, a2: &Ax1, eps_distance: f64, eps_axes_para: f64) -> AxeOperator {
        let mut v1 = *a1.direction();
        let mut v2 = *a2.direction();
        let p1 = *a1.location();
        let p2 = *a2.location();
        refine_dir(&mut v1);
        refine_dir(&mut v2);
        let mut thecoplanar = false;
        let theparallel = v1.is_parallel(&v2, eps_axes_para);
        let perp = a1.direction().xyz().crossed(a2.direction().xyz());
        let thedistance = if theparallel {
            Lin::new(*a1).distance(a2.location())
        } else {
            // gp_XYZ::Normalized, release build (no null check).
            let d = perp.modulus();
            let n = XYZ::new(perp.x / d, perp.y / d, perp.z / d);
            Vec3(n).dot(&Vec3::from_points(a1.location(), a2.location())).abs()
        };
        if thedistance < eps_distance {
            let d33 = det33(v1.x(), v1.y(), v1.z(), v2.x(), v2.y(), v2.z(), p1.x() - p2.x(), p1.y() - p2.y(), p1.z() - p2.z());
            if d33.abs() <= eps_distance {
                thecoplanar = true;
            }
        }
        let thenormal = v1.dot(&v2).abs() < eps_axes_para;
        let ptintersect = if thecoplanar && !theparallel {
            let smx = p2.x() - p1.x();
            let smy = p2.y() - p1.y();
            let smz = p2.z() - p1.z();
            let det1 = v1.y() * v2.x() - v1.x() * v2.y();
            let det2 = v1.z() * v2.y() - v1.y() * v2.z();
            let det3 = v1.z() * v2.x() - v1.x() * v2.z();
            let a = if det1 != 0.0 && (det1.abs() >= det2.abs() && det1.abs() >= det3.abs()) {
                (smy * v2.x() - smx * v2.y()) / det1
            } else if det2 != 0.0 && (det2.abs() >= det1.abs() && det2.abs() >= det3.abs()) {
                (smz * v2.y() - smy * v2.z()) / det2
            } else {
                (smz * v2.x() - smx * v2.z()) / det3
            };
            Pnt::new(p1.x() + a * v1.x(), p1.y() + a * v1.y(), p1.z() + a * v1.z())
        } else {
            Pnt::new(0.0, 0.0, 0.0)
        };
        AxeOperator {
            ptintersect,
            axe1: *a1,
            axe2: *a2,
            thedistance,
            theparallel,
            thecoplanar,
            thenormal,
            eps_distance,
        }
    }
    fn with_defaults(a1: &Ax1, a2: &Ax1) -> AxeOperator {
        AxeOperator::new(a1, a2, 1.0e-14, precision::angular())
    }
    #[inline]
    fn same(&self) -> bool {
        self.theparallel && (self.thedistance < self.eps_distance)
    }
    #[inline]
    fn intersect(&self) -> bool {
        self.thecoplanar && !self.theparallel
    }
    /// Distance(dist, Param1, Param2): leaves the outputs as they were when the determinant is 0.
    fn distance3(&self, dist: &mut f64, param1: &mut f64, param2: &mut f64) {
        let o1o2 = Vec3::from_points(self.axe1.location(), self.axe2.location());
        let u1 = *self.axe1.direction();
        let u2 = *self.axe2.direction();
        let n = crossed(&u1, &u2);
        let d = det33(u1.x(), u2.x(), n.x(), u1.y(), u2.y(), n.y(), u1.z(), u2.z(), n.z());
        if d != 0.0 {
            *dist = det33(u1.x(), u2.x(), o1o2.x(), u1.y(), u2.y(), o1o2.y(), u1.z(), u2.z(), o1o2.z()) / d;
            *param1 = det33(o1o2.x(), u2.x(), n.x(), o1o2.y(), u2.y(), n.y(), o1o2.z(), u2.z(), n.z()) / (-d);
            *param2 = det33(u1.x(), o1o2.x(), n.x(), u1.y(), o1o2.y(), n.y(), u1.z(), o1o2.z(), n.z()) / d;
        }
    }
}

/// RefineDir: snaps a direction that has a +-1 coordinate and another non-zero one onto that axis when the
/// +-1 is within RealEpsilon.
fn refine_dir(a_dir: &mut Dir) {
    let (x, y, z) = a_dir.coord();
    let mut ac = [x, y, z];
    let mut m = 0;
    let mut n = 0;
    for &c in &ac {
        if c == 1. || c == -1. {
            m += 1;
        } else if c != 0. {
            n += 1;
        }
    }
    if m != 0 && n != 0 {
        let a_eps = REAL_EPSILON;
        let a_r1 = 1. - a_eps;
        let a_r2 = 1. + a_eps;
        for k in 0..3 {
            let pos = ac[k] > 0.;
            let a_num = if pos { ac[k] } else { -ac[k] };
            if a_num > a_r1 && a_num < a_r2 {
                ac[k] = if pos { 1. } else { -1. };
                ac[(k + 1) % 3] = 0.;
                ac[(k + 2) % 3] = 0.;
                break;
            }
        }
        *a_dir = dir(XYZ::new(ac[0], ac[1], ac[2]));
    }
}

/// DirToAx2: a gp_Ax2 with main direction D and an X direction from the smallest coordinate of D.
fn dir_to_ax2(p: &Pnt, d: &Dir) -> Ax2 {
    let x = d.x();
    let ax = x.abs();
    let y = d.y();
    let ay = y.abs();
    let z = d.z();
    let az = z.abs();
    if ax == 0.0 || (ax < ay && ax < az) {
        ax2(*p, *d, dir(XYZ::new(0.0, -z, y)))
    } else if ay == 0.0 || (ay < ax && ay < az) {
        ax2(*p, *d, dir(XYZ::new(-z, 0.0, x)))
    } else {
        ax2(*p, *d, dir(XYZ::new(-y, x, 0.0)))
    }
}

/// gce_MakePln(P1, P2, P3): None when the points are colinear (|V1 ^ V2| < gp::Resolution()).
fn gce_make_pln_3p(p1: &Pnt, p2: &Pnt, p3: &Pnt) -> Option<Pln> {
    let v1 = XYZ::new(p2.x() - p1.x(), p2.y() - p1.y(), p2.z() - p1.z());
    let v2 = XYZ::new(p3.x() - p1.x(), p3.y() - p1.y(), p3.z() - p1.z());
    let norm = v1.crossed(v2);
    if norm.modulus() < REAL_SMALL {
        return None;
    }
    Some(Pln::new(ax3(*p1, dir(norm), dir(v1))))
}

/// ProjLib::Project(gp_Pln, gp_Lin) (ProjLib_Plane::Project(gp_Lin), EvalPnt2d / EvalDir2d).
fn projlib_project_lin(pl: &Pln, l: &Lin) -> Lin2d {
    let xd = Vec3::from_dir(pl.position().x_direction());
    let yd = Vec3::from_dir(pl.position().y_direction());
    let op = Vec3::from_points(pl.location(), l.location());
    let p2d = Pnt2d::new(op.dot(&xd), op.dot(&yd));
    let d = l.direction();
    let d2d = dir2d(d.dot(pl.position().x_direction()), d.dot(pl.position().y_direction()));
    Lin2d::new(p2d, d2d)
}

/// EstimDist: the minimal distance from an apex to a solution, for two cones with coplanar axes.
fn estim_dist(con1: &Cone, con2: &Cone) -> f64 {
    let pa1 = con1.apex();
    let pa2 = con2.apex();
    let p3 = Pnt(pa1.xyz() + con1.position().direction().xyz());
    let Some(pln) = gce_make_pln_3p(&pa1, &pa2, &p3) else {
        return precision::infinite();
    };
    let ax1 = Lin::from_pnt_dir(pa1, *con1.position().direction());
    let ax12d = projlib_project_lin(&pln, &ax1);
    let ang1 = con1.semi_angle();
    let lines1 = [ax12d.rotated(ax12d.location(), ang1), ax12d.rotated(ax12d.location(), -ang1)];
    let ax2_ = Lin::from_pnt_dir(pa2, *con2.position().direction());
    let ax22d = projlib_project_lin(&pln, &ax2_);
    let ang2 = con2.semi_angle();
    let lines2 = [ax22d.rotated(ax22d.location(), ang2), ax22d.rotated(ax22d.location(), -ang2)];
    let mut min_dist = [precision::infinite(), precision::infinite()];
    let mut inter = AnaIntersection::default();
    for l1 in &lines1 {
        for l2 in &lines2 {
            inter.perform_lin_lin(l1, l2);
            if inter.is_done() {
                for ip in inter.points() {
                    let par1 = ip.param_on_first().abs();
                    min_dist[0] = par1.min_c(min_dist[0]);
                    let par2 = ip.param_on_second().unwrap_or(0.0).abs();
                    min_dist[1] = par2.min_c(min_dist[1]);
                }
            }
        }
    }
    min_dist[0].max_c(min_dist[1])
}

trait StdMinMax {
    fn min_c(self, o: f64) -> f64;
    fn max_c(self, o: f64) -> f64;
}
impl StdMinMax for f64 {
    /// std::min(self, o)
    #[inline]
    fn min_c(self, o: f64) -> f64 {
        if o < self {
            o
        } else {
            self
        }
    }
    /// std::max(self, o)
    #[inline]
    fn max_c(self, o: f64) -> f64 {
        if self < o {
            o
        } else {
            self
        }
    }
}

// ------------------------------------------------------------------------------------------------------------
// IntAna_QuadQuadGeo
// ------------------------------------------------------------------------------------------------------------

/// IntAna_QuadQuadGeo
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QuadQuadGeo {
    pub(crate) done: bool,
    pub(crate) nbint: i32,
    pub(crate) typeres: ResultType,
    pub(crate) pt1: Pnt,
    pub(crate) pt2: Pnt,
    pub(crate) pt3: Pnt,
    pub(crate) pt4: Pnt,
    pub(crate) dir1: Dir,
    pub(crate) dir2: Dir,
    pub(crate) dir3: Dir,
    pub(crate) dir4: Dir,
    pub(crate) param1: f64,
    pub(crate) param2: f64,
    pub(crate) param3: f64,
    pub(crate) param4: f64,
    pub(crate) param1bis: f64,
    pub(crate) param2bis: f64,
    eps_distance: f64,
    eps_angle_cone: f64,
    eps_mini_circle_radius: f64,
    eps_cylinder_delta_radius: f64,
    eps_cylinder_delta_distance: f64,
    eps_axes_para: f64,
    common_gen: bool,
    p_char: Pnt,
}

impl Default for QuadQuadGeo {
    /// IntAna_QuadQuadGeo(): not done, everything 0, InitTolerances().
    fn default() -> Self {
        QuadQuadGeo {
            done: false,
            nbint: 0,
            typeres: ResultType::Empty,
            pt1: Pnt::new(0., 0., 0.),
            pt2: Pnt::new(0., 0., 0.),
            pt3: Pnt::new(0., 0., 0.),
            pt4: Pnt::new(0., 0., 0.),
            dir1: Dir::default(),
            dir2: Dir::default(),
            dir3: Dir::default(),
            dir4: Dir::default(),
            param1: 0.,
            param2: 0.,
            param3: 0.,
            param4: 0.,
            param1bis: 0.,
            param2bis: 0.,
            eps_distance: 1.0e-14,
            eps_angle_cone: precision::angular(),
            eps_mini_circle_radius: 0.01 * precision::confusion(),
            eps_cylinder_delta_radius: 1.0e-13,
            eps_cylinder_delta_distance: precision::confusion(),
            eps_axes_para: precision::angular(),
            common_gen: false,
            p_char: Pnt::new(0., 0., 0.),
        }
    }
}

/// The raw state of an IntAna_QuadQuadGeo, for comparisons with OCCT's protected fields.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QuadQuadGeoState {
    pub done: bool,
    pub nbint: i32,
    pub typeres: ResultType,
    pub pts: [Pnt; 4],
    pub dirs: [Dir; 4],
    /// param1..param4, param1bis, param2bis
    pub params: [f64; 6],
    pub common_gen: bool,
    pub p_char: Pnt,
}

macro_rules! qqg_ctor {
    ($(#[$m:meta])* $name:ident, $perform:ident, ($($a:ident: $t:ty),*)) => {
        $(#[$m])*
        pub fn $name($($a: $t),*) -> QuadQuadGeo {
            let mut s = QuadQuadGeo::default();
            s.$perform($($a),*);
            s
        }
    };
}

impl QuadQuadGeo {
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Pln, gp_Pln, TolAng, Tol)
        pln_pln, perform_pln_pln, (p1: &Pln, p2: &Pln, tolang: f64, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Pln, gp_Cylinder, Tolang, Tol, H)
        pln_cylinder, perform_pln_cylinder, (p: &Pln, cl: &Cylinder, tolang: f64, tol: f64, h: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Pln, gp_Sphere)
        pln_sphere, perform_pln_sphere, (p: &Pln, s: &Sphere));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Pln, gp_Cone, Tolang, Tol)
        pln_cone, perform_pln_cone, (p: &Pln, co: &Cone, tolang: f64, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Cylinder, gp_Cylinder, Tol)
        cylinder_cylinder, perform_cylinder_cylinder, (c1: &Cylinder, c2: &Cylinder, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Cylinder, gp_Sphere, Tol)
        cylinder_sphere, perform_cylinder_sphere, (c: &Cylinder, s: &Sphere, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Cylinder, gp_Cone, Tol)
        cylinder_cone, perform_cylinder_cone, (c: &Cylinder, co: &Cone, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Sphere, gp_Sphere, Tol)
        sphere_sphere, perform_sphere_sphere, (s1: &Sphere, s2: &Sphere, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Sphere, gp_Cone, Tol)
        sphere_cone, perform_sphere_cone, (s: &Sphere, co: &Cone, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Cone, gp_Cone, Tol)
        cone_cone, perform_cone_cone, (c1: &Cone, c2: &Cone, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Pln, gp_Torus, Tol)
        pln_torus, perform_pln_torus, (p: &Pln, t: &Torus, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Cylinder, gp_Torus, Tol)
        cylinder_torus, perform_cylinder_torus, (c: &Cylinder, t: &Torus, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Cone, gp_Torus, Tol)
        cone_torus, perform_cone_torus, (c: &Cone, t: &Torus, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Sphere, gp_Torus, Tol)
        sphere_torus, perform_sphere_torus, (s: &Sphere, t: &Torus, tol: f64));
    qqg_ctor!(
        /// IntAna_QuadQuadGeo(gp_Torus, gp_Torus, Tol)
        torus_torus, perform_torus_torus, (t1: &Torus, t2: &Torus, tol: f64));

    /// The raw state (OCCT's protected fields).
    pub fn state(&self) -> QuadQuadGeoState {
        QuadQuadGeoState {
            done: self.done,
            nbint: self.nbint,
            typeres: self.typeres,
            pts: [self.pt1, self.pt2, self.pt3, self.pt4],
            dirs: [self.dir1, self.dir2, self.dir3, self.dir4],
            params: [self.param1, self.param2, self.param3, self.param4, self.param1bis, self.param2bis],
            common_gen: self.common_gen,
            p_char: self.p_char,
        }
    }

    // --------------------------------------------------------------------------------------------------------
    // Perform
    // --------------------------------------------------------------------------------------------------------

    /// Perform(gp_Pln, gp_Pln, TolAng, Tol)
    pub fn perform_pln_pln(&mut self, p1: &Pln, p2: &Pln, tolang: f64, tol: f64) {
        self.done = false;
        self.param2bis = 0.;
        let (a1, b1, c1, d1) = p1.coefficients();
        let (a2, b2, c2, d2) = p2.coefficients();
        let vn1 = Vec3(XYZ::new(a1, b1, c1));
        let vn2 = Vec3(XYZ::new(a2, b2, c2));
        let vd = vn1.crossed(&vn2);
        let loc_p1 = *p1.location();
        let loc_p2 = *p2.location();
        let dist1 = a2 * loc_p1.x() + b2 * loc_p1.y() + c2 * loc_p1.z() + d2;
        let dist2 = a1 * loc_p2.x() + b1 * loc_p2.y() + c1 * loc_p2.z() + d1;
        let mvd = vd.magnitude();
        if mvd <= tolang {
            self.typeres =
                if dist1.abs() <= tol && dist2.abs() <= tol { ResultType::Same } else { ResultType::Empty };
        } else {
            let a_eps = 1.0e-16;
            let mut denom = a1 * a2 + b1 * b2 + c1 * c2;
            let denom2 = denom * denom;
            let ddenom = 1. - denom2;
            denom = if ddenom.abs() <= a_eps { a_eps } else { ddenom };
            let par1 = dist1 / denom;
            let par2 = -dist2 / denom;
            let inter1 = vn1.crossed(&vd);
            let inter2 = vn2.crossed(&vd);
            let x1 = loc_p1.x() + par1 * inter1.x();
            let y1 = loc_p1.y() + par1 * inter1.y();
            let z1 = loc_p1.z() + par1 * inter1.z();
            let x2 = loc_p2.x() + par2 * inter2.x();
            let y2 = loc_p2.y() + par2 * inter2.y();
            let z2 = loc_p2.z() + par2 * inter2.z();
            self.pt1 = Pnt::new((x1 + x2) * 0.5, (y1 + y2) * 0.5, (z1 + z2) * 0.5);
            self.dir1 = dir_v(vd);
            self.typeres = ResultType::Line;
            self.nbint = 1;
            // A small angle between the planes puts the origin off by ~1e-4: refine it.
            let tresh_ang = 2.0e-6;
            let tresh_dist = 1.0e-12;
            if mvd < tresh_ang {
                let pt1 = self.pt1;
                let dist_1 = a1 * pt1.x() + b1 * pt1.y() + c1 * pt1.z() + d1;
                let dist_2 = a2 * pt1.x() + b2 * pt1.y() + c2 * pt1.z() + d2;
                if dist_1.abs() > tresh_dist || dist_2.abs() > tresh_dist {
                    let dn1 = dir_v(vn1);
                    let l1 = Lin::from_pnt_dir(pt1, dn1);
                    let mut icq = IntConicQuad::default();
                    icq.perform_lin_pln(&l1, p1, tolang, tol, 0.0);
                    if !icq.is_done() {
                        return;
                    }
                    // The line runs along the plane normal: never parallel, so Point(1) cannot throw.
                    let pnt1 = icq.point1();
                    let dl2 = crossed(&self.dir1, &dn1);
                    let l2 = Lin::from_pnt_dir(pnt1, dl2);
                    icq.perform_lin_pln(&l2, p2, tolang, tol, 0.0);
                    if !icq.is_done() {
                        return;
                    }
                    if icq.parallel_raw() {
                        return;
                    }
                    self.pt1 = icq.point1();
                }
            }
        }
        self.done = true;
    }

    /// Perform(gp_Pln, gp_Cylinder, Tolang, Tol, H)
    pub fn perform_pln_cylinder(&mut self, p: &Pln, cl: &Cylinder, tolang_in: f64, tol: f64, h: f64) {
        self.done = false;
        self.param2bis = 0.0;
        let radius = cl.radius();
        let axec = Lin::new(*cl.axis());
        let normp = p.axis().direction().xyz();
        let (a, b, c, d) = p.coefficients();
        let (x, y, z) = axec.location().coord();
        let dist = a * x + b * y + c * z + d;
        let mut tolang = tolang_in;
        let mut toltang = tol;
        let mut newparams = false;
        let ldv = Vec3::from_dir(axec.direction());
        let npv = Vec3(normp);
        let d_a = vec_angle(&ldv, &npv).abs();
        if d_a > PI / 4. {
            let dang = vec_angle(&ldv, &npv).abs() - PI / 2.;
            let dangle = dang.abs();
            if dangle > tolang_in {
                let sinda = sin_alone(dangle).abs();
                let dif = (sinda - tol).abs();
                if dif < tol || (h > 0. && sinda * h < 2. * tol) {
                    tolang = sinda * 2.;
                    toltang = tol.max_c(sinda * h * 1.01);
                    newparams = true;
                }
            }
        }
        self.nbint = 0;
        let inter = IntConicQuad::lin_pln(&axec, p, tolang, toltang, h);
        if inter.parallel_raw() {
            self.typeres = ResultType::Line;
            let omega = XYZ::new(x - dist * a, y - dist * b, z - dist * c);
            if (dist.abs() - radius).abs() < tol {
                self.nbint = 1;
                self.pt1 = Pnt(omega);
                if newparams {
                    let omega_xyz = XYZ::new(x, y, z);
                    let trnsl = omega_xyz + 100. * axec.direction().xyz();
                    let (xt, yt, zt) = trnsl.coord();
                    let distt = a * xt + b * yt + c * zt + d;
                    let omega1 = XYZ::new(trnsl.x - distt * a, trnsl.y - distt * b, trnsl.z - distt * c);
                    let ppt1 = Pnt(omega1);
                    self.dir1 = dir_v(Vec3::from_points(&self.pt1, &ppt1));
                } else {
                    self.dir1 = *axec.direction();
                }
            } else if dist.abs() < radius {
                self.nbint = 2;
                let hh = (radius * radius - dist * dist).sqrt();
                let axey = axec.direction().xyz().crossed(normp);
                self.pt1 = Pnt(omega - hh * axey);
                self.pt2 = Pnt(omega + hh * axey);
                if newparams {
                    let omega_xyz = XYZ::new(x, y, z);
                    let trnsl = omega_xyz + 100. * axec.direction().xyz();
                    let (xt, yt, zt) = trnsl.coord();
                    let distt = a * xt + b * yt + c * zt + d;
                    let sqrt_arg = radius * radius - distt * distt;
                    let ht = if sqrt_arg > 0. { sqrt_arg.sqrt() } else { 0. };
                    let omega1 = XYZ::new(trnsl.x - distt * a, trnsl.y - distt * b, trnsl.z - distt * c);
                    let ppt1 = Pnt(omega1 - ht * axey);
                    let ppt2 = Pnt(omega1 + ht * axey);
                    self.dir1 = dir_v(Vec3::from_points(&self.pt1, &ppt1));
                    self.dir2 = dir_v(Vec3::from_points(&self.pt2, &ppt2));
                } else {
                    self.dir1 = *axec.direction();
                    self.dir2 = *axec.direction();
                }
            } else {
                self.typeres = ResultType::Empty;
            }
        } else {
            self.nbint = 1;
            let axey = normp.crossed(axec.direction().xyz());
            let sint = axey.modulus();
            // Not parallel: IntConicQuad(gp_Lin, gp_Pln) then always has one point.
            self.pt1 = inter.point1();
            if sint < tol / radius {
                self.typeres = ResultType::Circle;
                self.dir1 = *axec.direction();
                self.dir2 = *cl.position().x_direction();
                self.param1 = radius;
            } else {
                self.typeres = ResultType::Ellipse;
                let cost = axec.direction().xyz().dot(normp).abs();
                let axex = axey.crossed(normp);
                self.dir1 = dir(normp);
                self.dir2 = dir(axex);
                self.param1 = radius / cost;
                self.param1bis = radius;
            }
        }
        self.done = true;
    }

    /// Perform(gp_Pln, gp_Cone, Tolang, Tol)
    pub fn perform_pln_cone(&mut self, p: &Pln, co: &Cone, tolang: f64, tol: f64) {
        self.done = false;
        self.nbint = 0;
        let axec = Lin::new(*co.axis());
        let (a, b, c, d) = p.coefficients();
        let apex = co.apex();
        let (x, y, z) = apex.coord();
        let mut dist = a * x + b * y + c * z + d;
        let mut normp = p.axis().direction().xyz();
        if !p.direct() {
            normp.reverse();
        }
        let mut axey = normp.crossed(co.axis().direction().xyz());
        let mut axex = axey.crossed(normp);
        let angl = co.semi_angle();
        let (s_angl, cosa) = sin_cos(angl);
        let sina = s_angl.abs();
        let sint = axey.modulus();
        let cost = co.axis().direction().xyz().dot(normp).abs();
        let costa = cost * cosa - sint * sina;
        if dist.abs() < tol {
            if costa.abs() < tolang {
                self.typeres = ResultType::Line;
                self.nbint = 1;
                let mut ptonaxe = apex.xyz() + 10. * co.axis().direction().xyz();
                dist = a * ptonaxe.x + b * ptonaxe.y + c * ptonaxe.z + d;
                ptonaxe -= dist * normp;
                self.pt1 = apex;
                self.dir1 = dir(ptonaxe - self.pt1.xyz());
            } else if cost < sina {
                self.typeres = ResultType::Line;
                self.nbint = 2;
                self.pt1 = apex;
                self.pt2 = apex;
                let dh = (sina * sina - cost * cost).sqrt() / cosa;
                self.dir1 = dir(axex + dh * axey);
                self.dir2 = dir(axex - dh * axey);
            } else {
                self.typeres = ResultType::Point;
                self.nbint = 1;
                self.pt1 = apex;
            }
        } else if cost < tolang {
            self.typeres = ResultType::Hyperbola;
            self.nbint = 2;
            self.pt1 = Pnt(apex.xyz() - dist * normp);
            self.pt2 = self.pt1;
            self.dir1 = dir(normp);
            self.dir2 = dir(axex);
            let p1 = (dist / angl.tan()).abs();
            self.param1 = p1;
            self.param2 = p1;
            self.param1bis = dist.abs();
            self.param2bis = dist.abs();
        } else {
            let inter = IntConicQuad::lin_pln(&axec, p, tolang, 0.0, 0.0);
            // "we necessarily have 1 point"
            let center = inter.point1();
            let distance = apex.distance(&center);
            if inter.param1() + co.ref_radius() / angl.tan() < 0. {
                axex.reverse();
                axey.reverse();
            }
            if costa.abs() < tolang {
                self.typeres = ResultType::Parabola;
                self.nbint = 1;
                let deltacenter = distance / 2. / cosa;
                axex = normalize(axex);
                self.pt1 = Pnt(center.xyz() - deltacenter * axex);
                self.dir1 = dir(normp);
                self.dir2 = dir(axex);
                self.param1 = deltacenter * sina * sina;
            } else if sint < tolang {
                self.typeres = ResultType::Circle;
                self.nbint = 1;
                self.pt1 = center;
                self.dir1 = *co.position().direction();
                self.dir2 = *co.position().x_direction();
                self.param1 = apex.distance(&center) * angl.tan().abs();
            } else if cost < sina {
                self.typeres = ResultType::Hyperbola;
                self.nbint = 2;
                axex = normalize(axex);
                let deltacenter = sint * sina * sina * distance / (sina * sina - cost * cost);
                self.pt1 = Pnt(center.xyz() - deltacenter * axex);
                self.pt2 = self.pt1;
                self.dir1 = dir(normp);
                self.dir2 = dir(axex);
                let p1 = cost * sina * cosa * distance / (sina * sina - cost * cost);
                self.param1 = p1;
                self.param2 = p1;
                let pb = cost * sina * distance / (sina * sina - cost * cost).sqrt();
                self.param1bis = pb;
                self.param2bis = pb;
            } else {
                self.typeres = ResultType::Ellipse;
                self.nbint = 1;
                let radius = cost * sina * cosa * distance / (cost * cost - sina * sina);
                let deltacenter = sint * sina * sina * distance / (cost * cost - sina * sina);
                axex = normalize(axex);
                self.pt1 = Pnt(center.xyz() + deltacenter * axex);
                self.dir1 = dir(normp);
                self.dir2 = dir(axex);
                self.param1 = radius;
                self.param1bis = cost * sina * distance / (cost * cost - sina * sina).sqrt();
            }
        }
        // Too extreme conics go to the biparametric method.
        const ELLIPSE_LIMIT: f64 = 1.0e9;
        const HYPERBOLA_LIMIT: f64 = 2.0e6;
        if self.typeres == ResultType::Ellipse
            && self.nbint >= 1
            && (self.param1.abs() > ELLIPSE_LIMIT || self.param1bis.abs() > ELLIPSE_LIMIT)
        {
            self.done = false;
            return;
        }
        if self.typeres == ResultType::Hyperbola
            && self.nbint >= 2
            && (self.param2.abs() > HYPERBOLA_LIMIT || self.param2bis.abs() > HYPERBOLA_LIMIT)
        {
            self.done = false;
            return;
        }
        if self.typeres == ResultType::Hyperbola
            && self.nbint >= 1
            && (self.param1.abs() > HYPERBOLA_LIMIT || self.param1bis.abs() > HYPERBOLA_LIMIT)
        {
            self.done = false;
            return;
        }
        self.done = true;
    }

    /// Perform(gp_Pln, gp_Sphere)
    pub fn perform_pln_sphere(&mut self, p: &Pln, s: &Sphere) {
        self.done = false;
        self.nbint = 0;
        self.typeres = ResultType::Empty;
        let (a, b, c, d) = p.coefficients();
        let (x, y, z) = s.location().coord();
        let radius = s.radius();
        let dist = a * x + b * y + c * z + d;
        if (dist.abs() - radius).abs() < epsilon(radius) {
            self.nbint = 1;
            self.typeres = ResultType::Point;
            self.pt1 = Pnt::new(x - dist * a, y - dist * b, z - dist * c);
        } else if dist.abs() < radius {
            self.nbint = 1;
            self.typeres = ResultType::Circle;
            self.pt1 = Pnt::new(x - dist * a, y - dist * b, z - dist * c);
            self.dir1 = *p.axis().direction();
            if !p.direct() {
                self.dir1.reverse();
            }
            self.dir2 = *p.position().x_direction();
            self.param1 = (radius * radius - dist * dist).sqrt();
        }
        self.param2bis = 0.0;
        self.done = true;
    }

    /// Perform(gp_Cylinder, gp_Cylinder, Tol)
    pub fn perform_cylinder_cylinder(&mut self, cyl1: &Cylinder, cyl2: &Cylinder, tol: f64) {
        self.done = true;
        let a1a2 = AxeOperator::new(cyl1.axis(), cyl2.axis(), self.eps_cylinder_delta_distance, self.eps_axes_para);
        let r1 = cyl1.radius();
        let r2 = cyl2.radius();
        let rmr = if r1 > r2 { r1 - r2 } else { r2 - r1 };
        let rmax = if r1 > r2 { r1 } else { r2 };
        let rmr_relative = rmr / rmax;
        let dist_a1a2 = a1a2.thedistance;
        if a1a2.theparallel {
            if dist_a1a2 <= tol {
                self.typeres = if rmr <= tol { ResultType::Same } else { ResultType::Empty };
            } else {
                let p1 = *cyl1.location();
                let p2t = *cyl2.location();
                let dir_cyl = *cyl1.position().direction();
                let proj = Vec3::from_dir(&dir_cyl).dot(&Vec3::from_points(&p1, &p2t));
                let p2 = Pnt::new(
                    p2t.x() - proj * dir_cyl.x(),
                    p2t.y() - proj * dir_cyl.y(),
                    p2t.z() - proj * dir_cyl.z(),
                );
                let r1pr2 = r1 + r2;
                if dist_a1a2 > (r1pr2 + tol) {
                    self.typeres = ResultType::Empty;
                    self.nbint = 0;
                } else if (r1pr2 - dist_a1a2) <= REAL_SMALL {
                    self.typeres = ResultType::Line;
                    self.nbint = 1;
                    self.dir1 = dir_cyl;
                    let r1_r1pr2 = r1 / r1pr2;
                    self.pt1 = Pnt::new(
                        p1.x() + r1_r1pr2 * (p2.x() - p1.x()),
                        p1.y() + r1_r1pr2 * (p2.y() - p1.y()),
                        p1.z() + r1_r1pr2 * (p2.z() - p1.z()),
                    );
                } else if dist_a1a2 > rmr {
                    self.typeres = ResultType::Line;
                    self.nbint = 2;
                    self.dir1 = dir_cyl;
                    self.dir2 = self.dir1;
                    let r1r1 = r1 * r1;
                    let a_cos = 0.5 * (r1r1 - r2 * r2 + dist_a1a2 * dist_a1a2) / (r1 * dist_a1a2);
                    let a_sin2 = 1. - a_cos * a_cos;
                    let is_tangent = (4.0 * r1r1 * a_sin2) < tol * tol;
                    let dir_a1a2 = Vec3((p2.xyz() - p1.xyz()).divided(dist_a1a2));
                    if is_tangent {
                        self.nbint = 1;
                        self.pt1 = Pnt(p1.xyz() + dir_a1a2.0 * r1 * a_cos);
                    } else {
                        let a_sin = a_sin2.sqrt();
                        let x_dir = *cyl1.position().x_direction();
                        let y_dir = *cyl1.position().y_direction();
                        let r1x = r1 * x_dir.xyz();
                        let r1y = r1 * y_dir.xyz();
                        let dx = dir_a1a2.dot(&Vec3::from_dir(&x_dir));
                        let dy = dir_a1a2.dot(&Vec3::from_dir(&y_dir));
                        let mut ndx = dx * a_cos - dy * a_sin;
                        let mut ndy = dy * a_cos + dx * a_sin;
                        self.pt1 = Pnt(p1.xyz() + ndx * r1x + ndy * r1y);
                        ndx = dx * a_cos + dy * a_sin;
                        ndy = dy * a_cos - dx * a_sin;
                        self.pt2 = Pnt(p1.xyz() + ndx * r1x + ndy * r1y);
                    }
                } else if dist_a1a2 > (rmr - tol) {
                    self.typeres = ResultType::Line;
                    self.nbint = 1;
                    self.dir1 = dir_cyl;
                    let mut r1_rmr = r1 / rmr;
                    if r1 < r2 {
                        r1_rmr = -r1_rmr;
                    }
                    self.pt1 = Pnt::new(
                        p1.x() + r1_rmr * (p2.x() - p1.x()),
                        p1.y() + r1_rmr * (p2.y() - p1.y()),
                        p1.z() + r1_rmr * (p2.z() - p1.z()),
                    );
                } else {
                    self.nbint = 0;
                    self.typeres = ResultType::Empty;
                }
            }
        } else if rmr_relative <= self.eps_cylinder_delta_radius && a1a2.intersect() {
            self.typeres = ResultType::Ellipse;
            self.nbint = 2;
            let dir_cyl1 = *cyl1.position().direction();
            let dir_cyl2 = *cyl2.position().direction();
            self.pt1 = a1a2.ptintersect;
            self.pt2 = a1a2.ptintersect;
            let mut a = dir_cyl1.angle(&dir_cyl2);
            let b = sin_alone(0.5 * (PI - a)).abs();
            a = sin_alone(0.5 * a).abs();
            if a == 0.0 || b == 0.0 {
                self.typeres = ResultType::Same;
                return;
            }
            let dircyl1 = Vec3::from_dir(&dir_cyl1);
            let dircyl2 = Vec3::from_dir(&dir_cyl2);
            self.dir1 = dir_v(dircyl1.added(&dircyl2));
            self.dir2 = dir_v(dircyl1.subtracted(&dircyl2));
            self.param2 = cyl1.radius() / a;
            self.param1 = cyl1.radius() / b;
            self.param2bis = cyl1.radius();
            self.param1bis = cyl1.radius();
            if self.param1 < self.param1bis {
                std::mem::swap(&mut self.param1, &mut self.param1bis);
            }
            if self.param2 < self.param2bis {
                std::mem::swap(&mut self.param2, &mut self.param2bis);
            }
        } else if (dist_a1a2 - cyl1.radius() - cyl2.radius()).abs() < tol {
            self.typeres = ResultType::Point;
            // Uninitialised in OCCT; only read back when AxeOperator::Distance leaves them (null determinant).
            let (mut dd, mut p1, mut p2) = (0.0, 0.0, 0.0);
            let mut d1 = *cyl1.axis().direction();
            let d2 = *cyl2.axis().direction();
            a1a2.distance3(&mut dd, &mut p1, &mut p2);
            let p = *cyl1.axis().location();
            let pp1 = Pnt::new(p.x() - p1 * d1.x(), p.y() - p1 * d1.y(), p.z() - p1 * d1.z());
            let p = *cyl2.axis().location();
            let pp2 = Pnt::new(p.x() - p2 * d2.x(), p.y() - p2 * d2.y(), p.z() - p2 * d2.z());
            d1 = dir_v(Vec3::from_points(&pp1, &pp2));
            let p1r = cyl1.radius();
            self.pt1 = Pnt::new(pp1.x() + p1r * d1.x(), pp1.y() + p1r * d1.y(), pp1.z() + p1r * d1.z());
            self.nbint = 1;
        } else {
            self.typeres = ResultType::NoGeometricSolution;
        }
    }

    /// Perform(gp_Cylinder, gp_Cone, Tol): only the coaxial case is geometric.
    pub fn perform_cylinder_cone(&mut self, cyl: &Cylinder, con: &Cone, _tol: f64) {
        self.done = true;
        let a1a2 = AxeOperator::with_defaults(cyl.axis(), con.axis());
        if a1a2.same() {
            let pt = con.apex();
            let dist = cyl.radius() / con.semi_angle().tan();
            let d = *cyl.position().direction();
            self.pt1 = Pnt::new(pt.x() + dist * d.x(), pt.y() + dist * d.y(), pt.z() + dist * d.z());
            self.pt2 = Pnt::new(pt.x() - dist * d.x(), pt.y() - dist * d.y(), pt.z() - dist * d.z());
            self.dir1 = d;
            self.dir2 = d;
            self.param1 = cyl.radius();
            self.param2 = cyl.radius();
            self.nbint = 2;
            self.typeres = ResultType::Circle;
        } else {
            self.typeres = ResultType::NoGeometricSolution;
        }
    }

    /// Perform(gp_Cylinder, gp_Sphere, Tol): only a sphere centred on the axis is geometric.
    ///
    /// Departure from OCCT 8.0.2, which asks for the centre to be on the axis exactly
    /// (distance 0.0) and for the sphere to be at least as wide as the cylinder exactly: a
    /// centre within `tol` of the axis counts as on it, and radii within `tol` of each other
    /// give the one circle the two touch along. A ball slid along a path meets the next
    /// move's ball, centred on its own axis only to rounding, along such a circle; the exact
    /// test sent that pair to the marching code, which made a curve of tolerance 4.6 there.
    pub fn perform_cylinder_sphere(&mut self, cyl: &Cylinder, sph: &Sphere, tol: f64) {
        self.done = true;
        let mut pt = *sph.location();
        let a1a2 = AxeOperator::with_defaults(cyl.axis(), sph.position().axis());
        let on_axis = (a1a2.intersect() && pt.distance(&a1a2.ptintersect) == 0.0) || a1a2.same();
        let near_axis = !on_axis && tol > 0.0 && Lin::new(*cyl.axis()).distance(&pt) <= tol;
        if on_axis || near_axis {
            if near_axis {
                // centre the circles on the axis, so that they lie on the cylinder
                let d = cyl.position().direction();
                let loc = cyl.location();
                let s = (pt.x() - loc.x()) * d.x()
                    + (pt.y() - loc.y()) * d.y()
                    + (pt.z() - loc.z()) * d.z();
                pt = Pnt::new(
                    loc.x() + s * d.x(),
                    loc.y() + s * d.y(),
                    loc.z() + s * d.z(),
                );
            }
            let touching = (sph.radius() - cyl.radius()).abs() <= tol;
            if sph.radius() < cyl.radius() && !touching {
                self.typeres = ResultType::Empty;
            } else {
                let dist = if touching {
                    0.0
                } else {
                    (sph.radius() * sph.radius() - cyl.radius() * cyl.radius()).sqrt()
                };
                let d = *cyl.position().direction();
                self.dir1 = d;
                self.dir2 = d;
                self.typeres = ResultType::Circle;
                self.pt1 = Pnt::new(pt.x() + dist * d.x(), pt.y() + dist * d.y(), pt.z() + dist * d.z());
                self.nbint = 1;
                self.param1 = cyl.radius();
                if dist > REAL_EPSILON {
                    self.pt2 = Pnt::new(pt.x() - dist * d.x(), pt.y() - dist * d.y(), pt.z() - dist * d.z());
                    self.param2 = cyl.radius();
                    self.nbint = 2;
                }
            }
        } else {
            self.typeres = ResultType::NoGeometricSolution;
        }
    }

    /// Fills the result from a plane/cone intersection (cone/cone cases 2 and 4).
    fn take_pln_cone(&mut self, inter: &QuadQuadGeo, with_parabola: bool, with_line: bool) -> Result<()> {
        match inter.typeres {
            ResultType::Ellipse => {
                self.typeres = ResultType::Ellipse;
                let e = inter.ellipse(1)?;
                self.pt1 = *e.location();
                self.dir1 = *e.position().direction();
                self.dir2 = *e.position().x_direction();
                self.param1 = e.major_radius();
                self.param1bis = e.minor_radius();
                self.nbint = 1;
            }
            ResultType::Circle => {
                self.typeres = ResultType::Circle;
                let c = inter.circle(1)?;
                self.pt1 = *c.location();
                self.dir1 = *c.position().x_direction();
                self.dir2 = *c.position().y_direction();
                self.param1 = c.radius();
                self.nbint = 1;
            }
            ResultType::Parabola if with_parabola => {
                self.typeres = ResultType::Parabola;
                let prb = inter.parabola(1)?;
                self.pt1 = *prb.location();
                self.dir1 = *prb.position().direction();
                self.dir2 = *prb.position().x_direction();
                self.param1 = prb.focal();
                self.nbint = 1;
            }
            ResultType::Hyperbola => {
                self.typeres = ResultType::Hyperbola;
                let h = inter.hyperbola(1)?;
                self.pt1 = *h.location();
                self.pt2 = self.pt1;
                self.dir1 = *h.position().direction();
                self.dir2 = *h.position().x_direction();
                self.param1 = h.major_radius();
                self.param2 = self.param1;
                self.param1bis = h.minor_radius();
                self.param2bis = self.param1bis;
                self.nbint = 2;
            }
            ResultType::Line if with_line => {
                self.typeres = ResultType::Line;
                let l = inter.line(1)?;
                self.pt1 = *l.location();
                self.pt2 = self.pt1;
                self.dir1 = *l.position().direction();
                self.dir2 = self.dir1;
                self.param1 = 0.0;
                self.param2 = 0.0;
                self.param1bis = 0.0;
                self.param2bis = 0.0;
                self.nbint = 2;
            }
            _ => self.typeres = ResultType::NoGeometricSolution,
        }
        Ok(())
    }

    /// Perform(gp_Cone, gp_Cone, Tol). The conic accessors called on the inner plane/cone intersection never throw
    /// for the result types they are called on; the `Err` only carries a gp construction error (negative radius).
    pub fn try_perform_cone_cone(&mut self, con1: &Cone, con2: &Cone, tol: f64) -> Result<()> {
        self.done = true;
        const TOL_APEX_CONF: f64 = 1.0e-10;
        let tg1 = con1.semi_angle().tan();
        let mut tg2 = con2.semi_angle().tan();
        if (tg1 * tg2) < 0. {
            tg2 = -tg2;
        }
        let tol2 = tol * tol;
        let apex1 = con1.apex();
        let apex2 = con2.apex();
        let da1a2 = apex1.square_distance(&apex2);
        let a1a2 = AxeOperator::with_defaults(con1.axis(), con2.axis());
        let mut tol_ang = self.eps_angle_cone;
        if (tg1 - tg2).abs() < tol && a1a2.theparallel {
            let dist_a1a2 = a1a2.thedistance;
            if dist_a1a2 > 100. * tol {
                let min_sol_dist = estim_dist(con1, con2);
                if min_sol_dist < epsilon(1.) {
                    tol_ang = tol;
                } else {
                    tol_ang = self.eps_angle_cone.max_c(tol / min_sol_dist);
                    tol_ang = tol_ang.min_c(tol);
                }
            }
        }
        if a1a2.same() {
            // 1: two circles
            let p = con1.apex();
            let d = *con1.position().direction();
            let dd = Vec3::from_dir(&d).dot(&Vec3::from_points(&p, &con2.apex()));
            if (tg1 - tg2).abs() > self.eps_angle_cone {
                if dd.abs() < TOL_APEX_CONF {
                    self.typeres = ResultType::Point;
                    self.nbint = 1;
                    self.pt1 = p;
                    return Ok(());
                }
                let mut x = (dd * tg2) / (tg1 + tg2);
                self.pt1 = Pnt::new(p.x() + x * d.x(), p.y() + x * d.y(), p.z() + x * d.z());
                self.param1 = (x * tg1).abs();
                x = (dd * tg2) / (tg2 - tg1);
                self.pt2 = Pnt::new(p.x() + x * d.x(), p.y() + x * d.y(), p.z() + x * d.z());
                self.param2 = (x * tg1).abs();
                self.dir1 = d;
                self.dir2 = d;
                self.nbint = 2;
                self.typeres = ResultType::Circle;
            } else if dd.abs() < TOL_APEX_CONF {
                self.typeres = ResultType::Same;
            } else {
                self.typeres = ResultType::Circle;
                self.nbint = 1;
                let x = dd * 0.5;
                self.pt1 = Pnt::new(p.x() + x * d.x(), p.y() + x * d.y(), p.z() + x * d.z());
                self.param1 = (x * tg1).abs();
                self.dir1 = d;
            }
        } else if (tg1 - tg2).abs() < tol_ang && a1a2.theparallel {
            // 2: parallel axes, equal angles
            let dist_a1a2 = a1a2.thedistance;
            let da1 = *con1.position().direction();
            let o1o2 = Vec3::from_points(&con1.apex(), &con2.apex());
            let o1o2n = dir_v(o1o2);
            let o1o2_da1 = Vec3::from_dir(&da1).dot(&Vec3::from_dir(&o1o2n));
            let o1_proj_a2 = Vec3(XYZ::new(
                o1o2n.x() - o1o2_da1 * da1.x(),
                o1o2n.y() - o1o2_da1 * da1.y(),
                o1o2n.z() - o1o2_da1 * da1.z(),
            ));
            let db1 = dir_v(o1_proj_a2);
            let y_o1o2 = o1o2.dot(&Vec3::from_dir(&da1));
            let abstg1 = tg1.abs();
            let x2 = (dist_a1a2 / abstg1 - y_o1o2) * 0.5;
            let x1 = x2 + y_o1o2;
            let ca = con1.apex();
            let pp1 = Pnt::new(
                ca.x() + x1 * (da1.x() + abstg1 * db1.x()),
                ca.y() + x1 * (da1.y() + abstg1 * db1.y()),
                ca.z() + x1 * (da1.z() + abstg1 * db1.z()),
            );
            let (c1a, c2a) = (con1.apex(), con2.apex());
            let mo1o2 = Pnt::new(0.5 * (c1a.x() + c2a.x()), 0.5 * (c1a.y() + c2a.y()), 0.5 * (c1a.z() + c2a.z()));
            let p1mo1o2 = Vec3::from_points(&pp1, &mo1o2);
            let da1_x_db1 = crossed(&da1, &db1);
            let ortho_pln = crossed(&da1_x_db1, &dir_v(p1mo1o2));
            let inter = QuadQuadGeo::pln_cone(&Pln::from_pnt_dir(pp1, ortho_pln), con1, tol, tol);
            if inter.done {
                self.take_pln_cone(&inter, false, true)?;
            }
        } else if da1a2 < tol2 {
            // 3: coincident apexes
            let half_pi = 0.5 * PI;
            let d1 = 1.;
            let pa1 = Pnt2d::new(d1, 0.);
            let _ = pa1;
            let p0 = Pnt2d::new(0., 0.);
            let ax1 = *con1.axis();
            let mut ax2_ = *con2.axis();
            let mut gamma = ax1.angle(&ax2_);
            if gamma > half_pi {
                gamma = PI - gamma;
            }
            let (sin_gamma, cos_gamma) = sin_cos(gamma);
            let beta1 = con1.semi_angle();
            let tg_beta1 = beta1.tan().abs();
            let beta2 = con2.semi_angle();
            let tg_beta2 = beta2.tan().abs();
            let r1 = d1 * tg_beta1;
            let p1 = Pnt2d::new(d1, r1);
            let v_ax2 = Vec2d::new(cos_gamma, sin_gamma);
            let d_ax2 = dir2d(v_ax2.x(), v_ax2.y());
            let v = Vec2d::from_points(&p0, &p1);
            let mut dx = v_ax2.dot(&v);
            let pa2 = p0.translated(&(Vec2d::from_dir(&d_ax2) * dx));
            dx = pa2.distance(&p0);
            let r2 = dx * tg_beta2;
            let rd2 = pa2.distance(&p1);
            if rd2 > (r2 + tol) {
                self.typeres = ResultType::Empty;
                return Ok(());
            }
            let mut i_ret = 1;
            if rd2 < (r2 - tol) {
                i_ret = 2;
            }
            let q_apex1 = con1.apex();
            let d3_ax1 = *ax1.direction();
            let q_a1 = Pnt::new(
                q_apex1.x() + d1 * d3_ax1.x(),
                q_apex1.y() + d1 * d3_ax1.y(),
                q_apex1.z() + d1 * d3_ax1.z(),
            );
            dx = d3_ax1.dot(ax2_.direction());
            if dx < 0. {
                ax2_.reverse();
            }
            let d3_ax2 = *ax2_.direction();
            let d2 = d1 * ((1. + tg_beta1 * tg_beta1) / (1. + tg_beta2 * tg_beta2)).sqrt();
            let q_a2 = Pnt::new(
                q_apex1.x() + d2 * d3_ax2.x(),
                q_apex1.y() + d2 * d3_ax2.y(),
                q_apex1.z() + d2 * d3_ax2.z(),
            );
            let pln1 = Pln::from_pnt_dir(q_a1, d3_ax1);
            let pln2 = Pln::from_pnt_dir(q_a2, d3_ax2);
            let intr = QuadQuadGeo::pln_pln(&pln1, &pln2, tol, tol);
            if !intr.done || intr.nbint == 0 {
                self.typeres = ResultType::NoGeometricSolution;
                return Ok(());
            }
            let lin = intr.line(1)?;
            let d_lin = *lin.direction();
            let v_lin = Vec3::from_dir(&d_lin);
            let orig = *lin.location();
            let vr = Vec3::from_points(&q_a1, &orig);
            dx = v_lin.dot(&vr);
            let q_x = orig.translated(&(v_lin * dx));
            self.typeres = ResultType::Line;
            self.param1 = 0.;
            self.param2 = 0.;
            self.param1bis = 0.;
            self.param2bis = 0.;
            if i_ret == 1 {
                self.nbint = 1;
                self.pt1 = q_apex1;
                self.dir1 = dir_v(Vec3::from_points(&q_apex1, &q_x));
            } else {
                self.nbint = 2;
                let da = q_a1.distance(&q_x);
                dx = (r1 * r1 - da * da).sqrt();
                let q_x1 = q_x.translated(&(v_lin * dx));
                let q_x2 = q_x.translated(&(v_lin * -dx));
                self.pt1 = q_apex1;
                self.pt2 = q_apex1;
                self.dir1 = dir_v(Vec3::from_points(&q_apex1, &q_x1));
                self.dir2 = dir_v(Vec3::from_points(&q_apex1, &q_x2));
            }
        } else if a1a2.intersect() {
            // 4: common generatrix through both apexes
            let (u, v) = elslib::parameters_cone(con2, &apex1);
            let p = elslib::value_cone(u, v, con2);
            if apex1.square_distance(&p) > tol2 {
                self.typeres = ResultType::NoGeometricSolution;
                return Ok(());
            }
            let (u, v) = elslib::parameters_cone(con1, &apex2);
            let p = elslib::value_cone(u, v, con1);
            if apex2.square_distance(&p) > tol2 {
                self.typeres = ResultType::NoGeometricSolution;
                return Ok(());
            }
            self.common_gen = true;
            let gen = Lin::from_pnt_dir(apex1, dir_v(Vec3::from_points(&apex1, &apex2)));
            let p_axe_int = a1a2.ptintersect;
            let u = elclib::parameter_lin(&gen, &p_axe_int);
            self.p_char = elclib::value_lin(u, &gen);
            let gen1 = gen.rotated(con1.axis(), PI);
            let gen2 = gen.rotated(con2.axis(), PI);
            let mut a_d1 = *gen1.direction();
            let a_d2 = crossed(&a_d1, gen.direction());
            let a_n = if a_d1.is_parallel(gen2.direction(), precision::angular()) {
                crossed(&a_d1, &a_d2)
            } else if gen1.square_distance_lin(&gen2) > tol2 {
                self.typeres = ResultType::NoGeometricSolution;
                return Ok(());
            } else {
                let dd1 = *gen1.position().direction();
                let dd2 = *gen2.position().direction();
                let o1 = *gen1.location();
                let o2 = *gen2.location();
                let d1_dot_d2 = dd1.dot(&dd2);
                let a_sin = 1. - d1_dot_d2 * d1_dot_d2;
                let o1o2 = Vec3::from_points(&o1, &o2);
                let mut u2 = (dd1.xyz() * o1o2.dot(&Vec3::from_dir(&dd1)) - o1o2.0).dot(dd2.xyz());
                u2 /= a_sin;
                let pg_int = elclib::value_lin(u2, &gen2);
                a_d1 = dir_v(Vec3::from_points(&pg_int, &self.p_char));
                crossed(&a_d1, &a_d2)
            };
            let int_pln = Pln::from_pnt_dir(self.p_char, a_n);
            let inter = QuadQuadGeo::pln_cone(&int_pln, con1, tol, tol);
            if inter.done {
                self.take_pln_cone(&inter, true, false)?;
            }
        } else {
            self.typeres = ResultType::NoGeometricSolution;
        }
        Ok(())
    }

    /// Perform(gp_Cone, gp_Cone, Tol); a gp construction error (unreachable in practice) leaves the state as it
    /// was at that point.
    pub fn perform_cone_cone(&mut self, con1: &Cone, con2: &Cone, tol: f64) {
        let _ = self.try_perform_cone_cone(con1, con2, tol);
    }

    /// Perform(gp_Sphere, gp_Cone, Tol): only a sphere centred on the cone axis is geometric.
    pub fn perform_sphere_cone(&mut self, sph: &Sphere, con: &Cone, _tol: f64) {
        self.done = true;
        let a1a2 = AxeOperator::with_defaults(con.axis(), sph.position().axis());
        let pt = *sph.location();
        if (a1a2.intersect() && pt.distance(&a1a2.ptintersect) == 0.0) || a1a2.same() {
            let con_apex = con.apex();
            let d_apex = pt.distance(&con_apex);
            let con_dir =
                if d_apex > REAL_EPSILON { dir_v(Vec3::from_points(&con_apex, &pt)) } else { *con.position().direction() };
            let rad = sph.radius();
            let tga = con.semi_angle().tan();
            let tgatga = tga * tga;
            let eq = DirectPolynomialRoots::quadratic(
                1.0 + tgatga,
                2.0 * tgatga * d_apex,
                -rad * rad + d_apex * d_apex * tgatga,
            );
            if eq.is_done() {
                let nbsol = eq.nb_solutions();
                if nbsol == 0 {
                    self.typeres = ResultType::Empty;
                } else {
                    self.typeres = ResultType::Circle;
                    if nbsol >= 1 {
                        let x = eq.value(1).unwrap_or(0.0);
                        let dpx = d_apex + x;
                        self.nbint = 1;
                        self.pt1 = Pnt::new(
                            con_apex.x() + dpx * con_dir.x(),
                            con_apex.y() + dpx * con_dir.y(),
                            con_apex.z() + dpx * con_dir.z(),
                        );
                        self.param1 = (tga * dpx).abs();
                        self.dir1 = con_dir;
                        if self.param1 <= self.eps_mini_circle_radius {
                            self.typeres = ResultType::PointAndCircle;
                            self.param1 = 0.0;
                        }
                    }
                    if nbsol >= 2 {
                        let x = eq.value(2).unwrap_or(0.0);
                        let dpx = d_apex + x;
                        self.nbint = 2;
                        self.pt2 = Pnt::new(
                            con_apex.x() + dpx * con_dir.x(),
                            con_apex.y() + dpx * con_dir.y(),
                            con_apex.z() + dpx * con_dir.z(),
                        );
                        self.param2 = (tga * dpx).abs();
                        self.dir2 = con_dir;
                        if self.param2 <= self.eps_mini_circle_radius {
                            self.typeres = ResultType::PointAndCircle;
                            self.param2 = 0.0;
                        }
                    }
                }
            } else {
                self.done = false;
            }
        } else {
            self.typeres = ResultType::NoGeometricSolution;
        }
    }

    /// Perform(gp_Sphere, gp_Sphere, Tol)
    pub fn perform_sphere_sphere(&mut self, sph1: &Sphere, sph2: &Sphere, tol: f64) {
        self.done = true;
        let o1 = *sph1.location();
        let o2 = *sph2.location();
        let d_o1o2 = o1.distance(&o2);
        let r1 = sph1.radius();
        let r2 = sph2.radius();
        self.typeres = ResultType::Empty;
        self.param2bis = 0.0;
        let (rmin, rmax) = if r1 > r2 { (r2, r1) } else { (r1, r2) };
        if d_o1o2 <= tol && (r1 - r2).abs() <= tol {
            self.typeres = ResultType::Same;
        } else {
            if d_o1o2 <= tol {
                return;
            }
            let d = dir_v(Vec3::from_points(&o1, &o2));
            let t = rmax - d_o1o2 - rmin;
            if (0.0..=tol).contains(&t) {
                self.typeres = ResultType::Point;
                self.nbint = 1;
                let t2 = if r1 == rmax { (r1 + (r2 + d_o1o2)) * 0.5 } else { (-r1 + (d_o1o2 - r2)) * 0.5 };
                self.pt1 = Pnt::new(o1.x() + t2 * d.x(), o1.y() + t2 * d.y(), o1.z() + t2 * d.z());
            } else if (d_o1o2 > (r1 + r2 + tol)) || (rmax > (d_o1o2 + rmin + tol)) {
                self.typeres = ResultType::Empty;
            } else {
                let mut alpha = 0.5 * (r1 * r1 - r2 * r2 + d_o1o2 * d_o1o2) / d_o1o2;
                let mut beta = r1 * r1 - alpha * alpha;
                beta = if beta > 0.0 { beta.sqrt() } else { 0.0 };
                if beta <= self.eps_mini_circle_radius {
                    self.typeres = ResultType::Point;
                    alpha = (r1 + (d_o1o2 - r2)) * 0.5;
                } else {
                    self.typeres = ResultType::Circle;
                    self.dir1 = d;
                    self.param1 = beta;
                }
                self.pt1 = Pnt::new(o1.x() + alpha * d.x(), o1.y() + alpha * d.y(), o1.z() + alpha * d.z());
                self.nbint = 1;
            }
        }
    }

    /// Perform(gp_Pln, gp_Torus, Tol): planes normal to the axis, or containing it.
    pub fn perform_pln_torus(&mut self, pln: &Pln, tor: &Torus, tol: f64) {
        self.done = true;
        let r_min = tor.minor_radius();
        let r_maj = tor.major_radius();
        if r_min >= r_maj {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        let pln_ax = *pln.axis();
        let tor_ax = *tor.axis();
        let b_parallel = tor_ax.is_parallel(&pln_ax, self.eps_axes_para);
        let b_normal = if !b_parallel { tor_ax.is_normal(&pln_ax, self.eps_axes_para) } else { false };
        if !b_normal && !b_parallel {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        let tor_loc = *tor_ax.location();
        if b_parallel {
            let tol_num = self.eps_cylinder_delta_radius;
            let (a, b, c, d) = pln.coefficients();
            let (x, y, z) = tor_loc.coord();
            let mut dist = a * x + b * y + c * z + d;
            let dr = dist.abs() - r_min;
            if dr > tol_num {
                self.typeres = ResultType::Empty;
                return;
            }
            if dr.abs() < tol_num {
                dist = if dist < 0. { -r_min } else { r_min };
            }
            self.typeres = ResultType::Circle;
            self.pt1 = Pnt::new(x - dist * a, y - dist * b, z - dist * c);
            let dt = (r_min * r_min - dist * dist).abs().sqrt();
            self.param1 = r_maj + dt;
            self.dir1 = *tor_ax.direction();
            self.nbint = 1;
            if dr < -tol_num && dt > tol {
                self.pt2 = self.pt1;
                self.param2 = r_maj - dt;
                self.dir2 = self.dir1;
                self.nbint = 2;
            }
        } else {
            let dist = pln.distance(&tor_loc);
            if dist > self.eps_distance {
                self.typeres = ResultType::NoGeometricSolution;
                return;
            }
            self.typeres = ResultType::Circle;
            self.param1 = r_min;
            self.param2 = r_min;
            self.dir1 = *pln_ax.direction();
            self.dir2 = self.dir1;
            self.nbint = 2;
            let d = crossed(tor_ax.direction(), &self.dir1);
            self.pt1 = Pnt(tor_loc.xyz() + r_maj * d.xyz());
            self.pt2 = Pnt(tor_loc.xyz() - r_maj * d.xyz());
        }
    }

    /// Perform(gp_Cylinder, gp_Torus, Tol): coaxial only.
    pub fn perform_cylinder_torus(&mut self, cyl: &Cylinder, tor: &Torus, tol: f64) {
        self.done = true;
        let r_min = tor.minor_radius();
        let r_maj = tor.major_radius();
        if r_min >= r_maj {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        let cyl_ax = *cyl.axis();
        let tor_ax = *tor.axis();
        let lin = Lin::new(tor_ax);
        let loc_cyl = *cyl.location();
        if !tor_ax.is_parallel(&cyl_ax, self.eps_axes_para) || lin.distance(&loc_cyl) > self.eps_distance {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        let r_cyl = cyl.radius();
        if (r_cyl + tol) < (r_maj - r_min) || (r_cyl - tol) > (r_maj + r_min) {
            self.typeres = ResultType::Empty;
            return;
        }
        self.typeres = ResultType::Circle;
        let dist = (r_min * r_min - (r_cyl - r_maj) * (r_cyl - r_maj)).abs().sqrt();
        let tor_loc = tor_ax.location().xyz();
        self.dir1 = *tor_ax.direction();
        self.pt1 = Pnt(tor_loc + dist * self.dir1.xyz());
        self.param1 = r_cyl;
        self.nbint = 1;
        if dist > tol && r_cyl > (r_maj - r_min) && r_cyl < (r_maj + r_min) {
            self.dir2 = self.dir1;
            self.pt2 = Pnt(tor_loc - dist * self.dir2.xyz());
            self.param2 = self.param1;
            self.nbint = 2;
        }
    }

    /// Perform(gp_Cone, gp_Torus, Tol): apex on the torus axis, axes parallel.
    pub fn perform_cone_torus(&mut self, con: &Cone, tor: &Torus, tol: f64) {
        self.done = true;
        let r_min = tor.minor_radius();
        let r_maj = tor.major_radius();
        if r_min >= r_maj {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        let con_ax = *con.axis();
        let tor_ax = *tor.axis();
        let lin = Lin::new(tor_ax);
        let con_apex = con.apex();
        if !tor_ax.is_parallel(&con_ax, self.eps_axes_para) || lin.distance(&con_apex) > self.eps_distance {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        let mut a_param = [0.0f64; 4];
        let mut a_pt = [Pnt::new(0., 0., 0.); 4];
        let mut a_dir = [Dir::default(); 4];
        let angle = con.semi_angle();
        let tor_loc = *tor_ax.location();
        let pn = Pnt(tor_loc.xyz() + r_maj * tor.y_axis().direction().xyz());
        let dn = dir_v(Vec3::from_points(&tor_loc, &pn));
        let ax_cl_rot = Ax1::new(con_apex, dn);
        let con_l = lin.rotated(&ax_cl_rot, angle);
        let dl = *con_l.position().direction();
        let mut x_dir = *tor.x_axis().direction();
        self.typeres = ResultType::Empty;
        for i in 0..2 {
            if i != 0 {
                x_dir.reverse();
            }
            let pct = Pnt(tor_loc.xyz() + r_maj * x_dir.xyz());
            let dist = con_l.distance(&pct);
            if dist > r_min + tol {
                continue;
            }
            self.typeres = ResultType::Circle;
            let ph = pct.xyz() - dist * lin_normal(&con_l, &pct).direction().xyz();
            let dt = (r_min * r_min - dist * dist).abs().sqrt();
            let dval = dt * dl.xyz();
            let mut p = Pnt(ph + dval);
            let k = self.nbint as usize;
            if k >= 4 {
                break;
            }
            a_param[k] = lin.distance(&p);
            a_pt[k] = Pnt(p.xyz() - a_param[k] * x_dir.xyz());
            a_dir[k] = *tor_ax.direction();
            self.nbint += 1;
            if dist < r_min && dt > tol {
                let k = self.nbint as usize;
                if k >= 4 {
                    break;
                }
                p = Pnt(ph - dval);
                a_param[k] = lin.distance(&p);
                a_pt[k] = Pnt(p.xyz() - a_param[k] * x_dir.xyz());
                a_dir[k] = a_dir[k - 1];
                self.nbint += 1;
            }
        }
        for i in 0..(self.nbint.clamp(0, 4) as usize) {
            match i {
                0 => {
                    self.pt1 = a_pt[i];
                    self.param1 = a_param[i];
                    self.dir1 = a_dir[i];
                }
                1 => {
                    self.pt2 = a_pt[i];
                    self.param2 = a_param[i];
                    self.dir2 = a_dir[i];
                }
                2 => {
                    self.pt3 = a_pt[i];
                    self.param3 = a_param[i];
                    self.dir3 = a_dir[i];
                }
                _ => {
                    self.pt4 = a_pt[i];
                    self.param4 = a_param[i];
                    self.dir4 = a_dir[i];
                }
            }
        }
    }

    /// Perform(gp_Sphere, gp_Torus, Tol): sphere centred on the torus axis.
    pub fn perform_sphere_torus(&mut self, sph: &Sphere, tor: &Torus, tol: f64) {
        self.done = true;
        let r_min = tor.minor_radius();
        let r_maj = tor.major_radius();
        if r_min >= r_maj {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        let tor_ax = *tor.axis();
        let lin = Lin::new(tor_ax);
        let sph_loc = *sph.location();
        if lin.distance(&sph_loc) > self.eps_distance {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        let x_dir = *tor.x_axis().direction();
        let tor_loc = Pnt(tor_ax.location().xyz() + r_maj * x_dir.xyz());
        let r_sph = sph.radius();
        let vec12 = Vec3::from_points(&tor_loc, &sph_loc);
        let dist = vec12.magnitude();
        if (dist - tol) > (r_min + r_sph) || (dist + tol) < (r_min - r_sph).abs() {
            self.typeres = ResultType::Empty;
            return;
        }
        self.typeres = ResultType::Circle;
        let alpha = 0.5 * (r_min * r_min - r_sph * r_sph + dist * dist) / dist;
        let beta = (r_min * r_min - alpha * alpha).abs().sqrt();
        let dir12 = dir_v(vec12);
        let ph = tor_loc.xyz() + alpha * dir12.xyz();
        let dc = crossed(tor.y_axis().direction(), &dir12);
        let dval = beta * dc.xyz();
        let mut p = Pnt(ph + dval);
        self.param1 = lin.distance(&p);
        self.pt1 = Pnt(p.xyz() - self.param1 * x_dir.xyz());
        self.dir1 = *tor_ax.direction();
        self.nbint = 1;
        if dist < (r_sph + r_min) && dist > (r_sph - r_min).abs() && dval.modulus() > tol {
            p = Pnt(ph - dval);
            self.param2 = lin.distance(&p);
            self.pt2 = Pnt(p.xyz() - self.param2 * x_dir.xyz());
            self.dir2 = self.dir1;
            self.nbint = 2;
        }
    }

    /// Perform(gp_Torus, gp_Torus, Tol): coaxial tori.
    pub fn perform_torus_torus(&mut self, tor1: &Torus, tor2: &Torus, tol: f64) {
        self.done = true;
        let r_min1 = tor1.minor_radius();
        let r_maj1 = tor1.major_radius();
        let r_min2 = tor2.minor_radius();
        let r_maj2 = tor2.major_radius();
        let ax1 = *tor1.axis();
        let ax2_ = *tor2.axis();
        let loc1 = *ax1.location();
        let loc2 = *ax2_.location();
        let l1 = Lin::new(ax1);
        if !ax1.is_parallel(&ax2_, self.eps_axes_para) || l1.distance(&loc2) > self.eps_distance {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        if loc1.is_equal(&loc2, tol) && (r_min1 - r_min2).abs() <= tol && (r_maj1 - r_maj2).abs() <= tol {
            self.typeres = ResultType::Same;
            return;
        }
        if r_min1 >= r_maj1 || r_min2 >= r_maj2 {
            self.typeres = ResultType::NoGeometricSolution;
            return;
        }
        let x_dir1 = *tor1.x_axis().direction();
        let p1 = Pnt(loc1.xyz() + r_maj1 * x_dir1.xyz());
        let p2 = Pnt(loc2.xyz() + r_maj2 * x_dir1.xyz());
        let v12 = Vec3::from_points(&p1, &p2);
        let dist = v12.magnitude();
        if (dist - tol) > (r_min1 + r_min2) || (dist + tol) < (r_min1 - r_min2).abs() {
            self.typeres = ResultType::Empty;
            return;
        }
        self.typeres = ResultType::Circle;
        let alpha = 0.5 * (r_min1 * r_min1 - r_min2 * r_min2 + dist * dist) / dist;
        let beta = (r_min1 * r_min1 - alpha * alpha).abs().sqrt();
        let dir12 = dir_v(v12);
        let ph = p1.xyz() + alpha * dir12.xyz();
        let dc = crossed(tor1.y_axis().direction(), &dir12);
        let dval = beta * dc.xyz();
        let mut p = Pnt(ph + dval);
        self.param1 = l1.distance(&p);
        self.pt1 = Pnt(p.xyz() - self.param1 * x_dir1.xyz());
        self.dir1 = *ax1.direction();
        self.nbint = 1;
        if dist < (r_min1 + r_min2) && dist > (r_min1 - r_min2).abs() && dval.modulus() > tol {
            p = Pnt(ph - dval);
            self.param2 = l1.distance(&p);
            self.pt2 = Pnt(p.xyz() - self.param2 * x_dir1.xyz());
            self.dir2 = self.dir1;
            self.nbint = 2;
        }
    }

    // --------------------------------------------------------------------------------------------------------
    // Accessors
    // --------------------------------------------------------------------------------------------------------

    /// IsDone()
    #[inline]
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// TypeInter(): StdFail_NotDone when not done.
    #[inline]
    pub fn type_inter(&self) -> Result<ResultType> {
        self.check()?;
        Ok(self.typeres)
    }
    /// NbSolutions(): StdFail_NotDone when not done.
    #[inline]
    pub fn nb_solutions(&self) -> Result<i32> {
        self.check()?;
        Ok(self.nbint)
    }
    #[inline]
    fn check(&self) -> Result<()> {
        if !self.done {
            return Err(Error::NotDone);
        }
        Ok(())
    }
    /// Point(n). For a result type other than Point / PointAndCircle OCCT returns the origin.
    pub fn point(&self, n: i32) -> Result<Pnt> {
        self.check()?;
        if n > self.nbint || n < 1 {
            return Err(Error::Domain);
        }
        match self.typeres {
            ResultType::PointAndCircle => {
                if n != 1 {
                    return Err(Error::Domain);
                }
                Ok(if self.param1 == 0.0 { self.pt1 } else { self.pt2 })
            }
            ResultType::Point => Ok(if n == 1 { self.pt1 } else { self.pt2 }),
            _ => Ok(Pnt::new(0., 0., 0.)),
        }
    }
    /// Line(n)
    pub fn line(&self, n: i32) -> Result<Lin> {
        self.check()?;
        if n > self.nbint || n < 1 || self.typeres != ResultType::Line {
            return Err(Error::Domain);
        }
        Ok(if n == 1 { Lin::from_pnt_dir(self.pt1, self.dir1) } else { Lin::from_pnt_dir(self.pt2, self.dir2) })
    }
    /// Circle(n)
    pub fn circle(&self, n: i32) -> Result<Circ> {
        self.check()?;
        if self.typeres == ResultType::PointAndCircle {
            if n != 1 {
                return Err(Error::Domain);
            }
            if self.param2 == 0.0 {
                return Ok(Circ::new(dir_to_ax2(&self.pt1, &self.dir1), self.param1)?);
            }
            return Ok(Circ::new(dir_to_ax2(&self.pt2, &self.dir2), self.param2)?);
        } else if n > self.nbint || n < 1 || self.typeres != ResultType::Circle {
            return Err(Error::Domain);
        }
        let (p, d, r) = match n {
            1 => (self.pt1, self.dir1, self.param1),
            2 => (self.pt2, self.dir2, self.param2),
            3 => (self.pt3, self.dir3, self.param3),
            _ => (self.pt4, self.dir4, self.param4),
        };
        Ok(Circ::new(dir_to_ax2(&p, &d), r)?)
    }
    /// Ellipse(n): radii swapped when the "major" one is the smaller.
    pub fn ellipse(&self, n: i32) -> Result<Elips> {
        self.check()?;
        if n > self.nbint || n < 1 || self.typeres != ResultType::Ellipse {
            return Err(Error::Domain);
        }
        if n == 1 {
            let (mut r1, mut r2) = (self.param1, self.param1bis);
            if r1 < r2 {
                std::mem::swap(&mut r1, &mut r2);
            }
            Ok(Elips::new(ax2(self.pt1, self.dir1, self.dir2), r1, r2)?)
        } else {
            let (mut r1, mut r2) = (self.param2, self.param2bis);
            if r1 < r2 {
                std::mem::swap(&mut r1, &mut r2);
            }
            Ok(Elips::new(ax2(self.pt2, self.dir2, self.dir1), r1, r2)?)
        }
    }
    /// Parabola(n)
    pub fn parabola(&self, n: i32) -> Result<Parab> {
        self.check()?;
        if self.typeres != ResultType::Parabola {
            return Err(Error::Domain);
        }
        if n > self.nbint || n != 1 {
            return Err(Error::OutOfRange);
        }
        Ok(Parab::new(ax2(self.pt1, self.dir1, self.dir2), self.param1)?)
    }
    /// Hyperbola(n): the second branch uses the reversed X direction.
    pub fn hyperbola(&self, n: i32) -> Result<Hypr> {
        self.check()?;
        if n > self.nbint || n < 1 || self.typeres != ResultType::Hyperbola {
            return Err(Error::Domain);
        }
        if n == 1 {
            Ok(Hypr::new(ax2(self.pt1, self.dir1, self.dir2), self.param1, self.param1bis)?)
        } else {
            Ok(Hypr::new(ax2(self.pt2, self.dir1, self.dir2.reversed()), self.param2, self.param2bis)?)
        }
    }
    /// HasCommonGen()
    #[inline]
    pub fn has_common_gen(&self) -> bool {
        self.common_gen
    }
    /// PChar()
    #[inline]
    pub fn p_char(&self) -> &Pnt {
        &self.p_char
    }
}

/// gp_XYZ::Normalize, release build (no null check).
#[inline]
fn normalize(c: XYZ) -> XYZ {
    let d = c.modulus();
    XYZ::new(c.x / d, c.y / d, c.z / d)
}
