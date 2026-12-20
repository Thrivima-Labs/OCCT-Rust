//! BndLib (ModelingData/TKGeomBase/BndLib/BndLib.hxx, BndLib.cxx): bounding boxes of gp curves and surfaces.
//!
//! Every function adds to the box (it does not reset it) and enlarges it by `tol` at the end, as OCCT does. GCC
//! compiles the paired `std::cos(t)`/`std::sin(t)` here to one glibc `sincos` call (checked in the disassembly of
//! libTKGeomBase), so the port calls `occt_gp::sin_cos`; the lone `std::cos(aDelta / 2)` stays a lone `cos`.

use crate::error::{Error, Result};
use crate::util::{mn, mx};
use crate::{BndBox, BndBox2d};
use occt_bspl::epsilon;
use occt_gp::precision::{angular, confusion, is_negative_infinite as neg_inf, is_positive_infinite as pos_inf, p_confusion};
use occt_gp::{elclib, elslib, sin_cos};
use occt_gp::{Circ, Circ2d, Cone, Cylinder, Dir, Dir2d, Elips, Elips2d, Hypr, Hypr2d, Lin, Lin2d, Parab, Parab2d, Pnt, Pnt2d, Sphere, Torus, Vec3, XY, XYZ};
use std::f64::consts::PI;

const COS_PI8: f64 = 0.92387953251128674;
const COS_PI4: f64 = 0.70710678118654746;
const XMULT: [f64; 8] = [1., COS_PI4, 0., -COS_PI4, -1., -COS_PI4, 0., COS_PI4];
const YMULT: [f64; 8] = [0., COS_PI4, 1., COS_PI4, 0., -COS_PI4, -1., -COS_PI4];

#[inline]
fn cos_alone(x: f64) -> f64 {
    std::hint::black_box(x).cos()
}

/// A point type of the `Compute` template (gp_Pnt or gp_Pnt2d) and its box.
pub(crate) trait ComputeBox {
    type P: Copy;
    /// `O + a * Xd + b * Yd`, componentwise in that order.
    fn add_comb(&mut self, o: &Self::P, a: f64, xd: &Self::P, b: f64, yd: &Self::P);
}

impl ComputeBox for BndBox {
    type P = XYZ;
    #[inline]
    fn add_comb(&mut self, o: &XYZ, a: f64, xd: &XYZ, b: f64, yd: &XYZ) {
        self.update_point(o.x + a * xd.x + b * yd.x, o.y + a * xd.y + b * yd.y, o.z + a * xd.z + b * yd.z);
    }
}
impl ComputeBox for BndBox2d {
    type P = XY;
    #[inline]
    fn add_comb(&mut self, o: &XY, a: f64, xd: &XY, b: f64, yd: &XY) {
        self.update_point(o.x() + a * xd.x() + b * yd.x(), o.y() + a * xd.y() + b * yd.y());
    }
}

/// BndLib.cxx `Compute`: an arc of the ellipse O + Ra cos t Xd + Rb sin t Yd for t in [P1, P2] (either order),
/// bounded by its end points, the end points pushed out to the circumscribed polygon, and the polygon's vertices
/// at multiples of PI/4 inside the range.
#[allow(clippy::too_many_arguments)]
pub(crate) fn compute<B: ComputeBox>(p1: f64, p2: f64, ra: f64, rb: f64, xd: &B::P, yd: &B::P, o: &B::P, b: &mut B) {
    let (mut t1, mut t2) = if p2 < p1 { (p2, p1) } else { (p1, p2) };
    let delta = (t2 - t1).abs();
    if delta > 2. * PI {
        t1 = 0.;
        t2 = 2. * PI;
    } else {
        t1 %= 2. * PI;
        if t1 < 0. {
            t1 += 2. * PI;
        }
        t2 = t1 + delta;
    }
    let (sn1, cn1) = sin_cos(t1);
    let (sn2, cn2) = sin_cos(t2);
    b.add_comb(o, ra * cn1, xd, rb * sn1, yd);
    b.add_comb(o, ra * cn2, xd, rb * sn2, yd);
    let (ram, rbm);
    if delta > PI / 8. {
        ram = ra / COS_PI8;
        rbm = rb / COS_PI8;
    } else {
        let tc = cos_alone(delta / 2.);
        ram = ra / tc;
        rbm = rb / tc;
    }
    b.add_comb(o, ram * cn1, xd, rbm * sn1, yd);
    b.add_comb(o, ram * cn2, xd, rbm * sn2, yd);
    // static_cast<int>: truncation (saturating in Rust; out of range is UB in C++).
    let mut deb = (t1 / (PI / 4.)) as i32;
    let fin = (t2 / (PI / 4.)) as i32;
    deb += 1;
    if deb > fin {
        return;
    }
    for i in deb..=fin {
        let k = (i % 8) as usize;
        b.add_comb(o, ram * XMULT[k], xd, rbm * YMULT[k], yd);
    }
}

fn open_min(v: &Dir, b: &mut BndBox) {
    if v.is_parallel(&Dir::DX, angular()) {
        if v.x() > 0. { b.open_x_min() } else { b.open_x_max() }
    } else if v.is_parallel(&Dir::DY, angular()) {
        if v.y() > 0. { b.open_y_min() } else { b.open_y_max() }
    } else if v.is_parallel(&Dir::DZ, angular()) {
        if v.z() > 0. { b.open_z_min() } else { b.open_z_max() }
    } else {
        b.open_x_min();
        b.open_y_min();
        b.open_z_min();
    }
}
fn open_max(v: &Dir, b: &mut BndBox) {
    if v.is_parallel(&Dir::DX, angular()) {
        if v.x() > 0. { b.open_x_max() } else { b.open_x_min() }
    } else if v.is_parallel(&Dir::DY, angular()) {
        if v.y() > 0. { b.open_y_max() } else { b.open_y_min() }
    } else if v.is_parallel(&Dir::DZ, angular()) {
        if v.z() > 0. { b.open_z_max() } else { b.open_z_min() }
    } else {
        b.open_x_max();
        b.open_y_max();
        b.open_z_max();
    }
}
fn open_min_max(v: &Dir, b: &mut BndBox) {
    if v.is_parallel(&Dir::DX, angular()) {
        b.open_x_max();
        b.open_x_min();
    } else if v.is_parallel(&Dir::DY, angular()) {
        b.open_y_max();
        b.open_y_min();
    } else if v.is_parallel(&Dir::DZ, angular()) {
        b.open_z_max();
        b.open_z_min();
    } else {
        b.open_x_min();
        b.open_y_min();
        b.open_z_min();
        b.open_x_max();
        b.open_y_max();
        b.open_z_max();
    }
}
pub(crate) fn open_min_2d(v: &Dir2d, b: &mut BndBox2d) {
    if v.is_parallel(&Dir2d::DX, angular()) {
        if v.x() > 0. { b.open_x_min() } else { b.open_x_max() }
    } else if v.is_parallel(&Dir2d::DY, angular()) {
        if v.y() > 0. { b.open_y_min() } else { b.open_y_max() }
    } else {
        b.open_x_min();
        b.open_y_min();
    }
}
pub(crate) fn open_max_2d(v: &Dir2d, b: &mut BndBox2d) {
    if v.is_parallel(&Dir2d::DX, angular()) {
        if v.x() > 0. { b.open_x_max() } else { b.open_x_min() }
    } else if v.is_parallel(&Dir2d::DY, angular()) {
        if v.y() > 0. { b.open_y_max() } else { b.open_y_min() }
    } else {
        b.open_x_max();
        b.open_y_max();
    }
}
pub(crate) fn open_min_max_2d(v: &Dir2d, b: &mut BndBox2d) {
    if v.is_parallel(&Dir2d::DX, angular()) {
        b.open_x_max();
        b.open_x_min();
    } else if v.is_parallel(&Dir2d::DY, angular()) {
        b.open_y_max();
        b.open_y_min();
    } else {
        b.open_x_min();
        b.open_y_min();
        b.open_x_max();
        b.open_y_max();
    }
}

/// BndLib::Add(gp_Lin, P1, P2, Tol, B)
pub fn add_lin(l: &Lin, p1: f64, p2: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    let d = l.direction();
    if neg_inf(p1) {
        if neg_inf(p2) {
            return Err(Error::BadParameter);
        } else if pos_inf(p2) {
            open_min_max(d, b);
            b.add_pnt(&elclib::value_lin(0., l));
        } else {
            open_min(d, b);
            b.add_pnt(&elclib::value_lin(p2, l));
        }
    } else if pos_inf(p1) {
        if neg_inf(p2) {
            open_min_max(d, b);
            b.add_pnt(&elclib::value_lin(0., l));
        } else if pos_inf(p2) {
            return Err(Error::BadParameter);
        } else {
            open_max(d, b);
            b.add_pnt(&elclib::value_lin(p2, l));
        }
    } else {
        b.add_pnt(&elclib::value_lin(p1, l));
        if neg_inf(p2) {
            open_min(d, b);
        } else if pos_inf(p2) {
            open_max(d, b);
        } else {
            b.add_pnt(&elclib::value_lin(p2, l));
        }
    }
    b.enlarge(tol);
    Ok(())
}

/// BndLib::Add(gp_Lin2d, P1, P2, Tol, B)
pub fn add_lin2d(l: &Lin2d, p1: f64, p2: f64, tol: f64, b: &mut BndBox2d) -> Result<()> {
    let d = l.direction();
    if neg_inf(p1) {
        if neg_inf(p2) {
            return Err(Error::BadParameter);
        } else if pos_inf(p2) {
            open_min_max_2d(d, b);
            b.add_pnt(&elclib::value_lin2d(0., l));
        } else {
            open_min_2d(d, b);
            b.add_pnt(&elclib::value_lin2d(p2, l));
        }
    } else if pos_inf(p1) {
        if neg_inf(p2) {
            open_min_max_2d(d, b);
            b.add_pnt(&elclib::value_lin2d(0., l));
        } else if pos_inf(p2) {
            return Err(Error::BadParameter);
        } else {
            open_max_2d(d, b);
            b.add_pnt(&elclib::value_lin2d(p2, l));
        }
    } else {
        b.add_pnt(&elclib::value_lin2d(p1, l));
        if neg_inf(p2) {
            open_min_2d(d, b);
        } else if pos_inf(p2) {
            open_max_2d(d, b);
        } else {
            b.add_pnt(&elclib::value_lin2d(p2, l));
        }
    }
    b.enlarge(tol);
    Ok(())
}

/// The extremum along one axis of `O + A cos t Xd + B sin t Yd` (component `c`): (vmin, vmax, tmin, tmax).
#[inline]
fn axis_extrema(a: f64, bb: f64, xc: f64, yc: f64, oc: f64, ellipse: bool) -> (f64, f64, f64, f64) {
    let mut tmin = if xc.abs() > occt_gp::gp::resolution() {
        let t = if ellipse { ((bb * yc) / (a * xc)).atan() } else { (yc / xc).atan() };
        elclib::in_period(t, 0., 2. * PI)
    } else {
        PI / 2.
    };
    let mut tmax = if tmin <= PI { tmin + PI } else { tmin - PI };
    let (s0, c0) = sin_cos(tmin);
    let (s1, c1) = sin_cos(tmax);
    let mut vmin = a * c0 * xc + bb * s0 * yc + oc;
    let mut vmax = a * c1 * xc + bb * s1 * yc + oc;
    if vmin > vmax {
        std::mem::swap(&mut vmin, &mut vmax);
        std::mem::swap(&mut tmin, &mut tmax);
    }
    (vmin, vmax, tmin, tmax)
}

/// The shared body of BndLib::Add(gp_Circ / gp_Elips, U1, U2, Tol, B).
fn add_conic_arc(u1: f64, u2: f64, tol: f64, b: &mut BndBox, a: f64, bb: f64, o: XYZ, xd: XYZ, yd: XYZ, ellipse: bool, value: impl Fn(f64) -> Pnt) -> Result<()> {
    let period = 2. * PI - epsilon(2. * PI);
    let (utrim1, utrim2) = if u2 - u1 > period { (0., 2. * PI) } else { elclib::adjust_periodic(0., 2. * PI, epsilon(1.), u1, u2) };
    let (xmin, xmax, txmin, txmax) = axis_extrema(a, bb, xd.x, yd.x, o.x, ellipse);
    let (ymin, ymax, tymin, tymax) = axis_extrema(a, bb, xd.y, yd.y, o.y, ellipse);
    let (zmin, zmax, tzmin, tzmax) = axis_extrema(a, bb, xd.z, yd.z, o.z, ellipse);
    if utrim2 - utrim1 >= period {
        b.update(xmin, ymin, zmin, xmax, ymax, zmax);
    } else {
        b.add_pnt(&value(utrim1));
        b.add_pnt(&value(utrim2));
        let (mut x0, mut y0, mut z0, mut x1, mut y1, mut z1) = b.finite_part().get()?;
        let gap = b.get_gap();
        x0 += gap;
        y0 += gap;
        z0 += gap;
        x1 -= gap;
        y1 -= gap;
        z1 -= gap;
        let inside = |t: f64| {
            let t = elclib::in_period(t, utrim1, utrim1 + 2. * PI);
            t >= utrim1 && t <= utrim2
        };
        if inside(txmin) {
            x0 = mn(xmin, x0);
        }
        if inside(txmax) {
            x1 = mx(xmax, x1);
        }
        if inside(tymin) {
            y0 = mn(ymin, y0);
        }
        if inside(tymax) {
            y1 = mx(ymax, y1);
        }
        if inside(tzmin) {
            z0 = mn(zmin, z0);
        }
        if inside(tzmax) {
            z1 = mx(zmax, z1);
        }
        b.update(x0, y0, z0, x1, y1, z1);
    }
    b.enlarge(tol);
    Ok(())
}

/// BndLib::Add(gp_Circ, Tol, B): the whole circle.
pub fn add_circ(c: &Circ, tol: f64, b: &mut BndBox) -> Result<()> {
    add_circ_range(c, 0., 2. * PI, tol, b)
}

/// BndLib::Add(gp_Circ, U1, U2, Tol, B)
pub fn add_circ_range(c: &Circ, u1: f64, u2: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    let r = c.radius();
    let pos = *c.position();
    add_conic_arc(u1, u2, tol, b, r, r, c.location().0, c.x_axis().direction().xyz(), c.y_axis().direction().xyz(), false, |u| {
        elclib::circle_value(u, &pos, r)
    })
}

/// BndLib::Add(gp_Elips, Tol, B)
pub fn add_elips(c: &Elips, tol: f64, b: &mut BndBox) -> Result<()> {
    add_elips_range(c, 0., 2. * PI, tol, b)
}

/// BndLib::Add(gp_Elips, U1, U2, Tol, B)
pub fn add_elips_range(c: &Elips, u1: f64, u2: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    let (ma, mi) = (c.major_radius(), c.minor_radius());
    let pos = *c.position();
    add_conic_arc(u1, u2, tol, b, ma, mi, c.location().0, c.x_axis().direction().xyz(), c.y_axis().direction().xyz(), true, |u| {
        elclib::ellipse_value(u, &pos, ma, mi)
    })
}

/// BndLib::Add(gp_Circ2d, Tol, B): the circumscribed square.
pub fn add_circ2d(c: &Circ2d, tol: f64, b: &mut BndBox2d) {
    let r = c.radius();
    let o = c.location().xy();
    let xd = c.x_axis().direction().xy();
    let yd = c.y_axis().direction().xy();
    let rx = xd.multiplied(r);
    let ry = yd.multiplied(r);
    b.add_pnt(&Pnt2d::from_xy(o.subtracted(rx).subtracted(ry)));
    b.add_pnt(&Pnt2d::from_xy(o.subtracted(rx).added(ry)));
    b.add_pnt(&Pnt2d::from_xy(o.added(rx).subtracted(ry)));
    b.add_pnt(&Pnt2d::from_xy(o.added(rx).added(ry)));
    b.enlarge(tol);
}

/// BndLib::Add(gp_Circ2d, P1, P2, Tol, B)
pub fn add_circ2d_range(c: &Circ2d, p1: f64, p2: f64, tol: f64, b: &mut BndBox2d) {
    let xd = c.x_axis().direction().xy();
    let yd = c.y_axis().direction().xy();
    compute(p1, p2, c.radius(), c.radius(), &xd, &yd, &c.location().xy(), b);
    b.enlarge(tol);
}

/// BndLib::Add(gp_Elips2d, Tol, B)
pub fn add_elips2d(c: &Elips2d, tol: f64, b: &mut BndBox2d) {
    let ra = c.major_radius();
    let rb = c.minor_radius();
    let xd = c.x_axis().direction().xy();
    let yd = c.y_axis().direction().xy();
    let o = c.location().xy();
    let ax = xd.multiplied(ra);
    let by = yd.multiplied(rb);
    b.add_pnt(&Pnt2d::from_xy(o.added(ax).added(by)));
    b.add_pnt(&Pnt2d::from_xy(o.subtracted(ax).added(by)));
    b.add_pnt(&Pnt2d::from_xy(o.subtracted(ax).subtracted(by)));
    b.add_pnt(&Pnt2d::from_xy(o.added(ax).subtracted(by)));
    b.enlarge(tol);
}

/// BndLib::Add(gp_Elips2d, P1, P2, Tol, B)
pub fn add_elips2d_range(c: &Elips2d, p1: f64, p2: f64, tol: f64, b: &mut BndBox2d) {
    let xd = c.x_axis().direction().xy();
    let yd = c.y_axis().direction().xy();
    compute(p1, p2, c.major_radius(), c.minor_radius(), &xd, &yd, &c.location().xy(), b);
    b.enlarge(tol);
}

/// The shared case analysis of BndLib::Add for parabolas and hyperbolas (3D): `finite` handles P1, P2 both finite
/// after P1's point has been added.
fn add_open_curve(p1: f64, p2: f64, tol: f64, b: &mut BndBox, value: impl Fn(f64) -> Pnt, finite: impl FnOnce(&mut BndBox)) -> Result<()> {
    let open_min3 = |b: &mut BndBox| {
        b.open_x_min();
        b.open_y_min();
        b.open_z_min();
    };
    let open_max3 = |b: &mut BndBox| {
        b.open_x_max();
        b.open_y_max();
        b.open_z_max();
    };
    if neg_inf(p1) {
        if neg_inf(p2) {
            return Err(Error::BadParameter);
        } else if pos_inf(p2) {
            open_max3(b);
        } else {
            b.add_pnt(&value(p2));
        }
        open_min3(b);
    } else if pos_inf(p1) {
        if neg_inf(p2) {
            open_min3(b);
        } else if pos_inf(p2) {
            return Err(Error::BadParameter);
        } else {
            b.add_pnt(&value(p2));
        }
        open_max3(b);
    } else {
        b.add_pnt(&value(p1));
        if neg_inf(p2) {
            open_min3(b);
        } else if pos_inf(p2) {
            open_max3(b);
        } else {
            finite(b);
        }
    }
    b.enlarge(tol);
    Ok(())
}

fn add_open_curve_2d(p1: f64, p2: f64, tol: f64, b: &mut BndBox2d, value: impl Fn(f64) -> Pnt2d) -> Result<()> {
    if neg_inf(p1) {
        if neg_inf(p2) {
            return Err(Error::BadParameter);
        } else if pos_inf(p2) {
            b.open_x_max();
            b.open_y_max();
        } else {
            b.add_pnt(&value(p2));
        }
        b.open_x_min();
        b.open_y_min();
    } else if pos_inf(p1) {
        if neg_inf(p2) {
            b.open_x_min();
            b.open_y_min();
        } else if pos_inf(p2) {
            return Err(Error::BadParameter);
        } else {
            b.add_pnt(&value(p2));
        }
        b.open_x_max();
        b.open_y_max();
    } else {
        b.add_pnt(&value(p1));
        if neg_inf(p2) {
            b.open_x_min();
            b.open_y_min();
        } else if pos_inf(p2) {
            b.open_x_max();
            b.open_y_max();
        } else {
            b.add_pnt(&value(p2));
            if p1 * p2 < 0. {
                b.add_pnt(&value(0.));
            }
        }
    }
    b.enlarge(tol);
    Ok(())
}

/// BndLib::Add(gp_Parab, P1, P2, Tol, B)
pub fn add_parab(p: &Parab, p1: f64, p2: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    let v = |u: f64| elclib::value_parab(u, p);
    add_open_curve(p1, p2, tol, b, v, |b| {
        b.add_pnt(&v(p2));
        if p1 * p2 < 0. {
            b.add_pnt(&v(0.));
        }
    })
}

/// BndLib::Add(gp_Parab2d, P1, P2, Tol, B)
pub fn add_parab2d(p: &Parab2d, p1: f64, p2: f64, tol: f64, b: &mut BndBox2d) -> Result<()> {
    add_open_curve_2d(p1, p2, tol, b, |u| elclib::value_parab2d(u, p))
}

/// BndLib::Add(gp_Hypr, P1, P2, Tol, B)
pub fn add_hypr(h: &Hypr, p1: f64, p2: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    add_open_curve(p1, p2, tol, b, |u| elclib::value_hypr(u, h), |b| {
        compute_box_hypr(h, p1, p2, b);
    })
}

/// BndLib::Add(gp_Hypr2d, P1, P2, Tol, B)
pub fn add_hypr2d(h: &Hypr2d, p1: f64, p2: f64, tol: f64, b: &mut BndBox2d) -> Result<()> {
    add_open_curve_2d(p1, p2, tol, b, |u| elclib::value_hypr2d(u, h))
}

/// BndLib.cxx ComputeBox(gp_Hypr): end points, the vertex when the range crosses 0, and the per-axis extrema
/// t = 0.5 ln(|B - A| / |A + B|) inside the range. Returns OCCT's iErr (1 when no extremum was added).
fn compute_box_hypr(h: &Hypr, t1: f64, t2: f64, b: &mut BndBox) -> i32 {
    b.add_pnt(&elclib::value_hypr(t1, h));
    b.add_pnt(&elclib::value_hypr(t2, h));
    if t1 * t2 < 0. {
        b.add_pnt(&elclib::value_hypr(0., h));
    }
    let eps = epsilon(1.);
    let mut ierr = 1;
    let pos = h.position();
    let xdir = pos.x_direction().xyz();
    let ydir = pos.y_direction().xyz();
    let rmaj = h.major_radius();
    let rmin = h.minor_radius();
    for (xc, yc) in [(xdir.x, ydir.x), (xdir.y, ydir.y), (xdir.z, ydir.z)] {
        let a = rmin * yc;
        let bb = rmaj * xc;
        let abp = (a + bb).abs();
        let bam = (bb - a).abs();
        if abp < eps || bam < eps {
            continue;
        }
        let cf = bam / abp;
        let t3 = 0.5 * cf.ln();
        if t3 < t1 || t3 > t2 {
            continue;
        }
        b.add_pnt(&elclib::value_hypr(t3, h));
        ierr = 0;
    }
    ierr
}

fn compute_cyl(cyl: &Cylinder, umin: f64, umax: f64, vmin: f64, vmax: f64, b: &mut BndBox) -> Result<()> {
    let mut c = elslib::cylinder_v_iso(cyl.position(), cyl.radius(), vmin);
    add_circ_range(&c, umin, umax, 0., b)?;
    let t = Vec3(cyl.axis().direction().xyz()).multiplied(vmax - vmin);
    c.translate(&t);
    add_circ_range(&c, umin, umax, 0., b)
}

/// The shared infinite-parameter analysis of BndLib::Add(gp_Cylinder / gp_Cone, ...).
fn add_axial(d: &Dir, vmin: f64, vmax: f64, tol: f64, b: &mut BndBox, mut comp: impl FnMut(f64, f64, &mut BndBox) -> Result<()>) -> Result<()> {
    if neg_inf(vmin) {
        if neg_inf(vmax) {
            return Err(Error::BadParameter);
        } else if pos_inf(vmax) {
            open_min_max(d, b);
        } else {
            comp(0., vmax, b)?;
            open_min(d, b);
        }
    } else if pos_inf(vmin) {
        if neg_inf(vmax) {
            open_min_max(d, b);
        } else if pos_inf(vmax) {
            return Err(Error::BadParameter);
        } else {
            comp(0., vmax, b)?;
            open_max(d, b);
        }
    } else if neg_inf(vmax) {
        comp(vmin, 0., b)?;
        open_min(d, b);
    } else if pos_inf(vmax) {
        comp(vmin, 0., b)?;
        open_max(d, b);
    } else {
        comp(vmin, vmax, b)?;
    }
    b.enlarge(tol);
    Ok(())
}

/// BndLib::Add(gp_Cylinder, UMin, UMax, VMin, VMax, Tol, B)
pub fn add_cylinder(s: &Cylinder, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    add_axial(s.axis().direction(), vmin, vmax, tol, b, |v0, v1, b| compute_cyl(s, umin, umax, v0, v1, b))
}

/// BndLib::Add(gp_Cylinder, VMin, VMax, Tol, B)
pub fn add_cylinder_v(s: &Cylinder, vmin: f64, vmax: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    add_cylinder(s, 0., 2. * PI, vmin, vmax, tol, b)
}

fn compute_cone(cone: &Cone, umin: f64, umax: f64, vmin: f64, vmax: f64, b: &mut BndBox) -> Result<()> {
    let pos = cone.position();
    let r = cone.ref_radius();
    let sang = cone.semi_angle();
    for v in [vmin, vmax] {
        let c = elslib::cone_v_iso(pos, r, sang, v);
        if c.radius() > confusion() {
            add_circ_range(&c, umin, umax, 0., b)?;
        } else {
            b.add_pnt(c.location());
        }
    }
    Ok(())
}

/// BndLib::Add(gp_Cone, UMin, UMax, VMin, VMax, Tol, B)
pub fn add_cone(s: &Cone, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    add_axial(s.axis().direction(), vmin, vmax, tol, b, |v0, v1, b| compute_cone(s, umin, umax, v0, v1, b))
}

/// BndLib::Add(gp_Cone, VMin, VMax, Tol, B)
pub fn add_cone_v(s: &Cone, vmin: f64, vmax: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    add_cone(s, 0., 2. * PI, vmin, vmax, tol, b)
}

/// Adds the six axis-extreme points of a sphere / degenerate torus whose parameters fall in the range.
fn add_extreme_points(p: Pnt, ext: [f64; 6], umin: f64, umax: f64, vmin: f64, vmax: f64, b: &mut BndBox, params: impl Fn(&Pnt) -> (f64, f64)) {
    let umaxp = umin + 2. * PI;
    let mut pe = p;
    let test = |pe: &Pnt, b: &mut BndBox| {
        let (u, v) = params(pe);
        let u = elclib::in_period(u, umin, umaxp);
        if u >= umin && u <= umax && v >= vmin && v <= vmax {
            b.add_pnt(pe);
        }
    };
    pe.set_x(ext[0]);
    test(&pe, b);
    pe.set_x(ext[1]);
    test(&pe, b);
    pe.set_x(p.x());
    pe.set_y(ext[2]);
    test(&pe, b);
    pe.set_y(ext[3]);
    test(&pe, b);
    pe.set_y(p.y());
    pe.set_z(ext[4]);
    test(&pe, b);
    pe.set_z(ext[5]);
    test(&pe, b);
}

fn compute_sphere(s: &Sphere, umin: f64, umax: f64, vmin: f64, vmax: f64, b: &mut BndBox) -> Result<()> {
    let p = *s.location();
    let r = s.radius();
    let ext = [p.x() - r, p.x() + r, p.y() - r, p.y() + r, p.z() - r, p.z() + r];
    let uper = 2. * PI - p_confusion();
    let vper = PI - p_confusion();
    if umax - umin >= uper && vmax - vmin >= vper {
        b.update(ext[0], ext[2], ext[4], ext[1], ext[3], ext[5]);
    } else {
        let pos = s.position();
        add_extreme_points(p, ext, umin, umax, vmin, vmax, b, |pe| elslib::sphere_parameters(pos, r, pe));
        add_circ_range(&elslib::sphere_u_iso(pos, r, umin), vmin, vmax, 0., b)?;
        add_circ_range(&elslib::sphere_u_iso(pos, r, umax), vmin, vmax, 0., b)?;
        add_circ_range(&elslib::sphere_v_iso(pos, r, vmin), umin, umax, 0., b)?;
        add_circ_range(&elslib::sphere_v_iso(pos, r, vmax), umin, umax, 0., b)?;
    }
    Ok(())
}

/// BndLib::Add(gp_Sphere, UMin, UMax, VMin, VMax, Tol, B)
pub fn add_sphere_range(s: &Sphere, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    compute_sphere(s, umin, umax, vmin, vmax, b)?;
    b.enlarge(tol);
    Ok(())
}

/// BndLib::Add(gp_Sphere, Tol, B)
pub fn add_sphere(s: &Sphere, tol: f64, b: &mut BndBox) {
    let p = s.location();
    let r = s.radius();
    b.update(p.x() - r, p.y() - r, p.z() - r, p.x() + r, p.y() + r, p.z() + r);
    b.enlarge(tol);
}

fn compute_degenerated_torus(t: &Torus, umin: f64, umax: f64, vmin: f64, vmax: f64, b: &mut BndBox) -> Result<()> {
    let p = *t.location();
    let ra = t.major_radius();
    let ri = t.minor_radius();
    let ext = [p.x() - ra - ri, p.x() + ra + ri, p.y() - ra - ri, p.y() + ra + ri, p.z() - ri, p.z() + ri];
    let phi = (-ra / ri).acos();
    let uper = 2. * PI - p_confusion();
    let vper = 2. * phi - p_confusion();
    if umax - umin >= uper && vmax - vmin >= vper {
        b.update(ext[0], ext[2], ext[4], ext[1], ext[3], ext[5]);
        return Ok(());
    }
    let pos = t.position();
    add_extreme_points(p, ext, umin, umax, vmin, vmax, b, |pe| elslib::torus_parameters(pos, ra, ri, pe));
    add_circ_range(&elslib::torus_u_iso(pos, ra, ri, umin), vmin, vmax, 0., b)?;
    add_circ_range(&elslib::torus_u_iso(pos, ra, ri, umax), vmin, vmax, 0., b)?;
    add_circ_range(&elslib::torus_v_iso(pos, ra, ri, vmin), umin, umax, 0., b)?;
    add_circ_range(&elslib::torus_v_iso(pos, ra, ri, vmax), umin, umax, 0., b)
}

/// BndLib::Add(gp_Torus, UMin, UMax, VMin, VMax, Tol, B)
pub fn add_torus_range(s: &Torus, umin: f64, umax: f64, vmin: f64, vmax: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    let (fi1, mut fi2) = if vmax < vmin {
        ((vmax / (PI / 4.)).floor() as i32, (vmin / (PI / 4.)).floor() as i32)
    } else {
        ((vmin / (PI / 4.)).floor() as i32, (vmax / (PI / 4.)).floor() as i32)
    };
    fi2 += 1;
    let ra = s.major_radius();
    let ri = s.minor_radius();
    if fi2 < fi1 {
        return Ok(());
    }
    if ra < ri {
        compute_degenerated_torus(s, umin, umax, vmin, vmax, b)?;
        b.enlarge(tol);
        return Ok(());
    }
    let zdir = s.axis().direction().xyz();
    let loc = s.location().0;
    let xd = s.x_axis().direction().xyz();
    let yd = s.y_axis().direction().xyz();
    for i in fi1..=fi2 {
        let k = (((i % 8) + 8) % 8) as usize;
        let r = ra + ri * XMULT[k];
        let center = loc.added(zdir.multiplied(ri * YMULT[k]));
        compute(umin, umax, r, r, &xd, &yd, &center, b);
    }
    b.enlarge(tol);
    Ok(())
}

/// BndLib::Add(gp_Torus, Tol, B): the box of the whole torus (its 8 corners).
pub fn add_torus(s: &Torus, tol: f64, b: &mut BndBox) {
    let r = s.major_radius() + s.minor_radius();
    let o = s.location().0;
    let rx = s.x_axis().direction().xyz().multiplied(r);
    let ry = s.y_axis().direction().xyz().multiplied(r);
    let rz = s.axis().direction().xyz().multiplied(s.minor_radius());
    for (sx, sy, sz) in [(-1, -1, 1), (-1, -1, -1), (1, -1, 1), (1, -1, -1), (-1, 1, 1), (-1, 1, -1), (1, 1, 1), (1, 1, -1)] {
        let mut p = if sx < 0 { o.subtracted(rx) } else { o.added(rx) };
        p = if sy < 0 { p.subtracted(ry) } else { p.added(ry) };
        p = if sz < 0 { p.subtracted(rz) } else { p.added(rz) };
        b.add_pnt(&Pnt::from_xyz(p));
    }
    b.enlarge(tol);
}
