//! The 2D bounding boxes BRepGProp needs: Bnd_Box2d (FoundationClasses/TKMath/Bnd/Bnd_Box2d.cxx, closed boxes
//! only), BndLib_Add2dCurve::Add / GeomBndLib_Curve2d::Box (ModelingData/TKGeomBase/BndLib, GeomBndLib: Line2d,
//! Circle2d, Ellipse2d, BezierCurve2d, BSplineCurve2d; a trimmed curve is boxed through its basis), and
//! BRepTools::UVBounds / AddUVBounds (ModelingData/TKBRep/BRepTools/BRepTools.cxx), which give BRepAdaptor_Surface
//! its parameter bounds.
//!
//! Not ported: open (infinite) boxes, and the boxes of hyperbolas, parabolas, offset curves and the sampled
//! "other curve" fallback: they return `Error::NotImplemented`.

use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{GeomSurface, Surface};
use occt_gp::{elclib, gp, precision, sin_cos, Pnt2d, XY};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Edge, Face};

use crate::Error;

type Result<T> = std::result::Result<T, Error>;

/// Bnd_Box2d without the open/whole flags.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Box2d {
    xmin: f64,
    xmax: f64,
    ymin: f64,
    ymax: f64,
    gap: f64,
    void: bool,
}

impl Default for Box2d {
    fn default() -> Self {
        Box2d {
            xmin: f64::MAX,
            xmax: -f64::MAX,
            ymin: f64::MAX,
            ymax: -f64::MAX,
            gap: 0.0,
            void: true,
        }
    }
}

impl Box2d {
    #[inline]
    pub fn is_void(&self) -> bool {
        self.void
    }
    /// Update(x, y, X, Y)
    pub fn update4(&mut self, x: f64, y: f64, xx: f64, yy: f64) {
        if self.void {
            self.xmin = x;
            self.ymin = y;
            self.xmax = xx;
            self.ymax = yy;
            self.void = false;
        } else {
            self.xmin = cmin(self.xmin, x);
            self.xmax = cmax(self.xmax, xx);
            self.ymin = cmin(self.ymin, y);
            self.ymax = cmax(self.ymax, yy);
        }
    }
    /// Add(gp_Pnt2d) = Update(X, Y)
    #[inline]
    pub fn add_pnt(&mut self, p: Pnt2d) {
        self.update4(p.x(), p.y(), p.x(), p.y());
    }
    /// Enlarge(Tol)
    #[inline]
    pub fn enlarge(&mut self, tol: f64) {
        self.gap = cmax(self.gap, tol.abs());
    }
    /// Add(Bnd_Box2d)
    pub fn add_box(&mut self, o: &Box2d) {
        if o.void {
            return;
        }
        if self.void {
            *self = *o;
            return;
        }
        if self.xmin > o.xmin {
            self.xmin = o.xmin;
        }
        if self.xmax < o.xmax {
            self.xmax = o.xmax;
        }
        if self.ymin > o.ymin {
            self.ymin = o.ymin;
        }
        if self.ymax < o.ymax {
            self.ymax = o.ymax;
        }
        self.gap = cmax(self.gap, o.gap);
    }
    /// Get(Xmin, Ymin, Xmax, Ymax): Standard_ConstructionError on a void box.
    pub fn get(&self) -> Result<(f64, f64, f64, f64)> {
        if self.void {
            return Err(Error::Construction("Bnd_Box is void"));
        }
        Ok((
            self.xmin - self.gap,
            self.ymin - self.gap,
            self.xmax + self.gap,
            self.ymax + self.gap,
        ))
    }
}

/// std::min(a, b): `b < a ? b : a`.
#[inline]
fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}
/// std::max(a, b): `a < b ? b : a`.
#[inline]
fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// gp_XY linear combination `o + (r*c)*xd + (r*s)*yd`, as GeomBndLib's arc evaluators write it.
#[inline]
fn arc_point(o: XY, a: f64, xd: XY, b: f64, yd: XY, t: f64) -> Pnt2d {
    let (s, c) = sin_cos(t);
    let (ac, bs) = (a * c, b * s);
    Pnt2d(XY::new(
        o.x + ac * xd.x + bs * yd.x,
        o.y + ac * xd.y + bs * yd.y,
    ))
}

/// GeomBndLib_Circle2d::Box / GeomBndLib_Ellipse2d::Box over [u1, u2] (`a`, `b` the radii; a circle has a == b and
/// `ellipse == false`, which changes the extremum formula).
#[allow(clippy::too_many_arguments)]
fn conic_box(
    o: XY,
    xd: XY,
    yd: XY,
    a: f64,
    b: f64,
    ellipse: bool,
    u1: f64,
    u2: f64,
    tol: f64,
) -> Box2d {
    let two_pi = 2. * std::f64::consts::PI;
    let mut bx = Box2d::default();
    if u2 - u1 >= two_pi - precision::p_confusion() {
        let (mut mn, mut mx) = ([0.0; 2], [0.0; 2]);
        for k in 0..2 {
            let (xk, yk) = if k == 0 { (xd.x, yd.x) } else { (xd.y, yd.y) };
            let amp = (a * a * xk * xk + b * b * yk * yk).sqrt();
            let ok = if k == 0 { o.x } else { o.y };
            mn[k] = ok - amp;
            mx[k] = ok + amp;
        }
        bx.update4(mn[0], mn[1], mx[0], mx[1]);
        bx.enlarge(tol);
        return bx;
    }
    bx.add_pnt(arc_point(o, a, xd, b, yd, u1));
    bx.add_pnt(arc_point(o, a, xd, b, yd, u2));
    for k in 0..2 {
        let (xk, yk) = if k == 0 { (xd.x, yd.x) } else { (xd.y, yd.y) };
        let mut tmin;
        if xk.abs() > gp::resolution() {
            tmin = if ellipse {
                ((b * yk) / (a * xk)).atan()
            } else {
                (yk / xk).atan()
            };
            tmin = elclib::in_period(tmin, 0., two_pi);
        } else {
            tmin = std::f64::consts::PI / 2.;
        }
        let tmax = if tmin <= std::f64::consts::PI {
            tmin + std::f64::consts::PI
        } else {
            tmin - std::f64::consts::PI
        };
        let tk = elclib::in_period(tmin, u1, u1 + two_pi);
        if tk >= u1 && tk <= u2 {
            bx.add_pnt(arc_point(o, a, xd, b, yd, tmin));
        }
        let tk = elclib::in_period(tmax, u1, u1 + two_pi);
        if tk >= u1 && tk <= u2 {
            bx.add_pnt(arc_point(o, a, xd, b, yd, tmax));
        }
    }
    bx.enlarge(tol);
    bx
}

/// BndLib_Add2dCurve::Add(C2D, T1, T2, Tol, Box) = GeomBndLib_Curve2d(C2D).Add(T1, T2, Tol, Box).
pub fn add_2d_curve(c: &HCurve2d, t1: f64, t2: f64, tol: f64, bx: &mut Box2d) -> Result<()> {
    let mut c = c;
    while let Curve2d::Trimmed(t) = &**c {
        c = t.basis_curve();
    }
    let r = match &**c {
        Curve2d::Line(l) => {
            if precision::is_infinite(t1) || precision::is_infinite(t2) {
                return Err(Error::NotImplemented(
                    "GeomBndLib_Line2d::Box on an infinite range",
                ));
            }
            let lin = l.lin2d();
            let mut b = Box2d::default();
            b.add_pnt(elclib::value_lin2d(t1, &lin));
            b.add_pnt(elclib::value_lin2d(t2, &lin));
            b.enlarge(tol);
            b
        }
        Curve2d::Circle(ci) => {
            let c2 = ci.circ2d();
            let ax = c2.position();
            let r = c2.radius();
            conic_box(
                c2.location().xy(),
                ax.x_direction().xy(),
                ax.y_direction().xy(),
                r,
                r,
                false,
                t1,
                t2,
                tol,
            )
        }
        Curve2d::Ellipse(e) => {
            let e2 = e.elips2d();
            let ax = e2.axis();
            conic_box(
                e2.location().xy(),
                ax.x_direction().xy(),
                ax.y_direction().xy(),
                e2.major_radius(),
                e2.minor_radius(),
                true,
                t1,
                t2,
                tol,
            )
        }
        Curve2d::BSpline(bs) => {
            let (u1, u2) = (bs.first_parameter(), bs.last_parameter());
            let eps = precision::p_confusion();
            let mut bx2 = Box2d::default();
            if bs.is_periodic() {
                let period = u2 - u1;
                if t2 < t1 || (t2 - t1) >= period - eps {
                    for p in bs.poles_xy() {
                        bx2.add_pnt(Pnt2d(XY::new(p[0], p[1])));
                    }
                } else if (t2 - t1) <= eps {
                    bx2.add_pnt(bs.d0(t1).map_err(Error::Geom)?);
                    bx2.add_pnt(bs.d0(t2).map_err(Error::Geom)?);
                } else {
                    let (a, b) = elclib::adjust_periodic(u1, u2, eps, t1, t2);
                    let span = b - a;
                    if span >= period - eps {
                        for p in bs.poles_xy() {
                            bx2.add_pnt(Pnt2d(XY::new(p[0], p[1])));
                        }
                    } else {
                        let mut seg_tol = eps;
                        let min_diff = cmin(
                            span.abs(),
                            cmin((b - period - a).abs(), (a - period - b).abs()),
                        );
                        if min_diff < seg_tol {
                            seg_tol = min_diff * 0.01;
                        }
                        let mut cp = bs.clone();
                        cp.segment(a, b, seg_tol).map_err(Error::Geom)?;
                        for p in cp.poles_xy() {
                            bx2.add_pnt(Pnt2d(XY::new(p[0], p[1])));
                        }
                    }
                }
            } else {
                let (mut a, mut b) = (cmax(t1, u1), cmin(t2, u2));
                if b < a {
                    a = u1;
                    b = u2;
                }
                if (u1 - a).abs() > eps || (u2 - b).abs() > eps {
                    let mut cp = bs.clone();
                    cp.segment(a, b, eps).map_err(Error::Geom)?;
                    for p in cp.poles_xy() {
                        bx2.add_pnt(Pnt2d(XY::new(p[0], p[1])));
                    }
                } else {
                    for p in bs.poles_xy() {
                        bx2.add_pnt(Pnt2d(XY::new(p[0], p[1])));
                    }
                }
            }
            bx2.enlarge(tol);
            bx2
        }
        Curve2d::Bezier(bz) => {
            let (u1, u2) = (bz.first_parameter(), bz.last_parameter());
            let (a, b) = (cmax(t1, u1), cmin(t2, u2));
            let eps = precision::p_confusion();
            let mut bx2 = Box2d::default();
            if (u1 - a).abs() > eps || (u2 - b).abs() > eps {
                let mut cp = bz.clone();
                cp.segment(a, b).map_err(Error::Geom)?;
                for p in cp.poles_xy() {
                    bx2.add_pnt(Pnt2d(XY::new(p[0], p[1])));
                }
            } else {
                for p in bz.poles_xy() {
                    bx2.add_pnt(Pnt2d(XY::new(p[0], p[1])));
                }
            }
            bx2.enlarge(tol);
            bx2
        }
        _ => {
            return Err(Error::NotImplemented(
                "GeomBndLib_Curve2d: hyperbola, parabola, offset or other curve",
            ))
        }
    };
    bx.add_box(&r);
    Ok(())
}

/// BRepTools::AddUVBounds(F, E, B)
fn add_uv_bounds_edge(f: &Face, e: &Edge, b: &mut Box2d) -> Result<()> {
    let (c2d, t1, t2, _) = bt::curve_on_surface(e, f);
    let Some(c2d) = c2d else { return Ok(()) };
    let mut boxc = Box2d::default();
    add_2d_curve(&c2d, t1, t2, 0., &mut boxc)?;
    let (mut xmin, mut ymin, mut xmax, mut ymax) = (0.0, 0.0, 0.0, 0.0);
    if !boxc.is_void() {
        (xmin, ymin, xmax, ymax) = boxc.get()?;
    }
    let (s, _) = bt::surface(f);
    let mut s = s.expect("face with a surface");
    let (umin, umax, vmin, vmax) = s.bounds();
    if let Surface::RectangularTrimmed(t) = &*s {
        let b = t.basis_surface().clone();
        s = b;
    }
    let is_bspline = matches!(&*s, Surface::BSpline(_));
    let tol2 = 100. * precision::confusion() * precision::confusion();
    if !s.is_u_periodic() {
        let mut is_up = false;
        if is_bspline && (xmin < umin || xmax > umax) {
            is_up = true;
            if !s.is_u_closed() {
                let vstep = vmax - vmin;
                let mut v = vmin;
                while v <= vmax {
                    let p1 = s.d0(umin, v).map_err(Error::Geom)?;
                    let p2 = s.d0(umax, v).map_err(Error::Geom)?;
                    if p1.square_distance(&p2) > tol2 {
                        is_up = false;
                        break;
                    }
                    v += vstep;
                }
            }
            if is_up {
                let v = (vmin + vmax) * 0.5;
                let mut us = Vec::new();
                if xmin < umin {
                    for x in [xmin, (xmin + umin) * 0.5, umin] {
                        us.push((x, x + umax - umin));
                    }
                }
                if xmax > umax {
                    for x in [umax, (xmax + umax) * 0.5, xmax] {
                        us.push((x, x - umax + umin));
                    }
                }
                for (a, bb) in us {
                    let p1 = s.d0(a, v).map_err(Error::Geom)?;
                    let p2 = s.d0(bb, v).map_err(Error::Geom)?;
                    if p1.square_distance(&p2) > tol2 {
                        is_up = false;
                        break;
                    }
                }
            }
        }
        if !is_up {
            if xmin < umin && umin < xmax {
                xmin = umin;
            }
            if xmin < umax && umax < xmax {
                xmax = umax;
            }
        }
    }
    if !s.is_v_periodic() {
        let mut is_vp = false;
        if is_bspline && (ymin < vmin || ymax > vmax) {
            is_vp = true;
            if !s.is_v_closed() {
                let ustep = umax - umin;
                let mut u = umin;
                while u <= umax {
                    let p1 = s.d0(u, vmin).map_err(Error::Geom)?;
                    let p2 = s.d0(u, vmax).map_err(Error::Geom)?;
                    if p1.square_distance(&p2) > tol2 {
                        is_vp = false;
                        break;
                    }
                    u += ustep;
                }
            }
            if is_vp {
                let u = (umin + umax) * 0.5;
                let mut vs = Vec::new();
                if ymin < vmin {
                    for y in [ymin, (ymin + vmin) * 0.5, vmin] {
                        vs.push((y, y + vmax - vmin));
                    }
                }
                if ymax > vmax {
                    for y in [vmax, (ymax + vmax) * 0.5, ymax] {
                        vs.push((y, y - vmax + vmin));
                    }
                }
                for (a, bb) in vs {
                    let p1 = s.d0(u, a).map_err(Error::Geom)?;
                    let p2 = s.d0(u, bb).map_err(Error::Geom)?;
                    if p1.square_distance(&p2) > tol2 {
                        is_vp = false;
                        break;
                    }
                }
            }
        }
        if !is_vp {
            if ymin < vmin && vmin < ymax {
                ymin = vmin;
            }
            if ymin < vmax && vmax < ymax {
                ymax = vmax;
            }
        }
    }
    let mut bs = Box2d::default();
    bs.update4(xmin, ymin, xmax, ymax);
    b.add_box(&bs);
    Ok(())
}

/// BRepTools::UVBounds(F): (UMin, UMax, VMin, VMax) of the face's pcurves, or of its surface when it has none.
pub fn uv_bounds(face: &Face) -> Result<(f64, f64, f64, f64)> {
    let mut f = face.clone();
    f.set_orientation(Orientation::Forward);
    let mut bx = Box2d::default();
    let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        add_uv_bounds_edge(&f, &e, &mut bx)?;
        ex.next();
    }
    if bx.is_void() {
        let (s, _) = bt::surface(&f);
        if let Some(s) = s {
            let (umin, umax, vmin, vmax) = s.bounds();
            bx.update4(umin, vmin, umax, vmax);
        }
    }
    let mut b = Box2d::default();
    b.add_box(&bx);
    if b.is_void() {
        return Ok((0., 0., 0., 0.));
    }
    let (umin, vmin, umax, vmax) = b.get()?;
    Ok((umin, umax, vmin, vmax))
}
