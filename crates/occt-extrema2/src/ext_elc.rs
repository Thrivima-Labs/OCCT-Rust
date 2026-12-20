//! Extrema_ExtElC: extrema between a line and a conic (line, circle, ellipse, hyperbola, parabola) and between
//! two coplanar circles, and the Extrema_ExtElC2d line/circle case the planar line/circle path uses. The
//! line/line, line/circle and line/ellipse code comes from occt-classify (verified there); line/hyperbola,
//! line/parabola and circle/circle are new here.

use occt_extrema::POnCurv;
use occt_gp::{elclib, precision, Ax22d, Circ, Circ2d, Dir, Dir2d, Elips, Hypr, Lin, Lin2d, Parab, Pln, Pnt, Pnt2d, Vec2d, Vec3, XYZ};
use occt_intana::ana2d::AnaIntersection;
use occt_math::{DirectPolynomialRoots, TrigonometricFunctionRoots};
use std::f64::consts::PI;

use crate::util::{dir2d_nc, dir_nc};
use crate::Result;

fn refine_dir(d: &mut Dir) {
    let mut c = [d.x(), d.y(), d.z()];
    let eps = f64::EPSILON;
    for i in 0..3 {
        let one = if c[i] > 0.0 { 1.0 } else { -1.0 };
        let (x1, x2) = (one - eps, one + eps);
        if c[i] > x1 && c[i] < x2 {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            c[i] = one;
            c[j] = 0.0;
            c[k] = 0.0;
            *d = dir_nc(c[0], c[1], c[2]);
            return;
        }
    }
}

/// ExtremaExtElC_TrigonometricRoots
struct TrigRoots {
    roots: [f64; 4],
    done: bool,
    nb: i32,
    infinite: bool,
}

impl TrigRoots {
    #[allow(clippy::too_many_arguments)]
    fn new(cc0: f64, sc0: f64, c0: f64, s0: f64, cte0: f64, binf: f64, bsup: f64) -> Result<TrigRoots> {
        let mut r = TrigRoots { roots: [0.0; 4], done: false, nb: 0, infinite: false };
        let (mut cc, mut sc, mut c, mut s, mut cte) = (cc0, sc0, c0, s0, cte0);
        let mut nbessai = 1;
        while nbessai <= 2 && !r.done {
            let m = TrigonometricFunctionRoots::new(cc, sc, c, s, cte, binf, bsup);
            if m.is_done() {
                r.done = true;
                if m.infinite_roots() {
                    r.infinite = true;
                } else {
                    let two_pi = PI + PI;
                    r.nb = m.nb_solutions()?;
                    for i in 0..r.nb as usize {
                        r.roots[i] = m.value(i as i32 + 1)?;
                        if r.roots[i] < 0.0 {
                            r.roots[i] += two_pi;
                        }
                        if r.roots[i] > two_pi {
                            r.roots[i] -= two_pi;
                        }
                    }
                    let max_coef = cc0.max(sc0).max(c0).max(s0).max(cte0);
                    let prec = (1.0e-8f64).max(1.0e-12 * max_coef);
                    let sv = r.nb as usize;
                    for i in 0..sv {
                        let (si, co) = elclib::sin_cos(r.roots[i]);
                        let y = co * (cc0 * co + (sc0 + sc0) * si + c0) + s0 * si + cte0;
                        if y.abs() > prec {
                            r.nb -= 1;
                            r.roots[i] = 1000.0;
                        }
                    }
                    loop {
                        let mut sorted = true;
                        for i in 1..sv {
                            let j = i - 1;
                            if r.roots[i] < r.roots[j] {
                                sorted = false;
                                r.roots.swap(i, j);
                            }
                        }
                        if sorted {
                            break;
                        }
                    }
                    r.infinite = false;
                    if r.nb == 0 && (cc0.abs() + sc0.abs() + c0.abs() + s0.abs()) < 1e-10 && cte0.abs() < 1e-10 {
                        r.infinite = true;
                    }
                }
            } else {
                if cc.abs() < 1e-10 {
                    cc = 0.0;
                }
                if sc.abs() < 1e-10 {
                    sc = 0.0;
                }
                if c.abs() < 1e-10 {
                    c = 0.0;
                }
                if s.abs() < 1e-10 {
                    s = 0.0;
                }
                if cte.abs() < 1e-10 {
                    cte = 0.0;
                }
                nbessai += 1;
            }
        }
        Ok(r)
    }
}

/// Extrema_ExtElC (the line/conic constructors).
#[derive(Clone, Debug, Default)]
pub struct ExtElC {
    pub done: bool,
    pub parallel: bool,
    pub sq: Vec<f64>,
    pub pts: Vec<(POnCurv, POnCurv)>,
    /// mySqDist[0] when parallel.
    pub par_sq: f64,
}

impl ExtElC {
    /// Extrema_ExtElC(Lin, Lin, Tol)
    pub fn lin_lin(c1: &Lin, c2: &Lin) -> ExtElC {
        let mut r = ExtElC::default();
        let d1 = c1.position().direction();
        let d2 = c2.position().direction();
        let cos_a = d1.dot(d2);
        let sq_sin_a = 1.0 - cos_a * cos_a;
        let (mut u1, mut u2) = (0.0, 0.0);
        if sq_sin_a < occt_gp::gp::resolution() || d1.is_parallel(d2, precision::angular()) {
            r.parallel = true;
        } else {
            let l1l2 = c2.location().xyz() - c1.location().xyz();
            let d1l = d1.xyz().dot(l1l2);
            let d2l = d2.xyz().dot(l1l2);
            u1 = (d1l - cos_a * d2l) / sq_sin_a;
            u2 = (cos_a * d1l - d2l) / sq_sin_a;
            r.parallel = precision::is_infinite(u1) || precision::is_infinite(u2);
        }
        if r.parallel {
            r.par_sq = c2.square_distance(c1.location());
            r.done = true;
            return r;
        }
        let p1 = elclib::value_lin(u1, c1);
        let p2 = elclib::value_lin(u2, c2);
        r.sq.push(p1.square_distance(&p2));
        r.pts.push((POnCurv::new(u1, p1), POnCurv::new(u2, p2)));
        r.done = true;
        r
    }

    /// PlanarLineCircleExtrema: true when the line lies in a plane parallel to the circle's.
    fn planar_lin_circ(&mut self, lin: &Lin, circ: &Circ) -> Result<bool> {
        let dc = circ.axis().direction();
        let dl = lin.direction();
        if dc.dot(dl).abs() > precision::angular() {
            return Ok(false);
        }
        let cloc = circ.location().xyz();
        let dcx = circ.position().x_direction().xyz();
        let dcy = circ.position().y_direction().xyz();
        let lloc = lin.location().xyz();
        let ldir = dl.xyz();
        let vcl = lloc - cloc;
        let axis = Ax22d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX, Dir2d::DY);
        let circ2d = Circ2d::from_ax22d(&axis, circ.radius())?;
        let pl = Pnt2d::new(vcl.dot(dcx), vcl.dot(dcy));
        let dl2 = dir2d_nc(ldir.dot(dcx), ldir.dot(dcy));
        let lin2d = Lin2d::new(pl, dl2);
        // Extrema_ExtElC2d(Lin2d, Circ2d): always the two points of the circle at the line's normal.
        let ext2d = ext_elc2d_lin_circ(&lin2d, &circ2d);
        let inters = AnaIntersection::lin_circ(&lin2d, &circ2d);
        self.done = true;
        let nbsol = inters.nb_points()? as usize;
        let mut params: Vec<(f64, f64)> = ext2d.to_vec();
        for k in 1..=nbsol {
            let p = inters.point(k as i32)?;
            params.push((p.param_on_first(), p.param_on_second()?));
        }
        for (lp, cp) in params {
            let pl = elclib::line_value(lp, lin.position());
            let pc = elclib::circle_value(cp, circ.position(), circ.radius());
            self.sq.push(pl.square_distance(&pc));
            self.pts.push((POnCurv::new(lp, pl), POnCurv::new(cp, pc)));
        }
        Ok(true)
    }

    /// Extrema_ExtElC(Lin, Circ, Tol)
    pub fn lin_circ(c1: &Lin, c2: &Circ) -> Result<ExtElC> {
        let mut r = ExtElC::default();
        if r.planar_lin_circ(c1, c2)? {
            return Ok(r);
        }
        let mut d = *c1.direction();
        let d1 = d;
        let x2 = *c2.x_axis().direction();
        let y2 = *c2.y_axis().direction();
        let z2 = *c2.axis().direction();
        let (dx, dy, dz) = (d.dot(&x2), d.dot(&y2), d.dot(&z2));
        d = dir_nc(dx, dy, dz);
        refine_dir(&mut d);
        let (dx, dy) = (d.x(), d.y());
        let o1 = *c1.location();
        let o2 = *c2.location();
        let mut o2o1 = Vec3::from_points(&o2, &o1);
        let ro2o1 = o2o1.magnitude();
        if ro2o1 > occt_gp::gp::resolution() {
            o2o1 = o2o1.multiplied(1.0 / ro2o1);
            let mut ddo =
                dir_nc(o2o1.dot(&Vec3::from_dir(&x2)), o2o1.dot(&Vec3::from_dir(&y2)), o2o1.dot(&Vec3::from_dir(&z2)));
            refine_dir(&mut ddo);
            o2o1 = Vec3::from_xyz(ddo.xyz() * ro2o1);
        } else {
            o2o1 = Vec3::new(
                o2o1.dot(&Vec3::from_dir(&x2)),
                o2o1.dot(&Vec3::from_dir(&y2)),
                o2o1.dot(&Vec3::from_dir(&z2)),
            );
        }
        let vxyz: XYZ = d.xyz() * o2o1.dot(&Vec3::from_dir(&d)) - o2o1.xyz();
        let tol = 1.0e-12;
        let rr = c2.radius();
        let mut a5 = rr * dx * dy;
        let mut a1 = -2.0 * a5;
        let mut a2 = 0.5 * rr * (dx * dx - dy * dy);
        let mut a3 = vxyz.y;
        let mut a4 = -vxyz.x;
        for a in [&mut a1, &mut a2, &mut a3, &mut a4, &mut a5] {
            if *a >= -tol && *a <= tol {
                *a = 0.0;
            }
        }
        let sol = TrigRoots::new(a1, a2, a3, a4, a5, 0.0, PI + PI)?;
        if !sol.done {
            return Ok(r);
        }
        if sol.infinite {
            r.parallel = true;
            r.par_sq = rr * rr;
            r.done = true;
            return Ok(r);
        }
        for k in 0..sol.nb as usize {
            let u2 = sol.roots[k];
            let p2 = elclib::value_circ(u2, c2);
            let u1 = Vec3::from_points(&o1, &p2).dot(&Vec3::from_dir(&d1));
            let p1 = elclib::value_lin(u1, c1);
            r.sq.push(p1.square_distance(&p2));
            r.pts.push((POnCurv::new(u1, p1), POnCurv::new(u2, p2)));
        }
        r.done = true;
        Ok(r)
    }

    /// Extrema_ExtElC(Lin, Elips)
    pub fn lin_elips(c1: &Lin, c2: &Elips) -> Result<ExtElC> {
        let mut r = ExtElC::default();
        let d1 = *c1.direction();
        let x2 = *c2.x_axis().direction();
        let y2 = *c2.y_axis().direction();
        let z2 = *c2.axis().direction();
        let (dx, dy, dz) = (d1.dot(&x2), d1.dot(&y2), d1.dot(&z2));
        let d = dir_nc(dx, dy, dz);
        let o1 = *c1.location();
        let o2 = *c2.location();
        let mut o2o1 = Vec3::from_points(&o2, &o1);
        o2o1 =
            Vec3::new(o2o1.dot(&Vec3::from_dir(&x2)), o2o1.dot(&Vec3::from_dir(&y2)), o2o1.dot(&Vec3::from_dir(&z2)));
        let vxyz: XYZ = d.xyz() * o2o1.dot(&Vec3::from_dir(&d)) - o2o1.xyz();
        let maj = c2.major_radius();
        let min = c2.minor_radius();
        let mut a5 = maj * min * dx * dy;
        let mut a1 = -2.0 * a5;
        let r2 = maj * maj;
        let rr2 = min * min;
        let mut a2 = (r2 * dx * dx - rr2 * dy * dy - r2 + rr2) / 2.0;
        let mut a3 = min * vxyz.y;
        let mut a4 = -maj * vxyz.x;
        let eps = 1.0e-12;
        for a in [&mut a5, &mut a1, &mut a2, &mut a3, &mut a4] {
            if a.abs() <= eps {
                *a = 0.0;
            }
        }
        let sol = TrigRoots::new(a1, a2, a3, a4, a5, 0.0, PI + PI)?;
        if !sol.done {
            return Ok(r);
        }
        if sol.infinite {
            r.parallel = true;
            let ap = elclib::ellipse_value(0.0, c2.position(), maj, min);
            r.par_sq = c1.square_distance(&ap);
            r.done = true;
            return Ok(r);
        }
        for k in 0..sol.nb as usize {
            let u2 = sol.roots[k];
            let p2 = elclib::value_elips(u2, c2);
            let u1 = Vec3::from_points(&o1, &p2).dot(&Vec3::from_dir(&d1));
            let p1 = elclib::value_lin(u1, c1);
            r.sq.push(p1.square_distance(&p2));
            r.pts.push((POnCurv::new(u1, p1), POnCurv::new(u2, p2)));
        }
        r.done = true;
        Ok(r)
    }
}

/// Extrema_ExtElC2d(Lin2d, Circ2d, Tol): (line parameter, circle parameter) of the two extrema.
fn ext_elc2d_lin_circ(c1: &Lin2d, c2: &Circ2d) -> [(f64, f64); 2] {
    let d = c1.direction();
    let x2 = *c2.x_axis().direction();
    let y2 = *c2.y_axis().direction();
    let dx = d.dot(&x2);
    let dy = d.dot(&y2);
    let o1 = *c1.location();
    let mut teta = [0.0; 2];
    teta[0] = if dy.abs() <= f64::EPSILON { PI / 2.0 } else { (-dx / dy).atan() };
    teta[1] = teta[0] + PI;
    if teta[0] < 0.0 {
        teta[0] += 2.0 * PI;
    }
    let mut out = [(0.0, 0.0); 2];
    for (k, t) in teta.iter().enumerate() {
        let p2 = elclib::value_circ2d(*t, c2);
        let u1 = Vec2d::from_points(&o1, &p2).dot(&Vec2d::from_dir(d));
        out[k] = (u1, *t);
    }
    out
}


impl ExtElC {
    /// Extrema_ExtElC(Lin, Hypr): a quartic in v = exp(u).
    pub fn lin_hypr(c1: &Lin, c2: &Hypr) -> Result<ExtElC> {
        let mut r = ExtElC::default();
        let d1 = *c1.direction();
        let x2 = *c2.x_axis().direction();
        let y2 = *c2.y_axis().direction();
        let z2 = *c2.axis().direction();
        let (dx, dy, dz) = (d1.dot(&x2), d1.dot(&y2), d1.dot(&z2));
        let d = dir_nc(dx, dy, dz);
        let o1 = *c1.location();
        let o2 = *c2.location();
        let mut o2o1 = Vec3::from_points(&o2, &o1);
        o2o1 =
            Vec3::new(o2o1.dot(&Vec3::from_dir(&x2)), o2o1.dot(&Vec3::from_dir(&y2)), o2o1.dot(&Vec3::from_dir(&z2)));
        let vxyz: XYZ = d.xyz() * o2o1.dot(&Vec3::from_dir(&d)) - o2o1.xyz();
        let (vx, vy) = (vxyz.x, vxyz.y);
        let rr = c2.major_radius();
        let r_ = c2.minor_radius();
        let a = -2.0 * rr * r_ * dx * dy;
        let b = -rr * rr * dx * dx - r_ * r_ * dy * dy + rr * rr + r_ * r_;
        let a1 = a + b;
        let a2 = 2.0 * rr * vx + 2.0 * r_ * vy;
        let a4 = -2.0 * rr * vx + 2.0 * r_ * vy;
        let a5 = a - b;
        let sol = DirectPolynomialRoots::quartic(a1, a2, 0.0, a4, a5);
        if !sol.is_done() {
            return Ok(r);
        }
        for k in 1..=sol.nb_solutions() {
            let v = sol.value(k)?;
            if v > 0.0 {
                let u2 = v.ln();
                let p2 = elclib::value_hypr(u2, c2);
                let u1 = Vec3::from_points(&o1, &p2).dot(&Vec3::from_dir(&d1));
                let p1 = elclib::value_lin(u1, c1);
                r.sq.push(p1.square_distance(&p2));
                r.pts.push((POnCurv::new(u1, p1), POnCurv::new(u2, p2)));
            }
        }
        r.done = true;
        Ok(r)
    }

    /// Extrema_ExtElC(Lin, Parab): a cubic in the parabola parameter.
    pub fn lin_parab(c1: &Lin, c2: &Parab) -> Result<ExtElC> {
        let mut r = ExtElC::default();
        let d1 = *c1.direction();
        let x2 = *c2.x_axis().direction();
        let y2 = *c2.y_axis().direction();
        let z2 = *c2.axis().direction();
        let (dx, dy, dz) = (d1.dot(&x2), d1.dot(&y2), d1.dot(&z2));
        let d = dir_nc(dx, dy, dz);
        let o1 = *c1.location();
        let o2 = *c2.location();
        let mut o2o1 = Vec3::from_points(&o2, &o1);
        o2o1 =
            Vec3::new(o2o1.dot(&Vec3::from_dir(&x2)), o2o1.dot(&Vec3::from_dir(&y2)), o2o1.dot(&Vec3::from_dir(&z2)));
        let vxyz: XYZ = d.xyz() * o2o1.dot(&Vec3::from_dir(&d)) - o2o1.xyz();
        let p = c2.parameter();
        let a1 = (1.0 - dx * dx) / (2.0 * p * p);
        let a2 = -3.0 * dx * dy / (2.0 * p);
        let a3 = 1.0 - dy * dy + vxyz.x / p;
        let a4 = vxyz.y;
        let sol = DirectPolynomialRoots::cubic(a1, a2, a3, a4);
        if !sol.is_done() {
            return Ok(r);
        }
        for k in 1..=sol.nb_solutions() {
            let u2 = sol.value(k)?;
            let p2 = elclib::value_parab(u2, c2);
            let u1 = Vec3::from_points(&o1, &p2).dot(&Vec3::from_dir(&d1));
            let p1 = elclib::value_lin(u1, c1);
            r.sq.push(p1.square_distance(&p2));
            r.pts.push((POnCurv::new(u1, p1), POnCurv::new(u2, p2)));
        }
        r.done = true;
        Ok(r)
    }

    /// Extrema_ExtElC(Circ, Circ): coplanar circles and parallel coaxial circles (not done otherwise);
    /// coaxial circles in parallel planes (including coplanar concentric ones) are parallel with exact
    /// O(1) squared minimum distance `(r1 - r2)^2 + dz^2` (and antipodal maximum `(r1 + r2)^2 + dz^2`).
    pub fn circ_circ(c1: &Circ, c2: &Circ) -> Result<ExtElC> {
        let mut r = ExtElC::default();
        let tol_a = precision::angular();
        let tol_d = precision::confusion();
        let tol_d2 = tol_d * tol_d;
        let pc1 = *c1.location();
        let dc1 = *c1.axis().direction();
        let pc2 = *c2.location();
        let dc2 = *c2.axis().direction();
        if !dc1.is_parallel(&dc2, tol_a) {
            return Ok(r);
        }
        let plc1 = Pln::from_pnt_dir(pc1, dc1);
        let d2 = plc1.square_distance(&pc2);
        let v12 = pc2.xyz() - pc1.xyz();
        let dz = v12.dot(dc1.xyz());
        let v_planar = v12 - dc1.xyz() * dz;
        if v_planar.square_modulus() < tol_d2 {
            r.parallel = true;
            r.done = true;
            let dr = c1.radius() - c2.radius();
            r.par_sq = if d2 < tol_d2 { dr * dr } else { dr * dr + dz * dz };
            return Ok(r);
        }
        if d2 >= tol_d2 {
            return Ok(r);
        }
        r.done = true;
        let (mut j1, mut j2) = (0usize, 1usize);
        let (mut ac1, mut ac2) = (*c1, *c2);
        if c2.radius() > c1.radius() {
            j1 = 1;
            j2 = 0;
            ac1 = *c2;
            ac2 = *c1;
        }
        let r1 = ac1.radius();
        let r2 = ac2.radius();
        let pc1 = *ac1.location();
        let pc2 = *ac2.location();
        let d12 = pc1.distance(&pc2);
        let dir12 = Dir::from_vec(Vec3::from_points(&pc1, &pc2))?;
        let p11 = Pnt::from_xyz(pc1.xyz() - dir12.xyz() * r1);
        let p12 = Pnt::from_xyz(pc1.xyz() + dir12.xyz() * r1);
        let p21 = Pnt::from_xyz(pc2.xyz() - dir12.xyz() * r2);
        let p22 = Pnt::from_xyz(pc2.xyz() + dir12.xyz() * r2);
        let t11 = elclib::parameter_circ(&ac1, &p11);
        let t12 = elclib::parameter_circ(&ac1, &p12);
        let t21 = elclib::parameter_circ(&ac2, &p21);
        let t22 = elclib::parameter_circ(&ac2, &p22);
        let mut push = |ta: f64, pa: Pnt, tb: f64, pb: Pnt, sq: f64| {
            let mut pair = [POnCurv::new(0.0, Pnt::default()); 2];
            pair[j1] = POnCurv::new(ta, pa);
            pair[j2] = POnCurv::new(tb, pb);
            r.pts.push((pair[0], pair[1]));
            r.sq.push(sq);
        };
        push(t11, p11, t21, p21, p11.square_distance(&p21));
        push(t11, p11, t22, p22, p11.square_distance(&p22));
        push(t12, p12, t21, p21, p12.square_distance(&p21));
        push(t12, p12, t22, p22, p12.square_distance(&p22));
        let out = d12 > (r1 + r2 + tol_d);
        let inn = d12 < (r1 - r2 - tol_d);
        if !out && !inn {
            let alpha = 0.5 * (r1 * r1 - r2 * r2 + d12 * d12) / d12;
            let mut val = r1 * r1 - alpha * alpha;
            if val < 0. {
                val = -val;
            }
            let beta = val.sqrt();
            let pt = pc1.xyz() + dir12.xyz() * alpha;
            let dlt = dc1.crossed(&dir12)?;
            let pl1 = Pnt::from_xyz(pt + dlt.xyz() * beta);
            let pl2 = Pnt::from_xyz(pt - dlt.xyz() * beta);
            let dist2 = pl1.square_distance(&pl2);
            push(elclib::parameter_circ(&ac1, &pl1), pl1, elclib::parameter_circ(&ac2, &pl1), pl1, 0.);
            if dist2 > tol_d2 {
                push(elclib::parameter_circ(&ac1, &pl2), pl2, elclib::parameter_circ(&ac2, &pl2), pl2, 0.);
            }
        }
        Ok(r)
    }
}
