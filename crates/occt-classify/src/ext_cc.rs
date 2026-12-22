//! Extrema_ExtCC between an edge curve and a straight line, the case BRepClass3d_BndBoxTreeSelectorLine needs:
//! Extrema_ExtElC for line/line, line/circle (with its planar Extrema_ExtElC2d + IntAna2d path) and line/ellipse,
//! and Extrema_ExtCC's result filtering (PrepareResults, PrepareParallelResult). Line/hyperbola, line/parabola and
//! free-form curves (Extrema_ECC) are not ported: they return Error::NotImplemented.

use occt_bnd::BndRange;
use occt_extrema::curve_tool::{tool_is_periodic, CurveTool};
use occt_extrema::{ExtPElC, POnCurv};
use occt_geom::CurveType;
use occt_gp::{elclib, precision, Ax22d, Circ, Circ2d, Dir, Dir2d, Elips, Lin, Lin2d, Pnt, Pnt2d, Vec2d, Vec3, XYZ};
use occt_intana::ana2d::AnaIntersection;
use occt_math::TrigonometricFunctionRoots;
use std::f64::consts::PI;

use crate::util::{dir2d_nc, dir_nc, REAL_LAST};
use crate::{Error, Result};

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

/// The result of Extrema_ExtCC(C1, C2, U1, U2, V1, V2) for a straight line C2.
#[derive(Clone, Debug, Default)]
pub struct ExtCC {
    pub done: bool,
    pub parallel: bool,
    pub sq: Vec<f64>,
    pub pts: Vec<(POnCurv, POnCurv)>,
}

/// Extrema_ExtCC(C1, Line, U11, U12, U21, U22) with the default tolerances (1e-10).
pub fn ext_cc_line<C: CurveTool + ?Sized>(c1: &C, line: &Lin, u11: f64, u12: f64, u21: f64, u22: f64) -> Result<ExtCC> {
    // The line comes as GeomAdaptor_Curve::Load(Geom_Line, U21, U22), which throws on a reversed range.
    if u21 > u22 {
        return Err(Error::Construction("GeomAdaptor_Curve::Load"));
    }
    let mut r = ExtCC::default();
    let val2 = |u: f64| elclib::value_lin(u, line);
    let p1f = if !precision::is_infinite(u11) { Some(c1.value(u11)?) } else { None };
    let p1l = if !precision::is_infinite(u12) { Some(c1.value(u12)?) } else { None };
    let p2f = if !precision::is_infinite(u21) { Some(val2(u21)) } else { None };
    let p2l = if !precision::is_infinite(u22) { Some(val2(u22)) } else { None };
    let d = |a: Option<Pnt>, b: Option<Pnt>| match (a, b) {
        (Some(a), Some(b)) => a.square_distance(&b),
        _ => REAL_LAST,
    };
    let dists = [d(p1f, p2f), d(p1f, p2l), d(p1l, p2f), d(p1l, p2l)];
    let t1 = c1.get_type();
    if !matches!(t1, CurveType::Line | CurveType::Circle | CurveType::Ellipse) {
        return ext_cc_line_general(c1, line, u11, u12, u21, u22);
    }
    let alg = match t1 {
        CurveType::Line => ExtElC::lin_lin(&c1.line()?, line),
        CurveType::Circle => ExtElC::lin_circ(line, &c1.circle()?)?,
        CurveType::Ellipse => ExtElC::lin_elips(line, &c1.ellipse()?)?,
        _ => unreachable!(),
    };
    let inverse = t1 != CurveType::Line;
    r.done = alg.done;
    if !r.done {
        return Ok(r);
    }
    r.parallel = alg.parallel;
    if r.parallel {
        prepare_parallel(&mut r, c1, line, t1, u11, u12, u21, u22, alg.par_sq, &dists, [p1f, p1l, p2f, p2l])?;
        return Ok(r);
    }
    for (k, (a, b)) in alg.pts.iter().enumerate() {
        let (mut u, mut u2) = if !inverse { (a.parameter(), b.parameter()) } else { (b.parameter(), a.parameter()) };
        if tool_is_periodic(c1)? {
            u = elclib::in_period(u, u11, u11 + c1.period()?);
        }
        // The line is not periodic.
        let _ = &mut u2;
        let e = f64::EPSILON;
        if u >= u11 - e && u <= u12 + e && u2 >= u21 - e && u2 <= u22 + e {
            r.sq.push(alg.sq[k]);
            if !inverse {
                r.pts.push((POnCurv::new(u, a.value()), POnCurv::new(u2, b.value())));
            } else {
                // P1 is on the line, P2 on the edge curve: stored as (P2, P1).
                r.pts.push((POnCurv::new(u, b.value()), POnCurv::new(u2, a.value())));
            }
        }
    }
    Ok(r)
}

#[allow(clippy::too_many_arguments)]
fn prepare_parallel<C: CurveTool + ?Sized>(
    r: &mut ExtCC,
    c1: &C,
    line: &Lin,
    t1: CurveType,
    ut11: f64,
    ut12: f64,
    ut21: f64,
    ut22: f64,
    sq_dist: f64,
    dists: &[f64; 4],
    ends: [Option<Pnt>; 4],
) -> Result<()> {
    if t1 != CurveType::Line && t1 != CurveType::Circle {
        r.sq.push(sq_dist);
        r.done = true;
        r.parallel = true;
        return Ok(());
    }
    if t1 == CurveType::Circle {
        // Circle and line: aType1 != aType2, not reversed.
        let ponc = c1.value(ut11)?;
        let mut e = ExtPElC::new();
        e.perform_lin(&ponc, line, precision::confusion(), ut21, ut22);
        if e.is_done() {
            r.sq.push(sq_dist);
        } else {
            r.parallel = false;
        }
        return Ok(());
    }
    let first_inf = precision::is_infinite(ut11) && precision::is_infinite(ut12);
    let last_inf = precision::is_infinite(ut21) && precision::is_infinite(ut22);
    if first_inf || last_inf {
        r.sq.push(sq_dist);
        return Ok(());
    }
    r.parallel = false;
    let lin1 = c1.line()?;
    let lin2 = *line;
    let opposite = lin1.direction().dot(lin2.direction()) < 0.0;
    let mut range2 = BndRange::new(ut21, ut22).map_err(|_| Error::Domain("Bnd_Range"))?;
    let mut proj = BndRange::default();
    if precision::is_infinite(ut11) {
        proj.add(if opposite { precision::infinite() } else { -precision::infinite() });
    } else {
        proj.add(elclib::parameter_lin(&lin2, &elclib::value_lin(ut11, &lin1)));
    }
    if precision::is_infinite(ut12) {
        proj.add(if opposite { -precision::infinite() } else { precision::infinite() });
    } else {
        proj.add(elclib::parameter_lin(&lin2, &elclib::value_lin(ut12, &lin1)));
    }
    range2.common(&proj);
    if range2.delta() > precision::confusion() {
        r.sq.clear();
        r.pts.clear();
        r.sq.push(sq_dist);
        r.parallel = true;
    } else if !range2.is_void() {
        r.sq.clear();
        r.pts.clear();
        let (a, b) = range2.get_bounds().expect("non-void range");
        let par2 = 0.5 * (a + b);
        let p = elclib::value_lin(par2, &lin2);
        let pp2 = POnCurv::new(par2, p);
        let par1 = elclib::parameter_lin(&lin1, &p);
        let p1 = elclib::value_lin(par1, &lin1);
        r.pts.push((POnCurv::new(par1, p1), pp2));
        r.sq.push(sq_dist);
    } else {
        let mut dmin = dists[0];
        let mut imin = 0;
        for (i, d) in dists.iter().enumerate().skip(1) {
            if dmin > *d {
                dmin = *d;
                imin = i;
            }
        }
        let [p1f, p1l, p2f, p2l] = ends;
        let (a, b) = match imin {
            0 => (POnCurv::new(ut11, p1f.unwrap_or_default()), POnCurv::new(ut21, p2f.unwrap_or_default())),
            1 => (POnCurv::new(ut11, p1f.unwrap_or_default()), POnCurv::new(ut22, p2l.unwrap_or_default())),
            2 => (POnCurv::new(ut12, p1l.unwrap_or_default()), POnCurv::new(ut21, p2f.unwrap_or_default())),
            _ => (POnCurv::new(ut12, p1l.unwrap_or_default()), POnCurv::new(ut22, p2l.unwrap_or_default())),
        };
        r.sq.clear();
        r.pts.clear();
        r.pts.push((a, b));
        r.sq.push(dmin);
    }
    Ok(())
}

/// General curve-vs-line extrema for free-form curves (BSpline, Bezier, Offset, Other) and Hyperbola/Parabola.
/// Minimizes perpendicular squared distance `||(C(u) - O) - w(u) D||^2` over `[u11, u12]`, keeping stationary
/// minima and endpoints whose line parameter `w(u)` falls inside `[u21, u22]`.
fn ext_cc_line_general<C: CurveTool + ?Sized>(
    c1: &C,
    line: &Lin,
    u11: f64,
    u12: f64,
    u21: f64,
    u22: f64,
) -> Result<ExtCC> {
    let mut r = ExtCC { done: true, ..Default::default() };
    if precision::is_infinite(u11) || precision::is_infinite(u12) || u12 <= u11 {
        return Ok(r);
    }
    let o = *line.location();
    let d = *line.direction();
    let dv = Vec3::from_dir(&d);

    let eval_fg = |u: f64| -> Result<(Pnt, f64, f64, f64)> {
        let (p, dp) = c1.d1(u)?;
        let diff = Vec3::from_points(&o, &p);
        let w = diff.dot(&dv);
        let q = diff - dv.multiplied(w);
        let qp = dp - dv.multiplied(dp.dot(&dv));
        let f = q.square_magnitude();
        let g = q.dot(&qp);
        Ok((p, w, f, g))
    };

    let n_iv = c1.nb_intervals(occt_geom::Shape::C2).unwrap_or(1).max(1) as usize;
    let n_samp = (n_iv * 6).clamp(24, 128);
    let mut us = Vec::with_capacity(n_samp + 1);
    let mut fs = Vec::with_capacity(n_samp + 1);
    let mut gs = Vec::with_capacity(n_samp + 1);
    for i in 0..=n_samp {
        let u = if i == n_samp { u12 } else { u11 + (u12 - u11) * (i as f64 / n_samp as f64) };
        let (_, _, f, g) = eval_fg(u)?;
        us.push(u);
        fs.push(f);
        gs.push(g);
    }

    let u_tol = 1e-10 * (u12 - u11).max(1.0);
    let mut candidates: Vec<f64> = Vec::new();
    candidates.push(u11);
    candidates.push(u12);

    // Bracket local minima and derivative sign changes (g <= 0 -> g >= 0).
    for i in 0..n_samp {
        if (gs[i] <= 0.0 && gs[i + 1] >= 0.0)
            || (i > 0 && fs[i] <= fs[i - 1] && fs[i] <= fs[i + 1])
        {
            let mut a = if i > 0 && !(gs[i] <= 0.0 && gs[i + 1] >= 0.0) { us[i - 1] } else { us[i] };
            let mut b = us[i + 1];
            let mut ga = eval_fg(a)?.3;
            let mut gb = eval_fg(b)?.3;
            if ga <= 0.0 && gb >= 0.0 {
                // Bisection + secant on g(u) = 0.
                let mut u = 0.5 * (a + b);
                for _ in 0..40 {
                    if (b - a) <= u_tol {
                        break;
                    }
                    let u_sec = if (gb - ga).abs() > 1e-20 {
                        let s = a - ga * (b - a) / (gb - ga);
                        if s > a + 0.1 * (b - a) && s < b - 0.1 * (b - a) { s } else { 0.5 * (a + b) }
                    } else {
                        0.5 * (a + b)
                    };
                    u = u_sec;
                    let gm = eval_fg(u)?.3;
                    if gm.abs() <= 1e-15 {
                        break;
                    }
                    if gm < 0.0 {
                        a = u;
                        ga = gm;
                    } else {
                        b = u;
                        gb = gm;
                    }
                }
                candidates.push(u);
            } else {
                // Golden-section search on f(u).
                const INV_PHI: f64 = 0.6180339887498949;
                let mut x1 = b - INV_PHI * (b - a);
                let mut x2 = a + INV_PHI * (b - a);
                let mut f1 = eval_fg(x1)?.2;
                let mut f2 = eval_fg(x2)?.2;
                for _ in 0..40 {
                    if (b - a) <= u_tol {
                        break;
                    }
                    if f1 < f2 {
                        b = x2;
                        x2 = x1;
                        f2 = f1;
                        x1 = b - INV_PHI * (b - a);
                        f1 = eval_fg(x1)?.2;
                    } else {
                        a = x1;
                        x1 = x2;
                        f1 = f2;
                        x2 = a + INV_PHI * (b - a);
                        f2 = eval_fg(x2)?.2;
                    }
                }
                candidates.push(0.5 * (a + b));
            }
        }
    }

    let e = 1e-9;
    let mut kept_u: Vec<f64> = Vec::new();
    for u in candidates {
        let u = u.clamp(u11, u12);
        if kept_u.iter().any(|&ku| (ku - u).abs() <= 1e-7 * (u12 - u11).max(1.0)) {
            continue;
        }
        let (p1, w, f, _) = eval_fg(u)?;
        if w >= u21 - e && w <= u22 + e {
            let p2 = elclib::value_lin(w, line);
            kept_u.push(u);
            r.sq.push(f);
            r.pts.push((POnCurv::new(u, p1), POnCurv::new(w, p2)));
        }
    }
    Ok(r)
}
