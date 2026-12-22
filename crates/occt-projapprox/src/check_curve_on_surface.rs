//! GeomLib_CheckCurveOnSurface (ModelingData/TKGeomBase/GeomLib/GeomLib_CheckCurveOnSurface.cxx):
//! computes the maximum distance between a 3D curve and a curve-on-surface over their shared parameter range
//! using exact analytic extrema for Line/Line and (Circle|Ellipse)/(Circle|Ellipse), and PSO + NewtonMinimum
//! (with a second refined PSO fallback) per knot sub-interval otherwise.
//!
//! Includes a private copy of `math_PSO` (`performPSOWithGivenParticles`) and `math_BullardGenerator` because
//! `occt-math` does not export them yet (and `occt-brepbuilder2`'s copy is `pub(crate)` and grid-only).

use std::f64::consts::PI;

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceAdaptor};
use occt_bspl::cache::CurveCache;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{CurveType, GeomCurve, SurfaceType};
use occt_gp::{elclib, elslib, precision, Circ, Circ2d, Cone, Cylinder, Elips, Elips2d, Lin, Lin2d, Pln, Pnt, Sphere, Torus, Vec3, XYZ};
use occt_math::{
    Matrix, MultipleVarFunction, MultipleVarFunctionWithGradient, MultipleVarFunctionWithHessian, NewtonMinimum,
    Status, TrigonometricFunctionRoots, Vector,
};

use crate::app_cont::{cmax, cmin};

// ------------------------------------------------------------------------------------------ private math_PSO

const BORDER_DIVISOR: f64 = 1.0e4;

struct Bullard {
    hi: u32,
    lo: u32,
}

impl Bullard {
    fn new(seed: u32) -> Self {
        Bullard { hi: seed, lo: seed ^ 0x4961_6E42 }
    }
    fn next_int(&mut self) -> u32 {
        self.hi = (self.hi >> 2).wrapping_add(self.hi << 2);
        self.hi = self.hi.wrapping_add(self.lo);
        self.lo = self.lo.wrapping_add(self.hi);
        self.hi
    }
    fn next_real(&mut self) -> f64 {
        self.next_int() as f64 / (0xFFFF_FFFFu32 as f64)
    }
}

#[derive(Clone)]
struct Particle {
    position: [f64; 1],
    velocity: [f64; 1],
    best_position: [f64; 1],
    distance: f64,
    best_distance: f64,
}

impl Particle {
    fn new() -> Self {
        Particle {
            position: [0.0],
            velocity: [0.0],
            best_position: [0.0],
            distance: f64::MAX,
            best_distance: f64::MAX,
        }
    }
}

fn best_particle(pool: &[Particle]) -> usize {
    let mut b = 0;
    for i in 1..pool.len() {
        if pool[i].distance < pool[b].distance {
            b = i;
        }
    }
    b
}

fn worst_particle(pool: &[Particle]) -> usize {
    let mut w = 0;
    for i in 1..pool.len() {
        if pool[w].distance < pool[i].distance {
            w = i;
        }
    }
    w
}

/// math_PSO::performPSOWithGivenParticles (1D specialization matching GeomLib_CheckCurveOnSurface).
fn pso_with_particles(
    func: &mut TargetFunc<'_>,
    particles: &mut [Particle],
    low: f64,
    upp: f64,
    step: f64,
    nb_iter: i32,
) -> (f64, f64) {
    let min_u = low + (upp - low) / BORDER_DIVISOR;
    let max_u = upp - (upp - low) / BORDER_DIVISOR;

    let mut rnd = Bullard::new(1);
    for p in particles.iter_mut() {
        let ksi = rnd.next_real();
        p.velocity[0] = step * (ksi - 0.5) * 2.0;
    }

    let bp = best_particle(particles);
    let mut best_global_pos = particles[bp].position[0];
    let mut best_global_dist = particles[bp].distance;

    let term_vel = step / 2048.0;
    let mut min_u_val: Option<f64> = None;
    let mut max_u_val: Option<f64> = None;

    for a_step in 1..nb_iter {
        let mut min_vel = f64::MAX;

        for p in particles.iter_mut() {
            let ksi1 = rnd.next_real();
            let ksi2 = rnd.next_real();
            let retent = 0.72900;
            let person = 1.49445;
            let social = 1.49445;

            let prev_pos = p.position[0];
            p.velocity[0] = p.velocity[0] * retent
                + (p.best_position[0] - p.position[0]) * (person * ksi1)
                + (best_global_pos - p.position[0]) * (social * ksi2);
            p.position[0] += p.velocity[0];
            p.position[0] = cmin(cmax(p.position[0], min_u), max_u);
            min_vel = cmin(p.velocity[0].abs(), min_vel);

            let cur_pos = p.position[0];
            if cur_pos == min_u {
                let v = match min_u_val {
                    Some(v) => Some(v),
                    None => {
                        let v = func.eval_value(min_u);
                        if let Some(val) = v {
                            min_u_val = Some(val);
                        }
                        v
                    }
                };
                if let Some(val) = v {
                    p.distance = val;
                }
            } else if cur_pos == max_u {
                let v = match max_u_val {
                    Some(v) => Some(v),
                    None => {
                        let v = func.eval_value(max_u);
                        if let Some(val) = v {
                            max_u_val = Some(val);
                        }
                        v
                    }
                };
                if let Some(val) = v {
                    p.distance = val;
                }
            } else if cur_pos != prev_pos || p.distance == f64::MAX {
                if let Some(v) = func.eval_value(cur_pos) {
                    p.distance = v;
                }
            }
            if p.distance < p.best_distance {
                p.best_distance = p.distance;
                p.best_position[0] = p.position[0];
                if p.distance < best_global_dist {
                    best_global_dist = p.distance;
                    best_global_pos = p.position[0];
                }
            }
        }

        if min_vel <= term_vel {
            if a_step > 16 {
                break;
            }
            for p in particles.iter_mut() {
                let ksi = rnd.next_real();
                if p.position[0] == min_u || p.position[0] == max_u {
                    p.velocity[0] = if p.position[0] == min_u { step * ksi } else { -step * ksi };
                } else {
                    p.velocity[0] = step * (ksi - 0.5) * 2.0;
                }
            }
        }
    }

    (best_global_dist, best_global_pos)
}

// ------------------------------------------------------------------------------------------ target function

#[derive(Clone, Copy)]
enum FastSurf {
    Plane(Pln),
    Cylinder(Cylinder),
    Sphere(Sphere),
    Cone(Cone),
    Torus(Torus),
    Other,
}

impl FastSurf {
    fn from_cos(cos: &CurveOnSurface) -> Self {
        if cos.get_type() != CurveType::OtherCurve {
            return FastSurf::Other;
        }
        let Some(SurfaceAdaptor::Geom(gas)) = cos.get_surface() else {
            return FastSurf::Other;
        };
        match gas.get_type() {
            SurfaceType::Plane => gas.plane().map(FastSurf::Plane).unwrap_or(FastSurf::Other),
            SurfaceType::Cylinder => gas.cylinder().map(FastSurf::Cylinder).unwrap_or(FastSurf::Other),
            SurfaceType::Sphere => gas.sphere().map(FastSurf::Sphere).unwrap_or(FastSurf::Other),
            SurfaceType::Cone => gas.cone().map(FastSurf::Cone).unwrap_or(FastSurf::Other),
            SurfaceType::Torus => gas.torus().map(FastSurf::Torus).unwrap_or(FastSurf::Other),
            _ => FastSurf::Other,
        }
    }

    #[inline(always)]
    fn value(&self, u: f64, v: f64) -> Option<Pnt> {
        Some(match self {
            FastSurf::Plane(p) => elslib::value_pln(u, v, p),
            FastSurf::Cylinder(c) => elslib::value_cylinder(u, v, c),
            FastSurf::Sphere(s) => elslib::value_sphere(u, v, s),
            FastSurf::Cone(c) => elslib::value_cone(u, v, c),
            FastSurf::Torus(t) => elslib::value_torus(u, v, t),
            FastSurf::Other => return None,
        })
    }
}

struct SpanCache<const D: usize> {
    cache: CurveCache<D>,
    lo_safe: f64,
    hi_safe: f64,
    span_start: f64,
    span_length: f64,
}

impl<const D: usize> SpanCache<D> {
    #[inline(always)]
    fn eval(&self, x: f64) -> Option<[f64; D]> {
        if x >= self.lo_safe && x <= self.hi_safe {
            let local = (x - self.span_start) / self.span_length;
            Some(self.cache.d0_local(local))
        } else {
            None
        }
    }
}

fn build_span_cache3(c1: &CurveAdaptor, first: f64, last: f64) -> Option<SpanCache<3>> {
    let CurveAdaptor::Geom(gac) = c1 else {
        return None;
    };
    if gac.get_type() != CurveType::BSplineCurve {
        return None;
    }
    let bs = gac.bspline().ok()?;
    if bs.is_periodic() {
        return None;
    }
    let fk = bs.knot_sequence();
    let mut cache = CurveCache::<3>::new(bs.degree(), false, fk, bs.is_rational());
    let mid = 0.5 * (first + last);
    cache.build_cache(mid, fk, bs.poles(), bs.weights_opt()).ok()?;
    let p = cache.params;
    if p.span_length <= 0.0 {
        return None;
    }
    let span_end = p.span_start + p.span_length;
    let eps = occt_bspl::epsilon(p.last_parameter.abs().min(span_end.abs()));
    let bnd_eps = 2.0 * precision::p_confusion();
    let lo_safe = (if p.span_index == p.span_index_min { f64::NEG_INFINITY } else { p.span_start })
        .max(gac.first_parameter() + bnd_eps);
    let hi_safe = (if p.span_index == p.span_index_max { f64::INFINITY } else { span_end - 2.0 * eps })
        .min(gac.last_parameter() - bnd_eps);
    Some(SpanCache { cache, lo_safe, hi_safe, span_start: p.span_start, span_length: p.span_length })
}

fn build_span_cache2(cos: &CurveOnSurface, first: f64, last: f64) -> Option<SpanCache<2>> {
    if cos.get_type() != CurveType::OtherCurve {
        return None;
    }
    let Some(Curve2dAdaptor::Geom(gac2d)) = cos.get_curve() else {
        return None;
    };
    if gac2d.get_type() != CurveType::BSplineCurve {
        return None;
    }
    let bs = gac2d.bspline()?;
    if bs.is_periodic() {
        return None;
    }
    let fk = bs.knot_sequence();
    let mut cache = CurveCache::<2>::new(bs.degree(), false, fk, bs.is_rational());
    let mid = 0.5 * (first + last);
    cache.build_cache(mid, fk, bs.poles_xy(), bs.weights_opt()).ok()?;
    let p = cache.params;
    if p.span_length <= 0.0 {
        return None;
    }
    let span_end = p.span_start + p.span_length;
    let eps = occt_bspl::epsilon(p.last_parameter.abs().min(span_end.abs()));
    let bnd_eps = 2.0 * precision::p_confusion();
    let lo_safe = (if p.span_index == p.span_index_min { f64::NEG_INFINITY } else { p.span_start })
        .max(gac2d.first_parameter() + bnd_eps);
    let hi_safe = (if p.span_index == p.span_index_max { f64::INFINITY } else { span_end - 2.0 * eps })
        .min(gac2d.last_parameter() - bnd_eps);
    Some(SpanCache { cache, lo_safe, hi_safe, span_start: p.span_start, span_length: p.span_length })
}

#[allow(clippy::large_enum_variant)]
enum FastCurve3 {
    Line(Lin),
    Circle(Circ),
    Ellipse(Elips),
    BSplineSpan(SpanCache<3>),
    Other,
}

#[allow(clippy::large_enum_variant)]
enum FastCurve2 {
    Line(Lin2d),
    Circle(Circ2d),
    Ellipse(Elips2d),
    BSplineSpan(SpanCache<2>),
    Other,
}

fn build_fast_curve3(c1: &CurveAdaptor, first: f64, last: f64) -> FastCurve3 {
    let CurveAdaptor::Geom(gac) = c1 else {
        return FastCurve3::Other;
    };
    match gac.get_type() {
        CurveType::Line => gac.line().map(FastCurve3::Line).unwrap_or(FastCurve3::Other),
        CurveType::Circle => gac.circle().map(FastCurve3::Circle).unwrap_or(FastCurve3::Other),
        CurveType::Ellipse => gac.ellipse().map(FastCurve3::Ellipse).unwrap_or(FastCurve3::Other),
        CurveType::BSplineCurve => build_span_cache3(c1, first, last)
            .map(FastCurve3::BSplineSpan)
            .unwrap_or(FastCurve3::Other),
        _ => FastCurve3::Other,
    }
}

fn build_fast_curve2(cos: &CurveOnSurface, first: f64, last: f64) -> FastCurve2 {
    if cos.get_type() != CurveType::OtherCurve {
        return FastCurve2::Other;
    }
    let Some(Curve2dAdaptor::Geom(gac2d)) = cos.get_curve() else {
        return FastCurve2::Other;
    };
    match gac2d.get_type() {
        CurveType::Line => gac2d.line().map(FastCurve2::Line).unwrap_or(FastCurve2::Other),
        CurveType::Circle => gac2d.circle().map(FastCurve2::Circle).unwrap_or(FastCurve2::Other),
        CurveType::Ellipse => gac2d.ellipse().map(FastCurve2::Ellipse).unwrap_or(FastCurve2::Other),
        CurveType::BSplineCurve => build_span_cache2(cos, first, last)
            .map(FastCurve2::BSplineSpan)
            .unwrap_or(FastCurve2::Other),
        _ => FastCurve2::Other,
    }
}

struct TargetFunc<'a> {
    c1: &'a CurveAdaptor,
    c2: &'a CurveOnSurface,
    first: f64,
    last: f64,
    fast_surf: FastSurf,
    fast3: FastCurve3,
    fast2: FastCurve2,
}

impl<'a> TargetFunc<'a> {
    fn new(c1: &'a CurveAdaptor, c2: &'a CurveOnSurface, first: f64, last: f64, fast_surf: FastSurf) -> Self {
        let fast3 = build_fast_curve3(c1, first, last);
        let fast2 = build_fast_curve2(c2, first, last);
        TargetFunc { c1, c2, first, last, fast_surf, fast3, fast2 }
    }

    #[inline(always)]
    fn check_param(&self, x: f64) -> bool {
        self.first <= x && x <= self.last
    }

    #[inline]
    fn eval_value(&self, x: f64) -> Option<f64> {
        if !self.check_param(x) {
            return None;
        }
        let p1 = match &self.fast3 {
            FastCurve3::Line(l) => elclib::value_lin(x, l),
            FastCurve3::Circle(c) => elclib::value_circ(x, c),
            FastCurve3::Ellipse(e) => elclib::value_elips(x, e),
            FastCurve3::BSplineSpan(sc3) => match sc3.eval(x) {
                Some([px, py, pz]) => Pnt::new(px, py, pz),
                None => self.c1.value(x).ok()?,
            },
            FastCurve3::Other => self.c1.value(x).ok()?,
        };
        let p2 = match &self.fast2 {
            FastCurve2::Line(l) => {
                let uv = elclib::value_lin2d(x, l);
                match self.fast_surf.value(uv.x(), uv.y()) {
                    Some(p) => p,
                    None => self.c2.get_surface()?.d0(uv.x(), uv.y()).ok()?,
                }
            }
            FastCurve2::Circle(c) => {
                let uv = elclib::value_circ2d(x, c);
                match self.fast_surf.value(uv.x(), uv.y()) {
                    Some(p) => p,
                    None => self.c2.get_surface()?.d0(uv.x(), uv.y()).ok()?,
                }
            }
            FastCurve2::Ellipse(e) => {
                let uv = elclib::value_elips2d(x, e);
                match self.fast_surf.value(uv.x(), uv.y()) {
                    Some(p) => p,
                    None => self.c2.get_surface()?.d0(uv.x(), uv.y()).ok()?,
                }
            }
            FastCurve2::BSplineSpan(sc2) => match sc2.eval(x) {
                Some([u, v]) => match self.fast_surf.value(u, v) {
                    Some(p) => p,
                    None => self.c2.get_surface()?.d0(u, v).ok()?,
                },
                None => self.c2.value(x).ok()?,
            },
            FastCurve2::Other => self.c2.value(x).ok()?,
        };
        Some(-p1.square_distance(&p2))
    }

    fn eval_derive(&self, x: f64, want_d2: bool) -> Option<(f64, f64, Option<f64>)> {
        if !self.check_param(x) {
            return None;
        }
        if !want_d2 {
            let r1 = self.c1.d1(x).ok()?;
            let r2 = self.c2.d1(x).ok()?;
            let v1 = Vec3::from_points(&r1.p, &r2.p);
            let v2 = r2.d1 - r1.d1;
            let f = -r1.p.square_distance(&r2.p);
            Some((f, -2.0 * v1.dot(&v2), None))
        } else {
            let r1 = self.c1.d2(x).ok()?;
            let r2 = self.c2.d2(x).ok()?;
            let v1 = Vec3::from_points(&r1.p, &r2.p);
            let v2 = r2.d1 - r1.d1;
            let v3 = r2.d2 - r1.d2;
            let f = -r1.p.square_distance(&r2.p);
            let d1 = -2.0 * v1.dot(&v2);
            let d2 = -2.0 * (v2.square_magnitude() + v1.dot(&v3));
            Some((f, d1, Some(d2)))
        }
    }

    fn elementary_maximum(&self) -> Option<(f64, f64)> {
        let t1 = self.c1.get_type();
        let t2 = self.c2.get_type();
        if t1 == CurveType::Line && t2 == CurveType::Line {
            let fv = self.eval_value(self.first)?;
            let lv = self.eval_value(self.last)?;
            return Some(if fv <= lv { (fv, self.first) } else { (lv, self.last) });
        }
        let trig1 = t1 == CurveType::Circle || t1 == CurveType::Ellipse;
        let trig2 = t2 == CurveType::Circle || t2 == CurveType::Ellipse;
        if !trig1 || !trig2 {
            return None;
        }

        let (o1, c1, s1) = if t1 == CurveType::Circle {
            let circ = self.c1.circle().ok()?;
            (
                circ.location().xyz(),
                circ.x_axis().direction().xyz() * circ.radius(),
                circ.y_axis().direction().xyz() * circ.radius(),
            )
        } else {
            let el = self.c1.ellipse().ok()?;
            (
                el.location().xyz(),
                el.x_axis().direction().xyz() * el.major_radius(),
                el.y_axis().direction().xyz() * el.minor_radius(),
            )
        };
        let (o2, c2, s2) = if t2 == CurveType::Circle {
            let circ = self.c2.circle().ok()?;
            (
                circ.location().xyz(),
                circ.x_axis().direction().xyz() * circ.radius(),
                circ.y_axis().direction().xyz() * circ.radius(),
            )
        } else {
            let el = self.c2.ellipse().ok()?;
            (
                el.location().xyz(),
                el.x_axis().direction().xyz() * el.major_radius(),
                el.y_axis().direction().xyz() * el.minor_radius(),
            )
        };

        let offset: XYZ = o1 - o2;
        let cos_coeff: XYZ = c1 - c2;
        let sin_coeff: XYZ = s1 - s2;

        let a_cos_cos = 2.0 * cos_coeff.dot(sin_coeff);
        let a_cos_sin = 0.5 * (sin_coeff.square_modulus() - cos_coeff.square_modulus());
        let a_cos = offset.dot(sin_coeff);
        let a_sin = -offset.dot(cos_coeff);
        let a_const = -cos_coeff.dot(sin_coeff);

        if a_cos_cos == 0.0 && a_cos_sin == 0.0 && a_cos == 0.0 && a_sin == 0.0 && a_const == 0.0 {
            return Some((self.eval_value(self.first)?, self.first));
        }

        let period = 2.0 * PI;
        let first = elclib::in_period(self.first, 0.0, period);
        let shift = first - self.first;
        let last = first + cmin(self.last - self.first, period);
        let scale = cmax(
            cmax(cmax(a_cos_cos.abs(), a_cos_sin.abs()), cmax(a_cos.abs(), a_sin.abs())),
            a_const.abs(),
        );
        let roots = TrigonometricFunctionRoots::new(
            a_cos_cos / scale,
            a_cos_sin / scale,
            a_cos / scale,
            a_sin / scale,
            a_const / scale,
            first,
            last,
        );
        if !roots.is_done() || roots.infinite_roots() || (self.last - self.first >= period && roots.nb_solutions().unwrap_or(0) == 0) {
            return None;
        }

        let mut best_val = f64::MAX;
        let mut best_par = self.first;
        let mut update = |par: f64| -> bool {
            if let Some(v) = self.eval_value(par) {
                if v < best_val {
                    best_val = v;
                    best_par = par;
                }
                true
            } else {
                false
            }
        };
        if !update(self.first) || !update(self.last) {
            return None;
        }
        for idx in 1..=roots.nb_solutions().unwrap_or(0) {
            let rv = roots.value(idx).ok()?;
            if !update(rv - shift) {
                return None;
            }
        }
        Some((best_val, best_par))
    }
}

impl MultipleVarFunction for TargetFunc<'_> {
    fn nb_variables(&self) -> i32 {
        1
    }
    fn value(&mut self, x: &Vector, f: &mut f64) -> bool {
        match self.eval_value(x[1]) {
            Some(v) => {
                *f = v;
                true
            }
            None => false,
        }
    }
}

impl MultipleVarFunctionWithGradient for TargetFunc<'_> {
    fn gradient(&mut self, x: &Vector, g: &mut Vector) -> bool {
        match self.eval_derive(x[1], false) {
            Some((_, d1, _)) => {
                g[1] = d1;
                true
            }
            None => false,
        }
    }
    fn values(&mut self, x: &Vector, f: &mut f64, g: &mut Vector) -> bool {
        match self.eval_derive(x[1], false) {
            Some((val, d1, _)) => {
                *f = val;
                g[1] = d1;
                true
            }
            None => false,
        }
    }
}

impl MultipleVarFunctionWithHessian for TargetFunc<'_> {
    fn values_hessian(&mut self, x: &Vector, f: &mut f64, g: &mut Vector, h: &mut Matrix) -> bool {
        match self.eval_derive(x[1], true) {
            Some((val, d1, Some(d2))) => {
                *f = val;
                g[1] = d1;
                h[(1, 1)] = d2;
                true
            }
            _ => false,
        }
    }
}

// ------------------------------------------------------------------------------------------ helpers

fn fill_sub_intervals(
    c3d: &CurveAdaptor,
    c2d: &Curve2dAdaptor,
    first: f64,
    last: f64,
) -> (Vec<f64>, i32) {
    let max_knots = 101usize;
    let mut nb_particles = 3i32;

    let mut deg3d = None;
    let knots3d: Vec<f64> = if c3d.get_type() == CurveType::BSplineCurve {
        match c3d.bspline() {
            Ok(bs) => {
                deg3d = Some(bs.degree());
                if (bs.nb_knots() as usize) <= max_knots {
                    bs.knots().to_vec()
                } else {
                    let count = (bs.last_u_knot_index() - bs.first_u_knot_index() + 1) as usize;
                    if count <= max_knots {
                        bs.knots().to_vec()
                    } else {
                        let mut v = vec![0.0; max_knots];
                        v[0] = first;
                        v[max_knots - 1] = last;
                        let dt = (last - first) / (max_knots - 1) as f64;
                        let mut t = first + dt;
                        for item in v.iter_mut().take(max_knots - 1).skip(1) {
                            *item = t;
                            t += dt;
                        }
                        v
                    }
                }
            }
            Err(_) => return (Vec::new(), nb_particles),
        }
    } else {
        vec![first, last]
    };

    let mut deg2d = None;
    let knots2d: Vec<f64> = if c2d.get_type() == CurveType::BSplineCurve {
        match c2d.bspline() {
            Ok(bs) => {
                deg2d = Some(bs.degree());
                if (bs.nb_knots() as usize) <= max_knots {
                    bs.knots().to_vec()
                } else {
                    let count = (bs.last_u_knot_index() - bs.first_u_knot_index() + 1) as usize;
                    if count <= max_knots {
                        bs.knots().to_vec()
                    } else {
                        let mut v = vec![0.0; max_knots];
                        v[0] = first;
                        v[max_knots - 1] = last;
                        let dt = (last - first) / (max_knots - 1) as f64;
                        let mut t = first + dt;
                        for item in v.iter_mut().take(max_knots - 1).skip(1) {
                            *item = t;
                            t += dt;
                        }
                        v
                    }
                }
            }
            Err(_) => return (Vec::new(), nb_particles),
        }
    } else {
        vec![first, last]
    };

    let mut intervals = vec![first];
    let mut i3 = 0usize;
    let mut i2 = 0usize;
    while i3 < knots3d.len() && i2 < knots2d.len() {
        let v3 = knots3d[i3];
        let v2 = knots2d[i2];
        let delta = v3 - v2;
        if delta < precision::p_confusion() {
            if v3 > first && v3 < last {
                intervals.push(v3);
            }
            i3 += 1;
            if -delta < precision::p_confusion() {
                i2 += 1;
            }
        } else {
            if v2 > first && v2 < last {
                intervals.push(v2);
            }
            i2 += 1;
        }
    }
    intervals.push(last);

    if let Some(d) = deg3d {
        nb_particles = nb_particles.max(d);
    }
    if let Some(d) = deg2d {
        nb_particles = nb_particles.max(d);
    }

    (intervals, nb_particles)
}

fn pso_perform(
    func: &mut TargetFunc<'_>,
    par_inf: f64,
    par_sup: f64,
    epsilon: f64,
    nb_particles: usize,
    particles: &mut Vec<Particle>,
) -> Option<(f64, f64)> {
    let delta_param = par_sup - par_inf;
    if delta_param < precision::p_confusion() {
        return None;
    }
    let step_par = epsilon * delta_param;
    particles.clear();
    particles.resize(nb_particles, Particle::new());
    let nb_ctrl = 3 * nb_particles;
    let step = delta_param / (nb_ctrl - 1) as f64;
    let mut prm = par_inf;
    for count in 1..=nb_ctrl {
        if let Some(val) = func.eval_value(prm) {
            let wi = worst_particle(particles);
            if val <= particles[wi].best_distance {
                particles[wi].position[0] = prm;
                particles[wi].best_position[0] = prm;
                particles[wi].distance = val;
                particles[wi].best_distance = val;
            }
        }
        prm = if count + 1 == nb_ctrl { par_sup } else { prm + step };
    }
    Some(pso_with_particles(func, particles, par_inf, par_sup, step_par, 100))
}

fn min_computing(
    func: &mut TargetFunc<'_>,
    epsilon: f64,
    nb_particles: usize,
    particles: &mut Vec<Particle>,
    out_par: &mut Vector,
) -> Option<(f64, f64)> {
    let par_inf = func.first;
    let par_sup = func.last;

    if let Some((bv, bp)) = func.elementary_maximum() {
        return Some((bv, bp));
    }

    let (mut best_value, mut best_param) = pso_perform(func, par_inf, par_sup, epsilon, nb_particles, particles)?;
    out_par[1] = best_param;

    let mut min_sol = NewtonMinimum::new(func, 1.0e-7, 40, 1.0e-6, true);
    min_sol.perform(func, out_par);
    if min_sol.is_done() && min_sol.status() == Status::Ok {
        if let (Ok(loc), Ok(minv)) = (min_sol.location(), min_sol.minimum()) {
            best_param = loc[1];
            best_value = minv;
        }
    } else {
        let step = epsilon * (par_sup - par_inf);
        let lo = best_param - 0.5 * step;
        let hi = best_param + 0.5 * step;
        if let Some((val, p)) = pso_perform(func, lo, hi, epsilon, nb_particles, particles) {
            if val < best_value {
                best_value = val;
                best_param = p;
            }
        }
    }
    Some((best_value, best_param))
}

// ------------------------------------------------------------------------------------------ public struct

/// GeomLib_CheckCurveOnSurface.
#[derive(Clone, Debug)]
pub struct CheckCurveOnSurface {
    curve: Option<CurveAdaptor>,
    error_status: i32,
    max_distance: f64,
    max_parameter: f64,
    tol_range: f64,
}

impl Default for CheckCurveOnSurface {
    fn default() -> Self {
        CheckCurveOnSurface {
            curve: None,
            error_status: 0,
            max_distance: f64::MAX,
            max_parameter: 0.0,
            tol_range: precision::p_confusion(),
        }
    }
}

impl CheckCurveOnSurface {
    pub fn new(curve: &CurveAdaptor, tol_range: f64) -> Self {
        CheckCurveOnSurface {
            curve: Some(curve.clone()),
            error_status: 0,
            max_distance: f64::MAX,
            max_parameter: 0.0,
            tol_range,
        }
    }

    pub fn init(&mut self, curve: &CurveAdaptor, tol_range: f64) {
        self.curve = Some(curve.clone());
        self.error_status = 0;
        self.max_distance = f64::MAX;
        self.max_parameter = 0.0;
        self.tol_range = tol_range;
    }

    pub fn perform(&mut self, cos: &CurveOnSurface) {
        let Some(ref curve) = self.curve else {
            self.error_status = 1;
            return;
        };
        let (cos_f, cos_l) = (cos.first_parameter(), cos.last_parameter());
        let (c_f, c_l) = (curve.first_parameter(), curve.last_parameter());
        if (c_f - cos_f > self.tol_range) || (c_l - cos_l < -self.tol_range) {
            self.error_status = 2;
            return;
        }
        let epsilon_range = 1.0e-3;
        let Some(c2d) = cos.get_curve() else {
            self.error_status = 3;
            return;
        };
        let (intervals, nb_particles) = fill_sub_intervals(curve, c2d, c_f, c_l);
        if intervals.len() < 2 {
            self.error_status = 3;
            return;
        }
        let mut best_dist = f64::MAX;
        let mut best_par = intervals[0];
        let mut particles = Vec::with_capacity(nb_particles as usize);
        let mut out_par = Vector::new(1, 1);
        let fast_surf = FastSurf::from_cos(cos);
        for i in 0..(intervals.len() - 1) {
            let mut func = TargetFunc::new(curve, cos, intervals[i], intervals[i + 1], fast_surf);
            let (d, p) = match min_computing(&mut func, epsilon_range, nb_particles as usize, &mut particles, &mut out_par) {
                Some(r) => r,
                None => (f64::MAX, func.first),
            };
            if i == 0 || d < best_dist {
                best_dist = d;
                best_par = p;
            }
        }
        self.max_distance = best_dist.abs().sqrt();
        self.max_parameter = best_par;
    }

    pub fn error_status(&self) -> i32 {
        self.error_status
    }
    pub fn is_done(&self) -> bool {
        self.error_status == 0
    }
    pub fn max_distance(&self) -> f64 {
        self.max_distance
    }
    pub fn max_parameter(&self) -> f64 {
        self.max_parameter
    }
}
