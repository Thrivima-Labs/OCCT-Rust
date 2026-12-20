//! Geom_OffsetSurfaceUtils.pxx: offset surface point and derivatives from the basis surface derivatives, with the
//! singular-point handling (higher-order normals by CSLib, derivative replacement, shifting the point towards the
//! middle of the domain). The osculating-surface branch (B-spline/Bezier bases with a degenerate boundary) is not
//! ported: it behaves as if no osculating surface were found.

use occt_gp::{precision, Pnt, Vec3};

use super::cslib::{dnnormal, dnnuv, normal_d1, normal_singular, NormalStatus, VecArray2};
use std::sync::Arc;

use crate::{GeomSurface, Result, SurfD1, SurfD2, SurfD3, Surface};

/// What Geom_OffsetSurfaceUtils's templates ask of their basis (`BasisSurfType`): the Geom surface itself
/// (Geom_OffsetSurface) or a GeomAdaptor_Surface of it (the adaptor's offset path), whose Bounds are the adaptor's
/// bounds and whose evaluation goes through its own caches.
pub(crate) trait OffsetBasis {
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1>;
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2>;
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3>;
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3>;
    fn bounds(&self) -> (f64, f64, f64, f64);
    fn is_u_periodic(&self) -> bool;
    fn is_v_periodic(&self) -> bool;
}

impl OffsetBasis for Arc<Surface> {
    #[inline]
    fn d1(&self, u: f64, v: f64) -> Result<SurfD1> {
        GeomSurface::d1(&**self, u, v)
    }
    #[inline]
    fn d2(&self, u: f64, v: f64) -> Result<SurfD2> {
        GeomSurface::d2(&**self, u, v)
    }
    #[inline]
    fn d3(&self, u: f64, v: f64) -> Result<SurfD3> {
        GeomSurface::d3(&**self, u, v)
    }
    #[inline]
    fn dn(&self, u: f64, v: f64, nu: i32, nv: i32) -> Result<Vec3> {
        GeomSurface::dn(&**self, u, v, nu, nv)
    }
    #[inline]
    fn bounds(&self) -> (f64, f64, f64, f64) {
        GeomSurface::bounds(&**self)
    }
    #[inline]
    fn is_u_periodic(&self) -> bool {
        GeomSurface::is_u_periodic(&**self)
    }
    #[inline]
    fn is_v_periodic(&self) -> bool {
        GeomSurface::is_v_periodic(&**self)
    }
}

const D1_MAGNITUDE_TOL: f64 = 1.0e-9;

fn is_infinite_coord(v: &Vec3) -> bool {
    precision::is_infinite(v.x()) || precision::is_infinite(v.y()) || precision::is_infinite(v.z())
}

/// ComputeNormal: the unit normal from D1U ^ D1V, each first scaled to length 1 when longer.
fn compute_normal(d1u: &Vec3, d1v: &Vec3) -> Option<Vec3> {
    let mut u = *d1u;
    let mut v = *d1v;
    let nu2 = u.square_magnitude();
    let nv2 = v.square_magnitude();
    if nu2 > 1.0 {
        u.divide(nu2.sqrt());
    }
    if nv2 > 1.0 {
        v.divide(nv2.sqrt());
    }
    let mut n = u.crossed(&v);
    if n.square_magnitude() <= D1_MAGNITUDE_TOL * D1_MAGNITUDE_TOL {
        return None;
    }
    let d = n.magnitude();
    n.divide(d);
    Some(n)
}

fn dnormal_u(d1u: &Vec3, d1v: &Vec3, d2u: &Vec3, d2uv: &Vec3, n: &Vec3) -> Vec3 {
    let scale = d1u.crossed(d1v).dot(n);
    let mut r = Vec3::new(
        d2u.y() * d1v.z() + d1u.y() * d2uv.z() - d2u.z() * d1v.y() - d1u.z() * d2uv.y(),
        -(d2u.x() * d1v.z() + d1u.x() * d2uv.z() - d2u.z() * d1v.x() - d1u.z() * d2uv.x()),
        d2u.x() * d1v.y() + d1u.x() * d2uv.y() - d2u.y() * d1v.x() - d1u.y() * d2uv.x(),
    );
    let su = r.dot(n);
    r.subtract(&(su * *n));
    r.divide(scale);
    r
}

fn dnormal_v(d1u: &Vec3, d1v: &Vec3, d2v: &Vec3, d2uv: &Vec3, n: &Vec3) -> Vec3 {
    let scale = d1u.crossed(d1v).dot(n);
    let mut r = Vec3::new(
        d2uv.y() * d1v.z() + d2v.z() * d1u.y() - d2uv.z() * d1v.y() - d2v.y() * d1u.z(),
        -(d2uv.x() * d1v.z() + d2v.z() * d1u.x() - d2uv.z() * d1v.x() - d2v.x() * d1u.z()),
        d2uv.x() * d1v.y() + d2v.y() * d1u.x() - d2uv.y() * d1v.x() - d2v.x() * d1u.y(),
    );
    let sv = r.dot(n);
    r.subtract(&(sv * *n));
    r.divide(scale);
    r
}

/// ComputeDerivatives without an osculating surface: fills the basis derivatives of orders above `min_order`
/// (entries below come from the caller) and the derivatives of D1U ^ D1V. As in OCCT, when nu > nv the entries
/// (a, b) with a > max_order + nv + 1 are never evaluated and stay null.
#[allow(clippy::too_many_arguments)]
fn compute_derivatives<B: OffsetBasis + ?Sized>(
    max_order: usize,
    min_order: usize,
    u: f64,
    v: f64,
    basis: &B,
    nu: usize,
    nv: usize,
    der_nuv: &mut VecArray2,
    der_surf: &mut VecArray2,
) -> Result<()> {
    for i in 0..=max_order + nu + 1 {
        for j in i..=max_order + nv + 1 {
            if i + j > min_order {
                der_surf.set(i, j, basis.dn(u, v, i as i32, j as i32)?);
                if i != j && j <= der_surf.upper_row() && i <= der_surf.upper_col() {
                    der_surf.set(j, i, basis.dn(u, v, j as i32, i as i32)?);
                }
            }
        }
    }
    for i in 0..=max_order + nu {
        for j in 0..=max_order + nv {
            der_nuv.set(i, j, dnnuv(i, j, der_surf));
        }
    }
    Ok(())
}

/// ReplaceDerivative: replaces a null D1U (or D1V) by the one at a nearby parameter.
#[allow(clippy::too_many_arguments)]
fn replace_derivative<B: OffsetBasis + ?Sized>(
    u: f64,
    v: f64,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    du: &mut Vec3,
    dv: &mut Vec3,
    square_tol: f64,
    basis: &B,
) -> Result<bool> {
    let replace_du = du.square_magnitude() < square_tol;
    let replace_dv = dv.square_magnitude() < square_tol;
    let mut replaced = false;
    if replace_du != replace_dv {
        let mut step;
        if replace_dv {
            step = precision::confusion() * du.magnitude();
            if step > umax - umin {
                step = (umax - umin) / 100.;
            }
        } else {
            step = precision::confusion() * dv.magnitude();
            if step > vmax - vmin {
                step = (vmax - vmin) / 100.;
            }
        }
        let mut sign = -1.0;
        while sign <= 1.0 && !replaced {
            let mut au = u;
            let mut av = v;
            let mut skip = false;
            if replace_dv {
                au = u + sign * step;
                if au < umin || au > umax {
                    skip = true;
                }
            } else {
                av = v + sign * step;
                if av < vmin || av > vmax {
                    skip = true;
                }
            }
            if !skip {
                let d1 = basis.d1(au, av)?;
                if replace_du && d1.d1u.square_magnitude() > square_tol {
                    *du = d1.d1u;
                    replaced = true;
                }
                if replace_dv && d1.d1v.square_magnitude() > square_tol {
                    *dv = d1.d1v;
                    replaced = true;
                }
            }
            sign += 2.0;
        }
    }
    Ok(replaced)
}

/// ShiftPoint: moves (u, v) away from (u_start, v_start) towards the middle of the domain, doubling the step.
#[allow(clippy::too_many_arguments)]
fn shift_point(
    u_start: f64,
    v_start: f64,
    u: &mut f64,
    v: &mut f64,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    u_per: bool,
    v_per: bool,
    d1u: &Vec3,
    d1v: &Vec3,
) -> bool {
    let tol2 = D1_MAGNITUDE_TOL * D1_MAGNITUDE_TOL;
    let u_sing = d1u.square_magnitude() < tol2;
    let v_sing = d1v.square_magnitude() < tol2;
    let dir_u = if u_per || (u_sing && !v_sing) { 0. } else { 0.5 * (umin + umax) - u_start };
    let dir_v = if v_per || (v_sing && !u_sing) { 0. } else { 0.5 * (vmin + vmax) - v_start };
    let dist = (dir_u * dir_u + dir_v * dir_v).sqrt();
    let du = *u - u_start;
    let dv = *v - v_start;
    let mut step = (2. * (du * du + dv * dv).sqrt()).max(precision::p_confusion());
    if step >= dist {
        return false;
    }
    step /= dist;
    *u += dir_u * step;
    *v += dir_v * step;
    true
}

/// Error for the singular-point branch where OCCT would consult the osculating surface (not ported).
fn osculating_unported() -> crate::Error {
    crate::Error::NotImplemented("Geom_OsculatingSurface (singular point of a B-spline/Bezier basis with a degenerate boundary)")
}

/// What a failed evaluation reports: Ok(None) is OCCT's `false` (the caller raises Geom_Undefined*).
pub(crate) type Eval<T> = Result<Option<T>>;

/// EvaluateD0.
pub(crate) fn evaluate_d0<B: OffsetBasis + ?Sized>(mut u: f64, mut v: f64, basis: &B, offset: f64, osc: bool) -> Eval<Pnt> {
    let b = basis.d1(u, v)?;
    let mut value = b.p;
    let (mut d1u, mut d1v) = (b.d1u, b.d1v);
    let (us, vs) = (u, v);
    let (umin, umax, vmin, vmax) = basis.bounds();
    let (u_per, v_per) = (basis.is_u_periodic(), basis.is_v_periodic());
    let mut first = true;
    loop {
        if !first {
            let r = basis.d1(u, v)?;
            value = r.p;
            d1u = r.d1u;
            d1v = r.d1v;
        }
        first = false;
        if is_infinite_coord(&d1u) || is_infinite_coord(&d1v) {
            return Ok(None);
        }
        if let Some(n) = compute_normal(&d1u, &d1v) {
            value.0 += (offset * 1.0) * n.xyz();
            return Ok(Some(value));
        }
        if osc {
            return Err(osculating_unported());
        }
        const MAX_ORDER: usize = 3;
        let mut der_nuv = VecArray2::new(MAX_ORDER, MAX_ORDER);
        let mut der_surf = VecArray2::new(MAX_ORDER + 1, MAX_ORDER + 1);
        der_surf.set(1, 0, d1u);
        der_surf.set(0, 1, d1v);
        compute_derivatives(MAX_ORDER, 1, u, v, basis, 0, 0, &mut der_nuv, &mut der_surf)?;
        let (mut status, mut normal, _, _) =
            normal_singular(MAX_ORDER as i32, &der_nuv, D1_MAGNITUDE_TOL, u, v, umin, umax, vmin, vmax);
        if status == NormalStatus::InfinityOfSolutions {
            let (mut ndu, mut ndv) = (d1u, d1v);
            if replace_derivative(u, v, umin, umax, vmin, vmax, &mut ndu, &mut ndv, D1_MAGNITUDE_TOL * D1_MAGNITUDE_TOL, basis)? {
                (status, normal) = normal_d1(&ndu, &ndv, D1_MAGNITUDE_TOL);
            }
        }
        if status == NormalStatus::Defined {
            value.0 += (offset * 1.0) * normal.unwrap().xyz();
            return Ok(Some(value));
        }
        if !shift_point(us, vs, &mut u, &mut v, umin, umax, vmin, vmax, u_per, v_per, &d1u, &d1v) {
            return Ok(None);
        }
    }
}

/// EvaluateD1.
pub(crate) fn evaluate_d1<B: OffsetBasis + ?Sized>(mut u: f64, mut v: f64, basis: &B, offset: f64, osc: bool) -> Eval<SurfD1> {
    let b = basis.d2(u, v)?;
    let mut value = b.p;
    let (mut d1u, mut d1v) = (b.d1u, b.d1v);
    let (mut d2u, mut d2v, mut d2uv) = (b.d2u, b.d2v, b.d2uv);
    let (us, vs) = (u, v);
    let (umin, umax, vmin, vmax) = basis.bounds();
    let (u_per, v_per) = (basis.is_u_periodic(), basis.is_v_periodic());
    let mut first = true;
    loop {
        if !first {
            let r = basis.d2(u, v)?;
            value = r.p;
            d1u = r.d1u;
            d1v = r.d1v;
            d2u = r.d2u;
            d2v = r.d2v;
            d2uv = r.d2uv;
        }
        first = false;
        if is_infinite_coord(&d1u) || is_infinite_coord(&d1v) {
            return Ok(None);
        }
        let mut au = d1u;
        let mut av = d1v;
        let nu2 = au.square_magnitude();
        let nv2 = av.square_magnitude();
        if nu2 > 1.0 {
            au.divide(nu2.sqrt());
        }
        if nv2 > 1.0 {
            av.divide(nv2.sqrt());
        }
        const MAX_ORDER: usize = 3;
        let mut norm = au.crossed(&av);
        let sign = 1.0;
        if norm.square_magnitude() > D1_MAGNITUDE_TOL * D1_MAGNITUDE_TOL {
            let d = norm.magnitude();
            norm.divide(d);
            value.0 += (offset * sign) * norm.xyz();
            let n0 = norm;
            let n1u = dnormal_u(&d1u, &d1v, &d2u, &d2uv, &n0);
            let n1v = dnormal_v(&d1u, &d1v, &d2v, &d2uv, &n0);
            d1u += (offset * sign) * n1u;
            d1v += (offset * sign) * n1v;
            return Ok(Some(SurfD1 { p: value, d1u, d1v }));
        }
        if osc {
            return Err(osculating_unported());
        }
        let mut der_nuv = VecArray2::new(MAX_ORDER + 1, MAX_ORDER + 1);
        let mut der_surf = VecArray2::new(MAX_ORDER + 2, MAX_ORDER + 2);
        der_surf.set(1, 0, d1u);
        der_surf.set(0, 1, d1v);
        der_surf.set(1, 1, d2uv);
        der_surf.set(2, 0, d2u);
        der_surf.set(0, 2, d2v);
        compute_derivatives(MAX_ORDER, 2, u, v, basis, 1, 1, &mut der_nuv, &mut der_surf)?;
        let (mut status, mut normal, mut ou, mut ov) =
            normal_singular(MAX_ORDER as i32, &der_nuv, D1_MAGNITUDE_TOL, u, v, umin, umax, vmin, vmax);
        if status == NormalStatus::InfinityOfSolutions {
            let (mut ndu, mut ndv) = (d1u, d1v);
            if replace_derivative(u, v, umin, umax, vmin, vmax, &mut ndu, &mut ndv, D1_MAGNITUDE_TOL * D1_MAGNITUDE_TOL, basis)? {
                der_surf.set(1, 0, ndu);
                der_surf.set(0, 1, ndv);
                compute_derivatives(MAX_ORDER, 2, u, v, basis, 1, 1, &mut der_nuv, &mut der_surf)?;
                (status, normal, ou, ov) =
                    normal_singular(MAX_ORDER as i32, &der_nuv, D1_MAGNITUDE_TOL, u, v, umin, umax, vmin, vmax);
            }
        }
        if status == NormalStatus::Defined {
            value.0 += (offset * sign) * normal.unwrap().xyz();
            let (ou, ov) = (ou as usize, ov as usize);
            let mut r1u = dnnormal(1, 0, &der_nuv, ou, ov);
            let mut r1v = dnnormal(0, 1, &der_nuv, ou, ov);
            r1u.multiply(offset * sign);
            r1u += der_surf.get(1, 0);
            r1v.multiply(offset * sign);
            r1v += der_surf.get(0, 1);
            return Ok(Some(SurfD1 { p: value, d1u: r1u, d1v: r1v }));
        }
        if !shift_point(us, vs, &mut u, &mut v, umin, umax, vmin, vmax, u_per, v_per, &d1u, &d1v) {
            return Ok(None);
        }
    }
}

/// The singular-or-not part shared by EvaluateD2/EvaluateD3: CSLib normal status from D1, then the derivative
/// tables with MaxOrder 0 (regular) or 3 (singular).
struct Tables {
    der_nuv: VecArray2,
    der_surf: VecArray2,
    status: NormalStatus,
    normal: Option<occt_gp::Dir>,
    ou: usize,
    ov: usize,
}

#[allow(clippy::too_many_arguments)]
fn tables<B: OffsetBasis + ?Sized>(
    u: f64,
    v: f64,
    basis: &B,
    d3: &SurfD3,
    n: usize,
    min_order: usize,
    bounds: (f64, f64, f64, f64),
    osc: bool,
) -> Result<Tables> {
    let (status0, _) = normal_d1(&d3.d1u, &d3.d1v, D1_MAGNITUDE_TOL);
    if status0 != NormalStatus::Defined && osc {
        return Err(osculating_unported());
    }
    let max_order = if status0 == NormalStatus::Defined { 0 } else { 3 };
    let mut der_nuv = VecArray2::new(max_order + n, max_order + n);
    let mut der_surf = VecArray2::new(max_order + n + 1, max_order + n + 1);
    der_surf.set(1, 0, d3.d1u);
    der_surf.set(0, 1, d3.d1v);
    der_surf.set(1, 1, d3.d2uv);
    der_surf.set(2, 0, d3.d2u);
    der_surf.set(0, 2, d3.d2v);
    der_surf.set(3, 0, d3.d3u);
    der_surf.set(2, 1, d3.d3uuv);
    der_surf.set(1, 2, d3.d3uvv);
    der_surf.set(0, 3, d3.d3v);
    compute_derivatives(max_order, min_order, u, v, basis, n, n, &mut der_nuv, &mut der_surf)?;
    let (umin, umax, vmin, vmax) = bounds;
    let (status, normal, ou, ov) =
        normal_singular(max_order as i32, &der_nuv, D1_MAGNITUDE_TOL, u, v, umin, umax, vmin, vmax);
    Ok(Tables { der_nuv, der_surf, status, normal, ou: ou.max(0) as usize, ov: ov.max(0) as usize })
}

/// EvaluateD2.
pub(crate) fn evaluate_d2<B: OffsetBasis + ?Sized>(mut u: f64, mut v: f64, basis: &B, offset: f64, osc: bool) -> Eval<SurfD2> {
    let mut d3 = basis.d3(u, v)?;
    let (us, vs) = (u, v);
    let bounds = basis.bounds();
    let (umin, umax, vmin, vmax) = bounds;
    let (u_per, v_per) = (basis.is_u_periodic(), basis.is_v_periodic());
    let mut first = true;
    loop {
        if !first {
            d3 = basis.d3(u, v)?;
        }
        first = false;
        if is_infinite_coord(&d3.d1u) || is_infinite_coord(&d3.d1v) {
            return Ok(None);
        }
        let t = tables(u, v, basis, &d3, 2, 3, bounds, osc)?;
        if t.status == NormalStatus::Defined {
            let sign = offset * 1.0;
            let mut p = d3.p;
            p.0 += sign * t.normal.unwrap().xyz();
            let dn = |a, b| dnnormal(a, b, &t.der_nuv, t.ou, t.ov).multiplied(sign);
            let d1u = t.der_surf.get(1, 0).added(&dn(1, 0));
            let d1v = t.der_surf.get(0, 1).added(&dn(0, 1));
            let mut d2u = basis.dn(u, v, 2, 0)?;
            let mut d2v = basis.dn(u, v, 0, 2)?;
            let mut d2uv = basis.dn(u, v, 1, 1)?;
            d2u += dn(2, 0);
            d2v += dn(0, 2);
            d2uv += dn(1, 1);
            return Ok(Some(SurfD2 { p, d1u, d1v, d2u, d2v, d2uv }));
        }
        if !shift_point(us, vs, &mut u, &mut v, umin, umax, vmin, vmax, u_per, v_per, &d3.d1u, &d3.d1v) {
            return Ok(None);
        }
    }
}

/// EvaluateD3.
pub(crate) fn evaluate_d3<B: OffsetBasis + ?Sized>(mut u: f64, mut v: f64, basis: &B, offset: f64, osc: bool) -> Eval<SurfD3> {
    let (us, vs) = (u, v);
    let bounds = basis.bounds();
    let (umin, umax, vmin, vmax) = bounds;
    let (u_per, v_per) = (basis.is_u_periodic(), basis.is_v_periodic());
    loop {
        let d3 = basis.d3(u, v)?;
        if is_infinite_coord(&d3.d1u) || is_infinite_coord(&d3.d1v) {
            return Ok(None);
        }
        let t = tables(u, v, basis, &d3, 3, 3, bounds, osc)?;
        if t.status == NormalStatus::Defined {
            let sign = offset * 1.0;
            let mut p = d3.p;
            p.0 += sign * t.normal.unwrap().xyz();
            let dn = |a, b| dnnormal(a, b, &t.der_nuv, t.ou, t.ov).multiplied(sign);
            let d1u = t.der_surf.get(1, 0).added(&dn(1, 0));
            let d1v = t.der_surf.get(0, 1).added(&dn(0, 1));
            let mut d2u = basis.dn(u, v, 2, 0)?;
            let mut d2v = basis.dn(u, v, 0, 2)?;
            let mut d2uv = basis.dn(u, v, 1, 1)?;
            let mut d3u = basis.dn(u, v, 3, 0)?;
            let mut d3v = basis.dn(u, v, 0, 3)?;
            let mut d3uuv = basis.dn(u, v, 2, 1)?;
            let mut d3uvv = basis.dn(u, v, 1, 2)?;
            d2u += dn(2, 0);
            d2v += dn(0, 2);
            d2uv += dn(1, 1);
            d3u += dn(3, 0);
            d3v += dn(0, 3);
            d3uuv += dn(2, 1);
            d3uvv += dn(1, 2);
            return Ok(Some(SurfD3 { p, d1u, d1v, d2u, d2v, d2uv, d3u, d3v, d3uuv, d3uvv }));
        }
        if !shift_point(us, vs, &mut u, &mut v, umin, umax, vmin, vmax, u_per, v_per, &d3.d1u, &d3.d1v) {
            return Ok(None);
        }
    }
}

/// EvaluateDN.
pub(crate) fn evaluate_dn<B: OffsetBasis + ?Sized>(mut u: f64, mut v: f64, nu: i32, nv: i32, basis: &B, offset: f64, osc: bool) -> Eval<Vec3> {
    let b = basis.d1(u, v)?;
    let (mut d1u, mut d1v) = (b.d1u, b.d1v);
    let (us, vs) = (u, v);
    let (umin, umax, vmin, vmax) = basis.bounds();
    let (u_per, v_per) = (basis.is_u_periodic(), basis.is_v_periodic());
    let (nu, nv) = (nu as usize, nv as usize);
    let mut first = true;
    loop {
        if !first {
            let r = basis.d1(u, v)?;
            d1u = r.d1u;
            d1v = r.d1v;
        }
        first = false;
        if is_infinite_coord(&d1u) || is_infinite_coord(&d1v) {
            return Ok(None);
        }
        let (status0, _) = normal_d1(&d1u, &d1v, D1_MAGNITUDE_TOL);
        if status0 != NormalStatus::Defined && osc {
            return Err(osculating_unported());
        }
        let max_order = if status0 == NormalStatus::Defined { 0 } else { 3 };
        let mut der_nuv = VecArray2::new(max_order + nu, max_order + nv);
        let mut der_surf = VecArray2::new(max_order + nu + 1, max_order + nv + 1);
        der_surf.set(1, 0, d1u);
        der_surf.set(0, 1, d1v);
        compute_derivatives(max_order, 1, u, v, basis, nu, nv, &mut der_nuv, &mut der_surf)?;
        let (status, _, ou, ov) =
            normal_singular(max_order as i32, &der_nuv, D1_MAGNITUDE_TOL, u, v, umin, umax, vmin, vmax);
        if status == NormalStatus::Defined {
            let sign = offset * 1.0;
            let mut r = basis.dn(u, v, nu as i32, nv as i32)?;
            r += dnnormal(nu, nv, &der_nuv, ou as usize, ov as usize).multiplied(sign);
            return Ok(Some(r));
        }
        if !shift_point(us, vs, &mut u, &mut v, umin, umax, vmin, vmax, u_per, v_per, &d1u, &d1v) {
            return Ok(None);
        }
    }
}
