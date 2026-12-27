//! IntCurveSurface_HInter (IntCurveSurface_Inter.pxx, IntCurveSurface_InterUtils.pxx): curve/surface
//! intersection points on any curve and surface. Conics on quadrics (and lines on tori) go through IntAna; other
//! curves on quadrics through TheQuadCurvExactHInter; everything else through the polyhedral path: a polygon on
//! the curve (ThePolygonOfHInter, sampled by TheHCurveTool::SamplePars) against a polyhedron on the surface
//! (ThePolyhedronOfHInter), the section points of their interference (Intf_InterferencePolygonPolyhedron) refined
//! by math_FunctionSetRoot (TheExactHInter). Also GeomAPI_IntCS ([`IntCS`]).
//!
//! Not ported (`Error::NotImplemented`): the infinite-bound estimators EstLimForInf* (unreachable from Perform: the
//! bounds are clamped to 1e50 first, far below Precision::IsInfinite).

pub(crate) mod all_roots;
mod apart;
pub use apart::PatchBulge;
pub mod curves_face;
pub mod exact;
pub mod intf;
pub mod polygon;
pub mod polyhedron;
#[allow(dead_code)]
pub(crate) mod quadric;

use std::sync::{Mutex, PoisonError};

use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{CurveType, Shape, SurfaceType};
use occt_gp::{elclib, elslib, precision, Lin, Pnt, Vec3};
use occt_intana::{IntConicQuad, IntLinTorus, Quadric as AnaQuadric};
use occt_math::{FunctionSetRoot, Vector};

pub use occt_classify::int_curve_surface::{CSPoint as IntersectionPoint, TransitionOnCurve};

use crate::curve::Curve3;
use crate::{Error, Result};
use exact::{CSFunction, ExactInter, QuadCurvExact};
use intf::{BoundSortBox, Interference, PIType, SectionPoint, Tool};
use polygon::Polygon;
use polyhedron::Polyhedron;

/// The curve interface HInter needs (Adaptor3d_Curve through IntCurveSurface_TheHCurveTool).
pub trait Curve: Curve3 {}
impl<T: Curve3 + ?Sized> Curve for T {}

const THE_TOLTANGENCY: f64 = 0.00000001;
const THE_TOLERANCE_ANGULAIRE: f64 = 1.0e-12;
const THE_TOLERANCE: f64 = 0.00000001;
const THE_NBSAMPLESONCIRCLE: i32 = 32;
const THE_NBSAMPLESONELLIPSE: i32 = 32;
const THE_NBSAMPLESONPARAB: i32 = 16;
const THE_NBSAMPLESONHYPR: i32 = 32;

/// static_cast<int>(double) as x86-64 computes it.
#[inline]
pub(crate) fn cvtt(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x <= -2147483649.0 {
        i32::MIN
    } else {
        x as i32
    }
}

/// RealToInt
#[inline]
pub(crate) fn real_to_int(x: f64) -> i32 {
    if x < i32::MIN as f64 {
        i32::MIN
    } else if x > i32::MAX as f64 {
        i32::MAX
    } else {
        cvtt(x)
    }
}

// ------------------------------------------------------------------------------------------ TheHCurveTool

/// IntCurveSurface_TheHCurveTool::NbSamples(C, U0, U1)
pub fn nb_samples<C: Curve + ?Sized>(c: &C, u0: f64, u1: f64) -> Result<i32> {
    let mut nbs = 10.0;
    match c.get_type() {
        CurveType::Line => nbs = 2.0,
        CurveType::BezierCurve => nbs = (3 + c.nb_poles()?) as f64,
        CurveType::BSplineCurve => {
            nbs = c.bspline()?.nb_knots() as f64;
            nbs *= c.degree()? as f64;
            nbs *= c.last_parameter() - c.first_parameter();
            let range = u1 - u0;
            if range.abs() > precision::p_confusion() {
                nbs /= range;
            }
            if nbs < 2.0 {
                nbs = 2.0;
            }
        }
        _ => {}
    }
    if nbs > 50.0 {
        nbs = 50.0;
    }
    Ok(cvtt(nbs))
}

/// IntCurveSurface_TheHCurveTool::SamplePars(C, U0, U1, Defl, NbMin)
pub fn sample_pars<C: Curve + ?Sized>(c: &C, u0: f64, u1: f64, defl: f64, nb_min: i32) -> Result<Vec<f64>> {
    let typ = c.get_type();
    if typ != CurveType::BSplineCurve {
        let mut nbs = 10.0;
        if typ == CurveType::Line {
            nbs = 2.0;
        } else if typ == CurveType::BezierCurve {
            nbs = (3 + c.nb_poles()?) as f64;
        }
        if nbs > 50.0 {
            nbs = 50.0;
        }
        let n = cvtt(nbs) as usize;
        let du = (u1 - u0) / (n as i32 - 1) as f64;
        let mut pars = vec![0.0; n];
        pars[0] = u0;
        pars[n - 1] = u1;
        let mut u = u0 + du;
        for p in pars.iter_mut().take(n - 1).skip(1) {
            *p = u;
            u += du;
        }
        return Ok(pars);
    }
    let bc = c.bspline()?;
    let knot = |i: i32| bc.knot(i).map_err(Error::Geom);
    let mut ui1 = bc.first_u_knot_index();
    let mut ui2 = bc.last_u_knot_index();
    let mut i = ui1;
    while i < ui2 {
        if u0 >= knot(i)? && u0 < knot(i + 1)? {
            ui1 = i;
            break;
        }
        i += 1;
    }
    i = ui2;
    while i > ui1 {
        if u1 <= knot(i)? && u1 > knot(i - 1)? {
            ui2 = i;
            break;
        }
        i -= 1;
    }
    let mut nbsu = ui2 - ui1 + 1;
    nbsu += (nbsu - 1) * (bc.degree() - 1);
    let mut uniform = false;
    if nbsu < nb_min {
        nbsu = nb_min;
        uniform = true;
    }
    let n = nbsu as usize;
    // 1-based arrays.
    let mut apars = vec![0.0; n + 1];
    let mut flg = vec![false; n + 1];
    if uniform {
        let mut t1 = u0;
        let dt = (u1 - t1) / (nbsu - 1) as f64;
        apars[1] = t1;
        apars[n] = u1;
        t1 += dt;
        for k in 2..n {
            apars[k] = t1;
            t1 += dt;
        }
    } else {
        let nbi = bc.degree();
        let mut k = 0usize;
        let mut t1 = u0;
        for i in ui1 + 1..=ui2 {
            let t2 = if i == ui2 { u1 } else { knot(i)? };
            let dt = (t2 - t1) / nbi as f64;
            let mut j = 1;
            loop {
                k += 1;
                apars[k] = t1;
                t1 += dt;
                j += 1;
                if j > nbi {
                    break;
                }
            }
            t1 = t2;
        }
        k += 1;
        apars[k] = t1;
    }
    let defl2 = (defl * defl).max(1.0e-9);
    let tol = (0.01 * defl2).max(1.0e-9);
    let mut nb_samples = 2;
    flg[1] = true;
    flg[n] = true;
    let mut j = 1usize;
    let mut cont = true;
    let mut pts_cache: Vec<Option<Pnt>> = vec![None; n + 1];
    let mut val = |idx: usize| -> Result<Pnt> {
        if let Some(p) = pts_cache[idx] {
            return Ok(p);
        }
        let p = occt_geom::GeomCurve::value(bc, apars[idx])?;
        pts_cache[idx] = Some(p);
        Ok(p)
    };
    while j < n - 1 && cont {
        if flg[j + 1] {
            j += 1;
            continue;
        }
        let p1 = val(j)?;
        let mut k = j + 2;
        while k <= n {
            let p2 = val(k)?;
            if p1.square_distance(&p2) <= tol {
                k += 1;
                continue;
            }
            // gce_MakeLin(p1, p2): the square distance is above tol, so the direction exists.
            let lin = Lin::from_pnt_dir(p1, occt_gp::Dir::from_vec(Vec3::from_points(&p1, &p2))?);
            let mut ok = true;
            for l in j + 1..k {
                if flg[l] {
                    ok = false;
                    break;
                }
                let pp = val(l)?;
                if lin.square_distance(&pp) <= defl2 {
                    continue;
                }
                ok = false;
                break;
            }
            if !ok {
                j = k - 1;
                flg[j] = true;
                nb_samples += 1;
                break;
            }
            if flg[k] {
                j = k;
                break;
            }
            k += 1;
        }
        if k >= n {
            cont = false;
        }
    }
    if nb_samples < 5 {
        let ns = 5usize;
        let mut pars = vec![0.0; ns];
        let mut t1 = u0;
        let dt = (u1 - t1) / (ns - 1) as f64;
        pars[0] = t1;
        pars[ns - 1] = u1;
        t1 += dt;
        for p in pars.iter_mut().take(ns - 1).skip(1) {
            *p = t1;
            t1 += dt;
        }
        return Ok(pars);
    }
    Ok((1..=n).filter(|&i| flg[i]).map(|i| apars[i]).collect())
}

// ------------------------------------------------------------------------------------------ HSurfaceTool

fn nb_samples_u0(s: &SurfaceAdaptor) -> Result<i32> {
    Ok(match s.get_type()? {
        SurfaceType::Plane => 2,
        SurfaceType::BezierSurface => 3 + s.nb_u_poles()?,
        SurfaceType::BSplineSurface => {
            let b = s.bspline()?;
            let n = b.nb_u_knots() * b.u_degree();
            if n < 2 {
                2
            } else {
                n
            }
        }
        SurfaceType::Torus => 20,
        _ => 10,
    })
}

fn nb_samples_v0(s: &SurfaceAdaptor) -> Result<i32> {
    Ok(match s.get_type()? {
        SurfaceType::Plane => 2,
        SurfaceType::BezierSurface => 3 + s.nb_v_poles()?,
        SurfaceType::BSplineSurface => {
            let b = s.bspline()?;
            let n = b.nb_v_knots() * b.v_degree();
            if n < 2 {
                2
            } else {
                n
            }
        }
        SurfaceType::Cylinder
        | SurfaceType::Cone
        | SurfaceType::Sphere
        | SurfaceType::Torus
        | SurfaceType::SurfaceOfRevolution
        | SurfaceType::SurfaceOfExtrusion => 15,
        _ => 10,
    })
}

fn scale_samples(nbs: i32, a: f64, b: f64, f: f64, l: f64) -> i32 {
    let mut n = nbs;
    if nbs > 10 {
        n = n.wrapping_mul(cvtt((b - a) / (l - f)));
        if n > nbs || n > 50 {
            n = nbs;
        }
        if n < 5 {
            n = 5;
        }
    }
    n
}

/// Adaptor3d_HSurfaceTool::NbSamplesU(S, u1, u2)
pub fn nb_samples_u(s: &SurfaceAdaptor, u1: f64, u2: f64) -> Result<i32> {
    Ok(scale_samples(nb_samples_u0(s)?, u1, u2, s.first_u_parameter(), s.last_u_parameter()))
}

/// Adaptor3d_HSurfaceTool::NbSamplesV(S, v1, v2)
pub fn nb_samples_v(s: &SurfaceAdaptor, v1: f64, v2: f64) -> Result<i32> {
    Ok(scale_samples(nb_samples_v0(s)?, v1, v2, s.first_v_parameter(), s.last_v_parameter()))
}

// ------------------------------------------------------------------------------------------ InterUtils

/// SectionPointToParameters -> (U, V, W)
fn section_point_to_parameters(sp: &SectionPoint, ph: &Polyhedron, pg: &Polygon) -> (f64, f64, f64) {
    let p = sp.pnt;
    let (mut u1, mut v1) = (0.0, 0.0);
    let (typ, adr1, adr2, param) = (sp.dim_tool, sp.index_t1, sp.index_t2, sp.param_tool);
    match typ {
        PIType::Vertex => {
            (u1, v1) = ph.parameters(adr1);
        }
        PIType::Edge => {
            (u1, v1) = ph.parameters(adr1);
            let (u, v) = ph.parameters(adr2);
            u1 += param * (u - u1);
            v1 += param * (v - v1);
        }
        PIType::Face => {
            let (t1, t2, t3) = ph.triangle(adr1);
            let (pa, pb, pc) = (ph.point(t1), ph.point(t2), ph.point(t3));
            let (ua, va) = ph.parameters(t1);
            let (ub, vb) = ph.parameters(t2);
            let (uc, vc) = ph.parameters(t3);
            let vab = Vec3::from_points(&pa, &pb);
            let normale = vab.crossed(&Vec3::from_points(&pa, &pc));
            let mut cc = vab.crossed(&Vec3::from_points(&pa, &p)).dot(&normale);
            let mut ca = Vec3::from_points(&pb, &pc).crossed(&Vec3::from_points(&pb, &p)).dot(&normale);
            let mut cb = Vec3::from_points(&pc, &pa).crossed(&Vec3::from_points(&pc, &p)).dot(&normale);
            let cabc = ca + cb + cc;
            if cabc.abs() > precision::computational() {
                ca /= cabc;
                cb /= cabc;
                cc /= cabc;
                u1 = ca * ua + cb * ub + cc * uc;
                v1 = ca * va + cb * vb + cc * vc;
            } else {
                let ab = vab;
                let bc = Vec3::from_points(&pb, &pc);
                let ca_ = Vec3::from_points(&pc, &pa);
                let (sab, sbc, sca) = (ab.square_magnitude(), bc.square_magnitude(), ca_.square_magnitude());
                let sq = precision::square_confusion();
                if sab >= sbc && sab >= sca && sab > sq {
                    let t = (Vec3::from_points(&pa, &p).dot(&ab) / sab).clamp(0.0, 1.0);
                    u1 = ua + t * (ub - ua);
                    v1 = va + t * (vb - va);
                } else if sbc >= sca && sbc > sq {
                    let t = (Vec3::from_points(&pb, &p).dot(&bc) / sbc).clamp(0.0, 1.0);
                    u1 = ub + t * (uc - ub);
                    v1 = vb + t * (vc - vb);
                } else if sca > sq {
                    let t = (Vec3::from_points(&pc, &p).dot(&ca_) / sca).clamp(0.0, 1.0);
                    u1 = uc + t * (ua - uc);
                    v1 = vc + t * (va - vc);
                } else {
                    u1 = ua;
                    v1 = va;
                }
            }
        }
        PIType::External => {}
    }
    let w = pg.approx_param_on_curve(sp.index_o2, sp.param_obje);
    (u1, v1, w)
}

fn scale_direction(v: &mut Vec3) -> bool {
    let s = v.x().abs().max(v.y().abs()).max(v.z().abs());
    if s == 0.0 {
        return false;
    }
    *v = Vec3::new(v.x() / s, v.y() / s, v.z() / s);
    true
}

/// ComputeTransitions
fn compute_transitions<C: Curve + ?Sized>(
    c: &C,
    w: f64,
    s: &SurfaceAdaptor,
    u: f64,
    v: f64,
) -> Result<TransitionOnCurve> {
    let d = s.d1(u, v)?;
    let (mut d1u, mut d1v) = (d.d1u, d.d1v);
    if !scale_direction(&mut d1u) || !scale_direction(&mut d1v) {
        return Ok(TransitionOnCurve::Tangent);
    }
    let mut n = d1u.crossed(&d1v);
    let (_, mut dc) = c.d1(w)?;
    if scale_direction(&mut n) && scale_direction(&mut dc) {
        let dot = n.dot(&dc);
        let sq = THE_TOLERANCE_ANGULAIRE * THE_TOLERANCE_ANGULAIRE * n.square_magnitude() * dc.square_magnitude();
        if dot * dot > sq {
            return Ok(if dot < 0.0 { TransitionOnCurve::In } else { TransitionOnCurve::Out });
        }
    }
    Ok(TransitionOnCurve::Tangent)
}

/// ComputeAppendPoint
fn compute_append_point<C: Curve + ?Sized>(
    c: &C,
    lw: f64,
    s: &SurfaceAdaptor,
    su: f64,
    sv: f64,
) -> Result<Option<IntersectionPoint>> {
    let w0 = c.first_parameter();
    let w1 = c.last_parameter();
    let u0 = s.first_u_parameter();
    let u1 = s.last_u_parameter();
    let v0 = s.first_v_parameter();
    let v1 = s.last_v_parameter();
    let (mut w, mut u, mut v) = (lw, su, sv);
    let ct = c.get_type();
    if c.is_periodic()? || ct == CurveType::Circle || ct == CurveType::Ellipse {
        w = elclib::in_period(w, w0, w0 + c.period()?);
    }
    if (w0 - w) >= THE_TOLTANGENCY || (w - w1) >= THE_TOLTANGENCY {
        return Ok(None);
    }
    let st = s.get_type()?;
    if s.is_u_periodic()? || st == SurfaceType::Cylinder || st == SurfaceType::Cone || st == SurfaceType::Sphere {
        u = elclib::in_period(u, u0, u0 + s.u_period()?);
    }
    if s.is_v_periodic()? {
        v = elclib::in_period(v, v0, v0 + s.v_period()?);
    }
    if (u0 - u) >= THE_TOLTANGENCY || (u - u1) >= THE_TOLTANGENCY {
        return Ok(None);
    }
    if (v0 - v) >= THE_TOLTANGENCY || (v - v1) >= THE_TOLTANGENCY {
        return Ok(None);
    }
    let trans = compute_transitions(c, w, s, u, v)?;
    let p = c.value(w)?;
    Ok(Some(IntersectionPoint { p, u, v, w, trans }))
}

/// ComputeParamsOnQuadric
fn params_on_quadric(s: &SurfaceAdaptor, p: &Pnt) -> Result<(f64, f64)> {
    Ok(match s.get_type()? {
        SurfaceType::Plane => elslib::parameters_pln(&s.plane()?, p),
        SurfaceType::Cylinder => elslib::parameters_cylinder(&s.cylinder()?, p),
        SurfaceType::Cone => elslib::parameters_cone(&s.cone()?, p),
        SurfaceType::Sphere => elslib::parameters_sphere(&s.sphere()?, p),
        // OCCT leaves u, v uninitialised; no caller reaches it.
        _ => (0.0, 0.0),
    })
}

// ------------------------------------------------------------------------------------------ HInter

/// IntCurveSurface_HInter
#[derive(Clone, Debug, Default)]
pub struct HInter {
    pub done: bool,
    pub parallel: bool,
    pub points: Vec<IntersectionPoint>,
}

#[inline]
fn param_equal(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-8
}

/// Adaptor3d_TopolTool::BSplSamplePnts on a surface trimmed to [uinf, usup] x [vinf, vsup].
fn bspl_sample_pnts(
    s: &SurfaceAdaptor,
    uinf: f64,
    usup: f64,
    vinf: f64,
    vsup: f64,
    defl: f64,
    nu_min: i32,
    nv_min: i32,
) -> Result<(Vec<f64>, Vec<f64>)> {
    const MAX_PNTS: i32 = 1001;
    const MIN_PNTS: i32 = 4;
    let bs = s.bspline()?;
    let uk = |i: i32| bs.u_knot(i).map_err(Error::Geom);
    let vk = |i: i32| bs.v_knot(i).map_err(Error::Geom);
    let mut ui1 = bs.first_u_knot_index();
    let mut ui2 = bs.last_u_knot_index();
    let mut vi1 = bs.first_v_knot_index();
    let mut vi2 = bs.last_v_knot_index();
    for i in ui1..ui2 {
        if uinf >= uk(i)? && uinf < uk(i + 1)? {
            ui1 = i;
            break;
        }
    }
    let mut i = ui2;
    while i > ui1 {
        if usup <= uk(i)? && usup > uk(i - 1)? {
            ui2 = i;
            break;
        }
        i -= 1;
    }
    for i in vi1..vi2 {
        if vinf >= vk(i)? && vinf < vk(i + 1)? {
            vi1 = i;
            break;
        }
    }
    let mut i = vi2;
    while i > vi1 {
        if vsup <= vk(i)? && vsup > vk(i - 1)? {
            vi2 = i;
            break;
        }
        i -= 1;
    }
    let mut nbsu = ui2 - ui1 + 1;
    nbsu += (nbsu - 1) * (bs.u_degree() - 1);
    let mut nbsv = vi2 - vi1 + 1;
    nbsv += (nbsv - 1) * (bs.v_degree() - 1);
    let mut u_uniform = false;
    let mut v_uniform = false;
    if nbsu < nu_min || nbsv < nv_min {
        if nbsu < nbsv {
            let nb = cvtt(nbsv as f64 * (nu_min as f64) / (nbsu as f64)).min(30);
            if nb > nbsv {
                v_uniform = true;
                nbsv = nb;
            }
        } else {
            let nb = cvtt(nbsu as f64 * (nv_min as f64) / (nbsv as f64)).min(30);
            if nb > nbsu {
                u_uniform = true;
                nbsu = nb;
            }
        }
    }
    if nbsu < nu_min {
        nbsu = nu_min;
        u_uniform = true;
    } else if nbsu > MAX_PNTS {
        nbsu = MAX_PNTS;
        u_uniform = true;
    }
    if nbsv < nv_min {
        nbsv = nv_min;
        v_uniform = true;
    } else if nbsv > MAX_PNTS {
        nbsv = MAX_PNTS;
        v_uniform = true;
    }
    let fill = |nbs: i32,
                uniform: bool,
                inf: f64,
                sup: f64,
                i1: i32,
                i2: i32,
                deg: i32,
                knot: &dyn Fn(i32) -> Result<f64>|
     -> Result<(Vec<f64>, Vec<bool>)> {
        let n = nbs as usize;
        let mut pars = vec![0.0; n + 1];
        let flg = vec![false; n + 1];
        if uniform {
            let mut t1 = inf;
            let dt = (sup - t1) / (nbs - 1) as f64;
            pars[1] = t1;
            pars[n] = sup;
            t1 += dt;
            for p in pars.iter_mut().take(n).skip(2) {
                *p = t1;
                t1 += dt;
            }
        } else {
            let mut k = 0usize;
            let mut t1 = inf;
            for ii in i1 + 1..=i2 {
                let t2 = if ii == i2 { sup } else { knot(ii)? };
                let dt = (t2 - t1) / deg as f64;
                let mut jj = 1;
                loop {
                    k += 1;
                    pars[k] = t1;
                    t1 += dt;
                    jj += 1;
                    if jj > deg {
                        break;
                    }
                }
                t1 = t2;
            }
            k += 1;
            pars[k] = t1;
        }
        Ok((pars, flg))
    };
    let (upars, mut uflg) = fill(nbsu, u_uniform, uinf, usup, ui1, ui2, bs.u_degree(), &uk)?;
    let (vpars, mut vflg) = fill(nbsv, v_uniform, vinf, vsup, vi1, vi2, bs.v_degree(), &vk)?;
    let defl2 = (defl * defl).max(1.0e-9);
    let tol = (0.01 * defl2).max(1.0e-9);
    let nu = nbsu as usize;
    let nv = nbsv as usize;
    let mut grid_cache: Vec<Option<Pnt>> = vec![None; nu * nv];
    let mut eval_pt = |ui: usize, vi: usize| -> Result<Pnt> {
        let idx = (ui - 1) * nv + (vi - 1);
        if let Some(p) = grid_cache[idx] {
            return Ok(p);
        }
        let p = s.value(upars[ui], vpars[vi])?;
        grid_cache[idx] = Some(p);
        Ok(p)
    };
    uflg[1] = true;
    uflg[nu] = true;
    let mut last_j = 1usize;
    for i in 1..=nv {
        let mut j = 1usize;
        let mut cont = true;
        while j < nu - 1 && cont {
            if uflg[j + 1] {
                j += 1;
                continue;
            }
            let p1 = eval_pt(j, i)?;
            let mut k = j + 2;
            while k <= nu {
                let p2 = eval_pt(k, i)?;
                if p1.square_distance(&p2) <= tol {
                    k += 1;
                    continue;
                }
                let lin = Lin::from_pnt_dir(p1, occt_gp::Dir::from_vec(Vec3::from_points(&p1, &p2))?);
                let mut ok = true;
                for l in j + 1..k {
                    if uflg[l] {
                        ok = false;
                        break;
                    }
                    let pp = eval_pt(l, i)?;
                    if lin.square_distance(&pp) > defl2 {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    j = k - 1;
                    uflg[j] = true;
                    break;
                }
                if uflg[k] {
                    j = k;
                    break;
                }
                k += 1;
            }
            if k >= nu {
                cont = false;
            }
        }
        last_j = j;
    }
    let mut nb_su = (1..=nu).filter(|&i| uflg[i]).count() as i32;
    if nb_su < MIN_PNTS {
        if nb_su == 2 {
            let nn = (nbsu / MIN_PNTS) as usize;
            uflg[1 + nn] = true;
            uflg[nu - nn] = true;
        } else {
            let mut ii = 2usize;
            while !uflg[ii] {
                ii += 1;
            }
            ii += 1;
            last_j = if ii < nu / 2 {
                (ii + (nu - ii) / 2).min(nu - 1)
            } else {
                (ii / 2).max(2)
            };
        }
        uflg[last_j] = true;
        nb_su = MIN_PNTS;
    }
    vflg[1] = true;
    vflg[nv] = true;
    for i in 1..=nu {
        let mut j = 1usize;
        let mut cont = true;
        while j < nv - 1 && cont {
            if vflg[j + 1] {
                j += 1;
                continue;
            }
            let p1 = eval_pt(i, j)?;
            let mut k = j + 2;
            while k <= nv {
                let p2 = eval_pt(i, k)?;
                if p1.square_distance(&p2) <= tol {
                    k += 1;
                    continue;
                }
                let lin = Lin::from_pnt_dir(p1, occt_gp::Dir::from_vec(Vec3::from_points(&p1, &p2))?);
                let mut ok = true;
                for l in j + 1..k {
                    if vflg[l] {
                        ok = false;
                        break;
                    }
                    let pp = eval_pt(i, l)?;
                    if lin.square_distance(&pp) > defl2 {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    j = k - 1;
                    vflg[j] = true;
                    break;
                }
                if vflg[k] {
                    j = k;
                    break;
                }
                k += 1;
            }
            if k >= nv {
                cont = false;
            }
        }
        last_j = j;
    }
    let mut nb_sv = (1..=nv).filter(|&i| vflg[i]).count() as i32;
    if nb_sv < MIN_PNTS {
        if nb_sv == 2 {
            let nn = (nbsv / MIN_PNTS) as usize;
            vflg[1 + nn] = true;
            vflg[nv - nn] = true;
        } else {
            let mut ii = 2usize;
            while !vflg[ii] {
                ii += 1;
            }
            ii += 1;
            last_j = if ii < nv / 2 {
                (ii + (nv - ii) / 2).min(nv - 1)
            } else {
                (ii / 2).max(2)
            };
        }
        vflg[last_j] = true;
        nb_sv = MIN_PNTS;
    }
    let out_u: Vec<f64> = if nb_su < nu_min {
        upars[1..=nu].to_vec()
    } else {
        (1..=nu).filter(|&i| uflg[i]).map(|i| upars[i]).collect()
    };
    let out_v: Vec<f64> = if nb_sv < nv_min {
        vpars[1..=nv].to_vec()
    } else {
        (1..=nv).filter(|&i| vflg[i]).map(|i| vpars[i]).collect()
    };
    Ok((out_u, out_v))
}

/// ProcessSortedPoints: refines the start points of one curve and one surface patch. No refinement depends on another
/// one, so a long list is shared with the cores that are idle.
struct Refine {
    winf: f64,
    wsup: f64,
    born_inf: Vector,
    born_sup: Vector,
    tolerance: Vector,
}

/// The curve and the surface as the calling thread has them, or a helper's own copies.
enum Sides<'a, C: Curve + ?Sized> {
    Here(&'a C, &'a SurfaceAdaptor),
    Copied(Box<dyn Curve3 + Send>, SurfaceAdaptor),
}

impl Refine {
    /// The points found from `starts`, in their order.
    fn all<C: Curve + ?Sized>(
        &self,
        c: &C,
        s: &SurfaceAdaptor,
        starts: &[(f64, f64, f64)],
    ) -> Result<Vec<IntersectionPoint>> {
        // When the first start leads nowhere, there may be nothing to find for the others either. To look for the proof
        // costs a fraction of refining them.
        let Some((first, starts)) = starts.split_first() else { return Ok(Vec::new()) };
        let mut all = self.some(c, s, std::slice::from_ref(first))?;
        let (w, u, v) = ([self.winf, self.wsup], [self.born_inf[1], self.born_sup[1]], [self.born_inf[2], self.born_sup[2]]);
        if starts.is_empty() || all.is_empty() && apart::apart(c, w, s, u, v, 100 * starts.len())? {
            return Ok(all);
        }
        // About half a millisecond of work.
        const SHARE: usize = 16;
        let splits = starts.len() > SHARE && occt_parallel::may_split();
        let Some(copy) = splits.then(|| c.for_thread()).flatten() else {
            all.append(&mut self.some(c, s, starts)?);
            return Ok(all);
        };
        let copies = Mutex::new((copy, s.clone()));
        let copied = || {
            let copies = copies.lock().unwrap_or_else(PoisonError::into_inner);
            Sides::Copied(copies.0.for_thread().expect("a copy can be copied"), copies.1.clone())
        };
        let mut shares: Vec<_> = starts.chunks(SHARE).collect();
        let found = occt_parallel::map_inside(false, &mut shares, &mut Sides::Here(c, s), copied, |sides, _, share| {
            match sides {
                Sides::Here(c, s) => self.some(*c, s, share),
                Sides::Copied(c, s) => self.some(&**c, s, share),
            }
        });
        for some in found {
            all.append(&mut some?);
        }
        Ok(all)
    }

    fn some<C: Curve + ?Sized>(
        &self,
        c: &C,
        s: &SurfaceAdaptor,
        starts: &[(f64, f64, f64)],
    ) -> Result<Vec<IntersectionPoint>> {
        let mut exact = ExactInter::new(CSFunction::new(s, c), THE_TOLTANGENCY);
        let mut rsnld = FunctionSetRoot::new(&exact.function, 100);
        rsnld.set_tolerance(&self.tolerance);
        let mut found = Vec::new();
        for &(u, v, w) in starts {
            exact.perform_prepared(u, v, w, &mut rsnld, &self.born_inf, &self.born_sup, self.winf, self.wsup)?;
            if exact.is_done() && !exact.is_empty()? {
                let w = exact.parameter_on_curve();
                let (u, v) = exact.parameter_on_surface();
                if let Some(p) = compute_append_point(c, w, s, u, v)? {
                    found.push(p);
                }
            }
        }
        Ok(found)
    }
}

impl HInter {
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn is_parallel(&self) -> bool {
        self.parallel
    }
    pub fn nb_points(&self) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone("IntCurveSurface_Intersection::NbPoints"));
        }
        Ok(self.points.len())
    }
    /// NbSegments(): segments are never produced.
    pub fn nb_segments(&self) -> Result<usize> {
        if !self.done {
            return Err(Error::NotDone("IntCurveSurface_Intersection::NbSegments"));
        }
        Ok(0)
    }

    /// IntCurveSurface_Intersection::Append(Point)
    fn append(&mut self, p: IntersectionPoint) {
        for q in &self.points {
            if param_equal(p.u, q.u) && param_equal(p.v, q.v) && param_equal(p.w, q.w) && p.trans == q.trans {
                return;
            }
        }
        self.points.push(p);
    }

    fn fresh() -> HInter {
        HInter { done: true, ..Default::default() }
    }

    /// Perform(curve, surface)
    pub fn perform<C: Curve + ?Sized>(c: &C, s: &SurfaceAdaptor) -> Result<HInter> {
        let mut me = Self::fresh();
        // DecomposeSurfaceIntervals
        let nbu = s.nb_u_intervals(Shape::C2)?;
        let nbv = s.nb_v_intervals(Shape::C2)?;
        let mut bounds = Vec::new();
        if nbu > 1 {
            let tu = s.u_intervals(Shape::C2)?;
            for iu in 0..nbu as usize {
                if nbv > 1 {
                    let tv = s.v_intervals(Shape::C2)?;
                    for iv in 0..nbv as usize {
                        bounds.push((tu[iu], tu[iu + 1], tv[iv], tv[iv + 1]));
                    }
                } else {
                    bounds.push((tu[iu], tu[iu + 1], s.first_v_parameter(), s.last_v_parameter()));
                }
            }
        } else if nbv > 1 {
            let tv = s.v_intervals(Shape::C2)?;
            for iv in 0..nbv as usize {
                bounds.push((s.first_u_parameter(), s.last_u_parameter(), tv[iv], tv[iv + 1]));
            }
        } else {
            bounds.push((s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter()));
        }
        for (u0, u1, v0, v1) in bounds {
            me.perform_bounds(c, s, u0, v0, u1, v1)?;
        }
        Ok(me)
    }

    /// Perform(curve, polygon, surface): a polyhedron of NbSamplesU/V (at most 40) over the whole surface.
    pub fn perform_polygon<C: Curve + ?Sized>(c: &C, pg: &Polygon, s: &SurfaceAdaptor) -> Result<HInter> {
        let (u1, v1, u2, v2) = (s.first_u_parameter(), s.first_v_parameter(), s.last_u_parameter(), s.last_v_parameter());
        let nbsu = nb_samples_u(s, u1, u2)?.min(40);
        let nbsv = nb_samples_v(s, v1, v2)?.min(40);
        let ph = Polyhedron::new(s, nbsu, nbsv, u1, v1, u2, v2)?;
        Self::perform_polygon_polyhedron(c, pg, s, &ph)
    }

    /// Perform(curve, surface, polyhedron): a polygon of NbSamples points over the whole curve.
    pub fn perform_polyhedron<C: Curve + ?Sized>(c: &C, s: &SurfaceAdaptor, ph: &Polyhedron) -> Result<HInter> {
        let (u1, u2) = (c.first_parameter(), c.last_parameter());
        let pg = Polygon::new(c, nb_samples(c, u1, u2)?)?;
        Self::perform_polygon_polyhedron(c, &pg, s, ph)
    }

    /// Perform(curve, polygon, surface, polyhedron)
    pub fn perform_polygon_polyhedron<C: Curve + ?Sized>(
        c: &C,
        pg: &Polygon,
        s: &SurfaceAdaptor,
        ph: &Polyhedron,
    ) -> Result<HInter> {
        let mut me = Self::fresh();
        let (u1, v1, u2, v2) = (s.first_u_parameter(), s.first_v_parameter(), s.last_u_parameter(), s.last_v_parameter());
        let itf = Interference::new(pg, ph)?;
        me.internal_perform(c, pg, s, ph, &itf, u1, v1, u2, v2)?;
        Ok(me)
    }

    /// Perform(curve, polygon, surface, polyhedron, BndBSB)
    pub fn perform_polygon_polyhedron_bsb<C: Curve + ?Sized>(
        c: &C,
        pg: &Polygon,
        s: &SurfaceAdaptor,
        ph: &Polyhedron,
        bsb: &BoundSortBox,
    ) -> Result<HInter> {
        let mut me = Self::fresh();
        let (u1, v1, u2, v2) = (s.first_u_parameter(), s.first_v_parameter(), s.last_u_parameter(), s.last_v_parameter());
        let itf = Interference::with_grid(pg, ph, bsb)?;
        me.internal_perform(c, pg, s, ph, &itf, u1, v1, u2, v2)?;
        Ok(me)
    }

    /// InternalPerform / InternalPerformBSB once the interference is computed.
    fn internal_perform<C: Curve + ?Sized>(
        &mut self,
        c: &C,
        pg: &Polygon,
        s: &SurfaceAdaptor,
        ph: &Polyhedron,
        itf: &Interference,
        u0: f64,
        v0: f64,
        u1: f64,
        v1: f64,
    ) -> Result<()> {
        let winf = pg.inf_parameter();
        let wsup = pg.sup_parameter();
        // CollectInterferencePoints, SortStartPoints
        let mut starts: Vec<(f64, f64, f64)> =
            itf.points.iter().map(|sp| section_point_to_parameters(sp, ph, pg)).collect();
        if starts.is_empty() {
            return Ok(());
        }
        // std::sort on (W, U, V) with operator<: equal keys are identical, so any order of them agrees.
        starts.sort_by(|a, b| {
            let ka = (a.2, a.0, a.1);
            let kb = (b.2, b.0, b.1);
            ka.partial_cmp(&kb).unwrap_or(std::cmp::Ordering::Equal)
        });
        let refine = Refine {
            winf,
            wsup,
            born_inf: Vector::from_xyz([u0, v0, winf]),
            born_sup: Vector::from_xyz([u1, v1, wsup]),
            tolerance: Vector::from_xyz([
                s.u_resolution(precision::confusion())?,
                s.v_resolution(precision::confusion())?,
                c.resolution(precision::confusion()),
            ]),
        };
        // ProcessSortedPoints: a start that hardly differs from the one before is not refined.
        let ptol = 10.0 * precision::p_confusion();
        let (mut su, mut sv, mut sw) = (0.0, 0.0, 0.0);
        let mut distinct = Vec::with_capacity(starts.len());
        for (i, &(u, v, w)) in starts.iter().enumerate() {
            if i == 0 {
                su = u - 1.0;
            }
            if (u - su).abs() > ptol || (v - sv).abs() > ptol || (w - sw).abs() > ptol {
                distinct.push((u, v, w));
            }
            su = u;
            sv = v;
            sw = w;
        }
        for p in refine.all(c, s, &distinct)? {
            self.append(p);
        }
        Ok(())
    }

    /// Perform(curve, surface, U1, V1, U2, V2): PerformBounds.
    fn perform_bounds<C: Curve + ?Sized>(
        &mut self,
        c: &C,
        s: &SurfaceAdaptor,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
    ) -> Result<()> {
        const LIM: f64 = 1.0e50;
        let (mut uu1, mut uu2, mut vv1, mut vv2) = (u1, u2, v1, v2);
        if uu1 < -LIM {
            uu1 = -LIM;
        }
        if uu2 > LIM {
            uu2 = LIM;
        }
        if vv1 < -LIM {
            vv1 = -LIM;
        }
        if vv2 > LIM {
            vv2 = LIM;
        }
        let st = s.get_type()?;
        let quadric = matches!(st, SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere);
        match c.get_type() {
            CurveType::Line => self.conic_line(&c.line()?, c, s, uu1, vv1, uu2, vv2),
            CurveType::Circle => {
                let ci = c.circle()?;
                let ana = match st {
                    SurfaceType::Plane => {
                        Some(IntConicQuad::circ_pln(&ci, &s.plane()?, THE_TOLERANCE_ANGULAIRE, THE_TOLERANCE))
                    }
                    SurfaceType::Cylinder => {
                        Some(IntConicQuad::circ_quadric(&ci, &AnaQuadric::from_cylinder(&s.cylinder()?)))
                    }
                    SurfaceType::Cone => Some(IntConicQuad::circ_quadric(&ci, &AnaQuadric::from_cone(&s.cone()?))),
                    SurfaceType::Sphere => {
                        Some(IntConicQuad::circ_quadric(&ci, &AnaQuadric::from_sphere(&s.sphere()?)))
                    }
                    _ => None,
                };
                match ana {
                    Some(a) => self.append_int_ana(c, s, &a),
                    None => {
                        let pg = Polygon::new(c, THE_NBSAMPLESONCIRCLE)?;
                        self.polygon_bounds(c, &pg, s, uu1, vv1, uu2, vv2)
                    }
                }
            }
            CurveType::Ellipse => {
                let e = c.ellipse()?;
                let ana = match st {
                    SurfaceType::Plane => {
                        Some(IntConicQuad::elips_pln(&e, &s.plane()?, THE_TOLERANCE_ANGULAIRE, THE_TOLERANCE))
                    }
                    SurfaceType::Cylinder => {
                        Some(IntConicQuad::elips_quadric(&e, &AnaQuadric::from_cylinder(&s.cylinder()?)))
                    }
                    SurfaceType::Cone => Some(IntConicQuad::elips_quadric(&e, &AnaQuadric::from_cone(&s.cone()?))),
                    SurfaceType::Sphere => {
                        Some(IntConicQuad::elips_quadric(&e, &AnaQuadric::from_sphere(&s.sphere()?)))
                    }
                    _ => None,
                };
                match ana {
                    Some(a) => self.append_int_ana(c, s, &a),
                    None => {
                        let pg = Polygon::new(c, THE_NBSAMPLESONELLIPSE)?;
                        self.polygon_bounds(c, &pg, s, uu1, vv1, uu2, vv2)
                    }
                }
            }
            CurveType::Parabola => {
                let p = c.parabola()?;
                let ana = match st {
                    SurfaceType::Plane => Some(IntConicQuad::parab_pln(&p, &s.plane()?, THE_TOLERANCE_ANGULAIRE)),
                    SurfaceType::Cylinder => Some(IntConicQuad::parab_quadric(&p, &AnaQuadric::from_cylinder(&s.cylinder()?))),
                    SurfaceType::Cone => Some(IntConicQuad::parab_quadric(&p, &AnaQuadric::from_cone(&s.cone()?))),
                    SurfaceType::Sphere => Some(IntConicQuad::parab_quadric(&p, &AnaQuadric::from_sphere(&s.sphere()?))),
                    _ => None,
                };
                match ana {
                    Some(a) => self.append_int_ana(c, s, &a),
                    None => {
                        let nbsu = nb_samples_u(s, uu1, uu2)?.min(40);
                        let nbsv = nb_samples_v(s, vv1, vv2)?.min(40);
                        let ph = Polyhedron::new(s, nbsu, nbsv, uu1, vv1, uu2, vv2)?;
                        let mut tool = Tool::new();
                        tool.parab_box(&p, ph.bounding());
                        for nbseg in 1..=tool.nb_segments() {
                            let pg = Polygon::with_range(c, tool.begin_param(nbseg)?, tool.end_param(nbseg)?, THE_NBSAMPLESONPARAB)?;
                            let itf = Interference::new(&pg, &ph)?;
                            self.internal_perform(c, &pg, s, &ph, &itf, uu1, vv1, uu2, vv2)?;
                        }
                        Ok(())
                    }
                }
            }
            CurveType::Hyperbola => {
                let h = c.hyperbola()?;
                let ana = match st {
                    SurfaceType::Plane => Some(IntConicQuad::hypr_pln(&h, &s.plane()?, THE_TOLERANCE_ANGULAIRE)),
                    SurfaceType::Cylinder => Some(IntConicQuad::hypr_quadric(&h, &AnaQuadric::from_cylinder(&s.cylinder()?))),
                    SurfaceType::Cone => Some(IntConicQuad::hypr_quadric(&h, &AnaQuadric::from_cone(&s.cone()?))),
                    SurfaceType::Sphere => Some(IntConicQuad::hypr_quadric(&h, &AnaQuadric::from_sphere(&s.sphere()?))),
                    _ => None,
                };
                match ana {
                    Some(a) => self.append_int_ana(c, s, &a),
                    None => {
                        let nbsu = nb_samples_u(s, uu1, uu2)?.min(40);
                        let nbsv = nb_samples_v(s, vv1, vv2)?.min(40);
                        let ph = Polyhedron::new(s, nbsu, nbsv, uu1, vv1, uu2, vv2)?;
                        let mut tool = Tool::new();
                        tool.hypr_box(&h, ph.bounding());
                        for nbseg in 1..=tool.nb_segments() {
                            let pg = Polygon::with_range(c, tool.begin_param(nbseg)?, tool.end_param(nbseg)?, THE_NBSAMPLESONHYPR)?;
                            let itf = Interference::new(&pg, &ph)?;
                            self.internal_perform(c, &pg, s, &ph, &itf, uu1, vv1, uu2, vv2)?;
                        }
                        Ok(())
                    }
                }
            }
            _ => {
                if !quadric {
                    let nbi = c.nb_intervals(Shape::C2)?;
                    if nbi > 1 {
                        let tw = c.intervals(Shape::C2)?;
                        let ph = if st != SurfaceType::BSplineSurface {
                            let nbsu = nb_samples_u(s, uu1, uu2)?.min(40);
                            let nbsv = nb_samples_v(s, vv1, vv2)?.min(40);
                            Polyhedron::new(s, nbsu, nbsv, uu1, vv1, uu2, vv2)?
                        } else {
                            let (up, vp) = bspl_sample_pnts(s, uu1, uu2, vv1, vv2, 0.1, 10, 10)?;
                            Polyhedron::with_params(s, &up, &vp)?
                        };
                        let mut grid: Option<BoundSortBox> = None;
                        for i in 0..nbi as usize {
                            let pars = sample_pars(c, tw[i], tw[i + 1], 0.1, 10)?;
                            let pg = Polygon::with_params(c, &pars)?;
                            if pg.bounding().is_out(ph.bounding()) {
                                continue;
                            }
                            let bsb = match &grid {
                                Some(g) => g,
                                None => {
                                    grid = Some(BoundSortBox::new(ph.bounding(), ph.components_bounding())?);
                                    grid.as_ref().expect("just built")
                                }
                            };
                            let itf = Interference::new_with_cached_grid(&pg, &ph, bsb)?;
                            self.internal_perform(c, &pg, s, &ph, &itf, uu1, vv1, uu2, vv2)?;
                        }
                    } else {
                        let pars = sample_pars(c, c.first_parameter(), c.last_parameter(), 0.1, 10)?;
                        let pg = Polygon::with_params(c, &pars)?;
                        self.polygon_bounds(c, &pg, s, uu1, vv1, uu2, vv2)?;
                    }
                    Ok(())
                } else {
                    self.curve_quadric(c, s)
                }
            }
        }
    }

    /// InternalPerformCurveQuadric (PerformCurveQuadric)
    fn curve_quadric<C: Curve + ?Sized>(&mut self, c: &C, s: &SurfaceAdaptor) -> Result<()> {
        let q = QuadCurvExact::new(s, c)?;
        let mut pts = Vec::new();
        if q.is_done() {
            for &w in &q.pnts {
                let (u, v) = params_on_quadric(s, &c.value(w)?)?;
                if let Some(p) = compute_append_point(c, w, s, u, v)? {
                    pts.push(p);
                }
            }
        }
        for p in pts {
            self.append(p);
        }
        Ok(())
    }

    /// InternalPerform(curve, polygon, surface, U1, V1, U2, V2): InternalPerformPolygonBounds.
    fn polygon_bounds<C: Curve + ?Sized>(
        &mut self,
        c: &C,
        pg: &Polygon,
        s: &SurfaceAdaptor,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
    ) -> Result<()> {
        let st = s.get_type()?;
        if !matches!(st, SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere) {
            if st != SurfaceType::BSplineSurface {
                let nbsu = nb_samples_u(s, u1, u2)?.min(40);
                let nbsv = nb_samples_v(s, v1, v2)?.min(40);
                let ph = Polyhedron::new(s, nbsu, nbsv, u1, v1, u2, v2)?;
                let itf = Interference::new(pg, &ph)?;
                self.internal_perform(c, pg, s, &ph, &itf, u1, v1, u2, v2)
            } else {
                let (up, vp) = bspl_sample_pnts(s, u1, u2, v1, v2, 0.1, 10, 10)?;
                let ph = Polyhedron::with_params(s, &up, &vp)?;
                let itf = Interference::new(pg, &ph)?;
                self.internal_perform(c, pg, s, &ph, &itf, u1, v1, u2, v2)
            }
        } else {
            self.curve_quadric(c, s)
        }
    }

    /// AppendIntAna (ProcessIntAna)
    fn append_int_ana<C: Curve + ?Sized>(&mut self, c: &C, s: &SurfaceAdaptor, ana: &IntConicQuad) -> Result<()> {
        if !ana.is_done() {
            return Ok(());
        }
        if ana.is_in_quadric()? || ana.is_parallel()? {
            self.parallel = true;
            return Ok(());
        }
        let mut pts = Vec::new();
        for i in 1..=ana.nb_points()? {
            let p = *ana.point(i)?;
            let w = ana.param_on_conic(i)?;
            let (u, v) = params_on_quadric(s, &p)?;
            if let Some(pt) = compute_append_point(c, w, s, u, v)? {
                pts.push(pt);
            }
        }
        for p in pts {
            self.append(p);
        }
        Ok(())
    }

    /// PerformConicSurf(Line, ...): PerformConicSurfLine.
    fn conic_line<C: Curve + ?Sized>(
        &mut self,
        line: &Lin,
        c: &C,
        s: &SurfaceAdaptor,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
    ) -> Result<()> {
        let st = s.get_type()?;
        let mut ana_done = true;
        match st {
            SurfaceType::Plane => {
                let a = IntConicQuad::lin_pln(line, &s.plane()?, THE_TOLERANCE_ANGULAIRE, 0.0, 0.0);
                self.append_int_ana(c, s, &a)?;
            }
            SurfaceType::Cylinder => {
                let a = IntConicQuad::lin_quadric(line, &AnaQuadric::from_cylinder(&s.cylinder()?));
                self.append_int_ana(c, s, &a)?;
            }
            SurfaceType::Sphere => {
                let a = IntConicQuad::lin_quadric(line, &AnaQuadric::from_sphere(&s.sphere()?));
                self.append_int_ana(c, s, &a)?;
            }
            SurfaceType::Torus => {
                let it = IntLinTorus::new(line, &s.torus()?);
                if it.is_done() {
                    let mut pts = Vec::new();
                    for i in 1..=it.nb_points()? {
                        let w = it.param_on_line(i)?;
                        let (fi, theta) = it.param_on_torus(i)?;
                        if let Some(p) = compute_append_point(c, w, s, fi, theta)? {
                            pts.push(p);
                        }
                    }
                    for p in pts {
                        self.append(p);
                    }
                } else {
                    ana_done = false;
                }
            }
            SurfaceType::Cone => {
                let correction = 1.0e5 * precision::angular();
                let cn = s.cone()?;
                if cn.semi_angle().abs() < std::f64::consts::PI / 2.0 - correction {
                    let a = IntConicQuad::lin_quadric(line, &AnaQuadric::from_cone(&cn));
                    self.append_int_ana(c, s, &a)?;
                } else {
                    ana_done = false;
                }
            }
            _ => ana_done = false,
        }
        if ana_done {
            return Ok(());
        }
        let mut nbsu = nb_samples_u(s, u1, u2)?;
        let mut nbsv = nb_samples_v(s, v1, v2)?;
        if nbsu < 1 {
            nbsu = 1;
        }
        if nbsv < 1 {
            nbsv = 1;
        }
        let inf = |x: f64| precision::is_infinite(x);
        let (mut u1n, mut u2n, mut v1n, mut v2n) = (u1, u2, v1, v2);
        if inf(u1) || inf(u2) || inf(v1) || inf(v2) {
            match st {
                SurfaceType::SurfaceOfExtrusion => return Err(Error::NotImplemented("IntCurveSurface: EstLimForInfExtr")),
                SurfaceType::SurfaceOfRevolution => return Err(Error::NotImplemented("IntCurveSurface: EstLimForInfRevl")),
                SurfaceType::OffsetSurface => return Err(Error::NotImplemented("IntCurveSurface: EstLimForInfOffs")),
                _ => {
                    u1n = u1n.max(-1.0e10);
                    u2n = u2n.min(1.0e10);
                    v1n = v1n.max(-1.0e10);
                    v2n = v2n.min(1.0e10);
                }
            }
        }
        if nbsu < 20 {
            nbsu = 20;
        }
        if nbsv < 20 {
            nbsv = 20;
        }
        let ph = Polyhedron::new(s, nbsu, nbsv, u1n, v1n, u2n, v2n)?;
        let mut tool = Tool::new();
        tool.lin_box(line, ph.bounding());
        for nbseg in 1..=tool.nb_segments() {
            let mut pinf = tool.begin_param(nbseg)?;
            let mut psup = tool.end_param(nbseg)?;
            if (psup - pinf) < 1e-10 {
                pinf -= 1e-10;
                psup += 1e-10;
            }
            let pg = Polygon::with_range(c, pinf, psup, 2)?;
            let itf = Interference::new(&pg, &ph)?;
            self.internal_perform(c, &pg, s, &ph, &itf, u1n, v1n, u2n, v2n)?;
        }
        Ok(())
    }
}

// ------------------------------------------------------------------------------------------ GeomAPI_IntCS

/// GeomAPI_IntCS: HInter::Perform on a GeomAdaptor curve and surface, with its accessors.
pub struct IntCS {
    pub inter: HInter,
}

impl IntCS {
    /// GeomAPI_IntCS(C, S)
    pub fn new<C: Curve + ?Sized>(c: &C, s: &SurfaceAdaptor) -> Result<IntCS> {
        Ok(IntCS { inter: HInter::perform(c, s)? })
    }
    pub fn is_done(&self) -> bool {
        self.inter.done
    }
    pub fn nb_points(&self) -> Result<usize> {
        if !self.inter.done {
            return Err(Error::NotDone("GeomAPI_IntCS::NbPoints"));
        }
        self.inter.nb_points()
    }
    /// Point(Index)
    pub fn point(&self, i: usize) -> Result<Pnt> {
        self.check(i)?;
        Ok(self.inter.points[i - 1].p)
    }
    /// Parameters(Index) -> (U, V, W)
    pub fn parameters(&self, i: usize) -> Result<(f64, f64, f64)> {
        self.check(i)?;
        let p = &self.inter.points[i - 1];
        Ok((p.u, p.v, p.w))
    }
    pub fn nb_segments(&self) -> Result<usize> {
        if !self.inter.done {
            return Err(Error::NotDone("GeomAPI_IntCS::NbSegments"));
        }
        Ok(0)
    }
    fn check(&self, i: usize) -> Result<()> {
        if !self.inter.done {
            return Err(Error::NotDone("GeomAPI_IntCS"));
        }
        if i < 1 || i > self.inter.points.len() {
            return Err(Error::OutOfRange("GeomAPI_IntCS::Point"));
        }
        Ok(())
    }
}
