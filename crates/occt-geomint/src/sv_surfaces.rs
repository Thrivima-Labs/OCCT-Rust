//! ApproxInt_SvSurfaces and its two GeomInt instantiations: GeomInt_ThePrmPrmSvSurfacesOfWLApprox
//! (ApproxInt_PrmPrmSvSurfaces.gxx: two parametric surfaces, a point and tangent from IntImp_Int2S) and
//! GeomInt_TheImpPrmSvSurfacesOfWLApprox (ApproxInt_ImpPrmSvSurfaces.gxx: a quadric and a parametric surface,
//! from IntImp_ZerImpFunc and math_FunctionSetRoot).
//!
//! Both keep a two-entry cache keyed on the exact parameters (OCCT's `MyParOnS1/2` and the `bis` copy), so the
//! MultiLines that share one object see each other's results: the approximation shares it through
//! `Rc<RefCell<..>>`, as OCCT shares the raw pointer.

use crate::error::Result;
use occt_gp::precision;
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};
use occt_intss::adaptor::Surface;
use occt_intss::intimp::{eval, Int2S};
use occt_intss::intpatch::surf_function::SurfFunction;
use occt_intss::intsurf::quadric::Quadric;
use occt_intss::intsurf::PntOn2S;
use occt_geom::SurfaceType;
use occt_math::{FunctionSetRoot, Vector};
use std::cell::RefCell;
use std::f64::consts::PI;
use std::rc::Rc;

const TOLTANGENCY: f64 = 0.0000000001;

/// The output arguments of Compute (P, Tg, Tguv1, Tguv2): left as the caller gave them on the paths that do not
/// set them.
#[derive(Clone, Copy, Debug, Default)]
pub struct SvOut {
    pub p: Pnt,
    pub tg: Vec3,
    pub tguv1: Vec2d,
    pub tguv2: Vec2d,
}

/// The cached state shared by both kinds.
#[derive(Clone, Debug, Default)]
struct Cache {
    pnt: Pnt,
    par_on_s1: Pnt2d,
    par_on_s2: Pnt2d,
    tg: Vec3,
    tguv1: Vec2d,
    tguv2: Vec2d,
    is_tangent: bool,
    has_been_computed: bool,
    pntbis: Pnt,
    par_on_s1bis: Pnt2d,
    par_on_s2bis: Pnt2d,
    tgbis: Vec3,
    tguv1bis: Vec2d,
    tguv2bis: Vec2d,
    is_tangentbis: bool,
    has_been_computedbis: bool,
}

impl Cache {
    /// The cache lookup at the head of both Compute: Some(result) on a hit.
    fn lookup(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) -> Option<bool> {
        if self.has_been_computed {
            if self.par_on_s1.x() == u1 && self.par_on_s1.y() == v1 && self.par_on_s2.x() == u2 && self.par_on_s2.y() == v2 {
                return Some(self.is_tangent);
            } else if !self.has_been_computedbis {
                self.tgbis = self.tg;
                self.tguv1bis = self.tguv1;
                self.tguv2bis = self.tguv2;
                self.pntbis = self.pnt;
                self.par_on_s1bis = self.par_on_s1;
                self.par_on_s2bis = self.par_on_s2;
                self.is_tangentbis = self.is_tangent;
                self.has_been_computedbis = self.has_been_computed;
            }
        }
        if self.has_been_computedbis
            && self.par_on_s1bis.x() == u1
            && self.par_on_s1bis.y() == v1
            && self.par_on_s2bis.x() == u2
            && self.par_on_s2bis.y() == v2
        {
            std::mem::swap(&mut self.tg, &mut self.tgbis);
            std::mem::swap(&mut self.tguv1, &mut self.tguv1bis);
            std::mem::swap(&mut self.tguv2, &mut self.tguv2bis);
            std::mem::swap(&mut self.pnt, &mut self.pntbis);
            std::mem::swap(&mut self.par_on_s1, &mut self.par_on_s1bis);
            std::mem::swap(&mut self.par_on_s2, &mut self.par_on_s2bis);
            std::mem::swap(&mut self.is_tangent, &mut self.is_tangentbis);
            return Some(self.is_tangent);
        }
        None
    }
    fn fail(&mut self) -> bool {
        self.is_tangent = false;
        self.has_been_computed = false;
        self.has_been_computedbis = false;
        false
    }
}

/// gp_Vec::Normalize with No_Exception (the check on a null vector is compiled out).
#[inline]
fn normalize_nc(v: &mut Vec3) {
    let d = v.magnitude();
    v.divide(d);
}

// ------------------------------------------------------------------------------------------------------------
// PrmPrm
// ------------------------------------------------------------------------------------------------------------

/// GeomInt_ThePrmPrmSvSurfacesOfWLApprox
pub struct PrmPrmSvSurfaces<'a> {
    c: Cache,
    int2s: Int2S<'a>,
    s1: &'a Surface,
    s2: &'a Surface,
}

impl<'a> PrmPrmSvSurfaces<'a> {
    pub fn new(s1: &'a Surface, s2: &'a Surface) -> Result<Self> {
        Ok(PrmPrmSvSurfaces { c: Cache::default(), int2s: Int2S::new(s1, s2, TOLTANGENCY)?, s1, s2 })
    }

    fn compute(&mut self, uv: &mut [f64; 4], out: &mut SvOut) -> Result<bool> {
        let (tu1, tv1, tu2, tv2) = (uv[0], uv[1], uv[2], uv[3]);
        if let Some(r) = self.c.lookup(uv[0], uv[1], uv[2], uv[3]) {
            return Ok(r);
        }
        self.c.is_tangent = true;
        let param = *uv;
        let mut rsnld = self.int2s.new_solver();
        self.int2s.perform(&param, &mut rsnld)?;
        if !self.int2s.is_done() {
            self.c.has_been_computed = false;
            self.c.has_been_computedbis = false;
            return Ok(false);
        }
        if self.int2s.is_empty() {
            return Ok(self.c.fail());
        }
        self.c.has_been_computed = true;
        let pt = *self.int2s.point()?;
        out.p = *pt.value();
        self.c.pnt = out.p;
        let (a, b, c, d) = pt.parameters();
        *uv = [a, b, c, d];
        self.c.par_on_s1 = Pnt2d::new(tu1, tv1);
        self.c.par_on_s2 = Pnt2d::new(tu2, tv2);
        if self.int2s.is_tangent()? {
            return Ok(self.c.fail());
        }
        out.tg = Vec3::from_dir(&self.int2s.direction()?);
        self.c.tg = out.tg;
        out.tguv1 = Vec2d::from_dir(&self.int2s.direction_on_s1()?);
        self.c.tguv1 = out.tguv1;
        out.tguv2 = Vec2d::from_dir(&self.int2s.direction_on_s2()?);
        self.c.tguv2 = out.tguv2;
        normalize_nc(&mut out.tg);
        self.c.tg = out.tg;
        let tg = out.tg;
        for (k, s, u, v) in [(1, self.s1, uv[0], uv[1]), (2, self.s2, uv[2], uv[3])] {
            let r = eval::d1(s, u, v)?;
            let (tu, tv) = (r.d1u, r.d1v);
            let tutu = tu.dot(&tu);
            let tvtv = tv.dot(&tv);
            let tutv = tu.dot(&tv);
            let tgtu = tg.dot(&tu);
            let tgtv = tg.dot(&tv);
            let dis = tutu * tvtv - tutv * tutv;
            if dis.abs() < precision::angular() {
                return Ok(self.c.fail());
            }
            let du = (tgtu * tvtv - tgtv * tutv) / dis;
            let dv = (tgtv * tutu - tgtu * tutv) / dis;
            if k == 1 {
                out.tguv1.set_coord(du, dv);
                self.c.tguv1 = out.tguv1;
            } else {
                out.tguv2.set_coord(du, dv);
                self.c.tguv2 = out.tguv2;
            }
        }
        Ok(true)
    }
}

// ------------------------------------------------------------------------------------------------------------
// ImpPrm
// ------------------------------------------------------------------------------------------------------------

fn is_singular(du: &Vec3, dv: &Vec3, sq_lin_tol: f64, ang_tol: f64) -> bool {
    let (mut adu, mut adv) = (*du, *dv);
    let sq_du = adu.square_magnitude();
    let sq_dv = adv.square_magnitude();
    if sq_du < sq_lin_tol {
        return true;
    }
    adu.divide(sq_du.sqrt());
    if sq_dv < sq_lin_tol {
        return true;
    }
    adv.divide(sq_dv.sqrt());
    adu.crossed(&adv).square_magnitude() < ang_tol * ang_tol
}

fn singular_processing(du: &Vec3, dv: &Vec3, to_3d: bool, lin_tol: f64, ang_tol: f64, tg3d: &mut Vec3, tg2d: &mut Vec2d) -> bool {
    let sq_tan = tg3d.square_magnitude();
    let sq_du = du.square_magnitude();
    let sq_dv = dv.square_magnitude();
    if sq_du < lin_tol && sq_dv < lin_tol {
        return false;
    }
    if sq_du < lin_tol {
        if to_3d {
            let norm = sq_dv.sqrt();
            *tg3d = dv.divided(norm);
            tg2d.set_coord(0.0, 1.0 / norm);
        } else if dv.crossed(tg3d).square_magnitude() < ang_tol * ang_tol * sq_dv * sq_tan {
            let dp = tg3d.dot(dv);
            tg2d.set_coord(0.0, (sq_tan / sq_dv).sqrt().copysign(dp));
        } else {
            return false;
        }
        return true;
    }
    if sq_dv < lin_tol {
        if to_3d {
            let norm = sq_du.sqrt();
            *tg3d = du.divided(norm);
            tg2d.set_coord(1.0 / norm, 0.0);
        } else if du.crossed(tg3d).square_magnitude() < ang_tol * ang_tol * sq_du * sq_tan {
            let dp = tg3d.dot(du);
            tg2d.set_coord((sq_tan / sq_du).sqrt().copysign(dp), 0.0);
        } else {
            return false;
        }
        return true;
    }
    let len_u = sq_du.sqrt();
    let len_v = sq_dv.sqrt();
    let len_sum = len_u + len_v;
    let sign = if dv.dot(du) > 0.0 { 1.0 } else { -1.0 };
    if to_3d {
        if sign > 0.0 {
            tg2d.set_coord(1.0 / len_sum, 1.0 / len_sum);
        } else {
            tg2d.set_coord(1.0 / len_sum, -1.0 / len_sum);
        }
        *tg3d = du.multiplied(tg2d.x()).added(&dv.multiplied(tg2d.y()));
    } else if du.crossed(tg3d).square_magnitude() < ang_tol * ang_tol * sq_du * sq_tan {
        let dp = tg3d.dot(du);
        let len_tg = sq_tan.sqrt().copysign(dp);
        if sign > 0.0 {
            tg2d.set_coord(len_tg / len_sum, len_tg / len_sum);
        } else {
            tg2d.set_coord(len_tg / len_sum, -len_tg / len_sum);
        }
    } else {
        return false;
    }
    true
}

fn non_singular_processing(du: &Vec3, dv: &Vec3, tg3d: &Vec3, lin_tol: f64, ang_tol: f64, tg2d: &mut Vec2d) -> bool {
    let normal = du.crossed(dv);
    let sq_magn = normal.square_magnitude();
    if is_singular(du, dv, lin_tol, ang_tol) {
        let mut tg = *tg3d;
        return singular_processing(du, dv, false, lin_tol, ang_tol, &mut tg, tg2d);
    }
    let tgu = tg3d.crossed(du);
    let tgv = tg3d.crossed(dv);
    let delta_u = tgv.square_magnitude() / sq_magn;
    let delta_v = tgu.square_magnitude() / sq_magn;
    tg2d.set_coord(delta_u.sqrt().copysign(tgv.dot(&normal)), -(delta_v.sqrt().copysign(tgu.dot(&normal))));
    true
}

/// GeomInt_TheImpPrmSvSurfacesOfWLApprox
pub struct ImpPrmSvSurfaces<'a> {
    c: Cache,
    implicit_first: bool,
    func: SurfFunction<'a>,
    psurf: &'a Surface,
    quad: Quadric,
    use_solver: bool,
}

impl<'a> ImpPrmSvSurfaces<'a> {
    /// ApproxInt_ImpPrmSvSurfaces(ISurf, PSurf) when `implicit_first`, (PSurf, ISurf) otherwise.
    pub fn new(quad: &Quadric, psurf: &'a Surface, implicit_first: bool) -> Self {
        ImpPrmSvSurfaces {
            c: Cache::default(),
            implicit_first,
            func: SurfFunction::with_surface(psurf, quad),
            psurf,
            quad: *quad,
            use_solver: true,
        }
    }

    pub fn set_use_solver(&mut self, b: bool) {
        self.use_solver = b;
    }

    #[allow(clippy::too_many_arguments)]
    fn fill_initial(&self, u1: f64, v1: f64, u2: f64, v2: f64, binfu: f64, bsupu: f64, binfv: f64, bsupv: f64) -> Result<Option<([f64; 2], f64, f64)>> {
        let ps = self.psurf;
        let mut tr_u = 0.0;
        let mut tr_v = 0.0;
        let (u, v) = if self.implicit_first { (u2, v2) } else { (u1, v1) };
        if u < binfu - 0.0000000001 {
            if ps.is_u_periodic()? {
                let d = ps.u_period()?;
                if !(d > 0.0 && d.is_finite() && u.is_finite() && binfu.is_finite()) {
                    return Ok(None);
                }
                if binfu - u > 16.0 * d {
                    tr_u = ((binfu - u) / d).floor() * d;
                }
                for _ in 0..32 {
                    tr_u += d;
                    if u + tr_u >= binfu {
                        break;
                    }
                }
            } else {
                return Ok(None);
            }
        } else if u > bsupu + 0.0000000001 {
            if ps.is_u_periodic()? {
                let d = ps.u_period()?;
                if !(d > 0.0 && d.is_finite() && u.is_finite() && bsupu.is_finite()) {
                    return Ok(None);
                }
                if u - bsupu > 16.0 * d {
                    tr_u = -((u - bsupu) / d).floor() * d;
                }
                for _ in 0..32 {
                    tr_u -= d;
                    if u + tr_u <= bsupu {
                        break;
                    }
                }
            } else {
                return Ok(None);
            }
        }
        if v < binfv - 0.0000000001 {
            if ps.is_v_periodic()? {
                let d = ps.v_period()?;
                if !(d > 0.0 && d.is_finite() && v.is_finite() && binfv.is_finite()) {
                    return Ok(None);
                }
                if binfv - v > 16.0 * d {
                    tr_v = ((binfv - v) / d).floor() * d;
                }
                for _ in 0..32 {
                    tr_v += d;
                    if v + tr_v >= binfv {
                        break;
                    }
                }
            } else {
                return Ok(None);
            }
        } else if v > bsupv + 0.0000000001 {
            if ps.is_v_periodic()? {
                let d = ps.v_period()?;
                if !(d > 0.0 && d.is_finite() && v.is_finite() && bsupv.is_finite()) {
                    return Ok(None);
                }
                if v - bsupv > 16.0 * d {
                    tr_v = -((v - bsupv) / d).floor() * d;
                }
                for _ in 0..32 {
                    tr_v -= d;
                    if v + tr_v <= bsupv {
                        break;
                    }
                }
            } else {
                return Ok(None);
            }
        }
        let mut x = [u + tr_u, v + tr_v];
        if self.use_solver {
            let du = precision::confusion().max(ps.u_resolution(precision::confusion())?);
            let dv = precision::confusion().max(ps.v_resolution(precision::confusion())?);
            if x[0] - 0.0000000001 <= binfu {
                x[0] += du;
            }
            if x[0] + 0.0000000001 >= bsupu {
                x[0] -= du;
            }
            if x[1] - 0.0000000001 <= binfv {
                x[1] += dv;
            }
            if x[1] + 0.0000000001 >= bsupv {
                x[1] -= dv;
            }
        }
        Ok(Some((x, tr_u, tr_v)))
    }

    fn bounds(&self) -> (f64, f64, f64, f64) {
        let ps = self.psurf;
        (ps.first_u_parameter(), ps.last_u_parameter(), ps.first_v_parameter(), ps.last_v_parameter())
    }

    /// The bounded solve from `x`: Some(root) when done.
    fn solve(&mut self, x: [f64; 2], binfu: f64, bsupu: f64, binfv: f64, bsupv: f64) -> Result<Option<[f64; 2]>> {
        let tol = Vector::from_slice(1, &[1.0e-8, 1.0e-8]);
        let mut rsnld = FunctionSetRoot::new(&self.func, 100);
        rsnld.set_tolerance(&tol);
        let start = Vector::from_slice(1, &x);
        let inf = Vector::from_slice(1, &[binfu, binfv]);
        let sup = Vector::from_slice(1, &[bsupu, bsupv]);
        rsnld.perform_bounded(&mut self.func, &start, &inf, &sup, false);
        if let Some(e) = self.func.take_error() {
            return Err(e.into());
        }
        if rsnld.is_done() {
            let r = rsnld.root()?;
            Ok(Some([r[1], r[2]]))
        } else {
            Ok(None)
        }
    }

    fn compute(&mut self, uv: &mut [f64; 4], out: &mut SvOut) -> Result<bool> {
        let null_value = precision::approximation() * precision::approximation();
        let ang_tol = precision::angular();
        let (tu1, tv1, tu2, tv2) = (uv[0], uv[1], uv[2], uv[3]);
        if let Some(r) = self.c.lookup(uv[0], uv[1], uv[2], uv[3]) {
            return Ok(r);
        }
        let (binfu, bsupu, binfv, bsupv) = self.bounds();
        let Some((mut x, tr_u, tr_v)) = self.fill_initial(uv[0], uv[1], uv[2], uv[3], binfu, bsupu, binfv, bsupv)? else {
            self.c.is_tangentbis = false;
            return Ok(self.c.fail());
        };
        let mut done = false;
        let (pour_u, pour_v) = (x[0], x[1]);
        if self.use_solver {
            if let Some(r) = self.solve(x, binfu, bsupu, binfv, bsupv)? {
                done = true;
                x = r;
            }
        }
        if !(done || !self.use_solver) {
            return Ok(self.c.fail());
        }
        self.c.has_been_computed = true;
        let dist_u = (pour_u - x[0]).abs();
        let dist_v = (pour_v - x[1]).abs();
        out.p = eval::value(self.psurf, x[0], x[1])?;
        self.c.pnt = out.p;
        if !(dist_v <= 0.001 && dist_u <= 0.001) {
            return Ok(self.c.fail());
        }
        let not_plane = self.quad.type_quadric() != SurfaceType::Plane;
        let (d1u_prm, d1v_prm, d1u_quad, d1v_quad);
        if self.implicit_first {
            uv[2] = x[0] - tr_u;
            uv[3] = x[1] - tr_v;
            if not_plane {
                uv[0] = wrap_near_pi(uv[0], tu1);
            }
            self.c.par_on_s1 = Pnt2d::new(tu1, tv1);
            self.c.par_on_s2 = Pnt2d::new(tu2, tv2);
            let r = eval::d1(self.psurf, x[0], x[1])?;
            out.p = r.p;
            d1u_prm = r.d1u;
            d1v_prm = r.d1v;
            let (p2, a, b) = self.quad.d1(uv[0], uv[1]);
            d1u_quad = a;
            d1v_quad = b;
            out.p.bary_center(1.0, &p2, 1.0);
        } else {
            uv[0] = x[0] - tr_u;
            uv[1] = x[1] - tr_v;
            if not_plane {
                uv[2] = wrap_near_pi(uv[2], tu2);
            }
            self.c.par_on_s1 = Pnt2d::new(tu1, tv1);
            // OCCT stores (tu2, tu2) here: the cache then only hits when v2 == u2.
            self.c.par_on_s2 = Pnt2d::new(tu2, tu2);
            let r = eval::d1(self.psurf, x[0], x[1])?;
            out.p = r.p;
            d1u_prm = r.d1u;
            d1v_prm = r.d1v;
            let (p2, a, b) = self.quad.d1(uv[2], uv[3]);
            d1u_quad = a;
            d1v_quad = b;
            out.p.bary_center(1.0, &p2, 1.0);
        }
        self.c.pnt = out.p;
        let mut normal_prm = d1u_prm.crossed(&d1v_prm);
        let mut normal_imp = self.quad.normale(&self.c.pnt)?;
        let sq_prm = normal_prm.square_magnitude();
        let sq_imp = normal_imp.square_magnitude();
        let (mut prm_sing, mut imp_sing) = (false, false);
        let implicit_first = self.implicit_first;
        // aQuadTg / aPrmTg: references to Tguv1 / Tguv2 by which surface is the quadric.
        macro_rules! quad_tg {
            () => {
                if implicit_first {
                    &mut out.tguv1
                } else {
                    &mut out.tguv2
                }
            };
        }
        macro_rules! prm_tg {
            () => {
                if implicit_first {
                    &mut out.tguv2
                } else {
                    &mut out.tguv1
                }
            };
        }
        if is_singular(&d1u_prm, &d1v_prm, null_value, ang_tol) {
            prm_sing = true;
            let mut tg = out.tg;
            let ok = singular_processing(&d1u_prm, &d1v_prm, true, null_value, ang_tol, &mut tg, prm_tg!());
            out.tg = tg;
            if !ok {
                return Ok(self.c.fail());
            }
            self.c.tg = out.tg;
        } else {
            normal_prm.divide(sq_prm.sqrt());
        }
        if sq_imp < null_value {
            imp_sing = true;
            let mut tg = out.tg;
            let ok = singular_processing(&d1u_quad, &d1v_quad, !prm_sing, null_value, ang_tol, &mut tg, quad_tg!());
            out.tg = tg;
            if !ok {
                return Ok(self.c.fail());
            }
            self.c.tg = out.tg;
        } else {
            normal_imp.divide(sq_imp.sqrt());
        }
        if imp_sing && prm_sing {
            self.c.tguv1 = out.tguv1;
            self.c.tguv2 = out.tguv2;
            self.c.is_tangent = true;
            return Ok(true);
        } else if !(imp_sing || prm_sing) {
            out.tg = normal_imp.crossed(&normal_prm);
        }
        let sq_tg = out.tg.square_magnitude();
        if sq_tg < null_value {
            return Ok(self.c.fail());
        }
        out.tg.divide(sq_tg.sqrt());
        self.c.tg = out.tg;
        let tg = out.tg;
        if !prm_sing && !non_singular_processing(&d1u_prm, &d1v_prm, &tg, null_value, ang_tol, prm_tg!()) {
            return Ok(self.c.fail());
        }
        if !imp_sing && !non_singular_processing(&d1u_quad, &d1v_quad, &tg, null_value, ang_tol, quad_tg!()) {
            return Ok(self.c.fail());
        }
        self.c.tguv1 = out.tguv1;
        self.c.tguv2 = out.tguv2;
        self.c.is_tangent = true;
        Ok(true)
    }

    fn seek_point(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) -> Result<Option<PntOn2S>> {
        let (binfu, bsupu, binfv, bsupv) = self.bounds();
        let Some((x, tr_u, tr_v)) = self.fill_initial(u1, v1, u2, v2, binfu, bsupu, binfv, bsupv)? else {
            return Ok(None);
        };
        let Some(x) = self.solve(x, binfu, bsupu, binfv, bsupv)? else {
            return Ok(None);
        };
        self.c.has_been_computed = true;
        self.c.pnt = eval::value(self.psurf, x[0], x[1])?;
        let not_plane = self.quad.type_quadric() != SurfaceType::Plane;
        let (nu1, nv1, nu2, nv2);
        if self.implicit_first {
            nu2 = x[0] - tr_u;
            nv2 = x[1] - tr_v;
            let (mut a, b) = self.quad.parameters(&self.c.pnt);
            if not_plane {
                a = wrap_near_pi(a, u1);
            }
            nu1 = a;
            nv1 = b;
        } else {
            nu1 = x[0] - tr_u;
            nv1 = x[1] - tr_v;
            let (mut a, b) = self.quad.parameters(&self.c.pnt);
            if not_plane {
                a = wrap_near_pi(a, u2);
            }
            nu2 = a;
            nv2 = b;
        }
        let mut p = PntOn2S::new();
        p.set_value(&self.c.pnt, nu1, nv1, nu2, nv2);
        Ok(Some(p))
    }
}

// ------------------------------------------------------------------------------------------------------------
// The common interface
// ------------------------------------------------------------------------------------------------------------

/// Shift `val` by integer multiples of `2*PI` so `|val - ref_val| <= PI`,
/// preserving exact single-step arithmetic for small shifts while remaining O(1)
/// and bounded for huge or non-finite inputs.
fn wrap_near_pi(mut val: f64, ref_val: f64) -> f64 {
    if !val.is_finite() || !ref_val.is_finite() {
        return val;
    }
    let two_pi = PI + PI;
    let diff = val - ref_val;
    if diff.abs() > 16.0 * two_pi {
        let k = (diff / two_pi).round();
        val -= k * two_pi;
    }
    for _ in 0..32 {
        if val - ref_val > PI {
            val -= two_pi;
        } else if ref_val - val > PI {
            val += two_pi;
        } else {
            break;
        }
    }
    val
}

/// ApproxInt_SvSurfaces: one of the two instantiations.
pub enum SvSurfaces<'a> {
    ImpPrm(ImpPrmSvSurfaces<'a>),
    PrmPrm(PrmPrmSvSurfaces<'a>),
}

/// The handle the MultiLines share.
pub type SvRef<'a> = Rc<RefCell<SvSurfaces<'a>>>;

impl<'a> SvSurfaces<'a> {
    fn cache(&self) -> &Cache {
        match self {
            SvSurfaces::ImpPrm(s) => &s.c,
            SvSurfaces::PrmPrm(s) => &s.c,
        }
    }

    /// Compute(u1, v1, u2, v2, P, Tg, Tguv1, Tguv2): `uv` in and out.
    pub fn compute(&mut self, uv: &mut [f64; 4], out: &mut SvOut) -> Result<bool> {
        match self {
            SvSurfaces::ImpPrm(s) => s.compute(uv, out),
            SvSurfaces::PrmPrm(s) => s.compute(uv, out),
        }
    }

    fn compute_copy(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) -> Result<(bool, SvOut)> {
        let mut uv = [u1, v1, u2, v2];
        let mut out = SvOut::default();
        let t = self.compute(&mut uv, &mut out)?;
        Ok((t, out))
    }

    /// Pnt(u1, v1, u2, v2, P)
    pub fn pnt(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) -> Result<Pnt> {
        self.compute_copy(u1, v1, u2, v2)?;
        Ok(self.cache().pnt)
    }

    /// SeekPoint(u1, v1, u2, v2, Point)
    pub fn seek_point(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) -> Result<Option<PntOn2S>> {
        match self {
            SvSurfaces::ImpPrm(s) => s.seek_point(u1, v1, u2, v2),
            SvSurfaces::PrmPrm(s) => {
                let mut uv = [u1, v1, u2, v2];
                let mut out = SvOut::default();
                if !s.compute(&mut uv, &mut out)? {
                    return Ok(None);
                }
                let mut p = PntOn2S::new();
                p.set_value(&out.p, uv[0], uv[1], uv[2], uv[3]);
                Ok(Some(p))
            }
        }
    }

    /// Tangency(u1, v1, u2, v2, T)
    pub fn tangency(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) -> Result<(bool, Vec3)> {
        let (t, _) = self.compute_copy(u1, v1, u2, v2)?;
        Ok((t, self.cache().tg))
    }

    /// TangencyOnSurf1(u1, v1, u2, v2, T)
    pub fn tangency_on_surf1(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) -> Result<(bool, Vec2d)> {
        let (t, _) = self.compute_copy(u1, v1, u2, v2)?;
        Ok((t, self.cache().tguv1))
    }

    /// TangencyOnSurf2(u1, v1, u2, v2, T)
    pub fn tangency_on_surf2(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) -> Result<(bool, Vec2d)> {
        let (t, _) = self.compute_copy(u1, v1, u2, v2)?;
        Ok((t, self.cache().tguv2))
    }

    pub fn get_use_solver(&self) -> bool {
        match self {
            SvSurfaces::ImpPrm(s) => s.use_solver,
            SvSurfaces::PrmPrm(_) => false,
        }
    }

    pub fn set_use_solver(&mut self, b: bool) {
        // The flag lives in the ApproxInt_SvSurfaces base; only ImpPrm reads it.
        if let SvSurfaces::ImpPrm(s) = self {
            s.use_solver = b;
        }
    }
}
