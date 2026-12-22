//! Private helpers: OCCT's unchecked gp_Dir construction (what library code built with `No_Exception` computes),
//! and stand-ins for BRepAdaptor_Surface / BRepAdaptor_Curve2d (occt-brepadaptor will provide them; switch then).

use occt_geom::geom2d::HCurve2d;
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorSurface, HSurface, SurfaceType};
use occt_gp::{Cone, Cylinder, Dir, Dir2d, Pln, Pnt, Sphere, Torus, Trsf, TrsfForm, Vec3, XY, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::topods::{Edge, Face};

use crate::{Error, Result};

/// RealLast()
pub(crate) const REAL_LAST: f64 = f64::MAX;

/// gp_Dir(X, Y, Z) without the zero-norm check.
#[inline]
pub(crate) fn dir_nc(x: f64, y: f64, z: f64) -> Dir {
    let sq = x * x + y * y + z * z;
    let r = occt_gp::gp::resolution();
    if sq >= (1.0 - r) && sq <= (1.0 + r) {
        return Dir::from_xyz_unchecked(XYZ::new(x, y, z));
    }
    let d = sq.sqrt();
    Dir::from_xyz_unchecked(XYZ::new(x / d, y / d, z / d))
}

/// gp_Dir2d(X, Y) without the zero-norm check.
#[inline]
pub(crate) fn dir2d_nc(x: f64, y: f64) -> Dir2d {
    let sq = x * x + y * y;
    let r = occt_gp::gp::resolution();
    if sq >= (1.0 - r) && sq <= (1.0 + r) {
        return Dir2d::from_xy_unchecked(XY::new(x, y));
    }
    let d = sq.sqrt();
    Dir2d::from_xy_unchecked(XY::new(x / d, y / d))
}

/// BRepAdaptor_Surface (GeomAdaptor_TransformedSurface): the face's untransformed surface in a GeomAdaptor_Surface
/// (natural bounds, or BRepTools::UVBounds when `restriction`), evaluated then moved by the face location.
#[derive(Clone, Debug)]
pub struct BRepAdaptorSurface {
    pub(crate) surf: GeomAdaptorSurface,
    pub(crate) trsf: Trsf,
    pub(crate) face: Face,
}

impl BRepAdaptorSurface {
    /// BRepAdaptor_Surface(F, Restriction)
    pub fn new(f: &Face, restriction: bool) -> Result<BRepAdaptorSurface> {
        let (s, l) = bt::surface(f);
        let s: HSurface = s.ok_or(Error::NoSuchObject("BRepAdaptor_Surface: face without surface"))?;
        let surf = if restriction {
            let (umin, umax, vmin, vmax) = occt_bnd::brep_bnd_lib::uv_bounds(f)?;
            GeomAdaptorSurface::with_bounds(&s, umin, umax, vmin, vmax, 0.0, 0.0)?
        } else {
            GeomAdaptorSurface::new(&s)?
        };
        Ok(BRepAdaptorSurface { surf, trsf: *l.transformation(), face: f.clone() })
    }
    #[inline]
    pub fn face(&self) -> &Face {
        &self.face
    }
    #[inline]
    pub fn surface(&self) -> &GeomAdaptorSurface {
        &self.surf
    }
    #[inline]
    pub fn get_type(&self) -> SurfaceType {
        self.surf.get_type()
    }
    #[inline]
    pub fn u_resolution(&self, r3d: f64) -> f64 {
        self.surf.u_resolution(r3d)
    }
    #[inline]
    pub fn v_resolution(&self, r3d: f64) -> f64 {
        self.surf.v_resolution(r3d)
    }
    #[inline]
    pub fn is_u_periodic(&self) -> bool {
        self.surf.is_u_periodic()
    }
    #[inline]
    pub fn is_v_periodic(&self) -> bool {
        self.surf.is_v_periodic()
    }
    pub fn u_period(&self) -> Result<f64> {
        Ok(self.surf.u_period()?)
    }
    pub fn v_period(&self) -> Result<f64> {
        Ok(self.surf.v_period()?)
    }
    #[inline]
    pub fn first_u_parameter(&self) -> f64 {
        self.surf.first_u_parameter()
    }
    #[inline]
    pub fn last_u_parameter(&self) -> f64 {
        self.surf.last_u_parameter()
    }
    #[inline]
    pub fn first_v_parameter(&self) -> f64 {
        self.surf.first_v_parameter()
    }
    #[inline]
    pub fn last_v_parameter(&self) -> f64 {
        self.surf.last_v_parameter()
    }
    #[inline]
    fn identity(&self) -> bool {
        self.trsf.form() == TrsfForm::Identity
    }
    pub fn value(&self, u: f64, v: f64) -> Result<Pnt> {
        let p = self.surf.d0(u, v)?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    /// D1: (P, D1U, D1V).
    pub fn d1(&self, u: f64, v: f64) -> Result<(Pnt, Vec3, Vec3)> {
        let r = self.surf.d1(u, v)?;
        if self.identity() {
            return Ok((r.p, r.d1u, r.d1v));
        }
        Ok((r.p.transformed(&self.trsf), r.d1u.transformed(&self.trsf), r.d1v.transformed(&self.trsf)))
    }
    pub fn plane(&self) -> Result<Pln> {
        let p = self.surf.plane()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    pub fn cylinder(&self) -> Result<Cylinder> {
        let p = self.surf.cylinder()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    pub fn cone(&self) -> Result<Cone> {
        let p = self.surf.cone()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    pub fn sphere(&self) -> Result<Sphere> {
        let p = self.surf.sphere()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    /// GeomAdaptor_TransformedSurface::transformedAdaptor(): the surface moved by the location (elementary surfaces
    /// through their gp form), on the same bounds.
    pub fn transformed_adaptor(&self) -> Result<GeomAdaptorSurface> {
        if self.identity() {
            return Ok(self.surf.clone());
        }
        use occt_geom::{ConicalSurface, CylindricalSurface, Plane, SphericalSurface, Surface, ToroidalSurface};
        let t = &self.trsf;
        let s: HSurface = match self.surf.get_type() {
            SurfaceType::Plane => std::sync::Arc::new(Surface::Plane(Plane::from_pln(&self.surf.plane()?.transformed(t)))),
            SurfaceType::Cylinder => {
                std::sync::Arc::new(Surface::Cylinder(CylindricalSurface::from_cylinder(&self.surf.cylinder()?.transformed(t))))
            }
            SurfaceType::Cone => std::sync::Arc::new(Surface::Cone(ConicalSurface::from_cone(&self.surf.cone()?.transformed(t)))),
            SurfaceType::Sphere => {
                std::sync::Arc::new(Surface::Sphere(SphericalSurface::from_sphere(&self.surf.sphere()?.transformed(t))))
            }
            SurfaceType::Torus => std::sync::Arc::new(Surface::Torus(ToroidalSurface::from_torus(&self.surf.torus()?.transformed(t)))),
            _ => {
                let g = self.surf.surface().ok_or(Error::NoSuchObject("BRepAdaptor_Surface: no surface"))?;
                std::sync::Arc::new(g.transformed(t)?)
            }
        };
        Ok(GeomAdaptorSurface::with_bounds(
            &s,
            self.surf.first_u_parameter(),
            self.surf.last_u_parameter(),
            self.surf.first_v_parameter(),
            self.surf.last_v_parameter(),
            self.surf.tolerance_u(),
            self.surf.tolerance_v(),
        )?)
    }
    pub fn torus(&self) -> Result<Torus> {
        let p = self.surf.torus()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
}

/// BRepAdaptor_Curve2d(E, F): the pcurve of `e` on `f` in a Geom2dAdaptor_Curve on the pcurve's range. `None` when
/// the edge has no pcurve on the face (OCCT's adaptor is then empty: `Curve().IsNull()`).
pub fn brep_adaptor_curve2d(e: &Edge, f: &Face) -> Result<Option<Geom2dAdaptorCurve>> {
    let (c, first, last, _) = bt::curve_on_surface(e, f);
    match c {
        None => Ok(None),
        Some(c) => Ok(Some(curve2d_adaptor(&c, first, last)?)),
    }
}

/// Geom2dAdaptor_Curve(C, First, Last)
pub(crate) fn curve2d_adaptor(c: &HCurve2d, first: f64, last: f64) -> Result<Geom2dAdaptorCurve> {
    Ok(Geom2dAdaptorCurve::with_bounds(c, first, last)?)
}

/// Closest point on a `GeomAdaptorSurface` to `p` within `[u1, u2] x [v1, v2]` using coarse UV sampling
/// followed by damped Gauss-Newton (Levenberg-Marquardt) refinement. Used as a fallback whenever
/// `occt_extrema::ExtPS` returns `NotImplemented` (non-analytic surfaces).
#[allow(clippy::too_many_arguments)]
pub(crate) fn nearest_point_on_surface_fallback(
    p: &Pnt,
    ga: &GeomAdaptorSurface,
    u1_in: f64,
    u2_in: f64,
    v1_in: f64,
    v2_in: f64,
    tol_u: f64,
    tol_v: f64,
) -> Result<Option<(f64, f64, Pnt, f64)>> {
    use occt_geom::Shape as Cont;
    use occt_gp::precision;

    let clamp_bound = |lo: f64, hi: f64, fb_lo: f64, fb_hi: f64| -> (f64, f64) {
        let a = if precision::is_infinite(lo) || !lo.is_finite() { fb_lo } else { lo };
        let b = if precision::is_infinite(hi) || !hi.is_finite() { fb_hi } else { hi };
        let a = if precision::is_infinite(a) || !a.is_finite() { -1.0e4 } else { a };
        let b = if precision::is_infinite(b) || !b.is_finite() { 1.0e4 } else { b };
        (a, b)
    };
    let (u1, u2) = clamp_bound(u1_in, u2_in, ga.first_u_parameter(), ga.last_u_parameter());
    let (v1, v2) = clamp_bound(v1_in, v2_in, ga.first_v_parameter(), ga.last_v_parameter());
    if !(u2 > u1 && v2 > v1) {
        return Ok(None);
    }

    let build_axis = |lo: f64, hi: f64, spans: std::result::Result<Vec<f64>, _>| -> Vec<f64> {
        let mut knots = Vec::new();
        knots.push(lo);
        if let Ok(iv) = spans {
            for k in iv {
                if k > lo + 1e-12 && k < hi - 1e-12 {
                    knots.push(k);
                }
            }
        }
        knots.push(hi);
        let n_spans = knots.len() - 1;
        let per_span = if n_spans <= 4 {
            (12 / n_spans).max(3)
        } else if n_spans <= 12 {
            2
        } else {
            1
        };
        let mut out = Vec::with_capacity(n_spans * per_span + 1);
        for s in 0..n_spans {
            let a = knots[s];
            let b = knots[s + 1];
            for k in 0..per_span {
                out.push(a + (b - a) * (k as f64 / per_span as f64));
            }
        }
        out.push(hi);
        if out.len() > 33 {
            let step = (out.len() - 1) as f64 / 32.0;
            let mut sub = Vec::with_capacity(33);
            for i in 0..=32 {
                let idx = ((i as f64 * step).round() as usize).min(out.len() - 1);
                sub.push(out[idx]);
            }
            sub[0] = lo;
            if let Some(last) = sub.last_mut() {
                *last = hi;
            }
            return sub;
        }
        out
    };

    let us = build_axis(u1, u2, ga.u_intervals(Cont::C2));
    let vs = build_axis(v1, v2, ga.v_intervals(Cont::C2));
    let nu = us.len();
    let nv = vs.len();
    let mut dists = vec![f64::INFINITY; nu * nv];
    let mut seeds: Vec<(f64, f64, f64)> = Vec::new();

    for i in 0..nu {
        for j in 0..nv {
            if let Ok(pt) = ga.d0(us[i], vs[j]) {
                let d2 = pt.square_distance(p);
                if d2.is_finite() {
                    dists[i * nv + j] = d2;
                }
            }
        }
    }

    // Collect local minima + global best grid points as seeds.
    let mut global_best = (f64::INFINITY, 0usize, 0usize);
    for i in 0..nu {
        for j in 0..nv {
            let d2 = dists[i * nv + j];
            if d2 < global_best.0 {
                global_best = (d2, i, j);
            }
            let mut is_min = d2.is_finite();
            if is_min {
                'nbr: for di in -1isize..=1 {
                    for dj in -1isize..=1 {
                        if di == 0 && dj == 0 {
                            continue;
                        }
                        let ni = i as isize + di;
                        let nj = j as isize + dj;
                        if ni >= 0
                            && ni < nu as isize
                            && nj >= 0
                            && nj < nv as isize
                            && dists[ni as usize * nv + nj as usize] < d2
                        {
                            is_min = false;
                            break 'nbr;
                        }
                    }
                }
            }
            if is_min {
                seeds.push((d2, us[i], vs[j]));
            }
        }
    }
    if !global_best.0.is_finite() {
        return Ok(None);
    }
    if seeds.is_empty() {
        seeds.push((global_best.0, us[global_best.1], vs[global_best.2]));
    }
    seeds.sort_by(|a, b| a.0.total_cmp(&b.0));
    seeds.truncate(6);

    let is_uper = ga.is_u_periodic();
    let is_vper = ga.is_v_periodic();
    let uper = if is_uper { ga.u_period().unwrap_or(0.0) } else { 0.0 };
    let vper = if is_vper { ga.v_period().unwrap_or(0.0) } else { 0.0 };
    let clamp_u = |mut u: f64| -> f64 {
        if is_uper && uper > 0.0 {
            u = occt_gp::elclib::in_period(u, u1, u1 + uper);
        }
        u.clamp(u1, u2)
    };
    let clamp_v = |mut v: f64| -> f64 {
        if is_vper && vper > 0.0 {
            v = occt_gp::elclib::in_period(v, v1, v1 + vper);
        }
        v.clamp(v1, v2)
    };

    let tu = tol_u.max(1e-12);
    let tv = tol_v.max(1e-12);
    let mut best: Option<(f64, f64, Pnt, f64)> = None;

    for &(_, u0, v0) in &seeds {
        let mut u = u0;
        let mut v = v0;
        let Ok(mut r1) = ga.d1(u, v) else { continue };
        let mut cur_d2 = r1.p.square_distance(p);
        let mut lam = 1e-6;
        for _ in 0..24 {
            if cur_d2 < 1e-26 {
                break;
            }
            let diff = Vec3::from_points(p, &r1.p);
            let su = r1.d1u;
            let sv = r1.d1v;
            let g0 = -(su.dot(&diff));
            let g1 = -(sv.dot(&diff));
            let h00 = su.dot(&su);
            let h01 = su.dot(&sv);
            let h11 = sv.dot(&sv);
            let scale = (h00 + h11).max(1.0);
            let a00 = h00 + lam * scale;
            let a11 = h11 + lam * scale;
            let det = a00 * a11 - h01 * h01;
            if det.abs() <= 1e-30 {
                lam *= 10.0;
                if lam > 1e8 {
                    break;
                }
                continue;
            }
            let du = (a11 * g0 - h01 * g1) / det;
            let dv = (a00 * g1 - h01 * g0) / det;
            let un = clamp_u(u + du);
            let vn = clamp_v(v + dv);
            if (un - u).abs() <= tu * 0.1 && (vn - v).abs() <= tv * 0.1 {
                break;
            }
            if let Ok(rn) = ga.d1(un, vn) {
                let nd2 = rn.p.square_distance(p);
                if nd2 < cur_d2 {
                    let step_u = (un - u).abs();
                    let step_v = (vn - v).abs();
                    u = un;
                    v = vn;
                    r1 = rn;
                    cur_d2 = nd2;
                    lam = (lam * 0.25).max(1e-12);
                    if step_u < tu && step_v < tv {
                        break;
                    }
                    continue;
                }
            }
            lam *= 8.0;
            if lam > 1e8 {
                break;
            }
        }
        if best.is_none_or(|b| cur_d2 < b.3) {
            best = Some((u, v, r1.p, cur_d2));
        }
    }
    Ok(best)
}

/// Extrema_ExtPS on a BRepAdaptor_Surface (Initialize(S, U1, U2, V1, V2, Tol, Tol) then Perform(P)): the parameters
/// of the nearest extremum, None when not done or empty. Falls back to UV grid + damped Gauss-Newton for
/// non-analytic surfaces not covered by occt-extrema.
pub(crate) fn ext_ps_brep(s: &BRepAdaptorSurface, p: &Pnt, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<Option<(f64, f64)>> {
    let ta = s.transformed_adaptor()?;
    match occt_extrema::ExtPS::with_bounds(p, &ta, u1, u2, v1, v2, tol, tol) {
        Ok(e) => {
            if !e.is_done() {
                return Ok(None);
            }
            let n = e.nb_ext()?;
            if n == 0 {
                return Ok(None);
            }
            let mut best = REAL_LAST;
            let mut ind = 0;
            for i in 1..=n {
                let d = e.square_distance(i)?;
                if d < best {
                    best = d;
                    ind = i;
                }
            }
            if ind == 0 {
                return Ok(None);
            }
            Ok(Some(e.point(ind)?.parameter()))
        }
        Err(occt_extrema::Error::NotImplemented(_)) => {
            Ok(nearest_point_on_surface_fallback(p, &ta, u1, u2, v1, v2, tol, tol)?.map(|(u, v, _, _)| (u, v)))
        }
        Err(e) => Err(e.into()),
    }
}
