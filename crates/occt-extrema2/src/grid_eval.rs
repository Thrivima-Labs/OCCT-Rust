//! GeomGridEval (ModelingData/TKG3d/GeomGridEval): OCCT 8's batch evaluators of a surface (or curve) on the
//! Cartesian product of parameter arrays. Extrema_GenExtPS / GenExtCS / GenExtSS and the IntCurveSurface polyhedron
//! sample through these, and their arithmetic differs from the point evaluators (elementary surfaces precompute a
//! per-U context, B-splines switch between the span cache and direct BSplSLib evaluation, extrusions evaluate the
//! basis curve once per U), so the port reproduces each evaluator's D0 exactly.
//!
//! Ported: GeomGridEval_Surface (dispatch, transformation), _Plane, _Cylinder, _Cone, _Sphere, _Torus,
//! _BezierSurface (incl. V-isoline), _BSplineSurface (D0 and D1), _SurfaceOfExtrusion, _SurfaceOfRevolution,
//! _OffsetSurface (equivalent surface fast path and non-singular B-spline basis D1 grid, falling back to point
//! evaluation when singular), _OtherSurface; GeomGridEval_Curve, _Line, _Circle, _Ellipse, _Hyperbola, _Parabola,
//! _BezierCurve, _BSplineCurve, _OtherCurve. Not ported: grids of offset curves (`Err(NotImplemented)`).

use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_bspl::bsplslib::Surface as SlSurface;
use occt_bspl::cache::CurveCache;
use occt_bspl::scache::SurfaceCache;
use occt_bspl::{bsplclib, bsplslib};
use occt_geom::{BSplineCurve, BSplineSurface, Curve, GeomCurve, GeomSurface, HCurve, HSurface, Surface, SurfaceType};
use occt_gp::{elclib, Ax1, Pnt, Trsf, TrsfForm, XYZ};

use crate::{Error, Result};

/// A row-major `nu x nv` grid of points (OCCT's NCollection_Array2 indexed (1..nu, 1..nv)).
#[derive(Clone, Debug, Default)]
pub struct Grid {
    pub nu: usize,
    pub nv: usize,
    pub pts: Vec<Pnt>,
}

impl Grid {
    fn new(nu: usize, nv: usize) -> Grid {
        Grid { nu, nv, pts: Vec::with_capacity(nu * nv) }
    }
    /// Value(i, j), 1-based.
    #[inline]
    pub fn value(&self, i: usize, j: usize) -> Pnt {
        self.pts[(i - 1) * self.nv + (j - 1)]
    }
    pub fn is_empty(&self) -> bool {
        self.pts.is_empty()
    }
}

#[inline]
fn sc(x: f64) -> (f64, f64) {
    // GCC merges the std::cos / std::sin pair of every grid evaluator into glibc sincos (checked in libTKG3d).
    elclib::sin_cos(x)
}

/// The evaluator GeomGridEval_Surface picks.
enum SurfEval<'a> {
    None,
    Plane([f64; 9]),
    Cylinder([f64; 13]),
    Cone([f64; 15]),
    Sphere([f64; 13]),
    Torus([f64; 14]),
    Bezier(&'a occt_geom::BezierSurface),
    BSpline(&'a BSplineSurface),
    Extrusion(HCurve, XYZ),
    Revolution(HCurve, Ax1),
    Offset(&'a occt_geom::OffsetSurface),
    Other(&'a SurfaceAdaptor),
    OtherGeom(HSurface),
}

fn frame(loc: &Pnt, x: &occt_gp::Dir, y: &occt_gp::Dir, z: &occt_gp::Dir) -> [f64; 12] {
    [loc.x(), loc.y(), loc.z(), x.x(), x.y(), x.z(), y.x(), y.y(), y.z(), z.x(), z.y(), z.z()]
}

fn surf_eval_geom(s: &HSurface) -> Result<SurfEval<'_>> {
    // ExtractBasisSurface: through nested RectangularTrimmedSurfaces.
    let mut b: &HSurface = s;
    while let Surface::RectangularTrimmed(t) = &**b {
        b = t.basis_surface();
    }
    Ok(match &**b {
        Surface::Plane(p) => {
            let pl = p.pln();
            let a = pl.position();
            let f = frame(a.location(), a.x_direction(), a.y_direction(), a.direction());
            SurfEval::Plane([f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7], f[8]])
        }
        Surface::Cylinder(c) => {
            let cy = c.cylinder();
            let a = cy.position();
            let f = frame(a.location(), a.x_direction(), a.y_direction(), a.direction());
            let mut d = [0.0; 13];
            d[..12].copy_from_slice(&f);
            d[12] = cy.radius();
            SurfEval::Cylinder(d)
        }
        Surface::Sphere(c) => {
            let sp = c.sphere();
            let a = sp.position();
            let f = frame(a.location(), a.x_direction(), a.y_direction(), a.direction());
            let mut d = [0.0; 13];
            d[..12].copy_from_slice(&f);
            d[12] = sp.radius();
            SurfEval::Sphere(d)
        }
        Surface::Cone(c) => {
            let co = c.cone()?;
            let a = co.position();
            let f = frame(a.location(), a.x_direction(), a.y_direction(), a.direction());
            let mut d = [0.0; 15];
            d[..12].copy_from_slice(&f);
            d[12] = co.ref_radius();
            let (s, c) = sc(co.semi_angle());
            d[13] = s;
            d[14] = c;
            SurfEval::Cone(d)
        }
        Surface::Torus(c) => {
            let to = c.torus()?;
            let a = to.position();
            let f = frame(a.location(), a.x_direction(), a.y_direction(), a.direction());
            let mut d = [0.0; 14];
            d[..12].copy_from_slice(&f);
            d[12] = to.major_radius();
            d[13] = to.minor_radius();
            SurfEval::Torus(d)
        }
        Surface::Bezier(_) | Surface::BSpline(_) => {
            // Borrow from the original handle (b borrows s).
            match &**b {
                Surface::Bezier(z) => SurfEval::Bezier(z),
                Surface::BSpline(z) => SurfEval::BSpline(z),
                _ => unreachable!(),
            }
        }
        Surface::Offset(o) => {
            // Fast path: the equivalent surface (offset of an elementary surface).
            match o.surface()? {
                Some(eq) => SurfEval::OtherGeom(std::sync::Arc::new(eq)),
                None => SurfEval::Offset(o),
            }
        }
        Surface::Revolution(r) => SurfEval::Revolution(r.basis_curve().clone(), r.axis()),
        Surface::LinearExtrusion(e) => SurfEval::Extrusion(e.basis_curve().clone(), e.direction().xyz()),
        Surface::RectangularTrimmed(_) => unreachable!(),
    })
}

/// GeomGridEval_Surface(Adaptor3d_Surface).EvaluateGrid(U, V).
pub fn surface_grid(s: &SurfaceAdaptor, us: &[f64], vs: &[f64]) -> Result<Grid> {
    let mut trsf: Option<Trsf> = None;
    let ev: SurfEval<'_> = match s {
        SurfaceAdaptor::Transformed(t) => {
            if t.trsf().form() != TrsfForm::Identity {
                trsf = Some(*t.trsf());
            }
            match t.geom_surface() {
                Some(h) => surf_eval_geom(h)?,
                None => SurfEval::None,
            }
        }
        SurfaceAdaptor::Revolution(_) | SurfaceAdaptor::Extrusion(_) => {
            let ty = s.get_type()?;
            if let Some(h) = elementary_from_adaptor(s, ty)? {
                return surface_grid_geom(&h, us, vs);
            }
            let basis = match s {
                SurfaceAdaptor::Revolution(r) => r.basis_curve(),
                SurfaceAdaptor::Extrusion(e) => e.basis_curve(),
                _ => unreachable!(),
            };
            match basis {
                CurveAdaptor::Geom(g) if g.curve().is_some() => {
                    let c = g.curve().unwrap().clone();
                    match s {
                        SurfaceAdaptor::Revolution(r) => SurfEval::Revolution(c, r.axe_of_revolution()),
                        SurfaceAdaptor::Extrusion(e) => SurfEval::Extrusion(c, e.direction().xyz()),
                        _ => unreachable!(),
                    }
                }
                _ => SurfEval::Other(s),
            }
        }
        SurfaceAdaptor::Geom(g) => match g.surface() {
            Some(h) => surf_eval_geom(h)?,
            None => SurfEval::Other(s),
        },
    };
    let mut g = eval_surface(&ev, us, vs)?;
    if let Some(t) = trsf {
        for p in g.pts.iter_mut() {
            p.transform(&t);
        }
    }
    Ok(g)
}

/// GeomGridEval_Surface(Handle(Geom_Surface)).EvaluateGrid(U, V).
pub fn surface_grid_geom(s: &HSurface, us: &[f64], vs: &[f64]) -> Result<Grid> {
    let ev = surf_eval_geom(s)?;
    eval_surface(&ev, us, vs)
}

/// CreateGeomSurfaceFromAdaptor for the swept adaptors whose GetType() recognises an elementary surface.
fn elementary_from_adaptor(s: &SurfaceAdaptor, ty: SurfaceType) -> Result<Option<HSurface>> {
    use occt_geom::{ConicalSurface, CylindricalSurface, Plane, SphericalSurface, ToroidalSurface};
    use std::sync::Arc;
    Ok(Some(Arc::new(match ty {
        SurfaceType::Plane => Surface::Plane(Plane::from_pln(&s.plane()?)),
        SurfaceType::Cylinder => Surface::Cylinder(CylindricalSurface::from_cylinder(&s.cylinder()?)),
        SurfaceType::Cone => Surface::Cone(ConicalSurface::from_cone(&s.cone()?)),
        SurfaceType::Sphere => Surface::Sphere(SphericalSurface::from_sphere(&s.sphere()?)),
        SurfaceType::Torus => Surface::Torus(ToroidalSurface::from_torus(&s.torus()?)),
        _ => return Ok(None),
    })))
}

fn eval_surface(ev: &SurfEval<'_>, us: &[f64], vs: &[f64]) -> Result<Grid> {
    let (nu, nv) = (us.len(), vs.len());
    if nu == 0 || nv == 0 {
        return Ok(Grid::default());
    }
    let mut g = Grid::new(nu, nv);
    match ev {
        SurfEval::None => return Ok(Grid::default()),
        SurfEval::Plane(d) => {
            for &u in us {
                let ux = d[0] + u * d[3];
                let uy = d[1] + u * d[4];
                let uz = d[2] + u * d[5];
                for &v in vs {
                    g.pts.push(Pnt::new(ux + v * d[6], uy + v * d[7], uz + v * d[8]));
                }
            }
        }
        SurfEval::Cylinder(d) => {
            for &u in us {
                let c = ucontext(d, u);
                for &v in vs {
                    g.pts.push(Pnt::new(
                        d[0] + d[12] * c[0] + v * d[9],
                        d[1] + d[12] * c[1] + v * d[10],
                        d[2] + d[12] * c[2] + v * d[11],
                    ));
                }
            }
        }
        SurfEval::Cone(d) => {
            for &u in us {
                let c = ucontext(d, u);
                for &v in vs {
                    let k = d[12] + v * d[13];
                    let zoff = v * d[14];
                    g.pts.push(Pnt::new(
                        d[0] + k * c[0] + zoff * d[9],
                        d[1] + k * c[1] + zoff * d[10],
                        d[2] + k * c[2] + zoff * d[11],
                    ));
                }
            }
        }
        SurfEval::Sphere(d) => {
            for &u in us {
                let c = ucontext(d, u);
                for &v in vs {
                    let (sinv, cosv) = sc(v);
                    let rc = d[12] * cosv;
                    let rs = d[12] * sinv;
                    g.pts.push(Pnt::new(
                        d[0] + rc * c[0] + rs * d[9],
                        d[1] + rc * c[1] + rs * d[10],
                        d[2] + rc * c[2] + rs * d[11],
                    ));
                }
            }
        }
        SurfEval::Torus(d) => {
            for &u in us {
                let c = ucontext(d, u);
                for &v in vs {
                    let (sinv, cosv) = sc(v);
                    let k = d[12] + d[13] * cosv;
                    g.pts.push(Pnt::new(
                        d[0] + k * c[0] + d[13] * sinv * d[9],
                        d[1] + k * c[1] + d[13] * sinv * d[10],
                        d[2] + k * c[2] + d[13] * sinv * d[11],
                    ));
                }
            }
        }
        SurfEval::Bezier(bz) => {
            const THE_ISOLINE_THRESHOLD: usize = 8;
            if nv == 1 && nu >= THE_ISOLINE_THRESHOLD {
                if let Ok(iso) = bz.v_iso(vs[0]) {
                    let iso_h = std::sync::Arc::new(iso);
                    g.pts = curve_grid_geom(&iso_h, us)?;
                    return Ok(g);
                }
            }
            let (fu, fv) = (bz.u_knot_sequence(), bz.v_knot_sequence());
            let rational = bz.is_u_rational() || bz.is_v_rational();
            let w = if rational { Some(bz.weights()) } else { None };
            let mut c = SurfaceCache::new(bz.u_degree(), false, fu, bz.v_degree(), false, fv, rational);
            c.build_cache(0.5, 0.5, fu, fv, bz.poles(), bz.nb_v_poles() as usize, w)?;
            for &u in us {
                for &v in vs {
                    let p = c.d0(u, v);
                    g.pts.push(Pnt::new(p[0], p[1], p[2]));
                }
            }
        }
        SurfEval::BSpline(bs) => return bspline_surface_grid(bs, us, vs),
        SurfEval::Extrusion(c, dir) => {
            let cp = curve_grid_geom(c, us)?;
            if cp.is_empty() {
                return Ok(Grid::default());
            }
            for p in &cp {
                for &v in vs {
                    g.pts.push(Pnt(p.xyz().added(dir.multiplied(v))));
                }
            }
        }
        SurfEval::Revolution(c, ax) => {
            let cp = curve_grid_geom(c, vs)?;
            if cp.is_empty() {
                return Ok(Grid::default());
            }
            for &u in us {
                for p in &cp {
                    let mut q = *p;
                    let mut r = Trsf::default();
                    r.set_rotation(ax, u);
                    q.transform(&r);
                    g.pts.push(q);
                }
            }
        }
        SurfEval::Offset(o) => return offset_surface_grid(o, us, vs),
        SurfEval::Other(a) => {
            for &u in us {
                for &v in vs {
                    g.pts.push(a.value(u, v)?);
                }
            }
        }
        SurfEval::OtherGeom(h) => return surface_grid_geom(h, us, vs),
    }
    Ok(g)
}

/// computeUContext: (dirU x, y, z).
#[inline]
fn ucontext(d: &[f64], u: f64) -> [f64; 3] {
    let (sinu, cosu) = sc(u);
    [cosu * d[3] + sinu * d[6], cosu * d[4] + sinu * d[7], cosu * d[5] + sinu * d[8]]
}

fn sl_surface(bs: &BSplineSurface) -> SlSurface<'_, Pnt> {
    SlSurface {
        poles: bs.poles(),
        nb_v: bs.nb_v_poles() as usize,
        weights: bs.weights_opt(),
        uknots: bs.u_knot_sequence(),
        vknots: bs.v_knot_sequence(),
        umults: None,
        vmults: None,
        udegree: bs.u_degree(),
        vdegree: bs.v_degree(),
        urational: bs.is_u_rational(),
        vrational: bs.is_v_rational(),
        uperiodic: bs.is_u_periodic(),
        vperiodic: bs.is_v_periodic(),
    }
}

/// locateSpan: BSplCLib::LocateParameter with the span index starting at 0.
#[inline]
fn locate_span(p: f64, flat: &[f64], degree: i32, periodic: bool) -> (i32, f64) {
    bsplclib::locate_parameter(degree, flat, None, p, periodic, 0)
}

/// countSpanSize.
fn count_span_size(params: &[f64], flat: &[f64], degree: i32, periodic: bool, start: usize, target: i32) -> usize {
    let mut count = 1;
    if !periodic {
        if target + 1 > flat.len() as i32 {
            return count;
        }
        let next = flat[target as usize]; // Value(target + 1), 1-based
        for &p in &params[start + 1..] {
            if p >= next {
                break;
            }
            count += 1;
        }
        return count;
    }
    for &p in &params[start + 1..] {
        let (s, _) = locate_span(p, flat, degree, periodic);
        if s == target {
            count += 1;
        } else {
            break;
        }
    }
    count
}

/// GeomGridEval_BSplineSurface::EvaluateGrid.
fn bspline_surface_grid(bs: &BSplineSurface, us: &[f64], vs: &[f64]) -> Result<Grid> {
    const THE_CACHE_THRESHOLD: usize = 2;
    let (nu, nv) = (us.len(), vs.len());
    let mut g = Grid::new(nu, nv);
    let sl = sl_surface(bs);
    let (uflat, vflat) = (bs.u_knot_sequence(), bs.v_knot_sequence());
    let (udeg, vdeg) = (bs.u_degree(), bs.v_degree());
    let (uper, vper) = (bs.is_u_periodic(), bs.is_v_periodic());
    let w = bs.weights_opt();
    let mut fallback_cache: Option<SurfaceCache> = None;
    let fl = |a: &[f64], i: i32| a[(i - 1) as usize];
    let mut prev_us = -1;
    let mut us_size = 0;
    let mut us_mid = 0.0;
    let mut us_half = 1.0;
    let mut us_end = 0.0;
    for (ui, &u) in us.iter().enumerate() {
        let (uspan, adj_u) = if !uper && prev_us >= 0 && u < us_end {
            (prev_us, u)
        } else {
            locate_span(u, uflat, udeg, uper)
        };
        if uspan != prev_us {
            prev_us = uspan;
            us_end = fl(uflat, uspan + 1);
            us_size = count_span_size(us, uflat, udeg, uper, ui, uspan);
            let start = fl(uflat, uspan);
            us_half = 0.5 * (fl(uflat, uspan + 1) - start);
            us_mid = start + us_half;
        }
        let mut prev_vs = -1;
        let mut vs_mid = 0.0;
        let mut vs_half = 1.0;
        let mut use_cache = false;
        let mut shared_cache: Option<&SurfaceCache> = None;
        let mut vs_end = 0.0;
        for (vi, &v) in vs.iter().enumerate() {
            let (vspan, adj_v) = if !vper && prev_vs >= 0 && v < vs_end {
                (prev_vs, v)
            } else {
                locate_span(v, vflat, vdeg, vper)
            };
            if vspan != prev_vs {
                prev_vs = vspan;
                vs_end = fl(vflat, vspan + 1);
                let vs_size = count_span_size(vs, vflat, vdeg, vper, vi, vspan);
                let start = fl(vflat, vspan);
                vs_half = 0.5 * (fl(vflat, vspan + 1) - start);
                vs_mid = start + vs_half;
                use_cache = us_size * vs_size >= THE_CACHE_THRESHOLD;
                if use_cache {
                    shared_cache = bs
                        .patch_cache_at(adj_u, adj_v)?
                        .filter(|sc| sc.params_u.span_index == uspan && sc.params_v.span_index == vspan);
                    if shared_cache.is_none() {
                        let c = fallback_cache.get_or_insert_with(|| {
                            SurfaceCache::new(udeg, uper, uflat, vdeg, vper, vflat, w.is_some())
                        });
                        c.build_cache(adj_u, adj_v, uflat, vflat, bs.poles(), bs.nb_v_poles() as usize, w)?;
                    }
                }
            }
            let p = if use_cache {
                let lu = (adj_u - us_mid) / us_half;
                let lv = (adj_v - vs_mid) / vs_half;
                if let Some(sc) = shared_cache {
                    sc.d0_local(lu, lv)
                } else {
                    fallback_cache.as_ref().unwrap().d0_local(lu, lv)
                }
            } else {
                bsplslib::d0(adj_u, adj_v, uspan, vspan, &sl)?
            };
            g.pts.push(Pnt::new(p[0], p[1], p[2]));
        }
    }
    Ok(g)
}

/// Geom_OffsetSurfaceUtils::ComputeNormal + CalculateD0 (non-singular).
fn offset_d0_nonsingular(p: Pnt, d1u: occt_gp::Vec3, d1v: occt_gp::Vec3, offset: f64) -> Option<Pnt> {
    use occt_gp::precision;
    if precision::is_infinite(d1u.x())
        || precision::is_infinite(d1u.y())
        || precision::is_infinite(d1u.z())
        || precision::is_infinite(d1v.x())
        || precision::is_infinite(d1v.y())
        || precision::is_infinite(d1v.z())
    {
        return None;
    }
    let mut u = d1u;
    let mut v = d1v;
    let nu2 = u.square_magnitude();
    let nv2 = v.square_magnitude();
    if nu2 > 1.0 {
        u.divide(nu2.sqrt());
    }
    if nv2 > 1.0 {
        v.divide(nv2.sqrt());
    }
    let mut n = u.crossed(&v);
    const TOL: f64 = 1.0e-9;
    if n.square_magnitude() <= TOL * TOL {
        return None;
    }
    let d = n.magnitude();
    n.divide(d);
    let xyz = p.xyz().added(n.xyz().multiplied(offset));
    Some(Pnt(xyz))
}

/// GeomGridEval_BSplineSurface::EvaluateGridD1.
fn bspline_surface_grid_d1(bs: &BSplineSurface, us: &[f64], vs: &[f64]) -> Result<Vec<[occt_gp::XYZ; 3]>> {
    const THE_CACHE_THRESHOLD: usize = 2;
    let (nu, nv) = (us.len(), vs.len());
    let mut out = Vec::with_capacity(nu * nv);
    let sl = sl_surface(bs);
    let (uflat, vflat) = (bs.u_knot_sequence(), bs.v_knot_sequence());
    let (udeg, vdeg) = (bs.u_degree(), bs.v_degree());
    let (uper, vper) = (bs.is_u_periodic(), bs.is_v_periodic());
    let w = bs.weights_opt();
    let mut fallback_cache: Option<SurfaceCache> = None;
    let fl = |a: &[f64], i: i32| a[(i - 1) as usize];
    let mut prev_us = -1;
    let mut us_size = 0;
    let mut us_mid = 0.0;
    let mut us_half = 1.0;
    let mut us_end = 0.0;
    for (ui, &u) in us.iter().enumerate() {
        let (uspan, adj_u) = if !uper && prev_us >= 0 && u < us_end {
            (prev_us, u)
        } else {
            locate_span(u, uflat, udeg, uper)
        };
        if uspan != prev_us {
            prev_us = uspan;
            us_end = fl(uflat, uspan + 1);
            us_size = count_span_size(us, uflat, udeg, uper, ui, uspan);
            let start = fl(uflat, uspan);
            us_half = 0.5 * (fl(uflat, uspan + 1) - start);
            us_mid = start + us_half;
        }
        let mut prev_vs = -1;
        let mut vs_mid = 0.0;
        let mut vs_half = 1.0;
        let mut use_cache = false;
        let mut shared_cache: Option<&SurfaceCache> = None;
        let mut vs_end = 0.0;
        for (vi, &v) in vs.iter().enumerate() {
            let (vspan, adj_v) = if !vper && prev_vs >= 0 && v < vs_end {
                (prev_vs, v)
            } else {
                locate_span(v, vflat, vdeg, vper)
            };
            if vspan != prev_vs {
                prev_vs = vspan;
                vs_end = fl(vflat, vspan + 1);
                let vs_size = count_span_size(vs, vflat, vdeg, vper, vi, vspan);
                let start = fl(vflat, vspan);
                vs_half = 0.5 * (fl(vflat, vspan + 1) - start);
                vs_mid = start + vs_half;
                use_cache = us_size * vs_size >= THE_CACHE_THRESHOLD;
                if use_cache {
                    shared_cache = bs
                        .patch_cache_at(adj_u, adj_v)?
                        .filter(|sc| sc.params_u.span_index == uspan && sc.params_v.span_index == vspan);
                    if shared_cache.is_none() {
                        let c = fallback_cache.get_or_insert_with(|| {
                            SurfaceCache::new(udeg, uper, uflat, vdeg, vper, vflat, w.is_some())
                        });
                        c.build_cache(adj_u, adj_v, uflat, vflat, bs.poles(), bs.nb_v_poles() as usize, w)?;
                    }
                }
            }
            let d = if use_cache {
                let lu = (adj_u - us_mid) / us_half;
                let lv = (adj_v - vs_mid) / vs_half;
                if let Some(sc) = shared_cache {
                    sc.d1_local(lu, lv)
                } else {
                    fallback_cache.as_ref().unwrap().d1_local(lu, lv)
                }
            } else {
                bsplslib::d1(adj_u, adj_v, uspan, vspan, &sl)?
            };
            out.push([XYZ::new(d[0][0], d[0][1], d[0][2]), XYZ::new(d[1][0], d[1][1], d[1][2]), XYZ::new(d[2][0], d[2][1], d[2][2])]);
        }
    }
    Ok(out)
}

/// GeomGridEval_OffsetSurface::EvaluateGrid (non-equivalent basis path).
fn offset_surface_grid(o: &occt_geom::OffsetSurface, us: &[f64], vs: &[f64]) -> Result<Grid> {
    let (nu, nv) = (us.len(), vs.len());
    let mut g = Grid::new(nu, nv);
    let mut b = o.basis_surface();
    while let Surface::RectangularTrimmed(t) = &**b {
        b = t.basis_surface();
    }
    let off = o.offset();
    if let Surface::BSpline(bs) = &**b {
        let d1s = bspline_surface_grid_d1(bs, us, vs)?;
        let mut idx = 0;
        for &u in us {
            for &v in vs {
                let d = d1s[idx];
                idx += 1;
                let p = match offset_d0_nonsingular(Pnt(d[0]), occt_gp::Vec3(d[1]), occt_gp::Vec3(d[2]), off) {
                    Some(pt) => pt,
                    None => o.d0(u, v)?,
                };
                g.pts.push(p);
            }
        }
    } else {
        for &u in us {
            for &v in vs {
                g.pts.push(o.d0(u, v)?);
            }
        }
    }
    Ok(g)
}

/// GeomGridEval_Curve(Adaptor3d_Curve).EvaluateGrid.
pub fn curve_grid(c: &CurveAdaptor, ps: &[f64]) -> Result<Vec<Pnt>> {
    match c {
        CurveAdaptor::Geom(g) if g.curve().is_some() => curve_grid_geom(g.curve().unwrap(), ps),
        _ => ps.iter().map(|&p| Ok(c.d0(p)?)).collect(),
    }
}

/// GeomGridEval_Curve(Handle(Geom_Curve)).EvaluateGrid.
pub fn curve_grid_geom(c: &HCurve, ps: &[f64]) -> Result<Vec<Pnt>> {
    let mut b: &HCurve = c;
    while let Curve::Trimmed(t) = &**b {
        b = t.basis_curve();
    }
    if ps.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = Vec::with_capacity(ps.len());
    match &**b {
        Curve::Line(l) => {
            let lin = l.lin();
            let (o, d) = (lin.location(), lin.direction());
            for &t in ps {
                out.push(Pnt::new(o.x() + t * d.x(), o.y() + t * d.y(), o.z() + t * d.z()));
            }
        }
        Curve::Circle(ci) => {
            let circ = ci.circ();
            let a = circ.position();
            let (o, x, y, r) = (a.location(), a.x_direction(), a.y_direction(), circ.radius());
            for &u in ps {
                let (s, c) = sc(u);
                out.push(Pnt::new(
                    o.x() + r * (c * x.x() + s * y.x()),
                    o.y() + r * (c * x.y() + s * y.y()),
                    o.z() + r * (c * x.z() + s * y.z()),
                ));
            }
        }
        Curve::Ellipse(e) => {
            let el = e.elips()?;
            let (o, x, y) = (*el.location(), el.x_axis().direction().xyz(), el.y_axis().direction().xyz());
            let (ma, mi) = (el.major_radius(), el.minor_radius());
            for &u in ps {
                let (s, c) = sc(u);
                out.push(Pnt::new(
                    o.x() + ma * c * x.x + mi * s * y.x,
                    o.y() + ma * c * x.y + mi * s * y.y,
                    o.z() + ma * c * x.z + mi * s * y.z,
                ));
            }
        }
        Curve::Hyperbola(h) => {
            let hy = h.hypr()?;
            let (o, x, y) = (*hy.location(), hy.x_axis().direction().xyz(), hy.y_axis().direction().xyz());
            let (ma, mi) = (hy.major_radius(), hy.minor_radius());
            for &u in ps {
                let (ch, sh) = (occt_libm::cosh(u), occt_libm::sinh(u));
                out.push(Pnt::new(
                    o.x() + ma * ch * x.x + mi * sh * y.x,
                    o.y() + ma * ch * x.y + mi * sh * y.y,
                    o.z() + ma * ch * x.z + mi * sh * y.z,
                ));
            }
        }
        Curve::Parabola(p) => {
            let pa = p.parab();
            let (o, x, y) = (*pa.location(), pa.x_axis().direction().xyz(), pa.y_axis().direction().xyz());
            let coeff = 1.0 / (4.0 * pa.focal());
            for &u in ps {
                let u2 = u * u * coeff;
                out.push(Pnt::new(o.x() + u2 * x.x + u * y.x, o.y() + u2 * x.y + u * y.y, o.z() + u2 * x.z + u * y.z));
            }
        }
        Curve::Bezier(bz) => {
            let flat = bz.knot_sequence();
            let mut cache = CurveCache::<3>::new(bz.degree(), false, flat, bz.weights_opt().is_some());
            cache.build_cache(0.5, flat, bz.poles(), bz.weights_opt())?;
            for &u in ps {
                let p = cache.d0(u);
                out.push(Pnt::new(p[0], p[1], p[2]));
            }
        }
        Curve::BSpline(bs) => bspline_curve_grid(bs, ps, &mut out)?,
        Curve::Offset(_) => return Err(Error::NotImplemented("GeomGridEval_OffsetCurve (basis D1 grid)")),
        Curve::Trimmed(_) => unreachable!(),
    }
    Ok(out)
}

/// GeomGridEval_BSplineCurve::EvaluateGrid.
fn bspline_curve_grid(bs: &BSplineCurve, ps: &[f64], out: &mut Vec<Pnt>) -> Result<()> {
    const THE_CACHE_THRESHOLD: usize = 2;
    let flat = bs.knot_sequence();
    let deg = bs.degree();
    let per = bs.is_periodic();
    let w = bs.weights_opt();
    let last_slot = std::cell::Cell::new(usize::MAX);
    let mut fallback_cache: Option<CurveCache<3>> = None;
    let fl = |i: i32| flat[(i - 1) as usize];
    let mut prev = -1;
    let mut start = 0.0;
    let mut len = 1.0;
    let mut use_cache = false;
    let mut shared_cache: Option<&CurveCache<3>> = None;
    let mut end = 0.0;
    for (i, &p) in ps.iter().enumerate() {
        let (span, adj) = if !per && prev >= 0 && p < end { (prev, p) } else { locate_span(p, flat, deg, per) };
        if span != prev {
            prev = span;
            end = fl(span + 1);
            let size = count_span_size(ps, flat, deg, per, i, span);
            start = fl(span);
            len = fl(span + 1) - start;
            use_cache = size >= THE_CACHE_THRESHOLD;
            if use_cache {
                shared_cache = bs.span_cache(adj, &last_slot)?.filter(|sc| sc.params.span_index == span);
                if shared_cache.is_none() {
                    let c = fallback_cache.get_or_insert_with(|| CurveCache::<3>::new(deg, per, flat, w.is_some()));
                    c.build_cache(adj, flat, bs.poles(), w)?;
                }
            }
        }
        let q = if use_cache {
            let local = if len > 0.0 { (adj - start) / len } else { 0.0 };
            if let Some(sc) = shared_cache {
                sc.d0_local(local)
            } else {
                fallback_cache.as_ref().unwrap().d0_local(local)
            }
        } else {
            bsplclib::d0::<Pnt, 3>(adj, span, deg, per, bs.poles(), w, flat, None)?
        };
        out.push(Pnt::new(q[0], q[1], q[2]));
    }
    Ok(())
}
