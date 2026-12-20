//! IntPatch_Intersection.cxx's support functions for infinite surfaces (FUN_GetMinMaxXYZPnt, FUN_TrimInfSurf,
//! FUN_GetUiso, FUN_GetViso, FUN_PL_Intersection, FUN_NewFirstLast, FUN_TrimBothSurf) and the helpers of the
//! singular point check and of PrepareSurfaces (CheckSingularPoints, DefineUVMaxStep, splitCone).

use crate::adaptor::topol_tool::{get_cone_apex_param, TopolTool};
use crate::adaptor::Surface;
use crate::{Error, Result};
use occt_extrema::geom_proj_lib;
use occt_extrema2::ext_ps::ExtPS;
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_geom::{
    Curve, CurveType, GeomAdaptorCurve, GeomAdaptorSurface, GeomSurface, HCurve, HSurface, Plane,
    RectangularTrimmedSurface, Surface as GeomSurf, SurfaceType, TrimmedCurve,
};
use occt_gp::{elclib, precision, Ax2, Dir, Lin, Pln, Pnt, Pnt2d, Vec3};
use occt_int2d::InterCurveCurve;
use occt_topo::top_abs::State;
use std::f64::consts::PI;
use std::sync::Arc;

/// Extrema / 2D intersection errors: OCCT has no throw there on these inputs except unported branches.
/// occt-extrema2 errors: NotImplemented keeps its message, the rest become Failure.
fn ext2_err(e: occt_extrema2::Error) -> Error {
    match e {
        occt_extrema2::Error::NotImplemented(w) => Error::NotImplemented(w),
        occt_extrema2::Error::NotDone(w) => Error::NotDone(w),
        occt_extrema2::Error::OutOfRange(w) => Error::OutOfRange(w),
        _ => Error::Failure("Extrema_ExtPS"),
    }
}

pub(super) fn ext_err(e: occt_extrema::Error) -> Error {
    match e {
        occt_extrema::Error::NotImplemented(w) => Error::NotImplemented(w),
        occt_extrema::Error::Gp(g) => Error::Gp(g),
        occt_extrema::Error::Geom(g) => Error::Geom(g),
        occt_extrema::Error::Math(m) => Error::Math(m),
        occt_extrema::Error::NotDone(w) => Error::NotDone(w),
        occt_extrema::Error::OutOfRange(w) => Error::OutOfRange(w),
        occt_extrema::Error::Domain(w) => Error::Domain(w),
        occt_extrema::Error::Construction(w) => Error::Construction(w),
        occt_extrema::Error::TypeMismatch(w) => Error::TypeMismatch(w),
        occt_extrema::Error::NoSuchObject(w) => Error::Failure(w),
    }
}
pub(super) fn int2d_err(e: occt_int2d::Error) -> Error {
    match e {
        occt_int2d::Error::NotImplemented(w) => Error::NotImplemented(w),
        occt_int2d::Error::Gp(g) => Error::Gp(g),
        occt_int2d::Error::Geom(g) => Error::Geom(g),
        occt_int2d::Error::NotDone => Error::NotDone("Geom2dInt_GInter"),
        occt_int2d::Error::Domain(w) => Error::Domain(w),
        occt_int2d::Error::Construction(w) => Error::Construction(w),
        occt_int2d::Error::OutOfRange(w) => Error::OutOfRange(w),
    }
}

/// `*(GeomAdaptor_Surface*)(S.get())`: OCCT casts without checking; the port only knows GeomAdaptor_Surface here.
pub(super) fn geom_adaptor(s: &Surface) -> Result<&GeomAdaptorSurface> {
    match s {
        Surface::Geom(g) => Ok(g),
        _ => Err(Error::NotImplemented("IntPatch_Intersection: infinite surface that is not a GeomAdaptor_Surface")),
    }
}
fn geom_surface(s: &Surface) -> Result<&HSurface> {
    geom_adaptor(s)?.surface().ok_or(Error::NotImplemented("IntPatch_Intersection: adaptor without a Geom_Surface"))
}
/// The basis surface of a Geom_OffsetSurface (`down_cast` + BasisSurface()).
fn offset_basis(gs: &HSurface) -> Result<&Arc<GeomSurf>> {
    match &**gs {
        GeomSurf::Offset(o) => Ok(o.basis_surface()),
        _ => Err(Error::TypeMismatch("IntPatch_Intersection: not a Geom_OffsetSurface")),
    }
}
fn curve_type(c: &HCurve) -> Result<CurveType> {
    Ok(GeomAdaptorCurve::new(c)?.get_type())
}

/// FUN_GetMinMaxXYZPnt: the farthest and nearest (from the origin) of a 5x5 grid of points (pMin, pMax).
pub(super) fn get_min_max_xyz_pnt(s: &Surface) -> Result<(Pnt, Pnt)> {
    let du = 0.25 * (s.last_u_parameter() - s.first_u_parameter()).abs();
    let dv = 0.25 * (s.last_v_parameter() - s.first_v_parameter()).abs();
    let mut t_min = f64::MAX;
    let mut t_max = -t_min;
    let (mut pt_max, mut pt_min) = (Pnt::default(), Pnt::default());
    let mut u = s.first_u_parameter();
    while u <= s.last_u_parameter() {
        let mut v = s.first_v_parameter();
        while v <= s.last_v_parameter() {
            let p = s.d0(u, v)?;
            let c = p.xyz().modulus();
            if c > t_max {
                t_max = c;
                pt_max = p;
            }
            if c < t_min {
                t_min = c;
                pt_min = p;
            }
            v += dv;
        }
        u += du;
    }
    Ok((pt_min, pt_max))
}

/// FUN_TrimInfSurf: the infinite surface trimmed to 1000 times the largest parameter of the projections of Pmin
/// and Pmax (or of AlternativeTrimPrm when neither projection is done).
pub(super) fn trim_inf_surf(pmin: &Pnt, pmax: &Pnt, inf: &Surface, alternative: f64) -> Result<Surface> {
    let mut tp = alternative;
    let (uf, ul, vf, vl) =
        (inf.first_u_parameter(), inf.last_u_parameter(), inf.first_v_parameter(), inf.last_v_parameter());
    let (mut umax, mut umin, mut vmax, mut vmin) = (-1.0e100, 1.0e100, -1.0e100, 1.0e100);
    let mut ext = ExtPS::with_bounds(pmin, inf, uf, ul, vf, vl, 1.0e-7, 1.0e-7, ExtFlag::MinMax, ExtAlgo::Grad).map_err(ext2_err)?;
    let mut scan = |e: &ExtPS| -> Result<bool> {
        let done = e.is_done();
        if done {
            for i in 1..=e.nb_ext().map_err(ext2_err)? {
                let (cu, cv) = e.point(i).map_err(ext2_err)?.parameter();
                if cu > umax {
                    umax = cu;
                }
                if cu < umin {
                    umin = cu;
                }
                if cv > vmax {
                    vmax = cv;
                }
                if cv < vmin {
                    vmin = cv;
                }
            }
        }
        Ok(done)
    };
    let done1 = scan(&ext)?;
    ext.perform(pmax).map_err(ext2_err)?;
    let done2 = scan(&ext)?;
    if done1 || done2 {
        tp = umin.abs().max(umax.abs().max(vmin.abs().max(vmax.abs())));
    }
    if tp == 0.0 {
        return Ok(inf.clone());
    }
    let uinf = precision::is_negative_infinite(uf);
    let usup = precision::is_positive_infinite(ul);
    let vinf = precision::is_negative_infinite(vf);
    let vsup = precision::is_positive_infinite(vl);
    let tp = 1000.0 * tp;
    let mut trim: Option<Surface> = None;
    if vinf && vsup {
        trim = Some(inf.v_trim(-tp, tp, 1.0e-7)?);
    }
    if vinf && !vsup {
        trim = Some(inf.v_trim(-tp, vl, 1.0e-7)?);
    }
    if !vinf && vsup {
        trim = Some(inf.v_trim(vf, tp, 1.0e-7)?);
    }
    // TrimS starts as the caller's null handle; OCCT would return null when nothing is infinite (never the case
    // here: the domain is infinite).
    let base = trim.clone();
    let src = base.as_ref().unwrap_or(inf);
    if uinf && usup {
        trim = Some(src.u_trim(-tp, tp, 1.0e-7)?);
    }
    if uinf && !usup {
        trim = Some(src.u_trim(-tp, ul, 1.0e-7)?);
    }
    if !uinf && usup {
        trim = Some(src.u_trim(uf, tp, 1.0e-7)?);
    }
    trim.ok_or(Error::Failure("FUN_TrimInfSurf: null surface"))
}

/// The hyperbola / other-conic trimming of an offset iso (FUN_GetUiso / FUN_GetViso): `None` when OCCT returns
/// without setting the curve.
fn offset_trim_range(hyperbola: bool, first: f64, last: f64) -> Option<(f64, f64)> {
    if !hyperbola {
        if first >= 0. && last >= 0. {
            Some((first, if (last - first) > 1.0e4 { first + 1.0e4 } else { last }))
        } else if first < 0. && last < 0. {
            Some((if (first - last) < -1.0e4 { last - 1.0e4 } else { first }, last))
        } else {
            Some((if first < -1.0e4 { -1.0e4 } else { first }, if last > 1.0e4 { 1.0e4 } else { last }))
        }
    } else if first >= 0. && last >= 0. {
        if first > 4. {
            return None;
        }
        Some((first, if last > 4. { 4. } else { last }))
    } else if first < 0. && last < 0. {
        if last < -4. {
            return None;
        }
        Some((if first < -4. { -4. } else { first }, last))
    } else {
        Some((if first < -4. { -4. } else { first }, if last > 4. { 4. } else { last }))
    }
}

/// FUN_GetUiso (`u` true) and FUN_GetViso (`u` false): the iso of the surface at `prm`, trimmed to [first, last].
#[allow(clippy::too_many_arguments)]
fn get_iso(
    gs: &HSurface,
    t: SurfaceType,
    first: f64,
    last: f64,
    is_closed: bool,
    is_periodic: bool,
    prm: f64,
    u: bool,
) -> Result<Option<HCurve>> {
    let iso = |s: &GeomSurf| -> Result<HCurve> { Ok(Arc::new(if u { s.u_iso(prm)? } else { s.v_iso(prm)? })) };
    let whole_or_trimmed = |gc: HCurve| -> Result<HCurve> {
        if is_periodic && (first == 0.0 && last == 2. * PI) {
            Ok(gc)
        } else {
            Ok(Arc::new(Curve::Trimmed(TrimmedCurve::new(gc, first, last, true, true)?)))
        }
    };
    if t != SurfaceType::OffsetSurface {
        return Ok(Some(whole_or_trimmed(iso(gs)?)?));
    }
    let bs = offset_basis(gs)?;
    let gact = curve_type(&iso(bs)?)?;
    if is_periodic
        || is_closed
        || gact == CurveType::BSplineCurve
        || gact == CurveType::BezierCurve
        || (last - first).abs() < 1.0e5
    {
        return Ok(Some(whole_or_trimmed(iso(gs)?)?));
    }
    // Offset Line, Parab, Hyperb: Geom_RectangularTrimmedSurface(gos, m, M, UTrim = true): OCCT trims U for both
    // the U and the V iso.
    let Some((m, mm)) = offset_trim_range(gact == CurveType::Hyperbola, first, last) else {
        return Ok(None);
    };
    let rts = RectangularTrimmedSurface::new_one_direction(gs.clone(), m, mm, true, true)?;
    Ok(Some(iso(&GeomSurf::RectangularTrimmed(rts))?))
}

/// FUN_PL_Intersection: when both surfaces have straight isos along a common direction, the intersection lines
/// are the intersections of the projected cross-section curves. Returns (IsOk, points, direction).
pub(super) fn pl_intersection(
    s1: &Surface,
    t1: SurfaceType,
    s2: &Surface,
    t2: SurfaceType,
) -> Result<(bool, Vec<Pnt>, Vec3)> {
    let mut sp = Vec::new();
    let mut dv = Vec3::new(0., 0., 1.);
    let mut iso1 = [false, false];
    let mut iso2 = [false, false];
    let gs1 = geom_surface(s1)?;
    let gs2 = geom_surface(s2)?;
    let ms1 = [
        0.5 * (s1.last_u_parameter() + s1.first_u_parameter()),
        0.5 * (s1.last_v_parameter() + s1.first_v_parameter()),
    ];
    let ms2 = [
        0.5 * (s2.last_u_parameter() + s2.first_u_parameter()),
        0.5 * (s2.last_v_parameter() + s2.first_v_parameter()),
    ];
    let base_iso = |gs: &HSurface, t: SurfaceType, prm: f64, u: bool| -> Result<HCurve> {
        let s: &GeomSurf = if t != SurfaceType::OffsetSurface { gs } else { offset_basis(gs)? };
        Ok(Arc::new(if u { s.u_iso(prm)? } else { s.v_iso(prm)? }))
    };
    let check = |s: &Surface, gs: &HSurface, t: SurfaceType, ms: &[f64; 2], iso: &mut [bool; 2]| -> Result<()> {
        if t == SurfaceType::SurfaceOfExtrusion {
            iso[0] = true;
        } else if !s.is_v_periodic()? && !s.is_v_closed()? {
            if curve_type(&base_iso(gs, t, ms[0], true)?)? == CurveType::Line {
                iso[0] = true;
            }
        }
        if !s.is_u_periodic()? && !s.is_u_closed()? {
            if curve_type(&base_iso(gs, t, ms[1], false)?)? == CurveType::Line {
                iso[1] = true;
            }
        }
        Ok(())
    };
    check(s1, gs1, t1, &ms1, &mut iso1)?;
    check(s2, gs2, t2, &ms2, &mut iso2)?;
    let both_lines = (iso1[0] || iso1[1]) && (iso2[0] || iso2[1]);
    if !both_lines {
        return Ok((false, sp, dv));
    }
    // 2. The iso lines of both surfaces collinear.
    let d1 = s1.d1(ms1[0], ms1[1])?;
    let d2 = s2.d1(ms2[0], ms2[1])?;
    let (puv_s1, der_s1, der_s2) = (d1.p, [d1.d1u, d1.d1v], [d2.d1u, d2.d1v]);
    let ang = precision::angular();
    let uiso = |s: &Surface, gs: &HSurface, t: SurfaceType, m: f64| -> Result<Option<HCurve>> {
        get_iso(gs, t, s.first_v_parameter(), s.last_v_parameter(), s.is_v_closed()?, s.is_v_periodic()?, m, true)
    };
    let viso = |s: &Surface, gs: &HSurface, t: SurfaceType, m: f64| -> Result<Option<HCurve>> {
        get_iso(gs, t, s.first_u_parameter(), s.last_u_parameter(), s.is_u_closed()?, s.is_u_periodic()?, m, false)
    };
    let (iso, c1, c2);
    if iso1[0] && iso2[0] && der_s1[1].is_parallel(&der_s2[1], ang)? {
        iso = 1;
        c1 = viso(s1, gs1, t1, ms1[1])?;
        c2 = viso(s2, gs2, t2, ms2[1])?;
    } else if iso1[0] && iso2[1] && der_s1[1].is_parallel(&der_s2[0], ang)? {
        iso = 1;
        c1 = viso(s1, gs1, t1, ms1[1])?;
        c2 = uiso(s2, gs2, t2, ms2[0])?;
    } else if iso1[1] && iso2[0] && der_s1[0].is_parallel(&der_s2[1], ang)? {
        iso = 0;
        c1 = uiso(s1, gs1, t1, ms1[0])?;
        c2 = viso(s2, gs2, t2, ms2[1])?;
    } else if iso1[1] && iso2[1] && der_s1[0].is_parallel(&der_s2[0], ang)? {
        iso = 0;
        c1 = uiso(s1, gs1, t1, ms1[0])?;
        c2 = uiso(s2, gs2, t2, ms2[0])?;
    } else {
        return Ok((false, sp, dv));
    }
    // 3. Intersections of the projected V (U) isos.
    let (Some(c1), Some(c2)) = (c1, c2) else {
        return Ok((true, sp, dv));
    };
    dv = der_s1[iso];
    let dir = Dir::from_vec(dv)?;
    let pln = Pln::from_pnt_dir(puv_s1, dir);
    let gpln: HSurface = Arc::new(GeomSurf::Plane(Plane::new(*pln.position())));
    let c1p = geom_proj_lib::project_on_plane(&c1, pln.position(), &dir, true).map_err(ext_err)?;
    let c2p = geom_proj_lib::project_on_plane(&c2, pln.position(), &dir, true).map_err(ext_err)?;
    let (Some(c1p), Some(c2p)) = (c1p, c2p) else {
        return Ok((true, sp, dv));
    };
    let c1p2d = geom_proj_lib::curve2d(&c1p, &gpln).map_err(ext_err)?;
    let c2p2d = geom_proj_lib::curve2d(&c2p, &gpln).map_err(ext_err)?;
    let (Some(c1p2d), Some(c2p2d)) = (c1p2d, c2p2d) else {
        // OCCT would dereference the null handle in Geom2dAPI_InterCurveCurve.
        return Err(Error::Failure("FUN_PL_Intersection: null projected curve"));
    };
    let icc = InterCurveCurve::new(&c1p2d, &c2p2d, 1.0e-7).map_err(int2d_err)?;
    let ax = Ax2::from_pnt_dir(puv_s1, dir);
    for ip in 1..=icc.nb_points() {
        let p = icc.point(ip).map_err(int2d_err)?;
        sp.push(elclib::to3d_pnt(&ax, &p));
    }
    Ok((true, sp, dv))
}

/// FUN_NewFirstLast: the trimmed range of an iso of type `ct` (lines, parabolas, hyperbolas), and whether to trim.
/// OCCT's missing `else` (the result of the "both positive" branch is overwritten) is kept.
#[allow(unused_assignments, clippy::collapsible_match)]
fn new_first_last(ct: CurveType, fst: f64, lst: f64, tr_val: f64) -> (f64, f64, bool) {
    let (mut nf, mut nl, mut need) = (fst, lst, false);
    match ct {
        CurveType::Line | CurveType::Parabola => {
            if (lst - fst).abs() > tr_val {
                if fst >= 0. && lst >= 0. {
                    nf = fst;
                    nl = if (fst + tr_val) < lst { fst + tr_val } else { lst };
                }
                if fst < 0. && lst < 0. {
                    nl = lst;
                    nf = if (lst - tr_val) > fst { lst - tr_val } else { fst };
                } else {
                    nf = if fst < -tr_val { -tr_val } else { fst };
                    nl = if lst > tr_val { tr_val } else { lst };
                }
                need = true;
            }
        }
        CurveType::Hyperbola => {
            if (lst - fst).abs() > 10. {
                if fst >= 0. && lst >= 0. {
                    if fst > 4. {
                        return (nf, nl, need);
                    }
                    nf = fst;
                    nl = if lst > 4. { 4. } else { lst };
                }
                if fst < 0. && lst < 0. {
                    if lst < -4. {
                        return (nf, nl, need);
                    }
                    nl = lst;
                    nf = if fst < -4. { -4. } else { fst };
                } else {
                    nf = if fst < -4. { -4. } else { fst };
                    nl = if lst > 4. { 4. } else { lst };
                }
                need = true;
            }
        }
        _ => {}
    }
    (nf, nl, need)
}

/// FUN_TrimBothSurf: both surfaces trimmed to `tv` along their straight (or conic) isos. Returns (NS1, NS2).
pub(super) fn trim_both_surf(
    s1: &Surface,
    t1: SurfaceType,
    s2: &Surface,
    t2: SurfaceType,
    tv: f64,
) -> Result<(Surface, Surface)> {
    let gs1 = geom_surface(s1)?;
    let gs2 = geom_surface(s2)?;
    let um1 = 0.5 * (s1.last_u_parameter() + s1.first_u_parameter());
    let um2 = 0.5 * (s2.last_u_parameter() + s2.first_u_parameter());
    let vm1 = 0.5 * (s1.last_v_parameter() + s1.first_v_parameter());
    let vm2 = 0.5 * (s2.last_v_parameter() + s2.first_v_parameter());
    let isos = |gs: &HSurface, t: SurfaceType, um: f64, vm: f64| -> Result<(HCurve, HCurve)> {
        let s: &GeomSurf = if t != SurfaceType::OffsetSurface { gs } else { offset_basis(gs)? };
        Ok((Arc::new(s.v_iso(vm)?), Arc::new(s.u_iso(um)?)))
    };
    let (viso1, uiso1) = isos(gs1, t1, um1, vm1)?;
    let (viso2, uiso2) = isos(gs2, t2, um2, vm2)?;
    let (ga_u1, ga_v1) = (curve_type(&uiso1)?, curve_type(&viso1)?);
    let (ga_u2, ga_v2) = (curve_type(&uiso2)?, curve_type(&viso2)?);
    let (v1s1, v2s1, trm_v1) = new_first_last(ga_u1, s1.first_v_parameter(), s1.last_v_parameter(), tv);
    let (u1s1, u2s1, trm_u1) = new_first_last(ga_v1, s1.first_u_parameter(), s1.last_u_parameter(), tv);
    let (v1s2, v2s2, trm_v2) = new_first_last(ga_u2, s2.first_v_parameter(), s2.last_v_parameter(), tv);
    let (u1s2, u2s2, trm_u2) = new_first_last(ga_v2, s2.first_u_parameter(), s2.last_u_parameter(), tv);
    let mut ns1 = s1.clone();
    let mut ns2 = s2.clone();
    if trm_v1 {
        ns1 = s1.v_trim(v1s1, v2s1, 1.0e-7)?;
    }
    if trm_v2 {
        ns2 = s2.v_trim(v1s2, v2s2, 1.0e-7)?;
    }
    if trm_u1 {
        ns1 = if trm_v1 { ns1.u_trim(u1s1, u2s1, 1.0e-7)? } else { s1.u_trim(u1s1, u2s1, 1.0e-7)? };
    }
    if trm_u2 {
        ns2 = if trm_v2 { ns2.u_trim(u1s2, u2s2, 1.0e-7)? } else { s2.u_trim(u1s2, u2s2, 1.0e-7)? };
    }
    Ok((ns1, ns2))
}

/// IntPatch_Intersection::CheckSingularPoints: when a restriction of S1 is degenerate (|dS/du| or |dS/dv| at most
/// Precision::Confusion() at 5 points), the smallest distance from its mean point to S2. `same` is OCCT's
/// `theS1 == theS2` handle test.
pub fn check_singular_points(s1: &Surface, d1: &mut TopolTool, s2: &Surface, same: bool) -> Result<(bool, f64)> {
    let mut dist = precision::infinite();
    if same {
        return Ok((false, dist));
    }
    const NB_BND_PNTS: i32 = 5;
    let tol = precision::confusion();
    d1.init();
    while d1.more() {
        let bnd = d1.value()?;
        let (pinf, psup) = (bnd.first_parameter(), bnd.last_parameter());
        if precision::is_negative_infinite(pinf) || precision::is_positive_infinite(psup) {
            d1.next();
            continue;
        }
        let dt = (psup - pinf) / (NB_BND_PNTS - 1) as f64;
        let r = bnd.d1((pinf + psup) / 2.)?;
        let is_u = r.d1.x().abs() > r.d1.y().abs();
        let mut pp1 = Pnt::default();
        let mut d1_norm_max: f64 = 0.;
        let mut pmid = occt_gp::XYZ::new(0., 0., 0.);
        let mut nb = 0;
        let mut t = pinf;
        while t <= psup {
            let p1 = bnd.value(t)?;
            let d = s1.d1(p1.x(), p1.y())?;
            pp1 = d.p;
            d1_norm_max = if is_u { d1_norm_max.max(d.d1u.magnitude()) } else { d1_norm_max.max(d.d1v.magnitude()) };
            pmid += pp1.xyz();
            nb += 1;
            if d1_norm_max > tol {
                break;
            }
            t += dt;
        }
        if d1_norm_max <= tol {
            pmid.divide(nb as f64);
            pp1.set_xyz(pmid);
            let proj = ExtPS::new(&pp1, s2, precision::p_confusion(), precision::p_confusion(), ExtFlag::MinMax, ExtAlgo::Grad)
                .map_err(ext2_err)?;
            if proj.is_done() {
                for i in 1..=proj.nb_ext().map_err(ext2_err)? {
                    dist = dist.min(proj.square_distance(i).map_err(ext2_err)?);
                }
            }
        }
        d1.next();
    }
    if !precision::is_infinite(dist) {
        return Ok((true, dist.sqrt()));
    }
    Ok((false, dist))
}

/// IntPatch_Intersection::DefineUVMaxStep: 0.0001 when a singular point of one surface lies within
/// (Precision::Confusion(), 1e-5) of the other, 0.001 otherwise. `same`: OCCT's `theS1 == theS2`.
pub fn define_uv_max_step(
    s1: &Surface,
    d1: &mut TopolTool,
    s2: &Surface,
    d2: &mut TopolTool,
    same: bool,
) -> Result<f64> {
    let mut step = 0.001;
    let (tol_min, tol_max) = (precision::confusion(), 1.0e-5);
    if !same {
        let (mut is_sing1, dist1) = check_singular_points(s1, d1, s2, false)?;
        if is_sing1 {
            if dist1 > tol_min && dist1 < tol_max {
                step = 0.0001;
            } else {
                is_sing1 = false;
            }
        }
        if !is_sing1 {
            let (is_sing2, dist2) = check_singular_points(s2, d2, s1, false)?;
            if is_sing2 && dist2 > tol_min && dist2 < tol_max {
                step = 0.0001;
            }
        }
    }
    Ok(step)
}

/// splitCone: a cone whose apex is inside its domain, split there into two V ranges.
fn split_cone(s: &Surface, d: &TopolTool, tol: f64, out: &mut Vec<Surface>) -> Result<()> {
    if s.get_type()? != SurfaceType::Cone {
        return Err(Error::Failure("IntPatch_Intersection : Surface is not Cone"));
    }
    let (u0, v0) = get_cone_apex_param(&s.cone()?);
    let state = d.classify(&Pnt2d::new(u0, v0), tol, true);
    if state == State::In || state == State::On {
        out.push(s.v_trim(s.first_v_parameter(), v0, precision::p_confusion())?);
        out.push(s.v_trim(v0, s.last_v_parameter(), precision::p_confusion())?);
    } else {
        out.push(s.clone());
    }
    Ok(())
}

/// IntPatch_Intersection::PrepareSurfaces: each surface, or the two halves of a quasi-planar cone (|pi/2 -
/// semi-angle| < Tol) split at its apex.
pub fn prepare_surfaces(
    s1: &Surface,
    d1: &TopolTool,
    s2: &Surface,
    d2: &TopolTool,
    tol: f64,
) -> Result<(Vec<Surface>, Vec<Surface>)> {
    let (mut v1, mut v2) = (Vec::new(), Vec::new());
    if s1.get_type()? == SurfaceType::Cone && (PI / 2. - s1.cone()?.semi_angle().abs()).abs() < tol {
        split_cone(s1, d1, tol, &mut v1)?;
    } else {
        v1.push(s1.clone());
    }
    if s2.get_type()? == SurfaceType::Cone && (PI / 2. - s2.cone()?.semi_angle().abs()).abs() < tol {
        split_cone(s2, d2, tol, &mut v2)?;
    } else {
        v2.push(s2.clone());
    }
    Ok((v1, v2))
}

/// gp_Lin(P, gp_Dir(V)).
pub(super) fn lin(p: &Pnt, v: &Vec3) -> Result<Lin> {
    Ok(Lin::from_pnt_dir(*p, Dir::from_vec(*v)?))
}
