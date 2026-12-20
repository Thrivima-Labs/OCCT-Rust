//! DecomposeResult and its helpers (IntPatch_ImpPrmIntersection.cxx, file-static functions): the lines on cones,
//! spheres and cylinders are cut at the quadric's seam and poles (vertices inserted on the seam, points smoothed,
//! the line split into pieces within [0, 2 PI]), and the pieces made new walking lines.
use super::*;
use crate::intpatch::special_points::{self, SpecPntType};
use std::f64::consts::FRAC_PI_2;

const DBLPI: f64 = 2.0 * PI;

/// IsSeamOrPole: what lies between the line's points RefIndex and RefIndex + 1 on the quadric.
pub(super) fn is_seam_or_pole(
    the_qsurf: &Surface,
    the_line: &LineOn2S,
    is_reversed: bool,
    the_ref_index: i32,
    the_tol3d: f64,
    the_delta_max: f64,
) -> Result<SpecPntType> {
    if the_ref_index < 1 || the_ref_index >= the_line.nb_points() {
        return Ok(SpecPntType::None);
    }
    let a_p3d = *the_line.value(the_ref_index + 1).value();
    let (r, n) = (the_line.value(the_ref_index).parameters(), the_line.value(the_ref_index + 1).parameters());
    let (au_qref, av_qref, au_qnext, av_qnext) =
        if is_reversed { (r.2, r.3, n.2, n.3) } else { (r.0, r.1, n.0, n.1) };
    let a_type = the_qsurf.get_type()?;
    if a_type == SurfaceType::Cone && the_qsurf.cone()?.apex().square_distance(&a_p3d) < the_tol3d * the_tol3d {
        return Ok(SpecPntType::PoleSeamU);
    } else if a_type == SurfaceType::Sphere {
        let a_sq_tol = the_tol3d * the_tol3d;
        let s = the_qsurf.sphere()?;
        let a_p = occt_gp::elslib::value_sphere(0.0, FRAC_PI_2, &s);
        if a_p.square_distance(&a_p3d) < a_sq_tol {
            return Ok(SpecPntType::PoleSeamU);
        }
        let a_p = occt_gp::elslib::value_sphere(0.0, -FRAC_PI_2, &s);
        if a_p.square_distance(&a_p3d) < a_sq_tol {
            return Ok(SpecPntType::PoleSeamU);
        }
    }
    let a_delta_u = (au_qref - au_qnext).abs();
    if a_type != SurfaceType::Torus && a_delta_u < the_delta_max {
        return Ok(SpecPntType::None);
    }
    match a_type {
        SurfaceType::Cylinder => return Ok(SpecPntType::SeamU),
        SurfaceType::Torus => {
            let a_delta_v = (av_qref - av_qnext).abs();
            if a_delta_u >= the_delta_max && a_delta_v >= the_delta_max {
                return Ok(SpecPntType::SeamUV);
            }
            if a_delta_u >= the_delta_max {
                return Ok(SpecPntType::SeamU);
            }
            if a_delta_v >= the_delta_max {
                return Ok(SpecPntType::SeamV);
            }
        }
        SurfaceType::Sphere | SurfaceType::Cone => return Ok(SpecPntType::PoleSeamU),
        _ => {}
    }
    Ok(SpecPntType::None)
}

fn wrap_0_2pi_side(u2: f64) -> f64 {
    if u2 > 0.0 && u2 < DBLPI {
        return if u2 < DBLPI - u2 { 0.0 } else { DBLPI };
    }
    let mut uu = u2;
    if u2 > DBLPI {
        while uu > DBLPI {
            uu -= DBLPI;
        }
    } else {
        while uu < 0.0 {
            uu += DBLPI;
        }
    }
    if uu < DBLPI - uu {
        0.0
    } else {
        DBLPI
    }
}

/// AdjustUFirst: the U of a line's start on the quadric's seam set to 0 or 2 PI after the next point.
pub(super) fn adjust_u_first(u1: f64, u2: f64) -> f64 {
    let mut u = u1;
    if u1 > 0.0 && u1 < DBLPI {
        return u;
    }
    // OCCT has the same block for U1 near 0 and near 2 PI.
    if u1 == 0.0 || u1.abs() <= 1.0e-9 || u1 == DBLPI || (DBLPI - u1.abs()).abs() <= 1.0e-9 {
        u = wrap_0_2pi_side(u2);
    } else {
        if u1 < 0.0 {
            while u < 0.0 {
                u += DBLPI;
            }
        }
        if u1 > DBLPI {
            while u > DBLPI {
                u -= DBLPI;
            }
        }
    }
    u
}

/// GetVertices: the line's vertices without duplicates (same point and same parameters on both surfaces).
pub(super) fn get_vertices(the_pline: &Line, tol3d: f64, tol2d: f64) -> LineOn2S {
    let mut vertices = LineOn2S::new();
    let nb_vrt = the_pline.nb_vertex();
    let mut an_vrts = vec![0i32; nb_vrt as usize + 1];
    for i in 1..=nb_vrt {
        if an_vrts[i as usize] == -1 {
            continue;
        }
        let pi = the_pline.vertex(i);
        for k in (i + 1)..=nb_vrt {
            if an_vrts[k as usize] == -1 {
                continue;
            }
            let pk = the_pline.vertex(k);
            if pi.value().distance(pk.value()) <= tol3d {
                let (u1, v1) = pi.parameters_on_s1();
                let (u2, v2) = pk.parameters_on_s1();
                let same_u1 = (u1 - u2).abs() <= tol2d;
                let same_v1 = (v1 - v2).abs() <= tol2d;
                let (u1, v1) = pi.parameters_on_s2();
                let (u2, v2) = pk.parameters_on_s2();
                let same_u2 = (u1 - u2).abs() <= tol2d;
                let same_v2 = (v1 - v2).abs() <= tol2d;
                if same_u1 && same_v1 && same_u2 && same_v2 {
                    an_vrts[k as usize] = -1;
                }
            }
        }
    }
    for i in 1..=nb_vrt {
        if an_vrts[i as usize] == -1 {
            continue;
        }
        vertices.add(the_pline.vertex(i).pnt_on_2s());
    }
    vertices
}

/// SearchVertices: PTypes(ip) = the index of the vertex equal to point ip, 0 if none.
pub(super) fn search_vertices(line: &LineOn2S, vertices: &LineOn2S, ptypes: &mut [i32]) {
    let (nbp, nbv) = (line.nb_points(), vertices.nb_points());
    for ip in 1..=nbp {
        let a_p = line.value(ip);
        let mut typ = 0;
        for iv in 1..=nbv {
            if a_p.is_same(vertices.value(iv), precision::confusion(), precision::p_confusion()) {
                typ = iv;
                break;
            }
        }
        ptypes[ip as usize] = typ;
    }
}

#[inline]
pub(super) fn is_seam_parameter(u: f64, tol2d: f64) -> bool {
    u.abs() <= tol2d || (2.0 * PI - u).abs() <= tol2d
}

#[inline]
pub(super) fn adjust_u(uu: f64) -> f64 {
    let mut u = uu;
    if u < 0.0 || u > DBLPI {
        if u < 0.0 {
            while u < 0.0 {
                u += DBLPI;
            }
        } else {
            while u > DBLPI {
                u -= DBLPI;
            }
        }
    }
    u
}

#[allow(clippy::too_many_arguments)]
#[inline]
pub(super) fn correct_2d_bounds(uf: f64, ul: f64, vf: f64, vl: f64, tol2d: f64, u: &mut f64, v: &mut f64) {
    let eps = 1.0e-16;
    let d_uf = (*u - uf).abs();
    let d_ul = (*u - ul).abs();
    let d_vf = (*v - vf).abs();
    let d_vl = (*v - vl).abs();
    if d_uf <= tol2d && d_uf > eps {
        *u = uf;
    }
    if d_ul <= tol2d && d_ul > eps {
        *u = ul;
    }
    if d_vf <= tol2d && d_vf > eps {
        *v = vf;
    }
    if d_vl <= tol2d && d_vl > eps {
        *v = vl;
    }
}

/// AdjustLine: the quadric's U of every point within [0, 2 PI], parameters near the bounds snapped to them.
pub(super) fn adjust_line(line: &mut LineOn2S, is_reversed: bool, qsurf: &Surface, tol2d: f64) {
    let vf = qsurf.first_v_parameter();
    let vl = qsurf.last_v_parameter();
    let uf = qsurf.first_u_parameter();
    let ul = qsurf.last_u_parameter();
    for ip in 1..=line.nb_points() {
        let (mut u, mut v) = if is_reversed { line.value(ip).parameters_on_s2() } else { line.value(ip).parameters_on_s1() };
        u = adjust_u(u);
        correct_2d_bounds(uf, ul, vf, vl, tol2d, &mut u, &mut v);
        line.set_uv(ip, !is_reversed, u, v);
    }
}

fn quad_uv(p: &PntOn2S, is_reversed: bool) -> (f64, f64) {
    if is_reversed {
        p.parameters_on_s2()
    } else {
        p.parameters_on_s1()
    }
}
fn prm_uv(p: &PntOn2S, is_reversed: bool) -> (f64, f64) {
    if is_reversed {
        p.parameters_on_s1()
    } else {
        p.parameters_on_s2()
    }
}

/// A copy of `p` at U = nU on the quadric's seam (V kept), the parametric side unchanged.
fn seam_copy(p: &PntOn2S, is_reversed: bool, nu: f64, v: f64) -> PntOn2S {
    let mut np = PntOn2S::new();
    np.set_value_pnt(p.value());
    let (u3, v3) = prm_uv(p, is_reversed);
    np.set_value_uv(!is_reversed, nu, v);
    np.set_value_uv(is_reversed, u3, v3);
    np
}

/// InsertSeamVertices: an end vertex on the seam moved to the side of its neighbour (0 or 2 PI); an inner vertex
/// on the seam doubled on the other side (the first such one only). True when a vertex was inserted.
pub(super) fn insert_seam_vertices(
    line: &mut LineOn2S,
    is_reversed: bool,
    vertices: &mut LineOn2S,
    ptypes: &[i32],
    tol2d: f64,
) -> bool {
    let nbp = line.nb_points();
    for ip in 1..=nbp {
        let ipt = ptypes[ip as usize];
        if ipt == 0 {
            continue;
        }
        let a_p = *line.value(ip);
        let (u, v) = quad_uv(&a_p, is_reversed);
        let u = adjust_u(u);
        if !is_seam_parameter(u, tol2d) {
            continue;
        }
        if ip == 1 || ip == nbp {
            let ipp = if ip == 1 { ip + 1 } else { ip - 1 };
            let (u1, _) = quad_uv(line.value(ipp), is_reversed);
            let uu = adjust_u_first(u, u1);
            if (uu - u).abs() >= 1.5 * PI {
                let (u2, v2) = prm_uv(line.value(ip), is_reversed);
                line.set_uv(ip, !is_reversed, uu, v);
                line.set_uv(ip, is_reversed, u2, v2);
            }
        } else {
            let (ipp, ipn) = (ip - 1, ip + 1);
            let (u1, _) = quad_uv(line.value(ipp), is_reversed);
            let (u2, _) = quad_uv(line.value(ipn), is_reversed);
            let u1 = adjust_u(u1);
            let u2 = adjust_u(u2);
            let pnear_zero = u1.abs() < (2.0 * PI - u1).abs();
            let cnear_zero = u.abs() < (2.0 * PI - u).abs();
            if !is_seam_parameter(u2, tol2d) && !is_seam_parameter(u1, tol2d) {
                let nu = if cnear_zero { 2.0 * PI } else { 0.0 };
                let np = seam_copy(&a_p, is_reversed, nu, v);
                if pnear_zero == cnear_zero {
                    line.insert_before(ipn, &np);
                } else {
                    line.insert_before(ip, &np);
                }
                vertices.add(&np);
                return true;
            }
        }
    }
    false
}

/// ToSmooth: on a sphere or a cone, a line end at a pole or the apex gets the U of its neighbours (plus a tiny
/// offset). `d3d` receives the mean 3D step near that end.
pub(super) fn to_smooth(line: &mut LineOn2S, is_reversed: bool, quad: &Quadric, is_first: bool, d3d: &mut f64) -> Result<()> {
    if line.nb_points() <= 10 {
        return Ok(());
    }
    *d3d = 0.0;
    let mut nb_test_pnts = line.nb_points() / 5;
    if nb_test_pnts < 5 {
        nb_test_pnts = 5;
    }
    let startp = if is_first { 2 } else { line.nb_points() - nb_test_pnts - 2 };
    let mut ddu = 0.0;
    let mut ip = startp;
    while ip <= nb_test_pnts {
        let (uc, _) = quad_uv(line.value(ip), is_reversed);
        let (un, _) = quad_uv(line.value(ip + 1), is_reversed);
        ddu += (uc.abs() - un.abs()).abs();
        if ip > startp {
            let dp = line.value(ip).value().distance(line.value(ip - 1).value());
            *d3d += dp;
        }
        ip += 1;
    }
    ddu /= nb_test_pnts as f64 + 1.0;
    *d3d /= nb_test_pnts as f64 + 1.0;
    let n = line.nb_points();
    let index1 = if is_first { 1 } else { n };
    let index2 = if is_first { 2 } else { n - 1 };
    let index3 = if is_first { 3 } else { n - 2 };
    let mut do_u = false;
    let (u1, v1) = quad_uv(line.value(index1), is_reversed);
    let (u2, _) = quad_uv(line.value(index2), is_reversed);
    let (u3, _) = quad_uv(line.value(index3), is_reversed);
    if quad.type_quadric() == SurfaceType::Sphere {
        if (u1.abs() - u2.abs()).abs() > PI / 16.0 {
            do_u = true;
        }
        if do_u
            && (u1.abs() <= 1.0e-9 || (u1 - 2.0 * PI).abs() <= 1.0e-9)
            && !((v1 - PI / 2.0).abs() <= 1.0e-9 || (v1 + PI / 2.0).abs() <= 1.0e-9)
        {
            do_u = false;
        }
    }
    if quad.type_quadric() == SurfaceType::Cone {
        let (_, vapx) = quad.parameters(&quad.cone()?.apex());
        if (u1.abs() - u2.abs()).abs() > PI / 32.0 {
            do_u = true;
        }
        if do_u && (u1.abs() <= 1.0e-9 || (u1 - 2.0 * PI).abs() <= 1.0e-9) && (v1 - vapx).abs() > 1.0e-9 {
            do_u = false;
        }
    }
    if do_u {
        let a = ddu / 10.0;
        let d_u = if 5.0e-8 < a { 5.0e-8 } else { a };
        let u = if u2 > u3 { u2 + d_u } else { u2 - d_u };
        line.set_uv(index1, !is_reversed, u, v1);
    }
    Ok(())
}

/// TestMiddleOnPrm: the middle of the two points (parametric side) is IN or ON the parametric domain.
pub(super) fn test_middle_on_prm(a_p: &PntOn2S, a_v: &PntOn2S, is_reversed: bool, arc_tol: f64, pdomain: &TopolTool) -> bool {
    let (up, vp) = prm_uv(a_p, is_reversed);
    let (uv, vv) = prm_uv(a_v, is_reversed);
    let (um, vm) = ((up + uv) * 0.5, (vp + vv) * 0.5);
    let pos_m = pdomain.classify(&Pnt2d::new(um, vm), arc_tol, true);
    pos_m == State::On || pos_m == State::In
}

/// The vertex equal to `ap` (index, 0 if none), else the nearest one in the quadric's UV (a seam vertex also
/// counted at its conjugate U): (same, near, conjugated, min distance).
fn nearest_vertex(ap: &PntOn2S, vertices: &LineOn2S, is_reversed: bool, tol2d: f64) -> (i32, i32, i32, f64) {
    let (uf, vf) = quad_uv(ap, is_reversed);
    let a2d = Pnt2d::new(uf, vf);
    let mut dist_min = 1.0e100;
    let (mut same, mut near, mut conj) = (0, 0, 0);
    for iv in 1..=vertices.nb_points() {
        let a_v = vertices.value(iv);
        if ap.is_same(a_v, precision::confusion(), precision::p_confusion()) {
            same = iv;
            break;
        }
        let (uv, vv) = quad_uv(a_v, is_reversed);
        let dist = Pnt2d::new(uv, vv).distance(&a2d);
        if dist < dist_min {
            dist_min = dist;
            near = iv;
            if conj != 0 {
                conj = 0;
            }
        }
        if is_seam_parameter(uv, tol2d) {
            let ucv = if uv.abs() < (2.0 * PI - uv).abs() { 2.0 * PI } else { 0.0 };
            let cdist = Pnt2d::new(ucv, vv).distance(&a2d);
            if cdist < dist_min {
                dist_min = cdist;
                conj = iv;
                near = iv;
            }
        }
    }
    (same, near, conj, dist_min)
}

/// One end of VerifyVertices: a seam vertex near the end (and not the end itself) to be added before/after it.
#[allow(clippy::too_many_arguments)]
fn verify_end(
    ap: &PntOn2S,
    vertices: &LineOn2S,
    (same, near, conj, dist_min): (i32, i32, i32, f64),
    is_reversed: bool,
    tol2d: f64,
    arc_tol: f64,
    pdomain: &TopolTool,
    vrt: &mut PntOn2S,
) -> bool {
    if same != 0 || near == 0 {
        return false;
    }
    let a_v = vertices.value(near);
    let (uv, vv) = quad_uv(a_v, is_reversed);
    if !is_seam_parameter(uv, tol2d) {
        return false;
    }
    let ucv = if uv.abs() < (2.0 * PI - uv).abs() { 2.0 * PI } else { 0.0 };
    if !test_middle_on_prm(ap, a_v, is_reversed, arc_tol, pdomain) {
        return false;
    }
    vrt.set_value_pnt(a_v.value());
    let (u2, v2) = prm_uv(a_v, is_reversed);
    vrt.set_value_uv(is_reversed, u2, v2);
    vrt.set_value_uv(!is_reversed, if conj == 0 { uv } else { ucv }, vv);
    let dist3d = vrt.value().distance(ap.value());
    dist3d > 1.5e-7 && dist_min > tol2d
}

/// VerifyVertices: the quadric's U of the vertices within [0, 2 PI], then the seam vertices to add at the ends.
#[allow(clippy::too_many_arguments)]
pub(super) fn verify_vertices(
    line: &LineOn2S,
    is_reversed: bool,
    vertices: &mut LineOn2S,
    tol2d: f64,
    arc_tol: f64,
    pdomain: &TopolTool,
    vrt_f: &mut PntOn2S,
    add_first: &mut bool,
    vrt_l: &mut PntOn2S,
    add_last: &mut bool,
) {
    let nbp = line.nb_points();
    for iv in 1..=vertices.nb_points() {
        let (uv, vv) = quad_uv(vertices.value(iv), is_reversed);
        let uv = adjust_u(uv);
        vertices.set_uv(iv, !is_reversed, uv, vv);
    }
    let a_pf = *line.value(1);
    let a_pl = *line.value(nbp);
    let fs = nearest_vertex(&a_pf, vertices, is_reversed, tol2d);
    let ls = nearest_vertex(&a_pl, vertices, is_reversed, tol2d);
    *add_first = verify_end(&a_pf, vertices, fs, is_reversed, tol2d, arc_tol, pdomain, vrt_f);
    *add_last = verify_end(&a_pl, vertices, ls, is_reversed, tol2d, arc_tol, pdomain, vrt_l);
}

/// AddVertices: the seam vertices found by VerifyVertices put before the first / after the last point when close.
pub(super) fn add_vertices(
    line: &mut LineOn2S,
    vrt_f: &PntOn2S,
    add_first: bool,
    vrt_l: &PntOn2S,
    add_last: bool,
    d3df: f64,
    d3dl: f64,
) -> bool {
    let mut result = false;
    if add_first {
        let df = line.value(1).value().distance(vrt_f.value());
        if d3df * 2.0 > df && df > 1.5e-7 {
            line.insert_before(1, vrt_f);
            result = true;
        }
    }
    if add_last {
        let dl = line.value(line.nb_points()).value().distance(vrt_l.value());
        if d3dl * 2.0 > dl && dl > 1.5e-7 {
            line.add(vrt_l);
            result = true;
        }
    }
    result
}

/// PutIntVertices: the inner points of `result` equal to a vertex become vertices of the (original) line, their
/// parameter the point index, or for a restriction line the parameter on its arc.
pub(super) fn put_int_vertices(line: &mut Line, result: &LineOn2S, the_is_reversed: bool, vertices: &LineOn2S, arc_tol: f64) -> Result<()> {
    let (nbp, nbv) = (result.nb_points(), vertices.nb_points());
    if nbp < 3 {
        return Ok(());
    }
    let mut the_pnt = Point::new();
    for ip in 2..=(nbp - 1) {
        let a_p = *result.value(ip);
        for iv in 1..=nbv {
            if !a_p.is_same(vertices.value(iv), precision::confusion(), precision::p_confusion()) {
                continue;
            }
            let (u1, v1) = a_p.parameters_on_s1();
            let (u2, v2) = a_p.parameters_on_s2();
            the_pnt.set_value_tol(a_p.value(), arc_tol, false);
            the_pnt.set_parameters(u1, v1, u2, v2);
            let mut a_param = ip as f64;
            if let Some(r) = line.as_rline() {
                let an_arc = arc_of_rline(r).ok_or(Error::Failure("PutIntVertices: null arc"))?;
                let a_lin = an_arc.line()?;
                let a_psurf = if the_is_reversed { Pnt2d::new(u1, v1) } else { Pnt2d::new(u2, v2) };
                a_param = elclib::parameter_lin2d(&a_lin, &a_psurf);
            }
            the_pnt.set_parameter(a_param);
            match line {
                Line::W(w) => w.add_vertex(&the_pnt, false),
                Line::R(r) => r.add_vertex(&the_pnt, false),
                _ => {}
            }
        }
    }
    Ok(())
}

/// HasInternals: an inner point of the line equals a vertex.
pub(super) fn has_internals(line: &LineOn2S, vertices: &LineOn2S) -> bool {
    let (nbp, nbv) = (line.nb_points(), vertices.nb_points());
    if nbp < 3 {
        return false;
    }
    for ip in 2..=(nbp - 1) {
        let a_p = line.value(ip);
        for iv in 1..=nbv {
            if a_p.is_same(vertices.value(iv), precision::confusion(), precision::p_confusion()) {
                return true;
            }
        }
    }
    false
}

/// MakeSplitWLine: the walking line of the points ParFirst..ParLast of `wline`, with its two end vertices.
pub(super) fn make_split_wline(
    wline: &WLine,
    tang: bool,
    trans1: TypeTrans,
    trans2: TypeTrans,
    arc_tol: f64,
    par_first: i32,
    par_last: i32,
) -> WLine {
    let sline_src = wline.curve();
    let mut sline = LineOn2S::new();
    for ip in par_first..=par_last {
        sline.add(sline_src.value(ip));
    }
    let n = sline.nb_points();
    let p1 = *sline.value(1);
    let pn = *sline.value(n);
    let mut w = WLine::new(sline, tang, LineTrans::Trans(trans1, trans2));
    w.set_creating_way_info(WLType::ImpPrm);
    let mut tpnt_f = Point::new();
    let (uu1, vv1) = p1.parameters_on_s1();
    let (uu2, vv2) = p1.parameters_on_s2();
    tpnt_f.set_value_tol(p1.value(), arc_tol, false);
    tpnt_f.set_parameters(uu1, vv1, uu2, vv2);
    tpnt_f.set_parameter(1.0);
    w.add_vertex(&tpnt_f, false);
    w.set_first_point(1);
    let mut tpnt_l = Point::new();
    let (uu1, vv1) = pn.parameters_on_s1();
    let (uu2, vv2) = pn.parameters_on_s2();
    tpnt_l.set_value_tol(pn.value(), arc_tol, false);
    tpnt_l.set_parameters(uu1, vv1, uu2, vv2);
    tpnt_l.set_parameter(n as f64);
    w.add_vertex(&tpnt_l, false);
    w.set_last_point(w.nb_vertex());
    w
}

/// SplitOnSegments: with more than 3 vertices, the walking lines between consecutive vertices more than one point
/// apart.
pub(super) fn split_on_segments(
    wline: &WLine,
    tang: bool,
    trans1: TypeTrans,
    trans2: TypeTrans,
    arc_tol: f64,
    segments: &mut Vec<Line>,
) -> bool {
    let mut result = false;
    segments.clear();
    let nbv = wline.nb_vertex();
    if nbv > 3 {
        for iv in 1..nbv {
            let first_par = wline.vertex(iv).parameter_on_line() as i32;
            let last_par = wline.vertex(iv + 1).parameter_on_line() as i32;
            if last_par - first_par <= 1 {
                continue;
            }
            segments.push(Line::W(make_split_wline(wline, tang, trans1, trans2, arc_tol, first_par, last_par)));
            result = true;
        }
    }
    result
}

pub(super) fn is_point_on_boundary(the_toler_2d: f64, the_boundary: f64, the_period: f64, the_param: f64) -> bool {
    let mut a_delta = (the_param - the_boundary).abs();
    if the_period != 0.0 {
        a_delta %= the_period;
        return a_delta < the_toler_2d || (the_period - a_delta) < the_toler_2d;
    }
    a_delta < the_toler_2d
}

/// DetectOfBoundaryAchievement: the point `the_point_index` reaches a bound of the quadric that the previous one
/// did not: it is added to `the_new_line` (brought within half a period of the previous one).
#[allow(clippy::too_many_arguments)]
pub(super) fn detect_of_boundary_achievement(
    the_qsurf: &Surface,
    the_is_reversed: bool,
    the_source_line: &LineOn2S,
    the_point_index: i32,
    the_toler_2d: f64,
    the_new_line: &mut LineOn2S,
    the_is_on_boundary: &mut bool,
) -> Result<()> {
    let a_uperiod = if the_qsurf.is_u_periodic()? { the_qsurf.u_period()? } else { 0.0 };
    let a_vperiod = if the_qsurf.is_v_periodic()? { the_qsurf.v_period()? } else { 0.0 };
    let (a_uf, a_ul) = (the_qsurf.first_u_parameter(), the_qsurf.last_u_parameter());
    let (a_vf, a_vl) = (the_qsurf.first_v_parameter(), the_qsurf.last_v_parameter());
    let a_pprev = the_source_line.value(the_point_index - 1);
    let a_pcurr = *the_source_line.value(the_point_index);
    let (a_uprev, a_vprev) = quad_uv(a_pprev, the_is_reversed);
    let (mut a_ucurr, mut a_vcurr) = quad_uv(&a_pcurr, the_is_reversed);
    let on = |b: f64, p: f64, x: f64| is_point_on_boundary(the_toler_2d, b, p, x);
    if (on(a_uf, a_uperiod, a_ucurr) && !on(a_uf, a_uperiod, a_uprev))
        || (on(a_ul, a_uperiod, a_ucurr) && !on(a_ul, a_uperiod, a_uprev))
        || (on(a_vf, a_vperiod, a_vcurr) && !on(a_vf, a_vperiod, a_vprev))
        || (on(a_vl, a_vperiod, a_vcurr) && !on(a_vl, a_vperiod, a_vprev))
    {
        *the_is_on_boundary = true;
    }
    if *the_is_on_boundary {
        let a_du = a_uprev - a_ucurr;
        let a_dv = a_vprev - a_vcurr;
        if a_uperiod > 0.0 && 2.0 * a_du.abs() > a_uperiod {
            a_ucurr += a_uperiod.copysign(a_du);
        }
        if a_vperiod > 0.0 && 2.0 * a_dv.abs() > a_vperiod {
            a_vcurr += a_vperiod.copysign(a_dv);
        }
        let mut a_point = a_pcurr;
        a_point.set_value_uv(!the_is_reversed, a_ucurr, a_vcurr);
        the_new_line.add(&a_point);
    }
    Ok(())
}

/// The iso-line solve after a seam crossing (AddPointOnUorVIso): on the quadric's U iso 0 (`is_u`, SeamU) or V iso
/// (SeamV), started halfway between `ref_pt` and the next point `next`.
#[allow(clippy::too_many_arguments)]
fn seam_iso_point(
    qsurf: &Surface,
    psurf: &Surface,
    ref_pt: &PntOn2S,
    next: &PntOn2S,
    is_u: bool,
    arc_tol: f64,
    is_reversed: bool,
) -> Result<Option<PntOn2S>> {
    let (a, b, c, d) = ref_pt.parameters();
    let (au0, av0, au_quad_ref, av_quad_ref) = if is_reversed { (a, b, c, d) } else { (c, d, a, b) };
    let (a, b, c, d) = next.parameters();
    let (aup, avp, auq, avq) = if is_reversed { (a, b, c, d) } else { (c, d, a, b) };
    let mut tol = Vector::new(1, 3);
    let mut start = Vector::new(1, 3);
    let mut inf = Vector::new(1, 3);
    let mut sup = Vector::new(1, 3);
    tol[1] = psurf.u_resolution(arc_tol)?;
    tol[2] = psurf.v_resolution(arc_tol)?;
    start[1] = 0.5 * (au0 + aup);
    start[2] = 0.5 * (av0 + avp);
    inf[1] = psurf.first_u_parameter();
    inf[2] = psurf.first_v_parameter();
    sup[1] = psurf.last_u_parameter();
    sup[2] = psurf.last_v_parameter();
    if is_u {
        tol[3] = qsurf.v_resolution(arc_tol)?;
        start[3] = 0.5 * (av_quad_ref + avq);
        inf[3] = qsurf.first_v_parameter();
        sup[3] = qsurf.last_v_parameter();
    } else {
        tol[3] = qsurf.u_resolution(arc_tol)?;
        start[3] = 0.5 * (au_quad_ref + auq);
        inf[3] = qsurf.first_u_parameter();
        sup[3] = qsurf.last_u_parameter();
    }
    special_points::add_point_on_u_or_v_iso(qsurf, psurf, ref_pt, is_u, 0.0, &tol, &start, &inf, &sup, is_reversed)
}

fn put_curve(line: &mut Line, c: &LineOn2S) {
    match line {
        Line::W(w) => w.set_curve(c.clone()),
        Line::R(r) => r.set_curve(Some(c.clone())),
        _ => {}
    }
}

/// DecomposeResult: the line cut at the quadric's seam, poles and bounds; the pieces (or the line itself) appended
/// to `the_lines`. The line's own points are adjusted in place (AdjustLine, InsertSeamVertices act on the shared
/// LineOn2S in OCCT), whether it is decomposed or not. True when it was decomposed.
// OCCT resets the special point type before AddSingularPole may set it again.
#[allow(clippy::too_many_arguments, unused_assignments)]
pub(super) fn decompose_result(
    the_line: &mut Line,
    is_reversed: bool,
    the_quad: &Quadric,
    the_pdomain: &mut TopolTool,
    the_qsurf: &Surface,
    the_psurf: &Surface,
    the_arc_tol: f64,
    the_tol_tang: f64,
    the_lines: &mut Vec<Line>,
) -> Result<bool> {
    if the_line.arc_type() == IType::Restriction {
        if let Some(a_rl) = the_line.as_rline() {
            let an_arc = arc_of_rline(a_rl).ok_or(Error::Failure("DecomposeResult: null arc"))?;
            if an_arc.get_type() != CurveType::Line {
                return Ok(false);
            }
        }
    }
    let a_delta_umax = FRAC_PI_2;
    let (a_tol3d, a_tol2d, a_tol2ds) = (1.0e-10, precision::p_confusion(), precision::p_confusion());
    let a_sline = match &*the_line {
        Line::W(w) => w.curve().clone(),
        Line::R(r) => r.curve().cloned().ok_or(Error::Failure("DecomposeResult: restriction line without points"))?,
        _ => return Err(Error::TypeMismatch("DecomposeResult: not a point line")),
    };
    if a_sline.nb_points() <= 2 {
        return Ok(false);
    }
    let mut a_vline = get_vertices(the_line, a_tol3d, a_tol2d);
    let mut a_ssline = a_sline;
    adjust_line(&mut a_ssline, is_reversed, the_qsurf, a_tol2d);
    if the_line.arc_type() == IType::Walking {
        let mut is_inserted = true;
        while is_inserted {
            let a_nb_pnts = a_ssline.nb_points();
            let mut a_ptypes = vec![0i32; a_nb_pnts as usize + 1];
            search_vertices(&a_ssline, &a_vline, &mut a_ptypes);
            is_inserted = insert_seam_vertices(&mut a_ssline, is_reversed, &mut a_vline, &a_ptypes, a_tol2d);
        }
    }
    // The line's own points are the adjusted ones from here on.
    put_curve(the_line, &a_ssline);
    let ss = a_ssline;

    let a_lindex = ss.nb_points();
    let (mut a_findex, mut a_bindex) = (1i32, 0i32);
    let mut fl_next_line = true;
    let mut has_been_decomposed = false;
    let mut a_pre_point_exist = SpecPntType::None;
    let mut pre_point = PntOn2S::new();
    while fl_next_line {
        fl_next_line = false;
        let mut is_decomposited = false;
        let mut sline = LineOn2S::new();
        if a_lindex <= a_findex && a_pre_point_exist == SpecPntType::None {
            break;
        }
        if a_pre_point_exist != SpecPntType::None {
            let a_ref_pt = *ss.value(a_findex);
            let a_ures = the_qsurf.u_resolution(the_arc_tol)?;
            let a_vres = the_qsurf.v_resolution(the_arc_tol)?;
            let a_tol2d_c = match a_pre_point_exist {
                SpecPntType::Pole => -1.0,
                SpecPntType::SeamV => a_vres,
                SpecPntType::SeamUV => {
                    if a_ures < a_vres {
                        a_vres
                    } else {
                        a_ures
                    }
                }
                _ => a_ures,
            };
            if special_points::continue_after_special_point(
                the_qsurf,
                the_psurf,
                &a_ref_pt,
                a_pre_point_exist,
                a_tol2d_c,
                &mut pre_point,
                is_reversed,
            )? {
                sline.add(&pre_point);
                while a_findex <= a_lindex {
                    if !pre_point.is_same(ss.value(a_findex), the_tol_tang, -1.0) {
                        break;
                    }
                    a_findex += 1;
                }
            } else {
                break;
            }
        }
        a_pre_point_exist = SpecPntType::None;
        let mut k = a_findex;
        while k <= a_lindex {
            if k == a_findex {
                pre_point = *ss.value(k);
                sline.add(&pre_point);
                k += 1;
                continue;
            }
            let mut is_on_boundary = false;
            detect_of_boundary_achievement(the_qsurf, is_reversed, &ss, k, a_tol2d, &mut sline, &mut is_on_boundary)?;
            a_pre_point_exist = is_seam_or_pole(the_qsurf, &ss, is_reversed, k - 1, the_tol_tang, a_delta_umax)?;
            if is_on_boundary && a_pre_point_exist != SpecPntType::PoleSeamU {
                a_pre_point_exist = SpecPntType::None;
            }
            if a_pre_point_exist != SpecPntType::None {
                a_bindex = k;
                is_decomposited = true;
                let a_ref_pt = *ss.value(a_bindex - 1);
                let a_compare_tol3d = precision::confusion();
                let mut a_compare_tol2d = precision::p_confusion();
                let mut a_new_point = a_ref_pt;
                let mut a_last_type = SpecPntType::None;
                if a_pre_point_exist == SpecPntType::SeamUV {
                    a_pre_point_exist = SpecPntType::None;
                    a_last_type = SpecPntType::SeamUV;
                    if let Some(p) =
                        special_points::add_cross_uv_iso_point(the_qsurf, the_psurf, &a_ref_pt, the_tol_tang, is_reversed)?
                    {
                        a_new_point = p;
                    }
                } else if a_pre_point_exist == SpecPntType::SeamV {
                    a_pre_point_exist = SpecPntType::None;
                    a_last_type = SpecPntType::SeamV;
                    if let Some(p) =
                        seam_iso_point(the_qsurf, the_psurf, &a_ref_pt, ss.value(k), false, the_arc_tol, is_reversed)?
                    {
                        a_new_point = p;
                    }
                } else if a_pre_point_exist == SpecPntType::PoleSeamU {
                    a_pre_point_exist = SpecPntType::None;
                    let mut a_vert = Point::new();
                    a_vert.set_pnt_on_2s(&a_ref_pt);
                    a_vert.set_tolerance(the_tol_tang);
                    match special_points::add_singular_pole(the_qsurf, the_psurf, &a_ref_pt, &mut a_vert, is_reversed, false)? {
                        Some(p) => {
                            a_new_point = p;
                            a_pre_point_exist = SpecPntType::Pole;
                            a_last_type = SpecPntType::Pole;
                            if is_on_boundary {
                                is_on_boundary = false;
                                sline.remove_point(sline.nb_points());
                            }
                            a_compare_tol2d = -1.0;
                        }
                        None => a_pre_point_exist = SpecPntType::SeamU,
                    }
                }
                if a_pre_point_exist == SpecPntType::SeamU {
                    a_pre_point_exist = SpecPntType::None;
                    a_last_type = SpecPntType::SeamU;
                    if let Some(p) =
                        seam_iso_point(the_qsurf, the_psurf, &a_ref_pt, ss.value(k), true, the_arc_tol, is_reversed)?
                    {
                        a_new_point = p;
                    }
                }
                if !a_new_point.is_same(&a_ref_pt, a_compare_tol3d, a_compare_tol2d) {
                    if is_on_boundary {
                        break;
                    }
                    sline.add(&a_new_point);
                    a_pre_point_exist = a_last_type;
                    pre_point = a_new_point;
                } else if is_on_boundary || sline.nb_points() == 1 {
                    pre_point = a_ref_pt;
                    a_pre_point_exist = if is_on_boundary { SpecPntType::None } else { a_last_type };
                }
                break;
            }
            pre_point = *ss.value(k);
            if is_on_boundary {
                a_bindex = k;
                is_decomposited = true;
                a_pre_point_exist = SpecPntType::None;
                break;
            }
            sline.add(ss.value(k));
            k += 1;
        }
        if sline.nb_points() == 1 {
            fl_next_line = true;
            if a_findex < a_bindex {
                a_findex = a_bindex;
            }
            continue;
        }
        let mut a_vf = PntOn2S::new();
        let mut a_vl = PntOn2S::new();
        let (mut add_vf, mut add_vl) = (false, false);
        verify_vertices(
            &sline,
            is_reversed,
            &mut a_vline,
            a_tol2ds,
            the_arc_tol,
            the_pdomain,
            &mut a_vf,
            &mut add_vf,
            &mut a_vl,
            &mut add_vl,
        );
        let has_int = has_internals(&sline, &a_vline);
        let (mut d3f, mut d3l) = (0.0, 0.0);
        to_smooth(&mut sline, is_reversed, the_quad, true, &mut d3f)?;
        to_smooth(&mut sline, is_reversed, the_quad, false, &mut d3l)?;
        if (add_vf || add_vl) && add_vertices(&mut sline, &a_vf, add_vf, &a_vl, add_vl, d3f, d3l) {
            to_smooth(&mut sline, is_reversed, the_quad, true, &mut d3f)?;
            to_smooth(&mut sline, is_reversed, the_quad, false, &mut d3l)?;
        }
        if the_line.arc_type() == IType::Walking {
            let (t1, t2) = (the_line.transition_on_s1(), the_line.transition_on_s2());
            let n = sline.nb_points();
            let (p1, pn) = (*sline.value(1), *sline.value(n));
            let mut wl = Line::W(WLine::new(sline.clone(), false, LineTrans::Trans(t1, t2)));
            let w = wl.as_wline_mut().unwrap();
            w.set_creating_way_info(WLType::ImpPrm);
            let mut a_tpnt_f = Point::new();
            let (u1, v1, u2, v2) = p1.parameters();
            a_tpnt_f.set_value_tol(p1.value(), the_arc_tol, false);
            a_tpnt_f.set_parameters(u1, v1, u2, v2);
            a_tpnt_f.set_parameter(1.0);
            w.add_vertex(&a_tpnt_f, false);
            w.set_first_point(1);
            if has_int {
                put_int_vertices(&mut wl, &sline, is_reversed, &a_vline, the_arc_tol)?;
            }
            let w = wl.as_wline_mut().unwrap();
            let mut a_tpnt_l = Point::new();
            let (u1, v1, u2, v2) = pn.parameters();
            a_tpnt_l.set_value_tol(pn.value(), the_arc_tol, false);
            a_tpnt_l.set_parameters(u1, v1, u2, v2);
            a_tpnt_l.set_parameter(n as f64);
            w.add_vertex(&a_tpnt_l, false);
            w.set_last_point(w.nb_vertex());
            let mut segm = Vec::new();
            let is_splited = split_on_segments(w, false, t1, t2, the_arc_tol, &mut segm);
            if !is_splited {
                the_lines.push(wl);
            } else {
                the_lines.extend(segm);
            }
        } else {
            if !is_decomposited && !has_been_decomposed {
                the_lines.push(the_line.clone());
                return Ok(has_been_decomposed);
            }
            let mut a_rline = the_line.as_rline().unwrap().clone();
            a_rline.clear_vertexes();
            a_rline.set_curve(Some(sline.clone()));
            let mut rl = Line::R(a_rline);
            if has_int {
                put_int_vertices(&mut rl, &sline, is_reversed, &a_vline, the_arc_tol)?;
            }
            let Line::R(mut a_rline) = rl else { unreachable!() };
            let an_arc = arc_of_rline(&a_rline).cloned().ok_or(Error::Failure("DecomposeResult: null arc"))?;
            let (mut a_fpar, mut a_lpar) = (an_arc.first_parameter(), an_arc.last_parameter());
            let a_rfirst = *sline.value(1);
            let a_rlast = *sline.value(sline.nb_points());
            let a_lin = an_arc.line()?;
            let mut a_tpnt = Point::new();
            for a_fl_index in 0..2 {
                let pr = if a_fl_index == 0 { &a_rfirst } else { &a_rlast };
                let (u1, v1, u2, v2) = pr.parameters();
                let a_spnt = *pr.value();
                let a_psurf = if is_reversed { Pnt2d::new(u1, v1) } else { Pnt2d::new(u2, v2) };
                let mut a_par = elclib::parameter_lin2d(&a_lin, &a_psurf);
                if a_fl_index == 0 {
                    a_fpar = if a_fpar < a_par { a_par } else { a_fpar };
                    a_par = a_fpar;
                } else {
                    a_lpar = if a_par < a_lpar { a_par } else { a_lpar };
                    a_par = a_lpar;
                }
                a_tpnt.set_parameter(a_par);
                a_tpnt.set_value_tol(&a_spnt, the_arc_tol, false);
                a_tpnt.set_parameters(u1, v1, u2, v2);
                a_rline.add_vertex(&a_tpnt, false);
            }
            if a_lpar - a_fpar > precision::p_confusion() {
                a_rline.set_first_point(1);
                a_rline.set_last_point(a_rline.nb_vertex());
                // anArc->Trim(aFPar, aLPar, theArcTol): the trimmed copy is discarded.
                the_lines.push(Line::R(a_rline));
            }
        }
        if is_decomposited {
            a_findex = a_bindex;
            fl_next_line = true;
            has_been_decomposed = true;
        }
    }
    Ok(has_been_decomposed)
}
