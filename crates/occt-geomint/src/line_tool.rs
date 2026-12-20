//! Port of GeomInt_LineTool.hxx, .cxx.

use crate::error::{Error, Result};
use crate::line_constructor::LineConstructor;
use occt_bspl::epsilon;
use occt_extrema2::ext_ps::ExtPS;
use occt_geom::GeomSurface;
use occt_gp::gp::resolution;
use occt_gp::{precision, Pnt, Pnt2d, Vec2d};
use occt_intss::adaptor::Surface;
use occt_intss::intpatch::line::{IType, Line, LineTrans};
use occt_intss::intpatch::point::Point;
use occt_intss::intpatch::wline::WLine;
use occt_intss::intsurf::{LineOn2S, PntOn2S};
use std::f64::consts::PI;

fn surface_bounds(s: &Surface) -> (f64, f64, f64, f64) {
    match s {
        Surface::Geom(g) => g.surface().map(|gs| gs.bounds()).unwrap_or((s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter())),
        Surface::Transformed(t) => t.geom_surface().map(|gs| gs.bounds()).unwrap_or((s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter())),
        _ => (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter()),
    }
}

/// Private ProjectPointOnSurf helper in GeomInt_LineTool.cxx (uses occt-extrema2::ExtPS).
struct ProjectPointOnSurf {
    is_done: bool,
    index: i32,
    ext_ps: Option<ExtPS>,
}

impl ProjectPointOnSurf {
    fn new() -> Self {
        ProjectPointOnSurf { is_done: false, index: 0, ext_ps: None }
    }

    fn init(&mut self, surf: &Surface, umin: f64, usup: f64, vmin: f64, vsup: f64) -> Result<()> {
        let tol = precision::p_confusion();
        let mut ext = ExtPS::empty(surf);
        ext.initialize(surf, umin, usup, vmin, vsup, tol, tol)?;
        self.ext_ps = Some(ext);
        self.is_done = false;
        Ok(())
    }

    fn perform(&mut self, p: &Pnt) -> Result<()> {
        let Some(ext) = self.ext_ps.as_mut() else {
            return Ok(());
        };
        ext.perform(p)?;
        let nb = ext.nb_ext()?;
        self.is_done = ext.is_done() && nb > 0;
        if self.is_done {
            let mut dist2_min = ext.square_distance(1)?;
            self.index = 1;
            for i in 2..=nb {
                let d2 = ext.square_distance(i)?;
                if d2 < dist2_min {
                    dist2_min = d2;
                    self.index = i;
                }
            }
        }
        Ok(())
    }

    fn is_done(&self) -> bool {
        self.is_done
    }

    fn lower_distance_parameters(&self) -> Result<(f64, f64)> {
        if !self.is_done {
            return Err(Error::NotDone("GeomInt_LineTool::ProjectPointOnSurf::LowerDistanceParameters"));
        }
        Ok(self.ext_ps.as_ref().unwrap().point(self.index)?.parameter())
    }

    fn lower_distance(&self) -> Result<f64> {
        if !self.is_done {
            return Err(Error::NotDone("GeomInt_LineTool::ProjectPointOnSurf::LowerDistance"));
        }
        Ok(self.ext_ps.as_ref().unwrap().square_distance(self.index)?.sqrt())
    }
}

fn adjust_periodic_local(parameter: f64, parmin: f64, parmax: f64, period: f64) -> (f64, f64) {
    let mut aresult = parameter;
    let mut offset = 0.0;
    if !(period > 0.0 && period.is_finite() && aresult.is_finite() && parmin.is_finite() && parmax.is_finite()) {
        return (aresult, offset);
    }
    if aresult < parmin {
        if parmin - aresult > 16.0 * period {
            let k = ((parmin - aresult) / period).floor();
            aresult += k * period;
            offset += k * period;
        }
        for _ in 0..32 {
            if aresult >= parmin {
                break;
            }
            aresult += period;
            offset += period;
        }
    }
    if aresult > parmax {
        if aresult - parmax > 16.0 * period {
            let k = ((aresult - parmax) / period).floor();
            aresult -= k * period;
            offset -= k * period;
        }
        for _ in 0..32 {
            if aresult <= parmax {
                break;
            }
            aresult -= period;
            offset -= period;
        }
    }
    (aresult, offset)
}

fn is_point_on_boundary(parameter: f64, first_b: f64, second_b: f64, resolution: f64) -> (bool, bool) {
    if (parameter - first_b).abs() < resolution {
        return (true, true);
    }
    if (parameter - second_b).abs() < resolution {
        return (true, false);
    }
    (false, true)
}

fn find_point(first: &Pnt2d, last: &Pnt2d, umin: f64, umax: f64, vmin: f64, vmax: f64) -> Option<Pnt2d> {
    let a_vec = Vec2d::from_points(first, last);
    for i in 0..4 {
        let (other_vec, other_normal, aprojpoint) = if (i % 2) == 0 {
            let mut p = *last;
            if i < 2 {
                p.set_x(umin);
            } else {
                p.set_x(umax);
            }
            (Vec2d::new(0.0, 1.0), Vec2d::new(1.0, 0.0), p)
        } else {
            let mut p = *last;
            if i < 2 {
                p.set_y(vmin);
            } else {
                p.set_y(vmax);
            }
            (Vec2d::new(1.0, 0.0), Vec2d::new(0.0, 1.0), p)
        };
        let mut anormvec = a_vec;
        let _ = anormvec.normalize();
        let adot1 = anormvec.dot(&other_normal);
        if adot1.abs() < precision::angular() {
            continue;
        }
        let adist = if (i % 2) == 0 {
            if i < 2 { (last.x() - umin).abs() } else { (last.x() - umax).abs() }
        } else if i < 2 {
            (last.y() - vmin).abs()
        } else {
            (last.y() - vmax).abs()
        };
        let mut anoffset = adist * other_vec.dot(&anormvec) / adot1;
        for j in 0..2 {
            anoffset = if j == 0 { anoffset } else { -anoffset };
            let xy = aprojpoint.xy().added(other_vec.xy().multiplied(anoffset));
            let acurpoint = Pnt2d::from_xy(xy);
            let acurvec = Vec2d::from_points(last, &acurpoint);
            let a_dot_x = a_vec.dot(&acurvec);
            let an_angle_x = a_vec.angle(&acurvec).unwrap_or(f64::NAN);
            let a_pc = precision::p_confusion();
            if a_dot_x > 0.0 && an_angle_x.abs() < a_pc {
                if (i % 2) == 0 {
                    if acurpoint.y() >= vmin && acurpoint.y() <= vmax {
                        return Some(acurpoint);
                    }
                } else if acurpoint.x() >= umin && acurpoint.x() <= umax {
                    return Some(acurpoint);
                }
            }
        }
    }
    None
}

/// GeomInt_LineTool::NbVertex
pub fn nb_vertex(l: &Line) -> i32 {
    l.nb_vertex()
}

/// GeomInt_LineTool::Vertex (1-based)
pub fn vertex(l: &Line, i: i32) -> &Point {
    l.vertex(i)
}

/// GeomInt_LineTool::FirstParameter
pub fn first_parameter(l: &Line) -> Result<f64> {
    let typl = l.base().arc_type();
    match typl {
        IType::Analytic => {
            let alin = l.as_aline().unwrap();
            if alin.has_first_point() {
                return Ok(alin.first_point()?.parameter_on_line());
            }
            let (mut firstp, included) = alin.first_parameter()?;
            if !included {
                firstp += epsilon(firstp);
            }
            Ok(firstp)
        }
        IType::Restriction => {
            let rlin = l.as_rline().unwrap();
            if rlin.has_first_point() {
                Ok(rlin.first_point()?.parameter_on_line())
            } else {
                Ok(-precision::infinite())
            }
        }
        IType::Walking => {
            let wlin = l.as_wline().unwrap();
            if wlin.has_first_point() {
                Ok(wlin.first_point()?.parameter_on_line())
            } else {
                Ok(1.0)
            }
        }
        _ => {
            let glin = l.as_gline().unwrap();
            if glin.has_first_point() {
                return Ok(glin.first_point()?.parameter_on_line());
            }
            match typl {
                IType::Lin | IType::Parabola | IType::Hyperbola => Ok(-precision::infinite()),
                _ => Ok(0.0),
            }
        }
    }
}

/// GeomInt_LineTool::LastParameter
pub fn last_parameter(l: &Line) -> Result<f64> {
    let typl = l.base().arc_type();
    match typl {
        IType::Analytic => {
            let alin = l.as_aline().unwrap();
            if alin.has_last_point() {
                return Ok(alin.last_point()?.parameter_on_line());
            }
            let (mut lastp, included) = alin.last_parameter()?;
            if !included {
                lastp -= epsilon(lastp);
            }
            Ok(lastp)
        }
        IType::Restriction => {
            let rlin = l.as_rline().unwrap();
            if rlin.has_last_point() {
                Ok(rlin.last_point()?.parameter_on_line())
            } else {
                Ok(precision::infinite())
            }
        }
        IType::Walking => {
            let wlin = l.as_wline().unwrap();
            if wlin.has_last_point() {
                Ok(wlin.last_point()?.parameter_on_line())
            } else {
                Ok(wlin.nb_pnts() as f64)
            }
        }
        _ => {
            let glin = l.as_gline().unwrap();
            if glin.has_last_point() {
                return Ok(glin.last_point()?.parameter_on_line());
            }
            match typl {
                IType::Lin | IType::Parabola | IType::Hyperbola => Ok(precision::infinite()),
                IType::Circle | IType::Ellipse => Ok(2.0 * PI),
                _ => Ok(0.0),
            }
        }
    }
}

/// GeomInt_LineTool::DecompositionOfWLine
/// Returns `(decomposed, new_lines)`.
pub fn decomposition_of_wline(
    wline: &WLine,
    surface1: &Surface,
    surface2: &Surface,
    tol_sum: f64,
    lconstructor: &LineConstructor,
) -> Result<(bool, Vec<WLine>)> {
    let mut new_lines: Vec<WLine> = Vec::new();
    let nb_parts = lconstructor.nb_parts()?;
    let nb_pnts = wline.nb_pnts();
    if nb_pnts == 0 || nb_parts == 0 {
        return Ok((false, new_lines));
    }
    let a_tol = precision::confusion();
    let gp_res = resolution();

    let (u1min, u1max, v1min, v1max) = surface_bounds(surface1);
    let mut prj1 = ProjectPointOnSurf::new();
    prj1.init(surface1, u1min, u1max, v1min, v1max)?;

    let (u2min, u2max, v2min, v2max) = surface_bounds(surface2);
    let mut prj2 = ProjectPointOnSurf::new();
    prj2.init(surface2, u2min, u2max, v2min, v2max)?;

    // 1-based arrays: slot 0 unused.
    let mut array_of_lines: Vec<Vec<i32>> = vec![Vec::new()];
    let mut array_of_line_type: Vec<bool> = vec![false];
    let mut list_of_point_index: Vec<i32> = Vec::new();
    let mut prev_on_boundary = false;

    for pit in 1..=nb_pnts {
        let a_point = wline.point(pit);
        let mut cur_on_boundary = false;
        for i in 0..2 {
            let gasurf = if i == 0 { surface1 } else { surface2 };
            let (umin, umax, vmin, vmax) = surface_bounds(gasurf);
            for j in 0..2 {
                let is_periodic = if j == 0 { gasurf.is_u_periodic()? } else { gasurf.is_v_periodic()? };
                if !is_periodic {
                    continue;
                }
                let res = if j == 0 { gasurf.u_resolution(a_tol)? } else { gasurf.v_resolution(a_tol)? };
                let period = if j == 0 { gasurf.u_period()? } else { gasurf.v_period()? };
                let (lo, hi) = if j == 0 { (umin, umax) } else { (vmin, vmax) };
                let (u, v) = if i == 0 { a_point.parameters_on_s1() } else { a_point.parameters_on_s2() };
                let param = if j == 0 { u } else { v };
                let (adj, _) = adjust_periodic_local(param, lo, hi, period);
                let (on_b, _) = is_point_on_boundary(adj, lo, hi, res);
                if on_b {
                    cur_on_boundary = true;
                    break;
                }
            }
            if cur_on_boundary {
                break;
            }
        }
        if cur_on_boundary != prev_on_boundary {
            if !list_of_point_index.is_empty() {
                array_of_lines.push(std::mem::take(&mut list_of_point_index));
                array_of_line_type.push(prev_on_boundary);
            }
            prev_on_boundary = cur_on_boundary;
        }
        list_of_point_index.push(pit);
    }
    if !list_of_point_index.is_empty() {
        array_of_lines.push(list_of_point_index);
        array_of_line_type.push(prev_on_boundary);
    }
    let nblines = array_of_lines.len() - 1;
    if nblines <= 1 {
        return Ok((false, new_lines));
    }

    // Correct wlines
    let mut array_of_line_ends: Vec<Vec<usize>> = vec![Vec::new(); nblines + 1];
    let mut seq_of_pnt: Vec<PntOn2S> = Vec::new();

    for i in 1..=nblines {
        if array_of_line_type[i] {
            continue;
        }
        let list_of_index = &array_of_lines[i];
        if list_of_index.len() < 2 {
            continue;
        }
        let mut list_of_fl: Vec<usize> = Vec::new();
        for j in 0..2 {
            let neigh_idx = if j == 0 { i - 1 } else { i + 1 };
            if neigh_idx < 1 || neigh_idx > nblines || !array_of_line_type[neigh_idx] {
                continue;
            }
            let neighbour = &array_of_lines[neigh_idx];
            let an_index = if j == 0 { *neighbour.last().unwrap() } else { neighbour[0] };
            let a_point = wline.point(an_index);
            let mut a_new_p = *a_point;

            for surfit in 0..2 {
                let gasurf = if surfit == 0 { surface1 } else { surface2 };
                let umin = gasurf.first_u_parameter();
                let umax = gasurf.last_u_parameter();
                let vmin = gasurf.first_v_parameter();
                let vmax = gasurf.last_v_parameter();
                let (u, v) = if surfit == 0 { a_new_p.parameters_on_s1() } else { a_new_p.parameters_on_s2() };
                let mut nbboundaries = 0;
                let mut is_u_boundary = false;
                let mut is_first_boundary = false;

                for parit in 0..2 {
                    let is_periodic = if parit == 0 { gasurf.is_u_periodic()? } else { gasurf.is_v_periodic()? };
                    let res = if parit == 0 { gasurf.u_resolution(a_tol)? } else { gasurf.v_resolution(a_tol)? };
                    let (lo, hi) = if parit == 0 { (umin, umax) } else { (vmin, vmax) };
                    let param = if parit == 0 { u } else { v };
                    let test_par = if !is_periodic {
                        param
                    } else {
                        let period = if parit == 0 { gasurf.u_period()? } else { gasurf.v_period()? };
                        adjust_periodic_local(param, lo, hi, period).0
                    };
                    let (on_b, on_first) = is_point_on_boundary(test_par, lo, hi, res);
                    if on_b {
                        is_u_boundary = parit == 0;
                        is_first_boundary = on_first;
                        nbboundaries += 1;
                    }
                }

                let mut compute_line_end = false;
                if nbboundaries == 2 {
                    compute_line_end = true;
                } else if nbboundaries == 1 {
                    let is_periodic = if is_u_boundary { gasurf.is_u_periodic()? } else { gasurf.is_v_periodic()? };
                    if is_periodic {
                        let (lo, hi) = if is_u_boundary { (umin, umax) } else { (vmin, vmax) };
                        let period = if is_u_boundary { gasurf.u_period()? } else { gasurf.v_period()? };
                        let param = if is_u_boundary { u } else { v };
                        let (adj, offset) = adjust_periodic_local(param, lo, hi, period);
                        let adist = if is_first_boundary { (adj - lo).abs() } else { (adj - hi).abs() };
                        let another_par = (if is_first_boundary { hi - adist } else { lo + adist }) + offset;
                        let neigh_pt_idx = if j == 0 { list_of_index[0] } else { *list_of_index.last().unwrap() };
                        let neigh_pt = wline.point(neigh_pt_idx);
                        let (nu1, nv1) = if surfit == 0 { neigh_pt.parameters_on_s1() } else { neigh_pt.parameters_on_s2() };
                        let adist1 = if is_u_boundary { (nu1 - u).abs() } else { (nv1 - v).abs() };
                        let adist2 = if is_u_boundary { (nu1 - another_par).abs() } else { (nv1 - another_par).abs() };
                        compute_line_end = true;
                        let mut check_angle1 = false;
                        let mut check_angle2 = false;
                        let mut new_vec = Vec2d::default();
                        let anew_u = if is_u_boundary { another_par } else { u };
                        let anew_v = if is_u_boundary { v } else { another_par };
                        if (adist1 - adist2) > precision::p_confusion() && adist2 < period / 4.0 {
                            check_angle1 = true;
                            new_vec = Vec2d::from_points(&Pnt2d::new(nu1, nv1), &Pnt2d::new(anew_u, anew_v));
                            if new_vec.square_magnitude() < gp_res * gp_res {
                                a_new_p.set_value_uv(surfit == 0, anew_u, anew_v);
                                check_angle1 = false;
                            }
                        } else if adist1 < period / 4.0 {
                            check_angle2 = true;
                            new_vec = Vec2d::from_points(&Pnt2d::new(nu1, nv1), &Pnt2d::new(u, v));
                            if new_vec.square_magnitude() < gp_res * gp_res {
                                check_angle2 = false;
                            }
                        }
                        if check_angle1 || check_angle2 {
                            let mut idx_other = neigh_pt_idx;
                            while idx_other <= *list_of_index.last().unwrap() && idx_other >= list_of_index[0] {
                                idx_other = if j == 0 { idx_other + 1 } else { idx_other - 1 };
                                let prev_pt = wline.point(idx_other);
                                let (nu2, nv2) = if surfit == 0 { prev_pt.parameters_on_s1() } else { prev_pt.parameters_on_s2() };
                                let vec_old = Vec2d::from_points(&Pnt2d::new(nu2, nv2), &Pnt2d::new(nu1, nv1));
                                if vec_old.square_magnitude() <= gp_res * gp_res {
                                    continue;
                                }
                                let angle = new_vec.angle(&vec_old).unwrap_or(f64::NAN);
                                if angle.abs() < PI * 0.25 && new_vec.dot(&vec_old) > 0.0 {
                                    if check_angle1 {
                                        let mut tmp = a_new_p;
                                        tmp.set_value_uv(surfit == 0, anew_u, anew_v);
                                        let (tu1, tv1, tu2, tv2) = tmp.parameters();
                                        let p1 = surface1.value(tu1, tv1)?;
                                        let p2 = surface2.value(tu2, tv2)?;
                                        let p0 = a_point.value();
                                        if p0.is_equal(&p1, a_tol) && p0.is_equal(&p2, a_tol) && p1.is_equal(&p2, a_tol) {
                                            compute_line_end = false;
                                            a_new_p.set_value_uv(surfit == 0, anew_u, anew_v);
                                        }
                                    }
                                    if check_angle2 {
                                        compute_line_end = false;
                                    }
                                }
                                break;
                            }
                        }
                    }
                }

                if compute_line_end {
                    let neigh_idx1 = if j == 0 { list_of_index[0] } else { *list_of_index.last().unwrap() };
                    let neigh_pt = wline.point(neigh_idx1);
                    let (nu1, nv1) = if surfit == 0 { neigh_pt.parameters_on_s1() } else { neigh_pt.parameters_on_s2() };
                    let ap1 = Pnt2d::new(nu1, nv1);
                    let mut ap2 = ap1;
                    let mut neigh_idx2 = neigh_idx1;
                    while neigh_idx2 <= *list_of_index.last().unwrap() && neigh_idx2 >= list_of_index[0] {
                        neigh_idx2 = if j == 0 { neigh_idx2 + 1 } else { neigh_idx2 - 1 };
                        let prev_pt = wline.point(neigh_idx2);
                        let (nu2, nv2) = if surfit == 0 { prev_pt.parameters_on_s1() } else { prev_pt.parameters_on_s2() };
                        ap2.set_x(nu2);
                        ap2.set_y(nv2);
                        if ap1.square_distance(&ap2) > gp_res * gp_res {
                            break;
                        }
                    }
                    if let Some(new_pt) = find_point(&ap2, &ap1, umin, umax, vmin, vmax) {
                        let (proj, surf) = if surfit == 0 { (&mut prj2, surface1) } else { (&mut prj1, surface2) };
                        let p3d = surf.value(new_pt.x(), new_pt.y())?;
                        proj.perform(&p3d)?;
                        if proj.is_done() && proj.lower_distance()? < tol_sum {
                            let (fu, fv) = proj.lower_distance_parameters()?;
                            if surfit == 0 {
                                a_new_p.set_value(&p3d, new_pt.x(), new_pt.y(), fu, fv);
                            } else {
                                a_new_p.set_value(&p3d, fu, fv, new_pt.x(), new_pt.y());
                            }
                        }
                    }
                }
            }
            seq_of_pnt.push(a_new_p);
            list_of_fl.push(seq_of_pnt.len() - 1);
        }
        array_of_line_ends[i] = list_of_fl;
    }

    // Split wlines
    for j in 1..=nb_parts {
        let (fprm, lprm) = lconstructor.part(j)?;
        let ifprm = fprm as i32;
        let ilprm = lprm as i32;
        let mut line_on_2s = LineOn2S::new();

        for i in 1..=nblines {
            if array_of_line_type[i] {
                continue;
            }
            let list_of_index = &array_of_lines[i];
            if list_of_index.len() < 2 {
                continue;
            }
            let list_of_fl = &array_of_line_ends[i];
            let mut has_first = list_of_fl.len() == 2;
            let mut has_last = list_of_fl.len() == 2;
            if !has_first && !list_of_fl.is_empty() {
                has_first = i != 1;
            }
            if !has_last && !list_of_fl.is_empty() {
                has_last = i != nblines;
            }
            let first_val = list_of_index[0];
            let last_val = *list_of_index.last().unwrap();
            let first_inside = ifprm >= first_val && ifprm <= last_val;
            let last_inside = ilprm >= first_val && ilprm <= last_val;

            if !first_inside && !last_inside {
                if ifprm < first_val && ilprm > last_val {
                    if has_first {
                        line_on_2s.add(&seq_of_pnt[list_of_fl[0]]);
                    }
                    for &idx in list_of_index {
                        line_on_2s.add(wline.point(idx));
                    }
                    if has_last {
                        line_on_2s.add(&seq_of_pnt[*list_of_fl.last().unwrap()]);
                    }
                    let mut is_end = true;
                    let neigh = i + 1;
                    if neigh <= nblines && array_of_line_type[neigh] && array_of_lines[neigh].is_empty() {
                        is_end = false;
                    }
                    if is_end {
                        if line_on_2s.nb_points() > 1 {
                            let mut wl = WLine::new(line_on_2s, false, LineTrans::Undecided);
                            wl.set_creating_way_info(wline.get_creating_way());
                            new_lines.push(wl);
                        }
                        line_on_2s = LineOn2S::new();
                    }
                }
                continue;
            }

            if first_inside && last_inside {
                for &idx in list_of_index {
                    if idx < ifprm || idx > ilprm {
                        continue;
                    }
                    line_on_2s.add(wline.point(idx));
                }
            } else {
                if first_inside {
                    for &idx in list_of_index {
                        if idx < ifprm {
                            continue;
                        }
                        line_on_2s.add(wline.point(idx));
                    }
                    if has_last {
                        line_on_2s.add(&seq_of_pnt[*list_of_fl.last().unwrap()]);
                    }
                    let mut is_end = true;
                    let neigh = i + 1;
                    if neigh <= nblines && array_of_line_type[neigh] && array_of_lines[neigh].is_empty() {
                        is_end = false;
                    }
                    if is_end {
                        if line_on_2s.nb_points() > 1 {
                            let mut wl = WLine::new(line_on_2s, false, LineTrans::Undecided);
                            wl.set_creating_way_info(wline.get_creating_way());
                            new_lines.push(wl);
                        }
                        line_on_2s = LineOn2S::new();
                    }
                }
                if last_inside {
                    if has_first {
                        line_on_2s.add(&seq_of_pnt[list_of_fl[0]]);
                    }
                    for &idx in list_of_index {
                        if idx > ilprm {
                            continue;
                        }
                        line_on_2s.add(wline.point(idx));
                    }
                }
            }
        }
        if line_on_2s.nb_points() > 1 {
            let mut wl = WLine::new(line_on_2s, false, LineTrans::Undecided);
            wl.set_creating_way_info(wline.get_creating_way());
            new_lines.push(wl);
        }
    }

    // cda002/I3
    for j in 1..=nb_parts {
        let (fprm, lprm) = lconstructor.part(j)?;
        let ifprm = fprm as i32;
        let ilprm = lprm as i32;
        if ilprm - ifprm == 1 {
            for i in 1..=nblines {
                if array_of_line_type[i] {
                    continue;
                }
                let list_of_index = &array_of_lines[i];
                if list_of_index.len() == 1 {
                    let idx = list_of_index[0];
                    if idx == ifprm || idx == ilprm {
                        let mut line_on_2s = LineOn2S::new();
                        line_on_2s.add(wline.point(ifprm));
                        line_on_2s.add(wline.point(ilprm));
                        let mut wl = WLine::new(line_on_2s, false, LineTrans::Undecided);
                        wl.set_creating_way_info(wline.get_creating_way());
                        new_lines.push(wl);
                    }
                }
            }
        }
    }
    Ok((true, new_lines))
}
