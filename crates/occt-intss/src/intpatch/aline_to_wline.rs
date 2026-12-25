//! Port of IntPatch_ALineToWLine.hxx/.cxx: samples an analytic line (IntPatch_ALine) of two quadrics into walking
//! lines (IntPatch_WLine), with the poles of spheres, the apices of cones and the seams handled through
//! [`crate::intpatch::special_points`].

use crate::adaptor::Surface;
use crate::intpatch::aline::ALine;
use crate::intpatch::line::{curvature_radius_of_inters_line, Line, LineTrans};
use crate::intpatch::point::Point;
use crate::intpatch::special_points::{
    add_cross_uv_iso_point, add_singular_pole, adjust_point_and_vertex, continue_after_special_point, SpecPntType,
};
use crate::intpatch::wline::{WLType, WLine};
use crate::intsurf::quadric::Quadric;
use crate::intsurf::util::set_period;
use crate::intsurf::{LineOn2S, PntOn2S, TypeTrans};
use crate::Result;
use occt_geom::SurfaceType;
use occt_gp::precision::{self, REAL_LAST};
use occt_gp::{Pnt, Vec3, XYZ};
use occt_math::poly::epsilon;
use std::f64::consts::PI;

/// AddPointIntoLine: appends `point` unless it is the line's last point, after moving it by whole periods next to
/// that last point (and `vertex` with it).
fn add_point_into_line(line: &mut LineOn2S, periods: &[f64; 4], point: &mut PntOn2S, vertex: Option<&mut Point>) {
    if line.nb_points() > 0 {
        let last = *line.value(line.nb_points());
        if point.is_same(&last, precision::confusion(), -1.0) {
            return;
        }
        adjust_point_and_vertex(&last, periods, point, vertex);
    }
    line.add(point);
}

/// AddVertexPoint
fn add_vertex_point(line: &mut LineOn2S, vertex: &mut Point, periods: &[f64; 4]) {
    let mut apex = *vertex.pnt_on_2s();
    add_point_into_line(line, periods, &mut apex, Some(vertex));
}

/// IsPoleOrSeam: adds `vertex` to `line` as a pole/apex, seam or plain point; returns its kind and the
/// surface (1 or 2, 0 for none) holding the special point.
fn is_pole_or_seam(
    s1: &Surface,
    s2: &Surface,
    p_iso_ref: &PntOn2S,
    line: &mut LineOn2S,
    vertex: &mut Point,
    periods: &[f64; 4],
    tol3d: f64,
) -> Result<(SpecPntType, i32)> {
    for i in 0..2 {
        let reversed = i > 0;
        let (q, p) = if reversed { (s2, s1) } else { (s1, s2) };
        let typ = q.get_type()?;
        let mut added_type = SpecPntType::None;
        let mut apex = PntOn2S::new();
        // The switch with its fall-throughs: sphere/cone -> torus test -> cylinder.
        let mut seam = false;
        match typ {
            SurfaceType::Sphere | SurfaceType::Cone => {
                if let Some(a) = add_singular_pole(q, p, p_iso_ref, vertex, reversed, true)? {
                    apex = a;
                    added_type = SpecPntType::Pole;
                } else {
                    seam = true;
                }
            }
            SurfaceType::Torus => {
                if let Some(a) = add_cross_uv_iso_point(q, p, p_iso_ref, tol3d, reversed)? {
                    apex = a;
                    added_type = SpecPntType::SeamUV;
                } else {
                    seam = true;
                }
            }
            SurfaceType::Cylinder => seam = true,
            _ => {}
        }
        if seam {
            add_vertex_point(line, vertex, periods);
            return Ok((SpecPntType::SeamU, i + 1));
        }
        if added_type != SpecPntType::None {
            add_point_into_line(line, periods, &mut apex, Some(vertex));
            return Ok((added_type, i + 1));
        }
    }
    Ok((SpecPntType::None, 0))
}

fn quadric_of(s: &Surface) -> Result<Quadric> {
    Ok(match s.get_type()? {
        SurfaceType::Plane => Quadric::from_plane(&s.plane()?),
        SurfaceType::Cylinder => Quadric::from_cylinder(&s.cylinder()?),
        SurfaceType::Sphere => Quadric::from_sphere(&s.sphere()?),
        SurfaceType::Cone => Quadric::from_cone(&s.cone()?),
        SurfaceType::Torus => Quadric::from_torus(&s.torus()?),
        _ => Quadric::default(),
    })
}

fn on_quadrics(q1: &Quadric, q2: &Quadric, p: &Pnt) -> PntOn2S {
    let (u1, v1) = q1.parameters(p);
    let (u2, v2) = q2.parameters(p);
    let mut r = PntOn2S::new();
    r.set_value(p, u1, v1, u2, v2);
    r
}

/// IntPatch_ALineToWLine
pub struct ALineToWLine<'a> {
    s1: &'a Surface,
    s2: &'a Surface,
    quad1: Quadric,
    quad2: Quadric,
    nb_points_in_wline: i32,
    tol_open_domain: f64,
    tol_transition: f64,
    tol3d: f64,
}

impl<'a> ALineToWLine<'a> {
    /// IntPatch_ALineToWLine(S1, S2, NbPoints = 200)
    pub fn new(s1: &'a Surface, s2: &'a Surface, nb_points: i32) -> Result<ALineToWLine<'a>> {
        Ok(ALineToWLine {
            s1,
            s2,
            quad1: quadric_of(s1)?,
            quad2: quadric_of(s2)?,
            nb_points_in_wline: nb_points,
            tol_open_domain: 1.0e-9,
            tol_transition: 1.0e-8,
            tol3d: precision::confusion(),
        })
    }
    pub fn set_tol_open_domain(&mut self, t: f64) {
        self.tol_open_domain = t;
    }
    pub fn tol_open_domain(&self) -> f64 {
        self.tol_open_domain
    }
    pub fn set_tol_transition(&mut self, t: f64) {
        self.tol_transition = t;
    }
    pub fn tol_transition(&self) -> f64 {
        self.tol_transition
    }
    pub fn set_tol3d(&mut self, t: f64) {
        self.tol3d = t;
    }
    pub fn tol3d(&self) -> f64 {
        self.tol3d
    }

    /// CorrectEndPoint: the end point at a pole/apex gets the U extrapolated from the two points before it.
    fn correct_end_point(&self, line: &mut LineOn2S, index: i32) -> Result<()> {
        let tol = 1.0e-5;
        let sq_tol = 1.0e-10;
        let (ind_first, ind_second) = if index == 1 { (3, 2) } else { (index - 2, index - 1) };
        let pnt = *line.value(index);
        for ii in 1..=2 {
            let on_first = ii == 1;
            let quad = if ii == 1 { &self.quad1 } else { &self.quad2 };
            match quad.type_quadric() {
                SurfaceType::Cone => {
                    if quad.cone()?.apex().square_distance(pnt.value()) > sq_tol {
                        continue;
                    }
                }
                SurfaceType::Sphere => {
                    let (_, v) = pnt.parameters_on_surface(on_first);
                    if (v - PI / 2.0).abs() > tol && (v + PI / 2.0).abs() > tol {
                        continue;
                    }
                }
                _ => continue,
            }
            let pp = line.value(ind_first).value_on_surface(on_first);
            let p = line.value(ind_second).value_on_surface(on_first);
            // gp_Dir2d(gp_Vec2d(PrevPrevP2d, PrevP2d)) of release OCCT: no null check.
            let (dx, dy) = (p.x() - pp.x(), p.y() - pp.y());
            let d = (dx * dx + dy * dy).sqrt();
            let (dir_x, dir_y) = (dx / d, dy / d);
            let (x0, y0) = (pp.x(), pp.y());
            let (_, yend) = pnt.parameters_on_surface(on_first);
            if dir_y.abs() < occt_gp::gp::resolution() {
                continue;
            }
            let new_xend = dir_x / dir_y * (yend - y0) + x0;
            line.set_uv(index, on_first, new_xend, yend);
        }
        Ok(())
    }

    /// GetSectionRadius: the smallest radius of the cone/sphere sections through the point.
    fn get_section_radius(&self, p: &Pnt) -> Result<f64> {
        let mut r = REAL_LAST;
        for i in 0..2 {
            let quad = if i == 1 { &self.quad2 } else { &self.quad1 };
            match quad.type_quadric() {
                SurfaceType::Cone => {
                    let cone = quad.cone()?;
                    let rvec = p.xyz() - cone.apex().xyz();
                    let dir = cone.axis().direction().xyz();
                    r = r.min((rvec.dot(dir) * cone.semi_angle().tan()).abs());
                }
                SurfaceType::Sphere => {
                    let sph = quad.sphere()?;
                    let rvec = p.xyz() - sph.location().xyz();
                    let dir = sph.position().direction().xyz();
                    let rr = sph.radius();
                    let d = rvec.dot(dir);
                    let delta = rr * rr - d * d;
                    if delta <= 0.0 {
                        r = 0.0;
                        break;
                    }
                    r = r.min(delta.sqrt());
                }
                _ => {}
            }
        }
        Ok(r)
    }

    /// MakeWLine(ALine, Lines): on the ALine's whole domain, open ends moved in by TolOpenDomain.
    pub fn make_wline(&self, aline: &mut ALine, lines: &mut Vec<Line>) -> Result<()> {
        let (mut f, included) = aline.first_parameter()?;
        if !included {
            f += self.tol_open_domain;
        }
        let (mut l, included) = aline.last_parameter()?;
        if !included {
            l -= self.tol_open_domain;
        }
        self.make_wline_range(aline, f, l, lines)
    }

    /// MakeWLine(ALine, ParamInf, ParamSup, Lines). The vertices of `aline` get unified tolerances (OCCT changes
    /// them through the const handle too).
    pub fn make_wline_range(&self, aline: &mut ALine, fpar: f64, lpar: f64, lines: &mut Vec<Line>) -> Result<()> {
        let nb_vert = aline.nb_vertex();
        if nb_vert == 0 {
            return Ok(());
        }
        for i in 1..nb_vert {
            let cur_pt = *aline.vertex(i).pnt_on_2s();
            let cur_tol = aline.vertex(i).tolerance();
            for j in i + 1..=nb_vert {
                let new_pt = *aline.vertex(j).pnt_on_2s();
                let tol = aline.vertex(j).tolerance();
                let sum = cur_tol + tol;
                if cur_pt.is_same(&new_pt, sum, -1.0) {
                    aline.vertex_mut(i).set_tolerance(sum);
                    aline.vertex_mut(j).set_tolerance(sum);
                }
            }
        }
        let aline = &*aline;

        let tol = 2.0 * self.tol3d + precision::confusion();
        let prm_tol = (1.0e-4 * (lpar - fpar)).max(precision::p_confusion());
        let mut pre_point_exist = SpecPntType::None;
        let nv = nb_vert as usize;
        // 1-based like the NCollection_Array1s.
        let mut vertex_params = vec![0.0; nv + 1];
        let mut seq_vertex: Vec<Point> = vec![Point::new(); nv + 1];
        let mut checked = vec![false; nv + 1];
        for i in 1..=nv {
            vertex_params[i] = aline.vertex(i as i32).parameter_on_line();
        }
        let mut parameter = fpar;
        let mut singular_surface_id = 0;
        let periods = set_period(self.s1, self.s2)?;
        let mut prev_l_point = PntOn2S::new();

        // Departure from OCCT: OCCT treats a vertex closer than `prm_tol` (1e-4 of the parameter range)
        // as the place the walk stands on, so no points are put between them. An ALine is parametrised by
        // an angle of one quadric, and where the curve runs along that quadric's generatrix the 3D speed
        // blows up: two vertices 2e-4 apart in the parameter can be 0.03 mm apart in space (a cylinder
        // meeting a sphere near its pole). With only the two vertices, the approximation is a chord whose
        // pcurve leaves the face, so the section edge is lost. The same 1e-4 of the line is therefore also
        // measured along the curve: two places are one only when they are that close in 3D too. On a line
        // of uniform speed the 3D test never decides, so OCCT's lines are unchanged there.
        let here_tol_3d = {
            let n = self.nb_points_in_wline.max(2);
            let mut len = 0.0;
            let mut prev: Option<Pnt> = None;
            for k in 0..n {
                let t = fpar + (lpar - fpar) * k as f64 / (n - 1) as f64;
                if let Ok(p) = aline.value(t) {
                    if let Some(q) = prev {
                        len += q.distance(&p);
                    }
                    prev = Some(p);
                }
            }
            (1.0e-4 * len).max(tol)
        };
        // Whether `lp` is the place the walk stands on at `parameter` (see above).
        let is_here = |lp: f64, parameter: f64| -> bool {
            if (lp - parameter).abs() >= prm_tol {
                return false;
            }
            // Only a vertex ahead is walked to; one behind stays OCCT's.
            if lp <= parameter {
                return true;
            }
            match (aline.value(lp), aline.value(parameter)) {
                (Ok(a), Ok(b)) => a.distance(&b) <= here_tol_3d,
                _ => true,
            }
        };
        // The step that puts points between `parameter` and a vertex at `lp` closer than one step.
        let reduced_step = |lp: f64, parameter: f64| -> f64 {
            let d = lp - parameter;
            // OCCT's floor of 1e-5 would step over a vertex that is close in the parameter only.
            let floor = if d > 0.0 && d <= prm_tol {
                precision::p_confusion()
            } else {
                1.0e-5
            };
            (d / 5.0).max(floor)
        };

        // First unchecked vertex parameter away from `parameter` (or the last one examined).
        let next_lpar = |checked: &[bool], parameter: f64, init: f64| -> f64 {
            let mut lp = init;
            for i in 1..=nv {
                if checked[i] {
                    continue;
                }
                lp = vertex_params[i];
                if is_here(lp, parameter) {
                    continue;
                }
                break;
            }
            lp
        };

        while parameter < lpar {
            let mut step = (lpar - parameter) / (self.nb_points_in_wline - 1) as f64;
            if step < epsilon(lpar) {
                break;
            }
            let mut is_step_reduced = false;
            let lp = next_lpar(&checked, parameter, lpar);
            if (step - (lp - parameter) > prm_tol) && !is_here(lp, parameter) {
                step = reduced_step(lp, parameter);
                is_step_reduced = true;
            }
            let mut new_vert_id = 0usize;
            let mut lin = LineOn2S::new();
            let mut first_degenerated = false;
            let mut last_degenerated = false;
            let mut step_min = 0.1 * step;
            let mut step_max = 10.0 * step;
            let mut is_last = false;
            let mut prev_param = parameter;

            'steps: while !is_last {
                'body: {
                    let mut pon2s;
                    if lpar <= parameter {
                        is_last = true;
                        if pre_point_exist != SpecPntType::None {
                            break 'steps;
                        }
                        parameter = lpar;
                    }
                    let is_point_valid;
                    let tg_magn;
                    {
                        let (p3d, tg) = aline.d1(parameter)?;
                        let tg = tg.unwrap_or_else(|| Vec3::new(0.0, 0.0, 0.0));
                        if self.get_section_radius(&p3d)? < 5.0e-6 {
                            if last_degenerated {
                                lin.remove_point(lin.nb_points());
                            }
                            is_point_valid = false;
                        } else {
                            is_point_valid = true;
                        }
                        tg_magn = tg.magnitude();
                        pon2s = on_quadrics(&self.quad1, &self.quad2, &p3d);
                    }

                    if pre_point_exist != SpecPntType::None {
                        let ures = self.s1.u_resolution(self.tol3d)?.max(self.s2.u_resolution(self.tol3d)?);
                        let vres = self.s1.v_resolution(self.tol3d)?.max(self.s2.v_resolution(self.tol3d)?);
                        let tol2d = match pre_point_exist {
                            SpecPntType::Pole => -1.0,
                            SpecPntType::SeamV => vres,
                            SpecPntType::SeamUV => ures.max(vres),
                            _ => ures,
                        };
                        let mut rpt = pon2s;
                        if pre_point_exist == SpecPntType::Pole {
                            let mut prt = 0.5 * (prev_param + lpar);
                            for i in 1..=nv {
                                let param = vertex_params[i];
                                if param <= prev_param {
                                    continue;
                                }
                                if (param - prev_param) < prm_tol {
                                    let p3d = aline.value(param)?;
                                    if pon2s.value().square_distance(&p3d) < precision::square_confusion() {
                                        continue;
                                    }
                                }
                                prt = 0.5 * (param + prev_param);
                                break;
                            }
                            let p3d = aline.value(prt)?;
                            rpt = on_quadrics(&self.quad1, &self.quad2, &p3d);
                            let (u1, _) = self.quad1.parameters(&p3d);
                            let (u2, _) = self.quad2.parameters(&p3d);
                            if pon2s.is_same(&prev_l_point, precision::approximation().max(tol), -1.0) {
                                if singular_surface_id == 1 {
                                    let (_, v2) = pon2s.parameters_on_s1();
                                    pon2s.set_value_uv(true, u1, v2);
                                } else {
                                    let (_, v1) = pon2s.parameters_on_s2();
                                    pon2s.set_value_uv(false, u2, v1);
                                }
                            }
                        }
                        if continue_after_special_point(
                            self.s1,
                            self.s2,
                            &rpt,
                            pre_point_exist,
                            tol2d,
                            &mut prev_l_point,
                            false,
                        )? {
                            add_point_into_line(&mut lin, &periods, &mut prev_l_point, None);
                        } else if parameter == lpar {
                            break 'steps;
                        } else if parameter + step < lpar {
                            let (pnext, _) = aline.d1(parameter + step)?;
                            let next = on_quadrics(&self.quad1, &self.quad2, &pnext);
                            if next.value_on_surface(false).square_distance(&rpt.value_on_surface(false)) > PI * PI
                                || next.value_on_surface(true).square_distance(&rpt.value_on_surface(true)) > PI * PI
                            {
                                prev_l_point = rpt;
                                prev_param = parameter;
                                break 'body;
                            }
                        }
                    }

                    pre_point_exist = SpecPntType::None;
                    let mut vertex_number = 0usize;
                    for i in 1..=nv {
                        if checked[i] {
                            continue;
                        }
                        let vp = aline.vertex(i as i32);
                        let param = vertex_params[i];
                        if (prev_param < param && param <= parameter)
                            || (prev_param == parameter && param == parameter)
                            || (pon2s.is_same(vp.pnt_on_2s(), vp.tolerance(), -1.0)
                                && (vp.parameter_on_line() - parameter).abs() < prm_tol)
                        {
                            vertex_number = i;
                            break;
                        }
                    }
                    prev_param = parameter;
                    if vertex_number == 0 {
                        if is_point_valid {
                            if !is_step_reduced {
                                self.step_computing(
                                    aline, &pon2s, lpar, parameter, tg_magn, step_min, step_max, self.tol3d, &mut step,
                                )?;
                            }
                            add_point_into_line(&mut lin, &periods, &mut pon2s, None);
                            prev_l_point = pon2s;
                        } else {
                            let mut to_add = false;
                            if lin.nb_points() == 0 {
                                first_degenerated = true;
                                to_add = true;
                            } else if lin.nb_points() > 1 {
                                last_degenerated = true;
                                to_add = true;
                            }
                            if to_add {
                                add_point_into_line(&mut lin, &periods, &mut pon2s, None);
                                prev_l_point = pon2s;
                            }
                        }
                        break 'body;
                    }

                    let mut vtx = aline.vertex(vertex_number as i32).clone();
                    let mut new_vertex_param = (lin.nb_points() + 1) as f64;
                    let nb_points_prev = lin.nb_points();
                    let mut pref_iso = *vtx.pnt_on_2s();
                    if lin.nb_points() < 1 {
                        for i in vertex_number + 1..=nv {
                            let param = vertex_params[i];
                            if (param - vertex_params[vertex_number]) > precision::p_confusion() {
                                let prm = 0.5 * (param + vertex_params[vertex_number]);
                                let p3d = aline.value(prm)?;
                                pref_iso = on_quadrics(&self.quad1, &self.quad2, &p3d);
                                break;
                            }
                        }
                    } else {
                        pref_iso = *lin.value(lin.nb_points());
                    }
                    let (kind, sid) = is_pole_or_seam(self.s1, self.s2, &pref_iso, &mut lin, &mut vtx, &periods, tol)?;
                    pre_point_exist = kind;
                    singular_surface_id = sid;
                    if pre_point_exist == SpecPntType::Pole || pre_point_exist == SpecPntType::PoleSeamU {
                        if lin.nb_points() == 1 {
                            first_degenerated = true;
                        } else {
                            last_degenerated = true;
                        }
                    }
                    let cur_vert_param = vtx.parameter_on_line();
                    if pre_point_exist != SpecPntType::None {
                        if nb_points_prev == lin.nb_points() {
                            new_vertex_param = nb_points_prev as f64;
                        }
                        parameter = cur_vert_param;
                        prev_param = parameter;
                    } else {
                        if !is_point_valid {
                            break 'body;
                        }
                        if vtx.tolerance() > tol {
                            vtx.set_pnt_on_2s(&pon2s);
                            add_point_into_line(&mut lin, &periods, &mut pon2s, None);
                        } else {
                            add_vertex_point(&mut lin, &mut vtx, &periods);
                        }
                    }
                    pon2s = *lin.value(lin.nb_points());
                    prev_l_point = pon2s;
                    {
                        let mut found = false;
                        let sq_tol = tol * tol;
                        let p1 = aline.value(cur_vert_param)?;
                        let vert_p2s = *vtx.pnt_on_2s();
                        let vert_tol = vtx.tolerance();
                        for i in 1..=nv {
                            if checked[i] {
                                continue;
                            }
                            let p2 = aline.value(vertex_params[i])?;
                            if p1.square_distance(&p2) < sq_tol {
                                let mut lvtx = aline.vertex(i as i32).clone();
                                lvtx.set_pnt_on_2s(&vert_p2s);
                                lvtx.set_tolerance(vert_tol);
                                let param = lvtx.parameter_on_line();
                                if (param - lpar).abs() <= precision::p_confusion() {
                                    lvtx.set_parameter(-1.0);
                                } else {
                                    lvtx.set_parameter(new_vertex_param);
                                }
                                new_vert_id += 1;
                                seq_vertex[new_vert_id] = lvtx;
                                checked[i] = true;
                                found = true;
                            } else if found {
                                break;
                            }
                        }
                    }
                    if pre_point_exist != SpecPntType::None && lin.nb_points() > 1 {
                        break 'steps;
                    }
                    if is_step_reduced {
                        is_step_reduced = false;
                        step = (lpar - parameter) / (self.nb_points_in_wline - 1) as f64;
                        if step < epsilon(lpar) {
                            break 'steps;
                        }
                        let lp = next_lpar(&checked, parameter, vertex_params[nv]);
                        if (step - (lp - parameter) > prm_tol) && !is_here(lp, parameter) {
                            step = reduced_step(lp, parameter);
                            is_step_reduced = true;
                        }
                        step_min = 0.1 * step;
                        step_max = 10.0 * step;
                    }
                }
                parameter += step;
            }

            if lin.nb_points() < 2 {
                parameter += step;
                continue;
            }
            if lin.nb_points() >= 3 {
                if first_degenerated {
                    self.correct_end_point(&mut lin, 1)?;
                }
                if last_degenerated {
                    let n = lin.nb_points();
                    self.correct_end_point(&mut lin, n)?;
                }
            }

            let mut wline = match aline.transition_on_s1() {
                TypeTrans::Touch => {
                    WLine::new(lin, aline.is_tangent(), LineTrans::Situ(aline.situation_s1()?, aline.situation_s2()?))
                }
                TypeTrans::Undecided => WLine::new(lin, aline.is_tangent(), LineTrans::Undecided),
                _ => {
                    let indice1 = (lin.nb_points() / 3).max(2);
                    let pp0 = *lin.value(indice1 - 1).value();
                    let pp1 = *lin.value(indice1).value();
                    let tgvalid = Vec3::from_points(&pp0, &pp1);
                    let nq1 = self.quad1.normale(&pp0)?;
                    let nq2 = self.quad2.normale(&pp0)?;
                    let dotcross = tgvalid.dot_cross(&nq2, &nq1);
                    let (mut t1, mut t2) = (TypeTrans::Undecided, TypeTrans::Undecided);
                    if dotcross > self.tol_transition {
                        t1 = TypeTrans::Out;
                        t2 = TypeTrans::In;
                    } else if dotcross < -self.tol_transition {
                        t1 = TypeTrans::In;
                        t2 = TypeTrans::Out;
                    }
                    WLine::new(lin, aline.is_tangent(), LineTrans::Trans(t1, t2))
                }
            };
            wline.set_creating_way_info(WLType::ImpImp);
            for v in seq_vertex.iter().take(new_vert_id + 1).skip(1) {
                let mut v = v.clone();
                if v.parameter_on_line() == -1.0 {
                    v.set_parameter(wline.nb_pnts() as f64);
                }
                wline.add_vertex(&v, false);
            }
            wline.set_period(periods[0], periods[1], periods[2], periods[3]);
            wline.compute_vertex_parameters(self.tol3d)?;
            if wline.nb_pnts() > 1 {
                wline.enable_purging(false);
                lines.push(Line::W(wline));
            }
        }
        Ok(())
    }

    /// CheckDeflection: -1 step too small, 0 fine, +1 too big.
    fn check_deflection(&self, mid: &XYZ, max_deflection: f64) -> i32 {
        let p = Pnt::from_xyz(*mid);
        let mut dist = self.quad1.distance(&p).abs();
        if dist > max_deflection {
            return 1;
        }
        dist = self.quad2.distance(&p).abs().max(dist);
        if dist > max_deflection {
            return 1;
        }
        if (dist + dist) < max_deflection {
            return -1;
        }
        0
    }

    /// StepComputing: the parameter step keeping the chord within `max_deflection` of both quadrics.
    #[allow(clippy::too_many_arguments)]
    fn step_computing(
        &self,
        aline: &ALine,
        pon2s: &PntOn2S,
        last_par: f64,
        cur_param: f64,
        tg_magnitude: f64,
        step_min: f64,
        step_max: f64,
        max_deflection: f64,
        step: &mut f64,
    ) -> Result<bool> {
        if tg_magnitude < precision::confusion() {
            return Ok(false);
        }
        let eps = self.tol3d;
        let nb_iter_max = 50;
        let not_filled = last_par - cur_param;
        let mut min_step = step_min;
        let mut max_step = step_max.min(not_filled);
        if min_step > max_step {
            *step = max_step;
            return Ok(true);
        }
        let r = curvature_radius_of_inters_line(self.s1, self.s2, pon2s)?;
        if r < 0.0 {
            return Ok(false);
        }
        *step = ((eps * (2.0 * r + eps)).sqrt() / tg_magnitude).min(max_step);
        *step = step.max(min_step);
        let mut nb_iter = 0;
        loop {
            nb_iter += 1;
            let p1 = pon2s.value().xyz();
            let p2 = aline.value(cur_param + *step)?.xyz();
            let status = self.check_deflection(&((p1 + p2) * 0.5), max_deflection);
            if status == 0 {
                break;
            }
            if status < 0 {
                min_step = *step;
            } else {
                max_step = *step;
            }
            *step = 0.5 * (min_step + max_step);
            if !((max_step - min_step) > precision::p_confusion() && nb_iter <= nb_iter_max) {
                break;
            }
        }
        Ok(nb_iter <= nb_iter_max)
    }
}
