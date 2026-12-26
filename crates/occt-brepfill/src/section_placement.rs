//! Port of OCCT 8.0.2:
//! - `GeomFill_SectionPlacement.cxx` (private helper; deferred in `occt-geomfill`)
//! - `BRepFill_SectionPlacement.{hxx, cxx}`
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use occt_bnd::geom_bnd_lib::add_curve as bnd_add_curve;
use occt_bnd::BndBox;
use occt_brepadaptor::comp_curve::CompCurve as BRepAdaptorCompCurve;
use occt_convert::conic::ParameterisationType;
use occt_convert::geom_convert::CompCurveToBSplineCurve;
use occt_extrema::ext_pc::ExtPC;
use occt_extrema2::ext_cc::ExtCC;
use occt_extrema2::int_cs::HInter;
use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{
    Curve, CurveType, GeomAdaptorCurve, GeomCurve, HCurve, HSurface, Plane, Surface, TrimmedCurve,
};
use occt_gp::precision::{angular, confusion, infinite, p_confusion, square_confusion, REAL_SMALL};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Trsf, Vec3, XYZ};
use occt_math::linalg::Jacobi;
use occt_math::Matrix;
use occt_topo::brep::tool;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{Shape, Vertex};

use crate::location_law::LocationLaw;
use crate::{Error, Result};

// ---------------------------------------------------------------------------
// Private GeomFill_SectionPlacement helper
// ---------------------------------------------------------------------------

fn tangente_adaptor(path: &GeomAdaptorCurve, param: f64) -> Result<(Pnt, Vec3)> {
    let d1 = path.d1(param)?;
    let mut tang = d1.d1;
    let mut norm = tang.magnitude();
    for ii in 2..12 {
        if norm >= confusion() {
            break;
        }
        tang = path.dn(param, ii)?;
        norm = tang.magnitude();
    }
    if norm > 100.0 * REAL_SMALL {
        tang.divide(norm);
    }
    Ok((d1.p, tang))
}

fn tangente_comp(path: &BRepAdaptorCompCurve, param: f64) -> Result<(Pnt, Vec3)> {
    let d1 = path.d1(param)?;
    let mut tang = d1.d1;
    let mut norm = tang.magnitude();
    for ii in 2..12 {
        if norm >= confusion() {
            break;
        }
        tang = path.dn(param, ii)?;
        norm = tang.magnitude();
    }
    if norm > 100.0 * REAL_SMALL {
        tang.divide(norm);
    }
    Ok((d1.p, tang))
}

fn penalite(angle: f64, dist: f64) -> f64 {
    let mut penal = if dist < 1.0 {
        dist.sqrt()
    } else if dist < 2.0 {
        dist * dist
    } else {
        dist + 2.0
    };
    if angle > 1.0e-3 {
        penal += 1.0 / angle - 2.0 / PI;
    } else {
        penal += 1.0e3;
    }
    penal
}

fn eval_angle(v1: &Vec3, v2: &Vec3) -> Result<f64> {
    let mut angle = v1.angle(v2)?;
    if angle > FRAC_PI_2 {
        angle = PI - angle;
    }
    Ok(angle)
}

/// Port of `GeomLib::AxeOfInertia` (private helper; follow-up: move to `occt-approx2`).
fn axe_of_inertia(points: &[Pnt], tol: f64) -> Result<(Ax2, bool)> {
    let n = points.len();
    if n == 0 {
        return Ok((Ax2::default(), true));
    }
    let mut bx = 0.0_f64;
    let mut by = 0.0_f64;
    let mut bz = 0.0_f64;
    for p in points {
        bx += p.x();
        by += p.y();
        bz += p.z();
    }
    let inv = 1.0 / (n as f64);
    let bary = Pnt::new(bx * inv, by * inv, bz * inv);

    let mut ixx = 0.0_f64;
    let mut iyy = 0.0_f64;
    let mut izz = 0.0_f64;
    let mut ixy = 0.0_f64;
    let mut ixz = 0.0_f64;
    let mut iyz = 0.0_f64;
    for p in points {
        let x = p.x() - bary.x();
        let y = p.y() - bary.y();
        let z = p.z() - bary.z();
        ixx += x * x;
        iyy += y * y;
        izz += z * z;
        ixy += x * y;
        ixz += x * z;
        iyz += y * z;
    }
    let mut mat = Matrix::new(1, 3, 1, 3);
    *mat.value_mut(1, 1) = iyy + izz;
    *mat.value_mut(2, 2) = ixx + izz;
    *mat.value_mut(3, 3) = ixx + iyy;
    *mat.value_mut(1, 2) = -ixy;
    *mat.value_mut(2, 1) = -ixy;
    *mat.value_mut(1, 3) = -ixz;
    *mat.value_mut(3, 1) = -ixz;
    *mat.value_mut(2, 3) = -iyz;
    *mat.value_mut(3, 2) = -iyz;

    let jac = Jacobi::new(&mat)?;
    if !jac.is_done() {
        return Ok((Ax2::default(), true));
    }
    let mut vals = [
        (jac.value(1)?, 1i32),
        (jac.value(2)?, 2i32),
        (jac.value(3)?, 3i32),
    ];
    vals.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    let mut vec_max = Vec3(XYZ::new(0.0, 0.0, 0.0));
    let mut vec_min = Vec3(XYZ::new(0.0, 0.0, 0.0));
    let mut v3 = [0.0_f64; 3];
    for r in 1..=3 {
        v3[(r - 1) as usize] = jac.vectors()?.value(r, vals[2].1);
    }
    vec_max.set_coord(v3[0], v3[1], v3[2]);
    for r in 1..=3 {
        v3[(r - 1) as usize] = jac.vectors()?.value(r, vals[0].1);
    }
    vec_min.set_coord(v3[0], v3[1], v3[2]);

    let is_sing = vals[0].0.abs() <= tol * tol;
    let dz = Dir::from_xyz(vec_max.xyz())?;
    let dx = Dir::from_xyz(vec_min.xyz())?;
    let ax = Ax2::new(bary, dz, dx)?;
    Ok((ax, is_sing))
}

fn dist_mini_pc(ext: &ExtPC<'_, GeomAdaptorCurve>, first: f64, last: f64) -> Result<(f64, f64)> {
    let (dist1, dist2, _p1, _p2) = ext.trimmed_square_distances();
    let mut dist2_min = f64::MAX;
    let mut param = first;
    if dist1 < dist2_min || dist2 < dist2_min {
        if dist1 < dist2 {
            dist2_min = dist1;
            param = first;
        } else {
            dist2_min = dist2;
            param = last;
        }
    }
    if ext.is_done() {
        for ii in 1..=ext.nb_ext()? {
            let sd = ext.square_distance(ii)?;
            if sd < dist2_min {
                dist2_min = sd;
                param = ext.point(ii)?.parameter();
            }
        }
    }
    Ok((dist2_min.sqrt(), param))
}

#[allow(dead_code)]
struct GeomFillSectionPlacement {
    my_is_point: bool,
    my_point: Pnt,
    my_section: Option<HCurve>,
    my_adp_section: Option<GeomAdaptorCurve>,
    the_axe: Ax1,
    is_plan: bool,
    gabarit: f64,
    sec_param: f64,
    path_param: f64,
    dist: f64,
    angle_max: f64,
    done: bool,
}

impl GeomFillSectionPlacement {
    fn new_from_point(p: Pnt) -> Result<Self> {
        let mut bx = BndBox::new();
        bx.add_pnt(&p);
        let (xmin, ymin, zmin, xmax, ymax, zmax) =
            bx.get().map_err(|_| Error::Failure("BndBox void"))?;
        let dx = xmax - xmin;
        let dy = ymax - ymin;
        let dz = zmax - zmin;
        let gabarit = (dx * dx + dy * dy + dz * dz).sqrt() / 2.0 + confusion();
        Ok(Self {
            my_is_point: true,
            my_point: p,
            my_section: None,
            my_adp_section: None,
            the_axe: Ax1::new(p, Dir::new(0.0, 0.0, 1.0)?),
            is_plan: true,
            gabarit,
            sec_param: 0.0,
            path_param: 0.0,
            dist: f64::MAX,
            angle_max: 0.0,
            done: false,
        })
    }

    fn new_from_curve(curve: &HCurve) -> Result<Self> {
        let adp = GeomAdaptorCurve::new(curve)?;
        let mut bx = BndBox::new();
        bnd_add_curve(&adp, 1.0e-4, &mut bx)
            .map_err(|_| Error::Failure("BndLib_Add3dCurve failed"))?;
        let (xmin, ymin, zmin, xmax, ymax, zmax) =
            bx.get().map_err(|_| Error::Failure("BndBox void"))?;
        let dx = xmax - xmin;
        let dy = ymax - ymin;
        let dz = zmax - zmin;
        let gabarit = (dx * dx + dy * dy + dz * dz).sqrt() / 2.0 + confusion();

        let mid = (adp.first_parameter() + adp.last_parameter()) / 2.0;
        let (pm, vm) = tangente_adaptor(&adp, mid)?;
        let mut the_axe = Ax1::new(pm, Dir::from_xyz(vm.xyz())?);
        let mut is_plan = false;
        let mut nb_poles = 0i32;
        match adp.get_type() {
            CurveType::Circle => {
                is_plan = true;
                the_axe = *adp.circle()?.axis();
            }
            CurveType::Ellipse => {
                is_plan = true;
                the_axe = *adp.ellipse()?.axis();
            }
            CurveType::Hyperbola => {
                is_plan = true;
                the_axe = *adp.hyperbola()?.axis();
            }
            CurveType::Parabola => {
                is_plan = true;
                the_axe = *adp.parabola()?.axis();
            }
            CurveType::Line => {
                nb_poles = 0;
            }
            CurveType::BezierCurve | CurveType::BSplineCurve => {
                nb_poles = adp.nb_poles()?;
            }
            _ => {
                nb_poles = 21;
            }
        }

        if !is_plan && nb_poles > 2 {
            let first = adp.first_parameter();
            let last = adp.last_parameter();
            let mut pnts: Vec<Pnt> = Vec::new();
            let n = (nb_poles - 1).max(1) as usize;
            let delta = (last - first) / (n as f64);
            for i in 0..n {
                pnts.push(adp.d0(first + (i as f64) * delta)?);
            }
            if !adp.is_closed()? {
                pnts.push(adp.d0(last)?);
            }
            if let Ok((axe, is_sing)) = axe_of_inertia(&pnts, confusion()) {
                if !is_sing {
                    is_plan = true;
                    the_axe = Ax1::new(*axe.location(), *axe.direction());
                }
            }
        }

        Ok(Self {
            my_is_point: false,
            my_point: Pnt::new(0.0, 0.0, 0.0),
            my_section: Some(Arc::clone(curve)),
            my_adp_section: Some(adp),
            the_axe,
            is_plan,
            gabarit,
            sec_param: 0.0,
            path_param: 0.0,
            dist: f64::MAX,
            angle_max: 0.0,
            done: false,
        })
    }

    fn choix(&self, dist: f64, angle: f64) -> bool {
        let evol_dist = dist - self.dist;
        let evol_angle = angle - self.angle_max;
        if evol_dist < -self.gabarit {
            return true;
        }
        if evol_dist.abs() < self.gabarit {
            if evol_angle > 0.5 {
                return true;
            }
            if penalite(angle, dist / self.gabarit)
                < penalite(self.angle_max, self.dist / self.gabarit)
            {
                return true;
            }
        }
        false
    }

    fn perform_comp_curve(&mut self, path: &BRepAdaptorCompCurve, tol: f64) -> Result<()> {
        let int_tol = 1.0e-5_f64;
        let mut dist_center = infinite();

        if self.my_is_point {
            let mut best_d = f64::MAX;
            let mut best_u = path.first_parameter();
            let f = path.first_parameter();
            let l = path.last_parameter();
            let n = 50usize;
            for i in 0..=n {
                let u = f + (l - f) * (i as f64) / (n as f64);
                let d = path.d0(u)?.distance(&self.my_point);
                if d < best_d {
                    best_d = d;
                    best_u = u;
                }
            }
            self.dist = best_d;
            self.path_param = best_u;
            self.angle_max = FRAC_PI_2;
            self.done = true;
            return Ok(());
        }

        let adp_sec = self.my_adp_section.as_ref().unwrap();
        self.path_param = path.first_parameter();
        self.sec_param = adp_sec.first_parameter();
        let v_ref = Vec3::from_dir(self.the_axe.direction());
        let (mut pon_path, mut dp1) = tangente_comp(path, self.path_param)?;
        let mut pon_sec = adp_sec.d0(self.sec_param)?;
        self.dist = pon_path.distance(&pon_sec);
        if self.dist > tol {
            let ext = ExtPC::new(&pon_path, adp_sec, confusion())?;
            if ext.is_done() {
                let (d, p) = dist_mini_pc(&ext, adp_sec.first_parameter(), adp_sec.last_parameter())?;
                self.dist = d;
                self.sec_param = p;
                pon_sec = adp_sec.d0(self.sec_param)?;
            }
        }
        self.angle_max = eval_angle(&v_ref, &dp1)?;
        if self.is_plan {
            self.angle_max = FRAC_PI_2 - self.angle_max;
        }

        if self.is_plan {
            let mut v1 = Vec3::from_points(&pon_path, self.the_axe.location());
            let dist_plan = v1.dot(&v_ref).abs();
            if dist_plan <= int_tol {
                dist_center = v1.magnitude();
            }
            let plast = path.d0(path.last_parameter())?;
            v1 = Vec3::from_points(&plast, self.the_axe.location());
            let dist_plan_last = v1.dot(&v_ref).abs();
            if dist_plan_last <= int_tol {
                let a_dist = v1.magnitude();
                if a_dist < dist_center {
                    dist_center = a_dist;
                    pon_path = plast;
                    self.path_param = path.last_parameter();
                }
            }

            // Intersect plane with each edge of the composite curve's wire
            let axe3 = Ax3::from_pnt_dir(*self.the_axe.location(), *self.the_axe.direction());
            let plan = Plane::new(axe3);
            let plan_h: HSurface = Arc::new(Surface::Plane(plan));
            let adplan = SurfaceAdaptor::Geom(occt_geom::GeomAdaptorSurface::new(&plan_h)?);
            let mut found_inter = false;
            let edges = crate::helpers::wire_edges(path.wire())?;
            for (ie, e) in edges.iter().enumerate() {
                let (co, ef, el) = tool::curve_transformed(e)?;
                let Some(c) = co else { continue; };
                let edge_c = GeomAdaptorCurve::with_bounds(&c, ef, el)?;
                if let Ok(hi) = HInter::perform(&edge_c, &adplan) {
                    if hi.is_done() {
                        for pt in &hi.points {
                            found_inter = true;
                            let w_local = pt.w;
                            let p = edge_c.d0(w_local)?;
                            let a_dist = p.distance(self.the_axe.location());
                            if a_dist < dist_center {
                                dist_center = a_dist;
                                pon_path = p;
                                let ratio = if (el - ef).abs() > 1e-15 {
                                    (w_local - ef) / (el - ef)
                                } else {
                                    0.0
                                };
                                self.path_param = (ie as f64) + ratio;
                            }
                        }
                    }
                }
            }
            if !found_inter {
                let first_pnt = path.d0(path.first_parameter())?;
                let last_pnt = path.d0(path.last_parameter())?;
                let pln = plan.pln();
                let fd = pln.square_distance(&first_pnt);
                let ld = pln.square_distance(&last_pnt);
                if (fd.abs() < square_confusion() && ld.abs() < square_confusion()) || fd < ld {
                    self.path_param = path.first_parameter();
                } else {
                    self.path_param = path.last_parameter();
                    let (pp, d1v) = tangente_comp(path, self.path_param)?;
                    pon_path = pp;
                    dp1 = d1v;
                    let _ = pon_sec;
                    self.dist = pon_path.distance(&adp_sec.d0(self.sec_param)?);
                    self.angle_max = FRAC_PI_2 - eval_angle(&v_ref, &dp1)?;
                }
            }
        }
        let _ = (pon_path, dp1, dist_center);
        self.done = true;
        Ok(())
    }

    fn perform_path(&mut self, path: &GeomAdaptorCurve, tol: f64) -> Result<()> {
        let int_tol = 1.0e-5_f64;
        let mut dist_center = infinite();

        if self.my_is_point {
            let ext = ExtPC::new(&self.my_point, path, confusion())?;
            let (d, p) = dist_mini_pc(&ext, path.first_parameter(), path.last_parameter())?;
            self.dist = d;
            self.path_param = p;
            self.angle_max = FRAC_PI_2;
            self.done = true;
            return Ok(());
        }

        let adp_sec = self.my_adp_section.as_ref().unwrap();
        self.path_param = path.first_parameter();
        self.sec_param = adp_sec.first_parameter();
        let v_ref = Vec3::from_dir(self.the_axe.direction());
        let (mut pon_path, mut dp1) = tangente_adaptor(path, self.path_param)?;
        let mut pon_sec = adp_sec.d0(self.sec_param)?;
        self.dist = pon_path.distance(&pon_sec);
        if self.dist > tol {
            let sec_ext = ExtPC::new(&pon_path, adp_sec, confusion())?;
            if sec_ext.is_done() {
                let (d, p) = dist_mini_pc(&sec_ext, adp_sec.first_parameter(), adp_sec.last_parameter())?;
                self.dist = d;
                self.sec_param = p;
                pon_sec = adp_sec.d0(self.sec_param)?;
            }
        }
        self.angle_max = eval_angle(&v_ref, &dp1)?;
        if self.is_plan {
            self.angle_max = FRAC_PI_2 - self.angle_max;
        }

        if self.is_plan {
            let mut v1 = Vec3::from_points(&pon_path, self.the_axe.location());
            if v1.dot(&v_ref).abs() <= int_tol {
                dist_center = v1.magnitude();
            }
            let plast = path.d0(path.last_parameter())?;
            v1 = Vec3::from_points(&plast, self.the_axe.location());
            if v1.dot(&v_ref).abs() <= int_tol {
                let a_dist = v1.magnitude();
                if a_dist < dist_center {
                    dist_center = a_dist;
                    self.path_param = path.last_parameter();
                }
            }
            let axe3 = Ax3::from_pnt_dir(*self.the_axe.location(), *self.the_axe.direction());
            let plan = Plane::new(axe3);
            let plan_h: HSurface = Arc::new(Surface::Plane(plan));
            let adplan = SurfaceAdaptor::Geom(occt_geom::GeomAdaptorSurface::new(&plan_h)?);
            let mut found = false;
            if let Ok(hi) = HInter::perform(path, &adplan) {
                if hi.is_done() {
                    for pt in &hi.points {
                        found = true;
                        let w = pt.w;
                        let p = path.d0(w)?;
                        let a_dist = p.distance(self.the_axe.location());
                        if a_dist < dist_center {
                            dist_center = a_dist;
                            self.path_param = w;
                        }
                    }
                }
            }
            if !found {
                let first_pnt = path.d0(path.first_parameter())?;
                let last_pnt = path.d0(path.last_parameter())?;
                let pln = plan.pln();
                let fd = pln.square_distance(&first_pnt);
                let ld = pln.square_distance(&last_pnt);
                if (fd.abs() < square_confusion() && ld.abs() < square_confusion()) || fd < ld {
                    self.path_param = path.first_parameter();
                } else {
                    self.path_param = path.last_parameter();
                    let (pp, d1v) = tangente_adaptor(path, self.path_param)?;
                    pon_path = pp;
                    dp1 = d1v;
                    self.dist = pon_path.distance(&pon_sec);
                    if self.dist > tol {
                        let sec_ext = ExtPC::new(&pon_path, adp_sec, confusion())?;
                        if sec_ext.is_done() {
                            let (d, p) = dist_mini_pc(
                                &sec_ext,
                                adp_sec.first_parameter(),
                                adp_sec.last_parameter(),
                            )?;
                            self.dist = d;
                            self.sec_param = p;
                        }
                    }
                    self.angle_max = FRAC_PI_2 - eval_angle(&v_ref, &dp1)?;
                }
            }
        } else {
            let sec_ext = ExtPC::new(&pon_path, adp_sec, confusion())?;
            if sec_ext.is_done() {
                let (d, t) =
                    dist_mini_pc(&sec_ext, adp_sec.first_parameter(), adp_sec.last_parameter())?;
                if d < self.dist {
                    self.dist = d;
                    self.sec_param = t;
                }
            }
            let mut trouve = self.dist <= tol;
            if !trouve {
                let (p, d1v) = tangente_adaptor(path, path.last_parameter())?;
                let alpha = eval_angle(&v_ref, &d1v)?;
                let sec_ext = ExtPC::new(&p, adp_sec, confusion())?;
                if sec_ext.is_done() {
                    let (d, t) =
                        dist_mini_pc(&sec_ext, adp_sec.first_parameter(), adp_sec.last_parameter())?;
                    if self.choix(d, alpha) {
                        self.dist = d;
                        self.sec_param = t;
                        self.angle_max = alpha;
                        self.path_param = path.last_parameter();
                    }
                }
                trouve = self.dist <= tol;
            }
            if !trouve {
                let mut ext_cc = ExtCC::new(
                    path,
                    adp_sec,
                    path.resolution(tol / 100.0),
                    adp_sec.resolution(tol / 100.0),
                )?;
                let _ = ext_cc.perform();
                if ext_cc.is_done() && !ext_cc.is_parallel()? {
                    for ii in 1..=ext_cc.nb_ext()? {
                        let d_aux = ext_cc.square_distance(ii)?.sqrt();
                        let (p1, p2) = ext_cc.points(ii)?;
                        let (_p, d1v) = tangente_adaptor(path, p1.parameter())?;
                        let alpha = eval_angle(&v_ref, &d1v)?;
                        if self.choix(d_aux, alpha) {
                            trouve = true;
                            self.dist = d_aux;
                            self.path_param = p1.parameter();
                            self.sec_param = p2.parameter();
                            self.angle_max = alpha;
                        }
                    }
                }
                if !trouve {
                    let p_ext = ExtPC::new(&pon_sec, path, confusion())?;
                    if p_ext.is_done() {
                        let (d_aux, taux) =
                            dist_mini_pc(&p_ext, path.first_parameter(), path.last_parameter())?;
                        let (_p, d1v) = tangente_adaptor(path, taux)?;
                        let alpha = eval_angle(&v_ref, &d1v)?;
                        if self.choix(d_aux, alpha) {
                            self.dist = d_aux;
                            self.angle_max = alpha;
                            self.path_param = taux;
                        }
                    }
                }
            }
        }
        self.done = true;
        Ok(())
    }

    fn perform_at_param(&mut self, path: &GeomAdaptorCurve, param: f64, tol: f64) -> Result<()> {
        self.path_param = param;
        if self.my_is_point {
            let pon_path = path.d0(self.path_param)?;
            self.dist = pon_path.distance(&self.my_point);
            self.angle_max = FRAC_PI_2;
        } else {
            let adp_sec = self.my_adp_section.as_ref().unwrap();
            self.sec_param = adp_sec.first_parameter();
            let v_ref = Vec3::from_dir(self.the_axe.direction());
            let (pon_path, dp1) = tangente_adaptor(path, self.path_param)?;
            let pon_sec = adp_sec.d0(self.sec_param)?;
            self.dist = pon_path.distance(&pon_sec);
            if self.dist > tol {
                let ext = ExtPC::new(&pon_path, adp_sec, confusion())?;
                if ext.is_done() {
                    let (d, p) = dist_mini_pc(&ext, adp_sec.first_parameter(), adp_sec.last_parameter())?;
                    self.dist = d;
                    self.sec_param = p;
                }
            }
            self.angle_max = eval_angle(&v_ref, &dp1)?;
            if self.is_plan {
                self.angle_max = FRAC_PI_2 - self.angle_max;
            }
        }
        self.done = true;
        Ok(())
    }

    fn transformation(
        &self,
        law: &mut LocationLaw,
        law_idx: usize,
        with_translation: bool,
        with_correction: bool,
    ) -> Result<Trsf> {
        let (m, v) = law
            .law_mut(law_idx)?
            .d0(self.path_param)?
            .ok_or(Error::Failure("SectionPlacement: d0 failed"))?;
        let p_loc = Pnt(v.xyz());
        let d = Dir::from_xyz(m.column(3)?)?;
        let dn = Dir::from_xyz(m.column(1)?)?;
        let paxe = Ax3::new(p_loc, d, dn)?;

        let mut p_section = Pnt::new(0.0, 0.0, 0.0);
        if with_translation || with_correction {
            p_section = if self.my_is_point {
                self.my_point
            } else {
                self.my_section.as_ref().unwrap().value(self.sec_param)?
            };
        }

        let mut rot = Trsf::default();
        if with_correction && !self.my_is_point {
            if !self.is_plan {
                return Err(Error::Failure(
                    "Illegal usage: can't rotate non-planar profile",
                ));
            }
            let profile_normal = *self.the_axe.direction();
            let spine_start_dir = *paxe.direction();
            if !profile_normal.is_parallel(&spine_start_dir, angular()) {
                let dir_rot = Dir::from_xyz(
                    Vec3::from_dir(&profile_normal)
                        .crossed(&Vec3::from_dir(&spine_start_dir))
                        .xyz(),
                )?;
                let angle = profile_normal.angle_with_ref(&spine_start_dir, &dir_rot);
                let axe_rot = Ax1::new(*self.the_axe.location(), dir_rot);
                rot.set_rotation(&axe_rot, angle);
            }
            p_section.transform(&rot);
        }

        let p_saxe = if with_translation {
            Pnt(v.xyz() - p_section.xyz())
        } else {
            Pnt::new(0.0, 0.0, 0.0)
        };
        let saxe = Ax3::new(p_saxe, Dir::new(0.0, 0.0, 1.0)?, Dir::new(1.0, 0.0, 0.0)?)?;
        let mut tf = Trsf::default();
        tf.set_transformation(&saxe, &paxe);
        if with_correction {
            tf = tf.multiplied(&rot);
        }
        Ok(tf)
    }
}

// ---------------------------------------------------------------------------
// BRepFill_SectionPlacement
// ---------------------------------------------------------------------------

fn search_param(law: &LocationLaw, ind: usize, the_v: &Vertex) -> Result<f64> {
    let e = law.edge(ind)?;
    let mut t = tool::parameter(the_v, e)?;
    if e.orientation() == Orientation::Reversed {
        let (_c, _l, f, l) = tool::curve(e);
        let c_law = law
            .law(ind)?
            .get_curve()
            .ok_or(Error::NullObject("SearchParam: null curve"))?;
        let lf = c_law.first_parameter();
        let ll = c_law.last_parameter();
        t = ll - (t - f) * (ll - lf) / (l - f);
    }
    Ok(t)
}

/// Port of `BRepFill_SectionPlacement`.
pub struct SectionPlacement {
    my_trsf: Trsf,
    my_param: f64,
    my_index: usize,
}

impl SectionPlacement {
    pub fn new(
        law: &mut LocationLaw,
        section: &Shape,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<Self> {
        Self::with_vertex(law, section, &Shape::default(), with_contact, with_correction)
    }

    pub fn with_vertex(
        law: &mut LocationLaw,
        section: &Shape,
        vertex: &Shape,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<Self> {
        let mut an_edge_explorer = Explorer::new(section, ShapeEnum::Edge, ShapeEnum::Shape);
        let mut a_curve: Option<HCurve> = None;
        let mut f_par = 0.0_f64;
        let mut l_par = 0.0_f64;
        while an_edge_explorer.more() {
            let e = occt_topo::topods::edge(an_edge_explorer.current())?;
            if e.is_null() || tool::degenerated(&e) {
                an_edge_explorer.next();
                continue;
            }
            let (co, ff, ll) = tool::curve_transformed(&e)?;
            if let Some(c) = co {
                a_curve = Some(c);
                f_par = ff;
                l_par = ll;
                break;
            }
            an_edge_explorer.next();
        }

        let mut gsp = if let Some(first_c) = a_curve {
            let trimmed: HCurve = Arc::new(Curve::Trimmed(TrimmedCurve::new(
                first_c, f_par, l_par, true, false,
            )?));
            an_edge_explorer.next();
            let final_c: HCurve = if an_edge_explorer.more() {
                let prec = confusion();
                let mut conv = CompCurveToBSplineCurve::new(ParameterisationType::RationalC1);
                let _ = conv.add(&trimmed, prec, true, false, 1)?;
                while an_edge_explorer.more() {
                    let e = occt_topo::topods::edge(an_edge_explorer.current())?;
                    if !e.is_null() && !tool::degenerated(&e) {
                        let (co, ff, ll) = tool::curve_transformed(&e)?;
                        if let Some(c) = co {
                            let (vf, vl) = top_exp::vertices(&e, false);
                            let vtol = tool::tolerance_vertex(&vf).max(tool::tolerance_vertex(&vl));
                            let tc = Curve::Trimmed(TrimmedCurve::new(c, ff, ll, true, false)?);
                            if !conv.add(&tc, prec.min(vtol), true, false, 1)? {
                                let _ = conv.add(&tc, prec.max(vtol), true, false, 1)?;
                            }
                        }
                    }
                    an_edge_explorer.next();
                }
                Arc::new(Curve::BSpline(
                    conv.bspline_curve()
                        .ok_or(Error::Failure("SectionPlacement: empty bspline"))?
                        .clone(),
                ))
            } else {
                trimmed
            };
            GeomFillSectionPlacement::new_from_curve(&final_c)?
        } else {
            let v_exp = Explorer::new(section, ShapeEnum::Vertex, ShapeEnum::Shape);
            if !v_exp.more() {
                return Err(Error::Construction("SectionPlacement: empty section"));
            }
            let fv = occt_topo::topods::vertex(v_exp.current())?;
            GeomFillSectionPlacement::new_from_point(tool::pnt(&fv))?
        };

        let wire_adaptor = BRepAdaptorCompCurve::new(law.wire(), false)?;
        gsp.perform_comp_curve(&wire_adaptor, confusion())?;
        let sec_param = gsp.path_param;
        let param_conf = p_confusion();

        let mut law_idx1 = 0usize;
        let mut law_idx2 = 0usize;
        let mut found = false;
        let nb_law = law.nb_law();
        for a_idx in 1..=nb_law {
            let curr = (a_idx - 1) as f64;
            let next = a_idx as f64;
            if curr - param_conf <= sec_param && next + param_conf >= sec_param {
                found = true;
                law_idx1 = a_idx;
                if (sec_param - curr).abs() < param_conf && a_idx > 1 {
                    law_idx2 = a_idx - 1;
                } else if (sec_param - next).abs() < param_conf && a_idx < nb_law {
                    law_idx2 = a_idx + 1;
                }
                break;
            }
        }
        if !found {
            return Err(Error::Construction("Interval is not found"));
        }

        let mut is_vertex_on_law = false;
        let mut v_on_law = Vertex::default();
        if !vertex.is_null() {
            let av = occt_topo::topods::vertex(vertex)?;
            for a_idx in 1..=nb_law {
                let an_edge = law.edge(a_idx)?;
                let (v1, v2) = top_exp::vertices(an_edge, false);
                if v1.is_same(&av) || v2.is_same(&av) {
                    is_vertex_on_law = true;
                    v_on_law = av;
                    law_idx1 = a_idx;
                    law_idx2 = 0;
                    break;
                }
            }
        }

        let path1 = law
            .law(law_idx1)?
            .get_curve()
            .ok_or(Error::NullObject("SectionPlacement: null curve"))?
            .clone();
        if !is_vertex_on_law {
            gsp.perform_path(&path1, confusion())?;
        } else {
            let p = search_param(law, law_idx1, &v_on_law)?;
            gsp.perform_at_param(&path1, p, confusion())?;
        }
        let mut my_trsf = gsp.transformation(law, law_idx1, with_contact, with_correction)?;
        let mut my_index = law_idx1;
        let mut my_param = gsp.path_param;
        let angle1 = gsp.angle_max;

        if law_idx2 != 0 {
            let path2 = law
                .law(law_idx2)?
                .get_curve()
                .ok_or(Error::NullObject("SectionPlacement: null curve"))?
                .clone();
            if !is_vertex_on_law {
                gsp.perform_path(&path2, confusion())?;
            } else {
                let mut v2 = v_on_law.clone();
                if law_idx1 == law_idx2 {
                    v2 = v2.reversed();
                }
                let p = search_param(law, law_idx2, &v2)?;
                gsp.perform_at_param(&path2, p, confusion())?;
            }
            if gsp.angle_max > angle1 {
                my_trsf = gsp.transformation(law, law_idx2, with_contact, with_correction)?;
                my_index = law_idx2;
                my_param = gsp.path_param;
            }
        }

        Ok(Self {
            my_trsf,
            my_param,
            my_index,
        })
    }

    pub fn transformation(&self) -> &Trsf {
        &self.my_trsf
    }

    pub fn abscissa_on_path(&self, law: &mut LocationLaw) -> Result<f64> {
        law.abscissa(self.my_index, self.my_param)
    }
}
