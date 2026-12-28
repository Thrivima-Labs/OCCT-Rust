//! Port of `GeomFill_Frenet.cxx`.

use occt_approx2::geomlib::tools::fuse_intervals;
use occt_extrema::ext_pc::ExtPC;
use occt_geom::{CurveType, GeomAdaptorCurve, Shape};
use occt_gp::precision::{angular, confusion, p_confusion, REAL_SMALL};
use occt_gp::{Ax2, Pnt, Vec3};

use crate::trihedron::{
    cos_angle, d_deriv, f_deriv, SnglrFunc, TrihedronD0, TrihedronD1, TrihedronD2, TrihedronLaw,
};
use crate::{Error, Result};

const NULL_TOL: f64 = 1.0e-10;
const MAX_SINGULAR: f64 = 1.0e-5;
const MAX_DERIV_ORDER: i32 = 3;

/// Port of `GeomFill_Frenet`.
#[derive(Clone, Debug, Default)]
pub struct Frenet {
    my_curve: Option<GeomAdaptorCurve>,
    my_trimmed: Option<GeomAdaptorCurve>,
    is_sngl: bool,
    my_sngl: Vec<f64>,
    my_sngl_len: Vec<f64>,
}

impl Frenet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn is_singular(&self, u: f64) -> Option<usize> {
        if !self.is_sngl {
            return None;
        }
        (0..self.my_sngl.len()).find(|&i| (u - self.my_sngl[i]).abs() < self.my_sngl_len[i])
    }

    fn init(&mut self) -> Result<()> {
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?;
        let mut func = SnglrFunc::new(my_curve.clone());
        let tol_f = 1.0e-10;
        let tol = 10.0 * tol_f;
        let tol2 = tol * tol;
        let ptol = p_confusion();

        let my_c2_disc = my_curve.intervals(Shape::C2)?;
        let nb_int_c2 = my_c2_disc.len() - 1;
        let mut is_lin = vec![true; nb_int_c2];
        let mut is_const = vec![true; nb_int_c2];
        let mut ave_func = vec![0.0; nb_int_c2];
        let nb_control = 10usize;
        let mut average = 0.0; // Faithful OCCT quirk: not reset per interval.

        for i in 0..nb_int_c2 {
            let step = (my_c2_disc[i + 1] - my_c2_disc[i]) / nb_control as f64;
            let mut c1 = Pnt::new(0.0, 0.0, 0.0);
            for j in 0..nb_control {
                let c = func.eval_d0(my_c2_disc[i] + j as f64 * step)?;
                if j == 0 {
                    c1 = c;
                }
                let modulus = c.xyz().modulus();
                if modulus > tol {
                    is_lin[i] = false;
                }
                average += modulus;
                if is_const[i]
                    && ((c.x() - c1.x()).abs() > tol
                        || (c.y() - c1.y()).abs() > tol
                        || (c.z() - c1.z()).abs() > tol)
                {
                    is_const[i] = false;
                }
            }
            ave_func[i] = average / nb_control as f64;
        }

        let mut seq_array: Vec<Vec<f64>> = vec![Vec::new(); nb_int_c2];
        let mut sngl_seq = Vec::new();
        let origin = Pnt::new(0.0, 0.0, 0.0);

        for i in 0..nb_int_c2 {
            if !is_lin[i] && !is_const[i] {
                func.set_ratio(1.0 / ave_func[i]);
                let ext = ExtPC::with_range(&origin, &func, my_c2_disc[i], my_c2_disc[i + 1], tol_f)?;
                if ext.is_done() {
                    let nb = ext.nb_ext()?;
                    for j in 1..=nb {
                        if ext.square_distance(j)? < tol2 {
                            seq_array[i].push(ext.point(j)?.parameter());
                        }
                    }
                }
                seq_array[i].sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            }
        }
        for seq in &seq_array {
            sngl_seq.extend_from_slice(seq);
        }

        // Second pass inside sub-intervals between roots
        for i in 0..nb_int_c2 {
            if !seq_array[i].is_empty() {
                let mut pts = Vec::with_capacity(seq_array[i].len() + 2);
                pts.push(my_c2_disc[i]);
                pts.extend_from_slice(&seq_array[i]);
                pts.push(my_c2_disc[i + 1]);
                func.set_ratio(1.0 / ave_func[i]);
                for j in 0..pts.len() - 1 {
                    if pts[j + 1] - pts[j] > ptol {
                        let ext = ExtPC::with_range(&origin, &func, pts[j], pts[j + 1], tol_f)?;
                        if ext.is_done() {
                            let nb = ext.nb_ext()?;
                            for k in 1..=nb {
                                if ext.square_distance(k)? < tol2 {
                                    let t = ext.point(k)?.parameter();
                                    if t - pts[j] > ptol && pts[j + 1] - t > ptol {
                                        sngl_seq.push(t);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        if !sngl_seq.is_empty() {
            sngl_seq.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let mut dedup = Vec::with_capacity(sngl_seq.len());
            for v in sngl_seq {
                if dedup.last().is_none_or(|&prev| v - prev > ptol) {
                    dedup.push(v);
                }
            }
            let mut lens = Vec::with_capacity(dedup.len());
            for &s in &dedup {
                let (_, sd, sd2) = func.eval_d2(s)?;
                let n1 = sd.magnitude();
                let n2 = sd2.magnitude();
                let len = if n1 > REAL_SMALL {
                    (NULL_TOL / n1).min(MAX_SINGULAR)
                } else if n2 > REAL_SMALL {
                    (2.0 * NULL_TOL / n2).sqrt().min(MAX_SINGULAR)
                } else {
                    MAX_SINGULAR
                };
                lens.push(len);
            }
            if dedup.len() > 1 {
                let mut merged: Vec<(f64, f64)> = vec![(dedup[0], lens[0])];
                for i in 1..dedup.len() {
                    let last = merged.last_mut().unwrap();
                    let u12 = last.0 + last.1;
                    let u21 = dedup[i] - lens[i];
                    if u12 >= u21 {
                        let u11 = last.0 - last.1;
                        let u22 = dedup[i] + lens[i];
                        *last = ((u11 + u22) / 2.0, (u22 - u11) / 2.0);
                    } else {
                        merged.push((dedup[i], lens[i]));
                    }
                }
                self.my_sngl = merged.iter().map(|m| m.0).collect();
                self.my_sngl_len = merged.iter().map(|m| m.1).collect();
            } else {
                self.my_sngl = dedup;
                self.my_sngl_len = lens;
            }
            self.is_sngl = true;
        } else {
            self.my_sngl.clear();
            self.my_sngl_len.clear();
            self.is_sngl = false;
        }
        Ok(())
    }

    fn rotate_trihedron(
        tangent: &mut Vec3,
        normal: &mut Vec3,
        binormal: &mut Vec3,
        new_tangent: &Vec3,
    ) -> bool {
        let inf_cos = occt_libm::cos(angular());
        let mut axis = tangent.crossed(new_tangent);
        let nt = axis.magnitude();
        if nt <= REAL_SMALL {
            return true;
        }
        axis.divide(nt);
        let (px, py, pz) = (axis.x(), axis.y(), axis.z());
        let c = cos_angle(tangent, new_tangent);
        let ac = 1.0 - c;
        let s = (1.0 - c * c).sqrt();

        let v11 = Vec3::new(ac * px * px + c, ac * px * py - pz * s, ac * px * pz + py * s);
        let v12 = Vec3::new(ac * px * px + c, ac * px * py + pz * s, ac * px * pz - py * s);
        let v21 = Vec3::new(ac * px * py + pz * s, ac * py * py + c, ac * py * pz - px * s);
        let v22 = Vec3::new(ac * px * py - pz * s, ac * py * py + c, ac * py * pz + px * s);
        let v31 = Vec3::new(ac * px * pz - py * s, ac * py * pz + px * s, ac * pz * pz + c);
        let v32 = Vec3::new(ac * px * pz + py * s, ac * py * pz - px * s, ac * pz * pz + c);

        let t1 = Vec3::new(tangent.dot(&v11), tangent.dot(&v21), tangent.dot(&v31));
        let t2 = Vec3::new(tangent.dot(&v12), tangent.dot(&v22), tangent.dot(&v32));
        if cos_angle(&t1, new_tangent) >= cos_angle(&t2, new_tangent) {
            *tangent = t1;
            *normal = Vec3::new(normal.dot(&v11), normal.dot(&v21), normal.dot(&v31));
            *binormal = Vec3::new(binormal.dot(&v11), binormal.dot(&v21), binormal.dot(&v31));
        } else {
            *tangent = t2;
            *normal = Vec3::new(normal.dot(&v12), normal.dot(&v22), normal.dot(&v32));
            *binormal = Vec3::new(binormal.dot(&v12), binormal.dot(&v22), binormal.dot(&v32));
        }
        cos_angle(tangent, new_tangent) >= inf_cos
    }

    fn do_singular(&mut self, u: f64, idx: usize) -> Result<(Option<(Vec3, Vec3, i32, i32, i32, i32)>, f64)> {
        let max_n = 20i32;
        let mut h = 2.0 * self.my_sngl_len[idx];
        let (a, b) = self.get_interval();
        if u >= (a + b) / 2.0 {
            h = -h;
        }
        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?;
        let mut i = 1i32;
        let mut tangent = Vec3::new(0.0, 0.0, 0.0);
        let mut found_t = false;
        while i <= max_n {
            tangent = trimmed.dn(u, i)?;
            if tangent.magnitude() > confusion() {
                found_t = true;
                break;
            }
            i += 1;
        }
        if !found_t {
            return Ok((None, 0.0));
        }
        tangent.normalize()?;
        let n = i;
        i += 1;
        let mut binormal = Vec3::new(0.0, 0.0, 0.0);
        let mut found_b = false;
        while i <= max_n {
            binormal = tangent.crossed(&trimmed.dn(u, i)?);
            let magn = binormal.magnitude();
            if magn > confusion() {
                let next_bn = tangent.crossed(&trimmed.dn(u, i + 1)?);
                if next_bn.magnitude() > magn {
                    i += 1;
                    binormal = next_bn;
                }
                found_b = true;
                break;
            }
            i += 1;
        }
        if !found_b {
            return Ok((None, h));
        }
        binormal.normalize()?;
        let k = i;
        let d0_h = self.d0(u + h)?;
        let Some(d0_h) = d0_h else {
            return Ok((None, 0.0));
        };
        let t_flag = if tangent.angle(&d0_h.tangent)? > std::f64::consts::FRAC_PI_2 { -1 } else { 1 };
        let bn_flag = if binormal.angle(&d0_h.binormal)? > std::f64::consts::FRAC_PI_2 { -1 } else { 1 };
        Ok((Some((tangent, binormal, n, k, t_flag, bn_flag)), 0.0))
    }

    fn mapped_shape(s: Shape) -> Result<Shape> {
        match s {
            Shape::C0 => Ok(Shape::C2),
            Shape::C1 => Ok(Shape::C3),
            Shape::C2 | Shape::C3 | Shape::CN => Ok(Shape::CN),
            _ => Err(Error::OutOfRange("GeomFill_Frenet: invalid continuity")),
        }
    }
}

impl TrihedronLaw for Frenet {
    fn set_curve(&mut self, c: &GeomAdaptorCurve) -> Result<bool> {
        self.my_curve = Some(c.clone());
        self.my_trimmed = Some(c.clone());
        match c.get_type() {
            CurveType::Circle
            | CurveType::Ellipse
            | CurveType::Hyperbola
            | CurveType::Parabola
            | CurveType::Line => {
                self.is_sngl = false;
                self.my_sngl.clear();
                self.my_sngl_len.clear();
            }
            _ => {
                self.init()?;
            }
        }
        Ok(true)
    }

    fn copy_box(&self) -> Result<Box<dyn TrihedronLaw>> {
        let mut copy = Frenet::new();
        if let Some(ref c) = self.my_curve {
            copy.set_curve(c)?;
        }
        Ok(Box::new(copy))
    }

    fn d0(&mut self, the_param: f64) -> Result<Option<TrihedronD0>> {
        let mut delta = 0.0;
        if let Some(idx) = self.is_singular(the_param) {
            let (res, d) = self.do_singular(the_param, idx)?;
            if let Some((t, bn, _, _, t_flag, bn_flag)) = res {
                let tangent = t.multiplied(t_flag as f64);
                let binormal = bn.multiplied(bn_flag as f64);
                let normal = binormal.crossed(&tangent);
                return Ok(Some(TrihedronD0 { tangent, normal, binormal }));
            }
            delta = d;
        }

        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?.clone();
        let a_param = the_param + delta;
        let r = trimmed.d2(a_param)?;
        let mut tangent = r.d1;
        let mut binormal = r.d2;

        let u_inf = trimmed.first_parameter();
        let u_sup = trimmed.last_parameter();
        let a_delta = (u_sup - u_inf) * 1.0e-3;
        let mut ndu = tangent.magnitude();

        if ndu <= REAL_SMALL {
            let mut an_index = 1i32;
            let mut a_tn = Vec3::new(0.0, 0.0, 0.0);
            let mut found = false;
            while !found && an_index < MAX_DERIV_ORDER {
                an_index += 1;
                a_tn = trimmed.dn(the_param, an_index)?;
                ndu = a_tn.magnitude();
                found = ndu > REAL_SMALL;
            }
            if found {
                let u = if the_param - u_inf < a_delta {
                    the_param + a_delta
                } else {
                    the_param - a_delta
                };
                let p1 = trimmed.d0(the_param.min(u))?;
                let p2 = trimmed.d0(the_param.max(u))?;
                let v1 = Vec3::from_points(&p1, &p2);
                if a_tn.dot(&v1) < 0.0 {
                    a_tn = a_tn.reversed();
                }
            } else {
                let (p1, p2, p3, grown) = if the_param - u_inf < 2.0 * a_delta {
                    (
                        trimmed.d0(the_param)?,
                        trimmed.d0(the_param + a_delta)?,
                        trimmed.d0(the_param + 2.0 * a_delta)?,
                        true,
                    )
                } else {
                    (
                        trimmed.d0(the_param - 2.0 * a_delta)?,
                        trimmed.d0(the_param - a_delta)?,
                        trimmed.d0(the_param)?,
                        false,
                    )
                };
                let v1 = Vec3::from_xyz(p1.xyz());
                let v2 = Vec3::from_xyz(p2.xyz());
                let v3 = Vec3::from_xyz(p3.xyz());
                a_tn = if grown {
                    v1.multiplied(-3.0).added(&v2.multiplied(4.0)).subtracted(&v3)
                } else {
                    v1.subtracted(&v2.multiplied(4.0)).added(&v3.multiplied(3.0))
                };
            }
            let d_par = 10.0 * a_delta;
            let near = if the_param - u_inf < d_par {
                a_param + d_par
            } else {
                a_param - d_par
            };
            let Some(mut d0_n) = self.d0(near)? else {
                return Ok(None);
            };
            if !Self::rotate_trihedron(&mut d0_n.tangent, &mut d0_n.normal, &mut d0_n.binormal, &a_tn) {
                return Ok(None);
            }
            Ok(Some(d0_n))
        } else {
            tangent = tangent.divided(ndu);
            binormal = tangent.crossed(&binormal);
            let norm = binormal.magnitude();
            if norm <= REAL_SMALL {
                let axe = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), occt_gp::Dir::from_vec(tangent)?);
                binormal = Vec3::from_xyz(axe.y_direction().xyz());
            } else {
                binormal.normalize()?;
            }
            let normal = binormal.crossed(&tangent);
            Ok(Some(TrihedronD0 { tangent, normal, binormal }))
        }
    }

    fn d1(&mut self, param: f64) -> Result<Option<TrihedronD1>> {
        let mut delta = 0.0;
        if let Some(idx) = self.is_singular(param) {
            let (res, d) = self.do_singular(param, idx)?;
            if let Some((mut tangent, mut binormal, n, k, t_flag, bn_flag)) = res {
                let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?;
                let f = trimmed.dn(param, n)?;
                let df = trimmed.dn(param, n + 1)?;
                let mut dtangent = f_deriv(&f, &df);
                let dtmp = trimmed.dn(param, k)?;
                let f2 = tangent.crossed(&dtmp);
                let df2 = dtangent.crossed(&dtmp).added(&tangent.crossed(&trimmed.dn(param, k + 1)?));
                let mut dbinormal = f_deriv(&f2, &df2);
                if t_flag < 0 {
                    tangent = tangent.reversed();
                    dtangent = dtangent.reversed();
                }
                if bn_flag < 0 {
                    binormal = binormal.reversed();
                    dbinormal = dbinormal.reversed();
                }
                let normal = binormal.crossed(&tangent);
                let dnormal = dbinormal.crossed(&tangent).added(&binormal.crossed(&dtangent));
                return Ok(Some(TrihedronD1 {
                    tangent,
                    dtangent,
                    normal,
                    dnormal,
                    binormal,
                    dbinormal,
                }));
            }
            delta = d;
        }

        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?;
        let r = trimmed.d3(param + delta)?;
        let (dc1, dc2, dc3) = (r.d1, r.d2, r.d3);
        let tangent = dc1.normalized()?;
        if tangent.crossed(&dc2).magnitude() <= REAL_SMALL {
            let axe = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), occt_gp::Dir::from_vec(tangent)?);
            let zero = Vec3::new(0.0, 0.0, 0.0);
            return Ok(Some(TrihedronD1 {
                tangent,
                dtangent: zero,
                normal: Vec3::from_xyz(axe.x_direction().xyz()),
                dnormal: zero,
                binormal: Vec3::from_xyz(axe.y_direction().xyz()),
                dbinormal: zero,
            }));
        }
        let binormal = tangent.crossed(&dc2).normalized()?;
        let normal = binormal.crossed(&tangent);
        let dtangent = f_deriv(&dc1, &dc2);
        let idc1 = tangent.crossed(&dc2);
        let idc2 = dtangent.crossed(&dc2).added(&tangent.crossed(&dc3));
        let dbinormal = f_deriv(&idc1, &idc2);
        let dnormal = dbinormal.crossed(&tangent).added(&binormal.crossed(&dtangent));
        Ok(Some(TrihedronD1 { tangent, dtangent, normal, dnormal, binormal, dbinormal }))
    }

    fn d2(&mut self, param: f64) -> Result<Option<TrihedronD2>> {
        let mut delta = 0.0;
        if let Some(idx) = self.is_singular(param) {
            let (res, d) = self.do_singular(param, idx)?;
            if let Some((mut tangent, mut binormal, n, k, t_flag, bn_flag)) = res {
                let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?;
                let f = trimmed.dn(param, n)?;
                let df = trimmed.dn(param, n + 1)?;
                let d2f = trimmed.dn(param, n + 2)?;
                let mut dtangent = f_deriv(&f, &df);
                let mut d2tangent = d_deriv(&f, &df, &d2f);
                let dtmp1 = trimmed.dn(param, k)?;
                let dtmp2 = trimmed.dn(param, k + 1)?;
                let f2 = tangent.crossed(&dtmp1);
                let df2 = dtangent.crossed(&dtmp1).added(&tangent.crossed(&dtmp2));
                let d2f2 = d2tangent
                    .crossed(&dtmp1)
                    .added(&dtangent.crossed(&dtmp2).multiplied(2.0))
                    .added(&tangent.crossed(&trimmed.dn(param, k + 2)?));
                let mut dbinormal = f_deriv(&f2, &df2);
                let mut d2binormal = d_deriv(&f2, &df2, &d2f2);
                if t_flag < 0 {
                    tangent = tangent.reversed();
                    dtangent = dtangent.reversed();
                    d2tangent = d2tangent.reversed();
                }
                if bn_flag < 0 {
                    binormal = binormal.reversed();
                    dbinormal = dbinormal.reversed();
                    d2binormal = d2binormal.reversed();
                }
                let normal = binormal.crossed(&tangent);
                let dnormal = dbinormal.crossed(&tangent).added(&binormal.crossed(&dtangent));
                let d2normal = d2binormal
                    .crossed(&tangent)
                    .added(&dbinormal.crossed(&dtangent).multiplied(2.0))
                    .added(&binormal.crossed(&d2tangent));
                return Ok(Some(TrihedronD2 {
                    tangent,
                    dtangent,
                    d2tangent,
                    normal,
                    dnormal,
                    d2normal,
                    binormal,
                    dbinormal,
                    d2binormal,
                }));
            }
            delta = d;
        }

        let trimmed = self.my_trimmed.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?;
        let tp = param + delta;
        let r = trimmed.d3(tp)?;
        let dc4 = trimmed.dn(tp, 4)?;
        let (dc1, dc2, dc3) = (r.d1, r.d2, r.d3);
        let tangent = dc1.normalized()?;
        if tangent.crossed(&dc2).magnitude() <= REAL_SMALL {
            let axe = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), occt_gp::Dir::from_vec(tangent)?);
            let zero = Vec3::new(0.0, 0.0, 0.0);
            return Ok(Some(TrihedronD2 {
                tangent,
                dtangent: zero,
                d2tangent: zero,
                normal: Vec3::from_xyz(axe.x_direction().xyz()),
                dnormal: zero,
                d2normal: zero,
                binormal: Vec3::from_xyz(axe.y_direction().xyz()),
                dbinormal: zero,
                d2binormal: zero,
            }));
        }
        let binormal = tangent.crossed(&dc2).normalized()?;
        let normal = binormal.crossed(&tangent);
        let dtangent = f_deriv(&dc1, &dc2);
        let d2tangent = d_deriv(&dc1, &dc2, &dc3);
        let idc1 = tangent.crossed(&dc2);
        let idc2 = dtangent.crossed(&dc2).added(&tangent.crossed(&dc3));
        let idc3 = d2tangent
            .crossed(&dc2)
            .added(&dtangent.crossed(&dc3).multiplied(2.0))
            .added(&tangent.crossed(&dc4));
        let dbinormal = f_deriv(&idc1, &idc2);
        let d2binormal = d_deriv(&idc1, &idc2, &idc3);
        let dnormal = dbinormal.crossed(&tangent).added(&binormal.crossed(&dtangent));
        let d2normal = d2binormal
            .crossed(&tangent)
            .added(&dbinormal.crossed(&dtangent).multiplied(2.0))
            .added(&binormal.crossed(&d2tangent));
        Ok(Some(TrihedronD2 {
            tangent,
            dtangent,
            d2tangent,
            normal,
            dnormal,
            d2normal,
            binormal,
            dbinormal,
            d2binormal,
        }))
    }

    fn nb_intervals(&self, s: Shape) -> Result<i32> {
        let tmp_s = Self::mapped_shape(s)?;
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?;
        if !self.is_sngl {
            return Ok(my_curve.nb_intervals(tmp_s)?);
        }
        let trim_int = my_curve.intervals(tmp_s)?;
        let fusion = fuse_intervals(&trim_int, &self.my_sngl, p_confusion(), true);
        Ok(fusion.len() as i32 - 1)
    }

    fn intervals(&self, t: &mut [f64], s: Shape) -> Result<()> {
        let tmp_s = Self::mapped_shape(s)?;
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?;
        if !self.is_sngl {
            let iv = my_curve.intervals(tmp_s)?;
            t[..iv.len()].copy_from_slice(&iv);
            return Ok(());
        }
        let trim_int = my_curve.intervals(tmp_s)?;
        let fusion = fuse_intervals(&trim_int, &self.my_sngl, p_confusion(), true);
        t[..fusion.len()].copy_from_slice(&fusion);
        Ok(())
    }

    fn set_interval(&mut self, first: f64, last: f64) -> Result<()> {
        let my_curve = self.my_curve.as_ref().ok_or(Error::NullObject("GeomFill_Frenet"))?;
        self.my_trimmed = Some(my_curve.trim(first, last, 0.0)?);
        Ok(())
    }

    fn get_interval(&self) -> (f64, f64) {
        match self.my_trimmed {
            Some(ref c) => (c.first_parameter(), c.last_parameter()),
            None => (0.0, 0.0),
        }
    }

    fn get_average_law(&mut self) -> Result<TrihedronD0> {
        let num = 20;
        let (f, l) = self.get_interval();
        let step = (l - f) / num as f64;
        let mut at = Vec3::new(0.0, 0.0, 0.0);
        let mut an = Vec3::new(0.0, 0.0, 0.0);
        for i in 0..=num {
            let mut p = f + i as f64 * step;
            if p > l {
                p = l;
            }
            if let Some(d0) = self.d0(p)? {
                at += d0.tangent;
                an += d0.normal;
            }
        }
        at.divide((num + 1) as f64);
        an.divide((num + 1) as f64);
        at.normalize()?;
        let abn = at.crossed(&an).normalized()?;
        let an = abn.crossed(&at);
        Ok(TrihedronD0 { tangent: at, normal: an, binormal: abn })
    }

    fn is_constant(&self) -> bool {
        self.my_curve.as_ref().is_some_and(|c| c.get_type() == CurveType::Line)
    }

    fn is_only_by_3d_curve(&self) -> bool {
        true
    }
}
