//! Port of `ShapeAnalysis_Surface.{hxx,lxx,cxx}`.

use std::ops::Sub;
use std::sync::Arc;

use occt_bnd::geom_bnd_lib;
use occt_bnd::BndBox;
use occt_brepadaptor::SurfaceAdaptor;
use occt_extrema2::ext_ps::ExtPS;
use occt_extrema2::gen_ext_ps::ExtFlag;
use occt_geom::{GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface, Surface, SurfaceType};
use occt_gp::{elslib, Pnt, Pnt2d, precision, Vec3};

use crate::shape_analysis::curve::ShapeAnalysisCurve;
use crate::shape_analysis::adjust_by_period;

#[inline]
fn restrict_bound(first: &mut f64, last: &mut f64) {
    let is_f_inf = precision::is_negative_infinite(*first);
    let is_l_inf = precision::is_positive_infinite(*last);
    if is_f_inf || is_l_inf {
        if is_f_inf && is_l_inf {
            *first = -1000.0;
            *last = 1000.0;
        } else if is_f_inf {
            *first = *last - 2000.0;
        } else {
            *last = *first + 2000.0;
        }
    }
}

#[inline]
fn restrict_bounds(uf: &mut f64, ul: &mut f64, vf: &mut f64, vl: &mut f64) {
    restrict_bound(uf, ul);
    restrict_bound(vf, vl);
}

fn compute_iso(surf: &HSurface, utype: bool, par: f64) -> Option<HCurve> {
    let res = if utype { surf.u_iso(par) } else { surf.v_iso(par) };
    res.ok().map(Arc::new)
}

/// `ShapeAnalysis_Surface`: surface analysis, singularity detection, closedness checks,
/// and 3D-to-UV projection (`ValueOfUV`, `NextValueOfUV`, `UVFromIso`).
#[derive(Clone)]
pub struct ShapeAnalysisSurface {
    surf: HSurface,
    ad_sur: GeomAdaptorSurface,
    ext_ps: Option<ExtPS>,
    ext_ok: bool,
    nb_deg: i32,
    preci: [f64; 4],
    p3d: [Pnt; 4],
    first_p2d: [Pnt2d; 4],
    last_p2d: [Pnt2d; 4],
    first_par: [f64; 4],
    last_par: [f64; 4],
    u_iso_deg: [bool; 4],
    isos: bool,
    iso_boxes: bool,
    iso_uf: Option<HCurve>,
    iso_ul: Option<HCurve>,
    iso_vf: Option<HCurve>,
    iso_vl: Option<HCurve>,
    bnd_uf: BndBox,
    bnd_ul: BndBox,
    bnd_vf: BndBox,
    bnd_vl: BndBox,
    gap: f64,
    u_delt: f64,
    v_delt: f64,
    u_close_val: f64,
    v_close_val: f64,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
}

impl ShapeAnalysisSurface {
    pub fn new(surf: HSurface) -> Self {
        let (uf, ul, vf, vl) = surf.bounds();
        let ad_sur = GeomAdaptorSurface::new(&surf).expect("valid GeomAdaptorSurface");
        Self {
            surf,
            ad_sur,
            ext_ps: None,
            ext_ok: false,
            nb_deg: -1,
            preci: [0.0; 4],
            p3d: [Pnt::new(0.0, 0.0, 0.0); 4],
            first_p2d: [Pnt2d::new(0.0, 0.0); 4],
            last_p2d: [Pnt2d::new(0.0, 0.0); 4],
            first_par: [0.0; 4],
            last_par: [0.0; 4],
            u_iso_deg: [false; 4],
            isos: false,
            iso_boxes: false,
            iso_uf: None,
            iso_ul: None,
            iso_vf: None,
            iso_vl: None,
            bnd_uf: BndBox::new(),
            bnd_ul: BndBox::new(),
            bnd_vf: BndBox::new(),
            bnd_vl: BndBox::new(),
            gap: 0.0,
            u_delt: 0.01,
            v_delt: 0.01,
            u_close_val: -1.0,
            v_close_val: -1.0,
            uf,
            ul,
            vf,
            vl,
        }
    }

    pub fn init(&mut self, surf: HSurface) {
        if Arc::ptr_eq(&self.surf, &surf) {
            return;
        }
        let (uf, ul, vf, vl) = surf.bounds();
        self.ext_ok = false;
        self.ext_ps = None;
        self.surf = surf.clone();
        self.nb_deg = -1;
        self.u_close_val = -1.0;
        self.v_close_val = -1.0;
        self.gap = 0.0;
        self.uf = uf;
        self.ul = ul;
        self.vf = vf;
        self.vl = vl;
        self.ad_sur = GeomAdaptorSurface::new(&surf).expect("valid GeomAdaptorSurface");
        self.isos = false;
        self.iso_boxes = false;
        self.iso_uf = None;
        self.iso_ul = None;
        self.iso_vf = None;
        self.iso_vl = None;
    }

    pub fn surface(&self) -> &HSurface {
        &self.surf
    }

    pub fn adaptor3d(&self) -> &GeomAdaptorSurface {
        &self.ad_sur
    }

    pub fn gap(&self) -> f64 {
        self.gap
    }

    pub fn bounds(&self) -> (f64, f64, f64, f64) {
        (self.uf, self.ul, self.vf, self.vl)
    }

    pub fn set_domain(&mut self, u1: f64, u2: f64, v1: f64, v2: f64) {
        self.uf = u1;
        self.ul = u2;
        self.vf = v1;
        self.vl = v2;
    }

    pub fn u_close_val(&self) -> f64 {
        self.u_close_val
    }

    pub fn v_close_val(&self) -> f64 {
        self.v_close_val
    }

    pub fn value(&self, u: f64, v: f64) -> Pnt {
        self.ad_sur.d0(u, v).unwrap_or(Pnt::new(0.0, 0.0, 0.0))
    }

    pub fn value_pnt2d(&self, p2d: Pnt2d) -> Pnt {
        self.value(p2d.x(), p2d.y())
    }

    pub fn compute_singularities(&mut self) {
        if self.nb_deg >= 0 {
            return;
        }
        let (su1, su2, sv1, sv2) = self.bounds();
        self.nb_deg = 0;

        match self.surf.as_ref() {
            Surface::Cone(cone) => {
                let v_apex = -cone.ref_radius() / occt_libm::sin(cone.semi_angle());
                self.preci[0] = 0.0;
                self.p3d[0] = cone.apex();
                self.first_p2d[0] = Pnt2d::new(su1, v_apex);
                self.last_p2d[0] = Pnt2d::new(su2, v_apex);
                self.first_par[0] = su1;
                self.last_par[0] = su2;
                self.u_iso_deg[0] = false;
                self.nb_deg = 1;
            }
            Surface::Torus(tor) => {
                let minor_r = tor.minor_radius();
                let major_r = tor.major_radius();
                let ang = (major_r / minor_r).min(1.0).acos();
                let prec = (major_r - minor_r).max(0.0);
                self.preci[0] = prec;
                self.preci[1] = prec;
                let pi = std::f64::consts::PI;
                self.p3d[0] = self.surf.value(0.0, pi - ang).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                self.first_p2d[0] = Pnt2d::new(su1, pi - ang);
                self.last_p2d[0] = Pnt2d::new(su2, pi - ang);
                self.p3d[1] = self.surf.value(0.0, pi + ang).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                self.first_p2d[1] = Pnt2d::new(su2, pi + ang);
                self.last_p2d[1] = Pnt2d::new(su1, pi + ang);
                self.first_par[0] = su1;
                self.first_par[1] = su1;
                self.last_par[0] = su2;
                self.last_par[1] = su2;
                self.u_iso_deg[0] = false;
                self.u_iso_deg[1] = false;
                self.nb_deg = if major_r > minor_r { 1 } else { 2 };
            }
            Surface::Sphere(_) => {
                self.preci[0] = 0.0;
                self.preci[1] = 0.0;
                self.p3d[0] = self.surf.value(su1, sv2).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                self.p3d[1] = self.surf.value(su1, sv1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                self.first_p2d[0] = Pnt2d::new(su2, sv2);
                self.last_p2d[0] = Pnt2d::new(su1, sv2);
                self.first_p2d[1] = Pnt2d::new(su1, sv1);
                self.last_p2d[1] = Pnt2d::new(su2, sv1);
                self.first_par[0] = su1;
                self.first_par[1] = su1;
                self.last_par[0] = su2;
                self.last_par[1] = su2;
                self.u_iso_deg[0] = false;
                self.u_iso_deg[1] = false;
                self.nb_deg = 2;
            }
            Surface::Bezier(_)
            | Surface::BSpline(_)
            | Surface::RectangularTrimmed(_)
            | Surface::Revolution(_)
            | Surface::Offset(_) => {
                let um = 0.5 * (su1 + su2);
                let vm = 0.5 * (sv1 + sv2);
                self.p3d[0] = self.value(su1, vm);
                self.first_p2d[0] = Pnt2d::new(su1, sv2);
                self.last_p2d[0] = Pnt2d::new(su1, sv1);

                self.p3d[1] = self.value(su2, vm);
                self.first_p2d[1] = Pnt2d::new(su2, sv1);
                self.last_p2d[1] = Pnt2d::new(su2, sv2);

                self.p3d[2] = self.value(um, sv1);
                self.first_p2d[2] = Pnt2d::new(su1, sv1);
                self.last_p2d[2] = Pnt2d::new(su2, sv1);

                self.p3d[3] = self.value(um, sv2);
                self.first_p2d[3] = Pnt2d::new(su2, sv2);
                self.last_p2d[3] = Pnt2d::new(su1, sv2);

                self.first_par = [sv1, sv1, su1, su1];
                self.last_par = [sv2, sv2, su2, su2];
                self.u_iso_deg = [true, true, false, false];

                let c1 = self.value(su1, sv1);
                let c2 = self.value(su1, sv2);
                let c3 = self.value(su2, sv1);
                let c4 = self.value(su2, sv2);

                self.preci[0] = c1.distance(&c2).max(self.p3d[0].distance(&c1).max(self.p3d[0].distance(&c2)));
                self.preci[1] = c3.distance(&c4).max(self.p3d[1].distance(&c3).max(self.p3d[1].distance(&c4)));
                self.preci[2] = c1.distance(&c3).max(self.p3d[2].distance(&c1).max(self.p3d[2].distance(&c3)));
                self.preci[3] = c2.distance(&c4).max(self.p3d[3].distance(&c2).max(self.p3d[3].distance(&c4)));

                self.nb_deg = 4;
            }
            _ => {}
        }
        self.sort_singularities();
    }

    fn sort_singularities(&mut self) {
        let nb = self.nb_deg as usize;
        for i in 0..nb.saturating_sub(1) {
            let mut min_preci = self.preci[i];
            let mut min_index = i;
            for j in i + 1..nb {
                if min_preci > self.preci[j] {
                    min_preci = self.preci[j];
                    min_index = j;
                }
            }
            if min_index != i {
                self.preci.swap(min_index, i);
                self.p3d.swap(min_index, i);
                self.first_p2d.swap(min_index, i);
                self.last_p2d.swap(min_index, i);
                self.first_par.swap(min_index, i);
                self.last_par.swap(min_index, i);
                self.u_iso_deg.swap(min_index, i);
            }
        }
    }

    pub fn has_singularities(&mut self, preci: f64) -> bool {
        self.nb_singularities(preci) > 0
    }

    pub fn nb_singularities(&mut self, preci: f64) -> i32 {
        if self.nb_deg < 0 {
            self.compute_singularities();
        }
        let mut nb = 0;
        for i in 0..self.nb_deg as usize {
            if self.preci[i] <= preci {
                nb += 1;
            }
        }
        nb
    }

    /// 1-based lookup. Returns `(preci, p3d, first_p2d, last_p2d, first_par, last_par, u_iso_deg)`.
    pub fn singularity(&mut self, num: i32) -> Option<(f64, Pnt, Pnt2d, Pnt2d, f64, f64, bool)> {
        if self.nb_deg < 0 {
            self.compute_singularities();
        }
        if num < 1 || num > self.nb_deg {
            return None;
        }
        let i = (num - 1) as usize;
        Some((
            self.preci[i],
            self.p3d[i],
            self.first_p2d[i],
            self.last_p2d[i],
            self.first_par[i],
            self.last_par[i],
            self.u_iso_deg[i],
        ))
    }

    pub fn is_degenerated_pnt(&mut self, p3d: Pnt, preci: f64) -> bool {
        if self.nb_deg < 0 {
            self.compute_singularities();
        }
        let nb = self.nb_deg as usize;
        for i in 0..nb {
            if self.preci[i] > preci {
                break;
            }
            self.gap = self.p3d[i].distance(&p3d);
            if self.gap <= preci {
                return true;
            }
        }
        false
    }

    pub fn degenerated_values(&mut self, p3d: Pnt, preci: f64) -> Option<(Pnt2d, Pnt2d, f64, f64)> {
        if self.nb_deg < 0 {
            self.compute_singularities();
        }
        let mut ind_min = -1i32;
        let mut gap_min = precision::REAL_LAST;
        let nb = self.nb_deg as usize;
        for i in 0..nb {
            if self.preci[i] > preci {
                break;
            }
            self.gap = self.p3d[i].distance(&p3d);
            if self.gap <= preci && gap_min > self.gap {
                gap_min = self.gap;
                ind_min = i as i32;
            }
        }
        if ind_min >= 0 {
            let idx = ind_min as usize;
            self.gap = gap_min;
            Some((self.first_p2d[idx], self.last_p2d[idx], self.first_par[idx], self.last_par[idx]))
        } else {
            None
        }
    }

    pub fn project_degenerated(&mut self, p3d: Pnt, preci: f64, neighbour: Pnt2d, result: &mut Pnt2d) -> bool {
        if self.nb_deg < 0 {
            self.compute_singularities();
        }
        let mut ind_min = -1i32;
        let mut gap_min = precision::REAL_LAST;
        let prec2 = preci * preci;
        let nb = self.nb_deg as usize;
        for i in 0..nb {
            if self.preci[i] > preci {
                break;
            }
            let mut gap2 = self.p3d[i].square_distance(&p3d);
            if gap2 > prec2 {
                let vr = self.value(result.x(), result.y());
                gap2 = gap2.min(self.p3d[i].square_distance(&vr));
            }
            if gap2 <= prec2 && gap_min > gap2 {
                gap_min = gap2;
                ind_min = i as i32;
            }
        }
        if ind_min < 0 {
            return false;
        }
        self.gap = gap_min.sqrt();
        if !self.u_iso_deg[ind_min as usize] {
            result.set_x(neighbour.x());
        } else {
            result.set_y(neighbour.y());
        }
        true
    }

    pub fn project_degenerated_seq(
        &mut self,
        points: &[Pnt],
        pnt2d: &mut [Pnt2d],
        preci: f64,
        direct: bool,
    ) -> bool {
        if self.nb_deg < 0 {
            self.compute_singularities();
        }
        let nbr_pnt = points.len() as i32;
        if nbr_pnt == 0 {
            return false;
        }
        let step = if direct { 1i32 } else { -1i32 };
        let mut ind_min = -1i32;
        let mut gap_min = precision::REAL_LAST;
        let prec2 = preci * preci;
        let j0 = if direct { 1i32 } else { nbr_pnt };
        for i in 0..self.nb_deg as usize {
            if self.preci[i] > preci {
                break;
            }
            let mut gap2 = self.p3d[i].square_distance(&points[(j0 - 1) as usize]);
            if gap2 > prec2 {
                let p = pnt2d[(j0 - 1) as usize];
                gap2 = gap2.min(self.p3d[i].square_distance(&self.value(p.x(), p.y())));
            }
            if gap2 <= prec2 && gap_min > gap2 {
                gap_min = gap2;
                ind_min = i as i32;
            }
        }
        if ind_min < 0 {
            return false;
        }
        let idx = ind_min as usize;
        self.gap = gap_min.sqrt();
        let mut pk = Pnt2d::new(0.0, 0.0);
        let mut k = j0 + step;
        while k <= nbr_pnt && k >= 1 {
            pk = pnt2d[(k - 1) as usize];
            let p1 = points[(k - 1) as usize];
            if self.p3d[idx].square_distance(&p1) > prec2
                && self.p3d[idx].square_distance(&self.value(pk.x(), pk.y())) > prec2
            {
                break;
            }
            k += step;
        }
        if k < 1 || k > nbr_pnt {
            let x1 = if self.u_iso_deg[idx] { pnt2d[0].y() } else { pnt2d[0].x() };
            let x2 = if self.u_iso_deg[idx] {
                pnt2d[(nbr_pnt - 1) as usize].y()
            } else {
                pnt2d[(nbr_pnt - 1) as usize].x()
            };
            for j in 1..=nbr_pnt {
                let x = (x1 * (nbr_pnt - j) as f64 + x2 * (j - 1) as f64) / (nbr_pnt - 1) as f64;
                if !self.u_iso_deg[idx] {
                    pnt2d[(j - 1) as usize].set_x(x);
                } else {
                    pnt2d[(j - 1) as usize].set_y(x);
                }
            }
            return true;
        }
        let mut j = k - step;
        while j <= nbr_pnt && j >= 1 {
            if !self.u_iso_deg[idx] {
                pnt2d[(j - 1) as usize].set_x(pk.x());
            } else {
                pnt2d[(j - 1) as usize].set_y(pk.y());
            }
            j -= step;
        }
        true
    }

    pub fn is_degenerated_segment(&self, p2d1: Pnt2d, p2d2: Pnt2d, tol: f64, ratio: f64) -> bool {
        let p1 = self.value(p2d1.x(), p2d1.y());
        let p2 = self.value(p2d2.x(), p2d2.y());
        let pm = self.value(0.5 * (p2d1.x() + p2d2.x()), 0.5 * (p2d1.y() + p2d2.y()));
        let mut max3d = p1.distance(&p2).max(pm.distance(&p1).max(pm.distance(&p2)));
        if max3d > tol {
            return false;
        }
        let ru = self.ad_sur.u_resolution(1.0);
        let rv = self.ad_sur.v_resolution(1.0);
        if ru < precision::p_confusion() || rv < precision::p_confusion() {
            return false;
        }
        let du = (p2d1.x() - p2d2.x()).abs() / ru;
        let dv = (p2d1.y() - p2d2.y()).abs() / rv;
        max3d *= ratio;
        du * du + dv * dv > max3d * max3d
    }

    pub fn compute_bound_isos(&mut self) {
        if self.isos {
            return;
        }
        self.isos = true;
        self.iso_uf = compute_iso(&self.surf, true, self.uf);
        self.iso_ul = compute_iso(&self.surf, true, self.ul);
        self.iso_vf = compute_iso(&self.surf, false, self.vf);
        self.iso_vl = compute_iso(&self.surf, false, self.vl);
    }

    pub fn u_iso(&mut self, u: f64) -> Option<HCurve> {
        if u == self.uf {
            self.compute_bound_isos();
            return self.iso_uf.clone();
        }
        if u == self.ul {
            self.compute_bound_isos();
            return self.iso_ul.clone();
        }
        compute_iso(&self.surf, true, u)
    }

    pub fn v_iso(&mut self, v: f64) -> Option<HCurve> {
        if v == self.vf {
            self.compute_bound_isos();
            return self.iso_vf.clone();
        }
        if v == self.vl {
            self.compute_bound_isos();
            return self.iso_vl.clone();
        }
        compute_iso(&self.surf, false, v)
    }

    pub fn is_u_closed(&mut self, preci: f64) -> bool {
        let prec = preci.max(precision::confusion());
        let mut mid_val = -1.0;
        if self.u_close_val < 0.0 {
            let (mut uf, mut ul, mut vf, mut vl) = self.bounds();
            restrict_bounds(&mut uf, &mut ul, &mut vf, &mut vl);
            self.u_delt = (ul - uf).abs() / 20.0;
            if self.surf.is_u_closed() {
                self.u_close_val = 0.0;
                self.u_delt = 0.0;
                self.gap = 0.0;
                return true;
            }
            let surf_type = if matches!(self.surf.as_ref(), Surface::RectangularTrimmed(_)) {
                SurfaceType::OtherSurface
            } else {
                self.ad_sur.get_type()
            };
            match surf_type {
                SurfaceType::Plane => self.u_close_val = precision::REAL_LAST,
                SurfaceType::SurfaceOfExtrusion => {
                    if let Surface::LinearExtrusion(extr) = self.surf.as_ref() {
                        let f = extr.basis_curve().first_parameter();
                        let l = extr.basis_curve().last_parameter();
                        if !precision::is_infinite(f) && !precision::is_infinite(l) {
                            let (Ok(p1), Ok(p2), Ok(pm)) =
                                (extr.basis_curve().value(f), extr.basis_curve().value(l), extr.basis_curve().value((f + l) / 2.0))
                            else {
                                self.u_close_val = precision::REAL_LAST;
                                self.gap = self.u_close_val.sqrt();
                                self.u_close_val = self.gap;
                                return self.u_close_val <= prec;
                            };
                            self.u_close_val = p1.square_distance(&p2);
                            mid_val = p1.square_distance(&pm);
                        } else {
                            self.u_close_val = precision::REAL_LAST;
                        }
                    }
                }
                SurfaceType::BSplineSurface => {
                    if let Surface::BSpline(bs) = self.surf.as_ref() {
                        let nbup = bs.nb_u_poles();
                        let mut distmin;
                        if bs.is_u_periodic() {
                            self.u_close_val = 0.0;
                            self.u_delt = 0.0;
                        } else if nbup < 3 {
                            self.u_close_val = precision::REAL_LAST;
                        } else if bs.is_u_rational()
                            || bs.u_multiplicity(1).unwrap_or(0) != bs.u_degree() + 1
                            || bs.u_multiplicity(bs.nb_u_knots()).unwrap_or(0) != bs.u_degree() + 1
                        {
                            let nbvk = bs.nb_v_knots();
                            let v = bs.v_knot(1).unwrap_or(vf);
                            let p1 = self.value(uf, v);
                            let p2 = self.value(ul, v);
                            self.u_close_val = p1.square_distance(&p2);
                            let pm = self.value((uf + ul) / 2.0, v);
                            mid_val = p1.square_distance(&pm);
                            distmin = self.u_close_val;
                            for i in 2..=nbvk {
                                let v = 0.5 * (bs.v_knot(i - 1).unwrap_or(0.0) + bs.v_knot(i).unwrap_or(0.0));
                                let p1 = bs.value(uf, v).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let p2 = bs.value(ul, v).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let d = p1.square_distance(&p2);
                                if d > self.u_close_val {
                                    self.u_close_val = d;
                                    let pm = bs.value((uf + ul) / 2.0, v).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                    mid_val = p1.square_distance(&pm);
                                } else {
                                    distmin = distmin.min(d);
                                }
                            }
                            let ures = self.ad_sur.u_resolution(distmin.sqrt());
                            self.u_delt = self.u_delt.min(0.5 * ures);
                        } else {
                            let nbvp = bs.nb_v_poles();
                            let p11 = bs.pole(1, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            let pn1 = bs.pole(nbup, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            let pm1 = bs.pole(nbup / 2 + 1, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            self.u_close_val = p11.square_distance(&pn1);
                            mid_val = p11.square_distance(&pm1);
                            distmin = self.u_close_val;
                            for i in 2..=nbvp {
                                let p1 = bs.pole(1, i).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let pn = bs.pole(nbup, i).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let d = p1.square_distance(&pn);
                                if d > self.u_close_val {
                                    self.u_close_val = d;
                                    let pm = bs.pole(nbup / 2 + 1, i).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                    mid_val = p1.square_distance(&pm);
                                } else {
                                    distmin = distmin.min(d);
                                }
                            }
                            let ures = self.ad_sur.u_resolution(distmin.sqrt());
                            self.u_delt = self.u_delt.min(0.5 * ures);
                        }
                    }
                }
                SurfaceType::BezierSurface => {
                    if let Surface::Bezier(bz) = self.surf.as_ref() {
                        let nbup = bz.nb_u_poles();
                        if nbup < 3 {
                            self.u_close_val = precision::REAL_LAST;
                        } else {
                            let nbvp = bz.nb_v_poles();
                            let p11 = bz.pole(1, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            let pn1 = bz.pole(nbup, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            let pm1 = bz.pole(nbup / 2 + 1, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            self.u_close_val = p11.square_distance(&pn1);
                            mid_val = p11.square_distance(&pm1);
                            let mut distmin = self.u_close_val;
                            for i in 1..=nbvp {
                                let p1 = bz.pole(1, i).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let pn = bz.pole(nbup, i).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let d = p1.square_distance(&pn);
                                if d > self.u_close_val {
                                    self.u_close_val = d;
                                    let pm = bz.pole(nbup / 2 + 1, i).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                    mid_val = p1.square_distance(&pm);
                                } else {
                                    distmin = distmin.min(d);
                                }
                            }
                            let ures = self.ad_sur.u_resolution(distmin.sqrt());
                            self.u_delt = self.u_delt.min(0.5 * ures);
                        }
                    }
                }
                _ => {
                    let nbpoints = 101;
                    let p1 = self.value(uf, vf);
                    let p2 = self.value(ul, vf);
                    let pm = self.value((uf + ul) / 2.0, vf);
                    self.u_close_val = p1.square_distance(&p2);
                    mid_val = p1.square_distance(&pm);
                    let mut distmin = self.u_close_val;
                    for i in 1..nbpoints {
                        let vparam = vf + (vl - vf) * i as f64 / (nbpoints - 1) as f64;
                        let p1 = self.value(uf, vparam);
                        let p2 = self.value(ul, vparam);
                        let d = p1.square_distance(&p2);
                        if d > self.u_close_val {
                            self.u_close_val = d;
                            let pm = self.value((uf + ul) / 2.0, vparam);
                            mid_val = p1.square_distance(&pm);
                        } else {
                            distmin = distmin.min(d);
                        }
                    }
                    let ures = self.ad_sur.u_resolution(distmin.sqrt());
                    self.u_delt = self.u_delt.min(0.5 * ures);
                }
            }
            self.gap = self.u_close_val.sqrt();
            self.u_close_val = self.gap;
        }
        if mid_val > 0.0 && self.u_close_val > mid_val.sqrt() {
            self.u_close_val = precision::REAL_LAST;
            return false;
        }
        self.u_close_val <= prec
    }

    pub fn is_v_closed(&mut self, preci: f64) -> bool {
        let prec = preci.max(precision::confusion());
        let mut mid_val = -1.0;
        if self.v_close_val < 0.0 {
            let (mut uf, mut ul, mut vf, mut vl) = self.bounds();
            restrict_bounds(&mut uf, &mut ul, &mut vf, &mut vl);
            self.v_delt = (vl - vf).abs() / 20.0;
            if self.surf.is_v_closed() {
                self.v_close_val = 0.0;
                self.v_delt = 0.0;
                self.gap = 0.0;
                return true;
            }
            let surf_type = if matches!(self.surf.as_ref(), Surface::RectangularTrimmed(_)) {
                SurfaceType::OtherSurface
            } else {
                self.ad_sur.get_type()
            };
            match surf_type {
                SurfaceType::Plane
                | SurfaceType::Cone
                | SurfaceType::Cylinder
                | SurfaceType::Sphere
                | SurfaceType::SurfaceOfExtrusion => {
                    self.v_close_val = precision::REAL_LAST;
                }
                SurfaceType::SurfaceOfRevolution => {
                    if let Surface::Revolution(rev) = self.surf.as_ref() {
                        let f = rev.basis_curve().first_parameter();
                        let l = rev.basis_curve().last_parameter();
                        let p1 = rev.basis_curve().value(f).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                        let p2 = rev.basis_curve().value(l).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                        self.v_close_val = p1.square_distance(&p2);
                    }
                }
                SurfaceType::BSplineSurface => {
                    if let Surface::BSpline(bs) = self.surf.as_ref() {
                        let nbvp = bs.nb_v_poles();
                        let mut distmin;
                        if bs.is_v_periodic() {
                            self.v_close_val = 0.0;
                            self.v_delt = 0.0;
                        } else if nbvp < 3 {
                            self.v_close_val = precision::REAL_LAST;
                        } else if bs.is_v_rational()
                            || bs.v_multiplicity(1).unwrap_or(0) != bs.v_degree() + 1
                            || bs.v_multiplicity(bs.nb_v_knots()).unwrap_or(0) != bs.v_degree() + 1
                        {
                            let nbuk = bs.nb_u_knots();
                            let u = bs.u_knot(1).unwrap_or(uf);
                            let p1 = self.value(u, vf);
                            let p2 = self.value(u, vl);
                            self.v_close_val = p1.square_distance(&p2);
                            let pm = self.value(u, (vf + vl) / 2.0);
                            mid_val = p1.square_distance(&pm);
                            distmin = self.v_close_val;
                            for i in 2..=nbuk {
                                let u = 0.5 * (bs.u_knot(i - 1).unwrap_or(0.0) + bs.u_knot(i).unwrap_or(0.0));
                                let p1 = self.value(u, vf);
                                let p2 = self.value(u, vl);
                                let d = p1.square_distance(&p2);
                                if d > self.v_close_val {
                                    self.v_close_val = d;
                                    let pm = self.value(u, (vf + vl) / 2.0);
                                    mid_val = p1.square_distance(&pm);
                                } else {
                                    distmin = distmin.min(d);
                                }
                            }
                            let vres = self.ad_sur.v_resolution(distmin.sqrt());
                            self.v_delt = self.v_delt.min(0.5 * vres);
                        } else {
                            let nbup = bs.nb_u_poles();
                            let p11 = bs.pole(1, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            let p1n = bs.pole(1, nbvp).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            let p1m = bs.pole(1, nbvp / 2 + 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            self.v_close_val = p11.square_distance(&p1n);
                            mid_val = p11.square_distance(&p1m);
                            distmin = self.v_close_val;
                            for i in 2..=nbup {
                                let p1 = bs.pole(i, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let pn = bs.pole(i, nbvp).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let d = p1.square_distance(&pn);
                                if d > self.v_close_val {
                                    self.v_close_val = d;
                                    let pm = bs.pole(i, nbvp / 2 + 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                    mid_val = p1.square_distance(&pm);
                                } else {
                                    distmin = distmin.min(d);
                                }
                            }
                            let vres = self.ad_sur.v_resolution(distmin.sqrt());
                            self.v_delt = self.v_delt.min(0.5 * vres);
                        }
                    }
                }
                SurfaceType::BezierSurface => {
                    if let Surface::Bezier(bz) = self.surf.as_ref() {
                        let nbvp = bz.nb_v_poles();
                        if nbvp < 3 {
                            self.v_close_val = precision::REAL_LAST;
                        } else {
                            let nbup = bz.nb_u_poles();
                            let p11 = bz.pole(1, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            let p1n = bz.pole(1, nbvp).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            let p1m = bz.pole(1, nbvp / 2 + 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                            self.v_close_val = p11.square_distance(&p1n);
                            mid_val = p11.square_distance(&p1m);
                            let mut distmin = self.v_close_val;
                            for i in 2..=nbup {
                                let p1 = bz.pole(i, 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let pn = bz.pole(i, nbvp).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                let d = p1.square_distance(&pn);
                                if d > self.v_close_val {
                                    self.v_close_val = d;
                                    let pm = bz.pole(i, nbvp / 2 + 1).unwrap_or(Pnt::new(0.0, 0.0, 0.0));
                                    mid_val = p1.square_distance(&pm);
                                } else {
                                    distmin = distmin.min(d);
                                }
                            }
                            let vres = self.ad_sur.v_resolution(distmin.sqrt());
                            self.v_delt = self.v_delt.min(0.5 * vres);
                        }
                    }
                }
                _ => {
                    let nbpoints = 101;
                    let p1 = self.value(uf, vf);
                    let p2 = self.value(uf, vl);
                    let pm = self.value(uf, (vf + vl) / 2.0);
                    self.v_close_val = p1.square_distance(&p2);
                    mid_val = p1.square_distance(&pm);
                    let mut distmin = self.v_close_val;
                    for i in 1..nbpoints {
                        let uparam = uf + (ul - uf) * i as f64 / (nbpoints - 1) as f64;
                        let p1 = self.value(uparam, vf);
                        let p2 = self.value(uparam, vl);
                        let d = p1.square_distance(&p2);
                        if d > self.v_close_val {
                            self.v_close_val = d;
                            let pm = self.value(uparam, (vf + vl) / 2.0);
                            mid_val = p1.square_distance(&pm);
                        } else {
                            distmin = distmin.min(d);
                        }
                    }
                    let vres = self.ad_sur.v_resolution(distmin.sqrt());
                    self.v_delt = self.v_delt.min(0.5 * vres);
                }
            }
            self.gap = self.v_close_val.sqrt();
            self.v_close_val = self.gap;
        }
        if mid_val > 0.0 && self.v_close_val > mid_val.sqrt() {
            self.v_close_val = precision::REAL_LAST;
            return false;
        }
        self.v_close_val <= prec
    }

    pub fn surface_newton(&self, p2d_prev: Pnt2d, p3d: Pnt, preci: f64) -> Option<(i32, Pnt2d)> {
        let (uf, ul, vf, vl) = self.bounds();
        let du0 = self.ad_sur.u_resolution(preci);
        let dv0 = self.ad_sur.v_resolution(preci);
        let u_min = uf - du0;
        let u_max = ul + du0;
        let v_min = vf - dv0;
        let v_max = vl + dv0;

        let tol = precision::confusion();
        let tol2 = tol * tol;
        let mut u = p2d_prev.x();
        let mut v = p2d_prev.y();
        let rs_first = Vec3::from_xyz(p3d.xyz().sub(self.value(u, v).xyz()));

        for _ in 0..25 {
            let Ok(d2) = self.ad_sur.d2(u, v) else { break };
            let ru = d2.d1u;
            let rv = d2.d1v;
            let ruu = d2.d2u;
            let rvv = d2.d2v;
            let ruv = d2.d2uv;

            let ru2 = ru.dot(&ru);
            let rv2 = rv.dot(&rv);
            let n = ru.crossed(&rv);
            let nrm2 = n.square_magnitude();
            if nrm2 < 1e-10 || precision::is_positive_infinite(nrm2) {
                break;
            }

            let rs = Vec3::from_xyz(p3d.xyz().sub(self.value(u, v).xyz()));
            let r_suu = rs.dot(&ruu);
            let r_svv = rs.dot(&rvv);
            let r_suv = rs.dot(&ruv);
            let d = -nrm2 + rv2 * r_suu + ru2 * r_svv - 2.0 * r_suv * ru.dot(&rv) + r_suv * r_suv - r_suu * r_svv;
            if d.abs() < 1e-10 {
                break;
            }

            let fract = 1.0 / d;
            let du = rs.dot(&n.crossed(&rv).added(&ru.multiplied(r_svv)).subtracted(&rv.multiplied(r_suv))) * fract;
            let dv = rs.dot(&ru.crossed(&n).added(&rv.multiplied(r_suu)).subtracted(&ru.multiplied(r_suv))) * fract;
            u += du;
            v += dv;
            if u < u_min || u > u_max || v < v_min || v > v_max {
                break;
            }

            let a_res = 1e-12_f64.max((u + v) * 10e-16);
            if du.abs() + dv.abs() > a_res {
                continue;
            }

            let rs2 = rs.square_magnitude();
            if rs2 > rs_first.square_magnitude() {
                break;
            }
            let rsn = rs.dot(&n);
            if rs2 - rsn * rsn / nrm2 > tol2 {
                break;
            }
            let code = if nrm2 < 0.01 * ru2 * rv2 { 2 } else { 1 };
            return Some((code, Pnt2d::new(u, v)));
        }
        None
    }

    pub fn next_value_of_uv(&mut self, p2d_prev: Pnt2d, p3d: Pnt, preci: f64, maxpreci: f64) -> Pnt2d {
        let surf_type = self.ad_sur.get_type();
        if matches!(
            surf_type,
            SurfaceType::BezierSurface
                | SurfaceType::BSplineSurface
                | SurfaceType::SurfaceOfExtrusion
                | SurfaceType::SurfaceOfRevolution
                | SurfaceType::OffsetSurface
        ) {
            if surf_type == SurfaceType::BSplineSurface {
                if let Surface::BSpline(bs) = self.surf.as_ref() {
                    if self.ad_sur.u_continuity().unwrap_or(occt_geom::Shape::CN) == occt_geom::Shape::C0 {
                        for idx in bs.first_u_knot_index()..=bs.last_u_knot_index() {
                            if (bs.u_knot(idx).unwrap_or(f64::NAN) - p2d_prev.x()).abs() < precision::confusion() {
                                return self.value_of_uv(p3d, preci);
                            }
                        }
                    }
                    if self.ad_sur.v_continuity().unwrap_or(occt_geom::Shape::CN) == occt_geom::Shape::C0 {
                        for idx in bs.first_v_knot_index()..=bs.last_v_knot_index() {
                            if (bs.v_knot(idx).unwrap_or(f64::NAN) - p2d_prev.y()).abs() < precision::confusion() {
                                return self.value_of_uv(p3d, preci);
                            }
                        }
                    }
                }
            }

            if let Some((res, sol)) = self.surface_newton(p2d_prev, p3d, preci) {
                let gap = p3d.distance(&self.value(sol.x(), sol.y()));
                if res == 2 || (maxpreci > 0.0 && gap - maxpreci > precision::confusion()) {
                    let mut u = sol.x();
                    let mut v = sol.y();
                    self.gap = self.uv_from_iso(p3d, preci, &mut u, &mut v);
                    if gap >= self.gap {
                        return Pnt2d::new(u, v);
                    }
                }
                self.gap = gap;
                return sol;
            }
        }
        self.value_of_uv(p3d, preci)
    }

    pub fn value_of_uv(&mut self, p3d: Pnt, preci: f64) -> Pnt2d {
        let (mut uf, mut ul, mut vf, mut vl) = self.bounds();
        let mut s = 0.0;
        let mut t = 0.0;
        self.gap = -1.0;
        let mut computed = true;

        let pi2 = 2.0 * std::f64::consts::PI;
        match self.ad_sur.get_type() {
            SurfaceType::Plane => {
                if let Ok(pln) = self.ad_sur.plane() {
                    (s, t) = elslib::plane_parameters(pln.position(), &p3d);
                }
            }
            SurfaceType::Cylinder => {
                if let Ok(cyl) = self.ad_sur.cylinder() {
                    (s, t) = elslib::cylinder_parameters(cyl.position(), cyl.radius(), &p3d);
                    s += adjust_by_period(s, 0.5 * (uf + ul), pi2);
                }
            }
            SurfaceType::Cone => {
                if let Ok(cone) = self.ad_sur.cone() {
                    (s, t) = elslib::cone_parameters(cone.position(), cone.ref_radius(), cone.semi_angle(), &p3d);
                    s += adjust_by_period(s, 0.5 * (uf + ul), pi2);
                }
            }
            SurfaceType::Sphere => {
                if let Ok(sph) = self.ad_sur.sphere() {
                    (s, t) = elslib::sphere_parameters(sph.position(), sph.radius(), &p3d);
                    s += adjust_by_period(s, 0.5 * (uf + ul), pi2);
                }
            }
            SurfaceType::Torus => {
                if let Ok(tor) = self.ad_sur.torus() {
                    (s, t) = elslib::torus_parameters(tor.position(), tor.major_radius(), tor.minor_radius(), &p3d);
                    s += adjust_by_period(s, 0.5 * (uf + ul), pi2);
                    t += adjust_by_period(t, 0.5 * (vf + vl), pi2);
                }
            }
            SurfaceType::BezierSurface
            | SurfaceType::BSplineSurface
            | SurfaceType::SurfaceOfExtrusion
            | SurfaceType::SurfaceOfRevolution
            | SurfaceType::OffsetSurface => {
                s = (uf + ul) / 2.0;
                t = (vf + vl) / 2.0;
                if self.ad_sur.get_type() == SurfaceType::SurfaceOfExtrusion
                    && precision::is_infinite(uf)
                    && precision::is_infinite(ul)
                {
                    if let Some((_, sol)) = self.surface_newton(Pnt2d::new(s, t), p3d, preci) {
                        return sol;
                    }
                    uf = -500.0;
                    ul = 500.0;
                }
                restrict_bounds(&mut uf, &mut ul, &mut vf, &mut vl);
                if !self.ext_ok {
                    if self.u_close_val < 0.0 {
                        self.is_u_closed(precision::confusion());
                    }
                    if self.v_close_val < 0.0 {
                        self.is_v_closed(precision::confusion());
                    }
                    let mut du = 0.0;
                    let mut dv = 0.0;
                    if !matches!(self.surf.as_ref(), Surface::Offset(_)) {
                        du = self.u_delt.min(self.ad_sur.u_resolution(preci));
                        dv = self.v_delt.min(self.ad_sur.v_resolution(preci));
                    }
                    let tol = precision::p_confusion();
                    let sa = SurfaceAdaptor::Geom(self.ad_sur.clone());
                    let mut ext = ExtPS::empty(&sa);
                    ext.set_flag(ExtFlag::Min);
                    let _ = ext.initialize(&sa, uf - du, ul + du, vf - dv, vl + dv, tol, tol);
                    self.ext_ps = Some(ext);
                    self.ext_ok = true;
                }

                let mut n_psurf = 0;
                if let Some(ext) = self.ext_ps.as_mut() {
                    if ext.perform(&p3d).is_ok() && ext.is_done() {
                        n_psurf = ext.nb_ext().unwrap_or(0);
                    }
                }

                if n_psurf > 0 {
                    let ext = self.ext_ps.as_ref().unwrap();
                    let mut dist2_min = ext.square_distance(1).unwrap_or(precision::REAL_LAST);
                    let mut ind_min = 1;
                    for sol in 2..=n_psurf {
                        let d2 = ext.square_distance(sol).unwrap_or(precision::REAL_LAST);
                        if dist2_min > d2 {
                            dist2_min = d2;
                            ind_min = sol;
                        }
                    }
                    if let Ok(pt) = ext.point(ind_min) {
                        (s, t) = pt.parameter();
                    }
                    let check_pnt = self.value(s, t);
                    dist2_min = p3d.square_distance(&check_pnt);
                    let mut dis_surf = dist2_min.sqrt();

                    let mut uu = s;
                    let mut vv = t;
                    let mut dist_min_on_iso = precision::REAL_LAST;
                    let mut poss_local = false;
                    if dis_surf > preci {
                        if let Some((_, pp)) = self.surface_newton(Pnt2d::new(uu, vv), p3d, preci) {
                            let dist = p3d.distance(&self.value(pp.x(), pp.y()));
                            if dist < dis_surf {
                                dis_surf = dist;
                                s = pp.x();
                                uu = s;
                                t = pp.y();
                                vv = t;
                            }
                        }
                        if dis_surf < 10.0 * preci && self.surf.continuity() != occt_geom::Shape::C0 {
                            let tol = precision::confusion();
                            if let Ok(d1) = self.ad_sur.d1(uu, vv) {
                                let b = d1.d1u.crossed(&d1.d1v);
                                let a = Vec3::from_xyz(p3d.xyz().sub(d1.p.xyz()));
                                let ab = a.dot(&b);
                                let nrm2 = b.square_magnitude();
                                if nrm2 > 1e-10 {
                                    let dist = a.square_magnitude() - (ab * ab) / nrm2;
                                    poss_local = dist < tol * tol;
                                }
                            }
                        }
                        if !poss_local {
                            dist_min_on_iso = self.uv_from_iso(p3d, preci, &mut uu, &mut vv);
                        }
                    }
                    if dis_surf > dist_min_on_iso {
                        s = uu;
                        t = vv;
                        self.gap = dist_min_on_iso;
                    } else {
                        self.gap = dis_surf;
                    }
                } else {
                    let mut uu = s;
                    let mut vv = t;
                    self.gap = self.uv_from_iso(p3d, preci, &mut uu, &mut vv);
                    s = uu;
                    t = vv;
                }
            }
            _ => {
                computed = false;
            }
        }

        if computed {
            if self.gap <= 0.0 {
                self.gap = p3d.distance(&self.value(s, t));
            }
        } else {
            self.gap = -1.0;
            s = 0.0;
            t = 0.0;
        }
        Pnt2d::new(s, t)
    }

    pub fn uv_from_iso(&mut self, p3d: Pnt, preci: f64, u: &mut f64, v: &mut f64) -> f64 {
        let mut uu = *u;
        let mut vv = *v;
        let depart = self.value(*u, *v);
        let mut the_min = depart.distance(&p3d);
        if the_min < preci / 10.0 {
            return the_min;
        }
        self.compute_boxes();
        if self.iso_uf.is_none() || self.iso_ul.is_none() || self.iso_vf.is_none() || self.iso_vl.is_none() {
            return the_min;
        }

        let mut p_box = BndBox::new();
        p_box.set(&p3d);
        let sac = ShapeAnalysisCurve::new();

        let mut uv = true;
        for num in 0..6 {
            uv = num < 3;
            let (par, iso_opt, box_opt) = match num {
                0 => (self.uf, self.iso_uf.clone(), Some(&self.bnd_uf)),
                1 => (self.ul, self.iso_ul.clone(), Some(&self.bnd_ul)),
                2 => (*u, self.u_iso(*u), None),
                3 => (self.vf, self.iso_vf.clone(), Some(&self.bnd_vf)),
                4 => (self.vl, self.iso_vl.clone(), Some(&self.bnd_vl)),
                _ => (*v, self.v_iso(*v), None),
            };
            if let Some(iso) = iso_opt {
                if !precision::is_infinite(par) {
                    if let Some(b) = box_opt {
                        if b.distance(&p_box) > the_min {
                            continue;
                        }
                    }
                    let mut cf = iso.first_parameter();
                    let mut cl = iso.last_parameter();
                    restrict_bound(&mut cf, &mut cl);
                    let (dist, _, other) = sac.project_range(&iso, &p3d, preci, cf, cl, false);
                    if dist < the_min {
                        the_min = dist;
                        uu = if uv { par } else { other };
                        vv = if uv { other } else { par };
                    }
                }
            }
        }

        let mut prev_u = *u;
        let mut prev_v = *v;
        let max_iters = 5;
        let mut iters = 0;
        while (prev_u != uu || prev_v != vv) && iters < max_iters && the_min > preci {
            prev_u = uu;
            prev_v = vv;
            for _step in 0..2 {
                let iso_opt = if uv { self.u_iso(uu) } else { self.v_iso(vv) };
                if let Some(iso) = iso_opt {
                    let mut cf = iso.first_parameter();
                    let mut cl = iso.last_parameter();
                    restrict_bound(&mut cf, &mut cl);
                    let (dist, _, other) = sac.project_range(&iso, &p3d, preci, cf, cl, false);
                    if dist < the_min {
                        the_min = dist;
                        if uv {
                            vv = other;
                        } else {
                            uu = other;
                        }
                    }
                }
                uv = !uv;
            }
            iters += 1;
        }

        *u = uu;
        *v = vv;
        the_min
    }

    pub fn compute_boxes(&mut self) {
        if self.iso_boxes {
            return;
        }
        self.iso_boxes = true;
        self.compute_bound_isos();
        if let Some(iso) = &self.iso_uf {
            if let Ok(gac) = GeomAdaptorCurve::new(iso) {
                let _ = geom_bnd_lib::add_curve(&gac, precision::confusion(), &mut self.bnd_uf);
            }
        }
        if let Some(iso) = &self.iso_ul {
            if let Ok(gac) = GeomAdaptorCurve::new(iso) {
                let _ = geom_bnd_lib::add_curve(&gac, precision::confusion(), &mut self.bnd_ul);
            }
        }
        if let Some(iso) = &self.iso_vf {
            if let Ok(gac) = GeomAdaptorCurve::new(iso) {
                let _ = geom_bnd_lib::add_curve(&gac, precision::confusion(), &mut self.bnd_vf);
            }
        }
        if let Some(iso) = &self.iso_vl {
            if let Ok(gac) = GeomAdaptorCurve::new(iso) {
                let _ = geom_bnd_lib::add_curve(&gac, precision::confusion(), &mut self.bnd_vl);
            }
        }
    }

    pub fn box_uf(&mut self) -> &BndBox {
        self.compute_boxes();
        &self.bnd_uf
    }

    pub fn box_ul(&mut self) -> &BndBox {
        self.compute_boxes();
        &self.bnd_ul
    }

    pub fn box_vf(&mut self) -> &BndBox {
        self.compute_boxes();
        &self.bnd_vf
    }

    pub fn box_vl(&mut self) -> &BndBox {
        self.compute_boxes();
        &self.bnd_vl
    }
}
