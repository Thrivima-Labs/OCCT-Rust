//! ApproxInt_MultiLine.gxx as GeomInt_TheMultiLineOfWLApprox (TheLine = IntPatch_WLine, TheSvSurfaces =
//! ApproxInt_SvSurfaces): the points of a walking line between two indices, seen by the approximation as one 3D
//! point and up to two 2D points per multipoint, with tangents from the surfaces object when there is one; and
//! the two refinements the approximation asks for (MakeMLBetween, MakeMLOneMorePoint).
//!
//! The MultiLineTool trait cannot fail, so an error raised while the surfaces object computes a point is kept in
//! a slot shared by every line derived from the first one (`take_error`) and the computation counts as failed.

use crate::error::Error;
use crate::sv_surfaces::{SvOut, SvRef};
use occt_approx::line_tool::{ApproxStatus, MultiLineTool};
use occt_gp::precision;
use occt_gp::Pnt2d;
use occt_intss::intsurf::PntOn2S;
use std::cell::Cell;
use std::rc::Rc;

/// GeomInt_TheMultiLineOfWLApprox
#[derive(Clone)]
pub struct MultiLine<'a> {
    pts: Rc<Vec<PntOn2S>>,
    sv: Option<SvRef<'a>>,
    err: Rc<Cell<Option<Error>>>,
    indicemin: i32,
    indicemax: i32,
    nbp3d: i32,
    nbp2d: i32,
    approx_u1v1: bool,
    approx_u2v2: bool,
    p2donfirst: bool,
    /// Xo, Yo, Zo, U1o, V1o, U2o, V2o
    o: [f64; 7],
}

impl<'a> MultiLine<'a> {
    /// ApproxInt_MultiLine(line, svsurf, NbP3d, NbP2d, ApproxU1V1, ApproxU2V2, xo, yo, zo, u1o, v1o, u2o, v2o,
    /// P2DOnFirst, IndMin, IndMax). `pts` are the line's points (index 1 is `pts[0]`).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        pts: Rc<Vec<PntOn2S>>,
        sv: Option<SvRef<'a>>,
        nbp3d: i32,
        nbp2d: i32,
        approx_u1v1: bool,
        approx_u2v2: bool,
        o: [f64; 7],
        p2donfirst: bool,
        ind_min: i32,
        ind_max: i32,
    ) -> Self {
        MultiLine {
            pts,
            sv,
            err: Rc::new(Cell::new(None)),
            indicemin: ind_min.min(ind_max),
            indicemax: ind_min.max(ind_max),
            nbp3d,
            nbp2d,
            approx_u1v1,
            approx_u2v2,
            p2donfirst,
            o,
        }
    }

    fn derived(&self, pts: Rc<Vec<PntOn2S>>, sv: Option<SvRef<'a>>, ind_min: i32, ind_max: i32) -> Self {
        let mut l = MultiLine::new(pts, sv, self.nbp3d, self.nbp2d, self.approx_u1v1, self.approx_u2v2, self.o, self.p2donfirst, ind_min, ind_max);
        l.err = self.err.clone();
        l
    }

    /// The first error a surfaces computation raised on this line or the lines derived from it.
    pub fn take_error(&self) -> Option<Error> {
        self.err.take()
    }

    fn keep(&self, e: Error) {
        let cur = self.err.take();
        self.err.set(Some(cur.unwrap_or(e)));
    }

    #[inline]
    fn point(&self, i: i32) -> &PntOn2S {
        &self.pts[(i - 1) as usize]
    }

    pub fn points(&self) -> &Rc<Vec<PntOn2S>> {
        &self.pts
    }

    pub fn has_sv(&self) -> bool {
        self.sv.is_some()
    }

    fn value3d(&self, i: i32, p3: &mut [[f64; 3]]) {
        let p = self.point(i).value();
        p3[0] = [p.x() + self.o[0], p.y() + self.o[1], p.z() + self.o[2]];
    }

    fn value2d(&self, i: i32, p2: &mut [[f64; 2]]) {
        let (u1, v1, u2, v2) = self.point(i).parameters();
        if self.nbp2d == 1 {
            if self.p2donfirst {
                p2[0] = [u1 + self.o[3], v1 + self.o[4]];
            } else {
                p2[0] = [u2 + self.o[5], v2 + self.o[6]];
            }
        } else {
            p2[0] = [u1 + self.o[3], v1 + self.o[4]];
            if p2.len() >= 2 {
                p2[1] = [u2 + self.o[5], v2 + self.o[6]];
            }
        }
    }

    fn tangency3d(&self, i: i32, v3: &mut [[f64; 3]]) -> bool {
        let Some(sv) = &self.sv else { return false };
        let (u1, v1, u2, v2) = self.point(i).parameters();
        let r = sv.borrow_mut().tangency(u1, v1, u2, v2);
        let ret = match r {
            Ok((t, tg)) => {
                v3[0] = [tg.x(), tg.y(), tg.z()];
                t
            }
            Err(e) => {
                self.keep(e);
                false
            }
        };
        if !ret {
            v3[0] = [0.0; 3];
        }
        ret
    }

    fn tangency2d(&self, i: i32, v2s: &mut [[f64; 2]]) -> bool {
        let Some(sv) = &self.sv else { return false };
        let (u1, v1, u2, v2) = self.point(i).parameters();
        let mut s = sv.borrow_mut();
        let mut ret;
        let mut on = |first: bool, slot: &mut [f64; 2]| -> bool {
            let r = if first { s.tangency_on_surf1(u1, v1, u2, v2) } else { s.tangency_on_surf2(u1, v1, u2, v2) };
            match r {
                Ok((t, v)) => {
                    *slot = [v.x(), v.y()];
                    t
                }
                Err(e) => {
                    self.keep(e);
                    false
                }
            }
        };
        if self.nbp2d == 1 {
            ret = on(self.p2donfirst, &mut v2s[0]);
        } else {
            ret = on(true, &mut v2s[0]);
            if ret && v2s.len() >= 2 {
                ret = ret && on(false, &mut v2s[1]);
            }
        }
        if !ret {
            v2s[0] = [0.0; 2];
            if v2s.len() >= 2 {
                v2s[1] = [0.0; 2];
            }
        }
        ret
    }

    fn sv_compute(&self, uv: &mut [f64; 4], out: &mut SvOut) -> bool {
        let sv = self.sv.as_ref().unwrap();
        match sv.borrow_mut().compute(uv, out) {
            Ok(t) => t,
            Err(e) => {
                self.keep(e);
                false
            }
        }
    }

    fn empty_line(&self) -> Self {
        self.derived(Rc::new(Vec::new()), None, 1, 1)
    }
}

impl MultiLineTool for MultiLine<'_> {
    fn first_point(&self) -> i32 {
        self.indicemin
    }
    fn last_point(&self) -> i32 {
        self.indicemax
    }
    fn nb_p3d(&self) -> i32 {
        self.nbp3d
    }
    fn nb_p2d(&self) -> i32 {
        self.nbp2d
    }

    fn value(&self, i: i32, p3: &mut [[f64; 3]], p2: &mut [[f64; 2]]) {
        if !p3.is_empty() {
            self.value3d(i, p3);
        }
        if !p2.is_empty() {
            self.value2d(i, p2);
        }
    }

    /// The three overloads: (3D) && (2D) when both exist, as OCCT's short-circuit.
    fn tangency(&self, i: i32, v3: &mut [[f64; 3]], v2: &mut [[f64; 2]]) -> bool {
        match (v3.is_empty(), v2.is_empty()) {
            (false, false) => self.tangency3d(i, v3) && self.tangency2d(i, v2),
            (false, true) => self.tangency3d(i, v3),
            (true, false) => self.tangency2d(i, v2),
            (true, true) => false,
        }
    }

    fn curvature(&self, _i: i32, _v3: &mut [[f64; 3]], _v2: &mut [[f64; 2]]) -> bool {
        false
    }

    fn what_status(&self, _i1: i32, _i2: i32) -> ApproxStatus {
        if self.sv.is_some() {
            ApproxStatus::PointsAdded
        } else {
            ApproxStatus::NoPointsAdded
        }
    }

    fn make_ml_between(&self, low: i32, high: i32, nb_pnts_to_insert: i32) -> Self {
        let Some(sv) = &self.sv else { return self.empty_line() };
        let save_use_solver = sv.borrow().get_use_solver();
        if !save_use_solver {
            sv.borrow_mut().set_use_solver(true);
        }
        let mut nb_to_insert = nb_pnts_to_insert;
        if nb_to_insert < high - low {
            nb_to_insert = high - low;
        }
        let mut nb_pnts = nb_to_insert + high - low + 1;
        let mut nb_pnts_min = high - low;
        nb_pnts_min += nb_pnts_min;
        if nb_pnts < nb_pnts_min {
            nb_pnts = nb_pnts_min;
        }
        let n = (high - low + 1) as usize;
        let (mut au1, mut av1, mut au2, mut av2, mut ac) = (vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n], vec![0.0; n]);
        let k = |i: i32| (i - low) as usize;
        let (u1, v1, u2, v2) = self.point(low).parameters();
        au1[0] = u1;
        av1[0] = v1;
        au2[0] = u2;
        av2[0] = v2;
        ac[0] = 0.0;
        for i in low + 1..=high {
            let (u1, v1, u2, v2) = self.point(i).parameters();
            au1[k(i)] = u1;
            av1[k(i)] = v1;
            au2[k(i)] = u2;
            av2[k(i)] = v2;
            ac[k(i)] = ac[k(i - 1)] + self.point(i - 1).value().distance(self.point(i).value());
        }
        let mut result: Vec<PntOn2S> = Vec::new();
        let ds = ac[k(high)] / (nb_pnts - 1) as f64;
        let mut indice = low;
        let mut has_been_inserted = false;
        let dsmin = ds * 0.3;
        let smax = ac[k(high)];
        let mut s = ds;
        let max_steps = (nb_pnts.max(0) as usize + (high - low).max(0) as usize)
            .saturating_mul(8)
            .saturating_add(1024);
        let mut steps = 0usize;
        while s < smax && indice < high {
            steps += 1;
            if steps > max_steps || !(ds > 0.0 && s.is_finite()) {
                break;
            }
            while ac[k(indice + 1)] <= s {
                if !has_been_inserted {
                    result.push(*self.point(indice));
                }
                has_been_inserted = false;
                indice += 1;
                if indice == high {
                    break;
                }
            }
            if indice == high {
                break;
            }
            if !has_been_inserted && ac[k(indice)] <= s {
                result.push(*self.point(indice));
                has_been_inserted = true;
            }
            let a = s - ac[k(indice)];
            let b = ac[k(indice + 1)] - s;
            let nab = 1.0 / (a + b);
            if a > dsmin && b > dsmin {
                let mut uv = [
                    (au1[k(indice)] * b + au1[k(indice + 1)] * a) * nab,
                    (av1[k(indice)] * b + av1[k(indice + 1)] * a) * nab,
                    (au2[k(indice)] * b + au2[k(indice + 1)] * a) * nab,
                    (av2[k(indice)] * b + av2[k(indice + 1)] * a) * nab,
                ];
                let mut out = SvOut::default();
                if self.sv_compute(&mut uv, &mut out) {
                    let mut sp = PntOn2S::new();
                    sp.set_value(&out.p, uv[0], uv[1], uv[2], uv[3]);
                    result.push(sp);
                }
            } else if b < 0.0 {
                let mut brk = false;
                while ac[k(indice + 1)] <= s {
                    if !has_been_inserted {
                        result.push(*self.point(indice));
                    }
                    has_been_inserted = false;
                    indice += 1;
                    if indice == high {
                        break;
                    }
                }
                if indice == high {
                    brk = true;
                }
                if brk {
                    break;
                }
                if !has_been_inserted && ac[k(indice)] <= s {
                    result.push(*self.point(indice));
                    has_been_inserted = true;
                }
            } else {
                s += dsmin - ds;
            }
            s += ds;
        }
        result.push(*self.point(high));

        // The check of the new points' regularity in both parameter spaces.
        let par = |p: &PntOn2S| p.parameters();
        let (u1, v1, u2, v2) = par(&result[0]);
        let mut p1a = Pnt2d::new(u1, v1);
        let mut p2a = Pnt2d::new(u2, v2);
        let (u1, v1, u2, v2) = par(&result[1]);
        let mut p1b = Pnt2d::new(u1, v1);
        let mut p2b = Pnt2d::new(u2, v2);
        let mut code = 0;
        let nb = result.len() as i32;
        let mut i = 3;
        while code == 0 && i <= nb {
            let (u1, v1, u2, v2) = par(&result[(i - 1) as usize]);
            let p1c = Pnt2d::new(u1, v1);
            let mut du = p1b.x() - p1a.x();
            let mut dv = p1b.y() - p1a.y();
            let mut duv2 = 0.25 * (du * du + dv * dv);
            let uu = p1b.x() + du;
            let vv = p1b.y() + dv;
            du = p1c.x() - uu;
            dv = p1c.y() - vv;
            let mut d = du * du + dv * dv;
            if d > duv2 {
                code = 1;
                break;
            }
            let p2c = Pnt2d::new(u2, v2);
            du = p2b.x() - p2a.x();
            dv = p2b.y() - p2a.y();
            duv2 = 0.25 * (du * du + dv * dv);
            let uu = p2b.x() + du;
            let vv = p2b.y() + dv;
            du = p2c.x() - uu;
            dv = p2c.y() - vv;
            d = du * du + dv * dv;
            if d > duv2 {
                code = 2;
                break;
            }
            p1a = p1b;
            p2a = p2b;
            p1b = p1c;
            p2b = p2c;
            i += 1;
        }
        sv.borrow_mut().set_use_solver(save_use_solver);
        if nb > nb_to_insert + high - low && code == 0 {
            let keep_sv = if high - low > 10 { Some(sv.clone()) } else { None };
            self.derived(Rc::new(result), keep_sv, 1, nb)
        } else {
            self.empty_line()
        }
    }

    fn make_ml_one_more_point(&self, low: i32, high: i32, indbad: i32, other: &mut Self) -> bool {
        let Some(sv) = &self.sv else { return false };
        let save_use_solver = sv.borrow().get_use_solver();
        if !save_use_solver {
            sv.borrow_mut().set_use_solver(true);
        }
        let sq_tol3d = precision::square_confusion();
        let tol = 1.0e-8;
        let mut result: Vec<PntOn2S> = (low..=high).map(|i| *self.point(i)).collect();
        let prev_pnt = *self.point(indbad - 1).value();
        let cur_pnt = *self.point(indbad).value();
        let (uprev1, vprev1, uprev2, vprev2) = self.point(indbad - 1).parameters();
        let (ucur1, vcur1, ucur2, vcur2) = self.point(indbad).parameters();
        let umid1 = (uprev1 + ucur1) / 2.;
        let vmid1 = (vprev1 + vcur1) / 2.;
        let umid2 = (uprev2 + ucur2) / 2.;
        let vmid2 = (vprev2 + vcur2) / 2.;
        let mut made = false;
        let mut invalid = self.approx_u1v1 && (ucur1 - umid1).abs() <= tol && (vcur1 - vmid1).abs() <= tol;
        if !invalid {
            invalid = self.approx_u2v2 && (ucur2 - umid2).abs() <= tol && (vcur2 - vmid2).abs() <= tol;
            if !invalid {
                let seek = sv.borrow_mut().seek_point(umid1, vmid1, umid2, vmid2);
                let mid = match seek {
                    Ok(m) => m,
                    Err(e) => {
                        self.keep(e);
                        None
                    }
                };
                if let Some(mid) = mid {
                    let new_pnt = mid.value();
                    let sq_prev = new_pnt.square_distance(&prev_pnt);
                    let sq_cur = new_pnt.square_distance(&cur_pnt);
                    invalid = sq_prev <= sq_tol3d || sq_cur <= sq_tol3d;
                    if !invalid {
                        let (unew1, vnew1, unew2, vnew2) = mid.parameters();
                        if self.approx_u1v1 {
                            let sq_cur_mid = (ucur1 - umid1) * (ucur1 - umid1) + (vcur1 - vmid1) * (vcur1 - vmid1);
                            let sq_mid_new = (umid1 - unew1) * (umid1 - unew1) + (vmid1 - vnew1) * (vmid1 - vnew1);
                            invalid = sq_mid_new > sq_cur_mid;
                        }
                        if !invalid {
                            if self.approx_u2v2 {
                                let sq_cur_mid = (ucur2 - umid2) * (ucur2 - umid2) + (vcur2 - vmid2) * (vcur2 - vmid2);
                                let sq_mid_new = (umid2 - unew2) * (umid2 - unew2) + (vmid2 - vnew2) * (vmid2 - vnew2);
                                invalid = sq_mid_new > sq_cur_mid;
                            }
                            if !invalid {
                                // InsertBefore(theIndbad - theLow + 1): 1-based position.
                                result.insert((indbad - low) as usize, mid);
                                made = true;
                            }
                        }
                    }
                }
            }
        }
        sv.borrow_mut().set_use_solver(save_use_solver);
        if !made {
            return false;
        }
        let nb = result.len() as i32;
        *other = self.derived(Rc::new(result), Some(sv.clone()), 1, nb);
        true
    }
}
