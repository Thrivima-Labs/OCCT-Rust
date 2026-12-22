//! BSplSLib (ported from BSplSLib.cxx): B-spline surface evaluation (D0..D3, DN, homogeneous D0/D1), the
//! polynomial caches (BuildCache, CacheD0..CacheD2) and knot/degree modification in one direction.
//!
//! Poles are a row-major grid: row `i` (1-based U index) holds the `nb_v` poles of increasing V, as OCCT's
//! `NCollection_Array2<gp_Pnt>(1..NbU, 1..NbV)`. Weights use the same layout.

use crate::bsplclib::{self as cl, LocalArray};
use crate::{epsilon, plib, Coords, Error, MAX_DEGREE};

/// The arguments OCCT passes to every BSplSLib evaluator, gathered once.
#[derive(Clone, Copy, Debug)]
pub struct Surface<'a, P> {
    /// Row-major `nb_u x nb_v` poles.
    pub poles: &'a [P],
    pub nb_v: usize,
    pub weights: Option<&'a [f64]>,
    /// Distinct knots with `*mults`, or flat knots when the mults are `None`.
    pub uknots: &'a [f64],
    pub vknots: &'a [f64],
    pub umults: Option<&'a [i32]>,
    pub vmults: Option<&'a [i32]>,
    pub udegree: i32,
    pub vdegree: i32,
    pub urational: bool,
    pub vrational: bool,
    pub uperiodic: bool,
    pub vperiodic: bool,
}

impl<P> Surface<'_, P> {
    #[inline(always)]
    fn nb_u(&self) -> usize {
        self.poles.len() / self.nb_v
    }
}

fn validate(udeg: i32, vdeg: i32) -> Result<(), Error> {
    if udeg > MAX_DEGREE as i32 || vdeg > MAX_DEGREE as i32 {
        Err(Error::OutOfRange("BSplSLib: bspline degree is greater than maximum supported"))
    } else {
        Ok(())
    }
}

/// BSplSLib_DataContainer, sized for the larger degree (`NP = 4 (d+1)^2`, `NK = 2 d`).
struct Dc<const NP: usize, const NK: usize> {
    poles: [f64; NP],
    knots1: [f64; NK],
    knots2: [f64; NK],
}

impl<const NP: usize, const NK: usize> Dc<NP, NK> {
    #[inline(always)]
    fn new() -> Self {
        Dc { poles: [0.0; NP], knots1: [0.0; NK], knots2: [0.0; NK] }
    }
}

/// Runs `$body` with a data container sized for the actual `(udeg + 1) * (vdeg + 1)` patch
/// (avoids zeroing the 21 KB `BigDc` for ruled / helical degree-10..12 surfaces).
macro_rules! with_dc {
    ($udeg:expr, $vdeg:expr, |$dc:ident| $body:expr) => {{
        let m = if $udeg > $vdeg { $udeg } else { $vdeg };
        let np = 4 * ($udeg + 1) * ($vdeg + 1);
        if m <= 3 && np <= 64 {
            let mut $dc = Dc::<64, 6>::new();
            $body
        } else if m <= 12 && np <= 128 {
            let mut $dc = Dc::<128, 24>::new();
            $body
        } else if m <= 12 && np <= 400 {
            let mut $dc = Dc::<400, 24>::new();
            $body
        } else if m <= 15 && np <= 676 {
            let mut $dc = Dc::<676, 30>::new();
            $body
        } else {
            big_dc(|$dc: &mut BigDc| $body)
        }
    }};
}

type BigDc = Dc<{ 4 * (MAX_DEGREE + 1) * (MAX_DEGREE + 1) }, { 2 * MAX_DEGREE }>;

/// The 21 KB container for degrees above 9 lives in its own frame: inlined, it would make every evaluation's
/// frame large enough to need stack probing on each call.
#[inline(never)]
fn big_dc<R>(f: impl FnOnce(&mut BigDc) -> R) -> R {
    let mut dc = BigDc::new();
    f(&mut dc)
}

/// BSplSLib::RationalDerivative: derivatives (N, M) of the rational function from the homogeneous derivatives
/// `h` (rows of `VDeg+1` blocks of x, y, z, w). With `all` every (i <= N, j <= M) is written to `r`
/// (row-major, 3 values each), else only (N, M) in `r[0..3]`.
pub fn rational_derivative(udeg: i32, vdeg: i32, n: i32, m: i32, h: &[f64], r: &mut [f64], all: bool) {
    let m1 = (m + 1) as usize;
    let ii0 = (n + 1) as usize * m1;
    let mut store_w = LocalArray::<16>::new(ii0);
    let store_w = store_w.s();
    if all {
        rational_derivative_core(udeg, vdeg, n, m, h, r, store_w);
    } else {
        let mut store = LocalArray::<48>::new(ii0 * 3);
        let rarray = store.s();
        rational_derivative_core(udeg, vdeg, n, m, h, rarray, store_w);
        let index = (n as usize * m1 + m as usize) * 3;
        r[0] = rarray[index];
        r[1] = rarray[index + 1];
        r[2] = rarray[index + 2];
    }
}

#[inline(always)]
fn rational_derivative_core(udeg: i32, vdeg: i32, n: i32, m: i32, h: &[f64], rarray: &mut [f64], store_w: &mut [f64]) {
    let m1 = (m + 1) as usize;
    let n1 = (n + 1) as usize;
    let m3 = (m1 << 1) + m1;
    let m4 = ((vdeg + 1) << 2) as usize;
    let denominator = 1.0e0 / h[3];
    let mut index_u = 0usize;
    let mut index_u1 = 0usize;
    let min_n = if udeg < n { udeg } else { n } as usize;
    let min_m = if vdeg < m { vdeg } else { m } as usize;
    let min_n1 = min_n + 1;
    let min_m1 = min_m + 1;
    let mut ii_m1 = 0usize;
    for ii in 0..min_n1 {
        if ii > 0 {
            ii_m1 += m1;
        }
        let mut index_v = index_u;
        let mut index_v1 = index_u1;
        let mut index_w = ii_m1;
        for _ in 0..min_m1 {
            rarray[index_v] = h[index_v1];
            rarray[index_v + 1] = h[index_v1 + 1];
            rarray[index_v + 2] = h[index_v1 + 2];
            store_w[index_w] = h[index_v1 + 3];
            index_v += 3;
            index_v1 += 4;
            index_w += 1;
        }
        for _ in min_m1..m1 {
            rarray[index_v] = 0.0;
            rarray[index_v + 1] = 0.0;
            rarray[index_v + 2] = 0.0;
            store_w[index_w] = 0.0;
            index_v += 3;
            index_w += 1;
        }
        index_u1 += m4;
        index_u += m3;
    }
    let mut index_v = min_n1 * m3;
    let mut index_w = min_n1 * m1;
    for _ in min_n1..n1 {
        for _ in 0..m1 {
            rarray[index_v] = 0.0;
            rarray[index_v + 1] = 0.0;
            rarray[index_v + 2] = 0.0;
            store_w[index_w] = 0.0;
            index_v += 3;
            index_w += 1;
        }
    }

    let (m1i, m3i) = (m1 as isize, m3 as isize);
    let mut ii_m1: isize = -m1i;
    let mut ii_m3: isize = -m3i;
    for ii in 0..=n {
        ii_m1 += m1i;
        ii_m3 += m3i;
        let mut index1 = ii_m3 - 3;
        let mut jj_m1 = ii_m1;
        for jj in 0..=m {
            jj_m1 += 1;
            let mut pp_m1: isize = -m1i;
            let mut pp_m3: isize = -m3i;
            index1 += 3;
            let i1 = index1 as usize;
            for pp in 0..ii {
                pp_m1 += m1i;
                pp_m3 += m3i;
                let mut index = pp_m3 as usize;
                let mut index2 = jj_m1 - pp_m1;
                let pip = plib::bin(ii, pp);
                for qq in 0..=jj {
                    index2 -= 1;
                    let pjq = pip * plib::bin(jj, qq) * store_w[index2 as usize];
                    rarray[i1] -= pjq * rarray[index];
                    rarray[i1 + 1] -= pjq * rarray[index + 1];
                    rarray[i1 + 2] -= pjq * rarray[index + 2];
                    index += 3;
                }
            }
            let mut index = ii_m3 as usize;
            let mut index2 = (jj + 1) as usize;
            let pii = plib::bin(ii, ii);
            for qq in 0..jj {
                index2 -= 1;
                let pjq = pii * plib::bin(jj, qq) * store_w[index2];
                rarray[i1] -= pjq * rarray[index];
                rarray[i1 + 1] -= pjq * rarray[index + 1];
                rarray[i1 + 2] -= pjq * rarray[index + 2];
                index += 3;
            }
            rarray[i1] *= denominator;
            rarray[i1 + 1] *= denominator;
            rarray[i1 + 2] *= denominator;
        }
    }
}

/// PrepareEval: locate both parameters, build the local knots (`knots1` for the smaller degree) and the local
/// poles (homogeneous when locally rational), ordered by the smaller-degree direction first.
/// Returns (ufirst, u1, u2, d1, d2, rational).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn prepare_eval<P: Coords<3>>(
    u: f64,
    v: f64,
    uindex: i32,
    vindex: i32,
    s: &Surface<P>,
    pole: &mut [f64],
    knots1: &mut [f64],
    knots2: &mut [f64],
) -> (bool, f64, f64, i32, i32, bool) {
    let mut rational = s.urational || s.vrational;
    let (udeg, vdeg) = (s.udegree, s.vdegree);
    let ukupper = s.uknots.len() as i32;
    let vkupper = s.vknots.len() as i32;
    let ufirst = udeg <= vdeg;
    let (mut ui, pu) = if uindex < 1 || uindex > ukupper {
        cl::locate_parameter(udeg, s.uknots, s.umults, u, s.uperiodic, uindex)
    } else {
        (uindex, u)
    };
    let (mut vi, pv) = if vindex < 1 || vindex > vkupper {
        cl::locate_parameter(vdeg, s.vknots, s.vmults, v, s.vperiodic, vindex)
    } else {
        (vindex, v)
    };
    let (u1, u2, d1, d2) = if ufirst {
        cl::build_knots(udeg, ui, s.uperiodic, s.uknots, s.umults, knots1);
        cl::build_knots(vdeg, vi, s.vperiodic, s.vknots, s.vmults, knots2);
        (pu, pv, udeg, vdeg)
    } else {
        cl::build_knots(udeg, ui, s.uperiodic, s.uknots, s.umults, knots2);
        cl::build_knots(vdeg, vi, s.vperiodic, s.vknots, s.vmults, knots1);
        (pv, pu, vdeg, udeg)
    };
    match s.umults {
        None => ui -= 1 + udeg,
        Some(m) => ui = cl::pole_index(udeg, ui, s.uperiodic, m),
    }
    match s.vmults {
        None => vi -= 1 + vdeg,
        Some(m) => vi = cl::pole_index(vdeg, vi, s.vperiodic, m),
    }

    let (nu, nv) = (s.nb_u() as i32, s.nb_v as i32);
    // 1-based row/column of the first local pole (wrapping as OCCT does)
    let row0 = if 1 + ui < 1 { nu } else { 1 + ui };
    let col0 = if 1 + vi < 1 { nv } else { 1 + vi };
    let at = |ip: i32, jp: i32| ((ip - 1) * nv + (jp - 1)) as usize;

    if rational {
        let w = s.weights.expect("rational surface needs weights");
        rational = false;
        let mut ip = row0;
        let w0 = w[at(ip, col0)];
        let eps = epsilon(w0);
        let mut i = 0;
        while i <= udeg && !rational {
            let mut jp = col0;
            let mut j = 0;
            while j <= vdeg && !rational {
                let mut dw = w[at(ip, jp)] - w0;
                if dw < 0.0 {
                    dw = -dw;
                }
                rational = dw > eps;
                jp += 1;
                if jp > nv {
                    jp = 1;
                }
                j += 1;
            }
            ip += 1;
            if ip > nu {
                ip = 1;
            }
            i += 1;
        }
    }

    // copy the poles (homogeneous when rational), smaller-degree direction first, wrapping as OCCT does
    let (nu_, nv_) = (nu as usize, nv as usize);
    let (r0, c0) = ((row0 - 1) as usize, (col0 - 1) as usize);
    let dim = if rational { 4 } else { 3 };
    let mut out = pole.chunks_exact_mut(dim);
    let ws = if rational { s.weights } else { None };
    // (outer count, inner count, outer start, inner start, outer stride, inner stride, outer len, inner len)
    let (n_out, n_in, o0, i0, so, si, lo, li) =
        if ufirst { (d1, d2, r0, c0, nv_, 1, nu_, nv_) } else { (d1, d2, c0, r0, 1, nv_, nv_, nu_) };
    let mut io = o0;
    for _ in 0..=n_out {
        let mut ii = i0;
        for _ in 0..=n_in {
            let k = io * so + ii * si;
            let c = s.poles[k].coords();
            let dst = out.next().unwrap();
            match ws {
                Some(w) => {
                    let w = w[k];
                    dst[3] = w;
                    dst[0] = c[0] * w;
                    dst[1] = c[1] * w;
                    dst[2] = c[2] * w;
                }
                None => {
                    dst[0] = c[0];
                    dst[1] = c[1];
                    dst[2] = c[2];
                }
            }
            ii += 1;
            if ii == li {
                ii = 0;
            }
        }
        io += 1;
        if io == lo {
            io = 0;
        }
    }
    (ufirst, u1, u2, d1, d2, rational)
}

#[inline(always)]
fn p3(s: &[f64]) -> [f64; 3] {
    [s[0], s[1], s[2]]
}

const ZERO: [f64; 3] = [0.0, 0.0, 0.0];

/// BSplSLib::HomogeneousD0: (numerator point, weight) at (u, v). `uindex`/`vindex` are span guesses (0 to locate).
pub fn homogeneous_d0<P: Coords<3>>(u: f64, v: f64, uindex: i32, vindex: i32, s: &Surface<P>) -> Result<([f64; 3], f64), Error> {
    validate(s.udegree, s.vdegree)?;
    Ok(with_dc!(s.udegree, s.vdegree, |dc| {
        let (_, u1, u2, d1, d2, rational) = prepare_eval(u, v, uindex, vindex, s, &mut dc.poles, &mut dc.knots1, &mut dc.knots2);
        let dim = if rational { 4 } else { 3 };
        cl::eval(u1, d1, &dc.knots1, dim * (d2 as usize + 1), &mut dc.poles);
        cl::eval(u2, d2, &dc.knots2, dim, &mut dc.poles);
        let w = if rational { dc.poles[3] } else { 1.0 };
        (p3(&dc.poles), w)
    }))
}

/// BSplSLib::D0: the point at (u, v) (always divided by the weight, 1 when not rational, as OCCT does).
pub fn d0<P: Coords<3>>(u: f64, v: f64, uindex: i32, vindex: i32, s: &Surface<P>) -> Result<[f64; 3], Error> {
    let (p, w) = homogeneous_d0(u, v, uindex, vindex, s)?;
    Ok([p[0] / w, p[1] / w, p[2] / w])
}

/// BSplSLib::D1: [P, dS/du, dS/dv].
pub fn d1<P: Coords<3>>(u: f64, v: f64, uindex: i32, vindex: i32, s: &Surface<P>) -> Result<[[f64; 3]; 3], Error> {
    validate(s.udegree, s.vdegree)?;
    Ok(with_dc!(s.udegree, s.vdegree, |dc| {
        let (ufirst, u1, u2, d1, d2, rational) = prepare_eval(u, v, uindex, vindex, s, &mut dc.poles, &mut dc.knots1, &mut dc.knots2);
        let dim = if rational { 4 } else { 3 };
        let dim2 = (d2 as usize + 1) * dim;
        cl::bohm(u1, d1, 1, &dc.knots1, dim2, &mut dc.poles);
        cl::bohm(u2, d2, 1, &dc.knots2, dim, &mut dc.poles);
        cl::eval(u2, d2, &dc.knots2, dim, &mut dc.poles[dim2..]);
        if rational {
            let mut ders = [0.0f64; 12];
            rational_derivative(d1, d2, 1, 1, &dc.poles, &mut ders, true);
            let r = &ders;
            let (vu, vv) = if ufirst { (6, 3) } else { (3, 6) };
            [p3(r), p3(&r[vu..]), p3(&r[vv..])]
        } else {
            let r = &dc.poles;
            let (vu, vv) = if ufirst { (dim2, 3) } else { (3, dim2) };
            [p3(r), p3(&r[vu..]), p3(&r[vv..])]
        }
    }))
}

/// Precomputed per-patch data for [`d1`] on a fixed `(uindex, vindex)` flat-knot span: stores the
/// local poles after `prepare_eval` + `bohm` Loop 1 along the smaller-degree direction, plus the
/// precomputed `1 / (kj - kk)` reciprocals for the larger-degree direction. Evaluating at any
/// `(u, v)` in the span is 0-ULP bit-identical to [`d1`] while eliminating `prepare_eval`,
/// `bohm_rows` Loop 1, and all divisions in `bohm` Loop 1.
#[derive(Clone, Debug)]
pub struct PatchD1Prep {
    ufirst: bool,
    d1: i32,
    d2: i32,
    rational: bool,
    knots1: Box<[f64]>,
    knots2: Box<[f64]>,
    inv_k2: Box<[f64]>,
    poles_u_dd: Box<[f64]>,
}

impl PatchD1Prep {
    /// Build the prepared data for flat-knot spans `(uindex, vindex)`.
    pub fn new<P: Coords<3>>(uindex: i32, vindex: i32, s: &Surface<P>) -> Result<Self, Error> {
        validate(s.udegree, s.vdegree)?;
        Ok(with_dc!(s.udegree, s.vdegree, |dc| {
            let (ufirst, _, _, d1, d2, rational) =
                prepare_eval(0.0, 0.0, uindex, vindex, s, &mut dc.poles, &mut dc.knots1, &mut dc.knots2);
            let dim = if rational { 4 } else { 3 };
            let dim2 = (d2 as usize + 1) * dim;
            let np = (d1 as usize + 1) * dim2;
            cl::bohm_loop1(d1, &dc.knots1, dim2, &mut dc.poles[..np]);
            let k1_len = (2 * d1) as usize;
            let k2_len = (2 * d2) as usize;
            let inv_k2 = cl::bohm_inv_knots(d2, &dc.knots2[..k2_len]);
            PatchD1Prep {
                ufirst,
                d1,
                d2,
                rational,
                knots1: dc.knots1[..k1_len].to_vec().into_boxed_slice(),
                knots2: dc.knots2[..k2_len].to_vec().into_boxed_slice(),
                inv_k2,
                poles_u_dd: dc.poles[..np].to_vec().into_boxed_slice(),
            }
        }))
    }

    /// Evaluate `[P, dS/du, dS/dv]` at `(u, v)` (0-ULP identical to [`d1`]).
    #[inline]
    pub fn eval_d1(&self, u: f64, v: f64) -> [[f64; 3]; 3] {
        use std::mem::MaybeUninit;
        let (u1, u2) = if self.ufirst { (u, v) } else { (v, u) };
        let dim = if self.rational { 4 } else { 3 };
        let dim2 = (self.d2 as usize + 1) * dim;
        // Left-clamped fast path along d1: all (u1 - knots1[i]) == 0, so only rows 0 and 1 are needed.
        if self.d1 >= 1 && self.knots1[0] == u1 && self.knots1[self.d1 as usize - 1] == u1 {
            let need = 2 * dim2;
            let mut raw = [MaybeUninit::<f64>::uninit(); 2 * 4 * (MAX_DEGREE + 1)];
            let poles = raw[..need].write_copy_of_slice(&self.poles_u_dd[..need]);
            if self.d1 > 1 {
                let df = self.d1 as f64;
                for x in &mut poles[dim2..need] {
                    *x *= df;
                }
            }
            return self.finish_d1(u2, dim, dim2, poles);
        }
        let np = self.poles_u_dd.len();
        if np <= 128 {
            let mut raw = [MaybeUninit::<f64>::uninit(); 128];
            let poles = raw[..np].write_copy_of_slice(&self.poles_u_dd);
            self.eval_d1_buf(u1, u2, dim, dim2, poles)
        } else if np <= 676 {
            let mut raw = [MaybeUninit::<f64>::uninit(); 676];
            let poles = raw[..np].write_copy_of_slice(&self.poles_u_dd);
            self.eval_d1_buf(u1, u2, dim, dim2, poles)
        } else {
            let mut buf = self.poles_u_dd.to_vec();
            self.eval_d1_buf(u1, u2, dim, dim2, &mut buf)
        }
    }

    #[inline(always)]
    fn eval_d1_buf(&self, u1: f64, u2: f64, dim: usize, dim2: usize, poles: &mut [f64]) -> [[f64; 3]; 3] {
        cl::bohm_loop2_3(u1, self.d1, 1, &self.knots1, dim2, poles);
        self.finish_d1(u2, dim, dim2, poles)
    }

    #[inline(always)]
    fn finish_d1(&self, u2: f64, dim: usize, dim2: usize, poles: &mut [f64]) -> [[f64; 3]; 3] {
        cl::bohm_with_inv(u2, self.d2, 1, &self.knots2, &self.inv_k2, dim, poles);
        cl::eval(u2, self.d2, &self.knots2, dim, &mut poles[dim2..]);
        if self.rational {
            let mut ders = [0.0f64; 12];
            rational_derivative(self.d1, self.d2, 1, 1, poles, &mut ders, true);
            let r = &ders;
            let (vu, vv) = if self.ufirst { (6, 3) } else { (3, 6) };
            [p3(r), p3(&r[vu..]), p3(&r[vv..])]
        } else {
            let (vu, vv) = if self.ufirst { (dim2, 3) } else { (3, dim2) };
            [p3(poles), p3(&poles[vu..]), p3(&poles[vv..])]
        }
    }
}

/// BSplSLib::HomogeneousD1: ([N, Nu, Nv], [D, Du, Dv]).
#[allow(clippy::type_complexity)]
pub fn homogeneous_d1<P: Coords<3>>(u: f64, v: f64, uindex: i32, vindex: i32, s: &Surface<P>) -> Result<([[f64; 3]; 3], [f64; 3]), Error> {
    validate(s.udegree, s.vdegree)?;
    Ok(with_dc!(s.udegree, s.vdegree, |dc| {
        let (ufirst, u1, u2, d1, d2, rational) = prepare_eval(u, v, uindex, vindex, s, &mut dc.poles, &mut dc.knots1, &mut dc.knots2);
        let dim = if rational { 4 } else { 3 };
        let row = dim * (d2 as usize + 1);
        cl::bohm(u1, d1, 1, &dc.knots1, row, &mut dc.poles);
        cl::bohm(u2, d2, 1, &dc.knots2, dim, &mut dc.poles);
        cl::eval(u2, d2, &dc.knots2, dim, &mut dc.poles[row..]);
        let r = &dc.poles;
        let vu = if ufirst { row } else { dim };
        let vv = if ufirst { dim } else { row };
        let d = if rational { [r[3], r[vu + 3], r[vv + 3]] } else { [1.0, 0.0, 0.0] };
        ([p3(r), p3(&r[vu..]), p3(&r[vv..])], d)
    }))
}

/// BSplSLib::D2: [P, Vu, Vv, Vuu, Vvv, Vuv].
pub fn d2<P: Coords<3>>(u: f64, v: f64, uindex: i32, vindex: i32, s: &Surface<P>) -> Result<[[f64; 3]; 6], Error> {
    validate(s.udegree, s.vdegree)?;
    let (udeg, vdeg) = (s.udegree, s.vdegree);
    Ok(with_dc!(s.udegree, s.vdegree, |dc| {
        let (ufirst, u1, u2, d1, d2, rational) = prepare_eval(u, v, uindex, vindex, s, &mut dc.poles, &mut dc.knots1, &mut dc.knots2);
        let dim = if rational { 4 } else { 3 };
        let dim2 = (d2 as usize + 1) * dim;
        cl::bohm(u1, d1, 2, &dc.knots1, dim2, &mut dc.poles);
        cl::bohm(u2, d2, 2, &dc.knots2, dim, &mut dc.poles);
        cl::bohm(u2, d2, 1, &dc.knots2, dim, &mut dc.poles[dim2..]);
        if d1 > 1 {
            cl::eval(u2, d2, &dc.knots2, dim, &mut dc.poles[dim2 << 1..]);
        }
        if rational {
            let mut ders = [0.0f64; 27];
            rational_derivative(d1, d2, 2, 2, &dc.poles, &mut ders, true);
            let r = &ders;
            // offsets of (Vu, Vv, Vuu, Vvv, Vuv)
            let o = if ufirst { [9, 3, 18, 6, 12] } else { [3, 9, 6, 18, 12] };
            [p3(r), p3(&r[o[0]..]), p3(&r[o[1]..]), p3(&r[o[2]..]), p3(&r[o[3]..]), p3(&r[o[4]..])]
        } else {
            let r = &dc.poles;
            let uv = p3(&r[(d2 as usize) * 3 + 6..]);
            if ufirst {
                let vuu = if udeg <= 1 { ZERO } else { p3(&r[dim2 << 1..]) };
                let vvv = if vdeg <= 1 { ZERO } else { p3(&r[6..]) };
                [p3(r), p3(&r[dim2..]), p3(&r[3..]), vuu, vvv, uv]
            } else {
                let vuu = if udeg <= 1 { ZERO } else { p3(&r[6..]) };
                let vvv = if vdeg <= 1 { ZERO } else { p3(&r[dim2 << 1..]) };
                [p3(r), p3(&r[3..]), p3(&r[dim2..]), vuu, vvv, uv]
            }
        }
    }))
}

/// BSplSLib::D3: [P, Vu, Vv, Vuu, Vvv, Vuv, Vuuu, Vvvv, Vuuv, Vuvv].
pub fn d3<P: Coords<3>>(u: f64, v: f64, uindex: i32, vindex: i32, s: &Surface<P>) -> Result<[[f64; 3]; 10], Error> {
    validate(s.udegree, s.vdegree)?;
    let (udeg, vdeg) = (s.udegree, s.vdegree);
    Ok(with_dc!(s.udegree, s.vdegree, |dc| {
        let (ufirst, u1, u2, d1, d2, rational) = prepare_eval(u, v, uindex, vindex, s, &mut dc.poles, &mut dc.knots1, &mut dc.knots2);
        let dim = if rational { 4 } else { 3 };
        let dim2 = (d2 as usize + 1) * dim;
        cl::bohm(u1, d1, 3, &dc.knots1, dim2, &mut dc.poles);
        cl::bohm(u2, d2, 3, &dc.knots2, dim, &mut dc.poles);
        cl::bohm(u2, d2, 2, &dc.knots2, dim, &mut dc.poles[dim2..]);
        if d1 > 1 {
            cl::bohm(u2, d2, 1, &dc.knots2, dim, &mut dc.poles[dim2 << 1..]);
        }
        if d1 > 2 {
            cl::eval(u2, d2, &dc.knots2, dim, &mut dc.poles[(dim2 << 1) + dim2..]);
        }
        if rational {
            let mut ders = [0.0f64; 48];
            rational_derivative(d1, d2, 3, 3, &dc.poles, &mut ders, true);
            let r = &ders;
            // offsets of (Vu, Vv, Vuu, Vvv, Vuv, Vuuu, Vvvv, Vuuv, Vuvv)
            let o = if ufirst { [12, 3, 24, 6, 15, 36, 9, 27, 18] } else { [3, 12, 6, 24, 15, 9, 36, 18, 27] };
            let mut out = [p3(r); 10];
            for k in 0..9 {
                out[k + 1] = p3(&r[o[k]..]);
            }
            out
        } else {
            let r = &dc.poles;
            let g = |k: usize| p3(&r[k..]);
            let uv = g((d2 as usize) * 3 + 6);
            if ufirst {
                let (vuu, vuuv) = if udeg <= 1 { (ZERO, ZERO) } else { (g(dim2 << 1), g((dim2 << 1) + 3)) };
                let (vvv, vuvv) = if vdeg <= 1 { (ZERO, ZERO) } else { (g(6), g(dim2 + 6)) };
                let vuuu = if udeg <= 2 { ZERO } else { g((dim2 << 1) + dim2) };
                let vvvv = if vdeg <= 2 { ZERO } else { g(9) };
                [g(0), g(dim2), g(3), vuu, vvv, uv, vuuu, vvvv, vuuv, vuvv]
            } else {
                let (vuu, vuuv) = if udeg <= 1 { (ZERO, ZERO) } else { (g(6), g(dim2 + 6)) };
                let (vvv, vuvv) = if vdeg <= 1 { (ZERO, ZERO) } else { (g(dim2 << 1), g((dim2 << 1) + 3)) };
                let vuuu = if udeg <= 2 { ZERO } else { g(9) };
                let vvvv = if vdeg <= 2 { ZERO } else { g((dim2 << 1) + dim2) };
                [g(0), g(3), g(dim2), vuu, vvv, uv, vuuu, vvvv, vuuv, vuvv]
            }
        }
    }))
}

/// BSplSLib::DN: the (nu, nv) derivative.
#[allow(clippy::too_many_arguments)]
pub fn dn<P: Coords<3>>(u: f64, v: f64, nu: i32, nv: i32, uindex: i32, vindex: i32, s: &Surface<P>) -> Result<[f64; 3], Error> {
    validate(s.udegree, s.vdegree)?;
    Ok(with_dc!(s.udegree, s.vdegree, |dc| {
        let (ufirst, u1, u2, d1, d2, rational) = prepare_eval(u, v, uindex, vindex, s, &mut dc.poles, &mut dc.knots1, &mut dc.knots2);
        let dim = if rational { 4 } else { 3 };
        if !rational && (nu > s.udegree || nv > s.vdegree) {
            ZERO
        } else {
            let n1 = if ufirst { nu } else { nv };
            let n2 = if ufirst { nv } else { nu };
            let row = dim * (d2 as usize + 1);
            cl::bohm(u1, d1, n1, &dc.knots1, row, &mut dc.poles);
            for k in 0..=n1.min(d1) as usize {
                cl::bohm(u2, d2, n2, &dc.knots2, dim, &mut dc.poles[k * row..]);
            }
            if rational {
                let mut ders = [0.0f64; 3];
                rational_derivative(d1, d2, n1, n2, &dc.poles, &mut ders, false);
                p3(&ders)
            } else {
                p3(&dc.poles[(n1 as usize * (d2 as usize + 1) + n2 as usize) * dim..])
            }
        }
    }))
}

/// BSplSLib::IsRational over rows [i1, i2] and columns [j1, j2] (1-based, wrapping). `epsi <= 0` uses
/// Epsilon(Weights(I1, I2)) as OCCT does (note: I2 as the column, an OCCT quirk kept as is).
pub fn is_rational(weights: &[f64], nb_v: usize, i1: i32, i2: i32, j1: i32, j2: i32, epsi: f64) -> bool {
    let li = (weights.len() / nb_v) as i32;
    let lj = nb_v as i32;
    let at = |i: i32, j: i32| weights[((i - 1) * lj + (j - 1)) as usize];
    let eps = if epsi > 0.0 { epsi } else { epsilon(at(i1, i2)) };
    for i in (i1 - 1)..(i2 - 1) {
        for j in (j1 - 1)..(j2 - 1) {
            if (at(1 + i % li, 1 + j % lj) - at(1 + (i + 1) % li, 1 + j % lj)).abs() > eps {
                return true;
            }
        }
    }
    false
}

// =====================================================================================================
// Polynomial caches
// =====================================================================================================

/// BSplSLib::BuildCache (Array2 of doubles, used by BSplSLib_Cache): `(max_degree+1)` rows of `(min_degree+1)`
/// blocks of x, y, z (+ w when `weights` is given). `uindex`/`vindex` are flat-knot span indices.
#[allow(clippy::too_many_arguments)]
pub fn build_cache_array2<P: Coords<3>>(
    u: f64,
    v: f64,
    uspan_domain: f64,
    vspan_domain: f64,
    uperiodic: bool,
    vperiodic: bool,
    udegree: i32,
    vdegree: i32,
    uindex: i32,
    vindex: i32,
    uflat: &[f64],
    vflat: &[f64],
    poles: &[P],
    nb_v: usize,
    weights: Option<&[f64]>,
    cache: &mut [f64],
) -> Result<(), Error> {
    validate(udegree, vdegree)?;
    let is_rat_param = weights.is_some();
    let s = Surface {
        poles,
        nb_v,
        weights,
        uknots: uflat,
        vknots: vflat,
        umults: None,
        vmults: None,
        udegree,
        vdegree,
        urational: is_rat_param,
        vrational: is_rat_param,
        uperiodic,
        vperiodic,
    };
    with_dc!(udegree, vdegree, |dc| {
        let (flag, u1, u2, d1, d2, is_rat) = prepare_eval(u, v, uindex, vindex, &s, &mut dc.poles, &mut dc.knots1, &mut dc.knots2);
        let d2p1 = d2 as usize + 1;
        let dim = if is_rat { 4 } else { 3 };
        // keeps a weight column when PrepareEval found the patch locally non-rational
        let shift = if is_rat_param && !is_rat { dim + 1 } else { dim };
        let domains = if flag { [uspan_domain, vspan_domain] } else { [vspan_domain, uspan_domain] };
        cl::bohm(u1, d1, d1, &dc.knots1, dim * d2p1, &mut dc.poles);
        for kk in 0..=d1 as usize {
            cl::bohm(u2, d2, d2, &dc.knots2, dim, &mut dc.poles[kk * dim * d2p1..]);
        }
        let mut c = 0usize;
        let mut f1 = 1.0;
        for row in 0..=d2 as usize {
            let mut f0 = 1.0;
            for col in 0..=d1 as usize {
                let pc = (col * d2p1 + row) * dim;
                let coeff = f0 * f1;
                for i in 0..dim {
                    cache[c + i] = dc.poles[pc + i] * coeff;
                }
                c += shift;
                f0 *= domains[0] / (col + 1) as f64;
            }
            f1 *= domains[1] / (row + 1) as f64;
        }
        if shift > dim {
            let mut c = shift - 1;
            for _ in 0..=d2 {
                for _ in 0..=d1 {
                    cache[c] = 0.0;
                    c += shift;
                }
            }
            cache[shift - 1] = 1.0;
        }
    });
    Ok(())
}

/// BSplSLib::BuildCache (CachePoles/CacheWeights version): `cache_poles` is `(max_degree+1) x (min_degree+1)`
/// row-major, `cache_weights` likewise (required when `weights` is given).
#[allow(clippy::too_many_arguments)]
pub fn build_cache<P: Coords<3>>(
    u: f64,
    v: f64,
    uspan_domain: f64,
    vspan_domain: f64,
    uperiodic: bool,
    vperiodic: bool,
    udegree: i32,
    vdegree: i32,
    uindex: i32,
    vindex: i32,
    uflat: &[f64],
    vflat: &[f64],
    poles: &[P],
    nb_v: usize,
    weights: Option<&[f64]>,
    cache_poles: &mut [[f64; 3]],
    cache_weights: Option<&mut [f64]>,
) -> Result<(), Error> {
    validate(udegree, vdegree)?;
    let rat = weights.is_some();
    let s = Surface {
        poles,
        nb_v,
        weights,
        uknots: uflat,
        vknots: vflat,
        umults: None,
        vmults: None,
        udegree,
        vdegree,
        urational: rat,
        vrational: rat,
        uperiodic,
        vperiodic,
    };
    let mut cw = cache_weights;
    with_dc!(udegree, vdegree, |dc| {
        let (flag, u1, u2, d1, d2, rational) = prepare_eval(u, v, uindex, vindex, &s, &mut dc.poles, &mut dc.knots1, &mut dc.knots2);
        let d1p1 = d1 as usize + 1;
        let d2p1 = d2 as usize + 1;
        let dim = if rational { 4 } else { 3 };
        cl::bohm(u1, d1, d1, &dc.knots1, dim * d2p1, &mut dc.poles);
        for kk in 0..d1p1 {
            cl::bohm(u2, d2, d2, &dc.knots2, dim, &mut dc.poles[kk * dim * d2p1..]);
        }
        let (min_dom, max_dom) = if flag { (uspan_domain, vspan_domain) } else { (vspan_domain, uspan_domain) };
        let mut factor0 = 1.0;
        for ii in 0..d2p1 {
            let mut factor1 = 1.0;
            for jj in 0..d1p1 {
                let index = (jj * d2p1 + ii) * dim;
                let f = factor0 * factor1;
                let cp = &mut cache_poles[ii * d1p1 + jj];
                cp[0] = f * dc.poles[index];
                cp[1] = f * dc.poles[index + 1];
                cp[2] = f * dc.poles[index + 2];
                if rational {
                    cw.as_deref_mut().expect("rational surface needs cache weights")[ii * d1p1 + jj] = f * dc.poles[index + 3];
                }
                factor1 *= min_dom / (jj + 1) as f64;
            }
            factor0 *= max_dom / (ii + 1) as f64;
        }
        if !rational && rat {
            if let Some(cw) = cw {
                for x in cw[..d1p1 * d2p1].iter_mut() {
                    *x = 0.0;
                }
                cw[0] = 1.0;
            }
        }
    });
    Ok(())
}

/// BSplSLib::CacheD0 (cache from [`build_cache`]).
#[allow(clippy::too_many_arguments)]
pub fn cache_d0(
    u: f64,
    v: f64,
    udegree: i32,
    vdegree: i32,
    ucache: f64,
    vcache: f64,
    ulen: f64,
    vlen: f64,
    poles: &[[f64; 3]],
    weights: Option<&[f64]>,
) -> [f64; 3] {
    let parr = poles.as_flattened();
    let (min_degree, max_degree, np) = if udegree <= vdegree {
        (udegree, vdegree, [(v - vcache) / vlen, (u - ucache) / ulen])
    } else {
        (vdegree, udegree, [(u - ucache) / ulen, (v - vcache) / vlen])
    };
    let dimension = 3 * (min_degree + 1);
    let mut loc = [0.0f64; 3 * (MAX_DEGREE + 1)];
    plib::no_derivative_eval_polynomial(np[0], max_degree, dimension, max_degree * dimension, parr, &mut loc);
    let mut p = [0.0; 3];
    plib::no_derivative_eval_polynomial(np[1], min_degree, 3, (min_degree << 1) + min_degree, &loc, &mut p);
    if let Some(w) = weights {
        let dimension = min_degree + 1;
        plib::no_derivative_eval_polynomial(np[0], max_degree, dimension, max_degree * dimension, w, &mut loc);
        let mut inv = [0.0];
        plib::no_derivative_eval_polynomial(np[1], min_degree, 1, min_degree, &loc, &mut inv);
        let inverse = 1.0e0 / inv[0];
        p[0] *= inverse;
        p[1] *= inverse;
        p[2] *= inverse;
    }
    p
}

/// (min_degree, max_degree, inverse_min, inverse_max, [max-direction param, min-direction param], u_is_min).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn cache_setup(u: f64, v: f64, udegree: i32, vdegree: i32, ucache: f64, vcache: f64, ulen: f64, vlen: f64) -> (i32, i32, f64, f64, [f64; 2], bool) {
    if udegree <= vdegree {
        let (imin, imax) = (1.0e0 / ulen, 1.0e0 / vlen);
        (udegree, vdegree, imin, imax, [(v - vcache) * imax, (u - ucache) * imin], true)
    } else {
        let (imin, imax) = (1.0e0 / vlen, 1.0e0 / ulen);
        (vdegree, udegree, imin, imax, [(u - ucache) * imax, (v - vcache) * imin], false)
    }
}

/// BSplSLib::CacheD1: [P, Vu, Vv].
#[allow(clippy::too_many_arguments)]
pub fn cache_d1(
    u: f64,
    v: f64,
    udegree: i32,
    vdegree: i32,
    ucache: f64,
    vcache: f64,
    ulen: f64,
    vlen: f64,
    poles: &[[f64; 3]],
    weights: Option<&[f64]>,
) -> [[f64; 3]; 3] {
    let parr = poles.as_flattened();
    let (min_degree, max_degree, inv_min, inv_max, np, u_min) = cache_setup(u, v, udegree, vdegree, ucache, vcache, ulen, vlen);
    let dimension = 3 * (min_degree + 1) as usize;
    // local_poles_array[2][2][3]
    let mut lp = [0.0f64; 12];
    let mut loc = [0.0f64; 2 * 3 * (MAX_DEGREE + 1)];
    plib::eval_polynomial(np[0], 1, max_degree, dimension as i32, parr, &mut loc);
    plib::eval_polynomial(np[1], 1, min_degree, 3, &loc, &mut lp);
    plib::no_derivative_eval_polynomial(np[1], min_degree, 3, (min_degree << 1) + min_degree, &loc[dimension..], &mut lp[6..]);
    if let Some(w) = weights {
        let dimension = (min_degree + 1) as usize;
        let mut lw = [0.0f64; 4];
        plib::eval_polynomial(np[0], 1, max_degree, dimension as i32, w, &mut loc);
        plib::eval_polynomial(np[1], 1, min_degree, 1, &loc, &mut lw);
        plib::no_derivative_eval_polynomial(np[1], min_degree, 1, min_degree, &loc[dimension..], &mut lw[2..]);
        let mut lpw = [0.0f64; 16];
        for k in 0..4 {
            lpw[k * 4] = lp[k * 3];
            lpw[k * 4 + 1] = lp[k * 3 + 1];
            lpw[k * 4 + 2] = lp[k * 3 + 2];
            lpw[k * 4 + 3] = lw[k];
        }
        rational_derivative(1, 1, 1, 1, &lpw, &mut lp, true);
    }
    let pt = p3(&lp);
    let vmin = [inv_min * lp[3], inv_min * lp[4], inv_min * lp[5]];
    let vmax = [inv_max * lp[6], inv_max * lp[7], inv_max * lp[8]];
    if u_min {
        [pt, vmin, vmax]
    } else {
        [pt, vmax, vmin]
    }
}

/// BSplSLib::CacheD2: [P, Vu, Vv, Vuu, Vuv, Vvv] (OCCT's argument order).
#[allow(clippy::too_many_arguments)]
pub fn cache_d2(
    u: f64,
    v: f64,
    udegree: i32,
    vdegree: i32,
    ucache: f64,
    vcache: f64,
    ulen: f64,
    vlen: f64,
    poles: &[[f64; 3]],
    weights: Option<&[f64]>,
) -> [[f64; 3]; 6] {
    let parr = poles.as_flattened();
    let (min_degree, max_degree, inv_min, inv_max, np, u_min) = cache_setup(u, v, udegree, vdegree, ucache, vcache, ulen, vlen);
    let dimension = 3 * (min_degree + 1) as usize;
    // local_poles_array[3][3][3]
    let mut lp = [0.0f64; 27];
    let mut loc = [0.0f64; 3 * 3 * (MAX_DEGREE + 1)];
    let min_ind_max = if max_degree < 2 { max_degree } else { 2 };
    let min_ind_min = if min_degree < 2 { min_degree } else { 2 };
    for x in loc[min_ind_max as usize * dimension..3 * dimension].iter_mut() {
        *x = 0.0;
    }
    plib::eval_polynomial(np[0], min_ind_max, max_degree, dimension as i32, parr, &mut loc);
    plib::eval_polynomial(np[1], min_ind_min, min_degree, 3, &loc, &mut lp);
    plib::eval_polynomial(np[1], 1, min_degree, 3, &loc[dimension..], &mut lp[9..]);
    plib::no_derivative_eval_polynomial(np[1], min_degree, 3, (min_degree << 1) + min_degree, &loc[2 * dimension..], &mut lp[18..]);
    if let Some(w) = weights {
        let dimension = (min_degree + 1) as usize;
        let mut lw = [0.0f64; 9];
        plib::eval_polynomial(np[0], min_ind_max, max_degree, dimension as i32, w, &mut loc);
        plib::eval_polynomial(np[1], min_ind_min, min_degree, 1, &loc, &mut lw);
        plib::eval_polynomial(np[1], 1, min_degree, 1, &loc[dimension..], &mut lw[3..]);
        plib::no_derivative_eval_polynomial(np[1], min_degree, 1, min_degree, &loc[2 * dimension..], &mut lw[6..]);
        let mut lpw = [0.0f64; 36];
        for k in 0..9 {
            lpw[k * 4] = lp[k * 3];
            lpw[k * 4 + 1] = lp[k * 3 + 1];
            lpw[k * 4 + 2] = lp[k * 3 + 2];
            lpw[k * 4 + 3] = lw[k];
        }
        rational_derivative(2, 2, 2, 2, &lpw, &mut lp, true);
    }
    let minmin = inv_min * inv_min;
    let minmax = inv_min * inv_max;
    let maxmax = inv_max * inv_max;
    let sc = |f: f64, k: usize| [f * lp[k], f * lp[k + 1], f * lp[k + 2]];
    let pt = p3(&lp);
    let vmin = sc(inv_min, 3);
    let vmax = sc(inv_max, 9);
    let vminmin = sc(minmin, 6);
    let vminmax = sc(minmax, 12);
    let vmaxmax = sc(maxmax, 18);
    if u_min {
        [pt, vmin, vmax, vminmin, vminmax, vmaxmax]
    } else {
        [pt, vmax, vmin, vmaxmax, vminmax, vminmin]
    }
}

// =====================================================================================================
// Modification in one direction (BSplSLib::InsertKnots, RemoveKnot, IncreaseDegree, Unperiodize)
// =====================================================================================================

/// BSplSLib::SetPoles: flattens the grid row by row (`udir`) or column by column, homogeneous when weighted.
pub fn set_poles<P: Coords<3>>(poles: &[P], nb_v: usize, weights: Option<&[f64]>, fp: &mut [f64], udir: bool) {
    let nb_u = poles.len() / nb_v;
    let mut l = 0;
    let mut put = |k: usize| {
        let c = poles[k].coords();
        match weights {
            Some(w) => {
                let w = w[k];
                fp[l] = c[0] * w;
                fp[l + 1] = c[1] * w;
                fp[l + 2] = c[2] * w;
                fp[l + 3] = w;
                l += 4;
            }
            None => {
                fp[l] = c[0];
                fp[l + 1] = c[1];
                fp[l + 2] = c[2];
                l += 3;
            }
        }
    };
    if udir {
        for i in 0..nb_u {
            for j in 0..nb_v {
                put(i * nb_v + j);
            }
        }
    } else {
        for j in 0..nb_v {
            for i in 0..nb_u {
                put(i * nb_v + j);
            }
        }
    }
}

/// BSplSLib::GetPoles: the inverse of [`set_poles`].
pub fn get_poles<P: Coords<3>>(fp: &[f64], poles: &mut [P], nb_v: usize, mut weights: Option<&mut [f64]>, udir: bool) {
    let nb_u = poles.len() / nb_v;
    let mut l = 0;
    let mut get = |k: usize, poles: &mut [P]| match weights.as_deref_mut() {
        Some(wt) => {
            let w = fp[l + 3];
            wt[k] = w;
            poles[k] = P::from_coords([fp[l] / w, fp[l + 1] / w, fp[l + 2] / w]);
            l += 4;
        }
        None => {
            poles[k] = P::from_coords([fp[l], fp[l + 1], fp[l + 2]]);
            l += 3;
        }
    };
    if udir {
        for i in 0..nb_u {
            for j in 0..nb_v {
                get(i * nb_v + j, poles);
            }
        }
    } else {
        for j in 0..nb_v {
            for i in 0..nb_u {
                get(i * nb_v + j, poles);
            }
        }
    }
}

/// SetPoles into a fresh array; returns it with the BSplCLib dimension of one row (or column).
fn flat<P: Coords<3>>(poles: &[P], nb_v: usize, weights: Option<&[f64]>, udir: bool) -> (Vec<f64>, usize) {
    let mut dim = if weights.is_some() { 4 } else { 3 };
    let mut fp = vec![0.0; dim * poles.len()];
    set_poles(poles, nb_v, weights, &mut fp, udir);
    dim *= if udir { nb_v } else { poles.len() / nb_v };
    (fp, dim)
}

/// BSplSLib::InsertKnots in the U (`udir`) or V direction. `new_nb_v` is the column count of `new_poles`.
#[allow(clippy::too_many_arguments)]
pub fn insert_knots<P: Coords<3>>(
    udir: bool,
    degree: i32,
    periodic: bool,
    poles: &[P],
    nb_v: usize,
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: &[i32],
    add_knots: &[f64],
    add_mults: Option<&[i32]>,
    new_poles: &mut [P],
    new_nb_v: usize,
    new_weights: Option<&mut [f64]>,
    new_knots: &mut [f64],
    new_mults: &mut [i32],
    eps: f64,
    add: bool,
) {
    let (fp, dim) = flat(poles, nb_v, weights, udir);
    let mut np = vec![0.0; (if weights.is_some() { 4 } else { 3 }) * new_poles.len()];
    cl::insert_knots(degree, periodic, dim, &fp, knots, mults, add_knots, add_mults, &mut np, new_knots, new_mults, eps, add);
    get_poles(&np, new_poles, new_nb_v, new_weights, udir);
}

/// BSplSLib::RemoveKnot in one direction.
#[allow(clippy::too_many_arguments)]
pub fn remove_knot<P: Coords<3>>(
    udir: bool,
    index: i32,
    mult: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    nb_v: usize,
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: &[i32],
    new_poles: &mut [P],
    new_nb_v: usize,
    new_weights: Option<&mut [f64]>,
    new_knots: &mut [f64],
    new_mults: &mut [i32],
    tolerance: f64,
) -> bool {
    let (fp, dim) = flat(poles, nb_v, weights, udir);
    let mut np = vec![0.0; (if weights.is_some() { 4 } else { 3 }) * new_poles.len()];
    if !cl::remove_knot(index, mult, degree, periodic, dim, &fp, knots, mults, &mut np, new_knots, new_mults, tolerance) {
        return false;
    }
    get_poles(&np, new_poles, new_nb_v, new_weights, udir);
    true
}

/// BSplSLib::IncreaseDegree in one direction.
#[allow(clippy::too_many_arguments)]
pub fn increase_degree<P: Coords<3>>(
    udir: bool,
    degree: i32,
    new_degree: i32,
    periodic: bool,
    poles: &[P],
    nb_v: usize,
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: &[i32],
    new_poles: &mut [P],
    new_nb_v: usize,
    new_weights: Option<&mut [f64]>,
    new_knots: &mut [f64],
    new_mults: &mut [i32],
) {
    let (fp, dim) = flat(poles, nb_v, weights, udir);
    let mut np = vec![0.0; (if weights.is_some() { 4 } else { 3 }) * new_poles.len()];
    cl::increase_degree(degree, new_degree, periodic, dim, &fp, knots, mults, &mut np, new_knots, new_mults);
    get_poles(&np, new_poles, new_nb_v, new_weights, udir);
}

/// BSplSLib::Unperiodize in one direction.
#[allow(clippy::too_many_arguments)]
pub fn unperiodize<P: Coords<3>>(
    udir: bool,
    degree: i32,
    mults: &[i32],
    knots: &[f64],
    poles: &[P],
    nb_v: usize,
    weights: Option<&[f64]>,
    new_mults: &mut [i32],
    new_knots: &mut [f64],
    new_poles: &mut [P],
    new_nb_v: usize,
    new_weights: Option<&mut [f64]>,
) {
    let (fp, _) = flat(poles, nb_v, weights, udir);
    let mut np = vec![0.0; (if weights.is_some() { 4 } else { 3 }) * new_poles.len()];
    cl::unperiodize(degree, mults, knots, &fp, new_mults, new_knots, &mut np);
    get_poles(&np, new_poles, new_nb_v, new_weights, udir);
}

/// BSplSLib::Resolution: (UTolerance, VTolerance) for `tolerance3d`. Knots are distinct knots with mults.
pub fn resolution<P: Coords<3>>(s: &Surface<P>, umults: &[i32], vmults: &[i32], tolerance3d: f64) -> (f64, f64) {
    let (udeg, vdeg) = (s.udegree, s.vdegree);
    let mut fu = vec![0.0; cl::knot_sequence_length(umults, udeg, s.uperiodic) as usize];
    let mut fv = vec![0.0; cl::knot_sequence_length(vmults, vdeg, s.vperiodic) as usize];
    cl::knot_sequence(s.uknots, umults, udeg, s.uperiodic, &mut fu);
    cl::knot_sequence(s.vknots, vmults, vdeg, s.vperiodic, &mut fv);
    let row_len = s.nb_v as i32; // PRowLength: number of columns
    let col_len = s.nb_u() as i32; // PColLength: number of rows
    let p = |i: i32, j: i32| s.poles[((i - 1) * row_len + (j - 1)) as usize].coords();
    let w = |i: i32, j: i32| s.weights.unwrap()[((i - 1) * row_len + (j - 1)) as usize];
    let mut min_weights = 0.0;
    if s.urational || s.vrational {
        let wg = s.weights.expect("rational surface needs weights");
        min_weights = wg[0];
        for &m in &wg[1..(row_len * col_len) as usize] {
            if min_weights > m {
                min_weights = m;
            }
        }
    }
    let (ud1, vd1) = (udeg + 1, vdeg + 1);
    let num_poles = [fu.len() as i32 - ud1, fv.len() as i32 - vd1];
    let poles_length = [col_len, row_len];
    let fku = |i: i32| fu[(i - 1) as usize];
    let fkv = |i: i32| fv[(i - 1) as usize];
    let mut maxd = [0.0f64; 2];
    let absd = |x: f64| if x < 0.0 { -x } else { x };

    // U direction
    if s.urational {
        let (ud2, vd2) = (udeg << 1, vdeg << 1);
        for ii in 2..=num_poles[0] {
            let ii_index = (ii - 1) % poles_length[0] + 1;
            let ii_minus = (ii - 2) % poles_length[0] + 1;
            let inverse = 1.0e0 / (fku(ii + udeg) - fku(ii));
            let lower0 = (ii - ud1).max(1);
            let upper0 = (ii + ud2 + 1).min(num_poles[0]);
            for jj in 1..=num_poles[1] {
                let jj_index = (jj - 1) % poles_length[1] + 1;
                let lower1 = (jj - vd1).max(1);
                let upper1 = (jj + vd2 + 1).min(num_poles[1]);
                let (pij, wij) = (p(ii_index, jj_index), w(ii_index, jj_index));
                let (pmj, wmj) = (p(ii_minus, jj_index), w(ii_minus, jj_index));
                for pp in lower0..=upper0 {
                    let pp_index = (pp - 1) % poles_length[0] + 1;
                    for qq in lower1..=upper1 {
                        let qq_index = (qq - 1) % poles_length[1] + 1;
                        let ppq = p(pp_index, qq_index);
                        let mut value = 0.0e0;
                        for k in 0..3 {
                            let mut factor = (ppq[k] - pij[k]) * wij;
                            factor -= (ppq[k] - pmj[k]) * wmj;
                            value += absd(factor);
                        }
                        value *= inverse;
                        if maxd[0] < value {
                            maxd[0] = value;
                        }
                    }
                }
            }
        }
        maxd[0] /= min_weights;
    } else {
        for ii in 2..=num_poles[0] {
            let ii_index = (ii - 1) % poles_length[0] + 1;
            let ii_minus = (ii - 2) % poles_length[0] + 1;
            let inverse = 1.0e0 / (fku(ii + udeg) - fku(ii));
            for jj in 1..=num_poles[1] {
                let jj_index = (jj - 1) % poles_length[1] + 1;
                let (pij, pmj) = (p(ii_index, jj_index), p(ii_minus, jj_index));
                let mut value = 0.0e0;
                for k in 0..3 {
                    value += absd(pij[k] - pmj[k]);
                }
                value *= inverse;
                if maxd[0] < value {
                    maxd[0] = value;
                }
            }
        }
    }
    maxd[0] *= udeg as f64;

    // V direction
    if s.vrational {
        let (ud2, vd2) = (udeg << 1, vdeg << 1);
        for ii in 2..=num_poles[1] {
            let ii_index = (ii - 1) % poles_length[1] + 1;
            let ii_minus = (ii - 2) % poles_length[1] + 1;
            let inverse = 1.0e0 / (fkv(ii + vdeg) - fkv(ii));
            let lower0 = (ii - vd1).max(1);
            let upper0 = (ii + vd2 + 1).min(num_poles[1]);
            for jj in 1..=num_poles[0] {
                let jj_index = (jj - 1) % poles_length[0] + 1;
                let lower1 = (jj - ud1).max(1);
                let upper1 = (jj + ud2 + 1).min(num_poles[0]);
                let (pji, wji) = (p(jj_index, ii_index), w(jj_index, ii_index));
                let (pjm, wjm) = (p(jj_index, ii_minus), w(jj_index, ii_minus));
                for pp in lower1..=upper1 {
                    let pp_index = (pp - 1) % poles_length[1] + 1;
                    for qq in lower0..=upper0 {
                        let qq_index = (qq - 1) % poles_length[0] + 1;
                        let pqp = p(qq_index, pp_index);
                        let mut value = 0.0e0;
                        for k in 0..3 {
                            let mut factor = (pqp[k] - pji[k]) * wji;
                            factor -= (pqp[k] - pjm[k]) * wjm;
                            value += absd(factor);
                        }
                        value *= inverse;
                        if maxd[1] < value {
                            maxd[1] = value;
                        }
                    }
                }
            }
        }
        maxd[1] /= min_weights;
    } else {
        for ii in 2..=num_poles[1] {
            let ii_index = (ii - 1) % poles_length[1] + 1;
            let ii_minus = (ii - 2) % poles_length[1] + 1;
            let inverse = 1.0e0 / (fkv(ii + vdeg) - fkv(ii));
            for jj in 1..=num_poles[0] {
                let jj_index = (jj - 1) % poles_length[0] + 1;
                let (pji, pjm) = (p(jj_index, ii_index), p(jj_index, ii_minus));
                let mut value = 0.0e0;
                for k in 0..3 {
                    value += absd(pji[k] - pjm[k]);
                }
                value *= inverse;
                if maxd[1] < value {
                    maxd[1] = value;
                }
            }
        }
    }
    maxd[1] *= vdeg as f64;
    maxd[0] *= std::f64::consts::SQRT_2;
    maxd[1] *= std::f64::consts::SQRT_2;
    if maxd[0] != 0.0 && maxd[1] != 0.0 {
        (tolerance3d / maxd[0], tolerance3d / maxd[1])
    } else {
        (0.0, 0.0)
    }
}
