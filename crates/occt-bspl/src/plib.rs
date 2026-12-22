//! PLib: polynomial utilities (ported from FoundationClasses/TKMath/PLib/PLib.cxx, PLib.hxx).
//!
//! Arrays are flat `f64` slices; coefficient `k` of a `dim`-dimensional polynomial occupies `[k*dim, (k+1)*dim)`.

use crate::{Coords, Error, MAX_DEGREE};

/// Pascal's triangle up to MaxDegree (PLib.cxx BinomAllocator), built at compile time.
const BINOM: [[i32; MAX_DEGREE + 1]; MAX_DEGREE + 1] = {
    let mut b = [[0i32; MAX_DEGREE + 1]; MAX_DEGREE + 1];
    b[0][0] = 1;
    let mut i = 1;
    while i <= MAX_DEGREE {
        b[i][0] = 1;
        b[i][i] = 1;
        let mut j = 1;
        while j < i {
            b[i][j] = b[i - 1][j - 1] + b[i - 1][j];
            j += 1;
        }
        i += 1;
    }
    b
};

/// PLib::Bin(N, P): the binomial coefficient C(N, P) for 0 <= P <= N <= 25.
#[inline]
pub fn bin(n: i32, p: i32) -> f64 {
    BINOM[n as usize][p as usize] as f64
}

/// PLib::Bin with OCCT's range checks (Standard_OutOfRange).
pub fn try_bin(n: i32, p: i32) -> Result<f64, Error> {
    if n < 0 || n > MAX_DEGREE as i32 {
        return Err(Error::OutOfRange("PLib::Bin: degree N is out of supported range [0, 25]"));
    }
    if p < 0 || p > n {
        return Err(Error::OutOfRange("PLib::Bin: parameter P is out of valid range [0, N]"));
    }
    Ok(bin(n, p))
}

/// PLib::RationalDerivative.
///
/// `ders` holds `Degree+1` rows (derivatives 0..Degree, in fact only `min(Degree, DerivativeRequest)+1` are read) of
/// `Dimension+1` values: the homogeneous coordinates then the weight. With `all`, `rders` receives the
/// `DerivativeRequest+1` rational derivatives (`Dimension` values each); otherwise only the last one.
pub fn rational_derivative(degree: i32, derivative_request: i32, dimension: i32, ders: &[f64], rders: &mut [f64], all: bool) {
    if all {
        rational_derivative_core(degree, derivative_request, dimension, ders, rders);
    } else {
        // derivative_storage: (DerivativeRequest+1)*Dimension values; only the last derivative is returned.
        let dim = dimension as usize;
        let n = dim * (derivative_request as usize + 1);
        let mut storage = [0.0f64; (MAX_DEGREE + 2) * 4];
        let mut heap: Vec<f64>;
        let st: &mut [f64] = if n <= storage.len() {
            &mut storage[..]
        } else {
            heap = vec![0.0; n];
            &mut heap[..]
        };
        rational_derivative_core(degree, derivative_request, dimension, ders, st);
        let base = dim * derivative_request as usize;
        rders[..dim].copy_from_slice(&st[base..base + dim]);
    }
}

/// Dispatches the curve dimensions to constant-dimension copies (the inner loops then unroll).
fn rational_derivative_core(degree: i32, derivative_request: i32, dimension: i32, ders: &[f64], rarr: &mut [f64]) {
    match dimension {
        1 => rational_derivative_g(degree, derivative_request, 1, ders, rarr),
        2 => rational_derivative_g(degree, derivative_request, 2, ders, rarr),
        3 => rational_derivative_g(degree, derivative_request, 3, ders, rarr),
        d => rational_derivative_g(degree, derivative_request, d as usize, ders, rarr),
    }
}

#[inline(always)]
fn rational_derivative_g(degree: i32, derivative_request: i32, dim: usize, ders: &[f64], rarr: &mut [f64]) {
    // The Dimension == 3 branch of OCCT is an unrolled copy of the general one (same operations, same order).
    let dim1 = dim + 1;
    let de_request1 = (derivative_request + 1) as usize;
    let min_deg_requ = derivative_request.min(degree);
    let mut binomial = [0.0f64; MAX_DEGREE + 2];
    let mut bheap: Vec<f64>;
    let binomial: &mut [f64] = if de_request1 <= binomial.len() {
        &mut binomial[..]
    } else {
        bheap = vec![0.0; de_request1];
        &mut bheap[..]
    };
    for b in binomial.iter_mut().take(de_request1) {
        *b = 1.0;
    }
    let inverse = 1.0 / ders[dim];
    let mut index = 0usize;
    let mut index2: isize = -2 * dim as isize;
    let mut other = 0usize;
    for ii in 0..=min_deg_requ {
        index2 += dim as isize;
        let mut index1 = index2;
        for _ in 0..dim {
            rarr[index] = ders[other];
            index += 1;
            other += 1;
        }
        index -= dim;
        other += 1;
        let mut jj = ii - 1;
        while jj >= 0 {
            let factor = binomial[jj as usize] * ders[(ii - jj) as usize * dim1 + dim];
            for _ in 0..dim {
                rarr[index] -= factor * rarr[index1 as usize];
                index += 1;
                index1 += 1;
            }
            index -= dim;
            index1 -= 2 * dim as isize;
            jj -= 1;
        }
        let mut jj = ii;
        while jj >= 1 {
            binomial[jj as usize] += binomial[jj as usize - 1];
            jj -= 1;
        }
        for _ in 0..dim {
            rarr[index] *= inverse;
            index += 1;
        }
    }
    for ii in (min_deg_requ + 1)..=derivative_request {
        index2 += dim as isize;
        let mut index1 = index2;
        for _ in 0..dim {
            rarr[index] = 0.0;
            index += 1;
        }
        index -= dim;
        let mut jj = ii - 1;
        while jj >= ii - min_deg_requ {
            let factor = binomial[jj as usize] * ders[(ii - jj) as usize * dim1 + dim];
            for _ in 0..dim {
                rarr[index] -= factor * rarr[index1 as usize];
                index += 1;
                index1 += 1;
            }
            index -= dim;
            index1 -= 2 * dim as isize;
            jj -= 1;
        }
        let mut jj = ii;
        while jj >= 1 {
            binomial[jj as usize] += binomial[jj as usize - 1];
            jj -= 1;
        }
        for _ in 0..dim {
            rarr[index] *= inverse;
            index += 1;
        }
    }
}

/// PLib::RationalDerivatives, in place (OCCT calls it with the same array for poles and results, which it supports
/// because every value is read at the index it is written to).
///
/// `poles` holds `(DerivativeRequest+1) * Dimension` homogeneous derivatives and receives the rational ones;
/// `weights` holds the `DerivativeRequest+1` weight derivatives.
pub fn rational_derivatives_in_place(derivative_request: i32, dimension: i32, poles: &mut [f64], weights: &[f64]) {
    let dim = dimension as usize;
    let de_request1 = (derivative_request + 1) as usize;
    let mut binomial = [1.0f64; MAX_DEGREE + 2];
    let mut heap: Vec<f64>;
    let binomial: &mut [f64] = if de_request1 <= binomial.len() {
        &mut binomial[..]
    } else {
        heap = vec![1.0; de_request1];
        &mut heap[..]
    };
    let inverse = 1.0 / weights[0];
    let mut index = 0usize;
    let mut index2: isize = -2 * dim as isize;
    for ii in 0..de_request1 as i32 {
        index2 += dim as isize;
        let mut index1 = index2;
        // RationalArray[Index] = PolesArray[Index]: a no-op in place.
        let mut jj = ii - 1;
        while jj >= 0 {
            let factor = binomial[jj as usize] * weights[(ii - jj) as usize];
            for _ in 0..dim {
                poles[index] -= factor * poles[index1 as usize];
                index += 1;
                index1 += 1;
            }
            index -= dim;
            index1 -= 2 * dim as isize;
            jj -= 1;
        }
        let mut jj = ii;
        while jj >= 1 {
            binomial[jj as usize] += binomial[jj as usize - 1];
            jj -= 1;
        }
        for _ in 0..dim {
            poles[index] *= inverse;
            index += 1;
        }
    }
}

/// PLib::RationalDerivatives with separate input and output arrays.
pub fn rational_derivatives(derivative_request: i32, dimension: i32, poles: &[f64], weights: &[f64], rational: &mut [f64]) {
    let n = (derivative_request as usize + 1) * dimension as usize;
    rational[..n].copy_from_slice(&poles[..n]);
    rational_derivatives_in_place(derivative_request, dimension, rational, weights);
}

// ---------------------------------------------------------------------------------------------------------------
// EvalPolynomial: Horner schemes. `top` is the offset of the highest-degree coefficient (Degree * Dimension).
// The const-generic versions mirror OCCT's eval_poly{0,1,2}<dim> templates; the runtime ones its *_runtime
// functions. Both do the same operations in the same order, so the choice never changes a bit.
// ---------------------------------------------------------------------------------------------------------------

#[inline(always)]
pub(crate) fn eval_poly0_n<const D: usize>(res: &mut [f64], c: &[f64], top: usize, _degree: i32, par: f64) {
    let c = &c[..top + D];
    let mut l = [0.0f64; D];
    l.copy_from_slice(&c[top..top + D]);
    for row in c[..top].as_chunks::<D>().0.iter().rev() {
        for i in 0..D {
            l[i] = l[i] * par + row[i];
        }
    }
    res[..D].copy_from_slice(&l);
}

#[inline(always)]
pub(crate) fn eval_poly1_n<const D: usize>(res: &mut [f64], c: &[f64], top: usize, _degree: i32, par: f64) {
    let c = &c[..top + D];
    let mut l0 = [0.0f64; D];
    let mut l1 = [0.0f64; D];
    l0.copy_from_slice(&c[top..top + D]);
    for row in c[..top].as_chunks::<D>().0.iter().rev() {
        for i in 0..D {
            let v = l0[i];
            l1[i] = l1[i] * par + v;
            l0[i] = v * par + row[i];
        }
    }
    res[..D].copy_from_slice(&l0);
    res[D..2 * D].copy_from_slice(&l1);
}

#[inline(always)]
fn eval_poly2_n<const D: usize>(res: &mut [f64], c: &[f64], top: usize, _degree: i32, par: f64) {
    let c = &c[..top + D];
    let mut l0 = [0.0f64; D];
    let mut l1 = [0.0f64; D];
    let mut l2 = [0.0f64; D];
    l0.copy_from_slice(&c[top..top + D]);
    for row in c[..top].as_chunks::<D>().0.iter().rev() {
        for i in 0..D {
            let d1 = l1[i];
            let v = l0[i];
            l2[i] = l2[i] * par + d1 * 2.0;
            l1[i] = d1 * par + v;
            l0[i] = v * par + row[i];
        }
    }
    res[..D].copy_from_slice(&l0);
    res[D..2 * D].copy_from_slice(&l1);
    res[2 * D..3 * D].copy_from_slice(&l2);
}

fn eval_poly0_rt(res: &mut [f64], c: &[f64], top: usize, _degree: i32, par: f64, dim: usize) {
    let c = &c[..top + dim];
    let r = &mut res[..dim];
    r.copy_from_slice(&c[top..top + dim]);
    for row in c[..top].chunks_exact(dim).rev() {
        for (ri, &ci) in r.iter_mut().zip(row) {
            *ri = *ri * par + ci;
        }
    }
}

fn eval_poly1_rt(res: &mut [f64], c: &[f64], top: usize, _degree: i32, par: f64, dim: usize) {
    let c = &c[..top + dim];
    let (r0, rest) = res.split_at_mut(dim);
    let r1 = &mut rest[..dim];
    r0.copy_from_slice(&c[top..top + dim]);
    r1.fill(0.0);
    for row in c[..top].chunks_exact(dim).rev() {
        for ((a, b), &ci) in r0.iter_mut().zip(r1.iter_mut()).zip(row) {
            let v = *a;
            *b = *b * par + v;
            *a = v * par + ci;
        }
    }
}

fn eval_poly2_rt(res: &mut [f64], c: &[f64], top: usize, _degree: i32, par: f64, dim: usize) {
    let c = &c[..top + dim];
    let (r0, rest) = res.split_at_mut(dim);
    let (r1, rest2) = rest.split_at_mut(dim);
    let r2 = &mut rest2[..dim];
    r0.copy_from_slice(&c[top..top + dim]);
    r1.fill(0.0);
    r2.fill(0.0);
    for row in c[..top].chunks_exact(dim).rev() {
        for (((a, b), d), &ci) in r0.iter_mut().zip(r1.iter_mut()).zip(r2.iter_mut()).zip(row) {
            let d1 = *b;
            let v = *a;
            *d = *d * par + d1 * 2.0;
            *b = d1 * par + v;
            *a = v * par + ci;
        }
    }
}

macro_rules! dispatch_dim {
    ($f:ident, $rt:ident, $res:expr, $c:expr, $top:expr, $deg:expr, $par:expr, $dim:expr) => {
        match $dim {
            1 => $f::<1>($res, $c, $top, $deg, $par),
            2 => $f::<2>($res, $c, $top, $deg, $par),
            3 => $f::<3>($res, $c, $top, $deg, $par),
            4 => $f::<4>($res, $c, $top, $deg, $par),
            6 => $f::<6>($res, $c, $top, $deg, $par),
            8 => $f::<8>($res, $c, $top, $deg, $par),
            // rows of surface caches: (min degree + 1) x 3 or 4
            9 => $f::<9>($res, $c, $top, $deg, $par),
            12 => $f::<12>($res, $c, $top, $deg, $par),
            15 => $f::<15>($res, $c, $top, $deg, $par),
            16 => $f::<16>($res, $c, $top, $deg, $par),
            18 => $f::<18>($res, $c, $top, $deg, $par),
            20 => $f::<20>($res, $c, $top, $deg, $par),
            24 => $f::<24>($res, $c, $top, $deg, $par),
            d => $rt($res, $c, $top, $deg, $par, d),
        }
    };
}

/// PLib::EvalPolynomial: value and derivatives `0..=DerivativeRequest` of a polynomial of degree `Degree` with
/// `Dimension` components at `Par`. `coeffs` holds `Degree+1` coefficients of increasing degree; `results`
/// receives `(DerivativeRequest+1) * Dimension` values.
#[inline]
pub fn eval_polynomial(par: f64, derivative_request: i32, degree: i32, dimension: i32, coeffs: &[f64], results: &mut [f64]) {
    let dim = dimension as usize;
    let top = degree as usize * dim;
    match derivative_request {
        1 => dispatch_dim!(eval_poly1_n, eval_poly1_rt, results, coeffs, top, degree, par, dim),
        2 => dispatch_dim!(eval_poly2_n, eval_poly2_rt, results, coeffs, top, degree, par, dim),
        _ => {
            // General case (DerivativeRequest 0 or > 2).
            let res_size = (1 + derivative_request as usize) * dim;
            for x in results[..res_size].iter_mut() {
                *x = 0.0;
            }
            let mut k = top as isize;
            for _ in 0..=degree {
                let mut ptr = res_size - dim;
                let mut aderiv = derivative_request;
                while aderiv > 0 {
                    let orig = ptr - dim;
                    let fd = aderiv as f64;
                    for ind in 0..dim {
                        results[ptr + ind] = results[ptr + ind] * par + results[orig + ind] * fd;
                    }
                    ptr = orig;
                    aderiv -= 1;
                }
                for ind in 0..dim {
                    results[ptr + ind] = results[ptr + ind] * par + coeffs[k as usize + ind];
                }
                k -= dim as isize;
            }
        }
    }
}

/// PLib::NoDerivativeEvalPolynomial: the value only. `degree_dimension` is `Degree * Dimension` (OCCT passes it).
#[inline]
pub fn no_derivative_eval_polynomial(par: f64, degree: i32, dimension: i32, degree_dimension: i32, coeffs: &[f64], results: &mut [f64]) {
    let dim = dimension as usize;
    let top = degree_dimension as usize;
    dispatch_dim!(eval_poly0_n, eval_poly0_rt, results, coeffs, top, degree, par, dim)
}

/// PLib::EvalPoly2Var: derivative (UDerivativeRequest, VDerivativeRequest) of a polynomial in two variables.
/// Coefficients are stored U-major: `[(i * (VDegree+1) + j) * Dimension + k]` is the U^i V^j coefficient.
#[allow(clippy::too_many_arguments)]
pub fn eval_poly2var(
    uparameter: f64,
    vparameter: f64,
    uderivative_request: i32,
    vderivative_request: i32,
    udegree: i32,
    vdegree: i32,
    dimension: i32,
    coeffs: &[f64],
    results: &mut [f64],
) {
    let udim = (vdegree + 1) * dimension;
    let index = (udim * uderivative_request) as usize;
    let mut curve = vec![0.0; (udim * (uderivative_request + 1)) as usize];
    let mut point = vec![0.0; (dimension * (vderivative_request + 1)) as usize];
    eval_polynomial(uparameter, uderivative_request, udegree, udim, coeffs, &mut curve);
    eval_polynomial(vparameter, vderivative_request, vdegree, dimension, &curve[index..], &mut point);
    let index = (dimension * vderivative_request) as usize;
    results[..dimension as usize].copy_from_slice(&point[index..index + dimension as usize]);
}

/// PLib::SetPoles: flatten poles (and multiply by weights, appending the weight) into `fp`.
pub fn set_poles<P: Coords<D>, const D: usize>(poles: &[P], weights: Option<&[f64]>, fp: &mut [f64]) {
    let mut j = 0;
    match weights {
        None => {
            for p in poles {
                let c = p.coords();
                fp[j..j + D].copy_from_slice(&c);
                j += D;
            }
        }
        Some(w) => {
            for (p, &wi) in poles.iter().zip(w) {
                let c = p.coords();
                for k in 0..D {
                    fp[j + k] = c[k] * wi;
                }
                fp[j + D] = wi;
                j += D + 1;
            }
        }
    }
}

/// PLib::GetPoles: the inverse of [`set_poles`] (divides by the weights when given).
pub fn get_poles<P: Coords<D>, const D: usize>(fp: &[f64], poles: &mut [P], weights: Option<&mut [f64]>) {
    let mut j = 0;
    match weights {
        None => {
            for p in poles.iter_mut() {
                let mut c = [0.0; D];
                c.copy_from_slice(&fp[j..j + D]);
                *p = P::from_coords(c);
                j += D;
            }
        }
        Some(w) => {
            for (p, wi) in poles.iter_mut().zip(w.iter_mut()) {
                let wv = fp[j + D];
                *wi = wv;
                let mut c = [0.0; D];
                for k in 0..D {
                    c[k] = fp[j + k] / wv;
                }
                *p = P::from_coords(c);
                j += D + 1;
            }
        }
    }
}

/// PLib::CoefficientsPoles (flat version with `dim` components): power-basis coefficients on [0,1] to Bezier poles.
pub fn coefficients_poles(dim: i32, coefs: &[f64], wcoefs: Option<&[f64]>, poles: &mut [f64], mut weights: Option<&mut [f64]>) {
    let dim = dim as usize;
    let upc = coefs.len() - 1;
    let upp = poles.len() - 1;
    let reflen = coefs.len() / dim;
    for i in 0..dim {
        poles[i] = coefs[i];
        poles[upp - i] = coefs[upc - i];
    }
    if let (Some(wc), Some(w)) = (wcoefs, weights.as_deref_mut()) {
        let last = w.len() - 1;
        w[0] = wc[0];
        w[last] = wc[wc.len() - 1];
    }
    for i in 2..reflen {
        let cnp = bin(reflen as i32 - 1, i as i32 - 1);
        if let (Some(wc), Some(w)) = (wcoefs, weights.as_deref_mut()) {
            w[i - 1] = wc[i - 1] / cnp;
        }
        for j in 0..dim {
            poles[dim * (i - 1) + j] = coefs[dim * (i - 1) + j] / cnp;
        }
    }
    for i in 1..reflen {
        let mut j = reflen - 1;
        while j >= i {
            if let Some(w) = weights.as_deref_mut() {
                if wcoefs.is_some() {
                    w[j] += w[j - 1];
                }
            }
            for k in 0..dim {
                poles[dim * j + k] += poles[dim * (j - 1) + k];
            }
            j -= 1;
        }
    }
    if let (Some(_), Some(w)) = (wcoefs, weights) {
        for i in 1..=reflen {
            for j in 0..dim {
                poles[dim * (i - 1) + j] /= w[i - 1];
            }
        }
    }
}

/// PLib::Trimming (flat version with `dim` components): re-parametrises power-basis coefficients so that
/// [U1, U2] maps to [0, 1]. Fails (Standard_Failure) when the number of weights does not match.
pub fn trimming(u1: f64, u2: f64, dim: i32, coefs: &mut [f64], mut wcoefs: Option<&mut [f64]>) -> Result<(), Error> {
    let dim = dim as usize;
    let lsp = u2 - u1;
    // OCCT indices are 1-based: Coefs(i) is coefs[i-1].
    let upc = coefs.len() - dim + 1;
    let mut len = coefs.len() / dim;
    let mut upw = 0usize;
    if let Some(w) = wcoefs.as_deref() {
        if len != w.len() {
            return Err(Error::Failure("PLib::Trimming : nbcoefs/dim != nbweights !!!"));
        }
        upw = w.len();
    }
    len -= 1;
    let c = |i: usize| i - 1;
    for i in 1..=len {
        let mut indc = upc - dim * (i - 1);
        let mut indw = 0usize;
        if wcoefs.is_some() {
            indw = upw - i + 1;
        }
        for j in 0..dim {
            coefs[c(indc - dim + j)] += u1 * coefs[c(indc + j)];
        }
        if let Some(w) = wcoefs.as_deref_mut() {
            w[c(indw - 1)] += u1 * w[c(indw)];
        }
        while indc < upc {
            indc += dim;
            for k in 0..dim {
                coefs[c(indc - dim + k)] = u1 * coefs[c(indc + k)] + lsp * coefs[c(indc - dim + k)];
            }
            if let Some(w) = wcoefs.as_deref_mut() {
                indw += 1;
                w[c(indw - 1)] = u1 * w[c(indw)] + lsp * w[c(indw - 1)];
            }
        }
        for j in 0..dim {
            coefs[c(upc + j)] *= lsp;
        }
        if let Some(w) = wcoefs.as_deref_mut() {
            w[c(upw)] *= lsp;
        }
    }
    Ok(())
}
