//! The numerical-recipes kernels of OCCT 8.0.2 `math_Recipes.cxx`: LU_Decompose / LU_Solve / LU_Invert,
//! SVD_Decompose / SVD_Solve, Jacobi (with EigenSort), DACTCL_Decompose / DACTCL_Solve.
//!
//! OCCT indexes these 1-based (`a(i, j)` with i, j from 1). Here they work on row-major slices; the macros below
//! keep the 1-based indices of the source so each line maps onto OCCT's, and the operation order is OCCT's.

use crate::matrix::Matrix;
use crate::vector::{IntegerVector, Vector};

/// math_Status values the recipes return (0 = OK).
pub const STATUS_OK: i32 = 0;
pub const STATUS_SINGULAR_MATRIX: i32 = 1;
pub const STATUS_NO_CONVERGENCE: i32 = 3;

macro_rules! at {
    ($a:expr, $n:expr, $i:expr, $j:expr) => {
        $a[($i - 1) as usize * $n + ($j - 1) as usize]
    };
}

/// `sum - row[0] col[0] - row[1] col[1] - ...` subtracted one product at a time, in order (OCCT's inner loops).
#[inline(always)]
fn sub_products<'a>(mut sum: f64, row: &[f64], col: impl Iterator<Item = &'a f64>) -> f64 {
    for (x, y) in row.iter().zip(col) {
        sum -= x * y;
    }
    sum
}

/// LU_Decompose(a, indx, d, vv, TINY): Crout's LU with implicit partial pivoting. `a` is n x n row-major,
/// `indx` and `vv` have n items (indx receives 1-based pivot rows).
pub fn lu_decompose_slice(a: &mut [f64], n: usize, indx: &mut [i32], d: &mut f64, vv: &mut [f64], tiny: f64) -> i32 {
    // The sizes that intersections solve over and over get code of their own, with the loops unrolled.
    match n {
        2 => lu_decompose_sized(a, 2, indx, d, vv, tiny),
        3 => lu_decompose_sized(a, 3, indx, d, vv, tiny),
        _ => lu_decompose_sized(a, n, indx, d, vv, tiny),
    }
}

/// OCCT's 1-based loops run 0-based here, with the same order of every operation; rows and columns go through
/// iterators so the hot loops carry no bounds checks.
#[inline(always)]
fn lu_decompose_sized(a: &mut [f64], n: usize, indx: &mut [i32], d: &mut f64, vv: &mut [f64], tiny: f64) -> i32 {
    let a = &mut a[..n * n];
    let vv = &mut vv[..n];
    let indx = &mut indx[..n];
    let mut imax = 0usize;
    *d = 1.0;
    for i in 0..n {
        let mut big = 0.0f64;
        for &x in &a[i * n..i * n + n] {
            let temp = x.abs();
            if temp > big {
                big = temp;
            }
        }
        if big <= tiny {
            return STATUS_SINGULAR_MATRIX;
        }
        vv[i] = 1.0 / big;
    }
    for j in 0..n {
        for i in 0..j {
            let sum = sub_products(a[i * n + j], &a[i * n..i * n + i], a[j..].iter().step_by(n));
            a[i * n + j] = sum;
        }
        let mut big = 0.0f64;
        for i in j..n {
            let sum = sub_products(a[i * n + j], &a[i * n..i * n + j], a[j..].iter().step_by(n));
            a[i * n + j] = sum;
            // OCCT: `if ((dum = vv(i) * fabs(sum)) < big) continue;` so that NaN still updates imax (#25559).
            let dum = vv[i] * sum.abs();
            if dum < big {
                continue;
            }
            big = dum;
            imax = i;
        }
        if j != imax {
            // imax > j here: swap the two rows.
            let (lo, hi) = a.split_at_mut(imax * n);
            lo[j * n..j * n + n].swap_with_slice(&mut hi[..n]);
            *d = -*d;
            vv[imax] = vv[j];
        }
        indx[j] = imax as i32 + 1;
        if a[j * n + j].abs() <= tiny {
            return STATUS_SINGULAR_MATRIX;
        }
        if j != n - 1 {
            let dum = 1.0 / a[j * n + j];
            for x in a[(j + 1) * n + j..].iter_mut().step_by(n) {
                *x *= dum;
            }
        }
    }
    STATUS_OK
}

/// LU_Solve(a, indx, b): forward and back substitution in place in `b` (n items, any lower bound in OCCT).
pub fn lu_solve_slice(a: &[f64], n: usize, indx: &[i32], b: &mut [f64]) {
    match n {
        2 => lu_solve_sized(a, 2, indx, b),
        3 => lu_solve_sized(a, 3, indx, b),
        _ => lu_solve_sized(a, n, indx, b),
    }
}

#[inline(always)]
fn lu_solve_sized(a: &[f64], n: usize, indx: &[i32], b: &mut [f64]) {
    let a = &a[..n * n];
    let b = &mut b[..n];
    let mut ii = 0usize; // OCCT's ii, 1-based; 0 = no non-zero yet.
    for i in 0..n {
        let ip = indx[i] as usize - 1;
        let mut sum = b[ip];
        b[ip] = b[i];
        if ii != 0 {
            sum = sub_products(sum, &a[i * n + ii - 1..i * n + i], b[ii - 1..i].iter());
        } else if sum != 0.0 {
            ii = i + 1;
        }
        b[i] = sum;
    }
    for i in (0..n).rev() {
        let sum = sub_products(b[i], &a[i * n + i + 1..i * n + n], b[i + 1..].iter());
        b[i] = sum / a[i * n + i];
    }
}

/// LU_Decompose on math types (a must be square; its bounds are ignored, as in OCCT where callers pass 1-based).
#[inline]
pub fn lu_decompose(a: &mut Matrix, indx: &mut IntegerVector, d: &mut f64, tiny: f64) -> i32 {
    let n = a.row_number() as usize;
    // Scratch on the stack for small systems (OCCT's math_Vector does the same up to 32 items).
    let mut small = [0.0f64; 16];
    let mut big;
    let vv: &mut [f64] = if n <= 16 {
        &mut small[..n]
    } else {
        big = vec![0.0; n];
        &mut big
    };
    lu_decompose_slice(a.as_mut_slice(), n, indx.as_mut_slice(), d, vv, tiny)
}

/// LU_Decompose with a caller-provided scratch vector `vv`.
pub fn lu_decompose_vv(a: &mut Matrix, indx: &mut IntegerVector, d: &mut f64, vv: &mut Vector, tiny: f64) -> i32 {
    let n = a.row_number() as usize;
    lu_decompose_slice(a.as_mut_slice(), n, indx.as_mut_slice(), d, vv.as_mut_slice(), tiny)
}

#[inline]
pub fn lu_solve(a: &Matrix, indx: &IntegerVector, b: &mut Vector) {
    let n = a.row_number() as usize;
    lu_solve_slice(a.as_slice(), n, indx.as_slice(), b.as_mut_slice())
}

/// LU_Invert(a): in place; returns the LU_Decompose status (TINY = 1e-20, OCCT's default).
pub fn lu_invert(a: &mut Matrix) -> i32 {
    let n = a.row_number() as usize;
    let mut indx = IntegerVector::new(1, n as i32);
    let mut d = 0.0;
    let err = lu_decompose(a, &mut indx, &mut d, 1.0e-20);
    if err == 0 {
        let mut inv = vec![0.0; n * n];
        let mut col = vec![0.0; n];
        for j in 0..n {
            col.fill(0.0);
            col[j] = 1.0;
            lu_solve_slice(a.as_slice(), n, indx.as_slice(), &mut col);
            for i in 0..n {
                inv[i * n + j] = col[i];
            }
        }
        a.as_mut_slice().copy_from_slice(&inv);
    }
    err
}

#[inline(always)]
fn pythag(a: f64, b: f64) -> f64 {
    let at = a.abs();
    let bt = b.abs();
    let mut ct = 0.0;
    if at > bt {
        ct = bt / at;
        ct = at * (1.0 + ct * ct).sqrt();
    } else if bt != 0.0 {
        ct = at / bt;
        ct = bt * (1.0 + ct * ct).sqrt();
    }
    ct
}

#[inline(always)]
fn sign(a: f64, b: f64) -> f64 {
    if b >= 0.0 {
        a.abs()
    } else {
        -a.abs()
    }
}

/// SVD_Decompose(a, w, v, rv1): Golub-Kahan-Reinsch. `a` is m x n (row-major) and becomes U, `w` (n) the singular
/// values, `v` (n x n) the right vectors, `rv1` (n) scratch.
pub fn svd_decompose_slice(a: &mut [f64], m: usize, n: usize, w: &mut [f64], v: &mut [f64], rv1: &mut [f64]) -> i32 {
    if (m, n) != (2, 2) {
        return svd_decompose_sized(a, m, n, w, v, rv1);
    }
    // Two unknowns, as for a point on a surface, get code of their own: the loops unrolled, all numbers in registers.
    let (mut a2, mut w2, mut v2, mut r2) = ([0.0; 4], [0.0; 2], [0.0; 4], [0.0; 2]);
    a2.copy_from_slice(&a[..4]);
    w2.copy_from_slice(&w[..2]);
    v2.copy_from_slice(&v[..4]);
    r2.copy_from_slice(&rv1[..2]);
    let status = svd_decompose_sized(&mut a2, 2, 2, &mut w2, &mut v2, &mut r2);
    a[..4].copy_from_slice(&a2);
    w[..2].copy_from_slice(&w2);
    v[..4].copy_from_slice(&v2);
    rv1[..2].copy_from_slice(&r2);
    status
}

#[inline(always)]
fn svd_decompose_sized(a: &mut [f64], m: usize, n: usize, w: &mut [f64], v: &mut [f64], rv1: &mut [f64]) -> i32 {
    let (a, w, v, rv1) = (&mut a[..m * n], &mut w[..n], &mut v[..n * n], &mut rv1[..n]);
    let mi = m as i32;
    let ni = n as i32;
    macro_rules! a {
        ($i:expr, $j:expr) => {
            at!(a, n, $i, $j)
        };
    }
    macro_rules! v {
        ($i:expr, $j:expr) => {
            at!(v, n, $i, $j)
        };
    }
    macro_rules! w {
        ($i:expr) => {
            w[($i - 1) as usize]
        };
    }
    macro_rules! rv1 {
        ($i:expr) => {
            rv1[($i - 1) as usize]
        };
    }
    let mut l: i32 = 0;
    let mut nm: i32 = 0;
    let (mut f, mut h, mut s, mut x, mut y, mut z): (f64, f64, f64, f64, f64, f64);
    let mut anorm = 0.0f64;
    let mut g = 0.0f64;
    let mut scale = 0.0f64;
    for i in 1..=ni {
        l = i + 1;
        rv1!(i) = scale * g;
        g = 0.0;
        s = 0.0;
        scale = 0.0;
        if i <= mi {
            for k in i..=mi {
                let aki = a!(k, i);
                if aki > 0.0 {
                    scale += aki;
                } else {
                    scale -= aki;
                }
            }
            if scale != 0.0 {
                for k in i..=mi {
                    a!(k, i) /= scale;
                    s += a!(k, i) * a!(k, i);
                }
                f = a!(i, i);
                g = -sign(s.sqrt(), f);
                h = f * g - s;
                a!(i, i) = f - g;
                if i != ni {
                    for j in l..=ni {
                        s = 0.0;
                        for k in i..=mi {
                            s += a!(k, i) * a!(k, j);
                        }
                        f = s / h;
                        for k in i..=mi {
                            a!(k, j) += f * a!(k, i);
                        }
                    }
                }
                for k in i..=mi {
                    a!(k, i) *= scale;
                }
            }
        }
        w!(i) = scale * g;
        g = 0.0;
        s = 0.0;
        scale = 0.0;
        if i <= mi && i != ni {
            for k in l..=ni {
                let aik = a!(i, k);
                if aik > 0.0 {
                    scale += aik;
                } else {
                    scale -= aik;
                }
            }
            if scale != 0.0 {
                for k in l..=ni {
                    a!(i, k) /= scale;
                    s += a!(i, k) * a!(i, k);
                }
                f = a!(i, l);
                g = -sign(s.sqrt(), f);
                h = f * g - s;
                a!(i, l) = f - g;
                for k in l..=ni {
                    rv1!(k) = a!(i, k) / h;
                }
                if i != mi {
                    for j in l..=mi {
                        s = 0.0;
                        for k in l..=ni {
                            s += a!(j, k) * a!(i, k);
                        }
                        for k in l..=ni {
                            a!(j, k) += s * rv1!(k);
                        }
                    }
                }
                for k in l..=ni {
                    a!(i, k) *= scale;
                }
            }
        }
        let mut aw = w!(i);
        if aw < 0.0 {
            aw = -aw;
        }
        let mut ar = rv1!(i);
        if ar > 0.0 {
            ar += aw;
        } else {
            ar = aw - ar;
        }
        if anorm < ar {
            anorm = ar;
        }
    }
    for i in (1..=ni).rev() {
        if i < ni {
            if g != 0.0 {
                for j in l..=ni {
                    v!(j, i) = (a!(i, j) / a!(i, l)) / g;
                }
                for j in l..=ni {
                    s = 0.0;
                    for k in l..=ni {
                        s += a!(i, k) * v!(k, j);
                    }
                    for k in l..=ni {
                        v!(k, j) += s * v!(k, i);
                    }
                }
            }
            for j in l..=ni {
                v!(j, i) = 0.0;
                v!(i, j) = 0.0;
            }
        }
        v!(i, i) = 1.0;
        g = rv1!(i);
        l = i;
    }
    for i in (1..=ni).rev() {
        l = i + 1;
        g = w!(i);
        if i < ni {
            for j in l..=ni {
                a!(i, j) = 0.0;
            }
        }
        if g != 0.0 {
            g = 1.0 / g;
            if i != ni {
                for j in l..=ni {
                    s = 0.0;
                    for k in l..=mi {
                        s += a!(k, i) * a!(k, j);
                    }
                    f = (s / a!(i, i)) * g;
                    for k in i..=mi {
                        a!(k, j) += f * a!(k, i);
                    }
                }
            }
            for j in i..=mi {
                a!(j, i) *= g;
            }
        } else {
            for j in i..=mi {
                a!(j, i) = 0.0;
            }
        }
        a!(i, i) += 1.0;
    }
    for k in (1..=ni).rev() {
        for its in 1..=30 {
            let mut flag = true;
            l = k;
            while l >= 1 {
                nm = l - 1;
                if rv1!(l).abs() + anorm == anorm {
                    flag = false;
                    break;
                }
                if w!(nm).abs() + anorm == anorm {
                    break;
                }
                l -= 1;
            }
            if flag {
                s = 1.0;
                for i in l..=k {
                    f = s * rv1!(i);
                    if f.abs() + anorm != anorm {
                        g = w!(i);
                        h = pythag(f, g);
                        w!(i) = h;
                        h = 1.0 / h;
                        let c = g * h;
                        s = -f * h;
                        for j in 1..=mi {
                            y = a!(j, nm);
                            z = a!(j, i);
                            a!(j, nm) = y * c + z * s;
                            a!(j, i) = z * c - y * s;
                        }
                    }
                }
            }
            z = w!(k);
            if l == k {
                if z < 0.0 {
                    w!(k) = -z;
                    for j in 1..=ni {
                        v!(j, k) = -v!(j, k);
                    }
                }
                break;
            }
            if its == 30 {
                return STATUS_NO_CONVERGENCE;
            }
            x = w!(l);
            nm = k - 1;
            y = w!(nm);
            g = rv1!(nm);
            h = rv1!(k);
            f = ((y - z) * (y + z) + (g - h) * (g + h)) / (2.0 * h * y);
            g = pythag(f, 1.0);
            f = ((x - z) * (x + z) + h * ((y / (f + sign(g, f))) - h)) / x;
            let mut c = 1.0;
            s = 1.0;
            for j in l..=nm {
                let i = j + 1;
                g = rv1!(i);
                y = w!(i);
                h = s * g;
                g *= c;
                z = pythag(f, h);
                rv1!(j) = z;
                c = f / z;
                s = h / z;
                f = x * c + g * s;
                g = g * c - x * s;
                h = y * s;
                y *= c;
                for jj in 1..=ni {
                    x = v!(jj, j);
                    z = v!(jj, i);
                    v!(jj, j) = x * c + z * s;
                    v!(jj, i) = z * c - x * s;
                }
                z = pythag(f, h);
                w!(j) = z;
                if z != 0.0 {
                    z = 1.0 / z;
                    c = f * z;
                    s = h * z;
                }
                f = (c * g) + (s * y);
                x = (c * y) - (s * g);
                for jj in 1..=mi {
                    y = a!(jj, j);
                    z = a!(jj, i);
                    a!(jj, j) = y * c + z * s;
                    a!(jj, i) = z * c - y * s;
                }
            }
            rv1!(l) = 0.0;
            rv1!(k) = f;
            w!(k) = x;
        }
    }
    STATUS_OK
}

/// SVD_Decompose(a, w, v): `a` (m x n) becomes U.
pub fn svd_decompose(a: &mut Matrix, w: &mut Vector, v: &mut Matrix) -> i32 {
    let m = a.row_number() as usize;
    let n = a.col_number() as usize;
    let mut rv1 = Vector::new(1, n as i32);
    svd_decompose_slice(a.as_mut_slice(), m, n, w.as_mut_slice(), v.as_mut_slice(), rv1.as_mut_slice())
}

/// SVD_Solve(u, w, v, b, x): x = V diag(1/w) U^T b, skipping zero singular values.
pub fn svd_solve_slice(u: &[f64], m: usize, n: usize, w: &[f64], v: &[f64], b: &[f64], x: &mut [f64]) {
    if (m, n) == (2, 2) {
        return svd_solve_sized(u, 2, 2, w, v, b, x, &mut [0.0; 2]);
    }
    svd_solve_sized(u, m, n, w, v, b, x, Vector::new(1, n as i32).as_mut_slice())
}

#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn svd_solve_sized(u: &[f64], m: usize, n: usize, w: &[f64], v: &[f64], b: &[f64], x: &mut [f64], tmp: &mut [f64]) {
    let (u, w, v, b, x) = (&u[..m * n], &w[..n], &v[..n * n], &b[..m], &mut x[..n]);
    for j in 0..n {
        let mut s = 0.0;
        if w[j] != 0.0 {
            for i in 0..m {
                s += u[i * n + j] * b[i];
            }
            s /= w[j];
        }
        tmp[j] = s;
    }
    for j in 0..n {
        let mut s = 0.0;
        for jj in 0..n {
            s += v[j * n + jj] * tmp[jj];
        }
        x[j] = s;
    }
}

/// Jacobi(a, d, v, nrot): eigenvalues (d, sorted descending) and eigenvectors (columns of v) of a symmetric
/// matrix; `a` is destroyed above the diagonal.
pub fn jacobi(a: &mut Matrix, d: &mut Vector, v: &mut Matrix, nrot: &mut i32) -> i32 {
    let n = a.row_number() as usize;
    let ni = n as i32;
    let a = a.as_mut_slice();
    let vv = v.as_mut_slice();
    let d = d.as_mut_slice();
    macro_rules! a {
        ($i:expr, $j:expr) => {
            at!(a, n, $i, $j)
        };
    }
    macro_rules! v {
        ($i:expr, $j:expr) => {
            at!(vv, n, $i, $j)
        };
    }
    macro_rules! d {
        ($i:expr) => {
            d[($i - 1) as usize]
        };
    }
    let mut b = Vector::new(1, ni);
    let mut z = Vector::new(1, ni);
    let b = b.as_mut_slice();
    let z = z.as_mut_slice();
    for ip in 1..=ni {
        for iq in 1..=ni {
            v!(ip, iq) = 0.0;
        }
        v!(ip, ip) = 1.0;
    }
    for ip in 1..=ni {
        d!(ip) = a!(ip, ip);
        b[(ip - 1) as usize] = d!(ip);
        z[(ip - 1) as usize] = 0.0;
    }
    *nrot = 0;
    let (mut g, mut h, mut t, mut theta, mut tau, mut s, mut c): (f64, f64, f64, f64, f64, f64, f64);
    for i in 1..=50 {
        let mut sm = 0.0;
        for ip in 1..ni {
            for iq in ip + 1..=ni {
                sm += a!(ip, iq).abs();
            }
        }
        if sm == 0.0 {
            eigen_sort(d, vv, n);
            return STATUS_OK;
        }
        let tresh = if i < 4 { 0.2 * sm / (ni * ni) as f64 } else { 0.0 };
        for ip in 1..ni {
            for iq in ip + 1..=ni {
                g = 100.0 * a!(ip, iq).abs();
                if i > 4 && d!(ip).abs() + g == d!(ip).abs() && d!(iq).abs() + g == d!(iq).abs() {
                    a!(ip, iq) = 0.0;
                } else if a!(ip, iq).abs() > tresh {
                    h = d!(iq) - d!(ip);
                    if h.abs() + g == h.abs() {
                        t = a!(ip, iq) / h;
                    } else {
                        theta = 0.5 * h / a!(ip, iq);
                        t = 1.0 / (theta.abs() + (1.0 + theta * theta).sqrt());
                        if theta < 0.0 {
                            t = -t;
                        }
                    }
                    c = 1.0 / (1.0 + t * t).sqrt();
                    s = t * c;
                    tau = s / (1.0 + c);
                    h = t * a!(ip, iq);
                    z[(ip - 1) as usize] -= h;
                    z[(iq - 1) as usize] += h;
                    d!(ip) -= h;
                    d!(iq) += h;
                    a!(ip, iq) = 0.0;
                    macro_rules! rotate {
                        ($m:ident, $i:expr, $j:expr, $k:expr, $l:expr) => {
                            g = $m!($i, $j);
                            h = $m!($k, $l);
                            $m!($i, $j) = g - s * (h + g * tau);
                            $m!($k, $l) = h + s * (g - h * tau);
                        };
                    }
                    for j in 1..ip {
                        rotate!(a, j, ip, j, iq);
                    }
                    for j in ip + 1..iq {
                        rotate!(a, ip, j, j, iq);
                    }
                    for j in iq + 1..=ni {
                        rotate!(a, ip, j, iq, j);
                    }
                    for j in 1..=ni {
                        rotate!(v, j, ip, j, iq);
                    }
                    *nrot += 1;
                }
            }
        }
        for ip in 0..n {
            b[ip] += z[ip];
            d[ip] = b[ip];
            z[ip] = 0.0;
        }
    }
    eigen_sort(d, vv, n);
    STATUS_NO_CONVERGENCE
}

/// EigenSort: descending selection sort of d, swapping the columns of v.
fn eigen_sort(d: &mut [f64], v: &mut [f64], n: usize) {
    let ni = n as i32;
    for i in 1..ni {
        let mut k = i;
        let mut p = d[(i - 1) as usize];
        for j in i + 1..=ni {
            if d[(j - 1) as usize] >= p {
                k = j;
                p = d[(j - 1) as usize];
            }
        }
        if k != i {
            d[(k - 1) as usize] = d[(i - 1) as usize];
            d[(i - 1) as usize] = p;
            for j in 1..=ni {
                let t = at!(v, n, j, i);
                at!(v, n, j, i) = at!(v, n, j, k);
                at!(v, n, j, k) = t;
            }
        }
    }
}

/// DACTCL_Decompose(a, indx, MinPivot): skyline (profile) LDL^T of a symmetric matrix stored by columns.
pub fn dactcl_decompose(a: &mut Vector, indx: &IntegerVector, min_pivot: f64) -> i32 {
    let neq = indx.length();
    let a = a.as_mut_slice();
    let indx = indx.as_slice();
    macro_rules! a {
        ($i:expr) => {
            a[($i - 1) as usize]
        };
    }
    macro_rules! ix {
        ($i:expr) => {
            indx[($i - 1) as usize]
        };
    }
    let mut jr = 0;
    for j in 1..=neq {
        let mut diag = false;
        let jd = ix!(j);
        let jh = jd - jr;
        let is = j - jh + 2;
        if jh - 2 == 0 {
            diag = true;
        }
        if jh - 2 > 0 {
            let ie = j - 1;
            let mut k = jr + 2;
            let mut id = ix!(is - 1);
            for i in is..=ie {
                let ir = id;
                id = ix!(i);
                let mut ih = id - ir - 1;
                let mh = i - is + 1;
                if ih > mh {
                    ih = mh;
                }
                if ih > 0 {
                    let mut dot = 0.0;
                    let idot1 = k - ih - 1;
                    let idot2 = id - ih - 1;
                    for idot in 1..=ih {
                        dot += a!(idot1 + idot) * a!(idot2 + idot);
                    }
                    a!(k) -= dot;
                }
                k += 1;
            }
            diag = true;
        }
        if diag {
            let ir = jr + 1;
            let ie = jd - 1;
            let k = j - jd;
            for i in ir..=ie {
                let id = ix!(k + i);
                let mut aa = a!(id);
                if aa < 0.0 {
                    aa = -aa;
                }
                if aa <= min_pivot {
                    return STATUS_SINGULAR_MATRIX;
                }
                let d = a!(i);
                a!(i) = d / a!(id);
                a!(jd) -= d * a!(i);
            }
        }
        jr = jd;
    }
    STATUS_OK
}

/// DACTCL_Solve(a, b, indx, MinPivot)
pub fn dactcl_solve(a: &Vector, b: &mut Vector, indx: &IntegerVector, min_pivot: f64) -> i32 {
    let neq = indx.length();
    let a = a.as_slice();
    let b = b.as_mut_slice();
    let indx = indx.as_slice();
    macro_rules! a {
        ($i:expr) => {
            a[($i - 1) as usize]
        };
    }
    macro_rules! b {
        ($i:expr) => {
            b[($i - 1) as usize]
        };
    }
    macro_rules! ix {
        ($i:expr) => {
            indx[($i - 1) as usize]
        };
    }
    let mut jr = 0;
    for j in 1..=neq {
        let jd = ix!(j);
        let jh = jd - jr;
        let is = j - jh + 2;
        let mut dot = 0.0;
        let idot1 = jr;
        let idot2 = is - 2;
        let jh1 = jh - 1;
        for idot in 1..=jh1 {
            dot += a!(idot1 + idot) * b!(idot2 + idot);
        }
        b!(j) -= dot;
        jr = jd;
    }
    for i in 1..=neq {
        let id = ix!(i);
        let mut aa = a!(id);
        if aa < 0.0 {
            aa = -aa;
        }
        if aa <= min_pivot {
            return STATUS_SINGULAR_MATRIX;
        }
        b!(i) /= a!(id);
    }
    let mut jd = ix!(neq);
    let mut j = neq - 1;
    while j > 0 {
        let d = b!(j + 1);
        let jr = ix!(j);
        if jd - jr > 1 {
            let is = j - jd + jr + 2;
            let k = jr - is + 1;
            for i in is..=j {
                b!(i) -= a!(i + k) * d;
            }
        }
        jd = jr;
        j -= 1;
    }
    STATUS_OK
}
