//! math_EigenValuesSearcher (OCCT 8.0.2 `math_EigenValuesSearcher.cxx`): eigenvalues and eigenvectors of a
//! symmetric tridiagonal matrix by the implicit QL algorithm with Wilkinson shifts.

use crate::vector::Vector;

const MAX_ITERATIONS: i32 = 30;

#[derive(Clone, Debug)]
pub struct EigenValuesSearcher {
    done: bool,
    n: usize,
    values: Vec<f64>,
    /// n x n row-major; column k is the k-th eigenvector.
    vectors: Vec<f64>,
}

impl EigenValuesSearcher {
    /// `diagonal` and `subdiagonal` have the same length n; `subdiagonal[0]` is unused (OCCT's
    /// theSubdiagonal(Lower) is shifted away).
    pub fn new(diagonal: &[f64], subdiagonal: &[f64]) -> EigenValuesSearcher {
        let n = diagonal.len();
        let mut s = EigenValuesSearcher { done: false, n, values: vec![0.0; n], vectors: vec![0.0; n * n] };
        if subdiagonal.len() != n {
            return s;
        }
        // Working arrays, 1-based like OCCT's (index 0 unused).
        let mut d = Vec::with_capacity(n + 1);
        d.push(0.0);
        d.extend_from_slice(diagonal);
        let mut e = Vec::with_capacity(n + 1);
        e.push(0.0);
        e.extend_from_slice(subdiagonal);
        for i in 2..=n {
            e[i - 1] = e[i];
        }
        if n > 0 {
            e[n] = 0.0;
        }
        for r in 0..n {
            s.vectors[r * n + r] = 1.0;
        }
        let converged = if n != 1 { ql(&mut d, &mut e, &mut s.vectors, n) } else { true };
        if converged {
            s.values.copy_from_slice(&d[1..]);
        }
        s.done = converged;
        s
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn dimension(&self) -> i32 {
        self.n as i32
    }
    /// EigenValue(i), 1-based.
    pub fn eigen_value(&self, i: i32) -> f64 {
        self.values[(i - 1) as usize]
    }
    /// EigenVector(i), 1-based; a vector with bounds 1..n.
    pub fn eigen_vector(&self, i: i32) -> Vector {
        let n = self.n;
        let mut v = Vector::new(1, n as i32);
        for r in 0..n {
            v.as_mut_slice()[r] = self.vectors[r * n + (i - 1) as usize];
        }
        v
    }
}

#[inline(always)]
fn hypot_len(x: f64, y: f64) -> f64 {
    (x * x + y * y).sqrt()
}

fn ql(d: &mut [f64], e: &mut [f64], z: &mut [f64], n: usize) -> bool {
    macro_rules! z {
        ($r:expr, $c:expr) => {
            z[($r - 1) * n + ($c - 1)]
        };
    }
    for start in 1..=n {
        let mut iter = 0;
        loop {
            // findSubmatrixEnd
            let mut end = start;
            while end < n {
                let dd = d[end].abs() + d[end + 1].abs();
                if e[end].abs() + dd == dd {
                    break;
                }
                end += 1;
            }
            if end == start {
                break;
            }
            if iter == MAX_ITERATIONS {
                return false;
            }
            iter += 1;
            // computeWilkinsonShift
            let mut g = (d[start + 1] - d[start]) / (2.0 * e[start]);
            let r = hypot_len(1.0, g);
            g = if g < 0.0 {
                d[end] - d[start] + e[start] / (g - r)
            } else {
                d[end] - d[start] + e[start] / (g + r)
            };
            // performQLStep
            let mut s = 1.0f64;
            let mut c = 1.0f64;
            let mut p = 0.0f64;
            let mut shift = g;
            let mut radius = 0.0f64;
            let mut i = end as isize - 1;
            while i >= start as isize {
                let iu = i as usize;
                let f = s * e[iu];
                let b = c * e[iu];
                radius = hypot_len(f, shift);
                e[iu + 1] = radius;
                if radius == 0.0 {
                    d[iu + 1] -= p;
                    e[end] = 0.0;
                    break;
                }
                s = f / radius;
                c = shift / radius;
                shift = d[iu + 1] - p;
                let rt = (d[iu] - shift) * s + 2.0 * c * b;
                p = s * rt;
                d[iu + 1] = shift + p;
                shift = c * rt - b;
                for k in 1..=n {
                    let t = z!(k, iu + 1);
                    z!(k, iu + 1) = s * z!(k, iu) + c * t;
                    z!(k, iu) = c * z!(k, iu) - s * t;
                }
                i -= 1;
            }
            if radius == 0.0 && i >= 1 {
                continue;
            }
            d[start] -= p;
            e[start] = shift;
            e[end] = 0.0;
        }
    }
    true
}
