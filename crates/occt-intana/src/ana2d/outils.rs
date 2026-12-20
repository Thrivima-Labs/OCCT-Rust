//! IntAna2d_Outils (IntAna2d_Outils.hxx/.cxx): the guarded polynomial solver MyDirectPolynomialRoots, removal of
//! coincident points and the change of frame back to absolute coordinates.

use super::int_point::IntPoint;
use crate::util::epsilon;
use occt_gp::precision::{REAL_EPSILON, REAL_LAST};
use occt_gp::Ax2d;
use occt_math::poly::DirectPolynomialRoots;

/// std::min (returns the first argument unless the second is smaller; NaN-propagation as in C++).
#[inline]
pub(crate) fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// std::max (returns the first argument unless it is smaller than the second).
#[inline]
pub(crate) fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// MyDirectPolynomialRoots: math_DirectPolynomialRoots with a safety net. When the roots of the full quartic do not
/// satisfy it well, the roots of the truncated polynomials (A4..A1, A3..A0, and A3 x^2 + A2 x + A1, as OCCT writes
/// it) are added and the best ones (smallest residual) kept.
#[derive(Clone, Copy, Debug)]
pub struct MyDirectPolynomialRoots {
    sol: [f64; 16],
    val: [f64; 16],
    nbsol: i32,
    same: bool,
}

impl MyDirectPolynomialRoots {
    /// MyDirectPolynomialRoots(A4, A3, A2, A1, A0)
    pub fn quartic(a4: f64, a3: f64, a2: f64, a1: f64, a0: f64) -> Self {
        let mut s = MyDirectPolynomialRoots { sol: [REAL_LAST; 16], val: [REAL_LAST; 16], nbsol: 0, same: false };
        let an_aa = [a0.abs(), a1.abs(), a2.abs(), a3.abs(), a4.abs()];
        if (an_aa[0] + an_aa[1] + an_aa[2] + an_aa[3] + an_aa[4]) < epsilon(10000.0) {
            s.same = true;
            return s;
        }
        let poly = |x: f64| a0 + x * (a1 + x * (a2 + x * (a3 + x * a4)));
        let tol = epsilon(100.0);
        let full = DirectPolynomialRoots::quartic(a4, a3, a2, a1, a0);
        let mut pb_possible = false;
        let mut nbsol_poly_complet = 0;
        if full.is_done() {
            let nbp = full.nb_solutions();
            nbsol_poly_complet = nbp;
            for &x in full.roots() {
                let n = s.nbsol as usize;
                s.val[n] = poly(x);
                s.sol[n] = x;
                if s.val[n] > tol || s.val[n] < -tol {
                    pb_possible = true;
                }
                s.nbsol += 1;
            }
            if nbp & 1 != 0 {
                pb_possible = true;
            }
        } else {
            pb_possible = true;
        }
        if pb_possible {
            let mut an_a_min = REAL_LAST;
            let mut an_a_max = -1.0;
            let mut an_eps = REAL_EPSILON;
            for aa in an_aa {
                an_a_min = cmin(an_a_min, cmax(aa, an_eps));
                an_a_max = cmax(an_a_max, cmax(aa, an_eps));
            }
            an_eps = cmin(1.0e-4, epsilon(1000. * an_a_max / an_a_min));
            let add_roots = |s: &mut Self, r: &DirectPolynomialRoots| {
                if !r.is_done() {
                    return;
                }
                for &x in r.roots() {
                    let mut add = true;
                    for j in 0..s.nbsol as usize {
                        let t = s.sol[j] - x;
                        if t.abs() < an_eps {
                            add = false;
                        }
                    }
                    if add {
                        let n = s.nbsol as usize;
                        s.val[n] = poly(x);
                        s.sol[n] = x;
                        s.nbsol += 1;
                    }
                }
            };
            add_roots(&mut s, &DirectPolynomialRoots::cubic(a4, a3, a2, a1));
            add_roots(&mut s, &DirectPolynomialRoots::cubic(a3, a2, a1, a0));
            // OCCT's "MATH_A210" is built from (A3, A2, A1).
            add_roots(&mut s, &DirectPolynomialRoots::quadratic(a3, a2, a1));
            // Bubble sort by increasing |val|.
            loop {
                let mut tri_ok = true;
                for i in 1..s.nbsol as usize {
                    if s.val[i].abs() < s.val[i - 1].abs() {
                        s.val.swap(i, i - 1);
                        s.sol.swap(i, i - 1);
                        tri_ok = false;
                    }
                }
                if tri_ok {
                    break;
                }
            }
            // Keep at least as many as the full polynomial has, plus any with a tiny residual.
            let mut n = 0usize;
            while n < 16 && ((n as i32) < nbsol_poly_complet || s.val[n].abs() < epsilon(10000.0)) {
                n += 1;
            }
            s.nbsol = n as i32;
        }
        if s.nbsol == 0 {
            s.nbsol = -1;
        }
        if s.nbsol > 4 {
            s.same = true;
            s.nbsol = 0;
        }
        s
    }

    /// MyDirectPolynomialRoots(A2, A1, A0)
    pub fn quadratic(a2: f64, a1: f64, a0: f64) -> Self {
        let mut s = MyDirectPolynomialRoots { sol: [REAL_LAST; 16], val: [REAL_LAST; 16], nbsol: 0, same: false };
        if (a2.abs() + a1.abs() + a0.abs()) < epsilon(10000.0) {
            s.same = true;
            return s;
        }
        let r = DirectPolynomialRoots::quadratic(a2, a1, a0);
        if r.is_done() {
            for &x in r.roots() {
                let n = s.nbsol as usize;
                s.val[n] = a0 + x * (a1 + x * a2);
                s.sol[n] = x;
                s.nbsol += 1;
            }
        } else {
            s.nbsol = -1;
        }
        s
    }

    #[inline]
    pub fn nb_solutions(&self) -> i32 {
        self.nbsol
    }
    /// Value(i), 1-based (no check, as in OCCT).
    #[inline]
    pub fn value(&self, i: i32) -> f64 {
        self.sol[(i - 1) as usize]
    }
    #[inline]
    pub fn is_done(&self) -> bool {
        self.nbsol > -1
    }
    #[inline]
    pub fn infinite_roots(&self) -> bool {
        self.same
    }
}

/// Points_Confondus
#[inline]
pub(crate) fn points_confondus(x1: f64, y1: f64, x2: f64, y2: f64) -> bool {
    (x1 - x2).abs() < epsilon(x1) && (y1 - y2).abs() < epsilon(y1)
}

/// Traitement_Points_Confondus: drops a point equal to an earlier one and shifts the rest down. The shifted points
/// are re-set with the 3-argument SetValue, so they become "implicit" (OCCT's behaviour, kept).
pub(crate) fn traitement_points_confondus(nb_pts: &mut i32, pts: &mut [IntPoint; 4]) {
    let mut i = *nb_pts;
    while i > 1 {
        let mut non_egalite = true;
        let mut j = i - 1;
        while j > 0 && non_egalite {
            let (pi, pj) = (*pts[(i - 1) as usize].value(), *pts[(j - 1) as usize].value());
            if points_confondus(pi.x(), pi.y(), pj.x(), pj.y()) {
                non_egalite = false;
                for k in i..*nb_pts {
                    let pk = pts[k as usize];
                    let (xk, yk, uk) = (pk.value().x(), pk.value().y(), pk.param_on_first());
                    pts[(k - 1) as usize].set_value_implicit(xk, yk, uk);
                }
                *nb_pts -= 1;
            }
            j -= 1;
        }
        i -= 1;
    }
}

/// Coord_Ancien_Repere: (x1, y1) given in the frame of `dir1` back to absolute coordinates.
#[inline]
pub(crate) fn coord_ancien_repere(x1: &mut f64, y1: &mut f64, dir1: &Ax2d) {
    let (t11, t21) = dir1.direction().coord();
    let (t13, t23) = dir1.location().coord();
    let t22 = t11;
    let t12 = -t21;
    let x0 = t11 * *x1 + t12 * *y1 + t13;
    let y0 = t21 * *x1 + t22 * *y1 + t23;
    *x1 = x0;
    *y1 = y0;
}
