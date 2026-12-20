//! The parts of CSLib (TKMath/CSLib/CSLib.cxx, CSLib_NormalPolyDef.cxx) that Geom_OffsetSurfaceUtils uses: the
//! surface normal at regular and singular points and the derivatives of the normalised normal.

use occt_bspl::plib::bin;
use occt_gp::{precision, sin_cos, Dir, Vec3};
use occt_math::{Function, FunctionRoots, FunctionWithDerivative};

/// A 2D array of vectors indexed from 0 (NCollection_Array2<gp_Vec> with lower bounds 0); entries start at zero
/// like gp_Vec's default constructor.
#[derive(Clone, Debug)]
pub(crate) struct VecArray2 {
    rows: usize,
    cols: usize,
    data: Vec<Vec3>,
}

#[allow(dead_code)]
impl VecArray2 {
    /// Rows 0..=upper_row, columns 0..=upper_col.
    pub(crate) fn new(upper_row: usize, upper_col: usize) -> VecArray2 {
        let (rows, cols) = (upper_row + 1, upper_col + 1);
        VecArray2 { rows, cols, data: vec![Vec3::new(0.0, 0.0, 0.0); rows * cols] }
    }
    #[inline]
    pub(crate) fn upper_row(&self) -> usize {
        self.rows - 1
    }
    #[inline]
    pub(crate) fn upper_col(&self) -> usize {
        self.cols - 1
    }
    #[inline]
    pub(crate) fn get(&self, i: usize, j: usize) -> Vec3 {
        assert!(i < self.rows && j < self.cols, "NCollection_Array2 index out of range");
        self.data[i * self.cols + j]
    }
    #[inline]
    pub(crate) fn set(&mut self, i: usize, j: usize, v: Vec3) {
        assert!(i < self.rows && j < self.cols, "NCollection_Array2 index out of range");
        self.data[i * self.cols + j] = v;
    }
}

/// CSLib_NormalStatus.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum NormalStatus {
    Singular,
    Defined,
    InfinityOfSolutions,
}

/// gp_Vec::Normalized as compiled into release OCCT (no zero-magnitude check; callers only pass non-null vectors).
#[inline]
fn normalized(v: Vec3) -> Vec3 {
    let d = v.magnitude();
    Vec3::new(v.x() / d, v.y() / d, v.z() / d)
}

/// gp_Dir(gp_Vec) for a vector known to be non-null.
#[inline]
fn dir_of(v: Vec3) -> Dir {
    Dir::from_vec(v).unwrap_or_else(|_| Dir::from_xyz_unchecked(v.xyz()))
}

/// CSLib::Normal(D1U, D1V, MagTol, Status, Normal).
pub(crate) fn normal_d1(d1u: &Vec3, d1v: &Vec3, mag_tol: f64) -> (NormalStatus, Option<Dir>) {
    let d1u_mag = d1u.magnitude();
    let d1v_mag = d1v.magnitude();
    let n_mag = d1u.crossed(d1v).magnitude();
    if n_mag <= mag_tol || d1u_mag <= mag_tol || d1v_mag <= mag_tol {
        (NormalStatus::Singular, None)
    } else {
        let du = dir_of(*d1u);
        let dv = dir_of(*d1v);
        let n = du.crossed(&dv).unwrap_or_else(|_| Dir::from_xyz_unchecked(du.xyz().crossed(dv.xyz())));
        (NormalStatus::Defined, Some(n))
    }
}

/// CSLib_NormalPolyDef: sum_i Bin(k0, i) cos^i sin^(k0-i) li(i). OCCT's binary computes sin and cos with sincos.
struct NormalPolyDef {
    k0: i32,
    li: Vec<f64>,
}

impl Function for NormalPolyDef {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        *f = 0.0;
        let (s, c) = sin_cos(x);
        if c.abs() <= f64::MIN_POSITIVE || s.abs() <= f64::MIN_POSITIVE {
            return true;
        }
        for i in 0..=self.k0 {
            *f += bin(self.k0, i) * c.powf(i as f64) * s.powf((self.k0 - i) as f64) * self.li[i as usize];
        }
        true
    }
}

impl FunctionWithDerivative for NormalPolyDef {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        *d = 0.0;
        let (s, c) = sin_cos(x);
        if c.abs() <= f64::MIN_POSITIVE || s.abs() <= f64::MIN_POSITIVE {
            return true;
        }
        let k0 = self.k0;
        for i in 0..=k0 {
            *d += bin(k0, i)
                * c.powf((i - 1) as f64)
                * s.powf((k0 - i - 1) as f64)
                * (k0 as f64 * c * c - i as f64)
                * self.li[i as usize];
        }
        true
    }
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        *f = 0.0;
        *d = 0.0;
        let (s, c) = sin_cos(x);
        if c.abs() <= f64::MIN_POSITIVE || s.abs() <= f64::MIN_POSITIVE {
            return true;
        }
        let k0 = self.k0;
        for i in 0..=k0 {
            let b = bin(k0, i);
            let l = self.li[i as usize];
            *f += b * c.powf(i as f64) * s.powf((k0 - i) as f64) * l;
            *d += b * c.powf((i - 1) as f64) * s.powf((k0 - i - 1) as f64) * (k0 as f64 * c * c - i as f64) * l;
        }
        true
    }
}

const PARALLEL_ANGULAR_TOL: f64 = 1e-6;
const MAX_ROOT_ITERATIONS: i32 = 200;
const ROOT_FINDING_TOL: f64 = 1e-5;

/// CSLib::Normal(MaxOrder, DerNUV, SinTol, U, V, Umin, Umax, Vmin, Vmax, Status, Normal, OrderU, OrderV).
#[allow(clippy::too_many_arguments)]
pub(crate) fn normal_singular(
    max_order: i32,
    der_nuv: &VecArray2,
    sin_tol: f64,
    u: f64,
    v: f64,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
) -> (NormalStatus, Option<Dir>, i32, i32) {
    let mut order: i32 = -1;
    let mut found_u: i32 = 0;
    let mut found = false;
    let mut d = Vec3::new(0.0, 0.0, 0.0);
    while !found && order < max_order {
        order += 1;
        found_u = order;
        while found_u >= 0 && !found {
            let vi = order - found_u;
            d = der_nuv.get(found_u as usize, vi as usize);
            found = d.magnitude() >= sin_tol;
            found_u -= 1;
        }
    }
    let order_u = found_u + 1;
    let order_v = order - order_u;
    if !found {
        return (NormalStatus::Singular, None, order_u, order_v);
    }
    if order == 0 {
        return (NormalStatus::Defined, Some(dir_of(normalized(d))), order_u, order_v);
    }
    let vk0 = der_nuv.get(order_u as usize, order_v as usize);
    let mut ratio = vec![0.0f64; order as usize + 1];
    let mut ri = 0i32;
    let mut is_defined = false;
    while ri <= order && !is_defined {
        let dv = der_nuv.get(ri as usize, (order - ri) as usize);
        if dv.magnitude() <= sin_tol {
            ratio[ri as usize] = 0.0;
        } else if dv.is_parallel(&vk0, PARALLEL_ANGULAR_TOL).unwrap_or(false) {
            let mut r = dv.magnitude() / vk0.magnitude();
            if dv.is_opposite(&vk0, PARALLEL_ANGULAR_TOL).unwrap_or(false) {
                r = -r;
            }
            ratio[ri as usize] = r;
        } else {
            is_defined = true;
        }
        ri += 1;
    }
    if is_defined {
        return (NormalStatus::Defined, Some(dir_of(normalized(d))), order_u, order_v);
    }
    use std::f64::consts::PI;
    let mut inf = -PI;
    let mut sup = PI;
    let pc = precision::p_confusion();
    let is_fu = (u - umin).abs() < pc;
    let is_lu = (u - umax).abs() < pc;
    let is_fv = (v - vmin).abs() < pc;
    let is_lv = (v - vmax).abs() < pc;
    if is_lu {
        inf = PI / 2.0;
        sup = 3.0 * PI / 2.0;
        if is_lv {
            inf = PI;
        }
        if is_fv {
            sup = PI;
        }
    } else if is_fu {
        sup = PI / 2.0;
        inf = -PI / 2.0;
        if is_lv {
            sup = 0.0;
        }
        if is_fv {
            inf = 0.0;
        }
    } else if is_lv {
        inf = -PI;
        sup = 0.0;
    } else if is_fv {
        inf = 0.0;
        sup = PI;
    }
    let mut changes_sign = false;
    let mut vprec = 0.0;
    let mut vsuiv = 0.0;
    let mut poly = NormalPolyDef { k0: order, li: ratio };
    let roots = FunctionRoots::new(
        &mut poly,
        inf,
        sup,
        MAX_ROOT_ITERATIONS,
        ROOT_FINDING_TOL,
        precision::confusion(),
        precision::confusion(),
        0.0,
    );
    let nb = if roots.is_done() { roots.nb_solutions().unwrap_or(0) } else { 0 };
    if nb > 0 {
        let mut sol = Vec::with_capacity(nb as usize + 2);
        sol.push(inf);
        let mut inner: Vec<f64> = (1..=nb).map(|k| roots.value(k).unwrap()).collect();
        inner.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        sol.extend(inner);
        sol.push(sup);
        let mut first = 0;
        for k in 0..=nb as usize {
            if (sol[k + 1] - sol[k]).abs() > pc {
                poly.value((sol[k] + sol[k + 1]) / 2.0, &mut vsuiv);
                if first == 0 {
                    first = k;
                    changes_sign = false;
                    vprec = vsuiv;
                } else {
                    changes_sign = changes_sign || (vprec * vsuiv) < 0.0;
                    vprec = vsuiv;
                }
            }
        }
    } else {
        changes_sign = false;
        poly.value(inf, &mut vsuiv);
    }
    if changes_sign {
        (NormalStatus::InfinityOfSolutions, None, order_u, order_v)
    } else {
        let sign = if vsuiv > 0.0 { 1.0 } else { -1.0 };
        (NormalStatus::Defined, Some(dir_of(normalized(vk0) * sign)), order_u, order_v)
    }
}

/// CSLib::DNNUV(Nu, Nv, DerSurf): the (Nu, Nv) derivative of D1U ^ D1V.
pub(crate) fn dnnuv(nu: usize, nv: usize, der_surf: &VecArray2) -> Vec3 {
    let mut r = Vec3::new(0.0, 0.0, 0.0);
    for i in 0..=nu {
        for j in 0..=nv {
            let vg = der_surf.get(i + 1, j);
            let vd = der_surf.get(nu - i, nv + 1 - j);
            let c = vg.crossed(&vd);
            let b = bin(nu as i32, i as i32) * bin(nv as i32, j as i32);
            r += b * c;
        }
    }
    r
}

/// CSLib::DNNormal: the (Nu, Nv) derivative of the normalised normal, from the derivatives of the non-normalised
/// one; (iduref, idvref) is the first non-null derivative found by [`normal_singular`].
pub(crate) fn dnnormal(nu: usize, nv: usize, der_nuv: &VecArray2, iduref: usize, idvref: usize) -> Vec3 {
    let k = nu + nv;
    let n = k + 1;
    let mut vn = vec![Vec3::new(0.0, 0.0, 0.0); n * n];
    let mut tscal = vec![0.0f64; n * n];
    let mut tnorm = vec![0.0f64; n * n];
    let at = |i: usize, j: usize| i * n + j;
    let b = |a: usize, c: usize| bin(a as i32, c as i32);
    let d0 = der_nuv.get(iduref, idvref);
    vn[at(0, 0)] = normalized(d0);
    tnorm[at(0, 0)] = d0.dot(&vn[at(0, 0)]);
    tscal[at(0, 0)] = 0.0;
    for m in 1..=k {
        for p in 0..=m {
            let q = m - p;
            if p > nu || q > nv {
                continue;
            }
            let mut scal = 0.0;
            if p > q {
                for j in 1..=q {
                    scal -= b(q, j) * vn[at(0, j)].dot(&vn[at(p, q - j)]);
                }
                for j in 0..q {
                    scal -= b(q, j) * vn[at(p, j)].dot(&vn[at(0, q - j)]);
                }
                for i in 1..p {
                    for j in 0..=q {
                        scal -= b(p, i) * b(q, j) * vn[at(i, j)].dot(&vn[at(p - i, q - j)]);
                    }
                }
            } else {
                for i in 1..=p {
                    scal -= b(p, i) * vn[at(i, 0)].dot(&vn[at(p - i, q)]);
                }
                for i in 0..p {
                    scal -= b(p, i) * vn[at(i, q)].dot(&vn[at(p - i, 0)]);
                }
                for i in 0..=p {
                    for j in 1..q {
                        scal -= b(p, i) * b(q, j) * vn[at(i, j)].dot(&vn[at(p - i, q - j)]);
                    }
                }
            }
            tscal[at(p, q)] = scal / 2.0;
            let mut dnorm = der_nuv.get(p + iduref, q + idvref).dot(&vn[at(0, 0)]);
            for j in 0..q {
                dnorm -= b(q + idvref, j + idvref) * tnorm[at(p, j)] * tscal[at(0, q - j)];
            }
            for i in 0..p {
                for j in 0..=q {
                    dnorm -= b(p + iduref, i + iduref) * b(q + idvref, j + idvref) * tnorm[at(i, j)] * tscal[at(p - i, q - j)];
                }
            }
            tnorm[at(p, q)] = dnorm;
            let mut dn = der_nuv.get(p + iduref, q + idvref);
            for j in 1..=q {
                dn.subtract(&((b(p + iduref, iduref) * b(q + idvref, j + idvref) * tnorm[at(0, j)]) * vn[at(p, q - j)]));
            }
            for i in 1..=p {
                for j in 0..=q {
                    dn.subtract(
                        &((b(p + iduref, i + iduref) * b(q + idvref, j + idvref) * tnorm[at(i, j)]) * vn[at(p - i, q - j)]),
                    );
                }
            }
            dn.divide(b(p + iduref, iduref) * b(q + idvref, idvref) * tnorm[at(0, 0)]);
            vn[at(p, q)] = dn;
        }
    }
    vn[at(nu, nv)]
}
