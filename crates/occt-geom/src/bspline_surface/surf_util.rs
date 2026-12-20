//! Private ports of the BSplSLib / PLib helpers that occt-bspl does not export (BSplSLib::Iso, BSplSLib::Reverse,
//! PLib::UTrimming/VTrimming/CoefficientsPoles on 2D arrays) plus the static `Rational` of Geom_BSplineSurface.cxx /
//! Geom_BezierSurface.cxx. Grids are row-major `nb_u x nb_v` (row = U index), as OCCT's Array2(1..NbU, 1..NbV).

use occt_bspl::{bsplclib as cl, epsilon, plib};
use occt_gp::{Pnt, XYZ};

/// The static `Rational(Weights, Urational, Vrational)` of Geom_BSplineSurface.cxx / Geom_BezierSurface.cxx.
pub(crate) fn rational(w: &[f64], nb_v: usize) -> (bool, bool) {
    let nb_u = w.len() / nb_v;
    let at = |i: usize, j: usize| w[i * nb_v + j];
    let mut vrat = false;
    let mut j = 0;
    while !vrat && j < nb_v {
        let mut i = 0;
        while !vrat && i + 1 < nb_u {
            vrat = (at(i, j) - at(i + 1, j)).abs() > epsilon(at(i, j).abs());
            i += 1;
        }
        j += 1;
    }
    let mut urat = false;
    let mut i = 0;
    while !urat && i < nb_u {
        let mut j = 0;
        while !urat && j + 1 < nb_v {
            urat = (at(i, j) - at(i, j + 1)).abs() > epsilon(at(i, j).abs());
            j += 1;
        }
        i += 1;
    }
    (urat, vrat)
}

/// BSplSLib::Iso: the poles (and weights) of the iso curve at `param` (`is_u`: U fixed, the curve runs along V).
/// `knots` are flat knots when `mults` is `None`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn iso(
    param: f64,
    is_u: bool,
    poles: &[Pnt],
    nb_v: usize,
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: Option<&[i32]>,
    degree: i32,
    periodic: bool,
) -> (Vec<Pnt>, Vec<f64>) {
    let nb_u = poles.len() / nb_v;
    let rational = weights.is_some();
    let dim = if rational { 4 } else { 3 };
    let (mut index, u) = cl::locate_parameter(degree, knots, mults, param, periodic, 0);
    let mut lk = vec![0.0; (2 * degree) as usize];
    cl::build_knots(degree, index, periodic, knots, mults, &mut lk);
    match mults {
        None => index -= 1 + degree,
        Some(m) => index = cl::pole_index(degree, index, periodic, m),
    }
    // f1..l1: the direction of `param`; f2..l2 the curve's direction (1-based).
    let (l1, l2) = if is_u { (nb_u as i32, nb_v as i32) } else { (nb_v as i32, nb_u as i32) };
    let n2 = l2 as usize;
    let mut lp = vec![0.0; (degree as usize + 1) * n2 * dim];
    let mut o = 0;
    index += 1;
    for _ in 0..=degree {
        for j in 1..=l2 {
            let k = if is_u { (index - 1) as usize * nb_v + (j - 1) as usize } else { (j - 1) as usize * nb_v + (index - 1) as usize };
            let p = poles[k];
            if let Some(w) = weights {
                let wv = w[k];
                lp[o + 3] = wv;
                lp[o] = p.x() * wv;
                lp[o + 1] = p.y() * wv;
                lp[o + 2] = p.z() * wv;
            } else {
                lp[o] = p.x();
                lp[o + 1] = p.y();
                lp[o + 2] = p.z();
            }
            o += dim;
        }
        index += 1;
        if index > l1 {
            index = 1;
        }
    }
    cl::eval(u, degree, &lk, n2 * dim, &mut lp);
    let mut cp = Vec::with_capacity(n2);
    let mut cw = Vec::with_capacity(n2);
    for i in 0..n2 {
        let q = &lp[i * dim..];
        if rational {
            let w = q[3];
            cw.push(w);
            cp.push(Pnt::new(q[0] / w, q[1] / w, q[2] / w));
        } else {
            cw.push(1.0);
            cp.push(Pnt::new(q[0], q[1], q[2]));
        }
    }
    (cp, cw)
}

/// BSplSLib::Reverse(Array2, Last, UDirection) for any element type.
pub(crate) fn reverse<T: Copy>(a: &mut [T], nb_v: usize, last: i32, udir: bool) {
    let nb_u = a.len() / nb_v;
    let old = a.to_vec();
    if udir {
        let n = nb_u as i32;
        let l = 1 + (last - 1) % n;
        for i in 1..=n {
            let t = if i <= l { l - i } else { l + n - i };
            for j in 0..nb_v {
                a[t as usize * nb_v + j] = old[(i - 1) as usize * nb_v + j];
            }
        }
    } else {
        let n = nb_v as i32;
        let l = 1 + (last - 1) % n;
        for j in 1..=n {
            let t = if j <= l { l - j } else { l + n - j };
            for i in 0..nb_u {
                a[i * nb_v + t as usize] = old[i * nb_v + (j - 1) as usize];
            }
        }
    }
}

/// PLib::Trimming on an array of points (through PLib::SetPoles / GetPoles with dimension 3).
fn trimming_pnts(u1: f64, u2: f64, c: &mut [XYZ], w: Option<&mut [f64]>) {
    let mut t: Vec<f64> = c.iter().flat_map(|p| [p.x, p.y, p.z]).collect();
    // The weight count always matches here, so PLib::Trimming cannot fail.
    let _ = plib::trimming(u1, u2, 3, &mut t, w);
    for (i, p) in c.iter_mut().enumerate() {
        *p = XYZ::new(t[3 * i], t[3 * i + 1], t[3 * i + 2]);
    }
}

/// PLib::UTrimming: trims every column (the U direction) of a row-major `nr x nc` coefficient grid.
pub(crate) fn u_trimming(u1: f64, u2: f64, c: &mut [XYZ], nc: usize, mut w: Option<&mut [f64]>) {
    let nr = c.len() / nc;
    for icol in 0..nc {
        let mut tp: Vec<XYZ> = (0..nr).map(|r| c[r * nc + icol]).collect();
        let mut tw: Vec<f64> = match w.as_deref() {
            Some(w) => (0..nr).map(|r| w[r * nc + icol]).collect(),
            None => Vec::new(),
        };
        trimming_pnts(u1, u2, &mut tp, if w.is_some() { Some(&mut tw) } else { None });
        for r in 0..nr {
            c[r * nc + icol] = tp[r];
            if let Some(w) = w.as_deref_mut() {
                w[r * nc + icol] = tw[r];
            }
        }
    }
}

/// PLib::VTrimming: trims every row (the V direction).
pub(crate) fn v_trimming(v1: f64, v2: f64, c: &mut [XYZ], nc: usize, mut w: Option<&mut [f64]>) {
    let nr = c.len() / nc;
    for irow in 0..nr {
        let mut tp: Vec<XYZ> = c[irow * nc..(irow + 1) * nc].to_vec();
        let mut tw: Vec<f64> = match w.as_deref() {
            Some(w) => w[irow * nc..(irow + 1) * nc].to_vec(),
            None => Vec::new(),
        };
        trimming_pnts(v1, v2, &mut tp, if w.is_some() { Some(&mut tw) } else { None });
        c[irow * nc..(irow + 1) * nc].copy_from_slice(&tp);
        if let Some(w) = w.as_deref_mut() {
            w[irow * nc..(irow + 1) * nc].copy_from_slice(&tw);
        }
    }
}

/// PLib::CoefficientsPoles on 2D arrays (row-major `nr x nc`): power-basis coefficients to Bezier poles.
pub(crate) fn coefficients_poles(coefs: &[XYZ], wcoefs: Option<&[f64]>, poles: &mut [XYZ], mut weights: Option<&mut [f64]>, nc: usize) {
    let nr = poles.len() / nc;
    let rat = wcoefs.is_some();
    let (col_len, row_len) = (nr as i32, nc as i32);
    let at = |r: usize, c: usize| r * nc + c;
    for np in 0..nr {
        poles[at(np, 0)] = coefs[at(np, 0)];
        if rat {
            weights.as_deref_mut().unwrap()[at(np, 0)] = wcoefs.unwrap()[at(np, 0)];
        }
        for col in 1..nc.saturating_sub(1) {
            let cnp = plib::bin(row_len - 1, col as i32);
            let mut t = coefs[at(np, col)];
            t.divide(cnp);
            poles[at(np, col)] = t;
            if rat {
                weights.as_deref_mut().unwrap()[at(np, col)] = wcoefs.unwrap()[at(np, col)] / cnp;
            }
        }
        poles[at(np, nc - 1)] = coefs[at(np, nc - 1)];
        if rat {
            weights.as_deref_mut().unwrap()[at(np, nc - 1)] = wcoefs.unwrap()[at(np, nc - 1)];
        }
        for i1 in 1..=(row_len - 1) as usize {
            let mut i2 = nc - 1;
            while i2 >= i1 {
                let mut t = XYZ::default();
                t.set_linear_form(poles[at(np, i2)], poles[at(np, i2 - 1)]);
                poles[at(np, i2)] = t;
                if let Some(w) = weights.as_deref_mut() {
                    w[at(np, i2)] += w[at(np, i2 - 1)];
                }
                if i2 == 0 {
                    break;
                }
                i2 -= 1;
            }
        }
    }
    for nv in 0..nc {
        for row in 1..nr.saturating_sub(1) {
            let cnp = plib::bin(col_len - 1, row as i32);
            let mut t = poles[at(row, nv)];
            t.divide(cnp);
            poles[at(row, nv)] = t;
            if let Some(w) = weights.as_deref_mut() {
                w[at(row, nv)] /= cnp;
            }
        }
        for i1 in 1..=(col_len - 1) as usize {
            let mut i2 = nr - 1;
            while i2 >= i1 {
                let mut t = XYZ::default();
                t.set_linear_form(poles[at(i2, nv)], poles[at(i2 - 1, nv)]);
                poles[at(i2, nv)] = t;
                if let Some(w) = weights.as_deref_mut() {
                    w[at(i2, nv)] += w[at(i2 - 1, nv)];
                }
                if i2 == 0 {
                    break;
                }
                i2 -= 1;
            }
        }
    }
    if let Some(w) = weights {
        for r in 0..nr {
            for c in 0..nc {
                let mut t = poles[at(r, c)];
                t.divide(w[at(r, c)]);
                poles[at(r, c)] = t;
            }
        }
    }
}
