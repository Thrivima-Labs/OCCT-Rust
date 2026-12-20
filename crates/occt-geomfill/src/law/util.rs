//! Port of `Law.cxx`.

use occt_bspl::bsplclib;
use occt_geom::GeomAdaptorCurve;

use crate::law::bspline::LawBSpline;
use crate::law::funcs::{LawBSpFunc, LawLinear};
use crate::law::interpolate::LawInterpolate;
use crate::law::LawFunction;
use crate::{Error, Result};

/// Port of `Law::MixBnd(Lin)`.
pub fn mix_bnd(lin: &mut LawLinear) -> Result<LawBSpFunc> {
    let (f, l) = lin.bounds()?;
    let knots = [f, 0.75 * f + 0.25 * l, 0.25 * f + 0.75 * l, l];
    let mults = [4, 1, 1, 4];
    let pol = mix_bnd_poles(3, &knots, &mults, lin)?;
    let bs = LawBSpline::new(&pol, &knots, &mults, 3, false)?;
    let mut bsf = LawBSpFunc::new();
    bsf.set_curve(bs);
    Ok(bsf)
}

/// Port of `Law::MixBnd(Degree, Knots, Mults, Lin)`.
pub fn mix_bnd_poles(
    degree: i32,
    knots: &[f64],
    mults: &[i32],
    lin: &mut LawLinear,
) -> Result<Vec<f64>> {
    let nbfk: usize = mults.iter().map(|&m| m as usize).sum();
    let mut fk = Vec::with_capacity(nbfk);
    for (&k, &m) in knots.iter().zip(mults.iter()) {
        for _ in 0..m {
            fk.push(k);
        }
    }
    let nbpol = (nbfk as i32 - degree - 1) as usize;
    let mut par = vec![0.0; nbpol];
    bsplclib::build_schoenberg_points(degree, &fk, &mut par);
    let mut pol = vec![0.0; nbpol];
    for i in 0..nbpol {
        pol[i] = lin.value(par[i])?;
    }
    let ord = vec![0i32; nbpol];
    let _ = bsplclib::interpolate(degree, &fk, &par, &ord, 1, &mut pol);
    if nbpol >= 4 {
        pol[1] = pol[0];
        pol[nbpol - 2] = pol[nbpol - 1];
    }
    Ok(pol)
}

fn eval1(p: f64, first: f64, last: f64, piv: f64, nulr: bool) -> f64 {
    if (nulr && p >= piv) || (!nulr && p <= piv) {
        0.0
    } else if nulr {
        let mut a = piv - first;
        a *= a;
        a = 1.0 / a;
        let b = p - first;
        a *= b;
        let b = piv - p;
        a *= b;
        a *= b;
        a
    } else {
        let mut a = last - piv;
        a *= a;
        a = 1.0 / a;
        let b = last - p;
        a *= b;
        let b = p - piv;
        a *= b;
        a *= b;
        a
    }
}

/// Port of `Law::MixTgt`. `index` is 1-based into `knots`, matching OCCT.
pub fn mix_tgt(
    degree: i32,
    knots: &[f64],
    mults: &[i32],
    nul_on_the_right: bool,
    index: i32,
) -> Result<Vec<f64>> {
    if index < 1 || index > knots.len() as i32 {
        return Err(Error::OutOfRange("Law::MixTgt"));
    }
    let first = knots[0];
    let last = knots[knots.len() - 1];
    let piv = knots[(index - 1) as usize];
    let nbfk: usize = mults.iter().map(|&m| m as usize).sum();
    let mut fk = Vec::with_capacity(nbfk);
    for (&k, &m) in knots.iter().zip(mults.iter()) {
        for _ in 0..m {
            fk.push(k);
        }
    }
    let nbpol = (nbfk as i32 - degree - 1) as usize;
    let mut par = vec![0.0; nbpol];
    bsplclib::build_schoenberg_points(degree, &fk, &mut par);
    let mut pol = vec![0.0; nbpol];
    for i in 0..nbpol {
        pol[i] = eval1(par[i], first, last, piv, nul_on_the_right);
    }
    let ord = vec![0i32; nbpol];
    let _ = bsplclib::interpolate(degree, &fk, &par, &ord, 1, &mut pol);
    Ok(pol)
}

/// Port of `Law::Reparametrize`.
pub fn reparametrize(
    curve: &GeomAdaptorCurve,
    first: f64,
    last: f64,
    has_df: bool,
    has_dl: bool,
    dfirst: f64,
    dlast: f64,
    rev: bool,
    nb_points: usize,
) -> Result<LawBSpline> {
    let ddfirst = if has_df && rev { -dfirst } else { dfirst };
    let ddlast = if has_dl && rev { -dlast } else { dlast };
    let n2 = 2 * nb_points;
    let mut cumdist = vec![0.0; n2];
    let mut ucourbe = vec![0.0; n2];
    let u1 = curve.first_parameter();
    let u2 = curve.last_parameter();
    let (mut p1, mut u, du) = if !rev {
        (curve.value(u1)?, u1, (u2 - u1) / (n2 as f64 - 1.0))
    } else {
        (curve.value(u2)?, u2, (u1 - u2) / (n2 as f64 - 1.0))
    };
    let mut length = 0.0;
    for i in 0..n2 {
        let p2 = curve.value(u)?;
        length += p2.distance(&p1);
        cumdist[i] = length;
        ucourbe[i] = u;
        u += du;
        p1 = p2;
    }
    ucourbe[n2 - 1] = if rev { u1 } else { u2 };

    let mut point = vec![0.0; nb_points];
    let mut param = vec![0.0; nb_points];
    let dcorde = length / (nb_points as f64 - 1.0);
    let mut corde = dcorde;
    let mut index = 0usize;
    let fac = 1.0 / (nb_points as f64 - 1.0);

    point[0] = ucourbe[0];
    param[0] = first;
    point[nb_points - 1] = ucourbe[n2 - 1];
    param[nb_points - 1] = last;

    for i in 2..nb_points {
        while index < n2 - 1 && cumdist[index] < corde {
            index += 1;
        }
        let alpha = if index > 0 {
            (corde - cumdist[index - 1]) / (cumdist[index] - cumdist[index - 1])
        } else {
            0.0
        };
        let uu = if index > 0 {
            ucourbe[index - 1] + alpha * (ucourbe[index] - ucourbe[index - 1])
        } else {
            ucourbe[0]
        };
        point[i - 1] = uu;
        param[i - 1] = ((nb_points - i) as f64 * first + (i - 1) as f64 * last) * fac;
        corde = i as f64 * dcorde;
    }
    let mut inter = LawInterpolate::with_parameters(&point, &param, false, 1.0e-9)?;
    if has_df || has_dl {
        let mut tgt = vec![0.0; nb_points];
        let mut flag = vec![false; nb_points];
        if has_df {
            flag[0] = true;
            tgt[0] = ddfirst;
        }
        if has_dl {
            flag[nb_points - 1] = true;
            tgt[nb_points - 1] = ddlast;
        }
        inter.load_tangents(&tgt, &flag)?;
    }
    inter.perform()?;
    if !inter.is_done() {
        return Err(Error::Failure("Law::Reparametrize echec interpolation"));
    }
    inter.into_curve()
}

fn eval2(
    p: f64,
    mil: f64,
    hasfirst: bool,
    haslast: bool,
    bs1: Option<&LawBSpline>,
    bs2: Option<&LawBSpline>,
) -> f64 {
    if hasfirst && p < mil {
        bs1.unwrap().value(p)
    } else if haslast && p > mil {
        bs2.unwrap().value(p)
    } else {
        1.0
    }
}

/// Port of `Law::Scale`.
pub fn scale(
    first: f64,
    last: f64,
    has_f: bool,
    has_l: bool,
    v_first: f64,
    v_last: f64,
) -> Result<LawBSpline> {
    let milieu = 0.5 * (first + last);
    let knot = [first, milieu, last];
    let fknot = [
        first, first, first, first, milieu, milieu, last, last, last, last,
    ];
    let mult = [4, 2, 4];
    let mbs = [4, 4];
    let bs1 = if has_f {
        Some(LawBSpline::new(
            &[v_first, v_first, 1.0, 1.0],
            &[first, milieu],
            &mbs,
            3,
            false,
        )?)
    } else {
        None
    };
    let bs2 = if has_l {
        Some(LawBSpline::new(
            &[1.0, 1.0, v_last, v_last],
            &[milieu, last],
            &mbs,
            3,
            false,
        )?)
    } else {
        None
    };
    let mut pol = [0.0; 6];
    let mut par = [0.0; 6];
    bsplclib::build_schoenberg_points(3, &fknot, &mut par);
    for i in 0..6 {
        pol[i] = eval2(par[i], milieu, has_f, has_l, bs1.as_ref(), bs2.as_ref());
    }
    let ord = [0i32; 6];
    let _ = bsplclib::interpolate(3, &fknot, &par, &ord, 1, &mut pol);
    LawBSpline::new(&pol, &knot, &mult, 3, false)
}

/// Port of `Law::ScaleCub`.
pub fn scale_cub(
    first: f64,
    last: f64,
    has_f: bool,
    has_l: bool,
    v_first: f64,
    v_last: f64,
) -> Result<LawBSpline> {
    let milieu = 0.5 * (first + last);
    let p01 = if has_f { v_first } else { 1.0 };
    let p34 = if has_l { v_last } else { 1.0 };
    let pol = [p01, p01, 1.0, p34, p34];
    let knot = [first, milieu, last];
    let mult = [4, 1, 4];
    LawBSpline::new(&pol, &knot, &mult, 3, false)
}
