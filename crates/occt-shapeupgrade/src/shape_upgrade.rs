//! Port of `ShapeUpgrade.{hxx,cxx}`.
//!
//! Splits a C0 B-spline curve (3D or 2D) at internal knots with multiplicity >= degree
//! into a sequence of C1 B-spline curves without modifying geometry or using tolerances.

use occt_bspl::bsplclib;
use occt_geom::geom2d::{BSplineCurve2d, GeomCurve2d};
use occt_geom::{BSplineCurve, GeomCurve};
use occt_gp::{gp, Pnt, Pnt2d};

use crate::error::Result;

/// Port of `ShapeUpgrade::C0BSplineToSequenceOfC1BSplineCurve` for 3D curves.
///
/// Returns `Ok(None)` if the curve is already C1 (`is_cn(1)`), matching OCCT returning `false`.
/// Returns `Ok(Some(seq))` when split into C1 pieces.
pub fn c0_bspline_to_sequence_of_c1_bspline_curve_3d(
    bs: &BSplineCurve,
) -> Result<Option<Vec<BSplineCurve>>> {
    if bs.is_cn(1).unwrap_or(false) {
        return Ok(None);
    }

    let mut work = bs.clone();
    work.set_not_periodic();

    let deg = work.degree();
    let poles = work.poles();
    let weights = work.weights();
    let knots = work.knots();
    let mults = work.multiplicities();
    let knot_seq = work.knot_sequence();
    let first_k = work.first_u_knot_index();
    let last_k = work.last_u_knot_index();
    let res = gp::resolution();

    let mut seq = Vec::new();
    let mut start_knot_idx = first_k;

    for end_knot_idx in (start_knot_idx + 1)..=last_k {
        if mults[(end_knot_idx - 1) as usize] < deg && end_knot_idx < last_k {
            continue;
        }

        let start_flat_idx = bsplclib::flat_index(deg, start_knot_idx, mults, false);
        let end_flat_idx =
            bsplclib::flat_index(deg, end_knot_idx, mults, false) - (mults[(end_knot_idx - 1) as usize] - 1);

        let max_len = knots.len();
        let mut temp_knots = vec![0.0_f64; max_len];
        let mut temp_mults = vec![1_i32; max_len];
        let mut temp_knot_idx = 1_usize; // 1-based like OCCT
        temp_knots[0] = knot_seq[(start_flat_idx - deg - 1) as usize];

        for j in (start_flat_idx - deg + 1)..=(end_flat_idx + deg) {
            if (knot_seq[(j - 1) as usize] - knot_seq[(j - 2) as usize]).abs() <= res {
                temp_mults[temp_knot_idx - 1] += 1;
            } else {
                temp_knot_idx += 1;
                temp_knots[temp_knot_idx - 1] = knot_seq[(j - 1) as usize];
            }
        }

        let mut temp_start_idx = 1_usize;
        let mut temp_end_idx = temp_knot_idx;
        if temp_mults[temp_start_idx - 1] == 1 {
            temp_start_idx += 1;
            temp_mults[temp_start_idx - 1] += 1;
        }
        if temp_mults[temp_end_idx - 1] == 1 {
            temp_end_idx -= 1;
            temp_mults[temp_end_idx - 1] += 1;
        }

        let new_nb_knots = temp_end_idx - temp_start_idx + 1;
        let mut new_mults = Vec::with_capacity(new_nb_knots);
        let mut new_knots = Vec::with_capacity(new_nb_knots);
        for j in 0..new_nb_knots {
            new_mults.push(temp_mults[j + temp_start_idx - 1]);
            new_knots.push(temp_knots[j + temp_start_idx - 1]);
        }

        let new_nb_poles = bsplclib::nb_poles(deg, false, &new_mults) as usize;
        let pole_index = (start_flat_idx - deg) as usize; // 1-based start pole index
        let mut new_poles = Vec::with_capacity(new_nb_poles);
        let mut new_weights = Vec::with_capacity(new_nb_poles);
        for j in 0..new_nb_poles {
            let src = pole_index + j - 1;
            new_weights.push(weights[src]);
            new_poles.push(poles[src]);
        }

        let new_c = BSplineCurve::new_rational(new_poles, new_weights, new_knots, new_mults, deg, false, true)?;
        seq.push(new_c);
        start_knot_idx = end_knot_idx;
    }

    Ok(Some(seq))
}

/// Port of `ShapeUpgrade::C0BSplineToSequenceOfC1BSplineCurve` for 2D curves.
///
/// Follows OCCT by lifting poles to `(x, y, 0)`, calling the 3D splitter, and projecting back.
pub fn c0_bspline_to_sequence_of_c1_bspline_curve_2d(
    bs: &BSplineCurve2d,
) -> Result<Option<Vec<BSplineCurve2d>>> {
    if bs.is_cn(1).unwrap_or(false) {
        return Ok(None);
    }

    let deg = bs.degree();
    let poles_2d = bs.poles();
    let weights = bs.weights();
    let knots = bs.knots().to_vec();
    let mults = bs.multiplicities().to_vec();
    let periodic = bs.is_periodic();

    let poles_3d: Vec<Pnt> = poles_2d.iter().map(|p| Pnt::new(p.x(), p.y(), 0.0)).collect();
    let bs3d = BSplineCurve::new_rational(poles_3d, weights, knots, mults, deg, periodic, true)?;

    match c0_bspline_to_sequence_of_c1_bspline_curve_3d(&bs3d)? {
        None => Ok(None),
        Some(seq3d) => {
            let mut seq2d = Vec::with_capacity(seq3d.len());
            for c3d in seq3d {
                let p2d: Vec<Pnt2d> = c3d.poles().iter().map(|p| Pnt2d::new(p.x(), p.y())).collect();
                let w = c3d.weights();
                let k = c3d.knots().to_vec();
                let m = c3d.multiplicities().to_vec();
                let d = c3d.degree();
                let per = c3d.is_periodic();
                seq2d.push(BSplineCurve2d::new_rational(p2d, w, k, m, d, per)?);
            }
            Ok(Some(seq2d))
        }
    }
}
