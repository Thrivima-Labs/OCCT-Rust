//! BSplCLib: B-spline curve library (ported from FoundationClasses/TKMath/BSplCLib/BSplCLib.cxx, BSplCLib_1.cxx,
//! BSplCLib_2.cxx, BSplCLib_3.cxx, BSplCLib_BzSyntaxes.cxx, BSplCLib_CurveComputation.pxx, BSplCLib.lxx).
//!
//! Index convention: knots, multiplicities, poles and flat knots are slices holding OCCT's 1-based arrays
//! (`Knots(i)` is `knots[i - 1]`). Every index argument or result (knot index, span index, pole index) is the
//! 1-based OCCT value. Pole indices returned by [`pole_index`] are 0-based offsets, as in OCCT.
//!
//! Flat ("homogeneous") pole arrays of dimension `dim` store pole `i` (1-based) at `[(i-1)*dim, i*dim)`.

use crate::{epsilon, in_period, plib, Coords, Error, MAX_DEGREE};

// =====================================================================================================
// Knot utilities
// =====================================================================================================

/// BSplCLib::Hunt: dichotomic search. Returns the 1-based index `i` with `array(i) < x <= array(i+1)` (roughly),
/// `0` when `x` is before the first value and `len+1` when after the last one.
#[inline]
pub fn hunt(array: &[f64], x: f64) -> i32 {
    let n = array.len() as i32;
    if array[0] > x {
        return 0;
    } else if array[array.len() - 1] < x {
        return n + 1;
    }
    let mut pos = 1i32;
    if n <= 1 {
        return pos;
    }
    let mut hi = n;
    while hi - pos != 1 {
        let mid = (hi + pos) / 2;
        if array[(mid - 1) as usize] < x {
            pos = mid;
        } else {
            hi = mid;
        }
    }
    pos
}

/// BSplCLib::FirstUKnotIndex (1-based).
#[inline]
pub fn first_u_knot_index(degree: i32, mults: &[i32]) -> i32 {
    let mut index = 1i32;
    let mut sigma = mults[0];
    while sigma <= degree {
        index += 1;
        sigma += mults[(index - 1) as usize];
    }
    index
}

/// BSplCLib::LastUKnotIndex (1-based).
#[inline]
pub fn last_u_knot_index(degree: i32, mults: &[i32]) -> i32 {
    let mut index = mults.len() as i32;
    let mut sigma = mults[(index - 1) as usize];
    while sigma <= degree {
        index -= 1;
        sigma += mults[(index - 1) as usize];
    }
    index
}

/// BSplCLib::FlatIndex: index in the flat knot sequence of the last repetition of knot `index` (1-based).
pub fn flat_index(degree: i32, index: i32, mults: &[i32], periodic: bool) -> i32 {
    let mut r = index;
    for i in 2..=index {
        r += mults[(i - 1) as usize] - 1;
    }
    if periodic {
        r += degree;
    } else {
        r += mults[0] - 1;
    }
    r
}

/// BSplCLib::LocateParameter (the core overload with explicit period bounds `ufirst`, `ulast`).
/// Returns `(KnotIndex, NewU)`; `knots` may be distinct knots or flat knots. Indices are 1-based.
#[inline]
pub fn locate_parameter_core(knots: &[f64], u: f64, periodic: bool, from_k1: i32, to_k2: i32, ufirst: f64, ulast: f64) -> (i32, f64) {
    let (first, last) = if from_k1 < to_k2 { (from_k1, to_k2) } else { (to_k2, from_k1) };
    let last1 = last - 1;
    let mut newu = u;
    if periodic && (newu < ufirst || newu > ulast) {
        newu = in_period(newu, ufirst, ulast);
    }
    let mut ki = hunt(knots, newu);
    let kupper = knots.len() as i32;
    let eps = epsilon(knots[knots.len() - 1].abs().min(u.abs()));
    // 1-based access
    let k = |i: i32| knots[(i - 1) as usize];
    if ki < kupper {
        let mut val = newu - k(ki + 1);
        if val < 0.0 {
            val = -val;
        }
        if val <= eps {
            ki += 1;
        }
    }
    if ki < first {
        ki = first;
    }
    if ki > last1 {
        ki = last1;
    }
    if ki != last1 {
        let mut k1 = k(ki);
        let mut k2 = k(ki + 1);
        let mut val = k2 - k1;
        if val < 0.0 {
            val = -val;
        }
        while val <= eps {
            ki += 1;
            if ki >= kupper {
                break;
            }
            k1 = k2;
            k2 = k(ki + 1);
            val = k2 - k1;
            if val < 0.0 {
                val = -val;
            }
        }
        let _ = k1;
    }
    (ki, newu)
}

/// BSplCLib::LocateParameter(Degree, Knots, Mults, U, IsPeriodic, FromK1, ToK2, KnotIndex, NewU)
/// (distinct knots; the period is Knots(first)..Knots(last) of the whole array).
#[inline]
pub fn locate_parameter_knots(knots: &[f64], u: f64, periodic: bool, from_k1: i32, to_k2: i32) -> (i32, f64) {
    let (uf, ul) = if periodic { (knots[0], knots[knots.len() - 1]) } else { (0.0, 1.0) };
    locate_parameter_core(knots, u, periodic, from_k1, to_k2, uf, ul)
}

/// BSplCLib::LocateParameter(Degree, FlatKnots, U, IsPeriodic, FromK1, ToK2, KnotIndex, NewU) (flat knots).
#[inline]
pub fn locate_parameter_flat(degree: i32, knots: &[f64], u: f64, periodic: bool, from_k1: i32, to_k2: i32) -> (i32, f64) {
    if periodic {
        let d = degree as usize;
        locate_parameter_core(knots, u, periodic, from_k1, to_k2, knots[d], knots[knots.len() - 1 - d])
    } else {
        locate_parameter_core(knots, u, periodic, from_k1, to_k2, 0.0, 1.0)
    }
}

/// BSplCLib::LocateParameter(Degree, Knots, Mults*, U, Periodic, KnotIndex&, NewU&): the overload the evaluators
/// use. `knot_index` is the caller's guess (kept when it is already in range). With `mults == None` `knots` are
/// flat knots.
#[inline]
pub fn locate_parameter(degree: i32, knots: &[f64], mults: Option<&[i32]>, u: f64, periodic: bool, knot_index: i32) -> (i32, f64) {
    let (first, last) = match mults {
        Some(m) => {
            if periodic {
                (1, knots.len() as i32)
            } else {
                (first_u_knot_index(degree, m), last_u_knot_index(degree, m))
            }
        }
        None => (1 + degree, knots.len() as i32 - degree),
    };
    if knot_index < first || knot_index > last {
        let (mut ki, newu) = locate_parameter_core(
            knots,
            u,
            periodic,
            first,
            last,
            knots[(first - 1) as usize],
            knots[(last - 1) as usize],
        );
        // Flat-knot caches and grid reuse must select the span containing the parameter.
        if mults.is_none() {
            while ki > first && newu < knots[(ki - 1) as usize] {
                ki -= 1;
            }
            // Deviation (only for inputs where OCCT reads past the flat knots, which is undefined behaviour):
            // when the domain end lies inside a run of equal flat knots the zero-span loop of the core overload
            // walks past the last span; keep the span inside the array instead of panicking.
            if ki > last - 1 {
                ki = last - 1;
            }
        }
        (ki, newu)
    } else {
        (knot_index, u)
    }
}

/// BSplCLib::MaxKnotMult over the 1-based range [from_k1, to_k2].
pub fn max_knot_mult(mults: &[i32], from_k1: i32, to_k2: i32) -> i32 {
    let mut m = mults[(from_k1 - 1) as usize];
    for i in from_k1 + 1..=to_k2 {
        m = m.max(mults[(i - 1) as usize]);
    }
    m
}

/// BSplCLib::MinKnotMult over the 1-based range [from_k1, to_k2].
pub fn min_knot_mult(mults: &[i32], from_k1: i32, to_k2: i32) -> i32 {
    let mut m = mults[(from_k1 - 1) as usize];
    for i in from_k1 + 1..=to_k2 {
        m = m.min(mults[(i - 1) as usize]);
    }
    m
}

/// BSplCLib::NbPoles: the number of poles of a curve with these multiplicities, or 0 when they are invalid.
pub fn nb_poles(degree: i32, periodic: bool, mults: &[i32]) -> i32 {
    let l = mults.len() - 1;
    let mf = mults[0];
    let ml = mults[l];
    if mf <= 0 || ml <= 0 {
        return 0;
    }
    let mut sigma;
    if periodic {
        if mf > degree || ml > degree || mf != ml {
            return 0;
        }
        sigma = mf;
    } else {
        let deg1 = degree + 1;
        if mf > deg1 || ml > deg1 {
            return 0;
        }
        sigma = mf + ml - deg1;
    }
    for &m in &mults[1..l] {
        if m <= 0 || m > degree {
            return 0;
        }
        sigma += m;
    }
    sigma
}

/// BSplCLib::KnotSequenceLength.
pub fn knot_sequence_length(mults: &[i32], degree: i32, periodic: bool) -> i32 {
    let mut l: i32 = mults.iter().sum();
    if periodic {
        l += 2 * (degree + 1 - mults[0]);
    }
    l
}

/// BSplCLib::KnotSequence(Knots, Mults, Degree, Periodic, KnotSeq): the flat knots. `knot_seq` must have
/// [`knot_sequence_length`] elements (with the same degree/periodic flag).
pub fn knot_sequence(knots: &[f64], mults: &[i32], degree: i32, periodic: bool, knot_seq: &mut [f64]) {
    let m1 = degree + 1 - mults[0];
    let mut index: i32 = if periodic { m1 + 1 } else { 1 };
    for (i, &k) in knots.iter().enumerate() {
        for _ in 0..mults[i] {
            knot_seq[(index - 1) as usize] = k;
            index += 1;
        }
    }
    if periodic {
        let kupper = knots.len() as i32;
        let period = knots[knots.len() - 1] - knots[0];
        let mut m = 1;
        let mut j = kupper - 1;
        let mut i = m1;
        while i >= 1 {
            knot_seq[(i - 1) as usize] = knots[(j - 1) as usize] - period;
            m += 1;
            if m > mults[(j - 1) as usize] {
                j -= 1;
                m = 1;
            }
            i -= 1;
        }
        let mut m = 1;
        let mut j = 2;
        for i in index..=knot_seq.len() as i32 {
            knot_seq[(i - 1) as usize] = knots[(j - 1) as usize] + period;
            m += 1;
            if m > mults[(j - 1) as usize] {
                j += 1;
                m = 1;
            }
        }
    }
}

/// BSplCLib::KnotSequence(Knots, Mults, KnotSeq, Periodic): the degree-0 variant.
pub fn knot_sequence0(knots: &[f64], mults: &[i32], knot_seq: &mut [f64], periodic: bool) {
    knot_sequence(knots, mults, 0, periodic, knot_seq)
}

/// BSplCLib::KnotsLength: the number of distinct knots (strict equality) of a flat sequence.
pub fn knots_length(seq: &[f64]) -> i32 {
    let mut size = 1;
    let mut val = seq[0];
    for &k in &seq[1..] {
        if k != val {
            val = k;
            size += 1;
        }
    }
    size
}

/// BSplCLib::Knots: flat knots to distinct knots and multiplicities (outputs sized by [`knots_length`]).
pub fn knots_from_sequence(seq: &[f64], knots: &mut [f64], mults: &mut [i32]) {
    let mut val = seq[0];
    let mut kk = 0usize;
    knots[kk] = val;
    mults[kk] = 1;
    for &k in &seq[1..] {
        if k != val {
            val = k;
            kk += 1;
            knots[kk] = val;
            mults[kk] = 1;
        } else {
            mults[kk] += 1;
        }
    }
}

/// BSplCLib_KnotDistribution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KnotDistribution {
    NonUniform,
    Uniform,
}

/// BSplCLib_MultDistribution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MultDistribution {
    NonConstant,
    Constant,
    QuasiConstant,
}

/// GeomAbs_BSplKnotDistribution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BSplKnotDistribution {
    NonUniform,
    Uniform,
    QuasiUniform,
    PiecewiseBezier,
}

/// BSplCLib::KnotForm over the 1-based range [from_k1, to_k2].
pub fn knot_form(knots: &[f64], from_k1: i32, to_k2: i32) -> KnotDistribution {
    let k = |i: i32| knots[(i - 1) as usize];
    if from_k1 + 1 > knots.len() as i32 {
        return KnotDistribution::Uniform;
    }
    let mut ui = k(from_k1).abs();
    let mut uj = k(from_k1 + 1).abs();
    let mut du0 = (uj - ui).abs();
    let mut eps = epsilon(ui) + epsilon(uj) + epsilon(du0);
    for i in from_k1 + 1..to_k2 {
        ui = k(i).abs();
        uj = k(i + 1).abs();
        let du1 = (uj - ui).abs();
        if (du1 - du0).abs() > eps {
            return KnotDistribution::NonUniform;
        }
        du0 = du1;
        eps = epsilon(ui) + epsilon(uj) + epsilon(du0);
    }
    KnotDistribution::Uniform
}

/// BSplCLib::MultForm over the 1-based range [from_k1, to_k2].
pub fn mult_form(mults: &[i32], from_k1: i32, to_k2: i32) -> MultDistribution {
    let m = |i: i32| mults[(i - 1) as usize];
    let (first, last) = if from_k1 <= to_k2 { (from_k1, to_k2) } else { (to_k2, from_k1) };
    if first + 1 > mults.len() as i32 {
        return MultDistribution::Constant;
    }
    let first_mult = m(first);
    let mut form = MultDistribution::Constant;
    let mut amult = m(first + 1);
    let mut i = first + 1;
    while i <= last && form != MultDistribution::NonConstant {
        if i == first + 1 {
            if amult != first_mult {
                form = MultDistribution::QuasiConstant;
            }
        } else if i == last {
            if form == MultDistribution::QuasiConstant {
                if first_mult != m(i) {
                    form = MultDistribution::NonConstant;
                }
            } else if amult != m(i) {
                form = MultDistribution::NonConstant;
            }
        } else {
            if amult != m(i) {
                form = MultDistribution::NonConstant;
            }
            amult = m(i);
        }
        i += 1;
    }
    form
}

/// BSplCLib::KnotAnalysis: returns (KnotForm, MaxKnotMult).
pub fn knot_analysis(degree: i32, periodic: bool, knots: &[f64], mults: &[i32]) -> (BSplKnotDistribution, i32) {
    let mut form = BSplKnotDistribution::NonUniform;
    let kset = knot_form(knots, 1, knots.len() as i32);
    if kset == KnotDistribution::Uniform {
        match mult_form(mults, 1, mults.len() as i32) {
            MultDistribution::NonConstant => {}
            MultDistribution::Constant => {
                if knots.len() == 2 {
                    form = BSplKnotDistribution::PiecewiseBezier;
                } else if mults[0] == 1 {
                    form = BSplKnotDistribution::Uniform;
                }
            }
            MultDistribution::QuasiConstant => {
                if mults[0] == degree + 1 {
                    let m = mults[1] as f64;
                    if m == degree as f64 {
                        form = BSplKnotDistribution::PiecewiseBezier;
                    } else if m == 1.0 {
                        form = BSplKnotDistribution::QuasiUniform;
                    }
                }
            }
        }
    }
    let first_km = if periodic { 1 } else { first_u_knot_index(degree, mults) };
    let last_km = if periodic { knots.len() as i32 } else { last_u_knot_index(degree, mults) };
    let mut max_mult = 0;
    if last_km - first_km != 1 {
        for i in first_km + 1..last_km {
            max_mult = max_mult.max(mults[(i - 1) as usize]);
        }
    }
    (form, max_mult)
}

/// BSplCLib::Reparametrize: maps the knots linearly onto [min(U1,U2), max(U1,U2)].
pub fn reparametrize(u1: f64, u2: f64, knots: &mut [f64]) {
    let lower = 1i32;
    let upper = knots.len() as i32;
    let ufirst = u1.min(u2);
    let ulast = u1.max(u2);
    let new_length = ulast - ufirst;
    let kset = knot_form(knots, lower, upper);
    if kset == KnotDistribution::Uniform {
        let du = new_length / (upper - lower) as f64;
        knots[0] = ufirst;
        for i in 1..knots.len() {
            knots[i] = knots[i - 1] + du;
        }
    } else {
        let mut k1 = knots[0];
        let length = knots[knots.len() - 1] - knots[0];
        knots[0] = ufirst;
        for i in 1..knots.len() {
            let k2 = knots[i];
            let ratio = (k2 - k1) / length;
            knots[i] = knots[i - 1] + (new_length * ratio);
            let eps = epsilon(knots[i - 1].abs());
            if knots[i] - knots[i - 1] <= eps {
                knots[i] = crate::nextafter_up(knots[i - 1] + eps);
            }
            k1 = k2;
        }
    }
}

/// BSplCLib::Reverse(Knots): reverses the knots, keeping the first and last values.
pub fn reverse_knots(knots: &mut [f64]) {
    let mut first = 0usize;
    let mut last = knots.len() - 1;
    let kf = knots[first];
    let kl = knots[last];
    let mut kfirst = kf;
    let mut klast = kl;
    let mut tfirst = kfirst;
    let mut tlast = klast;
    first += 1;
    if last == 0 {
        return;
    }
    last -= 1;
    while first <= last {
        tfirst += klast - knots[last];
        tlast -= knots[first] - kfirst;
        kfirst = knots[first];
        klast = knots[last];
        knots[first] = tfirst;
        knots[last] = tlast;
        first += 1;
        if last == 0 {
            break;
        }
        last -= 1;
    }
}

/// BSplCLib::Reverse(Mults).
pub fn reverse_mults(mults: &mut [i32]) {
    mults.reverse();
}

/// BSplCLib_Reverse(Array, L): reverses the elements so that the 1-based element `L` becomes the first
/// (used for poles and weights of periodic curves).
pub fn reverse_array<T>(a: &mut [T], l: i32) {
    let n = a.len() as i32;
    // OCCT: aL = Lower + (L - Lower) % Length (C++ remainder, as Rust's %).
    let al = 1 + (l - 1) % n;
    a[..al as usize].reverse();
    if al < n {
        a[al as usize..].reverse();
    }
}

/// BSplCLib::IsRational: are the weights of the 1-based range [i1, i2] (taken modulo the length, for periodic
/// curves) not all equal?
#[inline]
pub fn is_rational(weights: &[f64], i1: i32, i2: i32) -> bool {
    let l = weights.len() as i32;
    let i3 = i2 - 1;
    let mut i = i1 - 1;
    while i < i3 {
        if weights[(i % l) as usize] != weights[((i + 1) % l) as usize] {
            return true;
        }
        i += 1;
    }
    false
}

/// BSplCLib::MaxDegree.
pub const fn max_degree() -> i32 {
    MAX_DEGREE as i32
}

/// BSplCLib::FlatBezierKnots(Degree): `Degree+1` zeros then `Degree+1` ones.
pub fn flat_bezier_knots(degree: i32) -> &'static [f64] {
    static KNOTS: [f64; 52] = {
        let mut k = [0.0; 52];
        let mut i = 26;
        while i < 52 {
            k[i] = 1.0;
            i += 1;
        }
        k
    };
    let s = (25 - degree) as usize;
    &KNOTS[s..s + 2 * (degree as usize + 1)]
}

#[inline]
fn validate_degree(degree: i32) -> Result<(), Error> {
    if degree > MAX_DEGREE as i32 {
        Err(Error::OutOfRange("BSplCLib: bspline degree is greater than maximum supported"))
    } else {
        Ok(())
    }
}

// =====================================================================================================
// Local evaluation schemes (operate in place on flat local arrays)
// =====================================================================================================

/// BSplCLib::Eval(U, Degree, Knots, Dimension, Poles): de Boor in place. `knots` holds the `2*Degree` local
/// knots, `poles` the `Degree+1` local poles of `dim` values; the value ends in `poles[..dim]`.
#[inline]
pub fn eval(u: f64, degree: i32, knots: &[f64], dim: usize, poles: &mut [f64]) {
    match dim {
        1 => eval_const::<1>(u, degree, knots, poles),
        2 => eval_const::<2>(u, degree, knots, poles),
        3 => eval_const::<3>(u, degree, knots, poles),
        4 => eval_const::<4>(u, degree, knots, poles),
        d => eval_rows(u, degree, knots, d, poles),
    }
}

#[inline(always)]
fn eval_const<const D: usize>(u: f64, degree: i32, knots: &[f64], poles: &mut [f64]) {
    let deg = degree as usize;
    if deg == 0 {
        return;
    }
    let knots = &knots[..2 * deg];
    let poles = &mut poles[..(deg + 1) * D];
    // Clamped endpoint fast paths (0-ULP identical: x = 1, y = 0 or x = 0, y = 1).
    if knots[0] == u && knots[deg - 1] == u {
        return;
    }
    if knots[deg] == u && knots[2 * deg - 1] == u {
        let src = deg * D;
        for k in 0..D {
            poles[k] = poles[src + k];
        }
        return;
    }
    for step in 0..deg {
        let dms = deg - step;
        let k_hi = deg - 1;
        for j in 0..dms {
            let kd = knots[k_hi + j + 1];
            let ks = knots[step + j];
            let x = (kd - u) / (kd - ks);
            let y = 1.0 - x;
            let p = j * D;
            for k in 0..D {
                poles[p + k] *= x;
                poles[p + k] += y * poles[p + D + k];
            }
        }
    }
}

/// Eval for long rows, written with slices (same operations as [`eval_const`]).
#[inline(always)]
fn eval_rows(u: f64, degree: i32, knots: &[f64], dim: usize, poles: &mut [f64]) {
    let deg = degree as usize;
    if deg == 0 {
        return;
    }
    let knots = &knots[..2 * deg];
    let poles = &mut poles[..(deg + 1) * dim];
    if knots[0] == u && knots[deg - 1] == u {
        return;
    }
    if knots[deg] == u && knots[2 * deg - 1] == u {
        poles.copy_within(deg * dim..(deg + 1) * dim, 0);
        return;
    }
    for step in 0..deg {
        let dms = deg - step;
        let k_hi = deg - 1;
        let mut p = 0usize;
        for j in 0..dms {
            let kd = knots[k_hi + j + 1];
            let ks = knots[step + j];
            let x = (kd - u) / (kd - ks);
            let y = 1.0 - x;
            let (a, b) = poles[p..p + 2 * dim].split_at_mut(dim);
            for (pa, pb) in a.iter_mut().zip(b.iter()) {
                *pa *= x;
                *pa += y * *pb;
            }
            p += dim;
        }
    }
}

/// BSplCLib::BoorScheme. `poles` is the interleaved Boor array of [`build_boor`].
pub fn boor_scheme(u: f64, degree: i32, knots: &[f64], dim: usize, poles: &mut [f64], depth: i32, length: i32) {
    let d = dim as isize;
    let mut firstpole: isize = -2 * d;
    for step in 0..depth {
        firstpole += d;
        let mut pole = firstpole;
        for i in step..length {
            pole += 2 * d;
            let kd = knots[(i + degree - step) as usize];
            let x = (kd - u) / (kd - knots[i as usize]);
            let y = 1.0 - x;
            for k in 0..d {
                poles[(pole + k) as usize] = x * poles[(pole + k - d) as usize] + y * poles[(pole + k + d) as usize];
            }
        }
    }
}

/// BSplCLib::AntiBoorScheme: undoes a Boor scheme, false when the result differs by more than `tolerance`.
#[allow(clippy::too_many_arguments)]
pub fn anti_boor_scheme(u: f64, degree: i32, knots: &[f64], dim: usize, poles: &mut [f64], depth: i32, length: i32, tolerance: f64) -> bool {
    let d = dim as isize;
    let mut firstpole: isize = (depth as isize - 1) * d;
    if length == 1 {
        let kd = knots[degree as usize];
        let x = (kd - u) / (kd - knots[0]);
        let y = 1.0 - x;
        for k in 0..d {
            let z = x * poles[(firstpole + k) as usize] + y * poles[(firstpole + k + 2 * d) as usize];
            if (z - poles[(firstpole + k + d) as usize]).abs() > tolerance {
                return false;
            }
        }
        return true;
    }
    let mut step = depth - 1;
    while step >= 0 {
        firstpole -= d;
        let mut pole = firstpole;
        for i in step..length - 1 {
            pole += 2 * d;
            let kd = knots[(i + degree - step) as usize];
            let x = (kd - u) / (kd - knots[i as usize]);
            let y = 1.0 - x;
            for k in 0..d {
                poles[(pole + k + d) as usize] = (poles[(pole + k) as usize] - x * poles[(pole + k - d) as usize]) / y;
            }
        }
        pole += 4 * d;
        let half_length = (length - 1 + step) / 2;
        let mut i = length - 1;
        while i > half_length {
            pole -= 2 * d;
            let kd = knots[(i + degree - step) as usize];
            let x = (kd - u) / (kd - knots[i as usize]);
            let y = 1.0 - x;
            for k in 0..d {
                let z = (poles[(pole + k) as usize] - y * poles[(pole + k + d) as usize]) / x;
                if (z - poles[(pole + k - d) as usize]).abs() > tolerance {
                    return false;
                }
                poles[(pole + k - d) as usize] += z;
                poles[(pole + k - d) as usize] /= 2.0;
            }
            i -= 1;
        }
        step -= 1;
    }
    true
}

/// BSplCLib::Derivative: poles of the derivatives (in place).
pub fn derivative(degree: i32, knots: &[f64], dim: usize, length: i32, order: i32, poles: &mut [f64]) {
    let mut span = degree;
    for step in 1..=order {
        let mut pole = 0usize;
        for i in step..length {
            let coef = -(span as f64) / (knots[(i + span) as usize] - knots[i as usize]);
            for k in 0..dim {
                poles[pole + k] -= poles[pole + k + dim];
                poles[pole + k] *= coef;
            }
            pole += dim;
        }
        span -= 1;
    }
}

/// BSplCLib::Bohm: value and derivatives 1..=min(N, Degree) at `u` from the local poles (in place):
/// derivative `k` ends in `poles[k*dim..(k+1)*dim]`.
#[inline]
pub fn bohm(u: f64, degree: i32, n: i32, knots: &[f64], dim: usize, poles: &mut [f64]) {
    match dim {
        1 => bohm1(u, degree, n, knots, poles),
        2 => bohm_const::<2>(u, degree, n, knots, poles),
        3 => bohm_const::<3>(u, degree, n, knots, poles),
        4 => bohm_const::<4>(u, degree, n, knots, poles),
        d => bohm_rows(u, degree, n, knots, d, poles),
    }
}

/// Bohm, Dimension 1: OCCT divides by the knot difference here (other dimensions multiply by its inverse).
#[inline(always)]
fn bohm1(u: f64, degree: i32, n: i32, knot: &[f64], poles: &mut [f64]) {
    let deg = degree as usize;
    let min = (if n < degree { n } else { degree }) as usize;
    let knot = &knot[..2 * deg];
    let poles = &mut poles[..deg + 1];
    for i in 0..deg {
        let mut jdmi = 2 * deg - i;
        let mut j = deg;
        while j > i {
            jdmi -= 1;
            let pv = poles[j] - poles[j - 1];
            let kj = knot[jdmi];
            let kk = knot[j - 1];
            poles[j] = if kj == kk { 0.0 } else { pv / (kj - kk) };
            j -= 1;
        }
    }
    for i in 0..deg {
        let coef = u - knot[i];
        for j in (0..=i).rev() {
            poles[j] += coef * poles[j + 1];
        }
    }
    let mut coef = degree as f64;
    let mut dmi = degree;
    for pole in poles.iter_mut().take(min + 1).skip(1) {
        *pole *= coef;
        dmi -= 1;
        coef *= dmi as f64;
    }
}

#[inline(always)]
fn bohm_const<const D: usize>(u: f64, degree: i32, n: i32, knot: &[f64], poles: &mut [f64]) {
    let deg = degree as usize;
    let min = (if n < degree { n } else { degree }) as usize;
    let knot = &knot[..2 * deg];
    let poles = &mut poles[..(deg + 1) * D];
    // Left-clamped endpoint fast path for D1 (0-ULP identical: u - knot[i] == 0 for all i < deg).
    if min == 1 && deg >= 1 && knot[0] == u && knot[deg - 1] == u {
        let kj = knot[deg];
        let coef = if kj == u { 0.0 } else { 1.0 / (kj - u) };
        let df = degree as f64;
        for k in 0..D {
            poles[D + k] = ((poles[D + k] - poles[k]) * coef) * df;
        }
        return;
    }
    for i in 0..deg {
        let mut jdmi = 2 * deg - i;
        let mut j = deg;
        while j > i {
            jdmi -= 1;
            let kj = knot[jdmi];
            let kk = knot[j - 1];
            let coef = if kj == kk { 0.0 } else { 1.0 / (kj - kk) };
            let hi = j * D;
            let lo = hi - D;
            for k in 0..D {
                let v = poles[hi + k] - poles[lo + k];
                poles[hi + k] = v * coef;
            }
            j -= 1;
        }
    }
    for i in 0..deg {
        let coef = u - knot[i];
        if coef != 0.0 {
            for j in (0..=i).rev() {
                let lo = j * D;
                let hi = lo + D;
                for k in 0..D {
                    poles[lo + k] += coef * poles[hi + k];
                }
            }
        }
    }
    let mut coef = degree as f64;
    let mut dmi = degree;
    for p in 1..=min {
        let off = p * D;
        for k in 0..D {
            poles[off + k] *= coef;
        }
        dmi -= 1;
        coef *= dmi as f64;
    }
}

/// Bohm for long rows (surface evaluation: dimension times poles per row), written with slices so the inner
/// loops have no bounds checks; the operations are those of [`bohm_const`].
#[inline(always)]
fn bohm_rows(u: f64, degree: i32, n: i32, knot: &[f64], dim: usize, poles: &mut [f64]) {
    let deg = degree as usize;
    let min = (if n < degree { n } else { degree }) as usize;
    let knot = &knot[..2 * deg];
    let poles = &mut poles[..(deg + 1) * dim];
    if min == 1 && deg >= 1 && knot[0] == u && knot[deg - 1] == u {
        let kj = knot[deg];
        let coef = if kj == u { 0.0 } else { 1.0 / (kj - u) };
        let df = degree as f64;
        let (lo, hi) = poles[..2 * dim].split_at_mut(dim);
        for (h, l) in hi.iter_mut().zip(lo.iter()) {
            *h = ((*h - *l) * coef) * df;
        }
        return;
    }
    for i in 0..deg {
        let mut jdmi = 2 * deg - i;
        let mut j = deg;
        while j > i {
            jdmi -= 1;
            let kj = knot[jdmi];
            let kk = knot[j - 1];
            let coef = if kj == kk { 0.0 } else { 1.0 / (kj - kk) };
            let lo_idx = (j - 1) * dim;
            let (lo, hi) = poles[lo_idx..lo_idx + 2 * dim].split_at_mut(dim);
            for (h, l) in hi.iter_mut().zip(lo.iter()) {
                let v = *h - *l;
                *h = v * coef;
            }
            j -= 1;
        }
    }
    for i in 0..deg {
        let coef = u - knot[i];
        if coef != 0.0 {
            for j in (0..=i).rev() {
                let lo_idx = j * dim;
                let (lo, hi) = poles[lo_idx..lo_idx + 2 * dim].split_at_mut(dim);
                for (l, h) in lo.iter_mut().zip(hi.iter()) {
                    *l += coef * *h;
                }
            }
        }
    }
    let mut coef = degree as f64;
    let mut dmi = degree;
    let mut pole = dim;
    for _ in 1..=min {
        for x in poles[pole..pole + dim].iter_mut() {
            *x *= coef;
        }
        pole += dim;
        dmi -= 1;
        coef *= dmi as f64;
    }
}

/// Precompute the `degree * (degree + 1) / 2` reciprocal knot differences `1.0 / (kj - kk)` in the exact
/// traversal order of [`bohm`] Loop 1 (0-ULP identical).
pub(crate) fn bohm_inv_knots(degree: i32, knot: &[f64]) -> Box<[f64]> {
    let deg = degree as usize;
    let knot = &knot[..2 * deg];
    let mut out = Vec::with_capacity(deg * (deg + 1) / 2);
    for i in 0..deg {
        let mut jdmi = 2 * deg - i;
        let mut j = deg;
        while j > i {
            jdmi -= 1;
            let kj = knot[jdmi];
            let kk = knot[j - 1];
            out.push(if kj == kk { 0.0 } else { 1.0 / (kj - kk) });
            j -= 1;
        }
    }
    out.into_boxed_slice()
}

/// Run only Loop 1 of [`bohm`] (the u-independent divided differences) on `poles` of stride `dim`.
pub(crate) fn bohm_loop1(degree: i32, knot: &[f64], dim: usize, poles: &mut [f64]) {
    let deg = degree as usize;
    let knot = &knot[..2 * deg];
    let poles = &mut poles[..(deg + 1) * dim];
    for i in 0..deg {
        let mut jdmi = 2 * deg - i;
        let mut j = deg;
        while j > i {
            jdmi -= 1;
            let kj = knot[jdmi];
            let kk = knot[j - 1];
            let coef = if kj == kk { 0.0 } else { 1.0 / (kj - kk) };
            let lo_idx = (j - 1) * dim;
            let (lo, hi) = poles[lo_idx..lo_idx + 2 * dim].split_at_mut(dim);
            for (h, l) in hi.iter_mut().zip(lo.iter()) {
                *h = (*h - *l) * coef;
            }
            j -= 1;
        }
    }
}

/// Run Loop 2 + Loop 3 of [`bohm`] given poles that already underwent [`bohm_loop1`].
#[inline]
pub(crate) fn bohm_loop2_3(u: f64, degree: i32, n: i32, knot: &[f64], dim: usize, poles: &mut [f64]) {
    let deg = degree as usize;
    let min = (if n < degree { n } else { degree }) as usize;
    let knot = &knot[..2 * deg];
    let poles = &mut poles[..(deg + 1) * dim];
    if deg == 1 {
        let coef = u - knot[0];
        if coef != 0.0 {
            let (lo, hi) = poles.split_at_mut(dim);
            for (l, h) in lo.iter_mut().zip(hi.iter()) {
                *l += coef * *h;
            }
        }
        return;
    }
    for i in 0..deg {
        let coef = u - knot[i];
        if coef != 0.0 {
            for j in (0..=i).rev() {
                let lo_idx = j * dim;
                let (lo, hi) = poles[lo_idx..lo_idx + 2 * dim].split_at_mut(dim);
                for (l, h) in lo.iter_mut().zip(hi.iter()) {
                    *l += coef * *h;
                }
            }
        }
    }
    let mut coef = degree as f64;
    let mut dmi = degree;
    let mut pole = dim;
    for _ in 1..=min {
        for x in poles[pole..pole + dim].iter_mut() {
            *x *= coef;
        }
        pole += dim;
        dmi -= 1;
        coef *= dmi as f64;
    }
}

/// [`bohm`] for `dim = 3` or `4` using precomputed `inv_k` from [`bohm_inv_knots`] (zero divisions, 0-ULP identical).
#[inline]
pub(crate) fn bohm_with_inv(u: f64, degree: i32, n: i32, knot: &[f64], inv_k: &[f64], dim: usize, poles: &mut [f64]) {
    match dim {
        3 => bohm_with_inv_const::<3>(u, degree, n, knot, inv_k, poles),
        4 => bohm_with_inv_const::<4>(u, degree, n, knot, inv_k, poles),
        _ => bohm(u, degree, n, knot, dim, poles),
    }
}

#[inline(always)]
fn bohm_with_inv_const<const D: usize>(u: f64, degree: i32, n: i32, knot: &[f64], inv_k: &[f64], poles: &mut [f64]) {
    let deg = degree as usize;
    let min = (if n < degree { n } else { degree }) as usize;
    let knot = &knot[..2 * deg];
    let poles = &mut poles[..(deg + 1) * D];
    let inv_k = &inv_k[..deg * (deg + 1) / 2];
    if min == 1 && deg >= 1 && knot[0] == u && knot[deg - 1] == u {
        let coef = inv_k[deg - 1];
        let df = degree as f64;
        for k in 0..D {
            poles[D + k] = ((poles[D + k] - poles[k]) * coef) * df;
        }
        return;
    }
    let mut ik = 0usize;
    for i in 0..deg {
        let mut j = deg;
        while j > i {
            let coef = inv_k[ik];
            ik += 1;
            let hi = j * D;
            let lo = hi - D;
            for k in 0..D {
                let v = poles[hi + k] - poles[lo + k];
                poles[hi + k] = v * coef;
            }
            j -= 1;
        }
    }
    for i in 0..deg {
        let coef = u - knot[i];
        if coef != 0.0 {
            for j in (0..=i).rev() {
                let lo = j * D;
                let hi = lo + D;
                for k in 0..D {
                    poles[lo + k] += coef * poles[hi + k];
                }
            }
        }
    }
    let mut coef = degree as f64;
    let mut dmi = degree;
    for p in 1..=min {
        let off = p * D;
        for k in 0..D {
            poles[off + k] *= coef;
        }
        dmi -= 1;
        coef *= dmi as f64;
    }
}

/// BSplCLib::BuildKnots: the `2*Degree` knots around span `index` (1-based) into `lk`. With `mults == None`,
/// `knots` are flat knots.
#[inline]
pub fn build_knots(degree: i32, index: i32, periodic: bool, knots: &[f64], mults: Option<&[i32]>, lk: &mut [f64]) {
    match mults {
        None => {
            // knot[i] = Knots(Index - Degree + 1 + i), i.e. knots[Index - Degree + i] 0-based.
            let s = (index - degree) as usize;
            let n = (2 * degree) as usize;
            lk[..n].copy_from_slice(&knots[s..s + n]);
        }
        Some(pmu) => {
            let deg1 = degree - 1;
            let kupper = knots.len() as i32;
            let mlower = 1i32;
            let mupper = pmu.len() as i32;
            let pkn = |i: i32| knots[(i - 1) as usize];
            let mu = |i: i32| pmu[(i - 1) as usize];
            let mut dknot = 0.0;
            let mut ilow = index;
            let mut mlow = 0;
            let mut iupp = index + 1;
            let mut mupp = 0;
            let mut loffset = 0.0;
            let mut uoffset = 0.0;
            let mut getlow = true;
            let mut getupp = true;
            if periodic {
                dknot = pkn(kupper) - pkn(1);
                if iupp > mupper {
                    iupp = mlower + 1;
                    uoffset = dknot;
                }
            }
            for i in 0..degree {
                if getlow {
                    mlow += 1;
                    if mlow > mu(ilow) {
                        mlow = 1;
                        ilow -= 1;
                        getlow = ilow >= mlower;
                        if periodic && !getlow {
                            ilow = mupper - 1;
                            loffset = dknot;
                            getlow = true;
                        }
                    }
                    if getlow {
                        lk[(deg1 - i) as usize] = pkn(ilow) - loffset;
                    }
                }
                if getupp {
                    mupp += 1;
                    if mupp > mu(iupp) {
                        mupp = 1;
                        iupp += 1;
                        getupp = iupp <= mupper;
                        if periodic && !getupp {
                            iupp = mlower + 1;
                            uoffset = dknot;
                            getupp = true;
                        }
                    }
                    if getupp {
                        lk[(degree + i) as usize] = pkn(iupp) + uoffset;
                    }
                }
            }
        }
    }
}

/// BSplCLib::PoleIndex: 0-based index of the first pole of span `index` (1-based knot index).
#[inline]
pub fn pole_index(degree: i32, index: i32, periodic: bool, mults: &[i32]) -> i32 {
    let mut p = 0;
    for &m in &mults[..index as usize] {
        p += m;
    }
    if periodic {
        p -= mults[0];
    } else {
        p -= degree + 1;
    }
    p
}

/// BSplCLib::BuildBoor: copies `Length+1` poles from pole `index` (0-based, wrapping) into the interleaved array.
pub fn build_boor(index: i32, length: i32, dim: usize, poles: &[f64], lp: &mut [f64]) {
    let mut ip = index as usize * dim; // 0-based position in poles
    let mut out = 0usize;
    for _ in 0..length + 1 {
        for k in 0..dim {
            lp[out + k] = poles[ip];
            ip += 1;
            if ip >= poles.len() {
                ip = 0;
            }
        }
        out += 2 * dim;
    }
}

/// BSplCLib::BoorIndex.
#[inline]
pub fn boor_index(index: i32, length: i32, depth: i32) -> i32 {
    if index <= depth {
        index
    } else if index <= length {
        2 * index - depth
    } else {
        length + index - depth
    }
}

/// BSplCLib::GetPole: copies pole `index` of the Boor array to `pole[position..]` (1-based `position`, wraps to 1).
pub fn get_pole(index: i32, length: i32, depth: i32, dim: usize, lp: &[f64], position: &mut i32, pole: &mut [f64]) {
    let src = boor_index(index, length, depth) as usize * dim;
    for k in 0..dim {
        pole[(*position - 1) as usize] = lp[src + k];
        *position += 1;
    }
    if *position > pole.len() as i32 {
        *position = 1;
    }
}

// =====================================================================================================
// Curve evaluation (BSplCLib::D0..DN for 1D, 2D and 3D poles)
// =====================================================================================================

/// The local stack buffers of an evaluation (BSplCLib_DataContainer_T), sized for degrees up to `NK/2`.
struct Local<const NP: usize, const NK: usize> {
    poles: [f64; NP],
    knots: [f64; NK],
}

impl<const NP: usize, const NK: usize> Local<NP, NK> {
    #[inline(always)]
    fn new() -> Self {
        Self { poles: [0.0; NP], knots: [0.0; NK] }
    }
}

/// BSplCLib::BuildEval: the `Degree+1` poles from pole `index` (0-based, wrapping), homogeneous when weighted.
#[inline(always)]
pub fn build_eval<P: Coords<D>, const D: usize>(degree: i32, index: i32, poles: &[P], weights: Option<&[f64]>, lp: &mut [f64]) {
    let n = poles.len();
    let mut ip = index as usize;
    if ip >= n {
        ip %= n;
    }
    match weights {
        None => {
            let mut o = 0;
            for _ in 0..=degree {
                let c = poles[ip].coords();
                for k in 0..D {
                    // PointToCoords(pole, P, 0): 2D/3D add 0 (turns -0 into +0); the 1D path copies.
                    lp[o + k] = if D == 1 { c[k] } else { c[k] + 0.0 };
                }
                o += D;
                ip += 1;
                if ip >= n {
                    ip = 0;
                }
            }
        }
        Some(w) => {
            let mut o = 0;
            for _ in 0..=degree {
                let c = poles[ip].coords();
                let wv = w[ip];
                lp[o + D] = wv;
                for k in 0..D {
                    lp[o + k] = c[k] * wv;
                }
                o += D + 1;
                ip += 1;
                if ip >= n {
                    ip = 0;
                }
            }
        }
    }
}

/// PrepareEval: locate, build the local knots and poles. Returns (u, rational, dim).
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn prepare_eval<P: Coords<D>, const D: usize>(
    u: f64,
    index: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: Option<&[i32]>,
    lp: &mut [f64],
    lk: &mut [f64],
) -> (f64, bool, usize) {
    let (mut index, u) = locate_parameter(degree, knots, mults, u, periodic, index);
    build_knots(degree, index, periodic, knots, mults, lk);
    match mults {
        None => index -= 1 + degree,
        Some(m) => index = pole_index(degree, index, periodic, m),
    }
    let rational = match weights {
        Some(w) => {
            let wl = 1 + index;
            is_rational(w, wl, wl + degree)
        }
        None => false,
    };
    if rational {
        build_eval::<P, D>(degree, index, poles, weights, lp);
        (u, true, D + 1)
    } else {
        build_eval::<P, D>(degree, index, poles, None, lp);
        (u, false, D)
    }
}

/// Runs `$body` with local buffers sized for the degree (small degrees avoid clearing large stack arrays).
macro_rules! with_local {
    ($degree:expr, |$l:ident| $body:expr) => {{
        if $degree <= 3 {
            let mut $l = Local::<16, 6>::new();
            $body
        } else if $degree <= 9 {
            let mut $l = Local::<40, 18>::new();
            $body
        } else {
            let mut $l = Local::<{ (MAX_DEGREE + 1) * 4 }, { 2 * MAX_DEGREE }>::new();
            $body
        }
    }};
}

#[inline(always)]
fn arr<const D: usize>(s: &[f64]) -> [f64; D] {
    let mut a = [0.0; D];
    a.copy_from_slice(&s[..D]);
    a
}

/// BSplCLib::D0: the point at `u`. `index` is the starting knot index guess (0 to locate). With `mults`
/// given `knots` are distinct knots, else flat knots. `weights` makes the curve rational.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn d0<P: Coords<D>, const D: usize>(
    u: f64,
    index: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: Option<&[i32]>,
) -> Result<[f64; D], Error> {
    validate_degree(degree)?;
    Ok(with_local!(degree, |l| {
        let (u, rational, dim) = prepare_eval::<P, D>(u, index, degree, periodic, poles, weights, knots, mults, &mut l.poles, &mut l.knots);
        eval(u, degree, &l.knots, dim, &mut l.poles);
        let mut p = [0.0; D];
        if rational {
            let w = l.poles[D];
            for k in 0..D {
                p[k] = l.poles[k] / w;
            }
        } else {
            p.copy_from_slice(&l.poles[..D]);
        }
        p
    }))
}

/// BSplCLib::D1: point and first derivative.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn d1<P: Coords<D>, const D: usize>(
    u: f64,
    index: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: Option<&[i32]>,
) -> Result<([f64; D], [f64; D]), Error> {
    validate_degree(degree)?;
    Ok(with_local!(degree, |l| {
        let (u, rational, dim) = prepare_eval::<P, D>(u, index, degree, periodic, poles, weights, knots, mults, &mut l.poles, &mut l.knots);
        bohm(u, degree, 1, &l.knots, dim, &mut l.poles);
        if rational {
            let mut ders = [0.0; 16];
            plib::rational_derivative(degree, 1, D as i32, &l.poles, &mut ders, true);
            (arr::<D>(&ders), arr::<D>(&ders[D..]))
        } else {
            (arr::<D>(&l.poles), arr::<D>(&l.poles[D..]))
        }
    }))
}

/// BSplCLib::D2: point, first and second derivatives.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn d2<P: Coords<D>, const D: usize>(
    u: f64,
    index: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: Option<&[i32]>,
) -> Result<([f64; D], [f64; D], [f64; D]), Error> {
    validate_degree(degree)?;
    Ok(with_local!(degree, |l| {
        let (u, rational, dim) = prepare_eval::<P, D>(u, index, degree, periodic, poles, weights, knots, mults, &mut l.poles, &mut l.knots);
        bohm(u, degree, 2, &l.knots, dim, &mut l.poles);
        if rational {
            let mut ders = [0.0; 16];
            plib::rational_derivative(degree, 2, D as i32, &l.poles, &mut ders, true);
            (arr::<D>(&ders), arr::<D>(&ders[D..]), arr::<D>(&ders[2 * D..]))
        } else {
            let v2 = if degree < 2 { [0.0; D] } else { arr::<D>(&l.poles[2 * D..]) };
            (arr::<D>(&l.poles), arr::<D>(&l.poles[D..]), v2)
        }
    }))
}

/// BSplCLib::D3: point and derivatives 1 to 3.
#[allow(clippy::too_many_arguments)]
#[allow(clippy::type_complexity)]
#[inline]
pub fn d3<P: Coords<D>, const D: usize>(
    u: f64,
    index: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: Option<&[i32]>,
) -> Result<([f64; D], [f64; D], [f64; D], [f64; D]), Error> {
    validate_degree(degree)?;
    Ok(with_local!(degree, |l| {
        let (u, rational, dim) = prepare_eval::<P, D>(u, index, degree, periodic, poles, weights, knots, mults, &mut l.poles, &mut l.knots);
        bohm(u, degree, 3, &l.knots, dim, &mut l.poles);
        if rational {
            let mut ders = [0.0; 16];
            plib::rational_derivative(degree, 3, D as i32, &l.poles, &mut ders, true);
            (arr::<D>(&ders), arr::<D>(&ders[D..]), arr::<D>(&ders[2 * D..]), arr::<D>(&ders[3 * D..]))
        } else {
            let v2 = if degree < 2 { [0.0; D] } else { arr::<D>(&l.poles[2 * D..]) };
            let v3 = if degree < 3 { [0.0; D] } else { arr::<D>(&l.poles[3 * D..]) };
            (arr::<D>(&l.poles), arr::<D>(&l.poles[D..]), v2, v3)
        }
    }))
}

/// BSplCLib::DN: the `n`-th derivative.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn dn<P: Coords<D>, const D: usize>(
    u: f64,
    n: i32,
    index: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: Option<&[i32]>,
) -> Result<[f64; D], Error> {
    validate_degree(degree)?;
    Ok(with_local!(degree, |l| {
        let (u, rational, dim) = prepare_eval::<P, D>(u, index, degree, periodic, poles, weights, knots, mults, &mut l.poles, &mut l.knots);
        bohm(u, degree, n, &l.knots, dim, &mut l.poles);
        if rational {
            let mut v = [0.0; D];
            plib::rational_derivative(degree, n, D as i32, &l.poles, &mut v, false);
            v
        } else if n > degree {
            [0.0; D]
        } else {
            arr::<D>(&l.poles[n as usize * D..])
        }
    }))
}

// ---- Bezier syntax (BSplCLib_BzSyntaxes.cxx): a Bezier curve is a B-spline with knots {0,1}, mults {d+1,d+1}.

/// BSplCLib::D0 for a Bezier curve (poles define the degree).
pub fn bezier_d0<P: Coords<D>, const D: usize>(u: f64, poles: &[P], weights: Option<&[f64]>) -> Result<[f64; D], Error> {
    let deg = poles.len() as i32 - 1;
    d0(u, 1, deg, false, poles, weights, &[0.0, 1.0], Some(&[deg + 1, deg + 1]))
}

/// BSplCLib::D1 for a Bezier curve.
pub fn bezier_d1<P: Coords<D>, const D: usize>(u: f64, poles: &[P], weights: Option<&[f64]>) -> Result<([f64; D], [f64; D]), Error> {
    let deg = poles.len() as i32 - 1;
    d1(u, 1, deg, false, poles, weights, &[0.0, 1.0], Some(&[deg + 1, deg + 1]))
}

/// BSplCLib::D2 for a Bezier curve.
#[allow(clippy::type_complexity)]
pub fn bezier_d2<P: Coords<D>, const D: usize>(u: f64, poles: &[P], weights: Option<&[f64]>) -> Result<([f64; D], [f64; D], [f64; D]), Error> {
    let deg = poles.len() as i32 - 1;
    d2(u, 1, deg, false, poles, weights, &[0.0, 1.0], Some(&[deg + 1, deg + 1]))
}

/// BSplCLib::D3 for a Bezier curve.
#[allow(clippy::type_complexity)]
pub fn bezier_d3<P: Coords<D>, const D: usize>(
    u: f64,
    poles: &[P],
    weights: Option<&[f64]>,
) -> Result<([f64; D], [f64; D], [f64; D], [f64; D]), Error> {
    let deg = poles.len() as i32 - 1;
    d3(u, 1, deg, false, poles, weights, &[0.0, 1.0], Some(&[deg + 1, deg + 1]))
}

// =====================================================================================================
// Polynomial caches (BSplCLib::BuildCache, CacheD0..CacheD3)
// =====================================================================================================

/// BSplCLib::BuildCache (Array1 version): the Taylor coefficients of the span containing `u`, scaled by
/// `span_domain`, into `cache_poles` (`Degree+1` points) and `cache_weights` (when the curve has weights).
#[allow(clippy::too_many_arguments)]
pub fn build_cache<P: Coords<D>, const D: usize>(
    u: f64,
    span_domain: f64,
    periodic: bool,
    degree: i32,
    flat_knots: &[f64],
    poles: &[P],
    weights: Option<&[f64]>,
    cache_poles: &mut [[f64; D]],
    cache_weights: Option<&mut [f64]>,
) -> Result<(), Error> {
    validate_degree(degree)?;
    with_local!(degree, |l| {
        let (u, rational, ldim) = prepare_eval::<P, D>(u, 0, degree, periodic, poles, weights, flat_knots, None, &mut l.poles, &mut l.knots);
        bohm(u, degree, degree, &l.knots, ldim, &mut l.poles);
        let mut value = 1.0;
        let mut index = 0usize;
        if rational {
            for ii in 1..=degree + 1 {
                for k in 0..D {
                    cache_poles[(ii - 1) as usize][k] = l.poles[index + k] * value;
                }
                index += D + 1;
                value *= span_domain / ii as f64;
            }
            let cw = cache_weights.expect("rational curve needs cache weights");
            index = D;
            value = 1.0;
            for ii in 1..=degree + 1 {
                cw[(ii - 1) as usize] = l.poles[index] * value;
                index += D + 1;
                value *= span_domain / ii as f64;
            }
        } else {
            for ii in 1..=degree + 1 {
                for k in 0..D {
                    cache_poles[(ii - 1) as usize][k] = l.poles[index + k] * value;
                }
                index += D;
                value *= span_domain / ii as f64;
            }
            if weights.is_some() {
                if let Some(cw) = cache_weights {
                    for w in cw[..(degree + 1) as usize].iter_mut() {
                        *w = 0.0;
                    }
                    cw[0] = 1.0;
                }
            }
        }
    });
    Ok(())
}

/// BSplCLib::BuildCache (Array2 version, used by BSplCLib_Cache): rows of `Degree+1` Taylor coefficients,
/// each `D` values plus a weight column when `weights` is given. `span_index` is the flat-knot span (1-based).
#[allow(clippy::too_many_arguments)]
pub fn build_cache_array2<P: Coords<D>, const D: usize>(
    parameter: f64,
    span_domain: f64,
    periodic: bool,
    degree: i32,
    span_index: i32,
    flat_knots: &[f64],
    poles: &[P],
    weights: Option<&[f64]>,
    cache: &mut [f64],
) -> Result<(), Error> {
    validate_degree(degree)?;
    with_local!(degree, |l| {
        let (param, rational, dim) =
            prepare_eval::<P, D>(parameter, span_index, degree, periodic, poles, weights, flat_knots, None, &mut l.poles, &mut l.knots);
        let shift = if weights.is_some() && !rational { dim + 1 } else { dim };
        bohm(param, degree, degree, &l.knots, dim, &mut l.poles);
        let mut coeff = 1.0;
        let mut c = 0usize;
        let mut pc = 0usize;
        for i in 0..=degree {
            for j in 0..dim {
                cache[c + j] = l.poles[pc + j] * coeff;
            }
            coeff *= span_domain / (i + 1) as f64;
            pc += dim;
            c += dim;
            if shift > dim {
                cache[c] = 0.0;
                c += 1;
            }
        }
        if shift > dim {
            cache[shift - 1] = 1.0;
        }
    });
    Ok(())
}

/// BSplCLib::CacheD0: point from a cache built by [`build_cache`] at `cache_parameter` with span `span_length`.
pub fn cache_d0<const D: usize>(
    parameter: f64,
    degree: i32,
    cache_parameter: f64,
    span_length: f64,
    poles: &[[f64; D]],
    weights: Option<&[f64]>,
) -> [f64; D] {
    let p = poles.as_flattened();
    let new_param = (parameter - cache_parameter) / span_length;
    let mut point = [0.0; D];
    plib::no_derivative_eval_polynomial(new_param, degree, D as i32, degree * D as i32, p, &mut point);
    if let Some(w) = weights {
        let mut inverse = [0.0];
        plib::no_derivative_eval_polynomial(new_param, degree, 1, degree, w, &mut inverse);
        let inv = 1.0 / inverse[0];
        for x in point.iter_mut() {
            *x *= inv;
        }
    }
    point
}

/// BSplCLib::CacheD1.
pub fn cache_d1<const D: usize>(
    parameter: f64,
    degree: i32,
    cache_parameter: f64,
    span_length: f64,
    poles: &[[f64; D]],
    weights: Option<&[f64]>,
) -> ([f64; D], [f64; D]) {
    let p = poles.as_flattened();
    let mut lp = [0.0; 8];
    let mut lw = [0.0; 2];
    let new_param = (parameter - cache_parameter) / span_length;
    plib::eval_polynomial(new_param, 1, degree, D as i32, p, &mut lp);
    for x in lp[D..2 * D].iter_mut() {
        *x /= span_length;
    }
    if let Some(w) = weights {
        plib::eval_polynomial(new_param, 1, degree, 1, w, &mut lw);
        lw[1] /= span_length;
        plib::rational_derivatives_in_place(1, D as i32, &mut lp, &lw);
    }
    (arr::<D>(&lp), arr::<D>(&lp[D..]))
}

/// BSplCLib::CacheD2.
pub fn cache_d2<const D: usize>(
    parameter: f64,
    degree: i32,
    cache_parameter: f64,
    span_length: f64,
    poles: &[[f64; D]],
    weights: Option<&[f64]>,
) -> ([f64; D], [f64; D], [f64; D]) {
    let p = poles.as_flattened();
    let mut lp = [0.0; 12];
    let mut lw = [0.0; 3];
    let new_param = (parameter - cache_parameter) / span_length;
    plib::eval_polynomial(new_param, 2, degree, D as i32, p, &mut lp);
    let mut factor = 1.0 / span_length;
    let mut index = D;
    let end_index = 2.min(degree);
    for _ in 1..=end_index {
        for x in lp[index..index + D].iter_mut() {
            *x *= factor;
        }
        factor /= span_length;
        index += D;
    }
    let mut index = (degree as usize + 1) * D;
    for _ in degree..2 {
        for x in lp[index..index + D].iter_mut() {
            *x = 0.0;
        }
        index += D;
    }
    if let Some(w) = weights {
        plib::eval_polynomial(new_param, 2, degree, 1, w, &mut lw);
        for ii in degree + 1..=2 {
            lw[ii as usize] = 0.0;
        }
        let mut factor = 1.0 / span_length;
        for ii in 1..=end_index {
            lw[ii as usize] *= factor;
            factor /= span_length;
        }
        plib::rational_derivatives_in_place(2, D as i32, &mut lp, &lw);
    }
    (arr::<D>(&lp), arr::<D>(&lp[D..]), arr::<D>(&lp[2 * D..]))
}

/// BSplCLib::CacheD3.
#[allow(clippy::type_complexity)]
pub fn cache_d3<const D: usize>(
    parameter: f64,
    degree: i32,
    cache_parameter: f64,
    span_length: f64,
    poles: &[[f64; D]],
    weights: Option<&[f64]>,
) -> ([f64; D], [f64; D], [f64; D], [f64; D]) {
    let p = poles.as_flattened();
    let mut lp = [0.0; 16];
    let mut lw = [0.0; 4];
    let new_param = (parameter - cache_parameter) / span_length;
    plib::eval_polynomial(new_param, 3, degree, D as i32, p, &mut lp);
    let mut index = (degree as usize + 1) * D;
    for _ in degree..3 {
        for x in lp[index..index + D].iter_mut() {
            *x = 0.0;
        }
        index += D;
    }
    let mut factor = 1.0 / span_length;
    let mut index = D;
    let end_index = 3.min(degree);
    for _ in 1..=end_index {
        for x in lp[index..index + D].iter_mut() {
            *x *= factor;
        }
        factor /= span_length;
        index += D;
    }
    if let Some(w) = weights {
        plib::eval_polynomial(new_param, 3, degree, 1, w, &mut lw);
        let mut factor = 1.0 / span_length;
        for ii in 1..=end_index {
            lw[ii as usize] *= factor;
            factor /= span_length;
        }
        for ii in degree + 1..=3 {
            lw[ii as usize] = 0.0;
        }
        plib::rational_derivatives_in_place(3, D as i32, &mut lp, &lw);
    }
    (arr::<D>(&lp), arr::<D>(&lp[D..]), arr::<D>(&lp[2 * D..]), arr::<D>(&lp[3 * D..]))
}

/// BSplCLib::PolesCoefficients for a Bezier curve: the power-basis coefficients on [0, 1].
pub fn poles_coefficients<P: Coords<D>, const D: usize>(
    poles: &[P],
    weights: Option<&[f64]>,
    cache_poles: &mut [[f64; D]],
    cache_weights: Option<&mut [f64]>,
) -> Result<(), Error> {
    let deg = poles.len() as i32 - 1;
    build_cache(0.0, 1.0, false, deg, flat_bezier_knots(deg), poles, weights, cache_poles, cache_weights)
}

// =====================================================================================================
// Knot insertion and removal, degree elevation, unperiodize, trimming (flat arrays of dimension `dim`)
// =====================================================================================================

/// BSplCLib::PrepareInsertKnots: the sizes of the result of [`insert_knots`], or None when the knots to add are
/// out of the parametric range (or not sorted). Returns (NbPoles, NbKnots).
#[allow(clippy::too_many_arguments)]
pub fn prepare_insert_knots(
    degree: i32,
    periodic: bool,
    knots: &[f64],
    mults: &[i32],
    add_knots: &[f64],
    add_mults: Option<&[i32]>,
    tolerance: f64,
    add: bool,
) -> Option<(i32, i32)> {
    let kn = |i: i32| knots[(i - 1) as usize];
    let mu = |i: i32| mults[(i - 1) as usize];
    let ak_ = |i: i32| add_knots[(i - 1) as usize];
    let kupper = knots.len() as i32;
    let akupper = add_knots.len() as i32;
    let (first, last) = if periodic { (1, kupper) } else { (first_u_knot_index(degree, mults), last_u_knot_index(degree, mults)) };
    let adelta_k1 = kn(first) - ak_(1);
    let adelta_k2 = ak_(akupper) - kn(last);
    if adelta_k1 > tolerance || adelta_k2 > tolerance {
        return None;
    }
    let mut sigma = 0;
    let mut nb_knots = 0;
    let mut k = 0;
    let mut ak = 1;
    if periodic && add_knots.len() > 1 && adelta_k1.abs() <= f64::MIN_POSITIVE && adelta_k2.abs() <= f64::MIN_POSITIVE {
        ak += 1;
    }
    let mut last_knot_mult = mu(kupper);
    let mut oldau = ak_(ak);
    while ak <= akupper {
        let au = ak_(ak);
        if au < oldau {
            return None;
        }
        oldau = au;
        let eps = tolerance.max(epsilon(au));
        while k < kupper && kn(k + 1) - au <= eps {
            k += 1;
            nb_knots += 1;
            sigma += mu(k);
        }
        let mut amult = match add_mults {
            None => 1,
            Some(am) => 0.max(am[(ak - 1) as usize]),
        };
        while ak < akupper && (au - ak_(ak + 1)).abs() <= eps {
            ak += 1;
            if add {
                match add_mults {
                    None => amult += 1,
                    Some(am) => amult += 0.max(am[(ak - 1) as usize]),
                }
            }
        }
        // Knots(k) with k == 0 would read before the array in OCCT; valid inputs never get there.
        if k >= 1 && (au - kn(k)).abs() <= eps {
            let mult = mu(k);
            if add {
                if mult + amult > degree {
                    amult = 0.max(degree - mult);
                }
                sigma += amult;
            } else if amult > mult {
                if amult > degree {
                    amult = degree;
                }
                if k == kupper && periodic {
                    last_knot_mult = amult.max(mult);
                    sigma += 2 * (last_knot_mult - mult);
                } else {
                    sigma += amult - mult;
                }
            }
        } else if amult > 0 {
            if amult > degree {
                amult = degree;
            }
            nb_knots += 1;
            sigma += amult;
        }
        ak += 1;
    }
    while k < kupper {
        k += 1;
        nb_knots += 1;
        sigma += mu(k);
    }
    let nb_poles = if periodic { sigma - last_knot_mult } else { sigma - degree - 1 };
    Some((nb_poles, nb_knots))
}

/// The static Copy of BSplCLib.cxx: copies `n` values with wrap-around; `old_first`/`new_first` are 1-based and
/// updated.
fn copy_wrap(n: i32, old_first: &mut i32, old: &[f64], new_first: &mut i32, new: &mut [f64]) {
    let ol = old.len() as i32;
    let nl = new.len() as i32;
    *old_first = 1 + (*old_first - 1) % ol;
    *new_first = 1 + (*new_first - 1) % nl;
    for _ in 1..=n {
        new[(*new_first - 1) as usize] = old[(*old_first - 1) as usize];
        *old_first += 1;
        if *old_first > ol {
            *old_first = 1;
        }
        *new_first += 1;
        if *new_first > nl {
            *new_first = 1;
        }
    }
}

/// A stack buffer with a heap fallback (NCollection_LocalArray).
/// Small requests only clear 32 doubles: OCCT's buffer is uninitialised, ours must be written once, so the
/// cost of clearing a large stack array on every call is avoided for the common low degrees.
pub(crate) enum LocalArray<const N: usize> {
    Small([f64; 32]),
    Stack([f64; N]),
    Heap(Vec<f64>),
}

impl<const N: usize> LocalArray<N> {
    #[inline(always)]
    pub(crate) fn new(n: usize) -> Self {
        if n <= 32 {
            LocalArray::Small([0.0; 32])
        } else if n <= N {
            LocalArray::Stack([0.0; N])
        } else {
            LocalArray::Heap(vec![0.0; n])
        }
    }
    #[inline(always)]
    pub(crate) fn s(&mut self) -> &mut [f64] {
        match self {
            LocalArray::Small(a) => &mut a[..],
            LocalArray::Stack(a) => &mut a[..],
            LocalArray::Heap(v) => &mut v[..],
        }
    }
}

/// BSplCLib::InsertKnots (flat poles of dimension `dim`). Output arrays are sized by [`prepare_insert_knots`].
/// `mults_in` and `new_mults` may not alias here; see [`increase_degree`] for the one OCCT caller that aliases them.
#[allow(clippy::too_many_arguments)]
pub fn insert_knots(
    degree: i32,
    periodic: bool,
    dim: usize,
    poles: &[f64],
    knots: &[f64],
    mults: &[i32],
    add_knots: &[f64],
    add_mults: Option<&[i32]>,
    new_poles: &mut [f64],
    new_knots: &mut [f64],
    new_mults: &mut [i32],
    tolerance: f64,
    add: bool,
) {
    let mut lknots = LocalArray::<64>::new((2 * degree) as usize);
    let mut lpoles = LocalArray::<256>::new((2 * degree as usize + 1) * dim);
    let lknots = lknots.s();
    let lpoles = lpoles.s();
    let kupper = knots.len() as i32;
    let kn = |i: i32| knots[(i - 1) as usize];
    let mu = |i: i32| mults[(i - 1) as usize];
    let pupper = poles.len() as i32;
    let d = dim as i32;

    let mut curk = 0i32;
    let mut curnk = 0i32;
    let mut curp = 1i32;
    let mut curnp = 1i32;
    let mut index = if periodic { -mults[0] } else { -degree - 1 };
    let mut firstmult = 0;

    for kn_i in 1..=add_knots.len() as i32 {
        let u = add_knots[(kn_i - 1) as usize];
        let eps = tolerance.max(epsilon(u));
        while curk < kupper && kn(curk + 1) - u <= eps {
            curk += 1;
            curnk += 1;
            new_knots[(curnk - 1) as usize] = kn(curk);
            new_mults[(curnk - 1) as usize] = mu(curk);
            index += mu(curk);
        }
        // slices of the new knots/mults at the current size of the new curve
        let i_up = curnk + kupper - curk;
        {
            let nknots = &mut new_knots[..i_up as usize];
            let nmults = &mut new_mults[..i_up as usize];
            let mut k = curk;
            let mut i = curnk;
            let mut mult = 0;
            while mult < degree && k < kupper {
                k += 1;
                i += 1;
                nknots[(i - 1) as usize] = kn(k);
                nmults[(i - 1) as usize] = mu(k);
                mult += mu(k);
            }
            if periodic {
                let mut mult = 0;
                let mut k = kupper;
                let mut i = i_up;
                while mult < degree && i > curnk {
                    nknots[(i - 1) as usize] = kn(k);
                    nmults[(i - 1) as usize] = mu(k);
                    mult += mu(k);
                    k -= 1;
                    i -= 1;
                }
                nmults[(i_up - 1) as usize] = nmults[0];
            }
        }
        // NewKnots(0) would be read before the array in OCCT; valid inputs never get there.
        let sameknot = curnk >= 1 && (u - new_knots[(curnk - 1) as usize]).abs() <= eps;
        let length = if sameknot { 0.max(degree - new_mults[(curnk - 1) as usize]) } else { degree };
        let mut depth = match add_mults {
            None => 1,
            Some(am) => degree.min(am[(kn_i - 1) as usize]),
        };
        if sameknot {
            let nm = new_mults[(curnk - 1) as usize];
            if add {
                if nm + depth > degree {
                    depth = degree - nm;
                }
            } else {
                depth = 0.max(depth - nm);
            }
            if periodic && (curk == 1 || curk == kupper) {
                if firstmult == 0 {
                    firstmult += depth;
                }
                depth = 0;
            }
        }
        if depth <= 0 {
            continue;
        }
        build_knots(degree, curnk, periodic, &new_knots[..i_up as usize], Some(&new_mults[..i_up as usize]), lknots);

        // copy the poles
        let mut need = 1 + (index + length + 1) * d - curnp;
        need = need.min(pupper - curp + 1);
        let mut p = curp;
        let mut np = curnp;
        copy_wrap(need, &mut p, poles, &mut np, new_poles);
        curp += need;
        curnp += need;

        build_boor(index, length, dim, &new_poles[..(curnp - 1) as usize], lpoles);
        boor_scheme(u, degree, lknots, dim, lpoles, depth, length);

        curnp += depth * d;
        let mut np = 1 + (index + 1) * d;
        {
            let the_poles = &mut new_poles[..(curnp - 1) as usize];
            for i in 1..=length + depth {
                get_pole(i, length, depth, dim, lpoles, &mut np, the_poles);
            }
        }
        index += depth;
        if sameknot {
            new_mults[(curnk - 1) as usize] += depth;
        } else {
            curnk += 1;
            new_knots[(curnk - 1) as usize] = u;
            new_mults[(curnk - 1) as usize] = depth;
        }
    }

    copy_wrap(pupper - curp + 1, &mut curp, poles, &mut curnp, new_poles);
    while curk < kupper {
        curk += 1;
        curnk += 1;
        new_knots[(curnk - 1) as usize] = kn(curk);
        new_mults[(curnk - 1) as usize] = mu(curk);
    }

    if firstmult > 0 {
        let curnk = 1;
        if new_mults[0] + firstmult > degree {
            firstmult = degree - new_mults[0];
        }
        if firstmult > 0 {
            let length = degree - new_mults[0];
            let depth = firstmult;
            build_knots(degree, curnk, periodic, new_knots, Some(new_mults), lknots);
            let up = new_poles.len() - (depth * d) as usize;
            build_boor(0, length, dim, &new_poles[..up], lpoles);
            boor_scheme(new_knots[0], degree, lknots, dim, lpoles, depth, length);
            let mut np = 1;
            for i in depth..length + depth {
                get_pole(i, length, depth, dim, lpoles, &mut np, new_poles);
            }
            let mut np = new_poles.len() as i32 - depth * d + 1;
            for i in 0..depth {
                get_pole(i, length, depth, dim, lpoles, &mut np, new_poles);
            }
            new_mults[0] += depth;
            let nl = new_mults.len() - 1;
            new_mults[nl] += depth;
        }
    }
}

/// BSplCLib::RemoveKnot (flat poles): lowers the multiplicity of knot `index` (1-based) to `mult` if the curve
/// stays within `tolerance`. Outputs: `new_poles` has `(NbPoles - (Mults(index) - mult)) * dim` values,
/// `new_knots`/`new_mults` one knot less when `mult == 0`.
#[allow(clippy::too_many_arguments)]
pub fn remove_knot(
    index: i32,
    mult: i32,
    degree: i32,
    periodic: bool,
    dim: usize,
    poles: &[f64],
    knots: &[f64],
    mults: &[i32],
    new_poles: &mut [f64],
    new_knots: &mut [f64],
    new_mults: &mut [i32],
    tolerance: f64,
) -> bool {
    let kupper = knots.len() as i32;
    let (first, last) = if periodic {
        (1, kupper)
    } else {
        (first_u_knot_index(degree, mults) + 1, last_u_knot_index(degree, mults) - 1)
    };
    if index < first || index > last {
        return false;
    }
    let the_index = if periodic && index == first { last } else { index };
    let depth = mults[(the_index - 1) as usize] - mult;
    let length = degree - mult;
    let d = dim as i32;

    let mut lknots = LocalArray::<128>::new((4 * degree) as usize);
    let mut lpoles = LocalArray::<256>::new((2 * degree as usize + 1) * dim);
    let lknots = lknots.s();
    let lpoles = lpoles.s();

    build_knots(degree, the_index - 1, periodic, knots, Some(mults), lknots);
    let mut pindex = pole_index(degree, the_index - 1, periodic, mults);
    build_knots(degree, the_index, periodic, knots, Some(mults), &mut lknots[(2 * degree) as usize..]);
    pindex += mult;
    for i in 0..(degree - mult) as usize {
        lknots[i] = lknots[i + mult as usize];
    }
    for i in (degree - mult) as usize..(2 * degree) as usize {
        lknots[i] = lknots[2 * degree as usize + i];
    }

    let pupper = poles.len() as i32;
    let mut p = 1 + pindex * d;
    for i in 0..=length + depth {
        let j = (d * boor_index(i, length, depth)) as usize;
        for k in 0..dim {
            lpoles[j + k] = poles[(p - 1) as usize + k];
        }
        p += d;
        if p > pupper {
            p = 1;
        }
    }

    let result = anti_boor_scheme(knots[(the_index - 1) as usize], degree, lknots, dim, lpoles, depth, length, tolerance);
    if result {
        let mut p = 1;
        let mut np = 1;
        copy_wrap((pindex + 1) * d, &mut p, poles, &mut np, new_poles);
        for i in 1..=length {
            get_pole(i, length, 0, dim, lpoles, &mut np, new_poles);
        }
        p += (length + depth) * d;
        if p != 1 {
            let i = pupper - p + 1;
            copy_wrap(i, &mut p, poles, &mut np, new_poles);
        }
        if mult > 0 {
            new_knots.copy_from_slice(knots);
            new_mults.copy_from_slice(mults);
            new_mults[(the_index - 1) as usize] = mult;
            if periodic {
                if the_index == first {
                    new_mults[(last - 1) as usize] = mult;
                }
                if the_index == last {
                    new_mults[(first - 1) as usize] = mult;
                }
            }
        } else if !periodic || (the_index != first && the_index != last) {
            for i in 1..the_index {
                new_knots[(i - 1) as usize] = knots[(i - 1) as usize];
                new_mults[(i - 1) as usize] = mults[(i - 1) as usize];
            }
            for i in the_index + 1..=kupper {
                new_knots[(i - 2) as usize] = knots[(i - 1) as usize];
                new_mults[(i - 2) as usize] = mults[(i - 1) as usize];
            }
        } else {
            for i in first..last - 1 {
                new_knots[(i - 1) as usize] = knots[i as usize];
                new_mults[(i - 1) as usize] = mults[i as usize];
            }
            new_knots[(last - 2) as usize] = new_knots[(first - 1) as usize] + knots[(last - 1) as usize] - knots[(first - 1) as usize];
            new_mults[(last - 2) as usize] = new_mults[(first - 1) as usize];
        }
    }
    result
}

/// BSplCLib::IncreaseDegreeCountKnots: the number of knots after [`increase_degree`].
pub fn increase_degree_count_knots(degree: i32, new_degree: i32, periodic: bool, mults: &[i32]) -> i32 {
    if periodic {
        return mults.len() as i32;
    }
    let f = first_u_knot_index(degree, mults);
    let l = last_u_knot_index(degree, mults);
    let step = new_degree - degree;
    let mut removed = 0;
    let mut i = 1;
    let mut m = degree + (f - i + 1) * step + 1;
    while m > new_degree + 1 {
        removed += 1;
        m -= mults[(i - 1) as usize] + step;
        i += 1;
    }
    if m < new_degree + 1 {
        removed -= 1;
    }
    let mut i = mults.len() as i32;
    let mut m = degree + (i - l + 1) * step + 1;
    while m > new_degree + 1 {
        removed += 1;
        m -= mults[(i - 1) as usize] + step;
        i -= 1;
    }
    if m < new_degree + 1 {
        removed -= 1;
    }
    mults.len() as i32 - removed
}

/// BSplCLib::IncreaseDegree (flat poles): degree elevation by averaging (Prautzsch). Outputs are sized with
/// [`increase_degree_count_knots`] and [`nb_poles`] of the result.
#[allow(clippy::too_many_arguments)]
pub fn increase_degree(
    degree: i32,
    new_degree: i32,
    periodic: bool,
    dim: usize,
    poles: &[f64],
    knots: &[f64],
    mults: &[i32],
    new_poles: &mut [f64],
    new_knots: &mut [f64],
    new_mults: &mut [i32],
) {
    let d = dim as i32;
    let mut pf = 0;
    let mut pl = 0;
    let mut nbwknots = knots.len() as i32;
    let f = first_u_knot_index(degree, mults);
    let l = last_u_knot_index(degree, mults);
    let mupper = mults.len() as i32;
    let mu = |i: i32| mults[(i - 1) as usize];
    if periodic {
        nbwknots += f - 1;
        pf = -degree - 1;
        for i in 1..=f {
            pf += mu(i);
        }
        nbwknots += mupper - l;
        pl = -degree - 1;
        for i in l..=mupper {
            pl += mu(i);
        }
    }
    let nbw = nbwknots as usize;
    let mut wknots = vec![0.0; nbw];
    let mut wmults = vec![0i32; nbw];
    if !periodic {
        wknots.copy_from_slice(knots);
        wmults.copy_from_slice(mults);
    } else {
        let kupper = knots.len() as i32;
        let period = knots[knots.len() - 1] - knots[0];
        let mut i = 0usize;
        for k in l..kupper {
            wknots[i] = knots[(k - 1) as usize] - period;
            wmults[i] = mu(k);
            i += 1;
        }
        for k in 1..=kupper {
            wknots[i] = knots[(k - 1) as usize];
            wmults[i] = mu(k);
            i += 1;
        }
        for k in 2..=f {
            wknots[i] = knots[(k - 1) as usize] + period;
            wmults[i] = mu(k);
            i += 1;
        }
    }
    pf += degree + 1 - wmults[0];
    wmults[0] = degree + 1;
    pl += degree + 1 - wmults[nbw - 1];
    wmults[nbw - 1] = degree + 1;

    let mut nbwpoles: i32 = wmults.iter().sum();
    nbwpoles -= degree + 1;
    let nbwp_max = nbwpoles + (nbwknots - 1) * (new_degree - degree);
    let mut wpoles = vec![0.0; (nbwp_max * d) as usize];
    // wpoles(i), 1-based: zeros, poles (wrapping), zeros.
    let mut k = 1usize;
    for i in (pf * d + 1)..=((nbwpoles - pl) * d) {
        wpoles[(i - 1) as usize] = poles[k - 1];
        k += 1;
        if k > poles.len() {
            k = 1;
        }
    }

    let mut tempc1 = vec![0.0; (nbwp_max * d) as usize];
    let mut tempc2 = vec![0.0; (nbwp_max * d) as usize];
    let mut iknots = vec![0.0; nbw];
    let mut nknots = vec![0.0; nbw];
    let mut nwpoles = vec![0.0; (nbwp_max * d) as usize];
    let mut mults_in = vec![0i32; nbw];

    let mut nbwp = nbwpoles;
    for cur_deg in degree..new_degree {
        let nbp = nbwp;
        nbwp = nbp + nbwknots - 1;
        for x in nwpoles[..(nbwp * d) as usize].iter_mut() {
            *x = 0.0;
        }
        for step in 0..=cur_deg {
            if step != 0 {
                for m in wmults.iter_mut() {
                    *m -= 1;
                }
            }
            let mut offset = 0usize;
            for i in 0..nbp as usize {
                offset += 1;
                // wpoles(NewPoles.Lower() + i*Dimension + k): NewPoles.Lower() is 1.
                tempc1[(offset - 1) * dim..offset * dim].copy_from_slice(&wpoles[i * dim..(i + 1) * dim]);
                if i as i32 % (cur_deg + 1) == step {
                    offset += 1;
                    tempc1[(offset - 1) * dim..offset * dim].copy_from_slice(&wpoles[i * dim..(i + 1) * dim]);
                }
            }
            let mut stepmult = step + 1;
            let mut nbknots = 0usize;
            let mut smult = 0;
            for k in 0..nbw {
                smult += wmults[k];
                if smult >= stepmult {
                    stepmult += cur_deg + 1;
                    wmults[k] += 1;
                } else {
                    iknots[nbknots] = wknots[k];
                    nbknots += 1;
                }
            }
            if nbknots > 0 {
                // OCCT passes wmults as both Mults and NewMults. Every inserted knot already exists, so each
                // multiplicity is written at the index it is read from and never read again once raised:
                // reading from a snapshot is equivalent.
                mults_in.copy_from_slice(&wmults);
                insert_knots(
                    cur_deg + 1,
                    false,
                    dim,
                    &tempc1[..offset * dim],
                    &wknots,
                    &mults_in,
                    &iknots[..nbknots],
                    None,
                    &mut tempc2[..(nbwp * d) as usize],
                    &mut nknots,
                    &mut wmults,
                    0.0,
                    true,
                );
                for i in 0..(nbwp * d) as usize {
                    nwpoles[i] += tempc2[i];
                }
            } else {
                for i in 0..(nbwp * d) as usize {
                    nwpoles[i] += tempc1[i];
                }
            }
        }
        let div = (cur_deg + 1) as f64;
        for i in 0..(nbwp * d) as usize {
            wpoles[i] = nwpoles[i] / div;
        }
    }

    let firstknot = if periodic { mupper - l + 1 } else { f };
    let mut m = 0;
    for k in 1..=firstknot {
        m += wmults[(k - 1) as usize];
    }
    let mut k = 1i32;
    let mut pf = 0;
    while m > new_degree + 1 {
        k += 1;
        m -= wmults[(k - 1) as usize];
        pf += wmults[(k - 1) as usize];
    }
    if m < new_degree + 1 {
        k -= 1;
        wmults[(k - 1) as usize] += m - new_degree - 1;
        pf += m - new_degree - 1;
    }
    if periodic {
        k = firstknot;
    }
    for i in 0..new_knots.len() {
        new_knots[i] = wknots[(k - 1) as usize];
        new_mults[i] = wmults[(k - 1) as usize];
        k += 1;
    }
    let mut pf = pf * d;
    for x in new_poles.iter_mut() {
        pf += 1;
        *x = wpoles[(pf - 1) as usize];
    }
}

/// BSplCLib::PrepareUnperiodize: returns (NbKnots, NbPoles) of the non-periodic curve.
pub fn prepare_unperiodize(degree: i32, mults: &[i32]) -> (i32, i32) {
    let mu = |i: i32| mults[(i - 1) as usize];
    let mupper = mults.len() as i32;
    let mut nb_knots = mupper;
    let mut nb_poles = -degree - 1;
    for &m in mults {
        nb_poles += m;
    }
    let mut sigma = mu(1);
    let mut k = mupper - 1;
    while sigma < degree + 1 {
        sigma += mu(k);
        nb_poles += mu(k);
        k -= 1;
        nb_knots += 1;
    }
    if sigma > degree + 1 {
        nb_poles -= sigma - degree - 1;
    }
    let mut sigma = mu(mupper);
    let mut k = 2;
    while sigma < degree + 1 {
        sigma += mu(k);
        nb_poles += mu(k);
        k += 1;
        nb_knots += 1;
    }
    if sigma > degree + 1 {
        nb_poles -= sigma - degree - 1;
    }
    (nb_knots, nb_poles)
}

/// BSplCLib::Unperiodize (flat poles; `new_poles.len()` is NbPoles * dim from [`prepare_unperiodize`]).
pub fn unperiodize(degree: i32, mults: &[i32], knots: &[f64], poles: &[f64], new_mults: &mut [i32], new_knots: &mut [f64], new_poles: &mut [f64]) {
    let mu = |i: i32| mults[(i - 1) as usize];
    let mupper = mults.len() as i32;
    let mut sigma = mu(1);
    let mut k = mupper - 1;
    let mut index = 0usize;
    while sigma < degree + 1 {
        sigma += mu(k);
        k -= 1;
        index += 1;
    }
    let period = knots[knots.len() - 1] - knots[0];
    let kl = knots.len();
    new_knots[index..index + kl].copy_from_slice(knots);
    new_mults[index..index + kl].copy_from_slice(mults);
    for k in 1..=index {
        new_knots[k - 1] = new_knots[k + kl - 2] - period;
        new_mults[k - 1] = new_mults[k + kl - 2];
    }
    new_mults[0] -= sigma - degree - 1;
    let mut sigma = new_mults[index + kl - 1];
    for k in (kl + index + 1)..=new_knots.len() {
        new_knots[k - 1] = new_knots[k - kl] + period;
        new_mults[k - 1] = new_mults[k - kl];
        sigma += new_mults[k - kl];
    }
    let nl = new_mults.len();
    new_mults[nl - 1] -= sigma - degree - 1;
    for k in 0..new_poles.len() {
        new_poles[k] = poles[k % poles.len()];
    }
}

/// BSplCLib::PrepareTrimming: returns (NbKnots, NbPoles) of the curve trimmed to [U1, U2].
pub fn prepare_trimming(degree: i32, periodic: bool, knots: &[f64], mults: &[i32], u1: f64, u2: f64) -> (i32, i32) {
    let kupper = knots.len() as i32;
    let _ = degree;
    let (mut index1, _) = locate_parameter_knots(knots, u1, periodic, 1, kupper);
    let (mut index2, _) = locate_parameter_knots(knots, u2, periodic, 1, kupper);
    index1 += 1;
    if (knots[(index2 - 1) as usize] - u2).abs() <= epsilon(u1) {
        index2 -= 1;
    }
    let nb_knots = index2 - index1 + 3;
    let mut nb_poles = degree + 1;
    for i in index1..=index2 {
        nb_poles += mults[(i - 1) as usize];
    }
    (nb_knots, nb_poles)
}

/// BSplCLib::Trimming (flat poles): the part of the curve between U1 and U2. Standard_OutOfRange when the
/// parameters are outside the curve.
#[allow(clippy::too_many_arguments)]
pub fn trimming(
    degree: i32,
    periodic: bool,
    dim: usize,
    knots: &[f64],
    mults: &[i32],
    poles: &[f64],
    u1: f64,
    u2: f64,
    new_knots: &mut [f64],
    new_mults: &mut [i32],
    new_poles: &mut [f64],
) -> Result<(), Error> {
    let kk = [u1, u2];
    let mm = [degree, degree];
    let (nbpoles, nbknots) =
        prepare_insert_knots(degree, periodic, knots, mults, &kk, Some(&mm), epsilon(u1), false).ok_or(Error::OutOfRange("BSplCLib::Trimming"))?;
    let mut temp_poles = vec![0.0; nbpoles as usize * dim];
    let mut temp_knots = vec![0.0; nbknots as usize];
    let mut temp_mults = vec![0i32; nbknots as usize];
    insert_knots(degree, periodic, dim, poles, knots, mults, &kk, Some(&mm), &mut temp_poles, &mut temp_knots, &mut temp_mults, epsilon(u1), false);
    let (kindex, _) = locate_parameter_knots(&temp_knots, u1, periodic, 1, temp_knots.len() as i32);
    let pindex = pole_index(degree, kindex, periodic, &temp_mults) as usize * dim;
    let n = new_poles.len();
    new_poles.copy_from_slice(&temp_poles[pindex..pindex + n]);
    for i in 0..new_knots.len() {
        new_knots[i] = temp_knots[kindex as usize - 1 + i];
        new_mults[i] = temp_mults[kindex as usize - 1 + i];
    }
    new_mults[0] = degree.min(new_mults[0]) + 1;
    let nl = new_mults.len();
    new_mults[nl - 1] = degree.min(new_mults[nl - 1]) + 1;
    Ok(())
}

// =====================================================================================================
// Typed wrappers (BSplCLib_CurveComputation.pxx templates): poles of `D` coordinates plus optional weights are
// flattened to homogeneous coordinates (PLib::SetPoles), processed, and split back (PLib::GetPoles).
// =====================================================================================================

fn to_flat<P: Coords<D>, const D: usize>(poles: &[P], weights: Option<&[f64]>) -> (Vec<f64>, usize) {
    let dim = if weights.is_some() { D + 1 } else { D };
    let mut fp = vec![0.0; dim * poles.len()];
    plib::set_poles::<P, D>(poles, weights, &mut fp);
    (fp, dim)
}

/// BSplCLib::InsertKnots for points (BSplCLib_InsertKnots template).
#[allow(clippy::too_many_arguments)]
pub fn insert_knots_poles<P: Coords<D>, const D: usize>(
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: &[i32],
    add_knots: &[f64],
    add_mults: Option<&[i32]>,
    new_poles: &mut [P],
    new_weights: Option<&mut [f64]>,
    new_knots: &mut [f64],
    new_mults: &mut [i32],
    epsilon: f64,
    add: bool,
) {
    let dim = if weights.is_some() { D + 1 } else { D };
    // OCCT copies the poles into flat local arrays; these live on the stack for the usual sizes.
    with_scratch(dim * poles.len(), |fp| {
        plib::set_poles::<P, D>(poles, weights, fp);
        with_scratch(dim * new_poles.len(), |np| {
            insert_knots(degree, periodic, dim, fp, knots, mults, add_knots, add_mults, np, new_knots, new_mults, epsilon, add);
            plib::get_poles::<P, D>(np, new_poles, new_weights);
        })
    })
}

/// A zeroed scratch slice of `n` doubles: on the stack in two size tiers, else on the heap.
#[inline(always)]
fn with_scratch<R>(n: usize, f: impl FnOnce(&mut [f64]) -> R) -> R {
    if n <= 64 {
        let mut b = [0.0f64; 64];
        f(&mut b[..n])
    } else if n <= 256 {
        let mut b = [0.0f64; 256];
        f(&mut b[..n])
    } else {
        f(&mut vec![0.0; n])
    }
}

/// BSplCLib::InsertKnot: inserts `u` with multiplicity `umult` (new arrays have one more knot slot, unused when
/// the knot exists). Outputs: poles and weights.
#[allow(clippy::too_many_arguments)]
pub fn insert_knot<P: Coords<D>, const D: usize>(
    u: f64,
    umult: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: &[i32],
    new_poles: &mut [P],
    new_weights: Option<&mut [f64]>,
) {
    let n = knots.len() + 1;
    let (mut nk_s, mut nm_s) = ([0.0f64; 32], [0i32; 32]);
    let (mut nk_h, mut nm_h) = (Vec::new(), Vec::new());
    let (nk, nm): (&mut [f64], &mut [i32]) = if n <= 32 {
        (&mut nk_s[..n], &mut nm_s[..n])
    } else {
        nk_h.resize(n, 0.0);
        nm_h.resize(n, 0);
        (&mut nk_h[..], &mut nm_h[..])
    };
    insert_knots_poles::<P, D>(
        degree,
        periodic,
        poles,
        weights,
        knots,
        mults,
        &[u],
        Some(&[umult]),
        new_poles,
        new_weights,
        nk,
        nm,
        epsilon(u),
        true,
    );
}

/// BSplCLib::RaiseMultiplicity: raises knot `knot_index` (1-based) to multiplicity `mult`.
#[allow(clippy::too_many_arguments)]
pub fn raise_multiplicity<P: Coords<D>, const D: usize>(
    knot_index: i32,
    mult: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: &[i32],
    new_poles: &mut [P],
    new_weights: Option<&mut [f64]>,
) {
    let ki = (knot_index - 1) as usize;
    let mut nk = vec![0.0; knots.len()];
    let mut nm = vec![0i32; knots.len()];
    insert_knots_poles::<P, D>(
        degree,
        periodic,
        poles,
        weights,
        knots,
        mults,
        &[knots[ki]],
        Some(&[mult - mults[ki]]),
        new_poles,
        new_weights,
        &mut nk,
        &mut nm,
        epsilon(knots[ki]),
        true,
    );
}

/// BSplCLib::RemoveKnot for points.
#[allow(clippy::too_many_arguments)]
pub fn remove_knot_poles<P: Coords<D>, const D: usize>(
    index: i32,
    mult: i32,
    degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: &[i32],
    new_poles: &mut [P],
    new_weights: Option<&mut [f64]>,
    new_knots: &mut [f64],
    new_mults: &mut [i32],
    tolerance: f64,
) -> bool {
    let (fp, dim) = to_flat::<P, D>(poles, weights);
    let mut np = vec![0.0; dim * new_poles.len()];
    if !remove_knot(index, mult, degree, periodic, dim, &fp, knots, mults, &mut np, new_knots, new_mults, tolerance) {
        return false;
    }
    plib::get_poles::<P, D>(&np, new_poles, new_weights);
    true
}

/// BSplCLib::IncreaseDegree for points.
#[allow(clippy::too_many_arguments)]
pub fn increase_degree_poles<P: Coords<D>, const D: usize>(
    degree: i32,
    new_degree: i32,
    periodic: bool,
    poles: &[P],
    weights: Option<&[f64]>,
    knots: &[f64],
    mults: &[i32],
    new_poles: &mut [P],
    new_weights: Option<&mut [f64]>,
    new_knots: &mut [f64],
    new_mults: &mut [i32],
) {
    let (fp, dim) = to_flat::<P, D>(poles, weights);
    let mut np = vec![0.0; dim * new_poles.len()];
    increase_degree(degree, new_degree, periodic, dim, &fp, knots, mults, &mut np, new_knots, new_mults);
    plib::get_poles::<P, D>(&np, new_poles, new_weights);
}

/// BSplCLib::IncreaseDegree for a Bezier curve (`new_poles` has `new_degree + 1` poles).
pub fn bezier_increase_degree<P: Coords<D>, const D: usize>(
    new_degree: i32,
    poles: &[P],
    weights: Option<&[f64]>,
    new_poles: &mut [P],
    new_weights: Option<&mut [f64]>,
) {
    let deg = poles.len() as i32 - 1;
    let mut nk = [0.0; 2];
    let mut nm = [0i32; 2];
    increase_degree_poles::<P, D>(deg, new_degree, false, poles, weights, &[0.0, 1.0], &[deg + 1, deg + 1], new_poles, new_weights, &mut nk, &mut nm);
}

/// BSplCLib::Unperiodize for points.
#[allow(clippy::too_many_arguments)]
pub fn unperiodize_poles<P: Coords<D>, const D: usize>(
    degree: i32,
    mults: &[i32],
    knots: &[f64],
    poles: &[P],
    weights: Option<&[f64]>,
    new_mults: &mut [i32],
    new_knots: &mut [f64],
    new_poles: &mut [P],
    new_weights: Option<&mut [f64]>,
) {
    let (fp, dim) = to_flat::<P, D>(poles, weights);
    let mut np = vec![0.0; dim * new_poles.len()];
    unperiodize(degree, mults, knots, &fp, new_mults, new_knots, &mut np);
    plib::get_poles::<P, D>(&np, new_poles, new_weights);
}

/// BSplCLib::Trimming for points.
#[allow(clippy::too_many_arguments)]
pub fn trimming_poles<P: Coords<D>, const D: usize>(
    degree: i32,
    periodic: bool,
    knots: &[f64],
    mults: &[i32],
    poles: &[P],
    weights: Option<&[f64]>,
    u1: f64,
    u2: f64,
    new_knots: &mut [f64],
    new_mults: &mut [i32],
    new_poles: &mut [P],
    new_weights: Option<&mut [f64]>,
) -> Result<(), Error> {
    let (fp, dim) = to_flat::<P, D>(poles, weights);
    let mut np = vec![0.0; dim * new_poles.len()];
    trimming(degree, periodic, dim, knots, mults, &fp, u1, u2, new_knots, new_mults, &mut np)?;
    plib::get_poles::<P, D>(&np, new_poles, new_weights);
    Ok(())
}

// =====================================================================================================
// Resolution
// =====================================================================================================

/// BSplCLib::Resolution: the parametric tolerance matching `tolerance3d`, from a bound of the first derivative.
/// `poles` are the raw (not homogeneous) coordinates, `dim` per pole, `num_poles` poles. OCCT's unrolled
/// dimension 2/3/4 branches perform the same operations as its general loop, which this follows.
#[allow(clippy::too_many_arguments)]
pub fn resolution(poles: &[f64], dim: usize, num_poles: i32, weights: Option<&[f64]>, flat_knots: &[f64], degree: i32, tolerance3d: f64) -> f64 {
    let deg1 = degree + 1;
    let deg2 = (degree << 1) + 1;
    let fk = flat_knots;
    let pa = poles;
    let mut max_derivative = 0.0f64;
    let nflat = flat_knots.len() as i32 - deg1;
    match weights {
        Some(wg) => {
            let mut min_weights = wg[0];
            for ii in 1..num_poles as usize {
                let w = wg[ii];
                if w < min_weights {
                    min_weights = w;
                }
            }
            for ii in 1..nflat {
                let ii_index = (ii % num_poles) as usize;
                let ii_in = ii_index * dim;
                let ii_minus = ((ii - 1) % num_poles) as usize;
                let ii_mi = ii_minus * dim;
                let wg_ii_index = wg[ii_index];
                let wg_ii_minus = wg[ii_minus];
                let mut inverse = fk[(ii + degree) as usize] - fk[ii as usize];
                inverse = 1.0e0 / inverse;
                let lower = (ii - deg1).max(0);
                let upper = (deg2 + ii).min(nflat);
                for jj in lower..upper {
                    let jj_index = (jj % num_poles) as usize * dim;
                    let mut value = 0.0e0;
                    for kk in 0..dim {
                        let mut factor = ((pa[jj_index + kk] - pa[ii_in + kk]) * wg_ii_index) - ((pa[jj_index + kk] - pa[ii_mi + kk]) * wg_ii_minus);
                        if factor < 0.0 {
                            factor = -factor;
                        }
                        value += factor;
                    }
                    value *= inverse;
                    if max_derivative < value {
                        max_derivative = value;
                    }
                }
            }
            max_derivative /= min_weights;
        }
        None => {
            for ii in 1..nflat {
                let ii_index = (ii % num_poles) as usize * dim;
                let ii_minus = ((ii - 1) % num_poles) as usize * dim;
                let mut inverse = fk[(ii + degree) as usize] - fk[ii as usize];
                inverse = 1.0e0 / inverse;
                let mut value = 0.0e0;
                for kk in 0..dim {
                    let mut factor = pa[ii_index + kk] - pa[ii_minus + kk];
                    if factor < 0.0 {
                        factor = -factor;
                    }
                    value += factor;
                }
                value *= inverse;
                if max_derivative < value {
                    max_derivative = value;
                }
            }
        }
    }
    max_derivative *= degree as f64;
    if max_derivative > f64::MIN_POSITIVE {
        tolerance3d / max_derivative
    } else {
        tolerance3d / f64::MIN_POSITIVE
    }
}

/// BSplCLib::Resolution for points (`D` coordinates each).
pub fn resolution_poles<P: Coords<D>, const D: usize>(poles: &[P], weights: Option<&[f64]>, flat_knots: &[f64], degree: i32, tolerance3d: f64) -> f64 {
    let mut flat = vec![0.0; poles.len() * D];
    for (c, p) in flat.as_chunks_mut::<D>().0.iter_mut().zip(poles) {
        *c = p.coords();
    }
    resolution(&flat, D, poles.len() as i32, weights, flat_knots, degree, tolerance3d)
}

// =====================================================================================================
// B-spline basis and the extrapolating Eval (BSplCLib_2.cxx, BSplCLib.cxx)
// =====================================================================================================

/// BSplCLib::EvalBsplineBasis: the values and derivatives `0..=min(DerivativeRequest, Order-1)` of the `Order`
/// basis functions non-zero at `parameter`, row-major in `basis` (rows of `ncols >= order` values). Returns the
/// first non-zero basis function index (1-based), or OCCT's error code (1: matrix too small, 2: zero knot span).
pub fn eval_bspline_basis(
    derivative_request: i32,
    order: i32,
    flat_knots: &[f64],
    parameter: f64,
    periodic: bool,
    basis: &mut [f64],
    ncols: usize,
) -> Result<i32, i32> {
    let mut local_request = derivative_request;
    if derivative_request >= order {
        local_request = order - 1;
    }
    if (ncols as i32) < order || basis.len() < (local_request as usize + 1) * ncols {
        return Err(1);
    }
    let num_poles = flat_knots.len() as i32 - order;
    let (ii, _) = locate_parameter_flat(order - 1, flat_knots, parameter, periodic, order, num_poles + 1);
    let first = ii - order + 1;
    let k = |i: i32| flat_knots[i as usize];
    let ii = ii - 1; // zero-based
    const RESOLUTION: f64 = f64::MIN_POSITIVE; // gp::Resolution()
    let nc = ncols as i32;
    let b = basis;
    b[0] = 1.0;
    for qq in 2..=order - local_request {
        b[(qq - 1) as usize] = 0.0;
        for pp in 1..=qq - 1 {
            let scale = k(ii + pp) - k(ii - qq + pp + 1);
            if scale.abs() < RESOLUTION {
                return Err(2);
            }
            let factor = (parameter - k(ii - qq + pp + 1)) / scale;
            let saved = factor * b[(pp - 1) as usize];
            b[(pp - 1) as usize] *= 1.0 - factor;
            b[(pp - 1) as usize] += b[(qq - 1) as usize];
            b[(qq - 1) as usize] = saved;
        }
    }
    for qq in order - local_request + 1..=order {
        for pp in 1..=qq - 1 {
            b[((order - qq + 1) * nc + (pp - 1)) as usize] = b[(pp - 1) as usize];
        }
        b[(qq - 1) as usize] = 0.0;
        for ss in order - local_request + 1..=qq {
            b[((order - ss + 1) * nc + (qq - 1)) as usize] = 0.0;
        }
        for pp in 1..=qq - 1 {
            let scale = k(ii + pp) - k(ii - qq + pp + 1);
            if scale.abs() < RESOLUTION {
                return Err(2);
            }
            let inverse = 1.0 / scale;
            let factor = (parameter - k(ii - qq + pp + 1)) * inverse;
            let mut saved = factor * b[(pp - 1) as usize];
            b[(pp - 1) as usize] *= 1.0 - factor;
            b[(pp - 1) as usize] += b[(qq - 1) as usize];
            b[(qq - 1) as usize] = saved;
            let local_inverse = (qq - 1) as f64 * inverse;
            for ss in order - local_request + 1..=qq {
                let row = ((order - ss + 1) * nc) as usize;
                saved = local_inverse * b[row + (pp - 1) as usize];
                b[row + (pp - 1) as usize] *= -local_inverse;
                b[row + (pp - 1) as usize] += b[row + (qq - 1) as usize];
                b[row + (qq - 1) as usize] = saved;
            }
        }
    }
    Ok(first)
}

/// The parameter handling shared by the two extrapolating evaluators: (local request, local parameter,
/// extrapolating, delta, modulus).
fn extrap_setup(u: f64, periodic: bool, derivative_request: i32, extrap_mode: [i32; 2], degree: i32, fk: &[f64]) -> (i32, f64, bool, f64, i32) {
    let order = degree + 1;
    let mut local_request = derivative_request;
    let mut local_parameter = u;
    let (k2, kup1) = (fk[1], fk[fk.len() - 2]);
    if periodic {
        let period = kup1 - k2;
        while local_parameter > kup1 {
            local_parameter -= period;
        }
        while local_parameter < k2 {
            local_parameter += period;
        }
    }
    let mut extrapolating = false;
    if u < k2 && local_request < extrap_mode[0] && extrap_mode[0] < degree {
        local_request = extrap_mode[0];
        local_parameter = k2;
        extrapolating = true;
    }
    if u > kup1 && local_request < extrap_mode[1] && extrap_mode[1] < degree {
        local_request = extrap_mode[1];
        local_parameter = kup1;
        extrapolating = true;
    }
    let delta = u - local_parameter;
    if local_request >= order {
        local_request = degree;
    }
    let modulus = if periodic { fk.len() as i32 - degree - 1 } else { fk.len() as i32 - degree };
    (local_request, local_parameter, extrapolating, delta, modulus)
}

/// BSplCLib::Eval(Parameter, PeriodicFlag, DerivativeRequest, ExtrapMode, Degree, FlatKnots, ArrayDimension,
/// Poles, Results): value and derivatives from the basis functions, extrapolating past the ends by the Taylor
/// polynomial of order `extrap_mode[0|1]`. On a basis error OCCT returns without writing; so does this.
///
/// Deviation: when extrapolating OCCT evaluates a degree-`Degree` polynomial from only `LocalRequest+1`
/// computed coefficients (the rest of its stack buffer is uninitialised); here the missing coefficients are 0.
pub fn eval_extrap(
    u: f64,
    periodic: bool,
    derivative_request: i32,
    extrap_mode: [i32; 2],
    degree: i32,
    flat_knots: &[f64],
    dim: usize,
    poles: &[f64],
    results: &mut [f64],
) -> Result<(), Error> {
    validate_degree(degree)?;
    let order = degree + 1;
    let (local_request, local_parameter, extrapolating, delta, modulus) = extrap_setup(u, periodic, derivative_request, extrap_mode, degree, flat_knots);
    let ncols = order as usize;
    let mut basis = [0.0f64; (MAX_DEGREE + 2) * (MAX_DEGREE + 2)];
    let first = match eval_bspline_basis(local_request, order, flat_knots, local_parameter, false, &mut basis, ncols) {
        Ok(f) => f,
        Err(_) => return Ok(()),
    };
    let bs = |ii: i32, jj: i32| basis[(ii - 1) as usize * ncols + (jj - 1) as usize];
    let combine = |out: &mut [f64], scale: bool| {
        let mut index = 0usize;
        let mut inverse = 1.0e0;
        for ii in 1..=local_request + 1 {
            let mut index1 = first;
            for x in out[index..index + dim].iter_mut() {
                *x = 0.0e0;
            }
            for jj in 1..=order {
                let b = bs(ii, jj);
                let base = (index1 - 1) as usize * dim;
                for kk in 0..dim {
                    out[index + kk] += poles[base + kk] * b;
                }
                index1 %= modulus;
                index1 += 1;
            }
            if scale {
                for x in out[index..index + dim].iter_mut() {
                    *x *= inverse;
                }
                inverse /= ii as f64;
            }
            index += dim;
        }
    };
    if !extrapolating {
        combine(results, false);
    } else {
        let new_request = derivative_request.min(degree);
        let mut local = vec![0.0; (degree as usize + 1) * dim];
        combine(&mut local, true);
        plib::eval_polynomial(delta, new_request, degree, dim as i32, &local, results);
    }
    Ok(())
}

/// The rational BSplCLib::Eval: homogeneous `poles_results` (Σ P·w·B) and `weights_results` (Σ w·B) and their
/// derivatives. Same extrapolation deviation as [`eval_extrap`].
#[allow(clippy::too_many_arguments)]
pub fn eval_extrap_rational(
    u: f64,
    periodic: bool,
    derivative_request: i32,
    extrap_mode: [i32; 2],
    degree: i32,
    flat_knots: &[f64],
    dim: usize,
    poles: &[f64],
    weights: &[f64],
    poles_results: &mut [f64],
    weights_results: &mut [f64],
) -> Result<(), Error> {
    validate_degree(degree)?;
    let order = degree + 1;
    let (local_request, local_parameter, extrapolating, delta, modulus) = extrap_setup(u, periodic, derivative_request, extrap_mode, degree, flat_knots);
    let ncols = order as usize;
    let mut basis = [0.0f64; (MAX_DEGREE + 2) * (MAX_DEGREE + 2)];
    let first = match eval_bspline_basis(local_request, order, flat_knots, local_parameter, false, &mut basis, ncols) {
        Ok(f) => f,
        Err(_) => return Ok(()),
    };
    let bs = |ii: i32, jj: i32| basis[(ii - 1) as usize * ncols + (jj - 1) as usize];
    if !extrapolating {
        let mut index = 0usize;
        let mut index2 = 0usize;
        for ii in 1..=local_request + 1 {
            let mut index1 = first;
            for x in poles_results[index..index + dim].iter_mut() {
                *x = 0.0e0;
            }
            // OCCT clears WResultArray[Index] (an index of the poles result) but accumulates into [Index2]
            if index < weights_results.len() {
                weights_results[index] = 0.0e0;
            }
            for jj in 1..=order {
                let b = bs(ii, jj);
                let w = weights[(index1 - 1) as usize];
                let base = (index1 - 1) as usize * dim;
                for kk in 0..dim {
                    poles_results[index + kk] += poles[base + kk] * w * b;
                }
                weights_results[index2] += w * b;
                index1 %= modulus;
                index1 += 1;
            }
            index += dim;
            index2 += 1;
        }
    } else {
        let new_request = derivative_request.min(degree);
        let mut local = vec![0.0; (degree as usize + 1) * dim.max(1)];
        let mut index = 0usize;
        let mut inverse = 1.0e0;
        for ii in 1..=local_request + 1 {
            let mut index1 = first;
            for x in local[index..index + dim].iter_mut() {
                *x = 0.0e0;
            }
            for jj in 1..=order {
                let b = bs(ii, jj);
                let w = weights[(index1 - 1) as usize];
                let base = (index1 - 1) as usize * dim;
                for kk in 0..dim {
                    local[index + kk] += poles[base + kk] * w * b;
                }
                index1 %= modulus;
                index1 += 1;
            }
            for x in local[index..index + dim].iter_mut() {
                *x *= inverse;
            }
            index += dim;
            inverse /= ii as f64;
        }
        plib::eval_polynomial(delta, new_request, degree, dim as i32, &local, poles_results);
        let mut wl = vec![0.0; degree as usize + 1];
        let mut inverse = 1.0e0;
        for ii in 1..=local_request + 1 {
            let mut index1 = first;
            let i = (ii - 1) as usize;
            wl[i] = 0.0e0;
            for jj in 1..=order {
                wl[i] += weights[(index1 - 1) as usize] * bs(ii, jj);
                index1 %= modulus;
                index1 += 1;
            }
            wl[i] *= inverse;
            inverse /= ii as f64;
        }
        plib::eval_polynomial(delta, new_request, degree, 1, &wl, weights_results);
    }
    Ok(())
}

/// BSplCLib::Eval(U, PeriodicFlag, HomogeneousFlag, ExtrapMode, Degree, FlatKnots, Poles, Weights, Point, Weight)
/// for `D`-coordinate points: with `homogeneous` the poles and the weights are evaluated separately (the poles are
/// taken as already multiplied by their weights), otherwise the rational point and its weight are returned.
#[allow(clippy::too_many_arguments)]
pub fn eval_point<P: Coords<D>, const D: usize>(
    u: f64,
    periodic: bool,
    homogeneous: bool,
    extrap_mode: [i32; 2],
    degree: i32,
    flat_knots: &[f64],
    poles: &[P],
    weights: &[f64],
) -> Result<(P, f64), Error> {
    let mut flat = vec![0.0; poles.len() * D];
    for (c, p) in flat.as_chunks_mut::<D>().0.iter_mut().zip(poles) {
        *c = p.coords();
    }
    let mut p = [0.0f64; D];
    let mut w = [0.0f64; 1];
    if homogeneous {
        eval_extrap(u, periodic, 0, extrap_mode, degree, flat_knots, D, &flat, &mut p)?;
        eval_extrap(u, periodic, 0, extrap_mode, degree, flat_knots, 1, weights, &mut w)?;
    } else {
        eval_extrap_rational(u, periodic, 0, extrap_mode, degree, flat_knots, D, &flat, weights, &mut p, &mut w)?;
        let inverse = 1.0e0 / w[0];
        for x in p.iter_mut() {
            *x *= inverse;
        }
    }
    Ok((P::from_coords(p), w[0]))
}

// =====================================================================================================
// Interpolation (BSplCLib_2.cxx BuildBSpMatrix/FactorBandedMatrix, BSplCLib.cxx SolveBandedSystem/Interpolate)
// =====================================================================================================

/// BSplCLib::BuildBSpMatrix: the banded collocation matrix, row-major `parameters.len() x (2*degree+1)` in
/// `matrix`. Returns (UpperBandWidth, LowerBandWidth), or OCCT's error code (1: wrong size, 2: basis failure).
/// A contact order must be below `degree + 1` (OCCT then reads a basis row it never wrote).
pub fn build_bsp_matrix(parameters: &[f64], contact_order: &[i32], flat_knots: &[f64], degree: i32, matrix: &mut [f64]) -> Result<(i32, i32), i32> {
    const MAX_ORDER: usize = MAX_DEGREE + 1;
    let order = degree + 1;
    let (upper, lower) = (degree, degree);
    let band = (upper + lower + 1) as usize;
    if matrix.len() != parameters.len() * band || contact_order.len() < parameters.len() {
        return Err(1);
    }
    let mut basis = [0.0f64; MAX_ORDER * MAX_ORDER];
    matrix.fill(0.0);
    for (i0, (&u, &co)) in parameters.iter().zip(contact_order).enumerate() {
        if co >= order {
            return Err(2);
        }
        let first = match eval_bspline_basis(co, order, flat_knots, u, false, &mut basis, MAX_ORDER) {
            Ok(f) => f,
            Err(_) => return Err(2),
        };
        let i = i0 as i32 + 1;
        let index = lower + 1 + first - i;
        if index < 1 || index + order - 1 > band as i32 {
            // OCCT writes outside the row (or the matrix) here: a parameter out of order for its row.
            return Err(3);
        }
        let index = index as usize;
        let row = &mut matrix[i0 * band..(i0 + 1) * band];
        let src = &basis[co as usize * MAX_ORDER..];
        for j in 0..order as usize {
            row[index + j - 1] = src[j];
        }
    }
    Ok((upper, lower))
}

/// BSplCLib::FactorBandedMatrix: in-place LU of the banded matrix (row-major, `upper+lower+1` columns). On a
/// pivot below RealSmall returns the 1-based row index of the problem (OCCT's PivotIndexProblem).
pub fn factor_banded_matrix(matrix: &mut [f64], upper: i32, lower: i32) -> Result<(), i32> {
    let band = upper + lower + 1;
    let nc = band as usize;
    let nrows = (matrix.len() / nc) as i32;
    for i in 2..=nrows {
        let min_index = if lower - i + 2 >= 1 { lower - i + 2 } else { 1 };
        for j in min_index..=lower {
            let index = i - lower + j - 1;
            let (head, tail) = matrix.split_at_mut((i - 1) as usize * nc);
            let row_i = &mut tail[..nc];
            let row_idx = &head[(index - 1) as usize * nc..index as usize * nc];
            let pivot = row_idx[lower as usize];
            if pivot.abs() <= f64::MIN_POSITIVE {
                return Err(index);
            }
            let inverse = -1.0 / pivot;
            row_i[(j - 1) as usize] *= inverse;
            let max_index = band + index - i;
            let rj = row_i[(j - 1) as usize];
            for k in j + 1..=max_index {
                row_i[(k - 1) as usize] += rj * row_idx[(k + i - index - 1) as usize];
            }
        }
    }
    Ok(())
}

/// BSplCLib::SolveBandedSystem(Matrix, UpperBandWidth, LowerBandWidth, ArrayDimension, Array): solves in place
/// with the factored matrix. Returns OCCT's code: 0, or 1 for a diagonal entry at most 1e-16.
pub fn solve_banded_system(matrix: &[f64], upper: i32, lower: i32, dim: usize, array: &mut [f64]) -> i32 {
    let nc = (upper + lower + 1) as usize;
    let nrows = (matrix.len() / nc) as i32;
    for ii in 2..=nrows {
        let min_index = if ii - lower >= 1 { ii - lower } else { 1 };
        let row = &matrix[(ii - 1) as usize * nc..ii as usize * nc];
        for jj in min_index..ii {
            let coeff = row[(jj - ii + lower) as usize];
            let (a, b) = array.split_at_mut((ii - 1) as usize * dim);
            let src = &a[(jj - 1) as usize * dim..jj as usize * dim];
            for (x, &s) in b[..dim].iter_mut().zip(src) {
                *x += s * coeff;
            }
        }
    }
    for ii in (1..=nrows).rev() {
        let max_index = if ii + upper <= nrows { ii + upper } else { nrows };
        let row = &matrix[(ii - 1) as usize * nc..ii as usize * nc];
        for jj in ((ii + 1)..=max_index).rev() {
            let coeff = row[(jj - ii + lower) as usize];
            let (a, b) = array.split_at_mut(ii as usize * dim);
            let dst = &mut a[(ii - 1) as usize * dim..];
            let src = &b[(jj - ii - 1) as usize * dim..(jj - ii) as usize * dim];
            for (x, &s) in dst.iter_mut().zip(src) {
                *x -= s * coeff;
            }
        }
        let divisor = row[lower as usize];
        if divisor.abs() <= 1.0e-16 {
            return 1;
        }
        let inverse = 1.0 / divisor;
        for x in array[(ii - 1) as usize * dim..ii as usize * dim].iter_mut() {
            *x *= inverse;
        }
    }
    0
}

/// The rational BSplCLib::SolveBandedSystem: without `homogeneous` the poles are multiplied by their weights
/// first and divided by the solved weights after. Returns OCCT's code (0, 2: poles, 3: weights).
pub fn solve_banded_system_rational(matrix: &[f64], upper: i32, lower: i32, homogeneous: bool, dim: usize, poles: &mut [f64], weights: &mut [f64]) -> i32 {
    let nrows = matrix.len() / (upper + lower + 1) as usize;
    if !homogeneous {
        for ii in 0..nrows {
            for kk in 0..dim {
                poles[ii * dim + kk] *= weights[ii];
            }
        }
    }
    if solve_banded_system(matrix, upper, lower, dim, poles) != 0 {
        return 2;
    }
    if solve_banded_system(matrix, upper, lower, 1, weights) != 0 {
        return 3;
    }
    if !homogeneous {
        for ii in 0..nrows {
            let inverse = 1.0 / weights[ii];
            for kk in 0..dim {
                poles[ii * dim + kk] *= inverse;
            }
        }
    }
    0
}

/// BSplCLib::BuildSchoenbergPoints: `parameters[i]` (1-based i) = mean of FlatKnots(i+1..=i+Degree).
pub fn build_schoenberg_points(degree: i32, flat_knots: &[f64], parameters: &mut [f64]) {
    let inverse = 1.0e0 / degree as f64;
    for (i0, p) in parameters.iter_mut().enumerate() {
        let ii = i0 as i32 + 1;
        *p = 0.0e0;
        for jj in 1..=degree {
            *p += flat_knots[(jj + ii - 1) as usize];
        }
        *p *= inverse;
    }
}

/// BSplCLib::Interpolate: on entry `poles` holds the values (and derivatives, per `contact_order`) to
/// interpolate, `dim` per parameter; on exit the poles. OCCT's Standard_OutOfRange becomes an error; the
/// factorisation's pivot problem index is lost with it, as it is behind OCCT's throw.
pub fn interpolate(degree: i32, flat_knots: &[f64], parameters: &[f64], contact_order: &[i32], dim: usize, poles: &mut [f64]) -> Result<(), Error> {
    validate_degree(degree)?;
    let band = (2 * degree + 1) as usize;
    with_matrix(parameters.len() * band, |m| {
        let (up, lo) = build_bsp_matrix(parameters, contact_order, flat_knots, degree, m).map_err(|_| Error::OutOfRange("BSplCLib::Interpolate"))?;
        factor_banded_matrix(m, up, lo).map_err(|_| Error::OutOfRange("BSplCLib::Interpolate"))?;
        if solve_banded_system(m, up, lo, dim, poles) != 0 {
            return Err(Error::OutOfRange("BSplCLib::Interpolate"));
        }
        Ok(())
    })
}

/// The rational BSplCLib::Interpolate: `poles` (not homogeneous) and `weights` in, poles and weights out.
#[allow(clippy::too_many_arguments)]
pub fn interpolate_rational(degree: i32, flat_knots: &[f64], parameters: &[f64], contact_order: &[i32], dim: usize, poles: &mut [f64], weights: &mut [f64]) -> Result<(), Error> {
    validate_degree(degree)?;
    let band = (2 * degree + 1) as usize;
    with_matrix(parameters.len() * band, |m| {
        let (up, lo) = build_bsp_matrix(parameters, contact_order, flat_knots, degree, m).map_err(|_| Error::OutOfRange("BSplCLib::Interpolate"))?;
        factor_banded_matrix(m, up, lo).map_err(|_| Error::OutOfRange("BSplCLib::Interpolate"))?;
        if solve_banded_system_rational(m, up, lo, false, dim, poles, weights) != 0 {
            return Err(Error::OutOfRange("BSplCLib::Interpolate"));
        }
        Ok(())
    })
}

/// Interpolate for points: `poles` holds the points (and derivative vectors) to interpolate, the poles on exit.
pub fn interpolate_poles<P: Coords<D>, const D: usize>(degree: i32, flat_knots: &[f64], parameters: &[f64], contact_order: &[i32], poles: &mut [P]) -> Result<(), Error> {
    let mut flat: Vec<f64> = poles.iter().flat_map(|p| p.coords()).collect();
    interpolate(degree, flat_knots, parameters, contact_order, D, &mut flat)?;
    for (p, c) in poles.iter_mut().zip(flat.as_chunks::<D>().0) {
        *p = P::from_coords(*c);
    }
    Ok(())
}

/// OCCT's Interpolate keeps the matrix on the stack up to 2048 doubles.
fn with_matrix<R>(len: usize, f: impl FnOnce(&mut [f64]) -> R) -> R {
    if len <= 2048 {
        let mut buf = [0.0f64; 2048];
        f(&mut buf[..len])
    } else {
        f(&mut vec![0.0; len])
    }
}
