//! A proof that a piece of a curve and a surface patch do not touch. Not in OCCT.
//!
//! OCCT refines every start point, also where there is nothing to find: the polygon and the polyhedron meet with
//! generous tolerances, and a start that leads nowhere is tried three times. Where a curve runs close to a surface
//! without touching it, as the edges of a screw thread do, that is nearly all of the work. When the two are proved to
//! stay apart, the answer is known without it: no point.
//!
//! The proof halves both sides until every piece of the curve is separated from every piece of the patch. A piece bulges
//! from its chord, or from the bilinear patch through its corners, by at most an eighth of the largest second derivative
//! times the square of its length in parameters, and the poles of a B-spline bound its second derivatives.

use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{CurveType, GeomCurve, GeomSurface, SurfaceType};
use occt_gp::{Pnt, XYZ};

use super::Curve;
use crate::Result;

/// TheExactHInter takes points of the curve and the patch within 1e-7 for a root. Pieces that are further apart than this
/// and what `value` may be off hold none.
const GAP: f64 = 2.0e-7;

/// The first and the last parameter.
pub(super) type Range = [f64; 2];

/// Is the curve between the parameters `w` proved to stay clear of the patch `u` x `v`? `false` means that it is not
/// proved: they touch or nearly do, the kinds of curve and surface are not covered, or `tries` steps were not enough.
pub(super) fn apart<C: Curve + ?Sized>(
    c: &C,
    w: Range,
    s: &SurfaceAdaptor,
    u: Range,
    v: Range,
    tries: usize,
) -> Result<bool> {
    let Some(curve) = CurveBend::new(c, w)? else { return Ok(false) };
    let Some(patch) = PatchBend::new(s, u, v, false)? else { return Ok(false) };
    let gap = GAP + curve.rounding + patch.rounding;
    let on_curve = |w: f64| -> Result<XYZ> { Ok(c.value(w)?.xyz()) };
    let on_patch = |u: f64, v: f64| -> Result<XYZ> { Ok(s.value(u, v)?.xyz()) };
    let mut left = vec![Pair {
        w,
        u,
        v,
        c: [on_curve(w[0])?, on_curve(w[1])?],
        s: [[on_patch(u[0], v[0])?, on_patch(u[0], v[1])?], [on_patch(u[1], v[0])?, on_patch(u[1], v[1])?]],
        bulges: [curve.bulge(w), patch.bulge_u(u, v), patch.bulge_v(u, v)],
    }];
    for _ in 0..tries {
        let Some(pair) = left.pop() else { return Ok(true) };
        let Some(half) = pair.to_halve(gap) else { continue };
        let Pair { w, u, v, c: [c0, c1], s: [[s00, s01], [s10, s11]], bulges: [bw, bu, bv] } = pair;
        match half {
            Half::Curve => {
                let m = 0.5 * (w[0] + w[1]);
                let p = on_curve(m)?;
                for (w, c) in [([m, w[1]], [p, c1]), ([w[0], m], [c0, p])] {
                    left.push(Pair { w, c, bulges: [curve.bulge(w), bu, bv], ..pair });
                }
            }
            Half::PatchU => {
                let m = 0.5 * (u[0] + u[1]);
                let p = [on_patch(m, v[0])?, on_patch(m, v[1])?];
                for (u, s) in [([m, u[1]], [p, [s10, s11]]), ([u[0], m], [[s00, s01], p])] {
                    left.push(Pair { u, s, bulges: [bw, patch.bulge_u(u, v), patch.bulge_v(u, v)], ..pair });
                }
            }
            Half::PatchV => {
                let m = 0.5 * (v[0] + v[1]);
                let (p, q) = (on_patch(u[0], m)?, on_patch(u[1], m)?);
                for (v, s) in [([m, v[1]], [[p, s01], [q, s11]]), ([v[0], m], [[s00, p], [s10, q]])] {
                    left.push(Pair { v, s, bulges: [bw, patch.bulge_u(u, v), patch.bulge_v(u, v)], ..pair });
                }
            }
            Half::Touching => return Ok(false),
        }
    }
    Ok(left.is_empty())
}

/// How far a piece bulges at most from its chord: down to `low` and up to `high` along x, y and z, and `all` in all.
#[derive(Clone, Copy, Debug)]
struct Bulge {
    low: XYZ,
    high: XYZ,
    all: f64,
}

impl Bulge {
    const NONE: Bulge = Bulge { low: XYZ::new(0.0, 0.0, 0.0), high: XYZ::new(0.0, 0.0, 0.0), all: 0.0 };

    /// Of a piece one parameter long with the second derivative `d`: it bulges to the other side.
    fn new(d: XYZ) -> Bulge {
        let d = d * (-1.0 / 8.0);
        Bulge {
            low: XYZ::new(d.x().min(0.0), d.y().min(0.0), d.z().min(0.0)),
            high: XYZ::new(d.x().max(0.0), d.y().max(0.0), d.z().max(0.0)),
            all: d.modulus(),
        }
    }
    /// The same to every side, for a second derivative no longer than `d`.
    fn round(d: f64) -> Bulge {
        let d = d / 8.0;
        Bulge { low: XYZ::new(-d, -d, -d), high: XYZ::new(d, d, d), all: d }
    }
    fn times(self, f: f64) -> Bulge {
        Bulge { low: self.low * f, high: self.high * f, all: self.all * f }
    }
    fn or(self, o: Bulge) -> Bulge {
        let (a, b, c, d) = (self.low, o.low, self.high, o.high);
        Bulge {
            low: XYZ::new(a.x().min(b.x()), a.y().min(b.y()), a.z().min(b.z())),
            high: XYZ::new(c.x().max(d.x()), c.y().max(d.y()), c.z().max(d.z())),
            all: self.all.max(o.all),
        }
    }
    /// How far at most against a unit vector and along it, both as positive numbers.
    fn along(&self, axis: XYZ) -> [f64; 2] {
        let (mut back, mut on) = (0.0, 0.0);
        for (a, low, high) in [
            (axis.x(), self.low.x(), self.high.x()),
            (axis.y(), self.low.y(), self.high.y()),
            (axis.z(), self.low.z(), self.high.z()),
        ] {
            let (p, q) = (a * low, a * high);
            back -= p.min(q);
            on += p.max(q);
        }
        [back.min(self.all), on.min(self.all)]
    }
}

/// A piece of the curve with its ends and a piece of the patch with its corners, `s[u][v]`.
#[derive(Clone, Copy)]
struct Pair {
    w: Range,
    u: Range,
    v: Range,
    c: [XYZ; 2],
    s: [[XYZ; 2]; 2],
    /// What the curve bulges from its chord, and the patch along u and along v from the bilinear one.
    bulges: [Bulge; 3],
}

/// What to do with a pair that is not separated yet.
enum Half {
    Curve,
    PatchU,
    PatchV,
    /// Nothing: the pieces are next to nothing already.
    Touching,
}

impl Pair {
    /// `None` when there is a direction in which the two pieces are more than `gap` apart, else which of them to halve.
    fn to_halve(self, gap: f64) -> Option<Half> {
        let [[s00, s01], [s10, s11]] = self.s;
        // From the first end of the chord, so that far from the origin no digits are lost.
        let corners = [s00 - self.c[0], s01 - self.c[0], s10 - self.c[0], s11 - self.c[0]];
        let chord = self.c[1] - self.c[0];
        let (u0, u1, v0, v1) = (s10 - s00, s11 - s01, s01 - s00, s11 - s10);
        let (along_u, along_v) = (u0 + u1, v0 + v1);
        let normal = along_u.crossed(along_v);
        // Of the directions in which only the bulges are in the way, the one in which they have to shrink the least: to
        // what part, and how far each of the three bulges towards the other side.
        let mut nearest = (0.0, [0.0; 3]);
        for axis in [
            normal,
            XYZ::new(1.0, 0.0, 0.0),
            XYZ::new(0.0, 1.0, 0.0),
            XYZ::new(0.0, 0.0, 1.0),
            along_v.crossed(normal),
            along_u.crossed(normal),
            chord.crossed(along_u),
            chord.crossed(along_v),
        ] {
            let length = axis.modulus();
            if length < 1.0e-100 {
                continue;
            }
            let axis = axis * (1.0 / length);
            let end = chord.dot(axis);
            let at = corners.map(|p| p.dot(axis));
            let low = at[0].min(at[1]).min(at[2].min(at[3]));
            let high = at[0].max(at[1]).max(at[2].max(at[3]));
            let [c, u, v] = self.bulges.map(|b| b.along(axis));
            // The patch beyond the curve, and before it.
            for (flat, bulges) in [(low - end.max(0.0), [c[1], u[0], v[0]]), (end.min(0.0) - high, [c[0], u[1], v[1]])] {
                let all = bulges[0] + bulges[1] + bulges[2];
                if flat - all > gap {
                    return None;
                }
                if flat - gap > nearest.0 * all {
                    nearest = ((flat - gap) / all, bulges);
                }
            }
        }
        // Halve what bulges most, or else what is longest.
        let mut sizes = nearest.1;
        if nearest.0 == 0.0 {
            sizes = [chord.modulus(), u0.modulus().max(u1.modulus()), v0.modulus().max(v1.modulus())];
            if sizes[0].max(sizes[1]).max(sizes[2]) <= 1.0e3 * gap {
                return Some(Half::Touching);
            }
        }
        Some(if sizes[0] >= sizes[1] && sizes[0] >= sizes[2] {
            Half::Curve
        } else if sizes[1] >= sizes[2] {
            Half::PatchU
        } else {
            Half::PatchV
        })
    }
}

fn square(r: Range) -> f64 {
    (r[1] - r[0]) * (r[1] - r[0])
}

/// The largest coordinate, whatever its sign.
fn largest(p: XYZ) -> f64 {
    p.x().abs().max(p.y().abs()).max(p.z().abs())
}

/// How far `value` may be from the exact point of a spline with poles as large as `size`. It takes the polynomial of a
/// span, in which more digits cancel the higher the degree is.
fn rounding(degree: usize, size: f64) -> f64 {
    4f64.powi(degree as i32) * f64::EPSILON * size
}

/// The stretches of parameters in which the poles of a B-spline, or those of its second derivative, have a say: only of
/// the poles that count within a range, so that a small patch of a large surface is little work.
struct Stretches {
    /// The number of the first of these poles.
    first: usize,
    from: Vec<f64>,
    to: Vec<f64>,
}

impl Stretches {
    fn new(from: &[f64], to: &[f64], r: Range) -> Self {
        // Also those that begin or end where the range does: `value` there may use them.
        let first = to.partition_point(|&t| t < r[0]);
        let end = from.partition_point(|&f| f <= r[1]).max(first);
        Stretches { first, from: from[first..end].to_vec(), to: to[first..end].to_vec() }
    }
    fn of_poles(flat: &[f64], degree: usize, r: Range) -> Self {
        Self::new(&flat[..flat.len() - degree - 1], &flat[degree + 1..], r)
    }
    /// `None` when the spline does not reach as far as `r`, or has a corner within it where there are to be no `corners`:
    /// there is no bound then for a piece across it.
    fn of_second(flat: &[f64], degree: usize, r: Range, corners: bool) -> Option<Self> {
        let n = flat.len() - degree - 1;
        if degree == 0 || r[0] < flat[degree] || r[1] > flat[n] {
            return None;
        }
        let count = n.max(2) - 2;
        let me = Self::new(&flat[2..2 + count], &flat[degree + 1..degree + 1 + count], r);
        let corner = !corners && me.from.iter().zip(&me.to).any(|(f, t)| f == t && *f > r[0] && *f < r[1]);
        (!corner).then_some(me)
    }
    fn len(&self) -> usize {
        self.from.len()
    }
    /// The numbers of the poles.
    fn poles(&self) -> std::ops::Range<usize> {
        self.first..self.first + self.len()
    }
    /// Which of them have a say somewhere within `r`, counted from the first one.
    fn within(&self, r: Range) -> std::ops::Range<usize> {
        let first = self.to.partition_point(|&t| t <= r[0]);
        first..self.from.partition_point(|&f| f < r[1]).max(first)
    }
}

/// How far a B-spline bulges for pole `i` of its second derivative.
fn second(flat: &[f64], degree: usize, pole: impl Fn(usize) -> Pnt, i: usize) -> Bulge {
    let p = degree as f64;
    let first = |i: usize| (pole(i + 1).xyz() - pole(i).xyz()) * (p / (flat[i + degree + 1] - flat[i + 1]));
    let length = flat[i + degree + 1] - flat[i + 2];
    // At a corner; no pair reaches across it.
    if length <= 0.0 {
        return Bulge::NONE;
    }
    Bulge::new((first(i + 1) - first(i)) * ((p - 1.0) / length))
}

/// Bounds the second derivative of a curve.
struct CurveBend {
    /// Where the poles of the second derivative have a say, and how far the curve bulges for each.
    at: Stretches,
    second: Vec<Bulge>,
    rounding: f64,
}

impl CurveBend {
    /// For the curve between the parameters `w`, `None` when it is not covered.
    fn new<C: Curve + ?Sized>(c: &C, w: Range) -> Result<Option<Self>> {
        if !c.is_as_recognised() {
            return Ok(None);
        }
        let conic = |radius: f64| -> Result<Option<Self>> {
            let size = largest(c.value(w[0])?.xyz()).max(largest(c.value(w[1])?.xyz())) + 2.0 * radius;
            Ok(Some(CurveBend {
                at: Stretches { first: 0, from: vec![f64::NEG_INFINITY], to: vec![f64::INFINITY] },
                second: vec![Bulge::round(radius)],
                rounding: rounding(2, size),
            }))
        };
        match c.get_type() {
            CurveType::Line => conic(0.0),
            CurveType::Circle => conic(c.circle()?.radius()),
            CurveType::Ellipse => conic(c.ellipse()?.major_radius()),
            CurveType::BSplineCurve => {
                let b = c.bspline()?;
                if b.is_rational() || b.is_periodic() {
                    return Ok(None);
                }
                let (flat, degree, poles) = (b.knot_sequence(), b.degree() as usize, b.poles());
                let Some(at) = Stretches::of_second(flat, degree, w, false) else { return Ok(None) };
                let second = at.poles().map(|i| second(flat, degree, |i| poles[i], i)).collect();
                let size = poles[Stretches::of_poles(flat, degree, w).poles()].iter().map(|p| largest(p.xyz())).fold(0.0, f64::max);
                Ok(Some(CurveBend { at, second, rounding: rounding(degree, size) }))
            }
            _ => Ok(None),
        }
    }
    /// How far the piece `w` bulges at most from its chord.
    fn bulge(&self, w: Range) -> Bulge {
        self.second[self.at.within(w)].iter().fold(Bulge::NONE, |a, b| a.or(*b)).times(square(w))
    }
}

/// Bounds the second derivatives of a surface along u and along v.
struct PatchBend {
    /// Where the poles have a say along u and v, and the poles of the second derivatives.
    at: [Stretches; 2],
    at_second: [Stretches; 2],
    second_u: Vec<Bulge>,
    second_v: Vec<Bulge>,
    rounding: f64,
}

impl PatchBend {
    /// For the patch `u` x `v`, `None` when the surface is not covered. With `corners` it may be creased along a knot, and
    /// no piece that is asked for may reach across.
    fn new(s: &SurfaceAdaptor, u: Range, v: Range, corners: bool) -> Result<Option<Self>> {
        if s.get_type()? != SurfaceType::BSplineSurface {
            return Ok(None);
        }
        let b = s.bspline()?;
        if b.is_u_rational() || b.is_v_rational() || b.is_u_periodic() || b.is_v_periodic() {
            return Ok(None);
        }
        let (ku, kv) = (b.u_knot_sequence(), b.v_knot_sequence());
        let (du, dv) = (b.u_degree() as usize, b.v_degree() as usize);
        let (Some(second_at_u), Some(second_at_v)) = (Stretches::of_second(ku, du, u, corners), Stretches::of_second(kv, dv, v, corners)) else {
            return Ok(None);
        };
        let (at_u, at_v) = (Stretches::of_poles(ku, du, u), Stretches::of_poles(kv, dv, v));
        let (poles, across) = (b.poles(), b.nb_v_poles() as usize);
        let pole = |i: usize, j: usize| poles[i * across + j];
        let mut second_u = Vec::with_capacity(second_at_u.len() * at_v.len());
        for i in second_at_u.poles() {
            second_u.extend(at_v.poles().map(|j| second(ku, du, |i| pole(i, j), i)));
        }
        let mut second_v = Vec::with_capacity(at_u.len() * second_at_v.len());
        let mut size = 0.0;
        for i in at_u.poles() {
            second_v.extend(second_at_v.poles().map(|j| second(kv, dv, |j| pole(i, j), j)));
            size = at_v.poles().map(|j| largest(pole(i, j).xyz())).fold(size, f64::max);
        }
        Ok(Some(PatchBend {
            at: [at_u, at_v],
            at_second: [second_at_u, second_at_v],
            second_u,
            second_v,
            rounding: rounding(du + dv, size),
        }))
    }
    fn most(poles: &[Bulge], across: usize, rows: std::ops::Range<usize>, cols: std::ops::Range<usize>) -> Bulge {
        rows.flat_map(|i| &poles[i * across..][cols.clone()]).fold(Bulge::NONE, |a, b| a.or(*b))
    }
    /// How far the piece bulges at most along u.
    fn bulge_u(&self, u: Range, v: Range) -> Bulge {
        let across = self.at[1].len();
        Self::most(&self.second_u, across, self.at_second[0].within(u), self.at[1].within(v)).times(square(u))
    }
    /// How far the piece bulges at most along v.
    fn bulge_v(&self, u: Range, v: Range) -> Bulge {
        let across = self.at_second[1].len();
        Self::most(&self.second_v, across, self.at[0].within(u), self.at_second[1].within(v)).times(square(v))
    }
}

/// How far a B-spline surface may reach beyond points taken on it.
pub struct PatchBulge(PatchBend);

impl PatchBulge {
    /// For the patch `u` x `v`; `None` for surfaces that are not covered: rational or periodic ones, and other kinds.
    pub fn new(s: &SurfaceAdaptor, u: [f64; 2], v: [f64; 2]) -> Result<Option<Self>> {
        Ok(PatchBend::new(s, u, v, true)?.map(PatchBulge))
    }

    /// The patch `u` x `v` lies within the box of its points on a grid, once that is let out downwards by the first and
    /// upwards by the second vector. `steps` are the widest steps of the grid along u and v; the grid has to have the
    /// borders of the patch, and the knots within it.
    pub fn beyond(&self, u: [f64; 2], v: [f64; 2], steps: [f64; 2]) -> [XYZ; 2] {
        let b = &self.0;
        let along_u = PatchBend::most(&b.second_u, b.at[1].len(), b.at_second[0].within(u), b.at[1].within(v));
        let along_v = PatchBend::most(&b.second_v, b.at_second[1].len(), b.at[0].within(u), b.at_second[1].within(v));
        let (along_u, along_v) = (along_u.times(steps[0] * steps[0]), along_v.times(steps[1] * steps[1]));
        let more = XYZ::new(b.rounding, b.rounding, b.rounding);
        [more - along_u.low - along_v.low, more + along_u.high + along_v.high]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::AdCurve;
    use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, CurveOnSurface, SurfaceOfLinearExtrusionAdaptor};
    use occt_extrema::curve_tool::CurveTool;
    use occt_geom::geom2d::{BSplineCurve2d, Curve2d};
    use occt_geom::{BSplineCurve, BSplineSurface, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, Line, Plane};
    use occt_gp::{Dir, Pnt2d};
    use occt_math::Vector;
    use std::sync::Arc;

    /// Numbers that look random and are the same every time.
    struct Dice(u64);

    impl Dice {
        fn roll(&mut self, from: f64, to: f64) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            from + (to - from) * (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
        fn count(&mut self, from: usize, to: usize) -> usize {
            self.roll(from as f64, to as f64 + 1.0) as usize
        }
        fn point(&mut self, size: f64) -> Pnt {
            Pnt::new(self.roll(-size, size), self.roll(-size, size), self.roll(-size, size))
        }
        fn axis(&mut self) -> XYZ {
            let a = self.point(1.0).xyz();
            a * (1.0 / a.modulus())
        }
    }

    /// Clamped knots, and how often each counts: as far apart as `step` says.
    fn knots(count: usize, degree: usize, mut step: impl FnMut() -> f64) -> (Vec<f64>, Vec<i32>) {
        let spans = count - degree;
        let mut mults = vec![1; spans + 1];
        mults[0] = degree as i32 + 1;
        mults[spans] = degree as i32 + 1;
        let mut at = vec![0.0];
        for i in 0..spans {
            at.push(at[i] + step());
        }
        (at, mults)
    }

    fn curve_with(poles: Vec<Pnt>, degree: usize, step: impl FnMut() -> f64) -> GeomAdaptorCurve {
        let (k, m) = knots(poles.len(), degree, step);
        let c = BSplineCurve::new(poles, k, m, degree as i32, false).unwrap();
        GeomAdaptorCurve::new(&Arc::new(occt_geom::Curve::BSpline(c))).unwrap()
    }
    fn curve(poles: Vec<Pnt>, degree: usize) -> GeomAdaptorCurve {
        curve_with(poles, degree, || 1.0)
    }

    fn patch_with(poles: Vec<Pnt>, across: usize, [du, dv]: [usize; 2], mut step: impl FnMut() -> f64) -> SurfaceAdaptor {
        let (ku, mu) = knots(poles.len() / across, du, &mut step);
        let (kv, mv) = knots(across, dv, step);
        let s = BSplineSurface::new(&poles, across, &ku, &kv, &mu, &mv, du as i32, dv as i32, false, false).unwrap();
        SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&Arc::new(occt_geom::Surface::BSpline(s))).unwrap())
    }
    fn patch(poles: Vec<Pnt>, across: usize, du: usize, dv: usize) -> SurfaceAdaptor {
        patch_with(poles, across, [du, dv], || 1.0)
    }

    fn whole_curve(c: &GeomAdaptorCurve) -> Range {
        [c.first_parameter(), c.last_parameter()]
    }
    fn whole_patch(s: &SurfaceAdaptor) -> (Range, Range) {
        ([s.first_u_parameter(), s.last_u_parameter()], [s.first_v_parameter(), s.last_v_parameter()])
    }
    fn all_apart(c: &GeomAdaptorCurve, s: &SurfaceAdaptor, tries: usize) -> bool {
        let (u, v) = whole_patch(s);
        apart(c, whole_curve(c), s, u, v, tries).unwrap()
    }

    #[test]
    fn no_piece_bulges_more_than_the_bound() {
        let mut dice = Dice(7);
        for _ in 0..200 {
            let degree = dice.count(1, 5);
            let n = dice.count(degree + 1, degree + 6);
            let c = curve((0..n).map(|_| dice.point(10.0)).collect(), degree);
            let end = whole_curve(&c)[1];
            // Between two knots where the degree makes corners, else anywhere.
            let r = if degree == 1 { [0.0, 1.0] } else { [dice.roll(0.0, 0.4) * end, dice.roll(0.5, 1.0) * end] };
            let bend = CurveBend::new(&c, r).unwrap().unwrap();
            let most = bend.bulge(r);
            let (p, q) = (c.value(r[0]).unwrap().xyz(), c.value(r[1]).unwrap().xyz());
            for i in 0..=40 {
                let t = i as f64 / 40.0;
                let off = c.value(r[0] + t * (r[1] - r[0])).unwrap().xyz() - (p * (1.0 - t) + q * t);
                assert!(off.modulus() <= most.all + 1e-12, "{} > {}", off.modulus(), most.all);
                let axis = dice.axis();
                let ([back, on], off) = (most.along(axis), off.dot(axis));
                assert!(-back - 1e-12 <= off && off <= on + 1e-12, "{off} not in -{back}..{on}");
            }
        }
        for _ in 0..100 {
            let (du, dv) = (dice.count(2, 4), dice.count(2, 4));
            let (nu, nv) = (dice.count(du + 1, du + 4), dice.count(dv + 1, dv + 4));
            let s = patch((0..nu * nv).map(|_| dice.point(10.0)).collect(), nv, du, dv);
            let ([_, u1], [_, v1]) = whole_patch(&s);
            let u = [dice.roll(0.0, 0.4) * u1, dice.roll(0.5, 1.0) * u1];
            let v = [dice.roll(0.0, 0.4) * v1, dice.roll(0.5, 1.0) * v1];
            let bend = PatchBend::new(&s, [0.0, u1], [0.0, v1], false).unwrap().unwrap();
            let (bu, bv) = (bend.bulge_u(u, v), bend.bulge_v(u, v));
            let at = |a: f64, b: f64| s.value(u[0] + a * (u[1] - u[0]), v[0] + b * (v[1] - v[0])).unwrap().xyz();
            for i in 0..=10 {
                for j in 0..=10 {
                    let (a, b) = (i as f64 / 10.0, j as f64 / 10.0);
                    let flat = (at(0.0, 0.0) * (1.0 - a) + at(1.0, 0.0) * a) * (1.0 - b)
                        + (at(0.0, 1.0) * (1.0 - a) + at(1.0, 1.0) * a) * b;
                    let off = at(a, b) - flat;
                    assert!(off.modulus() <= bu.all + bv.all + 1e-12, "{} > {} + {}", off.modulus(), bu.all, bv.all);
                    let axis = dice.axis();
                    let ([a, b], [c, d], off) = (bu.along(axis), bv.along(axis), off.dot(axis));
                    assert!(-a - c - 1e-12 <= off && off <= b + d + 1e-12, "{off} not in -{}..{}", a + c, b + d);
                }
            }
        }
    }

    #[test]
    fn a_patch_lies_in_the_box_of_its_points_let_out() {
        let mut dice = Dice(11);
        for _ in 0..200 {
            // Degree 1 too: creased along every knot.
            let degree = [dice.count(1, 5), dice.count(1, 5)];
            let count = degree.map(|d| dice.count(d + 1, d + 6));
            let s = patch((0..count[0] * count[1]).map(|_| dice.point(10.0)).collect(), count[1], degree[0], degree[1]);
            let (u, v) = whole_patch(&s);
            let bulge = PatchBulge::new(&s, u, v).unwrap().unwrap();
            // A grid with the borders of the piece and the knots, all of them whole numbers.
            let [(on_u, u), (on_v, v)] = [u, v].map(|[_, end]| {
                let r = [dice.roll(0.0, 0.5) * end, dice.roll(0.5, 1.0) * end];
                let step = dice.roll(0.1, 1.0);
                let mut on = vec![r[0]];
                while on[on.len() - 1] < r[1] {
                    let last = on[on.len() - 1];
                    on.push((last + step).min(last.floor() + 1.0).min(r[1]));
                }
                (on, r)
            });
            let step = |on: &[f64]| on.windows(2).map(|w| w[1] - w[0]).fold(0.0, f64::max);
            let [down, up] = bulge.beyond(u, v, [step(&on_u), step(&on_v)]);
            let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for p in on_u.iter().flat_map(|&u| on_v.iter().map(move |&v| (u, v))) {
                let p = s.value(p.0, p.1).unwrap();
                for (k, x) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                    (low[k], high[k]) = (low[k].min(x), high[k].max(x));
                }
            }
            for _ in 0..200 {
                let p = s.value(dice.roll(u[0], u[1]), dice.roll(v[0], v[1])).unwrap();
                let (x, down, up) = ([p.x(), p.y(), p.z()], [down.x(), down.y(), down.z()], [up.x(), up.y(), up.z()]);
                for k in 0..3 {
                    assert!(low[k] - down[k] <= x[k] && x[k] <= high[k] + up[k], "{x:?} beyond {low:?} {high:?} by more than {down:?} {up:?}");
                }
            }
        }
    }

    /// The points of a spline with these knots at `t`, by averages alone (de Boor): next to no digits are lost.
    fn averaged(flat: &[f64], degree: usize, poles: &[XYZ], t: f64) -> XYZ {
        let span = flat.partition_point(|&k| k <= t).clamp(degree + 1, poles.len()) - 1;
        let mut d = poles[span - degree..=span].to_vec();
        for r in 1..=degree {
            for j in (r..=degree).rev() {
                let (a, b) = (flat[j + span - degree], flat[j + 1 + span - r]);
                let part = (t - a) / (b - a);
                d[j] = d[j - 1] * (1.0 - part) + d[j] * part;
            }
        }
        d[degree]
    }

    #[test]
    fn no_value_is_further_off_than_the_rounding() {
        let mut dice = Dice(5);
        // Knots at even distances, and then one a thousand times as far as another.
        let step = |dice: &mut Dice, uneven: bool| if uneven { 10f64.powf(dice.roll(-3.0, 0.0)) } else { 1.0 };
        // Somewhere between two knots, or right at one of them.
        let within = |dice: &mut Dice, r: Range| match dice.count(0, 9) {
            0 => r[0],
            1 => r[1],
            _ => dice.roll(r[0], r[1]),
        };
        let span = |flat: &[f64], degree: usize, dice: &mut Dice| {
            let i = dice.count(degree, flat.len() - degree - 2);
            [flat[i], flat[i + 1]]
        };
        let (mut curves, mut patches) = (0.0f64, 0.0f64);
        for (degree, uneven) in (1..=14).flat_map(|d| [(d, false), (d, true)]) {
            for _ in 0..40 {
                let size = 10f64.powf(dice.roll(0.0, 6.0));
                let n = dice.count(degree + 1, degree + 4);
                let poles = (0..n).map(|_| dice.point(size)).collect();
                let c = curve_with(poles, degree, || step(&mut dice, uneven));
                let b = c.bspline().unwrap();
                let (flat, poles) = (b.knot_sequence(), b.poles().iter().map(|p| p.xyz()).collect::<Vec<_>>());
                for _ in 0..30 {
                    let r = span(flat, degree, &mut dice);
                    let t = within(&mut dice, r);
                    let off = (c.value(t).unwrap().xyz() - averaged(flat, degree, &poles, t)).modulus();
                    curves = curves.max(off / CurveBend::new(&c, r).unwrap().unwrap().rounding);
                }
            }
        }
        for (du, dv, uneven) in (0..128).map(|i| (i / 16 + 1, i / 2 % 8 + 1, i % 2 == 1)) {
            for _ in 0..4 {
                let size = 10f64.powf(dice.roll(0.0, 6.0));
                let (nu, nv) = (dice.count(du + 1, du + 3), dice.count(dv + 1, dv + 3));
                let poles = (0..nu * nv).map(|_| dice.point(size)).collect();
                let s = patch_with(poles, nv, [du, dv], || step(&mut dice, uneven));
                let b = s.bspline().unwrap();
                let (ku, kv) = (b.u_knot_sequence(), b.v_knot_sequence());
                let rows: Vec<Vec<XYZ>> = b.poles().chunks(nv).map(|r| r.iter().map(|p| p.xyz()).collect()).collect();
                for _ in 0..20 {
                    let (ru, rv) = (span(ku, du, &mut dice), span(kv, dv, &mut dice));
                    let (u, v) = (within(&mut dice, ru), within(&mut dice, rv));
                    let across: Vec<XYZ> = rows.iter().map(|row| averaged(kv, dv, row, v)).collect();
                    let off = (s.value(u, v).unwrap().xyz() - averaged(ku, du, &across, u)).modulus();
                    patches = patches.max(off / PatchBend::new(&s, ru, rv, false).unwrap().unwrap().rounding);
                }
            }
        }
        println!("of the rounding assumed: {curves:.3} for curves, {patches:.3} for patches");
        assert!(curves < 0.5 && patches < 0.5, "{curves} and {patches} of what was assumed");
        // For the usual degrees and sizes it is next to nothing beside the gap.
        assert!(rounding(3 + 3, 1.0e3) < 1.0e-2 * GAP);
    }

    #[test]
    fn a_small_patch_needs_few_poles() {
        let mut dice = Dice(3);
        let across = 60;
        let s = patch((0..60 * across).map(|_| dice.point(10.0)).collect(), across, 3, 2);
        let ([_, u1], [_, v1]) = whole_patch(&s);
        let whole = PatchBend::new(&s, [0.0, u1], [0.0, v1], false).unwrap().unwrap();
        for _ in 0..200 {
            let (u0, v0) = (dice.roll(0.0, u1 - 2.0), dice.roll(0.0, v1 - 2.0));
            let (u, v) = ([u0, u0 + dice.roll(0.0, 2.0)], [v0, v0 + dice.roll(0.0, 2.0)]);
            let few = PatchBend::new(&s, u, v, false).unwrap().unwrap();
            assert!(few.second_u.len() + few.second_v.len() <= 60, "{} poles", few.second_u.len() + few.second_v.len());
            let (a, b) = (dice.roll(u[0], u[1]), dice.roll(v[0], v[1]));
            for (u, v) in [(u, v), ([u[0], a], [b, v[1]]), ([a, u[1]], [v[0], b])] {
                assert_eq!(few.bulge_u(u, v).all, whole.bulge_u(u, v).all);
                assert_eq!(few.bulge_v(u, v).all, whole.bulge_v(u, v).all);
            }
        }
    }

    /// The solver finds nothing, from wherever it starts, between a curve and a patch that are proved to stay apart.
    #[test]
    fn where_it_is_proved_there_is_no_root() {
        const PAIRS: i32 = 200;
        let mut dice = Dice(11);
        let (mut proved, mut met) = (0, 0);
        for _ in 0..PAIRS {
            let c = curve((0..6).map(|_| dice.point(10.0)).collect(), 3);
            let mut centre = dice.point(8.0).xyz();
            // Now and then one that starts on the curve or right beside it.
            let beside = dice.count(0, 3) == 0;
            if beside {
                centre = c.value(dice.roll(0.0, 3.0)).unwrap().xyz() + XYZ::new(0.0, 0.0, 10f64.powf(dice.roll(-9.0, 0.0)));
            }
            let poles = (0..20).map(|_| Pnt(centre + dice.point(3.0).xyz())).collect::<Vec<_>>();
            let poles = if beside { [vec![Pnt(centre)], poles[1..].to_vec()].concat() } else { poles };
            let s = patch(poles, 4, 3, 2);
            let (w, (u, v)) = (whole_curve(&c), whole_patch(&s));
            let clear = all_apart(&c, &s, 5000);
            let mut starts = Vec::new();
            for i in 0..27 {
                let part = |k: usize, r: Range| r[0] + (r[1] - r[0]) * (k % 3) as f64 / 2.0;
                starts.push((part(i, u), part(i / 3, v), part(i / 9, w)));
            }
            let refine = super::super::Refine {
                winf: w[0],
                wsup: w[1],
                born_inf: Vector::from_xyz([u[0], v[0], w[0]]),
                born_sup: Vector::from_xyz([u[1], v[1], w[1]]),
                tolerance: Vector::from_xyz([1e-9, 1e-9, 1e-9]),
            };
            let found = refine.some(&c, &s, &starts).unwrap().len();
            assert!(!clear || found == 0, "{found} roots where none can be");
            proved += clear as i32;
            met += (found > 0) as i32;
        }
        assert!(proved > PAIRS / 2 && met > PAIRS / 10, "{proved} proved apart, {met} meet");
    }

    /// The edge of a thread beside a flank, both once around: `gap` is what is between them along the axis.
    fn thread(gap: f64, tilt: f64) -> (GeomAdaptorCurve, SurfaceAdaptor) {
        let around = |r: f64, z: f64| {
            (0..24).map(move |i| {
                let a = i as f64 * 0.28;
                let (x, y, z) = (r * occt_libm::cos(a), r * occt_libm::sin(a), z + 2.0 * a / std::f64::consts::TAU);
                Pnt::new(x, y * occt_libm::cos(tilt) - z * occt_libm::sin(tilt), y * occt_libm::sin(tilt) + z * occt_libm::cos(tilt))
            })
        };
        let flank = around(10.0, 0.0).zip(around(12.0, 0.5)).flat_map(|(a, b)| [a, b]).collect();
        (curve(around(11.0, 0.25 + gap).collect(), 3), patch(flank, 2, 3, 1))
    }

    fn beside_a_flank(tilt: f64) {
        for (gap, tries) in [(1.0, 128), (0.1, 1024), (0.01, 2048), (0.001, 16384)] {
            let (c, s) = thread(gap, tilt);
            assert!(all_apart(&c, &s, tries), "{gap} apart, tilted by {tilt}: not proved in {tries} steps");
        }
        for gap in [0.0, 1e-9, 1e-7] {
            let (c, s) = thread(gap, tilt);
            assert!(!all_apart(&c, &s, 100_000), "{gap} apart, tilted by {tilt}");
        }
    }

    #[test]
    fn a_thread_edge_beside_a_flank() {
        beside_a_flank(0.0);
    }

    #[test]
    fn a_tilted_thread_edge_beside_a_flank() {
        beside_a_flank(0.7);
    }

    #[test]
    fn not_covered_is_not_proved() {
        // A corner inside the curve: no bound holds across it.
        let zigzag = curve((0..5).map(|i| Pnt::new(i as f64, (i % 2) as f64, 0.0)).collect(), 1);
        let (_, s) = thread(0.0, 0.0);
        assert!(CurveBend::new(&zigzag, [0.0, 1.0]).unwrap().is_some());
        assert!(CurveBend::new(&zigzag, [0.5, 1.5]).unwrap().is_none());
        assert!(!all_apart(&zigzag, &s, 1000));
        // Beyond the end of the spline.
        assert!(CurveBend::new(&zigzag, [3.5, 4.5]).unwrap().is_none());
        // Nothing at all, right at a corner.
        assert_eq!(CurveBend::new(&zigzag, [1.0, 1.0]).unwrap().unwrap().bulge([1.0, 1.0]).all, 0.0);
    }

    #[test]
    fn a_curve_on_a_surface_that_passes_for_a_plane_is_not_covered() {
        // A line moved along another one makes a surface that counts as a plane, but its parameters are not the plane's
        // when the two are not at right angles.
        let x = |from: f64| Line::from_pnt_dir(Pnt::new(from, 0.0, 0.0), Dir::new(1.0, 0.0, 0.0).unwrap());
        let line = GeomAdaptorCurve::with_bounds(&Arc::new(occt_geom::Curve::Line(x(0.0))), -20.0, 20.0).unwrap();
        let slanted = SurfaceOfLinearExtrusionAdaptor::new(CurveAdaptor::Geom(line), Dir::new(1.0, 1.0, 0.0).unwrap());
        let plane = occt_geom::Surface::Plane(Plane::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()));
        let on = |s: SurfaceAdaptor| {
            let poles = vec![Pnt2d::new(0.0, 0.0), Pnt2d::new(1.0, 6.0), Pnt2d::new(3.0, 6.0), Pnt2d::new(5.0, 0.0)];
            let c = BSplineCurve2d::new(poles, vec![0.0, 1.0], vec![4, 4], 3, false).unwrap();
            let c = Curve2dAdaptor::Geom(Geom2dAdaptorCurve::new(&Arc::new(Curve2d::BSpline(c))).unwrap());
            let c = AdCurve::new(CurveAdaptor::OnSurface(Box::new(CurveOnSurface::new(c, s).unwrap()))).unwrap();
            assert_eq!(c.get_type(), CurveType::BSplineCurve);
            let off = c.value(0.5).unwrap().distance(&c.bspline().unwrap().value(0.5).unwrap());
            (CurveBend::new(&c, [0.0, 1.0]).unwrap().is_some(), off)
        };
        let (covered, off) = on(SurfaceAdaptor::Geom(GeomAdaptorSurface::new(&Arc::new(plane)).unwrap()));
        assert!(covered && off < 1e-12, "{off}");
        let (covered, off) = on(SurfaceAdaptor::Extrusion(Box::new(slanted)));
        assert!(!covered && off > 1.0, "{off}");
    }
}
