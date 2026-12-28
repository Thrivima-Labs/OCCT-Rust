// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! The surface of a blend along a chain of edges, through as many sections as it needs.
//!
//! A cubic through sections at even steps, twice differentiable everywhere, cannot follow a blend beside a
//! knot of the edge: the ball's track bends there from one curve into another. So the sections are joined by
//! cubics that take the place and the speed of the blend at each of them, and more are taken only where
//! the surface is still off half way between two.

use occt_geom::BSplineSurface;
use occt_gp::Pnt;

use crate::error::{Error, Result};

/// How far a cubic may be from the blend half way between two sections. The section there is taken too, and
/// two cubics of half the length are some ten times as good.
const FIT: f64 = 4e-8;
/// The most sections along one edge.
const MOST: usize = 2000;

/// The poles of a section, across the blend, as `x w, y w, z w, w`.
pub(crate) type Section = Vec<[f64; 4]>;

/// An edge of the chain, as it runs.
pub(crate) struct Run<'a> {
    pub from: f64,
    pub to: f64,
    /// Where the edge's curve changes from one polynomial into another, in between.
    pub knots: Vec<f64>,
    /// How fast the edge's curve runs.
    pub speed: &'a dyn Fn(f64) -> Result<f64>,
    /// The sections at parameters in the order the edge runs.
    pub sections: &'a dyn Fn(&[f64]) -> Result<Vec<Section>>,
}

pub(crate) struct Skin {
    pub surface: BSplineSurface,
    /// Where each edge of the chain begins on it.
    pub starts: Vec<f64>,
}

#[derive(Clone)]
struct Station {
    t: f64,
    at: Section,
    /// Its change by the edge's parameter.
    by: Section,
}

fn mix(terms: &[(f64, &Section)]) -> Section {
    let mut sum = vec![[0.; 4]; terms[0].1.len()];
    for (k, s) in terms {
        for (a, b) in sum.iter_mut().zip(s.iter()) {
            for i in 0..4 {
                a[i] += k * b[i];
            }
        }
    }
    sum
}

/// How far `true_one` lies beside a surface that has `a` there and changes by `by`: the edge's curve may be a
/// little uneven, and a section that sits somewhat further along the same blend is no error.
fn beside(a: &Section, by: &Section, true_one: &Section) -> f64 {
    let dot = |p: &[f64; 4], q: &[f64; 4]| (0..4).map(|i| p[i] * q[i]).sum::<f64>();
    let off = mix(&[(1., true_one), (-1., a)]);
    let sum = |s: &Section| s.iter().zip(by).map(|(p, q)| dot(p, q)).sum::<f64>();
    let along = sum(&off) / sum(by).max(1e-30);
    apart(&mix(&[(1., a), (along, by)]), true_one)
}

fn apart(a: &Section, b: &Section) -> f64 {
    let place = |p: &[f64; 4]| [p[0] / p[3], p[1] / p[3], p[2] / p[3]];
    a.iter()
        .zip(b)
        .map(|(a, b)| {
            let (p, q) = (place(a), place(b));
            let d = ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
            d.max((a[3] - b[3]).abs())
        })
        .fold(0., f64::max)
}

/// The stations at `ts`; their changes by differences that stay within the edge.
fn stations(run: &Run, ts: &[f64]) -> Result<Vec<Station>> {
    let e = 2e-5 * (run.to - run.from);
    let ahead = |t: f64| (run.to - t) / e > 1.5;
    // At a knot the blend bends at once, so one side is looked at.
    let behind = |t: f64| (t - run.from) / e > 1.5 && !run.knots.iter().any(|k| (k - t).abs() < 1.5 * e.abs());
    let mut all: Vec<f64> = vec![];
    for &t in ts {
        all.extend(match (behind(t), ahead(t)) {
            (true, true) => [t - e, t, t + e],
            (false, _) => [t, t + e, t + 2. * e],
            (true, false) => [t - 2. * e, t - e, t],
        });
    }
    let found = (run.sections)(&all)?;
    if found.len() != all.len() {
        return Err(Error::Construction("a section of the blend is missing"));
    }
    Ok(ts
        .iter()
        .zip(found.chunks(3))
        .map(|(&t, s)| {
            let (at, by) = match (behind(t), ahead(t)) {
                (true, true) => (&s[1], [-0.5, 0., 0.5]),
                (false, _) => (&s[0], [-1.5, 2., -0.5]),
                (true, false) => (&s[2], [0.5, -2., 1.5]),
            };
            Station { t, at: at.clone(), by: mix(&[(by[0] / e, &s[0]), (by[1] / e, &s[1]), (by[2] / e, &s[2])]) }
        })
        .collect())
}

/// The stations of one edge, close enough for cubics between them.
fn follow(run: &Run) -> Result<Vec<Station>> {
    follow_with_init(run, None)
}

fn follow_with_init(run: &Run, min_per_span: Option<usize>) -> Result<Vec<Station>> {
    let whole = run.to - run.from;
    let mut ts = vec![run.from];
    let ends = run.knots.iter().copied().filter(|k| ((k - run.from) / whole).clamp(1e-6, 1. - 1e-6) == (k - run.from) / whole);
    for end in ends.chain([run.to]).collect::<Vec<_>>() {
        let start = ts[ts.len() - 1];
        let n = min_per_span.unwrap_or_else(|| ((16. * (end - start) / whole).ceil() as usize).max(2));
        ts.extend((1..=n).map(|i| if i == n { end } else { start + (end - start) * i as f64 / n as f64 }));
    }
    let mut done = stations(run, &ts)?;
    let mut open: Vec<bool> = vec![true; done.len() - 1];
    while open.iter().any(|&o| o) {
        let mid: Vec<f64> = (0..open.len()).filter(|&i| open[i]).map(|i| 0.5 * (done[i].t + done[i + 1].t)).collect();
        let mut new = stations(run, &mid)?.into_iter();
        let (mut next, mut still) = (vec![], vec![]);
        for i in 0..open.len() {
            next.push(done[i].clone());
            if !open[i] {
                still.push(false);
                continue;
            }
            let Some(m) = new.next() else { break };
            let h = done[i + 1].t - done[i].t;
            let cubic = mix(&[(0.5, &done[i].at), (0.5, &done[i + 1].at), (h / 8., &done[i].by), (-h / 8., &done[i + 1].by)]);
            // What a station tells is kept in any case.
            let go_on = beside(&cubic, &m.by, &m.at) > FIT && h.abs() > 1e-5 * whole.abs();
            next.push(m);
            still.extend([go_on, go_on]);
        }
        next.push(done[done.len() - 1].clone());
        if next.len() > MOST {
            return Err(Error::NotDone("the blend is too rough for its surface"));
        }
        (done, open) = (next, still);
    }
    Ok(done)
}

/// Whether an edge of the blend runs back against the other one: past the curvature of the rim it would cross
/// itself, however little.
fn turns_back(s: &Station) -> bool {
    // The change of the place itself, without the weight.
    let speed = |k: usize| {
        let (p, d) = (&s.at[k], &s.by[k]);
        [0, 1, 2].map(|i| (d[i] - p[i] / p[3] * d[3]) / p[3])
    };
    let (a, b) = (speed(0), speed(s.at.len() - 1));
    let dot = |p: &[f64; 3], q: &[f64; 3]| p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
    dot(&a, &b) < -1e-7 * dot(&a, &a).max(dot(&b, &b))
}

/// The length of the edge between two parameters.
fn length(run: &Run, a: f64, b: f64) -> Result<f64> {
    const X: [f64; 5] = [0., 0.538_469_310_105_683, -0.538_469_310_105_683, 0.906_179_845_938_664, -0.906_179_845_938_664];
    const W: [f64; 5] = [0.568_888_888_888_889, 0.478_628_670_499_366, 0.478_628_670_499_366, 0.236_926_885_056_189, 0.236_926_885_056_189];
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    X.iter().zip(W).map(|(x, w)| Ok(w * h.abs() * (run.speed)(m + h * x)?)).sum()
}

/// `across`: the degree of the sections, whose poles are those of one span. `closed`: the last run ends where the
/// first begins.
pub(crate) fn skin(runs: &[Run], across: usize, rational: bool, closed: bool) -> Result<Skin> {
    // Each edge's stations with the changes by its length.
    let mut knots = vec![0.];
    let mut starts = vec![];
    let mut all: Vec<Vec<Station>> = vec![];
    for run in runs {
        let mut found = follow(run)?;
        if found.iter().any(turns_back) {
            return Err(Error::RadiusTooBig("the blend is wider than its rim is round"));
        }
        starts.push(knots[knots.len() - 1]);
        for w in found.windows(2) {
            let step = length(run, w[0].t, w[1].t)?;
            knots.push(knots[knots.len() - 1] + step);
        }
        for s in &mut found {
            let speed = (run.speed)(s.t)? * (run.to - run.from).signum();
            if speed.abs() < 1e-9 {
                return Err(Error::NotDone("an edge that stands still"));
            }
            s.by = mix(&[(1. / speed, &s.by)]);
        }
        all.push(found);
    }
    let n = all.len();
    for k in usize::from(!closed)..n {
        let (end, start) = (&all[(k + n - 1) % n], &all[k]);
        if apart(&end[end.len() - 1].at, &start[0].at) > 1e-7 {
            return Err(Error::NotDone("the blend does not close"));
        }
    }
    // Poles: where the changes on both sides agree one is enough, and the knot stays smooth.
    let mut rows: Vec<Section> = vec![];
    let mut mults: Vec<i32> = vec![];
    let mut at = 0;
    for k in 0..n {
        let before = {
            let p = &all[(k + n - 1) % n];
            p[p.len() - 1].clone()
        };
        let mine = &all[k];
        for i in 0..mine.len() - 1 {
            let h = knots[at + 1] - knots[at];
            let h0 = if at == 0 { knots[knots.len() - 1] - knots[knots.len() - 2] } else { knots[at] - knots[at - 1] };
            let s = &mine[i];
            if at == 0 && !closed {
                rows.extend([s.at.clone(), mix(&[(1., &s.at), (h / 3., &s.by)])]);
                mults.push(4);
                at += 1;
                continue;
            }
            let left = if i == 0 { &before.by } else { &s.by };
            let jump = mix(&[(1., left), (-1., &s.by)]).iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
            let by = mix(&[(0.5, left), (0.5, &s.by)]);
            if jump < 1e-6 {
                rows.push(mix(&[(1., &s.at), (-h0 / 3., &by)]));
                rows.push(mix(&[(1., &s.at), (h / 3., &by)]));
                mults.push(2);
            } else {
                rows.push(mix(&[(1., &s.at), (-h0 / 3., left)]));
                rows.push(s.at.clone());
                rows.push(mix(&[(1., &s.at), (h / 3., &s.by)]));
                mults.push(3);
            }
            at += 1;
        }
    }
    mults.push(mults[0]);
    if !closed {
        let end = &all[n - 1][all[n - 1].len() - 1];
        let h = knots[knots.len() - 1] - knots[knots.len() - 2];
        rows.extend([mix(&[(1., &end.at), (-h / 3., &end.by)]), end.at.clone()]);
    }
    // The poles of a periodic spline begin with the third last that its first span needs.
    if closed && mults[0] == 3 {
        rows.rotate_left(1);
    }
    if rows.iter().flatten().any(|p| p[3] < 1e-4) {
        return Err(Error::Construction("a blend that turns too far for one arc"));
    }
    let poles: Vec<Pnt> = rows.iter().flatten().map(|p| Pnt::new(p[0] / p[3], p[1] / p[3], p[2] / p[3])).collect();
    let ends = [across as i32 + 1; 2];
    let surface = if rational {
        let weights: Vec<f64> = rows.iter().flatten().map(|p| p[3]).collect();
        BSplineSurface::new_rational(&poles, &weights, across + 1, &knots, &[0., 1.], &mults, &ends, 3, across as i32, closed, false)?
    } else {
        BSplineSurface::new(&poles, across + 1, &knots, &[0., 1.], &mults, &ends, 3, across as i32, closed, false)?
    };
    Ok(Skin { surface, starts })
}

/// The open clamped counterpart of [`closed_skin`]: splits each run at its interior knots so
/// tiny knot spans get proportional finite-difference steps and repeated C¹ knots keep exact
/// one-sided left/right speeds (`mult = 3`) while smooth C² knots stay C¹ (`mult = 2`).
pub(crate) fn open_skin(runs: &[Run], across: usize, rational: bool) -> Result<Skin> {
    let mut knots = vec![0.];
    let mut starts = vec![];
    let mut pieces: Vec<Vec<Station>> = vec![];
    for run in runs {
        starts.push(*knots.last().unwrap());
        let whole = run.to - run.from;
        let mut span_ends = vec![run.from];
        for &k in &run.knots {
            let frac = (k - run.from) / whole;
            if frac > 1e-9 && frac < 1. - 1e-9 {
                if span_ends.last().is_none_or(|&prev| (k - prev).abs() > 1e-12 * whole.abs()) {
                    span_ends.push(k);
                }
            }
        }
        span_ends.push(run.to);
        for w in span_ends.windows(2) {
            let sub = Run {
                from: w[0],
                to: w[1],
                knots: vec![],
                speed: run.speed,
                sections: run.sections,
            };
            let n_init = ((16. * (w[1] - w[0]) / whole).ceil() as usize).max(2);
            let mut found = follow_with_init(&sub, Some(n_init))?;
            if found.iter().any(turns_back) {
                return Err(Error::RadiusTooBig("the blend is wider than its rim is round"));
            }
            for sw in found.windows(2) {
                let step = length(&sub, sw[0].t, sw[1].t)?;
                if step > 1e-12 {
                    knots.push(*knots.last().unwrap() + step);
                } else {
                    return Err(Error::NotDone("an edge span of zero length"));
                }
            }
            let dir_sign = (sub.to - sub.from).signum();
            for s in &mut found {
                let speed = (sub.speed)(s.t)? * dir_sign;
                if speed.abs() < 1e-9 {
                    return Err(Error::NotDone("an edge that stands still"));
                }
                s.by = mix(&[(1. / speed, &s.by)]);
            }
            pieces.push(found);
        }
    }
    if pieces.is_empty() {
        return Err(Error::Construction("open_skin: no runs"));
    }
    // Check continuity across consecutive pieces.
    for w in pieces.windows(2) {
        let end = &w[0][w[0].len() - 1];
        let start = &w[1][0];
        if apart(&end.at, &start.at) > 1e-6 {
            return Err(Error::NotDone("open blend pieces do not meet"));
        }
    }

    // Flatten into knots + left/right tangents at each station.
    // Total stations = knots.len().
    let mut st_at: Vec<Section> = Vec::with_capacity(knots.len());
    let mut st_left: Vec<Section> = Vec::with_capacity(knots.len());
    let mut st_right: Vec<Section> = Vec::with_capacity(knots.len());
    for (pi, piece) in pieces.iter().enumerate() {
        for (si, s) in piece.iter().enumerate() {
            if pi > 0 && si == 0 {
                // Junction with previous piece's end: keep left derivative from previous piece
                // and right derivative from current piece!
                *st_right.last_mut().unwrap() = s.by.clone();
                continue;
            }
            st_at.push(s.at.clone());
            st_left.push(s.by.clone());
            st_right.push(s.by.clone());
        }
    }
    let m = st_at.len();
    if m != knots.len() || m < 2 {
        return Err(Error::Construction("open_skin: station/knot count mismatch"));
    }

    let mut rows: Vec<Section> = Vec::new();
    let mut mults: Vec<i32> = Vec::with_capacity(m);

    // Start station (clamped, mult = 4): P_0 and P_0 + (h_0 / 3) * D_0^+.
    let h0 = knots[1] - knots[0];
    rows.push(st_at[0].clone());
    rows.push(mix(&[(1., &st_at[0]), (h0 / 3., &st_right[0])]));
    mults.push(4);

    // Interior stations: mult = 2 when left and right derivatives agree, else mult = 3.
    for i in 1..m - 1 {
        let h_prev = knots[i] - knots[i - 1];
        let h_next = knots[i + 1] - knots[i];
        let jump = mix(&[(1., &st_left[i]), (-1., &st_right[i])])
            .iter()
            .flatten()
            .fold(0.0_f64, |mx, x| mx.max(x.abs()));
        if jump < 1e-6 {
            let by = mix(&[(0.5, &st_left[i]), (0.5, &st_right[i])]);
            rows.push(mix(&[(1., &st_at[i]), (-h_prev / 3., &by)]));
            rows.push(mix(&[(1., &st_at[i]), (h_next / 3., &by)]));
            mults.push(2);
        } else {
            rows.push(mix(&[(1., &st_at[i]), (-h_prev / 3., &st_left[i])]));
            rows.push(st_at[i].clone());
            rows.push(mix(&[(1., &st_at[i]), (h_next / 3., &st_right[i])]));
            mults.push(3);
        }
    }

    // End station (clamped, mult = 4): P_last - (h_last / 3) * D_last^- and P_last.
    let h_last = knots[m - 1] - knots[m - 2];
    rows.push(mix(&[(1., &st_at[m - 1]), (-h_last / 3., &st_left[m - 1])]));
    rows.push(st_at[m - 1].clone());
    mults.push(4);

    if rows.iter().flatten().any(|p| p[3] < 1e-4) {
        return Err(Error::Construction("a blend that turns too far for one arc"));
    }
    let poles: Vec<Pnt> = rows
        .iter()
        .flatten()
        .map(|p| Pnt::new(p[0] / p[3], p[1] / p[3], p[2] / p[3]))
        .collect();
    let ends = [across as i32 + 1; 2];
    let surface = if rational {
        let weights: Vec<f64> = rows.iter().flatten().map(|p| p[3]).collect();
        BSplineSurface::new_rational(
            &poles,
            &weights,
            across + 1,
            &knots,
            &[0., 1.],
            &mults,
            &ends,
            3,
            across as i32,
            false,
            false,
        )?
    } else {
        BSplineSurface::new(
            &poles,
            across + 1,
            &knots,
            &[0., 1.],
            &mults,
            &ends,
            3,
            across as i32,
            false,
            false,
        )?
    };
    Ok(Skin { surface, starts })
}
