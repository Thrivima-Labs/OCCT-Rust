//! The developable surface ruled between two curves (beyond OCCT, which has none).
//!
//! A ruling joins `c1(t)` to `c2(s)` where one plane touches both curves: the chord and the two
//! tangents are coplanar,
//!
//! ```text
//! F(t, s) = det[c2(s) − c1(t), c1'(t), c2'(s)] = 0,
//! ```
//!
//! and the surface's tangent plane is then that plane all along the ruling. A ruled surface that
//! joins equal parameters (a loft) is a different, twisted surface. The relation `F = 0` is a curve
//! in the `(t, s)` plane; it is traced by pseudo-arclength continuation, so the two ends may stand
//! still or race (one rail's parameter turning back, or its speed going to zero against the other's)
//! without loss: the trace is parametrised by its own arclength, not by `t` or `s`. Sampled
//! evenly along that arclength, each sample corrected onto `F = 0` by Newton's method, the two
//! rails are interpolated by cubic B-splines on the same parameters and joined by straight
//! sections, a B-spline surface of degree (3, 1). The number of spans is doubled until each rail's
//! interpolant stays within the tolerance of the traced curve point midway between samples.

use occt_approx::interpolate::GeomApiInterpolate;
use occt_geom::{BSplineSurface, GeomCurve, HCurve};
use occt_gp::{Pnt, Vec3};

use crate::error::{Error, Result};

/// The developable surface between `c1` and `c2`, from the ruling joining `c1(from.0)` to
/// `c2(from.1)` to the one joining `c1(to.0)` to `c2(to.1)`, along the rulings that touch both
/// curves in one plane. Both end pairs must satisfy that condition (within `tol` in length) and be
/// joined by one branch of it. `tol` bounds how far the rails may stray from the curves.
///
/// The surface's u runs from 0 to 1 along the trace, its v from 0 on `c1` to 1 on `c2`.
pub fn developable_surface(
    c1: &HCurve,
    c2: &HCurve,
    from: (f64, f64),
    to: (f64, f64),
    tol: f64,
) -> Result<BSplineSurface> {
    if !(tol > 0.0) {
        return Err(Error::Domain(
            "developable surface: tolerance must be positive",
        ));
    }
    let rel = Relation::new(c1, c2, from)?;
    for (t, s) in [from, to] {
        if rel.residual_length(t, s)? > tol {
            return Err(Error::Domain(
                "developable surface: an end pair has no plane touching both curves",
            ));
        }
    }
    let trace = rel.trace(from, to)?;
    let mut spans = 16usize;
    loop {
        let (params, pts1, pts2) = rel.sample(&trace, spans)?;
        let rail1 = interpolate(&pts1, &params)?;
        let rail2 = interpolate(&pts2, &params)?;
        // Midway between samples, against the traced curves.
        let mut worst = 0.0_f64;
        for k in 0..spans {
            let u = 0.5 * (params[k] + params[k + 1]);
            let (t, s) = rel.at(&trace, u)?;
            let q1 = c1.value(t)?;
            let q2 = c2.value(s)?;
            worst = worst
                .max(rail1.value(u)?.distance(&q1))
                .max(rail2.value(u)?.distance(&q2));
        }
        if worst <= tol {
            return ruled(&rail1, &rail2);
        }
        if spans >= 4096 {
            return Err(Error::NotDone(
                "developable surface: rails do not converge to the tolerance",
            ));
        }
        spans *= 2;
    }
}

fn interpolate(pts: &[Pnt], params: &[f64]) -> Result<occt_geom::BSplineCurve> {
    let mut it = GeomApiInterpolate::with_parameters(pts, params, false, 1e-12)?;
    it.perform()?;
    if !it.is_done() {
        return Err(Error::NotDone(
            "developable surface: rail interpolation failed",
        ));
    }
    Ok(it.curve()?)
}

/// The surface of straight sections between two rails with the same knots.
fn ruled(r1: &occt_geom::BSplineCurve, r2: &occt_geom::BSplineCurve) -> Result<BSplineSurface> {
    if r1.knots() != r2.knots()
        || r1.multiplicities() != r2.multiplicities()
        || r1.degree() != r2.degree()
    {
        return Err(Error::Construction(
            "developable surface: rails differ in knots",
        ));
    }
    let mut poles = Vec::with_capacity(2 * r1.poles().len());
    for (a, b) in r1.poles().iter().zip(r2.poles()) {
        poles.push(*a);
        poles.push(*b);
    }
    Ok(BSplineSurface::new(
        &poles,
        2,
        r1.knots(),
        &[0.0, 1.0],
        r1.multiplicities(),
        &[2, 2],
        r1.degree(),
        1,
        false,
        false,
    )?)
}

/// `F(t, s)` and its gradient, in coordinates scaled by each curve's speed at the start so the
/// trace's arclength weighs both rails alike.
struct Relation<'a> {
    c1: &'a HCurve,
    c2: &'a HCurve,
    k1: f64,
    k2: f64,
}

/// A traced polyline in the scaled `(x, y) = (k1 t, k2 s)` plane, with its cumulative length.
struct Trace {
    pts: Vec<(f64, f64)>,
    len: Vec<f64>,
}

impl<'a> Relation<'a> {
    fn new(c1: &'a HCurve, c2: &'a HCurve, from: (f64, f64)) -> Result<Self> {
        let k1 = c1.d1(from.0)?.d1.magnitude();
        let k2 = c2.d1(from.1)?.d1.magnitude();
        if !(k1 > 0.0 && k2 > 0.0) {
            return Err(Error::Domain(
                "developable surface: a curve stands still at the start",
            ));
        }
        Ok(Self { c1, c2, k1, k2 })
    }

    /// F, ∂F/∂x and ∂F/∂y at scaled (x, y).
    fn eval(&self, x: f64, y: f64) -> Result<(f64, f64, f64)> {
        let a = self.c1.d2(x / self.k1)?;
        let b = self.c2.d2(y / self.k2)?;
        let chord = Vec3::from_points(&a.p, &b.p);
        let det = |u: &Vec3, v: &Vec3, w: &Vec3| u.dot(&v.crossed(w));
        let f = det(&chord, &a.d1, &b.d1);
        let ft = det(&chord, &a.d2, &b.d1);
        let fs = det(&chord, &a.d1, &b.d2);
        Ok((f, ft / self.k1, fs / self.k2))
    }

    /// How far, in length, (t, s) is from touching: F over the tangents' cross product size.
    fn residual_length(&self, t: f64, s: f64) -> Result<f64> {
        let a = self.c1.d1(t)?;
        let b = self.c2.d1(s)?;
        let n = a.d1.crossed(&b.d1).magnitude();
        let f = Vec3::from_points(&a.p, &b.p).dot(&a.d1.crossed(&b.d1));
        if n <= f64::MIN_POSITIVE {
            // Parallel tangents span a plane with any chord.
            return Ok(0.0);
        }
        Ok((f / n).abs())
    }

    /// Newton's method on F along its gradient (the least step onto F = 0).
    fn correct(&self, mut x: f64, mut y: f64) -> Result<(f64, f64)> {
        for _ in 0..50 {
            let (f, gx, gy) = self.eval(x, y)?;
            let g2 = gx * gx + gy * gy;
            if g2 <= f64::MIN_POSITIVE {
                return Err(Error::NotDone("developable surface: singular relation"));
            }
            let (dx, dy) = (-f * gx / g2, -f * gy / g2);
            x += dx;
            y += dy;
            if dx.hypot(dy) <= 1e-15 * (1.0 + x.abs().max(y.abs())) {
                return Ok((x, y));
            }
        }
        Ok((x, y))
    }

    fn trace(&self, from: (f64, f64), to: (f64, f64)) -> Result<Trace> {
        let start = (self.k1 * from.0, self.k2 * from.1);
        let end = (self.k1 * to.0, self.k2 * to.1);
        let span = (end.0 - start.0).hypot(end.1 - start.1);
        if span <= 0.0 {
            return Err(Error::Domain(
                "developable surface: the two end rulings coincide",
            ));
        }
        let h = span / 2000.0;
        let mut pts = vec![start];
        let mut len = vec![0.0];
        let mut dir: Option<(f64, f64)> = None;
        let mut cur = start;
        // A branch runs at most a few times the ends' distance; past that it misses `to`.
        let max_steps = 200_000;
        for _ in 0..max_steps {
            let (_, gx, gy) = self.eval(cur.0, cur.1)?;
            let g = gx.hypot(gy);
            if g <= f64::MIN_POSITIVE {
                return Err(Error::NotDone(
                    "developable surface: singular point on the trace",
                ));
            }
            let mut tan = (-gy / g, gx / g);
            let want = match dir {
                Some(d) => d,
                None => ((end.0 - cur.0) / span, (end.1 - cur.1) / span),
            };
            if tan.0 * want.0 + tan.1 * want.1 < 0.0 {
                tan = (-tan.0, -tan.1);
            }
            let to_end = (end.0 - cur.0).hypot(end.1 - cur.1);
            if to_end <= 1.5 * h {
                let last = *len.last().unwrap();
                pts.push(end);
                len.push(last + to_end);
                return Ok(Trace { pts, len });
            }
            let next = self.correct(cur.0 + h * tan.0, cur.1 + h * tan.1)?;
            let step = (next.0 - cur.0).hypot(next.1 - cur.1);
            let last = *len.last().unwrap();
            pts.push(next);
            len.push(last + step);
            dir = Some(((next.0 - cur.0) / step, (next.1 - cur.1) / step));
            cur = next;
        }
        Err(Error::NotDone(
            "developable surface: the trace does not reach the end ruling",
        ))
    }

    /// (t, s) at fraction `u` of the trace's length, corrected onto F = 0.
    fn at(&self, tr: &Trace, u: f64) -> Result<(f64, f64)> {
        let total = *tr.len.last().unwrap();
        let target = u.clamp(0.0, 1.0) * total;
        let i = match tr.len.binary_search_by(|l| l.partial_cmp(&target).unwrap()) {
            Ok(i) => return Ok((tr.pts[i].0 / self.k1, tr.pts[i].1 / self.k2)),
            Err(i) => i.clamp(1, tr.len.len() - 1),
        };
        let w = (target - tr.len[i - 1]) / (tr.len[i] - tr.len[i - 1]);
        let (a, b) = (tr.pts[i - 1], tr.pts[i]);
        let (x, y) = self.correct(a.0 + w * (b.0 - a.0), a.1 + w * (b.1 - a.1))?;
        Ok((x / self.k1, y / self.k2))
    }

    fn sample(&self, tr: &Trace, spans: usize) -> Result<(Vec<f64>, Vec<Pnt>, Vec<Pnt>)> {
        let mut params = Vec::with_capacity(spans + 1);
        let mut p1 = Vec::with_capacity(spans + 1);
        let mut p2 = Vec::with_capacity(spans + 1);
        let n = tr.pts.len() - 1;
        for k in 0..=spans {
            let u = k as f64 / spans as f64;
            // The ends are the given rulings exactly.
            let (t, s) = if k == 0 {
                (tr.pts[0].0 / self.k1, tr.pts[0].1 / self.k2)
            } else if k == spans {
                (tr.pts[n].0 / self.k1, tr.pts[n].1 / self.k2)
            } else {
                self.at(tr, u)?
            };
            params.push(u);
            p1.push(self.c1.value(t)?);
            p2.push(self.c2.value(s)?);
        }
        Ok((params, p1, p2))
    }
}
