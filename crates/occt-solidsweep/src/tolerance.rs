//! Honest edge tolerances. The routes fit an edge's 3D curve and its pcurves separately, each
//! within its own bound; the tolerance an edge carries must cover the distance between its 3D
//! curve and every pcurve on its surface at the same parameter, wherever along the edge, or a
//! Boolean downstream works with gaps it was not told of. `BRepCheck` samples 23 points and
//! misses peaks between them; this measures densely: every knot span of both curves (and at
//! least 32 spans), 8 points in each, the largest refined by golden section, and raises the
//! edge's tolerance to cover it (vertices then cover their edges, `UpdateTolerances`).

use crate::error::{Result, SweepError};
use occt_brepadaptor::BRepAdaptorCurve;
use occt_geom::Shape as Continuity;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Builder;
use occt_topo::{Edge, Face, Orientation, Shape, ShapeEnum};

fn err<E: std::fmt::Display>(e: E) -> SweepError {
    SweepError::Construction(format!("edge tolerance: {e}"))
}

/// The largest distance between `c3` and `cs` over `[a, b]`.
fn deviation(c3: &BRepAdaptorCurve, cs: &BRepAdaptorCurve, a: f64, b: f64) -> Result<f64> {
    let d =
        |t: f64| -> Result<f64> { Ok(c3.d0(t).map_err(err)?.distance(&cs.d0(t).map_err(err)?)) };
    let mut cuts: Vec<f64> = vec![a, b];
    for c in [c3, cs] {
        if let Ok(iv) = c.intervals(Continuity::CN) {
            cuts.extend(iv.into_iter().filter(|&t| t > a && t < b));
        }
    }
    for i in 1..32 {
        cuts.push(a + (b - a) * i as f64 / 32.0);
    }
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|x, y| (*x - *y).abs() <= 1e-12 * (b - a).abs());
    // 8 points in each span, the ends included
    let mut best = (0.0f64, a, a, b);
    for w in cuts.windows(2) {
        let (l, h) = (w[0], w[1]);
        let step = (h - l) / 7.0;
        for k in 0..8 {
            let t = l + step * k as f64;
            let v = d(t)?;
            if v > best.0 {
                best = (v, t, (t - step).max(a), (t + step).min(b));
            }
        }
    }
    // golden section about the largest sample
    let (mut v, _, mut l, mut h) = best;
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..60 {
        let (x1, x2) = (h - g * (h - l), l + g * (h - l));
        let (d1, d2) = (d(x1)?, d(x2)?);
        v = v.max(d1).max(d2);
        if d1 > d2 {
            h = x2;
        } else {
            l = x1;
        }
    }
    Ok(v)
}

/// Raises every edge's tolerance of `s` to the deviation between its 3D curve and its pcurves.
pub(crate) fn honest(s: &Shape) -> Result<()> {
    let b = Builder;
    let mut raised = false;
    let mut fx = Explorer::find(s, ShapeEnum::Face);
    while fx.more() {
        let f = Face::from_shape_unchecked(fx.current().clone());
        fx.next();
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            if bt::degenerated(&e) {
                continue;
            }
            let c3 = BRepAdaptorCurve::new(&e).map_err(err)?;
            let (a, z) = (c3.first_parameter(), c3.last_parameter());
            // a seam has a pcurve for each side
            let mut sides = vec![e.clone()];
            if bt::is_closed_on_face(&e, &f) {
                let o = if e.as_shape().orientation() == Orientation::Reversed {
                    Orientation::Forward
                } else {
                    Orientation::Reversed
                };
                sides.push(Edge::from_shape_unchecked(e.as_shape().oriented(o)));
            }
            let mut dev = 0.0f64;
            for side in &sides {
                let cs = BRepAdaptorCurve::on_face(side, &f).map_err(err)?;
                dev = dev.max(deviation(&c3, &cs, a, z)?);
            }
            // the tolerance covers the deviation found, with room for a peak the refinement
            // located only to the width of its last bracket
            let need = 1.01 * dev;
            if need > bt::tolerance_edge(&e) {
                b.update_edge_tol(&e, need).map_err(err)?;
                raised = true;
            }
        }
    }
    if raised {
        occt_brepbuilder::brep_lib::update_tolerances(s, false).map_err(err)?;
    }
    Ok(())
}
