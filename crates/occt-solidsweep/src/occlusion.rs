//! Which parts of a slide's envelope another part of the tool hides.
//!
//! When a path of a slide meets the tool more than once, the envelope's pieces are not all on
//! the swept solid's boundary: a trailing piece that the tool covers behind it is entered from
//! inside the swept solid, a leading piece covered ahead of it is left into it, and a
//! characteristic curve whose path meets the tool elsewhere sweeps a wall inside it. Such
//! envelopes need trimming, which is not supported: these tests find them (on exact points of
//! the surfaces and curves, against the tool's faces) and refuse them with the reason.

use crate::error::{cons, Result, SweepError};
use crate::tool::Tool;
use crate::v3::*;
use occt_classify::fclass2d::FClass2d;
use occt_extrema2::int_cs::curves_face::CurvesFaceIntersector;
use occt_gp::{Dir, Lin, Pnt2d};
use occt_topo::{Face, State};

/// Lines along the slide against the tool's faces.
pub(crate) struct Rays {
    ints: Vec<CurvesFaceIntersector>,
    dir: V3,
    reach: f64,
    scale: f64,
}

impl Rays {
    pub fn new(tl: &Tool, d: V3) -> Result<Rays> {
        let mut ints = Vec::with_capacity(tl.faces.len());
        for f in &tl.faces {
            ints.push(CurvesFaceIntersector::new(&f.face, true).map_err(cons("line intersector"))?);
        }
        Ok(Rays {
            ints,
            dir: mul(d, 1.0 / norm(d)),
            reach: 1e3 * tl.scale,
            scale: tl.scale,
        })
    }

    /// Where the line through `p` along the slide meets the tool, in length along it, sorted
    /// and with touching repeats merged.
    pub fn hits(&mut self, p: V3, lo: f64, hi: f64) -> Result<Vec<f64>> {
        let lin = Lin::new(occt_gp::Ax1::new(
            pnt(p),
            Dir::new(self.dir[0], self.dir[1], self.dir[2]).map_err(cons("line"))?,
        ));
        let mut out = Vec::new();
        for it in &mut self.ints {
            it.perform(&lin, lo, hi)
                .map_err(cons("line intersection"))?;
            if !it.is_done() {
                return Err(SweepError::Construction(
                    "a line along the slide could not be met with the tool".into(),
                ));
            }
            for i in 1..=it.nb_pnt() {
                if matches!(it.state(i), State::In | State::On) {
                    out.push(it.w_parameter(i));
                }
            }
        }
        out.sort_by(f64::total_cmp);
        out.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * self.scale);
        Ok(out)
    }

    /// Whether the tool lies on the line through `p` ahead (`sign` 1) or behind (−1) of it,
    /// clear of `p` itself.
    pub fn covered(&mut self, p: V3, sign: f64) -> Result<bool> {
        let gap = 1e-6 * self.scale;
        let h = if sign > 0.0 {
            self.hits(p, gap, self.reach)?
        } else {
            self.hits(p, -self.reach, -gap)?
        };
        Ok(!h.is_empty())
    }
}

/// A few points spread over a face, inside it.
pub(crate) fn interior_points(face: &Face, want: usize) -> Result<Vec<V2>> {
    let cls = FClass2d::new(face, 1e-9).map_err(cons("classifier"))?;
    let (u0, u1, v0, v1) = occt_bnd::brep_bnd_lib::uv_bounds(face).map_err(cons("face bounds"))?;
    for n in [9usize, 23, 61] {
        let mut pts = Vec::new();
        for i in 0..n {
            for j in 0..n {
                let u = u0 + (u1 - u0) * (i as f64 + 0.5) / n as f64;
                let v = v0 + (v1 - v0) * (j as f64 + 0.5) / n as f64;
                if matches!(cls.perform(&Pnt2d::new(u, v), true), Ok(State::In)) {
                    pts.push([u, v]);
                }
            }
        }
        if pts.len() >= want {
            let step = pts.len() as f64 / want as f64;
            return Ok((0..want)
                .map(|k| pts[((k as f64 + 0.5) * step) as usize])
                .collect());
        }
    }
    Err(SweepError::Envelope(
        "a piece of the tool's surface is too thin to sample".into(),
    ))
}

/// Refuses a piece any of whose samples another part of the tool hides along the slide.
pub(crate) fn refuse_hidden(flags: &[bool], what: &str) -> Result<()> {
    if flags.iter().any(|&b| b) {
        return Err(SweepError::Envelope(format!(
            "some path of the slide meets the tool twice: another part of the tool hides {what}, and trimming the envelope there is not supported"
        )));
    }
    Ok(())
}
