//! Public entry points.

use crate::error::{cons, Result, SweepError};
use crate::motion::{Frame, Motion};
use crate::profile::{fit_profile, steady_solid};
use crate::shadow::{angular_frame, build_shadow};
use crate::tool::Tool;
use crate::v3::*;
use occt_motion::RigidMotion;
use occt_topo::Shape;
use std::f64::consts::PI;

fn check_range(t0: f64, t1: f64) -> Result<()> {
    if !(t0.is_finite() && t1.is_finite()) || t1 <= t0 {
        return Err(SweepError::BadMotion(
            "the motion's range must run forward (t1 > t0)".into(),
        ));
    }
    Ok(())
}

/// Bounding box of the shadow of a point set, with a margin.
fn shadow_box(fr: &Frame, sref: f64, pts: &[V3], margin: f64) -> [f64; 4] {
    let mut b = [
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ];
    for p in pts {
        let (q, _) = fr.project(*p, sref);
        b[0] = b[0].min(q[0]);
        b[1] = b[1].max(q[0]);
        b[2] = b[2].min(q[1]);
        b[3] = b[3].max(q[1]);
    }
    [b[0] - margin, b[1] + margin, b[2] - margin, b[3] + margin]
}

/// The solid `tool` fills as it moves under `motion` from `t0` to `t1`.
///
/// A whole turn (or more) sweeps the solid of revolution of the tool's shadow. Any other motion
/// is assembled from the tool's envelope (trailing faces at the start, leading faces at the end,
/// the characteristic curves and silhouette edges carried along between) and returned only if
/// its volume certifies it: refused when some path of the motion meets the tool twice or the
/// envelope folds through itself.
pub fn sweep_solid(tool: &Shape, motion: &Motion, t0: f64, t1: f64) -> Result<Shape> {
    crate::timing::start();
    let s = solid(tool, motion, t0, t1)?;
    crate::timing::mark("swept solid");
    crate::tolerance::honest(&s)?;
    crate::timing::mark("tolerances");
    crate::valid::check(&s, "the swept solid")?;
    crate::timing::mark("checked");
    Ok(s)
}

/// [`sweep_solid`] before the gate.
fn solid(tool: &Shape, motion: &Motion, t0: f64, t1: f64) -> Result<Shape> {
    check_range(t0, t1)?;
    let tool = &crate::tool::healed(tool)?;
    let fr = motion.frame()?;
    let tl = Tool::new(tool)?;
    if let (Motion::Turn { .. }, true) = (motion, t1 - t0 >= 2.0 * PI - 1e-12) {
        return whole_turn(&tl, &fr);
    }
    partial(tool, &tl, motion, &fr, t0, t1).map(|r| r.0)
}

/// The envelope route for a motion that is neither a whole turn nor carries the tool through;
/// with whether the layered route built it.
fn partial(
    tool: &Shape,
    tl: &Tool,
    motion: &Motion,
    fr: &Frame,
    t0: f64,
    t1: f64,
) -> Result<(Shape, bool)> {
    let mut fr = *fr;
    // a slide shorter than the tolerance the pieces are sewn with (at least 1e-6 of the tool's
    // size) leaves walls the sewing would close up: refused, rather than a solid built from them
    if let Frame::Linear { d, .. } = fr {
        let dist = norm(d) * (t1 - t0);
        if dist <= 1e-6 * tl.scale {
            return Err(SweepError::BadMotion(format!(
                "the slide moves the tool by {dist:.1e}, within the tolerance its faces are sewn with ({:.1e}); the swept solid is the tool itself to that tolerance",
                1e-6 * tl.scale
            )));
        }
    }
    if let Frame::Axial { o, a, k, .. } = fr {
        // On the axis the paths shrink to points (a turn) or to lines (a screw), and axial
        // coordinates are singular there. A screw is then swept in global helical coordinates,
        // where it is an exact slide; a turn has no such chart.
        let mut rays = crate::occlusion::Rays::new(tl, a)?;
        if !rays.hits(o, -1e3 * tl.scale, 1e3 * tl.scale)?.is_empty() {
            match motion {
                Motion::Screw { axis, .. } if k != 0.0 => fr = Frame::helical(axis, k),
                _ => {
                    return Err(SweepError::Envelope(
                        "the turn's axis passes through the tool; a turn that stops partway is built only for tools clear of the axis".into(),
                    ))
                }
            }
        }
    }
    let pts = tl.samples(24);
    // Axial coordinates hold one branch of angles: the sweep must fit in it. A turn that does not
    // brings the tool back over where it started; a screw that does not may bring it back over
    // its earlier turns (a pin taller than the lead), and is swept in global helical
    // coordinates, where the paths are whole helices (the layered route unites the turns).
    if let Frame::Axial { k, .. } = fr {
        let sref = angular_frame(tl, &fr)?;
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for p in &pts {
            let (_, s) = fr.project(*p, sref);
            lo = lo.min(s);
            hi = hi.max(s);
        }
        // (the samples are a hair inside the tool's angular extent: the margin covers it)
        if (t1 - t0) + (hi - lo) >= 2.0 * PI - 1e-3 {
            match motion {
                Motion::Screw { axis, .. } if k != 0.0 => {
                    fr = Frame::helical(axis, k);
                    // the turns overlap where a helix meets the tool more than once: the
                    // layered route, which also says when none does
                    let win = shadow_box(&fr, 0.0, &pts, 0.05 * tl.scale);
                    if let Some(s) = crate::layered::layered_solid(tl, &fr, t0, t1, win)? {
                        return Ok((s, true));
                    }
                }
                _ => {
                    return Err(SweepError::Envelope(
                        "the turn carries the tool round onto where it started; only a whole turn is swept then".into(),
                    ))
                }
            }
        }
    }
    let fr = &fr;
    let sref = angular_frame(tl, fr)?;
    // the certificate: the motion sweeps (t1 − t0) times the shadow's measure in orbit coordinates
    let window = shadow_box(fr, sref, &pts, 0.05 * tl.scale);
    let sh = build_shadow(tl, *fr, window)?;
    let prof = fit_profile(&sh)?;
    let measure = match *fr {
        Frame::Linear { d, .. } => norm(d) * prof.area(),
        Frame::Axial { .. } => prof.moment(),
        Frame::Helical { k, .. } => k.abs() * prof.area(),
    };
    let tool_volume = occt_gprop::volume_properties_eps(tool, 1e-10, false, false)
        .map_err(|e| SweepError::BadTool(format!("volume: {e}")))?
        .0
        .mass()
        .abs();
    let layered = || {
        // a screw is layered in global helical coordinates, where its paths are whole helices
        let (lfr, lwin) = match (*fr, motion) {
            (Frame::Axial { k, .. }, Motion::Screw { axis, .. }) if k != 0.0 => {
                let h = Frame::helical(axis, k);
                (h, shadow_box(&h, 0.0, &pts, 0.05 * tl.scale))
            }
            _ => (*fr, window),
        };
        crate::layered::layered_solid(tl, &lfr, t0, t1, lwin)
    };
    crate::timing::mark("shadow and profile");
    let r =
        crate::envelope::envelope_solid(tl, motion, fr, t0, t1, (t1 - t0) * measure, tool_volume);
    crate::timing::mark("envelope route");
    match r.map(|s| (s, false)) {
        // The single-interval route refused: if some path meets the tool more than once, the
        // layered route builds the sweep; otherwise the refusal stands.
        Err(SweepError::Envelope(why)) => match layered() {
            Ok(Some(s)) => Ok((s, true)),
            Ok(None) => Err(SweepError::Envelope(why)),
            Err(e) => Err(match e {
                SweepError::Envelope(l) => SweepError::Envelope(format!(
                    "{why}; the layered route, for paths that meet the tool more than once: {l}"
                )),
                other => other,
            }),
        },
        other => other,
    }
}

fn whole_turn(tl: &Tool, fr: &Frame) -> Result<Shape> {
    let sref = angular_frame(tl, fr)?;
    let pts = tl.samples(16);
    let window = shadow_box(fr, sref, &pts, 0.05 * tl.scale);
    let sh = build_shadow(tl, *fr, window)?;
    let prof = fit_profile(&sh)?;
    steady_solid(fr, &prof, sref, sref + 2.0 * PI)
}

/// How the workpiece is ordered along the orbits, for the through test.
enum Order {
    /// Axial frame, the workpiece within these orbit angles.
    Angle(f64, f64),
    /// Screw frame, the workpiece within these heights along the axis.
    Height(f64, f64),
    /// Slide, the workpiece within `[lo, hi]` of the linear functional `l`.
    Linear { l: V3, lo: f64, hi: f64 },
}

/// `workpiece` less everything `tool` passes through as it moves under `motion` from `t0` to `t1`.
///
/// When the motion carries the tool wholly through the workpiece (at `t0` the tool lies before
/// the workpiece along every orbit that meets both, at `t1` after it), everything inside the
/// workpiece is settled by the tool's shadow: the cut is the shadow swept along the orbits, an
/// exact prism, revolution or helicoid over the exactly fitted shadow. A whole turn sweeps the
/// solid of revolution of the shadow. Otherwise the cut is refused.
pub fn sweep_cut(
    workpiece: &Shape,
    tool: &Shape,
    motion: &Motion,
    t0: f64,
    t1: f64,
) -> Result<Shape> {
    crate::timing::start();
    let (swept, layered) = within(workpiece, tool, motion, t0, t1)?;
    crate::timing::mark("swept solid");
    crate::tolerance::honest(&swept)?;
    crate::timing::mark("tolerances");
    crate::valid::check(&swept, "the swept solid")?;
    crate::timing::mark("swept solid checked");
    let mut op = occt_bop::Cut::new(workpiece.clone(), swept.clone());
    op.build();
    crate::timing::mark("cut");
    if !op.is_done() {
        return Err(SweepError::Construction(
            "the Boolean cut of the swept solid failed".into(),
        ));
    }
    let out = op.shape().clone();
    if layered {
        cut_misses_nothing(workpiece, tool, motion, t0, t1, &out)?;
        crate::timing::mark("cut checked");
    }
    if !loops_close(&out) {
        return Err(SweepError::Construction(
            "the Boolean cut of the swept solid left a face whose boundary does not close (a \
             part of the sweep thinner than the Boolean tolerance?)"
                .into(),
        ));
    }
    crate::valid::check(&out, "the workpiece less the sweep")?;
    crate::timing::mark("cut result checked");
    Ok(out)
}

/// A check of a cut by a layered sweep (whose walls pinch to points at cusps and meet the tool's
/// sheets edge-on, which a Boolean can misjudge without failing): points well inside the tool
/// (a little inside its faces), carried along the motion, must be gone from the cut wherever they
/// are inside the workpiece.
fn cut_misses_nothing(
    workpiece: &Shape,
    tool: &Shape,
    motion: &Motion,
    t0: f64,
    t1: f64,
    out: &Shape,
) -> Result<()> {
    use occt_classify::brep_class3d::SolidClassifier;
    use occt_topo::State;
    let tool = &crate::tool::healed(tool)?;
    let tl = Tool::new(tool)?;
    let fr = motion.frame()?;
    let scale = tl.scale;
    let eps = 1e-4 * scale;
    let mut tc = SolidClassifier::new(tool).map_err(cons("classifier"))?;
    let mut wc = SolidClassifier::new(workpiece).map_err(cons("classifier"))?;
    let mut oc = SolidClassifier::new(out).map_err(cons("classifier"))?;
    let state = |c: &mut SolidClassifier, x: V3| -> Result<State> {
        c.perform(&pnt(x), 1e-9 * scale)
            .map_err(cons("classifier"))?;
        Ok(c.state())
    };
    for f in &tl.faces {
        for uv in crate::occlusion::interior_points(&f.face, 3)? {
            let (p, n) = (f.point(uv[0], uv[1]), f.normal(uv[0], uv[1]));
            let q = sub(p, mul(unit(n), eps));
            if state(&mut tc, q)? != State::In {
                continue;
            }
            for t in [t0, 0.5 * (t0 + t1), t1] {
                let x = from_pnt(&pnt(q).transformed(&crate::envelope::motion_trsf(&fr, t)));
                if state(&mut wc, x)? == State::In && state(&mut oc, x)? != State::Out {
                    return Err(SweepError::Construction(
                        "the Boolean cut of the swept solid kept a point the tool passes through"
                            .into(),
                    ));
                }
            }
        }
    }
    Ok(())
}

/// A solid that agrees with the swept solid everywhere inside `workpiece` (it may differ outside
/// it). See [`sweep_cut`] for when it is available.
pub fn sweep_within(
    workpiece: &Shape,
    tool: &Shape,
    motion: &Motion,
    t0: f64,
    t1: f64,
) -> Result<Shape> {
    crate::timing::start();
    let s = within(workpiece, tool, motion, t0, t1)?.0;
    crate::timing::mark("swept solid");
    crate::tolerance::honest(&s)?;
    crate::timing::mark("tolerances");
    crate::valid::check(&s, "the swept solid")?;
    crate::timing::mark("checked");
    Ok(s)
}

/// [`sweep_within`], with whether the layered route built it.
fn within(
    workpiece: &Shape,
    tool: &Shape,
    motion: &Motion,
    t0: f64,
    t1: f64,
) -> Result<(Shape, bool)> {
    check_range(t0, t1)?;
    let tool = &crate::tool::healed(tool)?;
    let fr = motion.frame()?;
    let tl = Tool::new(tool)?;
    if let (Motion::Turn { .. }, true) = (motion, t1 - t0 >= 2.0 * PI - 1e-12) {
        return whole_turn(&tl, &fr).map(|s| (s, false));
    }
    let r = through(workpiece, &tl, &fr, t0, t1);
    crate::timing::mark("through route");
    match r {
        Err(SweepError::NotThrough(why)) => {
            partial(tool, &tl, motion, &fr, t0, t1).map_err(|e| match e {
                SweepError::Envelope(env) => SweepError::Envelope(format!("{why}; and {env}")),
                other => other,
            })
        }
        other => other,
    }
}

/// The through route: the steady sweep of the shadow, when the motion carries the tool wholly
/// through the workpiece.
fn through(workpiece: &Shape, tl: &Tool, fr: &Frame, t0: f64, t1: f64) -> Result<(Shape, bool)> {
    let fr = *fr;
    let wp =
        Tool::new(workpiece).map_err(|e| SweepError::BadTool(format!("the workpiece: {e}")))?;
    let sref = angular_frame(tl, &fr)?;
    let tool_pts = tl.samples(24);
    let wp_pts = wp.samples(24);
    let scale = tl.scale.max(wp.scale);
    let margin = 0.02 * tl.scale;
    let tbox = shadow_box(&fr, sref, &tool_pts, margin);

    // How the workpiece sits along the orbits.
    let mid = sref + 0.5 * (t0 + t1);
    let mut exact_through = false;
    let order = 'order: {
        match fr {
            Frame::Axial { o, a, k, .. } => {
                let mut lo = f64::INFINITY;
                let mut hi = f64::NEG_INFINITY;
                for p in &wp_pts {
                    let (_, s) = fr.project(*p, mid);
                    lo = lo.min(s);
                    hi = hi.max(s);
                }
                if hi - lo < 2.0 * PI - 0.2 {
                    let pad = 0.02 * (hi - lo) + 1e-3;
                    Order::Angle(lo - pad, hi + pad)
                } else if k != 0.0 {
                    let mut zl = f64::INFINITY;
                    let mut zh = f64::NEG_INFINITY;
                    for p in &wp_pts {
                        let z = dot(sub(*p, o), a);
                        zl = zl.min(z);
                        zh = zh.max(z);
                    }
                    let pad = 0.002 * (zh - zl) + 1e-6 * scale;
                    Order::Height(zl - pad, zh + pad)
                } else {
                    return Err(SweepError::NotThrough(
                    "the workpiece surrounds the turn's axis, so a partial turn never carries the tool past it".into(),
                ));
                }
            }
            Frame::Helical { .. } => {
                return Err(SweepError::NotThrough(
                    "the through route works in axial coordinates".into(),
                ))
            }
            Frame::Linear { d, .. } => {
                let mut best: Option<(f64, V3, f64, f64)> = None;
                let dh = unit(d);
                for l in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], dh] {
                    let ld = dot(l, d);
                    if ld.abs() < 1e-9 {
                        continue;
                    }
                    let l = if ld < 0.0 { mul(l, -1.0) } else { l };
                    let mut lo = f64::INFINITY;
                    let mut hi = f64::NEG_INFINITY;
                    for p in &wp_pts {
                        lo = lo.min(dot(l, *p));
                        hi = hi.max(dot(l, *p));
                    }
                    let pad = 0.002 * (hi - lo) + 1e-6 * scale;
                    let (lo, hi) = (lo - pad, hi + pad);
                    // margin by which the tool clears the workpiece before and after
                    let mut clear = f64::INFINITY;
                    for p in &tool_pts {
                        let a = dot(l, add(*p, mul(d, t0)));
                        let b = dot(l, add(*p, mul(d, t1)));
                        clear = clear.min(lo - a).min(b - hi);
                    }
                    let score = clear / dot(l, d);
                    if best.as_ref().is_none_or(|bb| score > bb.0) {
                        best = Some((score, l, lo, hi));
                    }
                }
                let (_, l, lo, hi) =
                    best.ok_or_else(|| SweepError::BadMotion("the slide has no direction".into()))?;
                // the same test on the exact extents of the tool and the workpiece, which needs no
                // allowance for sampling: through if the whole tool clears the workpiece
                for l in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], dh] {
                    let ld = dot(l, d);
                    if ld.abs() < 1e-9 {
                        continue;
                    }
                    let l = if ld < 0.0 { mul(l, -1.0) } else { l };
                    let (wlo, whi) = wp.extent_along(l);
                    let (tlo, thi) = tl.extent_along(l);
                    let eps = 1e-9 * scale;
                    if thi + t0 * dot(l, d) < wlo - eps && tlo + t1 * dot(l, d) > whi + eps {
                        exact_through = true;
                        let pad = 0.002 * (whi - wlo) + 1e-6 * scale;
                        break 'order Order::Linear {
                            l,
                            lo: wlo - pad,
                            hi: whi + pad,
                        };
                    }
                }
                Order::Linear { l, lo, hi }
            }
        }
    };

    // The window: orbits that can meet the workpiece.
    let window = match (&order, fr) {
        (Order::Height(..), _) => {
            let wbox = shadow_box(&fr, sref, &wp_pts, margin);
            [tbox[0].max(wbox[0]), tbox[1].min(wbox[1]), tbox[2], tbox[3]]
        }
        (Order::Angle(lo, hi), Frame::Axial { o, a, k, .. }) => {
            // workpiece points in the branch of the motion
            let mut b = [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ];
            let smid = 0.5 * (lo + hi);
            for p in &wp_pts {
                let (q, s) = fr.project(*p, smid);
                let z = dot(sub(*p, o), a);
                let w = z - k * s;
                b[0] = b[0].min(q[0]);
                b[1] = b[1].max(q[0]);
                b[2] = b[2].min(w);
                b[3] = b[3].max(w);
            }
            let w_shift = 0.0;
            [
                tbox[0].max(b[0] - margin),
                tbox[1].min(b[1] + margin),
                tbox[2].max(b[2] - margin + w_shift),
                tbox[3].min(b[3] + margin + w_shift),
            ]
        }
        _ => {
            let wbox = shadow_box(&fr, sref, &wp_pts, margin);
            [
                tbox[0].max(wbox[0]),
                tbox[1].min(wbox[1]),
                tbox[2].max(wbox[2]),
                tbox[3].min(wbox[3]),
            ]
        }
    };
    if !(window[0] < window[1] && window[2] < window[3]) {
        return Err(SweepError::NotThrough(
            "the tool's shadow misses the workpiece".into(),
        ));
    }

    // Through test: every tool point whose orbit can meet the workpiece is before it at t0 and
    // after it at t1.
    let in_win =
        |q: V2| q[0] >= window[0] && q[0] <= window[1] && q[1] >= window[2] && q[1] <= window[3];
    let clear_tol = 1e-4 * scale;
    for p in tool_pts.iter().filter(|_| !exact_through) {
        let (q, s) = fr.project(*p, sref);
        if !in_win(q) {
            continue;
        }
        let ok = match (&order, fr) {
            (Order::Angle(lo, hi), _) => {
                let tol = clear_tol / q[0].max(1e-300);
                s + t0 < lo - tol && s + t1 > hi + tol
            }
            (Order::Height(zl, zh), Frame::Axial { k, .. }) => {
                let z0 = q[1] + k * (s + t0);
                let z1 = q[1] + k * (s + t1);
                if k > 0.0 {
                    z0 < zl - clear_tol && z1 > zh + clear_tol
                } else {
                    z0 > zh + clear_tol && z1 < zl - clear_tol
                }
            }
            (Order::Linear { l, lo, hi }, Frame::Linear { d, .. }) => {
                dot(*l, add(*p, mul(d, t0))) < lo - clear_tol
                    && dot(*l, add(*p, mul(d, t1))) > hi + clear_tol
            }
            _ => false,
        };
        if !ok {
            return Err(SweepError::NotThrough(
                "the motion does not carry the tool wholly through the workpiece: it starts or stops inside it".into(),
            ));
        }
    }

    // Orbit range to sweep: all of the workpiece's extent along every orbit in the window.
    let (sa, sb) = match (&order, fr) {
        (Order::Angle(lo, hi), _) => (*lo, *hi),
        (Order::Height(zl, zh), Frame::Axial { k, .. }) => {
            let (wl, wh) = (window[2], window[3]);
            let (a1, b1) = ((zl - wh) / k, (zh - wl) / k);
            (a1.min(b1), a1.max(b1))
        }
        (Order::Linear { l, lo, hi }, Frame::Linear { d, .. }) => {
            let ld = dot(*l, d);
            let mut a1 = f64::INFINITY;
            let mut b1 = f64::NEG_INFINITY;
            for q in [
                [window[0], window[2]],
                [window[1], window[2]],
                [window[0], window[3]],
                [window[1], window[3]],
            ] {
                let base = dot(*l, fr.lift(q, 0.0));
                a1 = a1.min((lo - base) / ld);
                b1 = b1.max((hi - base) / ld);
            }
            (a1, b1)
        }
        _ => return Err(SweepError::Construction("inconsistent orbit order".into())),
    };

    let sh = build_shadow(tl, fr, window)?;
    let prof = fit_profile(&sh)?;
    // A screw swept more than a turn lays the shadow over itself when the shadow is taller than
    // the lead (bounded by its pieces' poles, which hold each piece in their hull): successive
    // turns overlap, and the sweep is the comb of one period of the shadow's copies.
    if let (Frame::Axial { k, .. }, Order::Height(zl, zh)) = (fr, &order) {
        if k != 0.0 && sb - sa > 2.0 * PI {
            let (pl, ph) = prof.pole_extent(1);
            let lead = (2.0 * PI * k).abs();
            if ph - pl >= lead - 1e-9 * scale {
                // the band [c, c + lead] reaches the workpiece's bottom at `a`, its top at `b`
                let c = pl;
                let (x0, x1) = ((zl - (c + lead)) / k, (zh - c) / k);
                let (a, b) = (x0.min(x1), x0.max(x1));
                let s = crate::profile::comb_solid(&fr, &prof, lead, c, a, b, scale)?;
                return Ok((s, true));
            }
        }
    }
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "sweep_within: window {window:?} orbit range [{sa}, {sb}] loops {} arcs {:?} profile area {} moment {}",
            sh.loops.len(),
            sh.loops.iter().map(|l| l.len()).collect::<Vec<_>>(),
            prof.area(),
            prof.moment()
        );
    }
    let _ = cons::<&str>;
    Ok((steady_solid(&fr, &prof, sa, sb)?, false))
}

/// Whether every wire of every face closes: each edge's end (as the wire runs) meets some edge's
/// start, to `1e-6 ×` the shape's size, as a STEP `EDGE_LOOP` must.
fn loops_close(shape: &Shape) -> bool {
    use occt_topo::top_exp::{first_vertex, last_vertex, Explorer};
    use occt_topo::{brep::tool as bt, Edge, ShapeEnum};
    let mut b = occt_bnd::BndBox::default();
    if occt_bnd::brep_bnd_lib::add(shape, &mut b, false).is_err() || b.is_void() {
        return true;
    }
    let size = b.square_extent().sqrt();
    let tol = 1e-6 * size;
    let mut fx = Explorer::find(shape, ShapeEnum::Face);
    while fx.more() {
        let mut wx = Explorer::find(fx.current(), ShapeEnum::Wire);
        while wx.more() {
            let mut ends: Vec<(V3, V3)> = Vec::new();
            let mut ex = Explorer::find(wx.current(), ShapeEnum::Edge);
            while ex.more() {
                let e = Edge::from_shape_unchecked(ex.current().clone());
                // Internal and external edges bound nothing (a fuse leaves pieces of a tangent
                // profile inside a face, dangling, as OCCT does): only the loops are checked.
                let bounding = !matches!(
                    ex.current().orientation(),
                    occt_topo::Orientation::Internal | occt_topo::Orientation::External
                );
                if bounding && !bt::degenerated(&e) {
                    let (va, vz) = (first_vertex(&e, true), last_vertex(&e, true));
                    if va.as_shape().is_null() || vz.as_shape().is_null() {
                        return false;
                    }
                    ends.push((from_pnt(&bt::pnt(&va)), from_pnt(&bt::pnt(&vz))));
                }
                ex.next();
            }
            for (_, z) in &ends {
                if !ends.iter().any(|(a, _)| norm(sub(*a, *z)) <= tol) {
                    return false;
                }
            }
            wx.next();
        }
        fx.next();
    }
    true
}

/// The solid `tool` fills under any rigid motion from `t0` to `t1` (see `occt_motion`).
///
/// A motion that is steady over the range ([`RigidMotion::steady_on`]: a slide, a turn or a
/// screw, at some rate and offset, or a path's straight stretch or arc run once) takes the steady
/// routes of [`sweep_solid`]. Any other is swept by the general route: the envelope of the
/// characteristic curves of every instant, fitted within `1e-7` of the tool's size and certified
/// by its volume against `vol(tool) + ∫ F dt` (the flux of the leading side). It is refused when
/// some point is passed through twice or the envelope folds, when the characteristic curves
/// change their arrangement during the motion, or when a face slides within itself at some
/// instant other than an end (faces kept in their own planes throughout sweep planar regions).
///
/// A motion with breaks ([`RigidMotion::breaks`]: a path of a line and an arc) is swept piece by
/// piece, each smooth piece by its own route, and the pieces are united. So is one that stops
/// turning for an instant ([`RigidMotion::stops`]: an inflection under a following frame), but
/// only when the tool has a face that the bare slide there keeps within itself (a flat side
/// along the path); any other tool is swept through the stop in one piece. The union is certified
/// against the same flux: `vol(tool) + Σ (vol(piece) − vol(tool))`, which it reaches only when no
/// point is passed through in two pieces. Should that fail, the whole range is tried on the
/// general route.
pub fn sweep_solid_general(
    tool: &Shape,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
) -> Result<Shape> {
    check_range(t0, t1)?;
    let (breaks, prepared) = cuts(tool, motion, t0, t1)?;
    if breaks.is_empty() {
        if let Some((healed, tl)) = prepared {
            // the tool, healed and analysed, is the one the general route sweeps
            return general_sweep(&healed, &tl, motion, t0, t1);
        }
        return smooth_sweep(tool, motion, t0, t1);
    }
    match pieces_sweep(tool, motion, t0, t1, &breaks) {
        Ok(s) => Ok(s),
        Err(e) => smooth_sweep(tool, motion, t0, t1).map_err(|_| e),
    }
}

/// The instants at which [`sweep_solid_general`] cuts the motion of `tool` over `[t0, t1]` into
/// pieces, in order: the motion's breaks ([`RigidMotion::breaks`]), and those of its stops
/// ([`RigidMotion::stops`]) at which a face of the tool that does not keep to its own plane
/// throughout slides within itself.
pub fn general_cuts(tool: &Shape, motion: &dyn RigidMotion, t0: f64, t1: f64) -> Result<Vec<f64>> {
    check_range(t0, t1)?;
    Ok(cuts(tool, motion, t0, t1)?.0)
}

/// A tool healed, and its analysis.
type Prepared = (Shape, Tool);

/// [`general_cuts`], with the healed tool and its analysis when they were needed.
fn cuts(
    tool: &Shape,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
) -> Result<(Vec<f64>, Option<Prepared>)> {
    let mut breaks = motion.breaks(t0, t1);
    let stops = motion.stops(t0, t1);
    if stops.is_empty() {
        return Ok((breaks, None));
    }
    let healed = crate::tool::healed(tool)?;
    let tl = Tool::new(&healed)?;
    breaks.extend(crate::general::stops_to_cut(&tl, motion, t0, t1, &stops)?);
    breaks.sort_by(f64::total_cmp);
    breaks.dedup_by(|x, y| (*x - *y).abs() <= 1e-12 * (1.0 + x.abs()));
    Ok((breaks, Some((healed, tl))))
}

/// One smooth range: steady when it is, otherwise the general route.
fn smooth_sweep(tool: &Shape, motion: &dyn RigidMotion, t0: f64, t1: f64) -> Result<Shape> {
    if let Some(sp) = motion.steady_on(t0, t1) {
        if sp.base == occt_motion::Pose::identity() {
            return sweep_solid(tool, &Motion::from(sp.motion), sp.a, sp.b);
        }
        let placed = tool.moved(&occt_topo::Location::new(&sp.base.trsf()));
        return sweep_solid(&placed, &Motion::from(sp.motion), sp.a, sp.b);
    }
    let tool = &crate::tool::healed(tool)?;
    let tl = Tool::new(tool)?;
    general_sweep(tool, &tl, motion, t0, t1)
}

/// The general route for a smooth range of `tool`, healed, analysed as `tl`.
fn general_sweep(
    tool: &Shape,
    tl: &Tool,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
) -> Result<Shape> {
    crate::timing::start();
    let tool_volume = occt_gprop::volume_properties_eps(tool, 1e-10, false, false)
        .map_err(|e| SweepError::BadTool(format!("volume: {e}")))?
        .0
        .mass()
        .abs();
    let s = match crate::general::general_solid(tl, motion, t0, t1, tool_volume) {
        Ok(s) => s,
        Err(SweepError::Envelope(why)) => {
            let mut built = None;
            if let Some(ap) = motion.axis_plane(t0, t1) {
                match cell_sweep(tool, tl, motion, t0, t1, tool_volume, ap) {
                    Ok(Some(s)) => built = Some(s),
                    Ok(None) => {}
                    Err(e) => {
                        return Err(match e {
                            SweepError::Envelope(c) => SweepError::Envelope(format!(
                                "{why}; splitting the tool on the motion's axis plane: {c}"
                            )),
                            other => other,
                        })
                    }
                }
            }
            if let Some(s) = built {
                s
            } else {
                match crate::fold::sweep_split_and_unite(tool, tl, motion, t0, t1, tool_volume) {
                    Ok(Some(s)) => s,
                    Ok(None) => return Err(SweepError::Envelope(why)),
                    Err(e) => {
                        return Err(match e {
                            SweepError::Envelope(c) => SweepError::Envelope(format!(
                                "{why}; trimming folds / splitting self-crossings: {c}"
                            )),
                            other => other,
                        })
                    }
                }
            }
        }
        Err(e) => return Err(e),
    };
    crate::tolerance::honest(&s)?;
    crate::timing::mark("tolerances");
    crate::valid::check(&s, "the swept solid")?;
    crate::timing::mark("checked");
    Ok(s)
}

/// Split `tool` on the motion's body-fixed axis plane into two cells, sweep them together sharing
/// the sheets of the cut curves, unite the swept cells by selection, and certify the union against
/// independent slice quadrature. Returns `Ok(None)` when the plane does not divide the tool.
fn cell_sweep(
    tool: &Shape,
    tl: &Tool,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    tool_volume: f64,
    ap: occt_motion::AxisPlane,
) -> Result<Option<Shape>> {
    use occt_brepbuilder::MakeFace;
    use occt_geom::{HSurface, Plane, Surface};
    use occt_gp::{Ax3, Dir};
    use occt_topo::top_exp::Explorer;
    use occt_topo::ShapeEnum;
    use std::sync::Arc;

    let q = from_pnt(&ap.point);
    let n = unit(from_dir(&ap.normal));
    let (lo, hi) = tl.extent_along(n);
    let d0 = dot(q, n);
    if lo >= d0 - 1e-6 * tl.scale || hi <= d0 + 1e-6 * tl.scale {
        return Ok(None);
    }

    // Center a cutting plane face on the projection of the tool's centroid onto the axis plane.
    let pts = tl.samples(6);
    let mut mid = [0.0; 3];
    for p in &pts {
        mid = add(mid, *p);
    }
    mid = mul(mid, 1.0 / pts.len().max(1) as f64);
    let center = sub(mid, mul(n, dot(sub(mid, q), n)));
    let e = 3.0 * tl.scale;
    let dir_n = Dir::new(n[0], n[1], n[2]).map_err(cons("axis plane normal"))?;
    let plane: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::from_pnt_dir(
        pnt(center),
        dir_n,
    ))));
    let cut = MakeFace::surface_bounds(&plane, -e, e, -e, e, 1e-7 * tl.scale)
        .map_err(cons("axis plane face"))?
        .face_result()
        .map_err(cons("axis plane face"))?
        .clone()
        .into_shape();

    // Split `tool` once with the plane face so the two cells share their cut edges topologically.
    let mut sp = occt_bop::SplitterApi::new();
    sp.set_arguments(vec![tool.clone()]);
    sp.set_tools(vec![cut]);
    sp.build();
    if !sp.is_done() || sp.has_errors() {
        return Err(SweepError::Construction(
            "could not split the tool on the motion's axis plane".into(),
        ));
    }
    let mut cells = Vec::new();
    let mut ex = Explorer::find(sp.shape(), ShapeEnum::Solid);
    while ex.more() {
        cells.push(ex.current().clone());
        ex.next();
    }
    if cells.len() != 2 {
        return Ok(None);
    }
    let v0 = occt_gprop::volume_properties_eps(&cells[0], 1e-10, false, false)
        .map_err(cons("cell volume"))?
        .0
        .mass()
        .abs();
    let v1 = occt_gprop::volume_properties_eps(&cells[1], 1e-10, false, false)
        .map_err(cons("cell volume"))?
        .0
        .mass()
        .abs();
    if ((v0 + v1) - tool_volume).abs() > 1e-6 * tool_volume {
        return Err(SweepError::Accuracy(
            "the two halves of the tool split on the axis plane do not sum to the tool's volume"
                .into(),
        ));
    }
    let tl0 = Tool::new(&cells[0])?;
    let tl1 = Tool::new(&cells[1])?;
    let swept = crate::general::general_cells(&[&tl0, &tl1], motion, t0, t1, &[v0, v1])?;

    // Slice direction: the fixed axis of the planar rotation (motion's angular velocity direction).
    let mut best_w = [0.0; 3];
    let mut best_n = 0.0;
    for k in 0..16 {
        let t = t0 + (t1 - t0) * (k as f64 + 0.5) / 16.0;
        let w = motion.twist(t).w;
        let nw = norm(w);
        if nw > best_n {
            best_n = nw;
            best_w = w;
        }
    }
    let slice_dir = if best_n > 1e-12 {
        unit(best_w)
    } else {
        unit(perpendicular(motion.pose(t0).rotate(n)))
    };

    let united = crate::union::union_cells(&swept[0], &swept[1], slice_dir)?;
    Ok(Some(united))
}

/// The pieces between `breaks`, each swept on its own, united and certified (see
/// [`sweep_solid_general`]).
fn pieces_sweep(
    tool: &Shape,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
    breaks: &[f64],
) -> Result<Shape> {
    let tool_volume = occt_gprop::volume_properties_eps(tool, 1e-10, false, false)
        .map_err(|e| SweepError::BadTool(format!("volume: {e}")))?
        .0
        .mass()
        .abs();
    let mut knots = vec![t0];
    knots.extend_from_slice(breaks);
    knots.push(t1);
    let mut pieces: Vec<Shape> = Vec::new();
    let mut frames: Vec<crate::motion::Frame> = Vec::new();
    let mut expect = tool_volume;
    for w in knots.windows(2) {
        let piece = motion.piece(w[0], w[1]).ok_or_else(|| {
            SweepError::BadMotion("the motion has breaks but gives no pieces between them".into())
        })?;
        let s = smooth_sweep(tool, piece.as_ref(), w[0], w[1])?;
        // a steady piece's faces of paths integrate along their boundaries
        let fr = piece
            .steady_on(w[0], w[1])
            .and_then(|sp| Motion::from(sp.motion).frame().ok());
        let v = match fr {
            Some(fr) => crate::volume::volume(&s, &fr, 1e-9)?,
            None => occt_gprop::volume_properties_eps(&s, 1e-9, false, false)
                .map_err(cons("volume"))?
                .0
                .mass(),
        }
        .abs();
        expect += v - tool_volume;
        frames.extend(fr);
        pieces.push(s);
    }
    let certified = |out: &Shape, how: &str| -> Result<()> {
        let v = crate::volume::volume_of(out, &frames, 1e-9)?;
        if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
            eprintln!(
                "pieces: {} {how}, volume {v} expected {expect} ({:.2e})",
                pieces.len(),
                (v - expect).abs() / expect
            );
        }
        if v.is_nan() || (v - expect).abs() > 1e-6 * expect {
            return Err(SweepError::Envelope(format!(
                "the motion's pieces do not unite into what it sweeps (the union has {v:.9}, the motion sweeps {expect:.9}): some point is passed through in two pieces"
            )));
        }
        crate::tolerance::honest(out)?;
        crate::valid::check(out, "the swept solid")
    };
    // where the pieces' envelopes run on through the joints, the caps there are dropped and the
    // rest sewn: no Boolean (whose faces would touch along the joints' characteristic curves)
    let joints: Vec<occt_motion::Pose> = breaks.iter().map(|&b| motion.pose(b)).collect();
    if let Ok(out) = joined(tool, &pieces, &joints) {
        if certified(&out, "joined").is_ok() {
            return Ok(out);
        }
    }
    let mut united: Option<Shape> = None;
    for s in pieces.iter().cloned() {
        united = Some(match united {
            None => s,
            Some(u) => {
                let mut op = occt_bop::Fuse::new(u, s);
                op.build();
                if !op.is_done() {
                    return Err(SweepError::Construction(
                        "the union of the motion's pieces failed".into(),
                    ));
                }
                op.shape().clone()
            }
        });
    }
    let out = united.ok_or_else(|| SweepError::Construction("no pieces".into()))?;
    certified(&out, "united")?;
    Ok(out)
}

/// The pieces sewn into one solid without their caps at the joints: piece `k` ends with the
/// tool's leading side at `joints[k]` and piece `k + 1` starts with its trailing side there, two
/// halves of the tool's surface split along the characteristic curves of the two instants. Where
/// those curves are the same (a round mill along a path whose pieces meet tangent), the halves
/// are dropped and the sheets meet along them. Elsewhere the faces left do not close, and the
/// caller unites the pieces instead.
fn joined(tool: &Shape, pieces: &[Shape], joints: &[occt_motion::Pose]) -> Result<Shape> {
    use occt_classify::brep_class3d::SolidClassifier;
    use occt_topo::top_exp::Explorer;
    use occt_topo::{Face, ShapeEnum, State};
    let tl = Tool::new(tool)?;
    let scale = tl.scale;
    let posed: Vec<Shape> = joints
        .iter()
        .map(|p| tool.moved(&occt_topo::Location::new(&p.trsf())))
        .collect();
    let mut cls: Vec<SolidClassifier> = posed
        .iter()
        .map(|t| SolidClassifier::new(t).map_err(cons("classifier")))
        .collect::<Result<_>>()?;
    // the planes of the tool's flat faces at the joints: what the pieces sweep in such a plane
    // (a mill's flat bottom carried along, a box's side) overlaps across the joint, and is made
    // again from the edges the rest leaves free there
    let mut planes: Vec<(V3, V3)> = Vec::new();
    for p in joints {
        for f in &tl.faces {
            let uv = crate::occlusion::interior_points(&f.face, 1)?[0];
            let flat = matches!(
                occt_brepadaptor::BRepAdaptorSurface::new(&f.face, true)
                    .map(|a| a.get_type())
                    .ok(),
                Some(occt_geom::SurfaceType::Plane)
            );
            if !flat {
                continue;
            }
            let (q, n) = (
                p.apply(f.point(uv[0], uv[1])),
                p.rotate(unit(f.normal(uv[0], uv[1]))),
            );
            if !planes.iter().any(|(q0, n0)| {
                norm(cross(*n0, n)) <= 1e-10 && dot(sub(q, *q0), *n0).abs() <= 1e-9 * scale
            }) {
                planes.push((q, n));
            }
        }
    }
    let in_plane = |f: &Face| -> Result<Option<usize>> {
        let sa =
            occt_brepadaptor::BRepAdaptorSurface::new(f, true).map_err(cons("face surface"))?;
        if sa.get_type() != occt_geom::SurfaceType::Plane {
            return Ok(None);
        }
        let ad = sa.transformed();
        let pts: Vec<V3> = crate::occlusion::interior_points(f, 3)?
            .iter()
            .map(|uv| ad.d1(uv[0], uv[1]).map(|d| from_pnt(&d.p)))
            .collect::<std::result::Result<_, _>>()
            .map_err(cons("face point"))?;
        Ok(planes.iter().position(|(q, n)| {
            pts.iter()
                .all(|x| dot(sub(*x, *q), *n).abs() <= 1e-9 * scale)
        }))
    };
    let mut faces: Vec<Shape> = Vec::new();
    let mut used_planes = vec![false; planes.len()];
    let mut max_tol: f64 = 1e-7 * scale;
    for (k, piece) in pieces.iter().enumerate() {
        let mut ex = Explorer::find(piece, ShapeEnum::Face);
        while ex.more() {
            let f = Face::from_shape_unchecked(ex.current().clone());
            ex.next();
            if let Some(i) = in_plane(&f)? {
                used_planes[i] = true;
                continue;
            }
            // a cap at a joint of this piece lies wholly on the tool placed there
            let mut on_joint = false;
            for j in [k.wrapping_sub(1), k] {
                if j >= joints.len() {
                    continue;
                }
                let sa = occt_brepadaptor::BRepAdaptorSurface::new(&f, true)
                    .map_err(cons("face surface"))?;
                let ad = sa.transformed();
                let mut all_on = true;
                for uv in crate::occlusion::interior_points(&f, 3)? {
                    let p = ad.d1(uv[0], uv[1]).map_err(cons("face point"))?.p;
                    cls[j]
                        .perform(&p, 1e-9 * scale)
                        .map_err(cons("classifier"))?;
                    if cls[j].state() != State::On {
                        all_on = false;
                        break;
                    }
                }
                if all_on {
                    on_joint = true;
                    break;
                }
            }
            if !on_joint {
                let mut ee = Explorer::find(f.as_shape(), ShapeEnum::Edge);
                while ee.more() {
                    let e = occt_topo::Edge::from_shape_unchecked(ee.current().clone());
                    max_tol = max_tol.max(occt_topo::brep::tool::tolerance_edge(&e));
                    ee.next();
                }
                faces.push(f.as_shape().clone());
            }
        }
    }
    let planes: Vec<(V3, V3)> = planes
        .into_iter()
        .zip(used_planes)
        .filter(|x| x.1)
        .map(|x| x.0)
        .collect();
    let regions = crate::general::regions_in_planes(
        &faces,
        &planes,
        (10.0 * max_tol).max(1e-6 * scale),
        scale,
    )?;
    faces.extend(regions);
    crate::envelope::sew_solid(&faces, max_tol, scale)
}

/// `workpiece` with everything `tool` passes through under any rigid motion removed: the steady
/// routes of [`sweep_cut`] for a steady motion, otherwise the Boolean cut of
/// [`sweep_solid_general`]'s solid.
pub fn sweep_cut_general(
    workpiece: &Shape,
    tool: &Shape,
    motion: &dyn RigidMotion,
    t0: f64,
    t1: f64,
) -> Result<Shape> {
    check_range(t0, t1)?;
    if let Some(f) = motion.steady() {
        let (a, b) = f.range(t0, t1);
        return sweep_cut(workpiece, tool, &Motion::from(f.motion), a, b);
    }
    let swept = match crate::ball_path::try_sweep_within(workpiece, tool, motion, t0, t1) {
        Some(res) => res?,
        None => sweep_solid_general(tool, motion, t0, t1)?,
    };
    let mut op = occt_bop::Cut::new(workpiece.clone(), swept);
    op.build();
    if !op.is_done() {
        return Err(SweepError::Construction(
            "the Boolean cut of the swept solid failed".into(),
        ));
    }
    let out = op.shape().clone();
    if !loops_close(&out) {
        return Err(SweepError::Construction(
            "the Boolean cut of the swept solid left a face whose boundary does not close".into(),
        ));
    }
    crate::valid::check(&out, "the workpiece less the sweep")?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_brepbuilder::{MakeEdge, MakeFace, MakePolygon};
    use occt_geom::{HSurface, Plane, Surface};
    use occt_gp::{Ax3, Pnt};
    use occt_topo::topods::Builder;
    use std::sync::Arc;

    /// A face with an internal edge dangling inside it (as a fuse of a slide and an arc sweep
    /// leaves, from the tangent profile at the join) has closed loops; only the internal edge
    /// has no vertices taken as its ends.
    #[test]
    fn an_internal_dangling_edge_leaves_the_loops_closed() {
        let pts = [
            Pnt::new(0.0, 0.0, 0.0),
            Pnt::new(4.0, 0.0, 0.0),
            Pnt::new(4.0, 3.0, 0.0),
            Pnt::new(0.0, 3.0, 0.0),
        ];
        let outer = MakePolygon::from_points(&pts, true)
            .unwrap()
            .wire()
            .unwrap()
            .clone();
        let plane: HSurface = Arc::new(Surface::Plane(Plane::new(Ax3::default())));
        let mut mf = MakeFace::surface_wire(&plane, &outer, true).unwrap();
        let inner = MakeEdge::from_points(&Pnt::new(1.0, 1.0, 0.0), &Pnt::new(2.0, 1.5, 0.0))
            .unwrap()
            .edge()
            .unwrap()
            .clone();
        let b = Builder;
        let w = b.make_wire();
        b.add(
            w.as_shape(),
            &inner.as_shape().oriented(occt_topo::Orientation::Internal),
        )
        .unwrap();
        mf.add(&w).unwrap();
        let face = mf.face_result().unwrap().clone().into_shape();
        assert!(loops_close(&face));
        // an open loop is still found
        let open = MakePolygon::from_points(&pts[..3], false)
            .unwrap()
            .wire()
            .unwrap()
            .clone();
        let face = MakeFace::surface_wire(&plane, &open, true)
            .unwrap()
            .face_result()
            .unwrap()
            .clone()
            .into_shape();
        assert!(!loops_close(&face));
    }
}
