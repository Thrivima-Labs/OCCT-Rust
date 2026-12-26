//! The data-driven entry point: a tool given as a solid, a motion given as numbers.
//!
//! [`sweep_solid`] recognises the tool's kind from its faces and picks the construction:
//!
//! * a prism (two parallel plane polygons joined by plane sides) under a planar motion (every
//!   turn about a line parallel to the prism's direction, slides square to it): [`crate::planar`];
//! * a ring torus under any rigid motion: [`crate::canal`] and the 3D trimming pipeline;
//! * any other convex solid bounded by planes, or a convex prism under a motion that is not
//!   planar for it: [`crate::poly`] (face, edge and vertex sheets) and the same pipeline.
//!
//! Under a steady motion (a slide, a turn or a screw, however composed) any other closed B-rep
//! tool, and anything these routes refuse, goes to `occt_solidsweep`'s steady route.
//!
//! Anything else is refused with [`EnvelopeError::Unsupported`], whose message says what was
//! found, so a user interface can show it as it is.

use crate::canal::{CanalTool, CircleSpine};
use crate::motion::{cross, dot, norm, sub, unit, CompoundMotion, V3};
use crate::planar::{Frame, Op, Region, P2};
use crate::poly::Polyhedron;
use crate::{sweep_canal, sweep_polyhedron, sweep_prism, sweep_prism_with, EnvelopeError, PrismTool, PrismWork};
use occt_geom::{GeomCurve, Surface};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::{Edge, Face, Shape, ShapeEnum};

/// A tool [`recognize`] found in a solid.
#[derive(Clone, Debug)]
pub enum Tool {
    /// A plane polygon carried along its normal.
    Prism(PrismTool),
    /// A ring torus: the points within `r` of a circle.
    Torus(CanalTool),
    /// A convex solid bounded by planes.
    Polyhedron(Polyhedron),
}

fn v3(p: occt_gp::Pnt) -> V3 {
    [p.x(), p.y(), p.z()]
}

fn d3(d: &occt_gp::Dir) -> V3 {
    [d.x(), d.y(), d.z()]
}

fn faces(s: &Shape) -> Vec<Face> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        out.push(Face::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    out
}

fn edges(s: &Shape) -> Vec<Edge> {
    let mut out = Vec::new();
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        out.push(Edge::from_shape_unchecked(ex.current().clone()));
        ex.next();
    }
    out
}

/// A plane face's unit normal (by its surface, with the face's location) and a point on it.
fn plane_of(f: &Face) -> Option<(V3, V3)> {
    let (s, loc) = bt::surface(f);
    let s = s?;
    let Surface::Plane(p) = &*s else { return None };
    let t = loc.transformation();
    let a = p.position();
    Some((d3(&a.direction().transformed(t)), v3(a.location().transformed(t))))
}

/// What kind of tool a solid is, with its numbers.
pub fn recognize(tool: &Shape) -> Result<Tool, EnvelopeError> {
    let fs = faces(tool);
    if fs.is_empty() {
        return Err(EnvelopeError::Unsupported("the tool has no faces".into()));
    }
    // a torus: one toroidal face (its seams are its only edges)
    if fs.len() == 1 {
        let (s, loc) = bt::surface(&fs[0]);
        if let Some(s) = s {
            if let Surface::Torus(t) = &*s {
                let tr = loc.transformation();
                let a = t.position();
                let (big, small) = (t.major_radius(), t.minor_radius());
                if small <= 0.0 || small >= big {
                    return Err(EnvelopeError::Unsupported(format!(
                        "a torus whose tube radius {small} is not under its centre radius {big} (not a ring torus)"
                    )));
                }
                let spine = CircleSpine {
                    centre: v3(a.location().transformed(tr)),
                    axis: d3(&a.direction().transformed(tr)),
                    radius: big,
                };
                return Ok(Tool::Torus(CanalTool { spine, r: small }));
            }
        }
        return Err(EnvelopeError::Unsupported("a tool of one face that is not a torus".into()));
    }
    let mut prisms = prisms(&fs)?;
    if prisms.is_empty() {
        return polyhedron(&fs).map(Tool::Polyhedron);
    }
    Ok(Tool::Prism(prisms.swap_remove(0)))
}

/// A solid bounded by planes read as a convex polyhedron: each face's corners in order round
/// its one loop (straight edges only).
fn polyhedron(fs: &[Face]) -> Result<Polyhedron, EnvelopeError> {
    let mut loops = Vec::new();
    for f in fs {
        let es = edges(f.as_shape());
        let mut segs: Vec<(V3, V3)> = Vec::new();
        for e in &es {
            let (a, b) = top_exp::vertices(e, true);
            let (pa, pb) = (v3(bt::pnt(&a)), v3(bt::pnt(&b)));
            let (c, loc, f0, f1) = bt::curve(e);
            if let Some(c) = c {
                let m = c.value(0.5 * (f0 + f1)).map_err(|e| EnvelopeError::Kernel(format!("an edge of the tool: {e:?}")))?;
                let m = v3(m.transformed(loc.transformation()));
                let mid = [(pa[0] + pb[0]) / 2.0, (pa[1] + pb[1]) / 2.0, (pa[2] + pb[2]) / 2.0];
                if norm(sub(m, mid)) > 1e-7 * (1.0 + norm(sub(pa, pb))) {
                    return Err(EnvelopeError::Unsupported("a solid bounded by planes with a curved edge".into()));
                }
            }
            segs.push((pa, pb));
        }
        if segs.is_empty() {
            return Err(EnvelopeError::Unsupported("a face of the tool without edges".into()));
        }
        let close = |a: V3, b: V3| norm(sub(a, b)) <= 1e-7 * (1.0 + norm(a));
        let mut lp = vec![segs[0].0, segs[0].1];
        let mut used = vec![false; segs.len()];
        used[0] = true;
        while lp.len() <= segs.len() {
            let last = *lp.last().unwrap();
            let Some(k) = (0..segs.len()).find(|&k| !used[k] && (close(segs[k].0, last) || close(segs[k].1, last))) else { break };
            used[k] = true;
            lp.push(if close(segs[k].0, last) { segs[k].1 } else { segs[k].0 });
        }
        if used.iter().any(|u| !u) || !close(*lp.last().unwrap(), lp[0]) {
            return Err(EnvelopeError::Unsupported("a face of the tool with holes or more than one loop (not a convex polyhedron)".into()));
        }
        lp.pop();
        loops.push(lp);
    }
    let p = Polyhedron::from_loops(&loops).map_err(EnvelopeError::Unsupported)?;
    p.check().map_err(|e| EnvelopeError::Unsupported(format!("a solid bounded by planes that is not a prism, and {e}")))?;
    Ok(p)
}

/// Every way of reading a solid bounded by planes as a prism (a box reads three ways).
fn prisms(fs: &[Face]) -> Result<Vec<PrismTool>, EnvelopeError> {
    let mut out: Vec<PrismTool> = Vec::new();
    let planes: Vec<(V3, V3)> = fs
        .iter()
        .map(plane_of)
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| EnvelopeError::Unsupported("the tool is neither a torus nor bounded by planes only".into()))?;
    for (i, &(n, _)) in planes.iter().enumerate() {
        if out.iter().any(|p| norm(cross(p.frame.normal, n)) < 1e-9) {
            continue;
        }
        let caps: Vec<usize> = (0..planes.len()).filter(|&j| norm(cross(planes[j].0, n)) < 1e-9).collect();
        if caps.len() != 2 || !caps.contains(&i) {
            continue;
        }
        if !(0..planes.len()).filter(|j| !caps.contains(j)).all(|j| dot(planes[j].0, n).abs() < 1e-9) {
            continue;
        }
        // the profile: the first cap's vertices in order round its single loop
        let cap = &fs[caps[0]];
        let segs: Vec<(V3, V3)> = edges(cap.as_shape())
            .iter()
            .map(|e| {
                let (a, b) = top_exp::vertices(e, true);
                (v3(bt::pnt(&a)), v3(bt::pnt(&b)))
            })
            .collect();
        let origin = planes[caps[0]].1;
        let ex = unit(sub(segs[0].1, segs[0].0));
        let frame = Frame::new(origin, n, ex);
        let mut loop_pts: Vec<V3> = vec![segs[0].0, segs[0].1];
        let mut used = vec![false; segs.len()];
        used[0] = true;
        let close = |a: V3, b: V3| norm(sub(a, b)) <= 1e-7 * (1.0 + norm(a));
        while loop_pts.len() <= segs.len() {
            let last = *loop_pts.last().unwrap();
            let Some(k) = (0..segs.len()).find(|&k| !used[k] && (close(segs[k].0, last) || close(segs[k].1, last))) else { break };
            used[k] = true;
            let next = if close(segs[k].0, last) { segs[k].1 } else { segs[k].0 };
            loop_pts.push(next);
        }
        if used.iter().any(|u| !u) || !close(*loop_pts.last().unwrap(), loop_pts[0]) {
            continue;
        }
        loop_pts.pop();
        // every edge of the cap must be straight: its midpoint on the chord
        for e in edges(cap.as_shape()) {
            let (c, loc, f, l) = bt::curve(&e);
            if let Some(c) = c {
                let (a, b) = top_exp::vertices(&e, true);
                let m = c
                    .value(0.5 * (f + l))
                    .map_err(|e| EnvelopeError::Kernel(format!("an edge of the tool: {e:?}")))?;
                let m = v3(m.transformed(loc.transformation()));
                let (pa, pb) = (v3(bt::pnt(&a)), v3(bt::pnt(&b)));
                let mid = [(pa[0] + pb[0]) / 2.0, (pa[1] + pb[1]) / 2.0, (pa[2] + pb[2]) / 2.0];
                if norm(sub(m, mid)) > 1e-7 * (1.0 + norm(sub(pa, pb))) {
                    return Err(EnvelopeError::Unsupported("a solid bounded by planes with a curved edge".into()));
                }
            }
        }
        let profile: Vec<P2> = loop_pts.iter().map(|&x| frame.to2(x)).collect();
        let z1 = dot(sub(planes[caps[1]].1, origin), n);
        if !out.iter().any(|p| norm(cross(p.frame.normal, n)) < 1e-9) {
            out.push(PrismTool { frame, profile, z0: 0.0, z1 });
        }
    }
    Ok(out)
}

/// The tool read so that the motion suits it: a prism along a direction the motion keeps.
fn tool_for(tool: &Shape, motion: &CompoundMotion) -> Result<Tool, EnvelopeError> {
    match recognize(tool)? {
        Tool::Prism(first) => {
            let all = prisms(&faces(tool))?;
            if let Some(p) = all.into_iter().find(|p| motion.is_planar(p.frame.normal)) {
                return Ok(Tool::Prism(p));
            }
            // no reading as a prism the motion keeps in its plane: a convex one is a polyhedron
            match Polyhedron::prism(&first.frame, &first.profile, first.z0, first.z1) {
                Ok(p) if p.check().is_ok() => Ok(Tool::Polyhedron(p)),
                _ => Ok(Tool::Prism(first)),
            }
        }
        t => Ok(t),
    }
}

/// The solid `tool` fills as `motion` carries it over `t ∈ [t0, t1]`.
///
/// The motion is any composition of turns about fixed lines and slides
/// ([`CompoundMotion`]); what is handled depends on the tool (see the module's notes).
pub fn sweep_solid(tool: &Shape, motion: &CompoundMotion, t0: f64, t1: f64) -> Result<Shape, EnvelopeError> {
    let simple = &motion.simplified();
    if simple.steps.is_empty() {
        // the steps cancel: the tool stays where it is
        return Ok(tool.clone());
    }
    // A tool this crate reads (a prism, a ring torus, a convex polyhedron) is swept here first:
    // these routes are exact or fitted to 1e-10 of the size, measured. A steady motion (a slide,
    // a turn or a screw, however composed) goes to the steady route (`occt_solidsweep`) for any
    // other closed B-rep tool, and for what these routes refuse; it fits to 1e-9 (profiles) and
    // 1e-7 (envelope edges) of the size and certifies the volume to 1e-6. Measured on a box turned
    // about an outside axis and a torus slid along its axis: 1.2e-9 and 7.7e-8 from the closed
    // forms there, 1e-13 here.
    let own = tool_for(tool, simple).and_then(|k| match k {
        Tool::Prism(p) => sweep_prism(&p, simple, t0, t1),
        Tool::Torus(c) => sweep_canal(&c, simple, t0, t1),
        Tool::Polyhedron(p) => sweep_polyhedron(&p, simple, t0, t1),
    });
    let e = match own {
        Ok(s) => return Ok(s),
        Err(e) => e,
    };
    match steady_route(tool, motion, t0, t1) {
        Some(Ok(s)) => Ok(s),
        Some(Err(se)) => Err(e.with_note(&format!("the steady route refused too: {se}"))),
        None => Err(e),
    }
}

/// The steady route (`occt_solidsweep`) for a motion that is a slide, a turn or a screw: `None`
/// for any other motion.
fn steady_route(tool: &Shape, motion: &CompoundMotion, t0: f64, t1: f64) -> Option<Result<Shape, occt_solidsweep::SweepError>> {
    let form = occt_motion::RigidMotion::steady(motion)?;
    let (a, b) = form.range(t0, t1);
    Some(occt_solidsweep::sweep_solid(tool, &occt_solidsweep::Motion::from(form.motion), a, b))
}

/// `work` combined by `op` with what `tool` fills under `motion` over `t ∈ [t0, t1]` (a
/// workpiece cut, or kept where it meets the sweep, or joined to it).
///
/// A prism tool under a planar motion against a prism workpiece along the same direction
/// (spanned by the tool) is combined section by section, exactly; anything else is swept by
/// [`sweep_solid`] and combined by the Boolean operations.
pub fn sweep_solid_with(
    tool: &Shape,
    motion: &CompoundMotion,
    t0: f64,
    t1: f64,
    work: &Shape,
    op: Op,
) -> Result<Shape, EnvelopeError> {
    let motion = &motion.simplified();
    if let Tool::Prism(p) = tool_for(tool, motion)? {
        let w = prisms(&faces(work)).unwrap_or_default().into_iter().find(|w| norm(cross(p.frame.normal, w.frame.normal)) < 1e-9);
        if let Some(w) = w.filter(|_| motion.is_planar(p.frame.normal)) {
            // the workpiece's section in the tool's frame, and its span along the normal
            let n = p.frame.normal;
            let section: Vec<P2> = w.profile.iter().map(|&q| p.frame.to2(w.frame.to3(q))).collect();
            let off = dot(sub(w.frame.origin, p.frame.origin), n);
            let s = dot(w.frame.normal, n).signum();
            let (z0, z1) = (off + s * w.z0, off + s * w.z1);
            let pw = PrismWork { region: Region::Polygon(section), z0, z1 };
            match sweep_prism_with(&p, motion, t0, t1, &pw, op) {
                Ok(s) => return Ok(s),
                Err(EnvelopeError::Unsupported(_)) => {}
                Err(e) => return Err(e),
            }
        }
    }
    let swept = sweep_solid(tool, motion, t0, t1)?;
    let (a, b) = (work.clone(), swept);
    let out = match op {
        Op::Cut => {
            let mut c = occt_bop::Cut::new(a, b);
            c.build();
            (c.is_done() && !c.has_errors()).then(|| c.shape().clone())
        }
        Op::Common => {
            let mut c = occt_bop::Common::new(a, b);
            c.build();
            (c.is_done() && !c.has_errors()).then(|| c.shape().clone())
        }
        Op::Fuse => {
            let mut c = occt_bop::Fuse::new(a, b);
            c.build();
            (c.is_done() && !c.has_errors()).then(|| c.shape().clone())
        }
    };
    out.ok_or_else(|| EnvelopeError::Kernel("the Boolean operation with the workpiece failed".into()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_gprop::brep_gprop::{surface_properties, volume_properties};
    use occt_prim::api::{MakeBox, MakeOneAxis};
    use std::f64::consts::PI;

    #[test]
    fn a_torus_solid_slid_along_its_axis() {
        let (rr, r, l) = (2.0, 0.5, 3.0);
        let tool = MakeOneAxis::torus(rr, r).solid().unwrap().into_shape();
        let Tool::Torus(c) = recognize(&tool).unwrap() else { panic!("not a torus") };
        assert!((c.spine.radius - rr).abs() < 1e-15 && (c.r - r).abs() < 1e-15);
        let m = CompoundMotion::new().slide([0.0, 0.0, l]);
        let s = sweep_solid(&tool, &m, 0.0, 1.0).unwrap();
        let v = volume_properties(&s, false, false).unwrap().mass();
        let expect = 2.0 * PI * PI * rr * r * r + 4.0 * PI * rr * r * l;
        assert!((v - expect).abs() < 1e-8 * expect, "{v} vs {expect}");
        let a = surface_properties(&s, false).unwrap().mass();
        let expect_a = 4.0 * PI * PI * rr * r + 4.0 * PI * rr * l;
        assert!((a - expect_a).abs() < 1e-8 * expect_a, "area {a} vs {expect_a}");
    }

    #[test]
    fn a_box_solid_turned_a_quarter_about_its_edge() {
        // the unit square turned 90° about a corner sweeps a quarter disk of radius √2 plus two
        // half squares: π/2 + 1, times the height
        let tool = MakeBox::new(1.0, 1.0, 3.0).solid().unwrap().into_shape();
        let m = CompoundMotion::new().turn([0.0; 3], [0.0, 0.0, 1.0], 1.0);
        let s = sweep_solid(&tool, &m, 0.0, 0.5 * PI).unwrap();
        let v = volume_properties(&s, false, false).unwrap().mass();
        let expect = 3.0 * (0.5 * PI + 1.0);
        assert!((v - expect).abs() < 1e-9 * expect, "{v} vs {expect}");
    }

    /// Two turns about one line are one turn at the rates' sum (Thrivima's two-turn motion with
    /// both axes the same); they once ran as two motions and traced their curves twice over.
    /// Turns that cancel leave the tool where it is.
    #[test]
    fn turns_about_one_line_are_one_turn() {
        let tool = MakeBox::new(1.0, 1.0, 3.0).solid().unwrap().into_shape();
        let m = CompoundMotion::new().turn([0.0; 3], [0.0, 0.0, 1.0], 1.6).turn([0.0, 0.0, 5.0], [0.0, 0.0, -1.0], 0.6);
        let s = sweep_solid(&tool, &m, 0.0, 0.5 * PI).unwrap();
        let v = volume_properties(&s, false, false).unwrap().mass();
        let expect = 3.0 * (0.5 * PI + 1.0);
        assert!((v - expect).abs() < 1e-9 * expect, "{v} vs {expect}");
        let work = MakeBox::from_pnt(&occt_gp::Pnt::new(-5.0, -5.0, 0.0), 10.0, 10.0, 1.0).solid().unwrap().into_shape();
        let s = sweep_solid_with(&tool, &m, 0.0, 0.5 * PI, &work, Op::Common).unwrap();
        let v = volume_properties(&s, false, false).unwrap().mass();
        assert!((v - expect / 3.0).abs() < 1e-9 * expect, "{v} vs {}", expect / 3.0);
        // a torus turned and turned back about a line across it
        let torus = MakeOneAxis::torus(2.0, 0.5).solid().unwrap().into_shape();
        let m = CompoundMotion::new().turn([0.0, 3.0, 0.0], [1.0, 0.0, 0.0], 0.5).turn([4.0, 3.0, 0.0], [1.0, 0.0, 0.0], 0.5);
        let s = sweep_solid(&torus, &m, 0.0, 0.5).unwrap();
        let single = sweep_solid(&torus, &CompoundMotion::new().turn([0.0, 3.0, 0.0], [1.0, 0.0, 0.0], 1.0), 0.0, 0.5).unwrap();
        let (v, vs) = (volume_properties(&s, false, false).unwrap().mass(), volume_properties(&single, false, false).unwrap().mass());
        assert!((v - vs).abs() < 1e-12 * vs, "{v} vs {vs}");
        // turns that cancel: the tool itself
        let m = CompoundMotion::new().turn([0.0; 3], [0.0, 0.0, 1.0], 1.0).turn([0.0; 3], [0.0, 0.0, 1.0], -1.0);
        let s = sweep_solid(&tool, &m, 0.0, 2.0).unwrap();
        let v = volume_properties(&s, false, false).unwrap().mass();
        assert!((v - 3.0).abs() < 1e-12, "{v}");
    }

    #[test]
    fn a_box_cut_by_a_turning_bar() {
        // a 10×10 plate cut by a bar 1 wide turned a full turn about the plate's centre, reaching
        // from radius 2 to 3 (the plate keeps everything outside the annulus 2 < ρ < 3)
        let work = MakeBox::from_pnt(&occt_gp::Pnt::new(-5.0, -5.0, 0.0), 10.0, 10.0, 1.0).solid().unwrap().into_shape();
        let tool = MakeBox::from_pnt(&occt_gp::Pnt::new(2.0, -0.5, -1.0), 1.0, 1.0, 3.0).solid().unwrap().into_shape();
        let m = CompoundMotion::new().turn([0.0; 3], [0.0, 0.0, 1.0], 1.0);
        let s = sweep_solid_with(&tool, &m, 0.0, 2.0 * PI, &work, Op::Cut).unwrap();
        let v = volume_properties(&s, false, false).unwrap().mass();
        // the bar's inner side is a chord at x = 2, its corners at radius √(9.25)
        let (ri, ro) = (2.0_f64, 9.25_f64.sqrt());
        let expect = 100.0 - PI * (ro * ro - ri * ri);
        assert!((v - expect).abs() < 1e-9 * expect, "{v} vs {expect}");
    }

    #[test]
    fn refuses_what_it_does_not_handle() {
        // a cylinder under turns about crossed lines: not steady, and no route of this crate
        let tool = MakeOneAxis::cylinder(1.0, 2.0).solid().unwrap().into_shape();
        let m = CompoundMotion::new().turn([5.0, 0.0, 0.0], [1.0, 1.0, 1.0], 1.0).turn([0.0; 3], [0.0, 0.0, 1.0], 0.5);
        match sweep_solid(&tool, &m, 0.0, 1.0) {
            Err(EnvelopeError::Unsupported(msg)) => assert!(msg.contains("torus"), "{msg}"),
            other => panic!("expected a refusal, got {:?}", other.map(|_| ())),
        }
    }

    /// A steady motion of a tool this crate does not read goes to the steady route: a cylinder
    /// (radius 1, height 2) turned by 1 rad about a parallel line 5 away. Each circle about the
    /// line meets the disk in one arc, which the turn widens by 1, so the area is π + (6² − 4²)/2;
    /// coaxial turns simplify to the same turn. The steady route fits to 1e-9 of the size.
    #[test]
    fn a_cylinder_under_a_steady_turn_goes_to_the_steady_route() {
        let tool = MakeOneAxis::cylinder(1.0, 2.0).solid().unwrap().into_shape();
        let expect = 2.0 * (PI + 10.0);
        for m in [
            CompoundMotion::new().turn([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0),
            CompoundMotion::new().turn([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.5).turn([5.0, 0.0, 0.0], [0.0, 0.0, 1.0], -0.5),
        ] {
            let s = sweep_solid(&tool, &m, 0.0, 1.0).unwrap();
            let v = occt_gprop::brep_gprop::volume_properties_eps(&s, 1e-10, false, false).unwrap().0.mass();
            assert!((v - expect).abs() < 1e-8 * expect, "{v} vs {expect}");
        }
    }

    /// A box under turns about crossed axes is read as a convex polyhedron (no reading as a
    /// prism suits the motion) and swept by its face, edge and vertex sheets: brep-bench
    /// `swept/tumbling-cube`, whose numbers next.BREP and cadrs agree on to 4.6e-10.
    #[test]
    #[cfg_attr(debug_assertions, ignore = "slow unoptimised: cargo test --release")]
    fn a_box_under_crossed_turns_is_swept_as_a_polyhedron() {
        let tool = MakeBox::from_pnt(&occt_gp::Pnt::new(2.4, -0.6, 1.4), 1.2, 1.2, 1.2).solid().unwrap().into_shape();
        let m = CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.25).turn([0.0, 0.5, 0.5], [1.0, 0.0, 0.0], -1.0);
        assert!(matches!(tool_for(&tool, &m).unwrap(), Tool::Polyhedron(_)));
        let a = 75f64.to_radians();
        let s = sweep_solid(&tool, &m, -a, a).unwrap();
        let v = occt_gprop::brep_gprop::volume_properties_eps(&s, 1e-9, false, false).unwrap().0.mass();
        let ar = occt_gprop::brep_gprop::surface_properties_eps(&s, 1e-9, false).unwrap().0.mass();
        let (ev, ea) = (11.099319388249999, 35.165280050899995);
        assert!((v - ev).abs() < 1e-8 * ev, "volume {v} vs {ev}");
        assert!((ar - ea).abs() < 1e-8 * ea, "area {ar} vs {ea}");
    }
}
