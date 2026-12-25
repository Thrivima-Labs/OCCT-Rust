//! Faces that slide within themselves: a flat face the motion keeps in its own plane (a box's
//! face parallel to a slide, a disc square to a turn's axis), or a face on a cylinder that a
//! slide along the cylinder's axis keeps on its surface (a shank plunged along its axis).
//!
//! The normal of such a face is square to the velocity everywhere (`g ≡ 0`), so it has no
//! characteristic curve and is neither trailing nor leading. What it sweeps lies in its own
//! plane: the face moved rigidly in that plane, a two-dimensional sweep. Where every path of the
//! motion meets the face once (each orbit line or circle crosses it in one stretch), that region
//! is bounded exactly as the solid's sweep is, one dimension down:
//! - the stretches of the face's boundary whose outward normal (in the plane) trails the motion,
//!   placed at the start;
//! - those that lead it, placed at the end;
//! - between them, the paths of the points where the boundary changes from trailing to leading
//!   (where its tangent runs along the motion): straight segments for a slide, circular arcs for
//!   a turn;
//! - a stretch of boundary that runs along the motion itself (a box's edge parallel to its slide)
//!   lies on such a path, and is part of it.
//!
//! The neighbouring faces meet the swept face along exactly these curves: a neighbour across a
//! trailing stretch must itself trail (else it folds back under the face, and the region is not
//! bounded this way; refused), and the points where the class changes are where the
//! neighbours' characteristic curves or silhouette edges end, whose walls end on the same paths.
//! The solid's volume certificate checks the whole.
//!
//! A cylinder slid along its axis is the same sweep in the face's own parameters `(u, v)`, where
//! the slide only adds to `v`: the stretches are classed by the outward normal within the
//! surface, the paths are lines of the cylinder, and the region is built on the face's own
//! surface with exact parameter curves (the moved stretches' shifted in `v`; a path that comes
//! back a whole turn round, the seam of a face closed round the axis, made one seam edge). A face
//! on a cylinder with a hole, or any other curved face sliding within itself (a surface of
//! revolution under a turn about its axis, a cylinder under a screw), is refused here.

use crate::envelope::motion_trsf;
use crate::error::{cons, Result, SweepError};
use crate::motion::Frame;
use crate::tool::{uv_d1, Tool};
use crate::v3::*;
use occt_brepbuilder::{MakeEdge, MakeFace, MakeVertex, MakeWire};
use occt_geom::geom2d::HCurve2d;
use occt_geom::{Circle, Curve, HCurve, HSurface, Line, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Edge, IndexedMapOfShape, Orientation, Shape, ShapeEnum, Vertex};
use std::sync::Arc as Rc;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Class {
    Trail,
    Lead,
    Along,
}

/// A stretch of the face's boundary, in the loop's direction: tool edge `ei` from `ta` to `tb`.
#[derive(Clone, Copy, Debug)]
struct Stretch {
    ei: usize,
    ta: f64,
    tb: f64,
    class: Class,
}

/// One end of an edge of the swept face: a point, and its vertex once made.
struct Corner {
    p: V3,
    v: Vertex,
}

fn corner(p: V3) -> Corner {
    Corner {
        p,
        v: MakeVertex::new(&pnt(p)),
    }
}

/// The swept regions of the tool's inert faces, as faces of the swept solid.
pub(crate) fn swept_inert_faces(tl: &Tool, fr: &Frame, t0: f64, t1: f64) -> Result<Vec<Shape>> {
    let mut out = Vec::new();
    let inert: Vec<usize> = (0..tl.faces.len())
        .filter(|&fi| crate::contact::inert(tl, fr, fi))
        .collect();
    if inert.is_empty() {
        return Ok(out);
    }
    match *fr {
        Frame::Linear { .. } => {}
        Frame::Axial { k: 0.0, .. } => {}
        _ => {
            return Err(SweepError::Envelope(
                "a face of the tool slides within itself under a screw (a helicoid); such faces are not swept yet".into(),
            ))
        }
    }
    let mut emap = IndexedMapOfShape::new();
    for eg in &tl.edges {
        emap.add(eg.edge.as_shape());
    }
    for fi in inert {
        out.push(swept_face(tl, fr, fi, t0, t1, &emap)?);
    }
    Ok(out)
}

fn swept_face(
    tl: &Tool,
    fr: &Frame,
    fi: usize,
    t0: f64,
    t1: f64,
    emap: &IndexedMapOfShape,
) -> Result<Shape> {
    let fg = &tl.faces[fi];
    let scale = tl.scale;
    if let (Some(crate::band::Elem::Cyl(_)), Frame::Linear { .. }) =
        (crate::band::Elem::of_face(&fg.face), fr)
    {
        return swept_cylinder_face(tl, fr, fi, t0, t1, emap);
    }
    // flat: one normal, every point on its plane
    let [u0, u1, v0, v1] = fg.ub;
    let mid = [0.5 * (u0 + u1), 0.5 * (v0 + v1)];
    let n = unit(fg.normal(mid[0], mid[1]));
    let o = fg.point(mid[0], mid[1]);
    for i in 0..=4 {
        for j in 0..=4 {
            let (u, v) = (
                u0 + (u1 - u0) * i as f64 / 4.0,
                v0 + (v1 - v0) * j as f64 / 4.0,
            );
            let (p, nn) = (fg.point(u, v), unit(fg.normal(u, v)));
            if norm(sub(nn, n)) > 1e-10 || dot(sub(p, o), n).abs() > 1e-9 * scale {
                return Err(SweepError::Envelope(
                    "a face of the tool that slides within itself is not flat; such faces are not swept yet".into(),
                ));
            }
        }
    }
    // each boundary loop swept in the plane: the outer one bounds the region, an inner one
    // (a hole filled by material rising from the face, a shank on a disc) bounds what that
    // material sweeps, which is inside the solid
    let outer = occt_brepbuilder::tools::outer_wire(&fg.face).map_err(cons("outer wire"))?;
    let mut loops = vec![sweep_loop(tl, fr, fi, &outer, false, t0, t1, emap)?];
    let mut wex = Explorer::find(fg.face.as_shape(), ShapeEnum::Wire);
    while wex.more() {
        let w = occt_topo::Wire::from_shape_unchecked(wex.current().clone());
        if !w.as_shape().is_same(outer.as_shape()) {
            loops.push(sweep_loop(tl, fr, fi, &w, true, t0, t1, emap)?);
        }
        wex.next();
    }
    let xd = {
        let a = if n[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        unit(cross(n, a))
    };
    let ax = Ax3::new(
        pnt(o),
        Dir::new(n[0], n[1], n[2]).map_err(cons("swept face plane"))?,
        Dir::new(xd[0], xd[1], xd[2]).map_err(cons("swept face plane"))?,
    )
    .map_err(cons("swept face plane"))?;
    // the face's own plane (the motion keeps it in place)
    let pl: HSurface = Rc::new(Surface::Plane(Plane::new(ax)));
    // a hole's loop goes the other way round from the outer one: each is added the way that
    // takes area away
    let area = |f: &occt_topo::Face| -> Result<f64> {
        Ok(
            occt_gprop::surface_properties_eps(f.as_shape(), 1e-9, false)
                .map_err(cons("swept face area"))?
                .0
                .mass(),
        )
    };
    let build = |holes: &[occt_topo::Wire]| -> Result<occt_topo::Face> {
        let mut mf = MakeFace::surface_wire(&pl, &loops[0], true).map_err(cons("swept face"))?;
        for w in holes {
            mf.add(w).map_err(cons("swept face"))?;
        }
        Ok(mf.face_result().map_err(cons("swept face"))?.clone())
    };
    let mut holes: Vec<occt_topo::Wire> = Vec::new();
    let mut a_now = area(&build(&[])?)?;
    for w in &loops[1..] {
        let mut with = holes.clone();
        with.push(w.clone());
        let a = area(&build(&with)?)?;
        if a < a_now {
            holes = with;
            a_now = a;
        } else {
            let r = occt_topo::Wire::from_shape_unchecked(w.as_shape().reversed());
            let mut with = holes.clone();
            with.push(r);
            let a = area(&build(&with)?)?;
            if a >= a_now {
                return Err(SweepError::Construction(
                    "a hole of a swept flat face takes no area away".into(),
                ));
            }
            holes = with;
            a_now = a;
        }
    }
    let f = build(&holes)?;
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        let a = occt_gprop::surface_properties_eps(f.as_shape(), 1e-9, false)
            .map(|p| p.0.mass())
            .unwrap_or(f64::NAN);
        eprintln!("inert face {fi}: {} loops, area {a}", loops.len());
    }
    Ok(f.as_shape().clone())
}

/// A piece of the boundary of a cylinder face's swept region, in the face's parameters.
enum Piece {
    /// A stretch of the face's boundary (occurrence `occ` of the loop) placed at instant `t`.
    Moved { occ: usize, s: Stretch, t: f64 },
    /// A line of the cylinder at angle `u`, from height `va` to `vb`: the path of a point where
    /// the boundary changes from trailing to leading.
    Path { u: f64, va: f64, vb: f64 },
}

/// A face on a cylinder that a slide along the cylinder's axis keeps on its surface. In the
/// face's own parameters `(u, v)` (angle, height along the axis) the slide only adds to `v`, so
/// the region the face sweeps is its parameter domain swept along `v`: bounded, as a flat face's
/// region is, by the stretches of its boundary that trail (at the start), those that lead (at the
/// end), and between them lines of the cylinder (`u` fixed). Built exactly on the face's own
/// surface: the moved stretches keep their curves (moved) and their parameter curves (shifted
/// in `v`), the paths are lines with straight parameter lines, and a path that comes back a whole
/// turn round (the seam of a face closed round the axis) is one seam edge with both.
fn swept_cylinder_face(
    tl: &Tool,
    fr: &Frame,
    fi: usize,
    t0: f64,
    t1: f64,
    emap: &IndexedMapOfShape,
) -> Result<Shape> {
    const PER: f64 = 2.0 * std::f64::consts::PI;
    let fg = &tl.faces[fi];
    let face = &fg.face;
    let scale = tl.scale;
    let not_kept = || {
        SweepError::Envelope(
            "a face of the tool that slides within itself is neither flat nor a cylinder along the slide; such faces are not swept yet".into(),
        )
    };
    let (Some(crate::band::Elem::Cyl(cyl)), Frame::Linear { d, .. }) =
        (crate::band::Elem::of_face(face), *fr)
    else {
        return Err(not_kept());
    };
    let ax = from_dir(cyl.axis().direction());
    if norm(cross(ax, unit(d))) > 1e-12 {
        return Err(not_kept());
    }
    let place = |p: V3, t: f64| -> V3 { from_pnt(&pnt(p).transformed(&motion_trsf(fr, t))) };
    let o = from_pnt(cyl.location());
    // the shift in v the motion makes by instant t
    let dv = |t: f64| dot(sub(place(o, t), o), ax);
    // the one boundary loop, in order, each edge with its parameter curve on this face
    let mut wires = Vec::new();
    let mut wex = Explorer::find(face.as_shape(), ShapeEnum::Wire);
    while wex.more() {
        wires.push(occt_topo::Wire::from_shape_unchecked(wex.current().clone()));
        wex.next();
    }
    if wires.len() != 1 {
        return Err(SweepError::Envelope(
            "a face on a cylinder slid along its axis has a hole; such faces are not swept yet"
                .into(),
        ));
    }
    struct Occ {
        ei: usize,
        pc: HCurve2d,
        fwd: bool,
    }
    let mut occs: Vec<Occ> = Vec::new();
    let mut ex =
        occt_brepadaptor::WireExplorer::with_face(&wires[0], face).map_err(cons("wire order"))?;
    while ex.more() {
        // the edge as the wire holds it (the explorer's own orientation is its vertex's, which
        // a closed edge holds both ways)
        let cur = ex.current().clone();
        let or = cur.orientation();
        ex.next().map_err(cons("wire order"))?;
        let k = emap.find_index(cur.as_shape());
        if k == 0 {
            return Err(SweepError::Construction(
                "a face's edge is not the tool's".into(),
            ));
        }
        let e = &tl.edges[k - 1];
        if e.degenerate {
            continue;
        }
        let oe = Edge::from_shape_unchecked(cur.as_shape().oriented(or));
        let (Some(pc), a, b, _) = bt::curve_on_surface(&oe, face) else {
            return Err(SweepError::Construction(
                "an edge with no curve on its face".into(),
            ));
        };
        let near = |x: f64, y: f64| (x - y).abs() <= 1e-9 * (1.0 + x.abs().max(y.abs()));
        if !near(a, e.t0) || !near(b, e.t1) {
            return Err(SweepError::Construction(
                "an edge's curve and its parameter curve on a cylinder span different ranges"
                    .into(),
            ));
        }
        occs.push(Occ {
            ei: k - 1,
            pc,
            fwd: or != Orientation::Reversed,
        });
    }
    // the stretches, in the loop's direction, with the occurrence each is on
    let [u0, u1, v0, v1] = fg.ub;
    let mut stretches: Vec<(Stretch, usize)> = Vec::new();
    for (oi, oc) in occs.iter().enumerate() {
        let e = &tl.edges[oc.ei];
        let c = |t: f64| -> f64 {
            let (uv, duv) = uv_d1(&oc.pc, t);
            let l = norm2(duv).max(1e-300);
            let perp = [-duv[1] / l, duv[0] / l];
            let h = 1e-7 * ((u1 - u0).abs() + (v1 - v0).abs());
            let out = if fg.inside(uv[0] + h * perp[0], uv[1] + h * perp[1]) {
                [-perp[0], -perp[1]]
            } else {
                perp
            };
            let (p, su, sv) = fg.d1(uv[0], uv[1]);
            let m = unit(add(mul(su, out[0]), mul(sv, out[1])));
            let vel = fr.velocity(p);
            dot(m, vel) / norm(vel).max(1e-300)
        };
        let mut list = classify(oc.ei, e.t0, e.t1, false, &c)?;
        if !oc.fwd {
            list.reverse();
            for s in &mut list {
                std::mem::swap(&mut s.ta, &mut s.tb);
            }
        }
        check_neighbours(tl, fr, fi, oc.ei, &list, false)?;
        stretches.extend(list.into_iter().map(|s| (s, oi)));
    }
    let ns = stretches.len();
    let classed: Vec<usize> = (0..ns)
        .filter(|&i| stretches[i].0.class != Class::Along)
        .collect();
    if classed.is_empty() {
        return Err(SweepError::Envelope(
            "every edge of a face sliding within itself runs along the motion".into(),
        ));
    }
    let start = classed
        .iter()
        .copied()
        .find(|&i| {
            let prev = classed
                .iter()
                .rev()
                .copied()
                .find(|&j| j < i)
                .unwrap_or(*classed.last().unwrap());
            stretches[prev].0.class != stretches[i].0.class
        })
        .unwrap_or(classed[0]);
    let walk: Vec<(Stretch, usize)> = (0..ns).map(|k| stretches[(start + k) % ns]).collect();
    let at = |cl: Class| if cl == Class::Trail { t0 } else { t1 };
    let uv_at = |oi: usize, par: f64, t: f64| -> V2 {
        let q = crate::tool::uv_on(&occs[oi].pc, par);
        [q[0], q[1] + dv(t)]
    };
    let first_class = walk[0].0.class;
    let mut pieces: Vec<Piece> = Vec::new();
    let mut k = 0;
    while k < ns {
        let (s, oi) = walk[k];
        let tt = at(s.class);
        pieces.push(Piece::Moved { occ: oi, s, t: tt });
        let mut j = k + 1;
        while j < ns && walk[j].0.class == Class::Along {
            j += 1;
        }
        let next_class = if j < ns { walk[j].0.class } else { first_class };
        if next_class == s.class {
            if j > k + 1 {
                return Err(SweepError::Envelope(
                    "a face sliding within itself has an edge along the motion between two that both trail or both lead; such faces are not swept yet".into(),
                ));
            }
            k += 1;
            continue;
        }
        let a = uv_at(oi, s.tb, tt);
        let (s2, o2) = walk[j % ns];
        let b = uv_at(o2, s2.ta, at(next_class));
        if (a[0] - b[0]).abs() > 1e-9 {
            return Err(SweepError::Construction(
                "where a cylinder face's boundary changes from trailing to leading, the path is not a line of the cylinder".into(),
            ));
        }
        pieces.push(Piece::Path {
            u: a[0],
            va: a[1],
            vb: b[1],
        });
        k = j;
    }
    // the pieces in the parameters: each starts where the one before ends
    let ends = |p: &Piece| -> (V2, V2) {
        match *p {
            Piece::Moved { occ, s, t } => (uv_at(occ, s.ta, t), uv_at(occ, s.tb, t)),
            Piece::Path { u, va, vb } => ([u, va], [u, vb]),
        }
    };
    let np = pieces.len();
    for i in 0..np {
        let gap = norm2(sub2(ends(&pieces[i]).1, ends(&pieces[(i + 1) % np]).0));
        if gap > 1e-9 * (1.0 + scale) {
            return Err(SweepError::Construction(format!(
                "the swept region of a cylinder face does not close in its parameters ({gap:.1e})"
            )));
        }
    }
    // the face, on the tool face's own surface
    let bld = occt_topo::Builder;
    let (hs, loc) = bt::surface(face);
    let tol = occs
        .iter()
        .map(|oc| bt::tolerance_edge(&tl.edges[oc.ei].edge))
        .fold(1e-7, f64::max);
    let nf = bld.make_face_loc(hs, &loc, tol);
    let vtol = 1e-9 * scale.max(1.0);
    let mut verts: Vec<(V3, occt_topo::Vertex)> = Vec::new();
    let mut vertex_at = |p: V3| -> occt_topo::Vertex {
        if let Some((_, v)) = verts.iter().find(|(q, _)| norm(sub(*q, p)) <= vtol) {
            return v.clone();
        }
        let v = MakeVertex::new(&pnt(p));
        verts.push((p, v.clone()));
        v
    };
    let line2 = |u: f64, v: f64, sg: f64| -> Result<HCurve2d> {
        Ok(Rc::new(occt_geom::geom2d::Curve2d::Line(
            occt_geom::geom2d::Line2d::new(occt_gp::Ax2d::new(
                occt_gp::Pnt2d::new(u, v),
                occt_gp::Dir2d::new(0.0, sg).map_err(cons("path"))?,
            )),
        )))
    };
    // the paths that come back a whole turn round pair up as seams
    let mut seam_of: Vec<Option<usize>> = vec![None; np];
    for i in 0..np {
        let Piece::Path { u, va, vb } = pieces[i] else {
            continue;
        };
        for j in i + 1..np {
            let Piece::Path {
                u: u2,
                va: va2,
                vb: vb2,
            } = pieces[j]
            else {
                continue;
            };
            if seam_of[j].is_none()
                && ((u - u2).abs() - PER).abs() <= 1e-9
                && (va - vb2).abs() <= vtol
                && (vb - va2).abs() <= vtol
            {
                seam_of[i] = Some(j);
                seam_of[j] = Some(i);
                break;
            }
        }
    }
    let wire = bld.make_wire();
    let mut built: Vec<Option<Edge>> = vec![None; np];
    let mut area2 = 0.0;
    for i in 0..np {
        let (es, reversed) = match pieces[i] {
            Piece::Moved { occ, s, t } => {
                let e = &tl.edges[occs[occ].ei];
                let c = e
                    .world_curve()
                    .ok_or_else(|| SweepError::Construction("an edge with no curve".into()))?
                    .transformed(&motion_trsf(fr, t))
                    .map_err(cons("moved edge"))?;
                let hc: HCurve = Rc::new(c);
                let (lo, hi) = (s.ta.min(s.tb), s.ta.max(s.tb));
                let va = vertex_at(place(e.point(lo), t));
                let vb = vertex_at(place(e.point(hi), t));
                let me = MakeEdge::curve_vertices_params(&hc, &va, &vb, lo, hi)
                    .map_err(cons("moved edge"))?;
                let ne = me.edge().map_err(cons("moved edge"))?.clone();
                let mut sh = occt_gp::Trsf2d::new();
                sh.set_translation(&occt_gp::Vec2d::new(0.0, dv(t)));
                let pc = occs[occ].pc.transformed(&sh).map_err(cons("moved edge"))?;
                bld.update_edge_pcurve_face(&ne, Some(Rc::new(pc)), &nf, tol)
                    .map_err(cons("moved edge"))?;
                bld.range_face(&ne, &nf, lo, hi)
                    .map_err(cons("moved edge"))?;
                (ne, s.ta > s.tb)
            }
            Piece::Path { u, va, vb } => {
                if let Some(e) = seam_of[i].and_then(|j| built[j].clone()) {
                    // the other side of a seam made already: the same edge, the other way
                    (e, true)
                } else {
                    let l = (vb - va).abs();
                    if l <= 1e-12 * scale {
                        return Err(SweepError::Construction(
                            "a slide's path of no length".into(),
                        ));
                    }
                    let sg = (vb - va).signum();
                    let (pa, pb) = (fg.point(u, va), fg.point(u, vb));
                    let dir = mul(ax, sg);
                    let line = Line::new(Ax1::new(
                        pnt(pa),
                        Dir::new(dir[0], dir[1], dir[2]).map_err(cons("path"))?,
                    ));
                    let hc: HCurve = Rc::new(Curve::Line(line));
                    let (a, b) = (vertex_at(pa), vertex_at(pb));
                    let me = MakeEdge::curve_vertices_params(&hc, &a, &b, 0.0, l)
                        .map_err(cons("path"))?;
                    let ne = me.edge().map_err(cons("path"))?.clone();
                    match seam_of[i] {
                        Some(j) => {
                            let Piece::Path { u: u2, .. } = pieces[j] else {
                                unreachable!()
                            };
                            bld.update_edge_pcurves_face(
                                &ne,
                                Some(line2(u, va, sg)?),
                                Some(line2(u2, va, sg)?),
                                &nf,
                                tol,
                            )
                            .map_err(cons("seam"))?;
                        }
                        None => bld
                            .update_edge_pcurve_face(&ne, Some(line2(u, va, sg)?), &nf, tol)
                            .map_err(cons("path"))?,
                    }
                    bld.range_face(&ne, &nf, 0.0, l).map_err(cons("path"))?;
                    built[i] = Some(ne.clone());
                    (ne, false)
                }
            }
        };
        // the shoelace sum in the parameters, in the loop's direction
        let (a, b) = ends(&pieces[i]);
        let m = 16;
        let mut prev = a;
        for q in 1..=m {
            let f = q as f64 / m as f64;
            let p = match pieces[i] {
                Piece::Moved { occ, s, t } => uv_at(occ, s.ta + (s.tb - s.ta) * f, t),
                Piece::Path { .. } => add2(a, mul2(sub2(b, a), f)),
            };
            area2 += cross2(prev, p);
            prev = p;
        }
        let sh = if reversed {
            es.as_shape().reversed()
        } else {
            es.as_shape().clone()
        };
        bld.add(wire.as_shape(), &sh)
            .map_err(cons("swept face wire"))?;
    }
    // counterclockwise in the parameters: the face then faces along the surface's normal
    let ws = if area2 > 0.0 {
        wire.as_shape().clone()
    } else {
        wire.as_shape().reversed()
    };
    bld.add(nf.as_shape(), &ws).map_err(cons("swept face"))?;
    if std::env::var_os("OCCT_SWEEP_DEBUG").is_some() {
        eprintln!(
            "inert cylinder face {fi}: {np} pieces, parameter area {:.6}",
            0.5 * area2.abs()
        );
    }
    Ok(if face.orientation() == Orientation::Reversed {
        nf.as_shape().reversed()
    } else {
        nf.as_shape().clone()
    })
}

/// One boundary loop of an inert face swept in its plane: `inner` for a hole, whose region's
/// outward normal is the face's inward one.
#[allow(clippy::too_many_arguments)]
fn sweep_loop(
    tl: &Tool,
    fr: &Frame,
    fi: usize,
    wire: &occt_topo::Wire,
    inner: bool,
    t0: f64,
    t1: f64,
    emap: &IndexedMapOfShape,
) -> Result<occt_topo::Wire> {
    let fg = &tl.faces[fi];
    let scale = tl.scale;
    let [u0, u1, v0, v1] = fg.ub;
    // the boundary loop, in order
    let mut order: Vec<usize> = Vec::new();
    let mut wex =
        occt_brepadaptor::WireExplorer::with_face(wire, &fg.face).map_err(cons("wire order"))?;
    while wex.more() {
        let k = emap.find_index(wex.current().as_shape());
        if k == 0 {
            return Err(SweepError::Construction(
                "a face's edge is not the tool's".into(),
            ));
        }
        if !tl.edges[k - 1].degenerate {
            order.push(k - 1);
        }
        wex.next().map_err(cons("wire order"))?;
    }
    if order.is_empty() {
        return Err(SweepError::Construction("a face with no edges".into()));
    }
    // each edge's direction along the loop: its end meets the next edge
    let ends = |ei: usize| {
        let e = &tl.edges[ei];
        (e.point(e.t0), e.point(e.t1))
    };
    let mut dirs: Vec<bool> = Vec::with_capacity(order.len());
    for (k, &ei) in order.iter().enumerate() {
        let next = order[(k + 1) % order.len()];
        let (a, b) = ends(ei);
        let (c, d) = ends(next);
        let fwd = if order.len() == 1 {
            true
        } else {
            let to_next = |p: V3| norm(sub(p, c)).min(norm(sub(p, d)));
            to_next(b) <= to_next(a)
        };
        dirs.push(fwd);
    }
    // the stretches: each edge cut where its outward normal turns from trailing to leading
    let mut stretches: Vec<Stretch> = Vec::new();
    for (&ei, &fwd) in order.iter().zip(&dirs) {
        let e = &tl.edges[ei];
        let Some(pc) = e.sides.iter().find(|(f, _)| *f == fi).map(|s| s.1.clone()) else {
            return Err(SweepError::Construction(
                "an edge with no curve on its face".into(),
            ));
        };
        // c(t): the outward normal in the plane against the velocity, both of unit length
        let c = |t: f64| -> f64 {
            let (uv, duv) = uv_d1(&pc, t);
            let l = norm2(duv).max(1e-300);
            let perp = [-duv[1] / l, duv[0] / l];
            let h = 1e-7 * ((u1 - u0).abs() + (v1 - v0).abs());
            let out = if fg.inside(uv[0] + h * perp[0], uv[1] + h * perp[1]) {
                [-perp[0], -perp[1]]
            } else {
                perp
            };
            let (p, su, sv) = fg.d1(uv[0], uv[1]);
            let m = unit(add(mul(su, out[0]), mul(sv, out[1])));
            let vel = fr.velocity(p);
            let vn = norm(vel);
            if vn <= 1e-12 * scale {
                f64::NAN
            } else {
                dot(m, vel) / vn
            }
        };
        let mut list = classify(ei, e.t0, e.t1, inner, &c)?;
        if !fwd {
            list.reverse();
            for s in &mut list {
                std::mem::swap(&mut s.ta, &mut s.tb);
            }
        }
        check_neighbours(tl, fr, fi, ei, &list, inner)?;
        stretches.extend(list);
    }
    // start the walk at a trailing or leading stretch that follows a change of class
    let ns = stretches.len();
    let classed: Vec<usize> = (0..ns)
        .filter(|&i| stretches[i].class != Class::Along)
        .collect();
    if classed.is_empty() {
        return Err(SweepError::Envelope(
            "every edge of a face sliding within itself runs along the motion".into(),
        ));
    }
    let start = classed
        .iter()
        .copied()
        .find(|&i| {
            let prev = classed
                .iter()
                .rev()
                .copied()
                .find(|&j| j < i)
                .unwrap_or(*classed.last().unwrap());
            stretches[prev].class != stretches[i].class
        })
        .unwrap_or(classed[0]);
    let walk: Vec<Stretch> = (0..ns).map(|k| stretches[(start + k) % ns]).collect();
    let at = |cl: Class| if cl == Class::Trail { t0 } else { t1 };
    let place = |p: V3, t: f64| -> V3 { from_pnt(&pnt(p).transformed(&motion_trsf(fr, t))) };
    let mut edges: Vec<Edge> = Vec::new();
    let first_class = walk[0].class;
    let first_pt = place(tl.edges[walk[0].ei].point(walk[0].ta), at(first_class));
    let first = corner(first_pt);
    let mut cur = Corner {
        p: first.p,
        v: first.v.clone(),
    };
    let mut k = 0;
    while k < ns {
        let s = walk[k];
        // a run of trailing or leading stretches, placed at their instant
        let tt = at(s.class);
        let end_p = place(tl.edges[s.ei].point(s.tb), tt);
        // the next classed stretch, past any run along the motion
        let mut j = k + 1;
        while j < ns && walk[j].class == Class::Along {
            j += 1;
        }
        let next_class = if j < ns { walk[j].class } else { first_class };
        let closing = j >= ns && next_class == s.class;
        let end = if closing && k + 1 >= ns {
            Corner {
                p: first.p,
                v: first.v.clone(),
            }
        } else {
            corner(end_p)
        };
        edges.push(moved_piece(tl, fr, s, tt, &cur, &end)?);
        cur = end;
        if next_class == s.class {
            if j > k + 1 {
                return Err(SweepError::Envelope(
                    "a face sliding within itself has an edge along the motion between two that both trail or both lead; such faces are not swept yet".into(),
                ));
            }
            k += 1;
            continue;
        }
        // the change of class: the path from here to where the next class starts (past the
        // stretches along the motion, which lie on it), with the motion from the start instant
        // to the end one, against it back
        let q_start = tl.edges[walk[j % ns].ei].point(walk[j % ns].ta);
        let q = place(q_start, at(next_class));
        let target = if j >= ns {
            Corner {
                p: first.p,
                v: first.v.clone(),
            }
        } else {
            corner(q)
        };
        let sense = if s.class == Class::Trail { 1.0 } else { -1.0 };
        edges.push(orbit_edge(fr, &cur, &target, sense, scale)?);
        cur = target;
        k = j;
    }
    if norm(sub(cur.p, first.p)) > 1e-7 * scale {
        return Err(SweepError::Construction(
            "the swept region of a face sliding within itself does not close".into(),
        ));
    }
    let w = MakeWire::from_edges(&edges).map_err(cons("swept face wire"))?;
    Ok(w.wire().map_err(cons("swept face wire"))?.clone())
}

/// The stretches of tool edge `ei` over `[ta, tb]` (its own direction), cut where `c` (the
/// outward normal in the face against the velocity, both of unit length) changes sign: trailing,
/// leading, or along the motion. `inner` for a hole's loop, whose region faces the other way.
fn classify(
    ei: usize,
    ta: f64,
    tb: f64,
    inner: bool,
    c: &dyn Fn(f64) -> f64,
) -> Result<Vec<Stretch>> {
    let ns = 64;
    let ts: Vec<f64> = (0..=ns)
        .map(|i| ta + (tb - ta) * i as f64 / ns as f64)
        .collect();
    let cs: Vec<f64> = ts.iter().map(|&t| c(t)).collect();
    if cs.iter().any(|x| !x.is_finite()) {
        return Err(SweepError::Envelope(
            "a face that slides within itself reaches the motion's axis; such faces are not swept yet".into(),
        ));
    }
    const ALONG: f64 = 1e-9;
    let mut list: Vec<Stretch> = Vec::new();
    if cs.iter().all(|x| x.abs() <= ALONG) {
        list.push(Stretch {
            ei,
            ta,
            tb,
            class: Class::Along,
        });
    } else {
        if cs[1..ns].iter().any(|x| x.abs() <= ALONG) {
            // touching the motion at a sample without crossing: only isolated points may
            let touching = cs[1..ns]
                .windows(3)
                .any(|w| w[0].abs() <= ALONG && w[1].abs() <= ALONG && w[2].abs() <= ALONG);
            if touching {
                return Err(SweepError::Envelope(
                    "an edge of a face sliding within itself runs along the motion over part of its length; such faces are not swept yet".into(),
                ));
            }
        }
        let mut cuts = vec![ta];
        let mut prev: Option<(f64, f64)> = None;
        for (&t, &x) in ts.iter().zip(&cs) {
            if x.abs() <= ALONG {
                continue;
            }
            if let Some((tp, xp)) = prev {
                if (xp > 0.0) != (x > 0.0) {
                    // bisect the sign change
                    let (mut lo, mut hi, xlo) = (tp, t, xp);
                    for _ in 0..100 {
                        let m = 0.5 * (lo + hi);
                        let xm = c(m);
                        if xm.abs() <= 1e-15 {
                            lo = m;
                            hi = m;
                            break;
                        }
                        if (xm > 0.0) == (xlo > 0.0) {
                            lo = m;
                        } else {
                            hi = m;
                        }
                    }
                    cuts.push(0.5 * (lo + hi));
                }
            }
            prev = Some((t, x));
        }
        cuts.push(tb);
        for w in cuts.windows(2) {
            let xm = c(0.5 * (w[0] + w[1]));
            // a hole's region faces the other way
            let trails = (xm < 0.0) != inner;
            list.push(Stretch {
                ei,
                ta: w[0],
                tb: w[1],
                class: if trails { Class::Trail } else { Class::Lead },
            });
        }
    }
    Ok(list)
}

/// The neighbour across a trailing or leading stretch must trail or lead with it: across the
/// outer loop the solid turns away from the face (a convex edge), across a hole it rises from
/// the face and fills the hole (a concave one), so it trails where the hole's region does.
fn check_neighbours(
    tl: &Tool,
    fr: &Frame,
    fi: usize,
    ei: usize,
    list: &[Stretch],
    inner: bool,
) -> Result<()> {
    let e = &tl.edges[ei];
    // the neighbour across a trailing or leading stretch must trail or lead with it: across
    // the outer loop the solid turns away from the face (a convex edge), across a hole it
    // rises from the face and fills the hole (a concave one), so it trails where the
    // hole's region does
    for s in list {
        if s.class == Class::Along {
            continue;
        }
        let tm = 0.5 * (s.ta + s.tb);
        for (gf, gpc) in &e.sides {
            if *gf == fi || crate::contact::inert(tl, fr, *gf) {
                continue;
            }
            let g = &tl.faces[*gf];
            let (mut uv, duv) = uv_d1(gpc, tm);
            if e.smooth {
                // across a smooth edge the neighbour's normal at the edge is the face's own
                // (square to the motion): the neighbour is classed a little way into it,
                // where it turns away from the plane
                let [gu0, gu1, gv0, gv1] = g.ub;
                let h = 1e-5 * ((gu1 - gu0).abs() + (gv1 - gv0).abs());
                let l = norm2(duv).max(1e-300);
                let step = [-duv[1] / l * h, duv[0] / l * h];
                uv = if g.inside(uv[0] + step[0], uv[1] + step[1]) {
                    [uv[0] + step[0], uv[1] + step[1]]
                } else {
                    [uv[0] - step[0], uv[1] - step[1]]
                };
            }
            let gp = g.point(uv[0], uv[1]);
            let gn = dot(unit(g.normal(uv[0], uv[1])), fr.velocity(gp));
            let trails = gn < 0.0;
            if trails != (s.class == Class::Trail) {
                return Err(SweepError::Envelope(if inner {
                    "a face sliding within itself has a hole that is not filled by material rising from it (some path meets the face twice); such faces are not swept yet".into()
                } else {
                    "a face sliding within itself meets a neighbour that folds back under it, or rises from it; such faces are not swept yet".into()
                }));
            }
        }
    }
    Ok(())
}

/// A stretch of a tool edge placed at instant `t`, between the corners `a` and `b`.
fn moved_piece(tl: &Tool, fr: &Frame, s: Stretch, t: f64, a: &Corner, b: &Corner) -> Result<Edge> {
    let e = &tl.edges[s.ei];
    let c = e
        .world_curve()
        .ok_or_else(|| SweepError::Construction("an edge with no curve".into()))?;
    let c = c
        .transformed(&motion_trsf(fr, t))
        .map_err(cons("moved edge"))?;
    let hc: HCurve = Rc::new(c);
    let (lo, hi, va, vb) = if s.ta <= s.tb {
        (s.ta, s.tb, &a.v, &b.v)
    } else {
        (s.tb, s.ta, &b.v, &a.v)
    };
    let me = MakeEdge::curve_vertices_params(&hc, va, vb, lo, hi).map_err(cons("moved edge"))?;
    Ok(me.edge().map_err(cons("moved edge"))?.clone())
}

/// The path of the motion from corner `a` to corner `b` (a slide's segment, a turn's arc).
fn orbit_edge(fr: &Frame, a: &Corner, b: &Corner, sense: f64, scale: f64) -> Result<Edge> {
    match *fr {
        Frame::Linear { .. } => {
            let d = sub(b.p, a.p);
            let l = norm(d);
            if l <= 1e-12 * scale {
                return Err(SweepError::Construction(
                    "a slide's path of no length".into(),
                ));
            }
            let line = Line::new(Ax1::new(
                pnt(a.p),
                Dir::new(d[0], d[1], d[2]).map_err(cons("path"))?,
            ));
            let hc: HCurve = Rc::new(Curve::Line(line));
            let me =
                MakeEdge::curve_vertices_params(&hc, &a.v, &b.v, 0.0, l).map_err(cons("path"))?;
            Ok(me.edge().map_err(cons("path"))?.clone())
        }
        Frame::Axial { o, a: ax, .. } => {
            let foot = |p: V3| add(o, mul(ax, dot(sub(p, o), ax)));
            let c = foot(a.p);
            let r = norm(sub(a.p, c));
            if r <= 1e-9 * scale
                || norm(sub(c, foot(b.p))) > 1e-7 * scale
                || (norm(sub(b.p, c)) - r).abs() > 1e-7 * scale
            {
                return Err(SweepError::Construction(
                    "a turn's path between corners that are not on one circle".into(),
                ));
            }
            // a circle turning with the motion (or against it), from `a` round to `b`
            let zd = mul(ax, sense);
            let xd = unit(sub(a.p, c));
            let yd = cross(zd, xd);
            let q = sub(b.p, c);
            let mut ang = dot(q, yd).atan2(dot(q, xd));
            if ang <= 0.0 {
                ang += 2.0 * std::f64::consts::PI;
            }
            let circ = Circle::new(
                Ax2::new(
                    pnt(c),
                    Dir::new(zd[0], zd[1], zd[2]).map_err(cons("path"))?,
                    Dir::new(xd[0], xd[1], xd[2]).map_err(cons("path"))?,
                )
                .map_err(cons("path"))?,
                r,
            )
            .map_err(cons("path"))?;
            let hc: HCurve = Rc::new(Curve::Circle(circ));
            let me =
                MakeEdge::curve_vertices_params(&hc, &a.v, &b.v, 0.0, ang).map_err(cons("path"))?;
            Ok(me.edge().map_err(cons("path"))?.clone())
        }
        _ => Err(SweepError::Construction("a path of a screw".into())),
    }
}
