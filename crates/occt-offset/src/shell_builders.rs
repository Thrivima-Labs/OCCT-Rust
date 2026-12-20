//! Robust analytic solid-offset & thick-solid (shelling) builders for:
//! 1. General prismatic solids (arbitrary concave/convex polygons, holes,
//!    rounded corners with `t < R` and `t >= R`, multi-face openings),
//! 2. Axisymmetric / revolved solids (stepped shafts, cones, frustums,
//!    filleted cylinders, hemispheres),
//! 3. Convex planar polyhedra (exact 3D half-space plane clipping, handling
//!    degree > 3 vertices and collapsed chamfers),
//! 4. General mixed analytic solids via offset-surface enlargement +
//!    `occt-bop` general fuse & `BuilderSolid` cell extraction.

use std::collections::{HashMap, HashSet};
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::{Builder as BopBuilder, BuilderSolid, Cut, Fuse, ShapeKey};
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_check::analyzer::Analyzer as BRepCheckAnalyzer;
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{
    ConicalSurface, CylindricalSurface, GeomCurve, GeomSurface, Plane, SphericalSurface, Surface,
    ToroidalSurface,
};
use occt_gp::{precision, Ax1, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::revol::MakeRevol;
use occt_sewing::Sewing;
use occt_shapefix::edge::ShapeFixEdge;
use occt_topo::brep::tool as bt;
use occt_topo::{
    Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Shell, Solid, State, Vertex, Wire,
};

use crate::brep_offset;
use crate::enums::{JoinType, OffsetStatus};
use crate::error::OffsetError;
use crate::offset2d::{
    build_edge_to_faces_map, build_planar_face_from_loops, edge_to_prim, extract_ordered_edges,
    loop_signed_area, loops_intersect_or_touch, offset_ccw_loop, point_in_loop, OffsetInput,
    PlaneFrame, Prim, Pt,
};
use crate::shape_maps::reversed_clone;

// ===========================================================================
// Common helpers
// ===========================================================================

fn unwrap_surface(surf: &Surface) -> &Surface {
    match surf {
        Surface::RectangularTrimmed(rt) => unwrap_surface(rt.basis_surface().as_ref()),
        other => other,
    }
}

fn face_uv_bounds(f: &Face) -> (f64, f64, f64, f64) {
    let mut umin = f64::INFINITY;
    let mut umax = f64::NEG_INFINITY;
    let mut vmin = f64::INFINITY;
    let mut vmax = f64::NEG_INFINITY;
    let mut exp = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while exp.more() {
        if let Ok(e) = Edge::try_from(exp.current().clone()) {
            let (Some(c2d), t0, t1, _) = bt::curve_on_surface(&e, f) else {
                exp.next();
                continue;
            };
            for k in 0..=4 {
                let t = t0 + (t1 - t0) * (k as f64) / 4.0;
                if let Ok(uv) = c2d.value(t) {
                    umin = umin.min(uv.x());
                    umax = umax.max(uv.x());
                    vmin = vmin.min(uv.y());
                    vmax = vmax.max(uv.y());
                }
            }
        }
        exp.next();
    }
    if umin.is_finite() {
        (umin, umax, vmin, vmax)
    } else {
        (0.0, 1.0, 0.0, 1.0)
    }
}

pub(crate) fn face_outward_plane(f: &Face) -> Option<(Vec3, Pnt)> {
    let surf = bt::surface_transformed(f).ok().flatten()?;
    let Surface::Plane(pl) = unwrap_surface(surf.as_ref()) else {
        return None;
    };
    let mut n = Vec3::from_dir(pl.position().direction());
    if f.orientation() == Orientation::Reversed {
        n.reverse();
    }
    let _ = n.normalize();
    Some((n, *pl.position().location()))
}

pub(crate) fn is_valid_positive_solid(shape: &Shape, tol: f64) -> bool {
    if shape.is_null() {
        return false;
    }
    let Ok(gp) = brep_gprop::volume_properties(shape, false, false) else {
        return false;
    };
    if gp.mass() <= tol * tol * tol {
        return false;
    }
    BRepCheckAnalyzer::new(shape, true)
        .and_then(|chk| chk.is_valid_shape())
        .unwrap_or(false)
}

fn ensure_positive_solid(shape: Shape) -> Shape {
    if let Ok(gp) = brep_gprop::volume_properties(&shape, false, false) {
        if gp.mass() < 0.0 {
            return reversed_clone(&shape);
        }
    }
    shape
}

fn wrap_shell_as_solid(sewed: &Shape) -> std::result::Result<Shape, OffsetError> {
    let bb = Builder;
    let exp = Explorer::find(sewed, ShapeEnum::Shell);
    if exp.more() {
        let mut sh =
            Shell::try_from(exp.current().clone()).map_err(|_| OffsetError::UnknownError)?;
        let solid_tmp: Solid = bb.make_solid();
        let _ = bb.add(solid_tmp.as_shape(), sh.as_shape());
        if let Ok(gp) = brep_gprop::volume_properties(solid_tmp.as_shape(), false, false) {
            if gp.mass() < 0.0 {
                sh = Shell::try_from(reversed_clone(sh.as_shape()))
                    .map_err(|_| OffsetError::UnknownError)?;
                let solid: Solid = bb.make_solid();
                let _ = bb.add(solid.as_shape(), sh.as_shape());
                return Ok(solid.as_shape().clone());
            }
        }
        Ok(solid_tmp.as_shape().clone())
    } else {
        Ok(sewed.clone())
    }
}

// ===========================================================================
// 1. General Prismatic Solid Detection, Offsetting & Thick Solid
// ===========================================================================

pub(crate) struct PrismLoop {
    /// Primitives oriented CCW in `PrismInfo::frame`, each paired with its side `Face`.
    pub items: Vec<(Prim, Face)>,
}

pub(crate) struct PrismInfo {
    pub frame: PlaneFrame, // origin at z_min, zdir pointing toward z_max
    pub height: f64,
    pub bottom_face: Face,
    pub top_face: Face,
    pub outer: PrismLoop,
    pub holes: Vec<PrismLoop>,
}

pub(crate) fn detect_prism(shape: &Shape, tol: f64) -> Option<PrismInfo> {
    let mut faces: Vec<Face> = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() < 3 {
        return None;
    }

    // Collect candidate extrusion directions from unique planar face normals.
    let mut cand_dirs: Vec<Vec3> = Vec::new();
    for f in &faces {
        if let Some((n, _)) = face_outward_plane(f) {
            if !cand_dirs.iter().any(|d| d.dot(&n).abs() > 1.0 - 1e-6) {
                cand_dirs.push(n);
            }
        }
    }
    if cand_dirs.is_empty() {
        return None;
    }

    let z_tol = tol.max(1e-4);

    for raw_dir in cand_dirs {
        let mut dir = raw_dir;
        if dir.normalize().is_err() {
            continue;
        }
        let mut bottom_faces: Vec<(Face, f64)> = Vec::new();
        let mut top_faces: Vec<(Face, f64)> = Vec::new();
        let mut side_faces: Vec<Face> = Vec::new();
        let mut valid_dir = true;

        for f in &faces {
            let Ok(Some(surf)) = bt::surface_transformed(f) else {
                valid_dir = false;
                break;
            };
            match unwrap_surface(surf.as_ref()) {
                Surface::Plane(pl) => {
                    let mut n = Vec3::from_dir(pl.position().direction());
                    if f.orientation() == Orientation::Reversed {
                        n.reverse();
                    }
                    let _ = n.normalize();
                    let dot = n.dot(&dir);
                    if dot.abs() > 1.0 - 1e-6 {
                        let p = *pl.position().location();
                        let z = Vec3::from_points(&Pnt::default(), &p).dot(&dir);
                        if dot < 0.0 {
                            bottom_faces.push((f.clone(), z));
                        } else {
                            top_faces.push((f.clone(), z));
                        }
                    } else if dot.abs() < 1e-6 {
                        side_faces.push(f.clone());
                    } else {
                        valid_dir = false;
                        break;
                    }
                }
                Surface::Cylinder(cyl) => {
                    let cdir = Vec3::from_dir(cyl.position().direction());
                    if cdir.dot(&dir).abs() > 1.0 - 1e-6 {
                        side_faces.push(f.clone());
                    } else {
                        valid_dir = false;
                        break;
                    }
                }
                _ => {
                    valid_dir = false;
                    break;
                }
            }
        }

        if !valid_dir || bottom_faces.len() != 1 || top_faces.len() != 1 || side_faces.is_empty() {
            continue;
        }

        let (bot_f, z_bot) = (&bottom_faces[0].0, bottom_faces[0].1);
        let (top_f, z_top) = (&top_faces[0].0, top_faces[0].1);
        let (bottom_face, top_face, z_min, z_max, extrude_dir) = if z_top > z_bot + z_tol {
            (bot_f.clone(), top_f.clone(), z_bot, z_top, dir)
        } else if z_bot > z_top + z_tol {
            // Flip dir so z_min < z_max.
            let mut rdir = dir;
            rdir.reverse();
            (top_f.clone(), bot_f.clone(), -z_bot, -z_top, rdir)
        } else {
            continue;
        };

        // Verify every side face's vertices lie on z_min or z_max and span [z_min, z_max].
        let mut all_sides_span = true;
        for sf in &side_faces {
            let mut has_bot = false;
            let mut has_top = false;
            let mut exp_v = Explorer::find(sf.as_shape(), ShapeEnum::Vertex);
            while exp_v.more() {
                if let Ok(v) = Vertex::try_from(exp_v.current().clone()) {
                    let p = bt::pnt(&v);
                    let zv = Vec3::from_points(&Pnt::default(), &p).dot(&extrude_dir);
                    if (zv - z_min).abs() <= z_tol {
                        has_bot = true;
                    } else if (zv - z_max).abs() <= z_tol {
                        has_top = true;
                    } else {
                        all_sides_span = false;
                        break;
                    }
                }
                exp_v.next();
            }
            if !all_sides_span || !has_bot || !has_top {
                all_sides_span = false;
                break;
            }
        }
        if !all_sides_span {
            continue;
        }

        // Build PlaneFrame at z = z_min with zdir = extrude_dir.
        let Ok(zdir) = Dir::from_vec(extrude_dir) else {
            continue;
        };
        let origin = Pnt::default().translated(&extrude_dir.multiplied(z_min));
        let Some(frame) = PlaneFrame::from_origin_dir(origin, zdir) else {
            continue;
        };

        // Extract all wires from top_face and map each edge to its adjacent side face.
        let edge_faces = build_edge_to_faces_map(shape);
        let mut raw_loops: Vec<(f64, Vec<(Prim, Face)>)> = Vec::new();
        let mut ok_wires = true;

        let mut exp_w = Explorer::find(top_face.as_shape(), ShapeEnum::Wire);
        while exp_w.more() {
            let Ok(wire) = Wire::try_from(exp_w.current().clone()) else {
                ok_wires = false;
                break;
            };
            let ordered = extract_ordered_edges(&wire);
            if ordered.is_empty() {
                ok_wires = false;
                break;
            }
            let mut items: Vec<(Prim, Face)> = Vec::with_capacity(ordered.len());
            for (edge, p0, p1) in &ordered {
                let adj_side = edge_faces.get(&ShapeKey(edge.as_shape().clone())).and_then(|fs| {
                    fs.iter()
                        .find(|f| !f.is_same(top_face.as_shape()) && !f.is_same(bottom_face.as_shape()))
                        .cloned()
                });
                let Some(sf) = adj_side else {
                    ok_wires = false;
                    break;
                };
                let Some(prim) = edge_to_prim(edge, *p0, *p1, &frame, Some(&sf)) else {
                    ok_wires = false;
                    break;
                };
                items.push((prim, sf));
            }
            if !ok_wires || items.is_empty() {
                ok_wires = false;
                break;
            }
            let prims: Vec<Prim> = items.iter().map(|(p, _)| *p).collect();
            let area = loop_signed_area(&prims);
            if area.abs() <= tol * tol {
                ok_wires = false;
                break;
            }
            // Normalize to CCW in `frame`.
            if area < 0.0 {
                items.reverse();
                for (p, _) in &mut items {
                    *p = p.reversed();
                }
            }
            raw_loops.push((area.abs(), items));
            exp_w.next();
        }

        if !ok_wires || raw_loops.is_empty() {
            continue;
        }

        // Largest-area loop is the outer boundary; remaining loops are holes.
        raw_loops.sort_by(|a, b| {
            b.0.partial_cmp(&a.0)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        let outer = PrismLoop {
            items: raw_loops.remove(0).1,
        };
        let holes = raw_loops
            .into_iter()
            .map(|(_, items)| PrismLoop { items })
            .collect();

        return Some(PrismInfo {
            frame,
            height: z_max - z_min,
            bottom_face,
            top_face,
            outer,
            holes,
        });
    }

    None
}

/// Build a clean, Location-free, outward-oriented extruded `Solid` directly
/// from 2D CCW `outer` loop and CCW `holes` over `[z0, z1]` along `frame.zdir`,
/// with explicit analytic `Plane` / `Cylinder` faces, exact 2D pcurves, and
/// watertight `Sewing` -> `Solid`.
fn build_extruded_solid_analytic(
    outer: &[Prim],
    holes: &[Vec<Prim>],
    frame: &PlaneFrame,
    z0: f64,
    z1: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let dz = z1 - z0;
    if dz <= tol {
        return Err(OffsetError::UnknownError);
    }
    let edge_tol = precision::confusion();
    let zdir = frame.normal_dir().ok_or(OffsetError::UnknownError)?;
    let xdir = frame.x_dir().ok_or(OffsetError::UnknownError)?;
    let nzdir = zdir.reversed();
    let mut sewing = Sewing::new(tol.max(1e-6), true, true, false, false);
    let mut sfe = ShapeFixEdge::new();

    let add_face_with_pcurves = |sw: &mut Sewing, sfe: &mut ShapeFixEdge, f: &Face| {
        let mut exp_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while exp_e.more() {
            if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                let _ = sfe.fix_add_pcurve_face(&e, f, false, edge_tol);
                let _ = sfe.fix_same_parameter_face(&e, f, edge_tol);
            }
            exp_e.next();
        }
        let _ = sw.add(f.as_shape());
    };

    // 1. Top cap at z = z1 (outward normal = +zdir, outer CCW, holes CW).
    let top_face = build_planar_face_from_loops(outer, holes, frame, z1, edge_tol)
        .ok_or(OffsetError::UnknownError)?;
    add_face_with_pcurves(&mut sewing, &mut sfe, &top_face);

    // 2. Bottom cap at z = z0 (outward normal = -zdir).
    // Build in a flipped frame (xdir, -ydir, -zdir) so outer is CCW around -zdir!
    let bot_origin = frame.unproject(Pt::new(0.0, 0.0), z0);
    let bot_ax3 = Ax3::new(bot_origin, nzdir, xdir).map_err(|_| OffsetError::UnknownError)?;
    let bot_surf: Arc<Surface> = Arc::new(Surface::Plane(Plane::new(bot_ax3)));
    // In original frame (+zdir), CW around +zdir IS CCW around -zdir!
    let outer_cw = crate::offset2d::reverse_loop(outer);
    let bot_outer_w =
        crate::offset2d::build_wire_from_prims(&outer_cw, frame, z0, edge_tol)
            .ok_or(OffsetError::UnknownError)?;
    let mut mf_bot =
        MakeFace::surface_wire(&bot_surf, &bot_outer_w, true).map_err(|_| OffsetError::UnknownError)?;
    for h_ccw in holes {
        // CCW around +zdir IS CW around -zdir (proper hole orientation for bottom cap)!
        if let Some(hw) = crate::offset2d::build_wire_from_prims(h_ccw, frame, z0, edge_tol) {
            let _ = mf_bot.add(&hw);
        }
    }
    let bot_face = mf_bot
        .face_result()
        .map_err(|_| OffsetError::UnknownError)?
        .clone();
    add_face_with_pcurves(&mut sewing, &mut sfe, &bot_face);

    // 3. Side walls for outer loop (CCW) and every hole loop (reversed to CW so
    //    right-hand normal points INTO the hole = outward from solid!).
    let mut wall_loops: Vec<Vec<Prim>> = Vec::with_capacity(1 + holes.len());
    wall_loops.push(outer.to_vec());
    for h in holes {
        wall_loops.push(crate::offset2d::reverse_loop(h));
    }

    for lp in &wall_loops {
        for &prim in lp {
            match prim {
                Prim::Seg { p0, p1, dir } => {
                    let len = p0.dist(p1);
                    if len <= edge_tol {
                        continue;
                    }
                    // Outward normal is to the right of `dir` in `frame`: (dir.y, -dir.x).
                    let n2d = Pt::new(dir.y, -dir.x);
                    let n3 = frame
                        .xdir
                        .multiplied(n2d.x)
                        .added(&frame.ydir.multiplied(n2d.y));
                    let u3 = frame
                        .xdir
                        .multiplied(dir.x)
                        .added(&frame.ydir.multiplied(dir.y));
                    let n_dir = Dir::from_vec(n3).map_err(|_| OffsetError::UnknownError)?;
                    let u_dir = Dir::from_vec(u3).map_err(|_| OffsetError::UnknownError)?;
                    let orig3 = frame.unproject(p0, z0);
                    let ax3 = Ax3::new(orig3, n_dir, u_dir).map_err(|_| OffsetError::UnknownError)?;
                    // Check y_direction = n_dir x u_dir: in right-handed frame,
                    // n2d = (dir.y, -dir.x) => n3 x u3 = +frame.zdir!
                    let surf: Arc<Surface> = Arc::new(Surface::Plane(Plane::new(ax3)));
                    let v_sign = Vec3::from_dir(ax3.y_direction()).dot(&frame.zdir);
                    let (v0, v1) = if v_sign >= 0.0 {
                        (0.0, dz)
                    } else {
                        (-dz, 0.0)
                    };
                    let mf = MakeFace::surface_bounds(&surf, 0.0, len, v0, v1, edge_tol)
                        .map_err(|_| OffsetError::UnknownError)?;
                    let f = mf
                        .face_result()
                        .map_err(|_| OffsetError::UnknownError)?
                        .clone();
                    add_face_with_pcurves(&mut sewing, &mut sfe, &f);
                }
                Prim::Arc {
                    center,
                    radius,
                    a0,
                    sweep,
                } => {
                    if radius <= edge_tol || sweep.abs() * radius <= edge_tol {
                        continue;
                    }
                    let c3 = frame.unproject(center, z0);
                    let ax3 = Ax3::new(c3, zdir, xdir).map_err(|_| OffsetError::UnknownError)?;
                    let cyl =
                        CylindricalSurface::new(ax3, radius).map_err(|_| OffsetError::UnknownError)?;
                    let surf: Arc<Surface> = Arc::new(Surface::Cylinder(cyl));
                    let (u0, u1, reverse_face) = if sweep >= 0.0 {
                        // Convex arc: outward normal = +radial (Forward cylinder).
                        let ua = crate::offset2d::wrap_ccw_pos(a0);
                        (ua, ua + sweep, false)
                    } else {
                        // Concave arc or circular hole wall: outward normal = -radial (Reversed cylinder).
                        let ua = crate::offset2d::wrap_ccw_pos(a0 + sweep);
                        (ua, ua + sweep.abs(), true)
                    };
                    let mf = MakeFace::surface_bounds(&surf, u0, u1, 0.0, dz, edge_tol)
                        .map_err(|_| OffsetError::UnknownError)?;
                    let mut f = mf
                        .face_result()
                        .map_err(|_| OffsetError::UnknownError)?
                        .clone();
                    if reverse_face {
                        f = Face::try_from(reversed_clone(f.as_shape()))
                            .map_err(|_| OffsetError::UnknownError)?;
                    }
                    add_face_with_pcurves(&mut sewing, &mut sfe, &f);
                }
            }
        }
    }

    sewing.perform().map_err(|_| OffsetError::UnknownError)?;
    let solid = wrap_shell_as_solid(sewing.sewed_shape())?;
    Ok(solid)
}

/// Extrude `(outer_loops, hole_loops)` over `[z0, z1]` into one or more valid solids.
fn extrude_loops_to_solids(
    outer_loops: &[Vec<Prim>],
    hole_loops: &[Vec<Prim>],
    frame: &PlaneFrame,
    z0: f64,
    z1: f64,
    tol: f64,
) -> std::result::Result<Vec<Shape>, OffsetError> {
    let dz = z1 - z0;
    if dz <= tol {
        return Err(OffsetError::UnknownError);
    }
    let mut solids: Vec<Shape> = Vec::new();

    for outer in outer_loops {
        // Partition holes into clean (strictly inside outer, non-intersecting) vs intersecting.
        let mut clean_holes: Vec<Vec<Prim>> = Vec::new();
        let mut cut_holes: Vec<Vec<Prim>> = Vec::new();

        for (hi, h) in hole_loops.iter().enumerate() {
            if h.is_empty() {
                continue;
            }
            let touches_outer = loops_intersect_or_touch(outer, h, tol.max(1e-4));
            let touches_other_hole = hole_loops.iter().enumerate().any(|(hj, other)| {
                hi != hj && loops_intersect_or_touch(h, other, tol.max(1e-4))
            });
            let sample_pt = h[0].midpoint();
            let inside_outer = point_in_loop(sample_pt, outer);

            if !touches_outer && !touches_other_hole && inside_outer {
                clean_holes.push(h.clone());
            } else if touches_outer || inside_outer {
                cut_holes.push(h.clone());
            }
        }

        let mut part = build_extruded_solid_analytic(outer, &clean_holes, frame, z0, z1, tol)?;

        // Subtract any holes that merged with the outer wall or another hole via 3D Cut.
        for h in &cut_holes {
            let h_solid =
                build_extruded_solid_analytic(h, &[], frame, z0 - 1.0, z1 + 1.0, tol)?;
            let mut cut = Cut::new(part, h_solid);
            cut.build();
            if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                part = cut.shape().clone();
            } else {
                return Err(OffsetError::UnknownError);
            }
        }

        if let Ok(gp) = brep_gprop::volume_properties(&part, false, false) {
            if gp.mass() > tol * tol * tol {
                solids.push(part);
            }
        }
    }

    if solids.is_empty() {
        return Err(OffsetError::UnknownError);
    }
    Ok(solids)
}

fn build_prism_offset_loops(
    info: &PrismInfo,
    default_offset: f64,
    closing: &HashSet<ShapeKey>,
    face_offset: &HashMap<ShapeKey, f64>,
    closing_shift: f64,
    join: JoinType,
    tol: f64,
) -> (Vec<Vec<Prim>>, Vec<Vec<Prim>>) {
    let outer_inputs: Vec<OffsetInput> = info
        .outer
        .items
        .iter()
        .map(|(p, sf)| {
            let fk = ShapeKey(sf.as_shape().clone());
            if closing.contains(&fk) {
                OffsetInput {
                    prim: *p,
                    offset: closing_shift,
                    is_closing: true,
                }
            } else {
                let d = face_offset.get(&fk).copied().unwrap_or(default_offset);
                OffsetInput {
                    prim: *p,
                    offset: d,
                    is_closing: false,
                }
            }
        })
        .collect();

    let outer_loops = offset_ccw_loop(&outer_inputs, join, tol);

    let mut hole_loops: Vec<Vec<Prim>> = Vec::new();
    for hole in &info.holes {
        let all_closing = hole
            .items
            .iter()
            .all(|(_, sf)| closing.contains(&ShapeKey(sf.as_shape().clone())));
        if all_closing && closing_shift > tol {
            // Opening the entire hole wall removes the hole from the cavity.
            continue;
        }
        // For a CCW hole loop, solid material is OUTSIDE the loop:
        // offsetting along solid outward normal by `d` corresponds to loop offset `-d`.
        let hole_inputs: Vec<OffsetInput> = hole
            .items
            .iter()
            .map(|(p, sf)| {
                let fk = ShapeKey(sf.as_shape().clone());
                if closing.contains(&fk) {
                    OffsetInput {
                        prim: *p,
                        offset: -closing_shift,
                        is_closing: true,
                    }
                } else {
                    let d = face_offset.get(&fk).copied().unwrap_or(default_offset);
                    OffsetInput {
                        prim: *p,
                        offset: -d,
                        is_closing: false,
                    }
                }
            })
            .collect();
        let h_res = offset_ccw_loop(&hole_inputs, join, tol);
        hole_loops.extend(h_res);
    }

    (outer_loops, hole_loops)
}

/// Offset a prismatic solid (no closing faces).
pub(crate) fn offset_prism(
    info: &PrismInfo,
    offset: f64,
    face_offset: &HashMap<ShapeKey, f64>,
    join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    // Only use exact prismatic extrusion when vertical edges stay sharp (inward offset
    // or Intersection/Tangent join). Outward Arc join requires 3D edge/corner blends.
    if offset > 0.0 && matches!(join, JoinType::Arc) {
        return Err(OffsetError::UnknownError);
    }

    let bot_d = face_offset
        .get(&ShapeKey(info.bottom_face.as_shape().clone()))
        .copied()
        .unwrap_or(offset);
    let top_d = face_offset
        .get(&ShapeKey(info.top_face.as_shape().clone()))
        .copied()
        .unwrap_or(offset);
    let z0 = -bot_d;
    let z1 = info.height + top_d;
    if z1 - z0 <= tol {
        return Err(OffsetError::UnknownError);
    }

    let empty = HashSet::new();
    let (outer_loops, hole_loops) =
        build_prism_offset_loops(info, offset, &empty, face_offset, 0.0, join, tol);
    if outer_loops.is_empty() {
        return Err(OffsetError::UnknownError);
    }

    let solids = extrude_loops_to_solids(&outer_loops, &hole_loops, &info.frame, z0, z1, tol)?;
    if solids.len() == 1 {
        Ok(solids.into_iter().next().unwrap())
    } else {
        let bb = Builder;
        let comp = bb.make_compound();
        for s in solids {
            let _ = bb.add(comp.as_shape(), &s);
        }
        Ok(comp.as_shape().clone())
    }
}

/// Shell a prismatic solid with arbitrary closing faces, holes, rounded corners,
/// and self-intersecting concave corners.
pub(crate) fn thick_solid_prism(
    input: &Shape,
    info: &PrismInfo,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    face_offset: &HashMap<ShapeKey, f64>,
    join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let ext = offset.abs().max(1.0);
    let close_bot = closing.contains(&ShapeKey(info.bottom_face.as_shape().clone()));
    let close_top = closing.contains(&ShapeKey(info.top_face.as_shape().clone()));

    if offset < 0.0 {
        let t = -offset;
        let bot_d = face_offset
            .get(&ShapeKey(info.bottom_face.as_shape().clone()))
            .copied()
            .unwrap_or(offset);
        let top_d = face_offset
            .get(&ShapeKey(info.top_face.as_shape().clone()))
            .copied()
            .unwrap_or(offset);
        let unext_z0 = if close_bot { 0.0 } else { -bot_d };
        let unext_z1 = if close_top {
            info.height
        } else {
            info.height + top_d
        };
        if unext_z1 - unext_z0 <= tol {
            return Err(OffsetError::UnknownError);
        }
        let z0 = if close_bot { -ext } else { -bot_d };
        let z1 = if close_top {
            info.height + ext
        } else {
            info.height + top_d
        };
        if z1 - z0 <= tol {
            return Err(OffsetError::UnknownError);
        }
        let _ = t;

        let (outer_loops, hole_loops) =
            build_prism_offset_loops(info, offset, closing, face_offset, ext, join, tol);
        if outer_loops.is_empty() {
            return Err(OffsetError::UnknownError);
        }

        let cavities =
            extrude_loops_to_solids(&outer_loops, &hole_loops, &info.frame, z0, z1, tol)?;

        let run_cut_all = |base: &Shape| -> Option<Shape> {
            let mut res = base.clone();
            for cav in &cavities {
                let mut cut = Cut::new(res, cav.clone());
                cut.build();
                if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                    res = cut.shape().clone();
                } else {
                    return None;
                }
            }
            if is_valid_positive_solid(&res, tol) {
                Some(res)
            } else {
                None
            }
        };

        if let Some(res) = run_cut_all(input) {
            return Ok(res);
        }

        // Retry with a cleanly reconstructed analytic copy of the input prism
        // (avoids MakePrism missing-pcurve / reversed-side-face BOP quirks when
        // a cavity pierces through a side face).
        let orig_outer: Vec<Prim> = info.outer.items.iter().map(|(p, _)| *p).collect();
        let orig_holes: Vec<Vec<Prim>> = info
            .holes
            .iter()
            .map(|h| h.items.iter().map(|(p, _)| *p).collect())
            .collect();
        if let Ok(clean_in) =
            build_extruded_solid_analytic(&orig_outer, &orig_holes, &info.frame, 0.0, info.height, tol)
        {
            if let Some(res) = run_cut_all(&clean_in) {
                return Ok(res);
            }
        }
        Err(OffsetError::UnknownError)
    } else {
        // Outward thick solid: S_outer (expanded on kept faces, flush on closing faces)
        // cut by S_inner (original solid extended by +ext on closing faces).
        let bot_d = face_offset
            .get(&ShapeKey(info.bottom_face.as_shape().clone()))
            .copied()
            .unwrap_or(offset);
        let top_d = face_offset
            .get(&ShapeKey(info.top_face.as_shape().clone()))
            .copied()
            .unwrap_or(offset);
        let oz0 = if close_bot { 0.0 } else { -bot_d };
        let oz1 = if close_top {
            info.height
        } else {
            info.height + top_d
        };
        let iz0 = if close_bot { -ext } else { 0.0 };
        let iz1 = if close_top {
            info.height + ext
        } else {
            info.height
        };

        let (o_outer, o_holes) =
            build_prism_offset_loops(info, offset, closing, face_offset, 0.0, join, tol);
        if o_outer.is_empty() {
            return Err(OffsetError::UnknownError);
        }
        let outer_solids =
            extrude_loops_to_solids(&o_outer, &o_holes, &info.frame, oz0, oz1, tol)?;

        let (i_outer, i_holes) = build_prism_offset_loops(
            info,
            0.0,
            closing,
            &HashMap::new(),
            ext,
            JoinType::Intersection,
            tol,
        );
        if i_outer.is_empty() {
            return Err(OffsetError::UnknownError);
        }
        let inner_solids =
            extrude_loops_to_solids(&i_outer, &i_holes, &info.frame, iz0, iz1, tol)?;

        let mut outer_combined = outer_solids[0].clone();
        for s in outer_solids.into_iter().skip(1) {
            let mut fuse = Fuse::new(outer_combined.clone(), s);
            fuse.build();
            if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
                outer_combined = fuse.shape().clone();
            }
        }

        let mut res = outer_combined;
        for inn in inner_solids {
            let mut cut = Cut::new(res, inn);
            cut.build();
            if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                res = cut.shape().clone();
            } else {
                return Err(OffsetError::UnknownError);
            }
        }
        if is_valid_positive_solid(&res, tol) {
            Ok(res)
        } else {
            Err(OffsetError::UnknownError)
        }
    }
}

// ===========================================================================
// 2. Axisymmetric / Revolved Solid Detection, Offsetting & Thick Solid
// ===========================================================================

pub(crate) struct RevolvedInfo {
    pub axis: Ax1,
    /// Meridian plane frame: x = r (>= 0), y = z (along axis), zdir = theta normal.
    pub meridian_frame: PlaneFrame,
    /// Closed CCW meridian loop in (r, z). `face: None` marks a symmetry axis segment on `r = 0`.
    pub profile: Vec<(Prim, Option<Face>)>,
}

/// Detect a full-360° axisymmetric solid (stepped shaft, cone, frustum, filleted
/// cylinder, flanged cylinder, hemisphere) around a common revolution axis.
pub(crate) fn detect_revolved(shape: &Shape, tol: f64) -> Option<RevolvedInfo> {
    let mut faces: Vec<Face> = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() < 2 {
        return None;
    }

    // Find a candidate revolution axis from any Cylinder, Cone, or Torus face.
    let mut axis_opt: Option<(Pnt, Vec3)> = None;
    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        match unwrap_surface(surf.as_ref()) {
            Surface::Cylinder(c) => {
                axis_opt = Some((*c.location(), Vec3::from_dir(c.position().direction())));
                break;
            }
            Surface::Cone(c) => {
                axis_opt = Some((*c.location(), Vec3::from_dir(c.position().direction())));
                break;
            }
            Surface::Torus(t) => {
                axis_opt = Some((*t.location(), Vec3::from_dir(t.position().direction())));
                break;
            }
            _ => {}
        }
    }
    let (ax_loc, mut ax_dir) = axis_opt?;
    ax_dir.normalize().ok()?;
    let ax_dir_g = Dir::from_vec(ax_dir).ok()?;

    // Verify every face is coaxial/perpendicular to (ax_loc, ax_dir) and extract its (r, z) meridian.
    let pt_to_rz = |p: Pnt| -> (f64, f64) {
        let v = Vec3::from_points(&ax_loc, &p);
        let z = v.dot(&ax_dir);
        let radial = v.subtracted(&ax_dir.multiplied(z));
        (radial.magnitude(), z)
    };

    let on_axis = |p: Pnt| -> bool {
        let (r, _) = pt_to_rz(p);
        r <= tol.max(1e-5)
    };

    let mut raw_segs: Vec<(Prim, Face)> = Vec::new();
    let r_tol = tol.max(1e-4);

    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        // Gather (r, z) range from edges/vertices of this face.
        let mut r_min = f64::INFINITY;
        let mut r_max = f64::NEG_INFINITY;
        let mut z_min = f64::INFINITY;
        let mut z_max = f64::NEG_INFINITY;

        let mut exp_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        let mut has_edge = false;
        while exp_e.more() {
            if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                if !bt::degenerated(&e) {
                    if let Ok((Some(c), u0, u1)) = bt::curve_transformed(&e) {
                        for k in 0..=4 {
                            let u = u0 + (u1 - u0) * (k as f64) / 4.0;
                            if let Ok(p) = c.value(u) {
                                let (r, z) = pt_to_rz(p);
                                r_min = r_min.min(r);
                                r_max = r_max.max(r);
                                z_min = z_min.min(z);
                                z_max = z_max.max(z);
                                has_edge = true;
                            }
                        }
                    }
                }
            }
            exp_e.next();
        }
        if !has_edge {
            return None;
        }

        match unwrap_surface(surf.as_ref()) {
            Surface::Plane(pl) => {
                let n = Vec3::from_dir(pl.position().direction());
                if n.dot(&ax_dir).abs() < 1.0 - 1e-6 {
                    return None;
                }
                // Check circularity: for a full disk (1 circle edge), r_min of edges == r_max;
                // determine if the face contains the axis point (0, z) using face edges count.
                let z = Vec3::from_points(&ax_loc, pl.position().location()).dot(&ax_dir);
                let mut edge_radii: Vec<f64> = Vec::new();
                let mut exp_ew = Explorer::find(f.as_shape(), ShapeEnum::Edge);
                while exp_ew.more() {
                    if let Ok(e) = Edge::try_from(exp_ew.current().clone()) {
                        if !bt::degenerated(&e) {
                            if let Ok((Some(c), u0, u1)) = bt::curve_transformed(&e) {
                                let inner = match c.as_ref() {
                                    occt_geom::Curve::Trimmed(tc) => tc.basis_curve().as_ref(),
                                    other => other,
                                };
                                match inner {
                                    occt_geom::Curve::Circle(circ) => {
                                        if !on_axis(*circ.location())
                                            || Vec3::from_dir(circ.position().direction())
                                                .dot(&ax_dir)
                                                .abs()
                                                < 1.0 - 1e-6
                                        {
                                            return None;
                                        }
                                        if (u1 - u0).abs() < TAU - 1e-3 {
                                            return None; // Not a full 360 revolution.
                                        }
                                        edge_radii.push(circ.radius());
                                    }
                                    _ => return None,
                                }
                            }
                        }
                    }
                    exp_ew.next();
                }
                if edge_radii.is_empty() || edge_radii.len() > 2 {
                    return None;
                }
                edge_radii.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                let (ra, rb) = if edge_radii.len() == 1 {
                    (0.0, edge_radii[0])
                } else {
                    (edge_radii[0], edge_radii[1])
                };
                if rb - ra <= r_tol {
                    return None;
                }
                let p0 = Pt::new(ra, z);
                let p1 = Pt::new(rb, z);
                raw_segs.push((
                    Prim::Seg {
                        p0,
                        p1,
                        dir: Pt::new(1.0, 0.0),
                    },
                    f.clone(),
                ));
            }
            Surface::Cylinder(cyl) => {
                if !on_axis(*cyl.location())
                    || Vec3::from_dir(cyl.position().direction()).dot(&ax_dir).abs() < 1.0 - 1e-6
                {
                    return None;
                }
                if z_max - z_min <= r_tol {
                    return None;
                }
                let r = cyl.radius();
                let p0 = Pt::new(r, z_min);
                let p1 = Pt::new(r, z_max);
                raw_segs.push((
                    Prim::Seg {
                        p0,
                        p1,
                        dir: Pt::new(0.0, 1.0),
                    },
                    f.clone(),
                ));
            }
            Surface::Cone(cone) => {
                if !on_axis(*cone.location())
                    || Vec3::from_dir(cone.position().direction()).dot(&ax_dir).abs() < 1.0 - 1e-6
                {
                    return None;
                }
                if z_max - z_min <= r_tol {
                    return None;
                }
                // Compute exact radii at z_min and z_max from cone parameters.
                let c_dir = Vec3::from_dir(cone.position().direction());
                let sign = if c_dir.dot(&ax_dir) >= 0.0 { 1.0 } else { -1.0 };
                let z_ref = Vec3::from_points(&ax_loc, cone.location()).dot(&ax_dir);
                let r_at = |z: f64| -> f64 {
                    let v = (z - z_ref) * sign / cone.semi_angle().cos();
                    (cone.ref_radius() + v * cone.semi_angle().sin()).abs()
                };
                let p0 = Pt::new(r_at(z_min), z_min);
                let p1 = Pt::new(r_at(z_max), z_max);
                let d = p1.sub(p0);
                if d.len() <= r_tol {
                    return None;
                }
                raw_segs.push((
                    Prim::Seg {
                        p0,
                        p1,
                        dir: d.norm(),
                    },
                    f.clone(),
                ));
            }
            Surface::Torus(tor) => {
                if !on_axis(*tor.location())
                    || Vec3::from_dir(tor.position().direction()).dot(&ax_dir).abs() < 1.0 - 1e-6
                {
                    return None;
                }
                let zc = Vec3::from_points(&ax_loc, tor.location()).dot(&ax_dir);
                let center = Pt::new(tor.major_radius(), zc);
                let minor = tor.minor_radius();
                // Sample face midpoint in (r, z) to determine arc endpoints and sweep.
                let (u1, u2, v1, v2) = face_uv_bounds(f);
                let p_s = surf.value(u1, v1).ok()?;
                let p_m = surf.value(0.5 * (u1 + u2), 0.5 * (v1 + v2)).ok()?;
                let p_e = surf.value(u1, v2).ok()?;
                let (rs, zs) = pt_to_rz(p_s);
                let (rm, zm) = pt_to_rz(p_m);
                let (re, ze) = pt_to_rz(p_e);
                let a0 = Pt::new(rs, zs).sub(center).angle();
                let am = Pt::new(rm, zm).sub(center).angle();
                let a1 = Pt::new(re, ze).sub(center).angle();
                let d_mid = crate::offset2d::wrap_ccw_pos(am - a0);
                let d_end = crate::offset2d::wrap_ccw_pos(a1 - a0);
                let is_ccw = d_mid < d_end;
                let sweep = crate::offset2d::norm_signed_angle(a1 - a0, is_ccw);
                if sweep.abs() * minor <= r_tol {
                    return None;
                }
                raw_segs.push((
                    Prim::Arc {
                        center,
                        radius: minor,
                        a0,
                        sweep,
                    },
                    f.clone(),
                ));
            }
            Surface::Sphere(sph) => {
                if !on_axis(*sph.location()) {
                    return None;
                }
                let zc = Vec3::from_points(&ax_loc, sph.location()).dot(&ax_dir);
                let center = Pt::new(0.0, zc);
                let rad = sph.radius();
                let (u1, u2, v1, v2) = face_uv_bounds(f);
                let p_s = surf.value(u1, v1).ok()?;
                let p_m = surf.value(0.5 * (u1 + u2), 0.5 * (v1 + v2)).ok()?;
                let p_e = surf.value(u1, v2).ok()?;
                let (rs, zs) = pt_to_rz(p_s);
                let (rm, zm) = pt_to_rz(p_m);
                let (re, ze) = pt_to_rz(p_e);
                let a0 = Pt::new(rs, zs).sub(center).angle();
                let am = Pt::new(rm, zm).sub(center).angle();
                let a1 = Pt::new(re, ze).sub(center).angle();
                let d_mid = crate::offset2d::wrap_ccw_pos(am - a0);
                let d_end = crate::offset2d::wrap_ccw_pos(a1 - a0);
                let is_ccw = d_mid < d_end;
                let sweep = crate::offset2d::norm_signed_angle(a1 - a0, is_ccw);
                if sweep.abs() * rad <= r_tol {
                    return None;
                }
                raw_segs.push((
                    Prim::Arc {
                        center,
                        radius: rad,
                        a0,
                        sweep,
                    },
                    f.clone(),
                ));
            }
            _ => return None,
        }
    }

    if raw_segs.is_empty() {
        return None;
    }

    // Chain segments in (r, z) into an open or closed chain; if open endpoints lie on r = 0,
    // close with a symmetry axis segment along r = 0!
    let mut chain: Vec<(Prim, Option<Face>)> = Vec::with_capacity(raw_segs.len() + 1);
    let mut used = vec![false; raw_segs.len()];

    // Start from an endpoint on r = 0 if one exists, else index 0.
    let start_idx = raw_segs
        .iter()
        .position(|(p, _)| p.start().x <= r_tol || p.end().x <= r_tol)
        .unwrap_or(0);
    used[start_idx] = true;
    let (mut first_p, first_f) = raw_segs[start_idx].clone();
    if first_p.end().x <= r_tol && first_p.start().x > r_tol {
        first_p = first_p.reversed();
    }
    let chain_start = first_p.start();
    let mut cur_end = first_p.end();
    chain.push((first_p, Some(first_f)));

    for _ in 1..raw_segs.len() {
        let mut best = None;
        let mut best_d = f64::INFINITY;
        let mut flip = false;
        for (i, (p, _)) in raw_segs.iter().enumerate() {
            if used[i] {
                continue;
            }
            let d0 = cur_end.dist(p.start());
            if d0 < best_d {
                best_d = d0;
                best = Some(i);
                flip = false;
            }
            let d1 = cur_end.dist(p.end());
            if d1 < best_d {
                best_d = d1;
                best = Some(i);
                flip = true;
            }
        }
        let idx = best?;
        if best_d > r_tol * 5.0 {
            return None;
        }
        used[idx] = true;
        let (mut p, f) = raw_segs[idx].clone();
        if flip {
            p = p.reversed();
        }
        cur_end = p.end();
        chain.push((p, Some(f)));
    }

    if cur_end.dist(chain_start) > r_tol * 5.0 {
        // Must close along symmetry axis r = 0.
        if cur_end.x <= r_tol && chain_start.x <= r_tol {
            let p0 = Pt::new(0.0, cur_end.y);
            let p1 = Pt::new(0.0, chain_start.y);
            let d = p1.sub(p0);
            if d.len() <= r_tol {
                return None;
            }
            chain.push((
                Prim::Seg {
                    p0,
                    p1,
                    dir: d.norm(),
                },
                None, // symmetry axis
            ));
        } else {
            return None;
        }
    }

    // Normalize chain to CCW in (r, z).
    let prims: Vec<Prim> = chain.iter().map(|(p, _)| *p).collect();
    let area = loop_signed_area(&prims);
    if area.abs() <= tol * tol {
        return None;
    }
    if area < 0.0 {
        chain.reverse();
        for (p, _) in &mut chain {
            *p = p.reversed();
        }
    }

    // Build meridian 3D plane frame: x = radial direction, y = axis direction, z = x cross y.
    let base_ax3 = Ax3::from_pnt_dir(ax_loc, ax_dir_g);
    let r_dir = Vec3::from_dir(base_ax3.x_direction());
    let z_vec = ax_dir;
    let normal_vec = r_dir.crossed(&z_vec);
    let meridian_frame = PlaneFrame {
        origin: ax_loc,
        xdir: r_dir,
        ydir: z_vec,
        zdir: normal_vec,
    };

    Some(RevolvedInfo {
        axis: Ax1::new(ax_loc, ax_dir_g),
        meridian_frame,
        profile: chain,
    })
}

/// Clip a 2D CCW loop to the half-plane `r = x >= 0.0` (so revolved profile never crosses axis).
fn clip_loop_to_r_nonneg(prims: &[Prim], tol: f64) -> Option<Vec<Prim>> {
    // Fast path: all points already have x >= -tol.
    let all_nonneg = prims
        .iter()
        .all(|p| p.start().x >= -tol && p.end().x >= -tol && p.midpoint().x >= -tol);
    if all_nonneg {
        let mut fixed = Vec::with_capacity(prims.len());
        for &p in prims {
            match p {
                Prim::Seg { mut p0, mut p1, dir } => {
                    if p0.x.abs() <= tol {
                        p0.x = 0.0;
                    }
                    if p1.x.abs() <= tol {
                        p1.x = 0.0;
                    }
                    fixed.push(Prim::Seg { p0, p1, dir });
                }
                other => fixed.push(other),
            }
        }
        return Some(fixed);
    }

    // Sutherland-Hodgman clip against x >= 0 for polygonal profiles.
    if prims.iter().all(|p| matches!(p, Prim::Seg { .. })) {
        let mut poly: Vec<Pt> = prims.iter().map(|p| p.start()).collect();
        let mut out: Vec<Pt> = Vec::new();
        let n = poly.len();
        for i in 0..n {
            let a = poly[i];
            let b = poly[(i + 1) % n];
            let a_in = a.x >= -tol;
            let b_in = b.x >= -tol;
            if a_in && b_in {
                out.push(Pt::new(b.x.max(0.0), b.y));
            } else if a_in && !b_in {
                let t = a.x / (a.x - b.x);
                out.push(Pt::new(0.0, a.y + t * (b.y - a.y)));
            } else if !a_in && b_in {
                let t = a.x / (a.x - b.x);
                out.push(Pt::new(0.0, a.y + t * (b.y - a.y)));
                out.push(Pt::new(b.x.max(0.0), b.y));
            }
        }
        poly = out;
        if poly.len() < 3 {
            return None;
        }
        let mut res = Vec::new();
        for i in 0..poly.len() {
            let a = poly[i];
            let b = poly[(i + 1) % poly.len()];
            let d = b.sub(a);
            if d.len() > tol {
                res.push(Prim::Seg {
                    p0: a,
                    p1: b,
                    dir: d.norm(),
                });
            }
        }
        if res.len() >= 3 && loop_signed_area(&res) > tol * tol {
            return Some(res);
        }
        return None;
    }

    None
}

fn revolve_meridian_loops(
    loops: &[Vec<Prim>],
    info: &RevolvedInfo,
    tol: f64,
) -> std::result::Result<Vec<Shape>, OffsetError> {
    let mut solids = Vec::new();
    for lp in loops {
        let Some(clipped) = clip_loop_to_r_nonneg(lp, tol) else {
            continue;
        };
        let face = build_planar_face_from_loops(&clipped, &[], &info.meridian_frame, 0.0, tol)
            .ok_or(OffsetError::UnknownError)?;
        let rev = MakeRevol::new(face.as_shape(), &info.axis, TAU, false)
            .map_err(|_| OffsetError::UnknownError)?;
        let s = ensure_positive_solid(rev.shape().clone());
        if let Ok(gp) = brep_gprop::volume_properties(&s, false, false) {
            if gp.mass() > tol * tol * tol {
                solids.push(s);
            }
        }
    }
    if solids.is_empty() {
        return Err(OffsetError::UnknownError);
    }
    Ok(solids)
}

fn build_revolved_offset_loops(
    info: &RevolvedInfo,
    default_offset: f64,
    closing: &HashSet<ShapeKey>,
    face_offset: &HashMap<ShapeKey, f64>,
    closing_shift: f64,
    join: JoinType,
    tol: f64,
) -> Vec<Vec<Prim>> {
    let inputs: Vec<OffsetInput> = info
        .profile
        .iter()
        .map(|(p, f_opt)| match f_opt {
            None => OffsetInput {
                prim: *p,
                offset: 0.0,
                is_closing: true, // symmetry axis pinned at r = 0
            },
            Some(f) => {
                let fk = ShapeKey(f.as_shape().clone());
                if closing.contains(&fk) {
                    OffsetInput {
                        prim: *p,
                        offset: closing_shift,
                        is_closing: true,
                    }
                } else {
                    let d = face_offset.get(&fk).copied().unwrap_or(default_offset);
                    OffsetInput {
                        prim: *p,
                        offset: d,
                        is_closing: false,
                    }
                }
            }
        })
        .collect();
    offset_ccw_loop(&inputs, join, tol)
}

pub(crate) fn offset_revolved(
    info: &RevolvedInfo,
    offset: f64,
    face_offset: &HashMap<ShapeKey, f64>,
    join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let empty = HashSet::new();
    let loops = build_revolved_offset_loops(info, offset, &empty, face_offset, 0.0, join, tol);
    let solids = revolve_meridian_loops(&loops, info, tol)?;
    Ok(solids.into_iter().next().unwrap())
}

pub(crate) fn thick_solid_revolved(
    input: &Shape,
    info: &RevolvedInfo,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    face_offset: &HashMap<ShapeKey, f64>,
    join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let ext = offset.abs().max(1.0);
    if offset < 0.0 {
        let loops =
            build_revolved_offset_loops(info, offset, closing, face_offset, ext, join, tol);
        let cavities = revolve_meridian_loops(&loops, info, tol)?;
        let mut res = input.clone();
        for cav in cavities {
            let mut cut = Cut::new(res, cav);
            cut.build();
            if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                res = cut.shape().clone();
            } else {
                return Err(OffsetError::UnknownError);
            }
        }
        if is_valid_positive_solid(&res, tol) {
            Ok(res)
        } else {
            Err(OffsetError::UnknownError)
        }
    } else {
        let o_loops =
            build_revolved_offset_loops(info, offset, closing, face_offset, 0.0, join, tol);
        let outer_solids = revolve_meridian_loops(&o_loops, info, tol)?;
        let i_loops = build_revolved_offset_loops(
            info,
            0.0,
            closing,
            &HashMap::new(),
            ext,
            JoinType::Intersection,
            tol,
        );
        let inner_solids = revolve_meridian_loops(&i_loops, info, tol)?;

        let mut res = outer_solids[0].clone();
        for inn in inner_solids {
            let mut cut = Cut::new(res, inn);
            cut.build();
            if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                res = cut.shape().clone();
            } else {
                return Err(OffsetError::UnknownError);
            }
        }
        if is_valid_positive_solid(&res, tol) {
            Ok(res)
        } else {
            Err(OffsetError::UnknownError)
        }
    }
}

// ===========================================================================
// 3. Convex Planar Polyhedron via Exact 3D Half-Space Clipping
// ===========================================================================

pub(crate) fn is_convex_polyhedron(shape: &Shape, tol: f64) -> bool {
    let mut planes: Vec<(Vec3, f64)> = Vec::new();
    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        let Ok(f) = Face::try_from(exp_f.current().clone()) else {
            return false;
        };
        let Some((n, p)) = face_outward_plane(&f) else {
            return false;
        };
        let d = n.x() * p.x() + n.y() * p.y() + n.z() * p.z();
        planes.push((n, d));
        exp_f.next();
    }
    if planes.len() < 4 {
        return false;
    }

    let check_tol = tol.max(1e-4);
    let mut exp_v = Explorer::find(shape, ShapeEnum::Vertex);
    while exp_v.more() {
        if let Ok(v) = Vertex::try_from(exp_v.current().clone()) {
            let p = bt::pnt(&v);
            for &(n, d) in &planes {
                let s = n.x() * p.x() + n.y() * p.y() + n.z() * p.z() - d;
                if s > check_tol {
                    return false;
                }
            }
        }
        exp_v.next();
    }
    true
}

/// Exact 3D half-space intersection of shifted planar faces of a convex polyhedron.
pub(crate) fn offset_convex_polyhedron(
    shape: &Shape,
    default_offset: f64,
    closing: &HashSet<ShapeKey>,
    face_offset: &HashMap<ShapeKey, f64>,
    closing_extend: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let mut halfspaces: Vec<(Vec3, f64)> = Vec::new();
    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        let f = Face::try_from(exp_f.current().clone()).map_err(|_| OffsetError::UnknownError)?;
        let (n, p) = face_outward_plane(&f).ok_or(OffsetError::UnknownError)?;
        let fk = ShapeKey(f.as_shape().clone());
        let shift = if closing.contains(&fk) {
            closing_extend
        } else {
            face_offset.get(&fk).copied().unwrap_or(default_offset)
        };
        let d = n.x() * p.x() + n.y() * p.y() + n.z() * p.z() + shift;
        halfspaces.push((n, d));
        exp_f.next();
    }
    if halfspaces.len() < 4 {
        return Err(OffsetError::UnknownError);
    }

    // Start from an initial bounding box expanded safely around `shape`.
    let mut bbox = BndBox::new();
    let _ = brep_bnd_lib::add(shape, &mut bbox, false);
    let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().map_err(|_| OffsetError::UnknownError)?;
    let pad = (xmax - xmin)
        .max(ymax - ymin)
        .max(zmax - zmin)
        .max(default_offset.abs())
        .max(closing_extend.abs())
        * 2.0
        + 10.0;
    let bx0 = xmin - pad;
    let by0 = ymin - pad;
    let bz0 = zmin - pad;
    let bx1 = xmax + pad;
    let by1 = ymax + pad;
    let bz1 = zmax + pad;

    let p000 = Pnt::new(bx0, by0, bz0);
    let p100 = Pnt::new(bx1, by0, bz0);
    let p110 = Pnt::new(bx1, by1, bz0);
    let p010 = Pnt::new(bx0, by1, bz0);
    let p001 = Pnt::new(bx0, by0, bz1);
    let p101 = Pnt::new(bx1, by0, bz1);
    let p111 = Pnt::new(bx1, by1, bz1);
    let p011 = Pnt::new(bx0, by1, bz1);

    // Each polygon face has outward normal `n` and vertices ordered CCW around `n`.
    let mut polys: Vec<(Vec3, f64, Vec<Pnt>)> = vec![
        (Vec3::new(0.0, 0.0, -1.0), -bz0, vec![p000, p010, p110, p100]),
        (Vec3::new(0.0, 0.0, 1.0), bz1, vec![p001, p101, p111, p011]),
        (Vec3::new(0.0, -1.0, 0.0), -by0, vec![p000, p100, p101, p001]),
        (Vec3::new(0.0, 1.0, 0.0), by1, vec![p010, p011, p111, p110]),
        (Vec3::new(-1.0, 0.0, 0.0), -bx0, vec![p000, p001, p011, p010]),
        (Vec3::new(1.0, 0.0, 0.0), bx1, vec![p100, p110, p111, p101]),
    ];

    let clip_tol = tol.max(1e-7);

    // Clip polyhedron sequentially by each half-space n · p <= d.
    for &(cn, cd) in &halfspaces {
        let mut next_polys: Vec<(Vec3, f64, Vec<Pnt>)> = Vec::with_capacity(polys.len() + 1);
        let mut cap_pts: Vec<Pnt> = Vec::new();

        for (pn, pd, verts) in polys {
            let mut out: Vec<Pnt> = Vec::with_capacity(verts.len() + 1);
            let m = verts.len();
            for i in 0..m {
                let a = verts[i];
                let b = verts[(i + 1) % m];
                let da = cn.x() * a.x() + cn.y() * a.y() + cn.z() * a.z() - cd;
                let db = cn.x() * b.x() + cn.y() * b.y() + cn.z() * b.z() - cd;
                let a_in = da <= clip_tol;
                let b_in = db <= clip_tol;

                if a_in {
                    if out.last().is_none_or(|p| p.distance(&a) > clip_tol) {
                        out.push(a);
                    }
                    if da.abs() <= clip_tol {
                        cap_pts.push(a);
                    }
                }
                if (a_in && !b_in) || (!a_in && b_in) {
                    let denom = da - db;
                    if denom.abs() > 1e-14 {
                        let t = (da / denom).clamp(0.0, 1.0);
                        let ip = Pnt::new(
                            a.x() + t * (b.x() - a.x()),
                            a.y() + t * (b.y() - a.y()),
                            a.z() + t * (b.z() - a.z()),
                        );
                        if out.last().is_none_or(|p| p.distance(&ip) > clip_tol) {
                            out.push(ip);
                        }
                        cap_pts.push(ip);
                    }
                }
            }
            if out.len() >= 2 && out.first().unwrap().distance(out.last().unwrap()) <= clip_tol {
                out.pop();
            }
            if out.len() >= 3 {
                next_polys.push((pn, pd, out));
            }
        }

        // Deduplicate cap_pts and order CCW around `cn` to form the new cap face.
        let mut uniq_cap: Vec<Pnt> = Vec::new();
        for p in cap_pts {
            if !uniq_cap.iter().any(|q| q.distance(&p) <= clip_tol * 5.0) {
                uniq_cap.push(p);
            }
        }
        if uniq_cap.len() >= 3 {
            let n_dir = Dir::from_vec(cn).map_err(|_| OffsetError::UnknownError)?;
            let mut cx = 0.0;
            let mut cy = 0.0;
            let mut cz = 0.0;
            for p in &uniq_cap {
                cx += p.x();
                cy += p.y();
                cz += p.z();
            }
            let inv = 1.0 / (uniq_cap.len() as f64);
            let centroid = Pnt::new(cx * inv, cy * inv, cz * inv);
            let frame =
                PlaneFrame::from_origin_dir(centroid, n_dir).ok_or(OffsetError::UnknownError)?;
            uniq_cap.sort_by(|a, b| {
                let pa = frame.project(*a);
                let pb = frame.project(*b);
                pa.angle()
                    .partial_cmp(&pb.angle())
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            next_polys.push((cn, cd, uniq_cap));
        }

        polys = next_polys;
        if polys.len() < 4 {
            return Err(OffsetError::UnknownError);
        }
    }

    // Build BRep solid from clipped faces via shared vertices + Sewing.
    let bb = Builder;
    let merge_tol = tol.max(1e-5);
    let mut shared_verts: Vec<(Pnt, Vertex)> = Vec::new();
    let mut get_vert = |p: Pnt| -> Vertex {
        for (sp, sv) in &shared_verts {
            if sp.distance(&p) <= merge_tol {
                return sv.clone();
            }
        }
        let v = bb.make_vertex(&p, tol);
        shared_verts.push((p, v.clone()));
        v
    };

    let mut sewing = Sewing::new(tol.max(1e-5), true, true, false, false);
    let mut sfe = ShapeFixEdge::new();

    for (n, d, verts) in &polys {
        if verts.len() < 3 {
            continue;
        }
        let Ok(n_dir) = Dir::from_vec(*n) else {
            continue;
        };
        let p_on = Pnt::new(n.x() * d, n.y() * d, n.z() * d);
        let surf: Arc<Surface> = Arc::new(Surface::Plane(Plane::from_pnt_dir(p_on, n_dir)));
        let wire = bb.make_wire();
        let m = verts.len();
        let mut edge_cnt = 0usize;
        for i in 0..m {
            let v1 = get_vert(verts[i]);
            let v2 = get_vert(verts[(i + 1) % m]);
            if v1.is_same(v2.as_shape()) {
                continue;
            }
            let Ok(me) = MakeEdge::from_vertices(&v1, &v2) else {
                continue;
            };
            if let Ok(e) = me.edge() {
                let _ = bb.add(wire.as_shape(), e.as_shape());
                edge_cnt += 1;
            }
        }
        if edge_cnt < 3 {
            continue;
        }
        let ws = wire.as_shape().clone();
        ws.set_closed(true);
        let face = bb.make_face(Some(Arc::clone(&surf)), tol);
        let _ = bb.add(face.as_shape(), &ws);
        let mut exp_e = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while exp_e.more() {
            if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                let _ = sfe.fix_add_pcurve_face(&e, &face, false, tol);
                let _ = sfe.fix_same_parameter_face(&e, &face, tol);
            }
            exp_e.next();
        }
        let _ = sewing.add(face.as_shape());
    }

    sewing.perform().map_err(|_| OffsetError::UnknownError)?;
    let solid = wrap_shell_as_solid(sewing.sewed_shape())?;
    if is_valid_positive_solid(&solid, tol) {
        Ok(solid)
    } else {
        Err(OffsetError::UnknownError)
    }
}

// ===========================================================================
// 4. General Mixed Analytic Solid Fallback (Offset Surfaces + BOP BuilderSolid)
// ===========================================================================

/// Build an enlarged face on `off_surf` covering `bbox` expanded by `pad`.
fn make_enlarged_offset_face(
    off_surf: &Arc<Surface>,
    bbox: &BndBox,
    pad: f64,
    tol: f64,
) -> Option<Face> {
    let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().ok()?;
    let diag = ((xmax - xmin).powi(2) + (ymax - ymin).powi(2) + (zmax - zmin).powi(2)).sqrt();
    let span = diag + pad * 2.0 + 10.0;
    let center = Pnt::new(0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.5 * (zmin + zmax));

    match unwrap_surface(off_surf.as_ref()) {
        Surface::Plane(pl) => {
            let ax = pl.position();
            let v = Vec3::from_points(ax.location(), &center);
            let uc = v.dot(&Vec3::from_dir(ax.x_direction()));
            let vc = v.dot(&Vec3::from_dir(ax.y_direction()));
            let half = span;
            MakeFace::surface_bounds(off_surf, uc - half, uc + half, vc - half, vc + half, tol)
                .ok()?
                .face_result()
                .ok()
                .cloned()
        }
        Surface::Cylinder(cyl) => {
            let ax = cyl.position();
            let v = Vec3::from_points(ax.location(), &center);
            let vc = v.dot(&Vec3::from_dir(ax.direction()));
            MakeFace::surface_bounds(off_surf, 0.0, TAU, vc - span, vc + span, tol)
                .ok()?
                .face_result()
                .ok()
                .cloned()
        }
        Surface::Cone(cone) => {
            let ax = cone.position();
            let v = Vec3::from_points(ax.location(), &center);
            let vc = v.dot(&Vec3::from_dir(ax.direction())) / cone.semi_angle().cos();
            let v_apex = -cone.ref_radius() / cone.semi_angle().sin();
            let (mut v0, mut v1) = (vc - span, vc + span);
            if cone.semi_angle().sin().abs() > 1e-9 {
                if v_apex > v0 && v_apex < v1 {
                    if vc >= v_apex {
                        v0 = v_apex + tol * 10.0;
                    } else {
                        v1 = v_apex - tol * 10.0;
                    }
                }
            }
            MakeFace::surface_bounds(off_surf, 0.0, TAU, v0, v1, tol)
                .ok()?
                .face_result()
                .ok()
                .cloned()
        }
        Surface::Sphere(_) => {
            MakeFace::surface_bounds(off_surf, 0.0, TAU, -FRAC_PI_2, FRAC_PI_2, tol)
                .ok()?
                .face_result()
                .ok()
                .cloned()
        }
        Surface::Torus(_) => MakeFace::surface_bounds(off_surf, 0.0, TAU, 0.0, TAU, tol)
            .ok()?
            .face_result()
            .ok()
            .cloned(),
        _ => None,
    }
}

/// Compute signed distance of point `p` outside an analytic surface (positive = outward).
fn signed_dist_analytic_face(p: Pnt, orig_face: &Face) -> Option<f64> {
    let surf = bt::surface_transformed(orig_face).ok().flatten()?;
    let sign = if orig_face.orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    let d = match unwrap_surface(surf.as_ref()) {
        Surface::Plane(pl) => {
            let n = Vec3::from_dir(pl.position().direction());
            Vec3::from_points(pl.position().location(), &p).dot(&n)
        }
        Surface::Cylinder(cyl) => {
            let v = Vec3::from_points(cyl.location(), &p);
            let ax = Vec3::from_dir(cyl.position().direction());
            let radial = v.subtracted(&ax.multiplied(v.dot(&ax)));
            radial.magnitude() - cyl.radius()
        }
        Surface::Sphere(sph) => p.distance(sph.location()) - sph.radius(),
        Surface::Cone(cone) => {
            let v = Vec3::from_points(cone.location(), &p);
            let ax = Vec3::from_dir(cone.position().direction());
            let z = v.dot(&ax);
            let r = v.subtracted(&ax.multiplied(z)).magnitude();
            let a = cone.semi_angle();
            (r - cone.ref_radius()) * a.cos() - z * a.sin()
        }
        Surface::Torus(tor) => {
            let v = Vec3::from_points(tor.location(), &p);
            let ax = Vec3::from_dir(tor.position().direction());
            let z = v.dot(&ax);
            let r = v.subtracted(&ax.multiplied(z)).magnitude();
            let dr = r - tor.major_radius();
            (dr * dr + z * z).sqrt() - tor.minor_radius()
        }
        _ => return None,
    };
    Some(d * sign)
}

/// Find a sample point strictly inside a candidate solid cell.
fn interior_point_of_solid(solid: &Shape, tol: f64) -> Option<Pnt> {
    let mut bbox = BndBox::new();
    let _ = brep_bnd_lib::add(solid, &mut bbox, false);
    let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().ok()?;
    let mut clf = SolidClassifier::new(solid).ok()?;

    // Try bounding box center first.
    let mid = Pnt::new(0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.5 * (zmin + zmax));
    if clf.perform(&mid, tol).is_ok() && clf.state() == State::In {
        return Some(mid);
    }

    // Try stepping slightly inward from the center of each face.
    let mut exp_f = Explorer::find(solid, ShapeEnum::Face);
    while exp_f.more() {
        if let Ok(f) = Face::try_from(exp_f.current().clone()) {
            if let Ok(Some(surf)) = bt::surface_transformed(&f) {
                let (u1, u2, v1, v2) = face_uv_bounds(&f);
                let um = 0.5 * (u1 + u2);
                let vm = 0.5 * (v1 + v2);
                if let Ok(d1) = surf.d1(um, vm) {
                    let mut n = d1.d1u.crossed(&d1.d1v);
                    if n.normalize().is_ok() {
                        if f.orientation() == Orientation::Reversed {
                            n.reverse();
                        }
                        let step = ((xmax - xmin).min(ymax - ymin).min(zmax - zmin) * 0.05)
                            .clamp(tol * 10.0, 0.5);
                        let cand = d1.p.translated(&n.multiplied(-step));
                        if clf.perform(&cand, tol).is_ok() && clf.state() == State::In {
                            return Some(cand);
                        }
                    }
                }
            }
        }
        exp_f.next();
    }
    None
}

/// Build an offset solid from arbitrary analytic faces using `occt-bop` General Fuse
/// (`Builder`) + `BuilderSolid` cell extraction, automatically dropping faces whose
/// offset surface degenerates (`R <= t`).
pub(crate) fn offset_general_bop(
    shape: &Shape,
    default_offset: f64,
    closing: &HashSet<ShapeKey>,
    face_offset: &HashMap<ShapeKey, f64>,
    closing_extend: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let mut bbox = BndBox::new();
    let _ = brep_bnd_lib::add(shape, &mut bbox, false);
    let pad = default_offset.abs().max(closing_extend.abs()).max(1.0);

    let mut orig_faces: Vec<(Face, f64, bool)> = Vec::new();
    let mut enlarged_faces: Vec<Shape> = Vec::new();

    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        let f = Face::try_from(exp_f.current().clone()).map_err(|_| OffsetError::UnknownError)?;
        let surf = bt::surface_transformed(&f)
            .ok()
            .flatten()
            .ok_or(OffsetError::UnknownError)?;
        let fk = ShapeKey(f.as_shape().clone());
        let is_close = closing.contains(&fk);
        let shift = if is_close {
            closing_extend
        } else {
            face_offset.get(&fk).copied().unwrap_or(default_offset)
        };
        orig_faces.push((f.clone(), shift, is_close));

        let mult = if f.orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let Ok((off_surf, status)) = brep_offset::surface(&surf, mult * shift, false) else {
            exp_f.next();
            continue;
        };
        if matches!(status, OffsetStatus::Degenerated | OffsetStatus::Reversed) {
            // Fillet / curved face collapsed (e.g. R <= t): drop it so neighbors intersect cleanly!
            exp_f.next();
            continue;
        }
        if let Some(ef) = make_enlarged_offset_face(&off_surf, &bbox, pad, tol) {
            enlarged_faces.push(ef.as_shape().clone());
        }
        exp_f.next();
    }

    if enlarged_faces.len() < 4 {
        return Err(OffsetError::UnknownError);
    }

    // Intersect and split all enlarged offset faces against each other via BOP General Fuse.
    let mut gf = BopBuilder::new();
    for ef in enlarged_faces {
        gf.add_argument(ef);
    }
    gf.perform();
    if gf.has_errors() {
        return Err(OffsetError::UnknownError);
    }
    let fused = gf.shape();
    if fused.is_null() {
        return Err(OffsetError::UnknownError);
    }

    let mut split_faces: Vec<Shape> = Vec::new();
    let mut exp_sf = Explorer::find(fused, ShapeEnum::Face);
    while exp_sf.more() {
        split_faces.push(exp_sf.current().clone());
        exp_sf.next();
    }
    if split_faces.len() < 4 {
        return Err(OffsetError::UnknownError);
    }

    // Build closed 3D solid cells from the split faces.
    let mut bs = BuilderSolid::new();
    bs.set_shapes(split_faces);
    bs.perform();
    if bs.has_errors() || bs.areas().is_empty() {
        return Err(OffsetError::UnknownError);
    }

    // Select solid cells that satisfy every half-space constraint (d_signed <= shift + tol).
    let check_tol = tol.max(1e-3);
    let mut kept_cells: Vec<Shape> = Vec::new();
    for cell in bs.areas() {
        let cell_pos = ensure_positive_solid(cell.clone());
        let Ok(gp) = brep_gprop::volume_properties(&cell_pos, false, false) else {
            continue;
        };
        if gp.mass() <= tol * tol * tol {
            continue;
        }
        let Some(sample) = interior_point_of_solid(&cell_pos, tol) else {
            continue;
        };
        let mut inside_all = true;
        for (of, shift, _) in &orig_faces {
            if let Some(sd) = signed_dist_analytic_face(sample, of) {
                if sd > *shift + check_tol {
                    inside_all = false;
                    break;
                }
            }
        }
        if inside_all {
            kept_cells.push(cell_pos);
        }
    }

    if kept_cells.is_empty() {
        return Err(OffsetError::UnknownError);
    }

    let mut combined = kept_cells.remove(0);
    for c in kept_cells {
        let mut fuse = Fuse::new(combined.clone(), c);
        fuse.build();
        if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
            combined = fuse.shape().clone();
        }
    }
    Ok(combined)
}

pub(crate) fn thick_solid_general_bop(
    input: &Shape,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    face_offset: &HashMap<ShapeKey, f64>,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let ext = offset.abs().max(1.0);
    let (tool_a, tool_b) = if offset < 0.0 {
        let cav = offset_general_bop(input, offset, closing, face_offset, ext, tol)?;
        (input.clone(), cav)
    } else {
        let outer = offset_general_bop(input, offset, closing, face_offset, 0.0, tol)?;
        let inner = offset_general_bop(input, 0.0, closing, &HashMap::new(), ext, tol)?;
        (outer, inner)
    };

    let mut cut = Cut::new(tool_a, tool_b);
    cut.build();
    if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
        let res = cut.shape().clone();
        if is_valid_positive_solid(&res, tol) {
            return Ok(res);
        }
    }
    Err(OffsetError::UnknownError)
}

#[allow(dead_code)]
fn _keep_types_used(_: (&ConicalSurface, &CylindricalSurface, &SphericalSurface, &ToroidalSurface)) {}
