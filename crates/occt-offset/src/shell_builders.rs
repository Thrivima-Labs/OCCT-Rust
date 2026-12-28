//! Robust analytic solid-offset & thick-solid (shelling) builders for:
//! 1. General prismatic solids (arbitrary concave/convex polygons, holes,
//!    rounded corners with `t < R` and `t >= R`, multi-face openings),
//! 2. Axisymmetric / revolved solids (stepped shafts, cones, frustums,
//!    filleted cylinders, hemispheres),
//! 3. Convex planar polyhedra (exact 3D half-space plane clipping, handling
//!    degree > 3 vertices and collapsed chamfers),
//! 4. General mixed analytic solids via offset-surface enlargement +
//!    `occt-bop` general fuse & `BuilderSolid` cell extraction.

use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::{Builder as BopBuilder, BuilderSolid, Cut, Fuse, ShapeKey};
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_check::analyzer::Analyzer as BRepCheckAnalyzer;
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{
    Circle, ConicalSurface, Curve, CylindricalSurface, GeomCurve, GeomSurface, Plane,
    SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{precision, Ax1, Ax2, Ax3, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::revol::MakeRevol;
use occt_sewing::Sewing;
use occt_shapefix::edge::ShapeFixEdge;
use occt_topo::brep::tool as bt;
use occt_topo::{
    Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Shell, Solid, State, Vertex, Wire,
};

use crate::brep_offset;

/// Attach a high-accuracy pcurve for `e` on `f`: for curved elementary surfaces
/// (sphere, cylinder, cone, torus) use `ProjLib_ProjectedCurve` (`perform_by_proj_lib`)
/// directly so circular arcs on corner spheres keep < 1e-11 precision instead of
/// `ShapeConstruct_ProjectCurveOnSurface`'s 23-point sampled cubic spline.
pub(crate) fn add_exact_pcurve(sfe: &mut ShapeFixEdge, e: &Edge, f: &Face, tol: f64) {
    let (surf_opt, loc) = bt::surface(f);
    if let Some(surf) = surf_opt {
        let is_curved_elem = matches!(
            &*surf,
            Surface::Sphere(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Torus(_)
        );
        if is_curved_elem {
            if let Ok((Some(c3d), first, last)) = bt::curve_transformed(e) {
                let s_placed = if loc.is_identity() {
                    surf.clone()
                } else if let Ok(ts) = surf.transformed(loc.transformation()) {
                    Arc::new(ts)
                } else {
                    surf.clone()
                };
                sfe.projector_mut().init_surface(s_placed, tol);
                if let Some(mut c2d) = sfe.projector_mut().perform_by_proj_lib(&c3d, first, last) {
                    if let occt_geom::geom2d::Curve2d::Trimmed(tc) = c2d.as_ref() {
                        c2d = tc.basis_curve().clone();
                    }
                    let e_fwd = e.oriented(Orientation::Forward);
                    let _ = Builder.update_edge_pcurve_face(&e_fwd, Some(c2d), f, tol);
                    let _ = Builder.range_face(&e_fwd, f, first, last);
                    let _ = sfe.fix_same_parameter_face(e, f, tol);
                    return;
                }
            }
        }
    }
    let _ = sfe.fix_add_pcurve_face(e, f, false, tol);
    let _ = sfe.fix_same_parameter_face(e, f, tol);
}
use crate::enums::{JoinType, OffsetStatus};
use crate::error::OffsetError;
use crate::offset2d::{
    build_edge_to_faces_map, build_planar_face_from_loops, edge_to_prim, extract_ordered_edges,
    intersect_prims_infinite, loop_signed_area, loops_intersect_or_touch, offset_ccw_loop,
    point_in_loop, wrap_ccw_pos, OffsetInput, PlaneFrame, Prim, Pt,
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
    match unwrap_surface(surf.as_ref()) {
        Surface::Plane(pl) => {
            let mut n = Vec3::from_dir(pl.position().direction());
            if !pl.position().direct() {
                n.reverse();
            }
            if f.orientation() == Orientation::Reversed {
                n.reverse();
            }
            let _ = n.normalize();
            Some((n, *pl.position().location()))
        }
        Surface::BSpline(bs) => {
            let poles = bs.poles();
            planar_from_poles(poles, surf.as_ref(), f.orientation())
        }
        Surface::Bezier(bz) => {
            let mut poles = Vec::new();
            for u in 1..=bz.nb_u_poles() {
                for v in 1..=bz.nb_v_poles() {
                    if let Ok(p) = bz.pole(u, v) {
                        poles.push(p);
                    }
                }
            }
            planar_from_poles(&poles, surf.as_ref(), f.orientation())
        }
        _ => None,
    }
}

fn planar_from_poles(
    poles: &[Pnt],
    surf: &Surface,
    ori: Orientation,
) -> Option<(Vec3, Pnt)> {
    if poles.len() < 3 {
        return None;
    }
    let p0 = poles[0];
    // Find pair (p_a, p_b) maximizing |(p_a - p0) x (p_b - p0)| for a numerically stable plane normal.
    let mut best_n = Vec3::default();
    let mut best_mag = 0.0;
    for i in 1..poles.len() {
        let va = Vec3::from_points(&p0, &poles[i]);
        if va.magnitude() < 1e-9 {
            continue;
        }
        for j in (i + 1)..poles.len() {
            let vb = Vec3::from_points(&p0, &poles[j]);
            let cr = va.crossed(&vb);
            let m = cr.magnitude();
            if m > best_mag {
                best_mag = m;
                best_n = cr;
            }
        }
    }
    if best_mag <= 1e-10 {
        return None;
    }
    best_n.normalize().ok()?;
    for p in poles {
        let dist = Vec3::from_points(&p0, p).dot(&best_n).abs();
        if dist > 1e-5 {
            return None;
        }
    }
    // Orient normal using exact surface derivative d1u x d1v at parameter midpoint.
    let (u1, u2, v1, v2) = surf.bounds();
    let um = 0.5 * (u1 + u2);
    let vm = 0.5 * (v1 + v2);
    let mut n = best_n;
    if let Ok(d1) = surf.d1(um, vm) {
        let dn = d1.d1u.crossed(&d1.d1v);
        if dn.magnitude() > 1e-12 && dn.dot(&n) < 0.0 {
            n.reverse();
        }
    }
    if ori == Orientation::Reversed {
        n.reverse();
    }
    Some((n, p0))
}

/// Checks that every shell in `shape` is a closed orientable manifold (no free/unmatched
/// non-degenerated edges) and no loose faces exist outside shells.
pub(crate) fn is_shell_closed_manifold(shape: &Shape) -> bool {
    if shape.is_null() {
        return false;
    }
    let mut total_faces = 0usize;
    let mut exp_all_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_all_f.more() {
        total_faces += 1;
        exp_all_f.next();
    }
    if total_faces == 0 {
        return false;
    }

    let mut shell_faces = 0usize;
    let mut shell_count = 0usize;
    let mut exp_sh = Explorer::find(shape, ShapeEnum::Shell);
    while exp_sh.more() {
        shell_count += 1;
        let sh = exp_sh.current();
        let mut edge_counts: HashMap<ShapeKey, (usize, usize)> = HashMap::new();
        let mut exp_f = Explorer::find(sh, ShapeEnum::Face);
        while exp_f.more() {
            shell_faces += 1;
            if let Ok(f) = Face::try_from(exp_f.current().clone()) {
                let mut exp_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
                while exp_e.more() {
                    if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                        if !bt::degenerated(&e) {
                            let entry = edge_counts
                                .entry(ShapeKey(e.as_shape().clone()))
                                .or_insert((0, 0));
                            if e.orientation() == Orientation::Reversed {
                                entry.1 += 1;
                            } else {
                                entry.0 += 1;
                            }
                        }
                    }
                    exp_e.next();
                }
            }
            exp_f.next();
        }
        if edge_counts.is_empty() {
            return false;
        }
        for &(fwd, rev) in edge_counts.values() {
            if fwd == 0 || rev == 0 || fwd != rev {
                return false;
            }
        }
        exp_sh.next();
    }
    shell_count > 0 && shell_faces == total_faces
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

pub(crate) fn ensure_positive_solid(shape: Shape) -> Shape {
    if let Ok(gp) = brep_gprop::volume_properties(&shape, false, false) {
        if gp.mass() < 0.0 {
            return reversed_clone(&shape);
        }
    }
    shape
}

fn wrap_shell_as_solid(sewed: &Shape) -> std::result::Result<Shape, OffsetError> {
    wrap_shell_as_solid_measured(sewed).map(|(s, _)| s)
}

/// `wrap_shell_as_solid`, with the volume it measured to orient the shell (positive once oriented; None when the
/// measure failed or there was no shell), so that a caller checking the volume does not integrate it again.
fn wrap_shell_as_solid_measured(sewed: &Shape) -> std::result::Result<(Shape, Option<f64>), OffsetError> {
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
                return Ok((solid.as_shape().clone(), Some(-gp.mass())));
            }
            return Ok((solid_tmp.as_shape().clone(), Some(gp.mass())));
        }
        Ok((solid_tmp.as_shape().clone(), None))
    } else {
        Err(OffsetError::UnknownError)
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
    detect_prism_all(shape, tol).into_iter().next()
}

pub(crate) fn detect_prism_all(shape: &Shape, tol: f64) -> Vec<PrismInfo> {
    let mut results: Vec<PrismInfo> = Vec::new();
    let mut faces: Vec<Face> = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        let Ok(f) = Face::try_from(exp.current().clone()) else {
            return results;
        };
        faces.push(f);
        exp.next();
    }
    if faces.len() < 3 {
        return results;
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
        return results;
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

        results.push(PrismInfo {
            frame,
            height: z_max - z_min,
            bottom_face,
            top_face,
            outer,
            holes,
        });
    }

    results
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
                    let is_full_circle = (sweep.abs() - TAU).abs() < 1e-6;
                    let (u0, u1, reverse_face) = if is_full_circle {
                        (0.0, TAU, sweep < 0.0)
                    } else if sweep >= 0.0 {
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
pub(crate) fn extrude_loops_to_solids(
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
            let h_solid = if h.len() == 1 {
                if let Prim::Arc {
                    center,
                    radius,
                    sweep,
                    ..
                } = h[0]
                {
                    if (sweep.abs() - TAU).abs() < 1e-6 {
                        let zdir = frame.normal_dir().ok_or(OffsetError::UnknownError)?;
                        let xdir = frame.x_dir().ok_or(OffsetError::UnknownError)?;
                        let ax2 = Ax2::new(frame.unproject(center, z0 - 1.0), zdir, xdir)
                            .map_err(|_| OffsetError::UnknownError)?;
                        occt_prim::api::MakeOneAxis::cylinder_axes(ax2, radius, (z1 - z0) + 2.0)
                            .solid()
                            .map_err(|_| OffsetError::UnknownError)?
                            .into_shape()
                    } else {
                        build_extruded_solid_analytic(h, &[], frame, z0 - 1.0, z1 + 1.0, tol)?
                    }
                } else {
                    build_extruded_solid_analytic(h, &[], frame, z0 - 1.0, z1 + 1.0, tol)?
                }
            } else {
                build_extruded_solid_analytic(h, &[], frame, z0 - 1.0, z1 + 1.0, tol)?
            };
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

/// Decompose a simple CCW 2D polygon into convex CCW sub-polygons via ear-clipping
/// followed by Hertel-Mehlhorn greedy convex merging.
fn decompose_polygon_convex(poly: &[Pt], tol: f64) -> Vec<Vec<Pt>> {
    // Clean consecutive duplicate / collinear vertices first.
    let mut pts: Vec<Pt> = Vec::with_capacity(poly.len());
    for &p in poly {
        if pts.last().is_none_or(|q| q.dist(p) > tol) {
            pts.push(p);
        }
    }
    if pts.len() >= 2 && pts.first().unwrap().dist(*pts.last().unwrap()) <= tol {
        pts.pop();
    }
    if pts.len() < 3 {
        return Vec::new();
    }

    let is_convex = |p: &[Pt]| -> bool {
        let n = p.len();
        if n < 3 {
            return false;
        }
        for i in 0..n {
            let a = p[i];
            let b = p[(i + 1) % n];
            let c = p[(i + 2) % n];
            if b.sub(a).cross(c.sub(b)) < -1e-9 {
                return false;
            }
        }
        true
    };

    if is_convex(&pts) {
        return vec![pts];
    }

    // Ear-clipping triangulation.
    let pt_in_tri = |p: Pt, a: Pt, b: Pt, c: Pt| -> bool {
        let c1 = b.sub(a).cross(p.sub(a));
        let c2 = c.sub(b).cross(p.sub(b));
        let c3 = a.sub(c).cross(p.sub(c));
        c1 >= -1e-9 && c2 >= -1e-9 && c3 >= -1e-9
    };

    let mut rem = pts.clone();
    let mut polys: Vec<Vec<Pt>> = Vec::new();
    let mut guard = rem.len() * rem.len() + 10;
    while rem.len() > 3 && guard > 0 {
        guard -= 1;
        let n = rem.len();
        let mut clipped = false;
        for i in 0..n {
            let a = rem[(i + n - 1) % n];
            let b = rem[i];
            let c = rem[(i + 1) % n];
            if b.sub(a).cross(c.sub(b)) <= 1e-9 {
                continue; // reflex or collinear
            }
            let mut any_inside = false;
            for j in 0..n {
                if j == i || j == (i + n - 1) % n || j == (i + 1) % n {
                    continue;
                }
                if pt_in_tri(rem[j], a, b, c) {
                    any_inside = true;
                    break;
                }
            }
            if !any_inside {
                polys.push(vec![a, b, c]);
                rem.remove(i);
                clipped = true;
                break;
            }
        }
        if !clipped {
            return Vec::new();
        }
    }
    if rem.len() == 3 {
        polys.push(rem);
    }

    // Hertel-Mehlhorn greedy merging of adjacent convex polygons sharing a reversed edge.
    let mut merged_any = true;
    while merged_any {
        merged_any = false;
        'outer: for i in 0..polys.len() {
            for j in (i + 1)..polys.len() {
                let ni = polys[i].len();
                let nj = polys[j].len();
                for ei in 0..ni {
                    let a = polys[i][ei];
                    let b = polys[i][(ei + 1) % ni];
                    for ej in 0..nj {
                        let c = polys[j][ej];
                        let d = polys[j][(ej + 1) % nj];
                        if a.dist(d) <= tol && b.dist(c) <= tol {
                            // Merge polys[i] and polys[j] across shared diagonal (a->b / d->c).
                            let mut cand: Vec<Pt> = Vec::with_capacity(ni + nj - 2);
                            for k in 0..ni {
                                let idx = (ei + 1 + k) % ni;
                                cand.push(polys[i][idx]);
                            }
                            for k in 1..(nj - 1) {
                                let idx = (ej + 1 + k) % nj;
                                cand.push(polys[j][idx]);
                            }
                            // Remove any collinear vertices produced by merging.
                            let mut clean: Vec<Pt> = Vec::with_capacity(cand.len());
                            let m = cand.len();
                            for k in 0..m {
                                let prev = cand[(k + m - 1) % m];
                                let cur = cand[k];
                                let next = cand[(k + 1) % m];
                                if cur.sub(prev).cross(next.sub(cur)).abs() > 1e-9 {
                                    clean.push(cur);
                                }
                            }
                            if clean.len() >= 3 && is_convex(&clean) {
                                polys[i] = clean;
                                polys.remove(j);
                                merged_any = true;
                                break 'outer;
                            }
                        }
                    }
                }
            }
        }
    }

    polys
}

/// Exact Minkowski sum `(C x [z0, z1]) ⊕ B_r` for a convex CCW 2D polygon `poly`
/// in `frame` with positive radius `r > 0`.
fn build_convex_prism_arc(
    poly: &[Pt],
    frame: &PlaneFrame,
    z0: f64,
    z1: f64,
    r: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let m = poly.len();
    let dz = z1 - z0;
    if m < 3 || dz <= tol || r <= tol {
        return Err(OffsetError::UnknownError);
    }
    let edge_tol = precision::confusion();
    let zdir = frame.normal_dir().ok_or(OffsetError::UnknownError)?;
    let nzdir = zdir.reversed();
    let xdir = frame.x_dir().ok_or(OffsetError::UnknownError)?;
    let mut sewing = Sewing::new(tol.max(1e-6), true, true, false, false);

    // Precompute edge lengths, unit directions, and outward normals.
    let mut segs: Vec<Prim> = Vec::with_capacity(m);
    let mut d2s: Vec<Pt> = Vec::with_capacity(m);
    let mut n2s: Vec<Pt> = Vec::with_capacity(m);
    let mut d3s: Vec<Dir> = Vec::with_capacity(m);
    let mut n3s: Vec<Dir> = Vec::with_capacity(m);
    let mut lens: Vec<f64> = Vec::with_capacity(m);

    for i in 0..m {
        let a = poly[i];
        let b = poly[(i + 1) % m];
        let len = a.dist(b);
        if len <= edge_tol {
            return Err(OffsetError::UnknownError);
        }
        let d2 = b.sub(a).norm();
        let n2 = Pt::new(d2.y, -d2.x);
        let d3v = frame
            .xdir
            .multiplied(d2.x)
            .added(&frame.ydir.multiplied(d2.y));
        let n3v = frame
            .xdir
            .multiplied(n2.x)
            .added(&frame.ydir.multiplied(n2.y));
        segs.push(Prim::Seg {
            p0: a,
            p1: b,
            dir: d2,
        });
        d2s.push(d2);
        n2s.push(n2);
        d3s.push(Dir::from_vec(d3v).map_err(|_| OffsetError::UnknownError)?);
        n3s.push(Dir::from_vec(n3v).map_err(|_| OffsetError::UnknownError)?);
        lens.push(len);
    }

    // 1. Top flat polygon cap at z = z1 + r.
    let top_face = build_planar_face_from_loops(&segs, &[], frame, z1 + r, edge_tol)
        .ok_or(OffsetError::UnknownError)?;
    let _ = sewing.add(top_face.as_shape());

    // 2. Bottom flat polygon cap at z = z0 - r (outward normal -zdir).
    let bot_origin = frame.unproject(Pt::new(0.0, 0.0), z0 - r);
    let bot_ax3 = Ax3::new(bot_origin, nzdir, xdir).map_err(|_| OffsetError::UnknownError)?;
    let bot_surf: Arc<Surface> = Arc::new(Surface::Plane(Plane::new(bot_ax3)));
    let segs_cw = crate::offset2d::reverse_loop(&segs);
    let bot_wire = crate::offset2d::build_wire_from_prims(&segs_cw, frame, z0 - r, edge_tol)
        .ok_or(OffsetError::UnknownError)?;
    let mf_bot =
        MakeFace::surface_wire(&bot_surf, &bot_wire, true).map_err(|_| OffsetError::UnknownError)?;
    let bot_face = mf_bot
        .face_result()
        .map_err(|_| OffsetError::UnknownError)?
        .clone();
    let _ = sewing.add(bot_face.as_shape());

    // 3. Per-edge flat vertical walls + top & bottom horizontal quarter-cylinder fillets.
    for i in 0..m {
        let a = poly[i];
        let b = poly[(i + 1) % m];
        let len = lens[i];
        let n2 = n2s[i];
        let d3 = d3s[i];
        let n3 = n3s[i];

        // Vertical wall shifted outward by r * n2.
        let orig_wall = frame.unproject(a.add(n2.scale(r)), z0);
        let ax_wall = Ax3::new(orig_wall, n3, d3).map_err(|_| OffsetError::UnknownError)?;
        let surf_wall: Arc<Surface> = Arc::new(Surface::Plane(Plane::new(ax_wall)));
        let v_sign = Vec3::from_dir(ax_wall.y_direction()).dot(&frame.zdir);
        let (v0, v1) = if v_sign >= 0.0 {
            (0.0, dz)
        } else {
            (-dz, 0.0)
        };
        if let Ok(mf) = MakeFace::surface_bounds(&surf_wall, 0.0, len, v0, v1, edge_tol) {
            if let Ok(f) = mf.face_result() {
                let _ = sewing.add(f.as_shape());
            }
        }

        // Top horizontal quarter-cylinder at z = z1: origin = (b, z1), axis = -d3, x = n3, y = +zdir.
        let ax_top = Ax3::new(frame.unproject(b, z1), d3.reversed(), n3)
            .map_err(|_| OffsetError::UnknownError)?;
        let cyl_top = CylindricalSurface::new(ax_top, r).map_err(|_| OffsetError::UnknownError)?;
        let surf_top: Arc<Surface> = Arc::new(Surface::Cylinder(cyl_top));
        if let Ok(mf) = MakeFace::surface_bounds(&surf_top, 0.0, FRAC_PI_2, 0.0, len, edge_tol) {
            if let Ok(f) = mf.face_result() {
                let _ = sewing.add(f.as_shape());
            }
        }

        // Bottom horizontal quarter-cylinder at z = z0: origin = (a, z0), axis = d3, x = n3, y = -zdir.
        let ax_bot =
            Ax3::new(frame.unproject(a, z0), d3, n3).map_err(|_| OffsetError::UnknownError)?;
        let cyl_bot = CylindricalSurface::new(ax_bot, r).map_err(|_| OffsetError::UnknownError)?;
        let surf_bot: Arc<Surface> = Arc::new(Surface::Cylinder(cyl_bot));
        if let Ok(mf) = MakeFace::surface_bounds(&surf_bot, 0.0, FRAC_PI_2, 0.0, len, edge_tol) {
            if let Ok(f) = mf.face_result() {
                let _ = sewing.add(f.as_shape());
            }
        }
    }

    // 4. Per-vertex vertical cylinder fillets + top & bottom spherical corner patches.
    for i in 0..m {
        let prev = (i + m - 1) % m;
        let delta = wrap_ccw_pos(n2s[i].angle() - n2s[prev].angle());
        if delta <= 1e-7 {
            continue;
        }
        let x_start = n3s[prev];
        let p = poly[i];

        // Vertical cylinder corner fillet.
        let ax_v =
            Ax3::new(frame.unproject(p, z0), zdir, x_start).map_err(|_| OffsetError::UnknownError)?;
        let cyl_v = CylindricalSurface::new(ax_v, r).map_err(|_| OffsetError::UnknownError)?;
        let surf_v: Arc<Surface> = Arc::new(Surface::Cylinder(cyl_v));
        if let Ok(mf) = MakeFace::surface_bounds(&surf_v, 0.0, delta, 0.0, dz, edge_tol) {
            if let Ok(f) = mf.face_result() {
                let _ = sewing.add(f.as_shape());
            }
        }

        // Top & bottom spherical corner patches, each with its degenerated pole edge: without it the
        // wire does not close in UV and the face is not valid.
        for (z_pos, v0, v1) in [(z1, 0.0, FRAC_PI_2), (z0, -FRAC_PI_2, 0.0)] {
            let ax_s = Ax3::new(frame.unproject(p, z_pos), zdir, x_start)
                .map_err(|_| OffsetError::UnknownError)?;
            let sph = SphericalSurface::new(ax_s, r).map_err(|_| OffsetError::UnknownError)?;
            let surf_s: Arc<Surface> = Arc::new(Surface::Sphere(sph));
            if let Ok(mf) = MakeFace::surface_bounds(&surf_s, 0.0, delta, v0, v1, edge_tol) {
                if let Ok(f) = mf.face_result() {
                    let _ = sewing.add(f.as_shape());
                }
            }
        }
    }

    sewing.perform().map_err(|_| OffsetError::UnknownError)?;
    wrap_shell_as_solid(sewing.sewed_shape())
}

/// Offset a prismatic solid (no closing faces).
pub(crate) fn offset_prism(
    info: &PrismInfo,
    offset: f64,
    face_offset: &HashMap<ShapeKey, f64>,
    join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    if offset > 0.0 && matches!(join, JoinType::Arc) {
        // Exact 3D Minkowski sum for uniform-offset planar polygonal prisms via convex
        // decomposition + analytic convex Minkowski sum + BOP Fuse.
        let is_uniform = face_offset.is_empty()
            || face_offset
                .values()
                .all(|&v| (v - offset).abs() <= precision::confusion());
        let all_segs = info
            .outer
            .items
            .iter()
            .all(|(p, _)| matches!(p, Prim::Seg { .. }));
        if info.holes.is_empty() && is_uniform && all_segs {
            let poly: Vec<Pt> = info.outer.items.iter().map(|(p, _)| p.start()).collect();
            let pieces = decompose_polygon_convex(&poly, tol.max(1e-6));
            if !pieces.is_empty() {
                let mut parts: Vec<Shape> = Vec::with_capacity(pieces.len());
                let mut ok_all = true;
                for piece in &pieces {
                    match build_convex_prism_arc(piece, &info.frame, 0.0, info.height, offset, tol)
                    {
                        Ok(s) => parts.push(s),
                        Err(_) => {
                            ok_all = false;
                            break;
                        }
                    }
                }
                if ok_all && !parts.is_empty() {
                    let mut combined = parts.remove(0);
                    let mut fuse_ok = true;
                    for p in parts {
                        let mut fuse = Fuse::new(combined.clone(), p);
                        fuse.build();
                        if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
                            combined = fuse.shape().clone();
                        } else {
                            fuse_ok = false;
                            break;
                        }
                    }
                    let pos_vol = brep_gprop::volume_properties(&combined, false, false)
                        .map(|gp| gp.mass() > tol * tol * tol)
                        .unwrap_or(false);
                    if fuse_ok && pos_vol {
                        return Ok(combined);
                    }
                }
            }
        }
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
    if solids.is_empty() {
        return Err(OffsetError::UnknownError);
    }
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

    // Detect whether any closing side edge meets a kept side edge at a concave (reflex)
    // corner of the outer loop: extending such a closing edge outward by `+ext` would
    // encroach into the kept wall across the reflex corner.
    let has_concave_closing_corner = {
        let items = &info.outer.items;
        let n = items.len();
        let mut found = false;
        for i in 0..n {
            let j = (i + 1) % n;
            let ci = closing.contains(&ShapeKey(items[i].1.as_shape().clone()));
            let cj = closing.contains(&ShapeKey(items[j].1.as_shape().clone()));
            if ci != cj {
                let turn = items[i].0.end_tangent().cross(items[j].0.start_tangent());
                if turn < -1e-6 {
                    found = true;
                    break;
                }
            }
        }
        found
    };
    let side_closing_shift = if has_concave_closing_corner { 0.0 } else { ext };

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

        let (outer_loops, hole_loops) = build_prism_offset_loops(
            info,
            offset,
            closing,
            face_offset,
            side_closing_shift,
            join,
            tol,
        );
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
            side_closing_shift,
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

    // Find a candidate revolution axis from any Cylinder, Cone, or Torus face;
    // fall back to a Sphere center + Plane normal (e.g. truncated spherical barrel/dome).
    let mut axis_opt: Option<(Pnt, Vec3)> = None;
    let mut sphere_center: Option<Pnt> = None;
    let mut plane_dir: Option<Vec3> = None;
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
            Surface::Sphere(s) => {
                sphere_center = Some(*s.location());
            }
            Surface::Plane(p) if plane_dir.is_none() => {
                plane_dir = Some(Vec3::from_dir(p.position().direction()));
            }
            _ => {}
        }
    }
    if axis_opt.is_none() {
        if let (Some(c), Some(d)) = (sphere_center, plane_dir) {
            axis_opt = Some((c, d));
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
                    let (sin_a, cos_a) = occt_libm::sin_cos(cone.semi_angle());
                    let v = (z - z_ref) * sign / cos_a;
                    (cone.ref_radius() + v * sin_a).abs()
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

/// Clip a 2D CCW loop (segments and/or circular arcs) to the half-plane `r = x >= 0.0`
/// so a revolved meridian profile never crosses the symmetry axis.
fn clip_loop_to_r_nonneg(prims: &[Prim], tol: f64) -> Option<Vec<Prim>> {
    let snap_tol = tol.max(1e-6);
    // Fast path: all points already have x >= -snap_tol.
    let all_nonneg = prims
        .iter()
        .all(|p| p.start().x >= -snap_tol && p.end().x >= -snap_tol && p.midpoint().x >= -snap_tol);
    if all_nonneg {
        let mut fixed = Vec::with_capacity(prims.len());
        for &p in prims {
            match p {
                Prim::Seg { mut p0, mut p1, dir } => {
                    if p0.x.abs() <= snap_tol {
                        p0.x = 0.0;
                    }
                    if p1.x.abs() <= snap_tol {
                        p1.x = 0.0;
                    }
                    fixed.push(Prim::Seg { p0, p1, dir });
                }
                other => fixed.push(other),
            }
        }
        return Some(fixed);
    }

    // General Seg + Arc clipping against x >= 0.
    let axis_line = Prim::Seg {
        p0: Pt::new(0.0, 0.0),
        p1: Pt::new(0.0, 1.0),
        dir: Pt::new(0.0, 1.0),
    };
    let mut kept: Vec<Prim> = Vec::new();
    for &p in prims {
        let mut ts: Vec<f64> = vec![0.0, 1.0];
        for ip in intersect_prims_infinite(p, axis_line) {
            if let Some(t) = p.param_of_point(ip, snap_tol) {
                if t > 1e-6 && t < 1.0 - 1e-6 {
                    ts.push(t);
                }
            }
        }
        ts.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        ts.dedup_by(|a, b| (*a - *b).abs() < 1e-6);

        for w in ts.windows(2) {
            let Some(mut sub) = p.sub_prim(w[0], w[1]) else {
                continue;
            };
            let mid = sub.midpoint();
            if mid.x < -snap_tol {
                continue;
            }
            // Drop zero-x axis segments here; closing segments along x = 0 are added cleanly below.
            if mid.x.abs() <= snap_tol
                && sub.start().x.abs() <= snap_tol
                && sub.end().x.abs() <= snap_tol
            {
                continue;
            }
            match &mut sub {
                Prim::Seg { p0, p1, .. } => {
                    if p0.x.abs() <= snap_tol * 5.0 {
                        p0.x = 0.0;
                    }
                    if p1.x.abs() <= snap_tol * 5.0 {
                        p1.x = 0.0;
                    }
                }
                Prim::Arc { .. } => {
                    let s = sub.start();
                    let e = sub.end();
                    if s.x.abs() <= snap_tol * 5.0 {
                        sub.set_start(Pt::new(0.0, s.y));
                    }
                    if e.x.abs() <= snap_tol * 5.0 {
                        sub.set_end(Pt::new(0.0, e.y));
                    }
                }
            }
            if sub.length() > snap_tol {
                kept.push(sub);
            }
        }
    }

    if kept.is_empty() {
        return None;
    }

    // Stitch consecutive kept sub-primitives along the symmetry axis x = 0.
    let mut res: Vec<Prim> = Vec::with_capacity(kept.len() + 2);
    let m = kept.len();
    for i in 0..m {
        res.push(kept[i]);
        let a = kept[i].end();
        let b = kept[(i + 1) % m].start();
        if a.dist(b) > snap_tol {
            if a.x.abs() <= snap_tol * 10.0 && b.x.abs() <= snap_tol * 10.0 {
                let p0 = Pt::new(0.0, a.y);
                let p1 = Pt::new(0.0, b.y);
                let d = p1.sub(p0);
                if d.len() > snap_tol {
                    res.push(Prim::Seg {
                        p0,
                        p1,
                        dir: d.norm(),
                    });
                }
            } else {
                return None;
            }
        }
    }

    if res.len() >= 2 && loop_signed_area(&res) > tol * tol {
        Some(res)
    } else {
        None
    }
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

fn mirror_prim_across_r0_reversed(p: Prim) -> Prim {
    match p {
        Prim::Seg { p0, p1, dir } => Prim::Seg {
            p0: Pt::new(-p1.x, p1.y),
            p1: Pt::new(-p0.x, p0.y),
            dir: Pt::new(dir.x, -dir.y),
        },
        Prim::Arc {
            center,
            radius,
            a0,
            sweep,
        } => Prim::Arc {
            center: Pt::new(-center.x, center.y),
            radius,
            a0: PI - (a0 + sweep),
            sweep,
        },
    }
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
    // When JoinType::Arc is used on a meridian that touches the symmetry axis r = 0,
    // mirror the non-axis chain across r = 0 into a full symmetric 2D section before
    // offsetting so conical/sharp apexes on r = 0 receive exact spherical-cap arcs.
    let axis_indices: Vec<usize> = info
        .profile
        .iter()
        .enumerate()
        .filter_map(|(i, (_, f_opt))| f_opt.is_none().then_some(i))
        .collect();
    if matches!(join, JoinType::Arc) && axis_indices.len() == 1 {
        let ax_i = axis_indices[0];
        let n = info.profile.len();
        let mut chain: Vec<OffsetInput> = Vec::with_capacity(n - 1);
        for k in 1..n {
            let (p, f_opt) = &info.profile[(ax_i + k) % n];
            if let Some(f) = f_opt {
                let fk = ShapeKey(f.as_shape().clone());
                if closing.contains(&fk) {
                    chain.push(OffsetInput {
                        prim: *p,
                        offset: closing_shift,
                        is_closing: true,
                    });
                } else {
                    let d = face_offset.get(&fk).copied().unwrap_or(default_offset);
                    chain.push(OffsetInput {
                        prim: *p,
                        offset: d,
                        is_closing: false,
                    });
                }
            }
        }
        if !chain.is_empty() {
            let mut full: Vec<OffsetInput> = Vec::with_capacity(chain.len() * 2);
            full.extend(chain.iter().copied());
            for item in chain.iter().rev() {
                full.push(OffsetInput {
                    prim: mirror_prim_across_r0_reversed(item.prim),
                    offset: item.offset,
                    is_closing: item.is_closing,
                });
            }
            // Merge collinear adjacent horizontal segments across r = 0 (e.g. flat disk caps)
            // so no spurious 0-degree corner is created on the axis.
            let mut merged: Vec<OffsetInput> = Vec::with_capacity(full.len());
            for item in full {
                let can_merge = if let (
                    Some(last),
                    Prim::Seg { p1: np1, dir: ndir, .. },
                ) = (merged.last_mut(), item.prim)
                {
                    if let Prim::Seg { p1: lp1, dir: ldir, .. } = &mut last.prim {
                        if (last.offset - item.offset).abs() <= 1e-9
                            && last.is_closing == item.is_closing
                            && ldir.dot(ndir) > 1.0 - 1e-9
                        {
                            *lp1 = np1;
                            true
                        } else {
                            false
                        }
                    } else {
                        false
                    }
                } else {
                    false
                };
                if !can_merge {
                    merged.push(item);
                }
            }
            if merged.len() >= 2 {
                let last_idx = merged.len() - 1;
                if let (
                    Prim::Seg { p0: lp0, dir: ldir, .. },
                    Prim::Seg { p0: fp0, dir: fdir, .. },
                ) = (merged[last_idx].prim, merged[0].prim)
                {
                    if (merged[last_idx].offset - merged[0].offset).abs() <= 1e-9
                        && merged[last_idx].is_closing == merged[0].is_closing
                        && ldir.dot(fdir) > 1.0 - 1e-9
                    {
                        let _ = fp0;
                        if let Prim::Seg { p0, .. } = &mut merged[0].prim {
                            *p0 = lp0;
                        }
                        merged.pop();
                    }
                }
            }
            let sym_loops = offset_ccw_loop(&merged, join, tol);
            if !sym_loops.is_empty() {
                return sym_loops;
            }
        }
    }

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
    inter: bool,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let ext = offset.abs().max(1.0);
    if offset < 0.0 {
        let loops =
            build_revolved_offset_loops(info, offset, closing, face_offset, ext, join, tol);
        if loops.is_empty() {
            if inter {
                return Ok(input.clone());
            }
            return Err(OffsetError::UnknownError);
        }
        let cavities = match revolve_meridian_loops(&loops, info, tol) {
            Ok(c) => c,
            Err(_) if inter => return Ok(input.clone()),
            Err(e) => return Err(e),
        };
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
pub(crate) fn build_convex_polyhedron_from_halfspaces(
    halfspaces: &[(Vec3, f64)],
    ref_bbox: &BndBox,
    extra_pad: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    if halfspaces.len() < 4 {
        return Err(OffsetError::UnknownError);
    }

    let (xmin, ymin, zmin, xmax, ymax, zmax) =
        ref_bbox.get().map_err(|_| OffsetError::UnknownError)?;
    let pad = (xmax - xmin)
        .max(ymax - ymin)
        .max(zmax - zmin)
        .max(extra_pad)
        * 3.0
        + 20.0;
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

    let mut polys: Vec<(Vec3, f64, Vec<Pnt>)> = vec![
        (Vec3::new(0.0, 0.0, -1.0), -bz0, vec![p000, p010, p110, p100]),
        (Vec3::new(0.0, 0.0, 1.0), bz1, vec![p001, p101, p111, p011]),
        (Vec3::new(0.0, -1.0, 0.0), -by0, vec![p000, p100, p101, p001]),
        (Vec3::new(0.0, 1.0, 0.0), by1, vec![p010, p011, p111, p110]),
        (Vec3::new(-1.0, 0.0, 0.0), -bx0, vec![p000, p001, p011, p010]),
        (Vec3::new(1.0, 0.0, 0.0), bx1, vec![p100, p110, p111, p101]),
    ];

    let clip_tol = 1e-10;

    for &(cn, cd) in halfspaces {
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
    let mut bbox = BndBox::new();
    let _ = brep_bnd_lib::add(shape, &mut bbox, false);
    build_convex_polyhedron_from_halfspaces(
        &halfspaces,
        &bbox,
        default_offset.abs().max(closing_extend.abs()),
        tol,
    )
}

/// The faces round vertex `vi` of a closed polyhedron, counterclockwise seen from outside, starting
/// at `start`. `face_vids` holds each face's vertices counterclockwise seen from outside and
/// `edge_to_face` maps each directed edge `(a, b)` of a face to that face. If `p` precedes `vi` in
/// face `f`, the face beyond the edge `p -> vi` (the one holding `vi -> p`) is the next one
/// counterclockwise. `None` when the faces round `vi` do not form one fan of all of `f_list`.
fn faces_ccw_round_vertex(
    vi: usize,
    start: usize,
    f_list: &[usize],
    face_vids: &[Vec<usize>],
    edge_to_face: &BTreeMap<(usize, usize), usize>,
) -> Option<Vec<usize>> {
    let mut ordered = Vec::with_capacity(f_list.len());
    let mut f = start;
    loop {
        ordered.push(f);
        let ids = &face_vids[f];
        let k = ids.iter().position(|&v| v == vi)?;
        let p = ids[(k + ids.len() - 1) % ids.len()];
        f = *edge_to_face.get(&(vi, p))?;
        if f == start {
            break;
        }
        if ordered.len() >= f_list.len() || ordered.contains(&f) {
            return None;
        }
    }
    (ordered.len() == f_list.len()).then_some(ordered)
}

/// Exact 3D Minkowski sum `P ⊕ B_r` (`r > 0`) for any convex planar polyhedron `P`
/// (tetrahedra, disphenoids, drafted/tapered blocks, prisms, general convex polytopes).
pub(crate) fn offset_convex_polyhedron_arc(
    shape: &Shape,
    offset: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    if offset <= tol {
        return Err(OffsetError::UnknownError);
    }
    let r = offset;

    // Collect deduplicated outward half-spaces of the original convex polyhedron.
    let mut halfspaces: Vec<(Vec3, f64)> = Vec::new();
    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        let f = Face::try_from(exp_f.current().clone()).map_err(|_| OffsetError::UnknownError)?;
        let (n, p) = face_outward_plane(&f).ok_or(OffsetError::UnknownError)?;
        let d = n.x() * p.x() + n.y() * p.y() + n.z() * p.z();
        if !halfspaces.iter().any(|&(en, ed)| {
            en.dot(&n) > 0.0 && en.crossed(&n).magnitude() < 1e-11 && (ed - d).abs() <= 1e-11
        }) {
            halfspaces.push((n, d));
        }
        exp_f.next();
    }
    if halfspaces.len() < 4 {
        return Err(OffsetError::UnknownError);
    }

    // Reconstruct canonical CCW convex face polygons via exact half-space clipping.
    let mut bbox = BndBox::new();
    let _ = brep_bnd_lib::add(shape, &mut bbox, false);
    let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().map_err(|_| OffsetError::UnknownError)?;
    let pad = (xmax - xmin).max(ymax - ymin).max(zmax - zmin) * 2.0 + 10.0;
    let (bx0, by0, bz0) = (xmin - pad, ymin - pad, zmin - pad);
    let (bx1, by1, bz1) = (xmax + pad, ymax + pad, zmax + pad);
    let p000 = Pnt::new(bx0, by0, bz0);
    let p100 = Pnt::new(bx1, by0, bz0);
    let p110 = Pnt::new(bx1, by1, bz0);
    let p010 = Pnt::new(bx0, by1, bz0);
    let p001 = Pnt::new(bx0, by0, bz1);
    let p101 = Pnt::new(bx1, by0, bz1);
    let p111 = Pnt::new(bx1, by1, bz1);
    let p011 = Pnt::new(bx0, by1, bz1);

    let mut polys: Vec<(Vec3, f64, Vec<Pnt>)> = vec![
        (Vec3::new(0.0, 0.0, -1.0), -bz0, vec![p000, p010, p110, p100]),
        (Vec3::new(0.0, 0.0, 1.0), bz1, vec![p001, p101, p111, p011]),
        (Vec3::new(0.0, -1.0, 0.0), -by0, vec![p000, p100, p101, p001]),
        (Vec3::new(0.0, 1.0, 0.0), by1, vec![p010, p011, p111, p110]),
        (Vec3::new(-1.0, 0.0, 0.0), -bx0, vec![p000, p001, p011, p010]),
        (Vec3::new(1.0, 0.0, 0.0), bx1, vec![p100, p110, p111, p101]),
    ];

    let clip_tol = 1e-10;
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
        let mut uniq_cap: Vec<Pnt> = Vec::new();
        for p in cap_pts {
            if !uniq_cap.iter().any(|q| q.distance(&p) <= clip_tol * 5.0) {
                uniq_cap.push(p);
            }
        }
        if uniq_cap.len() >= 3 {
            let n_dir = Dir::from_vec(cn).map_err(|_| OffsetError::UnknownError)?;
            let inv = 1.0 / (uniq_cap.len() as f64);
            let centroid = Pnt::new(
                uniq_cap.iter().map(|p| p.x()).sum::<f64>() * inv,
                uniq_cap.iter().map(|p| p.y()).sum::<f64>() * inv,
                uniq_cap.iter().map(|p| p.z()).sum::<f64>() * inv,
            );
            let frame =
                PlaneFrame::from_origin_dir(centroid, n_dir).ok_or(OffsetError::UnknownError)?;
            uniq_cap.sort_by(|a, b| {
                frame
                    .project(*a)
                    .angle()
                    .partial_cmp(&frame.project(*b).angle())
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            next_polys.push((cn, cd, uniq_cap));
        }
        polys = next_polys;
        if polys.len() < 4 {
            return Err(OffsetError::UnknownError);
        }
    }

    // Deduplicate vertices and build clean face-vertex incidence.
    let v_tol = tol.max(1e-7);
    let mut uniq_verts: Vec<Pnt> = Vec::new();
    let mut get_vid = |p: Pnt| -> usize {
        for (i, q) in uniq_verts.iter().enumerate() {
            if q.distance(&p) <= v_tol {
                return i;
            }
        }
        let id = uniq_verts.len();
        uniq_verts.push(p);
        id
    };
    let mut face_vids: Vec<Vec<usize>> = Vec::with_capacity(polys.len());
    for (_, _, verts) in &polys {
        let mut ids: Vec<usize> = Vec::with_capacity(verts.len());
        for &p in verts {
            let id = get_vid(p);
            if ids.last().copied() != Some(id) {
                ids.push(id);
            }
        }
        if ids.len() >= 2 && ids.first() == ids.last() {
            ids.pop();
        }
        if ids.len() < 3 {
            return Err(OffsetError::UnknownError);
        }
        face_vids.push(ids);
    }

    let bb = Builder;
    let edge_tol = precision::confusion();
    let mut sfe = ShapeFixEdge::new();
    let shell: Shell = bb.make_shell();

    let add_face_to_shell = |sh: &Shell, sfe: &mut ShapeFixEdge, f: &Face| {
        let mut exp_e = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while exp_e.more() {
            if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                add_exact_pcurve(sfe, &e, f, edge_tol);
            }
            exp_e.next();
        }
        let _ = bb.add(sh.as_shape(), f.as_shape());
    };

    // Build canonical shared vertices V(vi, fi) = uniq_verts[vi] + r * n_fi.
    let mut vert_map: BTreeMap<(usize, usize), Vertex> = BTreeMap::new();
    for (fi, ids) in face_vids.iter().enumerate() {
        let shift = polys[fi].0.multiplied(r);
        for &vi in ids {
            vert_map
                .entry((vi, fi))
                .or_insert_with(|| bb.make_vertex(&uniq_verts[vi].translated(&shift), edge_tol));
        }
    }

    // Build canonical shared straight edges E_line(vi, vj, fi): V(vi, fi) -> V(vj, fi).
    let mut edge_to_face: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut line_edges: BTreeMap<(usize, usize, usize), Edge> = BTreeMap::new();
    for (fi, ids) in face_vids.iter().enumerate() {
        let m = ids.len();
        for i in 0..m {
            let vi = ids[i];
            let vj = ids[(i + 1) % m];
            edge_to_face.insert((vi, vj), fi);
            let va = vert_map
                .get(&(vi, fi))
                .ok_or(OffsetError::UnknownError)?;
            let vb = vert_map
                .get(&(vj, fi))
                .ok_or(OffsetError::UnknownError)?;
            let me = MakeEdge::from_vertices(va, vb).map_err(|_| OffsetError::UnknownError)?;
            let e = me.edge().map_err(|_| OffsetError::UnknownError)?.clone();
            line_edges.insert((vi, vj, fi), e);
        }
    }

    // Build canonical shared circular arc edges E_arc(vi, fi, fj) for fi < fj: V(vi, fi) -> V(vi, fj).
    let mut arc_edges: BTreeMap<(usize, usize, usize), Edge> = BTreeMap::new();
    let mut make_arc = |vi: usize, fa: usize, fb: usize| -> std::result::Result<Edge, OffsetError> {
        let (f_lo, f_hi, flip) = if fa < fb {
            (fa, fb, false)
        } else {
            (fb, fa, true)
        };
        let base_e = if let Some(existing) = arc_edges.get(&(vi, f_lo, f_hi)) {
            existing.clone()
        } else {
            let n1 = polys[f_lo].0;
            let n2 = polys[f_hi].0;
            let mut cn = n1.crossed(&n2);
            let sin_a = cn.magnitude();
            let alpha = sin_a.atan2(n1.dot(&n2));
            cn.normalize().map_err(|_| OffsetError::UnknownError)?;
            let cn_dir = Dir::from_vec(cn).map_err(|_| OffsetError::UnknownError)?;
            let x_dir = Dir::from_vec(n1).map_err(|_| OffsetError::UnknownError)?;
            let c_ax2 =
                Ax2::new(uniq_verts[vi], cn_dir, x_dir).map_err(|_| OffsetError::UnknownError)?;
            let circ = Circle::new(c_ax2, r).map_err(|_| OffsetError::UnknownError)?;
            let ch = Arc::new(Curve::Circle(circ));
            let va = vert_map
                .get(&(vi, f_lo))
                .ok_or(OffsetError::UnknownError)?;
            let vb = vert_map
                .get(&(vi, f_hi))
                .ok_or(OffsetError::UnknownError)?;
            let me = MakeEdge::curve_vertices_params(&ch, va, vb, 0.0, alpha)
                .map_err(|_| OffsetError::UnknownError)?;
            let e = me.edge().map_err(|_| OffsetError::UnknownError)?.clone();
            arc_edges.insert((vi, f_lo, f_hi), e.clone());
            e
        };
        if flip {
            Edge::try_from(reversed_clone(base_e.as_shape())).map_err(|_| OffsetError::UnknownError)
        } else {
            Ok(base_e)
        }
    };

    // 1. Offset planar faces: shift each face polygon by +r * n, using shared line edges Forward.
    for (fi, (n, d, _)) in polys.iter().enumerate() {
        let ids = &face_vids[fi];
        let n_dir = Dir::from_vec(*n).map_err(|_| OffsetError::UnknownError)?;
        let p_on = Pnt::new(n.x() * (d + r), n.y() * (d + r), n.z() * (d + r));
        let surf: Arc<Surface> = Arc::new(Surface::Plane(Plane::from_pnt_dir(p_on, n_dir)));
        let wire = bb.make_wire();
        let m = ids.len();
        for i in 0..m {
            let e = line_edges
                .get(&(ids[i], ids[(i + 1) % m], fi))
                .ok_or(OffsetError::UnknownError)?;
            let _ = bb.add(wire.as_shape(), e.as_shape());
        }
        wire.as_shape().set_closed(true);
        let f = bb.make_face(Some(Arc::clone(&surf)), edge_tol);
        let _ = bb.add(f.as_shape(), wire.as_shape());
        add_face_to_shell(&shell, &mut sfe, &f);
    }

    // 2. Cylindrical edge fillets for every shared undirected edge (vi, vj) between fi < fj.
    for (&(vi, vj), &fi) in &edge_to_face {
        let Some(&fj) = edge_to_face.get(&(vj, vi)) else {
            return Err(OffsetError::UnknownError);
        };
        if fi >= fj {
            continue;
        }
        let n1 = polys[fi].0;
        let n2 = polys[fj].0;
        let alpha = n1.crossed(&n2).magnitude().atan2(n1.dot(&n2));
        if alpha <= 1e-11 {
            continue;
        }
        let pi = uniq_verts[vi];
        let pj = uniq_verts[vj];
        let mut d_vec = Vec3::from_points(&pi, &pj);
        let len = d_vec.magnitude();
        if len <= edge_tol {
            continue;
        }
        d_vec.normalize().map_err(|_| OffsetError::UnknownError)?;
        // In CCW face `fi`, `vi -> vj` has `(n1 x n2) · (pj - pi) > 0`.
        // Place the cylinder seam `u = 0 / 2*PI` directly opposite the midpoint normal
        // `normalize(n1 + n2)` so the patch sits strictly inside `u in (0, 2*PI)`,
        // avoiding any periodic seam ambiguity in pcurve projection or surface integration!
        let ax_dir = Dir::from_vec(d_vec).map_err(|_| OffsetError::UnknownError)?;
        let mut mid_n = n1.added(&n2);
        let x_dir = if mid_n.normalize().is_ok() {
            mid_n.reverse();
            Dir::from_vec(mid_n).map_err(|_| OffsetError::UnknownError)?
        } else {
            Dir::from_vec(n1).map_err(|_| OffsetError::UnknownError)?
        };
        let ax3 = Ax3::new(pi, ax_dir, x_dir).map_err(|_| OffsetError::UnknownError)?;
        let cyl = CylindricalSurface::new(ax3, r).map_err(|_| OffsetError::UnknownError)?;
        let surf: Arc<Surface> = Arc::new(Surface::Cylinder(cyl));

        // 4 wire edges in CCW (u, v) order around outward cylinder normal:
        // v=0: V(vi,fi) -> V(vi,fj)   [arc(vi, fi, fj)]
        // u=a: V(vi,fj) -> V(vj,fj)   [reversed line(vj, vi, fj)]
        // v=L: V(vj,fj) -> V(vj,fi)   [arc(vj, fj, fi)]
        // u=0: V(vj,fi) -> V(vi,fi)   [reversed line(vi, vj, fi)]
        let e_bot = make_arc(vi, fi, fj)?;
        let e_right = reversed_clone(
            line_edges
                .get(&(vj, vi, fj))
                .ok_or(OffsetError::UnknownError)?
                .as_shape(),
        );
        let e_top = make_arc(vj, fj, fi)?;
        let e_left = reversed_clone(
            line_edges
                .get(&(vi, vj, fi))
                .ok_or(OffsetError::UnknownError)?
                .as_shape(),
        );

        let wire = bb.make_wire();
        let _ = bb.add(wire.as_shape(), e_bot.as_shape());
        let _ = bb.add(wire.as_shape(), &e_right);
        let _ = bb.add(wire.as_shape(), e_top.as_shape());
        let _ = bb.add(wire.as_shape(), &e_left);
        wire.as_shape().set_closed(true);
        let f = bb.make_face(Some(Arc::clone(&surf)), edge_tol);
        let _ = bb.add(f.as_shape(), wire.as_shape());
        add_face_to_shell(&shell, &mut sfe, &f);
    }

    // 3. Spherical polygon corner patches at every vertex.
    let mut vert_faces: Vec<Vec<usize>> = vec![Vec::new(); uniq_verts.len()];
    for (fi, ids) in face_vids.iter().enumerate() {
        for &vi in ids {
            if !vert_faces[vi].contains(&fi) {
                vert_faces[vi].push(fi);
            }
        }
    }

    // Compute strict interior point of the convex polyhedron (average of unique vertices)
    // so that for every vertex `v`, `v - p_int` lies strictly inside the open hemisphere
    // of all face normals incident to `v` (guaranteed by convexity: `n_i · (v - p_int) > 0`),
    // even for very thin/flat/slender disphenoids where `sum(n_i)` could fail!
    let p_int = {
        let inv = 1.0 / (uniq_verts.len() as f64);
        Pnt::new(
            uniq_verts.iter().map(|p| p.x()).sum::<f64>() * inv,
            uniq_verts.iter().map(|p| p.y()).sum::<f64>() * inv,
            uniq_verts.iter().map(|p| p.z()).sum::<f64>() * inv,
        )
    };

    for (vi, f_list) in vert_faces.iter().enumerate() {
        if f_list.len() < 3 {
            continue;
        }
        let vp = uniq_verts[vi];
        let mut mean_n = Vec3::from_points(&p_int, &vp);
        if mean_n.normalize().is_err()
            || !f_list.iter().all(|&fi| polys[fi].0.dot(&mean_n) > 1e-12)
        {
            mean_n = Vec3::default();
            for &fi in f_list {
                mean_n = mean_n.added(&polys[fi].0);
            }
            mean_n.normalize().map_err(|_| OffsetError::UnknownError)?;
        }
        let mean_dir = Dir::from_vec(mean_n).map_err(|_| OffsetError::UnknownError)?;
        let order_frame =
            PlaneFrame::from_origin_dir(vp, mean_dir).ok_or(OffsetError::UnknownError)?;
        let mut by_angle = f_list.clone();
        by_angle.sort_by(|&a, &b| {
            let pa = order_frame.project(vp.translated(&polys[a].0));
            let pb = order_frame.project(vp.translated(&polys[b].0));
            pa.angle()
                .partial_cmp(&pb.angle())
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        // The patch's arcs must follow the faces counterclockwise round the vertex seen from
        // outside. Sorting the normals by angle about `mean_n` gives that order only when
        // `mean_n` lies inside their spherical polygon, which `v - p_int` need not (a small
        // corner patch of a zonohedron is one): take the order from the topology instead.
        let ordered = faces_ccw_round_vertex(vi, by_angle[0], f_list, &face_vids, &edge_to_face)
            .ok_or(OffsetError::UnknownError)?;

        // Orient sphere so `mean_n` sits at (u = PI, v = 0), and choose `pole_dir` perpendicular
        // to `mean_n` minimizing max |n_i · pole_dir| so every spherical polygon vertex and edge
        // stays strictly away from both poles and the u = 0 / 2*PI seam.
        let neg_mean_dir = mean_dir.reversed();
        let fx = order_frame.xdir;
        let fy = order_frame.ydir;
        let mut best_pole = fx;
        let mut best_max_dot = f64::INFINITY;
        for step in 0..72 {
            let ang = (step as f64) * PI / 72.0;
            let (s, c) = occt_libm::sin_cos(ang);
            let cand = fx.multiplied(c).added(&fy.multiplied(s));
            let md = ordered
                .iter()
                .map(|&fi| polys[fi].0.dot(&cand).abs())
                .fold(0.0f64, f64::max);
            if md < best_max_dot {
                best_max_dot = md;
                best_pole = cand;
            }
        }
        let pole_dir = Dir::from_vec(best_pole).map_err(|_| OffsetError::UnknownError)?;
        let sph_ax3 =
            Ax3::new(vp, pole_dir, neg_mean_dir).map_err(|_| OffsetError::UnknownError)?;
        let sph = SphericalSurface::new(sph_ax3, r).map_err(|_| OffsetError::UnknownError)?;
        let sph_surf: Arc<Surface> = Arc::new(Surface::Sphere(sph));

        let wire = bb.make_wire();
        let k = ordered.len();
        for i in 0..k {
            let fa = ordered[i];
            let fb = ordered[(i + 1) % k];
            let e = make_arc(vi, fa, fb)?;
            let _ = bb.add(wire.as_shape(), e.as_shape());
        }
        wire.as_shape().set_closed(true);
        let f = bb.make_face(Some(Arc::clone(&sph_surf)), edge_tol);
        let _ = bb.add(f.as_shape(), wire.as_shape());
        add_face_to_shell(&shell, &mut sfe, &f);
    }

    shell.as_shape().set_closed(true);
    let (solid, volume) = wrap_shell_as_solid_measured(shell.as_shape())?;
    let pos_vol = volume.is_some_and(|v| v > tol * tol * tol);
    if pos_vol && is_shell_closed_manifold(&solid) {
        Ok(solid)
    } else {
        Err(OffsetError::UnknownError)
    }
}

/// Exact 3D Minkowski sum `S ⊕ B_r` (`r > 0`) for any axis-aligned orthogonal planar solid
/// (boxes with rectangular holes, square pockets, stepped blocks, frames) by decomposing
/// into maximal axis-aligned boxes and fusing their exact 26-face Minkowski sums.
pub(crate) fn offset_orthogonal_polyhedron_arc(
    shape: &Shape,
    offset: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    if offset <= tol {
        return Err(OffsetError::UnknownError);
    }

    let mut xs: Vec<f64> = Vec::new();
    let mut ys: Vec<f64> = Vec::new();
    let mut zs: Vec<f64> = Vec::new();
    let mut face_count = 0usize;

    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        face_count += 1;
        let f = Face::try_from(exp_f.current().clone()).map_err(|_| OffsetError::UnknownError)?;
        let (n, p) = face_outward_plane(&f).ok_or(OffsetError::UnknownError)?;
        if n.x().abs() > 1.0 - 1e-6 {
            xs.push(p.x());
        } else if n.y().abs() > 1.0 - 1e-6 {
            ys.push(p.y());
        } else if n.z().abs() > 1.0 - 1e-6 {
            zs.push(p.z());
        } else {
            return Err(OffsetError::UnknownError);
        }
        exp_f.next();
    }
    if face_count < 6 {
        return Err(OffsetError::UnknownError);
    }

    let dedup = |vals: &mut Vec<f64>| {
        vals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        let mut out: Vec<f64> = Vec::with_capacity(vals.len());
        for &v in vals.iter() {
            if out.last().is_none_or(|&prev| (v - prev).abs() > 1e-5) {
                out.push(v);
            }
        }
        *vals = out;
    };
    dedup(&mut xs);
    dedup(&mut ys);
    dedup(&mut zs);

    let nx = xs.len().saturating_sub(1);
    let ny = ys.len().saturating_sub(1);
    let nz = zs.len().saturating_sub(1);
    if nx == 0 || ny == 0 || nz == 0 || nx * ny * nz > 4096 {
        return Err(OffsetError::UnknownError);
    }

    // Classify every cell center via SolidClassifier.
    let mut clf = SolidClassifier::new(shape).map_err(|_| OffsetError::UnknownError)?;
    let mut occ = vec![false; nx * ny * nz];
    let idx = |i: usize, j: usize, k: usize| (i * ny + j) * nz + k;
    for i in 0..nx {
        let cx = 0.5 * (xs[i] + xs[i + 1]);
        for j in 0..ny {
            let cy = 0.5 * (ys[j] + ys[j + 1]);
            for k in 0..nz {
                let cz = 0.5 * (zs[k] + zs[k + 1]);
                if clf.perform(&Pnt::new(cx, cy, cz), tol).is_ok() && clf.state() == State::In {
                    occ[idx(i, j, k)] = true;
                }
            }
        }
    }

    // Greedily merge maximal occupied boxes.
    let mut used = vec![false; nx * ny * nz];
    let mut boxes: Vec<([f64; 3], [f64; 3])> = Vec::new();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let id = idx(i, j, k);
                if !occ[id] || used[id] {
                    continue;
                }
                let mut i2 = i + 1;
                while i2 < nx && occ[idx(i2, j, k)] && !used[idx(i2, j, k)] {
                    i2 += 1;
                }
                let mut j2 = j + 1;
                'y_loop: while j2 < ny {
                    for ii in i..i2 {
                        if !occ[idx(ii, j2, k)] || used[idx(ii, j2, k)] {
                            break 'y_loop;
                        }
                    }
                    j2 += 1;
                }
                let mut k2 = k + 1;
                'z_loop: while k2 < nz {
                    for jj in j..j2 {
                        for ii in i..i2 {
                            if !occ[idx(ii, jj, k2)] || used[idx(ii, jj, k2)] {
                                break 'z_loop;
                            }
                        }
                    }
                    k2 += 1;
                }
                for kk in k..k2 {
                    for jj in j..j2 {
                        for ii in i..i2 {
                            used[idx(ii, jj, kk)] = true;
                        }
                    }
                }
                boxes.push(([xs[i], ys[j], zs[k]], [xs[i2], ys[j2], zs[k2]]));
            }
        }
    }

    if boxes.is_empty() || boxes.len() > 64 {
        return Err(OffsetError::UnknownError);
    }

    let z_frame = PlaneFrame::from_origin_dir(Pnt::default(), Dir::DZ)
        .ok_or(OffsetError::UnknownError)?;
    let mut parts: Vec<Shape> = Vec::with_capacity(boxes.len());
    for (bmin, bmax) in boxes {
        let poly = [
            Pt::new(bmin[0], bmin[1]),
            Pt::new(bmax[0], bmin[1]),
            Pt::new(bmax[0], bmax[1]),
            Pt::new(bmin[0], bmax[1]),
        ];
        let s = build_convex_prism_arc(&poly, &z_frame, bmin[2], bmax[2], offset, tol)?;
        parts.push(s);
    }

    let mut combined = parts.remove(0);
    for p in parts {
        let mut fuse = Fuse::new(combined.clone(), p);
        fuse.build();
        if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
            combined = fuse.shape().clone();
        } else {
            return Err(OffsetError::UnknownError);
        }
    }
    let pos_vol = brep_gprop::volume_properties(&combined, false, false)
        .map(|gp| gp.mass() > tol * tol * tol)
        .unwrap_or(false);
    if pos_vol && is_shell_closed_manifold(&combined) {
        Ok(combined)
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
            let (sin_a, cos_a) = occt_libm::sin_cos(cone.semi_angle());
            let vc = v.dot(&Vec3::from_dir(ax.direction())) / cos_a;
            let v_apex = -cone.ref_radius() / sin_a;
            let (mut v0, mut v1) = (vc - span, vc + span);
            if sin_a.abs() > 1e-9 {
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
            let (sin_a, cos_a) = occt_libm::sin_cos(a);
            (r - cone.ref_radius()) * cos_a - z * sin_a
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

    let has_curved = orig_faces.iter().any(|(f, _, _)| {
        bt::surface_transformed(f)
            .ok()
            .flatten()
            .is_some_and(|s| !matches!(unwrap_surface(s.as_ref()), Surface::Plane(_)))
    });
    let min_faces = if has_curved { 2 } else { 4 };
    if enlarged_faces.len() < min_faces {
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
    if split_faces.len() < min_faces {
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
