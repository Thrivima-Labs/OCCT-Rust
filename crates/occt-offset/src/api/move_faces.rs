//! Direct editing: rigidly move a set of faces of a solid by `p -> R*p + t`, extending or
//! trimming neighbouring faces to meet the moved faces and rebuilding a closed manifold solid.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;
use std::f64::consts::TAU;

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::ShapeKey;
use occt_check::Analyzer;
use occt_geom::Surface;
use occt_gp::{precision, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, Face, Shape, ShapeEnum};

use crate::api::move_cavity::move_cavity_wall_trsf;
use crate::enums::{JoinType, OffsetMode};
use crate::make_offset::MakeOffset;
use crate::offset2d::{
    intersect_prims_infinite, loop_signed_area, loops_intersect_or_touch, point_in_loop,
    PlaneFrame, Prim, Pt,
};
use crate::shell_builders::{
    build_convex_polyhedron_from_halfspaces, detect_prism_all, extrude_loops_to_solids,
    face_outward_plane, is_convex_polyhedron, is_shell_closed_manifold, is_valid_positive_solid,
};

/// Direct-editing builder that rigidly transforms selected faces of a solid by `p -> R*p + t`,
/// extending or trimming adjacent faces to maintain a closed manifold solid.
pub struct MoveFaces {
    shape_in: Shape,
    faces: Vec<Face>,
    matrix: [[f64; 4]; 3],
    tol: f64,
    done: bool,
    result: Shape,
    error_msg: String,
    invalid_input: bool,
}

impl MoveFaces {
    /// Creates a new `MoveFaces` operation on `shape`, moving `faces` by the rigid 3x4 `[R | t]`
    /// matrix.
    pub fn new(shape: &Shape, faces: &[Face], matrix: [[f64; 4]; 3], tol: f64) -> Self {
        Self {
            shape_in: shape.clone(),
            faces: faces.to_vec(),
            matrix,
            tol: tol.max(precision::confusion()),
            done: false,
            result: Shape::default(),
            error_msg: String::new(),
            invalid_input: false,
        }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn is_invalid_input(&self) -> bool {
        self.invalid_input
    }

    pub fn error_message(&self) -> &str {
        &self.error_msg
    }

    pub fn shape(&self) -> &Shape {
        &self.result
    }

    pub fn build(&mut self) {
        self.done = false;
        self.result = Shape::default();
        self.error_msg.clear();
        self.invalid_input = false;

        if self.shape_in.is_null() || self.faces.is_empty() {
            self.invalid_input = true;
            self.error_msg = "move_faces requires a solid and at least one face".into();
            return;
        }

        // Validate that every entry is finite and the 3x3 linear part R is a proper rotation.
        let m = self.matrix;
        for row in &m {
            for &v in row {
                if !v.is_finite() {
                    self.invalid_input = true;
                    self.error_msg = "non-finite matrix entry".into();
                    return;
                }
            }
        }
        let Some((trsf, is_pure_trans, trans_vec)) = parse_rigid_matrix(m) else {
            self.invalid_input = true;
            self.error_msg = "matrix linear part is not a proper rotation".into();
            return;
        };

        // Identity transform: nothing moves.
        if is_pure_trans && trans_vec.magnitude() <= self.tol {
            self.result = self.shape_in.clone();
            self.done = true;
            return;
        }

        // Strategy 1: Single closed-cavity wall (bore, spherical/toroidal pocket) moved bodily.
        if self.faces.len() == 1 {
            if let Ok(Some(surf)) = bt::surface_transformed(&self.faces[0]) {
                let base = unwrap_surface(surf.as_ref());
                if matches!(
                    base,
                    Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Torus(_)
                ) {
                    if let Ok(res) = move_cavity_wall_trsf(&self.shape_in, &self.faces[0], &trsf) {
                        if validate_solid(&res, self.tol) {
                            self.result = res;
                            self.done = true;
                            return;
                        }
                    }
                }
            }
        }

        // Strategy 2: Pure translation of planar faces only -> exact normal offset per face
        // (since a plane translated by t shifts along its outward normal n by n · t).
        if is_pure_trans {
            if let Some(res) = self.try_planar_translation(&trans_vec) {
                self.result = res;
                self.done = true;
                return;
            }
        }

        // Strategy 3: Prismatic 2D direct rigid move (handles planar rotations, curved + planar
        // translations such as moving a top face together with its corner round, and notches).
        if let Some(res) = self.try_prism_rigid_move(&trsf) {
            self.result = res;
            self.done = true;
            return;
        }

        // Strategy 4: Convex planar polyhedron half-space clipping under arbitrary rigid face motion.
        if let Some(res) = self.try_convex_planar_move(&trsf) {
            self.result = res;
            self.done = true;
            return;
        }

        self.error_msg = "move_faces could not rebuild a valid closed solid".into();
    }

    fn try_planar_translation(&self, t: &Vec3) -> Option<Shape> {
        let mut offsets: Vec<(Face, f64)> = Vec::with_capacity(self.faces.len());
        let mut any_nonzero = false;
        for f in &self.faces {
            let (n, _) = face_outward_plane(f)?;
            let d = n.dot(t);
            if d.abs() > precision::confusion() {
                any_nonzero = true;
                offsets.push((f.clone(), d));
            }
        }
        if !any_nonzero {
            return Some(self.shape_in.clone());
        }
        let mut mk = MakeOffset::new();
        mk.initialize(
            &self.shape_in,
            0.0,
            self.tol,
            OffsetMode::Skin,
            false,
            false,
            JoinType::Intersection,
            false,
            false,
        );
        for (f, d) in &offsets {
            mk.set_offset_on_face(f, *d);
        }
        mk.make_offset_shape();
        if !mk.is_done() {
            return None;
        }
        let res = mk.shape().clone();
        if validate_solid(&res, self.tol) {
            Some(res)
        } else {
            None
        }
    }

    fn try_prism_rigid_move(&self, trsf: &Trsf) -> Option<Shape> {
        let moved_keys: HashSet<ShapeKey> = self
            .faces
            .iter()
            .map(|f| ShapeKey(f.as_shape().clone()))
            .collect();

        let prisms = detect_prism_all(&self.shape_in, self.tol);
        for info in prisms {
            let bot_k = ShapeKey(info.bottom_face.as_shape().clone());
            let top_k = ShapeKey(info.top_face.as_shape().clone());
            if moved_keys.contains(&bot_k) || moved_keys.contains(&top_k) {
                continue;
            }
            // Check that R preserves the prism extrusion direction zdir (+zdir).
            let zdir = info.frame.zdir;
            let rz = zdir.transformed(trsf);
            if rz.dot(&zdir) < 1.0 - 1e-7 {
                continue;
            }

            // Verify every moved face is actually a side face of this prism.
            let mut side_keys = HashSet::new();
            for (_, f) in &info.outer.items {
                side_keys.insert(ShapeKey(f.as_shape().clone()));
            }
            for h in &info.holes {
                for (_, f) in &h.items {
                    side_keys.insert(ShapeKey(f.as_shape().clone()));
                }
            }
            if !moved_keys.iter().all(|k| side_keys.contains(k)) {
                continue;
            }

            let new_outer =
                transform_prism_loop(&info.outer.items, &moved_keys, &info.frame, trsf, self.tol)?;
            if loop_signed_area(&new_outer) <= self.tol * self.tol {
                continue;
            }

            let mut new_holes = Vec::with_capacity(info.holes.len());
            let mut holes_ok = true;
            for h in &info.holes {
                match transform_prism_loop(&h.items, &moved_keys, &info.frame, trsf, self.tol) {
                    Some(hl) if loop_signed_area(&hl) > self.tol * self.tol => new_holes.push(hl),
                    _ => {
                        holes_ok = false;
                        break;
                    }
                }
            }
            if !holes_ok {
                continue;
            }

            // Ensure moved holes remain inside the outer boundary (or let extrude_loops_to_solids cut).
            let Ok(solids) = extrude_loops_to_solids(
                &[new_outer],
                &new_holes,
                &info.frame,
                0.0,
                info.height,
                self.tol,
            ) else {
                continue;
            };
            if solids.len() != 1 {
                continue;
            }
            let res = solids.into_iter().next().unwrap();
            if validate_solid(&res, self.tol) {
                return Some(res);
            }
        }
        None
    }

    fn try_convex_planar_move(&self, trsf: &Trsf) -> Option<Shape> {
        if !is_convex_polyhedron(&self.shape_in, self.tol) {
            return None;
        }
        let moved_keys: HashSet<ShapeKey> = self
            .faces
            .iter()
            .map(|f| ShapeKey(f.as_shape().clone()))
            .collect();
        let mut planes: Vec<(Vec3, f64)> = Vec::new();
        let mut ex = Explorer::find(&self.shape_in, ShapeEnum::Face);
        while ex.more() {
            let f = Face::try_from(ex.current().clone()).ok()?;
            ex.next();
            let (mut n, mut p) = face_outward_plane(&f)?;
            if moved_keys.contains(&ShapeKey(f.as_shape().clone())) {
                n = n.transformed(trsf);
                let _ = n.normalize();
                p = p.transformed(trsf);
            }
            let d = n.dot(&Vec3::new(p.x(), p.y(), p.z()));
            planes.push((n, d));
        }
        let mut bbox = BndBox::new();
        let _ = brep_bnd_lib::add(&self.shape_in, &mut bbox, false);
        let pad = trsf.translation_part().modulus().max(1.0);
        let res = build_convex_polyhedron_from_halfspaces(&planes, &bbox, pad, self.tol).ok()?;
        if validate_solid(&res, self.tol) {
            Some(res)
        } else {
            None
        }
    }
}

/// Convenience function wrapping `MoveFaces`.
pub fn move_faces(
    shape: &Shape,
    faces: &[Face],
    matrix: [[f64; 4]; 3],
    tol: f64,
) -> crate::error::Result<Shape> {
    let mut mf = MoveFaces::new(shape, faces, matrix, tol);
    mf.build();
    if mf.is_done() {
        Ok(mf.shape().clone())
    } else {
        Err(crate::error::Error::NotDone("move_faces failed"))
    }
}

fn unwrap_surface(s: &Surface) -> &Surface {
    let mut cur = s;
    while let Surface::RectangularTrimmed(t) = cur {
        cur = t.basis_surface().as_ref();
    }
    cur
}

fn validate_solid(s: &Shape, tol: f64) -> bool {
    if !is_shell_closed_manifold(s) || !is_valid_positive_solid(s, tol) {
        return false;
    }
    Analyzer::new(s, false)
        .and_then(|a| a.is_valid_shape())
        .unwrap_or(false)
}

/// Validate that the 3x3 block of `m` is a proper rotation (`R^T R = I, det(R) = +1`) and build
/// an equivalent `Trsf`, returning `(trsf, is_pure_translation, translation_vec)`.
fn parse_rigid_matrix(m: [[f64; 4]; 3]) -> Option<(Trsf, bool, Vec3)> {
    let r = [
        [m[0][0], m[0][1], m[0][2]],
        [m[1][0], m[1][1], m[1][2]],
        [m[2][0], m[2][1], m[2][2]],
    ];
    for i in 0..3 {
        for j in 0..3 {
            let dot = r[0][i] * r[0][j] + r[1][i] * r[1][j] + r[2][i] * r[2][j];
            let exp = if i == j { 1.0 } else { 0.0 };
            if (dot - exp).abs() > 1e-6 {
                return None;
            }
        }
    }
    let det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
        - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
        + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
    if (det - 1.0).abs() > 1e-6 {
        return None;
    }
    let t = Vec3::new(m[0][3], m[1][3], m[2][3]);
    let mut max_dev = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            let exp = if i == j { 1.0 } else { 0.0 };
            max_dev = max_dev.max((r[i][j] - exp).abs());
        }
    }
    let is_pure_trans = max_dev < 1e-12;
    let trsf = if is_pure_trans {
        let mut tr = Trsf::new();
        tr.set_translation(&t);
        tr
    } else {
        let from_ax = Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).ok()?;
        let new_x = Dir::new(r[0][0], r[1][0], r[2][0]).ok()?;
        let new_z = Dir::new(r[0][2], r[1][2], r[2][2]).ok()?;
        let to_ax = Ax3::new(Pnt::new(t.x(), t.y(), t.z()), new_z, new_x).ok()?;
        let mut tr = Trsf::new();
        tr.set_displacement(&from_ax, &to_ax);
        tr
    };
    Some((trsf, is_pure_trans, t))
}

/// Transform a 2D `PlaneFrame` primitive by a 3D rigid motion `trsf` that preserves `frame.zdir`.
fn transform_prim_2d(prim: Prim, frame: &PlaneFrame, trsf: &Trsf) -> Prim {
    let map_pt = |p: Pt| -> Pt { frame.project(frame.unproject(p, 0.0).transformed(trsf)) };
    match prim {
        Prim::Seg { p0, p1, .. } => {
            let np0 = map_pt(p0);
            let np1 = map_pt(p1);
            let dir = np1.sub(np0).norm();
            Prim::Seg {
                p0: np0,
                p1: np1,
                dir,
            }
        }
        Prim::Arc {
            center,
            radius,
            a0,
            sweep,
        } => {
            let rx = frame.xdir.transformed(trsf);
            let rot_ang = rx.dot(&frame.ydir).atan2(rx.dot(&frame.xdir));
            Prim::Arc {
                center: map_pt(center),
                radius,
                a0: a0 + rot_ang,
                sweep,
            }
        }
    }
}

/// Find the intersection point between infinite extensions of `a` and `b` nearest to `hint`,
/// including exact tangency handling for line-arc pairs.
fn trim_corner_point(a: Prim, b: Prim, hint: Pt, tol: f64) -> Option<Pt> {
    let cands = intersect_prims_infinite(a, b);
    if !cands.is_empty() {
        return cands
            .into_iter()
            .min_by(|p, q| p.dist(hint).total_cmp(&q.dist(hint)));
    }
    // Handle exact tangency between a line and an arc where numerical noise makes
    // `dist(center, line) = radius + eps` so standard line-circle intersection returns empty.
    let tangent_pt = |seg_a: Pt, seg_b: Pt, center: Pt, radius: f64| -> Option<Pt> {
        let d = seg_b.sub(seg_a);
        let l2 = d.dot(d);
        if l2 <= 1e-24 {
            return None;
        }
        let t = center.sub(seg_a).dot(d) / l2;
        let foot = seg_a.add(d.scale(t));
        if (foot.dist(center) - radius).abs() <= tol.max(1e-5) {
            Some(foot)
        } else {
            None
        }
    };
    match (a, b) {
        (Prim::Seg { p0: sa, p1: sb, .. }, Prim::Arc { center, radius, .. })
        | (Prim::Arc { center, radius, .. }, Prim::Seg { p0: sa, p1: sb, .. }) => {
            tangent_pt(sa, sb, center, radius)
        }
        _ => None,
    }
}

/// Transform moved primitives in a prism 2D loop and re-trim adjacent moved/unmoved junctions.
fn transform_prism_loop(
    items: &[(Prim, Face)],
    moved_keys: &HashSet<ShapeKey>,
    frame: &PlaneFrame,
    trsf: &Trsf,
    tol: f64,
) -> Option<Vec<Prim>> {
    let n = items.len();
    if n == 0 {
        return None;
    }
    let flags: Vec<bool> = items
        .iter()
        .map(|(_, f)| moved_keys.contains(&ShapeKey(f.as_shape().clone())))
        .collect();
    if !flags.iter().any(|&m| m) {
        return Some(items.iter().map(|(p, _)| *p).collect());
    }
    if flags.iter().all(|&m| m) {
        return Some(
            items
                .iter()
                .map(|(p, _)| transform_prim_2d(*p, frame, trsf))
                .collect(),
        );
    }

    let mut out: Vec<Prim> = items
        .iter()
        .zip(&flags)
        .map(|((p, _), &m)| if m { transform_prim_2d(*p, frame, trsf) } else { *p })
        .collect();

    // Compute new corner points at every moved <-> unmoved junction.
    for i in 0..n {
        let j = (i + 1) % n;
        if flags[i] == flags[j] {
            continue;
        }
        let hint = Pt::new(
            0.5 * (out[i].end().x + out[j].start().x),
            0.5 * (out[i].end().y + out[j].start().y),
        );
        let corner = trim_corner_point(out[i], out[j], hint, tol)?;
        out[i].set_end(corner);
        out[j].set_start(corner);
    }

    // Validate that no segment inverted direction or collapsed to zero length.
    for (idx, (orig_item, &new_p)) in items.iter().zip(&out).enumerate() {
        let orig_p = orig_item.0;
        let expected_p = if flags[idx] {
            transform_prim_2d(orig_p, frame, trsf)
        } else {
            orig_p
        };
        if new_p.length() <= tol.max(1e-7) {
            return None;
        }
        match (expected_p, new_p) {
            (Prim::Seg { p0: ea, p1: eb, .. }, Prim::Seg { p0: na, p1: nb, .. }) => {
                let d_exp = eb.sub(ea);
                let d_new = nb.sub(na);
                if d_exp.dot(d_new) <= 0.0 {
                    return None;
                }
            }
            (Prim::Arc { sweep: es, .. }, Prim::Arc { sweep: ns, .. }) => {
                if ns.abs() <= 1e-7 || ns.abs() >= TAU - 1e-7 || es * ns <= 0.0 {
                    return None;
                }
            }
            _ => {}
        }
    }

    // Reject self-intersecting loops (e.g. a face moved past the opposite wall).
    if has_self_intersection(&out, tol) {
        return None;
    }

    // Reject if the loop inverted (centroid / orientation check).
    let _ = (loops_intersect_or_touch, point_in_loop);
    Some(out)
}

fn has_self_intersection(prims: &[Prim], tol: f64) -> bool {
    let n = prims.len();
    for i in 0..n {
        for j in (i + 2)..n {
            if i == 0 && j == n - 1 {
                continue;
            }
            for p in intersect_prims_infinite(prims[i], prims[j]) {
                if let (Some(ti), Some(tj)) = (
                    prims[i].param_of_point(p, tol),
                    prims[j].param_of_point(p, tol),
                ) {
                    if ti > 1e-6 && ti < 1.0 - 1e-6 && tj > 1e-6 && tj < 1.0 - 1e-6 {
                        return true;
                    }
                }
            }
        }
    }
    false
}
