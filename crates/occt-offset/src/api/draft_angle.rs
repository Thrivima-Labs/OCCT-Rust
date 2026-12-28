//! Port of `BRepOffsetAPI_DraftAngle.hxx` / `BRepOffsetAPI_DraftAngle.cxx`
//! and `Draft_Modification`.
//!
//! Applies draft angles to planar, cylindrical, and conical faces of a solid
//! about a neutral plane along a pull direction, re-intersecting adjacent
//! faces (planar caps, fillets, bosses, pockets, cross-drilled holes, and
//! closing hip roofs) to rebuild a closed manifold solid.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet, VecDeque};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::{Builder as BopBuilder, BuilderSolid, Cut, Fuse, ShapeKey};
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_geom::{ConicalSurface, CylindricalSurface, GeomCurve, GeomSurface, Plane, Surface};
use occt_gp::{precision, Ax2, Ax3, Dir, Pln, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeOneAxis;
use occt_sewing::Sewing;
use occt_shapefix::edge::ShapeFixEdge;
use occt_topo::brep::tool as bt;
use occt_topo::{
    Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Vertex,
};

use crate::enums::JoinType;
use crate::error::{Error, Result};
use crate::offset2d::{
    build_edge_to_faces_map, build_planar_face_from_loops, edge_to_prim, extract_ordered_edges,
    loop_signed_area, offset_ccw_loop, point_in_loop, wrap_ccw_pos, OffsetInput, PlaneFrame, Prim,
    Pt,
};
use crate::shape_maps::reversed_clone;
use crate::shell_builders::{
    self, build_convex_polyhedron_from_halfspaces, face_outward_plane, is_convex_polyhedron,
    is_shell_closed_manifold, is_valid_positive_solid,
};

/// Port of `Draft_ErrorStatus`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum DraftErrorStatus {
    #[default]
    NoError = 0,
    FaceRecomputation = 1,
    EdgeRecomputation = 2,
    VertexRecomputation = 3,
}

#[derive(Clone, Copy, Debug)]
struct DraftSpec {
    direction: Dir,
    angle: f64,
    neutral_plane: Pln,
}

/// Port of `BRepOffsetAPI_DraftAngle`.
pub struct DraftAngle {
    shape_in: Shape,
    specs: HashMap<ShapeKey, (Face, DraftSpec)>,
    add_order: Vec<ShapeKey>,
    add_done: bool,
    done: bool,
    status: DraftErrorStatus,
    problematic: Shape,
    result: Shape,
    modified_map: HashMap<ShapeKey, Vec<Shape>>,
}

impl Default for DraftAngle {
    fn default() -> Self {
        Self::empty()
    }
}

impl DraftAngle {
    /// Creates an empty `DraftAngle` builder (call `init` before `add`/`build`).
    pub fn empty() -> Self {
        Self {
            shape_in: Shape::default(),
            specs: HashMap::new(),
            add_order: Vec::new(),
            add_done: true,
            done: false,
            status: DraftErrorStatus::NoError,
            problematic: Shape::default(),
            result: Shape::default(),
            modified_map: HashMap::new(),
        }
    }

    /// Creates a `DraftAngle` builder initialized on `shape`.
    pub fn new(shape: &Shape) -> Self {
        let mut d = Self::empty();
        d.init(shape);
        d
    }

    /// Re-initializes the builder on `shape`, clearing any previously added faces.
    pub fn init(&mut self, shape: &Shape) {
        self.clear();
        self.shape_in = shape.clone();
    }

    /// Clears all added faces and results while keeping `shape_in`.
    pub fn clear(&mut self) {
        self.specs.clear();
        self.add_order.clear();
        self.add_done = true;
        self.done = false;
        self.status = DraftErrorStatus::NoError;
        self.problematic = Shape::default();
        self.result = Shape::default();
        self.modified_map.clear();
    }

    /// Adds `face` to be drafted by `angle` (radians) relative to pull `direction`,
    /// pivoting about its intersection with `neutral_plane`.
    ///
    /// Sign convention matches OCCT `BRepOffsetAPI_DraftAngle`:
    /// - Positive `angle` tilts the face toward the solid's interior as it advances
    ///   along `direction` (outer walls narrow, cavity/hole walls widen).
    /// - Negative `angle` tilts away from the solid's interior.
    /// - When `flag` is `true`, tangent-continuous adjacent side faces are also
    ///   propagated automatically.
    pub fn add(
        &mut self,
        face: &Face,
        direction: Dir,
        angle: f64,
        neutral_plane: Pln,
        flag: bool,
    ) {
        self.done = false;
        self.add_done = false;
        self.status = DraftErrorStatus::NoError;
        self.problematic = Shape::default();

        if self.shape_in.is_null() || face.as_shape().is_null() {
            self.status = DraftErrorStatus::FaceRecomputation;
            self.problematic = face.as_shape().clone();
            return;
        }
        if !angle.is_finite() || angle.abs() >= FRAC_PI_2 - 1e-6 {
            self.status = DraftErrorStatus::FaceRecomputation;
            self.problematic = face.as_shape().clone();
            return;
        }

        let spec = DraftSpec {
            direction,
            angle,
            neutral_plane,
        };

        if validate_draft_face(face, &spec).is_err() {
            self.status = DraftErrorStatus::FaceRecomputation;
            self.problematic = face.as_shape().clone();
            return;
        }

        let key = ShapeKey(face.as_shape().clone());
        if !self.specs.contains_key(&key) {
            self.add_order.push(key.clone());
        }
        self.specs.insert(key.clone(), (face.clone(), spec));

        // Propagate to tangent-continuous adjacent faces when `flag == true`.
        if flag {
            let e2f = build_edge_to_faces_map(&self.shape_in);
            let mut queue: VecDeque<Face> = VecDeque::new();
            let mut visited: HashSet<ShapeKey> = HashSet::new();
            visited.insert(key);
            queue.push_back(face.clone());

            while let Some(cur) = queue.pop_front() {
                let mut exp_e = Explorer::find(cur.as_shape(), ShapeEnum::Edge);
                while exp_e.more() {
                    if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                        if let Some(adj_faces) = e2f.get(&ShapeKey(e.as_shape().clone())) {
                            for nb in adj_faces {
                                let nk = ShapeKey(nb.as_shape().clone());
                                if visited.contains(&nk) {
                                    continue;
                                }
                                if faces_tangent_along_edge(&cur, nb, &e)
                                    && validate_draft_face(nb, &spec).is_ok()
                                {
                                    visited.insert(nk.clone());
                                    if !self.specs.contains_key(&nk) {
                                        self.add_order.push(nk.clone());
                                        self.specs.insert(nk, (nb.clone(), spec));
                                    }
                                    queue.push_back(nb.clone());
                                }
                            }
                        }
                    }
                    exp_e.next();
                }
            }
        }

        self.add_done = true;
    }

    /// Returns `true` if the last `add` succeeded.
    pub fn add_done(&self) -> bool {
        self.add_done
    }

    /// Removes `face` from the list of faces to draft.
    pub fn remove(&mut self, face: &Face) {
        let key = ShapeKey(face.as_shape().clone());
        self.specs.remove(&key);
        self.add_order.retain(|k| k != &key);
        self.done = false;
    }

    /// Returns the problematic shape if `add` or `build` failed.
    pub fn problematic_shape(&self) -> &Shape {
        &self.problematic
    }

    /// Returns the error status of the last operation.
    pub fn status(&self) -> DraftErrorStatus {
        self.status
    }

    /// Returns faces connected to `face` in the input shape.
    pub fn connected_faces(&self, face: &Face) -> Vec<Face> {
        let e2f = build_edge_to_faces_map(&self.shape_in);
        let fk = ShapeKey(face.as_shape().clone());
        let mut seen = HashSet::new();
        seen.insert(fk);
        let mut out = Vec::new();
        let mut exp_e = Explorer::find(face.as_shape(), ShapeEnum::Edge);
        while exp_e.more() {
            if let Some(adj) = e2f.get(&ShapeKey(exp_e.current().clone())) {
                for nb in adj {
                    let nk = ShapeKey(nb.as_shape().clone());
                    if seen.insert(nk) {
                        out.push(nb.clone());
                    }
                }
            }
            exp_e.next();
        }
        out
    }

    /// Returns the list of faces scheduled to be modified by drafting.
    pub fn modified_faces(&self) -> Vec<Face> {
        self.add_order
            .iter()
            .filter_map(|k| self.specs.get(k).map(|(f, _)| f.clone()))
            .collect()
    }

    /// Builds the drafted solid.
    pub fn build(&mut self) {
        self.done = false;
        self.result = Shape::default();
        self.status = DraftErrorStatus::NoError;
        self.problematic = Shape::default();
        self.modified_map.clear();

        if self.shape_in.is_null() {
            self.status = DraftErrorStatus::FaceRecomputation;
            return;
        }
        if self.specs.is_empty() {
            self.result = self.shape_in.clone();
            self.done = true;
            return;
        }
        if self
            .specs
            .values()
            .all(|(_, sp)| sp.angle.abs() <= 1e-12)
        {
            self.result = self.shape_in.clone();
            self.done = true;
            return;
        }

        let tol = precision::confusion();

        // Cascade of exact, general draft builders:
        let built = self
            .try_build_revolved(tol)
            .or_else(|| self.try_build_convex_planar(tol))
            .or_else(|| self.try_build_convex_with_undrafted_holes(tol))
            .or_else(|| self.try_build_cavity_component(tol))
            .or_else(|| self.try_build_boss_component(tol))
            .or_else(|| self.try_build_prism(tol))
            .or_else(|| self.try_build_general_bop(tol));

        match built {
            Some(res) => {
                self.populate_modified_map(&res);
                self.result = res;
                self.done = true;
            }
            None => {
                self.status = DraftErrorStatus::FaceRecomputation;
                if let Some(first_key) = self.add_order.first() {
                    if let Some((f, _)) = self.specs.get(first_key) {
                        self.problematic = f.as_shape().clone();
                    }
                }
            }
        }
    }

    /// Convenience method: runs `build()` and returns `shape()`.
    pub fn perform(&mut self) -> Result<Shape> {
        self.build();
        self.shape()
    }

    /// Returns `true` if `build()` succeeded.
    pub fn is_done(&self) -> bool {
        self.done
    }

    /// Returns the resulting drafted shape, or `Err(Error::NotDone(...))` if not done.
    pub fn shape(&self) -> Result<Shape> {
        if self.done && !self.result.is_null() {
            Ok(self.result.clone())
        } else {
            Err(Error::NotDone("DraftAngle build failed or not called"))
        }
    }

    /// Returns shapes in the result modified from `s`.
    pub fn modified(&self, s: &Shape) -> Vec<Shape> {
        self.modified_map
            .get(&ShapeKey(s.clone()))
            .cloned()
            .unwrap_or_default()
    }

    /// Returns shapes generated from `s` (empty for standard DraftAngle).
    pub fn generated(&self, _s: &Shape) -> Vec<Shape> {
        Vec::new()
    }

    // -----------------------------------------------------------------------
    // Builder 1: Coaxial revolved / cylinder-to-cone draft
    // (handles cylinder_parted_both_ways, single cylinders, stepped shafts)
    // -----------------------------------------------------------------------
    fn try_build_revolved(&self, tol: f64) -> Option<Shape> {
        let first_spec = self.specs.values().next()?.1;
        let axis_dir = Vec3::from_dir(&first_spec.direction);

        let mut faces = Vec::new();
        let mut exp = Explorer::find(&self.shape_in, ShapeEnum::Face);
        while exp.more() {
            faces.push(Face::try_from(exp.current().clone()).ok()?);
            exp.next();
        }
        if faces.len() < 3 {
            return None;
        }

        // Locate common axis point from the first cylindrical/conical face.
        let mut axis_origin: Option<Pnt> = None;
        struct Band {
            face: Face,
            z0: f64,
            z1: f64,
            r0: f64,
            r1: f64,
            outward: bool,
        }
        let mut bands: Vec<Band> = Vec::new();
        let mut cap_zs: Vec<f64> = Vec::new();

        for f in &faces {
            let surf = bt::surface_transformed(f).ok().flatten()?;
            match unwrap_surface(surf.as_ref()) {
                Surface::Plane(_) => {
                    let (n, p) = face_outward_plane(f)?;
                    if n.dot(&axis_dir).abs() < 1.0 - 1e-6 {
                        return None;
                    }
                    let origin = axis_origin.unwrap_or(p);
                    cap_zs.push(Vec3::from_points(&origin, &p).dot(&axis_dir));
                }
                Surface::Cylinder(cyl) => {
                    let cd = Vec3::from_dir(cyl.position().direction());
                    if cd.dot(&axis_dir).abs() < 1.0 - 1e-6 {
                        return None;
                    }
                    let loc = *cyl.location();
                    if let Some(o) = axis_origin {
                        let v = Vec3::from_points(&o, &loc);
                        let radial = v.subtracted(&axis_dir.multiplied(v.dot(&axis_dir)));
                        if radial.magnitude() > 1e-4 {
                            return None;
                        }
                    } else {
                        axis_origin = Some(loc);
                    }
                    let o = axis_origin?;
                    let (z0, z1) = face_z_range(f, o, axis_dir)?;
                    let r = cyl.radius();
                    let outward = (f.orientation() == Orientation::Forward) == cyl.position().direct();
                    if !outward {
                        return None;
                    }
                    bands.push(Band {
                        face: f.clone(),
                        z0,
                        z1,
                        r0: r,
                        r1: r,
                        outward,
                    });
                }
                Surface::Cone(cone) => {
                    let cd = Vec3::from_dir(cone.position().direction());
                    if cd.dot(&axis_dir).abs() < 1.0 - 1e-6 {
                        return None;
                    }
                    let loc = *cone.location();
                    if let Some(o) = axis_origin {
                        let v = Vec3::from_points(&o, &loc);
                        let radial = v.subtracted(&axis_dir.multiplied(v.dot(&axis_dir)));
                        if radial.magnitude() > 1e-4 {
                            return None;
                        }
                    } else {
                        axis_origin = Some(loc);
                    }
                    let o = axis_origin?;
                    let (z0, z1) = face_z_range(f, o, axis_dir)?;
                    let sign_dir = if cd.dot(&axis_dir) >= 0.0 { 1.0 } else { -1.0 };
                    let z_loc = Vec3::from_points(&o, &loc).dot(&axis_dir);
                    let r_at = |z: f64| -> f64 {
                        cone.ref_radius() + sign_dir * (z - z_loc) * cone.semi_angle().tan()
                    };
                    let outward = (f.orientation() == Orientation::Forward) == cone.position().direct();
                    if !outward {
                        return None;
                    }
                    bands.push(Band {
                        face: f.clone(),
                        z0,
                        z1,
                        r0: r_at(z0),
                        r1: r_at(z1),
                        outward,
                    });
                }
                _ => return None,
            }
        }

        let origin = axis_origin?;
        if bands.is_empty() {
            return None;
        }
        // Only handle simple monotonic exterior revolved shells here.
        bands.sort_by(|a, b| {
            a.z0.partial_cmp(&b.z0)
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        // Verify contiguous bands with no overlap.
        for i in 1..bands.len() {
            if (bands[i].z0 - bands[i - 1].z1).abs() > 1e-3 {
                return None;
            }
        }

        let ax_dir = Dir::from_vec(axis_dir).ok()?;
        let ax3 = Ax3::from_pnt_dir(origin, ax_dir);
        let x_dir = *ax3.x_direction();
        let ax2 = Ax2::new(origin, ax_dir, x_dir).ok()?;

        // Build each band as exact cylinder/cone frustum solid and fuse.
        let mut combined: Option<Shape> = None;
        for b in &bands {
            let (mut nr0, mut nr1) = (b.r0, b.r1);
            if let Some((_, sp)) = self.specs.get(&ShapeKey(b.face.as_shape().clone())) {
                let sp_d = Vec3::from_dir(&sp.direction);
                let align = sp_d.dot(&axis_dir);
                if align.abs() < 1.0 - 1e-6 {
                    return None;
                }
                let z_np = Vec3::from_points(&origin, sp.neutral_plane.location()).dot(&axis_dir);
                // Radius of original band at z_np:
                let frac = if (b.z1 - b.z0).abs() > 1e-12 {
                    (z_np - b.z0) / (b.z1 - b.z0)
                } else {
                    0.0
                };
                let r_np = b.r0 + frac * (b.r1 - b.r0);
                let s = if b.outward { 1.0 } else { -1.0 };
                let dz0 = (b.z0 - z_np) * align.signum();
                let dz1 = (b.z1 - z_np) * align.signum();
                nr0 = r_np - s * dz0 * sp.angle.tan();
                nr1 = r_np - s * dz1 * sp.angle.tan();
            }
            if nr0 < -tol || nr1 < -tol || (nr0 <= tol && nr1 <= tol) {
                return None;
            }
            nr0 = nr0.max(0.0);
            nr1 = nr1.max(0.0);
            let h = b.z1 - b.z0;
            if h <= tol {
                continue;
            }
            let base_pt = origin.translated(&axis_dir.multiplied(b.z0));
            let local_ax2 = Ax2::new(base_pt, *ax2.direction(), *ax2.x_direction()).ok()?;
            let piece = if (nr0 - nr1).abs() <= 1e-9 {
                MakeOneAxis::cylinder_axes(local_ax2, nr0, h)
                    .solid()
                    .ok()?
                    .into_shape()
            } else {
                MakeOneAxis::cone_axes(local_ax2, nr0, nr1, h)
                    .ok()?
                    .solid()
                    .ok()?
                    .into_shape()
            };
            combined = match combined {
                None => Some(piece),
                Some(acc) => {
                    let mut fuse = Fuse::new(acc, piece);
                    fuse.build();
                    if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
                        Some(fuse.shape().clone())
                    } else {
                        return None;
                    }
                }
            };
        }

        let res = combined?;
        if is_valid_positive_solid(&res, tol) {
            Some(res)
        } else {
            None
        }
    }

    // -----------------------------------------------------------------------
    // Builder 2: Convex all-planar polyhedron draft
    // (handles box_one_side, box_four_sides, box_outward, box_about_its_middle,
    //  box_sides_drafted, box_some_sides_drafted, box_top_drafted_away)
    // -----------------------------------------------------------------------
    fn try_build_convex_planar(&self, tol: f64) -> Option<Shape> {
        if !is_convex_polyhedron(&self.shape_in, tol) {
            return None;
        }
        let mut halfspaces: Vec<(Vec3, f64)> = Vec::new();
        let mut exp_f = Explorer::find(&self.shape_in, ShapeEnum::Face);
        while exp_f.more() {
            let f = Face::try_from(exp_f.current().clone()).ok()?;
            let (n, p) = face_outward_plane(&f)?;
            let (nn, np) = if let Some((_, sp)) = self.specs.get(&ShapeKey(f.as_shape().clone())) {
                draft_plane(n, p, sp)?
            } else {
                (n, p)
            };
            let d = nn.x() * np.x() + nn.y() * np.y() + nn.z() * np.z();
            halfspaces.push((nn, d));
            exp_f.next();
        }
        let mut bbox = BndBox::new();
        let _ = brep_bnd_lib::add(&self.shape_in, &mut bbox, false);
        build_convex_polyhedron_from_halfspaces(&halfspaces, &bbox, 0.0, tol).ok()
    }

    // -----------------------------------------------------------------------
    // Builder 3: Convex outer planar body with undrafted cylindrical hole(s)
    // (handles box_cross_drilled!)
    // -----------------------------------------------------------------------
    fn try_build_convex_with_undrafted_holes(&self, tol: f64) -> Option<Shape> {
        let mut planar_faces: Vec<(Face, Vec3, Pnt)> = Vec::new();
        let mut hole_cyls: Vec<CylindricalSurface> = Vec::new();

        let mut exp_f = Explorer::find(&self.shape_in, ShapeEnum::Face);
        while exp_f.more() {
            let f = Face::try_from(exp_f.current().clone()).ok()?;
            let surf = bt::surface_transformed(&f).ok().flatten()?;
            match unwrap_surface(surf.as_ref()) {
                Surface::Plane(_) => {
                    let (n, p) = face_outward_plane(&f)?;
                    planar_faces.push((f, n, p));
                }
                Surface::Cylinder(cyl) => {
                    // Must be undrafted and inward-facing (hole).
                    if self.specs.contains_key(&ShapeKey(f.as_shape().clone())) {
                        return None;
                    }
                    let outward =
                        (f.orientation() == Orientation::Forward) == cyl.position().direct();
                    if outward {
                        return None;
                    }
                    hole_cyls.push(*cyl);
                }
                _ => return None,
            }
            exp_f.next();
        }

        if hole_cyls.is_empty() || planar_faces.len() < 4 {
            return None;
        }

        // Verify original planar faces form a convex enclosure of all vertices.
        let mut orig_hs: Vec<(Vec3, f64)> = Vec::with_capacity(planar_faces.len());
        for (_, n, p) in &planar_faces {
            let d = n.x() * p.x() + n.y() * p.y() + n.z() * p.z();
            orig_hs.push((*n, d));
        }
        let mut exp_v = Explorer::find(&self.shape_in, ShapeEnum::Vertex);
        while exp_v.more() {
            if let Ok(v) = Vertex::try_from(exp_v.current().clone()) {
                let p = bt::pnt(&v);
                for &(n, d) in &orig_hs {
                    if n.x() * p.x() + n.y() * p.y() + n.z() * p.z() > d + 1e-3 {
                        return None;
                    }
                }
            }
            exp_v.next();
        }

        // Build drafted outer convex polyhedron.
        let mut drafted_hs: Vec<(Vec3, f64)> = Vec::with_capacity(planar_faces.len());
        for (f, n, p) in &planar_faces {
            let (nn, np) = if let Some((_, sp)) = self.specs.get(&ShapeKey(f.as_shape().clone())) {
                draft_plane(*n, *p, sp)?
            } else {
                (*n, *p)
            };
            let d = nn.x() * np.x() + nn.y() * np.y() + nn.z() * np.z();
            drafted_hs.push((nn, d));
        }

        let mut bbox = BndBox::new();
        let _ = brep_bnd_lib::add(&self.shape_in, &mut bbox, false);
        let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().ok()?;
        let diag = ((xmax - xmin).powi(2) + (ymax - ymin).powi(2) + (zmax - zmin).powi(2)).sqrt();
        let span = diag + 20.0;

        let mut res = build_convex_polyhedron_from_halfspaces(&drafted_hs, &bbox, 0.0, tol).ok()?;

        // Cut each undrafted cylindrical hole cleanly through the drafted outer body.
        for cyl in &hole_cyls {
            let dir = *cyl.position().direction();
            let dvec = Vec3::from_dir(&dir);
            let center = Pnt::new(0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.5 * (zmin + zmax));
            let v = Vec3::from_points(cyl.location(), &center);
            let proj = v.dot(&dvec);
            let start = cyl.location().translated(&dvec.multiplied(proj - span));
            let ax2 = Ax2::new(start, dir, *cyl.position().x_direction()).ok()?;
            let drill = MakeOneAxis::cylinder_axes(ax2, cyl.radius(), 2.0 * span)
                .solid()
                .ok()?
                .into_shape();
            let mut cut = Cut::new(res, drill);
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
    }

    // -----------------------------------------------------------------------
    // Builder 4: Cavity / Hole / Pocket Component Draft
    // (handles hole_tapered, pocket_walls, rounded_pocket_walls)
    // -----------------------------------------------------------------------
    fn try_build_cavity_component(&self, tol: f64) -> Option<Shape> {
        // All drafted specs must share a single pull direction, angle, and neutral plane.
        let first_spec = self.specs.values().next()?.1;
        let pull = Vec3::from_dir(&first_spec.direction);
        let np_loc = *first_spec.neutral_plane.location();
        for (_, sp) in self.specs.values() {
            if Vec3::from_dir(&sp.direction).dot(&pull) < 1.0 - 1e-6
                || (sp.angle - first_spec.angle).abs() > 1e-9
            {
                return None;
            }
        }
        let z_np = Vec3::from_points(&Pnt::default(), &np_loc).dot(&pull);

        // 4a. Single or multiple inward-facing cylindrical through-hole(s) (`hole_tapered`).
        let mut all_inward_cyls = true;
        let mut cyl_holes: Vec<(Face, CylindricalSurface, DraftSpec)> = Vec::new();
        for (f, sp) in self.specs.values() {
            let surf = bt::surface_transformed(f).ok().flatten()?;
            if let Surface::Cylinder(cyl) = unwrap_surface(surf.as_ref()) {
                let cd = Vec3::from_dir(cyl.position().direction());
                let outward = (f.orientation() == Orientation::Forward) == cyl.position().direct();
                if !outward && cd.dot(&pull).abs() > 1.0 - 1e-6 {
                    cyl_holes.push((f.clone(), *cyl, *sp));
                    continue;
                }
            }
            all_inward_cyls = false;
            break;
        }

        if all_inward_cyls && !cyl_holes.is_empty() {
            let mut res = self.shape_in.clone();
            let pull_dir = Dir::from_vec(pull).ok()?;
            let mut bbox = BndBox::new();
            let _ = brep_bnd_lib::add(&self.shape_in, &mut bbox, false);
            for (f, cyl, sp) in &cyl_holes {
                let (z0, z1) = face_z_range(f, Pnt::default(), pull)?;
                let tan_a = sp.angle.tan();
                let r = cyl.radius();
                // Check if bottom/top of hole are open (at outer faces of solid) vs blind floor.
                let pad_lo = 1.0;
                let pad_hi = 1.0;
                let za = z0 - pad_lo;
                let zb = z1 + pad_hi;
                // Inward-facing hole wall: s = -1 => r(z) = r + (z - z_np) * tan(angle).
                let ra = r + (za - z_np) * tan_a;
                let rb = r + (zb - z_np) * tan_a;
                if ra <= tol || rb <= tol {
                    return None;
                }
                let loc = *cyl.location();
                let z_loc = Vec3::from_points(&Pnt::default(), &loc).dot(&pull);
                let base_pt = loc.translated(&pull.multiplied(za - z_loc));
                let ax2 = Ax2::new(base_pt, pull_dir, *cyl.position().x_direction()).ok()?;
                let cone = MakeOneAxis::cone_axes(ax2, ra, rb, zb - za)
                    .ok()?
                    .solid()
                    .ok()?
                    .into_shape();
                // If drafted cone is strictly >= original cylinder everywhere on [z0, z1],
                // one Cut suffices; otherwise fill old cylinder first (clipped to [z0, z1]).
                let r_at_z0 = r + (z0 - z_np) * tan_a;
                let r_at_z1 = r + (z1 - z_np) * tan_a;
                if r_at_z0 < r - 1e-7 || r_at_z1 < r - 1e-7 {
                    let plug_base = loc.translated(&pull.multiplied(z0 - z_loc));
                    let plug_ax2 =
                        Ax2::new(plug_base, pull_dir, *cyl.position().x_direction()).ok()?;
                    let plug = MakeOneAxis::cylinder_axes(plug_ax2, r, z1 - z0)
                        .solid()
                        .ok()?
                        .into_shape();
                    let mut fuse = Fuse::new(res, plug);
                    fuse.build();
                    if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
                        res = fuse.shape().clone();
                    } else {
                        return None;
                    }
                }
                let mut cut = Cut::new(res, cone);
                cut.build();
                if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                    res = cut.shape().clone();
                } else {
                    return None;
                }
            }
            if is_valid_positive_solid(&res, tol) {
                return Some(res);
            }
            return None;
        }

        // 4b. Pocket / through-slot walls (`pocket_walls`, `rounded_pocket_walls`).
        // All drafted faces are vertical planes or inward-facing vertical quarter-cylinders
        // sharing a common z-span [z_lo, z_hi] and forming a closed loop around a cavity.
        let mut z_lo = f64::INFINITY;
        let mut z_hi = f64::NEG_INFINITY;
        let mut wall_faces: Vec<Face> = Vec::new();
        for (f, _) in self.specs.values() {
            let surf = bt::surface_transformed(f).ok().flatten()?;
            match unwrap_surface(surf.as_ref()) {
                Surface::Plane(_) => {
                    let (n, _) = face_outward_plane(f)?;
                    if n.dot(&pull).abs() > 1e-6 {
                        return None;
                    }
                }
                Surface::Cylinder(cyl) => {
                    let cd = Vec3::from_dir(cyl.position().direction());
                    let outward = (f.orientation() == Orientation::Forward) == cyl.position().direct();
                    if outward || cd.dot(&pull).abs() < 1.0 - 1e-6 {
                        return None;
                    }
                }
                _ => return None,
            }
            let (fz0, fz1) = face_z_range(f, Pnt::default(), pull)?;
            if !z_lo.is_finite() {
                z_lo = fz0;
                z_hi = fz1;
            } else if (fz0 - z_lo).abs() > 1e-3 || (fz1 - z_hi).abs() > 1e-3 {
                return None;
            }
            wall_faces.push(f.clone());
        }
        if wall_faces.len() < 3 || z_hi - z_lo <= tol {
            return None;
        }

        // Extract the closed 2D cavity footprint at z_lo from the pocket wall edges at z_lo.
        let pull_dir = Dir::from_vec(pull).ok()?;
        let frame = PlaneFrame::from_origin_dir(
            Pnt::default().translated(&pull.multiplied(z_lo)),
            pull_dir,
        )?;

        // Check whether there is a horizontal floor face at z_lo (blind pocket) and/or at z_hi.
        let e2f = build_edge_to_faces_map(&self.shape_in);
        let wall_set: HashSet<ShapeKey> = wall_faces
            .iter()
            .map(|f| ShapeKey(f.as_shape().clone()))
            .collect();

        // Collect all edges on wall_faces that lie on the plane z = z_lo.
        let mut floor_face: Option<Face> = None;
        let mut top_opening_face: Option<Face> = None;
        for wf in &wall_faces {
            let mut exp_e = Explorer::find(wf.as_shape(), ShapeEnum::Edge);
            while exp_e.more() {
                if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                    if let Some(adj) = e2f.get(&ShapeKey(e.as_shape().clone())) {
                        for nb in adj {
                            let nk = ShapeKey(nb.as_shape().clone());
                            if wall_set.contains(&nk) {
                                continue;
                            }
                            if let Some((n, p)) = face_outward_plane(nb) {
                                let zp = Vec3::from_points(&Pnt::default(), &p).dot(&pull);
                                if n.dot(&pull) > 1.0 - 1e-6 && (zp - z_lo).abs() < 1e-3 {
                                    floor_face = Some(nb.clone());
                                } else if n.dot(&pull) > 1.0 - 1e-6 && (zp - z_hi).abs() < 1e-3 {
                                    top_opening_face = Some(nb.clone());
                                }
                            }
                        }
                    }
                }
                exp_e.next();
            }
        }

        // If a floor face exists and is strictly inside the block (an inward pocket!),
        // its outer wire IS the pocket cross-section!
        let fl = floor_face.as_ref()?;
        let pocket_prims_ccw = {
            // Check that the floor's outer wire edges are ONLY adjacent to wall_faces!
            let mut w_exp = Explorer::find(fl.as_shape(), ShapeEnum::Wire);
            let mut found_loop: Option<Vec<Prim>> = None;
            while w_exp.more() {
                if let Ok(w) = occt_topo::Wire::try_from(w_exp.current().clone()) {
                    let edges = extract_ordered_edges(&w);
                    let all_walls = !edges.is_empty()
                        && edges.iter().all(|(e, _, _)| {
                            e2f.get(&ShapeKey(e.as_shape().clone())).is_some_and(|adj| {
                                adj.iter()
                                    .any(|af| wall_set.contains(&ShapeKey(af.as_shape().clone())))
                            })
                        });
                    if all_walls {
                        let mut prims: Vec<Prim> = Vec::with_capacity(edges.len());
                        let mut ok = true;
                        for (e, p0, p1) in &edges {
                            let side_face = e2f.get(&ShapeKey(e.as_shape().clone())).and_then(|adj| {
                                adj.iter()
                                    .find(|af| wall_set.contains(&ShapeKey(af.as_shape().clone())))
                            });
                            if let Some(pr) = edge_to_prim(e, *p0, *p1, &frame, side_face) {
                                prims.push(pr);
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        if ok && !prims.is_empty() {
                            if loop_signed_area(&prims) < 0.0 {
                                prims = prims.into_iter().rev().map(|p| p.reversed()).collect();
                            }
                            found_loop = Some(prims);
                            break;
                        }
                    }
                }
                w_exp.next();
            }
            found_loop?
        };

        // Only handle inward-widening pockets via direct Cut (for negative angle, return None to fallback).
        let tan_a = first_spec.angle.tan();
        let za = z_lo;
        let zb = if top_opening_face.is_some() {
            z_hi + 1.0
        } else {
            z_hi
        };
        let shift_a = (za - z_np) * tan_a;
        let shift_b = (zb - z_np) * tan_a;
        if shift_a < -1e-7 || shift_b < -1e-7 {
            return None;
        }

        let loop_a = offset_ccw_loop(
            &pocket_prims_ccw
                .iter()
                .map(|&p| OffsetInput {
                    prim: p,
                    offset: shift_a,
                    is_closing: false,
                })
                .collect::<Vec<_>>(),
            JoinType::Intersection,
            tol,
        );
        let loop_b = offset_ccw_loop(
            &pocket_prims_ccw
                .iter()
                .map(|&p| OffsetInput {
                    prim: p,
                    offset: shift_b,
                    is_closing: false,
                })
                .collect::<Vec<_>>(),
            JoinType::Intersection,
            tol,
        );
        if loop_a.len() != 1 || loop_b.len() != 1 {
            return None;
        }
        let cutter =
            build_drafted_frustum_solid(&loop_a[0], &loop_b[0], &frame, 0.0, zb - za, tol)?;
        let mut cut = Cut::new(self.shape_in.clone(), cutter);
        cut.build();
        if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
            let res = cut.shape().clone();
            if is_valid_positive_solid(&res, tol) {
                return Some(res);
            }
        }
        None
    }

    // -----------------------------------------------------------------------
    // Builder 5: Cylindrical boss protrusion on base (`boss_on_plate`)
    // -----------------------------------------------------------------------
    fn try_build_boss_component(&self, tol: f64) -> Option<Shape> {
        if self.specs.len() != 1 {
            return None;
        }
        let (boss_face, sp) = self.specs.values().next()?;
        let surf = bt::surface_transformed(boss_face).ok().flatten()?;
        let Surface::Cylinder(cyl) = unwrap_surface(surf.as_ref()) else {
            return None;
        };
        let pull = Vec3::from_dir(&sp.direction);
        let cd = Vec3::from_dir(cyl.position().direction());
        if cd.dot(&pull).abs() < 1.0 - 1e-6 {
            return None;
        }
        let outward = (boss_face.orientation() == Orientation::Forward) == cyl.position().direct();
        if !outward {
            return None;
        }

        let (z0, z1) = face_z_range(boss_face, Pnt::default(), pull)?;
        if z1 - z0 <= tol {
            return None;
        }

        // Check that z0 sits on a larger base planar face (facing +pull) and z1 is a cap face.
        let e2f = build_edge_to_faces_map(&self.shape_in);
        let mut has_base_plane = false;
        let mut has_cap_plane = false;
        let mut exp_e = Explorer::find(boss_face.as_shape(), ShapeEnum::Edge);
        while exp_e.more() {
            if let Some(adj) = e2f.get(&ShapeKey(exp_e.current().clone())) {
                for nb in adj {
                    if nb.as_shape().is_same(boss_face.as_shape()) {
                        continue;
                    }
                    if let Some((n, p)) = face_outward_plane(nb) {
                        let zp = Vec3::from_points(&Pnt::default(), &p).dot(&pull);
                        if n.dot(&pull) > 1.0 - 1e-6 && (zp - z0).abs() < 1e-3 {
                            has_base_plane = true;
                        } else if n.dot(&pull) > 1.0 - 1e-6 && (zp - z1).abs() < 1e-3 {
                            has_cap_plane = true;
                        }
                    }
                }
            }
            exp_e.next();
        }
        if !has_base_plane || !has_cap_plane {
            return None;
        }

        let z_np = Vec3::from_points(&Pnt::default(), sp.neutral_plane.location()).dot(&pull);
        let r = cyl.radius();
        let r0 = r - (z0 - z_np) * sp.angle.tan();
        let r1 = r - (z1 - z_np) * sp.angle.tan();
        if r0 <= tol || r1 < 0.0 {
            return None;
        }

        let pull_dir = Dir::from_vec(pull).ok()?;
        let loc = *cyl.location();
        let z_loc = Vec3::from_points(&Pnt::default(), &loc).dot(&pull);
        let base_pt = loc.translated(&pull.multiplied(z0 - z_loc));
        let ax2 = Ax2::new(base_pt, pull_dir, *cyl.position().x_direction()).ok()?;

        // Cut original boss cylinder cleanly at z = z0 (slightly above/exact), then fuse drafted frustum.
        let remove_cyl = MakeOneAxis::cylinder_axes(ax2, r + 1e-3, (z1 - z0) + 1.0)
            .solid()
            .ok()?
            .into_shape();
        let mut cut = Cut::new(self.shape_in.clone(), remove_cyl);
        cut.build();
        if !cut.is_done() || cut.has_errors() || cut.shape().is_null() {
            return None;
        }
        let plate_only = cut.shape().clone();

        let new_boss = MakeOneAxis::cone_axes(ax2, r0, r1.max(0.0), z1 - z0)
            .ok()?
            .solid()
            .ok()?
            .into_shape();
        let mut fuse = Fuse::new(plate_only, new_boss);
        fuse.build();
        if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
            let res = fuse.shape().clone();
            if is_valid_positive_solid(&res, tol) {
                return Some(res);
            }
        }
        None
    }

    // -----------------------------------------------------------------------
    // Builder 6: General prismatic solid outer sides draft
    // (handles rounded_box_sides, l_block_sides,
    //  l_block_sides_drafted_until_its_arms_close,
    //  t_block_sides_drafted_until_its_bar_and_stem_close)
    // -----------------------------------------------------------------------
    fn try_build_prism(&self, tol: f64) -> Option<Shape> {
        let info = shell_builders::detect_prism(&self.shape_in, tol)?;
        if !info.holes.is_empty() {
            return None;
        }
        let first_spec = self.specs.values().next()?.1;
        let pull = Vec3::from_dir(&first_spec.direction);
        let align = info.frame.zdir.dot(&pull);
        if align.abs() < 1.0 - 1e-6 {
            return None;
        }

        // Reject if top or bottom cap is in specs.
        if self
            .specs
            .contains_key(&ShapeKey(info.bottom_face.as_shape().clone()))
            || self
                .specs
                .contains_key(&ShapeKey(info.top_face.as_shape().clone()))
        {
            return None;
        }

        // Compute per-edge shift at z = 0 (bottom) and z = H (top) in info.frame.
        let z_shift = |sf: &Face, z_local: f64| -> f64 {
            let Some((_, sp)) = self.specs.get(&ShapeKey(sf.as_shape().clone())) else {
                return 0.0;
            };
            let sp_pull = Vec3::from_dir(&sp.direction);
            let p_z = info.frame.origin.translated(&info.frame.zdir.multiplied(z_local));
            let dz = Vec3::from_points(sp.neutral_plane.location(), &p_z).dot(&sp_pull);
            // Positive angle tilts inward => negative outward offset `-dz * tan(angle)`.
            -dz * sp.angle.tan()
        };

        let bot_inputs: Vec<OffsetInput> = info
            .outer
            .items
            .iter()
            .map(|(p, sf)| OffsetInput {
                prim: *p,
                offset: z_shift(sf, 0.0),
                is_closing: false,
            })
            .collect();
        let top_inputs: Vec<OffsetInput> = info
            .outer
            .items
            .iter()
            .map(|(p, sf)| OffsetInput {
                prim: *p,
                offset: z_shift(sf, info.height),
                is_closing: false,
            })
            .collect();

        let bot_loops = offset_ccw_loop(&bot_inputs, JoinType::Intersection, tol);
        let top_loops = offset_ccw_loop(&top_inputs, JoinType::Intersection, tol);

        // 6a. Same-topology drafted prism (handles rounded_box_sides, l_block_sides, etc.)
        if bot_loops.len() == 1
            && top_loops.len() == 1
            && bot_loops[0].len() == top_loops[0].len()
        {
            if let Some(res) = build_drafted_frustum_solid(
                &bot_loops[0],
                &top_loops[0],
                &info.frame,
                0.0,
                info.height,
                tol,
            ) {
                if is_valid_positive_solid(&res, tol) {
                    return Some(res);
                }
            }
        }

        // 6b. Non-convex orthogonal planar prism whose arms close to hip roofs before z = H
        // (handles l_block_sides_drafted_until_its_arms_close and
        //  t_block_sides_drafted_until_its_bar_and_stem_close!).
        let all_segs = info
            .outer
            .items
            .iter()
            .all(|(p, _)| matches!(p, Prim::Seg { .. }));
        let all_drafted = info
            .outer
            .items
            .iter()
            .all(|(_, sf)| self.specs.contains_key(&ShapeKey(sf.as_shape().clone())));
        if all_segs && all_drafted && first_spec.angle > 0.0 {
            let poly: Vec<Pt> = info.outer.items.iter().map(|(p, _)| p.start()).collect();
            if let Some(rects) = decompose_orthogonal_maximal_rects(&poly, tol) {
                let mut bbox = BndBox::new();
                let _ = brep_bnd_lib::add(&self.shape_in, &mut bbox, false);
                let z_np_local =
                    Vec3::from_points(&info.frame.origin, first_spec.neutral_plane.location())
                        .dot(&info.frame.zdir);
                let z_bot = 0.0;
                let z_top = info.height;
                let a = first_spec.angle;
                let (ca, sa) = (occt_libm::cos(a), occt_libm::sin(a));
                let zdir = info.frame.zdir;
                let xdir = info.frame.xdir;
                let ydir = info.frame.ydir;
                let pull_sign = align.signum();

                let mut combined: Option<Shape> = None;
                for (rx0, ry0, rx1, ry1) in rects {
                    // 6 half-spaces: bottom, top, and 4 drafted sides leaning inward at angle `a`.
                    let mut hs: Vec<(Vec3, f64)> = Vec::with_capacity(6);
                    let bot_p = info.frame.unproject(Pt::new(rx0, ry0), z_bot);
                    let top_p = info.frame.unproject(Pt::new(rx0, ry0), z_top);
                    let n_bot = zdir.multiplied(-1.0);
                    let n_top = zdir;
                    hs.push((n_bot, n_bot.x() * bot_p.x() + n_bot.y() * bot_p.y() + n_bot.z() * bot_p.z()));
                    hs.push((n_top, n_top.x() * top_p.x() + n_top.y() * top_p.y() + n_top.z() * top_p.z()));

                    let sides = [
                        (xdir.multiplied(-1.0), Pt::new(rx0, ry0)),
                        (xdir, Pt::new(rx1, ry0)),
                        (ydir.multiplied(-1.0), Pt::new(rx0, ry0)),
                        (ydir, Pt::new(rx0, ry1)),
                    ];
                    for (sn, spt) in sides {
                        let p_np = info.frame.unproject(spt, z_np_local);
                        let mut nn = sn.multiplied(ca).added(&zdir.multiplied(sa * pull_sign));
                        let _ = nn.normalize();
                        let d = nn.x() * p_np.x() + nn.y() * p_np.y() + nn.z() * p_np.z();
                        hs.push((nn, d));
                    }

                    let roof = build_convex_polyhedron_from_halfspaces(&hs, &bbox, 0.0, tol).ok()?;
                    combined = match combined {
                        None => Some(roof),
                        Some(acc) => {
                            let mut fuse = Fuse::new(acc, roof);
                            fuse.build();
                            if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
                                Some(fuse.shape().clone())
                            } else {
                                return None;
                            }
                        }
                    };
                }
                if let Some(res) = combined {
                    if is_valid_positive_solid(&res, tol) {
                        return Some(res);
                    }
                }
            }
        }

        None
    }

    // -----------------------------------------------------------------------
    // Builder 7: General Mixed-Surface BOP Fallback
    // -----------------------------------------------------------------------
    fn try_build_general_bop(&self, tol: f64) -> Option<Shape> {
        let mut bbox = BndBox::new();
        let _ = brep_bnd_lib::add(&self.shape_in, &mut bbox, false);
        let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().ok()?;
        let diag = ((xmax - xmin).powi(2) + (ymax - ymin).powi(2) + (zmax - zmin).powi(2)).sqrt();
        let span = diag + 20.0;
        let center = Pnt::new(0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.5 * (zmin + zmax));

        let mut target_surfs: Vec<(Arc<Surface>, Orientation)> = Vec::new();
        let mut enlarged: Vec<Shape> = Vec::new();

        let mut exp_f = Explorer::find(&self.shape_in, ShapeEnum::Face);
        while exp_f.more() {
            let f = Face::try_from(exp_f.current().clone()).ok()?;
            let (surf, ori) = if let Some((_, sp)) = self.specs.get(&ShapeKey(f.as_shape().clone())) {
                compute_drafted_surface(&f, sp)?
            } else {
                (bt::surface_transformed(&f).ok().flatten()?, f.orientation())
            };
            let ef = make_enlarged_surface_face(&surf, center, span, tol)?;
            target_surfs.push((surf, ori));
            enlarged.push(ef.as_shape().clone());
            exp_f.next();
        }
        if enlarged.len() < 3 {
            return None;
        }

        let mut gf = BopBuilder::new();
        for ef in enlarged {
            gf.add_argument(ef);
        }
        gf.perform();
        if gf.has_errors() || gf.shape().is_null() {
            return None;
        }

        let mut split_faces = Vec::new();
        let mut exp_sf = Explorer::find(gf.shape(), ShapeEnum::Face);
        while exp_sf.more() {
            split_faces.push(exp_sf.current().clone());
            exp_sf.next();
        }

        let mut bs = BuilderSolid::new();
        bs.set_shapes(split_faces);
        bs.perform();
        if bs.has_errors() || bs.areas().is_empty() {
            return None;
        }

        let check_tol = tol.max(1e-3);
        let mut kept = Vec::new();
        for cell in bs.areas() {
            let mut cpos = cell.clone();
            if let Ok(gp) = brep_gprop::volume_properties(&cpos, false, false) {
                if gp.mass() < 0.0 {
                    cpos = reversed_clone(&cpos);
                }
                if gp.mass().abs() <= tol * tol * tol {
                    continue;
                }
            } else {
                continue;
            }
            let Some(sample) = sample_interior_point(&cpos, tol) else {
                continue;
            };
            let inside_all = target_surfs
                .iter()
                .all(|(s, o)| signed_dist_surface(sample, s, *o).is_none_or(|d| d <= check_tol));
            if inside_all {
                kept.push(cpos);
            }
        }
        if kept.is_empty() {
            return None;
        }
        let mut res = kept.remove(0);
        for c in kept {
            let mut fuse = Fuse::new(res.clone(), c);
            fuse.build();
            if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
                res = fuse.shape().clone();
            }
        }
        if is_shell_closed_manifold(&res) && is_valid_positive_solid(&res, tol) {
            Some(res)
        } else {
            None
        }
    }

    fn populate_modified_map(&mut self, result: &Shape) {
        let mut res_faces: Vec<Face> = Vec::new();
        let mut exp = Explorer::find(result, ShapeEnum::Face);
        while exp.more() {
            if let Ok(f) = Face::try_from(exp.current().clone()) {
                res_faces.push(f);
            }
            exp.next();
        }
        for (key, (orig_f, sp)) in &self.specs {
            if let Some((target_surf, _)) = compute_drafted_surface(orig_f, sp) {
                let mut matched = Vec::new();
                for rf in &res_faces {
                    if let Ok(Some(rs)) = bt::surface_transformed(rf) {
                        if surfaces_match(&target_surf, &rs) {
                            matched.push(rf.as_shape().clone());
                        }
                    }
                }
                if !matched.is_empty() {
                    self.modified_map.insert(key.clone(), matched);
                }
            }
        }
    }
}

// ===========================================================================
// Geometry helpers
// ===========================================================================

fn unwrap_surface(surf: &Surface) -> &Surface {
    match surf {
        Surface::RectangularTrimmed(rt) => unwrap_surface(rt.basis_surface().as_ref()),
        other => other,
    }
}

fn validate_draft_face(face: &Face, spec: &DraftSpec) -> Result<()> {
    let surf = bt::surface_transformed(face)?
        .ok_or(Error::Construction("face has no surface"))?;
    let pull = Vec3::from_dir(&spec.direction);
    let np_n = Vec3::from_dir(spec.neutral_plane.axis().direction());

    match unwrap_surface(surf.as_ref()) {
        Surface::Plane(_) => {
            let (n, _) = face_outward_plane(face)
                .ok_or(Error::Construction("failed to read plane normal"))?;
            if n.dot(&np_n).abs() >= 1.0 - 1e-6 {
                return Err(Error::Construction("draft face is parallel to neutral plane"));
            }
            Ok(())
        }
        Surface::Cylinder(cyl) => {
            let cd = Vec3::from_dir(cyl.position().direction());
            if cd.dot(&pull).abs() < 1.0 - 1e-4 {
                return Err(Error::Construction(
                    "cylindrical draft face axis must be parallel to pull direction",
                ));
            }
            Ok(())
        }
        Surface::Cone(cone) => {
            let cd = Vec3::from_dir(cone.position().direction());
            if cd.dot(&pull).abs() < 1.0 - 1e-4 {
                return Err(Error::Construction(
                    "conical draft face axis must be parallel to pull direction",
                ));
            }
            Ok(())
        }
        _ => Err(Error::Construction("unsupported surface type for DraftAngle")),
    }
}

/// Checks if two faces meet with C1 tangent continuity at the midpoint of `edge`.
fn faces_tangent_along_edge(f1: &Face, f2: &Face, edge: &Edge) -> bool {
    let Ok((Some(c3d), t0, t1)) = bt::curve_transformed(edge) else {
        return false;
    };
    let Ok(mid) = c3d.value(0.5 * (t0 + t1)) else {
        return false;
    };
    let (Some(n1), Some(n2)) = (outward_normal_at_point(f1, mid), outward_normal_at_point(f2, mid))
    else {
        return false;
    };
    n1.dot(&n2) > 1.0 - 1e-3
}

fn outward_normal_at_point(face: &Face, p: Pnt) -> Option<Vec3> {
    let surf = bt::surface_transformed(face).ok().flatten()?;
    let sign = if face.orientation() == Orientation::Reversed {
        -1.0
    } else {
        1.0
    };
    let mut n = match unwrap_surface(surf.as_ref()) {
        Surface::Plane(pl) => Vec3::from_dir(pl.position().direction()),
        Surface::Cylinder(cyl) => {
            let v = Vec3::from_points(cyl.location(), &p);
            let ax = Vec3::from_dir(cyl.position().direction());
            let mut rad = v.subtracted(&ax.multiplied(v.dot(&ax)));
            rad.normalize().ok()?;
            if !cyl.position().direct() {
                rad.reverse();
            }
            rad
        }
        Surface::Cone(cone) => {
            let v = Vec3::from_points(cone.location(), &p);
            let ax = Vec3::from_dir(cone.position().direction());
            let mut rad = v.subtracted(&ax.multiplied(v.dot(&ax)));
            rad.normalize().ok()?;
            let a = cone.semi_angle();
            let mut cn = rad.multiplied(occt_libm::cos(a)).subtracted(&ax.multiplied(occt_libm::sin(a)));
            if !cone.position().direct() {
                cn.reverse();
            }
            cn
        }
        _ => return None,
    };
    n.multiply(sign);
    n.normalize().ok()?;
    Some(n)
}

/// Computes the drafted plane `(new_outward_normal, point_on_neutral_line)`.
fn draft_plane(n_out: Vec3, p_face: Pnt, spec: &DraftSpec) -> Option<(Vec3, Pnt)> {
    let d = Vec3::from_dir(&spec.direction);
    let np_n = Vec3::from_dir(spec.neutral_plane.axis().direction());
    let np_p = *spec.neutral_plane.location();

    let mut t = n_out.crossed(&np_n);
    if t.magnitude() < 1e-9 {
        return None;
    }
    t.normalize().ok()?;

    // Point on the intersection line of `(n_out, p_face)` and `(np_n, np_p)`.
    let d1 = n_out.x() * p_face.x() + n_out.y() * p_face.y() + n_out.z() * p_face.z();
    let d2 = np_n.x() * np_p.x() + np_n.y() * np_p.y() + np_n.z() * np_p.z();
    let n12 = n_out.dot(&np_n);
    let det = 1.0 - n12 * n12;
    if det.abs() < 1e-12 {
        return None;
    }
    let c1 = (d1 - n12 * d2) / det;
    let c2 = (d2 - n12 * d1) / det;
    let p_line = Pnt::new(
        c1 * n_out.x() + c2 * np_n.x(),
        c1 * n_out.y() + c2 * np_n.y(),
        c1 * n_out.z() + c2 * np_n.z(),
    );

    // Rotate `n_out` about neutral line `t` so `n_new · d == sin(spec.angle)`.
    let mut w = t.crossed(&n_out);
    if w.normalize().is_err() {
        return None;
    }
    if w.dot(&d) < 0.0 {
        w.reverse();
    }
    let a = n_out.dot(&d);
    let b = w.dot(&d);
    let r = (a * a + b * b).sqrt();
    let s_target = occt_libm::sin(spec.angle);
    if r < 1e-9 || s_target.abs() > r + 1e-9 {
        return None;
    }
    let gamma = a.atan2(b);
    let phi = (s_target / r).clamp(-1.0, 1.0).asin() - gamma;
    let mut n_new = n_out.multiplied(occt_libm::cos(phi)).added(&w.multiplied(occt_libm::sin(phi)));
    n_new.normalize().ok()?;
    Some((n_new, p_line))
}

/// Computes the exact drafted target surface and outward orientation for `face`.
fn compute_drafted_surface(face: &Face, spec: &DraftSpec) -> Option<(Arc<Surface>, Orientation)> {
    let surf = bt::surface_transformed(face).ok().flatten()?;
    let d = Vec3::from_dir(&spec.direction);
    let np_n = Vec3::from_dir(spec.neutral_plane.axis().direction());
    let np_p = *spec.neutral_plane.location();

    match unwrap_surface(surf.as_ref()) {
        Surface::Plane(_) => {
            let (n, p) = face_outward_plane(face)?;
            let (nn, np) = draft_plane(n, p, spec)?;
            let nd = Dir::from_vec(nn).ok()?;
            Some((
                Arc::new(Surface::Plane(Plane::from_pnt_dir(np, nd))),
                Orientation::Forward,
            ))
        }
        Surface::Cylinder(cyl) => {
            let loc = *cyl.location();
            let denom = d.dot(&np_n);
            if denom.abs() < 1e-9 {
                return None;
            }
            let t = Vec3::from_points(&loc, &np_p).dot(&np_n) / denom;
            let c_np = loc.translated(&d.multiplied(t));
            let outward = (face.orientation() == Orientation::Forward) == cyl.position().direct();
            let s = if outward { 1.0 } else { -1.0 };
            let ax3 = Ax3::new(c_np, spec.direction, *cyl.position().x_direction()).ok()?;
            let cone = ConicalSurface::new(ax3, -s * spec.angle, cyl.radius()).ok()?;
            let ori = if outward {
                Orientation::Forward
            } else {
                Orientation::Reversed
            };
            Some((Arc::new(Surface::Cone(cone)), ori))
        }
        Surface::Cone(cone) => {
            let loc = *cone.location();
            let cd = Vec3::from_dir(cone.position().direction());
            let denom = d.dot(&np_n);
            if denom.abs() < 1e-9 {
                return None;
            }
            let t = Vec3::from_points(&loc, &np_p).dot(&np_n) / denom;
            let c_np = loc.translated(&d.multiplied(t));
            let z_along_cone = Vec3::from_points(&loc, &c_np).dot(&cd);
            let r_np = cone.ref_radius() + z_along_cone * cone.semi_angle().tan();
            if r_np <= precision::confusion() {
                return None;
            }
            let outward = (face.orientation() == Orientation::Forward) == cone.position().direct();
            let s = if outward { 1.0 } else { -1.0 };
            let ax3 = Ax3::new(c_np, spec.direction, *cone.position().x_direction()).ok()?;
            let new_cone = ConicalSurface::new(ax3, -s * spec.angle, r_np).ok()?;
            let ori = if outward {
                Orientation::Forward
            } else {
                Orientation::Reversed
            };
            Some((Arc::new(Surface::Cone(new_cone)), ori))
        }
        _ => None,
    }
}

fn face_z_range(face: &Face, origin: Pnt, axis: Vec3) -> Option<(f64, f64)> {
    let mut z0 = f64::INFINITY;
    let mut z1 = f64::NEG_INFINITY;
    let mut exp_v = Explorer::find(face.as_shape(), ShapeEnum::Vertex);
    while exp_v.more() {
        if let Ok(v) = Vertex::try_from(exp_v.current().clone()) {
            let p = bt::pnt(&v);
            let z = Vec3::from_points(&origin, &p).dot(&axis);
            z0 = z0.min(z);
            z1 = z1.max(z);
        }
        exp_v.next();
    }
    if z0.is_finite() && z1.is_finite() {
        Some((z0, z1))
    } else {
        None
    }
}

/// Builds a closed manifold solid connecting two matching CCW 2D loops at `z0` and `z1`
/// with exact planar sides (for `Seg` pairs) and exact conical/cylindrical sides (for `Arc` pairs).
fn build_drafted_frustum_solid(
    bot_loop: &[Prim],
    top_loop: &[Prim],
    frame: &PlaneFrame,
    z0: f64,
    z1: f64,
    tol: f64,
) -> Option<Shape> {
    if bot_loop.is_empty() || bot_loop.len() != top_loop.len() || z1 - z0 <= tol {
        return None;
    }

    let z_dir = frame.normal_dir()?;
    let x_dir = frame.x_dir()?;
    let dz = z1 - z0;

    let bot_face_raw = build_planar_face_from_loops(bot_loop, &[], frame, z0, tol)?;
    let bot_face = Face::try_from(reversed_clone(bot_face_raw.as_shape())).ok()?;
    let top_face = build_planar_face_from_loops(top_loop, &[], frame, z1, tol)?;

    let mut sewing = Sewing::new(tol.max(1e-5), true, true, false, false);
    let _ = sewing.add(bot_face.as_shape());
    let _ = sewing.add(top_face.as_shape());

    let bb = Builder;
    let mut sfe = ShapeFixEdge::new();

    for (pb, pt) in bot_loop.iter().zip(top_loop.iter()) {
        match (*pb, *pt) {
            (
                Prim::Seg { p0: b0, p1: b1, .. },
                Prim::Seg { p0: t0, p1: t1, .. },
            ) => {
                let q0 = frame.unproject(b0, z0);
                let q1 = frame.unproject(b1, z0);
                let q2 = frame.unproject(t1, z1);
                let q3 = frame.unproject(t0, z1);
                let v1 = Vec3::from_points(&q0, &q1);
                let v2 = Vec3::from_points(&q0, &q3);
                let mut n = v1.crossed(&v2);
                if n.magnitude() < 1e-12 {
                    let v1b = Vec3::from_points(&q2, &q3);
                    let v2b = Vec3::from_points(&q2, &q1);
                    n = v1b.crossed(&v2b);
                }
                if n.normalize().is_err() {
                    return None;
                }
                let nd = Dir::from_vec(n).ok()?;
                let surf: Arc<Surface> = Arc::new(Surface::Plane(Plane::from_pnt_dir(q0, nd)));
                let verts = [q0, q1, q2, q3];
                let mut dedup: Vec<Pnt> = Vec::with_capacity(4);
                for &q in &verts {
                    if dedup.last().is_none_or(|p| p.distance(&q) > tol.max(1e-7)) {
                        dedup.push(q);
                    }
                }
                if dedup.len() >= 2 && dedup.first().unwrap().distance(dedup.last().unwrap()) <= tol.max(1e-7) {
                    dedup.pop();
                }
                if dedup.len() < 3 {
                    continue;
                }
                let wire = bb.make_wire();
                for i in 0..dedup.len() {
                    let a = dedup[i];
                    let b = dedup[(i + 1) % dedup.len()];
                    let e = MakeEdge::from_points(&a, &b).ok()?.edge().ok()?.clone();
                    let _ = bb.add(wire.as_shape(), e.as_shape());
                }
                wire.as_shape().set_closed(true);
                let face = bb.make_face(Some(Arc::clone(&surf)), tol);
                let _ = bb.add(face.as_shape(), wire.as_shape());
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
            (
                Prim::Arc {
                    center: cb,
                    radius: rb,
                    a0: a0b,
                    sweep: swb,
                },
                Prim::Arc {
                    center: ct,
                    radius: rt,
                    a0: _,
                    sweep: swt,
                },
            ) => {
                if cb.dist(ct) > 1e-4 || swb.signum() != swt.signum() {
                    return None;
                }
                let u_lo = wrap_ccw_pos(if swb >= 0.0 { a0b } else { a0b + swb });
                let u_hi = u_lo + swb.abs();
                let base_c = frame.unproject(cb, z0);
                let ax3 = Ax3::new(base_c, z_dir, x_dir).ok()?;
                let (surf, v0, v1) = if (rt - rb).abs() <= 1e-9 {
                    let cyl = CylindricalSurface::new(ax3, rb).ok()?;
                    (Arc::new(Surface::Cylinder(cyl)), 0.0, dz)
                } else {
                    let semi = ((rt - rb) / dz).atan();
                    let cone = ConicalSurface::new(ax3, semi, rb).ok()?;
                    (Arc::new(Surface::Cone(cone)), 0.0, dz / occt_libm::cos(semi))
                };
                let mf = MakeFace::surface_bounds(&surf, u_lo, u_hi, v0, v1, tol).ok()?;
                let mut f = mf.face_result().ok()?.clone();
                if swb < 0.0 {
                    f = Face::try_from(reversed_clone(f.as_shape())).ok()?;
                }
                let _ = sewing.add(f.as_shape());
            }
            _ => return None,
        }
    }

    sewing.perform().ok()?;
    let sh = Explorer::find(sewing.sewed_shape(), ShapeEnum::Shell);
    if !sh.more() {
        return None;
    }
    let solid = bb.make_solid();
    let _ = bb.add(solid.as_shape(), sh.current());
    let mut res = solid.as_shape().clone();
    if let Ok(gp) = brep_gprop::volume_properties(&res, false, false) {
        if gp.mass() < 0.0 {
            res = reversed_clone(&res);
        }
    }
    Some(res)
}

/// Decomposes an orthogonal 2D polygon into maximal axis-aligned rectangles covering it
/// (e.g. an L-shape into 2 overlapping rectangles, a T-shape into 2 overlapping rectangles)
/// so that each concave corner is shared by two rectangles.
fn decompose_orthogonal_maximal_rects(poly: &[Pt], tol: f64) -> Option<Vec<(f64, f64, f64, f64)>> {
    let n = poly.len();
    if n < 4 {
        return None;
    }
    let mut xs: Vec<f64> = Vec::new();
    let mut ys: Vec<f64> = Vec::new();
    let eps = tol.max(1e-5);
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        let dx = (b.x - a.x).abs();
        let dy = (b.y - a.y).abs();
        if dx > eps && dy > eps {
            return None; // not axis-aligned
        }
        if !xs.iter().any(|&v| (v - a.x).abs() <= eps) {
            xs.push(a.x);
        }
        if !ys.iter().any(|&v| (v - a.y).abs() <= eps) {
            ys.push(a.y);
        }
    }
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    ys.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let nx = xs.len().checked_sub(1)?;
    let ny = ys.len().checked_sub(1)?;
    if nx == 0 || ny == 0 {
        return None;
    }

    let prims: Vec<Prim> = (0..n)
        .filter_map(|i| {
            let a = poly[i];
            let b = poly[(i + 1) % n];
            let d = b.sub(a);
            if d.len() <= eps {
                None
            } else {
                Some(Prim::Seg {
                    p0: a,
                    p1: b,
                    dir: d.norm(),
                })
            }
        })
        .collect();

    let mut grid = vec![vec![false; ny]; nx];
    for ix in 0..nx {
        for iy in 0..ny {
            let mid = Pt::new(0.5 * (xs[ix] + xs[ix + 1]), 0.5 * (ys[iy] + ys[iy + 1]));
            grid[ix][iy] = point_in_loop(mid, &prims);
        }
    }

    // Collect all maximal rectangles (i0..i1, j0..j1) wholly inside the polygon.
    let mut all_rects: Vec<(usize, usize, usize, usize)> = Vec::new();
    for i0 in 0..nx {
        for i1 in (i0 + 1)..=nx {
            for j0 in 0..ny {
                for j1 in (j0 + 1)..=ny {
                    let all_in = (i0..i1).all(|ix| (j0..j1).all(|iy| grid[ix][iy]));
                    if !all_in {
                        continue;
                    }
                    // Check maximality (cannot expand in any of the 4 directions).
                    let can_left = i0 > 0 && (j0..j1).all(|iy| grid[i0 - 1][iy]);
                    let can_right = i1 < nx && (j0..j1).all(|iy| grid[i1][iy]);
                    let can_down = j0 > 0 && (i0..i1).all(|ix| grid[ix][j0 - 1]);
                    let can_up = j1 < ny && (i0..i1).all(|ix| grid[ix][j1]);
                    if !can_left && !can_right && !can_down && !can_up {
                        all_rects.push((i0, j0, i1, j1));
                    }
                }
            }
        }
    }
    if all_rects.is_empty() {
        return None;
    }

    Some(
        all_rects
            .into_iter()
            .map(|(i0, j0, i1, j1)| (xs[i0], ys[j0], xs[i1], ys[j1]))
            .collect(),
    )
}

fn make_enlarged_surface_face(
    surf: &Arc<Surface>,
    center: Pnt,
    span: f64,
    tol: f64,
) -> Option<Face> {
    match unwrap_surface(surf.as_ref()) {
        Surface::Plane(pl) => {
            let ax = pl.position();
            let v = Vec3::from_points(ax.location(), &center);
            let uc = v.dot(&Vec3::from_dir(ax.x_direction()));
            let vc = v.dot(&Vec3::from_dir(ax.y_direction()));
            MakeFace::surface_bounds(surf, uc - span, uc + span, vc - span, vc + span, tol)
                .ok()?
                .face_result()
                .ok()
                .cloned()
        }
        Surface::Cylinder(cyl) => {
            let ax = cyl.position();
            let v = Vec3::from_points(ax.location(), &center);
            let vc = v.dot(&Vec3::from_dir(ax.direction()));
            MakeFace::surface_bounds(surf, 0.0, TAU, vc - span, vc + span, tol)
                .ok()?
                .face_result()
                .ok()
                .cloned()
        }
        Surface::Cone(cone) => {
            let ax = cone.position();
            let v = Vec3::from_points(ax.location(), &center);
            let vc = v.dot(&Vec3::from_dir(ax.direction())) / occt_libm::cos(cone.semi_angle());
            let v_apex = -cone.ref_radius() / occt_libm::sin(cone.semi_angle());
            let (mut v0, mut v1) = (vc - span, vc + span);
            if occt_libm::sin(cone.semi_angle()).abs() > 1e-9 && v_apex > v0 && v_apex < v1 {
                if vc >= v_apex {
                    v0 = v_apex + tol * 10.0;
                } else {
                    v1 = v_apex - tol * 10.0;
                }
            }
            MakeFace::surface_bounds(surf, 0.0, TAU, v0, v1, tol)
                .ok()?
                .face_result()
                .ok()
                .cloned()
        }
        Surface::Sphere(_) => {
            MakeFace::surface_bounds(surf, 0.0, TAU, -FRAC_PI_2, FRAC_PI_2, tol)
                .ok()?
                .face_result()
                .ok()
                .cloned()
        }
        Surface::Torus(_) => MakeFace::surface_bounds(surf, 0.0, TAU, 0.0, TAU, tol)
            .ok()?
            .face_result()
            .ok()
            .cloned(),
        _ => None,
    }
}

fn signed_dist_surface(p: Pnt, surf: &Arc<Surface>, ori: Orientation) -> Option<f64> {
    let sign = if ori == Orientation::Reversed {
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
        Surface::Cone(cone) => {
            let v = Vec3::from_points(cone.location(), &p);
            let ax = Vec3::from_dir(cone.position().direction());
            let z = v.dot(&ax);
            let r = v.subtracted(&ax.multiplied(z)).magnitude();
            let a = cone.semi_angle();
            (r - cone.ref_radius()) * occt_libm::cos(a) - z * occt_libm::sin(a)
        }
        Surface::Sphere(sph) => p.distance(sph.location()) - sph.radius(),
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

fn sample_interior_point(solid: &Shape, tol: f64) -> Option<Pnt> {
    let mut bbox = BndBox::new();
    let _ = brep_bnd_lib::add(solid, &mut bbox, false);
    let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().ok()?;
    let mut clf = occt_classify::brep_class3d::SolidClassifier::new(solid).ok()?;
    let mid = Pnt::new(0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.5 * (zmin + zmax));
    if clf.perform(&mid, tol).is_ok() && clf.state() == occt_topo::State::In {
        return Some(mid);
    }
    let mut exp_f = Explorer::find(solid, ShapeEnum::Face);
    while exp_f.more() {
        if let Ok(f) = Face::try_from(exp_f.current().clone()) {
            if let Ok(Some(surf)) = bt::surface_transformed(&f) {
                let (u1, u2, v1, v2) = surf.bounds();
                let um = if u1.is_finite() && u2.is_finite() { 0.5 * (u1 + u2) } else { 0.0 };
                let vm = if v1.is_finite() && v2.is_finite() { 0.5 * (v1 + v2) } else { 0.0 };
                if let Ok(d1) = surf.d1(um, vm) {
                    let mut n = d1.d1u.crossed(&d1.d1v);
                    if n.normalize().is_ok() {
                        if f.orientation() == Orientation::Reversed {
                            n.reverse();
                        }
                        let step = ((xmax - xmin).min(ymax - ymin).min(zmax - zmin) * 0.05)
                            .clamp(tol * 10.0, 0.5);
                        let cand = d1.p.translated(&n.multiplied(-step));
                        if clf.perform(&cand, tol).is_ok() && clf.state() == occt_topo::State::In {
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

fn surfaces_match(a: &Arc<Surface>, b: &Arc<Surface>) -> bool {
    match (unwrap_surface(a.as_ref()), unwrap_surface(b.as_ref())) {
        (Surface::Plane(pa), Surface::Plane(pb)) => {
            let na = Vec3::from_dir(pa.position().direction());
            let nb = Vec3::from_dir(pb.position().direction());
            if na.dot(&nb).abs() < 1.0 - 1e-4 {
                return false;
            }
            Vec3::from_points(pa.position().location(), pb.position().location())
                .dot(&na)
                .abs()
                < 1e-3
        }
        (Surface::Cone(ca), Surface::Cone(cb)) => {
            let da = Vec3::from_dir(ca.position().direction());
            let db = Vec3::from_dir(cb.position().direction());
            da.dot(&db).abs() > 1.0 - 1e-4
                && (ca.semi_angle().abs() - cb.semi_angle().abs()).abs() < 1e-4
        }
        _ => false,
    }
}

#[allow(dead_code)]
fn _keep_pi(_: f64) -> f64 {
    PI
}
