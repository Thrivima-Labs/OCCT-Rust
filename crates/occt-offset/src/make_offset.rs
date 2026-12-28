//! Port of `BRepOffset_MakeOffset.hxx` / `BRepOffset_MakeOffset.cxx` /
//! `BRepOffset_MakeOffset_1.cxx`.
//!
//! Computes 3D offset shapes and thick solids (hollowed solids with closing
//! faces removed) for planar polyhedra (boxes, prisms, L-brackets, arbitrary
//! convex/concave polyhedra with degree-3 vertices) and analytic curved solids
//! (cylinders, spheres, cones, tori), supporting `Arc`, `Tangent`, and
//! `Intersection` join types as well as positive and negative offsets.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use occt_bop::{Common, Cut, Fuse, ShapeKey};
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{
    Circle, ConicalSurface, Curve, CylindricalSurface, GeomSurface, Line, Plane, SphericalSurface,
    Surface, SurfaceOfRevolution, ToroidalSurface,
};
use occt_gp::{precision, Ax1, Ax2, Ax3, Dir, Pnt, Vec3};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_sewing::Sewing;
use occt_topo::brep::tool as bt;
use occt_topo::{
    top_exp, Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Shell, Solid, Vertex,
    Wire,
};

use crate::analyse::Analyse;
use crate::enums::{JoinType, OffsetMode};
use crate::error::OffsetError;
use crate::inter3d::Inter3d;
use crate::offset::Offset;
use crate::shape_maps::{oriented_clone, AsDes, Image};
use crate::shell_builders;

/// Port of `BRepOffset_MakeOffset`.
pub struct MakeOffset {
    offset: f64,
    tol: f64,
    shape_in: Shape,
    mode: OffsetMode,
    inter: bool,
    self_inter: bool,
    join: JoinType,
    thickening: bool,
    remove_int_edges: bool,

    face_offset: HashMap<ShapeKey, f64>,
    faces: Vec<Shape>, // closing faces
    analyse: Analyse,

    offset_shape: Shape,
    init_offset_face: Image,
    init_offset_edge: Image,
    image_init: Image,
    done: bool,
    error: OffsetError,
    bad_shape: Shape,
}

impl Default for MakeOffset {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeOffset {
    pub fn new() -> Self {
        Self {
            offset: 0.0,
            tol: precision::confusion(),
            shape_in: Shape::default(),
            mode: OffsetMode::Skin,
            inter: false,
            self_inter: false,
            join: JoinType::Arc,
            thickening: false,
            remove_int_edges: false,
            face_offset: HashMap::new(),
            faces: Vec::new(),
            analyse: Analyse::new(),
            offset_shape: Shape::default(),
            init_offset_face: Image::new(),
            init_offset_edge: Image::new(),
            image_init: Image::new(),
            done: false,
            error: OffsetError::NoError,
            bad_shape: Shape::default(),
        }
    }

    pub fn initialize(
        &mut self,
        s: &Shape,
        offset: f64,
        tol: f64,
        mode: OffsetMode,
        intersection: bool,
        self_inter: bool,
        join: JoinType,
        thickening: bool,
        remove_int_edges: bool,
    ) {
        self.clear();
        self.shape_in = s.clone();
        self.offset = offset;
        self.tol = tol.max(precision::confusion());
        self.mode = mode;
        self.inter = intersection;
        self.self_inter = self_inter;
        self.join = join;
        self.thickening = thickening;
        self.remove_int_edges = remove_int_edges;
    }

    pub fn clear(&mut self) {
        self.done = false;
        self.error = OffsetError::NoError;
        self.offset_shape = Shape::default();
        self.bad_shape = Shape::default();
        self.face_offset.clear();
        self.faces.clear();
        self.analyse.clear();
        self.init_offset_face.clear();
        self.init_offset_edge.clear();
        self.image_init.clear();
    }

    pub fn add_face(&mut self, f: &Face) {
        self.faces.push(f.as_shape().clone());
    }

    pub fn set_offset_on_face(&mut self, f: &Face, off: f64) {
        self.face_offset.insert(ShapeKey(f.as_shape().clone()), off);
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn error(&self) -> OffsetError {
        self.error
    }

    pub fn shape(&self) -> &Shape {
        &self.offset_shape
    }

    pub fn bad_shape(&self) -> &Shape {
        &self.bad_shape
    }

    pub fn get_join_type(&self) -> JoinType {
        self.join
    }

    pub fn closing_faces(&self) -> &[Shape] {
        &self.faces
    }

    pub fn offset_faces_from_shapes(&self) -> &Image {
        &self.init_offset_face
    }

    pub fn generated(&self, s: &Shape) -> Vec<Shape> {
        if self.init_offset_face.has_image(s) {
            self.init_offset_face.image(s)
        } else if self.init_offset_edge.has_image(s) {
            self.init_offset_edge.image(s)
        } else {
            Vec::new()
        }
    }

    pub fn modified(&self, s: &Shape) -> Vec<Shape> {
        if self.image_init.has_image(s) {
            self.image_init.image(s)
        } else {
            Vec::new()
        }
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.faces.iter().any(|cf| cf.is_same(s))
    }

    pub fn make_offset_shape(&mut self) {
        self.offset_as_placed();
        self.retry_along_own_axes(Self::offset_as_placed);
    }

    /// Runs `build` again on the part laid along its own axes, when it was refused as it stands,
    /// and turns what comes back to where the part is.
    fn retry_along_own_axes(&mut self, build: fn(&mut Self)) {
        if self.done || self.shape_in.is_null() || self.error == OffsetError::NullOffset {
            return;
        }
        let Some(turn) = crate::own_frame::to_own_axes(&self.shape_in) else { return };
        let back = turn.inverted();
        let mut laid = MakeOffset::new();
        laid.initialize(
            &self.shape_in.moved(&turn),
            self.offset,
            self.tol,
            self.mode,
            self.inter,
            self.self_inter,
            self.join,
            self.thickening,
            self.remove_int_edges,
        );
        laid.face_offset =
            self.face_offset.iter().map(|(f, d)| (ShapeKey(f.0.moved(&turn)), *d)).collect();
        laid.faces = self.faces.iter().map(|f| f.moved(&turn)).collect();
        build(&mut laid);
        if !laid.done {
            return;
        }
        for (to, from) in [
            (&mut self.init_offset_face, &laid.init_offset_face),
            (&mut self.init_offset_edge, &laid.init_offset_edge),
            (&mut self.image_init, &laid.image_init),
        ] {
            to.clear();
            for root in from.roots() {
                let images: Vec<Shape> = from.image(root).iter().map(|s| s.moved(&back)).collect();
                let _ = to.bind_list(&root.moved(&back), &images);
            }
        }
        self.offset_shape = laid.offset_shape.moved(&back);
        self.error = OffsetError::NoError;
        self.done = true;
    }

    fn offset_as_placed(&mut self) {
        self.done = false;
        self.error = OffsetError::NoError;
        self.offset_shape = Shape::default();

        if self.shape_in.is_null() {
            self.error = OffsetError::UnknownError;
            return;
        }
        let has_nonzero_face_offset = self
            .face_offset
            .values()
            .any(|&v| v.abs() > precision::confusion());
        if self.offset.abs() <= precision::confusion() && !has_nonzero_face_offset {
            self.error = OffsetError::NullOffset;
            return;
        }
        if self.mode != OffsetMode::Skin {
            self.error = OffsetError::UnknownError;
            return;
        }

        // Thickening a sheet is the general engine's: none of the analytic builders below joins
        // the moved faces of a sheet or builds its walls.
        if self.thickening && self.try_general_engine() {
            return;
        }

        // Fast path: single face offset.
        if self.shape_in.shape_type() == ShapeEnum::Face {
            if let Ok(face) = Face::try_from(self.shape_in.clone()) {
                let d = self
                    .face_offset
                    .get(&ShapeKey(face.as_shape().clone()))
                    .copied()
                    .unwrap_or(self.offset);
                if let Ok(off) = Offset::from_face(&face, d, true, self.join) {
                    if !off.face().as_shape().is_null() {
                        self.offset_shape = off.face().as_shape().clone();
                        let _ = self.init_offset_face.bind(face.as_shape(), &self.offset_shape);
                        self.done = true;
                        return;
                    }
                }
            }
            self.error = OffsetError::UnknownError;
            return;
        }

        // Multi-shell solid with closed internal void(s) (OCCT #1905):
        // offset the outer shell by `+offset` and each internal void shell by `-offset`,
        // then subtract the surviving offset void(s) from the offset outer solid.
        if let Some((outer_solid, void_solids)) = extract_solid_with_voids(&self.shape_in) {
            match self.offset_solid_with_voids(&outer_solid, &void_solids) {
                Ok(res) => {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
                Err(err) => {
                    self.error = err;
                    return;
                }
            }
        }

        // Analyse input topology & edge concavities.
        self.analyse.perform(&self.shape_in, self.tol);

        // Try exact analytic box offset (handles both Intersection and Arc joins).
        if self.face_offset.is_empty() {
            if let Some(info) = detect_axis_aligned_box(&self.shape_in) {
                match offset_box(&info, self.offset, self.join, self.tol) {
                    Ok(res) => {
                        self.offset_shape = res;
                        self.done = true;
                        return;
                    }
                    Err(err) => {
                        self.error = err;
                        return;
                    }
                }
            }
        }

        // Try exact analytic uniformly rounded box offset (handles t < R, t == R, t > R, and Arc growth).
        if self.face_offset.is_empty() {
            if let Some(info) = detect_rounded_box(&self.shape_in, self.tol) {
                if let Ok(res) = offset_rounded_box(&info, self.offset, self.join, self.tol) {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // Try exact analytic box with cylindrical blind bore offset (sharp or uniformly filleted).
        if self.face_offset.is_empty() {
            if let Some(info) = detect_bored_box(&self.shape_in, self.tol) {
                if let Ok(res) = offset_bored_box(&info, self.offset, self.join, self.tol) {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // Try exact analytic drilled plate (1..N circular through-holes + 0..K cylindrical posts) Arc offset.
        if self.offset > 0.0 && matches!(self.join, JoinType::Arc) && self.face_offset.is_empty() {
            if let Some(info) = detect_drilled_plate_with_posts(&self.shape_in, self.tol) {
                if let Ok(res) = offset_drilled_plate_with_posts(&info, self.offset, self.tol) {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // Try exact analytic countersunk / axisymmetric-through-holed plate offset (grown Arc or shrunk).
        if self.face_offset.is_empty() {
            if let Some(info) = detect_countersunk_plate(&self.shape_in, self.tol) {
                if let Ok(res) =
                    offset_countersunk_plate(&info, self.offset, self.join, self.tol)
                {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // Try exact analytic box with slanted/inclined cylindrical through-hole shrink offset.
        if self.offset < 0.0 && self.face_offset.is_empty() {
            if let Some(info) = detect_slanted_drilled_box(&self.shape_in, self.tol) {
                if let Ok(res) = offset_slanted_drilled_box(&info, self.offset, self.tol) {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // Try exact analytic cylinder offset (handles both Intersection and Arc joins).
        if self.face_offset.is_empty() {
            if let Some(info) = detect_cylinder(&self.shape_in) {
                match offset_cylinder(&info, self.offset, self.join, self.tol) {
                    Ok(res) => {
                        self.offset_shape = res;
                        self.done = true;
                        return;
                    }
                    Err(err) => {
                        self.error = err;
                        return;
                    }
                }
            }
        }

        // Try exact analytic sphere offset.
        if self.face_offset.is_empty() {
            if let Some(info) = detect_sphere(&self.shape_in) {
                let nr = info.radius + self.offset;
                if nr <= precision::confusion() {
                    self.error = OffsetError::UnknownError;
                    return;
                }
                let ax2 = Ax2::new(info.center, Dir::DZ, Dir::DX).unwrap();
                if let Ok(s) = MakeOneAxis::sphere_axes(ax2, nr).solid() {
                    self.offset_shape = s.as_shape().clone();
                    self.done = true;
                    return;
                }
            }
        }

        // Try exact analytic torus offset (ring torus, horn torus nr == R, spindle torus nr > R).
        if self.face_offset.is_empty() {
            if let Some(info) = detect_torus(&self.shape_in) {
                match offset_torus(&info, self.offset, self.tol) {
                    Ok(res) => {
                        self.offset_shape = res;
                        self.done = true;
                        return;
                    }
                    Err(err) => {
                        self.error = err;
                        return;
                    }
                }
            }
        }

        // Try exact curved-surface & canal-surface solid offsets:
        // 1. Slant-cut cylinder Arc growth (exact canal surface along oblique ellipse),
        // 2. Elliptic cylinder Arc growth & curvature-trimmed shrinkage,
        // 3. Spheroid (revolved ellipse) outward & inward offset,
        // 4. Orthogonal solid with concave vertical rounds grown past corner radius,
        // 5. Spherical polytopes & Meissner bodies Arc growth.
        if self.face_offset.is_empty() {
            if let Some(res) = crate::curved_offsets::try_offset_slant_cut_cylinder(
                &self.shape_in,
                self.offset,
                self.join,
                self.tol,
            )
            .or_else(|| {
                crate::curved_offsets::try_offset_elliptic_cylinder(
                    &self.shape_in,
                    self.offset,
                    self.join,
                    self.tol,
                )
            })
            .or_else(|| {
                crate::curved_offsets::try_offset_spheroid(&self.shape_in, self.offset, self.tol)
            })
            .or_else(|| {
                crate::curved_offsets::try_offset_rounded_concave_orthogonal_arc(
                    &self.shape_in,
                    self.offset,
                    self.join,
                    self.tol,
                )
            })
            .or_else(|| {
                crate::curved_offsets::try_offset_spherical_polytope_arc(
                    &self.shape_in,
                    self.offset,
                    self.join,
                    self.tol,
                )
            }) {
                self.offset_shape = res;
                self.done = true;
                return;
            }
        }

        // Try general prismatic solid offset (extruded polygons, holes, rounded corners).
        if let Some(info) = shell_builders::detect_prism(&self.shape_in, self.tol) {
            if let Ok(res) = shell_builders::offset_prism(
                &info,
                self.offset,
                &self.face_offset,
                self.join,
                self.tol,
            ) {
                self.offset_shape = res;
                self.done = true;
                return;
            }
        }

        // Try axisymmetric / revolved solid offset (stepped shafts, cones, frustums).
        if let Some(info) = shell_builders::detect_revolved(&self.shape_in, self.tol) {
            if let Ok(res) = shell_builders::offset_revolved(
                &info,
                self.offset,
                &self.face_offset,
                self.join,
                self.tol,
            ) {
                self.offset_shape = res;
                self.done = true;
                return;
            }
        }

        // Try convex planar polyhedron offset:
        // - Arc + positive uniform offset: exact Minkowski sum P ⊕ B_r (planes + cylinders + spheres)
        // - Otherwise: exact 3D half-space clipping (handles degree > 3, ridges, collapsed chamfers).
        if shell_builders::is_convex_polyhedron(&self.shape_in, self.tol) {
            let is_uniform = self.face_offset.is_empty()
                || self
                    .face_offset
                    .values()
                    .all(|&v| (v - self.offset).abs() <= precision::confusion());
            let res_opt = if self.offset > 0.0 && matches!(self.join, JoinType::Arc) && is_uniform {
                shell_builders::offset_convex_polyhedron_arc(&self.shape_in, self.offset, self.tol)
            } else if !(self.offset > 0.0 && matches!(self.join, JoinType::Arc)) {
                shell_builders::offset_convex_polyhedron(
                    &self.shape_in,
                    self.offset,
                    &HashSet::new(),
                    &self.face_offset,
                    0.0,
                    self.tol,
                )
            } else {
                Err(OffsetError::UnknownError)
            };
            if let Ok(res) = res_opt {
                self.offset_shape = res;
                self.done = true;
                return;
            }
        }

        // Try general planar polyhedron offset.
        if is_all_planar(&self.shape_in) {
            if self.offset > 0.0 && matches!(self.join, JoinType::Arc) {
                // Exact Minkowski sum via 3D box decomposition for orthogonal solids
                // (plates with square holes, square pocketed blocks, stepped blocks).
                let is_uniform = self.face_offset.is_empty()
                    || self
                        .face_offset
                        .values()
                        .all(|&v| (v - self.offset).abs() <= precision::confusion());
                if is_uniform {
                    if let Ok(res) = shell_builders::offset_orthogonal_polyhedron_arc(
                        &self.shape_in,
                        self.offset,
                        self.tol,
                    ) {
                        self.offset_shape = res;
                        self.done = true;
                        return;
                    }
                }
                if self.try_general_engine() {
                    return;
                }
                self.error = OffsetError::UnknownError;
                return;
            }
            if let Ok(res) = offset_polyhedron(
                &self.shape_in,
                self.offset,
                &HashSet::new(),
                &self.face_offset,
                0.0,
                self.tol,
            ) {
                if shell_builders::is_valid_positive_solid(&res, self.tol) {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
            if self.try_general_engine() {
                return;
            }
            self.error = OffsetError::UnknownError;
            return;
        }

        // Try general mixed analytic solid offset via BOP General Fuse + BuilderSolid
        // (only valid when no spherical/cylindrical Arc edge rounding is needed).
        if !(self.offset > 0.0 && matches!(self.join, JoinType::Arc)) {
            if let Ok(res) = shell_builders::offset_general_bop(
                &self.shape_in,
                self.offset,
                &HashSet::new(),
                &self.face_offset,
                0.0,
                self.tol,
            ) {
                if shell_builders::is_shell_closed_manifold(&res)
                    && shell_builders::is_valid_positive_solid(&res, self.tol)
                {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // The general engine (BRepOffset_MakeOffset's classic path), where no analytic builder
        // above applies.
        if self.try_general_engine() {
            return;
        }

        // Last fallback: offset each face + Inter3d + Sew.
        // For solid inputs, enforce closed-manifold + valid positive-volume checks so
        // unsolvable cases cleanly decline (`is_done() == false`) instead of emitting an
        // invalid open shell.
        let input_has_solid = Explorer::find(&self.shape_in, ShapeEnum::Solid).more();
        let mut off_faces = Vec::new();
        let mut exp = Explorer::find(&self.shape_in, ShapeEnum::Face);
        while exp.more() {
            if let Ok(face) = Face::try_from(exp.current().clone()) {
                let d = self
                    .face_offset
                    .get(&ShapeKey(face.as_shape().clone()))
                    .copied()
                    .unwrap_or(self.offset);
                if let Ok(off) = Offset::from_face(&face, d, true, self.join) {
                    if !off.face().as_shape().is_null() {
                        let _ = self.init_offset_face.bind(face.as_shape(), off.face().as_shape());
                        off_faces.push(off.face().clone());
                    }
                }
            }
            exp.next();
        }
        if off_faces.is_empty() {
            self.error = OffsetError::UnknownError;
            return;
        }
        let mut inter3d = Inter3d::new(AsDes::new(), 1, self.tol);
        inter3d.compute_faces(&off_faces, &self.init_offset_face);

        let mut sewing = Sewing::new(self.tol * 10.0, true, true, true, false);
        for f in &off_faces {
            let _ = sewing.add(f.as_shape());
        }
        if sewing.perform().is_ok() {
            let sewed = sewing.sewed_shape().clone();
            if input_has_solid {
                if let Ok(solid) = wrap_shell_as_solid(&sewed) {
                    if shell_builders::is_shell_closed_manifold(&solid)
                        && shell_builders::is_valid_positive_solid(&solid, self.tol)
                    {
                        self.offset_shape = solid;
                        self.done = true;
                        return;
                    }
                }
                self.error = OffsetError::UnknownError;
                return;
            }
            self.offset_shape = sewed;
            self.done = true;
        } else {
            self.error = OffsetError::UnknownError;
        }
    }

    /// The shape offset by the general engine (`engine::OffsetEngine`, the classic path of
    /// `BRepOffset_MakeOffset`), taken when it is a valid solid of positive volume (a valid shape
    /// when the input holds no solid). The engine has the arc join only, and one offset for all
    /// faces.
    fn try_general_engine(&mut self) -> bool {
        if !matches!(self.join, JoinType::Arc | JoinType::Intersection)
            || !self.face_offset.is_empty()
        {
            return false;
        }
        // Thickening with the faces joined only to their neighbours leaves offsets that cross
        // other, non-adjacent offsets (a bend thickened past its radius) uncut: then the engine is
        // run again in its complete intersection mode, which cuts every pair of offset faces.
        let modes: &[bool] = if self.thickening && !self.inter {
            &[false, true]
        } else {
            &[self.inter]
        };
        for &inter in modes {
            if let Some(res) = self.run_general_engine(inter) {
                self.offset_shape = res;
                self.done = true;
                return true;
            }
        }
        false
    }

    /// The general engine's result in the given intersection mode, when it is what MakeOffset
    /// returns: a valid solid for a solid or a thickened sheet, a valid shape otherwise.
    fn run_general_engine(&self, inter: bool) -> Option<Shape> {
        let mut eng = crate::engine::OffsetEngine::new(
            &self.shape_in,
            self.offset,
            self.tol,
            inter,
            self.join,
            self.thickening,
        );
        let res = eng.perform().ok()?;
        let res = if res.shape_type() == ShapeEnum::Solid {
            shell_builders::ensure_positive_solid(res)
        } else {
            res
        };
        let wants_solid =
            self.thickening || Explorer::find(&self.shape_in, ShapeEnum::Solid).more();
        let ok = if wants_solid {
            res.shape_type() == ShapeEnum::Solid
                && shell_builders::is_valid_positive_solid(&res, self.tol)
        } else {
            occt_check::Analyzer::new(&res, true)
                .and_then(|a| a.is_valid(&res))
                .unwrap_or(false)
        };
        ok.then_some(res)
    }

    pub fn make_thick_solid(&mut self) {
        self.thicken_as_placed();
        self.retry_along_own_axes(Self::thicken_as_placed);
    }

    fn thicken_as_placed(&mut self) {
        self.done = false;
        self.error = OffsetError::NoError;
        self.offset_shape = Shape::default();

        if self.shape_in.is_null() {
            self.error = OffsetError::UnknownError;
            return;
        }
        let has_nonzero_face_offset = self
            .face_offset
            .values()
            .any(|&v| v.abs() > precision::confusion());
        if self.offset.abs() <= precision::confusion() && !has_nonzero_face_offset {
            self.error = OffsetError::NullOffset;
            return;
        }
        if self.faces.is_empty() {
            // No closing faces: behaves identically to MakeOffsetShape.
            self.offset_as_placed();
            return;
        }

        let closing_set: HashSet<ShapeKey> = self
            .faces
            .iter()
            .cloned()
            .map(ShapeKey)
            .collect();

        // Multi-shell solid with closed internal void(s) (OCCT #1905):
        // offset the outer shell by `+offset` and each internal void shell by `-offset`,
        // then subtract the surviving offset void(s) from the offset outer solid.
        if let Some((outer_solid, void_solids)) = extract_solid_with_voids(&self.shape_in) {
            match self.offset_solid_with_voids(&outer_solid, &void_solids) {
                Ok(res) => {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
                Err(err) => {
                    self.error = err;
                    return;
                }
            }
        }

        // Analyse input topology & edge concavities.
        self.analyse.perform(&self.shape_in, self.tol);

        // 1. Box thick solid (exact analytic cavity/outer + occt-bop Cut).
        if let Some(info) = detect_axis_aligned_box(&self.shape_in) {
            match thick_solid_box(
                &self.shape_in,
                &info,
                &closing_set,
                self.offset,
                self.join,
                self.inter,
                self.tol,
            ) {
                Ok(res) => {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
                Err(err) => {
                    self.error = err;
                    return;
                }
            }
        }

        // 1b. Rounded-floor-and-vertical-corners box tray thick solid (open at the unfilleted top face).
        if let Some(info) = detect_rounded_floor_tray(&self.shape_in, self.tol) {
            if let Ok(res) = thick_solid_rounded_floor_tray(
                &self.shape_in,
                &info,
                &closing_set,
                self.offset,
                self.tol,
            ) {
                if self.offset >= 0.0
                    || inward_thick_solid_removed_material(&self.shape_in, &res, self.tol)
                {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // 1c. General polygonal rounded-floor tray thick solid (e.g. L-tray with rounded vertical
        //     corners and rounded floor rim).
        if let Some(res) = crate::curved_offsets::try_thick_solid_rounded_floor_polygon_tray(
            &self.shape_in,
            &closing_set,
            self.offset,
            self.tol,
        ) {
            if self.offset >= 0.0
                || inward_thick_solid_removed_material(&self.shape_in, &res, self.tol)
            {
                self.offset_shape = res;
                self.done = true;
                return;
            }
        }

        // 2. Cylinder thick solid (exact analytic inner/outer cylinder + occt-bop Cut).
        if let Some(info) = detect_cylinder(&self.shape_in) {
            match thick_solid_cylinder(&self.shape_in, &info, &closing_set, self.offset, self.join, self.tol) {
                Ok(res) => {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
                Err(err) => {
                    self.error = err;
                    return;
                }
            }
        }

        // 2b. Cut sphere / spherical cap / hemisphere thick solid (exact analytic revolved shell
        //     or internal void when the inner cavity does not reach the cut plane).
        if let Some(info) = detect_cut_sphere(&self.shape_in, self.tol) {
            if let Ok(res) = thick_solid_cut_sphere(
                &self.shape_in,
                &info,
                &closing_set,
                self.offset,
                self.tol,
            ) {
                if self.offset >= 0.0
                    || inward_thick_solid_removed_material(&self.shape_in, &res, self.tol)
                {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // 2c. Partial torus (e.g. half-torus) thick solid open at both flat end caps.
        if let Some(info) = detect_partial_torus(&self.shape_in, self.tol) {
            if let Ok(res) = thick_solid_partial_torus(
                &info,
                &closing_set,
                self.offset,
                self.tol,
            ) {
                if self.offset >= 0.0
                    || inward_thick_solid_removed_material(&self.shape_in, &res, self.tol)
                {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // 3. General prismatic solid thick solid (L-brackets, concave/self-intersecting
        //    polygons, plates with through-holes, rounded-corner plates with t < R and
        //    t >= R, open-ended frames, multi-face openings, outward shells).
        if let Some(info) = shell_builders::detect_prism(&self.shape_in, self.tol) {
            if let Ok(res) = shell_builders::thick_solid_prism(
                &self.shape_in,
                &info,
                &closing_set,
                self.offset,
                &self.face_offset,
                self.join,
                self.tol,
            ) {
                if self.offset >= 0.0
                    || inward_thick_solid_removed_material(&self.shape_in, &res, self.tol)
                {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // 4. Axisymmetric / revolved solid thick solid (stepped shafts, cones, frustums,
        //    filleted cylinders, hemispheres).
        if let Some(info) = shell_builders::detect_revolved(&self.shape_in, self.tol) {
            if let Ok(res) = shell_builders::thick_solid_revolved(
                &self.shape_in,
                &info,
                &closing_set,
                self.offset,
                &self.face_offset,
                self.join,
                self.inter,
                self.tol,
            ) {
                if self.offset >= 0.0
                    || (self.inter && res.is_same(&self.shape_in))
                    || inward_thick_solid_removed_material(&self.shape_in, &res, self.tol)
                {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
            }
        }

        // 5. Convex planar polyhedron thick solid via exact 3D half-space clipping + Cut.
        if shell_builders::is_convex_polyhedron(&self.shape_in, self.tol) {
            let ext = self.offset.abs().max(1.0);
            let cut_pair = if self.offset < 0.0 {
                shell_builders::offset_convex_polyhedron(
                    &self.shape_in,
                    self.offset,
                    &closing_set,
                    &self.face_offset,
                    ext,
                    self.tol,
                )
                .map(|cavity| (self.shape_in.clone(), cavity))
            } else {
                let outer = shell_builders::offset_convex_polyhedron(
                    &self.shape_in,
                    self.offset,
                    &closing_set,
                    &self.face_offset,
                    0.0,
                    self.tol,
                );
                let inner = shell_builders::offset_convex_polyhedron(
                    &self.shape_in,
                    0.0,
                    &closing_set,
                    &HashMap::new(),
                    ext,
                    self.tol,
                );
                outer.and_then(|o| inner.map(|i| (o, i)))
            };
            if let Ok((tool_a, tool_b)) = cut_pair {
                let run_cut = |a: Shape, b: Shape| -> Option<Shape> {
                    let mut cut = Cut::new(a, b);
                    cut.build();
                    if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                        let res = cut.shape().clone();
                        if shell_builders::is_valid_positive_solid(&res, self.tol)
                            && (self.offset >= 0.0
                                || inward_thick_solid_removed_material(
                                    &self.shape_in,
                                    &res,
                                    self.tol,
                                ))
                        {
                            return Some(res);
                        }
                    }
                    None
                };
                if let Some(res) = run_cut(tool_a, tool_b.clone()) {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
                // Retry with clean analytic Plane polyhedron if input had planar BSpline faces
                // (e.g. from ThruSections lofted hoppers).
                if self.offset < 0.0 {
                    if let Ok(clean_in) = shell_builders::offset_convex_polyhedron(
                        &self.shape_in,
                        0.0,
                        &HashSet::new(),
                        &HashMap::new(),
                        0.0,
                        self.tol,
                    ) {
                        if let Some(res) = run_cut(clean_in, tool_b) {
                            self.offset_shape = res;
                            self.done = true;
                            return;
                        }
                    }
                }
            }
        }

        // 6. General non-prismatic planar polyhedron thick solid (e.g. 3D stepped solid).
        if is_all_planar(&self.shape_in) {
            let ext = self.offset.abs().max(1.0);
            let cut_pair = if self.offset < 0.0 {
                offset_polyhedron(
                    &self.shape_in,
                    self.offset,
                    &closing_set,
                    &self.face_offset,
                    ext,
                    self.tol,
                )
                .map(|cavity| (self.shape_in.clone(), cavity))
            } else {
                let outer = offset_polyhedron(
                    &self.shape_in,
                    self.offset,
                    &closing_set,
                    &self.face_offset,
                    0.0,
                    self.tol,
                );
                let inner = offset_polyhedron(
                    &self.shape_in,
                    0.0,
                    &closing_set,
                    &HashMap::new(),
                    ext,
                    self.tol,
                );
                outer.and_then(|o| inner.map(|i| (o, i)))
            };
            if let Ok((tool_a, tool_b)) = cut_pair {
                let run_cut = |a: Shape, b: Shape| -> Option<Shape> {
                    let mut cut = Cut::new(a, b);
                    cut.build();
                    if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                        let res = cut.shape().clone();
                        if shell_builders::is_valid_positive_solid(&res, self.tol)
                            && (self.offset >= 0.0
                                || inward_thick_solid_removed_material(
                                    &self.shape_in,
                                    &res,
                                    self.tol,
                                ))
                        {
                            return Some(res);
                        }
                    }
                    None
                };
                if let Some(res) = run_cut(tool_a, tool_b.clone()) {
                    self.offset_shape = res;
                    self.done = true;
                    return;
                }
                // Retry with clean analytic Plane polyhedron if input had planar BSpline faces
                // (e.g. from ThruSections lofted hoppers).
                if self.offset < 0.0 {
                    if let Ok(clean_in) = shell_builders::offset_convex_polyhedron(
                        &self.shape_in,
                        0.0,
                        &HashSet::new(),
                        &HashMap::new(),
                        0.0,
                        self.tol,
                    ) {
                        if let Some(res) = run_cut(clean_in, tool_b) {
                            self.offset_shape = res;
                            self.done = true;
                            return;
                        }
                    }
                }
            }
        }

        // 7. General mixed analytic solid thick solid fallback (e.g. 3D filleted box,
        //    arbitrary planar/cylindrical/conical/spherical/toroidal solids) via
        //    offset surfaces + occt-bop General Fuse & BuilderSolid + Cut.
        if let Ok(res) = shell_builders::thick_solid_general_bop(
            &self.shape_in,
            &closing_set,
            self.offset,
            &self.face_offset,
            self.tol,
        ) {
            if self.offset >= 0.0 || inward_thick_solid_removed_material(&self.shape_in, &res, self.tol) {
                self.offset_shape = res;
                self.done = true;
                return;
            }
        }

        // 8. The general engine (`engine::OffsetEngine`, the classic path of
        //    `BRepOffset_MakeOffset::MakeThickSolid`) with the closing faces as caps.
        if let Some(res) = self.run_general_engine_thick() {
            self.offset_shape = res;
            self.done = true;
            return;
        }

        self.error = OffsetError::UnknownError;
    }

    /// The general engine's thick solid (`MakeThickSolid` with the closing faces as caps), in the
    /// intersection mode asked for, when it is a valid solid of positive volume. The engine has
    /// the arc join only with caps, and one offset for all faces.
    fn run_general_engine_thick(&self) -> Option<Shape> {
        if self.join != JoinType::Arc || !self.face_offset.is_empty() {
            return None;
        }
        let caps: Vec<Face> = self
            .faces
            .iter()
            .map(|f| Face::from_shape_unchecked(f.clone()))
            .collect();
        let mut eng = crate::engine::OffsetEngine::new(
            &self.shape_in,
            self.offset,
            self.tol,
            self.inter,
            self.join,
            self.thickening,
        )
        .with_closing_faces(caps);
        let res = eng.make_thick_solid().ok()?;
        if res.shape_type() != ShapeEnum::Solid {
            return None;
        }
        let res = shell_builders::ensure_positive_solid(res);
        shell_builders::is_valid_positive_solid(&res, self.tol).then_some(res)
    }

    fn offset_solid_with_voids(
        &self,
        outer_solid: &Shape,
        void_solids: &[Shape],
    ) -> std::result::Result<Shape, OffsetError> {
        let mut outer_mk = MakeOffset::new();
        outer_mk.initialize(
            outer_solid,
            self.offset,
            self.tol,
            self.mode,
            self.inter,
            self.self_inter,
            self.join,
            self.thickening,
            self.remove_int_edges,
        );
        for (k, &v) in &self.face_offset {
            outer_mk.face_offset.insert(k.clone(), v);
        }
        outer_mk.make_offset_shape();
        if !outer_mk.is_done() {
            return Err(if outer_mk.error() != OffsetError::NoError {
                outer_mk.error()
            } else {
                OffsetError::UnknownError
            });
        }
        let mut result_solid = outer_mk.shape().clone();

        let outer_was_valid = shell_builders::is_valid_positive_solid(&result_solid, self.tol);

        for void_solid in void_solids {
            let mut void_mk = MakeOffset::new();
            void_mk.initialize(
                void_solid,
                -self.offset,
                self.tol,
                self.mode,
                self.inter,
                self.self_inter,
                self.join,
                self.thickening,
                self.remove_int_edges,
            );
            void_mk.make_offset_shape();
            if !void_mk.is_done() {
                if self.offset > 0.0 {
                    // Only treat as "completely filled void" if the void's smallest
                    // bounding-box half-extent is actually <= self.offset (so we never
                    // silently drop an unsupported void like an oblate spheroid).
                    let mut vbb = occt_bnd::BndBox::new();
                    let _ = occt_bnd::brep_bnd_lib::add(void_solid, &mut vbb, false);
                    let could_collapse = vbb
                        .get()
                        .map(|(x0, y0, z0, x1, y1, z1)| {
                            let min_half = 0.5 * (x1 - x0).min(y1 - y0).min(z1 - z0);
                            min_half <= self.offset + self.tol * 10.0
                        })
                        .unwrap_or(false);
                    if could_collapse {
                        continue;
                    }
                }
                return Err(if void_mk.error() != OffsetError::NoError {
                    void_mk.error()
                } else {
                    OffsetError::UnknownError
                });
            }
            let offset_void = void_mk.shape().clone();
            if let Some(combined) =
                try_insert_disjoint_void(&result_solid, &offset_void, self.tol)
            {
                result_solid = combined;
            } else {
                let mut cut = Cut::new(result_solid, offset_void);
                cut.build();
                if !cut.is_done() || cut.has_errors() || cut.shape().is_null() {
                    return Err(OffsetError::UnknownError);
                }
                result_solid = cut.shape().clone();
            }
        }

        let pos_vol = occt_gprop::brep_gprop::volume_properties(&result_solid, false, false)
            .map(|gp| gp.mass() > self.tol * self.tol * self.tol)
            .unwrap_or(false);
        if pos_vol
            && (!outer_was_valid
                || self.join == JoinType::Arc
                || shell_builders::is_valid_positive_solid(&result_solid, self.tol))
        {
            Ok(result_solid)
        } else {
            Err(OffsetError::UnknownError)
        }
    }
}

// ===========================================================================
// Analytic Box detection & offsetting
// ===========================================================================

struct BoxInfo {
    min: [f64; 3],
    max: [f64; 3],
}

fn is_all_planar(shape: &Shape) -> bool {
    let mut count = 0usize;
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        count += 1;
        let Ok(f) = Face::try_from(exp.current().clone()) else {
            return false;
        };
        if shell_builders::face_outward_plane(&f).is_none() {
            return false;
        }
        exp.next();
    }
    count > 0
}

fn face_outward_normal(f: &Face) -> Option<(Vec3, Pnt)> {
    shell_builders::face_outward_plane(f)
}

fn detect_axis_aligned_box(shape: &Shape) -> Option<BoxInfo> {
    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 6 {
        return None;
    }
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut seen_dir = [false; 6]; // -x, +x, -y, +y, -z, +z
    for f in &faces {
        let (n, p) = face_outward_normal(f)?;
        let c = [n.x(), n.y(), n.z()];
        let coord = [p.x(), p.y(), p.z()];
        let mut matched = false;
        for axis in 0..3 {
            if (c[axis].abs() - 1.0).abs() < 1e-9 {
                let slot = axis * 2 + if c[axis] > 0.0 { 1 } else { 0 };
                seen_dir[slot] = true;
                if c[axis] > 0.0 {
                    max[axis] = coord[axis];
                } else {
                    min[axis] = coord[axis];
                }
                matched = true;
                break;
            }
        }
        if !matched {
            return None;
        }
    }
    if !seen_dir.iter().all(|&b| b) {
        return None;
    }
    for i in 0..3 {
        if max[i] - min[i] <= precision::confusion() {
            return None;
        }
    }
    Some(BoxInfo { min, max })
}

fn offset_box(info: &BoxInfo, offset: f64, join: JoinType, tol: f64) -> std::result::Result<Shape, OffsetError> {
    let [x0, y0, z0] = info.min;
    let [x1, y1, z1] = info.max;
    if offset < 0.0 || matches!(join, JoinType::Intersection | JoinType::Tangent) {
        let nx0 = x0 - offset;
        let nx1 = x1 + offset;
        let ny0 = y0 - offset;
        let ny1 = y1 + offset;
        let nz0 = z0 - offset;
        let nz1 = z1 + offset;
        if nx1 - nx0 <= tol || ny1 - ny0 <= tol || nz1 - nz0 <= tol {
            return Err(OffsetError::UnknownError);
        }
        let s = MakeBox::from_corners(&Pnt::new(nx0, ny0, nz0), &Pnt::new(nx1, ny1, nz1))
            .solid()
            .map_err(|_| OffsetError::UnknownError)?;
        return Ok(s.as_shape().clone());
    }

    // Arc join with positive offset: exact 26-face Minkowski sum of box + sphere(r), built as for any convex
    // polyhedron. Each corner is a sphere triangle whose sphere is turned (as BRepOffset_Offset turns the sphere at
    // a vertex) so that no pole or seam falls in the patch: a sphere about z with its pole in the corner, the former
    // construction here, left the patch's wire open in UV once the degenerated pole edge was dropped.
    let block = MakeBox::from_corners(&Pnt::new(x0, y0, z0), &Pnt::new(x1, y1, z1))
        .solid()
        .map_err(|_| OffsetError::UnknownError)?;
    shell_builders::offset_convex_polyhedron_arc(block.as_shape(), offset, tol)
}

fn thick_solid_box(
    input: &Shape,
    info: &BoxInfo,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    join: JoinType,
    inter: bool,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let mut bmin = info.min;
    let mut bmax = info.max;
    let ext = offset.abs().max(1.0);

    // Determine which of the 6 box faces are closing faces.
    let mut is_closing = [false; 6]; // -x, +x, -y, +y, -z, +z
    let mut exp = Explorer::find(input, ShapeEnum::Face);
    while exp.more() {
        let fk = ShapeKey(exp.current().clone());
        if closing.contains(&fk) {
            if let Ok(f) = Face::try_from(exp.current().clone()) {
                if let Some((n, _)) = face_outward_normal(&f) {
                    let c = [n.x(), n.y(), n.z()];
                    for axis in 0..3 {
                        if (c[axis].abs() - 1.0).abs() < 1e-9 {
                            let slot = axis * 2 + if c[axis] > 0.0 { 1 } else { 0 };
                            is_closing[slot] = true;
                            break;
                        }
                    }
                }
            }
        }
        exp.next();
    }

    if offset < 0.0 {
        let t = -offset;
        for axis in 0..3 {
            let unext_min = if is_closing[axis * 2] {
                info.min[axis]
            } else {
                info.min[axis] + t
            };
            let unext_max = if is_closing[axis * 2 + 1] {
                info.max[axis]
            } else {
                info.max[axis] - t
            };
            if unext_max - unext_min <= tol {
                // With `Intersection = true` (full global intersection mode), an inward shell
                // whose walls meet or cross so the cavity vanishes leaves the solid unchanged
                // (e.g. `shell/box-walls-meeting`). With `Intersection = false`, fail cleanly
                // per OCCT #1910.
                if inter {
                    return Ok(input.clone());
                }
                return Err(OffsetError::UnknownError);
            }
            if is_closing[axis * 2] {
                bmin[axis] -= ext;
            } else {
                bmin[axis] += t;
            }
            if is_closing[axis * 2 + 1] {
                bmax[axis] += ext;
            } else {
                bmax[axis] -= t;
            }
            if bmax[axis] - bmin[axis] <= tol {
                return Err(OffsetError::UnknownError);
            }
        }
        let cavity = MakeBox::from_corners(
            &Pnt::new(bmin[0], bmin[1], bmin[2]),
            &Pnt::new(bmax[0], bmax[1], bmax[2]),
        )
        .solid()
        .map_err(|_| OffsetError::UnknownError)?;
        let mut cut = Cut::new(input.clone(), cavity.as_shape().clone());
        cut.build();
        if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
            let res = cut.shape().clone();
            if inward_thick_solid_removed_material(input, &res, tol) {
                Ok(res)
            } else {
                Err(OffsetError::UnknownError)
            }
        } else {
            Err(OffsetError::UnknownError)
        }
    } else {
        // Positive offset thick solid: outer solid expanded on kept faces, flush on closing faces,
        // cut by original solid extended on closing faces so closing openings remain open.
        let mut imin = info.min;
        let mut imax = info.max;
        for axis in 0..3 {
            if is_closing[axis * 2] {
                imin[axis] -= ext;
            }
            if is_closing[axis * 2 + 1] {
                imax[axis] += ext;
            }
        }
        let inner = MakeBox::from_corners(
            &Pnt::new(imin[0], imin[1], imin[2]),
            &Pnt::new(imax[0], imax[1], imax[2]),
        )
        .solid()
        .map_err(|_| OffsetError::UnknownError)?;

        let outer_shape = if matches!(join, JoinType::Arc) {
            // Extend box outward on closing faces before taking the exact Minkowski sum,
            // then clip flush at each closing face plane so kept edges/corners are rounded
            // with radius `offset` while openings remain flat and flush.
            let ext_pad = offset + 1.0;
            let clip_pad = offset + 2.0;
            let mut emin = info.min;
            let mut emax = info.max;
            let mut cmin = info.min;
            let mut cmax = info.max;
            for axis in 0..3 {
                if is_closing[axis * 2] {
                    emin[axis] -= ext_pad;
                } else {
                    cmin[axis] -= clip_pad;
                }
                if is_closing[axis * 2 + 1] {
                    emax[axis] += ext_pad;
                } else {
                    cmax[axis] += clip_pad;
                }
            }
            let ext_info = BoxInfo { min: emin, max: emax };
            let rounded = offset_box(&ext_info, offset, JoinType::Arc, tol)?;
            let clip_box = MakeBox::from_corners(
                &Pnt::new(cmin[0], cmin[1], cmin[2]),
                &Pnt::new(cmax[0], cmax[1], cmax[2]),
            )
            .solid()
            .map_err(|_| OffsetError::UnknownError)?;
            let mut cmn = Common::new(rounded, clip_box.as_shape().clone());
            cmn.build();
            if !cmn.is_done() || cmn.has_errors() || cmn.shape().is_null() {
                return Err(OffsetError::UnknownError);
            }
            cmn.shape().clone()
        } else {
            let mut omin = info.min;
            let mut omax = info.max;
            for axis in 0..3 {
                if !is_closing[axis * 2] {
                    omin[axis] -= offset;
                }
                if !is_closing[axis * 2 + 1] {
                    omax[axis] += offset;
                }
            }
            MakeBox::from_corners(
                &Pnt::new(omin[0], omin[1], omin[2]),
                &Pnt::new(omax[0], omax[1], omax[2]),
            )
            .solid()
            .map_err(|_| OffsetError::UnknownError)?
            .as_shape()
            .clone()
        };

        let mut cut = Cut::new(outer_shape, inner.as_shape().clone());
        cut.build();
        if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
            Ok(cut.shape().clone())
        } else {
            Err(OffsetError::UnknownError)
        }
    }
}

// ===========================================================================
// Analytic Cylinder detection & offsetting
// ===========================================================================

struct CylinderInfo {
    axis: Ax3,
    radius: f64,
    z_min: f64,
    z_max: f64,
    cyl_face: Face,
    bottom_face: Option<Face>,
    top_face: Option<Face>,
}

fn detect_cylinder(shape: &Shape) -> Option<CylinderInfo> {
    let mut cyl_face: Option<Face> = None;
    let mut cyl_surf: Option<CylindricalSurface> = None;
    let mut planes: Vec<(Face, Vec3, Pnt)> = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        let f = Face::try_from(exp.current().clone()).ok()?;
        let surf = bt::surface_transformed(&f).ok().flatten()?;
        match surf.as_ref() {
            Surface::Cylinder(c) => {
                if cyl_face.is_some() {
                    return None;
                }
                cyl_face = Some(f);
                cyl_surf = Some(*c);
            }
            Surface::Plane(_) => {
                let (n, p) = face_outward_normal(&f)?;
                planes.push((f, n, p));
            }
            _ => return None,
        }
        exp.next();
    }
    let cyl_f = cyl_face?;
    let cyl = cyl_surf?;
    if planes.len() != 2 {
        return None;
    }

    let z_dir = Vec3::from_dir(cyl.position().direction());
    let origin = *cyl.position().location();
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;
    let mut bottom_face = None;
    let mut top_face = None;

    for (pf, pn, pp) in planes {
        if pn.dot(&z_dir).abs() < 1.0 - 1e-9 {
            return None;
        }
        let z = Vec3::from_points(&origin, &pp).dot(&z_dir);
        if z < z_min {
            z_min = z;
            bottom_face = Some(pf.clone());
        }
        if z > z_max {
            z_max = z;
            top_face = Some(pf);
        }
    }
    if z_max - z_min <= precision::confusion() {
        return None;
    }
    Some(CylinderInfo {
        axis: *cyl.position(),
        radius: cyl.radius(),
        z_min,
        z_max,
        cyl_face: cyl_f,
        bottom_face,
        top_face,
    })
}

fn offset_cylinder(
    info: &CylinderInfo,
    offset: f64,
    join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let nr = info.radius + offset;
    let h = info.z_max - info.z_min;
    let z_dir = Vec3::from_dir(info.axis.direction());
    let origin = *info.axis.location();

    if offset < 0.0 || matches!(join, JoinType::Intersection | JoinType::Tangent) {
        let nh = h + 2.0 * offset;
        if nr <= tol || nh <= tol {
            return Err(OffsetError::UnknownError);
        }
        let new_origin = origin.translated(&z_dir.multiplied(info.z_min - offset));
        let ax2 = Ax2::new(
            new_origin,
            *info.axis.direction(),
            *info.axis.x_direction(),
        )
        .map_err(|_| OffsetError::UnknownError)?;
        let s = MakeOneAxis::cylinder_axes(ax2, nr, nh)
            .solid()
            .map_err(|_| OffsetError::UnknownError)?;
        return Ok(s.as_shape().clone());
    }

    // Arc join with positive offset: cylinder + 2 disk caps + 2 quarter-torus rim fillets.
    let r = offset;
    let major = info.radius;
    let mut sewing = Sewing::new(tol.max(1e-6), true, true, false, false);

    // Outer cylinder wall (radius R + r, height H)
    let wall_origin = origin.translated(&z_dir.multiplied(info.z_min));
    if let Ok(ax3) = Ax3::new(wall_origin, *info.axis.direction(), *info.axis.x_direction()) {
        if let Ok(cyl) = CylindricalSurface::new(ax3, major + r) {
            let surf = Arc::new(Surface::Cylinder(cyl));
            if let Ok(mf) = MakeFace::surface_bounds(&surf, 0.0, TAU, 0.0, h, tol) {
                if let Ok(f) = mf.face_result() {
                    let _ = sewing.add(f.as_shape());
                }
            }
        }
    }

    // Top & bottom quarter-torus fillets
    for (z_pos, v0, v1) in [(info.z_max, 0.0, FRAC_PI_2), (info.z_min, -FRAC_PI_2, 0.0)] {
        let tor_origin = origin.translated(&z_dir.multiplied(z_pos));
        if let Ok(ax3) = Ax3::new(tor_origin, *info.axis.direction(), *info.axis.x_direction()) {
            if let Ok(tor) = ToroidalSurface::new(ax3, major, r) {
                let surf = Arc::new(Surface::Torus(tor));
                if let Ok(mf) = MakeFace::surface_bounds(&surf, 0.0, TAU, v0, v1, tol) {
                    if let Ok(f) = mf.face_result() {
                        let _ = sewing.add(f.as_shape());
                    }
                }
            }
        }
    }

    // Top & bottom circular disk caps (radius R)
    let add_disk = |sw: &mut Sewing, z_pos: f64, reverse: bool| {
        let p = origin.translated(&z_dir.multiplied(z_pos));
        let n = if reverse {
            info.axis.direction().reversed()
        } else {
            *info.axis.direction()
        };
        if let Ok(ax3) = Ax3::new(p, n, *info.axis.x_direction()) {
            let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
            if let Ok(ax2) = Ax2::new(p, n, *info.axis.x_direction()) {
                if let Ok(circ) = Circle::new(ax2, major) {
                    let ch = Arc::new(Curve::Circle(circ));
                    if let Ok(me) = MakeEdge::curve_params(&ch, 0.0, TAU) {
                        if let Ok(e) = me.edge() {
                            let bb = Builder;
                            let w = bb.make_wire();
                            let _ = bb.add(w.as_shape(), e.as_shape());
                            let ws = w.as_shape().clone();
                            ws.set_closed(true);
                            if let Ok(mf) = MakeFace::surface_wire(&surf, &w, true) {
                                if let Ok(f) = mf.face_result() {
                                    let _ = sw.add(f.as_shape());
                                }
                            }
                        }
                    }
                }
            }
        }
    };
    add_disk(&mut sewing, info.z_max + r, false);
    add_disk(&mut sewing, info.z_min - r, true);

    sewing.perform().map_err(|_| OffsetError::UnknownError)?;
    wrap_shell_as_solid(sewing.sewed_shape())
}

fn thick_solid_cylinder(
    input: &Shape,
    info: &CylinderInfo,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    _join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let ext = offset.abs().max(1.0);
    let close_bot = info
        .bottom_face
        .as_ref()
        .is_some_and(|f| closing.contains(&ShapeKey(f.as_shape().clone())));
    let close_top = info
        .top_face
        .as_ref()
        .is_some_and(|f| closing.contains(&ShapeKey(f.as_shape().clone())));
    let close_cyl = closing.contains(&ShapeKey(info.cyl_face.as_shape().clone()));

    let z_dir = Vec3::from_dir(info.axis.direction());
    let origin = *info.axis.location();

    if close_cyl {
        let ax_dir = *info.axis.direction();
        let ax_x = *info.axis.x_direction();
        if offset < 0.0 {
            let t = -offset;
            let unext_z0 = if close_bot {
                info.z_min
            } else {
                info.z_min + t
            };
            let unext_z1 = if close_top {
                info.z_max
            } else {
                info.z_max - t
            };
            if unext_z1 - unext_z0 <= tol {
                return Err(OffsetError::UnknownError);
            }
            let mut lumps: Vec<Shape> = Vec::new();
            if !close_bot {
                let o_bot = origin.translated(&z_dir.multiplied(info.z_min));
                let ax2 = Ax2::new(o_bot, ax_dir, ax_x).map_err(|_| OffsetError::UnknownError)?;
                let d = MakeOneAxis::cylinder_axes(ax2, info.radius, t)
                    .solid()
                    .map_err(|_| OffsetError::UnknownError)?;
                lumps.push(d.as_shape().clone());
            }
            if !close_top {
                let o_top = origin.translated(&z_dir.multiplied(info.z_max - t));
                let ax2 = Ax2::new(o_top, ax_dir, ax_x).map_err(|_| OffsetError::UnknownError)?;
                let d = MakeOneAxis::cylinder_axes(ax2, info.radius, t)
                    .solid()
                    .map_err(|_| OffsetError::UnknownError)?;
                lumps.push(d.as_shape().clone());
            }
            if lumps.is_empty() {
                return Err(OffsetError::UnknownError);
            }
            if lumps.len() == 1 {
                return Ok(lumps.into_iter().next().unwrap());
            }
            let bb = Builder;
            let comp = bb.make_compound();
            for s in lumps {
                let _ = bb.add(comp.as_shape(), &s);
            }
            return Ok(comp.as_shape().clone());
        } else {
            let t = offset;
            let mut lumps: Vec<Shape> = Vec::new();
            if !close_bot {
                let o_bot = origin.translated(&z_dir.multiplied(info.z_min - t));
                let ax2 = Ax2::new(o_bot, ax_dir, ax_x).map_err(|_| OffsetError::UnknownError)?;
                let d = MakeOneAxis::cylinder_axes(ax2, info.radius, t)
                    .solid()
                    .map_err(|_| OffsetError::UnknownError)?;
                lumps.push(d.as_shape().clone());
            }
            if !close_top {
                let o_top = origin.translated(&z_dir.multiplied(info.z_max));
                let ax2 = Ax2::new(o_top, ax_dir, ax_x).map_err(|_| OffsetError::UnknownError)?;
                let d = MakeOneAxis::cylinder_axes(ax2, info.radius, t)
                    .solid()
                    .map_err(|_| OffsetError::UnknownError)?;
                lumps.push(d.as_shape().clone());
            }
            if lumps.is_empty() {
                return Err(OffsetError::UnknownError);
            }
            if lumps.len() == 1 {
                return Ok(lumps.into_iter().next().unwrap());
            }
            let bb = Builder;
            let comp = bb.make_compound();
            for s in lumps {
                let _ = bb.add(comp.as_shape(), &s);
            }
            return Ok(comp.as_shape().clone());
        }
    }

    if offset < 0.0 {
        let t = -offset;
        let nr = info.radius - t;
        let unext_z0 = if close_bot {
            info.z_min
        } else {
            info.z_min + t
        };
        let unext_z1 = if close_top {
            info.z_max
        } else {
            info.z_max - t
        };
        if nr <= tol || unext_z1 - unext_z0 <= tol {
            return Err(OffsetError::UnknownError);
        }
        let z0 = if close_bot {
            info.z_min - ext
        } else {
            info.z_min + t
        };
        let z1 = if close_top {
            info.z_max + ext
        } else {
            info.z_max - t
        };
        if z1 - z0 <= tol {
            return Err(OffsetError::UnknownError);
        }
        let new_origin = origin.translated(&z_dir.multiplied(z0));
        let ax2 = Ax2::new(
            new_origin,
            *info.axis.direction(),
            *info.axis.x_direction(),
        )
        .map_err(|_| OffsetError::UnknownError)?;
        let cavity = MakeOneAxis::cylinder_axes(ax2, nr, z1 - z0)
            .solid()
            .map_err(|_| OffsetError::UnknownError)?;
        let mut cut = Cut::new(input.clone(), cavity.as_shape().clone());
        cut.build();
        if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
            let res = cut.shape().clone();
            if inward_thick_solid_removed_material(input, &res, tol) {
                Ok(res)
            } else {
                Err(OffsetError::UnknownError)
            }
        } else {
            Err(OffsetError::UnknownError)
        }
    } else {
        let nr = info.radius + offset;
        let oz0 = if close_bot {
            info.z_min
        } else {
            info.z_min - offset
        };
        let oz1 = if close_top {
            info.z_max
        } else {
            info.z_max + offset
        };
        let iz0 = if close_bot {
            info.z_min - ext
        } else {
            info.z_min
        };
        let iz1 = if close_top {
            info.z_max + ext
        } else {
            info.z_max
        };
        let o_origin = origin.translated(&z_dir.multiplied(oz0));
        let i_origin = origin.translated(&z_dir.multiplied(iz0));
        let o_ax2 = Ax2::new(o_origin, *info.axis.direction(), *info.axis.x_direction())
            .map_err(|_| OffsetError::UnknownError)?;
        let i_ax2 = Ax2::new(i_origin, *info.axis.direction(), *info.axis.x_direction())
            .map_err(|_| OffsetError::UnknownError)?;
        let outer = MakeOneAxis::cylinder_axes(o_ax2, nr, oz1 - oz0)
            .solid()
            .map_err(|_| OffsetError::UnknownError)?;
        let inner = MakeOneAxis::cylinder_axes(i_ax2, info.radius, iz1 - iz0)
            .solid()
            .map_err(|_| OffsetError::UnknownError)?;
        let mut cut = Cut::new(outer.as_shape().clone(), inner.as_shape().clone());
        cut.build();
        if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
            Ok(cut.shape().clone())
        } else {
            Err(OffsetError::UnknownError)
        }
    }
}

// ===========================================================================
// Analytic Sphere detection
// ===========================================================================

struct SphereInfo {
    center: Pnt,
    radius: f64,
}

fn detect_sphere(shape: &Shape) -> Option<SphereInfo> {
    let mut sph = None;
    let mut count = 0usize;
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        count += 1;
        let f = Face::try_from(exp.current().clone()).ok()?;
        let surf = bt::surface_transformed(&f).ok().flatten()?;
        match surf.as_ref() {
            Surface::Sphere(s) => {
                sph = Some(SphereInfo {
                    center: *s.position().location(),
                    radius: s.radius(),
                });
            }
            Surface::BSpline(_) | Surface::Bezier(_) => {
                // Recognize an exact full sphere represented as a rational NURBS/Bezier surface.
                let (u0, u1, v0, v1) = surf.bounds();
                let nu = 12usize;
                let nv = 8usize;
                let mut pts: Vec<Pnt> = Vec::with_capacity((nu + 1) * (nv + 1));
                let mut xmin = f64::INFINITY;
                let mut xmax = f64::NEG_INFINITY;
                let mut ymin = f64::INFINITY;
                let mut ymax = f64::NEG_INFINITY;
                let mut zmin = f64::INFINITY;
                let mut zmax = f64::NEG_INFINITY;
                for iu in 0..=nu {
                    let u = u0 + (u1 - u0) * (iu as f64) / (nu as f64);
                    for iv in 0..=nv {
                        let v = v0 + (v1 - v0) * (iv as f64) / (nv as f64);
                        let p = surf.value(u, v).ok()?;
                        xmin = xmin.min(p.x());
                        xmax = xmax.max(p.x());
                        ymin = ymin.min(p.y());
                        ymax = ymax.max(p.y());
                        zmin = zmin.min(p.z());
                        zmax = zmax.max(p.z());
                        pts.push(p);
                    }
                }
                let rx = 0.5 * (xmax - xmin);
                let ry = 0.5 * (ymax - ymin);
                let rz = 0.5 * (zmax - zmin);
                let r = (rx + ry + rz) / 3.0;
                if r <= 1e-6
                    || (rx - r).abs() > 1e-4 * r
                    || (ry - r).abs() > 1e-4 * r
                    || (rz - r).abs() > 1e-4 * r
                {
                    return None;
                }
                let center = Pnt::new(0.5 * (xmin + xmax), 0.5 * (ymin + ymax), 0.5 * (zmin + zmax));
                for p in &pts {
                    if (p.distance(&center) - r).abs() > 1e-5 * r.max(1.0) {
                        return None;
                    }
                }
                sph = Some(SphereInfo { center, radius: r });
            }
            _ => return None,
        }
        exp.next();
    }
    if count == 1 { sph } else { None }
}

// ===========================================================================
// General planar polyhedron offset (exact 3-plane vertex intersections)
// ===========================================================================

fn solve_3x3(a: [[f64; 3]; 3], b: [f64; 3]) -> Option<[f64; 3]> {
    let det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    if det.abs() < 1e-12 {
        return None;
    }
    let inv = 1.0 / det;
    let x = (b[0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
        - a[0][1] * (b[1] * a[2][2] - a[1][2] * b[2])
        + a[0][2] * (b[1] * a[2][1] - a[1][1] * b[2]))
        * inv;
    let y = (a[0][0] * (b[1] * a[2][2] - a[1][2] * b[2])
        - b[0] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
        + a[0][2] * (a[1][0] * b[2] - b[1] * a[2][0]))
        * inv;
    let z = (a[0][0] * (a[1][1] * b[2] - b[1] * a[2][1])
        - a[0][1] * (a[1][0] * b[2] - b[1] * a[2][0])
        + b[0] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))
        * inv;
    Some([x, y, z])
}

/// Offsets a closed manifold polyhedron with planar faces by shifting every face
/// plane along its outward normal and recomputing every vertex as the exact
/// intersection of its incident offset planes.
fn offset_polyhedron(
    shape: &Shape,
    default_offset: f64,
    closing_faces: &HashSet<ShapeKey>,
    face_offset: &HashMap<ShapeKey, f64>,
    closing_extend: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    // Collect faces and their offset planes: n · p = d_new.
    let mut faces: Vec<Face> = Vec::new();
    let mut planes: Vec<(Vec3, f64, Orientation)> = Vec::new();
    let mut face_idx_map: HashMap<ShapeKey, usize> = HashMap::new();
    let mut vert_faces: HashMap<ShapeKey, Vec<usize>> = HashMap::new();

    let mut exp_f = Explorer::find(shape, ShapeEnum::Face);
    while exp_f.more() {
        let Ok(f) = Face::try_from(exp_f.current().clone()) else {
            return Err(OffsetError::UnknownError);
        };
        let Some((n, p)) = face_outward_normal(&f) else {
            return Err(OffsetError::UnknownError);
        };
        let fk = ShapeKey(f.as_shape().clone());
        let shift = if closing_faces.contains(&fk) {
            closing_extend
        } else {
            face_offset.get(&fk).copied().unwrap_or(default_offset)
        };
        let d_new = n.x() * p.x() + n.y() * p.y() + n.z() * p.z() + shift;
        let idx = faces.len();
        face_idx_map.insert(fk, idx);
        faces.push(f.clone());
        planes.push((n, d_new, f.orientation()));

        let mut exp_v = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
        while exp_v.more() {
            let vk = ShapeKey(exp_v.current().clone());
            let entry = vert_faces.entry(vk).or_default();
            if !entry.contains(&idx) {
                entry.push(idx);
            }
            exp_v.next();
        }
        exp_f.next();
    }

    if faces.is_empty() {
        return Err(OffsetError::UnknownError);
    }

    // Recompute every vertex via 3-plane intersection.
    let bb = Builder;
    let mut new_verts: HashMap<ShapeKey, Vertex> = HashMap::new();
    for (vk, fidxs) in &vert_faces {
        if fidxs.len() < 3 {
            return Err(OffsetError::UnknownError);
        }
        // Pick 3 non-coplanar planes.
        let mut solved = None;
        'outer: for i in 0..fidxs.len() {
            for j in (i + 1)..fidxs.len() {
                for k in (j + 1)..fidxs.len() {
                    let (n0, d0, _) = planes[fidxs[i]];
                    let (n1, d1, _) = planes[fidxs[j]];
                    let (n2, d2, _) = planes[fidxs[k]];
                    if let Some(pt) = solve_3x3(
                        [
                            [n0.x(), n0.y(), n0.z()],
                            [n1.x(), n1.y(), n1.z()],
                            [n2.x(), n2.y(), n2.z()],
                        ],
                        [d0, d1, d2],
                    ) {
                        solved = Some(Pnt::new(pt[0], pt[1], pt[2]));
                        break 'outer;
                    }
                }
            }
        }
        let Some(new_pt) = solved else {
            return Err(OffsetError::UnknownError);
        };
        new_verts.insert(vk.clone(), bb.make_vertex(&new_pt, tol));
    }

    // Rebuild shared edges and faces.
    let mut edge_map: HashMap<ShapeKey, Edge> = HashMap::new();
    let mut sewing = Sewing::new(tol.max(1e-6), true, true, false, false);

    for (fi, orig_f) in faces.iter().enumerate() {
        let (n, d_new, _f_ori) = planes[fi];
        let p_on = Pnt::new(n.x() * d_new, n.y() * d_new, n.z() * d_new);
        let plane_n = Dir::from_vec(n).map_err(|_| OffsetError::UnknownError)?;
        let surf: Arc<Surface> = Arc::new(Surface::Plane(Plane::from_pnt_dir(p_on, plane_n)));

        // Explore the original face oriented FORWARD so edge orientations compose
        // wire orientation * edge orientation relative to the outward normal `n`.
        let fwd_orig_f = oriented_clone(orig_f.as_shape(), Orientation::Forward);
        let mut new_f_wires: Vec<Wire> = Vec::new();
        let mut exp_w = Explorer::find(&fwd_orig_f, ShapeEnum::Wire);
        while exp_w.more() {
            if let Ok(orig_w) = Wire::try_from(exp_w.current().clone()) {
                let new_w = bb.make_wire();
                let mut exp_e = Explorer::find(orig_w.as_shape(), ShapeEnum::Edge);
                while exp_e.more() {
                    if let Ok(orig_e) = Edge::try_from(exp_e.current().clone()) {
                        let ek = ShapeKey(orig_e.as_shape().clone());
                        let new_e = if let Some(existing) = edge_map.get(&ek) {
                            Edge::try_from(oriented_clone(
                                existing.as_shape(),
                                orig_e.orientation(),
                            ))
                            .map_err(|_| OffsetError::UnknownError)?
                        } else {
                            let (v1, v2) = top_exp::vertices(&orig_e, false);
                            let nv1 = new_verts
                                .get(&ShapeKey(v1.as_shape().clone()))
                                .ok_or(OffsetError::UnknownError)?;
                            let nv2 = new_verts
                                .get(&ShapeKey(v2.as_shape().clone()))
                                .ok_or(OffsetError::UnknownError)?;
                            let p1 = bt::pnt(nv1);
                            let p2 = bt::pnt(nv2);
                            let orig_dir = Vec3::from_points(&bt::pnt(&v1), &bt::pnt(&v2));
                            let new_dir = Vec3::from_points(&p1, &p2);
                            if new_dir.magnitude() <= tol || new_dir.dot(&orig_dir) <= 0.0 {
                                // Edge collapsed or flipped direction.
                                return Err(OffsetError::UnknownError);
                            }
                            let me = MakeEdge::from_vertices(nv1, nv2)
                                .map_err(|_| OffsetError::UnknownError)?;
                            let e_fwd = me.edge().map_err(|_| OffsetError::UnknownError)?.clone();
                            edge_map.insert(ek, e_fwd.clone());
                            Edge::try_from(oriented_clone(
                                e_fwd.as_shape(),
                                orig_e.orientation(),
                            ))
                            .map_err(|_| OffsetError::UnknownError)?
                        };
                        let _ = bb.add(new_w.as_shape(), new_e.as_shape());
                    }
                    exp_e.next();
                }
                let ws = new_w.as_shape().clone();
                ws.set_closed(true);
                new_f_wires.push(new_w);
            }
            exp_w.next();
        }

        // Flip wires if original face was REVERSED so every face's wire is CCW around outward normal `n`.
        let new_f = bb.make_face(Some(Arc::clone(&surf)), tol);
        let need_flip_wires = planes[fi].2 == Orientation::Reversed;
        for w in new_f_wires {
            if need_flip_wires {
                let rw = crate::shape_maps::reversed_clone(w.as_shape());
                let _ = bb.add(new_f.as_shape(), &rw);
            } else {
                let _ = bb.add(new_f.as_shape(), w.as_shape());
            }
        }
        // Build exact 2D pcurves for every edge on the planar face.
        let mut sfe = occt_shapefix::edge::ShapeFixEdge::new();
        let mut exp_ef = Explorer::find(new_f.as_shape(), ShapeEnum::Edge);
        while exp_ef.more() {
            if let Ok(e) = Edge::try_from(exp_ef.current().clone()) {
                let _ = sfe.fix_add_pcurve_face(&e, &new_f, false, tol);
                let _ = sfe.fix_same_parameter_face(&e, &new_f, tol);
            }
            exp_ef.next();
        }
        let _ = sewing.add(new_f.as_shape());
    }

    sewing.perform().map_err(|_| OffsetError::UnknownError)?;
    wrap_shell_as_solid(sewing.sewed_shape())
}

fn wrap_shell_as_solid(sewed: &Shape) -> std::result::Result<Shape, OffsetError> {
    let bb = Builder;
    let exp = Explorer::find(sewed, ShapeEnum::Shell);
    if exp.more() {
        let mut sh = Shell::try_from(exp.current().clone()).map_err(|_| OffsetError::UnknownError)?;
        // Ensure positive outward orientation using signed volume.
        let solid_tmp: Solid = bb.make_solid();
        let _ = bb.add(solid_tmp.as_shape(), sh.as_shape());
        if let Ok(gp) = occt_gprop::brep_gprop::volume_properties(solid_tmp.as_shape(), false, false)
        {
            if gp.mass() < 0.0 {
                sh = Shell::try_from(crate::shape_maps::reversed_clone(sh.as_shape()))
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

fn inward_thick_solid_removed_material(input: &Shape, res: &Shape, tol: f64) -> bool {
    let Ok(gp_in) = occt_gprop::brep_gprop::volume_properties(input, false, false) else {
        return false;
    };
    let Ok(gp_res) = occt_gprop::brep_gprop::volume_properties(res, false, false) else {
        return false;
    };
    let v_in = gp_in.mass();
    let v_res = gp_res.mass();
    if v_in <= 0.0 {
        return false;
    }
    let min_vol = (v_in * 1e-7).min(tol * tol * tol).max(v_in * 1e-12);
    v_res > min_vol && v_res < v_in - min_vol
}

/// If `shape` represents a single solid with one outer shell and one or more
/// closed internal void shells, returns `(outer_solid, void_solids)` where every
/// returned solid has positive outward volume.
fn extract_solid_with_voids(shape: &Shape) -> Option<(Shape, Vec<Shape>)> {
    let mut solids = Vec::new();
    let mut exp_sol = Explorer::find(shape, ShapeEnum::Solid);
    while exp_sol.more() {
        solids.push(exp_sol.current().clone());
        exp_sol.next();
    }
    if solids.len() != 1 {
        return None;
    }
    let solid = &solids[0];
    let mut shells = Vec::new();
    let mut exp_sh = Explorer::find(solid, ShapeEnum::Shell);
    while exp_sh.more() {
        shells.push(exp_sh.current().clone());
        exp_sh.next();
    }
    if shells.len() < 2 {
        return None;
    }

    let bb = Builder;
    let mut outer: Option<(Shape, f64)> = None;
    let mut voids: Vec<Shape> = Vec::new();
    let solid_rev = solid.orientation() == Orientation::Reversed;

    for sh in shells {
        let sh_eff = if solid_rev {
            crate::shape_maps::reversed_clone(&sh)
        } else {
            sh
        };
        let tmp_solid: Solid = bb.make_solid();
        let _ = bb.add(tmp_solid.as_shape(), &sh_eff);
        let vol = occt_gprop::brep_gprop::volume_properties(tmp_solid.as_shape(), false, false)
            .ok()?
            .mass();
        if vol > 0.0 {
            if outer.is_some() {
                return None;
            }
            outer = Some((tmp_solid.as_shape().clone(), vol));
        } else if vol < 0.0 {
            let rev_sh = crate::shape_maps::reversed_clone(&sh_eff);
            let void_solid: Solid = bb.make_solid();
            let _ = bb.add(void_solid.as_shape(), &rev_sh);
            voids.push(void_solid.as_shape().clone());
        } else {
            return None;
        }
    }

    let (outer_solid, _) = outer?;
    if voids.is_empty() {
        return None;
    }
    Some((outer_solid, voids))
}

/// If `void_solid` is strictly contained inside `host_solid` with pairwise disjoint
/// face bounding boxes, directly adds `reversed(void_shell)` as an internal void shell
/// of `host_solid` (avoiding unnecessary BOP intersections on disjoint shells).
fn try_insert_disjoint_void(host_solid: &Shape, void_solid: &Shape, tol: f64) -> Option<Shape> {
    let mut host_solids = Vec::new();
    let mut exp_hs = Explorer::find(host_solid, ShapeEnum::Solid);
    while exp_hs.more() {
        host_solids.push(exp_hs.current().clone());
        exp_hs.next();
    }
    if host_solids.len() != 1 {
        return None;
    }
    let mut void_shells = Vec::new();
    let mut exp_vs = Explorer::find(void_solid, ShapeEnum::Shell);
    while exp_vs.more() {
        void_shells.push(exp_vs.current().clone());
        exp_vs.next();
    }
    if void_shells.len() != 1 {
        return None;
    }

    let pad = tol.max(1e-4);
    let mut host_face_boxes = Vec::new();
    let mut exp_hf = Explorer::find(&host_solids[0], ShapeEnum::Face);
    while exp_hf.more() {
        let mut bb = occt_bnd::BndBox::new();
        let _ = occt_bnd::brep_bnd_lib::add(exp_hf.current(), &mut bb, false);
        bb.enlarge(pad);
        host_face_boxes.push(bb);
        exp_hf.next();
    }
    let mut exp_vf = Explorer::find(&void_shells[0], ShapeEnum::Face);
    while exp_vf.more() {
        let mut vbb = occt_bnd::BndBox::new();
        let _ = occt_bnd::brep_bnd_lib::add(exp_vf.current(), &mut vbb, false);
        vbb.enlarge(pad);
        for hbb in &host_face_boxes {
            if !vbb.is_out(hbb) {
                return None;
            }
        }
        exp_vf.next();
    }

    // Confirm a sample vertex of `void_solid` lies strictly inside `host_solid`.
    let exp_v = Explorer::find(&void_shells[0], ShapeEnum::Vertex);
    if !exp_v.more() {
        return None;
    }
    let v0 = Vertex::try_from(exp_v.current().clone()).ok()?;
    let p0 = bt::pnt(&v0);
    let mut clf = occt_classify::brep_class3d::SolidClassifier::new(&host_solids[0]).ok()?;
    if clf.perform(&p0, tol).is_err() || clf.state() != occt_topo::State::In {
        return None;
    }

    // Assemble a new solid containing all existing host shells plus the reversed void shell.
    let bb = Builder;
    let new_solid: Solid = bb.make_solid();
    let host_rev = host_solids[0].orientation() == Orientation::Reversed;
    let mut exp_sh = Explorer::find(&host_solids[0], ShapeEnum::Shell);
    while exp_sh.more() {
        let sh = if host_rev {
            crate::shape_maps::reversed_clone(exp_sh.current())
        } else {
            exp_sh.current().clone()
        };
        let _ = bb.add(new_solid.as_shape(), &sh);
        exp_sh.next();
    }

    // Ensure the void shell has negative signed volume (normals pointing into the void).
    let mut void_sh = void_shells[0].clone();
    let tmp_v: Solid = bb.make_solid();
    let _ = bb.add(tmp_v.as_shape(), &void_sh);
    if let Ok(gp) = occt_gprop::brep_gprop::volume_properties(tmp_v.as_shape(), false, false) {
        if gp.mass() > 0.0 {
            void_sh = crate::shape_maps::reversed_clone(&void_sh);
        }
    }
    let _ = bb.add(new_solid.as_shape(), &void_sh);
    Some(new_solid.as_shape().clone())
}

#[allow(dead_code)]
fn _keep_types_used(_: (&ConicalSurface, &Line)) {}

// ===========================================================================
// Analytic Box (sharp or uniformly filleted) with Cylindrical Blind Bore
// ===========================================================================

struct BoredBoxInfo {
    min: [f64; 3],
    max: [f64; 3],
    fillet: f64,
    /// `axis * 2 + (1 if +axis else 0)` for the face containing the bore opening.
    bore_slot: usize,
    /// Bore center projected onto the bored face plane.
    bore_center: Pnt,
    bore_radius: f64,
    bore_depth: f64,
}

fn detect_bored_box(shape: &Shape, tol: f64) -> Option<BoredBoxInfo> {
    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 8 && faces.len() != 28 {
        return None;
    }

    // Classify planar faces by axis-aligned outward normal slot (0:-x,1:+x,2:-y,3:+y,4:-z,5:+z).
    let mut slot_planes: [Vec<(Face, f64, Vec3, Pnt)>; 6] = Default::default();
    let mut cyl_faces: Vec<(Face, CylindricalSurface)> = Vec::new();
    let mut other_faces: Vec<Face> = Vec::new();

    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Plane(_) => {
                let (n, p) = face_outward_normal(f)?;
                let c = [n.x(), n.y(), n.z()];
                let coord = [p.x(), p.y(), p.z()];
                let mut matched = false;
                for axis in 0..3 {
                    if (c[axis].abs() - 1.0).abs() < 1e-6 {
                        let slot = axis * 2 + if c[axis] > 0.0 { 1 } else { 0 };
                        slot_planes[slot].push((f.clone(), coord[axis], n, p));
                        matched = true;
                        break;
                    }
                }
                if !matched {
                    return None;
                }
            }
            Surface::Cylinder(cyl) => {
                cyl_faces.push((f.clone(), *cyl));
            }
            _ => {
                other_faces.push(f.clone());
            }
        }
    }

    // Must have 6 outer planes + 1 bore floor plane (in one of the 6 slots).
    let mut min = [0.0f64; 3];
    let mut max = [0.0f64; 3];
    let mut bore_slot_opt: Option<usize> = None;
    let mut bore_floor_coord = 0.0f64;
    let mut bore_floor_face: Option<Face> = None;

    for axis in 0..3 {
        let neg = &slot_planes[axis * 2];
        let pos = &slot_planes[axis * 2 + 1];
        if neg.is_empty() || pos.is_empty() || neg.len() > 2 || pos.len() > 2 {
            return None;
        }
        // For -axis slot, outermost plane has minimum coordinate; inner plane (larger coord) is bore floor.
        if neg.len() == 1 {
            min[axis] = neg[0].1;
        } else {
            if bore_slot_opt.is_some() {
                return None;
            }
            bore_slot_opt = Some(axis * 2);
            if neg[0].1 <= neg[1].1 {
                min[axis] = neg[0].1;
                bore_floor_coord = neg[1].1;
                bore_floor_face = Some(neg[1].0.clone());
            } else {
                min[axis] = neg[1].1;
                bore_floor_coord = neg[0].1;
                bore_floor_face = Some(neg[0].0.clone());
            }
        }
        // For +axis slot, outermost plane has maximum coordinate; inner plane (smaller coord) is bore floor.
        if pos.len() == 1 {
            max[axis] = pos[0].1;
        } else {
            if bore_slot_opt.is_some() {
                return None;
            }
            bore_slot_opt = Some(axis * 2 + 1);
            if pos[0].1 >= pos[1].1 {
                max[axis] = pos[0].1;
                bore_floor_coord = pos[1].1;
                bore_floor_face = Some(pos[1].0.clone());
            } else {
                max[axis] = pos[1].1;
                bore_floor_coord = pos[0].1;
                bore_floor_face = Some(pos[0].0.clone());
            }
        }
        if max[axis] - min[axis] <= tol * 10.0 {
            return None;
        }
    }

    let bore_slot = bore_slot_opt?;
    let bore_floor = bore_floor_face?;
    let bore_axis = bore_slot / 2;
    let bore_pos = (bore_slot % 2) == 1;
    let bore_depth = if bore_pos {
        max[bore_axis] - bore_floor_coord
    } else {
        bore_floor_coord - min[bore_axis]
    };
    if bore_depth <= tol * 10.0 || bore_depth >= (max[bore_axis] - min[bore_axis]) - tol * 10.0 {
        return None;
    }

    // Extract bore center and radius from the circular edge of the bore floor face.
    let mut bore_circle: Option<(Pnt, f64)> = None;
    let mut exp_fe = Explorer::find(bore_floor.as_shape(), ShapeEnum::Edge);
    while exp_fe.more() {
        if let Ok(e) = Edge::try_from(exp_fe.current().clone()) {
            if !bt::degenerated(&e) {
                if let Ok((Some(c), u0, u1)) = bt::curve_transformed(&e) {
                    let inner_c = match c.as_ref() {
                        Curve::Trimmed(tc) => tc.basis_curve().as_ref(),
                        other => other,
                    };
                    if let Curve::Circle(circ) = inner_c {
                        if (u1 - u0).abs() >= TAU - 1e-3 {
                            bore_circle = Some((*circ.location(), circ.radius()));
                            break;
                        }
                    }
                }
            }
        }
        exp_fe.next();
    }
    let (floor_center, bore_radius) = bore_circle?;
    if bore_radius <= tol * 10.0 {
        return None;
    }

    // Identify the inward-facing bore cylinder and any outer fillet cylinders.
    let mut bore_dir_arr = [0.0; 3];
    bore_dir_arr[bore_axis] = if bore_pos { 1.0 } else { -1.0 };
    let bore_dir = Vec3::new(bore_dir_arr[0], bore_dir_arr[1], bore_dir_arr[2]);

    let mut found_bore_cyl = false;
    let mut outer_cyl_radii: Vec<f64> = Vec::new();
    for (cf, cyl) in &cyl_faces {
        let c_dir = Vec3::from_dir(cyl.position().direction());
        let is_inward = cf.orientation() == Orientation::Reversed;
        if is_inward
            && c_dir.dot(&bore_dir).abs() > 1.0 - 1e-6
            && (cyl.radius() - bore_radius).abs() < 1e-4
        {
            let diff = Vec3::from_points(cyl.location(), &floor_center);
            let radial = diff.subtracted(&c_dir.multiplied(diff.dot(&c_dir)));
            if radial.magnitude() < 1e-4 && !found_bore_cyl {
                found_bore_cyl = true;
                continue;
            }
        }
        if !is_inward {
            outer_cyl_radii.push(cyl.radius());
        } else {
            return None;
        }
    }
    if !found_bore_cyl {
        return None;
    }

    let fillet = if outer_cyl_radii.is_empty() && other_faces.is_empty() {
        0.0
    } else if outer_cyl_radii.len() == 12 && other_faces.len() == 8 {
        let f_rad = outer_cyl_radii[0];
        if f_rad <= tol * 10.0
            || !outer_cyl_radii.iter().all(|&r| (r - f_rad).abs() < 1e-4)
        {
            return None;
        }
        for axis in 0..3 {
            if max[axis] - min[axis] <= 2.0 * f_rad + tol * 10.0 {
                return None;
            }
        }
        f_rad
    } else {
        return None;
    };

    // Project floor_center onto the bored outer face plane.
    let mut bc = [floor_center.x(), floor_center.y(), floor_center.z()];
    bc[bore_axis] = if bore_pos { max[bore_axis] } else { min[bore_axis] };
    let bore_center = Pnt::new(bc[0], bc[1], bc[2]);

    // Verify bore opening lies strictly inside the flat portion of the bored face.
    for axis in 0..3 {
        if axis == bore_axis {
            continue;
        }
        if bc[axis] - bore_radius <= min[axis] + fillet + tol * 10.0
            || bc[axis] + bore_radius >= max[axis] - fillet - tol * 10.0
        {
            return None;
        }
    }

    Some(BoredBoxInfo {
        min,
        max,
        fillet,
        bore_slot,
        bore_center,
        bore_radius,
        bore_depth,
    })
}

fn make_box_face_with_circular_hole(
    origin: Pnt,
    normal: Dir,
    xdir: Dir,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    hole_center: Pnt,
    hole_radius: f64,
    _tol: f64,
) -> std::result::Result<Face, OffsetError> {
    let ax3 = Ax3::new(origin, normal, xdir).map_err(|_| OffsetError::UnknownError)?;
    let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
    let ux = Vec3::from_dir(&xdir);
    let vy = Vec3::from_dir(ax3.y_direction());
    let pt_uv = |u: f64, v: f64| -> Pnt {
        origin.translated(&ux.multiplied(u).added(&vy.multiplied(v)))
    };
    let p00 = pt_uv(u0, v0);
    let p10 = pt_uv(u1, v0);
    let p11 = pt_uv(u1, v1);
    let p01 = pt_uv(u0, v1);

    let bb = Builder;
    let outer_w = bb.make_wire();
    for (a, b) in [(p00, p10), (p10, p11), (p11, p01), (p01, p00)] {
        let me = MakeEdge::from_points(&a, &b).map_err(|_| OffsetError::UnknownError)?;
        let e = me.edge().map_err(|_| OffsetError::UnknownError)?;
        let _ = bb.add(outer_w.as_shape(), e.as_shape());
    }
    outer_w.as_shape().set_closed(true);

    // Inner hole circle oriented CW around `normal` (Reversed).
    let circ_ax2 = Ax2::new(hole_center, normal, xdir).map_err(|_| OffsetError::UnknownError)?;
    let circ = Circle::new(circ_ax2, hole_radius).map_err(|_| OffsetError::UnknownError)?;
    let ch = Arc::new(Curve::Circle(circ));
    let me_c = MakeEdge::curve_params(&ch, 0.0, TAU).map_err(|_| OffsetError::UnknownError)?;
    let e_c = me_c.edge().map_err(|_| OffsetError::UnknownError)?;
    let e_c_rev = crate::shape_maps::reversed_clone(e_c.as_shape());
    let inner_w = bb.make_wire();
    let _ = bb.add(inner_w.as_shape(), &e_c_rev);
    inner_w.as_shape().set_closed(true);

    let mut mf =
        MakeFace::surface_wire(&surf, &outer_w, true).map_err(|_| OffsetError::UnknownError)?;
    let _ = mf.add(&inner_w);
    mf.face_result()
        .map_err(|_| OffsetError::UnknownError)
        .cloned()
}

fn add_rounded_box_faces_with_hole(
    sewing: &mut Sewing,
    cmin: [f64; 3],
    cmax: [f64; 3],
    r_fillet: f64,
    hole_slot: usize,
    hole_center: Pnt,
    hole_radius: f64,
    tol: f64,
) -> std::result::Result<(), OffsetError> {
    let [x0, y0, z0] = cmin;
    let [x1, y1, z1] = cmax;
    let dx = x1 - x0;
    let dy = y1 - y0;
    let dz = z1 - z0;
    let r = r_fillet;

    // Verify hole fits strictly inside the flat rectangle of `hole_slot`.
    let hole_axis = hole_slot / 2;
    let hc = [hole_center.x(), hole_center.y(), hole_center.z()];
    for axis in 0..3 {
        if axis == hole_axis {
            continue;
        }
        if hc[axis] - hole_radius <= cmin[axis] + tol * 10.0
            || hc[axis] + hole_radius >= cmax[axis] - tol * 10.0
        {
            return Err(OffsetError::UnknownError);
        }
    }

    // 6 planar faces indexed by slot: 0:-x, 1:+x, 2:-y, 3:+y, 4:-z, 5:+z.
    let nx = Dir::DX.reversed();
    let ny = Dir::DY.reversed();
    let nz = Dir::DZ.reversed();
    let face_specs: [(usize, Pnt, Dir, Dir, f64, f64, f64, f64); 6] = [
        (0, Pnt::new(x0 - r, y0, z0), nx, Dir::DY, 0.0, dy, -dz, 0.0),
        (1, Pnt::new(x1 + r, y0, z0), Dir::DX, Dir::DY, 0.0, dy, 0.0, dz),
        (2, Pnt::new(x0, y0 - r, z0), ny, Dir::DZ, 0.0, dz, -dx, 0.0),
        (3, Pnt::new(x0, y1 + r, z0), Dir::DY, Dir::DZ, 0.0, dz, 0.0, dx),
        (4, Pnt::new(x0, y0, z0 - r), nz, Dir::DX, 0.0, dx, -dy, 0.0),
        (5, Pnt::new(x0, y0, z1 + r), Dir::DZ, Dir::DX, 0.0, dx, 0.0, dy),
    ];

    for (slot, origin, normal, xdir, u0, u1, v0, v1) in face_specs {
        if slot == hole_slot {
            let f = make_box_face_with_circular_hole(
                origin,
                normal,
                xdir,
                u0,
                u1,
                v0,
                v1,
                hole_center,
                hole_radius,
                tol,
            )?;
            let _ = sewing.add(f.as_shape());
        } else {
            let ax3 = Ax3::new(origin, normal, xdir).map_err(|_| OffsetError::UnknownError)?;
            let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
            let mf = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol)
                .map_err(|_| OffsetError::UnknownError)?;
            let f = mf.face_result().map_err(|_| OffsetError::UnknownError)?;
            let _ = sewing.add(f.as_shape());
        }
    }

    if r <= tol {
        return Ok(());
    }

    // 12 quarter-cylinder edge fillets.
    let add_edge_cyl = |sw: &mut Sewing, origin: Pnt, axis_z: Dir, x_start: Dir, len: f64| {
        if let Ok(ax3) = Ax3::new(origin, axis_z, x_start) {
            if let Ok(cyl) = CylindricalSurface::new(ax3, r) {
                let surf = Arc::new(Surface::Cylinder(cyl));
                if let Ok(mf) = MakeFace::surface_bounds(&surf, 0.0, FRAC_PI_2, 0.0, len, tol) {
                    if let Ok(f) = mf.face_result() {
                        let _ = sw.add(f.as_shape());
                    }
                }
            }
        }
    };
    add_edge_cyl(sewing, Pnt::new(x1, y1, z0), Dir::DZ, Dir::DX, dz);
    add_edge_cyl(sewing, Pnt::new(x0, y1, z0), Dir::DZ, Dir::DY, dz);
    add_edge_cyl(sewing, Pnt::new(x0, y0, z0), Dir::DZ, nx, dz);
    add_edge_cyl(sewing, Pnt::new(x1, y0, z0), Dir::DZ, ny, dz);

    add_edge_cyl(sewing, Pnt::new(x0, y1, z1), Dir::DX, Dir::DY, dx);
    add_edge_cyl(sewing, Pnt::new(x0, y0, z1), Dir::DX, Dir::DZ, dx);
    add_edge_cyl(sewing, Pnt::new(x0, y0, z0), Dir::DX, ny, dx);
    add_edge_cyl(sewing, Pnt::new(x0, y1, z0), Dir::DX, nz, dx);

    add_edge_cyl(sewing, Pnt::new(x1, y0, z1), Dir::DY, Dir::DZ, dy);
    add_edge_cyl(sewing, Pnt::new(x0, y0, z1), Dir::DY, nx, dy);
    add_edge_cyl(sewing, Pnt::new(x0, y0, z0), Dir::DY, nz, dy);
    add_edge_cyl(sewing, Pnt::new(x1, y0, z0), Dir::DY, Dir::DX, dy);

    // 8 eighth-sphere corner patches.
    let corners = [
        (Pnt::new(x1, y1, z1), 0.0, FRAC_PI_2, 0.0, FRAC_PI_2),
        (Pnt::new(x0, y1, z1), FRAC_PI_2, PI, 0.0, FRAC_PI_2),
        (Pnt::new(x0, y0, z1), PI, 3.0 * FRAC_PI_2, 0.0, FRAC_PI_2),
        (Pnt::new(x1, y0, z1), 3.0 * FRAC_PI_2, TAU, 0.0, FRAC_PI_2),
        (Pnt::new(x1, y1, z0), 0.0, FRAC_PI_2, -FRAC_PI_2, 0.0),
        (Pnt::new(x0, y1, z0), FRAC_PI_2, PI, -FRAC_PI_2, 0.0),
        (Pnt::new(x0, y0, z0), PI, 3.0 * FRAC_PI_2, -FRAC_PI_2, 0.0),
        (Pnt::new(x1, y0, z0), 3.0 * FRAC_PI_2, TAU, -FRAC_PI_2, 0.0),
    ];
    for (cp, u0, u1, v0, v1) in corners {
        if let Ok(ax3) = Ax3::new(cp, Dir::DZ, Dir::DX) {
            if let Ok(sph) = SphericalSurface::new(ax3, r) {
                let surf = Arc::new(Surface::Sphere(sph));
                if let Ok(mf) = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol) {
                    if let Ok(f) = mf.face_result() {
                        // the eighth of a ball whole, its degenerated pole edge kept: without it the
                        // wire does not close in UV and the face is not valid
                        let _ = sewing.add(f.as_shape());
                    }
                }
            }
        }
    }

    Ok(())
}

fn make_torus_or_revol_band(
    center: Pnt,
    n_dir: Dir,
    x_dir: Dir,
    major: f64,
    minor: f64,
    v0: f64,
    v1: f64,
    reverse: bool,
    tol: f64,
) -> std::result::Result<Face, OffsetError> {
    let ax3 = Ax3::new(center, n_dir, x_dir).map_err(|_| OffsetError::UnknownError)?;
    let surf: Arc<Surface> = if major > minor + tol * 10.0 {
        let tor = ToroidalSurface::new(ax3, major, minor).map_err(|_| OffsetError::UnknownError)?;
        Arc::new(Surface::Torus(tor))
    } else {
        // Horn and spindle tori (major <= minor) as a turned circle: STEP export writes them as
        // DEGENERATE_TOROIDAL_SURFACE with the part the face is on (a TOROIDAL_SURFACE must have
        // its tube clear of the axis).
        let y_dir = *ax3.y_direction();
        let arc_center = center.translated(&Vec3::from_dir(&x_dir).multiplied(major));
        let circ_ax2 =
            Ax2::new(arc_center, y_dir.reversed(), x_dir).map_err(|_| OffsetError::UnknownError)?;
        let circ = Circle::new(circ_ax2, minor).map_err(|_| OffsetError::UnknownError)?;
        let ch = Arc::new(Curve::Circle(circ));
        let rev = SurfaceOfRevolution::new(ch, &Ax1::new(center, n_dir));
        Arc::new(Surface::Revolution(rev))
    };
    let mf = MakeFace::surface_bounds(&surf, 0.0, TAU, v0, v1, tol)
        .map_err(|_| OffsetError::UnknownError)?;
    let mut f = mf
        .face_result()
        .map_err(|_| OffsetError::UnknownError)?
        .clone();
    if reverse {
        f = Face::try_from(crate::shape_maps::reversed_clone(f.as_shape()))
            .map_err(|_| OffsetError::UnknownError)?;
    }
    Ok(f)
}

/// A hole of radius `r` through or into a solid grown by `g`: the radius its mouths have in the
/// result, and whether its wall survives. Grown by less than its radius the hole narrows to a
/// wall of radius `r - g`. Where that is no wider than the modelling tolerance (the sewing
/// tolerance, and the least uncertainty a STEP file of it declares) the hole is closed and its
/// mouths taken at radius `g`, so that each rim's tube comes onto the axis exactly (a horn torus)
/// instead of leaving a wall and circles narrower than the tolerance, which a reader may merge
/// into anything (docs/STATUS.md, "Holes narrower than the tolerance"). What that moves is
/// `closing_change`; the caller refuses where it is not under `CLOSING_BOUND` of the volume.
fn hole_after_growth(r: f64, g: f64, tol: f64) -> (f64, bool) {
    if g >= r {
        (r, false)
    } else if r - g <= tol.max(1e-6) {
        (g, false)
    } else {
        (r, true)
    }
}

/// A round of radius `r` left by an offset, or 0 where it is no wider than the modelling
/// tolerance (as `hole_after_growth` takes it): the edge is then sharp, its faces where they
/// are, which moves the volume by (1 - pi/4) r² and the area by (2 - pi/2) r for each length of
/// edge, far under `CLOSING_BOUND` of either.
fn round_after(r: f64, tol: f64) -> f64 {
    if r <= tol.max(1e-6) {
        0.0
    } else {
        r
    }
}

/// The most a closed hole may change a grown solid's volume, as a fraction of it.
const CLOSING_BOUND: f64 = 1e-7;

/// The volume closing a hole of radius `r` adds to a solid grown by `g < r`: its wall of radius
/// `rho = r - g` over `length`, and at each of `mouths` mouths the rim's tube of radius `g` about
/// a circle of radius `r` against one of radius `g`, a revolved quarter disk each:
/// pi g rho (2 g + rho - pi g / 2), first order 1.35 g² rho.
fn closing_change(r: f64, g: f64, length: f64, mouths: f64) -> f64 {
    let rho = r - g;
    PI * rho * rho * length.max(0.0) + mouths * PI * g * rho * (2.0 * g + rho - FRAC_PI_2 * g)
}

/// The sewing tolerance of a grown solid with holes: the usual one, but under a quarter of the
/// narrowest wall it keeps, whose circles are then never merged with each other.
fn sew_tolerance(tol: f64, narrowest: f64) -> f64 {
    tol.max(1e-6).min(narrowest / 4.0)
}

fn make_disk_face(
    center: Pnt,
    normal: Dir,
    x_dir: Dir,
    radius: f64,
    tol: f64,
) -> std::result::Result<Face, OffsetError> {
    let ax3 = Ax3::new(center, normal, x_dir).map_err(|_| OffsetError::UnknownError)?;
    let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
    let ax2 = Ax2::new(center, normal, x_dir).map_err(|_| OffsetError::UnknownError)?;
    let circ = Circle::new(ax2, radius).map_err(|_| OffsetError::UnknownError)?;
    let ch = Arc::new(Curve::Circle(circ));
    let me = MakeEdge::curve_params(&ch, 0.0, TAU).map_err(|_| OffsetError::UnknownError)?;
    let e = me.edge().map_err(|_| OffsetError::UnknownError)?;
    let bb = Builder;
    let w = bb.make_wire();
    let _ = bb.add(w.as_shape(), e.as_shape());
    w.as_shape().set_closed(true);
    let _ = tol;
    let mf = MakeFace::surface_wire(&surf, &w, true).map_err(|_| OffsetError::UnknownError)?;
    mf.face_result()
        .map_err(|_| OffsetError::UnknownError)
        .cloned()
}

fn offset_bored_box(
    info: &BoredBoxInfo,
    offset: f64,
    join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    if !matches!(join, JoinType::Arc) {
        return Err(OffsetError::UnknownError);
    }

    let bore_axis = info.bore_slot / 2;
    let bore_pos = (info.bore_slot % 2) == 1;
    let n_bore = match info.bore_slot {
        0 => Dir::DX.reversed(),
        1 => Dir::DX,
        2 => Dir::DY.reversed(),
        3 => Dir::DY,
        4 => Dir::DZ.reversed(),
        5 => Dir::DZ,
        _ => return Err(OffsetError::UnknownError),
    };
    let x_bore = match bore_axis {
        0 => Dir::DY,
        1 => Dir::DZ,
        _ => Dir::DX,
    };
    let n_vec = Vec3::from_dir(&n_bore);
    let r = info.bore_radius;
    let depth = info.bore_depth;
    // grown, the bore narrows or closes (`hole_after_growth`)
    let (r, open) = if offset > 0.0 {
        hole_after_growth(r, offset, tol)
    } else {
        (r, true)
    };
    if offset > 0.0 && !open && info.bore_radius > offset {
        // the box before growing, its rounded edges and the bore cut away, is inside the result
        let e = [0, 1, 2].map(|k| info.max[k] - info.min[k]);
        let slab = e[0] * e[1] * e[2] / e.iter().fold(f64::INFINITY, |a, &b| a.min(b));
        let least_volume = slab
            * (e.iter().fold(f64::INFINITY, |a, &b| a.min(b)) - 2.0 * info.fillet)
            - PI * info.bore_radius * info.bore_radius * info.bore_depth;
        let change = closing_change(info.bore_radius, offset, info.bore_depth - offset, 1.0);
        if change > CLOSING_BOUND * least_volume {
            return Err(OffsetError::UnknownError);
        }
    }
    let narrowest = if offset > 0.0 && open {
        r - offset
    } else {
        f64::INFINITY
    };
    let mut sewing = Sewing::new(sew_tolerance(tol, narrowest), true, true, false, false);

    if offset > 0.0 {
        let g = offset;
        let r_out = info.fillet + g;
        let cmin = [
            info.min[0] + info.fillet,
            info.min[1] + info.fillet,
            info.min[2] + info.fillet,
        ];
        let cmax = [
            info.max[0] - info.fillet,
            info.max[1] - info.fillet,
            info.max[2] - info.fillet,
        ];
        let hole_center = info.bore_center.translated(&n_vec.multiplied(g));

        add_rounded_box_faces_with_hole(
            &mut sewing,
            cmin,
            cmax,
            r_out,
            info.bore_slot,
            hole_center,
            r,
            tol,
        )?;

        let gd = (g - depth).max(0.0);
        let u = r.min((g * g - gd * gd).max(0.0).sqrt());
        let rho_bot = (r - u).max(0.0);
        let phi = (u / g).clamp(0.0, 1.0).asin();

        // 1. Rim torus / spindle collar around (bore_center, r) with minor radius g.
        if phi > 1e-9 {
            let tor_f = make_torus_or_revol_band(
                info.bore_center,
                n_bore,
                x_bore,
                r,
                g,
                FRAC_PI_2,
                FRAC_PI_2 + phi,
                false,
                tol,
            )?;
            let _ = sewing.add(tor_f.as_shape());
        }

        // 2. Narrowed cylindrical bore wall (only when bore stays open: g < r and g < depth). A
        // floor that comes within the tolerance of the mouth is taken at it, where the rim ends.
        let floor_up = depth - g > tol;
        if open && floor_up {
            let floor_g_center = info.bore_center.translated(&n_vec.multiplied(g - depth));
            let ax3 = Ax3::new(floor_g_center, n_bore, x_bore)
                .map_err(|_| OffsetError::UnknownError)?;
            let cyl = CylindricalSurface::new(ax3, r - g).map_err(|_| OffsetError::UnknownError)?;
            let surf = Arc::new(Surface::Cylinder(cyl));
            let mf = MakeFace::surface_bounds(&surf, 0.0, TAU, 0.0, depth - g, tol)
                .map_err(|_| OffsetError::UnknownError)?;
            let f = mf.face_result().map_err(|_| OffsetError::UnknownError)?;
            let f_rev = crate::shape_maps::reversed_clone(f.as_shape());
            let _ = sewing.add(&f_rev);
        }

        // 3. Raised bore floor disk (only when rho_bot > 0, i.e., not a cusp point on axis).
        if rho_bot > tol {
            let floor_g_center =
                info.bore_center
                    .translated(&n_vec.multiplied(if (depth - g).abs() > tol {
                        g - depth
                    } else {
                        0.0
                    }));
            let disk = make_disk_face(floor_g_center, n_bore, x_bore, rho_bot, tol)?;
            let _ = sewing.add(disk.as_shape());
        }
    } else {
        let t = -offset;
        let r_out = round_after(info.fillet - t, tol);
        let margin = t + r_out;
        let cmin = [
            info.min[0] + margin,
            info.min[1] + margin,
            info.min[2] + margin,
        ];
        let cmax = [
            info.max[0] - margin,
            info.max[1] - margin,
            info.max[2] - margin,
        ];
        for axis in 0..3 {
            if cmax[axis] - cmin[axis] <= tol * 10.0 {
                return Err(OffsetError::UnknownError);
            }
        }
        // Check lowered bore floor stays strictly above the opposite outer face.
        let box_h = info.max[bore_axis] - info.min[bore_axis];
        if depth + 2.0 * t >= box_h - tol * 10.0 {
            return Err(OffsetError::UnknownError);
        }

        let m = depth.min(t);
        let e = t - m;
        let phi = (e / t).clamp(-1.0, 1.0).acos();
        let rho_mouth = r + t * occt_libm::sin(phi);
        let hole_center = info.bore_center.translated(&n_vec.multiplied(-t));

        add_rounded_box_faces_with_hole(
            &mut sewing,
            cmin,
            cmax,
            r_out,
            info.bore_slot,
            hole_center,
            rho_mouth,
            tol,
        )?;

        let floor_center = info.bore_center.translated(&n_vec.multiplied(-depth));

        // 1. Widened straight cylindrical bore wall (only when depth > t).
        if depth - t > tol * 10.0 {
            let ax3 =
                Ax3::new(floor_center, n_bore, x_bore).map_err(|_| OffsetError::UnknownError)?;
            let cyl = CylindricalSurface::new(ax3, r + t).map_err(|_| OffsetError::UnknownError)?;
            let surf = Arc::new(Surface::Cylinder(cyl));
            let mf = MakeFace::surface_bounds(&surf, 0.0, TAU, 0.0, depth - t, tol)
                .map_err(|_| OffsetError::UnknownError)?;
            let f = mf.face_result().map_err(|_| OffsetError::UnknownError)?;
            let f_rev = crate::shape_maps::reversed_clone(f.as_shape());
            let _ = sewing.add(&f_rev);
        }

        // 2. Floor-rim torus fillet (centered at floor_center, major = r, minor = t).
        if phi > 1e-9 {
            let tor_f = make_torus_or_revol_band(
                floor_center,
                n_bore,
                x_bore,
                r,
                t,
                -FRAC_PI_2,
                -FRAC_PI_2 + phi,
                true,
                tol,
            )?;
            let _ = sewing.add(tor_f.as_shape());
        }

        // 3. Lowered flat bore floor disk (radius r at floor_center - t * n_bore).
        let lowered_floor = floor_center.translated(&n_vec.multiplied(-t));
        let disk = make_disk_face(lowered_floor, n_bore, x_bore, r, tol)?;
        let _ = sewing.add(disk.as_shape());
    }

    let _ = bore_pos;
    sewing.perform().map_err(|_| OffsetError::UnknownError)?;
    wrap_shell_as_solid(sewing.sewed_shape())
}

// ===========================================================================
// Analytic Torus & Partial Torus (ring / horn / spindle + open-ended shell)
// ===========================================================================

struct TorusInfo {
    axis: Ax3,
    major: f64,
    minor: f64,
}

fn detect_torus(shape: &Shape) -> Option<TorusInfo> {
    let mut tor_opt = None;
    let mut count = 0usize;
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        count += 1;
        let f = Face::try_from(exp.current().clone()).ok()?;
        let surf = bt::surface_transformed(&f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Torus(t) => {
                tor_opt = Some(TorusInfo {
                    axis: *t.position(),
                    major: t.major_radius(),
                    minor: t.minor_radius(),
                });
            }
            _ => return None,
        }
        exp.next();
    }
    if count == 1 {
        tor_opt
    } else {
        None
    }
}

fn offset_torus(info: &TorusInfo, offset: f64, tol: f64) -> std::result::Result<Shape, OffsetError> {
    let nr = info.minor + offset;
    if nr <= tol {
        return Err(OffsetError::UnknownError);
    }
    let ax2 = Ax2::new(
        *info.axis.location(),
        *info.axis.direction(),
        *info.axis.x_direction(),
    )
    .map_err(|_| OffsetError::UnknownError)?;

    if nr < info.major - tol {
        let s = MakeOneAxis::torus_axes(ax2, info.major, nr)
            .solid()
            .map_err(|_| OffsetError::UnknownError)?;
        return Ok(s.as_shape().clone());
    }

    // Horn torus (nr == major) or spindle torus outer envelope (nr > major):
    // revolve meridian arc v in [-v_max, +v_max] where r(v) = major + nr*cos(v) >= 0.
    let v_max = (-info.major / nr).clamp(-1.0, 1.0).acos();
    let f = make_torus_or_revol_band(
        *info.axis.location(),
        *info.axis.direction(),
        *info.axis.x_direction(),
        info.major,
        nr,
        -v_max,
        v_max,
        false,
        tol,
    )?;
    let bb = Builder;
    let sh: Shell = bb.make_shell();
    let _ = bb.add(sh.as_shape(), f.as_shape());
    sh.as_shape().set_closed(true);
    let solid = wrap_shell_as_solid(sh.as_shape())?;
    Ok(solid)
}

struct PartialTorusInfo {
    axis: Ax3,
    major: f64,
    minor: f64,
    u0: f64,
    u1: f64,
    tor_face: Face,
    end_faces: [Face; 2],
}

fn detect_partial_torus(shape: &Shape, tol: f64) -> Option<PartialTorusInfo> {
    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 3 {
        return None;
    }
    let mut tor_face: Option<(Face, ToroidalSurface)> = None;
    let mut planes: Vec<Face> = Vec::new();
    for f in faces {
        let surf = bt::surface_transformed(&f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Torus(t) => {
                if tor_face.is_some() {
                    return None;
                }
                tor_face = Some((f, *t));
            }
            Surface::Plane(_) => planes.push(f),
            _ => return None,
        }
    }
    let (tf, tor) = tor_face?;
    if planes.len() != 2 {
        return None;
    }

    // Extract u range [u0, u1] of the torus face from its 2D pcurves.
    let mut umin = f64::INFINITY;
    let mut umax = f64::NEG_INFINITY;
    let mut exp_e = Explorer::find(tf.as_shape(), ShapeEnum::Edge);
    while exp_e.more() {
        if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
            let (Some(c2d), t0, t1, _) = bt::curve_on_surface(&e, &tf) else {
                exp_e.next();
                continue;
            };
            for k in 0..=4 {
                let t = t0 + (t1 - t0) * (k as f64) / 4.0;
                if let Ok(uv) = c2d.value(t) {
                    umin = umin.min(uv.x());
                    umax = umax.max(uv.x());
                }
            }
        }
        exp_e.next();
    }
    if !umin.is_finite() || umax - umin <= tol || umax - umin >= TAU - 1e-3 {
        return None;
    }
    Some(PartialTorusInfo {
        axis: *tor.position(),
        major: tor.major_radius(),
        minor: tor.minor_radius(),
        u0: umin,
        u1: umax,
        tor_face: tf,
        end_faces: [planes[0].clone(), planes[1].clone()],
    })
}

fn make_annular_disk_face(
    center: Pnt,
    normal: Dir,
    x_dir: Dir,
    r_outer: f64,
    r_inner: f64,
) -> std::result::Result<Face, OffsetError> {
    let ax3 = Ax3::new(center, normal, x_dir).map_err(|_| OffsetError::UnknownError)?;
    let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
    let ax2 = Ax2::new(center, normal, x_dir).map_err(|_| OffsetError::UnknownError)?;
    let bb = Builder;

    let c_out = Circle::new(ax2, r_outer).map_err(|_| OffsetError::UnknownError)?;
    let e_out = MakeEdge::curve_params(&Arc::new(Curve::Circle(c_out)), 0.0, TAU)
        .map_err(|_| OffsetError::UnknownError)?
        .edge()
        .map_err(|_| OffsetError::UnknownError)?
        .clone();
    let w_out = bb.make_wire();
    let _ = bb.add(w_out.as_shape(), e_out.as_shape());
    w_out.as_shape().set_closed(true);

    let c_in = Circle::new(ax2, r_inner).map_err(|_| OffsetError::UnknownError)?;
    let e_in = MakeEdge::curve_params(&Arc::new(Curve::Circle(c_in)), 0.0, TAU)
        .map_err(|_| OffsetError::UnknownError)?
        .edge()
        .map_err(|_| OffsetError::UnknownError)?
        .clone();
    let e_in_rev = crate::shape_maps::reversed_clone(e_in.as_shape());
    let w_in = bb.make_wire();
    let _ = bb.add(w_in.as_shape(), &e_in_rev);
    w_in.as_shape().set_closed(true);

    let mut mf =
        MakeFace::surface_wire(&surf, &w_out, true).map_err(|_| OffsetError::UnknownError)?;
    let _ = mf.add(&w_in);
    mf.face_result()
        .map_err(|_| OffsetError::UnknownError)
        .cloned()
}

fn thick_solid_partial_torus(
    info: &PartialTorusInfo,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let close_tor = closing.contains(&ShapeKey(info.tor_face.as_shape().clone()));
    let close_e0 = closing.contains(&ShapeKey(info.end_faces[0].as_shape().clone()));
    let close_e1 = closing.contains(&ShapeKey(info.end_faces[1].as_shape().clone()));
    if close_tor || !close_e0 || !close_e1 {
        return Err(OffsetError::UnknownError);
    }

    let (r_out, r_in) = if offset < 0.0 {
        (info.minor, info.minor + offset)
    } else {
        (info.minor + offset, info.minor)
    };
    if r_in <= tol || r_out >= info.major - tol {
        return Err(OffsetError::UnknownError);
    }

    let mut sewing = Sewing::new(tol.max(1e-6), true, true, false, false);
    let tor_out = ToroidalSurface::new(info.axis, info.major, r_out)
        .map_err(|_| OffsetError::UnknownError)?;
    let f_out = MakeFace::surface_bounds(
        &Arc::new(Surface::Torus(tor_out)),
        info.u0,
        info.u1,
        0.0,
        TAU,
        tol,
    )
    .map_err(|_| OffsetError::UnknownError)?
    .face_result()
    .map_err(|_| OffsetError::UnknownError)?
    .clone();
    let _ = sewing.add(f_out.as_shape());

    let tor_in = ToroidalSurface::new(info.axis, info.major, r_in)
        .map_err(|_| OffsetError::UnknownError)?;
    let f_in = MakeFace::surface_bounds(
        &Arc::new(Surface::Torus(tor_in)),
        info.u0,
        info.u1,
        0.0,
        TAU,
        tol,
    )
    .map_err(|_| OffsetError::UnknownError)?
    .face_result()
    .map_err(|_| OffsetError::UnknownError)?
    .clone();
    let f_in_rev = crate::shape_maps::reversed_clone(f_in.as_shape());
    let _ = sewing.add(&f_in_rev);

    // Annular end caps at u0 (outward normal = -theta(u0)) and u1 (outward normal = +theta(u1)).
    // Use `r_dir` as circle X-axis so the closed circle seam vertex matches the torus v=0 seam!
    let loc = *info.axis.location();
    let x_vec = Vec3::from_dir(info.axis.x_direction());
    let y_vec = Vec3::from_dir(info.axis.y_direction());
    for (u, sign) in [(info.u0, -1.0), (info.u1, 1.0)] {
        let (sin_u, cos_u) = occt_libm::sin_cos(u);
        let r_hat = x_vec.multiplied(cos_u).added(&y_vec.multiplied(sin_u));
        let t_hat = x_vec
            .multiplied(-sin_u * sign)
            .added(&y_vec.multiplied(cos_u * sign));
        let cap_center = loc.translated(&r_hat.multiplied(info.major));
        let cap_normal = Dir::from_vec(t_hat).map_err(|_| OffsetError::UnknownError)?;
        let cap_x = Dir::from_vec(r_hat).map_err(|_| OffsetError::UnknownError)?;
        let cap_f = make_annular_disk_face(cap_center, cap_normal, cap_x, r_out, r_in)?;
        let _ = sewing.add(cap_f.as_shape());
    }

    sewing.perform().map_err(|_| OffsetError::UnknownError)?;
    let solid = wrap_shell_as_solid(sewing.sewed_shape())?;
    let pos_vol = occt_gprop::brep_gprop::volume_properties(&solid, false, false)
        .map(|gp| gp.mass() > tol * tol * tol)
        .unwrap_or(false);
    if pos_vol && shell_builders::is_shell_closed_manifold(&solid) {
        Ok(solid)
    } else {
        Err(OffsetError::UnknownError)
    }
}

// ===========================================================================
// Analytic Uniformly Rounded Box detection & offsetting
// ===========================================================================

struct RoundedBoxInfo {
    min: [f64; 3],
    max: [f64; 3],
    fillet: f64,
}

fn detect_rounded_box(shape: &Shape, tol: f64) -> Option<RoundedBoxInfo> {
    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 26 {
        return None;
    }

    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut seen_dir = [false; 6];
    let mut cyl_radii: Vec<f64> = Vec::new();
    let mut other_cnt = 0usize;

    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Plane(_) => {
                let (n, p) = face_outward_normal(f)?;
                let c = [n.x(), n.y(), n.z()];
                let coord = [p.x(), p.y(), p.z()];
                let mut matched = false;
                for axis in 0..3 {
                    if (c[axis].abs() - 1.0).abs() < 1e-6 {
                        let slot = axis * 2 + if c[axis] > 0.0 { 1 } else { 0 };
                        seen_dir[slot] = true;
                        if c[axis] > 0.0 {
                            max[axis] = coord[axis];
                        } else {
                            min[axis] = coord[axis];
                        }
                        matched = true;
                        break;
                    }
                }
                if !matched {
                    return None;
                }
            }
            Surface::Cylinder(cyl) => {
                if f.orientation() == Orientation::Reversed {
                    return None;
                }
                cyl_radii.push(cyl.radius());
            }
            _ => {
                other_cnt += 1;
            }
        }
    }

    if !seen_dir.iter().all(|&b| b) || cyl_radii.len() != 12 || other_cnt != 8 {
        return None;
    }
    let fillet = cyl_radii[0];
    if fillet <= tol * 10.0 || !cyl_radii.iter().all(|&r| (r - fillet).abs() < 1e-4) {
        return None;
    }
    for axis in 0..3 {
        if max[axis] - min[axis] <= 2.0 * fillet + tol * 10.0 {
            return None;
        }
    }
    Some(RoundedBoxInfo { min, max, fillet })
}

fn offset_rounded_box(
    info: &RoundedBoxInfo,
    offset: f64,
    join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let new_min = [
        info.min[0] - offset,
        info.min[1] - offset,
        info.min[2] - offset,
    ];
    let new_max = [
        info.max[0] + offset,
        info.max[1] + offset,
        info.max[2] + offset,
    ];
    for axis in 0..3 {
        if new_max[axis] - new_min[axis] <= tol * 10.0 {
            return Err(OffsetError::UnknownError);
        }
    }

    let new_r = info.fillet + offset;
    if round_after(new_r, tol) == 0.0 {
        // Shrunk to or past the round radius: exact sharp box!
        let s = MakeBox::from_corners(
            &Pnt::new(new_min[0], new_min[1], new_min[2]),
            &Pnt::new(new_max[0], new_max[1], new_max[2]),
        )
        .solid()
        .map_err(|_| OffsetError::UnknownError)?;
        return Ok(s.as_shape().clone());
    }

    if offset > 0.0 && !matches!(join, JoinType::Arc) {
        return Err(OffsetError::UnknownError);
    }

    let core = BoxInfo {
        min: [
            info.min[0] + info.fillet,
            info.min[1] + info.fillet,
            info.min[2] + info.fillet,
        ],
        max: [
            info.max[0] - info.fillet,
            info.max[1] - info.fillet,
            info.max[2] - info.fillet,
        ],
    };
    offset_box(&core, new_r, JoinType::Arc, tol)
}

// ===========================================================================
// Analytic Cut Sphere / Hemisphere Thick Solid
// ===========================================================================

struct CutSphereInfo {
    center: Pnt,
    radius: f64,
    plane_normal: Vec3, // outward normal of the flat cut face
    plane_h: f64,       // signed distance (P_plane - center) · plane_normal
    sph_face: Face,
    flat_face: Face,
}

fn detect_cut_sphere(shape: &Shape, tol: f64) -> Option<CutSphereInfo> {
    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 2 {
        return None;
    }
    let mut sph_opt: Option<(Face, SphericalSurface)> = None;
    let mut pl_opt: Option<(Face, Vec3, Pnt)> = None;
    for f in faces {
        let surf = bt::surface_transformed(&f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Sphere(s) => sph_opt = Some((f, *s)),
            Surface::Plane(_) => {
                let (n, p) = face_outward_normal(&f)?;
                pl_opt = Some((f, n, p));
            }
            _ => return None,
        }
    }
    let (sph_face, sph) = sph_opt?;
    let (flat_face, plane_normal, plane_pt) = pl_opt?;
    let center = *sph.position().location();
    let radius = sph.radius();
    let plane_h = Vec3::from_points(&center, &plane_pt).dot(&plane_normal);
    let eps = (radius * 1e-9).min(tol).max(1e-15);
    if plane_h.abs() >= radius - eps {
        return None;
    }
    Some(CutSphereInfo {
        center,
        radius,
        plane_normal,
        plane_h,
        sph_face,
        flat_face,
    })
}

fn extract_sphere_face(solid: &Shape) -> Option<Face> {
    let mut exp = Explorer::find(solid, ShapeEnum::Face);
    while exp.more() {
        if let Ok(f) = Face::try_from(exp.current().clone()) {
            if let Ok(Some(surf)) = bt::surface_transformed(&f) {
                let inner = match surf.as_ref() {
                    Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
                    other => other,
                };
                if matches!(inner, Surface::Sphere(_)) {
                    return Some(f);
                }
            }
        }
        exp.next();
    }
    None
}

fn thick_solid_cut_sphere(
    input: &Shape,
    info: &CutSphereInfo,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    let close_flat = closing.contains(&ShapeKey(info.flat_face.as_shape().clone()));
    let close_sph = closing.contains(&ShapeKey(info.sph_face.as_shape().clone()));
    if close_flat == close_sph {
        return Err(OffsetError::UnknownError);
    }

    let n_dir = Dir::from_vec(info.plane_normal).map_err(|_| OffsetError::UnknownError)?;
    let ax3 = Ax3::from_pnt_dir(info.center, n_dir);
    let x_dir = *ax3.x_direction();
    let ax2 = Ax2::new(info.center, n_dir, x_dir).map_err(|_| OffsetError::UnknownError)?;
    let r = info.radius;
    let h = info.plane_h;

    if close_flat {
        if offset < 0.0 {
            let t = -offset;
            let r_in = r - t;
            let eps = (r.min(t) * 1e-5).min(tol).max(1e-12);
            if r_in <= eps {
                return Err(OffsetError::UnknownError);
            }
            if h >= r_in - eps {
                // Sealed opening: inner sphere B(center, r_in) lies inside the cut sphere
                // (or touches the cut plane tangentially at a single point when h == r_in).
                let inner_sph = MakeOneAxis::sphere_axes(ax2, r_in)
                    .solid()
                    .map_err(|_| OffsetError::UnknownError)?;
                let bb = Builder;
                let new_solid: Solid = bb.make_solid();
                let mut exp_sh = Explorer::find(input, ShapeEnum::Shell);
                let mut added_outer = false;
                while exp_sh.more() {
                    let sh = if input.orientation() == Orientation::Reversed {
                        crate::shape_maps::reversed_clone(exp_sh.current())
                    } else {
                        exp_sh.current().clone()
                    };
                    let _ = bb.add(new_solid.as_shape(), &sh);
                    added_outer = true;
                    exp_sh.next();
                }
                if !added_outer {
                    return Err(OffsetError::UnknownError);
                }
                let exp_ish = Explorer::find(inner_sph.as_shape(), ShapeEnum::Shell);
                if !exp_ish.more() {
                    return Err(OffsetError::UnknownError);
                }
                let mut void_sh = exp_ish.current().clone();
                let tmp_v: Solid = bb.make_solid();
                let _ = bb.add(tmp_v.as_shape(), &void_sh);
                if let Ok(gp) =
                    occt_gprop::brep_gprop::volume_properties(tmp_v.as_shape(), false, false)
                {
                    if gp.mass() > 0.0 {
                        void_sh = crate::shape_maps::reversed_clone(&void_sh);
                    }
                }
                let _ = bb.add(new_solid.as_shape(), &void_sh);
                return Ok(new_solid.as_shape().clone());
            }
            if h <= -r_in + eps {
                return Err(OffsetError::UnknownError);
            }
            // Open bowl: outer spherical face + reversed inner spherical face + flat annular rim at h.
            let v_out = (h / r).clamp(-1.0, 1.0).asin();
            let v_in = (h / r_in).clamp(-1.0, 1.0).asin();
            let outer_tmp = MakeOneAxis::sphere_axes_lat(ax2, r, -FRAC_PI_2, v_out, None)
                .map_err(|_| OffsetError::UnknownError)?
                .solid()
                .map_err(|_| OffsetError::UnknownError)?;
            let inner_tmp = MakeOneAxis::sphere_axes_lat(ax2, r_in, -FRAC_PI_2, v_in, None)
                .map_err(|_| OffsetError::UnknownError)?
                .solid()
                .map_err(|_| OffsetError::UnknownError)?;
            let f_out = extract_sphere_face(outer_tmp.as_shape()).ok_or(OffsetError::UnknownError)?;
            let f_in = extract_sphere_face(inner_tmp.as_shape()).ok_or(OffsetError::UnknownError)?;
            let f_in_rev = crate::shape_maps::reversed_clone(f_in.as_shape());
            let r_rim_out = (r * r - h * h).max(0.0).sqrt();
            let r_rim_in = (r_in * r_in - h * h).max(0.0).sqrt();
            if r_rim_out <= r_rim_in + eps || r_rim_in <= eps {
                return Err(OffsetError::UnknownError);
            }
            let rim_center = info.center.translated(&info.plane_normal.multiplied(h));
            let rim = make_annular_disk_face(rim_center, n_dir, x_dir, r_rim_out, r_rim_in)?;

            let sew_tol = ((r_rim_out - r_rim_in).min(r_rim_in).min(r) * 1e-2)
                .min(tol.max(1e-6))
                .max(1e-12);
            let mut sewing = Sewing::new(sew_tol, true, true, false, false);
            let _ = sewing.add(f_out.as_shape());
            let _ = sewing.add(&f_in_rev);
            let _ = sewing.add(rim.as_shape());
            sewing.perform().map_err(|_| OffsetError::UnknownError)?;
            wrap_shell_as_solid(sewing.sewed_shape())
        } else {
            // Outward shell open at flat face: outer sphere R+t, inner sphere R, annular rim at h.
            let r_out = r + offset;
            let v_out = (h / r_out).clamp(-1.0, 1.0).asin();
            let v_in = (h / r).clamp(-1.0, 1.0).asin();
            let outer_tmp = MakeOneAxis::sphere_axes_lat(ax2, r_out, -FRAC_PI_2, v_out, None)
                .map_err(|_| OffsetError::UnknownError)?
                .solid()
                .map_err(|_| OffsetError::UnknownError)?;
            let inner_tmp = MakeOneAxis::sphere_axes_lat(ax2, r, -FRAC_PI_2, v_in, None)
                .map_err(|_| OffsetError::UnknownError)?
                .solid()
                .map_err(|_| OffsetError::UnknownError)?;
            let f_out = extract_sphere_face(outer_tmp.as_shape()).ok_or(OffsetError::UnknownError)?;
            let f_in = extract_sphere_face(inner_tmp.as_shape()).ok_or(OffsetError::UnknownError)?;
            let f_in_rev = crate::shape_maps::reversed_clone(f_in.as_shape());
            let r_rim_out = (r_out * r_out - h * h).max(0.0).sqrt();
            let r_rim_in = (r * r - h * h).max(0.0).sqrt();
            let rim_center = info.center.translated(&info.plane_normal.multiplied(h));
            let rim = make_annular_disk_face(rim_center, n_dir, x_dir, r_rim_out, r_rim_in)?;

            let mut sewing = Sewing::new(tol.max(1e-6), true, true, false, false);
            let _ = sewing.add(f_out.as_shape());
            let _ = sewing.add(&f_in_rev);
            let _ = sewing.add(rim.as_shape());
            sewing.perform().map_err(|_| OffsetError::UnknownError)?;
            wrap_shell_as_solid(sewing.sewed_shape())
        }
    } else {
        // Opening is the spherical dome; the flat face moves by `offset` along `plane_normal`,
        // forming the exact spherical zone between `h` and `h + offset`!
        let (h0, h1) = if offset > 0.0 {
            (h, h + offset)
        } else {
            (h + offset, h)
        };
        if h0 <= -r + tol || h1 >= r - tol || h1 - h0 <= tol {
            return Err(OffsetError::UnknownError);
        }
        let v0 = (h0 / r).clamp(-1.0, 1.0).asin();
        let v1 = (h1 / r).clamp(-1.0, 1.0).asin();
        let zone = MakeOneAxis::sphere_axes_lat(ax2, r, v0, v1, None)
            .map_err(|_| OffsetError::UnknownError)?
            .solid()
            .map_err(|_| OffsetError::UnknownError)?;
        Ok(zone.as_shape().clone())
    }
}

// ===========================================================================
// Analytic Drilled Plate (1..N circular through-holes + 0..K posts) Arc Offset
// ===========================================================================

struct DrilledPlateInfo {
    min: [f64; 3],
    max: [f64; 3],
    hole_axis: usize,
    holes: Vec<(Pnt, f64)>,            // center projected onto min[hole_axis] plane, radius
    posts: Vec<(Pnt, f64, f64, f64)>,  // center on z=0 of axis, radius, z0, z1
}

fn detect_drilled_plate_with_posts(shape: &Shape, tol: f64) -> Option<DrilledPlateInfo> {
    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() < 7 {
        return None;
    }

    let mut slot_planes: [Vec<(Face, f64)>; 6] = Default::default();
    let mut cyls: Vec<(Face, CylindricalSurface, bool)> = Vec::new(); // (face, cyl, is_inward)

    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Plane(_) => {
                let (n, p) = face_outward_normal(f)?;
                let c = [n.x(), n.y(), n.z()];
                let coord = [p.x(), p.y(), p.z()];
                let mut matched = false;
                for axis in 0..3 {
                    if (c[axis].abs() - 1.0).abs() < 1e-6 {
                        let slot = axis * 2 + if c[axis] > 0.0 { 1 } else { 0 };
                        slot_planes[slot].push((f.clone(), coord[axis]));
                        matched = true;
                        break;
                    }
                }
                if !matched {
                    return None;
                }
            }
            Surface::Cylinder(cyl) => {
                let is_inward = f.orientation() == Orientation::Reversed;
                cyls.push((f.clone(), *cyl, is_inward));
            }
            _ => return None,
        }
    }

    if cyls.is_empty() {
        return None;
    }

    // All cylinders must be parallel to a single coordinate axis `hole_axis`.
    let first_dir = Vec3::from_dir(cyls[0].1.position().direction());
    let hole_axis = if first_dir.x().abs() > 1.0 - 1e-6 {
        0
    } else if first_dir.y().abs() > 1.0 - 1e-6 {
        1
    } else if first_dir.z().abs() > 1.0 - 1e-6 {
        2
    } else {
        return None;
    };
    let mut axis_vec_arr = [0.0; 3];
    axis_vec_arr[hole_axis] = 1.0;
    let axis_vec = Vec3::new(axis_vec_arr[0], axis_vec_arr[1], axis_vec_arr[2]);

    for (_, cyl, _) in &cyls {
        let d = Vec3::from_dir(cyl.position().direction());
        if d.dot(&axis_vec).abs() < 1.0 - 1e-6 {
            return None;
        }
    }

    // Extract plate box bounds: non-hole axes have exactly 1 plane per side;
    // hole_axis has 1 plate face per side plus optional circular post caps further out.
    let mut min = [0.0; 3];
    let mut max = [0.0; 3];
    for axis in 0..3 {
        let neg = &slot_planes[axis * 2];
        let pos = &slot_planes[axis * 2 + 1];
        if neg.is_empty() || pos.is_empty() {
            return None;
        }
        if axis != hole_axis {
            if neg.len() != 1 || pos.len() != 1 {
                return None;
            }
            min[axis] = neg[0].1;
            max[axis] = pos[0].1;
        } else {
            // Plate's -hole_axis face has the largest coordinate among neg planes (posts protrude further -);
            // Plate's +hole_axis face has the smallest coordinate among pos planes (posts protrude further +).
            min[axis] = neg
                .iter()
                .map(|(_, c)| *c)
                .fold(f64::NEG_INFINITY, f64::max);
            max[axis] = pos
                .iter()
                .map(|(_, c)| *c)
                .fold(f64::INFINITY, f64::min);
        }
        if max[axis] - min[axis] <= tol * 10.0 {
            return None;
        }
    }

    // Partition cylinders into through-holes (inward, spanning [min, max]) and posts (outward).
    let mut holes: Vec<(Pnt, f64)> = Vec::new();
    let mut posts: Vec<(Pnt, f64, f64, f64)> = Vec::new();

    for (cf, cyl, is_inward) in &cyls {
        let mut z0 = f64::INFINITY;
        let mut z1 = f64::NEG_INFINITY;
        let mut exp_v = Explorer::find(cf.as_shape(), ShapeEnum::Vertex);
        while exp_v.more() {
            if let Ok(v) = Vertex::try_from(exp_v.current().clone()) {
                let p = bt::pnt(&v);
                let z = Vec3::from_points(&Pnt::default(), &p).dot(&axis_vec);
                z0 = z0.min(z);
                z1 = z1.max(z);
            }
            exp_v.next();
        }
        if !z0.is_finite() || z1 - z0 <= tol * 10.0 {
            return None;
        }
        let loc = *cyl.location();
        let mut c_arr = [loc.x(), loc.y(), loc.z()];
        c_arr[hole_axis] = min[hole_axis];
        let c_base = Pnt::new(c_arr[0], c_arr[1], c_arr[2]);
        let rad = cyl.radius();

        // Check cylinder footprint sits strictly inside the plate face.
        for axis in 0..3 {
            if axis == hole_axis {
                continue;
            }
            if c_arr[axis] - rad <= min[axis] + tol * 10.0
                || c_arr[axis] + rad >= max[axis] - tol * 10.0
            {
                return None;
            }
        }

        if *is_inward {
            // Must span the full plate thickness [min[hole_axis], max[hole_axis]].
            if (z0 - min[hole_axis]).abs() > 1e-3 || (z1 - max[hole_axis]).abs() > 1e-3 {
                return None;
            }
            holes.push((c_base, rad));
        } else {
            // Outward post protruding from either max[hole_axis] or min[hole_axis].
            let protrudes_top =
                (z0 - max[hole_axis]).abs() <= 1e-3 && z1 > max[hole_axis] + tol * 10.0;
            let protrudes_bot =
                (z1 - min[hole_axis]).abs() <= 1e-3 && z0 < min[hole_axis] - tol * 10.0;
            if protrudes_top || protrudes_bot {
                posts.push((c_base, rad, z0, z1));
            } else {
                return None;
            }
        }
    }

    if holes.is_empty() && posts.is_empty() {
        return None;
    }

    // Verify all holes are pairwise disjoint so their circular openings on the flat plate
    // faces do not overlap.
    for i in 0..holes.len() {
        for j in (i + 1)..holes.len() {
            if holes[i].0.distance(&holes[j].0) <= holes[i].1 + holes[j].1 + tol * 10.0 {
                return None;
            }
        }
    }

    // Verify expected plane count: 6 plate planes + 1 cap plane per post.
    let total_planes: usize = slot_planes.iter().map(|v| v.len()).sum();
    if total_planes != 6 + posts.len() {
        return None;
    }

    Some(DrilledPlateInfo {
        min,
        max,
        hole_axis,
        holes,
        posts,
    })
}

fn make_box_face_with_circular_holes(
    origin: Pnt,
    normal: Dir,
    xdir: Dir,
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
    holes: &[(Pnt, f64)],
) -> std::result::Result<Face, OffsetError> {
    let ax3 = Ax3::new(origin, normal, xdir).map_err(|_| OffsetError::UnknownError)?;
    let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
    let ux = Vec3::from_dir(&xdir);
    let vy = Vec3::from_dir(ax3.y_direction());
    let pt_uv = |u: f64, v: f64| -> Pnt {
        origin.translated(&ux.multiplied(u).added(&vy.multiplied(v)))
    };
    let p00 = pt_uv(u0, v0);
    let p10 = pt_uv(u1, v0);
    let p11 = pt_uv(u1, v1);
    let p01 = pt_uv(u0, v1);

    let bb = Builder;
    let outer_w = bb.make_wire();
    for (a, b) in [(p00, p10), (p10, p11), (p11, p01), (p01, p00)] {
        let me = MakeEdge::from_points(&a, &b).map_err(|_| OffsetError::UnknownError)?;
        let e = me.edge().map_err(|_| OffsetError::UnknownError)?;
        let _ = bb.add(outer_w.as_shape(), e.as_shape());
    }
    outer_w.as_shape().set_closed(true);

    let mut mf =
        MakeFace::surface_wire(&surf, &outer_w, true).map_err(|_| OffsetError::UnknownError)?;
    for &(hc, hr) in holes {
        let circ_ax2 = Ax2::new(hc, normal, xdir).map_err(|_| OffsetError::UnknownError)?;
        let circ = Circle::new(circ_ax2, hr).map_err(|_| OffsetError::UnknownError)?;
        let ch = Arc::new(Curve::Circle(circ));
        let me_c = MakeEdge::curve_params(&ch, 0.0, TAU).map_err(|_| OffsetError::UnknownError)?;
        let e_c = me_c.edge().map_err(|_| OffsetError::UnknownError)?;
        let e_c_rev = crate::shape_maps::reversed_clone(e_c.as_shape());
        let inner_w = bb.make_wire();
        let _ = bb.add(inner_w.as_shape(), &e_c_rev);
        inner_w.as_shape().set_closed(true);
        let _ = mf.add(&inner_w);
    }
    mf.face_result()
        .map_err(|_| OffsetError::UnknownError)
        .cloned()
}

fn offset_drilled_plate_with_posts(
    info: &DrilledPlateInfo,
    offset: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    if offset <= tol {
        return Err(OffsetError::UnknownError);
    }
    let g = offset;
    let [x0, y0, z0] = info.min;
    let [x1, y1, z1] = info.max;
    let dx = x1 - x0;
    let dy = y1 - y0;
    let dz = z1 - z0;
    let nx = Dir::DX.reversed();
    let ny = Dir::DY.reversed();
    let nz = Dir::DZ.reversed();

    let (n_pos, n_neg, x_hole) = match info.hole_axis {
        0 => (Dir::DX, nx, Dir::DY),
        1 => (Dir::DY, ny, Dir::DZ),
        _ => (Dir::DZ, nz, Dir::DX),
    };
    let neg_slot = info.hole_axis * 2;
    let pos_slot = info.hole_axis * 2 + 1;

    // Each hole as the grown plate has it: a hole whose wall the growth leaves thinner than the
    // tolerance is closed (`hole_after_growth`), its mouths taken at the growth.
    let holes: Vec<(Pnt, f64, bool)> = info
        .holes
        .iter()
        .map(|&(c, r)| {
            let (r, open) = hole_after_growth(r, g, tol);
            (c, r, open)
        })
        .collect();
    let thickness = info.max[info.hole_axis] - info.min[info.hole_axis];
    let closed: f64 = info
        .holes
        .iter()
        .zip(&holes)
        .filter(|(&(_, r), h)| !h.2 && r > g)
        .map(|(&(_, r), _)| closing_change(r, g, thickness, 2.0))
        .sum();
    // the plate before growing, its posts left out, is inside the result
    let least_volume = (x1 - x0) * (y1 - y0) * (z1 - z0)
        - info
            .holes
            .iter()
            .map(|&(_, r)| PI * r * r * thickness)
            .sum::<f64>();
    if closed > CLOSING_BOUND * least_volume {
        return Err(OffsetError::UnknownError);
    }
    // the narrowest wall that is kept: the sewing tolerance stays below it
    let narrowest = holes
        .iter()
        .filter(|h| h.2)
        .map(|h| h.1 - g)
        .fold(f64::INFINITY, f64::min);

    let mut base_solid = if info.holes.is_empty() {
        offset_box(
            &BoxInfo {
                min: info.min,
                max: info.max,
            },
            g,
            JoinType::Arc,
            tol,
        )?
    } else {
        let mut sewing = Sewing::new(sew_tolerance(tol, narrowest), true, true, false, false);
        let top_holes: Vec<(Pnt, f64)> = holes
            .iter()
            .map(|&(c, r, _)| {
                let mut a = [c.x(), c.y(), c.z()];
                a[info.hole_axis] = info.max[info.hole_axis] + g;
                (Pnt::new(a[0], a[1], a[2]), r)
            })
            .collect();
        let bot_holes: Vec<(Pnt, f64)> = holes
            .iter()
            .map(|&(c, r, _)| {
                let mut a = [c.x(), c.y(), c.z()];
                a[info.hole_axis] = info.min[info.hole_axis] - g;
                (Pnt::new(a[0], a[1], a[2]), r)
            })
            .collect();

        let face_specs: [(usize, Pnt, Dir, Dir, f64, f64, f64, f64); 6] = [
            (0, Pnt::new(x0 - g, y0, z0), nx, Dir::DY, 0.0, dy, -dz, 0.0),
            (1, Pnt::new(x1 + g, y0, z0), Dir::DX, Dir::DY, 0.0, dy, 0.0, dz),
            (2, Pnt::new(x0, y0 - g, z0), ny, Dir::DZ, 0.0, dz, -dx, 0.0),
            (3, Pnt::new(x0, y1 + g, z0), Dir::DY, Dir::DZ, 0.0, dz, 0.0, dx),
            (4, Pnt::new(x0, y0, z0 - g), nz, Dir::DX, 0.0, dx, -dy, 0.0),
            (5, Pnt::new(x0, y0, z1 + g), Dir::DZ, Dir::DX, 0.0, dx, 0.0, dy),
        ];

        for (slot, origin, normal, xdir, u0, u1, v0, v1) in face_specs {
            if slot == pos_slot {
                let f = make_box_face_with_circular_holes(
                    origin, normal, xdir, u0, u1, v0, v1, &top_holes,
                )?;
                let _ = sewing.add(f.as_shape());
            } else if slot == neg_slot {
                let f = make_box_face_with_circular_holes(
                    origin, normal, xdir, u0, u1, v0, v1, &bot_holes,
                )?;
                let _ = sewing.add(f.as_shape());
            } else {
                let ax3 = Ax3::new(origin, normal, xdir).map_err(|_| OffsetError::UnknownError)?;
                let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
                let mf = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol)
                    .map_err(|_| OffsetError::UnknownError)?;
                let f = mf.face_result().map_err(|_| OffsetError::UnknownError)?;
                let _ = sewing.add(f.as_shape());
            }
        }

        // 12 quarter-cylinder outer box edge fillets.
        let add_edge_cyl = |sw: &mut Sewing, origin: Pnt, axis_z: Dir, x_start: Dir, len: f64| {
            if let Ok(ax3) = Ax3::new(origin, axis_z, x_start) {
                if let Ok(cyl) = CylindricalSurface::new(ax3, g) {
                    let surf = Arc::new(Surface::Cylinder(cyl));
                    if let Ok(mf) = MakeFace::surface_bounds(&surf, 0.0, FRAC_PI_2, 0.0, len, tol) {
                        if let Ok(f) = mf.face_result() {
                            let _ = sw.add(f.as_shape());
                        }
                    }
                }
            }
        };
        add_edge_cyl(&mut sewing, Pnt::new(x1, y1, z0), Dir::DZ, Dir::DX, dz);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y1, z0), Dir::DZ, Dir::DY, dz);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DZ, nx, dz);
        add_edge_cyl(&mut sewing, Pnt::new(x1, y0, z0), Dir::DZ, ny, dz);

        add_edge_cyl(&mut sewing, Pnt::new(x0, y1, z1), Dir::DX, Dir::DY, dx);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z1), Dir::DX, Dir::DZ, dx);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DX, ny, dx);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y1, z0), Dir::DX, nz, dx);

        add_edge_cyl(&mut sewing, Pnt::new(x1, y0, z1), Dir::DY, Dir::DZ, dy);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z1), Dir::DY, nx, dy);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DY, nz, dy);
        add_edge_cyl(&mut sewing, Pnt::new(x1, y0, z0), Dir::DY, Dir::DX, dy);

        // 8 eighth-sphere outer box corner patches.
        let corners = [
            (Pnt::new(x1, y1, z1), 0.0, FRAC_PI_2, 0.0, FRAC_PI_2),
            (Pnt::new(x0, y1, z1), FRAC_PI_2, PI, 0.0, FRAC_PI_2),
            (Pnt::new(x0, y0, z1), PI, 3.0 * FRAC_PI_2, 0.0, FRAC_PI_2),
            (Pnt::new(x1, y0, z1), 3.0 * FRAC_PI_2, TAU, 0.0, FRAC_PI_2),
            (Pnt::new(x1, y1, z0), 0.0, FRAC_PI_2, -FRAC_PI_2, 0.0),
            (Pnt::new(x0, y1, z0), FRAC_PI_2, PI, -FRAC_PI_2, 0.0),
            (Pnt::new(x0, y0, z0), PI, 3.0 * FRAC_PI_2, -FRAC_PI_2, 0.0),
            (Pnt::new(x1, y0, z0), 3.0 * FRAC_PI_2, TAU, -FRAC_PI_2, 0.0),
        ];
        for (cp, u0, u1, v0, v1) in corners {
            if let Ok(ax3) = Ax3::new(cp, Dir::DZ, Dir::DX) {
                if let Ok(sph) = SphericalSurface::new(ax3, g) {
                    let surf = Arc::new(Surface::Sphere(sph));
                    if let Ok(mf) = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol) {
                        if let Ok(f) = mf.face_result() {
                            // the eighth of a ball whole, its degenerated pole edge kept: without it the
                            // wire does not close in UV and the face is not valid
                            let _ = sewing.add(f.as_shape());
                        }
                    }
                }
            }
        }

        // Per-hole rim torus fillets (or horn/spindle dimples when g >= r) + optional inner cylinder.
        let plate_h = info.max[info.hole_axis] - info.min[info.hole_axis];
        for &(c_base, r, open_hole) in &holes {
            let mut c_top_arr = [c_base.x(), c_base.y(), c_base.z()];
            c_top_arr[info.hole_axis] = info.max[info.hole_axis];
            let c_top = Pnt::new(c_top_arr[0], c_top_arr[1], c_top_arr[2]);
            let mut c_bot_arr = [c_base.x(), c_base.y(), c_base.z()];
            c_bot_arr[info.hole_axis] = info.min[info.hole_axis];
            let c_bot = Pnt::new(c_bot_arr[0], c_bot_arr[1], c_bot_arr[2]);

            let phi = if open_hole {
                FRAC_PI_2
            } else {
                (r / g).clamp(0.0, 1.0).asin()
            };

            let top_tor = make_torus_or_revol_band(
                c_top,
                n_pos,
                x_hole,
                r,
                g,
                FRAC_PI_2,
                FRAC_PI_2 + phi,
                false,
                tol,
            )?;
            let _ = sewing.add(top_tor.as_shape());

            let bot_tor = make_torus_or_revol_band(
                c_bot,
                n_neg,
                x_hole,
                r,
                g,
                FRAC_PI_2,
                FRAC_PI_2 + phi,
                false,
                tol,
            )?;
            let _ = sewing.add(bot_tor.as_shape());

            if open_hole {
                let ax3 = Ax3::new(c_bot, n_pos, x_hole).map_err(|_| OffsetError::UnknownError)?;
                let cyl =
                    CylindricalSurface::new(ax3, r - g).map_err(|_| OffsetError::UnknownError)?;
                let surf = Arc::new(Surface::Cylinder(cyl));
                let mf = MakeFace::surface_bounds(&surf, 0.0, TAU, 0.0, plate_h, tol)
                    .map_err(|_| OffsetError::UnknownError)?;
                let f = mf.face_result().map_err(|_| OffsetError::UnknownError)?;
                let f_rev = crate::shape_maps::reversed_clone(f.as_shape());
                let _ = sewing.add(&f_rev);
            }
        }

        sewing.perform().map_err(|_| OffsetError::UnknownError)?;
        wrap_shell_as_solid(sewing.sewed_shape())?
    };

    // Fuse Minkowski sum (Post_k ⊕ B_g) for each cylindrical post.
    for &(c_base, rp, pz0, pz1) in &info.posts {
        let mut p_arr = [c_base.x(), c_base.y(), c_base.z()];
        p_arr[info.hole_axis] = 0.0;
        let orig = Pnt::new(p_arr[0], p_arr[1], p_arr[2]);
        let cyl_ax3 = Ax3::new(orig, n_pos, x_hole).map_err(|_| OffsetError::UnknownError)?;
        let cinfo = CylinderInfo {
            axis: cyl_ax3,
            radius: rp,
            z_min: pz0,
            z_max: pz1,
            cyl_face: Face::default(),
            bottom_face: None,
            top_face: None,
        };
        let post_grown = offset_cylinder(&cinfo, g, JoinType::Arc, tol)?;
        let mut fuse = Fuse::new(base_solid.clone(), post_grown);
        fuse.build();
        if fuse.is_done() && !fuse.has_errors() && !fuse.shape().is_null() {
            base_solid = fuse.shape().clone();
        } else {
            return Err(OffsetError::UnknownError);
        }
    }

    Ok(base_solid)
}

// ===========================================================================
// Analytic Rounded-Floor Tray Thick Solid (box with 8 lower/vertical edges filleted)
// ===========================================================================

struct RoundedFloorTrayInfo {
    min: [f64; 3],
    max: [f64; 3],
    fillet: f64,
    /// Slot (0:-x, 1:+x, 2:-y, 3:+y, 4:-z, 5:+z) of the unfilleted flat open face.
    open_slot: usize,
    open_face: Face,
}

fn detect_rounded_floor_tray(shape: &Shape, tol: f64) -> Option<RoundedFloorTrayInfo> {
    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 18 {
        return None;
    }

    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut slot_faces: [Option<Face>; 6] = Default::default();
    let mut cyls: Vec<(CylindricalSurface, Pnt)> = Vec::new();
    let mut other_cnt = 0usize;

    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Plane(_) => {
                let (n, p) = face_outward_normal(f)?;
                let c = [n.x(), n.y(), n.z()];
                let coord = [p.x(), p.y(), p.z()];
                let mut matched = false;
                for axis in 0..3 {
                    if (c[axis].abs() - 1.0).abs() < 1e-6 {
                        let slot = axis * 2 + if c[axis] > 0.0 { 1 } else { 0 };
                        if slot_faces[slot].is_some() {
                            return None;
                        }
                        slot_faces[slot] = Some(f.clone());
                        if c[axis] > 0.0 {
                            max[axis] = coord[axis];
                        } else {
                            min[axis] = coord[axis];
                        }
                        matched = true;
                        break;
                    }
                }
                if !matched {
                    return None;
                }
            }
            Surface::Cylinder(cyl) => {
                if f.orientation() == Orientation::Reversed {
                    return None;
                }
                // Compute cylinder midpoint from vertices to identify which face has no fillets.
                let mut sx = 0.0;
                let mut sy = 0.0;
                let mut sz = 0.0;
                let mut vc = 0usize;
                let mut exp_v = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
                while exp_v.more() {
                    if let Ok(v) = Vertex::try_from(exp_v.current().clone()) {
                        let p = bt::pnt(&v);
                        sx += p.x();
                        sy += p.y();
                        sz += p.z();
                        vc += 1;
                    }
                    exp_v.next();
                }
                if vc == 0 {
                    return None;
                }
                let inv = 1.0 / (vc as f64);
                cyls.push((*cyl, Pnt::new(sx * inv, sy * inv, sz * inv)));
            }
            _ => {
                other_cnt += 1;
            }
        }
    }

    if !slot_faces.iter().all(|s| s.is_some()) || cyls.len() != 8 || other_cnt != 4 {
        return None;
    }
    let fillet = cyls[0].0.radius();
    if fillet <= tol * 10.0 || !cyls.iter().all(|(c, _)| (c.radius() - fillet).abs() < 1e-4) {
        return None;
    }
    for axis in 0..3 {
        if max[axis] - min[axis] <= fillet + tol {
            return None;
        }
    }

    // Identify the unique open slot: the flat face whose boundary has 4 circular arcs
    // (radius = fillet) and 4 straight segments (8 edges total) rather than 4 edges!
    // Even simpler: count how many cylinders are parallel to each axis; the open_axis has
    // 4 cylinders parallel to it, and the 4 perpendicular cylinders all lie near the opposite
    // end (floor) of open_axis!
    let mut par_counts = [0usize; 3];
    for (c, _) in &cyls {
        let d = Vec3::from_dir(c.position().direction());
        if d.x().abs() > 1.0 - 1e-6 {
            par_counts[0] += 1;
        } else if d.y().abs() > 1.0 - 1e-6 {
            par_counts[1] += 1;
        } else if d.z().abs() > 1.0 - 1e-6 {
            par_counts[2] += 1;
        } else {
            return None;
        }
    }
    let open_axis = (0..3).find(|&a| par_counts[a] == 4)?;
    if par_counts[(open_axis + 1) % 3] != 2 || par_counts[(open_axis + 2) % 3] != 2 {
        return None;
    }

    // Check whether the 4 perpendicular (floor) cylinders lie closer to min[open_axis] or max[open_axis].
    let mid_ax = 0.5 * (min[open_axis] + max[open_axis]);
    let mut near_min = 0usize;
    let mut near_max = 0usize;
    for (c, mid_p) in &cyls {
        let d = Vec3::from_dir(c.position().direction());
        let da = [d.x().abs(), d.y().abs(), d.z().abs()][open_axis];
        if da < 0.5 {
            let coord = [mid_p.x(), mid_p.y(), mid_p.z()][open_axis];
            if coord < mid_ax {
                near_min += 1;
            } else {
                near_max += 1;
            }
        }
    }
    let open_slot = if near_min == 4 && near_max == 0 {
        open_axis * 2 + 1 // floor is at min, open face is at max (+axis)
    } else if near_max == 4 && near_min == 0 {
        open_axis * 2 // floor is at max, open face is at min (-axis)
    } else {
        return None;
    };

    let open_face = slot_faces[open_slot].clone()?;
    Some(RoundedFloorTrayInfo {
        min,
        max,
        fillet,
        open_slot,
        open_face,
    })
}

fn thick_solid_rounded_floor_tray(
    input: &Shape,
    info: &RoundedFloorTrayInfo,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    if offset >= 0.0
        || closing.len() != 1
        || !closing.contains(&ShapeKey(info.open_face.as_shape().clone()))
    {
        return Err(OffsetError::UnknownError);
    }

    let t = -offset;
    let r = info.fillet;
    let open_axis = info.open_slot / 2;
    let open_pos = (info.open_slot % 2) == 1;
    let ext = t.max(1.0);

    // Check that the inner cavity has positive extent on all 3 axes.
    let mut cmin = info.min;
    let mut cmax = info.max;
    for axis in 0..3 {
        if axis != open_axis {
            cmin[axis] += t;
            cmax[axis] -= t;
            if cmax[axis] - cmin[axis] <= tol * 10.0 {
                return Err(OffsetError::UnknownError);
            }
        } else if open_pos {
            cmin[axis] += t;
            if info.max[axis] - cmin[axis] <= tol * 10.0 {
                return Err(OffsetError::UnknownError);
            }
            cmax[axis] += ext;
        } else {
            cmax[axis] -= t;
            if cmax[axis] - info.min[axis] <= tol * 10.0 {
                return Err(OffsetError::UnknownError);
            }
            cmin[axis] -= ext;
        }
    }

    let s = r - t;
    let cavity = if s <= tol {
        // Wall thickness >= round: sharp box cavity!
        MakeBox::from_corners(
            &Pnt::new(cmin[0], cmin[1], cmin[2]),
            &Pnt::new(cmax[0], cmax[1], cmax[2]),
        )
        .solid()
        .map_err(|_| OffsetError::UnknownError)?
        .as_shape()
        .clone()
    } else {
        // Wall thickness < round: cavity has fillet radius s = r - t on the 4 floor + 4 vertical
        // edges. Build via offset_box of core box extended past the open face so the opposite
        // end's rounding sits completely outside `input`.
        let mut core_min = [cmin[0] + s, cmin[1] + s, cmin[2] + s];
        let mut core_max = [cmax[0] - s, cmax[1] - s, cmax[2] - s];
        if open_pos {
            core_max[open_axis] = info.max[open_axis] + ext + s;
        } else {
            core_min[open_axis] = info.min[open_axis] - ext - s;
        }
        for axis in 0..3 {
            if core_max[axis] - core_min[axis] <= tol * 10.0 {
                return Err(OffsetError::UnknownError);
            }
        }
        offset_box(
            &BoxInfo {
                min: core_min,
                max: core_max,
            },
            s,
            JoinType::Arc,
            tol,
        )?
    };

    let run_cut = |base: Shape| -> Option<Shape> {
        let mut cut = Cut::new(base, cavity.clone());
        cut.build();
        if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
            let res = cut.shape().clone();
            let pos_vol = occt_gprop::brep_gprop::volume_properties(&res, false, false)
                .map(|gp| gp.mass() > tol * tol * tol)
                .unwrap_or(false);
            if pos_vol && shell_builders::is_shell_closed_manifold(&res) {
                return Some(res);
            }
        }
        None
    };

    if let Some(res) = run_cut(input.clone()) {
        return Ok(res);
    }

    // Retry with an exact analytic outer tray reconstructed via offset_box + Common clip
    // (avoids any fillet_edges BSpline corner quirks in BOP Cut).
    let mut o_core_min = [info.min[0] + r, info.min[1] + r, info.min[2] + r];
    let mut o_core_max = [info.max[0] - r, info.max[1] - r, info.max[2] - r];
    if open_pos {
        o_core_max[open_axis] = info.max[open_axis] + r + 1.0;
    } else {
        o_core_min[open_axis] = info.min[open_axis] - r - 1.0;
    }
    let rounded_outer = offset_box(
        &BoxInfo {
            min: o_core_min,
            max: o_core_max,
        },
        r,
        JoinType::Arc,
        tol,
    )?;
    let clip_box = MakeBox::from_corners(
        &Pnt::new(info.min[0] - 1.0, info.min[1] - 1.0, info.min[2] - 1.0)
            .translated(&Vec3::new(
                if info.open_slot == 0 { 1.0 } else { 0.0 },
                if info.open_slot == 2 { 1.0 } else { 0.0 },
                if info.open_slot == 4 { 1.0 } else { 0.0 },
            )),
        &Pnt::new(info.max[0] + 1.0, info.max[1] + 1.0, info.max[2] + 1.0)
            .translated(&Vec3::new(
                if info.open_slot == 1 { -1.0 } else { 0.0 },
                if info.open_slot == 3 { -1.0 } else { 0.0 },
                if info.open_slot == 5 { -1.0 } else { 0.0 },
            )),
    )
    .solid()
    .map_err(|_| OffsetError::UnknownError)?;
    let mut cmn = Common::new(rounded_outer, clip_box.as_shape().clone());
    cmn.build();
    if cmn.is_done() && !cmn.has_errors() && !cmn.shape().is_null() {
        if let Some(res) = run_cut(cmn.shape().clone()) {
            return Ok(res);
        }
    }
    Err(OffsetError::UnknownError)
}

// ===========================================================================
// Analytic Countersunk / Axisymmetric-Through-Holed Plate Offset
// ===========================================================================

struct CountersunkPlateInfo {
    min: [f64; 3],
    max: [f64; 3],
    hole_axis: usize,
    hole_center_base: Pnt, // projected onto min[hole_axis]
    /// Ordered wall segments from z = min[hole_axis] up to z = max[hole_axis]: (r0, z0, r1, z1).
    segs: Vec<(f64, f64, f64, f64)>,
}

fn detect_countersunk_plate(shape: &Shape, tol: f64) -> Option<CountersunkPlateInfo> {
    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() < 8 {
        return None;
    }

    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut seen_dir = [false; 6];
    let mut hole_faces: Vec<Face> = Vec::new();

    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Plane(_) => {
                let (n, p) = face_outward_normal(f)?;
                let c = [n.x(), n.y(), n.z()];
                let coord = [p.x(), p.y(), p.z()];
                let mut matched = false;
                for axis in 0..3 {
                    if (c[axis].abs() - 1.0).abs() < 1e-6 {
                        let slot = axis * 2 + if c[axis] > 0.0 { 1 } else { 0 };
                        if seen_dir[slot] {
                            return None;
                        }
                        seen_dir[slot] = true;
                        if c[axis] > 0.0 {
                            max[axis] = coord[axis];
                        } else {
                            min[axis] = coord[axis];
                        }
                        matched = true;
                        break;
                    }
                }
                if !matched {
                    return None;
                }
            }
            Surface::Cylinder(_) | Surface::Cone(_) => {
                if f.orientation() != Orientation::Reversed {
                    return None;
                }
                hole_faces.push(f.clone());
            }
            _ => return None,
        }
    }

    if !seen_dir.iter().all(|&b| b) || hole_faces.len() < 2 {
        return None;
    }

    // Determine common revolution axis (must align with one coordinate axis).
    let (ax_loc, ax_dir_v) = {
        let surf = bt::surface_transformed(&hole_faces[0]).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Cylinder(c) => (*c.location(), Vec3::from_dir(c.position().direction())),
            Surface::Cone(c) => (*c.location(), Vec3::from_dir(c.position().direction())),
            _ => return None,
        }
    };
    let hole_axis = if ax_dir_v.x().abs() > 1.0 - 1e-6 {
        0
    } else if ax_dir_v.y().abs() > 1.0 - 1e-6 {
        1
    } else if ax_dir_v.z().abs() > 1.0 - 1e-6 {
        2
    } else {
        return None;
    };
    let mut axis_vec_arr = [0.0; 3];
    axis_vec_arr[hole_axis] = 1.0;
    let axis_vec = Vec3::new(axis_vec_arr[0], axis_vec_arr[1], axis_vec_arr[2]);

    let mut c_arr = [ax_loc.x(), ax_loc.y(), ax_loc.z()];
    c_arr[hole_axis] = min[hole_axis];
    let hole_center_base = Pnt::new(c_arr[0], c_arr[1], c_arr[2]);

    let pt_to_rz = |p: Pnt| -> (f64, f64) {
        let v = Vec3::from_points(&hole_center_base, &p);
        let z = v.dot(&axis_vec);
        let rad = v.subtracted(&axis_vec.multiplied(z)).magnitude();
        (rad, min[hole_axis] + z)
    };

    let mut segs: Vec<(f64, f64, f64, f64)> = Vec::new();
    for f in &hole_faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        let mut z0 = f64::INFINITY;
        let mut z1 = f64::NEG_INFINITY;
        let mut exp_v = Explorer::find(f.as_shape(), ShapeEnum::Vertex);
        while exp_v.more() {
            if let Ok(v) = Vertex::try_from(exp_v.current().clone()) {
                let (_, z) = pt_to_rz(bt::pnt(&v));
                z0 = z0.min(z);
                z1 = z1.max(z);
            }
            exp_v.next();
        }
        if !z0.is_finite() || z1 - z0 <= tol * 10.0 {
            return None;
        }
        match inner {
            Surface::Cylinder(cyl) => {
                let d = Vec3::from_dir(cyl.position().direction());
                if d.dot(&axis_vec).abs() < 1.0 - 1e-6 || pt_to_rz(*cyl.location()).0 > 1e-4 {
                    return None;
                }
                let r = cyl.radius();
                segs.push((r, z0, r, z1));
            }
            Surface::Cone(cone) => {
                let d = Vec3::from_dir(cone.position().direction());
                if d.dot(&axis_vec).abs() < 1.0 - 1e-6 || pt_to_rz(*cone.location()).0 > 1e-4 {
                    return None;
                }
                let sign = if d.dot(&axis_vec) >= 0.0 { 1.0 } else { -1.0 };
                let z_ref = pt_to_rz(*cone.location()).1;
                let r_at = |z: f64| -> f64 {
                    let (sin_a, cos_a) = occt_libm::sin_cos(cone.semi_angle());
                    let v = (z - z_ref) * sign / cos_a;
                    (cone.ref_radius() + v * sin_a).abs()
                };
                segs.push((r_at(z0), z0, r_at(z1), z1));
            }
            _ => return None,
        }
    }

    segs.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
    if (segs.first()?.1 - min[hole_axis]).abs() > 1e-3
        || (segs.last()?.3 - max[hole_axis]).abs() > 1e-3
    {
        return None;
    }
    for w in segs.windows(2) {
        if (w[0].3 - w[1].1).abs() > 1e-3 || (w[0].2 - w[1].0).abs() > 1e-3 {
            return None;
        }
    }

    // Verify entire hole fits strictly inside the flat plate footprint.
    let r_max = segs.iter().fold(0.0f64, |acc, s| acc.max(s.0).max(s.2));
    for axis in 0..3 {
        if axis == hole_axis {
            continue;
        }
        if c_arr[axis] - r_max <= min[axis] + tol * 10.0
            || c_arr[axis] + r_max >= max[axis] - tol * 10.0
        {
            return None;
        }
    }

    Some(CountersunkPlateInfo {
        min,
        max,
        hole_axis,
        hole_center_base,
        segs,
    })
}

fn offset_countersunk_plate(
    info: &CountersunkPlateInfo,
    offset: f64,
    join: JoinType,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    use crate::offset2d::{offset_ccw_loop, OffsetInput, PlaneFrame, Prim, Pt};

    let ha = info.hole_axis;
    let z_min = info.min[ha];
    let z_max = info.max[ha];
    let nx = Dir::DX.reversed();
    let ny = Dir::DY.reversed();
    let nz = Dir::DZ.reversed();
    let (n_pos, n_neg, x_hole) = match ha {
        0 => (Dir::DX, nx, Dir::DY),
        1 => (Dir::DY, ny, Dir::DZ),
        _ => (Dir::DZ, nz, Dir::DX),
    };
    let c_arr = [
        info.hole_center_base.x(),
        info.hole_center_base.y(),
        info.hole_center_base.z(),
    ];
    let r_max = info.segs.iter().fold(0.0f64, |acc, s| acc.max(s.0).max(s.2));
    let mut min_clearance = f64::INFINITY;
    for axis in 0..3 {
        if axis == ha {
            continue;
        }
        min_clearance = min_clearance
            .min(c_arr[axis] - info.min[axis])
            .min(info.max[axis] - c_arr[axis]);
    }
    let r_far = (min_clearance - offset.abs() * 0.5).max(r_max + offset.abs() * 3.0 + 5.0);

    // Build CCW 2D solid wall cross-section in (r, z):
    // Bottom (r_bot, z_min) -> (r_far, z_min), Right (r_far, z_min) -> (r_far, z_max),
    // Top (r_far, z_max) -> (r_top, z_max), Wall going DOWN (r_top, z_max) -> ... -> (r_bot, z_min).
    let r_bot = info.segs.first().ok_or(OffsetError::UnknownError)?.0;
    let r_top = info.segs.last().ok_or(OffsetError::UnknownError)?.2;
    let mk_seg = |a: Pt, b: Pt| -> Option<Prim> {
        let d = b.sub(a);
        if d.len() <= tol {
            None
        } else {
            Some(Prim::Seg {
                p0: a,
                p1: b,
                dir: d.norm(),
            })
        }
    };

    let mut inputs: Vec<OffsetInput> = Vec::new();
    inputs.push(OffsetInput {
        prim: mk_seg(Pt::new(r_bot, z_min), Pt::new(r_far, z_min))
            .ok_or(OffsetError::UnknownError)?,
        offset,
        is_closing: false,
    });
    inputs.push(OffsetInput {
        prim: mk_seg(Pt::new(r_far, z_min), Pt::new(r_far, z_max))
            .ok_or(OffsetError::UnknownError)?,
        offset: 0.0,
        is_closing: true,
    });
    inputs.push(OffsetInput {
        prim: mk_seg(Pt::new(r_far, z_max), Pt::new(r_top, z_max))
            .ok_or(OffsetError::UnknownError)?,
        offset,
        is_closing: false,
    });
    for &(r0, za, r1, zb) in info.segs.iter().rev() {
        inputs.push(OffsetInput {
            prim: mk_seg(Pt::new(r1, zb), Pt::new(r0, za)).ok_or(OffsetError::UnknownError)?,
            offset,
            is_closing: false,
        });
    }

    let loops = offset_ccw_loop(&inputs, join, tol);
    if loops.len() != 1 {
        return Err(OffsetError::UnknownError);
    }
    let off_loop = &loops[0];

    // Extract the wall sub-chain from top horizontal plane z = z_max + offset
    // down to bottom horizontal plane z = z_min - offset.
    let z_top_new = z_max + offset;
    let z_bot_new = z_min - offset;
    let mut wall_prims: Vec<Prim> = Vec::new();
    for &p in off_loop {
        let s = p.start();
        let e = p.end();
        // Skip the far-right closing line (x near r_far) and the top/bottom horizontal caps.
        if s.x > r_far - 1.0 && e.x > r_far - 1.0 {
            continue;
        }
        if (s.y - z_top_new).abs() <= 1e-4 && (e.y - z_top_new).abs() <= 1e-4 {
            continue;
        }
        if (s.y - z_bot_new).abs() <= 1e-4 && (e.y - z_bot_new).abs() <= 1e-4 {
            continue;
        }
        if s.x < tol || e.x < tol {
            // Hole pinched to axis; handle only open through-hole here.
            return Err(OffsetError::UnknownError);
        }
        wall_prims.push(p);
    }
    if wall_prims.is_empty() {
        return Err(OffsetError::UnknownError);
    }

    // Compute exact new top & bottom opening radii.
    let mut r_top_open = None;
    let mut r_bot_open = None;
    for &p in &wall_prims {
        for pt in [p.start(), p.end()] {
            if (pt.y - z_top_new).abs() <= 1e-4 {
                r_top_open = Some(pt.x);
            }
            if (pt.y - z_bot_new).abs() <= 1e-4 {
                r_bot_open = Some(pt.x);
            }
        }
    }
    let (r_top_new, r_bot_new) = (
        r_top_open.ok_or(OffsetError::UnknownError)?,
        r_bot_open.ok_or(OffsetError::UnknownError)?,
    );

    // Verify new openings still sit strictly inside the flat box face.
    let bmin = [
        info.min[0] - offset,
        info.min[1] - offset,
        info.min[2] - offset,
    ];
    let bmax = [
        info.max[0] + offset,
        info.max[1] + offset,
        info.max[2] + offset,
    ];
    let r_open_max = r_top_new.max(r_bot_new);
    let flat_min = if offset > 0.0 && matches!(join, JoinType::Arc) {
        info.min
    } else {
        bmin
    };
    let flat_max = if offset > 0.0 && matches!(join, JoinType::Arc) {
        info.max
    } else {
        bmax
    };
    for axis in 0..3 {
        if axis == ha {
            if bmax[axis] - bmin[axis] <= tol * 10.0 {
                return Err(OffsetError::UnknownError);
            }
            continue;
        }
        if c_arr[axis] - r_open_max <= flat_min[axis] + tol * 10.0
            || c_arr[axis] + r_open_max >= flat_max[axis] - tol * 10.0
        {
            return Err(OffsetError::UnknownError);
        }
    }

    let mut sewing = Sewing::new(tol.max(1e-6), true, true, false, false);
    let pt_on_axis = |z: f64| -> Pnt {
        let mut a = c_arr;
        a[ha] = z;
        Pnt::new(a[0], a[1], a[2])
    };
    let top_hole = [(pt_on_axis(z_top_new), r_top_new)];
    let bot_hole = [(pt_on_axis(z_bot_new), r_bot_new)];
    let neg_slot = ha * 2;
    let pos_slot = ha * 2 + 1;

    let (x0, y0, z0, x1, y1, z1, r_round) = if offset > 0.0 && matches!(join, JoinType::Arc) {
        (
            info.min[0],
            info.min[1],
            info.min[2],
            info.max[0],
            info.max[1],
            info.max[2],
            offset,
        )
    } else {
        (bmin[0], bmin[1], bmin[2], bmax[0], bmax[1], bmax[2], 0.0)
    };
    let dx = x1 - x0;
    let dy = y1 - y0;
    let dz = z1 - z0;

    let face_specs: [(usize, Pnt, Dir, Dir, f64, f64, f64, f64); 6] = [
        (0, Pnt::new(x0 - r_round, y0, z0), nx, Dir::DY, 0.0, dy, -dz, 0.0),
        (1, Pnt::new(x1 + r_round, y0, z0), Dir::DX, Dir::DY, 0.0, dy, 0.0, dz),
        (2, Pnt::new(x0, y0 - r_round, z0), ny, Dir::DZ, 0.0, dz, -dx, 0.0),
        (3, Pnt::new(x0, y1 + r_round, z0), Dir::DY, Dir::DZ, 0.0, dz, 0.0, dx),
        (4, Pnt::new(x0, y0, z0 - r_round), nz, Dir::DX, 0.0, dx, -dy, 0.0),
        (5, Pnt::new(x0, y0, z1 + r_round), Dir::DZ, Dir::DX, 0.0, dx, 0.0, dy),
    ];

    for (slot, origin, normal, xdir, u0, u1, v0, v1) in face_specs {
        if slot == pos_slot {
            let f = make_box_face_with_circular_holes(
                origin, normal, xdir, u0, u1, v0, v1, &top_hole,
            )?;
            let _ = sewing.add(f.as_shape());
        } else if slot == neg_slot {
            let f = make_box_face_with_circular_holes(
                origin, normal, xdir, u0, u1, v0, v1, &bot_hole,
            )?;
            let _ = sewing.add(f.as_shape());
        } else {
            let ax3 = Ax3::new(origin, normal, xdir).map_err(|_| OffsetError::UnknownError)?;
            let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
            let mf = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol)
                .map_err(|_| OffsetError::UnknownError)?;
            let f = mf.face_result().map_err(|_| OffsetError::UnknownError)?;
            let _ = sewing.add(f.as_shape());
        }
    }

    if r_round > tol {
        let add_edge_cyl = |sw: &mut Sewing, origin: Pnt, axis_z: Dir, x_start: Dir, len: f64| {
            if let Ok(ax3) = Ax3::new(origin, axis_z, x_start) {
                if let Ok(cyl) = CylindricalSurface::new(ax3, r_round) {
                    let surf = Arc::new(Surface::Cylinder(cyl));
                    if let Ok(mf) = MakeFace::surface_bounds(&surf, 0.0, FRAC_PI_2, 0.0, len, tol) {
                        if let Ok(f) = mf.face_result() {
                            let _ = sw.add(f.as_shape());
                        }
                    }
                }
            }
        };
        add_edge_cyl(&mut sewing, Pnt::new(x1, y1, z0), Dir::DZ, Dir::DX, dz);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y1, z0), Dir::DZ, Dir::DY, dz);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DZ, nx, dz);
        add_edge_cyl(&mut sewing, Pnt::new(x1, y0, z0), Dir::DZ, ny, dz);

        add_edge_cyl(&mut sewing, Pnt::new(x0, y1, z1), Dir::DX, Dir::DY, dx);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z1), Dir::DX, Dir::DZ, dx);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DX, ny, dx);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y1, z0), Dir::DX, nz, dx);

        add_edge_cyl(&mut sewing, Pnt::new(x1, y0, z1), Dir::DY, Dir::DZ, dy);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z1), Dir::DY, nx, dy);
        add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DY, nz, dy);
        add_edge_cyl(&mut sewing, Pnt::new(x1, y0, z0), Dir::DY, Dir::DX, dy);

        let corners = [
            (Pnt::new(x1, y1, z1), 0.0, FRAC_PI_2, 0.0, FRAC_PI_2),
            (Pnt::new(x0, y1, z1), FRAC_PI_2, PI, 0.0, FRAC_PI_2),
            (Pnt::new(x0, y0, z1), PI, 3.0 * FRAC_PI_2, 0.0, FRAC_PI_2),
            (Pnt::new(x1, y0, z1), 3.0 * FRAC_PI_2, TAU, 0.0, FRAC_PI_2),
            (Pnt::new(x1, y1, z0), 0.0, FRAC_PI_2, -FRAC_PI_2, 0.0),
            (Pnt::new(x0, y1, z0), FRAC_PI_2, PI, -FRAC_PI_2, 0.0),
            (Pnt::new(x0, y0, z0), PI, 3.0 * FRAC_PI_2, -FRAC_PI_2, 0.0),
            (Pnt::new(x1, y0, z0), 3.0 * FRAC_PI_2, TAU, -FRAC_PI_2, 0.0),
        ];
        for (cp, u0, u1, v0, v1) in corners {
            if let Ok(ax3) = Ax3::new(cp, Dir::DZ, Dir::DX) {
                if let Ok(sph) = SphericalSurface::new(ax3, r_round) {
                    let surf = Arc::new(Surface::Sphere(sph));
                    if let Ok(mf) = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol) {
                        if let Ok(f) = mf.face_result() {
                            // the eighth of a ball whole, its degenerated pole edge kept (as at the plate's)
                            let _ = sewing.add(f.as_shape());
                        }
                    }
                }
            }
        }
    }

    // Revolve every wall primitive (Cylinder / Cone / Torus) with outward normal pointing INTO hole.
    let _ = PlaneFrame::from_origin_dir(pt_on_axis(0.0), n_pos);
    for &wp in &wall_prims {
        match wp {
            Prim::Seg { p0, p1, .. } => {
                // `wall_prims` goes from top to bottom (decreasing z); orient ascending z for surface construction.
                let (lo, hi) = if p0.y <= p1.y { (p0, p1) } else { (p1, p0) };
                let dz_s = hi.y - lo.y;
                let dr_s = hi.x - lo.x;
                if dz_s <= tol {
                    // Horizontal annular step inside hole.
                    let (r_in, r_out, norm) = if p0.x < p1.x {
                        (p0.x, p1.x, n_neg)
                    } else {
                        (p1.x, p0.x, n_pos)
                    };
                    let f = make_annular_disk_face(pt_on_axis(lo.y), norm, x_hole, r_out, r_in)?;
                    let _ = sewing.add(f.as_shape());
                } else if dr_s.abs() <= tol * 10.0 {
                    let ax3 = Ax3::new(pt_on_axis(lo.y), n_pos, x_hole)
                        .map_err(|_| OffsetError::UnknownError)?;
                    let cyl = CylindricalSurface::new(ax3, 0.5 * (lo.x + hi.x))
                        .map_err(|_| OffsetError::UnknownError)?;
                    let surf = Arc::new(Surface::Cylinder(cyl));
                    let mf = MakeFace::surface_bounds(&surf, 0.0, TAU, 0.0, dz_s, tol)
                        .map_err(|_| OffsetError::UnknownError)?;
                    let f = mf.face_result().map_err(|_| OffsetError::UnknownError)?;
                    let f_rev = crate::shape_maps::reversed_clone(f.as_shape());
                    let _ = sewing.add(&f_rev);
                } else {
                    let semi = dr_s.atan2(dz_s);
                    let len = dr_s.hypot(dz_s);
                    let ax3 = Ax3::new(pt_on_axis(lo.y), n_pos, x_hole)
                        .map_err(|_| OffsetError::UnknownError)?;
                    let cone = ConicalSurface::new(ax3, semi, lo.x)
                        .map_err(|_| OffsetError::UnknownError)?;
                    let surf = Arc::new(Surface::Cone(cone));
                    let mf = MakeFace::surface_bounds(&surf, 0.0, TAU, 0.0, len, tol)
                        .map_err(|_| OffsetError::UnknownError)?;
                    let f = mf.face_result().map_err(|_| OffsetError::UnknownError)?;
                    let f_rev = crate::shape_maps::reversed_clone(f.as_shape());
                    let _ = sewing.add(&f_rev);
                }
            }
            Prim::Arc {
                center,
                radius,
                a0,
                sweep,
            } => {
                // `wall_prims` is part of the CCW solid boundary:
                // - sweep > 0 (convex rim arc): outward normal points AWAY from `center` (reverse = false).
                // - sweep < 0 (concave fillet arc): outward normal points TOWARD `center` (reverse = true).
                let (v0, v1, reverse) = if sweep >= 0.0 {
                    (a0, a0 + sweep, false)
                } else {
                    (a0 + sweep, a0, true)
                };
                let tor_f = make_torus_or_revol_band(
                    pt_on_axis(center.y),
                    n_pos,
                    x_hole,
                    center.x,
                    radius,
                    v0,
                    v1,
                    reverse,
                    tol,
                )?;
                let _ = sewing.add(tor_f.as_shape());
            }
        }
    }

    sewing.perform().map_err(|_| OffsetError::UnknownError)?;
    let solid = wrap_shell_as_solid(sewing.sewed_shape())?;
    let pos_vol = occt_gprop::brep_gprop::volume_properties(&solid, false, false)
        .map(|gp| gp.mass() > tol * tol * tol)
        .unwrap_or(false);
    if pos_vol && shell_builders::is_shell_closed_manifold(&solid) {
        Ok(solid)
    } else {
        Err(OffsetError::UnknownError)
    }
}

// ===========================================================================
// Analytic Box with Slanted Cylindrical Through-Hole (shrink offset)
// ===========================================================================

struct SlantedDrilledBoxInfo {
    min: [f64; 3],
    max: [f64; 3],
    cyl_axis: Ax3,
    cyl_radius: f64,
}

fn detect_slanted_drilled_box(shape: &Shape, tol: f64) -> Option<SlantedDrilledBoxInfo> {
    let mut faces = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        faces.push(Face::try_from(exp.current().clone()).ok()?);
        exp.next();
    }
    if faces.len() != 7 {
        return None;
    }

    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut seen_dir = [false; 6];
    let mut cyl_opt: Option<CylindricalSurface> = None;

    for f in &faces {
        let surf = bt::surface_transformed(f).ok().flatten()?;
        let inner = match surf.as_ref() {
            Surface::RectangularTrimmed(rt) => rt.basis_surface().as_ref(),
            other => other,
        };
        match inner {
            Surface::Plane(_) => {
                let (n, p) = face_outward_normal(f)?;
                let c = [n.x(), n.y(), n.z()];
                let coord = [p.x(), p.y(), p.z()];
                let mut matched = false;
                for axis in 0..3 {
                    if (c[axis].abs() - 1.0).abs() < 1e-6 {
                        let slot = axis * 2 + if c[axis] > 0.0 { 1 } else { 0 };
                        if seen_dir[slot] {
                            return None;
                        }
                        seen_dir[slot] = true;
                        if c[axis] > 0.0 {
                            max[axis] = coord[axis];
                        } else {
                            min[axis] = coord[axis];
                        }
                        matched = true;
                        break;
                    }
                }
                if !matched {
                    return None;
                }
            }
            Surface::Cylinder(cyl) => {
                if f.orientation() != Orientation::Reversed || cyl_opt.is_some() {
                    return None;
                }
                cyl_opt = Some(*cyl);
            }
            _ => return None,
        }
    }

    let cyl = cyl_opt?;
    if !seen_dir.iter().all(|&b| b) {
        return None;
    }
    for axis in 0..3 {
        if max[axis] - min[axis] <= tol * 10.0 {
            return None;
        }
    }
    Some(SlantedDrilledBoxInfo {
        min,
        max,
        cyl_axis: *cyl.position(),
        cyl_radius: cyl.radius(),
    })
}

fn offset_slanted_drilled_box(
    info: &SlantedDrilledBoxInfo,
    offset: f64,
    tol: f64,
) -> std::result::Result<Shape, OffsetError> {
    if offset >= 0.0 {
        return Err(OffsetError::UnknownError);
    }
    let t = -offset;
    let bmin = [info.min[0] + t, info.min[1] + t, info.min[2] + t];
    let bmax = [info.max[0] - t, info.max[1] - t, info.max[2] - t];
    for axis in 0..3 {
        if bmax[axis] - bmin[axis] <= tol * 10.0 {
            return Err(OffsetError::UnknownError);
        }
    }

    let shrunk_box = MakeBox::from_corners(
        &Pnt::new(bmin[0], bmin[1], bmin[2]),
        &Pnt::new(bmax[0], bmax[1], bmax[2]),
    )
    .solid()
    .map_err(|_| OffsetError::UnknownError)?;

    // Project all 8 box corners onto the cylinder axis to choose a generous cylinder span.
    let loc = *info.cyl_axis.location();
    let ax_v = Vec3::from_dir(info.cyl_axis.direction());
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    for &x in &[info.min[0], info.max[0]] {
        for &y in &[info.min[1], info.max[1]] {
            for &z in &[info.min[2], info.max[2]] {
                let v = Vec3::from_points(&loc, &Pnt::new(x, y, z)).dot(&ax_v);
                v_min = v_min.min(v);
                v_max = v_max.max(v);
            }
        }
    }
    let pad = (info.cyl_radius + t) * 2.0 + 5.0;
    let start = loc.translated(&ax_v.multiplied(v_min - pad));
    let len = (v_max - v_min) + 2.0 * pad;
    let ax2 = Ax2::new(
        start,
        *info.cyl_axis.direction(),
        *info.cyl_axis.x_direction(),
    )
    .map_err(|_| OffsetError::UnknownError)?;
    let widened_cyl = MakeOneAxis::cylinder_axes(ax2, info.cyl_radius + t, len)
        .solid()
        .map_err(|_| OffsetError::UnknownError)?;

    let mut cut = Cut::new(shrunk_box.as_shape().clone(), widened_cyl.as_shape().clone());
    cut.build();
    if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
        let res = cut.shape().clone();
        if shell_builders::is_shell_closed_manifold(&res)
            && shell_builders::is_valid_positive_solid(&res, tol)
        {
            return Ok(res);
        }
    }
    Err(OffsetError::UnknownError)
}
