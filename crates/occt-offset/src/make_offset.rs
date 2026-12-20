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

use occt_bop::{Cut, ShapeKey};
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_geom::{
    Circle, ConicalSurface, Curve, CylindricalSurface, Line, Plane, SphericalSurface, Surface,
    ToroidalSurface,
};
use occt_gp::{precision, Ax2, Ax3, Dir, Pnt, Vec3};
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
        self.done = false;
        self.error = OffsetError::NoError;
        self.offset_shape = Shape::default();

        if self.shape_in.is_null() {
            self.error = OffsetError::UnknownError;
            return;
        }
        if self.offset.abs() <= precision::confusion() {
            self.error = OffsetError::NullOffset;
            return;
        }
        if self.mode != OffsetMode::Skin {
            self.error = OffsetError::UnknownError;
            return;
        }

        // Fast path: single face offset.
        if self.shape_in.shape_type() == ShapeEnum::Face {
            if let Ok(face) = Face::try_from(self.shape_in.clone()) {
                if let Ok(off) = Offset::from_face(&face, self.offset, true, self.join) {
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

        // Try exact analytic cylinder offset (handles both Intersection and Arc joins).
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

        // Try exact analytic sphere offset.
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

        // Try convex planar polyhedron offset (exact 3D half-space clipping, handles degree > 3 & collapsed chamfers).
        if shell_builders::is_convex_polyhedron(&self.shape_in, self.tol) {
            if let Ok(res) = shell_builders::offset_convex_polyhedron(
                &self.shape_in,
                self.offset,
                &HashSet::new(),
                &self.face_offset,
                0.0,
                self.tol,
            ) {
                self.offset_shape = res;
                self.done = true;
                return;
            }
        }

        // Try general planar polyhedron offset (degree-3 vertices, exact 3-plane intersections).
        if is_all_planar(&self.shape_in) {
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
            self.error = OffsetError::UnknownError;
            return;
        }

        // Try general mixed analytic solid offset via BOP General Fuse + BuilderSolid.
        if let Ok(res) = shell_builders::offset_general_bop(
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

        // General fallback: offset each face + Inter3d + Sew.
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
            self.offset_shape = sewing.sewed_shape().clone();
            self.done = true;
        } else {
            self.error = OffsetError::UnknownError;
        }
    }

    pub fn make_thick_solid(&mut self) {
        self.done = false;
        self.error = OffsetError::NoError;
        self.offset_shape = Shape::default();

        if self.shape_in.is_null() {
            self.error = OffsetError::UnknownError;
            return;
        }
        if self.offset.abs() <= precision::confusion() {
            self.error = OffsetError::NullOffset;
            return;
        }
        if self.faces.is_empty() {
            // No closing faces: behaves identically to MakeOffsetShape.
            self.make_offset_shape();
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
            match thick_solid_box(&self.shape_in, &info, &closing_set, self.offset, self.join, self.tol) {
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
                let mut cut = Cut::new(tool_a, tool_b);
                cut.build();
                if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                    let res = cut.shape().clone();
                    if shell_builders::is_valid_positive_solid(&res, self.tol)
                        && (self.offset >= 0.0
                            || inward_thick_solid_removed_material(&self.shape_in, &res, self.tol))
                    {
                        self.offset_shape = res;
                        self.done = true;
                        return;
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
                let mut cut = Cut::new(tool_a, tool_b);
                cut.build();
                if cut.is_done() && !cut.has_errors() && !cut.shape().is_null() {
                    let res = cut.shape().clone();
                    if shell_builders::is_valid_positive_solid(&res, self.tol)
                        && (self.offset >= 0.0
                            || inward_thick_solid_removed_material(&self.shape_in, &res, self.tol))
                    {
                        self.offset_shape = res;
                        self.done = true;
                        return;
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

        self.error = OffsetError::UnknownError;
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
                    // Outward offset completely filled this internal void.
                    continue;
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
        let (Some(surf), _) = bt::surface(&f) else {
            return false;
        };
        if !matches!(surf.as_ref(), Surface::Plane(_)) {
            return false;
        }
        exp.next();
    }
    count > 0
}

fn face_outward_normal(f: &Face) -> Option<(Vec3, Pnt)> {
    let surf = bt::surface_transformed(f).ok().flatten()?;
    let Surface::Plane(pl) = surf.as_ref() else {
        return None;
    };
    let mut n = Vec3::from_dir(pl.position().direction());
    if f.orientation() == Orientation::Reversed {
        n.reverse();
    }
    let _ = n.normalize();
    Some((n, *pl.position().location()))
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
    let dx = x1 - x0;
    let dy = y1 - y0;
    let dz = z1 - z0;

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

    // Arc join with positive offset: exact 26-face Minkowski sum of box + sphere(r).
    let r = offset;
    let mut sewing = Sewing::new(tol.max(1e-6), true, true, false, false);

    let add_plane_rect = |sw: &mut Sewing,
                          origin: Pnt,
                          normal: Dir,
                          xdir: Dir,
                          u0: f64,
                          u1: f64,
                          v0: f64,
                          v1: f64| {
        if let Ok(ax3) = Ax3::new(origin, normal, xdir) {
            let surf = Arc::new(Surface::Plane(Plane::new(ax3)));
            if let Ok(mf) = MakeFace::surface_bounds(&surf, u0, u1, v0, v1, tol) {
                if let Ok(f) = mf.face_result() {
                    let _ = sw.add(f.as_shape());
                }
            }
        }
    };

    // 6 offset planar faces.
    add_plane_rect(&mut sewing, Pnt::new(x0, y0, z1 + r), Dir::DZ, Dir::DX, 0.0, dx, 0.0, dy);
    add_plane_rect(&mut sewing, Pnt::new(x0, y0, z0 - r), Dir::DZ.reversed(), Dir::DX, 0.0, dx, -dy, 0.0);
    add_plane_rect(&mut sewing, Pnt::new(x1 + r, y0, z0), Dir::DX, Dir::DY, 0.0, dy, 0.0, dz);
    add_plane_rect(&mut sewing, Pnt::new(x0 - r, y0, z0), Dir::DX.reversed(), Dir::DY, 0.0, dy, -dz, 0.0);
    add_plane_rect(&mut sewing, Pnt::new(x0, y1 + r, z0), Dir::DY, Dir::DZ, 0.0, dz, 0.0, dx);
    add_plane_rect(&mut sewing, Pnt::new(x0, y0 - r, z0), Dir::DY.reversed(), Dir::DZ, 0.0, dz, -dx, 0.0);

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

    let nx = Dir::DX.reversed();
    let ny = Dir::DY.reversed();
    let nz = Dir::DZ.reversed();

    // 4 edges parallel to Z
    add_edge_cyl(&mut sewing, Pnt::new(x1, y1, z0), Dir::DZ, Dir::DX, dz);
    add_edge_cyl(&mut sewing, Pnt::new(x0, y1, z0), Dir::DZ, Dir::DY, dz);
    add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DZ, nx, dz);
    add_edge_cyl(&mut sewing, Pnt::new(x1, y0, z0), Dir::DZ, ny, dz);

    // 4 edges parallel to X
    add_edge_cyl(&mut sewing, Pnt::new(x0, y1, z1), Dir::DX, Dir::DY, dx);
    add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z1), Dir::DX, Dir::DZ, dx);
    add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DX, ny, dx);
    add_edge_cyl(&mut sewing, Pnt::new(x0, y1, z0), Dir::DX, nz, dx);

    // 4 edges parallel to Y
    add_edge_cyl(&mut sewing, Pnt::new(x1, y0, z1), Dir::DY, Dir::DZ, dy);
    add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z1), Dir::DY, nx, dy);
    add_edge_cyl(&mut sewing, Pnt::new(x0, y0, z0), Dir::DY, nz, dy);
    add_edge_cyl(&mut sewing, Pnt::new(x1, y0, z0), Dir::DY, Dir::DX, dy);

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
                        // Drop the zero-length degenerated pole edge from each spherical triangle wire
                        // so sewing matches OCCT's exact 48-edge (3-sided octant) topology.
                        let bb = Builder;
                        let clean_f = bb.make_face(Some(Arc::clone(&surf)), tol);
                        let mut exp_w = Explorer::find(f.as_shape(), ShapeEnum::Wire);
                        while exp_w.more() {
                            let new_w = bb.make_wire();
                            let mut exp_e = Explorer::find(exp_w.current(), ShapeEnum::Edge);
                            while exp_e.more() {
                                if let Ok(e) = Edge::try_from(exp_e.current().clone()) {
                                    if !bt::degenerated(&e) {
                                        let _ = bb.add(new_w.as_shape(), e.as_shape());
                                    }
                                }
                                exp_e.next();
                            }
                            let ws = new_w.as_shape().clone();
                            ws.set_closed(true);
                            let _ = bb.add(clean_f.as_shape(), new_w.as_shape());
                            exp_w.next();
                        }
                        let _ = sewing.add(clean_f.as_shape());
                    }
                }
            }
        }
    }

    sewing.perform().map_err(|_| OffsetError::UnknownError)?;
    let sewed = sewing.sewed_shape();
    wrap_shell_as_solid(sewed)
}

fn thick_solid_box(
    input: &Shape,
    info: &BoxInfo,
    closing: &HashSet<ShapeKey>,
    offset: f64,
    _join: JoinType,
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
        // Positive offset thick solid: outer box expanded on kept faces, flush on closing faces,
        // cut by original solid extended on closing faces so closing openings remain open.
        let mut omin = info.min;
        let mut omax = info.max;
        let mut imin = info.min;
        let mut imax = info.max;
        for axis in 0..3 {
            if is_closing[axis * 2] {
                imin[axis] -= ext;
            } else {
                omin[axis] -= offset;
            }
            if is_closing[axis * 2 + 1] {
                imax[axis] += ext;
            } else {
                omax[axis] += offset;
            }
        }
        let outer = MakeBox::from_corners(
            &Pnt::new(omin[0], omin[1], omin[2]),
            &Pnt::new(omax[0], omax[1], omax[2]),
        )
        .solid()
        .map_err(|_| OffsetError::UnknownError)?;
        let inner = MakeBox::from_corners(
            &Pnt::new(imin[0], imin[1], imin[2]),
            &Pnt::new(imax[0], imax[1], imax[2]),
        )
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
        return Err(OffsetError::UnknownError);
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
            Surface::Sphere(s) => sph = Some(SphereInfo {
                center: *s.position().location(),
                radius: s.radius(),
            }),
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
    let min_vol = (tol * tol * tol).max(1e-9);
    gp_res.mass() > min_vol && gp_res.mass() < gp_in.mass() - min_vol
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
