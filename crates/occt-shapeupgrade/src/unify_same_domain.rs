//! Port of `ShapeUpgrade_UnifySameDomain.{hxx,cxx}`.
//!
//! Unifies faces and edges of a shape that lie on the same geometry (coplanar
//! planes, coaxial cylinders/cones, concentric spheres, coplanar/coaxial tori,
//! planar B-spline/Bezier surfaces, swept cylinders, collinear lines, coaxial
//! circles/ellipses, and optionally C1-continuous B-spline/Bezier chains when
//! `concat_bsplines` is enabled). Preserves shell/solid/compsolid boundaries,
//! supports `allow_internal_edges`, `keep_shape`/`keep_shapes`, `safe_input_mode`,
//! linear/angular tolerances, and collects `BRepTools_History` (`occt_bop::History`).

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_bop::history::History;
use occt_bop::shape_ext::ShapeKey;
use occt_brepadaptor::BRepAdaptorCurve;
use occt_convert::geom2d_convert::CompCurveToBSplineCurve2d;
use occt_convert::geom_convert::CompCurveToBSplineCurve;
use occt_convert::ParameterisationType;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d, TrimmedCurve2d};
use occt_geom::{
    Circle, Curve, CurveType, Ellipse, GeomCurve, GeomSurface, HCurve, HSurface, Line, Plane,
    Surface, TrimmedCurve,
};
use occt_gp::{precision, Cylinder, Dir, Pln, Pnt, Pnt2d, Vec3, XYZ};
use occt_shapeanalysis::shape_analysis::{self, ShapeAnalysisCurve, ShapeAnalysisEdge, ShapeAnalysisSurface};
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapefix::{ShapeFixFace, ShapeFixShell};
use occt_topo::brep::tool;
use occt_topo::top_tools::{IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, MapOfShape};
use occt_topo::{top_exp, Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum, Vertex, Wire};

/// Context wrapper pairing `ShapeBuildReShape` with explicit `BRepTools_History`
/// recording (since `occt-brepbuilder2::ReShape` does not expose `History()` directly).
#[derive(Clone, Default)]
struct TrackedContext {
    reshape: ShapeBuildReShape,
    /// Maps each replaced/merged shape key to its direct replacement images.
    modifications: HashMap<ShapeKey, Vec<Shape>>,
    /// Shapes explicitly removed.
    removed: HashSet<ShapeKey>,
}

impl TrackedContext {
    fn new() -> Self {
        Self::default()
    }

    fn clear(&mut self) {
        self.reshape.clear();
        self.modifications.clear();
        self.removed.clear();
    }

    fn replace(&mut self, s: &Shape, new_s: &Shape) {
        self.reshape.replace(s, new_s);
        let k = ShapeKey(s.clone());
        self.removed.remove(&k);
        self.modifications.insert(k, vec![new_s.clone()]);
    }

    fn merge(&mut self, parts: &[Shape], product: &Shape) {
        self.reshape.merge(parts, product);
        for p in parts {
            let k = ShapeKey(p.clone());
            self.removed.remove(&k);
            self.modifications.insert(k, vec![product.clone()]);
        }
    }

    fn remove(&mut self, s: &Shape) {
        self.reshape.remove(s);
        let k = ShapeKey(s.clone());
        self.modifications.remove(&k);
        self.removed.insert(k);
    }

    fn is_recorded(&self, s: &Shape) -> bool {
        self.reshape.is_recorded(s)
    }

    fn apply(&mut self, s: &Shape) -> Shape {
        self.reshape.apply(s, ShapeEnum::Shape)
    }

    /// Resolves the transitive history of `s` (matching `BRepTools_ReShape::History()`).
    fn history(&self) -> History {
        let mut h = History::new();
        for (k, imgs) in &self.modifications {
            if !History::is_supported_type(&k.0) {
                continue;
            }
            let mut visited = HashSet::new();
            let mut stack: Vec<Shape> = imgs.clone();
            while let Some(cur) = stack.pop() {
                let ck = ShapeKey(cur.clone());
                if !visited.insert(ck.clone()) {
                    continue;
                }
                if let Some(next_imgs) = self.modifications.get(&ck) {
                    stack.extend(next_imgs.iter().cloned());
                } else if !self.removed.contains(&ck) {
                    h.add_modified(&k.0, &cur);
                }
            }
        }
        for k in &self.removed {
            if History::is_supported_type(&k.0) {
                h.remove(&k.0);
            }
        }
        h
    }
}

/// Port of `ShapeUpgrade_UnifySameDomain`.
#[derive(Clone)]
pub struct UnifySameDomain {
    init_shape: Shape,
    lin_tol: f64,
    ang_tol: f64,
    unify_faces: bool,
    unify_edges: bool,
    concat_bsplines: bool,
    allow_internal: bool,
    safe_input_mode: bool,
    shape: Shape,
    context: TrackedContext,
    keep_shapes: MapOfShape,
    face_plane_map: HashMap<ShapeKey, Arc<Plane>>,
    ef_map: IndexedDataMapOfShapeListOfShape,
    face_new_face: HashMap<ShapeKey, Shape>,
    copy_map: HashMap<ShapeKey, Shape>,
    history: Option<History>,
}

impl Default for UnifySameDomain {
    fn default() -> Self {
        Self::new()
    }
}

impl UnifySameDomain {
    /// Empty constructor.
    pub fn new() -> Self {
        Self {
            init_shape: Shape::default(),
            lin_tol: precision::confusion(),
            ang_tol: precision::angular(),
            unify_faces: true,
            unify_edges: true,
            concat_bsplines: false,
            allow_internal: false,
            safe_input_mode: true,
            shape: Shape::default(),
            context: TrackedContext::new(),
            keep_shapes: MapOfShape::new(),
            face_plane_map: HashMap::new(),
            ef_map: IndexedDataMapOfShapeListOfShape::new(),
            face_new_face: HashMap::new(),
            copy_map: HashMap::new(),
            history: Some(History::new()),
        }
    }

    /// Constructor defining input shape and flags. Does not run `build()`.
    pub fn from_shape(
        a_shape: Shape,
        unify_edges: bool,
        unify_faces: bool,
        concat_bsplines: bool,
    ) -> Self {
        let mut s = Self::new();
        s.initialize(a_shape, unify_edges, unify_faces, concat_bsplines);
        s
    }

    /// Initializes with a shape and flags, resetting all internal state and history.
    pub fn initialize(
        &mut self,
        a_shape: Shape,
        unify_edges: bool,
        unify_faces: bool,
        concat_bsplines: bool,
    ) {
        self.init_shape = a_shape.clone();
        self.shape = a_shape;
        self.unify_edges = unify_edges;
        self.unify_faces = unify_faces;
        self.concat_bsplines = concat_bsplines;
        self.context.clear();
        self.keep_shapes.clear();
        self.face_plane_map.clear();
        self.ef_map.clear();
        self.face_new_face.clear();
        self.copy_map.clear();
        if let Some(ref mut h) = self.history {
            h.clear();
        }
    }

    /// Allows creating internal edges inside merged faces for non-manifold topology.
    pub fn allow_internal_edges(&mut self, value: bool) {
        self.allow_internal = value;
    }

    /// Marks a vertex or edge to avoid merging across it.
    pub fn keep_shape(&mut self, shape: &Shape) {
        if matches!(shape.shape_type(), ShapeEnum::Edge | ShapeEnum::Vertex) {
            self.keep_shapes.add(shape);
        }
    }

    /// Marks multiple vertices or edges to avoid merging across them.
    pub fn keep_shapes(&mut self, shapes: &[Shape]) {
        for s in shapes {
            self.keep_shape(s);
        }
    }

    /// Sets safe input mode (default `true`).
    pub fn set_safe_input_mode(&mut self, value: bool) {
        self.safe_input_mode = value;
    }

    /// Returns whether safe input mode is enabled.
    pub fn is_safe_input_mode(&self) -> bool {
        self.safe_input_mode
    }

    /// Sets the linear tolerance (default `Precision::Confusion()`).
    pub fn set_linear_tolerance(&mut self, value: f64) {
        self.lin_tol = value;
    }

    /// Sets the angular tolerance (clamped below to `Precision::Angular()`).
    pub fn set_angular_tolerance(&mut self, value: f64) {
        self.ang_tol = if value < precision::angular() {
            precision::angular()
        } else {
            value
        };
    }

    pub fn linear_tolerance(&self) -> f64 {
        self.lin_tol
    }

    pub fn angular_tolerance(&self) -> f64 {
        self.ang_tol
    }

    /// Disables or enables history collection.
    pub fn set_history(&mut self, history: Option<History>) {
        self.history = history;
    }

    /// Returns the collected history, if enabled.
    pub fn history(&self) -> Option<&History> {
        self.history.as_ref()
    }

    /// Returns the unified shape.
    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    /// Performs unification and fills history.
    pub fn build(&mut self) {
        if self.init_shape.is_null() {
            return;
        }
        self.context.clear();
        self.face_plane_map.clear();
        self.ef_map.clear();
        self.face_new_face.clear();
        self.copy_map.clear();
        if let Some(ref mut h) = self.history {
            h.clear();
        }

        let mut orig_keep_shapes = None;
        if self.safe_input_mode {
            if let Ok(copier) = occt_brepbuilder2::modifier::Copy::new(&self.init_shape, true) {
                if copier.is_done() {
                    if let Ok(copied_root) = copier.shape() {
                        self.shape = copied_root.clone();
                        let mut all_orig = IndexedMapOfShape::new();
                        for t in [
                            ShapeEnum::Vertex,
                            ShapeEnum::Edge,
                            ShapeEnum::Wire,
                            ShapeEnum::Face,
                            ShapeEnum::Shell,
                            ShapeEnum::Solid,
                        ] {
                            top_exp::map_shapes(&self.init_shape, t, &mut all_orig);
                        }
                        for i in 1..=all_orig.extent() {
                            let orig_s = all_orig.find_key(i);
                            if let Ok(copy_s) = copier.modified_shape(orig_s) {
                                self.copy_map.insert(ShapeKey(orig_s.clone()), copy_s);
                            }
                        }
                        let mut mapped_keep = MapOfShape::new();
                        let mut all_ev = IndexedMapOfShape::new();
                        top_exp::map_shapes(&self.init_shape, ShapeEnum::Edge, &mut all_ev);
                        top_exp::map_shapes(&self.init_shape, ShapeEnum::Vertex, &mut all_ev);
                        for i in 1..=all_ev.extent() {
                            let orig_s = all_ev.find_key(i);
                            if self.keep_shapes.contains(orig_s) {
                                if let Some(copy_s) = self.copy_map.get(&ShapeKey(orig_s.clone())) {
                                    mapped_keep.add(copy_s);
                                }
                            }
                        }
                        orig_keep_shapes =
                            Some(std::mem::replace(&mut self.keep_shapes, mapped_keep));
                    }
                }
            }
        } else {
            self.shape = self.init_shape.clone();
        }

        top_exp::map_shapes_and_ancestors(
            &self.shape,
            ShapeEnum::Edge,
            ShapeEnum::Face,
            &mut self.ef_map,
        );

        if self.unify_faces {
            self.unify_faces_impl();
        }
        if self.unify_edges {
            self.unify_edges_impl();
        }
        if let Some(orig_keep) = orig_keep_shapes {
            self.keep_shapes = orig_keep;
        }
        self.fill_history();
    }

    fn unify_faces_impl(&mut self) {
        let mut g_map_edge_faces = IndexedDataMapOfShapeListOfShape::new();
        let mut face_map = IndexedMapOfShape::new();
        top_exp::map_shapes(&self.shape, ShapeEnum::Face, &mut face_map);
        for i in 1..=face_map.extent() {
            top_exp::map_shapes_and_ancestors(
                face_map.find_key(i),
                ShapeEnum::Edge,
                ShapeEnum::Face,
                &mut g_map_edge_faces,
            );
        }

        // Map face -> set of shells containing it (preserve shell/solid boundaries).
        let mut g_map_face_shells: HashMap<ShapeKey, HashSet<ShapeKey>> = HashMap::new();
        let mut exp_sh = top_exp::Explorer::new(&self.shape, ShapeEnum::Shell, ShapeEnum::Shape);
        while exp_sh.more() {
            let shell = exp_sh.current().clone();
            exp_sh.next();
            let shell_k = ShapeKey(shell.clone());
            for f in crate::children(&shell) {
                g_map_face_shells
                    .entry(ShapeKey(f))
                    .or_default()
                    .insert(shell_k.clone());
            }
        }

        // Free boundaries of shells not inside solids.
        let mut free_bound_map = MapOfShape::new();
        let mut exp_free = top_exp::Explorer::new(&self.shape, ShapeEnum::Shell, ShapeEnum::Solid);
        while exp_free.more() {
            let shell = exp_free.current().clone();
            exp_free.next();
            let mut ef = IndexedDataMapOfShapeListOfShape::new();
            top_exp::map_shapes_and_ancestors(&shell, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
            for ii in 1..=ef.extent() {
                if let Some(edge) = crate::as_edge(ef.find_key(ii)) {
                    if !tool::degenerated(&edge) && ef.find_from_index(ii).len() == 1 {
                        free_bound_map.add(ef.find_key(ii));
                    }
                }
            }
        }

        // Unify each shell separately.
        let mut shells = Vec::new();
        let mut exps = top_exp::Explorer::new(&self.shape, ShapeEnum::Shell, ShapeEnum::Shape);
        while exps.more() {
            shells.push(exps.current().clone());
            exps.next();
        }
        for sh in shells {
            self.int_unify_faces(&sh, &g_map_edge_faces, &g_map_face_shells, &free_bound_map);
        }

        // Gather all faces outside shells into a compound and unify them together.
        let b = Builder;
        let cmp = b.make_compound();
        let mut nbf = 0usize;
        let mut expf = top_exp::Explorer::new(&self.shape, ShapeEnum::Face, ShapeEnum::Shell);
        while expf.more() {
            let _ = b.add(&cmp, expf.current());
            nbf += 1;
            expf.next();
        }
        if nbf > 0 {
            let empty_shells = HashMap::new();
            self.int_unify_faces(&cmp.into(), &g_map_edge_faces, &empty_shells, &free_bound_map);
        }

        let s = self.shape.clone();
        self.shape = self.context.apply(&s);
    }

    fn int_unify_faces(
        &mut self,
        inp_shape: &Shape,
        g_map_edge_faces: &IndexedDataMapOfShapeListOfShape,
        g_map_face_shells: &HashMap<ShapeKey, HashSet<ShapeKey>>,
        free_bound_map: &MapOfShape,
    ) {
        let mut map_edge_faces = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(inp_shape, ShapeEnum::Edge, ShapeEnum::Face, &mut map_edge_faces);

        let mut processed = MapOfShape::new();
        let mut all_faces = Vec::new();
        let mut exp = top_exp::Explorer::new(inp_shape, ShapeEnum::Face, ShapeEnum::Shape);
        while exp.more() {
            if let Some(f) = crate::as_face(exp.current()) {
                all_faces.push(f);
            }
            exp.next();
        }

        for a_face in all_faces {
            let a_face_s: Shape = a_face.clone().into();
            if processed.contains(&a_face_s) {
                continue;
            }
            let (base_surf_opt, base_loc) = tool::surface(&a_face);
            let Some(raw_base_surf) = base_surf_opt else {
                continue;
            };
            let base_surface = clear_rts(raw_base_surf);
            let ref_face_ori = a_face.orientation();

            let mut edges: Vec<Shape> = Vec::new();
            let mut removed_edges: Vec<Shape> = Vec::new();
            let mut dummy = 0isize;
            add_ordinary_edges(&mut edges, &a_face_s, &mut dummy, &mut removed_edges);

            let mut faces: Vec<Shape> = vec![a_face_s.clone()];
            processed.add(&a_face_s);

            let bb = Builder;
            let ref_face: Shape = bb
                .make_face_loc(Some(base_surface.clone()), &base_loc, 0.0)
                .into();
            let ref_face = ref_face.oriented(ref_face_ori);

            let p_fshells1 = g_map_face_shells.get(&ShapeKey(a_face_s.clone()));

            let mut i = 0usize;
            while i < edges.len() {
                let edge_s = edges[i].clone();
                let Some(edge) = crate::as_edge(&edge_s) else {
                    i += 1;
                    continue;
                };
                if tool::degenerated(&edge) {
                    i += 1;
                    continue;
                }

                let g_idx = g_map_edge_faces.find_index(&edge_s);
                if g_idx == 0 {
                    i += 1;
                    continue;
                }
                let g_list = g_map_edge_faces.find_from_index(g_idx);
                if !self.allow_internal
                    && (g_list.len() != 2
                        || self.keep_shapes.contains(&edge_s)
                        || free_bound_map.contains(&edge_s))
                {
                    i += 1;
                    continue;
                }

                let l_idx = map_edge_faces.find_index(&edge_s);
                if l_idx == 0 {
                    i += 1;
                    continue;
                }
                let a_list = map_edge_faces.find_from_index(l_idx).to_vec();
                if a_list.len() < 2 {
                    i += 1;
                    continue;
                }

                let (_, _, f_par, l_par) = tool::curve(&edge);
                let t_mid = (f_par + l_par) * 0.5;
                let dn1 = get_normal_to_surface(&a_face, &edge, t_mid);

                for checked_s in a_list {
                    if checked_s.is_same(&a_face_s) || processed.contains(&checked_s) {
                        continue;
                    }
                    let Some(checked_face) = crate::as_face(&checked_s) else {
                        continue;
                    };
                    let p_fshells2 = g_map_face_shells.get(&ShapeKey(checked_s.clone()));
                    if !is_same_sets(p_fshells1, p_fshells2) {
                        continue;
                    }
                    if let Some(ref d1) = dn1 {
                        if let Some(d2) = get_normal_to_surface(&checked_face, &edge, t_mid) {
                            if d1.angle(&d2) > self.ang_tol {
                                continue;
                            }
                        }
                    }

                    if is_same_domain(
                        &a_face,
                        &checked_face,
                        self.lin_tol,
                        self.ang_tol,
                        &mut self.face_plane_map,
                    ) {
                        let mut new_idx = 0isize;
                        add_ordinary_edges(&mut edges, &checked_s, &mut new_idx, &mut removed_edges);
                        faces.push(checked_s.clone());
                        processed.add(&checked_s);
                        // restart scan cleanly
                        i = 0;
                        break;
                    }
                }
                if i < edges.len() && edges[i].is_same(&edge_s) {
                    i += 1;
                }
            }

            if faces.len() <= 1 {
                continue;
            }

            // Pick canonical surface (shared plane if planar).
            let (final_surf, final_loc): (HSurface, Location) =
                if let Some(pln) = self.face_plane_map.get(&ShapeKey(faces[0].clone())) {
                    (Arc::new(Surface::Plane(**pln)), Location::default())
                } else {
                    (base_surface.clone(), base_loc.clone())
                };
            let _ = ref_face;

            // Check keep / multi-connected edges internal to the merged face set.
            let mut map_ef = IndexedDataMapOfShapeListOfShape::new();
            for fs in &faces {
                top_exp::map_shapes_and_ancestors(fs, ShapeEnum::Edge, ShapeEnum::Face, &mut map_ef);
            }

            let mut keep_edges = Vec::new();
            for idx in 1..=map_ef.extent() {
                let lf = map_ef.find_from_index(idx);
                if lf.len() == 2 {
                    let e = map_ef.find_key(idx);
                    let gi = g_map_edge_faces.find_index(e);
                    let glf_len = if gi != 0 { g_map_edge_faces.find_from_index(gi).len() } else { 0 };
                    if glf_len > 2 || self.keep_shapes.contains(e) || free_bound_map.contains(e) {
                        keep_edges.push(e.clone());
                    }
                }
            }

            if !keep_edges.is_empty() && !self.allow_internal {
                let mut avoid_faces: HashSet<ShapeKey> = HashSet::new();
                for ke in &keep_edges {
                    let idx = map_ef.find_index(ke);
                    if idx != 0 {
                        let lf = map_ef.find_from_index(idx);
                        if let Some(f0) = lf.first() {
                            avoid_faces.insert(ShapeKey(f0.clone()));
                        }
                        if let Some(f1) = lf.last() {
                            avoid_faces.insert(ShapeKey(f1.clone()));
                        }
                    }
                }
                let mut fi = 0;
                while fi < faces.len() {
                    if avoid_faces.contains(&ShapeKey(faces[fi].clone())) {
                        let mut has_other = false;
                        let mut ex = top_exp::Explorer::new(&faces[fi], ShapeEnum::Edge, ShapeEnum::Shape);
                        while ex.more() && !has_other {
                            let e = ex.current();
                            let idx = map_ef.find_index(e);
                            if idx != 0 {
                                let lf = map_ef.find_from_index(idx);
                                if lf.len() > 1 {
                                    for f in lf {
                                        if !avoid_faces.contains(&ShapeKey(f.clone())) {
                                            has_other = true;
                                            break;
                                        }
                                    }
                                }
                            }
                            ex.next();
                        }
                        if !has_other {
                            let mut d = 0isize;
                            add_ordinary_edges(&mut edges, &faces[fi], &mut d, &mut removed_edges);
                            faces.remove(fi);
                            continue;
                        }
                    }
                    fi += 1;
                }
                if faces.len() <= 1 {
                    continue;
                }
            }

            // Build internal edges list if allowed.
            let mut internal_edges: Vec<Shape> = Vec::new();
            if self.allow_internal {
                for ke in &keep_edges {
                    internal_edges.push(ke.oriented(Orientation::Internal));
                }
            }

            // Correct orientations of surviving boundary edges from `map_ef` (preserving
            // exact edge orientation inside the original faces, then reversing if `ref_face_ori == Reversed`).
            let mut unique_map_ef = IndexedDataMapOfShapeListOfShape::new();
            for fs in &faces {
                top_exp::map_shapes_and_unique_ancestors(
                    fs,
                    ShapeEnum::Edge,
                    ShapeEnum::Face,
                    &mut unique_map_ef,
                    false,
                );
            }
            let mut boundary_edges = Vec::with_capacity(edges.len());
            for e in edges {
                if e.orientation() == Orientation::Internal {
                    internal_edges.push(e);
                    continue;
                }
                let idx = unique_map_ef.find_index(&e);
                let mut oriented_e = if idx != 0 {
                    unique_map_ef.find_key(idx).clone()
                } else {
                    e
                };
                if ref_face_ori == Orientation::Reversed {
                    oriented_e = oriented_e.reversed();
                }
                boundary_edges.push(oriented_e);
            }

            // Ensure edge pcurves on `final_surf` exist for non-planar (e.g. cylindrical/conical/spherical/toroidal) faces.
            let new_face_raw: Shape = bb.make_face_loc(Some(final_surf.clone()), &final_loc, self.lin_tol).into();
            let new_face_fwd = Face::from_shape_unchecked(new_face_raw.oriented(Orientation::Forward));
            let is_plane = matches!(final_surf.as_ref(), Surface::Plane(_));

            // Special case: merging cylindrical faces into a single closed 2π cylinder with seam edge.
            if let Surface::Cylinder(cyl_surf) = final_surf.as_ref() {
                if let Some((full_cyl_face, bot_old, bot_new, top_old, top_new)) =
                    try_build_closed_cylinder_face(
                        cyl_surf,
                        &final_loc,
                        &faces,
                        &boundary_edges,
                        ref_face_ori,
                        self.lin_tol,
                    )
                {
                    let new_face_s: Shape = full_cyl_face.into();
                    self.context.merge(&faces, &new_face_s);
                    if let Some(ref b_new) = bot_new {
                        if !bot_old.is_empty() {
                            let ori = match_edge_orientation(&bot_old[0], b_new);
                            self.context.replace(
                                &bot_old[0].oriented(Orientation::Forward).into(),
                                b_new.oriented(ori).as_shape(),
                            );
                            for oe in &bot_old[1..] {
                                self.context.remove(oe.as_shape());
                            }
                        }
                    }
                    if let Some(ref t_new) = top_new {
                        if !top_old.is_empty() {
                            let ori = match_edge_orientation(&top_old[0], t_new);
                            self.context.replace(
                                &top_old[0].oriented(Orientation::Forward).into(),
                                t_new.oriented(ori).as_shape(),
                            );
                            for oe in &top_old[1..] {
                                self.context.remove(oe.as_shape());
                            }
                        }
                    }
                    for f in &faces {
                        self.face_new_face.insert(ShapeKey(f.clone()), new_face_s.clone());
                    }
                    for re in &removed_edges {
                        let gi = g_map_edge_faces.find_index(re);
                        let is_internal_only = gi != 0
                            && g_map_edge_faces
                                .find_from_index(gi)
                                .iter()
                                .all(|af| faces.iter().any(|ff| ff.is_same(af)));
                        if is_internal_only {
                            self.context.remove(re);
                        }
                    }
                    continue;
                }
            }

            if !is_plane {
                for be in &boundary_edges {
                    if let Some(edge) = crate::as_edge(be) {
                        ensure_pcurve_on_face(&edge, &new_face_fwd, &faces);
                    }
                }
            }

            // Chain boundary edges into closed wires.
            let wires = build_wires_from_edges(&boundary_edges);
            if wires.is_empty() {
                continue;
            }

            let new_face_fwd_s: Shape = new_face_fwd.clone().into();
            for w in &wires {
                let _ = bb.add(&new_face_fwd_s, w);
            }
            for ie in &internal_edges {
                let iw = bb.make_wire();
                let iw_s: Shape = iw.into();
                let _ = bb.add(&iw_s, ie);
                let _ = bb.add(&new_face_fwd_s, &iw_s);
            }

            // Fix orientation and pcurves using ShapeFixFace on planar faces.
            let mut final_face: Face = new_face_fwd.oriented(ref_face_ori);
            if is_plane && wires.len() > 1 {
                let mut sff = ShapeFixFace::from_face(&final_face);
                sff.set_precision(self.lin_tol);
                sff.set_fix_orientation_mode(1);
                sff.set_fix_add_natural_bound_mode(0);
                sff.set_fix_intersecting_wires_mode(0);
                sff.set_fix_loop_wires_mode(0);
                sff.set_fix_split_face_mode(0);
                sff.set_fix_periodic_degenerated_mode(0);
                sff.set_fix_wire_mode(0);
                sff.perform();
                final_face = sff.face().clone();
            }

            // Check that the new face kept the original face's normal orientation on planes.
            if is_plane {
                if let (Some(orig_f), Surface::Plane(pln)) = (crate::as_face(&faces[0]), final_surf.as_ref()) {
                    let (orig_s, orig_loc) = tool::surface(&orig_f);
                    if let Some(os) = orig_s {
                        if let Surface::Plane(opln) = clear_rts(os).as_ref() {
                            let mut n_orig = *opln.axis().direction();
                            if !orig_loc.is_identity() {
                                n_orig = n_orig.transformed(orig_loc.transformation());
                            }
                            if orig_f.orientation() == Orientation::Reversed {
                                n_orig = n_orig.reversed();
                            }
                            let mut n_new = *pln.axis().direction();
                            if final_face.orientation() == Orientation::Reversed {
                                n_new = n_new.reversed();
                            }
                            if n_orig.dot(&n_new) < 0.0 {
                                final_face = final_face.reversed();
                            }
                        }
                    }
                }
            }

            let new_face_s: Shape = final_face.into();
            self.context.merge(&faces, &new_face_s);
            for f in &faces {
                self.face_new_face.insert(ShapeKey(f.clone()), new_face_s.clone());
            }
            for re in &removed_edges {
                let gi = g_map_edge_faces.find_index(re);
                let is_internal_only = gi != 0
                    && g_map_edge_faces
                        .find_from_index(gi)
                        .iter()
                        .all(|af| faces.iter().any(|ff| ff.is_same(af)));
                if is_internal_only {
                    self.context.remove(re);
                }
            }
        }
    }

    fn unify_edges_impl(&mut self) {
        let s = self.shape.clone();
        let a_res = self.context.apply(&s);

        let mut map_edge_faces = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(&a_res, ShapeEnum::Edge, ShapeEnum::Face, &mut map_edge_faces);

        let mut map_edges_vertex = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_unique_ancestors(
            &a_res,
            ShapeEnum::Vertex,
            ShapeEnum::Edge,
            &mut map_edges_vertex,
            false,
        );

        let mut vf_map = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_unique_ancestors(&a_res, ShapeEnum::Vertex, ShapeEnum::Face, &mut vf_map, false);

        let nb_e = map_edge_faces.extent();
        let mut seq_edges = Vec::with_capacity(nb_e);
        for i in 1..=nb_e {
            seq_edges.push(map_edge_faces.find_key(i).clone());
        }

        // Vertices shared by > 2 edges or explicitly kept must not be removed.
        let mut shared_vert = MapOfShape::new();
        for e_s in &seq_edges {
            if let Some(edge) = crate::as_edge(e_s) {
                let (v1, v2) = top_exp::vertices(&edge, false);
                for v in [v1, v2] {
                    if v.is_null() {
                        continue;
                    }
                    let vs: Shape = v.into();
                    if self.keep_shapes.contains(&vs) {
                        shared_vert.add(&vs);
                        continue;
                    }
                    let idx = map_edges_vertex.find_index(&vs);
                    if idx != 0 && map_edges_vertex.find_from_index(idx).len() > 2 {
                        shared_vert.add(&vs);
                    }
                }
            }
        }

        let is_merged = self.merge_seq(&seq_edges, &map_edge_faces, &vf_map, &shared_vert);

        let mut changed_faces = IndexedMapOfShape::new();
        if is_merged {
            for i in 1..=nb_e {
                let e = map_edge_faces.find_key(i);
                if self.context.is_recorded(e) {
                    for f in map_edge_faces.find_from_index(i) {
                        changed_faces.add(f);
                    }
                }
            }
        }

        let prec = precision::confusion();
        for i in 1..=changed_faces.extent() {
            let old_f_key = changed_faces.find_key(i).clone();
            let f_s = self.context.apply(&old_f_key);
            let Some(face) = crate::as_face(&f_s) else { continue };
            let mut sff = ShapeFixFace::from_face(&face);
            sff.set_precision(prec);
            sff.set_min_tolerance(prec);
            sff.set_max_tolerance(1.0_f64.max(prec * 1000.0));
            sff.set_fix_orientation_mode(0);
            sff.set_fix_add_natural_bound_mode(0);
            sff.set_fix_intersecting_wires_mode(0);
            sff.set_fix_loop_wires_mode(0);
            sff.set_fix_split_face_mode(0);
            sff.set_fix_periodic_degenerated_mode(0);
            sff.perform();
            let new_f: Shape = sff.face().clone().into();
            if !new_f.is_same(&f_s) {
                self.context.replace(&f_s, &new_f);
            }
            if !new_f.is_same(&old_f_key) {
                self.context.modifications.insert(ShapeKey(old_f_key), vec![new_f]);
            }
        }

        if changed_faces.extent() > 0 {
            let mut res1 = self.context.apply(&a_res);
            let mut is_changed = false;
            let mut expsh = top_exp::Explorer::new(&res1.clone(), ShapeEnum::Shell, ShapeEnum::Shape);
            while expsh.more() {
                let sh_s = expsh.current().clone();
                expsh.next();
                if let Some(shell) = crate::as_shell(&sh_s) {
                    let old_nf = {
                        let mut m = IndexedMapOfShape::new();
                        top_exp::map_shapes(&sh_s, ShapeEnum::Face, &mut m);
                        m.extent()
                    };
                    let mut sfsh = ShapeFixShell::new();
                    let _ = sfsh.fix_face_orientation(&shell, false, false);
                    let new_sh: Shape = sfsh.shell().clone().into();
                    let new_nf = {
                        let mut m = IndexedMapOfShape::new();
                        top_exp::map_shapes(&new_sh, ShapeEnum::Face, &mut m);
                        m.extent()
                    };
                    if new_nf == old_nf && !new_sh.is_same(&sh_s) {
                        self.context.replace(&sh_s, &new_sh);
                        is_changed = true;
                    }
                }
            }
            if is_changed {
                res1 = self.context.apply(&res1);
            }
            self.shape = res1;
        } else {
            let s = self.shape.clone();
            self.shape = self.context.apply(&s);
        }
    }

    fn merge_seq(
        &mut self,
        seq_edges: &[Shape],
        ef_map: &IndexedDataMapOfShapeListOfShape,
        vf_map: &IndexedDataMapOfShapeListOfShape,
        non_merg_vert: &MapOfShape,
    ) -> bool {
        let mut is_merged = false;

        // Group edges that share the exact same set of incident faces.
        let mut used = vec![false; seq_edges.len()];
        let mut ve_map = IndexedDataMapOfShapeListOfShape::new();
        for e in seq_edges {
            top_exp::map_shapes_and_unique_ancestors(e, ShapeEnum::Vertex, ShapeEnum::Edge, &mut ve_map, false);
        }

        for i in 0..seq_edges.len() {
            if used[i] {
                continue;
            }
            let e_seed = &seq_edges[i];
            let Some(seed_edge) = crate::as_edge(e_seed) else {
                used[i] = true;
                continue;
            };
            if tool::degenerated(&seed_edge) {
                used[i] = true;
                continue;
            }
            let seed_faces = edge_face_set(e_seed, ef_map);
            used[i] = true;

            // Grow connected chain of edges sharing `seed_faces`.
            let mut chain: Vec<Edge> = vec![seed_edge.oriented(Orientation::Forward)];
            let (mut v_start, mut v_end) = top_exp::vertices(&chain[0], true);
            let mut is_closed = v_start.is_same(&v_end);

            // Extend forward
            while !is_closed {
                if non_merg_vert.contains(&v_end.clone().into()) {
                    break;
                }
                let next_opt = find_next_edge(
                    &v_end,
                    &seed_faces,
                    seq_edges,
                    &used,
                    ef_map,
                    &ve_map,
                );
                let Some((idx, next_edge)) = next_opt else {
                    break;
                };
                used[idx] = true;
                let (nv1, nv2) = top_exp::vertices(&next_edge, true);
                let oriented = if nv1.is_same(&v_end) {
                    v_end = nv2;
                    next_edge
                } else {
                    v_end = nv1;
                    next_edge.reversed()
                };
                chain.push(oriented);
                is_closed = v_start.is_same(&v_end);
            }

            // Extend backward
            while !is_closed {
                if non_merg_vert.contains(&v_start.clone().into()) {
                    break;
                }
                let prev_opt = find_next_edge(
                    &v_start,
                    &seed_faces,
                    seq_edges,
                    &used,
                    ef_map,
                    &ve_map,
                );
                let Some((idx, prev_edge)) = prev_opt else {
                    break;
                };
                used[idx] = true;
                let (pv1, pv2) = top_exp::vertices(&prev_edge, true);
                let oriented = if pv2.is_same(&v_start) {
                    v_start = pv1;
                    prev_edge
                } else {
                    v_start = pv2;
                    prev_edge.reversed()
                };
                chain.insert(0, oriented);
                is_closed = v_start.is_same(&v_end);
            }

            if chain.len() < 2 {
                continue;
            }

            let subseqs = generate_sub_seq(
                &chain,
                is_closed,
                self.ang_tol,
                self.lin_tol,
                non_merg_vert,
                vf_map,
            );

            for sub in subseqs {
                if sub.len() < 2 {
                    continue;
                }
                let faces_for_chain: Vec<Face> = seed_faces
                    .values()
                    .filter_map(crate::as_face)
                    .collect();
                if let Some(out_edge) = self.merge_sub_seq(&sub, &faces_for_chain) {
                    let old_shapes: Vec<Shape> = sub.iter().map(|e| e.clone().into()).collect();
                    let out_s: Shape = out_edge.into();
                    self.context.merge(&old_shapes, &out_s);
                    is_merged = true;
                }
            }
        }

        is_merged
    }

    fn merge_sub_seq(&self, chain: &[Edge], adj_faces: &[Face]) -> Option<Edge> {
        if chain.len() < 2 {
            return None;
        }
        let first_e = &chain[0];
        let last_e = &chain[chain.len() - 1];
        let v_first = top_exp::first_vertex(first_e, true);
        let v_last = top_exp::last_vertex(last_e, true);

        let (c0_opt, _, f0, l0) = tool::curve(first_e);
        let c0 = c0_opt?;
        let base_type = curve_base_type(&c0);

        let (new_curve, new_f, new_l): (HCurve, f64, f64) = match base_type {
            CurveBaseType::Line => {
                let p1 = tool::pnt(&v_first);
                let p2 = tool::pnt(&v_last);
                let dv = Vec3::from_points(&p1, &p2);
                let len = dv.magnitude();
                if len <= self.lin_tol {
                    return None;
                }
                let dir = Dir::from_vec(dv).ok()?;
                let line = Line::from_pnt_dir(p1, dir);
                (Arc::new(Curve::Line(line)), 0.0, len)
            }
            CurveBaseType::Circle => {
                let circ = extract_circle(&c0)?;
                let mut total_span = 0.0_f64;
                for e in chain {
                    let (_, _, ef, el) = tool::curve(e);
                    total_span += (el - ef).abs();
                }
                let (nf, nl) = if first_e.orientation() == Orientation::Forward {
                    (f0, f0 + total_span)
                } else {
                    (l0 - total_span, l0)
                };
                (Arc::new(Curve::Circle(circ)), nf, nl)
            }
            CurveBaseType::Ellipse => {
                let ell = extract_ellipse(&c0)?;
                let mut total_span = 0.0_f64;
                for e in chain {
                    let (_, _, ef, el) = tool::curve(e);
                    total_span += (el - ef).abs();
                }
                let (nf, nl) = if first_e.orientation() == Orientation::Forward {
                    (f0, f0 + total_span)
                } else {
                    (l0 - total_span, l0)
                };
                (Arc::new(Curve::Ellipse(ell)), nf, nl)
            }
            CurveBaseType::BSplineOrBezier if self.concat_bsplines => {
                let mut comp = CompCurveToBSplineCurve::new(ParameterisationType::RationalC1);
                for e in chain {
                    let (ec_opt, _, ef, el) = tool::curve(e);
                    let ec = ec_opt?;
                    let tc = TrimmedCurve::new(ec, ef, el, true, false).ok()?;
                    let ok = comp
                        .add(&Curve::Trimmed(tc), self.lin_tol, true, true, 0)
                        .unwrap_or(false);
                    if !ok {
                        return None;
                    }
                }
                let bs = comp.bspline_curve()?.clone();
                let nf = bs.first_parameter();
                let nl = bs.last_parameter();
                (Arc::new(Curve::BSpline(bs)), nf, nl)
            }
            _ => return None,
        };

        let bb = Builder;
        let max_tol = chain
            .iter()
            .map(tool::tolerance_edge)
            .fold(self.lin_tol, f64::max);
        let out_edge = bb.make_edge(Some(new_curve.clone()), max_tol);
        let _ = bb.range(&out_edge, new_f, new_l, false);

        let vf_ori = v_first.oriented(Orientation::Forward);
        let vl_ori = v_last.oriented(Orientation::Reversed);
        let _ = bb.add(out_edge.as_shape(), vf_ori.as_shape());
        let _ = bb.add(out_edge.as_shape(), vl_ori.as_shape());

        // Merge/rebuild pcurves on every adjacent face.
        let sae = ShapeAnalysisEdge::new();
        for face in adj_faces {
            if let Some(pcurve) = build_union_pcurve(chain, face, self.lin_tol, self.concat_bsplines, &sae) {
                let pf = pcurve.first_parameter();
                let pl = pcurve.last_parameter();
                let _ = bb.update_edge_pcurve_face(&out_edge, Some(pcurve), face, max_tol);
                let _ = bb.range_face(&out_edge, face, pf, pl);
            }
        }

        // Preserve closed flag if start and end vertices match.
        if v_first.is_same(&v_last) {
            let s: Shape = out_edge.clone().into();
            s.set_closed(true);
        }

        Some(out_edge)
    }

    fn fill_history(&mut self) {
        let Some(ref mut hist) = self.history else {
            return;
        };
        let ctx_hist = self.context.history();
        let mut usd_hist = History::new();

        let mut map_input = IndexedMapOfShape::new();
        for t in [
            ShapeEnum::Vertex,
            ShapeEnum::Edge,
            ShapeEnum::Face,
            ShapeEnum::Solid,
        ] {
            top_exp::map_shapes(&self.init_shape, t, &mut map_input);
        }

        let mut map_result = IndexedMapOfShape::new();
        for t in [
            ShapeEnum::Vertex,
            ShapeEnum::Edge,
            ShapeEnum::Face,
            ShapeEnum::Solid,
        ] {
            top_exp::map_shapes(&self.shape, t, &mut map_result);
        }

        for i in 1..=map_input.extent() {
            let a_s = map_input.find_key(i);
            let lookup_s = self
                .copy_map
                .get(&ShapeKey(a_s.clone()))
                .unwrap_or(a_s);
            if map_result.contains(lookup_s) {
                continue;
            }
            let images = ctx_hist.modified(lookup_s);
            if images.is_empty() {
                usd_hist.remove(a_s);
                continue;
            }
            let mut removed = true;
            for img in images {
                if map_result.contains(img) {
                    if !img.is_same(lookup_s) {
                        usd_hist.add_modified(a_s, img);
                    }
                    removed = false;
                }
            }
            if removed {
                usd_hist.remove(a_s);
            }
        }

        hist.merge(&usd_hist);
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum CurveBaseType {
    Line,
    Circle,
    Ellipse,
    BSplineOrBezier,
    Other,
}

fn curve_base_type(c: &Curve) -> CurveBaseType {
    match c {
        Curve::Trimmed(tc) => curve_base_type(tc.basis_curve()),
        Curve::Line(_) => CurveBaseType::Line,
        Curve::Circle(_) => CurveBaseType::Circle,
        Curve::Ellipse(_) => CurveBaseType::Ellipse,
        Curve::BSpline(_) | Curve::Bezier(_) => CurveBaseType::BSplineOrBezier,
        _ => CurveBaseType::Other,
    }
}

fn extract_circle(c: &Curve) -> Option<Circle> {
    match c {
        Curve::Circle(ci) => Some(*ci),
        Curve::Trimmed(tc) => extract_circle(tc.basis_curve()),
        _ => None,
    }
}

fn extract_ellipse(c: &Curve) -> Option<Ellipse> {
    match c {
        Curve::Ellipse(el) => Some(*el),
        Curve::Trimmed(tc) => extract_ellipse(tc.basis_curve()),
        _ => None,
    }
}

fn is_linear_adaptor(ba: &BRepAdaptorCurve) -> Option<Dir> {
    let f = ba.first_parameter();
    let l = ba.last_parameter();
    let p1 = ba.d0(f).ok()?;
    let p2 = ba.d0(l).ok()?;
    let v = Vec3::from_points(&p1, &p2);
    let len = v.magnitude();
    if len <= precision::confusion() {
        return None;
    }
    let dir = Dir::from_vec(v).ok()?;
    let mid = ba.d0((f + l) * 0.5).ok()?;
    let vm = Vec3::from_points(&p1, &mid);
    let dist_sq = vm.crossed(&Vec3::from_dir(&dir)).square_magnitude();
    if dist_sq <= precision::square_confusion() {
        Some(dir)
    } else {
        None
    }
}

fn get_line_edge_points(edge: &Edge) -> Option<(Pnt, Vec3)> {
    let (c_opt, _, mut f, mut l) = tool::curve(edge);
    let mut c = c_opt?;
    while let Curve::Trimmed(tc) = c.as_ref() {
        c = tc.basis_curve().clone();
    }
    if !matches!(c.as_ref(), Curve::Line(_)) {
        return None;
    }
    if edge.orientation() == Orientation::Reversed {
        std::mem::swap(&mut f, &mut l);
    }
    let p1 = c.d0(f).ok()?;
    let p2 = c.d0(l).ok()?;
    let mut v = Vec3::from_xyz(p2.xyz().subtracted(p1.xyz()));
    if v.normalize().is_err() {
        return None;
    }
    Some((p1, v))
}

fn is_merging_possible(
    edge1: &Edge,
    edge2: &Edge,
    ang_tol: f64,
    lin_tol: f64,
    avoid_edge_vrt: &MapOfShape,
    line_dir_ok: bool,
    first_point: Pnt,
    direction_vec: Vec3,
) -> bool {
    if tool::degenerated(edge1) || tool::degenerated(edge2) {
        return false;
    }
    let cv = top_exp::last_vertex(edge1, true);
    if cv.is_null() || avoid_edge_vrt.contains(&cv.into()) {
        return false;
    }

    let Ok(ade1) = BRepAdaptorCurve::new(edge1) else {
        return false;
    };
    let Ok(ade2) = BRepAdaptorCurve::new(edge2) else {
        return false;
    };
    let t1 = ade1.get_type();
    let t2 = ade2.get_type();

    if t1 == CurveType::Circle && t2 == CurveType::Circle
    {
        if let (Ok(c1), Ok(c2)) = (ade1.circle(), ade2.circle()) {
            if c1.location().distance(c2.location()) > precision::confusion() {
                return false;
            }
        }
    }

    let lin1 = is_linear_adaptor(&ade1);
    let lin2 = is_linear_adaptor(&ade2);
    let is_bspl1 = matches!(t1, CurveType::BSplineCurve | CurveType::BezierCurve);
    let is_bspl2 = matches!(t2, CurveType::BSplineCurve | CurveType::BezierCurve);
    if !(lin1.is_some() && lin2.is_some()) && !(is_bspl1 && is_bspl2) && t1 != t2 {
        return false;
    }

    let mut d1 = if edge1.orientation() == Orientation::Forward {
        let Ok(res) = ade1.d1(ade1.last_parameter()) else {
            return false;
        };
        res.d1
    } else {
        let Ok(res) = ade1.d1(ade1.first_parameter()) else {
            return false;
        };
        res.d1.reversed()
    };
    let mut d2 = if edge2.orientation() == Orientation::Forward {
        let Ok(res) = ade2.d1(ade2.first_parameter()) else {
            return false;
        };
        res.d1
    } else {
        let Ok(res) = ade2.d1(ade2.last_parameter()) else {
            return false;
        };
        res.d1.reversed()
    };
    let _ = d1.normalize();
    let _ = d2.normalize();

    match d1.angle(&d2) {
        Ok(ang) if ang <= ang_tol => {}
        _ => return false,
    }

    if line_dir_ok && t2 == CurveType::Line {
        let a_last = if edge2.orientation() == Orientation::Forward {
            ade2.last_parameter()
        } else {
            ade2.first_parameter()
        };
        let Ok(p_last) = ade2.d0(a_last) else {
            return false;
        };
        let cur_v = Vec3::from_points(&first_point, &p_last);
        let dd = direction_vec.crossed(&cur_v).square_magnitude();
        if dd > lin_tol * lin_tol {
            return false;
        }
        match (direction_vec.angle(&cur_v), d2.angle(&cur_v)) {
            (Ok(a1), Ok(a2)) if a1 <= ang_tol && a2 <= ang_tol => {}
            _ => return false,
        }
    }

    true
}

fn generate_sub_seq(
    inp: &[Edge],
    is_closed: bool,
    ang_tol: f64,
    lin_tol: f64,
    avoid_edge_vrt: &MapOfShape,
    _vf_map: &IndexedDataMapOfShapeListOfShape,
) -> Vec<Vec<Edge>> {
    let mut res: Vec<Vec<Edge>> = Vec::new();
    if inp.is_empty() {
        return res;
    }
    res.push(vec![inp[0].clone()]);
    let (mut first_pnt, mut dir_vec, mut line_ok) = match get_line_edge_points(&inp[0]) {
        Some((p, v)) => (p, v, true),
        None => (Pnt::new(0.0, 0.0, 0.0), Vec3::from_xyz(XYZ::new(1.0, 0.0, 0.0)), false),
    };

    for i in 0..inp.len() - 1 {
        let e1 = &inp[i];
        let e2 = &inp[i + 1];
        if is_merging_possible(e1, e2, ang_tol, lin_tol, avoid_edge_vrt, line_ok, first_pnt, dir_vec)
        {
            res.last_mut().unwrap().push(e2.clone());
        } else {
            res.push(vec![e2.clone()]);
            match get_line_edge_points(e2) {
                Some((p, v)) => {
                    first_pnt = p;
                    dir_vec = v;
                    line_ok = true;
                }
                None => line_ok = false,
            }
        }
    }

    if is_closed && res.len() > 1 {
        let e1 = inp.last().unwrap();
        let e2 = inp.first().unwrap();
        if is_merging_possible(e1, e2, ang_tol, lin_tol, avoid_edge_vrt, false, first_pnt, dir_vec) {
            let head = res.remove(0);
            res.last_mut().unwrap().extend(head);
        }
    }

    res
}

fn build_union_pcurve(
    chain: &[Edge],
    face: &Face,
    lin_tol: f64,
    concat_bsplines: bool,
    sae: &ShapeAnalysisEdge,
) -> Option<HCurve2d> {
    let (p0_opt, f0, l0) = sae.pcurve_face(&chain[0], face, false);
    let p0 = p0_opt?;
    match p0.as_ref() {
        Curve2d::Line(_) => {
            let (_, _, _, _) = (f0, l0, 0, 0);
            let p_start = p0.d0(if chain[0].orientation() == Orientation::Forward {
                f0
            } else {
                l0
            })
            .ok()?;
            let last_e = chain.last()?;
            let (pl_opt, fl, ll) = sae.pcurve_face(last_e, face, false);
            let pl = pl_opt?;
            let p_end = pl
                .d0(if last_e.orientation() == Orientation::Forward {
                    ll
                } else {
                    fl
                })
                .ok()?;
            let dx = p_end.x() - p_start.x();
            let dy = p_end.y() - p_start.y();
            let len = (dx * dx + dy * dy).sqrt();
            if len <= precision::p_confusion() {
                return None;
            }
            let dir = occt_gp::Dir2d::new(dx, dy).ok()?;
            let l2d = Line2d::from_pnt_dir(p_start, dir);
            let tc = TrimmedCurve2d::new(Arc::new(Curve2d::Line(l2d)), 0.0, len, true, false).ok()?;
            Some(Arc::new(Curve2d::Trimmed(tc)))
        }
        Curve2d::BSpline(_) | Curve2d::Bezier(_) if concat_bsplines => {
            let mut comp = CompCurveToBSplineCurve2d::new(ParameterisationType::RationalC1);
            for e in chain {
                let (ep_opt, ef, el) = sae.pcurve_face(e, face, false);
                let ep = ep_opt?;
                let tc = TrimmedCurve2d::new(ep, ef, el, true, false).ok()?;
                let ok = comp
                    .add(&Curve2d::Trimmed(tc), lin_tol, true)
                    .unwrap_or(false);
                if !ok {
                    return None;
                }
            }
            Some(Arc::new(Curve2d::BSpline(comp.bspline_curve()?.clone())))
        }
        _ => None,
    }
}

fn edge_face_set(e: &Shape, ef_map: &IndexedDataMapOfShapeListOfShape) -> HashMap<ShapeKey, Shape> {
    let mut set = HashMap::new();
    let idx = ef_map.find_index(e);
    if idx != 0 {
        for f in ef_map.find_from_index(idx) {
            set.insert(ShapeKey(f.clone()), f.clone());
        }
    }
    set
}

fn same_face_keys(a: &HashMap<ShapeKey, Shape>, b: &HashMap<ShapeKey, Shape>) -> bool {
    a.len() == b.len() && a.keys().all(|k| b.contains_key(k))
}

fn find_next_edge(
    vertex: &Vertex,
    seed_faces: &HashMap<ShapeKey, Shape>,
    seq_edges: &[Shape],
    used: &[bool],
    ef_map: &IndexedDataMapOfShapeListOfShape,
    ve_map: &IndexedDataMapOfShapeListOfShape,
) -> Option<(usize, Edge)> {
    let vs: Shape = vertex.clone().into();
    let v_idx = ve_map.find_index(&vs);
    if v_idx == 0 {
        return None;
    }
    for cand in ve_map.find_from_index(v_idx) {
        for (i, es) in seq_edges.iter().enumerate() {
            if used[i] || !es.is_same(cand) {
                continue;
            }
            let Some(e) = crate::as_edge(es) else { continue };
            if tool::degenerated(&e) {
                continue;
            }
            let cf = edge_face_set(es, ef_map);
            if same_face_keys(seed_faces, &cf) {
                return Some((i, e));
            }
        }
    }
    None
}

fn clear_rts(surf: HSurface) -> HSurface {
    match surf.as_ref() {
        Surface::RectangularTrimmed(rts) => rts.basis_surface().clone(),
        _ => surf,
    }
}

fn get_cylinder(surf: &Surface) -> Option<Cylinder> {
    match surf {
        Surface::Cylinder(c) => Some(c.cylinder()),
        Surface::Revolution(rs) => {
            let mut basis = rs.basis_curve().as_ref();
            while let Curve::Trimmed(tc) = basis {
                basis = tc.basis_curve().as_ref();
            }
            if let Curve::Line(line) = basis {
                let dir = *rs.axis().direction();
                let b_dir = *line.position().direction();
                if b_dir.is_parallel(&dir, precision::angular()) {
                    let loc = *rs.axis().location();
                    let r = line.lin().distance(&loc);
                    let ax = occt_gp::Ax3::from_pnt_dir(loc, dir);
                    return Cylinder::new(ax, r).ok();
                }
            }
            None
        }
        Surface::LinearExtrusion(les) => {
            let mut basis = les.basis_curve().as_ref();
            while let Curve::Trimmed(tc) = basis {
                basis = tc.basis_curve().as_ref();
            }
            if let Curve::Circle(circ) = basis {
                let dir = *les.direction();
                let b_dir = *circ.position().direction();
                if b_dir.is_parallel(&dir, precision::angular()) {
                    let loc = circ.location();
                    let r = circ.radius();
                    let ax = occt_gp::Ax3::from_pnt_dir(*loc, dir);
                    return Cylinder::new(ax, r).ok();
                }
            }
            None
        }
        _ => None,
    }
}

fn get_normal_to_surface(face: &Face, edge: &Edge, p: f64) -> Option<Dir> {
    let sae = ShapeAnalysisEdge::new();
    let (c2d_opt, _, _) = if tool::is_closed_on_face(edge, face) {
        let f_fwd = face.oriented(Orientation::Forward);
        let mut edge_in_face = None;
        let mut exp = top_exp::Explorer::new(f_fwd.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
        while exp.more() {
            if let Some(ae) = crate::as_edge(exp.current()) {
                if ae.is_same(edge) {
                    edge_in_face = Some(ae);
                    break;
                }
            }
            exp.next();
        }
        sae.pcurve_face(&edge_in_face?, &f_fwd, false)
    } else {
        sae.pcurve_face(edge, face, false)
    };
    let c2d = c2d_opt?;
    let p2d: Pnt2d = c2d.d0(p).ok()?;
    let (surf_opt, loc) = tool::surface(face);
    let surf = surf_opt?;
    let d1 = surf.d1(p2d.x(), p2d.y()).ok()?;
    let mut vn = d1.d1u.crossed(&d1.d1v);
    if vn.magnitude() < precision::confusion() {
        return None;
    }
    if face.orientation() == Orientation::Reversed {
        vn.reverse();
    }
    if !loc.is_identity() {
        vn.transform(loc.transformation());
    }
    Dir::from_vec(vn).ok()
}

fn is_planar_surface(surf: &Surface, tol: f64) -> Option<Pln> {
    match surf {
        Surface::Plane(p) => Some(p.pln()),
        Surface::RectangularTrimmed(rts) => is_planar_surface(rts.basis_surface(), tol),
        Surface::BSpline(bs) => {
            let poles = bs.poles();
            let mut normal = XYZ::new(0.0, 0.0, 0.0);
            if ShapeAnalysisCurve::is_planar_points(poles, &mut normal, tol) {
                let dir = Dir::from_xyz(normal).ok()?;
                Some(Pln::from_pnt_dir(poles[0], dir))
            } else {
                None
            }
        }
        Surface::Bezier(bz) => {
            let poles = bz.poles();
            let mut normal = XYZ::new(0.0, 0.0, 0.0);
            if ShapeAnalysisCurve::is_planar_points(poles, &mut normal, tol) {
                let dir = Dir::from_xyz(normal).ok()?;
                Some(Pln::from_pnt_dir(poles[0], dir))
            } else {
                None
            }
        }
        _ => None,
    }
}

fn is_same_elementary(s1: &Surface, s2: &Surface, lin_tol: f64, ang_tol: f64) -> bool {
    match (s1, s2) {
        (Surface::Plane(p1), Surface::Plane(p2)) => {
            let pl1 = p1.pln();
            let pl2 = p2.pln();
            pl1.axis().direction().is_parallel(pl2.axis().direction(), ang_tol)
                && pl1.distance_pln(&pl2) < lin_tol
        }
        (Surface::Cylinder(c1), Surface::Cylinder(c2)) => {
            let (cy1, cy2) = (c1.cylinder(), c2.cylinder());
            if (cy1.radius() - cy2.radius()).abs() >= lin_tol {
                return false;
            }
            let d1 = cy1.axis().direction();
            let d2 = cy2.axis().direction();
            if !d1.is_parallel(d2, ang_tol) {
                return false;
            }
            let v12 = Vec3::from_points(cy1.location(), cy2.location());
            v12.square_magnitude() < lin_tol * lin_tol
                || v12.crossed(&Vec3::from_dir(d1)).square_magnitude() < lin_tol * lin_tol
        }
        (Surface::Cone(c1), Surface::Cone(c2)) => {
            let (Ok(co1), Ok(co2)) = (c1.cone(), c2.cone()) else {
                return false;
            };
            let a1 = co1.semi_angle().abs();
            let a2 = co2.semi_angle().abs();
            if (a1 - a2).abs() > ang_tol {
                return false;
            }
            let d1 = co1.axis().direction();
            let d2 = co2.axis().direction();
            if !d1.is_parallel(d2, ang_tol) {
                return false;
            }
            let ap1 = co1.apex();
            let ap2 = co2.apex();
            ap1.distance(&ap2) < lin_tol
        }
        (Surface::Sphere(sp1), Surface::Sphere(sp2)) => {
            let (s1, s2) = (sp1.sphere(), sp2.sphere());
            (s1.radius() - s2.radius()).abs() < lin_tol
                && s1.location().distance(s2.location()) < lin_tol
        }
        (Surface::Torus(t1), Surface::Torus(t2)) => {
            let (Ok(tr1), Ok(tr2)) = (t1.torus(), t2.torus()) else {
                return false;
            };
            (tr1.major_radius() - tr2.major_radius()).abs() < lin_tol
                && (tr1.minor_radius() - tr2.minor_radius()).abs() < lin_tol
                && tr1.axis().direction().is_parallel(tr2.axis().direction(), ang_tol)
                && tr1.location().distance(tr2.location()) < lin_tol
        }
        _ => false,
    }
}

fn is_same_domain(
    a_face: &Face,
    checked_face: &Face,
    lin_tol: f64,
    ang_tol: f64,
    face_plane_map: &mut HashMap<ShapeKey, Arc<Plane>>,
) -> bool {
    let (s1_raw_opt, l1) = tool::surface(a_face);
    let (s2_raw_opt, l2) = tool::surface(checked_face);
    let (Some(s1_raw), Some(s2_raw)) = (s1_raw_opt, s2_raw_opt) else {
        return false;
    };
    if Arc::ptr_eq(&s1_raw, &s2_raw) && l1 == l2 {
        return true;
    }

    let s1 = clear_rts(tool::surface_transformed(a_face).ok().flatten().unwrap_or(s1_raw));
    let s2 = clear_rts(tool::surface_transformed(checked_face).ok().flatten().unwrap_or(s2_raw));

    // 1. Planar check (including planar B-spline / Bezier surfaces).
    if let (Some(pln1), Some(pln2)) = (
        is_planar_surface(s1.as_ref(), lin_tol),
        is_planar_surface(s2.as_ref(), lin_tol),
    ) {
        if pln1
            .axis()
            .direction()
            .is_parallel(pln2.axis().direction(), ang_tol)
            && pln1.distance_pln(&pln2) < lin_tol
        {
            let k1 = ShapeKey(a_face.clone().into());
            let k2 = ShapeKey(checked_face.clone().into());
            let plane_arc = if let Some(p) = face_plane_map.get(&k1) {
                p.clone()
            } else if let Some(p) = face_plane_map.get(&k2) {
                p.clone()
            } else {
                Arc::new(Plane::from_pln(&pln1))
            };
            face_plane_map.insert(k1, plane_arc.clone());
            face_plane_map.insert(k2, plane_arc);
            return true;
        }
    }

    // 2. Elementary surfaces (Plane, Cylinder, Cone, Sphere, Torus).
    let is_elem1 = matches!(
        s1.as_ref(),
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    );
    let is_elem2 = matches!(
        s2.as_ref(),
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    );
    if is_elem1 && is_elem2 {
        return is_same_elementary(s1.as_ref(), s2.as_ref(), lin_tol, ang_tol);
    }

    // 3. Swept cylindrical surfaces.
    if let (Some(cy1), Some(cy2)) = (get_cylinder(s1.as_ref()), get_cylinder(s2.as_ref())) {
        if (cy1.radius() - cy2.radius()).abs() < lin_tol {
            let d1 = cy1.axis().direction();
            let d2 = cy2.axis().direction();
            if d1.is_parallel(d2, precision::angular()) {
                let v12 = Vec3::from_points(cy1.location(), cy2.location());
                if v12.square_magnitude() < lin_tol * lin_tol
                    || v12.crossed(&Vec3::from_dir(d1)).square_magnitude() < lin_tol * lin_tol
                {
                    return true;
                }
            }
        }
    }

    false
}

fn is_same_sets(s1: Option<&HashSet<ShapeKey>>, s2: Option<&HashSet<ShapeKey>>) -> bool {
    match (s1, s2) {
        (None, None) => true,
        (Some(a), Some(b)) => a == b,
        _ => false,
    }
}

fn add_ordinary_edges(
    edges: &mut Vec<Shape>,
    a_shape: &Shape,
    an_index: &mut isize,
    removed_edges: &mut Vec<Shape>,
) -> bool {
    let mut new_edges: IndexedMapOfShape = IndexedMapOfShape::new();
    let mut exp = top_exp::Explorer::new(a_shape, ShapeEnum::Edge, ShapeEnum::Shape);
    while exp.more() {
        let e = exp.current();
        if new_edges.contains(e) {
            // Remove seam duplicate
            let mut filtered = IndexedMapOfShape::new();
            for i in 1..=new_edges.extent() {
                let k = new_edges.find_key(i);
                if !k.is_same(e) {
                    filtered.add(k);
                }
            }
            new_edges = filtered;
            removed_edges.push(e.clone());
        } else {
            new_edges.add(e);
        }
        exp.next();
    }

    let mut is_dropped = false;
    let mut i = 0usize;
    while i < edges.len() {
        let cur = edges[i].clone();
        if new_edges.contains(&cur) {
            let mut filtered = IndexedMapOfShape::new();
            for j in 1..=new_edges.extent() {
                let k = new_edges.find_key(j);
                if !k.is_same(&cur) {
                    filtered.add(k);
                }
            }
            new_edges = filtered;
            edges.remove(i);
            removed_edges.push(cur);
            if !is_dropped {
                is_dropped = true;
                *an_index = i as isize - 1;
            }
            continue;
        }
        i += 1;
    }

    for j in 1..=new_edges.extent() {
        edges.push(new_edges.find_key(j).clone());
    }
    is_dropped
}

fn ensure_pcurve_on_face(edge: &Edge, ref_face: &Face, orig_faces: &[Shape]) {
    let sae = ShapeAnalysisEdge::new();
    if sae.has_pcurve_face(edge, ref_face) {
        return;
    }
    let (surf_opt, _) = tool::surface(ref_face);
    let Some(surf) = surf_opt else { return };
    let (c3d_opt, _, f, l) = tool::curve(edge);
    let Some(c3d) = c3d_opt else { return };
    let _ = orig_faces;
    let mut sas = ShapeAnalysisSurface::new(surf.clone());
    let p1 = c3d.d0(f).unwrap_or_default();
    let p2 = c3d.d0(l).unwrap_or_default();
    let pm = c3d.d0((f + l) * 0.5).unwrap_or_default();
    let uv1 = sas.value_of_uv(p1, precision::confusion());
    let uv2 = sas.value_of_uv(p2, precision::confusion());
    let uvm = sas.value_of_uv(pm, precision::confusion());
    let mut du = uv2.x() - uv1.x();
    let dv = uv2.y() - uv1.y();
    if surf.is_u_periodic() {
        let per = surf.u_period().unwrap_or(std::f64::consts::TAU);
        if (uvm.x() - uv1.x()).abs() > per * 0.5 {
            if uvm.x() > uv1.x() {
                du -= per;
            } else {
                du += per;
            }
        }
    }
    let dlen = (du * du + dv * dv).sqrt();
    if dlen <= precision::p_confusion() {
        return;
    }
    if let Ok(dir2d) = occt_gp::Dir2d::new(du, dv) {
        let l2d = Line2d::from_pnt_dir(uv1, dir2d);
        if let Ok(tc) = TrimmedCurve2d::new(Arc::new(Curve2d::Line(l2d)), 0.0, dlen, true, false) {
            let bb = Builder;
            let _ = bb.update_edge_pcurve_face(
                edge,
                Some(Arc::new(Curve2d::Trimmed(tc))),
                ref_face,
                precision::confusion(),
            );
            let _ = bb.range_face(edge, ref_face, 0.0, dlen);
        }
    }
}

fn build_wires_from_edges(edges: &[Shape]) -> Vec<Shape> {
    let bb = Builder;
    let mut remaining: Vec<Edge> = edges.iter().filter_map(crate::as_edge).collect();
    let mut wires: Vec<Shape> = Vec::new();

    while !remaining.is_empty() {
        let seed = remaining.remove(0);
        let wire: Wire = bb.make_wire();
        let _ = bb.add(&wire.clone().into(), &seed.clone().into());
        let (v_start, mut v_cur) = top_exp::vertices(&seed, true);

        loop {
            if v_cur.is_same(&v_start) {
                break;
            }
            let next_pos = remaining.iter().position(|cand| {
                let (cv1, cv2) = top_exp::vertices(cand, true);
                cv1.is_same(&v_cur) || cv2.is_same(&v_cur)
            });
            let Some(idx) = next_pos else {
                break;
            };
            let next_e = remaining.remove(idx);
            let (cv1, cv2) = top_exp::vertices(&next_e, true);
            if cv1.is_same(&v_cur) {
                let _ = bb.add(&wire.clone().into(), &next_e.into());
                v_cur = cv2;
            } else {
                let _ = bb.add(&wire.clone().into(), &next_e.reversed().into());
                v_cur = cv1;
            }
        }

        let ws: Shape = wire.into();
        ws.set_closed(v_cur.is_same(&v_start));
        wires.push(ws);
    }

    wires
}

/// Silence unused import warning for `shape_analysis` when used in helpers.
#[allow(dead_code)]
fn _use_shape_analysis(w: &Wire) -> f64 {
    shape_analysis::contour_area(w)
}

fn match_edge_orientation(old_e: &Edge, new_e: &Edge) -> Orientation {
    let Ok((Some(c_old), fo, lo)) = tool::curve_transformed(old_e) else {
        return Orientation::Forward;
    };
    let Ok((Some(c_new), fn_, ln_)) = tool::curve_transformed(new_e) else {
        return Orientation::Forward;
    };
    let Ok(d_old) = c_old.d1(0.5 * (fo + lo)) else {
        return Orientation::Forward;
    };
    // Project midpoint of old edge onto new circle/curve by finding closest parameter.
    let mut best_t = 0.5 * (fn_ + ln_);
    let mut best_d = f64::INFINITY;
    for k in 0..32 {
        let t = fn_ + (ln_ - fn_) * (k as f64) / 32.0;
        if let Ok(p) = c_new.d0(t) {
            let d = p.distance(&d_old.p);
            if d < best_d {
                best_d = d;
                best_t = t;
            }
        }
    }
    let Ok(d_new) = c_new.d1(best_t) else {
        return Orientation::Forward;
    };
    if d_old.d1.dot(&d_new.d1) < 0.0 {
        Orientation::Reversed
    } else {
        Orientation::Forward
    }
}

/// Attempts to reconstruct a closed 2π cylindrical face with a seam edge when
/// unifying partial or stacked cylindrical faces (such as two 180° halves or two
/// coaxial full cylinders) into a single closed cylinder face.
///
/// Returns `(face, bot_old, bot_new_opt, top_old, top_new_opt)`. When `bot_new_opt`
/// or `top_new_opt` is `None`, the single existing full-circle boundary edge was
/// reused in place (preserving exact sharing and locations with adjacent faces).
fn try_build_closed_cylinder_face(
    cyl_surf: &occt_geom::CylindricalSurface,
    loc: &Location,
    orig_faces: &[Shape],
    boundary_edges: &[Shape],
    ref_face_ori: Orientation,
    lin_tol: f64,
) -> Option<(Face, Vec<Edge>, Option<Edge>, Vec<Edge>, Option<Edge>)> {
    let tau = std::f64::consts::TAU;
    let tol = lin_tol.max(precision::confusion());

    // Transform the cylinder surface into world space (identity location) and
    // normalize to a right-handed (direct) Ax3 so u_iso / v_iso parameterizations
    // match d0(u, v) identically. Flip face orientation if handedness changed.
    let mut world_pos = *cyl_surf.position();
    if !loc.is_identity() {
        world_pos.transform(loc.transformation());
    }
    let mut face_ori = ref_face_ori;
    if !world_pos.direct() {
        world_pos.y_reverse();
        face_ori = face_ori.reverse();
    }
    let radius = cyl_surf.radius();
    let cyl_world = occt_geom::CylindricalSurface::new(world_pos, radius).ok()?;
    let surf_tmp: HSurface = Arc::new(Surface::Cylinder(cyl_world));

    let project_uv = |p: Pnt, pos: &occt_gp::Ax3| -> (f64, f64) {
        let v = Vec3::from_points(pos.location(), &p);
        let x = v.dot(&Vec3::from_dir(pos.x_direction()));
        let y = v.dot(&Vec3::from_dir(pos.y_direction()));
        let z = v.dot(&Vec3::from_dir(pos.direction()));
        (y.atan2(x).rem_euclid(tau), z)
    };

    // Collect circular boundary edges using transformed 3D curves (respecting edge Location).
    let mut v_min = f64::INFINITY;
    let mut v_max = f64::NEG_INFINITY;
    let mut circ_edges: Vec<(f64, Edge)> = Vec::new();
    let mut u_total = 0.0_f64;

    for be in boundary_edges {
        let Some(e) = crate::as_edge(be) else { continue };
        let Ok((Some(c3), f, l)) = tool::curve_transformed(&e) else {
            continue;
        };
        let mut basis = c3.as_ref();
        while let Curve::Trimmed(tc) = basis {
            basis = tc.basis_curve().as_ref();
        }
        if matches!(basis, Curve::Circle(_)) {
            let p_mid = c3.d0((f + l) * 0.5).ok()?;
            let (_, v) = project_uv(p_mid, &world_pos);
            v_min = v_min.min(v);
            v_max = v_max.max(v);
            circ_edges.push((v, e));
            u_total += (l - f).abs();
        }
    }

    // Only trigger when we have circular boundary edges summing to ~2 full circles (4π).
    let expected_two_circles = 2.0 * tau;
    if (u_total - expected_two_circles).abs() > 1e-2 || !(v_max > v_min + lin_tol) {
        return None;
    }

    let bb = Builder;
    let v_mid = 0.5 * (v_min + v_max);
    let _ = (orig_faces, surf_tmp);

    let mut bot_verts: Vec<Vertex> = Vec::new();
    let mut top_verts: Vec<Vertex> = Vec::new();
    let mut bot_edges: Vec<Edge> = Vec::new();
    let mut top_edges: Vec<Edge> = Vec::new();
    for (v, e) in &circ_edges {
        let (va, vb) = top_exp::vertices(e, false);
        let (tv, te) = if *v < v_mid {
            (&mut bot_verts, &mut bot_edges)
        } else {
            (&mut top_verts, &mut top_edges)
        };
        te.push(e.clone());
        if !va.is_null() && !tv.iter().any(|x| x.is_same(&va)) {
            tv.push(va);
        }
        if !vb.is_null() && !tv.iter().any(|x| x.is_same(&vb)) {
            tv.push(vb);
        }
    }
    if bot_verts.is_empty() || top_verts.is_empty() {
        return None;
    }

    // Pick a (v_bot, v_top) pair that shares the same azimuth u on the cylinder so
    // the seam edge u_iso(0) passes cleanly through both vertices.
    let mut chosen: Option<(Vertex, Vertex, f64)> = None;
    for vb in &bot_verts {
        let (ub, _) = project_uv(tool::pnt(vb), &world_pos);
        for vt in &top_verts {
            let (ut, _) = project_uv(tool::pnt(vt), &world_pos);
            let mut du = (ub - ut).abs();
            if du > std::f64::consts::PI {
                du = tau - du;
            }
            if du < 1e-4 {
                chosen = Some((vb.clone(), vt.clone(), ub));
                break;
            }
        }
        if chosen.is_some() {
            break;
        }
    }

    let (v_bot, v_top, u_seam, aligned_pair) = if let Some((vb, vt, u)) = chosen {
        (vb, vt, u, true)
    } else {
        let vb = bot_verts[0].clone();
        let (ub, _) = project_uv(tool::pnt(&vb), &world_pos);
        let vt = top_verts[0].clone();
        (vb, vt, ub, false)
    };

    // Rotate world_pos around its Z axis by u_seam so the seam sits cleanly at u = 0 (and u = 2π).
    let (su, cu) = u_seam.sin_cos();
    let xd = Vec3::from_dir(world_pos.x_direction());
    let yd = Vec3::from_dir(world_pos.y_direction());
    let new_x_vec = xd.multiplied(cu).added(&yd.multiplied(su));
    let new_x_dir = Dir::from_vec(new_x_vec).ok()?;
    let aligned_pos = occt_gp::Ax3::new(*world_pos.location(), *world_pos.direction(), new_x_dir).ok()?;
    let cyl_aligned = occt_geom::CylindricalSurface::new(aligned_pos, radius).ok()?;
    let surf_arc: HSurface = Arc::new(Surface::Cylinder(cyl_aligned));
    let id_loc = Location::default();

    let nf = bb.make_face_loc(Some(surf_arc.clone()), &id_loc, tol);

    // Helper: attach an exact same-parameter pcurve on `nf` for an existing full-circle edge
    // whose start/end vertex sits at u = 0, returning its orientation along +u.
    let attach_existing_circle = |edge: &Edge, v_const: f64| -> Option<Orientation> {
        let (c3_t, f, l) = tool::curve_transformed(edge).ok()?;
        let c3 = c3_t?;
        if ((l - f).abs() - tau).abs() > 1e-2 {
            return None;
        }
        let d_mid = c3.d1(0.5 * (f + l)).ok()?;
        let (u_mid, _) = project_uv(d_mid.p, &aligned_pos);
        let s_d1 = surf_arc.d1(u_mid, v_const).ok()?;
        let goes_plus_u = d_mid.d1.dot(&s_d1.d1u) >= 0.0;
        let pcurve = if goes_plus_u {
            // At parameter t in [f, l], u(t) = t - f goes from 0 to 2π.
            Line2d::from_pnt_dir(Pnt2d::new(-f, v_const), occt_gp::Dir2d::new(1.0, 0.0).ok()?)
        } else {
            // At parameter t in [f, l], u(t) = l - t goes from 2π down to 0.
            Line2d::from_pnt_dir(Pnt2d::new(l, v_const), occt_gp::Dir2d::new(-1.0, 0.0).ok()?)
        };
        let _ = bb.update_edge_pcurve_face(edge, Some(Arc::new(Curve2d::Line(pcurve))), &nf, tol);
        let _ = bb.range_face(edge, &nf, f, l);
        Some(if goes_plus_u {
            Orientation::Forward
        } else {
            Orientation::Reversed
        })
    };

    // Bottom circular edge: reuse in place if already a single full-circle edge at u = 0.
    let (e_bot_for_wire, bot_replacement) = if bot_edges.len() == 1 {
        let ori = attach_existing_circle(&bot_edges[0], v_min)?;
        (bot_edges[0].oriented(ori), None)
    } else {
        let v_iso_bot = surf_arc.v_iso(v_min).ok()?;
        let e_bot = bb.make_edge_loc(Some(Arc::new(v_iso_bot)), &id_loc, tol);
        let _ = bb.range(&e_bot, 0.0, tau, true);
        let _ = bb.add(e_bot.as_shape(), v_bot.oriented(Orientation::Forward).as_shape());
        let _ = bb.add(e_bot.as_shape(), v_bot.oriented(Orientation::Reversed).as_shape());
        let l2d_bot = Line2d::from_pnt_dir(Pnt2d::new(0.0, v_min), occt_gp::Dir2d::new(1.0, 0.0).ok()?);
        let _ = bb.update_edge_pcurve_face(&e_bot, Some(Arc::new(Curve2d::Line(l2d_bot))), &nf, tol);
        let _ = bb.range_face(&e_bot, &nf, 0.0, tau);
        (e_bot.oriented(Orientation::Forward), Some(e_bot))
    };

    // Top circular edge: reuse in place if already a single full-circle edge aligned with v_bot.
    let (e_top_for_wire, top_replacement, v_top_final) = if top_edges.len() == 1 && aligned_pair {
        let ori_plus_u = attach_existing_circle(&top_edges[0], v_max)?;
        // On the top of the [0, 2π] x [v_min, v_max] UV rectangle, the CCW wire traverses -u.
        (top_edges[0].oriented(ori_plus_u.reverse()), None, v_top)
    } else {
        let vt_use = if aligned_pair {
            v_top
        } else {
            let p_top = surf_arc.d0(0.0, v_max).ok()?;
            bb.make_vertex(&p_top, tol)
        };
        let v_iso_top = surf_arc.v_iso(v_max).ok()?;
        let e_top = bb.make_edge_loc(Some(Arc::new(v_iso_top)), &id_loc, tol);
        let _ = bb.range(&e_top, 0.0, tau, true);
        let _ = bb.add(e_top.as_shape(), vt_use.oriented(Orientation::Forward).as_shape());
        let _ = bb.add(e_top.as_shape(), vt_use.oriented(Orientation::Reversed).as_shape());
        let l2d_top = Line2d::from_pnt_dir(Pnt2d::new(0.0, v_max), occt_gp::Dir2d::new(1.0, 0.0).ok()?);
        let _ = bb.update_edge_pcurve_face(&e_top, Some(Arc::new(Curve2d::Line(l2d_top))), &nf, tol);
        let _ = bb.range_face(&e_top, &nf, 0.0, tau);
        (e_top.oriented(Orientation::Reversed), Some(e_top), vt_use)
    };

    // Build seam edge connecting v_bot -> v_top_final with exact same-parameter u=0 and u=2π pcurves.
    let u_iso = surf_arc.u_iso(0.0).ok()?;
    let e_seam = bb.make_edge_loc(Some(Arc::new(u_iso)), &id_loc, tol);
    let _ = bb.range(&e_seam, v_min, v_max, true);
    let _ = bb.add(e_seam.as_shape(), v_bot.oriented(Orientation::Forward).as_shape());
    let _ = bb.add(e_seam.as_shape(), v_top_final.oriented(Orientation::Reversed).as_shape());
    let l2d_s0 = Line2d::from_pnt_dir(Pnt2d::new(0.0, 0.0), occt_gp::Dir2d::new(0.0, 1.0).ok()?);
    let l2d_s1 = Line2d::from_pnt_dir(Pnt2d::new(tau, 0.0), occt_gp::Dir2d::new(0.0, 1.0).ok()?);
    // Forward seam edge closes u=2π; Reversed seam edge opens u=0.
    let _ = bb.update_edge_pcurves_face(
        &e_seam,
        Some(Arc::new(Curve2d::Line(l2d_s1))),
        Some(Arc::new(Curve2d::Line(l2d_s0))),
        &nf,
        tol,
    );
    let _ = bb.range_face(&e_seam, &nf, v_min, v_max);

    let wire = bb.make_wire();
    let _ = bb.add(wire.as_shape(), e_bot_for_wire.as_shape());
    let _ = bb.add(wire.as_shape(), e_seam.oriented(Orientation::Forward).as_shape());
    let _ = bb.add(wire.as_shape(), e_top_for_wire.as_shape());
    let _ = bb.add(wire.as_shape(), e_seam.oriented(Orientation::Reversed).as_shape());
    wire.as_shape().set_closed(true);

    let _ = bb.add(nf.as_shape(), wire.as_shape());
    let face = nf.oriented(face_ori);
    Some((face, bot_edges, bot_replacement, top_edges, top_replacement))
}
