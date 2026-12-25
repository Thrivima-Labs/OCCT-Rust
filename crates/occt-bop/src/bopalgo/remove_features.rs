//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_RemoveFeatures.{hxx,cxx}`.
//!
//! Removes specified feature faces (holes, bores, countersinks, slots, notches,
//! keyways, bosses, steps, bevels, rounds/fillets, corner blends, grooves, flats,
//! etc.) from a solid or compound of solids and heals the remaining boundary by
//! extending and re-intersecting the kept support surfaces into a closed manifold
//! solid.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_brepbuilder::MakeFace;
use occt_classify::brep_class::FaceClassifier;
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::{
    Curve, CylindricalSurface, GeomSurface, HSurface, Plane, Surface,
};
use occt_gp::{Ax3, Dir, Pnt, Pnt2d, Vec3};
use occt_gprop::volume_properties;
use occt_inttools::Context;
use occt_topo::brep::tool as bt;
use occt_topo::{
    Builder as BRepBuilder, Explorer, Face, Orientation, Shape, ShapeEnum, State,
};

use crate::bopalgo::builder::Builder as BopBuilder;
use crate::bopalgo::builder_shape::BuilderShapeState;
use crate::bopalgo::builder_solid::BuilderSolid;
use crate::brepalgoapi::fuse::Fuse;
use crate::error::{BopAlertKind, BopReport};
use crate::history::History;
use crate::shape_ext::{ShapeExt, ShapeKey};

const DEFEAT_TOL: f64 = 1.0e-6;

/// Target support surface retained after removing feature faces.
#[derive(Clone)]
enum TargetSupport {
    /// Analytic surface (Plane, Cylinder, Cone, Sphere, Torus) with outward orientation sign (+1/-1).
    Analytic { surf: HSurface, orient_sign: f64 },
    /// Untouched non-analytic face (e.g. BSpline) preserved verbatim in the arrangement.
    PreservedFace { face: Face, surf: HSurface, orient_sign: f64 },
}

/// Feature removal algorithm (`BOPAlgo_RemoveFeatures`).
///
/// Removes a user-specified set of faces from a solid (or compound of solids)
/// and heals the resulting gaps by extending and re-intersecting the remaining
/// bounding surfaces.
pub struct RemoveFeatures {
    input_shape: Shape,
    faces_to_remove: Vec<Shape>,
    run_parallel: bool,
    fuzzy_value: f64,
    use_obb: bool,
    report: BopReport,
    shape_state: BuilderShapeState,
}

impl Default for RemoveFeatures {
    fn default() -> Self {
        Self::new()
    }
}

impl RemoveFeatures {
    /// Creates an empty `RemoveFeatures` algorithm instance.
    pub fn new() -> Self {
        Self {
            input_shape: Shape::default(),
            faces_to_remove: Vec::new(),
            run_parallel: occt_bopds::bopalgo::Options::get_parallel_mode(),
            fuzzy_value: 0.0,
            use_obb: false,
            report: BopReport::new(),
            shape_state: BuilderShapeState::new(),
        }
    }

    /// Clears input faces, result, history, and report.
    pub fn clear(&mut self) {
        self.input_shape = Shape::default();
        self.faces_to_remove.clear();
        self.report.clear();
        self.shape_state.clear();
    }

    /// Sets the input shape (solid or compound of solids) to defeature.
    pub fn set_shape(&mut self, shape: Shape) {
        self.input_shape = shape;
    }

    /// Returns the input shape.
    pub fn input_shape(&self) -> &Shape {
        &self.input_shape
    }

    /// Adds a face (or compound/shell of faces) to remove from the input shape.
    pub fn add_face_to_remove(&mut self, face: impl Into<Shape>) {
        self.faces_to_remove.push(face.into());
    }

    /// Adds multiple faces to remove from the input shape.
    pub fn add_faces_to_remove<I, S>(&mut self, faces: I)
    where
        I: IntoIterator<Item = S>,
        S: Into<Shape>,
    {
        for f in faces {
            self.faces_to_remove.push(f.into());
        }
    }

    /// Returns the registered shapes/faces to remove.
    pub fn faces_to_remove(&self) -> &[Shape] {
        &self.faces_to_remove
    }

    /// Enables or disables parallel execution.
    pub fn set_run_parallel(&mut self, flag: bool) {
        self.run_parallel = flag;
    }

    /// Returns whether parallel execution is enabled.
    pub fn run_parallel(&self) -> bool {
        self.run_parallel
    }

    /// Sets the additional fuzzy tolerance used during Boolean reconstruction.
    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.fuzzy_value = fuzz.max(0.0);
    }

    /// Returns the fuzzy tolerance.
    pub fn fuzzy_value(&self) -> f64 {
        self.fuzzy_value
    }

    /// Enables or disables oriented bounding boxes in Boolean intersections.
    pub fn set_use_obb(&mut self, use_obb: bool) {
        self.use_obb = use_obb;
    }

    /// Enables or disables topological history tracking (default `true`).
    pub fn set_to_fill_history(&mut self, flag: bool) {
        self.shape_state.fill_history = flag;
    }

    /// Returns whether history tracking is enabled.
    pub fn has_history(&self) -> bool {
        self.shape_state.fill_history
    }

    /// Returns the defeatured result shape.
    pub fn shape(&self) -> &Shape {
        &self.shape_state.shape
    }

    /// Returns the diagnostic report.
    pub fn report(&self) -> &BopReport {
        &self.report
    }

    /// Returns `true` if any error was recorded during `perform()`.
    pub fn has_errors(&self) -> bool {
        self.report.has_errors()
    }

    /// Returns `true` if any warning was recorded during `perform()`.
    pub fn has_warnings(&self) -> bool {
        self.report.has_warnings()
    }

    /// Returns result shapes modified from input shape `s`.
    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.shape_state.modified(s)
    }

    /// Returns result shapes generated from input shape `s`.
    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.shape_state.generated(s)
    }

    /// Returns `true` if input shape `s` was deleted.
    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.shape_state.is_deleted(s)
    }

    /// Returns `true` if any shape was modified.
    pub fn has_modified(&self) -> bool {
        self.shape_state.has_modified()
    }

    /// Returns `true` if any shape was generated.
    pub fn has_generated(&self) -> bool {
        self.shape_state.has_generated()
    }

    /// Returns `true` if any shape was deleted.
    pub fn has_deleted(&self) -> bool {
        self.shape_state.has_deleted()
    }

    /// Returns the collected topological `History`, if enabled.
    pub fn history(&self) -> Option<&History> {
        self.shape_state.history.as_ref()
    }

    /// Executes feature removal.
    pub fn perform(&mut self) {
        self.report.clear();
        self.shape_state.shape = Shape::default();
        self.shape_state.history = None;

        if self.input_shape.is_null() {
            self.report.add_error(BopAlertKind::NullInputShapes);
            return;
        }

        // Flatten all faces to remove into a deduplicated set.
        let mut remove_set: HashSet<ShapeKey> = HashSet::new();
        for s in &self.faces_to_remove {
            if s.is_null() {
                continue;
            }
            if s.shape_type() == ShapeEnum::Face {
                remove_set.insert(ShapeKey(s.clone()));
            } else {
                let mut exp = Explorer::find(s, ShapeEnum::Face);
                while exp.more() {
                    remove_set.insert(ShapeKey(exp.current().clone()));
                    exp.next();
                }
            }
        }

        if remove_set.is_empty() {
            self.shape_state.shape = self.input_shape.clone();
            if self.shape_state.fill_history {
                self.shape_state.history = Some(History::new());
            }
            return;
        }

        // Collect all solids in the input shape.
        let mut solids: Vec<Shape> = Vec::new();
        let mut seen_solids: HashSet<ShapeKey> = HashSet::new();
        let mut exp_s = Explorer::find(&self.input_shape, ShapeEnum::Solid);
        while exp_s.more() {
            let s = exp_s.current().clone();
            if seen_solids.insert(ShapeKey(s.clone())) {
                solids.push(s);
            }
            exp_s.next();
        }

        if solids.is_empty() {
            self.report.add_error(BopAlertKind::UnsupportedType);
            return;
        }

        let mut hist = if self.shape_state.fill_history {
            Some(History::new())
        } else {
            None
        };

        let mut results: Vec<Shape> = Vec::with_capacity(solids.len());
        for solid in &solids {
            let orig_faces = collect_faces(solid);
            let touches_solid = orig_faces
                .iter()
                .any(|f| remove_set.contains(&ShapeKey(f.as_shape().clone())));
            if !touches_solid {
                results.push(solid.clone());
                continue;
            }

            match self.remove_from_solid(solid, &orig_faces, &remove_set, hist.as_mut()) {
                Ok(healed) => results.push(healed),
                Err(kind) => {
                    self.report.add_error(kind);
                    return;
                }
            }
        }

        self.shape_state.shape = if self.input_shape.shape_type() == ShapeEnum::Solid
            && results.len() == 1
        {
            results.into_iter().next().unwrap()
        } else {
            let bb = BRepBuilder;
            let comp = bb.make_compound().into_shape();
            for s in &results {
                let _ = bb.add(&comp, s);
            }
            comp
        };
        self.shape_state.history = hist;
    }

    fn remove_from_solid(
        &self,
        orig_solid_raw: &Shape,
        orig_faces: &[Face],
        remove_set: &HashSet<ShapeKey>,
        mut hist: Option<&mut History>,
    ) -> Result<Shape, BopAlertKind> {
        let orig_neg = volume_properties(orig_solid_raw, false, false)
            .map(|gp| gp.mass() < 0.0)
            .unwrap_or(false);
        let solid = if orig_neg {
            orig_solid_raw.reversed()
        } else {
            orig_solid_raw.clone()
        };
        let work_faces = if orig_neg {
            collect_faces(&solid)
        } else {
            orig_faces.to_vec()
        };

        let mut bbox = BndBox::new();
        let _ = brep_bnd_lib::add(&solid, &mut bbox, false);

        let mut face_surfs: Vec<Option<(HSurface, f64)>> = Vec::with_capacity(work_faces.len());
        let mut face_edges: Vec<Vec<Shape>> = Vec::with_capacity(work_faces.len());
        let mut is_deleted: Vec<bool> = Vec::with_capacity(work_faces.len());

        for f in &work_faces {
            is_deleted.push(remove_set.contains(&ShapeKey(f.as_shape().clone())));
            let orient_sign = if f.as_shape().orientation() == Orientation::Reversed {
                -1.0
            } else {
                1.0
            };
            let surf_opt = bt::surface_transformed(f)
                .ok()
                .flatten()
                .map(|s| (canonize_surface(s), orient_sign));
            face_surfs.push(surf_opt);

            let mut es = Vec::new();
            let mut exp = Explorer::find(f.as_shape(), ShapeEnum::Edge);
            while exp.more() {
                es.push(exp.current().clone());
                exp.next();
            }
            face_edges.push(es);
        }

        // Propagate deletion across edge-adjacent split seam/sliver patches that lie on
        // the exact same coincident oriented curved surface (e.g. multi-patch torus/cylinder
        // rounds split across a periodic seam by filleting).
        loop {
            let mut changed = false;
            for i in 0..work_faces.len() {
                if !is_deleted[i] {
                    continue;
                }
                let Some((ref si, sgn_i)) = face_surfs[i] else {
                    continue;
                };
                if matches!(unwrap_surface(si.as_ref()), Surface::Plane(_)) {
                    continue;
                }
                for j in 0..work_faces.len() {
                    if is_deleted[j] {
                        continue;
                    }
                    let Some((ref sj, sgn_j)) = face_surfs[j] else {
                        continue;
                    };
                    if !surfaces_coincident(si.as_ref(), sgn_i, sj.as_ref(), sgn_j) {
                        continue;
                    }
                    let shares_edge = face_edges[i]
                        .iter()
                        .any(|ei| face_edges[j].iter().any(|ej| ei.is_same(ej)));
                    if shares_edge {
                        is_deleted[j] = true;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }

        // Deduplicate kept support surfaces.
        let mut targets: Vec<TargetSupport> = Vec::new();
        for (fi, f) in work_faces.iter().enumerate() {
            if is_deleted[fi] {
                continue;
            }
            let Some((surf, orient_sign)) = face_surfs[fi].clone() else {
                continue;
            };
            if is_analytic_surface(surf.as_ref()) {
                let already = targets.iter().any(|t| match t {
                    TargetSupport::Analytic {
                        surf: es,
                        orient_sign: esign,
                    } => surfaces_coincident(es.as_ref(), *esign, surf.as_ref(), orient_sign),
                    TargetSupport::PreservedFace { .. } => false,
                });
                if !already {
                    targets.push(TargetSupport::Analytic { surf, orient_sign });
                }
            } else {
                targets.push(TargetSupport::PreservedFace {
                    face: f.clone(),
                    surf,
                    orient_sign,
                });
            }
        }

        if targets.is_empty() {
            return Err(BopAlertKind::BuilderFailed);
        }

        // Special case: a single closed sphere remaining (e.g. removing a flat cut from a ball).
        if targets.len() == 1 {
            if let TargetSupport::Analytic { ref surf, .. } = targets[0] {
                if let Surface::Sphere(_) = unwrap_surface(surf.as_ref()) {
                    let result = build_closed_sphere_solid(surf, DEFEAT_TOL)
                        .ok_or(BopAlertKind::BuilderFailed)?;
                    let result = if orig_neg { result.reversed() } else { result };
                    if let Some(ref mut h) = hist {
                        record_history(h, orig_solid_raw, orig_faces, &is_deleted, &face_surfs, &result);
                    }
                    return Ok(result);
                }
            }
        }

        // Build enlarged support faces and split them via General Fuse.
        let mut gf = BopBuilder::new();
        gf.set_run_parallel(self.run_parallel);
        gf.set_fuzzy_value(self.fuzzy_value);
        gf.set_use_obb(self.use_obb);

        for target in &targets {
            match target {
                TargetSupport::Analytic { surf, .. } => {
                    let ef = make_enlarged_face(surf, &bbox, DEFEAT_TOL)
                        .ok_or(BopAlertKind::BuilderFailed)?;
                    gf.add_argument(ef.as_shape().clone());
                }
                TargetSupport::PreservedFace { face, .. } => {
                    gf.add_argument(face.as_shape().clone());
                }
            }
        }

        // One support left (all kept faces lie on one torus, say): there is nothing to intersect
        // it with, and the General Fuse refuses a single argument (TooFewArguments, as OCCT's
        // does). Its enlarged face is the whole arrangement; the cell builder closes it or not.
        let arrangement = if targets.len() == 1 {
            gf.arguments()
                .first()
                .cloned()
                .ok_or(BopAlertKind::BuilderFailed)?
        } else {
            gf.perform();
            if gf.has_errors() || gf.shape().is_null() {
                return Err(BopAlertKind::IntersectionFailed);
            }
            gf.shape().clone()
        };

        let mut split_faces: Vec<Shape> = Vec::new();
        let mut exp = Explorer::find(&arrangement, ShapeEnum::Face);
        while exp.more() {
            split_faces.push(exp.current().clone());
            exp.next();
        }
        if split_faces.is_empty() {
            return Err(BopAlertKind::BuilderFailed);
        }

        let healed = self.select_and_fuse_cells(&solid, split_faces, &targets)?;
        let result = if orig_neg { healed.reversed() } else { healed };

        if let Some(ref mut h) = hist {
            record_history(h, orig_solid_raw, orig_faces, &is_deleted, &face_surfs, &result);
        }
        Ok(result)
    }

    fn select_and_fuse_cells(
        &self,
        orig_solid: &Shape,
        split_faces: Vec<Shape>,
        targets: &[TargetSupport],
    ) -> Result<Shape, BopAlertKind> {
        let mut oriented_faces: Vec<Shape> = Vec::with_capacity(split_faces.len() * 2);
        for f in split_faces {
            oriented_faces.push(f.oriented_shape(Orientation::Forward));
            oriented_faces.push(f.oriented_shape(Orientation::Reversed));
        }

        let mut bs = BuilderSolid::new();
        bs.set_shapes(oriented_faces);
        bs.set_avoid_internal_shapes(true);
        bs.set_run_parallel(self.run_parallel);
        bs.perform();
        if bs.has_errors() || bs.areas().is_empty() {
            return Err(BopAlertKind::SolidBuilderFailed);
        }

        let mut orig_clf =
            SolidClassifier::new(orig_solid).map_err(|_| BopAlertKind::BuilderFailed)?;
        let mut ctx = Context::new();
        let mut kept_cells: Vec<Shape> = Vec::new();

        for cell in bs.areas() {
            let Ok(gp) = volume_properties(cell, false, false) else {
                continue;
            };
            // Negative-volume areas are unbounded exterior complement shells, not finite cells.
            if gp.mass() <= 1.0e-9 {
                continue;
            }
            let mut cbb = BndBox::new();
            let _ = brep_bnd_lib::add(cell, &mut cbb, false);
            let cell_diag = cbb
                .get()
                .map(|(x0, y0, z0, x1, y1, z1)| {
                    ((x1 - x0).powi(2) + (y1 - y0).powi(2) + (z1 - z0).powi(2)).sqrt()
                })
                .unwrap_or(1.0);
            let Ok(mut cell_clf) = SolidClassifier::new(cell) else {
                continue;
            };

            let mut accept = true;
            for cf in collect_faces(cell) {
                let samples = cell_face_interior_samples(&mut cell_clf, cell_diag, &cf, &mut ctx);
                let Some((q, n_cf)) = samples.first().copied() else {
                    continue;
                };

                let mut best_match: Option<(f64, f64)> = None; // (|sd|, dot)
                for target in targets {
                    match target {
                        TargetSupport::Analytic { surf, orient_sign } => {
                            if let Some((sd, n_t)) =
                                surface_dist_and_normal(surf.as_ref(), *orient_sign, q)
                            {
                                let dot = n_cf.dot(&n_t);
                                if sd.abs() < 1.0e-2 && dot.abs() > 0.95 {
                                    if best_match.is_none_or(|b| sd.abs() < b.0) {
                                        best_match = Some((sd.abs(), dot));
                                    }
                                }
                            }
                        }
                        TargetSupport::PreservedFace {
                            surf, orient_sign, ..
                        } => {
                            if let Some(cf_surf) = bt::surface_transformed(&cf).ok().flatten() {
                                if Arc::ptr_eq(&cf_surf, surf) {
                                    let cf_sign =
                                        if cf.as_shape().orientation() == Orientation::Reversed {
                                            -1.0
                                        } else {
                                            1.0
                                        };
                                    let dot = cf_sign * orient_sign;
                                    best_match = Some((0.0, dot));
                                }
                            }
                        }
                    }
                }

                if let Some((_, dot)) = best_match {
                    if dot < 0.0 {
                        // Cell lies on the air side of this target surface: allowed ONLY
                        // if this face is an internal partition strictly inside the original solid.
                        let primary_in = orig_clf.perform(&q, 1.0e-4).is_ok()
                            && orig_clf.state() == State::In;
                        if !primary_in {
                            accept = false;
                            break;
                        }
                        // Also guard against a single sample landing inside a concave fillet
                        // when the face extends into exterior air.
                        let any_out = samples[1..].iter().any(|&(sq, _)| {
                            orig_clf.perform(&sq, 1.0e-4).is_ok()
                                && orig_clf.state() == State::Out
                        });
                        if any_out {
                            accept = false;
                            break;
                        }
                    }
                }
            }

            if accept {
                kept_cells.push(cell.clone());
            }
        }

        if kept_cells.is_empty() {
            return Err(BopAlertKind::BuilderFailed);
        }

        let mut combined = kept_cells.remove(0);
        for c in kept_cells {
            let mut fuse_op = Fuse::empty();
            fuse_op.inner_mut().set_arguments(vec![combined]);
            fuse_op.inner_mut().set_tools(vec![c]);
            fuse_op.inner_mut().set_run_parallel(self.run_parallel);
            fuse_op.inner_mut().set_fuzzy_value(self.fuzzy_value);
            fuse_op.inner_mut().set_use_obb(self.use_obb);
            fuse_op.build();
            if !fuse_op.is_done() || fuse_op.shape().is_null() {
                return Err(BopAlertKind::BuilderFailed);
            }
            // Unwrap single solid from Fuse compound if possible.
            combined = unwrap_single_solid(fuse_op.shape());
        }

        let combined = ensure_positive_solid(combined);
        // Validate non-zero positive volume and closed shell topology.
        let vol = volume_properties(&combined, false, false)
            .map(|gp| gp.mass())
            .unwrap_or(0.0);
        if !(vol > 1.0e-12) {
            return Err(BopAlertKind::BuilderFailed);
        }
        Ok(combined)
    }
}

fn unwrap_single_solid(shape: &Shape) -> Shape {
    if shape.shape_type() == ShapeEnum::Solid {
        return shape.clone();
    }
    let mut solids = Vec::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Solid);
    while exp.more() {
        solids.push(exp.current().clone());
        exp.next();
    }
    if solids.len() == 1 {
        solids.into_iter().next().unwrap()
    } else {
        shape.clone()
    }
}

fn collect_faces(shape: &Shape) -> Vec<Face> {
    let mut out = Vec::new();
    let mut seen: HashSet<ShapeKey> = HashSet::new();
    let mut exp = Explorer::find(shape, ShapeEnum::Face);
    while exp.more() {
        let s = exp.current().clone();
        if seen.insert(ShapeKey(s.clone())) {
            if let Some(f) = s.as_face() {
                out.push(f);
            }
        }
        exp.next();
    }
    out
}

fn ensure_positive_solid(shape: Shape) -> Shape {
    if let Ok(gp) = volume_properties(&shape, false, false) {
        if gp.mass() < 0.0 {
            return shape.reversed();
        }
    }
    shape
}

fn unwrap_surface(surf: &Surface) -> &Surface {
    match surf {
        Surface::RectangularTrimmed(rt) => unwrap_surface(rt.basis_surface().as_ref()),
        other => other,
    }
}

fn canonize_surface(surf: HSurface) -> HSurface {
    match unwrap_surface(surf.as_ref()) {
        Surface::LinearExtrusion(les) => {
            let mut basis = les.basis_curve().as_ref();
            while let Curve::Trimmed(tc) = basis {
                basis = tc.basis_curve().as_ref();
            }
            let dir = *les.direction();
            match basis {
                Curve::Circle(circ) => {
                    if circ.position().direction().is_parallel(&dir, 1.0e-7) {
                        let ax = Ax3::from_pnt_dir(*circ.location(), dir);
                        if let Ok(cyl) = CylindricalSurface::new(ax, circ.radius()) {
                            return Arc::new(Surface::Cylinder(cyl));
                        }
                    }
                }
                Curve::Line(line) => {
                    let b_dir = *line.position().direction();
                    let n_vec = Vec3::from_dir(&b_dir).crossed(&Vec3::from_dir(&dir));
                    if let Ok(n_dir) = Dir::from_vec(n_vec) {
                        let ax = Ax3::from_pnt_dir(*line.position().location(), n_dir);
                        return Arc::new(Surface::Plane(Plane::new(ax)));
                    }
                }
                _ => {}
            }
            surf
        }
        Surface::Revolution(rs) => {
            let mut basis = rs.basis_curve().as_ref();
            while let Curve::Trimmed(tc) = basis {
                basis = tc.basis_curve().as_ref();
            }
            if let Curve::Line(line) = basis {
                let dir = *rs.axis().direction();
                let b_dir = *line.position().direction();
                if b_dir.is_parallel(&dir, 1.0e-7) {
                    let loc = *rs.axis().location();
                    let r = line.lin().distance(&loc);
                    if r > 1.0e-9 {
                        let ax = Ax3::from_pnt_dir(loc, dir);
                        if let Ok(cyl) = CylindricalSurface::new(ax, r) {
                            return Arc::new(Surface::Cylinder(cyl));
                        }
                    }
                }
            }
            surf
        }
        _ => surf,
    }
}

fn is_analytic_surface(surf: &Surface) -> bool {
    matches!(
        unwrap_surface(surf),
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
    )
}

fn build_closed_sphere_solid(surf: &HSurface, tol: f64) -> Option<Shape> {
    let face = MakeFace::surface_bounds(surf, 0.0, TAU, -FRAC_PI_2, FRAC_PI_2, tol)
        .ok()?
        .face_result()
        .ok()?
        .clone();
    let bb = BRepBuilder;
    let shell = bb.make_shell().into_shape();
    let _ = bb.add(&shell, face.as_shape());
    shell.set_closed(true);
    let solid = bb.make_solid().into_shape();
    let _ = bb.add(&solid, &shell);
    Some(ensure_positive_solid(solid))
}

fn surface_dist_and_normal(surf: &Surface, orient_sign: f64, p: Pnt) -> Option<(f64, Vec3)> {
    match unwrap_surface(surf) {
        Surface::Plane(pl) => {
            let ax = pl.position();
            let n = Vec3::from_dir(ax.x_direction())
                .crossed(&Vec3::from_dir(ax.y_direction()))
                .multiplied(orient_sign);
            let sd = Vec3::from_points(ax.location(), &p).dot(&n);
            Some((sd, n))
        }
        Surface::Cylinder(cyl) => {
            let ax = cyl.position();
            let z_dir = Vec3::from_dir(ax.direction());
            let v = Vec3::from_points(ax.location(), &p);
            let rad = v.subtracted(&z_dir.multiplied(v.dot(&z_dir)));
            let r = rad.magnitude();
            if r < 1.0e-12 {
                return None;
            }
            let e_r = rad.multiplied(1.0 / r);
            let sgn = orient_sign * if ax.direct() { 1.0 } else { -1.0 };
            Some(((r - cyl.radius()) * sgn, e_r.multiplied(sgn)))
        }
        Surface::Cone(cone) => {
            let ax = cone.position();
            let z_dir = Vec3::from_dir(ax.direction());
            let v = Vec3::from_points(ax.location(), &p);
            let z = v.dot(&z_dir);
            let rad = v.subtracted(&z_dir.multiplied(z));
            let r = rad.magnitude();
            if r < 1.0e-12 {
                return None;
            }
            let e_r = rad.multiplied(1.0 / r);
            let a = cone.semi_angle();
            let sgn = orient_sign * if ax.direct() { 1.0 } else { -1.0 };
            let n = e_r
                .multiplied(a.cos())
                .subtracted(&z_dir.multiplied(a.sin()))
                .multiplied(sgn);
            let sd = ((r - cone.ref_radius()) * a.cos() - z * a.sin()) * sgn;
            Some((sd, n))
        }
        Surface::Sphere(sph) => {
            let ax = sph.position();
            let v = Vec3::from_points(ax.location(), &p);
            let r = v.magnitude();
            if r < 1.0e-12 {
                return None;
            }
            let e_r = v.multiplied(1.0 / r);
            let sgn = orient_sign * if ax.direct() { 1.0 } else { -1.0 };
            Some(((r - sph.radius()) * sgn, e_r.multiplied(sgn)))
        }
        Surface::Torus(tor) => {
            let ax = tor.position();
            let z_dir = Vec3::from_dir(ax.direction());
            let v = Vec3::from_points(ax.location(), &p);
            let z = v.dot(&z_dir);
            let rad = v.subtracted(&z_dir.multiplied(z));
            let r = rad.magnitude();
            if r < 1.0e-12 {
                return None;
            }
            let e_r = rad.multiplied(1.0 / r);
            let tube = e_r
                .multiplied(r - tor.major_radius())
                .added(&z_dir.multiplied(z));
            let tr = tube.magnitude();
            if tr < 1.0e-12 {
                return None;
            }
            let e_t = tube.multiplied(1.0 / tr);
            let sgn = orient_sign * if ax.direct() { 1.0 } else { -1.0 };
            Some(((tr - tor.minor_radius()) * sgn, e_t.multiplied(sgn)))
        }
        _ => None,
    }
}

fn surfaces_coincident(a: &Surface, sa: f64, b: &Surface, sb: f64) -> bool {
    match (unwrap_surface(a), unwrap_surface(b)) {
        (Surface::Plane(p1), Surface::Plane(p2)) => {
            let n1 = Vec3::from_dir(p1.position().x_direction())
                .crossed(&Vec3::from_dir(p1.position().y_direction()))
                .multiplied(sa);
            let n2 = Vec3::from_dir(p2.position().x_direction())
                .crossed(&Vec3::from_dir(p2.position().y_direction()))
                .multiplied(sb);
            n1.dot(&n2) > 1.0 - 1.0e-6
                && Vec3::from_points(p1.location(), p2.location())
                    .dot(&n1)
                    .abs()
                    < 1.0e-5
        }
        (Surface::Cylinder(c1), Surface::Cylinder(c2)) => {
            let d1 = Vec3::from_dir(c1.position().direction());
            let d2 = Vec3::from_dir(c2.position().direction());
            let s1 = sa * if c1.position().direct() { 1.0 } else { -1.0 };
            let s2 = sb * if c2.position().direct() { 1.0 } else { -1.0 };
            if (c1.radius() - c2.radius()).abs() > 1.0e-5 || (s1 - s2).abs() > 1.0e-5 {
                return false;
            }
            if d1.dot(&d2).abs() < 1.0 - 1.0e-6 {
                return false;
            }
            let dv = Vec3::from_points(c1.location(), c2.location());
            dv.subtracted(&d1.multiplied(dv.dot(&d1))).magnitude() < 1.0e-5
        }
        (Surface::Cone(c1), Surface::Cone(c2)) => {
            let a1 = c1.semi_angle();
            let a2 = c2.semi_angle();
            if (a1.abs() - a2.abs()).abs() > 1.0e-5 || a1.sin().abs() < 1.0e-9 {
                return false;
            }
            let d1 = Vec3::from_dir(c1.position().direction());
            let d2 = Vec3::from_dir(c2.position().direction());
            let apex1 = c1
                .location()
                .translated(&d1.multiplied(-c1.ref_radius() / a1.tan()));
            let apex2 = c2
                .location()
                .translated(&d2.multiplied(-c2.ref_radius() / a2.tan()));
            let exp1 = if a1 >= 0.0 { d1 } else { d1.multiplied(-1.0) };
            let exp2 = if a2 >= 0.0 { d2 } else { d2.multiplied(-1.0) };
            let s1 = sa * if c1.position().direct() { 1.0 } else { -1.0 };
            let s2 = sb * if c2.position().direct() { 1.0 } else { -1.0 };
            apex1.distance(&apex2) < 1.0e-4
                && exp1.dot(&exp2) > 1.0 - 1.0e-6
                && (s1 - s2).abs() < 1.0e-5
        }
        (Surface::Sphere(s1), Surface::Sphere(s2)) => {
            let sg1 = sa * if s1.position().direct() { 1.0 } else { -1.0 };
            let sg2 = sb * if s2.position().direct() { 1.0 } else { -1.0 };
            s1.location().distance(s2.location()) < 1.0e-5
                && (s1.radius() - s2.radius()).abs() < 1.0e-5
                && (sg1 - sg2).abs() < 1.0e-5
        }
        (Surface::Torus(t1), Surface::Torus(t2)) => {
            let d1 = Vec3::from_dir(t1.position().direction());
            let d2 = Vec3::from_dir(t2.position().direction());
            let sg1 = sa * if t1.position().direct() { 1.0 } else { -1.0 };
            let sg2 = sb * if t2.position().direct() { 1.0 } else { -1.0 };
            t1.location().distance(t2.location()) < 1.0e-5
                && d1.dot(&d2).abs() > 1.0 - 1.0e-6
                && (t1.major_radius() - t2.major_radius()).abs() < 1.0e-5
                && (t1.minor_radius() - t2.minor_radius()).abs() < 1.0e-5
                && (sg1 - sg2).abs() < 1.0e-5
        }
        _ => false,
    }
}

fn make_enlarged_face(surf: &HSurface, bbox: &BndBox, tol: f64) -> Option<Face> {
    let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().ok()?;
    let diag = ((xmax - xmin).powi(2) + (ymax - ymin).powi(2) + (zmax - zmin).powi(2)).sqrt();
    let span = diag + 10.0;
    let center = Pnt::new(
        0.5 * (xmin + xmax),
        0.5 * (ymin + ymax),
        0.5 * (zmin + zmax),
    );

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
            let a = cone.semi_angle();
            let v = Vec3::from_points(ax.location(), &center);
            let vc = v.dot(&Vec3::from_dir(ax.direction())) / a.cos();
            let mut v0 = vc - span;
            let mut v1 = vc + span;
            if a.sin().abs() > 1.0e-9 {
                let v_apex = -cone.ref_radius() / a.sin();
                if a.sin() > 0.0 {
                    v0 = v0.max(v_apex);
                } else {
                    v1 = v1.min(v_apex);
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

fn cell_face_interior_samples(
    cell_clf: &mut SolidClassifier,
    cell_diag: f64,
    f: &Face,
    ctx: &mut Context,
) -> Vec<(Pnt, Vec3)> {
    let mut out = Vec::new();
    let Some(surf) = bt::surface_transformed(f).ok().flatten() else {
        return out;
    };
    let Ok((u1, u2, v1, v2)) = ctx.uv_bounds(f) else {
        return out;
    };
    if !u1.is_finite() || !u2.is_finite() || !v1.is_finite() || !v2.is_finite() {
        return out;
    }

    let mut fc = FaceClassifier::new();
    let mut uvs: Vec<(f64, f64)> = Vec::new();
    let um = 0.5 * (u1 + u2);
    let vm = 0.5 * (v1 + v2);
    if fc.perform(f, &Pnt2d::new(um, vm), 1.0e-5, false, 1.0e-5).is_ok()
        && fc.state() == State::In
    {
        uvs.push((um, vm));
    }

    // Also sample a light interior grid (up to 4 extra well-spaced points) so concave-fillet
    // air cells cannot slip past a single-point test.
    'grid: for &(fi, fj) in &[
        (2.0, 2.0),
        (6.0, 2.0),
        (2.0, 6.0),
        (6.0, 6.0),
        (4.0, 2.0),
        (4.0, 6.0),
        (2.0, 4.0),
        (6.0, 4.0),
    ] {
        let u = u1 + (u2 - u1) * fi / 8.0;
        let v = v1 + (v2 - v1) * fj / 8.0;
        if fc.perform(f, &Pnt2d::new(u, v), 1.0e-5, false, 1.0e-5).is_ok()
            && fc.state() == State::In
        {
            uvs.push((u, v));
            if uvs.len() >= 5 {
                break 'grid;
            }
        }
    }

    if uvs.is_empty() {
        // Finer search when face is thin/curved and coarse points missed.
        'fine: for i in 1..=7 {
            let u = u1 + (u2 - u1) * (i as f64) / 8.0;
            for j in 1..=7 {
                let v = v1 + (v2 - v1) * (j as f64) / 8.0;
                if fc.perform(f, &Pnt2d::new(u, v), 1.0e-5, false, 1.0e-5).is_ok()
                    && fc.state() == State::In
                {
                    uvs.push((u, v));
                    break 'fine;
                }
            }
        }
    }
    if uvs.is_empty() {
        uvs.push((um, vm));
    }

    let eps = (cell_diag * 2.0e-3).clamp(1.0e-4, 0.05);
    for (u, v) in uvs {
        let Ok(d1) = surf.d1(u, v) else {
            continue;
        };
        let mut n = d1.d1u.crossed(&d1.d1v);
        if n.normalize().is_err() {
            continue;
        }
        if f.as_shape().orientation() == Orientation::Reversed {
            n.reverse();
        }
        let p_out = d1.p.translated(&n.multiplied(eps));
        let p_in = d1.p.translated(&n.multiplied(-eps));
        if cell_clf.perform(&p_out, 1.0e-5).is_ok()
            && cell_clf.state() == State::In
            && cell_clf.perform(&p_in, 1.0e-5).is_ok()
            && cell_clf.state() == State::Out
        {
            n.reverse();
        }
        out.push((d1.p, n));
    }
    out
}

fn record_history(
    hist: &mut History,
    orig_solid: &Shape,
    orig_faces: &[Face],
    is_deleted: &[bool],
    orig_surfs: &[Option<(HSurface, f64)>],
    result_solid: &Shape,
) {
    hist.add_modified(orig_solid, result_solid);
    let res_faces = collect_faces(result_solid);
    let res_surfs: Vec<Option<(HSurface, f64)>> = res_faces
        .iter()
        .map(|rf| {
            let sgn = if rf.as_shape().orientation() == Orientation::Reversed {
                -1.0
            } else {
                1.0
            };
            bt::surface_transformed(rf)
                .ok()
                .flatten()
                .map(|s| (canonize_surface(s), sgn))
        })
        .collect();

    for (i, orig_f) in orig_faces.iter().enumerate() {
        if is_deleted[i] {
            hist.remove(orig_f.as_shape());
            continue;
        }
        let Some((ref os, osgn)) = orig_surfs[i] else {
            continue;
        };
        let mut matched = false;
        for (j, rf) in res_faces.iter().enumerate() {
            let Some((ref rs, rsgn)) = res_surfs[j] else {
                continue;
            };
            let same = Arc::ptr_eq(os, rs) && (osgn - rsgn).abs() < 1.0e-5
                || surfaces_coincident(os.as_ref(), osgn, rs.as_ref(), rsgn);
            if same {
                if !rf.as_shape().is_same(orig_f.as_shape()) {
                    hist.add_modified(orig_f.as_shape(), rf.as_shape());
                }
                matched = true;
            }
        }
        if !matched {
            hist.remove(orig_f.as_shape());
        }
    }
}
