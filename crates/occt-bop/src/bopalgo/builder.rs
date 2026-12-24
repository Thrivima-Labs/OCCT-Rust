//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_Builder.{hxx,cxx}`
//! and `BOPAlgo_Builder_{1,2,3,4}.cxx`.
//!
//! General Fuse algorithm — base of `BOPAlgo_BOP`, `BOPAlgo_Section`,
//! `BOPAlgo_Splitter`, and `BOPAlgo_CellsBuilder`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};

use occt_bnd::BndBox;
use occt_bopds::boptools::parallel::is_simple_face;
use occt_bopds::boptools::{AlgoTools2D, AlgoTools3D};
use occt_bopds::{GlueEnum, PaveFiller, DS};
use occt_geom::GeomSurface;
use occt_inttools::Context;
use occt_topo::brep::tool as brep_tool;
use occt_topo::{Builder as BRepBuilder, Explorer, Face, Orientation, Shape, ShapeEnum, State};

use crate::bopalgo::builder_face::BuilderFace;
use crate::bopalgo::builder_shape::BuilderShapeState;
use crate::bopalgo::builder_solid::BuilderSolid;
use crate::bopalgo::operation::Operation;
use crate::error::{BopAlertKind, BopReport};
use crate::history::History;
use crate::shape_ext::{
    map_all_shapes, IndexedDataMap, IndexedSet, LocalShapeSet as ShapeSet, OrientedShapeKey,
    ShapeExt, ShapeKey,
};
use crate::tools;

/// Wrapper for `LocalShapeSet` implementing `Eq` + `Hash`.
#[derive(Clone)]
struct ShapeSetKey(ShapeSet);

impl PartialEq for ShapeSetKey {
    fn eq(&self, other: &Self) -> bool {
        self.0 == other.0
    }
}
impl Eq for ShapeSetKey {}
impl std::hash::Hash for ShapeSetKey {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.0.hash(state);
    }
}

/// General Fuse builder (`BOPAlgo_Builder`).
pub struct Builder {
    pub(crate) report: BopReport,
    pub(crate) run_parallel: bool,
    pub(crate) fuzzy_value: f64,
    pub(crate) use_obb: bool,
    pub(crate) shape_state: BuilderShapeState,
    pub(crate) arguments: Vec<Shape>,
    pub(crate) map_fence: HashSet<ShapeKey>,
    pub(crate) pave_filler: Option<PaveFiller>,
    pub(crate) context: Context,
    pub(crate) images: HashMap<ShapeKey, Vec<Shape>>,
    pub(crate) shapes_sd: HashMap<ShapeKey, Shape>,
    pub(crate) origins: HashMap<ShapeKey, Vec<Shape>>,
    pub(crate) in_parts: HashMap<ShapeKey, Vec<Shape>>,
    pub(crate) non_destructive: bool,
    pub(crate) glue: GlueEnum,
    pub(crate) check_inverted: bool,
    /// BRepFeat_Builder's overrides of Prepare and FillIn3DParts are on (see `feat_builder`).
    pub(crate) feat_mode: bool,
    /// BRepFeat_Builder's myRemoved: dropped from the solids' IN parts in `feat_mode`.
    pub(crate) feat_removed: HashSet<ShapeKey>,
}

impl Default for Builder {
    fn default() -> Self {
        Self::new()
    }
}

impl Builder {
    pub fn new() -> Self {
        Self {
            report: BopReport::new(),
            run_parallel: occt_bopds::bopalgo::Options::get_parallel_mode(),
            fuzzy_value: 0.0,
            use_obb: false,
            shape_state: BuilderShapeState::new(),
            arguments: Vec::new(),
            map_fence: HashSet::new(),
            pave_filler: None,
            context: Context::new(),
            images: HashMap::new(),
            shapes_sd: HashMap::new(),
            origins: HashMap::new(),
            in_parts: HashMap::new(),
            non_destructive: false,
            glue: GlueEnum::Off,
            check_inverted: true,
            feat_mode: false,
            feat_removed: HashSet::new(),
        }
    }

    pub fn clear(&mut self) {
        self.report.clear();
        self.shape_state.clear();
        self.arguments.clear();
        self.map_fence.clear();
        self.images.clear();
        self.shapes_sd.clear();
        self.origins.clear();
        self.in_parts.clear();
        self.feat_removed.clear();
        self.pave_filler = None;
    }

    pub fn add_argument(&mut self, shape: Shape) {
        if self.map_fence.insert(ShapeKey(shape.clone())) {
            self.arguments.push(shape);
        }
    }

    pub fn set_arguments(&mut self, shapes: Vec<Shape>) {
        self.arguments.clear();
        self.map_fence.clear();
        for s in shapes {
            self.add_argument(s);
        }
    }

    pub fn arguments(&self) -> &[Shape] {
        &self.arguments
    }

    pub fn set_non_destructive(&mut self, flag: bool) {
        self.non_destructive = flag;
    }

    pub fn non_destructive(&self) -> bool {
        self.non_destructive
    }

    pub fn set_glue(&mut self, glue: GlueEnum) {
        self.glue = glue;
    }

    pub fn glue(&self) -> GlueEnum {
        self.glue
    }

    pub fn set_check_inverted(&mut self, check: bool) {
        self.check_inverted = check;
    }

    pub fn check_inverted(&self) -> bool {
        self.check_inverted
    }

    pub fn set_run_parallel(&mut self, flag: bool) {
        self.run_parallel = flag;
    }

    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.fuzzy_value = fuzz.max(0.0);
    }

    pub fn fuzzy_value(&self) -> f64 {
        self.fuzzy_value
    }

    pub fn set_use_obb(&mut self, use_obb: bool) {
        self.use_obb = use_obb;
    }

    pub fn set_to_fill_history(&mut self, flag: bool) {
        self.shape_state.fill_history = flag;
    }

    pub fn has_history(&self) -> bool {
        self.shape_state.fill_history
    }

    pub fn shape(&self) -> &Shape {
        &self.shape_state.shape
    }

    pub fn report(&self) -> &BopReport {
        &self.report
    }

    pub fn has_errors(&self) -> bool {
        self.report.has_errors()
    }

    pub fn has_warnings(&self) -> bool {
        self.report.has_warnings()
    }

    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.shape_state.modified(s)
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.shape_state.generated(s)
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.shape_state.is_deleted(s)
    }

    pub fn has_modified(&self) -> bool {
        self.shape_state.has_modified()
    }

    pub fn has_generated(&self) -> bool {
        self.shape_state.has_generated()
    }

    pub fn has_deleted(&self) -> bool {
        self.shape_state.has_deleted()
    }

    pub fn history(&mut self) -> Option<&History> {
        self.shape_state.history()
    }

    pub fn images(&self) -> &HashMap<ShapeKey, Vec<Shape>> {
        &self.images
    }

    pub fn origins(&self) -> &HashMap<ShapeKey, Vec<Shape>> {
        &self.origins
    }

    pub fn shapes_sd(&self) -> &HashMap<ShapeKey, Shape> {
        &self.shapes_sd
    }

    pub fn ds(&self) -> Option<&DS> {
        self.pave_filler.as_ref().map(PaveFiller::ds)
    }

    pub fn ds_mut(&mut self) -> Option<&mut DS> {
        self.pave_filler.as_mut().map(PaveFiller::ds_mut)
    }

    pub fn pave_filler(&self) -> Option<&PaveFiller> {
        self.pave_filler.as_ref()
    }

    pub fn perform(&mut self) {
        self.report.clear();
        let mut pf = PaveFiller::new();
        pf.set_arguments(self.arguments.clone());
        pf.set_run_parallel(self.run_parallel);
        pf.set_fuzzy_value(self.fuzzy_value);
        pf.set_non_destructive(self.non_destructive);
        pf.set_glue(self.glue);
        pf.set_use_obb(self.use_obb);
        pf.perform();
        self.perform_with_filler(pf);
    }

    pub fn perform_with_filler(&mut self, pf: PaveFiller) {
        self.report.clear();
        self.non_destructive = pf.non_destructive();
        self.fuzzy_value = pf.fuzzy_value();
        self.glue = pf.glue();
        self.pave_filler = Some(pf);
        self.perform_internal_1();
    }

    pub(crate) fn check_data(&mut self) {
        if self.arguments.len() < 2 {
            self.report.add_error(BopAlertKind::TooFewArguments);
            return;
        }
        self.check_filler();
    }

    pub(crate) fn check_filler(&mut self) {
        let Some(ref pf) = self.pave_filler else {
            self.report.add_error(BopAlertKind::NoFiller);
            return;
        };
        if pf.has_errors() {
            // Merge errors from PaveFiller's DS/report.
            self.report.add_error(BopAlertKind::IntersectionFailed);
        }
    }

    pub(crate) fn prepare(&mut self) {
        if self.feat_mode {
            // BRepFeat_Builder::Prepare (FillRemoved finds nothing to remove before the images are filled)
            self.report.clear();
        }
        let bb = BRepBuilder;
        self.shape_state.shape = bb.make_compound().into_shape();
    }

    pub(crate) fn perform_internal_1(&mut self) {
        self.check_data();
        if self.has_errors() {
            return;
        }
        self.prepare();
        if self.has_errors() {
            return;
        }

        // Sync context with filler's properties? We keep our own Context cache cleanly.
        self.context = Context::new();

        self.fill_images_vertices();
        if self.has_errors() {
            return;
        }
        self.build_result(ShapeEnum::Vertex);

        self.fill_images_edges();
        if self.has_errors() {
            return;
        }
        self.build_result(ShapeEnum::Edge);

        self.fill_images_containers(ShapeEnum::Wire);
        if self.has_errors() {
            return;
        }
        self.build_result(ShapeEnum::Wire);

        self.fill_images_faces();
        if self.has_errors() {
            return;
        }
        self.build_result(ShapeEnum::Face);

        self.fill_images_containers(ShapeEnum::Shell);
        if self.has_errors() {
            return;
        }
        self.build_result(ShapeEnum::Shell);

        self.fill_images_solids();
        if self.has_errors() {
            return;
        }
        self.build_result(ShapeEnum::Solid);

        self.fill_images_containers(ShapeEnum::CompSolid);
        if self.has_errors() {
            return;
        }
        self.build_result(ShapeEnum::CompSolid);

        self.fill_images_compounds();
        if self.has_errors() {
            return;
        }
        self.build_result(ShapeEnum::Compound);

        self.prepare_history();
        if self.has_errors() {
            return;
        }
        self.post_treat();
    }

    // -----------------------------------------------------------------------
    // BOPAlgo_Builder_1.cxx
    // -----------------------------------------------------------------------

    pub(crate) fn fill_images_vertices(&mut self) {
        let Some(ref pf) = self.pave_filler else {
            return;
        };
        let ds = pf.ds();
        let pairs: Vec<(i32, i32)> = ds.shapes_sd_ref().iter().map(|(&k, &v)| (k, v)).collect();
        for (n_v, n_vsd) in pairs {
            let av = ds.shape(n_v).clone();
            let av_sd = ds.shape(n_vsd).clone();
            self.images
                .insert(ShapeKey(av.clone()), vec![av_sd.clone()]);
            self.shapes_sd.insert(ShapeKey(av.clone()), av_sd.clone());
            self.origins
                .entry(ShapeKey(av_sd))
                .or_default()
                .push(av);
        }
    }

    pub(crate) fn fill_images_edges(&mut self) {
        let Some(ref pf) = self.pave_filler else {
            return;
        };
        let ds = pf.ds();
        let nb_s = ds.nb_source_shapes();
        for i in 0..nb_s {
            let si = ds.shape_info(i as i32);
            if si.shape_type() != ShapeEnum::Edge || !si.has_reference() {
                continue;
            }
            let ae = si.shape_unwrap().clone();
            let pbs = ds.pave_blocks(i as i32);
            // Work around upstream `occt-bopds` leaving `has_reference() == true` with empty
            // pave_blocks on unsplit degenerated edges (OCCT `ProcessDE` clears `myReference = -1`).
            if pbs.is_empty() {
                if let Some(e) = ae.as_edge() {
                    if brep_tool::degenerated(&e) {
                        continue;
                    }
                }
            }
            let mut list = Vec::new();
            for pb in pbs {
                let pbr = ds.real_pave_block(pb);
                let n_spr = pbr.borrow().edge();
                let a_spr = ds.shape(n_spr).clone();
                list.push(a_spr.clone());
                self.origins
                    .entry(ShapeKey(a_spr.clone()))
                    .or_default()
                    .push(ae.clone());
                if ds.is_common_block_on_edge(pb) {
                    let n_sp = pb.borrow().edge();
                    let a_sp = ds.shape(n_sp).clone();
                    self.shapes_sd.insert(ShapeKey(a_sp), a_spr);
                }
            }
            self.images.insert(ShapeKey(ae), list);
        }
    }

    pub(crate) fn build_result(&mut self, t: ShapeEnum) {
        let bb = BRepBuilder;
        let mut fence: HashSet<ShapeKey> = HashSet::new();
        for arg in &self.arguments {
            if arg.shape_type() != t {
                continue;
            }
            if let Some(im) = self.images.get(&ShapeKey(arg.clone())) {
                for s_im in im {
                    if fence.insert(ShapeKey(s_im.clone())) {
                        let _ = bb.add(&self.shape_state.shape, s_im);
                    }
                }
            } else if fence.insert(ShapeKey(arg.clone())) {
                let _ = bb.add(&self.shape_state.shape, arg);
            }
        }
    }

    pub(crate) fn fill_images_containers(&mut self, t: ShapeEnum) {
        let shapes: Vec<Shape> = {
            let Some(ref pf) = self.pave_filler else {
                return;
            };
            let ds = pf.ds();
            (0..ds.nb_source_shapes())
                .filter_map(|i| {
                    let si = ds.shape_info(i as i32);
                    if si.shape_type() == t {
                        Some(si.shape_unwrap().clone())
                    } else {
                        None
                    }
                })
                .collect()
        };
        for c in shapes {
            self.fill_images_container(&c, t);
        }
    }

    fn fill_images_container(&mut self, s: &Shape, t: ShapeEnum) {
        let children = s.children(true, true);
        let modified = children.iter().any(|ss| {
            self.images
                .get(&ShapeKey(ss.clone()))
                .is_some_and(|im| im.len() != 1 || !im[0].is_same(ss))
        });
        if !modified {
            return;
        }

        let bb = BRepBuilder;
        let c_im = tools::make_container(t);
        for ss in &children {
            if let Some(im) = self.images.get(&ShapeKey(ss.clone())) {
                for ss_im_ref in im {
                    let mut ss_im = ss_im_ref.clone();
                    if !ss_im.is_equal(ss)
                        && tools::is_split_to_reverse_with_warn(
                            &ss_im,
                            ss,
                            &mut self.context,
                            &mut self.report,
                        )
                    {
                        ss_im.reverse();
                    }
                    let _ = bb.add(&c_im, &ss_im);
                }
            } else {
                let _ = bb.add(&c_im, ss);
            }
        }
        c_im.set_closed(brep_tool::is_closed(&c_im));
        self.images.insert(ShapeKey(s.clone()), vec![c_im]);
    }

    pub(crate) fn fill_images_compounds(&mut self) {
        let compounds: Vec<Shape> = {
            let Some(ref pf) = self.pave_filler else {
                return;
            };
            let ds = pf.ds();
            (0..ds.nb_source_shapes())
                .filter_map(|i| {
                    let si = ds.shape_info(i as i32);
                    if si.shape_type() == ShapeEnum::Compound {
                        Some(si.shape_unwrap().clone())
                    } else {
                        None
                    }
                })
                .collect()
        };
        let mut mfp: HashSet<ShapeKey> = HashSet::new();
        for c in compounds {
            self.fill_images_compound(&c, &mut mfp);
        }
    }

    fn fill_images_compound(&mut self, s: &Shape, mfp: &mut HashSet<ShapeKey>) {
        if !mfp.insert(ShapeKey(s.clone())) {
            return;
        }
        let children = s.children(true, true);
        let mut interferred = false;
        for sx in &children {
            if sx.shape_type() == ShapeEnum::Compound {
                self.fill_images_compound(sx, mfp);
            }
            if self.images.contains_key(&ShapeKey(sx.clone())) {
                interferred = true;
            }
        }
        if !interferred {
            return;
        }
        let bb = BRepBuilder;
        let c_im = tools::make_container(ShapeEnum::Compound);
        for sx in &children {
            let orx = sx.orientation();
            if let Some(im) = self.images.get(&ShapeKey(sx.clone())) {
                for sx_im in im {
                    let _ = bb.add(&c_im, &sx_im.oriented_shape(orx));
                }
            } else {
                let _ = bb.add(&c_im, sx);
            }
        }
        self.images.insert(ShapeKey(s.clone()), vec![c_im]);
    }

    // -----------------------------------------------------------------------
    // BOPAlgo_Builder_2.cxx (Faces)
    // -----------------------------------------------------------------------

    pub(crate) fn fill_images_faces(&mut self) {
        let prof = std::env::var_os("BOP_PROFILE").is_some();
        let t0 = std::time::Instant::now();
        self.build_split_faces();
        let t1 = std::time::Instant::now();
        if self.has_errors() {
            return;
        }
        self.fill_same_domain_faces();
        let t2 = std::time::Instant::now();
        if self.has_errors() {
            return;
        }
        self.fill_internal_vertices();
        let t3 = std::time::Instant::now();
        if prof && (t3 - t0).as_secs_f64() * 1e3 >= 0.3 {
            eprintln!(
                "    [faces] split={:.3}ms sd={:.3}ms int_v={:.3}ms",
                (t1 - t0).as_secs_f64() * 1e3,
                (t2 - t1).as_secs_f64() * 1e3,
                (t3 - t2).as_secs_f64() * 1e3
            );
        }
    }

    fn build_split_faces(&mut self) {
        let mut faces_im: IndexedDataMap<i32, Vec<Shape>> = IndexedDataMap::new();
        let mut tasks: Vec<(i32, Face, Vec<Shape>)> = Vec::new();

        // Collect face data from DS.
        let nb_s = match self.pave_filler {
            Some(ref pf) => pf.ds().nb_source_shapes(),
            None => return,
        };

        for i in 0..nb_s {
            let idx = i as i32;
            let (af_shape, nb_in, nb_on, nb_sc, liav, pbs_in, pbs_sc) = {
                let ds = self.pave_filler.as_ref().unwrap().ds();
                let si = ds.shape_info(idx);
                if si.shape_type() != ShapeEnum::Face {
                    continue;
                }
                if !ds.has_face_info(idx) {
                    continue;
                }
                let fi = ds.face_info(idx).unwrap();
                let mut av = Vec::new();
                ds.alone_vertices(idx, &mut av);
                let in_edges: Vec<Shape> = fi
                    .pave_blocks_in()
                    .iter()
                    .filter_map(|pb| {
                        let n_sp = pb.borrow().edge();
                        if n_sp >= 0 {
                            Some(ds.shape(n_sp).clone())
                        } else {
                            None
                        }
                    })
                    .collect();
                let sc_edges: Vec<Shape> = fi
                    .pave_blocks_sc()
                    .iter()
                    .map(|pb| ds.shape(pb.borrow().edge()).clone())
                    .collect();
                (
                    si.shape_unwrap().clone(),
                    fi.pave_blocks_in().len(),
                    fi.pave_blocks_on().len(),
                    fi.pave_blocks_sc().len(),
                    av,
                    in_edges,
                    sc_edges,
                )
            };

            let Some(af) = af_shape.as_face() else {
                continue;
            };
            if nb_in == 0 && nb_on == 0 && nb_sc == 0 && liav.is_empty() {
                continue;
            }

            if nb_in == 0 && nb_sc == 0 {
                let mut has_internals = false;
                if liav.is_empty() {
                    let mut has_modified = false;
                    for w in af_shape.children(true, true) {
                        let w_children = w.children(true, true);
                        if w_children
                            .first()
                            .is_some_and(|e| e.orientation() == Orientation::Internal)
                        {
                            has_internals = true;
                            break;
                        }
                        if self.images.contains_key(&ShapeKey(w)) {
                            has_modified = true;
                        }
                    }
                    if !has_internals && !has_modified {
                        continue;
                    }
                }
                if !has_internals {
                    if let Some(fd) =
                        build_draft_face(&af, &self.images, &mut self.context, &mut self.report)
                    {
                        faces_im.add(idx, vec![fd.into_shape()]);
                        continue;
                    }
                }
            }

            let mut mfence: HashSet<ShapeKey> = HashSet::new();
            let aff = af_shape
                .oriented_shape(Orientation::Forward)
                .as_face()
                .unwrap();
            let mut le: Vec<Shape> = Vec::new();
            let (mut is_u_closed, mut is_v_closed, mut is_checked) = (false, false, false);

            let mut exp = Explorer::find(aff.as_shape(), ShapeEnum::Edge);
            while exp.more() {
                let es = exp.current().clone();
                exp.next();
                let Some(e) = es.as_edge() else {
                    continue;
                };
                let ori_e = es.orientation();
                let ek = ShapeKey(es.clone());
                let Some(lie) = self.images.get(&ek).cloned() else {
                    if ori_e == Orientation::Internal {
                        le.push(es.oriented_shape(Orientation::Forward));
                        le.push(es.oriented_shape(Orientation::Reversed));
                    } else {
                        le.push(es);
                    }
                    continue;
                };

                if !is_checked {
                    if let (Some(surf), _) = brep_tool::surface(&af) {
                        is_u_closed = surf.is_u_closed();
                        is_v_closed = surf.is_v_closed();
                    }
                    is_checked = true;
                }

                let mut is_closed = false;
                if (is_u_closed || is_v_closed) && brep_tool::is_closed_on_face(&e, &af) {
                    if let Ok((is_u_iso, is_v_iso)) = AlgoTools2D::is_edge_isoline(&e, &af) {
                        is_closed = (is_u_closed && is_u_iso) || (is_v_closed && is_v_iso);
                    }
                }
                let is_degen = brep_tool::degenerated(&e);

                for sp_ref in &lie {
                    let sp_s = sp_ref.clone();
                    if is_degen {
                        le.push(sp_s.oriented_shape(ori_e));
                        continue;
                    }
                    if ori_e == Orientation::Internal {
                        le.push(sp_s.oriented_shape(Orientation::Forward));
                        le.push(sp_s.oriented_shape(Orientation::Reversed));
                        continue;
                    }
                    if is_closed {
                        if mfence.insert(ShapeKey(sp_s.clone())) {
                            if let Some(sp_e) = sp_s.as_edge() {
                                if !brep_tool::is_closed_on_face(&sp_e, &af) {
                                    let ok = AlgoTools3D::do_split_seam_on_face(&sp_e, &af)
                                        .unwrap_or(false)
                                        || tools::do_split_seam_on_face_origin(&e, &sp_e, &af);
                                    if !ok {
                                        let bb = BRepBuilder;
                                        let ws = bb.make_compound().into_shape();
                                        let _ = bb.add(&ws, &af_shape);
                                        let _ = bb.add(&ws, &sp_s);
                                        self.report.add_warning_with_shape(
                                            BopAlertKind::UnableToMakeClosedEdgeOnFace,
                                            ws,
                                        );
                                    }
                                }
                            }
                            le.push(sp_s.oriented_shape(Orientation::Forward));
                            le.push(sp_s.oriented_shape(Orientation::Reversed));
                        }
                        continue;
                    }
                    let mut sp_oriented = sp_s.oriented_shape(ori_e);
                    if tools::is_split_to_reverse_with_warn(
                        &sp_oriented,
                        &es,
                        &mut self.context,
                        &mut self.report,
                    ) {
                        sp_oriented.reverse();
                    }
                    le.push(sp_oriented);
                }
            }

            // 1.2 In edges
            for sp in pbs_in {
                le.push(sp.oriented_shape(Orientation::Forward));
                le.push(sp.oriented_shape(Orientation::Reversed));
            }
            // 1.3 Section edges
            for sp in pbs_sc {
                le.push(sp.oriented_shape(Orientation::Forward));
                le.push(sp.oriented_shape(Orientation::Reversed));
            }

            // Ensure planar pcurves exist for all edges (matches BRepLib::BuildPCurveForEdgesOnPlane).
            if let (Some(surf), _) = brep_tool::surface(&aff) {
                if brep_tool::is_plane(Some(&surf)) {
                    for es in &le {
                        if let Some(e) = es.as_edge() {
                            if !AlgoTools2D::has_curve_on_surface(&e, &aff) {
                                let _ = AlgoTools2D::build_pcurve_for_edge_on_face(
                                    &e,
                                    &aff,
                                    &mut self.context,
                                );
                            }
                        }
                    }
                }
            }

            tasks.push((idx, af, le));
        }

        // The faces do not depend on each other. Each thread has its own context, as in BOPTools_Parallel; this one keeps
        // what it already holds.
        let run_parallel = self.run_parallel;
        let own = &mut self.context;
        let long = tasks.iter().any(|(_, af, le)| le.len() > 100 || !is_simple_face(af));
        let split = occt_parallel::map_mut(run_parallel, long, &mut tasks, own, Context::new, |ctx, _, (idx, af, le)| {
            let mut bf = BuilderFace::new();
            bf.set_face(af);
            bf.set_shapes(std::mem::take(le));
            bf.set_run_parallel(run_parallel);
            bf.set_context(std::mem::take(ctx));
            bf.perform();
            if let Some(used) = bf.take_context() {
                *ctx = used;
            }
            (*idx, bf.report().clone(), bf.areas().to_vec())
        });
        for (idx, report, areas) in split {
            self.report.merge(&report);
            faces_im.add(idx, areas);
        }

        let ds = self.pave_filler.as_ref().unwrap().ds();
        for k in 0..faces_im.len() {
            let (&idx, lfr) = faces_im.get_index(k).unwrap();
            let af = ds.shape(idx).clone();
            let ori_f = af.orientation();
            let out: Vec<Shape> = lfr
                .iter()
                .map(|fr| {
                    if ori_f == Orientation::Reversed {
                        fr.oriented_shape(Orientation::Reversed)
                    } else {
                        fr.clone()
                    }
                })
                .collect();
            self.images.insert(ShapeKey(af), out);
        }
    }

    fn fill_same_domain_faces(&mut self) {
        let (nb_ff, fi_vec, face_to_parent) = {
            let Some(ref pf) = self.pave_filler else {
                return;
            };
            let ds = pf.ds();
            let ffs = ds.interf_ff();
            if ffs.is_empty() {
                return;
            }
            let mut f2p: HashMap<ShapeKey, Shape> = HashMap::new();
            for i in 0..ds.nb_source_shapes() {
                let si = ds.shape_info(i as i32);
                if si.shape_type() != ShapeEnum::Solid {
                    continue;
                }
                let sol = si.shape_unwrap().clone();
                let mut exp = Explorer::find(&sol, ShapeEnum::Face);
                while exp.more() {
                    f2p.entry(ShapeKey(exp.current().clone()))
                        .or_insert_with(|| sol.clone());
                    exp.next();
                }
            }
            let mut prop = Vec::new();
            for (k, pieces) in &self.images {
                if let Some(parent) = f2p.get(k) {
                    for p in pieces {
                        let pk = ShapeKey(p.clone());
                        if !f2p.contains_key(&pk) {
                            prop.push((pk, parent.clone()));
                        }
                    }
                }
            }
            for (pk, parent) in prop {
                f2p.insert(pk, parent);
            }

            let mut fence: HashSet<i32> = HashSet::new();
            let mut vec_f: Vec<i32> = Vec::new();
            for ff in ffs {
                for nf in [ff.index1(), ff.index2()] {
                    if ds.has_face_info(nf) && fence.insert(nf) {
                        vec_f.push(nf);
                    }
                }
            }
            vec_f.sort_unstable();
            (ffs.len(), vec_f, f2p)
        };
        if nb_ff == 0 {
            return;
        }

        let mut eset_faces: IndexedDataMap<ShapeSetKey, Vec<Shape>> = IndexedDataMap::new();
        let mut mf_planar: HashSet<ShapeKey> = HashSet::new();

        for n_f in fi_vec {
            let (af, bx_open, is_plane) = {
                let ds = self.pave_filler.as_ref().unwrap().ds();
                let si = ds.shape_info(n_f);
                let af = si.shape_unwrap().clone();
                let bx = si.bnd_box();
                let open = bx.is_open();
                let is_p = af
                    .as_face()
                    .and_then(|f| self.context.surface_adaptor(&f).ok())
                    .is_some_and(|bas| bas.get_type() == occt_geom::SurfaceType::Plane);
                (af, open, is_p)
            };
            let check_planar = is_plane && !bx_open;
            let pieces = self
                .images
                .get(&ShapeKey(af.clone()))
                .cloned()
                .unwrap_or_else(|| vec![af]);
            for p in pieces {
                let mut set = ShapeSet::new();
                set.add(&p, ShapeEnum::Edge);
                eset_faces
                    .entry_or_default(ShapeSetKey(set))
                    .push(p.clone());
                if check_planar {
                    mf_planar.insert(ShapeKey(p));
                }
            }
        }

        let mut dmsls: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        for i in 0..eset_faces.len() {
            let (_, lf) = eset_faces.get_index(i).unwrap();
            if lf.len() < 2 {
                continue;
            }
            for a in 0..lf.len() {
                let f1 = &lf[a];
                let p1 = face_to_parent.get(&ShapeKey(f1.clone()));
                let cp1 = mf_planar.contains(&ShapeKey(f1.clone()));
                for f2 in &lf[a + 1..] {
                    let p2 = face_to_parent.get(&ShapeKey(f2.clone()));
                    if let (Some(s1), Some(s2)) = (p1, p2) {
                        if s1.is_same(s2) {
                            continue;
                        }
                    }
                    let is_sd = if cp1 && mf_planar.contains(&ShapeKey(f2.clone())) {
                        true
                    } else if let (Some(ff1), Some(ff2)) = (f1.as_face(), f2.as_face()) {
                        tools::are_faces_same_domain(
                            &ff1,
                            &ff2,
                            &mut self.context,
                            self.fuzzy_value,
                        )
                    } else {
                        false
                    };
                    if is_sd {
                        dmsls
                            .entry_or_default(ShapeKey(f1.clone()))
                            .push(f2.clone());
                        dmsls
                            .entry_or_default(ShapeKey(f2.clone()))
                            .push(f1.clone());
                    }
                }
            }
        }

        // Build connected components (blocks) of SD faces.
        let blocks = make_shape_blocks(&dmsls);
        let ds = self.pave_filler.as_ref().unwrap().ds();
        for block in &blocks {
            let mut f_sd: Option<Shape> = None;
            let mut n_f_min = i32::MAX;
            for f in block {
                let nf = ds.index(f);
                if nf >= 0 {
                    self.images
                        .insert(ShapeKey(f.clone()), vec![f.clone()]);
                    if nf < n_f_min {
                        n_f_min = nf;
                        f_sd = Some(f.clone());
                    }
                }
            }
            let rep = f_sd.unwrap_or_else(|| block[0].clone());
            for f in block {
                self.shapes_sd.insert(ShapeKey(f.clone()), rep.clone());
            }
        }

        // Update images with SD representatives and populate origins.
        for i in 0..ds.nb_source_shapes() {
            let si = ds.shape_info(i as i32);
            if si.shape_type() != ShapeEnum::Face {
                continue;
            }
            let af = si.shape_unwrap().clone();
            if let Some(im) = self.images.get_mut(&ShapeKey(af.clone())) {
                for f_im in im.iter_mut() {
                    if let Some(sd) = self.shapes_sd.get(&ShapeKey(f_im.clone())) {
                        *f_im = sd.clone();
                    }
                    self.origins
                        .entry(ShapeKey(f_im.clone()))
                        .or_default()
                        .push(af.clone());
                }
            }
        }
    }

    fn fill_internal_vertices(&mut self) {
        let pairs: Vec<(Shape, Shape)> = {
            let Some(ref pf) = self.pave_filler else {
                return;
            };
            let ds = pf.ds();
            let mut out = Vec::new();
            for i in 0..ds.nb_source_shapes() {
                let si = ds.shape_info(i as i32);
                if si.shape_type() != ShapeEnum::Face {
                    continue;
                }
                let af = si.shape_unwrap();
                let Some(im) = self.images.get(&ShapeKey(af.clone())) else {
                    continue;
                };
                let mut av = Vec::new();
                ds.alone_vertices(i as i32, &mut av);
                for iv in av {
                    let v = ds.shape(iv).oriented_shape(Orientation::Internal);
                    for f_im in im {
                        out.push((v.clone(), f_im.clone()));
                    }
                }
            }
            out
        };

        let bb = BRepBuilder;
        for (v_s, f_s) in pairs {
            if let (Some(v), Some(f)) = (v_s.as_vertex(), f_s.as_face()) {
                if let Ok((flag, _, _, _)) =
                    self.context.compute_vf(&v, &f, self.fuzzy_value)
                {
                    if flag == 0 {
                        let _ = bb.add(&f_s, &v_s);
                    }
                }
            }
        }
    }

    // -----------------------------------------------------------------------
    // BOPAlgo_Builder_3.cxx (Solids)
    // -----------------------------------------------------------------------

    pub(crate) fn fill_images_solids(&mut self) {
        let has_solid = self.pave_filler.as_ref().is_some_and(|pf| {
            let ds = pf.ds();
            (0..ds.nb_source_shapes())
                .any(|i| ds.shape_info(i as i32).shape_type() == ShapeEnum::Solid)
        });
        if !has_solid {
            return;
        }
        let prof = std::env::var_os("BOP_PROFILE").is_some();
        let t0 = std::time::Instant::now();
        let mut draft_solids: HashMap<ShapeKey, Shape> = HashMap::new();
        self.fill_in_3d_parts(&mut draft_solids);
        let t1 = std::time::Instant::now();
        if self.has_errors() {
            return;
        }
        self.build_split_solids(&draft_solids);
        let t2 = std::time::Instant::now();
        if self.has_errors() {
            return;
        }
        self.fill_internal_shapes();
        let t3 = std::time::Instant::now();
        if prof && (t3 - t0).as_secs_f64() * 1e3 >= 0.5 {
            eprintln!(
                "    [solids] fill_in_3d={:.3}ms build_split={:.3}ms fill_int={:.3}ms",
                (t1 - t0).as_secs_f64() * 1e3,
                (t2 - t1).as_secs_f64() * 1e3,
                (t3 - t2).as_secs_f64() * 1e3
            );
        }
    }

    fn fill_in_3d_parts(&mut self, draft_solids: &mut HashMap<ShapeKey, Shape>) {
        if self.feat_mode {
            // BRepFeat_Builder::FillIn3DParts: the base algorithm, then the removed faces taken out of the IN parts
            self.report.clear();
            self.fill_in_3d_parts_base(draft_solids);
            let removed = &self.feat_removed;
            for l in self.in_parts.values_mut() {
                l.retain(|f| !removed.contains(&ShapeKey(f.clone())));
            }
            return;
        }
        self.fill_in_3d_parts_base(draft_solids);
    }

    fn fill_in_3d_parts_base(&mut self, draft_solids: &mut HashMap<ShapeKey, Shape>) {
        let mut shape_box_map: HashMap<ShapeKey, BndBox> = HashMap::new();
        let mut fence: HashSet<ShapeKey> = HashSet::new();
        let mut l_faces: Vec<Shape> = Vec::new();
        let mut l_solids_raw: Vec<(Shape, BndBox)> = Vec::new();

        {
            let Some(ref mut pf) = self.pave_filler else {
                return;
            };
            let ds = pf.ds_mut();
            let nb_s = ds.nb_source_shapes();
            for i in 0..nb_s {
                let si = ds.shape_info(i as i32);
                if si.shape_type() != ShapeEnum::Face {
                    continue;
                }
                let s = si.shape_unwrap().clone();
                if let Some(im) = self.images.get(&ShapeKey(s.clone())) {
                    for s_im in im {
                        if fence.insert(ShapeKey(s_im.clone())) {
                            l_faces.push(s_im.clone());
                        }
                    }
                } else {
                    l_faces.push(s.clone());
                    shape_box_map.insert(ShapeKey(s), *si.bnd_box());
                }
            }

            for i in 0..nb_s {
                if ds.shape_info(i as i32).shape_type() != ShapeEnum::Solid {
                    continue;
                }
                let s = ds.shape_info(i as i32).shape_unwrap().clone();
                let mut bx = *ds.shape_info(i as i32).bnd_box();
                if bx.is_void() {
                    ds.build_bnd_box_solid(i as i32, &mut bx, self.check_inverted);
                    *ds.change_shape_info(i as i32).change_box() = bx;
                }
                l_solids_raw.push((s, bx));
            }
        }

        let bb = BRepBuilder;
        let mut l_solids: Vec<Shape> = Vec::new();
        let mut solids_if: HashMap<ShapeKey, Vec<Shape>> = HashMap::new();
        let mut draft_solid_map: IndexedDataMap<ShapeKey, Shape> = IndexedDataMap::new();

        for (sol_s, bx) in l_solids_raw {
            let sd = bb.make_solid().into_shape();
            let mut lif = Vec::new();
            self.build_draft_solid(&sol_s, &sd, &mut lif);
            l_solids.push(sd.clone());
            solids_if.insert(ShapeKey(sd.clone()), lif);
            shape_box_map.insert(ShapeKey(sd.clone()), bx);
            draft_solid_map.add(ShapeKey(sol_s), sd);
        }

        let in_parts_map =
            tools::classify_faces(&l_faces, &l_solids, self.run_parallel, &mut self.context, &shape_box_map, &solids_if);

        for i in 0..draft_solid_map.len() {
            let (sol_k, sd) = draft_solid_map.get_index(i).unwrap();
            let empty_v = Vec::new();
            let l_in = in_parts_map
                .get(&ShapeKey(sd.clone()))
                .unwrap_or(&empty_v);
            let l_int = solids_if.get(&ShapeKey(sd.clone())).unwrap_or(&empty_v);

            if l_in.is_empty() {
                let has_image = sol_k
                    .0
                    .children(true, true)
                    .iter()
                    .any(|sh| self.images.contains_key(&ShapeKey(sh.clone())));
                if !has_image {
                    continue;
                }
            }
            draft_solids.insert(sol_k.clone(), sd.clone());
            if !l_int.is_empty() || !l_in.is_empty() {
                let mut combined = l_in.clone();
                combined.extend(l_int.iter().cloned());
                self.in_parts.insert(sol_k.clone(), combined);
            }
        }
    }

    fn build_draft_solid(&mut self, solid: &Shape, draft_solid: &Shape, lif: &mut Vec<Shape>) {
        let bb = BRepBuilder;
        for sh in solid.children(true, true) {
            if sh.shape_type() != ShapeEnum::Shell {
                continue;
            }
            let or_sh = sh.orientation();
            let mut sh_d = bb.make_shell().into_shape();
            sh_d.set_orientation(or_sh);
            let mut added = false;

            for f in sh.children(true, true) {
                let or_f = f.orientation();
                if let Some(lsp) = self.images.get(&ShapeKey(f.clone())).cloned() {
                    for fx_ref in lsp {
                        let mut fx = fx_ref;
                        if self.shapes_sd.contains_key(&ShapeKey(fx.clone())) {
                            if or_f == Orientation::Internal {
                                fx.set_orientation(or_f);
                                lif.push(fx);
                            } else {
                                if tools::is_split_to_reverse_with_warn(
                                    &fx,
                                    &f,
                                    &mut self.context,
                                    &mut self.report,
                                ) {
                                    fx.reverse();
                                }
                                added = true;
                                let _ = bb.add(&sh_d, &fx);
                            }
                        } else {
                            fx.set_orientation(or_f);
                            if or_f == Orientation::Internal {
                                lif.push(fx);
                            } else {
                                added = true;
                                let _ = bb.add(&sh_d, &fx);
                            }
                        }
                    }
                } else if or_f == Orientation::Internal {
                    lif.push(f);
                } else {
                    added = true;
                    let _ = bb.add(&sh_d, &f);
                }
            }

            if added {
                sh_d.set_closed(brep_tool::is_closed(&sh_d));
                let _ = bb.add(draft_solid, &sh_d);
            }
        }
    }

    fn build_split_solids(&mut self, draft_solids: &HashMap<ShapeKey, Shape>) {
        let mut mst: HashSet<ShapeSetKey> = HashSet::new();
        let mut solids_im: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        let mut tasks: Vec<(Shape, Vec<Shape>)> = Vec::new();

        let source_solids: Vec<Shape> = {
            let Some(ref pf) = self.pave_filler else {
                return;
            };
            let ds = pf.ds();
            (0..ds.nb_source_shapes())
                .filter_map(|i| {
                    let si = ds.shape_info(i as i32);
                    if si.shape_type() == ShapeEnum::Solid {
                        Some(si.shape_unwrap().clone())
                    } else {
                        None
                    }
                })
                .collect()
        };

        let mut fence: HashSet<ShapeKey> = HashSet::new();
        for s in &source_solids {
            if !fence.insert(ShapeKey(s.clone())) || draft_solids.contains_key(&ShapeKey(s.clone()))
            {
                continue;
            }
            let mut st = ShapeSet::new();
            st.add(s, ShapeEnum::Face);
            mst.insert(ShapeSetKey(st));
        }

        for s in &source_solids {
            let sk = ShapeKey(s.clone());
            let Some(sd) = draft_solids.get(&sk) else {
                continue;
            };
            let Some(lfin) = self.in_parts.get(&sk) else {
                solids_im.add(sk, vec![sd.clone()]);
                continue;
            };
            if lfin.is_empty() {
                solids_im.add(sk, vec![sd.clone()]);
                continue;
            }

            let mut sfs = Vec::new();
            let mut exp = Explorer::find(sd, ShapeEnum::Face);
            while exp.more() {
                sfs.push(exp.current().clone());
                exp.next();
            }
            for f in lfin {
                sfs.push(f.oriented_shape(Orientation::Forward));
                sfs.push(f.oriented_shape(Orientation::Reversed));
            }
            tasks.push((s.clone(), sfs));
        }

        // The solids do not depend on each other. Each thread has its own context, as in BOPTools_Parallel.
        let run_parallel = self.run_parallel;
        let own = &mut self.context;
        let simple = |f: &Shape| f.as_face().is_some_and(|f| is_simple_face(&f));
        let long = tasks.iter().any(|(_, sfs)| sfs.len() > 50 || !sfs.iter().all(simple));
        let split = occt_parallel::map_mut(run_parallel, long, &mut tasks, own, Context::new, |ctx, _, (_, sfs)| {
            let mut bs = BuilderSolid::new();
            bs.set_shapes(std::mem::take(sfs));
            bs.set_run_parallel(run_parallel);
            bs.set_context(std::mem::take(ctx));
            bs.perform();
            if let Some(used) = bs.take_context() {
                *ctx = used;
            }
            (bs.areas().to_vec(), bs.report().clone())
        });

        let bb = BRepBuilder;
        for ((sol_s, _), (areas, report)) in tasks.into_iter().zip(split) {
            solids_im.add(ShapeKey(sol_s.clone()), areas);

            // Convert all BuilderSolid errors/warnings to warnings with compound(solid, shape).
            for alert in report
                .warnings()
                .iter()
                .chain(report.errors().iter())
            {
                if let Some(ref ash) = alert.shape {
                    let ws = bb.make_compound().into_shape();
                    let _ = bb.add(&ws, &sol_s);
                    let _ = bb.add(&ws, ash);
                    self.report.add_warning_with_shape(alert.kind, ws);
                } else {
                    self.report.add_warning(alert.kind);
                }
            }
        }

        // Map shape-set -> representative solid for SD detection.
        let mut mst_map: HashMap<ShapeSetKey, Shape> = mst
            .into_iter()
            .filter_map(|k| k.0.shape().cloned().map(|s| (k, s)))
            .collect();

        for i in 0..solids_im.len() {
            let (sk, lsr) = solids_im.get_index(i).unwrap();
            if self.images.contains_key(sk) {
                continue;
            }
            let mut out = Vec::new();
            for sr in lsr {
                let mut st = ShapeSet::new();
                st.add(sr, ShapeEnum::Face);
                let key = ShapeSetKey(st);
                let (sx, flag_sd) = if let Some(existing) = mst_map.get(&key) {
                    (existing.clone(), true)
                } else {
                    mst_map.insert(key, sr.clone());
                    (sr.clone(), false)
                };
                out.push(sx.clone());
                self.origins
                    .entry(ShapeKey(sx.clone()))
                    .or_default()
                    .push(sk.0.clone());
                if flag_sd {
                    self.shapes_sd.insert(ShapeKey(sr.clone()), sx);
                }
            }
            self.images.insert(sk.clone(), out);
        }
    }

    fn fill_internal_shapes(&mut self) {
        let mut l_sc = Vec::new();
        let mut fence = HashSet::new();
        for arg in &self.arguments {
            tools::treat_compound(arg, &mut l_sc, Some(&mut fence));
        }

        let mut l_args = Vec::new();
        for s in &l_sc {
            match s.shape_type() {
                ShapeEnum::Wire => {
                    for e in s.children(true, true) {
                        if fence.insert(ShapeKey(e.clone())) {
                            l_args.push(e);
                        }
                    }
                }
                ShapeEnum::Vertex | ShapeEnum::Edge => l_args.push(s.clone()),
                _ => {}
            }
        }

        let mut msi: IndexedSet<ShapeKey> = IndexedSet::new();
        fence.clear();
        for s in &l_args {
            if fence.insert(ShapeKey(s.clone())) {
                if let Some(lsp) = self.images.get(&ShapeKey(s.clone())) {
                    for sp in lsp {
                        msi.add(ShapeKey(sp.clone()));
                    }
                } else {
                    msi.add(ShapeKey(s.clone()));
                }
            }
        }

        let source_solids: Vec<Shape> = {
            let Some(ref pf) = self.pave_filler else {
                return;
            };
            let ds = pf.ds();
            (0..ds.nb_source_shapes())
                .filter_map(|i| {
                    let si = ds.shape_info(i as i32);
                    if si.shape_type() == ShapeEnum::Solid {
                        Some(si.shape_unwrap().clone())
                    } else {
                        None
                    }
                })
                .collect()
        };

        for s in &source_solids {
            for si in s.children(true, true) {
                if si.shape_type() != ShapeEnum::Shell {
                    if let Some(lsp) = self.images.get(&ShapeKey(si.clone())) {
                        for sp in lsp {
                            msi.add(ShapeKey(sp.clone()));
                        }
                    } else {
                        msi.add(ShapeKey(si));
                    }
                }
            }
        }
        // Fast path: if there are no candidate internal vertices/edges/faces from either
        // free arguments or non-shell solid children, skip expensive ancestor mapping.
        if msi.is_empty() {
            return;
        }

        let mut msx: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        let mut l_sd: Vec<Shape> = Vec::new();
        let mut ms_or: HashSet<ShapeKey> = HashSet::new();
        fence.clear();

        for s in &source_solids {
            if let Some(lsp) = self.images.get(&ShapeKey(s.clone())) {
                for sp in lsp {
                    if fence.insert(ShapeKey(sp.clone())) {
                        crate::shape_ext::map_shapes_and_ancestors(
                            sp,
                            ShapeEnum::Vertex,
                            ShapeEnum::Edge,
                            &mut msx,
                        );
                        crate::shape_ext::map_shapes_and_ancestors(
                            sp,
                            ShapeEnum::Vertex,
                            ShapeEnum::Face,
                            &mut msx,
                        );
                        crate::shape_ext::map_shapes_and_ancestors(
                            sp,
                            ShapeEnum::Edge,
                            ShapeEnum::Face,
                            &mut msx,
                        );
                        l_sd.push(sp.clone());
                    }
                }
            } else if fence.insert(ShapeKey(s.clone())) {
                crate::shape_ext::map_shapes_and_ancestors(
                    s,
                    ShapeEnum::Vertex,
                    ShapeEnum::Edge,
                    &mut msx,
                );
                crate::shape_ext::map_shapes_and_ancestors(
                    s,
                    ShapeEnum::Vertex,
                    ShapeEnum::Face,
                    &mut msx,
                );
                crate::shape_ext::map_shapes_and_ancestors(
                    s,
                    ShapeEnum::Edge,
                    ShapeEnum::Face,
                    &mut msx,
                );
                l_sd.push(s.clone());
                ms_or.insert(ShapeKey(s.clone()));
            }
        }

        let mut l_si: Vec<Shape> = Vec::new();
        for k in msi.iter() {
            if let Some(anc) = msx.get(k) {
                if anc.is_empty() {
                    l_si.push(k.0.clone());
                }
            } else {
                l_si.push(k.0.clone());
            }
        }
        if l_si.is_empty() {
            return;
        }

        let bb = BRepBuilder;
        for mut sd_shape in l_sd {
            let mut remaining = Vec::with_capacity(l_si.len());
            for si in l_si.drain(..) {
                let si_int = si.oriented_shape(Orientation::Internal);
                let state = sd_shape
                    .as_solid()
                    .map(|sd| {
                        tools::compute_state_by_one_point(
                            &si_int,
                            &sd,
                            1.0e-11,
                            &mut self.context,
                        )
                    })
                    .unwrap_or(State::Unknown);
                if state != State::In {
                    remaining.push(si);
                    continue;
                }
                let sdk = ShapeKey(sd_shape.clone());
                if ms_or.remove(&sdk) {
                    let sdx = bb.make_solid().into_shape();
                    for sh in sd_shape.children(true, true) {
                        let _ = bb.add(&sdx, &sh);
                    }
                    let _ = bb.add(&sdx, &si_int);
                    self.images.insert(sdk.clone(), vec![sdx.clone()]);
                    self.origins
                        .insert(ShapeKey(sdx.clone()), vec![sd_shape.clone()]);
                    sd_shape = sdx;
                } else {
                    let _ = bb.add(&sd_shape, &si_int);
                }
            }
            l_si = remaining;
        }
    }

    // -----------------------------------------------------------------------
    // BOPAlgo_Builder_4.cxx (History)
    // -----------------------------------------------------------------------

    #[allow(dead_code)]
    pub(crate) fn loc_generated(&self, s: &Shape) -> Vec<Shape> {
        let mut out = Vec::new();
        if s.is_null() {
            return out;
        }
        let t = s.shape_type();
        if t != ShapeEnum::Edge && t != ShapeEnum::Face {
            return out;
        }
        let Some(ref pf) = self.pave_filler else {
            return out;
        };
        let ds = pf.ds();
        let n_s = ds.index(s);
        if n_s < 0 {
            return out;
        }
        if !ds.shape_info(n_s).has_reference() {
            return out;
        }

        let is_face = t == ShapeEnum::Face;
        let mut fence: HashSet<i32> = HashSet::new();

        if !is_face {
            for ee in ds.interf_ee() {
                if !ee.has_index_new() || (ee.index1() != n_s && ee.index2() != n_s) {
                    continue;
                }
                let nv = ds.get_same_domain_index(ee.index_new());
                if fence.insert(nv) {
                    let v = ds.shape(nv);
                    if self.shape_state.map_shape.contains(&ShapeKey(v.clone())) {
                        out.push(v.clone());
                    }
                }
            }
        }
        for ef in ds.interf_ef() {
            if !ef.has_index_new() || (ef.index1() != n_s && ef.index2() != n_s) {
                continue;
            }
            let nv = ds.get_same_domain_index(ef.index_new());
            if fence.insert(nv) {
                let v = ds.shape(nv);
                if self.shape_state.map_shape.contains(&ShapeKey(v.clone())) {
                    out.push(v.clone());
                }
            }
        }

        if !is_face {
            return out;
        }

        if let Some(fi) = ds.face_info(n_s) {
            for pb in fi.pave_blocks_sc().iter() {
                let en = ds.shape(pb.borrow().edge());
                if self.shape_state.map_shape.contains(&ShapeKey(en.clone())) {
                    out.push(en.clone());
                }
            }
            for &nv in fi.vertices_sc() {
                let vn = ds.shape(nv);
                if self.shape_state.map_shape.contains(&ShapeKey(vn.clone())) {
                    out.push(vn.clone());
                }
            }
        }
        out
    }

    pub(crate) fn prepare_history(&mut self) {
        self.prepare_history_with_modified(None);
    }

    /// Prepares history, optionally allowing `CellsBuilder` to remap splits through `map_modified`.
    pub(crate) fn prepare_history_with_modified(
        &mut self,
        map_modified: Option<&HashMap<ShapeKey, Shape>>,
    ) {
        if !self.has_history() {
            return;
        }
        let mut hist = History::new();
        self.shape_state.map_shape.clear();
        map_all_shapes(&self.shape_state.shape, &mut self.shape_state.map_shape);

        let (source_shapes, ee_by_shape, ef_by_shape): (
            Vec<Shape>,
            HashMap<i32, Vec<i32>>,
            HashMap<i32, Vec<i32>>,
        ) = match self.pave_filler {
            Some(ref pf) => {
                let ds = pf.ds();
                let shapes: Vec<Shape> = (0..ds.nb_source_shapes())
                    .map(|i| ds.shape(i as i32).clone())
                    .collect();
                let mut ee_map: HashMap<i32, Vec<i32>> = HashMap::new();
                for ee in ds.interf_ee() {
                    if !ee.has_index_new() {
                        continue;
                    }
                    let nv = ds.get_same_domain_index(ee.index_new());
                    ee_map.entry(ee.index1()).or_default().push(nv);
                    if ee.index2() != ee.index1() {
                        ee_map.entry(ee.index2()).or_default().push(nv);
                    }
                }
                let mut ef_map: HashMap<i32, Vec<i32>> = HashMap::new();
                for ef in ds.interf_ef() {
                    if !ef.has_index_new() {
                        continue;
                    }
                    let nv = ds.get_same_domain_index(ef.index_new());
                    ef_map.entry(ef.index1()).or_default().push(nv);
                    if ef.index2() != ef.index1() {
                        ef_map.entry(ef.index2()).or_default().push(nv);
                    }
                }
                (shapes, ee_map, ef_map)
            }
            None => return,
        };

        for (src_idx, s) in source_shapes.into_iter().enumerate() {
            if !History::is_supported_type(&s) {
                continue;
            }
            let mut is_modified = false;
            let sk = ShapeKey(s.clone());
            let loc_mod: Option<Vec<Shape>> = match map_modified {
                None => self.images.get(&sk).cloned(),
                Some(mm) if mm.is_empty() => self.images.get(&sk).cloned(),
                Some(mm) => {
                    if let Some(lsp) = self.images.get(&sk) {
                        let mut fence: HashSet<ShapeKey> = HashSet::new();
                        let mut out = Vec::new();
                        for sp in lsp {
                            let target = mm.get(&ShapeKey(sp.clone())).unwrap_or(sp);
                            if fence.insert(ShapeKey(target.clone())) {
                                out.push(target.clone());
                            }
                        }
                        Some(out)
                    } else {
                        mm.get(&sk).map(|su| vec![su.clone()])
                    }
                }
            };

            if let Some(lsp) = loc_mod {
                for mut sp in lsp {
                    if self.shape_state.map_shape.contains(&ShapeKey(sp.clone())) {
                        let st = sp.shape_type();
                        if st == ShapeEnum::Vertex || st == ShapeEnum::Solid {
                            sp.set_orientation(s.orientation());
                        } else if tools::is_split_to_reverse(&sp, &s, &mut self.context).0 {
                            sp.reverse();
                        }
                        hist.add_modified(&s, &sp);
                        is_modified = true;
                    }
                }
            }

            let t = s.shape_type();
            if t == ShapeEnum::Edge || t == ShapeEnum::Face {
                let n_s = src_idx as i32;
                let ds = self.pave_filler.as_ref().unwrap().ds();
                if ds.shape_info(n_s).has_reference() {
                    let mut fence: HashSet<i32> = HashSet::new();
                    if t == ShapeEnum::Edge {
                        if let Some(nvs) = ee_by_shape.get(&n_s) {
                            for &nv in nvs {
                                if fence.insert(nv) {
                                    let v = ds.shape(nv);
                                    if self.shape_state.map_shape.contains(&ShapeKey(v.clone())) {
                                        hist.add_generated(&s, v);
                                    }
                                }
                            }
                        }
                    }
                    if let Some(nvs) = ef_by_shape.get(&n_s) {
                        for &nv in nvs {
                            if fence.insert(nv) {
                                let v = ds.shape(nv);
                                if self.shape_state.map_shape.contains(&ShapeKey(v.clone())) {
                                    hist.add_generated(&s, v);
                                }
                            }
                        }
                    }
                    if t == ShapeEnum::Face {
                        if let Some(fi) = ds.face_info(n_s) {
                            for pb in fi.pave_blocks_sc().iter() {
                                let en = ds.shape(pb.borrow().edge());
                                if self.shape_state.map_shape.contains(&ShapeKey(en.clone())) {
                                    hist.add_generated(&s, en);
                                }
                            }
                            for &nv in fi.vertices_sc() {
                                let vn = ds.shape(nv);
                                if self.shape_state.map_shape.contains(&ShapeKey(vn.clone())) {
                                    hist.add_generated(&s, vn);
                                }
                            }
                        }
                    }
                }
            }

            if !is_modified && !self.shape_state.map_shape.contains(&sk) {
                hist.remove(&s);
            }
        }
        self.shape_state.history = Some(hist);
    }

    pub(crate) fn post_treat(&mut self) {
        let mut ma: IndexedSet<ShapeKey> = IndexedSet::new();
        if self.non_destructive {
            if let Some(ref pf) = self.pave_filler {
                let ds = pf.ds();
                for i in 0..ds.nb_source_shapes() {
                    let si = ds.shape_info(i as i32);
                    if matches!(
                        si.shape_type(),
                        ShapeEnum::Vertex | ShapeEnum::Edge | ShapeEnum::Face
                    ) {
                        ma.add(ShapeKey(si.shape_unwrap().clone()));
                    }
                }
            }
        }
        tools::correct_tolerances(&self.shape_state.shape, &ma, 0.05, self.run_parallel);
        tools::correct_shape_tolerances(&self.shape_state.shape, &ma, self.run_parallel);
    }

    // -----------------------------------------------------------------------
    // BuildBOP (for open solids fallback in BOPAlgo_BOP)
    // -----------------------------------------------------------------------

    pub fn build_bop_op(
        &mut self,
        objects: &[Shape],
        tools_list: &[Shape],
        op: Operation,
        alt_report: Option<&mut BopReport>,
    ) {
        let (os, ts) = match op {
            Operation::Common => (State::In, State::In),
            Operation::Fuse => (State::Out, State::Out),
            Operation::Cut => (State::Out, State::In),
            Operation::Cut21 => (State::In, State::Out),
            _ => (State::Unknown, State::Unknown),
        };
        self.build_bop(objects, os, tools_list, ts, alt_report);
    }

    pub fn build_bop(
        &mut self,
        objects: &[Shape],
        obj_state: State,
        tools_list: &[Shape],
        tools_state: State,
        alt_report: Option<&mut BopReport>,
    ) {
        if self.has_errors() {
            return;
        }
        let report = alt_report.unwrap_or(&mut self.report);
        if self.arguments.is_empty() || self.shape_state.shape.is_null() {
            report.add_error(BopAlertKind::BuilderFailed);
            return;
        }
        if !matches!(obj_state, State::In | State::Out)
            || !matches!(tools_state, State::In | State::Out)
        {
            report.add_error(BopAlertKind::BopNotSet);
            return;
        }
        if objects.is_empty() && tools_list.is_empty() {
            report.add_error(BopAlertKind::TooFewArguments);
            return;
        }
        let Some(ref pf) = self.pave_filler else {
            report.add_error(BopAlertKind::NoFiller);
            return;
        };
        let ds = pf.ds();
        for list in [objects, tools_list] {
            for s in list {
                if ds.index(s) < 0 {
                    report.add_error_with_shape(BopAlertKind::UnknownShape, s.clone());
                    return;
                }
                if s.shape_type() != ShapeEnum::Solid {
                    let mut ls = Vec::new();
                    let mut fence = HashSet::new();
                    tools::treat_compound(s, &mut ls, Some(&mut fence));
                    for sx in &ls {
                        if !matches!(sx.shape_type(), ShapeEnum::Solid | ShapeEnum::CompSolid) {
                            report.add_error_with_shape(BopAlertKind::UnsupportedType, s.clone());
                            return;
                        }
                    }
                }
            }
        }

        let mut obj_faces_ori: IndexedSet<OrientedShapeKey> = IndexedSet::new();
        let mut tool_faces_ori: IndexedSet<OrientedShapeKey> = IndexedSet::new();
        let mut obj_faces: IndexedSet<ShapeKey> = IndexedSet::new();
        let mut tool_faces: IndexedSet<ShapeKey> = IndexedSet::new();

        for (i, list) in [objects, tools_list].iter().enumerate() {
            for shape in *list {
                let mut exp_s = Explorer::find(shape, ShapeEnum::Solid);
                while exp_s.more() {
                    let sol = exp_s.current();
                    let mut exp_f = Explorer::find(sol, ShapeEnum::Face);
                    while exp_f.more() {
                        let f = exp_f.current().clone();
                        exp_f.next();
                        if !matches!(f.orientation(), Orientation::Forward | Orientation::Reversed)
                        {
                            continue;
                        }
                        let push_face = |fim: Shape,
                                         map_ori: &mut IndexedSet<OrientedShapeKey>,
                                         map: &mut IndexedSet<ShapeKey>| {
                            map_ori.add(OrientedShapeKey(fim.clone()));
                            map.add(ShapeKey(fim));
                        };
                        if let Some(im) = self.images.get(&ShapeKey(f.clone())).cloned() {
                            for fim_ref in im {
                                let mut fim = fim_ref;
                                if tools::is_split_to_reverse(&fim, &f, &mut self.context).0 {
                                    fim.reverse();
                                }
                                if i == 0 {
                                    push_face(fim, &mut obj_faces_ori, &mut obj_faces);
                                } else {
                                    push_face(fim, &mut tool_faces_ori, &mut tool_faces);
                                }
                            }
                        } else if i == 0 {
                            push_face(f, &mut obj_faces_ori, &mut obj_faces);
                        } else {
                            push_face(f, &mut tool_faces_ori, &mut tool_faces);
                        }
                    }
                    exp_s.next();
                }
            }
        }

        let mut in_objects: HashSet<ShapeKey> = HashSet::new();
        let mut in_tools: HashSet<ShapeKey> = HashSet::new();
        for (i, list) in [objects, tools_list].iter().enumerate() {
            let target = if i == 0 {
                &mut in_objects
            } else {
                &mut in_tools
            };
            for shape in *list {
                let mut exp_s = Explorer::find(shape, ShapeEnum::Solid);
                while exp_s.more() {
                    if let Some(in_list) = self.in_parts.get(&ShapeKey(exp_s.current().clone())) {
                        for f in in_list {
                            target.insert(ShapeKey(f.clone()));
                        }
                    }
                    exp_s.next();
                }
            }
        }

        let mut result_faces: Vec<Shape> = Vec::new();
        let mut seen: HashSet<ShapeKey> = HashSet::new();
        let take_face = |f_ori: &Shape,
                         other_in: &HashSet<ShapeKey>,
                         other_faces: &IndexedSet<ShapeKey>,
                         want: State,
                         out: &mut Vec<Shape>,
                         seen: &mut HashSet<ShapeKey>| {
            let fk = ShapeKey(f_ori.clone());
            if other_faces.contains(&fk) {
                if want == State::In && seen.insert(fk) {
                    out.push(f_ori.clone());
                }
                return;
            }
            let st = if other_in.contains(&fk) {
                State::In
            } else {
                State::Out
            };
            if st == want && seen.insert(fk) {
                let mut f_out = f_ori.clone();
                if want == State::In && other_faces.is_empty() {
                    // noop
                } else if want == State::In {
                    f_out.reverse();
                }
                out.push(f_out);
            }
        };
        for f in obj_faces_ori.iter() {
            take_face(
                &f.0,
                &in_tools,
                &tool_faces,
                obj_state,
                &mut result_faces,
                &mut seen,
            );
        }
        for f in tool_faces_ori.iter() {
            take_face(
                &f.0,
                &in_objects,
                &obj_faces,
                tools_state,
                &mut result_faces,
                &mut seen,
            );
        }

        let bb = BRepBuilder;
        let c = bb.make_compound().into_shape();
        if !result_faces.is_empty() {
            let mut bs = BuilderSolid::new();
            bs.set_shapes(result_faces);
            bs.set_avoid_internal_shapes(true);
            bs.perform();
            for sol in bs.areas() {
                let _ = bb.add(&c, sol);
            }
        }
        self.shape_state.shape = c;
    }
}

fn make_shape_blocks(dmsls: &IndexedDataMap<ShapeKey, Vec<Shape>>) -> Vec<Vec<Shape>> {
    let mut visited: HashSet<ShapeKey> = HashSet::new();
    let mut blocks = Vec::new();
    for i in 0..dmsls.len() {
        let (k, _) = dmsls.get_index(i).unwrap();
        if !visited.insert(k.clone()) {
            continue;
        }
        let mut block = vec![k.0.clone()];
        let mut qi = 0;
        while qi < block.len() {
            let cur = ShapeKey(block[qi].clone());
            qi += 1;
            if let Some(neigh) = dmsls.get(&cur) {
                for n in neigh {
                    if visited.insert(ShapeKey(n.clone())) {
                        block.push(n.clone());
                    }
                }
            }
        }
        blocks.push(block);
    }
    blocks
}

fn has_multi_connected(edge: &Shape, map: &mut HashMap<ShapeKey, Vec<Shape>>) -> bool {
    for v in edge.children(true, true) {
        let list = map.entry(ShapeKey(v)).or_default();
        if !list.iter().any(|e| e.is_same(edge)) {
            list.push(edge.clone());
        }
        if list.len() > 2 {
            return true;
        }
    }
    false
}

/// `BuildDraftFace` from `BOPAlgo_Builder_2.cxx`.
fn build_draft_face(
    face: &Face,
    images: &HashMap<ShapeKey, Vec<Shape>>,
    ctx: &mut Context,
    report: &mut BopReport,
) -> Option<Face> {
    let bb = BRepBuilder;
    let (surf_opt, loc) = brep_tool::surface(face);
    let tol = brep_tool::tolerance_face(face);
    let draft_face = bb.make_face_empty();
    if let Some(s) = surf_opt {
        let _ = bb.update_face(&draft_face, Some(s), &loc, tol);
    }

    let mut vert_counter: HashMap<ShapeKey, Vec<Shape>> = HashMap::new();
    let mut m_edges: HashSet<ShapeKey> = HashSet::new();
    let face_fwd = face.as_shape().oriented_shape(Orientation::Forward);

    for w in face_fwd.children(true, true) {
        if w.shape_type() != ShapeEnum::Wire {
            continue;
        }
        let w_fwd = w.oriented_shape(Orientation::Forward);
        let w_edges = w_fwd.children(true, true);
        if w_edges.is_empty() {
            continue;
        }
        let mut new_wire = bb.make_wire().into_shape();
        for es in &w_edges {
            let Some(e) = es.as_edge() else {
                continue;
            };
            let ori_e = es.orientation();
            if ori_e == Orientation::Internal {
                return None;
            }
            let is_degen = brep_tool::degenerated(&e);
            let is_closed = brep_tool::is_closed_on_face(&e, face);

            let Some(le_im) = images.get(&ShapeKey(es.clone())) else {
                if !is_degen && has_multi_connected(es, &mut vert_counter) {
                    return None;
                }
                if !is_closed && !m_edges.insert(ShapeKey(es.clone())) {
                    return None;
                }
                let _ = bb.add(&new_wire, es);
                continue;
            };

            for sp_ref in le_im {
                let mut sp = sp_ref.clone();
                if !is_degen && has_multi_connected(&sp, &mut vert_counter) {
                    return None;
                }
                if !is_closed && !m_edges.insert(ShapeKey(sp.clone())) {
                    return None;
                }
                sp.set_orientation(ori_e);
                if is_degen {
                    let _ = bb.add(&new_wire, &sp);
                    continue;
                }
                if is_closed {
                    if let Some(sp_e) = sp.as_edge() {
                        if !brep_tool::is_closed_on_face(&sp_e, face) {
                            let _ = AlgoTools3D::do_split_seam_on_face(&sp_e, face);
                        }
                    }
                }
                if tools::is_split_to_reverse_with_warn(&sp, es, ctx, report) {
                    sp.reverse();
                }
                let _ = bb.add(&new_wire, &sp);
            }
        }
        new_wire.set_orientation(w.orientation());
        new_wire.set_closed(brep_tool::is_closed(&new_wire));
        let _ = bb.add(draft_face.as_shape(), &new_wire);
    }

    if face.as_shape().orientation() == Orientation::Reversed {
        let mut df_s = draft_face.into_shape();
        df_s.reverse();
        return df_s.as_face();
    }
    Some(draft_face)
}
