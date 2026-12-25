//! Port of `BOPAlgo_PaveFiller.{hxx,cxx}`, `BOPAlgo_GlueEnum.hxx`, and
//! `BOPAlgo_SectionAttribute.hxx` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::collections::{BTreeSet, HashMap, HashSet};

use occt_inttools::Context;
use occt_topo::{Shape, ShapeEnum};

use crate::bopalgo::algo::{Algo, PISteps};
use crate::bopalgo::options::{AlertKind, Options};
use crate::bopds::{Iterator as BOPDSIterator, Pair, DS};

/// Gluing mode (`BOPAlgo_GlueEnum`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum GlueEnum {
    #[default]
    Off,
    Shift,
    Full,
}

/// Section curve/pcurve flags (`BOPAlgo_SectionAttribute`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SectionAttribute {
    pub approximation: bool,
    pub pcurve_on_s1: bool,
    pub pcurve_on_s2: bool,
}

impl Default for SectionAttribute {
    fn default() -> Self {
        Self {
            approximation: true,
            pcurve_on_s1: true,
            pcurve_on_s2: true,
        }
    }
}

/// Stored minimum distance between an edge range and a face.
#[derive(Debug, Clone, Copy)]
pub struct EdgeRangeDistance {
    pub first: f64,
    pub last: f64,
    pub distance: f64,
}

/// Operation indices for progress analysis.
pub mod pi_op {
    pub const PREPARE: usize = 0;
    pub const PERFORM_VV: usize = 1;
    pub const PERFORM_VE: usize = 2;
    pub const PERFORM_EE: usize = 3;
    pub const PERFORM_VF: usize = 4;
    pub const PERFORM_EF: usize = 5;
    pub const REPEAT_INTERSECTION: usize = 6;
    pub const FORCE_INTERF_EE: usize = 7;
    pub const FORCE_INTERF_EF: usize = 8;
    pub const PERFORM_FF: usize = 9;
    pub const MAKE_SPLIT_EDGES: usize = 10;
    pub const MAKE_BLOCKS: usize = 11;
    pub const MAKE_PCURVES: usize = 12;
    pub const PROCESS_DE: usize = 13;
    pub const LAST: usize = 14;
}

/// Intersection phase of Boolean operations (`BOPAlgo_PaveFiller`).
pub struct PaveFiller {
    pub(crate) options: Options,
    pub(crate) arguments: Vec<Shape>,
    pub(crate) ds: Option<DS>,
    pub(crate) iterator: Option<BOPDSIterator>,
    pub(crate) context: Context,
    pub(crate) section_attribute: SectionAttribute,
    pub(crate) fpb_done: HashMap<i32, HashSet<u64>>,
    pub(crate) increased_ss: BTreeSet<i32>,
    pub(crate) verts_to_avoid_extension: BTreeSet<i32>,
    pub(crate) distances: HashMap<Pair, Vec<EdgeRangeDistance>>,
    pub(crate) non_destructive: bool,
    pub(crate) is_primary: bool,
    pub(crate) avoid_build_pcurve: bool,
    pub(crate) glue: GlueEnum,
}

impl Default for PaveFiller {
    fn default() -> Self {
        Self::new()
    }
}

impl PaveFiller {
    pub fn new() -> Self {
        Self {
            options: Options::new(),
            arguments: Vec::new(),
            ds: None,
            iterator: None,
            context: Context::new(),
            section_attribute: SectionAttribute::default(),
            fpb_done: HashMap::new(),
            increased_ss: BTreeSet::new(),
            verts_to_avoid_extension: BTreeSet::new(),
            distances: HashMap::new(),
            non_destructive: false,
            is_primary: true,
            avoid_build_pcurve: false,
            glue: GlueEnum::Off,
        }
    }

    pub fn set_arguments(&mut self, args: Vec<Shape>) {
        self.arguments = args;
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

    pub fn set_is_primary(&mut self, flag: bool) {
        self.is_primary = flag;
    }

    pub fn is_primary(&self) -> bool {
        self.is_primary
    }

    pub fn set_avoid_build_pcurve(&mut self, flag: bool) {
        self.avoid_build_pcurve = flag;
    }

    pub fn is_avoid_build_pcurve(&self) -> bool {
        self.avoid_build_pcurve
    }

    pub fn set_section_attribute(&mut self, attr: SectionAttribute) {
        self.section_attribute = attr;
    }

    pub fn section_attribute(&self) -> &SectionAttribute {
        &self.section_attribute
    }

    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.options.set_fuzzy_value(fuzz);
    }

    pub fn fuzzy_value(&self) -> f64 {
        self.options.fuzzy_value()
    }

    pub fn set_run_parallel(&mut self, flag: bool) {
        self.options.set_run_parallel(flag);
    }

    pub fn set_use_obb(&mut self, flag: bool) {
        self.options.set_use_obb(flag);
    }

    pub fn has_errors(&self) -> bool {
        self.options.has_errors()
    }

    pub fn has_warnings(&self) -> bool {
        self.options.has_warnings()
    }

    /// The errors and warnings collected (`BOPAlgo_Options::GetReport`).
    pub fn report(&self) -> &crate::bopalgo::options::Report {
        self.options.report()
    }

    pub fn clear(&mut self) {
        self.options.clear();
        self.iterator = None;
        self.ds = None;
        self.fpb_done.clear();
        self.increased_ss.clear();
        self.verts_to_avoid_extension.clear();
        self.distances.clear();
    }

    pub fn ds(&self) -> &DS {
        self.ds.as_ref().expect("PaveFiller DS not initialized")
    }

    pub fn ds_opt(&self) -> Option<&DS> {
        self.ds.as_ref()
    }

    pub fn ds_mut(&mut self) -> &mut DS {
        self.ds.as_mut().expect("PaveFiller DS not initialized")
    }

    pub fn context(&self) -> &Context {
        &self.context
    }

    pub fn context_mut(&mut self) -> &mut Context {
        &mut self.context
    }

    pub(crate) fn init(&mut self) {
        if self.arguments.is_empty() {
            self.options.add_error(AlertKind::TooFewArguments);
            return;
        }
        for s in &self.arguments {
            if s.is_null() {
                self.options.add_error(AlertKind::NullInputShapes);
                return;
            }
        }
        self.clear();

        let fuzz = self.options.fuzzy_value();
        let mut ds = DS::new();
        ds.set_arguments(self.arguments.clone());
        ds.init_with(fuzz, self.options.run_parallel());

        self.context = Context::new();

        let mut iter = BOPDSIterator::new();
        iter.set_run_parallel(self.options.run_parallel());
        iter.prepare(&ds, Some(&mut self.context), self.options.use_obb(), fuzz);

        self.ds = Some(ds);
        self.iterator = Some(iter);

        self.set_non_destructive_auto();
    }

    pub fn perform(&mut self) {
        self.perform_internal();
    }

    pub(crate) fn perform_internal(&mut self) {
        let prof = std::env::var_os("BOP_PROFILE").is_some();
        let t_all = std::time::Instant::now();
        let mut t = std::time::Instant::now();
        let mark = |name: &str, t: &mut std::time::Instant| {
            if prof {
                let ms = t.elapsed().as_secs_f64() * 1e3;
                if ms >= 0.05 {
                    eprintln!("  [PF] {name:<24} {ms:7.3} ms");
                }
                *t = std::time::Instant::now();
            }
        };

        self.init();
        mark("init", &mut t);
        if self.has_errors() {
            return;
        }

        self.prepare();
        mark("prepare", &mut t);
        if self.has_errors() {
            return;
        }

        // 00: Vertex/Vertex
        self.perform_vv();
        mark("perform_vv", &mut t);
        if self.has_errors() {
            return;
        }

        // 01: Vertex/Edge
        self.perform_ve();
        mark("perform_ve", &mut t);
        if self.has_errors() {
            return;
        }
        self.update_pave_blocks_with_sd_vertices();

        // 11: Edge/Edge
        self.perform_ee();
        mark("perform_ee", &mut t);
        if self.has_errors() {
            return;
        }
        self.update_pave_blocks_with_sd_vertices();

        // 02: Vertex/Face
        self.perform_vf();
        mark("perform_vf", &mut t);
        if self.has_errors() {
            return;
        }
        self.update_pave_blocks_with_sd_vertices();

        // 12: Edge/Face
        self.perform_ef();
        mark("perform_ef", &mut t);
        if self.has_errors() {
            return;
        }
        self.update_pave_blocks_with_sd_vertices();
        self.update_interfs_with_sd_vertices();

        // Repeat intersections with increased vertices
        self.repeat_intersection();
        mark("repeat_intersection", &mut t);
        if self.has_errors() {
            return;
        }

        // Force intersections after vertex tolerance increases
        self.force_interf_ee();
        mark("force_interf_ee", &mut t);
        if self.has_errors() {
            return;
        }
        self.force_interf_ef();
        mark("force_interf_ef", &mut t);
        if self.has_errors() {
            return;
        }

        // 22: Face/Face
        self.perform_ff();
        mark("perform_ff", &mut t);
        if self.has_errors() {
            return;
        }

        self.update_blocks_with_shared_vertices();
        self.ds_mut().refine_face_info_in();
        mark("upd_blocks+refine_in", &mut t);

        self.make_split_edges();
        mark("make_split_edges", &mut t);
        if self.has_errors() {
            return;
        }
        self.update_pave_blocks_with_sd_vertices();

        self.make_blocks();
        mark("make_blocks", &mut t);
        if self.has_errors() {
            return;
        }

        self.check_self_interference();
        mark("check_self_interf", &mut t);

        self.update_interfs_with_sd_vertices();
        self.ds_mut().release_pave_blocks();
        self.ds_mut().refine_face_info_on();
        mark("release_pb+refine_on", &mut t);

        self.remove_micro_edges();
        mark("remove_micro_edges", &mut t);

        self.make_pcurves();
        mark("make_pcurves", &mut t);
        if self.has_errors() {
            return;
        }

        self.process_de();
        mark("process_de", &mut t);

        self.check_section_ends();
        mark("check_section_ends", &mut t);
        if prof {
            eprintln!("  [PF] TOTAL                    {:7.3} ms", t_all.elapsed().as_secs_f64() * 1e3);
        }
    }

    pub(crate) fn repeat_intersection(&mut self) {
        let mut extra_interf: BTreeSet<i32> = BTreeSet::new();
        {
            let ds = self.ds();
            let nb_s = ds.nb_source_shapes() as i32;
            for i in 0..nb_s {
                if ds.shape_info(i).shape_type() != ShapeEnum::Vertex {
                    continue;
                }
                if self.increased_ss.contains(&i) {
                    extra_interf.insert(i);
                    continue;
                }
                if let Some(n_vsd) = ds.has_shape_sd(i) {
                    if self.increased_ss.contains(&n_vsd) {
                        extra_interf.insert(i);
                    }
                }
            }
        }
        if extra_interf.is_empty() {
            return;
        }

        if let (Some(ds), Some(iter)) = (&self.ds, &mut self.iterator) {
            iter.intersect_ext(ds, &extra_interf);
        }

        self.perform_vv();
        if self.has_errors() {
            return;
        }
        self.update_pave_blocks_with_sd_vertices();

        self.perform_ve();
        if self.has_errors() {
            return;
        }
        self.update_pave_blocks_with_sd_vertices();

        self.perform_vf();
        if self.has_errors() {
            return;
        }
        self.update_pave_blocks_with_sd_vertices();
        self.update_interfs_with_sd_vertices();
    }

    pub(crate) fn add_intersection_failed_warning(&mut self) {
        self.options
            .add_warning(AlertKind::IntersectionOfPairOfShapesFailed);
    }
}

impl Algo for PaveFiller {
    fn options(&self) -> &Options {
        &self.options
    }

    fn options_mut(&mut self) -> &mut Options {
        &mut self.options
    }

    fn perform(&mut self) {
        PaveFiller::perform(self);
    }

    fn fill_pi_constants(&self, whole: f64, steps: &mut PISteps) {
        if !self.non_destructive {
            steps.set_step(pi_op::PREPARE, whole / 100.0);
        }
    }

    fn fill_pi_steps(&self, steps: &mut PISteps) {
        let Some(iter) = &self.iterator else {
            return;
        };
        let mut iter_clone_vv = iter.expected_length();
        let _ = &mut iter_clone_vv;
        let _ = ShapeEnum::Vertex;
        let _ = (steps,);
    }
}
