//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_Splitter.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_bopds::{GlueEnum, PaveFiller};
use occt_topo::{Shape, ShapeEnum};

use crate::bopalgo::tools_provider::ToolsProvider;
use crate::error::{BopAlertKind, BopReport};
use crate::history::History;
use crate::shape_ext::ShapeExt;

/// Splits `Arguments` by `Tools` (`BOPAlgo_Splitter`).
pub struct Splitter {
    pub(crate) tp: ToolsProvider,
}

impl Default for Splitter {
    fn default() -> Self {
        Self::new()
    }
}

impl Splitter {
    pub fn new() -> Self {
        Self {
            tp: ToolsProvider::new(),
        }
    }

    pub fn clear(&mut self) {
        self.tp.clear();
    }

    pub fn add_argument(&mut self, s: Shape) {
        self.tp.builder.add_argument(s);
    }

    pub fn set_arguments(&mut self, ls: Vec<Shape>) {
        self.tp.builder.set_arguments(ls);
    }

    pub fn arguments(&self) -> &[Shape] {
        self.tp.builder.arguments()
    }

    pub fn add_tool(&mut self, s: Shape) {
        self.tp.add_tool(s);
    }

    pub fn set_tools(&mut self, ls: Vec<Shape>) {
        self.tp.set_tools(ls);
    }

    pub fn tools(&self) -> &[Shape] {
        self.tp.tools()
    }

    pub fn set_run_parallel(&mut self, flag: bool) {
        self.tp.builder.set_run_parallel(flag);
    }

    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.tp.builder.set_fuzzy_value(fuzz);
    }

    pub fn set_non_destructive(&mut self, flag: bool) {
        self.tp.builder.set_non_destructive(flag);
    }

    pub fn set_glue(&mut self, glue: GlueEnum) {
        self.tp.builder.set_glue(glue);
    }

    pub fn set_use_obb(&mut self, use_obb: bool) {
        self.tp.builder.set_use_obb(use_obb);
    }

    pub fn set_to_fill_history(&mut self, flag: bool) {
        self.tp.builder.set_to_fill_history(flag);
    }

    pub fn shape(&self) -> &Shape {
        self.tp.builder.shape()
    }

    pub fn report(&self) -> &BopReport {
        self.tp.builder.report()
    }

    pub fn has_errors(&self) -> bool {
        self.tp.builder.has_errors()
    }

    pub fn has_warnings(&self) -> bool {
        self.tp.builder.has_warnings()
    }

    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.tp.builder.modified(s)
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.tp.builder.generated(s)
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.tp.builder.is_deleted(s)
    }

    pub fn has_modified(&self) -> bool {
        self.tp.builder.has_modified()
    }

    pub fn has_generated(&self) -> bool {
        self.tp.builder.has_generated()
    }

    pub fn has_deleted(&self) -> bool {
        self.tp.builder.has_deleted()
    }

    pub fn history(&mut self) -> Option<&History> {
        self.tp.builder.history()
    }

    pub fn perform(&mut self) {
        self.tp.builder.report.clear();
        let ls = self.tp.combined_arguments();
        let mut pf = PaveFiller::new();
        pf.set_arguments(ls);
        pf.set_run_parallel(self.tp.builder.run_parallel);
        pf.set_fuzzy_value(self.tp.builder.fuzzy_value);
        pf.set_non_destructive(self.tp.builder.non_destructive);
        pf.set_glue(self.tp.builder.glue);
        pf.set_use_obb(self.tp.builder.use_obb);
        pf.perform();
        self.perform_with_filler(pf);
    }

    pub fn perform_with_filler(&mut self, pf: PaveFiller) {
        self.tp.builder.report.clear();
        self.tp.builder.non_destructive = pf.non_destructive();
        self.tp.builder.fuzzy_value = pf.fuzzy_value();
        self.tp.builder.glue = pf.glue();
        self.tp.builder.pave_filler = Some(pf);

        if self.tp.builder.arguments.is_empty()
            || (self.tp.builder.arguments.len() + self.tp.tools.len()) < 2
        {
            self.tp
                .builder
                .report
                .add_error(BopAlertKind::TooFewArguments);
            return;
        }
        self.tp.builder.check_filler();
        if self.has_errors() {
            return;
        }

        self.tp.builder.prepare();
        self.tp.builder.context = occt_inttools::Context::new();

        self.tp.builder.fill_images_vertices();
        self.tp.builder.build_result(ShapeEnum::Vertex);
        self.tp.builder.fill_images_edges();
        self.tp.builder.build_result(ShapeEnum::Edge);
        self.tp.builder.fill_images_containers(ShapeEnum::Wire);
        self.tp.builder.build_result(ShapeEnum::Wire);
        self.tp.builder.fill_images_faces();
        self.tp.builder.build_result(ShapeEnum::Face);
        self.tp.builder.fill_images_containers(ShapeEnum::Shell);
        self.tp.builder.build_result(ShapeEnum::Shell);
        self.tp.builder.fill_images_solids();
        self.tp.builder.build_result(ShapeEnum::Solid);
        self.tp.builder.fill_images_containers(ShapeEnum::CompSolid);
        self.tp.builder.build_result(ShapeEnum::CompSolid);
        self.tp.builder.fill_images_compounds();
        self.tp.builder.build_result(ShapeEnum::Compound);

        // Unwrap single-child compound when there is exactly one argument (BOPAlgo_Splitter.cxx:107).
        if self.tp.builder.arguments.len() == 1 {
            let children = self.tp.builder.shape_state.shape.children(true, true);
            if children.len() == 1 {
                self.tp.builder.shape_state.shape = children[0].clone();
            }
        }

        self.tp.builder.prepare_history();
        self.tp.builder.post_treat();
    }
}
