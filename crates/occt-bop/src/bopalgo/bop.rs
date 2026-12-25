//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_BOP.{hxx,cxx}`.
//!
//! Full Boolean Operations (`COMMON`, `FUSE`, `CUT`, `CUT21`) built on
//! `BOPAlgo_Builder` and `BOPAlgo_PaveFiller`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashSet;

use occt_bopds::boptools::AlgoTools3D;
use occt_bopds::{GlueEnum, PaveFiller};
use occt_topo::brep::tool as brep_tool;
use occt_topo::{Builder as BRepBuilder, Explorer, Orientation, Shape, ShapeEnum};

use crate::bopalgo::builder_solid::BuilderSolid;
use crate::bopalgo::operation::Operation;
use crate::bopalgo::tools_provider::ToolsProvider;
use crate::error::{BopAlertKind, BopReport};
use crate::history::History;
use crate::shape_ext::{
    map_all_shapes, map_shapes_and_ancestors, map_shapes_type, IndexedDataMap, IndexedSet,
    LocalShapeSet as ShapeSet, OrientedShapeKey, ShapeExt, ShapeKey,
};
use crate::tools;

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

/// Boolean operation builder (`BOPAlgo_BOP`).
pub struct Bop {
    pub(crate) tp: ToolsProvider,
    operation: Operation,
    dims: [i32; 2],
    rc: Shape,
}

impl Default for Bop {
    fn default() -> Self {
        Self::new()
    }
}

impl Bop {
    pub fn new() -> Self {
        Self {
            tp: ToolsProvider::new(),
            operation: Operation::Unknown,
            dims: [-1, -1],
            rc: Shape::default(),
        }
    }

    pub fn clear(&mut self) {
        self.operation = Operation::Unknown;
        self.dims = [-1, -1];
        self.rc = Shape::default();
        self.tp.clear();
    }

    pub fn set_operation(&mut self, op: Operation) {
        self.operation = op;
    }

    pub fn operation(&self) -> Operation {
        self.operation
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

    pub fn set_check_inverted(&mut self, check: bool) {
        self.tp.builder.set_check_inverted(check);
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
        self.perform_internal_1();
    }

    fn check_data(&mut self) {
        if !matches!(
            self.operation,
            Operation::Common | Operation::Fuse | Operation::Cut | Operation::Cut21
        ) {
            self.tp.builder.report.add_error(BopAlertKind::BopNotSet);
            return;
        }
        if self.tp.builder.arguments.is_empty() || self.tp.tools.is_empty() {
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

        let is_fuse = self.operation == Operation::Fuse;
        let mut i_dim_min = [3, 3];
        let mut i_dim_max = [0, 0];
        let mut has_valid = [false, false];

        for i in 0..2 {
            let ls = if i == 0 {
                &self.tp.builder.arguments
            } else {
                &self.tp.tools
            };
            for s in ls {
                if AlgoTools3D::is_empty_shape(s) {
                    self.tp
                        .builder
                        .report
                        .add_warning_with_shape(BopAlertKind::EmptyShape, s.clone());
                    continue;
                }
                let (dmin, dmax) = tools::dimensions(s);
                if dmin < i_dim_min[i] {
                    i_dim_min[i] = dmin;
                }
                if dmax > i_dim_max[i] {
                    i_dim_max[i] = dmax;
                }
                if is_fuse && dmin != dmax {
                    self.tp
                        .builder
                        .report
                        .add_error(BopAlertKind::BopNotAllowed);
                    return;
                }
                has_valid[i] = true;
            }
        }

        if has_valid[0] && has_valid[1] {
            let invalid = (self.operation == Operation::Fuse && i_dim_max[0] != i_dim_max[1])
                || (self.operation == Operation::Cut && i_dim_max[0] > i_dim_min[1])
                || (self.operation == Operation::Cut21 && i_dim_min[0] < i_dim_max[1]);
            if invalid {
                self.tp
                    .builder
                    .report
                    .add_error(BopAlertKind::BopNotAllowed);
                return;
            }
        }

        if has_valid[0] || has_valid[1] {
            self.dims[0] = if has_valid[0] {
                i_dim_min[0]
            } else {
                i_dim_min[1]
            };
            self.dims[1] = if has_valid[1] {
                i_dim_min[1]
            } else {
                i_dim_min[0]
            };
        }
    }

    fn treat_empty_shape(&mut self) -> bool {
        if !self.tp.builder.report.has_alert(BopAlertKind::EmptyShape) {
            return false;
        }
        let valid_objs: Vec<Shape> = self
            .tp
            .builder
            .arguments
            .iter()
            .filter(|s| !AlgoTools3D::is_empty_shape(s))
            .cloned()
            .collect();
        let valid_tools: Vec<Shape> = self
            .tp
            .tools
            .iter()
            .filter(|s| !AlgoTools3D::is_empty_shape(s))
            .cloned()
            .collect();

        let has_obj = !valid_objs.is_empty();
        let has_tool = !valid_tools.is_empty();
        if has_obj && has_tool {
            return false;
        }
        if !has_obj && !has_tool {
            return true;
        }

        let res_list: Option<&[Shape]> = match self.operation {
            Operation::Fuse => {
                if valid_objs.len() + valid_tools.len() > 1 {
                    return false;
                }
                Some(if has_obj { &valid_objs } else { &valid_tools })
            }
            Operation::Cut => {
                if valid_objs.len() > 1 {
                    return false;
                }
                Some(&valid_objs)
            }
            Operation::Cut21 => {
                if valid_tools.len() > 1 {
                    return false;
                }
                Some(&valid_tools)
            }
            Operation::Common => None,
            _ => None,
        };

        if let Some(list) = res_list {
            let bb = BRepBuilder;
            for s in list {
                let _ = bb.add(&self.tp.builder.shape_state.shape, s);
            }
        }
        true
    }

    pub(crate) fn build_result_bop(&mut self, t: ShapeEnum) {
        let args: Vec<Shape> = match self.tp.builder.pave_filler {
            Some(ref pf) => pf.ds().arguments().to_vec(),
            None => return,
        };
        let bb = BRepBuilder;
        let mut fence: HashSet<ShapeKey> = HashSet::new();
        for s in &args {
            if s.shape_type() != t {
                continue;
            }
            if let Some(im) = self.tp.builder.images.get(&ShapeKey(s.clone())) {
                for s_im in im {
                    if fence.insert(ShapeKey(s_im.clone())) {
                        let _ = bb.add(&self.tp.builder.shape_state.shape, s_im);
                    }
                }
            } else if fence.insert(ShapeKey(s.clone())) {
                let _ = bb.add(&self.tp.builder.shape_state.shape, s);
            }
        }
    }

    fn perform_internal_1(&mut self) {
        let prof = std::env::var_os("BOP_PROFILE").is_some();
        let t_all = std::time::Instant::now();
        let mut t = std::time::Instant::now();
        let mark = |name: &str, t: &mut std::time::Instant| {
            if prof {
                let ms = t.elapsed().as_secs_f64() * 1e3;
                if ms >= 0.05 {
                    eprintln!("  [BOP] {name:<23} {ms:7.3} ms");
                }
                *t = std::time::Instant::now();
            }
        };

        self.check_data();
        if self.has_errors() {
            return;
        }
        self.tp.builder.prepare();
        if self.has_errors() {
            return;
        }

        if self.tp.builder.report.has_alert(BopAlertKind::EmptyShape) && self.treat_empty_shape() {
            self.tp.builder.prepare_history();
            return;
        }

        self.tp.builder.context = occt_inttools::Context::new();

        self.tp.builder.fill_images_vertices();
        self.build_result_bop(ShapeEnum::Vertex);
        self.tp.builder.fill_images_edges();
        self.build_result_bop(ShapeEnum::Edge);
        self.tp.builder.fill_images_containers(ShapeEnum::Wire);
        self.build_result_bop(ShapeEnum::Wire);
        mark("verts+edges+wires", &mut t);
        self.tp.builder.fill_images_faces();
        self.build_result_bop(ShapeEnum::Face);
        mark("fill_images_faces", &mut t);
        self.tp.builder.fill_images_containers(ShapeEnum::Shell);
        self.build_result_bop(ShapeEnum::Shell);
        self.tp.builder.fill_images_solids();
        self.build_result_bop(ShapeEnum::Solid);
        mark("fill_images_solids", &mut t);
        self.tp.builder.fill_images_containers(ShapeEnum::CompSolid);
        self.build_result_bop(ShapeEnum::CompSolid);
        self.tp.builder.fill_images_compounds();
        self.build_result_bop(ShapeEnum::Compound);

        self.build_shape();
        mark("build_shape", &mut t);
        if self.has_errors() {
            return;
        }
        self.tp.builder.prepare_history();
        mark("prepare_history", &mut t);
        if self.has_errors() {
            return;
        }
        self.tp.builder.post_treat();
        mark("post_treat", &mut t);
        if prof {
            eprintln!("  [BOP] TOTAL                   {:7.3} ms", t_all.elapsed().as_secs_f64() * 1e3);
        }
    }

    fn build_rc(&mut self) {
        let bb = BRepBuilder;
        let mut c = bb.make_compound().into_shape();

        if self.operation == Operation::Fuse {
            let mut fence: HashSet<ShapeKey> = HashSet::new();
            let t = type_to_explore(self.dims[0]);
            let mut exp = Explorer::find(&self.tp.builder.shape_state.shape, t);
            while exp.more() {
                let s = exp.current();
                if fence.insert(ShapeKey(s.clone())) {
                    let _ = bb.add(&c, s);
                }
                exp.next();
            }
            self.rc = c;
            return;
        }

        let mut m_args: IndexedSet<ShapeKey> = IndexedSet::new();
        let mut m_tools: IndexedSet<ShapeKey> = IndexedSet::new();
        for i in 0..2 {
            let ls = if i == 0 {
                &self.tp.builder.arguments
            } else {
                &self.tp.tools
            };
            let ms = if i == 0 { &mut m_args } else { &mut m_tools };
            for s in ls {
                let mut list = Vec::new();
                tools::treat_compound(s, &mut list, None);
                for ss in &list {
                    let idim = tools::dimension(ss);
                    if idim < 0 {
                        continue;
                    }
                    map_shapes_type(ss, type_to_explore(idim), ms);
                }
            }
        }

        let mut check_edges = false;
        let mut m_args_im: IndexedSet<ShapeKey> = IndexedSet::new();
        let mut m_tools_im: IndexedSet<ShapeKey> = IndexedSet::new();
        let mut m_set_args: IndexedDataMap<ShapeSetKey, Shape> = IndexedDataMap::new();
        let mut m_set_tools: IndexedDataMap<ShapeSetKey, Shape> = IndexedDataMap::new();

        for i in 0..2 {
            let ms = if i == 0 { &m_args } else { &m_tools };
            let ms_im = if i == 0 {
                &mut m_args_im
            } else {
                &mut m_tools_im
            };
            let m_set = if i == 0 {
                &mut m_set_args
            } else {
                &mut m_set_tools
            };
            for sk in ms.iter() {
                if sk.0.shape_type() == ShapeEnum::Edge {
                    check_edges = true;
                    if sk.0.as_edge().is_some_and(|e| brep_tool::degenerated(&e)) {
                        continue;
                    }
                }
                if let Some(im) = self.tp.builder.images.get(sk) {
                    for s_im in im {
                        ms_im.add(ShapeKey(s_im.clone()));
                    }
                } else {
                    ms_im.add(sk.clone());
                    if sk.0.shape_type() == ShapeEnum::Solid {
                        let mut st = ShapeSet::new();
                        st.add(&sk.0, ShapeEnum::Face);
                        let key = ShapeSetKey(st);
                        if !m_set.contains_key(&key) {
                            m_set.add(key, sk.0.clone());
                        }
                    }
                }
            }
        }

        let i_dim_min = self.dims[0].min(self.dims[1]);
        let is_common = self.operation == Operation::Common;
        let is_cut21 = self.operation == Operation::Cut21;

        let m_it = if is_cut21 { &m_tools_im } else { &m_args_im };
        let m_check = if is_cut21 { &m_args_im } else { &m_tools_im };
        let m_set_check = if is_cut21 { &m_set_args } else { &m_set_tools };

        let mut m_it_exp: IndexedSet<ShapeKey> = IndexedSet::new();
        if is_common {
            for sk in m_it.iter() {
                let dmax = tools::dimension(&sk.0);
                for idim in i_dim_min..dmax {
                    map_shapes_type(&sk.0, type_to_explore(idim), &mut m_it_exp);
                }
                m_it_exp.add(sk.clone());
            }
        } else {
            m_it_exp = m_it.clone();
        }

        let mut m_check_exp: IndexedSet<ShapeKey> = IndexedSet::new();
        for sk in m_check.iter() {
            let dmax = tools::dimension(&sk.0);
            for idim in i_dim_min..dmax {
                map_shapes_type(&sk.0, type_to_explore(idim), &mut m_check_exp);
            }
            m_check_exp.add(sk.clone());
        }

        for sk in m_it_exp.iter() {
            let mut contains = m_check_exp.contains(sk);
            if !contains && sk.0.shape_type() == ShapeEnum::Solid {
                let mut st = ShapeSet::new();
                st.add(&sk.0, ShapeEnum::Face);
                contains = m_set_check.contains_key(&ShapeSetKey(st));
            }
            if (is_common && contains) || (!is_common && !contains) {
                let _ = bb.add(&c, &sk.0);
            }
        }

        if is_common {
            let mut fence: HashSet<ShapeKey> = HashSet::new();
            let cx = bb.make_compound().into_shape();
            for idim in (i_dim_min..=3).rev() {
                let mut exp = Explorer::find(&c, type_to_explore(idim));
                while exp.more() {
                    let s = exp.current();
                    if fence.insert(ShapeKey(s.clone())) {
                        let _ = bb.add(&cx, s);
                        map_all_shapes(s, &mut fence);
                    }
                    exp.next();
                }
            }
            c = cx;
        }

        if !check_edges {
            self.rc = c;
            return;
        }

        // Degenerated edges handling (BOPAlgo_BOP.cxx:821-865).
        let mut mvc: IndexedSet<ShapeKey> = IndexedSet::new();
        map_shapes_type(&c, ShapeEnum::Vertex, &mut mvc);
        if let Some(ref pf) = self.tp.builder.pave_filler {
            let ds = pf.ds();
            for i in 0..ds.nb_source_shapes() {
                let si = ds.shape_info(i as i32);
                if si.shape_type() != ShapeEnum::Edge {
                    continue;
                }
                if !si.shape_unwrap().as_edge().is_some_and(|e| brep_tool::degenerated(&e)) {
                    continue;
                }
                if let Some(&n_vd) = si.sub_shapes().first() {
                    let vd = ds.shape(n_vd);
                    if mvc.contains(&ShapeKey(vd.clone()))
                        && !ds.is_new_shape(n_vd)
                        && !ds.has_interf_one(n_vd)
                    {
                        let _ = bb.add(&c, si.shape_unwrap());
                    }
                }
            }
        }
        self.rc = c;
    }

    pub(crate) fn build_shape(&mut self) {
        if self.dims[0] == 3 && self.dims[1] == 3 && self.check_args_for_open_solid() {
            let objs = self.tp.builder.arguments.clone();
            let tls = self.tp.tools.clone();
            let mut alt_report = BopReport::new();
            self.tp
                .builder
                .build_bop_op(&objs, &tls, self.operation, Some(&mut alt_report));
            if !alt_report.has_errors() {
                self.tp.builder.report.merge(&alt_report);
                return;
            }
        }

        self.build_rc();
        if self.operation == Operation::Fuse && self.dims[0] == 3 {
            self.build_solid();
            return;
        }

        let bb = BRepBuilder;
        let mut ms_rc: HashSet<ShapeKey> = HashSet::new();
        map_all_shapes(&self.rc, &mut ms_rc);

        let mut l_sc: Vec<Shape> = Vec::new();
        for s in self.tp.builder.arguments.iter().chain(self.tp.tools.iter()) {
            collect_containers(s, &mut l_sc);
        }

        let mut lc_res: Vec<Shape> = Vec::new();
        let mut m_inp_fence: HashSet<ShapeKey> = HashSet::new();

        for sc in &l_sc {
            m_inp_fence.insert(ShapeKey(sc.clone()));
            let rc_c = tools::make_container(ShapeEnum::Compound);
            for s in sc.children(true, true) {
                if let Some(im) = self.tp.builder.images.get(&ShapeKey(s.clone())) {
                    for s_im in im {
                        if ms_rc.contains(&ShapeKey(s_im.clone())) {
                            let _ = bb.add(&rc_c, s_im);
                        }
                    }
                } else if ms_rc.contains(&ShapeKey(s.clone())) {
                    let _ = bb.add(&rc_c, &s);
                }
            }
            let sc_type = sc.shape_type();
            let (t1, t2) = match sc_type {
                ShapeEnum::Wire => (ShapeEnum::Vertex, ShapeEnum::Edge),
                ShapeEnum::Shell => (ShapeEnum::Edge, ShapeEnum::Face),
                _ => (ShapeEnum::Face, ShapeEnum::Solid),
            };
            let lcb = tools::make_connexity_blocks_compounds(&rc_c, t1, t2);
            for cb in lcb {
                let mut rcb = tools::make_container(sc_type);
                for cbs in cb.children(true, true) {
                    let _ = bb.add(&rcb, &cbs);
                }
                if sc_type == ShapeEnum::Wire {
                    tools::orient_edges_on_wire(&mut rcb);
                } else if sc_type == ShapeEnum::Shell {
                    tools::orient_faces_on_shell(&mut rcb);
                }
                rcb.set_orientation(sc.orientation());
                lc_res.push(rcb);
            }
        }

        remove_duplicates(&mut lc_res);

        let result = bb.make_compound().into_shape();
        for c in &lc_res {
            let _ = bb.add(&result, c);
        }

        let mut ms_result: HashSet<ShapeKey> = HashSet::new();
        map_all_shapes(&result, &mut ms_result);

        let mut ls_non_cont = Vec::new();
        for s in self.tp.builder.arguments.iter().chain(self.tp.tools.iter()) {
            tools::treat_compound(s, &mut ls_non_cont, Some(&mut m_inp_fence));
        }

        for s in &ls_non_cont {
            if let Some(im) = self.tp.builder.images.get(&ShapeKey(s.clone())) {
                for s_im in im {
                    let k = ShapeKey(s_im.clone());
                    if ms_rc.contains(&k) && ms_result.insert(k) {
                        let _ = bb.add(&result, s_im);
                    }
                }
            } else {
                let k = ShapeKey(s.clone());
                if ms_rc.contains(&k) && ms_result.insert(k) {
                    let _ = bb.add(&result, s);
                }
            }
        }

        self.tp.builder.shape_state.shape = result;
    }

    fn build_solid(&mut self) {
        let bb = BRepBuilder;
        let mut l_sc: Vec<Shape> = Vec::new();
        let mut msa: HashSet<ShapeKey> = HashSet::new();
        let mut mfs: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();

        for i in 0..2 {
            let lsa = if i == 1 {
                &self.tp.builder.arguments
            } else {
                &self.tp.tools
            };
            for sa in lsa {
                let mut exp = Explorer::find(sa, ShapeEnum::Solid);
                while exp.more() {
                    let sol = exp.current();
                    msa.insert(ShapeKey(sol.clone()));
                    map_shapes_and_ancestors(sol, ShapeEnum::Face, ShapeEnum::Solid, &mut mfs);
                    exp.next();
                }
                collect_containers(sa, &mut l_sc);
            }
        }

        let mut mt_sols: HashSet<ShapeKey> = HashSet::new();
        // Faithful OCCT quirk (BOPAlgo_BOP.cxx:1140): loops 0..len-1 skipping the last index.
        let nb = mfs.len();
        for i in 0..nb.saturating_sub(1) {
            let (_, lsols) = mfs.get_index(i).unwrap();
            if lsols.len() > 1 {
                for s in lsols {
                    mt_sols.insert(ShapeKey(s.clone()));
                }
            }
        }

        let mut mu_sols: IndexedSet<ShapeKey> = IndexedSet::new();
        mfs.clear();
        for sx in self.rc.children(true, true) {
            let sk = ShapeKey(sx.clone());
            if msa.contains(&sk) && !mt_sols.contains(&sk) {
                mu_sols.add(sk);
                continue;
            }
            map_faces_to_build_solids(&sx, &mut mfs);
        }

        let mut dm_sts: IndexedDataMap<ShapeSetKey, Shape> = IndexedDataMap::new();
        for sk in mu_sols.iter() {
            let mut found = false;
            let mut exp = Explorer::find(&sk.0, ShapeEnum::Face);
            while exp.more() {
                if mfs.contains_key(&ShapeKey(exp.current().clone())) {
                    found = true;
                    break;
                }
                exp.next();
            }
            if found {
                map_faces_to_build_solids(&sk.0, &mut mfs);
            } else {
                let mut st = ShapeSet::new();
                st.add(&sk.0, ShapeEnum::Face);
                let key = ShapeSetKey(st);
                if !dm_sts.contains_key(&key) {
                    dm_sts.add(key, sk.0.clone());
                }
            }
        }

        let mut sfs: Vec<Shape> = Vec::new();
        for i in 0..mfs.len() {
            let (fk, lsx) = mfs.get_index(i).unwrap();
            if lsx.len() == 1 {
                sfs.push(fk.0.clone());
            }
        }

        let rc = tools::make_container(ShapeEnum::Compound);
        if !sfs.is_empty() {
            let mut bs = BuilderSolid::new();
            bs.set_shapes(sfs);
            bs.set_avoid_internal_shapes(true);
            bs.set_context(std::mem::take(&mut self.tp.builder.context));
            bs.perform();
            if let Some(ctx) = bs.take_context() {
                self.tp.builder.context = ctx;
            }
            if bs.has_errors() {
                self.tp
                    .builder
                    .report
                    .add_error(BopAlertKind::SolidBuilderFailed);
                return;
            }
            self.tp.builder.report.merge(bs.report());
            for sr in bs.areas() {
                let _ = bb.add(&rc, sr);
            }
        }

        for i in 0..dm_sts.len() {
            let (_, sx) = dm_sts.get_index(i).unwrap();
            let _ = bb.add(&rc, sx);
        }

        if l_sc.is_empty() {
            self.tp.builder.shape_state.shape = rc;
            return;
        }

        let result = tools::make_container(ShapeEnum::Compound);
        let rc_children = rc.children(true, true);
        if rc_children.is_empty() {
            self.tp.builder.shape_state.shape = rc;
            return;
        }
        if rc_children.len() == 1 {
            let cs = tools::make_container(ShapeEnum::CompSolid);
            let _ = bb.add(&cs, &rc_children[0]);
            let _ = bb.add(&result, &cs);
            self.tp.builder.shape_state.shape = result;
            return;
        }

        let mut mf_cs: HashSet<ShapeKey> = HashSet::new();
        for cs in &l_sc {
            let mut exp = Explorer::find(cs, ShapeEnum::Face);
            while exp.more() {
                let f = exp.current();
                if let Some(im) = self.tp.builder.images.get(&ShapeKey(f.clone())) {
                    for fim in im {
                        mf_cs.insert(ShapeKey(fim.clone()));
                    }
                } else {
                    mf_cs.insert(ShapeKey(f.clone()));
                }
                exp.next();
            }
        }

        let lcbs = tools::make_connexity_blocks_compounds(&rc, ShapeEnum::Face, ShapeEnum::Solid);
        for cb in lcbs {
            let mut has_cs_face = false;
            let mut exp = Explorer::find(&cb, ShapeEnum::Face);
            while exp.more() {
                if mf_cs.contains(&ShapeKey(exp.current().clone())) {
                    has_cs_face = true;
                    break;
                }
                exp.next();
            }
            if !has_cs_face {
                for s in cb.children(true, true) {
                    let _ = bb.add(&result, &s);
                }
            } else {
                let cs = tools::make_container(ShapeEnum::CompSolid);
                for s in cb.children(true, true) {
                    let _ = bb.add(&cs, &s);
                }
                let _ = bb.add(&result, &cs);
            }
        }
        self.tp.builder.shape_state.shape = result;
    }

    fn check_args_for_open_solid(&self) -> bool {
        let mut failed_solids: HashSet<ShapeKey> = HashSet::new();
        for alert in self.tp.builder.report.warnings() {
            if alert.kind == BopAlertKind::SolidBuilderUnusedFaces {
                if let Some(ref ws) = alert.shape {
                    let mut exp = Explorer::find(ws, ShapeEnum::Solid);
                    while exp.more() {
                        failed_solids.insert(ShapeKey(exp.current().clone()));
                        exp.next();
                    }
                }
            }
        }

        let Some(ref pf) = self.tp.builder.pave_filler else {
            return false;
        };
        let ds = pf.ds();
        for i in 0..ds.nb_source_shapes() {
            let si = ds.shape_info(i as i32);
            if si.shape_type() != ShapeEnum::Solid {
                continue;
            }
            let solid = si.shape_unwrap();
            let is_failed = failed_solids.contains(&ShapeKey(solid.clone()));
            let has_image_internal = self
                .tp
                .builder
                .images
                .get(&ShapeKey(solid.clone()))
                .is_some_and(|im| {
                    im.iter().any(|s_im| {
                        s_im.children(true, true).into_iter().any(|sh| {
                            sh.shape_type() == ShapeEnum::Shell
                                && sh
                                    .children(true, true)
                                    .into_iter()
                                    .any(|f| f.orientation() == Orientation::Internal)
                        })
                    })
                });
            // If this solid neither triggered SolidBuilderUnusedFaces nor acquired an
            // internal face in its image, it can never satisfy the open-solid fallback trigger.
            if !is_failed && !has_image_internal {
                continue;
            }

            let mut mef: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
            let mut mf_internal: HashSet<ShapeKey> = HashSet::new();

            for sh in solid.children(true, true) {
                if sh.shape_type() != ShapeEnum::Shell {
                    continue;
                }
                for f in sh.children(true, true) {
                    if f.orientation() == Orientation::Internal {
                        if let Some(im) = self.tp.builder.images.get(&ShapeKey(f.clone())) {
                            for fim in im {
                                mf_internal.insert(ShapeKey(fim.clone()));
                            }
                        } else {
                            mf_internal.insert(ShapeKey(f));
                        }
                    } else {
                        let mut exp_e = Explorer::find(&f, ShapeEnum::Edge);
                        while exp_e.more() {
                            mef.entry_or_default(ShapeKey(exp_e.current().clone()))
                                .push(f.clone());
                            exp_e.next();
                        }
                    }
                }
            }

            let mut is_closed = true;
            for j in 0..mef.len() {
                if !is_closed {
                    break;
                }
                let (ek, lf) = mef.get_index(j).unwrap();
                let Some(e) = ek.0.as_edge() else {
                    continue;
                };
                if brep_tool::degenerated(&e) {
                    continue;
                }
                is_closed = lf.len() > 1;
                if !is_closed {
                    if let Some(f) = lf[0].as_face() {
                        is_closed = brep_tool::is_closed_on_face(&e, &f);
                        if !is_closed {
                            let mut exp_e = Explorer::find(&lf[0], ShapeEnum::Edge);
                            while exp_e.more() {
                                if exp_e.current().is_same(&ek.0) {
                                    is_closed = exp_e.current().orientation() == Orientation::Internal;
                                    break;
                                }
                                exp_e.next();
                            }
                        }
                    }
                }
            }
            if is_closed {
                continue;
            }
            if failed_solids.contains(&ShapeKey(solid.clone())) {
                return true;
            }
            if let Some(im) = self.tp.builder.images.get(&ShapeKey(solid.clone())) {
                for s_im in im {
                    for sh in s_im.children(true, true) {
                        if sh.shape_type() != ShapeEnum::Shell {
                            continue;
                        }
                        for f in sh.children(true, true) {
                            if f.orientation() == Orientation::Internal
                                && !mf_internal.contains(&ShapeKey(f))
                            {
                                return true;
                            }
                        }
                    }
                }
            }
        }
        false
    }
}

pub(crate) fn type_to_explore(dim: i32) -> ShapeEnum {
    match dim {
        0 => ShapeEnum::Vertex,
        1 => ShapeEnum::Edge,
        2 => ShapeEnum::Face,
        3 => ShapeEnum::Solid,
        _ => ShapeEnum::Shape,
    }
}

fn collect_containers(s: &Shape, out: &mut Vec<Shape>) {
    match s.shape_type() {
        ShapeEnum::Wire | ShapeEnum::Shell | ShapeEnum::CompSolid => out.push(s.clone()),
        ShapeEnum::Compound => {
            for c in s.children(true, true) {
                collect_containers(&c, out);
            }
        }
        _ => {}
    }
}

fn remove_duplicates(containers: &mut Vec<Shape>) {
    remove_duplicates_type(containers, ShapeEnum::Wire);
    remove_duplicates_type(containers, ShapeEnum::Shell);
    remove_duplicates_type(containers, ShapeEnum::CompSolid);
}

fn remove_duplicates_type(containers: &mut Vec<Shape>, t: ShapeEnum) {
    let mut contents: IndexedDataMap<ShapeKey, HashSet<ShapeKey>> = IndexedDataMap::new();
    for c in containers.iter() {
        if c.shape_type() == t {
            let mut set = HashSet::new();
            for ch in c.children(true, true) {
                set.insert(ShapeKey(ch));
            }
            contents.add(ShapeKey(c.clone()), set);
        }
    }
    let nb = contents.len();
    if nb == 0 {
        return;
    }
    let mut dup: HashSet<ShapeKey> = HashSet::new();
    for i in 0..nb {
        let (ci, mi) = contents.get_index(i).unwrap();
        if dup.contains(ci) {
            continue;
        }
        for j in (i + 1)..nb {
            let (cj, mj) = contents.get_index(j).unwrap();
            if dup.contains(cj) {
                continue;
            }
            let common = mi.iter().filter(|k| mj.contains(*k)).count();
            if mj.len() == common {
                dup.insert(cj.clone());
                continue;
            }
            if mi.len() == common {
                dup.insert(ci.clone());
                break;
            }
        }
    }
    if !dup.is_empty() {
        containers.retain(|c| !dup.contains(&ShapeKey(c.clone())));
    }
}

fn map_faces_to_build_solids(sol: &Shape, mfs: &mut IndexedDataMap<ShapeKey, Vec<Shape>>) {
    let mut exp = Explorer::find(sol, ShapeEnum::Face);
    while exp.more() {
        let f = exp.current().clone();
        exp.next();
        if f.orientation() == Orientation::Internal {
            continue;
        }
        let fk = ShapeKey(f.clone());
        if let Some(idx) = mfs.find_index(&fk) {
            let (existing_k, list) = mfs.get_index_mut(idx).unwrap();
            let existing_ori = existing_k.0.orientation();
            if existing_ori != f.orientation() {
                list.push(sol.clone());
            }
        } else {
            mfs.add(fk, vec![sol.clone()]);
        }
    }
}

// Keep unused import clean.
#[allow(dead_code)]
fn _use_oriented(_: OrientedShapeKey) {}
