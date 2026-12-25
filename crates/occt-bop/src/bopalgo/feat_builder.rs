//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFeat/BRepFeat/BRepFeat_Builder.{hxx,cxx}`: the partial Boolean that
//! BRepFeat_Form uses to add (or take away) only some parts of a feature's tool.
//!
//! OCCT derives it from BOPAlgo_BOP and overrides Prepare and FillIn3DParts. Here it holds a [`Bop`] and switches
//! the builder's `feat_mode`, which makes those two steps behave as the overrides do (the report is cleared, and
//! faces of the parts left out are dropped from the solids' IN parts). The first `perform` is an ordinary Boolean
//! (CUT21 or COMMON when parts are to be chosen, FUSE or CUT otherwise); `perform_result` then rebuilds the result
//! from the kept parts only.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};

use occt_bopds::boptools::{AlgoTools, AlgoTools2D, AlgoTools3D};
use occt_bopds::{PaveBlockHandle, ShapeInfo};
use occt_topo::brep::tool as brep_tool;
use occt_topo::{Builder as BRepBuilder, Explorer, Orientation, Shape, ShapeEnum};

use crate::bopalgo::bop::Bop;
use crate::bopalgo::builder_face::BuilderFace;
use crate::bopalgo::operation::Operation;
use crate::shape_ext::{map_all_shapes, LocalShapeSet, ShapeExt, ShapeKey};

/// BRepFeat_Builder
#[derive(Default)]
pub struct FeatBuilder {
    bop: Bop,
    fuse: bool,
    /// myShapes: every sub-shape of the parts of the tool that are kept.
    shapes: HashSet<ShapeKey>,
    /// myRemoved: the sub-shapes of the tool's images that are not kept.
    removed: HashSet<ShapeKey>,
}

impl FeatBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    /// Clear()
    pub fn clear(&mut self) {
        self.shapes.clear();
        self.removed.clear();
        self.bop.clear();
    }

    /// Init(theShape)
    pub fn init(&mut self, shape: &Shape) {
        self.clear();
        self.bop.add_argument(shape.clone());
    }

    /// Init(theShape, theTool)
    pub fn init_with_tool(&mut self, shape: &Shape, tool: &Shape) {
        self.clear();
        self.bop.add_argument(shape.clone());
        self.bop.add_tool(tool.clone());
    }

    /// SetOperation(theFuse)
    pub fn set_operation(&mut self, fuse: bool) {
        self.fuse = fuse;
        self.bop.set_operation(if fuse { Operation::Fuse } else { Operation::Cut });
    }

    /// SetOperation(theFuse, theFlag): with theFlag the first Boolean keeps the pieces of the tool to choose from
    /// (CUT21 for a fusion, COMMON for a cut).
    pub fn set_operation_selecting(&mut self, fuse: bool, flag: bool) {
        self.fuse = fuse;
        let op = match (flag, fuse) {
            (false, true) => Operation::Fuse,
            (false, false) => Operation::Cut,
            (true, true) => Operation::Cut21,
            (true, false) => Operation::Common,
        };
        self.bop.set_operation(op);
    }

    /// Perform(): the Boolean of the operation set, with the Prepare / FillIn3DParts overrides.
    pub fn perform(&mut self) {
        self.bop.tp.builder.feat_mode = true;
        self.bop.perform();
    }

    pub fn has_errors(&self) -> bool {
        self.bop.has_errors()
    }

    pub fn shape(&self) -> &Shape {
        self.bop.shape()
    }

    /// Modified(S), from the history of the first Boolean.
    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.bop.modified(s)
    }

    /// PartsOfTool(): the solids of the result.
    pub fn parts_of_tool(&self) -> Vec<Shape> {
        let mut out = Vec::new();
        let mut exp = Explorer::find(self.bop.shape(), ShapeEnum::Solid);
        while exp.more() {
            out.push(exp.current().clone());
            exp.next();
        }
        out
    }

    /// KeepParts(theIm)
    pub fn keep_parts(&mut self, parts: &[Shape]) {
        for p in parts {
            self.keep_part(p);
        }
    }

    /// KeepPart(thePart)
    pub fn keep_part(&mut self, part: &Shape) {
        map_all_shapes(part, &mut self.shapes);
    }

    /// PerformResult(): the fusion (or cut) with only the kept parts of the tool.
    pub fn perform_result(&mut self) {
        self.bop.set_operation(if self.fuse { Operation::Fuse } else { Operation::Cut });
        if self.shapes.is_empty() {
            self.bop.build_shape();
            return;
        }
        self.prepare();
        self.rebuild_faces();
        self.bop.tp.builder.fill_images_containers(ShapeEnum::Shell);
        if self.has_errors() {
            return;
        }
        self.bop.tp.builder.fill_images_solids();
        if self.has_errors() {
            return;
        }
        self.check_solid_images();
        self.bop.build_result_bop(ShapeEnum::Solid);
        if self.has_errors() {
            return;
        }
        self.bop.tp.builder.fill_images_compounds();
        if self.has_errors() {
            return;
        }
        self.bop.build_result_bop(ShapeEnum::Compound);
        if self.has_errors() {
            return;
        }
        self.bop.build_shape();
    }

    /// Prepare() as PerformResult calls it: an empty result, then FillRemoved.
    fn prepare(&mut self) {
        self.bop.tp.builder.report.clear();
        self.bop.tp.builder.shape_state.shape = BRepBuilder.make_compound().into_shape();
        self.fill_removed();
    }

    fn base_and_tool(&self) -> Option<(Shape, Shape)> {
        Some((self.bop.tp.builder.arguments.first()?.clone(), self.bop.tp.tools.first()?.clone()))
    }

    /// FillRemoved(): the base's solids lose their images; what the tool's images hold outside the kept parts is
    /// removed.
    fn fill_removed(&mut self) {
        let Some((args0, args1)) = self.base_and_tool() else {
            return;
        };
        let mut exp = Explorer::find(&args0, ShapeEnum::Solid);
        while exp.more() {
            self.bop.tp.builder.images.remove(&ShapeKey(exp.current().clone()));
            exp.next();
        }
        let Some(ls) = self.bop.tp.builder.images.get(&ShapeKey(args1)).cloned() else {
            return;
        };
        let mut removed = std::mem::take(&mut self.removed);
        for s in &ls {
            fill_removed_rec(s, &self.shapes, &mut removed);
        }
        self.removed = removed;
        self.bop.tp.builder.feat_removed = self.removed.clone();
    }

    /// RebuildFaces(): the base's split faces again, without the edges of the parts left out.
    fn rebuild_faces(&mut self) {
        let mut mst: HashMap<LocalShapeSet, Shape> = HashMap::new();
        for k in &self.shapes {
            if k.0.shape_type() == ShapeEnum::Face {
                let mut st = LocalShapeSet::new();
                st.add(&k.0, ShapeEnum::Edge);
                mst.entry(st).or_insert_with(|| k.0.clone());
            }
        }
        let mut me_split: HashSet<ShapeKey> = HashSet::new();
        let nb_s = match self.bop.tp.builder.pave_filler {
            Some(ref pf) => pf.ds().nb_source_shapes(),
            None => return,
        };
        for i in 0..nb_s as i32 {
            let (rank, s, st) = {
                let ds = self.bop.tp.builder.pave_filler.as_ref().unwrap().ds();
                let si = ds.shape_info(i);
                (ds.rank(i), si.shape_unwrap().clone(), si.shape_type())
            };
            if rank == 1 {
                let shapes = &self.shapes;
                if let Some(lim) = self.bop.tp.builder.images.get_mut(&ShapeKey(s)) {
                    lim.retain(|x| shapes.contains(&ShapeKey(x.clone())));
                }
                continue;
            }
            if st != ShapeEnum::Face {
                continue;
            }
            let fk = ShapeKey(s.clone());
            if !self.bop.tp.builder.images.contains_key(&fk) {
                continue;
            }
            let Some(af) = s.as_face() else { continue };
            let (pbs_in, pbs_sc): (Vec<Shape>, Vec<Shape>) = {
                let ds = self.bop.tp.builder.pave_filler.as_ref().unwrap().ds();
                match ds.face_info(i) {
                    Some(fi) => (
                        fi.pave_blocks_in().iter().map(|pb| ds.shape(pb.borrow().edge()).clone()).collect(),
                        fi.pave_blocks_sc().iter().map(|pb| ds.shape(pb.borrow().edge()).clone()).collect(),
                    ),
                    None => (Vec::new(), Vec::new()),
                }
            };
            let ori_f = s.orientation();
            let ff_shape = s.oriented_shape(Orientation::Forward);
            let ff = ff_shape.as_face().expect("a face");
            let mut le: Vec<Shape> = Vec::new();

            let mut exp = Explorer::find(&ff_shape, ShapeEnum::Edge);
            while exp.more() {
                let es = exp.current().clone();
                exp.next();
                let Some(e) = es.as_edge() else { continue };
                let ori_e = es.orientation();
                let is_degen = brep_tool::degenerated(&e);
                let is_closed = brep_tool::is_closed_on_face(&e, &af);
                let ek = ShapeKey(es.clone());
                let Some(leim) = self.bop.tp.builder.images.get(&ek).cloned() else {
                    le.push(es);
                    continue;
                };
                let (mut rem, mut im) = (false, false);
                let mut me: HashSet<ShapeKey> = HashSet::new();
                let mut leim_new: Vec<Shape> = Vec::new();
                for x in &leim {
                    let in_shapes = self.shapes.contains(&ShapeKey(x.clone())) || {
                        let mut ev = Explorer::find(x, ShapeEnum::Vertex);
                        let mut found = false;
                        while ev.more() {
                            if self.shapes.contains(&ShapeKey(ev.current().clone())) {
                                found = true;
                                break;
                            }
                            ev.next();
                        }
                        found
                    };
                    if in_shapes {
                        im = true;
                        leim_new.push(x.clone());
                    } else {
                        rem = true;
                        me.insert(ShapeKey(x.clone()));
                    }
                }
                if !im {
                    le.push(es);
                    continue;
                }
                let mut leim = leim;
                if rem && im {
                    if leim.len() == 2 {
                        le.push(es);
                        continue;
                    }
                    if me_split.insert(ek.clone()) {
                        self.rebuild_edge(&es, &ff, &me, &mut leim_new);
                        self.bop.tp.builder.images.insert(ek.clone(), leim_new.clone());
                        leim = leim_new;
                        if leim.len() == 1 {
                            le.push(es);
                            continue;
                        }
                    }
                }
                for sp_s in &leim {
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
                        if let Some(sp) = sp_s.as_edge() {
                            if !brep_tool::is_closed_on_face(&sp, &ff) {
                                let _ = AlgoTools3D::do_split_seam_on_face(&sp, &ff);
                            }
                        }
                        le.push(sp_s.oriented_shape(Orientation::Forward));
                        le.push(sp_s.oriented_shape(Orientation::Reversed));
                        continue;
                    }
                    let mut sp_o = sp_s.oriented_shape(ori_e);
                    if let (Some(sp_e), Some(e_or)) = (sp_o.as_edge(), es.as_edge()) {
                        if AlgoTools::is_split_to_reverse_edge(&sp_e, &e_or, &mut self.bop.tp.builder.context).0 {
                            sp_o.reverse();
                        }
                    }
                    le.push(sp_o);
                }
            }
            for sp in pbs_in.iter().chain(pbs_sc.iter()) {
                if self.removed.contains(&ShapeKey(sp.clone())) {
                    continue;
                }
                le.push(sp.oriented_shape(Orientation::Forward));
                le.push(sp.oriented_shape(Orientation::Reversed));
            }

            let mut bf = BuilderFace::new();
            bf.set_face(&ff);
            bf.set_shapes(le);
            bf.perform();

            let mut lfim: Vec<Shape> = Vec::new();
            for fr in bf.areas() {
                let mut st = LocalShapeSet::new();
                st.add(fr, ShapeEnum::Edge);
                let flag_sd = mst.contains_key(&st);
                let sx = mst.entry(st).or_insert_with(|| fr.clone()).clone();
                let sx = sx.oriented_shape(ori_f);
                lfim.push(sx.clone());
                self.bop.tp.builder.origins.entry(ShapeKey(sx.clone())).or_default().push(s.clone());
                if flag_sd {
                    self.bop.tp.builder.shapes_sd.insert(ShapeKey(fr.clone()), sx);
                }
            }
            if lfim.is_empty() {
                self.bop.tp.builder.images.remove(&fk);
            } else {
                self.bop.tp.builder.images.insert(fk, lfim);
            }
        }
    }

    /// RebuildEdge(theE, theF, aME, aLIm): the edge split again by the vertices of the pave blocks kept.
    fn rebuild_edge(&mut self, the_e: &Shape, the_f: &occt_topo::Face, me: &HashSet<ShapeKey>, lim: &mut Vec<Shape>) {
        let builder = &mut self.bop.tp.builder;
        let Some(ref mut pf) = builder.pave_filler else {
            return;
        };
        let ds = pf.ds_mut();
        let n_e = ds.index(the_e);
        // 1. the edge's own vertices
        let mut mv: HashSet<i32> = HashSet::new();
        let mut mv_or: HashSet<i32> = HashSet::new();
        for &n_v in ds.shape_info(n_e).sub_shapes().to_vec().iter() {
            let n_vx = ds.has_shape_sd(n_v).unwrap_or(n_v);
            mv.insert(n_vx);
            mv_or.insert(n_vx);
        }
        // 2. the vertices of the pave blocks whose split is removed
        let pb_new = PaveBlockHandle::new();
        let mut lpb: Vec<PaveBlockHandle> = std::mem::take(ds.change_pave_blocks(n_e));
        let mut mi: HashSet<i32> = HashSet::new();
        let mut mpb: Vec<PaveBlockHandle> = Vec::new();
        for pb in &lpb {
            let n_e1 = pb.borrow().edge();
            if me.contains(&ShapeKey(ds.shape(n_e1).clone())) {
                let (n_v1, n_v2) = pb.borrow().indices();
                mi.insert(n_v1);
                mi.insert(n_v2);
            } else if !mpb.iter().any(|x| x == pb) {
                mpb.push(pb.clone());
            }
        }
        // 3. the vertices that still split the edge
        for pb in &lpb {
            let (n_v1, n_v2) = pb.borrow().indices();
            if !mi.contains(&n_v1) {
                mv.insert(n_v1);
            }
            if !mi.contains(&n_v2) {
                mv.insert(n_v2);
            }
        }
        // 4. the extra paves
        let mut madd: HashSet<i32> = HashSet::new();
        for pb in &lpb {
            let b = pb.borrow();
            let (n_v1, n_v2) = b.indices();
            if mv.contains(&n_v1) && (madd.insert(n_v1) || mv_or.contains(&n_v1)) {
                pb_new.borrow_mut().change_ext_paves().push(*b.pave1());
            }
            if mv.contains(&n_v2) && (madd.insert(n_v2) || mv_or.contains(&n_v2)) {
                pb_new.borrow_mut().change_ext_paves().push(*b.pave2());
            }
        }
        let mut ae = the_e.clone();
        ae.set_orientation(Orientation::Forward);
        let ae = ae.as_edge().expect("an edge");
        lim.clear();
        // 5. the edge split by the new set of vertices
        lpb.clear();
        pb_new.borrow_mut().set_original_edge(n_e);
        pb_new.borrow_mut().update(&mut lpb, false);
        for pb in &lpb {
            let (n_v1, t1) = pb.borrow().pave1().contents();
            let (n_v2, t2) = pb.borrow().pave2().contents();
            let mut old = false;
            for pb1 in &mpb {
                let b1 = pb1.borrow();
                let (n_v11, n_v21) = b1.indices();
                let (t11, t21) = b1.range();
                if n_v1 == n_v11 && n_v2 == n_v21 && t1 == t11 && t2 == t21 {
                    lim.push(ds.shape(b1.edge()).clone());
                    old = true;
                    break;
                }
            }
            if old {
                continue;
            }
            let v1 = ds.shape(n_v1).oriented_shape(Orientation::Forward).as_vertex().expect("a vertex");
            let v2 = ds.shape(n_v2).oriented_shape(Orientation::Reversed).as_vertex().expect("a vertex");
            let Ok(sp) = AlgoTools::make_split_edge(&ae, Some(&v1), t1, Some(&v2), t2) else {
                continue;
            };
            let _ = AlgoTools2D::build_pcurve_for_edge_on_face(&sp, the_f, &mut builder.context);
            let mut si = ShapeInfo::new();
            si.set_shape_type(ShapeEnum::Edge);
            si.set_shape(sp.as_shape().clone());
            let _ = occt_bnd::brep_bnd_lib::add(sp.as_shape(), si.change_box(), true);
            let n_sp = ds.append_shape_info(si);
            pb.borrow_mut().set_edge(n_sp);
            lim.push(sp.as_shape().clone());
        }
        *ds.change_pave_blocks(n_e) = lpb;
    }

    /// CheckSolidImages(): a split solid of the base that is also a part of the tool is replaced by that part.
    fn check_solid_images(&mut self) {
        let Some((args0, args1)) = self.base_and_tool() else {
            return;
        };
        let builder = &mut self.bop.tp.builder;
        let mut mst: HashMap<LocalShapeSet, Shape> = HashMap::new();
        if let Some(lsim) = builder.images.get(&ShapeKey(args1)) {
            for sol_im in lsim {
                let mut st = LocalShapeSet::new();
                st.add(sol_im, ShapeEnum::Face);
                mst.entry(st).or_insert_with(|| sol_im.clone());
            }
        }
        // OCCT declares the new list once, outside the loop over the base's solids, and never empties it.
        let mut lsim_new: Vec<Shape> = Vec::new();
        let mut exp = Explorer::find(&args0, ShapeEnum::Solid);
        while exp.more() {
            let solid = ShapeKey(exp.current().clone());
            exp.next();
            let Some(lsim_sol) = builder.images.get(&solid).cloned() else { continue };
            for sol_im in &lsim_sol {
                let mut st = LocalShapeSet::new();
                st.add(sol_im, ShapeEnum::Face);
                let flag_sd = mst.contains_key(&st);
                let sx = mst.entry(st).or_insert_with(|| sol_im.clone()).clone();
                lsim_new.push(sx.clone());
                if flag_sd {
                    builder.shapes_sd.insert(ShapeKey(sol_im.clone()), sx);
                }
            }
            builder.images.insert(solid, lsim_new.clone());
        }
    }
}

/// FillRemoved(S, M)
fn fill_removed_rec(s: &Shape, shapes: &HashSet<ShapeKey>, m: &mut HashSet<ShapeKey>) {
    if shapes.contains(&ShapeKey(s.clone())) {
        return;
    }
    m.insert(ShapeKey(s.clone()));
    let mut it = occt_topo::topods::Iterator::new(s, true, true);
    while it.more() {
        fill_removed_rec(it.value(), shapes, m);
        it.next();
    }
}
