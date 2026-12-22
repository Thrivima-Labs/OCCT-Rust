//! Port of `BOPAlgo_PaveFiller_6.cxx` (OCCT 8.0.2) section-edge post-treatment:
//! `PreparePostTreatFF`, `ProcessExistingPaveBlocks`, `MakeSDVerticesFF`,
//! `PostTreatFF`, `UpdateExistingPaveBlocks`, `UpdateFaceInfo`,
//! `UpdatePaveBlocks`, and `PutSEInOtherFaces`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::hash::{Hash, Hasher};

use occt_bnd::BndBox;
use occt_extrema2::brep_bnd;
use occt_gp::precision;
use occt_inttools::edge_face::EdgeFace;
use occt_inttools::Range;
use occt_topo::brep::tool as bt;
use occt_topo::topods::Iterator as TopoIterator;
use occt_topo::{Builder, Edge, Shape, ShapeEnum, Vertex};

use crate::bopalgo::options::AlertKind;
use crate::bopalgo::pave_filler::PaveFiller;
use crate::bopalgo::tools::AlgoToolsBOP;
use crate::bopds::{
    CommonBlockHandle, CoupleOfPaveBlocks, IndexedPbSet, Pair, Pave, PaveBlockHandle, ShapeInfo,
};
use crate::boptools::box_tree::{BoxTree, BvhBox3};
use crate::shape_ext::ShapeExt;

#[derive(Clone)]
pub(crate) struct ShapeKey(pub(crate) Shape);

impl PartialEq for ShapeKey {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.0.is_same(&other.0)
    }
}

impl Eq for ShapeKey {}

impl Hash for ShapeKey {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.0.hash_same(state);
    }
}

/// Order-preserving shape-keyed map matching OCCT's
/// `NCollection_IndexedDataMap<TopoDS_Shape, V, TopTools_ShapeMapHasher>`.
pub(crate) struct IndexedShapeMap<V> {
    items: Vec<(Shape, V)>,
    index: HashMap<ShapeKey, usize>,
}

impl<V> Default for IndexedShapeMap<V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<V> IndexedShapeMap<V> {
    pub(crate) fn new() -> Self {
        Self {
            items: Vec::new(),
            index: HashMap::new(),
        }
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    pub(crate) fn len(&self) -> usize {
        self.items.len()
    }

    pub(crate) fn contains(&self, s: &Shape) -> bool {
        self.index.contains_key(&ShapeKey(s.clone()))
    }

    pub(crate) fn get(&self, s: &Shape) -> Option<&V> {
        self.index
            .get(&ShapeKey(s.clone()))
            .map(|&i| &self.items[i].1)
    }

    /// Inserts `(s, v)` if `s` is not yet present (matching OCCT `IndexedDataMap::Add`).
    pub(crate) fn add(&mut self, s: Shape, v: V) -> usize {
        let k = ShapeKey(s.clone());
        if let Some(&i) = self.index.get(&k) {
            return i;
        }
        let i = self.items.len();
        self.items.push((s, v));
        self.index.insert(k, i);
        i
    }

    pub(crate) fn iter(&self) -> std::slice::Iter<'_, (Shape, V)> {
        self.items.iter()
    }

    pub(crate) fn retain<F>(&mut self, mut f: F)
    where
        F: FnMut(&(Shape, V)) -> bool,
    {
        let old = std::mem::take(&mut self.items);
        self.index.clear();
        for item in old {
            if f(&item) {
                let i = self.items.len();
                self.index.insert(ShapeKey(item.0.clone()), i);
                self.items.push(item);
            }
        }
    }
}

pub(crate) type Mscpb = IndexedShapeMap<CoupleOfPaveBlocks>;
pub(crate) type Mvi = HashMap<ShapeKey, i32>;
pub(crate) type PbFacesMap = HashMap<u64, Vec<i32>>;
pub(crate) type DmExEdges = HashMap<u64, Vec<PaveBlockHandle>>;

fn compute_shape_box(shape: &Shape) -> BndBox {
    let mut bx = BndBox::new();
    let _ = brep_bnd::add(shape, &mut bx);
    let gap = bx.get_gap();
    bx.set_gap(gap + precision::confusion());
    bx
}

fn append_shape_to_ds(pf: &mut PaveFiller, shape: &Shape, kind: ShapeEnum) -> i32 {
    let mut si = ShapeInfo::new();
    si.set_shape_type(kind);
    si.set_shape(shape.clone());
    si.set_box(compute_shape_box(shape));
    if kind == ShapeEnum::Edge {
        let mut subs = Vec::new();
        let mut it = TopoIterator::new(shape, false, false);
        while it.more() {
            let v = it.value();
            let iv = pf.ds().index(v);
            if iv >= 0 {
                subs.push(iv);
            }
            it.next();
        }
        *si.change_sub_shapes() = subs;
    }
    pf.ds_mut().append_shape_info(si)
}

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::PreparePostTreatFF`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn prepare_post_treat_ff(
        &self,
        a_int: usize,
        a_cur: usize,
        pb: &PaveBlockHandle,
        mscpb: &mut Mscpb,
        mvi: &mut Mvi,
        lpbc: &mut Vec<PaveBlockHandle>,
    ) {
        lpbc.push(pb.clone());
        let (nv1, nv2) = pb.borrow().indices();
        let ne = pb.borrow().edge();
        let v1 = self.ds().shape(nv1).clone();
        let v2 = self.ds().shape(nv2).clone();
        let e = self.ds().shape(ne).clone();
        let mut cpb = CoupleOfPaveBlocks::new();
        cpb.set_index_interf(a_int as i32);
        cpb.set_index(a_cur as i32);
        cpb.set_pave_block1(Some(pb.clone()));
        mscpb.add(e, cpb);
        mvi.insert(ShapeKey(v1), nv1);
        mvi.insert(ShapeKey(v2), nv2);
    }

    /// `BOPAlgo_PaveFiller::ProcessExistingPaveBlocks` (section edge overload).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn process_existing_pave_blocks_se(
        &mut self,
        the_int: usize,
        the_cur: usize,
        nf1: i32,
        nf2: i32,
        es: &Edge,
        mpb_on_in: &IndexedPbSet,
        pb_tree: &BoxTree,
        mscpb: &mut Mscpb,
        mvi: &mut Mvi,
        lpbc: &mut Vec<PaveBlockHandle>,
        pb_faces_map: &mut PbFacesMap,
        mpb_add: &mut HashSet<u64>,
    ) {
        let mut box_es = BndBox::new();
        let _ = brep_bnd::add(es.as_shape(), &mut box_es);
        let Some(qb) = BvhBox3::from_bnd(&box_es) else {
            return;
        };
        let mut hits = Vec::new();
        pb_tree.select_box(&qb, &mut hits);
        if hits.is_empty() {
            return;
        }
        let tol_es = bt::tolerance_edge(es);

        for idx in hits {
            let pbf = mpb_on_in.get(idx as usize).clone();
            if mpb_add.contains(&pbf.id()) {
                continue;
            }
            let (b_in_f1, b_in_f2) = {
                let ds = self.ds();
                let in1 = ds
                    .face_info(nf1)
                    .map(|fi| fi.pave_blocks_on().contains(&pbf) || fi.pave_blocks_in().contains(&pbf))
                    .unwrap_or(false);
                let in2 = ds
                    .face_info(nf2)
                    .map(|fi| fi.pave_blocks_on().contains(&pbf) || fi.pave_blocks_in().contains(&pbf))
                    .unwrap_or(false);
                (in1, in2)
            };
            if b_in_f1 && b_in_f2 {
                mpb_add.insert(pbf.id());
                self.prepare_post_treat_ff(the_int, the_cur, &pbf, mscpb, mvi, lpbc);
                continue;
            }

            let nf = if b_in_f1 { nf2 } else { nf1 };
            let orig_e = pbf.borrow().original_edge();
            let Some(list) = self.distances.get(&Pair::from_indices(orig_e, nf)) else {
                continue;
            };
            let (t1, t2) = pbf.borrow().range();
            let mut dist = f64::MAX;
            for rd in list {
                if (t1 <= rd.first && rd.first <= t2)
                    || (t1 <= rd.last && rd.last <= t2)
                    || (rd.first <= t1 && t1 <= rd.last)
                    || (rd.first <= t2 && t2 <= rd.last)
                {
                    dist = rd.distance;
                    break;
                }
            }
            if dist < f64::MAX {
                let ne_ef = pbf.borrow().edge();
                let Some(ef) = self.ds().shape(ne_ef).as_edge() else {
                    continue;
                };
                let tol_sum = tol_es + bt::tolerance_edge(&ef);
                if dist <= tol_sum {
                    mpb_add.insert(pbf.id());
                    self.prepare_post_treat_ff(the_int, the_cur, &pbf, mscpb, mvi, lpbc);
                    let entry = pb_faces_map.entry(pbf.id()).or_default();
                    if !entry.contains(&nf) {
                        entry.push(nf);
                    }
                }
            }
        }
    }

    /// `BOPAlgo_PaveFiller::ProcessExistingPaveBlocks` (bound vertices overload).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn process_existing_pave_blocks_bv(
        &mut self,
        the_int: usize,
        nf1: i32,
        nf2: i32,
        mpb_on_in: &IndexedPbSet,
        pb_tree: &BoxTree,
        dmbv: &BTreeMap<usize, Vec<i32>>,
        mscpb: &mut Mscpb,
        mvi: &mut Mvi,
        pb_faces_map: &mut PbFacesMap,
        mpb_add: &mut HashSet<u64>,
    ) {
        if dmbv.is_empty() {
            return;
        }
        let fuzz = self.options.fuzzy_value();
        for (&ic, lbv) in dmbv {
            let mut lpbc_add: Vec<PaveBlockHandle> = Vec::new();
            for &nv in lbv {
                let (box_v, v_shape) = {
                    let si = self.ds().shape_info(nv);
                    let Some(s) = si.shape().cloned() else {
                        continue;
                    };
                    (*si.bnd_box(), s)
                };
                if !mvi.contains_key(&ShapeKey(v_shape.clone())) {
                    continue;
                }
                let Some(v) = v_shape.as_vertex() else {
                    continue;
                };
                let Some(qb) = BvhBox3::from_bnd(&box_v) else {
                    continue;
                };
                let mut hits = Vec::new();
                pb_tree.select_box(&qb, &mut hits);
                for idx in hits {
                    let pb = mpb_on_in.get(idx as usize).clone();
                    let (v1, v2) = pb.borrow().indices();
                    if v1 == nv || v2 == nv {
                        continue;
                    }
                    if mpb_add.contains(&pb.id()) {
                        continue;
                    }
                    let ne = pb.borrow().edge();
                    let Some(e) = self.ds().shape(ne).as_edge() else {
                        continue;
                    };
                    let Ok((flag, _, _)) = self.context.compute_ve(&v, &e, fuzz) else {
                        continue;
                    };
                    if flag == 0 {
                        mpb_add.insert(pb.id());
                        self.prepare_post_treat_ff(the_int, ic, &pb, mscpb, mvi, &mut lpbc_add);
                        let (b_in_f1, b_in_f2) = {
                            let ds = self.ds();
                            let in1 = ds
                                .face_info(nf1)
                                .map(|fi| {
                                    fi.pave_blocks_on().contains(&pb)
                                        || fi.pave_blocks_in().contains(&pb)
                                })
                                .unwrap_or(false);
                            let in2 = ds
                                .face_info(nf2)
                                .map(|fi| {
                                    fi.pave_blocks_on().contains(&pb)
                                        || fi.pave_blocks_in().contains(&pb)
                                })
                                .unwrap_or(false);
                            (in1, in2)
                        };
                        if !b_in_f1 || !b_in_f2 {
                            let nf = if b_in_f1 { nf2 } else { nf1 };
                            let entry = pb_faces_map.entry(pb.id()).or_default();
                            if !entry.contains(&nf) {
                                entry.push(nf);
                            }
                        }
                    }
                }
            }
            if !lpbc_add.is_empty() {
                self.ds_mut().change_interf_ff()[the_int].change_curves()[ic]
                    .change_pave_blocks()
                    .extend(lpbc_add);
            }
        }
    }

    /// `BOPAlgo_PaveFiller::MakeSDVerticesFF`.
    pub(crate) fn make_sd_vertices_ff(
        &mut self,
        dm_vlv: &BTreeMap<i32, Vec<i32>>,
        dm_new_sd: &mut BTreeMap<i32, i32>,
    ) {
        for list in dm_vlv.values() {
            let n_sd = self.make_sd_vertices(list, false);
            for &nv in list {
                dm_new_sd.insert(nv, n_sd);
            }
        }
    }

    /// `BOPAlgo_PaveFiller::PostTreatFF`.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn post_treat_ff(
        &mut self,
        mscpb: &Mscpb,
        dm_ex_edges: &mut DmExEdges,
        dm_new_sd: &mut BTreeMap<i32, i32>,
        micro_pb: &[PaveBlockHandle],
        verts_on_rejected_pb: &[Shape],
        stick_adj: &HashMap<i32, Vec<(i32, i32, bool)>>,
        self_rank_sticks: &[(i32, i32, i32, bool)],
    ) {
        let nb_s = mscpb.len();
        if nb_s == 0 {
            return;
        }

        // Find unused stick vertices across FF interferences
        let nb_ff = self.ds().interf_ff().len();
        let mut ind_map: HashSet<i32> = HashSet::new();
        let mut verts_unused: Vec<Shape> = Vec::new();
        let mut verts_unused_set: HashSet<ShapeKey> = HashSet::new();
        for i in 0..nb_ff {
            let (nf1, nf2) = self.ds().interf_ff()[i].indices();
            let mut mv = BTreeSet::new();
            let mut mv_ef = BTreeSet::new();
            let mut mi = BTreeSet::new();
            self.get_stick_vertices_indexed(
                nf1,
                nf2,
                stick_adj,
                self_rank_sticks,
                &mut mv,
                &mut mv_ef,
                &mut mi,
            );
            self.remove_used_vertices(i, &mut mv);
            for ind_v in mv {
                let vertex = self.ds().shape(ind_v).clone();
                let vk = ShapeKey(vertex.clone());
                if ind_map.insert(ind_v) {
                    if verts_unused_set.insert(vk) {
                        verts_unused.push(vertex);
                    }
                } else if verts_unused_set.remove(&vk) {
                    verts_unused.retain(|x| !x.is_same(&vertex));
                }
            }
        }

        let nb_me = micro_pb.len();
        let nb_v_on_rpb = verts_on_rejected_pb.len();

        // Fast path: single shape, no micro edges, no rejected/unused vertices
        if nb_s == 1 && nb_me == 0 && nb_v_on_rpb == 0 && verts_unused.is_empty() {
            let (s, cpb) = mscpb.iter().next().unwrap();
            match s.shape_type() {
                ShapeEnum::Vertex => {
                    let iv = append_shape_to_ds(self, s, ShapeEnum::Vertex);
                    let ix = cpb.index_interf() as usize;
                    let ip = cpb.index() as usize;
                    self.ds_mut().change_interf_ff()[ix].change_points()[ip].set_index(iv);
                }
                ShapeEnum::Edge => {
                    if let Some(pb1) = cpb.pave_block1().cloned() {
                        if pb1.borrow().has_edge() {
                            dm_ex_edges.insert(pb1.id(), vec![pb1]);
                        } else {
                            let ie = append_shape_to_ds(self, s, ShapeEnum::Edge);
                            pb1.borrow_mut().set_edge(ie);
                        }
                    }
                }
                _ => {}
            }
            return;
        }

        // 1. Prepare arguments for secondary PaveFiller
        let mut a_ls: Vec<Shape> = Vec::new();
        let existing_edges = Builder.make_compound().into_shape();
        let mut existing_edge_count = 0usize;
        let mut added_sd: HashSet<ShapeKey> = HashSet::new();

        for (s, cpb) in mscpb.iter().rev() {
            let has_edge = cpb
                .pave_block1()
                .map(|pb| pb.borrow().has_edge())
                .unwrap_or(false);
            if has_edge {
                let _ = Builder.add(&existing_edges, s);
                existing_edge_count += 1;
            } else {
                a_ls.push(s.clone());
            }
            let mut it_v = TopoIterator::new(s, false, false);
            while it_v.more() {
                let ver = it_v.value();
                let i_ver = self.ds().index(ver);
                let sd_opt = dm_new_sd
                    .get(&i_ver)
                    .copied()
                    .or_else(|| self.ds().has_shape_sd(i_ver));
                if let Some(sd_idx) = sd_opt {
                    let vsd = self.ds().shape(sd_idx).clone();
                    if added_sd.insert(ShapeKey(vsd.clone())) {
                        a_ls.push(vsd);
                    }
                }
                it_v.next();
            }
        }
        if existing_edge_count > 0 {
            a_ls.push(existing_edges);
        }

        // Add vertices of micro section edges and ensure they fuse
        for pb in micro_pb {
            let (nv0, nv1) = pb.borrow().indices();
            let mut verts: Vec<Vertex> = Vec::with_capacity(2);
            for nv in [nv0, nv1] {
                let idx = dm_new_sd.get(&nv).copied().unwrap_or(nv);
                let vs = self.ds().shape(idx).clone();
                if added_sd.insert(ShapeKey(vs.clone())) {
                    a_ls.push(vs.clone());
                }
                if let Some(v) = vs.as_vertex() {
                    verts.push(v);
                }
            }
            if verts.len() == 2 && !verts[0].as_shape().is_same(verts[1].as_shape()) {
                let p1 = bt::pnt(&verts[0]);
                let p2 = bt::pnt(&verts[1]);
                let tol_v1 = bt::tolerance_vertex(&verts[0]);
                let tol_v2 = bt::tolerance_vertex(&verts[1]);
                let mut dist = p1.distance(&p2) - (tol_v1 + tol_v2);
                if dist > 0.0 {
                    dist *= 0.5;
                    let _ = Builder.update_vertex(&verts[0], &p1, tol_v1 + dist);
                    let _ = Builder.update_vertex(&verts[1], &p2, tol_v2 + dist);
                }
            }
        }

        // Add vertices from rejected PBs and unused stick vertices
        for ver_map in [verts_on_rejected_pb, verts_unused.as_slice()] {
            for ver_s in ver_map {
                let i_ver = self.ds().index(ver_s);
                let ver = if let Some(&sd_idx) = dm_new_sd.get(&i_ver) {
                    self.ds().shape(sd_idx).clone()
                } else {
                    ver_s.clone()
                };
                if added_sd.insert(ShapeKey(ver.clone())) {
                    a_ls.push(ver);
                }
            }
        }

        // 2. Run secondary PaveFiller on section edges + vertices
        let mut pf = PaveFiller::new();
        pf.set_is_primary(false);
        pf.set_non_destructive(self.non_destructive);
        pf.set_run_parallel(self.options.run_parallel());
        pf.set_arguments(a_ls.clone());
        pf.perform();
        if pf.has_errors() {
            self.options.add_error(AlertKind::PostTreatFF);
            return;
        }

        let mut mcb_tol: HashMap<u64, f64> = HashMap::new();
        let mut mepb: HashMap<i32, PaveBlockHandle> = HashMap::new();
        let mut qi = 0usize;
        while qi < a_ls.len() {
            let sx = a_ls[qi].clone();
            qi += 1;
            if sx.shape_type() == ShapeEnum::Compound {
                let mut it_c = TopoIterator::new(&sx, false, false);
                while it_c.more() {
                    a_ls.push(it_c.value().clone());
                    it_c.next();
                }
                continue;
            }
            let n_sx = pf.ds().index(&sx);
            if n_sx < 0 {
                continue;
            }
            let s_type = pf.ds().shape_info(n_sx).shape_type();

            if s_type == ShapeEnum::Vertex {
                let is_ip = mscpb.contains(&sx);
                let av = if let Some(n_vsd) = pf.ds().has_shape_sd(n_sx) {
                    pf.ds().shape(n_vsd).clone()
                } else {
                    sx.clone()
                };
                let mut iv = self.ds().index(&av);
                if iv < 0 {
                    iv = append_shape_to_ds(self, &av, ShapeEnum::Vertex);
                }
                if !is_ip {
                    let old_idx = self.ds().index(&sx);
                    if old_idx >= 0 {
                        let old_sd = self.ds().get_same_domain_index(old_idx);
                        let iv_sd = self.ds().get_same_domain_index(iv);
                        if old_sd != iv_sd {
                            dm_new_sd.insert(old_sd, iv_sd);
                            self.ds_mut().add_shape_sd(old_sd, iv_sd);
                        }
                    }
                } else if let Some(cpb) = mscpb.get(&sx) {
                    let ix = cpb.index_interf() as usize;
                    let ip = cpb.index() as usize;
                    self.ds_mut().change_interf_ff()[ix].change_points()[ip].set_index(iv);
                }
            } else if s_type == ShapeEnum::Edge {
                let has_pbs = pf.ds().has_pave_blocks(n_sx);
                let Some(cpb) = mscpb.get(&sx) else {
                    continue;
                };
                let ix = cpb.index_interf() as usize;
                let ic = cpb.index() as usize;
                let Some(pb1) = cpb.pave_block1().cloned() else {
                    continue;
                };
                let b_old = pb1.borrow().has_edge();
                if b_old {
                    dm_ex_edges.entry(pb1.id()).or_default();
                }

                if !has_pbs {
                    if b_old {
                        dm_ex_edges.entry(pb1.id()).or_default().push(pb1);
                    } else {
                        let ie = append_shape_to_ds(self, &sx, ShapeEnum::Edge);
                        pb1.borrow_mut().set_edge(ie);
                    }
                    continue;
                }

                let lpbx: Vec<PaveBlockHandle> = pf.ds().pave_blocks(n_sx).to_vec();
                let nb_lpbx = lpbx.len();
                if nb_lpbx == 0 || (nb_lpbx == 1 && !lpbx[0].borrow().has_shrunk_data()) {
                    let pb1_id = pb1.id();
                    self.ds_mut().change_interf_ff()[ix].change_curves()[ic]
                        .change_pave_blocks()
                        .retain(|p| p.id() != pb1_id);
                    let mut it_v = TopoIterator::new(&sx, false, false);
                    while it_v.more() {
                        a_ls.push(it_v.value().clone());
                        it_v.next();
                    }
                    continue;
                }

                if !b_old {
                    let pb1_id = pb1.id();
                    self.ds_mut().change_interf_ff()[ix].change_curves()[ic]
                        .change_pave_blocks()
                        .retain(|p| p.id() != pb1_id);
                }

                let (p1_orig, p2_orig) = (*pb1.borrow().pave1(), *pb1.borrow().pave2());
                let orig_edge_of_pb1 = pb1.borrow().original_edge();

                for pbx in lpbx {
                    let pbrx = pf.ds().real_pave_block(&pbx);
                    let paves_x = [*pbx.borrow().pave1(), *pbx.borrow().pave2()];
                    let paves_orig = [&p1_orig, &p2_orig];
                    for j in 0..2 {
                        let nv = paves_x[j].index();
                        let av = pf.ds().shape(nv).clone();
                        let mut iv = self.ds().index(&av);
                        if iv < 0 {
                            iv = append_shape_to_ds(self, &av, ShapeEnum::Vertex);
                        }
                        let p_orig = paves_orig[j];
                        let p_orig_sd = self.ds().get_same_domain_index(p_orig.index());
                        let iv_sd = self.ds().get_same_domain_index(iv);
                        if p_orig_sd != iv_sd {
                            if p_orig.parameter() == paves_x[j].parameter() {
                                dm_new_sd.insert(p_orig_sd, iv_sd);
                                self.ds_mut().add_shape_sd(p_orig_sd, iv_sd);
                            } else {
                                let v_pave = self.ds().shape(p_orig.index()).clone();
                                let n_vnew = pf.ds().index(&v_pave);
                                if n_vnew >= 0 && pf.ds().has_shape_sd(n_vnew) == Some(nv) {
                                    dm_new_sd.insert(p_orig_sd, iv_sd);
                                    self.ds_mut().add_shape_sd(p_orig_sd, iv_sd);
                                }
                            }
                        }
                    }

                    let edge_rx = pbrx.borrow().edge();
                    let ae = pf.ds().shape(edge_rx).clone();
                    let mut ie = self.ds().index(&ae);
                    if ie < 0 {
                        ie = append_shape_to_ds(self, &ae, ShapeEnum::Edge);
                    }

                    if let Some(cb) = pf.ds().common_block(&pbrx) {
                        let cb_id = cb.borrow().id();
                        let tol_cb = if let Some(&t) = mcb_tol.get(&cb_id) {
                            t
                        } else {
                            let t = AlgoToolsBOP::compute_tolerance_of_cb(
                                &cb,
                                pf.ds.as_ref().expect("PaveFiller DS initialized"),
                                &mut pf.context,
                            );
                            mcb_tol.insert(cb_id, t);
                            t
                        };
                        let nc = &mut self.ds_mut().change_interf_ff()[ix].change_curves()[ic];
                        if nc.tolerance() < tol_cb {
                            nc.set_tolerance(tol_cb);
                        }
                    }

                    let pbc = mepb
                        .entry(ie)
                        .or_insert_with(|| {
                            let mut pave_r1 = *pbrx.borrow().pave1();
                            let mut pave_r2 = *pbrx.borrow().pave2();
                            let s1 = pf.ds().shape(pave_r1.index()).clone();
                            let s2 = pf.ds().shape(pave_r2.index()).clone();
                            pave_r1.set_index(self.ds().get_same_domain_index(self.ds().index(&s1)));
                            pave_r2.set_index(self.ds().get_same_domain_index(self.ds().index(&s2)));
                            let npb = PaveBlockHandle::new();
                            {
                                let mut b = npb.borrow_mut();
                                b.set_pave1(pave_r1);
                                b.set_pave2(pave_r2);
                                b.set_edge(ie);
                            }
                            npb
                        })
                        .clone();

                    if b_old {
                        pbc.borrow_mut().set_original_edge(orig_edge_of_pb1);
                        dm_ex_edges.entry(pb1.id()).or_default().push(pbc);
                    } else {
                        self.ds_mut().change_interf_ff()[ix].change_curves()[ic]
                            .change_pave_blocks()
                            .push(pbc);
                    }
                }
            }
        }

        // Flatten chained SD mappings (resolving full chains with cycle safety)
        let keys: Vec<i32> = dm_new_sd.keys().copied().collect();
        for k in keys {
            let resolved = self.ds().get_same_domain_index(k);
            if resolved != k {
                dm_new_sd.insert(k, resolved);
                self.ds_mut().add_shape_sd(k, resolved);
            } else {
                dm_new_sd.remove(&k);
            }
        }
    }

    /// `BOPAlgo_PaveFiller::UpdateExistingPaveBlocks`.
    pub(crate) fn update_existing_pave_blocks(
        &mut self,
        pbf: &PaveBlockHandle,
        lpb: &mut Vec<PaveBlockHandle>,
        pb_faces_map: &PbFacesMap,
    ) {
        if lpb.is_empty() {
            return;
        }
        let cb1_opt = self.ds().common_block(pbf);
        let b_cb = cb1_opt.is_some();
        let lpb1: Vec<PaveBlockHandle> = if let Some(ref cb1) = cb1_opt {
            cb1.borrow().pave_blocks().to_vec()
        } else {
            vec![pbf.clone()]
        };

        // 1. Remove old pave blocks
        for pb1 in &lpb1 {
            let ne = pb1.borrow().original_edge();
            let pb1_id = pb1.id();
            self.ds_mut()
                .change_pave_blocks(ne)
                .retain(|p| p.id() != pb1_id);
        }

        // 2. Insert updated pave blocks (rebuilding common blocks if needed)
        if let Some(ref cb1) = cb1_opt {
            let faces: Vec<i32> = cb1.borrow().faces().to_vec();
            let mut lpb_new: Vec<PaveBlockHandle> = Vec::with_capacity(lpb.len());
            for pb_val in lpb.iter() {
                let p_val = [*pb_val.borrow().pave1(), *pb_val.borrow().pave2()];
                let pb_val_orig = pb_val.borrow().original_edge();
                let pb_val_edge = pb_val.borrow().edge();
                let cb_new = CommonBlockHandle::new();
                for pb2 in &lpb1 {
                    let ne = pb2.borrow().original_edge();
                    let h = PaveBlockHandle::new();
                    if pb_val_orig == ne {
                        let mut b = h.borrow_mut();
                        b.set_pave1(p_val[0]);
                        b.set_pave2(p_val[1]);
                    } else {
                        let pb2_p1 = *pb2.borrow().pave1();
                        let pb2_p2 = *pb2.borrow().pave2();
                        let mut pave = [Pave::default(), Pave::default()];
                        if p_val[0].index() == p_val[1].index() && pb2_p1.index() == pb2_p2.index() {
                            pave[0] = Pave::from(p_val[0].index(), pb2_p1.parameter());
                            pave[1] = Pave::from(p_val[1].index(), pb2_p2.parameter());
                        } else {
                            for i in 0..2 {
                                let nv = p_val[i].index();
                                let param = if nv == pb2_p1.index() {
                                    pb2_p1.parameter()
                                } else if nv == pb2_p2.index() {
                                    pb2_p2.parameter()
                                } else {
                                    let v_opt = self.ds().shape(nv).as_vertex();
                                    let e_opt = self.ds().shape(ne).as_edge();
                                    let fuzz = self.options.fuzzy_value();
                                    let projected = match (v_opt.as_ref(), e_opt.as_ref()) {
                                        (Some(v), Some(e)) => self
                                            .context
                                            .compute_ve(v, e, fuzz)
                                            .ok()
                                            .and_then(|(err, t, _)| (err == 0).then_some(t)),
                                        _ => None,
                                    };
                                    if let Some(t) = projected {
                                        t
                                    } else {
                                        let p = v_opt.as_ref().map(bt::pnt).unwrap_or_default();
                                        let p1 = self
                                            .ds()
                                            .shape(pb2_p1.index())
                                            .as_vertex()
                                            .map(|v| bt::pnt(&v))
                                            .unwrap_or_default();
                                        let p2 = self
                                            .ds()
                                            .shape(pb2_p2.index())
                                            .as_vertex()
                                            .map(|v| bt::pnt(&v))
                                            .unwrap_or_default();
                                        if p.square_distance(&p1) < p.square_distance(&p2) {
                                            pb2_p1.parameter()
                                        } else {
                                            pb2_p2.parameter()
                                        }
                                    }
                                };
                                pave[i] = Pave::from(nv, param);
                            }
                        }
                        if pave[1].parameter() < pave[0].parameter() {
                            pave.swap(0, 1);
                        }
                        let mut b = h.borrow_mut();
                        b.set_pave1(pave[0]);
                        b.set_pave2(pave[1]);
                    }
                    {
                        let mut b = h.borrow_mut();
                        b.set_edge(pb_val_edge);
                        b.set_original_edge(ne);
                    }
                    cb_new.borrow_mut().add_pave_block(h.clone());
                    self.ds_mut().set_common_block(&h, cb_new.clone());
                    self.ds_mut().change_pave_blocks(ne).push(h);
                }
                cb_new.borrow_mut().set_faces(faces.clone());
                let first = cb_new.borrow().pave_blocks()[0].clone();
                lpb_new.push(first);
            }
            *lpb = lpb_new;
        } else {
            let ne = pbf.borrow().original_edge();
            self.ds_mut()
                .change_pave_blocks(ne)
                .extend(lpb.iter().cloned());
        }

        let _ = b_cb;

        // 3. Project onto any additional faces from pb_faces_map
        let Some(lfaces) = pb_faces_map.get(&pbf.id()).cloned() else {
            return;
        };
        let fuzz = self.options.fuzzy_value();
        for nf in lfaces {
            let Some(f) = self.ds().shape(nf).as_face() else {
                continue;
            };
            for pb in lpb.iter() {
                let already = self
                    .ds()
                    .face_info(nf)
                    .map(|fi| {
                        fi.pave_blocks_on().contains(pb) || fi.pave_blocks_in().contains(pb)
                    })
                    .unwrap_or(false);
                if already {
                    continue;
                }
                let ne_e = pb.borrow().edge();
                let Some(e) = self.ds().shape(ne_e).as_edge() else {
                    continue;
                };
                let (t1, t2) = pb.borrow().range();
                let mut ef = EdgeFace::new();
                ef.set_edge(e);
                ef.set_face(f.clone());
                ef.set_fuzzy_value(fuzz);
                ef.set_range(Range::new(t1, t2));
                if ef.perform(&mut self.context).is_err() || !ef.is_done() {
                    continue;
                }
                let cprts = ef.common_parts();
                let coincide = cprts.len() == 1 && cprts[0].shape_type() == ShapeEnum::Edge;
                if coincide {
                    let cb = if let Some(existing) = self.ds().common_block(pb) {
                        existing
                    } else {
                        let new_cb = CommonBlockHandle::new();
                        new_cb.borrow_mut().add_pave_block(pb.clone());
                        self.ds_mut().set_common_block(pb, new_cb.clone());
                        new_cb
                    };
                    cb.borrow_mut().add_face(nf);
                    self.ds_mut()
                        .change_face_info(nf)
                        .change_pave_blocks_in()
                        .add(pb.clone());
                }
            }
        }
    }

    /// `BOPAlgo_PaveFiller::UpdateFaceInfo`.
    pub(crate) fn update_face_info(
        &mut self,
        dme: &mut DmExEdges,
        dmv: &BTreeMap<i32, i32>,
        pb_faces_map: &PbFacesMap,
    ) {
        let mut mf: BTreeSet<i32> = BTreeSet::new();
        let mut an_edge_lpb: BTreeMap<i32, Vec<PaveBlockHandle>> = BTreeMap::new();
        let nb_ff = self.ds().interf_ff().len();

        // 1. Sections (curves, points)
        for i in 0..nb_ff {
            let (nf1, nf2, nb_c) = {
                let ff = &self.ds().interf_ff()[i];
                (ff.index1(), ff.index2(), ff.curves().len())
            };
            for j in 0..nb_c {
                let lpbc: Vec<PaveBlockHandle> =
                    self.ds().interf_ff()[i].curves()[j].pave_blocks().to_vec();
                let mut kept: Vec<PaveBlockHandle> = Vec::with_capacity(lpbc.len());
                for pb in lpbc {
                    if let Some(mut lpb) = dme.remove(&pb.id()) {
                        self.update_existing_pave_blocks(&pb, &mut lpb, pb_faces_map);
                        for p in &lpb {
                            let ne = p.borrow().edge();
                            an_edge_lpb.entry(ne).or_default().push(p.clone());
                        }
                        dme.insert(pb.id(), lpb);
                        continue;
                    }
                    self.ds_mut()
                        .change_face_info(nf1)
                        .change_pave_blocks_sc()
                        .add(pb.clone());
                    self.ds_mut()
                        .change_face_info(nf2)
                        .change_pave_blocks_sc()
                        .add(pb.clone());
                    let ne = pb.borrow().edge();
                    an_edge_lpb.entry(ne).or_default().push(pb.clone());
                    kept.push(pb);
                }
                self.ds_mut().change_interf_ff()[i].change_curves()[j].set_pave_blocks(kept);
            }

            let pts: Vec<i32> = self.ds().interf_ff()[i]
                .points()
                .iter()
                .map(|p| p.index())
                .filter(|&nv| nv >= 0)
                .collect();
            for nv in pts {
                self.ds_mut()
                    .change_face_info(nf1)
                    .change_vertices_sc()
                    .insert(nv);
                self.ds_mut()
                    .change_face_info(nf2)
                    .change_vertices_sc()
                    .insert(nv);
            }
            mf.insert(nf1);
            mf.insert(nf2);
        }

        // Unify pave blocks sharing the same edge index via CommonBlocks
        let mut b_new_cb = false;
        for lpb in an_edge_lpb.into_values() {
            if lpb.len() <= 1 {
                continue;
            }
            b_new_cb = true;
            let mut cb_opt: Option<CommonBlockHandle> = None;
            let mut mfaces: BTreeSet<i32> = BTreeSet::new();
            let mut mpbs = IndexedPbSet::new();
            for pb in &lpb {
                mpbs.add(pb.clone());
                if let Some(pb_cb) = self.ds().common_block(pb) {
                    for p in pb_cb.borrow().pave_blocks() {
                        mpbs.add(p.clone());
                    }
                    for &f in pb_cb.borrow().faces() {
                        mfaces.insert(f);
                    }
                    if cb_opt.is_none() {
                        cb_opt = Some(pb_cb);
                    }
                }
            }
            if let Some(cb) = cb_opt {
                let all_pbs: Vec<PaveBlockHandle> = mpbs.iter().cloned().collect();
                for p in &all_pbs {
                    self.ds_mut().set_common_block(p, cb.clone());
                }
                cb.borrow_mut().set_pave_blocks(&all_pbs);
                cb.borrow_mut()
                    .set_faces(mfaces.into_iter().collect());
            } else {
                let cb = CommonBlockHandle::new();
                cb.borrow_mut().set_pave_blocks(&lpb);
                for pb in &lpb {
                    self.ds_mut().set_common_block(pb, cb.clone());
                }
            }
        }

        let b_verts = !dmv.is_empty();
        let b_edges = !dme.is_empty() || b_new_cb;
        if !b_verts && !b_edges {
            return;
        }

        // 2. Update FaceInfo across all touched faces
        for nf in mf {
            if b_verts {
                let fi = self.ds_mut().change_face_info(nf);
                for (&nv1, &nv2) in dmv {
                    if fi.change_vertices_on().remove(&nv1) {
                        fi.change_vertices_on().insert(nv2);
                    }
                    if fi.change_vertices_in().remove(&nv1) {
                        fi.change_vertices_in().insert(nv2);
                    }
                }
            }
            if b_edges {
                let mut mpb_fence: HashSet<u64> = HashSet::new();
                for kind in 0..3 {
                    let old: Vec<PaveBlockHandle> = {
                        let fi = self.ds_mut().change_face_info(nf);
                        let set = match kind {
                            0 => fi.change_pave_blocks_on(),
                            1 => fi.change_pave_blocks_in(),
                            _ => fi.change_pave_blocks_sc(),
                        };
                        let v = set.iter().cloned().collect();
                        set.clear();
                        v
                    };
                    let mut next: Vec<PaveBlockHandle> = Vec::with_capacity(old.len());
                    for pb in old {
                        if let Some(lpb) = dme.get(&pb.id()).filter(|v| !v.is_empty()) {
                            for pb1 in lpb {
                                let pbr = self.ds().real_pave_block(pb1);
                                if mpb_fence.insert(pbr.id()) {
                                    next.push(pbr);
                                }
                            }
                        } else {
                            let pbr = self.ds().real_pave_block(&pb);
                            if mpb_fence.insert(pbr.id()) {
                                next.push(pbr);
                            }
                        }
                    }
                    let fi = self.ds_mut().change_face_info(nf);
                    let set = match kind {
                        0 => fi.change_pave_blocks_on(),
                        1 => fi.change_pave_blocks_in(),
                        _ => fi.change_pave_blocks_sc(),
                    };
                    for p in next {
                        set.add(p);
                    }
                }
            }
        }
    }

    /// `BOPAlgo_PaveFiller::UpdatePaveBlocks`.
    pub(crate) fn update_pave_blocks(&mut self, dm_new_sd: &BTreeMap<i32, i32>) {
        if dm_new_sd.is_empty() {
            return;
        }
        let mut all_pbs: Vec<PaveBlockHandle> = Vec::new();
        {
            let ds = self.ds();
            for ff in ds.interf_ff() {
                for nc in ff.curves() {
                    all_pbs.extend(nc.pave_blocks().iter().cloned());
                }
            }
            for lpb in ds.pave_blocks_pool() {
                all_pbs.extend(lpb.iter().cloned());
            }
        }

        let mut fence: HashSet<u64> = HashSet::new();
        let mut micro_edges: BTreeSet<i32> = BTreeSet::new();

        for mut pb in all_pbs {
            let cb_opt = self.ds().common_block(&pb);
            if let Some(ref cb) = cb_opt {
                pb = cb.borrow().pave_block1().clone();
            }
            if !fence.insert(pb.id()) {
                continue;
            }
            let (mut nv0, mut nv1) = pb.borrow().indices();
            let (t0, t1) = pb.borrow().range();
            let was_regular = nv0 != nv1;
            let mut rebuild = false;
            if let Some(&sd0) = dm_new_sd.get(&nv0) {
                nv0 = sd0;
                pb.borrow_mut().set_pave1(Pave::from(nv0, t0));
                rebuild = true;
            }
            if let Some(&sd1) = dm_new_sd.get(&nv1) {
                nv1 = sd1;
                pb.borrow_mut().set_pave2(Pave::from(nv1, t1));
                rebuild = true;
            }
            if rebuild {
                let mut ne = pb.borrow().edge();
                if ne < 0 {
                    ne = pb.borrow().original_edge();
                }
                let is_deg = self.ds().shape_info(ne).has_flag();
                if was_regular && !is_deg && nv0 == nv1 {
                    self.fill_shrunk_data(&pb);
                    if !pb.borrow().has_shrunk_data() {
                        micro_edges.insert(ne);
                        continue;
                    }
                }
                if let Some(n_sp) = self.split_edge(ne, nv0, t0, nv1, t1) {
                    if let Some(cb) = cb_opt {
                        cb.borrow_mut().set_edge(n_sp);
                    } else {
                        pb.borrow_mut().set_edge(n_sp);
                    }
                }
            }
        }

        if !micro_edges.is_empty() {
            self.remove_pave_blocks(&micro_edges);
        }
    }

    /// `BOPAlgo_PaveFiller::PutSEInOtherFaces`.
    pub(crate) fn put_se_in_other_faces(&mut self) {
        let mut set = IndexedPbSet::new();
        {
            let ds = self.ds();
            for ff in ds.interf_ff() {
                for nc in ff.curves() {
                    for pb in nc.pave_blocks() {
                        set.add(pb.clone());
                    }
                }
            }
        }
        let all: Vec<PaveBlockHandle> = set.iter().cloned().collect();
        self.force_interf_ef_pbs(&all, false);
    }
}
