//! Port of `BOPDS_DS.{hxx,lxx,cxx}` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use occt_geom::GeomCurve;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use occt_bnd::BndBox;
use occt_brepadaptor::BRepAdaptorCurve;
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_extrema2::brep_bnd;
use occt_gp::precision;
use occt_inttools::tools::Tools as IntTools;
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Orientation, Shape, ShapeEnum, Vertex};

use crate::bopds::common_block::CommonBlockHandle;
use crate::bopds::face_info::{FaceInfo, IndexedPbSet};
use crate::bopds::index_range::IndexRange;
use crate::bopds::interf::{
    InterfEE, InterfEF, InterfEZ, InterfFF, InterfFZ, InterfVE, InterfVF, InterfVV, InterfVZ,
    InterfZZ,
};
use crate::bopds::pair::Pair;
use crate::bopds::pave::Pave;
use crate::bopds::pave_block::PaveBlockHandle;
use crate::bopds::shape_info::ShapeInfo;
use crate::boptools::algo_tools::AlgoTools;

/// The shape records' storage: blocks of a fixed size, as OCCT's NCollection_Vector holds them.
/// The table grows all through an operation (split edges, new faces), and a single vector would
/// double at each step: copying every record, and holding up to twice the memory needed.
struct Lines {
    blocks: Vec<Vec<ShapeInfo>>,
    len: usize,
}

impl Lines {
    const BLOCK: usize = 1024;

    fn new() -> Self {
        Lines {
            blocks: Vec::new(),
            len: 0,
        }
    }
    #[inline]
    fn len(&self) -> usize {
        self.len
    }
    fn push(&mut self, si: ShapeInfo) {
        if self.len.is_multiple_of(Self::BLOCK) {
            self.blocks.push(Vec::with_capacity(Self::BLOCK));
        }
        self.blocks.last_mut().unwrap().push(si);
        self.len += 1;
    }
    fn clear(&mut self) {
        self.blocks.clear();
        self.len = 0;
    }
}

impl std::ops::Index<usize> for Lines {
    type Output = ShapeInfo;
    #[inline]
    fn index(&self, i: usize) -> &ShapeInfo {
        &self.blocks[i / Self::BLOCK][i % Self::BLOCK]
    }
}

impl std::ops::IndexMut<usize> for Lines {
    #[inline]
    fn index_mut(&mut self, i: usize) -> &mut ShapeInfo {
        &mut self.blocks[i / Self::BLOCK][i % Self::BLOCK]
    }
}

/// Data structure for Boolean Operations (`BOPDS_DS`).
pub struct DS {
    arguments: Vec<Shape>,
    nb_source_shapes: usize,
    ranges: Vec<IndexRange>,
    lines: Lines,
    /// Keyed by same-shape identity `(tshape_ptr, location_hash)` via `ShapeMapHasher`.
    map_shape_index: HashMap<ShapeKey, i32>,
    pave_blocks_pool: Vec<Vec<PaveBlockHandle>>,
    /// Maps `PaveBlockHandle.id()` -> `CommonBlockHandle`.
    map_pb_cb: HashMap<u64, CommonBlockHandle>,
    face_info_pool: Vec<FaceInfo>,
    shapes_sd: BTreeMap<i32, i32>,
    map_ve: BTreeMap<i32, Vec<i32>>,
    interf_tb: HashSet<Pair>,
    interf_vv: Vec<InterfVV>,
    interf_ve: Vec<InterfVE>,
    interf_vf: Vec<InterfVF>,
    interf_ee: Vec<InterfEE>,
    interf_ef: Vec<InterfEF>,
    interf_ff: Vec<InterfFF>,
    interf_vz: Vec<InterfVZ>,
    interf_ez: Vec<InterfEZ>,
    interf_fz: Vec<InterfFZ>,
    interf_zz: Vec<InterfZZ>,
    interfered: BTreeSet<i32>,
}

/// Hash key matching OCCT's `TopTools_ShapeMapHasher` (`IsSame`, ignoring orientation).
#[derive(Clone, Debug)]
struct ShapeKey(Shape);

impl PartialEq for ShapeKey {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.0.is_same(&other.0)
    }
}

impl Eq for ShapeKey {}

impl std::hash::Hash for ShapeKey {
    #[inline]
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        self.0.hash_same(state);
    }
}

impl Default for DS {
    fn default() -> Self {
        Self::new()
    }
}

impl DS {
    pub const fn nb_interf_types() -> usize {
        10
    }

    pub fn new() -> Self {
        Self {
            arguments: Vec::new(),
            nb_source_shapes: 0,
            ranges: Vec::new(),
            lines: Lines::new(),
            map_shape_index: HashMap::new(),
            pave_blocks_pool: Vec::new(),
            map_pb_cb: HashMap::new(),
            face_info_pool: Vec::new(),
            shapes_sd: BTreeMap::new(),
            map_ve: BTreeMap::new(),
            interf_tb: HashSet::new(),
            interf_vv: Vec::new(),
            interf_ve: Vec::new(),
            interf_vf: Vec::new(),
            interf_ee: Vec::new(),
            interf_ef: Vec::new(),
            interf_ff: Vec::new(),
            interf_vz: Vec::new(),
            interf_ez: Vec::new(),
            interf_fz: Vec::new(),
            interf_zz: Vec::new(),
            interfered: BTreeSet::new(),
        }
    }

    pub fn clear(&mut self) {
        self.nb_source_shapes = 0;
        self.arguments.clear();
        self.ranges.clear();
        self.lines.clear();
        self.map_shape_index.clear();
        self.pave_blocks_pool.clear();
        self.face_info_pool.clear();
        self.shapes_sd.clear();
        self.map_ve.clear();
        self.map_pb_cb.clear();
        self.interf_tb.clear();
        self.interf_vv.clear();
        self.interf_ve.clear();
        self.interf_vf.clear();
        self.interf_ee.clear();
        self.interf_ef.clear();
        self.interf_ff.clear();
        self.interf_vz.clear();
        self.interf_ez.clear();
        self.interf_fz.clear();
        self.interf_zz.clear();
        self.interfered.clear();
    }

    pub fn set_arguments(&mut self, args: Vec<Shape>) {
        self.arguments = args;
    }

    pub fn arguments(&self) -> &[Shape] {
        &self.arguments
    }

    #[inline]
    pub fn nb_shapes(&self) -> usize {
        self.lines.len()
    }

    #[inline]
    pub fn nb_source_shapes(&self) -> usize {
        self.nb_source_shapes
    }

    #[inline]
    pub fn nb_ranges(&self) -> usize {
        self.ranges.len()
    }

    #[inline]
    pub fn range(&self, index: usize) -> &IndexRange {
        &self.ranges[index]
    }

    pub fn rank(&self, index: i32) -> i32 {
        for (i, r) in self.ranges.iter().enumerate() {
            if r.contains(index) {
                return i as i32;
            }
        }
        -1
    }

    #[inline]
    pub fn is_new_shape(&self, index: i32) -> bool {
        index as usize >= self.nb_source_shapes
    }

    pub fn append_shape_info(&mut self, si: ShapeInfo) -> i32 {
        let shape = si.shape().cloned();
        let idx = self.lines.len() as i32;
        self.lines.push(si);
        if let Some(s) = shape {
            self.map_shape_index.insert(ShapeKey(s), idx);
        }
        idx
    }

    pub fn append(&mut self, s: Shape) -> i32 {
        let mut si = ShapeInfo::new();
        si.set_shape(s.clone());
        let idx = self.lines.len() as i32;
        self.lines.push(si);
        self.map_shape_index.insert(ShapeKey(s), idx);
        idx
    }

    #[inline]
    pub fn shape_info(&self, index: i32) -> &ShapeInfo {
        &self.lines[index as usize]
    }

    #[inline]
    pub fn change_shape_info(&mut self, index: i32) -> &mut ShapeInfo {
        &mut self.lines[index as usize]
    }

    #[inline]
    pub fn shape(&self, index: i32) -> &Shape {
        self.lines[index as usize].shape_unwrap()
    }

    pub fn index(&self, s: &Shape) -> i32 {
        self.map_shape_index
            .get(&ShapeKey(s.clone()))
            .copied()
            .unwrap_or(-1)
    }

    /// Initializes the data structure for the arguments (`BOPDS_DS::Init`).
    pub fn init(&mut self, fuzz: f64) {
        self.init_with(fuzz, false);
    }

    /// `init`; with `parallel` the boxes of the edges and faces are worked out on several threads.
    pub fn init_with(&mut self, fuzz: f64, parallel: bool) {
        if self.arguments.is_empty() {
            return;
        }
        let args = self.arguments.clone();
        self.ranges.reserve(args.len());

        let mut i1 = 0i32;
        for s in &args {
            if self.map_shape_index.contains_key(&ShapeKey(s.clone())) {
                continue;
            }
            let root_idx = self.append(s.clone());
            self.init_shape(root_idx, s);
            let i2 = self.nb_shapes() as i32 - 1;
            self.ranges.push(IndexRange::from_indices(i1, i2));
            i1 = i2 + 1;
        }

        self.nb_source_shapes = self.nb_shapes();

        let additional_tol = fuzz.max(precision::confusion()) * 0.5;
        let _vc = self.prepare_vertices(additional_tol);
        let ec = self.prepare_edges(additional_tol, parallel);
        let fc = self.prepare_faces(additional_tol, parallel);
        let _sc = self.prepare_solids();

        self.build_vertex_edge_map();

        self.pave_blocks_pool.reserve(ec);
        self.face_info_pool.reserve(fc);
    }

    fn init_shape(&mut self, shape_info_idx: i32, s: &Shape) {
        self.lines[shape_info_idx as usize].set_shape_type(s.shape_type());
        let mut existing: HashSet<i32> = HashSet::new();

        for sub in s.children(true, true) {
            let key = ShapeKey(sub.clone());
            let sub_idx = if let Some(&ex) = self.map_shape_index.get(&key) {
                ex
            } else {
                let idx = self.append(sub.clone());
                self.init_shape(idx, &sub);
                idx
            };
            if existing.insert(sub_idx) {
                self.lines[shape_info_idx as usize]
                    .change_sub_shapes()
                    .push(sub_idx);
            }
        }
    }

    pub fn has_interf_shape_sub_shapes(
        &self,
        index1: i32,
        index2: i32,
        any_interference: bool,
    ) -> bool {
        let subs = self.shape_info(index2).sub_shapes();
        if any_interference {
            subs.iter().any(|&sub| self.has_interf(index1, sub))
        } else {
            subs.iter().all(|&sub| self.has_interf(index1, sub))
        }
    }

    pub fn has_interf_sub_shapes(&self, index1: i32, index2: i32) -> bool {
        self.shape_info(index1)
            .sub_shapes()
            .iter()
            .any(|&sub| self.has_interf_shape_sub_shapes(sub, index2, true))
    }

    #[inline]
    pub fn pave_blocks_pool(&self) -> &[Vec<PaveBlockHandle>] {
        &self.pave_blocks_pool
    }

    #[inline]
    pub fn change_pave_blocks_pool(&mut self) -> &mut Vec<Vec<PaveBlockHandle>> {
        &mut self.pave_blocks_pool
    }

    #[inline]
    pub fn has_pave_blocks(&self, index: i32) -> bool {
        self.shape_info(index).has_reference()
    }

    pub fn pave_blocks(&self, index: i32) -> &[PaveBlockHandle] {
        if self.has_pave_blocks(index) {
            &self.pave_blocks_pool[self.shape_info(index).reference() as usize]
        } else {
            &[]
        }
    }

    pub fn change_pave_blocks(&mut self, index: i32) -> &mut Vec<PaveBlockHandle> {
        if !self.lines[index as usize].has_reference() {
            self.init_pave_blocks(index);
        }
        if !self.lines[index as usize].has_reference() {
            // Edge has no vertices: push empty list and keep behavior safe.
            let pool_idx = self.pave_blocks_pool.len();
            self.pave_blocks_pool.push(Vec::new());
            self.lines[index as usize].set_reference(pool_idx as i32);
        }
        let r = self.lines[index as usize].reference() as usize;
        &mut self.pave_blocks_pool[r]
    }

    fn init_pave_blocks(&mut self, edge_index: i32) {
        let edge_shape = self.lines[edge_index as usize].shape_unwrap().clone();
        let Some(edge) = edge_shape.as_edge() else {
            return;
        };
        let vertex_indices = self.lines[edge_index as usize].sub_shapes().to_vec();
        if vertex_indices.is_empty() {
            return;
        }
        let edge_has_flag = self.lines[edge_index as usize].has_flag();

        let pb = PaveBlockHandle::new();
        pb.borrow_mut().set_original_edge(edge_index);

        if edge.orientation() != Orientation::Internal {
            for &v_idx_raw in &vertex_indices {
                let v_info = &self.lines[v_idx_raw as usize];
                let v_shape = v_info.shape_unwrap().clone();
                let Some(mut v) = v_shape.as_vertex() else {
                    continue;
                };
                let v_param = if v_info.has_flag() {
                    compute_parameter(&v, &edge)
                } else {
                    bt::parameter(&v, &edge).unwrap_or(0.0)
                };
                let v_idx = self.get_same_domain_index(v_idx_raw);
                let pave = Pave::from(v_idx, v_param);
                if edge_has_flag {
                    pb.borrow_mut().append_ext_pave1(pave);
                } else {
                    pb.borrow_mut().append_ext_pave(pave);
                }

                if vertex_indices.len() == 1 {
                    let rev_ori = v.orientation().reverse();
                    v.set_orientation(rev_ori);
                    let rev_param = bt::parameter(&v, &edge).unwrap_or(v_param);
                    pb.borrow_mut()
                        .append_ext_pave1(Pave::from(v_idx, rev_param));
                }
            }
        } else {
            for sub in edge_shape.children(false, true) {
                if let Some(v) = sub.as_vertex() {
                    let v_idx_raw = self.index(&sub);
                    let v_has_flag = self.lines[v_idx_raw as usize].has_flag();
                    let v_param = if v_has_flag {
                        compute_parameter(&v, &edge)
                    } else {
                        bt::parameter(&v, &edge).unwrap_or(0.0)
                    };
                    let v_idx = self.get_same_domain_index(v_idx_raw);
                    pb.borrow_mut().append_ext_pave1(Pave::from(v_idx, v_param));
                }
            }
        }

        let mut list = Vec::new();
        pb.borrow_mut().update(&mut list, false);
        let pool_idx = self.pave_blocks_pool.len();
        self.pave_blocks_pool.push(list);
        self.lines[edge_index as usize].set_reference(pool_idx as i32);
    }

    pub fn update_pave_blocks(&mut self) {
        for pb_list in &mut self.pave_blocks_pool {
            let mut i = 0;
            while i < pb_list.len() {
                if !pb_list[i].borrow().is_to_update() {
                    i += 1;
                    continue;
                }
                let pb = pb_list.remove(i);
                let mut new_pbs = Vec::new();
                pb.borrow_mut().update(&mut new_pbs, true);
                pb_list.extend(new_pbs);
            }
        }
    }

    pub fn update_pave_block(&mut self, pb: &PaveBlockHandle) {
        if !pb.borrow().is_to_update() {
            return;
        }
        let orig = pb.borrow().original_edge();
        let ref_idx = self.lines[orig as usize].reference() as usize;
        let lpb = &mut self.pave_blocks_pool[ref_idx];
        if let Some(pos) = lpb.iter().position(|p| p == pb) {
            let removed = lpb.remove(pos);
            let mut new_pbs = Vec::new();
            removed.borrow_mut().update(&mut new_pbs, true);
            lpb.extend(new_pbs);
        }
    }

    pub fn update_common_block(&mut self, cb: &CommonBlockHandle, fuzz: f64) {
        let cb_pbs: Vec<PaveBlockHandle> = cb.borrow().pave_blocks().to_vec();
        if cb_pbs.is_empty() || !cb_pbs[0].borrow().is_to_update() {
            return;
        }
        let cb_faces: Vec<i32> = cb.borrow().faces().to_vec();

        // Preserve insertion order for determinism.
        let mut group_order: Vec<Pair> = Vec::new();
        let mut mpk_lpb: HashMap<Pair, Vec<PaveBlockHandle>> = HashMap::new();

        for pb_cb in &cb_pbs {
            let orig = pb_cb.borrow().original_edge();
            let ref_idx = self.lines[orig as usize].reference() as usize;
            let lpb = &mut self.pave_blocks_pool[ref_idx];
            if let Some(pos) = lpb.iter().position(|p| p == pb_cb) {
                let removed = lpb.remove(pos);
                let mut new_pbs = Vec::new();
                removed.borrow_mut().update(&mut new_pbs, true);
                for pbn in new_pbs {
                    lpb.push(pbn.clone());
                    let (n1, n2) = pbn.borrow().indices();
                    let pk = Pair::from_indices(n1, n2);
                    if let Some(entry) = mpk_lpb.get_mut(&pk) {
                        entry.push(pbn);
                    } else {
                        group_order.push(pk);
                        mpk_lpb.insert(pk, vec![pbn]);
                    }
                }
            }
        }

        for pk in group_order {
            let mut lpbx = mpk_lpb.remove(&pk).unwrap_or_default();
            while !lpbx.is_empty() {
                let mut lpbx_n: Vec<PaveBlockHandle> = Vec::new();
                let mut i = 0;
                while i < lpbx.len() {
                    if !lpbx_n.is_empty() {
                        let pbx = lpbx[i].clone();
                        let pbcx = lpbx_n[0].clone();
                        if self.check_coincidence(&pbx, &pbcx, fuzz) {
                            lpbx_n.push(lpbx.remove(i));
                            continue;
                        }
                        i += 1;
                    } else {
                        lpbx_n.push(lpbx.remove(i));
                    }
                }
                let new_cb = CommonBlockHandle::new();
                {
                    let mut cbm = new_cb.borrow_mut();
                    cbm.set_pave_blocks(&lpbx_n);
                    cbm.set_faces(cb_faces.clone());
                }
                for pbn in &lpbx_n {
                    self.set_common_block(pbn, new_cb.clone());
                }
            }
        }
    }

    pub fn real_pave_block(&self, pb: &PaveBlockHandle) -> PaveBlockHandle {
        if let Some(cb) = self.common_block(pb) {
            cb.borrow().pave_block1().clone()
        } else {
            pb.clone()
        }
    }

    pub fn is_common_block_on_edge(&self, pb: &PaveBlockHandle) -> bool {
        if let Some(cb) = self.common_block(pb) {
            cb.borrow().pave_blocks().len() > 1
        } else {
            false
        }
    }

    #[inline]
    pub fn is_common_block(&self, pb: &PaveBlockHandle) -> bool {
        self.map_pb_cb.contains_key(&pb.id())
    }

    #[inline]
    pub fn common_block(&self, pb: &PaveBlockHandle) -> Option<CommonBlockHandle> {
        self.map_pb_cb.get(&pb.id()).cloned()
    }

    #[inline]
    pub fn set_common_block(&mut self, pb: &PaveBlockHandle, cb: CommonBlockHandle) {
        self.map_pb_cb.insert(pb.id(), cb);
    }

    #[inline]
    pub fn face_info_pool(&self) -> &[FaceInfo] {
        &self.face_info_pool
    }

    #[inline]
    pub fn has_face_info(&self, index: i32) -> bool {
        self.shape_info(index).has_reference()
    }

    pub fn face_info(&self, index: i32) -> Option<&FaceInfo> {
        if !self.has_face_info(index) {
            None
        } else {
            Some(&self.face_info_pool[self.shape_info(index).reference() as usize])
        }
    }

    pub fn change_face_info(&mut self, index: i32) -> &mut FaceInfo {
        if !self.lines[index as usize].has_reference() {
            self.init_face_info(index);
        }
        let r = self.lines[index as usize].reference() as usize;
        &mut self.face_info_pool[r]
    }

    fn init_face_info(&mut self, index: i32) {
        let mut fi = FaceInfo::new();
        fi.set_index(index);
        let pool_idx = self.face_info_pool.len();
        self.face_info_pool.push(fi);
        self.lines[index as usize].set_reference(pool_idx as i32);

        self.init_face_info_in(index);
        self.update_face_info_on(index);
    }

    fn init_face_info_in(&mut self, index: i32) {
        if !self.lines[index as usize].has_reference() {
            return;
        }
        let f_shape = self.lines[index as usize].shape_unwrap().clone();
        let mut verts = Vec::new();
        for sub in f_shape.children(true, true) {
            if sub.shape_type() == ShapeEnum::Vertex {
                let v_idx = self.get_same_domain_index(self.index(&sub));
                verts.push(v_idx);
            }
        }
        let r = self.lines[index as usize].reference() as usize;
        for v in verts {
            self.face_info_pool[r].change_vertices_in().insert(v);
        }
    }

    pub fn update_face_info_in(&mut self, index: i32) {
        if !self.lines[index as usize].has_reference() {
            return;
        }
        let mut pbs_in = IndexedPbSet::new();
        let mut verts_in = BTreeSet::new();
        self.face_info_in(index, &mut pbs_in, &mut verts_in);
        let r = self.lines[index as usize].reference() as usize;
        *self.face_info_pool[r].change_pave_blocks_in() = pbs_in;
        *self.face_info_pool[r].change_vertices_in() = verts_in;
    }

    pub fn update_face_info_on(&mut self, index: i32) {
        if !self.lines[index as usize].has_reference() {
            return;
        }
        let mut pbs_on = IndexedPbSet::new();
        let mut verts_on = BTreeSet::new();
        self.face_info_on(index, &mut pbs_on, &mut verts_on);
        let r = self.lines[index as usize].reference() as usize;
        *self.face_info_pool[r].change_pave_blocks_on() = pbs_on;
        *self.face_info_pool[r].change_vertices_on() = verts_on;
    }

    pub fn face_info_on(
        &self,
        index: i32,
        mpb: &mut IndexedPbSet,
        mvp: &mut BTreeSet<i32>,
    ) {
        for &sub_idx in self.shape_info(index).sub_shapes() {
            if self.shape_info(sub_idx).shape_type() == ShapeEnum::Edge {
                for pb in self.pave_blocks(sub_idx) {
                    let (nv1, nv2) = pb.borrow().indices();
                    mvp.insert(nv1);
                    mvp.insert(nv2);
                    mpb.add(self.real_pave_block(pb));
                }
            } else {
                mvp.insert(self.get_same_domain_index(sub_idx));
            }
        }
    }

    pub fn face_info_in(
        &self,
        face_index: i32,
        pave_blocks: &mut IndexedPbSet,
        index_map: &mut BTreeSet<i32>,
    ) {
        let face = self.shape(face_index);
        for sub in face.children(true, true) {
            if sub.shape_type() == ShapeEnum::Vertex {
                let v_idx = self.get_same_domain_index(self.index(&sub));
                index_map.insert(v_idx);
            }
        }

        for vf in &self.interf_vf {
            if vf.contains(face_index) {
                let v_idx = self.get_same_domain_index(vf.opposite_index(face_index));
                index_map.insert(v_idx);
            }
        }

        for ef in &self.interf_ef {
            if !ef.contains(face_index) {
                continue;
            }
            if let Some(new_idx) = ef.get_index_new() {
                index_map.insert(self.get_same_domain_index(new_idx));
            } else {
                let opp = ef.opposite_index(face_index);
                for pb in self.pave_blocks(opp) {
                    if let Some(cb) = self.common_block(pb) {
                        if cb.borrow().contains_face(face_index) {
                            pave_blocks.add(cb.borrow().pave_block1().clone());
                        }
                    }
                }
            }
        }
    }

    pub fn update_face_info_in_set(&mut self, faces: &BTreeSet<i32>) {
        for &f_idx in faces {
            if !self.lines[f_idx as usize].has_reference() {
                let mut fi = FaceInfo::new();
                fi.set_index(f_idx);
                let pool_idx = self.face_info_pool.len();
                self.face_info_pool.push(fi);
                self.lines[f_idx as usize].set_reference(pool_idx as i32);
            }
            let r = self.lines[f_idx as usize].reference() as usize;
            self.face_info_pool[r].change_pave_blocks_in().clear();
            self.face_info_pool[r].change_vertices_in().clear();
            self.init_face_info_in(f_idx);
        }

        for vf in &self.interf_vf {
            let f_idx = vf.index2();
            if faces.contains(&f_idx) {
                let sd = self.get_same_domain_index(vf.index1());
                let r = self.lines[f_idx as usize].reference() as usize;
                self.face_info_pool[r].change_vertices_in().insert(sd);
            }
        }

        for ef in &self.interf_ef {
            let f_idx = ef.index2();
            if !faces.contains(&f_idx) {
                continue;
            }
            let r = self.lines[f_idx as usize].reference() as usize;
            if let Some(new_idx) = ef.get_index_new() {
                let sd = self.get_same_domain_index(new_idx);
                self.face_info_pool[r].change_vertices_in().insert(sd);
            } else {
                let e_idx = ef.index1();
                if self.has_pave_blocks(e_idx) {
                    let pr = self.lines[e_idx as usize].reference() as usize;
                    for pb in &self.pave_blocks_pool[pr] {
                        if let Some(cb) = self.map_pb_cb.get(&pb.id()) {
                            if cb.borrow().contains_face(f_idx) {
                                let pb1 = cb.borrow().pave_block1().clone();
                                self.face_info_pool[r].change_pave_blocks_in().add(pb1);
                            }
                        }
                    }
                }
            }
        }
    }

    pub fn update_face_info_on_set(&mut self, faces: &BTreeSet<i32>) {
        for &f_idx in faces {
            if !self.lines[f_idx as usize].has_reference() {
                let mut fi = FaceInfo::new();
                fi.set_index(f_idx);
                let pool_idx = self.face_info_pool.len();
                self.face_info_pool.push(fi);
                self.lines[f_idx as usize].set_reference(pool_idx as i32);
            }
            let mut pbs_on = IndexedPbSet::new();
            let mut verts_on = BTreeSet::new();
            self.face_info_on(f_idx, &mut pbs_on, &mut verts_on);
            let r = self.lines[f_idx as usize].reference() as usize;
            *self.face_info_pool[r].change_pave_blocks_on() = pbs_on;
            *self.face_info_pool[r].change_vertices_on() = verts_on;
        }
    }

    pub fn refine_face_info_on(&mut self) {
        let count = self.face_info_pool.len();
        for i in 0..count {
            let f_idx = self.face_info_pool[i].index();
            self.update_face_info_on(f_idx);
            let pbs_on = self.face_info_pool[i].change_pave_blocks_on();
            for idx in (0..pbs_on.len()).rev() {
                if !pbs_on.get(idx).borrow().has_edge() {
                    pbs_on.remove_at(idx);
                }
            }
        }
    }

    pub fn refine_face_info_in(&mut self) {
        for i in 0..self.nb_source_shapes {
            let si = &self.lines[i];
            if si.shape_type() != ShapeEnum::Face || !si.has_reference() {
                continue;
            }
            let r = si.reference() as usize;
            let fi = &mut self.face_info_pool[r];
            if fi.pave_blocks_in().is_empty() || fi.pave_blocks_on().is_empty() {
                continue;
            }
            let to_remove: Vec<usize> = (0..fi.pave_blocks_in().len())
                .rev()
                .filter(|&idx| fi.pave_blocks_on().contains(fi.pave_blocks_in().get(idx)))
                .collect();
            for idx in to_remove {
                fi.change_pave_blocks_in().remove_at(idx);
            }
        }
    }

    pub fn alone_vertices(&self, face_index: i32, out: &mut Vec<i32>) {
        let Some(fi) = self.face_info(face_index) else {
            return;
        };
        let mut mi = BTreeSet::new();
        for pbs in [fi.pave_blocks_in(), fi.pave_blocks_sc()] {
            for pb in pbs.iter() {
                let (nv1, nv2) = pb.borrow().indices();
                mi.insert(nv1);
                mi.insert(nv2);
            }
        }
        for vmap in [fi.vertices_in(), fi.vertices_sc()] {
            for &v_idx in vmap {
                if v_idx >= 0 && mi.insert(v_idx) {
                    out.push(v_idx);
                }
            }
        }
    }

    pub fn sub_shapes_on_in(
        &self,
        f1: i32,
        f2: i32,
        mv_on_in: &mut BTreeSet<i32>,
        mv_common: &mut BTreeSet<i32>,
        pb_on_in: &mut IndexedPbSet,
        common_pbs: &mut HashSet<PaveBlockHandle>,
    ) {
        let empty = FaceInfo::new();
        let fi1 = self.face_info(f1).unwrap_or(&empty);
        let fi2 = self.face_info(f2).unwrap_or(&empty);

        let pb_on1 = fi1.pave_blocks_on();
        let pb_in1 = fi1.pave_blocks_in();
        let pb_on2 = fi2.pave_blocks_on();
        let pb_in2 = fi2.pave_blocks_in();

        for map in [pb_on1, pb_in1, pb_on2, pb_in2] {
            for pb in map.iter() {
                pb_on_in.add(pb.clone());
                let (v1, v2) = pb.borrow().indices();
                mv_on_in.insert(v1);
                mv_on_in.insert(v2);
            }
        }

        for map in [pb_on1, pb_in1] {
            for pb in map.iter() {
                if pb_on2.contains(pb) || pb_in2.contains(pb) {
                    common_pbs.insert(pb.clone());
                    let (v1, v2) = pb.borrow().indices();
                    mv_common.insert(v1);
                    mv_common.insert(v2);
                }
            }
        }

        for vset in [fi1.vertices_on(), fi1.vertices_in()] {
            for &v in vset {
                mv_on_in.insert(v);
                if fi2.vertices_on().contains(&v) || fi2.vertices_in().contains(&v) {
                    mv_common.insert(v);
                }
            }
        }
        for vset in [fi2.vertices_on(), fi2.vertices_in()] {
            for &v in vset {
                mv_on_in.insert(v);
            }
        }
    }

    pub fn shared_edges(&self, f1: i32, f2: i32, out: &mut Vec<i32>) {
        let mut first_edges = BTreeSet::new();
        for &sub_idx in self.shape_info(f1).sub_shapes() {
            if self.shape_info(sub_idx).shape_type() != ShapeEnum::Edge {
                continue;
            }
            let pbs = self.pave_blocks(sub_idx);
            if pbs.is_empty() {
                first_edges.insert(sub_idx);
            } else {
                for pb in pbs {
                    first_edges.insert(self.real_pave_block(pb).borrow().edge());
                }
            }
        }

        for &sub_idx in self.shape_info(f2).sub_shapes() {
            if self.shape_info(sub_idx).shape_type() != ShapeEnum::Edge {
                continue;
            }
            let pbs = self.pave_blocks(sub_idx);
            if pbs.is_empty() {
                if first_edges.contains(&sub_idx) {
                    out.push(sub_idx);
                }
            } else {
                for pb in pbs {
                    let e_idx = self.real_pave_block(pb).borrow().edge();
                    if first_edges.contains(&e_idx) {
                        out.push(e_idx);
                    }
                }
            }
        }
    }

    #[inline]
    pub fn shapes_sd(&mut self) -> &mut BTreeMap<i32, i32> {
        &mut self.shapes_sd
    }

    #[inline]
    pub fn shapes_sd_ref(&self) -> &BTreeMap<i32, i32> {
        &self.shapes_sd
    }

    #[inline]
    pub fn add_shape_sd(&mut self, index: i32, index_sd: i32) {
        if index == index_sd {
            return;
        }
        // Resolve target to its canonical root so shapes_sd remains strictly acyclic.
        let target = self.get_same_domain_index(index_sd);
        if target == index {
            return;
        }
        self.shapes_sd.insert(index, target);
    }

    pub fn has_shape_sd(&self, index: i32) -> Option<i32> {
        let mut has_sd = false;
        let mut result = index;
        let max_steps = self.shapes_sd.len();
        let mut steps = 0;
        while let Some(&sd) = self.shapes_sd.get(&result) {
            result = sd;
            has_sd = true;
            steps += 1;
            if steps > max_steps {
                break;
            }
        }
        if has_sd {
            Some(result)
        } else {
            None
        }
    }

    pub fn get_same_domain_index(&self, index: i32) -> i32 {
        let mut result = index;
        let max_steps = self.shapes_sd.len();
        let mut steps = 0;
        while let Some(&sd) = self.shapes_sd.get(&result) {
            result = sd;
            steps += 1;
            if steps > max_steps {
                break;
            }
        }
        result
    }

    #[inline]
    pub fn interf_vv(&self) -> &[InterfVV] {
        &self.interf_vv
    }
    #[inline]
    pub fn change_interf_vv(&mut self) -> &mut Vec<InterfVV> {
        &mut self.interf_vv
    }

    #[inline]
    pub fn interf_ve(&self) -> &[InterfVE] {
        &self.interf_ve
    }
    #[inline]
    pub fn change_interf_ve(&mut self) -> &mut Vec<InterfVE> {
        &mut self.interf_ve
    }

    #[inline]
    pub fn interf_vf(&self) -> &[InterfVF] {
        &self.interf_vf
    }
    #[inline]
    pub fn change_interf_vf(&mut self) -> &mut Vec<InterfVF> {
        &mut self.interf_vf
    }

    #[inline]
    pub fn interf_ee(&self) -> &[InterfEE] {
        &self.interf_ee
    }
    #[inline]
    pub fn change_interf_ee(&mut self) -> &mut Vec<InterfEE> {
        &mut self.interf_ee
    }

    #[inline]
    pub fn interf_ef(&self) -> &[InterfEF] {
        &self.interf_ef
    }
    #[inline]
    pub fn change_interf_ef(&mut self) -> &mut Vec<InterfEF> {
        &mut self.interf_ef
    }

    #[inline]
    pub fn interf_ff(&self) -> &[InterfFF] {
        &self.interf_ff
    }
    #[inline]
    pub fn change_interf_ff(&mut self) -> &mut Vec<InterfFF> {
        &mut self.interf_ff
    }

    #[inline]
    pub fn interf_vz(&self) -> &[InterfVZ] {
        &self.interf_vz
    }
    #[inline]
    pub fn change_interf_vz(&mut self) -> &mut Vec<InterfVZ> {
        &mut self.interf_vz
    }

    #[inline]
    pub fn interf_ez(&self) -> &[InterfEZ] {
        &self.interf_ez
    }
    #[inline]
    pub fn change_interf_ez(&mut self) -> &mut Vec<InterfEZ> {
        &mut self.interf_ez
    }

    #[inline]
    pub fn interf_fz(&self) -> &[InterfFZ] {
        &self.interf_fz
    }
    #[inline]
    pub fn change_interf_fz(&mut self) -> &mut Vec<InterfFZ> {
        &mut self.interf_fz
    }

    #[inline]
    pub fn interf_zz(&self) -> &[InterfZZ] {
        &self.interf_zz
    }
    #[inline]
    pub fn change_interf_zz(&mut self) -> &mut Vec<InterfZZ> {
        &mut self.interf_zz
    }

    #[inline]
    pub fn add_interf(&mut self, i1: i32, i2: i32) -> bool {
        if self.interf_tb.insert(Pair::from_indices(i1, i2)) {
            self.interfered.insert(i1);
            self.interfered.insert(i2);
            true
        } else {
            false
        }
    }

    #[inline]
    pub fn has_interf_one(&self, i: i32) -> bool {
        self.interfered.contains(&i)
    }

    #[inline]
    pub fn has_interf(&self, i1: i32, i2: i32) -> bool {
        self.interf_tb.contains(&Pair::from_indices(i1, i2))
    }

    #[inline]
    pub fn interferences(&self) -> &HashSet<Pair> {
        &self.interf_tb
    }

    #[inline]
    pub fn is_sub_shape(&self, candidate: i32, parent: i32) -> bool {
        self.shape_info(parent).sub_shapes().contains(&candidate)
    }

    pub fn paves(&self, edge: i32, out: &mut Vec<Pave>) {
        let pbs = self.pave_blocks(edge);
        if pbs.is_empty() {
            return;
        }
        let mut visited: HashSet<Pave> = HashSet::new();
        let mut paves = Vec::with_capacity(pbs.len() + 1);
        for pb in pbs {
            let b = pb.borrow();
            for p in [*b.pave1(), *b.pave2()] {
                if visited.insert(p) {
                    paves.push(p);
                }
            }
        }
        paves.sort_by(|a, b| {
            a.parameter()
                .partial_cmp(&b.parameter())
                .unwrap_or(std::cmp::Ordering::Equal)
        });
        out.extend(paves);
    }

    pub fn update_pave_blocks_with_sd_vertices(&mut self) {
        let sd = &self.shapes_sd;
        for pb_list in &self.pave_blocks_pool {
            for pb in pb_list {
                update_pb_with_sd(pb, sd);
            }
        }
    }

    pub fn update_pave_block_with_sd_vertices(&self, pb: &PaveBlockHandle) {
        update_pb_with_sd(pb, &self.shapes_sd);
    }

    pub fn update_common_block_with_sd_vertices(&self, cb: &CommonBlockHandle) {
        for pb in cb.borrow().pave_blocks() {
            update_pb_with_sd(pb, &self.shapes_sd);
        }
    }

    pub fn init_pave_blocks_for_vertex(&mut self, vertex_idx: i32) {
        let Some(edges) = self.map_ve.get(&vertex_idx).cloned() else {
            return;
        };
        for e_idx in edges {
            let _ = self.change_pave_blocks(e_idx);
        }
    }

    pub fn release_pave_blocks(&mut self) {
        let nb_src = self.nb_source_shapes as i32;
        let mut to_clear_ref = Vec::new();
        for pb_list in &mut self.pave_blocks_pool {
            if pb_list.len() != 1 {
                continue;
            }
            let pb = &pb_list[0];
            if self.map_pb_cb.contains_key(&pb.id()) {
                continue;
            }
            let (i1, i2) = pb.borrow().indices();
            if i1 < nb_src && i2 < nb_src {
                let orig = pb.borrow().original_edge();
                if orig >= 0 {
                    to_clear_ref.push(orig);
                }
                pb_list.clear();
            }
        }
        for orig in to_clear_ref {
            self.lines[orig as usize].set_reference(-1);
        }
    }

    pub fn is_valid_shrunk_data(&self, pb: &PaveBlockHandle) -> bool {
        let b = pb.borrow();
        if !b.has_shrunk_data() {
            return false;
        }
        let (ts1, ts2, _, _) = b.shrunk_data();
        let (v1, v2) = b.indices();
        let orig = b.original_edge();
        drop(b);

        let Some(edge) = self.shape(orig).as_edge() else {
            return false;
        };
        let Ok(ba) = BRepAdaptorCurve::new(&edge) else {
            return false;
        };
        let eps = bt::tolerance_edge(&edge) * 0.01;
        let params = [ts1, ts2];
        let vidxs = [v1, v2];
        for i in 0..2 {
            let Some(v) = self.shape(vidxs[i]).as_vertex() else {
                return false;
            };
            let tol = bt::tolerance_vertex(&v) + precision::confusion();
            let pv = bt::pnt(&v);
            let Ok(pe) = ba.d0(params[i]) else {
                return false;
            };
            if tol - pv.distance(&pe) > eps {
                return false;
            }
        }
        true
    }

    pub fn build_bnd_box_solid(&self, index: i32, out_box: &mut BndBox, check_inverted: bool) {
        let si = self.shape_info(index);
        let mut is_open = false;
        for &sub_idx in si.sub_shapes() {
            let sh_info = self.shape_info(sub_idx);
            if sh_info.shape_type() != ShapeEnum::Shell {
                continue;
            }
            for &f_idx in sh_info.sub_shapes() {
                let f_info = self.shape_info(f_idx);
                if f_info.shape_type() != ShapeEnum::Face {
                    continue;
                }
                let fb = f_info.bnd_box();
                out_box.add(fb);
                is_open = fb.is_open();
                if is_open {
                    break;
                }
            }
            if !is_open {
                if let Some(sh) = sh_info.shape_unwrap().as_shell() {
                    is_open = AlgoTools::is_open_shell(&sh);
                }
            }
            if is_open {
                break;
            }
        }
        if is_open {
            out_box.set_whole();
        } else if check_inverted {
            if let Some(sol) = si.shape_unwrap().as_solid() {
                if AlgoTools::is_inverted_solid(&sol) {
                    out_box.set_whole();
                }
            }
        }
    }

    fn check_coincidence(&self, pb1: &PaveBlockHandle, pb2: &PaveBlockHandle, fuzz: f64) -> bool {
        let (t11, t12) = pb1.borrow().range();
        let orig1 = pb1.borrow().original_edge();
        let (t21, t22) = pb2.borrow().range();
        let orig2 = pb2.borrow().original_edge();

        let tm = IntTools::intermediate_point(t11, t12);
        let Some(e1) = self.shape(orig1).as_edge() else {
            return false;
        };
        let Ok(p_mid) = AlgoTools::point_on_edge(&e1, tm) else {
            return false;
        };
        let Some(e2) = self.shape(orig2).as_edge() else {
            return false;
        };
        let Ok((Some(c2), f2, l2)) = bt::curve_transformed(&e2) else {
            return false;
        };
        let Ok(proj) = ProjectPointOnCurve::with_range(&p_mid, &c2, f2, l2) else {
            return false;
        };
        if proj.nb_points() != 0 {
            if let Ok(dist) = proj.lower_distance() {
                let tol = bt::max_tolerance(e1.as_shape(), ShapeEnum::Vertex)
                    + bt::max_tolerance(e2.as_shape(), ShapeEnum::Vertex)
                    + fuzz.max(precision::confusion());
                if dist < tol {
                    if let Ok(param) = proj.lower_distance_parameter() {
                        if param > t21 && param < t22 {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }

    fn prepare_vertices(&mut self, additional_tol: f64) -> usize {
        let mut count = 0usize;
        for i in 0..self.nb_source_shapes {
            if self.lines[i].shape_type() != ShapeEnum::Vertex {
                continue;
            }
            count += 1;
            let v_shape = self.lines[i].shape_unwrap().clone();
            if let Some(v) = v_shape.as_vertex() {
                let bx = self.lines[i].change_box();
                bx.set_gap(bt::tolerance_vertex(&v) + additional_tol);
                bx.add_pnt(&bt::pnt(&v));
            }
        }
        count
    }

    fn prepare_edges(&mut self, additional_tol: f64, parallel: bool) -> usize {
        let mut count = 0usize;
        let mut boxes = Vec::new();
        for i in 0..self.nb_source_shapes {
            if self.lines[i].shape_type() != ShapeEnum::Edge {
                continue;
            }
            count += 1;
            let e_shape = self.lines[i].shape_unwrap().clone();
            let Some(e) = e_shape.as_edge() else {
                continue;
            };
            let e_tol = bt::tolerance_edge(&e);
            if !bt::degenerated(&e) {
                let mut e_fwd = e.clone();
                e_fwd.set_orientation(Orientation::Forward);
                if let Ok((Some(c), f, l)) = bt::curve_transformed(&e_fwd) {
                    let mut inf_params = Vec::new();
                    if precision::is_negative_infinite(f) {
                        inf_params.push(f);
                    }
                    if precision::is_positive_infinite(l) {
                        inf_params.push(l);
                    }
                    for param in inf_params {
                        if let Ok(p) = c.d0(param) {
                            let mut v = Builder.make_vertex(&p, e_tol);
                            v.set_orientation(Orientation::Forward);
                            let mut vi = ShapeInfo::new();
                            vi.set_shape(v.into_shape());
                            vi.set_shape_type(ShapeEnum::Vertex);
                            vi.set_flag(1);
                            let vi_idx = self.append_shape_info(vi);
                            self.lines[i].change_sub_shapes().push(vi_idx);
                        }
                    }
                }
            } else {
                self.lines[i].set_flag(i as i32);
            }
            boxes.push((i, e_shape, *self.lines[i].bnd_box()));
        }

        add_shapes(parallel, &mut boxes);
        for (i, _, mut bx) in boxes {
            let subs: Vec<i32> = self.lines[i].sub_shapes().to_vec();
            for v_idx in subs {
                let vb = self.lines[v_idx as usize].bnd_box();
                bx.add(vb);
            }
            let gap = bx.get_gap();
            bx.set_gap(gap + additional_tol);
            self.lines[i].set_box(bx);
        }
        count
    }

    fn prepare_faces(&mut self, additional_tol: f64, parallel: bool) -> usize {
        let mut count = 0usize;
        let mut boxes = Vec::new();
        for i in 0..self.nb_source_shapes {
            if self.lines[i].shape_type() != ShapeEnum::Face {
                continue;
            }
            count += 1;
            let f_shape = self.lines[i].shape_unwrap().clone();
            if !is_bounded_plane(&f_shape) {
                boxes.push((i, f_shape, *self.lines[i].bnd_box()));
            }
        }
        add_shapes(parallel, &mut boxes);

        let mut boxes = boxes.into_iter().peekable();
        for i in 0..self.nb_source_shapes {
            if self.lines[i].shape_type() != ShapeEnum::Face {
                continue;
            }
            let f_shape = self.lines[i].shape_unwrap().clone();
            // Only those that are no bounded planes have one yet.
            let added = boxes.next_if(|b| b.0 == i);
            let is_bounded_plane = added.is_none();
            let mut fb = added.map_or(*self.lines[i].bnd_box(), |b| b.2);

            let wire_indices: Vec<i32> = self.lines[i].sub_shapes().to_vec();
            let mut new_subs: Vec<i32> = Vec::new();
            let mut seen: HashSet<i32> = HashSet::new();

            for w_idx in wire_indices {
                let edge_indices: Vec<i32> = self.lines[w_idx as usize].sub_shapes().to_vec();
                for e_idx in edge_indices {
                    let eb = *self.lines[e_idx as usize].bnd_box();
                    fb.add(&eb);
                    if seen.insert(e_idx) {
                        new_subs.push(e_idx);
                    }
                    let is_deg = self.lines[e_idx as usize]
                        .shape_unwrap()
                        .as_edge()
                        .map(|e| bt::degenerated(&e))
                        .unwrap_or(false);
                    if is_deg {
                        self.lines[e_idx as usize].set_flag(i as i32);
                    }
                    let v_indices: Vec<i32> = self.lines[e_idx as usize].sub_shapes().to_vec();
                    for v_idx in v_indices {
                        if seen.insert(v_idx) {
                            new_subs.push(v_idx);
                        }
                    }
                }
            }

            for sub in f_shape.children(true, true) {
                if sub.shape_type() == ShapeEnum::Vertex {
                    let v_idx = self.index(&sub);
                    if v_idx >= 0 && seen.insert(v_idx) {
                        new_subs.push(v_idx);
                    }
                }
            }

            if is_bounded_plane {
                if fb.is_void() {
                    let _ = brep_bnd::add(&f_shape, &mut fb);
                } else if let Some(f) = f_shape.as_face() {
                    fb.enlarge(bt::tolerance_face(&f));
                }
            }

            let gap = fb.get_gap();
            fb.set_gap(gap + additional_tol);
            self.lines[i].set_box(fb);
            *self.lines[i].change_sub_shapes() = new_subs;
        }
        count
    }

    fn prepare_solids(&mut self) -> usize {
        if self.arguments.len() != 1 {
            return 0;
        }
        let mut count = 0usize;
        for i in 0..self.nb_source_shapes {
            if self.lines[i].shape_type() != ShapeEnum::Solid {
                continue;
            }
            count += 1;
            let mut sb = *self.lines[i].bnd_box();
            self.build_bnd_box_solid(i as i32, &mut sb, true);
            self.lines[i].set_box(sb);

            let shell_indices: Vec<i32> = self.lines[i].sub_shapes().to_vec();
            let mut new_subs: Vec<i32> = Vec::new();
            let mut seen: HashSet<i32> = HashSet::new();
            for sh_idx in shell_indices {
                if self.lines[sh_idx as usize].shape_type() != ShapeEnum::Shell {
                    continue;
                }
                let f_indices: Vec<i32> = self.lines[sh_idx as usize].sub_shapes().to_vec();
                for f_idx in f_indices {
                    if self.lines[f_idx as usize].shape_type() != ShapeEnum::Face {
                        continue;
                    }
                    if seen.insert(f_idx) {
                        new_subs.push(f_idx);
                    }
                    let e_indices: Vec<i32> = self.lines[f_idx as usize].sub_shapes().to_vec();
                    for e_idx in e_indices {
                        if seen.insert(e_idx) {
                            new_subs.push(e_idx);
                        }
                    }
                }
            }
            *self.lines[i].change_sub_shapes() = new_subs;
        }
        count
    }

    fn build_vertex_edge_map(&mut self) {
        for i in 0..self.nb_source_shapes {
            if self.lines[i].shape_type() != ShapeEnum::Edge {
                continue;
            }
            let subs: Vec<i32> = self.lines[i].sub_shapes().to_vec();
            for v_idx in subs {
                let entry = self.map_ve.entry(v_idx).or_default();
                let ei = i as i32;
                if !entry.contains(&ei) {
                    entry.push(ei);
                }
            }
        }
    }
}

fn update_pb_with_sd(pb: &PaveBlockHandle, sd: &BTreeMap<i32, i32>) {
    let max_steps = sd.len();
    let resolve = |mut idx: i32| {
        let mut steps = 0;
        while let Some(&next) = sd.get(&idx) {
            idx = next;
            steps += 1;
            if steps > max_steps {
                break;
            }
        }
        idx
    };
    let mut b = pb.borrow_mut();
    let mut p1 = *b.pave1();
    p1.set_index(resolve(p1.index()));
    b.set_pave1(p1);
    let mut p2 = *b.pave2();
    p2.set_index(resolve(p2.index()));
    b.set_pave2(p2);
}

fn compute_parameter(vertex: &Vertex, edge: &Edge) -> f64 {
    let e_tol = bt::tolerance_edge(edge);
    let e_tol2 = e_tol * e_tol;
    let vp = bt::pnt(vertex);
    let mut e_fwd = edge.clone();
    e_fwd.set_orientation(Orientation::Forward);
    let Ok((Some(c), f, l)) = bt::curve_transformed(&e_fwd) else {
        return 0.0;
    };
    let is_match = |param: f64| -> bool {
        if let Ok(p) = c.d0(param) {
            p.square_distance(&vp) < e_tol2
        } else {
            false
        }
    };
    if is_match(f) {
        f
    } else if is_match(l) {
        l
    } else {
        0.0
    }
}

/// Adds each shape to its box (the first number says whose it is). None depends on another one.
fn add_shapes(parallel: bool, boxes: &mut [(usize, Shape, BndBox)]) {
    occt_parallel::map_mut(parallel, false, boxes, &mut (), || (), |_, _, (_, s, b)| {
        let _ = brep_bnd::add(s, b);
    });
}

/// Is it a plane with its own bounds? Its edges say how far it reaches.
fn is_bounded_plane(f: &Shape) -> bool {
    f.as_face().is_some_and(|f| {
        !bt::natural_restriction(&f)
            && bt::surface(&f).0.is_some_and(|s| matches!(s.as_ref(), occt_geom::Surface::Plane(_)))
    })
}

#[cfg(test)]
mod tests {
    use super::DS;

    #[test]
    fn shapes_sd_prevents_cycles_and_terminates() {
        let mut ds = DS::new();
        // 2-cycle attempt: 1 -> 2 then 2 -> 1
        ds.add_shape_sd(1, 2);
        ds.add_shape_sd(2, 1);
        assert_eq!(ds.has_shape_sd(1), Some(2));
        assert_eq!(ds.has_shape_sd(2), None);
        assert_eq!(ds.get_same_domain_index(1), 2);
        assert_eq!(ds.get_same_domain_index(2), 2);

        // 3-cycle attempt: 10 -> 20 -> 30 then 30 -> 10
        ds.add_shape_sd(10, 20);
        ds.add_shape_sd(20, 30);
        ds.add_shape_sd(30, 10);
        assert_eq!(ds.get_same_domain_index(10), 30);
        assert_eq!(ds.get_same_domain_index(20), 30);
        assert_eq!(ds.get_same_domain_index(30), 30);
        assert_eq!(ds.has_shape_sd(10), Some(30));
        assert_eq!(ds.has_shape_sd(30), None);

        // Self-loop attempt
        ds.add_shape_sd(99, 99);
        assert_eq!(ds.has_shape_sd(99), None);
        assert_eq!(ds.get_same_domain_index(99), 99);
    }
}
