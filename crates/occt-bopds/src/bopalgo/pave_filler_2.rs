//! Port of `BOPAlgo_PaveFiller_2.cxx` (OCCT 8.0.2): Vertex/Edge intersections.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::collections::{BTreeSet, HashMap, HashSet};

use occt_gp::Pnt;
use occt_topo::brep::tool as bt;
use occt_topo::ShapeEnum;

use crate::bopalgo::pave_filler::PaveFiller;
use crate::bopalgo::tools::OrderedPbMap;
use crate::bopds::{CommonBlockHandle, InterfVE, Pair, Pave, PaveBlockHandle};
use crate::boptools::AlgoTools;

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::PerformVE`.
    pub(crate) fn perform_ve(&mut self) {
        self.fill_shrunk_data_types(ShapeEnum::Vertex, ShapeEnum::Edge);

        let pairs = {
            let (Some(ds), Some(iter)) = (&self.ds, &mut self.iterator) else {
                return;
            };
            iter.collect_pairs(ds, ShapeEnum::Vertex, ShapeEnum::Edge)
        };
        if pairs.is_empty() {
            return;
        }

        let mut ve_pairs: OrderedPbMap<Vec<i32>> = OrderedPbMap::new();
        {
            let ds = self.ds();
            for (nv, ne) in pairs {
                let sie = ds.shape_info(ne);
                if sie.has_sub_shape(nv) || sie.has_flag() {
                    continue;
                }
                if ds.has_interf(nv, ne) || ds.has_interf_shape_sub_shapes(nv, ne, true) {
                    continue;
                }
                let lpb = ds.pave_blocks(ne);
                if lpb.is_empty() {
                    continue;
                }
                let pb = &lpb[0];
                if !pb.borrow().is_splittable() {
                    continue;
                }
                ve_pairs.entry_or_insert_with(pb, Vec::new).push(nv);
            }
        }

        self.intersect_ve(&ve_pairs, true);
    }

    /// `BOPAlgo_PaveFiller::IntersectVE`.
    pub(crate) fn intersect_ve(&mut self, ve_pairs: &OrderedPbMap<Vec<i32>>, add_interfs: bool) {
        if ve_pairs.is_empty() {
            return;
        }

        struct VeTask {
            nv: i32,
            ne: i32,
            v: occt_topo::Vertex,
            e: occt_topo::Edge,
        }
        let mut tasks: Vec<VeTask> = Vec::new();
        let mut dm_vsd: HashMap<Pair, Vec<i32>> = HashMap::new();

        {
            let ds = self.ds();
            for (pb, lv) in ve_pairs.iter() {
                let ne = pb.borrow().original_edge();
                let mut mvpb: HashSet<i32> = HashSet::new();
                for pbi in ds.pave_blocks(ne) {
                    let (v1, v2) = pbi.borrow().indices();
                    mvpb.insert(v1);
                    mvpb.insert(v2);
                }
                for &nv in lv {
                    let nv_sd = ds.get_same_domain_index(nv);
                    if mvpb.contains(&nv_sd) {
                        continue;
                    }
                    let pair = Pair::from_indices(nv_sd, ne);
                    if let Some(li) = dm_vsd.get_mut(&pair) {
                        li.push(nv);
                        continue;
                    }
                    dm_vsd.insert(pair, vec![nv]);
                    let (Some(v), Some(e)) =
                        (ds.shape(nv_sd).as_vertex(), ds.shape(ne).as_edge())
                    else {
                        continue;
                    };
                    tasks.push(VeTask {
                        nv: nv_sd,
                        ne,
                        v: v.clone(),
                        e: e.clone(),
                    });
                }
            }
        }

        let fuzz = self.options.fuzzy_value();
        let mut m_edges: BTreeSet<i32> = BTreeSet::new();

        for task in tasks {
            let res = self.context.compute_ve(&task.v, &task.e, fuzz);
            let Ok((flag, a_t, tol_v_new)) = res else {
                self.add_intersection_failed_warning();
                continue;
            };
            if flag != 0 {
                continue;
            }
            let nvx = self.update_vertex(task.nv, tol_v_new);
            let found_pb = {
                let ds = self.ds();
                let mut hit: Option<PaveBlockHandle> = None;
                for pb in ds.pave_blocks(task.ne) {
                    let (t1, t2) = pb.borrow().range();
                    if a_t > t1 && a_t < t2 {
                        hit = Some(pb.clone());
                        break;
                    }
                }
                hit
            };
            let Some(pb) = found_pb else {
                continue;
            };
            pb.borrow_mut().append_ext_pave(Pave::from(nvx, a_t));
            m_edges.insert(task.ne);

            if add_interfs {
                let pair = Pair::from_indices(task.nv, task.ne);
                if let Some(li) = dm_vsd.get(&pair) {
                    for &nv_old in li {
                        let is_new = self.ds().is_new_shape(nvx);
                        let mut ve = InterfVE::default();
                        ve.set_indices(nv_old, task.ne);
                        ve.set_parameter(a_t);
                        if is_new {
                            ve.set_index_new(nvx);
                        }
                        self.ds_mut().change_interf_ve().push(ve);
                        self.ds_mut().add_interf(nv_old, task.ne);
                    }
                }
            }
        }

        self.split_pave_blocks(&m_edges, add_interfs);
    }

    /// `BOPAlgo_PaveFiller::SplitPaveBlocks`.
    pub(crate) fn split_pave_blocks(&mut self, m_edges: &BTreeSet<i32>, add_interfs: bool) {
        let mut pairs_fence: HashSet<Pair> = HashSet::new();
        let mut cb_order: Vec<CommonBlockHandle> = Vec::new();
        let mut cb_new_pb: HashMap<u64, Vec<PaveBlockHandle>> = HashMap::new();
        let mut verts_to_init: BTreeSet<i32> = BTreeSet::new();
        let fuzz = self.options.fuzzy_value();

        for &ne in m_edges {
            let lpb_snapshot: Vec<PaveBlockHandle> = self.ds().pave_blocks(ne).to_vec();
            let mut to_remove: Vec<u64> = Vec::new();
            let mut to_append: Vec<PaveBlockHandle> = Vec::new();

            for pb in lpb_snapshot {
                if !pb.borrow().is_to_update() {
                    continue;
                }
                let cb_opt = self.ds().common_block(&pb);
                let mut lpbn: Vec<PaveBlockHandle> = Vec::new();
                pb.borrow_mut().update(&mut lpbn, true);

                for pbn in lpbn {
                    self.ds().update_pave_block_with_sd_vertices(&pbn);
                    self.fill_shrunk_data(&pbn);

                    let has_valid = pbn.borrow().has_shrunk_data();
                    let check_dist = has_valid && !pbn.borrow().is_splittable();
                    if !has_valid || check_dist {
                        let (nv1, nv2) = pbn.borrow().indices();
                        if nv1 == nv2 {
                            continue;
                        }
                        let mut really_valid = has_valid;
                        if check_dist {
                            let ds = self.ds();
                            if let (Some(v1), Some(v2)) =
                                (ds.shape(nv1).as_vertex(), ds.shape(nv2).as_vertex())
                            {
                                if AlgoTools::compute_vv(&v1, &v2, fuzz) == 0 {
                                    really_valid = false;
                                }
                            }
                        }
                        if !really_valid {
                            let pair = Pair::from_indices(nv1, nv2);
                            if pairs_fence.insert(pair) {
                                self.make_sd_vertices(&[nv1, nv2], add_interfs);
                                verts_to_init.insert(nv1);
                                verts_to_init.insert(nv2);
                            }
                            continue;
                        }
                    }

                    to_append.push(pbn.clone());
                    if let Some(ref cb) = cb_opt {
                        let id = cb.id();
                        if let Some(list) = cb_new_pb.get_mut(&id) {
                            list.push(pbn);
                        } else {
                            cb_order.push(cb.clone());
                            cb_new_pb.insert(id, vec![pbn]);
                        }
                    }
                }
                to_remove.push(pb.id());
            }

            if !to_remove.is_empty() || !to_append.is_empty() {
                let lpb = self.ds_mut().change_pave_blocks(ne);
                lpb.retain(|p| !to_remove.contains(&p.id()));
                lpb.extend(to_append);
            }
        }

        for cb in cb_order {
            let Some(lpbn) = cb_new_pb.remove(&cb.id()) else {
                continue;
            };
            let mut pair_order: Vec<Pair> = Vec::new();
            let mut m_inds: HashMap<Pair, Vec<PaveBlockHandle>> = HashMap::new();
            for pb in lpbn {
                let (v1, v2) = pb.borrow().indices();
                let pair = Pair::from_indices(v1, v2);
                if let Some(list) = m_inds.get_mut(&pair) {
                    list.push(pb);
                } else {
                    pair_order.push(pair);
                    m_inds.insert(pair, vec![pb]);
                }
            }

            let (v1, v2) = cb.borrow().pave_block1().borrow().indices();
            let is_closed = v1 == v2;
            let faces = cb.borrow().faces().to_vec();

            for pair in pair_order {
                let mut lpb = m_inds.remove(&pair).unwrap_or_default();
                if !is_closed {
                    make_new_common_block(&lpb, &faces, self.ds_mut());
                    continue;
                }
                while !lpb.is_empty() {
                    let mut lpbcb: Vec<PaveBlockHandle> = Vec::new();
                    let mut pm_first = Pnt::new(0.0, 0.0, 0.0);
                    let mut tol_e_first = 0.0;

                    let mut i = 0;
                    while i < lpb.len() {
                        let pb = lpb[i].clone();
                        if lpbcb.is_empty() {
                            let orig = pb.borrow().original_edge();
                            let (p1, p2) = pb.borrow().range();
                            if let Some(e_first) = self.ds().shape(orig).as_edge() {
                                tol_e_first = bt::max_tolerance(e_first.as_shape(), ShapeEnum::Vertex);
                                let tm = 0.5 * (p1 + p2);
                                if let Ok(p) = AlgoTools::point_on_edge(&e_first, tm) {
                                    pm_first = p;
                                }
                            }
                            lpbcb.push(lpb.remove(i));
                            continue;
                        }
                        let orig = pb.borrow().original_edge();
                        let (p1, p2) = pb.borrow().range();
                        let e_opt = self.ds().shape(orig).as_edge();
                        let mut matched = false;
                        if let Some(e) = e_opt {
                            let tol_e = bt::max_tolerance(e.as_shape(), ShapeEnum::Vertex);
                            if let Ok((0, t_out, _)) =
                                self.context
                                    .compute_pe(&pm_first, tol_e_first + tol_e + fuzz, &e)
                            {
                                if t_out > p1 && t_out < p2 {
                                    matched = true;
                                }
                            }
                        }
                        if matched {
                            lpbcb.push(lpb.remove(i));
                        } else {
                            i += 1;
                        }
                    }
                    make_new_common_block(&lpbcb, &faces, self.ds_mut());
                }
            }
        }

        for nv in verts_to_init {
            self.ds_mut().init_pave_blocks_for_vertex(nv);
        }
    }
}

fn make_new_common_block(lpb: &[PaveBlockHandle], faces: &[i32], ds: &mut crate::bopds::DS) {
    let cb_new = CommonBlockHandle::new();
    {
        let mut cbm = cb_new.borrow_mut();
        cbm.set_pave_blocks(lpb);
        cbm.set_faces(faces.to_vec());
    }
    for pb in lpb {
        ds.set_common_block(pb, cb_new.clone());
    }
}
