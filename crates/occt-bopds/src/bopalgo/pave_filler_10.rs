//! Port of `BOPAlgo_PaveFiller_10.cxx` (OCCT 8.0.2): Tolerance/SD update helpers.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::collections::HashSet;

use occt_bnd::BndBox;
use occt_extrema2::brep_bnd;
use occt_gp::precision;
use occt_topo::brep::tool as bt;
use occt_topo::Builder;
use occt_topo::ShapeEnum;

use crate::bopalgo::pave_filler::PaveFiller;
use crate::bopds::{InterfBase, ShapeInfo};

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::SetNonDestructive()`.
    pub(crate) fn set_non_destructive_auto(&mut self) {
        if !self.is_primary || self.non_destructive {
            return;
        }
        let locked = self.arguments.iter().any(|s| s.locked());
        self.non_destructive = locked;
    }

    /// `BOPAlgo_PaveFiller::UpdateEdgeTolerance`.
    pub(crate) fn update_edge_tolerance(&mut self, ne: i32, tol: f64) {
        let sub_shapes = self.ds().shape_info(ne).sub_shapes().to_vec();
        if self.non_destructive {
            if !self.ds().is_new_shape(ne) {
                return;
            }
            for &nv in &sub_shapes {
                if !self.ds().is_new_shape(nv) && self.ds().has_shape_sd(nv).is_none() {
                    return;
                }
            }
        }
        if let Some(e) = self.ds().shape(ne).as_edge() {
            let _ = Builder.update_edge_tol(&e, tol);
            let mut bx = *self.ds().shape_info(ne).bnd_box();
            let _ = brep_bnd::add(e.as_shape(), &mut bx);
            let gap = bx.get_gap();
            bx.set_gap(gap + precision::confusion());
            self.ds_mut().change_shape_info(ne).set_box(bx);
        }
        for nv in sub_shapes {
            self.update_vertex(nv, tol);
        }
    }

    /// `BOPAlgo_PaveFiller::UpdateVertex`.
    pub(crate) fn update_vertex(&mut self, nv: i32, tol_new: f64) -> i32 {
        let is_new = self.ds().is_new_shape(nv);
        let sd_opt = self.ds().has_shape_sd(nv);
        if is_new || sd_opt.is_some() || !self.non_destructive {
            let nv_new = sd_opt.unwrap_or(nv);
            if let Some(v_sd) = self.ds().shape(nv_new).as_vertex() {
                let tol_v = bt::tolerance_vertex(&v_sd);
                if tol_v < tol_new {
                    let _ = Builder.update_vertex_tol(&v_sd, tol_new);
                    let mut bx = *self.ds().shape_info(nv_new).bnd_box();
                    let _ = brep_bnd::add(v_sd.as_shape(), &mut bx);
                    let gap = bx.get_gap();
                    bx.set_gap(gap + precision::confusion());
                    self.ds_mut().change_shape_info(nv_new).set_box(bx);
                    self.increased_ss.insert(nv);
                }
            }
            return nv_new;
        }

        let Some(v) = self.ds().shape(nv).as_vertex() else {
            return nv;
        };
        let tol_v = bt::tolerance_vertex(&v);
        let pv = bt::pnt(&v);
        let v_new = Builder.make_vertex(&pv, tol_v.max(tol_new));
        let mut bx = BndBox::new();
        let _ = brep_bnd::add(v_new.as_shape(), &mut bx);
        let gap = bx.get_gap();
        bx.set_gap(gap + precision::confusion());

        let mut si = ShapeInfo::new();
        si.set_shape_type(ShapeEnum::Vertex);
        si.set_shape(v_new.into_shape());
        si.set_box(bx);
        let nv_new = self.ds_mut().append_shape_info(si);
        self.ds_mut().add_shape_sd(nv, nv_new);
        self.verts_to_avoid_extension.insert(nv_new);
        if tol_v < tol_new {
            self.increased_ss.insert(nv);
        }
        nv_new
    }

    /// `BOPAlgo_PaveFiller::UpdatePaveBlocksWithSDVertices`.
    pub(crate) fn update_pave_blocks_with_sd_vertices(&mut self) {
        self.ds_mut().update_pave_blocks_with_sd_vertices();
    }

    /// `BOPAlgo_PaveFiller::UpdateCommonBlocksWithSDVertices`.
    pub(crate) fn update_common_blocks_with_sd_vertices(&mut self) {
        if !self.non_destructive {
            self.update_pave_blocks_with_sd_vertices();
            return;
        }
        let mut cbs = Vec::new();
        let mut seen: HashSet<u64> = HashSet::new();
        {
            let ds = self.ds();
            for lpb in ds.pave_blocks_pool() {
                for pb in lpb {
                    if let Some(cb) = ds.common_block(pb) {
                        if seen.insert(cb.id()) {
                            let (nv1, nv2) = pb.borrow().indices();
                            cbs.push((cb, nv1, nv2));
                        }
                    }
                }
            }
        }
        let tol_v = precision::confusion();
        for (cb, nv1, nv2) in cbs {
            self.update_vertex(nv1, tol_v);
            self.update_vertex(nv2, tol_v);
            self.ds().update_common_block_with_sd_vertices(&cb);
        }
        self.update_pave_blocks_with_sd_vertices();
    }

    /// `BOPAlgo_PaveFiller::UpdateInterfsWithSDVertices`.
    pub(crate) fn update_interfs_with_sd_vertices(&mut self) {
        let sd = self.ds().shapes_sd_ref().clone();
        let max_steps = sd.len();
        let update_base = |base: &mut InterfBase| {
            if let Some(ind) = base.get_index_new() {
                let mut cur = ind;
                let mut steps = 0;
                while let Some(&next) = sd.get(&cur) {
                    cur = next;
                    steps += 1;
                    if steps > max_steps {
                        break;
                    }
                }
                if cur != ind {
                    base.set_index_new(cur);
                }
            }
        };
        let ds = self.ds_mut();
        for it in ds.change_interf_vv() {
            update_base(&mut it.base);
        }
        for it in ds.change_interf_ve() {
            update_base(&mut it.base);
        }
        for it in ds.change_interf_vf() {
            update_base(&mut it.base);
        }
        for it in ds.change_interf_ee() {
            update_base(&mut it.base);
        }
        for it in ds.change_interf_ef() {
            update_base(&mut it.base);
        }
    }
}
