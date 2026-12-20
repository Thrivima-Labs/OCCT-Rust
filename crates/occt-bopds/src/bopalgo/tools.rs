//! Port of `BOPAlgo_Tools.{hxx,cxx}` helpers used by `BOPAlgo_PaveFiller` (OCCT 8.0.2).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use occt_geom::GeomCurve;
use std::collections::{HashMap, HashSet, VecDeque};

use occt_bnd::BndBox;
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_gp::{Pnt, Trsf, Vec3};
use occt_inttools::Context;
use occt_topo::brep::tool as bt;
use occt_topo::Vertex;

use crate::bopds::{CommonBlockHandle, PaveBlockHandle, DS};
use crate::boptools::box_tree::BoxTree;

/// Deterministic insertion-ordered map keyed by `PaveBlockHandle` ID.
#[derive(Debug, Clone)]
pub struct OrderedPbMap<V> {
    keys: Vec<PaveBlockHandle>,
    values: Vec<V>,
    index: HashMap<u64, usize>,
}

impl<V> Default for OrderedPbMap<V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<V> OrderedPbMap<V> {
    pub fn new() -> Self {
        Self {
            keys: Vec::new(),
            values: Vec::new(),
            index: HashMap::new(),
        }
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.keys.len()
    }

    pub fn entry_or_insert_with<F: FnOnce() -> V>(&mut self, pb: &PaveBlockHandle, f: F) -> &mut V {
        let id = pb.id();
        if let Some(&pos) = self.index.get(&id) {
            return &mut self.values[pos];
        }
        let pos = self.keys.len();
        self.keys.push(pb.clone());
        self.values.push(f());
        self.index.insert(id, pos);
        &mut self.values[pos]
    }

    pub fn get(&self, pb_id: u64) -> Option<&V> {
        let &pos = self.index.get(&pb_id)?;
        Some(&self.values[pos])
    }

    pub fn iter(&self) -> impl Iterator<Item = (&PaveBlockHandle, &V)> {
        self.keys.iter().zip(self.values.iter())
    }
}

/// Tools used by `BOPAlgo_PaveFiller` (`BOPAlgo_Tools`).
pub struct AlgoToolsBOP;

impl AlgoToolsBOP {
    /// `BOPAlgo_Tools::FillMap(pb1, pb2, map)` — symmetric edge connection.
    pub fn fill_map_pb_pb(
        pb1: &PaveBlockHandle,
        pb2: &PaveBlockHandle,
        map: &mut OrderedPbMap<Vec<PaveBlockHandle>>,
    ) {
        map.entry_or_insert_with(pb1, Vec::new).push(pb2.clone());
        map.entry_or_insert_with(pb2, Vec::new).push(pb1.clone());
    }

    /// `BOPAlgo_Tools::FillMap(pb, face_idx, map)`.
    pub fn fill_map_pb_int(
        pb: &PaveBlockHandle,
        nf: i32,
        map: &mut OrderedPbMap<Vec<i32>>,
    ) {
        map.entry_or_insert_with(pb, Vec::new).push(nf);
    }

    /// `BOPAlgo_Tools::FillMap(i1, i2, map)` — symmetric int connection.
    pub fn fill_map_int(
        n1: i32,
        n2: i32,
        order: &mut Vec<i32>,
        map: &mut HashMap<i32, Vec<i32>>,
    ) {
        if let Some(v) = map.get_mut(&n1) {
            v.push(n2);
        } else {
            order.push(n1);
            map.insert(n1, vec![n2]);
        }
        if let Some(v) = map.get_mut(&n2) {
            v.push(n1);
        } else {
            order.push(n2);
            map.insert(n2, vec![n1]);
        }
    }

    /// `BOPAlgo_Tools::MakeBlocks` for `PaveBlockHandle` adjacency map.
    pub fn make_blocks_pb(
        map: &OrderedPbMap<Vec<PaveBlockHandle>>,
    ) -> Vec<Vec<PaveBlockHandle>> {
        let mut fence: HashSet<u64> = HashSet::new();
        let mut blocks: Vec<Vec<PaveBlockHandle>> = Vec::new();
        for (start, _) in map.iter() {
            if !fence.insert(start.id()) {
                continue;
            }
            let mut chain = vec![start.clone()];
            let mut head = 0;
            while head < chain.len() {
                let n1_id = chain[head].id();
                head += 1;
                if let Some(adj) = map.get(n1_id) {
                    for n2 in adj {
                        if fence.insert(n2.id()) {
                            chain.push(n2.clone());
                        }
                    }
                }
            }
            blocks.push(chain);
        }
        blocks
    }

    /// `BOPAlgo_Tools::MakeBlocks` for integer adjacency map.
    pub fn make_blocks_int(order: &[i32], map: &HashMap<i32, Vec<i32>>) -> Vec<Vec<i32>> {
        let mut fence: HashSet<i32> = HashSet::new();
        let mut blocks: Vec<Vec<i32>> = Vec::new();
        for &n in order {
            if !fence.insert(n) {
                continue;
            }
            let mut chain = vec![n];
            let mut q = VecDeque::new();
            q.push_back(n);
            while let Some(n1) = q.pop_front() {
                if let Some(adj) = map.get(&n1) {
                    for &n2 in adj {
                        if fence.insert(n2) {
                            chain.push(n2);
                            q.push_back(n2);
                        }
                    }
                }
            }
            blocks.push(chain);
        }
        blocks
    }

    /// `BOPAlgo_Tools::PerformCommonBlocks(mpblpb, ds, ctx)`.
    pub fn perform_common_blocks_pb(
        mpblpb: &OrderedPbMap<Vec<PaveBlockHandle>>,
        ds: &mut DS,
        ctx: &mut Context,
    ) {
        if mpblpb.is_empty() {
            return;
        }
        let blocks = Self::make_blocks_pb(mpblpb);
        for lpb in blocks {
            if lpb.len() < 2 {
                continue;
            }
            let mut mfaces: HashSet<i32> = HashSet::new();
            let mut lfaces: Vec<i32> = Vec::new();
            let mut cb_opt: Option<CommonBlockHandle> = None;

            for pb in &lpb {
                if let Some(cbx) = ds.common_block(pb) {
                    for &nf in cbx.borrow().faces() {
                        if mfaces.insert(nf) {
                            lfaces.push(nf);
                        }
                    }
                    if cb_opt.is_none() {
                        cb_opt = Some(cbx);
                    }
                }
            }

            let cb = cb_opt.unwrap_or_default();
            {
                let mut cbm = cb.borrow_mut();
                cbm.set_pave_blocks(&lpb);
                cbm.set_faces(lfaces);
            }
            for pb in &lpb {
                ds.set_common_block(pb, cb.clone());
            }
            let tol_cb = Self::compute_tolerance_of_cb(&cb, ds, ctx);
            cb.borrow_mut().set_tolerance(tol_cb);
        }
    }

    /// `BOPAlgo_Tools::PerformCommonBlocks(mpbli, ds, ctx)`.
    pub fn perform_common_blocks_faces(
        mpbli: &OrderedPbMap<Vec<i32>>,
        ds: &mut DS,
        ctx: &mut Context,
    ) {
        for (pb, li) in mpbli.iter() {
            let cb = if let Some(existing) = ds.common_block(pb) {
                existing
            } else {
                let c = CommonBlockHandle::new();
                c.borrow_mut().add_pave_block(pb.clone());
                c
            };
            {
                let mut cbm = cb.borrow_mut();
                let mut new_faces = Vec::new();
                let old_faces = cbm.faces();
                for &nf in li {
                    if !old_faces.contains(&nf) {
                        new_faces.push(nf);
                    }
                }
                cbm.append_faces(&mut new_faces);
            }
            ds.set_common_block(pb, cb.clone());
            let tol_cb = Self::compute_tolerance_of_cb(&cb, ds, ctx);
            cb.borrow_mut().set_tolerance(tol_cb);
        }
    }

    /// `BOPAlgo_Tools::ComputeToleranceOfCB`.
    pub fn compute_tolerance_of_cb(
        cb: &CommonBlockHandle,
        ds: &DS,
        ctx: &mut Context,
    ) -> f64 {
        let pbr = cb.borrow().pave_block1().clone();
        let n_e = pbr.borrow().original_edge();
        let Some(e_or) = ds.shape(n_e).as_edge() else {
            return 0.0;
        };
        let mut tol_max = bt::tolerance_edge(&e_or);
        let lpb: Vec<PaveBlockHandle> = cb.borrow().pave_blocks().to_vec();
        let lfi: Vec<i32> = cb.borrow().faces().to_vec();
        if lpb.len() < 2 && lfi.is_empty() {
            return tol_max;
        }

        const NB_PNT: usize = 11;
        let Ok((Some(c3d), _, _)) = bt::curve_transformed(&e_or) else {
            return tol_max;
        };
        let (t1, t2) = pbr.borrow().range();
        let dt = (t2 - t1) / (NB_PNT + 1) as f64;

        if lpb.len() > 1 {
            for pb in &lpb {
                if pb == &pbr {
                    continue;
                }
                let ne2 = pb.borrow().original_edge();
                let Some(e2) = ds.shape(ne2).as_edge() else {
                    continue;
                };
                let tol = bt::tolerance_edge(&e2);
                let Ok((Some(c2), f2, l2)) = bt::curve_transformed(&e2) else {
                    continue;
                };
                let mut t = t1;
                for _ in 1..=NB_PNT {
                    t += dt;
                    if let Ok(p) = c3d.d0(t) {
                        if let Ok(proj) = ProjectPointOnCurve::with_range(&p, &c2, f2, l2) {
                            if proj.nb_points() > 0 {
                                if let Ok(d) = proj.lower_distance() {
                                    let tol_new = tol + d;
                                    if tol_new > tol_max {
                                        tol_max = tol_new;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        for &nf in &lfi {
            let Some(f) = ds.shape(nf).as_face() else {
                continue;
            };
            let tol = bt::tolerance_face(&f);
            if let Ok(proj_ps) = ctx.proj_ps(&f) {
                let mut t = t1;
                for _ in 1..=NB_PNT {
                    t += dt;
                    if let Ok(p) = c3d.d0(t) {
                        if proj_ps.perform(&p).is_ok() && proj_ps.nb_points() > 0 {
                            if let Ok(d) = proj_ps.lower_distance() {
                                let tol_new = tol + d;
                                if tol_new > tol_max {
                                    tol_max = tol_new;
                                }
                            }
                        }
                    }
                }
            }
        }

        tol_max
    }

    /// `BOPAlgo_Tools::IntersectVertices` — builds chains of intersecting vertices.
    pub fn intersect_vertices(
        vertices: &[(Vertex, f64)],
        fuzzy_value: f64,
    ) -> Vec<Vec<usize>> {
        let nb_v = vertices.len();
        if nb_v <= 1 {
            return if nb_v == 1 { vec![vec![0]] } else { vec![] };
        }
        let tol_add = fuzzy_value / 2.0;
        let mut tree = BoxTree::with_capacity(nb_v);
        for (i, (v, extra_tol)) in vertices.iter().enumerate() {
            let tol = bt::tolerance_vertex(v).max(*extra_tol);
            let mut bx = BndBox::new();
            bx.add_pnt(&bt::pnt(v));
            bx.set_gap(tol + tol_add);
            tree.add_bnd(i as i32, &bx);
        }
        tree.build();

        let mut pairs = Vec::new();
        BoxTree::select_pairs(&tree, &tree, true, &mut pairs);

        let mut order = Vec::new();
        let mut mili: HashMap<i32, Vec<i32>> = HashMap::new();
        for (id1, id2) in pairs {
            let (v1, t1) = &vertices[id1 as usize];
            let (v2, t2) = &vertices[id2 as usize];
            let tol1 = bt::tolerance_vertex(v1).max(*t1);
            let tol2 = bt::tolerance_vertex(v2).max(*t2);
            let tol_sum = tol1 + tol2 + fuzzy_value;
            let p1 = bt::pnt(v1);
            let p2 = bt::pnt(v2);
            if p1.square_distance(&p2) <= tol_sum * tol_sum {
                Self::fill_map_int(id1, id2, &mut order, &mut mili);
            }
        }

        let mut chains: Vec<Vec<usize>> = Self::make_blocks_int(&order, &mili)
            .into_iter()
            .map(|c| c.into_iter().map(|i| i as usize).collect())
            .collect();

        for i in 0..nb_v {
            if !mili.contains_key(&(i as i32)) {
                chains.push(vec![i]);
            }
        }
        chains
    }

    /// `BOPAlgo_Tools::TrsfToPoint`.
    pub fn trsf_to_point(
        box1: &BndBox,
        box2: &BndBox,
        point: &Pnt,
        criteria: f64,
    ) -> Option<Trsf> {
        let mut bx = *box1;
        bx.add(box2);
        let cmin = bx.corner_min().ok()?;
        let cmax = bx.corner_max().ok()?;
        let bc = Pnt::new(
            (cmin.x() + cmax.x()) / 2.0,
            (cmin.y() + cmax.y()) / 2.0,
            (cmin.z() + cmax.z()) / 2.0,
        );
        let pb_dist = Vec3::from_points(&bc, point).magnitude();
        if pb_dist < criteria {
            return None;
        }
        let b_size = bx.square_extent().sqrt();
        if (b_size / pb_dist) > (1.0 / criteria) {
            return None;
        }
        let mut trsf = Trsf::default();
        trsf.set_translation(&Vec3::from_points(&cmin, point));
        Some(trsf)
    }
}
