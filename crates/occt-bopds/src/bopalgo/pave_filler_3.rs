//! Port of `BOPAlgo_PaveFiller_3.cxx` (OCCT 8.0.2): Edge/Edge intersections & shrunk data.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::collections::{BTreeSet, HashMap, HashSet};

use occt_bnd::BndBox;
use occt_brepadaptor::BRepAdaptorCurve;
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_extrema2::brep_bnd;
use occt_geom::CurveType;
use occt_gp::{precision, Pnt};
use occt_inttools::tools::Tools as IntTools;
use occt_inttools::{EdgeEdge, Range, ShrunkRange};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, ShapeEnum, Vertex};

use crate::bopalgo::options::AlertKind;
use crate::bopalgo::pave_filler::PaveFiller;
use crate::bopalgo::tools::{AlgoToolsBOP, OrderedPbMap};
use crate::bopds::{CoupleOfPaveBlocks, InterfEE, InterfVE, Pave, PaveBlockHandle, ShapeInfo};
use crate::boptools::parallel::is_simple_edge;
use crate::boptools::AlgoTools;

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::PerformEE`.
    pub(crate) fn perform_ee(&mut self) {
        self.fill_shrunk_data_types(ShapeEnum::Edge, ShapeEnum::Edge);

        let pairs = {
            let (Some(ds), Some(iter)) = (&self.ds, &mut self.iterator) else {
                return;
            };
            iter.collect_pairs(ds, ShapeEnum::Edge, ShapeEnum::Edge)
        };
        if pairs.is_empty() {
            return;
        }

        struct EeTask {
            pb1: PaveBlockHandle,
            pb2: PaveBlockHandle,
            e1: Edge,
            e2: Edge,
            t11: f64,
            t12: f64,
            t21: f64,
            t22: f64,
            bb1: BndBox,
            bb2: BndBox,
            quick: bool,
        }

        let mut tasks: Vec<EeTask> = Vec::new();
        let mut pb_box_cache: HashMap<u64, BndBox> = HashMap::new();
        let fuzz = self.options.fuzzy_value();

        for (ne1, ne2) in pairs {
            if self.ds().shape_info(ne1).has_flag() || self.ds().shape_info(ne2).has_flag() {
                continue;
            }
            let lpb1: Vec<PaveBlockHandle> = self.ds_mut().change_pave_blocks(ne1).to_vec();
            if lpb1.is_empty() {
                continue;
            }
            let lpb2: Vec<PaveBlockHandle> = self.ds_mut().change_pave_blocks(ne2).to_vec();
            if lpb2.is_empty() {
                continue;
            }
            let (Some(e1), Some(e2)) = (
                self.ds().shape(ne1).as_edge(),
                self.ds().shape(ne2).as_edge(),
            ) else {
                continue;
            };

            for pb1 in &lpb1 {
                let Some((t11, t12, _, _, bb1)) = get_pb_box(&e1, pb1, &mut pb_box_cache) else {
                    continue;
                };
                let (nv11, nv12) = pb1.borrow().indices();
                for pb2 in &lpb2 {
                    let Some((t21, t22, _, _, bb2)) = get_pb_box(&e2, pb2, &mut pb_box_cache) else {
                        continue;
                    };
                    if bb1.is_out(&bb2) {
                        continue;
                    }
                    let (nv21, nv22) = pb2.borrow().indices();
                    let quick = (nv11 == nv21 && nv12 == nv22) || (nv12 == nv21 && nv11 == nv22);
                    tasks.push(EeTask {
                        pb1: pb1.clone(),
                        pb2: pb2.clone(),
                        e1: e1.clone(),
                        e2: e2.clone(),
                        t11,
                        t12,
                        t21,
                        t22,
                        bb1,
                        bb2,
                        quick,
                    });
                }
            }
        }

        let mut mpblpb: OrderedPbMap<Vec<PaveBlockHandle>> = OrderedPbMap::new();
        let mut mvcpb: Vec<(Vertex, CoupleOfPaveBlocks)> = Vec::new();
        let mut m_edges: BTreeSet<i32> = BTreeSet::new();

        // As in OCCT, intersect every pair first (they do not depend on each other), then treat the results in order.
        let mut algos: Vec<EdgeEdge> = tasks
            .iter()
            .map(|task| {
                let mut ee_algo = EdgeEdge::from_edges_ranges(
                    task.e1.clone(),
                    task.t11,
                    task.t12,
                    task.e2.clone(),
                    task.t21,
                    task.t22,
                );
                ee_algo.use_quick_coincidence_check(task.quick);
                ee_algo.set_fuzzy_value(fuzz);
                ee_algo
            })
            .collect();
        let run_parallel = self.options.run_parallel();
        let long = !tasks.iter().all(|t| is_simple_edge(&t.e1) && is_simple_edge(&t.e2));
        let done = occt_parallel::map_mut(run_parallel, long, &mut algos, &mut (), || (), |_, _, ee_algo| {
            ee_algo.perform().is_ok() && ee_algo.is_done()
        });

        for ((task, ee_algo), done) in tasks.into_iter().zip(&algos).zip(done) {
            let _ = AlgoToolsBOP::trsf_to_point(&task.bb1, &task.bb2, &Pnt::new(0.0, 0.0, 0.0), 1.0e-5);
            if !done {
                self.add_intersection_failed_warning();
                continue;
            }
            let cprts = ee_algo.common_parts();
            if cprts.is_empty() {
                continue;
            }

            let pb1 = task.pb1;
            let pb2 = task.pb2;
            let ne1 = pb1.borrow().original_edge();
            let ne2 = pb2.borrow().original_edge();
            let (t11, t12) = pb1.borrow().range();
            let (ts11, ts12, is_split1) = if pb1.borrow().has_shrunk_data() {
                let (a, b, _, sp) = pb1.borrow().shrunk_data();
                (a, b, sp)
            } else {
                (t11, t12, false)
            };
            let (t21, t22) = pb2.borrow().range();
            let (ts21, ts22, is_split2) = if pb2.borrow().has_shrunk_data() {
                let (a, b, _, sp) = pb2.borrow().shrunk_data();
                (a, b, sp)
            } else {
                (t21, t22, false)
            };
            let r11 = Range::new(t11, ts11);
            let r12 = Range::new(ts12, t12);
            let r21 = Range::new(t21, ts21);
            let r22 = Range::new(ts22, t22);

            let is_analytical = {
                let t1 = BRepAdaptorCurve::new(&task.e1).map(|b| b.get_type()).ok();
                let t2 = BRepAdaptorCurve::new(&task.e2).map(|b| b.get_type()).ok();
                matches!(
                    (t1, t2),
                    (Some(CurveType::Line), Some(CurveType::Circle))
                        | (Some(CurveType::Circle), Some(CurveType::Line))
                )
            };

            let nb_cprts = cprts.len();
            for cp in cprts {
                match cp.shape_type() {
                    ShapeEnum::Vertex => {
                        if !is_split1 || !is_split2 {
                            continue;
                        }
                        let (at1, at2) = IntTools::vertex_parameters(cp);
                        let tol = precision::confusion();
                        let cr1 = *cp.range1();
                        let cr2 = cp.ranges2()[0];

                        let mut on_pave = [
                            IntTools::is_on_pave1(at1, &r11, tol)
                                || IntTools::is_on_pave1(r11.first(), &cr1, tol),
                            IntTools::is_on_pave1(at1, &r12, tol)
                                || IntTools::is_on_pave1(r12.last(), &cr1, tol),
                            IntTools::is_on_pave1(at2, &r21, tol)
                                || IntTools::is_on_pave1(r21.first(), &cr2, tol),
                            IntTools::is_on_pave1(at2, &r22, tol)
                                || IntTools::is_on_pave1(r22.last(), &cr2, tol),
                        ];

                        let (nv0, nv1) = pb1.borrow().indices();
                        let (nv2, nv3) = pb2.borrow().indices();
                        let nvs = [nv0, nv1, nv2, nv3];

                        if (on_pave[0] && on_pave[2])
                            || (on_pave[0] && on_pave[3])
                            || (on_pave[1] && on_pave[2])
                            || (on_pave[1] && on_pave[3])
                        {
                            continue;
                        }

                        let mut v_exists = false;
                        for j in 0..4 {
                            if on_pave[j] {
                                let target_pb = if j < 2 { &pb2 } else { &pb1 };
                                on_pave[j] = self.force_interf_ve(nvs[j], target_pb, &mut m_edges);
                                if on_pave[j] {
                                    v_exists = true;
                                }
                            }
                        }

                        let Ok(vnew) =
                            AlgoTools::make_new_vertex_ee(&task.e1, at1, &task.e2, at2)
                        else {
                            continue;
                        };
                        let pnew = bt::pnt(&vnew);

                        if v_exists {
                            let p1 = AlgoTools::point_on_edge(&task.e1, at1);
                            let p2 = AlgoTools::point_on_edge(&task.e2, at2);
                            if let (Ok(p1), Ok(p2)) = (p1, p2) {
                                if p1.distance(&p2) > precision::intersection() {
                                    continue;
                                }
                            }
                            for j in 0..4 {
                                if on_pave[j] {
                                    let dist_pp = self
                                        .ds()
                                        .shape(nvs[j])
                                        .as_vertex()
                                        .map(|v| bt::pnt(&v).distance(&pnew))
                                        .unwrap_or(0.0);
                                    self.update_vertex(nvs[j], dist_pp);
                                    self.verts_to_avoid_extension.insert(nvs[j]);
                                }
                            }
                        }

                        let mut tol_vnew = bt::tolerance_vertex(&vnew);
                        if is_analytical {
                            let is_line1 = BRepAdaptorCurve::new(&task.e1)
                                .map(|b| b.get_type() == CurveType::Line)
                                .unwrap_or(false);
                            let tol_min = if is_line1 {
                                (cr1.last() - cr1.first()) / 2.0
                            } else {
                                (cr2.last() - cr2.first()) / 2.0
                            };
                            if tol_min > tol_vnew {
                                tol_vnew = tol_min;
                            }
                        }

                        // Skip if too close to a shared endpoint vertex
                        let mut shared_too_close = false;
                        for cand in [nv2, nv3] {
                            if cand == nv0 || cand == nv1 {
                                if let Some(vx) = self.ds().shape(cand).as_vertex() {
                                    let tol_vx = bt::tolerance_vertex(&vx);
                                    let d2 = pnew.square_distance(&bt::pnt(&vx));
                                    let dt2 = 100.0 * (tol_vnew + tol_vx) * (tol_vnew + tol_vx);
                                    if d2 < dt2 {
                                        shared_too_close = true;
                                        break;
                                    }
                                }
                            }
                        }
                        if shared_too_close {
                            continue;
                        }

                        let mut ee = InterfEE::default();
                        ee.set_indices(ne1, ne2);
                        ee.set_common_part(cp.clone());
                        let ix = self.ds().interf_ee().len() as i32;
                        self.ds_mut().change_interf_ee().push(ee);
                        self.ds_mut().add_interf(ne1, ne2);

                        let mut cpb = CoupleOfPaveBlocks::from_pave_blocks(pb1.clone(), pb2.clone());
                        cpb.set_index_interf(ix);
                        cpb.set_tolerance(tol_vnew);
                        mvcpb.push((vnew, cpb));
                    }
                    ShapeEnum::Edge => {
                        if nb_cprts > 1 || !pb1.borrow().has_same_bounds(&pb2.borrow()) {
                            continue;
                        }
                        let mut ee = InterfEE::default();
                        ee.set_indices(ne1, ne2);
                        ee.set_common_part(cp.clone());
                        self.ds_mut().change_interf_ee().push(ee);
                        self.ds_mut().add_interf(ne1, ne2);
                        AlgoToolsBOP::fill_map_pb_pb(&pb1, &pb2, &mut mpblpb);
                    }
                    _ => {}
                }
            }
        }

        // Post treatment
        let mut ds = self.ds.take().unwrap();
        AlgoToolsBOP::perform_common_blocks_pb(&mpblpb, &mut ds, &mut self.context);
        self.ds = Some(ds);
        self.update_vertices_of_cb();

        self.perform_new_vertices(&mut mvcpb, true);

        if !m_edges.is_empty() {
            for (_, cpb) in &mvcpb {
                if let Some(pb1) = cpb.pave_block1() {
                    m_edges.remove(&pb1.borrow().original_edge());
                }
                if let Some(pb2) = cpb.pave_block2() {
                    m_edges.remove(&pb2.borrow().original_edge());
                }
            }
            self.split_pave_blocks(&m_edges, false);
        }
    }

    /// `BOPAlgo_PaveFiller::PerformNewVertices`.
    pub(crate) fn perform_new_vertices(
        &mut self,
        mvcpb: &mut [(Vertex, CoupleOfPaveBlocks)],
        is_ee: bool,
    ) {
        if mvcpb.is_empty() {
            return;
        }
        let tol_add = self.options.fuzzy_value() / 2.0;

        let vert_tols: Vec<(Vertex, f64)> = mvcpb
            .iter()
            .map(|(v, cpb)| (v.clone(), cpb.tolerance()))
            .collect();
        let chains = AlgoToolsBOP::intersect_vertices(&vert_tols, self.options.fuzzy_value());

        for chain in chains {
            let lv: Vec<Vertex> = chain.iter().map(|&idx| mvcpb[idx].0.clone()).collect();
            let Some(v_new) = AlgoTools::make_vertex(&lv) else {
                continue;
            };
            let mut bx = BndBox::new();
            bx.add_pnt(&bt::pnt(&v_new));
            bx.set_gap(bt::tolerance_vertex(&v_new) + tol_add);

            let mut si = ShapeInfo::new();
            si.set_shape_type(ShapeEnum::Vertex);
            si.set_shape(v_new.into_shape());
            si.set_box(bx);
            let iv = self.ds_mut().append_shape_info(si);

            for &idx in &chain {
                mvcpb[idx].1.set_index(iv);
                let ix = mvcpb[idx].1.index_interf() as usize;
                if is_ee {
                    self.ds_mut().change_interf_ee()[ix].set_index_new(iv);
                } else {
                    self.ds_mut().change_interf_ef()[ix].set_index_new(iv);
                }
            }
        }

        let mut mpbli: OrderedPbMap<Vec<i32>> = OrderedPbMap::new();
        for (_, cpb) in mvcpb.iter() {
            let iv = cpb.index();
            let pb1 = cpb.pave_block1().cloned();
            let pb2 = cpb.pave_block2().cloned();
            if let Some(ref p1) = pb1 {
                mpbli.entry_or_insert_with(p1, Vec::new).push(iv);
            }
            if let Some(ref p2) = pb2 {
                if pb1.as_ref().map(|p| p.id()) != Some(p2.id()) {
                    mpbli.entry_or_insert_with(p2, Vec::new).push(iv);
                }
            }
        }

        // Departure from OCCT 8.0.2: a new vertex lying on a pave block that is in a common block lies on
        // the other pave blocks of that block too (their edges coincide there), so it is intersected with
        // them as well; whether it really lies on each is left to ComputeVE. OCCT puts it on the pave
        // blocks of its own pair only: the common block then splits on one side and comes apart, the
        // edge on the other side stays whole through the vertex, and the faces built on both come out
        // with doubled/unsplit meridian edges (a disc turned about a line through its rim: the rim
        // circle touches the turned rim at the axis, on the meridian it shares with the swept face).
        let extra: Vec<(PaveBlockHandle, Vec<i32>)> = {
            let ds = self.ds();
            let mut out = Vec::new();
            for (pb, lv) in mpbli.iter() {
                let Some(cb) = ds.common_block(pb) else {
                    continue;
                };
                for pbo in cb.borrow().pave_blocks() {
                    if pbo.id() != pb.id() {
                        out.push((pbo.clone(), lv.clone()));
                    }
                }
            }
            out
        };
        for (pbo, lv) in extra {
            let l = mpbli.entry_or_insert_with(&pbo, Vec::new);
            for nv in lv {
                if !l.contains(&nv) {
                    l.push(nv);
                }
            }
        }

        self.intersect_ve(&mpbli, false);
    }

    /// `BOPAlgo_PaveFiller::FillShrunkData(pb)`.
    pub(crate) fn fill_shrunk_data(&mut self, pb: &PaveBlockHandle) {
        let (nv1, nv2) = pb.borrow().indices();
        if nv1 < 0 || nv2 < 0 {
            return;
        }
        let ne = if pb.borrow().has_edge() {
            pb.borrow().edge()
        } else {
            pb.borrow().original_edge()
        };
        if ne < 0 {
            return;
        }
        let (Some(v1), Some(v2), Some(e)) = (
            self.ds().shape(nv1).as_vertex(),
            self.ds().shape(nv2).as_vertex(),
            self.ds().shape(ne).as_edge(),
        ) else {
            return;
        };
        let (t1, t2) = pb.borrow().range();
        let mut sr = ShrunkRange::new();
        sr.set_data(e, t1, t2, v1, v2);
        let _ = sr.perform();
        self.analyze_shrunk_data(pb, &sr);
    }

    /// `BOPAlgo_PaveFiller::AnalyzeShrunkData`.
    pub(crate) fn analyze_shrunk_data(&mut self, pb: &PaveBlockHandle, sr: &ShrunkRange) {
        if !sr.is_done() || !sr.is_splittable() {
            let (e_first, e_last) = sr.edge().map(bt::range).unwrap_or((0.0, 0.0));
            let (pb_first, pb_last) = pb.borrow().range();
            let whole_edge = pb_first <= e_first && pb_last >= e_last;
            if !sr.is_done() {
                if whole_edge {
                    self.options.add_warning(AlertKind::TooSmallEdge);
                } else {
                    self.options.add_warning(AlertKind::BadPositioning);
                }
                let (ts1, ts2) = sr.shrunk_range();
                pb.borrow_mut()
                    .set_shrunk_data(ts1, ts2, BndBox::new(), false);
                return;
            }
            if whole_edge {
                self.options.add_warning(AlertKind::NotSplittableEdge);
            } else {
                self.options.add_warning(AlertKind::BadPositioning);
            }
        }
        let (ts1, ts2) = sr.shrunk_range();
        let mut bx = *sr.bnd_box();
        let gap = bx.get_gap();
        bx.set_gap(gap + self.options.fuzzy_value() / 2.0);
        pb.borrow_mut()
            .set_shrunk_data(ts1, ts2, bx, sr.is_splittable());
    }

    /// `BOPAlgo_PaveFiller::ForceInterfVE`.
    pub(crate) fn force_interf_ve(
        &mut self,
        nv: i32,
        pb: &PaveBlockHandle,
        m_edges: &mut BTreeSet<i32>,
    ) -> bool {
        let ne = pb.borrow().original_edge();
        {
            let ds = self.ds();
            if ds.shape_info(ne).has_sub_shape(nv)
                || ds.has_interf(nv, ne)
                || ds.has_interf_shape_sub_shapes(nv, ne, true)
            {
                return true;
            }
            let (v1, v2) = pb.borrow().indices();
            if v1 == nv || v2 == nv {
                return true;
            }
        }
        let nvx = self.ds().get_same_domain_index(nv);
        let (Some(v), Some(e)) = (
            self.ds().shape(nvx).as_vertex(),
            self.ds().shape(ne).as_edge(),
        ) else {
            return false;
        };
        let Ok((flag, a_t, tol_v_new)) = self.context.compute_ve(&v, &e, self.options.fuzzy_value())
        else {
            return false;
        };
        if flag == 0 || flag == -4 {
            let mut ve = InterfVE::default();
            ve.set_indices(nv, ne);
            ve.set_parameter(a_t);
            self.ds_mut().add_interf(nv, ne);
            let nv_upd = self.update_vertex(nv, tol_v_new);
            if self.ds().is_new_shape(nv_upd) {
                ve.set_index_new(nv_upd);
            }
            self.ds_mut().change_interf_ve().push(ve);
            pb.borrow_mut().append_ext_pave(Pave::from(nv_upd, a_t));
            m_edges.insert(ne);

            let rv = self.ds().rank(nv);
            if rv >= 0 && rv == self.ds().rank(ne) {
                self.options.add_warning(AlertKind::SelfInterferingShape);
            }
            return true;
        }
        false
    }

    /// `BOPAlgo_PaveFiller::UpdateVerticesOfCB`.
    pub(crate) fn update_vertices_of_cb(&mut self) {
        let mut fence: HashSet<u64> = HashSet::new();
        let mut updates: Vec<(i32, i32, f64)> = Vec::new();
        {
            let ds = self.ds();
            for lpb in ds.pave_blocks_pool() {
                for pb in lpb {
                    if let Some(cb) = ds.common_block(pb) {
                        let pbr = cb.borrow().pave_block1().clone();
                        if !fence.insert(pbr.id()) {
                            continue;
                        }
                        let tol_cb = cb.borrow().tolerance();
                        if tol_cb > 0.0 {
                            let (v1, v2) = pbr.borrow().indices();
                            updates.push((v1, v2, tol_cb));
                        }
                    }
                }
            }
        }
        for (v1, v2, tol_cb) in updates {
            self.update_vertex(v1, tol_cb);
            self.update_vertex(v2, tol_cb);
        }
    }

    /// `BOPAlgo_PaveFiller::ForceInterfEE`.
    pub(crate) fn force_interf_ee(&mut self) {
        let nb_s = self.ds().nb_source_shapes() as i32;
        for i in 0..nb_s {
            if self.ds().shape_info(i).shape_type() == ShapeEnum::Vertex
                && self.ds().has_interf_one(i)
            {
                self.ds_mut().init_pave_blocks_for_vertex(i);
            }
        }

        let mut pair_order: Vec<(i32, i32)> = Vec::new();
        let mut pb_map: HashMap<(i32, i32), Vec<PaveBlockHandle>> = HashMap::new();
        let mut pb_fence: HashSet<u64> = HashSet::new();
        {
            let ds = self.ds();
            for i in 0..nb_s {
                let si = ds.shape_info(i);
                if si.shape_type() != ShapeEnum::Edge || !si.has_reference() || si.has_flag() {
                    continue;
                }
                for pb in ds.pave_blocks(i) {
                    let pbr = ds.real_pave_block(pb);
                    if !pb_fence.insert(pbr.id()) {
                        continue;
                    }
                    let (v1, v2) = pbr.borrow().indices();
                    let key = (v1.min(v2), v1.max(v2));
                    if let Some(list) = pb_map.get_mut(&key) {
                        list.push(pbr);
                    } else {
                        pair_order.push(key);
                        pb_map.insert(key, vec![pbr]);
                    }
                }
            }
        }
        if pb_map.is_empty() {
            return;
        }

        let si_check_mode = self.arguments.len() == 1;
        let fuzz = self.options.fuzzy_value();

        struct ForceEeTask {
            pb1: PaveBlockHandle,
            pb2: PaveBlockHandle,
            e1: Edge,
            e2: Edge,
            t11: f64,
            t12: f64,
            t21: f64,
            t22: f64,
            fuzz_use: f64,
        }
        let mut tasks: Vec<ForceEeTask> = Vec::new();

        for (nv1, nv2) in pair_order {
            let lpb = pb_map.remove(&(nv1, nv2)).unwrap_or_default();
            if lpb.len() < 2 {
                continue;
            }
            let (Some(v1), Some(v2)) = (
                self.ds().shape(nv1).as_vertex(),
                self.ds().shape(nv2).as_vertex(),
            ) else {
                continue;
            };
            let tol_add = if si_check_mode {
                fuzz
            } else {
                2.0 * bt::tolerance_vertex(&v1).max(bt::tolerance_vertex(&v2))
            };

            for i in 0..lpb.len() {
                let pb1 = &lpb[i];
                let ne1 = pb1.borrow().original_edge();
                let r1 = self.ds().rank(ne1);
                let cb1_id = self.ds().common_block(pb1).map(|c| c.id());
                let (t11, t12) = pb1.borrow().range();
                let Some(e1) = self.ds().shape(ne1).as_edge() else {
                    continue;
                };
                let Ok(bac1) = BRepAdaptorCurve::new(&e1) else {
                    continue;
                };
                let Ok(d1_res) = bac1.d1((t11 + t12) * 0.5) else {
                    continue;
                };
                let (pm, tgt1) = (d1_res.p, d1_res.d1);
                if tgt1.square_magnitude() < precision::REAL_SMALL {
                    continue;
                }
                let tgt1_n = tgt1.divided(tgt1.magnitude());

                for pb2 in &lpb[i + 1..] {
                    let ne2 = pb2.borrow().original_edge();
                    let r2 = self.ds().rank(ne2);
                    if r1 == r2 {
                        let ds = self.ds();
                        if (!ds.is_new_shape(nv1) && ds.rank(nv1) == r1)
                            || (!ds.is_new_shape(nv2) && ds.rank(nv2) == r2)
                        {
                            continue;
                        }
                    }
                    let cb2_id = self.ds().common_block(pb2).map(|c| c.id());
                    if cb1_id.is_some() && cb1_id == cb2_id {
                        continue;
                    }
                    let Some(e2) = self.ds().shape(ne2).as_edge() else {
                        continue;
                    };
                    let (t21, t22) = pb2.borrow().range();
                    let mut use_add = true;
                    if let Ok(bac2) = BRepAdaptorCurve::new(&e2) {
                        if bac1.get_type() != CurveType::Line || bac2.get_type() != CurveType::Line {
                            let Ok((Some(c2), f2, l2)) = bt::curve_transformed(&e2) else {
                                continue;
                            };
                            let Ok(proj) = ProjectPointOnCurve::with_range(&pm, &c2, f2, l2) else {
                                continue;
                            };
                            if proj.nb_points() == 0 {
                                continue;
                            }
                            let Ok(p_par) = proj.lower_distance_parameter() else {
                                continue;
                            };
                            let Ok(d1_res2) = bac2.d1(p_par) else {
                                continue;
                            };
                            let tgt2 = d1_res2.d1;
                            if tgt2.square_magnitude() < precision::REAL_SMALL {
                                continue;
                            }
                            let cos_a = tgt1_n.dot(&tgt2.divided(tgt2.magnitude()));
                            if cos_a.abs() < 0.9063 {
                                use_add = false;
                            }
                        }
                    }
                    tasks.push(ForceEeTask {
                        pb1: pb1.clone(),
                        pb2: pb2.clone(),
                        e1: e1.clone(),
                        e2,
                        t11,
                        t12,
                        t21,
                        t22,
                        fuzz_use: if use_add { fuzz + tol_add } else { fuzz },
                    });
                }
            }
        }

        if tasks.is_empty() {
            return;
        }

        let mut mpblpb: OrderedPbMap<Vec<PaveBlockHandle>> = OrderedPbMap::new();
        for task in tasks {
            let mut ee = EdgeEdge::from_edges_ranges(
                task.e1,
                task.t11,
                task.t12,
                task.e2,
                task.t21,
                task.t22,
            );
            ee.use_quick_coincidence_check(true);
            ee.set_fuzzy_value(task.fuzz_use);
            if ee.perform().is_err() || !ee.is_done() {
                self.add_intersection_failed_warning();
                continue;
            }
            let cparts = ee.common_parts();
            if cparts.len() != 1 || cparts[0].shape_type() != ShapeEnum::Edge {
                continue;
            }
            let ne1 = task.pb1.borrow().original_edge();
            let ne2 = task.pb2.borrow().original_edge();
            if self.ds().rank(ne1) == self.ds().rank(ne2) {
                self.options.add_warning(AlertKind::AcquiredSelfIntersection);
            }
            let mut interf = InterfEE::default();
            interf.set_indices(ne1, ne2);
            interf.set_common_part(cparts[0].clone());
            self.ds_mut().change_interf_ee().push(interf);
            self.ds_mut().add_interf(ne1, ne2);

            for pb in [&task.pb1, &task.pb2] {
                if let Some(cb) = self.ds().common_block(pb) {
                    for pbcb in cb.borrow().pave_blocks() {
                        AlgoToolsBOP::fill_map_pb_pb(pb, pbcb, &mut mpblpb);
                    }
                }
            }
            AlgoToolsBOP::fill_map_pb_pb(&task.pb1, &task.pb2, &mut mpblpb);
        }

        if !mpblpb.is_empty() {
            let mut ds = self.ds.take().unwrap();
            AlgoToolsBOP::perform_common_blocks_pb(&mpblpb, &mut ds, &mut self.context);
            self.ds = Some(ds);
        }
    }
}

/// `BOPAlgo_PaveFiller::GetPBBox`.
pub(crate) fn get_pb_box(
    e: &Edge,
    pb: &PaveBlockHandle,
    cache: &mut HashMap<u64, BndBox>,
) -> Option<(f64, f64, f64, f64, BndBox)> {
    let (first, last) = pb.borrow().range();
    if last - first <= precision::p_confusion() {
        return None;
    }
    if pb.borrow().has_shrunk_data() {
        let (sf, sl, bx, _) = pb.borrow().shrunk_data();
        return Some((first, last, sf, sl, bx));
    }
    let id = pb.id();
    let bx = if let Some(cached) = cache.get(&id) {
        *cached
    } else {
        let mut b = BndBox::new();
        let _ = brep_bnd::add(e.as_shape(), &mut b);
        let gap = b.get_gap();
        b.set_gap(gap + bt::tolerance_edge(e) + precision::confusion());
        cache.insert(id, b);
        b
    };
    Some((first, last, first, last, bx))
}
