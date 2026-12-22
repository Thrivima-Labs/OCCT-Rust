//! Port of `BOPAlgo_PaveFiller_5.cxx` (OCCT 8.0.2): Edge/Face intersections.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::collections::{BTreeSet, HashMap, HashSet};

use occt_bnd::BndBox;
use occt_brepadaptor::BRepAdaptorCurve;
use occt_geom::{CurveType, SurfaceType};
use occt_gp::{precision, Pnt2d};
use occt_inttools::tools::Tools as IntTools;
use occt_inttools::{EdgeFace, Range};
use occt_topo::brep::tool as bt;
use occt_topo::Builder;
use occt_topo::{Edge, Face, ShapeEnum, Vertex};

use crate::bopalgo::options::AlertKind;
use crate::bopalgo::pave_filler::{EdgeRangeDistance, GlueEnum, PaveFiller};
use crate::bopalgo::pave_filler_3::get_pb_box;
use crate::bopalgo::tools::{AlgoToolsBOP, OrderedPbMap};
use crate::bopds::{CoupleOfPaveBlocks, InterfEF, InterfVF, Pair, PaveBlockHandle};
use crate::boptools::algo_tools_2d::AlgoTools2D;
use crate::boptools::box_tree::{BoxTree, BvhBox3};
use crate::boptools::AlgoTools;

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::PerformEF`.
    pub(crate) fn perform_ef(&mut self) {
        let prof = std::env::var_os("BOP_PROFILE").is_some();
        let t0 = std::time::Instant::now();
        self.fill_shrunk_data_types(ShapeEnum::Edge, ShapeEnum::Face);
        let t1 = std::time::Instant::now();

        let pairs = {
            let (Some(ds), Some(iter)) = (&self.ds, &mut self.iterator) else {
                return;
            };
            iter.collect_pairs(ds, ShapeEnum::Edge, ShapeEnum::Face)
        };
        if pairs.is_empty() {
            return;
        }
        let n_pairs = pairs.len();

        if self.glue == GlueEnum::Full {
            for (ne, nf) in pairs {
                if !self.ds().shape_info(ne).has_flag() {
                    self.ds_mut().change_face_info(nf);
                }
            }
            return;
        }

        struct EfTask {
            ne: i32,
            nf: i32,
            pb: PaveBlockHandle,
            e: Edge,
            f: Face,
            new_sr: Range,
            pb_range: Range,
            quick: bool,
        }

        let mut tasks: Vec<EfTask> = Vec::new();
        let mut pb_box_cache: HashMap<u64, BndBox> = HashMap::new();

        for (ne, nf) in pairs {
            if self.ds().shape_info(ne).has_flag() {
                continue;
            }
            let (Some(e), Some(f)) = (
                self.ds().shape(ne).as_edge(),
                self.ds().shape(nf).as_face(),
            ) else {
                continue;
            };
            let bbf = *self.ds().shape_info(nf).bnd_box();
            let (mpbf_ids, mv_in, mv_on): (HashSet<u64>, BTreeSet<i32>, BTreeSet<i32>) = {
                let fi = self.ds_mut().change_face_info(nf);
                (
                    fi.pave_blocks_on().iter().map(|p| p.id()).collect(),
                    fi.vertices_in().clone(),
                    fi.vertices_on().clone(),
                )
            };

            let lpb = self.ds_mut().change_pave_blocks(ne).to_vec();
            for pb in lpb {
                let pbr = self.ds().real_pave_block(&pb);
                if mpbf_ids.contains(&pbr.id()) {
                    continue;
                }
                let Some((t1, t2, ts1, ts2, bbe)) = get_pb_box(&e, &pb, &mut pb_box_cache) else {
                    continue;
                };
                if bbf.is_out(&bbe) {
                    continue;
                }
                let (nv1, nv2) = pbr.borrow().indices();
                let bv1 = mv_in.contains(&nv1) || mv_on.contains(&nv1);
                let bv2 = mv_in.contains(&nv2) || mv_on.contains(&nv2);
                let quick = bv1 && bv2;

                let sr = Range::new(ts1, ts2);
                let new_sr = AlgoTools::correct_range_ef(&e, &f, &sr).unwrap_or(sr);
                let pbr_range_raw = Range::new(t1, t2);
                let pb_range =
                    AlgoTools::correct_range_ef(&e, &f, &pbr_range_raw).unwrap_or(pbr_range_raw);

                self.fpb_done.entry(nf).or_default().insert(pb.id());
                tasks.push(EfTask {
                    ne,
                    nf,
                    pb,
                    e: e.clone(),
                    f: f.clone(),
                    new_sr,
                    pb_range,
                    quick,
                });
            }
        }

        let t2 = std::time::Instant::now();
        let n_tasks = tasks.len();
        let fuzz = self.options.fuzzy_value();
        let mut m_iefc: BTreeSet<i32> = BTreeSet::new();
        let mut mvcpb: Vec<(Vertex, CoupleOfPaveBlocks)> = Vec::new();
        let mut mpbli: OrderedPbMap<Vec<i32>> = OrderedPbMap::new();
        let mut ef_perf_ns = 0u128;
        let mut ef_inface_ns = 0u128;

        for task in tasks {
            let te0 = std::time::Instant::now();
            let tol_e = bt::tolerance_edge(&task.e);
            let tol_f = bt::tolerance_face(&task.f);

            // Fast exact analytic Line-Plane transverse intersection (avoids constructing full
            // EdgeFace/IntCurveSurface adaptors on thousands of simple transverse line-plane pairs).
            let mut fast_result: Option<(Vec<occt_inttools::CommonPrt>, f64)> = None;
            if !task.quick {
                let plane_opt = self
                    .context
                    .surface_adaptor(&task.f)
                    .ok()
                    .filter(|bas| bas.get_type() == SurfaceType::Plane)
                    .and_then(|bas| bas.plane().ok());
                if let Some(plane) = plane_opt {
                    let line_opt = bt::curve_transformed(&task.e).ok().and_then(|(c_opt, _, _)| {
                        c_opt.and_then(|c3d| match c3d.as_ref() {
                            occt_geom::Curve::Line(l) => Some(*l),
                            occt_geom::Curve::Trimmed(tc) => match tc.basis_curve().as_ref() {
                                occt_geom::Curve::Line(l) => Some(*l),
                                _ => None,
                            },
                            _ => None,
                        })
                    });
                    if let Some(line) = line_opt {
                        let d_dir = occt_gp::Vec3::from_dir(line.position().direction());
                        let n_dir = occt_gp::Vec3::from_dir(plane.axis().direction());
                        let denom = d_dir.dot(&n_dir);
                        if denom.abs() > 1.0e-2 {
                            let v0 = occt_gp::Vec3::from_points(line.position().location(), plane.location());
                            let t_int = v0.dot(&n_dir) / denom;
                            let tol_sum = tol_e + tol_f + fuzz + precision::confusion();
                            let dt = tol_sum / denom.abs();
                            let (rf, rl) = task.pb_range.range();
                            let margin = (dt * 4.0).max(1.0e-4);
                            if t_int > rf + margin && t_int < rl - margin {
                                let p_int = line
                                    .position()
                                    .location()
                                    .translated(&d_dir.multiplied(t_int));
                                let p2d = {
                                    let ax = plane.position();
                                    let vp = occt_gp::Vec3::from_points(ax.location(), &p_int);
                                    Pnt2d::new(
                                        vp.dot(&occt_gp::Vec3::from_dir(ax.x_direction())),
                                        vp.dot(&occt_gp::Vec3::from_dir(ax.y_direction())),
                                    )
                                };
                                // Only take the fast path when FClass2d cleanly classifies strictly
                                // IN (well away from boundary edges); otherwise fall back to EdgeFace.
                                if let Ok(fc2d) = self.context.fclass2d(&task.f) {
                                    if matches!(fc2d.perform(&p2d), Ok(occt_topo::State::In)) {
                                        let mut cp = occt_inttools::CommonPrt::new();
                                        cp.set_edge1(task.e.clone());
                                        cp.set_type(ShapeEnum::Vertex);
                                        cp.set_range1(Range::new(t_int - dt, t_int + dt));
                                        cp.set_vertex_parameter1(t_int);
                                        fast_result = Some((vec![cp], 0.0));
                                    }
                                }
                            }
                        }
                    }
                }
            }

            let (cprts, min_d) = if let Some(res) = fast_result {
                ef_perf_ns += te0.elapsed().as_nanos();
                res
            } else {
                let mut ef = EdgeFace::new();
                ef.set_edge(task.e.clone());
                ef.set_face(task.f.clone());
                ef.set_range(task.pb_range);
                ef.set_fuzzy_value(fuzz);
                ef.use_quick_coincidence_check(task.quick);

                if ef.perform(&mut self.context).is_err() || !ef.is_done() {
                    ef_perf_ns += te0.elapsed().as_nanos();
                    self.add_intersection_failed_warning();
                    continue;
                }
                ef_perf_ns += te0.elapsed().as_nanos();
                (ef.common_parts().to_vec(), ef.minimal_distance())
            };

            if cprts.is_empty() {
                if min_d < precision::infinite() && min_d > tol_e + tol_f {
                    let (t1, t2) = task.pb.borrow().range();
                    self.distances
                        .entry(Pair::from_indices(task.ne, task.nf))
                        .or_default()
                        .push(EdgeRangeDistance {
                            first: t1,
                            last: t2,
                            distance: min_d,
                        });
                }
                continue;
            }

            let (t1, t2) = task.pb.borrow().range();
            let (nv0, nv1) = task.pb.borrow().indices();
            let is_splittable = task.pb.borrow().is_splittable();
            let (mut ts1, mut ts2) = (task.new_sr.first(), task.new_sr.last());

            if cprts[0].shape_type() == ShapeEnum::Vertex {
                self.reduce_intersection_range(nv0, nv1, task.ne, task.nf, &mut ts1, &mut ts2);
            }
            let r1 = Range::new(t1, ts1);
            let r2 = Range::new(ts2, t2);

            let line_plane = {
                let ct = BRepAdaptorCurve::new(&task.e).map(|b| b.get_type()).ok();
                let st = self
                    .context
                    .surface_adaptor(&task.f)
                    .map(|s| s.get_type())
                    .ok();
                matches!((ct, st), (Some(CurveType::Line), Some(SurfaceType::Plane)))
            };

            let (mv_on, mv_in): (BTreeSet<i32>, BTreeSet<i32>) = {
                let fi = self.ds_mut().change_face_info(task.nf);
                (fi.vertices_on().clone(), fi.vertices_in().clone())
            };

            for cp in &cprts {
                match cp.shape_type() {
                    ShapeEnum::Vertex => {
                        let a_t = IntTools::vertex_parameter(cp);
                        let Ok(vnew) = AlgoTools::make_new_vertex_ef(&task.e, a_t, &task.f) else {
                            continue;
                        };
                        let r = cp.range1();
                        let tol_decide = 5.0e-8;
                        let mut on_pave = [
                            IntTools::is_in_range(&r1, r, tol_decide),
                            IntTools::is_in_range(&r2, r, tol_decide),
                        ];

                        if (on_pave[0] && on_pave[1]) || (line_plane && (on_pave[0] || on_pave[1])) {
                            let bv0 = check_face_paves(nv0, &mv_on, &mv_in);
                            let bv1 = check_face_paves(nv1, &mv_on, &mv_in);
                            if bv0 && bv1 {
                                let mut cp_e = cp.clone();
                                cp_e.set_type(ShapeEnum::Edge);
                                let mut ef_i = InterfEF::default();
                                ef_i.set_indices(task.ne, task.nf);
                                ef_i.set_common_part(cp_e);
                                self.ds_mut().change_interf_ef().push(ef_i);
                                self.ds_mut().add_interf(task.ne, task.nf);
                                m_iefc.insert(task.nf);
                                AlgoToolsBOP::fill_map_pb_int(&task.pb, task.nf, &mut mpbli);
                                break;
                            }
                        }

                        if !is_splittable {
                            continue;
                        }

                        let nvs = [nv0, nv1];
                        for j in 0..2 {
                            if on_pave[j] && !check_face_paves(nvs[j], &mv_on, &mv_in) {
                                on_pave[j] = self.force_interf_vf(nvs[j], task.nf);
                            }
                        }

                        if on_pave[0] || on_pave[1] {
                            let pnew = bt::pnt(&vnew);
                            let min_dist = self
                                .context
                                .project_point_on_face(&pnew, &task.f)
                                .ok()
                                .flatten()
                                .map(|(_, _, d, _)| d)
                                .unwrap_or(precision::infinite());
                            if min_dist >= precision::intersection() {
                                continue;
                            }
                            for j in 0..2 {
                                if on_pave[j] {
                                    if let Some(v) = self.ds().shape(nvs[j]).as_vertex() {
                                        let dist_pp = bt::pnt(&v).distance(&pnew);
                                        let tol_v = bt::tolerance_vertex(&v);
                                        let mut max_d = 1.0e4 * tol_v;
                                        if tol_v < 0.01 {
                                            max_d = max_d.min(0.1);
                                        }
                                        if dist_pp < max_d {
                                            self.update_vertex(nvs[j], dist_pp);
                                            self.verts_to_avoid_extension.insert(nvs[j]);
                                        }
                                    }
                                }
                            }
                            continue;
                        }

                        if self.check_face_paves_vertex(&vnew, &mv_on) {
                            continue;
                        }

                        let mut tol_vnew = bt::tolerance_vertex(&vnew).max(tol_e.max(tol_f));
                        let _ = Builder.update_vertex_tol(&vnew, tol_vnew);
                        if line_plane {
                            tol_vnew = tol_vnew.max((r.last() - r.first()) / 2.0);
                        }
                        let pnew = bt::pnt(&vnew);
                        let ti0 = std::time::Instant::now();
                        let in_face = self
                            .context
                            .is_point_in_face_3d(&pnew, &task.f, tol_vnew)
                            .unwrap_or(false);
                        ef_inface_ns += ti0.elapsed().as_nanos();
                        if !in_face {
                            continue;
                        }

                        m_iefc.insert(task.nf);
                        let mut ef_i = InterfEF::default();
                        ef_i.set_indices(task.ne, task.nf);
                        ef_i.set_common_part(cp.clone());
                        let ix = self.ds().interf_ef().len() as i32;
                        self.ds_mut().change_interf_ef().push(ef_i);
                        self.ds_mut().add_interf(task.ne, task.nf);

                        let mut cpb =
                            CoupleOfPaveBlocks::from_pave_blocks(task.pb.clone(), task.pb.clone());
                        cpb.set_index_interf(ix);
                        cpb.set_tolerance(tol_vnew);
                        mvcpb.push((vnew, cpb));
                    }
                    ShapeEnum::Edge => {
                        m_iefc.insert(task.nf);
                        let mut ef_i = InterfEF::default();
                        ef_i.set_indices(task.ne, task.nf);
                        let bv0 = check_face_paves(nv0, &mv_on, &mv_in);
                        let bv1 = check_face_paves(nv1, &mv_on, &mv_in);
                        if !bv0 || !bv1 {
                            self.ds_mut().change_interf_ef().push(ef_i);
                            self.ds_mut().add_interf(task.ne, task.nf);
                            break;
                        }
                        ef_i.set_common_part(cp.clone());
                        self.ds_mut().change_interf_ef().push(ef_i);
                        self.ds_mut().add_interf(task.ne, task.nf);
                        AlgoToolsBOP::fill_map_pb_int(&task.pb, task.nf, &mut mpbli);
                    }
                    _ => {}
                }
            }
        }

        let t3 = std::time::Instant::now();
        // Post treatment
        let mut ds = self.ds.take().unwrap();
        AlgoToolsBOP::perform_common_blocks_faces(&mpbli, &mut ds, &mut self.context);
        self.ds = Some(ds);
        self.update_vertices_of_cb();
        self.perform_new_vertices(&mut mvcpb, false);
        self.ds_mut().update_face_info_in_set(&m_iefc);
        let t4 = std::time::Instant::now();
        if prof && (t4 - t0).as_secs_f64() * 1e3 >= 0.4 {
            eprintln!(
                "    [EF pairs={n_pairs} tasks={n_tasks}] shrunk={:.3}ms prep={:.3}ms ef_perf={:.3}ms in_face={:.3}ms rest_loop={:.3}ms post={:.3}ms",
                (t1 - t0).as_secs_f64() * 1e3,
                (t2 - t1).as_secs_f64() * 1e3,
                ef_perf_ns as f64 * 1e-6,
                ef_inface_ns as f64 * 1e-6,
                ((t3 - t2).as_nanos().saturating_sub(ef_perf_ns + ef_inface_ns)) as f64 * 1e-6,
                (t4 - t3).as_secs_f64() * 1e3,
            );
        }
    }

    fn check_face_paves_vertex(&self, v_new: &Vertex, mv_on: &BTreeSet<i32>) -> bool {
        let ds = self.ds();
        for &nv in mv_on {
            if let Some(v) = ds.shape(nv).as_vertex() {
                if AlgoTools::compute_vv(v_new, &v, precision::confusion()) == 0 {
                    return true;
                }
            }
        }
        false
    }

    /// `BOPAlgo_PaveFiller::ForceInterfVF`.
    pub(crate) fn force_interf_vf(&mut self, nv: i32, nf: i32) -> bool {
        let (Some(v), Some(f)) = (
            self.ds().shape(nv).as_vertex(),
            self.ds().shape(nf).as_face(),
        ) else {
            return false;
        };
        let Ok((flag, u, v_p, tol_v_new)) =
            self.context.compute_vf(&v, &f, self.options.fuzzy_value())
        else {
            return false;
        };
        if flag == 0 || flag == -2 {
            let mut vf = InterfVF::default();
            vf.set_indices(nv, nf);
            vf.set_uv(u, v_p);
            self.ds_mut().add_interf(nv, nf);
            let nvx = self.update_vertex(nv, tol_v_new);
            if self.ds().is_new_shape(nvx) {
                vf.set_index_new(nvx);
            }
            self.ds_mut().change_interf_vf().push(vf);
            self.ds_mut()
                .change_face_info(nf)
                .change_vertices_in()
                .insert(nvx);

            let rv = self.ds().rank(nv);
            if rv >= 0 && rv == self.ds().rank(nf) {
                self.options.add_warning(AlertKind::SelfInterferingShape);
            }
            return true;
        }
        false
    }

    /// `BOPAlgo_PaveFiller::ReduceIntersectionRange`.
    pub(crate) fn reduce_intersection_range(
        &self,
        v1: i32,
        v2: i32,
        e: i32,
        f: i32,
        ts1: &mut f64,
        ts2: &mut f64,
    ) {
        let ds = self.ds();
        if !ds.is_new_shape(v1) && !ds.is_new_shape(v2) {
            return;
        }
        if !ds.has_interf_shape_sub_shapes(e, f, true) {
            return;
        }
        let ees = ds.interf_ee();
        if ees.is_empty() {
            return;
        }
        let mfe: HashSet<i32> = ds
            .shape_info(f)
            .sub_shapes()
            .iter()
            .copied()
            .filter(|&idx| ds.shape_info(idx).shape_type() == ShapeEnum::Edge)
            .collect();
        for ee in ees {
            let Some(nv) = ee.get_index_new() else {
                continue;
            };
            if nv != v1 && nv != v2 {
                continue;
            }
            let (ne1, ne2) = ee.indices();
            if (e != ne1 && e != ne2) || (!mfe.contains(&ne1) && !mfe.contains(&ne2)) {
                continue;
            }
            let cp = ee.common_part();
            let cr = if e == ne1 {
                *cp.range1()
            } else if let Some(r) = cp.ranges2().first() {
                *r
            } else {
                continue;
            };
            let (tr1, tr2) = cr.range();
            if nv == v1 {
                if *ts1 < tr2 {
                    *ts1 = tr2;
                }
            } else if *ts2 > tr1 {
                *ts2 = tr1;
            }
        }
    }

    /// `BOPAlgo_PaveFiller::ForceInterfEF`.
    pub(crate) fn force_interf_ef(&mut self) {
        if !self.is_primary {
            return;
        }
        let mut mpbs: Vec<PaveBlockHandle> = Vec::new();
        let mut seen: HashSet<u64> = HashSet::new();
        {
            let ds = self.ds();
            let nb_s = ds.nb_source_shapes() as i32;
            for ne in 0..nb_s {
                let si = ds.shape_info(ne);
                if si.shape_type() != ShapeEnum::Edge || !si.has_reference() || si.has_flag() {
                    continue;
                }
                for pb in ds.pave_blocks(ne) {
                    let pbr = ds.real_pave_block(pb);
                    if seen.insert(pbr.id()) {
                        mpbs.push(pbr);
                    }
                }
            }
        }
        self.force_interf_ef_pbs(&mpbs, true);
    }

    pub(crate) fn force_interf_ef_pbs(&mut self, mpbs: &[PaveBlockHandle], add_interf: bool) {
        if mpbs.is_empty() {
            return;
        }
        let mut bb_tree = BoxTree::with_capacity(mpbs.len());
        let mut pb_list: Vec<PaveBlockHandle> = Vec::with_capacity(mpbs.len());

        for pb in mpbs {
            let valid = pb.borrow().has_shrunk_data() && self.ds().is_valid_shrunk_data(pb);
            if !valid {
                self.fill_shrunk_data(pb);
                if !pb.borrow().has_shrunk_data() {
                    continue;
                }
            }
            let (_, _, pb_box, _) = pb.borrow().shrunk_data();
            let idx = pb_list.len() as i32;
            pb_list.push(pb.clone());
            bb_tree.add_bnd(idx, &pb_box);
        }
        bb_tree.build();

        let si_check_mode = self.arguments.len() == 1;
        let fuzz = self.options.fuzzy_value();

        struct ForceEfTask {
            ne: i32,
            nf: i32,
            pb: PaveBlockHandle,
            e: Edge,
            f: Face,
            fuzz_use: f64,
            range: Range,
        }
        let mut tasks: Vec<ForceEfTask> = Vec::new();
        let mut selected: Vec<i32> = Vec::new();
        let nb_s = self.ds().nb_source_shapes() as i32;

        for nf in 0..nb_s {
            let (shape_type, has_ref, box_f, f_opt) = {
                let si = self.ds().shape_info(nf);
                (
                    si.shape_type(),
                    si.has_reference(),
                    *si.bnd_box(),
                    si.shape().and_then(|s| s.as_face()),
                )
            };
            if shape_type != ShapeEnum::Face || !has_ref {
                continue;
            }
            let Some(f) = f_opt else {
                continue;
            };
            let Some(qbox) = BvhBox3::from_bnd(&box_f) else {
                continue;
            };
            selected.clear();
            bb_tree.select_box(&qbox, &mut selected);
            if selected.is_empty() {
                continue;
            }

            let (mvf, mpb_f_ids): (BTreeSet<i32>, HashSet<u64>) = {
                let fi = self.ds().face_info(nf).unwrap();
                let mut mvf = BTreeSet::new();
                for vs in [fi.vertices_on(), fi.vertices_in(), fi.vertices_sc()] {
                    mvf.extend(vs.iter().copied());
                }
                let mut mpb_ids = HashSet::new();
                for pbs in [fi.pave_blocks_on(), fi.pave_blocks_in(), fi.pave_blocks_sc()] {
                    for pb in pbs.iter() {
                        mpb_ids.insert(pb.id());
                        let (v1, v2) = pb.borrow().indices();
                        mvf.insert(v1);
                        mvf.insert(v2);
                    }
                }
                (mvf, mpb_ids)
            };

            let stype = self
                .context
                .surface_adaptor(&f)
                .map(|s| s.get_type())
                .ok();

            for &sel in &selected {
                let pb = &pb_list[sel as usize];
                if mpb_f_ids.contains(&pb.id()) {
                    continue;
                }
                let (nv1, nv2) = pb.borrow().indices();
                if !mvf.contains(&nv1) || !mvf.contains(&nv2) {
                    continue;
                }
                let ne = if pb.borrow().has_edge() {
                    pb.borrow().edge()
                } else {
                    let orig = pb.borrow().original_edge();
                    if orig < 0 || self.ds().rank(nf) == self.ds().rank(orig) {
                        continue;
                    }
                    orig
                };
                let Some(e) = self.ds().shape(ne).as_edge() else {
                    continue;
                };
                let Ok(bac) = BRepAdaptorCurve::new(&e) else {
                    continue;
                };
                let (ts0, ts1, _, _) = pb.borrow().shrunk_data();
                let tm = AlgoTools2D::intermediate_point(ts0, ts1);
                let Ok(d1_res) = bac.d1(tm) else {
                    continue;
                };
                let (p_on_e, ve_tgt) = (d1_res.p, d1_res.d1);
                if ve_tgt.square_magnitude() < precision::REAL_SMALL {
                    continue;
                }
                let (Some(v1), Some(v2)) = (
                    self.ds().shape(nv1).as_vertex(),
                    self.ds().shape(nv2).as_vertex(),
                ) else {
                    continue;
                };
                let tol_check = if si_check_mode {
                    fuzz
                } else {
                    2.0 * bt::tolerance_vertex(&v1).max(bt::tolerance_vertex(&v2))
                };

                let (dist_mid, u, v_p, p_on_s) = match self.context.project_point_on_face(&p_on_e, &f)
                {
                    Ok(Some((u, v_p, d, ps))) => (d, u, v_p, ps),
                    _ => continue,
                };
                if dist_mid > tol_check + fuzz {
                    continue;
                }
                if !self
                    .context
                    .is_point_in_face_2d(&f, &Pnt2d::new(u, v_p))
                    .unwrap_or(false)
                {
                    continue;
                }

                let mut use_add = true;
                if stype != Some(SurfaceType::Plane) || bac.get_type() != CurveType::Line {
                    let vf_norm = occt_gp::Vec3::from_points(&p_on_s, &p_on_e);
                    if vf_norm.square_magnitude() > precision::REAL_SMALL {
                        let cos_a = vf_norm
                            .divided(vf_norm.magnitude())
                            .dot(&ve_tgt.divided(ve_tgt.magnitude()));
                        if cos_a.abs() > 0.4226 {
                            use_add = false;
                        }
                    }
                }

                let mut tol_add = 0.0;
                if use_add {
                    for t_end in [ts0, ts1] {
                        if let Ok(p) = bac.d0(t_end) {
                            if let Ok(Some((_, _, d, _))) =
                                self.context.project_point_on_face(&p, &f)
                            {
                                if d < tol_check && d > tol_add {
                                    tol_add = d;
                                }
                            }
                        }
                    }
                    if tol_add > 0.0 {
                        tol_add -= bt::tolerance_edge(&e) + bt::tolerance_face(&f);
                        if tol_add < 0.0 {
                            tol_add = 0.0;
                        }
                    }
                }

                let do_intersect = if tol_add > 0.0 {
                    true
                } else {
                    !self
                        .fpb_done
                        .get(&nf)
                        .map(|s| s.contains(&pb.id()))
                        .unwrap_or(false)
                };
                if do_intersect {
                    let (rp1, rp2) = pb.borrow().range();
                    tasks.push(ForceEfTask {
                        ne,
                        nf,
                        pb: pb.clone(),
                        e,
                        f: f.clone(),
                        fuzz_use: fuzz + tol_add,
                        range: Range::new(rp1, rp2),
                    });
                }
            }
        }

        if tasks.is_empty() {
            return;
        }

        let mut mpbli: OrderedPbMap<Vec<i32>> = OrderedPbMap::new();
        for task in tasks {
            let mut ef = EdgeFace::new();
            ef.set_edge(task.e);
            ef.set_face(task.f);
            ef.set_fuzzy_value(task.fuzz_use);
            ef.use_quick_coincidence_check(true);
            ef.set_range(task.range);

            if ef.perform(&mut self.context).is_err() || !ef.is_done() {
                self.add_intersection_failed_warning();
                continue;
            }
            let cparts = ef.common_parts();
            if cparts.len() != 1 || cparts[0].shape_type() != ShapeEnum::Edge {
                continue;
            }
            if add_interf {
                let mut ef_i = InterfEF::default();
                ef_i.set_indices(task.ne, task.nf);
                ef_i.set_common_part(cparts[0].clone());
                self.ds_mut().change_interf_ef().push(ef_i);
                self.ds_mut().add_interf(task.ne, task.nf);
            }
            self.ds_mut()
                .change_face_info(task.nf)
                .change_pave_blocks_in()
                .add(task.pb.clone());
            if add_interf {
                AlgoToolsBOP::fill_map_pb_int(&task.pb, task.nf, &mut mpbli);
            }
        }

        if !mpbli.is_empty() {
            let mut ds = self.ds.take().unwrap();
            AlgoToolsBOP::perform_common_blocks_faces(&mpbli, &mut ds, &mut self.context);
            self.ds = Some(ds);
        }
    }
}

fn check_face_paves(nv: i32, mv_on: &BTreeSet<i32>, mv_in: &BTreeSet<i32>) -> bool {
    mv_on.contains(&nv) || mv_in.contains(&nv)
}
