//! Port of `BOPAlgo_PaveFiller_6.cxx` (OCCT 8.0.2): Face/Face intersections,
//! section curve paving, `MakeBlocks`, `PostTreatFF`, `UpdateFaceInfo`,
//! `UpdateBlocksWithSharedVertices`, and `RemoveMicroEdges`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use occt_bnd::BndBox;
use occt_brepadaptor::BRepAdaptorSurface;
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_extrema2::brep_bnd;
use occt_geom::{CurveType, GeomAdaptorCurve, GeomCurve, Surface, SurfaceType};
use occt_gp::{precision, Pnt, Vec3};
use occt_inttools::tools::Tools as IntTools;
use occt_inttools::{Context, Curve3d, FaceFace};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Explorer};
use occt_topo::{Face, ShapeEnum};

use crate::bopalgo::pave_filler::{GlueEnum, PaveFiller};
use crate::bopalgo::pave_filler_6_post::{
    DmExEdges, Mscpb, Mvi, PbFacesMap, ShapeKey,
};
use crate::bopds::{
    CoupleOfPaveBlocks, Curve, IndexedPbSet, InterfFF, Pave, PaveBlockHandle, Point, ShapeInfo,
};
use crate::boptools::parallel::{is_flat, is_simple_face};
use crate::boptools::algo_tools_3d::AlgoTools3D;
use crate::boptools::box_tree::{BoxTree, BvhBox3};
use crate::boptools::AlgoTools;

fn is_plane_ff(s: &occt_geom::HSurface) -> bool {
    match s.as_ref() {
        Surface::Plane(_) => true,
        Surface::Offset(off) => matches!(off.basis_surface().as_ref(), Surface::Plane(_)),
        Surface::RectangularTrimmed(rts) => matches!(rts.basis_surface().as_ref(), Surface::Plane(_)),
        _ => false,
    }
}

fn tolerance_ff(bas1: &BRepAdaptorSurface, bas2: &BRepAdaptorSurface) -> f64 {
    let mut tol_ff = bas1.tolerance().max(bas2.tolerance());
    let is_ana = |t: SurfaceType| {
        matches!(
            t,
            SurfaceType::Plane
                | SurfaceType::Cylinder
                | SurfaceType::Cone
                | SurfaceType::Sphere
                | SurfaceType::Torus
                | SurfaceType::SurfaceOfExtrusion
        )
    };
    let t1 = bas1.get_type();
    let t2 = bas2.get_type();
    if !is_ana(t1) || !is_ana(t2) {
        tol_ff = tol_ff.max(5.0e-6);
    }
    tol_ff
}

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::PerformFF`.
    pub(crate) fn perform_ff(&mut self) {
        let pairs = {
            let (Some(ds), Some(iter)) = (&self.ds, &mut self.iterator) else {
                return;
            };
            iter.collect_pairs(ds, ShapeEnum::Face, ShapeEnum::Face)
        };

        let mut mi_fence: BTreeSet<i32> = BTreeSet::new();
        for &(nf1, nf2) in &pairs {
            mi_fence.insert(nf1);
            mi_fence.insert(nf2);
        }
        {
            let ds = self.ds();
            for i in 0..ds.nb_source_shapes() as i32 {
                let si = ds.shape_info(i);
                if si.shape_type() == ShapeEnum::Face && si.has_reference() {
                    mi_fence.insert(i);
                }
            }
        }
        self.ds_mut().update_face_info_on_set(&mi_fence);
        self.ds_mut().update_face_info_in_set(&mi_fence);

        if pairs.is_empty() {
            return;
        }

        let b_approx = self.section_attribute.approximation;
        let b_c2d1 = self.section_attribute.pcurve_on_s1;
        let b_c2d2 = self.section_attribute.pcurve_on_s2;
        let approx_tol = 1.0e-7;
        let fuzz = self.options.fuzzy_value();

        struct FfTask {
            nf1: i32,
            nf2: i32,
            f1: Face,
            f2: Face,
            tol_ff: f64,
        }
        struct FfResult {
            tangent_faces: bool,
            interferes: bool,
            curves: Vec<(Curve3d, BndBox, f64)>,
            nb_curves: usize,
            points: Vec<Pnt>,
        }
        let mut tasks: Vec<FfTask> = Vec::new();

        for (nf1, nf2) in pairs {
            if self.glue != GlueEnum::Off {
                let mut ff = InterfFF::default();
                ff.set_indices(nf1, nf2);
                ff.set_tangent_faces(false);
                self.ds_mut().change_interf_ff().push(ff);
                continue;
            }
            let (Some(f1), Some(f2)) = (
                self.ds().shape(nf1).as_face(),
                self.ds().shape(nf2).as_face(),
            ) else {
                continue;
            };
            let (Ok(bas1), Ok(bas2)) = (
                self.context.surface_adaptor(&f1).cloned(),
                self.context.surface_adaptor(&f2).cloned(),
            ) else {
                continue;
            };
            let st1 = bas1.get_type();
            let st2 = bas2.get_type();
            if st1 == SurfaceType::Plane && st2 == SurfaceType::Plane && !self.check_planes(nf1, nf2)
            {
                let mut ff = InterfFF::default();
                ff.set_indices(nf1, nf2);
                self.ds_mut().change_interf_ff().push(ff);
                continue;
            }
            let _ = is_plane_ff;
            let tol_ff = tolerance_ff(&bas1, &bas2);
            tasks.push(FfTask {
                nf1,
                nf2,
                f1,
                f2,
                tol_ff,
            });
        }

        // The pairs do not depend on each other. Each thread has its own context, as in BOPTools_Parallel; this one
        // keeps what it already holds.
        let run_parallel = self.options.run_parallel();
        let simple = |a: &Face, b: &Face| is_flat(a) && is_simple_face(b);
        let long = !tasks.iter().all(|t| simple(&t.f1, &t.f2) || simple(&t.f2, &t.f1));
        let results = occt_parallel::map_mut(run_parallel, long, &mut tasks, &mut self.context, Context::new, |ctx, _, task| {
            let mut ff_algo = FaceFace::new();
            ff_algo.set_parameters(b_approx, b_c2d1, b_c2d2, approx_tol);
            ff_algo.set_fuzzy_value(fuzz);

            if ff_algo
                .perform(&task.f1, &task.f2, ctx)
                .is_err()
                || !ff_algo.is_done()
            {
                return None;
            }

            let tangent_faces = ff_algo.tangent_faces();
            let _ = ff_algo.prepare_lines3d(false);
            let curves_in = ff_algo.lines().map(|s| s.to_vec()).unwrap_or_default();
            let points_in = ff_algo.points().to_vec();

            let interferes = !curves_in.is_empty() || !points_in.is_empty();

            let mut box_expand = task.tol_ff;
            if !curves_in.is_empty() {
                let max_v_tol = bt::max_tolerance(task.f1.as_shape(), ShapeEnum::Vertex)
                    .max(bt::max_tolerance(task.f2.as_shape(), ShapeEnum::Vertex));
                box_expand += max_v_tol;
            }

            let nb_curves = curves_in.len();
            let mut curves = Vec::with_capacity(nb_curves);
            for ic in curves_in {
                let mut bx = BndBox::new();
                if IntTools::check_curve(&ic, &mut bx).unwrap_or(false) {
                    let tol_ic = ic.tolerance().max(task.tol_ff);
                    bx.enlarge(box_expand);
                    curves.push((ic, bx, tol_ic));
                }
            }

            let points = points_in.iter().map(|pi| *pi.p1().pnt()).collect();
            Some(FfResult { tangent_faces, interferes, curves, nb_curves, points })
        });

        for (task, res) in tasks.iter().zip(results) {
            let mut ff = InterfFF::default();
            ff.set_indices(task.nf1, task.nf2);
            let Some(res) = res else {
                self.ds_mut().change_interf_ff().push(ff);
                self.add_intersection_failed_warning();
                continue;
            };
            if res.interferes {
                self.ds_mut().add_interf(task.nf1, task.nf2);
            }
            ff.set_tangent_faces(res.tangent_faces);
            ff.init(res.nb_curves, res.points.len());
            for (curve, bx, tol) in res.curves {
                let mut nc = Curve::new();
                nc.set_curve(curve);
                nc.set_box(bx);
                nc.set_tolerance(tol);
                ff.change_curves().push(nc);
            }
            for pnt in res.points {
                let mut np = Point::new();
                np.set_pnt(pnt);
                ff.change_points().push(np);
            }
            self.ds_mut().change_interf_ff().push(ff);
        }
    }

    /// `BOPAlgo_PaveFiller::CheckPlanes`.
    fn check_planes(&mut self, nf1: i32, nf2: i32) -> bool {
        let (mv_in1, mv_on1): (BTreeSet<i32>, BTreeSet<i32>) = {
            let fi1 = self.ds_mut().change_face_info(nf1);
            (fi1.vertices_in().clone(), fi1.vertices_on().clone())
        };
        let (mv_in2, mv_on2): (BTreeSet<i32>, BTreeSet<i32>) = {
            let fi2 = self.ds_mut().change_face_info(nf2);
            (fi2.vertices_in().clone(), fi2.vertices_on().clone())
        };
        let mut cnt = 0;
        for vset in [&mv_in2, &mv_on2] {
            for &nv2 in vset {
                if mv_in1.contains(&nv2) || mv_on1.contains(&nv2) {
                    cnt += 1;
                    if cnt > 1 {
                        return true;
                    }
                }
            }
        }
        false
    }

    /// `BOPAlgo_PaveFiller::MakeBlocks`.
    pub(crate) fn make_blocks(&mut self) {
        if self.glue != GlueEnum::Off {
            return;
        }
        let nb_ff_init = self.ds().interf_ff().len();
        if nb_ff_init == 0 {
            return;
        }

        let mut ff_to_recheck: Vec<usize> = Vec::new();
        let mut total_ff = nb_ff_init;
        let mut mscpb: Mscpb = Mscpb::new();
        let mut mvi: Mvi = Mvi::new();
        let mut micro_pb: Vec<PaveBlockHandle> = Vec::new();
        let mut dm_vlv: BTreeMap<i32, Vec<i32>> = BTreeMap::new();
        let mut dm_new_sd: BTreeMap<i32, i32> = BTreeMap::new();
        let mut dm_ex_edges: DmExEdges = DmExEdges::new();
        let mut pb_faces_map: PbFacesMap = PbFacesMap::new();
        let mut mpb_add: HashSet<u64> = HashSet::new();
        let mut verts_on_rejected_pb: Vec<occt_topo::Shape> = Vec::new();
        let mut verts_on_rejected_set: HashSet<ShapeKey> = HashSet::new();

        // Pre-index VV/VE/EE/VF/EF stick interferences once (O(total_interfs)) instead of
        // scanning all interferences on every FF pair (which was O(N_ff * N_ef)).
        let mut stick_adj: HashMap<i32, Vec<(i32, i32, bool)>> = HashMap::new();
        let mut self_rank_sticks: Vec<(i32, i32, i32, bool)> = Vec::new();
        {
            let ds = self.ds();
            let mut push_stick = |i1: i32, i2: i32, nv: i32, is_ef: bool| {
                let sd = ds.get_same_domain_index(nv);
                stick_adj.entry(i1).or_default().push((i2, sd, is_ef));
                if i2 != i1 {
                    stick_adj.entry(i2).or_default().push((i1, sd, is_ef));
                }
                if ds.rank(i1) == ds.rank(i2) {
                    self_rank_sticks.push((i1, i2, sd, is_ef));
                }
            };
            for vv in ds.interf_vv() {
                if let Some(nv) = vv.get_index_new() {
                    push_stick(vv.index1(), vv.index2(), nv, false);
                }
            }
            for ve in ds.interf_ve() {
                if let Some(nv) = ve.get_index_new() {
                    push_stick(ve.index1(), ve.index2(), nv, false);
                }
            }
            for ee in ds.interf_ee() {
                if let Some(nv) = ee.get_index_new() {
                    push_stick(ee.index1(), ee.index2(), nv, false);
                }
            }
            for vf in ds.interf_vf() {
                if let Some(nv) = vf.get_index_new() {
                    push_stick(vf.index1(), vf.index2(), nv, false);
                }
            }
            for ef in ds.interf_ef() {
                if let Some(nv) = ef.get_index_new() {
                    push_stick(ef.index1(), ef.index2(), nv, true);
                }
            }
        }

        // Per-face BVH caches for large faces (e.g. a plate face with thousands of IN vertices/edges),
        // turning O(N_ff * N_v) copies & scans into O(N_ff * log N_v) spatial queries.
        const LARGE_FACE_THRESH: usize = 64;
        let mut face_v_cache: HashMap<i32, (Vec<i32>, BoxTree)> = HashMap::new();
        let mut face_pb_cache: HashMap<i32, (Vec<PaveBlockHandle>, BoxTree)> = HashMap::new();
        let mut v_sel_buf: Vec<i32> = Vec::new();
        let mut pb_sel_buf: Vec<i32> = Vec::new();
        let fuzz_global = self.options.fuzzy_value();

        let mut i = 0;
        while i < total_ff {
            let cur_ind = if i < nb_ff_init {
                i
            } else {
                ff_to_recheck[i - nb_ff_init]
            };
            i += 1;

            let (nf1, nf2, nb_p, nb_c) = {
                let ff = &self.ds().interf_ff()[cur_ind];
                (ff.index1(), ff.index2(), ff.points().len(), ff.curves().len())
            };
            if nb_p == 0 && nb_c == 0 {
                continue;
            }
            let (Some(f1), Some(f2)) = (
                self.ds().shape(nf1).as_face(),
                self.ds().shape(nf2).as_face(),
            ) else {
                continue;
            };
            let tol_ff = bt::tolerance_face(&f1).max(bt::tolerance_face(&f2));
            let _ = self.ds_mut().change_face_info(nf1);
            let _ = self.ds_mut().change_face_info(nf2);

            let mut mv_on_in = BTreeSet::new();
            let mut mv_common = BTreeSet::new();
            let mut mpb_on_in = IndexedPbSet::new();
            let mut mpb_common = HashSet::new();

            let (n1_v, n1_pb, n2_v, n2_pb) = {
                let ds = self.ds();
                let (fi1, fi2) = (ds.face_info(nf1).unwrap(), ds.face_info(nf2).unwrap());
                (
                    fi1.vertices_on().len() + fi1.vertices_in().len(),
                    fi1.pave_blocks_on().len() + fi1.pave_blocks_in().len(),
                    fi2.vertices_on().len() + fi2.vertices_in().len(),
                    fi2.pave_blocks_on().len() + fi2.pave_blocks_in().len(),
                )
            };

            if n1_v <= LARGE_FACE_THRESH
                && n2_v <= LARGE_FACE_THRESH
                && n1_pb <= LARGE_FACE_THRESH
                && n2_pb <= LARGE_FACE_THRESH
            {
                self.ds().sub_shapes_on_in(
                    nf1,
                    nf2,
                    &mut mv_on_in,
                    &mut mv_common,
                    &mut mpb_on_in,
                    &mut mpb_common,
                );
            } else {
                // Build union bounding box of this FF pair's curves and points.
                let mut pair_box = BndBox::new();
                {
                    let ff = &self.ds().interf_ff()[cur_ind];
                    for nc in ff.curves() {
                        pair_box.add(nc.bnd_box());
                    }
                    for pt in ff.points() {
                        pair_box.add_pnt(pt.pnt());
                    }
                }
                pair_box.enlarge(tol_ff + fuzz_global + 1.0e-4);
                let pair_bvh = BvhBox3::from_bnd(&pair_box);

                let ds = self.ds();
                let fi1 = ds.face_info(nf1).unwrap();
                let fi2 = ds.face_info(nf2).unwrap();

                // Common vertices: iterate the smaller face's vertices.
                let (fi_vs, fi_vb) = if n1_v <= n2_v { (fi1, fi2) } else { (fi2, fi1) };
                for vs in [fi_vs.vertices_on(), fi_vs.vertices_in()] {
                    for &nv in vs {
                        if fi_vb.vertices_on().contains(&nv) || fi_vb.vertices_in().contains(&nv) {
                            mv_common.insert(nv);
                            mv_on_in.insert(nv);
                        }
                    }
                }
                // Common pave blocks: iterate the smaller face's pave blocks.
                let (fi_ps, fi_pb) = if n1_pb <= n2_pb { (fi1, fi2) } else { (fi2, fi1) };
                for pbs in [fi_ps.pave_blocks_on(), fi_ps.pave_blocks_in()] {
                    for pb in pbs.iter() {
                        if fi_pb.pave_blocks_on().contains(pb) || fi_pb.pave_blocks_in().contains(pb) {
                            mpb_common.insert(pb.clone());
                            mpb_on_in.add(pb.clone());
                        }
                    }
                }

                // Collect local vertices & pave blocks from each face (using cached BVH for large faces).
                for (nf, nv_cnt, npb_cnt) in [(nf1, n1_v, n1_pb), (nf2, n2_v, n2_pb)] {
                    let fi = ds.face_info(nf).unwrap();
                    if nv_cnt <= LARGE_FACE_THRESH {
                        for vs in [fi.vertices_on(), fi.vertices_in()] {
                            mv_on_in.extend(vs.iter().copied());
                        }
                    } else if let Some(ref qbox) = pair_bvh {
                        let (v_list, v_tree) = face_v_cache.entry(nf).or_insert_with(|| {
                            let mut vl = Vec::with_capacity(nv_cnt);
                            let mut vt = BoxTree::with_capacity(nv_cnt);
                            for vs in [fi.vertices_on(), fi.vertices_in()] {
                                for &nv in vs {
                                    let idx = vl.len() as i32;
                                    vl.push(nv);
                                    vt.add_bnd(idx, ds.shape_info(nv).bnd_box());
                                }
                            }
                            vt.build();
                            (vl, vt)
                        });
                        v_sel_buf.clear();
                        v_tree.select_box(qbox, &mut v_sel_buf);
                        for &k in &v_sel_buf {
                            mv_on_in.insert(v_list[k as usize]);
                        }
                    }

                    if npb_cnt <= LARGE_FACE_THRESH {
                        for pbs in [fi.pave_blocks_on(), fi.pave_blocks_in()] {
                            for pb in pbs.iter() {
                                mpb_on_in.add(pb.clone());
                            }
                        }
                    } else if let Some(ref qbox) = pair_bvh {
                        let (pb_list, pb_t) = face_pb_cache.entry(nf).or_insert_with(|| {
                            let mut pl = Vec::with_capacity(npb_cnt);
                            let mut pt = BoxTree::with_capacity(npb_cnt);
                            for pbs in [fi.pave_blocks_on(), fi.pave_blocks_in()] {
                                for pb in pbs.iter() {
                                    let ne = pb.borrow().edge();
                                    let orig = pb.borrow().original_edge();
                                    let idx = pl.len() as i32;
                                    pl.push(pb.clone());
                                    if ne >= 0 {
                                        pt.add_bnd(idx, ds.shape_info(ne).bnd_box());
                                    } else if orig >= 0 {
                                        pt.add_bnd(idx, ds.shape_info(orig).bnd_box());
                                    }
                                }
                            }
                            pt.build();
                            (pl, pt)
                        });
                        pb_sel_buf.clear();
                        pb_t.select_box(qbox, &mut pb_sel_buf);
                        for &k in &pb_sel_buf {
                            mpb_on_in.add(pb_list[k as usize].clone());
                        }
                    }
                }
            }
            let mut lse = Vec::new();
            self.ds().shared_edges(nf1, nf2, &mut lse);

            // 1. Treat intersection points
            for j in 0..nb_p {
                let p = *self.ds().interf_ff()[cur_ind].points()[j].pnt();
                if !self.is_existing_vertex(&p, tol_ff, &mv_on_in) {
                    let vn = AlgoTools::make_new_vertex_pnt(&p, tol_ff);
                    let mut cpb = CoupleOfPaveBlocks::new();
                    cpb.set_index_interf(cur_ind as i32);
                    cpb.set_index(j as i32);
                    mscpb.add(vn.into_shape(), cpb);
                }
            }

            // Rebuild mv_on_in with common vertices and endpoints of ON/IN pave blocks
            mv_on_in.clear();
            mv_on_in.extend(mv_common.iter().copied());
            for pb in mpb_on_in.iter() {
                let (v1, v2) = pb.borrow().indices();
                mv_on_in.insert(v1);
                mv_on_in.insert(v2);
            }

            // 2. Treat curves
            let mut mv_stick = BTreeSet::new();
            let mut mv_ef = BTreeSet::new();
            let mut mi = BTreeSet::new();
            self.get_stick_vertices_indexed(
                nf1,
                nf2,
                &stick_adj,
                &self_rank_sticks,
                &mut mv_stick,
                &mut mv_ef,
                &mut mi,
            );

            let mut mv_tol: BTreeMap<i32, f64> = BTreeMap::new();
            for j in 0..nb_c {
                let nc_box_tol = {
                    let ff = &mut self.ds_mut().change_interf_ff()[cur_ind];
                    let nc = &mut ff.change_curves()[j];
                    nc.init_pave_block1();
                    let pb1 = nc.pave_block1().clone();
                    let ic = nc.curve().clone();
                    let tol_r3d = nc.tolerance().max(nc.tangential_tolerance());
                    (*nc.bnd_box(), pb1, ic, tol_r3d)
                };
                self.put_paves_on_curve(
                    &mv_on_in,
                    &mv_common,
                    &nc_box_tol.0,
                    &nc_box_tol.1,
                    &nc_box_tol.2,
                    nc_box_tol.3,
                    &mi,
                    &mv_ef,
                    &mut mv_tol,
                    &mut dm_vlv,
                );
            }

            self.filter_paves_on_curves(cur_ind, &mv_tol);

            let mut mv_bounds: BTreeSet<i32> = BTreeSet::new();
            let mut dmbv: BTreeMap<usize, Vec<i32>> = BTreeMap::new();
            for j in 0..nb_c {
                self.put_stick_paves_on_curve(
                    &f1,
                    &f2,
                    &mi,
                    cur_ind,
                    j,
                    &mv_stick,
                    &mut mv_tol,
                    &mut dm_vlv,
                );
                if nb_c == 1 {
                    self.put_ef_paves_on_curve(cur_ind, j, &mi, &mv_ef, &mut mv_tol, &mut dm_vlv);
                }
                let has_bounds = self.ds().interf_ff()[cur_ind].curves()[j]
                    .curve()
                    .has_bounds();
                if has_bounds {
                    let lbv = self.put_bound_pave_on_curve(&f1, &f2, cur_ind, j);
                    mv_bounds.extend(lbv.iter().copied());
                    if !lbv.is_empty() {
                        dmbv.insert(j, lbv);
                    }
                }
            }

            for j in 0..nb_c {
                self.put_closing_pave_on_curve(cur_ind, j);
            }

            // Build BVH for ON/IN pave blocks
            let mut pb_tree = BoxTree::with_capacity(mpb_on_in.len());
            for ipb in 0..mpb_on_in.len() {
                let pb = mpb_on_in.get(ipb);
                let ne = pb.borrow().edge();
                let orig = pb.borrow().original_edge();
                if ne < 0 || orig < 0 || self.ds().shape_info(orig).has_flag() {
                    continue;
                }
                pb_tree.add_bnd(ipb as i32, self.ds().shape_info(ne).bnd_box());
            }
            pb_tree.build();

            let mut is_to_recheck = nb_c > 0 && i <= nb_ff_init;

            // 3. Make section edges
            for j in 0..nb_c {
                let (ic, tol_r3d, pb1) = {
                    let nc = &self.ds().interf_ff()[cur_ind].curves()[j];
                    (
                        nc.curve().clone(),
                        nc.tolerance().max(nc.tangential_tolerance()),
                        nc.pave_block1().clone(),
                    )
                };
                let mut lpb_gen: Vec<PaveBlockHandle> = Vec::new();
                pb1.borrow_mut().update(&mut lpb_gen, false);
                if !lpb_gen.is_empty() {
                    is_to_recheck = false;
                }

                let mut accepted: Vec<PaveBlockHandle> = Vec::new();
                for pb in lpb_gen {
                    let (nv1, nv2) = pb.borrow().indices();
                    let (t1, t2) = pb.borrow().range();
                    if (t1 - t2).abs() < precision::p_confusion() {
                        continue;
                    }
                    let valid_2d = self
                        .context
                        .is_valid_block_for_faces(t1, t2, &ic, &f1, &f2, tol_r3d)
                        .unwrap_or(false);
                    if !valid_2d {
                        continue;
                    }
                    if let Some((ne_out, tol_new)) = self.is_existing_pave_block_lse(&pb, &ic, &lse)
                    {
                        self.update_edge_tolerance(ne_out, tol_new);
                        self.update_saved_tolerance(ne_out, tol_new, &mut mv_tol);
                        continue;
                    }
                    let (Some(v1), Some(v2)) = (
                        self.ds().shape(nv1).as_vertex(),
                        self.ds().shape(nv2).as_vertex(),
                    ) else {
                        continue;
                    };

                    // Check valid range (vertex tolerance spheres don't swallow whole curve)
                    let p1_v = bt::pnt(&v1);
                    let p2_v = bt::pnt(&v2);
                    let r1_v = tol_r3d.max(bt::tolerance_vertex(&v1));
                    let r2_v = tol_r3d.max(bt::tolerance_vertex(&v2));
                    let chord = p1_v.distance(&p2_v);
                    if chord <= (r1_v + r2_v) {
                        if let Some(c3d) = ic.curve() {
                            let tm = IntTools::intermediate_point(t1, t2);
                            let mid_far = c3d
                                .d0(tm)
                                .ok()
                                .map(|pm| pm.distance(&p1_v) > r1_v && pm.distance(&p2_v) > r2_v)
                                .unwrap_or(false);
                            if !mid_far {
                                if !mv_bounds.contains(&nv1) && !mv_bounds.contains(&nv2) {
                                    micro_pb.push(pb);
                                    mvi.insert(ShapeKey(v1.into_shape()), nv1);
                                    mvi.insert(ShapeKey(v2.into_shape()), nv2);
                                }
                                continue;
                            }
                        }
                    }

                    // Check existing ON/IN pave block
                    if let Some((pb_out, mut tol_new)) = self
                        .is_existing_pave_block_tree(&pb, &ic, tol_r3d, &mpb_on_in, &pb_tree, &mpb_common)
                        .or_else(|| {
                            self.is_existing_tangent_strip(&pb, &ic, tol_r3d, &mpb_on_in, &pb_tree, &f1, &f2)
                        })
                    {
                        let in_f1 = self
                            .ds()
                            .face_info(nf1)
                            .map(|fi| {
                                fi.pave_blocks_on().contains(&pb_out)
                                    || fi.pave_blocks_in().contains(&pb_out)
                            })
                            .unwrap_or(false);
                        let in_f2 = self
                            .ds()
                            .face_info(nf2)
                            .map(|fi| {
                                fi.pave_blocks_on().contains(&pb_out)
                                    || fi.pave_blocks_in().contains(&pb_out)
                            })
                            .unwrap_or(false);
                        // A curve that ends inside the edge (at a seam that the edge misses by a hair) has to split
                        // it there, also where the edge lies on both faces already. OCCT goes on without that, and
                        // the face with the seam is never closed along the edge.
                        let (nv_out1, nv_out2) = pb_out.borrow().indices();
                        let inside = [nv1, nv2].iter().any(|v| *v != nv_out1 && *v != nv_out2 && !mv_bounds.contains(v));
                        if !in_f1 || !in_f2 || inside {
                            let ne = pb_out.borrow().edge();
                            let nc_tol = self.ds().interf_ff()[cur_ind].curves()[j].tolerance();
                            if tol_new < nc_tol {
                                tol_new = nc_tol;
                            }
                            if ne >= 0 {
                                let tol_e = self
                                    .ds()
                                    .shape(ne)
                                    .as_edge()
                                    .map(|e| bt::tolerance_edge(&e))
                                    .unwrap_or(0.0);
                                if tol_new > tol_e {
                                    self.update_edge_tolerance(ne, tol_new);
                                    self.update_saved_tolerance(ne, tol_new, &mut mv_tol);
                                }
                            }
                            if !in_f1 || !in_f2 {
                                let nf_miss = if in_f1 { nf2 } else { nf1 };
                                let entry = pb_faces_map.entry(pb_out.id()).or_default();
                                if !entry.contains(&nf_miss) {
                                    entry.push(nf_miss);
                                }
                            }
                            if nv1 != nv_out1 && nv1 != nv_out2 && !mv_bounds.contains(&nv1) {
                                let s = v1.as_shape().clone();
                                if verts_on_rejected_set.insert(ShapeKey(s.clone())) {
                                    verts_on_rejected_pb.push(s);
                                }
                            }
                            if nv2 != nv_out1 && nv2 != nv_out2 && !mv_bounds.contains(&nv2) {
                                let s = v2.as_shape().clone();
                                if verts_on_rejected_set.insert(ShapeKey(s.clone())) {
                                    verts_on_rejected_pb.push(s);
                                }
                            }
                            if mpb_add.insert(pb_out.id()) {
                                self.prepare_post_treat_ff(
                                    cur_ind,
                                    j,
                                    &pb_out,
                                    &mut mscpb,
                                    &mut mvi,
                                    &mut accepted,
                                );
                            }
                        }
                        continue;
                    }

                    // Make section edge + pcurves using the curve's geometric 3D tolerance
                    // (plus any actual vertex-to-curve endpoint gap), not the tangential search
                    // band which can be orders of magnitude larger for near-coplanar faces.
                    let nc_tol = self.ds().interf_ff()[cur_ind].curves()[j].tolerance();
                    let mut v1_need = nc_tol;
                    let mut v2_need = nc_tol;
                    if let Some(c3d) = ic.curve() {
                        if let Ok(pc1) = c3d.d0(t1) {
                            v1_need = v1_need.max(p1_v.distance(&pc1));
                        }
                        if let Ok(pc2) = c3d.d0(t2) {
                            v2_need = v2_need.max(p2_v.distance(&pc2));
                        }
                    }
                    let d_tol = AlgoTools::d_tolerance();
                    let _ = Builder.update_vertex_tol(&v1, v1_need + d_tol);
                    let _ = Builder.update_vertex_tol(&v2, v2_need + d_tol);
                    let Ok(es) = AlgoTools::make_edge(&ic, &v1, t1, &v2, t2, nc_tol) else {
                        continue;
                    };
                    let _ = AlgoTools::make_pcurve(
                        &es,
                        &f1,
                        &f2,
                        &ic,
                        self.section_attribute.pcurve_on_s1,
                        self.section_attribute.pcurve_on_s2,
                        &mut self.context,
                    );
                    accepted.push(pb.clone());
                    let mut cpb = CoupleOfPaveBlocks::new();
                    cpb.set_index_interf(cur_ind as i32);
                    cpb.set_index(j as i32);
                    cpb.set_pave_block1(Some(pb));
                    mscpb.add(es.clone().into_shape(), cpb);
                    mvi.insert(ShapeKey(v1.into_shape()), nv1);
                    mvi.insert(ShapeKey(v2.into_shape()), nv2);
                    mv_tol.remove(&nv1);
                    mv_tol.remove(&nv2);

                    // Add existing pave blocks for post treatment
                    self.process_existing_pave_blocks_se(
                        cur_ind,
                        j,
                        nf1,
                        nf2,
                        &es,
                        &mpb_on_in,
                        &pb_tree,
                        &mut mscpb,
                        &mut mvi,
                        &mut accepted,
                        &mut pb_faces_map,
                        &mut mpb_add,
                    );
                }

                // Store accepted section pave blocks (removing placeholder pb1)
                let nc = &mut self.ds_mut().change_interf_ff()[cur_ind].change_curves()[j];
                nc.set_pave_blocks(accepted);
            }

            if is_to_recheck {
                ff_to_recheck.push(cur_ind);
                total_ff += 1;
            }

            // Restore unused vertex tolerances
            for (nv, tol) in mv_tol {
                if let Some(v) = self.ds().shape(nv).as_vertex() {
                    let _ = Builder.update_vertex(&v, &bt::pnt(&v), tol);
                    let mut bx = BndBox::new();
                    let _ = brep_bnd::add(v.as_shape(), &mut bx);
                    let gap = bx.get_gap();
                    bx.set_gap(gap + precision::confusion());
                    self.ds_mut().change_shape_info(nv).set_box(bx);
                }
                dm_vlv.remove(&nv);
            }

            // Check existing pave blocks touched by bound vertices
            self.process_existing_pave_blocks_bv(
                cur_ind,
                nf1,
                nf2,
                &mpb_on_in,
                &pb_tree,
                &dmbv,
                &mut mscpb,
                &mut mvi,
                &mut pb_faces_map,
                &mut mpb_add,
            );
        }

        let prof_mb = std::env::var_os("BOP_PROFILE").is_some();
        let t_mb0 = std::time::Instant::now();
        // Remove micro section edges
        self.remove_micro_section_edges(&mut mscpb, &mut micro_pb);
        let t_mb1 = std::time::Instant::now();

        // Post treatment matching OCCT BOPAlgo_PaveFiller_6.cxx:1128-1151
        self.make_sd_vertices_ff(&dm_vlv, &mut dm_new_sd);
        let t_mb2 = std::time::Instant::now();
        self.post_treat_ff(
            &mscpb,
            &mut dm_ex_edges,
            &mut dm_new_sd,
            &micro_pb,
            &verts_on_rejected_pb,
            &stick_adj,
            &self_rank_sticks,
        );
        let t_mb3 = std::time::Instant::now();
        if self.has_errors() {
            return;
        }
        self.update_face_info(&mut dm_ex_edges, &dm_new_sd, &pb_faces_map);
        let t_mb4 = std::time::Instant::now();
        self.update_pave_blocks(&dm_new_sd);
        let t_mb5 = std::time::Instant::now();
        self.put_se_in_other_faces();
        let t_mb6 = std::time::Instant::now();
        if prof_mb && (t_mb6 - t_mb0).as_secs_f64() * 1e3 >= 5.0 {
            eprintln!(
                "    [MB post] micro={:.1}ms sd_v={:.1}ms post_ff={:.1}ms upd_fi={:.1}ms upd_pb={:.1}ms put_se={:.1}ms",
                (t_mb1 - t_mb0).as_secs_f64() * 1e3,
                (t_mb2 - t_mb1).as_secs_f64() * 1e3,
                (t_mb3 - t_mb2).as_secs_f64() * 1e3,
                (t_mb4 - t_mb3).as_secs_f64() * 1e3,
                (t_mb5 - t_mb4).as_secs_f64() * 1e3,
                (t_mb6 - t_mb5).as_secs_f64() * 1e3,
            );
        }
    }

    fn update_saved_tolerance(
        &self,
        ne: i32,
        tol_new: f64,
        mv_tol: &mut BTreeMap<i32, f64>,
    ) {
        for &nv in self.ds().shape_info(ne).sub_shapes() {
            if let Some(saved) = mv_tol.get_mut(&nv) {
                if *saved < tol_new {
                    *saved = tol_new;
                }
            }
        }
    }

    fn is_existing_vertex(&self, p: &Pnt, tol_r3d: f64, mv_on_in: &BTreeSet<i32>) -> bool {
        let tol_check = tol_r3d + self.options.fuzzy_value();
        let mut bx_p = BndBox::new();
        bx_p.add_pnt(p);
        bx_p.enlarge(tol_r3d);
        let ds = self.ds();
        for &nv in mv_on_in {
            let si = ds.shape_info(nv);
            if bx_p.is_out(si.bnd_box()) {
                continue;
            }
            if let Some(v) = si.shape().and_then(|s| s.as_vertex()) {
                if AlgoTools::compute_vv_pnt(&v, p, tol_check) == 0 {
                    return true;
                }
            }
        }
        false
    }

    fn is_existing_pave_block_lse(
        &mut self,
        pb: &PaveBlockHandle,
        ic: &Curve3d,
        lse: &[i32],
    ) -> Option<(i32, f64)> {
        if lse.is_empty() {
            return None;
        }
        let (t1, t2) = pb.borrow().range();
        let (nv1, nv2) = pb.borrow().indices();
        let tol = {
            let ds = self.ds();
            let t_v1: f64 = ds
                .shape(nv1)
                .as_vertex()
                .map(|v| bt::tolerance_vertex(&v))
                .unwrap_or(0.0);
            let t_v2: f64 = ds
                .shape(nv2)
                .as_vertex()
                .map(|v| bt::tolerance_vertex(&v))
                .unwrap_or(0.0);
            t_v1.max(t_v2)
        };
        let tm = IntTools::intermediate_point(t1, t2);
        let pm = ic.curve()?.d0(tm).ok()?;
        let mut bx_pm = BndBox::new();
        bx_pm.add_pnt(&pm);
        bx_pm.enlarge(tol);
        let fuzz = self.options.fuzzy_value();

        for &ne in lse {
            if ne < 0 {
                continue;
            }
            let (bx_e, e_opt) = {
                let si = self.ds().shape_info(ne);
                (
                    *si.bnd_box(),
                    si.shape().and_then(|s| s.as_edge()),
                )
            };
            if bx_e.is_out(&bx_pm) {
                continue;
            }
            if let Some(e) = e_opt {
                let tol_e = bt::tolerance_edge(&e);
                let tol_check = tol_e.max(tol) + fuzz;
                if let Ok((0, _, dist)) = self.context.compute_pe(&pm, tol_check, &e) {
                    return Some((ne, dist));
                }
            }
        }
        None
    }

    /// BOPAlgo_PaveFiller::IsExistingPaveBlock(thePB, theNC, theTolR3D, theMPBOnIn, thePBTree, theMPBCommon,
    /// aPBOut, theTolNew): the existing ON/IN pave block closest to the section curve's pave block, its ends and
    /// middle on that edge within the tolerances (a shared vertex counts as an end on it), with the extra
    /// allowances OCCT gives common blocks and an edge sharing both vertices and running along the curve.
    #[allow(clippy::too_many_arguments)]
    fn is_existing_pave_block_tree(
        &mut self,
        pb: &PaveBlockHandle,
        ic: &Curve3d,
        tol_r3d: f64,
        mpb_on_in: &IndexedPbSet,
        pb_tree: &BoxTree,
        mpb_common: &HashSet<PaveBlockHandle>,
    ) -> Option<(PaveBlockHandle, f64)> {
        let (t1, t2) = pb.borrow().range();
        let (nv11, nv12) = pb.borrow().indices();
        let c3d_ref = ic.curve()?;
        let vtol = |pf: &PaveFiller, nv: i32| -> f64 {
            pf.ds().shape(nv).as_vertex().map(|v| bt::tolerance_vertex(&v)).unwrap_or(0.0)
        };
        // first point
        let p1 = c3d_ref.d0(t1).ok()?;
        let tol_v11 = vtol(self, nv11);
        let mut bx_p1 = BndBox::new();
        bx_p1.add_pnt(&p1);
        bx_p1.enlarge(tol_v11);
        let qbox = BvhBox3::from_bnd(&bx_p1)?;
        let mut selected = Vec::new();
        pb_tree.select_box(&qbox, &mut selected);
        if selected.is_empty() {
            return None;
        }
        // intermediate point
        let tm = IntTools::intermediate_point(t1, t2);
        let d1m = c3d_ref.d1(tm).ok()?;
        let pm = d1m.p;
        let mut vtgt1 = d1m.d1;
        let mut bx_pm = BndBox::new();
        bx_pm.add_pnt(&pm);
        // gp::Resolution() is DBL_MIN
        let is_vtgt1_valid = vtgt1.square_magnitude() > f64::MIN_POSITIVE;
        if is_vtgt1_valid {
            vtgt1 = vtgt1.normalized().ok()?;
        }
        // last point
        let p2 = c3d_ref.d0(t2).ok()?;
        let tol_v12 = vtol(self, nv12);
        let mut bx_p2 = BndBox::new();
        bx_p2.add_pnt(&p2);
        bx_p2.enlarge(tol_v12);

        let fuzz = self.options.fuzzy_value();
        let tol_v1 = tol_v11.max(tol_v12) + fuzz;
        let tol_check = tol_r3d + fuzz;
        // limits for a "thin" face when iFlag1 = iFlag2 = 2 and the edge is no common block with a face
        let max_tol_add = 0.001_f64.min(10.0 * tol_check);
        let ic_is_line = matches!(ic.curve_type(), Ok(CurveType::Line));

        // How far two curves between the same vertices may lie apart midway and still be one edge, in tolerances.
        const BULGE: f64 = 5.0;
        let mut found: Option<(PaveBlockHandle, f64)> = None;
        let mut tol_new = f64::MAX;
        for sel in selected {
            let cand = mpb_on_in.get(sel as usize).clone();
            let (nv21, nv22) = cand.borrow().indices();
            let tol_v2 = vtol(self, nv21).max(vtol(self, nv22)) + fuzz;
            let ne = cand.borrow().edge();
            if ne < 0 {
                continue;
            }
            let Some(sp) = self.ds().shape(ne).as_edge() else {
                continue;
            };
            let box_sp = *self.ds().shape_info(ne).bnd_box();

            let mut iflag1 = if nv11 == nv21 || nv11 == nv22 { 2 } else { 1 };
            let mut iflag2 = if nv12 == nv21 || nv12 == nv22 {
                2
            } else if !box_sp.is_out(&bx_p2) {
                1
            } else {
                0
            };
            if iflag2 == 0 {
                continue;
            }
            let mut coeff = 1.0;
            let mut dist_m1m2 = 0.0;
            let mut pe_status = 1;
            let mut real_tol = tol_check;
            if self.ds().is_common_block(&cand) {
                real_tol = real_tol.max(tol_v1.max(tol_v2));
                if mpb_common.contains(&cand) {
                    // an edge that is a common block with a face: more chance to coincide with the curve
                    real_tol *= 2.0;
                }
            } else if iflag1 == 2 && iflag2 == 2 {
                // skip when one edge is closed and the other not (such pairs also give 2 and 2)
                let skip = (nv11 == nv12 && nv21 != nv22) || (nv11 != nv12 && nv21 == nv22);
                if !skip && is_vtgt1_valid {
                    let bac2 = occt_brepadaptor::BRepAdaptorCurve::new(&sp).ok()?;
                    if !ic_is_line || bac2.get_type() != CurveType::Line {
                        let tol_add = 2.0 * max_tol_add.min(real_tol.max(tol_v1.max(tol_v2)));
                        let (st, tldp, dm) = self.context.compute_pe(&pm, tol_add, &sp).ok()?;
                        pe_status = st;
                        dist_m1m2 = dm;
                        if pe_status == 0 {
                            let d2 = bac2.d1(tldp).ok()?;
                            if d2.d1.square_magnitude() > f64::MIN_POSITIVE {
                                let cos = vtgt1.dot(&d2.d1.normalized().ok()?);
                                if cos.abs() >= 0.9063 {
                                    real_tol = tol_add;
                                    coeff = 2.0;
                                }
                            }
                        }
                    }
                }
            }
            let mut bx_tmp = bx_pm;
            bx_tmp.enlarge(real_tol);
            if box_sp.is_out(&bx_tmp) || pe_status < 0 {
                continue;
            }
            let mut dist_to_sp = if pe_status == 0 {
                dist_m1m2
            } else {
                let (st, _, d) = self.context.compute_pe(&pm, real_tol, &sp).ok()?;
                if st < 0 {
                    continue;
                }
                d
            };
            if iflag1 == 1 {
                let (st, _, d) = self.context.compute_pe(&p1, real_tol, &sp).ok()?;
                iflag1 = i32::from(st == 0);
                if iflag1 != 0 && dist_to_sp < d {
                    dist_to_sp = d;
                }
            }
            if iflag2 == 1 {
                let (st, _, d) = self.context.compute_pe(&p2, real_tol, &sp).ok()?;
                iflag2 = i32::from(st == 0);
                if iflag2 != 0 && dist_to_sp < d {
                    dist_to_sp = d;
                }
            }
            if iflag1 != 0 && iflag2 != 0 && !ic_is_line {
                // Verify coincidence along the full curved arc, not just at the single
                // intermediate point `tm`: two B-splines sharing endpoints can pinch within
                // `real_tol` at `tm` while bulging past `real_tol` elsewhere, causing
                // `update_existing_pave_blocks` to reject the under-toleranced edge and
                // silently lose the section edge.
                // (But a bulge of the tolerance's own size is still one edge, whose tolerance grows with
                // what is measured, here or below: a section laid beside it would leave a gap.)
                let reach = if coeff > 1.0 { BULGE * real_tol } else { 2.0 * real_tol };
                let mut all_on = true;
                for k in 1..8 {
                    let ts = t1 + (t2 - t1) * (k as f64 / 8.0);
                    if let Ok(ps) = c3d_ref.d0(ts) {
                        match self.context.compute_pe(&ps, reach, &sp) {
                            Ok((0, _, d)) => {
                                if coeff == 1.0 && dist_to_sp < d {
                                    dist_to_sp = d;
                                }
                            }
                            _ => {
                                all_on = false;
                                break;
                            }
                        }
                    }
                }
                if !all_on {
                    continue;
                }
            }
            if iflag1 != 0 && iflag2 != 0 && dist_to_sp < tol_new {
                tol_new = coeff * dist_to_sp;
                if coeff > 1.0 {
                    // Two curves a hair apart need not be farthest apart in the middle. OCCT measures only there, and
                    // an edge given too small a tolerance is then not found on the other face, which stays uncut.
                    let ce = bt::curve_transformed(&sp).ok()?.0?;
                    for k in 1..24 {
                        let q = c3d_ref.d0(t1 + (t2 - t1) * f64::from(k) / 24.0).ok()?;
                        if let Ok(Some(te)) = self.context.project_point_on_edge(&q, &sp) {
                            let d = ce.d0(te).ok()?.distance(&q);
                            if d <= BULGE * real_tol {
                                tol_new = tol_new.max(1.05 * d);
                            }
                        }
                    }
                }
                found = Some((cand.clone(), tol_new));
            }
        }
        found
    }

    /// Departure from OCCT: a section pave block whose ends are on an existing ON/IN edge (its vertices, or on it
    /// within tolerance), the two running side by side, is that edge when the whole edge lies on both faces'
    /// surfaces and the strip between them does too, within tolerance: the faces
    /// touch along it (a tangential contact, such as the leading-face boundary of a swept cutter against the cutter
    /// itself), so the walk's line and the edge are two drawings of one contact. OCCT's test (the curve's middle on
    /// the edge within a few tolerances) misses them there, since a curve on two tangent surfaces may stray far
    /// across the contact while staying within tolerance of both, and the two edges then bound a sliver face that
    /// the solid builders cannot close. Points of the curve are paired with their nearest points on the edge; the
    /// strip passes when the points a quarter, half and three quarters across each pair are within the tolerance of
    /// both faces' surfaces. The tolerance is the geometry's own (curve, edge, faces), never the tangential one: an
    /// edge running beside the section line of two faces that cross, however shallowly, leaves one of the surfaces
    /// by more than that (`occt-bop/tests/tangent_tori.rs::shallow_crossing_beside_an_edge_keeps_its_own_section`).
    /// Returns the edge's own largest distance from the two surfaces as its new tolerance.
    #[allow(clippy::too_many_arguments)]
    fn is_existing_tangent_strip(
        &mut self,
        pb: &PaveBlockHandle,
        ic: &Curve3d,
        tol_r3d: f64,
        mpb_on_in: &IndexedPbSet,
        pb_tree: &BoxTree,
        f1: &Face,
        f2: &Face,
    ) -> Option<(PaveBlockHandle, f64)> {
        let (t1, t2) = pb.borrow().range();
        let (nv11, nv12) = pb.borrow().indices();
        if nv11 == nv12 {
            return None;
        }
        let c3d = ic.curve()?;
        let mut bx = BndBox::new();
        for k in 0..=8 {
            bx.add_pnt(&c3d.d0(t1 + (t2 - t1) * k as f64 / 8.0).ok()?);
        }
        bx.enlarge(tol_r3d);
        let mut selected = Vec::new();
        pb_tree.select_box(&BvhBox3::from_bnd(&bx)?, &mut selected);
        for sel in selected {
            let cand = mpb_on_in.get(sel as usize).clone();
            let (nv21, nv22) = cand.borrow().indices();
            let ne = cand.borrow().edge();
            if ne < 0 {
                continue;
            }
            let Some(sp) = self.ds().shape(ne).as_edge() else {
                continue;
            };
            // Each end is one of the edge's vertices, or on the edge within its vertex's and the curve's
            // tolerances (OCCT's own test for the ends).
            let mut ends_on = true;
            for (nv, t) in [(nv11, t1), (nv12, t2)] {
                if nv == nv21 || nv == nv22 {
                    continue;
                }
                let tol_v = self
                    .ds()
                    .shape(nv)
                    .as_vertex()
                    .map(|v| bt::tolerance_vertex(&v))
                    .unwrap_or(0.0);
                let p = c3d.d0(t).ok()?;
                if !matches!(
                    self.context.compute_pe(&p, tol_v.max(tol_r3d), &sp),
                    Ok((0, _, _))
                ) {
                    ends_on = false;
                }
            }
            if !ends_on {
                continue;
            }
            let Ok((Some(ce), _, _)) = bt::curve_transformed(&sp) else {
                continue;
            };
            let (Ok(Some(s1)), Ok(Some(s2))) =
                (bt::surface_transformed(f1), bt::surface_transformed(f2))
            else {
                return None;
            };
            // The geometry's own tolerances only (the section curve's, the edge's and the faces'), not the
            // tangential tolerance in `tol_r3d`: that one grows as two faces cross at a shallower angle (3e-4 for
            // planes 1e-3 apart), and within it a shallow crossing would pass for a contact.
            let tol = ic
                .tolerance()
                .max(bt::tolerance_edge(&sp))
                .max(bt::tolerance_face(f1))
                .max(bt::tolerance_face(f2))
                + self.options.fuzzy_value();
            let dist_to = |p: &Pnt, surf: &occt_geom::HSurface| -> Option<f64> {
                occt_extrema::ext_ps::ProjectPointOnSurf::new(p, surf)
                    .ok()
                    .filter(|pr| pr.nb_points() > 0)
                    .and_then(|pr| pr.lower_distance().ok())
            };
            // The edge, end to end, is on both surfaces: it is itself a contact of the two faces.
            let (cf, cl) = cand.borrow().range();
            let mut dev: f64 = 0.0;
            let mut ok = true;
            for k in 0..=8 {
                let e = ce.d0(cf + (cl - cf) * k as f64 / 8.0).ok()?;
                for surf in [&s1, &s2] {
                    match dist_to(&e, surf) {
                        Some(d) if d <= tol => dev = dev.max(d),
                        _ => ok = false,
                    }
                }
            }
            if !ok {
                continue;
            }
            'samples: for k in 1..8 {
                let q = c3d.d0(t1 + (t2 - t1) * k as f64 / 8.0).ok()?;
                let Ok(Some(te)) = self.context.project_point_on_edge(&q, &sp) else {
                    ok = false;
                    break;
                };
                let e = ce.d0(te).ok()?;
                let d = Vec3::from_points(&e, &q);
                // (The surfaces themselves: the strip may lie a little outside one face's parameter box.)
                for (w, surf) in [
                    (0.25, &s1),
                    (0.25, &s2),
                    (0.5, &s1),
                    (0.5, &s2),
                    (0.75, &s1),
                    (0.75, &s2),
                ] {
                    match dist_to(&e.translated(&d.multiplied(w)), surf) {
                        Some(dist) if dist <= tol => {}
                        _ => {
                            ok = false;
                            break 'samples;
                        }
                    }
                }
            }
            if ok {
                return Some((cand, dev.max(bt::tolerance_edge(&sp))));
            }
        }
        None
    }

    pub(crate) fn get_stick_vertices_indexed(
        &self,
        nf1: i32,
        nf2: i32,
        stick_adj: &HashMap<i32, Vec<(i32, i32, bool)>>,
        self_rank_sticks: &[(i32, i32, i32, bool)],
        mv_stick: &mut BTreeSet<i32>,
        mv_ef: &mut BTreeSet<i32>,
        mi: &mut BTreeSet<i32>,
    ) {
        let ds = self.ds();
        mi.clear();
        let mut s1 = Vec::with_capacity(1 + ds.shape_info(nf1).sub_shapes().len());
        s1.push(nf1);
        s1.extend_from_slice(ds.shape_info(nf1).sub_shapes());
        let mut s2 = Vec::with_capacity(1 + ds.shape_info(nf2).sub_shapes().len());
        s2.push(nf2);
        s2.extend_from_slice(ds.shape_info(nf2).sub_shapes());
        for &s in &s1 {
            mi.insert(s);
        }
        for &s in &s2 {
            mi.insert(s);
        }

        let deg1: usize = s1
            .iter()
            .map(|s| stick_adj.get(s).map_or(0, Vec::len))
            .sum();
        let deg2: usize = s2
            .iter()
            .map(|s| stick_adj.get(s).map_or(0, Vec::len))
            .sum();

        let smaller = if deg1 <= deg2 { &s1 } else { &s2 };
        for &s in smaller {
            if let Some(neigh) = stick_adj.get(&s) {
                for &(other, sd, is_ef) in neigh {
                    if mi.contains(&other) {
                        mv_stick.insert(sd);
                        if is_ef {
                            mv_ef.insert(sd);
                        }
                    }
                }
            }
        }
        for &(i1, i2, sd, is_ef) in self_rank_sticks {
            if mi.contains(&i1) && mi.contains(&i2) {
                mv_stick.insert(sd);
                if is_ef {
                    mv_ef.insert(sd);
                }
            }
        }
    }

    #[allow(dead_code)]
    pub(crate) fn get_stick_vertices(
        &self,
        nf1: i32,
        nf2: i32,
        mv_stick: &mut BTreeSet<i32>,
        mv_ef: &mut BTreeSet<i32>,
        mi: &mut BTreeSet<i32>,
    ) {
        let ds = self.ds();
        mi.clear();
        for nf in [nf1, nf2] {
            mi.insert(nf);
            for &s in ds.shape_info(nf).sub_shapes() {
                mi.insert(s);
            }
        }
        for vv in ds.interf_vv() {
            if let Some(nv) = vv.get_index_new() {
                if mi.contains(&vv.index1()) && mi.contains(&vv.index2()) {
                    mv_stick.insert(ds.get_same_domain_index(nv));
                }
            }
        }
        for ve in ds.interf_ve() {
            if let Some(nv) = ve.get_index_new() {
                if mi.contains(&ve.index1()) && mi.contains(&ve.index2()) {
                    mv_stick.insert(ds.get_same_domain_index(nv));
                }
            }
        }
        for ee in ds.interf_ee() {
            if let Some(nv) = ee.get_index_new() {
                if mi.contains(&ee.index1()) && mi.contains(&ee.index2()) {
                    mv_stick.insert(ds.get_same_domain_index(nv));
                }
            }
        }
        for vf in ds.interf_vf() {
            if let Some(nv) = vf.get_index_new() {
                if mi.contains(&vf.index1()) && mi.contains(&vf.index2()) {
                    mv_stick.insert(ds.get_same_domain_index(nv));
                }
            }
        }
        for ef in ds.interf_ef() {
            if let Some(nv) = ef.get_index_new() {
                if mi.contains(&ef.index1()) && mi.contains(&ef.index2()) {
                    let sd = ds.get_same_domain_index(nv);
                    mv_stick.insert(sd);
                    mv_ef.insert(sd);
                }
            }
        }
    }

    fn put_paves_on_curve(
        &mut self,
        mv_on_in: &BTreeSet<i32>,
        mv_common: &BTreeSet<i32>,
        box_c: &BndBox,
        pb: &PaveBlockHandle,
        ic: &Curve3d,
        tol_r3d: f64,
        mi: &BTreeSet<i32>,
        mv_ef: &BTreeSet<i32>,
        mv_tol: &mut BTreeMap<i32, f64>,
        dm_vlv: &mut BTreeMap<i32, Vec<i32>>,
    ) {
        for &nv in mv_ef {
            self.put_pave_on_curve(nv, tol_r3d, pb, ic, mi, mv_tol, dm_vlv, 2);
        }
        for &nv in mv_on_in {
            if mv_ef.contains(&nv) {
                continue;
            }
            if !mv_common.contains(&nv) {
                let si = self.ds().shape_info(nv);
                if box_c.is_out(si.bnd_box()) || !self.ds().is_new_shape(nv) {
                    continue;
                }
            }
            self.put_pave_on_curve(nv, tol_r3d, pb, ic, mi, mv_tol, dm_vlv, 1);
        }
    }

    fn put_pave_on_curve(
        &mut self,
        nv: i32,
        tol_r3d: f64,
        pb: &PaveBlockHandle,
        ic: &Curve3d,
        mi: &BTreeSet<i32>,
        mv_tol: &mut BTreeMap<i32, f64>,
        dm_vlv: &mut BTreeMap<i32, Vec<i32>>,
        check_extend: i32,
    ) {
        let Some(av) = self.ds().shape(nv).as_vertex() else {
            return;
        };
        let mut tol_v = mv_tol
            .get(&nv)
            .copied()
            .unwrap_or_else(|| bt::tolerance_vertex(&av));
        let fuzz = self.options.fuzzy_value();

        let mut on_line = self
            .context
            .is_vertex_on_line_tol(&av, tol_v, ic, tol_r3d + fuzz)
            .ok()
            .flatten();
        if on_line.is_none() && check_extend != 0 && !self.verts_to_avoid_extension.contains(&nv) {
            let mut extra_tol = tol_v;
            if self.extended_tolerance(nv, mi, &mut extra_tol, check_extend) {
                if let Ok(Some(t)) =
                    self.context
                        .is_vertex_on_line_tol(&av, extra_tol, ic, tol_r3d + fuzz)
                {
                    if let Some(c3d_tmp) = ic.curve() {
                        if let Ok(p_on_c) = c3d_tmp.d0(t) {
                            tol_v = p_on_c.distance(&bt::pnt(&av));
                        }
                    }
                    on_line = Some(t);
                }
            }
        }

        let Some(at) = on_line else {
            return;
        };
        let Some(c3d) = ic.curve() else {
            return;
        };
        let Ok(gac) = GeomAdaptorCurve::new(c3d) else {
            return;
        };
        let p_tol = gac.resolution(tol_r3d.max(tol_v));
        let d_tol = AlgoTools::d_tolerance();

        let existing = pb.borrow().contains_parameter(at, p_tol);
        if let Some(nv_used) = existing {
            let entry = dm_vlv.entry(nv_used).or_insert_with(|| {
                if let std::collections::btree_map::Entry::Vacant(e) = mv_tol.entry(nv_used) {
                    if let Some(vu) = self.ds().shape(nv_used).as_vertex() {
                        e.insert(bt::tolerance_vertex(&vu));
                    }
                }
                vec![nv_used]
            });
            if !entry.contains(&nv) {
                entry.push(nv);
            }
            mv_tol.entry(nv).or_insert_with(|| bt::tolerance_vertex(&av));
        } else {
            pb.borrow_mut().append_ext_pave(Pave::from(nv, at));
            if let Ok(p1) = c3d.value(at) {
                let tol_cur = bt::tolerance_vertex(&av);
                let dist = p1.distance(&bt::pnt(&av));
                if tol_cur < dist + d_tol {
                    let _ = Builder.update_vertex_tol(&av, dist + d_tol);
                    mv_tol.entry(nv).or_insert(tol_cur);
                    let mut bx = *self.ds().shape_info(nv).bnd_box();
                    let _ = brep_bnd::add(av.as_shape(), &mut bx);
                    let gap = bx.get_gap();
                    bx.set_gap(gap + precision::confusion());
                    self.ds_mut().change_shape_info(nv).set_box(bx);
                }
            }
        }
    }

    fn extended_tolerance(&self, nv: i32, mi: &BTreeSet<i32>, tol_ext: &mut f64, kind: i32) -> bool {
        let ds = self.ds();
        if !ds.is_new_shape(nv) {
            return false;
        }
        let Some(v) = ds.shape(nv).as_vertex() else {
            return false;
        };
        let pv = bt::pnt(&v);
        let check_cp = |cp: &occt_inttools::CommonPrt, tol_ext: &mut f64| {
            if let Some(e1) = cp.edge1() {
                let (t11, t12) = cp.range1().range();
                if let (Ok(p11), Ok(p12)) = (
                    AlgoTools::point_on_edge(e1, t11),
                    AlgoTools::point_on_edge(e1, t12),
                ) {
                    let d = pv.distance(&p11).max(pv.distance(&p12));
                    if d > *tol_ext {
                        *tol_ext = d;
                    }
                    return true;
                }
            }
            false
        };
        if kind != 2 {
            for ee in ds.interf_ee() {
                if ee.get_index_new() == Some(nv)
                    && mi.contains(&ee.index1())
                    && mi.contains(&ee.index2())
                {
                    if check_cp(ee.common_part(), tol_ext) {
                        return true;
                    }
                }
            }
        }
        if kind != 1 {
            for ef in ds.interf_ef() {
                if ef.get_index_new() == Some(nv)
                    && mi.contains(&ef.index1())
                    && mi.contains(&ef.index2())
                {
                    if check_cp(ef.common_part(), tol_ext) {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn filter_paves_on_curves(&mut self, cur_ind: usize, mv_tol: &BTreeMap<i32, f64>) {
        struct PaveDist {
            pb: PaveBlockHandle,
            sq_dist: f64,
            sin_angle: f64,
            tol: f64,
        }
        let eps = precision::REAL_SMALL;
        let mut vert_order: Vec<i32> = Vec::new();
        let mut vert_pbs: HashMap<i32, Vec<PaveDist>> = HashMap::new();

        {
            let ds = self.ds();
            let curves = ds.interf_ff()[cur_ind].curves();
            for nc in curves {
                let ic = nc.curve();
                let Some(c3d) = ic.curve() else {
                    continue;
                };
                let tol_r3d = nc.tolerance().max(nc.tangential_tolerance());
                let pb = nc.pave_block1().clone();
                let paves: Vec<Pave> = pb.borrow().ext_paves().to_vec();
                for pave in paves {
                    let nv = pave.index();
                    let Some(v) = ds.shape(nv).as_vertex() else {
                        continue;
                    };
                    let pv = bt::pnt(&v);
                    let Ok(d1_res) = c3d.d1(pave.parameter()) else {
                        continue;
                    };
                    let (p_on_c, d1) = (d1_res.p, d1_res.d1);
                    let proj_vec = Vec3::from_points(&pv, &p_on_c);
                    let sq_dist = proj_vec.square_magnitude();
                    let sq_d1 = d1.square_magnitude();
                    let mut sin_a = proj_vec.crossed(&d1).square_magnitude();
                    if sq_dist > eps && sq_d1 > eps {
                        sin_a = (sin_a / sq_dist / sq_d1).sqrt();
                    }
                    let entry = vert_pbs.entry(nv).or_insert_with(|| {
                        vert_order.push(nv);
                        Vec::new()
                    });
                    entry.push(PaveDist {
                        pb: pb.clone(),
                        sq_dist,
                        sin_angle: sin_a,
                        tol: tol_r3d,
                    });
                }
            }
        }

        const SIN_MIN: f64 = 0.5;
        for nv in vert_order {
            let Some(list) = vert_pbs.get(&nv) else {
                continue;
            };
            let min_dist = list
                .iter()
                .map(|p| p.sq_dist)
                .fold(f64::INFINITY, f64::min);
            let mut max_kept = -1.0_f64;
            let mut removed = false;
            for pbd in list {
                let check_dist = 100.0 * (pbd.tol * pbd.tol).max(min_dist);
                if pbd.sq_dist > check_dist && pbd.sin_angle < SIN_MIN {
                    pbd.pb.borrow_mut().remove_ext_pave(nv);
                    removed = true;
                } else if pbd.sq_dist > max_kept {
                    max_kept = pbd.sq_dist;
                }
            }
            if removed && max_kept > 0.0 {
                if let Some(&tol_saved) = mv_tol.get(&nv) {
                    if let Some(v) = self.ds().shape(nv).as_vertex() {
                        let real_tol = tol_saved.max(max_kept.sqrt() + precision::confusion());
                        let _ = Builder.update_vertex_tol(&v, real_tol);
                    }
                }
            }
        }
    }

    fn get_bound_paves(&self, cur_ind: usize, j: usize) -> [i32; 2] {
        let mut res = [-1, -1];
        let nc = &self.ds().interf_ff()[cur_ind].curves()[j];
        let ic = nc.curve();
        let Ok(Some((t0, t1, _, _))) = ic.bounds() else {
            return res;
        };
        let ts = [t0, t1];
        for pave in nc.pave_block1().borrow().ext_paves() {
            let tc = pave.parameter();
            for m in 0..2 {
                if (tc - ts[m]).abs() < precision::p_confusion() {
                    res[m] = pave.index();
                }
            }
        }
        res
    }

    pub(crate) fn remove_used_vertices(&self, cur_ind: usize, mv: &mut BTreeSet<i32>) {
        if mv.is_empty() {
            return;
        }
        for nc in self.ds().interf_ff()[cur_ind].curves() {
            for pb in nc.pave_blocks() {
                for p in pb.borrow().ext_paves() {
                    mv.remove(&p.index());
                }
            }
        }
    }

    fn put_stick_paves_on_curve(
        &mut self,
        f1: &Face,
        f2: &Face,
        mi: &BTreeSet<i32>,
        cur_ind: usize,
        j: usize,
        mv_stick: &BTreeSet<i32>,
        mv_tol: &mut BTreeMap<i32, f64>,
        dm_vlv: &mut BTreeMap<i32, Vec<i32>>,
    ) {
        let bnd_nv = self.get_bound_paves(cur_ind, j);
        if bnd_nv[0] >= 0 && bnd_nv[1] >= 0 {
            return;
        }
        let mut mv = mv_stick.clone();
        self.remove_used_vertices(cur_ind, &mut mv);
        if mv.is_empty() {
            return;
        }
        let (Ok(Some(s1)), Ok(Some(s2))) = (bt::surface_transformed(f1), bt::surface_transformed(f2))
        else {
            return;
        };
        let (ic, pb, tol_r3d) = {
            let nc = &self.ds().interf_ff()[cur_ind].curves()[j];
            (
                nc.curve().clone(),
                nc.pave_block1().clone(),
                nc.tolerance().max(nc.tangential_tolerance()),
            )
        };
        let (Some(c2d0), Some(c2d1)) = (ic.first_curve2d(), ic.second_curve2d()) else {
            return;
        };
        let Ok(Some((tc0, tc1, pc0, pc1))) = ic.bounds() else {
            return;
        };
        let tcs = [tc0, tc1];
        let pcs = [pc0, pc1];
        let dt2 = 2.0e-7;
        let dsc_pr = 5.0e-9;

        for nv in mv {
            let Some(pv) = self.ds().shape(nv).as_vertex().map(|v| bt::pnt(&v)) else {
                continue;
            };
            for m in 0..2 {
                if bnd_nv[m] >= 0 {
                    continue;
                }
                let d2 = pcs[m].square_distance(&pv);
                if d2 > dt2 {
                    continue;
                }
                let Ok(p20) = occt_geom::geom2d::GeomCurve2d::value(c2d0.as_ref(), tcs[m]) else {
                    continue;
                };
                let Ok(p21) = occt_geom::geom2d::GeomCurve2d::value(c2d1.as_ref(), tcs[m]) else {
                    continue;
                };
                let Some(dn0) = AlgoTools3D::get_normal_to_surface(&s1, p20.x(), p20.y()) else {
                    continue;
                };
                let Some(dn1) = AlgoTools3D::get_normal_to_surface(&s2, p21.x(), p21.y()) else {
                    continue;
                };
                let mut sc = dn0.dot(&dn1);
                if sc < 0.0 {
                    sc = -sc;
                }
                if 1.0 - sc > dsc_pr {
                    continue;
                }
                let _ = tol_r3d;
                self.put_pave_on_curve(nv, d2.sqrt(), &pb, &ic, mi, mv_tol, dm_vlv, 1);
            }
        }
    }

    fn put_ef_paves_on_curve(
        &mut self,
        cur_ind: usize,
        j: usize,
        mi: &BTreeSet<i32>,
        mv_ef: &BTreeSet<i32>,
        mv_tol: &mut BTreeMap<i32, f64>,
        dm_vlv: &mut BTreeMap<i32, Vec<i32>>,
    ) {
        if mv_ef.is_empty() {
            return;
        }
        let (ic, pb) = {
            let nc = &self.ds().interf_ff()[cur_ind].curves()[j];
            (nc.curve().clone(), nc.pave_block1().clone())
        };
        let Ok(ct) = ic.curve_type() else {
            return;
        };
        if !matches!(ct, CurveType::BezierCurve | CurveType::BSplineCurve) {
            return;
        }
        let mut mv = mv_ef.clone();
        self.remove_used_vertices(cur_ind, &mut mv);
        if mv.is_empty() {
            return;
        }
        let Some(c3d) = ic.curve() else {
            return;
        };
        let (f, l) = (c3d.first_parameter(), c3d.last_parameter());
        for nv in mv {
            let Some(pv) = self.ds().shape(nv).as_vertex().map(|v| bt::pnt(&v)) else {
                continue;
            };
            if let Ok(proj) = ProjectPointOnCurve::with_range(&pv, c3d, f, l) {
                if proj.nb_points() > 0 {
                    if let Ok(dist) = proj.lower_distance() {
                        self.put_pave_on_curve(nv, dist, &pb, &ic, mi, mv_tol, dm_vlv, 1);
                    }
                }
            }
        }
    }

    /// Whether a curve that lies in both faces up to its end `m` runs out there on the edge of one of them.
    ///
    /// `is_valid_point_for_faces` places the point in each face's parameter plane. Where the curve comes to the
    /// edge at a shallow angle (the faces near tangent to each other), the point lies on the edge to within its
    /// tolerance and still beside its curve in the plane, and is called outside. Without a vertex at the end the
    /// curve has no block, and all of it was dropped, without a word (in OCCT as well).
    #[allow(clippy::too_many_arguments)]
    fn runs_out_on_a_rim(
        &mut self,
        ic: &Curve3d,
        pb: &PaveBlockHandle,
        ts: [f64; 2],
        m: usize,
        f1: &Face,
        f2: &Face,
        tol: f64,
    ) -> bool {
        // the stretch that needs the end: to the pave next to it, or the other end
        let block = pb.borrow();
        let others = block.ext_paves().iter().map(|p| p.parameter()).filter(|t| *t != ts[m]);
        let next = others.min_by(|a, b| (a - ts[m]).abs().total_cmp(&(b - ts[m]).abs())).unwrap_or(ts[1 - m]);
        let (a, b) = (next.min(ts[m]), next.max(ts[m]));
        if !self.context.is_valid_block_for_faces(a, b, ic, f1, f2, tol).unwrap_or(false) {
            return false;
        }
        let Some(p) = ic.curve().and_then(|c| c.d0(ts[m]).ok()) else { return false };
        [f1, f2].into_iter().all(|f| {
            self.context.is_valid_point_for_face(&p, f, tol).unwrap_or(false) || self.is_on_rim(&p, f, tol)
        })
    }

    /// Whether a point lies on an edge of the face, to within the edge's tolerance and the point's own.
    fn is_on_rim(&mut self, p: &Pnt, f: &Face, tol: f64) -> bool {
        let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = occt_topo::Edge::try_from(ex.current().clone());
            ex.next();
            let Ok(e) = e else { continue };
            if bt::degenerated(&e) {
                continue;
            }
            let near = |q: Pnt| q.distance(p) <= tol + bt::tolerance_edge(&e);
            let at = self.context.project_point_on_edge(p, &e).ok().flatten();
            if let (Some(t), Ok((Some(c), _, _))) = (at, bt::curve_transformed(&e)) {
                if c.d0(t).is_ok_and(near) {
                    return true;
                }
            }
        }
        false
    }

    fn put_bound_pave_on_curve(
        &mut self,
        f1: &Face,
        f2: &Face,
        cur_ind: usize,
        j: usize,
    ) -> Vec<i32> {
        let mut out = Vec::new();
        let (ic, pb, tol_r3d) = {
            let nc = &self.ds().interf_ff()[cur_ind].curves()[j];
            (
                nc.curve().clone(),
                nc.pave_block1().clone(),
                nc.tolerance().max(nc.tangential_tolerance()),
            )
        };
        let Ok(Some((t0, t1, p0, p1))) = ic.bounds() else {
            return out;
        };
        let bnd_nv = self.get_bound_paves(cur_ind, j);
        let is_closed = p1.distance(&p0) <= precision::confusion();
        if is_closed && (bnd_nv[0] > 0 || bnd_nv[1] > 0) {
            return out;
        }
        let ts = [t0, t1];
        let ps = [p0, p1];
        for m in 0..2 {
            if bnd_nv[m] >= 0 || (m == 1 && is_closed) {
                continue;
            }
            let valid = self
                .context
                .is_valid_point_for_faces(&ps[m], f1, f2, tol_r3d)
                .unwrap_or(false)
                || self.runs_out_on_a_rim(&ic, &pb, ts, m, f1, f2, tol_r3d);
            if !valid {
                continue;
            }
            let vn = AlgoTools::make_new_vertex_pnt(&ps[m], tol_r3d);
            let _ = AlgoTools::update_vertex_ct(&ic, ts[m], &vn);
            let mut bx = BndBox::new();
            let _ = brep_bnd::add(vn.as_shape(), &mut bx);
            let gap = bx.get_gap();
            bx.set_gap(gap + precision::confusion());
            let mut si = ShapeInfo::new();
            si.set_shape_type(ShapeEnum::Vertex);
            si.set_shape(vn.into_shape());
            si.set_box(bx);
            let n_vn = self.ds_mut().append_shape_info(si);
            pb.borrow_mut().append_ext_pave(Pave::from(n_vn, ts[m]));
            out.push(n_vn);
        }
        out
    }

    fn put_closing_pave_on_curve(&mut self, cur_ind: usize, j: usize) {
        let (ic, pb, tol_r3d) = {
            let nc = &self.ds().interf_ff()[cur_ind].curves()[j];
            (
                nc.curve().clone(),
                nc.pave_block1().clone(),
                nc.tolerance().max(nc.tangential_tolerance()),
            )
        };
        if ic.curve().is_none() || !ic.has_bounds() {
            return;
        }
        let Ok(Some((t0, t1, p0, p1))) = ic.bounds() else {
            return;
        };
        let ts = [t0, t1];
        let ps = [p0, p1];
        let mut found: Option<(i32, f64, Pnt)> = None;
        for pave in pb.borrow().ext_paves() {
            let tc = pave.parameter();
            for m in 0..2 {
                if (tc - ts[m]).abs() < precision::p_confusion() {
                    found = Some((pave.index(), ts[1 - m], ps[1 - m]));
                    break;
                }
            }
            if found.is_some() {
                break;
            }
        }
        let Some((mut nv, t_op, p_op)) = found else {
            return;
        };
        let Some(v) = self.ds().shape(nv).as_vertex() else {
            return;
        };
        let tol_v = bt::tolerance_vertex(&v);
        let dist_vp = bt::pnt(&v).distance(&p_op);
        if dist_vp > tol_v + tol_r3d + precision::confusion() {
            return;
        }
        let new_tol_v = tol_v.max(dist_vp + AlgoTools::d_tolerance());
        if new_tol_v > tol_v {
            nv = self.update_vertex(nv, new_tol_v);
        }
        pb.borrow_mut().append_ext_pave1(Pave::from(nv, t_op));
    }

    /// `BOPAlgo_PaveFiller::UpdateBlocksWithSharedVertices`.
    pub(crate) fn update_blocks_with_shared_vertices(&mut self) {
        if !self.non_destructive {
            return;
        }
        let nb_ff = self.ds().interf_ff().len();
        if nb_ff == 0 {
            return;
        }
        let mut mf: HashSet<i32> = HashSet::new();
        for i in 0..nb_ff {
            let (nf1, nf2, curves_data): (i32, i32, Vec<(Curve3d, f64)>) = {
                let ff = &self.ds().interf_ff()[i];
                let cd = ff
                    .curves()
                    .iter()
                    .map(|nc| {
                        (
                            nc.curve().clone(),
                            nc.tolerance().max(nc.tangential_tolerance()),
                        )
                    })
                    .collect();
                (ff.index1(), ff.index2(), cd)
            };
            if curves_data.is_empty() {
                continue;
            }
            if mf.insert(nf1) {
                self.ds_mut().update_face_info_on(nf1);
            }
            if mf.insert(nf2) {
                self.ds_mut().update_face_info_on(nf2);
            }

            let mut mi = BTreeSet::new();
            {
                let ds = self.ds();
                let (Some(fi1), Some(fi2)) = (ds.face_info(nf1), ds.face_info(nf2)) else {
                    continue;
                };
                let (fi_s, fi_b) = if fi1.vertices_on().len() + fi1.vertices_in().len()
                    <= fi2.vertices_on().len() + fi2.vertices_in().len()
                {
                    (fi1, fi2)
                } else {
                    (fi2, fi1)
                };
                for vs in [fi_s.vertices_on(), fi_s.vertices_in()] {
                    for &nv in vs {
                        if !ds.is_new_shape(nv)
                            && (fi_b.vertices_on().contains(&nv) || fi_b.vertices_in().contains(&nv))
                        {
                            mi.insert(nv);
                        }
                    }
                }
            }

            for (ic, tol_r3d) in &curves_data {
                for &nv in &mi {
                    if self.ds().has_shape_sd(nv).is_some() {
                        continue;
                    }
                    let Some(v) = self.ds().shape(nv).as_vertex() else {
                        continue;
                    };
                    if self
                        .context
                        .is_vertex_on_line(&v, ic, *tol_r3d)
                        .ok()
                        .flatten()
                        .is_some()
                    {
                        let tol_v = bt::tolerance_vertex(&v);
                        self.update_vertex(nv, tol_v);
                        self.ds_mut().init_pave_blocks_for_vertex(nv);
                    }
                }
            }
        }
        self.update_common_blocks_with_sd_vertices();
    }

    fn remove_micro_section_edges(
        &mut self,
        mscpb: &mut Mscpb,
        micro_pb: &mut Vec<PaveBlockHandle>,
    ) {
        if mscpb.is_empty() {
            return;
        }
        mscpb.retain(|(s, cpb)| {
            if s.shape_type() != ShapeEnum::Edge {
                return true;
            }
            let Some(pb) = cpb.pave_block1().cloned() else {
                return true;
            };
            if pb.borrow().has_edge() {
                return true;
            }
            if let Some(e) = s.as_edge() {
                if !AlgoTools::is_micro_edge(&e, false) {
                    return true;
                }
            }
            let ix = cpb.index_interf() as usize;
            let j = cpb.index() as usize;
            let pb_id = pb.id();
            self.ds_mut().change_interf_ff()[ix].change_curves()[j]
                .change_pave_blocks()
                .retain(|p| p.id() != pb_id);
            micro_pb.push(pb);
            false
        });
    }

    /// `BOPAlgo_PaveFiller::RemoveMicroEdges`.
    pub(crate) fn remove_micro_edges(&mut self) {
        let mut fence: HashSet<u64> = HashSet::new();
        let mut micro_edges: BTreeSet<i32> = BTreeSet::new();
        let mut check_pbs: Vec<PaveBlockHandle> = Vec::new();
        {
            let ds = self.ds();
            for lpb in ds.pave_blocks_pool() {
                if lpb.len() < 2 {
                    continue;
                }
                let orig = lpb[0].borrow().original_edge();
                if ds.shape_info(orig).has_flag() {
                    continue;
                }
                for pb in lpb {
                    let pbr = ds.real_pave_block(pb);
                    if fence.insert(pbr.id()) {
                        let (v1, v2) = pbr.borrow().indices();
                        if v1 == v2 {
                            check_pbs.push(pbr);
                        }
                    }
                }
            }
        }
        for pbr in check_pbs {
            self.fill_shrunk_data(&pbr);
            if !pbr.borrow().has_shrunk_data() {
                let ne = pbr.borrow().edge();
                if ne >= 0 {
                    micro_edges.insert(ne);
                }
            }
        }
        self.remove_pave_blocks(&micro_edges);
    }

    pub(crate) fn remove_pave_blocks(&mut self, edges: &BTreeSet<i32>) {
        if edges.is_empty() {
            return;
        }
        let ds = self.ds_mut();
        for lpb in ds.change_pave_blocks_pool() {
            lpb.retain(|pb| !edges.contains(&pb.borrow().edge()));
        }
        let nb_s = ds.nb_source_shapes() as i32;
        for nf in 0..nb_s {
            if ds.shape_info(nf).shape_type() == ShapeEnum::Face && ds.shape_info(nf).has_reference()
            {
                let fi = ds.change_face_info(nf);
                for kind in 0..3 {
                    let set = match kind {
                        0 => fi.change_pave_blocks_in(),
                        1 => fi.change_pave_blocks_on(),
                        _ => fi.change_pave_blocks_sc(),
                    };
                    for idx in (0..set.len()).rev() {
                        if edges.contains(&set.get(idx).borrow().edge()) {
                            set.remove_at(idx);
                        }
                    }
                }
            }
        }
    }
}
