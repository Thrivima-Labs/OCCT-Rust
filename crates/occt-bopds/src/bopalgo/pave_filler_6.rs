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
use occt_inttools::{Curve3d, FaceFace};
use occt_topo::brep::tool as bt;
use occt_topo::Builder;
use occt_topo::{Face, ShapeEnum};

use crate::bopalgo::pave_filler::{GlueEnum, PaveFiller};
use crate::bopalgo::pave_filler_6_post::{
    DmExEdges, Mscpb, Mvi, PbFacesMap, ShapeKey,
};
use crate::bopds::{
    CoupleOfPaveBlocks, Curve, IndexedPbSet, InterfFF, Pave, PaveBlockHandle, Point, ShapeInfo,
};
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

        for task in tasks {
            let mut ff_algo = FaceFace::new();
            ff_algo.set_parameters(b_approx, b_c2d1, b_c2d2, approx_tol);
            ff_algo.set_fuzzy_value(fuzz);

            if ff_algo
                .perform(&task.f1, &task.f2, &mut self.context)
                .is_err()
                || !ff_algo.is_done()
            {
                let mut ff = InterfFF::default();
                ff.set_indices(task.nf1, task.nf2);
                self.ds_mut().change_interf_ff().push(ff);
                self.add_intersection_failed_warning();
                continue;
            }

            let tangent_faces = ff_algo.tangent_faces();
            let _ = ff_algo.prepare_lines3d(false);
            let curves_in = ff_algo.lines().map(|s| s.to_vec()).unwrap_or_default();
            let points_in = ff_algo.points().to_vec();

            if !curves_in.is_empty() || !points_in.is_empty() {
                self.ds_mut().add_interf(task.nf1, task.nf2);
            }

            let mut ff = InterfFF::default();
            ff.set_indices(task.nf1, task.nf2);
            ff.set_tangent_faces(tangent_faces);
            ff.init(curves_in.len(), points_in.len());

            let mut box_expand = task.tol_ff;
            if !curves_in.is_empty() {
                let max_v_tol = bt::max_tolerance(task.f1.as_shape(), ShapeEnum::Vertex)
                    .max(bt::max_tolerance(task.f2.as_shape(), ShapeEnum::Vertex));
                box_expand += max_v_tol;
            }

            for ic in curves_in {
                let mut bx = BndBox::new();
                if IntTools::check_curve(&ic, &mut bx).unwrap_or(false) {
                    let mut nc = Curve::new();
                    let tol_ic = ic.tolerance().max(task.tol_ff);
                    nc.set_curve(ic);
                    bx.enlarge(box_expand);
                    nc.set_box(bx);
                    nc.set_tolerance(tol_ic);
                    ff.change_curves().push(nc);
                }
            }

            for pi in points_in {
                let mut np = Point::new();
                np.set_pnt(*pi.p1().pnt());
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
            self.ds().sub_shapes_on_in(
                nf1,
                nf2,
                &mut mv_on_in,
                &mut mv_common,
                &mut mpb_on_in,
                &mut mpb_common,
            );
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
            self.get_stick_vertices(nf1, nf2, &mut mv_stick, &mut mv_ef, &mut mi);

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
                    if let Some((pb_out, mut tol_new)) = self.is_existing_pave_block_tree(
                        &pb, &ic, tol_r3d, &mpb_on_in, &pb_tree,
                    ) {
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
                        if !in_f1 || !in_f2 {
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
                            let nf_miss = if in_f1 { nf2 } else { nf1 };
                            let entry = pb_faces_map.entry(pb_out.id()).or_default();
                            if !entry.contains(&nf_miss) {
                                entry.push(nf_miss);
                            }
                            let (nv_out1, nv_out2) = pb_out.borrow().indices();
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

                    // Make section edge + pcurves
                    let Ok(es) = AlgoTools::make_edge(&ic, &v1, t1, &v2, t2, tol_r3d) else {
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

        // Remove micro section edges
        self.remove_micro_section_edges(&mut mscpb, &mut micro_pb);

        // Post treatment matching OCCT BOPAlgo_PaveFiller_6.cxx:1128-1151
        self.make_sd_vertices_ff(&dm_vlv, &mut dm_new_sd);
        self.post_treat_ff(
            &mscpb,
            &mut dm_ex_edges,
            &mut dm_new_sd,
            &micro_pb,
            &verts_on_rejected_pb,
        );
        if self.has_errors() {
            return;
        }
        self.update_face_info(&mut dm_ex_edges, &dm_new_sd, &pb_faces_map);
        self.update_pave_blocks(&dm_new_sd);
        self.put_se_in_other_faces();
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

    fn is_existing_pave_block_tree(
        &mut self,
        pb: &PaveBlockHandle,
        ic: &Curve3d,
        tol_r3d: f64,
        mpb_on_in: &IndexedPbSet,
        pb_tree: &BoxTree,
    ) -> Option<(PaveBlockHandle, f64)> {
        let (t1, t2) = pb.borrow().range();
        let (nv11, nv12) = pb.borrow().indices();
        let c3d_ref = ic.curve()?;
        let p1 = c3d_ref.d0(t1).ok()?;
        let p2 = c3d_ref.d0(t2).ok()?;
        let tm = IntTools::intermediate_point(t1, t2);
        let pm = c3d_ref.d0(tm).ok()?;

        let tol_v11: f64 = self
            .ds()
            .shape(nv11)
            .as_vertex()
            .map(|v| bt::tolerance_vertex(&v))
            .unwrap_or(0.0);
        let _tol_v12: f64 = self
            .ds()
            .shape(nv12)
            .as_vertex()
            .map(|v| bt::tolerance_vertex(&v))
            .unwrap_or(0.0);
        let mut bx_p1 = BndBox::new();
        bx_p1.add_pnt(&p1);
        bx_p1.enlarge(tol_v11);
        let qbox = BvhBox3::from_bnd(&bx_p1)?;

        let mut selected = Vec::new();
        pb_tree.select_box(&qbox, &mut selected);
        if selected.is_empty() {
            return None;
        }

        let fuzz = self.options.fuzzy_value();
        let tol_check = tol_r3d + fuzz;
        let mut best: Option<(PaveBlockHandle, f64)> = None;

        for sel in selected {
            let cand = mpb_on_in.get(sel as usize);
            let (cv1, cv2) = cand.borrow().indices();
            if !((cv1 == nv11 && cv2 == nv12) || (cv1 == nv12 && cv2 == nv11)) {
                continue;
            }
            let ne = cand.borrow().edge();
            if ne < 0 {
                continue;
            }
            let Some(e) = self.ds().shape(ne).as_edge() else {
                continue;
            };
            let tol_e = bt::tolerance_edge(&e).max(tol_check);
            if let Ok((0, _, dist)) = self.context.compute_pe(&pm, tol_e, &e) {
                let _ = &p2;
                match best {
                    None => best = Some((cand.clone(), dist)),
                    Some((_, bd)) if dist < bd => best = Some((cand.clone(), dist)),
                    _ => {}
                }
            }
        }
        best
    }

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
                .unwrap_or(false);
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
                for vs in [fi1.vertices_on(), fi1.vertices_in()] {
                    for &nv in vs {
                        if !ds.is_new_shape(nv)
                            && (fi2.vertices_on().contains(&nv) || fi2.vertices_in().contains(&nv))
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
