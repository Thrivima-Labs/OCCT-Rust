//! Port of `BOPAlgo_PaveFiller_7.cxx` (OCCT 8.0.2): `MakeSplitEdges`, `SplitEdge`,
//! `MakePCurves`, and `Prepare`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::collections::{HashMap, HashSet};

use occt_bnd::BndBox;
use occt_extrema2::brep_bnd;
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{GeomCurve, GeomSurface, Surface};
use occt_gp::precision;
use occt_inttools::Context;
use occt_topo::brep::tool as bt;
use occt_topo::Builder;
use occt_topo::{Edge, Explorer, Face, Orientation, ShapeEnum};

use crate::bopalgo::options::AlertKind;
use crate::bopalgo::pave_filler::PaveFiller;
use crate::bopalgo::tools::AlgoToolsBOP;
use crate::bopds::{CommonBlockHandle, Pair, PaveBlockHandle, ShapeInfo};
use crate::boptools::parallel::{is_simple_edge, is_simple_face};
use crate::boptools::{AlgoTools, AlgoTools2D};

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::Prepare`.
    pub(crate) fn prepare(&mut self) {
        if self.non_destructive {
            return;
        }
        let types = [ShapeEnum::Vertex, ShapeEnum::Edge, ShapeEnum::Face];
        let mut mf_ids: Vec<i32> = Vec::new();
        let mut seen: HashSet<i32> = HashSet::new();
        for t in types {
            let pairs = {
                let (Some(ds), Some(iter)) = (&self.ds, &mut self.iterator) else {
                    return;
                };
                iter.collect_pairs(ds, t, ShapeEnum::Face)
            };
            for (_, nf) in pairs {
                if seen.insert(nf) {
                    if let Some(f) = self.ds().shape(nf).as_face() {
                        if is_based_on_plane(&f) {
                            mf_ids.push(nf);
                        }
                    }
                }
            }
        }
        if mf_ids.is_empty() {
            return;
        }

        for nf in mf_ids {
            let Some(f) = self.ds().shape(nf).as_face() else {
                continue;
            };
            let mut exp = Explorer::new(f.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
            while exp.more() {
                if let Some(e) = exp.current().as_edge() {
                    if !AlgoTools2D::has_curve_on_surface(&e, &f) {
                        let _ = AlgoTools2D::build_pcurve_for_edge_on_face(&e, &f, &mut self.context);
                    }
                }
                exp.next();
            }
        }
    }

    /// `BOPAlgo_PaveFiller::MakeSplitEdges`.
    pub(crate) fn make_split_edges(&mut self) {
        if self.ds().pave_blocks_pool().is_empty() {
            return;
        }
        self.update_common_blocks_with_sd_vertices();

        struct SplitTask {
            pb: PaveBlockHandle,
            cb: Option<CommonBlockHandle>,
            e: Edge,
            v1: occt_topo::Vertex,
            t1: f64,
            v2: occt_topo::Vertex,
            t2: f64,
        }
        let mut tasks: Vec<SplitTask> = Vec::new();
        let mut mcb: HashSet<u64> = HashSet::new();
        let mut direct_tol_updates: Vec<(i32, CommonBlockHandle)> = Vec::new();

        let nb_pbp = self.ds().pave_blocks_pool().len();
        for i in 0..nb_pbp {
            let lpb_len = self.ds().pave_blocks_pool()[i].len();
            let lpb: Vec<PaveBlockHandle> = self.ds().pave_blocks_pool()[i].clone();
            for mut pb in lpb {
                let mut ne = pb.borrow().original_edge();
                if self.ds().shape_info(ne).has_flag() {
                    continue;
                }
                let cb_opt = self.ds().common_block(&pb);
                if let Some(ref cb) = cb_opt {
                    if !mcb.insert(cb.id()) {
                        continue;
                    }
                }
                let (mut nv1, mut nv2) = pb.borrow().indices();
                let bv1 = self.ds().is_new_shape(nv1);
                let bv2 = self.ds().is_new_shape(nv2);
                if !bv1 && !bv2 && (!self.non_destructive || cb_opt.is_none()) {
                    if let Some(ref cb) = cb_opt {
                        let pbs_cb = cb.borrow().pave_blocks().to_vec();
                        let found_single = pbs_cb.iter().find(|p| {
                            let orig = p.borrow().original_edge();
                            self.ds().pave_blocks(orig).len() == 1
                        });
                        if let Some(single_pb) = found_single {
                            let ne_single = single_pb.borrow().original_edge();
                            cb.borrow_mut().set_real_pave_block(single_pb);
                            cb.borrow_mut().set_edge(ne_single);
                            direct_tol_updates.push((ne_single, cb.clone()));
                            continue;
                        }
                    } else if lpb_len == 1 {
                        pb.borrow_mut().set_edge(ne);
                        continue;
                    }
                }

                if let Some(ref cb) = cb_opt {
                    pb = cb.borrow().pave_block1().clone();
                    ne = pb.borrow().original_edge();
                    let (v1, v2) = pb.borrow().indices();
                    nv1 = v1;
                    nv2 = v2;
                }
                let (t1, t2) = pb.borrow().range();
                let (Some(mut e), Some(mut v1), Some(mut v2)) = (
                    self.ds().shape(ne).as_edge(),
                    self.ds().shape(nv1).as_vertex(),
                    self.ds().shape(nv2).as_vertex(),
                ) else {
                    continue;
                };
                e.set_orientation(Orientation::Forward);
                v1.set_orientation(Orientation::Forward);
                v2.set_orientation(Orientation::Reversed);
                tasks.push(SplitTask {
                    pb,
                    cb: cb_opt,
                    e,
                    v1,
                    t1,
                    v2,
                    t2,
                });
            }
        }

        for (ne, cb) in direct_tol_updates {
            let tol = if let Some(ds) = self.ds.as_ref() {
                AlgoToolsBOP::compute_tolerance_of_cb(&cb, ds, &mut self.context)
            } else {
                0.0
            };
            self.update_edge_tolerance(ne, tol);
        }

        for task in tasks {
            let tol = if let Some(ref cb) = task.cb {
                if let Some(ds) = self.ds.as_ref() {
                    AlgoToolsBOP::compute_tolerance_of_cb(cb, ds, &mut self.context)
                } else {
                    0.0
                }
            } else {
                0.0
            };
            let Ok(sp) = AlgoTools::make_split_edge(
                &task.e,
                Some(&task.v1),
                task.t1,
                Some(&task.v2),
                task.t2,
            ) else {
                continue;
            };
            let mut bx = BndBox::new();
            let _ = brep_bnd::add(sp.as_shape(), &mut bx);
            let gap = bx.get_gap();
            bx.set_gap(gap + precision::confusion());

            let (v1_idx, v2_idx) = task.pb.borrow().indices();
            let mut si = ShapeInfo::new();
            si.set_shape_type(ShapeEnum::Edge);
            si.set_shape(sp.into_shape());
            si.set_box(bx);
            *si.change_sub_shapes() = vec![v1_idx, v2_idx];
            let n_sp = self.ds_mut().append_shape_info(si);

            if let Some(cb) = task.cb {
                self.update_edge_tolerance(n_sp, tol);
                cb.borrow_mut().set_edge(n_sp);
            } else {
                task.pb.borrow_mut().set_edge(n_sp);
            }
        }
    }

    /// `BOPAlgo_PaveFiller::SplitEdge`.
    #[allow(dead_code)]
    pub(crate) fn split_edge(&mut self, ne: i32, nv1: i32, t1: f64, nv2: i32, t2: f64) -> Option<i32> {
        let (Some(mut e), Some(mut v1), Some(mut v2)) = (
            self.ds().shape(ne).as_edge(),
            self.ds().shape(nv1).as_vertex(),
            self.ds().shape(nv2).as_vertex(),
        ) else {
            return None;
        };
        e.set_orientation(Orientation::Forward);
        v1.set_orientation(Orientation::Forward);
        v2.set_orientation(Orientation::Reversed);
        let sp = AlgoTools::make_split_edge(&e, Some(&v1), t1, Some(&v2), t2).ok()?;
        let mut bx = BndBox::new();
        let _ = brep_bnd::add(sp.as_shape(), &mut bx);
        let gap = bx.get_gap();
        bx.set_gap(gap + precision::confusion());
        let mut si = ShapeInfo::new();
        si.set_shape_type(ShapeEnum::Edge);
        si.set_shape(sp.into_shape());
        si.set_box(bx);
        Some(self.ds_mut().append_shape_info(si))
    }

    /// `BOPAlgo_PaveFiller::MakePCurves`.
    pub(crate) fn make_pcurves(&mut self) {
        if self.avoid_build_pcurve
            || (!self.section_attribute.pcurve_on_s1 && !self.section_attribute.pcurve_on_s2)
        {
            return;
        }

        struct MpcTask {
            e: Edge,
            f: Face,
            ez: Option<(Edge, occt_topo::Vertex, f64, occt_topo::Vertex, f64)>,
            update_verts: bool,
        }
        let mut tasks: Vec<MpcTask> = Vec::new();

        {
            let ds = self.ds();
            for fi in ds.face_info_pool() {
                let nf1 = fi.index();
                let Some(mut f1f) = ds.shape(nf1).as_face() else {
                    continue;
                };
                f1f.set_orientation(Orientation::Forward);

                for pb in fi.pave_blocks_in().iter() {
                    let ne = pb.borrow().edge();
                    if ne < 0 {
                        continue;
                    }
                    if let Some(e) = ds.shape(ne).as_edge() {
                        tasks.push(MpcTask {
                            e,
                            f: f1f.clone(),
                            ez: None,
                            update_verts: false,
                        });
                    }
                }

                for pb in fi.pave_blocks_on().iter() {
                    let ne = pb.borrow().edge();
                    if ne < 0 {
                        continue;
                    }
                    let Some(e) = ds.shape(ne).as_edge() else {
                        continue;
                    };
                    if AlgoTools2D::has_curve_on_surface(&e, &f1f) {
                        continue;
                    }
                    let mut ez_opt = None;
                    if let Some(cb) = ds.common_block(pb) {
                        let lpb = cb.borrow().pave_blocks().to_vec();
                        if lpb.len() >= 2 {
                            for pbx in lpb {
                                if pbx == *pb {
                                    continue;
                                }
                                let nex = pbx.borrow().original_edge();
                                let Some(ex) = ds.shape(nex).as_edge() else {
                                    continue;
                                };
                                if !AlgoTools2D::has_curve_on_surface(&ex, &f1f) {
                                    continue;
                                }
                                let mut ez = ex;
                                ez.set_orientation(Orientation::Forward);
                                let (v1x, v2x) = pbx.borrow().indices();
                                let (t1x, t2x) = pbx.borrow().range();
                                if let (Some(mut av1), Some(mut av2)) = (
                                    ds.shape(v1x).as_vertex(),
                                    ds.shape(v2x).as_vertex(),
                                ) {
                                    av1.set_orientation(Orientation::Forward);
                                    av2.set_orientation(Orientation::Reversed);
                                    ez_opt = Some((ez, av1, t1x, av2, t2x));
                                    break;
                                }
                            }
                        }
                    }
                    tasks.push(MpcTask {
                        e,
                        f: f1f.clone(),
                        ez: ez_opt,
                        update_verts: false,
                    });
                }
            }

            let bpc = [
                self.section_attribute.pcurve_on_s1,
                self.section_attribute.pcurve_on_s2,
            ];
            if bpc[0] || bpc[1] {
                let mut ef_pairs: HashSet<Pair> = HashSet::new();
                for ff in ds.interf_ff() {
                    let curves = ff.curves();
                    if curves.is_empty() {
                        continue;
                    }
                    let (nf0, nf1) = ff.indices();
                    let nfs = [nf0, nf1];
                    let (Some(mut f0), Some(mut f1)) = (
                        ds.shape(nf0).as_face(),
                        ds.shape(nf1).as_face(),
                    ) else {
                        continue;
                    };
                    f0.set_orientation(Orientation::Forward);
                    f1.set_orientation(Orientation::Forward);
                    let ffs = [f0, f1];
                    for nc in curves {
                        for pb in nc.pave_blocks() {
                            let ne = pb.borrow().edge();
                            if ne < 0 {
                                continue;
                            }
                            let Some(e) = ds.shape(ne).as_edge() else {
                                continue;
                            };
                            for m in 0..2 {
                                if bpc[m] && ef_pairs.insert(Pair::from_indices(ne, nfs[m])) {
                                    tasks.push(MpcTask {
                                        e: e.clone(),
                                        f: ffs[m].clone(),
                                        ez: None,
                                        update_verts: true,
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }

        // To work out the new curves takes nearly all of the time. They depend on each other only through the tolerance of an
        // edge, which each of its curves may raise, so the edges are shared among the threads and each one gets its curves in
        // turn. Below, everything is attached in the order of the tasks.
        let mut edges: Vec<Vec<usize>> = Vec::new();
        let mut place: HashMap<_, usize> = HashMap::new();
        for (i, task) in tasks.iter().enumerate() {
            let Some(shared) = task.e.as_shape().tshape() else {
                continue;
            };
            if task.ez.is_none() && bt::curve_on_surface(&task.e, &task.f).0.is_none() {
                let at = *place.entry(std::sync::Arc::as_ptr(shared)).or_insert(edges.len());
                if at == edges.len() {
                    edges.push(Vec::new());
                }
                edges[at].push(i);
            }
        }
        /// A curve, if there is one, and its tolerance, for an edge that has the tolerance `edge_tol` by then.
        struct Made {
            edge_tol: f64,
            curve: Option<(HCurve2d, f64)>,
        }
        let run_parallel = self.options.run_parallel();
        let simple = |i: &usize| is_simple_edge(&tasks[*i].e) && is_simple_face(&tasks[*i].f);
        let long = !edges.iter().flatten().all(simple);
        let made = occt_parallel::map_mut(run_parallel, long, &mut edges, &mut self.context, Context::new, |ctx, _, edge| {
            let mut tol = bt::tolerance_edge(&tasks[edge[0]].e);
            let mut made = Vec::with_capacity(edge.len());
            for &i in edge.iter() {
                let curve = AlgoTools2D::make_2d_with_tol(&tasks[i].e, &tasks[i].f, tol, ctx).ok().map(|c| (c.0, c.3));
                let edge_tol = tol;
                tol = curve.as_ref().map_or(tol, |c| tol.max(c.1));
                made.push((i, Made { edge_tol, curve }));
            }
            made
        });
        let mut made: HashMap<usize, Made> = made.into_iter().flatten().collect();

        for (i, task) in tasks.into_iter().enumerate() {
            let (c2d_opt, f_r, l_r, _) = bt::curve_on_surface(&task.e, &task.f);
            let mut failed = false;
            if c2d_opt.is_none() {
                let mut i_err = 1;
                if let Some((ref ez, ref v1, t1, ref v2, t2)) = task.ez {
                    if let Ok(spz) = AlgoTools::make_split_edge(ez, Some(v1), t1, Some(v2), t2) {
                        i_err = AlgoTools2D::attach_existing_pcurve(
                            &spz,
                            &task.e,
                            &task.f,
                            &mut self.context,
                        )
                        .unwrap_or(1);
                    }
                }
                if i_err != 0 {
                    match made.remove(&i) {
                        Some(m) if m.edge_tol.to_bits() == bt::tolerance_edge(&task.e).to_bits() => {
                            if let Some((c2d, tol)) = m.curve {
                                let _ = AlgoTools2D::attach_new_pcurve(&task.e, &task.f, c2d, tol);
                            }
                        }
                        _ => {
                            let _ = AlgoTools2D::build_pcurve_for_edge_on_face(
                                &task.e,
                                &task.f,
                                &mut self.context,
                            );
                        }
                    }
                }
                let (c2d_new, _, _, _) = bt::curve_on_surface(&task.e, &task.f);
                if c2d_new.is_none() {
                    failed = true;
                }
            } else if let Some(c2d) = c2d_opt {
                if let Ok(bas) = self.context.surface_adaptor(&task.f) {
                    let is_per = bas.is_u_periodic() || bas.is_v_periodic();
                    if is_per {
                        let bas_c = bas.clone();
                        if let Ok(c2d_adj) =
                            AlgoTools2D::adjust_pcurve_on_surf(&bas_c, f_r, l_r, &c2d)
                        {
                            if !std::sync::Arc::ptr_eq(&c2d_adj, &c2d) {
                                let tol_e = bt::tolerance_edge(&task.e);
                                let _ = Builder.update_edge_pcurve_face(
                                    &task.e,
                                    Some(c2d_adj),
                                    &task.f,
                                    tol_e,
                                );
                            }
                        }
                    }
                }
            }

            if failed {
                self.options.add_warning(AlertKind::BuildingPCurveFailed);
            } else if task.update_verts {
                update_vertices_on_face(&task.e, &task.f);
            }
        }
    }
}

fn update_vertices_on_face(e: &Edge, f: &Face) {
    let mut ef = e.clone();
    ef.set_orientation(Orientation::Forward);
    let Some((v0, v1)) = crate::boptools::algo_tools::edge_vertices(&ef) else {
        return;
    };
    let Ok(Some(s)) = bt::surface_transformed(f) else {
        return;
    };
    let Ok((Some(c3d), t0, t1)) = bt::curve_transformed(&ef) else {
        return;
    };
    let (Some(c2d), _, _, _) = bt::curve_on_surface(&ef, f) else {
        return;
    };
    let vs = [v0, v1];
    let ts = [t0, t1];
    for j in 0..2 {
        let tol_v = bt::tolerance_vertex(&vs[j]);
        let tol_v2 = tol_v * tol_v;
        if let (Ok(p3d), Ok(p2d)) = (c3d.value(ts[j]), c2d.value(ts[j])) {
            if let Ok(p3dx) = s.value(p2d.x(), p2d.y()) {
                let d2 = p3d.square_distance(&p3dx);
                if d2 > tol_v2 {
                    let _ = Builder
                        .update_vertex_tol(&vs[j], d2.sqrt() + AlgoTools::d_tolerance());
                }
            }
        }
    }
}

fn is_based_on_plane(f: &Face) -> bool {
    let (Some(s), _) = bt::surface(f) else {
        return false;
    };
    match s.as_ref() {
        Surface::Plane(_) => true,
        Surface::RectangularTrimmed(rts) => matches!(rts.basis_surface().as_ref(), Surface::Plane(_)),
        _ => false,
    }
}
