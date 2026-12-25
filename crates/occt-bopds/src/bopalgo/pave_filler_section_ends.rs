//! occt-rs addition (no OCCT 8.0.2 counterpart): after the pave filler, check that every section
//! edge ends where a section can end.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.
//!
//! A curve where two faces cross runs until it leaves one of them, and where it leaves, a boundary
//! edge of that face crosses the other face: the section edge ends on a split of that boundary edge
//! (or on an edge lying in the face, or on a section edge that carries the cut on). An end that is a
//! loose vertex in both faces although it sits on one face's boundary in that face's parameter space
//! means the junction was lost, typically because an input edge lies farther from its face than its
//! tolerance admits: the section stops at the boundary curve in (u, v) while the edge's own crossing
//! vertex lies elsewhere in space, and the faces' section loops cannot close. OCCT goes on, builds
//! faces with open section chains and reports success; here the filler fails instead (see
//! docs/STATUS.md, "Deliberate departures"). Loose ends inside both faces, as where tangent faces
//! leave a section in fragments, are left alone: nothing was to be joined there.

use std::collections::BTreeMap;

use crate::bopalgo::options::AlertKind;
use crate::bopalgo::pave_filler::PaveFiller;
use crate::bopds::IndexedPbSet;
use crate::shape_ext::ShapeExt;

impl PaveFiller {
    pub(crate) fn check_section_ends(&mut self) {
        let mut degrees: BTreeMap<i32, BTreeMap<i32, usize>> = BTreeMap::new();
        let mut candidates: Vec<(i32, i32, i32)> = Vec::new();
        for ff in self.ds().interf_ff() {
            let (nf1, nf2) = ff.indices();
            for curve in ff.curves() {
                for pb in curve.pave_blocks() {
                    let (has_edge, (nv1, nv2)) = {
                        let b = pb.borrow();
                        (b.has_edge(), b.indices())
                    };
                    if !has_edge {
                        continue;
                    }
                    for nv in [nv1, nv2] {
                        let free_in =
                            |nf: i32, degrees: &mut BTreeMap<i32, BTreeMap<i32, usize>>| {
                                let d = degrees
                                    .entry(nf)
                                    .or_insert_with(|| self.face_vertex_degrees(nf));
                                d.get(&nv).copied().unwrap_or(0) <= 1
                            };
                        if free_in(nf1, &mut degrees) && free_in(nf2, &mut degrees) {
                            candidates.push((nv, nf1, nf2));
                        }
                    }
                }
            }
        }
        candidates.sort_unstable();
        candidates.dedup();
        for (nv, nf1, nf2) in candidates {
            if self.on_face_boundary_in_uv(nv, nf1) || self.on_face_boundary_in_uv(nv, nf2) {
                self.options.add_error(AlertKind::SectionEndsInsideFaces);
                return;
            }
        }
    }

    /// Whether vertex `nv`, projected on face `nf`'s surface, classifies ON the face's boundary.
    fn on_face_boundary_in_uv(&mut self, nv: i32, nf: i32) -> bool {
        let (Some(v), Some(f)) = (
            self.ds().shape(nv).as_vertex(),
            self.ds().shape(nf).as_face(),
        ) else {
            return false;
        };
        let p = occt_topo::brep::tool::pnt(&v);
        let Ok(Some((u, w, _, _))) = self.context.project_point_on_face(&p, &f) else {
            return false;
        };
        matches!(
            self.context
                .state_point_face(&f, &occt_gp::Pnt2d::new(u, w)),
            Ok(occt_topo::State::On)
        )
    }

    /// How many edges of face `nf` (splits of its boundary, edges lying in it, section edges) end at
    /// each vertex; a closed edge counts twice at its vertex.
    fn face_vertex_degrees(&self, nf: i32) -> BTreeMap<i32, usize> {
        let ds = self.ds();
        let mut pbs = IndexedPbSet::new();
        let mut verts = std::collections::BTreeSet::new();
        ds.face_info_on(nf, &mut pbs, &mut verts);
        if let Some(fi) = ds.face_info(nf) {
            for pb in fi.pave_blocks_in().iter().chain(fi.pave_blocks_sc().iter()) {
                pbs.add(ds.real_pave_block(pb));
            }
        }
        let mut deg: BTreeMap<i32, usize> = BTreeMap::new();
        for pb in pbs.iter() {
            let (a, b) = pb.borrow().indices();
            *deg.entry(a).or_default() += 1;
            *deg.entry(b).or_default() += 1;
        }
        deg
    }
}
