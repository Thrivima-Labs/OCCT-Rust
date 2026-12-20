//! Port of `BOPAlgo_PaveFiller_11.cxx` (OCCT 8.0.2): `CheckSelfInterference`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use std::collections::{HashMap, HashSet};

use occt_topo::ShapeEnum;

use crate::bopalgo::options::AlertKind;
use crate::bopalgo::pave_filler::PaveFiller;

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::CheckSelfInterference`.
    pub(crate) fn check_self_interference(&mut self) {
        if self.arguments.len() == 1 {
            return;
        }
        let mut acquired_warnings = 0usize;
        {
            let ds = self.ds();
            let nb_r = ds.nb_ranges();
            for i in 0..nb_r {
                let r = *ds.range(i);
                let mut mcsi: HashMap<i32, HashSet<i32>> = HashMap::new();
                let mut cb_fence: HashSet<u64> = HashSet::new();

                for j in r.first()..=r.last() {
                    let si = ds.shape_info(j);
                    if !si.has_reference() {
                        continue;
                    }
                    match si.shape_type() {
                        ShapeEnum::Edge => {
                            if si.has_flag() {
                                continue;
                            }
                            let mut sub_s: HashSet<i32> = HashSet::new();
                            for &nv in si.sub_shapes() {
                                sub_s.insert(ds.get_same_domain_index(nv));
                            }
                            let lpb = ds.pave_blocks(j);
                            let analyze_v = lpb.len() > 1;
                            for pb in lpb {
                                if analyze_v {
                                    let (v0, v1) = pb.borrow().indices();
                                    for nv in [v0, v1] {
                                        if !r.contains(nv) && !sub_s.contains(&nv) {
                                            mcsi.entry(nv).or_default().insert(j);
                                        }
                                    }
                                }
                                if let Some(cb) = ds.common_block(pb) {
                                    if cb_fence.insert(cb.id()) {
                                        let mut cnt = 0usize;
                                        for pbcb in cb.borrow().pave_blocks() {
                                            let orig = pbcb.borrow().original_edge();
                                            if r.contains(orig) {
                                                cnt += 1;
                                            }
                                        }
                                        if cnt > 1 {
                                            acquired_warnings += 1;
                                        }
                                    }
                                }
                            }
                        }
                        ShapeEnum::Face => {
                            if let Some(fi) = ds.face_info(j) {
                                for vset in [fi.vertices_in(), fi.vertices_sc()] {
                                    for &nv in vset {
                                        mcsi.entry(nv).or_default().insert(j);
                                    }
                                }
                                for pbs in [fi.pave_blocks_in(), fi.pave_blocks_sc()] {
                                    for pb in pbs.iter() {
                                        let ne = pb.borrow().edge();
                                        if ne >= 0 {
                                            mcsi.entry(ne).or_default().insert(j);
                                        }
                                    }
                                }
                            }
                        }
                        _ => {}
                    }
                }

                for set in mcsi.values() {
                    if set.len() > 1 {
                        acquired_warnings += 1;
                    }
                }
            }
        }

        for _ in 0..acquired_warnings {
            self.options
                .add_warning(AlertKind::AcquiredSelfIntersection);
        }
    }
}
