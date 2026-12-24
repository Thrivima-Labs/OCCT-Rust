//! Port of `BOPAlgo_PaveFiller_9.cxx` (OCCT 8.0.2): `FillShrunkData`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use crate::shape_ext::ShapeExt;
use std::collections::HashSet;

use occt_inttools::ShrunkRange;
use occt_topo::ShapeEnum;

use crate::bopalgo::pave_filler::PaveFiller;
use crate::bopds::PaveBlockHandle;

impl PaveFiller {
    /// `BOPAlgo_PaveFiller::FillShrunkData(TopAbs_ShapeEnum, TopAbs_ShapeEnum)`.
    pub(crate) fn fill_shrunk_data_types(&mut self, t1: ShapeEnum, t2: ShapeEnum) {
        let pairs = {
            let (Some(ds), Some(iter)) = (&self.ds, &mut self.iterator) else {
                return;
            };
            iter.collect_pairs(ds, t1, t2)
        };
        if pairs.is_empty() {
            return;
        }

        let types = [t1, t2];
        let mut seen: HashSet<i32> = HashSet::new();
        let mut blocks: Vec<PaveBlockHandle> = Vec::new();
        let mut ranges: Vec<ShrunkRange> = Vec::new();

        for (n0, n1) in pairs {
            let ns = [n0, n1];
            for i in 0..2 {
                let ne = ns[i];
                if types[i] != ShapeEnum::Edge || !seen.insert(ne) {
                    continue;
                }
                if self.ds().shape_info(ne).has_flag() {
                    continue;
                }
                let pbs: Vec<PaveBlockHandle> = self.ds_mut().change_pave_blocks(ne).to_vec();
                let ds = self.ds();
                let Some(e) = ds.shape(ne).as_edge() else {
                    continue;
                };
                for pb in pbs {
                    let has_valid = {
                        let b = pb.borrow();
                        b.has_shrunk_data()
                    };
                    if has_valid && ds.is_valid_shrunk_data(&pb) {
                        continue;
                    }
                    let (nv1, nv2) = pb.borrow().indices();
                    let (pt1, pt2) = pb.borrow().range();
                    let (Some(v1), Some(v2)) = (
                        ds.shape(nv1).as_vertex(),
                        ds.shape(nv2).as_vertex(),
                    ) else {
                        continue;
                    };
                    let mut sr = ShrunkRange::new();
                    sr.set_data(e.clone(), pt1, pt2, v1, v2);
                    blocks.push(pb);
                    ranges.push(sr);
                }
            }
        }

        // The ranges do not depend on each other; OCCT works them out in parallel too.
        occt_parallel::map_mut(self.options.run_parallel(), false, &mut ranges, &mut (), || (), |_, _, sr| {
            let _ = sr.perform();
        });
        for (pb, sr) in blocks.iter().zip(&ranges) {
            self.analyze_shrunk_data(pb, sr);
        }
    }
}
