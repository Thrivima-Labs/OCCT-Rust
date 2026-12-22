//! Intf_InterferencePolygon2d (the two-polygon constructor / Perform), Intf_SectionPoint and Intf_TangentZone, as
//! IntPatch_RstInt uses them through IntPatch_SearchPnt. A copy of the private port in
//! `occt-int2d/src/poly_poly.rs` (verified there), made generic over this crate's [`Polygon2d`] trait.

use crate::intpatch::poly::Polygon2d;
use occt_gp::{Pnt2d, XY};
use occt_math::epsilon;

const PRCANG: f64 = 1.0e-12; // Precision::Angular()


// ------------------------------------------------------------------------------------------------------------
// Intf_SectionPoint, Intf_TangentZone

/// Intf_PIType (EXTERNAL < FACE < EDGE < VERTEX).
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum PIType {
    External,
    Edge,
    Vertex,
}

/// Intf_SectionPoint built by the 2D constructor (IndexO1 = IndexT1 = 0).
#[derive(Clone, Copy, Debug)]
pub(crate) struct SectionPoint {
    pnt: Pnt2d,
    dimen_obje: PIType,
    index_o2: i32,
    param_obje: f64,
    dimen_tool: PIType,
    index_t2: i32,
    param_tool: f64,
    incide: f64,
}

impl SectionPoint {
    #[allow(clippy::too_many_arguments)]
    fn new(pnt: Pnt2d, d1: PIType, a1: i32, p1: f64, d2: PIType, a2: i32, p2: f64, incid: f64) -> Self {
        SectionPoint {
            pnt,
            dimen_obje: d1,
            index_o2: a1,
            param_obje: p1,
            dimen_tool: d2,
            index_t2: a2,
            param_tool: p2,
            incide: incid,
        }
    }
    #[inline]
    pub(crate) fn param_on_first(&self) -> f64 {
        (self.index_o2 - 1) as f64 + self.param_obje
    }
    #[inline]
    pub(crate) fn param_on_second(&self) -> f64 {
        (self.index_t2 - 1) as f64 + self.param_tool
    }
    #[inline]
    fn is_equal(&self, o: &SectionPoint) -> bool {
        self.dimen_obje == o.dimen_obje
            && self.index_o2 == o.index_o2
            && self.dimen_tool == o.dimen_tool
            && self.index_t2 == o.index_t2
    }
}

#[derive(Clone, Debug)]
struct TangentZone {
    result: Vec<SectionPoint>,
    first_min: f64,
    first_max: f64,
    second_min: f64,
    second_max: f64,
}

impl TangentZone {
    fn new() -> Self {
        TangentZone {
            result: Vec::new(),
            first_min: f64::MAX,
            second_min: f64::MAX,
            first_max: -f64::MAX,
            second_max: -f64::MAX,
        }
    }
    fn update(&mut self, pi: &SectionPoint) {
        if self.first_min > pi.param_on_first() {
            self.first_min = pi.param_on_first();
        }
        if self.second_min > pi.param_on_second() {
            self.second_min = pi.param_on_second();
        }
        if self.first_max < pi.param_on_first() {
            self.first_max = pi.param_on_first();
        }
        if self.second_max < pi.param_on_second() {
            self.second_max = pi.param_on_second();
        }
    }
    fn append(&mut self, pi: SectionPoint) {
        self.result.push(pi);
        self.update(&pi);
    }
    fn append_zone(&mut self, tzi: &TangentZone) {
        for p in &tzi.result {
            self.polygon_insert(*p);
        }
    }
    fn polygon_insert(&mut self, pi: SectionPoint) {
        if self.result.is_empty() {
            self.append(pi);
            return;
        }
        if pi.param_on_first() >= self.first_max {
            self.append(pi);
        } else if pi.param_on_first() >= self.first_min {
            self.result.insert(0, pi);
            self.update(&pi);
        } else {
            self.append(pi);
        }
    }
    fn range_contains(&self, p: &SectionPoint) -> bool {
        self.first_min <= p.param_on_first()
            && p.param_on_first() <= self.first_max
            && self.second_min <= p.param_on_second()
            && p.param_on_second() <= self.second_max
    }
    fn has_common_range(&self, o: &TangentZone) -> bool {
        let (a1, b1, a2, b2) = (self.first_min, self.first_max, self.second_min, self.second_max);
        let (c1, d1, c2, d2) = (o.first_min, o.first_max, o.second_min, o.second_max);
        ((c1 <= a1 && a1 <= d1) || (c1 <= b1 && b1 <= d1) || (a1 <= c1 && c1 <= b1))
            && ((c2 <= a2 && a2 <= d2) || (c2 <= b2 && b2 <= d2) || (a2 <= c2 && c2 <= b2))
    }
}

// ------------------------------------------------------------------------------------------------------------
// Intf_InterferencePolygon2d (two polygons)

pub(crate) struct InterferencePolygon2d {
    spoins: Vec<SectionPoint>,
    tzones: Vec<TangentZone>,
    tolerance: f64,
}

impl InterferencePolygon2d {
    pub(crate) fn new(o1: &dyn Polygon2d, o2: &dyn Polygon2d) -> Self {
        let mut s = InterferencePolygon2d { spoins: Vec::new(), tzones: Vec::new(), tolerance: 0.0 };
        if !o1.bounding().is_out(o2.bounding()) {
            s.tolerance = o1.deflection_over_estimation() + o2.deflection_over_estimation();
            if s.tolerance == 0.0 {
                s.tolerance = epsilon(1000.0);
            }
            s.interference(o1, o2);
            s.clean();
        }
        s
    }

    fn interference(&mut self, o1: &dyn Polygon2d, o2: &dyn Polygon2d) {
        let n1 = o1.nb_segments();
        let n2 = o2.nb_segments();
        if n1 <= 0 || n2 <= 0 {
            return;
        }
        let Ok((o1_x0, o1_y0, o1_x1, o1_y1)) = o1.bounding().get() else {
            return;
        };
        let Ok((o2_x0, o2_y0, o2_x1, o2_y1)) = o2.bounding().get() else {
            return;
        };
        let d1 = o1.deflection_over_estimation();
        let d2 = o2.deflection_over_estimation();

        // Precompute `o2` segments and enlarged AABBs once (filtering against `o1.bounding()`),
        // preserving exact ascending `i2` order for 0-ULP identity.
        struct Seg2 {
            idx: i32,
            p0: Pnt2d,
            p1: Pnt2d,
            x0: f64,
            y0: f64,
            x1: f64,
            y1: f64,
        }
        let mut segs2: Vec<Seg2> = Vec::with_capacity(n2 as usize);
        for i2 in 1..=n2 {
            let (p2b, p2e) = o2.segment(i2);
            let x0 = p2b.x().min(p2e.x()) - d2;
            let x1 = p2b.x().max(p2e.x()) + d2;
            let y0 = p2b.y().min(p2e.y()) - d2;
            let y1 = p2b.y().max(p2e.y()) + d2;
            if x1 < o1_x0 || o1_x1 < x0 || y1 < o1_y0 || o1_y1 < y0 {
                continue;
            }
            segs2.push(Seg2 { idx: i2, p0: p2b, p1: p2e, x0, y0, x1, y1 });
        }
        if segs2.is_empty() {
            return;
        }

        // Build 2-level contiguous chunk AABBs (leaf chunks of 8, super-chunks of 64) when `segs2`
        // is large so non-overlapping ranges skip in O(1) while strictly keeping ascending `i2` order.
        const CHUNK: usize = 8;
        const SUPER: usize = 8; // 8 * 8 = 64 segments per super-chunk
        let use_chunks = segs2.len() > 24;
        let mut chunks: Vec<[f64; 4]> = Vec::new();
        let mut supers: Vec<[f64; 4]> = Vec::new();
        if use_chunks {
            for ch in segs2.chunks(CHUNK) {
                let mut b = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
                for s in ch {
                    if s.x0 < b[0] { b[0] = s.x0; }
                    if s.y0 < b[1] { b[1] = s.y0; }
                    if s.x1 > b[2] { b[2] = s.x1; }
                    if s.y1 > b[3] { b[3] = s.y1; }
                }
                chunks.push(b);
            }
            for sc in chunks.chunks(SUPER) {
                let mut b = [f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];
                for c in sc {
                    if c[0] < b[0] { b[0] = c[0]; }
                    if c[1] < b[1] { b[1] = c[1]; }
                    if c[2] > b[2] { b[2] = c[2]; }
                    if c[3] > b[3] { b[3] = c[3]; }
                }
                supers.push(b);
            }
        }

        for i1 in 1..=n1 {
            let (p1b, p1e) = o1.segment(i1);
            let x0 = p1b.x().min(p1e.x()) - d1;
            let x1 = p1b.x().max(p1e.x()) + d1;
            let y0 = p1b.y().min(p1e.y()) - d1;
            let y1 = p1b.y().max(p1e.y()) + d1;
            if x1 < o2_x0 || o2_x1 < x0 || y1 < o2_y0 || o2_y1 < y0 {
                continue;
            }
            if !use_chunks {
                for s in &segs2 {
                    if !(x1 < s.x0 || s.x1 < x0 || y1 < s.y0 || s.y1 < y0) {
                        self.intersect(i1, s.idx, &p1b, &p1e, &s.p0, &s.p1);
                    }
                }
            } else {
                for (si, sb) in supers.iter().enumerate() {
                    if x1 < sb[0] || sb[2] < x0 || y1 < sb[1] || sb[3] < y0 {
                        continue;
                    }
                    let c_start = si * SUPER;
                    let c_end = (c_start + SUPER).min(chunks.len());
                    for ci in c_start..c_end {
                        let cb = chunks[ci];
                        if x1 < cb[0] || cb[2] < x0 || y1 < cb[1] || cb[3] < y0 {
                            continue;
                        }
                        let s_start = ci * CHUNK;
                        let s_end = (s_start + CHUNK).min(segs2.len());
                        for s in &segs2[s_start..s_end] {
                            if !(x1 < s.x0 || s.x1 < x0 || y1 < s.y0 || s.y1 < y0) {
                                self.intersect(i1, s.idx, &p1b, &p1e, &s.p0, &s.p1);
                            }
                        }
                    }
                }
            }
        }
    }

    fn clean(&mut self) {
        let nb_it = self.tzones.len() as i32;
        let mut decal = 0i32;
        // Only1Seg is declared once, outside the loop, and only reset in one branch (as in OCCT).
        let mut only1seg = false;
        for ltz in 1..=nb_it {
            let z = (ltz - decal) as usize - 1;
            let mut tsp = 0usize;
            let mut tsps = 0usize;
            let delta1 = self.tzones[z].first_max - self.tzones[z].first_min;
            let delta2 = self.tzones[z].second_max - self.tzones[z].second_min;
            if delta1 < 1.0 && delta2 < 1.0 {
                only1seg = true;
            }
            if delta1 == 0.0 || delta2 == 0.0 {
                only1seg = true;
            }
            let npts = self.tzones[z].result.len();
            for lpi in 1..=npts {
                let pi1 = &self.tzones[z].result[lpi - 1];
                if pi1.incide <= PRCANG {
                    tsp = 0;
                    tsps = 0;
                    break;
                }
                let dim1 = pi1.dimen_obje;
                let dim2 = pi1.dimen_tool;
                if dim1 == PIType::Edge && dim2 == PIType::Edge {
                    tsps = 0;
                    if tsp > 0 {
                        tsp = 0;
                        only1seg = false;
                        break;
                    }
                    tsp = lpi;
                } else if dim1 != PIType::External && dim2 != PIType::External {
                    tsps = lpi;
                }
            }
            if tsp > 0 {
                let p = self.tzones[z].result[tsp - 1];
                self.spoins.push(p);
                self.tzones.remove(z);
                decal += 1;
            } else if only1seg && tsps != 0 {
                let p = self.tzones[z].result[tsps - 1];
                self.spoins.push(p);
                self.tzones.remove(z);
                decal += 1;
            }
        }
        let nb_it = self.spoins.len() as i32;
        let mut decal = 0i32;
        for lpi in 1..=nb_it {
            let k = (lpi - decal) as usize - 1;
            for ltz in 0..self.tzones.len() {
                if self.tzones[ltz].range_contains(&self.spoins[k]) {
                    self.spoins.remove(k);
                    decal += 1;
                    break;
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn intersect(&mut self, i_obje1: i32, i_obje2: i32, beg_o: &Pnt2d, end_o: &Pnt2d, beg_t: &Pnt2d, end_t: &Pnt2d) {
        let tolerance = self.tolerance;
        let mut nbpi: usize = 0;
        // OCCT's arrays hold 8 doubles, indexed from 1; a little slack keeps the rare 8th entry in bounds.
        let mut par_o = [0.0f64; 10];
        let mut par_t = [0.0f64; 10];
        let mut the_pi: Vec<SectionPoint> = Vec::new();
        let seg_t: XY = end_t.xy() - beg_t.xy();
        let seg_o: XY = end_o.xy() - beg_o.xy();
        let lg_t = seg_t.dot(seg_t).sqrt();
        if lg_t <= 0.0 {
            return;
        }
        let lg_o = seg_o.dot(seg_o).sqrt();
        if lg_o <= 0.0 {
            return;
        }
        let sig_ps = if seg_o.dot(seg_t) > 0.0 { 1.0 } else { -1.0 };
        let floatgap = epsilon(lg_o + lg_t);
        let sin_teta = (seg_o.cross_magnitude(seg_t) / lg_o) / lg_t;
        let mut ray_intf = 0.0;
        if sin_teta > 0.0 {
            ray_intf = tolerance / sin_teta;
        }
        use PIType::{Edge, External, Vertex};
        let db_ot = (beg_o.xy() - beg_t.xy()).crossed(seg_t) / lg_t;
        let db_obt = beg_o.distance(beg_t);
        let db_oet = beg_o.distance(end_t);
        if db_ot.abs() <= tolerance {
            if db_obt <= tolerance {
                nbpi += 1;
                par_o[nbpi] = 0.0;
                par_t[nbpi] = 0.0;
                the_pi.push(SectionPoint::new(*beg_o, Vertex, i_obje1, 0.0, Vertex, i_obje2, 0.0, sin_teta));
            }
            if db_oet <= tolerance {
                nbpi += 1;
                par_o[nbpi] = 0.0;
                par_t[nbpi] = 1.0;
                the_pi.push(SectionPoint::new(*beg_o, Vertex, i_obje1, 0.0, Vertex, i_obje2 + 1, 0.0, sin_teta));
            }
            if db_obt > tolerance && db_oet > tolerance && db_obt + db_oet <= (lg_t + tolerance) {
                nbpi += 1;
                par_o[nbpi] = 0.0;
                par_t[nbpi] = db_obt / lg_t;
                the_pi.push(SectionPoint::new(*beg_o, Vertex, i_obje1, 0.0, Edge, i_obje2, par_t[nbpi], sin_teta));
            }
        }
        let de_ot = (end_o.xy() - beg_t.xy()).crossed(seg_t) / lg_t;
        let de_obt = end_o.distance(beg_t);
        let de_oet = end_o.distance(end_t);
        if de_ot.abs() <= tolerance {
            if de_obt <= tolerance {
                nbpi += 1;
                par_o[nbpi] = 1.0;
                par_t[nbpi] = 0.0;
                the_pi.push(SectionPoint::new(*end_o, Vertex, i_obje1 + 1, 0.0, Vertex, i_obje2, 0.0, sin_teta));
            }
            if de_oet <= tolerance {
                nbpi += 1;
                par_o[nbpi] = 1.0;
                par_t[nbpi] = 1.0;
                the_pi.push(SectionPoint::new(*end_o, Vertex, i_obje1 + 1, 0.0, Vertex, i_obje2 + 1, 0.0, sin_teta));
            }
            if de_obt > tolerance && de_oet > tolerance && de_obt + de_oet <= (lg_t + tolerance) {
                nbpi += 1;
                par_o[nbpi] = 1.0;
                par_t[nbpi] = de_obt / lg_t;
                the_pi.push(SectionPoint::new(
                    *end_o,
                    Vertex,
                    i_obje1 + 1,
                    0.0,
                    Edge,
                    i_obje2,
                    par_t[nbpi],
                    sin_teta,
                ));
            }
        }
        let db_to = (beg_t.xy() - beg_o.xy()).crossed(seg_o) / lg_o;
        if db_to.abs() <= tolerance && db_obt > tolerance && de_obt > tolerance && db_obt + de_obt <= (lg_o + tolerance)
        {
            nbpi += 1;
            par_o[nbpi] = db_obt / lg_o;
            par_t[nbpi] = 0.0;
            the_pi.push(SectionPoint::new(*beg_t, Edge, i_obje1, par_o[nbpi], Vertex, i_obje2, 0.0, sin_teta));
        }
        let de_to = (end_t.xy() - beg_o.xy()).crossed(seg_o) / lg_o;
        if de_to.abs() <= tolerance && db_oet > tolerance && de_oet > tolerance && db_oet + de_oet <= (lg_o + tolerance)
        {
            nbpi += 1;
            par_o[nbpi] = db_oet / lg_o;
            par_t[nbpi] = 1.0;
            the_pi.push(SectionPoint::new(*end_t, Edge, i_obje1, par_o[nbpi], Vertex, i_obje2 + 1, 0.0, sin_teta));
        }

        let mut edge_sp = false;
        let mut par_osp = 0.0;
        let mut par_tsp = 0.0;
        let pnt_at = |t: f64| Pnt2d::new(beg_o.x() + (seg_o.x * t), beg_o.y() + (seg_o.y * t));
        if (db_ot - de_ot).abs() > floatgap && (db_to - de_to).abs() > floatgap {
            par_osp = db_ot / (db_ot - de_ot);
            par_tsp = db_to / (db_to - de_to);
            if db_ot * de_ot <= 0.0 && db_to * de_to <= 0.0 {
                edge_sp = true;
            } else if nbpi == 0 {
                return;
            }
            if nbpi == 0 && sin_teta > PRCANG {
                nbpi += 1;
                par_o[nbpi] = par_osp;
                par_t[nbpi] = par_tsp;
                the_pi.push(SectionPoint::new(pnt_at(par_osp), Edge, i_obje1, par_osp, Edge, i_obje2, par_tsp, sin_teta));
            } else if ray_intf >= tolerance {
                let delta_o = ray_intf / lg_o;
                let delta_t = ray_intf / lg_t;
                let mut par_odeb = par_osp - delta_o;
                let mut par_ofin = par_osp + delta_o;
                let mut par_tdeb = par_tsp - sig_ps * delta_t;
                let mut par_tfin = par_tsp + sig_ps * delta_t;
                if nbpi == 0 {
                    par_o[1] = par_odeb;
                    par_o[2] = par_ofin;
                    par_t[1] = par_tdeb;
                    par_t[2] = par_tfin;
                    while nbpi < 2 {
                        nbpi += 1;
                        the_pi.push(SectionPoint::new(
                            pnt_at(par_o[nbpi]),
                            External,
                            i_obje1,
                            par_o[nbpi],
                            External,
                            i_obje2,
                            par_t[nbpi],
                            sin_teta,
                        ));
                    }
                } else if nbpi == 1 {
                    let mut ok = true;
                    if 0.0 < par_odeb && par_odeb < 1.0 && 0.0 < par_tdeb && par_tdeb < 1.0 {
                        par_o[nbpi + 1] = par_odeb;
                        par_t[nbpi + 1] = par_tdeb;
                    } else if 0.0 < par_ofin && par_ofin < 1.0 && 0.0 < par_tfin && par_tfin < 1.0 {
                        par_o[nbpi + 1] = par_ofin;
                        par_t[nbpi + 1] = par_tfin;
                    } else {
                        ok = false;
                    }
                    if ok {
                        let p = pnt_at(par_o[nbpi + 1]);
                        if the_pi[0].pnt.distance(&p) >= (tolerance / 4.0) {
                            nbpi += 1;
                            the_pi.push(SectionPoint::new(
                                p,
                                External,
                                i_obje1,
                                par_o[nbpi],
                                External,
                                i_obje2,
                                par_t[nbpi],
                                sin_teta,
                            ));
                        }
                    }
                } else {
                    let mut par_omin = par_o[1];
                    let mut par_omax = par_o[1];
                    let mut par_tmin = par_t[1];
                    let mut par_tmax = par_t[1];
                    for i in 2..=nbpi {
                        par_omin = par_omin.min(par_o[i]);
                        par_omax = par_omax.max(par_o[i]);
                        par_tmin = par_tmin.min(par_t[i]);
                        par_tmax = par_tmax.max(par_t[i]);
                    }
                    if par_odeb < 0.0 {
                        let delta = -par_odeb;
                        par_odeb = 0.0;
                        par_tdeb += sig_ps * (delta * (delta_t / delta_o));
                    }
                    if par_ofin > 1.0 {
                        let delta = par_ofin - 1.0;
                        par_ofin = 1.0;
                        par_tfin -= sig_ps * (delta * (delta_t / delta_o));
                    }
                    if sig_ps > 0.0 {
                        if par_tdeb < 0.0 {
                            let delta = -par_tdeb;
                            par_tdeb = 0.0;
                            par_odeb += delta * (delta_o / delta_t);
                        }
                        if par_tfin > 1.0 {
                            let delta = par_tfin - 1.0;
                            par_tfin = 1.0;
                            par_ofin -= delta * (delta_o / delta_t);
                        }
                    } else {
                        if par_tdeb > 1.0 {
                            let delta = par_tdeb - 1.0;
                            par_tdeb = 1.0;
                            par_odeb += delta * (delta_o / delta_t);
                        }
                        if par_tfin < 0.0 {
                            let delta = -par_tfin;
                            par_tfin = 0.0;
                            par_ofin -= delta * (delta_o / delta_t);
                        }
                    }
                    if (par_odeb < par_omin && par_omin > 0.0)
                        || (sig_ps > 0.0 && par_tdeb < par_tmin && par_tmin > 0.0)
                        || (sig_ps < 0.0 && par_tdeb > par_tmax && par_tmax < 1.0)
                    {
                        nbpi += 1;
                        par_o[nbpi] = 0.0f64.max(1.0f64.min(par_odeb));
                        par_t[nbpi] = 0.0f64.max(1.0f64.min(par_tdeb));
                        the_pi.push(SectionPoint::new(
                            pnt_at(par_o[nbpi]),
                            External,
                            i_obje1,
                            par_o[nbpi],
                            External,
                            i_obje2,
                            par_t[nbpi],
                            sin_teta,
                        ));
                    }
                    if (par_ofin > par_omax && par_omax < 1.0)
                        || (sig_ps < 0.0 && par_tfin < par_tmin && par_tmin > 0.0)
                        || (sig_ps > 0.0 && par_tfin > par_tmax && par_tmax < 1.0)
                    {
                        nbpi += 1;
                        par_o[nbpi] = 1.0f64.min(0.0f64.max(par_ofin));
                        par_t[nbpi] = 1.0f64.min(0.0f64.max(par_tfin));
                        the_pi.push(SectionPoint::new(
                            pnt_at(par_o[nbpi]),
                            External,
                            i_obje1,
                            par_o[nbpi],
                            External,
                            i_obje2,
                            par_t[nbpi],
                            sin_teta,
                        ));
                    }
                }
            }
        }

        // Near-duplicate removal shifts the points but not parO/parT, and leaves the sequence's length (as in
        // OCCT).
        loop {
            let mut suppr = false;
            let mut i = 2;
            while !suppr && i <= nbpi {
                let d = the_pi[i - 1].pnt.distance(&the_pi[i - 2].pnt) * 50.0;
                if d < lg_t && d < lg_o {
                    for j in i..nbpi {
                        the_pi[j - 1] = the_pi[j];
                    }
                    nbpi -= 1;
                    suppr = true;
                }
                i += 1;
            }
            if !suppr {
                break;
            }
        }

        if nbpi == 1 {
            if edge_sp {
                // (OCCT also stores parOSP/parTSP in parO[1]/parT[1], never read afterwards.)
                the_pi[0] = SectionPoint::new(pnt_at(par_osp), Edge, i_obje1, par_osp, Edge, i_obje2, par_tsp, sin_teta);
            }
            let contains = self.spoins.iter().any(|s| the_pi[0].is_equal(s));
            if !contains {
                self.spoins.push(the_pi[0]);
            }
        } else if nbpi >= 2 {
            let mut tz = TangentZone::new();
            if nbpi == 2 {
                tz.polygon_insert(the_pi[0]);
                tz.polygon_insert(the_pi[1]);
            } else {
                let mut lmin = 1;
                let mut lmax = 1;
                for lpj in 2..=nbpi {
                    if par_o[lpj] < par_o[lmin] {
                        lmin = lpj;
                    } else if par_o[lpj] > par_o[lmax] {
                        lmax = lpj;
                    }
                }
                tz.polygon_insert(the_pi[lmin - 1]);
                tz.polygon_insert(the_pi[lmax - 1]);
                let mut ltmin = 1;
                let mut ltmax = 1;
                for lpj in 2..=nbpi {
                    if par_t[lpj] < par_t[ltmin] {
                        ltmin = lpj;
                    } else if par_t[lpj] > par_t[ltmax] {
                        ltmax = lpj;
                    }
                }
                if ltmin != lmin && ltmin != lmax {
                    tz.polygon_insert(the_pi[ltmin - 1]);
                }
                if ltmax != lmin && ltmax != lmax {
                    tz.polygon_insert(the_pi[ltmax - 1]);
                }
            }
            if edge_sp {
                tz.polygon_insert(SectionPoint::new(
                    pnt_at(par_osp),
                    Edge,
                    i_obje1,
                    par_osp,
                    Edge,
                    i_obje2,
                    par_tsp,
                    sin_teta,
                ));
            }
            let lindex: Vec<usize> =
                (0..self.tzones.len()).filter(|&k| tz.has_common_range(&self.tzones[k])).collect();
            if lindex.is_empty() {
                self.tzones.push(tz);
            } else {
                let first = lindex[0];
                self.tzones[first].append_zone(&tz);
                for (decal, &index) in lindex[1..].iter().enumerate() {
                    let z = self.tzones.remove(index - decal);
                    self.tzones[first].append_zone(&z);
                }
            }
        }
    }

    /// NbSectionPoints()
    pub(crate) fn nb_section_points(&self) -> i32 {
        self.spoins.len() as i32
    }
    /// PntValue(Index), 1-based.
    pub(crate) fn pnt_value(&self, index: i32) -> &SectionPoint {
        &self.spoins[(index - 1) as usize]
    }
}
