//! Port of `ShapeAnalysis_WireOrder.{hxx,cxx}`.

use occt_gp::{Pnt, Pnt2d, precision, XY, XYZ};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ModeType {
    Mode3D,
    Mode2D,
    ModeBoth,
}

#[inline]
fn dist_abs(v1: XYZ, v2: XYZ) -> f64 {
    (v1.x() - v2.x()).abs() + (v1.y() - v2.y()).abs() + (v1.z() - v2.z()).abs()
}

/// `ShapeAnalysis_WireOrder`: analyzes and reorders edges of a wire based on endpoint proximity
/// in 3D, 2D, or both.
///
/// Indices passed to [`WireOrder::ordered`], [`WireOrder::xyz`], [`WireOrder::xy`],
/// [`WireOrder::gap`], [`WireOrder::chain`], and [`WireOrder::couple`] are 1-based, matching OCCT.
#[derive(Clone, Debug)]
pub struct WireOrder {
    xyz: Vec<XYZ>,
    xy: Vec<XY>,
    ord: Option<Vec<i32>>,
    chains: Option<Vec<i32>>,
    couples: Option<Vec<i32>>,
    tol: f64,
    gap: f64,
    stat: i32,
    keep_loops: bool,
    mode: ModeType,
}

impl Default for WireOrder {
    fn default() -> Self {
        Self::new()
    }
}

impl WireOrder {
    pub fn new() -> Self {
        Self {
            xyz: Vec::new(),
            xy: Vec::new(),
            ord: None,
            chains: None,
            couples: None,
            tol: precision::confusion(),
            gap: 0.0,
            stat: 0,
            keep_loops: false,
            mode: ModeType::Mode3D,
        }
    }

    pub fn with_mode(mode_3d: bool, tolerance: f64, mode_both: bool) -> Self {
        let mode = if mode_both {
            ModeType::ModeBoth
        } else if mode_3d {
            ModeType::Mode3D
        } else {
            ModeType::Mode2D
        };
        Self {
            xyz: Vec::new(),
            xy: Vec::new(),
            ord: None,
            chains: None,
            couples: None,
            tol: tolerance,
            gap: 0.0,
            stat: 0,
            keep_loops: false,
            mode,
        }
    }

    pub fn set_mode(&mut self, mode_3d: bool, tolerance: f64, mode_both: bool) {
        let new_mode = if mode_both {
            ModeType::ModeBoth
        } else if mode_3d {
            ModeType::Mode3D
        } else {
            ModeType::Mode2D
        };
        if self.mode != new_mode {
            self.clear();
        }
        self.mode = new_mode;
        self.ord = None;
        self.stat = 0;
        self.gap = 0.0;
        self.tol = if tolerance > 0.0 { tolerance } else { 1.0e-8 };
    }

    pub fn tolerance(&self) -> f64 {
        self.tol
    }

    pub fn clear(&mut self) {
        self.xyz.clear();
        self.xy.clear();
        self.stat = 0;
        self.gap = 0.0;
    }

    pub fn add_3d(&mut self, start3d: XYZ, end3d: XYZ) {
        if self.mode == ModeType::Mode3D {
            self.xyz.push(start3d);
            self.xyz.push(end3d);
        }
    }

    pub fn add_2d(&mut self, start2d: XY, end2d: XY) {
        if self.mode == ModeType::Mode2D {
            self.xyz.push(XYZ::new(start2d.x(), start2d.y(), 0.0));
            self.xyz.push(XYZ::new(end2d.x(), end2d.y(), 0.0));
        }
    }

    pub fn add_both(&mut self, start3d: XYZ, end3d: XYZ, start2d: XY, end2d: XY) {
        if self.mode == ModeType::ModeBoth {
            self.xyz.push(start3d);
            self.xyz.push(end3d);
            self.xy.push(start2d);
            self.xy.push(end2d);
        }
    }

    pub fn nb_edges(&self) -> i32 {
        (self.xyz.len() / 2) as i32
    }

    pub fn keep_loops_mode(&self) -> bool {
        self.keep_loops
    }

    pub fn set_keep_loops_mode(&mut self, mode: bool) {
        self.keep_loops = mode;
    }

    pub fn perform(&mut self, _closed: bool) {
        self.stat = 0;
        let nb_edges = self.nb_edges() as usize;
        if nb_edges == 0 {
            return;
        }
        let mut ord = vec![0i32; nb_edges];
        let mut edge_seq: Vec<i32> = Vec::new();
        let mut loops: Vec<Vec<i32>> = Vec::new();

        let mut begins3d = Vec::with_capacity(nb_edges);
        let mut ends3d = Vec::with_capacity(nb_edges);
        let mut begins2d = Vec::with_capacity(nb_edges);
        let mut ends2d = Vec::with_capacity(nb_edges);
        for i in 0..nb_edges {
            begins3d.push(self.xyz[2 * i]);
            ends3d.push(self.xyz[2 * i + 1]);
            if self.mode == ModeType::ModeBoth {
                begins2d.push(self.xy[2 * i]);
                ends2d.push(self.xy[2 * i + 1]);
            }
        }

        let mut is_edge_used = vec![false; nb_edges];
        let tol2 = precision::square_confusion();
        let tol_p2 = precision::square_p_confusion();

        is_edge_used[0] = true;
        let mut first_pnt3d = Pnt::from_xyz(begins3d[0]);
        let mut last_pnt3d = Pnt::from_xyz(ends3d[0]);
        let mut first_pnt2d = Pnt2d::new(0.0, 0.0);
        let mut last_pnt2d = Pnt2d::new(0.0, 0.0);
        if self.mode == ModeType::ModeBoth {
            first_pnt2d = Pnt2d::from_xy(begins2d[0]);
            last_pnt2d = Pnt2d::from_xy(ends2d[0]);
        }
        edge_seq.push(1);

        loop {
            let mut best_joint_type = 3i32;
            let mut best_min3d = precision::REAL_LAST;
            let mut best_edge_num = 0usize; // 1-based
            let mut is_found = false;
            let mut is_connected = false;

            for i in 0..nb_edges {
                if is_edge_used[i] {
                    continue;
                }
                let seq_tail_edge_head = last_pnt3d.square_distance(&Pnt::from_xyz(begins3d[i]));
                let seq_tail_edge_tail = last_pnt3d.square_distance(&Pnt::from_xyz(ends3d[i]));
                let seq_head_edge_tail = first_pnt3d.square_distance(&Pnt::from_xyz(ends3d[i]));
                let seq_head_edge_head = first_pnt3d.square_distance(&Pnt::from_xyz(begins3d[i]));

                let (tail_joint_type, min_dist_to_tail) = if seq_tail_edge_head <= seq_tail_edge_tail {
                    (0, seq_tail_edge_head)
                } else {
                    (2, seq_tail_edge_tail)
                };
                let (head_joint_type, min_dist_to_head) = if seq_head_edge_tail <= seq_head_edge_head {
                    (1, seq_head_edge_tail)
                } else {
                    (3, seq_head_edge_head)
                };

                let (mut cur_joint_type, cur_min) = if (min_dist_to_tail - min_dist_to_head).abs() < tol2 {
                    if tail_joint_type < head_joint_type {
                        (tail_joint_type, min_dist_to_tail)
                    } else {
                        (head_joint_type, min_dist_to_head)
                    }
                } else if min_dist_to_tail <= min_dist_to_head {
                    (tail_joint_type, min_dist_to_tail)
                } else {
                    (head_joint_type, min_dist_to_head)
                };

                if self.mode == ModeType::ModeBoth {
                    let mut mask3d = 0i32;
                    let mut mask2d = 0i32;
                    if seq_tail_edge_head < tol2 {
                        mask3d |= 1 << 0;
                    }
                    if seq_tail_edge_tail < tol2 {
                        mask3d |= 1 << 2;
                    }
                    if seq_head_edge_tail < tol2 {
                        mask3d |= 1 << 1;
                    }
                    if seq_head_edge_head < tol2 {
                        mask3d |= 1 << 3;
                    }
                    let steh2 = last_pnt2d.square_distance(&Pnt2d::from_xy(begins2d[i]));
                    let stet2 = last_pnt2d.square_distance(&Pnt2d::from_xy(ends2d[i]));
                    let shet2 = first_pnt2d.square_distance(&Pnt2d::from_xy(ends2d[i]));
                    let sheh2 = first_pnt2d.square_distance(&Pnt2d::from_xy(begins2d[i]));
                    if steh2 < tol_p2 {
                        mask2d |= 1 << 0;
                    }
                    if stet2 < tol_p2 {
                        mask2d |= 1 << 2;
                    }
                    if shet2 < tol_p2 {
                        mask2d |= 1 << 1;
                    }
                    if sheh2 < tol_p2 {
                        mask2d |= 1 << 3;
                    }
                    let full_mask = mask3d & mask2d;
                    if full_mask != 0 {
                        cur_joint_type = 3;
                        for j in 0..4 {
                            if (full_mask & (1 << j)) != 0 {
                                cur_joint_type = j;
                                break;
                            }
                        }
                        if !is_connected || cur_joint_type < best_joint_type {
                            is_found = true;
                            is_connected = true;
                            best_min3d = match cur_joint_type {
                                0 => seq_tail_edge_head,
                                1 => seq_head_edge_tail,
                                2 => seq_tail_edge_tail,
                                _ => seq_head_edge_head,
                            };
                            best_joint_type = cur_joint_type;
                            best_edge_num = i + 1;
                        }
                    }
                    if is_connected {
                        continue;
                    }
                }

                if (best_min3d > tol2 || cur_joint_type < best_joint_type)
                    && (cur_min < best_min3d
                        || ((cur_min == best_min3d || cur_min < tol2) && cur_joint_type < best_joint_type))
                {
                    is_found = true;
                    best_min3d = cur_min;
                    best_joint_type = cur_joint_type;
                    best_edge_num = i + 1;
                }
            }

            if is_found {
                let close_dist = first_pnt3d.square_distance(&last_pnt3d);
                if best_min3d <= precision::REAL_SMALL || best_min3d < close_dist {
                    let b_idx = best_edge_num - 1;
                    match best_joint_type {
                        0 => {
                            edge_seq.push(best_edge_num as i32);
                            last_pnt3d = Pnt::from_xyz(ends3d[b_idx]);
                        }
                        1 => {
                            edge_seq.insert(0, best_edge_num as i32);
                            first_pnt3d = Pnt::from_xyz(begins3d[b_idx]);
                        }
                        2 => {
                            edge_seq.push(-(best_edge_num as i32));
                            last_pnt3d = Pnt::from_xyz(begins3d[b_idx]);
                        }
                        _ => {
                            edge_seq.insert(0, -(best_edge_num as i32));
                            first_pnt3d = Pnt::from_xyz(ends3d[b_idx]);
                        }
                    }
                    if self.mode == ModeType::ModeBoth {
                        match best_joint_type {
                            0 => last_pnt2d = Pnt2d::from_xy(ends2d[b_idx]),
                            1 => first_pnt2d = Pnt2d::from_xy(begins2d[b_idx]),
                            2 => last_pnt2d = Pnt2d::from_xy(begins2d[b_idx]),
                            _ => first_pnt2d = Pnt2d::from_xy(ends2d[b_idx]),
                        }
                    }
                } else {
                    loops.push(edge_seq);
                    edge_seq = Vec::new();
                    let b_idx = best_edge_num - 1;
                    first_pnt3d = Pnt::from_xyz(begins3d[b_idx]);
                    last_pnt3d = Pnt::from_xyz(ends3d[b_idx]);
                    if self.mode == ModeType::ModeBoth {
                        first_pnt2d = Pnt2d::from_xy(begins2d[b_idx]);
                        last_pnt2d = Pnt2d::from_xy(ends2d[b_idx]);
                    }
                    edge_seq.push(best_edge_num as i32);
                }
                is_edge_used[best_edge_num - 1] = true;
            } else {
                break;
            }
        }
        loops.push(edge_seq);

        let main_loop = if self.keep_loops {
            let mut m = Vec::new();
            for lp in loops {
                m.extend(lp);
            }
            m
        } else {
            let mut m = loops.remove(0);
            while !loops.is_empty() {
                let mut min_dist1 = precision::REAL_LAST;
                let mut loop_num1 = 0usize;
                let mut cur_loop_it1 = 0usize;
                let mut direct1 = false;
                let mut main_loop_it1 = 0usize;

                for (loop_it, cur_loop) in loops.iter().enumerate() {
                    let mut cur_loop_it2 = 0usize;
                    let mut main_loop_it2 = 0usize;
                    let mut direct2 = false;
                    let mut min_dist2 = precision::REAL_LAST;
                    let cur_len = cur_loop.len();

                    for cur_edge_it in 0..cur_len {
                        let prev_edge_it = if cur_edge_it == 0 { cur_len - 1 } else { cur_edge_it - 1 };
                        let cur_edge_idx = cur_loop[cur_edge_it];
                        let prev_edge_idx = cur_loop[prev_edge_it];
                        let cur_loop_first = if cur_edge_idx > 0 {
                            Pnt::from_xyz(begins3d[(cur_edge_idx - 1) as usize])
                        } else {
                            Pnt::from_xyz(ends3d[(-cur_edge_idx - 1) as usize])
                        };
                        let cur_loop_last = if prev_edge_idx > 0 {
                            Pnt::from_xyz(ends3d[(prev_edge_idx - 1) as usize])
                        } else {
                            Pnt::from_xyz(begins3d[(-prev_edge_idx - 1) as usize])
                        };

                        let mut min_dist3 = precision::REAL_LAST;
                        let mut main_loop_it3 = 0usize;
                        let mut direct3 = false;
                        let main_len = m.len();

                        for cur_edge_it2 in 0..main_len {
                            if min_dist3 == 0.0 {
                                break;
                            }
                            let next_edge_it2 = if cur_edge_it2 + 1 == main_len { 0 } else { cur_edge_it2 + 1 };
                            let cur_edge_idx2 = m[cur_edge_it2];
                            let next_edge_idx2 = m[next_edge_it2];
                            let main_loop_first = if cur_edge_idx2 > 0 {
                                Pnt::from_xyz(ends3d[(cur_edge_idx2 - 1) as usize])
                            } else {
                                Pnt::from_xyz(begins3d[(-cur_edge_idx2 - 1) as usize])
                            };
                            let main_loop_last = if next_edge_idx2 > 0 {
                                Pnt::from_xyz(begins3d[(next_edge_idx2 - 1) as usize])
                            } else {
                                Pnt::from_xyz(ends3d[(-next_edge_idx2 - 1) as usize])
                            };
                            let direct_dist = cur_loop_first.square_distance(&main_loop_first)
                                + cur_loop_last.square_distance(&main_loop_last);
                            let mut reverse_dist = cur_loop_first.square_distance(&main_loop_last)
                                + cur_loop_last.square_distance(&main_loop_first);
                            let join_dist = if direct_dist < tol2 || direct_dist < 2.0 * reverse_dist {
                                reverse_dist = direct_dist;
                                direct_dist
                            } else {
                                reverse_dist
                            };
                            if join_dist < min_dist3 && (min_dist3 - join_dist).abs() > tol2 {
                                min_dist3 = join_dist;
                                direct3 = direct_dist <= reverse_dist;
                                main_loop_it3 = cur_edge_it2 + 1;
                            }
                        }

                        if min_dist3 < min_dist2 && (min_dist2 - min_dist3).abs() > tol2 {
                            min_dist2 = min_dist3;
                            direct2 = direct3;
                            main_loop_it2 = main_loop_it3;
                            cur_loop_it2 = cur_edge_it + 1;
                        }
                    }

                    if min_dist2 < min_dist1 && (min_dist1 - min_dist2).abs() > tol2 {
                        min_dist1 = min_dist2;
                        loop_num1 = loop_it;
                        direct1 = direct2;
                        main_loop_it1 = main_loop_it2;
                        cur_loop_it1 = cur_loop_it2;
                    }
                }

                let lp = loops.remove(loop_num1);
                let factor = if direct1 { 1 } else { -1 };
                let lp_len = lp.len();
                for i in 0..lp_len {
                    let an_idx = if cur_loop_it1 + i > lp_len {
                        cur_loop_it1 + i - lp_len
                    } else {
                        cur_loop_it1 + i
                    };
                    m.insert(main_loop_it1 + i, lp[an_idx - 1] * factor);
                }
            }
            m
        };

        let mut temp_status = 0i32;
        for (i, &val) in main_loop.iter().enumerate() {
            let one_based = (i + 1) as i32;
            if one_based != val && temp_status >= 0 {
                temp_status = if val > 0 { 1 } else { -1 };
            }
            ord[i] = val;
        }
        self.ord = Some(ord);
        if temp_status == 0 {
            self.stat = temp_status;
            return;
        }

        let mut is_shift_reverse = true;
        let mut is_shift_forward = true;
        let len = main_loop.len();
        let len_i = len as i32;
        for i in 0..len - 1 {
            let first_idx = main_loop[i];
            let second_idx = main_loop[i + 1];
            if second_idx - first_idx != 1 && (first_idx != len_i || second_idx != 1) {
                is_shift_forward = false;
            }
            if first_idx - second_idx != 1 && (second_idx != len_i || first_idx != 1) {
                is_shift_reverse = false;
            }
        }
        let first_idx = main_loop[len - 1];
        let second_idx = main_loop[0];
        if second_idx - first_idx != 1 && (first_idx != len_i || second_idx != 1) {
            is_shift_forward = false;
        }
        if first_idx - second_idx != 1 && (second_idx != len_i || first_idx != 1) {
            is_shift_reverse = false;
        }
        if is_shift_forward || is_shift_reverse {
            temp_status = 3;
        }
        self.stat = temp_status;
    }

    pub fn is_done(&self) -> bool {
        self.ord.is_some()
    }

    pub fn status(&self) -> i32 {
        self.stat
    }

    /// 1-based lookup.
    pub fn ordered(&self, idx: i32) -> i32 {
        match &self.ord {
            None => idx,
            Some(ord) if (ord.len() as i32) < idx || idx <= 0 => idx,
            Some(ord) => {
                let old = ord[(idx - 1) as usize];
                if old == 0 { idx } else { old }
            }
        }
    }

    pub fn xyz(&self, idx: i32) -> (XYZ, XYZ) {
        let (i1, i2) = if idx > 0 {
            (2 * idx - 1, 2 * idx)
        } else {
            (-2 * idx, -2 * idx - 1)
        };
        (self.xyz[(i1 - 1) as usize], self.xyz[(i2 - 1) as usize])
    }

    pub fn xy(&self, idx: i32) -> (XY, XY) {
        let (i1, i2) = if idx > 0 {
            (2 * idx - 1, 2 * idx)
        } else {
            (-2 * idx, -2 * idx - 1)
        };
        if self.mode == ModeType::ModeBoth {
            (self.xy[(i1 - 1) as usize], self.xy[(i2 - 1) as usize])
        } else {
            let s = self.xyz[(i1 - 1) as usize];
            let e = self.xyz[(i2 - 1) as usize];
            (XY::new(s.x(), s.y()), XY::new(e.x(), e.y()))
        }
    }

    pub fn gap(&self, num: i32) -> f64 {
        if num == 0 {
            return self.gap;
        }
        let n1 = self.ordered(num);
        let n0 = self.ordered(if num == 1 { self.nb_edges() } else { num - 1 });
        let i0 = if n0 > 0 { 2 * n0 } else { -2 * n0 - 1 };
        let i1 = if n1 > 0 { 2 * n1 - 1 } else { -2 * n1 };
        dist_abs(self.xyz[(i0 - 1) as usize], self.xyz[(i1 - 1) as usize])
    }

    pub fn set_chains(&mut self, gap: f64) {
        let nb = self.nb_edges();
        if nb == 0 {
            return;
        }
        let mut chain = Vec::new();
        let mut n0 = 0;
        chain.push(1);
        let mut f13d = XYZ::new(0.0, 0.0, 0.0);
        let mut l13d = XYZ::new(0.0, 0.0, 0.0);
        for n1 in 1..=nb {
            if n0 == 0 {
                n0 = n1;
                let (f, l) = self.xyz(self.ordered(n0));
                f13d = f;
                l13d = l;
            }
            let n2 = if n1 == nb { n0 } else { n1 + 1 };
            let (f3d, l3d) = self.xyz(self.ordered(n2));
            if !f3d.is_equal(&l13d, gap) {
                chain.push(n2);
                n0 = 0;
            }
            let _ = f13d;
            f13d = f3d;
            l13d = l3d;
        }
        if chain.is_empty() {
            return;
        }
        self.chains = Some(chain);
    }

    pub fn nb_chains(&self) -> i32 {
        self.chains.as_ref().map_or(0, |c| c.len() as i32)
    }

    pub fn chain(&self, num: i32) -> (i32, i32) {
        let Some(chains) = &self.chains else { return (0, 0) };
        let nb = chains.len() as i32;
        if num == 0 || num > nb {
            return (0, 0);
        }
        let n1 = chains[(num - 1) as usize];
        let n2 = if num == nb { self.nb_edges() } else { chains[num as usize] - 1 };
        (n1, n2)
    }

    pub fn set_couples(&mut self, _gap: f64) {
        // Not implemented in OCCT 8.0.2 either.
    }

    pub fn nb_couples(&self) -> i32 {
        self.couples.as_ref().map_or(0, |c| c.len() as i32)
    }

    pub fn couple(&self, num: i32) -> (i32, i32) {
        let Some(couples) = &self.couples else { return (0, 0) };
        let nb = couples.len() as i32;
        if num == 0 || num * 2 > nb {
            return (0, 0);
        }
        (couples[(2 * num - 2) as usize], couples[(2 * num - 1) as usize])
    }
}
