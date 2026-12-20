//! Port of `HLRAlgo_PolyAlgo.{hxx,cxx}`.

use crate::hlralgo::edge_status::EdgeStatus;
use crate::hlralgo::poly_data::{BiPointPoints, PolyMask, PolyShellData, Triangle};
use occt_bnd::BndBox;
use occt_gp::precision::infinite;

/// `HLRAlgo_PolyAlgo`.
#[derive(Clone, Debug)]
pub struct PolyAlgo {
    pub shells: Vec<PolyShellData>,
    pub triangle: Triangle,
    my_nbr_shell: usize,
    my_cur_shell: usize,
    my_cur_seg: usize,
    my_found: bool,
}

impl Default for PolyAlgo {
    fn default() -> Self {
        Self::new()
    }
}

impl PolyAlgo {
    pub fn new() -> Self {
        Self {
            shells: Vec::new(),
            triangle: Triangle {
                tol_param: 0.00000001,
                tol_ang: 0.0001,
                ..Triangle::default()
            },
            my_nbr_shell: 0,
            my_cur_shell: 0,
            my_cur_seg: 0,
            my_found: false,
        }
    }

    pub fn init(&mut self, nb_shells: usize) {
        self.shells = vec![PolyShellData::default(); nb_shells];
    }

    pub fn clear(&mut self) {
        self.shells.clear();
        self.my_nbr_shell = 0;
    }

    /// `HLRAlgo_PolyAlgo::Update`.
    pub fn update(&mut self) {
        let big = infinite();
        let mut bnd_box = BndBox::new();

        self.my_nbr_shell = self.shells.len();
        for psd in &self.shells {
            psd.update_global_min_max(&mut bnd_box);
        }
        if bnd_box.is_void() {
            return;
        }
        let Ok((x_min, y_min, z_min, x_max, y_max, z_max)) = bnd_box.get() else {
            return;
        };
        let dx = x_max - x_min;
        let dy = y_max - y_min;
        let dz = z_max - z_min;
        let mut precad = dx;
        if precad < dy {
            precad = dy;
        }
        if precad < dz {
            precad = dz;
        }
        self.triangle.tolerance = precad * self.triangle.tol_param;
        precad *= 0.01;
        let sur_dx = 1020.0 / (dx + precad);
        let sur_dy = 1020.0 / (dy + precad);
        let sur_dz = 508.0 / (dz + precad);
        precad *= 0.5;
        let deca_x = -x_min + precad;
        let deca_y = -y_min + precad;
        let deca_z = -z_min + precad;

        for psd in &mut self.shells {
            let mut x_shell_min = big;
            let mut y_shell_min = big;
            let mut z_shell_min = big;
            let mut x_shell_max = -big;
            let mut y_shell_max = -big;
            let mut z_shell_max = -big;

            for bp in &mut psd.seg_list {
                let p = &bp.points;
                let (x_seg_min, x_seg_max) = if p.pnt_p1.x() < p.pnt_p2.x() {
                    (p.pnt_p1.x(), p.pnt_p2.x())
                } else {
                    (p.pnt_p2.x(), p.pnt_p1.x())
                };
                let (y_seg_min, y_seg_max) = if p.pnt_p1.y() < p.pnt_p2.y() {
                    (p.pnt_p1.y(), p.pnt_p2.y())
                } else {
                    (p.pnt_p2.y(), p.pnt_p1.y())
                };
                let (z_seg_min, z_seg_max) = if p.pnt_p1.z() < p.pnt_p2.z() {
                    (p.pnt_p1.z(), p.pnt_p2.z())
                } else {
                    (p.pnt_p2.z(), p.pnt_p1.z())
                };
                let nx_min = ((deca_x + x_seg_min) * sur_dx) as i32;
                let ny_min = ((deca_y + y_seg_min) * sur_dy) as i32;
                let nz_min = ((deca_z + z_seg_min) * sur_dz) as i32;
                let nx_max = ((deca_x + x_seg_max) * sur_dx) as i32;
                let ny_max = ((deca_y + y_seg_max) * sur_dy) as i32;
                let nz_max = ((deca_z + z_seg_max) * sur_dz) as i32;
                let mut min_seg = ny_min.wrapping_add(nx_min.wrapping_shl(11));
                min_seg = min_seg.wrapping_shl(10).wrapping_add(nz_min);
                let mut max_seg = ny_max.wrapping_add(nx_max.wrapping_shl(11));
                max_seg = max_seg.wrapping_shl(10).wrapping_add(nz_max.wrapping_add(0x00000200));
                bp.indices.min_seg = min_seg;
                bp.indices.max_seg = max_seg;
                if x_shell_min > x_seg_min { x_shell_min = x_seg_min; }
                if x_shell_max < x_seg_max { x_shell_max = x_seg_max; }
                if y_shell_min > y_seg_min { y_shell_min = y_seg_min; }
                if y_shell_max < y_seg_max { y_shell_max = y_seg_max; }
                if z_shell_min > z_seg_min { z_shell_min = z_seg_min; }
                if z_shell_max < z_seg_max { z_shell_max = z_seg_max; }
            }

            psd.hiding_indices.clear();
            for (j, pd) in psd.poly_data.iter_mut().enumerate() {
                if pd.hiding() {
                    psd.hiding_indices.push(j);
                    let mut x_pt_min = big;
                    let mut y_pt_min = big;
                    let mut z_pt_min = big;
                    let mut x_pt_max = -big;
                    let mut y_pt_max = -big;
                    let mut z_pt_max = -big;
                    let mut nb_hide = 0usize;
                    let mut a = 0.0;
                    let mut b = 0.0;
                    let mut c = 0.0;

                    for otheri in 0..pd.t_data.len() {
                        if (pd.t_data[otheri].flags & PolyMask::FMSK_HIDING) != 0 {
                            let td = &mut pd.t_data[otheri];
                            let p1 = pd.nodes[(td.node1 - 1) as usize];
                            let p2 = pd.nodes[(td.node2 - 1) as usize];
                            let p3 = pd.nodes[(td.node3 - 1) as usize];
                            let (x1, y1, z1) = (p1.x(), p1.y(), p1.z());
                            let (x2, y2, z2) = (p2.x(), p2.y(), p2.z());
                            let (x3, y3, z3) = (p3.x(), p3.y(), p3.z());
                            let (mut x_t_min, mut x_t_max) = (x1, x1);
                            let (mut y_t_min, mut y_t_max) = (y1, y1);
                            let (mut z_t_min, mut z_t_max) = (z1, z1);
                            if x_t_min > x2 { x_t_min = x2; } else if x_t_max < x2 { x_t_max = x2; }
                            if y_t_min > y2 { y_t_min = y2; } else if y_t_max < y2 { y_t_max = y2; }
                            if z_t_min > z2 { z_t_min = z2; } else if z_t_max < z2 { z_t_max = z2; }
                            if x_t_min > x3 { x_t_min = x3; } else if x_t_max < x3 { x_t_max = x3; }
                            if y_t_min > y3 { y_t_min = y3; } else if y_t_max < y3 { y_t_max = y3; }
                            if z_t_min > z3 { z_t_min = z3; } else if z_t_max < z3 { z_t_max = z3; }
                            let nx_min = ((deca_x + x_t_min) * sur_dx) as i32;
                            let ny_min = ((deca_y + y_t_min) * sur_dy) as i32;
                            let nz_min = ((deca_z + z_t_min) * sur_dz) as i32;
                            let nx_max = ((deca_x + x_t_max) * sur_dx) as i32;
                            let ny_max = ((deca_y + y_t_max) * sur_dy) as i32;
                            let nz_max = ((deca_z + z_t_max) * sur_dz) as i32;
                            let mut min_trian = ny_min.wrapping_add(nx_min.wrapping_shl(11));
                            min_trian = min_trian.wrapping_shl(10).wrapping_add(nz_min.wrapping_sub(0x00000200));
                            let mut max_trian = ny_max.wrapping_add(nx_max.wrapping_shl(11));
                            max_trian = max_trian.wrapping_shl(10).wrapping_add(nz_max);
                            let dx1 = x2 - x1;
                            let dy1 = y2 - y1;
                            let dz1 = z2 - z1;
                            let dx2 = x3 - x2;
                            let dy2 = y3 - y2;
                            let dz2 = z3 - z2;
                            let dx3 = x1 - x3;
                            let dy3 = y1 - y3;
                            let dnx = dy1 * dz2 - dy2 * dz1;
                            let dny = dz1 * dx2 - dz2 * dx1;
                            let dnz = dx1 * dy2 - dx2 * dy1;
                            let dn = (dnx * dnx + dny * dny + dnz * dnz).sqrt();
                            if dn > 0.0 {
                                a = dnx / dn;
                                b = dny / dn;
                                c = dnz / dn;
                            }
                            let d = a * x1 + b * y1 + c * z1;
                            pd.ph_dat[nb_hide].set((otheri + 1) as i32, min_trian, max_trian, a, b, c, d);
                            nb_hide += 1;

                            let adx1 = if dx1 < 0.0 { -dx1 } else { dx1 };
                            let ady1 = if dy1 < 0.0 { -dy1 } else { dy1 };
                            let adx2 = if dx2 < 0.0 { -dx2 } else { dx2 };
                            let ady2 = if dy2 < 0.0 { -dy2 } else { dy2 };
                            let adx3 = if dx3 < 0.0 { -dx3 } else { dx3 };
                            let ady3 = if dy3 < 0.0 { -dy3 } else { dy3 };
                            if adx1 > ady1 { td.flags |= PolyMask::EMSK_GR_A_LIN1; } else { td.flags &= !PolyMask::EMSK_GR_A_LIN1; }
                            if adx2 > ady2 { td.flags |= PolyMask::EMSK_GR_A_LIN2; } else { td.flags &= !PolyMask::EMSK_GR_A_LIN2; }
                            if adx3 > ady3 { td.flags |= PolyMask::EMSK_GR_A_LIN3; } else { td.flags &= !PolyMask::EMSK_GR_A_LIN3; }

                            if x_pt_min > x_t_min { x_pt_min = x_t_min; }
                            if x_pt_max < x_t_max { x_pt_max = x_t_max; }
                            if y_pt_min > y_t_min { y_pt_min = y_t_min; }
                            if y_pt_max < y_t_max { y_pt_max = y_t_max; }
                            if z_pt_min > z_t_min { z_pt_min = z_t_min; }
                            if z_pt_max < z_t_max { z_pt_max = z_t_max; }
                        }
                    }
                    let nx_min = ((deca_x + x_pt_min) * sur_dx) as i32;
                    let ny_min = ((deca_y + y_pt_min) * sur_dy) as i32;
                    let nz_min = ((deca_z + z_pt_min) * sur_dz) as i32;
                    let nx_max = ((deca_x + x_pt_max) * sur_dx) as i32;
                    let ny_max = ((deca_y + y_pt_max) * sur_dy) as i32;
                    let nz_max = ((deca_z + z_pt_max) * sur_dz) as i32;
                    let mut min_f = ny_min.wrapping_add(nx_min.wrapping_shl(11));
                    min_f = min_f.wrapping_shl(10).wrapping_add(nz_min.wrapping_sub(0x00000200));
                    let mut max_f = ny_max.wrapping_add(nx_max.wrapping_shl(11));
                    max_f = max_f.wrapping_shl(10).wrapping_add(nz_max);
                    pd.face_indices.min = min_f;
                    pd.face_indices.max = max_f;

                    if x_shell_min > x_pt_min { x_shell_min = x_pt_min; }
                    if x_shell_max < x_pt_max { x_shell_max = x_pt_max; }
                    if y_shell_min > y_pt_min { y_shell_min = y_pt_min; }
                    if y_shell_max < y_pt_max { y_shell_max = y_pt_max; }
                    if z_shell_min > z_pt_min { z_shell_min = z_pt_min; }
                    if z_shell_max < z_pt_max { z_shell_max = z_pt_max; }
                }
            }

            if psd.hiding() {
                let nx_min = ((deca_x + x_shell_min) * sur_dx) as i32;
                let ny_min = ((deca_y + y_shell_min) * sur_dy) as i32;
                let nz_min = ((deca_z + z_shell_min) * sur_dz) as i32;
                let nx_max = ((deca_x + x_shell_max) * sur_dx) as i32;
                let ny_max = ((deca_y + y_shell_max) * sur_dy) as i32;
                let nz_max = ((deca_z + z_shell_max) * sur_dz) as i32;
                let mut min_s = ny_min.wrapping_add(nx_min.wrapping_shl(11));
                min_s = min_s.wrapping_shl(10).wrapping_add(nz_min.wrapping_sub(0x00000200));
                let mut max_s = ny_max.wrapping_add(nx_max.wrapping_shl(11));
                max_s = max_s.wrapping_shl(10).wrapping_add(nz_max);
                psd.shell_indices.min = min_s;
                psd.shell_indices.max = max_s;
            } else {
                psd.shell_indices.min = 0;
                psd.shell_indices.max = 0;
            }
        }
    }

    pub fn init_hide(&mut self) {
        self.my_cur_shell = 0;
        self.my_cur_seg = 0;
        self.next_hide();
    }

    #[inline]
    pub fn more_hide(&self) -> bool {
        self.my_found
    }

    pub fn next_hide(&mut self) {
        self.my_found = false;
        if self.my_cur_shell != 0 {
            self.my_cur_seg += 1;
            if self.my_cur_seg < self.shells[self.my_cur_shell - 1].seg_list.len() {
                self.my_found = true;
            }
        }
        if !self.my_found {
            self.my_cur_shell += 1;
            while self.my_cur_shell <= self.my_nbr_shell && !self.my_found {
                if !self.shells[self.my_cur_shell - 1].seg_list.is_empty() {
                    self.my_cur_seg = 0;
                    self.my_found = true;
                } else {
                    self.my_cur_shell += 1;
                }
            }
        }
    }

    /// `HLRAlgo_PolyAlgo::Hide`.
    pub fn hide(&mut self) -> (BiPointPoints, EdgeStatus, i32, bool, bool, bool, bool) {
        let bp = self.shells[self.my_cur_shell - 1].seg_list[self.my_cur_seg];
        let mut status = EdgeStatus::new(
            0.0,
            self.triangle.tol_param as f32,
            1.0,
            self.triangle.tol_param as f32,
        );
        let index = bp.indices.shape_index;
        let reg1 = bp.rg1_line();
        let regn = bp.rgn_line();
        let outl = bp.out_line();
        let intl = bp.int_line();
        if bp.hidden() {
            status.hide_all();
            return (bp.points, status, index, reg1, regn, outl, intl);
        }

        let cur_shell = self.my_cur_shell;
        for s in 0..self.my_nbr_shell {
            let psd = &self.shells[s];
            if !psd.hiding() {
                continue;
            }
            if ((psd.shell_indices.max.wrapping_sub(bp.indices.min_seg)) & 0x80100200u32 as i32) == 0
                && ((bp.indices.max_seg.wrapping_sub(psd.shell_indices.min)) & 0x80100000u32 as i32) == 0
            {
                let is_hiding_shell = (s + 1) == cur_shell;
                for &fi in &psd.hiding_indices {
                    let pd = &psd.poly_data[fi];
                    pd.hide_by_poly_data(
                        &bp.points,
                        &mut self.triangle,
                        &bp.indices,
                        is_hiding_shell,
                        &mut status,
                    );
                }
            }
        }
        (bp.points, status, index, reg1, regn, outl, intl)
    }

    pub fn init_show(&mut self) {
        self.my_cur_shell = 0;
        self.my_cur_seg = 0;
        self.next_show();
    }

    #[inline]
    pub fn more_show(&self) -> bool {
        self.my_found
    }

    pub fn next_show(&mut self) {
        self.my_found = false;
        if self.my_cur_shell != 0 {
            self.my_cur_seg += 1;
            if self.my_cur_seg < self.shells[self.my_cur_shell - 1].seg_list.len() {
                self.my_found = true;
            }
        }
        if !self.my_found {
            self.my_cur_shell += 1;
            while self.my_cur_shell <= self.my_nbr_shell && !self.my_found {
                if !self.shells[self.my_cur_shell - 1].seg_list.is_empty() {
                    self.my_cur_seg = 0;
                    self.my_found = true;
                } else {
                    self.my_cur_shell += 1;
                }
            }
        }
    }

    pub fn show(&self) -> (BiPointPoints, i32, bool, bool, bool, bool) {
        let bp = self.shells[self.my_cur_shell - 1].seg_list[self.my_cur_seg];
        (
            bp.points,
            bp.indices.shape_index,
            bp.rg1_line(),
            bp.rgn_line(),
            bp.out_line(),
            bp.int_line(),
        )
    }
}
