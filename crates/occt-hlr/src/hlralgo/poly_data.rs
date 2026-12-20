//! Port of `HLRAlgo_PolyMask.hxx`, `HLRAlgo_TriangleData.hxx`, `HLRAlgo_PolyHidingData.hxx`,
//! `HLRAlgo_BiPoint.{hxx,cxx}`, `HLRAlgo_PolyData.{hxx,lxx,cxx}`, `HLRAlgo_PolyShellData.{hxx,cxx}`.

use crate::hlralgo::edge_status::EdgeStatus;
use occt_bnd::BndBox;
use occt_gp::{XY, XYZ};

/// `HLRAlgo_PolyMask`.
pub struct PolyMask;

impl PolyMask {
    pub const EMSK_OUT_LIN1: i32 = 1;
    pub const EMSK_OUT_LIN2: i32 = 2;
    pub const EMSK_OUT_LIN3: i32 = 4;
    pub const EMSK_GR_A_LIN1: i32 = 8;
    pub const EMSK_GR_A_LIN2: i32 = 16;
    pub const EMSK_GR_A_LIN3: i32 = 32;
    pub const FMSK_BACK: i32 = 64;
    pub const FMSK_SIDE: i32 = 128;
    pub const FMSK_HIDING: i32 = 256;
    pub const FMSK_FLAT: i32 = 512;
    pub const FMSK_ON_OUT_L: i32 = 1024;
    pub const FMSK_OR_BACK: i32 = 2048;
    pub const FMSK_FR_BACK: i32 = 4096;
}

/// `HLRAlgo_TriangleData`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TriangleData {
    pub node1: i32,
    pub node2: i32,
    pub node3: i32,
    pub flags: i32,
}

/// `HLRAlgo_PolyHidingData::TriangleIndices`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PolyHidingTriangleIndices {
    pub index: i32,
    pub min: i32,
    pub max: i32,
}

/// `HLRAlgo_PolyHidingData::PlaneT`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PolyHidingPlane {
    pub normal: XYZ,
    pub d: f64,
}

/// `HLRAlgo_PolyHidingData`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PolyHidingData {
    pub indices: PolyHidingTriangleIndices,
    pub plane: PolyHidingPlane,
}

impl PolyHidingData {
    #[inline]
    pub fn set(&mut self, index: i32, minim: i32, maxim: i32, a: f64, b: f64, c: f64, d: f64) {
        self.indices.index = index;
        self.indices.min = minim;
        self.indices.max = maxim;
        self.plane.normal = XYZ::new(a, b, c);
        self.plane.d = d;
    }
}

/// `HLRAlgo_BiPoint::IndicesT`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BiPointIndices {
    pub shape_index: i32,
    pub face_conex1: i32,
    pub face1_pt1: i32,
    pub face1_pt2: i32,
    pub face_conex2: i32,
    pub face2_pt1: i32,
    pub face2_pt2: i32,
    pub min_seg: i32,
    pub max_seg: i32,
    pub seg_flags: i32,
}

impl Default for BiPointIndices {
    fn default() -> Self {
        Self {
            shape_index: -1,
            face_conex1: 0,
            face1_pt1: 0,
            face1_pt2: 0,
            face_conex2: 0,
            face2_pt1: 0,
            face2_pt2: 0,
            min_seg: 0,
            max_seg: 0,
            seg_flags: 0,
        }
    }
}

/// `HLRAlgo_BiPoint::PointsT`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BiPointPoints {
    pub pnt1: XYZ,
    pub pnt2: XYZ,
    pub pnt_p1: XYZ,
    pub pnt_p2: XYZ,
}

impl BiPointPoints {
    #[inline]
    pub fn pnt_p1_2d(&self) -> XY {
        XY::new(self.pnt_p1.x(), self.pnt_p1.y())
    }

    #[inline]
    pub fn pnt_p2_2d(&self) -> XY {
        XY::new(self.pnt_p2.x(), self.pnt_p2.y())
    }
}

const E_MSK_RG1_LINE: i32 = 1;
const E_MSK_RGN_LINE: i32 = 2;
const E_MSK_OUT_LINE: i32 = 4;
const E_MSK_INT_LINE: i32 = 8;
const E_MSK_HIDDEN: i32 = 16;

/// `HLRAlgo_BiPoint`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct BiPoint {
    pub indices: BiPointIndices,
    pub points: BiPointPoints,
}

impl BiPoint {
    pub fn new_flags(
        x1: f64, y1: f64, z1: f64, x2: f64, y2: f64, z2: f64,
        xt1: f64, yt1: f64, zt1: f64, xt2: f64, yt2: f64, zt2: f64,
        index: i32,
        reg1: bool, regn: bool, outl: bool, intl: bool,
    ) -> Self {
        let mut bp = Self {
            points: BiPointPoints {
                pnt1: XYZ::new(x1, y1, z1),
                pnt2: XYZ::new(x2, y2, z2),
                pnt_p1: XYZ::new(xt1, yt1, zt1),
                pnt_p2: XYZ::new(xt2, yt2, zt2),
            },
            indices: BiPointIndices { shape_index: index, ..BiPointIndices::default() },
        };
        bp.set_rg1_line(reg1);
        bp.set_rgn_line(regn);
        bp.set_out_line(outl);
        bp.set_int_line(intl);
        bp.set_hidden(false);
        bp
    }

    pub fn new_with_flag_mask(
        x1: f64, y1: f64, z1: f64, x2: f64, y2: f64, z2: f64,
        xt1: f64, yt1: f64, zt1: f64, xt2: f64, yt2: f64, zt2: f64,
        index: i32, flag: i32,
    ) -> Self {
        let mut bp = Self {
            points: BiPointPoints {
                pnt1: XYZ::new(x1, y1, z1),
                pnt2: XYZ::new(x2, y2, z2),
                pnt_p1: XYZ::new(xt1, yt1, zt1),
                pnt_p2: XYZ::new(xt2, yt2, zt2),
            },
            indices: BiPointIndices {
                shape_index: index,
                seg_flags: flag,
                ..BiPointIndices::default()
            },
        };
        bp.set_hidden(false);
        bp
    }

    pub fn new_face1(
        x1: f64, y1: f64, z1: f64, x2: f64, y2: f64, z2: f64,
        xt1: f64, yt1: f64, zt1: f64, xt2: f64, yt2: f64, zt2: f64,
        index: i32, i1: i32, i1p1: i32, i1p2: i32,
        reg1: bool, regn: bool, outl: bool, intl: bool,
    ) -> Self {
        let mut bp = Self::new_flags(
            x1, y1, z1, x2, y2, z2, xt1, yt1, zt1, xt2, yt2, zt2, index, reg1, regn, outl, intl,
        );
        bp.indices.face_conex1 = i1;
        bp.indices.face1_pt1 = i1p1;
        bp.indices.face1_pt2 = i1p2;
        bp
    }

    pub fn new_face1_flag(
        x1: f64, y1: f64, z1: f64, x2: f64, y2: f64, z2: f64,
        xt1: f64, yt1: f64, zt1: f64, xt2: f64, yt2: f64, zt2: f64,
        index: i32, i1: i32, i1p1: i32, i1p2: i32, flag: i32,
    ) -> Self {
        let mut bp = Self::new_with_flag_mask(
            x1, y1, z1, x2, y2, z2, xt1, yt1, zt1, xt2, yt2, zt2, index, flag,
        );
        bp.indices.face_conex1 = i1;
        bp.indices.face1_pt1 = i1p1;
        bp.indices.face1_pt2 = i1p2;
        bp
    }

    pub fn new_face2(
        x1: f64, y1: f64, z1: f64, x2: f64, y2: f64, z2: f64,
        xt1: f64, yt1: f64, zt1: f64, xt2: f64, yt2: f64, zt2: f64,
        index: i32, i1: i32, i1p1: i32, i1p2: i32, i2: i32, i2p1: i32, i2p2: i32,
        reg1: bool, regn: bool, outl: bool, intl: bool,
    ) -> Self {
        let mut bp = Self::new_face1(
            x1, y1, z1, x2, y2, z2, xt1, yt1, zt1, xt2, yt2, zt2, index, i1, i1p1, i1p2,
            reg1, regn, outl, intl,
        );
        bp.indices.face_conex2 = i2;
        bp.indices.face2_pt1 = i2p1;
        bp.indices.face2_pt2 = i2p2;
        bp
    }

    pub fn new_face2_flag(
        x1: f64, y1: f64, z1: f64, x2: f64, y2: f64, z2: f64,
        xt1: f64, yt1: f64, zt1: f64, xt2: f64, yt2: f64, zt2: f64,
        index: i32, i1: i32, i1p1: i32, i1p2: i32, i2: i32, i2p1: i32, i2p2: i32, flag: i32,
    ) -> Self {
        let mut bp = Self::new_face1_flag(
            x1, y1, z1, x2, y2, z2, xt1, yt1, zt1, xt2, yt2, zt2, index, i1, i1p1, i1p2, flag,
        );
        bp.indices.face_conex2 = i2;
        bp.indices.face2_pt1 = i2p1;
        bp.indices.face2_pt2 = i2p2;
        bp
    }

    #[inline] pub fn rg1_line(&self) -> bool { (self.indices.seg_flags & E_MSK_RG1_LINE) != 0 }
    #[inline] pub fn set_rg1_line(&mut self, b: bool) {
        if b { self.indices.seg_flags |= E_MSK_RG1_LINE; } else { self.indices.seg_flags &= !E_MSK_RG1_LINE; }
    }
    #[inline] pub fn rgn_line(&self) -> bool { (self.indices.seg_flags & E_MSK_RGN_LINE) != 0 }
    #[inline] pub fn set_rgn_line(&mut self, b: bool) {
        if b { self.indices.seg_flags |= E_MSK_RGN_LINE; } else { self.indices.seg_flags &= !E_MSK_RGN_LINE; }
    }
    #[inline] pub fn out_line(&self) -> bool { (self.indices.seg_flags & E_MSK_OUT_LINE) != 0 }
    #[inline] pub fn set_out_line(&mut self, b: bool) {
        if b { self.indices.seg_flags |= E_MSK_OUT_LINE; } else { self.indices.seg_flags &= !E_MSK_OUT_LINE; }
    }
    #[inline] pub fn int_line(&self) -> bool { (self.indices.seg_flags & E_MSK_INT_LINE) != 0 }
    #[inline] pub fn set_int_line(&mut self, b: bool) {
        if b { self.indices.seg_flags |= E_MSK_INT_LINE; } else { self.indices.seg_flags &= !E_MSK_INT_LINE; }
    }
    #[inline] pub fn hidden(&self) -> bool { (self.indices.seg_flags & E_MSK_HIDDEN) != 0 }
    #[inline] pub fn set_hidden(&mut self, b: bool) {
        if b { self.indices.seg_flags |= E_MSK_HIDDEN; } else { self.indices.seg_flags &= !E_MSK_HIDDEN; }
    }
}

/// `HLRAlgo_PolyData::Triangle`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Triangle {
    pub v1: XY,
    pub v2: XY,
    pub v3: XY,
    pub param: f64,
    pub tol_param: f64,
    pub tol_ang: f64,
    pub tolerance: f64,
}

/// `HLRAlgo_PolyData::FaceIndices`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FaceIndices {
    pub index: i32,
    pub min: i32,
    pub max: i32,
}

/// `HLRAlgo_PolyData`.
/// Nodes, TData, PHDat use 0-based Vecs representing OCCT's 1-based arrays (`idx - 1`).
#[derive(Clone, Debug, Default)]
pub struct PolyData {
    pub face_indices: FaceIndices,
    pub nodes: Vec<XYZ>,
    pub t_data: Vec<TriangleData>,
    pub ph_dat: Vec<PolyHidingData>,
}

impl PolyData {
    pub fn new() -> Self {
        Self::default()
    }

    #[inline]
    pub fn hiding(&self) -> bool {
        !self.ph_dat.is_empty()
    }

    pub fn update_global_min_max(&self, bnd_box: &mut BndBox) {
        for td in &self.t_data {
            if (td.flags & PolyMask::FMSK_HIDING) != 0 {
                let p1 = self.nodes[(td.node1 - 1) as usize];
                let p2 = self.nodes[(td.node2 - 1) as usize];
                let p3 = self.nodes[(td.node3 - 1) as usize];
                bnd_box.update_point(p1.x(), p1.y(), p1.z());
                bnd_box.update_point(p2.x(), p2.y(), p2.z());
                bnd_box.update_point(p3.x(), p3.y(), p3.z());
            }
        }
    }

    pub fn hide_by_poly_data(
        &self,
        points: &BiPointPoints,
        triangle: &mut Triangle,
        indices: &BiPointIndices,
        hiding_shell: bool,
        status: &mut EdgeStatus,
    ) {
        if ((self.face_indices.max.wrapping_sub(indices.min_seg)) & 0x80100200u32 as i32) == 0
            && ((indices.max_seg.wrapping_sub(self.face_indices.min)) & 0x80100000u32 as i32) == 0
        {
            for ph in &self.ph_dat {
                let ti = &ph.indices;
                if ((ti.max.wrapping_sub(indices.min_seg)) & 0x80100200u32 as i32) == 0
                    && ((indices.max_seg.wrapping_sub(ti.min)) & 0x80100000u32 as i32) == 0
                {
                    let tri = &self.t_data[(ti.index - 1) as usize];
                    let mut not_connex = true;
                    if hiding_shell {
                        if self.face_indices.index == indices.face_conex1 {
                            if indices.face1_pt1 == tri.node1 {
                                not_connex = indices.face1_pt2 != tri.node2
                                    && indices.face1_pt2 != tri.node3;
                            } else if indices.face1_pt1 == tri.node2 {
                                not_connex = indices.face1_pt2 != tri.node3
                                    && indices.face1_pt2 != tri.node1;
                            } else if indices.face1_pt1 == tri.node3 {
                                not_connex = indices.face1_pt2 != tri.node1
                                    && indices.face1_pt2 != tri.node2;
                            }
                        } else if self.face_indices.index == indices.face_conex2 {
                            if indices.face2_pt1 == tri.node1 {
                                not_connex = indices.face2_pt2 != tri.node2
                                    && indices.face2_pt2 != tri.node3;
                            } else if indices.face2_pt1 == tri.node2 {
                                not_connex = indices.face2_pt2 != tri.node3
                                    && indices.face2_pt2 != tri.node1;
                            } else if indices.face2_pt1 == tri.node3 {
                                not_connex = indices.face2_pt2 != tri.node1
                                    && indices.face2_pt2 != tri.node2;
                            }
                        }
                    }
                    if not_connex {
                        let plane = &ph.plane;
                        let d1 = plane.normal.dot(points.pnt_p1) - plane.d;
                        let d2 = plane.normal.dot(points.pnt_p2) - plane.d;
                        let mut to_hide_before = false;
                        let call = |tri: &TriangleData,
                                    triangle: &mut Triangle,
                                    is_crossing: bool,
                                    hide_before: bool,
                                    status: &mut EdgeStatus| {
                            let p1 = self.nodes[(tri.node1 - 1) as usize];
                            let p2 = self.nodes[(tri.node2 - 1) as usize];
                            let p3 = self.nodes[(tri.node3 - 1) as usize];
                            triangle.v1 = XY::new(p1.x(), p1.y());
                            triangle.v2 = XY::new(p2.x(), p2.y());
                            triangle.v3 = XY::new(p3.x(), p3.y());
                            hide_by_one_triangle(
                                points,
                                triangle,
                                is_crossing,
                                hide_before,
                                tri.flags,
                                status,
                            );
                        };
                        if d1 > triangle.tolerance {
                            if d2 < -triangle.tolerance {
                                triangle.param = d1 / (d1 - d2);
                                to_hide_before = false;
                                call(tri, triangle, true, to_hide_before, status);
                            }
                        } else if d1 < -triangle.tolerance {
                            if d2 > triangle.tolerance {
                                triangle.param = d1 / (d1 - d2);
                                to_hide_before = true;
                                call(tri, triangle, true, to_hide_before, status);
                            } else {
                                call(tri, triangle, false, to_hide_before, status);
                            }
                        } else if d2 < -triangle.tolerance {
                            call(tri, triangle, false, to_hide_before, status);
                        }
                    }
                }
            }
        }
    }
}

#[inline]
fn clip_edge(
    va: XY,
    vb: XY,
    gr_a_lin: bool,
    points: &BiPointPoints,
    triangle: &Triangle,
    psta: &mut f64,
    pend: &mut f64,
    npi: &mut i32,
    o: &mut [bool; 2],
    m: &mut [bool; 2],
    p: &mut [f64; 2],
    npi_rej: &mut i32,
) -> bool {
    let ad = vb - va;
    let inv_mod = 1.0 / ad.modulus();
    let aa = XY::new(-ad.y(), ad.x()) * inv_mod;
    let a_dot = aa.dot(va);
    let d1 = aa.dot(points.pnt_p1_2d()) - a_dot;
    let d2 = aa.dot(points.pnt_p2_2d()) - a_dot;
    let mut cros_seg = false;
    let mut n1 = 0;

    if d1 > triangle.tolerance {
        if d2 < -triangle.tolerance {
            n1 = 2;
            cros_seg = true;
        }
    } else if d1 < -triangle.tolerance {
        if d2 > triangle.tolerance {
            n1 = -1;
            cros_seg = true;
        } else {
            return false;
        }
    } else if d2 > triangle.tolerance {
        cros_seg = false;
    } else if d2 < -triangle.tolerance {
        return false;
    } else {
        let (pd1, pd2) = if gr_a_lin {
            (
                (points.pnt_p1.x() - va.x()) / ad.x(),
                (points.pnt_p2.x() - va.x()) / ad.x(),
            )
        } else {
            (
                (points.pnt_p1.y() - va.y()) / ad.y(),
                (points.pnt_p2.y() - va.y()) / ad.y(),
            )
        };
        let classify = |pd: f64| -> i32 {
            if pd < -triangle.tol_param {
                1
            } else if pd < triangle.tol_param {
                2
            } else if pd - 1.0 < -triangle.tol_param {
                3
            } else if pd - 1.0 < triangle.tol_param {
                4
            } else {
                5
            }
        };
        let nn1 = classify(pd1);
        let nn2 = classify(pd2);
        match nn1 {
            3 => {
                if nn2 == 1 {
                    *pend = pd1 / (pd1 - pd2);
                } else if nn2 == 5 {
                    *pend = (1.0 - pd1) / (pd2 - pd1);
                }
            }
            1 => {
                if nn2 <= 2 {
                    return false;
                } else {
                    *psta = -pd1 / (pd2 - pd1);
                    if nn2 == 5 {
                        *pend = (1.0 - pd1) / (pd2 - pd1);
                    }
                }
            }
            5 => {
                if nn2 >= 4 {
                    return false;
                } else {
                    *psta = (pd1 - 1.0) / (pd1 - pd2);
                    if nn2 == 1 {
                        *pend = pd1 / (pd1 - pd2);
                    }
                }
            }
            2 => {
                if nn2 == 1 {
                    return false;
                } else if nn2 == 5 {
                    *pend = (1.0 - pd1) / (pd2 - pd1);
                }
            }
            4 => {
                if nn2 == 5 {
                    return false;
                } else if nn2 == 1 {
                    *pend = pd1 / (pd1 - pd2);
                }
            }
            _ => {}
        }
    }

    if cros_seg {
        let ad1 = if d1 < 0.0 { -d1 } else { d1 };
        let ad2 = if d2 < 0.0 { -d2 } else { d2 };
        let pp = ad1 / (ad1 + ad2);
        let pdp = if gr_a_lin {
            (points.pnt_p1.x() + (points.pnt_p2.x() - points.pnt_p1.x()) * pp - va.x()) / ad.x()
        } else {
            (points.pnt_p1.y() + (points.pnt_p2.y() - points.pnt_p1.y()) * pp - va.y()) / ad.y()
        };
        let mut outside_p = false;
        let mut multiple = false;
        if pdp < -triangle.tol_param {
            outside_p = true;
        } else if pdp < triangle.tol_param || (pdp - 1.0 >= -triangle.tol_param && pdp - 1.0 < triangle.tol_param) {
            multiple = true;
            let mut l = 0i32;
            while l <= *npi {
                if m[l as usize] {
                    outside_p = true;
                    if o[l as usize] != (n1 == -1) {
                        if l == 0 && *npi == 1 {
                            p[0] = p[1];
                            o[0] = o[1];
                            m[0] = m[1];
                        }
                        *npi -= 1;
                        *npi_rej += 1;
                    }
                }
                l += 1;
            }
        } else if pdp - 1.0 >= triangle.tol_param {
            outside_p = true;
        }

        if outside_p {
            *npi_rej += 1;
        } else {
            *npi += 1;
            if *npi < 2 {
                p[*npi as usize] = pp;
                o[*npi as usize] = n1 == -1;
                m[*npi as usize] = multiple;
            }
        }
    }
    true
}

/// `HLRAlgo_PolyData::hideByOneTriangle`.
pub fn hide_by_one_triangle(
    points: &BiPointPoints,
    triangle: &Triangle,
    crossing: bool,
    hide_before: bool,
    tr_flags: i32,
    status: &mut EdgeStatus,
) {
    let mut pend = 1.0;
    let mut psta = 0.0;
    let mut npi: i32 = -1;
    let mut o = [false, false];
    let mut m = [false, false];
    let mut p = [0.0, 0.0];
    let mut npi_rej: i32 = 0;

    if !clip_edge(
        triangle.v1, triangle.v2, (tr_flags & PolyMask::EMSK_GR_A_LIN1) != 0,
        points, triangle, &mut psta, &mut pend, &mut npi, &mut o, &mut m, &mut p, &mut npi_rej,
    ) {
        return;
    }
    if !clip_edge(
        triangle.v2, triangle.v3, (tr_flags & PolyMask::EMSK_GR_A_LIN2) != 0,
        points, triangle, &mut psta, &mut pend, &mut npi, &mut o, &mut m, &mut p, &mut npi_rej,
    ) {
        return;
    }
    if !clip_edge(
        triangle.v3, triangle.v1, (tr_flags & PolyMask::EMSK_GR_A_LIN3) != 0,
        points, triangle, &mut psta, &mut pend, &mut npi, &mut o, &mut m, &mut p, &mut npi_rej,
    ) {
        return;
    }

    if npi == -1 {
        if npi_rej >= 2 {
            return;
        }
    } else if npi == 0 {
        if o[0] {
            psta = p[0];
            pend = 1.0;
        } else {
            psta = 0.0;
            pend = p[0];
        }
    } else if npi == 1 {
        if p[0] > p[1] {
            psta = p[1];
            pend = p[0];
        } else {
            psta = p[0];
            pend = p[1];
        }
    }

    if crossing {
        if hide_before {
            if triangle.param - psta < triangle.tol_param {
                return;
            } else if triangle.param < pend {
                pend = triangle.param;
            }
        } else if pend - triangle.param < triangle.tol_param {
            return;
        } else if psta < triangle.param {
            psta = triangle.param;
        }
    }

    let mut total = if psta > 0.0 {
        psta < triangle.tol_param
    } else {
        psta > -triangle.tol_param
    };
    if total {
        let pfin = pend - 1.0;
        total = if pfin > 0.0 {
            pfin < triangle.tol_param
        } else {
            pfin > -triangle.tol_param
        };
    }
    if total {
        status.hide_all();
    } else {
        status.hide(psta, triangle.tol_param as f32, pend, triangle.tol_param as f32, false, false);
    }
}

/// `HLRAlgo_PolyShellData::ShellIndices`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ShellIndices {
    pub min: i32,
    pub max: i32,
}

/// `HLRAlgo_PolyShellData`.
#[derive(Clone, Debug, Default)]
pub struct PolyShellData {
    pub shell_indices: ShellIndices,
    pub seg_list: Vec<BiPoint>,
    /// 1-based face index -> PolyData (stored 0-based).
    pub poly_data: Vec<PolyData>,
    /// Indices into `poly_data` (0-based) for hiding faces.
    pub hiding_indices: Vec<usize>,
}

impl PolyShellData {
    pub fn new(nb_face: usize) -> Self {
        Self {
            shell_indices: ShellIndices::default(),
            seg_list: Vec::new(),
            poly_data: vec![PolyData::default(); nb_face],
            hiding_indices: Vec::new(),
        }
    }

    #[inline]
    pub fn hiding(&self) -> bool {
        !self.hiding_indices.is_empty()
    }

    pub fn update_global_min_max(&self, bnd_box: &mut BndBox) {
        for bp in &self.seg_list {
            let p = &bp.points;
            bnd_box.update_point(p.pnt_p1.x(), p.pnt_p1.y(), p.pnt_p1.z());
            bnd_box.update_point(p.pnt_p2.x(), p.pnt_p2.y(), p.pnt_p2.z());
        }
        for pd in &self.poly_data {
            pd.update_global_min_max(bnd_box);
        }
    }
}
