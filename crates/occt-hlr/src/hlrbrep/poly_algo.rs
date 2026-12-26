//! Port of `HLRBRep_PolyAlgo.{hxx,cxx}` and `HLRBRep_PolyHLRToShape.{hxx,lxx,cxx}`.

use crate::hlralgo::{
    BiPoint, BiPointPoints, EdgeIterator, EdgeStatus, PolyAlgo, PolyData, PolyHidingData,
    PolyInternalData, PolyMask, PolyShellData, Projector, TriangleData,
};
use crate::hlrbrep::types::{BiPnt2D, HlrEdge2d, HlrEdge2dKind, HlrResult, TypeOfResultingEdge};
use occt_geom::SurfaceType;
use occt_gp::precision::confusion;
use occt_gp::{Lin2d, Pnt, Pnt2d, Trsf, XY, XYZ};
use occt_mesh::{IncrementalMesh, MeshResult};
use occt_topo::brep::tool;
use occt_topo::brep::Continuity;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::Explorer as TopExpExplorer;
use occt_topo::topods::{Edge, Face, Shape};
use std::collections::HashMap;

const NMSK_VERT: i32 = 1;
const NMSK_OUT_L: i32 = 2;
const NMSK_NORM: i32 = 4;
const NMSK_FUCK: i32 = 8;
const NMSK_EDGE: i32 = 16;

/// Raw triangulation data for a face (matches OCCT `Poly_Triangulation` after face orientation).
#[derive(Clone, Debug)]
pub struct RawFacePoly {
    pub face_id: i32,
    pub reversed: bool,
    pub planar: bool,
    /// 3D node coordinates (in world space, already including face Location).
    pub nodes: Vec<XYZ>,
    /// Optional UV node coordinates (same length as `nodes`).
    pub uv_nodes: Vec<XY>,
    /// Optional per-node normals in world space (same length as `nodes`).
    pub normals: Vec<XYZ>,
    /// 1-based node indices `[n1, n2, n3]`.
    pub triangles: Vec<[i32; 3]>,
}

/// Raw edge polyline connecting 1 or 2 faces.
#[derive(Clone, Debug)]
pub struct RawPolyEdge {
    pub edge_id: i32,
    pub face1_idx: usize, // 0-based index into `shell.faces`
    pub poly1: Vec<i32>,  // 1-based node indices into `face1.nodes`
    pub face2_idx: Option<usize>,
    pub poly2: Vec<i32>,  // 1-based node indices into `face2.nodes`
    pub reg1: bool,
    pub regn: bool,
    pub degenerated: bool,
}

/// Raw free 3D edge not belonging to any face.
#[derive(Clone, Debug)]
pub struct RawFreeEdge {
    pub edge_id: i32,
    pub points: Vec<XYZ>,
}

/// Raw shell input for `HlrPolyAlgo::load_raw`.
#[derive(Clone, Debug, Default)]
pub struct RawPolyShape {
    pub closed: bool,
    pub faces: Vec<RawFacePoly>,
    pub edges: Vec<RawPolyEdge>,
    pub free_edges: Vec<RawFreeEdge>,
}

/// `HLRBRep_PolyAlgo`.
#[derive(Clone, Debug)]
pub struct HlrPolyAlgo {
    my_proj: Projector,
    my_algo: PolyAlgo,
    my_shapes: Vec<Shape>,
    my_raw: Vec<RawPolyShape>,
    my_meshes: Vec<Option<MeshResult>>,
    pub tol_sta: f64,
    pub tol_end: f64,
    pub tol_angular: f64,
    t_mat: [[f64; 3]; 3],
    t_loc: [f64; 3],
    ti_mat: [[f64; 3]; 3],
    ti_loc: [f64; 3],
    // For Hide/Show iteration
    my_edge_shapes: Vec<Shape>,
    my_face_shapes: Vec<Shape>,
}

impl Default for HlrPolyAlgo {
    fn default() -> Self {
        Self::new()
    }
}

impl HlrPolyAlgo {
    pub fn new() -> Self {
        Self {
            my_proj: Projector::default(),
            my_algo: PolyAlgo::new(),
            my_shapes: Vec::new(),
            my_raw: Vec::new(),
            my_meshes: Vec::new(),
            tol_sta: 0.1,
            tol_end: 0.9,
            tol_angular: 0.001,
            t_mat: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            t_loc: [0.0; 3],
            ti_mat: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            ti_loc: [0.0; 3],
            my_edge_shapes: Vec::new(),
            my_face_shapes: Vec::new(),
        }
    }

    pub fn set_projector(&mut self, p: Projector) {
        self.my_proj = p;
    }

    pub fn projector(&self) -> &Projector {
        &self.my_proj
    }

    pub fn algo(&self) -> &PolyAlgo {
        &self.my_algo
    }

    pub fn algo_mut(&mut self) -> &mut PolyAlgo {
        &mut self.my_algo
    }

    pub fn load(&mut self, shape: Shape) {
        self.my_shapes.push(shape);
        self.my_meshes.push(None);
    }

    pub fn load_with_mesh(&mut self, shape: Shape, mesh: MeshResult) {
        self.my_shapes.push(shape);
        self.my_meshes.push(Some(mesh));
    }

    pub fn load_raw(&mut self, raw: RawPolyShape) {
        self.my_raw.push(raw);
    }

    pub fn clear_shapes(&mut self) {
        self.my_shapes.clear();
        self.my_raw.clear();
        self.my_meshes.clear();
        self.my_algo.clear();
    }

    fn load_transforms(&mut self) {
        let trsf = self.my_proj.transformation();
        let tv = trsf.translation_part();
        self.t_loc = [tv.x(), tv.y(), tv.z()];
        let tm = trsf.vectorial_part();
        self.t_mat = [
            [tm.value(1, 1).unwrap_or(0.0), tm.value(1, 2).unwrap_or(0.0), tm.value(1, 3).unwrap_or(0.0)],
            [tm.value(2, 1).unwrap_or(0.0), tm.value(2, 2).unwrap_or(0.0), tm.value(2, 3).unwrap_or(0.0)],
            [tm.value(3, 1).unwrap_or(0.0), tm.value(3, 2).unwrap_or(0.0), tm.value(3, 3).unwrap_or(0.0)],
        ];
        let inv = self.my_proj.inverted_transformation();
        let iv = inv.translation_part();
        self.ti_loc = [iv.x(), iv.y(), iv.z()];
        let im = inv.vectorial_part();
        self.ti_mat = [
            [im.value(1, 1).unwrap_or(0.0), im.value(1, 2).unwrap_or(0.0), im.value(1, 3).unwrap_or(0.0)],
            [im.value(2, 1).unwrap_or(0.0), im.value(2, 2).unwrap_or(0.0), im.value(2, 3).unwrap_or(0.0)],
            [im.value(3, 1).unwrap_or(0.0), im.value(3, 2).unwrap_or(0.0), im.value(3, 3).unwrap_or(0.0)],
        ];
    }

    #[inline]
    fn t_multiply(&self, x: &mut f64, y: &mut f64, z: &mut f64, vpo: bool) {
        let tx = if vpo { 0.0 } else { self.t_loc[0] };
        let ty = if vpo { 0.0 } else { self.t_loc[1] };
        let tz = if vpo { 0.0 } else { self.t_loc[2] };
        let xt = self.t_mat[0][0] * *x + self.t_mat[0][1] * *y + self.t_mat[0][2] * *z + tx;
        let yt = self.t_mat[1][0] * *x + self.t_mat[1][1] * *y + self.t_mat[1][2] * *z + ty;
        let zt = self.t_mat[2][0] * *x + self.t_mat[2][1] * *y + self.t_mat[2][2] * *z + tz;
        *x = xt;
        *y = yt;
        *z = zt;
    }

    #[inline]
    fn ti_multiply(&self, x: &mut f64, y: &mut f64, z: &mut f64, vpo: bool) {
        let tx = if vpo { 0.0 } else { self.ti_loc[0] };
        let ty = if vpo { 0.0 } else { self.ti_loc[1] };
        let tz = if vpo { 0.0 } else { self.ti_loc[2] };
        let xt = self.ti_mat[0][0] * *x + self.ti_mat[0][1] * *y + self.ti_mat[0][2] * *z + tx;
        let yt = self.ti_mat[1][0] * *x + self.ti_mat[1][1] * *y + self.ti_mat[1][2] * *z + ty;
        let zt = self.ti_mat[2][0] * *x + self.ti_mat[2][1] * *y + self.ti_mat[2][2] * *z + tz;
        *x = xt;
        *y = yt;
        *z = zt;
    }

    fn average_normal(
        pid: &PolyInternalData,
        i_node: i32,
    ) -> Option<XYZ> {
        let mut is_ok = false;
        let mut j_node = 0i32;
        let mut x = 0.0;
        let mut y = 0.0;
        let mut z = 0.0;
        let mut iiii = pid.pinod[i_node as usize].indices.nd_sg;
        while iiii != 0 && !is_ok {
            let seg = pid.piseg[iiii as usize];
            if seg.conex1 != 0 {
                add_normal_on_triangle(pid, seg.conex1, i_node, &mut j_node, &mut x, &mut y, &mut z, &mut is_ok);
            }
            if seg.conex2 != 0 {
                add_normal_on_triangle(pid, seg.conex2, i_node, &mut j_node, &mut x, &mut y, &mut z, &mut is_ok);
            }
            iiii = if seg.lst_sg1 == i_node { seg.nxt_sg1 } else { seg.nxt_sg2 };
        }
        if j_node != 0 {
            let mut k_node = 0i32;
            iiii = pid.pinod[i_node as usize].indices.nd_sg;
            while iiii != 0 && !is_ok {
                let seg = pid.piseg[iiii as usize];
                if seg.conex1 != 0 {
                    add_normal_on_triangle(pid, seg.conex1, j_node, &mut k_node, &mut x, &mut y, &mut z, &mut is_ok);
                }
                if seg.conex2 != 0 {
                    add_normal_on_triangle(pid, seg.conex2, j_node, &mut k_node, &mut x, &mut y, &mut z, &mut is_ok);
                }
                iiii = if seg.lst_sg1 == j_node { seg.nxt_sg1 } else { seg.nxt_sg2 };
            }
        }
        let d = (x * x + y * y + z * z).sqrt();
        if is_ok && d >= 1.0e-10 {
            Some(XYZ::new(x, y, z))
        } else {
            None
        }
    }

    fn orient_triangle(&self, pid: &mut PolyInternalData, i_tri: usize) {
        let tri = pid.tdata[i_tri];
        let n1 = pid.pinod[tri.node1 as usize];
        let n2 = pid.pinod[tri.node2 as usize];
        let n3 = pid.pinod[tri.node3 as usize];
        let o1 = (n1.indices.flag & NMSK_OUT_L) != 0;
        let o2 = (n2.indices.flag & NMSK_OUT_L) != 0;
        let o3 = (n3.indices.flag & NMSK_OUT_L) != 0;
        let mut flags = tri.flags;
        flags &= !PolyMask::FMSK_FLAT;
        flags &= !PolyMask::FMSK_ON_OUT_L;

        if o1 && o2 && o3 {
            flags |= PolyMask::FMSK_SIDE;
            flags &= !PolyMask::FMSK_BACK;
            flags |= PolyMask::FMSK_ON_OUT_L;
        } else {
            let (s1, s2, s3) = (n1.data.scal, n2.data.scal, n3.data.scal);
            let as1 = if s1 < 0.0 { -s1 } else { s1 };
            let as2 = if s2 < 0.0 { -s2 } else { s2 };
            let as3 = if s3 < 0.0 { -s3 } else { s3 };
            let mut s = 0.0;
            let mut a_s = 0.0;
            if !o1 { s = s1; a_s = as1; }
            if !o2 && a_s < as2 { s = s2; a_s = as2; }
            if !o3 && a_s < as3 { s = s3; }
            flags &= !PolyMask::FMSK_SIDE;
            if s > 0.0 {
                flags |= PolyMask::FMSK_BACK;
            } else {
                flags &= !PolyMask::FMSK_BACK;
            }

            let mut d12 = n2.data.point - n1.data.point;
            let d12_norm = d12.modulus();
            let mut d23 = n3.data.point - n2.data.point;
            let d23_norm = d23.modulus();
            let d31 = n1.data.point - n3.data.point;
            let d31_norm = d31.modulus();
            if d12_norm <= 1.0e-10 || d23_norm < 1.0e-10 || d31_norm < 1.0e-10 {
                flags |= PolyMask::FMSK_FLAT | PolyMask::FMSK_SIDE;
                flags &= !PolyMask::FMSK_BACK;
            } else {
                d12 = d12 * (1.0 / d12_norm);
                d23 = d23 * (1.0 / d23_norm);
                let mut d = d12.crossed(d23);
                let d_norm = d.modulus();
                if d_norm < 1.0e-5 {
                    flags |= PolyMask::FMSK_FLAT | PolyMask::FMSK_SIDE;
                    flags &= !PolyMask::FMSK_BACK;
                } else {
                    let mut o = if self.my_proj.perspective() {
                        d = d * (1.0 / d_norm);
                        let focus = self.my_proj.focus().unwrap_or(0.0);
                        d.z() * focus - d.dot(n1.data.point)
                    } else {
                        d.z() / d_norm
                    };
                    if o < 0.0 {
                        flags |= PolyMask::FMSK_OR_BACK;
                        o = -o;
                    } else {
                        flags &= !PolyMask::FMSK_OR_BACK;
                    }
                    if o < 1.0e-10 {
                        flags |= PolyMask::FMSK_SIDE;
                        flags &= !PolyMask::FMSK_BACK;
                    }
                }
            }
        }
        let is_back = (flags & PolyMask::FMSK_BACK) != 0;
        let is_or_back = (flags & PolyMask::FMSK_OR_BACK) != 0;
        if (!is_back && is_or_back) || (is_back && !is_or_back) {
            flags |= PolyMask::FMSK_FR_BACK;
        } else {
            flags &= !PolyMask::FMSK_FR_BACK;
        }
        pid.tdata[i_tri].flags = flags;
    }

    fn process_raw_shell(&self, raw: &RawPolyShape) -> PolyShellData {
        let nb_faces = raw.faces.len();
        let mut psd = PolyShellData::new(nb_faces);
        let mut pids: Vec<PolyInternalData> = Vec::with_capacity(nb_faces);

        for f in &raw.faces {
            let mut pid = PolyInternalData::new(f.nodes.len(), f.triangles.len());
            pid.planar = f.planar;
            for (ti, tri) in f.triangles.iter().enumerate() {
                let (n1, n2, n3) = if f.reversed {
                    (tri[2], tri[1], tri[0])
                } else {
                    (tri[0], tri[1], tri[2])
                };
                pid.tdata[ti + 1] = TriangleData {
                    node1: n1,
                    node2: n2,
                    node3: n3,
                    flags: 0,
                };
            }
            for (ni, p) in f.nodes.iter().enumerate() {
                let (mut x, mut y, mut z) = (p.x(), p.y(), p.z());
                self.t_multiply(&mut x, &mut y, &mut z, false);
                let node = &mut pid.pinod[ni + 1];
                node.indices.nd_sg = 0;
                node.indices.flag = 0;
                node.data.point = XYZ::new(x, y, z);
                if ni < f.uv_nodes.len() {
                    node.data.uv = f.uv_nodes[ni];
                }
                if ni < f.normals.len() {
                    node.data.normal = f.normals[ni];
                }
            }
            pid.update_links();

            // Compute normals and scalar product with eye direction.
            if !f.normals.is_empty() || !f.planar {
                for ni in 1..=f.nodes.len() {
                    let has_explicit = !f.normals.is_empty()
                        && pid.pinod[ni].data.normal.square_modulus() >= confusion();
                    let normal_opt = if has_explicit {
                        let (mut nx, mut ny, mut nz) = (
                            pid.pinod[ni].data.normal.x(),
                            pid.pinod[ni].data.normal.y(),
                            pid.pinod[ni].data.normal.z(),
                        );
                        self.t_multiply(&mut nx, &mut ny, &mut nz, true);
                        let mut n = XYZ::new(nx, ny, nz);
                        if let Some(avg) = Self::average_normal(&pid, ni as i32) {
                            if n.dot(avg) < 0.0 {
                                n = -n;
                            }
                        }
                        Some(n)
                    } else if !f.planar {
                        Self::average_normal(&pid, ni as i32).and_then(|avg| {
                            let m = avg.modulus();
                            if m > 1.0e-12 {
                                Some(avg * (1.0 / m))
                            } else {
                                None
                            }
                        })
                    } else {
                        None
                    };
                    if let Some(n) = normal_opt {
                        pid.pinod[ni].data.normal = n;
                        let mut eye_dir = XYZ::new(0.0, 0.0, -1.0);
                        if self.my_proj.perspective() {
                            let focus = self.my_proj.focus().unwrap_or(0.0);
                            let pt = pid.pinod[ni].data.point;
                            eye_dir = XYZ::new(pt.x(), pt.y(), pt.z() - focus);
                            let m = eye_dir.modulus();
                            if m > 0.0 {
                                eye_dir = eye_dir * (1.0 / m);
                            }
                        }
                        pid.pinod[ni].data.scal = pid.pinod[ni].data.normal.dot(eye_dir);
                        if pid.pinod[ni].data.scal.abs() < self.tol_angular {
                            pid.pinod[ni].data.scal = 0.0;
                            pid.pinod[ni].indices.flag |= NMSK_OUT_L;
                        }
                        pid.pinod[ni].indices.flag |= NMSK_NORM;
                    } else {
                        pid.pinod[ni].indices.flag &= !NMSK_NORM;
                        pid.pinod[ni].data.scal = 0.0;
                    }
                }
            }

            for ti in 1..=f.triangles.len() {
                self.orient_triangle(&mut pid, ti);
            }
            pids.push(pid);
        }

        // Build edge bi-points with connexity.
        for e in &raw.edges {
            if e.poly1.is_empty() {
                continue;
            }
            let f1_id = raw.faces[e.face1_idx].face_id;
            let pid1 = &mut pids[e.face1_idx];
            if let (Some(&first), Some(&last)) = (e.poly1.first(), e.poly1.last()) {
                pid1.pinod[first as usize].indices.flag |= NMSK_VERT;
                pid1.pinod[last as usize].indices.flag |= NMSK_VERT;
            }
            if e.poly1.len() == 2 && e.degenerated {
                let n1 = e.poly1[0] as usize;
                let n2 = e.poly1[1] as usize;
                pid1.pinod[n1].indices.flag |= NMSK_FUCK;
                pid1.pinod[n2].indices.flag |= NMSK_FUCK;
                continue;
            }

            if let Some(f2_idx) = e.face2_idx {
                let f2_id = raw.faces[f2_idx].face_id;
                let nb_pol = e.poly1.len().min(e.poly2.len());
                if nb_pol < 2 {
                    continue;
                }
                if e.face1_idx != f2_idx {
                    let (p1, p2) = if e.face1_idx < f2_idx {
                        let (l, r) = pids.split_at_mut(f2_idx);
                        (&mut l[e.face1_idx], &mut r[0])
                    } else {
                        let (l, r) = pids.split_at_mut(e.face1_idx);
                        (&mut r[0], &mut l[f2_idx])
                    };
                    p1.pinod[e.poly1[0] as usize].indices.flag |= NMSK_VERT | NMSK_EDGE;
                    p1.pinod[e.poly1[nb_pol - 1] as usize].indices.flag |= NMSK_VERT;
                    p2.pinod[e.poly2[0] as usize].indices.flag |= NMSK_VERT | NMSK_EDGE;
                    p2.pinod[e.poly2[nb_pol - 1] as usize].indices.flag |= NMSK_VERT;

                    for i in 1..nb_pol {
                        let i1p1 = e.poly1[i - 1];
                        let i1p2 = e.poly1[i];
                        let i2p1 = e.poly2[i - 1];
                        let i2p2 = e.poly2[i];
                        p1.pinod[i1p2 as usize].indices.flag |= NMSK_EDGE;
                        p2.pinod[i2p2 as usize].indices.flag |= NMSK_EDGE;
                        let pt1 = p1.pinod[i1p1 as usize].data.point;
                        let pt2 = p1.pinod[i1p2 as usize].data.point;
                        let (mut xt1, mut yt1, mut zt1) = (pt1.x(), pt1.y(), pt1.z());
                        let (mut xt2, mut yt2, mut zt2) = (pt2.x(), pt2.y(), pt2.z());
                        self.ti_multiply(&mut xt1, &mut yt1, &mut zt1, false);
                        self.ti_multiply(&mut xt2, &mut yt2, &mut zt2, false);
                        psd.seg_list.push(BiPoint::new_face2(
                            xt1, yt1, zt1, xt2, yt2, zt2,
                            pt1.x(), pt1.y(), pt1.z(), pt2.x(), pt2.y(), pt2.z(),
                            e.edge_id,
                            f1_id, i1p1, i1p2,
                            f2_id, i2p1, i2p2,
                            e.reg1, e.regn, false, false,
                        ));
                    }
                } else {
                    // Seam edge on same face
                    let p1 = &mut pids[e.face1_idx];
                    for i in 1..nb_pol {
                        let i1p1 = e.poly1[i - 1];
                        let i1p2 = e.poly1[i];
                        let i2p1 = e.poly2[i - 1];
                        let i2p2 = e.poly2[i];
                        p1.pinod[i1p1 as usize].indices.flag |= NMSK_EDGE;
                        p1.pinod[i1p2 as usize].indices.flag |= NMSK_EDGE;
                        let pt1 = p1.pinod[i1p1 as usize].data.point;
                        let pt2 = p1.pinod[i1p2 as usize].data.point;
                        let (mut xt1, mut yt1, mut zt1) = (pt1.x(), pt1.y(), pt1.z());
                        let (mut xt2, mut yt2, mut zt2) = (pt2.x(), pt2.y(), pt2.z());
                        self.ti_multiply(&mut xt1, &mut yt1, &mut zt1, false);
                        self.ti_multiply(&mut xt2, &mut yt2, &mut zt2, false);
                        psd.seg_list.push(BiPoint::new_face2(
                            xt1, yt1, zt1, xt2, yt2, zt2,
                            pt1.x(), pt1.y(), pt1.z(), pt2.x(), pt2.y(), pt2.z(),
                            e.edge_id,
                            f1_id, i1p1, i1p2,
                            f1_id, i2p1, i2p2,
                            e.reg1, e.regn, false, false,
                        ));
                    }
                }
            } else {
                // Single-face boundary edge
                let p1 = &mut pids[e.face1_idx];
                p1.pinod[e.poly1[0] as usize].indices.flag |= NMSK_EDGE;
                for i in 1..e.poly1.len() {
                    let i1p1 = e.poly1[i - 1];
                    let i1p2 = e.poly1[i];
                    p1.pinod[i1p2 as usize].indices.flag |= NMSK_EDGE;
                    let pt1 = p1.pinod[i1p1 as usize].data.point;
                    let pt2 = p1.pinod[i1p2 as usize].data.point;
                    let (mut xt1, mut yt1, mut zt1) = (pt1.x(), pt1.y(), pt1.z());
                    let (mut xt2, mut yt2, mut zt2) = (pt2.x(), pt2.y(), pt2.z());
                    self.ti_multiply(&mut xt1, &mut yt1, &mut zt1, false);
                    self.ti_multiply(&mut xt2, &mut yt2, &mut zt2, false);
                    psd.seg_list.push(BiPoint::new_face1(
                        xt1, yt1, zt1, xt2, yt2, zt2,
                        pt1.x(), pt1.y(), pt1.z(), pt2.x(), pt2.y(), pt2.z(),
                        e.edge_id, f1_id, i1p1, i1p2,
                        false, false, false, false,
                    ));
                }
            }
        }

        // Add free edges.
        for fe in &raw.free_edges {
            for i in 1..fe.points.len() {
                let p1 = fe.points[i - 1];
                let p2 = fe.points[i];
                let (mut xt1, mut yt1, mut zt1) = (p1.x(), p1.y(), p1.z());
                let (mut xt2, mut yt2, mut zt2) = (p2.x(), p2.y(), p2.z());
                self.t_multiply(&mut xt1, &mut yt1, &mut zt1, false);
                self.t_multiply(&mut xt2, &mut yt2, &mut zt2, false);
                psd.seg_list.push(BiPoint::new_flags(
                    p1.x(), p1.y(), p1.z(), p2.x(), p2.y(), p2.z(),
                    xt1, yt1, zt1, xt2, yt2, zt2,
                    fe.edge_id, false, false, false, false,
                ));
            }
        }

        // Detect and insert outline segments along silhouette transitions (smooth surfaces with normals).
        for (fi, pid) in pids.iter_mut().enumerate() {
            let mut is_int_outl = false;
            let nb_segs = pid.nb_piseg;
            for si in 1..=nb_segs {
                let seg = pid.piseg[si];
                if seg.conex1 == 0 || seg.conex2 == 0 {
                    continue;
                }
                let ip1 = seg.lst_sg1;
                let ip2 = seg.lst_sg2;
                let n1 = pid.pinod[ip1 as usize];
                let n2 = pid.pinod[ip2 as usize];
                if (n1.indices.flag & NMSK_OUT_L) != 0 && (n2.indices.flag & NMSK_OUT_L) != 0 {
                    is_int_outl = true;
                } else if (n1.data.scal >= self.tol_angular && n2.data.scal <= -self.tol_angular)
                    || (n2.data.scal >= self.tol_angular && n1.data.scal <= -self.tol_angular)
                {
                    is_int_outl = true;
                    let mut coef = n1.data.scal / (n2.data.scal - n1.data.scal);
                    if coef < 0.0 { coef = -coef; }
                    let move_p1 = coef < 0.5;
                    let coef2 = 1.0 - coef;
                    let p3 = n1.data.point * coef2 + n2.data.point * coef;
                    if move_p1 && (n1.indices.flag & NMSK_EDGE) == 0 && coef < self.tol_sta {
                        pid.pinod[ip1 as usize].data.point = p3;
                        pid.pinod[ip1 as usize].data.scal = 0.0;
                        pid.pinod[ip1 as usize].indices.flag |= NMSK_OUT_L;
                        self.orient_triangle(pid, seg.conex1 as usize);
                        self.orient_triangle(pid, seg.conex2 as usize);
                    } else if !move_p1 && (n2.indices.flag & NMSK_EDGE) == 0 && coef > self.tol_end {
                        pid.pinod[ip2 as usize].data.point = p3;
                        pid.pinod[ip2 as usize].data.scal = 0.0;
                        pid.pinod[ip2 as usize].indices.flag |= NMSK_OUT_L;
                        self.orient_triangle(pid, seg.conex1 as usize);
                        self.orient_triangle(pid, seg.conex2 as usize);
                    } else {
                        let ip3 = pid.add_node(n1.data, n2.data, coef, p3.x(), p3.y(), p3.z());
                        pid.split_edge(ip1, ip2, ip3);
                        pid.pinod[ip3 as usize].data.scal = 0.0;
                        pid.pinod[ip3 as usize].indices.flag |= NMSK_OUT_L;
                        let mut seg_cur = pid.pinod[ip3 as usize].indices.nd_sg;
                        while seg_cur != 0 {
                            let s = pid.piseg[seg_cur as usize];
                            if s.conex1 != 0 { self.orient_triangle(pid, s.conex1 as usize); }
                            if s.conex2 != 0 { self.orient_triangle(pid, s.conex2 as usize); }
                            seg_cur = if s.lst_sg1 == ip3 { s.nxt_sg1 } else { s.nxt_sg2 };
                        }
                    }
                }
            }
            if is_int_outl {
                pid.int_out_l = true;
            }
            let _ = fi;
        }

        // Map face_id -> index in pids.
        let face_id_to_idx: HashMap<i32, usize> = raw
            .faces
            .iter()
            .enumerate()
            .map(|(i, f)| (f.face_id, i))
            .collect();

        // UpdateOutLines: emit internal silhouette bi-points where adjacent triangles flip front/back.
        for (fi, pid) in pids.iter_mut().enumerate() {
            if !pid.int_out_l {
                continue;
            }
            let f_id = raw.faces[fi].face_id;
            for si in 1..=pid.nb_piseg {
                let psg = pid.piseg[si];
                let (it1, it2) = (psg.conex1 as usize, psg.conex2 as usize);
                if it1 != 0 && it2 != 0 && it1 != it2 {
                    let f1 = pid.tdata[it1].flags;
                    let f2 = pid.tdata[it2].flags;
                    let is_outl = tri_pair_is_outline(f1, f2);
                    if is_outl {
                        let (pd, pf) = (psg.lst_sg1, psg.lst_sg2);
                        mark_outline_edge(&mut pid.tdata[it1], pd, pf);
                        mark_outline_edge(&mut pid.tdata[it2], pd, pf);
                        let p1 = pid.pinod[pd as usize].data.point;
                        let p2 = pid.pinod[pf as usize].data.point;
                        let (mut xt1, mut yt1, mut zt1) = (p1.x(), p1.y(), p1.z());
                        let (mut xt2, mut yt2, mut zt2) = (p2.x(), p2.y(), p2.z());
                        self.ti_multiply(&mut xt1, &mut yt1, &mut zt1, false);
                        self.ti_multiply(&mut xt2, &mut yt2, &mut zt2, false);
                        psd.seg_list.push(BiPoint::new_face2_flag(
                            xt1, yt1, zt1, xt2, yt2, zt2,
                            p1.x(), p1.y(), p1.z(), p2.x(), p2.y(), p2.z(),
                            f_id, f_id, pd, pf, f_id, pd, pf, 12,
                        ));
                    }
                }
            }
        }

        // UpdateEdgesBiPoints: mark hidden/outline flags on edge bi-points.
        for bp in &mut psd.seg_list {
            let idx = bp.indices;
            if idx.face_conex1 != 0 && idx.face_conex2 != 0 {
                if let (Some(&fi1), Some(&fi2)) = (
                    face_id_to_idx.get(&idx.face_conex1),
                    face_id_to_idx.get(&idx.face_conex2),
                ) {
                    let itri1 = find_triangle(&pids[fi1], idx.face1_pt1, idx.face1_pt2);
                    let itri2 = find_triangle(&pids[fi2], idx.face2_pt1, idx.face2_pt2);
                    if itri1 != 0 && itri2 != 0 && (idx.face_conex1 != idx.face_conex2 || itri1 != itri2) {
                        let f1 = pids[fi1].tdata[itri1 as usize].flags;
                        let f2 = pids[fi2].tdata[itri2 as usize].flags;
                        if raw.closed {
                            let b1 = (f1 & PolyMask::FMSK_BACK) != 0;
                            let b2 = (f2 & PolyMask::FMSK_BACK) != 0;
                            let s1 = (f1 & PolyMask::FMSK_SIDE) != 0;
                            let s2 = (f2 & PolyMask::FMSK_SIDE) != 0;
                            if (b1 && b2) || (s1 && s2) || (b1 && s2) || (s1 && b2) {
                                bp.set_hidden(true);
                            }
                        }
                        bp.set_out_line(tri_pair_is_outline(f1, f2));
                    }
                }
            }
        }

        // UpdatePolyData: build hiding PolyData per face.
        for (fi, pid) in pids.iter_mut().enumerate() {
            let f_id = raw.faces[fi].face_id;
            let nodes: Vec<XYZ> = (1..=pid.nb_pinod)
                .map(|ni| pid.pinod[ni].data.point)
                .collect();
            let mut t_data = Vec::with_capacity(pid.nb_tdata);
            let mut nb_hidden = 0usize;
            for ti in 1..=pid.nb_tdata {
                let mut t = pid.tdata[ti];
                if (t.flags & PolyMask::FMSK_SIDE) == 0 {
                    if (t.flags & PolyMask::FMSK_OR_BACK) != 0 {
                        std::mem::swap(&mut t.node1, &mut t.node3);
                        t.flags |= PolyMask::FMSK_BACK;
                    } else {
                        t.flags &= !PolyMask::FMSK_BACK;
                    }
                }
                if (t.flags & PolyMask::FMSK_SIDE) == 0
                    && ((t.flags & PolyMask::FMSK_BACK) == 0 || !raw.closed)
                {
                    t.flags |= PolyMask::FMSK_HIDING;
                    nb_hidden += 1;
                } else {
                    t.flags &= !PolyMask::FMSK_HIDING;
                }
                t_data.push(t);
            }
            let ph_dat = vec![PolyHidingData::default(); nb_hidden];
            let mut pd = PolyData::new();
            pd.face_indices.index = f_id;
            pd.nodes = nodes;
            pd.t_data = t_data;
            pd.ph_dat = ph_dat;
            psd.poly_data[fi] = pd;
        }

        psd
    }

    fn build_raw_from_shape(shape: &Shape, mesh: &MeshResult) -> Vec<RawPolyShape> {
        let mut shells_out = Vec::new();
        let mut seen_faces = std::collections::HashSet::new();

        // Collect all shells in shape.
        let mut shell_exp = TopExpExplorer::new(shape, ShapeEnum::Shell, ShapeEnum::Vertex);
        while shell_exp.more() {
            let sh = shell_exp.current().clone();
            let closed = is_shell_closed(&sh);
            let mut faces_in_shell = Vec::new();
            let mut f_exp = TopExpExplorer::new(&sh, ShapeEnum::Face, ShapeEnum::Vertex);
            while f_exp.more() {
                if f_exp.current().shape_type() == ShapeEnum::Face {
                    let f = Face::from_shape_unchecked(f_exp.current().clone());
                    if seen_faces.insert((f.tshape_addr(), f.location().hash_code())) {
                        faces_in_shell.push(f);
                    }
                }
                f_exp.next();
            }
            if !faces_in_shell.is_empty() {
                shells_out.push(raw_shell_from_faces(&faces_in_shell, closed, mesh));
            }
            shell_exp.next();
        }

        // Isolated faces not in a shell.
        let mut iso_faces = Vec::new();
        let mut f_exp = TopExpExplorer::new(shape, ShapeEnum::Face, ShapeEnum::Shell);
        while f_exp.more() {
            if f_exp.current().shape_type() == ShapeEnum::Face {
                let f = Face::from_shape_unchecked(f_exp.current().clone());
                if seen_faces.insert((f.tshape_addr(), f.location().hash_code())) {
                    iso_faces.push(f);
                }
            }
            f_exp.next();
        }
        if !iso_faces.is_empty() {
            shells_out.push(raw_shell_from_faces(&iso_faces, false, mesh));
        }
        shells_out
    }

    /// `HLRBRep_PolyAlgo::Update`.
    pub fn update(&mut self) {
        self.my_algo.clear();
        self.my_edge_shapes.clear();
        self.my_face_shapes.clear();
        self.load_transforms();

        let mut all_shells = Vec::new();
        for raw in &self.my_raw {
            all_shells.push(self.process_raw_shell(raw));
        }
        for i in 0..self.my_shapes.len() {
            let owned_mesh;
            let mesh = if let Some(ref m) = self.my_meshes[i] {
                m
            } else {
                owned_mesh = IncrementalMesh::new(&self.my_shapes[i], 0.1, false, 0.5);
                owned_mesh.result()
            };
            let raws = Self::build_raw_from_shape(&self.my_shapes[i], mesh);
            for raw in &raws {
                all_shells.push(self.process_raw_shell(raw));
            }
        }
        self.my_algo.shells = all_shells;
        self.my_algo.update();
    }

    pub fn init_hide(&mut self) {
        self.my_algo.init_hide();
    }

    #[inline]
    pub fn more_hide(&self) -> bool {
        self.my_algo.more_hide()
    }

    pub fn next_hide(&mut self) {
        self.my_algo.next_hide();
    }

    pub fn hide(&mut self) -> (BiPointPoints, EdgeStatus, i32, bool, bool, bool, bool) {
        self.my_algo.hide()
    }

    pub fn init_show(&mut self) {
        self.my_algo.init_show();
    }

    #[inline]
    pub fn more_show(&self) -> bool {
        self.my_algo.more_show()
    }

    pub fn next_show(&mut self) {
        self.my_algo.next_show();
    }

    pub fn show(&self) -> (BiPointPoints, i32, bool, bool, bool, bool) {
        self.my_algo.show()
    }
}

fn tri_pair_is_outline(f1: i32, f2: i32) -> bool {
    let s1 = (f1 & PolyMask::FMSK_SIDE) != 0;
    let s2 = (f2 & PolyMask::FMSK_SIDE) != 0;
    let b1 = (f1 & PolyMask::FMSK_BACK) != 0;
    let b2 = (f2 & PolyMask::FMSK_BACK) != 0;
    if !s1 && !s2 {
        b1 != b2
    } else if s1 && s2 {
        false
    } else if s1 {
        (f1 & PolyMask::FMSK_FLAT) == 0 && !b2
    } else {
        (f2 & PolyMask::FMSK_FLAT) == 0 && !b1
    }
}

fn mark_outline_edge(tri: &mut TriangleData, pd: i32, pf: i32) {
    let mut tn1 = tri.node1;
    let tn2 = tri.node2;
    let mut tn3 = tri.node3;
    if (tri.flags & PolyMask::FMSK_SIDE) == 0 && (tri.flags & PolyMask::FMSK_OR_BACK) != 0 {
        std::mem::swap(&mut tn1, &mut tn3);
    }
    if (tn1 == pd && tn2 == pf) || (tn1 == pf && tn2 == pd) {
        tri.flags |= PolyMask::EMSK_OUT_LIN1;
    } else if (tn2 == pd && tn3 == pf) || (tn2 == pf && tn3 == pd) {
        tri.flags |= PolyMask::EMSK_OUT_LIN2;
    } else if (tn3 == pd && tn1 == pf) || (tn3 == pf && tn1 == pd) {
        tri.flags |= PolyMask::EMSK_OUT_LIN3;
    }
}

fn find_triangle(pid: &PolyInternalData, ip1: i32, ip2: i32) -> i32 {
    let mut iiii = pid.pinod[ip1 as usize].indices.nd_sg;
    while iiii != 0 {
        let s = pid.piseg[iiii as usize];
        if s.lst_sg1 == ip1 {
            if s.lst_sg2 == ip2 {
                return s.conex1;
            }
            iiii = s.nxt_sg1;
        } else if s.lst_sg1 == ip2 {
            return s.conex1;
        } else {
            iiii = s.nxt_sg2;
        }
    }
    0
}

fn add_normal_on_triangle(
    pid: &PolyInternalData,
    i_tri: i32,
    i_node: i32,
    j_node: &mut i32,
    x: &mut f64,
    y: &mut f64,
    z: &mut f64,
    is_ok: &mut bool,
) {
    let tri = pid.tdata[i_tri as usize];
    let p1 = pid.pinod[tri.node1 as usize].data.point;
    let p2 = pid.pinod[tri.node2 as usize].data.point;
    let p3 = pid.pinod[tri.node3 as usize].data.point;
    let d1 = p2 - p1;
    let d1n = d1.modulus();
    if d1n < 1.0e-10 {
        if tri.node1 == i_node { *j_node = tri.node2; }
        else if tri.node2 == i_node { *j_node = tri.node1; }
        return;
    }
    let d2 = p3 - p2;
    let d2n = d2.modulus();
    if d2n < 1.0e-10 {
        if tri.node2 == i_node { *j_node = tri.node3; }
        else if tri.node3 == i_node { *j_node = tri.node2; }
        return;
    }
    let d3 = p1 - p3;
    let d3n = d3.modulus();
    if d3n < 1.0e-10 {
        if tri.node3 == i_node { *j_node = tri.node1; }
        else if tri.node1 == i_node { *j_node = tri.node3; }
        return;
    }
    let dn = d1.crossed(d2) * (1.0 / (d1n * d2n));
    if dn.modulus() > 1.0e-10 {
        *is_ok = true;
        *x += dn.x();
        *y += dn.y();
        *z += dn.z();
    }
}

fn is_shell_closed(sh: &Shape) -> bool {
    if sh.closed() {
        return true;
    }
    let mut counts: HashMap<(usize, u64), i32> = HashMap::new();
    let mut exp = TopExpExplorer::new(sh, ShapeEnum::Edge, ShapeEnum::Vertex);
    while exp.more() {
        if exp.current().shape_type() == ShapeEnum::Edge {
            let e = Edge::from_shape_unchecked(exp.current().clone());
            if !tool::degenerated(&e) {
                let c = counts.entry((e.tshape_addr(), e.location().hash_code())).or_insert(0);
                match e.orientation() {
                    Orientation::Forward => *c += 1,
                    Orientation::Reversed => *c -= 1,
                    _ => {}
                }
            }
        }
        exp.next();
    }
    !counts.is_empty() && counts.values().all(|&c| c == 0)
}

fn raw_shell_from_faces(faces: &[Face], closed: bool, mesh: &MeshResult) -> RawPolyShape {
    let mut raw_faces = Vec::new();
    let mut edge_map: HashMap<(usize, u64), Vec<(usize, Edge, Vec<i32>)>> = HashMap::new();

    for (fi, f) in faces.iter().enumerate() {
        let Some((mf_idx, moved)) = mesh.occurrence_of(f) else {
            continue;
        };
        let Some(tri) = mesh.triangulation_of(mf_idx) else {
            continue;
        };
        let (surf_opt, loc) = tool::surface(f);
        let trsf = if !loc.is_identity() { *loc.transformation() } else { Trsf::new() };
        let planar = surf_opt
            .as_ref()
            .and_then(|s| occt_geom::GeomAdaptorSurface::new(s).ok())
            .is_some_and(|ad| ad.get_type() == SurfaceType::Plane);

        let nodes: Vec<XYZ> = tri
            .nodes
            .iter()
            .map(|p| {
                // (placed already, but for a face shown from another place)
                let mut q = *p;
                if let Some(t) = &moved {
                    q.transform(t);
                }
                q.xyz()
            })
            .collect();
        let uv_nodes: Vec<XY> = tri.uv_nodes.iter().map(|uv| XY::new(uv.x(), uv.y())).collect();
        let triangles: Vec<[i32; 3]> = tri
            .triangles
            .iter()
            .map(|t| [t[0] as i32, t[1] as i32, t[2] as i32])
            .collect();

        // Compute normals from surface when non-planar and UVs exist.
        let normals = if !planar && uv_nodes.len() == nodes.len() {
            if let Some(ref s) = surf_opt {
                if let Ok(ad) = occt_geom::GeomAdaptorSurface::new(s) {
                    uv_nodes
                        .iter()
                        .map(|uv| {
                            ad.d1(uv.x(), uv.y())
                                .ok()
                                .and_then(|d| {
                                    let mut n = d.d1u.crossed(&d.d1v);
                                    if n.normalize().is_ok() {
                                        if !loc.is_identity() {
                                            n.transform(&trsf);
                                        }
                                        Some(n.xyz())
                                    } else {
                                        None
                                    }
                                })
                                .unwrap_or(XYZ::new(0.0, 0.0, 0.0))
                        })
                        .collect()
                } else {
                    Vec::new()
                }
            } else {
                Vec::new()
            }
        } else {
            Vec::new()
        };

        let raw_fi = raw_faces.len();
        raw_faces.push(RawFacePoly {
            face_id: (raw_fi + 1) as i32,
            reversed: f.orientation() == Orientation::Reversed,
            planar,
            nodes,
            uv_nodes,
            normals,
            triangles,
        });

        let from = moved.as_ref().map(|_| f.location().multiplied(&mesh.faces[mf_idx].0.location().inverted()));
        let placed = |e: &Edge| match &from {
            Some(rel) => e.located(rel.multiplied(e.location())),
            None => e.clone(),
        };
        if let Some(ep_list) = mesh.edge_polys_by_face.get(mf_idx) {
            for (edge, polys) in ep_list {
                for poly in polys {
                    let ids: Vec<i32> = poly.nodes.iter().map(|&n| n as i32).collect();
                    // by its place too: the two rims of a prism are one edge used twice
                    let edge = placed(edge);
                    edge_map
                        .entry((edge.tshape_addr(), edge.location().hash_code()))
                        .or_default()
                        .push((raw_fi, edge, ids));
                }
            }
        }
        let _ = fi;
    }

    let mut raw_edges = Vec::new();
    let mut edge_id = 1i32;
    let mut keys: Vec<(usize, u64)> = edge_map.keys().copied().collect();
    keys.sort_unstable();
    for k in keys {
        let entries = &edge_map[&k];
        if entries.len() == 1 {
            let (f1, ref e, ref p1) = entries[0];
            raw_edges.push(RawPolyEdge {
                edge_id,
                face1_idx: f1,
                poly1: p1.clone(),
                face2_idx: None,
                poly2: Vec::new(),
                reg1: false,
                regn: false,
                degenerated: tool::degenerated(e),
            });
            edge_id += 1;
        } else if entries.len() >= 2 {
            let (f1, ref e1, ref p1) = entries[0];
            let (f2, _, ref p2) = entries[1];
            let (reg1, regn) = if f1 < faces.len() && f2 < faces.len() {
                let c = tool::continuity_faces(e1, &faces[f1], &faces[f2]);
                (
                    matches!(c, Continuity::G1 | Continuity::C1 | Continuity::G2 | Continuity::C2 | Continuity::C3 | Continuity::CN),
                    matches!(c, Continuity::G2 | Continuity::C2 | Continuity::C3 | Continuity::CN),
                )
            } else {
                (false, false)
            };
            raw_edges.push(RawPolyEdge {
                edge_id,
                face1_idx: f1,
                poly1: p1.clone(),
                face2_idx: Some(f2),
                poly2: p2.clone(),
                reg1,
                regn,
                degenerated: tool::degenerated(e1),
            });
            edge_id += 1;
        }
    }

    RawPolyShape {
        closed,
        faces: raw_faces,
        edges: raw_edges,
        free_edges: Vec::new(),
    }
}

/// `HLRBRep_PolyHLRToShape`.
#[derive(Clone, Debug, Default)]
pub struct PolyHlrToShape {
    pub bi_pnt_vis: Vec<BiPnt2D>,
    pub bi_pnt_hid: Vec<BiPnt2D>,
    hide_mode: bool,
}

impl PolyHlrToShape {
    pub fn new() -> Self {
        Self::default()
    }

    /// `HLRBRep_PolyHLRToShape::Update`.
    pub fn update(&mut self, algo: &mut HlrPolyAlgo) {
        self.hide_mode = true;
        self.bi_pnt_vis.clear();
        self.bi_pnt_hid.clear();
        let trsf = *algo.projector().transformation();
        let mut it = EdgeIterator::new();
        let empty = Shape::default();

        algo.init_hide();
        while algo.more_hide() {
            let (pts, status, idx, reg1, regn, outl, intl) = algo.hide();
            let mut sta = Pnt::from_xyz(pts.pnt1);
            let mut end = Pnt::from_xyz(pts.pnt2);
            sta.transform(&trsf);
            end.transform(&trsf);
            let sta2d = XY::new(sta.x(), sta.y());
            let end2d = XY::new(end.x(), end.y());
            let d = end2d - sta2d;
            if d.modulus() > 1.0e-10 {
                it.init_visible(&status);
                while it.more_visible() {
                    let (s, _, e, _) = it.visible(&status);
                    let p1 = sta2d + d * s;
                    let p2 = sta2d + d * e;
                    self.bi_pnt_vis.push(BiPnt2D::new(
                        Pnt2d::new(p1.x(), p1.y()),
                        Pnt2d::new(p2.x(), p2.y()),
                        empty.clone(),
                        idx,
                        reg1,
                        regn,
                        outl,
                        intl,
                    ));
                    it.next_visible();
                }
                it.init_hidden(&status);
                while it.more_hidden() {
                    let (s, _, e, _) = it.hidden();
                    let p1 = sta2d + d * s;
                    let p2 = sta2d + d * e;
                    self.bi_pnt_hid.push(BiPnt2D::new(
                        Pnt2d::new(p1.x(), p1.y()),
                        Pnt2d::new(p2.x(), p2.y()),
                        empty.clone(),
                        idx,
                        reg1,
                        regn,
                        outl,
                        intl,
                    ));
                    it.next_hidden(&status);
                }
            }
            algo.next_hide();
        }
    }

    fn collect_bucket(&self, typ: i32, visible: bool, edge_type: TypeOfResultingEdge) -> Vec<HlrEdge2d> {
        let src = if visible { &self.bi_pnt_vis } else { &self.bi_pnt_hid };
        let mut out = Vec::new();
        for bp in src {
            let todraw = match typ {
                1 => bp.int_line,
                2 => bp.rg1_line && !bp.rgn_line && !bp.out_line,
                3 => bp.rgn_line && !bp.out_line,
                _ => !bp.int_line && (!bp.rg1_line || bp.out_line),
            };
            if todraw && bp.p1.square_distance(&bp.p2) > 1.0e-20 {
                let d = occt_gp::Vec2d::from_points(&bp.p1, &bp.p2);
                let len = d.magnitude();
                let dir = occt_gp::Dir2d::new(d.x(), d.y()).unwrap_or_else(|_| occt_gp::Dir2d::from_xy_unchecked(XY::new(1.0, 0.0)));
                out.push(HlrEdge2d {
                    kind: HlrEdge2dKind::Line(Lin2d::new(bp.p1, dir)),
                    p_start: bp.p1,
                    p_end: bp.p2,
                    u1: 0.0,
                    u2: len,
                    edge_type,
                    visible,
                    source_index: bp.shape_index,
                });
            }
        }
        out
    }

    pub fn v_compound(&self) -> Vec<HlrEdge2d> { self.collect_bucket(0, true, TypeOfResultingEdge::Sharp) }
    pub fn h_compound(&self) -> Vec<HlrEdge2d> { self.collect_bucket(0, false, TypeOfResultingEdge::Sharp) }
    pub fn rg1_line_v_compound(&self) -> Vec<HlrEdge2d> { self.collect_bucket(2, true, TypeOfResultingEdge::Rg1Line) }
    pub fn rg1_line_h_compound(&self) -> Vec<HlrEdge2d> { self.collect_bucket(2, false, TypeOfResultingEdge::Rg1Line) }
    pub fn rgn_line_v_compound(&self) -> Vec<HlrEdge2d> { self.collect_bucket(3, true, TypeOfResultingEdge::RgNLine) }
    pub fn rgn_line_h_compound(&self) -> Vec<HlrEdge2d> { self.collect_bucket(3, false, TypeOfResultingEdge::RgNLine) }
    pub fn out_line_v_compound(&self) -> Vec<HlrEdge2d> { self.collect_bucket(1, true, TypeOfResultingEdge::OutLine) }
    pub fn out_line_h_compound(&self) -> Vec<HlrEdge2d> { self.collect_bucket(1, false, TypeOfResultingEdge::OutLine) }

    pub fn all_results(&self) -> HlrResult {
        HlrResult {
            v_sharp: self.v_compound(),
            h_sharp: self.h_compound(),
            v_rg1: self.rg1_line_v_compound(),
            h_rg1: self.rg1_line_h_compound(),
            v_rgn: self.rgn_line_v_compound(),
            h_rgn: self.rgn_line_h_compound(),
            v_outline: self.out_line_v_compound(),
            h_outline: self.out_line_h_compound(),
            v_iso: Vec::new(),
            h_iso: Vec::new(),
        }
    }
}
