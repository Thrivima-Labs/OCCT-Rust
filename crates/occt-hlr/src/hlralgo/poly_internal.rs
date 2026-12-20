//! Port of `HLRAlgo_PolyInternalNode.{hxx,cxx}`, `HLRAlgo_PolyInternalSegment.hxx`,
//! `HLRAlgo_PolyInternalData.{hxx,lxx,cxx}`.

use crate::hlralgo::poly_data::TriangleData;
use occt_gp::{XY, XYZ};

/// `HLRAlgo_PolyInternalNode::NodeIndices`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct NodeIndices {
    pub nd_sg: i32,
    pub flag: i32,
    pub edg1: i32,
    pub edg2: i32,
}

/// `HLRAlgo_PolyInternalNode::NodeData`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct NodeData {
    pub point: XYZ,
    pub normal: XYZ,
    pub uv: XY,
    pub pcu1: f64,
    pub pcu2: f64,
    pub scal: f64,
}

/// `HLRAlgo_PolyInternalNode`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PolyInternalNode {
    pub indices: NodeIndices,
    pub data: NodeData,
}

/// `HLRAlgo_PolyInternalSegment`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PolyInternalSegment {
    pub lst_sg1: i32,
    pub lst_sg2: i32,
    pub nxt_sg1: i32,
    pub nxt_sg2: i32,
    pub conex1: i32,
    pub conex2: i32,
}

/// `HLRAlgo_PolyInternalData`.
/// Stored with index 0 as a dummy slot so indices match OCCT's 1-based numbering directly.
#[derive(Clone, Debug)]
pub struct PolyInternalData {
    pub nb_tdata: usize,
    pub nb_piseg: usize,
    pub nb_pinod: usize,
    pub int_out_l: bool,
    pub planar: bool,
    pub tdata: Vec<TriangleData>,
    pub piseg: Vec<PolyInternalSegment>,
    pub pinod: Vec<PolyInternalNode>,
}

impl PolyInternalData {
    pub fn new(nb_nod: usize, nb_tri: usize) -> Self {
        let mx_piseg = 2 + (3 * nb_tri + nb_nod) / 2;
        Self {
            nb_tdata: nb_tri,
            nb_piseg: 0,
            nb_pinod: nb_nod,
            int_out_l: false,
            planar: false,
            tdata: vec![TriangleData::default(); nb_tri + 1],
            piseg: vec![PolyInternalSegment::default(); mx_piseg + 1],
            pinod: vec![PolyInternalNode::default(); nb_nod + 1],
        }
    }

    pub fn inc_tdata(&mut self) {
        self.nb_tdata += 1;
        if self.nb_tdata >= self.tdata.len() {
            let new_len = (self.tdata.len() - 1) * 2 + 1;
            self.tdata.resize(new_len.max(self.nb_tdata + 1), TriangleData::default());
        }
    }

    pub fn inc_piseg(&mut self) {
        self.nb_piseg += 1;
        if self.nb_piseg >= self.piseg.len() {
            let new_len = (self.piseg.len() - 1) * 2 + 1;
            self.piseg.resize(new_len.max(self.nb_piseg + 1), PolyInternalSegment::default());
        }
    }

    pub fn inc_pinod(&mut self) {
        self.nb_pinod += 1;
        if self.nb_pinod >= self.pinod.len() {
            let new_len = (self.pinod.len() - 1) * 2 + 1;
            self.pinod.resize(new_len.max(self.nb_pinod + 1), PolyInternalNode::default());
        }
    }

    fn link_edge(&mut self, tri_idx: i32, n1: i32, n2: i32) {
        let mut new_seg = false;
        let a1_nd_sg = self.pinod[n1 as usize].indices.nd_sg;
        let a2_nd_sg = self.pinod[n2 as usize].indices.nd_sg;
        let mut seg_idx: usize = 0;

        if a1_nd_sg == 0 && a2_nd_sg == 0 {
            new_seg = true;
            self.inc_piseg();
            seg_idx = self.nb_piseg;
            self.pinod[n1 as usize].indices.nd_sg = self.nb_piseg as i32;
            self.pinod[n2 as usize].indices.nd_sg = self.nb_piseg as i32;
        } else {
            let mut iiii = a1_nd_sg;
            let mut last_idx = 0usize;
            let mut icsv = 0i32;
            if iiii != 0 {
                let mut find = 0i32;
                while iiii != 0 && find == 0 {
                    last_idx = iiii as usize;
                    let s = self.piseg[last_idx];
                    if s.lst_sg1 == n1 {
                        if s.lst_sg2 == n2 {
                            find = iiii;
                        } else {
                            iiii = s.nxt_sg1;
                        }
                        icsv = 1;
                    } else {
                        if s.lst_sg1 == n2 {
                            find = iiii;
                        } else {
                            iiii = s.nxt_sg2;
                        }
                        icsv = 2;
                    }
                }
                if find == 0 {
                    new_seg = true;
                    self.inc_piseg();
                    seg_idx = self.nb_piseg;
                    if icsv == 1 {
                        self.piseg[last_idx].nxt_sg1 = self.nb_piseg as i32;
                    } else {
                        self.piseg[last_idx].nxt_sg2 = self.nb_piseg as i32;
                    }
                } else {
                    self.piseg[find as usize].conex2 = tri_idx;
                }
            } else {
                new_seg = true;
                self.inc_piseg();
                seg_idx = self.nb_piseg;
                self.pinod[n1 as usize].indices.nd_sg = self.nb_piseg as i32;
            }
            if new_seg {
                let mut iiii2 = self.pinod[n2 as usize].indices.nd_sg;
                if iiii2 != 0 {
                    let mut last2 = 0usize;
                    let mut icsv2 = 0i32;
                    while iiii2 != 0 {
                        last2 = iiii2 as usize;
                        let s = self.piseg[last2];
                        if s.lst_sg1 == n2 {
                            icsv2 = 1;
                            iiii2 = s.nxt_sg1;
                        } else {
                            icsv2 = 2;
                            iiii2 = s.nxt_sg2;
                        }
                    }
                    if icsv2 == 1 {
                        self.piseg[last2].nxt_sg1 = seg_idx as i32;
                    } else {
                        self.piseg[last2].nxt_sg2 = seg_idx as i32;
                    }
                } else {
                    self.pinod[n2 as usize].indices.nd_sg = seg_idx as i32;
                }
            }
        }

        if new_seg {
            self.piseg[seg_idx] = PolyInternalSegment {
                lst_sg1: n1,
                lst_sg2: n2,
                conex1: tri_idx,
                conex2: 0,
                nxt_sg1: 0,
                nxt_sg2: 0,
            };
        }
    }

    /// `HLRAlgo_PolyInternalData::UpdateLinks(TData, PISeg, PINod)`.
    pub fn update_links(&mut self) {
        let nb = self.nb_tdata;
        for i in 1..=nb {
            let td = self.tdata[i];
            self.link_edge(i as i32, td.node1, td.node2);
            self.link_edge(i as i32, td.node2, td.node3);
            self.link_edge(i as i32, td.node3, td.node1);
        }
    }

    /// `HLRAlgo_PolyInternalData::AddNode`.
    pub fn add_node(
        &mut self,
        nod1: NodeData,
        nod2: NodeData,
        coef1: f64,
        x3: f64,
        y3: f64,
        z3: f64,
    ) -> i32 {
        let coef2 = 1.0 - coef1;
        self.inc_pinod();
        let ip3 = self.nb_pinod;
        let uv = nod1.uv.multiplied(coef2).added(nod2.uv.multiplied(coef1));
        let scal = nod1.scal * coef2 + nod2.scal * coef1;
        let xyz = nod1.normal.multiplied(coef2).added(nod2.normal.multiplied(coef1));
        let norm = xyz.modulus();
        let normal = if norm > 0.0 {
            xyz.multiplied(1.0 / norm)
        } else {
            XYZ::new(1.0, 0.0, 0.0)
        };
        self.pinod[ip3] = PolyInternalNode {
            indices: NodeIndices::default(),
            data: NodeData {
                point: XYZ::new(x3, y3, z3),
                normal,
                uv,
                pcu1: 0.0,
                pcu2: 0.0,
                scal,
            },
        };
        ip3 as i32
    }

    /// `HLRAlgo_PolyInternalData::UpdateLinks(ip1, ip2, ip3, ...)`.
    pub fn split_edge(&mut self, ip1: i32, ip2: i32, ip3: i32) {
        // Reserve room for up to 3 segments and 2 triangles.
        self.inc_piseg();
        self.inc_piseg();
        self.inc_piseg();
        self.nb_piseg -= 2;
        self.inc_tdata();
        self.inc_tdata();
        self.nb_tdata -= 2;

        let mut find = 0i32;
        let mut iisv = 0i32;
        let mut icsv = 0i32;
        let mut iip2 = 0i32;
        let mut cnx1 = 0i32;
        let mut cnx2 = 0i32;
        let mut iiii = self.pinod[ip2 as usize].indices.nd_sg;
        let new_seg_idx = self.nb_piseg as i32;

        while iiii != 0 && find == 0 {
            let s = self.piseg[iiii as usize];
            if s.lst_sg1 == ip2 {
                if s.lst_sg2 == ip1 {
                    find = iiii;
                    cnx1 = s.conex1;
                    cnx2 = s.conex2;
                    iip2 = s.nxt_sg1;
                    self.piseg[iiii as usize].lst_sg1 = ip3;
                    self.piseg[iiii as usize].nxt_sg1 = new_seg_idx;
                    if iisv == 0 {
                        self.pinod[ip2 as usize].indices.nd_sg = new_seg_idx;
                    } else if icsv == 1 {
                        self.piseg[iisv as usize].nxt_sg1 = new_seg_idx;
                    } else {
                        self.piseg[iisv as usize].nxt_sg2 = new_seg_idx;
                    }
                } else {
                    iisv = iiii;
                    icsv = 1;
                }
                iiii = self.piseg[iiii as usize].nxt_sg1;
            } else {
                if s.lst_sg1 == ip1 {
                    find = iiii;
                    cnx1 = s.conex1;
                    cnx2 = s.conex2;
                    iip2 = s.nxt_sg2;
                    self.piseg[iiii as usize].lst_sg2 = ip3;
                    self.piseg[iiii as usize].nxt_sg2 = new_seg_idx;
                    if iisv == 0 {
                        self.pinod[ip2 as usize].indices.nd_sg = new_seg_idx;
                    } else if icsv == 1 {
                        self.piseg[iisv as usize].nxt_sg1 = new_seg_idx;
                    } else {
                        self.piseg[iisv as usize].nxt_sg2 = new_seg_idx;
                    }
                } else {
                    iisv = iiii;
                    icsv = 2;
                }
                iiii = self.piseg[iiii as usize].nxt_sg2;
            }
        }

        if find == 0 {
            self.nb_piseg -= 1;
            return;
        }

        self.piseg[new_seg_idx as usize] = PolyInternalSegment {
            nxt_sg1: 0,
            nxt_sg2: iip2,
            lst_sg1: ip3,
            lst_sg2: ip2,
            conex1: cnx1,
            conex2: cnx2,
        };
        self.pinod[ip3 as usize].indices.nd_sg = find;

        let mut itpk = [0i32; 2];
        let new_arr = [
            cnx1,
            cnx2,
            (self.nb_tdata + 1) as i32,
            if cnx2 == 0 { 0 } else { (self.nb_tdata + 2) as i32 },
        ];

        for skip in 0..2 {
            let i_old = new_arr[skip];
            let i_new = new_arr[skip + 2];
            if i_old != 0 {
                let tri = self.tdata[i_old as usize];
                let (n1, n2, n3) = (tri.node1, tri.node2, tri.node3);
                let mut n_old = [n1, n2, n3];
                let mut n_new = [n1, n2, n3];
                let found = if n1 == ip1 && n2 == ip2 {
                    n_old[1] = ip3; n_new[0] = ip3; itpk[skip] = n3; true
                } else if n1 == ip2 && n2 == ip1 {
                    n_old[0] = ip3; n_new[1] = ip3; itpk[skip] = n3; true
                } else if n2 == ip1 && n3 == ip2 {
                    n_old[2] = ip3; n_new[1] = ip3; itpk[skip] = n1; true
                } else if n2 == ip2 && n3 == ip1 {
                    n_old[1] = ip3; n_new[2] = ip3; itpk[skip] = n1; true
                } else if n3 == ip1 && n1 == ip2 {
                    n_old[0] = ip3; n_new[2] = ip3; itpk[skip] = n2; true
                } else if n3 == ip2 && n1 == ip1 {
                    n_old[2] = ip3; n_new[0] = ip3; itpk[skip] = n2; true
                } else {
                    false
                };
                if found {
                    self.nb_tdata += 1;
                    let ip4 = itpk[skip];
                    self.tdata[i_old as usize].node1 = n_old[0];
                    self.tdata[i_old as usize].node2 = n_old[1];
                    self.tdata[i_old as usize].node3 = n_old[2];
                    self.tdata[i_new as usize] = TriangleData {
                        node1: n_new[0],
                        node2: n_new[1],
                        node3: n_new[2],
                        flags: tri.flags,
                    };
                    self.nb_piseg += 1;
                    let sidx = self.nb_piseg;
                    self.piseg[sidx] = PolyInternalSegment {
                        lst_sg1: ip3,
                        lst_sg2: ip4,
                        nxt_sg1: self.pinod[ip3 as usize].indices.nd_sg,
                        nxt_sg2: self.pinod[ip4 as usize].indices.nd_sg,
                        conex1: i_old,
                        conex2: i_new,
                    };
                    self.pinod[ip3 as usize].indices.nd_sg = sidx as i32;
                    self.pinod[ip4 as usize].indices.nd_sg = sidx as i32;
                }
            }
        }

        for i_tr in 0..4 {
            let i_new = new_arr[i_tr];
            let skip = if i_tr < 2 { i_tr } else { i_tr - 2 };
            let i_old = new_arr[skip];
            let ip4 = itpk[skip];
            if i_new != 0 {
                let tri = self.tdata[i_new as usize];
                for &(a, b) in &[
                    (tri.node1, tri.node2),
                    (tri.node2, tri.node3),
                    (tri.node3, tri.node1),
                ] {
                    if (a != ip3 || b != ip4) && (b != ip3 || a != ip4) {
                        let mut found = false;
                        let mut seg = self.pinod[a as usize].indices.nd_sg;
                        while seg != 0 && !found {
                            let s = self.piseg[seg as usize];
                            if s.lst_sg1 == a {
                                if s.lst_sg2 == b {
                                    found = true;
                                    if s.conex1 == i_old {
                                        self.piseg[seg as usize].conex1 = i_new;
                                    } else if s.conex2 == i_old {
                                        self.piseg[seg as usize].conex2 = i_new;
                                    }
                                } else {
                                    seg = s.nxt_sg1;
                                }
                            } else if s.lst_sg1 == b {
                                found = true;
                                if s.conex1 == i_old {
                                    self.piseg[seg as usize].conex1 = i_new;
                                } else if s.conex2 == i_old {
                                    self.piseg[seg as usize].conex2 = i_new;
                                }
                            } else {
                                seg = s.nxt_sg2;
                            }
                        }
                    }
                }
            }
        }
    }
}
