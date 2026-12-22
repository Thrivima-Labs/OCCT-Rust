//! The Intf pieces the curve/surface polyhedral path needs: Intf_SectionPoint, Intf::PlaneEquation,
//! Intf_Tool::LinBox, Bnd_BoundSortBox (OCCT 8's voxel grid) and Intf_InterferencePolygonPolyhedron
//! (Intf_InterferencePolygonPolyhedron.gxx instantiated as IntCurveSurface_TheInterferenceOfHInter).

use occt_bnd::BndBox;
use occt_gp::{precision, Lin, Pnt, Vec3, XYZ};

use super::polygon::Polygon;
use super::polyhedron::Polyhedron;
use crate::ext_elc::ExtElC;
use crate::util::dir_nc;
use crate::{Error, Result};

/// Intf_PIType
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PIType {
    External,
    Face,
    Edge,
    Vertex,
}

/// Intf_SectionPoint (the 3D constructor; the polygon is the object, the polyhedron the tool).
#[derive(Clone, Copy, Debug)]
pub struct SectionPoint {
    pub pnt: Pnt,
    pub dim_obje: PIType,
    pub index_o1: i32,
    pub index_o2: i32,
    pub param_obje: f64,
    pub dim_tool: PIType,
    pub index_t1: i32,
    pub index_t2: i32,
    pub param_tool: f64,
    pub incide: f64,
}

/// Intf::PlaneEquation (no short-edge test, unlike the polyhedron's own).
pub fn plane_equation(p1: &Pnt, p2: &Pnt, p3: &Pnt) -> (XYZ, f64) {
    let v1 = p2.xyz() - p1.xyz();
    let v2 = p3.xyz() - p2.xyz();
    let v3 = p1.xyz() - p3.xyz();
    let mut n = v1.crossed(v2) + v2.crossed(v3) + v3.crossed(v1);
    let len = n.modulus();
    if len < occt_gp::gp::resolution() {
        (n, 0.0)
    } else {
        n = n.divided(len);
        let d = n.dot(p1.xyz());
        (n, d)
    }
}

// ------------------------------------------------------------------------------------------------ Intf_Tool

/// Result of Intf_Tool::Inters3d on a conic and a bounding box.
type Inters3dResult = (usize, [i32; 12], [f64; 12], [f64; 12], [f64; 12], [f64; 12]);

/// Intf_Tool, the 3D line part (LinBox and its segment list).
#[derive(Clone, Debug, Default)]
pub struct Tool {
    nb_seg: usize,
    begin: [f64; 6],
    end: [f64; 6],
}

impl Tool {
    pub fn new() -> Tool {
        Tool::default()
    }
    pub fn nb_segments(&self) -> usize {
        self.nb_seg
    }
    pub fn begin_param(&self, i: usize) -> Result<f64> {
        if i < 1 || i > self.nb_seg {
            return Err(Error::OutOfRange("Intf_Tool::BeginParam"));
        }
        Ok(self.begin[i - 1])
    }
    pub fn end_param(&self, i: usize) -> Result<f64> {
        if i < 1 || i > self.nb_seg {
            return Err(Error::OutOfRange("Intf_Tool::EndParam"));
        }
        Ok(self.end[i - 1])
    }

    /// LinBox(L, domain, boxLin)
    pub fn lin_box(&mut self, l: &Lin, domain: &BndBox) -> BndBox {
        self.nb_seg = 0;
        let mut box_lin = BndBox::default();
        let inf = precision::infinite();
        if domain.is_whole() {
            box_lin.set_dir(l.location(), l.direction());
            box_lin.add_dir(&l.direction().reversed());
            self.nb_seg = 1;
            self.begin[0] = -inf;
            self.end[0] = inf;
            return box_lin;
        } else if domain.is_void() {
            return box_lin;
        }
        let (xmin, ymin, zmin, xmax, ymax, zmax) = domain.get().expect("not void");
        let (mut xn, mut xx, mut yn, mut yx, mut zn, mut zx) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        let mut parmin;
        let mut parmax;
        let loc = l.location().xyz();
        let dir = l.direction().xyz();
        let x_to_set;
        let y_to_set;
        let z_to_set;
        if dir.x() > 0.0 {
            parmin = if domain.is_open_x_min() { -inf } else { (xmin - loc.x()) / dir.x() };
            parmax = if domain.is_open_x_max() { inf } else { (xmax - loc.x()) / dir.x() };
            x_to_set = true;
        } else if dir.x() < 0.0 {
            parmin = if domain.is_open_x_max() { -inf } else { (xmax - loc.x()) / dir.x() };
            parmax = if domain.is_open_x_min() { inf } else { (xmin - loc.x()) / dir.x() };
            x_to_set = true;
        } else {
            if loc.x() < xmin || xmax < loc.x() {
                return box_lin;
            }
            parmin = -inf;
            parmax = inf;
            xn = loc.x();
            xx = loc.x();
            x_to_set = false;
        }
        if dir.y() > 0.0 {
            let c = if domain.is_open_y_min() { -inf } else { (ymin - loc.y()) / dir.y() };
            parmin = parmin.max(c);
            let c = if domain.is_open_y_max() { inf } else { (ymax - loc.y()) / dir.y() };
            parmax = parmax.min(c);
            y_to_set = true;
        } else if dir.y() < 0.0 {
            let c = if domain.is_open_y_max() { -inf } else { (ymax - loc.y()) / dir.y() };
            parmin = parmin.max(c);
            let c = if domain.is_open_y_min() { inf } else { (ymin - loc.y()) / dir.y() };
            parmax = parmax.min(c);
            y_to_set = true;
        } else {
            if loc.y() < ymin || ymax < loc.y() {
                return box_lin;
            }
            yn = loc.y();
            yx = loc.y();
            y_to_set = false;
        }
        if dir.z() > 0.0 {
            let c = if domain.is_open_z_min() { -inf } else { (zmin - loc.z()) / dir.z() };
            parmin = parmin.max(c);
            let c = if domain.is_open_z_max() { inf } else { (zmax - loc.z()) / dir.z() };
            parmax = parmax.min(c);
            z_to_set = true;
        } else if dir.z() < 0.0 {
            let c = if domain.is_open_z_max() { -inf } else { (zmax - loc.z()) / dir.z() };
            parmin = parmin.max(c);
            let c = if domain.is_open_z_min() { inf } else { (zmin - loc.z()) / dir.z() };
            parmax = parmax.min(c);
            z_to_set = true;
        } else {
            if loc.z() < zmin || zmax < loc.z() {
                return box_lin;
            }
            zn = loc.z();
            zx = loc.z();
            z_to_set = false;
        }
        self.nb_seg += 1;
        self.begin[0] = parmin;
        self.end[0] = parmax;
        if x_to_set {
            let p1 = loc.x() + parmin * dir.x();
            let p2 = loc.x() + parmax * dir.x();
            xn = p1.min(p2);
            xx = p1.max(p2);
        }
        if y_to_set {
            let p1 = loc.y() + parmin * dir.y();
            let p2 = loc.y() + parmax * dir.y();
            yn = p1.min(p2);
            yx = p1.max(p2);
        }
        if z_to_set {
            let p1 = loc.z() + parmin * dir.z();
            let p2 = loc.z() + parmax * dir.z();
            zn = p1.min(p2);
            zx = p1.max(p2);
        }
        box_lin.update(xn, yn, zn, xx, yx, zx);
        box_lin
    }

    /// Intf_Tool::Inters3d(Hypr/Parab, Domain) shared body.
    fn inters3d_conic(
        domain: &BndBox,
        intersect_pln: impl Fn(&occt_gp::Pln) -> occt_intana::IntConicQuad,
    ) -> Inters3dResult {
        let mut bord = [0i32; 12];
        let mut xint = [0.0; 12];
        let mut yint = [0.0; 12];
        let mut zint = [0.0; 12];
        let mut parint = [0.0; 12];
        let mut nbpi = 0usize;
        let (xmin, ymin, zmin, xmax, ymax, zmax) = domain.get().expect("not void");
        let planes = [
            (!domain.is_open_x_min(), (1.0, 0.0, 0.0, -xmin), 1i32),
            (!domain.is_open_y_min(), (0.0, 1.0, 0.0, -ymin), 2i32),
            (!domain.is_open_z_min(), (0.0, 0.0, 1.0, -zmin), 3i32),
            (!domain.is_open_x_max(), (-1.0, 0.0, 0.0, xmax), 4i32),
            (!domain.is_open_y_max(), (0.0, -1.0, 0.0, ymax), 5i32),
            (!domain.is_open_z_max(), (0.0, 0.0, -1.0, zmax), 6i32),
        ];
        for (active, (a, b, c, d), bd) in planes {
            if !active {
                continue;
            }
            let pl = occt_gp::Pln::from_coefficients(a, b, c, d).expect("axis plane");
            let inters = intersect_pln(&pl);
            if !inters.is_done() {
                continue;
            }
            if inters.is_in_quadric().unwrap_or(false) {
                continue;
            }
            let np = inters.nb_points().unwrap_or(0);
            for npi in 1..=np {
                let p = inters.point(npi).expect("point");
                let (px, py, pz) = (p.x(), p.y(), p.z());
                let inside = match bd {
                    1 => ymin <= py && py < ymax && zmin <= pz && pz < zmax,
                    2 => xmin < px && px <= xmax && zmin <= pz && pz < zmax,
                    3 => xmin < px && px <= xmax && ymin < py && py <= ymax,
                    4 => ymin < py && py <= ymax && zmin < pz && pz <= zmax,
                    5 => xmin <= px && px < xmax && zmin < pz && pz <= zmax,
                    6 => xmin <= px && px < xmax && ymin <= py && py < ymax,
                    _ => false,
                };
                if inside && nbpi < 12 {
                    xint[nbpi] = match bd {
                        1 => xmin,
                        4 => xmax,
                        _ => px,
                    };
                    yint[nbpi] = match bd {
                        2 => ymin,
                        5 => ymax,
                        _ => py,
                    };
                    zint[nbpi] = match bd {
                        3 => zmin,
                        6 => zmax,
                        _ => pz,
                    };
                    parint[nbpi] = inters.param_on_conic(npi).expect("param");
                    bord[nbpi] = bd;
                    nbpi += 1;
                }
            }
        }
        let mut a_nb_diff = nbpi;
        // Faithful sort/dedup loop from Intf_Tool::Inters3d.
        if nbpi > 0 {
            let mut i = nbpi - 1;
            while i > 0 {
                for j in 0..i {
                    if parint[i] <= parint[j] {
                        parint.swap(i, j);
                        zint.swap(i, j);
                        yint.swap(i, j);
                        xint.swap(i, j);
                        bord.swap(i, j);
                    }
                    if i < nbpi - 1 && parint[i] == parint[i + 1] {
                        a_nb_diff -= 1;
                        for k in i..a_nb_diff {
                            parint[k] = parint[k + 1];
                            zint[k] = zint[k + 1];
                            yint[k] = yint[k + 1];
                            xint[k] = xint[k + 1];
                            bord[k] = bord[k + 1];
                        }
                    }
                }
                i -= 1;
            }
        }
        (a_nb_diff, bord, xint, yint, zint, parint)
    }

    /// Intf_Tool::HyprBox(theHypr, domain, boxHypr)
    pub fn hypr_box(&mut self, h: &occt_gp::Hypr, domain: &BndBox) -> BndBox {
        self.nb_seg = 0;
        let mut box_hypr = BndBox::default();
        if domain.is_whole() {
            box_hypr.set_whole();
            self.nb_seg = 1;
            self.begin[0] = -100.0;
            self.end[0] = 100.0;
            return box_hypr;
        } else if domain.is_void() {
            return box_hypr;
        }
        let (nb_pi, bord, xint, yint, zint, parint) =
            Self::inters3d_conic(domain, |pl| occt_intana::IntConicQuad::hypr_pln(h, pl, precision::angular()));
        if nb_pi > 0 {
            let (mut xmin, mut ymin, mut zmin, mut xmax, mut ymax, mut zmax) = domain.get().expect("not void");
            for npi in 0..nb_pi {
                xmin = xmin.min(xint[npi]);
                xmax = xmax.max(xint[npi]);
                ymin = ymin.min(yint[npi]);
                ymax = ymax.max(yint[npi]);
                zmin = zmin.min(zint[npi]);
                zmax = zmax.max(zint[npi]);
            }
            box_hypr.update(xmin, ymin, zmin, xmax, ymax, zmax);
            let mut out = true;
            for npi in 0..nb_pi {
                let (_, tan) = occt_gp::elclib::d1_hypr(parint[npi], h);
                let sinan = match bord[npi] {
                    1 => tan.x(),
                    2 => tan.y(),
                    3 => tan.z(),
                    4 => -tan.x(),
                    5 => -tan.y(),
                    6 => -tan.z(),
                    _ => 0.0,
                };
                if sinan.abs() > precision::angular() {
                    if sinan > 0.0 {
                        out = false;
                        self.begin[self.nb_seg] = parint[npi];
                        self.end[self.nb_seg] = 10.0;
                        self.nb_seg += 1;
                    } else {
                        if out {
                            self.begin[self.nb_seg] = -10.0;
                            self.nb_seg += 1;
                        }
                        self.end[self.nb_seg - 1] = parint[npi];
                        out = true;
                        let mut ipmin = -10.0;
                        if self.begin[self.nb_seg - 1] > ipmin {
                            ipmin = self.begin[self.nb_seg - 1];
                        }
                        let mut ipmax = 10.0;
                        if self.end[self.nb_seg - 1] < ipmax {
                            ipmax = self.end[self.nb_seg - 1];
                        }
                        ipmin = ipmin * 10.0 + 1.0;
                        ipmax = ipmax * 10.0 - 1.0;
                        let mut ip = ipmin;
                        while ip <= ipmax {
                            box_hypr.add_pnt(&occt_gp::elclib::value_hypr(ip / 10.0, h));
                            let pas = if ip.abs() <= 10.0 { 1.0 } else { 10.0 };
                            ip += pas;
                        }
                    }
                }
            }
        } else if !domain.is_out_pnt(&occt_gp::elclib::value_hypr(0.0, h)) {
            box_hypr = *domain;
            self.begin[0] = -100.0;
            self.end[0] = 100.0;
            self.nb_seg = 1;
        }
        box_hypr
    }

    /// Intf_Tool::ParabBox(theParab, domain, boxParab)
    pub fn parab_box(&mut self, p: &occt_gp::Parab, domain: &BndBox) -> BndBox {
        self.nb_seg = 0;
        let mut box_parab = BndBox::default();
        if domain.is_whole() {
            box_parab.set_whole();
            self.nb_seg = 1;
            let inf = precision::infinite();
            self.begin[0] = -inf;
            self.end[0] = inf;
            return box_parab;
        } else if domain.is_void() {
            return box_parab;
        }
        let (nb_pi, bord, xint, yint, zint, parint) =
            Self::inters3d_conic(domain, |pl| occt_intana::IntConicQuad::parab_pln(p, pl, precision::angular()));
        if nb_pi > 0 {
            let (mut xmin, mut ymin, mut zmin, mut xmax, mut ymax, mut zmax) = domain.get().expect("not void");
            for npi in 0..nb_pi {
                xmin = xmin.min(xint[npi]);
                xmax = xmax.max(xint[npi]);
                ymin = ymin.min(yint[npi]);
                ymax = ymax.max(yint[npi]);
                zmin = zmin.min(zint[npi]);
                zmax = zmax.max(zint[npi]);
            }
            box_parab.update(xmin, ymin, zmin, xmax, ymax, zmax);
            let mut out = true;
            for npi in 0..nb_pi {
                let (_, tan) = occt_gp::elclib::d1_parab(parint[npi], p);
                let sinan = match bord[npi] {
                    1 => tan.x(),
                    2 => tan.y(),
                    3 => tan.z(),
                    4 => -tan.x(),
                    5 => -tan.y(),
                    6 => -tan.z(),
                    _ => 0.0,
                };
                if sinan.abs() > precision::angular() {
                    if sinan > 0.0 {
                        if self.nb_seg < 6 {
                            out = false;
                            self.begin[self.nb_seg] = parint[npi];
                            self.nb_seg += 1;
                        }
                    } else {
                        if out && self.nb_seg < 6 {
                            self.begin[self.nb_seg] = -precision::infinite();
                            self.nb_seg += 1;
                        }
                        if self.nb_seg > 0 {
                            self.end[self.nb_seg - 1] = parint[npi];
                        }
                        out = true;
                        let ipmin = if self.begin[self.nb_seg - 1] < -10.0 {
                            -10
                        } else {
                            cvtt(self.begin[self.nb_seg - 1])
                        };
                        let ipmax = if self.end[self.nb_seg - 1] > 10.0 {
                            10
                        } else {
                            cvtt(self.end[self.nb_seg - 1])
                        };
                        let ipmin = ipmin * 10 + 1;
                        let ipmax = ipmax * 10 - 1;
                        let mut ip = ipmin;
                        while ip <= ipmax {
                            box_parab.add_pnt(&occt_gp::elclib::value_parab(ip as f64 / 10.0, p));
                            let pas = if ip.abs() <= 10 { 1 } else { 10 };
                            ip += pas;
                        }
                    }
                }
            }
            if !out && self.nb_seg > 0 {
                self.end[self.nb_seg - 1] = precision::infinite();
            }
        } else if !domain.is_out_pnt(&occt_gp::elclib::value_parab(0.0, p)) {
            box_parab = *domain;
            let inf = precision::infinite();
            self.begin[0] = -inf;
            self.end[0] = inf;
            self.nb_seg = 1;
        }
        box_parab
    }
}

// ------------------------------------------------------------------------------------------ Bnd_BoundSortBox

/// static_cast<int>(double) as x86-64 computes it (cvttsd2si): the "integer indefinite" for NaN and out of range.
#[inline]
fn cvtt(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x <= -2147483649.0 {
        i32::MIN
    } else {
        x as i32
    }
}

/// Bnd_BoundSortBox (OCCT 8: per-axis voxel slices plus a list of large boxes).
#[derive(Clone, Debug, Default)]
pub struct BoundSortBox {
    boxes: Vec<BndBox>,
    enclosing: BndBox,
    start: [f64; 3],
    coeff: [f64; 3],
    resolution: i32,
    large: Vec<i32>,
    slices: [Vec<Vec<i32>>; 3],
    initialized: bool,
}

fn grid_resolution(n: usize) -> i32 {
    if n > 40000 {
        128
    } else if n > 10000 {
        64
    } else if n > 1000 {
        32
    } else if n > 100 {
        16
    } else {
        8
    }
}

impl BoundSortBox {
    /// Initialize(EnclosingBox, SetOfBoxes); `boxes[i]` is box i + 1.
    pub fn new(enclosing: &BndBox, boxes: &[BndBox]) -> Result<BoundSortBox> {
        let mut me = BoundSortBox {
            boxes: boxes.to_vec(),
            enclosing: *enclosing,
            resolution: grid_resolution(boxes.len()),
            ..Default::default()
        };
        if me.enclosing.is_void() {
            return Ok(me);
        }
        let (xmin, ymin, zmin, xmax, ymax, zmax) = me.enclosing.get().map_err(|_| Error::Construction("Bnd_Box"))?;
        me.start = [xmin, ymin, zmin];
        let r = me.resolution as f64;
        me.coeff[0] = if xmax - xmin == 0.0 { 0.0 } else { r / (xmax - xmin) };
        me.coeff[1] = if ymax - ymin == 0.0 { 0.0 } else { r / (ymax - ymin) };
        me.coeff[2] = if zmax - zmin == 0.0 { 0.0 } else { r / (zmax - zmin) };
        me.slices = [
            vec![Vec::new(); me.resolution as usize],
            vec![Vec::new(); me.resolution as usize],
            vec![Vec::new(); me.resolution as usize],
        ];
        me.initialized = true;
        for i in 0..me.boxes.len() {
            let b = me.boxes[i];
            me.add_box(&b, i as i32 + 1)?;
        }
        Ok(me)
    }

    #[inline]
    fn bounding_voxels(&self, b: &BndBox) -> Result<[i32; 6]> {
        let (x0, y0, z0, x1, y1, z1) = b.get().map_err(|_| Error::Construction("Bnd_Box::Get"))?;
        let hi = self.resolution - 1;
        let f = |v: f64, s: f64, c: f64, d: i32| cvtt((v - s) * c).wrapping_add(d).clamp(0, hi);
        Ok([
            f(x0, self.start[0], self.coeff[0], -1),
            f(y0, self.start[1], self.coeff[1], -1),
            f(z0, self.start[2], self.coeff[2], -1),
            f(x1, self.start[0], self.coeff[0], 1),
            f(y1, self.start[1], self.coeff[1], 1),
            f(z1, self.start[2], self.coeff[2], 1),
        ])
    }

    fn add_box(&mut self, b: &BndBox, index: i32) -> Result<()> {
        if b.is_void() {
            return Ok(());
        }
        let v = self.bounding_voxels(b)?;
        let min_side = (v[3] - v[0]).min(v[4] - v[1]).min(v[5] - v[2]);
        if min_side * 4 > self.resolution {
            self.large.push(index);
        } else {
            for a in 0..3 {
                for i in v[a]..=v[a + 3] {
                    self.slices[a][i as usize].push(index);
                }
            }
        }
        Ok(())
    }

    /// Compare(Box): the indices of the boxes not out of `b`, large boxes first.
    pub fn compare(&self, b: &BndBox) -> Result<Vec<i32>> {
        let mut res = Vec::new();
        let mut flags = vec![0u8; self.boxes.len() + 1];
        let mut touched = Vec::new();
        self.compare_into(b, &mut flags, &mut touched, &mut res)?;
        Ok(res)
    }

    /// Compare(Box) reusing caller-owned scratch buffers (`flags` must be all zeros with len >= `boxes.len() + 1`).
    pub fn compare_into(&self, b: &BndBox, flags: &mut Vec<u8>, touched: &mut Vec<i32>, res: &mut Vec<i32>) -> Result<()> {
        res.clear();
        if b.is_void() || b.is_out(&self.enclosing) {
            return Ok(());
        }
        for &i in &self.large {
            if !self.boxes[i as usize - 1].is_out(b) {
                res.push(i);
            }
        }
        if !self.initialized {
            return Ok(());
        }
        if flags.len() <= self.boxes.len() {
            flags.resize(self.boxes.len() + 1, 0);
        }
        let v = self.bounding_voxels(b)?;
        touched.clear();
        for x in v[0]..=v[3] {
            for &i in &self.slices[0][x as usize] {
                let idx = i as usize;
                if flags[idx] == 0 {
                    touched.push(i);
                }
                flags[idx] |= 1;
            }
        }
        for y in v[1]..=v[4] {
            for &i in &self.slices[1][y as usize] {
                let idx = i as usize;
                if flags[idx] == 1 {
                    flags[idx] = 3;
                }
            }
        }
        for z in v[2]..=v[5] {
            for &i in &self.slices[2][z as usize] {
                let idx = i as usize;
                if flags[idx] == 3 {
                    flags[idx] = 0;
                    if !self.boxes[idx - 1].is_out(b) {
                        res.push(i);
                    }
                }
            }
        }
        for &i in touched.iter() {
            flags[i as usize] = 0;
        }
        Ok(())
    }
}

// ------------------------------------------------------------------------------- Intf_InterferencePolygonPolyhedron

const POURCENT3: [usize; 4] = [0, 1, 2, 0];

/// IsInSegment
fn is_in_segment(p1p2: &Vec3, p1p: &Vec3, np1p2: f64, tolerance: f64) -> Option<f64> {
    if np1p2 < precision::computational() {
        return None;
    }
    let mut param = p1p2.dot(p1p);
    param /= np1p2;
    if param > np1p2 + tolerance {
        return None;
    }
    if param < -tolerance {
        return None;
    }
    param /= np1p2;
    param = param.clamp(0.0, 1.0);
    Some(param)
}

/// IntCurveSurface_TheInterferenceOfHInter: the section points of a polygon and a polyhedron (no tangent zones
/// are ever produced for this pair).
#[derive(Clone, Debug, Default)]
pub struct Interference {
    pub points: Vec<SectionPoint>,
    tolerance: f64,
    begin_of_closed_polygon: bool,
    i_lin: i32,
}

impl Interference {
    fn tol(pg: &Polygon, ph: &Polyhedron) -> f64 {
        let t = pg.deflection_over_estimation() + ph.deflection_over_estimation();
        if t == 0.0 {
            occt_math::epsilon(1000.0)
        } else {
            t
        }
    }

    /// Intf_InterferencePolygonPolyhedron(Polygon, Polyhedron)
    pub fn new(pg: &Polygon, ph: &Polyhedron) -> Result<Interference> {
        let mut me = Interference { tolerance: Self::tol(pg, ph), ..Default::default() };
        if !pg.bounding().is_out(ph.bounding()) {
            let grid = BoundSortBox::new(ph.bounding(), ph.components_bounding())?;
            me.interference_using_grid(pg, ph, &grid)?;
        }
        Ok(me)
    }

    /// Same algorithm as `Interference::new`, reusing an already-built `BoundSortBox` for `ph`.
    pub(crate) fn new_with_cached_grid(pg: &Polygon, ph: &Polyhedron, grid: &BoundSortBox) -> Result<Interference> {
        let mut me = Interference { tolerance: Self::tol(pg, ph), ..Default::default() };
        if !pg.bounding().is_out(ph.bounding()) {
            me.interference_using_grid(pg, ph, grid)?;
        }
        Ok(me)
    }

    /// Intf_InterferencePolygonPolyhedron(Polygon, Polyhedron, PolyhGrid)
    pub fn with_grid(pg: &Polygon, ph: &Polyhedron, grid: &BoundSortBox) -> Result<Interference> {
        let mut me = Interference { tolerance: Self::tol(pg, ph), ..Default::default() };
        if !pg.bounding().is_out(ph.bounding()) {
            me.interference_grid(pg, ph, grid)?;
        }
        Ok(me)
    }

    fn interference_using_grid(&mut self, pg: &Polygon, ph: &Polyhedron, grid: &BoundSortBox) -> Result<()> {
        self.begin_of_closed_polygon = pg.closed();
        let def_ph = ph.deflection_over_estimation();
        let mut flags = Vec::new();
        let mut touched = Vec::new();
        let mut liste = Vec::new();
        self.i_lin = 1;
        while self.i_lin <= pg.nb_segments() {
            let mut bof_seg = BndBox::default();
            bof_seg.add_pnt(&pg.begin_of_seg(self.i_lin));
            bof_seg.add_pnt(&pg.end_of_seg(self.i_lin));
            bof_seg.enlarge(pg.deflection_over_estimation());
            grid.compare_into(&bof_seg, &mut flags, &mut touched, &mut liste)?;
            for &ind_tri in &liste {
                let p1 = pg.begin_of_seg(self.i_lin);
                let p2 = pg.end_of_seg(self.i_lin);
                let (t0, t1, t2) = ph.triangle(ind_tri);
                let pa = ph.point(t0);
                let pb = ph.point(t1);
                let pc = ph.point(t2);
                let papb = Vec3::from_points(&pa, &pb);
                let papc = Vec3::from_points(&pa, &pc);
                let mut normale = papb.crossed(&papc);
                let nn = normale.magnitude();
                if nn < 1e-14 {
                    continue;
                }
                normale.multiply(def_ph / nn);
                let p1m = p1.translated(&normale.reversed());
                let p1p = p1.translated(&normale);
                let p2m = p2.translated(&normale.reversed());
                let p2p = p2.translated(&normale);
                self.intersect(&p1m, &p2p, false, ind_tri, ph)?;
                self.intersect(&p1p, &p2m, false, ind_tri, ph)?;
            }
            self.begin_of_closed_polygon = false;
            self.i_lin += 1;
        }
        Ok(())
    }

    fn interference_grid(&mut self, pg: &Polygon, ph: &Polyhedron, grid: &BoundSortBox) -> Result<()> {
        self.begin_of_closed_polygon = pg.closed();
        let nbseg = pg.nb_segments();
        let mut flags = Vec::new();
        let mut touched = Vec::new();
        let mut liste = Vec::new();
        self.i_lin = 1;
        while self.i_lin <= nbseg {
            let mut bof_seg = BndBox::default();
            bof_seg.add_pnt(&pg.begin_of_seg(self.i_lin));
            bof_seg.add_pnt(&pg.end_of_seg(self.i_lin));
            bof_seg.enlarge(pg.deflection_over_estimation());
            let def_ph = ph.deflection_over_estimation();
            grid.compare_into(&bof_seg, &mut flags, &mut touched, &mut liste)?;
            let (mut p1, mut p2, mut beg0, mut end0) = (Pnt::default(), Pnt::default(), Pnt::default(), Pnt::default());
            if !liste.is_empty() {
                p1 = pg.begin_of_seg(self.i_lin);
                p2 = pg.end_of_seg(self.i_lin);
                beg0 = p1;
                end0 = p2;
            }
            for &ind_tri in &liste {
                let (t0, t1, t2) = ph.triangle(ind_tri);
                let (tri_nor, tri_dp) = plane_equation(&ph.point(t0), &ph.point(t1), &ph.point(t2));
                if self.i_lin == 1 {
                    let mut dif = p1.xyz() - p2.xyz();
                    let dist = dif.modulus();
                    if dist > occt_gp::gp::resolution() {
                        dif = dif.divided(dist);
                        let acos = dif.dot(tri_nor).abs();
                        if acos > occt_gp::gp::resolution() {
                            let shift = def_ph / acos;
                            beg0 = Pnt(p1.xyz() + dif * shift);
                        }
                    }
                } else if self.i_lin == nbseg {
                    let mut dif = p2.xyz() - p1.xyz();
                    let dist = dif.modulus();
                    if dist > occt_gp::gp::resolution() {
                        dif = dif.divided(dist);
                        let acos = dif.dot(tri_nor).abs();
                        if acos > occt_gp::gp::resolution() {
                            let shift = def_ph / acos;
                            end0 = Pnt(p2.xyz() + dif * shift);
                        }
                    }
                }
                let d_beg = tri_nor.dot(beg0.xyz()) - tri_dp;
                let d_end = tri_nor.dot(end0.xyz()) - tri_dp;
                self.intersect_with(&beg0, &end0, false, ind_tri, ph, &tri_nor, d_beg, d_end)?;
            }
            self.begin_of_closed_polygon = false;
            self.i_lin += 1;
        }
        Ok(())
    }

    /// Intersect(BegO, EndO, Infinite, TTri, Polyhedron)
    fn intersect(&mut self, beg: &Pnt, end: &Pnt, infinite: bool, ttri: i32, ph: &Polyhedron) -> Result<()> {
        let (t0, t1, t2) = ph.triangle(ttri);
        let (tri_nor, tri_dp) = plane_equation(&ph.point(t0), &ph.point(t1), &ph.point(t2));
        let d_beg = tri_nor.dot(beg.xyz()) - tri_dp;
        let d_end = tri_nor.dot(end.xyz()) - tri_dp;
        self.intersect_with(beg, end, infinite, ttri, ph, &tri_nor, d_beg, d_end)
    }

    /// Intersect(BegO, EndO, Infinite, TTri, Polyhedron, TriNormal, TriDp, dBegTri, dEndTri). The 5-argument
    /// overload computes the same plane equation and then runs this exact body.
    fn intersect_with(
        &mut self,
        beg: &Pnt,
        end: &Pnt,
        infinite: bool,
        ttri: i32,
        ph: &Polyhedron,
        tri_nor: &XYZ,
        d_beg: f64,
        d_end: f64,
    ) -> Result<()> {
        let mut typ_on_g = PIType::Edge;
        let (a, b, c) = ph.triangle(ttri);
        let p_tri = [a, b, c];
        let mut no_inter = false;
        let t = d_beg - d_end;
        let mut param = if t >= 1.0e-16 || t <= -1.0e-16 { d_beg / t } else { d_beg };
        let floatgap = occt_math::epsilon(1000.0);
        if !infinite {
            if d_beg <= floatgap && d_beg >= -floatgap {
                param = 0.0;
                typ_on_g = PIType::Vertex;
            } else if d_end <= floatgap && d_end >= -floatgap {
                param = 1.0;
                typ_on_g = PIType::Vertex;
            }
            if param < 0.0 || param > 1.0 {
                no_inter = true;
            }
        }
        if !no_inter {
            let sp_lieu = beg.xyz() + (end.xyz() - beg.xyz()) * param;
            let mut d_pie = [0.0f64; 3];
            let mut is = 0usize;
            let mut s_edge: i32 = -1;
            let mut s_vertex: i32 = -1;
            let mut tbreak = false;
            let sigd_of = |s: f64| {
                if s > floatgap {
                    1.0
                } else if s < -floatgap {
                    -1.0
                } else {
                    0.0
                }
            };
            for k in 0..3usize {
                if tbreak {
                    break;
                }
                let pk = ph.point(p_tri[k]).xyz();
                let pn = ph.point(p_tri[POURCENT3[k + 1]]).xyz();
                let seg_t = pn - pk;
                let vec_p = sp_lieu - pk;
                let d_pt = vec_p.modulus();
                if d_pt <= floatgap {
                    s_vertex = k as i32;
                    is = k;
                    if k < 2 {
                        tbreak = true;
                        continue;
                    }
                }
                if k == 2 || !(d_pt <= floatgap) {
                    let cr = seg_t.crossed(vec_p);
                    let m = cr.modulus();
                    let sigd = sigd_of(cr.dot(*tri_nor));
                    d_pie[k] = sigd * (m / seg_t.modulus());
                    if d_pie[k] <= floatgap && d_pie[k] >= -floatgap {
                        s_edge = k as i32;
                        is = k;
                        if k < 2 {
                            tbreak = true;
                        }
                    }
                }
            }
            let sp = Pnt(sp_lieu);
            if s_vertex > -1 {
                self.points.push(SectionPoint {
                    pnt: sp,
                    dim_obje: typ_on_g,
                    index_o1: 0,
                    index_o2: self.i_lin,
                    param_obje: param,
                    dim_tool: PIType::Vertex,
                    index_t1: p_tri[is],
                    index_t2: 0,
                    param_tool: 0.0,
                    incide: 1.0,
                });
            } else if s_edge > -1 {
                let e = s_edge as usize;
                let (ea, eb) = (p_tri[e], p_tri[POURCENT3[e + 1]]);
                self.points.push(SectionPoint {
                    pnt: sp,
                    dim_obje: typ_on_g,
                    index_o1: 0,
                    index_o2: self.i_lin,
                    param_obje: param,
                    dim_tool: PIType::Edge,
                    index_t1: ea.min(eb),
                    index_t2: ea.max(eb),
                    param_tool: 0.0,
                    incide: 1.0,
                });
            } else if d_pie[0] > 0.0 && d_pie[1] > 0.0 && d_pie[2] > 0.0 {
                self.push_face(sp, typ_on_g, param, ttri);
            } else {
                for i in 1..=3usize {
                    let ind1 = if i == 3 { p_tri[0] } else { p_tri[i] };
                    let ind2 = p_tri[i - 1];
                    if ph.is_on_bound(ind1, ind2) {
                        let deflection = ph.border_deflection();
                        let begp = ph.point(ind1);
                        let endp = ph.point(ind2);
                        let vec_tri = Vec3::from_points(&begp, &endp);
                        let dir_tri =
                            occt_gp::Dir::from_vec(vec_tri).map_err(|_| Error::Construction("gp_Dir"))?;
                        let lin_tri = Lin::from_pnt_dir(begp, dir_tri);
                        let dist = lin_tri.distance(&sp);
                        if dist <= deflection {
                            let par = Vec3::from_points(&begp, &sp).dot(&Vec3::from_dir(&dir_tri));
                            let max_par = vec_tri.magnitude();
                            if par >= 0.0 && par <= max_par {
                                self.push_face(sp, typ_on_g, param, ttri);
                            }
                        }
                    }
                }
            }
        }
        // The polygon segment against the triangle's edges.
        let vec_pol = Vec3::from_points(beg, end);
        let nvec_pol = vec_pol.magnitude();
        if nvec_pol < precision::computational() {
            return Ok(());
        }
        let dir_pol = dir_nc(vec_pol.x(), vec_pol.y(), vec_pol.z());
        let lin_pol = Lin::from_pnt_dir(*beg, dir_pol);
        for i in 0..3usize {
            let pi1 = p_tri[POURCENT3[i + 1]];
            let pi = p_tri[i];
            let beg_t = ph.point(pi1);
            let end_t = ph.point(pi);
            let vec_tri = Vec3::from_points(&beg_t, &end_t);
            let nvec_tri = vec_tri.magnitude();
            if nvec_tri < precision::computational() {
                continue;
            }
            let dir_tri = dir_nc(vec_tri.x(), vec_tri.y(), vec_tri.z());
            let lin_tri = Lin::from_pnt_dir(beg_t, dir_tri);
            let ext = ExtElC::lin_lin(&lin_pol, &lin_tri);
            if ext.done && !ext.parallel && !ext.sq.is_empty() {
                let dist2 = ext.sq[0];
                if dist2 <= self.tolerance * self.tolerance {
                    let (po, pt) = (ext.pts[0].0.value(), ext.pts[0].1.value());
                    if let Some(param_o) =
                        is_in_segment(&vec_pol, &Vec3::from_points(beg, &po), nvec_pol, self.tolerance)
                    {
                        if let Some(param_t) =
                            is_in_segment(&vec_tri, &Vec3::from_points(&beg_t, &pt), nvec_tri, self.tolerance)
                        {
                            let sp_lieu = beg_t.xyz() + (end_t.xyz() - beg_t.xyz()) * param_t;
                            let (tmin, tmax) = if pi > pi1 { (pi1, pi) } else { (pi, pi1) };
                            self.points.push(SectionPoint {
                                pnt: Pnt(sp_lieu),
                                dim_obje: typ_on_g,
                                index_o1: 0,
                                index_o2: self.i_lin,
                                param_obje: param_o,
                                dim_tool: PIType::Edge,
                                index_t1: tmin,
                                index_t2: tmax,
                                param_tool: 0.0,
                                incide: 1.0,
                            });
                        }
                    }
                }
            }
        }
        Ok(())
    }

    fn push_face(&mut self, sp: Pnt, typ_on_g: PIType, param: f64, ttri: i32) {
        self.points.push(SectionPoint {
            pnt: sp,
            dim_obje: typ_on_g,
            index_o1: 0,
            index_o2: self.i_lin,
            param_obje: param,
            dim_tool: PIType::Face,
            index_t1: ttri,
            index_t2: 0,
            param_tool: 0.0,
            incide: 1.0,
        });
    }
}
