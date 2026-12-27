// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_Classifier.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_Classifier`, reusing `occt_classify::fclass2d::CSLibClass2d`,
//! with Y-strip acceleration for large boundary polygons (`>= 128` vertices) that
//! preserves identical ray-crossing semantics.

use std::f64::consts::PI;

use occt_classify::fclass2d::{CSLibClass2d, Class2dResult};
use occt_gp::{precision, Pnt2d, Vec2d};
use occt_topo::top_abs::State;

const STRIP_THRESHOLD: usize = 128;
const NUM_STRIPS: usize = 256;

#[derive(Clone, Debug)]
struct StripedClass2d {
    x: Vec<f64>,
    y: Vec<f64>,
    tol_u: f64,
    tol_v: f64,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    /// For each horizontal strip `s in 0..NUM_STRIPS`, the indices `k in 1..=count`
    /// of segments `(k-1 -> k)` whose Y-span (padded by `tol_v`) overlaps strip `s`.
    strips: Vec<Vec<u32>>,
}

impl StripedClass2d {
    fn new(
        pts: &[Pnt2d],
        tol_u: f64,
        tol_v: f64,
        umin: f64,
        vmin: f64,
        umax: f64,
        vmax: f64,
    ) -> Self {
        let count = pts.len();
        let du = umax - umin;
        let dv = vmax - vmin;
        let norm_x = |u: f64| if du > 1e-10 { (u - umin) / du } else { u };
        let norm_y = |v: f64| if dv > 1e-10 { (v - vmin) / dv } else { v };
        let n_tol_u = if du > 1e-10 { (tol_u / du).min(0.1) } else { tol_u };
        let n_tol_v = if dv > 1e-10 { (tol_v / dv).min(0.1) } else { tol_v };

        let mut x = Vec::with_capacity(count + 1);
        let mut y = Vec::with_capacity(count + 1);
        for p in pts {
            x.push(norm_x(p.x()));
            y.push(norm_y(p.y()));
        }
        x.push(x[0]);
        y.push(y[0]);

        let mut strips: Vec<Vec<u32>> = vec![Vec::new(); NUM_STRIPS];
        let pad = n_tol_v + 1.0e-9;
        for k in 1..=count {
            let y0 = y[k - 1].min(y[k]) - pad;
            let y1 = y[k - 1].max(y[k]) + pad;
            let s0 = ((y0 * NUM_STRIPS as f64).floor() as isize).clamp(0, (NUM_STRIPS - 1) as isize) as usize;
            let s1 = ((y1 * NUM_STRIPS as f64).floor() as isize).clamp(0, (NUM_STRIPS - 1) as isize) as usize;
            for strip in &mut strips[s0..=s1] {
                strip.push(k as u32);
            }
        }

        StripedClass2d {
            x,
            y,
            tol_u: n_tol_u,
            tol_v: n_tol_v,
            umin,
            umax,
            vmin,
            vmax,
            strips,
        }
    }

    #[inline]
    fn strip_idx(&self, py: f64) -> usize {
        ((py * NUM_STRIPS as f64).floor() as isize).clamp(0, (NUM_STRIPS - 1) as isize) as usize
    }

    #[inline]
    fn si_dans_raw(&self, px: f64, py: f64) -> bool {
        let mut n = 0u32;
        let segs = &self.strips[self.strip_idx(py)];
        for &ku in segs {
            let k = ku as usize;
            let pdx = self.x[k - 1] - px;
            let pdy = self.y[k - 1] - py;
            let cdx = self.x[k] - px;
            let cdy = self.y[k] - py;
            if (cdy < 0.0) != (pdy < 0.0) {
                if pdx > 0.0 && cdx > 0.0 {
                    n += 1;
                } else if pdx > 0.0 || cdx > 0.0 {
                    let xi = pdx - pdy * (cdx - pdx) / (cdy - pdy);
                    if xi > 0.0 {
                        n += 1;
                    }
                }
            }
        }
        (n & 1) != 0
    }

    #[inline]
    fn si_dans_ou_on(&self, px: f64, py: f64) -> Class2dResult {
        let mut n = 0u32;
        let segs = &self.strips[self.strip_idx(py)];
        let p_conf = precision::p_confusion();
        for &ku in segs {
            let k = ku as usize;
            let pdx = self.x[k - 1] - px;
            let pdy = self.y[k - 1] - py;
            let cdx = self.x[k] - px;
            let cdy = self.y[k] - py;
            if cdx < self.tol_u && cdx > -self.tol_u && cdy < self.tol_v && cdy > -self.tol_v {
                return Class2dResult::Uncertain;
            }
            let edx = self.x[k] - self.x[k - 1];
            if pdx * cdx < 0.0 && edx.abs() > p_conf {
                let iy = self.y[k] - (self.y[k] - self.y[k - 1]) / edx * cdx;
                let d = iy - py;
                if d >= -self.tol_v && d <= self.tol_v {
                    return Class2dResult::Uncertain;
                }
            }
            if (cdy < 0.0) != (pdy < 0.0) {
                if pdx > 0.0 && cdx > 0.0 {
                    n += 1;
                } else if pdx > 0.0 || cdx > 0.0 {
                    let xi = pdx - pdy * (cdx - pdx) / (cdy - pdy);
                    if xi > 0.0 {
                        n += 1;
                    }
                }
            }
        }
        if (n & 1) != 0 {
            Class2dResult::Inside
        } else {
            Class2dResult::Outside
        }
    }

    fn si_dans(&self, p: &Pnt2d) -> Class2dResult {
        let (mut x, mut y) = (p.x(), p.y());
        let du = self.umax - self.umin;
        let dv = self.vmax - self.vmin;
        let tu = self.tol_u * du;
        let tv = self.tol_v * dv;
        if x < (self.umin - tu) || x > (self.umax + tu) || y < (self.vmin - tv) || y > (self.vmax + tv) {
            return Class2dResult::Outside;
        }
        if du > 1e-10 {
            x = (x - self.umin) / du;
        }
        if dv > 1e-10 {
            y = (y - self.vmin) / dv;
        }
        let r = self.si_dans_ou_on(x, y);
        if r == Class2dResult::Uncertain {
            return r;
        }
        if self.tol_u > 0.0 || self.tol_v > 0.0 {
            let inside = r == Class2dResult::Inside;
            if inside != self.si_dans_raw(x - self.tol_u, y - self.tol_v)
                || inside != self.si_dans_raw(x + self.tol_u, y - self.tol_v)
                || inside != self.si_dans_raw(x - self.tol_u, y + self.tol_v)
                || inside != self.si_dans_raw(x + self.tol_u, y + self.tol_v)
            {
                return Class2dResult::Uncertain;
            }
        }
        r
    }
}

#[derive(Clone, Debug)]
enum WireClass2d {
    Direct(CSLibClass2d),
    Striped(StripedClass2d),
}

impl WireClass2d {
    fn si_dans(&self, p: &Pnt2d) -> Class2dResult {
        match self {
            WireClass2d::Direct(c) => c.si_dans(p),
            WireClass2d::Striped(s) => s.si_dans(p),
        }
    }
}

/// `BRepMesh_Classifier`.
#[derive(Clone, Debug, Default)]
pub struct Classifier {
    tab_class: Vec<WireClass2d>,
    tab_orient: Vec<bool>,
}

impl Classifier {
    pub fn new() -> Self {
        Self::default()
    }

    /// `BRepMesh_Classifier::Perform`.
    pub fn perform(&self, point: &Pnt2d) -> State {
        for (cls, &orient) in self.tab_class.iter().zip(self.tab_orient.iter()) {
            let cur = cls.si_dans(point);
            let is_out = match cur {
                Class2dResult::Uncertain => true,
                Class2dResult::Outside => orient,
                Class2dResult::Inside => !orient,
            };
            if is_out {
                return State::Out;
            }
        }
        State::In
    }

    /// `BRepMesh_Classifier::RegisterWire`.
    pub fn register_wire(
        &mut self,
        wire: &[Pnt2d],
        tol_uv: (f64, f64),
        range_u: (f64, f64),
        range_v: (f64, f64),
    ) {
        let nb_pnts = wire.len();
        if nb_pnts < 2 {
            return;
        }

        let mut pclass = vec![Pnt2d::new(0.0, 0.0); nb_pnts];
        let mut angle = 0.0;
        let mut p1 = wire[0];
        let mut p2 = wire[1];
        pclass[0] = p1;
        pclass[1] = p2;

        let ang_tol = precision::angular();
        let sq_confusion = precision::p_confusion() * precision::p_confusion();

        for i in 1..=nb_pnts {
            let ii = i + 2;
            let p3 = if ii > nb_pnts {
                pclass[ii - nb_pnts - 1]
            } else {
                let pt = wire[ii - 1];
                pclass[ii - 1] = pt;
                pt
            };

            let a = Vec2d::from_points(&p1, &p2);
            let b = Vec2d::from_points(&p2, &p3);
            if a.square_magnitude() > sq_confusion && b.square_magnitude() > sq_confusion {
                if let Ok(cur_angle) = a.angle(&b) {
                    let cur_angle_abs = cur_angle.abs();
                    if cur_angle_abs > ang_tol && (PI - cur_angle_abs) > ang_tol {
                        angle += cur_angle;
                        p1 = p2;
                    }
                }
            }
            p2 = p3;
        }

        if angle.abs() < ang_tol {
            angle = 0.0;
        }

        let cls = if nb_pnts >= STRIP_THRESHOLD
            && (range_u.1 - range_u.0) > 1e-10
            && (range_v.1 - range_v.0) > 1e-10
        {
            WireClass2d::Striped(StripedClass2d::new(
                &pclass, tol_uv.0, tol_uv.1, range_u.0, range_v.0, range_u.1, range_v.1,
            ))
        } else {
            WireClass2d::Direct(CSLibClass2d::new(
                &pclass, tol_uv.0, tol_uv.1, range_u.0, range_v.0, range_u.1, range_v.1,
            ))
        };
        self.tab_class.push(cls);
        self.tab_orient.push(angle >= 0.0);
    }
}
