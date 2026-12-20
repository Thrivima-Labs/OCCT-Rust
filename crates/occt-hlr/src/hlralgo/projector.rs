//! Port of `HLRAlgo_Projector.{hxx,lxx,cxx}`.

use crate::{Error, Result};
use occt_gp::precision::angular;
use occt_gp::{Ax2, Dir, Lin, Pnt, Pnt2d, Trsf, Vec2d, Vec3};
use std::f64::consts::PI;

#[inline]
fn trsf_type(trsf: &Trsf) -> i32 {
    let mat = trsf.vectorial_part();
    if (mat.value(1, 1).unwrap_or(0.0) - 1.0).abs() < 1e-15
        && (mat.value(2, 2).unwrap_or(0.0) - 1.0).abs() < 1e-15
        && (mat.value(3, 3).unwrap_or(0.0) - 1.0).abs() < 1e-15
    {
        1 // top
    } else if (mat.value(1, 1).unwrap_or(0.0) - 0.7071067811865476).abs() < 1e-15
        && (mat.value(1, 2).unwrap_or(0.0) + 0.5).abs() < 1e-15
        && (mat.value(1, 3).unwrap_or(0.0) - 0.5).abs() < 1e-15
        && (mat.value(2, 1).unwrap_or(0.0) - 0.7071067811865476).abs() < 1e-15
        && (mat.value(2, 2).unwrap_or(0.0) - 0.5).abs() < 1e-15
        && (mat.value(2, 3).unwrap_or(0.0) + 0.5).abs() < 1e-15
        && mat.value(3, 1).unwrap_or(0.0).abs() < 1e-15
        && (mat.value(3, 2).unwrap_or(0.0) - 0.7071067811865476).abs() < 1e-15
        && (mat.value(3, 3).unwrap_or(0.0) - 0.7071067811865476).abs() < 1e-15
    {
        0 // standard axono
    } else if (mat.value(1, 1).unwrap_or(0.0) - 1.0).abs() < 1e-15
        && (mat.value(2, 3).unwrap_or(0.0) - 1.0).abs() < 1e-15
        && (mat.value(3, 2).unwrap_or(0.0) + 1.0).abs() < 1e-15
    {
        2 // front
    } else if (mat.value(1, 1).unwrap_or(0.0) - 0.7071067811865476).abs() < 1e-15
        && (mat.value(1, 2).unwrap_or(0.0) - 0.7071067811865476).abs() < 1e-15
        && mat.value(1, 3).unwrap_or(0.0).abs() < 1e-15
        && (mat.value(2, 1).unwrap_or(0.0) + 0.5).abs() < 1e-15
        && (mat.value(2, 2).unwrap_or(0.0) - 0.5).abs() < 1e-15
        && (mat.value(2, 3).unwrap_or(0.0) - 0.7071067811865476).abs() < 1e-15
        && (mat.value(3, 1).unwrap_or(0.0) - 0.5).abs() < 1e-15
        && (mat.value(3, 2).unwrap_or(0.0) + 0.5).abs() < 1e-15
        && (mat.value(3, 3).unwrap_or(0.0) - 0.7071067811865476).abs() < 1e-15
    {
        3 // axo
    } else {
        -1
    }
}

/// `HLRAlgo_Projector`.
#[derive(Clone, Debug)]
pub struct Projector {
    my_type: i32,
    my_persp: bool,
    my_focus: f64,
    my_scaled_trsf: Trsf,
    my_trsf: Trsf,
    my_inv_trsf: Trsf,
    my_d1: Vec2d,
    my_d2: Vec2d,
    my_d3: Vec2d,
}

impl Default for Projector {
    fn default() -> Self {
        let mut p = Self {
            my_type: -1,
            my_persp: false,
            my_focus: 0.0,
            my_scaled_trsf: Trsf::new(),
            my_trsf: Trsf::new(),
            my_inv_trsf: Trsf::new(),
            my_d1: Vec2d::new(0.0, 0.0),
            my_d2: Vec2d::new(0.0, 0.0),
            my_d3: Vec2d::new(0.0, 0.0),
        };
        p.scaled(false);
        p
    }
}

impl Projector {
    pub fn from_ax2(cs: &Ax2) -> Self {
        let mut t = Trsf::new();
        t.set_transformation_to(&occt_gp::Ax3::from_ax2(cs));
        let mut p = Self {
            my_type: -1,
            my_persp: false,
            my_focus: 0.0,
            my_scaled_trsf: t,
            my_trsf: Trsf::new(),
            my_inv_trsf: Trsf::new(),
            my_d1: Vec2d::new(0.0, 0.0),
            my_d2: Vec2d::new(0.0, 0.0),
            my_d3: Vec2d::new(0.0, 0.0),
        };
        p.scaled(false);
        p.set_direction();
        p
    }

    pub fn from_ax2_perspective(cs: &Ax2, focus: f64) -> Self {
        let mut t = Trsf::new();
        t.set_transformation_to(&occt_gp::Ax3::from_ax2(cs));
        let mut p = Self {
            my_type: -1,
            my_persp: true,
            my_focus: focus,
            my_scaled_trsf: t,
            my_trsf: Trsf::new(),
            my_inv_trsf: Trsf::new(),
            my_d1: Vec2d::new(0.0, 0.0),
            my_d2: Vec2d::new(0.0, 0.0),
            my_d3: Vec2d::new(0.0, 0.0),
        };
        p.scaled(false);
        p.set_direction();
        p
    }

    pub fn from_trsf(t: Trsf, persp: bool, focus: f64) -> Self {
        let mut p = Self {
            my_type: -1,
            my_persp: persp,
            my_focus: focus,
            my_scaled_trsf: t,
            my_trsf: Trsf::new(),
            my_inv_trsf: Trsf::new(),
            my_d1: Vec2d::new(0.0, 0.0),
            my_d2: Vec2d::new(0.0, 0.0),
            my_d3: Vec2d::new(0.0, 0.0),
        };
        p.scaled(false);
        p.set_direction();
        p
    }

    pub fn from_trsf_dirs(
        t: Trsf,
        persp: bool,
        focus: f64,
        v1: Vec2d,
        v2: Vec2d,
        v3: Vec2d,
    ) -> Self {
        let mut p = Self {
            my_type: -1,
            my_persp: persp,
            my_focus: focus,
            my_scaled_trsf: t,
            my_trsf: Trsf::new(),
            my_inv_trsf: Trsf::new(),
            my_d1: v1,
            my_d2: v2,
            my_d3: v3,
        };
        p.scaled(false);
        p
    }

    pub fn set(&mut self, t: Trsf, persp: bool, focus: f64) {
        self.my_persp = persp;
        self.my_focus = focus;
        self.my_scaled_trsf = t;
        self.scaled(false);
        self.set_direction();
    }

    pub fn set_direction(&mut self) {
        let mut v1 = Vec3::new(1.0, 0.0, 0.0);
        v1.transform(&self.my_trsf);
        if v1.x().abs() + v1.y().abs() < angular() {
            v1 = Vec3::new(1.0, 1.0, 0.0);
        }
        self.my_d1 = Vec2d::new(-v1.y(), v1.x());

        let mut v2 = Vec3::new(0.0, 1.0, 0.0);
        v2.transform(&self.my_trsf);
        if v2.x().abs() + v2.y().abs() < angular() {
            v2 = Vec3::new(1.0, 1.0, 0.0);
        }
        self.my_d2 = Vec2d::new(-v2.y(), v2.x());

        let mut v3 = Vec3::new(0.0, 0.0, 1.0);
        v3.transform(&self.my_trsf);
        if v3.x().abs() + v3.y().abs() < angular() {
            v3 = Vec3::new(1.0, 1.0, 0.0);
        }
        self.my_d3 = Vec2d::new(-v3.y(), v3.x());
    }

    pub fn scaled(&mut self, on: bool) {
        self.my_type = -1;
        self.my_trsf = self.my_scaled_trsf;
        if !on {
            let _ = self.my_trsf.set_scale_factor(1.0);
            if !self.my_persp {
                self.my_trsf.set_translation_part(&Vec3::new(0.0, 0.0, 0.0));
                self.my_type = trsf_type(&self.my_trsf);
            }
        }
        self.my_inv_trsf = self.my_trsf;
        let _ = self.my_inv_trsf.invert();
    }

    #[inline]
    pub fn directions(&self) -> (Vec2d, Vec2d, Vec2d) {
        (self.my_d1, self.my_d2, self.my_d3)
    }

    #[inline]
    pub fn perspective(&self) -> bool {
        self.my_persp
    }

    #[inline]
    pub fn transformation(&self) -> &Trsf {
        &self.my_trsf
    }

    #[inline]
    pub fn inverted_transformation(&self) -> &Trsf {
        &self.my_inv_trsf
    }

    #[inline]
    pub fn full_transformation(&self) -> &Trsf {
        &self.my_scaled_trsf
    }

    #[inline]
    pub fn focus(&self) -> Result<f64> {
        if !self.my_persp {
            return Err(Error::NoSuchObject("HLRAlgo_Projector::Not a Perspective"));
        }
        Ok(self.my_focus)
    }

    #[inline]
    pub fn transform_vec(&self, d: &mut Vec3) {
        d.transform(&self.my_trsf);
    }

    #[inline]
    pub fn transform_pnt(&self, pnt: &mut Pnt) {
        pnt.transform(&self.my_trsf);
    }

    #[inline]
    pub fn project_2d_in_place(&self, p: &Pnt, pout: &mut Pnt2d) {
        match self.my_type {
            // Faithful quirk: OCCT HLRAlgo_Projector.cxx case 0 omits Pout.SetCoord(X, Y).
            0 => {}
            1 => *pout = Pnt2d::new(p.x(), p.y()),
            2 => *pout = Pnt2d::new(p.x(), p.z()),
            3 => {
                let xmy05 = (p.x() - p.y()) * 0.5;
                let z07 = p.z() * 0.7071067811865476;
                let x = 0.7071067811865476 * (p.x() + p.y());
                let y = -xmy05 + z07;
                *pout = Pnt2d::new(x, y);
            }
            _ => {
                let mut p2 = *p;
                self.transform_pnt(&mut p2);
                if self.my_persp {
                    let r = 1.0 - p2.z() / self.my_focus;
                    *pout = Pnt2d::new(p2.x() / r, p2.y() / r);
                } else {
                    *pout = Pnt2d::new(p2.x(), p2.y());
                }
            }
        }
    }

    #[inline]
    pub fn project_2d(&self, p: &Pnt) -> Pnt2d {
        let mut pout = Pnt2d::new(0.0, 0.0);
        self.project_2d_in_place(p, &mut pout);
        pout
    }

    #[inline]
    pub fn project_xyz(&self, p: &Pnt) -> (f64, f64, f64) {
        match self.my_type {
            0 => {
                let x07 = p.x() * 0.7071067811865475;
                let y05 = p.y() * 0.5;
                let z05 = p.z() * 0.5;
                (
                    x07 - y05 + z05,
                    x07 + y05 - z05,
                    0.7071067811865475 * (p.y() + p.z()),
                )
            }
            1 => (p.x(), p.y(), p.z()),
            2 => (p.x(), p.z(), -p.y()),
            3 => {
                let xmy05 = (p.x() - p.y()) * 0.5;
                let z07 = p.z() * 0.7071067811865476;
                (
                    0.7071067811865476 * (p.x() + p.y()),
                    -xmy05 + z07,
                    xmy05 + z07,
                )
            }
            _ => {
                let mut p2 = *p;
                self.transform_pnt(&mut p2);
                let (mut x, mut y, z) = (p2.x(), p2.y(), p2.z());
                if self.my_persp {
                    let r = 1.0 - z / self.my_focus;
                    x /= r;
                    y /= r;
                }
                (x, y, z)
            }
        }
    }

    #[inline]
    pub fn project_d1(&self, p: &Pnt, d1: &Vec3) -> (Pnt2d, Vec2d) {
        let mut pp = *p;
        pp.transform(&self.my_trsf);
        let mut dd1 = *d1;
        dd1.transform(&self.my_trsf);
        if self.my_persp {
            let r = 1.0 - pp.z() / self.my_focus;
            let pout = Pnt2d::new(pp.x() / r, pp.y() / r);
            let d1out = Vec2d::new(
                dd1.x() / r + pp.x() * dd1.z() / (self.my_focus * r * r),
                dd1.y() / r + pp.y() * dd1.z() / (self.my_focus * r * r),
            );
            (pout, d1out)
        } else {
            (Pnt2d::new(pp.x(), pp.y()), Vec2d::new(dd1.x(), dd1.y()))
        }
    }

    pub fn shoot(&self, x: f64, y: f64) -> Lin {
        let mut l = if self.my_persp {
            Lin::new(occt_gp::Ax1::new(
                Pnt::new(0.0, 0.0, self.my_focus),
                Dir::new(x, y, -self.my_focus).unwrap(),
            ))
        } else {
            Lin::new(occt_gp::Ax1::new(
                Pnt::new(x, y, 0.0),
                Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, -1.0)),
            ))
        };
        l.transform(&self.my_inv_trsf);
        l
    }

    #[inline]
    pub fn trsf_type(&self) -> i32 {
        self.my_type
    }

    /// Helper for computing the standard 2D projection direction (`PI/14` grid unused here; kept for convenience).
    #[allow(dead_code)]
    pub(crate) fn _pi(&self) -> f64 {
        PI
    }
}
