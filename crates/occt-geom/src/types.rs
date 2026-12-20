//! GeomAbs_Shape and the evaluation results of Geom_Curve / Geom_Surface / Geom2d_Curve (OCCT 8's `ResD1..ResD3`).

use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};

/// GeomAbs_Shape: the continuity of a curve or surface. Ordered like OCCT's enum (C0 < G1 < C1 < G2 < C2 < C3 < CN).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Shape {
    C0,
    G1,
    C1,
    G2,
    C2,
    C3,
    CN,
}

impl Shape {
    /// The OCCT enum value (GeomAbs_C0 = 0 ... GeomAbs_CN = 6).
    pub fn as_i32(self) -> i32 {
        self as i32
    }
}

/// Geom_Curve::ResD1.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CurveD1 {
    pub p: Pnt,
    pub d1: Vec3,
}

/// Geom_Curve::ResD2.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CurveD2 {
    pub p: Pnt,
    pub d1: Vec3,
    pub d2: Vec3,
}

/// Geom_Curve::ResD3.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CurveD3 {
    pub p: Pnt,
    pub d1: Vec3,
    pub d2: Vec3,
    pub d3: Vec3,
}

/// Geom_Surface::ResD1.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SurfD1 {
    pub p: Pnt,
    pub d1u: Vec3,
    pub d1v: Vec3,
}

/// Geom_Surface::ResD2.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SurfD2 {
    pub p: Pnt,
    pub d1u: Vec3,
    pub d1v: Vec3,
    pub d2u: Vec3,
    pub d2v: Vec3,
    pub d2uv: Vec3,
}

/// Geom_Surface::ResD3.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SurfD3 {
    pub p: Pnt,
    pub d1u: Vec3,
    pub d1v: Vec3,
    pub d2u: Vec3,
    pub d2v: Vec3,
    pub d2uv: Vec3,
    pub d3u: Vec3,
    pub d3v: Vec3,
    pub d3uuv: Vec3,
    pub d3uvv: Vec3,
}

/// Geom2d_Curve::ResD1.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Curve2dD1 {
    pub p: Pnt2d,
    pub d1: Vec2d,
}

/// Geom2d_Curve::ResD2.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Curve2dD2 {
    pub p: Pnt2d,
    pub d1: Vec2d,
    pub d2: Vec2d,
}

/// Geom2d_Curve::ResD3.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Curve2dD3 {
    pub p: Pnt2d,
    pub d1: Vec2d,
    pub d2: Vec2d,
    pub d3: Vec2d,
}

impl From<occt_gp::elslib::SurfD2> for SurfD2 {
    #[inline(always)]
    fn from(s: occt_gp::elslib::SurfD2) -> Self {
        SurfD2 { p: s.p, d1u: s.vu, d1v: s.vv, d2u: s.vuu, d2v: s.vvv, d2uv: s.vuv }
    }
}

impl From<occt_gp::elslib::SurfD3> for SurfD3 {
    #[inline(always)]
    fn from(s: occt_gp::elslib::SurfD3) -> Self {
        SurfD3 {
            p: s.p,
            d1u: s.vu,
            d1v: s.vv,
            d2u: s.vuu,
            d2v: s.vvv,
            d2uv: s.vuv,
            d3u: s.vuuu,
            d3v: s.vvvv,
            d3uuv: s.vuuv,
            d3uvv: s.vuvv,
        }
    }
}
