//! Private helpers: things the crates below do not offer in the form BRepCheck needs.

use crate::error::{Error, Result};
use occt_geom::geom2d::HCurve2d;
use occt_gp::{Dir, Dir2d, XYZ, XY};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Face, Orientation, Shape};

/// BRep_Tool::CurveOnSurface(E, F, First, Last) with the plane projection's unported approximation reported as
/// `NotImplemented` (occt-topo's `curve_on_surface` answers a null curve there). See docs/occt-check.md.
pub fn curve_on_surface(e: &Edge, f: &Face) -> Result<(Option<HCurve2d>, f64, f64)> {
    let (s, l) = bt::surface(f);
    let mut le = e.clone();
    if f.orientation() == Orientation::Reversed {
        le.reverse();
    }
    let (pc, first, last, stored) = bt::curve_on_surface_sl(&le, s.as_ref(), &l);
    if pc.is_none() && !stored {
        // occt-topo fell back to CurveOnPlane and may have swallowed an error: run it again to see it.
        if let Err(e) = bt::curve_on_plane(&le, s.as_ref(), &l) {
            return Err(e.into());
        }
    }
    Ok((pc, first, last))
}

/// gp_Dir(x, y, z) without the null check (the release build compiles Standard_ConstructionError out); as
/// occt-classify's private helper.
pub fn dir_nc(x: f64, y: f64, z: f64) -> Dir {
    let sq = x * x + y * y + z * z;
    let r = occt_gp::gp::resolution();
    if sq >= (1.0 - r) && sq <= (1.0 + r) {
        return Dir::from_xyz_unchecked(XYZ::new(x, y, z));
    }
    let d = sq.sqrt();
    Dir::from_xyz_unchecked(XYZ::new(x / d, y / d, z / d))
}

/// gp_Dir2d(x, y) without the null check.
#[allow(dead_code)]
pub fn dir2d_nc(x: f64, y: f64) -> Dir2d {
    let sq = x * x + y * y;
    let r = occt_gp::gp::resolution();
    if sq >= (1.0 - r) && sq <= (1.0 + r) {
        return Dir2d::from_xy_unchecked(XY::new(x, y));
    }
    let d = sq.sqrt();
    Dir2d::from_xy_unchecked(XY::new(x / d, y / d))
}

/// NCollection_IndexedMap<TopoDS_Shape> with the default hasher: keyed by IsEqual (TShape, location and
/// orientation), insertion order, 1-based indices.
#[derive(Clone, Debug, Default)]
pub struct EqualMap {
    keys: Vec<Shape>,
}

impl EqualMap {
    pub fn add(&mut self, s: &Shape) -> usize {
        if let Some(i) = self.keys.iter().position(|k| k.is_equal(s)) {
            return i + 1;
        }
        self.keys.push(s.clone());
        self.keys.len()
    }
    #[allow(dead_code)]
    pub fn find_index(&self, s: &Shape) -> usize {
        self.keys.iter().position(|k| k.is_equal(s)).map_or(0, |i| i + 1)
    }
    pub fn find_key(&self, i: usize) -> &Shape {
        &self.keys[i - 1]
    }
    pub fn extent(&self) -> usize {
        self.keys.len()
    }
}

#[allow(dead_code)]
pub fn failure(m: &'static str) -> Error {
    Error::Failure(m)
}
