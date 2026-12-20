//! Port of `ShapeAnalysis.{hxx,cxx}` static utilities and submodules.

use occt_bnd::BndBox2d;
use occt_geom::GeomSurface;
use occt_gp::{Pnt, Pnt2d, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{Face, Iterator as TIter, Shape, Vertex, Wire};
use occt_topo::{Orientation, ShapeEnum};

pub mod curve;
pub mod edge;
pub mod free_bounds;
pub mod shape_contents;
pub mod shape_tolerance;
pub mod shell;
pub mod surface;
pub mod transfer_parameters;
pub mod wire;
pub mod wire_order;

pub use curve::ShapeAnalysisCurve;
pub use edge::ShapeAnalysisEdge;
pub use free_bounds::FreeBounds;
pub use shape_contents::ShapeContents;
pub use shape_tolerance::ShapeTolerance;
pub use shell::ShapeAnalysisShell;
pub use surface::ShapeAnalysisSurface;
pub use transfer_parameters::{TransferParameters, TransferParametersProj};
pub use wire::ShapeAnalysisWire;
pub use wire_order::WireOrder;

use crate::shape_extend::WireData;
use crate::{Error, Result};

/// `ShapeAnalysis::AdjustByPeriod`.
#[inline]
pub fn adjust_by_period(val: f64, to_val: f64, period: f64) -> f64 {
    let diff = val - to_val;
    let d = diff.abs();
    let p = period.abs();
    if d <= 0.5 * p {
        return 0.0;
    }
    if p < 1e-100 {
        return diff;
    }
    (if diff > 0.0 { -p } else { p }) * (d / p + 0.5).floor()
}

/// `ShapeAnalysis::AdjustToPeriod`.
#[inline]
pub fn adjust_to_period(val: f64, val_min: f64, val_max: f64) -> f64 {
    adjust_by_period(val, 0.5 * (val_min + val_max), val_max - val_min)
}

/// `ShapeAnalysis::FindBounds`.
pub fn find_bounds(shape: &Shape) -> (Vertex, Vertex) {
    let ea = ShapeAnalysisEdge::new();
    match shape.shape_type() {
        ShapeEnum::Wire => {
            if let Ok(w) = shape.clone().try_into() {
                top_exp::wire_vertices(&w)
            } else {
                (Vertex::default(), Vertex::default())
            }
        }
        ShapeEnum::Edge => {
            if let Ok(e) = shape.clone().try_into() {
                (ea.first_vertex(&e), ea.last_vertex(&e))
            } else {
                (Vertex::default(), Vertex::default())
            }
        }
        ShapeEnum::Vertex => {
            if let Ok(v) = Vertex::try_from(shape.clone()) {
                (v.clone(), v)
            } else {
                (Vertex::default(), Vertex::default())
            }
        }
        _ => (Vertex::default(), Vertex::default()),
    }
}

/// `ShapeAnalysis::TotCross2D`.
pub fn tot_cross_2d(sewd: &WireData, face: &Face) -> f64 {
    let mut nbc = 0;
    let mut fuv = Pnt2d::new(0.0, 0.0);
    let mut uv0 = Pnt2d::new(0.0, 0.0);
    let mut totcross = 0.0;
    for i in 1..=sewd.nb_edges() {
        let edge = sewd.edge(i);
        let (c2d, f2d, l2d, _) = bt::curve_on_surface(&edge, face);
        if let Some(c2d) = c2d {
            nbc += 1;
            let mut seq = Vec::new();
            ShapeAnalysisCurve::get_sample_points_2d(&c2d, f2d, l2d, &mut seq);
            if edge.as_shape().orientation() == Orientation::Reversed {
                seq.reverse();
            }
            if nbc == 1 && !seq.is_empty() {
                fuv = seq[0];
                uv0 = fuv;
            }
            for luv in seq {
                totcross += (fuv.x() - luv.x()) * (fuv.y() + luv.y()) / 2.0;
                fuv = luv;
            }
        }
    }
    totcross += (fuv.x() - uv0.x()) * (fuv.y() + uv0.y()) / 2.0;
    totcross
}

/// `ShapeAnalysis::ContourArea`.
pub fn contour_area(wire: &Wire) -> f64 {
    let mut nbc = 0;
    let mut fuv = Pnt::new(0.0, 0.0, 0.0);
    let mut uv0 = Pnt::new(0.0, 0.0, 0.0);
    let mut total = XYZ::new(0.0, 0.0, 0.0);
    let mut ite = TIter::new(wire.as_shape(), false, true);
    while ite.more() {
        let edge_sh = ite.value().clone();
        ite.next();
        let Some(edge) = edge_sh.clone().try_into().ok() else { continue };
        let (c3d, _, first, last) = bt::curve(&edge);
        if let Some(c3d) = c3d {
            let mut seq = Vec::new();
            if !ShapeAnalysisCurve::get_sample_points_3d(&c3d, first, last, &mut seq) {
                continue;
            }
            nbc += 1;
            if edge.as_shape().orientation() == Orientation::Reversed {
                seq.reverse();
            }
            if nbc == 1 && !seq.is_empty() {
                fuv = seq[0];
                uv0 = fuv;
            }
            for luv in seq {
                total = total.added(luv.xyz().crossed(fuv.xyz()));
                fuv = luv;
            }
        }
    }
    total = total.added(uv0.xyz().crossed(fuv.xyz()));
    total.modulus() * 0.5
}

/// `ShapeAnalysis::IsOuterBound`.
///
/// For single-wire faces, checks `TotCross2D >= 0`. Multi-wire faces require
/// `BRepTopAdaptor_FClass2d` (`occt-classify`), which is not a dependency of this crate;
/// returns `Err(Error::NotImplemented)` for `nbw != 1`.
pub fn is_outer_bound(face: &Face) -> Result<bool> {
    let mut f = face.clone();
    f.set_orientation(Orientation::Forward);
    let mut nbw = 0;
    let mut last_w = Wire::default();
    let mut exp = Explorer::find(f.as_shape(), ShapeEnum::Wire);
    while exp.more() {
        if let Ok(w) = exp.current().clone().try_into() {
            last_w = w;
        }
        nbw += 1;
        exp.next();
    }
    if nbw == 1 {
        let (sewd, _) = WireData::from_wire(&last_w, true, true);
        Ok(tot_cross_2d(&sewd, &f) >= 0.0)
    } else {
        Err(Error::NotImplemented(
            "ShapeAnalysis::IsOuterBound for nbw != 1 requires occt-classify (BRepTopAdaptor_FClass2d)",
        ))
    }
}

/// `ShapeAnalysis::OuterWire`.
pub fn outer_wire(face: &Face) -> Wire {
    let mut af = face.clone();
    af.set_orientation(Orientation::Forward);
    let mut it = Explorer::find(af.as_shape(), ShapeEnum::Wire);
    while it.more() {
        let wire = it.current().clone().try_into().expect("Wire explorer yields wires");
        it.next();
        if !it.more() {
            return wire;
        }
        let (sewd, _) = WireData::from_wire(&wire, true, true);
        if tot_cross_2d(&sewd, &af) >= 0.0 {
            return wire;
        }
    }
    Wire::default()
}

/// `ShapeAnalysis::GetFaceUVBounds`.
pub fn get_face_uv_bounds(face: &Face) -> (f64, f64, f64, f64) {
    let mut ff = face.clone();
    ff.set_orientation(Orientation::Forward);
    let mut ex = Explorer::find(ff.as_shape(), ShapeEnum::Edge);
    if !ex.more() {
        let (s, _) = bt::surface(face);
        return s.map_or((0.0, 0.0, 0.0, 0.0), |s| s.bounds());
    }
    let mut b = BndBox2d::new();
    let sae = ShapeAnalysisEdge::new();
    let sac = ShapeAnalysisCurve::new();
    while ex.more() {
        if let Ok(edge) = ex.current().clone().try_into() {
            let (c2d, f, l) = sae.pcurve_face(&edge, face, false);
            if let Some(c2d) = c2d {
                sac.fill_bnd_box(&c2d, f, l, 20, true, &mut b);
            }
        }
        ex.next();
    }
    let (umin, vmin, umax, vmax) = b.get().unwrap_or((0.0, 0.0, 0.0, 0.0));
    (umin, umax, vmin, vmax)
}
