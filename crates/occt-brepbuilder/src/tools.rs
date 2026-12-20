//! BRepTools helpers (ModelingData/TKBRep/BRepTools/BRepTools.cxx).

use occt_topo::brep::tool as bt;
use occt_topo::Vertex;

/// BRepTools::Compare(V1, V2): the same vertex, or closer than either tolerance.
pub fn compare_vertices(v1: &Vertex, v2: &Vertex) -> bool {
    if v1.is_same(v2.as_shape()) {
        return true;
    }
    let l = bt::pnt(v1).distance(&bt::pnt(v2));
    l <= bt::tolerance_vertex(v1) || l <= bt::tolerance_vertex(v2)
}

/// BRepTools::IsReallyClosed(E, F): a seam of the face that the face uses twice.
pub fn is_really_closed(e: &occt_topo::Edge, f: &occt_topo::Face) -> bool {
    if !bt::is_closed_on_face(e, f) {
        return false;
    }
    let mut nbocc = 0;
    let mut ex = occt_topo::Explorer::find(f.as_shape(), occt_topo::ShapeEnum::Edge);
    while ex.more() {
        if ex.current().is_same(e.as_shape()) {
            nbocc += 1;
        }
        ex.next();
    }
    nbocc == 2
}

/// BRepTools::UVBounds(F, W): the UV box of the wire's pcurves on the face (all 0 for no edge).
pub fn uv_bounds_wire(f: &occt_topo::Face, w: &occt_topo::Wire) -> crate::Result<(f64, f64, f64, f64)> {
    // occt-bnd keeps AddUVBounds(F, E) private: a face holding only this wire gives the same box (its edges are
    // the wire's; the face's orientation does not change the box, a seam being visited both ways).
    let mut ex = occt_topo::Explorer::find(w.as_shape(), occt_topo::ShapeEnum::Edge);
    if !ex.more() {
        return Ok((0., 0., 0., 0.));
    }
    ex.next();
    let tmp = f.empty_copied();
    occt_topo::Builder.add(tmp.as_shape(), w.as_shape())?;
    Ok(occt_bnd::brep_bnd_lib::uv_bounds(&tmp)?)
}

/// BRepTools::OuterWire(F): the wire whose UV box contains every other wire's (the first one if none does).
pub fn outer_wire(f: &occt_topo::Face) -> crate::Result<occt_topo::Wire> {
    let pc = occt_gp::precision::p_confusion();
    let mut ex = occt_topo::Explorer::find(f.as_shape(), occt_topo::ShapeEnum::Wire);
    let mut wres = occt_topo::Wire::default();
    if ex.more() {
        wres = occt_topo::Wire::from_shape_unchecked(ex.current().clone());
        ex.next();
        if ex.more() {
            let (mut umin_, mut umax_, mut vmin_, mut vmax_) = uv_bounds_wire(f, &wres)?;
            while ex.more() {
                let w = occt_topo::Wire::from_shape_unchecked(ex.current().clone());
                let (umin, umax, vmin, vmax) = uv_bounds_wire(f, &w)?;
                if umin - umin_ <= pc && umax - umax_ >= -pc && vmin - vmin_ <= pc && vmax - vmax_ >= -pc {
                    wres = w;
                    (umin_, umax_, vmin_, vmax_) = (umin, umax, vmin, vmax);
                }
                ex.next();
            }
        }
    }
    Ok(wres)
}

/// BRepTools::UpdateFaceUVPoints(F): the UV points of each edge's curve on the face's surface recomputed from its
/// pcurve(s) (stops at the first locked edge, as OCCT).
pub fn update_face_uv_points(f: &occt_topo::Face) {
    let (surf, loc) = bt::surface(f);
    let mut ex = occt_topo::Explorer::find(f.as_shape(), occt_topo::ShapeEnum::Edge);
    while ex.more() {
        let e = ex.current().clone();
        ex.next();
        let ts = e.tshape().expect("edge");
        if ts.locked() {
            return;
        }
        let eloc = loc.predivided(e.location());
        let mut te = ts.edge_data_mut().expect("BRep_TEdge");
        if let Some(cr) = te
            .curves
            .iter_mut()
            .find(|cr| cr.gcurve().is_some() && cr.is_curve_on_surface_sl(surf.as_ref(), &eloc))
        {
            // BRep_GCurve::Update (occt-topo runs it from the range setters).
            let last = cr.gcurve().expect("GCurve").last;
            cr.set_last(last);
        }
    }
}

/// BRepTools::Update(S): every face not yet Checked gets its UV points updated and is marked Checked (vertices,
/// edges and wires: nothing).
pub fn update(s: &occt_topo::Shape) {
    let mut ex = occt_topo::Explorer::find(s, occt_topo::ShapeEnum::Face);
    while ex.more() {
        let f = occt_topo::Face::from_shape_unchecked(ex.current().clone());
        ex.next();
        if !f.checked() {
            update_face_uv_points(&f);
            f.tshape().expect("face").set_checked(true);
        }
    }
}
