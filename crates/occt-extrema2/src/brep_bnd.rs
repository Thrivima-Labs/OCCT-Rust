//! BRepBndLib::Add(S, B, useTriangulation = true) for shapes without meshes, with every surface kind.
//!
//! occt-bnd's `brep_bnd_lib::add` boxes faces on planes and elementary surfaces and refuses the others; this
//! runs the same sequence of additions (faces, then the edges outside faces, then the vertices outside edges) and
//! boxes the refused faces with `bnd_surface` (BndLib_AddSurface::Add on the face's restricted
//! BRepAdaptor_Surface).

use crate::bnd_surface;
use crate::Result;
use occt_bnd::BndBox;
use occt_brepadaptor::BRepAdaptorSurface;
use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, Face, Shape, ShapeEnum};

/// BRepBndLib::Add(S, B).
pub fn add(s: &Shape, b: &mut BndBox) -> Result<()> {
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let fs = ex.current().clone();
        match occt_bnd::brep_bnd_lib::add(&fs, b, true) {
            Ok(()) => {}
            Err(occt_bnd::Error::Failure(_)) => {
                // A face on a free-form, swept or offset surface: occt-bnd returns before touching the box.
                let f = Face::from_shape_unchecked(fs);
                let sa = BRepAdaptorSurface::new(&f, true)?.to_surface();
                let (u1, u2, v1, v2) =
                    (sa.first_u_parameter(), sa.last_u_parameter(), sa.first_v_parameter(), sa.last_v_parameter());
                bnd_surface::add_surface(&sa, u1, u2, v1, v2, bt::tolerance_face(&f), b)?;
            }
            Err(e) => return Err(e.into()),
        }
        ex.next();
    }
    let mut ex = Explorer::new(s, ShapeEnum::Edge, ShapeEnum::Face);
    while ex.more() {
        occt_bnd::brep_bnd_lib::add(ex.current(), b, true)?;
        ex.next();
    }
    let mut ex = Explorer::new(s, ShapeEnum::Vertex, ShapeEnum::Edge);
    while ex.more() {
        occt_bnd::brep_bnd_lib::add(ex.current(), b, true)?;
        ex.next();
    }
    Ok(())
}
