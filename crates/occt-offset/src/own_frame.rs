//! The part's own axes, for the builders that look for faces along the coordinate axes.
//!
//! Not in OCCT, whose one engine has no such builders. An offset turns with its part, so a part
//! they refuse only because it stands turned is offset along its own axes and turned back.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_geom::{Curve, Surface};
use occt_gp::{Ax3, Dir, Pnt, Trsf, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Explorer, Face, Location, Shape, ShapeEnum};

/// The turn that lays the part's first flat face, with a straight edge of it when it has one,
/// along the coordinate axes. `None` when there is no flat face or the part lies so already.
pub(crate) fn to_own_axes(shape: &Shape) -> Option<Location> {
    let mut flat = None;
    let mut faces = Explorer::find(shape, ShapeEnum::Face);
    while faces.more() {
        let face = Face::try_from(faces.current().clone()).ok()?;
        faces.next();
        let Ok(Some(surf)) = bt::surface_transformed(&face) else { continue };
        let mut base = &surf;
        while let Surface::RectangularTrimmed(t) = base.as_ref() {
            base = t.basis_surface();
        }
        let Surface::Plane(plane) = base.as_ref() else { continue };
        let normal = *plane.position().direction();
        if let Some(along) = straight_edge(&face) {
            flat = Some((normal, along));
            break;
        }
        flat.get_or_insert((normal, *plane.position().x_direction()));
    }
    let (normal, along) = flat?;
    if on_axis(&normal) && on_axis(&along) {
        return None;
    }
    let frame = Ax3::new(Pnt::new(0.0, 0.0, 0.0), normal, along).ok()?;
    let mut turn = Trsf::new();
    turn.set_transformation_to(&frame);
    Some(Location::new(&turn))
}

fn straight_edge(face: &Face) -> Option<Dir> {
    let mut edges = Explorer::find(face.as_shape(), ShapeEnum::Edge);
    while edges.more() {
        if let Ok(edge) = Edge::try_from(edges.current().clone()) {
            if let Ok((Some(c), _, _)) = bt::curve_transformed(&edge) {
                let mut base = &c;
                while let Curve::Trimmed(t) = base.as_ref() {
                    base = t.basis_curve();
                }
                if let Curve::Line(line) = base.as_ref() {
                    return Some(*line.position().direction());
                }
            }
        }
        edges.next();
    }
    None
}

fn on_axis(d: &Dir) -> bool {
    let v = Vec3::from_dir(d);
    let big = v.x().abs().max(v.y().abs()).max(v.z().abs());
    1.0 - big < 1e-15
}
