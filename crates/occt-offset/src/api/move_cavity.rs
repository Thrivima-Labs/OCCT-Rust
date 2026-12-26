//! Moving the wall of a cavity (a bore, a spherical or toroidal pocket) bodily, not along its normals: the
//! wall's surface is translated, the faces round it are trimmed or extended to it, and the space the wall
//! left is closed over. Not in OCCT, whose face moves (`BRepOffset_MakeOffset::SetOffsetOnFace`) offset
//! a face along its normals, so that a bore changes radius instead of moving (see docs/STATUS.md,
//! "Deliberate departures").
//!
//! The solid is taken as the set it is: the wall bounds a region R that its surface encloses (inside a
//! cylinder, sphere or torus), and the solid is F \ R, F the solid with the wall removed and its place filled
//! (`BRepAlgoAPI_Defeaturing`). That is checked, not assumed: F less R where the wall is must give the solid
//! back, volume and area. The moved solid is then F \ (R + by). It holds for a bore through the solid (R a
//! cylinder past the solid both ways), a ball-shaped or ring-shaped pocket inside it, and the moves that
//! break the wall out through the solid's side (the trimmed neighbours change their topology; the set
//! answer does not care).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_bnd::{brep_bnd_lib, BndBox};
use occt_bop::{Cut, Defeaturing};
use occt_geom::{GeomSurface, Surface};
use occt_gp::{Ax2, Trsf, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::MakeOneAxis;
use occt_topo::brep::tool as bt;
use occt_topo::{Explorer, Face, Shape, ShapeEnum};

use crate::error::{Error, Result};

/// The region a closed surface encloses, transformed by `trsf` and, for a cylinder, long enough to pass through
/// a box of diagonal `reach` about any point of its axis near the solid.
fn enclosed_trsf(surf: &Surface, trsf: &Trsf, reach: f64, centre: &occt_gp::Pnt) -> Result<Shape> {
    let solid = match surf {
        Surface::Cylinder(c) => {
            let ax = c.position().ax2()?.transformed(trsf);
            let d = occt_gp::Vec3::from_dir(ax.direction());
            // start a reach before the point of the axis nearest the solid's centre
            let along = Vec3::from_points(ax.location(), centre).dot(&d);
            let start = ax.location().translated(&d.multiplied(along - reach));
            let axes = Ax2::new(start, *ax.direction(), *ax.x_direction())?;
            MakeOneAxis::cylinder_axes(axes, c.radius(), 2.0 * reach).solid()
        }
        Surface::Sphere(s) => {
            MakeOneAxis::sphere_axes(s.position().ax2()?.transformed(trsf), s.radius()).solid()
        }
        Surface::Torus(t) => MakeOneAxis::torus_axes(
            t.position().ax2()?.transformed(trsf),
            t.major_radius(),
            t.minor_radius(),
        )
        .solid(),
        _ => {
            return Err(Error::NotDone(
                "move_cavity_wall: the wall is not on a cylinder, sphere or torus",
            ))
        }
    };
    Ok(solid
        .map_err(|_| Error::NotDone("move_cavity_wall: the enclosed region"))?
        .as_shape()
        .clone())
}

fn volume_area(s: &Shape) -> Result<(f64, f64)> {
    let gp = |_| Error::NotDone("move_cavity_wall: mass properties");
    let v = brep_gprop::volume_properties(s, false, false)
        .map_err(gp)?
        .mass();
    let a = brep_gprop::surface_properties(s, false).map_err(gp)?.mass();
    Ok((v, a))
}

fn cut(a: &Shape, b: &Shape) -> Result<Shape> {
    let mut c = Cut::new(a.clone(), b.clone());
    c.build();
    if !c.is_done() {
        return Err(Error::NotDone("move_cavity_wall: the cut"));
    }
    Ok(c.shape().clone())
}

/// `solid` with the cavity wall `wall` translated by `by`. Errors where the wall is not the whole wall of a
/// cavity its surface encloses (checked by recutting it in place), or a step fails.
pub fn move_cavity_wall(solid: &Shape, wall: &Face, by: &Vec3) -> Result<Shape> {
    let mut trsf = Trsf::new();
    trsf.set_translation(by);
    move_cavity_wall_trsf(solid, wall, &trsf)
}

/// `solid` with the cavity wall `wall` rigidly moved by `trsf`. Errors where the wall is not the whole wall
/// of a cavity its surface encloses (checked by recutting it in place), or a step fails.
pub fn move_cavity_wall_trsf(solid: &Shape, wall: &Face, trsf: &Trsf) -> Result<Shape> {
    let (Some(surf), loc) = bt::surface(wall) else {
        return Err(Error::NotDone("move_cavity_wall: the wall has no surface"));
    };
    let mut surf = match surf.as_ref() {
        Surface::RectangularTrimmed(t) => t.basis_surface().as_ref().clone(),
        s => s.clone(),
    };
    if !loc.is_identity() {
        surf.transform(loc.transformation())?;
    }
    let mut bnd = BndBox::new();
    brep_bnd_lib::add(solid, &mut bnd, false)
        .map_err(|_| Error::NotDone("move_cavity_wall: the bounding box"))?;
    let (x0, y0, z0, x1, y1, z1) = bnd
        .get()
        .map_err(|_| Error::NotDone("move_cavity_wall: an empty solid"))?;
    let centre = occt_gp::Pnt::new(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1));
    let moved_centre = centre.transformed(trsf);
    let shift_dist = centre.distance(&moved_centre);
    let reach = 2.0 * ((x1 - x0).hypot(y1 - y0).hypot(z1 - z0) + shift_dist);

    let mut def = Defeaturing::new();
    def.set_shape(solid.clone());
    def.add_face_to_remove(wall.as_shape().clone());
    def.set_run_parallel(false);
    def.build();
    if !def.is_done() {
        return Err(Error::NotDone(
            "move_cavity_wall: the wall could not be removed",
        ));
    }
    let filled = def.shape().clone();

    // the solid is the filled one less the region the wall encloses: recut in place, it must come back
    let (v0, a0) = volume_area(solid)?;
    let (v1, a1) = volume_area(&cut(
        &filled,
        &enclosed_trsf(&surf, &Trsf::new(), reach, &centre)?,
    )?)?;
    if (v1 - v0).abs() > 1e-9 * v0.abs().max(1.0) || (a1 - a0).abs() > 1e-9 * a0.max(1.0) {
        return Err(Error::NotDone(
            "move_cavity_wall: the wall does not bound a cavity its surface encloses",
        ));
    }
    let moved = cut(&filled, &enclosed_trsf(&surf, trsf, reach, &moved_centre)?)?;
    let mut solids = Vec::new();
    let mut ex = Explorer::find(&moved, ShapeEnum::Solid);
    while ex.more() {
        solids.push(ex.current().clone());
        ex.next();
    }
    match solids.len() {
        1 => Ok(solids.remove(0)),
        _ => Err(Error::NotDone(
            "move_cavity_wall: the moved wall splits the solid or leaves nothing",
        )),
    }
}
