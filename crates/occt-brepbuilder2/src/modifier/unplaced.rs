//! A copy of a shape with every placement worked into the geometry.
//!
//! Not in OCCT (`BRepTools_PurgeLocations` there takes only mirrored and scaled placements out).
//! A placement that is shared, such as the one that makes the top of an extrusion out of its
//! bottom, leaves two sub-shapes with one body: in the copy each placed sub-shape has a body of
//! its own, so code that knows a sub-shape by its body, or reads its geometry without placing it,
//! is right about it.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashMap;
use std::sync::Arc;

use occt_geom::{HCurve, HSurface};
use occt_topo::brep::{CurveRepresentation, PointRepresentation};
use occt_topo::topods::Iterator as Children;
use occt_topo::top_tools::{IndexedDataMapOfShape, IndexedMapOfShape};
use occt_topo::{top_exp, Builder, Location, Orientation, Shape, ShapeEnum};

use crate::{Error, Result};

/// A shape without placements and the way from the sub-shapes of the given one to its own.
pub struct Unplaced {
    shape: Shape,
    /// Every sub-shape of the given shape, as it stands in it and forward, to its copy; empty when
    /// the given shape has no placement and stands for itself.
    copies: IndexedDataMapOfShape<Shape>,
}

impl Unplaced {
    pub fn new(shape: &Shape) -> Result<Unplaced> {
        if !has_placement(shape)? {
            return Ok(Unplaced { shape: shape.clone(), copies: IndexedDataMapOfShape::new() });
        }
        let mut copying = Copying::default();
        let mut faces = IndexedMapOfShape::new();
        top_exp::map_shapes(shape, ShapeEnum::Face, &mut faces);
        for i in 1..=faces.extent() {
            let face = faces.find_key(i);
            let data = face.tshape().and_then(|t| t.face_data().map(|f| (f.surface.clone(), f.location.clone())));
            if let Some((Some(surface), within)) = data {
                copying.of_a_face.entry(Arc::as_ptr(&surface) as usize).or_default();
                let at = face.location().multiplied(&within);
                let placed = copying.surface(&surface, &at)?;
                copying.of_a_face.entry(Arc::as_ptr(&surface) as usize).or_default().push((at, placed));
            }
        }
        let shape = copying.copy(shape, &Location::default())?;
        Ok(Unplaced { shape, copies: copying.copies })
    }

    /// The copy, or the given shape itself when it has no placement.
    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    /// Whether the given shape stands for itself.
    pub fn is_unchanged(&self) -> bool {
        self.copies.is_empty()
    }

    /// The copy of a sub-shape of the given shape, oriented like it.
    pub fn copy_of(&self, sub: &Shape) -> Option<Shape> {
        if self.is_unchanged() {
            return Some(sub.clone());
        }
        Some(self.copies.seek(&forward(sub))?.oriented(sub.orientation()))
    }

    /// The sub-shapes of the given shape, forward, each with its copy.
    pub fn pairs(&self) -> impl Iterator<Item = (&Shape, &Shape)> {
        (1..=self.copies.extent()).map(|i| (self.copies.find_key(i), self.copies.find_from_index(i)))
    }
}

fn forward(s: &Shape) -> Shape {
    s.oriented(Orientation::Forward)
}

fn has_placement(shape: &Shape) -> Result<bool> {
    let mut all = IndexedMapOfShape::new();
    top_exp::map_shapes_all(shape, &mut all, false, true);
    for i in 1..=all.extent() {
        let sub = all.find_key(i);
        if !sub.location().is_identity() {
            return Ok(true);
        }
        let Some(t) = sub.tshape() else { continue };
        if t.face_data().is_some_and(|f| !f.location.is_identity())
            || t.edge_data().is_some_and(|e| {
                e.curves.iter().any(|c| matches!(c, CurveRepresentation::Curve3D { g, .. } if !g.location.is_identity()))
            })
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Geometry already placed, by its address and the placement.
type Placed<G> = HashMap<usize, Vec<(Location, G)>>;

#[derive(Default)]
struct Copying {
    copies: IndexedDataMapOfShape<Shape>,
    surfaces: Placed<HSurface>,
    curves: Placed<HCurve>,
    /// The placements each surface has as the surface of a face.
    of_a_face: Placed<HSurface>,
}

fn rigid(at: &Location) -> Result<()> {
    let t = at.transformation();
    // BRepTools_PurgeLocations' test: such a placement changes the parameters of the curves too
    if t.is_negative() || (t.scale_factor().abs() - 1.0).abs() > 1e-14 {
        return Err(Error::NotImplemented("a mirrored or scaled placement"));
    }
    Ok(())
}

fn placed<G: Clone>(
    known: &mut Placed<Arc<G>>,
    g: &Arc<G>,
    at: &Location,
    place: impl FnOnce(&G) -> Result<G>,
) -> Result<Arc<G>> {
    if at.is_identity() {
        return Ok(g.clone());
    }
    let list = known.entry(Arc::as_ptr(g) as usize).or_default();
    if let Some((_, done)) = list.iter().find(|(l, _)| l == at) {
        return Ok(done.clone());
    }
    rigid(at)?;
    let new = Arc::new(place(g)?);
    list.push((at.clone(), new.clone()));
    Ok(new)
}

impl Copying {
    fn surface(&mut self, s: &HSurface, at: &Location) -> Result<HSurface> {
        placed(&mut self.surfaces, s, at, |s| Ok(s.transformed(at.transformation())?))
    }

    fn curve(&mut self, c: &HCurve, at: &Location) -> Result<HCurve> {
        placed(&mut self.curves, c, at, |c| Ok(c.transformed(at.transformation())?))
    }

    /// Whether a record on this surface belongs to another placement of the same body: the surface
    /// is a face's, but not where this record puts it.
    fn elsewhere(&self, s: &HSurface, at: &Location) -> bool {
        self.of_a_face.get(&(Arc::as_ptr(s) as usize)).is_some_and(|l| l.iter().all(|(p, _)| p != at))
    }

    fn copy(&mut self, s: &Shape, parent: &Location) -> Result<Shape> {
        let at = parent.multiplied(s.location());
        let key = forward(&s.located(at.clone()));
        if let Some(done) = self.copies.seek(&key) {
            return Ok(done.oriented(s.orientation()));
        }
        let old = s.tshape().ok_or(Error::NullObject("Unplaced: a shape without a body"))?;
        let body = old.empty_copy();
        if let Some(mut v) = body.vertex_data_mut() {
            v.pnt = v.pnt.transformed(at.transformation());
            let mut points = Vec::new();
            for p in std::mem::take(&mut v.points) {
                points.extend(self.point(p, &at)?);
            }
            v.points = points;
        }
        if let Some(mut e) = body.edge_data_mut() {
            let mut curves = Vec::new();
            for c in std::mem::take(&mut e.curves) {
                curves.extend(self.record(c, &at)?);
            }
            e.curves = curves;
        }
        if let Some(mut f) = body.face_data_mut() {
            if let Some(surface) = f.surface.clone() {
                f.surface = Some(self.surface(&surface, &at.multiplied(&f.location))?);
            }
            f.location = Location::default();
            f.natural_restriction = old.face_data().is_some_and(|f| f.natural_restriction);
        }
        let new = Shape::from_tshape(body);
        let mut children = Children::new(s, false, false);
        while children.more() {
            let child = self.copy(children.value(), &at)?;
            Builder.add(&new, &child)?;
            children.next();
        }
        new.set_closed(s.closed());
        new.set_infinite(s.infinite());
        new.set_convex(s.convex());
        new.set_orientable(s.orientable());
        new.set_checked(s.checked());
        self.copies.add(&key, new.clone());
        Ok(new.oriented(s.orientation()))
    }

    /// A curve record of an edge that stands at `edge`; `None` when it is about a face that
    /// another placement of the same edge lies on.
    fn record(&mut self, c: CurveRepresentation, edge: &Location) -> Result<Option<CurveRepresentation>> {
        let mut c = c;
        match &mut c {
            CurveRepresentation::Curve3D { g, curve } => {
                if let Some(old) = curve.take() {
                    *curve = Some(self.curve(&old, &edge.multiplied(&g.location))?);
                }
                g.location = Location::default();
            }
            CurveRepresentation::CurveOnSurface { g, surface, .. }
            | CurveRepresentation::CurveOnClosedSurface { g, surface, .. } => {
                let at = edge.multiplied(&g.location);
                if let Some(old) = surface.take() {
                    if self.elsewhere(&old, &at) {
                        return Ok(None);
                    }
                    *surface = Some(self.surface(&old, &at)?);
                }
                g.location = Location::default();
            }
            CurveRepresentation::CurveOn2Surfaces { location, surface, surface2, location2, .. } => {
                for (s, l) in [(surface, location), (surface2, location2)] {
                    let at = edge.multiplied(l);
                    if let Some(old) = s.take() {
                        if self.elsewhere(&old, &at) {
                            return Ok(None);
                        }
                        *s = Some(self.surface(&old, &at)?);
                    }
                    *l = Location::default();
                }
            }
        }
        Ok(Some(c))
    }

    /// A parameter record of a vertex that stands at `vertex`, as [`Copying::record`].
    fn point(&mut self, p: PointRepresentation, vertex: &Location) -> Result<Option<PointRepresentation>> {
        let mut p = p;
        match &mut p {
            PointRepresentation::OnCurve { curve, location, .. } => {
                if let Some(old) = curve.take() {
                    *curve = Some(self.curve(&old, &vertex.multiplied(location))?);
                }
                *location = Location::default();
            }
            PointRepresentation::OnCurveOnSurface { surface, location, .. }
            | PointRepresentation::OnSurface { surface, location, .. } => {
                let at = vertex.multiplied(location);
                if let Some(old) = surface.take() {
                    if self.elsewhere(&old, &at) {
                        return Ok(None);
                    }
                    *surface = Some(self.surface(&old, &at)?);
                }
                *location = Location::default();
            }
        }
        Ok(Some(p))
    }
}
