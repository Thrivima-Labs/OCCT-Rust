//! BRepTools_Modifier (BRepTools_Modifier.cxx): rebuilds a shape with the new geometry a [`Modification`]
//! gives, sharing what is not modified. Same traversal order as OCCT (TopExp maps for vertices, edges, faces;
//! the recursive Rebuild over TopoDS_Iterator), so the new shape's sub-shapes and their order are OCCT's.
//!
//! Not ported: the mesh branches (no meshes in occt-topo), progress indicators (never interrupted here), and
//! the mutable-input mode (BRepTools_Modifier(true), used by no API ported here).

use std::sync::Arc;

use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::HCurve;
use occt_gp::{Ax2d, Dir2d, Pnt2d};
use occt_topo::brep::tool as bt;
use occt_topo::brep::Continuity;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{
    Builder, Edge, Explorer, Face, IndexedDataMapOfShape, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape,
    Location, MapOfShape, Orientation, Shape, ShapeEnum, Vertex,
};

use super::modification::{Modification, NewSurface};
use crate::{Error, Result};

struct NewCurveInfo {
    curve: Option<HCurve>,
    loc: Location,
    tol: f64,
}

/// BRepTools_Modifier.
#[derive(Default)]
pub struct Modifier {
    shape: Shape,
    /// myMap: every sub-shape of the input (TopTools_ShapeMapHasher: same TShape and location) to its image.
    map: IndexedDataMapOfShape<Shape>,
    nc_info: IndexedDataMapOfShape<NewCurveInfo>,
    ns_info: IndexedDataMapOfShape<NewSurface>,
    has_new_geom: MapOfShape,
    non_upd_face: MapOfShape,
    done: bool,
}

fn set_shape_flags(inp: &Shape, out: &Shape) {
    out.set_modified(inp.modified());
    out.set_checked(inp.checked());
    out.set_orientable(inp.orientable());
    out.set_closed(inp.closed());
    out.set_infinite(inp.infinite());
    out.set_convex(inp.convex());
}

fn edge(s: &Shape) -> Edge {
    Edge::from_shape_unchecked(s.clone())
}
fn face(s: &Shape) -> Face {
    Face::from_shape_unchecked(s.clone())
}
fn vertex(s: &Shape) -> Vertex {
    Vertex::from_shape_unchecked(s.clone())
}

impl Modifier {
    /// BRepTools_Modifier(S).
    pub fn new(s: &Shape) -> Modifier {
        let mut m = Modifier::default();
        m.init(s);
        m
    }
    /// Init(S).
    pub fn init(&mut self, s: &Shape) {
        self.shape = s.clone();
        self.done = false;
        self.put(s);
    }
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// ModifiedShape(S): Standard_NoSuchObject when S is not a sub-shape of the input.
    pub fn modified_shape(&self, s: &Shape) -> Result<&Shape> {
        self.map.seek(s).ok_or(Error::NoSuchObject("BRepTools_Modifier::ModifiedShape"))
    }

    fn put(&mut self, s: &Shape) {
        if !self.map.contains(s) {
            self.map.add(s, Shape::default());
            let mut it = TIter::new(s, false, true);
            while it.more() {
                let c = it.value().clone();
                self.put(&c);
                it.next();
            }
        }
    }
    fn image(&self, s: &Shape) -> Shape {
        self.map.seek(s).cloned().unwrap_or_default()
    }
    fn set_image(&mut self, s: &Shape, r: Shape) {
        match self.map.change_seek(s) {
            Some(v) => *v = r,
            None => {
                self.map.add(s, r);
            }
        }
    }

    /// Perform(M).
    pub fn perform<M: Modification + ?Sized>(&mut self, m: &M) -> Result<()> {
        if self.shape.is_null() {
            return Err(Error::NullObject("BRepTools_Modifier::Perform"));
        }
        let mut mve = IndexedDataMapOfShapeListOfShape::new();
        let mut mef = IndexedDataMapOfShapeListOfShape::new();
        occt_topo::top_exp::map_shapes_and_ancestors(&self.shape, ShapeEnum::Vertex, ShapeEnum::Edge, &mut mve);
        occt_topo::top_exp::map_shapes_and_ancestors(&self.shape, ShapeEnum::Edge, ShapeEnum::Face, &mut mef);
        self.create_new_vertices(&mve, m)?;
        self.fill_new_curve_info(&mef, m)?;
        self.fill_new_surface_info(m)?;
        self.create_other_vertices(&mve, &mef, m)?;
        let shape = self.shape.clone();
        self.rebuild(&shape, m)?;
        let mut r = self.image(&shape);
        if shape.shape_type() == ShapeEnum::Face && shape.orientation() == Orientation::Reversed {
            r.reverse();
        } else {
            r.set_orientation(shape.orientation());
        }
        self.set_image(&shape, r);
        let b = Builder;
        for ii in 1..=mef.extent() {
            let cur_e = edge(mef.find_key(ii));
            let new_e = edge(&self.image(cur_e.as_shape()));
            if !cur_e.is_same(new_e.as_shape()) {
                let faces = mef.find_from_index(ii);
                let (mut f1, mut f2) = (Shape::default(), Shape::default());
                for f in faces {
                    if !f2.is_null() {
                        break;
                    }
                    if f1.is_null() {
                        f1 = f.clone();
                    } else {
                        f2 = f.clone();
                    }
                }
                if !f2.is_null() {
                    let newf1 = face(&self.image(&f1));
                    let newf2 = face(&self.image(&f2));
                    let cont = m.continuity(&cur_e, &face(&f1), &face(&f2), &new_e, &newf1, &newf2)?;
                    if cont > Continuity::C0 {
                        b.continuity_faces(&new_e, &newf1, &newf2, cont)?;
                    }
                }
            }
        }
        self.done = true;
        Ok(())
    }

    fn create_new_vertices<M: Modification + ?Sized>(&mut self, mve: &IndexedDataMapOfShapeListOfShape, m: &M) -> Result<()> {
        for i in 1..=mve.extent() {
            let v = vertex(mve.find_key(i));
            if let Some((p, tol)) = m.new_point(&v)? {
                let nv = Builder.make_vertex(&p, tol);
                set_shape_flags(v.as_shape(), nv.as_shape());
                self.set_image(v.as_shape(), nv.into_shape());
                self.has_new_geom.add(v.as_shape());
            }
        }
        Ok(())
    }

    fn fill_new_curve_info<M: Modification + ?Sized>(&mut self, mef: &IndexedDataMapOfShapeListOfShape, m: &M) -> Result<()> {
        for i in 1..=mef.extent() {
            let e = edge(mef.find_key(i));
            if let Some((curve, loc, tol)) = m.new_curve(&e)? {
                match self.nc_info.change_seek(e.as_shape()) {
                    Some(v) => *v = NewCurveInfo { curve, loc, tol },
                    None => {
                        self.nc_info.add(e.as_shape(), NewCurveInfo { curve, loc, tol });
                    }
                }
                self.has_new_geom.add(e.as_shape());
            }
        }
        Ok(())
    }

    fn fill_new_surface_info<M: Modification + ?Sized>(&mut self, m: &M) -> Result<()> {
        let mut mf = IndexedMapOfShape::new();
        occt_topo::top_exp::map_shapes(&self.shape, ShapeEnum::Face, &mut mf);
        for i in 1..=mf.extent() {
            let f = face(mf.find_key(i));
            if let Some(ns) = m.new_surface(&f)? {
                match self.ns_info.change_seek(f.as_shape()) {
                    Some(v) => *v = ns,
                    None => {
                        self.ns_info.add(f.as_shape(), ns);
                    }
                }
                self.has_new_geom.add(f.as_shape());
            } else {
                let mut not_rebuilt = true;
                let mut exe = Explorer::find(f.as_shape(), ShapeEnum::Edge);
                'edges: while exe.more() && not_rebuilt {
                    let ee = exe.current().clone();
                    if self.nc_info.contains(&ee) {
                        not_rebuilt = false;
                        break;
                    }
                    let mut exv = Explorer::find(&ee, ShapeEnum::Vertex);
                    while exv.more() && not_rebuilt {
                        if !self.image(exv.current()).is_null() {
                            not_rebuilt = false;
                            break 'edges;
                        }
                        exv.next();
                    }
                    exe.next();
                }
                if not_rebuilt {
                    self.non_upd_face.add(f.as_shape());
                }
            }
        }
        Ok(())
    }

    fn create_other_vertices<M: Modification + ?Sized>(
        &mut self,
        mve: &IndexedDataMapOfShapeListOfShape,
        mef: &IndexedDataMapOfShapeListOfShape,
        m: &M,
    ) -> Result<()> {
        for i in 1..=mve.extent() {
            let v = mve.find_key(i).clone();
            let mut nv = self.image(&v);
            if nv.is_null() {
                let mut to_replace = false;
                for e in mve.find_from_index(i) {
                    if to_replace {
                        break;
                    }
                    if let Some(info) = self.nc_info.seek(e) {
                        if info.curve.is_some() {
                            to_replace = true;
                        }
                    }
                    if !to_replace {
                        let faces = mef.seek(e).expect("edge of the shape");
                        for f in faces {
                            if !self.non_upd_face.contains(f) {
                                let dummy = edge(&e.empty_copied());
                                if m.new_curve2d(&edge(e), &face(f), &dummy, None)?.is_some() {
                                    to_replace = true;
                                    break;
                                }
                            }
                        }
                    }
                }
                nv = if to_replace { v.empty_copied() } else { v.clone() };
                nv.set_orientation(Orientation::Forward);
                self.set_image(&v, nv);
            }
        }
        Ok(())
    }

    /// Rebuild(S, M, theNewGeom): whether S's image differs from S; `new_geom` as OCCT's out argument.
    fn rebuild<M: Modification + ?Sized>(&mut self, s: &Shape, m: &M) -> Result<(bool, bool)> {
        let ts = s.shape_type();
        let mut result = self.image(s);
        if !result.is_null() {
            return Ok((!s.is_same(&result), self.has_new_geom.contains(s)));
        }
        let mut rebuild = false;
        let mut rev_wires = false;
        let mut res_or = Orientation::Forward;
        let b = Builder;
        let mut no_3d_curve = false;
        match ts {
            ShapeEnum::Face => {
                if let Some(ns) = self.ns_info.seek(s) {
                    rebuild = true;
                    rev_wires = ns.rev_wires;
                    let f = b.make_face_loc(ns.surface.clone(), &ns.loc.predivided(s.location()), ns.tol);
                    result = f.into_shape();
                    result.set_location(s.location().clone());
                    if ns.rev_face {
                        res_or = Orientation::Reversed;
                    }
                    b.natural_restriction(&face(&result), bt::natural_restriction(&face(s)))?;
                }
            }
            ShapeEnum::Edge => {
                if let Some(nc) = self.nc_info.seek(s) {
                    rebuild = true;
                    let e = match &nc.curve {
                        None => {
                            let e = b.make_edge_empty();
                            b.degenerated(&e, bt::degenerated(&edge(s)))?;
                            b.update_edge_tol(&e, nc.tol)?;
                            no_3d_curve = true;
                            e
                        }
                        Some(c) => b.make_edge_loc(Some(c.clone()), &nc.loc.predivided(s.location()), nc.tol),
                    };
                    result = e.into_shape();
                    result.set_location(s.location().clone());
                    b.same_parameter(&edge(&result), bt::same_parameter(&edge(s)))?;
                    b.same_range(&edge(&result), bt::same_range(&edge(s)))?;
                }
            }
            _ => {}
        }
        let newgeom = rebuild;
        let mut new_geom_out = rebuild;
        let children: Vec<Shape> = {
            let mut v = Vec::new();
            let mut it = TIter::new(s, false, true);
            while it.more() {
                v.push(it.value().clone());
                it.next();
            }
            v
        };
        // Rebuild of the children may write this shape's own entry only through `result` below.
        self.set_image(s, result.clone());
        for c in &children {
            let (sub_rebuilt, sub_new_geom) = self.rebuild(c, m)?;
            rebuild = sub_rebuilt || rebuild;
            new_geom_out = new_geom_out || sub_new_geom;
        }
        if new_geom_out {
            self.has_new_geom.add(s);
        }
        if rebuild && !newgeom {
            result = s.empty_copied();
            result.set_orientation(Orientation::Forward);
        }
        if rebuild {
            for c in &children {
                let mut orient = c.orientation();
                let img = self.image(c);
                if rev_wires || img.orientation() == Orientation::Reversed {
                    orient = orient.reverse();
                }
                b.add(&result, &img.oriented(orient))?;
            }
            if ts == ShapeEnum::Face {
                self.rebuild_pcurves(s, &result, m, rev_wires, newgeom, new_geom_out)?;
            } else if ts == ShapeEnum::Edge && !no_3d_curve {
                let e = edge(s);
                let mut edor = e.orientation();
                if edor != Orientation::Reversed {
                    edor = Orientation::Forward;
                }
                let mut ex = Explorer::find(e.oriented(edor).as_shape(), ShapeEnum::Vertex);
                while ex.more() {
                    let v = vertex(ex.current());
                    let (param, tol) = match m.new_parameter(&v, &e)? {
                        Some(pt) => pt,
                        None => (bt::parameter(&v, &e)?, bt::tolerance_vertex(&v)),
                    };
                    let mut vtxrelat = v.orientation();
                    if edor == Orientation::Reversed {
                        vtxrelat = vtxrelat.reverse();
                    }
                    let mut lv = vertex(&self.image(v.as_shape()));
                    lv.set_orientation(vtxrelat);
                    if !lv.is_same(v.as_shape()) {
                        b.update_vertex_on_edge(&lv, param, &edge(&result), tol)?;
                    }
                    ex.next();
                }
            }
            result.set_orientable(s.orientable());
            result.set_closed(s.closed());
            result.set_infinite(s.infinite());
        } else {
            result = s.clone();
        }
        result.set_orientation(res_or);
        set_shape_flags(s, &result);
        self.set_image(s, result);
        Ok((rebuild, new_geom_out))
    }

    /// The pcurve part of Rebuild for a face.
    fn rebuild_pcurves<M: Modification + ?Sized>(
        &mut self,
        s: &Shape,
        result: &Shape,
        m: &M,
        rev_wires: bool,
        newgeom: bool,
        the_new_geom: bool,
    ) -> Result<()> {
        let b = Builder;
        let fc = face(s);
        let mut fcor = fc.orientation();
        if fcor != Orientation::Reversed {
            fcor = Orientation::Forward;
        }
        let mut ex = Explorer::find(fc.oriented(fcor).as_shape(), ShapeEnum::Edge);
        while ex.more() {
            let e = edge(ex.current());
            let new_e = edge(&self.image(ex.current()));
            let nc2d = if the_new_geom { m.new_curve2d(&e, &fc, &new_e, Some(&face(result)))? } else { None };
            if let Some((curve2d, _tol)) = nc2d {
                let mut is_closed = false;
                if bt::is_closed_on_face(&e, &fc) {
                    is_closed = !newgeom || occt_brepbuilder::tools::is_really_closed(&e, &fc);
                    if !is_closed {
                        let resface = match self.map.seek(fc.as_shape()) {
                            Some(r) if !r.is_null() => r.clone(),
                            _ => fc.as_shape().clone(),
                        };
                        let (asurf, aloc) = bt::surface(&face(&resface));
                        let mut expf = Explorer::find(&self.shape, ShapeEnum::Face);
                        while expf.more() && !is_closed {
                            let other = expf.current().clone();
                            expf.next();
                            if other.is_same(fc.as_shape()) {
                                continue;
                            }
                            let resface2 = match self.map.seek(&other) {
                                Some(r) if !r.is_null() => r.clone(),
                                _ => other.clone(),
                            };
                            let (osurf, oloc) = bt::surface(&face(&resface2));
                            let same = match (&asurf, &osurf) {
                                (Some(a), Some(o)) => Arc::ptr_eq(a, o),
                                (None, None) => true,
                                _ => false,
                            };
                            if same && aloc.is_equal(&oloc) {
                                let mut expe = Explorer::find(&other, ShapeEnum::Edge);
                                while expe.more() && !is_closed {
                                    is_closed = e.is_same(expe.current());
                                    expe.next();
                                }
                            }
                        }
                    }
                }
                if is_closed {
                    let mut cur_e = new_e.clone();
                    let mut local = result.clone();
                    local.set_orientation(Orientation::Forward);
                    let cur_f = face(&local);
                    let ox: HCurve2d = Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(Pnt2d::new(0.0, 0.0), Dir2d::DX))));
                    if (!rev_wires && fcor != e.orientation()) || (rev_wires && fcor == e.orientation()) {
                        cur_e.set_orientation(Orientation::Forward);
                        let c1 = bt::curve_on_surface(&cur_e, &cur_f).0.unwrap_or(ox);
                        b.update_edge_pcurves_face(&cur_e, Some(c1), curve2d, &cur_f, 0.0)?;
                    } else {
                        cur_e.set_orientation(Orientation::Reversed);
                        let c1 = bt::curve_on_surface(&cur_e, &cur_f).0.unwrap_or(ox);
                        b.update_edge_pcurves_face(&cur_e, curve2d, Some(c1), &cur_f, 0.0)?;
                    }
                    let (_, f, l, _) = bt::curve_on_surface(&cur_e, &cur_f);
                    b.range(&cur_e, f, l, false)?;
                } else {
                    b.update_edge_pcurve_face(&new_e, curve2d, &face(result), 0.0)?;
                }
                let (c3d, _, _, _) = bt::curve(&new_e);
                if c3d.is_none() {
                    let mut ex2 = Explorer::find(e.as_shape(), ShapeEnum::Vertex);
                    while ex2.more() {
                        let v = vertex(ex2.current());
                        let (param, tol) = match m.new_parameter(&v, &e)? {
                            Some(pt) => pt,
                            None => (bt::parameter(&v, &e)?, bt::tolerance_vertex(&v)),
                        };
                        let mut vtxrelat = v.orientation();
                        if e.orientation() == Orientation::Reversed {
                            vtxrelat = vtxrelat.reverse();
                        }
                        let mut lv = vertex(&self.image(v.as_shape()));
                        lv.set_orientation(vtxrelat);
                        b.update_vertex_on_edge(&lv, param, &edge(&self.image(e.as_shape())), tol)?;
                        ex2.next();
                    }
                }
            }
            ex.next();
        }
        Ok(())
    }
}
