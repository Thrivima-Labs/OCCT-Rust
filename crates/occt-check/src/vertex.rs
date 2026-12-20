//! BRepCheck_Vertex: a vertex against the curves and surfaces it carries parameters on.
//!
//! Port of BRepCheck_Vertex.cxx. In an edge, the vertex point (untransformed, as OCCT reads `TV->Pnt()`) must lie
//! within max(vertex, edge) tolerance of the 3D curve at its stored parameters and at the range end that matches its
//! orientation, and of every pcurve point it has a parameter on. In a face, of the surface points it has UV
//! parameters on. Nothing else: the vertex is not compared with the pcurve ends.

use crate::error::Result;
use crate::result::ResultBase;
use crate::status::{add, Status};
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomCurve, GeomSurface};
use occt_gp::Pnt;
use occt_topo::brep::tool as bt;
use occt_topo::brep::{CurveRepresentation, PointRepresentation};
use occt_topo::topods::Iterator as TIterator;
use occt_topo::{Edge, Explorer, Face, Location, Orientation, Shape, ShapeEnum, Vertex};

/// BRepCheck_Vertex
#[derive(Clone, Debug, Default)]
pub struct VertexCheck {
    pub(crate) base: ResultBase,
}

impl VertexCheck {
    /// BRepCheck_Vertex(V): Init, then Minimum.
    pub fn new(v: &Vertex) -> VertexCheck {
        let mut r = VertexCheck::default();
        r.base.init(v);
        r.minimum();
        r
    }

    pub fn base(&self) -> &ResultBase {
        &self.base
    }

    /// Minimum: NoError.
    pub fn minimum(&mut self) {
        if !self.base.min {
            self.base.own_mut().push(Status::NoError);
            self.base.min = true;
        }
    }

    /// Blind: nothing to do.
    pub fn blind(&mut self) {
        self.base.blind = true;
    }

    /// InContext(S) for an edge or a face.
    pub fn in_context(&mut self, s: &Shape) -> Result<()> {
        if self.base.map.is_bound(s) {
            return Ok(());
        }
        self.base.map.bound(s);
        let me = self.base.shape.clone();
        let mut exp = Explorer::find(s, ShapeEnum::Vertex);
        while exp.more() {
            if exp.current().is_same(&me) {
                break;
            }
            exp.next();
        }
        if !exp.more() {
            add(self.base.map.bound(s), Status::SubshapeNotInShape);
            return Ok(());
        }
        let tv = me.tshape().expect("vertex").vertex_data().expect("BRep_TVertex").clone();
        let prep = tv.pnt;
        let mut lst = std::mem::take(self.base.map.bound(s));
        let r = match s.shape_type() {
            ShapeEnum::Edge => self.in_edge(&Edge::from_shape_unchecked(s.clone()), &me, &tv, prep, &mut lst),
            ShapeEnum::Face => self.in_face(&Face::from_shape_unchecked(s.clone()), &me, &tv, prep, &mut lst),
            _ => Ok(()),
        };
        *self.base.map.bound(s) = lst;
        r
    }

    fn in_edge(
        &self,
        e: &Edge,
        me: &Shape,
        tv: &occt_topo::brep::TVertex,
        prep: Pnt,
        lst: &mut Vec<Status>,
    ) -> Result<()> {
        let mut vfind: Option<Shape> = None;
        let mut multiple = false;
        let mut itv = TIterator::of(&e.oriented(Orientation::Forward));
        while itv.more() {
            let vf = itv.value().clone();
            if vf.is_same(me) {
                match &vfind {
                    None => vfind = Some(vf),
                    Some(vfd) => {
                        let (a, b) = (vfd.orientation(), vf.orientation());
                        if (a == Orientation::Forward && b == Orientation::Reversed)
                            || (a == Orientation::Reversed && b == Orientation::Forward)
                        {
                            multiple = true;
                        }
                        if a != Orientation::Forward
                            && a != Orientation::Reversed
                            && (b == Orientation::Forward || b == Orientation::Reversed)
                        {
                            vfind = Some(vf);
                        }
                    }
                }
            }
            itv.next();
        }
        // VFind.Orientation() of a null shape is TopAbs_FORWARD in OCCT (the default value); the explorer above
        // found the vertex, so VFind is never null here.
        let orv = vfind.as_ref().map_or(Orientation::Forward, |v| v.orientation());

        let mut tol = bt::tolerance_vertex(&Vertex::from_shape_unchecked(me.clone()));
        tol = tol.max(bt::tolerance_edge(e));
        tol *= tol;

        let curves = e.tshape().expect("edge").edge_data().expect("BRep_TEdge").curves.clone();
        let eloc = e.location();
        for cr in &curves {
            let l: Location = eloc.multiplied(cr.location()).predivided(me.location());
            match cr {
                CurveRepresentation::Curve3D { g, curve } => {
                    let Some(c) = curve else { continue };
                    for pr in &tv.points {
                        if pr.is_point_on_curve(Some(c), &l) {
                            let p = c.d0(pr.parameter())?.transformed(l.transformation());
                            if prep.square_distance(&p) > tol {
                                add(lst, Status::InvalidPointOnCurve);
                            }
                        }
                    }
                    if orv == Orientation::Forward || orv == Orientation::Reversed {
                        if orv == Orientation::Forward || multiple {
                            let p = c.d0(g.first)?.transformed(l.transformation());
                            if prep.square_distance(&p) > tol {
                                add(lst, Status::InvalidPointOnCurve);
                            }
                        }
                        if orv == Orientation::Reversed || multiple {
                            let p = c.d0(g.last)?.transformed(l.transformation());
                            if prep.square_distance(&p) > tol {
                                add(lst, Status::InvalidPointOnCurve);
                            }
                        }
                    }
                }
                CurveRepresentation::CurveOnSurface { pcurve, surface, .. }
                | CurveRepresentation::CurveOnClosedSurface { pcurve, surface, .. } => {
                    let pc2 = cr.pcurve2();
                    for pr in &tv.points {
                        if pr.is_point_on_curve_on_surface(Some(pcurve), surface.as_ref(), &l) {
                            let p2d = pcurve.d0(pr.parameter())?;
                            let su = surface.as_ref().expect("BRep_CurveOnSurface without surface");
                            let p = su.d0(p2d.x(), p2d.y())?.transformed(l.transformation());
                            if prep.square_distance(&p) > tol {
                                add(lst, Status::InvalidPointOnCurveOnSurface);
                            }
                        }
                        if let Some(pc2) = pc2 {
                            if pr.is_point_on_curve_on_surface(Some(pc2), surface.as_ref(), &l) {
                                let p2d = pc2.d0(pr.parameter())?;
                                let su = surface.as_ref().expect("BRep_CurveOnSurface without surface");
                                let p = su.d0(p2d.x(), p2d.y())?.transformed(l.transformation());
                                if prep.square_distance(&p) > tol {
                                    add(lst, Status::InvalidPointOnCurveOnSurface);
                                }
                            }
                        }
                    }
                }
                CurveRepresentation::CurveOn2Surfaces { .. } => {}
            }
        }
        if lst.is_empty() {
            lst.push(Status::NoError);
        }
        Ok(())
    }

    fn in_face(
        &self,
        f: &Face,
        me: &Shape,
        tv: &occt_topo::brep::TVertex,
        prep: Pnt,
        lst: &mut Vec<Status>,
    ) -> Result<()> {
        let (su, tfloc) = {
            let fd = f.tshape().expect("face").face_data().expect("BRep_TFace").clone();
            (fd.surface, fd.location)
        };
        let l = f.location().multiplied(&tfloc).predivided(me.location());
        let mut tol = bt::tolerance_vertex(&Vertex::from_shape_unchecked(me.clone()));
        tol = tol.max(bt::tolerance_face(f));
        tol *= tol;
        for pr in &tv.points {
            if pr.is_point_on_surface(su.as_ref(), &l) {
                if let PointRepresentation::OnSurface { parameter, parameter2, .. } = pr {
                    let s = su.as_ref().expect("face surface");
                    let p = s.d0(*parameter, *parameter2)?.transformed(l.transformation());
                    if prep.square_distance(&p) > tol {
                        add(lst, Status::InvalidPointOnSurface);
                    }
                }
            }
        }
        if lst.is_empty() {
            lst.push(Status::NoError);
        }
        Ok(())
    }

    /// Tolerance(): the largest distance from the vertex point to its point representations, times sqrt(1.05)
    /// (at least the vertex tolerance).
    pub fn tolerance(&self) -> Result<f64> {
        let me = &self.base.shape;
        let tv = me.tshape().expect("vertex").vertex_data().expect("BRep_TVertex").clone();
        let prep = tv.pnt;
        let mut tol = bt::tolerance_vertex(&Vertex::from_shape_unchecked(me.clone()));
        tol *= tol;
        let mut controlp = prep;
        for pr in &tv.points {
            match pr {
                PointRepresentation::OnCurve { parameter, curve, .. } => {
                    if let Some(c) = curve {
                        controlp = c.d0(*parameter)?;
                    }
                }
                PointRepresentation::OnCurveOnSurface { parameter, pcurve, surface, .. } => {
                    let puv = pcurve.as_ref().expect("BRep_PointOnCurveOnSurface without pcurve").d0(*parameter)?;
                    controlp = surface.as_ref().expect("BRep_PointOnCurveOnSurface without surface").d0(puv.x(), puv.y())?;
                }
                PointRepresentation::OnSurface { parameter, parameter2, surface, .. } => {
                    controlp = surface.as_ref().expect("BRep_PointOnSurface without surface").d0(*parameter, *parameter2)?;
                }
            }
            controlp = controlp.transformed(pr.location().transformation());
            if prep.square_distance(&controlp) > tol {
                tol = prep.square_distance(&controlp);
            }
        }
        Ok((tol * 1.05).sqrt())
    }
}
