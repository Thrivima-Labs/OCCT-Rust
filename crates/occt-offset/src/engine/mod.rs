//! The general engine of `BRepOffset_MakeOffset` (OCCT 8.0.2), classic path with the arc join:
//! `BuildOffsetByArc` (parallel faces, tubes on the edges the offset opens, spheres where three or
//! more tubes meet) → `Intersection3D` (`CompletInt` in the complete mode, `ConnexIntByArc`
//! otherwise) → `Intersection2D` → `MakeLoops` → `MakeFaces` → `MakeMissingWalls` (thickening) →
//! `MakeShells` (`BRepTools_Quilt`) → `SelectShells` → `MakeSolid`.
//!
//! With caps (`MakeThickSolid`'s closing faces, `with_closing_faces`) the caps are taken out of
//! the shape (`RemoveCorks`), the offset faces along them are extended to them (`ToContext`), cut
//! against them (`ContextIntByArc`), the caps are rebuilt on the offsets' traces
//! (`BuildOnContext`), and `make_thick_solid` glues the shape and the reversed offset into the
//! thick solid.
//!
//! It takes no shape-specific short cut: every face, edge and vertex goes through the same steps
//! as in OCCT. What it does not port yet (the intersection join's `BuildOffsetByInter` with caps,
//! `ContextIntByInt`, free-edge tubes, `RemoveInternalEdges`, `CorrectConicalFaces`,
//! `UpdateTolerance`) is refused with `NotImplemented` or left out rather than approximated.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

pub mod context;
pub mod extent;
pub mod inter2d;
pub mod inter2d_join;
pub mod inter3d;
pub mod inter_join;
pub mod loops;
pub mod tool;

use std::collections::{HashMap, HashSet};

use occt_bop::ShapeKey;
use occt_brepadaptor::brep::BRepAdaptorCurve;
use occt_brepbuilder2::brep_lib::curves::build_curves3d;
use occt_geom::{CurveType, GeomCurve};
use occt_gp::{precision, Pnt};
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{top_exp, Builder, Edge, Face, Orientation, Shape, ShapeEnum, Vertex, Wire};

use crate::analyse::Analyse;
use crate::enums::{JoinType, OffsetStatus, TypeOfConcavity};
use crate::error::{Error, Result};
use crate::offset::{CreatedMap, Offset};
use crate::shape_maps::{AsDes, Image};

use inter2d::VertexChains;
use inter3d::{explore, Inter3dEngine};
use loops::MakeLoopsEngine;
use tool::Side;

/// Port of the classic `BRepOffset_MakeOffset` (mode Skin).
pub struct OffsetEngine {
    shape: Shape,
    /// `myFaces`: the caps, oriented as in the shape once `RemoveCorks` has run.
    faces: Vec<Shape>,
    offset: f64,
    tol: f64,
    inter: bool,
    join: JoinType,
    thickening: bool,

    face_comp: Shape,
    analyse: Analyse,
    as_des: AsDes,
    init_offset_face: Image,
    init_offset_edge: Image,
    image_offset: Image,
    image_vv: Image,
    walls: Vec<Shape>,
    offset_shape: Shape,
    edge_int_edges: HashMap<ShapeKey, Vec<Shape>>,
}

impl OffsetEngine {
    /// `BRepOffset_MakeOffset(S, Offset, Tol, Skin, Inter, SelfInter=false, Join, Thickening)`.
    pub fn new(
        shape: &Shape,
        offset: f64,
        tol: f64,
        inter: bool,
        join: JoinType,
        thickening: bool,
    ) -> Self {
        Self {
            shape: shape.clone(),
            faces: Vec::new(),
            offset,
            tol,
            inter,
            join,
            thickening,
            face_comp: Shape::default(),
            analyse: Analyse::new(),
            as_des: AsDes::new(),
            init_offset_face: Image::new(),
            init_offset_edge: Image::new(),
            image_offset: Image::new(),
            image_vv: Image::new(),
            walls: Vec::new(),
            offset_shape: Shape::default(),
            edge_int_edges: HashMap::new(),
        }
    }

    /// `AddFace` for each face: the closing faces (caps) of `MakeThickSolid`, faces of the shape
    /// that the thick solid leaves open.
    pub fn with_closing_faces(mut self, faces: Vec<Face>) -> Self {
        for f in faces {
            if !self.faces.iter().any(|x| x.is_same(f.as_shape())) {
                self.faces.push(f.as_shape().clone());
            }
        }
        self
    }

    /// `MakeThickSolid`: the offset shape (`perform`) and, with caps, the solid bounded by the
    /// shape's faces other than the caps and the reversed offset faces (the caps rebuilt on the
    /// offsets' traces among them), glued by `BRepTools_Quilt`; refused when it has fewer faces
    /// than the shape. Reversed when the offset goes outwards.
    pub fn make_thick_solid(&mut self) -> Result<Shape> {
        self.perform()?;
        if !self.faces.is_empty() {
            let bb = Builder;
            let res = bb.make_solid();
            let mut nb_f = self.faces.len();
            let mut glue = occt_sewing::quilt::Quilt::new();
            for f in explore(&self.shape, ShapeEnum::Face) {
                nb_f += 1;
                glue.add(&f)?;
            }
            let mut ya_result = false;
            if !self.offset_shape.is_null() {
                for f in explore(&self.offset_shape, ShapeEnum::Face) {
                    ya_result = true;
                    glue.add(&f.reversed())?;
                }
            }
            if !ya_result {
                return Err(Error::NotDone(
                    "BRepOffset_MakeOffset::MakeThickSolid: the offset has no face",
                ));
            }
            let shells = glue.shells()?;
            for sh in explore(&shells, ShapeEnum::Shell) {
                bb.add(res.as_shape(), &sh)?;
            }
            res.as_shape().set_closed(true);
            self.offset_shape = res.as_shape().clone();
            // the thick solid has more faces than the initial solid
            let nb_of = explore(&self.offset_shape, ShapeEnum::Face).len();
            if nb_of < nb_f {
                return Err(Error::NotDone(
                    "BRepOffset_MakeOffset::MakeThickSolid: fewer faces than the shape",
                ));
            }
            if nb_of == nb_f {
                self.offset = 0.0;
            }
        }
        if self.offset > 0.0 {
            self.offset_shape = self.offset_shape.reversed();
        }
        Ok(self.offset_shape.clone())
    }

    /// The result (`BRepOffset_MakeOffset::Shape`).
    pub fn result(&self) -> &Shape {
        &self.offset_shape
    }

    /// `MakeOffsetShape`.
    pub fn perform(&mut self) -> Result<Shape> {
        if self.offset.abs() <= precision::confusion() {
            return Err(Error::Other("BRepOffset_NullOffset".into()));
        }
        let is_planar = match self.join {
            JoinType::Arc => false,
            JoinType::Intersection => {
                let planar = inter_join::is_planar(&self.shape)?;
                if !self.faces.is_empty() {
                    return Err(Error::NotImplemented(
                        "BRepOffset_Inter3d::ContextIntByInt (caps with the intersection join)",
                    ));
                }
                if self.inter {
                    return Err(Error::NotImplemented(if planar {
                        "BRepOffset_MakeOffset::BuildSplitsOfExtendedFaces"
                    } else {
                        "BRepOffset_Tool::CorrectOrientation"
                    }));
                }
                planar
            }
            JoinType::Tangent => {
                return Err(Error::NotImplemented(
                    "BRepOffset_MakeOffset: GeomAbs_Tangent",
                ));
            }
        };
        // SetFaces: each cap is its own offset face
        for f in self.faces.clone() {
            self.init_offset_face.set_root(&f);
            self.init_offset_face.bind(&f, &f)?;
            self.image_offset.set_root(&f);
        }
        // BuildFaceComp
        self.face_comp = self.shape.clone();
        // the shape without its caps
        if !self.faces.is_empty() {
            self.shape = remove_corks(&self.shape, &mut self.faces);
            self.face_comp = self.shape.clone();
        }
        let side = if self.offset < 0.0 {
            Side::Out
        } else {
            Side::In
        };
        // EvalMax
        for v in explore(&self.shape, ShapeEnum::Vertex) {
            self.tol = self
                .tol
                .max(bt::tolerance_vertex(&Vertex::from_shape_unchecked(v)));
        }
        let coeff = (self.tol / (self.offset.abs() * 0.5 + precision::confusion())).min(1.0);
        let tol_angle = 4.0 * coeff.asin();
        self.analyse.perform(&self.face_comp, tol_angle);
        for es in explore(&self.face_comp, ShapeEnum::Edge) {
            let e = Edge::from_shape_unchecked(es);
            if self
                .analyse
                .edge_type(&e)
                .last()
                .is_some_and(|i| i.kind() == TypeOfConcavity::Mixed)
            {
                return Err(Error::Other("BRepOffset_MixedConnectivity".into()));
            }
        }
        if self.join == JoinType::Arc {
            self.build_offset_by_arc()?;
        } else {
            self.build_offset_by_inter(is_planar)?;
        }

        let mut inter = Inter3dEngine::new(side, self.tol);
        self.intersection_3d(&mut inter)?;
        let modif: Vec<Shape> = inter.touched_faces().to_vec();
        if !modif.is_empty() {
            self.intersection_2d(&modif, inter.new_edges())?;
        }
        let mut loops = MakeLoopsEngine;
        // the modified faces other than the caps, then the caps
        let lf: Vec<Shape> = modif.iter().filter(|f| !self.is_cap(f)).cloned().collect();
        loops.build(&lf, &self.as_des, &mut self.image_offset)?;
        let faces = self.faces.clone();
        loops.build_on_context(
            &faces,
            &self.analyse,
            &self.as_des,
            &mut self.image_offset,
            self.offset <= 0.0,
        )?;
        if !modif.is_empty() {
            self.make_faces(&mut loops)?;
        }
        if self.thickening {
            self.make_missing_walls()?;
        }
        self.make_shells()?;
        if self.offset_shape.is_null() {
            return Err(Error::Other("BRepOffset_MakeOffset: no shell".into()));
        }
        self.select_shells();
        self.make_solid()?;
        if self.offset_shape.is_null() {
            // every shell was dropped as open: OCCT's MakeOffset is done with an empty result
            return Err(Error::NotDone(
                "BRepOffset_MakeOffset: every shell of the offset is open",
            ));
        }
        let _ = occt_brepbuilder::brep_lib::update_tolerances(&self.offset_shape, false);
        Ok(self.offset_shape.clone())
    }

    /// One of the caps (`myFaces.Contains`).
    fn is_cap(&self, f: &Shape) -> bool {
        self.faces.iter().any(|c| c.is_same(f))
    }

    fn face_offset_of(&self, _f: &Shape) -> f64 {
        self.offset
    }

    /// `ToContext`: the offset faces along the caps (those of the faces bounded by an edge of a cap,
    /// and the tubes ending at a vertex of one) are extended to the caps (`ExtentFace`), stored in
    /// place of their offsets and taken out of `map_sf`; the offsets of the free edges follow the
    /// edges rebuilt.
    fn offsets_to_context(&mut self, map_sf: &mut HashMap<ShapeKey, Offset>) -> Result<()> {
        let mut created = context::ShapeMap::new();
        let mut mef = context::ShapeMap::new();
        let mut faces_to_build: Vec<Shape> = Vec::new();
        let missing = || Error::Construction("BRepOffset_MakeOffset::ToContext: no offset");
        let side = Side::Out;

        // the edges and faces rebuilt by intersection
        for cf in self.faces.clone() {
            for es in explore(&cf.oriented(Orientation::Forward), ShapeEnum::Edge) {
                if !self.analyse.has_ancestor(&es) {
                    continue;
                }
                for anc in self.analyse.ancestors_of(&es).to_vec() {
                    let of = map_sf.get(&ShapeKey(anc.clone())).ok_or_else(missing)?;
                    mef.bind(&of.generated(&es), cf.clone());
                    if !faces_to_build.iter().any(|x| x.is_same(&anc)) {
                        faces_to_build.push(anc);
                    }
                }
                let (va, vb) = top_exp::vertices(&Edge::from_shape_unchecked(es.clone()), false);
                for v in [va, vb] {
                    if v.is_null() {
                        continue;
                    }
                    for ev in self.analyse.ancestors_of(v.as_shape()).to_vec() {
                        if let Some(of) = map_sf.get(&ShapeKey(ev.clone())) {
                            mef.bind(&of.generated(v.as_shape()), cf.clone());
                            if !faces_to_build.iter().any(|x| x.is_same(&ev)) {
                                faces_to_build.push(ev);
                            }
                        }
                    }
                }
            }
        }

        // reconstruction of the faces
        let rt = if self.offset < 0.0 {
            TypeOfConcavity::Convex
        } else {
            TypeOfConcavity::Concave
        };
        for s in faces_to_build {
            let bof = map_sf.remove(&ShapeKey(s.clone())).ok_or_else(missing)?;
            let f = bof.face().clone();
            let nf = context::extent_face(&f, &mut created, &mut mef, side, self.tol)?;
            let nfs = nf.as_shape().clone();
            self.init_offset_face.bind(&s, &nfs)?;
            self.init_offset_face.set_root(&s);
            self.image_offset.set_root(&nfs);
            if s.shape_type() == ShapeEnum::Face {
                for es in explore(&s.oriented(Orientation::Forward), ShapeEnum::Edge) {
                    let e = Edge::from_shape_unchecked(es.clone());
                    let or = es.orientation();
                    let oe = bof.generated(&es);
                    if oe.is_null() {
                        continue;
                    }
                    let oe = oe.oriented(or);
                    let l = self.analyse.edge_type(&e);
                    if l.first().is_some_and(|i| i.kind() != rt) {
                        if let Some(ne) = created.get(&oe) {
                            let ne = if ne.orientation() == Orientation::Reversed {
                                ne.oriented(or.reverse())
                            } else {
                                ne.oriented(or)
                            };
                            self.as_des.add(&nfs, &ne);
                        } else {
                            self.as_des.add(&nfs, &oe);
                        }
                    }
                }
            } else {
                // a tube
                for es in explore(&nfs.oriented(Orientation::Forward), ShapeEnum::Edge) {
                    self.as_des.add(&nfs, &es);
                }
            }
        }

        // the free borders follow
        let pairs: Vec<(Shape, Shape)> = created
            .iter()
            .map(|(k, v)| (k.clone(), v.clone()))
            .collect();
        for (oe, ne) in pairs {
            if !self.init_offset_edge.is_image(&oe) {
                continue;
            }
            let e = self.init_offset_edge.image_from(&oe)?.clone();
            let or = self
                .init_offset_edge
                .image(&e)
                .first()
                .map_or(Orientation::Forward, |x| x.orientation());
            let ne = if ne.orientation() == Orientation::Reversed {
                ne.oriented(or.reverse())
            } else {
                ne.oriented(or)
            };
            self.init_offset_edge.remove(&oe)?;
            self.init_offset_edge.bind(&e, &ne)?;
        }
        Ok(())
    }

    /// `MakeOffsetFaces`: each face moved along its normal, tangent neighbours sharing the edges and
    /// vertices made first (`ShapeTgt`).
    fn make_offset_faces(&self, map_sf: &mut HashMap<ShapeKey, Offset>) -> Result<()> {
        let offset_outside = self.offset > 0.0;
        let mut shape_tgt: CreatedMap = CreatedMap::new();
        // the faces whose offsets collapse onto a point or a curve come first, so that the faces
        // around them take the edges they collapse to (Offset::init_collapsed); the order is
        // OCCT's otherwise
        let (collapsing, rest): (Vec<Shape>, Vec<Shape>) =
            sort_faces(&self.face_comp).into_iter().partition(|fs| {
                crate::offset::collapses(
                    &Face::from_shape_unchecked(fs.clone()),
                    self.face_offset_of(fs),
                )
            });
        for fs in collapsing.into_iter().chain(rest) {
            let f = Face::from_shape_unchecked(fs.clone());
            let cur = self.face_offset_of(&fs);
            let of =
                Offset::from_face_with_created(&f, cur, &shape_tgt, offset_outside, self.join)?;
            for cur_e in self.analyse.edges_of_face(&f, TypeOfConcavity::Tangential) {
                let k = ShapeKey(cur_e.clone());
                if shape_tgt.contains_key(&k) || self.analyse.has_generated(&cur_e) {
                    continue;
                }
                let ote = of.generated(&cur_e);
                // a degenerated image (an edge shrunk to a cone's apex) is no boundary to share
                if ote.is_null() || bt::degenerated(&Edge::from_shape_unchecked(ote.clone())) {
                    continue;
                }
                shape_tgt.insert(k, ote.clone());
                let (v1, v2) = top_exp::vertices(&Edge::from_shape_unchecked(cur_e.clone()), false);
                let (ov1, ov2) = top_exp::vertices(&Edge::from_shape_unchecked(ote), false);
                for (v, ov) in [(v1, ov1), (v2, ov2)] {
                    if v.is_null() || shape_tgt.contains_key(&ShapeKey(v.as_shape().clone())) {
                        continue;
                    }
                    let le = self
                        .analyse
                        .edges_of_vertex(&v, TypeOfConcavity::Tangential);
                    let la = self.analyse.ancestors_of(v.as_shape());
                    if le.len() == la.len() {
                        shape_tgt.insert(ShapeKey(v.as_shape().clone()), ov.as_shape().clone());
                    }
                }
            }
            map_sf.insert(ShapeKey(fs), of);
        }
        Ok(())
    }

    /// `BuildOffsetByArc`.
    fn build_offset_by_arc(&mut self) -> Result<()> {
        let mut map_sf: HashMap<ShapeKey, Offset> = HashMap::new();
        let mut order: Vec<Shape> = Vec::new();
        self.make_offset_faces(&mut map_sf)?;
        for fs in sort_faces(&self.face_comp) {
            order.push(fs);
        }
        let ot = if self.offset < 0.0 {
            TypeOfConcavity::Concave
        } else {
            TypeOfConcavity::Convex
        };
        let gen = |m: &HashMap<ShapeKey, Offset>, k: &Shape, s: &Shape| -> Shape {
            m.get(&ShapeKey(k.clone()))
                .map(|o| o.generated(s))
                .unwrap_or_default()
        };

        // construction of tubes on edges
        let mut done = HashSet::new();
        for es in explore(&self.face_comp, ShapeEnum::Edge) {
            if !done.insert(ShapeKey(es.clone())) {
                continue;
            }
            let e = Edge::from_shape_unchecked(es.clone());
            let anc = self.analyse.ancestors_of(&es).to_vec();
            if anc.len() == 2 {
                let l = self.analyse.edge_type(&e);
                if l.first().is_some_and(|i| i.kind() == ot) {
                    let cur = self.face_offset_of(&anc[0]);
                    let eon1 = Edge::from_shape_unchecked(gen(&map_sf, &anc[0], &es));
                    let eon2 = Edge::from_shape_unchecked(gen(&map_sf, &anc[anc.len() - 1], &es));
                    let (v1f, v1l) = top_exp::vertices(&e, false);
                    let find_tangent = |v: &Vertex| -> Option<Edge> {
                        for t in self.analyse.tangent_edges(&e, v) {
                            if let Some(o) = map_sf.get(&ShapeKey(t.clone())) {
                                let g = o.generated(v.as_shape());
                                if !g.is_null() {
                                    return Some(Edge::from_shape_unchecked(g));
                                }
                            }
                        }
                        None
                    };
                    let e1f = find_tangent(&v1f);
                    let e1l = find_tangent(&v1l);
                    let of = Offset::from_edge(&e, &eon1, &eon2, cur, e1f.as_ref(), e1l.as_ref())?;
                    map_sf.insert(ShapeKey(es.clone()), of);
                    order.push(es.clone());
                }
            } else {
                // free boundary
                let eon1 = gen(&map_sf, &anc[0], &es);
                self.init_offset_edge.set_root(&es);
                self.init_offset_edge.bind(&es, &eon1)?;
            }
        }

        // construction of spheres on vertices
        done.clear();
        for vs in explore(&self.face_comp, ShapeEnum::Vertex) {
            if !done.insert(ShapeKey(vs.clone())) {
                continue;
            }
            let v = Vertex::from_shape_unchecked(vs.clone());
            let la = self.analyse.ancestors_of(&vs).to_vec();
            let le = self.analyse.edges_of_vertex(&v, ot);
            if le.len() >= 3 && le.len() == la.len() {
                let loe: Vec<Shape> = le.iter().map(|e| gen(&map_sf, e, &vs).reversed()).collect();
                let lla = self.analyse.ancestors_of(&la[0]).to_vec();
                let cur = self.face_offset_of(&lla[0]);
                let of = Offset::from_vertex(&v, &loe, cur)?;
                map_sf.insert(ShapeKey(vs.clone()), of);
                order.push(vs.clone());
            }
            let lbf = self.analyse.edges_of_vertex(&v, TypeOfConcavity::FreeBound);
            if !lbf.is_empty() {
                let mut first = true;
                for e in &le {
                    let g = gen(&map_sf, e, &vs);
                    if first {
                        self.init_offset_edge.set_root(&vs);
                        self.init_offset_edge.bind(&vs, &g)?;
                        first = false;
                    } else {
                        self.init_offset_edge.add(&vs, &g)?;
                    }
                }
            }
        }

        // extension of the offset faces to the caps: the extended faces are stored and taken out
        // of map_sf
        if !self.faces.is_empty() {
            self.offsets_to_context(&mut map_sf)?;
        }

        // the faces are stored in AsDes, with the edges they keep
        let rt = if self.offset < 0.0 {
            TypeOfConcavity::Convex
        } else {
            TypeOfConcavity::Concave
        };
        for si in order {
            let Some(sf) = map_sf.get(&ShapeKey(si.clone())) else {
                continue;
            };
            if matches!(
                sf.status(),
                OffsetStatus::Reversed | OffsetStatus::Degenerated
            ) {
                continue;
            }
            let of = sf.face().as_shape().clone();
            self.init_offset_face.bind(&si, &of)?;
            self.init_offset_face.set_root(&si);
            self.image_offset.set_root(&of);
            if si.shape_type() == ShapeEnum::Face {
                for es in explore(&si.oriented(Orientation::Forward), ShapeEnum::Edge) {
                    let e = Edge::from_shape_unchecked(es.clone());
                    let l = self.analyse.edge_type(&e);
                    if l.first().is_some_and(|i| i.kind() != rt) {
                        let oe = sf.generated(&es);
                        if !oe.is_null() {
                            self.as_des.add(&of, &oe.oriented(es.orientation()));
                        }
                    }
                }
            } else {
                for es in explore(&of.oriented(Orientation::Forward), ShapeEnum::Edge) {
                    self.as_des.add(&of, &es);
                }
            }
        }
        Ok(())
    }

    /// `Intersection3D`.
    fn intersection_3d(&mut self, inter: &mut Inter3dEngine) -> Result<()> {
        // MakeList: the offset faces, the caps left out
        let mut offset_faces = Vec::new();
        for root in self.init_offset_face.roots().to_vec() {
            if !self.is_cap(&root) && self.init_offset_face.has_image(&root) {
                offset_faces.extend(self.init_offset_face.image(&root));
            }
        }
        if !self.faces.is_empty() && self.join == JoinType::Arc {
            let faces = self.faces.clone();
            inter.context_int_by_arc(
                &mut self.as_des,
                &faces,
                self.offset < 0.0,
                &self.analyse,
                &self.init_offset_face,
                &mut self.init_offset_edge,
            )?;
        }
        if self.inter {
            inter.complet_int(&mut self.as_des, &offset_faces, &self.init_offset_face)
        } else {
            let fc = self.face_comp.clone();
            inter.connex_int_by_arc(&mut self.as_des, &fc, &self.analyse, &self.init_offset_face)
        }
    }

    /// `Intersection2D`.
    fn intersection_2d(&mut self, modif: &[Shape], new_edges: &HashSet<ShapeKey>) -> Result<()> {
        let mut dmvv = VertexChains::default();
        for fs in modif {
            let f = Face::from_shape_unchecked(fs.clone());
            inter2d::compute(
                &mut self.as_des,
                &f,
                new_edges,
                self.tol,
                &self.edge_int_edges,
                &mut dmvv,
            )?;
        }
        inter2d::fuse_vertices(&dmvv, &mut self.as_des, &mut self.image_vv)?;
        Ok(())
    }

    /// `MakeFaces`.
    fn make_faces(&mut self, loops: &mut MakeLoopsEngine) -> Result<()> {
        let mut lof = Vec::new();
        for root in self.init_offset_face.roots().to_vec() {
            if let Some(f) = self.init_offset_face.image(&root).first() {
                if !self.image_offset.has_image(f) {
                    lof.push(f.clone());
                }
            }
        }
        loops.build_faces(&lof, &self.as_des, &mut self.image_offset)
    }

    /// `MakeMissingWalls`: the walls between each free boundary of the sheet and its offset.
    fn make_missing_walls(&mut self) -> Result<()> {
        let (contours, map_ef) = fill_contours(&self.face_comp, &self.analyse);
        let bb = Builder;
        for (start_vertex, contour) in contours {
            let (start_vertex, contour) =
                self.start_contour_on_a_wall(start_vertex, contour, &map_ef);
            let mut start_edge: Option<Edge> = None;
            let mut first_step = true;
            let mut prev_edge: Option<Edge> = None;
            let mut prev_vertex = start_vertex.clone();
            let mut skip_until = 0;
            for (idx, an_edge_s) in contour.iter().enumerate() {
                if idx < skip_until {
                    continue;
                }
                let an_edge = Edge::from_shape_unchecked(an_edge_s.clone());
                let face_of_edge = map_ef
                    .get(&ShapeKey(an_edge_s.clone()))
                    .cloned()
                    .unwrap_or_default();
                // edges whose faces' offsets vanished: one wall with the edges around them
                if let Some(last) = self.collapsed_run_end(&contour, idx, &map_ef) {
                    let (pe, pv) = self.merged_wall(
                        &contour[idx..=last],
                        &face_of_edge,
                        &prev_vertex,
                        &start_vertex,
                        first_step,
                        prev_edge.as_ref(),
                        &mut start_edge,
                    )?;
                    prev_edge = Some(pe);
                    prev_vertex = pv;
                    first_step = false;
                    skip_until = last + 1;
                    continue;
                }
                if !self.init_offset_edge.has_image(an_edge_s) {
                    continue;
                }
                let mut loe = Vec::new();
                self.init_offset_edge.last_image(an_edge_s, &mut loe);
                let mut loe2 = Vec::new();
                if let Some(last) = loe.last() {
                    self.image_offset.last_image(last, &mut loe2);
                }
                let Some(oe_s) = loe2.last().cloned() else {
                    continue;
                };
                let mut oe = Edge::from_shape_unchecked(oe_s);
                if bt::degenerated(&oe) {
                    // the edge's face collapsed to a point (init_collapsed): the wall is the
                    // plane through the edge and that point
                    let (pv, _) = top_exp::vertices(&oe, false);
                    let (pe, pvx) = self.wall_to_point(
                        &an_edge,
                        &pv,
                        &face_of_edge,
                        &prev_vertex,
                        &start_vertex,
                        contour.len() == 1,
                        first_step,
                        prev_edge.as_ref(),
                        &mut start_edge,
                    )?;
                    if let Some(pe) = pe {
                        prev_edge = Some(pe);
                    }
                    prev_vertex = pvx;
                    first_step = false;
                    continue;
                }
                let (mut v4, mut v3) = top_exp::vertices(&oe, false);
                let (mut v1, mut v2) = top_exp::vertices(&an_edge, false);
                let (c, _, _af, _al) = bt::curve(&an_edge);
                if v3.is_null() && v4.is_null() {
                    return Err(Error::NotImplemented(
                        "MakeMissingWalls: offset edge without vertices",
                    ));
                }
                if let Some(c) = &c {
                    if !c.is_closed() && !c.is_periodic() {
                        let d = bt::pnt(&v1).square_distance(&bt::pnt(&v2));
                        if d < precision::square_confusion() {
                            continue;
                        }
                    }
                }
                let mut to_reverse = false;
                if !v1.is_same(prev_vertex.as_shape()) {
                    std::mem::swap(&mut v1, &mut v2);
                    std::mem::swap(&mut v3, &mut v4);
                    to_reverse = true;
                }
                oe = Edge::from_shape_unchecked(
                    oe.as_shape()
                        .oriented(tool::reverse_ori(an_edge.orientation())),
                );
                let arc_on_v2 =
                    self.join == JoinType::Arc && self.init_offset_edge.has_image(v2.as_shape());
                let mut e4 = if first_step {
                    let e = make_edge_vv(&v1, &v4)?;
                    start_edge = Some(e.clone());
                    e
                } else {
                    prev_edge
                        .clone()
                        .ok_or(Error::Construction("MakeMissingWalls: no previous edge"))?
                };
                let e3 = if v2.is_same(start_vertex.as_shape()) && !arc_on_v2 {
                    start_edge
                        .clone()
                        .ok_or(Error::Construction("MakeMissingWalls: no start edge"))?
                } else {
                    make_edge_vv(&v2, &v3)?
                };
                e4 = Edge::from_shape_unchecked(e4.as_shape().reversed());

                let w = bb.make_wire();
                if to_reverse {
                    bb.add(w.as_shape(), &an_edge.as_shape().reversed())?;
                    bb.add(w.as_shape(), &e3.as_shape().reversed())?;
                    bb.add(w.as_shape(), &oe.as_shape().reversed())?;
                    bb.add(w.as_shape(), &e4.as_shape().reversed())?;
                } else {
                    bb.add(w.as_shape(), an_edge.as_shape())?;
                    bb.add(w.as_shape(), e3.as_shape())?;
                    bb.add(w.as_shape(), oe.as_shape())?;
                    bb.add(w.as_shape(), e4.as_shape())?;
                }
                build_curves3d(w.as_shape(), self.tol, Continuity::C1, 14, 0)?;
                w.as_shape().set_closed(true);
                let an_fwd =
                    Edge::from_shape_unchecked(an_edge.as_shape().oriented(Orientation::Forward));
                let par_v1 = bt::parameter(&v1, &an_fwd)?;
                let par_v2 = bt::parameter(&v2, &an_fwd)?;
                let new_face =
                    self.wall_face(&an_edge, &oe, &w, &e3, &e4, to_reverse, par_v1, par_v2)?;
                let an_or = orientation_of_edge_in_face(&an_edge, &face_of_edge);
                let or_in_new = orientation_of_edge_in_face(&an_edge, new_face.as_shape());
                let new_face = if or_in_new != tool::reverse_ori(an_or) {
                    new_face.reversed()
                } else {
                    new_face
                };
                self.walls.push(new_face.as_shape().clone());

                if arc_on_v2 {
                    prev_edge = Some(self.arc_wall(
                        &v2,
                        &v3,
                        &e3,
                        to_reverse,
                        &start_vertex,
                        start_edge.as_ref(),
                    )?);
                    prev_vertex = v2.clone();
                } else {
                    prev_edge = Some(e3);
                    prev_vertex = v2.clone();
                }
                first_step = false;
            }
        }
        Ok(())
    }

    /// The offset of a free-boundary edge of the sheet, after the loops (`MakeMissingWalls`).
    fn offset_edge_of(&self, an_edge_s: &Shape) -> Option<Edge> {
        if !self.init_offset_edge.has_image(an_edge_s) {
            return None;
        }
        let mut loe = Vec::new();
        self.init_offset_edge.last_image(an_edge_s, &mut loe);
        let mut loe2 = Vec::new();
        self.image_offset.last_image(loe.last()?, &mut loe2);
        loe2.last().map(|e| Edge::from_shape_unchecked(e.clone()))
    }

    /// Departure: an edge of the free boundary whose face's offset vanished (a bend thickened
    /// past its radius: `BRepOffset_Reversed`) has no offset, and OCCT's `MakeMissingWalls` skips
    /// it, leaving the shell open there. Such edges are given one wall with the edges on either
    /// side of them; for that, a closed contour is started on an edge that has an offset and
    /// follows one that has one, so that no such run is cut by the contour's start. Contours with
    /// every edge offset are left as they are.
    fn start_contour_on_a_wall(
        &self,
        start_vertex: Vertex,
        contour: Vec<Shape>,
        map_ef: &HashMap<ShapeKey, Shape>,
    ) -> (Vertex, Vec<Shape>) {
        let n = contour.len();
        let has: Vec<bool> = contour
            .iter()
            .map(|e| self.wall_offset_of(e, map_ef).is_some() || is_point_edge(e))
            .collect();
        if has.iter().all(|h| *h) {
            return (start_vertex, contour);
        }
        // the vertex each edge starts from, walking the contour
        let mut starts = Vec::with_capacity(n);
        let mut cur = start_vertex.clone();
        for es in &contour {
            starts.push(cur.clone());
            let (a, b) = top_exp::vertices(&Edge::from_shape_unchecked(es.clone()), false);
            cur = if a.is_same(cur.as_shape()) { b } else { a };
        }
        if !cur.is_same(start_vertex.as_shape()) {
            return (start_vertex, contour);
        }
        match (0..n).find(|&r| has[r] && has[(r + n - 1) % n]) {
            Some(r) if r > 0 => {
                let mut c = contour[r..].to_vec();
                c.extend_from_slice(&contour[..r]);
                (starts[r].clone(), c)
            }
            _ => (start_vertex, contour),
        }
    }

    /// When the edge at `idx` has an offset and the next ones have none, the index of the first
    /// edge after them that has one: the run `idx..=last` gets a single wall.
    fn collapsed_run_end(
        &self,
        contour: &[Shape],
        idx: usize,
        map_ef: &HashMap<ShapeKey, Shape>,
    ) -> Option<usize> {
        self.wall_offset_of(&contour[idx], map_ef)?;
        let next = contour.get(idx + 1)?;
        if self.wall_offset_of(next, map_ef).is_some() || is_point_edge(next) {
            return None;
        }
        (idx + 2..contour.len()).find(|&k| self.wall_offset_of(&contour[k], map_ef).is_some())
    }

    /// The offset of a free-boundary edge when its face has an offset face (not one that the
    /// offset turned inside out or shrank to nothing, `BRepOffset_Reversed`/`Degenerated`): the
    /// edges such a face leaves are no boundary of the thickened sheet.
    fn wall_offset_of(&self, es: &Shape, map_ef: &HashMap<ShapeKey, Shape>) -> Option<Edge> {
        let f = map_ef.get(&ShapeKey(es.clone()))?;
        if !self.init_offset_face.has_image(f) {
            return None;
        }
        self.offset_edge_of(es)
    }

    /// One wall over a run of free-boundary edges whose middle edges have no offset: the run,
    /// the side from its last vertex to its offset, the offsets of the run's two end edges
    /// (meeting where Inter3d cut them), and the side back to the run's first vertex. The wall
    /// is planar or not built.
    #[allow(clippy::too_many_arguments)]
    fn merged_wall(
        &mut self,
        run: &[Shape],
        face_of_edge: &Shape,
        prev_vertex: &Vertex,
        start_vertex: &Vertex,
        first_step: bool,
        prev_edge: Option<&Edge>,
        start_edge: &mut Option<Edge>,
    ) -> Result<(Edge, Vertex)> {
        let bb = Builder;
        let not_done = || Error::NotImplemented("MakeMissingWalls: wall over a collapsed face");
        // the run walked from prev_vertex
        let mut walk = Vec::with_capacity(run.len());
        let mut cur = prev_vertex.clone();
        for es in run {
            let e = Edge::from_shape_unchecked(es.clone());
            let (a, b) = top_exp::vertices(&e, false);
            let (from, to) = if a.is_same(cur.as_shape()) {
                (a, b)
            } else if b.is_same(cur.as_shape()) {
                (b, a)
            } else {
                return Err(not_done());
            };
            walk.push((e, from, to.clone()));
            cur = to;
        }
        let ends = |k: usize| -> Result<(Edge, Vertex, Vertex)> {
            let (e, from, _) = &walk[k];
            let oe = self.offset_edge_of(&run[k]).ok_or_else(not_done)?;
            let (v1, _) = top_exp::vertices(e, false);
            let (mut v4, mut v3) = top_exp::vertices(&oe, false);
            if !v1.is_same(from.as_shape()) {
                std::mem::swap(&mut v3, &mut v4);
            }
            Ok((oe, v4, v3))
        };
        let last = run.len() - 1;
        let (oe_first, v4_first, v3_first) = ends(0)?;
        let (oe_last, v4_last, v3_last) = ends(last)?;
        if !v3_first.is_same(v4_last.as_shape()) {
            return Err(not_done());
        }
        let v1 = walk[0].1.clone();
        let v2 = walk[last].2.clone();
        let e4 = if first_step {
            let e = make_edge_vv(&v1, &v4_first)?;
            *start_edge = Some(e.clone());
            e
        } else {
            prev_edge
                .cloned()
                .ok_or(Error::Construction("MakeMissingWalls: no previous edge"))?
        };
        let arc_on_v2 =
            self.join == JoinType::Arc && self.init_offset_edge.has_image(v2.as_shape());
        let e3 = if v2.is_same(start_vertex.as_shape()) && !arc_on_v2 {
            start_edge
                .clone()
                .ok_or(Error::Construction("MakeMissingWalls: no start edge"))?
        } else {
            make_edge_vv(&v2, &v3_last)?
        };
        // each edge oriented to run from `from`
        let along = |e: &Edge, from: &Vertex| -> Shape {
            let (a, _) = top_exp::vertices(e, false);
            e.as_shape().oriented(if a.is_same(from.as_shape()) {
                Orientation::Forward
            } else {
                Orientation::Reversed
            })
        };
        let w = bb.make_wire();
        for (e, from, _) in &walk {
            bb.add(w.as_shape(), &along(e, from))?;
        }
        bb.add(w.as_shape(), &along(&e3, &v2))?;
        bb.add(w.as_shape(), &along(&oe_last, &v3_last))?;
        bb.add(w.as_shape(), &along(&oe_first, &v3_first))?;
        bb.add(w.as_shape(), &along(&e4, &v4_first))?;
        build_curves3d(w.as_shape(), self.tol, Continuity::C1, 14, 0)?;
        w.as_shape().set_closed(true);
        let an_edge = &walk[0].0;
        let new_face = self.wall_face_by_plane(an_edge, &w)?;
        let an_or = orientation_of_edge_in_face(an_edge, face_of_edge);
        let or_in_new = orientation_of_edge_in_face(an_edge, new_face.as_shape());
        let new_face = if or_in_new != tool::reverse_ori(an_or) {
            new_face.reversed()
        } else {
            new_face
        };
        self.walls.push(new_face.as_shape().clone());
        let to_reverse = !top_exp::vertices(&walk[last].0, false)
            .0
            .is_same(walk[last].1.as_shape());
        if arc_on_v2 {
            let pe = self.arc_wall(
                &v2,
                &v3_last,
                &e3,
                to_reverse,
                start_vertex,
                start_edge.as_ref(),
            )?;
            return Ok((pe, v2));
        }
        Ok((e3, v2))
    }

    /// The wall of `MakeMissingWalls` between a free-boundary edge and the point its face
    /// collapsed to (`Offset::init_collapsed`): the plane through the edge and the point, bounded
    /// by the edge alone when it closes on itself and is the whole free boundary (a disk), else by
    /// the edge and its two ends' segments to the point. Departure: OCCT builds this wall between
    /// the edge and the degenerate edge of an offset surface of radius 0, a shell it leaves open.
    #[allow(clippy::too_many_arguments)]
    fn wall_to_point(
        &mut self,
        an_edge: &Edge,
        point: &Vertex,
        face_of_edge: &Shape,
        prev_vertex: &Vertex,
        start_vertex: &Vertex,
        alone: bool,
        first_step: bool,
        prev_edge: Option<&Edge>,
        start_edge: &mut Option<Edge>,
    ) -> Result<(Option<Edge>, Vertex)> {
        let bb = Builder;
        let (mut v1, mut v2) = top_exp::vertices(an_edge, false);
        if !v1.is_same(prev_vertex.as_shape()) {
            std::mem::swap(&mut v1, &mut v2);
        }
        let along = |e: &Edge, from: &Vertex| -> Shape {
            let (a, _) = top_exp::vertices(e, false);
            e.as_shape().oriented(if a.is_same(from.as_shape()) {
                Orientation::Forward
            } else {
                Orientation::Reversed
            })
        };
        let w = bb.make_wire();
        let mut e3 = None;
        if v1.is_same(v2.as_shape()) && alone {
            bb.add(
                w.as_shape(),
                &an_edge.as_shape().oriented(Orientation::Forward),
            )?;
        } else {
            let e4 = if first_step {
                let e = make_edge_vv(&v1, point)?;
                *start_edge = Some(e.clone());
                e
            } else {
                prev_edge
                    .cloned()
                    .ok_or(Error::Construction("MakeMissingWalls: no previous edge"))?
            };
            let e3e = if v2.is_same(start_vertex.as_shape()) {
                start_edge
                    .clone()
                    .ok_or(Error::Construction("MakeMissingWalls: no start edge"))?
            } else {
                make_edge_vv(&v2, point)?
            };
            let (a, _) = top_exp::vertices(an_edge, false);
            bb.add(
                w.as_shape(),
                &an_edge.as_shape().oriented(if a.is_same(v1.as_shape()) {
                    Orientation::Forward
                } else {
                    Orientation::Reversed
                }),
            )?;
            bb.add(w.as_shape(), &along(&e3e, &v2))?;
            bb.add(w.as_shape(), &along(&e4, point))?;
            e3 = Some(e3e);
        }
        build_curves3d(w.as_shape(), self.tol, Continuity::C1, 14, 0)?;
        w.as_shape().set_closed(true);
        let new_face = self.wall_face_by_plane(an_edge, &w)?;
        let an_or = orientation_of_edge_in_face(an_edge, face_of_edge);
        let or_in_new = orientation_of_edge_in_face(an_edge, new_face.as_shape());
        let new_face = if or_in_new != tool::reverse_ori(an_or) {
            new_face.reversed()
        } else {
            new_face
        };
        self.walls.push(new_face.as_shape().clone());
        Ok((e3, v2))
    }

    /// The face of `MakeMissingWalls` on the arc that the arc join puts at the vertex `v2` of the
    /// free boundary, after the wall ending in `e3`; returns the edge the next wall starts on.
    #[allow(clippy::too_many_arguments)]
    fn arc_wall(
        &mut self,
        v2: &Vertex,
        v3: &Vertex,
        e3: &Edge,
        to_reverse: bool,
        start_vertex: &Vertex,
        start_edge: Option<&Edge>,
    ) -> Result<Edge> {
        let bb = Builder;
        let arc_s = self.init_offset_edge.image(v2.as_shape())[0].clone();
        let arc = Edge::from_shape_unchecked(arc_s);
        let (mut arc_v1, mut arc_v2) = top_exp::vertices(&arc, false);
        let mut arc_reverse = false;
        if !arc_v1.is_same(v3.as_shape()) {
            std::mem::swap(&mut arc_v1, &mut arc_v2);
            arc_reverse = true;
        }
        let _ = arc_v1;
        let mut ea1 = e3.as_shape().reversed();
        if to_reverse {
            ea1.reverse();
        }
        let ea2 = if v2.is_same(start_vertex.as_shape()) {
            start_edge
                .cloned()
                .ok_or(Error::Construction("MakeMissingWalls: no start edge"))?
        } else {
            make_edge_vv(v2, &arc_v2)?
        };
        let mut arc_o = arc.as_shape().oriented(if arc_reverse {
            Orientation::Reversed
        } else {
            Orientation::Forward
        });
        if ea1.orientation() == Orientation::Reversed {
            arc_o.reverse();
        }
        let ea2 = ea2
            .as_shape()
            .oriented(tool::reverse_ori(ea1.orientation()));
        let aw = bb.make_wire();
        bb.add(aw.as_shape(), &ea1)?;
        bb.add(aw.as_shape(), &arc_o)?;
        bb.add(aw.as_shape(), &ea2)?;
        build_curves3d(aw.as_shape(), self.tol, Continuity::C1, 14, 0)?;
        aw.as_shape().set_closed(true);
        let (_, af) = occt_brepbuilder2::find_surface::make_face_wire(&aw, true)?;
        let af = af.ok_or(Error::Construction("MakeMissingWalls: arc face"))?;
        occt_brepbuilder::tools::update(af.as_shape());
        self.walls.push(af.as_shape().clone());
        Ok(Edge::from_shape_unchecked(
            ea2.oriented(Orientation::Forward),
        ))
    }

    /// The face of one wall of `MakeMissingWalls`: between two coaxial circles the cylinder, the
    /// plane (an annulus) or the cone through them; otherwise a plane through the wire.
    #[allow(clippy::too_many_arguments)]
    fn wall_face(
        &self,
        an_edge: &Edge,
        oe: &Edge,
        w: &Wire,
        e3: &Edge,
        e4: &Edge,
        to_reverse: bool,
        par_v1: f64,
        par_v2: f64,
    ) -> Result<Face> {
        let ba = BRepAdaptorCurve::new(an_edge)?;
        let bo = BRepAdaptorCurve::new(oe)?;
        let (fpar, lpar) = (ba.first_parameter(), ba.last_parameter());
        let pon_e = ba.d0(fpar)?;
        let pon_oe = bo.d0(fpar)?;
        let offset_dir = occt_gp::Vec3::from_points(&pon_e, &pon_oe);
        let offset_val = self.offset.abs();
        if ba.get_type() == CurveType::Circle && bo.get_type() == CurveType::Circle {
            let circ = ba.circle()?;
            let circ_oe = bo.circle()?;
            let axis_line = occt_gp::Lin::new(*circ.axis());
            let mut axis_dir = *circ.axis().direction();
            if circ
                .axis()
                .is_parallel(circ_oe.axis(), precision::confusion())
                && axis_line.contains(circ_oe.location(), precision::confusion())
            {
                let surf: occt_geom::HSurface =
                    if (circ.radius() - circ_oe.radius()).abs() <= precision::confusion() {
                        // a cylinder
                        std::sync::Arc::new(occt_geom::Surface::Cylinder(
                            occt_geom::CylindricalSurface::new(
                                occt_gp::Ax3::from_ax2(circ.position()),
                                circ.radius(),
                            )?,
                        ))
                    } else if circ.location().distance(circ_oe.location()) <= precision::confusion()
                    {
                        // a plane: the annulus between the circles, when the edge is a whole circle
                        if ba.d0(lpar)?.distance(&pon_e) > precision::p_confusion() {
                            return self.wall_face_by_plane(an_edge, w);
                        }
                        let (e1, e2) = if circ.radius() > circ_oe.radius() {
                            (an_edge.clone(), oe.clone())
                        } else {
                            (oe.clone(), an_edge.clone())
                        };
                        let bb = Builder;
                        let pl: occt_geom::HSurface = std::sync::Arc::new(
                            occt_geom::Surface::Plane(occt_geom::Plane::new(occt_gp::Ax3::new(
                                *circ.location(),
                                axis_dir,
                                *circ.position().x_direction(),
                            )?)),
                        );
                        let mut wires = Vec::new();
                        for (i, e) in [e1, e2].into_iter().enumerate() {
                            let mut wire = bb.make_wire();
                            bb.add(wire.as_shape(), e.as_shape())?;
                            let f = bb.make_face(Some(pl.clone()), precision::confusion());
                            bb.add(f.as_shape(), wire.as_shape())?;
                            let is_hole =
                                occt_inttools::FClass2d::new(&f, precision::confusion())?.is_hole();
                            // the outer circle bounds, the inner one is the hole
                            if (is_hole && i == 0) || (!is_hole && i == 1) {
                                wire = bb.make_wire();
                                bb.add(wire.as_shape(), &e.as_shape().reversed())?;
                            }
                            wires.push(wire);
                        }
                        let nf = bb.make_face(Some(pl), precision::confusion());
                        for wire in &wires {
                            bb.add(nf.as_shape(), wire.as_shape())?;
                        }
                        return Ok(nf);
                    } else {
                        // a cone through the two circles, its axis the edge's circle's
                        let d = occt_gp::Vec3::from_points(circ.location(), circ_oe.location());
                        let mut ax3 = occt_gp::Ax3::from_ax2(circ.position());
                        if d.dot(&occt_gp::Vec3::from_dir(&axis_dir)) < 0.0 {
                            ax3.z_reverse();
                            axis_dir = axis_dir.reversed();
                        }
                        let s = d.magnitude();
                        let gen = (s * s + (circ_oe.radius() - circ.radius()).powi(2)).sqrt();
                        let ang = ((circ_oe.radius() - circ.radius()) / gen).asin();
                        std::sync::Arc::new(occt_geom::Surface::Cone(
                            occt_geom::ConicalSurface::new(ax3, ang, circ.radius())?,
                        ))
                    };
                // the edge at v = 0, its offset at v = ±offset, the sides along the generatrices
                let bb = Builder;
                let loc = occt_topo::Location::identity_loc();
                let tol = precision::confusion();
                let line = |p: occt_gp::Pnt2d, d: occt_gp::Dir2d| -> occt_geom::geom2d::HCurve2d {
                    std::sync::Arc::new(occt_geom::geom2d::Curve2d::Line(
                        occt_geom::geom2d::Line2d::new(occt_gp::gp2d::Ax2d::new(p, d)),
                    ))
                };
                let dx = occt_gp::Dir2d::new(1.0, 0.0)?;
                let coeff = if offset_dir.dot(&occt_gp::Vec3::from_dir(&axis_dir)) > 0.0 {
                    1.0
                } else {
                    -1.0
                };
                let dv = occt_gp::Dir2d::new(0.0, coeff)?;
                bb.update_edge_pcurve(
                    an_edge,
                    Some(line(occt_gp::Pnt2d::new(0.0, 0.0), dx)),
                    Some(&surf),
                    &loc,
                    tol,
                )?;
                bb.update_edge_pcurve(
                    oe,
                    Some(line(occt_gp::Pnt2d::new(0.0, offset_val * coeff), dx)),
                    Some(&surf),
                    &loc,
                    tol,
                )?;
                let l2 = line(occt_gp::Pnt2d::new(par_v2, 0.0), dv);
                let l2b = line(occt_gp::Pnt2d::new(par_v1, 0.0), dv);
                let mut wire = w.clone();
                if e3.is_same(e4.as_shape()) {
                    if coeff > 0.0 {
                        bb.update_edge_pcurves(e3, Some(l2), Some(l2b), Some(&surf), &loc, tol)?;
                    } else {
                        bb.update_edge_pcurves(e3, Some(l2b), Some(l2), Some(&surf), &loc, tol)?;
                    }
                    let nw = bb.make_wire();
                    bb.add(
                        nw.as_shape(),
                        &an_edge.as_shape().oriented(Orientation::Reversed),
                    )?;
                    bb.add(nw.as_shape(), e4.as_shape())?;
                    bb.add(nw.as_shape(), &oe.as_shape().oriented(Orientation::Forward))?;
                    bb.add(nw.as_shape(), e3.as_shape())?;
                    nw.as_shape().set_closed(true);
                    wire = nw;
                } else {
                    for (e, l) in [(e3, l2), (e4, l2b)] {
                        bb.same_parameter(e, false)?;
                        bb.same_range(e, false)?;
                        bb.update_edge_pcurve(e, Some(l), Some(&surf), &loc, tol)?;
                        bb.range_on_surface(e, Some(&surf), &loc, 0.0, offset_val)?;
                    }
                }
                let _ = to_reverse;
                let mf = occt_brepbuilder::MakeFace::surface_wire(&surf, &wire, true)?;
                let nf = mf.face_result()?.clone();
                if (fpar - bo.first_parameter()).abs() > precision::confusion()
                    || (lpar - bo.last_parameter()).abs() > precision::confusion()
                {
                    return Err(Error::NotImplemented(
                        "MakeMissingWalls: a circle wall whose edge and offset are parametrized apart",
                    ));
                }
                occt_brepbuilder2::brep_lib::same_parameter_shape(nf.as_shape(), tol, false)?;
                occt_brepbuilder::tools::update(nf.as_shape());
                return Ok(nf);
            }
        }
        match self.wall_face_by_plane(an_edge, w) {
            Err(Error::NotImplemented(_)) => {
                self.thru_sections_wall(an_edge, oe, w, e3, e4, to_reverse, fpar, lpar, &bo)
            }
            r => r,
        }
    }

    /// The wall of `MakeMissingWalls` on no plane: the ruled surface between the edge and its offset
    /// (`GeomFill_Generator`, "extrusion by thrusections"), the edge on its first v-iso, the offset
    /// on its last, the sides on its end u-isos.
    #[allow(clippy::too_many_arguments)]
    fn thru_sections_wall(
        &self,
        an_edge: &Edge,
        oe: &Edge,
        w: &Wire,
        e3: &Edge,
        e4: &Edge,
        to_reverse: bool,
        fpar: f64,
        lpar: f64,
        bo: &BRepAdaptorCurve,
    ) -> Result<Face> {
        use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
        use occt_geom::{GeomSurface, Surface};
        use occt_gp::gp2d::Ax2d;
        use occt_gp::{Dir2d, Pnt2d};
        let bb = Builder;
        let tol = precision::confusion();
        let loc = occt_topo::Location::identity_loc();
        let not_ported = || Error::NotImplemented("MakeMissingWalls: thrusections wall");
        let trimmed = |e: &Edge| -> Result<occt_geom::HCurve> {
            let (c, l, f, la) = bt::curve(e);
            let c = c.ok_or_else(not_ported)?;
            let c = if l.is_identity() {
                c
            } else {
                std::sync::Arc::new(c.transformed(l.transformation())?)
            };
            Ok(std::sync::Arc::new(occt_geom::Curve::Trimmed(
                occt_geom::TrimmedCurve::new(c, f, la, true, true)?,
            )))
        };
        let mut gen = occt_geomfill::profiler::GeomFillGenerator::new();
        gen.add_curve(&trimmed(an_edge)?)?;
        gen.add_curve(&trimmed(oe)?)?;
        gen.perform(precision::p_confusion())?;
        let surf = gen.into_surface().ok_or_else(not_ported)?;
        let surf: occt_geom::HSurface = std::sync::Arc::new(Surface::BSpline(surf));
        let (uf, ul, vf, vl) = surf.bounds();
        let line = |p: Pnt2d, d: Dir2d| -> HCurve2d {
            std::sync::Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(p, d))))
        };
        let dx = Dir2d::new(1.0, 0.0)?;
        let dy = Dir2d::new(0.0, 1.0)?;
        let edge_line = line(Pnt2d::new(0.0, vf), dx);
        let oe_line = line(Pnt2d::new(0.0, vl), dx);
        bb.update_edge_pcurve(an_edge, Some(edge_line.clone()), Some(&surf), &loc, tol)?;
        bb.update_edge_pcurve(oe, Some(oe_line.clone()), Some(&surf), &loc, tol)?;
        let (u_on_v1, u_on_v2) = if to_reverse { (ul, uf) } else { (uf, ul) };
        let l2 = line(Pnt2d::new(u_on_v2, 0.0), dy);
        let l2b = line(Pnt2d::new(u_on_v1, 0.0), dy);
        let iso = |u: f64| -> Result<occt_geom::HCurve> { Ok(std::sync::Arc::new(surf.u_iso(u)?)) };
        if e3.is_same(e4.as_shape()) {
            bb.update_edge_pcurves(e3, Some(l2), Some(l2b), Some(&surf), &loc, tol)?;
            bb.update_edge_curve(e3, Some(iso(uf)?), &loc, tol)?;
            bb.range(e3, vf, vl, false)?;
        } else {
            for (e, l, u) in [(e3, l2, u_on_v2), (e4, l2b, u_on_v1)] {
                bb.same_parameter(e, false)?;
                bb.same_range(e, false)?;
                bb.update_edge_pcurve(e, Some(l), Some(&surf), &loc, tol)?;
                bb.range_on_surface(e, Some(&surf), &loc, vf, vl)?;
                bb.update_edge_curve(e, Some(iso(u)?), &loc, tol)?;
                bb.range(e, vf, vl, true)?;
            }
        }
        let nf = occt_brepbuilder::MakeFace::surface_wire(&surf, w, true)?
            .face_result()?
            .clone();
        if (fpar - bo.first_parameter()).abs() > tol || (lpar - bo.last_parameter()).abs() > tol {
            return Err(not_ported());
        }
        occt_brepbuilder2::brep_lib::same_parameter_shape(nf.as_shape(), tol, false)?;
        occt_brepbuilder::tools::update(nf.as_shape());
        Ok(nf)
    }

    /// The plane of a wall (`BRepLib_FindSurface`, planes only); a wall on no plane is a
    /// `ThruSections` surface, not ported.
    fn wall_face_by_plane(&self, an_edge: &Edge, w: &Wire) -> Result<Face> {
        let tol_e = bt::tolerance_edge(an_edge);
        let fs =
            occt_brepbuilder2::find_surface::FindSurface::new(w.as_shape(), tol_e, true, false)?;
        if fs.found() && fs.tolerance_reached() <= tol_e {
            if let Some(s) = fs.surface() {
                let mf = occt_brepbuilder::MakeFace::surface_wire(s, w, true)?;
                if mf.is_done() {
                    return Ok(mf.face_result()?.clone());
                }
            }
        }
        Err(Error::NotImplemented(
            "MakeMissingWalls: non-planar wall (thrusections)",
        ))
    }

    /// `MakeShells`.
    fn make_shells(&mut self) -> Result<()> {
        let mut lsf = Vec::new();
        for root in self.image_offset.roots().to_vec() {
            let f = if self.thickening {
                root.reversed()
            } else {
                root.clone()
            };
            let mut image = Vec::new();
            self.image_offset.last_image(&f, &mut image);
            lsf.extend(image);
        }
        if self.thickening {
            lsf.extend(explore(&self.shape, ShapeEnum::Face));
            lsf.extend(self.walls.iter().cloned());
        }
        if lsf.is_empty() {
            return Ok(());
        }
        let mut glue = occt_sewing::quilt::Quilt::new();
        for f in &lsf {
            glue.add(f)?;
        }
        self.offset_shape = glue.shells()?;
        for sh in explore(&self.offset_shape, ShapeEnum::Shell) {
            if !sh.closed() && bt::is_closed(&sh) {
                sh.set_closed(true);
            }
        }
        Ok(())
    }

    /// `SelectShells`: without caps, a sheet keeps every shell; a solid, or a shape with caps,
    /// only the shells open along its free edges at most (`BRepOffset_Tool::Deboucle3D`).
    fn select_shells(&mut self) {
        let mut free_edges = HashSet::new();
        for es in explore(&self.face_comp, ShapeEnum::Edge) {
            let e = Edge::from_shape_unchecked(es.clone());
            if self.analyse.ancestors_of(&es).len() < 2
                && self
                    .analyse
                    .edge_type(&e)
                    .first()
                    .is_some_and(|i| i.kind() == TypeOfConcavity::FreeBound)
            {
                free_edges.insert(ShapeKey(es));
            }
        }
        if !free_edges.is_empty() && self.faces.is_empty() {
            return;
        }
        self.offset_shape = deboucle_3d(&self.offset_shape, &free_edges);
    }

    /// `MakeSolid`.
    fn make_solid(&mut self) -> Result<()> {
        if self.offset_shape.is_null() {
            return Ok(());
        }
        let bb = Builder;
        let nc = bb.make_compound();
        let sol = bb.make_solid();
        sol.as_shape().set_closed(true);
        let make_solid = self.shape.shape_type() == ShapeEnum::Solid || self.thickening;
        let mut nb_shell = 0;
        let mut s1 = Shape::default();
        let mut nb_in_sol = 0;
        let mut nb_in_nc = 0;
        for sh in explore(&self.offset_shape, ShapeEnum::Shell) {
            let sh = if self.thickening && self.offset > 0.0 {
                sh.reversed()
            } else {
                sh
            };
            nb_shell += 1;
            if sh.closed() && make_solid {
                bb.add(sol.as_shape(), &sh)?;
                nb_in_sol += 1;
            } else {
                bb.add(nc.as_shape(), &sh)?;
                nb_in_nc += 1;
                if nb_shell == 1 {
                    s1 = sh.clone();
                }
            }
        }
        let sol_null = nb_in_sol == 0;
        let nc_null = nb_in_nc == 0;
        self.offset_shape = if !sol_null && !nc_null {
            bb.add(nc.as_shape(), sol.as_shape())?;
            nc.as_shape().clone()
        } else if sol_null && !nc_null {
            if nb_shell == 1 {
                s1
            } else {
                nc.as_shape().clone()
            }
        } else if !sol_null && nc_null {
            sol.as_shape().clone()
        } else {
            nc.as_shape().clone()
        };
        Ok(())
    }
}

/// `RemoveCorks`: the faces of `s` other than the caps, in a compound; each cap found in `s` is
/// taken out of `faces` and put back at its end with its orientation in `s`
/// (`NCollection_IndexedMap::RemoveKey` moves the last key into the place freed).
fn remove_corks(s: &Shape, faces: &mut Vec<Shape>) -> Shape {
    let bb = Builder;
    let ss = bb.make_compound();
    for cork in explore(s, ShapeEnum::Face) {
        match faces.iter().position(|f| f.is_same(&cork)) {
            None => {
                let _ = bb.add(ss.as_shape(), &cork);
            }
            Some(i) => {
                faces.swap_remove(i);
                faces.push(cork);
            }
        }
    }
    ss.as_shape().clone()
}

/// `BRepLib::SortFaces`: planes, cylinders, cones, spheres, tori, the others.
fn sort_faces(s: &Shape) -> Vec<Shape> {
    use occt_geom::Surface;
    let mut buckets: [Vec<Shape>; 7] = Default::default();
    for fs in explore(s, ShapeEnum::Face) {
        let f = Face::from_shape_unchecked(fs.clone());
        let (srf, _) = bt::surface(&f);
        let idx = match srf.as_deref() {
            None => 6,
            Some(sf) => {
                let mut b = sf;
                while let Surface::RectangularTrimmed(t) = b {
                    b = t.basis_surface();
                }
                match b {
                    Surface::Plane(_) => 0,
                    Surface::Cylinder(_) => 1,
                    Surface::Cone(_) => 2,
                    Surface::Sphere(_) => 3,
                    Surface::Torus(_) => 4,
                    _ => 5,
                }
            }
        };
        buckets[idx].push(fs);
    }
    buckets.into_iter().flatten().collect()
}

/// `BRepLib_MakeEdge(V1, V2)`.
/// An edge whose two ends are one point (skipped by `MakeMissingWalls`).
fn is_point_edge(es: &Shape) -> bool {
    let e = Edge::from_shape_unchecked(es.clone());
    let (v1, v2) = top_exp::vertices(&e, false);
    if v1.is_null() || v2.is_null() {
        return false;
    }
    let (c, _, _, _) = bt::curve(&e);
    c.is_some_and(|c| !c.is_closed() && !c.is_periodic())
        && bt::pnt(&v1).square_distance(&bt::pnt(&v2)) < precision::square_confusion()
}

fn make_edge_vv(v1: &Vertex, v2: &Vertex) -> Result<Edge> {
    Ok(occt_brepbuilder::MakeEdge::from_vertices(v1, v2)?
        .edge()?
        .clone())
}

/// `OrientationOfEdgeInFace`.
fn orientation_of_edge_in_face(e: &Edge, f: &Shape) -> Orientation {
    for es in explore(f, ShapeEnum::Edge) {
        if es.is_same(e.as_shape()) {
            return es.orientation();
        }
    }
    Orientation::Forward
}

/// `FillContours`: the closed chains of free edges of the sheet, each from its start vertex, with
/// the face each edge bounds.
fn fill_contours(
    s: &Shape,
    analyse: &Analyse,
) -> (Vec<(Vertex, Vec<Shape>)>, HashMap<ShapeKey, Shape>) {
    let mut edges: Vec<Shape> = Vec::new();
    let mut map_ef = HashMap::new();
    for fs in explore(s, ShapeEnum::Face) {
        let f = Face::from_shape_unchecked(fs.clone());
        let mut it = occt_topo::topods::Iterator::new(f.as_shape(), true, true);
        while it.more() {
            let w = Wire::from_shape_unchecked(it.value().clone());
            it.next();
            let Ok(mut wexp) = occt_brepadaptor::wire_explorer::WireExplorer::with_face(&w, &f)
            else {
                continue;
            };
            while wexp.more() {
                let e = wexp.current().clone();
                if wexp.next().is_err() {
                    break;
                }
                if bt::degenerated(&e) {
                    continue;
                }
                if analyse
                    .edge_type(&e)
                    .first()
                    .is_some_and(|i| i.kind() == TypeOfConcavity::FreeBound)
                {
                    map_ef.insert(ShapeKey(e.as_shape().clone()), fs.clone());
                    edges.push(e.as_shape().clone());
                }
            }
        }
    }
    let mut contours = Vec::new();
    while !edges.is_empty() {
        let start = Edge::from_shape_unchecked(edges.remove(0));
        let (start_vertex, mut cur) = top_exp::vertices(&start, true);
        let mut contour = vec![start.as_shape().clone()];
        while !cur.is_same(start_vertex.as_shape()) {
            let mut found = None;
            for (i, es) in edges.iter().enumerate() {
                let (v1, v2) = top_exp::vertices(&Edge::from_shape_unchecked(es.clone()), false);
                if v1.is_same(cur.as_shape()) || v2.is_same(cur.as_shape()) {
                    found = Some((i, if v1.is_same(cur.as_shape()) { v2 } else { v1 }));
                    break;
                }
            }
            match found {
                Some((i, next)) => {
                    contour.push(edges.remove(i));
                    cur = next;
                }
                None => break,
            }
        }
        contours.push((start_vertex, contour));
    }
    (contours, map_ef)
}

/// `BRepOffset_Tool::Deboucle3D`: drops the shells left open other than along the boundary.
fn deboucle_3d(s: &Shape, boundary: &HashSet<ShapeKey>) -> Shape {
    match s.shape_type() {
        ShapeEnum::Shell => {
            let mut count: HashMap<ShapeKey, (Shape, usize)> = HashMap::new();
            for fs in explore(s, ShapeEnum::Face) {
                for es in explore(&fs, ShapeEnum::Edge) {
                    let e = count.entry(ShapeKey(es.clone())).or_insert((es.clone(), 0));
                    e.1 += 1;
                }
            }
            for (k, (es, n)) in &count {
                if *n < 2
                    && es.orientation() != Orientation::Internal
                    && !boundary.contains(k)
                    && !bt::degenerated(&Edge::from_shape_unchecked(es.clone()))
                {
                    return Shape::default();
                }
            }
            s.clone()
        }
        ShapeEnum::Compound | ShapeEnum::Solid => {
            let bb = Builder;
            let ss = if s.shape_type() == ShapeEnum::Compound {
                bb.make_compound().as_shape().clone()
            } else {
                bb.make_solid().as_shape().clone()
            };
            let mut nb = 0;
            let mut it = occt_topo::topods::Iterator::new(s, true, true);
            while it.more() {
                let sub = deboucle_3d(it.value(), boundary);
                it.next();
                if !sub.is_null() {
                    let _ = bb.add(&ss, &sub);
                    nb += 1;
                }
            }
            if nb == 0 {
                Shape::default()
            } else {
                ss
            }
        }
        _ => Shape::default(),
    }
}

#[allow(dead_code)]
fn pnt_of(v: &Vertex) -> Pnt {
    bt::pnt(v)
}
