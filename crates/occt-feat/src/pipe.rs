//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFeat/LocOpe/LocOpe_Pipe.{hxx,cxx}` and
//! `ModelingAlgorithms/TKFeat/BRepFeat/BRepFeat_MakePipe.{hxx,cxx}`: a feature swept along a wire (BRepFill_Pipe),
//! fused with or cut from a shape, plainly, up to a face or from a face to a face.
//!
//! LocOpe_Pipe drops the faces the profile's inner edges sweep and merges the plane faces one profile edge sweeps
//! along several spine edges when they lie on one plane. OCCT walks those plane faces in the order of a hash map
//! keyed by TShape address (the first face of a group, the edge order of the merged wire); the port walks them in
//! the order the spine gives them, so a merged face can start its wire at another edge than OCCT's. Where OCCT
//! drops a plane face (the last one of an edge whose faces lie on different planes) the port keeps it.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::sync::Arc;

use occt_geom::{BSplineCurve, GeomCurve, Surface};
use occt_gp::{precision, Pnt};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::map_shapes_and_ancestors;
use occt_topo::{
    Builder, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, Orientation, Shape, ShapeEnum, Vertex, Wire,
};

use crate::form::{bind, Form, PerfSelection};
use crate::locope::{barycenter_of, build_shape, sample_edges, FeatCurve};
use crate::{Error, Result};

/// BRep_Tool::Surface(F) (located), through a Geom_RectangularTrimmedSurface (one level, as OCCT unwraps it).
fn face_basis_surface(f: &Face) -> Result<occt_geom::HSurface> {
    let s = bt::surface_transformed(f)?.ok_or(Error::NotDone("LocOpe_Pipe: a face without surface"))?;
    Ok(match s.as_ref() {
        Surface::RectangularTrimmed(rt) => rt.basis_surface().clone(),
        _ => s.clone(),
    })
}

/// The plane of a face whose surface is a Geom_Plane (see face_basis_surface).
fn face_plane(f: &Face) -> Option<occt_gp::Pln> {
    match face_basis_surface(f).ok()?.as_ref() {
        Surface::Plane(p) => Some(p.pln()),
        _ => None,
    }
}

/// Whether a face's surface (through one Geom_RectangularTrimmedSurface) is a Geom_Plane.
fn on_plane(f: &Face) -> bool {
    face_plane(f).is_some()
}

/// The static Orientation(Sub, S): the orientation of Sub where S holds it (Standard_NoSuchObject when it does not).
fn orientation_in(sub: &Shape, s: &Shape) -> Result<Orientation> {
    let mut exp = Explorer::find(s, sub.shape_type());
    while exp.more() {
        if exp.current().is_same(sub) {
            return Ok(exp.current().orientation());
        }
        exp.next();
    }
    Err(Error::NotDone("LocOpe_Pipe: Orientation: no such sub-shape"))
}

fn edges_of(s: &Shape) -> Vec<Shape> {
    let mut v = Vec::new();
    let mut exp = Explorer::find(s, ShapeEnum::Edge);
    while exp.more() {
        v.push(exp.current().clone());
        exp.next();
    }
    v
}

/// LocOpe_Pipe
pub struct Pipe {
    pipe: occt_brepfill::pipe::Pipe,
    res: Shape,
    /// myMap: each edge of the profile with the faces it sweeps
    map: Vec<(Shape, Vec<Shape>)>,
}

impl Pipe {
    /// LocOpe_Pipe(Spine, Profile)
    pub fn new(spine: &Wire, profile: &Shape) -> Result<Pipe> {
        let pipe = occt_brepfill::pipe::Pipe::new(spine, profile)?;
        let result = pipe.shape().clone();
        let mut ef_map = IndexedDataMapOfShapeListOfShape::new();
        map_shapes_and_ancestors(profile, ShapeEnum::Edge, ShapeEnum::Face, &mut ef_map);
        let mut map: Vec<(Shape, Vec<Shape>)> = Vec::new();
        let mut goodfaces: Vec<Shape> = Vec::new();
        let spine_edges = edges_of(spine.as_shape());
        for i in 1..=ef_map.extent() {
            let edgpr = ef_map.find_key(i).clone();
            map.push((edgpr.clone(), Vec::new()));
            let slot = map.len() - 1;
            if ef_map.find_from_index(i).len() >= 2 {
                continue; // the faces an inner edge of the profile sweeps are not kept
            }
            // the plane faces this edge sweeps
            let mut map_fac: Vec<Shape> = Vec::new();
            let e_pr = Edge::from_shape_unchecked(edgpr.clone());
            for edgsp in &spine_edges {
                let resfac = pipe.face(&Edge::from_shape_unchecked(edgsp.clone()), &e_pr)?;
                if resfac.as_shape().is_null() {
                    continue;
                }
                if on_plane(&resfac) {
                    if !map_fac.iter().any(|f| f.is_same(resfac.as_shape())) {
                        map_fac.push(resfac.as_shape().clone());
                    }
                } else {
                    map[slot].1.push(resfac.as_shape().clone());
                    goodfaces.push(resfac.as_shape().clone());
                }
            }
            if map_fac.len() <= 1 {
                if let Some(f) = map_fac.first() {
                    map[slot].1.push(f.clone());
                    goodfaces.push(f.clone());
                }
                continue;
            }
            // the connected groups of faces on one plane
            while map_fac.len() >= 2 {
                let face_ref = map_fac[0].clone();
                let mut fac_fuse = vec![face_ref.clone()];
                let plref = face_plane(&Face::from_shape_unchecked(face_ref.clone())).expect("a plane face");
                for other in map_fac.iter().skip(1) {
                    let pl = face_plane(&Face::from_shape_unchecked(other.clone())).expect("a plane face");
                    if pl.axis().is_parallel(plref.axis(), precision::angular())
                        && plref.contains(pl.location(), precision::confusion())
                    {
                        fac_fuse.push(other.clone());
                    }
                }
                while fac_fuse.len() >= 2 {
                    let face_ref = fac_fuse[0].clone();
                    let orref = orientation_in(&face_ref, &result)?;
                    let fref = Face::from_shape_unchecked(face_ref.clone());
                    let plref = face_plane(&fref).expect("a plane face");
                    let mut dirref = *plref.axis().direction();
                    if (plref.direct() && orref == Orientation::Reversed)
                        || (!plref.direct() && orref == Orientation::Forward)
                    {
                        dirref = dirref.reversed();
                    }
                    // MapEd: the edges of the merged face, those met twice cancel out
                    let mut map_ed: Vec<Shape> = Vec::new();
                    for e in edges_of(&face_ref.oriented(Orientation::Forward)) {
                        if !map_ed.iter().any(|x| x.is_same(&e)) {
                            map_ed.push(e);
                        }
                    }
                    map_fac.retain(|f| !f.is_same(&face_ref));
                    fac_fuse.remove(0);
                    let mut face_to_fuse = false;
                    loop {
                        let found = fac_fuse
                            .iter()
                            .position(|f| edges_of(f).iter().any(|e| map_ed.iter().any(|x| x.is_same(e))));
                        let Some(pos) = found else { break };
                        face_to_fuse = true;
                        let fac = fac_fuse[pos].clone();
                        let or_fac = orientation_in(&fac, &result)?;
                        let pl = face_plane(&Face::from_shape_unchecked(fac.clone())).expect("a plane face");
                        let mut dirpl = *pl.axis().direction();
                        if (pl.direct() && or_fac == Orientation::Reversed) || (!pl.direct() && or_fac == Orientation::Forward) {
                            dirpl = dirpl.reversed();
                        }
                        // Deliberate departure. OCCT orients the face FORWARD whenever the outward normals of the two
                        // faces agree (always, on one side of one plane) and tests Plref.Direct() where Pl.Direct()
                        // is meant: the edges of a face lying in the pipe the other way round from FaceRef come in
                        // reversed and the merged wire is wrong. The port takes the face the way that puts it in
                        // FaceRef's frame: as FaceRef relative to the pipe, flipped if their outward normals differ.
                        let same = or_fac == orref;
                        let agree = dirpl.dot(&dirref) > 0.0;
                        let orrelat = if same == agree { Orientation::Forward } else { Orientation::Reversed };
                        for e in edges_of(&fac.oriented(orrelat)) {
                            if let Some(k) = map_ed.iter().position(|x| x.is_same(&e)) {
                                map_ed.remove(k);
                            } else {
                                map_ed.push(e);
                            }
                        }
                        map_fac.retain(|f| !f.is_same(&fac));
                        fac_fuse.remove(pos);
                    }
                    if face_to_fuse {
                        let b = Builder;
                        let basis = face_basis_surface(&fref)?;
                        let new_face = b.make_face(Some(basis), bt::tolerance_face(&fref));
                        let new_wire = b.make_wire();
                        for e in &map_ed {
                            b.add(new_wire.as_shape(), e)?;
                        }
                        let wexp = Explorer::find(&face_ref.oriented(Orientation::Forward), ShapeEnum::Wire);
                        let w_or = if wexp.more() { wexp.current().orientation() } else { Orientation::Forward };
                        b.add(new_face.as_shape(), &new_wire.as_shape().oriented(w_or))?;
                        map[slot].1.push(new_face.as_shape().clone());
                        goodfaces.push(new_face.as_shape().clone());
                    }
                }
                if fac_fuse.len() == 1 {
                    let f = fac_fuse[0].clone();
                    map_fac.retain(|x| !x.is_same(&f));
                    map[slot].1.push(f.clone());
                    goodfaces.push(f);
                }
            }
            // Deliberate departure: OCCT leaves the loop with one face still in MapFac when the last group is a
            // single face (the faces of one edge on two planes, as along the two legs of an L), and drops it: the
            // pipe's shell is left open and the feature's Boolean comes out empty. The port keeps it.
            if let Some(f) = map_fac.pop() {
                map[slot].1.push(f.clone());
                goodfaces.push(f);
            }
        }
        for s in [pipe.first_shape(), pipe.last_shape()] {
            let mut exp = Explorer::find(s, ShapeEnum::Face);
            while exp.more() {
                goodfaces.push(exp.current().clone());
                exp.next();
            }
        }
        let res = build_shape(&goodfaces)?;
        Ok(Pipe { pipe, res, map })
    }

    /// Shape()
    pub fn shape(&self) -> &Shape {
        &self.res
    }

    /// FirstShape()
    pub fn first_shape(&self) -> &Shape {
        self.pipe.first_shape()
    }

    /// LastShape()
    pub fn last_shape(&self) -> &Shape {
        self.pipe.last_shape()
    }

    /// Shapes(S): the faces edge S of the profile sweeps, or the edges vertex S sweeps.
    pub fn shapes(&self, s: &Shape) -> Result<Vec<Shape>> {
        let typ = s.shape_type();
        if typ != ShapeEnum::Edge && typ != ShapeEnum::Vertex {
            return Err(Error::Construction("LocOpe_Pipe::Shapes: Standard_DomainError"));
        }
        let mut exp = Explorer::find(self.pipe.profile(), typ);
        let mut found = false;
        while exp.more() {
            if exp.current().is_same(s) {
                found = true;
                break;
            }
            exp.next();
        }
        if !found {
            return Err(Error::NotDone("LocOpe_Pipe::Shapes: Standard_NoSuchObject"));
        }
        if typ == ShapeEnum::Vertex {
            let v = Vertex::from_shape_unchecked(s.clone());
            let mut out = Vec::new();
            for edsp in edges_of(self.pipe.spine().as_shape()) {
                let resed = self.pipe.edge(&Edge::from_shape_unchecked(edsp), &v)?;
                if !resed.as_shape().is_null() {
                    out.push(resed.as_shape().clone());
                }
            }
            return Ok(out);
        }
        Ok(self.map.iter().find(|(k, _)| k.is_same(s)).map(|(_, v)| v.clone()).unwrap_or_default())
    }

    /// The pipe line through a point, its edges as one B-spline curve (the shared part of Curves and BarycCurve).
    /// None, a null curve in OCCT, when no edge of the line converts.
    fn pipe_line_curve(&mut self, p1: &Pnt) -> Result<Option<BSplineCurve>> {
        let w = self.pipe.pipe_line(p1)?;
        let mut max_deg = 0;
        let mut seq: Vec<BSplineCurve> = Vec::new();
        for e in edges_of(w.as_shape()) {
            let (c1, p1, p2) = bt::curve_transformed(&Edge::from_shape_unchecked(e))?;
            let Some(c1) = c1 else { continue };
            let mut c = occt_convert::geom_convert::curve_to_bspline_curve(
                c1.as_ref(),
                occt_convert::ParameterisationType::TgtThetaOver2,
            )?;
            max_deg = max_deg.max(c.degree());
            if p1 != c.first_parameter() || p2 != c.last_parameter() {
                c.segment(p1, p2, precision::p_confusion())?;
            }
            let mut tkn = c.knots().to_vec();
            let n = seq.len() as f64;
            occt_bspl::bsplclib::reparametrize(n, n + 1.0, &mut tkn);
            c.set_knots(&tkn)?;
            seq.push(c);
        }
        if seq.is_empty() {
            return Ok(None);
        }
        let nbcurv = seq.len();
        let (mut nbp, mut nbkn) = (0usize, 0usize);
        for bsp in seq.iter_mut() {
            bsp.increase_degree(max_deg)?;
            nbp += bsp.nb_poles() as usize;
            nbkn += bsp.nb_knots() as usize;
        }
        nbp -= nbcurv - 1;
        nbkn -= nbcurv - 1;
        let mut tpol: Vec<Pnt> = Vec::with_capacity(nbp);
        let mut tkn: Vec<f64> = Vec::with_capacity(nbkn);
        let mut tmu: Vec<i32> = Vec::with_capacity(nbkn);
        for (j, bsp) in seq.iter().enumerate() {
            let skip = usize::from(j > 0);
            tpol.extend_from_slice(&bsp.poles()[skip..]);
            tkn.extend_from_slice(&bsp.knots()[skip..]);
            tmu.extend_from_slice(&bsp.multiplicities()[skip..]);
            *tmu.last_mut().expect("a knot") -= 1;
        }
        *tmu.last_mut().expect("a knot") += 1;
        // OCCT builds the joined curve without weights (Geom_BSplineCurve(Poles, Knots, Mults, Degree))
        Ok(Some(BSplineCurve::new(tpol, tkn, tmu, max_deg, false)?))
    }

    /// Curves(Spt): the pipe line through each point, as one B-spline curve (None where no edge converts).
    pub fn curves(&mut self, spt: &[Pnt]) -> Result<Vec<Option<FeatCurve>>> {
        let mut out = Vec::with_capacity(spt.len());
        for p in spt {
            out.push(self.pipe_line_curve(p)?.map(|c| FeatCurve::BSpline(Arc::new(c))));
        }
        Ok(out)
    }

    /// BarycCurve(): the pipe line through the barycenter of the sample points of the first shape.
    pub fn baryc_curve(&mut self) -> Result<FeatCurve> {
        let bar = barycenter_of(&sample_edges(self.pipe.first_shape())?);
        // OCCT reads seq(1) of an empty sequence when no edge converts: Standard_OutOfRange
        let c = self.pipe_line_curve(&bar)?.ok_or(Error::NotDone("LocOpe_Pipe::BarycCurve: no curve"))?;
        Ok(FeatCurve::BSpline(Arc::new(c)))
    }
}

/// BRepFeat_MakePipe
pub struct MakePipe {
    pub form: Form,
    pbase: Shape,
    spine: Wire,
    slface: Vec<(Shape, Vec<Shape>)>,
}

impl MakePipe {
    /// BRepFeat_MakePipe(Sbase, Pbase, Skface, Spine, Fuse, Modify) = Init(...). `mode` is 0 to cut, 1 to fuse, 2
    /// for the feature alone (which Perform() still fuses, as OCCT does).
    pub fn new(sbase: &Shape, pbase: &Shape, skface: Option<&Face>, spine: &Wire, mode: i32, modify: bool) -> MakePipe {
        let mut form = Form { skface: skface.cloned(), sbase: sbase.clone(), modify, just_gluer: false, ..Form::default() };
        match mode {
            0 => (form.fuse, form.just_feat) = (false, false),
            1 => (form.fuse, form.just_feat) = (true, false),
            2 => (form.fuse, form.just_feat) = (true, true),
            _ => {}
        }
        let mut exp = Explorer::find(sbase, ShapeEnum::Face);
        while exp.more() {
            bind(&mut form.map, exp.current(), vec![exp.current().clone()]);
            exp.next();
        }
        MakePipe { form, pbase: pbase.clone(), spine: spine.clone(), slface: Vec::new() }
    }

    /// Add(E, F): edge E of the profile slides on face F of the basis shape.
    pub fn add(&mut self, e: &Shape, f: &Shape) -> Result<()> {
        let in_shape = |s: &Shape, t: ShapeEnum, x: &Shape| {
            let mut exp = Explorer::find(s, t);
            while exp.more() {
                if exp.current().is_same(x) {
                    return true;
                }
                exp.next();
            }
            false
        };
        if !in_shape(&self.form.sbase, ShapeEnum::Face, f) || !in_shape(&self.pbase, ShapeEnum::Edge, e) {
            return Err(Error::Construction("BRepFeat_MakePipe::Add"));
        }
        let pos = match self.slface.iter().position(|(k, _)| k.is_same(f)) {
            Some(p) => p,
            None => {
                self.slface.push((f.clone(), Vec::new()));
                self.slface.len() - 1
            }
        };
        if !self.slface[pos].1.iter().any(|x| x.is_same(e)) {
            self.slface[pos].1.push(e.clone());
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.form.is_done()
    }

    pub fn shape(&self) -> &Shape {
        self.form.shape()
    }

    /// Curves(S)
    pub fn curves(&self) -> &[FeatCurve] {
        &self.form.curves
    }

    /// BarycCurve()
    pub fn baryc_curve(&self) -> Option<FeatCurve> {
        self.form.bcurve.clone()
    }

    /// MajMap: the first and last wires of the pipe with their faces, and what each edge of the profile sweeps.
    fn maj_map(&mut self, the_pipe: &Pipe) -> Result<()> {
        self.form.maj_map(&self.pbase, the_pipe.first_shape(), the_pipe.last_shape(), |e| the_pipe.shapes(e))
    }

    /// The curves GlobalPerform follows: the pipe lines through the sample points of the first shape. OCCT skips
    /// null curves in the intersections; the port leaves them out.
    fn take_curves(&mut self, the_pipe: &mut Pipe) -> Result<()> {
        self.form.fshape = the_pipe.first_shape().clone();
        let spt = sample_edges(the_pipe.first_shape())?;
        self.form.curves = the_pipe.curves(&spt)?.into_iter().flatten().collect();
        self.form.bcurve = Some(the_pipe.baryc_curve()?);
        Ok(())
    }

    /// Perform(): the pipe, fused with or cut from the basis shape.
    pub fn perform(&mut self) -> Result<()> {
        self.form.sfrom = Shape::default();
        self.form.suntil = Shape::default();
        self.form.perf_selection = PerfSelection::NoSelection;
        let the_pipe = Pipe::new(&self.spine, &self.pbase)?;
        self.maj_map(&the_pipe)?;
        self.form.gshape = the_pipe.shape().clone();
        // myGluedF stays empty (nothing fills it), so OCCT always takes the plain Boolean, Mode 2 included.
        let g = self.form.gshape.clone();
        self.form.boolean_with(&g, false);
        Ok(())
    }

    /// Perform(Until): the pipe, up to the face(s) Until.
    pub fn perform_until(&mut self, until: &Shape) -> Result<()> {
        if until.is_null() || !Explorer::find(until, ShapeEnum::Face).more() {
            return Err(Error::Construction("BRepFeat_MakePipe::Perform(Until)"));
        }
        self.form.perf_selection = PerfSelection::SelectionU;
        self.form.sfrom = Shape::default();
        self.form.suntil = until.clone();
        self.form.transform_shape_fu(1)?;
        let mut the_pipe = Pipe::new(&self.spine, &self.pbase)?;
        self.maj_map(&the_pipe)?;
        self.form.gshape = the_pipe.shape().clone();
        self.take_curves(&mut the_pipe)?;
        self.form.global_perform()
    }

    /// Perform(From, Until): the pipe from the face(s) From up to the face(s) Until.
    pub fn perform_from_until(&mut self, from: &Shape, until: &Shape) -> Result<()> {
        if from.is_null() || until.is_null() {
            return Err(Error::Construction("BRepFeat_MakePipe::Perform(From, Until)"));
        }
        if let Some(sk) = self.form.skface.clone() {
            if from.is_same(sk.as_shape()) {
                return self.perform_until(until);
            } else if until.is_same(sk.as_shape()) {
                return self.perform_until(from);
            }
        }
        self.form.perf_selection = PerfSelection::SelectionFU;
        if !Explorer::find(from, ShapeEnum::Face).more() || !Explorer::find(until, ShapeEnum::Face).more() {
            return Err(Error::Construction("BRepFeat_MakePipe::Perform(From, Until)"));
        }
        self.form.sfrom = from.clone();
        self.form.transform_shape_fu(0)?;
        self.form.suntil = until.clone();
        self.form.transform_shape_fu(1)?;
        let mut the_pipe = Pipe::new(&self.spine, &self.pbase)?;
        self.maj_map(&the_pipe)?;
        self.form.gshape = the_pipe.shape().clone();
        self.take_curves(&mut the_pipe)?;
        self.form.global_perform()
    }
}
