//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFeat/BRepFeat/BRepFeat_MakePrism.{hxx,cxx}`: a prism feature on a
//! shape, by a length, up to a face, from a face to a face, through all, or to the end of the shape.
//!
//! Perform(Length) in OCCT also looks for faces of the basis shape the prism's top lies in (ToFuse, IsInside), but
//! the code that recorded them for gluing is commented out, so that search changes nothing and is not ported.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_bnd::BndBox;
use occt_gp::{precision, Dir, Lin, Vec3};
use occt_topo::{Builder, Explorer, Face, Shape, ShapeEnum};

use crate::brepfeat::{self, parametric_barycenter};
use crate::form::{bind, dir_vec, Form, PerfSelection, StatusError};
use crate::locope::{barycenter_of, sample_edges, CSIntersector, Prism, PrismCurve};
use crate::{Error, Result};

/// BRepFeat_MakePrism
pub struct MakePrism {
    pub form: Form,
    pbase: Shape,
    dir: Dir,
    /// mySlface: the edges of the profile that slide on faces of the basis shape (Add)
    slface: Vec<(Shape, Vec<Shape>)>,
    /// BRepFeat_MakePrism's own myStatusError, which hides BRepFeat_Form's: the statuses Perform(From, Until) sets
    /// land here, and CurrentStatusError (BRepFeat_Form's) does not show them.
    status: StatusError,
}

impl MakePrism {
    /// BRepFeat_MakePrism(Sbase, Pbase, Skface, Direc, Fuse, Modify) = Init(...). `mode` is 0 to cut, 1 to fuse,
    /// 2 for the feature alone.
    pub fn new(sbase: &Shape, pbase: &Shape, skface: Option<&Face>, direc: &Dir, mode: i32, modify: bool) -> MakePrism {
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
        MakePrism { form, pbase: pbase.clone(), dir: *direc, slface: Vec::new(), status: StatusError::Ok }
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
            return Err(Error::Construction("BRepFeat_MakePrism::Add"));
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

    pub fn current_status_error(&self) -> StatusError {
        self.form.current_status_error()
    }

    /// The status BRepFeat_MakePrism keeps for itself (IncTypes, NoIntersectF / U, NullToolF / U).
    pub fn prism_status(&self) -> StatusError {
        self.status
    }

    /// NotDone(), with the status in BRepFeat_MakePrism's own field.
    fn fail(&mut self, status: StatusError) {
        self.form.done = false;
        self.status = status;
    }

    /// Curves(S)
    pub fn curves(&self) -> &[PrismCurve] {
        &self.form.curves
    }

    /// BarycCurve()
    pub fn baryc_curve(&self) -> Option<PrismCurve> {
        self.form.bcurve
    }

    fn vec(&self, k: f64) -> Vec3 {
        dir_vec(&self.dir, k)
    }

    /// The prism's history and curves, then the Boolean way of BRepFeat_Form.
    fn global_with(&mut self, the_prism: &Prism) -> Result<()> {
        self.maj_map(the_prism)?;
        self.form.gshape = the_prism.shape().clone();
        self.form.curves = the_prism.curves()?;
        self.form.bcurve = Some(the_prism.baryc_curve()?);
        self.form.global_perform()
    }

    /// The prism fused with (or cut from) the basis, or alone.
    fn boolean_with(&mut self, tool: &Shape) {
        let f = &mut self.form;
        if f.fuse && !f.just_feat {
            let op = occt_bop::Fuse::new(f.sbase.clone(), tool.clone());
            f.shape = op.shape().clone();
            let s = f.shape.clone();
            f.update_descendants(&op, &s, false);
        } else if !f.fuse {
            let op = occt_bop::Cut::new(f.sbase.clone(), tool.clone());
            f.shape = op.shape().clone();
            let s = f.shape.clone();
            f.update_descendants(&op, &s, false);
        } else {
            f.shape = tool.clone();
        }
        f.done = true;
    }

    /// Perform(Length)
    pub fn perform_length(&mut self, length: f64) -> Result<()> {
        self.form.sfrom = Shape::default();
        self.form.suntil = Shape::default();
        self.form.perf_selection = PerfSelection::NoSelection;
        let the_prism = Prism::new(&self.pbase, &self.vec(length))?;
        self.maj_map(&the_prism)?;
        self.form.gshape = the_prism.shape().clone();
        let g = self.form.gshape.clone();
        self.boolean_with(&g);
        Ok(())
    }

    /// Perform(Until): the prism goes up to the face(s) Until.
    pub fn perform_until(&mut self, until: &Shape) -> Result<()> {
        if until.is_null() || !Explorer::find(until, ShapeEnum::Face).more() {
            return Err(Error::Construction("BRepFeat_MakePrism::Perform(Until)"));
        }
        self.form.perf_selection = PerfSelection::SelectionU;
        self.form.sfrom = Shape::default();
        self.form.suntil = until.clone();
        let trf = self.form.transform_shape_fu(1)?;
        let c = test_curve(&self.pbase, &self.dir)?;
        let sens = sens_of_prism(&c, &self.form.suntil)?;
        let height = self.height_max()?;
        let the_prism = Prism::new(&self.pbase, &self.vec(2.0 * sens as f64 * height))?;
        if !trf {
            return self.global_with(&the_prism);
        }
        self.maj_map(&the_prism)?;
        let mut asi = CSIntersector::new(&self.form.suntil);
        asi.perform(std::slice::from_ref(&c))?;
        if asi.is_done() && asi.nb_points(1) >= 1 {
            let mut or = if self.form.fuse {
                asi.point(1, 1).orientation
            } else {
                asi.point(1, asi.nb_points(1)).orientation
            };
            if sens == -1 {
                or = or.reverse();
            }
            let funtil = asi.point(1, 1).face.clone();
            let b = Builder;
            let comp = b.make_compound();
            if let Some(s) = brepfeat::tool(&self.form.suntil, &funtil, or)? {
                b.add(comp.as_shape(), s.as_shape())?;
            }
            let tr_p = occt_bop::Cut::new(the_prism.shape().clone(), comp.as_shape().clone());
            let trs = tr_p.shape().clone();
            self.form.update_descendants(&tr_p, &trs, false);
            let ex = Explorer::find(&trs, ShapeEnum::Solid);
            if !ex.more() {
                // OCCT takes the current of an exhausted explorer here, a null shape
                return Err(Error::NotDone("BRepFeat_MakePrism::Perform(Until): the prism cut by Until has no solid"));
            }
            let cutsh = ex.current().clone();
            self.boolean_with(&cutsh);
        }
        Ok(())
    }

    /// Perform(From, Until): the prism from face(s) From up to face(s) Until.
    pub fn perform_from_until(&mut self, from: &Shape, until: &Shape) -> Result<()> {
        if from.is_null() || until.is_null() {
            return Err(Error::Construction("BRepFeat_MakePrism::Perform(From, Until)"));
        }
        if let Some(sk) = self.form.skface.clone() {
            if from.is_same(sk.as_shape()) {
                self.form.just_gluer = true;
                self.perform_until(until)?;
                if self.form.just_gluer {
                    return Ok(());
                }
            } else if until.is_same(sk.as_shape()) {
                self.form.just_gluer = true;
                self.perform_until(from)?;
                if self.form.just_gluer {
                    return Ok(());
                }
            }
        }
        self.form.perf_selection = PerfSelection::SelectionFU;
        if !Explorer::find(from, ShapeEnum::Face).more() || !Explorer::find(until, ShapeEnum::Face).more() {
            return Err(Error::Construction("BRepFeat_MakePrism::Perform(From, Until)"));
        }
        self.form.sfrom = from.clone();
        let trff = self.form.transform_shape_fu(0)?;
        self.form.suntil = until.clone();
        let trfu = self.form.transform_shape_fu(1)?;
        if trfu != trff {
            self.fail(StatusError::IncTypes);
            return Ok(());
        }
        let height = self.height_max()?;
        let c = test_curve(&self.pbase, &self.dir)?;
        let (sens, tran) = if from.is_same(until) {
            (1, -1)
        } else {
            let sens = sens_of_prism(&c, &self.form.suntil)?;
            (sens, sens * sens_of_prism(&c, &self.form.sfrom)?)
        };
        let the_prism = if tran < 0 {
            let vtra = self.vec(-3.0 * height * sens as f64 / 2.0);
            Prism::with_translation(&self.pbase, &self.vec(3.0 * sens as f64 * height), &vtra)?
        } else {
            Prism::new(&self.pbase, &self.vec(2.0 * sens as f64 * height))?
        };
        if !trff {
            return self.global_with(&the_prism);
        }
        self.maj_map(&the_prism)?;
        let scur = [c];
        let mut asi1 = CSIntersector::new(&self.form.suntil);
        let mut asi2 = CSIntersector::new(&self.form.sfrom);
        asi1.perform(&scur)?;
        asi2.perform(&scur)?;
        if !(asi1.is_done() && asi1.nb_points(1) >= 1) {
            self.fail(StatusError::NoIntersectU);
            return Ok(());
        }
        let mut or_u = if self.form.fuse {
            asi1.point(1, 1).orientation
        } else {
            asi1.point(1, asi1.nb_points(1)).orientation
        };
        if sens == -1 {
            or_u = or_u.reverse();
        }
        let funtil = asi1.point(1, 1).face.clone();
        let par_u = asi1.point(1, 1).parameter;
        if !(asi2.is_done() && asi2.nb_points(1) >= 1) {
            self.fail(StatusError::NoIntersectF);
            return Ok(());
        }
        let mut or_f = asi2.point(1, 1).orientation;
        if sens == 1 {
            or_f = or_f.reverse();
        }
        let ffrom = asi2.point(1, 1).face.clone();
        let par_f = asi2.point(1, 1).parameter;
        if tran > 0 && par_u.abs() < par_f.abs() {
            std::mem::swap(&mut or_u, &mut or_f);
        }
        let mut tools = Vec::new();
        match brepfeat::tool(&self.form.suntil, &funtil, or_u)? {
            Some(s) => tools.push(s.into_shape()),
            None => {
                self.fail(StatusError::NullToolU);
                return Ok(());
            }
        }
        match brepfeat::tool(&self.form.sfrom, &ffrom, or_f)? {
            Some(s) => tools.push(s.into_shape()),
            None => {
                self.fail(StatusError::NullToolF);
                return Ok(());
            }
        }
        self.cut_tools_then_boolean(&the_prism, tools);
        Ok(())
    }

    /// The prism cut by the From / Until tools, then fused with (or cut from) the basis.
    fn cut_tools_then_boolean(&mut self, the_prism: &Prism, tools: Vec<Shape>) {
        let tr_p = occt_bop::Cut::new_multi(vec![the_prism.shape().clone()], tools);
        let trs = tr_p.shape().clone();
        self.form.update_descendants(&tr_p, &trs, false);
        self.boolean_with(&trs);
    }

    /// PerformUntilEnd(): the prism along the direction to the end of the basis shape.
    pub fn perform_until_end(&mut self) -> Result<()> {
        self.form.perf_selection = PerfSelection::SelectionSh;
        self.form.suntil = Shape::default();
        self.form.sfrom = Shape::default();
        let height = self.height_max()?;
        let the_prism = Prism::new(&self.pbase, &self.vec(2.0 * height))?;
        if !self.form.fuse {
            self.maj_map(&the_prism)?;
            self.form.gshape = the_prism.shape().clone();
            let f = &mut self.form;
            let op = occt_bop::Cut::new(f.sbase.clone(), f.gshape.clone());
            if op.is_done() {
                f.shape = op.shape().clone();
                let s = f.shape.clone();
                f.update_descendants(&op, &s, false);
                f.done = true;
            }
            return Ok(());
        }
        self.global_with(&the_prism)
    }

    /// PerformThruAll(): the prism through the whole basis shape, both ways.
    pub fn perform_thru_all(&mut self) -> Result<()> {
        self.form.suntil = Shape::default();
        self.form.sfrom = Shape::default();
        self.form.perf_selection = if self.form.fuse { PerfSelection::SelectionSh } else { PerfSelection::NoSelection };
        let height = self.height_max()?;
        let the_prism =
            Prism::with_translation(&self.pbase, &self.vec(3.0 * height), &self.vec(-3.0 * height / 2.0))?;
        if !self.form.fuse {
            self.maj_map(&the_prism)?;
            self.form.gshape = the_prism.shape().clone();
            let f = &mut self.form;
            let op = occt_bop::Cut::new(f.sbase.clone(), f.gshape.clone());
            if op.is_done() {
                f.shape = op.shape().clone();
                let s = f.shape.clone();
                f.update_descendants(&op, &s, false);
                f.done = true;
            }
            return Ok(());
        }
        self.global_with(&the_prism)
    }

    /// PerformUntilHeight(Until, Length): the prism a length along the side of Until.
    pub fn perform_until_height(&mut self, until: &Shape, length: f64) -> Result<()> {
        // OCCT runs Perform(Length) for a null Until, Perform(Until) for a zero Length, and then goes on, to throw
        // Standard_ConstructionError (no face in a null Until; a null prism vector).
        if until.is_null() {
            self.perform_length(length)?;
            return Err(Error::Construction("BRepFeat_MakePrism::PerformUntilHeight: null Until"));
        }
        if length == 0.0 {
            self.perform_until(until)?;
            return Err(Error::Construction("BRepSweep_Prism::Constructor"));
        }
        if !Explorer::find(until, ShapeEnum::Face).more() {
            return Err(Error::Construction("BRepFeat_MakePrism::PerformUntilHeight"));
        }
        self.form.perf_selection = PerfSelection::NoSelection;
        self.form.sfrom = Shape::default();
        self.form.suntil = until.clone();
        let trf = self.form.transform_shape_fu(1)?;
        let c = test_curve(&self.pbase, &self.dir)?;
        let sens = sens_of_prism(&c, &self.form.suntil)?;
        let the_prism = Prism::new(&self.pbase, &self.vec(sens as f64 * length))?;
        if !trf {
            return self.global_with(&the_prism);
        }
        self.maj_map(&the_prism)?;
        let mut asi = CSIntersector::new(&self.form.suntil);
        asi.perform(std::slice::from_ref(&c))?;
        if asi.is_done() && asi.nb_points(1) >= 1 {
            let mut or = if self.form.fuse {
                asi.point(1, 1).orientation
            } else {
                asi.point(1, asi.nb_points(1)).orientation
            };
            if sens == -1 {
                or = or.reverse();
            }
            let funtil = asi.point(1, 1).face.clone();
            let b = Builder;
            let comp = b.make_compound();
            if let Some(s) = brepfeat::tool(&self.form.suntil, &funtil, or)? {
                b.add(comp.as_shape(), s.as_shape())?;
            }
            let tr_p = occt_bop::Cut::new(the_prism.shape().clone(), comp.into_shape());
            let trs = tr_p.shape().clone();
            self.form.update_descendants(&tr_p, &trs, false);
            self.boolean_with(&trs);
        }
        Ok(())
    }

    /// MajMap: the first and last wires of the prism and the faces of its profile's edges into myMap.
    fn maj_map(&mut self, the_prism: &Prism) -> Result<()> {
        let f = &mut self.form;
        for (shape, slot_first) in [(the_prism.first_shape(), true), (the_prism.last_shape(), false)] {
            let exp = Explorer::find(shape, ShapeEnum::Wire);
            if exp.more() {
                let w = exp.current().clone();
                let mut faces = Vec::new();
                let mut e = Explorer::find(shape, ShapeEnum::Face);
                while e.more() {
                    faces.push(e.current().clone());
                    e.next();
                }
                bind(&mut f.map, &w, faces);
                if slot_first {
                    f.fshape = w;
                } else {
                    f.lshape = w;
                }
            }
        }
        let mut exp = Explorer::find(&self.pbase, ShapeEnum::Edge);
        while exp.more() {
            let e = exp.current().clone();
            exp.next();
            if f.map.find_index(&e) == 0 {
                f.map.add(&e, the_prism.shapes(&e)?.to_vec());
            }
        }
        Ok(())
    }

    /// HeightMax: twice the spread of the box of the basis, the sketch face and the From / Until shapes (those
    /// with an edge without vertices, an infinite face of revolution, left out).
    fn height_max(&self) -> Result<f64> {
        let f = &self.form;
        let mut bx = BndBox::default();
        let add = |s: &Shape, bx: &mut BndBox| occt_bnd::brep_bnd_lib::add(s, bx, true).map_err(|e| Error::Layer(e.to_string()));
        add(&f.sbase, &mut bx)?;
        if let Some(sk) = &f.skface {
            add(sk.as_shape(), &mut bx)?;
        }
        for s in [&f.sfrom, &f.suntil] {
            if s.is_null() {
                continue;
            }
            let mut fac_revol_infini = false;
            let mut exp = Explorer::find(s, ShapeEnum::Edge);
            while exp.more() {
                if !Explorer::find(exp.current(), ShapeEnum::Vertex).more() {
                    fac_revol_infini = true;
                    break;
                }
                exp.next();
            }
            if !fac_revol_infini {
                add(s, &mut bx)?;
            }
        }
        let (x0, y0, z0, x1, y1, z1) = bx.get().map_err(|_| Error::NotDone("BRepFeat_MakePrism: void box"))?;
        let c = [x0, x1, y0, y1, z0, z1];
        let (mut parmin, mut parmax) = (c[0], c[0]);
        for &v in &c {
            if v > parmax {
                parmax = v;
            }
            if v < parmin {
                parmin = v;
            }
        }
        Ok((2.0 * (parmax - parmin)).abs())
    }
}

/// TestCurve(Base, V): the line along V through the barycenter of the sample points of the profile.
fn test_curve(base: &Shape, v: &Dir) -> Result<PrismCurve> {
    Ok(PrismCurve::infinite(Lin::from_pnt_dir(barycenter_of(&sample_edges(base)?), *v)))
}

/// SensOfPrism(C, Until): -1 when Until lies behind the profile along C, else 1.
fn sens_of_prism(c: &PrismCurve, until: &Shape) -> Result<i32> {
    let mut asi1 = CSIntersector::new(until);
    asi1.perform(std::slice::from_ref(c))?;
    let mut sens = 1;
    if asi1.is_done() && asi1.nb_points(1) >= 1 {
        if asi1.point(1, 1).parameter + precision::confusion() < 0.0
            && asi1.point(1, asi1.nb_points(1)).parameter + precision::confusion() < 0.0
        {
            sens = -1;
        }
    } else if parametric_barycenter(until, c)? < 0.0 {
        sens = -1;
    }
    Ok(sens)
}
