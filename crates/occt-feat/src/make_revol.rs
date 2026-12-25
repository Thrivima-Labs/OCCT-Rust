//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFeat/BRepFeat/BRepFeat_MakeRevol.{hxx,cxx}`: a revolved feature on a
//! shape, by an angle, up to a face, from a face to a face, through all (a full turn), or up to a face within an
//! angle.
//!
//! Perform(Angle) in OCCT also cuts the revolution by the sketch face (VerifGluedFaces) and looks for a face of the
//! basis the revolution's end lies in (ToFuse, IsInside). Both can only clear or leave empty the glued-faces map,
//! which nothing fills, so the result is always the plain Boolean; the port keeps their one visible effect, the
//! curves VerifGluedFaces stores, and skips the work.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::f64::consts::PI;

use occt_gp::{elclib, precision, Ax1};
use occt_topo::{Builder, Explorer, Face, Shape, ShapeEnum};

use crate::brepfeat::{self, parametric_barycenter};
use crate::form::{bind, Form, PerfSelection, StatusError};
use crate::locope::{CSIntersector, FeatCurve, Revol};
use crate::{Error, Result};

/// BRepFeat_MakeRevol
pub struct MakeRevol {
    pub form: Form,
    pbase: Shape,
    axis: Ax1,
    /// mySlface: the edges of the profile that slide on faces of the basis shape (Add)
    slface: Vec<(Shape, Vec<Shape>)>,
    /// BRepFeat_MakeRevol's own myStatusError, which hides BRepFeat_Form's (see MakePrism).
    status: StatusError,
}

impl MakeRevol {
    /// BRepFeat_MakeRevol(Sbase, Pbase, Skface, Axis, Fuse, Modify) = Init(...). `mode` is 0 to cut, 1 to fuse,
    /// 2 for the feature alone.
    pub fn new(sbase: &Shape, pbase: &Shape, skface: Option<&Face>, axis: &Ax1, mode: i32, modify: bool) -> MakeRevol {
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
        MakeRevol { form, pbase: pbase.clone(), axis: *axis, slface: Vec::new(), status: StatusError::Ok }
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
            return Err(Error::Construction("BRepFeat_MakeRevol::Add"));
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

    /// The status BRepFeat_MakeRevol keeps for itself (InvFirstShape, IncTypes, NoIntersectF / U, IncParameter).
    pub fn revol_status(&self) -> StatusError {
        self.status
    }

    fn fail(&mut self, status: StatusError) {
        self.form.done = false;
        self.status = status;
    }

    /// Curves(S)
    pub fn curves(&self) -> &[FeatCurve] {
        &self.form.curves
    }

    /// BarycCurve()
    pub fn baryc_curve(&self) -> Option<FeatCurve> {
        self.form.bcurve.clone()
    }

    fn maj_map(&mut self, the_revol: &Revol) -> Result<()> {
        self.form.maj_map(&self.pbase, the_revol.first_shape(), the_revol.last_shape(), |e| Ok(the_revol.shapes(e)?.to_vec()))
    }

    fn take_curves(&mut self, the_revol: &Revol) -> Result<()> {
        self.form.curves = the_revol.curves()?;
        self.form.bcurve = the_revol.baryc_curve()?;
        Ok(())
    }

    /// Whether the first shape of the revolution has more than one face (BRepFeat_InvFirstShape).
    fn first_shape_invalid(the_revol: &Revol) -> bool {
        let mut exp = Explorer::find(the_revol.first_shape(), ShapeEnum::Face);
        if exp.more() {
            exp.next();
        }
        exp.more()
    }

    /// Perform(Angle)
    pub fn perform_angle(&mut self, angle: f64) -> Result<()> {
        self.form.sfrom = Shape::default();
        self.form.suntil = Shape::default();
        self.form.perf_selection = PerfSelection::NoSelection;
        if 2.0 * PI - angle.abs() <= precision::angular() {
            self.form.skface = None;
        }
        let the_revol = Revol::new(&self.pbase, &self.axis, angle)?;
        self.maj_map(&the_revol)?;
        self.form.gshape = the_revol.shape().clone();
        if Self::first_shape_invalid(&the_revol) {
            self.fail(StatusError::InvFirstShape);
            return Ok(());
        }
        if self.form.skface.is_some() {
            // VerifGluedFaces: its one lasting effect
            self.take_curves(&the_revol)?;
        }
        let g = self.form.gshape.clone();
        self.form.boolean_with(&g, false);
        Ok(())
    }

    /// Perform(Until): the revolution goes up to the face(s) Until (a full turn when Until is the sketch face).
    pub fn perform_until(&mut self, until: &Shape) -> Result<()> {
        if until.is_null() || !Explorer::find(until, ShapeEnum::Face).more() {
            return Err(Error::Construction("BRepFeat_MakeRevol::Perform(Until)"));
        }
        let tour_complet = self.form.skface.as_ref().is_some_and(|sk| until.is_same(sk.as_shape()));
        self.form.perf_selection = PerfSelection::SelectionU;
        self.form.sfrom = Shape::default();
        self.form.suntil = until.clone();
        let trf = self.form.transform_shape_fu(1)?;
        // systematically an almost complete revolution
        let angle = if tour_complet { 2.0 * PI } else { 2.0 * PI - 3.0 * PI / 180.0 };
        let the_revol = Revol::new(&self.pbase, &self.axis, angle)?;
        self.maj_map(&the_revol)?;
        if !trf {
            self.form.gshape = the_revol.shape().clone();
            if Self::first_shape_invalid(&the_revol) {
                self.fail(StatusError::InvFirstShape);
                return Ok(());
            }
            self.take_curves(&the_revol)?;
            return self.form.global_perform();
        }
        self.take_curves(&the_revol)?;
        self.cut_by_until(the_revol.shape().clone())
    }

    /// The Trf branch of Perform(Until) and PerformUntilAngle: the revolution cut by the half-space of the Until
    /// face the barycentric circle meets first; the last solid holding the profile, fused, cut or alone.
    fn cut_by_until(&mut self, mut vrai_revol: Shape) -> Result<()> {
        let Some(bc) = self.form.bcurve.clone() else {
            return Ok(()); // a null curve meets nothing: OCCT does nothing either
        };
        let mut asi = CSIntersector::new(&self.form.suntil);
        asi.perform(std::slice::from_ref(&bc))?;
        if !(asi.is_done() && asi.nb_points(1) >= 1) {
            return Ok(());
        }
        let or = asi.point(1, 1).orientation;
        let funtil = asi.point(1, 1).face.clone();
        let b = Builder;
        let comp = b.make_compound();
        if let Some(s) = brepfeat::tool(&self.form.suntil, &funtil, or)? {
            b.add(comp.as_shape(), s.as_shape())?;
        }
        let tr_p = occt_bop::Cut::new(vrai_revol.clone(), comp.into_shape());
        let cutsh = tr_p.shape().clone();
        let mut ex = Explorer::find(&cutsh, ShapeEnum::Solid);
        while ex.more() {
            let mut ex1 = Explorer::find(ex.current(), ShapeEnum::Face);
            while ex1.more() {
                if ex1.current().is_same(&self.pbase) {
                    vrai_revol = ex.current().clone();
                    break;
                }
                ex1.next();
            }
            ex.next();
        }
        self.form.boolean_with(&vrai_revol, false);
        Ok(())
    }

    /// Perform(From, Until): the revolution from face(s) From up to face(s) Until.
    pub fn perform_from_until(&mut self, from: &Shape, until: &Shape) -> Result<()> {
        if from.is_null() || until.is_null() {
            return Err(Error::Construction("BRepFeat_MakeRevol::Perform(From, Until)"));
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
                self.axis = self.axis.reversed();
                self.perform_until(from)?;
                if self.form.just_gluer {
                    return Ok(());
                }
            }
        }
        self.form.perf_selection = PerfSelection::SelectionFU;
        if !Explorer::find(from, ShapeEnum::Face).more() || !Explorer::find(until, ShapeEnum::Face).more() {
            return Err(Error::Construction("BRepFeat_MakeRevol::Perform(From, Until)"));
        }
        self.form.sfrom = from.clone();
        let trff = self.form.transform_shape_fu(0)?;
        self.form.suntil = until.clone();
        let trfu = self.form.transform_shape_fu(1)?;
        if trfu != trff {
            self.fail(StatusError::IncTypes);
            return Ok(());
        }
        let the_revol = Revol::new(&self.pbase, &self.axis, 2.0 * PI)?;
        self.maj_map(&the_revol)?;
        self.take_curves(&the_revol)?;
        if !trff {
            self.form.gshape = the_revol.shape().clone();
            return self.form.global_perform();
        }
        let Some(bc) = self.form.bcurve.clone() else {
            self.fail(StatusError::NoIntersectU);
            return Ok(());
        };
        let scur = [bc.clone()];
        let mut asi1 = CSIntersector::new(&self.form.suntil);
        let mut asi2 = CSIntersector::new(&self.form.sfrom);
        asi1.perform(&scur)?;
        asi2.perform(&scur)?;
        if !(asi1.is_done() && asi1.nb_points(1) >= 1) {
            self.fail(StatusError::NoIntersectU);
            return Ok(());
        }
        let or_u = asi1.point(1, 1).orientation;
        let funtil = asi1.point(1, 1).face.clone();
        let pr_u = asi1.point(1, 1).parameter;
        if !(asi2.is_done() && asi2.nb_points(1) >= 1) {
            self.fail(StatusError::NoIntersectF);
            return Ok(());
        }
        let pr1 = elclib::in_period(asi2.point(1, 1).parameter, pr_u - 2.0 * PI, pr_u);
        let pr2 = elclib::in_period(asi2.point(1, asi2.nb_points(1)).parameter, pr_u - 2.0 * PI, pr_u);
        let or_f = or_u.reverse();
        let ffrom = asi2.point(1, 1).face.clone();
        let pr_f = pr1.max(pr2);
        // NaN parameters fail as OCCT's !(PrU > PrF) does
        if pr_u.partial_cmp(&pr_f) != Some(std::cmp::Ordering::Greater) {
            self.fail(StatusError::IncParameter);
            return Ok(());
        }
        let b = Builder;
        let comp = b.make_compound();
        if let Some(sf) = brepfeat::tool(&self.form.sfrom, &ffrom, or_f)? {
            b.add(comp.as_shape(), sf.as_shape())?;
        }
        if let Some(su) = brepfeat::tool(&self.form.suntil, &funtil, or_u)? {
            b.add(comp.as_shape(), su.as_shape())?;
        }
        let tr_p = occt_bop::Cut::new(the_revol.shape().clone(), comp.into_shape());
        let cutsh = tr_p.shape().clone();
        let mut ex = Explorer::find(&cutsh, ShapeEnum::Solid);
        // OCCT starts from the explorer's current shape, a null one when the cut left no solid
        let mut vrai_revol = if ex.more() { ex.current().clone() } else { Shape::default() };
        while ex.more() {
            let pr_cur = parametric_barycenter(ex.current(), &bc)?;
            if pr_f <= pr_cur && pr_u >= pr_cur {
                vrai_revol = ex.current().clone();
                break;
            }
            ex.next();
        }
        self.form.boolean_with(&vrai_revol, true);
        Ok(())
    }

    /// PerformThruAll(): a full turn.
    pub fn perform_thru_all(&mut self) -> Result<()> {
        self.perform_angle(2.0 * PI)
    }

    /// PerformUntilAngle(Until, Angle): the revolution by Angle, stopped at Until.
    pub fn perform_until_angle(&mut self, until: &Shape, angle: f64) -> Result<()> {
        // OCCT runs Perform(Angle) for a null Until and Perform(Until) for a zero angle, and then goes on, to throw
        // Standard_ConstructionError (no face in a null Until; a null angle of revolution).
        if until.is_null() {
            self.perform_angle(angle)?;
            return Err(Error::Construction("BRepFeat_MakeRevol::PerformUntilAngle: null Until"));
        }
        if angle == 0.0 {
            self.perform_until(until)?;
        }
        if !Explorer::find(until, ShapeEnum::Face).more() {
            return Err(Error::Construction("BRepFeat_MakeRevol::PerformUntilAngle"));
        }
        if self.form.skface.as_ref().is_some_and(|sk| until.is_same(sk.as_shape())) {
            return self.perform_angle(angle);
        }
        self.form.perf_selection = PerfSelection::NoSelection;
        self.form.sfrom = Shape::default();
        self.form.suntil = until.clone();
        let trf = self.form.transform_shape_fu(1)?;
        let the_revol = Revol::new(&self.pbase, &self.axis, angle)?;
        self.maj_map(&the_revol)?;
        // OCCT takes the Boolean way of BRepFeat_Form when Until is a plane, cylinder or cone (Trf), the other way
        // round from Perform(Until).
        if trf {
            self.form.gshape = the_revol.shape().clone();
            if Self::first_shape_invalid(&the_revol) {
                self.fail(StatusError::InvFirstShape);
                return Ok(());
            }
            self.take_curves(&the_revol)?;
            return self.form.global_perform();
        }
        self.take_curves(&the_revol)?;
        self.cut_by_until(the_revol.shape().clone())
    }
}
