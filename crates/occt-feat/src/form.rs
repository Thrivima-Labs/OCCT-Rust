//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFeat/BRepFeat/BRepFeat_Form.{hxx,lxx,cxx}`: the topological
//! reconstruction a form feature (prism, revol, ...) ends with, and its history.
//!
//! GlobalPerform has two ways. The gluing one (theOpe == 1, LocOpe_Gluer) runs only when the feature's glued faces
//! (myGluedF) are filled, and no feature of OCCT 8.0.2 fills them any more for a prism: the code that did is
//! commented out in BRepFeat_MakePrism. The port has the other way, the Boolean one (theOpe == 2): the tool,
//! trimmed by the From / Until faces that are not part of the basis shape, is fused with (or cut from) the basis
//! by BRepFeat_Builder, keeping only the parts of the tool between From and Until along the feature's direction.
//! A revolution's curves are circles (periodic): the direction search skips them, and the From / Until and kept-part
//! parameters are brought into one period, as in OCCT.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_bop::bopalgo::FeatBuilder;
use occt_check::Analyzer;
use occt_geom::Surface;
use occt_gp::{elclib, precision, Dir};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Explorer, Face, IndexedDataMapOfShape, MapOfShape, Orientation, Shape, ShapeEnum};

use crate::brepfeat::{self, parametric_min_max, untrimmed, REAL_FIRST, REAL_LAST};
use crate::locope::{CSIntersector, FeatCurve};
use crate::Result;

/// BRepFeat_StatusError
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StatusError {
    Ok,
    BadDirect,
    BadIntersect,
    EmptyBaryCurve,
    EmptyCutResult,
    FalseSide,
    IncDirection,
    IncSlidFace,
    IncParameter,
    IncTypes,
    IntervalOverlap,
    InvFirstShape,
    InvOption,
    InvShape,
    LocOpeNotDone,
    LocOpeInvNotDone,
    NoExtFace,
    NoFaceProf,
    NoGluer,
    NoIntersectF,
    NoIntersectU,
    NoParts,
    NoProjPt,
    NotInitialized,
    NotYetImplemented,
    NullRealTool,
    NullToolF,
    NullToolU,
}

/// BRepFeat_PerfSelection
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PerfSelection {
    NoSelection,
    SelectionFU,
    SelectionU,
    SelectionSh,
    SelectionShU,
}

/// The Boolean the result was built with, for UpdateDescendants.
pub(crate) trait Modifies {
    fn modified_of(&self, s: &Shape) -> Vec<Shape>;
}

impl Modifies for occt_bop::Fuse {
    fn modified_of(&self, s: &Shape) -> Vec<Shape> {
        self.modified(s).to_vec()
    }
}

impl Modifies for occt_bop::Cut {
    fn modified_of(&self, s: &Shape) -> Vec<Shape> {
        self.modified(s).to_vec()
    }
}

/// BRepFeat_Form's state (the fields its subclasses share).
pub struct Form {
    pub(crate) done: bool,
    pub(crate) shape: Shape,
    /// myMap: each face of the basis shape, each edge of the profile, the first and last wires and the From /
    /// Until shapes, with what they became
    pub(crate) map: IndexedDataMapOfShape<Vec<Shape>>,
    pub(crate) fshape: Shape,
    pub(crate) lshape: Shape,
    pub(crate) fuse: bool,
    pub(crate) modify: bool,
    pub(crate) just_feat: bool,
    pub(crate) just_gluer: bool,
    pub(crate) sbase: Shape,
    pub(crate) skface: Option<Face>,
    pub(crate) gshape: Shape,
    pub(crate) sfrom: Shape,
    pub(crate) suntil: Shape,
    pub(crate) perf_selection: PerfSelection,
    pub(crate) curves: Vec<FeatCurve>,
    pub(crate) bcurve: Option<FeatCurve>,
    pub(crate) status: StatusError,
    pub(crate) generated: Vec<Shape>,
}

impl Default for Form {
    fn default() -> Self {
        Form {
            done: false,
            shape: Shape::default(),
            map: IndexedDataMapOfShape::new(),
            fshape: Shape::default(),
            lshape: Shape::default(),
            fuse: false,
            modify: false,
            just_feat: false,
            just_gluer: false,
            sbase: Shape::default(),
            skface: None,
            gshape: Shape::default(),
            sfrom: Shape::default(),
            suntil: Shape::default(),
            perf_selection: PerfSelection::NoSelection,
            curves: Vec::new(),
            bcurve: None,
            status: StatusError::NotInitialized,
            generated: Vec::new(),
        }
    }
}

/// myMap.Bind(k, v)
pub(crate) fn bind(map: &mut IndexedDataMapOfShape<Vec<Shape>>, k: &Shape, v: Vec<Shape>) {
    let i = map.find_index(k);
    if i == 0 {
        map.add(k, v);
    } else {
        *map.change_from_index(i) = v;
    }
}

/// The faces of S, for the IsSame tests OCCT runs with explorers.
fn face_set(s: &Shape) -> MapOfShape {
    let mut m = MapOfShape::new();
    let mut exp = Explorer::find(s, ShapeEnum::Face);
    while exp.more() {
        m.add(exp.current());
        exp.next();
    }
    m
}

fn faces_of(s: &Shape) -> Vec<Shape> {
    let mut v = Vec::new();
    let mut exp = Explorer::find(s, ShapeEnum::Face);
    while exp.more() {
        v.push(exp.current().clone());
        exp.next();
    }
    v
}

fn solids_of(s: &Shape) -> Vec<Shape> {
    let mut v = Vec::new();
    let mut exp = Explorer::find(s, ShapeEnum::Solid);
    while exp.more() {
        v.push(exp.current().clone());
        exp.next();
    }
    v
}

/// NCollection_Map::Add over a list, keeping the first occurrence.
fn add_unique(v: &mut Vec<Shape>, s: &Shape) {
    if !v.iter().any(|x| x.is_same(s)) {
        v.push(s.clone());
    }
}

impl Form {
    pub fn is_done(&self) -> bool {
        self.done
    }

    /// Shape()
    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    /// The Modify flag of Init (BRepFeat_MakePrism keeps it and, as in OCCT, never reads it).
    pub fn modify(&self) -> bool {
        self.modify
    }

    /// CurrentStatusError()
    pub fn current_status_error(&self) -> StatusError {
        self.status
    }

    /// IsDeleted(F)
    pub fn is_deleted(&self, f: &Shape) -> bool {
        self.map.seek(f).is_some_and(|v| v.is_empty())
    }

    /// Modified(F)
    pub fn modified(&mut self, f: &Shape) -> &[Shape] {
        self.generated.clear();
        if !self.done {
            return &self.generated;
        }
        if self.sbase.is_equal(f) {
            self.generated.push(self.shape.clone());
            return &self.generated;
        }
        if let Some(l) = self.map.seek(f) {
            for sh in l {
                if !sh.is_same(f) && sh.shape_type() == f.shape_type() {
                    self.generated.push(sh.clone());
                }
            }
        }
        &self.generated
    }

    /// Generated(S)
    pub fn generated(&mut self, s: &Shape) -> &[Shape] {
        self.generated.clear();
        if !self.done {
            return &self.generated;
        }
        if s.shape_type() != ShapeEnum::Face {
            if let Some(l) = self.map.seek(s) {
                for sh in l {
                    if !sh.is_same(s) {
                        self.generated.push(sh.clone());
                    }
                }
            }
        }
        &self.generated
    }

    /// FirstShape(): what the bottom of the feature became.
    pub fn first_shape(&self) -> &[Shape] {
        if self.fshape.is_null() {
            &[]
        } else {
            self.map.seek(&self.fshape).map_or(&[], |v| v.as_slice())
        }
    }

    /// LastShape(): what the top of the feature became.
    pub fn last_shape(&self) -> &[Shape] {
        if self.lshape.is_null() {
            &[]
        } else {
            self.map.seek(&self.lshape).map_or(&[], |v| v.as_slice())
        }
    }

    /// The tool fused with (or cut from) the basis, or alone. BRepFeat_MakeRevol's Perform(Angle) and
    /// Perform(Until) test only myFuse (`honour_just_feat` false): for mode 2 they fuse.
    pub(crate) fn boolean_with(&mut self, tool: &Shape, honour_just_feat: bool) {
        let just_feat = honour_just_feat && self.just_feat;
        if self.fuse && !just_feat {
            let op = occt_bop::Fuse::new(self.sbase.clone(), tool.clone());
            self.shape = op.shape().clone();
            let s = self.shape.clone();
            self.update_descendants(&op, &s, false);
        } else if !self.fuse {
            let op = occt_bop::Cut::new(self.sbase.clone(), tool.clone());
            self.shape = op.shape().clone();
            let s = self.shape.clone();
            self.update_descendants(&op, &s, false);
        } else {
            self.shape = tool.clone();
        }
        self.done = true;
    }

    /// MajMap (the same static in BRepFeat_MakePrism and _MakeRevol): the first and last wires of the sweep with
    /// their faces, and what each edge of the profile sweeps, into myMap.
    pub(crate) fn maj_map(
        &mut self,
        pbase: &Shape,
        first: &Shape,
        last: &Shape,
        shapes: impl Fn(&Shape) -> Result<Vec<Shape>>,
    ) -> Result<()> {
        for (shape, slot_first) in [(first, true), (last, false)] {
            let exp = Explorer::find(shape, ShapeEnum::Wire);
            if exp.more() {
                let w = exp.current().clone();
                let mut faces = Vec::new();
                let mut e = Explorer::find(shape, ShapeEnum::Face);
                while e.more() {
                    faces.push(e.current().clone());
                    e.next();
                }
                bind(&mut self.map, &w, faces);
                if slot_first {
                    self.fshape = w;
                } else {
                    self.lshape = w;
                }
            }
        }
        let mut exp = Explorer::find(pbase, ShapeEnum::Edge);
        while exp.more() {
            let e = exp.current().clone();
            exp.next();
            if self.map.find_index(&e) == 0 {
                self.map.add(&e, shapes(&e)?);
            }
        }
        Ok(())
    }

    pub(crate) fn not_done(&mut self, status: StatusError) {
        self.done = false;
        self.status = status;
    }

    /// TransformShapeFU(flag): for a single plane, cylinder or cone face without bounds (no wire, or a natural
    /// restriction), the face is enlarged to cut through the basis shape and true is returned. Also binds From /
    /// Until in myMap.
    pub(crate) fn transform_shape_fu(&mut self, flag: i32) -> Result<bool> {
        let mut trf = false;
        let shapefu = match flag {
            0 => self.sfrom.clone(),
            1 => self.suntil.clone(),
            _ => return Ok(false),
        };
        let faces = faces_of(&shapefu);
        if faces.is_empty() {
            return Ok(false);
        }
        if faces.len() == 1 {
            let mut fac = Face::from_shape_unchecked(faces[0].clone());
            if let Some(s) = bt::surface_transformed(&fac)? {
                let s = untrimmed(&s);
                if matches!(&*s, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)) {
                    let exp1 = Explorer::find(fac.as_shape(), ShapeEnum::Wire);
                    trf = if !exp1.more() { true } else { bt::natural_restriction(&fac) };
                }
            }
            if trf {
                fac = match brepfeat::face_until(&self.sbase, &fac)? {
                    Some(f) => f,
                    None => Face::from_shape_unchecked(Shape::default()),
                };
            }
            let key = if flag == 0 { self.sfrom.clone() } else { self.suntil.clone() };
            bind(&mut self.map, &key, vec![fac.as_shape().clone()]);
            if flag == 0 {
                self.sfrom = fac.into_shape();
            } else {
                self.suntil = fac.into_shape();
            }
        } else {
            for fac in &faces {
                bind(&mut self.map, fac, vec![fac.clone()]);
            }
        }
        Ok(trf)
    }

    /// UpdateDescendants(aBOP, S, SkipFace): every face in myMap follows the Boolean into S.
    pub(crate) fn update_descendants(&mut self, bop: &dyn Modifies, s: &Shape, skip_face: bool) {
        let s_faces = face_set(s);
        for i in 1..=self.map.extent() {
            let orig = self.map.find_key(i).clone();
            if skip_face && orig.shape_type() == ShapeEnum::Face {
                continue;
            }
            if self.map.find_from_index(i).is_empty() {
                self.map.change_from_index(i).push(orig.clone());
            }
            let mut newdsc: Vec<Shape> = Vec::new();
            for sh in self.map.find_from_index(i).clone() {
                if sh.shape_type() != ShapeEnum::Face {
                    continue;
                }
                if s_faces.contains(&sh) {
                    add_unique(&mut newdsc, &sh);
                } else {
                    for a in bop.modified_of(&sh) {
                        add_unique(&mut newdsc, &a);
                    }
                }
            }
            let kept: Vec<Shape> = newdsc.into_iter().filter(|x| s_faces.contains(x)).collect();
            *self.map.change_from_index(i) = kept;
        }
    }

    /// GlobalPerform(): the Boolean way (theOpe == 2) of the topological reconstruction.
    pub(crate) fn global_perform(&mut self) -> Result<()> {
        if self.just_feat && !self.fuse {
            self.not_done(StatusError::InvOption);
            return Ok(());
        }
        let base_faces = face_set(&self.sbase);
        let in_shape = |s: &Shape| !s.is_null() && faces_of(s).iter().all(|f| base_faces.contains(f));
        let from_in_shape = in_shape(&self.sfrom);
        let until_in_shape = in_shape(&self.suntil);

        let scur = self.curves.clone();
        let mut sens = 0i32;
        let mut orifuntil = Orientation::Internal;
        let mut oriffrom = Orientation::Internal;
        let mut ffrom = Face::from_shape_unchecked(Shape::default());
        let mut funtil = Face::from_shape_unchecked(Shape::default());
        let mut asi1 = CSIntersector::default();
        let mut asi2 = CSIntersector::default();
        if !self.sfrom.is_null() {
            asi1.init(&self.sfrom);
            asi1.perform(&scur)?;
        }
        if !self.suntil.is_null() {
            asi2.init(&self.suntil);
            asi2.perform(&scur)?;
        }
        for jj in 1..=scur.len() {
            if asi1.is_done() && asi2.is_done() {
                if asi1.nb_points(jj) == 0 {
                    continue;
                }
                let mf = asi1.point(jj, 1).parameter;
                let mf_ = asi1.point(jj, asi1.nb_points(jj)).parameter;
                if asi2.nb_points(jj) == 0 {
                    continue;
                }
                let mu = asi2.point(jj, 1).parameter;
                let mu_ = asi2.point(jj, asi2.nb_points(jj)).parameter;
                // a periodic curve (a revolution's circle) gives no direction and no From / Until face
                if scur[jj - 1].is_periodic() {
                    continue;
                }
                let (ku, kf);
                if mu <= mf_ && mf <= mu_ {
                    sens = 1;
                    kf = 1;
                    ku = asi2.nb_points(jj);
                } else if mu > mf_ {
                    if sens == -1 {
                        self.not_done(StatusError::IntervalOverlap);
                        return Ok(());
                    }
                    sens = 1;
                    kf = 1;
                    ku = asi2.nb_points(jj);
                } else {
                    if sens == 1 {
                        self.not_done(StatusError::IntervalOverlap);
                        return Ok(());
                    }
                    sens = -1;
                    kf = asi1.nb_points(jj);
                    ku = 1;
                }
                if oriffrom == Orientation::Internal {
                    let mut oript = asi1.point(jj, kf).orientation;
                    if oript == Orientation::Forward || oript == Orientation::Reversed {
                        if sens == -1 {
                            oript = oript.reverse();
                        }
                        oriffrom = oript.reverse();
                        ffrom = asi1.point(jj, kf).face.clone();
                    }
                }
                if orifuntil == Orientation::Internal {
                    let mut oript = asi2.point(jj, ku).orientation;
                    if oript == Orientation::Forward || oript == Orientation::Reversed {
                        if sens == -1 {
                            oript = oript.reverse();
                        }
                        orifuntil = oript;
                        funtil = asi2.point(jj, ku).face.clone();
                    }
                }
            } else if asi2.is_done() {
                if asi2.nb_points(jj) == 0 {
                    continue;
                }
                if sens != 1 {
                    let p1 = asi2.point(jj, 1).parameter;
                    let pn = asi2.point(jj, asi2.nb_points(jj)).parameter;
                    if p1 * pn <= 0.0 {
                        sens = 1;
                    } else if p1 < 0.0 {
                        sens = -1;
                    } else {
                        sens = 1;
                    }
                }
                let ku = if sens == -1 { 1 } else { asi2.nb_points(jj) };
                if orifuntil == Orientation::Internal && sens != 0 {
                    let mut oript = asi2.point(jj, ku).orientation;
                    if oript == Orientation::Forward || oript == Orientation::Reversed {
                        if sens == -1 {
                            oript = oript.reverse();
                        }
                        orifuntil = oript;
                        funtil = asi2.point(jj, ku).face.clone();
                    }
                }
            } else {
                sens = 1;
                break;
            }
        }

        // theOpe == 2
        let mut the_gshape = self.gshape.clone();
        let b = Builder;
        let comp = b.make_compound();
        if !self.sfrom.is_null() || !self.suntil.is_null() {
            if !self.sfrom.is_null() && !from_in_shape {
                if let Some(s) = brepfeat::tool(&self.sfrom, &ffrom, oriffrom)? {
                    b.add(comp.as_shape(), s.as_shape())?;
                }
            }
            if !self.suntil.is_null() && !until_in_shape && (self.sfrom.is_null() || !self.sfrom.is_same(&self.suntil)) {
                if let Some(s) = brepfeat::tool(&self.suntil, &funtil, orifuntil)? {
                    b.add(comp.as_shape(), s.as_shape())?;
                }
            }
        }
        match self.perf_selection {
            PerfSelection::SelectionU if !until_in_shape => self.perf_selection = PerfSelection::NoSelection,
            PerfSelection::SelectionFU if !from_in_shape && !until_in_shape => {
                self.perf_selection = PerfSelection::NoSelection
            }
            PerfSelection::SelectionShU if !until_in_shape => self.perf_selection = PerfSelection::NoSelection,
            _ => {}
        }
        if Explorer::find(comp.as_shape(), ShapeEnum::Solid).more() && !self.gshape.is_null() {
            let tr_p = occt_bop::Cut::new(self.gshape.clone(), comp.as_shape().clone());
            let sols = solids_of(tr_p.shape());
            if sols.is_empty() {
                self.not_done(StatusError::EmptyCutResult);
                return Ok(());
            }
            let gs = b.make_compound();
            for s in &sols {
                b.add(gs.as_shape(), s)?;
            }
            the_gshape = gs.into_shape();
            if !Analyzer::new(&the_gshape, true)?.is_valid_shape()? {
                self.not_done(StatusError::InvShape);
                return Ok(());
            }
            if !self.sfrom.is_null() && !from_in_shape {
                for fac in faces_of(&self.sfrom.clone()) {
                    bind(&mut self.map, &fac, Vec::new());
                    if !tr_p.is_deleted(&fac) {
                        let mut m = tr_p.modified(&fac).to_vec();
                        if m.is_empty() {
                            m.push(fac.clone());
                        }
                        bind(&mut self.map, &fac, m);
                    }
                }
            }
            if !self.suntil.is_null() && !until_in_shape {
                for fac in faces_of(&self.suntil.clone()) {
                    bind(&mut self.map, &fac, Vec::new());
                    if !tr_p.is_deleted(&fac) {
                        // OCCT tests myMap.IsEmpty() here, never true, where From tests myMap(fac).IsEmpty()
                        bind(&mut self.map, &fac, tr_p.modified(&fac).to_vec());
                    }
                }
            }
            self.update_descendants(&tr_p, &the_gshape, true);
        }

        let b_flag = self.perf_selection != PerfSelection::NoSelection;
        let mut the_builder = FeatBuilder::new();
        the_builder.init_with_tool(&self.sbase, &the_gshape);
        the_builder.set_operation_selecting(self.fuse, b_flag);
        the_builder.perform();
        let lshape = the_builder.parts_of_tool();

        let mut pbmin = REAL_LAST;
        let mut pbmax = REAL_FIRST;
        let mut prmin = REAL_LAST - 2.0 * precision::confusion();
        let mut prmax = REAL_FIRST + 2.0 * precision::confusion();
        let mut flag1 = false;
        if !lshape.is_empty() && self.perf_selection != PerfSelection::NoSelection {
            let Some(c) = self.bcurve.clone() else {
                self.not_done(StatusError::EmptyBaryCurve);
                return Ok(());
            };
            match self.perf_selection {
                PerfSelection::SelectionSh => {
                    let m = parametric_min_max(&self.sbase, &c, false)?;
                    (prmin, prmax, pbmin, pbmax, flag1) = (m.prmin, m.prmax, m.prbmin, m.prbmax, m.flag);
                }
                PerfSelection::SelectionFU => {
                    let m1 = parametric_min_max(&self.sfrom, &c, false)?;
                    let m2 = parametric_min_max(&self.suntil, &c, false)?;
                    flag1 = m2.flag;
                    if c.is_periodic() {
                        // a revolution: From's parameters brought into the period that ends at Until's
                        let period = c.period();
                        prmax = m2.prmax;
                        prmin = if flag1 { elclib::in_period(m1.prmin, prmax - period, prmax) } else { m1.prmin.min(m2.prmin) };
                        pbmax = m2.prbmax;
                        pbmin = elclib::in_period(m1.prbmin, pbmax - period, pbmax);
                    } else {
                        prmin = m1.prmin.min(m2.prmin);
                        prmax = m1.prmax.max(m2.prmax);
                        pbmin = m1.prbmin.min(m2.prbmin);
                        pbmax = m1.prbmax.max(m2.prbmax);
                    }
                }
                PerfSelection::SelectionShU => {
                    if !self.just_feat && sens == 0 {
                        sens = 1;
                    }
                    if sens == 0 {
                        self.not_done(StatusError::IncDirection);
                        return Ok(());
                    }
                    let m1 = parametric_min_max(&self.suntil, &c, false)?;
                    let m2 = parametric_min_max(&self.sbase, &c, false)?;
                    flag1 = m2.flag;
                    if sens == 1 {
                        (prmin, prmax, pbmin, pbmax) = (m2.prmin, m1.prmax, m2.prbmin, m1.prbmax);
                    } else if sens == -1 {
                        (prmin, prmax, pbmin, pbmax) = (m1.prmin, m2.prmax, m1.prbmin, m2.prbmax);
                    }
                }
                PerfSelection::SelectionU => {
                    if sens == 0 {
                        self.not_done(StatusError::IncDirection);
                        return Ok(());
                    }
                    let m1 = parametric_min_max(&self.suntil, &c, false)?;
                    flag1 = m1.flag;
                    if sens == 1 {
                        (prmin, prmax, pbmin, pbmax) = (REAL_FIRST, m1.prmax, REAL_FIRST, m1.prbmax);
                    } else if sens == -1 {
                        (prmin, prmax, pbmin, pbmax) = (m1.prmin, REAL_LAST, m1.prbmin, REAL_LAST);
                    }
                }
                PerfSelection::NoSelection => {}
            }
            let delta = precision::confusion();
            // the parts of the tool that hold a piece of Until (then of From) bound the selection
            for (fu, is_until) in [(self.suntil.clone(), true), (self.sfrom.clone(), false)] {
                if fu.is_null() {
                    continue;
                }
                let map_f = descendants(&fu, &the_builder);
                if map_f.extent() == 0 {
                    continue;
                }
                for part in &lshape {
                    let mut expf = Explorer::find(part, ShapeEnum::Face);
                    while expf.more() {
                        if map_f.contains(expf.current()) {
                            let mf = parametric_min_max(expf.current(), &c, false)?;
                            let mp = parametric_min_max(part, &c, false)?;
                            let (flag2, flag3) = (mp.flag, mf.flag);
                            // Until bounds the end the feature goes to, From the end it starts from
                            let toward_max = (sens == 1) == is_until;
                            if sens == 1 || sens == -1 {
                                if toward_max {
                                    let mut test_ok = !flag2;
                                    if flag2 {
                                        test_ok = !flag1;
                                        if flag1 && mp.prmax > prmin + delta {
                                            test_ok = !flag3;
                                            if flag3 && mf.prmax == mp.prmax {
                                                test_ok = true;
                                            }
                                        }
                                    }
                                    if mf.prbmin < pbmax && test_ok {
                                        if flag2 {
                                            flag1 = flag2;
                                            prmax = mp.prmax;
                                        }
                                        pbmax = mf.prbmin;
                                    }
                                } else {
                                    let mut test_ok = !flag2;
                                    if flag2 {
                                        test_ok = !flag1;
                                        if flag1 && mp.prmin < prmax - delta {
                                            test_ok = !flag3;
                                            if flag3 && mf.prmin == mp.prmin {
                                                test_ok = true;
                                            }
                                        }
                                    }
                                    if mf.prbmax > pbmin && test_ok {
                                        if flag2 {
                                            flag1 = flag2;
                                            prmin = mp.prmin;
                                        }
                                        pbmin = mf.prbmax;
                                    }
                                }
                            }
                            break;
                        }
                        expf.next();
                    }
                }
            }

            let select = |m: &brepfeat::MinMax, flag1: bool| {
                if !m.flag || !flag1 {
                    (pbmin, pbmax, m.prbmin, m.prbmax)
                } else {
                    (prmin, prmax, m.prmin, m.prmax)
                }
            };
            if !self.just_feat {
                let mut keep_parts = false;
                for part in &lshape {
                    let m = if c.is_periodic() {
                        // oriented, then brought into the period that ends at the part's last parameter
                        let period = c.period();
                        let mut m = parametric_min_max(part, &c, true)?;
                        if m.flag {
                            m.prmin = elclib::in_period(m.prmin, m.prmax - period, m.prmax);
                        }
                        m.prbmin = elclib::in_period(m.prbmin, m.prbmax - period, m.prbmax);
                        m
                    } else {
                        parametric_min_max(part, &c, false)?
                    };
                    let (pmin, pmax, min, max) = select(&m, flag1);
                    if min <= pmax - delta && max >= pmin + delta {
                        keep_parts = true;
                        the_builder.keep_part(part);
                    }
                }
                if !keep_parts {
                    self.not_done(StatusError::NoParts);
                    return Ok(());
                }
            } else {
                let compo = b.make_compound();
                for part in &lshape {
                    let m = parametric_min_max(part, &c, false)?;
                    let (pmin, pmax, min, max) = select(&m, flag1);
                    if min < pmax - delta && max > pmin + delta && !part.is_null() {
                        b.add(compo.as_shape(), part)?;
                    }
                }
                self.shape = compo.into_shape();
            }
        }
        if !self.just_feat {
            if b_flag {
                the_builder.perform_result();
            }
            self.shape = the_builder.shape().clone();
        }
        self.done = true;
        self.status = StatusError::Ok;
        Ok(())
    }
}

/// Descendants(S, theFB, mapF): what the faces of S became in the first Boolean of the builder.
fn descendants(s: &Shape, fb: &FeatBuilder) -> MapOfShape {
    let mut map_f = MapOfShape::new();
    let mut exp = Explorer::find(s, ShapeEnum::Face);
    while exp.more() {
        for m in fb.modified(exp.current()) {
            map_f.add(m);
        }
        exp.next();
    }
    map_f
}

/// gp_Dir of a profile direction (for the subclasses).
pub(crate) fn dir_vec(d: &Dir, k: f64) -> occt_gp::Vec3 {
    occt_gp::Vec3::new(d.x() * k, d.y() * k, d.z() * k)
}
