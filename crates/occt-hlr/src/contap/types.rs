//! Port of `Contap_IType.hxx`, `Contap_TFunction.hxx`,
//! `Contap_Point.{hxx,lxx,cxx}`, `Contap_Line.{hxx,lxx,cxx}`.

use crate::{Error, Result};
use occt_gp::{Circ, Dir, Lin, Pnt};
use occt_intss::adaptor::{HCurve2d, HVertexHandle};
use occt_intss::intsurf::{LineOn2S, PntOn2S, Transition, TypeTrans};

/// `Contap_IType`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IType {
    Lin,
    Circle,
    Walking,
    Restriction,
}

/// `Contap_TFunction`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TFunction {
    ContourStd,
    ContourPrs,
    DraftStd,
    DraftPrs,
}

/// `Contap_Point`.
#[derive(Clone, Debug)]
pub struct ContapPoint {
    pt: Pnt,
    uparam: f64,
    vparam: f64,
    paraline: f64,
    onarc: bool,
    arc: Option<HCurve2d>,
    traline: Transition,
    traarc: Transition,
    prmarc: f64,
    isvtx: bool,
    vtx: Option<HVertexHandle>,
    ismult: bool,
    my_internal: bool,
}

impl Default for ContapPoint {
    fn default() -> Self {
        Self::new()
    }
}

impl ContapPoint {
    pub fn new() -> Self {
        Self {
            pt: Pnt::new(0.0, 0.0, 0.0),
            uparam: 0.0,
            vparam: 0.0,
            paraline: 0.0,
            onarc: false,
            arc: None,
            traline: Transition::default(),
            traarc: Transition::default(),
            prmarc: 0.0,
            isvtx: false,
            vtx: None,
            ismult: false,
            my_internal: false,
        }
    }

    pub fn from_pnt(pt: Pnt, u: f64, v: f64) -> Self {
        let mut p = Self::new();
        p.pt = pt;
        p.uparam = u;
        p.vparam = v;
        p
    }

    pub fn set_value(&mut self, pt: Pnt, u: f64, v: f64) {
        self.pt = pt;
        self.uparam = u;
        self.vparam = v;
    }

    #[inline]
    pub fn set_parameter(&mut self, para: f64) {
        self.paraline = para;
    }

    #[inline]
    pub fn set_vertex(&mut self, v: HVertexHandle) {
        self.isvtx = true;
        self.vtx = Some(v);
    }

    #[inline]
    pub fn set_arc(&mut self, a: HCurve2d, param: f64, tline: Transition, tarc: Transition) {
        self.onarc = true;
        self.arc = Some(a);
        self.prmarc = param;
        self.traline = tline;
        self.traarc = tarc;
    }

    #[inline]
    pub fn set_multiple(&mut self) {
        self.ismult = true;
    }

    #[inline]
    pub fn set_internal(&mut self) {
        self.my_internal = true;
    }

    #[inline]
    pub fn value(&self) -> Pnt {
        self.pt
    }

    #[inline]
    pub fn parameter_on_line(&self) -> f64 {
        self.paraline
    }

    #[inline]
    pub fn parameters(&self) -> (f64, f64) {
        (self.uparam, self.vparam)
    }

    #[inline]
    pub fn is_on_arc(&self) -> bool {
        self.onarc
    }

    #[inline]
    pub fn arc(&self) -> Result<&HCurve2d> {
        if !self.onarc {
            return Err(Error::DomainError("Contap_Point::Arc"));
        }
        self.arc.as_ref().ok_or(Error::DomainError("Contap_Point::Arc"))
    }

    #[inline]
    pub fn parameter_on_arc(&self) -> Result<f64> {
        if !self.onarc {
            return Err(Error::DomainError("Contap_Point::ParameterOnArc"));
        }
        Ok(self.prmarc)
    }

    #[inline]
    pub fn transition_on_line(&self) -> Result<&Transition> {
        if !self.onarc {
            return Err(Error::DomainError("Contap_Point::TransitionOnLine"));
        }
        Ok(&self.traline)
    }

    #[inline]
    pub fn transition_on_arc(&self) -> Result<&Transition> {
        if !self.onarc {
            return Err(Error::DomainError("Contap_Point::TransitionOnArc"));
        }
        Ok(&self.traarc)
    }

    #[inline]
    pub fn is_vertex(&self) -> bool {
        self.isvtx
    }

    #[inline]
    pub fn vertex(&self) -> Result<&HVertexHandle> {
        if !self.isvtx {
            return Err(Error::DomainError("Contap_Point::Vertex"));
        }
        self.vtx.as_ref().ok_or(Error::DomainError("Contap_Point::Vertex"))
    }

    #[inline]
    pub fn is_multiple(&self) -> bool {
        self.ismult
    }

    #[inline]
    pub fn is_internal(&self) -> bool {
        self.my_internal
    }
}

/// `Contap_Line`.
#[derive(Clone, Debug)]
pub struct ContapLine {
    pub trans: TypeTrans,
    pub curv: Option<LineOn2S>,
    pub svtx: Vec<ContapPoint>,
    pub thearc: Option<HCurve2d>,
    pub typ_l: IType,
    pub pt: Pnt,
    pub dir1: Dir,
    pub dir2: Dir,
    pub rad: f64,
}

impl Default for ContapLine {
    fn default() -> Self {
        Self::new()
    }
}

impl ContapLine {
    pub fn new() -> Self {
        Self {
            trans: TypeTrans::Undecided,
            curv: None,
            svtx: Vec::new(),
            thearc: None,
            typ_l: IType::Walking,
            pt: Pnt::new(0.0, 0.0, 0.0),
            dir1: Dir::from_xyz_unchecked(occt_gp::XYZ::new(0.0, 0.0, 1.0)),
            dir2: Dir::from_xyz_unchecked(occt_gp::XYZ::new(1.0, 0.0, 0.0)),
            rad: 0.0,
        }
    }

    pub fn clear(&mut self) {
        self.curv = None;
        self.svtx.clear();
        self.typ_l = IType::Walking;
    }

    pub fn reset_seq_of_vertex(&mut self) {
        self.svtx.clear();
    }

    pub fn set_line_on_2s(&mut self, l: LineOn2S) {
        self.curv = Some(l);
        self.typ_l = IType::Walking;
    }

    pub fn add_pnt(&mut self, p: PntOn2S) {
        if let Some(ref mut c) = self.curv {
            c.add(&p);
        }
    }

    pub fn set_line(&mut self, l: &Lin) {
        self.pt = *l.location();
        self.dir1 = *l.direction();
        self.typ_l = IType::Lin;
    }

    pub fn set_circle(&mut self, c: &Circ) {
        self.pt = *c.location();
        self.dir1 = *c.axis().direction();
        self.dir2 = *c.x_axis().direction();
        self.rad = c.radius();
        self.typ_l = IType::Circle;
    }

    pub fn set_arc(&mut self, a: HCurve2d) {
        self.thearc = Some(a);
        self.typ_l = IType::Restriction;
    }

    /// Insert vertex sorted by `parameter_on_line()` matching `Contap_Line::Add(Contap_Point)`.
    pub fn add_vertex(&mut self, p: ContapPoint) {
        let param = p.parameter_on_line();
        if let Some(pos) = self.svtx.iter().position(|v| param < v.parameter_on_line()) {
            self.svtx.insert(pos, p);
        } else {
            self.svtx.push(p);
        }
    }

    #[inline]
    pub fn nb_vertex(&self) -> usize {
        self.svtx.len()
    }

    /// 1-based vertex access matching OCCT.
    #[inline]
    pub fn vertex(&self, index_1based: usize) -> &ContapPoint {
        &self.svtx[index_1based - 1]
    }

    /// 1-based mutable vertex access matching OCCT.
    #[inline]
    pub fn vertex_mut(&mut self, index_1based: usize) -> &mut ContapPoint {
        &mut self.svtx[index_1based - 1]
    }

    #[inline]
    pub fn type_contour(&self) -> IType {
        self.typ_l
    }

    #[inline]
    pub fn nb_pnts(&self) -> usize {
        self.curv.as_ref().map_or(0, |c| c.nb_points() as usize)
    }

    /// 1-based point access matching OCCT.
    #[inline]
    pub fn point(&self, index_1based: usize) -> &PntOn2S {
        self.curv.as_ref().unwrap().value(index_1based as i32)
    }

    #[inline]
    pub fn line(&self) -> Result<Lin> {
        if self.typ_l != IType::Lin {
            return Err(Error::DomainError("Contap_Line::Line"));
        }
        Ok(Lin::new(occt_gp::Ax1::new(self.pt, self.dir1)))
    }

    #[inline]
    pub fn circle(&self) -> Result<Circ> {
        if self.typ_l != IType::Circle {
            return Err(Error::DomainError("Contap_Line::Circle"));
        }
        let ax2 = occt_gp::Ax2::new(self.pt, self.dir1, self.dir2)?;
        Ok(Circ::new(ax2, self.rad)?)
    }

    #[inline]
    pub fn arc(&self) -> Result<&HCurve2d> {
        if self.typ_l != IType::Restriction {
            return Err(Error::DomainError("Contap_Line::Arc"));
        }
        self.thearc.as_ref().ok_or(Error::DomainError("Contap_Line::Arc"))
    }

    #[inline]
    pub fn set_transition_on_s(&mut self, t: TypeTrans) {
        self.trans = t;
    }

    #[inline]
    pub fn transition_on_s(&self) -> TypeTrans {
        self.trans
    }
}
