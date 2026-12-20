//! Port of IntPatch_IType.hxx, IntPatch_Line.hxx/.lxx/.cxx and IntPatch_PointLine.hxx/.cxx.
//!
//! OCCT's class tree (IntPatch_Line <- GLine, ALine, PointLine <- RLine, WLine) and its `Handle(IntPatch_Line)`
//! with `DownCast` become the closed enum [`Line`]; the data common to all lines (IntPatch_Line's members) is
//! [`LineBase`], which every line type derefs to. IntPatch_PointLine's static CurvatureRadiusOfIntersLine is the
//! free function [`curvature_radius_of_inters_line`].

use crate::adaptor::Surface;
use crate::intpatch::aline::ALine;
use crate::intpatch::gline::GLine;
use crate::intpatch::point::Point;
use crate::intpatch::rline::RLine;
use crate::intpatch::wline::WLine;
use crate::intsurf::{PntOn2S, Situation, TypeTrans};
use crate::{Error, Result};
use occt_gp::precision;

/// IntPatch_IType.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum IType {
    Lin = 0,
    Circle = 1,
    Ellipse = 2,
    Parabola = 3,
    Hyperbola = 4,
    Analytic = 5,
    Walking = 6,
    Restriction = 7,
}

/// Which IntPatch_Line constructor a line is built with: transitions (Tang, Trans1, Trans2), touch situations
/// (Tang, Situ1, Situ2) or neither (Tang).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LineTrans {
    Trans(TypeTrans, TypeTrans),
    Situ(Situation, Situation),
    Undecided,
}

/// IntPatch_Line's data (the protected `typ` included).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LineBase {
    pub(crate) typ: IType,
    tg: bool,
    ts1: TypeTrans,
    ts2: TypeTrans,
    sit1: Situation,
    sit2: Situation,
    us1: bool,
    vs1: bool,
    us2: bool,
    vs2: bool,
}

impl LineBase {
    /// The three IntPatch_Line constructors.
    pub fn new(typ: IType, tang: bool, trans: LineTrans) -> LineBase {
        let (ts1, ts2, sit1, sit2) = match trans {
            LineTrans::Trans(t1, t2) => (t1, t2, Situation::Unknown, Situation::Unknown),
            LineTrans::Situ(s1, s2) => (TypeTrans::Touch, TypeTrans::Touch, s1, s2),
            LineTrans::Undecided => (TypeTrans::Undecided, TypeTrans::Undecided, Situation::Unknown, Situation::Unknown),
        };
        LineBase { typ, tg: tang, ts1, ts2, sit1, sit2, us1: false, vs1: false, us2: false, vs2: false }
    }
    /// SetValue(Uiso1, Viso1, Uiso2, Viso2)
    pub fn set_value(&mut self, uiso1: bool, viso1: bool, uiso2: bool, viso2: bool) {
        self.us1 = uiso1;
        self.vs1 = viso1;
        self.us2 = uiso2;
        self.vs2 = viso2;
    }
    #[inline]
    pub fn arc_type(&self) -> IType {
        self.typ
    }
    #[inline]
    pub fn is_tangent(&self) -> bool {
        self.tg
    }
    #[inline]
    pub fn transition_on_s1(&self) -> TypeTrans {
        self.ts1
    }
    #[inline]
    pub fn transition_on_s2(&self) -> TypeTrans {
        self.ts2
    }
    /// SituationS1: DomainError unless TransitionOnS1 is Touch (inline throw).
    pub fn situation_s1(&self) -> Result<Situation> {
        if self.ts1 != TypeTrans::Touch {
            return Err(Error::Domain("IntPatch_Line::SituationS1"));
        }
        Ok(self.sit1)
    }
    pub fn situation_s2(&self) -> Result<Situation> {
        if self.ts2 != TypeTrans::Touch {
            return Err(Error::Domain("IntPatch_Line::SituationS2"));
        }
        Ok(self.sit2)
    }
    /// The stored situations whatever the transitions (for dumps and comparisons).
    pub fn raw_situations(&self) -> (Situation, Situation) {
        (self.sit1, self.sit2)
    }
    #[inline]
    pub fn is_u_iso_on_s1(&self) -> bool {
        self.us1
    }
    #[inline]
    pub fn is_v_iso_on_s1(&self) -> bool {
        self.vs1
    }
    #[inline]
    pub fn is_u_iso_on_s2(&self) -> bool {
        self.us2
    }
    #[inline]
    pub fn is_v_iso_on_s2(&self) -> bool {
        self.vs2
    }
}

macro_rules! deref_base {
    ($t:ty) => {
        impl std::ops::Deref for $t {
            type Target = $crate::intpatch::line::LineBase;
            fn deref(&self) -> &$crate::intpatch::line::LineBase {
                &self.base
            }
        }
        impl std::ops::DerefMut for $t {
            fn deref_mut(&mut self) -> &mut $crate::intpatch::line::LineBase {
                &mut self.base
            }
        }
    };
}
pub(crate) use deref_base;

/// Handle(IntPatch_Line): one of the four concrete line kinds.
#[derive(Clone, Debug)]
pub enum Line {
    G(GLine),
    A(ALine),
    R(RLine),
    W(WLine),
}

macro_rules! each {
    ($s:expr, $l:ident => $e:expr) => {
        match $s {
            Line::G($l) => $e,
            Line::A($l) => $e,
            Line::R($l) => $e,
            Line::W($l) => $e,
        }
    };
}

impl std::ops::Deref for Line {
    type Target = LineBase;
    fn deref(&self) -> &LineBase {
        each!(self, l => &l.base)
    }
}
impl std::ops::DerefMut for Line {
    fn deref_mut(&mut self) -> &mut LineBase {
        each!(self, l => &mut l.base)
    }
}

impl From<GLine> for Line {
    fn from(l: GLine) -> Line {
        Line::G(l)
    }
}
impl From<ALine> for Line {
    fn from(l: ALine) -> Line {
        Line::A(l)
    }
}
impl From<RLine> for Line {
    fn from(l: RLine) -> Line {
        Line::R(l)
    }
}
impl From<WLine> for Line {
    fn from(l: WLine) -> Line {
        Line::W(l)
    }
}

impl Line {
    #[inline]
    pub fn base(&self) -> &LineBase {
        self
    }
    pub fn nb_vertex(&self) -> i32 {
        each!(self, l => l.nb_vertex())
    }
    /// Vertex(Index), 1-based (panics out of range, where OCCT's release build reads out of bounds).
    pub fn vertex(&self, index: i32) -> &Point {
        each!(self, l => l.vertex(index))
    }
    /// ChangeVertex(Index) (GLine has none in OCCT; given here for symmetry).
    pub fn vertex_mut(&mut self, index: i32) -> &mut Point {
        each!(self, l => l.vertex_mut(index))
    }
    pub fn vertices(&self) -> &[Point] {
        each!(self, l => l.vertices())
    }
    pub fn has_first_point(&self) -> bool {
        each!(self, l => l.has_first_point())
    }
    pub fn has_last_point(&self) -> bool {
        each!(self, l => l.has_last_point())
    }
    pub fn first_point(&self) -> Result<&Point> {
        each!(self, l => l.first_point())
    }
    pub fn last_point(&self) -> Result<&Point> {
        each!(self, l => l.last_point())
    }
    /// The raw first/last vertex indices (OCCT's indf, indl), whatever HasFirstPoint/HasLastPoint say.
    pub fn first_last_indices(&self) -> (i32, i32) {
        each!(self, l => l.first_last_indices())
    }
    /// ComputeVertexParameters(Tol) of the concrete line.
    pub fn compute_vertex_parameters(&mut self, tol: f64) -> Result<()> {
        match self {
            Line::G(l) => {
                l.compute_vertex_parameters(tol);
                Ok(())
            }
            Line::A(l) => l.compute_vertex_parameters(tol),
            Line::R(l) => {
                l.compute_vertex_parameters(tol);
                Ok(())
            }
            Line::W(l) => l.compute_vertex_parameters(tol),
        }
    }
    /// IsKind(IntPatch_PointLine)
    pub fn is_point_line(&self) -> bool {
        matches!(self, Line::R(_) | Line::W(_))
    }
    /// NbPnts of a point line (RLine, WLine); TypeMismatch otherwise, DomainError for an RLine without polygon.
    pub fn nb_pnts(&self) -> Result<i32> {
        match self {
            Line::R(l) => l.nb_pnts(),
            Line::W(l) => Ok(l.nb_pnts()),
            _ => Err(Error::TypeMismatch("IntPatch_PointLine")),
        }
    }
    /// Point(Index) of a point line.
    pub fn point(&self, index: i32) -> Result<&PntOn2S> {
        match self {
            Line::R(l) => l.point(index),
            Line::W(l) => Ok(l.point(index)),
            _ => Err(Error::TypeMismatch("IntPatch_PointLine")),
        }
    }

    pub fn as_gline(&self) -> Option<&GLine> {
        if let Line::G(l) = self {
            Some(l)
        } else {
            None
        }
    }
    pub fn as_gline_mut(&mut self) -> Option<&mut GLine> {
        if let Line::G(l) = self {
            Some(l)
        } else {
            None
        }
    }
    pub fn as_aline(&self) -> Option<&ALine> {
        if let Line::A(l) = self {
            Some(l)
        } else {
            None
        }
    }
    pub fn as_aline_mut(&mut self) -> Option<&mut ALine> {
        if let Line::A(l) = self {
            Some(l)
        } else {
            None
        }
    }
    pub fn as_rline(&self) -> Option<&RLine> {
        if let Line::R(l) = self {
            Some(l)
        } else {
            None
        }
    }
    pub fn as_rline_mut(&mut self) -> Option<&mut RLine> {
        if let Line::R(l) = self {
            Some(l)
        } else {
            None
        }
    }
    pub fn as_wline(&self) -> Option<&WLine> {
        if let Line::W(l) = self {
            Some(l)
        } else {
            None
        }
    }
    pub fn as_wline_mut(&mut self) -> Option<&mut WLine> {
        if let Line::W(l) = self {
            Some(l)
        } else {
            None
        }
    }
}

/// IntPatch_PointLine::CurvatureRadiusOfIntersLine: the curvature radius of the intersection curve of `s1` and
/// `s2` at `uv`; -1 when it cannot be computed (tangent surfaces), Precision::Infinite() for a straight curve.
pub fn curvature_radius_of_inters_line(s1: &Surface, s2: &Surface, uv: &PntOn2S) -> Result<f64> {
    let a_small_value = 1.0 / precision::infinite();
    let a_sq_small_value = a_small_value * a_small_value;

    let (u1, v1, u2, v2) = uv.parameters();
    let d1 = s1.d2(u1, v1)?;
    let d2 = s2.d2(u2, v2)?;

    let n1 = d1.d1u.crossed(&d1.d1v);
    let n2 = d2.d1u.crossed(&d2.d1v);
    let c_tan = n1.crossed(&n2);
    let sq_magn_f_der = c_tan.square_magnitude();
    if sq_magn_f_der < 1.0e-8 {
        return Ok(-1.0);
    }

    let (du_s1, dv_s1, du_s2, dv_s2);
    {
        let mut sq_n_magn = n1.square_magnitude();
        let mut tg_u = c_tan.crossed(&d1.d1u);
        let mut tg_v = c_tan.crossed(&d1.d1v);
        let mut delta_u = tg_v.square_magnitude() / sq_n_magn;
        let mut delta_v = tg_u.square_magnitude() / sq_n_magn;
        du_s1 = delta_u.sqrt().copysign(tg_v.dot(&n1));
        dv_s1 = -delta_v.sqrt().copysign(tg_u.dot(&n1));

        sq_n_magn = n2.square_magnitude();
        tg_u.set_xyz(c_tan.crossed(&d2.d1u).xyz());
        tg_v.set_xyz(c_tan.crossed(&d2.d1v).xyz());
        delta_u = tg_v.square_magnitude() / sq_n_magn;
        delta_v = tg_u.square_magnitude() / sq_n_magn;
        du_s2 = delta_u.sqrt().copysign(tg_v.dot(&n2));
        dv_s2 = -delta_v.sqrt().copysign(tg_u.dot(&n2));
    }

    let a = n1.dot(&n1);
    let b = n1.dot(&n2);
    let c = n2.dot(&n2);
    let det_syst = b * b - a * c;
    if det_syst.abs() < a_small_value {
        return Ok(-1.0);
    }

    let f1 = du_s1 * du_s1 * d1.d2u.dot(&n1) + 2.0 * du_s1 * dv_s1 * d1.d2uv.dot(&n1) + dv_s1 * dv_s1 * d1.d2v.dot(&n1);
    let f2 = du_s2 * du_s2 * d2.d2u.dot(&n2) + 2.0 * du_s2 * dv_s2 * d2.d2uv.dot(&n2) + dv_s2 * dv_s2 * d2.d2v.dot(&n2);

    // (F1*C - F2*B)/Det * N1 + (A*F2 - F1*B)/Det * N2, as gp_Vec operator* and operator+.
    let c_norm = n1 * ((f1 * c - f2 * b) / det_syst) + n2 * ((a * f2 - f1 * b) / det_syst);
    let sq_magn_s_der = c_norm.cross_square_magnitude(&c_tan);
    if sq_magn_s_der < a_sq_small_value {
        return Ok(precision::infinite());
    }
    let fact_sq_rad = sq_magn_f_der * sq_magn_f_der * sq_magn_f_der / sq_magn_s_der;
    Ok(fact_sq_rad.sqrt())
}
