//! Port of IntPatch_ImpImpIntersection.hxx/.lxx/.cxx (OCCT 8.0.2): intersection of two implicit (quadric or
//! torus) patches. Being written; see docs/intss/impimp.md.
//!
//! Layout (file-local OCCT functions by section):
//! - `mod.rs`: the class (Perform, SetQuad, accessors).
//! - `restrict.rs`: restriction post-processing (PutPointsOnLine, IntersectionWithAnArc, Recadre, MultiplePoint,
//!   PointOnSecondDom, FindLine, SingleLine, ProcessSegments, ProcessRLine, IsRLineGood).
//! - `analytic.rs`: IntPP, IntPCy, IntPSp, IntPCo, IntPTo, AdjustToSeam, SeamPosition, ProcessBounds, IntCySp,
//!   IntCyCo, ExploreCurve, IntCoCo, IntCoSp, IntSpSp, IntCyTo, IntCoTo, IntSpTo, IntToTo, TreatResultTorus.
//! - `cycy.rs`: cylinder/cylinder (ComputationMethods, WorkWithBoundaries, CyCyAnalyticalIntersect,
//!   CyCyNoGeometric, IntCyCy and their helpers).

/// IntPatch_ImpImpIntersection::IntStatus.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IntStatus {
    /// Good intersection result.
    Ok,
    /// The intersection curve is too long to be computed precisely (bug #26894).
    InfiniteSectionCurve,
    /// The algorithm could not finish correctly.
    Fail,
}

mod analytic;
mod api;
mod extpc;
mod restrict;
mod search;
pub(super) mod cycy;

use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::Surface;
use crate::intpatch::arc_function::ArcFunction;
use crate::intpatch::line::{IType, Line};
use crate::intpatch::point::Point;
use crate::intsurf::quadric::Quadric;
use crate::{Error, Result};
use occt_bnd::BndBox2d;
use occt_geom::SurfaceType;
use occt_gp::{elclib, elslib, precision, Pnt, Pnt2d};
use occt_topo::top_abs::State;
use std::f64::consts::PI;

/// IntPatch_ImpImpIntersection: intersection of two quadric (or torus) patches.
#[derive(Clone, Debug)]
pub struct ImpImpIntersection {
    my_done: IntStatus,
    empt: bool,
    tgte: bool,
    oppo: bool,
    spnt: Vec<Point>,
    slin: Vec<Line>,
}

impl Default for ImpImpIntersection {
    fn default() -> Self {
        ImpImpIntersection { my_done: IntStatus::Fail, empt: true, tgte: false, oppo: false, spnt: Vec::new(), slin: Vec::new() }
    }
}

/// SetQuad: the quadric of a surface and its type code (1 plane .. 5 torus, 0 otherwise).
fn set_quad(s: &Surface) -> Result<(SurfaceType, Quadric, i32)> {
    let t = s.get_type()?;
    let mut q = Quadric::default();
    let i = match t {
        SurfaceType::Plane => {
            q.set_plane(&s.plane()?);
            1
        }
        SurfaceType::Cylinder => {
            q.set_cylinder(&s.cylinder()?);
            2
        }
        SurfaceType::Cone => {
            q.set_cone(&s.cone()?);
            3
        }
        SurfaceType::Sphere => {
            q.set_sphere(&s.sphere()?);
            4
        }
        SurfaceType::Torus => {
            q.set_torus(&s.torus()?);
            5
        }
        _ => 0,
    };
    Ok((t, q, i))
}

impl ImpImpIntersection {
    pub fn new() -> Self {
        Self::default()
    }

    /// The constructor that performs. `Err` where OCCT throws (the object is then in the Fail state).
    pub fn with(
        s1: &Surface,
        d1: &mut TopolTool,
        s2: &Surface,
        d2: &mut TopolTool,
        tol_arc: f64,
        tol_tang: f64,
        is_req_to_keep_rline: bool,
    ) -> Result<Self> {
        let mut r = Self::default();
        r.perform(s1, d1, s2, d2, tol_arc, tol_tang, is_req_to_keep_rline)?;
        Ok(r)
    }

    /// Perform. `Err` where OCCT throws; GetStatus() is then Fail, as OCCT leaves it.
    pub fn perform(
        &mut self,
        s1: &Surface,
        d1: &mut TopolTool,
        s2: &Surface,
        d2: &mut TopolTool,
        tol_arc: f64,
        tol_tang: f64,
        is_req_to_keep_rline: bool,
    ) -> Result<()> {
        self.my_done = IntStatus::Fail;
        self.spnt.clear();
        self.slin.clear();
        self.empt = true;
        self.tgte = false;
        self.oppo = false;
        self.perform_impl(s1, d1, s2, d2, tol_arc, tol_tang, is_req_to_keep_rline)
    }

    fn perform_impl(
        &mut self,
        s1: &Surface,
        d1: &mut TopolTool,
        s2: &Surface,
        d2: &mut TopolTool,
        tol_arc: f64,
        tol_tang: f64,
        is_req_to_keep_rline: bool,
    ) -> Result<()> {
        let mut is_post_processing_required = true;
        let mut all1 = false;
        let mut all2 = false;
        let mut same_surf = false;
        let mut multpoint = false;
        let nosolon_s1;
        let nosolon_s2;
        let mut edg1 = Vec::new();
        let mut edg2 = Vec::new();
        let mut pnt1 = Vec::new();
        let mut pnt2 = Vec::new();
        let tolang = 1.0e-8;
        let mut b_empty = false;

        let (typs1, quad1, i_t1) = set_quad(s1)?;
        let (typs2, quad2, i_t2) = set_quad(s2)?;
        if i_t1 == 0 || i_t2 == 0 {
            return Err(Error::Construction("IntPatch_ImpImpIntersection::Perform"));
        }
        let b_reverse = i_t1 > i_t2;
        let i_tt = i_t1 * 10 + i_t2;
        let slin = &mut self.slin;
        let spnt = &mut self.spnt;
        let empt = &mut self.empt;

        let ok = match i_tt {
            11 => analytic::int_pp(&quad1, &quad2, tolang, tol_tang, &mut same_surf, slin)?,
            12 | 21 => {
                let a_s_cyl = if b_reverse { s1 } else { s2 };
                let vmin = a_s_cyl.first_v_parameter();
                let vmax = a_s_cyl.last_v_parameter();
                let h = if precision::is_negative_infinite(vmin) || precision::is_positive_infinite(vmax) {
                    0.0
                } else {
                    vmax - vmin
                };
                let r = analytic::int_pcy(&quad1, &quad2, tolang, tol_tang, b_reverse, empt, slin, h)?;
                b_empty = *empt;
                r
            }
            13 | 31 => {
                let r = analytic::int_pco(&quad1, &quad2, tolang, tol_tang, b_reverse, empt, &mut multpoint, slin, spnt)?;
                b_empty = *empt;
                r
            }
            14 | 41 => {
                let r = analytic::int_psp(&quad1, &quad2, tolang, tol_tang, b_reverse, empt, slin, spnt)?;
                b_empty = *empt;
                r
            }
            15 | 51 => {
                let r = analytic::int_pto(&quad1, &quad2, tol_tang, b_reverse, empt, slin)?;
                b_empty = *empt;
                r
            }
            22 => {
                let a_u1f = s1.first_u_parameter();
                let mut a_u1l = s1.last_u_parameter();
                let a_u2f = s2.first_u_parameter();
                let mut a_u2l = s2.last_u_parameter();
                let an_uperiod = 2.0 * PI;
                if a_u1l - a_u1f > an_uperiod {
                    a_u1l = a_u1f + an_uperiod;
                }
                if a_u2l - a_u2f > an_uperiod {
                    a_u2l = a_u2f + an_uperiod;
                }
                let mut box1 = BndBox2d::default();
                let mut box2 = BndBox2d::default();
                box1.add_pnt(&Pnt2d::new(a_u1f, s1.first_v_parameter()));
                box1.add_pnt(&Pnt2d::new(a_u1l, s1.last_v_parameter()));
                box2.add_pnt(&Pnt2d::new(a_u2f, s2.first_v_parameter()));
                box2.add_pnt(&Pnt2d::new(a_u2l, s2.last_v_parameter()));
                // the resolution is too big for a small radius: bound it
                let a2d_tol = 1.0e-4_f64.min(s1.u_resolution(tol_tang)?.min(s2.u_resolution(tol_tang)?));
                self.my_done = cycy::int_cy_cy(
                    &quad1,
                    &quad2,
                    tol_tang,
                    a2d_tol,
                    &box1,
                    &box2,
                    &mut self.empt,
                    &mut same_surf,
                    &mut multpoint,
                    &mut self.slin,
                    &mut self.spnt,
                )?;
                if self.my_done == IntStatus::Fail {
                    return Ok(());
                }
                b_empty = self.empt;
                if let Some(Line::W(_)) = self.slin.first() {
                    // no geometric solution
                    is_post_processing_required = false;
                }
                true
            }
            23 | 32 => {
                let r = analytic::int_cyco(&quad1, &quad2, tol_tang, b_reverse, empt, &mut multpoint, slin, spnt)?;
                b_empty = *empt;
                r
            }
            24 | 42 => {
                let r = analytic::int_cysp(&quad1, &quad2, tol_tang, b_reverse, empt, &mut multpoint, slin, spnt)?;
                b_empty = *empt;
                r
            }
            25 | 52 => {
                let r = analytic::int_cyto(&quad1, &quad2, tol_tang, b_reverse, empt, slin)?;
                b_empty = *empt;
                r
            }
            33 => {
                let r = analytic::int_coco(&quad1, &quad2, tol_tang, empt, &mut same_surf, &mut multpoint, slin, spnt)?;
                b_empty = *empt;
                r
            }
            34 | 43 => {
                let r = analytic::int_cosp(&quad1, &quad2, tol_tang, b_reverse, empt, &mut multpoint, slin, spnt)?;
                b_empty = *empt;
                r
            }
            // OCCT quirk kept: bEmpty is not updated for cone/torus
            35 | 53 => analytic::int_coto(&quad1, &quad2, tol_tang, b_reverse, empt, slin)?,
            44 => {
                let r = analytic::int_spsp(&quad1, &quad2, tol_tang, empt, &mut same_surf, slin, spnt)?;
                b_empty = *empt;
                r
            }
            45 | 54 => {
                let r = analytic::int_spto(&quad1, &quad2, tol_tang, b_reverse, empt, slin)?;
                b_empty = *empt;
                r
            }
            55 => {
                let r = analytic::int_toto(&quad1, &quad2, tol_tang, &mut same_surf, empt, slin)?;
                b_empty = *empt;
                r
            }
            _ => return Err(Error::Construction("IntPatch_ImpImpIntersection::Perform")),
        };
        if !ok {
            return Ok(());
        }

        if b_empty {
            if self.my_done == IntStatus::Fail {
                self.my_done = IntStatus::Ok;
            }
            return Ok(());
        }

        if is_post_processing_required {
            let mut afunc = ArcFunction::new();
            let mut solrst = search::SearchOnBoundaries::new();
            if !same_surf {
                let Some(r) = search::search_on_bounds(&mut afunc, &mut solrst, &quad2, s1, d1, tol_arc, tol_tang)? else {
                    return Ok(());
                };
                if r.all_arc_solution && typs1 == typs2 {
                    all1 = true;
                }
                nosolon_s1 = r.points.is_empty() && r.segments.is_empty();
                pnt1 = r.points;
                edg1 = r.segments;
                if nosolon_s1 && all1 {
                    // a face without restrictions
                    all1 = false;
                }
            } else {
                nosolon_s1 = true;
            }

            if !same_surf {
                let Some(r) = search::search_on_bounds(&mut afunc, &mut solrst, &quad1, s2, d2, tol_arc, tol_tang)? else {
                    return Ok(());
                };
                if r.all_arc_solution && typs1 == typs2 {
                    all2 = true;
                }
                nosolon_s2 = r.points.is_empty() && r.segments.is_empty();
                pnt2 = r.points;
                edg2 = r.segments;
                if nosolon_s2 && all2 {
                    all2 = false;
                }
            } else {
                nosolon_s2 = true;
            }

            if same_surf || (all1 && all2) {
                // perfectly "parallel" faces
                self.empt = false;
                self.tgte = true;
                self.slin.clear();
                self.spnt.clear();
                let ptreference = match typs1 {
                    SurfaceType::Plane => *s1.plane()?.location(),
                    SurfaceType::Cylinder => {
                        let c = s1.cylinder()?;
                        elslib::cylinder_value(0., 0., c.position(), c.radius())
                    }
                    SurfaceType::Sphere => {
                        let c = s1.sphere()?;
                        elslib::sphere_value(PI / 4., PI / 4., c.position(), c.radius())
                    }
                    SurfaceType::Cone => {
                        let c = s1.cone()?;
                        elslib::cone_value(0., 10., c.position(), c.ref_radius(), c.semi_angle())
                    }
                    SurfaceType::Torus => {
                        let c = s1.torus()?;
                        elslib::torus_value(0., 0., c.position(), c.major_radius(), c.minor_radius())
                    }
                    _ => Pnt::default(),
                };
                self.oppo = quad1.normale(&ptreference)?.dot(&quad2.normale(&ptreference)?) < 0.0;
                self.my_done = IntStatus::Ok;
                return Ok(());
            }

            if !nosolon_s1 || !nosolon_s2 {
                self.empt = false;
                // this is where the work starts
                restrict::put_points_on_line(s1, s2, &pnt1, &mut self.slin, true, d1, &quad1, &quad2, multpoint, tol_arc)?;
                restrict::put_points_on_line(s1, s2, &pnt2, &mut self.slin, false, d2, &quad2, &quad1, multpoint, tol_arc)?;
                if !edg1.is_empty() {
                    restrict::process_segments(&edg1, &mut self.slin, &quad1, &quad2, true, tol_arc)?;
                }
                if !edg2.is_empty() {
                    restrict::process_segments(&edg2, &mut self.slin, &quad1, &quad2, false, tol_arc)?;
                }
                if !edg1.is_empty() || !edg2.is_empty() {
                    restrict::process_rline(&mut self.slin, &quad1, &quad2, tol_arc, is_req_to_keep_rline)?;
                }
            } else {
                self.empt = self.slin.is_empty() && self.spnt.is_empty();
            }
        }

        // the single points must lie in both domains
        if !self.spnt.is_empty() {
            let mut kept = Vec::with_capacity(self.spnt.len());
            for ip in &self.spnt {
                let (u1, v1, u2, v2) = ip.parameters();
                let st1 = d1.classify(&Pnt2d::new(u1, v1), tol_arc, true);
                let st2 = d2.classify(&Pnt2d::new(u2, v2), tol_arc, true);
                if st1 != State::Out && st2 != State::Out {
                    kept.push(ip.clone());
                }
            }
            self.spnt = kept;
        }

        for l in self.slin.iter_mut() {
            match l.arc_type() {
                IType::Walking => {}
                _ => l.compute_vertex_parameters(tol_arc)?,
            }
        }

        // two vertices on the closed conics that have none
        for l in self.slin.iter_mut() {
            let typ = l.arc_type();
            if typ != IType::Circle && typ != IType::Ellipse {
                continue;
            }
            let Line::G(glin) = l else { continue };
            if glin.nb_vertex() != 0 {
                continue;
            }
            let p = if typ == IType::Circle {
                elclib::value_circ(0.0, &glin.circle()?)
            } else {
                elclib::value_elips(0.0, &glin.ellipse()?)
            };
            let (u1, v1) = quad1.parameters(&p);
            let (u2, v2) = quad2.parameters(&p);
            let mut point = Point::new();
            point.set_value_tol(&p, tol_arc, false);
            point.set_parameters(u1, v1, u2, v2);
            point.set_parameter(0.0);
            glin.add_vertex(&point);
            // OCCT evaluates the second vertex at parameter 0 too, and gives it the parameter 2*PI
            point.set_value_tol(&p, tol_arc, false);
            point.set_parameters(u1, v1, u2, v2);
            point.set_parameter(PI + PI);
            glin.add_vertex(&point);
        }
        self.my_done = IntStatus::Ok;
        Ok(())
    }

    /// IsDone()
    pub fn is_done(&self) -> bool {
        self.my_done != IntStatus::Fail
    }
    /// GetStatus()
    pub fn get_status(&self) -> IntStatus {
        self.my_done
    }
    fn check(&self) -> Result<()> {
        if !self.is_done() {
            return Err(Error::NotDone("IntPatch_ImpImpIntersection"));
        }
        Ok(())
    }
    /// IsEmpty(): NotDone when not done.
    pub fn is_empty(&self) -> Result<bool> {
        self.check()?;
        Ok(self.empt)
    }
    /// TangentFaces(): NotDone when not done.
    pub fn tangent_faces(&self) -> Result<bool> {
        self.check()?;
        Ok(self.tgte)
    }
    /// OppositeFaces(): NotDone when not done, DomainError unless TangentFaces().
    pub fn opposite_faces(&self) -> Result<bool> {
        self.check()?;
        if !self.tgte {
            return Err(Error::Domain("IntPatch_ImpImpIntersection::OppositeFaces"));
        }
        Ok(self.oppo)
    }
    /// NbPnts()
    pub fn nb_pnts(&self) -> Result<i32> {
        self.check()?;
        Ok(self.spnt.len() as i32)
    }
    /// Point(Index), 1-based.
    pub fn point(&self, index: i32) -> Result<&Point> {
        self.check()?;
        if index < 1 || index as usize > self.spnt.len() {
            return Err(Error::OutOfRange("IntPatch_ImpImpIntersection::Point"));
        }
        Ok(&self.spnt[index as usize - 1])
    }
    /// NbLines()
    pub fn nb_lines(&self) -> Result<i32> {
        self.check()?;
        Ok(self.slin.len() as i32)
    }
    /// Line(Index), 1-based.
    pub fn line(&self, index: i32) -> Result<&Line> {
        self.check()?;
        if index < 1 || index as usize > self.slin.len() {
            return Err(Error::OutOfRange("IntPatch_ImpImpIntersection::Line"));
        }
        Ok(&self.slin[index as usize - 1])
    }
    /// All lines (for callers that move them on).
    pub fn lines(&self) -> &[Line] {
        &self.slin
    }
    pub fn points(&self) -> &[Point] {
        &self.spnt
    }
}
