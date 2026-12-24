//! Port of IntPatch_Intersection.hxx/.lxx/.cxx (OCCT 8.0.2): the surface/surface intersection dispatcher. It sorts
//! the pair into quadric/quadric (IntPatch_ImpImpIntersection, then IntPatch_ALineToWLine and the WLine joins),
//! quadric/parametric (IntPatch_ImpPrmIntersection) and parametric/parametric (IntPatch_PrmPrmIntersection), with
//! the cone/torus TreatAsBiParametric rule, the trimming of infinite surfaces and the final WLine purge.
//! See docs/intss/inter.md.
//!
//! Layout: `mod.rs` the class; `infinite.rs` the FUN_* helpers for infinite surfaces, CheckSingularPoints,
//! DefineUVMaxStep and PrepareSurfaces; `engines.rs` the calls into PrmPrm and ImpPrm.

mod engines;
mod infinite;

pub use infinite::{check_singular_points, define_uv_max_step, prepare_surfaces};

use crate::adaptor::topol_tool::TopolTool;
use crate::adaptor::Surface;
use crate::intpatch::aline_to_wline::ALineToWLine;
use crate::intpatch::gline::GLine;
use crate::intpatch::impimp::{ImpImpIntersection, IntStatus};
use crate::intpatch::line::{IType, Line, LineTrans};
use crate::intpatch::point::Point;
use crate::intpatch::wline_tool;
use crate::intsurf::PntOn2S;
use crate::{Error, Result};
use engines::EngineOut;
use occt_bnd::BndBox2d;
use occt_geom::SurfaceType;
use occt_gp::{precision, Ax1, Dir, Lin, Pln, Pnt};
use std::f64::consts::FRAC_PI_2;

/// Which algorithm the last Perform ran (not in OCCT: for tests and statistics).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Path {
    #[default]
    None,
    /// GeomGeomPerfom (IntPatch_ImpImpIntersection).
    GeomGeom,
    /// GeomParamPerfom (IntPatch_ImpPrmIntersection).
    GeomParam,
    /// ParamParamPerfom (IntPatch_PrmPrmIntersection), also GeomGeomPerfom's fallback.
    ParamParam,
    /// FUN_PL_Intersection's straight lines (two infinite surfaces with collinear isos).
    Collinear,
    /// The self-intersection Perform.
    SelfInt,
}

/// IntPatch_Intersection.
#[derive(Clone, Debug)]
pub struct Intersection {
    path: Path,
    done: bool,
    empt: bool,
    tgte: bool,
    oppo: bool,
    spnt: Vec<Point>,
    slin: Vec<Line>,
    my_tol_arc: f64,
    my_tol_tang: f64,
    my_uv_max_step: f64,
    my_fleche: f64,
    my_is_start_pnt: bool,
    my_u1_start: f64,
    my_v1_start: f64,
    my_u2_start: f64,
    my_v2_start: f64,
}

impl Default for Intersection {
    fn default() -> Self {
        Intersection {
            path: Path::None,
            done: false,
            empt: true,
            tgte: false,
            oppo: false,
            spnt: Vec::new(),
            slin: Vec::new(),
            my_tol_arc: 0.0,
            my_tol_tang: 0.0,
            my_uv_max_step: 0.0,
            my_fleche: 0.0,
            my_is_start_pnt: false,
            my_u1_start: 0.0,
            my_v1_start: 0.0,
            my_u2_start: 0.0,
            my_v2_start: 0.0,
        }
    }
}

/// Which Perform overload classifies the pair: their cone/torus rules differ slightly.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Overload {
    /// Perform(S1, D1, S2, D2, TolArc, TolTang, isGeomInt, ...)
    Plain,
    /// Perform(S1, D1, S2, D2, TolArc, TolTang, ListOfPnts, isGeomInt, ...)
    WithPoints,
}

/// gp_Ax1() (origin, Z): OCCT's default-constructed `aCTAx`, `aGeomAx`.
fn ax1_default() -> Ax1 {
    Ax1::new(Pnt::new(0., 0., 0.), Dir::DZ)
}

fn quadric(t: SurfaceType) -> bool {
    matches!(t, SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Sphere | SurfaceType::Cone)
}

impl Intersection {
    /// IntPatch_Intersection()
    pub fn new() -> Self {
        Self::default()
    }

    /// IntPatch_Intersection(S1, D1, S2, D2, TolArc, TolTang). The clamped tolerances are overwritten by Perform,
    /// which stores the arguments as given (OCCT does the same).
    pub fn with<'a>(
        s1: &'a Surface,
        d1: &mut TopolTool<'a>,
        s2: &'a Surface,
        d2: &mut TopolTool<'a>,
        tol_arc: f64,
        tol_tang: f64,
    ) -> Result<Self> {
        let mut r = Self::new();
        r.my_tol_arc = tol_arc.clamp(1e-8, 0.5);
        r.my_tol_tang = tol_tang.clamp(1e-8, 0.5);
        r.perform(s1, d1, s2, d2, tol_arc, tol_tang, true, false, true)?;
        Ok(r)
    }

    /// IntPatch_Intersection(S1, D1, TolArc, TolTang): self-intersection.
    pub fn with_self(s1: &Surface, d1: &mut TopolTool, tol_arc: f64, tol_tang: f64) -> Result<Self> {
        let mut r = Self::new();
        r.my_tol_arc = tol_arc;
        r.my_tol_tang = tol_tang;
        r.perform_self(s1, d1, tol_arc, tol_tang)?;
        Ok(r)
    }

    /// SetTolerances(TolArc, TolTang, UVMaxStep, Fleche), with OCCT's clamping.
    #[allow(clippy::manual_clamp)]
    pub fn set_tolerances(&mut self, tol_arc: f64, tol_tang: f64, uv_max_step: f64, fleche: f64) {
        self.my_tol_arc = tol_arc;
        self.my_tol_tang = tol_tang;
        self.my_uv_max_step = uv_max_step;
        self.my_fleche = fleche;
        if self.my_tol_arc < 1e-8 {
            self.my_tol_arc = 1e-8;
        }
        if self.my_tol_tang < 1e-8 {
            self.my_tol_tang = 1e-8;
        }
        if self.my_tol_arc > 0.5 {
            self.my_tol_arc = 0.5;
        }
        if self.my_tol_tang > 0.5 {
            self.my_tol_tang = 0.5;
        }
        if self.my_fleche < 1.0e-3 {
            self.my_fleche = 1e-3;
        }
        if self.my_fleche > 10. {
            self.my_fleche = 10.;
        }
        if self.my_uv_max_step > 0.5 {
            self.my_uv_max_step = 0.5;
        }
    }

    fn reset(&mut self, done: bool) {
        self.path = Path::None;
        self.done = done;
        self.spnt.clear();
        self.slin.clear();
        self.empt = true;
        self.tgte = false;
        self.oppo = false;
    }

    /// Perform(S1, D1, TolArc, TolTang): self-intersection. Quadrics have none; an extrusion has none when its
    /// projected basis curve does not cross itself (that test needs Geom2dInt_GInter on one curve, not in
    /// occt-int2d: `Err(NotImplemented)`); the other kinds go to IntPatch_PrmPrmIntersection.
    pub fn perform_self(&mut self, s1: &Surface, d1: &mut TopolTool, tol_arc: f64, tol_tang: f64) -> Result<()> {
        self.my_tol_arc = tol_arc;
        self.my_tol_tang = tol_tang;
        if self.my_fleche == 0.0 {
            self.my_fleche = 0.01;
        }
        if self.my_uv_max_step == 0.0 {
            self.my_uv_max_step = 0.01;
        }
        self.reset(true);
        self.path = Path::SelfInt;
        match s1.get_type()? {
            SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Sphere | SurfaceType::Cone | SurfaceType::Torus => {
                return Ok(())
            }
            SurfaceType::SurfaceOfExtrusion if !extrusion_profile_crosses_itself(s1)? => return Ok(()),
            _ => {}
        }
        let r = engines::prmprm_self(s1, d1, tol_tang, tol_arc, self.my_fleche, self.my_uv_max_step)?;
        if r.done {
            self.done = true;
            self.tgte = false;
            self.empt = r.empty;
            self.slin.extend(r.lines);
        }
        Ok(())
    }

    /// The cone/torus rules and the surface kinds: (typs1, typs2, ts1, ts2) after TreatAsBiParametric.
    fn classify(
        s1: &Surface,
        d1: &TopolTool,
        s2: &Surface,
        d2: &TopolTool,
        tol_tang: f64,
        ov: Overload,
    ) -> Result<(SurfaceType, SurfaceType, i32, i32)> {
        let mut typs1 = s1.get_type()?;
        let mut typs2 = s2.get_type()?;
        let mut treat_as_bi_parametric = false;
        let mut b_geom_geom = 0;
        let is_ct = |t: SurfaceType| t == SurfaceType::Cone || t == SurfaceType::Torus;
        if is_ct(typs1) || is_ct(typs2) {
            let mut ct_ax = ax1_default();
            let (ct_surf, geom_surf) = if is_ct(typs1) { (s1, s2) } else { (s2, s1) };
            let ct_type = ct_surf.get_type()?;
            let mut to_check = false;
            if typs1 == SurfaceType::Cone || typs2 == SurfaceType::Cone {
                let con1 = if ct_type == SurfaceType::Cone { ct_surf.cone()? } else { geom_surf.cone()? };
                let a1 = con1.semi_angle().abs();
                to_check = (a1 < 0.02) || (a1 > 1.55);
                if typs1 == typs2 {
                    let con2 = geom_surf.cone()?;
                    let a2 = con2.semi_angle().abs();
                    to_check = to_check || (a2 < 0.02) || (a2 > 1.55);
                    if a1 > 1.55 && a2 > 1.55 {
                        // quasi-planes: if same domain, treat as canonic
                        let (ax_1, ax_2) = (*con1.axis(), *con2.axis());
                        if ax_1.is_parallel(&ax_2, precision::angular()) {
                            let (apex1, apex2) = (con1.apex(), con2.apex());
                            let plan1 = Pln::from_pnt_dir(apex1, *ax_1.direction());
                            if plan1.distance(&apex2) <= precision::confusion() {
                                to_check = false;
                            }
                        }
                    }
                }
                treat_as_bi_parametric = to_check;
                if ct_type == SurfaceType::Cone {
                    ct_ax = *con1.axis();
                }
            }
            if typs1 == SurfaceType::Torus || typs2 == SurfaceType::Torus {
                let tor1 = if ct_type == SurfaceType::Torus { ct_surf.torus()? } else { geom_surf.torus()? };
                to_check = tor1.major_radius() > tor1.minor_radius();
                if typs1 == typs2 {
                    let tor2 = geom_surf.torus()?;
                    to_check = match ov {
                        Overload::Plain => tor2.major_radius() > tor2.minor_radius(),
                        Overload::WithPoints => {
                            (to_check && (tor2.major_radius() > tor2.minor_radius()))
                                || ((tor1.major_radius() - tor2.major_radius()).abs() < tol_tang
                                    && (tor1.minor_radius() - tor2.minor_radius()).abs() < tol_tang)
                        }
                    };
                }
                if ct_type == SurfaceType::Torus {
                    ct_ax = *tor1.axis();
                }
            }
            if to_check {
                let l1 = Lin::new(ct_ax);
                let mut geom_ax = ax1_default();
                match geom_surf.get_type()? {
                    SurfaceType::Plane => {
                        let pl = geom_surf.plane()?;
                        geom_ax = *pl.axis();
                        if ct_type == SurfaceType::Cone {
                            b_geom_geom = 1;
                            if ct_surf.cone()?.semi_angle().abs() < 0.02 {
                                let ps = ct_ax.direction().dot(geom_ax.direction()).abs();
                                if ps < 0.015 {
                                    b_geom_geom = 0;
                                }
                            }
                        } else if ct_ax.is_parallel(&geom_ax, precision::angular())
                            || (ct_ax.is_normal(&geom_ax, precision::angular())
                                && (pl.distance(ct_ax.location()) < precision::confusion()))
                        {
                            b_geom_geom = 1;
                        }
                        to_check = false;
                    }
                    SurfaceType::Sphere => {
                        if l1.distance(geom_surf.sphere()?.location()) < precision::confusion() {
                            b_geom_geom = 1;
                        }
                        to_check = false;
                    }
                    SurfaceType::Cylinder => geom_ax = *geom_surf.cylinder()?.axis(),
                    SurfaceType::Cone => geom_ax = *geom_surf.cone()?.axis(),
                    SurfaceType::Torus => geom_ax = *geom_surf.torus()?.axis(),
                    _ => to_check = false,
                }
                if to_check
                    && ct_ax.is_parallel(&geom_ax, precision::angular())
                    && (l1.distance(geom_ax.location()) <= precision::confusion())
                {
                    b_geom_geom = 1;
                }
                if b_geom_geom == 1 {
                    treat_as_bi_parametric = false;
                }
            }
        }
        if d1.domain_is_infinite() || d2.domain_is_infinite() {
            treat_as_bi_parametric = false;
        }
        if treat_as_bi_parametric {
            match ov {
                Overload::Plain if typs1 == SurfaceType::Cone && typs2 == SurfaceType::Plane => {
                    typs1 = SurfaceType::BezierSurface; // Imp-Prm
                }
                Overload::Plain if typs1 == SurfaceType::Plane && typs2 == SurfaceType::Cone => {
                    typs2 = SurfaceType::BezierSurface; // Imp-Prm
                }
                _ => {
                    typs1 = SurfaceType::BezierSurface;
                    typs2 = SurfaceType::BezierSurface;
                }
            }
        }
        let kind = |t: SurfaceType| {
            if quadric(t) {
                1
            } else if t == SurfaceType::Torus {
                b_geom_geom
            } else {
                0
            }
        };
        Ok((typs1, typs2, kind(typs1), kind(typs2)))
    }

    fn start_perform(&mut self, tol_arc: f64, tol_tang: f64) {
        self.my_tol_arc = tol_arc;
        self.my_tol_tang = tol_tang;
        if self.my_fleche <= precision::p_confusion() {
            self.my_fleche = 0.01;
        }
        if self.my_uv_max_step <= precision::p_confusion() {
            self.my_uv_max_step = 0.01;
        }
        self.reset(false);
    }

    /// Perform(S1, D1, S2, D2, TolArc, TolTang, isGeomInt, theIsReqToKeepRLine, theIsReqToPostWLProc).
    #[allow(clippy::too_many_arguments)]
    pub fn perform<'a>(
        &mut self,
        s1: &'a Surface,
        d1: &mut TopolTool<'a>,
        s2: &'a Surface,
        d2: &mut TopolTool<'a>,
        tol_arc: f64,
        tol_tang: f64,
        is_geom_int: bool,
        is_req_to_keep_rline: bool,
        is_req_to_post_wl_proc: bool,
    ) -> Result<()> {
        self.start_perform(tol_arc, tol_tang);
        let (typs1, typs2, ts1, ts2) = Self::classify(s1, d1, s2, d2, tol_tang, Overload::Plain)?;
        // Geom - Geom
        if ts1 == ts2 && ts1 == 1 {
            let mut list = Vec::new();
            if is_geom_int {
                self.geom_geom_perform(s1, d1, s2, d2, tol_arc, tol_tang, &mut list, typs1, typs2, is_req_to_keep_rline)?;
            } else {
                self.param_param_perform(s1, d1, s2, d2, tol_arc, tol_tang, &mut list, typs1, typs2)?;
            }
        }
        // Geom - Param
        if ts1 != ts2 {
            self.geom_param_perform(s1, d1, s2, d2, ts1 == 0, typs1, typs2)?;
        }
        // Param - Param
        if ts1 == ts2 && ts1 == 0 {
            let mut list = Vec::new();
            self.param_param_perform(s1, d1, s2, d2, tol_arc, tol_tang, &mut list, typs1, typs2)?;
        }
        if !is_req_to_post_wl_proc {
            return Ok(());
        }
        self.purge_wlines(s1, d1, s2, d2)
    }

    /// Perform(S1, D1, S2, D2, TolArc, TolTang, ListOfPnts, isGeomInt, theIsReqToKeepRLine,
    /// theIsReqToPostWLProc): the start points in `list` go to IntPatch_PrmPrmIntersection.
    #[allow(clippy::too_many_arguments)]
    pub fn perform_with_points<'a>(
        &mut self,
        s1: &'a Surface,
        d1: &mut TopolTool<'a>,
        s2: &'a Surface,
        d2: &mut TopolTool<'a>,
        tol_arc: f64,
        tol_tang: f64,
        list: &mut Vec<PntOn2S>,
        is_geom_int: bool,
        is_req_to_keep_rline: bool,
        is_req_to_post_wl_proc: bool,
    ) -> Result<()> {
        self.start_perform(tol_arc, tol_tang);
        let (typs1, typs2, ts1, ts2) = Self::classify(s1, d1, s2, d2, tol_tang, Overload::WithPoints)?;
        if !is_geom_int {
            self.param_param_perform(s1, d1, s2, d2, tol_arc, tol_tang, list, typs1, typs2)?;
        } else if ts1 != ts2 {
            self.geom_param_perform(s1, d1, s2, d2, ts1 == 0, typs1, typs2)?;
        } else if ts1 == 0 {
            self.param_param_perform(s1, d1, s2, d2, tol_arc, tol_tang, list, typs1, typs2)?;
        } else if ts1 == 1 {
            self.geom_geom_perform(s1, d1, s2, d2, tol_arc, tol_tang, list, typs1, typs2, is_req_to_keep_rline)?;
        }
        if !is_req_to_post_wl_proc {
            return Ok(());
        }
        self.purge_wlines(s1, d1, s2, d2)
    }

    /// Perform(S1, D1, S2, D2, U1, V1, U2, V2, TolArc, TolTang): with a start point. With a quadric on either side
    /// this is the plain Perform with the start point handed to ImpPrm, and the purge runs a second time.
    #[allow(clippy::too_many_arguments)]
    pub fn perform_start<'a>(
        &mut self,
        s1: &'a Surface,
        d1: &mut TopolTool<'a>,
        s2: &'a Surface,
        d2: &mut TopolTool<'a>,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        tol_arc: f64,
        tol_tang: f64,
    ) -> Result<()> {
        self.my_tol_arc = tol_arc;
        self.my_tol_tang = tol_tang;
        if self.my_fleche == 0.0 {
            self.my_fleche = 0.01;
        }
        if self.my_uv_max_step == 0.0 {
            self.my_uv_max_step = 0.01;
        }
        self.reset(false);
        if quadric(s1.get_type()?) || quadric(s2.get_type()?) {
            self.my_is_start_pnt = true;
            self.my_u1_start = u1;
            self.my_v1_start = v1;
            self.my_u2_start = u2;
            self.my_v2_start = v2;
            let r = self.perform(s1, d1, s2, d2, tol_arc, tol_tang, true, false, true);
            self.my_is_start_pnt = false;
            r?;
        } else {
            self.path = Path::ParamParam;
            let (fl, st) = (self.my_fleche, self.my_uv_max_step);
            let r = engines::prmprm_start(s1, d1, s2, d2, [u1, v1, u2, v2], tol_tang, tol_arc, fl, st)?;
            if r.done {
                self.done = true;
                self.tgte = false;
                self.empt = r.empty;
                self.slin.extend(r.lines);
            }
        }
        self.purge_wlines(s1, d1, s2, d2)
    }

    /// The final loop of Perform: every WLine that allows purging is replaced by
    /// IntPatch_WLineTool::ComputePurgedWLine's result when there is one.
    fn purge_wlines(&mut self, s1: &Surface, d1: &TopolTool, s2: &Surface, d2: &TopolTool) -> Result<()> {
        for i in 0..self.slin.len() {
            let Line::W(w) = &self.slin[i] else { continue };
            if !w.is_purging_allowed() {
                continue;
            }
            if let Some(rw) = wline_tool::compute_purged_wline(w, s1, s2, d1, d2)? {
                self.slin[i] = Line::W(rw);
            }
        }
        Ok(())
    }

    /// The lines of an engine, the non-walking ones first, then the walking ones (OCCT's two passes).
    fn append_sorted(&mut self, lines: Vec<Line>) {
        let (walk, other): (Vec<Line>, Vec<Line>) = lines.into_iter().partition(|l| l.arc_type() == IType::Walking);
        self.slin.extend(other);
        self.slin.extend(walk);
    }

    /// The GLines of FUN_PL_Intersection's points (ParamParamPerfom / GeomParamPerfom on two infinite domains).
    fn collinear_lines(&mut self, sop: &[Pnt], v: &occt_gp::Vec3) -> Result<()> {
        self.path = Path::Collinear;
        if !sop.is_empty() {
            for p in sop {
                let gl = GLine::from_lin(&infinite::lin(p, v)?, false, LineTrans::Undecided)?;
                self.slin.push(Line::G(gl));
            }
            self.done = true;
        } else {
            self.done = false;
        }
        Ok(())
    }

    /// ParamParamPerfom.
    #[allow(clippy::too_many_arguments)]
    fn param_param_perform<'a>(
        &mut self,
        s1: &'a Surface,
        d1: &mut TopolTool<'a>,
        s2: &'a Surface,
        d2: &mut TopolTool<'a>,
        tol_arc: f64,
        tol_tang: f64,
        list: &mut Vec<PntOn2S>,
        typs1: SurfaceType,
        typs2: SurfaceType,
    ) -> Result<()> {
        self.path = Path::ParamParam;
        let (fl, st) = (self.my_fleche, self.my_uv_max_step);
        let (inf1, inf2) = (d1.domain_is_infinite(), d2.domain_is_infinite());
        let r: EngineOut = if !inf1 && !inf2 {
            engines::prmprm(s1, d1, s2, d2, tol_tang, tol_arc, fl, st, Some(list))?
        } else if inf1 ^ inf2 {
            if inf1 {
                let (pmin, pmax) = infinite::get_min_max_xyz_pnt(s2)?;
                let mu = s2.first_u_parameter().abs().max(s2.last_u_parameter().abs());
                let mv = s2.first_v_parameter().abs().max(s2.last_v_parameter().abs());
                let ss = infinite::trim_inf_surf(&pmin, &pmax, s1, mu.max(mv))?;
                engines::prmprm(&ss, d1, s2, d2, tol_tang, tol_arc, fl, st, None)?
            } else {
                let (pmin, pmax) = infinite::get_min_max_xyz_pnt(s1)?;
                let mu = s1.first_u_parameter().abs().max(s1.last_u_parameter().abs());
                let mv = s1.first_v_parameter().abs().max(s1.last_v_parameter().abs());
                let ss = infinite::trim_inf_surf(&pmin, &pmax, s2, mu.max(mv))?;
                engines::prmprm(s1, d1, &ss, d2, tol_tang, tol_arc, fl, st, None)?
            }
        } else {
            if typs1 == SurfaceType::OtherSurface || typs2 == SurfaceType::OtherSurface {
                self.done = false;
                return Ok(());
            }
            let (is_pl_int, sop, v) = infinite::pl_intersection(s1, typs1, s2, typs2)?;
            if is_pl_int {
                return self.collinear_lines(&sop, &v);
            }
            let (ns1, ns2) = infinite::trim_both_surf(s1, typs1, s2, typs2, 1.0e8)?;
            engines::prmprm(&ns1, d1, &ns2, d2, tol_tang, tol_arc, fl, st, None)?
        };
        if r.done {
            self.done = true;
            self.tgte = false;
            self.empt = r.empty;
            self.append_sorted(r.lines);
        }
        Ok(())
    }

    /// GeomGeomPerfom.
    #[allow(clippy::too_many_arguments)]
    fn geom_geom_perform<'a>(
        &mut self,
        s1: &'a Surface,
        d1: &mut TopolTool<'a>,
        s2: &'a Surface,
        d2: &mut TopolTool<'a>,
        tol_arc: f64,
        tol_tang: f64,
        list: &mut Vec<PntOn2S>,
        typs1: SurfaceType,
        typs2: SurfaceType,
        is_req_to_keep_rline: bool,
    ) -> Result<()> {
        self.path = Path::GeomGeom;
        let interii = ImpImpIntersection::with(s1, d1, s2, d2, self.my_tol_arc, self.my_tol_tang, is_req_to_keep_rline)?;
        if !interii.is_done() {
            self.done = false;
            return self.param_param_perform(s1, d1, s2, d2, tol_arc, tol_tang, list, typs1, typs2);
        }
        self.done = interii.get_status() == IntStatus::Ok;
        self.empt = interii.is_empty()?;
        if self.empt {
            return Ok(());
        }
        const NB_POINTS_IN_ALINE: i32 = 200;
        self.tgte = interii.tangent_faces()?;
        if self.tgte {
            self.oppo = interii.opposite_faces()?;
        }
        let mut is_wl_exist = false;
        let atow = ALineToWLine::new(s1, s2, NB_POINTS_IN_ALINE)?;
        for line in interii.lines() {
            match line {
                Line::A(a) => {
                    is_wl_exist = true;
                    // MakeWLine changes the ALine's vertex tolerances; the ALine is not kept, so a copy does.
                    let mut a = a.clone();
                    atow.make_wline(&mut a, &mut self.slin)?;
                }
                _ => {
                    let mut l = line.clone();
                    if let Line::W(w) = &mut l {
                        w.enable_purging(false);
                    }
                    if l.arc_type() != IType::Restriction || is_req_to_keep_rline {
                        self.slin.push(l);
                    }
                }
            }
        }
        self.spnt.extend(interii.points().iter().cloned());
        if typs1 == SurfaceType::Cylinder && typs2 == SurfaceType::Cylinder {
            wline_tool::join_wlines(&mut self.slin, &mut self.spnt, s1, s2, tol_tang)?;
        }
        if is_wl_exist {
            let (u1f, u1l, v1f, v1l) =
                (s1.first_u_parameter(), s1.last_u_parameter(), s1.first_v_parameter(), s1.last_v_parameter());
            let (u2f, u2l, v2f, v2l) =
                (s2.first_u_parameter(), s2.last_u_parameter(), s2.first_v_parameter(), s2.last_v_parameter());
            let mut bx1 = BndBox2d::default();
            let mut bx2 = BndBox2d::default();
            for (x, y) in [(u1f, v1f), (u1l, v1f), (u1l, v1l), (u1f, v1l)] {
                bx1.update_point(x, y);
            }
            for (x, y) in [(u2f, v2f), (u2l, v2f), (u2l, v2l), (u2f, v2l)] {
                bx2.update_point(x, y);
            }
            bx1.enlarge(precision::p_confusion());
            bx2.enlarge(precision::p_confusion());
            let periods = [
                if s1.is_u_periodic()? { s1.u_period()? } else { 0.0 },
                if s1.is_v_periodic()? { s1.v_period()? } else { 0.0 },
                if s2.is_u_periodic()? { s2.u_period()? } else { 0.0 },
                if s2.is_v_periodic()? { s2.v_period()? } else { 0.0 },
            ];
            let mut critical: Vec<Pnt> = Vec::new();
            for s in [s1, s2] {
                match s.get_type()? {
                    SurfaceType::Cone => critical.push(s.cone()?.apex()),
                    SurfaceType::Sphere => {
                        critical.push(s.value(0.0, FRAC_PI_2)?);
                        critical.push(s.value(0.0, -FRAC_PI_2)?);
                    }
                    _ => {}
                }
            }
            wline_tool::extend_two_wlines(&mut self.slin, s1, s2, tol_tang, &periods, &bx1, &bx2, &critical)?;
        }
        Ok(())
    }

    /// GeomParamPerfom.
    #[allow(clippy::too_many_arguments)]
    fn geom_param_perform<'a>(
        &mut self,
        s1: &'a Surface,
        d1: &mut TopolTool<'a>,
        s2: &'a Surface,
        d2: &mut TopolTool<'a>,
        is_not_analitical: bool,
        typs1: SurfaceType,
        typs2: SurfaceType,
    ) -> Result<()> {
        self.path = Path::GeomParam;
        let start = if !self.my_is_start_pnt {
            None
        } else if is_not_analitical {
            Some((self.my_u1_start, self.my_v1_start))
        } else {
            Some((self.my_u2_start, self.my_v2_start))
        };
        let (ta, tt, fl, st) = (self.my_tol_arc, self.my_tol_tang, self.my_fleche, self.my_uv_max_step);
        let r = if d1.domain_is_infinite() && d2.domain_is_infinite() {
            let (is_pl_int, sop, v) = infinite::pl_intersection(s1, typs1, s2, typs2)?;
            if is_pl_int {
                return self.collinear_lines(&sop, &v);
            }
            let (ns1, ns2) = infinite::trim_both_surf(s1, typs1, s2, typs2, 1.0e5)?;
            // OCCT runs ImpPrm on the trimmed surfaces with the original D1/D2. The engines tie a tool's lifetime to
            // the surface they are given, so they get copies of D1/D2 (re-borrowed for the local surfaces); OCCT
            // does not read D1/D2 again after this call, so their cursors need not come back.
            let (mut c1, mut c2) = (d1.clone(), d2.clone());
            engines::impprm(&ns1, &mut c1, &ns2, &mut c2, start, ta, tt, fl, st)?
        } else {
            engines::impprm(s1, d1, s2, d2, start, ta, tt, fl, st)?
        };
        if r.done {
            self.done = true;
            self.empt = r.empty;
            if !self.empt {
                self.append_sorted(r.lines);
                self.spnt.extend(r.points);
            }
        }
        Ok(())
    }

    /// The algorithm the last Perform ran (not in OCCT).
    pub fn path(&self) -> Path {
        self.path
    }
    /// IsDone
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// IsEmpty: StdFail_NotDone when not done.
    pub fn is_empty(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_Intersection::IsEmpty"));
        }
        Ok(self.empt)
    }
    /// TangentFaces: StdFail_NotDone when not done.
    pub fn tangent_faces(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_Intersection::TangentFaces"));
        }
        Ok(self.tgte)
    }
    /// OppositeFaces: StdFail_NotDone when not done, Standard_DomainError unless TangentFaces.
    pub fn opposite_faces(&self) -> Result<bool> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_Intersection::OppositeFaces"));
        }
        if !self.tgte {
            return Err(Error::Domain("IntPatch_Intersection::OppositeFaces"));
        }
        Ok(self.oppo)
    }
    /// NbPnts
    pub fn nb_pnts(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_Intersection::NbPnts"));
        }
        Ok(self.spnt.len() as i32)
    }
    /// Point(Index), 1-based.
    pub fn point(&self, index: i32) -> Result<&Point> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_Intersection::Point"));
        }
        self.spnt.get((index - 1) as usize).ok_or(Error::OutOfRange("IntPatch_Intersection::Point"))
    }
    /// NbLines
    pub fn nb_lines(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_Intersection::NbLines"));
        }
        Ok(self.slin.len() as i32)
    }
    /// Line(Index), 1-based.
    pub fn line(&self, index: i32) -> Result<&Line> {
        if !self.done {
            return Err(Error::NotDone("IntPatch_Intersection::Line"));
        }
        self.slin.get((index - 1) as usize).ok_or(Error::OutOfRange("IntPatch_Intersection::Line"))
    }
    /// SequenceOfLine (no IsDone check, as in OCCT).
    pub fn sequence_of_line(&self) -> &[Line] {
        &self.slin
    }
    /// The isolated points without the IsDone check.
    pub fn points(&self) -> &[Point] {
        &self.spnt
    }
}

/// The extrusion branch of IntPatch_Intersection::Perform(S1, D1, TolArc, TolTang): the basis curve projected
/// along the extrusion's direction onto the plane through the origin normal to it (ProjLib_ProjectOnPlane, then
/// ProjLib_ProjectedCurve and ProjLib::MakePCurveOfType), and the self-intersections of that profile
/// (Geom2dInt_GInter(C, TolConf, Tol)). False, and no lines, when the profile does not cross itself, or is closed
/// and meets itself once (at its closure); otherwise the surface goes on to the PrmPrm self-intersection.
fn extrusion_profile_crosses_itself(s1: &Surface) -> Result<bool> {
    use occt_extrema::proj_lib::project_on_plane::ProjectOnPlane;
    use occt_extrema::proj_lib::projected_curve::ProjectedCurve;
    use occt_geom::geom2d::{
        Circle2d, Curve2d, Ellipse2d, HCurve2d, Hyperbola2d, Line2d, Parabola2d,
    };
    use occt_geom::{CurveType, Geom2dAdaptorCurve, GeomAdaptorSurface, Plane};
    use std::sync::Arc;
    let direction = s1.direction()?;
    let axis = occt_gp::Ax3::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), direction);
    let occt_brepadaptor::CurveAdaptor::Geom(basis) = s1.basis_curve()? else {
        return Err(Error::NotImplemented("IntPatch_Intersection: an extrusion over a curve that is not a GeomAdaptor_Curve"));
    };
    let projector = ProjectOnPlane::along_normal(&axis, &basis, precision::confusion(), true).map_err(infinite::ext_err)?;
    let proj_curve = projector
        .get_result()
        .ok_or(Error::Failure("ProjLib_ProjectOnPlane::GetResult: null result"))?;
    let plane = Arc::new(occt_geom::Surface::Plane(Plane::new(axis)));
    let plane_adaptor = GeomAdaptorSurface::new(&plane)?;
    let projected = ProjectedCurve::with_default_tolerance(&plane_adaptor, proj_curve).map_err(infinite::ext_err)?;
    // ProjLib::MakePCurveOfType: a Bezier or anything else throws Standard_NotImplemented in OCCT itself.
    let pcurve: HCurve2d = match projected.get_type() {
        CurveType::Line => Arc::new(Curve2d::Line(Line2d::from_lin2d(&projected.line().map_err(infinite::ext_err)?))),
        CurveType::Circle => Arc::new(Curve2d::Circle(Circle2d::from_circ2d(&projected.circle().map_err(infinite::ext_err)?))),
        CurveType::Ellipse => Arc::new(Curve2d::Ellipse(Ellipse2d::from_elips2d(&projected.ellipse().map_err(infinite::ext_err)?))),
        CurveType::Parabola => Arc::new(Curve2d::Parabola(Parabola2d::from_parab2d(&projected.parabola().map_err(infinite::ext_err)?))),
        CurveType::Hyperbola => {
            Arc::new(Curve2d::Hyperbola(Hyperbola2d::from_hypr2d(&projected.hyperbola().map_err(infinite::ext_err)?)))
        }
        CurveType::BSplineCurve => projected.bspline().map_err(infinite::ext_err)?,
        _ => return Err(Error::Failure("ProjLib::MakePCurveOfType (Standard_NotImplemented)")),
    };
    let mut ac = Geom2dAdaptorCurve::default();
    ac.load_with_bounds(&pcurve, projected.first_parameter(), projected.last_parameter())?;
    let mut inter = occt_int2d::GInter::new();
    inter
        .perform_self_whole(&ac, precision::confusion(), precision::confusion())
        .map_err(infinite::int2d_err)?;
    if inter.is_done() {
        let empty = inter.is_empty().map_err(infinite::int2d_err)?;
        if empty || (ac.is_closed()? && inter.nb_points().map_err(infinite::int2d_err)? == 1) {
            return Ok(false);
        }
    }
    Ok(true)
}
