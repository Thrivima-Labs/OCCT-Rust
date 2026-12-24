//! IntCurvesFace_Intersector with UseBToler false (the way BRepClass3d_SolidExplorer builds it): the points where
//! a line (or a curve) meets a face, classified IN or ON the face, sorted by curve parameter. Faces on planes,
//! cylinders, cones, spheres and tori go through HInter::Perform; the others through a polyhedron built once
//! with the face (sample counts from BRepTopAdaptor_TopolTool), the line's Intf_Tool::LinBox range and a
//! Bnd_BoundSortBox over the triangles.

use std::sync::Arc;

use occt_bnd::BndBox;
use occt_brepadaptor::{BRepAdaptorSurface, SurfaceAdaptor};
use occt_classify::brep_class3d::{boundary_tolerances, classify_with_boundary_tolerance, TopolTool};
use occt_geom::{GeomAdaptorCurve, Shape, SurfaceType};
use occt_gp::{precision, Lin, Pnt, Pnt2d};
use occt_topo::top_abs::{Orientation, State};
use occt_topo::topods::Face;

use super::intf::{BoundSortBox, Tool};
use super::polygon::Polygon;
use super::polyhedron::Polyhedron;
use super::{cvtt, nb_samples, Curve, HInter, IntersectionPoint, TransitionOnCurve};
use crate::Result;

const REAL_FIRST: f64 = -f64::MAX;
const REAL_LAST: f64 = f64::MAX;

/// BRepTopAdaptor_TopolTool::NbSamplesU / NbSamplesV (ComputeSamplePoints, the counts only).
pub fn topol_nb_samples(s: &SurfaceAdaptor) -> Result<(i32, i32)> {
    let (mut uinf, mut usup) = (s.first_u_parameter(), s.last_u_parameter());
    let (mut vinf, mut vsup) = (s.first_v_parameter(), s.last_v_parameter());
    if usup < uinf {
        std::mem::swap(&mut uinf, &mut usup);
    }
    if vsup < vinf {
        std::mem::swap(&mut vinf, &mut vsup);
    }
    if uinf == REAL_FIRST && usup == REAL_LAST {
        uinf = -1.0e5;
        usup = 1.0e5;
    } else if uinf == REAL_FIRST {
        uinf = usup - 2.0e5;
    } else if usup == REAL_LAST {
        usup = uinf + 2.0e5;
    }
    if vinf == REAL_FIRST && vsup == REAL_LAST {
        vinf = -1.0e5;
        vsup = 1.0e5;
    } else if vinf == REAL_FIRST {
        vinf = vsup - 2.0e5;
    } else if vsup == REAL_LAST {
        vsup = vinf + 2.0e5;
    }
    let typ = s.get_type()?;
    let (mut nbsu, mut nbsv) = match typ {
        SurfaceType::Plane => (2, 2),
        SurfaceType::BezierSurface => (3 + s.nb_u_poles()?, 3 + s.nb_v_poles()?),
        SurfaceType::BSplineSurface => {
            let b = s.bspline()?;
            ((b.nb_u_knots() * b.u_degree()).max(4), (b.nb_v_knots() * b.v_degree()).max(4))
        }
        SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere | SurfaceType::Torus => {
            let nu = cvtt(8.0 * (usup - uinf)).clamp(5, 30);
            let nv = cvtt(7.0 * (vsup - vinf)).clamp(5, 15);
            (nu, nv)
        }
        SurfaceType::SurfaceOfRevolution | SurfaceType::SurfaceOfExtrusion => (25, 15),
        _ => (10, 10),
    };
    nbsu = nbsu.max(10);
    nbsv = nbsv.max(10);
    if nbsu > 10 || nbsv > 10 {
        let analyse = |poles: &[Pnt], nbup: i32, nbvp: i32| -> (i32, i32) {
            let at = |i: i32, j: i32| poles[((i - 1) * nbvp + (j - 1)) as usize].xyz();
            let mut sh = 1;
            let sd = |a: occt_gp::XYZ, b: occt_gp::XYZ, c: occt_gp::XYZ| {
                occt_gp::XYZ::new(c.x() - b.x() - b.x() + a.x(), c.y() - b.y() - b.y() + a.y(), c.z() - b.z() - b.z() + a.z())
            };
            let mut nbch = 0;
            if nbvp > 2 {
                for i in 2..nbup {
                    let mut vi = sd(at(i, 1), at(i, 2), at(i, 3));
                    let mut loc = 0;
                    for j in 3..nbvp {
                        let vip1 = sd(at(i, j - 1), at(i, j), at(i, j + 1));
                        let pd = vi.dot(vip1);
                        vi = vip1;
                        if pd > 1.0e-7 || pd < -1.0e-7 {
                            if pd > 0.0 {
                                if sh == -1 {
                                    sh = 1;
                                    loc += 1;
                                }
                            } else if sh == 1 {
                                sh = -1;
                                loc += 1;
                            }
                        }
                    }
                    if loc > nbch {
                        nbch = loc;
                    }
                }
            }
            let nv = nbch + 5;
            nbch = 0;
            if nbup > 2 {
                for j in 2..nbvp {
                    let mut vi = sd(at(1, j), at(2, j), at(3, j));
                    let mut loc = 0;
                    for i in 3..nbup {
                        let vip1 = sd(at(i - 1, j), at(i, j), at(i + 1, j));
                        let pd = vi.dot(vip1);
                        vi = vip1;
                        if pd > 1.0e-7 || pd < -1.0e-7 {
                            if pd > 0.0 {
                                if sh == -1 {
                                    sh = 1;
                                    loc += 1;
                                }
                            } else if sh == 1 {
                                sh = -1;
                                loc += 1;
                            }
                        }
                    }
                    if loc > nbch {
                        nbch = loc;
                    }
                }
            }
            (nbch + 5, nv)
        };
        if typ == SurfaceType::BSplineSurface {
            let b = s.bspline()?;
            (nbsu, nbsv) = analyse(b.poles(), b.nb_u_poles(), b.nb_v_poles());
        } else if typ == SurfaceType::BezierSurface {
            let b = s.bezier()?;
            (nbsu, nbsv) = analyse(b.poles(), b.nb_u_poles(), b.nb_v_poles());
        }
    }
    Ok((nbsu.max(10), nbsv.max(10)))
}

/// ComputeSamplePars (IntCurvesFace_Intersector.cxx)
fn compute_sample_pars(s: &SurfaceAdaptor, nbsu: i32, nbsv: i32) -> Result<(Vec<f64>, Vec<f64>)> {
    let one = |ints: Vec<f64>, nbs: i32| -> Vec<f64> {
        let nb = ints.len() - 1;
        let t = 1.0 / (ints[nb] - ints[0]);
        let subs: Vec<i32> =
            (0..nb).map(|i| (crate::int_cs::real_to_int(nbs as f64 * (ints[i + 1] - ints[i]) * t)) + 1).collect();
        let mut out = Vec::new();
        for i in 0..nb {
            out.push(ints[i]);
            let dt = (ints[i + 1] - ints[i]) / subs[i] as f64;
            let mut tt = ints[i];
            for _ in 1..subs[i] {
                tt += dt;
                out.push(tt);
            }
        }
        out.push(ints[nb]);
        out
    };
    Ok((one(s.u_intervals(Shape::C2)?, nbsu), one(s.v_intervals(Shape::C2)?, nbsv)))
}

/// IntCurvesFace_Intersector(Face, Tol, aRestr, UseBToler = false)
pub struct CurvesFaceIntersector {
    face: Face,
    surf: SurfaceAdaptor,
    topol: TopolTool,
    polyhedron: Option<Polyhedron>,
    bsb: Option<BoundSortBox>,
    ready: bool,
    done: bool,
    pts: Vec<IntersectionPoint>,
    states: Vec<i32>,
    parallel: bool,
    /// Tol and UseBToler (IntCurvesFace_Intersector's constructor arguments; 0 and false by default)
    tol: f64,
    use_btoler: bool,
}

impl CurvesFaceIntersector {
    pub fn new(face: &Face, restr: bool) -> Result<CurvesFaceIntersector> {
        let surf = BRepAdaptorSurface::new(face, restr)?.to_surface();
        let topol = TopolTool::new(face);
        let mut me = CurvesFaceIntersector {
            face: face.clone(),
            surf,
            topol,
            polyhedron: None,
            bsb: None,
            ready: false,
            done: false,
            pts: Vec::new(),
            states: Vec::new(),
            parallel: false,
            tol: 0.0,
            use_btoler: false,
        };
        let s = &me.surf;
        let st = s.get_type()?;
        if !matches!(
            st,
            SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere | SurfaceType::Torus
        ) {
            let (u0, u1, v0, v1) = (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter());
            let (mut nbsu, mut nbsv) = topol_nb_samples(s)?;
            let ures = s.u_resolution(1.0)?;
            let vres = s.v_resolution(1.0)?;
            const TRESH: f64 = 100.0;
            let mut min_samples = 20;
            const MAX: i32 = 40;
            const MAX2: i32 = MAX * MAX;
            let du = (u1 - u0) / ures;
            let dv = (v1 - v0) / vres;
            nbsu = nbsu.max(min_samples).min(MAX);
            nbsv = nbsv.max(min_samples).min(MAX);
            if du > precision::confusion() && dv > precision::confusion() {
                if du.max(dv) > du.min(dv) * TRESH {
                    min_samples = 10;
                    nbsu = cvtt((du / dv).sqrt() * MAX as f64);
                    if nbsu < min_samples {
                        nbsu = min_samples;
                    }
                    nbsv = MAX2 / nbsu;
                    if nbsv < min_samples {
                        nbsv = min_samples;
                        nbsu = MAX2 / min_samples;
                    }
                }
            } else {
                return Ok(me);
            }
            let nbu = s.nb_u_intervals(Shape::C2)?;
            let nbv = s.nb_v_intervals(Shape::C2)?;
            me.polyhedron = Some(if nbu > 1 || nbv > 1 {
                let (up, vp) = compute_sample_pars(s, nbsu, nbsv)?;
                Polyhedron::with_params(s, &up, &vp)?
            } else {
                Polyhedron::new(s, nbsu, nbsv, u0, v0, u1, v1)?
            });
        }
        me.ready = true;
        Ok(me)
    }

    /// IntCurvesFace_Intersector(Face, Tol, aRestr, UseBToler)
    pub fn with_tolerance(face: &Face, tol: f64, restr: bool, use_btoler: bool) -> Result<CurvesFaceIntersector> {
        let mut me = CurvesFaceIntersector::new(face, restr)?;
        me.tol = tol;
        me.use_btoler = use_btoler;
        Ok(me)
    }

    fn internal_call(&mut self, hics: &HInter, parinf: f64, parsup: f64) -> Result<()> {
        if hics.done && !hics.points.is_empty() {
            let tols = if self.use_btoler {
                let surf = &self.surf;
                let res = |r: f64| -> Result<f64> { Ok(surf.u_resolution(r)?.max(surf.v_resolution(r)?)) };
                Some(boundary_tolerances(&self.face, res, self.tol)?)
            } else {
                None
            };
            let mut additional = None;
            for p in hics.points.iter().rev() {
                let puv = Pnt2d::new(p.u, p.v);
                let st = match tols {
                    Some(t) => classify_with_boundary_tolerance(&self.face, &mut self.topol, &puv, &p.p, t, &mut additional)?,
                    None => self.topol.classify(&puv, 0.0)?,
                };
                if (st == State::In || st == State::On) && p.w >= parinf && p.w <= parsup {
                    let mut tr = p.trans;
                    if tr != TransitionOnCurve::Tangent && self.face.orientation() == Orientation::Reversed {
                        tr = if tr == TransitionOnCurve::In { TransitionOnCurve::Out } else { TransitionOnCurve::In };
                    }
                    let ist = if st == State::In { 0 } else { 1 };
                    let b = self.pts.iter().position(|q| q.w >= p.w).unwrap_or(self.pts.len());
                    self.pts.insert(b, IntersectionPoint { trans: tr, ..*p });
                    self.states.insert(b, ist);
                }
            }
        } else if hics.done {
            self.parallel = hics.parallel;
        }
        Ok(())
    }

    fn grid(&mut self) -> Result<()> {
        if self.bsb.is_none() {
            let ph = self.polyhedron.as_ref().expect("polyhedron");
            self.bsb = Some(BoundSortBox::new(ph.bounding(), ph.components_bounding())?);
        }
        Ok(())
    }

    /// Perform(L, ParMin, ParMax)
    pub fn perform(&mut self, l: &Lin, par_min: f64, par_max: f64) -> Result<()> {
        self.done = false;
        if !self.ready {
            return Ok(());
        }
        self.done = true;
        self.pts.clear();
        self.states.clear();
        let hc = Arc::new(occt_geom::Curve::Line(occt_geom::Line::new(*l.position())));
        let hll = GeomAdaptorCurve::new(&hc)?;
        let (mut parinf, mut parsup) = (par_min, par_max);
        let hics = match &self.polyhedron {
            None => HInter::perform(&hll, &self.surf)?,
            Some(ph) => {
                let mut tool = Tool::new();
                tool.lin_box(l, ph.bounding());
                if tool.nb_segments() == 0 {
                    return Ok(());
                }
                for nbseg in 1..=tool.nb_segments() {
                    let mut pinf = tool.begin_param(nbseg)?;
                    let mut psup = tool.end_param(nbseg)?;
                    let pppp = 0.05 * (psup - pinf);
                    pinf -= pppp;
                    psup += pppp;
                    if (psup - pinf) < 1e-10 {
                        pinf -= 1e-10;
                        psup += 1e-10;
                    }
                    if nbseg == 1 {
                        parinf = pinf;
                        parsup = psup;
                    } else {
                        if parinf > pinf {
                            parinf = pinf;
                        }
                        if parsup < psup {
                            parsup = psup;
                        }
                    }
                }
                if parinf > par_max || parsup < par_min {
                    return Ok(());
                }
                if parinf < par_min {
                    parinf = par_min;
                }
                if parsup > par_max {
                    parsup = par_max;
                }
                if parinf > (parsup - 1e-9) {
                    return Ok(());
                }
                let pg = Polygon::with_range(&hll, parinf, parsup, 2)?;
                self.grid()?;
                let ph = self.polyhedron.as_ref().expect("polyhedron");
                HInter::perform_polygon_polyhedron_bsb(&hll, &pg, &self.surf, ph, self.bsb.as_ref().expect("grid"))?
            }
        };
        self.internal_call(&hics, parinf, parsup)
    }

    /// Perform(HCu, ParMin, ParMax)
    pub fn perform_curve<C: Curve + ?Sized>(&mut self, c: &C, par_min: f64, par_max: f64) -> Result<()> {
        self.done = false;
        if !self.ready {
            return Ok(());
        }
        self.done = true;
        self.pts.clear();
        self.states.clear();
        let (mut parinf, mut parsup) = (par_min, par_max);
        let hics = match &self.polyhedron {
            None => HInter::perform(c, &self.surf)?,
            Some(_) => {
                parinf = c.first_parameter();
                parsup = c.last_parameter();
                if parinf < par_min {
                    parinf = par_min;
                }
                if parsup > par_max {
                    parsup = par_max;
                }
                if parinf > (parsup - 1e-9) {
                    return Ok(());
                }
                let nbs = nb_samples(c, parinf, parsup)?;
                let pg = Polygon::with_range(c, parinf, parsup, nbs)?;
                self.grid()?;
                let ph = self.polyhedron.as_ref().expect("polyhedron");
                HInter::perform_polygon_polyhedron_bsb(c, &pg, &self.surf, ph, self.bsb.as_ref().expect("grid"))?
            }
        };
        self.internal_call(&hics, parinf, parsup)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_pnt(&self) -> usize {
        self.pts.len()
    }
    /// Point(i), 1-based.
    pub fn point(&self, i: usize) -> &IntersectionPoint {
        &self.pts[i - 1]
    }
    pub fn u_parameter(&self, i: usize) -> f64 {
        self.pts[i - 1].u
    }
    pub fn v_parameter(&self, i: usize) -> f64 {
        self.pts[i - 1].v
    }
    pub fn w_parameter(&self, i: usize) -> f64 {
        self.pts[i - 1].w
    }
    pub fn pnt(&self, i: usize) -> Pnt {
        self.pts[i - 1].p
    }
    pub fn transition(&self, i: usize) -> TransitionOnCurve {
        self.pts[i - 1].trans
    }
    pub fn state(&self, i: usize) -> State {
        if self.states[i - 1] == 0 {
            State::In
        } else {
            State::On
        }
    }
    pub fn is_parallel(&self) -> bool {
        self.parallel
    }
    /// Bounding(): the polyhedron's box, void without one.
    pub fn bounding(&self) -> BndBox {
        self.polyhedron.as_ref().map(|p| *p.bounding()).unwrap_or_default()
    }
    /// ClassifyUVPoint(Puv)
    pub fn classify_uv_point(&mut self, p: &Pnt2d) -> Result<State> {
        Ok(self.topol.classify(p, 1e-7)?)
    }
    pub fn surface(&self) -> &SurfaceAdaptor {
        &self.surf
    }
    pub fn polyhedron(&self) -> Option<&Polyhedron> {
        self.polyhedron.as_ref()
    }
}

