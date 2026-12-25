//! Port of Adaptor3d_TopolTool.hxx/.cxx: the domain of a surface seen as its natural restrictions (2D lines on the
//! bounds of the parametric rectangle, plus the apex line of a cone bounded in U only), their end vertices,
//! point classification against the rectangle and the sample points the intersection algorithms start from.
//!
//! The restrictions are `HCurve2d` handles created once in `initialize`, so `Arc::ptr_eq` identifies them as
//! OCCT compares handles; `arc_index` gives an arc's position in iteration order (0-based).
//!
//! The edge-backed subclass (BRepTopAdaptor_TopolTool) is not ported: `edge()` is always `None`, `has_3d()` false.

use super::int_tools_sampling::{self, IntToolsSampling};
use super::{HCurve2d, HVertex, HVertexHandle, Surface};
use crate::{Error, Result};
use occt_brepadaptor::{Curve2dAdaptor, Line2dAdaptor};
use occt_geom::SurfaceType;
use occt_gp::{precision, sin_cos, Cone, Dir2d, Pnt, Pnt2d, Trsf, Vec3, D2d, Lin};
use occt_topo::top_abs::{Orientation, State};
use std::sync::Arc;

const MY_INFINITE: f64 = 2.0e100; // Precision::Infinite()
const REAL_FIRST: f64 = -f64::MAX;
const REAL_LAST: f64 = f64::MAX;
/// myMinPnts: the absolute minimum of sample points per direction in BSplSamplePnts.
const MY_MIN_PNTS: i32 = 4;

/// Adaptor3d_TopolTool. Clone gives an independent cursor over the same restrictions (IntPatch_Intersection hands
/// the tools of infinite surfaces to the engines together with trimmed copies of the surfaces).
#[derive(Clone)]
pub struct TopolTool<'a> {
    s: &'a Surface,
    nb_samples_u: i32,
    nb_samples_v: i32,
    u_pars: Option<Vec<f64>>,
    v_pars: Option<Vec<f64>>,
    id_restr: usize,
    uinf: f64,
    usup: f64,
    vinf: f64,
    vsup: f64,
    restr: Vec<HCurve2d>,
    id_vtx: usize,
    vtx: Vec<HVertexHandle>,
    samples_undefined: bool,
    /// Set for an IntTools_TopolTool, whose sampling methods override these (see `new_int_tools`).
    int_tools: Option<IntToolsSampling>,
}

/// The parameter range of a restriction: [pinf, psup] clipped to +-Precision::Infinite().
fn restriction_range(first: f64, last: f64) -> (f64, f64) {
    let deltap = (last - first).min(2. * MY_INFINITE);
    if first >= -MY_INFINITE {
        (first, first + deltap)
    } else if last <= MY_INFINITE {
        (last - deltap, last)
    } else {
        (-MY_INFINITE, MY_INFINITE)
    }
}

/// HCurve2d is `Arc` by the crate convention (handle identity), even though adaptors are not `Sync`.
#[allow(clippy::arc_with_non_send_sync)]
fn line_arc(p: Pnt2d, d: D2d, pinf: f64, psup: f64) -> HCurve2d {
    Arc::new(Curve2dAdaptor::Line(Line2dAdaptor::new(p, Dir2d::from_d(d), pinf, psup)))
}

/// The bounds of ComputeSamplePoints / SamplePnts / IntPatch_HInterTool::NbSamplePoints: ordered, with
/// RealFirst/RealLast (exactly; not Precision::Infinite) replaced by a 2e5 range.
pub(crate) fn clamped_bounds(s: &Surface) -> (f64, f64, f64, f64) {
    let mut uinf = s.first_u_parameter();
    let mut usup = s.last_u_parameter();
    let mut vinf = s.first_v_parameter();
    let mut vsup = s.last_v_parameter();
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
    (uinf, usup, vinf, vsup)
}

/// The file-local Analyse of Adaptor3d_TopolTool.cxx: counts the sign changes of the second differences of the
/// pole rows and columns. `poles` is row-major (nbup rows of nbvp), indices 1-based as in OCCT.
fn analyse(poles: &[Pnt], nbup: i32, nbvp: i32) -> (i32, i32) {
    let at = |i: i32, j: i32| poles[((i - 1) * nbvp + (j - 1)) as usize];
    let d2 = |a: Pnt, b: Pnt, c: Pnt| {
        Vec3::new(c.x() - b.x() - b.x() + a.x(), c.y() - b.y() - b.y() + a.y(), c.z() - b.z() - b.z() + a.z())
    };
    let mut sh = 1;
    let mut nbch = 0;
    if nbvp > 2 {
        for i in 2..nbup {
            let mut vi = d2(at(i, 1), at(i, 2), at(i, 3));
            let mut locnbch = 0;
            for j in 3..nbvp {
                let vip1 = d2(at(i, j - 1), at(i, j), at(i, j + 1));
                let pd = vi.dot(&vip1);
                vi = vip1;
                if pd > 1.0e-7 || pd < -1.0e-7 {
                    if pd > 0.0 {
                        if sh == -1 {
                            sh = 1;
                            locnbch += 1;
                        }
                    } else if sh == 1 {
                        sh = -1;
                        locnbch += 1;
                    }
                }
            }
            if locnbch > nbch {
                nbch = locnbch;
            }
        }
    }
    let nb_samples_v = nbch + 5;
    nbch = 0;
    if nbup > 2 {
        for j in 2..nbvp {
            let mut vi = d2(at(1, j), at(2, j), at(3, j));
            let mut locnbch = 0;
            for i in 3..nbup {
                let vip1 = d2(at(i - 1, j), at(i, j), at(i + 1, j));
                let pd = vi.dot(&vip1);
                vi = vip1;
                if pd > 1.0e-7 || pd < -1.0e-7 {
                    if pd > 0.0 {
                        if sh == -1 {
                            sh = 1;
                            locnbch += 1;
                        }
                    } else if sh == 1 {
                        sh = -1;
                        locnbch += 1;
                    }
                }
            }
            if locnbch > nbch {
                nbch = locnbch;
            }
        }
    }
    (nbch + 5, nb_samples_v)
}

/// GetConeApexParam: the (U, V) of the cone's apex (ElSLib::ConeParameters inlined, with OCCT's own tests).
pub fn get_cone_apex_param(c: &Cone) -> (f64, f64) {
    let pos = c.position();
    let radius = c.ref_radius();
    let s_angle = c.semi_angle();
    let p = c.apex();
    let mut t = Trsf::default();
    t.set_transformation_to(pos);
    let ploc = p.transformed(&t);
    let mut u = if ploc.x() == 0.0 && ploc.y() == 0.0 {
        0.0
    } else if -radius > ploc.z() * s_angle.tan() {
        (-ploc.y()).atan2(-ploc.x())
    } else {
        ploc.y().atan2(ploc.x())
    };
    if u < -1.0e-16 {
        u += std::f64::consts::PI + std::f64::consts::PI;
    } else if u < 0.0 {
        u = 0.0;
    }
    let (sin_a, cos_a) = sin_cos(s_angle);
    let (sin_u, cos_u) = sin_cos(u);
    let v = sin_a * (ploc.x() * cos_u + ploc.y() * sin_u - radius) + cos_a * ploc.z();
    (u, v)
}

/// The U or V pass of BSplSamplePnts' deflection analysis: flags the parameters to keep; returns the number of
/// samples OCCT then uses (myNbSamplesU / V). `value(p, other)` evaluates the surface at (p along the pass, other).
fn deflection_pass(
    pars: &[f64],
    flg: &mut [bool],
    others: &[f64],
    tol: f64,
    defl2: f64,
    value: &dyn Fn(f64, f64) -> Result<Pnt>,
) -> Result<i32> {
    let nb = pars.len() as i32;
    // 1-based accessors.
    let par = |i: i32| pars[(i - 1) as usize];
    let mut j: i32 = 1;
    let mut k: i32;
    flg[0] = true;
    flg[(nb - 1) as usize] = true;
    for &t1 in others {
        j = 1;
        let mut b_cont = true;
        while j < nb - 1 && b_cont {
            if flg[j as usize] {
                j += 1;
                continue;
            }
            let p1 = value(par(j), t1)?;
            k = j + 2;
            while k <= nb {
                let p2 = value(par(k), t1)?;
                if p1.square_distance(&p2) <= tol {
                    k += 1;
                    continue;
                }
                let dir = occt_gp::Dir::from_vec(Vec3::from_points(&p1, &p2))?;
                let lin = Lin::from_pnt_dir(p1, dir);
                let mut ok = true;
                for l in (j + 1)..k {
                    if flg[(l - 1) as usize] {
                        ok = false;
                        break;
                    }
                    let pp = value(par(l), t1)?;
                    let d = lin.square_distance(&pp);
                    if d <= defl2 {
                        continue;
                    }
                    ok = false;
                    break;
                }
                if !ok {
                    j = k - 1;
                    flg[(j - 1) as usize] = true;
                    break;
                }
                if flg[(k - 1) as usize] {
                    j = k;
                    break;
                }
                k += 1;
            }
            if k >= nb {
                b_cont = false;
            }
        }
    }
    let mut n = flg.iter().filter(|&&f| f).count() as i32;
    if n < MY_MIN_PNTS {
        if n == 2 {
            // "uniform" distribution
            let nn = nb / MY_MIN_PNTS;
            flg[nn as usize] = true;
            flg[(nb - nn - 1) as usize] = true;
        } else {
            // insert in the bigger segment
            let mut i = 2;
            loop {
                let f = *flg.get((i - 1) as usize).ok_or(Error::OutOfRange("Adaptor3d_TopolTool::BSplSamplePnts"))?;
                i += 1;
                if f {
                    break;
                }
            }
            if i < nb / 2 {
                j = (i + (nb - i) / 2).min(nb - 1);
            } else {
                j = (i / 2).max(2);
            }
        }
        // OCCT flags index j here in both branches: in the 2-flag branch j is left over from the loops above.
        *flg.get_mut((j - 1) as usize).ok_or(Error::OutOfRange("Adaptor3d_TopolTool::BSplSamplePnts"))? = true;
        n = MY_MIN_PNTS;
    }
    Ok(n)
}

impl<'a> TopolTool<'a> {
    /// Adaptor3d_TopolTool(S)
    pub fn new(s: &'a Surface) -> Result<TopolTool<'a>> {
        let mut t = TopolTool {
            s,
            nb_samples_u: -1,
            nb_samples_v: -1,
            u_pars: None,
            v_pars: None,
            id_restr: 0,
            uinf: 0.0,
            usup: 0.0,
            vinf: 0.0,
            vsup: 0.0,
            restr: Vec::new(),
            id_vtx: 0,
            vtx: Vec::new(),
            samples_undefined: false,
            int_tools: None,
        };
        t.initialize(s)?;
        Ok(t)
    }

    /// IntTools_TopolTool(S), the tool IntTools_FaceFace gives IntPatch. Its ComputeSamplePoints,
    /// NbSamplesU/V, NbSamples, SamplePoint and SamplePnts override this class's (virtual in OCCT, so
    /// SamplePnts lays out its grid with IntTools' counts: 50 x 10 on a torus where this class has 15 x 15).
    pub fn new_int_tools(s: &'a Surface) -> Result<TopolTool<'a>> {
        let mut t = TopolTool::new(s)?;
        t.int_tools = Some(IntToolsSampling::reset());
        Ok(t)
    }

    /// Whether this is an IntTools_TopolTool.
    pub fn is_int_tools(&self) -> bool {
        self.int_tools.is_some()
    }

    /// Initialize(S): the natural restrictions, in OCCT's order: V = Vinf (+X), U = Usup (+Y), V = Vsup (-X),
    /// U = Uinf (-Y), each only when that bound is finite, plus the apex line of a cone with two restrictions.
    /// The sample state (myUPars, myNbSamplesV) is kept as OCCT keeps it; myNbSamplesU is reset.
    pub fn initialize(&mut self, s: &'a Surface) -> Result<()> {
        if self.int_tools.is_some() {
            self.int_tools = Some(IntToolsSampling::reset());
        }
        self.nb_samples_u = -1;
        self.uinf = s.first_u_parameter();
        self.vinf = s.first_v_parameter();
        self.usup = s.last_u_parameter();
        self.vsup = s.last_v_parameter();
        self.restr.clear();
        self.id_restr = 0;
        let (uinf, usup, vinf, vsup) = (self.uinf, self.usup, self.vinf, self.vsup);
        let uinf_infinite = precision::is_negative_infinite(uinf);
        let usup_infinite = precision::is_positive_infinite(usup);
        let vinf_infinite = precision::is_negative_infinite(vinf);
        let vsup_infinite = precision::is_positive_infinite(vsup);
        if !vinf_infinite {
            let (pinf, psup) = restriction_range(uinf, usup);
            self.restr.push(line_arc(Pnt2d::new(0., vinf), D2d::X, pinf, psup));
        }
        if !usup_infinite {
            let (pinf, psup) = restriction_range(vinf, vsup);
            self.restr.push(line_arc(Pnt2d::new(usup, 0.), D2d::Y, pinf, psup));
        }
        if !vsup_infinite {
            let (pinf, psup) = restriction_range(-usup, -uinf);
            self.restr.push(line_arc(Pnt2d::new(0., vsup), D2d::NX, pinf, psup));
        }
        if !uinf_infinite {
            let (pinf, psup) = restriction_range(-vsup, -vinf);
            self.restr.push(line_arc(Pnt2d::new(uinf, 0.), D2d::NY, pinf, psup));
        }
        self.s = s;
        if self.restr.len() == 2 && s.get_type()? == SurfaceType::Cone {
            let (u, v) = get_cone_apex_param(&s.cone()?);
            let (pinf, psup) = restriction_range(uinf, usup);
            self.restr.push(line_arc(Pnt2d::new(u, v), D2d::X, pinf, psup));
        }
        Ok(())
    }

    pub fn surface(&self) -> &'a Surface {
        self.s
    }
    /// The restrictions in iteration order.
    pub fn arcs(&self) -> &[HCurve2d] {
        &self.restr
    }
    /// The 0-based position of an arc (by handle identity) in iteration order.
    pub fn arc_index(&self, a: &HCurve2d) -> Option<usize> {
        self.restr.iter().position(|r| Arc::ptr_eq(r, a))
    }

    pub fn init(&mut self) {
        self.id_restr = 0;
    }
    pub fn more(&self) -> bool {
        self.id_restr < self.restr.len()
    }
    /// Value: DomainError past the end.
    pub fn value(&self) -> Result<HCurve2d> {
        self.restr.get(self.id_restr).cloned().ok_or(Error::Domain("Adaptor3d_TopolTool::Value"))
    }
    pub fn next(&mut self) {
        self.id_restr += 1;
    }

    /// Initialize(C): the vertices of an arc, its finite ends (FORWARD first, REVERSED last), tolerance 1e-8.
    pub fn initialize_arc(&mut self, c: &HCurve2d) -> Result<()> {
        self.vtx.clear();
        self.id_vtx = 0;
        let the_uinf = c.first_parameter();
        let the_usup = c.last_parameter();
        if the_uinf > -MY_INFINITE {
            self.vtx.push(Arc::new(HVertex::new(c.value(the_uinf)?, Orientation::Forward, 1.0e-8)));
        }
        if the_usup < MY_INFINITE {
            self.vtx.push(Arc::new(HVertex::new(c.value(the_usup)?, Orientation::Reversed, 1.0e-8)));
        }
        Ok(())
    }
    pub fn init_vertex_iterator(&mut self) {
        self.id_vtx = 0;
    }
    pub fn more_vertex(&self) -> bool {
        self.id_vtx < self.vtx.len()
    }
    pub fn vertex(&self) -> Result<HVertexHandle> {
        self.vtx.get(self.id_vtx).cloned().ok_or(Error::Domain("Adaptor3d_TopolTool::Vertex"))
    }
    pub fn next_vertex(&mut self) {
        self.id_vtx += 1;
    }

    /// Classify and IsThePointOn share this: (dans, sur) = (inside the closed box, on a finite bound).
    fn locate(&self, p: &Pnt2d, tol: f64) -> (bool, bool) {
        let (u, v) = (p.x(), p.y());
        let (uinf, usup, vinf, vsup) = (self.uinf, self.usup, self.vinf, self.vsup);
        let (dansu, surumin, surumax);
        if precision::is_negative_infinite(uinf) && precision::is_positive_infinite(usup) {
            dansu = true;
            surumin = false;
            surumax = false;
        } else if precision::is_negative_infinite(uinf) {
            surumin = false;
            if u >= usup + tol {
                dansu = false;
                surumax = false;
            } else {
                dansu = true;
                surumax = (u - usup).abs() <= tol;
            }
        } else if precision::is_positive_infinite(usup) {
            surumax = false;
            if u < uinf - tol {
                dansu = false;
                surumin = false;
            } else {
                dansu = true;
                surumin = (u - uinf).abs() <= tol;
            }
        } else if (u < uinf - tol) || (u > usup + tol) {
            surumin = false;
            surumax = false;
            dansu = false;
        } else {
            dansu = true;
            if (u - uinf).abs() <= tol {
                surumin = true;
                surumax = false;
            } else {
                surumin = false;
                surumax = (u - usup).abs() <= tol;
            }
        }
        let (dansv, survmin, survmax);
        if precision::is_negative_infinite(vinf) && precision::is_positive_infinite(vsup) {
            dansv = true;
            survmin = false;
            survmax = false;
        } else if precision::is_negative_infinite(vinf) {
            survmin = false;
            if v > vsup + tol {
                dansv = false;
                survmax = false;
            } else {
                dansv = true;
                survmax = (v - vsup).abs() <= tol;
            }
        } else if precision::is_positive_infinite(vsup) {
            survmax = false;
            if v < vinf - tol {
                dansv = false;
                survmin = false;
            } else {
                dansv = true;
                survmin = (v - vinf).abs() <= tol;
            }
        } else if (v < vinf - tol) || (v > vsup + tol) {
            survmin = false;
            survmax = false;
            dansv = false;
        } else {
            dansv = true;
            if (v - vinf).abs() <= tol {
                survmin = true;
                survmax = false;
            } else {
                survmin = false;
                survmax = (v - vsup).abs() <= tol;
            }
        }
        (dansu && dansv, surumin || survmin || surumax || survmax)
    }

    /// The 4-restriction test: (out, on).
    fn box4(&self, p: &Pnt2d, tol: f64) -> (bool, bool) {
        let (u, v) = (p.x(), p.y());
        if (u < self.uinf - tol) || (u > self.usup + tol) || (v < self.vinf - tol) || (v > self.vsup + tol) {
            return (true, false);
        }
        let on = ((u - self.uinf).abs() <= tol)
            || ((u - self.usup).abs() <= tol)
            || ((v - self.vinf).abs() <= tol)
            || ((v - self.vsup).abs() <= tol);
        (false, on)
    }

    /// Classify(P, Tol, ReacdreOnPeriodic): IN, OUT or ON against the parametric box (the flag is ignored).
    /// With 3 restrictions (a cone bounded in U) or another count, the per-direction tests apply; note the
    /// asymmetric `U >= Usup + Tol` test when only Usup is finite (faithful).
    pub fn classify(&self, p: &Pnt2d, tol: f64, _recadre_on_periodic: bool) -> State {
        let n = self.restr.len();
        if n == 4 {
            let (out, on) = self.box4(p, tol);
            if out {
                State::Out
            } else if on {
                State::On
            } else {
                State::In
            }
        } else if n == 0 {
            State::In
        } else {
            let (dans, sur) = self.locate(p, tol);
            if !dans {
                State::Out
            } else if sur {
                State::On
            } else {
                State::In
            }
        }
    }

    /// IsThePointOn(P, Tol, ReacdreOnPeriodic)
    pub fn is_the_point_on(&self, p: &Pnt2d, tol: f64, _recadre_on_periodic: bool) -> bool {
        let n = self.restr.len();
        if n == 4 {
            let (out, on) = self.box4(p, tol);
            !out && on
        } else if n == 0 {
            false
        } else {
            let (dans, sur) = self.locate(p, tol);
            dans && sur
        }
    }

    /// Orientation(C): always FORWARD.
    pub fn orientation_arc(&self, _c: &HCurve2d) -> Orientation {
        Orientation::Forward
    }
    /// Orientation(V)
    pub fn orientation_vertex(&self, v: &HVertex) -> Orientation {
        v.orientation()
    }
    /// Identical(V1, V2): V1->IsSame(V2).
    pub fn identical(&self, v1: &HVertex, v2: &HVertex) -> bool {
        v1.is_same(v2)
    }
    pub fn has_3d(&self) -> bool {
        false
    }
    /// Tol3d(C): DomainError (no 3D representation).
    pub fn tol_3d_arc(&self, _c: &HCurve2d) -> Result<f64> {
        Err(Error::Domain("Adaptor3d_TopolTool: has no 3d representation"))
    }
    pub fn tol_3d_vertex(&self, _v: &HVertex) -> Result<f64> {
        Err(Error::Domain("Adaptor3d_TopolTool: has no 3d representation"))
    }
    pub fn pnt(&self, _v: &HVertex) -> Result<Pnt> {
        Err(Error::Domain("Adaptor3d_TopolTool: has no 3d representation"))
    }
    /// Edge(): the edge of an edge-backed tool; none here.
    pub fn edge(&self) -> Option<&occt_topo::Edge> {
        None
    }

    /// ComputeSamplePoints: the sample counts by surface type (B-spline and Bezier refined by Analyse, B-spline
    /// doubled in the longer direction when anisotropic).
    pub fn compute_sample_points(&mut self) -> Result<()> {
        if self.int_tools.is_some() {
            // IntTools_TopolTool::ComputeSamplePoints sets its own counts and myNbSamplesU/V.
            let it = int_tools_sampling::compute(self.s)?;
            self.nb_samples_u = it.nb_u;
            self.nb_samples_v = it.nb_v;
            self.int_tools = Some(it);
            return Ok(());
        }
        const MAX_NB_SAMPLE: i32 = 50;
        let s = self.s;
        let (uinf, usup, vinf, vsup) = clamped_bounds(s);
        let typ = s.get_type()?;
        let (mut nbsu, mut nbsv) = match typ {
            SurfaceType::Plane => (2, 2),
            SurfaceType::BezierSurface => (3 + s.nb_u_poles()?, 3 + s.nb_v_poles()?),
            SurfaceType::BSplineSurface => {
                let mut nbsv = super::hsurface_tool::nb_v_knots(s)?;
                nbsv *= s.v_degree()?;
                if nbsv < 4 {
                    nbsv = 4;
                }
                let mut nbsu = super::hsurface_tool::nb_u_knots(s)?;
                nbsu *= s.u_degree()?;
                if nbsu < 4 {
                    nbsu = 4;
                }
                (nbsu, nbsv)
            }
            SurfaceType::Cylinder
            | SurfaceType::Cone
            | SurfaceType::Sphere
            | SurfaceType::Torus
            | SurfaceType::SurfaceOfRevolution
            | SurfaceType::SurfaceOfExtrusion => (15, 15),
            _ => (10, 10),
        };
        if nbsu < 6 {
            nbsu = 6;
        }
        if nbsv < 6 {
            nbsv = 6;
        }
        if typ == SurfaceType::BSplineSurface {
            if nbsu > 8 || nbsv > 8 {
                let b = s.bspline()?;
                (nbsu, nbsv) = analyse(b.poles(), b.nb_u_poles(), b.nb_v_poles());
            }
            let an_u_len = (usup - uinf) / s.u_resolution(1.)?;
            let an_v_len = (vsup - vinf) / s.v_resolution(1.)?;
            let ratio = an_u_len / an_v_len;
            if ratio >= 10. {
                nbsu *= 2;
                nbsu = nbsu.min(MAX_NB_SAMPLE);
            } else if ratio <= 0.1 {
                nbsv *= 2;
                nbsv = nbsv.min(MAX_NB_SAMPLE);
            }
        } else if typ == SurfaceType::BezierSurface && (nbsu > 8 || nbsv > 8) {
            let b = s.bezier()?;
            (nbsu, nbsv) = analyse(b.poles(), b.nb_u_poles(), b.nb_v_poles());
        }
        self.nb_samples_u = nbsu;
        self.nb_samples_v = nbsv;
        Ok(())
    }

    pub fn nb_samples_u(&mut self) -> Result<i32> {
        if let Some(it) = self.int_tools {
            if it.nb_u <= 0 {
                self.compute_sample_points()?;
            }
            return Ok(self.int_tools.map_or(0, |it| it.nb_u));
        }
        if self.nb_samples_u < 0 {
            self.compute_sample_points()?;
        }
        Ok(self.nb_samples_u)
    }
    /// NbSamplesV (tests myNbSamplesU, as OCCT does; IntTools tests its own V count).
    pub fn nb_samples_v(&mut self) -> Result<i32> {
        if let Some(it) = self.int_tools {
            if it.nb_v <= 0 {
                self.compute_sample_points()?;
            }
            return Ok(self.int_tools.map_or(0, |it| it.nb_v));
        }
        if self.nb_samples_u < 0 {
            self.compute_sample_points()?;
        }
        Ok(self.nb_samples_v)
    }
    pub fn nb_samples(&mut self) -> Result<i32> {
        if let Some(it) = self.int_tools {
            if it.nb_u <= 0 {
                self.compute_sample_points()?;
            }
            return Ok(self.int_tools.map_or(0, |it| it.nb_u * it.nb_v));
        }
        if self.nb_samples_u < 0 {
            self.compute_sample_points()?;
        }
        Ok(self.nb_samples_u * self.nb_samples_v)
    }
    /// UParameters: the sample parameters set by SamplePnts (None before; OCCT dereferences a null handle).
    pub fn u_parameters(&self) -> Option<&[f64]> {
        self.u_pars.as_deref()
    }
    pub fn v_parameters(&self) -> Option<&[f64]> {
        self.v_pars.as_deref()
    }
    /// True when the last BSplSamplePnts flagged a number of parameters different from the count it reports, so
    /// OCCT writes past its array or leaves entries uninitialised (undefined behaviour; the port truncates or pads
    /// with NaN).
    pub fn samples_undefined(&self) -> bool {
        self.samples_undefined
    }

    /// SamplePoint(Index) -> (P2d, P3d). Without SamplePnts, the points of a regular grid strictly inside the
    /// box with OCCT's index arithmetic (Index from 0, but iu from 2 at Index 1... faithful); with it, the
    /// 1-based grid of UParameters x VParameters.
    pub fn sample_point(&self, i: i32) -> Result<(Pnt2d, Pnt)> {
        if let (Some(it), None) = (self.int_tools, &self.u_pars) {
            // IntTools_TopolTool::SamplePoint before SamplePnts: its grid strictly inside the bounds
            // (computed here when NbSamples was not asked first; OCCT computes it in place).
            let it = if it.nb_u <= 0 {
                int_tools_sampling::compute(self.s)?
            } else {
                it
            };
            let iv = 1 + i / it.nb_u;
            let iu = 1 + i - (iv - 1) * it.nb_u;
            let u = it.u0 + iu as f64 * it.du;
            let v = it.v0 + iv as f64 * it.dv;
            return Ok((Pnt2d::new(u, v), self.s.value(u, v)?));
        }
        let (u, v);
        match (&self.u_pars, &self.v_pars) {
            (Some(up), Some(vp)) => {
                let iv = (i - 1) / self.nb_samples_u + 1;
                let iu = (i - 1) % self.nb_samples_u + 1;
                u = *up.get((iu - 1) as usize).ok_or(Error::OutOfRange("Adaptor3d_TopolTool::SamplePoint"))?;
                v = *vp.get((iv - 1) as usize).ok_or(Error::OutOfRange("Adaptor3d_TopolTool::SamplePoint"))?;
            }
            _ => {
                let my_du = (self.usup - self.uinf) / (self.nb_samples_u + 1) as f64;
                let my_dv = (self.vsup - self.vinf) / (self.nb_samples_v + 1) as f64;
                let iv = 1 + i / self.nb_samples_u;
                let iu = 1 + i - (iv - 1) * self.nb_samples_u;
                u = self.uinf + iu as f64 * my_du;
                v = self.vinf + iv as f64 * my_dv;
            }
        }
        Ok((Pnt2d::new(u, v), self.s.value(u, v)?))
    }

    pub fn domain_is_infinite(&self) -> bool {
        precision::is_negative_infinite(self.uinf)
            || precision::is_positive_infinite(self.usup)
            || precision::is_negative_infinite(self.vinf)
            || precision::is_positive_infinite(self.vsup)
    }

    /// SamplePnts(Defl, NUmin, NVmin): BSplSamplePnts for a B-spline, otherwise ComputeSamplePoints and a
    /// uniform grid over the clamped bounds.
    pub fn sample_pnts(&mut self, defl: f64, nu_min: i32, nv_min: i32) -> Result<()> {
        self.adaptor3d_sample_pnts(defl, nu_min, nv_min)?;
        if self.int_tools.is_some() {
            // IntTools_TopolTool::SamplePnts: its counts and grid from the parameters just laid out.
            let (nu, nv) = (self.nb_samples_u, self.nb_samples_v);
            if let (Some(up), Some(vp)) = (&self.u_pars, &self.v_pars) {
                if nu >= 1 && nv >= 1 && up.len() >= nu as usize && vp.len() >= nv as usize {
                    let (u0, v0) = (up[0], vp[0]);
                    self.int_tools = Some(IntToolsSampling {
                        nb_u: nu,
                        nb_v: nv,
                        u0,
                        v0,
                        du: (up[(nu - 1) as usize] - u0) / (nu - 1) as f64,
                        dv: (vp[(nv - 1) as usize] - v0) / (nv - 1) as f64,
                    });
                }
            }
        }
        Ok(())
    }

    /// Adaptor3d_TopolTool::SamplePnts, which IntTools_TopolTool::SamplePnts calls first.
    fn adaptor3d_sample_pnts(&mut self, defl: f64, nu_min: i32, nv_min: i32) -> Result<()> {
        let (uinf, usup, vinf, vsup) = clamped_bounds(self.s);
        if self.s.get_type()? == SurfaceType::BSplineSurface {
            return self.bspl_sample_pnts(defl, nu_min, nv_min);
        }
        self.compute_sample_points()?;
        let uniform = |n: i32, a: f64, b: f64| {
            let mut v = vec![0.0; n.max(0) as usize];
            let dt = (b - a) / (n - 1) as f64;
            if n >= 1 {
                v[0] = a;
                v[(n - 1) as usize] = b;
            }
            let mut t = a + dt;
            for i in 2..n {
                v[(i - 1) as usize] = t;
                t += dt;
            }
            v
        };
        self.u_pars = Some(uniform(self.nb_samples_u, uinf, usup));
        self.v_pars = Some(uniform(self.nb_samples_v, vinf, vsup));
        Ok(())
    }

    /// BSplSamplePnts(Defl, NUmin, NVmin): parameters on the knots (Degree per span) inside the bounds, made
    /// uniform when too few or too many, then thinned by the deflection analysis.
    pub fn bspl_sample_pnts(&mut self, defl: f64, nu_min: i32, nv_min: i32) -> Result<()> {
        const MAX_PNTS: i32 = 1001;
        let s = self.s;
        let bs = s.bspline()?;
        let uinf = s.first_u_parameter();
        let usup = s.last_u_parameter();
        let vinf = s.first_v_parameter();
        let vsup = s.last_v_parameter();
        let mut ui1 = bs.first_u_knot_index();
        let mut ui2 = bs.last_u_knot_index();
        let mut vi1 = bs.first_v_knot_index();
        let mut vi2 = bs.last_v_knot_index();
        for i in ui1..ui2 {
            if uinf >= bs.u_knot(i)? && uinf < bs.u_knot(i + 1)? {
                ui1 = i;
                break;
            }
        }
        let mut i = ui2;
        while i > ui1 {
            if usup <= bs.u_knot(i)? && usup > bs.u_knot(i - 1)? {
                ui2 = i;
                break;
            }
            i -= 1;
        }
        for i in vi1..vi2 {
            if vinf >= bs.v_knot(i)? && vinf < bs.v_knot(i + 1)? {
                vi1 = i;
                break;
            }
        }
        let mut i = vi2;
        while i > vi1 {
            if vsup <= bs.v_knot(i)? && vsup > bs.v_knot(i - 1)? {
                vi2 = i;
                break;
            }
            i -= 1;
        }
        let mut nbsu = ui2 - ui1 + 1;
        nbsu += (nbsu - 1) * (bs.u_degree() - 1);
        let mut nbsv = vi2 - vi1 + 1;
        nbsv += (nbsv - 1) * (bs.v_degree() - 1);
        let mut b_uuniform = false;
        let mut b_vuniform = false;
        if nbsu < nu_min || nbsv < nv_min {
            if nbsu < nbsv {
                let mut a_nb = super::hsurface_tool::real_to_int_x86(nbsv as f64 * (nu_min as f64) / (nbsu as f64));
                a_nb = a_nb.min(30);
                b_vuniform = if a_nb > nbsv { true } else { b_vuniform };
                nbsv = if b_vuniform { a_nb } else { nbsv };
            } else {
                let mut a_nb = super::hsurface_tool::real_to_int_x86(nbsu as f64 * (nv_min as f64) / (nbsv as f64));
                a_nb = a_nb.min(30);
                b_uuniform = if a_nb > nbsu { true } else { b_uuniform };
                nbsu = if b_uuniform { a_nb } else { nbsu };
            }
        }
        if nbsu < nu_min {
            nbsu = nu_min;
            b_uuniform = true;
        } else if nbsu > MAX_PNTS {
            nbsu = MAX_PNTS;
            b_uuniform = true;
        }
        if nbsv < nv_min {
            nbsv = nv_min;
            b_vuniform = true;
        } else if nbsv > MAX_PNTS {
            nbsv = MAX_PNTS;
            b_vuniform = true;
        }
        let fill = |uniform: bool, nbs: i32, t_inf: f64, t_sup: f64, i1: i32, i2: i32, deg: i32, knot: &dyn Fn(i32) -> Result<f64>| -> Result<Vec<f64>> {
            let mut pars = vec![0.0; nbs as usize];
            if uniform {
                let mut t1 = t_inf;
                let t2 = t_sup;
                let dt = (t2 - t1) / (nbs - 1) as f64;
                pars[0] = t1;
                pars[(nbs - 1) as usize] = t2;
                t1 += dt;
                for i in 2..nbs {
                    pars[(i - 1) as usize] = t1;
                    t1 += dt;
                }
            } else {
                let nbi = deg;
                let mut k = 0usize;
                let mut t1 = t_inf;
                for i in (i1 + 1)..=i2 {
                    let t2 = if i == i2 { t_sup } else { knot(i)? };
                    let dt = (t2 - t1) / nbi as f64;
                    let mut j = 1;
                    loop {
                        k += 1;
                        *pars.get_mut(k - 1).ok_or(Error::OutOfRange("Adaptor3d_TopolTool::BSplSamplePnts"))? = t1;
                        t1 += dt;
                        j += 1;
                        if j > nbi {
                            break;
                        }
                    }
                    t1 = t2;
                }
                k += 1;
                *pars.get_mut(k - 1).ok_or(Error::OutOfRange("Adaptor3d_TopolTool::BSplSamplePnts"))? = t1;
            }
            Ok(pars)
        };
        let u_pars = fill(b_uuniform, nbsu, uinf, usup, ui1, ui2, bs.u_degree(), &|i| Ok(bs.u_knot(i)?))?;
        let v_pars = fill(b_vuniform, nbsv, vinf, vsup, vi1, vi2, bs.v_degree(), &|i| Ok(bs.v_knot(i)?))?;
        let a_defl2 = (defl * defl).max(1.0e-9);
        let tol = (0.01 * a_defl2).max(1.0e-9);
        let mut u_flg = vec![false; nbsu as usize];
        let mut v_flg = vec![false; nbsv as usize];
        let nsu = deflection_pass(&u_pars, &mut u_flg, &v_pars, tol, a_defl2, &|p, o| Ok(s.value(p, o)?))?;
        let nsv = deflection_pass(&v_pars, &mut v_flg, &u_pars, tol, a_defl2, &|p, o| Ok(s.value(o, p)?))?;
        let mut undefined = false;
        let select = |n: i32, min: i32, pars: &[f64], flg: &[bool], undefined: &mut bool| -> (i32, Vec<f64>) {
            if n < min {
                return (pars.len() as i32, pars.to_vec());
            }
            let mut v: Vec<f64> = pars.iter().zip(flg).filter(|(_, &f)| f).map(|(&p, _)| p).collect();
            if v.len() != n as usize {
                *undefined = true;
                v.resize(n as usize, f64::NAN);
            }
            (n, v)
        };
        let (nu, up) = select(nsu, nu_min, &u_pars, &u_flg, &mut undefined);
        let (nv, vp) = select(nsv, nv_min, &v_pars, &v_flg, &mut undefined);
        self.nb_samples_u = nu;
        self.nb_samples_v = nv;
        self.u_pars = Some(up);
        self.v_pars = Some(vp);
        self.samples_undefined = undefined;
        Ok(())
    }

    /// IsUniformSampling: false for a B-spline surface only.
    pub fn is_uniform_sampling(&self) -> Result<bool> {
        Ok(self.s.get_type()? != SurfaceType::BSplineSurface)
    }
}
