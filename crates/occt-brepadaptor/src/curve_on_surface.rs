//! Adaptor3d_CurveOnSurface: a 2D curve adaptor on a surface adaptor, seen as a 3D curve.
//!
//! Port of Adaptor3d_CurveOnSurface.cxx and Adaptor3d_InterFunc.cxx (TKG3d), with every branch: the analytic
//! kinds recognised by EvalKPart (lines and circles on planes, isolines of cylinders, cones, spheres and tori), the
//! continuity intervals split at the surface's knots (math_FunctionRoots on the pcurve's coordinates), and the
//! end-of-range surfaces (EvalFirstLastSurf: a B-spline, extrusion, revolution or offset surface trimmed to the
//! knot span the curve leaves from, so D1..D3 at the ends evaluate on the right side of a knot).

use std::cell::RefCell;
use std::f64::consts::PI;

use crate::adaptor2d::Curve2dAdaptor;
use crate::error::{Error, Result};
use crate::surface::SurfaceAdaptor;
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{BSplineCurve, BSplineSurface, BezierCurve, CurveD1, CurveD2, CurveD3, CurveType, Shape, SurfaceType};
use occt_gp::{
    elclib, elslib, precision, Ax1, Ax2, Ax22d, Circ, Circ2d, Dir, Elips, Elips2d, Hypr, Hypr2d, Lin, Parab, Parab2d,
    Pln, Pnt, Pnt2d, Vec2d, Vec3, DX2D, DY2D,
};
use occt_math::{Function, FunctionRoots, FunctionWithDerivative};

const TOL: f64 = precision::p_confusion() / 10.;

// ------------------------------------------------------------------------------------------ to3d

fn to3d_pnt(pl: &Pln, p: &Pnt2d) -> Pnt {
    elslib::plane_value(p.x(), p.y(), pl.position())
}

fn to3d_vec(pl: &Pln, v: &Vec2d) -> Vec3 {
    let mut vx = Vec3::from_dir(pl.x_axis().direction());
    let mut vy = Vec3::from_dir(pl.y_axis().direction());
    vx.multiply(v.x());
    vy.multiply(v.y());
    vx += vy;
    vx
}

fn to3d_ax(pl: &Pln, a: &Ax22d) -> Result<Ax2> {
    let p = to3d_pnt(pl, a.location());
    let vx = to3d_vec(pl, &Vec2d::from_dir(a.x_axis().direction()));
    let vy = to3d_vec(pl, &Vec2d::from_dir(a.y_axis().direction()));
    Ok(Ax2::new(p, Dir::from_vec(vx.crossed(&vy))?, Dir::from_vec(vx)?)?)
}

fn to3d_circ(pl: &Pln, c: &Circ2d) -> Result<Circ> {
    Ok(Circ::new(to3d_ax(pl, c.axis())?, c.radius())?)
}
fn to3d_elips(pl: &Pln, e: &Elips2d) -> Result<Elips> {
    Ok(Elips::new(to3d_ax(pl, e.axis())?, e.major_radius(), e.minor_radius())?)
}
fn to3d_hypr(pl: &Pln, h: &Hypr2d) -> Result<Hypr> {
    Ok(Hypr::new(to3d_ax(pl, h.axis())?, h.major_radius(), h.minor_radius())?)
}
fn to3d_parab(pl: &Pln, p: &Parab2d) -> Result<Parab> {
    Ok(Parab::new(to3d_ax(pl, p.axis())?, p.focal())?)
}

/// The static SetLinearForm of Adaptor3d_CurveOnSurface.cxx: D3 of the curve on surface.
#[allow(clippy::too_many_arguments)]
fn set_linear_form_d3(
    dw: &Vec2d,
    d2w: &Vec2d,
    d3w: &Vec2d,
    d1u: &Vec3,
    d1v: &Vec3,
    d2u: &Vec3,
    d2v: &Vec3,
    d2uv: &Vec3,
    d3u: &Vec3,
    d3v: &Vec3,
    d3uuv: &Vec3,
    d3uvv: &Vec3,
) -> Vec3 {
    let mut v31 = Vec3::default();
    let mut v32 = Vec3::default();
    let mut v33 = Vec3::default();
    let mut v34 = Vec3::default();
    let mut v3 = Vec3::default();
    v31.set_linear_form_a3(d3w.x(), d1u, d2w.x() * dw.x(), d2u, d2w.x() * dw.y(), d2uv);
    let t = v31;
    v31.set_linear_form_a3_v4(d3w.y(), d1v, d2w.y() * dw.x(), d2uv, d2w.y() * dw.y(), d2v, &t);
    v32.set_linear_form_a2(dw.x() * dw.x() * dw.y(), d3uuv, dw.x() * dw.y() * dw.y(), d3uvv);
    let t = v32;
    v32.set_linear_form_a1_v2(d2w.x() * dw.y() + dw.x() * d2w.y(), d2uv, &t);
    v33.set_linear_form_a3(2. * d2w.x() * dw.x(), d2u, dw.x() * dw.x() * dw.x(), d3u, dw.x() * dw.x() * dw.y(), d3uuv);
    v34.set_linear_form_a3(2. * d2w.y() * dw.y(), d2v, dw.y() * dw.y() * dw.x(), d3uvv, dw.y() * dw.y() * dw.y(), d3v);
    v3.set_linear_form_a3_v4(1., &v31, 2., &v32, 1., &v33, &v34);
    v3
}

/// D1 = DW.X()*D1U + DW.Y()*D1V; D2 likewise (the three branches of EvalD2/EvalD3 share this).
#[inline]
fn d1_of(dw: &Vec2d, d1u: &Vec3, d1v: &Vec3) -> Vec3 {
    let mut v = Vec3::default();
    v.set_linear_form_a2(dw.x(), d1u, dw.y(), d1v);
    v
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn d2_of(dw: &Vec2d, d2w: &Vec2d, d1u: &Vec3, d1v: &Vec3, d2u: &Vec3, d2v: &Vec3, d2uv: &Vec3) -> Vec3 {
    let mut v = Vec3::default();
    v.set_linear_form_a3(d2w.x(), d1u, d2w.y(), d1v, 2. * dw.x() * dw.y(), d2uv);
    let t = v;
    v.set_linear_form_a2_v3(dw.x() * dw.x(), d2u, dw.y() * dw.y(), d2v, &t);
    v
}

// ------------------------------------------------------------------------------------------ knot location

fn compare_bounds(lb: &mut [f64; 2], rt: &mut [f64; 2]) {
    let (lx, ly) = (lb[0], lb[1]);
    let (rx, ry) = (rt[0], rt[1]);
    if lx > rx {
        lb[0] = rx;
        rt[0] = lx;
    }
    if ly > ry {
        lb[1] = ry;
        rt[1] = ly;
    }
}

/// Hunt: the 1-based index of the knot equal to Coord (within PConfusion/10). OCCT reads past the array when no
/// knot matches (undefined behaviour; it then throws in practice): the port returns NotImplemented, as OCCT's
/// explicit throw for a knot farther than the tolerance does.
fn hunt(arr: &[f64], coord: f64, iloc: &mut i32) -> Result<()> {
    let mut i = 1usize;
    while i <= arr.len() && (coord - arr[i - 1]).abs() > TOL {
        i += 1;
    }
    if i > arr.len() {
        return Err(Error::NotImplemented("Adaptor3d_CurveOnSurface:Hunt"));
    }
    let d = (coord - arr[i - 1]).abs();
    if d < TOL {
        *iloc = i as i32;
    } else if d > TOL {
        return Err(Error::NotImplemented("Adaptor3d_CurveOnSurface:Hunt"));
    }
    Ok(())
}

fn reverse_param(a: f64, b: f64) -> (f64, f64) {
    if a > b {
        (b, a)
    } else {
        (a, b)
    }
}

fn reverse_param_i(a: i32, b: i32) -> (i32, i32) {
    if a > b {
        (b, a)
    } else {
        (a, b)
    }
}

/// FindBounds: returns DerNull.
fn find_bounds(arr: &[f64], coord: f64, der: f64, bound1: &mut i32, bound2: &mut i32) -> Result<bool> {
    let mut n = 0;
    hunt(arr, coord, &mut n)?;
    let mut der_null = false;
    if n == *bound1 {
        if der.abs() <= TOL {
            der_null = true;
        }
        *bound1 = n;
        *bound2 = n + 1;
        return Ok(der_null);
    }
    if n == *bound2 {
        if der.abs() <= TOL {
            der_null = true;
        }
        *bound1 = n - 1;
        *bound2 = n;
        return Ok(der_null);
    }
    if der.abs() > TOL {
        if der > 0. {
            *bound1 = n;
            *bound2 = n + 1;
        } else {
            *bound1 = n - 1;
            *bound2 = n;
        }
        der_null = false;
    }
    if der.abs() <= TOL {
        der_null = true;
        *bound1 = n - 1;
        *bound2 = n + 1;
    }
    Ok(der_null)
}

/// 1-based knot access; out of range is OCCT undefined behaviour (No_Standard_OutOfRange), here an error.
#[inline]
fn kn(arr: &[f64], i: i32) -> Result<f64> {
    if i < 1 || i as usize > arr.len() {
        return Err(Error::NotImplemented("Adaptor3d_CurveOnSurface: knot index out of range"));
    }
    Ok(arr[(i - 1) as usize])
}

/// Locate1Coord on a B-spline curve (the basis of an extrusion or revolution).
fn locate1_coord_curve(
    index: i32,
    uv: &Pnt2d,
    duv: &Vec2d,
    bs: &BSplineCurve,
    lb: &mut [f64; 2],
    rt: &mut [f64; 2],
) -> Result<()> {
    let k = (index - 1) as usize;
    let (comp1, dcomp1) = if index == 1 { (uv.x(), duv.x()) } else { (uv.y(), duv.y()) };
    let arr = bs.knots();
    let lo = bs.first_u_knot_index();
    let up = bs.last_u_knot_index();
    let mut i = lo;
    while (kn(arr, i)? - comp1).abs() > TOL && i != up {
        i += 1;
    }
    let cur = kn(arr, i)?;
    if (comp1 - cur).abs() <= TOL {
        let (mut b1, mut b2) = (lo, up);
        let d_is_null = find_bounds(arr, cur, dcomp1, &mut b1, &mut b2)?;
        let (b1, b2) = reverse_param_i(b1, b2);
        if !d_is_null {
            lb[k] = kn(arr, b1)?;
            rt[k] = kn(arr, b2)?;
        } else if (comp1 - kn(arr, lo)?).abs() <= TOL {
            lb[k] = kn(arr, lo)?;
            rt[k] = kn(arr, lo + 1)?;
        } else if (comp1 - kn(arr, up)?).abs() <= TOL {
            lb[k] = kn(arr, up - 1)?;
            rt[k] = kn(arr, up)?;
        } else {
            lb[k] = kn(arr, b1)?;
            rt[k] = kn(arr, b2)?;
        }
    } else {
        let (mut f, mut l) = (0.0, 0.0);
        i = lo;
        while i < up {
            f = kn(arr, i)?;
            l = kn(arr, i + 1)?;
            if f < comp1 && l > comp1 {
                break;
            }
            i += 1;
        }
        let (f, l) = reverse_param(f, l);
        if i != up {
            if dcomp1.abs() < TOL {
                lb[k] = f;
                rt[k] = l;
            } else if dcomp1.abs() > TOL {
                if dcomp1 > 0. {
                    lb[k] = comp1;
                    rt[k] = l;
                } else if dcomp1 < 0. {
                    lb[k] = f;
                    rt[k] = comp1;
                }
            }
        } else {
            lb[k] = comp1;
            rt[k] = kn(arr, i)?;
        }
    }
    Ok(())
}

/// Locate1Coord on a B-spline surface: returns DIsNull.
fn locate1_coord_surf(
    index: i32,
    uv: &Pnt2d,
    duv: &Vec2d,
    bs: &BSplineSurface,
    lb: &mut [f64; 2],
    rt: &mut [f64; 2],
) -> Result<bool> {
    let k = (index - 1) as usize;
    let mut d_is_null = false;
    let (up1, down1) = (bs.last_u_knot_index(), bs.first_u_knot_index());
    let (up2, down2) = (bs.last_v_knot_index(), bs.first_v_knot_index());
    let (arr, comp1, dcomp1, up, down) = if index == 1 {
        (bs.u_knots(), uv.x(), duv.x(), up1, down1)
    } else {
        (bs.v_knots(), uv.y(), duv.y(), up2, down2)
    };
    let mut i = down;
    while (kn(arr, i)? - comp1).abs() > TOL && i != up {
        i += 1;
    }
    let cur = kn(arr, i)?;
    if (comp1 - cur).abs() <= TOL {
        let (mut b1, mut b2) = (down, up);
        let d = if index == 1 { duv.x() } else { duv.y() };
        d_is_null = find_bounds(arr, cur, d, &mut b1, &mut b2)?;
        let (b1, b2) = reverse_param_i(b1, b2);
        if !d_is_null {
            lb[k] = kn(arr, b1)?;
            rt[k] = kn(arr, b2)?;
        }
    } else if comp1 < kn(arr, down)? {
        lb[k] = kn(arr, down)?;
        rt[k] = kn(arr, down + 1)?;
        return Ok(d_is_null);
    } else if comp1 > kn(arr, up)? {
        rt[k] = kn(arr, up - 1)?;
        lb[k] = kn(arr, up)?;
        return Ok(d_is_null);
    } else {
        let mut f = kn(arr, down)?;
        let mut l = kn(arr, up)?;
        i = down;
        if !(comp1 < f) && !(comp1 > l) {
            loop {
                f = kn(arr, i)?;
                let cond = if f >= comp1 {
                    true
                } else {
                    l = kn(arr, i + 1)?;
                    l <= comp1
                };
                if !(cond && i < up) {
                    break;
                }
                i += 1;
            }
        } else {
            let r = reverse_param(f, l);
            f = r.0;
            l = r.1;
        }
        if i != up {
            if dcomp1.abs() > TOL {
                if dcomp1 > 0. {
                    lb[k] = comp1;
                    rt[k] = l;
                } else if dcomp1 < 0. {
                    lb[k] = f;
                    rt[k] = comp1;
                }
            } else if dcomp1.abs() < TOL {
                lb[k] = f;
                rt[k] = l;
            }
        } else {
            lb[k] = comp1;
            rt[k] = kn(arr, i)?;
        }
    }
    Ok(d_is_null)
}

/// Locate2Coord with explicit bounds I1, I2.
fn locate2_coord_bounds(index: i32, uv: &Pnt2d, duv: &Vec2d, i1: f64, i2: f64, lb: &mut [f64; 2], rt: &mut [f64; 2]) {
    let k = (index - 1) as usize;
    let (comp1, dcomp1) = if index == 1 { (uv.x(), duv.x()) } else { (uv.y(), duv.y()) };
    if comp1 != i1 && comp1 != i2 {
        if dcomp1.abs() > TOL {
            if dcomp1 < 0. {
                lb[k] = i1;
                rt[k] = comp1;
            } else if dcomp1 > 0. {
                lb[k] = comp1;
                rt[k] = i2;
            } else {
                lb[k] = i1;
                rt[k] = i2;
            }
        } else if dcomp1.abs() <= TOL {
            lb[k] = i1;
            rt[k] = i2;
        }
    } else if (comp1 - i1).abs() < TOL || (comp1 - i2).abs() < TOL {
        lb[k] = i1;
        rt[k] = i2;
    }
}

/// Locate2Coord on a B-spline surface (the other coordinate's derivative decides the side).
fn locate2_coord_surf(
    index: i32,
    uv: &Pnt2d,
    duv: &Vec2d,
    bs: &BSplineSurface,
    arr: &[f64],
    lb: &mut [f64; 2],
    rt: &mut [f64; 2],
) -> Result<()> {
    let k = (index - 1) as usize;
    let (comp, dcomp, nup, nlo) = if index == 1 {
        (uv.x(), duv.y(), bs.last_u_knot_index(), bs.first_u_knot_index())
    } else {
        (uv.y(), duv.x(), bs.last_v_knot_index(), bs.first_v_knot_index())
    };
    let mut n = 0;
    if dcomp > 0. && dcomp.abs() > TOL {
        hunt(arr, comp, &mut n)?;
        if n >= nup {
            n = nup - 1;
        }
        let (t1, t2) = reverse_param(kn(arr, n)?, kn(arr, n + 1)?);
        lb[k] = t1;
        rt[k] = t2;
    } else if dcomp < 0. && dcomp.abs() > TOL {
        hunt(arr, comp, &mut n)?;
        if n <= nlo {
            n = nlo + 1;
        }
        let (t1, t2) = reverse_param(kn(arr, n - 1)?, kn(arr, n)?);
        lb[k] = t1;
        rt[k] = t2;
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ InterFunc

/// Adaptor3d_InterFunc: a coordinate of the pcurve minus a fixed value.
struct InterFunc<'a> {
    curve: &'a Curve2dAdaptor,
    fix_val: f64,
    fix: i32,
    err: Option<Error>,
}

impl Function for InterFunc<'_> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        match self.curve.d0(x) {
            Ok(c) => {
                *f = if self.fix == 1 { c.x() - self.fix_val } else { c.y() - self.fix_val };
            }
            Err(e) => self.err = Some(e),
        }
        true
    }
}

impl FunctionWithDerivative for InterFunc<'_> {
    fn derivative(&mut self, x: f64, d: &mut f64) -> bool {
        let mut f = 0.;
        self.values(x, &mut f, d)
    }
    fn values(&mut self, x: f64, f: &mut f64, d: &mut f64) -> bool {
        match self.curve.d1(x) {
            Ok(r) => {
                if self.fix == 1 {
                    *f = r.p.x() - self.fix_val;
                    *d = r.d1.x();
                } else {
                    *f = r.p.y() - self.fix_val;
                    *d = r.d1.y();
                }
            }
            Err(e) => self.err = Some(e),
        }
        true
    }
}

/// AddIntervals: merges the roots into the sorted parameter list.
fn add_intervals(params: &mut Vec<f64>, roots: &FunctionRoots, tol: f64) -> Result<()> {
    if !roots.is_done() || roots.is_all_null().unwrap_or(false) {
        return Ok(());
    }
    let nsol = roots.nb_solutions().map_err(|_| Error::Failure("math_FunctionRoots"))?;
    for i in 1..=nsol {
        let param = roots.value(i).map_err(|_| Error::Failure("math_FunctionRoots"))?;
        if param - params[0] < tol {
            continue;
        }
        let mut j = 2;
        while j <= params.len() {
            let delta = params[j - 1] - param;
            if delta > tol {
                params.insert(j - 1, param);
                break;
            } else if delta >= -tol {
                break;
            }
            j += 1;
        }
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------ the adaptor

/// Adaptor3d_CurveOnSurface.
#[derive(Clone, Debug)]
pub struct CurveOnSurface {
    curve: Option<Curve2dAdaptor>,
    surface: Option<SurfaceAdaptor>,
    kind: CurveType,
    circ: Circ,
    lin: Lin,
    first_surf: Option<SurfaceAdaptor>,
    last_surf: Option<SurfaceAdaptor>,
    intervals: RefCell<Option<(Shape, Vec<f64>)>>,
}

impl Default for CurveOnSurface {
    fn default() -> Self {
        CurveOnSurface {
            curve: None,
            surface: None,
            kind: CurveType::OtherCurve,
            circ: Circ::default(),
            lin: Lin::default(),
            first_surf: None,
            last_surf: None,
            intervals: RefCell::new(None),
        }
    }
}

const NULL_CURVE: Error = Error::NullObject("Adaptor3d_CurveOnSurface: no curve");
const NULL_SURF: Error = Error::NullObject("Adaptor3d_CurveOnSurface: no surface");

impl CurveOnSurface {
    /// Adaptor3d_CurveOnSurface(C, S): Load(C, S).
    pub fn new(c: Curve2dAdaptor, s: SurfaceAdaptor) -> Result<CurveOnSurface> {
        let mut r = CurveOnSurface::default();
        r.load(c, s)?;
        Ok(r)
    }
    /// Load(C, S).
    pub fn load(&mut self, c: Curve2dAdaptor, s: SurfaceAdaptor) -> Result<()> {
        self.surface = Some(s);
        self.load_curve(Some(c))
    }
    /// Load(S): keeps the curve, recomputes the special cases.
    pub fn load_surface(&mut self, s: SurfaceAdaptor) -> Result<()> {
        self.surface = Some(s);
        let c = self.curve.take();
        self.load_curve(c)
    }
    /// Load(C).
    pub fn load_curve(&mut self, c: Option<Curve2dAdaptor>) -> Result<()> {
        self.curve = c;
        self.first_surf = None;
        self.last_surf = None;
        *self.intervals.borrow_mut() = None;
        self.kind = CurveType::OtherCurve;
        if self.curve.is_none() || self.surface.is_none() {
            return Ok(());
        }
        self.eval_kpart()?;
        let s = self.surface.as_ref().expect("surface");
        let mut stype = s.get_type()?;
        if stype == SurfaceType::OffsetSurface {
            stype = s.basis_surface()?.get_type()?;
        }
        if matches!(
            stype,
            SurfaceType::BSplineSurface | SurfaceType::SurfaceOfExtrusion | SurfaceType::SurfaceOfRevolution
        ) {
            self.eval_first_last_surf()?;
        }
        Ok(())
    }

    /// GetCurve().
    pub fn get_curve(&self) -> Option<&Curve2dAdaptor> {
        self.curve.as_ref()
    }
    /// GetSurface().
    pub fn get_surface(&self) -> Option<&SurfaceAdaptor> {
        self.surface.as_ref()
    }
    fn c(&self) -> Result<&Curve2dAdaptor> {
        self.curve.as_ref().ok_or(NULL_CURVE)
    }
    fn s(&self) -> Result<&SurfaceAdaptor> {
        self.surface.as_ref().ok_or(NULL_SURF)
    }
    /// The trimmed surfaces EvalFirstLastSurf built (None when not computed).
    pub fn first_last_surf(&self) -> (Option<&SurfaceAdaptor>, Option<&SurfaceAdaptor>) {
        (self.first_surf.as_ref(), self.last_surf.as_ref())
    }

    pub fn first_parameter(&self) -> f64 {
        self.curve.as_ref().map(|c| c.first_parameter()).unwrap_or(0.)
    }
    pub fn last_parameter(&self) -> f64 {
        self.curve.as_ref().map(|c| c.last_parameter()).unwrap_or(0.)
    }
    pub fn continuity(&self) -> Result<Shape> {
        let mut cont_c = self.c()?.continuity()?;
        let cont_su = self.s()?.u_continuity()?;
        if cont_su < cont_c {
            cont_c = cont_su;
        }
        let cont_sv = self.s()?.v_continuity()?;
        if cont_sv < cont_c {
            cont_c = cont_sv;
        }
        Ok(cont_c)
    }

    /// NbIntervals(S): the curve's intervals plus the parameters where the pcurve crosses an interior surface
    /// knot line (cached per continuity, as OCCT does).
    pub fn nb_intervals(&self, s: Shape) -> Result<i32> {
        if let Some((c, v)) = self.intervals.borrow().as_ref() {
            if *c == s {
                return Ok(v.len() as i32 - 1);
            }
        }
        let curve = self.c()?;
        let surf = self.s()?;
        let nu = surf.nb_u_intervals(s)?;
        let nv = surf.nb_v_intervals(s)?;
        let _nc = curve.nb_intervals(s)?;
        let nb_sample = 20;
        let tdeb = curve.first_parameter();
        let tfin = curve.last_parameter();
        let tab_c = curve.intervals(s)?;
        let mut params: Vec<f64> = tab_c;
        if nu > 1 {
            let tab_u = surf.u_intervals(s)?;
            for iu in 2..=nu as usize {
                let u = tab_u[iu - 1];
                let mut func = InterFunc { curve, fix_val: u, fix: 1, err: None };
                let resol = FunctionRoots::new(&mut func, tdeb, tfin, nb_sample, TOL, TOL, TOL, 0.);
                if let Some(e) = func.err {
                    return Err(e);
                }
                add_intervals(&mut params, &resol, TOL)?;
            }
        }
        if nv > 1 {
            let tab_v = surf.v_intervals(s)?;
            for iv in 2..=nv as usize {
                let v = tab_v[iv - 1];
                let mut func = InterFunc { curve, fix_val: v, fix: 2, err: None };
                let resol = FunctionRoots::new(&mut func, tdeb, tfin, nb_sample, TOL, TOL, TOL, 0.);
                if let Some(e) = func.err {
                    return Err(e);
                }
                add_intervals(&mut params, &resol, TOL)?;
            }
        }
        if params.len() == 1 {
            let x = params[0];
            params.push(x);
        }
        let n = params.len() as i32 - 1;
        *self.intervals.borrow_mut() = Some((s, params));
        Ok(n)
    }

    /// Intervals(T, S).
    pub fn intervals(&self, s: Shape) -> Result<Vec<f64>> {
        self.nb_intervals(s)?;
        Ok(self.intervals.borrow().as_ref().expect("intervals").1.clone())
    }

    /// Trim: the same surface with the trimmed pcurve.
    pub fn trim(&self, first: f64, last: f64, tol: f64) -> Result<CurveOnSurface> {
        let mut r = CurveOnSurface { surface: Some(self.s()?.clone()), ..Default::default() };
        let c = self.c()?.trim(first, last, tol)?;
        r.load_curve(Some(c))?;
        Ok(r)
    }
    pub fn is_closed(&self) -> Result<bool> {
        self.c()?.is_closed()
    }
    pub fn is_periodic(&self) -> Result<bool> {
        if self.kind == CurveType::Circle || self.kind == CurveType::Ellipse {
            return Ok(true);
        }
        self.c()?.is_periodic()
    }
    pub fn period(&self) -> Result<f64> {
        if self.kind == CurveType::Circle || self.kind == CurveType::Ellipse {
            return Ok(2. * PI);
        }
        self.c()?.period()
    }

    pub fn d0(&self, u: f64) -> Result<Pnt> {
        match self.kind {
            CurveType::Line => Ok(elclib::line_value(u, self.lin.position())),
            CurveType::Circle => Ok(elclib::circle_value(u, self.circ.position(), self.circ.radius())),
            _ => {
                let puv = self.c()?.d0(u)?;
                self.s()?.d0(puv.x(), puv.y())
            }
        }
    }
    #[inline]
    pub fn value(&self, u: f64) -> Result<Pnt> {
        self.d0(u)
    }

    /// The surface D1..D3 are taken on: the end-of-range surface within PConfusion/10 of an end.
    fn end_surf(&self, u: f64) -> Result<Option<&SurfaceAdaptor>> {
        let c = self.c()?;
        let fp = c.first_parameter();
        let lp = c.last_parameter();
        if (u - fp).abs() < TOL && self.first_surf.is_some() {
            return Ok(self.first_surf.as_ref());
        }
        if (u - lp).abs() < TOL && self.last_surf.is_some() {
            return Ok(self.last_surf.as_ref());
        }
        Ok(None)
    }

    pub fn d1(&self, u: f64) -> Result<CurveD1> {
        let es = self.end_surf(u)?;
        let surf = match es {
            Some(s) => s,
            None => match self.kind {
                CurveType::Line => {
                    let (p, d1) = elclib::line_d1(u, self.lin.position());
                    return Ok(CurveD1 { p, d1 });
                }
                CurveType::Circle => {
                    let (p, d1) = elclib::circle_d1(u, self.circ.position(), self.circ.radius());
                    return Ok(CurveD1 { p, d1 });
                }
                _ => self.s()?,
            },
        };
        let r = self.c()?.d1(u)?;
        let sd = surf.d1(r.p.x(), r.p.y())?;
        Ok(CurveD1 { p: sd.p, d1: d1_of(&r.d1, &sd.d1u, &sd.d1v) })
    }

    pub fn d2(&self, u: f64) -> Result<CurveD2> {
        let es = self.end_surf(u)?;
        let surf = match es {
            Some(s) => s,
            None => match self.kind {
                CurveType::Line => {
                    let (p, d1) = elclib::line_d1(u, self.lin.position());
                    return Ok(CurveD2 { p, d1, d2: Vec3::new(0., 0., 0.) });
                }
                CurveType::Circle => {
                    let (p, d1, d2) = elclib::circle_d2(u, self.circ.position(), self.circ.radius());
                    return Ok(CurveD2 { p, d1, d2 });
                }
                _ => self.s()?,
            },
        };
        let r = self.c()?.d2(u)?;
        let sd = surf.d2(r.p.x(), r.p.y())?;
        Ok(CurveD2 {
            p: sd.p,
            d1: d1_of(&r.d1, &sd.d1u, &sd.d1v),
            d2: d2_of(&r.d1, &r.d2, &sd.d1u, &sd.d1v, &sd.d2u, &sd.d2v, &sd.d2uv),
        })
    }

    pub fn d3(&self, u: f64) -> Result<CurveD3> {
        let es = self.end_surf(u)?;
        let surf = match es {
            Some(s) => s,
            None => match self.kind {
                CurveType::Line => {
                    let (p, d1) = elclib::line_d1(u, self.lin.position());
                    return Ok(CurveD3 { p, d1, d2: Vec3::new(0., 0., 0.), d3: Vec3::new(0., 0., 0.) });
                }
                CurveType::Circle => {
                    let (p, d1, d2, d3) = elclib::circle_d3(u, self.circ.position(), self.circ.radius());
                    return Ok(CurveD3 { p, d1, d2, d3 });
                }
                _ => self.s()?,
            },
        };
        let r = self.c()?.d3(u)?;
        let sd = surf.d3(r.p.x(), r.p.y())?;
        Ok(CurveD3 {
            p: sd.p,
            d1: d1_of(&r.d1, &sd.d1u, &sd.d1v),
            d2: d2_of(&r.d1, &r.d2, &sd.d1u, &sd.d1v, &sd.d2u, &sd.d2v, &sd.d2uv),
            d3: set_linear_form_d3(
                &r.d1, &r.d2, &r.d3, &sd.d1u, &sd.d1v, &sd.d2u, &sd.d2v, &sd.d2uv, &sd.d3u, &sd.d3v, &sd.d3uuv,
                &sd.d3uvv,
            ),
        })
    }

    /// DN: orders 1 to 3 only (Standard_NotImplemented otherwise).
    pub fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        match n {
            1 => Ok(self.d1(u)?.d1),
            2 => Ok(self.d2(u)?.d2),
            3 => Ok(self.d3(u)?.d3),
            _ => Err(Error::NotImplemented("Adaptor3d_CurveOnSurface:EvalDN")),
        }
    }

    pub fn resolution(&self, r3d: f64) -> Result<f64> {
        let s = self.s()?;
        let ru = s.u_resolution(r3d)?;
        let rv = s.v_resolution(r3d)?;
        Ok(self.c()?.resolution(ru.min(rv)))
    }
    pub fn get_type(&self) -> CurveType {
        self.kind
    }
    /// Line(): the recognised line (Standard_NoSuchObject_Raise_if is compiled out in release OCCT, which returns
    /// the stored line whatever the type; the port checks).
    pub fn line(&self) -> Result<Lin> {
        if self.kind != CurveType::Line {
            return Err(Error::NoSuchObject("Adaptor3d_CurveOnSurface::Line(): curve is not a line"));
        }
        Ok(self.lin)
    }
    pub fn circle(&self) -> Result<Circ> {
        if self.kind != CurveType::Circle {
            return Err(Error::NoSuchObject("Adaptor3d_CurveOnSurface::Line(): curve is not a circle"));
        }
        Ok(self.circ)
    }
    pub fn ellipse(&self) -> Result<Elips> {
        to3d_elips(&self.s()?.plane()?, &self.c()?.ellipse()?)
    }
    pub fn hyperbola(&self) -> Result<Hypr> {
        to3d_hypr(&self.s()?.plane()?, &self.c()?.hyperbola()?)
    }
    pub fn parabola(&self) -> Result<Parab> {
        to3d_parab(&self.s()?.plane()?, &self.c()?.parabola()?)
    }
    pub fn degree(&self) -> Result<i32> {
        self.c()?.degree()
    }
    pub fn is_rational(&self) -> Result<bool> {
        Ok(self.c()?.is_rational()? || self.s()?.is_u_rational()? || self.s()?.is_v_rational()?)
    }
    pub fn nb_poles(&self) -> Result<i32> {
        self.c()?.nb_poles()
    }
    pub fn nb_knots(&self) -> Result<i32> {
        if self.s()?.get_type()? == SurfaceType::Plane {
            self.c()?.nb_knots()
        } else {
            Err(Error::NoSuchObject("Adaptor3d_CurveOnSurface::NbKnots"))
        }
    }
    /// Bezier(): the pcurve's poles mapped onto the plane (planes only).
    pub fn bezier(&self) -> Result<BezierCurve> {
        if self.s()?.get_type()? != SurfaceType::Plane {
            return Err(Error::NoSuchObject("Adaptor3d_CurveOnSurface : Bezier"));
        }
        let bez2d = self.c()?.bezier()?;
        let plane = self.s()?.plane()?;
        let poles: Vec<Pnt> = bez2d.poles().iter().map(|p| to3d_pnt(&plane, p)).collect();
        Ok(if bez2d.is_rational() {
            BezierCurve::new_rational(poles, bez2d.weights())?
        } else {
            BezierCurve::new(poles)?
        })
    }
    /// BSpline(): the pcurve's poles mapped onto the plane (planes only).
    pub fn bspline(&self) -> Result<BSplineCurve> {
        if self.s()?.get_type()? != SurfaceType::Plane {
            return Err(Error::NoSuchObject("Adaptor3d_CurveOnSurface : BSpline"));
        }
        let b2 = self.c()?.bspline()?;
        let plane = self.s()?.plane()?;
        let poles: Vec<Pnt> = b2.poles().iter().map(|p| to3d_pnt(&plane, p)).collect();
        let knots = b2.knots().to_vec();
        let mults = b2.multiplicities().to_vec();
        Ok(if b2.is_rational() {
            BSplineCurve::new_rational(poles, b2.weights(), knots, mults, b2.degree(), b2.is_periodic(), false)?
        } else {
            BSplineCurve::new(poles, knots, mults, b2.degree(), b2.is_periodic())?
        })
    }

    /// EvalKPart: lines and circles on planes, and the isolines of elementary surfaces, become analytic.
    fn eval_kpart(&mut self) -> Result<()> {
        self.kind = CurveType::OtherCurve;
        let s = self.surface.as_ref().expect("surface");
        let c = self.curve.as_ref().expect("curve");
        let sty = s.get_type()?;
        let cty = c.get_type();
        let ang = precision::angular();
        if sty == SurfaceType::Plane {
            self.kind = cty;
            if self.kind == CurveType::Circle {
                self.circ = to3d_circ(&s.plane()?, &c.circle()?)?;
            } else if self.kind == CurveType::Line {
                let r = c.d1(0.)?;
                let sd = s.d1(r.p.x(), r.p.y())?;
                let mut v = Vec3::default();
                v.set_linear_form_a2(r.d1.x(), &sd.d1u, r.d1.y(), &sd.d1v);
                self.lin = Lin::from_pnt_dir(sd.p, Dir::from_vec(v)?);
            }
            return Ok(());
        }
        if cty != CurveType::Line {
            return Ok(());
        }
        let line = c.line()?;
        let d = *line.direction();
        let p = *line.location();
        let reverse_circ = |circ: &mut Circ| -> Result<()> {
            let mut ax = *circ.position();
            ax.set_direction(&ax.direction().reversed())?;
            circ.set_position(ax);
            Ok(())
        };
        if d.is_parallel(&DX2D, ang) {
            // Iso V.
            let mut circ = match sty {
                SurfaceType::Sphere => {
                    if (p.y().abs() - PI / 2.).abs() >= precision::p_confusion() {
                        let sph = s.sphere()?;
                        let axis = *sph.position();
                        Some((elslib::sphere_v_iso(&axis, sph.radius(), p.y()), axis))
                    } else {
                        None
                    }
                }
                SurfaceType::Cylinder => {
                    let cyl = s.cylinder()?;
                    let axis = *cyl.position();
                    Some((elslib::cylinder_v_iso(&axis, cyl.radius(), p.y()), axis))
                }
                SurfaceType::Cone => {
                    let cone = s.cone()?;
                    let axis = *cone.position();
                    Some((elslib::cone_v_iso(&axis, cone.ref_radius(), cone.semi_angle(), p.y()), axis))
                }
                SurfaceType::Torus => {
                    let t = s.torus()?;
                    let axis = *t.position();
                    Some((elslib::torus_v_iso(&axis, t.major_radius(), t.minor_radius(), p.y()), axis))
                }
                _ => None,
            };
            if let Some((ref mut circ, axis)) = circ {
                let drev = axis.x_direction().crossed(axis.y_direction())?;
                circ.rotate(&Ax1::new(*axis.location(), drev), p.x());
                if d.is_opposite(&DX2D, ang) {
                    reverse_circ(circ)?;
                }
                self.kind = CurveType::Circle;
                self.circ = *circ;
            }
        } else if d.is_parallel(&DY2D, ang) {
            // Iso U.
            match sty {
                SurfaceType::Sphere => {
                    let sph = s.sphere()?;
                    let axis = *sph.position();
                    let mut circ = elslib::sphere_u_iso(&axis, sph.radius(), 0.);
                    let drev = axis.x_direction().crossed(axis.direction())?;
                    circ.rotate(&Ax1::new(*axis.location(), drev), p.y());
                    let drev = axis.x_direction().crossed(axis.y_direction())?;
                    circ.rotate(&Ax1::new(*axis.location(), drev), p.x());
                    if d.is_opposite(&DY2D, ang) {
                        reverse_circ(&mut circ)?;
                    }
                    self.kind = CurveType::Circle;
                    self.circ = circ;
                }
                SurfaceType::Cylinder | SurfaceType::Cone => {
                    let mut lin = if sty == SurfaceType::Cylinder {
                        let cyl = s.cylinder()?;
                        elslib::cylinder_u_iso(cyl.position(), cyl.radius(), p.x())
                    } else {
                        let cone = s.cone()?;
                        elslib::cone_u_iso(cone.position(), cone.ref_radius(), cone.semi_angle(), p.x())
                    };
                    let mut tr = Vec3::from_dir(lin.direction());
                    tr.multiply(p.y());
                    lin.translate(&tr);
                    if d.is_opposite(&DY2D, ang) {
                        lin.reverse();
                    }
                    self.kind = CurveType::Line;
                    self.lin = lin;
                }
                SurfaceType::Torus => {
                    let t = s.torus()?;
                    let axis = *t.position();
                    let mut circ = elslib::torus_u_iso(&axis, t.major_radius(), t.minor_radius(), p.x());
                    let a = *circ.axis();
                    circ.rotate(&a, p.y());
                    if d.is_opposite(&DY2D, ang) {
                        reverse_circ(&mut circ)?;
                    }
                    self.kind = CurveType::Circle;
                    self.circ = circ;
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// EvalFirstLastSurf.
    fn eval_first_last_surf(&mut self) -> Result<()> {
        let c = self.curve.as_ref().expect("curve");
        let s = self.surface.as_ref().expect("surface");
        let mut lb = [0.0f64; 2];
        let mut rt = [0.0f64; 2];

        let first_par = c.first_parameter();
        let r = c.d1(first_par)?;
        let (uv, duv) = (r.p, r.d1);
        let mut ok = duv.magnitude() > TOL;
        if ok {
            ok = locate_any(&uv, &duv, s, &mut lb, &mut rt)?;
        }
        let first = if ok {
            compare_bounds(&mut lb, &mut rt);
            let t = s.u_trim(lb[0], rt[0], TOL)?;
            t.v_trim(lb[1], rt[1], TOL)?
        } else {
            s.clone()
        };

        let last_par = c.last_parameter();
        let r = c.d1(last_par)?;
        let uv = r.p;
        let mut duv = r.d1;
        duv.reverse();
        let mut ok = duv.magnitude() > TOL;
        if ok {
            ok = locate_any(&uv, &duv, s, &mut lb, &mut rt)?;
        }
        let last = if ok {
            compare_bounds(&mut lb, &mut rt);
            let t = s.u_trim(lb[0], rt[0], TOL)?;
            t.v_trim(lb[1], rt[1], TOL)?
        } else {
            s.clone()
        };
        self.first_surf = Some(first);
        self.last_surf = Some(last);
        Ok(())
    }
}

/// The switch of EvalFirstLastSurf on mySurface->GetType().
fn locate_any(uv: &Pnt2d, duv: &Vec2d, s: &SurfaceAdaptor, lb: &mut [f64; 2], rt: &mut [f64; 2]) -> Result<bool> {
    match s.get_type()? {
        SurfaceType::BSplineSurface => {
            locate_part(uv, duv, s, lb, rt)?;
            Ok(true)
        }
        SurfaceType::SurfaceOfRevolution | SurfaceType::SurfaceOfExtrusion => locate_part_rev_ext(uv, duv, s, lb, rt),
        SurfaceType::OffsetSurface => locate_part_offset(uv, duv, s, lb, rt),
        _ => Err(Error::NotImplemented("Adaptor3d_CurveOnSurface::EvalFirstLastSurf")),
    }
}

fn locate_part_rev_ext(
    uv: &Pnt2d,
    duv: &Vec2d,
    s: &SurfaceAdaptor,
    lb: &mut [f64; 2],
    rt: &mut [f64; 2],
) -> Result<bool> {
    let ahc = s.basis_curve()?;
    if ahc.get_type() == CurveType::BSplineCurve {
        let bs = ahc.bspline()?;
        let st = s.get_type()?;
        if st == SurfaceType::SurfaceOfExtrusion {
            locate1_coord_curve(1, uv, duv, &bs, lb, rt)?;
            locate2_coord_bounds(2, uv, duv, s.first_v_parameter(), s.last_v_parameter(), lb, rt);
        } else if st == SurfaceType::SurfaceOfRevolution {
            locate1_coord_curve(2, uv, duv, &bs, lb, rt)?;
            locate2_coord_bounds(1, uv, duv, s.first_u_parameter(), s.last_u_parameter(), lb, rt);
        }
        let (u1, u2) = reverse_param(lb[0], rt[0]);
        lb[0] = u1;
        rt[0] = u2;
        let (v1, v2) = reverse_param(lb[1], rt[1]);
        lb[1] = v1;
        rt[1] = v2;
        return Ok(true);
    }
    Ok(false)
}

fn locate_part_offset(
    uv: &Pnt2d,
    duv: &Vec2d,
    s: &SurfaceAdaptor,
    lb: &mut [f64; 2],
    rt: &mut [f64; 2],
) -> Result<bool> {
    let ahs = s.basis_surface()?;
    match ahs.get_type()? {
        SurfaceType::SurfaceOfRevolution | SurfaceType::SurfaceOfExtrusion => locate_part_rev_ext(uv, duv, &ahs, lb, rt),
        SurfaceType::BSplineSurface => {
            locate_part(uv, duv, &ahs, lb, rt)?;
            Ok(true)
        }
        _ => Ok(false),
    }
}

fn locate_part(uv: &Pnt2d, duv: &Vec2d, s: &SurfaceAdaptor, lb: &mut [f64; 2], rt: &mut [f64; 2]) -> Result<()> {
    let bs = s.bspline()?;
    let du_is_null = locate1_coord_surf(1, uv, duv, bs, lb, rt)?;
    let dv_is_null = locate1_coord_surf(2, uv, duv, bs, lb, rt)?;
    if du_is_null && !dv_is_null {
        locate2_coord_surf(1, uv, duv, bs, bs.u_knots(), lb, rt)?;
    } else if dv_is_null && !du_is_null {
        locate2_coord_surf(2, uv, duv, bs, bs.v_knots(), lb, rt)?;
    }
    Ok(())
}
