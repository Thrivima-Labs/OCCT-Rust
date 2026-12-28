//! BRepGProp_Face (ModelingAlgorithms/TKTopAlgo/BRepGProp/BRepGProp_Face.cxx/.lxx): a face seen as an integration
//! domain: its surface (a BRepAdaptor_Surface on the face's UV bounds), the current boundary pcurve (a
//! Geom2dAdaptor_Curve), the Gauss orders and subdivision knots OCCT picks for each surface and curve kind, and the
//! oriented surface normal `D1U ^ D1V`.

use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{Curve, GeomAdaptorCurve, GeomCurve, GeomSurface, HSurface, Surface};
use occt_gp::{Ax2d, Dir2d, Pnt, Pnt2d, Trsf2d, Vec2d, Vec3, XY};
use occt_math::integration::gauss_points_max;
use occt_math::poly::epsilon;
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::Orientation;
use occt_topo::top_loc::Location;
use occt_topo::topods::{Edge, Face};

use crate::adaptor::{Curve2dAdaptor, CurveType, SurfaceAdaptor, SurfaceType};
use crate::bnd2d::{add_2d_curve, uv_bounds, Box2d};
use crate::{Error, Result};

const PI: f64 = std::f64::consts::PI;

/// GeomAbs_IsoType (the two values BRepGProp_Face::Load uses).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IsoType {
    IsoU,
    IsoV,
}

/// BRepGProp_Face.
pub struct GFace {
    surface: Option<SurfaceAdaptor>,
    face: Face,
    face_surface: Option<HSurface>,
    face_location: Location,
    is_face_context_ready: bool,
    s_reverse: bool,
    is_use_span: bool,
    /// U and V are exchanged, see [`load_face_across`](GFace::load_face_across).
    exchanged: bool,
    curve: Option<Curve2dAdaptor>,
}

#[inline]
fn real_to_int(x: f64) -> i32 {
    x as i32
}

/// std::max for doubles: `a < b ? b : a`.
#[inline]
fn dmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}
/// std::min for doubles: `b < a ? b : a`.
#[inline]
fn dmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

const AS: f64 = -0.15;
const AL: f64 = -0.50;
const B: f64 = 1.0;
const C: f64 = 0.75;
const D: f64 = 0.25;

#[inline]
fn s_coeff(eps: f64) -> f64 {
    if eps < 0.1 {
        AS * (B + eps.log10()) + C
    } else {
        C
    }
}
#[inline]
fn l_coeff(eps: f64) -> f64 {
    if eps < 0.1 {
        AL * (B + eps.log10()) + D
    } else {
        D
    }
}

/// The knots of continuity C2 or less (multiplicity at least `degree − 2`), or `None` for a
/// periodic curve, whose knots `get_real_knots` shifts by periods: then every knot counts.
fn low_continuity(knots: &[f64], mults: &[i32], degree: i32, periodic: bool) -> Option<Vec<f64>> {
    if periodic {
        return None;
    }
    Some(
        knots
            .iter()
            .zip(mults)
            .filter(|(_, &m)| m >= degree - 2)
            .map(|(&k, _)| k)
            .collect(),
    )
}

/// `all` (bounds and the knots between, in order) as pieces broken at the knots in `breaks` (all
/// of them when `None`), each with the number of spans of `all` it covers.
fn pieces(all: &[f64], breaks: Option<&[f64]>) -> Vec<(f64, f64, usize)> {
    let mut out = Vec::new();
    let Some((&first, rest)) = all.split_first() else {
        return out;
    };
    let (mut a, mut n) = (first, 0);
    for (i, &k) in rest.iter().enumerate() {
        n += 1;
        let last = i + 1 == rest.len();
        if last || breaks.is_none_or(|b| b.contains(&k)) {
            out.push((a, k, n));
            a = k;
            n = 0;
        }
    }
    out
}

/// GetRealKnots: the knots strictly inside (theMin + Confusion, theMax - Confusion) framed by theMin and theMax.
fn get_real_knots(tmin: f64, tmax: f64, knots: &[f64]) -> Vec<f64> {
    let tol = occt_gp::precision::confusion();
    // OCCT indexes the knots from 1; `k(i)` is knots[i - 1].
    let k = |i: i32| knots[(i - 1) as usize];
    let iu = knots.len() as i32;
    let mut i = 0;
    let (mut start, mut end) = (0, 0);
    loop {
        i += 1;
        if i >= iu {
            break;
        }
        if start == 0 && k(i) > tmin + tol {
            start = i;
        }
        if end == 0 && k(i + 1) > tmax - tol {
            end = i;
        }
        if start != 0 && end != 0 {
            break;
        }
    }
    if start == 0 {
        start = iu;
    }
    let nb = 0.max(end - start + 1) + 2;
    let mut r = vec![0.0; nb as usize];
    r[0] = tmin;
    r[(nb - 1) as usize] = tmax;
    let mut idx = 1usize;
    let mut j = start;
    while j <= end {
        r[idx] = k(j);
        idx += 1;
        j += 1;
    }
    r
}

fn unwrap_basis_curve(mut c: &Curve) -> &Curve {
    while let Curve::Trimmed(t) = c {
        c = t.basis_curve();
    }
    c
}

/// Never below OCCT's order for a swept surface: `Gauss::compute_vinert_domain` takes the order along V for U too,
/// so a short profile's own order would leave eight points for the whole turn of a surface of revolution.
fn basis_curve_int_order(c: &Curve) -> i32 {
    match unwrap_basis_curve(c) {
        Curve::Bezier(b) => 9.max(b.degree() + 1),
        Curve::BSpline(b) => 9.max((b.degree() + 1) * (b.nb_knots() - 1)),
        _ => 9,
    }
}

fn basis_curve_s_degree(c: &Curve) -> i32 {
    match unwrap_basis_curve(c) {
        Curve::Line(_) => 1,
        Curve::Bezier(b) => b.degree(),
        Curve::BSpline(b) => b.degree(),
        _ => 2,
    }
}

fn basis_curve_subs(c: &Curve) -> i32 {
    match unwrap_basis_curve(c) {
        Curve::Circle(_) | Curve::Ellipse(_) => 4,
        Curve::BSpline(b) => b.nb_knots(),
        _ => 2,
    }
}

fn fill_basis_curve_knots(c: &Curve, first: f64, last: f64, knots: &mut [f64]) {
    match unwrap_basis_curve(c) {
        Curve::Circle(_) | Curve::Ellipse(_) => {
            knots[0] = 0.0;
            knots[1] = PI * 2.0 / 3.0;
            knots[2] = PI * 4.0 / 3.0;
            knots[3] = PI * 6.0 / 3.0;
        }
        Curve::BSpline(b) => {
            let src = b.knots();
            let n = knots.len();
            knots.copy_from_slice(&src[..n]);
        }
        _ => {
            knots[0] = first;
            knots[1] = last;
        }
    }
}

impl GFace {
    /// BRepGProp_Face(IsUseSpan)
    pub fn new(is_use_span: bool) -> GFace {
        GFace {
            surface: None,
            face: Face::default(),
            face_surface: None,
            face_location: Location::default(),
            is_face_context_ready: false,
            s_reverse: false,
            is_use_span,
            exchanged: false,
            curve: None,
        }
    }

    /// BRepGProp_Face(F, IsUseSpan)
    pub fn with_face(f: &Face, is_use_span: bool) -> Result<GFace> {
        let mut g = GFace::new(is_use_span);
        g.load_face(f)?;
        Ok(g)
    }

    #[inline]
    fn s(&self) -> &SurfaceAdaptor {
        self.surface
            .as_ref()
            .expect("BRepGProp_Face: no surface loaded")
    }
    #[inline]
    fn c(&self) -> &Curve2dAdaptor {
        self.curve
            .as_ref()
            .expect("BRepGProp_Face: no curve loaded")
    }

    /// The surface adaptor (BRepAdaptor_Surface).
    pub fn surface(&self) -> &SurfaceAdaptor {
        self.s()
    }

    /// The face as loaded (oriented FORWARD).
    pub fn face(&self) -> &Face {
        &self.face
    }

    /// Load(F)
    pub fn load_face(&mut self, f: &Face) -> Result<()> {
        let ff = f.oriented(Orientation::Forward);
        // BRepAdaptor_Surface::Initialize(F, Restriction = true)
        let (s, l) = bt::surface(&ff);
        if let Some(s) = &s {
            let (umin, umax, vmin, vmax) = uv_bounds(&ff)?;
            self.surface = Some(SurfaceAdaptor::new(
                s,
                umin,
                umax,
                vmin,
                vmax,
                *l.transformation(),
            )?);
        }
        self.face = ff;
        self.face_surface = s;
        self.face_location = l;
        self.is_face_context_ready = self.face_surface.is_some();
        self.s_reverse = f.orientation() == Orientation::Reversed;
        self.exchanged = false;
        Ok(())
    }

    /// [`load_face`](Self::load_face), with U and V exchanged where that makes for less work (not in OCCT;
    /// `vinert_full`). The integrals go across the face along U, at every node along its boundary. A
    /// round is a spline of hundreds of spans along its edge and one across: over all of those spans
    /// for every node of its two ends it took 3 s, the other way 0.03 s. The surface is turned over with
    /// its boundary, so that the normal and the way round the boundary both change their sign, and
    /// the integrals keep theirs.
    pub(crate) fn load_face_across(&mut self, f: &Face) -> Result<()> {
        self.load_face(f)?;
        // (The natural bounds are gone along as one line, not round.)
        if f.nb_children() == 0 {
            return Ok(());
        }
        let Some(s) = &self.surface else { return Ok(()) };
        let Surface::BSpline(b) = &**s.surface() else { return Ok(()) };
        let (u1, u2, v1, v2) = self.bounds();
        let count = |knots: &[f64], low: Option<Vec<f64>>, a: f64, b: f64| {
            low.as_deref().unwrap_or(knots).iter().filter(|&&k| k > a && k < b).count() + 1
        };
        let low = low_continuity(b.u_knots(), b.u_multiplicities(), b.u_degree(), b.is_u_periodic());
        let nu = count(b.u_knots(), low, u1, u2);
        let low = low_continuity(b.v_knots(), b.v_multiplicities(), b.v_degree(), b.is_v_periodic());
        let nv = count(b.v_knots(), low, v1, v2);
        // Pieces along the boundary, of four sides at least, times pieces across.
        if nu < 16 || 2 * (4 + nu) * nv >= (4 + nv) * nu {
            return Ok(());
        }
        let mut turned = b.clone();
        turned.exchange_uv();
        let at = *self.face_location.transformation();
        let turned = HSurface::new(Surface::BSpline(turned));
        self.surface = Some(SurfaceAdaptor::new(&turned, v1, v2, u1, u2, at)?);
        self.exchanged = true;
        Ok(())
    }

    /// Load(E): the pcurve of the edge on the face; false when the face has no surface or the edge no pcurve.
    pub fn load_edge(&mut self, e: &Edge) -> bool {
        if !self.is_face_context_ready {
            return false;
        }
        let (c, mut a, mut b, _) =
            bt::curve_on_surface_sl(e, self.face_surface.as_ref(), &self.face_location);
        let Some(mut c) = c else { return false };
        if e.orientation() == Orientation::Reversed {
            let x = a;
            a = c.reversed_parameter(b);
            b = c.reversed_parameter(x);
            c = HCurve2d::new(c.reversed());
        }
        if self.exchanged {
            let mut over = Trsf2d::default();
            over.set_mirror_ax2d(&Ax2d::new(Pnt2d::new(0., 0.), Dir2d::new(1., 1.).expect("a direction")));
            let Ok(turned) = c.transformed(&over) else { return false };
            c = HCurve2d::new(turned);
        }
        self.curve = Some(Curve2dAdaptor::new(&c, a, b));
        true
    }

    pub(crate) fn is_exchanged(&self) -> bool {
        self.exchanged
    }

    /// Whether the boundary curve is none of the elementary ones.
    pub(crate) fn is_curve_a_spline(&self) -> bool {
        use CurveType::{BSplineCurve, BezierCurve, OffsetCurve, OtherCurve};
        let kind = self.curve.as_ref().map(Curve2dAdaptor::get_type);
        matches!(kind, Some(BSplineCurve | BezierCurve | OffsetCurve | OtherCurve))
    }

    /// Load(IsFirstParam, IsoType): an iso line of the parameter domain as the boundary curve.
    pub fn load_iso(&mut self, is_first_param: bool, iso: IsoType) {
        let (u1, u2, v1, v2) = self.bounds();
        let (len, loc, dir) = match iso {
            IsoType::IsoU => {
                if is_first_param {
                    (v2 - v1, (u1, v2), (0., -1.))
                } else {
                    (v2 - v1, (u2, v1), (0., 1.))
                }
            }
            IsoType::IsoV => {
                if is_first_param {
                    (u2 - u1, (u1, v1), (1., 0.))
                } else {
                    (u2 - u1, (u2, v2), (-1., 0.))
                }
            }
        };
        let d = Dir2d::new(dir.0, dir.1).expect("unit direction");
        let lin = Line2d::new(Ax2d::new(Pnt2d(XY::new(loc.0, loc.1)), d));
        let c: HCurve2d = HCurve2d::new(Curve2d::Line(lin));
        self.curve = Some(Curve2dAdaptor::new(&c, 0., len));
    }

    /// Bounds(U1, U2, V1, V2)
    #[inline]
    pub fn bounds(&self) -> (f64, f64, f64, f64) {
        let s = self.s();
        (
            s.first_u_parameter(),
            s.last_u_parameter(),
            s.first_v_parameter(),
            s.last_v_parameter(),
        )
    }

    /// Normal(U, V, P, VNor): the point and `D1U ^ D1V`, reversed on a REVERSED face.
    #[inline]
    pub fn normal(&self, u: f64, v: f64) -> Result<(Pnt, Vec3)> {
        let (p, d1u, d1v) = self.s().d1(u, v)?;
        let mut n = d1u.crossed(&d1v);
        if self.s_reverse {
            n.reverse();
        }
        Ok((p, n))
    }

    /// [`normal`](Self::normal) with the surface evaluated spanwise (`SurfaceAdaptor::d1_spanwise`).
    pub fn normal_spanwise(&self, u: f64, v: f64) -> Result<(Pnt, Vec3)> {
        let (p, d1u, d1v) = self.s().d1_spanwise(u, v)?;
        let mut n = d1u.crossed(&d1v);
        if self.s_reverse {
            n.reverse();
        }
        Ok((p, n))
    }

    /// D12d(U, P, V1) on the current curve.
    #[inline]
    pub fn d12d(&self, u: f64) -> Result<(Pnt2d, Vec2d)> {
        self.c().d1(u)
    }
    #[inline]
    pub fn first_parameter(&self) -> f64 {
        self.c().first_parameter()
    }
    #[inline]
    pub fn last_parameter(&self) -> f64 {
        self.c().last_parameter()
    }

    /// UIntegrationOrder
    pub fn u_integration_order(&self) -> i32 {
        let s = self.s();
        let nu = match s.get_type() {
            SurfaceType::Plane => 4,
            SurfaceType::BezierSurface => 4.max(s.bezier().expect("Bezier").u_degree() + 1),
            SurfaceType::BSplineSurface => {
                let b = s.bspline().expect("B-spline");
                4.max((b.u_degree() + 1) * (b.nb_u_knots() - 1))
            }
            SurfaceType::SurfaceOfExtrusion => {
                if let Surface::LinearExtrusion(e) = &**s.surface() {
                    basis_curve_int_order(e.basis_curve())
                } else {
                    9
                }
            }
            _ => 9,
        };
        8.max(2 * nu)
    }

    /// VIntegrationOrder
    pub fn v_integration_order(&self) -> i32 {
        let s = self.s();
        let nv = match s.get_type() {
            SurfaceType::Plane => 4,
            SurfaceType::BezierSurface => 4.max(s.bezier().expect("Bezier").v_degree() + 1),
            SurfaceType::BSplineSurface => {
                let b = s.bspline().expect("B-spline");
                4.max((b.v_degree() + 1) * (b.nb_v_knots() - 1))
            }
            SurfaceType::SurfaceOfRevolution => {
                if let Surface::Revolution(r) = &**s.surface() {
                    basis_curve_int_order(r.basis_curve())
                } else {
                    9
                }
            }
            _ => 9,
        };
        8.max(2 * nv)
    }

    /// IntegrationOrder: the Gauss order along the current curve.
    pub fn integration_order(&self) -> i32 {
        let n = match self.c().get_type() {
            CurveType::Line => 2,
            CurveType::Circle | CurveType::Ellipse | CurveType::Hyperbola | CurveType::Parabola => {
                9
            }
            CurveType::BezierCurve => match &**self.c().curve() {
                Curve2d::Bezier(b) => b.degree() + 1,
                _ => unreachable!(),
            },
            CurveType::BSplineCurve => match &**self.c().curve() {
                Curve2d::BSpline(b) => (b.degree() + 1) * (b.nb_knots() - 1),
                _ => unreachable!(),
            },
            _ => 9,
        };
        4.max(2 * n)
    }

    /// SIntOrder(Eps)
    pub fn s_int_order(&self, eps: f64) -> i32 {
        let s = self.s();
        let (nu, nv) = match s.get_type() {
            SurfaceType::Plane => (1, 1),
            SurfaceType::Cylinder | SurfaceType::Cone => (2, 1),
            SurfaceType::Sphere | SurfaceType::Torus => (2, 2),
            SurfaceType::BezierSurface => {
                let b = s.bezier().expect("Bezier");
                (b.u_degree(), b.v_degree())
            }
            SurfaceType::BSplineSurface => {
                let b = s.bspline().expect("B-spline");
                (b.u_degree(), b.v_degree())
            }
            SurfaceType::SurfaceOfRevolution => {
                let nv = if let Surface::Revolution(r) = &**s.surface() {
                    basis_curve_s_degree(r.basis_curve())
                } else {
                    2
                };
                (2, nv)
            }
            SurfaceType::SurfaceOfExtrusion => {
                let nu = if let Surface::LinearExtrusion(e) = &**s.surface() {
                    basis_curve_s_degree(e.basis_curve())
                } else {
                    2
                };
                (nu, 1)
            }
            _ => (2, 2),
        };
        real_to_int((s_coeff(eps) * (nu + 1).max(nv + 1) as f64).ceil()).min(gauss_points_max())
    }

    /// SUIntSubs
    pub fn su_int_subs(&self) -> i32 {
        let s = self.s();
        let n = match s.get_type() {
            SurfaceType::Plane => 2,
            SurfaceType::Cylinder
            | SurfaceType::Cone
            | SurfaceType::Sphere
            | SurfaceType::Torus
            | SurfaceType::SurfaceOfRevolution => 4,
            SurfaceType::BezierSurface => 2,
            SurfaceType::BSplineSurface => s.bspline().expect("B-spline").nb_u_knots(),
            SurfaceType::SurfaceOfExtrusion => {
                if let Surface::LinearExtrusion(e) = &**s.surface() {
                    basis_curve_subs(e.basis_curve())
                } else {
                    2
                }
            }
            _ => 2,
        };
        n - 1
    }

    /// SVIntSubs
    pub fn sv_int_subs(&self) -> i32 {
        let s = self.s();
        let n = match s.get_type() {
            SurfaceType::Plane => 2,
            SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::SurfaceOfExtrusion => 2,
            SurfaceType::Sphere => 3,
            SurfaceType::Torus => 4,
            SurfaceType::BezierSurface => 2,
            SurfaceType::BSplineSurface => s.bspline().expect("B-spline").nb_v_knots(),
            SurfaceType::SurfaceOfRevolution => {
                if let Surface::Revolution(r) = &**s.surface() {
                    basis_curve_subs(r.basis_curve())
                } else {
                    2
                }
            }
            _ => 2,
        };
        n - 1
    }

    /// UKnots(Knots): `knots` has SUIntSubs() + 1 entries.
    pub fn u_knots(&self, knots: &mut [f64]) {
        let s = self.s();
        match s.get_type() {
            SurfaceType::Cylinder
            | SurfaceType::Cone
            | SurfaceType::Sphere
            | SurfaceType::Torus
            | SurfaceType::SurfaceOfRevolution => {
                knots[0] = 0.0;
                knots[1] = PI * 2.0 / 3.0;
                knots[2] = PI * 4.0 / 3.0;
                knots[3] = PI * 6.0 / 3.0;
            }
            SurfaceType::BSplineSurface => {
                let src = s.bspline().expect("B-spline").u_knots();
                let n = knots.len();
                knots.copy_from_slice(&src[..n]);
            }
            SurfaceType::SurfaceOfExtrusion => {
                if let Surface::LinearExtrusion(e) = &**s.surface() {
                    fill_basis_curve_knots(
                        e.basis_curve(),
                        s.first_u_parameter(),
                        s.last_u_parameter(),
                        knots,
                    );
                } else {
                    knots[0] = s.first_u_parameter();
                    knots[1] = s.last_u_parameter();
                }
            }
            _ => {
                knots[0] = s.first_u_parameter();
                knots[1] = s.last_u_parameter();
            }
        }
    }

    /// VKnots(Knots): `knots` has SVIntSubs() + 1 entries.
    pub fn v_knots(&self, knots: &mut [f64]) {
        let s = self.s();
        match s.get_type() {
            SurfaceType::Sphere => {
                knots[0] = -PI / 2.0;
                knots[1] = 0.0;
                knots[2] = PI / 2.0;
            }
            SurfaceType::Torus => {
                knots[0] = 0.0;
                knots[1] = PI * 2.0 / 3.0;
                knots[2] = PI * 4.0 / 3.0;
                knots[3] = PI * 6.0 / 3.0;
            }
            SurfaceType::BSplineSurface => {
                let src = s.bspline().expect("B-spline").v_knots();
                let n = knots.len();
                knots.copy_from_slice(&src[..n]);
            }
            SurfaceType::SurfaceOfRevolution => {
                if let Surface::Revolution(r) = &**s.surface() {
                    fill_basis_curve_knots(
                        r.basis_curve(),
                        s.first_v_parameter(),
                        s.last_v_parameter(),
                        knots,
                    );
                } else {
                    knots[0] = s.first_v_parameter();
                    knots[1] = s.last_v_parameter();
                }
            }
            _ => {
                knots[0] = s.first_v_parameter();
                knots[1] = s.last_v_parameter();
            }
        }
    }

    /// LIntOrder(Eps)
    pub fn l_int_order(&self, eps: f64) -> Result<i32> {
        let c = self.c();
        let mut bx = Box2d::default();
        add_2d_curve(
            c.curve(),
            c.first_parameter(),
            c.last_parameter(),
            1.0e-7,
            &mut bx,
        )?;
        let (_xmin, ymin, _xmax, ymax) = bx.get()?;
        let s = self.s();
        let vmin = s.first_v_parameter();
        let vmax = s.last_v_parameter();
        let dv = vmax - vmin;
        let r = if dv > epsilon(1.) {
            dmin((ymax - ymin) / dv, 1.)
        } else {
            1.
        };
        let r_int = real_to_int((self.sv_int_subs() as f64 * r).ceil());
        let l_subs = self.l_int_subs();
        let ns = (self.s_int_order(1.) * r_int / l_subs).max(1) as f64;
        let mut nl = match c.get_type() {
            CurveType::Line => 1.,
            CurveType::Circle | CurveType::Ellipse | CurveType::Parabola => 6.,
            CurveType::Hyperbola => 9.,
            CurveType::BezierCurve => match &**c.curve() {
                Curve2d::Bezier(b) => b.degree() as f64,
                _ => unreachable!(),
            },
            CurveType::BSplineCurve => match &**c.curve() {
                Curve2d::BSpline(b) => b.degree() as f64,
                _ => unreachable!(),
            },
            _ => 9.,
        };
        nl = dmax(nl, ns);
        let nn = real_to_int(if l_subs <= 4 {
            (l_coeff(eps) * (nl + 1.)).ceil()
        } else {
            nl + 1.
        });
        Ok(nn.min(gauss_points_max()))
    }

    /// LIntSubs
    pub fn l_int_subs(&self) -> i32 {
        let c = self.c();
        let n = match c.get_type() {
            CurveType::Line => 2,
            CurveType::Circle | CurveType::Ellipse => 4,
            CurveType::Parabola | CurveType::Hyperbola => 2,
            CurveType::BSplineCurve => match &**c.curve() {
                Curve2d::BSpline(b) => b.nb_knots(),
                _ => unreachable!(),
            },
            _ => 2,
        };
        n - 1
    }

    /// LKnots(Knots): `knots` has LIntSubs() + 1 entries.
    pub fn l_knots(&self, knots: &mut [f64]) {
        let c = self.c();
        match c.get_type() {
            CurveType::Circle | CurveType::Ellipse => {
                knots[0] = 0.0;
                knots[1] = PI * 2.0 / 3.0;
                knots[2] = PI * 4.0 / 3.0;
                knots[3] = PI * 6.0 / 3.0;
            }
            CurveType::BSplineCurve => match &**c.curve() {
                Curve2d::BSpline(b) => {
                    let n = knots.len();
                    knots.copy_from_slice(&b.knots()[..n]);
                }
                _ => unreachable!(),
            },
            _ => {
                knots[0] = c.first_parameter();
                knots[1] = c.last_parameter();
            }
        }
    }

    /// GetUKnots(UMin, UMax): the span bounds in U when spans are used (B-spline surface, or extrusion of a
    /// B-spline curve), else [UMin, UMax].
    pub fn get_u_knots(&self, umin: f64, umax: f64) -> Result<Vec<f64>> {
        let s = self.s();
        let is_s_bspline = s.get_type() == SurfaceType::BSplineSurface;
        let mut basis = None;
        if !is_s_bspline {
            if let Some(occt_geom::Surface::LinearExtrusion(e)) = Some(&**s.surface()) {
                let a = GeomAdaptorCurve::new(e.basis_curve()).map_err(Error::Geom)?;
                if a.get_type() == occt_geom::CurveType::BSplineCurve {
                    basis = Some(a);
                }
            }
        }
        if self.is_use_span && (is_s_bspline || basis.is_some()) {
            if is_s_bspline {
                Ok(get_real_knots(
                    umin,
                    umax,
                    s.bspline().expect("B-spline").u_knots(),
                ))
            } else {
                let a = basis.expect("basis");
                let b = a.bspline().map_err(Error::Geom)?;
                Ok(get_real_knots(umin, umax, b.knots()))
            }
        } else {
            Ok(vec![umin, umax])
        }
    }

    /// The U spans of [`get_u_knots`](Self::get_u_knots) gathered into pieces broken only at the
    /// knots of continuity C2 or less (not in OCCT; `vinert_full`), each with the number of knot
    /// spans it covers. The integrands take the surface's first derivatives, so across a knot of
    /// higher continuity they stay at least C2, smooth enough for the Kronrod error estimate;
    /// across a C2 knot (a cubic's simple knot) they are only C1 and the estimate can pass a value
    /// 5e-9 off at 1e-9. Splitting at every knot of a densely knotted surface (hundreds, on a
    /// fitted envelope) multiplies the work by the knot count whatever the tolerance.
    pub fn u_pieces(&self, umin: f64, umax: f64) -> Result<Vec<(f64, f64, usize)>> {
        let all = self.get_u_knots(umin, umax)?;
        let s = self.s();
        if s.get_type() == SurfaceType::BSplineSurface {
            let b = s.bspline().expect("B-spline");
            let low = low_continuity(
                b.u_knots(),
                b.u_multiplicities(),
                b.u_degree(),
                b.is_u_periodic(),
            );
            return Ok(pieces(&all, low.as_deref()));
        }
        if let Surface::LinearExtrusion(e) = &**s.surface() {
            if let Curve::BSpline(b) = &**e.basis_curve() {
                let low =
                    low_continuity(b.knots(), b.multiplicities(), b.degree(), b.is_periodic());
                return Ok(pieces(&all, low.as_deref()));
            }
        }
        Ok(pieces(&all, None))
    }

    /// The current curve's spans of [`get_t_knots`](Self::get_t_knots) gathered into pieces broken
    /// only at the curve's knots of continuity C2 or less, as [`u_pieces`](Self::u_pieces).
    pub fn t_pieces(&self, tmin: f64, tmax: f64) -> Vec<(f64, f64, usize)> {
        let all = self.get_t_knots(tmin, tmax);
        if all.len() > 2 {
            if let Curve2d::BSpline(b) = &**self.c().curve() {
                let low =
                    low_continuity(b.knots(), b.multiplicities(), b.degree(), b.is_periodic());
                return pieces(&all, low.as_deref());
            }
        }
        pieces(&all, None)
    }

    /// The parameters in `(tmin, tmax)` where the current curve crosses a V knot of the surface
    /// (not in OCCT). The integrand of the outer integral, along the curve, follows V: at a knot
    /// of low continuity it has a kink or a jump (a C0 knot of a B-spline surface makes the
    /// tangent, and so the cone's integrand, jump), and an adaptive rule that does not know where
    /// can converge on a wrong value with a small error estimate. A B-spline surface's V knots
    /// count, and those of the basis curve of a surface of revolution (V runs along it).
    pub fn v_knot_crossings(&self, tmin: f64, tmax: f64) -> Result<Vec<f64>> {
        let s = self.s();
        // Only knots of continuity C2 or less: across the others the integrand is smooth (see
        // `u_pieces`).
        let knots: Vec<f64> = if s.get_type() == SurfaceType::BSplineSurface {
            let b = s.bspline().expect("B-spline");
            low_continuity(
                b.v_knots(),
                b.v_multiplicities(),
                b.v_degree(),
                b.is_v_periodic(),
            )
            .unwrap_or_else(|| b.v_knots().to_vec())
        } else if let Surface::Revolution(r) = &**s.surface() {
            match &**r.basis_curve() {
                Curve::BSpline(b) => {
                    low_continuity(b.knots(), b.multiplicities(), b.degree(), b.is_periodic())
                        .unwrap_or_else(|| b.knots().to_vec())
                }
                _ => return Ok(Vec::new()),
            }
        } else {
            return Ok(Vec::new());
        };
        let (_, _, v1, v2) = self.bounds();
        let tol = occt_gp::precision::confusion();
        let inner: Vec<f64> = knots
            .into_iter()
            .filter(|&k| k > v1 + tol && k < v2 - tol)
            .collect();
        if inner.is_empty() || tmax <= tmin {
            return Ok(Vec::new());
        }
        let c = self.c();
        let v_at = |t: f64| -> Result<f64> { Ok(c.d1(t)?.0.y()) };
        // a sign change of V − knot between samples, then bisection; a curve that only touches a
        // knot line has no jump there to find
        const SAMPLES: usize = 64;
        let mut out = Vec::new();
        let mut t0 = tmin;
        let mut w0 = v_at(t0)?;
        for i in 1..=SAMPLES {
            let t1 = tmin + (tmax - tmin) * i as f64 / SAMPLES as f64;
            let w1 = v_at(t1)?;
            for &k in &inner {
                if (w0 - k) * (w1 - k) < 0. {
                    let (mut a, mut b, mut fa) = (t0, t1, w0 - k);
                    for _ in 0..100 {
                        let m = 0.5 * (a + b);
                        if !(m > a && m < b) {
                            break;
                        }
                        let fm = v_at(m)? - k;
                        if (fm < 0.) == (fa < 0.) {
                            a = m;
                            fa = fm;
                        } else {
                            b = m;
                        }
                    }
                    out.push(0.5 * (a + b));
                }
            }
            t0 = t1;
            w0 = w1;
        }
        out.sort_by(f64::total_cmp);
        Ok(out)
    }

    /// GetTKnots(TMin, TMax): the curve's span bounds when spans are used on a B-spline surface.
    pub fn get_t_knots(&self, tmin: f64, tmax: f64) -> Vec<f64> {
        let is_bspline = self.s().get_type() == SurfaceType::BSplineSurface;
        if self.is_use_span && is_bspline {
            // GetCurveKnots
            let c = self.c();
            if c.get_type() == CurveType::BSplineCurve {
                match &**c.curve() {
                    Curve2d::BSpline(b) => get_real_knots(tmin, tmax, b.knots()),
                    _ => unreachable!(),
                }
            } else {
                vec![tmin, tmax]
            }
        } else {
            vec![tmin, tmax]
        }
    }
}
