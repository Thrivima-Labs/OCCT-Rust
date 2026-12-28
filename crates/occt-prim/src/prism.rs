//! BRepSweep_Translation, BRepSweep_Prism and BRepPrimAPI_MakePrism: the linear sweep of a shape along a vector
//! (or a direction, infinite or semi-infinite).

use crate::error::{Error, Result};
use crate::sweep::{as_edge, as_face, as_vertex, build_curves_3d, is_really_closed, NumShape, Sweep, SweepCore, SweepKind};
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{
    CurveType, CylindricalSurface, GeomAdaptorCurve, GeomAdaptorSurface, Line, Plane, Surface, SurfaceOfLinearExtrusion,
    SurfaceType,
};
use occt_gp::{precision, Ax3, Cylinder, Dir, Dir2d, Lin, Lin2d, Pln, Pnt2d, Trsf, Vec3};
use occt_topo::brep::tool;
use occt_topo::{Builder, Edge, Face, Location, Orientation, Shape, ShapeEnum};
use std::sync::Arc;

const CONFUSION: f64 = precision::confusion();
const PCONFUSION: f64 = precision::p_confusion();

/// BRepSweep_Translation's own data.
#[derive(Debug, Clone)]
pub struct Translation {
    pub vec: Vec3,
    pub canonize: bool,
}

/// The face's surface is a plane for GeomAdaptor_Surface (a Geom_Plane, or a rectangular trimmed one).
fn is_plane_face(f: &Shape) -> Result<bool> {
    let (s, _) = tool::surface(&as_face(f));
    let Some(s) = s else { return Ok(false) };
    Ok(GeomAdaptorSurface::new(&s)?.get_type() == SurfaceType::Plane)
}

/// SetThePCurve (BRepSweep_Translation.cxx): on a non-planar face that already has a pcurve for the edge, the two
/// become a seam (ordered by the orientation).
fn set_the_pcurve(e: &Edge, f: &Face, o: Orientation, c: HCurve2d) -> Result<()> {
    let (s, _) = tool::surface(f);
    let is_plane = matches!(s.as_deref(), Some(Surface::Plane(_)));
    let oc = if is_plane { None } else { tool::curve_on_surface(e, f).0 };
    let b = Builder;
    match oc {
        None => b.update_edge_pcurve_face(e, Some(c), f, CONFUSION)?,
        Some(oc) => {
            if o == Orientation::Reversed {
                b.update_edge_pcurves_face(e, Some(oc), Some(c), f, CONFUSION)?
            } else {
                b.update_edge_pcurves_face(e, Some(c), Some(oc), f, CONFUSION)?
            }
        }
    }
    Ok(())
}

/// The plane holding `d` that a Bezier or B-spline curve with these poles lies in, when there is
/// one and the curve runs across `d` without turning back (so the extrusion is a simple strip of
/// it): every pole within `CONFUSION` of the plane through the first pole, `d`, and the pole
/// furthest from that line, and the poles' progress along the plane square to `d` never falling
/// back by more than `CONFUSION`.
///
/// The plane is made from the poles, never from a tangent of the curve: a curve that bows out of
/// its plane by a rounding (the shadow of a drum's end seen almost edge on, the top of an ellipse
/// 2e-7 wide) can start square to it, and a plane through that tangent stands square to the
/// curve. Its x direction is the curve's progress across `d`, its normal that × `d`, as OCCT
/// orients the plane of a line's extrusion by the line's direction. The tilt the `CONFUSION` test
/// leaves the plane is at most `CONFUSION` over the curve's spread across `d`, so the whole strip
/// stays within `CONFUSION` of it however small that spread; a spread within `CONFUSION` is no
/// strip, and stays an extrusion.
fn spline_extrusion_plane(poles: &[occt_gp::Pnt], d: &Dir) -> Result<Option<Plane>> {
    let (Some(&p0), Some(&pz)) = (poles.first(), poles.last()) else {
        return Ok(None);
    };
    let dv = Vec3::from_dir(d);
    let mut best_n = Vec3::default();
    let mut best_mag = 0.0;
    for &p in &poles[1..] {
        let n = Vec3::from_points(&p0, &p).crossed(&dv);
        let m = n.magnitude();
        if m > best_mag {
            best_mag = m;
            best_n = n;
        }
    }
    if best_mag <= CONFUSION {
        return Ok(None);
    }
    let n_unit = best_n.multiplied(1.0 / best_mag);
    if !poles.iter().all(|&p| Vec3::from_points(&p0, &p).dot(&n_unit).abs() <= CONFUSION) {
        return Ok(None);
    }
    // across `d` in the plane, the way the curve runs from its first pole to its last
    let mut w = dv.crossed(&n_unit);
    if Vec3::from_points(&p0, &pz).dot(&w) < 0.0 {
        w = w.reversed();
    }
    let at = |p: &occt_gp::Pnt| Vec3::from_points(&p0, p).dot(&w);
    if poles.windows(2).any(|q| at(&q[1]) < at(&q[0]) - CONFUSION) {
        return Ok(None);
    }
    let spread = poles.iter().map(at).fold(f64::NEG_INFINITY, f64::max)
        - poles.iter().map(at).fold(f64::INFINITY, f64::min);
    if spread <= CONFUSION {
        return Ok(None);
    }
    let z = w.crossed(&dv);
    let mut ax3 = Ax3::new(p0, Dir::from_vec(z)?, Dir::from_vec(w)?)?;
    if d.dot(ax3.y_direction()) < 0. {
        ax3.y_reverse();
    }
    Ok(Some(Plane::from_pln(&Pln::new(ax3))))
}

/// GeomAdaptor_SurfaceOfLinearExtrusion(HC, D)::GetType, Plane and Cylinder: the canonical surface of the extrusion
/// of a line (plane), a circle (plane or cylinder) or another conic (plane), when there is one.
fn canonical_extrusion(hc: &GeomAdaptorCurve, d: &Dir) -> Result<Option<Surface>> {
    let ang = precision::angular();
    let kind = match hc.get_type() {
        CurveType::Line => {
            if !d.is_parallel(hc.line()?.direction(), ang) {
                Some(SurfaceType::Plane)
            } else {
                None
            }
        }
        CurveType::Circle => {
            let n = *hc.circle()?.axis().direction();
            if d.is_parallel(&n, ang) {
                Some(SurfaceType::Cylinder)
            } else if d.is_normal(&n, ang) {
                Some(SurfaceType::Plane)
            } else {
                None
            }
        }
        CurveType::Ellipse => d.is_normal(hc.ellipse()?.axis().direction(), ang).then_some(SurfaceType::Plane),
        CurveType::Parabola => d.is_normal(hc.parabola()?.axis().direction(), ang).then_some(SurfaceType::Plane),
        CurveType::Hyperbola => d.is_normal(hc.hyperbola()?.axis().direction(), ang).then_some(SurfaceType::Plane),
        CurveType::BezierCurve | CurveType::BSplineCurve => {
            // A departure from OCCT, whose GeomAdaptor_SurfaceOfLinearExtrusion keeps every
            // Bezier or B-spline extrusion as it is: one whose curve lies in a plane holding `d`
            // is that plane (faces to fillet, a column cut from a Bezier patch, need it).
            let poles = if hc.get_type() == CurveType::BezierCurve {
                hc.bezier()?.poles()
            } else {
                hc.bspline()?.poles()
            };
            return Ok(spline_extrusion_plane(poles, d)?.map(Surface::Plane));
        }
        _ => None,
    };
    match kind {
        Some(SurfaceType::Plane) => {
            let mut ufirst = hc.first_parameter();
            let mut ulast = hc.last_parameter();
            if precision::is_negative_infinite(ufirst) && precision::is_positive_infinite(ulast) {
                ufirst = -100.;
                ulast = 100.;
            } else if precision::is_negative_infinite(ufirst) {
                ufirst = ulast - 200.;
            } else if precision::is_positive_infinite(ulast) {
                ulast = ufirst + 200.;
            }
            let deltau = (ulast - ufirst) / 20.;
            let mut p = occt_gp::Pnt::default();
            let mut d1u = Vec3::default();
            let mut new_z = Vec3::default();
            for i in 1..=21 {
                let prm = ufirst + (i - 1) as f64 * deltau;
                let r = hc.d1(prm)?;
                p = r.p;
                d1u = r.d1;
                new_z = d1u.normalized()?.crossed(&Vec3::from_dir(d));
                if new_z.magnitude() > 1.0e-12 {
                    break;
                }
            }
            let mut ax3 = Ax3::new(p, Dir::from_vec(new_z)?, Dir::from_vec(d1u)?)?;
            if d.dot(ax3.y_direction()) < 0. {
                ax3.y_reverse();
            }
            Ok(Some(Surface::Plane(Plane::from_pln(&Pln::new(ax3)))))
        }
        Some(SurfaceType::Cylinder) => {
            let c = hc.circle()?;
            let mut ax3 = Ax3::from_ax2(c.position());
            if d.dot(c.axis().direction()) < 0. {
                ax3.z_reverse();
            }
            let cyl = Cylinder::new(ax3, c.radius())?;
            Ok(Some(Surface::Cylinder(CylindricalSurface::from_cylinder(&cyl))))
        }
        _ => Ok(None),
    }
}

impl SweepKind for Translation {
    fn make_empty_vertex(&self, c: &mut SweepCore, gen_v: &Shape, dir_v: &NumShape) -> Result<Shape> {
        let v = as_vertex(gen_v);
        let mut p = tool::pnt(&v);
        if dir_v.index == 2 {
            p.transform(c.location.transformation());
        }
        Ok(Builder.make_vertex(&p, tool::tolerance_vertex(&v)).into_shape())
    }

    fn make_empty_directing_edge(&self, _c: &mut SweepCore, gen_v: &Shape, _dir_e: &NumShape) -> Result<Shape> {
        let v = as_vertex(gen_v);
        let p = tool::pnt(&v);
        let l = Lin::from_pnt_dir(p, Dir::from_vec(self.vec)?);
        let gl = Arc::new(occt_geom::Curve::Line(Line::from_lin(&l)));
        Ok(Builder.make_edge(Some(gl), tool::tolerance_vertex(&v)).into_shape())
    }

    fn make_empty_generating_edge(&self, c: &mut SweepCore, gen_e: &Shape, dir_v: &NumShape) -> Result<Shape> {
        let e = as_edge(gen_e);
        let b = Builder;
        if tool::degenerated(&e) {
            let ne = b.make_edge_empty();
            b.update_edge_tol(&ne, tool::tolerance_edge(&e))?;
            b.degenerated(&ne, true)?;
            return Ok(ne.into_shape());
        }
        let (cu, l, _, _) = tool::curve(&e);
        let cu = match cu {
            Some(cu) => {
                let mut cc = cu.transformed(l.transformation())?;
                if dir_v.index == 2 {
                    cc = cc.transformed(c.location.transformation())?;
                }
                Some(Arc::new(cc))
            }
            None => None,
        };
        Ok(b.make_edge(cu, tool::tolerance_edge(&e)).into_shape())
    }

    fn set_parameters(&self, _c: &SweepCore, new_f: &Shape, new_v: &Shape, gen_f: &Shape, gen_v: &Shape, _d: &NumShape) -> Result<()> {
        let p = tool::parameters(&as_vertex(gen_v), &as_face(gen_f))?;
        Builder.update_vertex_on_face(&as_vertex(new_v), p.x(), p.y(), &as_face(new_f), PCONFUSION)?;
        Ok(())
    }

    fn set_directing_parameter(&self, _c: &SweepCore, new_e: &Shape, new_v: &Shape, _g: &Shape, _de: &NumShape, dir_v: &NumShape) -> Result<()> {
        let param = if dir_v.index == 2 { self.vec.magnitude() } else { 0. };
        Builder.update_vertex_on_edge(&as_vertex(new_v), param, &as_edge(new_e), PCONFUSION)?;
        Ok(())
    }

    fn set_generating_parameter(&self, _c: &SweepCore, new_e: &Shape, new_v: &Shape, gen_e: &Shape, gen_v: &Shape, _d: &NumShape) -> Result<()> {
        let vbid = as_vertex(new_v).oriented(gen_v.orientation());
        let par = tool::parameter(&as_vertex(gen_v), &as_edge(gen_e))?;
        Builder.update_vertex_on_edge(&vbid, par, &as_edge(new_e), PCONFUSION)?;
        Ok(())
    }

    fn make_empty_face(&self, c: &mut SweepCore, gen_s: &Shape, dir_s: &NumShape) -> Result<Shape> {
        let (s, toler) = if dir_s.typ == ShapeEnum::Edge {
            let e = as_edge(gen_s);
            let (cu, l, first, last) = tool::curve(&e);
            let cu = cu.ok_or(Error::NotImplemented("BRepSweep_Translation: edge without a 3D curve"))?;
            let toler = tool::tolerance_edge(&e);
            let cc: occt_geom::HCurve = Arc::new(cu.transformed(l.transformation())?);
            let d = Dir::from_vec(self.vec)?.reversed();
            let canon = if self.canonize {
                let hc = GeomAdaptorCurve::with_bounds(&cc, first, last)?;
                canonical_extrusion(&hc, &d)?
            } else {
                None
            };
            let s = match canon {
                Some(s) => s,
                None => Surface::LinearExtrusion(SurfaceOfLinearExtrusion::new(cc, d)),
            };
            (s, toler)
        } else {
            let f = as_face(gen_s);
            let (s, l) = tool::surface(&f);
            let s = s.ok_or(Error::NotImplemented("BRepSweep_Translation: face without a surface"))?;
            let toler = tool::tolerance_face(&f);
            let mut s = s.transformed(l.transformation())?;
            if dir_s.index == 2 {
                let mut t = Trsf::default();
                t.set_translation(&self.vec);
                s = s.transformed(&t)?;
            }
            (s, toler)
        };
        let _ = c;
        Ok(Builder.make_face(Some(Arc::new(s)), toler).into_shape())
    }

    fn set_pcurve(&self, _c: &SweepCore, new_f: &Shape, new_e: &Shape, gen_f: &Shape, gen_e: &Shape, _d: &NumShape, _o: Orientation) -> Result<()> {
        let gf = as_face(gen_f);
        let ge = as_edge(gen_e);
        let b = Builder;
        if tool::is_closed_on_face(&ge, &gf) {
            let mut an_e = ge.oriented(Orientation::Forward);
            let c1 = tool::curve_on_surface(&an_e, &gf).0;
            an_e.reverse();
            let c2 = tool::curve_on_surface(&an_e, &gf).0;
            b.update_edge_pcurves_face(&as_edge(new_e), c1, c2, &as_face(new_f), PCONFUSION)?;
        } else {
            let (mut c, _, _, stored) = tool::curve_on_surface(&ge, &gf);
            if !stored {
                // Projected on the plane: OCCT makes a new curve at each call, here the edge keeps one for all of
                // them. Every face gets its own, or the shape would be written with fewer curves than OCCT's.
                c = c.map(|c| Arc::new(c.as_ref().clone()));
            }
            b.update_edge_pcurve_face(&as_edge(new_e), c, &as_face(new_f), PCONFUSION)?;
        }
        Ok(())
    }

    fn set_generating_pcurve(&self, _c: &SweepCore, new_f: &Shape, new_e: &Shape, _g: &Shape, _de: &NumShape, dir_v: &NumShape, o: Orientation) -> Result<()> {
        if is_plane_face(new_f)? {
            return Ok(());
        }
        let v = if dir_v.index == 2 { -self.vec.magnitude() } else { 0. };
        let l = Lin2d::new(Pnt2d::new(0., v), Dir2d::DX);
        let gl: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&l)));
        set_the_pcurve(&as_edge(new_e), &as_face(new_f), o, gl)
    }

    fn set_directing_pcurve(&self, _c: &SweepCore, new_f: &Shape, new_e: &Shape, gen_e: &Shape, gen_v: &Shape, _d: &NumShape, o: Orientation) -> Result<()> {
        if is_plane_face(new_f)? {
            return Ok(());
        }
        let u = tool::parameter(&as_vertex(gen_v), &as_edge(gen_e))?;
        let l = Lin2d::new(Pnt2d::new(u, 0.), Dir2d::from_d(occt_gp::D2d::NY));
        let gl: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&l)));
        set_the_pcurve(&as_edge(new_e), &as_face(new_f), o, gl)
    }

    /// DirectSolid: BRepAdaptor_Surface D1 at the middle of the face's UV bounds; the solid's shell is reversed
    /// when the sweep vector points to the side of the face's normal. Departure: that middle can lie off the
    /// face (a half sphere cut across the seam has the whole period for its U bounds), and OCCT then turns the
    /// solid inside out. When the face's boundary does not wind round that middle, the sign of the volume
    /// swept, `v · ∫ n dA`, decides instead: the face's vector area gives it (unless it is too small to tell).
    fn direct_solid(&self, _c: &SweepCore, gen_s: &Shape, _d: &NumShape) -> Result<Orientation> {
        let f = as_face(gen_s);
        let (umin, umax, vmin, vmax) =
            occt_gprop::bnd2d::uv_bounds(&f).map_err(|_| Error::NotImplemented("BRepTools::UVBounds"))?;
        let (s, l) = tool::surface(&f);
        let s = s.ok_or(Error::NotImplemented("BRepAdaptor_Surface: face without a surface"))?;
        let a = GeomAdaptorSurface::with_bounds(&s, umin, umax, vmin, vmax, 0., 0.)?;
        let r = a.d1(
            (a.first_u_parameter() + a.last_u_parameter()) / 2.,
            (a.first_v_parameter() + a.last_v_parameter()) / 2.,
        )?;
        let (mut du, mut dv) = (r.d1u, r.d1v);
        if !l.is_identity() {
            du.transform(l.transformation());
            dv.transform(l.transformation());
        }
        let mut x = self.vec.dot_cross(&du, &dv);
        let (um, vm) = (
            (a.first_u_parameter() + a.last_u_parameter()) / 2.,
            (a.first_v_parameter() + a.last_v_parameter()) / 2.,
        );
        if winding_number(&f, um, vm)?.is_some_and(|w| w.abs() < 0.5) {
            if let Some(area) = vector_area(&f)? {
                let flux = self.vec.dot(&area);
                if flux.abs() > 1e-7 * self.vec.magnitude() * area.magnitude() {
                    x = flux;
                }
            }
        }
        Ok(if x > 0. { Orientation::Reversed } else { Orientation::Forward })
    }

    fn ggd_shape_is_to_add(&self, _c: &SweepCore, _a: &Shape, _b: &Shape, _g: &Shape, _s: &Shape, _d: &NumShape) -> Result<bool> {
        Ok(true)
    }
    fn gdd_shape_is_to_add(&self, _c: &SweepCore, _a: &Shape, _b: &Shape, _g: &Shape, _d: &NumShape, _s: &NumShape) -> Result<bool> {
        Ok(true)
    }
    fn separated_wires(&self, _c: &SweepCore, _a: &Shape, _b: &Shape, _g: &Shape, _s: &Shape, _d: &NumShape) -> Result<bool> {
        Ok(false)
    }

    /// HasShape: no face from a degenerated edge or from a seam of a face of the generating shape.
    fn has_shape(&self, c: &SweepCore, gen_s: &Shape, dir_s: &NumShape) -> bool {
        if dir_s.typ == ShapeEnum::Edge && gen_s.shape_type() == ShapeEnum::Edge {
            let e = as_edge(gen_s);
            if tool::degenerated(&e) {
                return false;
            }
            let mut ex = occt_topo::Explorer::find(&c.gen_shape, ShapeEnum::Face);
            while ex.more() {
                if is_really_closed(&e, &as_face(ex.current())) {
                    return false;
                }
                ex.next();
            }
        }
        true
    }

    fn is_invariant(&self, _c: &SweepCore, _g: &Shape) -> bool {
        false
    }
}

/// BRepSweep_Prism
pub struct Prism {
    pub sweep: Sweep<Translation>,
}

fn translation(v: &Vec3) -> Location {
    let mut t = Trsf::default();
    t.set_translation(v);
    Location::new(&t)
}

impl Prism {
    /// BRepSweep_Prism(S, V, Copy, Canonize): Err(Construction) when |V| <= Confusion.
    pub fn new(s: &Shape, v: &Vec3, copy: bool, canonize: bool) -> Result<Prism> {
        if v.magnitude() <= CONFUSION {
            return Err(Error::Construction("BRepSweep_Prism::Constructor"));
        }
        let n = NumShape::new(2, ShapeEnum::Edge, false, false, false);
        let kind = Translation { vec: *v, canonize };
        Ok(Prism { sweep: Sweep::new(s, n, translation(v), copy, kind)? })
    }
    /// BRepSweep_Prism(S, D, Inf, Copy, Canonize): infinite both ways (Inf) or semi-infinite.
    pub fn new_dir(s: &Shape, d: &Dir, inf: bool, copy: bool, canonize: bool) -> Result<Prism> {
        let n = if inf {
            NumShape::new(0, ShapeEnum::Edge, false, true, true)
        } else {
            NumShape::new(1, ShapeEnum::Edge, false, false, true)
        };
        let v = Vec3::from_dir(d);
        let kind = Translation { vec: v, canonize };
        Ok(Prism { sweep: Sweep::new(s, n, translation(&v), copy, kind)? })
    }
    pub fn shape(&mut self) -> Result<Shape> {
        self.sweep.shape()
    }
}

/// BRepPrimAPI_MakePrism
pub struct MakePrism {
    pub prism: Prism,
    pub shape: Shape,
}

impl MakePrism {
    /// MakePrism(S, V, Copy = false, Canonize = true)
    pub fn new(s: &Shape, v: &Vec3, copy: bool, canonize: bool) -> Result<MakePrism> {
        build_curves_3d(s)?;
        let mut prism = Prism::new(s, v, copy, canonize)?;
        let shape = prism.shape()?;
        Ok(MakePrism { prism, shape })
    }
    /// MakePrism(S, D, Inf = true, Copy = false, Canonize = true)
    pub fn new_dir(s: &Shape, d: &Dir, inf: bool, copy: bool, canonize: bool) -> Result<MakePrism> {
        build_curves_3d(s)?;
        let mut prism = Prism::new_dir(s, d, inf, copy, canonize)?;
        let shape = prism.shape()?;
        Ok(MakePrism { prism, shape })
    }
    /// FirstShape: the bottom (the generating shape, or its copy).
    pub fn first_shape(&mut self) -> Result<Shape> {
        let g = self.prism.sweep.core.gen_shape.clone();
        self.prism.sweep.first_shape(&g)
    }
    /// LastShape: the top.
    pub fn last_shape(&mut self) -> Result<Shape> {
        let g = self.prism.sweep.core.gen_shape.clone();
        self.prism.sweep.last_shape(&g)
    }
    /// Generated(S): the shape swept from a sub-shape of the generating shape.
    pub fn generated(&mut self, s: &Shape) -> Result<Vec<Shape>> {
        if self.prism.sweep.is_used(s) && self.prism.sweep.gen_is_used(s) {
            return Ok(vec![self.prism.sweep.shape_gen(s)?]);
        }
        Ok(Vec::new())
    }
    /// IsDeleted(S)
    pub fn is_deleted(&self, s: &Shape) -> bool {
        !self.prism.sweep.is_used(s)
    }
}

/// How many times the face's boundary, taken forward in its surface's parameters, winds round `(u, v)`:
/// ±1 inside, 0 outside. Each pcurve is sampled; `None` when an edge has no pcurve on the face.
fn winding_number(f: &Face, u: f64, v: f64) -> Result<Option<f64>> {
    const SAMPLES: usize = 64;
    let fwd = as_face(&f.as_shape().oriented(Orientation::Forward));
    let mut turn = 0.;
    let mut ex = occt_topo::Explorer::find(fwd.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        let e = as_edge(ex.current());
        ex.next();
        let (Some(c), first, last, _) = tool::curve_on_surface(&e, &fwd) else {
            return Ok(None);
        };
        let reversed = e.orientation() == Orientation::Reversed;
        let mut prev: Option<f64> = None;
        for k in 0..=SAMPLES {
            let s = k as f64 / SAMPLES as f64;
            let t = if reversed {
                last + (first - last) * s
            } else {
                first + (last - first) * s
            };
            let p = occt_geom::geom2d::GeomCurve2d::value(c.as_ref(), t)?;
            let ang = (p.y() - v).atan2(p.x() - u);
            if let Some(a0) = prev {
                let mut d = ang - a0;
                if d > std::f64::consts::PI {
                    d -= 2. * std::f64::consts::PI;
                } else if d < -std::f64::consts::PI {
                    d += 2. * std::f64::consts::PI;
                }
                turn += d;
            }
            prev = Some(ang);
        }
    }
    Ok(Some(turn / (2. * std::f64::consts::PI)))
}

/// `∫ n dA` over the face's surface, its normal taken as `du × dv` (the face forward): ½ ∮ p × dp around
/// its boundary, so the face's own extent counts, not its UV box. Seam edges cancel, degenerate ones add
/// nothing. `None` when an edge has no 3D curve.
fn vector_area(f: &Face) -> Result<Option<Vec3>> {
    const SPANS: usize = 16;
    // Gauss–Legendre, 4 points on [-1, 1].
    const GAUSS: [(f64, f64); 4] = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
        (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    ];
    let fwd = f.as_shape().oriented(Orientation::Forward);
    let mut sum = Vec3::new(0., 0., 0.);
    let mut ex = occt_topo::Explorer::find(&fwd, ShapeEnum::Edge);
    while ex.more() {
        let e = as_edge(ex.current());
        ex.next();
        if tool::degenerated(&e) {
            continue;
        }
        let (Some(c), l, first, last) = tool::curve(&e) else {
            return Ok(None);
        };
        let h = (last - first) / SPANS as f64;
        let mut acc = Vec3::new(0., 0., 0.);
        for k in 0..SPANS {
            let mid = first + (k as f64 + 0.5) * h;
            for (xi, w) in GAUSS {
                let r = occt_geom::GeomCurve::d1(c.as_ref(), mid + 0.5 * h * xi)?;
                let (mut p, mut d) = (r.p, r.d1);
                if !l.is_identity() {
                    p.transform(l.transformation());
                    d.transform(l.transformation());
                }
                let pv = Vec3::new(p.x(), p.y(), p.z());
                acc = acc.added(&pv.crossed(&d).multiplied(0.5 * h * w));
            }
        }
        if e.orientation() == Orientation::Reversed {
            acc = acc.reversed();
        }
        sum = sum.added(&acc);
    }
    Ok(Some(sum.multiplied(0.5)))
}
