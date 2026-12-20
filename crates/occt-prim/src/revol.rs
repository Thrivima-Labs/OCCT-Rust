//! BRepSweep_Rotation, BRepSweep_Revol and BRepPrimAPI_MakeRevol: the rotational sweep of a shape
//! around an axis (`Ax1`) by an angle (full `2π` or partial `0 < |angle| < 2π`, positive or negative).

use crate::builder::update_faces;
use crate::error::{Error, Result};
use crate::sweep::{as_edge, as_face, as_vertex, build_curves_3d, is_really_closed, NumShape, Sweep, SweepCore, SweepKind};
use occt_geom::geom2d::{Circle2d, Curve2d, HCurve2d, Line2d};
use occt_geom::{
    Circle, ConicalSurface, Curve, CurveType, CylindricalSurface, GeomAdaptorCurve, GeomAdaptorSurface, Plane,
    SphericalSurface, Surface, SurfaceOfRevolution, SurfaceType, ToroidalSurface,
};
use occt_gp::{elslib, precision, Ax1, Ax2, Ax2d, Ax3, Circ, Dir, Dir2d, Lin, Lin2d, Pln, Pnt, Pnt2d, Trsf, Vec3};
use occt_topo::brep::tool;
use occt_topo::topods::Iterator as TIterator;
use occt_topo::{Builder, Edge, Explorer, Face, IndexedDataMapOfShape, Location, Orientation, Shape, ShapeEnum};
use std::cell::RefCell;
use std::collections::{HashMap, VecDeque};
use std::f64::consts::PI;
use std::sync::Arc;

const CONFUSION: f64 = precision::confusion();
const PCONFUSION: f64 = precision::p_confusion();
const ANGULAR: f64 = precision::angular();
const FULL_ANGLE_TOL: f64 = 1e-7;

/// Per-swept-face metadata recorded by `make_empty_face` so `set_generating_pcurve` and
/// `set_directing_pcurve` construct exact, parameter-consistent 2D pcurves.
#[derive(Clone, Debug)]
enum RevolFaceMeta {
    /// Planar disc / annulus / sector with its `Ax3` frame and whether the plane normal matches `+axis.direction()`.
    Plane { pos: Ax3, same_dir: bool },
    /// Parametric revolved surface (Cylinder, Cone, Sphere, Torus, SurfaceOfRevolution)
    /// where `S(u, t + v_shift) == Rot(axis, u) * C(t)`.
    Parametric { v_shift: f64 },
}

/// BRepSweep_Rotation's own data.
#[derive(Debug)]
pub struct Rotation {
    pub axis: Ax1,
    pub angle: f64,
    pub canonize: bool,
    surface_meta: RefCell<HashMap<usize, RevolFaceMeta>>,
}

impl Rotation {
    pub fn new(axis: Ax1, angle: f64, canonize: bool) -> Rotation {
        Rotation { axis, angle, canonize, surface_meta: RefCell::new(HashMap::new()) }
    }
}

/// Project `p` onto `axis`, returning `(foot_on_axis, radial_vec_from_axis_to_p)`.
#[inline]
fn project_onto_axis(axis: &Ax1, p: &Pnt) -> (Pnt, Vec3) {
    let ap = Vec3::from_points(axis.location(), p);
    let d = Vec3::from_dir(axis.direction());
    let proj = ap.dot(&d);
    let foot = Pnt(axis.location().xyz() + d.xyz() * proj);
    let radial = Vec3::from_points(&foot, p);
    (foot, radial)
}

/// The face's surface is a plane for `GeomAdaptorSurface`.
fn is_plane_face(f: &Shape) -> Result<bool> {
    let (s, _) = tool::surface(&as_face(f));
    let Some(s) = s else { return Ok(false) };
    Ok(GeomAdaptorSurface::new(&s)?.get_type() == SurfaceType::Plane)
}

/// Install a pcurve on `(e, f)`, upgrading to a seam (two pcurves ordered by `o`) when the edge already
/// carries a pcurve on a non-planar face.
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

/// Build the canonical surface of revolution (Plane, Cylinder, Cone, Sphere, Torus) for curve `hc`
/// over `[first, last]` around `axis`, or return `None` to fall back to `SurfaceOfRevolution`.
///
/// Every non-planar canonical surface returned here satisfies:
/// `S(u, t + v_shift) == Rot(axis, u) * C(t)` with matching surface normal `dS/du × dS/dv`.
fn canonical_revolution(
    hc: &GeomAdaptorCurve,
    first: f64,
    last: f64,
    axis: &Ax1,
) -> Result<Option<(Surface, RevolFaceMeta)>> {
    let d_ax = *axis.direction();
    let t_mid = 0.5 * (first + last);

    match hc.get_type() {
        CurveType::Line => {
            let lin = hc.line()?;
            let d_l = *lin.direction();
            let p0 = *lin.location();
            let p_mid = hc.d0(t_mid)?;
            let (_, r_mid) = project_onto_axis(axis, &p_mid);
            let r_mid_len = r_mid.magnitude();
            if r_mid_len <= CONFUSION {
                return Ok(None);
            }

            // 1a. Parallel to axis -> CylindricalSurface
            if d_l.is_parallel(&d_ax, ANGULAR) {
                let x_dir = Dir::from_vec(r_mid)?;
                let (o_foot, _) = project_onto_axis(axis, &p0);
                let mut ax3 = Ax3::new(o_foot, d_ax, x_dir)?;
                if d_l.dot(&d_ax) < 0.0 {
                    ax3.z_reverse();
                }
                let surf = Surface::Cylinder(CylindricalSurface::new(ax3, r_mid_len)?);
                return Ok(Some((surf, RevolFaceMeta::Parametric { v_shift: 0.0 })));
            }

            // 1b. Perpendicular to axis -> Plane (when monotonic in radius)
            if d_l.is_normal(&d_ax, ANGULAR) {
                let r_dot_d = r_mid.dot(&Vec3::from_dir(&d_l));
                let p_first = hc.d0(first)?;
                let p_last = hc.d0(last)?;
                let (_, r_first) = project_onto_axis(axis, &p_first);
                let (_, r_last) = project_onto_axis(axis, &p_last);
                let d_vec = Vec3::from_dir(&d_l);
                let s1 = r_first.dot(&d_vec);
                let s2 = r_last.dot(&d_vec);
                // Require non-folding radial progression (allowing one endpoint on the axis).
                let monotonic = r_dot_d.abs() > CONFUSION && (s1 * s2 >= -CONFUSION * CONFUSION);
                if monotonic {
                    let (o_foot, _) = project_onto_axis(axis, &p_mid);
                    // N = (D_ax × R_mid) × D_l = -(R_mid · D_l) D_ax
                    let same_dir = r_dot_d < 0.0;
                    let n_pl = if same_dir { d_ax } else { d_ax.reversed() };
                    let x_pl = Dir::from_vec(r_mid)?;
                    let ax3 = Ax3::new(o_foot, n_pl, x_pl)?;
                    let surf = Surface::Plane(Plane::from_pln(&Pln::new(ax3)));
                    return Ok(Some((surf, RevolFaceMeta::Plane { pos: ax3, same_dir })));
                }
                return Ok(None);
            }

            // 1c. Oblique line coplanar with axis -> ConicalSurface
            let cross = Vec3::from_dir(&d_l).crossed(&Vec3::from_dir(&d_ax));
            let cross_mag = cross.magnitude();
            if cross_mag > ANGULAR {
                let ap0 = Vec3::from_points(axis.location(), &p0);
                let skew_dist = ap0.dot(&cross).abs() / cross_mag;
                if skew_dist <= CONFUSION {
                    let x_dir = Dir::from_vec(r_mid)?;
                    let x_vec = Vec3::from_dir(&x_dir);
                    let dl_vec = Vec3::from_dir(&d_l);
                    let dr = dl_vec.dot(&x_vec);
                    let dz = dl_vec.dot(&Vec3::from_dir(&d_ax));
                    let s_angle = dr.atan2(dz.abs());
                    if s_angle.abs() <= occt_gp::gp::resolution()
                        || s_angle.abs() >= PI / 2.0 - occt_gp::gp::resolution()
                    {
                        return Ok(None);
                    }
                    // Verify the segment does not cross the axis (r >= 0 throughout [first, last]).
                    let p_first = hc.d0(first)?;
                    let p_last = hc.d0(last)?;
                    let (_, r_first) = project_onto_axis(axis, &p_first);
                    let (_, r_last) = project_onto_axis(axis, &p_last);
                    if r_first.dot(&x_vec) < -CONFUSION || r_last.dot(&x_vec) < -CONFUSION {
                        return Ok(None);
                    }
                    // Pick reference point with radius >= 0 (prefer t_ref = 0 so v == t when valid).
                    let (o_foot0, r0_vec) = project_onto_axis(axis, &p0);
                    let r0_signed = r0_vec.dot(&x_vec);
                    let (o_foot, ref_radius, t_ref) = if r0_signed >= 0.0 {
                        (o_foot0, r0_signed, 0.0)
                    } else {
                        let (o_mid, _) = project_onto_axis(axis, &p_mid);
                        (o_mid, r_mid_len, t_mid)
                    };
                    let mut ax3 = Ax3::new(o_foot, d_ax, x_dir)?;
                    if dz < 0.0 {
                        ax3.z_reverse();
                    }
                    let surf = Surface::Cone(ConicalSurface::new(ax3, s_angle, ref_radius)?);
                    return Ok(Some((surf, RevolFaceMeta::Parametric { v_shift: -t_ref })));
                }
            }
            Ok(None)
        }

        CurveType::Circle => {
            let circ = hc.circle()?;
            let n_c = *circ.axis().direction();
            let center = *circ.location();
            // Circle must lie in a meridian plane containing `axis`.
            if !n_c.is_normal(&d_ax, ANGULAR) {
                return Ok(None);
            }
            let ap_c = Vec3::from_points(axis.location(), &center);
            if ap_c.dot(&Vec3::from_dir(&n_c)).abs() > CONFUSION {
                return Ok(None);
            }

            let (o_foot, r_center) = project_onto_axis(axis, &center);
            let major_r = r_center.magnitude();
            let minor_r = circ.radius();
            let x_c = Vec3::from_dir(circ.x_axis().direction());
            let y_c = Vec3::from_dir(circ.y_axis().direction());
            let d_ax_vec = Vec3::from_dir(&d_ax);

            if major_r <= CONFUSION {
                // 2a. Center on revolution axis -> SphericalSurface
                let p_mid = hc.d0(t_mid)?;
                let (_, r_mid) = project_onto_axis(axis, &p_mid);
                if r_mid.magnitude() <= CONFUSION {
                    return Ok(None);
                }
                let x_dir = Dir::from_vec(r_mid)?;
                let x_vec = Vec3::from_dir(&x_dir);
                let det = x_c.dot(&x_vec) * y_c.dot(&d_ax_vec) - x_c.dot(&d_ax_vec) * y_c.dot(&x_vec);
                let z_vec = if det >= 0.0 { d_ax_vec } else { d_ax_vec.reversed() };
                let t0 = x_c.dot(&z_vec).atan2(x_c.dot(&x_vec));
                // Shift by multiples of 2π so v(t_mid) lies in (-π/2, π/2).
                let k = ((t_mid + t0 + PI) / (2.0 * PI)).floor();
                let v_shift = t0 - k * 2.0 * PI;
                let v_first = first + v_shift;
                let v_last = last + v_shift;
                if v_first < -PI / 2.0 - 1e-7 || v_last > PI / 2.0 + 1e-7 {
                    return Ok(None);
                }
                let mut ax3 = Ax3::new(center, d_ax, x_dir)?;
                if det < 0.0 {
                    ax3.z_reverse();
                }
                let surf = Surface::Sphere(SphericalSurface::new(ax3, minor_r)?);
                Ok(Some((surf, RevolFaceMeta::Parametric { v_shift })))
            } else {
                // 2b. Center offset from revolution axis -> ToroidalSurface
                let x_dir = Dir::from_vec(r_center)?;
                let x_vec = Vec3::from_dir(&x_dir);
                let det = x_c.dot(&x_vec) * y_c.dot(&d_ax_vec) - x_c.dot(&d_ax_vec) * y_c.dot(&x_vec);
                let z_vec = if det >= 0.0 { d_ax_vec } else { d_ax_vec.reversed() };
                let t0 = x_c.dot(&z_vec).atan2(x_c.dot(&x_vec));
                // Normalize v_shift so v(first) lies in [0, 2π).
                let v_first_norm = (first + t0).rem_euclid(2.0 * PI);
                let v_shift = v_first_norm - first;
                let mut ax3 = Ax3::new(o_foot, d_ax, x_dir)?;
                if det < 0.0 {
                    ax3.z_reverse();
                }
                let surf = Surface::Torus(ToroidalSurface::new(ax3, major_r, minor_r)?);
                Ok(Some((surf, RevolFaceMeta::Parametric { v_shift })))
            }
        }

        _ => Ok(None),
    }
}

impl SweepKind for Rotation {
    fn make_empty_vertex(&self, c: &mut SweepCore, gen_v: &Shape, dir_v: &NumShape) -> Result<Shape> {
        let v = as_vertex(gen_v);
        let mut p = tool::pnt(&v);
        if dir_v.index == 2 && !c.dir_wire.closed {
            p.transform(c.location.transformation());
        }
        Ok(Builder.make_vertex(&p, tool::tolerance_vertex(&v)).into_shape())
    }

    fn make_empty_directing_edge(&self, _c: &mut SweepCore, gen_v: &Shape, _dir_e: &NumShape) -> Result<Shape> {
        let v = as_vertex(gen_v);
        let p = tool::pnt(&v);
        let tol = tool::tolerance_vertex(&v);
        let (center, radial) = project_onto_axis(&self.axis, &p);
        let radius = radial.magnitude();
        let b = Builder;
        if radius <= tol.max(CONFUSION) {
            let e = b.make_edge_empty();
            b.degenerated(&e, true)?;
            b.update_edge_tol(&e, tol.max(CONFUSION))?;
            return Ok(e.into_shape());
        }
        let x_dir = Dir::from_vec(radial)?;
        let ax2 = Ax2::new(center, *self.axis.direction(), x_dir)?;
        let circ = Circ::new(ax2, radius)?;
        let gc = Arc::new(Curve::Circle(Circle::from_circ(&circ)));
        Ok(b.make_edge(Some(gc), tol.max(CONFUSION)).into_shape())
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
                if dir_v.index == 2 && !c.dir_wire.closed {
                    cc = cc.transformed(c.location.transformation())?;
                }
                Some(Arc::new(cc))
            }
            None => None,
        };
        Ok(b.make_edge(cu, tool::tolerance_edge(&e)).into_shape())
    }

    fn set_parameters(
        &self,
        _c: &SweepCore,
        new_f: &Shape,
        new_v: &Shape,
        gen_f: &Shape,
        gen_v: &Shape,
        _d: &NumShape,
    ) -> Result<()> {
        let p = tool::parameters(&as_vertex(gen_v), &as_face(gen_f))?;
        Builder.update_vertex_on_face(&as_vertex(new_v), p.x(), p.y(), &as_face(new_f), PCONFUSION)?;
        Ok(())
    }

    fn set_directing_parameter(
        &self,
        _c: &SweepCore,
        new_e: &Shape,
        new_v: &Shape,
        _g: &Shape,
        _de: &NumShape,
        dir_v: &NumShape,
    ) -> Result<()> {
        let (ori, param) = if dir_v.index == 2 {
            (Orientation::Reversed, self.angle)
        } else {
            (Orientation::Forward, 0.0)
        };
        let vbid = as_vertex(new_v).oriented(ori);
        Builder.update_vertex_on_edge(&vbid, param, &as_edge(new_e), PCONFUSION)?;
        Ok(())
    }

    fn set_generating_parameter(
        &self,
        _c: &SweepCore,
        new_e: &Shape,
        new_v: &Shape,
        gen_e: &Shape,
        gen_v: &Shape,
        _d: &NumShape,
    ) -> Result<()> {
        let vbid = as_vertex(new_v).oriented(gen_v.orientation());
        let par = tool::parameter(&as_vertex(gen_v), &as_edge(gen_e))?;
        Builder.update_vertex_on_edge(&vbid, par, &as_edge(new_e), PCONFUSION)?;
        Ok(())
    }

    fn make_empty_face(&self, c: &mut SweepCore, gen_s: &Shape, dir_s: &NumShape) -> Result<Shape> {
        if dir_s.typ == ShapeEnum::Edge {
            let e = as_edge(gen_s);
            let (cu, l, first, last) = tool::curve(&e);
            let cu = cu.ok_or(Error::NotImplemented("BRepSweep_Rotation: edge without a 3D curve"))?;
            let toler = tool::tolerance_edge(&e).max(CONFUSION);
            let cc: occt_geom::HCurve = Arc::new(cu.transformed(l.transformation())?);
            let (surf, meta) = if self.canonize {
                let hc = GeomAdaptorCurve::with_bounds(&cc, first, last)?;
                match canonical_revolution(&hc, first, last, &self.axis)? {
                    Some(pair) => pair,
                    None => (
                        Surface::Revolution(SurfaceOfRevolution::new(cc, &self.axis)),
                        RevolFaceMeta::Parametric { v_shift: 0.0 },
                    ),
                }
            } else {
                (
                    Surface::Revolution(SurfaceOfRevolution::new(cc, &self.axis)),
                    RevolFaceMeta::Parametric { v_shift: 0.0 },
                )
            };
            let face = Builder.make_face(Some(Arc::new(surf)), toler).into_shape();
            self.surface_meta.borrow_mut().insert(face.tshape_addr(), meta);
            Ok(face)
        } else {
            let f = as_face(gen_s);
            let (s, l) = tool::surface(&f);
            let s = s.ok_or(Error::NotImplemented("BRepSweep_Rotation: face without a surface"))?;
            let toler = tool::tolerance_face(&f);
            let mut s = s.transformed(l.transformation())?;
            if dir_s.index == 2 && !c.dir_wire.closed {
                s = s.transformed(c.location.transformation())?;
            }
            Ok(Builder.make_face(Some(Arc::new(s)), toler).into_shape())
        }
    }

    fn set_pcurve(
        &self,
        _c: &SweepCore,
        new_f: &Shape,
        new_e: &Shape,
        gen_f: &Shape,
        gen_e: &Shape,
        _d: &NumShape,
        _o: Orientation,
    ) -> Result<()> {
        let gf = as_face(gen_f);
        let ge = as_edge(gen_e);
        let nf = as_face(new_f);
        let ne = as_edge(new_e);
        let b = Builder;
        if tool::is_closed_on_face(&ge, &gf) {
            let mut an_e = ge.oriented(Orientation::Forward);
            let c1 = tool::curve_on_surface(&an_e, &gf).0;
            an_e.reverse();
            let c2 = tool::curve_on_surface(&an_e, &gf).0;
            b.update_edge_pcurves_face(&ne, c1, c2, &nf, PCONFUSION)?;
        } else {
            let c = tool::curve_on_surface(&ge, &gf).0;
            b.update_edge_pcurve_face(&ne, c, &nf, PCONFUSION)?;
        }
        if tool::degenerated(&ne) {
            let (f, l) = tool::range_on_face(&ge, &gf);
            if !occt_gp::precision::is_infinite(f) && !occt_gp::precision::is_infinite(l) {
                b.range(&ne, f, l, false)?;
            }
        }
        Ok(())
    }

    fn set_generating_pcurve(
        &self,
        _c: &SweepCore,
        new_f: &Shape,
        new_e: &Shape,
        _gen_e: &Shape,
        _dir_e: &NumShape,
        dir_v: &NumShape,
        o: Orientation,
    ) -> Result<()> {
        let meta = self.surface_meta.borrow().get(&new_f.tshape_addr()).cloned();
        let ne = as_edge(new_e);
        let nf = as_face(new_f);
        match meta {
            Some(RevolFaceMeta::Plane { pos, .. }) => {
                let (cu, loc, first, last) = tool::curve(&ne);
                let cu = cu.ok_or(Error::NotImplemented("BRepSweep_Rotation: plane edge without 3D curve"))?;
                let cc = Arc::new(cu.transformed(loc.transformation())?);
                let hc = GeomAdaptorCurve::with_bounds(&cc, first, last)?;
                let lin = hc.line()?;
                let (u0, v0) = elslib::plane_parameters(&pos, lin.location());
                let dx = lin.direction().dot(pos.x_direction());
                let dy = lin.direction().dot(pos.y_direction());
                let d2d = Dir2d::new(dx, dy)?;
                let l2d = Lin2d::new(Pnt2d::new(u0, v0), d2d);
                let gl: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&l2d)));
                set_the_pcurve(&ne, &nf, o, gl)
            }
            Some(RevolFaceMeta::Parametric { v_shift }) => {
                let u = if dir_v.index == 2 { self.angle } else { 0.0 };
                let l = Lin2d::new(Pnt2d::new(u, v_shift), Dir2d::DY);
                let gl: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&l)));
                set_the_pcurve(&ne, &nf, o, gl)
            }
            None => Ok(()),
        }
    }

    fn set_directing_pcurve(
        &self,
        _c: &SweepCore,
        new_f: &Shape,
        new_e: &Shape,
        gen_e: &Shape,
        gen_v: &Shape,
        _dir_e: &NumShape,
        o: Orientation,
    ) -> Result<()> {
        let meta = self.surface_meta.borrow().get(&new_f.tshape_addr()).cloned();
        let ne = as_edge(new_e);
        let nf = as_face(new_f);
        match meta {
            Some(RevolFaceMeta::Plane { pos, same_dir }) => {
                let p_v = tool::pnt(&as_vertex(gen_v));
                let (x0, y0) = elslib::plane_parameters(&pos, &p_v);
                let r = x0.hypot(y0);
                if r <= CONFUSION {
                    return Ok(());
                }
                let d_x2d = Dir2d::new(x0, y0)?;
                let ax2d = Ax2d::new(Pnt2d::new(0.0, 0.0), d_x2d);
                let c2d = Circle2d::new(&ax2d, r, same_dir)?;
                let gc: HCurve2d = Arc::new(Curve2d::Circle(c2d));
                set_the_pcurve(&ne, &nf, o, gc)
            }
            Some(RevolFaceMeta::Parametric { v_shift }) => {
                let t_v = tool::parameter(&as_vertex(gen_v), &as_edge(gen_e))?;
                let v_param = t_v + v_shift;
                let l = Lin2d::new(Pnt2d::new(0.0, v_param), Dir2d::DX);
                let gl: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_lin2d(&l)));
                set_the_pcurve(&ne, &nf, o, gl)?;
                if tool::degenerated(&ne) {
                    Builder.range(&ne, 0.0, self.angle, false)?;
                }
                Ok(())
            }
            None => Ok(()),
        }
    }

    /// DirectSolid: evaluate `V_rev · (du × dv)` where `V_rev = axis_dir × (P - axis_loc)`.
    /// The shell is reversed when the sweep direction points along the face's outward normal.
    fn direct_solid(&self, _c: &SweepCore, gen_s: &Shape, _d: &NumShape) -> Result<Orientation> {
        let f = as_face(gen_s);
        let (umin, umax, vmin, vmax) =
            occt_gprop::bnd2d::uv_bounds(&f).map_err(|_| Error::NotImplemented("BRepTools::UVBounds"))?;
        let (s, l) = tool::surface(&f);
        let s = s.ok_or(Error::NotImplemented("BRepAdaptor_Surface: face without a surface"))?;
        let a = GeomAdaptorSurface::with_bounds(&s, umin, umax, vmin, vmax, 0., 0.)?;
        let d_ax = Vec3::from_dir(self.axis.direction());

        let eval_sign = |u: f64, v: f64| -> Result<f64> {
            let r = a.d1(u, v)?;
            let mut p = r.p;
            let (mut du, mut dv) = (r.d1u, r.d1v);
            if !l.is_identity() {
                p.transform(l.transformation());
                du.transform(l.transformation());
                dv.transform(l.transformation());
            }
            let v_rev = d_ax.crossed(&Vec3::from_points(self.axis.location(), &p));
            Ok(v_rev.dot_cross(&du, &dv))
        };

        let u_mid = 0.5 * (a.first_u_parameter() + a.last_u_parameter());
        let v_mid = 0.5 * (a.first_v_parameter() + a.last_v_parameter());
        let mut x = eval_sign(u_mid, v_mid)?;
        if x.abs() <= CONFUSION {
            // Midpoint happened to lie on the revolution axis; sample face vertices to find an off-axis point.
            let mut ex = Explorer::find(gen_s, ShapeEnum::Vertex);
            while ex.more() {
                let vtx = as_vertex(ex.current());
                let p = tool::pnt(&vtx);
                let (_, rad) = project_onto_axis(&self.axis, &p);
                if rad.magnitude() > CONFUSION {
                    if let Ok(uv) = tool::parameters(&vtx, &f) {
                        let cand = eval_sign(uv.x(), uv.y())?;
                        if cand.abs() > x.abs() {
                            x = cand;
                        }
                    } else {
                        // Fallback for planes without vertex UV records: use plane normal at midpoint.
                        let r = a.d1(u_mid, v_mid)?;
                        let (mut du, mut dv) = (r.d1u, r.d1v);
                        if !l.is_identity() {
                            du.transform(l.transformation());
                            dv.transform(l.transformation());
                        }
                        let v_rev = d_ax.crossed(&Vec3::from_points(self.axis.location(), &p));
                        let cand = v_rev.dot_cross(&du, &dv);
                        if cand.abs() > x.abs() {
                            x = cand;
                        }
                    }
                }
                ex.next();
            }
        }
        Ok(if x > 0.0 { Orientation::Reversed } else { Orientation::Forward })
    }

    fn ggd_shape_is_to_add(
        &self,
        _c: &SweepCore,
        new_s: &Shape,
        new_sub: &Shape,
        gen_s: &Shape,
        _sub_gen_s: &Shape,
        dir_s: &NumShape,
    ) -> Result<bool> {
        if dir_s.typ == ShapeEnum::Edge
            && gen_s.shape_type() == ShapeEnum::Edge
            && new_sub.shape_type() == ShapeEnum::Edge
            && tool::degenerated(&as_edge(new_sub))
            && is_plane_face(new_s)?
        {
            return Ok(false);
        }
        Ok(true)
    }

    fn gdd_shape_is_to_add(
        &self,
        _c: &SweepCore,
        new_s: &Shape,
        _new_sub: &Shape,
        gen_s: &Shape,
        dir_s: &NumShape,
        _sub_dir_s: &NumShape,
    ) -> Result<bool> {
        if dir_s.closed {
            match gen_s.shape_type() {
                ShapeEnum::Face => return Ok(false),
                ShapeEnum::Edge if is_plane_face(new_s)? => return Ok(false),
                _ => {}
            }
        }
        Ok(true)
    }

    fn separated_wires(
        &self,
        _c: &SweepCore,
        new_s: &Shape,
        _new_sub: &Shape,
        gen_s: &Shape,
        _sub_gen_s: &Shape,
        dir_s: &NumShape,
    ) -> Result<bool> {
        Ok(dir_s.closed && gen_s.shape_type() == ShapeEnum::Edge && is_plane_face(new_s)?)
    }

    fn has_shape(&self, c: &SweepCore, gen_s: &Shape, dir_s: &NumShape) -> bool {
        if dir_s.typ == ShapeEnum::Edge && gen_s.shape_type() == ShapeEnum::Edge {
            let e = as_edge(gen_s);
            if tool::degenerated(&e) {
                return false;
            }
            if self.is_invariant(c, gen_s) {
                return false;
            }
            let mut ex = Explorer::find(&c.gen_shape, ShapeEnum::Face);
            while ex.more() {
                if is_really_closed(&e, &as_face(ex.current())) {
                    return false;
                }
                ex.next();
            }
        }
        true
    }

    fn is_invariant(&self, _c: &SweepCore, gen_s: &Shape) -> bool {
        let axe_lin = Lin::new(self.axis);
        match gen_s.shape_type() {
            ShapeEnum::Vertex => {
                let v = as_vertex(gen_s);
                let p = tool::pnt(&v);
                let tol = tool::tolerance_vertex(&v).max(CONFUSION);
                axe_lin.distance(&p) <= tol
            }
            ShapeEnum::Edge => {
                let e = as_edge(gen_s);
                if tool::degenerated(&e) {
                    return false;
                }
                let (cu, l, first, last) = tool::curve(&e);
                let Some(cu) = cu else { return false };
                let Ok(cc) = cu.transformed(l.transformation()) else { return false };
                let cc = Arc::new(cc);
                let Ok(hc) = GeomAdaptorCurve::with_bounds(&cc, first, last) else { return false };
                if hc.get_type() != CurveType::Line {
                    return false;
                }
                let Ok(lin) = hc.line() else { return false };
                let tol = tool::tolerance_edge(&e).max(CONFUSION);
                lin.direction().is_parallel(self.axis.direction(), ANGULAR) && axe_lin.distance(lin.location()) <= tol
            }
            _ => false,
        }
    }

    /// Split a shell into its edge-connected components (e.g., when a full 360° revolution of a planar
    /// face with a hole produces an outer shell and a disjoint inner cavity shell).
    fn split_shell(&self, new_shell: &Shape) -> Result<Shape> {
        let mut faces: Vec<Shape> = Vec::new();
        let mut it = TIterator::new(new_shell, true, true);
        while it.more() {
            faces.push(it.value().clone());
            it.next();
        }
        if faces.len() <= 1 {
            let comp = Builder.make_compound();
            Builder.add(&comp, new_shell)?;
            return Ok(comp.into_shape());
        }

        // Map each non-degenerated edge TShape to the face indices sharing it.
        let mut edge_to_faces: HashMap<usize, Vec<usize>> = HashMap::new();
        for (fi, f) in faces.iter().enumerate() {
            let mut ex = Explorer::find(f, ShapeEnum::Edge);
            while ex.more() {
                let e = as_edge(ex.current());
                if !tool::degenerated(&e) {
                    edge_to_faces.entry(e.tshape_addr()).or_default().push(fi);
                }
                ex.next();
            }
        }

        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); faces.len()];
        for list in edge_to_faces.values() {
            if list.len() > 1 {
                for i in 0..list.len() {
                    for j in i + 1..list.len() {
                        let (a, b) = (list[i], list[j]);
                        if a != b {
                            adj[a].push(b);
                            adj[b].push(a);
                        }
                    }
                }
            }
        }

        let mut visited = vec![false; faces.len()];
        let mut components: Vec<Vec<usize>> = Vec::new();
        let mut queue = VecDeque::new();
        for start in 0..faces.len() {
            if visited[start] {
                continue;
            }
            visited[start] = true;
            queue.push_back(start);
            let mut comp_faces = Vec::new();
            while let Some(u) = queue.pop_front() {
                comp_faces.push(u);
                for &v in &adj[u] {
                    if !visited[v] {
                        visited[v] = true;
                        queue.push_back(v);
                    }
                }
            }
            components.push(comp_faces);
        }

        let comp = Builder.make_compound();
        if components.len() <= 1 {
            Builder.add(&comp, new_shell)?;
            return Ok(comp.into_shape());
        }
        for comp_faces in components {
            let sh = Builder.make_shell();
            for fi in comp_faces {
                Builder.add(&sh, &faces[fi])?;
            }
            sh.set_closed(tool::is_closed(&sh));
            Builder.add(&comp, &sh)?;
        }
        Ok(comp.into_shape())
    }
}

/// Deep-copy a shape (baking any locations into geometry) and return `(copy, orig_to_copy_map)`.
fn deep_copy_shape(s: &Shape) -> Result<(Shape, IndexedDataMapOfShape<Shape>)> {
    let mut map = IndexedDataMapOfShape::<Shape>::new();
    let copied = copy_rec(s, &mut map)?;
    Ok((copied, map))
}

fn copy_rec(s: &Shape, map: &mut IndexedDataMapOfShape<Shape>) -> Result<Shape> {
    if let Some(existing) = map.seek(s) {
        return Ok(existing.oriented(s.orientation()));
    }
    let b = Builder;
    let s_fwd = s.oriented(Orientation::Forward);
    let ns: Shape = match s.shape_type() {
        ShapeEnum::Vertex => {
            let v = as_vertex(&s_fwd);
            b.make_vertex(&tool::pnt(&v), tool::tolerance_vertex(&v)).into_shape()
        }
        ShapeEnum::Edge => {
            let e = as_edge(&s_fwd);
            let ne = if tool::degenerated(&e) {
                let ne = b.make_edge_empty();
                b.degenerated(&ne, true)?;
                b.update_edge_tol(&ne, tool::tolerance_edge(&e))?;
                ne
            } else {
                let (cu, l, _, _) = tool::curve(&e);
                let cu = match cu {
                    Some(cu) => Some(Arc::new(cu.transformed(l.transformation())?)),
                    None => None,
                };
                b.make_edge(cu, tool::tolerance_edge(&e))
            };
            let mut it = TIterator::new(&s_fwd, true, true);
            while it.more() {
                let sub = it.value().clone();
                let cv = copy_rec(&sub, map)?;
                b.add(&ne, &cv)?;
                if !tool::degenerated(&e) {
                    let par = tool::parameter(&as_vertex(&sub), &e)?;
                    b.update_vertex_on_edge(&as_vertex(&cv), par, &ne, PCONFUSION)?;
                }
                it.next();
            }
            if !tool::degenerated(&e) {
                let (f, la) = tool::range(&e);
                if !precision::is_infinite(f) && !precision::is_infinite(la) {
                    b.range(&ne, f, la, false)?;
                }
            }
            ne.into_shape()
        }
        ShapeEnum::Wire => {
            let nw = b.make_wire();
            let mut it = TIterator::new(&s_fwd, true, true);
            while it.more() {
                let sub = it.value().clone();
                let ce = copy_rec(&sub, map)?;
                b.add(&nw, &ce)?;
                it.next();
            }
            nw.set_closed(tool::is_closed(&nw));
            nw.into_shape()
        }
        ShapeEnum::Face => {
            let f = as_face(&s_fwd);
            let (surf, loc) = tool::surface(&f);
            let ns_surf = match surf {
                Some(su) => Some(Arc::new(su.transformed(loc.transformation())?)),
                None => None,
            };
            let nf = b.make_face(ns_surf, tool::tolerance_face(&f));
            let mut it = TIterator::new(&s_fwd, true, true);
            while it.more() {
                let sub = it.value().clone();
                let cw = copy_rec(&sub, map)?;
                b.add(&nf, &cw)?;
                it.next();
            }
            // Copy pcurves from original face edges onto the copied face edges.
            let mut ex = Explorer::find(&s_fwd, ShapeEnum::Edge);
            while ex.more() {
                let ge = as_edge(ex.current());
                if let Some(ce_shape) = map.seek(&ge) {
                    let ce = as_edge(ce_shape);
                    if tool::is_closed_on_face(&ge, &f) {
                        let mut an_e = ge.oriented(Orientation::Forward);
                        let c1 = tool::curve_on_surface(&an_e, &f).0;
                        an_e.reverse();
                        let c2 = tool::curve_on_surface(&an_e, &f).0;
                        b.update_edge_pcurves_face(&ce, c1, c2, &nf, PCONFUSION)?;
                    } else {
                        let c = tool::curve_on_surface(&ge, &f).0;
                        b.update_edge_pcurve_face(&ce, c, &nf, PCONFUSION)?;
                    }
                    if tool::degenerated(&ce) {
                        let (rf, rl) = tool::range_on_face(&ge, &f);
                        if !precision::is_infinite(rf) && !precision::is_infinite(rl) {
                            b.range(&ce, rf, rl, false)?;
                        }
                    }
                }
                ex.next();
            }
            crate::builder::update_face(&nf);
            nf.into_shape()
        }
        ShapeEnum::Shell => {
            let nsh = b.make_shell();
            let mut it = TIterator::new(&s_fwd, true, true);
            while it.more() {
                let sub = it.value().clone();
                let cf = copy_rec(&sub, map)?;
                b.add(&nsh, &cf)?;
                it.next();
            }
            nsh.set_closed(tool::is_closed(&nsh));
            nsh.into_shape()
        }
        ShapeEnum::Compound => {
            let nc = b.make_compound();
            let mut it = TIterator::new(&s_fwd, true, true);
            while it.more() {
                let sub = it.value().clone();
                let cs = copy_rec(&sub, map)?;
                b.add(&nc, &cs)?;
                it.next();
            }
            nc.into_shape()
        }
        ShapeEnum::Solid | ShapeEnum::CompSolid => return Err(Error::NoSuchObject("Solids are not Processed")),
        ShapeEnum::Shape => return Err(Error::NoSuchObject("Unknown Shape")),
    };
    map.add(&s_fwd, ns.clone());
    Ok(ns.oriented(s.orientation()))
}

fn rotation_loc(axis: &Ax1, angle: f64) -> Location {
    let mut t = Trsf::default();
    t.set_rotation(axis, angle);
    Location::new(&t)
}

/// BRepSweep_Revol
pub struct Revol {
    pub sweep: Sweep<Rotation>,
}

impl Revol {
    /// BRepSweep_Revol(S, A, D, Copy): sweeps `s` around `axis` by `angle` radians.
    /// Negative angles are normalized by reversing `axis`.
    pub fn new(s: &Shape, axis: &Ax1, angle: f64, copy: bool) -> Result<Revol> {
        if !angle.is_finite() || angle.abs() <= ANGULAR {
            return Err(Error::Construction("BRepSweep_Revol: null or invalid angle"));
        }
        let (axis, angle) = if angle < 0.0 { (axis.reversed(), -angle) } else { (*axis, angle) };
        if angle > 2.0 * PI + FULL_ANGLE_TOL {
            return Err(Error::Construction("BRepSweep_Revol: angle exceeds 2*PI"));
        }
        let closed = angle >= 2.0 * PI - FULL_ANGLE_TOL;
        let angle = if closed { 2.0 * PI } else { angle };
        let n = NumShape::new(2, ShapeEnum::Edge, closed, false, false);
        let loc = if closed { Location::default() } else { rotation_loc(&axis, angle) };
        let kind = Rotation::new(axis, angle, true);
        Ok(Revol { sweep: Sweep::new(s, n, loc, copy, kind)? })
    }

    pub fn shape(&mut self) -> Result<Shape> {
        self.sweep.shape()
    }
}

/// BRepPrimAPI_MakeRevol: builds a revolved shape (Solid from Face, Shell from Wire, Face from Edge,
/// Edge from Vertex) around an `Ax1` axis.
pub struct MakeRevol {
    pub revol: Revol,
    pub shape: Shape,
    first_shape: Option<Shape>,
    last_shape: Option<Shape>,
    copy_map: Option<IndexedDataMapOfShape<Shape>>,
}

impl MakeRevol {
    /// BRepPrimAPI_MakeRevol(S, A, D, Copy): revolve `base` around `axis` by `angle` radians
    /// (`0 < |angle| <= 2π`, positive or negative).
    pub fn new(base: &Shape, axis: &Ax1, angle: f64, copy: bool) -> Result<Self> {
        if base.is_null() {
            return Err(Error::NoSuchObject("BRepPrimAPI_MakeRevol: null base shape"));
        }
        build_curves_3d(base)?;
        let (work_base, copy_map) = if copy {
            let (copied, map) = deep_copy_shape(base)?;
            (copied, Some(map))
        } else {
            (base.clone(), None)
        };

        // Pass copy = false to Sweep because deep_copy_shape already isolated all TShapes when requested,
        // allowing Sweep::process to share invariant axis vertices/edges between start and end caps.
        let mut revol = Revol::new(&work_base, axis, angle, false)?;
        let shape = revol.shape()?;
        if !shape.is_null() {
            update_faces(&shape);
        }

        let closed = revol.sweep.core.dir_wire.closed;
        let has_caps = !closed || (work_base.shape_type() != ShapeEnum::Face && revol.sweep.core.is_used(1, 2));
        let (first_shape, last_shape) = if has_caps {
            let fs = revol.sweep.first_shape(&work_base)?;
            let ls = revol.sweep.last_shape(&work_base)?;
            (
                if fs.is_null() { None } else { Some(fs) },
                if ls.is_null() { None } else { Some(ls) },
            )
        } else {
            (None, None)
        };

        Ok(MakeRevol { revol, shape, first_shape, last_shape, copy_map })
    }

    /// Convenience constructor for a full `2π` revolution.
    pub fn full(base: &Shape, axis: &Ax1, copy: bool) -> Result<Self> {
        Self::new(base, axis, 2.0 * PI, copy)
    }

    /// The resulting revolved shape.
    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    /// The start cap / starting shape (at angle 0), if present in the result.
    pub fn first_shape(&self) -> Option<&Shape> {
        self.first_shape.as_ref()
    }

    /// The end cap / ending shape (at `angle`), if present in the result.
    pub fn last_shape(&self) -> Option<&Shape> {
        self.last_shape.as_ref()
    }

    /// Returns the shape(s) swept from a sub-shape `sub` of the input `base`
    /// (for example, the revolved `Face` generated by an input sketch `Edge`).
    pub fn generated(&self, sub: &Shape) -> Vec<Shape> {
        let mapped = match &self.copy_map {
            Some(map) => match map.seek(sub) {
                Some(s) => s,
                None => return Vec::new(),
            },
            None => sub,
        };
        if self.revol.sweep.gen_is_used(mapped) {
            let ig = self.revol.sweep.core.gen_tool.find_index(mapped);
            if ig != 0 {
                let s = self.revol.sweep.core.shape_at(ig, 1).clone();
                if !s.is_null() {
                    return vec![s];
                }
            }
        }
        Vec::new()
    }

    /// Returns `true` if `sub` did not contribute any geometry to the revolved result
    /// (for example, an edge lying on the revolution axis in a full 360° revolution).
    pub fn is_deleted(&self, sub: &Shape) -> bool {
        let mapped = match &self.copy_map {
            Some(map) => match map.seek(sub) {
                Some(s) => s,
                None => return true,
            },
            None => sub,
        };
        !self.revol.sweep.is_used(mapped) && !self.revol.sweep.gen_is_used(mapped)
    }
}
