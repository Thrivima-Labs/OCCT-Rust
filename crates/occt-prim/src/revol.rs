//! BRepSweep_Rotation, BRepSweep_Revol and BRepPrimAPI_MakeRevol (TKPrim): the rotational sweep of a shape about
//! an axis (`Ax1`) by an angle (a full turn, or `0 < |angle| < 2π`; negative angles turn about the reversed axis,
//! angles past a full turn are reduced by whole turns).
//!
//! The faces swept by edges get the canonical surface GeomAdaptor_SurfaceOfRevolution recognises (plane,
//! cylinder, cone, sphere, torus; occt-brepadaptor's port) or a Geom_SurfaceOfRevolution of the trimmed edge
//! curve; the pcurves, tolerances (ComputeTolerance), orientations (DirectSolid), shared-shape rules and the split
//! of a full turn's shell (BRepTools_Quilt, from occt-sewing) follow BRepSweep_Rotation.cxx. MakeRevol adds
//! BuildCurves3d on the input, CheckValidity (no edge may cross the axis: Extrema_ExtCC from occt-extrema2),
//! BRepLib::UpdateInnerTolerances and the copy of a degenerated edge shared by several faces (BRepTools_ReShape,
//! from occt-brepbuilder2, with its replacements kept as the history Generated reads).

use crate::error::{Error, Result};
use crate::sweep::{as_edge, as_face, as_vertex, build_curves_3d, is_really_closed, NumShape, Sweep, SweepCore, SweepKind};
use occt_brepadaptor::{BRepAdaptorCurve, BRepAdaptorSurface, CurveAdaptor, SurfaceOfRevolutionAdaptor};
use occt_geom::geom2d::{Circle2d, Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{
    Circle, ConicalSurface, Curve, CurveType, GeomCurve, GeomSurface, CylindricalSurface, GeomAdaptorCurve, GeomAdaptorSurface, HCurve, Line,
    Plane, SphericalSurface, Surface, SurfaceOfRevolution, SurfaceType, ToroidalSurface, TrimmedCurve,
};
use occt_gp::{elclib, elslib, precision, Ax1, Ax22d, Ax2, Circ, Dir, Dir2d, Lin, Lin2d, Pnt2d, Trsf, Vec3};
use occt_topo::brep::tool;
use occt_topo::{Builder, Edge, Explorer, Face, Location, Orientation, Shape, ShapeEnum};
use std::f64::consts::PI;
use std::sync::Arc;

const CONFUSION: f64 = precision::confusion();
const PCONFUSION: f64 = precision::p_confusion();
const ANGULAR: f64 = precision::angular();

/// BRepSweep_Rotation's own data: the axis and the (positive) angle.
#[derive(Debug)]
pub struct Rotation {
    pub axis: Ax1,
    pub angle: f64,
}

impl Rotation {
    /// BRepSweep_Rotation(S, N, L, A, D, C): Standard_ConstructionError when `angle` < Precision::Angular.
    pub fn new(axis: Ax1, angle: f64) -> Result<Rotation> {
        if angle < ANGULAR {
            return Err(Error::Construction("BRepSweep_Rotation::Constructor"));
        }
        Ok(Rotation { axis, angle })
    }

    /// The face's surface (without its location) is a plane for GeomAdaptor_Surface.
    fn is_plane(f: &Shape) -> Result<bool> {
        Ok(match tool::surface(&as_face(f)).0 {
            Some(s) => GeomAdaptorSurface::new(&s)?.get_type() == SurfaceType::Plane,
            None => false,
        })
    }
}

/// The edge's 3D curve with its location applied and its range (BRep_Tool::Curve(E, First, Last)).
fn located_curve(e: &Edge) -> Result<Option<(HCurve, f64, f64)>> {
    let (c, l, f, la) = tool::curve(e);
    Ok(match c {
        Some(c) if l.is_identity() => Some((c, f, la)),
        Some(c) => Some((Arc::new(c.transformed(l.transformation())?), f, la)),
        None => None,
    })
}

/// ComputeTolerance(E, F, C): 1.5 times the largest distance, over 24 samples, between the edge's 3D curve and
/// the pcurve on the face's surface (at least 1e-7; the edge's own tolerance for a degenerated edge).
fn compute_tolerance(e: &Edge, f: &Face, c: &Curve2d) -> Result<f64> {
    if tool::degenerated(e) {
        return Ok(tool::tolerance_edge(e));
    }
    let (s, l) = tool::surface(f);
    let s = s.ok_or(Error::NoSuchObject("BRepSweep_Rotation: face without a surface"))?;
    let s = if l.is_identity() { (*s).clone() } else { s.transformed(l.transformation())? };
    let (c3d, first, last) = located_curve(e)?.ok_or(Error::NoSuchObject("BRepSweep_Rotation: edge without a curve"))?;
    let mut d2: f64 = 0.;
    let nn = 23;
    let unsurnn = 1. / nn as f64;
    for i in 0..=nn {
        let t = unsurnn * i as f64;
        let u = first * (1. - t) + last * t;
        let pc3d = c3d.d0(u)?;
        let uv = c.d0(u)?;
        let pcons = s.d0(uv.x(), uv.y())?;
        if precision::is_infinite(pcons.x()) || precision::is_infinite(pcons.y()) || precision::is_infinite(pcons.z()) {
            d2 = precision::infinite();
            break;
        }
        let temp = pc3d.square_distance(&pcons);
        if temp > d2 {
            d2 = temp;
        }
    }
    d2 = 1.5 * d2.sqrt();
    if d2 < 1.0e-7 {
        d2 = 1.0e-7;
    }
    Ok(d2)
}

/// SetThePCurve(B, E, F, O, C): the pcurve, or with the one already there the pair of a closed edge (ordered by
/// `o`); on a plane the pcurve is always replaced.
fn set_the_pcurve(e: &Edge, f: &Face, o: Orientation, c: HCurve2d) -> Result<()> {
    let (s, _) = tool::surface(f);
    let is_plane = matches!(s.as_deref(), Some(Surface::Plane(_)));
    let oc = if is_plane { None } else { tool::curve_on_surface(e, f).0 };
    let tol = compute_tolerance(e, f, &c)?;
    let b = Builder;
    match oc {
        None => b.update_edge_pcurve_face(e, Some(c), f, tol)?,
        Some(oc) if o == Orientation::Reversed => b.update_edge_pcurves_face(e, Some(oc), Some(c), f, tol)?,
        Some(oc) => b.update_edge_pcurves_face(e, Some(c), Some(oc), f, tol)?,
    }
    Ok(())
}

fn line2d(p: Pnt2d, d: Dir2d) -> HCurve2d {
    Arc::new(Curve2d::Line(Line2d::from_lin2d(&Lin2d::new(p, d))))
}

impl SweepKind for Rotation {
    fn make_empty_vertex(&self, c: &mut SweepCore, gen_v: &Shape, dir_v: &NumShape) -> Result<Shape> {
        // Called only in construction mode with copy.
        if !c.copy {
            return Err(Error::Construction("BRepSweep_Rotation::MakeEmptyVertex"));
        }
        let v = as_vertex(gen_v);
        let mut p = tool::pnt(&v);
        if dir_v.index == 2 {
            p.transform(c.location.transformation());
        }
        let nv = Builder.make_vertex(&p, tool::tolerance_vertex(&v)).into_shape();
        if dir_v.index == 1 && self.is_invariant(c, gen_v) && c.dir_tool.nb_shapes() == 3 {
            let ig = c.gen_index(gen_v)?;
            c.set_built(ig, 3);
            c.set_shape(ig, 3, nv.clone());
        }
        Ok(nv)
    }

    fn make_empty_directing_edge(&self, _c: &mut SweepCore, gen_v: &Shape, _dir_e: &NumShape) -> Result<Shape> {
        let v = as_vertex(gen_v);
        let p = tool::pnt(&v);
        let dirz = *self.axis.direction();
        let vz = Vec3::from_dir(&dirz);
        let mut o = *self.axis.location();
        o.translate(&(vz * vz.dot(&Vec3::from_points(&o, &p))));
        let tol = tool::tolerance_vertex(&v);
        let b = Builder;
        if o.is_equal(&p, CONFUSION) {
            // A degenerated edge: a null-radius circle, made degenerated (its 3D curve removed) so that the
            // parameters set later are kept.
            let gc = Circle::from_circ(&Circ::new(Ax2::from_pnt_dir(o, dirz), 0.)?);
            let e = b.make_edge(Some(Arc::new(Curve::Circle(gc))), tol);
            b.degenerated(&e, true)?;
            Ok(e.into_shape())
        } else {
            let ax = Ax2::new(o, dirz, Dir::from_vec(Vec3::from_points(&o, &p))?)?;
            let gc = Circle::from_circ(&Circ::new(ax, o.distance(&p))?);
            Ok(b.make_edge(Some(Arc::new(Curve::Circle(gc))), tol).into_shape())
        }
    }

    fn make_empty_generating_edge(&self, c: &mut SweepCore, gen_e: &Shape, dir_v: &NumShape) -> Result<Shape> {
        // Called with copy, or only when the meridian touches the axis.
        let e = as_edge(gen_e);
        let b = Builder;
        let ne = if tool::degenerated(&e) {
            let ne = b.make_edge_empty();
            b.update_edge_tol(&ne, tool::tolerance_edge(&e))?;
            b.degenerated(&ne, true)?;
            ne
        } else {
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
            b.make_edge(cu, tool::tolerance_edge(&e))
        };
        let ne = ne.into_shape();
        if dir_v.index == 1 && self.is_invariant(c, gen_e) && c.dir_tool.nb_shapes() == 3 {
            let ig = c.gen_index(gen_e)?;
            c.set_built(ig, 3);
            c.set_shape(ig, 3, ne.clone());
        }
        Ok(ne)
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
        // Glue the parameters of the vertices directly in the cap faces.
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
        let (ori, param) = if dir_v.index == 2 { (Orientation::Reversed, self.angle) } else { (Orientation::Forward, 0.0) };
        let v_wnt = as_vertex(new_v).oriented(ori);
        Builder.update_vertex_on_edge(&v_wnt, param, &as_edge(new_e), PCONFUSION)?;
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
        let (s, toler): (Surface, f64) = if gen_s.shape_type() == ShapeEnum::Edge {
            let e = as_edge(gen_s);
            let (cu, l, first, last) = tool::curve(&e);
            let cu = cu.ok_or(Error::NoSuchObject("BRepSweep_Rotation::MakeEmptyFace: edge without a 3D curve"))?;
            let toler = tool::tolerance_edge(&e);
            // The curve copied, trimmed to the edge's range (jgv, 9.12.03), then moved by the edge's location.
            let mut cc = Curve::Trimmed(TrimmedCurve::new(cu, first, last, true, true)?);
            if !l.is_identity() {
                cc = cc.transformed(l.transformation())?;
            }
            let cc: HCurve = Arc::new(cc);
            let hc = GeomAdaptorCurve::with_bounds(&cc, first, last)?;
            let a_s = SurfaceOfRevolutionAdaptor::new(CurveAdaptor::Geom(hc), &self.axis)?;
            let s = match a_s.get_type()? {
                SurfaceType::Plane => Surface::Plane(Plane::from_pln(&a_s.plane()?)),
                SurfaceType::Cylinder => Surface::Cylinder(CylindricalSurface::from_cylinder(&a_s.cylinder()?)),
                SurfaceType::Sphere => Surface::Sphere(SphericalSurface::from_sphere(&a_s.sphere()?)),
                SurfaceType::Cone => Surface::Cone(ConicalSurface::from_cone(&a_s.cone()?)),
                SurfaceType::Torus => Surface::Torus(ToroidalSurface::from_torus(&a_s.torus()?)),
                _ => Surface::Revolution(SurfaceOfRevolution::new(cc, &self.axis)),
            };
            (s, toler)
        } else {
            let f = as_face(gen_s);
            let (s, l) = tool::surface(&f);
            let s = s.ok_or(Error::NoSuchObject("BRepSweep_Rotation::MakeEmptyFace: face without a surface"))?;
            let mut s = s.transformed(l.transformation())?;
            if dir_s.index == 2 {
                s = s.transformed(c.location.transformation())?;
            }
            (s, tool::tolerance_face(&f))
        };
        Ok(Builder.make_face(Some(Arc::new(s)), toler).into_shape())
    }

    fn set_pcurve(
        &self,
        _c: &SweepCore,
        new_f: &Shape,
        new_e: &Shape,
        gen_f: &Shape,
        gen_e: &Shape,
        _d: &NumShape,
        o: Orientation,
    ) -> Result<()> {
        // The cap faces' edges get the pcurves of the generating face's edges.
        let pc = tool::curve_on_surface(&as_edge(gen_e), &as_face(gen_f)).0;
        let pc = pc.ok_or(Error::NoSuchObject("BRepSweep_Rotation::SetPCurve: no pcurve on the generating face"))?;
        set_the_pcurve(&as_edge(new_e), &as_face(new_f), o, pc)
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
        let ne = as_edge(new_e);
        let nf = as_face(new_f);
        let s = tool::surface(&nf).0.ok_or(Error::NoSuchObject("BRepSweep_Rotation: face without a surface"))?;
        let a_s = GeomAdaptorSurface::new(&s)?;
        let l = match a_s.get_type() {
            SurfaceType::Plane => {
                let ax3 = *a_s.plane()?.position();
                let (cu, loc, _, _) = tool::curve(&ne);
                let cu = cu.ok_or(Error::Construction("BRepSweep_Rotation::SetGeneratingPCurve"))?;
                let line: &Line = match &*cu {
                    Curve::Line(l) => l,
                    Curve::Trimmed(t) => match &**t.basis_curve() {
                        Curve::Line(l) => l,
                        _ => return Err(Error::Construction("BRepSweep_Rotation::SetGeneratingPCurve")),
                    },
                    _ => return Err(Error::Construction("BRepSweep_Rotation::SetGeneratingPCurve")),
                };
                let mut gl = line.lin();
                gl.transform(loc.transformation());
                let point = *gl.location();
                let dir = *gl.direction();
                let (u, v) = elslib::plane_parameters(&ax3, &point);
                Lin2d::new(Pnt2d::new(u, v), Dir2d::new(dir.dot(ax3.x_direction()), dir.dot(ax3.y_direction()))?)
            }
            SurfaceType::Torus => {
                let tor = a_s.torus()?;
                let bc = BRepAdaptorCurve::new(&ne)?;
                let uu = bc.first_parameter();
                let point = bc.d0(uu)?;
                let (mut u, mut v) = if point.distance(tor.location()) < CONFUSION {
                    (0., PI)
                } else {
                    elslib::torus_parameters(tor.position(), tor.major_radius(), tor.minor_radius(), &point)
                };
                v = elclib::in_period(v, 0., 2. * PI);
                if (2. * PI - v) <= PCONFUSION {
                    v -= 2. * PI;
                }
                if dir_v.index == 2 {
                    u = elclib::adjust_periodic(-PI, PI, PCONFUSION, u - self.angle, u).1;
                } else {
                    u = elclib::adjust_periodic(-PI, PI, PCONFUSION, u, u + self.angle).0;
                }
                Lin2d::new(Pnt2d::new(u, v - uu), Dir2d::DY)
            }
            SurfaceType::Sphere => {
                let sph = a_s.sphere()?;
                let bc = BRepAdaptorCurve::new(&ne)?;
                let uu = bc.first_parameter();
                let point = bc.d0(uu)?;
                let (_, v) = elslib::sphere_parameters(sph.position(), sph.radius(), &point);
                let u = if dir_v.index == 2 { self.angle } else { 0. };
                Lin2d::new(Pnt2d::new(u, v - uu), Dir2d::DY)
            }
            _ => {
                let u = if dir_v.index == 2 { self.angle } else { 0. };
                Lin2d::new(Pnt2d::new(u, 0.), Dir2d::DY)
            }
        };
        set_the_pcurve(&ne, &nf, o, Arc::new(Curve2d::Line(Line2d::from_lin2d(&l))))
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
        let ne = as_edge(new_e);
        let nf = as_face(new_f);
        let ge = as_edge(gen_e);
        let gv = as_vertex(gen_v);
        let s = tool::surface(&nf).0.ok_or(Error::NoSuchObject("BRepSweep_Rotation: face without a surface"))?;
        let a_s = GeomAdaptorSurface::new(&s)?;
        let par = tool::parameter(&gv, &ge)?;
        let p2 = tool::pnt(&gv);
        let pc: HCurve2d = match a_s.get_type() {
            SurfaceType::Plane => {
                let pln = a_s.plane()?;
                let ax3 = *pln.position();
                let r = pln.location().distance(&p2);
                let (u, v) = elslib::plane_parameters(&ax3, &p2);
                // gp_Ax22d(origin, (u, v), DY): direct when (u, v) ^ DY >= 0, i.e. u >= 0.
                let axe = Ax22d::new(Pnt2d::new(0., 0.), Dir2d::new(u, v)?, Dir2d::DY);
                Arc::new(Curve2d::Circle(Circle2d::from_ax22d(axe, r)?))
            }
            SurfaceType::Cone => {
                let cone = a_s.cone()?;
                let (_, v) = elslib::cone_parameters(cone.position(), cone.ref_radius(), cone.semi_angle(), &p2);
                line2d(Pnt2d::new(0., v), Dir2d::DX)
            }
            SurfaceType::Sphere => {
                let sph = a_s.sphere()?;
                let (_, v) = elslib::sphere_parameters(sph.position(), sph.radius(), &p2);
                line2d(Pnt2d::new(0., v), Dir2d::DX)
            }
            SurfaceType::Torus => {
                let tor = a_s.torus()?;
                let bc = BRepAdaptorCurve::new(&ge)?;
                let p1 = bc.d0(bc.first_parameter())?;
                let (u1, v1) = if p1.distance(tor.location()) < CONFUSION {
                    (0., PI)
                } else {
                    elslib::torus_parameters(tor.position(), tor.major_radius(), tor.minor_radius(), &p1)
                };
                let p2 = bc.d0(bc.last_parameter())?;
                let v2 = if p2.distance(tor.location()) < CONFUSION {
                    PI
                } else {
                    elslib::torus_parameters(tor.position(), tor.major_radius(), tor.minor_radius(), &p2).1
                };
                let (v1, v2) = elclib::adjust_periodic(0., 2. * PI, PCONFUSION, v1, v2);
                let u1 = elclib::adjust_periodic(-PI, PI, PCONFUSION, u1, u1 + self.angle).0;
                let p = if gen_v.orientation() == Orientation::Forward { Pnt2d::new(u1, v1) } else { Pnt2d::new(u1, v2) };
                line2d(p, Dir2d::DX)
            }
            _ => line2d(Pnt2d::new(0., par), Dir2d::DX),
        };
        set_the_pcurve(&ne, &nf, o, pc)
    }

    /// DirectSolid: the shell is forward when the turn goes along the face's normal at a point
    /// strictly on the profile's side of the axis (`((P - O) ^ D) . (dS/du ^ dS/dv) > 0`).
    ///
    /// Using the midpoint of UV bounds alone can fail when a rational/Bezier/B-spline meridian has
    /// control poles on the opposite side of the axis (so its UV box spans both sides of the axis
    /// even though the curve stays on one side). In that case we pick a sample point on the face's
    /// boundary farthest from the axis so `(P - O) ^ D` has the true profile side's sign.
    fn direct_solid(&self, _c: &SweepCore, gen_s: &Shape, _d: &NumShape) -> Result<Orientation> {
        let face = as_face(gen_s);
        let surf = BRepAdaptorSurface::new(&face, true)?;
        let tol2 = CONFUSION * CONFUSION;
        let loc = *self.axis.location();
        let dir = Vec3::from_dir(self.axis.direction());
        let (u1, u2) = (surf.first_u_parameter(), surf.last_u_parameter());
        let (v1, v2) = (surf.first_v_parameter(), surf.last_v_parameter());
        let tx = 0.5;
        let r = surf.d1(tx * (u1 + u2), tx * (v1 + v2))?;
        let (mut du, mut dv) = (r.d1u, r.d1v);
        let mut p_eval = r.p;
        if surf.get_type() == SurfaceType::Plane {
            // For a planar face, (du x dv) is constant across the whole plane; evaluate (P - O) x D
            // at the boundary point farthest from the axis so it never lands on the wrong side.
            let mut best_sq = 0.0_f64;
            let mut best_p = p_eval;
            let mut ex = Explorer::find(gen_s, ShapeEnum::Edge);
            while ex.more() {
                let e = as_edge(ex.current());
                ex.next();
                if tool::degenerated(&e) {
                    continue;
                }
                if let Ok((Some(c), f, l)) = tool::curve_transformed(&e) {
                    for k in 0..=8 {
                        let t = f + (l - f) * (k as f64 / 8.0);
                        if let Ok(q) = c.d0(t) {
                            let sq = Vec3::from_points(&loc, &q).crossed(&dir).square_magnitude();
                            if sq > best_sq {
                                best_sq = sq;
                                best_p = q;
                            }
                        }
                    }
                }
            }
            if best_sq > tol2 {
                p_eval = best_p;
            }
        }
        let mut v = Vec3::from_points(&loc, &p_eval).crossed(&dir);
        if v.square_magnitude() < tol2 {
            let tx = 0.43213918;
            let r = surf.d1(u1 * (1. - tx) + u2 * tx, v1 * (1. - tx) + v2 * tx)?;
            du = r.d1u;
            dv = r.d1v;
            v = Vec3::from_points(&loc, &r.p).crossed(&dir);
        }
        Ok(if v.dot_cross(&du, &dv) > 0. { Orientation::Forward } else { Orientation::Reversed })
    }

    fn ggd_shape_is_to_add(
        &self,
        c: &SweepCore,
        new_s: &Shape,
        new_sub: &Shape,
        gen_s: &Shape,
        sub_gen_s: &Shape,
        dir_s: &NumShape,
    ) -> Result<bool> {
        if new_s.shape_type() == ShapeEnum::Face
            && new_sub.shape_type() == ShapeEnum::Edge
            && gen_s.shape_type() == ShapeEnum::Edge
            && sub_gen_s.shape_type() == ShapeEnum::Vertex
            && dir_s.typ == ShapeEnum::Edge
            && Self::is_plane(new_s)?
        {
            return Ok(!self.is_invariant(c, sub_gen_s));
        }
        Ok(true)
    }

    fn gdd_shape_is_to_add(
        &self,
        _c: &SweepCore,
        new_s: &Shape,
        new_sub: &Shape,
        gen_s: &Shape,
        dir_s: &NumShape,
        sub_dir_s: &NumShape,
    ) -> Result<bool> {
        let partial = (self.angle - 2. * PI).abs() > ANGULAR;
        if new_s.shape_type() == ShapeEnum::Solid
            && new_sub.shape_type() == ShapeEnum::Face
            && gen_s.shape_type() == ShapeEnum::Face
            && dir_s.typ == ShapeEnum::Edge
            && sub_dir_s.typ == ShapeEnum::Vertex
        {
            return Ok(partial);
        }
        if new_s.shape_type() == ShapeEnum::Face
            && new_sub.shape_type() == ShapeEnum::Edge
            && gen_s.shape_type() == ShapeEnum::Edge
            && dir_s.typ == ShapeEnum::Edge
            && sub_dir_s.typ == ShapeEnum::Vertex
            && Self::is_plane(new_s)?
        {
            return Ok(partial);
        }
        Ok(true)
    }

    fn separated_wires(
        &self,
        _c: &SweepCore,
        new_s: &Shape,
        new_sub: &Shape,
        gen_s: &Shape,
        sub_gen_s: &Shape,
        dir_s: &NumShape,
    ) -> Result<bool> {
        if new_s.shape_type() == ShapeEnum::Face
            && new_sub.shape_type() == ShapeEnum::Edge
            && gen_s.shape_type() == ShapeEnum::Edge
            && sub_gen_s.shape_type() == ShapeEnum::Vertex
            && dir_s.typ == ShapeEnum::Edge
            && Self::is_plane(new_s)?
        {
            return Ok((self.angle - 2. * PI).abs() <= ANGULAR);
        }
        Ok(false)
    }

    fn has_shape(&self, c: &SweepCore, gen_s: &Shape, dir_s: &NumShape) -> bool {
        if dir_s.typ == ShapeEnum::Edge && gen_s.shape_type() == ShapeEnum::Edge {
            // The edge must have entrails.
            let e = as_edge(gen_s);
            if tool::degenerated(&e) || tool::curve(&e).0.is_none() || self.is_invariant(c, gen_s) {
                return false;
            }
            // Seam edges.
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
        let lin = Lin::new(self.axis);
        match gen_s.shape_type() {
            ShapeEnum::Edge => {
                let e = as_edge(gen_s);
                let Ok(ac) = BRepAdaptorCurve::new(&e) else { return false };
                let t = ac.get_type();
                if !matches!(t, CurveType::Line | CurveType::BSplineCurve | CurveType::BezierCurve) {
                    return false;
                }
                let (v1, v2) = occt_topo::top_exp::vertices(&e, false);
                let inv = |v: &occt_topo::Vertex| !v.is_null() && lin.distance(&tool::pnt(v)) <= tool::tolerance_vertex(v);
                if !(inv(&v1) && inv(&v2)) {
                    return false;
                }
                if t == CurveType::Line {
                    return true;
                }
                let tol = tool::tolerance_vertex(&v1).max(tool::tolerance_vertex(&v2));
                let poles = if t == CurveType::BSplineCurve {
                    ac.bspline().map(|b| b.poles().to_vec())
                } else {
                    ac.bezier().map(|b| b.poles().to_vec())
                };
                match poles {
                    Ok(poles) => poles.iter().all(|p| lin.distance(p) <= tol),
                    Err(_) => false,
                }
            }
            ShapeEnum::Vertex => {
                let v = as_vertex(gen_s);
                lin.distance(&tool::pnt(&v)) <= tool::tolerance_vertex(&v)
            }
            _ => false,
        }
    }

    /// SplitShell: BRepTools_Quilt's shells of the new shell.
    fn split_shell(&self, new_shell: &Shape) -> Result<Shape> {
        let mut q = occt_sewing::quilt::Quilt::new();
        q.add(new_shell).map_err(|_| Error::Construction("BRepTools_Quilt::Add"))?;
        q.shells().map_err(|_| Error::Construction("BRepTools_Quilt::Shells"))
    }
}

/// BRepSweep_Revol
pub struct Revol {
    pub sweep: Sweep<Rotation>,
}

impl Revol {
    /// Angle(D): |D| less whole turns until at most 2π (+ Precision::Angular).
    fn reduced_angle(d: f64) -> f64 {
        let mut d = d.abs();
        while d > 2. * PI + ANGULAR {
            d -= 2. * PI;
        }
        d
    }

    /// BRepSweep_Revol(S, A, D, C): sweeps `s` about `axis` (reversed for a negative `angle`) by `angle`.
    pub fn new(s: &Shape, axis: &Ax1, angle: f64, copy: bool) -> Result<Revol> {
        if !angle.is_finite() {
            return Err(Error::Construction("BRepSweep_Revol::Constructor"));
        }
        let ang = Self::reduced_angle(angle);
        let ax = if angle < 0. { axis.reversed() } else { *axis };
        // NumShape(D): closed for a full turn.
        let closed = (ang - 2. * PI).abs() <= ANGULAR;
        let n = NumShape::new(2, ShapeEnum::Edge, closed, false, false);
        let mut t = Trsf::default();
        t.set_rotation(&ax, ang);
        let kind = Rotation::new(ax, ang)?;
        let sweep = Sweep::new(&s.oriented(Orientation::Forward), n, Location::new(&t), copy, kind)?;
        if ang <= ANGULAR {
            return Err(Error::Construction("BRepSweep_Revol::Constructor"));
        }
        Ok(Revol { sweep })
    }

    pub fn shape(&mut self) -> Result<Shape> {
        self.sweep.shape()
    }

    /// Angle()
    pub fn angle(&self) -> f64 {
        self.sweep.kind.angle
    }

    /// Axe()
    pub fn axe(&self) -> Ax1 {
        self.sweep.kind.axis
    }
}

/// IsIntersect(C, Axe): the curve meets the axis strictly inside its range (an extremum at Precision::Confusion).
fn is_intersect(c: &GeomAdaptorCurve, axe: &Ax1) -> Result<bool> {
    let an_axis = Lin::new(*axe);
    // Quick test for a circle.
    if c.get_type() == CurveType::Circle {
        let circ = c.circle()?;
        let mut r2 = circ.radius() - CONFUSION;
        r2 *= r2;
        if an_axis.square_distance(circ.location()) > r2 {
            return Ok(false);
        }
    }
    let al: HCurve = Arc::new(Curve::Line(Line::from_lin(&an_axis)));
    let a_lin = GeomAdaptorCurve::new(&al)?;
    let par_tol = c.resolution(CONFUSION);
    let (par_f, par_l) = (c.first_parameter() + par_tol, c.last_parameter() - par_tol);
    let ext_err = |_| Error::Construction("Extrema_ExtCC");
    let mut extr = occt_extrema2::ext_cc::ExtCC::new(c, &a_lin, 1.0e-10, 1.0e-10).map_err(ext_err)?;
    extr.perform().map_err(ext_err)?;
    if extr.is_done() {
        for i in 1..=extr.nb_ext().map_err(ext_err)? {
            if extr.square_distance(i).map_err(ext_err)? > precision::square_confusion() {
                continue;
            }
            let (p1, _) = extr.points(i).map_err(ext_err)?;
            if par_f < p1.parameter() && p1.parameter() < par_l {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Golden-section minimization of signed radial coordinate `rho(t)` on `[a, b]`.
fn min_rho_on_interval(
    hc: &GeomAdaptorCurve,
    origin: &occt_gp::Pnt,
    radial: &Vec3,
    mut a: f64,
    mut b: f64,
) -> Result<f64> {
    const INV_PHI: f64 = 0.618_033_988_749_894_9;
    let rho = |t: f64| -> Result<f64> {
        let p = hc.d0(t)?;
        Ok(Vec3::from_points(origin, &p).dot(radial))
    };
    let mut c = b - INV_PHI * (b - a);
    let mut d = a + INV_PHI * (b - a);
    let mut fc = rho(c)?;
    let mut fd = rho(d)?;
    for _ in 0..40 {
        if fc < fd {
            b = d;
            d = c;
            fd = fc;
            c = b - INV_PHI * (b - a);
            fc = rho(c)?;
        } else {
            a = c;
            c = d;
            fc = fd;
            d = a + INV_PHI * (b - a);
            fd = rho(d)?;
        }
    }
    Ok(fc.min(fd))
}

/// BRepPrimAPI_MakeRevol::CheckValidity: no edge crosses the axis (edges lying on or touching it tangentially
/// from one side are allowed).
fn check_validity(s: &Shape, a: &Ax1) -> Result<bool> {
    let axis_lin = Lin::new(*a);
    let origin = *a.location();
    let axis_dir = Vec3::from_dir(a.direction());

    // Gather all non-degenerated edge curves first.
    let mut curves: Vec<(GeomAdaptorCurve, f64, f64)> = Vec::new();
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = as_edge(ex.current());
        ex.next();
        if tool::degenerated(&e) {
            continue;
        }
        let (cu, l, first, last) = tool::curve(&e);
        let cu = cu.ok_or(Error::NoSuchObject("BRepPrimAPI_MakeRevol::CheckValidity: edge without a 3D curve"))?;
        let cc = Curve::Trimmed(TrimmedCurve::new(cu, first, last, true, true)?).transformed(l.transformation())?;
        let cc: HCurve = Arc::new(cc);
        let hc = GeomAdaptorCurve::with_bounds(&cc, first, last)?;
        curves.push((hc, first, last));
    }

    // Check if the profile lies in a single meridian plane containing the axis.
    let mut max_perp = 0.0_f64;
    let mut best_perp = Vec3::default();
    for (hc, first, last) in &curves {
        for k in 0..=8 {
            let t = first + (last - first) * (k as f64 / 8.0);
            let p = hc.d0(t)?;
            let v = Vec3::from_points(&origin, &p);
            let v_perp = v.subtracted(&axis_dir.multiplied(v.dot(&axis_dir)));
            let m = v_perp.magnitude();
            if m > max_perp {
                max_perp = m;
                best_perp = v_perp;
            }
        }
    }

    if max_perp > CONFUSION {
        let radial = best_perp.multiplied(1.0 / max_perp);
        let normal = axis_dir.crossed(&radial);
        let plane_tol = 1e-5 * max_perp.max(1.0);
        let mut coplanar = true;
        'plane_check: for (hc, first, last) in &curves {
            for k in 0..=16 {
                let t = first + (last - first) * (k as f64 / 16.0);
                let p = hc.d0(t)?;
                if Vec3::from_points(&origin, &p).dot(&normal).abs() > plane_tol {
                    coplanar = false;
                    break 'plane_check;
                }
            }
        }
        if coplanar {
            // Every edge of a coplanar profile must stay on one side of the axis (`rho >= -CONFUSION`).
            // Touching `rho == 0` tangentially without crossing is valid; dipping strictly to `rho < -CONFUSION`
            // is invalid even if the edge endpoints lie on the axis.
            const N: usize = 64;
            for (hc, first, last) in &curves {
                let mut rhos = [0.0_f64; N + 1];
                for (k, slot) in rhos.iter_mut().enumerate() {
                    let t = first + (last - first) * (k as f64 / N as f64);
                    let p = hc.d0(t)?;
                    let r = Vec3::from_points(&origin, &p).dot(&radial);
                    if r < -CONFUSION {
                        return Ok(false);
                    }
                    *slot = r;
                }
                for k in 1..N {
                    if rhos[k] <= rhos[k - 1] && rhos[k] <= rhos[k + 1] && rhos[k] < 0.25 * max_perp {
                        let ta = first + (last - first) * ((k - 1) as f64 / N as f64);
                        let tb = first + (last - first) * ((k + 1) as f64 / N as f64);
                        if min_rho_on_interval(hc, &origin, &radial, ta, tb)? < -CONFUSION {
                            return Ok(false);
                        }
                    }
                }
            }
            return Ok(true);
        }
    }

    // General non-coplanar 3D shape: fall back to OCCT's ExtCC axis intersection test.
    for (hc, first, last) in &curves {
        let mut ratio = 1;
        loop {
            let pp = hc.d0(first + (last - first) / ratio as f64)?;
            let dist = axis_lin.distance(&pp);
            ratio += 1;
            if !(dist < CONFUSION && ratio < 100) {
                break;
            }
        }
        if ratio < 100 && is_intersect(hc, a)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// BRepPrimAPI_MakeRevol: builds a revolved shape (Solid from Face, Shell from Wire, Face from Edge, Edge from
/// Vertex) about an `Ax1` axis.
pub struct MakeRevol {
    pub revol: Revol,
    pub shape: Shape,
    first_shape: Option<Shape>,
    last_shape: Option<Shape>,
    /// myDegenerated: the degenerated edges of the result, a copy for each face past the first that shares one.
    degenerated: Vec<Shape>,
    /// myHist's Modified: each replaced degenerated edge and face with what replaced it.
    modified: Vec<(Shape, Vec<Shape>)>,
}

impl MakeRevol {
    /// BRepPrimAPI_MakeRevol(S, A, D, Copy): revolve `base` about `axis` by `angle` radians. A profile with an
    /// edge crossing the axis (CheckValidity; OCCT then leaves a null shape and IsDone false) gives
    /// `Err(Construction)`.
    pub fn new(base: &Shape, axis: &Ax1, angle: f64, copy: bool) -> Result<Self> {
        if base.is_null() {
            return Err(Error::NoSuchObject("BRepPrimAPI_MakeRevol: null base shape"));
        }
        build_curves_3d(base)?;
        let mut revol = Revol::new(base, axis, angle, copy)?;
        if !check_validity(base, axis)? {
            return Err(Error::Construction("BRepPrimAPI_MakeRevol: an edge of the profile crosses the axis"));
        }
        let mut shape = revol.shape()?;
        occt_brepbuilder::brep_lib::update_inner_tolerances(&shape)
            .map_err(|_| Error::Construction("BRepLib::UpdateInnerTolerances"))?;
        let (degenerated, modified) = split_shared_degenerated(&mut shape)?;
        let gen = revol.sweep.core.gen_shape.clone();
        let fs = revol.sweep.first_shape(&gen)?;
        let ls = revol.sweep.last_shape(&gen)?;
        Ok(MakeRevol {
            revol,
            shape,
            first_shape: (!fs.is_null()).then_some(fs),
            last_shape: (!ls.is_null()).then_some(ls),
            degenerated,
            modified,
        })
    }

    /// BRepPrimAPI_MakeRevol(S, A, Copy): a full turn.
    pub fn full(base: &Shape, axis: &Ax1, copy: bool) -> Result<Self> {
        Self::new(base, axis, 2.0 * PI, copy)
    }

    /// IsDone (always true for a value built by [`MakeRevol::new`]).
    pub fn is_done(&self) -> bool {
        true
    }

    /// The resulting revolved shape.
    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    /// FirstShape(): the shape at angle 0 (None when null).
    pub fn first_shape(&self) -> Option<&Shape> {
        self.first_shape.as_ref()
    }

    /// LastShape(): the shape at the angle (None when null).
    pub fn last_shape(&self) -> Option<&Shape> {
        self.last_shape.as_ref()
    }

    fn modified_of(&self, s: &Shape) -> Option<&Vec<Shape>> {
        self.modified.iter().find(|(k, _)| k.is_same(s)).map(|(_, v)| v)
    }

    /// Generated(S): what a sub-shape `S` of the profile swept (the face of an edge, the edge of a vertex), with
    /// the copies of a shared degenerated edge. Read from the sweep already built by Shape().
    pub fn generated(&self, sub: &Shape) -> Vec<Shape> {
        let mut out = Vec::new();
        if !self.revol.sweep.is_used(sub) {
            return out;
        }
        let core = &self.revol.sweep.core;
        let ig = core.gen_tool.find_index(sub);
        if ig == 0 || !self.revol.sweep.kind.has_shape(core, sub, &core.dir_wire) || !core.is_built(ig, 1) {
            return out;
        }
        let gs = core.shape_at(ig, 1).clone();
        if gs.is_null() || !matches!(gs.shape_type(), ShapeEnum::Vertex | ShapeEnum::Edge | ShapeEnum::Face) {
            return out;
        }
        if gs.shape_type() == ShapeEnum::Edge && tool::degenerated(&as_edge(&gs)) {
            if self.degenerated.iter().any(|d| d.is_same(&gs)) {
                out.push(gs.clone());
                if let Some(m) = self.modified_of(&gs) {
                    out.extend(m.iter().cloned());
                }
            }
            return out;
        }
        match self.modified_of(&gs) {
            Some(m) if !m.is_empty() => out.extend(m.iter().cloned()),
            _ => out.push(gs),
        }
        out
    }

    /// IsDeleted(S): `S` contributes nothing to the result.
    pub fn is_deleted(&self, sub: &Shape) -> bool {
        !self.revol.sweep.is_used(sub)
    }
}

type Replacements = Vec<(Shape, Vec<Shape>)>;

/// The end of BRepPrimAPI_MakeRevol::Build: a degenerated edge met more than once (shared by faces) is copied
/// for each later occurrence, and each face but the first to hold it gets a copy of the matching orientation
/// through BRepTools_ReShape. Returns myDegenerated and the replacements (Modified).
fn split_shared_degenerated(shape: &mut Shape) -> Result<(Vec<Shape>, Replacements)> {
    let b = Builder;
    let mut degenerated: Vec<Shape> = Vec::new();
    // aDegE: each degenerated edge (IsSame) with its occurrences: itself, then copies.
    let mut deg_e: Replacements = Vec::new();
    let mut ex = Explorer::find(shape, ShapeEnum::Edge);
    while ex.more() {
        let e = ex.current().clone();
        ex.next();
        if !tool::degenerated(&as_edge(&e)) {
            continue;
        }
        if let Some((_, l)) = deg_e.iter_mut().find(|(k, _)| k.is_same(&e)) {
            let mut copy = e.empty_copied();
            copy.set_orientation(Orientation::Forward);
            for v in occt_topo::topods::Iterator::new(&e.oriented(Orientation::Forward), false, true) {
                b.add(&copy, &v)?;
            }
            copy.set_orientation(e.orientation());
            l.push(copy.clone());
            degenerated.push(copy);
        } else {
            deg_e.push((e.clone(), vec![e.clone()]));
            degenerated.push(e);
        }
    }
    let mut modified: Replacements = Vec::new();
    if degenerated.is_empty() {
        return Ok((degenerated, modified));
    }
    // Each face with its degenerated edges.
    let mut deg_f: Replacements = Vec::new();
    let mut ex = Explorer::find(shape, ShapeEnum::Face);
    while ex.more() {
        let f = ex.current().clone();
        ex.next();
        let mut exe = Explorer::find(&f, ShapeEnum::Edge);
        while exe.more() {
            let e = exe.current().clone();
            exe.next();
            if tool::degenerated(&as_edge(&e)) {
                match deg_f.iter_mut().find(|(k, _)| k.is_same(&f)) {
                    Some((_, l)) => l.push(e),
                    None => deg_f.push((f.clone(), vec![e])),
                }
            }
        }
    }
    let reshape_err = |_| Error::Construction("BRepTools_ReShape::Apply");
    for (f, del) in &deg_f {
        let mut subs = occt_brepbuilder2::reshape::ReShape::new();
        let mut replaced: Vec<(Shape, Shape)> = Vec::new();
        for e in del {
            let Some((_, cel)) = deg_e.iter_mut().find(|(k, _)| k.is_same(e)) else { continue };
            if let Some(pos) = cel.iter().position(|c| c.is_equal(e) || c.orientation() == e.orientation()) {
                // The first occurrence of the edge stays; the others are replaced by a copy of the same
                // orientation.
                if !cel[pos].is_equal(e) {
                    subs.replace(e, &cel[pos]);
                    replaced.push((e.clone(), cel[pos].clone()));
                }
                cel.remove(pos);
            }
        }
        if replaced.is_empty() {
            continue;
        }
        let nf = subs.apply(f, ShapeEnum::Shape).map_err(reshape_err)?;
        for (e, c) in &replaced {
            match modified.iter_mut().find(|(s, _)| s.is_same(e)) {
                Some((_, l)) => l.push(c.clone()),
                None => modified.push((e.clone(), vec![c.clone()])),
            }
        }
        let mut subs_f = occt_brepbuilder2::reshape::ReShape::new();
        subs_f.replace(f, &nf);
        *shape = subs_f.apply(shape, ShapeEnum::Shape).map_err(reshape_err)?;
        // ReplaceModified(aF, aNF): a single entry for the face.
        match modified.iter_mut().find(|(s, _)| s.is_same(f)) {
            Some((_, l)) => *l = vec![nf],
            None => modified.push((f.clone(), vec![nf])),
        }
    }
    Ok((degenerated, modified))
}
