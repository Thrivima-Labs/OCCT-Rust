//! BRepBndLib::Add / AddClose (ModelingData/TKTopAlgo/BRepBndLib/BRepBndLib.cxx, OCCT 8.0.2) on shapes without
//! triangulations or polygons (occt-topo does not carry them), with the pieces they need:
//! BRepTools::UVBounds / AddUVBounds (TKBRep/BRepTools/BRepTools.cxx) for BRepAdaptor_Surface's restriction, and
//! the BRepAdaptor_Curve / BRepAdaptor_Surface accessors GeomBndLib reads (the edge or face location applied to
//! the gp object or to a copy of the B-spline/Bezier curve, the parameters left untransformed).
//!
//! Not ported (they return `Error::Failure`): edges with only pcurves (Adaptor3d_CurveOnSurface, boxed by
//! GeomBndLib_OtherCurve), offset 3D curves (OtherCurve too under BRepAdaptor_Curve), faces on free-form, swept or
//! offset surfaces, and BRepBndLib::AddOptimal / AddOBB.

use crate::error::{Error, Result};
use crate::geom_bnd_lib as gc;
use crate::geom_bnd_lib2d::curve2d_box;
use crate::geom_bnd_surface as gs;
use crate::{bndlib, BndBox, BndBox2d};
use occt_geom::{CurveType, Geom2dAdaptorCurve, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, GeomSurface, Surface, SurfaceType};
use crate::util::mx;
use occt_gp::precision::{angular, p_confusion};
use occt_gp::{elslib, precision, Ax1, Ax2, Circ, Dir, Dir2d, Lin, Pnt, Trsf, Vec3};
use std::f64::consts::PI;
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Edge, Face, Shape, Vertex};
use std::sync::Arc;

fn geom_err(_: occt_geom::Error) -> Error {
    Error::Failure("BRepBndLib: geometry evaluation failed")
}
fn gp_err(_: occt_gp::Error) -> Error {
    Error::Failure("BRepBndLib: gp construction failed")
}

// ------------------------------------------------------------------------------------------- BRepTools::UVBounds

/// BRepTools::AddUVBounds(F, E, B).
fn add_uv_bounds_edge(f: &Face, e: &Edge, b: &mut BndBox2d) -> Result<()> {
    let (c2d, t1, t2, _) = bt::curve_on_surface(e, f);
    let Some(c2d) = c2d else { return Ok(()) };
    let ga = Geom2dAdaptorCurve::new(&c2d).map_err(geom_err)?;
    let boxc = curve2d_box(&ga, t1, t2, 0.)?;
    let (mut xmin, mut ymin, mut xmax, mut ymax) = (0.0, 0.0, 0.0, 0.0);
    if !boxc.is_void() {
        (xmin, ymin, xmax, ymax) = boxc.get()?;
    }
    let (s, _) = bt::surface(f);
    let mut s = s.ok_or(Error::Failure("BRepTools::AddUVBounds: face without surface"))?;
    let (umin, umax, vmin, vmax) = s.bounds();
    if let Surface::RectangularTrimmed(t) = &*s {
        let basis = t.basis_surface().clone();
        s = basis;
    }
    let is_bspline = matches!(&*s, Surface::BSpline(_));
    let tol2 = 100. * precision::confusion() * precision::confusion();
    let val = |u: f64, v: f64| s.d0(u, v).map_err(geom_err);
    if !s.is_u_periodic() {
        let mut is_up = false;
        if is_bspline && (xmin < umin || xmax > umax) {
            is_up = true;
            if !s.is_u_closed() {
                let step = vmax - vmin;
                let mut v = vmin;
                while v <= vmax {
                    if val(umin, v)?.square_distance(&val(umax, v)?) > tol2 {
                        is_up = false;
                        break;
                    }
                    v += step;
                }
            }
            if is_up {
                let v = (vmin + vmax) * 0.5;
                let mut us: Vec<(f64, f64)> = Vec::new();
                if xmin < umin {
                    let a = [xmin, (xmin + umin) * 0.5, umin];
                    us.extend(a.iter().map(|&x| (x, x + umax - umin)));
                }
                if xmax > umax {
                    let a = [umax, (xmax + umax) * 0.5, xmax];
                    us.extend(a.iter().map(|&x| (x, x - umax + umin)));
                }
                for (a, bb) in us {
                    if val(a, v)?.square_distance(&val(bb, v)?) > tol2 {
                        is_up = false;
                        break;
                    }
                }
            }
        }
        if !is_up {
            if xmin < umin && umin < xmax {
                xmin = umin;
            }
            if xmin < umax && umax < xmax {
                xmax = umax;
            }
        }
    }
    if !s.is_v_periodic() {
        let mut is_vp = false;
        if is_bspline && (ymin < vmin || ymax > vmax) {
            is_vp = true;
            if !s.is_v_closed() {
                let step = umax - umin;
                let mut u = umin;
                while u <= umax {
                    if val(u, vmin)?.square_distance(&val(u, vmax)?) > tol2 {
                        is_vp = false;
                        break;
                    }
                    u += step;
                }
            }
            if is_vp {
                let u = (umin + umax) * 0.5;
                let mut vs: Vec<(f64, f64)> = Vec::new();
                if ymin < vmin {
                    let a = [ymin, (ymin + vmin) * 0.5, vmin];
                    vs.extend(a.iter().map(|&y| (y, y + vmax - vmin)));
                }
                if ymax > vmax {
                    let a = [vmax, (ymax + vmax) * 0.5, ymax];
                    vs.extend(a.iter().map(|&y| (y, y - vmax + vmin)));
                }
                for (a, bb) in vs {
                    if val(u, a)?.square_distance(&val(u, bb)?) > tol2 {
                        is_vp = false;
                        break;
                    }
                }
            }
        }
        if !is_vp {
            if ymin < vmin && vmin < ymax {
                ymin = vmin;
            }
            if ymin < vmax && vmax < ymax {
                ymax = vmax;
            }
        }
    }
    let mut bs = BndBox2d::new();
    bs.update(xmin, ymin, xmax, ymax);
    b.add(&bs);
    Ok(())
}

/// BRepTools::UVBounds(F): (UMin, UMax, VMin, VMax).
pub fn uv_bounds(face: &Face) -> Result<(f64, f64, f64, f64)> {
    let mut f = face.clone();
    f.set_orientation(Orientation::Forward);
    let mut bx = BndBox2d::new();
    let mut ex = Explorer::find(f.as_shape(), ShapeEnum::Edge);
    while ex.more() {
        add_uv_bounds_edge(&f, &Edge::from_shape_unchecked(ex.current().clone()), &mut bx)?;
        ex.next();
    }
    if bx.is_void() {
        let (s, _) = bt::surface(&f);
        if let Some(s) = s {
            let (umin, umax, vmin, vmax) = s.bounds();
            bx.update(umin, vmin, umax, vmax);
        }
    }
    let mut b = BndBox2d::new();
    b.add(&bx);
    if b.is_void() {
        return Ok((0., 0., 0., 0.));
    }
    let (umin, vmin, umax, vmax) = b.get()?;
    Ok((umin, umax, vmin, vmax))
}

// ------------------------------------------------------------------------------------------- adaptors

/// The kind Adaptor3d_CurveOnSurface::EvalKPart gives a pcurve on a surface (no location applied).
enum OnSurf {
    Line(Lin),
    Circle(Circ),
    Other,
}

/// Adaptor3d_CurveOnSurface::EvalKPart, the cases GeomBndLib reads: on a plane a line or circle pcurve (other
/// pcurve kinds on planes are not ported), on a sphere, cylinder, cone or torus an iso-U or iso-V line pcurve.
fn eval_kpart(pc: &Geom2dAdaptorCurve, s: &GeomAdaptorSurface) -> Result<OnSurf> {
    let sty = s.get_type();
    let cty = pc.get_type();
    let reversed = |c: &mut Circ| -> Result<()> {
        let mut ax = *c.position();
        ax.set_direction(&ax.direction().reversed()).map_err(gp_err)?;
        c.set_position(ax);
        Ok(())
    };
    if sty == SurfaceType::Plane {
        let pl = s.plane().map_err(geom_err)?;
        return match cty {
            CurveType::Circle => {
                let c2 = pc.circle().map_err(geom_err)?;
                let a = c2.axis();
                let to3v = |v: &Dir2d| {
                    let mut vx = Vec3::from_dir(pl.x_axis().direction());
                    let mut vy = Vec3::from_dir(pl.y_axis().direction());
                    vx.multiply(v.x());
                    vy.multiply(v.y());
                    vx.added(&vy)
                };
                let p = elslib::value_pln(a.location().x(), a.location().y(), &pl);
                let vx = to3v(a.x_axis().direction());
                let vy = to3v(a.y_axis().direction());
                let ax2 = Ax2::new(p, Dir::from_vec(vx.crossed(&vy)).map_err(gp_err)?, Dir::from_vec(vx).map_err(gp_err)?).map_err(gp_err)?;
                Ok(OnSurf::Circle(Circ::new(ax2, c2.radius()).map_err(gp_err)?))
            }
            CurveType::Line => {
                let d = pc.d1(0.).map_err(geom_err)?;
                let sd = s.d1(d.p.x(), d.p.y()).map_err(geom_err)?;
                let mut v = Vec3::new(0., 0., 0.);
                v.set_linear_form_a2(d.d1.x(), &sd.d1u, d.d1.y(), &sd.d1v);
                Ok(OnSurf::Line(Lin::from_pnt_dir(sd.p, Dir::from_vec(v).map_err(gp_err)?)))
            }
            _ => Err(Error::Failure("BRepBndLib: non-line, non-circle pcurves on planes (Adaptor3d_CurveOnSurface) are not ported")),
        };
    }
    if cty != CurveType::Line {
        return Ok(OnSurf::Other);
    }
    let l2 = pc.line().map_err(geom_err)?;
    let d = *l2.direction();
    let p = *l2.location();
    if d.is_parallel(&Dir2d::DX, angular()) {
        // Iso V.
        let opp = d.is_opposite(&Dir2d::DX, angular());
        let (axis, mut c) = match sty {
            SurfaceType::Sphere => {
                let sph = s.sphere().map_err(geom_err)?;
                if ((p.y()).abs() - PI / 2.).abs() < p_confusion() {
                    return Ok(OnSurf::Other);
                }
                (*sph.position(), elslib::sphere_v_iso(sph.position(), sph.radius(), p.y()))
            }
            SurfaceType::Cylinder => {
                let cyl = s.cylinder().map_err(geom_err)?;
                (*cyl.position(), elslib::cylinder_v_iso(cyl.position(), cyl.radius(), p.y()))
            }
            SurfaceType::Cone => {
                let co = s.cone().map_err(geom_err)?;
                (*co.position(), elslib::cone_v_iso(co.position(), co.ref_radius(), co.semi_angle(), p.y()))
            }
            SurfaceType::Torus => {
                let to = s.torus().map_err(geom_err)?;
                (*to.position(), elslib::torus_v_iso(to.position(), to.major_radius(), to.minor_radius(), p.y()))
            }
            _ => return Ok(OnSurf::Other),
        };
        let drev = axis.x_direction().crossed(axis.y_direction()).map_err(gp_err)?;
        c.rotate(&Ax1::new(*axis.location(), drev), p.x());
        if opp {
            reversed(&mut c)?;
        }
        return Ok(OnSurf::Circle(c));
    }
    if d.is_parallel(&Dir2d::DY, angular()) {
        // Iso U.
        let opp = d.is_opposite(&Dir2d::DY, angular());
        match sty {
            SurfaceType::Sphere => {
                let sph = s.sphere().map_err(geom_err)?;
                let axis = *sph.position();
                let mut c = elslib::sphere_u_iso(&axis, sph.radius(), 0.);
                let drev = axis.x_direction().crossed(axis.direction()).map_err(gp_err)?;
                c.rotate(&Ax1::new(*axis.location(), drev), p.y());
                let drev = axis.x_direction().crossed(axis.y_direction()).map_err(gp_err)?;
                c.rotate(&Ax1::new(*axis.location(), drev), p.x());
                if opp {
                    reversed(&mut c)?;
                }
                Ok(OnSurf::Circle(c))
            }
            SurfaceType::Cylinder | SurfaceType::Cone => {
                let mut l = if sty == SurfaceType::Cylinder {
                    let cyl = s.cylinder().map_err(geom_err)?;
                    elslib::cylinder_u_iso(cyl.position(), cyl.radius(), p.x())
                } else {
                    let co = s.cone().map_err(geom_err)?;
                    elslib::cone_u_iso(co.position(), co.ref_radius(), co.semi_angle(), p.x())
                };
                let mut tr = Vec3::from_dir(l.direction());
                tr.multiply(p.y());
                l.translate(&tr);
                if opp {
                    l.reverse();
                }
                Ok(OnSurf::Line(l))
            }
            SurfaceType::Torus => {
                let to = s.torus().map_err(geom_err)?;
                let mut c = elslib::torus_u_iso(to.position(), to.major_radius(), to.minor_radius(), p.x());
                let ax = *c.axis();
                c.rotate(&ax, p.y());
                if opp {
                    reversed(&mut c)?;
                }
                Ok(OnSurf::Circle(c))
            }
            _ => Ok(OnSurf::Other),
        }
    } else {
        Ok(OnSurf::Other)
    }
}

/// GeomBndLib_OtherCurve::Box(U1, U2, Tol): FillBox with N = 33, enlarged by 1.5 times the largest deflection.
fn other_box(d0: impl Fn(f64) -> Result<Pnt>, u1: f64, u2: f64, tol: f64) -> Result<BndBox> {
    let n = 33;
    let mut b1 = BndBox::new();
    let mut p1 = d0(u1)?;
    b1.add_pnt(&p1);
    let mut p = u1;
    let mut dp = u2 - u1;
    let mut t = 0.0f64;
    if dp.abs() > p_confusion() {
        dp /= (2 * n) as f64;
        for _ in 1..=n {
            p += dp;
            let p2 = d0(p)?;
            b1.add_pnt(&p2);
            p += dp;
            let p3 = d0(p)?;
            b1.add_pnt(&p3);
            let pc = Pnt::new((p1.0.x + p3.0.x) / 2.0, (p1.0.y + p3.0.y) / 2.0, (p1.0.z + p3.0.z) / 2.0);
            t = mx(t, pc.distance(&p2));
            p1 = p3;
        }
    } else {
        b1.add_pnt(&d0(u1)?);
        b1.add_pnt(&d0(u2)?);
    }
    b1.enlarge(1.5 * t);
    let (x, y, z, xx, yy, zz) = b1.get()?;
    let mut b = BndBox::new();
    b.update(x, y, z, xx, yy, zz);
    b.enlarge(tol);
    Ok(b)
}

/// BndLib_Add3dCurve::Add(BRepAdaptor_Curve(E), Tol, B).
fn add_edge(e: &Edge, tol: f64, b: &mut BndBox) -> Result<()> {
    let (c, loc, pf, pl) = bt::curve(e);
    let Some(c) = c else { return add_edge_on_surface(e, tol, b) };
    let ga = GeomAdaptorCurve::with_bounds(&c, pf, pl).map_err(geom_err)?;
    let t: Trsf = *loc.transformation();
    let r = match ga.get_type() {
        CurveType::Line => gc::line_box(&ga.line().map_err(geom_err)?.transformed(&t), pf, pl, tol)?,
        CurveType::Circle => gc::circle_arc_box(&ga.circle().map_err(geom_err)?.transformed(&t), pf, pl, tol),
        CurveType::Ellipse => gc::ellipse_arc_box(&ga.ellipse().map_err(geom_err)?.transformed(&t), pf, pl, tol),
        CurveType::Hyperbola => gc::hyperbola_box(&ga.hyperbola().map_err(geom_err)?.transformed(&t), pf, pl, tol)?,
        CurveType::Parabola => gc::parabola_box(&ga.parabola().map_err(geom_err)?.transformed(&t), pf, pl, tol)?,
        CurveType::BezierCurve => {
            let mut bz = ga.bezier().map_err(geom_err)?.clone();
            if !loc.is_identity() {
                bz.transform(&t).map_err(geom_err)?;
            }
            gc::bezier_box(&bz, pf, pl, tol)?
        }
        CurveType::BSplineCurve => {
            let mut bs = ga.bspline().map_err(geom_err)?.clone();
            if !loc.is_identity() {
                bs.transform(&t).map_err(geom_err)?;
            }
            gc::bspline_box(&bs, pf, pl, tol)?
        }
        // BRepAdaptor_Curve is not a GeomAdaptor_Curve: GeomBndLib_Curve boxes its offset curves as OtherCurve.
        CurveType::OffsetCurve | CurveType::OtherCurve => other_box(
            |u| {
                let mut p = ga.d0(u).map_err(geom_err)?;
                p.transform(&t);
                Ok(p)
            },
            pf,
            pl,
            tol,
        )?,
    };
    b.add(&r);
    Ok(())
}

/// BndLib_Add3dCurve::Add(BRepAdaptor_Curve(E), Tol, B) for an edge with only pcurves: an
/// Adaptor3d_CurveOnSurface on the first pcurve representation and its surface (natural bounds).
fn add_edge_on_surface(e: &Edge, tol: f64, b: &mut BndBox) -> Result<()> {
    let (pc, s, loc, pf, pl) = bt::curve_on_surface_first(e);
    let (Some(pc), Some(s)) = (pc, s) else {
        return Err(Error::Failure("BRepAdaptor_Curve::No geometry"));
    };
    let hs = GeomAdaptorSurface::new(&s).map_err(geom_err)?;
    let hc = Geom2dAdaptorCurve::with_bounds(&pc, pf, pl).map_err(geom_err)?;
    let t: Trsf = *loc.transformation();
    let (u1, u2) = (hc.first_parameter(), hc.last_parameter());
    let r = match eval_kpart(&hc, &hs)? {
        OnSurf::Line(l) => gc::line_box(&l.transformed(&t), u1, u2, tol)?,
        OnSurf::Circle(c) => gc::circle_arc_box(&c.transformed(&t), u1, u2, tol),
        OnSurf::Other => other_box(
            |u| {
                let uv = hc.d0(u).map_err(geom_err)?;
                let mut p = hs.d0(uv.x(), uv.y()).map_err(geom_err)?;
                p.transform(&t);
                Ok(p)
            },
            u1,
            u2,
            tol,
        )?,
    };
    b.add(&r);
    Ok(())
}

/// BndLib_AddSurface::Add(BRepAdaptor_Surface(F, restriction), Tol, B).
fn add_face_surface(f: &Face, s: &Arc<Surface>, loc_t: &Trsf, tol: f64, b: &mut BndBox) -> Result<()> {
    let (umin, umax, vmin, vmax) = uv_bounds(f)?;
    let ga = GeomAdaptorSurface::with_bounds(s, umin, umax, vmin, vmax, 0., 0.).map_err(geom_err)?;
    let (u1, u2, v1, v2) = (ga.first_u_parameter(), ga.last_u_parameter(), ga.first_v_parameter(), ga.last_v_parameter());
    let r = match ga.get_type() {
        SurfaceType::Plane => gs::plane_box(&ga.plane().map_err(geom_err)?.transformed(loc_t), u1, u2, v1, v2, tol),
        SurfaceType::Cylinder => gs::cylinder_box(&ga.cylinder().map_err(geom_err)?.transformed(loc_t), u1, u2, v1, v2, tol)?,
        SurfaceType::Cone => gs::cone_box(&ga.cone().map_err(geom_err)?.transformed(loc_t), u1, u2, v1, v2, tol)?,
        SurfaceType::Sphere => gs::sphere_box(&ga.sphere().map_err(geom_err)?.transformed(loc_t), u1, u2, v1, v2, tol),
        SurfaceType::Torus => {
            let mut r = BndBox::new();
            bndlib::add_torus_range(&ga.torus().map_err(geom_err)?.transformed(loc_t), u1, u2, v1, v2, tol, &mut r)?;
            r
        }
        SurfaceType::BezierSurface => {
            let mut bz = ga.bezier().map_err(geom_err)?.clone();
            bz.transform(loc_t).map_err(geom_err)?;
            gs::bezier_surface_box(&bz, u1, u2, v1, v2, tol)?
        }
        SurfaceType::BSplineSurface => {
            let mut bs = ga.bspline().map_err(geom_err)?.clone();
            bs.transform(loc_t).map_err(geom_err)?;
            gs::bspline_surface_box(&bs, u1, u2, v1, v2, tol)?
        }
        SurfaceType::SurfaceOfExtrusion
        | SurfaceType::SurfaceOfRevolution
        | SurfaceType::OffsetSurface
        | SurfaceType::OtherSurface => {
            if loc_t.form() == occt_gp::TrsfForm::Identity {
                gs::surface_box(&ga, u1, u2, v1, v2, tol)?
            } else {
                let s_tr = Arc::new(s.transformed(loc_t).map_err(geom_err)?);
                let ga_tr =
                    GeomAdaptorSurface::with_bounds(&s_tr, u1, u2, v1, v2, 0., 0.).map_err(geom_err)?;
                gs::surface_box(&ga_tr, u1, u2, v1, v2, tol)?
            }
        }
    };
    b.add(&r);
    Ok(())
}

fn surface_type(s: &Arc<Surface>) -> Result<SurfaceType> {
    Ok(GeomAdaptorSurface::new(s).map_err(geom_err)?.get_type())
}

// ------------------------------------------------------------------------------------------- BRepBndLib

/// BRepBndLib::Add(S, B, useTriangulation): the shapes carry no triangulation, so `use_triangulation` changes
/// nothing (OCCT then falls back to the geometry, as here).
pub fn add(s: &Shape, b: &mut BndBox, _use_triangulation: bool) -> Result<()> {
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = Face::from_shape_unchecked(ex.current().clone());
        let (gs_opt, loc) = bt::surface(&f);
        if let Some(gsurf) = gs_opt {
            let t = *loc.transformation();
            let ftol = bt::tolerance_face(&f);
            if surface_type(&gsurf)? != SurfaceType::Plane {
                add_face_surface(&f, &gsurf, &t, ftol, b)?;
            } else {
                let mut ex2 = Explorer::find(f.as_shape(), ShapeEnum::Edge);
                if !ex2.more() {
                    add_face_surface(&f, &gsurf, &t, ftol, b)?;
                } else {
                    while ex2.more() {
                        let e = Edge::from_shape_unchecked(ex2.current().clone());
                        if bt::is_geometric_edge(&e) {
                            add_edge(&e, bt::tolerance_edge(&e), b)?;
                        }
                        ex2.next();
                    }
                    b.enlarge(ftol);
                }
            }
        }
        ex.next();
    }
    let mut ex = Explorer::new(s, ShapeEnum::Edge, ShapeEnum::Face);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        if bt::is_geometric_edge(&e) {
            add_edge(&e, bt::tolerance_edge(&e), b)?;
        }
        ex.next();
    }
    let mut ex = Explorer::new(s, ShapeEnum::Vertex, ShapeEnum::Edge);
    while ex.more() {
        let v = Vertex::from_shape_unchecked(ex.current().clone());
        b.add_pnt(&bt::pnt(&v));
        b.enlarge(bt::tolerance_vertex(&v));
        ex.next();
    }
    Ok(())
}

/// BRepBndLib::AddClose(S, B): the edges' curves without tolerance, and the free vertices.
pub fn add_close(s: &Shape, b: &mut BndBox) -> Result<()> {
    let mut ex = Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        if bt::is_geometric_edge(&e) {
            add_edge(&e, 0., b)?;
        }
        ex.next();
    }
    let mut ex = Explorer::new(s, ShapeEnum::Vertex, ShapeEnum::Edge);
    while ex.more() {
        b.add_pnt(&bt::pnt(&Vertex::from_shape_unchecked(ex.current().clone())));
        ex.next();
    }
    Ok(())
}

fn add_edge_optimal(e: &Edge, tol: f64, b: &mut BndBox) -> Result<()> {
    let (c_opt, loc, pf, pl) = bt::curve(e);
    let Some(c) = c_opt else {
        return add_edge_on_surface(e, tol, b);
    };
    let t: Trsf = *loc.transformation();
    let ga = GeomAdaptorCurve::with_bounds(&c, pf, pl).map_err(geom_err)?;
    let r = match ga.get_type() {
        CurveType::Line
        | CurveType::Circle
        | CurveType::Ellipse
        | CurveType::Hyperbola
        | CurveType::Parabola => {
            if loc.is_identity() {
                gc::curve_box_optimal(&ga, pf, pl, tol)?
            } else {
                let c_tr = Arc::new(c.transformed(&t).map_err(geom_err)?);
                let ga_tr = GeomAdaptorCurve::with_bounds(&c_tr, pf, pl).map_err(geom_err)?;
                gc::curve_box_optimal(&ga_tr, pf, pl, tol)?
            }
        }
        _ => return add_edge(e, tol, b),
    };
    b.add(&r);
    Ok(())
}

fn add_face_surface_optimal(
    f: &Face,
    s: &Arc<Surface>,
    loc_t: &Trsf,
    tol: f64,
    b: &mut BndBox,
) -> Result<()> {
    let (umin, umax, vmin, vmax) = uv_bounds(f)?;
    let r = if loc_t.form() == occt_gp::TrsfForm::Identity {
        let ga = GeomAdaptorSurface::with_bounds(s, umin, umax, vmin, vmax, 0., 0.)
            .map_err(geom_err)?;
        gs::surface_box_optimal(&ga, umin, umax, vmin, vmax, tol)?
    } else {
        let s_tr = Arc::new(s.transformed(loc_t).map_err(geom_err)?);
        let ga_tr = GeomAdaptorSurface::with_bounds(&s_tr, umin, umax, vmin, vmax, 0., 0.)
            .map_err(geom_err)?;
        gs::surface_box_optimal(&ga_tr, umin, umax, vmin, vmax, tol)?
    };
    b.add(&r);
    Ok(())
}

/// `BRepBndLib::AddOptimal(S, B, useTriangulation, useShapeTolerance)`: tight axis-aligned box
/// using `GeomBndLib` optimal surface and curve bounds.
pub fn add_optimal(
    s: &Shape,
    b: &mut BndBox,
    _use_triangulation: bool,
    use_shape_tolerance: bool,
) -> Result<()> {
    let mut ex = Explorer::find(s, ShapeEnum::Face);
    while ex.more() {
        let f = Face::from_shape_unchecked(ex.current().clone());
        let (gs_opt, loc) = bt::surface(&f);
        if let Some(gsurf) = gs_opt {
            let t = *loc.transformation();
            let ftol = if use_shape_tolerance {
                bt::tolerance_face(&f)
            } else {
                0.0
            };
            if surface_type(&gsurf)? != SurfaceType::Plane {
                add_face_surface_optimal(&f, &gsurf, &t, ftol, b)?;
            } else {
                let mut ex2 = Explorer::find(f.as_shape(), ShapeEnum::Edge);
                if !ex2.more() {
                    add_face_surface_optimal(&f, &gsurf, &t, ftol, b)?;
                } else {
                    while ex2.more() {
                        let e = Edge::from_shape_unchecked(ex2.current().clone());
                        if bt::is_geometric_edge(&e) {
                            let etol = if use_shape_tolerance {
                                bt::tolerance_edge(&e)
                            } else {
                                0.0
                            };
                            add_edge_optimal(&e, etol, b)?;
                        }
                        ex2.next();
                    }
                    if ftol > 0.0 {
                        b.enlarge(ftol);
                    }
                }
            }
        }
        ex.next();
    }
    let mut ex = Explorer::new(s, ShapeEnum::Edge, ShapeEnum::Face);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        if bt::is_geometric_edge(&e) {
            let etol = if use_shape_tolerance {
                bt::tolerance_edge(&e)
            } else {
                0.0
            };
            add_edge_optimal(&e, etol, b)?;
        }
        ex.next();
    }
    let mut ex = Explorer::new(s, ShapeEnum::Vertex, ShapeEnum::Edge);
    while ex.more() {
        let v = Vertex::from_shape_unchecked(ex.current().clone());
        b.add_pnt(&bt::pnt(&v));
        if use_shape_tolerance {
            b.enlarge(bt::tolerance_vertex(&v));
        }
        ex.next();
    }
    Ok(())
}
