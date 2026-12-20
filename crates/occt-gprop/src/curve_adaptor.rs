//! The BRepAdaptor_Curve that BRepGProp_Cinert integrates along (ModelingData/TKBRep/BRepAdaptor/BRepAdaptor_Curve.cxx
//! over GeomAdaptor_TransformedCurve): the edge's 3D curve as a GeomAdaptor_Curve on the edge's range, or, for an
//! edge without one (a degenerated edge), its first pcurve on its surface as an Adaptor3d_CurveOnSurface
//! (ModelingData/TKG3d/Adaptor3d/Adaptor3d_CurveOnSurface.cxx: Load, EvalKPart, NbIntervals, EvalD1), then moved by
//! the edge's location.
//!
//! The curve-on-surface subset: line, circle and generic evaluation (EvalKPart for line pcurves on elementary
//! surfaces), and the intervals of pcurves that are constant in the direction a surface is split in. Not ported
//! (`Error::NotImplemented`): circle pcurves on planes, the roots of a non-constant pcurve coordinate at a surface
//! knot (math_FunctionRoots), the trimmed first/last surfaces of EvalFirstLastSurf when a parameter falls within
//! PConfusion/10 of an end, offset and other surfaces.

use occt_geom::{CurveType as GCurveType, GeomAdaptorCurve, HSurface, Shape, Surface};
use occt_gp::gp2d::{DX2D, DY2D};
use occt_gp::{elclib, elslib, precision, Ax1, Ax3, Circ, Dir, Lin, Pnt, Trsf, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::topods::Edge;

use crate::adaptor::{Curve2dAdaptor, CurveType, SurfaceAdaptor, SurfaceType};
use crate::{Error, Result};

fn geom(e: occt_geom::Error) -> Error {
    Error::Geom(e)
}

/// The type a curve adaptor reports (GeomAbs_CurveType).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Line,
    Circle,
    Ellipse,
    Hyperbola,
    Parabola,
    BezierCurve,
    BSplineCurve,
    OffsetCurve,
    OtherCurve,
}

impl From<CurveType> for Kind {
    fn from(t: CurveType) -> Kind {
        match t {
            CurveType::Line => Kind::Line,
            CurveType::Circle => Kind::Circle,
            CurveType::Ellipse => Kind::Ellipse,
            CurveType::Hyperbola => Kind::Hyperbola,
            CurveType::Parabola => Kind::Parabola,
            CurveType::BezierCurve => Kind::BezierCurve,
            CurveType::BSplineCurve => Kind::BSplineCurve,
            CurveType::OffsetCurve => Kind::OffsetCurve,
            CurveType::OtherCurve => Kind::OtherCurve,
        }
    }
}

impl From<GCurveType> for Kind {
    fn from(t: GCurveType) -> Kind {
        match t {
            GCurveType::Line => Kind::Line,
            GCurveType::Circle => Kind::Circle,
            GCurveType::Ellipse => Kind::Ellipse,
            GCurveType::Hyperbola => Kind::Hyperbola,
            GCurveType::Parabola => Kind::Parabola,
            GCurveType::BezierCurve => Kind::BezierCurve,
            GCurveType::BSplineCurve => Kind::BSplineCurve,
            GCurveType::OffsetCurve => Kind::OffsetCurve,
            GCurveType::OtherCurve => Kind::OtherCurve,
        }
    }
}

/// Adaptor3d_CurveOnSurface (the subset described in the module doc).
struct CurveOnSurface {
    curve: Curve2dAdaptor,
    surface: SurfaceAdaptor,
    kind: Kind,
    lin: Option<Lin>,
    circ: Option<Circ>,
    /// EvalFirstLastSurf runs for B-spline, extrusion and revolution surfaces.
    first_last: bool,
}

/// The direction of a 3D axis system's U = 0 meridian plane normal (`XDirection ^ YDirection`).
fn x_cross(a: &Ax3, b: &Dir) -> Result<Dir> {
    a.x_direction().crossed(b).map_err(Error::Gp)
}

impl CurveOnSurface {
    fn new(curve: Curve2dAdaptor, s: &HSurface) -> Result<CurveOnSurface> {
        let (u1, u2, v1, v2) = occt_geom::GeomSurface::bounds(&**s);
        let surface = SurfaceAdaptor::new(s, u1, u2, v1, v2, Trsf::default())?;
        let st = surface.get_type();
        let first_last = matches!(
            st,
            SurfaceType::BSplineSurface
                | SurfaceType::SurfaceOfExtrusion
                | SurfaceType::SurfaceOfRevolution
        );
        if matches!(st, SurfaceType::OffsetSurface | SurfaceType::OtherSurface) {
            return Err(Error::NotImplemented(
                "Adaptor3d_CurveOnSurface on an offset or other surface",
            ));
        }
        let mut c = CurveOnSurface {
            curve,
            surface,
            kind: Kind::OtherCurve,
            lin: None,
            circ: None,
            first_last,
        };
        c.eval_k_part()?;
        Ok(c)
    }

    /// EvalKPart
    fn eval_k_part(&mut self) -> Result<()> {
        let st = self.surface.get_type();
        let ct = self.curve.get_type();
        let ang = precision::angular();
        if st == SurfaceType::Plane {
            self.kind = ct.into();
            if ct == CurveType::Circle {
                return Err(Error::NotImplemented(
                    "Adaptor3d_CurveOnSurface: circle pcurve on a plane",
                ));
            } else if ct == CurveType::Line {
                let (puv, duv) = self.curve.d1(0.)?;
                let (p, d1u, d1v) = self.surface.d1(puv.x(), puv.y())?;
                let v = linear_form(duv.x(), &d1u, duv.y(), &d1v);
                self.lin = Some(Lin::from_pnt_dir(p, Dir::from_vec(v).map_err(Error::Gp)?));
            }
            return Ok(());
        }
        if ct != CurveType::Line {
            return Ok(());
        }
        let l2 = *self.curve.line().expect("line");
        let d = *l2.direction();
        let p = *l2.location();
        if d.is_parallel(&DX2D, ang) {
            // Iso V.
            let reversed = d.is_opposite(&DX2D, ang);
            let circ = match st {
                SurfaceType::Sphere => {
                    if (p.y().abs() - std::f64::consts::PI / 2.).abs() >= precision::p_confusion() {
                        let sph = self.surface.sphere().expect("sphere");
                        let axis = *sph.position();
                        Some((elslib::sphere_v_iso(&axis, sph.radius(), p.y()), axis))
                    } else {
                        None
                    }
                }
                SurfaceType::Cylinder => {
                    let cyl = self.surface.cylinder().expect("cylinder");
                    let axis = *cyl.position();
                    Some((elslib::cylinder_v_iso(&axis, cyl.radius(), p.y()), axis))
                }
                SurfaceType::Cone => {
                    let cone = self.surface.cone().expect("cone");
                    let axis = *cone.position();
                    Some((
                        elslib::cone_v_iso(&axis, cone.ref_radius(), cone.semi_angle(), p.y()),
                        axis,
                    ))
                }
                SurfaceType::Torus => {
                    let t = self.surface.torus().expect("torus");
                    let axis = *t.position();
                    Some((
                        elslib::torus_v_iso(&axis, t.major_radius(), t.minor_radius(), p.y()),
                        axis,
                    ))
                }
                _ => None,
            };
            if let Some((mut circ, axis)) = circ {
                let drev = x_cross(&axis, axis.y_direction())?;
                circ.rotate(&Ax1::new(*axis.location(), drev), p.x());
                if reversed {
                    reverse_circ(&mut circ)?;
                }
                self.kind = Kind::Circle;
                self.circ = Some(circ);
            }
        } else if d.is_parallel(&DY2D, ang) {
            // Iso U.
            let reversed = d.is_opposite(&DY2D, ang);
            match st {
                SurfaceType::Sphere => {
                    let sph = self.surface.sphere().expect("sphere");
                    let axis = *sph.position();
                    let mut circ = elslib::sphere_u_iso(&axis, sph.radius(), 0.);
                    let drev = x_cross(&axis, axis.direction())?;
                    circ.rotate(&Ax1::new(*axis.location(), drev), p.y());
                    let drev = x_cross(&axis, axis.y_direction())?;
                    circ.rotate(&Ax1::new(*axis.location(), drev), p.x());
                    if reversed {
                        reverse_circ(&mut circ)?;
                    }
                    self.kind = Kind::Circle;
                    self.circ = Some(circ);
                }
                SurfaceType::Cylinder | SurfaceType::Cone => {
                    let mut lin = if st == SurfaceType::Cylinder {
                        let cyl = self.surface.cylinder().expect("cylinder");
                        elslib::cylinder_u_iso(cyl.position(), cyl.radius(), p.x())
                    } else {
                        let cone = self.surface.cone().expect("cone");
                        elslib::cone_u_iso(
                            cone.position(),
                            cone.ref_radius(),
                            cone.semi_angle(),
                            p.x(),
                        )
                    };
                    let mut tr = Vec3(lin.direction().xyz());
                    tr.multiply(p.y());
                    lin.translate(&tr);
                    if reversed {
                        lin.reverse();
                    }
                    self.kind = Kind::Line;
                    self.lin = Some(lin);
                }
                SurfaceType::Torus => {
                    let t = self.surface.torus().expect("torus");
                    let axis = *t.position();
                    let mut circ =
                        elslib::torus_u_iso(&axis, t.major_radius(), t.minor_radius(), p.x());
                    let a = *circ.axis();
                    circ.rotate(&a, p.y());
                    if reversed {
                        reverse_circ(&mut circ)?;
                    }
                    self.kind = Kind::Circle;
                    self.circ = Some(circ);
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// NbIntervals(CN) / Intervals(CN)
    fn intervals(&self) -> Result<Vec<f64>> {
        let (nu_split, nv_split) = match self.surface.get_type() {
            SurfaceType::SurfaceOfRevolution | SurfaceType::SurfaceOfExtrusion => {
                let basis = match &**self.surface.surface() {
                    Surface::Revolution(r) => {
                        let (_, _, v1, v2) =
                            occt_geom::GeomSurface::bounds(&**self.surface.surface());
                        GeomAdaptorCurve::with_bounds(r.basis_curve(), v1, v2).map_err(geom)?
                    }
                    Surface::LinearExtrusion(e) => {
                        let (u1, u2, _, _) =
                            occt_geom::GeomSurface::bounds(&**self.surface.surface());
                        GeomAdaptorCurve::with_bounds(e.basis_curve(), u1, u2).map_err(geom)?
                    }
                    _ => unreachable!(),
                };
                let nb = basis.nb_intervals(Shape::CN).map_err(geom)?;
                let ts = basis.intervals(Shape::CN).map_err(geom)?;
                if self.surface.get_type() == SurfaceType::SurfaceOfRevolution {
                    (None, if nb > 1 { Some(ts) } else { None })
                } else {
                    (if nb > 1 { Some(ts) } else { None }, None)
                }
            }
            SurfaceType::BSplineSurface | SurfaceType::BezierSurface => {
                return Err(Error::NotImplemented(
                    "Adaptor3d_CurveOnSurface::NbIntervals on a B-spline surface",
                ));
            }
            _ => (None, None),
        };
        let (t0, t1) = (self.curve.first_parameter(), self.curve.last_parameter());
        let mut ts = match self.curve.get_type() {
            CurveType::Line
            | CurveType::Circle
            | CurveType::Ellipse
            | CurveType::Hyperbola
            | CurveType::Parabola => {
                vec![t0, t1]
            }
            _ => {
                return Err(Error::NotImplemented(
                    "Adaptor3d_CurveOnSurface::NbIntervals of a free-form pcurve",
                ))
            }
        };
        // A surface knot only splits the curve where the pcurve's coordinate crosses it: for a line pcurve
        // constant in that coordinate there is no root (math_FunctionRoots finds none, or the function is all
        // null), so the intervals stay those of the curve.
        for (split, coord) in [(nu_split, 0), (nv_split, 1)] {
            if split.is_none() {
                continue;
            }
            let constant = match self.curve.line() {
                Some(l) => {
                    let d = l.direction();
                    if coord == 0 {
                        d.x() == 0.0
                    } else {
                        d.y() == 0.0
                    }
                }
                None => false,
            };
            if !constant {
                return Err(Error::NotImplemented(
                    "Adaptor3d_CurveOnSurface::NbIntervals: roots at surface knots",
                ));
            }
        }
        if ts.len() == 1 {
            let x = ts[0];
            ts.push(x);
        }
        Ok(ts)
    }

    /// EvalD1
    fn d1(&self, u: f64) -> Result<(Pnt, Vec3)> {
        let tol = precision::p_confusion() / 10.;
        if self.first_last
            && ((u - self.curve.first_parameter()).abs() < tol
                || (u - self.curve.last_parameter()).abs() < tol)
        {
            return Err(Error::NotImplemented(
                "Adaptor3d_CurveOnSurface: EvalFirstLastSurf surfaces",
            ));
        }
        match self.kind {
            Kind::Line if self.lin.is_some() => {
                Ok(elclib::d1_lin(u, self.lin.as_ref().expect("line")))
            }
            Kind::Circle if self.circ.is_some() => {
                Ok(elclib::d1_circ(u, self.circ.as_ref().expect("circle")))
            }
            _ => {
                let (puv, duv) = self.curve.d1(u)?;
                let (p, d1u, d1v) = self.surface.d1(puv.x(), puv.y())?;
                Ok((p, linear_form(duv.x(), &d1u, duv.y(), &d1v)))
            }
        }
    }
}

/// gp_Vec::SetLinearForm(A1, V1, A2, V2)
#[inline]
fn linear_form(a1: f64, v1: &Vec3, a2: f64, v2: &Vec3) -> Vec3 {
    Vec3::new(
        a1 * v1.x() + a2 * v2.x(),
        a1 * v1.y() + a2 * v2.y(),
        a1 * v1.z() + a2 * v2.z(),
    )
}

/// `Ax = Circ.Position(); Ax.SetDirection(Ax.Direction().Reversed()); Circ.SetPosition(Ax)`
fn reverse_circ(c: &mut Circ) -> Result<()> {
    let mut ax = *c.position();
    let d = ax.direction().reversed();
    ax.set_direction(&d).map_err(Error::Gp)?;
    c.set_position(ax);
    Ok(())
}

enum Repr {
    Curve(GeomAdaptorCurve),
    OnSurface(Box<CurveOnSurface>),
}

/// BRepAdaptor_Curve
pub struct EdgeCurve {
    repr: Repr,
    trsf: Trsf,
}

impl EdgeCurve {
    /// BRepAdaptor_Curve::Initialize(E): Standard_NullObject when the edge has neither a 3D curve nor a pcurve.
    pub fn new(e: &Edge) -> Result<EdgeCurve> {
        let (c, l, pf, pl) = bt::curve(e);
        if let Some(c) = c {
            let a = GeomAdaptorCurve::with_bounds(&c, pf, pl).map_err(geom)?;
            return Ok(EdgeCurve {
                repr: Repr::Curve(a),
                trsf: *l.transformation(),
            });
        }
        let (pc, s, l, pf, pl) = bt::curve_on_surface_first(e);
        match (pc, s) {
            (Some(pc), Some(s)) => {
                let hc = Curve2dAdaptor::new(&pc, pf, pl);
                let cs = CurveOnSurface::new(hc, &s)?;
                Ok(EdgeCurve {
                    repr: Repr::OnSurface(Box::new(cs)),
                    trsf: *l.transformation(),
                })
            }
            _ => Err(Error::NullObject("BRepAdaptor_Curve::No geometry")),
        }
    }

    pub fn first_parameter(&self) -> f64 {
        match &self.repr {
            Repr::Curve(c) => c.first_parameter(),
            Repr::OnSurface(c) => c.curve.first_parameter(),
        }
    }
    pub fn last_parameter(&self) -> f64 {
        match &self.repr {
            Repr::Curve(c) => c.last_parameter(),
            Repr::OnSurface(c) => c.curve.last_parameter(),
        }
    }
    pub fn get_type(&self) -> Kind {
        match &self.repr {
            Repr::Curve(c) => c.get_type().into(),
            Repr::OnSurface(c) => c.kind,
        }
    }
    /// NbPoles (Bezier and B-spline curves).
    pub fn nb_poles(&self) -> Result<i32> {
        match &self.repr {
            Repr::Curve(c) => c.nb_poles().map_err(geom),
            Repr::OnSurface(c) => match &**c.curve.curve() {
                occt_geom::geom2d::Curve2d::Bezier(b) => Ok(b.nb_poles()),
                occt_geom::geom2d::Curve2d::BSpline(b) => Ok(b.nb_poles()),
                _ => Err(Error::NotImplemented("NbPoles of a pcurve")),
            },
        }
    }
    /// Intervals(T, GeomAbs_CN): the NbIntervals(CN) + 1 bounds.
    pub fn intervals_cn(&self) -> Result<Vec<f64>> {
        match &self.repr {
            Repr::Curve(c) => c.intervals(Shape::CN).map_err(geom),
            Repr::OnSurface(c) => c.intervals(),
        }
    }
    /// NbIntervals(GeomAbs_CN)
    pub fn nb_intervals_cn(&self) -> Result<i32> {
        match &self.repr {
            Repr::Curve(c) => c.nb_intervals(Shape::CN).map_err(geom),
            Repr::OnSurface(c) => Ok(c.intervals()?.len() as i32 - 1),
        }
    }
    /// D1(U, P, V): GeomAdaptor_TransformedCurve::EvalD1.
    #[inline]
    pub fn d1(&self, u: f64) -> Result<(Pnt, Vec3)> {
        let (mut p, mut v) = match &self.repr {
            Repr::Curve(c) => {
                let r = c.d1(u).map_err(geom)?;
                (r.p, r.d1)
            }
            Repr::OnSurface(c) => c.d1(u)?,
        };
        p.transform(&self.trsf);
        v.transform(&self.trsf);
        Ok((p, v))
    }
}
