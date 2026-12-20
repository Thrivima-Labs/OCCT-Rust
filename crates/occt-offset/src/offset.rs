//! Port of `BRepOffset_Offset.hxx` / `BRepOffset_Offset.lxx` / `BRepOffset_Offset.cxx`.
//!
//! Computes elementary offset faces from:
//! 1. a face (`Offset::from_face`),
//! 2. an edge between two adjacent edges (`Offset::from_edge`),
//! 3. a vertex with incident edges (`Offset::from_vertex`).
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashMap;
use std::sync::Arc;

use occt_bop::ShapeKey;
use occt_brepbuilder::{MakeEdge, MakeFace};
use occt_brepbuilder2::brep_lib::curves::build_curve3d;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, Line2d};
use occt_geom::{
    Circle, ConicalSurface, Curve, CylindricalSurface, GeomCurve, GeomSurface, HCurve, HSurface,
    Line, SphericalSurface, Surface, TrimmedCurve,
};
use occt_gp::{precision, Ax2, Ax3, Dir, Dir2d, Pnt, Pnt2d, Vec3};
use occt_topo::brep::{tool as bt, Continuity};
use occt_topo::{top_exp, Builder, Edge, Explorer, Face, Location, Orientation, Shape, ShapeEnum, Vertex, Wire};

use crate::brep_offset;
use crate::enums::{JoinType, OffsetStatus};
use crate::error::Result;
use crate::shape_maps::{oriented_clone, reversed_clone};

/// Port of `BRepOffset_Offset`.
#[derive(Clone)]
pub struct Offset {
    my_shape: Shape,
    my_status: OffsetStatus,
    my_face: Face,
    my_map: HashMap<ShapeKey, Shape>,
}

impl Default for Offset {
    fn default() -> Self {
        Self {
            my_shape: Shape::default(),
            my_status: OffsetStatus::Unknown,
            my_face: Face::default(),
            my_map: HashMap::new(),
        }
    }
}

impl Offset {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_face(
        face: &Face,
        offset: f64,
        offset_outside: bool,
        join_type: JoinType,
    ) -> Result<Self> {
        let mut o = Self::new();
        o.init_face(face, offset, offset_outside, join_type)?;
        Ok(o)
    }

    pub fn from_face_with_created(
        face: &Face,
        offset: f64,
        created: &HashMap<ShapeKey, Shape>,
        offset_outside: bool,
        join_type: JoinType,
    ) -> Result<Self> {
        let mut o = Self::new();
        o.init_face_with_created(face, offset, created, offset_outside, join_type)?;
        Ok(o)
    }

    pub fn from_edge_free(edge: &Edge, offset: f64) -> Result<Self> {
        let mut o = Self::new();
        o.init_edge_free(edge, offset)?;
        Ok(o)
    }

    pub fn from_edge(
        path: &Edge,
        edge1: &Edge,
        edge2: &Edge,
        offset: f64,
    ) -> Result<Self> {
        let mut o = Self::new();
        o.init_edge(path, edge1, edge2, offset)?;
        Ok(o)
    }

    pub fn from_vertex(vertex: &Vertex, l_edge: &[Shape], offset: f64) -> Result<Self> {
        let mut o = Self::new();
        o.init_vertex(vertex, l_edge, offset)?;
        Ok(o)
    }

    pub fn init_face(
        &mut self,
        face: &Face,
        offset: f64,
        offset_outside: bool,
        join_type: JoinType,
    ) -> Result<()> {
        let empty = HashMap::new();
        self.init_face_with_created(face, offset, &empty, offset_outside, join_type)
    }

    pub fn init_face_with_created(
        &mut self,
        face: &Face,
        offset: f64,
        created: &HashMap<ShapeKey, Shape>,
        offset_outside: bool,
        _join_type: JoinType,
    ) -> Result<()> {
        self.my_map.clear();
        self.my_shape = face.as_shape().clone();
        self.my_status = OffsetStatus::Good;

        let (Some(surf), loc) = bt::surface(face) else {
            self.my_status = OffsetStatus::Unknown;
            return Ok(());
        };
        let mult = if face.orientation() == Orientation::Reversed {
            -1.0
        } else {
            1.0
        };
        let signed_off = mult * offset;
        let (off_surf, status) = brep_offset::surface(&surf, signed_off, false)?;
        self.my_status = status;

        if matches!(status, OffsetStatus::Degenerated) {
            return Ok(());
        }

        let bb = Builder;
        let face_tol = bt::tolerance_face(face);
        let new_face = bb.make_face_loc(Some(Arc::clone(&off_surf)), &loc, face_tol);

        // Rebuild wires with shared/offset edges mapped to the new offset surface.
        let mut wire_exp = Explorer::find(face.as_shape(), ShapeEnum::Wire);
        while wire_exp.more() {
            if let Ok(wire) = Wire::try_from(wire_exp.current().clone()) {
                let new_wire = bb.make_wire();
                let mut edge_exp = Explorer::find(wire.as_shape(), ShapeEnum::Edge);
                while edge_exp.more() {
                    if let Ok(edge) = Edge::try_from(edge_exp.current().clone()) {
                        let ek = ShapeKey(edge.as_shape().clone());
                        let new_edge = if let Some(existing) = created.get(&ek) {
                            if let Ok(ee) = Edge::try_from(oriented_clone(existing, edge.orientation())) {
                                ee
                            } else {
                                make_offset_edge(&edge, face, &off_surf, &loc)?
                            }
                        } else if let Some(existing) = self.my_map.get(&ek) {
                            if let Ok(ee) = Edge::try_from(oriented_clone(existing, edge.orientation())) {
                                ee
                            } else {
                                make_offset_edge(&edge, face, &off_surf, &loc)?
                            }
                        } else {
                            let ee = make_offset_edge(&edge, face, &off_surf, &loc)?;
                            self.my_map.insert(ek, oriented_clone(ee.as_shape(), Orientation::Forward));
                            ee
                        };
                        let _ = bb.add(new_wire.as_shape(), new_edge.as_shape());
                    }
                    edge_exp.next();
                }
                let _ = bb.add(new_face.as_shape(), new_wire.as_shape());
            }
            wire_exp.next();
        }

        let mut nf = new_face;
        if face.orientation() == Orientation::Reversed && offset_outside {
            nf = Face::try_from(reversed_clone(nf.as_shape())).unwrap_or(nf);
        }
        self.my_face = nf;
        Ok(())
    }

    /// Pipe face on a free edge (cylinder of radius `|offset|`).
    pub fn init_edge_free(&mut self, edge: &Edge, offset: f64) -> Result<()> {
        self.my_map.clear();
        self.my_shape = edge.as_shape().clone();
        self.my_status = OffsetStatus::Good;

        let (Some(c3d), _l, f, l) = bt::curve(edge) else {
            self.my_status = OffsetStatus::Unknown;
            return Ok(());
        };
        if let Curve::Line(lin) = c3d.as_ref() {
            let p0 = lin.value(f)?;
            let dir = *lin.position().direction();
            let ax3 = Ax3::from_ax2(&Ax2::from_pnt_dir(p0, dir));
            let cyl = CylindricalSurface::new(ax3, offset.abs())?;
            let surf: HSurface = Arc::new(Surface::Cylinder(cyl));
            let mf = MakeFace::surface_bounds(&surf, 0.0, 2.0 * std::f64::consts::PI, 0.0, l - f, precision::confusion())?;
            self.my_face = mf.face_result()?.clone();
        } else {
            self.my_status = OffsetStatus::Unknown;
        }
        Ok(())
    }

    /// Rolling-ball pipe face along `path` between offset edges `edge1` and `edge2`.
    pub fn init_edge(&mut self, path: &Edge, edge1: &Edge, edge2: &Edge, offset: f64) -> Result<()> {
        self.my_map.clear();
        self.my_shape = path.as_shape().clone();
        self.my_status = OffsetStatus::Good;

        let (Some(cp), _, fp, lp) = bt::curve(path) else {
            self.my_status = OffsetStatus::Unknown;
            return Ok(());
        };
        let (Some(c1), _, f1, _) = bt::curve(edge1) else {
            self.my_status = OffsetStatus::Unknown;
            return Ok(());
        };
        let (Some(c2), _, f2, _) = bt::curve(edge2) else {
            self.my_status = OffsetStatus::Unknown;
            return Ok(());
        };

        let p_mid = cp.value(0.5 * (fp + lp))?;
        let p1 = c1.value(f1)?;
        let p2 = c2.value(f2)?;
        let v1 = Vec3::from_points(&p_mid, &p1);
        let v2 = Vec3::from_points(&p_mid, &p2);
        let r = offset.abs();

        if let Curve::Line(lin) = cp.as_ref() {
            let dir = *lin.position().direction();
            let d1 = Dir::from_vec(v1)?;
            let ax3 = Ax3::new(lin.value(fp)?, dir, d1)?;
            let cyl = CylindricalSurface::new(ax3, r)?;
            let surf: HSurface = Arc::new(Surface::Cylinder(cyl));
            let mut ang = v1.angle(&v2).unwrap_or(std::f64::consts::FRAC_PI_2);
            if v1.crossed(&v2).dot(&Vec3::from_dir(&dir)) < 0.0 {
                ang = 2.0 * std::f64::consts::PI - ang;
            }
            let mf = MakeFace::surface_bounds(&surf, 0.0, ang, 0.0, lp - fp, precision::confusion())?;
            self.my_face = mf.face_result()?.clone();
            return Ok(());
        }

        if let Curve::Circle(circ) = cp.as_ref() {
            // Toroidal blend surface along a circular edge.
            let ax3 = Ax3::from_ax2(circ.position());
            let major = circ.radius();
            let torus = occt_geom::ToroidalSurface::new(ax3, major, r)?;
            let surf: HSurface = Arc::new(Surface::Torus(torus));
            let mf = MakeFace::surface_bounds(&surf, fp, lp, 0.0, 2.0 * std::f64::consts::PI, precision::confusion())?;
            self.my_face = mf.face_result()?.clone();
            return Ok(());
        }

        self.my_status = OffsetStatus::Unknown;
        Ok(())
    }

    /// Spherical vertex-join face centered at `vertex` with radius `|offset|`.
    pub fn init_vertex(&mut self, vertex: &Vertex, _l_edge: &[Shape], offset: f64) -> Result<()> {
        self.my_map.clear();
        self.my_shape = vertex.as_shape().clone();
        self.my_status = OffsetStatus::Good;

        let p = bt::pnt(vertex);
        let ax3 = Ax3::new(p, Dir::DZ, Dir::DX)?;
        let sph = SphericalSurface::new(ax3, offset.abs())?;
        let surf: HSurface = Arc::new(Surface::Sphere(sph));
        let mf = MakeFace::surface_bounds(
            &surf,
            0.0,
            2.0 * std::f64::consts::PI,
            -std::f64::consts::FRAC_PI_2,
            std::f64::consts::FRAC_PI_2,
            precision::confusion(),
        )?;
        self.my_face = mf.face_result()?.clone();
        Ok(())
    }

    #[inline]
    pub fn initial_shape(&self) -> &Shape {
        &self.my_shape
    }

    #[inline]
    pub fn face(&self) -> &Face {
        &self.my_face
    }

    pub fn generated(&self, shape: &Shape) -> Option<&Shape> {
        self.my_map.get(&ShapeKey(shape.clone()))
    }

    #[inline]
    pub fn status(&self) -> OffsetStatus {
        self.my_status
    }
}

/// Build an offset copy of `edge` using its pcurve on `face` mapped onto `off_surf`.
fn make_offset_edge(
    edge: &Edge,
    face: &Face,
    off_surf: &HSurface,
    loc: &Location,
) -> Result<Edge> {
    let bb = Builder;
    let (Some(c2d), f, l, _) = bt::curve_on_surface(edge, face) else {
        return Ok(edge.clone());
    };
    let tol = bt::tolerance_edge(edge);
    let c3d = compute_iso_curve3d(&c2d, off_surf, f, l);
    let new_edge = if let Some(c) = c3d {
        let e = bb.make_edge_loc(Some(c), loc, tol);
        let _ = bb.range(&e, f, l, false);
        let _ = bb.update_edge_pcurve(&e, Some(Arc::clone(&c2d)), Some(off_surf), loc, tol);
        e
    } else {
        let me = MakeEdge::pcurve_params(&c2d, off_surf, f, l)?;
        let e = me.edge()?.clone();
        let _ = build_curve3d(&e, tol, Continuity::C1, 14, 16);
        e
    };

    if bt::degenerated(edge) {
        let _ = bb.degenerated(&new_edge, true);
    }

    // Add offset vertices matching endpoints.
    let (v1, v2) = top_exp::vertices(edge, false);
    if !v1.is_null() {
        let p1 = c2d.value(f).and_then(|uv| off_surf.value(uv.x(), uv.y())).unwrap_or_else(|_| bt::pnt(&v1));
        let nv1 = bb.make_vertex(&p1, bt::tolerance_vertex(&v1));
        let _ = bb.add(new_edge.as_shape(), &oriented_clone(nv1.as_shape(), Orientation::Forward));
    }
    if !v2.is_null() {
        let p2 = c2d.value(l).and_then(|uv| off_surf.value(uv.x(), uv.y())).unwrap_or_else(|_| bt::pnt(&v2));
        let nv2 = bb.make_vertex(&p2, bt::tolerance_vertex(&v2));
        let _ = bb.add(new_edge.as_shape(), &oriented_clone(nv2.as_shape(), Orientation::Reversed));
    }
    Ok(Edge::try_from(oriented_clone(new_edge.as_shape(), edge.orientation()))?)
}

/// Fast path for iso-lines on analytic surfaces (matches `ComputeCurve3d` in `BRepOffset_Offset.cxx`).
fn compute_iso_curve3d(
    c2d: &Arc<Curve2d>,
    surf: &HSurface,
    f: f64,
    l: f64,
) -> Option<HCurve> {
    let line2d = match c2d.as_ref() {
        Curve2d::Line(l2) => l2,
        Curve2d::Trimmed(tc) => match tc.basis_curve().as_ref() {
            Curve2d::Line(l2) => l2,
            _ => return None,
        },
        _ => return None,
    };
    let d = *line2d.direction();
    let p = *line2d.location();
    let ang_tol = precision::angular();
    let is_iso_v = d.is_parallel(&Dir2d::DX, ang_tol);
    let is_iso_u = d.is_parallel(&Dir2d::DY, ang_tol);

    match surf.as_ref() {
        Surface::Plane(pl) => {
            let p1 = line2d.value(f).ok()?;
            let p2 = line2d.value(l).ok()?;
            let q1 = pl.value(p1.x(), p1.y()).ok()?;
            let q2 = pl.value(p2.x(), p2.y()).ok()?;
            let v = Vec3::from_points(&q1, &q2);
            let dir = Dir::from_vec(v).ok()?;
            let lin = Arc::new(Curve::Line(Line::from_pnt_dir(q1, dir)));
            let _ = TrimmedCurve::with_defaults(Arc::clone(&lin), f, l);
            Some(lin)
        }
        Surface::Cylinder(cyl) => {
            if is_iso_v {
                let circ = occt_gp::elslib::cylinder_v_iso(cyl.position(), cyl.radius(), p.y());
                let mut c = Circle::from_circ(&circ);
                if d.is_opposite(&Dir2d::DX, ang_tol) {
                    c.reverse();
                }
                Some(Arc::new(Curve::Circle(c)))
            } else if is_iso_u {
                let mut lin = occt_gp::elslib::cylinder_u_iso(cyl.position(), cyl.radius(), p.x());
                let tr = Vec3::from_dir(lin.direction()).multiplied(p.y());
                lin.translate(&tr);
                let mut lc = Line::from_lin(&lin);
                if d.is_opposite(&Dir2d::DY, ang_tol) {
                    lc.reverse();
                }
                Some(Arc::new(Curve::Line(lc)))
            } else {
                None
            }
        }
        Surface::Cone(cone) => {
            if is_iso_v {
                let circ = occt_gp::elslib::cone_v_iso(cone.position(), cone.ref_radius(), cone.semi_angle(), p.y());
                let mut c = Circle::from_circ(&circ);
                if d.is_opposite(&Dir2d::DX, ang_tol) {
                    c.reverse();
                }
                Some(Arc::new(Curve::Circle(c)))
            } else if is_iso_u {
                let mut lin = occt_gp::elslib::cone_u_iso(cone.position(), cone.ref_radius(), cone.semi_angle(), p.x());
                let tr = Vec3::from_dir(lin.direction()).multiplied(p.y());
                lin.translate(&tr);
                let mut lc = Line::from_lin(&lin);
                if d.is_opposite(&Dir2d::DY, ang_tol) {
                    lc.reverse();
                }
                Some(Arc::new(Curve::Line(lc)))
            } else {
                None
            }
        }
        Surface::Sphere(sph) => {
            if is_iso_v {
                if (p.y().abs() - std::f64::consts::FRAC_PI_2).abs() < precision::p_confusion() {
                    return None;
                }
                let circ = occt_gp::elslib::sphere_v_iso(sph.position(), sph.radius(), p.y());
                let mut c = Circle::from_circ(&circ);
                if d.is_opposite(&Dir2d::DX, ang_tol) {
                    c.reverse();
                }
                Some(Arc::new(Curve::Circle(c)))
            } else {
                None
            }
        }
        Surface::Torus(tor) => {
            if is_iso_v {
                let circ = occt_gp::elslib::torus_v_iso(tor.position(), tor.major_radius(), tor.minor_radius(), p.y());
                let mut c = Circle::from_circ(&circ);
                if d.is_opposite(&Dir2d::DX, ang_tol) {
                    c.reverse();
                }
                Some(Arc::new(Curve::Circle(c)))
            } else if is_iso_u {
                let circ = occt_gp::elslib::torus_u_iso(tor.position(), tor.major_radius(), tor.minor_radius(), p.x());
                let mut c = Circle::from_circ(&circ);
                if d.is_opposite(&Dir2d::DY, ang_tol) {
                    c.reverse();
                }
                Some(Arc::new(Curve::Circle(c)))
            } else {
                None
            }
        }
        _ => None,
    }
}

#[allow(dead_code)]
fn _keep_types_used(_: (&ConicalSurface, &Line2d, &Pnt, &Pnt2d)) {}
