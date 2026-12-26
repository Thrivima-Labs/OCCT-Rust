//! BRepPrim_OneAxis, BRepPrim_Revolution, BRepPrim_Cylinder, BRepPrim_Cone, BRepPrim_Sphere, BRepPrim_Torus
//! (TKPrim/BRepPrim/*.cxx): a solid of revolution of a meridian around the Z axis of a frame, limited in the
//! meridian's parameter (VMin, VMax) and in angle (0, Angle).
//!
//! OCCT's virtual methods (MakeEmptyLateralFace, MakeEmptyMeridianEdge, MeridianValue, SetMeridianPCurve) are the
//! same for every kind except the lateral surface, so the kind is an enum ([`Kind`]) and the meridian (its 3D curve
//! and its 2D curve in the (X, Z) plane of the frame) is data, as in BRepPrim_Revolution.
//!
//! Sub-shapes are built lazily and cached in OCCT's arrays (indices VAXISTOP.., EAXIS.., WLATERAL.., FLATERAL..),
//! so the build order, and the sharing it decides on closed meridians, poles and full turns, is OCCT's.

use crate::builder::PrimBuilder;
use crate::error::{Error, Result};
use occt_geom::geom2d::{Circle2d, Curve2d, GeomCurve2d, HCurve2d, Line2d};
use occt_geom::{
    Circle, ConicalSurface, Curve, CylindricalSurface, GeomCurve, HCurve, Line, SphericalSurface, Surface,
    SurfaceOfRevolution, ToroidalSurface,
};
use occt_gp::{
    precision, sin_cos, Ax1, Ax2, Ax2d, Ax3, Circ, Circ2d, Dir2d, Lin, Lin2d, Pln, Pnt, Pnt2d, Trsf, Vec3, D,
};
use occt_topo::{Edge, Face, Shell, Vertex, Wire};
use std::f64::consts::PI;
use std::sync::Arc;

const CONFUSION: f64 = precision::confusion();
/// BRepPrim_OneAxis.cxx THE_PCURVE_OFFSET_FACTOR
const PCURVE_OFFSET_FACTOR: f64 = 10.0;

const VAXISTOP: usize = 0;
const VAXISBOT: usize = 1;
const VTOPSTART: usize = 2;
const VTOPEND: usize = 3;
const VBOTSTART: usize = 4;
const VBOTEND: usize = 5;
const NBVERTICES: usize = 6;

const EAXIS: usize = 0;
const ESTART: usize = 1;
const EEND: usize = 2;
const ETOPSTART: usize = 3;
const ETOPEND: usize = 4;
const EBOTSTART: usize = 5;
const EBOTEND: usize = 6;
const ETOP: usize = 7;
const EBOTTOM: usize = 8;
const NBEDGES: usize = 9;

const WLATERAL: usize = 0;
const WLATERALSTART: usize = WLATERAL;
const WLATERALEND: usize = 1;
const WTOP: usize = 2;
const WBOTTOM: usize = 3;
const WSTART: usize = 5;
const WAXISSTART: usize = 6;
const WEND: usize = 7;
const WAXISEND: usize = 8;
const NBWIRES: usize = 9;

const FLATERAL: usize = 0;
const FTOP: usize = 1;
const FBOTTOM: usize = 2;
const FSTART: usize = 3;
const FEND: usize = 4;
const NBFACES: usize = 5;

/// The kind of lateral surface (the one virtual method that differs per BRepPrim class).
#[derive(Clone, Debug)]
pub enum Kind {
    /// BRepPrim_Revolution: a Geom_SurfaceOfRevolution of the meridian.
    Revolution,
    /// BRepPrim_Cylinder
    Cylinder { radius: f64 },
    /// BRepPrim_Cone
    Cone { half_angle: f64, radius: f64 },
    /// BRepPrim_Sphere
    Sphere { radius: f64 },
    /// BRepPrim_Torus
    Torus { major: f64, minor: f64 },
}

/// BRepPrim_OneAxis with BRepPrim_Revolution's meridian.
#[derive(Clone, Debug)]
pub struct OneAxis {
    builder: PrimBuilder,
    axes: Ax2,
    angle: f64,
    vmin: f64,
    vmax: f64,
    meridian_offset: f64,
    kind: Kind,
    meridian: Option<HCurve>,
    pmeridian: Option<HCurve2d>,
    shell: Shell,
    shell_built: bool,
    vertices: [Vertex; NBVERTICES],
    vertices_built: [bool; NBVERTICES],
    edges: [Edge; NBEDGES],
    edges_built: [bool; NBEDGES],
    wires: [Wire; NBWIRES],
    wires_built: [bool; NBWIRES],
    faces: [Face; NBFACES],
    faces_built: [bool; NBFACES],
}

fn xoy() -> Ax2 {
    Ax2::from_d(D::Z)
}
fn frame_at(p: Pnt) -> Ax2 {
    Ax2::from_pnt_d_d(p, D::Z, D::X)
}

impl OneAxis {
    /// BRepPrim_OneAxis(B, A, VMin, VMax): angle 2PI, no meridian offset.
    fn base(axes: Ax2, vmin: f64, vmax: f64, kind: Kind) -> OneAxis {
        OneAxis {
            builder: PrimBuilder::default(),
            axes,
            angle: 2. * PI,
            vmin,
            vmax,
            meridian_offset: 0.,
            kind,
            meridian: None,
            pmeridian: None,
            shell: Shell::default(),
            shell_built: false,
            vertices: Default::default(),
            vertices_built: [false; NBVERTICES],
            edges: Default::default(),
            edges_built: [false; NBEDGES],
            wires: Default::default(),
            wires_built: [false; NBWIRES],
            faces: Default::default(),
            faces_built: [false; NBFACES],
        }
    }

    /// BRepPrim_Revolution(A, VMin, VMax, M, PM): `m` is the meridian in 3D, `pm` its curve in the (X, Z) plane of
    /// the frame (u = distance to the axis, v = height).
    pub fn revolution(axes: Ax2, vmin: f64, vmax: f64, m: HCurve, pm: HCurve2d) -> OneAxis {
        let mut o = Self::base(axes, vmin, vmax, Kind::Revolution);
        o.meridian = Some(m);
        o.pmeridian = Some(pm);
        o
    }

    // ---- BRepPrim_Cylinder

    /// BRepPrim_Cylinder(Position, Radius, Height)
    pub fn cylinder(position: Ax2, radius: f64, height: f64) -> OneAxis {
        let mut o = Self::base(position, 0., height, Kind::Cylinder { radius });
        o.set_meridian_cylinder(radius);
        o
    }
    /// BRepPrim_Cylinder(Radius): infinite, on gp::XOY().
    pub fn cylinder_infinite(radius: f64) -> OneAxis {
        Self::cylinder_infinite_at(xoy(), radius)
    }
    /// BRepPrim_Cylinder(Axes, Radius): infinite.
    pub fn cylinder_infinite_at(axes: Ax2, radius: f64) -> OneAxis {
        let mut o = Self::base(axes, precision::REAL_FIRST, precision::REAL_LAST, Kind::Cylinder { radius });
        o.set_meridian_cylinder(radius);
        o
    }
    /// BRepPrim_Cylinder(R, H): on gp::XOY().
    pub fn cylinder_rh(r: f64, h: f64) -> OneAxis {
        Self::cylinder(xoy(), r, h)
    }
    /// BRepPrim_Cylinder(Center, R, H)
    pub fn cylinder_at(center: Pnt, r: f64, h: f64) -> OneAxis {
        Self::cylinder(frame_at(center), r, h)
    }
    fn set_meridian_cylinder(&mut self, radius: f64) {
        let v = Vec3::from_dir(self.axes.x_direction()) * radius;
        let a = self.axes.axis().translated(&v);
        let l = Curve::Line(Line::new(a));
        let l2d = Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(radius, 0.), Dir2d::DY));
        self.meridian = Some(Arc::new(l));
        self.pmeridian = Some(Arc::new(l2d));
    }

    // ---- BRepPrim_Cone

    /// BRepPrim_Cone(Angle, Position, Height, Radius)
    pub fn cone_angle_height(angle: f64, position: Ax2, height: f64, radius: f64) -> Result<OneAxis> {
        let mut o = Self::base(position, 0., 0., Kind::Cone { half_angle: angle, radius });
        if height < CONFUSION {
            return Err(Error::Domain("cone with null height"));
        }
        if angle * height < CONFUSION {
            return Err(Error::Domain("cone with null angle"));
        }
        if (PI / 2. - angle) * height < CONFUSION {
            return Err(Error::Domain("cone with angle > PI/2"));
        }
        o.vmax = height / std::hint::black_box(angle).cos();
        o.vmin = 0.;
        o.set_meridian_cone();
        Ok(o)
    }
    /// BRepPrim_Cone(Angle, Axes): infinite, apex at the origin of the frame.
    pub fn cone_infinite(angle: f64, axes: Ax2) -> Result<OneAxis> {
        let mut o = Self::base(axes, 0., precision::REAL_LAST, Kind::Cone { half_angle: angle, radius: 0. });
        if !(0. ..=PI / 2.).contains(&angle) {
            return Err(Error::Domain("cone with angle <0 or > PI/2"));
        }
        o.vmin = 0.;
        o.set_meridian_cone();
        Ok(o)
    }
    /// BRepPrim_Cone(Axes, R1, R2, H)
    pub fn cone(axes: Ax2, r1: f64, r2: f64, h: f64) -> Result<OneAxis> {
        let mut o = Self::base(axes, 0., 0., Kind::Cone { half_angle: 0., radius: 0. });
        o.set_cone_parameters(r1, r2, h)?;
        o.set_meridian_cone();
        Ok(o)
    }
    /// BRepPrim_Cone(R1, R2, H): on gp::XOY().
    pub fn cone_r1r2h(r1: f64, r2: f64, h: f64) -> Result<OneAxis> {
        Self::cone(xoy(), r1, r2, h)
    }
    /// BRepPrim_Cone(Center, R1, R2, H)
    pub fn cone_at(center: Pnt, r1: f64, r2: f64, h: f64) -> Result<OneAxis> {
        Self::cone(frame_at(center), r1, r2, h)
    }
    fn set_cone_parameters(&mut self, r1: f64, r2: f64, h: f64) -> Result<()> {
        if (r1 != 0. && r1 < CONFUSION) || (r2 != 0. && r2 < CONFUSION) {
            return Err(Error::Domain("cone with negative or too small radius"));
        }
        if (r1 - r2).abs() < CONFUSION {
            return Err(Error::Domain("cone with two identic radii"));
        }
        if h < CONFUSION {
            return Err(Error::Domain("cone with negative or null height"));
        }
        let half_angle = ((r2 - r1) / h).atan();
        self.kind = Kind::Cone { half_angle, radius: r1 };
        self.vmin = 0.;
        self.vmax = (h * h + (r2 - r1) * (r2 - r1)).sqrt();
        Ok(())
    }
    fn set_meridian_cone(&mut self) {
        let Kind::Cone { half_angle, radius } = self.kind else { unreachable!() };
        let mut a = *self.axes.axis();
        a.rotate(&Ax1::new(*self.axes.location(), *self.axes.y_direction()), half_angle);
        let mut v = Vec3::from_dir(self.axes.x_direction());
        v.multiply(radius);
        a.translate(&v);
        let (s, c) = sin_cos(half_angle);
        let l = Curve::Line(Line::new(a));
        let l2d = Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(radius, 0.), Dir2d::new(s, c).expect("unit")));
        self.meridian = Some(Arc::new(l));
        self.pmeridian = Some(Arc::new(l2d));
    }

    // ---- BRepPrim_Sphere

    /// BRepPrim_Sphere(Axes, Radius): from -PI/2 to PI/2.
    pub fn sphere(axes: Ax2, radius: f64) -> OneAxis {
        let mut o = Self::base(axes, -0.5 * PI, 0.5 * PI, Kind::Sphere { radius });
        o.set_meridian_sphere(radius);
        o
    }
    /// BRepPrim_Sphere(Radius)
    pub fn sphere_r(radius: f64) -> OneAxis {
        Self::sphere(xoy(), radius)
    }
    /// BRepPrim_Sphere(Center, Radius)
    pub fn sphere_at(center: Pnt, radius: f64) -> OneAxis {
        Self::sphere(frame_at(center), radius)
    }
    fn set_meridian_sphere(&mut self, radius: f64) {
        self.meridian_offset = 2. * PI;
        let d = self.axes.y_direction().reversed();
        let a = Ax2::new(*self.axes.location(), d, *self.axes.x_direction()).expect("orthogonal");
        let c = Circle::new(a, radius).map(Curve::Circle);
        let c2d = Circle2d::new(&Ax2d::new(Pnt2d::new(0., 0.), Dir2d::DX), radius, true).map(Curve2d::Circle);
        self.set_conic_meridian(c, c2d);
    }
    /// A negative radius makes OCCT's Geom_Circle constructor throw (Standard_ConstructionError) at the
    /// construction of the primitive; the port records it and fails at the first build.
    fn set_conic_meridian(&mut self, c: occt_geom::Result<Curve>, c2d: occt_geom::Result<Curve2d>) {
        match (c, c2d) {
            (Ok(c), Ok(c2d)) => {
                self.meridian = Some(Arc::new(c));
                self.pmeridian = Some(Arc::new(c2d));
            }
            _ => {
                self.meridian = None;
                self.pmeridian = None;
            }
        }
    }

    // ---- BRepPrim_Torus

    /// BRepPrim_Torus(Position, Major, Minor): from 0 to 2PI.
    pub fn torus(position: Ax2, major: f64, minor: f64) -> OneAxis {
        let mut o = Self::base(position, 0., 2. * PI, Kind::Torus { major, minor });
        o.set_meridian_torus(major, minor);
        o
    }
    /// BRepPrim_Torus(Major, Minor)
    pub fn torus_r(major: f64, minor: f64) -> OneAxis {
        Self::torus(xoy(), major, minor)
    }
    /// BRepPrim_Torus(Center, Major, Minor)
    pub fn torus_at(center: Pnt, major: f64, minor: f64) -> OneAxis {
        Self::torus(frame_at(center), major, minor)
    }
    fn set_meridian_torus(&mut self, major: f64, minor: f64) {
        let d = self.axes.y_direction().reversed();
        let mut a = Ax2::new(*self.axes.location(), d, *self.axes.x_direction()).expect("orthogonal");
        let mut v = Vec3::from_dir(self.axes.x_direction());
        v.multiply(major);
        a.translate(&v);
        let c = Circle::new(a, minor).map(Curve::Circle);
        let c2d = Circle2d::new(&Ax2d::new(Pnt2d::new(major, 0.), Dir2d::DX), minor, true).map(Curve2d::Circle);
        self.set_conic_meridian(c, c2d);
    }

    // ---- BRepPrim_OneAxis accessors

    fn check(&self) -> Result<()> {
        if self.vertices_built.iter().chain(&self.edges_built).chain(&self.wires_built).chain(&self.faces_built).any(|b| *b)
        {
            return Err(Error::Domain("BRepPrim_OneAxis: already built"));
        }
        Ok(())
    }
    pub fn set_meridian_offset(&mut self, o: f64) {
        self.meridian_offset = o;
    }
    pub fn axes(&self) -> &Ax2 {
        &self.axes
    }
    pub fn set_axes(&mut self, a: Ax2) -> Result<()> {
        self.check()?;
        self.axes = a;
        Ok(())
    }
    pub fn angle(&self) -> f64 {
        self.angle
    }
    pub fn set_angle(&mut self, a: f64) -> Result<()> {
        self.check()?;
        self.angle = a;
        Ok(())
    }
    pub fn vmin(&self) -> f64 {
        self.vmin
    }
    pub fn set_vmin(&mut self, v: f64) -> Result<()> {
        self.check()?;
        self.vmin = v;
        Ok(())
    }
    pub fn vmax(&self) -> f64 {
        self.vmax
    }
    pub fn set_vmax(&mut self, v: f64) -> Result<()> {
        self.check()?;
        self.vmax = v;
        Ok(())
    }
    pub fn kind(&self) -> &Kind {
        &self.kind
    }

    fn pm(&self) -> Result<&HCurve2d> {
        self.pmeridian.as_ref().ok_or(Error::Construction("BRepPrim_Revolution: no meridian"))
    }
    /// MeridianValue(V): the meridian's 2D point at V.
    pub fn meridian_value(&self, v: f64) -> Result<Pnt2d> {
        Ok(self.pm()?.value(v)?)
    }
    /// MeridianOnAxis
    pub fn meridian_on_axis(&self, v: f64) -> Result<bool> {
        Ok(self.meridian_value(v)?.x().abs() < CONFUSION)
    }
    /// MeridianClosed
    pub fn meridian_closed(&self) -> Result<bool> {
        if self.vmax_infinite() || self.vmin_infinite() {
            return Ok(false);
        }
        Ok(self.meridian_value(self.vmin)?.is_equal(&self.meridian_value(self.vmax)?, CONFUSION))
    }
    pub fn vmax_infinite(&self) -> bool {
        precision::is_positive_infinite(self.vmax)
    }
    pub fn vmin_infinite(&self) -> bool {
        precision::is_negative_infinite(self.vmin)
    }
    fn is_height_inverted(&self) -> Result<bool> {
        if self.vmax_infinite() || self.vmin_infinite() {
            return Ok(false);
        }
        let ymax = self.meridian_value(self.vmax)?.y();
        let ymin = self.meridian_value(self.vmin)?.y();
        Ok(ymax < ymin - CONFUSION)
    }
    fn are_heights_equal(&self) -> Result<bool> {
        if self.vmax_infinite() || self.vmin_infinite() {
            return Ok(false);
        }
        let ymax = self.meridian_value(self.vmax)?.y();
        let ymin = self.meridian_value(self.vmin)?.y();
        Ok((ymax - ymin).abs() < CONFUSION)
    }
    pub fn has_top(&self) -> Result<bool> {
        Ok(!(self.vmax_infinite() || self.meridian_closed()? || self.meridian_on_axis(self.vmax)?))
    }
    pub fn has_bottom(&self) -> Result<bool> {
        Ok(!(self.vmin_infinite() || self.meridian_closed()? || self.meridian_on_axis(self.vmin)?))
    }
    pub fn has_sides(&self) -> bool {
        2. * PI - self.angle > precision::angular()
    }

    // ---- the lateral surface and the meridian edges (BRepPrim_Revolution and its subclasses)

    /// MakeEmptyLateralFace
    fn make_empty_lateral_face(&self) -> Result<Face> {
        let a3 = Ax3::from_ax2(&self.axes);
        let s = match self.kind {
            Kind::Revolution => {
                let m = self.meridian.clone().ok_or(Error::Construction("BRepPrim_Revolution: no meridian"))?;
                Surface::Revolution(SurfaceOfRevolution::new(m, self.axes.axis()))
            }
            Kind::Cylinder { radius } => {
                if radius < CONFUSION
                    || (!self.vmax_infinite() && !self.vmin_infinite() && (self.vmax - self.vmin).abs() < CONFUSION)
                {
                    return Err(Error::Domain("BRepPrim_Cylinder: degenerate radius or height"));
                }
                Surface::Cylinder(CylindricalSurface::new(a3, radius)?)
            }
            Kind::Cone { half_angle, radius } => Surface::Cone(ConicalSurface::new(a3, half_angle, radius)?),
            Kind::Sphere { radius } => {
                if radius < CONFUSION {
                    return Err(Error::Domain("BRepPrim_Sphere: degenerate radius"));
                }
                Surface::Sphere(SphericalSurface::new(a3, radius)?)
            }
            Kind::Torus { major, minor } => {
                if major < CONFUSION || minor < CONFUSION {
                    return Err(Error::Domain("BRepPrim_Torus: degenerate major or minor radius"));
                }
                Surface::Torus(ToroidalSurface::new(a3, major, minor)?)
            }
        };
        Ok(self.builder.builder().make_face(Some(Arc::new(s)), CONFUSION))
    }
    /// MakeEmptyMeridianEdge(Ang): a copy of the meridian rotated by Ang around the axis.
    fn make_empty_meridian_edge(&self, ang: f64) -> Result<Edge> {
        let m = self.meridian.as_ref().ok_or(Error::Construction("BRepPrim_Revolution: no meridian"))?;
        let mut c: Curve = (**m).clone();
        let mut t = Trsf::default();
        t.set_rotation(self.axes.axis(), ang);
        c.transform(&t)?;
        Ok(self.builder.builder().make_edge(Some(Arc::new(c)), CONFUSION))
    }
    /// SetMeridianPCurve: the meridian's own 2D curve (shared) on the face.
    fn set_meridian_pcurve(&self, e: &Edge, f: &Face) -> Result<()> {
        let pm = self.pm()?.clone();
        self.builder.builder().update_edge_pcurve_face(e, Some(pm), f, CONFUSION)?;
        Ok(())
    }

    // ---- BRepPrim_OneAxis

    /// Shell: the lateral face, then top, bottom, start and end faces when they exist.
    pub fn shell(&mut self) -> Result<Shell> {
        if !self.shell_built {
            self.shell = self.builder.make_shell();
            let f = self.lateral_face()?;
            self.builder.add_shell_face(&self.shell, &f);
            if self.has_top()? {
                let f = self.top_face()?;
                self.builder.add_shell_face(&self.shell, &f);
            }
            if self.has_bottom()? {
                let f = self.bottom_face()?;
                self.builder.add_shell_face(&self.shell, &f);
            }
            if self.has_sides() {
                let f = self.start_face()?;
                self.builder.add_shell_face(&self.shell, &f);
                let f = self.end_face()?;
                self.builder.add_shell_face(&self.shell, &f);
            }
            self.shell.set_closed(occt_topo::brep::tool::is_closed(&self.shell));
            self.builder.complete_shell(&self.shell);
            self.shell_built = true;
        }
        Ok(self.shell.clone())
    }

    fn lin2d(x: f64, y: f64, d: Dir2d) -> Lin2d {
        Lin2d::new(Pnt2d::new(x, y), d)
    }

    /// LateralFace
    pub fn lateral_face(&mut self) -> Result<Face> {
        if !self.faces_built[FLATERAL] {
            self.faces[FLATERAL] = self.make_empty_lateral_face()?;
            if self.vmax_infinite() && self.vmin_infinite() {
                let w = self.lateral_start_wire()?;
                self.builder.add_face_wire(&self.faces[FLATERAL], &w);
                let w = self.lateral_end_wire()?;
                self.builder.add_face_wire(&self.faces[FLATERAL], &w);
            } else {
                let w = self.lateral_wire()?;
                self.builder.add_face_wire(&self.faces[FLATERAL], &w);
            }
            let f = self.faces[FLATERAL].clone();
            if self.meridian_closed()? {
                self.builder.set_pcurve_seam(
                    &self.edges[ETOP],
                    &f,
                    &Self::lin2d(0., self.vmin, Dir2d::DX),
                    &Self::lin2d(0., self.vmax, Dir2d::DX),
                );
            } else {
                if !self.vmax_infinite() {
                    self.builder.set_pcurve_lin(&self.edges[ETOP], &f, &Self::lin2d(0., self.vmax, Dir2d::DX));
                    if !self.has_sides() || self.meridian_on_axis(self.vmax)? {
                        let v = self.top_end_vertex()?;
                        self.builder.set_parameters(&self.edges[ETOP], &v, 0., self.angle);
                    }
                }
                if !self.vmin_infinite() {
                    self.builder.set_pcurve_lin(&self.edges[EBOTTOM], &f, &Self::lin2d(0., self.vmin, Dir2d::DX));
                    if !self.has_sides() || self.meridian_on_axis(self.vmin)? {
                        let v = self.bottom_end_vertex()?;
                        self.builder.set_parameters(&self.edges[EBOTTOM], &v, 0., self.angle);
                    }
                }
            }
            if self.has_sides() {
                self.builder.set_pcurve_lin(
                    &self.edges[ESTART],
                    &f,
                    &Self::lin2d(0., -self.meridian_offset, Dir2d::DY),
                );
                self.builder.set_pcurve_lin(
                    &self.edges[EEND],
                    &f,
                    &Self::lin2d(self.angle, -self.meridian_offset, Dir2d::DY),
                );
            } else {
                self.builder.set_pcurve_seam(
                    &self.edges[ESTART],
                    &f,
                    &Self::lin2d(self.angle, -self.meridian_offset, Dir2d::DY),
                    &Self::lin2d(0., -self.meridian_offset, Dir2d::DY),
                );
            }
            self.builder.complete_face(&f);
            self.faces_built[FLATERAL] = true;
        }
        Ok(self.faces[FLATERAL].clone())
    }

    /// The frame translated along its axis to the height of the meridian at V.
    fn axes_at_height(&self, v: f64) -> Result<Ax2> {
        let z = self.meridian_value(v)?.y();
        let mut vv = Vec3::from_dir(self.axes.direction());
        vv.multiply(z);
        Ok(self.axes.translated(&vv))
    }

    /// TopFace
    pub fn top_face(&mut self) -> Result<Face> {
        if !self.faces_built[FTOP] {
            let axes = self.axes_at_height(self.vmax)?;
            self.faces[FTOP] = self.builder.make_face(&Pln::new(Ax3::from_ax2(&axes)));
            let w = self.top_wire()?;
            self.builder.add_face_wire(&self.faces[FTOP], &w);
            let f = self.faces[FTOP].clone();
            let r = self.meridian_value(self.vmax)?.x();
            self.builder.set_pcurve_circ(&self.edges[ETOP], &f, &circ2d(r)?);
            if self.has_sides() {
                self.builder.set_pcurve_lin(&self.edges[ETOPSTART], &f, &Self::lin2d(0., 0., Dir2d::DX));
                let (s, c) = sin_cos(self.angle);
                self.builder.set_pcurve_lin(&self.edges[ETOPEND], &f, &Self::lin2d(0., 0., Dir2d::new(c, s)?));
            }
            self.builder.complete_face(&f);
            self.faces_built[FTOP] = true;
        }
        Ok(self.faces[FTOP].clone())
    }

    /// BottomFace
    pub fn bottom_face(&mut self) -> Result<Face> {
        if !self.faces_built[FBOTTOM] {
            let axes = self.axes_at_height(self.vmin)?;
            self.faces[FBOTTOM] = self.builder.make_face(&Pln::new(Ax3::from_ax2(&axes)));
            self.faces[FBOTTOM].reverse();
            let w = self.bottom_wire()?;
            self.builder.add_face_wire(&self.faces[FBOTTOM], &w);
            let f = self.faces[FBOTTOM].clone();
            let r = self.meridian_value(self.vmin)?.x();
            self.builder.set_pcurve_circ(&self.edges[EBOTTOM], &f, &circ2d(r)?);
            if self.has_sides() {
                self.builder.set_pcurve_lin(&self.edges[EBOTSTART], &f, &Self::lin2d(0., 0., Dir2d::DX));
                let (s, c) = sin_cos(self.angle);
                self.builder.set_pcurve_lin(&self.edges[EBOTEND], &f, &Self::lin2d(0., 0., Dir2d::new(c, s)?));
            }
            self.builder.complete_face(&f);
            self.faces_built[FBOTTOM] = true;
        }
        Ok(self.faces[FBOTTOM].clone())
    }

    /// The plane of the start face: gp_Ax2(Location, -YDirection, XDirection).
    fn start_axes(&self) -> Result<Ax2> {
        Ok(Ax2::new(*self.axes.location(), self.axes.y_direction().reversed(), *self.axes.x_direction())?)
    }

    /// StartFace
    pub fn start_face(&mut self) -> Result<Face> {
        if !self.faces_built[FSTART] {
            let axes = self.start_axes()?;
            self.faces[FSTART] = self.builder.make_face(&Pln::new(Ax3::from_ax2(&axes)));
            if self.is_height_inverted()? || (self.are_heights_equal()? && !self.meridian_closed()?) {
                self.faces[FSTART].reverse();
            }
            if self.vmax_infinite() && self.vmin_infinite() {
                let w = self.axis_start_wire()?;
                self.builder.add_face_wire(&self.faces[FSTART], &w);
            }
            let w = self.start_wire()?;
            self.builder.add_face_wire(&self.faces[FSTART], &w);
            let f = self.faces[FSTART].clone();
            self.side_pcurves(&f, ESTART, ETOPSTART, EBOTSTART)?;
            self.builder.complete_face(&f);
            self.faces_built[FSTART] = true;
        }
        Ok(self.faces[FSTART].clone())
    }

    /// EndFace
    pub fn end_face(&mut self) -> Result<Face> {
        if !self.faces_built[FEND] {
            let mut axes = self.start_axes()?;
            axes.rotate(self.axes.axis(), self.angle);
            self.faces[FEND] = self.builder.make_face(&Pln::new(Ax3::from_ax2(&axes)));
            if !self.is_height_inverted()? && (!self.are_heights_equal()? || self.meridian_closed()?) {
                self.faces[FEND].reverse();
            }
            if self.vmax_infinite() && self.vmin_infinite() {
                let w = self.axis_end_wire()?;
                self.builder.add_face_wire(&self.faces[FEND], &w);
            }
            let w = self.end_wire()?;
            self.builder.add_face_wire(&self.faces[FEND], &w);
            let f = self.faces[FEND].clone();
            self.side_pcurves(&f, EEND, ETOPEND, EBOTEND)?;
            self.builder.complete_face(&f);
            self.faces_built[FEND] = true;
        }
        Ok(self.faces[FEND].clone())
    }

    /// The pcurves StartFace and EndFace set: the meridian, the axis, the top and bottom radial edges.
    fn side_pcurves(&self, f: &Face, emer: usize, etop: usize, ebot: usize) -> Result<()> {
        self.set_meridian_pcurve(&self.edges[emer], f)?;
        let heights_equal = self.are_heights_equal()?;
        if self.edges_built[EAXIS] && !heights_equal {
            self.builder.set_pcurve_lin(&self.edges[EAXIS], f, &Self::lin2d(0., 0., Dir2d::DY));
        }
        let off = if heights_equal { CONFUSION * PCURVE_OFFSET_FACTOR } else { 0.0 };
        if self.edges_built[etop] {
            let y = self.meridian_value(self.vmax)?.y() + off;
            self.builder.set_pcurve_lin(&self.edges[etop], f, &Self::lin2d(0., y, Dir2d::DX));
        }
        if self.edges_built[ebot] {
            let y = self.meridian_value(self.vmin)?.y() - off;
            self.builder.set_pcurve_lin(&self.edges[ebot], f, &Self::lin2d(0., y, Dir2d::DX));
        }
        Ok(())
    }

    /// LateralWire: top edge reversed, end edge, bottom edge, start edge reversed.
    pub fn lateral_wire(&mut self) -> Result<Wire> {
        if !self.wires_built[WLATERAL] {
            self.wires[WLATERAL] = self.builder.make_wire();
            if !self.vmax_infinite() {
                let e = self.top_edge()?;
                self.builder.add_wire_edge(&self.wires[WLATERAL], &e, false);
            }
            let e = self.end_edge()?;
            self.builder.add_wire_edge(&self.wires[WLATERAL], &e, true);
            if !self.vmin_infinite() {
                let e = self.bottom_edge()?;
                self.builder.add_wire_edge(&self.wires[WLATERAL], &e, true);
            }
            let e = self.start_edge()?;
            self.builder.add_wire_edge(&self.wires[WLATERAL], &e, false);
            self.builder.complete_wire(&self.wires[WLATERAL]);
            self.wires_built[WLATERAL] = true;
        }
        Ok(self.wires[WLATERAL].clone())
    }

    /// LateralStartWire
    pub fn lateral_start_wire(&mut self) -> Result<Wire> {
        if !self.wires_built[WLATERALSTART] {
            self.wires[WLATERALSTART] = self.builder.make_wire();
            let e = self.start_edge()?;
            self.builder.add_wire_edge(&self.wires[WLATERALSTART], &e, false);
            self.builder.complete_wire(&self.wires[WLATERALSTART]);
            self.wires_built[WLATERALSTART] = true;
        }
        Ok(self.wires[WLATERALSTART].clone())
    }

    /// LateralEndWire
    pub fn lateral_end_wire(&mut self) -> Result<Wire> {
        if !self.wires_built[WLATERALEND] {
            self.wires[WLATERALEND] = self.builder.make_wire();
            let e = self.end_edge()?;
            self.builder.add_wire_edge(&self.wires[WLATERALEND], &e, true);
            self.builder.complete_wire(&self.wires[WLATERALEND]);
            self.wires_built[WLATERALEND] = true;
        }
        Ok(self.wires[WLATERALEND].clone())
    }

    /// TopWire
    pub fn top_wire(&mut self) -> Result<Wire> {
        if !self.wires_built[WTOP] {
            self.wires[WTOP] = self.builder.make_wire();
            let e = self.top_edge()?;
            self.builder.add_wire_edge(&self.wires[WTOP], &e, true);
            if self.has_sides() {
                let e = self.start_top_edge()?;
                self.builder.add_wire_edge(&self.wires[WTOP], &e, true);
                let e = self.end_top_edge()?;
                self.builder.add_wire_edge(&self.wires[WTOP], &e, false);
            }
            self.builder.complete_wire(&self.wires[WTOP]);
            self.wires_built[WTOP] = true;
        }
        Ok(self.wires[WTOP].clone())
    }

    /// BottomWire
    pub fn bottom_wire(&mut self) -> Result<Wire> {
        if !self.wires_built[WBOTTOM] {
            self.wires[WBOTTOM] = self.builder.make_wire();
            let e = self.bottom_edge()?;
            self.builder.add_wire_edge(&self.wires[WBOTTOM], &e, false);
            if self.has_sides() {
                let e = self.end_bottom_edge()?;
                self.builder.add_wire_edge(&self.wires[WBOTTOM], &e, true);
                let e = self.start_bottom_edge()?;
                self.builder.add_wire_edge(&self.wires[WBOTTOM], &e, false);
            }
            self.builder.complete_wire(&self.wires[WBOTTOM]);
            self.wires_built[WBOTTOM] = true;
        }
        Ok(self.wires[WBOTTOM].clone())
    }

    /// StartWire
    pub fn start_wire(&mut self) -> Result<Wire> {
        if !self.wires_built[WSTART] {
            self.wires[WSTART] = self.builder.make_wire();
            let inverted = self.is_height_inverted()?;
            let heights_equal = self.are_heights_equal()?;
            if self.has_bottom()? {
                let e = self.start_bottom_edge()?;
                self.builder.add_wire_edge(&self.wires[WSTART], &e, true);
            }
            if !self.meridian_closed()? && !heights_equal && (!self.vmax_infinite() || !self.vmin_infinite()) {
                let e = self.axis_edge()?;
                self.builder.add_wire_edge(&self.wires[WSTART], &e, inverted);
            }
            if self.has_top()? {
                let e = self.start_top_edge()?;
                self.builder.add_wire_edge(&self.wires[WSTART], &e, false);
            }
            let e = self.start_edge()?;
            self.builder.add_wire_edge(&self.wires[WSTART], &e, true);
            self.builder.complete_wire(&self.wires[WSTART]);
            self.wires_built[WSTART] = true;
        }
        Ok(self.wires[WSTART].clone())
    }

    /// AxisStartWire
    pub fn axis_start_wire(&mut self) -> Result<Wire> {
        if !self.wires_built[WAXISSTART] {
            self.wires[WAXISSTART] = self.builder.make_wire();
            let e = self.axis_edge()?;
            self.builder.add_wire_edge(&self.wires[WAXISSTART], &e, false);
            self.builder.complete_wire(&self.wires[WAXISSTART]);
            self.wires_built[WAXISSTART] = true;
        }
        Ok(self.wires[WAXISSTART].clone())
    }

    /// EndWire
    pub fn end_wire(&mut self) -> Result<Wire> {
        if !self.wires_built[WEND] {
            self.wires[WEND] = self.builder.make_wire();
            let inverted = self.is_height_inverted()?;
            let heights_equal = self.are_heights_equal()?;
            if self.has_top()? {
                let e = self.end_top_edge()?;
                self.builder.add_wire_edge(&self.wires[WEND], &e, true);
            }
            if !self.meridian_closed()? && !heights_equal && (!self.vmax_infinite() || !self.vmin_infinite()) {
                let e = self.axis_edge()?;
                self.builder.add_wire_edge(&self.wires[WEND], &e, !inverted);
            }
            if self.has_bottom()? {
                let e = self.end_bottom_edge()?;
                self.builder.add_wire_edge(&self.wires[WEND], &e, false);
            }
            let e = self.end_edge()?;
            self.builder.add_wire_edge(&self.wires[WEND], &e, false);
            self.builder.complete_wire(&self.wires[WEND]);
            self.wires_built[WEND] = true;
        }
        Ok(self.wires[WEND].clone())
    }

    /// AxisEndWire
    pub fn axis_end_wire(&mut self) -> Result<Wire> {
        if !self.wires_built[WAXISEND] {
            self.wires[WAXISEND] = self.builder.make_wire();
            let e = self.axis_edge()?;
            self.builder.add_wire_edge(&self.wires[WAXISEND], &e, true);
            self.builder.complete_wire(&self.wires[WAXISEND]);
            self.wires_built[WAXISEND] = true;
        }
        Ok(self.wires[WAXISEND].clone())
    }

    /// AxisEdge
    pub fn axis_edge(&mut self) -> Result<Edge> {
        if !self.edges_built[EAXIS] {
            if self.are_heights_equal()? {
                let h = self.meridian_value(self.vmax)?.y();
                self.edges[EAXIS] = self.builder.make_degenerated_edge();
                let v = self.axis_top_vertex()?;
                self.builder.add_edge_vertex_closed(&self.edges[EAXIS], &v, h, h);
            } else {
                self.edges[EAXIS] = self.builder.make_edge_lin(&Lin::new(*self.axes.axis()));
                let inverted = self.is_height_inverted()?;
                let ymax = self.meridian_value(self.vmax)?.y();
                let ymin = self.meridian_value(self.vmin)?.y();
                if !self.vmax_infinite() {
                    let v = self.axis_top_vertex()?;
                    self.builder.add_edge_vertex(&self.edges[EAXIS], &v, ymax, inverted)?;
                }
                if !self.vmin_infinite() {
                    let v = self.axis_bottom_vertex()?;
                    self.builder.add_edge_vertex(&self.edges[EAXIS], &v, ymin, !inverted)?;
                }
            }
            self.builder.complete_edge(&self.edges[EAXIS]);
            self.edges_built[EAXIS] = true;
        }
        Ok(self.edges[EAXIS].clone())
    }

    /// StartEdge / EndEdge: the meridian at angle 0 / Angle (one shared edge for a full turn).
    fn meridian_edge(&mut self, me: usize, other: usize, ang: f64) -> Result<Edge> {
        if !self.edges_built[me] {
            if !self.has_sides() && self.edges_built[other] {
                self.edges[me] = self.edges[other].clone();
            } else {
                self.edges[me] = self.make_empty_meridian_edge(ang)?;
                let start = me == ESTART;
                if self.meridian_closed()? {
                    let v = if start { self.top_start_vertex()? } else { self.top_end_vertex()? };
                    self.builder.add_edge_vertex_closed(
                        &self.edges[me],
                        &v,
                        self.vmin + self.meridian_offset,
                        self.vmax + self.meridian_offset,
                    );
                } else {
                    if !self.vmax_infinite() {
                        let v = if start { self.top_start_vertex()? } else { self.top_end_vertex()? };
                        self.builder.add_edge_vertex(&self.edges[me], &v, self.vmax + self.meridian_offset, false)?;
                    }
                    if !self.vmin_infinite() {
                        let v = if start { self.bottom_start_vertex()? } else { self.bottom_end_vertex()? };
                        self.builder.add_edge_vertex(&self.edges[me], &v, self.vmin + self.meridian_offset, true)?;
                    }
                }
            }
            self.builder.complete_edge(&self.edges[me]);
            self.edges_built[me] = true;
        }
        Ok(self.edges[me].clone())
    }
    /// StartEdge
    pub fn start_edge(&mut self) -> Result<Edge> {
        self.meridian_edge(ESTART, EEND, 0.)
    }
    /// EndEdge
    pub fn end_edge(&mut self) -> Result<Edge> {
        let a = self.angle;
        self.meridian_edge(EEND, ESTART, a)
    }

    /// The radial line at the height of the meridian at V, along the X direction (rotated by Angle at the end).
    fn radial_line(&self, v: f64, end: bool) -> Result<Lin> {
        let mut vv = Vec3::from_dir(self.axes.direction());
        vv.multiply(self.meridian_value(v)?.y());
        let p = self.axes.location().translated(&vv);
        let mut l = Lin::from_pnt_dir(p, *self.axes.x_direction());
        if end {
            l.rotate(self.axes.axis(), self.angle);
        }
        Ok(l)
    }

    /// StartTopEdge
    pub fn start_top_edge(&mut self) -> Result<Edge> {
        if !self.edges_built[ETOPSTART] {
            let l = self.radial_line(self.vmax, false)?;
            self.edges[ETOPSTART] = self.builder.make_edge_lin(&l);
            let v = self.axis_top_vertex()?;
            self.builder.add_edge_vertex(&self.edges[ETOPSTART], &v, 0., true)?;
            let v = self.top_start_vertex()?;
            let x = self.meridian_value(self.vmax)?.x();
            self.builder.add_edge_vertex(&self.edges[ETOPSTART], &v, x, false)?;
            self.builder.complete_edge(&self.edges[ETOPSTART]);
            self.edges_built[ETOPSTART] = true;
        }
        Ok(self.edges[ETOPSTART].clone())
    }

    /// StartBottomEdge
    pub fn start_bottom_edge(&mut self) -> Result<Edge> {
        if !self.edges_built[EBOTSTART] {
            let l = self.radial_line(self.vmin, false)?;
            self.edges[EBOTSTART] = self.builder.make_edge_lin(&l);
            let v = self.bottom_start_vertex()?;
            let x = self.meridian_value(self.vmin)?.x();
            self.builder.add_edge_vertex(&self.edges[EBOTSTART], &v, x, false)?;
            let v = self.axis_bottom_vertex()?;
            self.builder.add_edge_vertex(&self.edges[EBOTSTART], &v, 0., true)?;
            self.builder.complete_edge(&self.edges[EBOTSTART]);
            self.edges_built[EBOTSTART] = true;
        }
        Ok(self.edges[EBOTSTART].clone())
    }

    /// EndTopEdge
    pub fn end_top_edge(&mut self) -> Result<Edge> {
        if !self.edges_built[ETOPEND] {
            let l = self.radial_line(self.vmax, true)?;
            self.edges[ETOPEND] = self.builder.make_edge_lin(&l);
            let v = self.axis_top_vertex()?;
            self.builder.add_edge_vertex(&self.edges[ETOPEND], &v, 0., true)?;
            let v = self.top_end_vertex()?;
            let x = self.meridian_value(self.vmax)?.x();
            self.builder.add_edge_vertex(&self.edges[ETOPEND], &v, x, false)?;
            self.builder.complete_edge(&self.edges[ETOPEND]);
            self.edges_built[ETOPEND] = true;
        }
        Ok(self.edges[ETOPEND].clone())
    }

    /// EndBottomEdge
    pub fn end_bottom_edge(&mut self) -> Result<Edge> {
        if !self.edges_built[EBOTEND] {
            let l = self.radial_line(self.vmin, true)?;
            self.edges[EBOTEND] = self.builder.make_edge_lin(&l);
            let v = self.axis_bottom_vertex()?;
            self.builder.add_edge_vertex(&self.edges[EBOTEND], &v, 0., true)?;
            let v = self.bottom_end_vertex()?;
            let x = self.meridian_value(self.vmin)?.x();
            self.builder.add_edge_vertex(&self.edges[EBOTEND], &v, x, false)?;
            self.builder.complete_edge(&self.edges[EBOTEND]);
            self.edges_built[EBOTEND] = true;
        }
        Ok(self.edges[EBOTEND].clone())
    }

    /// TopEdge / BottomEdge: the parallel circle at VMax / VMin (degenerated on the axis).
    fn parallel_edge(&mut self, me: usize, other: usize, v: f64, top: bool) -> Result<Edge> {
        if !self.edges_built[me] {
            if self.meridian_closed()? && self.edges_built[other] {
                self.edges[me] = self.edges[other].clone();
            } else {
                if !self.meridian_on_axis(v)? {
                    let mp = self.meridian_value(v)?;
                    let mut vv = Vec3::from_dir(self.axes.direction());
                    vv.multiply(mp.y());
                    let p = self.axes.location().translated(&vv);
                    let c = Circ::new(Ax2::new(p, *self.axes.direction(), *self.axes.x_direction())?, mp.x())?;
                    self.edges[me] = self.builder.make_edge_circ(&c);
                } else {
                    self.edges[me] = self.builder.make_degenerated_edge();
                }
                if !self.has_sides() {
                    let ve = if top { self.top_end_vertex()? } else { self.bottom_end_vertex()? };
                    self.builder.add_edge_vertex_closed(&self.edges[me], &ve, 0., self.angle);
                } else {
                    let ve = if top { self.top_end_vertex()? } else { self.bottom_end_vertex()? };
                    self.builder.add_edge_vertex(&self.edges[me], &ve, self.angle, false)?;
                    let vs = if top { self.top_start_vertex()? } else { self.bottom_start_vertex()? };
                    self.builder.add_edge_vertex(&self.edges[me], &vs, 0., true)?;
                }
            }
            self.builder.complete_edge(&self.edges[me]);
            self.edges_built[me] = true;
        }
        Ok(self.edges[me].clone())
    }
    /// TopEdge
    pub fn top_edge(&mut self) -> Result<Edge> {
        let v = self.vmax;
        self.parallel_edge(ETOP, EBOTTOM, v, true)
    }
    /// BottomEdge
    pub fn bottom_edge(&mut self) -> Result<Edge> {
        let v = self.vmin;
        self.parallel_edge(EBOTTOM, ETOP, v, false)
    }

    /// The point on the axis at the height of the meridian at V.
    fn axis_point(&self, v: f64) -> Result<Pnt> {
        let mut vv = Vec3::from_dir(self.axes.direction());
        vv.multiply(self.meridian_value(v)?.y());
        Ok(self.axes.location().translated(&vv))
    }
    /// The meridian's point at V in 3D (at angle 0, or Angle at the end).
    fn meridian_point(&self, v: f64, end: bool) -> Result<Pnt> {
        let mp = self.meridian_value(v)?;
        let mut vv = Vec3::from_dir(self.axes.direction());
        vv.multiply(mp.y());
        let mut p = self.axes.location().translated(&vv);
        vv = Vec3::from_dir(self.axes.x_direction());
        vv.multiply(mp.x());
        p.translate(&vv);
        if end {
            p.rotate(self.axes.axis(), self.angle);
        }
        Ok(p)
    }

    /// AxisTopVertex
    pub fn axis_top_vertex(&mut self) -> Result<Vertex> {
        if !self.vertices_built[VAXISTOP] {
            let on_axis = self.meridian_on_axis(self.vmax)?;
            if on_axis && self.vertices_built[VTOPSTART] {
                self.vertices[VAXISTOP] = self.vertices[VTOPSTART].clone();
            } else if on_axis && self.vertices_built[VTOPEND] {
                self.vertices[VAXISTOP] = self.vertices[VTOPEND].clone();
            } else if self.vertices_built[VAXISBOT] && self.are_heights_equal()? {
                self.vertices[VAXISTOP] = self.vertices[VAXISBOT].clone();
            } else {
                let p = self.axis_point(self.vmax)?;
                self.vertices[VAXISTOP] = self.builder.make_vertex(&p);
            }
            self.vertices_built[VAXISTOP] = true;
        }
        Ok(self.vertices[VAXISTOP].clone())
    }

    /// AxisBottomVertex
    pub fn axis_bottom_vertex(&mut self) -> Result<Vertex> {
        if !self.vertices_built[VAXISBOT] {
            let on_axis = self.meridian_on_axis(self.vmin)?;
            if on_axis && self.vertices_built[VBOTSTART] {
                self.vertices[VAXISBOT] = self.vertices[VBOTSTART].clone();
            } else if on_axis && self.vertices_built[VBOTEND] {
                self.vertices[VAXISBOT] = self.vertices[VBOTEND].clone();
            } else if self.vertices_built[VAXISTOP] && self.are_heights_equal()? {
                self.vertices[VAXISBOT] = self.vertices[VAXISTOP].clone();
            } else {
                let p = self.axis_point(self.vmin)?;
                self.vertices[VAXISBOT] = self.builder.make_vertex(&p);
            }
            self.vertices_built[VAXISBOT] = true;
        }
        Ok(self.vertices[VAXISBOT].clone())
    }

    /// TopStartVertex, TopEndVertex, BottomStartVertex, BottomEndVertex: `me` and its sharing candidates in OCCT's
    /// order (on the axis: the axis vertex; on the axis or a full turn: the other end; closed meridian: the vertex
    /// at the other height).
    #[allow(clippy::too_many_arguments)]
    fn rim_vertex(&mut self, me: usize, axis: usize, other_end: usize, same_side: usize, cross: usize, v: f64, end: bool) -> Result<Vertex> {
        if !self.vertices_built[me] {
            let on_axis = self.meridian_on_axis(v)?;
            let closed = self.meridian_closed()?;
            let sides = self.has_sides();
            if on_axis && self.vertices_built[axis] {
                self.vertices[me] = self.vertices[axis].clone();
            } else if (on_axis || !sides) && self.vertices_built[other_end] {
                self.vertices[me] = self.vertices[other_end].clone();
            } else if closed && self.vertices_built[same_side] {
                self.vertices[me] = self.vertices[same_side].clone();
            } else if (closed && !sides) && self.vertices_built[cross] {
                self.vertices[me] = self.vertices[cross].clone();
            } else {
                let p = self.meridian_point(v, end)?;
                self.vertices[me] = self.builder.make_vertex(&p);
            }
            self.vertices_built[me] = true;
        }
        Ok(self.vertices[me].clone())
    }
    /// TopStartVertex
    pub fn top_start_vertex(&mut self) -> Result<Vertex> {
        let v = self.vmax;
        self.rim_vertex(VTOPSTART, VAXISTOP, VTOPEND, VBOTSTART, VBOTEND, v, false)
    }
    /// TopEndVertex
    pub fn top_end_vertex(&mut self) -> Result<Vertex> {
        let v = self.vmax;
        self.rim_vertex(VTOPEND, VAXISTOP, VTOPSTART, VBOTEND, VBOTSTART, v, true)
    }
    /// BottomStartVertex
    pub fn bottom_start_vertex(&mut self) -> Result<Vertex> {
        let v = self.vmin;
        self.rim_vertex(VBOTSTART, VAXISBOT, VBOTEND, VTOPSTART, VTOPEND, v, false)
    }
    /// BottomEndVertex
    pub fn bottom_end_vertex(&mut self) -> Result<Vertex> {
        let v = self.vmin;
        self.rim_vertex(VBOTEND, VAXISBOT, VBOTSTART, VTOPEND, VTOPSTART, v, true)
    }
}

/// gp_Circ2d(gp_Ax2d((0, 0), X), R)
fn circ2d(r: f64) -> Result<Circ2d> {
    Ok(Circ2d::new(&Ax2d::new(Pnt2d::new(0., 0.), Dir2d::DX), r, true)?)
}
