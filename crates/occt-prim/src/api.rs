//! BRepPrimAPI_MakeBox, BRepPrimAPI_MakeWedge (TKPrim/BRepPrimAPI): solids from BRepPrim_Wedge.
//!
//! `solid()` is BRepPrimAPI_Make*::Solid (a new solid around the cached shell each call, as OCCT), `shell()` the
//! cached shell. `shape()` is what BRepBuilderAPI_MakeShape::Shape returns after Build: the solid.

use crate::error::Result;
use crate::wedge::{Direction, Wedge};
use occt_gp::{Ax2, Pnt, D};
use occt_topo::{Builder, Face, Shell, Solid};

/// The default box frame at `p`: gp_Ax2(P, Z, X).
fn frame(p: Pnt) -> Ax2 {
    Ax2::from_pnt_d_d(p, D::Z, D::X)
}

/// BRepPrimAPI_MakeBox
#[derive(Clone, Debug)]
pub struct MakeBox {
    wedge: Wedge,
}

/// pmin(p, dx, dy, dz): the corner with the smallest coordinates.
fn pmin(p: &Pnt, dx: f64, dy: f64, dz: f64) -> Pnt {
    let mut q = *p;
    if dx < 0. {
        q.set_x(q.x() + dx);
    }
    if dy < 0. {
        q.set_y(q.y() + dy);
    }
    if dz < 0. {
        q.set_z(q.z() + dz);
    }
    q
}

impl MakeBox {
    /// MakeBox(dx, dy, dz): from the origin; negative sizes extend the other way.
    pub fn new(dx: f64, dy: f64, dz: f64) -> MakeBox {
        Self::from_pnt(&Pnt::new(0., 0., 0.), dx, dy, dz)
    }
    /// MakeBox(P, dx, dy, dz)
    pub fn from_pnt(p: &Pnt, dx: f64, dy: f64, dz: f64) -> MakeBox {
        MakeBox { wedge: Wedge::new_box(frame(pmin(p, dx, dy, dz)), dx.abs(), dy.abs(), dz.abs()) }
    }
    /// MakeBox(P1, P2): the box with these opposite corners.
    pub fn from_corners(p1: &Pnt, p2: &Pnt) -> MakeBox {
        let pm = Pnt::new(p1.x().min(p2.x()), p1.y().min(p2.y()), p1.z().min(p2.z()));
        MakeBox {
            wedge: Wedge::new_box(
                frame(pm),
                (p2.x() - p1.x()).abs(),
                (p2.y() - p1.y()).abs(),
                (p2.z() - p1.z()).abs(),
            ),
        }
    }
    /// MakeBox(Axes, dx, dy, dz): in the frame (sizes as given, not made positive).
    pub fn from_axes(axes: Ax2, dx: f64, dy: f64, dz: f64) -> MakeBox {
        MakeBox { wedge: Wedge::new_box(axes, dx, dy, dz) }
    }
    pub fn wedge(&mut self) -> &mut Wedge {
        &mut self.wedge
    }
    /// Shell
    pub fn shell(&mut self) -> Result<Shell> {
        self.wedge.shell()
    }
    /// Solid: a new solid holding the shell.
    pub fn solid(&mut self) -> Result<Solid> {
        let b = Builder;
        let shell = self.wedge.shell()?;
        let s = b.make_solid();
        b.add(&s, &shell)?;
        Ok(s)
    }
    pub fn bottom_face(&mut self) -> Result<Face> {
        self.wedge.face(Direction::ZMin)
    }
    pub fn back_face(&mut self) -> Result<Face> {
        self.wedge.face(Direction::XMin)
    }
    pub fn front_face(&mut self) -> Result<Face> {
        self.wedge.face(Direction::XMax)
    }
    pub fn left_face(&mut self) -> Result<Face> {
        self.wedge.face(Direction::YMin)
    }
    pub fn right_face(&mut self) -> Result<Face> {
        self.wedge.face(Direction::YMax)
    }
    pub fn top_face(&mut self) -> Result<Face> {
        self.wedge.face(Direction::ZMax)
    }
}

/// BRepPrimAPI_MakeWedge
#[derive(Clone, Debug)]
pub struct MakeWedge {
    wedge: Wedge,
}

impl MakeWedge {
    /// MakeWedge(dx, dy, dz, ltx)
    pub fn new(dx: f64, dy: f64, dz: f64, ltx: f64) -> MakeWedge {
        Self::from_axes(frame(Pnt::new(0., 0., 0.)), dx, dy, dz, ltx)
    }
    /// MakeWedge(Axes, dx, dy, dz, ltx)
    pub fn from_axes(axes: Ax2, dx: f64, dy: f64, dz: f64, ltx: f64) -> MakeWedge {
        MakeWedge { wedge: Wedge::new_ltx(axes, dx, dy, dz, ltx) }
    }
    /// MakeWedge(dx, dy, dz, xmin, zmin, xmax, zmax)
    #[allow(clippy::too_many_arguments)]
    pub fn new_general(dx: f64, dy: f64, dz: f64, xmin: f64, zmin: f64, xmax: f64, zmax: f64) -> MakeWedge {
        Self::from_axes_general(frame(Pnt::new(0., 0., 0.)), dx, dy, dz, xmin, zmin, xmax, zmax)
    }
    /// MakeWedge(Axes, dx, dy, dz, xmin, zmin, xmax, zmax)
    #[allow(clippy::too_many_arguments)]
    pub fn from_axes_general(
        axes: Ax2,
        dx: f64,
        dy: f64,
        dz: f64,
        xmin: f64,
        zmin: f64,
        xmax: f64,
        zmax: f64,
    ) -> MakeWedge {
        MakeWedge { wedge: Wedge::new_general(axes, 0., 0., 0., zmin, xmin, dx, dy, dz, zmax, xmax) }
    }
    pub fn wedge(&mut self) -> &mut Wedge {
        &mut self.wedge
    }
    pub fn shell(&mut self) -> Result<Shell> {
        self.wedge.shell()
    }
    /// Build/Solid: a new solid holding the shell.
    pub fn solid(&mut self) -> Result<Solid> {
        let b = Builder;
        let shell = self.wedge.shell()?;
        let s = b.make_solid();
        b.add(&s, &shell)?;
        Ok(s)
    }
}

use crate::one_axis::OneAxis;
use occt_geom::geom2d::HCurve2d;
use occt_geom::{GeomCurve, HCurve};

/// BRepPrimAPI_MakeOneAxis and its subclasses (MakeCylinder, MakeCone, MakeSphere, MakeTorus, MakeRevolution):
/// the solid of a BRepPrim_OneAxis.
#[derive(Clone, Debug)]
pub struct MakeOneAxis {
    prim: OneAxis,
}

impl MakeOneAxis {
    pub fn one_axis(&mut self) -> &mut OneAxis {
        &mut self.prim
    }
    /// Build/Solid: a new solid holding the shell.
    pub fn solid(&mut self) -> Result<Solid> {
        let b = Builder;
        let s = b.make_solid();
        let shell = self.prim.shell()?;
        b.add(&s, &shell)?;
        Ok(s)
    }
    /// Shell (after Build, as OCCT).
    pub fn shell(&mut self) -> Result<Shell> {
        self.solid()?;
        self.prim.shell()
    }
    /// Face: the lateral face (after Build, as OCCT).
    pub fn face(&mut self) -> Result<Face> {
        self.solid()?;
        self.prim.lateral_face()
    }

    fn with_angle(mut prim: OneAxis, angle: f64) -> Result<MakeOneAxis> {
        prim.set_angle(angle)?;
        Ok(MakeOneAxis { prim })
    }
    fn with_v(mut prim: OneAxis, v1: f64, v2: f64, angle: Option<f64>) -> Result<MakeOneAxis> {
        prim.set_vmin(v1)?;
        prim.set_vmax(v2)?;
        if let Some(a) = angle {
            prim.set_angle(a)?;
        }
        Ok(MakeOneAxis { prim })
    }

    // ---- BRepPrimAPI_MakeCylinder

    /// MakeCylinder(R, H)
    pub fn cylinder(r: f64, h: f64) -> MakeOneAxis {
        MakeOneAxis { prim: OneAxis::cylinder(occt_gp::gp::XOY, r, h) }
    }
    /// MakeCylinder(R, H, Angle)
    pub fn cylinder_angle(r: f64, h: f64, angle: f64) -> Result<MakeOneAxis> {
        Self::with_angle(OneAxis::cylinder_rh(r, h), angle)
    }
    /// MakeCylinder(Axes, R, H)
    pub fn cylinder_axes(axes: Ax2, r: f64, h: f64) -> MakeOneAxis {
        MakeOneAxis { prim: OneAxis::cylinder(axes, r, h) }
    }
    /// MakeCylinder(Axes, R, H, Angle)
    pub fn cylinder_axes_angle(axes: Ax2, r: f64, h: f64, angle: f64) -> Result<MakeOneAxis> {
        Self::with_angle(OneAxis::cylinder(axes, r, h), angle)
    }

    // ---- BRepPrimAPI_MakeCone

    /// MakeCone(R1, R2, H)
    pub fn cone(r1: f64, r2: f64, h: f64) -> Result<MakeOneAxis> {
        Ok(MakeOneAxis { prim: OneAxis::cone(occt_gp::gp::XOY, r1, r2, h)? })
    }
    /// MakeCone(R1, R2, H, angle)
    pub fn cone_angle(r1: f64, r2: f64, h: f64, angle: f64) -> Result<MakeOneAxis> {
        Self::with_angle(OneAxis::cone_r1r2h(r1, r2, h)?, angle)
    }
    /// MakeCone(Axes, R1, R2, H)
    pub fn cone_axes(axes: Ax2, r1: f64, r2: f64, h: f64) -> Result<MakeOneAxis> {
        Ok(MakeOneAxis { prim: OneAxis::cone(axes, r1, r2, h)? })
    }
    /// MakeCone(Axes, R1, R2, H, angle)
    pub fn cone_axes_angle(axes: Ax2, r1: f64, r2: f64, h: f64, angle: f64) -> Result<MakeOneAxis> {
        Self::with_angle(OneAxis::cone(axes, r1, r2, h)?, angle)
    }

    // ---- BRepPrimAPI_MakeSphere

    /// MakeSphere(R)
    pub fn sphere(r: f64) -> MakeOneAxis {
        MakeOneAxis { prim: OneAxis::sphere(occt_gp::gp::XOY, r) }
    }
    /// MakeSphere(R, angle): a negative angle turns the frame upside down.
    pub fn sphere_angle(r: f64, angle: f64) -> Result<MakeOneAxis> {
        let z = if angle < 0. { D::NZ } else { D::Z };
        Self::with_angle(OneAxis::sphere(Ax2::from_pnt_d_d(Pnt::new(0., 0., 0.), z, D::X), r), angle.abs())
    }
    /// MakeSphere(R, angle1, angle2)
    pub fn sphere_lat(r: f64, a1: f64, a2: f64) -> Result<MakeOneAxis> {
        Self::with_v(OneAxis::sphere_r(r), a1, a2, None)
    }
    /// MakeSphere(R, angle1, angle2, angle3)
    pub fn sphere_lat_angle(r: f64, a1: f64, a2: f64, a3: f64) -> Result<MakeOneAxis> {
        Self::with_v(OneAxis::sphere_r(r), a1, a2, Some(a3))
    }
    /// MakeSphere(Center, R)
    pub fn sphere_center(c: Pnt, r: f64) -> MakeOneAxis {
        MakeOneAxis { prim: OneAxis::sphere(frame(c), r) }
    }
    /// MakeSphere(Center, R, angle)
    pub fn sphere_center_angle(c: Pnt, r: f64, angle: f64) -> Result<MakeOneAxis> {
        Self::with_angle(OneAxis::sphere(frame(c), r), angle)
    }
    /// MakeSphere(Center, R, angle1, angle2[, angle3])
    pub fn sphere_center_lat(c: Pnt, r: f64, a1: f64, a2: f64, a3: Option<f64>) -> Result<MakeOneAxis> {
        Self::with_v(OneAxis::sphere(frame(c), r), a1, a2, a3)
    }
    /// MakeSphere(Axis, R)
    pub fn sphere_axes(axes: Ax2, r: f64) -> MakeOneAxis {
        MakeOneAxis { prim: OneAxis::sphere(axes, r) }
    }
    /// MakeSphere(Axis, R, angle)
    pub fn sphere_axes_angle(axes: Ax2, r: f64, angle: f64) -> Result<MakeOneAxis> {
        Self::with_angle(OneAxis::sphere(axes, r), angle)
    }
    /// MakeSphere(Axis, R, angle1, angle2[, angle3])
    pub fn sphere_axes_lat(axes: Ax2, r: f64, a1: f64, a2: f64, a3: Option<f64>) -> Result<MakeOneAxis> {
        Self::with_v(OneAxis::sphere(axes, r), a1, a2, a3)
    }

    // ---- BRepPrimAPI_MakeTorus

    /// MakeTorus(R1, R2)
    pub fn torus(r1: f64, r2: f64) -> MakeOneAxis {
        MakeOneAxis { prim: OneAxis::torus_r(r1, r2) }
    }
    /// MakeTorus(R1, R2, angle)
    pub fn torus_angle(r1: f64, r2: f64, angle: f64) -> Result<MakeOneAxis> {
        Self::with_angle(OneAxis::torus_r(r1, r2), angle)
    }
    /// MakeTorus(R1, R2, angle1, angle2[, angle])
    pub fn torus_lat(r1: f64, r2: f64, a1: f64, a2: f64, angle: Option<f64>) -> Result<MakeOneAxis> {
        Self::with_v(OneAxis::torus_r(r1, r2), a1, a2, angle)
    }
    /// MakeTorus(Axes, R1, R2)
    pub fn torus_axes(axes: Ax2, r1: f64, r2: f64) -> MakeOneAxis {
        MakeOneAxis { prim: OneAxis::torus(axes, r1, r2) }
    }
    /// Non-self-intersecting ring or horn torus (`major >= minor > 0`).
    pub fn ring_torus_axes(axes: Ax2, major: f64, minor: f64) -> Result<MakeOneAxis> {
        let tol = occt_gp::precision::confusion();
        if !(major.is_finite() && minor.is_finite() && minor > tol && major >= minor - tol) {
            return Err(crate::error::Error::Domain(
                "BRepPrim_Torus: requires major >= minor > 0",
            ));
        }
        Ok(Self::torus_axes(axes, major, minor))
    }
    /// MakeTorus(Axes, R1, R2, angle)
    pub fn torus_axes_angle(axes: Ax2, r1: f64, r2: f64, angle: f64) -> Result<MakeOneAxis> {
        Self::with_angle(OneAxis::torus(axes, r1, r2), angle)
    }
    /// MakeTorus(Axes, R1, R2, angle1, angle2[, angle])
    pub fn torus_axes_lat(axes: Ax2, r1: f64, r2: f64, a1: f64, a2: f64, angle: Option<f64>) -> Result<MakeOneAxis> {
        Self::with_v(OneAxis::torus(axes, r1, r2), a1, a2, angle)
    }

    // ---- BRepPrimAPI_MakeRevolution (with the meridian's 2D curve given; see `revolution_meridian`)

    /// MakeRevolution(Axes, Meridian, VMin, VMax[, angle]) with the meridian's projection `pm` already computed.
    pub fn revolution_with(axes: Ax2, m: HCurve, pm: HCurve2d, vmin: f64, vmax: f64, angle: Option<f64>) -> Result<MakeOneAxis> {
        let mut prim = OneAxis::revolution(axes, vmin, vmax, m, pm);
        if let Some(a) = angle {
            prim.set_angle(a)?;
        }
        Ok(MakeOneAxis { prim })
    }
    /// MakeRevolution(Axes, Meridian[, angle]): the meridian's whole range.
    pub fn revolution_full(axes: Ax2, m: HCurve, pm: HCurve2d, angle: Option<f64>) -> Result<MakeOneAxis> {
        let (a, b) = (m.first_parameter(), m.last_parameter());
        Self::revolution_with(axes, m, pm, a, b, angle)
    }
}

impl MakeOneAxis {
    /// BRepPrimAPI_MakeRevolution(\[Axes,\] Meridian, \[VMin, VMax,\] \[angle\]): the meridian's 2D curve is its
    /// projection (GeomProjLib::Curve2d) on the plane gp_Ax2(Origin, -Y, X) of the world, whatever the frame, as in
    /// OCCT. `axes` defaults to gp::XOY(), (VMin, VMax) to the meridian's range. Err where OCCT gets a null projection
    /// or where occt-extrema's projection is not ported.
    pub fn revolution(axes: Option<Ax2>, m: HCurve, v: Option<(f64, f64)>, angle: Option<f64>) -> Result<MakeOneAxis> {
        let plane = occt_geom::Plane::new(occt_gp::Ax3::from_ax2(&Ax2::new(
            Pnt::new(0., 0., 0.),
            occt_gp::Dir::from_d(D::NY),
            occt_gp::Dir::from_d(D::X),
        )?));
        let s: occt_geom::HSurface = std::sync::Arc::new(occt_geom::Surface::Plane(plane));
        let pm = occt_extrema::geom_proj_lib::curve2d(&m, &s)
            .map_err(|_| crate::Error::NotImplemented("GeomProjLib::Curve2d"))?
            .ok_or(crate::Error::Construction("BRepPrimAPI_MakeRevolution: null projection"))?;
        let (vmin, vmax) = v.unwrap_or((m.first_parameter(), m.last_parameter()));
        Self::revolution_with(axes.unwrap_or(occt_gp::gp::XOY), m, pm, vmin, vmax, angle)
    }
}
