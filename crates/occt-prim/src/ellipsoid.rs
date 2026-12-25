//! An ellipsoid primitive (OCCT has none; not a port).
//!
//! The ellipsoid with semi-axes a, b, c along the x, y, z directions of a frame is the image of the unit sphere
//! under the affine map diag(a, b, c) followed by the frame's placement. OCCT's way to make it is
//! `BRepBuilderAPI_GTransform` of `BRepPrimAPI_MakeSphere`, and so is this one. GTransform first converts the
//! sphere to its exact rational B-spline (`BRepTools_NurbsConvertModification`, `Convert_SphereToBSplineSurface`),
//! then maps the poles; weights are unchanged. A rational B-spline mapped this way is the affine image of the
//! surface, exactly, so the result is the ellipsoid and not an approximation. The sphere primitive's topology
//! carries over: one face, its seam on the half-plane through the x axis, degenerated edges at the poles, and
//! planar faces where latitudes or the angle cut it.
//!
//! Limits are given as the sphere's: parametric latitudes v1 < v2 in [−π/2, π/2], and an angle about the c axis
//! in (0, 2π]. The point at (u, v) is (a cos v cos u, b cos v sin u, c sin v). So a latitude is the plane
//! z = c sin v (`between_planes` takes the planes directly), and the angle's end is the half-plane through the c
//! axis and (a cos u, b sin u, 0).

use crate::api::MakeOneAxis;
use crate::error::{Error, Result};
use occt_gp::{gp, precision, Ax2, GTrsf, Mat};
use occt_projapprox::brep_convert::gtransform;
use occt_topo::{Shape, ShapeEnum, Solid};
use std::f64::consts::{FRAC_PI_2, PI};

/// An ellipsoid, whole or cut by planes across its c axis and by half-planes through it.
#[derive(Clone, Debug)]
pub struct MakeEllipsoid {
    axes: Ax2,
    radii: [f64; 3],
    v1: f64,
    v2: f64,
    angle: f64,
}

impl MakeEllipsoid {
    /// The ellipsoid x²/a² + y²/b² + z²/c² ≤ 1.
    pub fn new(a: f64, b: f64, c: f64) -> Result<Self> {
        Self::from_axes(gp::XOY, a, b, c)
    }

    /// Semi-axes a, b, c along `axes`' x, y and main directions, centered on its location.
    pub fn from_axes(axes: Ax2, a: f64, b: f64, c: f64) -> Result<Self> {
        if !(a > precision::confusion() && b > precision::confusion() && c > precision::confusion())
        {
            return Err(Error::Domain("MakeEllipsoid: a semi-axis is not positive"));
        }
        Ok(Self {
            axes,
            radii: [a, b, c],
            v1: -FRAC_PI_2,
            v2: FRAC_PI_2,
            angle: 2.0 * PI,
        })
    }

    /// Keeps the part between the parametric latitudes `v1` < `v2`, in [−π/2, π/2].
    pub fn with_latitudes(mut self, v1: f64, v2: f64) -> Result<Self> {
        let tol = precision::angular();
        if v1 < -FRAC_PI_2 - tol || v2 > FRAC_PI_2 + tol || v2 - v1 <= tol {
            return Err(Error::Domain(
                "MakeEllipsoid: latitudes outside [−π/2, π/2] or not increasing",
            ));
        }
        self.v1 = v1.max(-FRAC_PI_2);
        self.v2 = v2.min(FRAC_PI_2);
        Ok(self)
    }

    /// Keeps the part between the planes z = `z1` and z = `z2` of its frame, −c ≤ z1 < z2 ≤ c.
    pub fn between_planes(self, z1: f64, z2: f64) -> Result<Self> {
        let c = self.radii[2];
        let tol = precision::confusion();
        if z1 < -c - tol || z2 > c + tol || z2 - z1 <= tol {
            return Err(Error::Domain(
                "MakeEllipsoid: planes outside the ellipsoid or not increasing",
            ));
        }
        let lat = |z: f64| (z / c).clamp(-1.0, 1.0).asin();
        self.with_latitudes(lat(z1), lat(z2))
    }

    /// Keeps the part swept by the parametric angle from 0 to `angle`, in (0, 2π], about the c axis.
    pub fn with_angle(mut self, angle: f64) -> Result<Self> {
        if !(angle > precision::angular() && angle <= 2.0 * PI + precision::angular()) {
            return Err(Error::Domain("MakeEllipsoid: angle outside (0, 2π]"));
        }
        self.angle = angle.min(2.0 * PI);
        Ok(self)
    }

    /// The affine map from the unit sphere's frame to the ellipsoid's.
    fn map(&self) -> Result<GTrsf> {
        let [a, b, c] = self.radii;
        let x = self.axes.x_direction().xyz().multiplied(a);
        let y = self.axes.y_direction().xyz().multiplied(b);
        let z = self.axes.direction().xyz().multiplied(c);
        let mut g = GTrsf::new();
        g.set_vectorial_part(&Mat::from_cols(x, y, z));
        g.set_translation_part(&self.axes.location().xyz());
        Ok(g)
    }

    /// The solid.
    pub fn solid(&self) -> Result<Solid> {
        let mut sphere =
            MakeOneAxis::sphere_axes_lat(gp::XOY, 1.0, self.v1, self.v2, Some(self.angle))?;
        let unit = sphere.solid()?;
        let image = gtransform(unit.as_shape(), &self.map()?)?;
        solid_of(image)
    }

    /// The solid, as a shape.
    pub fn shape(&self) -> Result<Shape> {
        Ok(self.solid()?.into_shape())
    }
}

fn solid_of(image: Shape) -> Result<Solid> {
    if image.shape_type() == ShapeEnum::Solid {
        return Ok(Solid::from_shape_unchecked(image));
    }
    let ex = occt_topo::top_exp::Explorer::find(&image, ShapeEnum::Solid);
    if ex.more() {
        return Ok(Solid::from_shape_unchecked(ex.current().clone()));
    }
    Err(Error::NoSuchObject(
        "MakeEllipsoid: the transformed sphere is not a solid",
    ))
}
