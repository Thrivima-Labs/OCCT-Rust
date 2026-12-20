//! Private helpers: OCCT's unchecked gp_Dir construction (what library code built with `No_Exception` computes),
//! and stand-ins for BRepAdaptor_Surface / BRepAdaptor_Curve2d (occt-brepadaptor will provide them; switch then).

use occt_geom::geom2d::HCurve2d;
use occt_geom::{Geom2dAdaptorCurve, GeomAdaptorSurface, HSurface, SurfaceType};
use occt_gp::{Cone, Cylinder, Dir, Dir2d, Pln, Pnt, Sphere, Torus, Trsf, TrsfForm, Vec3, XY, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::topods::{Edge, Face};

use crate::{Error, Result};

/// RealLast()
pub(crate) const REAL_LAST: f64 = f64::MAX;

/// gp_Dir(X, Y, Z) without the zero-norm check.
#[inline]
pub(crate) fn dir_nc(x: f64, y: f64, z: f64) -> Dir {
    let sq = x * x + y * y + z * z;
    let r = occt_gp::gp::resolution();
    if sq >= (1.0 - r) && sq <= (1.0 + r) {
        return Dir::from_xyz_unchecked(XYZ::new(x, y, z));
    }
    let d = sq.sqrt();
    Dir::from_xyz_unchecked(XYZ::new(x / d, y / d, z / d))
}

/// gp_Dir2d(X, Y) without the zero-norm check.
#[inline]
pub(crate) fn dir2d_nc(x: f64, y: f64) -> Dir2d {
    let sq = x * x + y * y;
    let r = occt_gp::gp::resolution();
    if sq >= (1.0 - r) && sq <= (1.0 + r) {
        return Dir2d::from_xy_unchecked(XY::new(x, y));
    }
    let d = sq.sqrt();
    Dir2d::from_xy_unchecked(XY::new(x / d, y / d))
}

/// BRepAdaptor_Surface (GeomAdaptor_TransformedSurface): the face's untransformed surface in a GeomAdaptor_Surface
/// (natural bounds, or BRepTools::UVBounds when `restriction`), evaluated then moved by the face location.
#[derive(Clone, Debug)]
pub struct BRepAdaptorSurface {
    pub(crate) surf: GeomAdaptorSurface,
    pub(crate) trsf: Trsf,
    pub(crate) face: Face,
}

impl BRepAdaptorSurface {
    /// BRepAdaptor_Surface(F, Restriction)
    pub fn new(f: &Face, restriction: bool) -> Result<BRepAdaptorSurface> {
        let (s, l) = bt::surface(f);
        let s: HSurface = s.ok_or(Error::NoSuchObject("BRepAdaptor_Surface: face without surface"))?;
        let surf = if restriction {
            let (umin, umax, vmin, vmax) = occt_bnd::brep_bnd_lib::uv_bounds(f)?;
            GeomAdaptorSurface::with_bounds(&s, umin, umax, vmin, vmax, 0.0, 0.0)?
        } else {
            GeomAdaptorSurface::new(&s)?
        };
        Ok(BRepAdaptorSurface { surf, trsf: *l.transformation(), face: f.clone() })
    }
    #[inline]
    pub fn face(&self) -> &Face {
        &self.face
    }
    #[inline]
    pub fn surface(&self) -> &GeomAdaptorSurface {
        &self.surf
    }
    #[inline]
    pub fn get_type(&self) -> SurfaceType {
        self.surf.get_type()
    }
    #[inline]
    pub fn u_resolution(&self, r3d: f64) -> f64 {
        self.surf.u_resolution(r3d)
    }
    #[inline]
    pub fn v_resolution(&self, r3d: f64) -> f64 {
        self.surf.v_resolution(r3d)
    }
    #[inline]
    pub fn is_u_periodic(&self) -> bool {
        self.surf.is_u_periodic()
    }
    #[inline]
    pub fn is_v_periodic(&self) -> bool {
        self.surf.is_v_periodic()
    }
    pub fn u_period(&self) -> Result<f64> {
        Ok(self.surf.u_period()?)
    }
    pub fn v_period(&self) -> Result<f64> {
        Ok(self.surf.v_period()?)
    }
    #[inline]
    pub fn first_u_parameter(&self) -> f64 {
        self.surf.first_u_parameter()
    }
    #[inline]
    pub fn last_u_parameter(&self) -> f64 {
        self.surf.last_u_parameter()
    }
    #[inline]
    pub fn first_v_parameter(&self) -> f64 {
        self.surf.first_v_parameter()
    }
    #[inline]
    pub fn last_v_parameter(&self) -> f64 {
        self.surf.last_v_parameter()
    }
    #[inline]
    fn identity(&self) -> bool {
        self.trsf.form() == TrsfForm::Identity
    }
    pub fn value(&self, u: f64, v: f64) -> Result<Pnt> {
        let p = self.surf.d0(u, v)?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    /// D1: (P, D1U, D1V).
    pub fn d1(&self, u: f64, v: f64) -> Result<(Pnt, Vec3, Vec3)> {
        let r = self.surf.d1(u, v)?;
        if self.identity() {
            return Ok((r.p, r.d1u, r.d1v));
        }
        Ok((r.p.transformed(&self.trsf), r.d1u.transformed(&self.trsf), r.d1v.transformed(&self.trsf)))
    }
    pub fn plane(&self) -> Result<Pln> {
        let p = self.surf.plane()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    pub fn cylinder(&self) -> Result<Cylinder> {
        let p = self.surf.cylinder()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    pub fn cone(&self) -> Result<Cone> {
        let p = self.surf.cone()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    pub fn sphere(&self) -> Result<Sphere> {
        let p = self.surf.sphere()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
    /// GeomAdaptor_TransformedSurface::transformedAdaptor(): the surface moved by the location (elementary surfaces
    /// through their gp form), on the same bounds.
    pub fn transformed_adaptor(&self) -> Result<GeomAdaptorSurface> {
        if self.identity() {
            return Ok(self.surf.clone());
        }
        use occt_geom::{ConicalSurface, CylindricalSurface, Plane, SphericalSurface, Surface, ToroidalSurface};
        let t = &self.trsf;
        let s: HSurface = match self.surf.get_type() {
            SurfaceType::Plane => std::sync::Arc::new(Surface::Plane(Plane::from_pln(&self.surf.plane()?.transformed(t)))),
            SurfaceType::Cylinder => {
                std::sync::Arc::new(Surface::Cylinder(CylindricalSurface::from_cylinder(&self.surf.cylinder()?.transformed(t))))
            }
            SurfaceType::Cone => std::sync::Arc::new(Surface::Cone(ConicalSurface::from_cone(&self.surf.cone()?.transformed(t)))),
            SurfaceType::Sphere => {
                std::sync::Arc::new(Surface::Sphere(SphericalSurface::from_sphere(&self.surf.sphere()?.transformed(t))))
            }
            SurfaceType::Torus => std::sync::Arc::new(Surface::Torus(ToroidalSurface::from_torus(&self.surf.torus()?.transformed(t)))),
            _ => {
                let g = self.surf.surface().ok_or(Error::NoSuchObject("BRepAdaptor_Surface: no surface"))?;
                std::sync::Arc::new(g.transformed(t)?)
            }
        };
        Ok(GeomAdaptorSurface::with_bounds(
            &s,
            self.surf.first_u_parameter(),
            self.surf.last_u_parameter(),
            self.surf.first_v_parameter(),
            self.surf.last_v_parameter(),
            self.surf.tolerance_u(),
            self.surf.tolerance_v(),
        )?)
    }
    pub fn torus(&self) -> Result<Torus> {
        let p = self.surf.torus()?;
        Ok(if self.identity() { p } else { p.transformed(&self.trsf) })
    }
}

/// BRepAdaptor_Curve2d(E, F): the pcurve of `e` on `f` in a Geom2dAdaptor_Curve on the pcurve's range. `None` when
/// the edge has no pcurve on the face (OCCT's adaptor is then empty: `Curve().IsNull()`).
pub fn brep_adaptor_curve2d(e: &Edge, f: &Face) -> Result<Option<Geom2dAdaptorCurve>> {
    let (c, first, last, _) = bt::curve_on_surface(e, f);
    match c {
        None => Ok(None),
        Some(c) => Ok(Some(curve2d_adaptor(&c, first, last)?)),
    }
}

/// Geom2dAdaptor_Curve(C, First, Last)
pub(crate) fn curve2d_adaptor(c: &HCurve2d, first: f64, last: f64) -> Result<Geom2dAdaptorCurve> {
    Ok(Geom2dAdaptorCurve::with_bounds(c, first, last)?)
}

/// Extrema_ExtPS on a BRepAdaptor_Surface (Initialize(S, U1, U2, V1, V2, Tol, Tol) then Perform(P)): the parameters
/// of the nearest extremum, None when not done or empty. Only the elementary surfaces are ported (occt-extrema).
pub(crate) fn ext_ps_brep(s: &BRepAdaptorSurface, p: &Pnt, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<Option<(f64, f64)>> {
    let ta = s.transformed_adaptor()?;
    let e = occt_extrema::ExtPS::with_bounds(p, &ta, u1, u2, v1, v2, tol, tol)?;
    if !e.is_done() {
        return Ok(None);
    }
    let n = e.nb_ext()?;
    if n == 0 {
        return Ok(None);
    }
    let mut best = REAL_LAST;
    let mut ind = 0;
    for i in 1..=n {
        let d = e.square_distance(i)?;
        if d < best {
            best = d;
            ind = i;
        }
    }
    if ind == 0 {
        return Ok(None);
    }
    Ok(Some(e.point(ind)?.parameter()))
}
