//! BndLib_AddSurface::Add / AddOptimal (GeomBndLib_Surface) on the elementary surfaces against
//! goldens/bnd_surf.json (oracle/bnd_surf.cpp).
mod common;
use common::*;
use occt_bnd::geom_bnd_surface as g;
use occt_geom::*;
use occt_gp::Ax3;
use std::sync::Arc;

#[test]
fn bnd_surf() {
    run("bnd_surf", 0, |op, rd| {
        let mut b = rd.box3();
        let (mode, u1, u2, v1, v2, t) = (rd.n(), rd.n(), rd.n(), rd.n(), rd.n(), rd.n());
        let (load, lu1, lu2, lv1, lv2) = (rd.n(), rd.n(), rd.n(), rd.n(), rd.n());
        let (trimmed, tu1, tu2, tv1, tv2) = (rd.n(), rd.n(), rd.n(), rd.n(), rd.n());
        let kind = rd.k();
        let (p, n, x, y) = (rd.pnt(), rd.dir(), rd.dir(), rd.dir());
        let a = Ax3::from_parts_unchecked(p, n, x, y);
        let (r1, r2) = (rd.n(), rd.n());
        let s: Surface = match kind {
            0 => Surface::Plane(Plane::new(a)),
            1 => Surface::Cylinder(CylindricalSurface::new(a, r1).unwrap()),
            2 => Surface::Cone(ConicalSurface::new(a, r2, r1).unwrap()),
            3 => Surface::Sphere(SphericalSurface::new(a, r1).unwrap()),
            _ => Surface::Torus(ToroidalSurface::new(a, r1, r2).unwrap()),
        };
        let mut h: HSurface = Arc::new(s);
        if trimmed != 0.0 {
            h = Arc::new(Surface::RectangularTrimmed(RectangularTrimmedSurface::new(h, tu1, tu2, tv1, tv2, true, true).unwrap()));
        }
        let ga = if load != 0.0 { GeomAdaptorSurface::with_bounds(&h, lu1, lu2, lv1, lv2, 0., 0.) } else { GeomAdaptorSurface::new(&h) }.unwrap();
        let r = match (op, mode == 0.0) {
            ("add", true) => g::add_surface(&ga, t, &mut b),
            ("add", false) => g::add_surface_range(&ga, u1, u2, v1, v2, t, &mut b),
            ("addopt", true) => g::add_surface_optimal(&ga, t, &mut b),
            ("addopt", false) => g::add_surface_optimal_range(&ga, u1, u2, v1, v2, t, &mut b),
            (o, _) => panic!("{o}"),
        };
        r.map_err(|_| ())?;
        let mut v = Vec::new();
        raw3(&mut v, &b);
        Ok(v)
    });
}
