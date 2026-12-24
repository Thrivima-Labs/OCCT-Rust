//! Geom_OffsetSurface::UIso / VIso without a direct representation (an offset of a surface of revolution):
//! the AdvApprox B-spline follows the offset surface's iso to Precision::Approximation.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_approx2::offset_iso::{u_iso, v_iso};
use occt_geom::{
    Curve, Ellipse, GeomCurve, GeomSurface, OffsetSurface, Surface, SurfaceOfRevolution,
};
use occt_gp::{gp, Ax2, Dir, Pnt};

#[test]
fn isos_of_an_offset_surface_of_revolution() {
    let ell = Ellipse::new(
        Ax2::new(Pnt::new(6.0, 0.0, 0.0), Dir::DY, Dir::DZ).unwrap(),
        5.0,
        3.0,
    )
    .unwrap();
    let rev = Surface::Revolution(SurfaceOfRevolution::new(
        Arc::new(Curve::Ellipse(ell)),
        &gp::OZ,
    ));
    let off = Surface::Offset(OffsetSurface::new(Arc::new(rev), -0.75, false).unwrap());
    assert!(off.u_iso(1.0).is_err(), "occt-geom alone has no iso here");
    for u in [0.0, 1.0, 4.0] {
        let c = u_iso(&off, u).unwrap();
        for k in 0..=40 {
            let v =
                c.first_parameter() + (c.last_parameter() - c.first_parameter()) * k as f64 / 40.0;
            let d = c.value(v).unwrap().distance(&off.value(u, v).unwrap());
            assert!(d <= 1e-6, "UIso({u}) at v = {v}: {d}");
        }
    }
    for v in [0.3, PI / 2.0, 2.5] {
        let c = v_iso(&off, v).unwrap();
        for k in 0..=40 {
            let u =
                c.first_parameter() + (c.last_parameter() - c.first_parameter()) * k as f64 / 40.0;
            let d = c.value(u).unwrap().distance(&off.value(u, v).unwrap());
            assert!(d <= 1e-6, "VIso({v}) at u = {u}: {d}");
        }
    }
}
