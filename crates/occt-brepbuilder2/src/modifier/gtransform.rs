//! GeomLib::GTransform (GeomLib.cxx) for 2D curves: a curve under a gp_GTrsf2d (the parametric transformation of
//! a surface under a 3D transformation). Not in occt-approx2's GeomLib (its follow-up list); ported here for
//! BRepTools_TrsfModification::NewCurve2d.

use std::sync::Arc;

use occt_convert::ParameterisationType;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, TrimmedCurve2d};
use occt_gp::{elclib, Dir2d, GTrsf2d, Pnt2d, TrsfForm, Vec2d};

use crate::Result;

/// GeomLib::GTransform(Curve, GTrsf): `None` is OCCT's null handle (offset curves, parabolas and hyperbolas
/// under a non-similarity).
pub fn gtransform(curve: &HCurve2d, g: &GTrsf2d) -> Result<Option<HCurve2d>> {
    if g.form() != TrsfForm::Other {
        return Ok(Some(Arc::new(curve.transformed(&g.trsf2d()?)?)));
    }
    match curve.as_ref() {
        Curve2d::Trimmed(t) => {
            let basis = t.basis_curve();
            match basis.as_ref() {
                Curve2d::BSpline(_) | Curve2d::Bezier(_) => {
                    let (u1, u2) = (t.first_parameter(), t.last_parameter());
                    match gtransform(basis, g)? {
                        Some(b) => Ok(Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::with_defaults(b, u1, u2)?)))),
                        // OCCT: Geom2d_TrimmedCurve on a null basis raises Standard_ConstructionError
                        None => Err(crate::Error::Construction("Geom2d_TrimmedCurve")),
                    }
                }
                Curve2d::Line(_) => {
                    let l = match gtransform(basis, g)? {
                        Some(l) => l,
                        None => return Ok(None),
                    };
                    let lin = match l.as_ref() {
                        Curve2d::Line(l) => l.lin2d(),
                        _ => unreachable!(),
                    };
                    let mut p1 = t.start_point()?;
                    let mut p2 = t.end_point()?;
                    p1 = Pnt2d(g.transformed(p1.xy()));
                    p2 = Pnt2d(g.transformed(p2.xy()));
                    let u1 = elclib::parameter_lin2d(&lin, &p1);
                    let u2 = elclib::parameter_lin2d(&lin, &p2);
                    Ok(Some(Arc::new(Curve2d::Trimmed(TrimmedCurve2d::with_defaults(l, u1, u2)?))))
                }
                Curve2d::Circle(_) | Curve2d::Ellipse(_) | Curve2d::Parabola(_) | Curve2d::Hyperbola(_) => {
                    let bs = occt_convert::geom2d_convert::curve_to_bspline_curve(curve, ParameterisationType::TgtThetaOver2)?;
                    gtransform(&Arc::new(Curve2d::BSpline(bs)), g)
                }
                _ => Ok(None),
            }
        }
        Curve2d::Line(l0) => {
            let mut l = *l0;
            let lin = l.lin2d();
            let mut p = *lin.location();
            let mut pp = l.d0(10.0)?;
            p = Pnt2d(g.transformed(p.xy()));
            pp = Pnt2d(g.transformed(pp.xy()));
            l.set_location(p);
            let v = Vec2d::from_points(&p, &pp);
            l.set_direction(Dir2d::from_vec(&v)?);
            Ok(Some(Arc::new(Curve2d::Line(l))))
        }
        Curve2d::Bezier(b) => {
            let mut c = b.clone();
            let poles = c.poles();
            for (i, p) in poles.iter().enumerate() {
                c.set_pole(i as i32 + 1, Pnt2d(g.transformed(p.xy())))?;
            }
            Ok(Some(Arc::new(Curve2d::Bezier(c))))
        }
        Curve2d::BSpline(b) => {
            let mut c = b.clone();
            let poles = c.poles();
            for (i, p) in poles.iter().enumerate() {
                c.set_pole(i as i32 + 1, Pnt2d(g.transformed(p.xy())))?;
            }
            Ok(Some(Arc::new(Curve2d::BSpline(c))))
        }
        Curve2d::Circle(_) | Curve2d::Ellipse(_) => {
            let bs = occt_convert::geom2d_convert::curve_to_bspline_curve(curve, ParameterisationType::TgtThetaOver2)?;
            gtransform(&Arc::new(Curve2d::BSpline(bs)), g)
        }
        Curve2d::Parabola(_) | Curve2d::Hyperbola(_) | Curve2d::Offset(_) => Ok(None),
    }
}
