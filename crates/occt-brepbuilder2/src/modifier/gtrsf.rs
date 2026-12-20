//! BRepTools_GTrsfModification (TKBRep/BRepTools/BRepTools_GTrsfModification.cxx): a general affine map applied to
//! the poles of B-spline and Bezier geometry (other surface and curve types raise Standard_NoSuchObject: the shape
//! must go through NurbsConvert first, as BRepBuilderAPI_GTransform does). Meshes are not ported (see
//! modification.rs).

use std::sync::Arc;

use occt_geom::geom2d::{Curve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{Curve, HCurve, HSurface, Surface, TrimmedCurve};
use occt_gp::{GTrsf, Mat, Pnt};
use occt_topo::brep::tool as bt;
use occt_topo::brep::Continuity;
use occt_topo::{Edge, Face, Location, Vertex};

use super::modification::{Modification, NewSurface};
use crate::gcpnts::tangential::cmax;
use crate::{Error, Result};

/// vectorialPart: the 3x3 linear part through gp_GTrsf::Value (the scale folded in).
fn vectorial_part(t: &GTrsf) -> Result<Mat> {
    let mut m = Mat::default();
    for r in 1..=3 {
        for c in 1..=3 {
            m.set_value(r, c, t.value(r, c)?)?;
        }
    }
    Ok(m)
}

/// maxAbsCoefficient: std::max over the 9 absolute values (initializer-list max keeps the first of equal values).
fn max_abs_coefficient(m: &Mat) -> Result<f64> {
    let mut best = m.value(1, 1)?.abs();
    for r in 1..=3 {
        for c in 1..=3 {
            if r == 1 && c == 1 {
                continue;
            }
            best = cmax(best, m.value(r, c)?.abs());
        }
    }
    Ok(best)
}

fn normalized_determinant(m: &Mat, scale: f64) -> Result<f64> {
    if scale == 0.0 {
        return Ok(m.determinant());
    }
    let mut n = Mat::default();
    for r in 1..=3 {
        for c in 1..=3 {
            n.set_value(r, c, m.value(r, c)? / scale)?;
        }
    }
    Ok(n.determinant())
}

fn transformed_pole(t: &GTrsf, p: Pnt) -> Pnt {
    let mut c = p.xyz();
    t.transforms(&mut c);
    Pnt(c)
}

pub struct GTrsfModification {
    pub gtrsf: GTrsf,
}

impl GTrsfModification {
    pub fn new(t: &GTrsf) -> Self {
        GTrsfModification { gtrsf: *t }
    }
    fn scale(&self) -> Result<f64> {
        max_abs_coefficient(&vectorial_part(&self.gtrsf)?)
    }
}

impl Modification for GTrsfModification {
    fn new_surface(&self, f: &Face) -> Result<Option<NewSurface>> {
        let (s, l) = bt::surface(f);
        let Some(s) = s else { return Ok(None) };
        let linear = vectorial_part(&self.gtrsf)?;
        let scale = max_abs_coefficient(&linear)?;
        let tol = bt::tolerance_face(f) * scale;
        let rev_face = normalized_determinant(&linear, scale)? < 0.0;
        let mut s: Surface = s.transformed(l.transformation())?;
        match &mut s {
            Surface::BSpline(b) => {
                for i in 1..=b.nb_u_poles() {
                    for j in 1..=b.nb_v_poles() {
                        let p = transformed_pole(&self.gtrsf, b.pole(i, j)?);
                        b.set_pole(i, j, p);
                    }
                }
            }
            Surface::Bezier(b) => {
                for i in 1..=b.nb_u_poles() {
                    for j in 1..=b.nb_v_poles() {
                        let p = transformed_pole(&self.gtrsf, b.pole(i, j)?);
                        b.set_pole(i, j, p)?;
                    }
                }
            }
            _ => return Err(Error::NoSuchObject("BRepTools_GTrsfModification : Pb no BSpline/Bezier Type Surface")),
        }
        let s: HSurface = Arc::new(s);
        Ok(Some(NewSurface { surface: Some(s), loc: Location::default(), tol, rev_wires: false, rev_face }))
    }

    fn new_curve(&self, e: &Edge) -> Result<Option<(Option<HCurve>, Location, f64)>> {
        let tol = bt::tolerance_edge(e) * self.scale()?;
        let (c, l, f, la) = bt::curve(e);
        let c = match c {
            None => None,
            Some(c) => {
                let mut c: Curve = c.transformed(l.transformation())?;
                match &mut c {
                    Curve::BSpline(b) => {
                        for i in 1..=b.nb_poles() {
                            let p = transformed_pole(&self.gtrsf, b.pole(i)?);
                            b.set_pole(i, p)?;
                        }
                    }
                    Curve::Bezier(b) => {
                        for i in 1..=b.nb_poles() {
                            let p = transformed_pole(&self.gtrsf, b.pole(i)?);
                            b.set_pole(i, p)?;
                        }
                    }
                    _ => return Err(Error::NoSuchObject("BRepTools_GTrsfModification : Pb no BSpline/Bezier Type Curve")),
                }
                let t = TrimmedCurve::new(Arc::new(c), f, la, true, true)?;
                Some(Arc::new(Curve::Trimmed(t)))
            }
        };
        let some = c.is_some();
        Ok(some.then_some((c, Location::default(), tol)))
    }

    fn new_point(&self, v: &Vertex) -> Result<Option<(Pnt, f64)>> {
        let p = bt::pnt(v);
        let tol = bt::tolerance_vertex(v) * self.scale()?;
        Ok(Some((transformed_pole(&self.gtrsf, p), tol)))
    }

    fn new_curve2d(&self, e: &Edge, f: &Face, _: &Edge, _: Option<&Face>) -> Result<Option<(Option<HCurve2d>, f64)>> {
        let tol = bt::tolerance_edge(e) * self.scale()?;
        let (c, fp, lp, _) = bt::curve_on_surface(e, f);
        let Some(c) = c else { return Ok(None) };
        let t = TrimmedCurve2d::new(c, fp, lp, true, true)?;
        Ok(Some((Some(Arc::new(Curve2d::Trimmed(t))), tol)))
    }

    fn new_parameter(&self, v: &Vertex, e: &Edge) -> Result<Option<(f64, f64)>> {
        let tol = bt::tolerance_vertex(v) * self.scale()?;
        let p = bt::parameter(v, e)?;
        Ok(Some((p, tol)))
    }

    fn continuity(&self, e: &Edge, f1: &Face, f2: &Face, _: &Edge, _: &Face, _: &Face) -> Result<Continuity> {
        Ok(bt::continuity_faces(e, f1, f2))
    }
}
