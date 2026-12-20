//! BRepTools_Modification (the interface BRepTools_Modifier calls) and two of its subclasses:
//! BRepTools_TrsfModification and BRepTools_CopyModification.
//!
//! Mesh data (Poly_Triangulation / Poly_Polygon*) is not ported in occt-topo: NewTriangulation, NewPolygon and
//! NewPolygonOnTriangulation always answer `false` here, which is what OCCT answers for shapes without a mesh.

use std::sync::Arc;

use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, TrimmedCurve2d};
use occt_geom::{GeomAdaptorSurface, GeomCurve, GeomSurface, HCurve, HSurface, SurfaceType};
use occt_gp::{precision, Pnt, Trsf, TrsfForm};
use occt_topo::brep::tool as bt;
use occt_topo::brep::Continuity;
use occt_topo::{Edge, Face, Location, Orientation, Vertex};

use super::gtransform::gtransform;
use crate::{Error, Result};

/// NewSurface's answer: (surface, location, tolerance, RevWires, RevFace).
pub struct NewSurface {
    pub surface: Option<HSurface>,
    pub loc: Location,
    pub tol: f64,
    pub rev_wires: bool,
    pub rev_face: bool,
}

/// BRepTools_Modification: `Ok(None)` is `false` (no new geometry).
pub trait Modification {
    fn new_surface(&self, f: &Face) -> Result<Option<NewSurface>>;
    /// (curve, location, tolerance); the curve may be null.
    fn new_curve(&self, e: &Edge) -> Result<Option<(Option<HCurve>, Location, f64)>>;
    fn new_point(&self, v: &Vertex) -> Result<Option<(Pnt, f64)>>;
    /// (pcurve, tolerance). `new_f` is None for OCCT's null TopoDS_Face.
    fn new_curve2d(&self, e: &Edge, f: &Face, new_e: &Edge, new_f: Option<&Face>) -> Result<Option<(Option<HCurve2d>, f64)>>;
    /// (parameter, tolerance).
    fn new_parameter(&self, v: &Vertex, e: &Edge) -> Result<Option<(f64, f64)>>;
    fn continuity(&self, e: &Edge, f1: &Face, f2: &Face, new_e: &Edge, new_f1: &Face, new_f2: &Face) -> Result<Continuity>;
}

/// representationTransformation (anonymous namespace of BRepTools_TrsfModification.cxx).
fn representation(t: &Trsf, src: &Location, dst: &Location) -> Result<Trsf> {
    if src.is_identity() && dst.is_identity() {
        return Ok(*t);
    }
    Ok(dst.transformation().inverted()? * *t * *src.transformation())
}

/// BRepTools_TrsfModification (without mesh copying: IsCopyMesh is meaningless without meshes).
pub struct TrsfModification {
    pub trsf: Trsf,
}

impl TrsfModification {
    pub fn new(t: &Trsf) -> Self {
        TrsfModification { trsf: *t }
    }
    fn ascale(&self) -> f64 {
        self.trsf.scale_factor().abs()
    }
}

impl Modification for TrsfModification {
    fn new_surface(&self, f: &Face) -> Result<Option<NewSurface>> {
        let (s, l) = bt::surface(f);
        let s = match s {
            Some(s) => s,
            None => return Ok(None),
        };
        let mut tol = bt::tolerance_face(f);
        tol *= self.ascale();
        let rev_face = self.trsf.is_negative();
        let lt = representation(&self.trsf, &l, &l)?;
        let s = Arc::new(s.transformed(&lt)?);
        Ok(Some(NewSurface { surface: Some(s), loc: l, tol, rev_wires: false, rev_face }))
    }
    fn new_curve(&self, e: &Edge) -> Result<Option<(Option<HCurve>, Location, f64)>> {
        let (c, l, _, _) = bt::curve(e);
        let mut tol = bt::tolerance_edge(e);
        tol *= self.ascale();
        let c = match c {
            Some(c) => {
                let lt = representation(&self.trsf, &l, &l)?;
                Some(Arc::new(c.transformed(&lt)?))
            }
            None => None,
        };
        Ok(Some((c, l, tol)))
    }
    fn new_point(&self, v: &Vertex) -> Result<Option<(Pnt, f64)>> {
        let mut p = bt::pnt(v);
        let mut tol = bt::tolerance_vertex(v);
        tol *= self.ascale();
        p.transform(&self.trsf);
        Ok(Some((p, tol)))
    }
    fn new_curve2d(&self, e: &Edge, f: &Face, _: &Edge, _: Option<&Face>) -> Result<Option<(Option<HCurve2d>, f64)>> {
        let mut tol = bt::tolerance_edge(e);
        let scale = self.trsf.scale_factor();
        tol *= scale.abs();
        let (s, loc) = bt::surface(f);
        let s = match s {
            Some(s) => s,
            None => return Ok(None),
        };
        if GeomAdaptorSurface::new(&s)?.get_type() == SurfaceType::Plane {
            return Ok(None);
        }
        let (newc, mut fp, mut lp, _) = bt::curve_on_surface(e, f);
        let mut newc = match newc {
            Some(c) => c,
            None => return Ok(None),
        };
        if let Curve2d::Trimmed(tc) = newc.as_ref() {
            newc = tc.basis_curve().clone();
        }
        let (fc, lc) = (newc.first_parameter(), newc.last_parameter());
        if !newc.is_periodic() {
            let pc = precision::p_confusion();
            if fc - fp > pc {
                fp = fc;
            }
            if lp - lc > pc {
                lp = lc;
            }
            if (lp - fp).abs() < pc {
                if (fp - fc).abs() < pc && !precision::is_infinite(lc) {
                    lp = lc;
                } else if !precision::is_infinite(fc) {
                    fp = fc;
                }
            }
        }
        let (mut newf, mut newl) = (fp, lp);
        if scale.abs() != 1.0 {
            newc = Arc::new(Curve2d::Trimmed(TrimmedCurve2d::with_defaults(newc, fp, lp)?));
            let lt = representation(&self.trsf, &loc, &loc)?;
            let gtrsf = s.parametric_transformation(&lt);
            if gtrsf.form() != TrsfForm::Identity {
                newc = match gtransform(&newc, &gtrsf)? {
                    Some(c) => c,
                    None => return Err(Error::Domain("TrsfModification:Error in NewCurve2d")),
                };
                newf = newc.first_parameter();
                newl = newc.last_parameter();
            }
        }
        let (v1, v2) = occt_topo::top_exp::vertices(e, false);
        let efor = e.oriented(Orientation::Forward);
        if let Some((p, _)) = self.new_parameter(&v1, &efor)? {
            fp = p;
        }
        if let Some((p, _)) = self.new_parameter(&v2, &efor)? {
            lp = p;
        }
        let c = occt_approx2::geomlib::same_range(precision::p_confusion(), &newc, newf, newl, fp, lp)?;
        Ok(Some((c, tol)))
    }
    fn new_parameter(&self, v: &Vertex, e: &Edge) -> Result<Option<(f64, f64)>> {
        if v.is_null() {
            return Ok(None);
        }
        let mut tol = bt::tolerance_vertex(v);
        tol *= self.ascale();
        let mut p = bt::parameter(v, e)?;
        let (c, loc, _, _) = bt::curve(e);
        if let Some(c) = c {
            let lt = representation(&self.trsf, &loc, &loc)?;
            p = c.transformed_parameter(p, &lt);
        }
        Ok(Some((p, tol)))
    }
    fn continuity(&self, e: &Edge, f1: &Face, f2: &Face, _: &Edge, _: &Face, _: &Face) -> Result<Continuity> {
        Ok(bt::continuity_faces(e, f1, f2))
    }
}

/// BRepTools_CopyModification (copyMesh has nothing to copy without meshes).
pub struct CopyModification {
    pub copy_geom: bool,
}

impl Modification for CopyModification {
    fn new_surface(&self, f: &Face) -> Result<Option<NewSurface>> {
        let (s, loc) = bt::surface(f);
        let tol = bt::tolerance_face(f);
        let s = match s {
            Some(s) if self.copy_geom => Some(Arc::new((*s).clone())),
            s => s,
        };
        Ok(Some(NewSurface { surface: s, loc, tol, rev_wires: false, rev_face: false }))
    }
    fn new_curve(&self, e: &Edge) -> Result<Option<(Option<HCurve>, Location, f64)>> {
        let (c, loc, _, _) = bt::curve(e);
        let tol = bt::tolerance_edge(e);
        let c = match c {
            Some(c) if self.copy_geom => Some(Arc::new((*c).clone())),
            c => c,
        };
        Ok(Some((c, loc, tol)))
    }
    fn new_point(&self, v: &Vertex) -> Result<Option<(Pnt, f64)>> {
        Ok(Some((bt::pnt(v), bt::tolerance_vertex(v))))
    }
    fn new_curve2d(&self, e: &Edge, f: &Face, _: &Edge, _: Option<&Face>) -> Result<Option<(Option<HCurve2d>, f64)>> {
        let tol = bt::tolerance_edge(e);
        let (c, _, _, _) = bt::curve_on_surface(e, f);
        let c = match c {
            Some(c) if self.copy_geom => Some(Arc::new((*c).clone())),
            c => c,
        };
        Ok(Some((c, tol)))
    }
    fn new_parameter(&self, v: &Vertex, e: &Edge) -> Result<Option<(f64, f64)>> {
        if v.is_null() {
            return Ok(None);
        }
        Ok(Some((bt::parameter(v, e)?, bt::tolerance_vertex(v))))
    }
    fn continuity(&self, e: &Edge, f1: &Face, f2: &Face, _: &Edge, _: &Face, _: &Face) -> Result<Continuity> {
        Ok(bt::continuity_faces(e, f1, f2))
    }
}

