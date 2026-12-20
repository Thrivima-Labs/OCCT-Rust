//! BRepLib tolerance and range utilities (TKTopAlgo/BRepLib/BRepLib.cxx): CheckSameRange, UpdateTolerances (on
//! the input shape: the mutable-input path, no BRepTools_ReShape), UpdateInnerTolerances.
//!
//! Not ported: SameRange (GeomLib::SameRange), SameParameter, BuildCurve(s)3d (approximation), EncodeRegularity,
//! OrientClosedSolid, UpdateTolerances with a BRepTools_ReShape.

use crate::error::{Error, Result};
use occt_bnd::{brep_bnd_lib, BndBox};
use occt_brepadaptor::BRepAdaptorCurve;
use occt_geom::{GeomAdaptorSurface, GeomCurve, GeomSurface, Surface, SurfaceType};
use occt_geom::geom2d::GeomCurve2d;
use occt_gp::precision as prec;
use occt_math::poly::epsilon;
use occt_topo::brep::tool as bt;
use occt_topo::brep::CurveRepresentation;
use occt_topo::{
    top_exp, Builder, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, Shape, ShapeEnum, Vertex,
};
use std::collections::HashMap;

/// BRepLib::CheckSameRange(E, Tolerance): every geometric representation of the edge has the range of the first
/// one, within the tolerance.
pub fn check_same_range(e: &Edge, tol: f64) -> bool {
    let ts = e.tshape().expect("null edge");
    let te = ts.edge_data().expect("BRep_TEdge");
    let mut same = true;
    let mut first_time = true;
    let (mut cf, mut cl) = (0., 0.);
    for cr in &te.curves {
        if !same {
            break;
        }
        if let Some(g) = cr.gcurve() {
            if first_time {
                cf = g.first;
                cl = g.last;
                first_time = false;
            } else {
                same = (cf - g.first).abs() <= tol && (cl - g.last).abs() <= tol;
            }
        }
    }
    same
}

/// The tolerances to set, in the order shapes were first bound (the values do not depend on the order: each
/// shape's tolerance is set on its own).
#[derive(Default)]
struct ShToTol {
    keys: Vec<Shape>,
    map: HashMap<(usize, u64), (usize, f64)>,
}

impl ShToTol {
    fn key(s: &Shape) -> (usize, u64) {
        (s.tshape_addr(), s.location().hash_code())
    }
    fn bind(&mut self, s: &Shape, t: f64) {
        match self.map.get_mut(&Self::key(s)) {
            Some(e) => e.1 = t,
            None => {
                self.map.insert(Self::key(s), (self.keys.len(), t));
                self.keys.push(s.clone());
            }
        }
    }
    fn seek(&self, s: &Shape) -> Option<f64> {
        self.map.get(&Self::key(s)).map(|e| e.1)
    }
}

/// BRepLib::UpdateTolerances(S, verifyFaceTolerance) on the shape itself: edge tolerances raised to their faces',
/// vertex tolerances set to cover their edges' and every curve representation's end point (vertex tolerances
/// can go down); with `verify_face_tolerance`, face tolerances first reset from the surface kind and the face's
/// bounding box.
pub fn update_tolerances(s: &Shape, verify_face_tolerance: bool) -> Result<()> {
    let mut sh = ShToTol::default();
    let mut tol;
    if verify_face_tolerance {
        let mut ex = Explorer::find(s, ShapeEnum::Face);
        while ex.more() {
            let curf = Face::from_shape_unchecked(ex.current().clone());
            ex.next();
            let (surf, _) = bt::surface(&curf);
            let Some(mut surf) = surf else { continue };
            let mut ab = BndBox::new();
            brep_bnd_lib::add(curf.as_shape(), &mut ab, true)?;
            if let Surface::RectangularTrimmed(rt) = &*surf {
                surf = rt.basis_surface().clone();
            }
            let a = GeomAdaptorSurface::new(&surf)?;
            tol = match a.get_type() {
                SurfaceType::Plane | SurfaceType::Cylinder | SurfaceType::Cone => prec::confusion(),
                SurfaceType::Sphere | SurfaceType::Torus => prec::confusion() * 2.,
                _ => prec::confusion() * 4.,
            };
            if !ab.is_whole() {
                let (xmin, mut ymin, mut zmin, xmax, ymax, zmax) = ab.get().map_err(|_| Error::Construction("Bnd_Box is void"))?;
                let mut dmax = 1.;
                if !ab.is_open_x_min() && !ab.is_open_x_max() {
                    dmax = xmax - xmin;
                }
                if !ab.is_open_y_min() && !ab.is_open_y_max() {
                    ymin = ymax - ymin;
                }
                if !ab.is_open_z_min() && !ab.is_open_z_max() {
                    zmin = zmax - zmin;
                }
                if ymin > dmax {
                    dmax = ymin;
                }
                if zmin > dmax {
                    dmax = zmin;
                }
                tol *= dmax;
                if tol > 1. {
                    tol = 0.99;
                }
            }
            sh.bind(curf.as_shape(), tol);
        }
    }
    let mut parents = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut parents);
    for i in 1..=parents.extent() {
        tol = 0.;
        for ff in parents.find_from_index(i).iter() {
            let ftol = match sh.seek(ff) {
                Some(t) if verify_face_tolerance => t,
                _ => bt::tolerance_face(&Face::from_shape_unchecked(ff.clone())),
            };
            tol = tol.max(ftol);
        }
        let ek = Edge::from_shape_unchecked(parents.find_key(i).clone());
        if tol > bt::tolerance_edge(&ek) {
            sh.bind(ek.as_shape(), tol);
        }
    }
    const BIG_TOL: f64 = 1.0e10;
    let mut parents = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_unique_ancestors(s, ShapeEnum::Vertex, ShapeEnum::Edge, &mut parents, false);
    let mut initialized = std::collections::HashSet::new();
    for i in 1..=parents.extent() {
        tol = 0.;
        let v = Vertex::from_shape_unchecked(parents.find_key(i).clone());
        let apv = bt::pnt(&v);
        let mut max_dist: f64 = 0.;
        for es in parents.find_from_index(i).iter() {
            let e = Edge::from_shape_unchecked(es.clone());
            tol = tol.max(sh.seek(es).unwrap_or_else(|| bt::tolerance_edge(&e)));
            if tol > BIG_TOL || !bt::same_range(&e) {
                continue;
            }
            let par = bt::parameter(&v, &e)?;
            let ts = e.tshape().expect("edge");
            let te = ts.edge_data().expect("BRep_TEdge");
            let eloc = e.location();
            for cr in &te.curves {
                let l = eloc.multiplied(cr.location());
                let tr = l.transformation();
                let mut upd = |p: occt_gp::Pnt| {
                    let d = p.transformed(tr).square_distance(&apv);
                    if d > max_dist {
                        max_dist = d;
                    }
                };
                match cr {
                    CurveRepresentation::Curve3D { curve: Some(c), .. } => upd(c.d0(par)?),
                    CurveRepresentation::CurveOnSurface { pcurve, surface, .. } => {
                        let su = surface.as_ref().ok_or(Error::NullObject("BRep_CurveOnSurface surface"))?;
                        let p2 = pcurve.d0(par)?;
                        upd(su.d0(p2.x(), p2.y())?);
                    }
                    CurveRepresentation::CurveOnClosedSurface { pcurve, pcurve2, surface, .. } => {
                        let su = surface.as_ref().ok_or(Error::NullObject("BRep_CurveOnSurface surface"))?;
                        let p2 = pcurve.d0(par)?;
                        upd(su.d0(p2.x(), p2.y())?);
                        let p2 = pcurve2.d0(par)?;
                        upd(su.d0(p2.x(), p2.y())?);
                    }
                    _ => {}
                }
            }
        }
        tol = tol.max(max_dist.sqrt());
        tol += 2. * epsilon(tol);
        let avtol = bt::tolerance_vertex(&v);
        let upd_tol = tol > avtol;
        let to_add = verify_face_tolerance && initialized.insert(v.tshape_addr()) && avtol != tol;
        if upd_tol || to_add {
            sh.bind(v.as_shape(), tol);
        }
    }
    // UpdShTol on the input (IsMutableInput): faces and edges through the builder, vertices forced.
    let b = Builder;
    for k in &sh.keys {
        let t = sh.seek(k).expect("bound");
        match k.shape_type() {
            ShapeEnum::Face => b.update_face_tol(&Face::from_shape_unchecked(k.clone()), t)?,
            ShapeEnum::Edge => b.update_edge_tol(&Edge::from_shape_unchecked(k.clone()), t)?,
            ShapeEnum::Vertex => {
                let ts = k.tshape().expect("vertex");
                ts.vertex_data_mut().expect("BRep_TVertex").tolerance = t;
                ts.set_modified(true);
            }
            _ => {}
        }
    }
    Ok(())
}

/// BRepLib::UpdateInnerTolerances(S): each edge's tolerance raised to the largest distance between its 3D curve
/// and its curves on its faces (23 samples when SameParameter, the ends otherwise), vertex tolerances raised to
/// the distances to those curves' ends.
pub fn update_inner_tolerances(s: &Shape) -> Result<()> {
    let mut efmap = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(s, ShapeEnum::Edge, ShapeEnum::Face, &mut efmap);
    let bb = Builder;
    for i in 1..=efmap.extent() {
        let e = Edge::from_shape_unchecked(efmap.find_key(i).clone());
        if !bt::is_geometric_edge(&e) {
            continue;
        }
        let (v1, v2) = top_exp::vertices(&e, false);
        let (fpar, lpar) = bt::range(&e);
        let hc = BRepAdaptorCurve::new(&e)?;
        let p1 = if v1.is_null() { occt_gp::Pnt::default() } else { bt::pnt(&v1) };
        let p2 = if v2.is_null() { occt_gp::Pnt::default() } else { bt::pnt(&v2) };
        let faces = efmap.find_from_index(i);
        if !bt::degenerated(&e) && !faces.is_empty() {
            let mut reps = Vec::new();
            for f in faces.iter() {
                reps.push(BRepAdaptorCurve::on_face(&e, &Face::from_shape_unchecked(f.clone()))?);
            }
            let sp = bt::same_parameter(&e);
            let nb = if sp { 23 } else { 2 };
            let delta = (lpar - fpar) / (nb - 1) as f64;
            let mut max_dist: f64 = 0.;
            for r in &reps {
                for k in 0..=nb {
                    let pc = if k == nb { lpar } else { fpar + k as f64 * delta };
                    let center = hc.d0(pc)?;
                    let pon = if sp {
                        pc
                    } else if k == 0 {
                        r.first_parameter()
                    } else {
                        r.last_parameter()
                    };
                    let ap = r.d0(pon)?;
                    let mut d = center.distance(&ap);
                    d += 2. * epsilon(d);
                    if d > max_dist {
                        max_dist = d;
                    }
                    if k == 0 && !v1.is_null() {
                        let mut d1 = p1.distance(&ap);
                        d1 += 2. * epsilon(d1);
                        bb.update_vertex_tol(&v1, d1)?;
                    }
                    if k == nb && !v2.is_null() {
                        let mut d2 = p2.distance(&ap);
                        d2 += 2. * epsilon(d2);
                        bb.update_vertex_tol(&v2, d2)?;
                    }
                }
            }
            bb.update_edge_tol(&e, max_dist)?;
        }
        let tol_edge = bt::tolerance_edge(&e);
        if !v1.is_null() {
            let mut d1 = p1.distance(&hc.d0(fpar)?);
            d1 += 2. * epsilon(d1);
            bb.update_vertex_tol(&v1, d1.max(tol_edge))?;
        }
        if !v2.is_null() {
            let mut d2 = p2.distance(&hc.d0(lpar)?);
            d2 += 2. * epsilon(d2);
            bb.update_vertex_tol(&v2, d2.max(tol_edge))?;
        }
    }
    Ok(())
}
