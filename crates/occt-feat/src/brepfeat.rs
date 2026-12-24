//! Port of the parts of OCCT 8.0.2 `ModelingAlgorithms/TKFeat/BRepFeat/BRepFeat.cxx` that BRepFeat_MakePrism uses:
//! ParametricBarycenter, ParametricMinMax, FaceUntil and Tool.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::sync::Arc;

use occt_bnd::BndBox;
use occt_brepbuilder::MakeFace;
use occt_extrema::ExtPC;
use occt_geom::{Curve, GeomAdaptorCurve, GeomCurve, HCurve, HSurface, Line, RectangularTrimmedSurface, Surface};
use occt_gp::{elslib, precision, Pnt};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Explorer, Face, MapOfShape, Orientation, Shape, ShapeEnum, Solid, Vertex};

use crate::locope::{build_shape, CSIntersector, PrismCurve};
use crate::{Error, Result};

/// BRepFeat.cxx NECHANTBARYC
const NECHANTBARYC: i32 = 11;

/// RealFirst() / RealLast()
pub(crate) const REAL_FIRST: f64 = -f64::MAX;
pub(crate) const REAL_LAST: f64 = f64::MAX;

/// The points BRepFeat projects on a curve: NECHANTBARYC - 1 inside every edge, then the vertices.
fn for_each_sample(s: &Shape, mut f: impl FnMut(Pnt, bool) -> Result<()>) -> Result<()> {
    let mut seen = MapOfShape::new();
    let mut exp = Explorer::find(s, ShapeEnum::Edge);
    while exp.more() {
        let es = exp.current().clone();
        exp.next();
        if !seen.add(&es) {
            continue;
        }
        let e = Edge::from_shape_unchecked(es);
        if !bt::degenerated(&e) {
            let (c, first, last) = bt::curve_transformed(&e)?;
            let c = c.ok_or(Error::NotDone("BRepFeat: an edge without a 3D curve"))?;
            for i in 1..NECHANTBARYC {
                let prm = ((NECHANTBARYC - i) as f64 * first + i as f64 * last) / NECHANTBARYC as f64;
                f(c.value(prm)?, false)?;
            }
        }
    }
    let mut exp = Explorer::find(s, ShapeEnum::Vertex);
    while exp.more() {
        if seen.add(exp.current()) {
            f(bt::pnt(&Vertex::from_shape_unchecked(exp.current().clone())), true)?;
        }
        exp.next();
    }
    Ok(())
}

/// Extrema_ExtPC on the curve, initialized on its range (TolF = 1e-10).
struct CurveProjector {
    adaptor: GeomAdaptorCurve,
    first: f64,
    last: f64,
}

impl CurveProjector {
    fn new(cc: &PrismCurve) -> Result<CurveProjector> {
        let hc: HCurve = Arc::new(Curve::Line(Line::from_lin(&cc.lin)));
        let adaptor = if cc.first <= -precision::infinite() && cc.last >= precision::infinite() {
            GeomAdaptorCurve::new(&hc)?
        } else {
            GeomAdaptorCurve::with_bounds(&hc, cc.first, cc.last)?
        };
        Ok(CurveProjector { adaptor, first: cc.first, last: cc.last })
    }

    /// The parameter of the nearest extremum (the first of equal ones), if any.
    fn nearest(&self, p: &Pnt) -> Result<Option<f64>> {
        let mut extpc = ExtPC::initialized(&self.adaptor, self.first, self.last, 1.0e-10)?;
        extpc.perform(p)?;
        if extpc.is_done() && extpc.nb_ext()? >= 1 {
            let mut dist2_min = extpc.square_distance(1)?;
            let mut kmin = 1;
            for k in 2..=extpc.nb_ext()? {
                let d = extpc.square_distance(k)?;
                if d < dist2_min {
                    dist2_min = d;
                    kmin = k;
                }
            }
            return Ok(Some(extpc.point(kmin)?.parameter()));
        }
        Ok(None)
    }
}

/// BRepFeat::ParametricBarycenter(S, CC). As in OCCT, a vertex counts in the divisor but adds no parameter.
pub fn parametric_barycenter(s: &Shape, cc: &PrismCurve) -> Result<f64> {
    let proj = CurveProjector::new(cc)?;
    let mut parbar = 0.0;
    let mut nbp = 0i32;
    for_each_sample(s, |p, is_vertex| {
        if let Some(prm) = proj.nearest(&p)? {
            nbp += 1;
            if !is_vertex {
                parbar += prm;
            }
        }
        Ok(())
    })?;
    Ok(parbar / nbp as f64)
}

/// What BRepFeat::ParametricMinMax returns.
#[derive(Clone, Copy, Debug)]
pub struct MinMax {
    /// prmin / prmax: the first and last intersections of the curve with S (RealLast / RealFirst when none)
    pub prmin: f64,
    pub prmax: f64,
    /// prbmin / prbmax: the range of the projections of the sample points of S on the curve
    pub prbmin: f64,
    pub prbmax: f64,
    /// flag: whether the curve meets S
    pub flag: bool,
}

/// BRepFeat::ParametricMinMax(S, CC, prmin, prmax, prbmin, prbmax, flag, theOri)
pub fn parametric_min_max(s: &Shape, cc: &PrismCurve, the_ori: bool) -> Result<MinMax> {
    let mut asi = CSIntersector::new(s);
    asi.perform(std::slice::from_ref(cc))?;
    let (prmin, prmax, flag);
    if asi.is_done() && asi.nb_points(1) >= 1 {
        let p1 = asi.point(1, 1).parameter;
        let pn = asi.point(1, asi.nb_points(1)).parameter;
        if !the_ori {
            prmin = p1.min(pn);
            prmax = p1.max(pn);
        } else if asi.point(1, 1).orientation == Orientation::Forward {
            prmin = p1;
            prmax = pn;
        } else {
            prmax = p1;
            prmin = pn;
        }
        flag = true;
    } else {
        prmax = REAL_FIRST;
        prmin = REAL_LAST;
        flag = false;
    }
    let proj = CurveProjector::new(cc)?;
    let mut prbmin = REAL_LAST;
    let mut prbmax = REAL_FIRST;
    for_each_sample(s, |p, _| {
        if let Some(prmp) = proj.nearest(&p)? {
            if prmp <= prbmin {
                prbmin = prmp;
            }
            if prmp >= prbmax {
                prbmax = prmp;
            }
        }
        Ok(())
    })?;
    Ok(MinMax { prmin, prmax, prbmin, prbmax, flag })
}

/// The basis of a Geom_RectangularTrimmedSurface, else the surface itself.
pub(crate) fn untrimmed(s: &HSurface) -> HSurface {
    match &**s {
        Surface::RectangularTrimmed(t) => t.basis_surface().clone(),
        _ => s.clone(),
    }
}

/// BRepFeat::FaceUntil(Sbase, FUntil): a plane, cylinder or cone face made big enough to cut through Sbase (its
/// box widened by ten times its diagonal); None (OCCT nullifies FUntil) for any other surface.
pub fn face_until(sbase: &Shape, funtil: &Face) -> Result<Option<Face>> {
    let mut b = BndBox::default();
    occt_bnd::brep_bnd_lib::add(sbase, &mut b, true).map_err(|e| Error::Layer(e.to_string()))?;
    let (x0, y0, z0, x1, y1, z1) = b.get().map_err(|_| Error::NotDone("BRepFeat::FaceUntil: void box"))?;
    let (x, y, z) = ([x0, x1], [y0, y1], [z0, z1]);
    let diam = 10.0 * b.square_extent().sqrt();
    let s = bt::surface_transformed(funtil)?.ok_or(Error::NotDone("BRepFeat::FaceUntil: a face without surface"))?;
    let s = untrimmed(&s);
    let corners = || {
        let mut v = Vec::with_capacity(8);
        for xi in x {
            for yj in y {
                for zk in z {
                    v.push(Pnt::new(xi, yj, zk));
                }
            }
        }
        v
    };
    let str_: Surface = match &*s {
        Surface::Plane(p) => {
            let pln = p.pln();
            let (mut umin, mut umax, mut vmin, mut vmax) = (REAL_LAST, -REAL_LAST, REAL_LAST, -REAL_LAST);
            for ap in corners() {
                let (u, v) = elslib::parameters_pln(&pln, &ap);
                umin = umin.min(u);
                umax = umax.max(u);
                vmin = vmin.min(v);
                vmax = vmax.max(v);
            }
            Surface::RectangularTrimmed(RectangularTrimmedSurface::new(
                s.clone(),
                umin - diam,
                umax + diam,
                vmin - diam,
                vmax + diam,
                true,
                true,
            )?)
        }
        Surface::Cylinder(c) => {
            let cyl = c.cylinder();
            let (mut vmin, mut vmax) = (REAL_LAST, -REAL_LAST);
            for ap in corners() {
                let (_, v) = elslib::parameters_cylinder(&cyl, &ap);
                vmin = vmin.min(v);
                vmax = vmax.max(v);
            }
            Surface::RectangularTrimmed(RectangularTrimmedSurface::new_one_direction(
                s.clone(),
                vmin - diam,
                vmax + diam,
                false,
                true,
            )?)
        }
        Surface::Cone(c) => {
            let cone = c.cone()?;
            let (mut vmin, mut vmax) = (REAL_LAST, -REAL_LAST);
            for ap in corners() {
                let (_, v) = elslib::parameters_cone(&cone, &ap);
                vmin = vmin.min(v);
                vmax = vmax.max(v);
            }
            Surface::RectangularTrimmed(RectangularTrimmedSurface::new_one_direction(
                s.clone(),
                vmin - diam,
                vmax + diam,
                false,
                true,
            )?)
        }
        _ => return Ok(None),
    };
    let mf = MakeFace::surface(&Arc::new(str_), precision::confusion())?;
    Ok(Some(mf.face_result()?.clone()))
}

/// BRepFeat::Tool(SRef, Fac, Orf): the solid bounded by the faces of SRef, turned so that Fac faces as Orf says;
/// None when the faces make no single shell.
pub fn tool(sref: &Shape, fac: &Face, orf: Orientation) -> Result<Option<Solid>> {
    let mut lfaces = Vec::new();
    let mut exp = Explorer::find(sref, ShapeEnum::Face);
    while exp.more() {
        lfaces.push(exp.current().clone());
        exp.next();
    }
    let res = build_shape(&lfaces)?;
    let mut sh = Shape::default();
    if !res.is_null() {
        if res.shape_type() == ShapeEnum::Shell {
            sh = res.clone();
        } else if res.shape_type() == ShapeEnum::Solid {
            let mut e = Explorer::find(&res, ShapeEnum::Shell);
            if e.more() {
                sh = e.current().clone();
                e.next();
                if e.more() {
                    sh = Shape::default();
                }
            }
        }
    }
    if sh.is_null() {
        return Ok(None);
    }
    sh.set_orientation(Orientation::Forward);
    let mut orient = Orientation::Forward;
    let mut e = Explorer::find(&sh, ShapeEnum::Face);
    while e.more() {
        if e.current().is_same(fac.as_shape()) {
            orient = e.current().orientation();
            break;
        }
        e.next();
    }
    let reverse = (orient == fac.orientation() && orf == Orientation::Reversed)
        || (orient != fac.orientation() && orf == Orientation::Forward);
    if reverse {
        sh.reverse();
    }
    let b = Builder;
    let soc = b.make_solid();
    b.add(soc.as_shape(), &sh)?;
    Ok(Some(soc))
}
