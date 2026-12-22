//! 2D point-in-face classification: BRepClass_Edge, BRepClass_FaceExplorer, BRepClass_Intersector,
//! BRepClass_FClass2dOfFClassifier (TopClass_Classifier2d.pxx), BRepClass_FClassifier (TopClass_FaceClassifier.pxx),
//! BRepClass_FaceClassifier.
//!
//! OCCT state that leaks from one call to the next is kept:
//! - TopClass_FaceClassifier::Perform keeps one BRepClass_Edge for the whole classification; BRepClass_Edge::SetNextEdge
//!   only overwrites the next edge when the last vertex has exactly two edges in its wire, so the next edge of an
//!   earlier edge can stay (it only matters to CheckSkip).
//! - BRepClass_Intersector's CheckOn path appends its point to the points of the previous edge's intersection (the
//!   intersector is a member of the classifier and `Append` does not clear), so the closest point may be an older one.
//! - TopTrans_CurveTransition lives in the classifier across segments; only `myFirstTrans` resets it.

use occt_bnd::BndBox2d;
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d, Line2d, TrimmedCurve2d};
use occt_geom::{CurveType, Geom2dAdaptorCurve, GeomSurface, SurfaceType};
use occt_gp::{elclib, precision, Dir2d, Lin2d, Pnt, Pnt2d, Vec2d};
use occt_int2d::intres2d::{Domain, IntersectionPoint, IntersectionSegment, Position, Situation, Transition, TypeTrans};
use occt_int2d::GInter;
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum, State};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_tools::IndexedDataMapOfShapeListOfShape;
use occt_topo::topods::{Edge, Face, Vertex};
use std::rc::Rc;
use std::sync::Arc;

use crate::ext_pc2d::ExtPC2d;
use crate::extrema2d::ProjectPointOnCurve2d;
use crate::lprop::CLProps2d;
use crate::top_trans::CurveTransition;
use crate::util::{dir2d_nc, dir_nc, BRepAdaptorSurface, REAL_LAST};
use crate::{Error, Result};

const PROBING_START: f64 = 0.123;
const PROBING_END: f64 = 0.7;
const PROBING_STEP: f64 = 0.2111;

/// BRepClass_Edge: an edge of the face, its face, the next edge in the wire, the gap tolerance and the box flag.
#[derive(Clone, Debug)]
pub struct BRepClassEdge {
    pub edge: Edge,
    pub face: Face,
    pub next_edge: Edge,
    pub max_tolerance: f64,
    pub use_bnd_box: bool,
}

impl Default for BRepClassEdge {
    fn default() -> Self {
        BRepClassEdge {
            edge: Edge::default(),
            face: Face::default(),
            next_edge: Edge::default(),
            max_tolerance: precision::infinite(),
            use_bnd_box: false,
        }
    }
}

impl BRepClassEdge {
    /// BRepClass_Edge(E, F)
    pub fn new(e: &Edge, f: &Face) -> Self {
        BRepClassEdge { edge: e.clone(), face: f.clone(), ..Default::default() }
    }

    /// SetNextEdge(MapVE)
    pub fn set_next_edge(&mut self, map_ve: &IndexedDataMapOfShapeListOfShape) {
        if map_ve.is_empty() || self.edge.is_null() {
            return;
        }
        let (vf, vl) = top_exp::vertices(&self.edge, true);
        if vl.is_null() || vl.is_same(&vf) {
            return;
        }
        // OCCT dereferences Seek's result without a check; the last vertex of an edge of the wire is always there.
        let Some(list) = map_ve.seek(&vl) else { return };
        if list.len() == 2 {
            for s in list {
                if !s.is_null() && !s.is_same(&self.edge) {
                    self.next_edge = Edge::from_shape_unchecked(s.clone());
                }
            }
        }
    }
}

/// BRepClass_FaceExplorer
pub struct FaceExplorer {
    face: Face,
    w_explorer: Explorer,
    e_explorer: Explorer,
    cur_edge_ind: i32,
    cur_edge_par: f64,
    max_tolerance: f64,
    use_bnd_box: bool,
    map_ve: IndexedDataMapOfShapeListOfShape,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
}

impl FaceExplorer {
    /// BRepClass_FaceExplorer(F)
    pub fn new(f: &Face) -> Self {
        FaceExplorer {
            face: f.oriented(Orientation::Forward),
            w_explorer: Explorer::default(),
            e_explorer: Explorer::default(),
            cur_edge_ind: 1,
            cur_edge_par: PROBING_START,
            max_tolerance: 0.1,
            use_bnd_box: false,
            map_ve: IndexedDataMapOfShapeListOfShape::new(),
            umin: precision::infinite(),
            umax: -precision::infinite(),
            vmin: precision::infinite(),
            vmax: -precision::infinite(),
        }
    }
    pub fn set_max_tolerance(&mut self, v: f64) {
        self.max_tolerance = v;
    }
    pub fn max_tolerance(&self) -> f64 {
        self.max_tolerance
    }
    pub fn set_use_bnd_box(&mut self, v: bool) {
        self.use_bnd_box = v;
    }
    pub fn use_bnd_box(&self) -> bool {
        self.use_bnd_box
    }
    pub fn face(&self) -> &Face {
        &self.face
    }

    fn compute_face_bounds(&mut self) -> Result<()> {
        let (s, _) = bt::surface(&self.face);
        let s = s.ok_or(Error::NoSuchObject("BRepClass_FaceExplorer: face without surface"))?;
        let (u1, u2, v1, v2) = s.bounds();
        (self.umin, self.umax, self.vmin, self.vmax) = (u1, u2, v1, v2);
        if precision::is_infinite(u1) || precision::is_infinite(u2) || precision::is_infinite(v1) || precision::is_infinite(v2) {
            (self.umin, self.umax, self.vmin, self.vmax) = occt_bnd::brep_bnd_lib::uv_bounds(&self.face)?;
        }
        Ok(())
    }

    /// CheckPoint(P): false when the point was moved (too far from the face's box for the arithmetic).
    pub fn check_point(&mut self, p: &mut Pnt2d) -> Result<bool> {
        if self.umin > self.umax {
            self.compute_face_bounds()?;
        }
        if precision::is_infinite(self.umin)
            || precision::is_infinite(self.umax)
            || precision::is_infinite(self.vmin)
            || precision::is_infinite(self.vmax)
        {
            return Ok(true);
        }
        let span = (self.umax - self.umin).max(self.vmax - self.vmin);
        if !span.is_finite() || span <= 0.0 {
            return Ok(true);
        }
        let c = Pnt2d::new((self.umin + self.umax) / 2.0, (self.vmin + self.vmax) / 2.0);
        let d = c.distance(p);
        if !d.is_finite() || precision::is_infinite(d) {
            *p = Pnt2d::new(self.umin - (self.umax - self.umin), self.vmin - (self.vmax - self.vmin));
            return Ok(false);
        }
        let eps = occt_bspl::epsilon(d);
        if eps > span {
            let v = Vec2d::from_points(&c, p);
            let dir = dir2d_nc(v.x(), v.y());
            let xy = c.xy() + dir.xy() * (2.0 * eps);
            *p = Pnt2d::new(xy.x, xy.y);
            return Ok(false);
        }
        Ok(true)
    }

    /// Reject(P)
    pub fn reject(&self, _p: &Pnt2d) -> bool {
        false
    }

    /// Segment(P, L, Par)
    pub fn segment(&mut self, p: &Pnt2d) -> Result<(bool, Lin2d, f64)> {
        self.cur_edge_ind = 1;
        self.cur_edge_par = PROBING_START;
        self.other_segment(p)
    }

    /// OtherSegment(P, L, Par)
    pub fn other_segment(&mut self, p: &Pnt2d) -> Result<(bool, Lin2d, f64)> {
        let mut ex = Explorer::find(&self.face, ShapeEnum::Edge);
        let tol_par_conf2 = precision::p_confusion() * precision::p_confusion();
        let mut i = 1;
        while ex.more() {
            if i != self.cur_edge_ind {
                ex.next();
                i += 1;
                continue;
            }
            let s = ex.current().clone();
            let o = s.orientation();
            if o == Orientation::Forward || o == Orientation::Reversed {
                let e = Edge::from_shape_unchecked(s);
                let (c2d, mut fpar, mut lpar, _) = bt::curve_on_surface(&e, &self.face);
                if let Some(c2d) = c2d {
                    if precision::is_negative_infinite(fpar) {
                        if precision::is_positive_infinite(lpar) {
                            fpar = -1.0;
                            lpar = 1.0;
                        } else {
                            fpar = lpar - 1.0;
                        }
                    } else if precision::is_positive_infinite(lpar) {
                        lpar = fpar + 1.0;
                    }
                    while self.cur_edge_par < PROBING_END {
                        let param_in = self.cur_edge_par * fpar + (1.0 - self.cur_edge_par) * lpar;
                        let r = c2d.d1(param_in)?;
                        let mut pon = r.p;
                        let mut tan = r.d1;
                        let mut par = pon.square_distance(p);
                        if par > tol_par_conf2 {
                            let lin_vec = Vec2d::from_points(p, &pon);
                            let mut lin_dir = dir2d_nc(lin_vec.x(), lin_vec.y());
                            let tan_mod = tan.square_magnitude();
                            if tan_mod < tol_par_conf2 {
                                self.cur_edge_par += PROBING_STEP;
                                continue;
                            }
                            tan = tan.divided(tan_mod.sqrt());
                            let sin_a = tan.crossed(&Vec2d::from_xy(lin_dir.xy()));
                            const SMALL_ANGLE: f64 = 0.001;
                            let mut is_small = false;
                            if sin_a.abs() < SMALL_ANGLE {
                                is_small = true;
                                if self.cur_edge_par + PROBING_STEP < PROBING_END {
                                    self.cur_edge_par += PROBING_STEP;
                                    continue;
                                }
                            }
                            let mut l = Lin2d::new(*p, lin_dir);
                            pon = c2d.d0(fpar)?;
                            let fpon = pon;
                            if l.square_distance(&pon) > tol_par_conf2 {
                                pon = c2d.d0(lpar)?;
                                if l.square_distance(&pon) > tol_par_conf2 {
                                    if is_small {
                                        let proj = ProjectPointOnCurve2d::init(p, &c2d, fpar, lpar)?;
                                        if proj.nb_points() > 0 {
                                            let lpon = pon;
                                            let fdist = p.square_distance(&fpon);
                                            let ldist = p.square_distance(&lpon);
                                            let mut min_dist = proj.lower_distance()?;
                                            min_dist *= min_dist;
                                            pon = proj.nearest_point()?;
                                            if min_dist > fdist {
                                                min_dist = fdist;
                                                pon = fpon;
                                            }
                                            if min_dist > ldist {
                                                min_dist = ldist;
                                                pon = lpon;
                                            }
                                            if min_dist < par {
                                                par = min_dist;
                                                if par < tol_par_conf2 {
                                                    self.cur_edge_par += PROBING_STEP;
                                                    continue;
                                                }
                                                let lv = pon.xy() - p.xy();
                                                lin_dir = dir2d_nc(lv.x, lv.y);
                                                l = Lin2d::new(*p, lin_dir);
                                            }
                                        }
                                    }
                                    self.cur_edge_par += PROBING_STEP;
                                    if self.cur_edge_par >= PROBING_END {
                                        self.cur_edge_ind += 1;
                                        self.cur_edge_par = PROBING_START;
                                    }
                                    return Ok((true, l, par.sqrt()));
                                }
                            }
                        }
                        self.cur_edge_par += PROBING_STEP;
                    }
                }
            }
            self.cur_edge_ind += 1;
            self.cur_edge_par = PROBING_START;
            ex.next();
            i += 1;
        }
        Ok((false, Lin2d::new(*p, Dir2d::DX), REAL_LAST))
    }

    pub fn init_wires(&mut self) {
        self.w_explorer = Explorer::find(&self.face, ShapeEnum::Wire);
    }
    pub fn more_wires(&self) -> bool {
        self.w_explorer.more()
    }
    pub fn next_wire(&mut self) {
        self.w_explorer.next();
    }
    pub fn reject_wire(&self, _l: &Lin2d, _p: f64) -> bool {
        false
    }
    pub fn init_edges(&mut self) {
        let w = self.w_explorer.current().clone();
        self.e_explorer = Explorer::find(&w, ShapeEnum::Edge);
        self.map_ve = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(&w, ShapeEnum::Vertex, ShapeEnum::Edge, &mut self.map_ve);
    }
    pub fn more_edges(&self) -> bool {
        self.e_explorer.more()
    }
    pub fn next_edge(&mut self) {
        self.e_explorer.next();
    }
    pub fn reject_edge(&self, _l: &Lin2d, _p: f64) -> bool {
        false
    }
    /// CurrentEdge(E, Or): fills `e` in place (its next edge may stay from before, as in OCCT).
    pub fn current_edge(&self, e: &mut BRepClassEdge) -> Orientation {
        e.edge = Edge::from_shape_unchecked(self.e_explorer.current().clone());
        e.face = self.face.clone();
        let o = e.edge.orientation();
        e.set_next_edge(&self.map_ve);
        e.max_tolerance = self.max_tolerance;
        e.use_bnd_box = self.use_bnd_box;
        o
    }
}

/// BRepClass_Intersector: an IntRes2d_Intersection of the probing segment with one edge.
#[derive(Clone, Debug, Default)]
pub struct Intersector {
    done: bool,
    points: Vec<IntersectionPoint>,
    segments: Vec<IntersectionSegment>,
}

fn max_tol_2d_cur_edge(v1: &Vertex, v2: &Vertex, f: &Face, tol: f64) -> Result<f64> {
    let t1 = if v1.is_null() { 0.0 } else { bt::tolerance_vertex(v1) };
    let t2 = if v2.is_null() { 0.0 } else { bt::tolerance_vertex(v2) };
    let t = t1.max(t2);
    let s = BRepAdaptorSurface::new(f, false)?;
    let ur = s.u_resolution(t);
    let vr = s.v_resolution(t);
    Ok(ur.max(vr).max(tol))
}

fn is_inter(b: &BndBox2d, l: &Lin2d, p: f64) -> bool {
    let out = if precision::is_infinite(p) {
        b.is_out_lin(l)
    } else {
        let pf = *l.location();
        let pl = elclib::value_lin2d(p, l);
        b.is_out_segment(&pf, &pl)
    };
    !out
}

fn refine_tolerance(f: &Face, c: &Geom2dAdaptorCurve, t: f64, tolz: &mut f64) -> Result<()> {
    let s = BRepAdaptorSurface::new(f, false)?;
    if s.get_type() == SurfaceType::Cylinder {
        let ures = s.u_resolution(*tolz);
        let vres = s.v_resolution(*tolz);
        let r = c.d1(t)?;
        let d = dir2d_nc(r.d1.x(), r.d1.y());
        let mut tolx = ures * d.y() + vres * d.x();
        if tolx < 0.0 {
            tolx = -tolx;
        }
        if tolx < precision::confusion() {
            tolx = precision::confusion();
        }
        if tolx < *tolz {
            *tolz = tolx;
        }
    }
    Ok(())
}

fn check_on(f: &Face, l: &Lin2d, cur: &Geom2dAdaptorCurve, tolz: &mut f64, fin: f64, deb: f64) -> Result<Option<IntersectionPoint>> {
    let ext = ExtPC2d::new(l.location(), cur, 1.0e-10)?;
    let mut min_dist = REAL_LAST;
    let mut min_ind = 0;
    if ext.is_done() {
        let n = ext.nb_ext()?;
        for i in 1..=n {
            let d = ext.square_distance(i)?;
            if d < min_dist {
                min_dist = d;
                min_ind = i;
            }
        }
    }
    if min_ind != 0 {
        min_dist = min_dist.sqrt();
    }
    if min_dist <= *tolz {
        let pt = ext.point(min_ind)?;
        let exact = pt.value();
        let par = pt.parameter();
        refine_tolerance(f, cur, par, tolz)?;
        if min_dist <= *tolz {
            let tr_lin = Transition::new_undecided(Position::Head);
            let mut pos = Position::Middle;
            if (par - deb).abs() <= precision::confusion() || par < deb {
                pos = Position::Head;
            } else if (par - fin).abs() <= precision::confusion() || par > fin {
                pos = Position::End;
            }
            let tr_cur = Transition::new_undecided(pos);
            return Ok(Some(IntersectionPoint::new(exact, 0.0, par, tr_lin, tr_cur, false)));
        }
    }
    Ok(None)
}

/// GC_MakeSegment2d(P1, P2): None when the points are confused.
fn make_segment2d(p1: &Pnt2d, p2: &Pnt2d) -> Result<Option<HCurve2d>> {
    let dist = p1.distance(p2);
    if dist > occt_gp::gp::resolution() {
        let d = p2.xy() - p1.xy();
        let line = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(*p1, dir2d_nc(d.x, d.y))));
        let t = TrimmedCurve2d::new(line, 0.0, dist, true, true)?;
        Ok(Some(Arc::new(Curve2d::Trimmed(t))))
    } else {
        Ok(None)
    }
}

fn periodic_domain(cur: &Geom2dAdaptorCurve, de: &mut Domain) -> Result<()> {
    if let Some(c) = cur.curve() {
        if c.is_periodic() {
            de.set_equivalent_parameters(cur.first_parameter(), cur.first_parameter() + c.last_parameter() - c.first_parameter())?;
        }
    }
    Ok(())
}

#[inline]
fn curve2d_span_bboxes(ad: &Geom2dAdaptorCurve, deb: f64, fin: f64) -> Vec<[f64; 4]> {
    if ad.get_type() != CurveType::BSplineCurve {
        return Vec::new();
    }
    let Some(bs) = ad.bspline() else {
        return Vec::new();
    };
    let deg = bs.degree() as usize;
    let poles = bs.poles_xy();
    let n_poles = poles.len();
    if n_poles <= deg + 1 {
        return Vec::new();
    }
    let fk = bs.knot_sequence();
    if fk.len() <= 2 * deg + 1 {
        return Vec::new();
    }
    let periodic = bs.is_periodic();
    let mut out = Vec::new();
    for i in deg..(fk.len() - deg - 1) {
        let u0 = fk[i];
        let u1 = fk[i + 1];
        if u1 <= u0 || !u0.is_finite() || !u1.is_finite() {
            continue;
        }
        if !periodic && (u1 < deb - 1.0e-12 || u0 > fin + 1.0e-12) {
            continue;
        }
        let (mut xmin, mut ymin, mut xmax, mut ymax) =
            (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        if !periodic {
            let start = i - deg;
            if start + deg >= n_poles {
                return Vec::new();
            }
            for &[x, y] in &poles[start..=start + deg] {
                if x < xmin { xmin = x; }
                if y < ymin { ymin = y; }
                if x > xmax { xmax = x; }
                if y > ymax { ymax = y; }
            }
        } else {
            let start = i - deg;
            for k in 0..=deg {
                let [x, y] = poles[(start + k) % n_poles];
                if x < xmin { xmin = x; }
                if y < ymin { ymin = y; }
                if x > xmax { xmax = x; }
                if y > ymax { ymax = y; }
            }
        }
        if xmin.is_finite() && ymin.is_finite() && xmax.is_finite() && ymax.is_finite() {
            out.push([xmin, ymin, xmax, ymax]);
        } else {
            return Vec::new();
        }
    }
    out
}

#[inline]
fn curve2d_fast_bbox(ad: &Geom2dAdaptorCurve, deb: f64, fin: f64, pdeb: &Pnt2d, pfin: &Pnt2d) -> Option<[f64; 4]> {
    match ad.get_type() {
        CurveType::Line => {
            let b = [pdeb.x().min(pfin.x()), pdeb.y().min(pfin.y()), pdeb.x().max(pfin.x()), pdeb.y().max(pfin.y())];
            if b.iter().all(|v| v.is_finite()) { Some(b) } else { None }
        }
        CurveType::BSplineCurve => {
            let poles = ad.bspline()?.poles_xy();
            if poles.is_empty() {
                return None;
            }
            let (mut xmin, mut ymin, mut xmax, mut ymax) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
            for &[x, y] in poles {
                if x < xmin { xmin = x; }
                if y < ymin { ymin = y; }
                if x > xmax { xmax = x; }
                if y > ymax { ymax = y; }
            }
            if xmin.is_finite() && ymin.is_finite() && xmax.is_finite() && ymax.is_finite() {
                Some([xmin, ymin, xmax, ymax])
            } else {
                None
            }
        }
        CurveType::BezierCurve => {
            let poles = ad.bezier()?.poles_xy();
            if poles.is_empty() {
                return None;
            }
            let (mut xmin, mut ymin, mut xmax, mut ymax) = (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
            for &[x, y] in poles {
                if x < xmin { xmin = x; }
                if y < ymin { ymin = y; }
                if x > xmax { xmax = x; }
                if y > ymax { ymax = y; }
            }
            if xmin.is_finite() && ymin.is_finite() && xmax.is_finite() && ymax.is_finite() {
                Some([xmin, ymin, xmax, ymax])
            } else {
                None
            }
        }
        _ => {
            let mut bond = BndBox2d::new();
            if occt_bnd::geom_bnd_lib2d::add_curve2d_range(ad, deb, fin, 0.0, &mut bond).is_ok() {
                if let Ok((x0, y0, x1, y1)) = bond.get() {
                    if x0.is_finite() && y0.is_finite() && x1.is_finite() && y1.is_finite() {
                        return Some([x0, y0, x1, y1]);
                    }
                }
            }
            None
        }
    }
}

#[inline]
fn ray2d_hits_bbox(l: &Lin2d, p: f64, bbox: &[f64; 4], pad: f64) -> bool {
    let loc = l.location();
    let dir = l.direction();
    let (ox, oy) = (loc.x(), loc.y());
    let (dx, dy) = (dir.x(), dir.y());
    let mut tmin = -pad;
    let mut tmax = if p == REAL_LAST || precision::is_infinite(p) { f64::INFINITY } else { p + pad };
    let (bmin_x, bmax_x) = (bbox[0] - pad, bbox[2] + pad);
    if dx.abs() < 1e-15 {
        if ox < bmin_x || ox > bmax_x {
            return false;
        }
    } else {
        let inv = 1.0 / dx;
        let (mut t1, mut t2) = ((bmin_x - ox) * inv, (bmax_x - ox) * inv);
        if t1 > t2 {
            std::mem::swap(&mut t1, &mut t2);
        }
        if t1 > tmin {
            tmin = t1;
        }
        if t2 < tmax {
            tmax = t2;
        }
        if tmax < tmin {
            return false;
        }
    }
    let (bmin_y, bmax_y) = (bbox[1] - pad, bbox[3] + pad);
    if dy.abs() < 1e-15 {
        if oy < bmin_y || oy > bmax_y {
            return false;
        }
    } else {
        let inv = 1.0 / dy;
        let (mut t1, mut t2) = ((bmin_y - oy) * inv, (bmax_y - oy) * inv);
        if t1 > t2 {
            std::mem::swap(&mut t1, &mut t2);
        }
        if t1 > tmin {
            tmin = t1;
        }
        if t2 < tmax {
            tmax = t2;
        }
        if tmax < tmin {
            return false;
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn check_skip_lin(
    inter: &mut GInter,
    l: &Lin2d,
    e: &BRepClassEdge,
    c2d: &HCurve2d,
    dl: &Domain,
    cur: &mut Geom2dAdaptorCurve,
    fin: &mut f64,
    deb: &mut f64,
    max_tol: f64,
) -> Result<()> {
    if e.edge.is_null() || e.face.is_null() {
        return Ok(());
    }
    let vl = top_exp::last_vertex(&e.edge, true);
    if vl.is_null() {
        return Ok(());
    }
    if bt::tolerance_vertex(&vl) <= max_tol || e.next_edge.is_null() {
        return Ok(());
    }
    let (lc2d, ldeb, lfin, _) = bt::curve_on_surface(&e.next_edge, &e.face);
    let Some(lc2d) = lc2d else { return Ok(()) };
    let (a, b, c) = l.coefficients();
    let at1 = if e.edge.orientation() != Orientation::Forward { *deb } else { *fin };
    let at2 = if e.next_edge.orientation() != Orientation::Forward { lfin } else { ldeb };
    let p1 = c2d.d0(at1)?;
    let p2 = lc2d.d0(at2)?;
    let par1 = elclib::parameter_lin2d(l, &p1);
    let par2 = elclib::parameter_lin2d(l, &p2);
    let (dlf, dll) = (dl.first_parameter()?, dl.last_parameter()?);
    if par1 <= dlf || par1 >= dll || par2 <= dlf || par2 >= dll {
        return Ok(());
    }
    let fv = a * p1.x() + b * p1.y() + c;
    let sv = a * p2.x() + b * p2.y() + c;
    if fv * sv >= 0.0 {
        return Ok(());
    }
    let Some(skip) = make_segment2d(&p1, &p2)? else { return Ok(()) };
    cur.load(&skip)?;
    *deb = cur.first_parameter();
    *fin = cur.last_parameter();
    let pdeb = cur.d0(*deb)?;
    let pfin = cur.d0(*fin)?;
    let mut de = Domain::new(&pdeb, *deb, 1.0e-5, &pfin, *fin, 1.0e-5);
    periodic_domain(cur, &mut de)?;
    let mut g = GInter::new();
    g.perform_lin_domains(l, dl, cur, &de, precision::p_confusion(), precision::p_intersection())?;
    *inter = g;
    Ok(())
}

impl Intersector {
    pub fn is_done(&self) -> bool {
        self.done
    }
    /// NbPoints(): StdFail_NotDone when not done.
    pub fn nb_points(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("IntRes2d_Intersection::NbPoints"));
        }
        Ok(self.points.len() as i32)
    }
    pub fn nb_segments(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("IntRes2d_Intersection::NbSegments"));
        }
        Ok(self.segments.len() as i32)
    }
    pub fn point(&self, n: i32) -> Result<&IntersectionPoint> {
        if !self.done {
            return Err(Error::NotDone("IntRes2d_Intersection::Point"));
        }
        self.points.get((n - 1) as usize).ok_or(Error::OutOfRange("IntRes2d_Intersection::Point"))
    }
    pub fn segment(&self, n: i32) -> Result<&IntersectionSegment> {
        if !self.done {
            return Err(Error::NotDone("IntRes2d_Intersection::Segment"));
        }
        self.segments.get((n - 1) as usize).ok_or(Error::OutOfRange("IntRes2d_Intersection::Segment"))
    }
    pub fn points(&self) -> &[IntersectionPoint] {
        &self.points
    }
    pub fn segments(&self) -> &[IntersectionSegment] {
        &self.segments
    }

    fn set_values(&mut self, other: &GInter) {
        if other.is_done() {
            self.points.clear();
            self.points.extend_from_slice(other.points());
            self.segments.clear();
            self.segments.extend_from_slice(other.segments());
            self.done = true;
        } else {
            self.done = false;
        }
    }

    /// Perform(L, P, Tol, E)
    pub fn perform(&mut self, l: &Lin2d, p: f64, tol: f64, e: &BRepClassEdge) -> Result<()> {
        let mut tolz = tol;
        let f = &e.face;
        let (c2d, mut deb, mut fin, _) = bt::curve_on_surface(&e.edge, f);
        let Some(c2d) = c2d else {
            self.done = false;
            return Ok(());
        };
        let mut bond = BndBox2d::new();
        let mut pntf = Pnt2d::default();
        let use_bnd = e.use_bnd_box;
        if use_bnd {
            let ad = Geom2dAdaptorCurve::new(&c2d)?;
            occt_bnd::geom_bnd_lib2d::add_curve2d_range(&ad, deb, fin, 0.0, &mut bond)?;
            bond.set_gap(tolz);
            pntf = *l.location();
        }
        let mut c = Geom2dAdaptorCurve::with_bounds(&c2d, deb, fin)?;
        if !use_bnd || !bond.is_out_pnt(&pntf) {
            let (mut deb_tol, mut fin_tol) = (deb, fin);
            let mut skip_check_on = false;
            if tolz > precision::confusion() {
                deb_tol = deb - tolz;
                fin_tol = fin + tolz;
            } else if !use_bnd {
                // Fast conservative AABB rejection for BSpline/Bezier curves before calling ExtPC2d.
                let poles = match c.get_type() {
                    CurveType::BSplineCurve => c.bspline().map(|bs| bs.poles_xy()),
                    CurveType::BezierCurve => c.bezier().map(|bz| bz.poles_xy()),
                    _ => None,
                };
                if let Some(poles) = poles {
                    if !poles.is_empty() {
                        let (mut xmin, mut ymin, mut xmax, mut ymax) =
                            (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
                        for &[x, y] in poles {
                            if x < xmin { xmin = x; }
                            if y < ymin { ymin = y; }
                            if x > xmax { xmax = x; }
                            if y > ymax { ymax = y; }
                        }
                        let pt = l.location();
                        let pad = tolz + 1.0e-6;
                        if pt.x() < xmin - pad || pt.x() > xmax + pad || pt.y() < ymin - pad || pt.y() > ymax + pad {
                            skip_check_on = true;
                        }
                    }
                }
            }
            if !skip_check_on {
                let cur = if deb_tol == deb && fin_tol == fin {
                    c.clone()
                } else {
                    Geom2dAdaptorCurve::with_bounds(&c2d, deb_tol, fin_tol)?
                };
                if let Some(pi) = check_on(f, l, &cur, &mut tolz, fin, deb)? {
                    self.points.push(pi);
                    self.done = true;
                    return Ok(());
                }
            }
        }
        if use_bnd {
            let (vf, vl) = top_exp::vertices(&e.edge, false);
            tolz = max_tol_2d_cur_edge(&vf, &vl, f, tol)?;
            bond.set_gap(tolz);
            if !is_inter(&bond, l, p) {
                self.done = false;
                return Ok(());
            }
        }
        let pdeb = c.d0(deb)?;
        let pfin = c.d0(fin)?;
        let mut dl = Domain::default();
        if p != REAL_LAST {
            dl.set_values(l.location(), 0.0, precision::p_confusion(), &elclib::value_lin2d(p, l), p, precision::p_confusion());
        } else {
            dl.set_values_half(l.location(), 0.0, precision::p_confusion(), true);
        }
        let mut de = Domain::new(&pdeb, deb, 1.0e-5, &pfin, fin, 1.0e-5);
        periodic_domain(&c, &mut de)?;
        let mut inter = GInter::new();
        inter.perform_lin_domains(l, &dl, &c, &de, precision::p_confusion(), precision::p_intersection())?;
        if inter.is_empty()? {
            check_skip_lin(&mut inter, l, e, &c2d, &dl, &mut c, &mut fin, &mut deb, e.max_tolerance)?;
        }
        self.set_values(&inter);
        Ok(())
    }

    fn perform_cached(
        &mut self,
        l: &Lin2d,
        p: f64,
        tol: f64,
        e: &BRepClassEdge,
        ce: &CachedWireEdge,
    ) -> Result<()> {
        let mut tolz = tol;
        let Some(ref c2d) = ce.c2d else {
            self.done = false;
            return Ok(());
        };
        let Some(ref adaptor) = ce.adaptor else {
            self.done = false;
            return Ok(());
        };
        let f = &e.face;
        let (mut deb, mut fin) = (ce.deb, ce.fin);
        let mut bond = BndBox2d::new();
        let mut pntf = Pnt2d::default();
        let use_bnd = e.use_bnd_box;
        if use_bnd {
            if let Some(ref b) = ce.exact_bnd {
                bond = *b;
            } else {
                let ad = Geom2dAdaptorCurve::new(c2d)?;
                occt_bnd::geom_bnd_lib2d::add_curve2d_range(&ad, deb, fin, 0.0, &mut bond)?;
            }
            bond.set_gap(tolz);
            pntf = *l.location();
        }
        if !use_bnd || !bond.is_out_pnt(&pntf) {
            let mut maybe_on = true;
            if tolz <= precision::confusion() {
                if let Some(ref bb) = ce.bbox {
                    let pt = l.location();
                    let pad = tolz + 1.0e-6;
                    if pt.x() < bb[0] - pad || pt.x() > bb[2] + pad || pt.y() < bb[1] - pad || pt.y() > bb[3] + pad {
                        maybe_on = false;
                    } else if !ce.span_bboxes.is_empty() {
                        maybe_on = ce.span_bboxes.iter().any(|sb| {
                            pt.x() >= sb[0] - pad
                                && pt.x() <= sb[2] + pad
                                && pt.y() >= sb[1] - pad
                                && pt.y() <= sb[3] + pad
                        });
                    }
                }
            }
            if maybe_on {
                let pi = if tolz > precision::confusion() {
                    let cur = Geom2dAdaptorCurve::with_bounds(c2d, deb - tolz, fin + tolz)?;
                    check_on(f, l, &cur, &mut tolz, fin, deb)?
                } else {
                    check_on(f, l, adaptor, &mut tolz, fin, deb)?
                };
                if let Some(pi) = pi {
                    self.points.push(pi);
                    self.done = true;
                    return Ok(());
                }
            }
        }
        if use_bnd {
            let (vf, vl) = top_exp::vertices(&e.edge, false);
            tolz = max_tol_2d_cur_edge(&vf, &vl, f, tol)?;
            bond.set_gap(tolz);
            if !is_inter(&bond, l, p) {
                self.done = false;
                return Ok(());
            }
        } else {
            let can_skip = ce.vl_tol > e.max_tolerance && !e.next_edge.is_null();
            if !can_skip {
                if let Some(ref bb) = ce.bbox {
                    if !ray2d_hits_bbox(l, p, bb, 1.0e-3)
                        || (!ce.span_bboxes.is_empty()
                            && !ce.span_bboxes.iter().any(|sb| ray2d_hits_bbox(l, p, sb, 1.0e-3)))
                    {
                        self.points.clear();
                        self.segments.clear();
                        self.done = true;
                        return Ok(());
                    }
                }
            }
        }
        let mut dl = Domain::default();
        if p != REAL_LAST {
            dl.set_values(l.location(), 0.0, precision::p_confusion(), &elclib::value_lin2d(p, l), p, precision::p_confusion());
        } else {
            dl.set_values_half(l.location(), 0.0, precision::p_confusion(), true);
        }
        let mut inter = GInter::new();
        inter.perform_lin_domains(l, &dl, adaptor, &ce.domain, precision::p_confusion(), precision::p_intersection())?;
        if inter.is_empty()? && ce.vl_tol > e.max_tolerance && !e.next_edge.is_null() {
            let mut c = adaptor.clone();
            check_skip_lin(&mut inter, l, e, c2d, &dl, &mut c, &mut fin, &mut deb, e.max_tolerance)?;
        }
        self.set_values(&inter);
        Ok(())
    }

    /// LocalGeometry(E, U, Tang, Norm, C)
    pub fn local_geometry(&self, e: &BRepClassEdge, u: f64) -> Result<(Dir2d, Dir2d, f64)> {
        let (pc, fpar, lpar, _) = bt::curve_on_surface(&e.edge, &e.face);
        let pc = pc.ok_or(Error::NoSuchObject("BRepClass_Intersector::LocalGeometry: no pcurve"))?;
        let mut prop = CLProps2d::new(&pc, u, 2, precision::p_confusion())?;
        let mut c = 0.0;
        let mut tang = Dir2d::DX;
        if prop.is_tangent_defined()? {
            tang = prop.tangent()?;
            c = prop.curvature()?;
        } else {
            get_tangent_as_chord(&pc, &mut tang, u, fpar, lpar)?;
        }
        let norm = if c > precision::p_confusion() && !precision::is_infinite(c) {
            prop.normal()?
        } else {
            dir2d_nc(tang.y(), -tang.x())
        };
        Ok((tang, norm, c))
    }
}

fn get_tangent_as_chord(pc: &HCurve2d, tang: &mut Dir2d, param: f64, first: f64, last: f64) -> Result<()> {
    let mut offset = 0.1 * (last - first);
    if last - param < precision::p_confusion() {
        offset *= -1.0;
    } else if param + offset > last {
        offset = 0.5 * (last - param);
    }
    let p = pc.d0(param)?;
    let op = pc.d0(param + offset)?;
    let mut chord = Vec2d::from_points(&p, &op);
    if offset < 0.0 {
        chord = chord.reversed();
    }
    if chord.square_magnitude() > precision::square_p_confusion() {
        *tang = dir2d_nc(chord.x(), chord.y());
    }
    Ok(())
}

/// BRepClass_FClass2dOfFClassifier (TopClass_Classifier2d)
#[derive(Clone)]
pub struct FClass2d {
    lin: Lin2d,
    param: f64,
    tolerance: f64,
    trans: CurveTransition,
    intersector: Intersector,
    closest: i32,
    state: State,
    first_compare: bool,
    first_trans: bool,
    is_set: bool,
    is_head_or_end: bool,
}

impl Default for FClass2d {
    fn default() -> Self {
        FClass2d {
            lin: Lin2d::new(Pnt2d::default(), Dir2d::DX),
            param: 0.0,
            tolerance: 0.0,
            trans: CurveTransition::default(),
            intersector: Intersector::default(),
            closest: 0,
            state: State::Unknown,
            first_compare: true,
            first_trans: true,
            is_set: false,
            is_head_or_end: false,
        }
    }
}

fn trans_or(t1: &Transition, or: Orientation) -> Result<Option<Orientation>> {
    let rev = or == Orientation::Reversed;
    Ok(Some(match t1.transition_type() {
        TypeTrans::In => {
            if rev {
                Orientation::Reversed
            } else {
                Orientation::Forward
            }
        }
        TypeTrans::Out => {
            if rev {
                Orientation::Forward
            } else {
                Orientation::Reversed
            }
        }
        TypeTrans::Touch => match t1.situation()? {
            Situation::Inside => {
                if rev {
                    Orientation::External
                } else {
                    Orientation::Internal
                }
            }
            Situation::Outside => {
                if rev {
                    Orientation::Internal
                } else {
                    Orientation::External
                }
            }
            Situation::Unknown => return Ok(None),
        },
        TypeTrans::Undecided => return Ok(None),
    }))
}

impl FClass2d {
    /// Reset(L, P, Tol)
    pub fn reset(&mut self, l: &Lin2d, p: f64, tol: f64) {
        self.lin = *l;
        self.param = p;
        self.tolerance = tol;
        self.state = State::Unknown;
        self.first_compare = true;
        self.first_trans = true;
        self.closest = 0;
        self.is_set = true;
        self.is_head_or_end = false;
    }
    pub fn parameter(&self) -> f64 {
        self.param
    }
    pub fn state(&self) -> State {
        self.state
    }
    pub fn closest_intersection(&self) -> i32 {
        self.closest
    }
    pub fn intersector(&self) -> &Intersector {
        &self.intersector
    }
    pub fn is_head_or_end(&self) -> bool {
        self.is_head_or_end
    }

    /// Compare(E, Or)
    pub fn compare(&mut self, e: &BRepClassEdge, or: Orientation) -> Result<()> {
        self.closest = 0;
        self.intersector.perform(&self.lin, self.param, self.tolerance, e)?;
        self.finish_compare(e, or)
    }

    fn compare_cached(&mut self, e: &BRepClassEdge, ce: &CachedWireEdge, or: Orientation) -> Result<()> {
        self.closest = 0;
        self.intersector.perform_cached(&self.lin, self.param, self.tolerance, e, ce)?;
        self.finish_compare(e, or)
    }

    fn finish_compare(&mut self, e: &BRepClassEdge, or: Orientation) -> Result<()> {
        if !self.intersector.is_done() {
            return Ok(());
        }
        let it = &self.intersector;
        if it.points.is_empty() && it.segments.is_empty() {
            return Ok(());
        }
        let mut closest: Option<IntersectionPoint> = None;
        let mut dmin = REAL_LAST;
        let np = it.points.len() as i32;
        for (k, pi) in it.points.iter().enumerate() {
            if pi.transition_of_first().position_on_curve() == Position::Head {
                self.closest = k as i32 + 1;
                self.state = State::On;
                return Ok(());
            }
            let pf = pi.param_on_first();
            if pf < dmin {
                self.closest = k as i32 + 1;
                closest = Some(*pi);
                dmin = pf;
            }
        }
        for (k, s) in it.segments.iter().enumerate() {
            let seg = k as i32 + 1;
            let pi = s.first_point()?;
            if pi.transition_of_first().position_on_curve() == Position::Head {
                self.closest = np + seg + seg - 1;
                self.state = State::On;
                return Ok(());
            }
            let pf = pi.param_on_first();
            if pf < dmin {
                self.closest = np + seg + seg - 1;
                closest = Some(*pi);
                dmin = pf;
            }
        }
        if self.closest == 0 {
            return Ok(());
        }
        if or == Orientation::Internal {
            self.state = State::In;
            return Ok(());
        } else if or == Orientation::External {
            self.state = State::Out;
            return Ok(());
        }
        if !self.first_compare && dmin > self.param {
            return Ok(());
        }
        self.first_compare = false;
        if self.param > dmin {
            self.first_trans = true;
        }
        self.param = dmin;
        let pc = closest.expect("closest point set with closest != 0");
        let t2 = pc.transition_of_second();
        self.is_head_or_end = t2.position_on_curve() == Position::Head || t2.position_on_curve() == Position::End;
        let Some(seg_trans) = trans_or(pc.transition_of_first(), or)? else { return Ok(()) };
        if !self.is_head_or_end {
            self.state = match seg_trans {
                Orientation::Forward | Orientation::External => State::Out,
                Orientation::Reversed | Orientation::Internal => State::In,
            };
        } else {
            let (t2d, n2d, curv) = self.intersector.local_geometry(e, pc.param_on_second())?;
            let tang = dir_nc(t2d.x(), t2d.y(), 0.0);
            let norm = dir_nc(n2d.x(), n2d.y(), 0.0);
            if self.first_trans {
                let d = self.lin.direction();
                self.trans.reset(dir_nc(d.x(), d.y(), 0.0));
                self.first_trans = false;
            }
            let ort = if t2.position_on_curve() == Position::Head { Orientation::Forward } else { Orientation::Reversed };
            self.trans.compare(f64::EPSILON, &tang, &norm, curv, seg_trans, ort);
            self.state = self.trans.state_before();
        }
        Ok(())
    }
}

struct CachedProbeEdge {
    c2d: HCurve2d,
    fpar: f64,
    lpar: f64,
}

struct CachedWireEdge {
    edge: Edge,
    ori: Orientation,
    next_edge_override: Option<Edge>,
    c2d: Option<HCurve2d>,
    deb: f64,
    fin: f64,
    adaptor: Option<Geom2dAdaptorCurve>,
    domain: Domain,
    bbox: Option<[f64; 4]>,
    span_bboxes: Vec<[f64; 4]>,
    exact_bnd: Option<BndBox2d>,
    vl_tol: f64,
}

struct CachedWire {
    edges: Vec<CachedWireEdge>,
}

pub(crate) struct CachedFace {
    face: Face,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    probe_edges: Vec<CachedProbeEdge>,
    wires: Vec<CachedWire>,
}

impl CachedFace {
    pub(crate) fn build(f: &Face, compute_exact_bnd: bool) -> Result<Self> {
        let face = f.oriented(Orientation::Forward);
        let (s, _) = bt::surface(&face);
        let s = s.ok_or(Error::NoSuchObject("BRepClass_FaceExplorer: face without surface"))?;
        let (mut umin, mut umax, mut vmin, mut vmax) = s.bounds();
        if precision::is_infinite(umin)
            || precision::is_infinite(umax)
            || precision::is_infinite(vmin)
            || precision::is_infinite(vmax)
        {
            (umin, umax, vmin, vmax) = occt_bnd::brep_bnd_lib::uv_bounds(&face)?;
        }

        let mut probe_edges = Vec::new();
        let mut ex = Explorer::find(&face, ShapeEnum::Edge);
        while ex.more() {
            let shp = ex.current().clone();
            let o = shp.orientation();
            if o == Orientation::Forward || o == Orientation::Reversed {
                let e = Edge::from_shape_unchecked(shp);
                let (c2d, mut fpar, mut lpar, _) = bt::curve_on_surface(&e, &face);
                if let Some(c2d) = c2d {
                    if precision::is_negative_infinite(fpar) {
                        if precision::is_positive_infinite(lpar) {
                            fpar = -1.0;
                            lpar = 1.0;
                        } else {
                            fpar = lpar - 1.0;
                        }
                    } else if precision::is_positive_infinite(lpar) {
                        lpar = fpar + 1.0;
                    }
                    probe_edges.push(CachedProbeEdge { c2d, fpar, lpar });
                }
            }
            ex.next();
        }

        let mut wires = Vec::new();
        let mut wex = Explorer::find(&face, ShapeEnum::Wire);
        while wex.more() {
            let w = wex.current().clone();
            let mut map_ve = IndexedDataMapOfShapeListOfShape::new();
            top_exp::map_shapes_and_ancestors(&w, ShapeEnum::Vertex, ShapeEnum::Edge, &mut map_ve);
            let mut edges = Vec::new();
            let mut eex = Explorer::find(&w, ShapeEnum::Edge);
            while eex.more() {
                let edge = Edge::from_shape_unchecked(eex.current().clone());
                let ori = edge.orientation();
                let mut next_edge_override = None;
                if !map_ve.is_empty() && !edge.is_null() {
                    let (vf, vl) = top_exp::vertices(&edge, true);
                    if !vl.is_null() && !vl.is_same(&vf) {
                        if let Some(list) = map_ve.seek(&vl) {
                            if list.len() == 2 {
                                for s_item in list {
                                    if !s_item.is_null() && !s_item.is_same(&edge) {
                                        next_edge_override = Some(Edge::from_shape_unchecked(s_item.clone()));
                                    }
                                }
                            }
                        }
                    }
                }
                if ori == Orientation::Forward || ori == Orientation::Reversed {
                    let (c2d, deb, fin, _) = bt::curve_on_surface(&edge, &face);
                    let vl = top_exp::last_vertex(&edge, true);
                    let vl_tol = if vl.is_null() { 0.0 } else { bt::tolerance_vertex(&vl) };
                    if let Some(c2d) = c2d {
                        let adaptor = Geom2dAdaptorCurve::with_bounds(&c2d, deb, fin)?;
                        let pdeb = adaptor.d0(deb)?;
                        let pfin = adaptor.d0(fin)?;
                        let mut domain = Domain::new(&pdeb, deb, 1.0e-5, &pfin, fin, 1.0e-5);
                        periodic_domain(&adaptor, &mut domain)?;
                        let span_bboxes = curve2d_span_bboxes(&adaptor, deb, fin);
                        let bbox = if !span_bboxes.is_empty() {
                            let (mut x0, mut y0, mut x1, mut y1) =
                                (f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
                            for sb in &span_bboxes {
                                if sb[0] < x0 { x0 = sb[0]; }
                                if sb[1] < y0 { y0 = sb[1]; }
                                if sb[2] > x1 { x1 = sb[2]; }
                                if sb[3] > y1 { y1 = sb[3]; }
                            }
                            Some([x0, y0, x1, y1])
                        } else {
                            curve2d_fast_bbox(&adaptor, deb, fin, &pdeb, &pfin)
                        };
                        let exact_bnd = if compute_exact_bnd {
                            let ad = Geom2dAdaptorCurve::new(&c2d)?;
                            let mut b = BndBox2d::new();
                            if occt_bnd::geom_bnd_lib2d::add_curve2d_range(&ad, deb, fin, 0.0, &mut b).is_ok() {
                                Some(b)
                            } else {
                                None
                            }
                        } else {
                            None
                        };
                        edges.push(CachedWireEdge {
                            edge,
                            ori,
                            next_edge_override,
                            c2d: Some(c2d),
                            deb,
                            fin,
                            adaptor: Some(adaptor),
                            domain,
                            bbox,
                            span_bboxes,
                            exact_bnd,
                            vl_tol,
                        });
                    } else {
                        edges.push(CachedWireEdge {
                            edge,
                            ori,
                            next_edge_override,
                            c2d: None,
                            deb,
                            fin,
                            adaptor: None,
                            domain: Domain::default(),
                            bbox: None,
                            span_bboxes: Vec::new(),
                            exact_bnd: None,
                            vl_tol,
                        });
                    }
                } else {
                    edges.push(CachedWireEdge {
                        edge,
                        ori,
                        next_edge_override,
                        c2d: None,
                        deb: 0.0,
                        fin: 0.0,
                        adaptor: None,
                        domain: Domain::default(),
                        bbox: None,
                        span_bboxes: Vec::new(),
                        exact_bnd: None,
                        vl_tol: 0.0,
                    });
                }
                eex.next();
            }
            wires.push(CachedWire { edges });
            wex.next();
        }

        Ok(CachedFace { face, umin, umax, vmin, vmax, probe_edges, wires })
    }

    fn check_point(&self, p: &mut Pnt2d) -> bool {
        if precision::is_infinite(self.umin)
            || precision::is_infinite(self.umax)
            || precision::is_infinite(self.vmin)
            || precision::is_infinite(self.vmax)
        {
            return true;
        }
        let span = (self.umax - self.umin).max(self.vmax - self.vmin);
        if !span.is_finite() || span <= 0.0 {
            return true;
        }
        let c = Pnt2d::new((self.umin + self.umax) / 2.0, (self.vmin + self.vmax) / 2.0);
        let d = c.distance(p);
        if !d.is_finite() || precision::is_infinite(d) {
            *p = Pnt2d::new(self.umin - (self.umax - self.umin), self.vmin - (self.vmax - self.vmin));
            return false;
        }
        let eps = occt_bspl::epsilon(d);
        if eps > span {
            let v = Vec2d::from_points(&c, p);
            let dir = dir2d_nc(v.x(), v.y());
            let xy = c.xy() + dir.xy() * (2.0 * eps);
            *p = Pnt2d::new(xy.x, xy.y);
            return false;
        }
        true
    }

    fn next_segment(&self, p: &Pnt2d, cur_edge_idx: &mut usize, cur_edge_par: &mut f64) -> Result<(bool, Lin2d, f64)> {
        let tol_par_conf2 = precision::p_confusion() * precision::p_confusion();
        while *cur_edge_idx < self.probe_edges.len() {
            let pe = &self.probe_edges[*cur_edge_idx];
            let (fpar, lpar) = (pe.fpar, pe.lpar);
            while *cur_edge_par < PROBING_END {
                let param_in = *cur_edge_par * fpar + (1.0 - *cur_edge_par) * lpar;
                let r = pe.c2d.d1(param_in)?;
                let mut pon = r.p;
                let mut tan = r.d1;
                let mut par = pon.square_distance(p);
                if par > tol_par_conf2 {
                    let lin_vec = Vec2d::from_points(p, &pon);
                    let mut lin_dir = dir2d_nc(lin_vec.x(), lin_vec.y());
                    let tan_mod = tan.square_magnitude();
                    if tan_mod < tol_par_conf2 {
                        *cur_edge_par += PROBING_STEP;
                        continue;
                    }
                    tan = tan.divided(tan_mod.sqrt());
                    let sin_a = tan.crossed(&Vec2d::from_xy(lin_dir.xy()));
                    const SMALL_ANGLE: f64 = 0.001;
                    let mut is_small = false;
                    if sin_a.abs() < SMALL_ANGLE {
                        is_small = true;
                        if *cur_edge_par + PROBING_STEP < PROBING_END {
                            *cur_edge_par += PROBING_STEP;
                            continue;
                        }
                    }
                    let mut l = Lin2d::new(*p, lin_dir);
                    pon = pe.c2d.d0(fpar)?;
                    let fpon = pon;
                    if l.square_distance(&pon) > tol_par_conf2 {
                        pon = pe.c2d.d0(lpar)?;
                        if l.square_distance(&pon) > tol_par_conf2 {
                            if is_small {
                                let proj = ProjectPointOnCurve2d::init(p, &pe.c2d, fpar, lpar)?;
                                if proj.nb_points() > 0 {
                                    let lpon = pon;
                                    let fdist = p.square_distance(&fpon);
                                    let ldist = p.square_distance(&lpon);
                                    let mut min_dist = proj.lower_distance()?;
                                    min_dist *= min_dist;
                                    pon = proj.nearest_point()?;
                                    if min_dist > fdist {
                                        min_dist = fdist;
                                        pon = fpon;
                                    }
                                    if min_dist > ldist {
                                        min_dist = ldist;
                                        pon = lpon;
                                    }
                                    if min_dist < par {
                                        par = min_dist;
                                        if par < tol_par_conf2 {
                                            *cur_edge_par += PROBING_STEP;
                                            continue;
                                        }
                                        let lv = pon.xy() - p.xy();
                                        lin_dir = dir2d_nc(lv.x, lv.y);
                                        l = Lin2d::new(*p, lin_dir);
                                    }
                                }
                            }
                            *cur_edge_par += PROBING_STEP;
                            if *cur_edge_par >= PROBING_END {
                                *cur_edge_idx += 1;
                                *cur_edge_par = PROBING_START;
                            }
                            return Ok((true, l, par.sqrt()));
                        }
                    }
                }
                *cur_edge_par += PROBING_STEP;
            }
            *cur_edge_idx += 1;
            *cur_edge_par = PROBING_START;
        }
        Ok((false, Lin2d::new(*p, Dir2d::DX), REAL_LAST))
    }
}

/// BRepClass_FClassifier / BRepClass_FaceClassifier (TopClass_FaceClassifier)
#[derive(Clone, Default)]
pub struct FaceClassifier {
    classifier: FClass2d,
    edge: BRepClassEdge,
    position: Option<Position>,
    edge_parameter: f64,
    rejected: bool,
    nowires: bool,
    cached_face: Option<(Rc<CachedFace>, bool)>,
}

impl FaceClassifier {
    pub fn new() -> Self {
        FaceClassifier { nowires: true, ..Default::default() }
    }

    pub(crate) fn perform_with_cache(
        &mut self,
        cf: &Rc<CachedFace>,
        p: &Pnt2d,
        tol: f64,
        use_bnd_box: bool,
        gap_check_tol: f64,
    ) -> Result<()> {
        let mut point = *p;
        for _ in 0..64 {
            if cf.check_point(&mut point) {
                break;
            }
        }
        self.rejected = false;
        let mut cur_edge_idx = 0usize;
        let mut cur_edge_par = PROBING_START;
        let (mut valid, mut line, mut param) = cf.next_segment(&point, &mut cur_edge_idx, &mut cur_edge_par)?;
        let mut an_edge = BRepClassEdge {
            face: cf.face.clone(),
            max_tolerance: gap_check_tol,
            use_bnd_box,
            ..Default::default()
        };
        let mut state = State::Unknown;
        self.nowires = true;
        let mut seg_iters = 0usize;
        while valid && seg_iters < 10_000 {
            seg_iters += 1;
            self.classifier.reset(&line, param, tol);
            for wire in &cf.wires {
                self.nowires = false;
                for ce in &wire.edges {
                    an_edge.edge = ce.edge.clone();
                    if let Some(ref ne) = ce.next_edge_override {
                        an_edge.next_edge = ne.clone();
                    }
                    let ori = ce.ori;
                    if ori == Orientation::Forward || ori == Orientation::Reversed {
                        self.classifier.compare_cached(&an_edge, ce, ori)?;
                        let mut ci = self.classifier.closest_intersection();
                        if ci != 0 {
                            let it = self.classifier.intersector();
                            let np = it.nb_points()?;
                            self.edge = an_edge.clone();
                            let pi = if ci <= np {
                                *it.point(ci)?
                            } else {
                                ci -= np;
                                let s = it.segment((ci + 1) / 2)?;
                                if ci & 1 != 0 {
                                    *s.first_point()?
                                } else {
                                    *s.last_point()?
                                }
                            };
                            self.position = Some(pi.transition_of_second().position_on_curve());
                            self.edge_parameter = pi.param_on_second();
                        }
                        state = self.classifier.state();
                        if state == State::On {
                            return Ok(());
                        }
                    }
                }
                state = self.classifier.state();
                if state == State::Out {
                    return Ok(());
                }
            }
            if !self.classifier.is_head_or_end() && state != State::Unknown {
                break;
            }
            (valid, line, param) = cf.next_segment(&point, &mut cur_edge_idx, &mut cur_edge_par)?;
        }
        Ok(())
    }

    /// BRepClass_FClassifier::Perform(F, P, Tol) on a prepared explorer.
    pub fn perform_explorer(&mut self, fexp: &mut FaceExplorer, p: &Pnt2d, tol: f64) -> Result<()> {
        let mut point = *p;
        for _ in 0..64 {
            if fexp.check_point(&mut point)? {
                break;
            }
        }
        self.rejected = fexp.reject(&point);
        if self.rejected {
            return Ok(());
        }
        let (mut valid, mut line, mut param) = fexp.segment(&point)?;
        let mut an_edge = BRepClassEdge::default();
        let mut state = State::Unknown;
        self.nowires = true;
        let mut seg_iters = 0usize;
        while valid && seg_iters < 10_000 {
            seg_iters += 1;
            self.classifier.reset(&line, param, tol);
            fexp.init_wires();
            while fexp.more_wires() {
                self.nowires = false;
                if !fexp.reject_wire(&line, self.classifier.parameter()) {
                    fexp.init_edges();
                    while fexp.more_edges() {
                        if !fexp.reject_edge(&line, self.classifier.parameter()) {
                            let ori = fexp.current_edge(&mut an_edge);
                            if ori == Orientation::Forward || ori == Orientation::Reversed {
                                self.classifier.compare(&an_edge, ori)?;
                                let mut ci = self.classifier.closest_intersection();
                                if ci != 0 {
                                    let it = self.classifier.intersector();
                                    let np = it.nb_points()?;
                                    self.edge = an_edge.clone();
                                    let pi = if ci <= np {
                                        *it.point(ci)?
                                    } else {
                                        ci -= np;
                                        let s = it.segment((ci + 1) / 2)?;
                                        if ci & 1 != 0 {
                                            *s.first_point()?
                                        } else {
                                            *s.last_point()?
                                        }
                                    };
                                    self.position = Some(pi.transition_of_second().position_on_curve());
                                    self.edge_parameter = pi.param_on_second();
                                }
                                state = self.classifier.state();
                                if state == State::On {
                                    return Ok(());
                                }
                            }
                        }
                        fexp.next_edge();
                    }
                    state = self.classifier.state();
                    if state == State::Out {
                        return Ok(());
                    }
                }
                fexp.next_wire();
            }
            if !self.classifier.is_head_or_end() && state != State::Unknown {
                break;
            }
            (valid, line, param) = fexp.other_segment(&point)?;
        }
        Ok(())
    }

    /// BRepClass_FaceClassifier::Perform(F, P2d, Tol, UseBndBox, GapCheckTol)
    pub fn perform(&mut self, f: &Face, p: &Pnt2d, tol: f64, use_bnd_box: bool, gap_check_tol: f64) -> Result<()> {
        let cf = match &self.cached_face {
            Some((cf, has_exact_bnd))
                if cf.face.as_shape().is_same(f.as_shape()) && (!use_bnd_box || *has_exact_bnd) =>
            {
                Rc::clone(cf)
            }
            _ => {
                let built = Rc::new(CachedFace::build(f, use_bnd_box)?);
                self.cached_face = Some((Rc::clone(&built), use_bnd_box));
                built
            }
        };
        self.perform_with_cache(&cf, p, tol, use_bnd_box, gap_check_tol)
    }

    /// BRepClass_FaceClassifier::Perform(F, P3d, Tol, UseBndBox, GapCheckTol): projects with Extrema_ExtPS.
    pub fn perform_3d(&mut self, f: &Face, p: &Pnt, tol: f64, use_bnd_box: bool, gap_check_tol: f64) -> Result<()> {
        let surf = BRepAdaptorSurface::new(f, false)?;
        let (u1, u2, v1, v2) = occt_bnd::brep_bnd_lib::uv_bounds(f)?;
        self.rejected = true;
        let r = crate::util::ext_ps_brep(&surf, p, u1, u2, v1, v2, tol)?;
        let Some((u, v)) = r else { return Ok(()) };
        self.perform(f, &Pnt2d::new(u, v), tol, use_bnd_box, gap_check_tol)
    }

    /// State()
    pub fn state(&self) -> State {
        if self.rejected {
            State::Out
        } else if self.nowires {
            State::In
        } else {
            self.classifier.state()
        }
    }
    pub fn rejected(&self) -> bool {
        self.rejected
    }
    pub fn no_wires(&self) -> bool {
        self.nowires
    }
    /// Edge(): the last edge with a closest intersection (null edge if none).
    pub fn edge(&self) -> &BRepClassEdge {
        &self.edge
    }
    pub fn edge_parameter(&self) -> f64 {
        self.edge_parameter
    }
    /// Position(): IntRes2d_Position of the closest point on the edge (OCCT leaves it uninitialised until set).
    pub fn position(&self) -> Option<Position> {
        self.position
    }
}
