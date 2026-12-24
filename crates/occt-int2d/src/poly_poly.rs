//! IntCurve_IntPolyPolyGen (two-curve path) as instantiated by Geom2dInt_GInter
//! (Geom2dInt_TheIntPCurvePCurveOfGInter), with its helpers ported privately: IntCurve_Polygon2dGen,
//! IntCurve_DistBetweenPCurvesGen, IntCurve_ExactIntersectionPoint, Intf_InterferencePolygon2d,
//! Intf_SectionPoint and Intf_TangentZone, and the self-intersection path of one curve
//! (`perform_self`, IntCurve_IntPolyPolyGen's "Auto Intersection" with Intf_InterferencePolygon2d's
//! auto interference).

use crate::curve_tool::{proj_find_parameter, CurveTool};
use crate::error::{Error, Result};
use crate::intres2d::{Domain, Intersection, IntersectionPoint, IntersectionSegment, Position, Transition};
use crate::pconic::ParCurve;
use crate::tool::{determine_transition, determine_transition_tan};
use occt_bnd::BndBox2d;
use occt_gp::{precision, Dir2d, Lin2d, Pnt2d, Vec2d, XY};
use occt_math::{epsilon, FunctionSet, FunctionSetRoot, FunctionSetWithDerivatives, Matrix, Vector};

const NBITER_MAX_POLYGON: i32 = 10;
const TOL_CONF_MINI: f64 = 0.0000000001;
const TOL_MINI: f64 = 0.0000000001;
const MAJORATION_DEFLECTION: f64 = 1.5;
const PRCANG: f64 = 1.0e-12; // Precision::Angular()

fn box_get(b: &BndBox2d) -> Result<(f64, f64, f64, f64)> {
    b.get().map_err(|_| Error::Construction("Bnd_Box is void"))
}

/// gp_Lin2d(P1, gp_Dir2d(gp_Vec2d(P1, P2))).Distance(Pm)
fn lin_distance(p1: &Pnt2d, p2: &Pnt2d, pm: &Pnt2d) -> Result<f64> {
    let d = Dir2d::from_vec(&Vec2d::from_points(p1, p2))?;
    Ok(Lin2d::new(*p1, d).distance(pm))
}

// ------------------------------------------------------------------------------------------------------------
// IntCurve_Polygon2dGen

#[derive(Clone)]
struct Polygon2d {
    bx: BndBox2d,
    deflection: f64,
    nb_pnt_in: i32,
    max_nb_points: i32,
    pnts: Vec<Pnt2d>,
    params: Vec<f64>,
    index: Vec<i32>,
    closed: bool,
}

#[inline]
fn calcul_region(x: f64, y: f64, x1: f64, x2: f64, y1: f64, y2: f64) -> i32 {
    let mut r = if x < x1 {
        1
    } else if x > x2 {
        2
    } else {
        0
    };
    if y < y1 {
        r |= 4;
    } else if y > y2 {
        r |= 8;
    }
    r
}

impl Polygon2d {
    fn new(c: &CurveTool, t_nb_pts: i32, d: &Domain, tol: f64) -> Result<Self> {
        let size = if t_nb_pts < 3 { 6 } else { t_nb_pts + t_nb_pts } as usize;
        let nb_pts = if t_nb_pts < 3 { 3 } else { t_nb_pts };
        let mut p = Polygon2d {
            bx: BndBox2d::default(),
            deflection: 0.0,
            nb_pnt_in: nb_pts,
            max_nb_points: nb_pts + nb_pts,
            pnts: vec![Pnt2d::new(0.0, 0.0); size + 1],
            params: vec![0.0; size + 1],
            index: vec![0; size + 1],
            closed: false,
        };
        let binf = d.first_parameter()?;
        let bsup = d.last_parameter()?;
        let mut u = binf;
        let u1 = bsup;
        let du = (u1 - u) / (nb_pts - 1) as f64;
        let mut i = 1usize;
        loop {
            let pt = c.value(u)?;
            p.bx.add_pnt(&pt);
            p.index[i] = i as i32;
            p.pnts[i] = pt;
            p.params[i] = u;
            u += du;
            i += 1;
            if i as i32 > nb_pts {
                break;
            }
        }
        p.deflection = 0.000000001_f64.min(tol / 100.0);
        i = 1;
        u = d.first_parameter()?;
        u += du * 0.5;
        loop {
            let pm = c.value(u)?;
            let p1 = p.pnts[i];
            let p2 = p.pnts[i + 1];
            u += du;
            i += 1;
            let mut dx = p1.x() - p2.x();
            if dx < 0.0 {
                dx = -dx;
            }
            let mut dy = p1.y() - p2.y();
            if dy < 0.0 {
                dy = -dy;
            }
            if dx + dy > 1e-12 {
                let t = lin_distance(&p1, &p2, &pm)?;
                if t > p.deflection {
                    p.deflection = t;
                }
            }
            if (i as i32) >= nb_pts {
                break;
            }
        }
        p.bx.enlarge(p.deflection * MAJORATION_DEFLECTION);
        p.closed = false;
        Ok(p)
    }

    #[inline]
    fn idx(&self, i: i32) -> usize {
        self.index[i as usize] as usize
    }

    fn compute_with_box(&mut self, c: &CurveTool, other: &BndBox2d) -> Result<()> {
        if self.bx.is_out(other) {
            self.nb_pnt_in = 2;
            self.bx.set_void();
        } else {
            let (mut bx0, mut by0, mut bx1, mut by1) = box_get(other)?;
            bx0 -= self.deflection;
            by0 -= self.deflection;
            bx1 += self.deflection;
            by1 += self.deflection;
            let mut max_index_used = 1;
            let mut nbp: i32 = 0;
            let p0 = self.pnts[self.idx(1)];
            let mut rprec = calcul_region(p0.x(), p0.y(), bx0, bx1, by0, by1);
            for i in 2..=self.nb_pnt_in {
                let p2d = self.pnts[self.idx(i)];
                let ri = calcul_region(p2d.x(), p2d.y(), bx0, bx1, by0, by1);
                if (ri & rprec) == 0 {
                    if nbp != 0 {
                        if self.index[nbp as usize] != self.index[(i - 1) as usize] {
                            nbp += 1;
                            self.index[nbp as usize] = self.index[(i - 1) as usize];
                        }
                    } else {
                        nbp += 1;
                        self.index[nbp as usize] = self.index[(i - 1) as usize];
                    }
                    nbp += 1;
                    self.index[nbp as usize] = self.index[i as usize];
                    if self.index[i as usize] > max_index_used {
                        max_index_used = self.index[i as usize];
                    }
                }
                rprec = ri;
            }
            if nbp == 1 {
                self.nb_pnt_in = 2;
                self.bx.set_void();
            } else {
                self.bx.set_void();
                if nbp != 0 {
                    let p = self.pnts[self.idx(1)];
                    self.bx.add_pnt(&p);
                }
                let mut nbpassagedeflection = 0;
                loop {
                    nbpassagedeflection += 1;
                    let mut new_deflection = self.deflection;
                    let mut i = 2;
                    while i <= nbp {
                        let ii = self.index[i as usize] as usize;
                        let iim1 = self.index[(i - 1) as usize] as usize;
                        let pi = self.pnts[ii];
                        let pim1 = self.pnts[iim1];
                        self.bx.add_pnt(&pi);
                        let regi = calcul_region(pi.x(), pi.y(), bx0, bx1, by0, by1);
                        let regim1 = calcul_region(pim1.x(), pim1.y(), bx0, bx1, by0, by1);
                        if (regi & regim1) == 0 {
                            let u = 0.5 * (self.params[ii] + self.params[iim1]);
                            let pm = c.value(u)?;
                            let mut dx = pim1.x() - pi.x();
                            if dx < 0.0 {
                                dx = -dx;
                            }
                            let mut dy = pim1.y() - pi.y();
                            if dy < 0.0 {
                                dy = -dy;
                            }
                            if dx + dy > 1e-12 {
                                let t = lin_distance(&pim1, &pi, &pm)?;
                                if (max_index_used < (self.max_nb_points - 1)) && (t > (self.deflection * 0.5)) {
                                    nbp += 1;
                                    let mut j = nbp;
                                    while j > i {
                                        self.index[j as usize] = self.index[(j - 1) as usize];
                                        j -= 1;
                                    }
                                    max_index_used += 1;
                                    self.index[i as usize] = max_index_used;
                                    self.pnts[max_index_used as usize] = pm;
                                    self.params[max_index_used as usize] = u;
                                    // OCCT evaluates a midpoint and a distance here that it never uses.
                                    let u1m = 0.5 * (u + self.params[self.idx(i - 1)]);
                                    let p1m = c.value(u1m)?;
                                    let _ = lin_distance(&pim1, &pm, &p1m)?;
                                    i -= 1;
                                } else if t > new_deflection {
                                    new_deflection = t;
                                }
                            }
                        }
                        i += 1;
                    }
                    let ratio_deflection =
                        if new_deflection != 0.0 { self.deflection / new_deflection } else { 10.0 };
                    self.deflection = new_deflection;
                    self.nb_pnt_in = nbp;
                    if !((ratio_deflection < 3.0)
                        && (nbpassagedeflection < 3)
                        && (max_index_used < (self.max_nb_points - 2)))
                    {
                        break;
                    }
                }
            }
            self.deflection *= MAJORATION_DEFLECTION;
            self.bx.enlarge(self.deflection);
        }
        self.closed = false;
        Ok(())
    }

    fn approx_param_on_curve(&self, aindex: i32, the_param_on_line: f64) -> f64 {
        let mut index = aindex;
        let mut param_on_line = the_param_on_line;
        if (index == self.nb_pnt_in) && (param_on_line == 0.0) {
            index -= 1;
            param_on_line = 1.0;
        }
        if index == 0 {
            index = 1;
            param_on_line = 0.0;
        }
        let indexp1 = self.idx(index + 1);
        let index = self.idx(index);
        let du = self.params[indexp1] - self.params[index];
        self.params[index] + param_on_line * du
    }

    fn segment(&self, i: i32) -> Result<(Pnt2d, Pnt2d)> {
        let mut ind = i;
        let b = self.pnts[self.idx(i)];
        if i >= self.nb_pnt_in {
            if !self.closed {
                return Err(Error::OutOfRange("IntCurve_Polygon2dGen::Segment!"));
            }
            ind = 0;
        }
        Ok((b, self.pnts[self.idx(ind + 1)]))
    }

    #[inline]
    fn deflection_over_estimation(&self) -> f64 {
        self.deflection
    }
    #[inline]
    fn set_deflection_over_estimation(&mut self, x: f64) {
        self.deflection = x;
        self.bx.enlarge(x);
    }
    #[inline]
    fn nb_segments(&self) -> i32 {
        if self.closed {
            self.nb_pnt_in
        } else {
            self.nb_pnt_in - 1
        }
    }
    /// AutoIntersectionIsPossible(): whether the polygon ever turns back against its first segment.
    fn auto_intersection_is_possible(&self) -> bool {
        let p = |i: i32| self.pnts[self.idx(i)];
        let vref = Vec2d::from_points(&p(1), &p(2));
        (3..=self.nb_pnt_in).any(|i| Vec2d::from_points(&p(i - 1), &p(i)).dot(&vref) < 0.0)
    }

    #[inline]
    fn inf_parameter(&self) -> f64 {
        self.params[self.idx(1)]
    }
    #[inline]
    fn sup_parameter(&self) -> f64 {
        self.params[self.idx(self.nb_pnt_in)]
    }
}

// ------------------------------------------------------------------------------------------------------------
// Intf_SectionPoint, Intf_TangentZone

/// Intf_PIType (EXTERNAL < FACE < EDGE < VERTEX).
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum PIType {
    External,
    Edge,
    Vertex,
}

/// Intf_SectionPoint built by the 2D constructor (IndexO1 = IndexT1 = 0).
#[derive(Clone, Copy, Debug)]
struct SectionPoint {
    pnt: Pnt2d,
    dimen_obje: PIType,
    index_o2: i32,
    param_obje: f64,
    dimen_tool: PIType,
    index_t2: i32,
    param_tool: f64,
    incide: f64,
}

impl SectionPoint {
    #[allow(clippy::too_many_arguments)]
    fn new(pnt: Pnt2d, d1: PIType, a1: i32, p1: f64, d2: PIType, a2: i32, p2: f64, incid: f64) -> Self {
        SectionPoint {
            pnt,
            dimen_obje: d1,
            index_o2: a1,
            param_obje: p1,
            dimen_tool: d2,
            index_t2: a2,
            param_tool: p2,
            incide: incid,
        }
    }
    #[inline]
    fn param_on_first(&self) -> f64 {
        (self.index_o2 - 1) as f64 + self.param_obje
    }
    #[inline]
    fn param_on_second(&self) -> f64 {
        (self.index_t2 - 1) as f64 + self.param_tool
    }
    #[inline]
    fn is_equal(&self, o: &SectionPoint) -> bool {
        self.dimen_obje == o.dimen_obje
            && self.index_o2 == o.index_o2
            && self.dimen_tool == o.dimen_tool
            && self.index_t2 == o.index_t2
    }
}

#[derive(Clone, Debug)]
struct TangentZone {
    result: Vec<SectionPoint>,
    first_min: f64,
    first_max: f64,
    second_min: f64,
    second_max: f64,
}

impl TangentZone {
    fn new() -> Self {
        TangentZone {
            result: Vec::new(),
            first_min: f64::MAX,
            second_min: f64::MAX,
            first_max: -f64::MAX,
            second_max: -f64::MAX,
        }
    }
    fn update(&mut self, pi: &SectionPoint) {
        if self.first_min > pi.param_on_first() {
            self.first_min = pi.param_on_first();
        }
        if self.second_min > pi.param_on_second() {
            self.second_min = pi.param_on_second();
        }
        if self.first_max < pi.param_on_first() {
            self.first_max = pi.param_on_first();
        }
        if self.second_max < pi.param_on_second() {
            self.second_max = pi.param_on_second();
        }
    }
    fn append(&mut self, pi: SectionPoint) {
        self.result.push(pi);
        self.update(&pi);
    }
    fn append_zone(&mut self, tzi: &TangentZone) {
        for p in &tzi.result {
            self.polygon_insert(*p);
        }
    }
    fn polygon_insert(&mut self, pi: SectionPoint) {
        if self.result.is_empty() {
            self.append(pi);
            return;
        }
        if pi.param_on_first() >= self.first_max {
            self.append(pi);
        } else if pi.param_on_first() >= self.first_min {
            self.result.insert(0, pi);
            self.update(&pi);
        } else {
            self.append(pi);
        }
    }
    fn range_contains(&self, p: &SectionPoint) -> bool {
        self.first_min <= p.param_on_first()
            && p.param_on_first() <= self.first_max
            && self.second_min <= p.param_on_second()
            && p.param_on_second() <= self.second_max
    }
    fn has_common_range(&self, o: &TangentZone) -> bool {
        let (a1, b1, a2, b2) = (self.first_min, self.first_max, self.second_min, self.second_max);
        let (c1, d1, c2, d2) = (o.first_min, o.first_max, o.second_min, o.second_max);
        ((c1 <= a1 && a1 <= d1) || (c1 <= b1 && b1 <= d1) || (a1 <= c1 && c1 <= b1))
            && ((c2 <= a2 && a2 <= d2) || (c2 <= b2 && b2 <= d2) || (a2 <= c2 && c2 <= b2))
    }
}

// ------------------------------------------------------------------------------------------------------------
// Intf_InterferencePolygon2d (two polygons, or the auto interference of one)

struct InterferencePolygon2d {
    spoins: Vec<SectionPoint>,
    tzones: Vec<TangentZone>,
    tolerance: f64,
    /// SelfIntf
    self_intf: bool,
    /// oClos
    o_clos: bool,
    /// nbso
    nbso: i32,
}

impl InterferencePolygon2d {
    fn new(o1: &Polygon2d, o2: &Polygon2d) -> Result<Self> {
        let mut s = InterferencePolygon2d {
            spoins: Vec::new(),
            tzones: Vec::new(),
            tolerance: 0.0,
            self_intf: false,
            o_clos: false,
            nbso: 0,
        };
        if !o1.bx.is_out(&o2.bx) {
            s.tolerance = o1.deflection_over_estimation() + o2.deflection_over_estimation();
            if s.tolerance == 0.0 {
                s.tolerance = epsilon(1000.0);
            }
            s.nbso = o1.nb_segments();
            s.o_clos = o1.closed;
            s.interference(o1, o2)?;
            s.clean();
        }
        Ok(s)
    }

    /// Intf_InterferencePolygon2d(Obje): the auto interference of a polygon.
    fn new_self(o: &Polygon2d) -> Result<Self> {
        let mut s = InterferencePolygon2d {
            spoins: Vec::new(),
            tzones: Vec::new(),
            tolerance: o.deflection_over_estimation() * 2.0,
            self_intf: true,
            o_clos: o.closed,
            nbso: 0,
        };
        if s.tolerance == 0.0 {
            s.tolerance = epsilon(1000.0);
        }
        s.interference_self(o)?;
        s.clean();
        Ok(s)
    }

    /// Interference(Obje): every segment against the ones after it.
    fn interference_self(&mut self, o: &Polygon2d) -> Result<()> {
        let n = o.nb_segments();
        let d = o.deflection_over_estimation();
        self.nbso = n;
        for i1 in 1..=n {
            let mut bso = BndBox2d::default();
            let (p1b, p1e) = o.segment(i1)?;
            bso.add_pnt(&p1b);
            bso.add_pnt(&p1e);
            bso.enlarge(d);
            if !o.bx.is_out(&bso) {
                for i2 in i1 + 1..=n {
                    let mut bst = BndBox2d::default();
                    let (p2b, p2e) = o.segment(i2)?;
                    bst.add_pnt(&p2b);
                    bst.add_pnt(&p2e);
                    bst.enlarge(d);
                    if !bso.is_out(&bst) {
                        self.intersect(i1, i2, &p1b, &p1e, &p2b, &p2e);
                    }
                }
            }
        }
        Ok(())
    }

    fn interference(&mut self, o1: &Polygon2d, o2: &Polygon2d) -> Result<()> {
        let n1 = o1.nb_segments();
        let n2 = o2.nb_segments();
        let d1 = o1.deflection_over_estimation();
        let d2 = o2.deflection_over_estimation();
        for i1 in 1..=n1 {
            let mut bso = BndBox2d::default();
            let (p1b, p1e) = o1.segment(i1)?;
            bso.add_pnt(&p1b);
            bso.add_pnt(&p1e);
            bso.enlarge(d1);
            if !o2.bx.is_out(&bso) {
                for i2 in 1..=n2 {
                    let mut bst = BndBox2d::default();
                    let (p2b, p2e) = o2.segment(i2)?;
                    bst.add_pnt(&p2b);
                    bst.add_pnt(&p2e);
                    bst.enlarge(d2);
                    if !bso.is_out(&bst) {
                        self.intersect(i1, i2, &p1b, &p1e, &p2b, &p2e);
                    }
                }
            }
        }
        Ok(())
    }

    fn clean(&mut self) {
        let nb_it = self.tzones.len() as i32;
        let mut decal = 0i32;
        // Only1Seg is declared once, outside the loop, and only reset in one branch (as in OCCT).
        let mut only1seg = false;
        for ltz in 1..=nb_it {
            let z = (ltz - decal) as usize - 1;
            let mut tsp = 0usize;
            let mut tsps = 0usize;
            let delta1 = self.tzones[z].first_max - self.tzones[z].first_min;
            let delta2 = self.tzones[z].second_max - self.tzones[z].second_min;
            if delta1 < 1.0 && delta2 < 1.0 {
                only1seg = true;
            }
            if delta1 == 0.0 || delta2 == 0.0 {
                only1seg = true;
            }
            let npts = self.tzones[z].result.len();
            for lpi in 1..=npts {
                let pi1 = &self.tzones[z].result[lpi - 1];
                if pi1.incide <= PRCANG {
                    tsp = 0;
                    tsps = 0;
                    break;
                }
                let dim1 = pi1.dimen_obje;
                let dim2 = pi1.dimen_tool;
                if dim1 == PIType::Edge && dim2 == PIType::Edge {
                    tsps = 0;
                    if tsp > 0 {
                        tsp = 0;
                        only1seg = false;
                        break;
                    }
                    tsp = lpi;
                } else if dim1 != PIType::External && dim2 != PIType::External {
                    tsps = lpi;
                }
            }
            if tsp > 0 {
                let p = self.tzones[z].result[tsp - 1];
                self.spoins.push(p);
                self.tzones.remove(z);
                decal += 1;
            } else if only1seg && tsps != 0 {
                let p = self.tzones[z].result[tsps - 1];
                self.spoins.push(p);
                self.tzones.remove(z);
                decal += 1;
            }
        }
        let nb_it = self.spoins.len() as i32;
        let mut decal = 0i32;
        for lpi in 1..=nb_it {
            let k = (lpi - decal) as usize - 1;
            for ltz in 0..self.tzones.len() {
                if self.tzones[ltz].range_contains(&self.spoins[k]) {
                    self.spoins.remove(k);
                    decal += 1;
                    break;
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn intersect(&mut self, i_obje1: i32, i_obje2: i32, beg_o: &Pnt2d, end_o: &Pnt2d, beg_t: &Pnt2d, end_t: &Pnt2d) {
        if self.self_intf && (i_obje1 - i_obje2).abs() <= 1 {
            return;
        }
        let tolerance = self.tolerance;
        let mut nbpi: usize = 0;
        // OCCT's arrays hold 8 doubles, indexed from 1; a little slack keeps the rare 8th entry in bounds.
        let mut par_o = [0.0f64; 10];
        let mut par_t = [0.0f64; 10];
        let mut the_pi: Vec<SectionPoint> = Vec::new();
        let seg_t: XY = end_t.xy() - beg_t.xy();
        let seg_o: XY = end_o.xy() - beg_o.xy();
        let lg_t = seg_t.dot(seg_t).sqrt();
        if lg_t <= 0.0 {
            return;
        }
        let lg_o = seg_o.dot(seg_o).sqrt();
        if lg_o <= 0.0 {
            return;
        }
        let sig_ps = if seg_o.dot(seg_t) > 0.0 { 1.0 } else { -1.0 };
        let floatgap = epsilon(lg_o + lg_t);
        let sin_teta = (seg_o.cross_magnitude(seg_t) / lg_o) / lg_t;
        let mut ray_intf = 0.0;
        if sin_teta > 0.0 {
            ray_intf = tolerance / sin_teta;
        }
        use PIType::{Edge, External, Vertex};
        let db_ot = (beg_o.xy() - beg_t.xy()).crossed(seg_t) / lg_t;
        let db_obt = beg_o.distance(beg_t);
        let db_oet = beg_o.distance(end_t);
        if db_ot.abs() <= tolerance {
            if db_obt <= tolerance {
                nbpi += 1;
                par_o[nbpi] = 0.0;
                par_t[nbpi] = 0.0;
                the_pi.push(SectionPoint::new(*beg_o, Vertex, i_obje1, 0.0, Vertex, i_obje2, 0.0, sin_teta));
            }
            if db_oet <= tolerance {
                nbpi += 1;
                par_o[nbpi] = 0.0;
                par_t[nbpi] = 1.0;
                the_pi.push(SectionPoint::new(*beg_o, Vertex, i_obje1, 0.0, Vertex, i_obje2 + 1, 0.0, sin_teta));
            }
            if db_obt > tolerance && db_oet > tolerance && db_obt + db_oet <= (lg_t + tolerance) {
                nbpi += 1;
                par_o[nbpi] = 0.0;
                par_t[nbpi] = db_obt / lg_t;
                the_pi.push(SectionPoint::new(*beg_o, Vertex, i_obje1, 0.0, Edge, i_obje2, par_t[nbpi], sin_teta));
            }
        }
        let de_ot = (end_o.xy() - beg_t.xy()).crossed(seg_t) / lg_t;
        let de_obt = end_o.distance(beg_t);
        let de_oet = end_o.distance(end_t);
        if de_ot.abs() <= tolerance {
            if de_obt <= tolerance {
                nbpi += 1;
                par_o[nbpi] = 1.0;
                par_t[nbpi] = 0.0;
                the_pi.push(SectionPoint::new(*end_o, Vertex, i_obje1 + 1, 0.0, Vertex, i_obje2, 0.0, sin_teta));
            }
            if de_oet <= tolerance {
                nbpi += 1;
                par_o[nbpi] = 1.0;
                par_t[nbpi] = 1.0;
                the_pi.push(SectionPoint::new(*end_o, Vertex, i_obje1 + 1, 0.0, Vertex, i_obje2 + 1, 0.0, sin_teta));
            }
            if de_obt > tolerance && de_oet > tolerance && de_obt + de_oet <= (lg_t + tolerance) {
                nbpi += 1;
                par_o[nbpi] = 1.0;
                par_t[nbpi] = de_obt / lg_t;
                the_pi.push(SectionPoint::new(
                    *end_o,
                    Vertex,
                    i_obje1 + 1,
                    0.0,
                    Edge,
                    i_obje2,
                    par_t[nbpi],
                    sin_teta,
                ));
            }
        }
        let db_to = (beg_t.xy() - beg_o.xy()).crossed(seg_o) / lg_o;
        if db_to.abs() <= tolerance && db_obt > tolerance && de_obt > tolerance && db_obt + de_obt <= (lg_o + tolerance)
        {
            nbpi += 1;
            par_o[nbpi] = db_obt / lg_o;
            par_t[nbpi] = 0.0;
            the_pi.push(SectionPoint::new(*beg_t, Edge, i_obje1, par_o[nbpi], Vertex, i_obje2, 0.0, sin_teta));
        }
        let de_to = (end_t.xy() - beg_o.xy()).crossed(seg_o) / lg_o;
        if de_to.abs() <= tolerance && db_oet > tolerance && de_oet > tolerance && db_oet + de_oet <= (lg_o + tolerance)
        {
            nbpi += 1;
            par_o[nbpi] = db_oet / lg_o;
            par_t[nbpi] = 1.0;
            the_pi.push(SectionPoint::new(*end_t, Edge, i_obje1, par_o[nbpi], Vertex, i_obje2 + 1, 0.0, sin_teta));
        }

        let mut edge_sp = false;
        let mut par_osp = 0.0;
        let mut par_tsp = 0.0;
        let pnt_at = |t: f64| Pnt2d::new(beg_o.x() + (seg_o.x * t), beg_o.y() + (seg_o.y * t));
        if (db_ot - de_ot).abs() > floatgap && (db_to - de_to).abs() > floatgap {
            par_osp = db_ot / (db_ot - de_ot);
            par_tsp = db_to / (db_to - de_to);
            if db_ot * de_ot <= 0.0 && db_to * de_to <= 0.0 {
                edge_sp = true;
            } else if nbpi == 0 {
                return;
            }
            if nbpi == 0 && sin_teta > PRCANG {
                nbpi += 1;
                par_o[nbpi] = par_osp;
                par_t[nbpi] = par_tsp;
                the_pi.push(SectionPoint::new(pnt_at(par_osp), Edge, i_obje1, par_osp, Edge, i_obje2, par_tsp, sin_teta));
            } else if ray_intf >= tolerance {
                let delta_o = ray_intf / lg_o;
                let delta_t = ray_intf / lg_t;
                let mut par_odeb = par_osp - delta_o;
                let mut par_ofin = par_osp + delta_o;
                let mut par_tdeb = par_tsp - sig_ps * delta_t;
                let mut par_tfin = par_tsp + sig_ps * delta_t;
                if nbpi == 0 {
                    par_o[1] = par_odeb;
                    par_o[2] = par_ofin;
                    par_t[1] = par_tdeb;
                    par_t[2] = par_tfin;
                    while nbpi < 2 {
                        nbpi += 1;
                        the_pi.push(SectionPoint::new(
                            pnt_at(par_o[nbpi]),
                            External,
                            i_obje1,
                            par_o[nbpi],
                            External,
                            i_obje2,
                            par_t[nbpi],
                            sin_teta,
                        ));
                    }
                } else if nbpi == 1 {
                    let mut ok = true;
                    if 0.0 < par_odeb && par_odeb < 1.0 && 0.0 < par_tdeb && par_tdeb < 1.0 {
                        par_o[nbpi + 1] = par_odeb;
                        par_t[nbpi + 1] = par_tdeb;
                    } else if 0.0 < par_ofin && par_ofin < 1.0 && 0.0 < par_tfin && par_tfin < 1.0 {
                        par_o[nbpi + 1] = par_ofin;
                        par_t[nbpi + 1] = par_tfin;
                    } else {
                        ok = false;
                    }
                    if ok {
                        let p = pnt_at(par_o[nbpi + 1]);
                        if the_pi[0].pnt.distance(&p) >= (tolerance / 4.0) {
                            nbpi += 1;
                            the_pi.push(SectionPoint::new(
                                p,
                                External,
                                i_obje1,
                                par_o[nbpi],
                                External,
                                i_obje2,
                                par_t[nbpi],
                                sin_teta,
                            ));
                        }
                    }
                } else {
                    let mut par_omin = par_o[1];
                    let mut par_omax = par_o[1];
                    let mut par_tmin = par_t[1];
                    let mut par_tmax = par_t[1];
                    for i in 2..=nbpi {
                        par_omin = par_omin.min(par_o[i]);
                        par_omax = par_omax.max(par_o[i]);
                        par_tmin = par_tmin.min(par_t[i]);
                        par_tmax = par_tmax.max(par_t[i]);
                    }
                    if par_odeb < 0.0 {
                        let delta = -par_odeb;
                        par_odeb = 0.0;
                        par_tdeb += sig_ps * (delta * (delta_t / delta_o));
                    }
                    if par_ofin > 1.0 {
                        let delta = par_ofin - 1.0;
                        par_ofin = 1.0;
                        par_tfin -= sig_ps * (delta * (delta_t / delta_o));
                    }
                    if sig_ps > 0.0 {
                        if par_tdeb < 0.0 {
                            let delta = -par_tdeb;
                            par_tdeb = 0.0;
                            par_odeb += delta * (delta_o / delta_t);
                        }
                        if par_tfin > 1.0 {
                            let delta = par_tfin - 1.0;
                            par_tfin = 1.0;
                            par_ofin -= delta * (delta_o / delta_t);
                        }
                    } else {
                        if par_tdeb > 1.0 {
                            let delta = par_tdeb - 1.0;
                            par_tdeb = 1.0;
                            par_odeb += delta * (delta_o / delta_t);
                        }
                        if par_tfin < 0.0 {
                            let delta = -par_tfin;
                            par_tfin = 0.0;
                            par_ofin -= delta * (delta_o / delta_t);
                        }
                    }
                    if (par_odeb < par_omin && par_omin > 0.0)
                        || (sig_ps > 0.0 && par_tdeb < par_tmin && par_tmin > 0.0)
                        || (sig_ps < 0.0 && par_tdeb > par_tmax && par_tmax < 1.0)
                    {
                        nbpi += 1;
                        par_o[nbpi] = 0.0f64.max(1.0f64.min(par_odeb));
                        par_t[nbpi] = 0.0f64.max(1.0f64.min(par_tdeb));
                        the_pi.push(SectionPoint::new(
                            pnt_at(par_o[nbpi]),
                            External,
                            i_obje1,
                            par_o[nbpi],
                            External,
                            i_obje2,
                            par_t[nbpi],
                            sin_teta,
                        ));
                    }
                    if (par_ofin > par_omax && par_omax < 1.0)
                        || (sig_ps < 0.0 && par_tfin < par_tmin && par_tmin > 0.0)
                        || (sig_ps > 0.0 && par_tfin > par_tmax && par_tmax < 1.0)
                    {
                        nbpi += 1;
                        par_o[nbpi] = 1.0f64.min(0.0f64.max(par_ofin));
                        par_t[nbpi] = 1.0f64.min(0.0f64.max(par_tfin));
                        the_pi.push(SectionPoint::new(
                            pnt_at(par_o[nbpi]),
                            External,
                            i_obje1,
                            par_o[nbpi],
                            External,
                            i_obje2,
                            par_t[nbpi],
                            sin_teta,
                        ));
                    }
                }
            }
        }

        // Near-duplicate removal shifts the points but not parO/parT, and leaves the sequence's length (as in
        // OCCT).
        loop {
            let mut suppr = false;
            let mut i = 2;
            while !suppr && i <= nbpi {
                let d = the_pi[i - 1].pnt.distance(&the_pi[i - 2].pnt) * 50.0;
                if d < lg_t && d < lg_o {
                    for j in i..nbpi {
                        the_pi[j - 1] = the_pi[j];
                    }
                    nbpi -= 1;
                    suppr = true;
                }
                i += 1;
            }
            if !suppr {
                break;
            }
        }

        if nbpi == 1 {
            if edge_sp {
                // (OCCT also stores parOSP/parTSP in parO[1]/parT[1], never read afterwards.)
                the_pi[0] = SectionPoint::new(pnt_at(par_osp), Edge, i_obje1, par_osp, Edge, i_obje2, par_tsp, sin_teta);
            }
            if !self.self_intf {
                let contains = self.spoins.iter().any(|s| the_pi[0].is_equal(s));
                if !contains {
                    self.spoins.push(the_pi[0]);
                }
            } else if i_obje2 - i_obje1 != 1 && (!self.o_clos || i_obje1 != 1 || i_obje2 != self.nbso) {
                self.spoins.push(the_pi[0]);
            }
        } else if nbpi >= 2 {
            let mut tz = TangentZone::new();
            if nbpi == 2 {
                tz.polygon_insert(the_pi[0]);
                tz.polygon_insert(the_pi[1]);
            } else {
                let mut lmin = 1;
                let mut lmax = 1;
                for lpj in 2..=nbpi {
                    if par_o[lpj] < par_o[lmin] {
                        lmin = lpj;
                    } else if par_o[lpj] > par_o[lmax] {
                        lmax = lpj;
                    }
                }
                tz.polygon_insert(the_pi[lmin - 1]);
                tz.polygon_insert(the_pi[lmax - 1]);
                let mut ltmin = 1;
                let mut ltmax = 1;
                for lpj in 2..=nbpi {
                    if par_t[lpj] < par_t[ltmin] {
                        ltmin = lpj;
                    } else if par_t[lpj] > par_t[ltmax] {
                        ltmax = lpj;
                    }
                }
                if ltmin != lmin && ltmin != lmax {
                    tz.polygon_insert(the_pi[ltmin - 1]);
                }
                if ltmax != lmin && ltmax != lmax {
                    tz.polygon_insert(the_pi[ltmax - 1]);
                }
            }
            if edge_sp {
                tz.polygon_insert(SectionPoint::new(
                    pnt_at(par_osp),
                    Edge,
                    i_obje1,
                    par_osp,
                    Edge,
                    i_obje2,
                    par_tsp,
                    sin_teta,
                ));
            }
            let lindex: Vec<usize> =
                (0..self.tzones.len()).filter(|&k| tz.has_common_range(&self.tzones[k])).collect();
            if lindex.is_empty() {
                self.tzones.push(tz);
            } else {
                let first = lindex[0];
                self.tzones[first].append_zone(&tz);
                for (decal, &index) in lindex[1..].iter().enumerate() {
                    let z = self.tzones.remove(index - decal);
                    self.tzones[first].append_zone(&z);
                }
            }
        }
    }
}

// ------------------------------------------------------------------------------------------------------------
// IntCurve_DistBetweenPCurvesGen, IntCurve_ExactIntersectionPoint

struct DistBetweenPCurves<'a> {
    c1: &'a CurveTool<'a>,
    c2: &'a CurveTool<'a>,
    err: Option<Error>,
}

impl DistBetweenPCurves<'_> {
    fn keep<T: Default>(&mut self, r: Result<T>) -> T {
        match r {
            Ok(v) => v,
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
                T::default()
            }
        }
    }
}

impl FunctionSet for DistBetweenPCurves<'_> {
    fn nb_variables(&self) -> i32 {
        2
    }
    fn nb_equations(&self) -> i32 {
        2
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let p1 = self.c1.value(x[1]);
        let p1 = self.keep(p1);
        let p2 = self.c2.value(x[2]);
        let p2 = self.keep(p2);
        f[1] = p1.x() - p2.x();
        f[2] = p1.y() - p2.y();
        true
    }
}

impl FunctionSetWithDerivatives for DistBetweenPCurves<'_> {
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let r = self.c1.d1(x[1]);
        let (_, t) = self.keep(r);
        d[(1, 1)] = t.x();
        d[(2, 1)] = t.y();
        let r = self.c2.d1(x[2]);
        let (_, t) = self.keep(r);
        d[(1, 2)] = -(t.x());
        d[(2, 2)] = -(t.y());
        true
    }
    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        let r = self.c1.d1(x[1]);
        let (p1, t) = self.keep(r);
        d[(1, 1)] = t.x();
        d[(2, 1)] = t.y();
        let r = self.c2.d1(x[2]);
        let (p2, t) = self.keep(r);
        d[(1, 2)] = -(t.x());
        d[(2, 2)] = -(t.y());
        f[1] = p1.x() - p2.x();
        f[2] = p1.y() - p2.y();
        true
    }
}

struct ExactIntersectionPoint<'a> {
    nbroots: i32,
    my_tol: f64,
    fct_dist: DistBetweenPCurves<'a>,
    tolerance_vector: Vector,
    binf: Vector,
    bsup: Vector,
    starting_point: Vector,
    root: Vector,
    an_error_occurred: bool,
}

impl<'a> ExactIntersectionPoint<'a> {
    fn new(c1: &'a CurveTool<'a>, c2: &'a CurveTool<'a>, tol: f64) -> Self {
        let mut tv = Vector::new(1, 2);
        tv[1] = c1.eps_x();
        tv[2] = c2.eps_x();
        ExactIntersectionPoint {
            nbroots: 0,
            my_tol: tol * tol,
            fct_dist: DistBetweenPCurves { c1, c2, err: None },
            tolerance_vector: tv,
            binf: Vector::new(1, 2),
            bsup: Vector::new(1, 2),
            starting_point: Vector::new(1, 2),
            root: Vector::new(1, 2),
            an_error_occurred: false,
        }
    }

    fn perform(
        &mut self,
        poly1: &Polygon2d,
        poly2: &Polygon2d,
        num_seg_on1: &mut i32,
        num_seg_on2: &mut i32,
        param_on_seg1: &mut f64,
        param_on_seg2: &mut f64,
    ) -> Result<()> {
        if *num_seg_on1 >= poly1.nb_segments() && *param_on_seg1 == 0.0 {
            *num_seg_on1 -= 1;
            *param_on_seg1 = 1.0;
        }
        if *num_seg_on2 >= poly2.nb_segments() && *param_on_seg2 == 0.0 {
            *num_seg_on2 -= 1;
            *param_on_seg2 = 1.0;
        }
        if *num_seg_on1 <= 0 {
            *num_seg_on1 = 1;
            *param_on_seg1 = 0.0;
        }
        if *num_seg_on2 <= 0 {
            *num_seg_on2 = 1;
            *param_on_seg2 = 0.0;
        }
        let (n1, n2) = (*num_seg_on1, *num_seg_on2);
        self.starting_point[1] = poly1.approx_param_on_curve(n1, *param_on_seg1);
        self.binf[1] = if n1 <= 2 { poly1.inf_parameter() } else { poly1.approx_param_on_curve(n1 - 1, 0.0) };
        self.bsup[1] = if n1 >= (poly1.nb_segments() - 2) {
            poly1.sup_parameter()
        } else {
            poly1.approx_param_on_curve(n1 + 2, 0.0)
        };
        self.starting_point[2] = poly2.approx_param_on_curve(n2, *param_on_seg2);
        self.binf[2] = if n2 <= 2 { poly2.inf_parameter() } else { poly2.approx_param_on_curve(n2 - 1, 0.0) };
        self.bsup[2] = if n2 >= (poly2.nb_segments() - 2) {
            poly2.sup_parameter()
        } else {
            poly2.approx_param_on_curve(n2 + 2, 0.0)
        };
        self.math_perform()?;
        if self.nbroots == 0 {
            self.widen(poly1, n1, 1)?;
            if self.nbroots == 0 {
                self.widen(poly2, n2, 2)?;
            }
        }
        Ok(())
    }

    /// The two do/while searches that move one bound outwards, segment by segment, then by halves.
    fn widen(&mut self, poly: &Polygon2d, num_seg: i32, k: i32) -> Result<()> {
        let mut diff = 1;
        let an_binf = self.binf[k];
        let an_bsup = self.bsup[k];
        loop {
            diff += 1;
            if (num_seg - diff) <= 1 {
                self.binf[k] = poly.inf_parameter();
                diff = 0;
            } else {
                self.binf[k] = poly.approx_param_on_curve(num_seg - diff, 0.0);
            }
            self.math_perform()?;
            if diff > 3 {
                diff += num_seg / 2;
            }
            if !(self.nbroots == 0 && diff != 0) {
                break;
            }
        }
        if self.nbroots == 0 {
            self.binf[k] = an_binf;
            diff = 1;
            loop {
                diff += 1;
                if (num_seg + diff) >= (poly.nb_segments() - 1) {
                    self.bsup[k] = poly.sup_parameter();
                    diff = 0;
                } else {
                    self.bsup[k] = poly.approx_param_on_curve(num_seg + 1 + diff, 0.0);
                }
                self.math_perform()?;
                if diff > 3 {
                    diff += 1 + (poly.nb_segments() - num_seg) / 2;
                }
                if !(self.nbroots == 0 && diff != 0) {
                    break;
                }
            }
        }
        self.bsup[k] = an_bsup;
        Ok(())
    }

    fn math_perform(&mut self) -> Result<()> {
        let mut fct = FunctionSetRoot::with_tolerance(&self.fct_dist, &self.tolerance_vector, 60);
        fct.perform_bounded(&mut self.fct_dist, &self.starting_point, &self.binf, &self.bsup, false);
        if let Some(e) = self.fct_dist.err.take() {
            return Err(e);
        }
        if fct.is_done() {
            self.root = fct.root().map_err(|_| Error::NotDone)?.clone();
            self.nbroots = 1;
            let mut xy = Vector::new(1, 2);
            self.fct_dist.value(&self.root, &mut xy);
            if let Some(e) = self.fct_dist.err.take() {
                return Err(e);
            }
            let dist2 = xy[1] * xy[1] + xy[2] * xy[2];
            if dist2 > self.my_tol {
                self.nbroots = 0;
            }
        } else {
            self.an_error_occurred = true;
            self.nbroots = 0;
        }
        Ok(())
    }
}

// ------------------------------------------------------------------------------------------------------------
// IntCurve_IntPolyPolyGen

/// Geom2dInt_TheIntPCurvePCurveOfGInter
pub(crate) struct IntPolyPoly {
    pub(crate) base: Intersection,
    dom1: Domain,
    dom2: Domain,
    min_pnt_nb: i32,
}

fn pos_bits(p1: Position, p2: Position, seg: &mut i32) {
    if p1 == Position::Head {
        if p2 == Position::Head {
            *seg |= 1;
        } else if p2 == Position::End {
            *seg |= 2;
        }
    } else if p1 == Position::End {
        if p2 == Position::Head {
            *seg |= 4;
        } else if p2 == Position::End {
            *seg |= 8;
        }
    }
}

fn mark(p1: Position, p2: Position, h1: &mut bool, e1: &mut bool, h2: &mut bool, e2: &mut bool) {
    if p1 == Position::Head {
        *h1 = true;
    } else if p1 == Position::End {
        *e1 = true;
    }
    if p2 == Position::Head {
        *h2 = true;
    } else if p2 == Position::End {
        *e2 = true;
    }
}

/// Position of a point against a domain's ends (first end tested first).
fn domain_position(p: &Pnt2d, d: &Domain) -> Result<Position> {
    Ok(if p.distance(d.first_point()?) <= d.first_tolerance()? {
        Position::Head
    } else if p.distance(d.last_point()?) <= d.last_tolerance()? {
        Position::End
    } else {
        Position::Middle
    })
}

#[allow(clippy::too_many_arguments)]
fn head_or_end_point(
    d1: &Domain,
    c1: &CurveTool,
    tu: f64,
    d2: &Domain,
    c2: &CurveTool,
    tv: f64,
    tol_conf: f64,
    int_pt: &mut IntersectionPoint,
    head_on1: &mut bool,
    head_on2: &mut bool,
    end_on1: &mut bool,
    end_on2: &mut bool,
    pos_segment: i32,
) -> Result<bool> {
    let _ = tol_conf;
    let mut u = tu;
    let mut v = tv;
    let svu = u;
    let svv = v;
    let (mut p1, mut t1) = c1.d1(u)?;
    let (mut p2, mut t2) = c2.d1(v)?;
    let mut pos1 = Position::Middle;
    let mut pos2 = Position::Middle;
    let mut trans1 = Transition::default();
    let mut trans2 = Transition::default();
    let mut sp1 = Pnt2d::new(0.0, 0.0);
    if p2.distance(d1.first_point()?) <= d1.first_tolerance()? {
        pos1 = Position::Head;
        *head_on1 = true;
        sp1 = *d1.first_point()?;
        u = d1.first_parameter()?;
    } else if p2.distance(d1.last_point()?) <= d1.last_tolerance()? {
        pos1 = Position::End;
        *end_on1 = true;
        sp1 = *d1.last_point()?;
        u = d1.last_parameter()?;
    } else if p1.distance(d2.first_point()?) <= d2.first_tolerance()? {
        pos2 = Position::Head;
        *head_on2 = true;
        v = d2.first_parameter()?;
    } else if p1.distance(d2.last_point()?) <= d2.last_tolerance()? {
        pos2 = Position::End;
        *end_on2 = true;
        v = d2.last_parameter()?;
    }
    let eps_x1 = c1.eps_x();
    let eps_x2 = c2.eps_x();
    if (pos1 != Position::Middle) || (pos2 != Position::Middle) {
        if pos1 == Position::Middle {
            if (u - d1.first_parameter()?).abs() <= eps_x1 {
                pos1 = Position::Head;
                p1 = *d1.first_point()?;
                *head_on1 = true;
            } else if (u - d1.last_parameter()?).abs() <= eps_x1 {
                pos1 = Position::End;
                p1 = *d1.last_point()?;
                *end_on1 = true;
            }
        } else if u != tu {
            p1 = sp1;
        }
        if pos2 == Position::Middle {
            if (v - d2.first_parameter()?).abs() <= eps_x2 {
                pos2 = Position::Head;
                *head_on2 = true;
                p2 = *d2.first_point()?;
                // (OCCT sets P2 = P1 otherwise; P2 is not read again on that path.)
                if pos1 != Position::Middle {
                    p1.set_coord(0.5 * (p1.x() + p2.x()), 0.5 * (p1.y() + p2.y()));
                }
            } else if (v - d2.last_parameter()?).abs() <= eps_x2 {
                pos2 = Position::End;
                *end_on2 = true;
                p2 = *d2.last_point()?;
                // (OCCT sets P2 = P1 otherwise; P2 is not read again on that path.)
                if pos1 != Position::Middle {
                    p1.set_coord(0.5 * (p1.x() + p2.x()), 0.5 * (p1.y() + p2.y()));
                }
            }
        }
        if pos1 == Position::Head {
            if (pos2 == Position::Head) && (pos_segment & 1) != 0 {
                return Ok(false);
            }
            if (pos2 == Position::End) && (pos_segment & 2) != 0 {
                return Ok(false);
            }
        } else if pos1 == Position::End {
            if (pos2 == Position::Head) && (pos_segment & 4) != 0 {
                return Ok(false);
            }
            if (pos2 == Position::End) && (pos_segment & 8) != 0 {
                return Ok(false);
            }
        }
        if !determine_transition_tan(pos1, &t1, &mut trans1, pos2, &t2, &mut trans2) {
            let mut n1 = Vec2d::new(0.0, 0.0);
            let mut n2 = Vec2d::new(0.0, 0.0);
            (p1, t1) = c1.d2(svu, &mut n1)?;
            (p2, t2) = c2.d2(svv, &mut n2)?;
            let _ = p2;
            determine_transition(pos1, &mut t1, &n1, &mut trans1, pos2, &mut t2, &n2, &mut trans2);
        }
        int_pt.set_values(p1, u, v, trans1, trans2, false);
        Ok(true)
    } else {
        Ok(false)
    }
}

impl IntPolyPoly {
    pub(crate) fn new() -> Self {
        IntPolyPoly { base: Intersection::default(), dom1: Domain::default(), dom2: Domain::default(), min_pnt_nb: 20 }
    }

    /// Perform(C1, D1, C2, D2, TolConf, Tol)
    pub(crate) fn perform(
        &mut self,
        c1: &CurveTool,
        d1: &Domain,
        c2: &CurveTool,
        d2: &Domain,
        the_tol_conf: f64,
        the_tol: f64,
    ) -> Result<()> {
        self.base.reset_fields();
        self.dom1 = *d1;
        self.dom2 = *d2;
        let du = d1.last_parameter()? - d1.first_parameter()?;
        let dv = d2.last_parameter()? - d2.first_parameter()?;
        let tl = if the_tol < TOL_MINI { TOL_MINI } else { the_tol };
        let tl_conf = if the_tol_conf < TOL_CONF_MINI { TOL_CONF_MINI } else { the_tol_conf };
        self.perform_iter(c1, d1, c2, d2, tl_conf, tl, 0, du, dv)?;
        let (mut head_on1, mut head_on2, mut end_on1, mut end_on2) = (false, false, false, false);
        let mut pos_segment = 0;
        for p in self.base.points() {
            let p1 = p.transition_of_first().position_on_curve();
            let p2 = p.transition_of_second().position_on_curve();
            mark(p1, p2, &mut head_on1, &mut end_on1, &mut head_on2, &mut end_on2);
            pos_bits(p1, p2, &mut pos_segment);
        }
        for s in self.base.segments() {
            for p in [s.first_point()?, s.last_point()?] {
                let p1 = p.transition_of_first().position_on_curve();
                let p2 = p.transition_of_second().position_on_curve();
                mark(p1, p2, &mut head_on1, &mut end_on1, &mut head_on2, &mut end_on2);
                pos_bits(p1, p2, &mut pos_segment);
            }
        }
        let u0 = d1.first_parameter()?;
        let u1 = d1.last_parameter()?;
        let v0 = d2.first_parameter()?;
        let v1 = d2.last_parameter()?;
        let mut int_pt = IntersectionPoint::default();
        let f1 = d1.first_tolerance()? != 0.0;
        let l1 = d1.last_tolerance()? != 0.0;
        let f2 = d2.first_tolerance()? != 0.0;
        let l2 = d2.last_tolerance()? != 0.0;
        for (cond, u, v) in [(f1 || f2, u0, v0), (f1 || l2, u0, v1), (l1 || f2, u1, v0), (l1 || l2, u1, v1)] {
            if cond
                && head_or_end_point(
                    d1,
                    c1,
                    u,
                    d2,
                    c2,
                    v,
                    the_tol_conf,
                    &mut int_pt,
                    &mut head_on1,
                    &mut head_on2,
                    &mut end_on1,
                    &mut end_on2,
                    pos_segment,
                )?
            {
                self.base.insert(int_pt);
            }
        }
        Ok(())
    }

    /// Perform(C1, D1, TolConf, Tol): the self-intersections of one curve (OCCT's "Auto Intersection").
    pub(crate) fn perform_self(&mut self, c1: &CurveTool, d1: &Domain, the_tol_conf: f64, the_tol: f64) -> Result<()> {
        self.base.reset_fields();
        self.dom1 = *d1;
        self.dom2 = *d1;
        let tl = if the_tol < TOL_MINI { TOL_MINI } else { the_tol };
        let tl_conf = if the_tol_conf < TOL_CONF_MINI { TOL_CONF_MINI } else { the_tol_conf };
        // (OCCT goes on to work out PosSegment from the points found, and never uses it.)
        self.perform_self_iter(c1, d1, tl_conf, tl, 0)
    }

    /// Perform(C1, D1, TolConf, Tol, NbIter, DeltaU, DeltaV) of one curve against itself.
    fn perform_self_iter(&mut self, c1: &CurveTool, d1: &Domain, tol_conf: f64, tol: f64, nb_iter: i32) -> Result<()> {
        self.base.done = false;
        let mut nbsamples = c1.nb_samples(d1.first_parameter()?, d1.last_parameter()?)?;
        if nb_iter > 3 || (nb_iter > 2 && nbsamples > 100) {
            return Ok(());
        }
        // Twice the samples of a curve against another: a self-intersecting curve's polygon at
        // the usual spacing is often far from the curve.
        nbsamples *= 2;
        if nb_iter > 0 {
            nbsamples = (3 * (nbsamples * nb_iter)) / 2;
        }
        let mut poly1 = Polygon2d::new(c1, nbsamples, d1, tol)?;
        if !poly1.auto_intersection_is_possible() {
            self.base.done = true;
            return Ok(());
        }
        if poly1.deflection_over_estimation() < tol_conf {
            poly1.set_deflection_over_estimation(tol_conf);
        }
        let inter_pp = InterferencePolygon2d::new_self(&poly1)?;
        let mut eip = ExactIntersectionPoint::new(c1, c1, tol_conf);

        // Section points, in order of their segment on the first copy then on the second, the
        // repeats of a pair of segments dropped.
        let mut order: Vec<usize> = (0..inter_pp.spoins.len()).collect();
        order.sort_by_key(|&k| (inter_pp.spoins[k].index_o2, inter_pp.spoins[k].index_t2));
        let mut keep = vec![true; order.len()];
        for i in 1..order.len() {
            let (a, b) = (&inter_pp.spoins[order[i - 1]], &inter_pp.spoins[order[i]]);
            if a.index_o2 == b.index_o2 && a.index_t2 == b.index_t2 {
                keep[i - 1] = false;
            }
        }
        let eps_x1 = 10.0 * c1.eps_x();
        for (n, &k) in order.iter().enumerate() {
            if !keep[n] {
                continue;
            }
            let spnt = &inter_pp.spoins[k];
            let mut seg_index1 = spnt.index_o2;
            let mut param_on1 = spnt.param_obje;
            let mut seg_index2 = spnt.index_t2;
            let mut param_on2 = spnt.param_tool;
            if (seg_index1 - seg_index2).abs() <= 1 {
                continue;
            }
            eip.perform(&poly1, &poly1, &mut seg_index1, &mut seg_index2, &mut param_on1, &mut param_on2)?;
            if eip.nbroots < 1 {
                continue;
            }
            let (u, v) = (eip.root[1], eip.root[2]);
            let (mut p1, mut tan1) = c1.d1(u)?;
            let (p2, mut tan2) = c1.d1(v)?;
            let mut dist = p1.distance(&p2);
            if (u - v).abs() <= eps_x1 {
                // the trivial root u = v, which is no intersection
                dist = tol_conf + 1.0;
            }
            self.base.done = true;
            if self
                .base
                .points()
                .iter()
                .any(|p| (u - p.param_on_first()).abs() <= eps_x1 && (v - p.param_on_second()).abs() <= eps_x1)
            {
                dist = tol_conf + 1.0;
            }
            if dist <= tol_conf {
                let pos1 = domain_position(&p1, &self.dom1)?;
                let pos2 = domain_position(&p2, &self.dom2)?;
                let mut trans1 = Transition::default();
                let mut trans2 = Transition::default();
                if !determine_transition_tan(pos1, &tan1, &mut trans1, pos2, &tan2, &mut trans2) {
                    let mut n1 = Vec2d::new(0.0, 0.0);
                    let mut n2 = Vec2d::new(0.0, 0.0);
                    (p1, tan1) = c1.d2(u, &mut n1)?;
                    (_, tan2) = c1.d2(v, &mut n2)?;
                    determine_transition(pos1, &mut tan1, &n1, &mut trans1, pos2, &mut tan2, &n2, &mut trans2);
                }
                self.base.insert(IntersectionPoint::new(p1, u, v, trans1, trans2, false));
            }
        }

        // Tangent zones: each becomes a segment between its ends (never refined further here).
        for zone in &inter_pp.tzones {
            let (mut inf1, mut sup1, mut inf2, mut sup2) = (f64::MAX, -f64::MAX, f64::MAX, -f64::MAX);
            for spnt1 in &zone.result {
                let on_curve = |seg: i32, par: f64| {
                    let (seg, par) = if seg > poly1.nb_segments() {
                        (seg - 1, 1.0)
                    } else if seg <= 0 {
                        (1, 0.0)
                    } else {
                        (seg, par)
                    };
                    poly1.approx_param_on_curve(seg, par)
                };
                let pu = on_curve(spnt1.index_o2, spnt1.param_obje);
                let pv = on_curve(spnt1.index_t2, spnt1.param_tool);
                inf1 = inf1.min(pu);
                inf2 = inf2.min(pv);
                sup1 = sup1.max(pu);
                sup2 = sup2.max(pv);
            }
            let (mut poly_u_inf, mut poly_u_sup, mut poly_v_inf, mut poly_v_sup) = (inf1, sup1, inf2, sup2);
            let p1 = c1.value(poly_u_inf)?;
            let distmemesens = p1.square_distance(&c1.value(poly_v_inf)?);
            let distdiffsens = p1.square_distance(&c1.value(poly_v_sup)?);
            if distmemesens > distdiffsens {
                std::mem::swap(&mut poly_v_inf, &mut poly_v_sup);
            }
            let (pt_seg1, _, _) =
                self.zone_end(c1, d1, c1, d1, &mut poly_u_inf, &mut poly_v_inf, inf1, sup1, inf2, sup2)?;
            if (poly_u_inf - poly_u_sup).abs() <= c1.eps_x() || (poly_v_inf - poly_v_sup).abs() <= c1.eps_x() {
                // a zone of no length: OCCT keeps nothing of it here
                continue;
            }
            let (pt_seg2, tan1, tan2) =
                self.zone_end(c1, d1, c1, d1, &mut poly_u_sup, &mut poly_v_sup, inf1, sup1, inf2, sup2)?;
            let oppos = tan1.dot(&tan2) <= 0.0;
            if inf1 > sup1 {
                self.base.append_segment(IntersectionSegment::new(pt_seg2, pt_seg1, oppos, false));
            } else {
                self.base.append_segment(IntersectionSegment::new(pt_seg1, pt_seg2, oppos, false));
            }
        }
        self.base.done = true;
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn perform_iter(
        &mut self,
        c1: &CurveTool,
        d1: &Domain,
        c2: &CurveTool,
        d2: &Domain,
        tol_conf: f64,
        tol: f64,
        nb_iter: i32,
        delta_u: f64,
        delta_v: f64,
    ) -> Result<()> {
        self.base.done = false;
        if nb_iter > NBITER_MAX_POLYGON {
            return Ok(());
        }
        let mut nb1 = c1.nb_samples(d1.first_parameter()?, d1.last_parameter()?)?;
        let mut nb2 = c2.nb_samples(d2.first_parameter()?, d2.last_parameter()?)?;
        if nb_iter == 0 {
            nb1 = nb1.max(self.min_pnt_nb);
            nb2 = nb2.max(self.min_pnt_nb);
        } else {
            nb1 = (5 * (nb1 * nb_iter)) / 4;
            nb2 = (5 * (nb2 * nb_iter)) / 4;
        }
        let mut poly1 = Polygon2d::new(c1, nb1, d1, tol)?;
        let mut poly2 = Polygon2d::new(c2, nb2, d2, tol)?;
        if (poly1.deflection_over_estimation() > tol_conf) && (poly2.deflection_over_estimation() > tol_conf) {
            let sum = poly1.deflection_over_estimation().max(tol_conf) + poly2.deflection_over_estimation().max(tol_conf);
            if nb2 > nb1 {
                let b1 = poly1.bx;
                poly2.compute_with_box(c2, &b1)?;
                poly1.set_deflection_over_estimation(sum);
                let b2 = poly2.bx;
                poly1.compute_with_box(c1, &b2)?;
            } else {
                let b2 = poly2.bx;
                poly1.compute_with_box(c1, &b2)?;
                poly2.set_deflection_over_estimation(sum);
                let b1 = poly1.bx;
                poly2.compute_with_box(c2, &b1)?;
            }
        }
        if poly1.deflection_over_estimation() < tol_conf {
            poly1.set_deflection_over_estimation(tol_conf);
        }
        if poly2.deflection_over_estimation() < tol_conf {
            poly2.set_deflection_over_estimation(tol_conf);
        }
        let is_full = poly1.nb_segments() == nb1 && poly2.nb_segments() == nb2;
        if !self.find_intersect(c1, d1, c2, d2, tol_conf, tol, nb_iter, delta_u, delta_v, &poly1, &poly2, is_full)?
            && !is_full
        {
            if poly1.nb_segments() < nb1 {
                poly1 = Polygon2d::new(c1, nb1, d1, tol)?;
            }
            if poly2.nb_segments() < nb2 {
                poly2 = Polygon2d::new(c2, nb2, d2, tol)?;
            }
            self.find_intersect(c1, d1, c2, d2, tol_conf, tol, nb_iter, delta_u, delta_v, &poly1, &poly2, true)?;
        }
        self.base.done = true;
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn find_intersect(
        &mut self,
        c1: &CurveTool,
        d1: &Domain,
        c2: &CurveTool,
        d2: &Domain,
        tol_conf: f64,
        tol: f64,
        nb_iter: i32,
        delta_u: f64,
        delta_v: f64,
        poly1: &Polygon2d,
        poly2: &Polygon2d,
        is_full_polygon: bool,
    ) -> Result<bool> {
        let inter_pp = InterferencePolygon2d::new(poly1, poly2)?;
        let mut eip = ExactIntersectionPoint::new(c1, c2, tol_conf);
        let (mut u, mut v);
        self.base.done = true;
        for spnt in &inter_pp.spoins {
            let mut seg_index1 = spnt.index_o2;
            let mut param_on1 = spnt.param_obje;
            let mut seg_index2 = spnt.index_t2;
            let mut param_on2 = spnt.param_tool;
            eip.perform(poly1, poly2, &mut seg_index1, &mut seg_index2, &mut param_on1, &mut param_on2)?;
            if eip.nbroots == 0 && !is_full_polygon {
                return Ok(false);
            }
            if eip.an_error_occurred {
                continue;
            }
            u = eip.root[1];
            v = eip.root[2];
            let (mut p1, mut tan1) = c1.d1(u)?;
            let (mut p2, mut tan2) = c2.d1(v)?;
            let mut dist = p1.distance(&p2);
            if eip.nbroots == 0 && dist > tol_conf {
                let mut a_pint = IntersectionPoint::new(p1, u, v, Transition::default(), Transition::default(), false);
                let a_t1f = poly1.approx_param_on_curve(seg_index1, 0.0);
                let a_t1l = poly1.approx_param_on_curve(seg_index1, 1.0);
                let a_t2f = poly2.approx_param_on_curve(seg_index2, 0.0);
                let a_t2l = poly2.approx_param_on_curve(seg_index2, 1.0);
                let mut count = 0;
                get_intersection(c1, a_t1f, a_t1l, c2, a_t2f, a_t2l, tol_conf, 16, &mut a_pint, &mut dist, &mut count)?;
                u = a_pint.param_on_first();
                v = a_pint.param_on_second();
                (p1, tan1) = c1.d1(u)?;
                (p2, tan2) = c2.d1(v)?;
                dist = p1.distance(&p2);
            }
            let eps_x1 = 10.0 * c1.eps_x();
            let eps_x2 = 10.0 * c2.eps_x();
            for p in self.base.points() {
                if (u - p.param_on_first()).abs() <= eps_x1 && (v - p.param_on_second()).abs() <= eps_x2 {
                    dist = tol_conf + 1.0;
                    break;
                }
            }
            if dist <= tol_conf {
                let pos1 = domain_position(&p1, &self.dom1)?;
                let pos2 = domain_position(&p2, &self.dom2)?;
                let mut trans1 = Transition::default();
                let mut trans2 = Transition::default();
                if !determine_transition_tan(pos1, &tan1, &mut trans1, pos2, &tan2, &mut trans2) {
                    let mut n1 = Vec2d::new(0.0, 0.0);
                    let mut n2 = Vec2d::new(0.0, 0.0);
                    (p1, tan1) = c1.d2(u, &mut n1)?;
                    (p2, tan2) = c2.d2(v, &mut n2)?;
                    let _ = p2;
                    determine_transition(pos1, &mut tan1, &n1, &mut trans1, pos2, &mut tan2, &n2, &mut trans2);
                }
                self.base.insert(IntersectionPoint::new(p1, u, v, trans1, trans2, false));
            }
        }

        for zone in &inter_pp.tzones {
            let mut sup2 = -f64::MAX;
            let mut sup1 = -f64::MAX;
            let mut inf2 = f64::MAX;
            let mut inf1 = f64::MAX;
            for spnt1 in &zone.result {
                let mut seg = spnt1.index_o2;
                let mut pol = spnt1.param_obje;
                if seg > poly1.nb_segments() {
                    seg -= 1;
                    pol = 1.0;
                }
                if seg <= 0 {
                    seg = 1;
                    pol = 0.0;
                }
                let pu = poly1.approx_param_on_curve(seg, pol);
                let mut seg = spnt1.index_t2;
                let mut pol = spnt1.param_tool;
                if seg > poly2.nb_segments() {
                    seg -= 1;
                    pol = 1.0;
                }
                if seg <= 0 {
                    seg = 1;
                    pol = 0.0;
                }
                let pv = poly2.approx_param_on_curve(seg, pol);
                if inf1 > pu {
                    inf1 = pu;
                }
                if inf2 > pv {
                    inf2 = pv;
                }
                if sup1 < pu {
                    sup1 = pu;
                }
                if sup2 < pv {
                    sup2 = pv;
                }
            }
            let mut poly_u_inf = inf1;
            let mut poly_u_sup = sup1;
            let mut poly_v_inf = inf2;
            let mut poly_v_sup = sup2;
            let p1 = c1.value(poly_u_inf)?;
            let p2 = c2.value(poly_v_inf)?;
            let distmemesens = p1.square_distance(&p2);
            let p2 = c2.value(poly_v_sup)?;
            let distdiffsens = p1.square_distance(&p2);
            if distmemesens > distdiffsens {
                std::mem::swap(&mut poly_v_inf, &mut poly_v_sup);
            }
            if ((poly1.deflection_over_estimation() > tol_conf) || (poly2.deflection_over_estimation() > tol_conf))
                && (nb_iter < NBITER_MAX_POLYGON)
            {
                let recurs_d1 = Domain::new(&c1.value(inf1)?, inf1, tol_conf, &c1.value(sup1)?, sup1, tol_conf);
                let recurs_d2 = Domain::new(&c2.value(inf2)?, inf2, tol_conf, &c2.value(sup2)?, sup2, tol_conf);
                // OCCT passes (Tol, TolConf) in the (TolConf, Tol) slots here.
                self.perform_iter(c1, &recurs_d1, c2, &recurs_d2, tol, tol_conf, nb_iter + 1, delta_u, delta_v)?;
            } else {
                let (pt_seg1, _, _) =
                    self.zone_end(c1, d1, c2, d2, &mut poly_u_inf, &mut poly_v_inf, inf1, sup1, inf2, sup2)?;
                if (poly_u_inf - poly_u_sup).abs() <= c1.eps_x() || (poly_v_inf - poly_v_sup).abs() <= c2.eps_x() {
                    self.base.insert(pt_seg1);
                } else {
                    let (pt_seg2, tan1, tan2) =
                        self.zone_end(c1, d1, c2, d2, &mut poly_u_sup, &mut poly_v_sup, inf1, sup1, inf2, sup2)?;
                    let oppos = tan1.dot(&tan2) <= 0.0;
                    if inf1 > sup1 {
                        self.base.append_segment(IntersectionSegment::new(pt_seg2, pt_seg1, oppos, false));
                    } else {
                        self.base.append_segment(IntersectionSegment::new(pt_seg1, pt_seg2, oppos, false));
                    }
                }
            }
        }
        Ok(true)
    }

    /// One end of a tangent zone: positions, projection of the free end, transitions. Returns the point and the
    /// tangents as left by the transition computation.
    #[allow(clippy::too_many_arguments)]
    fn zone_end(
        &self,
        c1: &CurveTool,
        d1: &Domain,
        c2: &CurveTool,
        d2: &Domain,
        pu: &mut f64,
        pv: &mut f64,
        inf1: f64,
        sup1: f64,
        inf2: f64,
        sup2: f64,
    ) -> Result<(IntersectionPoint, Vec2d, Vec2d)> {
        let (mut p1, mut tan1) = c1.d1(*pu)?;
        let (p2, mut tan2) = c2.d1(*pv)?;
        let pos1 = domain_position(&p1, &self.dom1)?;
        let pos2 = domain_position(&p2, &self.dom2)?;
        if pos1 == Position::Middle && pos2 != Position::Middle {
            *pu = proj_find_parameter(c1.0, &p2, d1.first_parameter()?, d1.last_parameter()?)?;
        } else if (pos1 != Position::Middle && pos2 == Position::Middle) || (inf1 - sup1).abs() > (inf2 - sup2).abs() {
            *pv = proj_find_parameter(c2.0, &p1, d2.first_parameter()?, d2.last_parameter()?)?;
        } else {
            *pu = proj_find_parameter(c1.0, &p2, d1.first_parameter()?, d1.last_parameter()?)?;
        }
        let mut trans1 = Transition::default();
        let mut trans2 = Transition::default();
        if !determine_transition_tan(pos1, &tan1, &mut trans1, pos2, &tan2, &mut trans2) {
            let mut n1 = Vec2d::new(0.0, 0.0);
            let mut n2 = Vec2d::new(0.0, 0.0);
            (p1, tan1) = c1.d2(*pu, &mut n1)?;
            let (_, t2) = c2.d2(*pv, &mut n2)?;
            tan2 = t2;
            determine_transition(pos1, &mut tan1, &n1, &mut trans1, pos2, &mut tan2, &n2, &mut trans2);
        }
        Ok((IntersectionPoint::new(p1, *pu, *pv, trans1, trans2, false), tan1, tan2))
    }
}

#[allow(clippy::too_many_arguments)]
fn get_intersection(
    c1: &CurveTool,
    t1f: f64,
    t1l: f64,
    c2: &CurveTool,
    t2f: f64,
    t2l: f64,
    tol_conf: f64,
    max_count: i32,
    pint: &mut IntersectionPoint,
    dist: &mut f64,
    count: &mut i32,
) -> Result<()> {
    *count += 1;
    let tol2 = tol_conf * tol_conf;
    let ptol1 = (100.0 * epsilon(t1f.abs().max(t1l.abs()))).max(precision::p_confusion());
    let ptol2 = (100.0 * epsilon(t2f.abs().max(t2l.abs()))).max(precision::p_confusion());
    let p1f = c1.value(t1f)?;
    let p1l = c1.value(t1l)?;
    let mut b1 = BndBox2d::default();
    b1.add_pnt(&p1f);
    b1.add_pnt(&p1l);
    b1.enlarge(tol_conf);
    let p2f = c2.value(t2f)?;
    let p2l = c2.value(t2l)?;
    let mut b2 = BndBox2d::default();
    b2.add_pnt(&p2f);
    b2.add_pnt(&p2l);
    b2.enlarge(tol_conf);
    if b1.is_out(&b2) {
        *count -= 1;
        return Ok(());
    }
    let is_small1 = (t1l - t1f) <= ptol1 || p1f.square_distance(&p1l) / 4.0 <= tol2;
    let is_small2 = (t2l - t2f) <= ptol2 || p2f.square_distance(&p2l) / 4.0 <= tol2;
    if (is_small1 && is_small2) || (*count > max_count) {
        let pnts1 = [p1f.xy(), (p1f.xy() + p1l.xy()).divided(2.0), p1l.xy()];
        let pnts2 = [p2f.xy(), (p2f.xy() + p2l.xy()).divided(2.0), p2l.xy()];
        let (mut imin, mut jmin) = (usize::MAX, usize::MAX);
        let mut dmin = f64::MAX;
        for (i, a) in pnts1.iter().enumerate() {
            for (j, b) in pnts2.iter().enumerate() {
                let d = (*a - *b).square_modulus();
                if d < dmin {
                    dmin = d;
                    imin = i;
                    jmin = j;
                }
            }
        }
        dmin = dmin.sqrt();
        if *dist > dmin {
            *dist = dmin;
            let t1 = match imin {
                0 => t1f,
                1 => (t1f + t1l) / 2.0,
                _ => t1l,
            };
            let t2 = match jmin {
                0 => t2f,
                1 => (t2f + t2l) / 2.0,
                _ => t2l,
            };
            let pm = Pnt2d::from_xy((pnts1[imin] + pnts2[jmin]).divided(2.0));
            pint.set_values(pm, t1, t2, Transition::default(), Transition::default(), false);
        }
        *count -= 1;
        return Ok(());
    }
    if is_small1 {
        let t2m = (t2l + t2f) / 2.0;
        get_intersection(c1, t1f, t1l, c2, t2f, t2m, tol_conf, max_count, pint, dist, count)?;
        get_intersection(c1, t1f, t1l, c2, t2m, t2l, tol_conf, max_count, pint, dist, count)?;
    } else if is_small2 {
        let t1m = (t1l + t1f) / 2.0;
        get_intersection(c1, t1f, t1m, c2, t2f, t2l, tol_conf, max_count, pint, dist, count)?;
        get_intersection(c1, t1m, t1l, c2, t2f, t2l, tol_conf, max_count, pint, dist, count)?;
    } else {
        let t1m = (t1l + t1f) / 2.0;
        let t2m = (t2l + t2f) / 2.0;
        get_intersection(c1, t1f, t1m, c2, t2f, t2m, tol_conf, max_count, pint, dist, count)?;
        get_intersection(c1, t1f, t1m, c2, t2m, t2l, tol_conf, max_count, pint, dist, count)?;
        get_intersection(c1, t1m, t1l, c2, t2f, t2m, tol_conf, max_count, pint, dist, count)?;
        get_intersection(c1, t1m, t1l, c2, t2m, t2l, tol_conf, max_count, pint, dist, count)?;
    }
    Ok(())
}
