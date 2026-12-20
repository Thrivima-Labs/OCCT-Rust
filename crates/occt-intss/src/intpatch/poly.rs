//! Port of IntPatch_Polygo.hxx/.lxx/.cxx, IntPatch_PolyLine.hxx/.cxx and IntPatch_PolyArc.hxx/.cxx: the 2D
//! polygons of a walking/restriction line and of a restriction arc that IntPatch_RstInt intersects, with the
//! Intf_Polygon2d interface they implement (the trait [`Polygon2d`]).

use crate::adaptor::HCurve2d;
use crate::intpatch::line::IType;
use crate::intpatch::rline::RLine;
use crate::intpatch::wline::WLine;
use crate::{Error, Result};
use occt_bnd::BndBox2d;
use occt_gp::precision::{self, REAL_FIRST, REAL_LAST};
use occt_gp::Pnt2d;

/// Intf_Polygon2d.
pub trait Polygon2d {
    /// Bounding(): the box of the polygon, enlarged by its deflection.
    fn bounding(&self) -> &BndBox2d;
    /// Closed(): false unless the polygon says otherwise.
    fn closed(&self) -> bool {
        false
    }
    fn deflection_over_estimation(&self) -> f64;
    fn nb_segments(&self) -> i32;
    /// Segment(Index, Begin, End)
    fn segment(&self, index: i32) -> (Pnt2d, Pnt2d);
}

/// IntPatch_Polygo: a polygon given by its points; Error() is its deflection.
pub trait Polygo: Polygon2d {
    fn error(&self) -> f64;
    fn nb_points(&self) -> i32;
    fn point(&self, index: i32) -> Pnt2d;
}

/// The line an IntPatch_PolyLine follows.
#[derive(Clone, Copy, Debug)]
enum Source<'a> {
    None,
    W(&'a WLine),
    R(&'a RLine),
}

/// IntPatch_PolyLine: the UV polygon of a WLine or an RLine on one of its surfaces.
#[derive(Clone, Debug)]
pub struct PolyLine<'a> {
    my_box: BndBox2d,
    my_error: f64,
    typ: IType,
    onfirst: bool,
    src: Source<'a>,
}

/// INITDEFLE: Precision::PConfusion() * 100.
fn init_defle() -> f64 {
    precision::p_confusion() * 100.0
}

impl Default for PolyLine<'_> {
    fn default() -> Self {
        PolyLine::new()
    }
}

impl<'a> PolyLine<'a> {
    /// IntPatch_PolyLine(): initial deflection Precision::PConfusion() * 100.
    pub fn new() -> PolyLine<'a> {
        PolyLine::with_deflection(init_defle())
    }
    /// IntPatch_PolyLine(InitDefle)
    pub fn with_deflection(init_defle: f64) -> PolyLine<'a> {
        PolyLine { my_box: BndBox2d::default(), my_error: init_defle, typ: IType::Walking, onfirst: false, src: Source::None }
    }
    /// The kind of line followed (Walking or Restriction).
    pub fn line_type(&self) -> IType {
        self.typ
    }
    /// SetWLine(OnFirst, Line). OCCT reads past the line when it has fewer than 2 points (Point(1) looks at
    /// Point(2)): OutOfRange here.
    pub fn set_wline(&mut self, on_first: bool, line: &'a WLine) -> Result<()> {
        if line.nb_pnts() < 2 {
            return Err(Error::OutOfRange("IntPatch_PolyLine: WLine with fewer than 2 points"));
        }
        self.typ = IType::Walking;
        self.src = Source::W(line);
        self.onfirst = on_first;
        self.prepare();
        Ok(())
    }
    /// SetRLine(OnFirst, Line): DomainError when the line has no polygon (OCCT's RLine::NbPnts throws).
    pub fn set_rline(&mut self, on_first: bool, line: &'a RLine) -> Result<()> {
        line.nb_pnts()?;
        self.typ = IType::Restriction;
        self.src = Source::R(line);
        self.onfirst = on_first;
        self.prepare();
        Ok(())
    }
    /// ResetError(): back to Precision::PConfusion() * 100.
    pub fn reset_error(&mut self) {
        self.my_error = init_defle();
    }

    fn prepare(&mut self) {
        self.my_box.set_void();
        let n = self.nb_points();
        let eps_2 = self.my_error * self.my_error;
        let (mut p1, mut p2) = (Pnt2d::new(0.0, 0.0), Pnt2d::new(0.0, 0.0));
        if n >= 3 {
            p1 = self.point(1);
            p2 = self.point(2);
        }
        for i in 1..=n {
            let p3 = self.point(i);
            if i >= 3 {
                let (v13x, v13y) = (p3.x() - p1.x(), p3.y() - p1.y());
                let (v12x, v12y) = (p2.x() - p1.x(), p2.y() - p1.y());
                let d13_2 = v13x * v13x + v13y * v13y;
                let mut d_2;
                if d13_2 > eps_2 {
                    let z = v13x * v12y - v13y * v12x;
                    d_2 = z * z / d13_2;
                } else {
                    d_2 = eps_2;
                }
                if d_2 > self.my_error * self.my_error {
                    // Deflection from a parabola through P1, P2, P3.
                    let (v23x, v23y) = (p3.x() - p2.x(), p3.y() - p2.y());
                    let d12 = (v12x * v12x + v12y * v12y).sqrt();
                    let d23 = (v23x * v23x + v23y * v23y).sqrt();
                    let mut tm = d12 / (d12 + d23);
                    if tm > 0.1 && tm < 0.9 {
                        tm -= (tm - 0.5) * 0.6;
                        let tm1mtm = tm * (1.0 - tm);
                        let ax = (tm * v13x - v12x) / tm1mtm;
                        let bx = (v12x - tm * tm * v13x) / tm1mtm;
                        let cx = p1.x();
                        let ay = (tm * v13y - v12y) / tm1mtm;
                        let by = (v12y - tm * tm * v13y) / tm1mtm;
                        let cy = p1.y();
                        let a1 = v12y / d12;
                        let b1 = -v12x / d12;
                        let c1 = (p2.x() * p1.y() - p1.x() * p2.y()) / d12;
                        let a2 = v23y / d23;
                        let b2 = -v23x / d23;
                        let c2 = (p3.x() * p2.y() - p2.x() * p3.y()) / d23;
                        let t1 = -0.5 * (a1 * bx + b1 * by) / (a1 * ax + b1 * ay);
                        let t2 = -0.5 * (a2 * bx + b2 * by) / (a2 * ax + b2 * ay);
                        let xt1 = ax * t1 * t1 + bx * t1 + cx;
                        let yt1 = ay * t1 * t1 + by * t1 + cy;
                        let xt2 = ax * t2 * t2 + bx * t2 + cx;
                        let yt2 = ay * t2 * t2 + by * t2 + cy;
                        let mut d1 = (a1 * xt1 + b1 * yt1 + c1).abs();
                        let d2 = (a2 * xt2 + b2 * yt2 + c2).abs();
                        if d2 > d1 {
                            d1 = d2;
                        }
                        if d1 * d1 < d_2 {
                            d_2 = d1 * d1;
                        }
                    }
                    if d_2 > self.my_error * self.my_error {
                        self.my_error = d_2.sqrt();
                    }
                }
                p1 = p2;
                p2 = p3;
            }
            self.my_box.add_pnt(&p3);
        }
        self.my_box.enlarge(self.my_error);
    }
}

impl Polygon2d for PolyLine<'_> {
    fn bounding(&self) -> &BndBox2d {
        &self.my_box
    }
    fn deflection_over_estimation(&self) -> f64 {
        self.my_error
    }
    fn nb_segments(&self) -> i32 {
        self.nb_points() - 1
    }
    fn segment(&self, index: i32) -> (Pnt2d, Pnt2d) {
        (self.point(index), self.point(index + 1))
    }
}

impl Polygo for PolyLine<'_> {
    fn error(&self) -> f64 {
        self.my_error
    }
    /// NbPoints(): 0 before SetWLine/SetRLine (OCCT dereferences a null handle there).
    fn nb_points(&self) -> i32 {
        match self.src {
            Source::W(w) => w.nb_pnts(),
            Source::R(r) => r.nb_pnts().unwrap_or(0),
            Source::None => 0,
        }
    }
    /// Point(Index): the UV point on the chosen surface; the end points of a WLine are pushed outwards by 1e-7
    /// of their last segment.
    fn point(&self, index: i32) -> Pnt2d {
        let (mut dx, mut dy) = (0.0, 0.0);
        let uv = |p: &crate::intsurf::PntOn2S| if self.onfirst { p.parameters_on_s1() } else { p.parameters_on_s2() };
        let (x, y) = match self.src {
            Source::W(w) => {
                let (x, y) = uv(w.point(index));
                if index == 1 {
                    let (x1, y1) = uv(w.point(2));
                    dx = 0.0000001 * (x - x1);
                    dy = 0.0000001 * (y - y1);
                } else if index == w.nb_pnts() {
                    let (x1, y1) = uv(w.point(index - 1));
                    dx = 0.0000001 * (x - x1);
                    dy = 0.0000001 * (y - y1);
                }
                (x, y)
            }
            Source::R(r) => uv(r.point(index).expect("IntPatch_PolyLine: RLine polygon")),
            Source::None => panic!("IntPatch_PolyLine::Point before SetWLine/SetRLine"),
        };
        Pnt2d::new(x + dx, y + dy)
    }
}

/// IntPatch_PolyArc: a polygon of `NbSample` points on a restriction arc, resampled where it meets the box of the
/// other polygon.
#[derive(Clone, Debug)]
pub struct PolyArc {
    my_box: BndBox2d,
    my_error: f64,
    brise: Vec<Pnt2d>,
    param: Vec<f64>,
    offsetx: f64,
    offsety: f64,
    ferme: bool,
}

impl PolyArc {
    /// IntPatch_PolyArc(A, NbSample, Pfirst, Plast, BoxOtherPolygon): ConstructionError for infinite bounds,
    /// NbSample <= 1 or a void box.
    pub fn new(line: &HCurve2d, nb_sample: i32, a_pdeb: f64, a_pfin: f64, box_other_polygon: &BndBox2d) -> Result<PolyArc> {
        let n = nb_sample.max(1) as usize;
        let mut pa = PolyArc {
            my_box: BndBox2d::default(),
            my_error: 0.0,
            brise: vec![Pnt2d::new(0.0, 0.0); n],
            param: vec![0.0; n],
            offsetx: 0.0,
            offsety: 0.0,
            ferme: false,
        };
        let mut pdeb = a_pdeb;
        let mut pfin = a_pfin;
        if pdeb == REAL_FIRST || pfin == REAL_LAST || nb_sample <= 1 {
            return Err(Error::Construction("IntPatch_PolyArc"));
        }
        let mut index_inf = nb_sample + 1;
        let mut index_sup = 0;
        let (bxmin, bymin, bxmax, bymax) =
            box_other_polygon.get().map_err(|_| Error::Construction("Bnd_Box is void"))?;
        let mut r = (bxmax - bxmin) + (bymax - bymin);
        let bx0 = (bxmax + bxmin) * 0.5;
        let by0 = (bymax + bymin) * 0.5;
        r *= 0.8;
        let mut r2 = r * r * 49.;
        let mut nbloop = 0;
        loop {
            nbloop += 1;
            let pas = (pfin - pdeb) / (nb_sample - 1) as f64;
            pa.param[0] = pdeb;
            let p2d = line.d0(pdeb)?;
            let mut xs = p2d.x();
            let mut ys = p2d.y();
            pa.brise[0] = Pnt2d::new(xs, ys);
            pa.my_box.set_void();
            pa.my_box.add_pnt(&pa.brise[0]);
            pa.my_error = 0.;
            for i in 2..=nb_sample {
                let iu = (i - 1) as usize;
                pa.param[iu] = pdeb + (i - 1) as f64 * pas;
                let p2d = line.d0(pa.param[iu])?;
                let x = p2d.x();
                let y = p2d.y();
                pa.brise[iu] = Pnt2d::new(x, y);
                let xxs = 0.5 * (xs + x);
                let yys = 0.5 * (ys + y);
                let is_mid_pt_in_box = ((bx0 - xxs).abs() + (by0 - yys).abs()) < r;
                let mut is_seg_out = true;
                if !is_mid_pt_in_box {
                    let d = (x - xs) * (x - xs) + (y - ys) * (y - ys);
                    if d > r2 {
                        let (xmin, xmax) = if xs < x { (xs, x) } else { (x, xs) };
                        let (ymin, ymax) = if ys < y { (ys, y) } else { (y, ys) };
                        is_seg_out = xmax < bxmin || xmin > bxmax || ymax < bymin || ymin > bymax;
                    }
                }
                if is_mid_pt_in_box || !is_seg_out {
                    if index_inf > i {
                        index_inf = (i - 2).max(1);
                    }
                    if index_sup < i {
                        index_sup = (i + 1).min(nb_sample);
                    }
                }
                pa.my_box.add_pnt(&pa.brise[iu]);
                let p2d = line.d0(pa.param[iu] - pas * 0.5)?;
                let mut xm = p2d.x() - xxs;
                let ym = p2d.y() - yys;
                xm = (xm * xm + ym * ym).sqrt();
                pa.my_error = if pa.my_error < xm { xm } else { pa.my_error };
                xs = x;
                ys = y;
            }
            if index_inf > index_sup {
                r += r;
                r2 = r * r * 49.;
            } else if (index_sup - index_inf) < (nb_sample / 2) {
                // Too few significant points: resample once between them.
                nbloop = 10;
                pdeb = pa.param[(index_inf - 1) as usize];
                pfin = pa.param[(index_sup - 1) as usize];
                index_inf = nb_sample + 1;
                index_sup = 0;
            }
            if !(index_inf > index_sup && nbloop <= 10) {
                break;
            }
        }
        pa.my_error *= 1.2;
        if pa.my_error < 0.00000001 {
            pa.my_error = 0.00000001;
        }
        pa.my_box.enlarge(pa.my_error);
        pa.ferme = line.value(a_pdeb)?.distance(&line.value(a_pfin)?) <= 1e-7;
        Ok(pa)
    }
    /// Parameter(Index)
    pub fn parameter(&self, index: i32) -> f64 {
        self.param[(index - 1) as usize]
    }
    /// SetOffset(OffsetX, OffsetY): moves the points and the box.
    pub fn set_offset(&mut self, ox: f64, oy: f64) {
        let (xmin, ymin, xmax, ymax) = self.my_box.get().unwrap_or((0.0, 0.0, 0.0, 0.0));
        let g = self.my_box.get_gap();
        self.my_box.set_void();
        self.my_box.update(xmin - self.offsetx, ymin - self.offsety, xmax - self.offsetx, ymax - self.offsety);
        self.offsetx = ox;
        self.offsety = oy;
        self.my_box.update(xmin + self.offsetx, ymin + self.offsety, xmax + self.offsetx, ymax + self.offsety);
        self.my_box.set_gap(g);
    }
}

impl Polygon2d for PolyArc {
    fn bounding(&self) -> &BndBox2d {
        &self.my_box
    }
    fn closed(&self) -> bool {
        self.ferme
    }
    fn deflection_over_estimation(&self) -> f64 {
        self.my_error
    }
    fn nb_segments(&self) -> i32 {
        self.nb_points() - 1
    }
    fn segment(&self, index: i32) -> (Pnt2d, Pnt2d) {
        (self.point(index), self.point(index + 1))
    }
}

impl Polygo for PolyArc {
    fn error(&self) -> f64 {
        self.my_error
    }
    fn nb_points(&self) -> i32 {
        self.brise.len() as i32
    }
    fn point(&self, index: i32) -> Pnt2d {
        let p = self.brise[(index - 1) as usize];
        if self.offsetx == 0.0 && self.offsety == 0.0 {
            return p;
        }
        Pnt2d::new(p.x() + self.offsetx, p.y() + self.offsety)
    }
}
