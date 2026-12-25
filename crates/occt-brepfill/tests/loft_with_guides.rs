//! `LoftWithGuides`: lofts through sections shaped by guide curves (no OCCT counterpart).
//!
//! Every solid is checked against a closed form: the two brep-bench cases
//! `loft/slab-pinched-on-four-guides` and `loft/square-spire-on-four-guides`, a box, a pyramid
//! frustum, a twisted ruled prism, and Gordon surfaces that must reproduce a known surface.

// The OCCT values below are pasted verbatim from `%.17g` output.
#![allow(clippy::excessive_precision)]

use std::sync::Arc;
use std::time::Instant;

use occt_brepbuilder::make_edge::MakeEdge;
use occt_brepbuilder::make_polygon::MakePolygon;
use occt_brepbuilder2::make_wire::MakeWire;
use occt_brepfill::api::LoftWithGuides;
use occt_check::analyzer::Analyzer;
use occt_geom::{BSplineCurve, BezierCurve, Curve, GeomCurve, GeomSurface, HCurve};
use occt_gp::Pnt;
use occt_gprop::brep_gprop::{
    surface_properties, surface_properties_eps, volume_properties, volume_properties_eps,
};
use occt_topo::brep::tool;
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::{Builder, Shape, Wire};

fn polygon(pts: &[[f64; 3]]) -> Wire {
    let p: Vec<Pnt> = pts.iter().map(|a| Pnt::new(a[0], a[1], a[2])).collect();
    MakePolygon::from_points(&p, true)
        .unwrap()
        .wire()
        .unwrap()
        .clone()
}

fn curve_edge(c: Curve) -> Shape {
    let hc: HCurve = Arc::new(c);
    MakeEdge::curve(&hc)
        .unwrap()
        .edge()
        .unwrap()
        .as_shape()
        .clone()
}

fn bezier(poles: &[[f64; 3]]) -> BezierCurve {
    BezierCurve::new(poles.iter().map(|a| Pnt::new(a[0], a[1], a[2])).collect()).unwrap()
}

fn line_edge(a: [f64; 3], b: [f64; 3]) -> Shape {
    MakeEdge::from_points(&Pnt::new(a[0], a[1], a[2]), &Pnt::new(b[0], b[1], b[2]))
        .unwrap()
        .edge()
        .unwrap()
        .as_shape()
        .clone()
}

fn mirror(p: &[[f64; 3]], sx: f64, sy: f64) -> Vec<[f64; 3]> {
    p.iter().map(|a| [sx * a[0], sy * a[1], a[2]]).collect()
}

fn count(s: &Shape, t: ShapeEnum) -> usize {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, t, &mut m);
    m.extent()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

struct Built {
    shape: Shape,
    volume: f64,
    area: f64,
    seconds: f64,
}

fn build(sections: &[Section], guides: &[Shape]) -> Built {
    let run = || {
        let mut loft = LoftWithGuides::new(true);
        for s in sections {
            match s {
                Section::W(w) => loft.add_wire(w),
                Section::V(p) => loft.add_vertex(&Builder.make_vertex(p, 1e-7)),
            }
        }
        for g in guides {
            loft.add_guide(g);
        }
        loft.build().unwrap();
        loft
    };
    let loft = run();
    let reps = 20;
    let t0 = Instant::now();
    for _ in 0..reps {
        std::hint::black_box(run());
    }
    let seconds = t0.elapsed().as_secs_f64() / reps as f64;
    let shape = loft.shape().unwrap().clone();
    assert_eq!(shape.shape_type(), ShapeEnum::Solid);
    assert!(
        Analyzer::new(&shape, true)
            .unwrap()
            .is_valid_shape()
            .unwrap(),
        "invalid solid"
    );
    let volume = volume_properties(&shape, false, false).unwrap().mass();
    let area = surface_properties(&shape, false).unwrap().mass();
    assert!(volume > 0.0);
    Built {
        shape,
        volume,
        area,
        seconds,
    }
}

enum Section {
    W(Wire),
    V(Pnt),
}

const SLAB_GUIDE: [[f64; 3]; 4] = [
    [12.0, 3.2, 0.0],
    [18.0, -2.8, 8.0],
    [15.0, 0.2, 19.0],
    [3.0, 12.2, 24.0],
];

#[test]
fn slab_pinched_on_four_guides() {
    let g = SLAB_GUIDE;
    // Guides in no particular order; one given reversed (last section to first).
    let mut rev = bezier(&mirror(&g, -1.0, -1.0));
    rev.reverse();
    let guides = vec![
        curve_edge(Curve::Bezier(bezier(&g))),
        curve_edge(Curve::Bezier(rev)),
        curve_edge(Curve::Bezier(bezier(&mirror(&g, 1.0, -1.0)))),
        curve_edge(Curve::Bezier(bezier(&mirror(&g, -1.0, 1.0)))),
    ];
    let bottom = polygon(&[
        [12.0, 3.2, 0.0],
        [-12.0, 3.2, 0.0],
        [-12.0, -3.2, 0.0],
        [12.0, -3.2, 0.0],
    ]);
    // The top runs the other way round and starts elsewhere.
    let top = polygon(&[
        [-3.0, 12.2, 24.0],
        [3.0, 12.2, 24.0],
        [3.0, -12.2, 24.0],
        [-3.0, -12.2, 24.0],
    ]);
    let b = build(&[Section::W(bottom), Section::W(top)], &guides);
    let volume = 426312.0 / 175.0;
    let area = 2124.0;
    eprintln!(
        "slab: volume {:.15} (rel {:.2e}), area {:.15} (rel {:.2e}), {:.3} ms/loft",
        b.volume,
        rel(b.volume, volume),
        b.area,
        rel(b.area, area),
        b.seconds * 1e3
    );
    assert_eq!(count(&b.shape, ShapeEnum::Face), 6);
    assert_eq!(count(&b.shape, ShapeEnum::Edge), 12);
    assert_eq!(count(&b.shape, ShapeEnum::Vertex), 8);
    assert!(rel(b.volume, volume) < 1e-9);
    assert!(rel(b.area, area) < 1e-9);
}

#[test]
fn square_spire_on_four_guides() {
    let g = [
        [9.0, 9.0, 0.0],
        [15.0, 15.0, 8.0],
        [12.0, 12.0, 19.0],
        [0.0, 0.0, 24.0],
    ];
    let guides: Vec<Shape> = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)]
        .iter()
        .map(|&(sx, sy)| curve_edge(Curve::Bezier(bezier(&mirror(&g, sx, sy)))))
        .collect();
    let floor = polygon(&[
        [9.0, 9.0, 0.0],
        [-9.0, 9.0, 0.0],
        [-9.0, -9.0, 0.0],
        [9.0, -9.0, 0.0],
    ]);
    let b = build(
        &[Section::W(floor), Section::V(Pnt::new(0.0, 0.0, 24.0))],
        &guides,
    );
    let volume = 329832.0 / 35.0;
    let area = 11988.0 / 5.0;
    eprintln!(
        "spire: volume {:.15} (rel {:.2e}), area {:.15} (rel {:.2e}), {:.3} ms/loft",
        b.volume,
        rel(b.volume, volume),
        b.area,
        rel(b.area, area),
        b.seconds * 1e3
    );
    assert_eq!(count(&b.shape, ShapeEnum::Face), 5);
    // 4 floor edges, 4 ridges, 4 degenerate edges at the apex (one per face).
    assert_eq!(count(&b.shape, ShapeEnum::Edge), 12);
    assert_eq!(count(&b.shape, ShapeEnum::Vertex), 5);
    let mut ex = occt_topo::Explorer::new(&b.shape, ShapeEnum::Edge, ShapeEnum::Shape);
    let mut degenerate = 0;
    while ex.more() {
        if tool::degenerated(&occt_topo::topods::edge(ex.current()).unwrap()) {
            degenerate += 1;
        }
        ex.next();
    }
    assert_eq!(degenerate, 4);
    // The vertex end may come first as well.
    let floor = polygon(&[
        [9.0, 9.0, 0.0],
        [-9.0, 9.0, 0.0],
        [-9.0, -9.0, 0.0],
        [9.0, -9.0, 0.0],
    ]);
    let b2 = build(
        &[Section::V(Pnt::new(0.0, 0.0, 24.0)), Section::W(floor)],
        &guides,
    );
    assert!(rel(b2.volume, volume) < 1e-9);
    assert!(rel(b.volume, volume) < 1e-9);
    assert!(rel(b.area, area) < 1e-9);
}

/// Square sections joined by straight guides at the corners, bottom side `a` at z = 0 and top
/// side `b` at z = h, the top turned by `turn` radians about z.
fn square_loft(a: f64, b: f64, h: f64, turn: f64) -> Built {
    let corners = |half: f64, z: f64, ang: f64| -> Vec<[f64; 3]> {
        (0..4)
            .map(|i| {
                let t = ang + std::f64::consts::FRAC_PI_4 + i as f64 * std::f64::consts::FRAC_PI_2;
                let r = half * std::f64::consts::SQRT_2;
                [r * t.cos(), r * t.sin(), z]
            })
            .collect()
    };
    let lo = corners(a / 2.0, 0.0, 0.0);
    let hi = corners(b / 2.0, h, turn);
    let guides: Vec<Shape> = (0..4).map(|i| line_edge(lo[i], hi[i])).collect();
    build(
        &[Section::W(polygon(&lo)), Section::W(polygon(&hi))],
        &guides,
    )
}

#[test]
fn box_from_straight_guides() {
    let (a, h) = (7.0, 3.0);
    let b = square_loft(a, a, h, 0.0);
    eprintln!("box: {:.3} ms/loft", b.seconds * 1e3);
    assert_eq!(count(&b.shape, ShapeEnum::Face), 6);
    assert!(rel(b.volume, a * a * h) < 1e-12);
    assert!(rel(b.area, 2.0 * a * a + 4.0 * a * h) < 1e-12);
}

#[test]
fn pyramid_frustum() {
    let (a, b, h) = (10.0, 4.0, 6.0);
    let r = square_loft(a, b, h, 0.0);
    let volume = h / 3.0 * (a * a + a * b + b * b);
    let slant = (h * h + ((a - b) / 2.0).powi(2)).sqrt();
    let area = a * a + b * b + 2.0 * (a + b) * slant;
    eprintln!("frustum: {:.3} ms/loft", r.seconds * 1e3);
    assert!(rel(r.volume, volume) < 1e-12);
    assert!(rel(r.area, area) < 1e-12);
}

#[test]
fn twisted_ruled_prism() {
    // Straight guides from each bottom corner to the turned top corner: every wall is a
    // hyperbolic paraboloid, every horizontal cut a square scaled by |(1 − t) + t e^{iθ}|, so
    // V = a² h (2 + cos θ) / 3 for side a.
    let (a, h) = (6.0, 5.0);
    for turn in [0.3f64, std::f64::consts::FRAC_PI_2, 1.2] {
        let r = square_loft(a, a, h, turn);
        let volume = a * a * h * (2.0 + turn.cos()) / 3.0;
        eprintln!(
            "twisted {turn}: rel {:.2e}, {:.3} ms/loft",
            rel(r.volume, volume),
            r.seconds * 1e3
        );
        assert!(rel(r.volume, volume) < 1e-9);
    }
}

// ---------------------------------------------------------------------------
// Gordon surfaces through more than two sections.
// ---------------------------------------------------------------------------

/// Analytic solid: the slab guides `G_i(t)`, and on the wall between neighbouring guides
/// `f(s, t) = (1 − s) G_a(t) + s G_b(t) + 4 s (1 − s) w(t) n`, with `n` the wall's outward
/// horizontal axis. The bulge vanishes on the guides and is reproduced by interpolation in t
/// when `w` is a polynomial of degree ≤ min(3, m − 1); the Boolean sum then reproduces `f`
/// exactly, whatever the guides.
struct Bulged {
    guides: Vec<BezierCurve>,
    w: fn(f64) -> f64,
}

impl Bulged {
    fn new(w: fn(f64) -> f64) -> Self {
        let g = SLAB_GUIDE;
        // Counter-clockwise from above: (+,+), (−,+), (−,−), (+,−).
        let guides = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)]
            .iter()
            .map(|&(sx, sy)| bezier(&mirror(&g, sx, sy)))
            .collect();
        Self { guides, w }
    }

    fn normal(i: usize) -> [f64; 3] {
        [
            [0.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ][i]
    }

    fn f(&self, i: usize, s: f64, t: f64) -> Pnt {
        let pa = self.guides[i].d0(t).unwrap();
        let pb = self.guides[(i + 1) % 4].d0(t).unwrap();
        let n = Self::normal(i);
        let b = 4.0 * s * (1.0 - s) * (self.w)(t);
        Pnt::new(
            (1.0 - s) * pa.x() + s * pb.x() + b * n[0],
            (1.0 - s) * pa.y() + s * pb.y() + b * n[1],
            (1.0 - s) * pa.z() + s * pb.z() + b * n[2],
        )
    }

    /// The section at t: four quadratic Bézier edges.
    fn section(&self, t: f64) -> Wire {
        let mut mw = MakeWire::new();
        for i in 0..4 {
            let p = self.f(i, 0.0, t);
            let q = self.f(i, 1.0, t);
            let c = self.f(i, 0.5, t);
            // Quadratic Bézier through p, c, q at s = 0, ½, 1: middle pole 2c − (p + q)/2.
            let m = Pnt::new(
                2.0 * c.x() - 0.5 * (p.x() + q.x()),
                2.0 * c.y() - 0.5 * (p.y() + q.y()),
                2.0 * c.z() - 0.5 * (p.z() + q.z()),
            );
            let e = curve_edge(Curve::Bezier(BezierCurve::new(vec![p, m, q]).unwrap()));
            mw.add_edge(&occt_topo::topods::edge(&e).unwrap()).unwrap();
        }
        mw.wire().unwrap().clone()
    }
}

/// The guide as a B-spline split at `at` (multiplicity 3) whose two pieces are then
/// parametrized over `[0, p]` and `[p, 1]`: the same curve, met by the section at `at` at
/// parameter `p` instead.
fn reparametrized(b: &BezierCurve, at: f64, p: f64) -> BSplineCurve {
    let poles = b.poles().to_vec();
    let mut c = BSplineCurve::new(poles, vec![0.0, 1.0], vec![4, 4], 3, false).unwrap();
    c.insert_knot(at, 3, 1e-12, false).unwrap();
    c.set_knots(&[0.0, p, 1.0]).unwrap();
    c
}

fn check_gordon(model: &Bulged, ts: &[f64], guides: &[Shape]) -> Built {
    let sections: Vec<Section> = ts.iter().map(|&t| Section::W(model.section(t))).collect();
    let mut loft = LoftWithGuides::new(true);
    for s in &sections {
        if let Section::W(w) = s {
            loft.add_wire(w);
        }
    }
    for g in guides {
        loft.add_guide(g);
    }
    loft.build().unwrap();
    // Face i lies between guide order[i] and order[i + 1], u across, v along: compare with f.
    let order = loft.guide_order().unwrap().to_vec();
    let mut worst: f64 = 0.0;
    for (i, face) in loft.lateral_faces().unwrap().iter().enumerate() {
        let gi = order[i];
        assert_eq!(order[(i + 1) % 4], (gi + 1) % 4);
        let surf = tool::surface(face).0.unwrap();
        for a in 0..=10 {
            for b in 0..=20 {
                let (s, t) = (a as f64 / 10.0, b as f64 / 20.0);
                let p = surf.d0(s, t).unwrap();
                worst = worst.max(p.distance(&model.f(gi, s, t)));
            }
        }
    }
    eprintln!(
        "gordon {} sections: max deviation from f {worst:.2e}",
        ts.len()
    );
    assert!(
        worst < 1e-10,
        "Gordon surface off the analytic one by {worst}"
    );
    build(&sections, guides)
}

#[test]
fn gordon_three_sections_reproduces_quadratic_bulge() {
    let model = Bulged::new(|t| 1.0 + 2.0 * t - t * t);
    let ts = [0.0, 0.4, 1.0];
    let guides: Vec<Shape> = model
        .guides
        .iter()
        .map(|g| curve_edge(Curve::Bezier(g.clone())))
        .collect();
    let b = check_gordon(&model, &ts, &guides);
    eprintln!(
        "gordon 3: volume {:.12}, {:.3} ms/loft",
        b.volume,
        b.seconds * 1e3
    );
    assert_eq!(count(&b.shape, ShapeEnum::Face), 6);
}

#[test]
fn gordon_five_sections_reproduces_cubic_bulge() {
    let model = Bulged::new(|t| 0.5 + t - 2.0 * t * t + 1.5 * t * t * t);
    let ts = [0.0, 0.2, 0.45, 0.7, 1.0];
    let guides: Vec<Shape> = model
        .guides
        .iter()
        .map(|g| curve_edge(Curve::Bezier(g.clone())))
        .collect();
    let b = check_gordon(&model, &ts, &guides);
    eprintln!(
        "gordon 5: volume {:.12}, {:.3} ms/loft",
        b.volume,
        b.seconds * 1e3
    );
}

#[test]
fn gordon_reparametrizes_guides_to_common_section_parameters() {
    // Two guides meet the middle section at parameters 0.7 and 0.1 instead of 0.4; their mean
    // with the other two is 0.4, so the piecewise reparametrization must recover the analytic
    // parametrization exactly.
    let model = Bulged::new(|t| 1.0 + 2.0 * t - t * t);
    let ts = [0.0, 0.4, 1.0];
    let guides: Vec<Shape> = vec![
        curve_edge(Curve::BSpline(reparametrized(&model.guides[0], 0.4, 0.7))),
        curve_edge(Curve::Bezier(model.guides[1].clone())),
        curve_edge(Curve::BSpline(reparametrized(&model.guides[2], 0.4, 0.1))),
        curve_edge(Curve::Bezier(model.guides[3].clone())),
    ];
    check_gordon(&model, &ts, &guides);
}

#[test]
fn gordon_matches_two_section_coons_on_a_ruled_solid() {
    // Sections that all lie on the ruled slab walls: Gordon through four of them must give the
    // slab itself.
    let model = Bulged::new(|_| 0.0);
    let ts = [0.0, 0.3, 0.6, 1.0];
    let guides: Vec<Shape> = model
        .guides
        .iter()
        .map(|g| curve_edge(Curve::Bezier(g.clone())))
        .collect();
    let b = check_gordon(&model, &ts, &guides);
    assert!(rel(b.volume, 426312.0 / 175.0) < 1e-9);
    assert!(rel(b.area, 2124.0) < 1e-9);
}

// ---------------------------------------------------------------------------
// Refusals.
// ---------------------------------------------------------------------------

fn try_loft(sections: &[Wire], guides: &[Shape]) -> occt_brepfill::Result<()> {
    let mut loft = LoftWithGuides::new(true);
    for w in sections {
        loft.add_wire(w);
    }
    for g in guides {
        loft.add_guide(g);
    }
    loft.build()
}

#[test]
fn refuses_inconsistent_input() {
    let lo = [
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
    ];
    let hi: Vec<[f64; 3]> = lo.iter().map(|p| [p[0], p[1], 2.0]).collect();
    let good: Vec<Shape> = (0..4).map(|i| line_edge(lo[i], hi[i])).collect();
    assert!(try_loft(&[polygon(&lo), polygon(&hi)], &good).is_ok());

    // A guide that misses the top vertices.
    let mut bad = good.clone();
    bad[1] = line_edge(lo[1], [-1.0, 1.5, 2.0]);
    assert!(try_loft(&[polygon(&lo), polygon(&hi)], &bad).is_err());

    // Different numbers of edges.
    let pent = [
        [1.0, 1.0, 2.0],
        [-1.0, 1.0, 2.0],
        [-1.0, -1.0, 2.0],
        [1.0, -1.0, 2.0],
        [1.5, 0.0, 2.0],
    ];
    assert!(try_loft(&[polygon(&lo), polygon(&pent)], &good).is_err());

    // Guides that cross: the cyclic order differs between the sections.
    let crossed: Vec<Shape> = (0..4)
        .map(|i| line_edge(lo[i], hi[[0, 2, 1, 3][i]]))
        .collect();
    assert!(try_loft(&[polygon(&lo), polygon(&hi)], &crossed).is_err());

    // Two guides through one vertex.
    let mut twice = good.clone();
    twice[1] = good[0].clone();
    assert!(try_loft(&[polygon(&lo), polygon(&hi)], &twice).is_err());
}

// ---------------------------------------------------------------------------
// Cross-checks with OCCT's GeomFill_BSplineCurves.
// ---------------------------------------------------------------------------

/// OCCT 8.0.2 `GeomFill_BSplineCurves(...).Surface()->Value(u, v)` on two bench faces, rows
/// `[u, v, x, y, z]` (probe: the four slab-wall curves `ga`, top line, reversed `gb`, bottom
/// line; the three spire-face curves ridge, reversed ridge, floor line; all Bézier → B-spline).
const OCCT_SLAB4_STRETCH: [[f64; 5]; 9] = [
    [0.25, 0.1, 14.8125, 0.31000000000000016, 6.421875],
    [0.25, 0.5, 14.8125, 0.0, 6.421875],
    [0.25, 0.7, 14.8125, -0.155, 6.421875],
    [0.5, 0.1, 14.25, 0.76000000000000023, 13.125],
    [0.5, 0.5, 14.25, 0.0, 13.125],
    [0.5, 0.7, 14.25, -0.38, 13.125],
    [0.8, 0.1, 9.1199999999999974, 4.8640000000000017, 20.352],
    [0.8, 0.5, 9.1199999999999974, 0.0, 20.352],
    [0.8, 0.7, 9.1199999999999974, -2.4319999999999999, 20.352],
];
const OCCT_SPIRE3: [[[f64; 5]; 9]; 3] = [
    [
        [0.25, 0.1, 12.13875, 10.473749999999999, 5.9619375000000003],
        [0.25, 0.5, 12.09375, 6.46875, 3.4921875],
        [0.25, 0.7, 11.26125, 5.276250000000001, 2.0683125000000002],
        [0.5, 0.1, 12.24, 8.9100000000000001, 12.177],
        [0.5, 0.5, 13.5, 2.2500000000000009, 7.125],
        [
            0.5,
            0.7,
            12.510000000000002,
            0.5400000000000007,
            4.221000000000001,
        ],
        [
            0.8,
            0.1,
            8.3519999999999985,
            3.0239999999999991,
            18.900000000000002,
        ],
        [
            0.8,
            0.5,
            12.960000000000001,
            -5.0400000000000018,
            11.076000000000001,
        ],
        [
            0.8,
            0.7,
            12.672000000000001,
            -6.4800000000000004,
            6.5592000000000024,
        ],
    ],
    [
        [0.25, 0.1, 12.2146875, 11.1268125, 6.085968750000001],
        [0.25, 0.5, 11.4609375, 7.1015625, 3.38671875],
        [
            0.25,
            0.7,
            10.3753125,
            5.3116874999999997,
            1.7907187500000004,
        ],
        [
            0.5,
            0.1,
            12.725999999999999,
            9.3960000000000008,
            12.258000000000001,
        ],
        [0.5, 0.5, 13.5, 2.25, 7.125],
        [
            0.5,
            0.7,
            11.943000000000001,
            -0.02699999999999958,
            4.1265000000000009,
        ],
        [
            0.8,
            0.1,
            8.9585279999999976,
            3.0395519999999991,
            18.887040000000002,
        ],
        [
            0.8,
            0.5,
            13.607999999999999,
            -5.6880000000000006,
            11.184000000000001,
        ],
        [
            0.8,
            0.7,
            12.780863999999999,
            -7.3146240000000002,
            6.7104000000000017,
        ],
    ],
    [
        [
            0.25,
            0.1,
            11.421140625,
            10.325671874999999,
            5.8404375000000011,
        ],
        [0.25, 0.5, 10.353515625, 6.310546875, 3.28125],
        [
            0.25,
            0.7,
            9.905765624999999,
            5.2496718749999998,
            1.9442812500000004,
        ],
        [0.5, 0.1, 11.20725, 8.7884999999999991, 11.944125000000001],
        [0.5, 0.5, 10.96875, 2.25, 6.703125],
        [
            0.5,
            0.7,
            10.525499999999999,
            0.68175000000000041,
            3.9611250000000009,
        ],
        [
            0.8,
            0.1,
            7.6327199999999982,
            3.0045599999999992,
            18.696528000000001,
        ],
        [0.8, 0.5, 11.178000000000001, -4.8780000000000019, 10.698],
        [
            0.8,
            0.7,
            11.265839999999997,
            -6.2532000000000014,
            6.3203040000000019,
        ],
    ],
];

/// The spire face with the degenerate side at the apex: `(reversed ridge b, floor line, ridge a)`,
/// `StretchStyle` (OCCT refuses `CoonsStyle` here: two poles across).
const OCCT_SPIRE3_APEX_STRETCH: [[f64; 5]; 9] = [
    [0.25, 0.1, 7.3125, -5.8500000000000005, 19.265625],
    [0.25, 0.5, 7.3125, 0.0, 19.265625],
    [0.25, 0.7, 7.3125, 2.9249999999999994, 19.265625],
    [0.5, 0.1, 11.25, -9.0, 13.125],
    [0.5, 0.5, 11.25, 0.0, 13.125],
    [0.5, 0.7, 11.25, 4.4999999999999982, 13.125],
    [
        0.8,
        0.1,
        11.519999999999998,
        -9.2160000000000011,
        5.0879999999999992,
    ],
    [0.8, 0.5, 11.519999999999998, 0.0, 5.0879999999999992],
    [
        0.8,
        0.7,
        11.519999999999998,
        4.6079999999999988,
        5.0879999999999992,
    ],
];

fn bs(poles: &[[f64; 3]]) -> BSplineCurve {
    let n = poles.len();
    let p = poles.iter().map(|a| Pnt::new(a[0], a[1], a[2])).collect();
    BSplineCurve::new(
        p,
        vec![0.0, 1.0],
        vec![n as i32, n as i32],
        n as i32 - 1,
        false,
    )
    .unwrap()
}

fn max_dev(s: &occt_geom::BSplineSurface, rows: &[[f64; 5]]) -> f64 {
    rows.iter()
        .map(|r| {
            s.d0(r[0], r[1])
                .unwrap()
                .distance(&Pnt::new(r[2], r[3], r[4]))
        })
        .fold(0.0, f64::max)
}

const SPIRE_RIDGE: [[f64; 3]; 4] = [
    [9.0, 9.0, 0.0],
    [15.0, 15.0, 8.0],
    [12.0, 12.0, 19.0],
    [0.0, 0.0, 24.0],
];

#[test]
fn geomfill_bspline_curves_matches_occt_on_bench_faces() {
    use occt_geomfill::bspline_curves::GeomFillBSplineCurves;
    use occt_geomfill::filling::FillingStyle;
    let styles = [
        FillingStyle::StretchStyle,
        FillingStyle::CoonsStyle,
        FillingStyle::CurvedStyle,
    ];
    // Slab wall: degree-1 sides next to cubic guides.
    let ga = bs(&SLAB_GUIDE);
    let mut gb = bs(&mirror(&SLAB_GUIDE, 1.0, -1.0));
    gb.reverse();
    let top = bs(&[[3.0, 12.2, 24.0], [3.0, -12.2, 24.0]]);
    let bot = bs(&[[12.0, -3.2, 0.0], [12.0, 3.2, 0.0]]);
    for st in styles {
        let r = GeomFillBSplineCurves::from_4(&ga, &top, &gb, &bot, st);
        if st == FillingStyle::CoonsStyle {
            // OCCT: "GeomFill_BSplineCurves: invalid filling style" (two poles across).
            assert!(r.is_err());
        } else {
            assert!(max_dev(r.unwrap().surface().unwrap(), &OCCT_SLAB4_STRETCH) < 1e-12);
        }
    }
    // Spire face: three curves, the fourth side degenerate.
    let ra = bs(&SPIRE_RIDGE);
    let mut rb = bs(&mirror(&SPIRE_RIDGE, 1.0, -1.0));
    rb.reverse();
    let fl = bs(&[[9.0, -9.0, 0.0], [9.0, 9.0, 0.0]]);
    for (i, st) in styles.into_iter().enumerate() {
        let r = GeomFillBSplineCurves::from_3(&ra, &rb, &fl, st).unwrap();
        assert!(
            max_dev(r.surface().unwrap(), &OCCT_SPIRE3[i]) < 1e-12,
            "style {i}"
        );
    }
    let r = GeomFillBSplineCurves::from_3(&rb, &fl, &ra, FillingStyle::StretchStyle).unwrap();
    assert!(max_dev(r.surface().unwrap(), &OCCT_SPIRE3_APEX_STRETCH) < 1e-12);
    assert!(GeomFillBSplineCurves::from_3(&rb, &fl, &ra, FillingStyle::CoonsStyle).is_err());
}

/// On single-span (Bézier) boundaries OCCT's `StretchStyle` blends the poles bilinearly at
/// Greville abscissae `i/n`, which is the bilinearly blended Coons patch: the two-section loft's
/// faces must then be the same surfaces, up to the choice of (u, v) directions.
fn matches_up_to_uv_symmetry(faces: &[occt_topo::topods::Face], rows: &[[f64; 5]]) -> bool {
    type UvMap = fn(f64, f64) -> (f64, f64);
    let maps: [UvMap; 8] = [
        |u, v| (u, v),
        |u, v| (1.0 - u, v),
        |u, v| (u, 1.0 - v),
        |u, v| (1.0 - u, 1.0 - v),
        |u, v| (v, u),
        |u, v| (1.0 - v, u),
        |u, v| (v, 1.0 - u),
        |u, v| (1.0 - v, 1.0 - u),
    ];
    faces.iter().any(|f| {
        let s = tool::surface(f).0.unwrap();
        maps.iter().any(|m| {
            rows.iter().all(|r| {
                let (a, b) = m(r[0], r[1]);
                s.d0(a, b).unwrap().distance(&Pnt::new(r[2], r[3], r[4])) < 1e-12
            })
        })
    })
}

#[test]
fn two_section_faces_are_occt_stretch_fills_on_bezier_boundaries() {
    let g = SLAB_GUIDE;
    let guides: Vec<Shape> = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)]
        .iter()
        .map(|&(sx, sy)| curve_edge(Curve::Bezier(bezier(&mirror(&g, sx, sy)))))
        .collect();
    let mut loft = LoftWithGuides::new(true);
    loft.add_wire(&polygon(&[
        [12.0, 3.2, 0.0],
        [-12.0, 3.2, 0.0],
        [-12.0, -3.2, 0.0],
        [12.0, -3.2, 0.0],
    ]));
    loft.add_wire(&polygon(&[
        [3.0, 12.2, 24.0],
        [-3.0, 12.2, 24.0],
        [-3.0, -12.2, 24.0],
        [3.0, -12.2, 24.0],
    ]));
    guides.iter().for_each(|g| loft.add_guide(g));
    loft.build().unwrap();
    assert!(matches_up_to_uv_symmetry(
        loft.lateral_faces().unwrap(),
        &OCCT_SLAB4_STRETCH
    ));

    let r = SPIRE_RIDGE;
    let guides: Vec<Shape> = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)]
        .iter()
        .map(|&(sx, sy)| curve_edge(Curve::Bezier(bezier(&mirror(&r, sx, sy)))))
        .collect();
    let mut loft = LoftWithGuides::new(true);
    loft.add_wire(&polygon(&[
        [9.0, 9.0, 0.0],
        [-9.0, 9.0, 0.0],
        [-9.0, -9.0, 0.0],
        [9.0, -9.0, 0.0],
    ]));
    loft.add_vertex(&Builder.make_vertex(&Pnt::new(0.0, 0.0, 24.0), 1e-7));
    guides.iter().for_each(|g| loft.add_guide(g));
    loft.build().unwrap();
    assert!(matches_up_to_uv_symmetry(
        loft.lateral_faces().unwrap(),
        &OCCT_SPIRE3_APEX_STRETCH
    ));
}

// ---------------------------------------------------------------------------
// Input variants.
// ---------------------------------------------------------------------------

fn wire_of(edges: &[Shape]) -> Wire {
    let mut mw = MakeWire::new();
    for e in edges {
        mw.add_edge(&occt_topo::topods::edge(e).unwrap()).unwrap();
    }
    mw.wire().unwrap().clone()
}

#[test]
fn guides_as_wires_and_sections_with_more_edges_than_guides() {
    // Every slab guide given as a wire of two Bézier pieces (split at t = 0.35), and every
    // rectangle side split at its midpoint: eight section edges, four guides. All four guides
    // split alike, so pairing at equal parameter still joins mirror points: the slab again.
    let pieces = |sx: f64, sy: f64| -> Shape {
        let full = bezier(&mirror(&SLAB_GUIDE, sx, sy));
        let mut a = full.clone();
        a.segment(0.0, 0.35).unwrap();
        let mut b = full;
        b.segment(0.35, 1.0).unwrap();
        wire_of(&[curve_edge(Curve::Bezier(a)), curve_edge(Curve::Bezier(b))])
            .as_shape()
            .clone()
    };
    let guides: Vec<Shape> = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)]
        .iter()
        .map(|&(sx, sy)| pieces(sx, sy))
        .collect();
    let split = |c: &[[f64; 3]]| -> Wire {
        let mut pts = Vec::new();
        for i in 0..4 {
            let (p, q) = (c[i], c[(i + 1) % 4]);
            pts.push(p);
            pts.push([
                (p[0] + q[0]) / 2.0,
                (p[1] + q[1]) / 2.0,
                (p[2] + q[2]) / 2.0,
            ]);
        }
        polygon(&pts)
    };
    let bottom = split(&[
        [12.0, 3.2, 0.0],
        [-12.0, 3.2, 0.0],
        [-12.0, -3.2, 0.0],
        [12.0, -3.2, 0.0],
    ]);
    let top = split(&[
        [3.0, 12.2, 24.0],
        [-3.0, 12.2, 24.0],
        [-3.0, -12.2, 24.0],
        [3.0, -12.2, 24.0],
    ]);
    let b = build(&[Section::W(bottom), Section::W(top)], &guides);
    assert_eq!(count(&b.shape, ShapeEnum::Face), 6);
    // The joined guides put a C0 knot inside every wall (v = 0.35-ish). The fixed-order Gauss
    // rule of plain BRepGProp does not split there (it is off by 2e-3 relative on this solid);
    // the adaptive one does.
    let volume = volume_properties_eps(&b.shape, 1e-12, false, false)
        .unwrap()
        .0
        .mass();
    let area = surface_properties_eps(&b.shape, 1e-12, false)
        .unwrap()
        .0
        .mass();
    eprintln!(
        "wire guides: volume rel {:.2e}, area rel {:.2e}",
        rel(volume, 426312.0 / 175.0),
        rel(area, 2124.0)
    );
    assert!(rel(volume, 426312.0 / 175.0) < 1e-9);
    assert!(rel(area, 2124.0) < 1e-9);
}

#[test]
fn arc_sections_become_polynomial_within_tolerance() {
    // Circles of radius r at z = 0 and z = h, each cut into four quarter arcs, with straight
    // guides: a cylinder. The rational arcs are approximated by polynomial B-splines (the Boolean
    // sum needs polynomial terms), so the volume is π r² h to the approximation tolerance.
    let (r, h) = (4.0, 9.0);
    let circle = |z: f64| -> Wire {
        let ax = occt_gp::Ax2::from_pnt_dir(
            Pnt::new(0.0, 0.0, z),
            occt_gp::Dir::new(0.0, 0.0, 1.0).unwrap(),
        );
        let hc: HCurve = Arc::new(Curve::Circle(occt_geom::Circle::new(ax, r).unwrap()));
        let q = std::f64::consts::FRAC_PI_2;
        let edges: Vec<Shape> = (0..4)
            .map(|i| {
                MakeEdge::curve_params(&hc, i as f64 * q, (i + 1) as f64 * q)
                    .unwrap()
                    .edge()
                    .unwrap()
                    .as_shape()
                    .clone()
            })
            .collect();
        wire_of(&edges)
    };
    let guides: Vec<Shape> = (0..4)
        .map(|i| {
            let a = i as f64 * std::f64::consts::FRAC_PI_2;
            line_edge(
                [r * a.cos(), r * a.sin(), 0.0],
                [r * a.cos(), r * a.sin(), h],
            )
        })
        .collect();
    let b = build(&[Section::W(circle(0.0)), Section::W(circle(h))], &guides);
    let volume = std::f64::consts::PI * r * r * h;
    eprintln!(
        "cylinder: rel {:.2e}, {:.3} ms/loft",
        rel(b.volume, volume),
        b.seconds * 1e3
    );
    assert!(rel(b.volume, volume) < 1e-6);
}

#[test]
fn shell_when_not_solid() {
    let lo = [
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
    ];
    let hi: Vec<[f64; 3]> = lo.iter().map(|p| [p[0] * 0.5, p[1] * 0.5, 2.0]).collect();
    let mut loft = LoftWithGuides::new(false);
    loft.add_wire(&polygon(&lo));
    loft.add_wire(&polygon(&hi));
    for i in 0..4 {
        loft.add_guide(&line_edge(lo[i], hi[i]));
    }
    loft.build().unwrap();
    let s = loft.shape().unwrap();
    assert_eq!(s.shape_type(), ShapeEnum::Shell);
    assert_eq!(count(s, ShapeEnum::Face), 4);
    assert!(loft.first_face().unwrap().is_none());
    assert!(Analyzer::new(s, true).unwrap().is_valid_shape().unwrap());
}
