//! A bull-nose cutter plunged beside the groove another one left: the plunge's flat end touches
//! the groove's floor at one point, and the two corner tori share a tube circle through it. The
//! walk along the tori's intersection runs into a face edge short of that point, and the
//! sections left the faces split wrong: OCCT 8.0.2 itself gives a Common of 0 when the point
//! is where both cutters' seams meet (see docs/STATUS.md, "Deliberate departures").

use occt_bop::{Common, Cut};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::modifier::Transform;
use occt_check::Analyzer;
use occt_geom::{Circle, Curve, Plane, Surface};
use occt_gp::{Ax1, Ax2, Ax3, Dir, Pnt, Trsf, Vec3};
use occt_gprop::volume_properties_eps;
use occt_prim::api::MakeOneAxis;
use occt_prim::revol::MakeRevol;
use occt_topo::{Edge, Shape};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

enum Seg {
    Line((f64, f64), (f64, f64)),
    /// From `s` to `e` anticlockwise in the (r, z) plane about `c`.
    Arc {
        c: (f64, f64),
        s: (f64, f64),
        e: (f64, f64),
    },
}

/// The solid swept by a closed (r, z) profile turning once about the z axis, moved to (x0, y0).
fn revolved(segs: &[Seg], x0: f64, y0: f64) -> Shape {
    revolved_part(segs, x0, y0, TAU, 0.0)
}

/// The solid swept by a closed (r, z) profile turning by `angle` about the z axis, then turned
/// by `start` and moved to (x0, y0).
fn revolved_part(segs: &[Seg], x0: f64, y0: f64, angle: f64, start: f64) -> Shape {
    let ny = Dir::new(0.0, -1.0, 0.0).unwrap();
    let mut edges: Vec<Edge> = Vec::new();
    for sg in segs {
        let e = match *sg {
            Seg::Line((r0, z0), (r1, z1)) => {
                MakeEdge::from_points(&Pnt::new(r0, 0.0, z0), &Pnt::new(r1, 0.0, z1)).unwrap()
            }
            Seg::Arc {
                c: (rc, zc),
                s: (r0, z0),
                e: (r1, z1),
            } => {
                let ax = Ax2::new(Pnt::new(rc, 0.0, zc), ny, Dir::DX).unwrap();
                let a0 = (z0 - zc).atan2(r0 - rc).rem_euclid(TAU);
                let mut a1 = (z1 - zc).atan2(r1 - rc).rem_euclid(TAU);
                if a1 <= a0 {
                    a1 += TAU;
                }
                let circle = Circle::new(ax, (r0 - rc).hypot(z0 - zc)).unwrap();
                MakeEdge::curve_params(&Arc::new(Curve::Circle(circle)), a0, a1).unwrap()
            }
        };
        edges.push(e.edge().unwrap().clone());
    }
    let wire = MakeWire::from_edges(&edges).unwrap();
    let plane = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), ny, Dir::DX).unwrap(),
    )));
    let face = MakeFace::surface_wire(&plane, wire.wire().unwrap(), true).unwrap();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let mut s = MakeRevol::new(face.face_result().unwrap().as_shape(), &axis, angle, true)
        .unwrap()
        .shape()
        .clone();
    if volume(&s) < 0.0 {
        s = s.reversed();
    }
    let mut t = Trsf::default();
    t.set_translation(&Vec3::new(x0, y0, 0.0));
    if start != 0.0 {
        let mut turn = Trsf::default();
        turn.set_rotation(&axis, start);
        t = t.multiplied(&turn);
    }
    Transform::new(&s, &t, true)
        .unwrap()
        .shape()
        .unwrap()
        .clone()
}

/// A bull-nose cutter of radius `r` with corners rounded to `c`, its tip at (x0, y0, z).
fn plunge(r: f64, c: f64, x0: f64, y0: f64, z: f64) -> Shape {
    let f = r - c;
    revolved(
        &[
            Seg::Line((0.0, z), (f, z)),
            Seg::Arc {
                c: (f, z + c),
                s: (f, z),
                e: (r, z + c),
            },
            Seg::Line((r, z + c), (r, z + 40.0)),
            Seg::Line((r, z + 40.0), (0.0, z + 40.0)),
            Seg::Line((0.0, z + 40.0), (0.0, z)),
        ],
        x0,
        y0,
    )
}

/// The groove the same cutter cuts turning once about the z axis at radius `rr`.
fn groove(r: f64, c: f64, rr: f64, z: f64) -> Shape {
    groove_part(r, c, rr, z, TAU, 0.0)
}

/// The part of that groove swept turning by `angle` from `start`.
fn groove_part(r: f64, c: f64, rr: f64, z: f64, angle: f64, start: f64) -> Shape {
    let f = r - c;
    revolved_part(
        &[
            Seg::Line((rr - f, z), (rr + f, z)),
            Seg::Arc {
                c: (rr + f, z + c),
                s: (rr + f, z),
                e: (rr + r, z + c),
            },
            Seg::Line((rr + r, z + c), (rr + r, z + 40.0)),
            Seg::Line((rr + r, z + 40.0), (rr - r, z + 40.0)),
            Seg::Line((rr - r, z + 40.0), (rr - r, z + c)),
            Seg::Arc {
                c: (rr - f, z + c),
                s: (rr - r, z + c),
                e: (rr - f, z),
            },
        ],
        0.0,
        0.0,
        angle,
        start,
    )
}

fn volume(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-9, false, false)
        .unwrap()
        .0
        .mass()
}

fn is_valid(s: &Shape) -> bool {
    Analyzer::new(s, true)
        .and_then(|a| a.is_valid_shape())
        .or_else(|_| Analyzer::new(s, false).and_then(|a| a.is_valid_shape()))
        .unwrap()
}

/// Cuts the groove at radius `rr` into a round block, plunges beside it where the two touch
/// (at angle `at` round the z axis), and checks Common and Cut: valid, `common` in volume, and
/// summing to the block.
fn check(r: f64, c: f64, rr: f64, at: f64, common: f64) {
    let f = r - c;
    let x0 = rr - 2.0 * f;
    let blank = MakeOneAxis::cylinder(50.0, 45.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let block = Cut::new(blank, groove(r, c, rr, 41.0)).shape().clone();
    let tool = plunge(r, c, x0 * at.cos(), x0 * at.sin(), 41.0);
    let both = Common::new(block.clone(), tool.clone()).shape().clone();
    let rest = Cut::new(block.clone(), tool).shape().clone();
    assert!(is_valid(&both), "Common validity ({r}, {c}, {rr}, {at})");
    assert!(is_valid(&rest), "Cut validity ({r}, {c}, {rr}, {at})");
    let (vb, vc, vr) = (volume(&block), volume(&both), volume(&rest));
    assert!(
        (vc - common).abs() <= 1e-6 * common,
        "Common {vc}, not {common} ({r}, {c}, {rr}, {at})"
    );
    assert!(
        (vc + vr - vb).abs() <= 1e-9 * vb,
        "Common {vc} + Cut {vr} != block {vb} ({r}, {c}, {rr}, {at})"
    );
}

// The volumes are the integrals of the height between the plunge's end and the block's floor
// over the plunge's disc, by adaptive quadrature split where either surface changes.

/// Where both seams meet the section runs along the floor's edge, within tolerance of it, for some 0.05
/// next to the vertex. A curve that is only close to both surfaces there lies far beside their section, and
/// its pcurve crosses the edge's. OCCT 8.0.2 gives a self-intersecting wire, and a Common 3e-6 short.
#[test]
fn tangent_tori_where_both_seams_meet() {
    check(8.0, 2.0, 21.0, 0.0, 590.038_409_243_432_2);
}

#[test]
fn tangent_tori_off_the_seams() {
    check(8.0, 2.0, 21.0, 0.5, 590.038_409_243_432_2);
    check(8.0, 2.0, 21.0, 3.0, 590.038_409_243_432_2);
}

#[test]
fn tangent_tori_other_sizes() {
    check(5.0, 1.5, 17.0, 0.0, 218.309_407_306_366_5);
    check(5.0, 1.5, 17.0, 2.0, 218.309_407_306_366_5);
}

/// The groove cut in two half turns, so that both corner tori have seams where the halves meet,
/// and the plunge beside it on those seams moved out by 1e-4: the plunge's corner torus then
/// crosses the groove's in a thin crescent next to the point where the flat end touches the
/// floor. The walk recorded a crossing of the floor's edge short of where the section leaves the
/// face, and the Common came out empty with an invalid Cut. The volume is the same quadrature;
/// the walk's accuracy across a crescent this thin keeps the result within some 1.3e-6 of it.
#[test]
fn tangent_tori_groove_in_halves() {
    let (r, c, rr) = (8.0, 2.0, 24.97);
    let x0 = rr - 2.0 * (r - c) + 1.0e-4;
    let blank = MakeOneAxis::cylinder(50.0, 45.0).solid().unwrap().as_shape().clone();
    let half = Cut::new(blank, groove_part(r, c, rr, 41.0, PI, 0.0)).shape().clone();
    let block = Cut::new(half, groove_part(r, c, rr, 41.0, PI, PI)).shape().clone();
    let tool = plunge(r, c, x0 * PI.cos(), x0 * PI.sin(), 41.0);
    let both = Common::new(block.clone(), tool.clone()).shape().clone();
    let rest = Cut::new(block.clone(), tool).shape().clone();
    assert!(is_valid(&both), "Common invalid");
    assert!(is_valid(&rest), "Cut invalid");
    let (vb, vc, vr) = (volume(&block), volume(&both), volume(&rest));
    let common = 601.294_036_321_455_5;
    assert!((vc - common).abs() <= 5e-6 * common, "Common {vc}, not {common}");
    assert!((vc + vr - vb).abs() <= 1e-8 * vb, "Common {vc} + Cut {vr} != block {vb}");
}

/// A dome's ring of bull-nose cuts, then a cutter plunged where two rings' corner tori meet the
/// floor at a seam (the block and cutter as five-axis-dome had them before its 59th cut). The
/// section along the tori reached the vertex, but its last step was a sixth of the one before:
/// the approximation overshot the vertex along the common tangent and came back, and the pcurve
/// crossed the floor's edge (a self-intersecting wire).
#[test]
fn tangent_tori_section_does_not_overshoot_the_vertex() {
    let pair = occt_topo::brep_tools::read(include_str!("data/dome_seam_pair.brep")).unwrap().shape;
    let mut it = occt_topo::topods::Iterator::new(&pair, true, true);
    let block = it.value().clone();
    it.next();
    let tool = it.value().clone();
    let rest = Cut::new(block.clone(), tool.clone()).shape().clone();
    assert!(is_valid(&rest), "Cut invalid");
    let both = Common::new(block.clone(), tool).shape().clone();
    let (vb, vc, vr) = (volume(&block), volume(&both), volume(&rest));
    assert!((vc + vr - vb).abs() <= 1e-8 * vb, "Common {vc} + Cut {vr} != block {vb}");
}

/// A plate cut at once by six pieces of a ball-end mill's raster sweeps (balls, the half
/// cylinders a slide sweeps and their end caps), each sweep's cylinder tangent to the balls at
/// its ends. The sections there are sampled analytic lines; when the tangency passes thinned
/// their points the looser curves split the tools' common faces differently and a stray solid
/// of 12 mm³ stayed in the result (159898.69, two solids). OCCT 8.0.2: 159886.392103008, one
/// solid.
#[test]
fn raster_sweeps_cut_at_once_leave_one_solid() {
    let all = occt_topo::brep_tools::read(include_str!("data/raster_six_sweeps.brep"))
        .unwrap()
        .shape;
    let mut it = occt_topo::topods::Iterator::new(&all, true, true);
    let plate = it.value().clone();
    it.next();
    let mut tools = Vec::new();
    while it.more() {
        tools.push(it.value().clone());
        it.next();
    }
    assert_eq!(tools.len(), 6);
    let op = occt_bop::Cut::new_multi(vec![plate], tools);
    assert!(op.is_done());
    let out = op.shape().clone();
    assert!(is_valid(&out), "Cut invalid");
    let mut nb_solids = 0;
    let mut ex = occt_topo::top_exp::Explorer::find(&out, occt_topo::ShapeEnum::Solid);
    while ex.more() {
        nb_solids += 1;
        ex.next();
    }
    assert_eq!(nb_solids, 1);
    let v = volume(&out);
    assert!((v - 159_886.392_103_008).abs() <= 1e-9 * v, "volume {v}");
}

/// Part of the raster plate and two consecutive sweep pieces of the ball, which overlap in a strip
/// some 1e-4 thick where their cylinders, both tangent to the ball between them, cross. In one Cut,
/// the face of the first piece that bounds the strip was classified out of the second piece by the
/// angle test at a short edge among those near-tangent faces (its other edges said in): the second
/// piece's split then kept the strip, matched none of the plate's splits, and a 26.5 mm³ solid
/// inside the second piece stayed in the result. OCCT 8.0.2 does the same (349.463, two solids);
/// cutting the pieces one after the other, or their fuse, gives 322.937368.
#[test]
fn raster_sweeps_sharing_a_ball_cut_at_once() {
    let all = occt_topo::brep_tools::read(include_str!("data/raster_two_sweeps_tangent_strip.brep"))
        .unwrap()
        .shape;
    let mut it = occt_topo::topods::Iterator::new(&all, true, true);
    let plate = it.value().clone();
    it.next();
    let mut tools = Vec::new();
    while it.more() {
        tools.push(it.value().clone());
        it.next();
    }
    assert_eq!(tools.len(), 2);
    let op = occt_bop::Cut::new_multi(vec![plate], tools);
    assert!(op.is_done());
    let out = op.shape().clone();
    assert!(is_valid(&out), "Cut invalid");
    let mut nb_solids = 0;
    let mut ex = occt_topo::top_exp::Explorer::find(&out, occt_topo::ShapeEnum::Solid);
    while ex.more() {
        nb_solids += 1;
        ex.next();
    }
    assert_eq!(nb_solids, 1);
    let v = volume(&out);
    assert!((v - 322.937_368).abs() <= 1e-6 * v, "volume {v}");
}

/// The whole groove, and the plunge beside it at 0.3 rad moved out by 1e-4 (the crescent of
/// `tangent_tori_groove_in_halves`, away from any seam). FaceFace sampled the tori for IntPolyh
/// as Adaptor3d_TopolTool does (15 x 15) and not as IntTools_TopolTool, the tool IntTools_FaceFace
/// gives IntPatch, does (50 x 10): with other start points the walk missed the section's piece
/// along the floor, and the Common came out empty. OCCT 8.0.2 gives 601.293966 with an invalid
/// Common. The volume is the same quadrature as for the halves.
#[test]
fn tangent_tori_full_groove_off_the_seams() {
    let (r, c, rr, at) = (8.0, 2.0, 24.97, 0.3);
    let x0 = rr - 2.0 * (r - c) + 1.0e-4;
    let blank = MakeOneAxis::cylinder(50.0, 45.0)
        .solid()
        .unwrap()
        .as_shape()
        .clone();
    let block = Cut::new(blank, groove(r, c, rr, 41.0)).shape().clone();
    let tool = plunge(r, c, x0 * f64::cos(at), x0 * f64::sin(at), 41.0);
    let both = Common::new(block.clone(), tool.clone()).shape().clone();
    let rest = Cut::new(block.clone(), tool).shape().clone();
    assert!(is_valid(&both), "Common invalid");
    assert!(is_valid(&rest), "Cut invalid");
    let (vb, vc, vr) = (volume(&block), volume(&both), volume(&rest));
    let common = 601.294_036_321_455_5;
    assert!(
        (vc - common).abs() <= 5e-6 * common,
        "Common {vc}, not {common}"
    );
    assert!(
        (vc + vr - vb).abs() <= 1e-8 * vb,
        "Common {vc} + Cut {vr} != block {vb}"
    );
}

/// A raster plate with a ball's cavity and a groove the previous pass left, and the next sweep
/// piece of the ball: its start sphere is the cavity's, and its cylinder, tangent to that sphere,
/// crosses the sliver of the ball that joins two groove pieces some 3e-4 from the cavity's edge.
/// ALineToWLine put no point between the two vertices of that section (0.03 mm apart, but 2e-4
/// in the parameter, which turns slowly where the curve runs along the cylinder): the chord's
/// pcurve left the sliver and the section was dropped, so nothing split the piece's cylinder and
/// every face of the piece was out. OCCT 8.0.2 does the same (Common 0, Cut leaves the plate);
/// with a fuzzy value of 1e-3 it gives 30.984221.
#[test]
fn raster_sweep_starting_in_its_own_cavity() {
    let pair = occt_topo::brep_tools::read(include_str!("data/ball_cavity_coincident_pair.brep"))
        .unwrap()
        .shape;
    let mut it = occt_topo::topods::Iterator::new(&pair, true, true);
    let block = it.value().clone();
    it.next();
    let tool = it.value().clone();
    let both = Common::new(block.clone(), tool.clone()).shape().clone();
    let rest = Cut::new(block.clone(), tool).shape().clone();
    assert!(is_valid(&both), "Common invalid");
    assert!(is_valid(&rest), "Cut invalid");
    let (vb, vc, vr) = (volume(&block), volume(&both), volume(&rest));
    assert!((vc - 30.984_221).abs() <= 1e-6 * vc, "Common {vc}");
    assert!(
        (vc + vr - vb).abs() <= 1e-8 * vb,
        "Common {vc} + Cut {vr} != block {vb}"
    );
}

/// The dome's stock, the cutter where a turn starts, and the piece that turn sweeps (as the dome's
/// first batch of cuts had them, written to 15 digits). The piece's face swept by the boundary of
/// the cutter's leading face touches the cutter's corner torus along that boundary circle; the
/// walk's section line between the two runs up to 4.5e-4 across the contact while staying within
/// 2e-7 of both surfaces, so OCCT's existing-edge test (the line's middle on the circle within a
/// few tolerances) took it for a new edge. With the circle it bounded a sliver face some 1e-6 mm²
/// in area that no shell closes: the two tools' fuse came out empty, and the Cut by both kept the
/// turn's material as a second solid (353414.076, as in OCCT 8.0.2). The strip between the line
/// and the circle lies on both surfaces within tolerance, so the line is the circle; cutting the
/// tools one after the other gives 353222.699871.
#[test]
fn dome_cutter_and_its_turn_cut_at_once() {
    let all = occt_topo::brep_tools::read(include_str!("data/dome_cutter_and_its_turn.brep"))
        .unwrap()
        .shape;
    let mut it = occt_topo::topods::Iterator::new(&all, true, true);
    let stock = it.value().clone();
    it.next();
    let mut tools = Vec::new();
    while it.more() {
        tools.push(it.value().clone());
        it.next();
    }
    assert_eq!(tools.len(), 2);
    let solids = |s: &Shape| {
        let mut n = 0;
        let mut ex = occt_topo::top_exp::Explorer::find(s, occt_topo::ShapeEnum::Solid);
        while ex.more() {
            n += 1;
            ex.next();
        }
        n
    };
    let op = occt_bop::Cut::new_multi(vec![stock.clone()], tools.clone());
    assert!(op.is_done());
    let out = op.shape().clone();
    assert!(is_valid(&out), "Cut invalid");
    assert_eq!(solids(&out), 1);
    let v = volume(&out);
    assert!((v - 353_222.699_871).abs() <= 1e-9 * v, "volume {v}");
    let fused = occt_bop::Fuse::new(tools[0].clone(), tools[1].clone())
        .shape()
        .clone();
    assert!(is_valid(&fused), "Fuse invalid");
    assert_eq!(solids(&fused), 1);
    let both = volume(&tools[0]) + volume(&tools[1]);
    let common = volume(occt_bop::Common::new(tools[0].clone(), tools[1].clone()).shape());
    assert!(
        (volume(&fused) - (both - common)).abs() <= 1e-6 * both,
        "fuse {}",
        volume(&fused)
    );
}

/// The opposite of `dome_cutter_and_its_turn_cut_at_once`: two faces crossing at a shallow angle
/// (1e-3), not touching, where the section line ends on both vertices of a real edge that runs
/// beside it. The plate's top is bounded above by an arc from (-1, 0) to (1, 0) rising 0.01 at
/// its middle; the box's bottom, tilted about the x axis, crosses the top along y = 0, between the
/// arc's vertices. The arc is no contact of the two faces (it leaves the tilted plane by up to
/// 1e-5), so the section must stay an edge of its own: the Common is the wedge under y = 0, whose
/// volume is tan(1e-3), and none of its edges reaches towards the arc.
#[test]
fn shallow_crossing_beside_an_edge_keeps_its_own_section() {
    use occt_prim::api::MakeBox;
    use occt_prim::prism::MakePrism;
    let (theta, s): (f64, f64) = (1e-3, 0.01);
    let r = (1.0 + s * s) / (2.0 * s);
    let c = Pnt::new(0.0, s - r, 0.0);
    let arc = Circle::new(Ax2::new(c, Dir::DZ, Dir::DX).unwrap(), r).unwrap();
    let (a_b, a_a) = ((r - s).atan2(1.0), (r - s).atan2(-1.0));
    let line = |p: (f64, f64), q: (f64, f64)| {
        MakeEdge::from_points(&Pnt::new(p.0, p.1, 0.0), &Pnt::new(q.0, q.1, 0.0))
            .unwrap()
            .edge()
            .unwrap()
            .clone()
    };
    let edges = vec![
        MakeEdge::curve_params(&Arc::new(Curve::Circle(arc)), a_b, a_a)
            .unwrap()
            .edge()
            .unwrap()
            .clone(),
        line((-1.0, 0.0), (-1.0, -1.0)),
        line((-1.0, -1.0), (1.0, -1.0)),
        line((1.0, -1.0), (1.0, 0.0)),
    ];
    let wire = MakeWire::from_edges(&edges).unwrap();
    let plane = Arc::new(Surface::Plane(Plane::new(
        Ax3::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ, Dir::DX).unwrap(),
    )));
    let face = MakeFace::surface_wire(&plane, wire.wire().unwrap(), true).unwrap();
    let plate = MakePrism::new(
        face.face_result().unwrap().as_shape(),
        &Vec3::new(0.0, 0.0, -1.0),
        false,
        true,
    )
    .unwrap()
    .shape;
    let phi = 2.0 * (1.0 / r).asin();
    let plate_volume = 2.0 + r * r * (phi - phi.sin()) / 2.0;
    assert!(
        (volume(&plate) - plate_volume).abs() <= 1e-9,
        "plate {}",
        volume(&plate)
    );
    let block = MakeBox::from_corners(&Pnt::new(-2.0, -2.0, 0.0), &Pnt::new(2.0, 2.0, 1.0))
        .solid()
        .unwrap()
        .into_shape();
    let mut turn = Trsf::default();
    turn.set_rotation(&Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DX), theta);
    let tilted = Transform::new(&block, &turn, true)
        .unwrap()
        .shape()
        .unwrap()
        .clone();

    let common = Common::new(plate.clone(), tilted.clone()).shape().clone();
    assert!(is_valid(&common), "Common invalid");
    let v = volume(&common);
    assert!((v - theta.tan()).abs() <= 1e-6 * theta.tan(), "common {v}");
    let mut ex = occt_topo::top_exp::Explorer::find(&common, occt_topo::ShapeEnum::Edge);
    while ex.more() {
        let e = Edge::from_shape_unchecked(ex.current().clone());
        let (cu, t1, t2) = occt_topo::brep::tool::curve_transformed(&e).unwrap();
        let m = occt_geom::GeomCurve::value(cu.unwrap().as_ref(), 0.5 * (t1 + t2)).unwrap();
        assert!(
            m.y() <= 1e-7,
            "an edge of the Common bulges to y = {}",
            m.y()
        );
        ex.next();
    }
    let cut = Cut::new(plate, tilted).shape().clone();
    assert!(is_valid(&cut), "Cut invalid");
    let vc = volume(&cut);
    assert!(
        (vc - (plate_volume - theta.tan())).abs() <= 1e-9,
        "cut {vc}"
    );
}

/// The plunge beside the whole groove at sixteen places around it, touching it, just short of it and up to
/// 0.01 into it. The two rims then cross in points a hair apart, in which the corner tori touch: the piece of
/// their section past a torus's seam was missed (it is shorter than the search's mesh), sections stopped
/// short of the crossing or ran beside it, and at a quarter of the places the Common came out empty, but
/// valid. Turning both solids does not change the volume.
#[test]
fn tangent_tori_all_around() {
    let (r, c, rr) = (8.0, 2.0, 24.97);
    let blank = MakeOneAxis::cylinder(50.0, 45.0).solid().unwrap().as_shape().clone();
    let block = Cut::new(blank, groove(r, c, rr, 41.0)).shape().clone();
    let vb = volume(&block);
    // The quadrature of `tangent_tori_full_groove_off_the_seams` is for 1e-4.
    let mut known = Some(601.294_036_321_455_5);
    for d in [1.0e-4, 1.0e-2, 1.0e-3, 1.0e-5, 0.0, -1.0e-4] {
        let x0 = rr - 2.0 * (r - c) + d;
        for k in 0..16 {
            let at = 0.05 + 0.39 * f64::from(k);
            let tool = plunge(r, c, x0 * at.cos(), x0 * at.sin(), 41.0);
            let both = Common::new(block.clone(), tool.clone()).shape().clone();
            let rest = Cut::new(block.clone(), tool).shape().clone();
            assert!(is_valid(&both) && is_valid(&rest), "{d} in at {at}: not valid");
            let (vc, vr) = (volume(&both), volume(&rest));
            let want = *known.get_or_insert(vc);
            // Where they only just touch, the section is the least sure.
            let sure = if d == 0.0 { 5.0e-8 } else { 1.0e-8 };
            assert!((vc - want).abs() <= sure * want, "{d} in at {at}: Common {vc}, not {want}");
            assert!((vc + vr - vb).abs() <= 1.0e-8 * vb, "{d} in at {at}: Common {vc} + Cut {vr} != block {vb}");
        }
        known = None;
    }
}
/// As `tangent_tori_all_around`, at exactly 180 degrees, where the seam of the plunge's floor and tori runs
/// through the touch, and beside it down to 1e-7.
#[test]
fn tangent_tori_beside_the_plunges_seam() {
    let (r, c) = (8.0, 2.0);
    for rr in [21.0, 24.97] {
        for d in [0.0, 1.0e-5, 1.0e-4, 1.0e-3, 1.0e-2] {
            let x0 = rr - 2.0 * (r - c) + d;
            // Where they only just touch, the section is the least sure.
            let sure = if d == 0.0 { 1.0e-7 } else { 5.0e-8 };
            let mut known = None;
            for off in [0.0, 1.0e-7, -1.0e-7, 1.0e-5, -1.0e-5, 1.0e-3, -1.0e-3, 1.0e-2, -1.0e-2] {
                let at = std::f64::consts::PI + off;
                let blank = MakeOneAxis::cylinder(50.0, 45.0).solid().unwrap().as_shape().clone();
                let block = Cut::new(blank, groove(r, c, rr, 41.0)).shape().clone();
                let vb = volume(&block);
                let tool = plunge(r, c, x0 * at.cos(), x0 * at.sin(), 41.0);
                let both = Common::new(block.clone(), tool.clone()).shape().clone();
                let rest = Cut::new(block, tool).shape().clone();
                assert!(is_valid(&both) && is_valid(&rest), "{rr}, {d} in, {off} beside: not valid");
                let (vc, vr) = (volume(&both), volume(&rest));
                let want = *known.get_or_insert(vc);
                assert!((vc - want).abs() <= sure * want, "{rr}, {d} in, {off} beside: {vc}, not {want}");
                assert!((vc + vr - vb).abs() <= 1.0e-8 * vb, "{rr}, {d} in, {off} beside: {vc} + {vr} != {vb}");
            }
        }
    }
}
