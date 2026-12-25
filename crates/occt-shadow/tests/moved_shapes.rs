//! A part that stands somewhere else must give the same result there.
//!
//! A shape is moved by a `Location` on it: its geometry stays where it was made, and every reader
//! has to apply the placement. One that forgets is right on parts made in place and wrong on moved
//! ones, and on the far end of every extrusion, which is the near end moved. So each operation runs
//! on a part at rest and on the same part turned and shifted, and the two results are held to be
//! one: volume, centre, validity, and the volume its triangles enclose. Refusals must agree too.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::f64::consts::{FRAC_PI_2, PI};
use std::fmt::Display;
use std::sync::Arc;

use occt_bop::{Common, Cut, Defeaturing, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_brepbuilder2::modifier::Unplaced;
use occt_brepfill::api::{MakePipeShell, ThruSections};
use occt_check::Analyzer;
use occt_classify::brep_class::FaceClassifier;
use occt_fillet::{MakeChamfer, MakeFillet};
use occt_geom::{BezierCurve, Circle, Curve, GeomCurve, GeomSurface, Plane, Surface};
use occt_gp::{Ax1, Ax2, Dir, Pln, Pnt, Pnt2d, Trsf, Vec3};
use occt_gprop::brep_gprop::volume_properties_eps;
use occt_offset::{DraftAngle, JoinType, MakeOffsetShape, MakeThickSolid, OffsetMode};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_shapeanalysis::shape_analysis::ShapeAnalysisSurface;
use occt_shapeupgrade::UnifySameDomain;
use occt_topo::brep::tool as bt;
use occt_topo::{
    top_exp, Builder, Edge, Explorer, Face, IndexedMapOfShape, Location, Shape, ShapeEnum, State, Wire,
};

type Built = Result<Shape, String>;

fn why(e: impl Display) -> String {
    e.to_string()
}

/// Where the part stands: nowhere (at rest), or turned about a skew axis and shifted.
struct Place(Option<Trsf>);

impl Place {
    fn moved() -> Place {
        let mut turn = Trsf::new();
        turn.set_rotation(&Ax1::new(p(3.0, -2.0, 1.0), Dir::new(1.0, 2.0, -1.5).unwrap()), 0.7);
        let mut shift = Trsf::new();
        shift.set_translation(&Vec3::new(40.0, -25.0, 13.0));
        Place(Some(shift.multiplied(&turn)))
    }
    fn pnt(&self, q: Pnt) -> Pnt {
        self.0.as_ref().map_or(q, |t| q.transformed(t))
    }
    fn vec(&self, v: Vec3) -> Vec3 {
        Vec3::from_points(&self.pnt(p(0.0, 0.0, 0.0)), &self.pnt(p(v.x(), v.y(), v.z())))
    }
    fn shape(&self, s: &Shape) -> Shape {
        self.0.as_ref().map_or(s.clone(), |t| s.moved(&Location::new(t)))
    }
}

fn p(x: f64, y: f64, z: f64) -> Pnt {
    Pnt::new(x, y, z)
}

// ---- the parts ----

/// A line, two arcs of one circle, a line, a Bezier curve.
fn profile() -> Wire {
    let circle = Circle::new(Ax2::from_pnt_dir(p(10.0, 5.0, 0.0), Dir::DZ), 5.0).unwrap();
    let circle = Arc::new(Curve::Circle(circle));
    let poles = vec![p(0.0, 10.0, 0.0), p(-3.0, 7.0, 0.0), p(-3.0, 3.0, 0.0), p(0.0, 0.0, 0.0)];
    let bezier = Arc::new(Curve::Bezier(BezierCurve::new(poles).unwrap()));
    let edges = [
        MakeEdge::from_points(&p(0.0, 0.0, 0.0), &p(10.0, 0.0, 0.0)),
        MakeEdge::curve_params(&circle, -FRAC_PI_2, 0.3),
        MakeEdge::curve_params(&circle, 0.3, FRAC_PI_2),
        MakeEdge::from_points(&p(10.0, 10.0, 0.0), &p(0.0, 10.0, 0.0)),
        MakeEdge::curve(&bezier),
    ]
    .map(|e| e.unwrap().edge().unwrap().clone());
    MakeWire::from_edges(&edges).unwrap().wire().unwrap().clone()
}

/// Two blocks at right angles, 6 high: its rounded offset has an eighth of a ball at each corner.
fn ell() -> Shape {
    let at = [(0.0, 0.0), (12.0, 0.0), (12.0, 5.0), (5.0, 5.0), (5.0, 9.0), (0.0, 9.0), (0.0, 0.0)];
    let side = |w: &[(f64, f64)]| MakeEdge::from_points(&p(w[0].0, w[0].1, 0.0), &p(w[1].0, w[1].1, 0.0));
    let edges: Vec<Edge> = at.windows(2).map(|w| side(w).unwrap().edge().unwrap().clone()).collect();
    let plane = Arc::new(Surface::Plane(Plane::from_pnt_dir(p(0.0, 0.0, 0.0), Dir::DZ)));
    let wire = MakeWire::from_edges(&edges).unwrap().wire().unwrap().clone();
    let face = MakeFace::surface_wire(&plane, &wire, true).unwrap().face_result().unwrap().as_shape().clone();
    MakePrism::new(&face, &Vec3::new(0.0, 0.0, 6.0), false, true).unwrap().shape.clone()
}

/// The profile extruded by 6.
fn slab() -> Shape {
    let plane = Arc::new(Surface::Plane(Plane::from_pnt_dir(p(0.0, 0.0, 0.0), Dir::DZ)));
    let face = MakeFace::surface_wire(&plane, &profile(), true).unwrap();
    let face = face.face_result().unwrap().as_shape().clone();
    MakePrism::new(&face, &Vec3::new(0.0, 0.0, 6.0), false, true).unwrap().shape.clone()
}

/// A plate with a post on it and a hole through it.
fn post() -> Shape {
    let plate = MakeBox::new(20.0, 16.0, 5.0).solid().unwrap().into_shape();
    let with_post = fuse(&plate, &cylinder(p(8.0, 8.0, 5.0), 4.0, 7.0)).unwrap();
    cut(&with_post, &cylinder(p(16.0, 8.0, -1.0), 2.0, 10.0)).unwrap()
}

fn cone() -> Shape {
    let at = Ax2::from_pnt_dir(p(0.0, 0.0, 0.0), Dir::DZ);
    MakeOneAxis::cone_axes(at, 6.0, 3.0, 8.0).unwrap().solid().unwrap().into_shape()
}

fn cylinder(base: Pnt, r: f64, h: f64) -> Shape {
    MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(base, Dir::DZ), r, h).solid().unwrap().into_shape()
}

fn block(a: Pnt, b: Pnt) -> Shape {
    MakeBox::from_corners(&a, &b).solid().unwrap().into_shape()
}

// ---- finding faces and edges by where they are ----

fn edges(s: &Shape, on: impl Fn(Pnt) -> bool) -> Vec<Edge> {
    let mut all = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Edge, &mut all);
    let middle = |e: &Edge| {
        let (c, first, last) = bt::curve_transformed(e).ok()?;
        c?.value(0.5 * (first + last)).ok()
    };
    (1..=all.extent())
        .map(|i| Edge::try_from(all.find_key(i).clone()).unwrap())
        .filter(|e| !bt::degenerated(e) && middle(e).is_some_and(&on))
        .collect()
}

fn near(at: Pnt) -> impl Fn(Pnt) -> bool {
    move |q| q.distance(&at) < 1e-6
}

/// Whether a point lies on the circle about `centre` square to `up`.
fn on_circle(centre: Pnt, up: Vec3, r: f64) -> impl Fn(Pnt) -> bool {
    move |q| {
        let out = Vec3::from_points(&centre, &q);
        out.dot(&up).abs() < 1e-6 && (out.magnitude() - r).abs() < 1e-6
    }
}

fn faces(s: &Shape) -> Vec<Face> {
    let mut all = IndexedMapOfShape::new();
    top_exp::map_shapes(s, ShapeEnum::Face, &mut all);
    (1..=all.extent()).map(|i| Face::try_from(all.find_key(i).clone()).unwrap()).collect()
}

fn face_at(s: &Shape, q: Pnt) -> Result<Face, String> {
    let through = |f: &Face| {
        let mut on = ShapeAnalysisSurface::new(bt::surface_transformed(f).ok()??);
        let uv = on.value_of_uv(q, 1e-6);
        // where the angle wraps, the point has a copy of itself one period on
        let turns = |periodic: bool, period: f64| if periodic { vec![0.0, period, -period] } else { vec![0.0] };
        let us = turns(on.surface().is_u_periodic(), on.surface().u_period().unwrap_or(0.0));
        let vs = turns(on.surface().is_v_periodic(), on.surface().v_period().unwrap_or(0.0));
        let inside = us.iter().any(|du| {
            vs.iter().any(|dv| {
                let mut c = FaceClassifier::new();
                c.perform(f, &Pnt2d::new(uv.x() + du, uv.y() + dv), 1e-5, false, 0.1).is_ok()
                    && matches!(c.state(), State::In | State::On)
            })
        });
        (on.value(uv.x(), uv.y()).distance(&q) < 1e-5 && inside).then_some(())
    };
    let found: Vec<Face> = faces(s).into_iter().filter(|f| through(f).is_some()).collect();
    <[Face; 1]>::try_from(found).map(|[f]| f).map_err(|v| format!("{} faces there", v.len()))
}

// ---- the operations ----

fn fuse(a: &Shape, b: &Shape) -> Built {
    let mut op = Fuse::new(a.clone(), b.clone());
    op.build();
    if op.is_done() { Ok(op.shape().clone()) } else { Err("fuse".into()) }
}

fn cut(a: &Shape, b: &Shape) -> Built {
    let mut op = Cut::new(a.clone(), b.clone());
    op.build();
    if op.is_done() { Ok(op.shape().clone()) } else { Err("cut".into()) }
}

fn common(a: &Shape, b: &Shape) -> Built {
    let mut op = Common::new(a.clone(), b.clone());
    op.build();
    if op.is_done() { Ok(op.shape().clone()) } else { Err("common".into()) }
}

fn unify(s: &Shape) -> Built {
    let mut op = UnifySameDomain::from_shape(s.clone(), true, true, false);
    op.build();
    Ok(op.shape().clone())
}

fn offset(s: &Shape, by: f64, join: JoinType) -> Built {
    let mut op = MakeOffsetShape::new();
    op.perform_by_join(s, by, 1e-5, OffsetMode::Skin, false, false, join, false);
    if op.is_done() { Ok(op.shape().clone()) } else { Err("offset".into()) }
}

fn shell(s: &Shape, open: Face) -> Built {
    let mut op = MakeThickSolid::new();
    let join = JoinType::Intersection;
    op.make_thick_solid_by_join(s, &[open], -0.6, 1e-5, OffsetMode::Skin, false, false, join, false);
    if op.is_done() { Ok(op.shape().clone()) } else { Err("shell".into()) }
}

fn fillet(s: &Shape, edges: &[Edge], r: f64) -> Built {
    if edges.is_empty() {
        return Err("no edge".into());
    }
    let mut op = MakeFillet::new(s.clone());
    edges.iter().for_each(|e| op.add_radius(r, e));
    op.build();
    op.shape().cloned().map_err(|_| format!("{:?}", op.last_error()))
}

fn chamfer(s: &Shape, edges: &[Edge], d: f64) -> Built {
    if edges.is_empty() {
        return Err("no edge".into());
    }
    let mut op = MakeChamfer::new(s.clone());
    edges.iter().for_each(|e| op.add_sym(d, e));
    op.build();
    op.shape().cloned().map_err(|_| format!("{:?}", op.last_error()))
}

fn sew(s: &Shape) -> Built {
    let mut op = occt_sewing::Sewing::new(1e-6, true, true, true, false);
    for f in faces(s) {
        op.add(f.as_shape()).map_err(why)?;
    }
    op.perform().map_err(why)?;
    let solid = Builder.make_solid();
    let mut shells = Explorer::find(op.sewed_shape(), ShapeEnum::Shell);
    while shells.more() {
        Builder.add(solid.as_shape(), shells.current()).map_err(why)?;
        shells.next();
    }
    Ok(solid.into_shape())
}

// ---- comparing ----

#[derive(Debug)]
struct Measured {
    volume: f64,
    centre: Pnt,
    valid: bool,
    triangles: f64,
}

fn measure(s: &Shape) -> Measured {
    let props = volume_properties_eps(s, 1e-9, false, false).unwrap().0;
    let stl = occt_io::stl::write_stl_binary(s, 0.02, 0.2).unwrap();
    Measured {
        volume: props.mass(),
        centre: props.centre_of_mass(),
        valid: Analyzer::new(s, true).and_then(|a| a.is_valid_shape()).unwrap(),
        triangles: occt_io::stl::read_stl(&stl).unwrap().signed_volume(),
    }
}

/// Runs `op` on the part at rest and moved; the results must be one, and be there when `works`.
fn same(name: &str, part: &Shape, works: bool, op: impl Fn(&Shape, &Place) -> Built) {
    let there = Place::moved();
    match (op(part, &Place(None)), op(&there.shape(part), &there)) {
        (Ok(a), Ok(b)) => {
            assert!(works, "{name}: works now; say so in this test");
            let (a, b) = (measure(&a), measure(&b));
            let text = format!("{name}: at rest {a:?}, moved {b:?}");
            assert!(a.valid && b.valid, "{text}");
            assert!((a.volume - b.volume).abs() < 1e-6 * a.volume, "{text}");
            assert!(there.pnt(a.centre).distance(&b.centre) < 1e-6, "{text}");
            for m in [&a, &b] {
                assert!((m.triangles - m.volume).abs() < 6e-3 * m.volume, "{text}");
            }
        }
        (Err(a), Err(b)) => {
            assert!(!works, "{name}: refused: {a}");
            assert_eq!(a, b, "{name}");
        }
        (a, b) => panic!("{name}: at rest {:?}, moved {:?}", a.map(|s| measure(&s)), b.map(|s| measure(&s))),
    }
}

fn parts() -> [(&'static str, Shape); 3] {
    [("slab", slab()), ("post", post()), ("cone", cone())]
}

#[test]
fn as_it_is_and_through_files() {
    for (n, s) in parts() {
        same(&format!("{n} as it is"), &s, true, |s, _| Ok(s.clone()));
        same(&format!("{n} through STEP"), &s, true, |s, _| {
            let text = occt_io::step_write::write_step(s, "part").map_err(why)?;
            Ok(occt_io::step_read::read_step(text.as_bytes()).map_err(why)?.shape)
        });
    }
}

#[test]
fn healed() {
    for (n, s) in parts() {
        same(&format!("{n} unified"), &s, true, |s, _| unify(s));
        same(&format!("{n} sewn"), &s, true, |s, _| sew(s));
        same(&format!("{n} fixed"), &s, true, |s, _| {
            let mut op = occt_shapefix::ShapeFixShape::from_shape(s);
            op.perform();
            Ok(op.shape().clone())
        });
    }
}

#[test]
fn booleans() {
    let (a, b) = (block(p(2.0, 1.0, 1.0), p(7.5, 30.0, 4.0)), block(p(1.0, 1.0, -3.0), p(4.0, 4.0, 0.0)));
    for (n, s) in parts() {
        same(&format!("{n} less a block"), &s, true, |s, at| cut(s, &at.shape(&a)));
        same(&format!("{n} within a block"), &s, true, |s, at| common(s, &at.shape(&a)));
        same(&format!("{n} with a block on its face"), &s, true, |s, at| fuse(s, &at.shape(&b)));
        let with_itself = |s: &Shape, at: &Place| {
            let mut t = Trsf::new();
            t.set_translation(&at.vec(Vec3::new(3.0, 2.0, 0.0)));
            fuse(s, &s.moved(&Location::new(&t)))
        };
        same(&format!("{n} with itself further on"), &s, true, with_itself);
        same(&format!("{n} with itself, unified"), &s, true, |s, at| unify(&with_itself(s, at)?));
    }
}

#[test]
fn offsets() {
    same("ell grown, rounded", &ell(), true, |s, _| offset(s, 0.5, JoinType::Arc));
    same("ell shrunk", &ell(), true, |s, _| offset(s, -0.5, JoinType::Intersection));
    same("block grown, rounded", &block(p(0.0, 0.0, 0.0), p(5.0, 4.0, 3.0)), true, |s, _| offset(s, 0.5, JoinType::Arc));
    let top = [p(5.0, 5.0, 6.0), p(8.0, 8.0, 12.0), p(0.0, 0.0, 8.0)];
    for ((n, s), top) in parts().into_iter().zip(top) {
        // the general engine has no offset of an extruded Bezier curve or of the post's foot yet
        let analytic = n == "cone";
        same(&format!("{n} grown, sharp"), &s, analytic, |s, _| offset(s, 0.5, JoinType::Intersection));
        same(&format!("{n} grown, rounded"), &s, n != "slab", |s, _| offset(s, 0.5, JoinType::Arc));
        same(&format!("{n} shrunk"), &s, analytic, |s, _| offset(s, -0.5, JoinType::Intersection));
        same(&format!("{n} hollowed"), &s, analytic, |s, at| shell(s, face_at(s, at.pnt(top))?));
    }
}

#[test]
fn straight_edges_blended() {
    for (n, s, m) in [("slab", slab(), p(5.0, 0.0, 6.0)), ("post", post(), p(10.0, 0.0, 5.0))] {
        same(&format!("{n} filleted"), &s, true, |s, at| fillet(s, &edges(s, near(at.pnt(m))), 0.5));
        same(&format!("{n} chamfered"), &s, true, |s, at| chamfer(s, &edges(s, near(at.pnt(m))), 0.5));
    }
    same("post, changing radius", &post(), true, |s, at| {
        let along = edges(s, near(at.pnt(p(10.0, 0.0, 5.0))));
        let mut op = MakeFillet::new(s.clone());
        op.add_variable(0.4, 1.2, &along[0]);
        op.build();
        op.shape().cloned().map_err(why)
    });
}

#[test]
fn round_edges_blended() {
    let rings = [
        ("foot of the post", post(), p(8.0, 8.0, 5.0), 4.0),
        ("top of the post", post(), p(8.0, 8.0, 12.0), 4.0),
        ("mouth of the hole", post(), p(16.0, 8.0, 5.0), 2.0),
        ("arcs of the slab", slab(), p(10.0, 5.0, 6.0), 5.0),
        ("rim of the cone", cone(), p(0.0, 0.0, 8.0), 3.0),
    ];
    for (n, s, c, r) in rings {
        let ring = |s: &Shape, at: &Place| edges(s, on_circle(at.pnt(c), at.vec(Vec3::new(0.0, 0.0, 1.0)), r));
        same(&format!("{n} filleted"), &s, true, |s, at| fillet(s, &ring(s, at), 0.4));
        same(&format!("{n} chamfered"), &s, true, |s, at| chamfer(s, &ring(s, at), 0.4));
    }
}

/// The top edge of an extrusion is its bottom edge moved: one body, two edges. Blending one must
/// blend that one, and say so.
#[test]
fn a_blend_knows_the_top_edge_from_the_bottom_edge() {
    let s = slab();
    for (z, other) in [(6.0, 0.0), (0.0, 6.0)] {
        let edge = |z: f64| edges(&s, near(p(5.0, 0.0, z))).remove(0);
        let (this, that) = (edge(z), edge(other));
        assert!(this.is_partner(that.as_shape()) && !this.is_same(that.as_shape()));
        let mut op = MakeFillet::new(s.clone());
        op.add_radius(0.5, &this);
        op.build();
        assert_eq!(op.generated(this.as_shape()).len(), 1, "z = {z}");
        assert!(op.generated(that.as_shape()).is_empty(), "z = {z}");
        let round = op.generated(this.as_shape())[0].clone();
        let mut on_it = 0;
        let mut corners = Explorer::find(&round, ShapeEnum::Vertex);
        while corners.more() {
            let v = occt_topo::topods::vertex(corners.current()).unwrap();
            on_it += usize::from((bt::pnt(&v).z() - z).abs() < 0.5 + 1e-6);
            corners.next();
        }
        assert_eq!(on_it, 8, "z = {z}: the round is not at the edge asked for");
    }
}

#[test]
fn faces_changed() {
    let (hole, front) = (p(14.0, 8.0, 2.5), p(5.0, 0.0, 3.0));
    same("the hole deleted", &post(), true, |s, at| {
        let mut op = Defeaturing::new();
        op.set_shape(s.clone());
        op.add_faces_to_remove(std::iter::once(face_at(s, at.pnt(hole))?));
        op.build();
        if op.is_done() { Ok(op.shape().clone()) } else { Err("defeaturing".into()) }
    });
    same("a block's side drafted", &block(p(0.0, 0.0, 0.0), p(10.0, 7.0, 6.0)), true, |s, at| {
        let up = Dir::from_vec(at.vec(Vec3::new(0.0, 0.0, 1.0))).unwrap();
        let mut op = DraftAngle::new(s);
        op.add(&face_at(s, at.pnt(front))?, up, 0.07, Pln::from_pnt_dir(at.pnt(p(0.0, 0.0, 0.0)), up), false);
        op.build();
        op.shape().map_err(why)
    });
}

#[test]
fn lofts_and_pipes() {
    let section = profile().into_shape();
    for ruled in [true, false] {
        same(&format!("loft, ruled {ruled}"), &section, true, |s, at| {
            let mut op = ThruSections::new(true, ruled, 1e-6);
            // one wire three times: the sections share a body
            for v in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 9.0), Vec3::new(0.0, 0.0, 17.0)] {
                let mut t = Trsf::new();
                t.set_translation(&at.vec(v));
                op.add_wire(&Wire::from_shape_unchecked(s.moved(&Location::new(&t))));
            }
            op.build().map_err(why)?;
            Ok(op.shape().clone())
        });
    }
    let wire = |c: Circle, to: f64| {
        let e = MakeEdge::curve_params(&Arc::new(Curve::Circle(c)), 0.0, to).unwrap().edge().unwrap().clone();
        MakeWire::from_edges(&[e]).unwrap().wire().unwrap().clone().into_shape()
    };
    let bend = Ax2::new(p(0.0, 0.0, 0.0), Dir::DY.reversed(), Dir::DX.reversed()).unwrap();
    let path = wire(Circle::new(bend, 20.0).unwrap(), 1.2);
    let round = wire(Circle::new(Ax2::from_pnt_dir(p(-20.0, 0.0, 0.0), Dir::DZ), 3.0).unwrap(), 2.0 * PI);
    same("pipe", &path, true, |s, at| {
        let mut op = MakePipeShell::new(&Wire::from_shape_unchecked(s.clone()));
        op.add(&at.shape(&round), false, false).map_err(why)?;
        op.build().map_err(why)?;
        op.make_solid().map_err(why)?;
        Ok(op.shape().clone())
    });
}

#[test]
fn a_copy_without_placements() {
    let box_at_rest = block(p(0.0, 0.0, 0.0), p(10.0, 7.0, 6.0));
    assert!(Unplaced::new(&box_at_rest).unwrap().is_unchanged());
    for (n, part) in parts() {
        let placed = Place::moved().shape(&part);
        let copy = Unplaced::new(&placed).unwrap();
        for t in [ShapeEnum::Face, ShapeEnum::Edge, ShapeEnum::Vertex] {
            let mut subs = Explorer::find(copy.shape(), t);
            while subs.more() {
                assert!(subs.current().location().is_identity(), "{n}: a placed {t:?}");
                subs.next();
            }
        }
        let (a, b) = (measure(&placed), measure(copy.shape()));
        let text = format!("{n}: {a:?}, its copy {b:?}");
        assert!(a.valid && b.valid && (a.volume - b.volume).abs() < 1e-9 * a.volume, "{text}");
        assert!(a.centre.distance(&b.centre) < 1e-9, "{text}");
        // every edge has one copy, where it was: the top and the bottom edge are not taken for each other
        let mut all = IndexedMapOfShape::new();
        top_exp::map_shapes(&placed, ShapeEnum::Edge, &mut all);
        let mut copies = IndexedMapOfShape::new();
        for i in 1..=all.extent() {
            let e = all.find_key(i);
            let c = copy.copy_of(e).unwrap();
            copies.add(&c);
            let at = |e: &Shape| {
                let (c, f, l) = bt::curve_transformed(&Edge::try_from(e.clone()).unwrap()).unwrap();
                c.map(|c| (c.value(f).unwrap(), c.value(0.5 * (f + l)).unwrap(), c.value(l).unwrap()))
            };
            if let (Some(a), Some(b)) = (at(e), at(&c)) {
                let off = a.0.distance(&b.0).max(a.1.distance(&b.1)).max(a.2.distance(&b.2));
                assert!(off < 1e-12, "{n}: an edge's copy is {off} away");
            }
        }
        assert_eq!(copies.extent(), all.extent(), "{n}");
    }
    let mut mirror = Trsf::new();
    mirror.set_mirror(&p(1.0, 2.0, 3.0));
    assert!(Unplaced::new(&box_at_rest.moved(&Location::new(&mirror))).is_err());
}
