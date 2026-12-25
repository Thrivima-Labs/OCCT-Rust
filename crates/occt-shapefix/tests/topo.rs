//! Differential tests for ShapeFix topology against `goldens/shapefix_topo.json`.

use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_shapeanalysis::shape_extend::{CompositeSurface, Status};
use occt_shapefix::{
    ShapeFixComposeShell, ShapeFixFace, ShapeFixFixSmallSolid, ShapeFixFreeBounds, ShapeFixShape,
    ShapeFixShell, ShapeFixSolid, ShapeFixSplitCommonVertex, ShapeFixWire,
};
use occt_testkit::golden;
use occt_topo::brep::tool as bt;
use occt_topo::brep_tools;
use occt_topo::top_exp::Explorer;
use occt_topo::{Face, Location, Shape, ShapeEnum, Shell, Wire};

fn count_sub(s: &Shape, ty: ShapeEnum) -> i64 {
    let mut n = 0;
    let mut e = Explorer::find(s, ty);
    while e.more() {
        n += 1;
        e.next();
    }
    n
}

#[test]
fn shapefix_topo_suite() {
    let mut seen = 0;
    for c in golden("shapefix_topo") {
        let op = c["op"].as_str().unwrap();
        match op {
            "wire_reorder" => {
                let w = Wire::try_from(brep_tools::read(c["wire"].as_str().unwrap()).unwrap().shape)
                    .unwrap();
                let f = Face::try_from(brep_tools::read(c["face"].as_str().unwrap()).unwrap().shape)
                    .unwrap();
                let mut sfw = ShapeFixWire::from_wire_face(&w, &f, 1e-4);
                let reord = sfw.fix_reorder(false);
                let conn = sfw.fix_connected(-1.0);
                assert_eq!(reord, c["reord"].as_i64().unwrap() != 0, "wire_reorder reord");
                assert_eq!(conn, c["conn"].as_i64().unwrap() != 0, "wire_reorder conn");
                assert_eq!(sfw.nb_edges() as i64, c["nb_edges"].as_i64().unwrap());
                assert_eq!(
                    sfw.status_reorder(Status::Done),
                    c["st_reord_done"].as_i64().unwrap() != 0
                );
                seen += 1;
            }
            "face_orient" => {
                let f = Face::try_from(brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape)
                    .unwrap();
                let mut sff = ShapeFixFace::from_face(&f);
                let fixed = sff.fix_orientation();
                assert_eq!(fixed, c["fixed"].as_i64().unwrap() != 0, "face_orient fixed");
                assert_eq!(
                    count_sub(sff.face().as_shape(), ShapeEnum::Wire),
                    c["nb_wires"].as_i64().unwrap()
                );
                seen += 1;
            }
            "face_natural_bound" => {
                let f = Face::try_from(brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape)
                    .unwrap();
                let mut sff = ShapeFixFace::from_face(&f);
                sff.set_fix_add_natural_bound_mode(1);
                let added = sff.fix_add_natural_bound();
                assert_eq!(added, c["added"].as_i64().unwrap() != 0, "natural bound added");
                assert_eq!(
                    count_sub(sff.face().as_shape(), ShapeEnum::Wire),
                    c["nb_wires"].as_i64().unwrap()
                );
                seen += 1;
            }
            "shell_orient" => {
                let sh = Shell::try_from(
                    brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape,
                )
                .unwrap();
                let mut sfsh = ShapeFixShell::from_shell(&sh);
                let fixed = sfsh.fix_face_orientation(&sh, true, false);
                assert_eq!(fixed, c["fixed"].as_i64().unwrap() != 0, "shell_orient fixed");
                assert_eq!(sfsh.nb_shells() as i64, c["nb_shells"].as_i64().unwrap());
                assert_eq!(
                    count_sub(&sfsh.shape(), ShapeEnum::Face),
                    c["nb_faces"].as_i64().unwrap()
                );
                seen += 1;
            }
            "solid_from_shell" => {
                let sh = Shell::try_from(
                    brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape,
                )
                .unwrap();
                let mut sfsol = ShapeFixSolid::new();
                let sol = sfsol.solid_from_shell(&sh);
                let ex = Explorer::find(sol.as_shape(), ShapeEnum::Shell);
                let ori = if ex.more() {
                    ex.current().orientation() as i64
                } else {
                    -1
                };
                assert_eq!(ori, c["ori"].as_i64().unwrap(), "solid_from_shell ori");
                assert_eq!(
                    count_sub(sol.as_shape(), ShapeEnum::Shell),
                    c["nb_shells"].as_i64().unwrap()
                );
                seen += 1;
            }
            "fix_small_solid" => {
                let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
                let mode = c["mode"].as_i64().unwrap() as i32;
                let mut fss = ShapeFixFixSmallSolid::new();
                fss.set_fix_mode(mode);
                fss.set_volume_threshold(0.05);
                fss.set_width_factor_threshold(0.2);
                let mut ctx = ShapeBuildReShape::new();
                let res = fss.remove(&s, &mut ctx);
                assert_eq!(
                    count_sub(&res, ShapeEnum::Solid),
                    c["nb_solids"].as_i64().unwrap(),
                    "fix_small_solid mode={mode}"
                );
                seen += 1;
            }
            "shape_fix" => {
                let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
                let mut sfs = ShapeFixShape::from_shape(&s);
                sfs.set_precision(1e-5);
                sfs.perform();
                let r = sfs.shape();
                assert_eq!(count_sub(r, ShapeEnum::Solid), c["n_solids"].as_i64().unwrap());
                assert_eq!(count_sub(r, ShapeEnum::Shell), c["n_shells"].as_i64().unwrap());
                assert_eq!(count_sub(r, ShapeEnum::Face), c["n_faces"].as_i64().unwrap());
                assert_eq!(count_sub(r, ShapeEnum::Edge), c["n_edges"].as_i64().unwrap());
                assert_eq!(count_sub(r, ShapeEnum::Vertex), c["n_verts"].as_i64().unwrap());
                seen += 1;
            }
            "free_bounds" => {
                let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
                let fb = ShapeFixFreeBounds::from_shape_shared(&s, 1e-4, false, false).unwrap();
                assert_eq!(
                    count_sub(fb.get_closed_wires().as_shape(), ShapeEnum::Wire),
                    c["n_closed"].as_i64().unwrap()
                );
                assert_eq!(
                    count_sub(fb.get_open_wires().as_shape(), ShapeEnum::Wire),
                    c["n_open"].as_i64().unwrap()
                );
                seen += 1;
            }
            "split_common_vertex" => {
                let s = brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape;
                let before_v = count_sub(&s, ShapeEnum::Vertex);
                assert_eq!(before_v, c["before_v"].as_i64().unwrap());
                let mut scv = ShapeFixSplitCommonVertex::new();
                scv.init(&s);
                scv.perform();
                assert_eq!(
                    count_sub(scv.shape(), ShapeEnum::Vertex),
                    c["after_v"].as_i64().unwrap()
                );
                seen += 1;
            }
            "compose_shell" => {
                let f = Face::try_from(brep_tools::read(c["brep"].as_str().unwrap()).unwrap().shape)
                    .unwrap();
                let (Some(surf), _) = bt::surface(&f) else {
                    panic!("missing surface");
                };
                let (cs, _) = CompositeSurface::from_grid(
                    vec![vec![surf]],
                    occt_shapeanalysis::shape_extend::Parametrisation::Natural,
                );
                let mut cs_fix = ShapeFixComposeShell::new();
                cs_fix.init(cs, Location::default(), &f, 1e-4);
                let ok = cs_fix.perform();
                assert_eq!(ok, c["ok"].as_i64().unwrap() != 0);
                assert_eq!(
                    count_sub(cs_fix.result(), ShapeEnum::Face),
                    c["n_faces"].as_i64().unwrap()
                );
                seen += 1;
            }
            other => panic!("unexpected op: {other}"),
        }
    }
    assert_eq!(seen, 15, "expected 15 topo cases, got {seen}");
    println!("shapefix_topo: {seen}/15 cases exact match");
}

/// A patch of a torus round its outer equator, where v starts over: each edge gets its pcurve by itself, one of them a
/// period away from the others, and `fix_shifted` brings it back. Every edge once forward and once reversed: the range
/// on the surface stays in order either way.
#[test]
fn a_wire_across_the_seam_of_a_torus_is_joined() {
    use occt_brepbuilder::{MakeEdge, MakeVertex, MakeWire};
    use occt_geom::geom2d::GeomCurve2d;
    use occt_geom::{Circle, Curve, GeomSurface, Surface, ToroidalSurface};
    use occt_gp::{Ax2, Ax3, Dir, Pnt};
    use occt_shapefix::ShapeFixEdge;
    use occt_topo::{Builder, Orientation};
    use std::f64::consts::PI;
    use std::sync::Arc;

    let dir = |x: f64, y: f64, z: f64| Dir::new(x, y, z).unwrap();
    let origin = Pnt::new(0.0, 0.0, 0.0);
    let ax = Ax3::new(origin, dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0)).unwrap();
    let torus = Arc::new(Surface::Torus(ToroidalSurface::new(ax, 10.0, 2.0).unwrap()));
    let (u0, u1, v) = (2.0f64, 3.0f64, 0.5f64);
    let at = |u: f64, v: f64| MakeVertex::new(&torus.d0(u, v).unwrap());
    let corner = [at(u0, -v), at(u1, -v), at(u1, v), at(u0, v)];
    // the arcs along u at v = -0.5 and 0.5, and the meridians between them
    let parallel = |v: f64| {
        let c = Pnt::new(0.0, 0.0, 2.0 * v.sin());
        let a = Ax2::new(c, dir(0.0, 0.0, 1.0), dir(1.0, 0.0, 0.0)).unwrap();
        Arc::new(Curve::Circle(Circle::new(a, 10.0 + 2.0 * v.cos()).unwrap()))
    };
    let meridian = |u: f64| {
        let c = Pnt::new(10.0 * u.cos(), 10.0 * u.sin(), 0.0);
        let a = Ax2::new(c, dir(u.sin(), -u.cos(), 0.0), dir(u.cos(), u.sin(), 0.0)).unwrap();
        Arc::new(Curve::Circle(Circle::new(a, 2.0).unwrap()))
    };
    let edge = |c: &Arc<Curve>, a: usize, b: usize| {
        MakeEdge::curve_vertices(c, &corner[a], &corner[b]).unwrap().edge().unwrap().clone()
    };
    for reversed in [false, true] {
        let mut edges =
            [edge(&parallel(-v), 0, 1), edge(&meridian(u1), 1, 2), edge(&parallel(v), 3, 2), edge(&meridian(u0), 0, 3)];
        edges[2].reverse();
        edges[3].reverse();
        if reversed {
            edges.reverse();
            edges.iter_mut().for_each(|e| e.reverse());
        }
        let wire = MakeWire::from_edges(&edges).unwrap().wire().unwrap().clone();
        let face = Builder.make_face(Some(torus.clone()), 1e-7);
        Builder.add(face.as_shape(), wire.as_shape()).unwrap();
        let gaps = |w: &Wire| {
            let sae = occt_shapeanalysis::shape_analysis::ShapeAnalysisEdge::new();
            let mut ends = Vec::new();
            let mut e = Explorer::find(w.as_shape(), ShapeEnum::Edge);
            while e.more() {
                let ed = occt_topo::Edge::try_from(e.current().clone()).unwrap();
                let (c, a, b) = sae.pcurve_face(&ed, &face, true);
                assert_eq!(a > b, ed.orientation() == Orientation::Reversed, "the range on the surface is in order");
                let c = c.unwrap();
                ends.push((c.value(a).unwrap(), c.value(b).unwrap()));
                e.next();
            }
            // (each end against the nearest start of another edge)
            let far = |i: usize| {
                (0..ends.len()).filter(|&j| j != i).map(|j| ends[i].1.distance(&ends[j].0)).fold(f64::MAX, f64::min)
            };
            (0..ends.len()).map(far).fold(0.0, f64::max)
        };
        let mut sfe = ShapeFixEdge::new();
        for e in &edges {
            sfe.fix_add_pcurve_face(e, &face, false, 1e-7);
        }
        assert!(gaps(&wire) > 2.0 * PI - 1.1, "the case has lost its point: the pcurves already meet");
        let mut sfw = ShapeFixWire::from_wire_face(&wire, &face, 1e-7);
        sfw.fix_reorder(false);
        assert!(sfw.fix_shifted());
        assert!(gaps(&wire) < 1e-6, "{}", gaps(&wire));
    }
}
