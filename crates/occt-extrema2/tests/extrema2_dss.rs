//! BRepExtrema against goldens/extrema2_dss.json (oracle/extrema2_dss.cpp): BRepExtrema_DistShapeShape over the
//! task splits of 1, 3 and 16 pool threads (run single-threaded), BRepBndLib::Add on every sub-shape, and on
//! sub-shape pairs BRepExtrema_ExtPC / ExtPF / ExtCC / ExtCF / ExtFF and BRepExtrema_DistanceSS.
mod common;
use common::*;
use occt_bnd::BndBox;
use occt_extrema2::brep_extrema::{DistShapeShape, DistanceSS, ExtCC, ExtCF, ExtFF, ExtPC, ExtPF, SolutionElem, SupportType};
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_gp::{precision, Pnt};
use occt_geom::SurfaceType;
use occt_topo::{Edge, Explorer, Face, IndexedMapOfShape, Shape, ShapeEnum, Vertex};

const TYPES: [ShapeEnum; 3] = [ShapeEnum::Vertex, ShapeEnum::Edge, ShapeEnum::Face];
const FLAGS: [ExtFlag; 3] = [ExtFlag::Min, ExtFlag::Max, ExtFlag::MinMax];
const ALGOS: [ExtAlgo; 2] = [ExtAlgo::Grad, ExtAlgo::Tree];

fn b(x: bool) -> f64 {
    if x {
        1.0
    } else {
        0.0
    }
}
fn p3(o: &mut Vec<f64>, p: Pnt) {
    o.extend([p.x(), p.y(), p.z()]);
}

struct Maps([IndexedMapOfShape; 3]);
impl Maps {
    fn new(s: &Shape) -> Maps {
        let mut m = [IndexedMapOfShape::new(), IndexedMapOfShape::new(), IndexedMapOfShape::new()];
        for t in 0..3 {
            occt_topo::top_exp::map_shapes(s, TYPES[t], &mut m[t]);
        }
        Maps(m)
    }
}
fn tcode(t: ShapeEnum) -> usize {
    match t {
        ShapeEnum::Vertex => 0,
        ShapeEnum::Edge => 1,
        _ => 2,
    }
}
fn side_index(mine: &Maps, other: &Maps, s: &Shape) -> f64 {
    let t = tcode(s.shape_type());
    let i = mine.0[t].find_index(s);
    if i != 0 {
        return i as f64;
    }
    match other.0[t].find_index(s) {
        0 => 0.0,
        j => -(j as f64),
    }
}
fn kind(k: SupportType) -> f64 {
    k as i32 as f64
}
fn put_sol(o: &mut Vec<f64>, e: &SolutionElem, mine: &Maps, other: &Maps) {
    o.extend([kind(e.support_kind()), side_index(mine, other, e.support()), e.dist()]);
    p3(o, e.point());
    match e.support_kind() {
        SupportType::IsOnEdge => o.push(e.edge_parameter()),
        SupportType::IsInFace => {
            let (u, v) = e.face_parameter();
            o.extend([u, v]);
        }
        SupportType::IsVertex => {}
    }
}
fn put_box(o: &mut Vec<f64>, b: &BndBox) {
    if b.is_void() {
        o.push(1.0);
        return;
    }
    let (x0, y0, z0, x1, y1, z1) = b.get().unwrap();
    o.extend([0.0, x0, y0, z0, x1, y1, z1, b.get_gap()]);
}
fn first_vertex(s: &Shape) -> Option<Pnt> {
    let ex = Explorer::find(s, ShapeEnum::Vertex);
    if !ex.more() {
        return None;
    }
    Some(occt_topo::brep::tool::pnt(&Vertex::from_shape_unchecked(ex.current().clone())))
}

#[derive(Default)]
struct Kinds(std::collections::BTreeMap<String, (u64, u64)>);
impl Kinds {
    fn add(&mut self, k: &str, skipped: bool) {
        let e = self.0.entry(k.to_string()).or_default();
        if skipped {
            e.1 += 1;
        } else {
            e.0 += 1;
        }
    }
}

#[test]
fn extrema2_dss() {
    let mut tl = Tally::default();
    let mut kinds = Kinds::default();
    let mut inside_compounds = 0;
    let mut agree_sets = (0u64, 0u64);
    let only = std::env::var("E2_ONLY").ok().map(|s| s.parse::<usize>().unwrap());
    let mut skipped_names = std::collections::BTreeMap::<String, u64>::new();
    for (ci, c) in golden("extrema2_dss").iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        let name = c["name"].as_str().unwrap();
        let s1 = occt_topo::brep_tools::read(c["brep1"].as_str().unwrap()).unwrap().shape;
        let s2 = occt_topo::brep_tools::read(c["brep2"].as_str().unwrap()).unwrap().shape;
        let (m1, m2) = (Maps::new(&s1), Maps::new(&s2));
        // Boxes in the oracle's order, kept for DistanceSS.
        let mut boxes: [[Vec<BndBox>; 3]; 2] = Default::default();
        for (side, side_boxes) in boxes.iter_mut().enumerate() {
            let m = if side == 0 { &m1 } else { &m2 };
            for (t, type_boxes) in side_boxes.iter_mut().enumerate() {
                for i in 1..=m.0[t].extent() {
                    let mut bx = BndBox::new();
                    let _ = occt_extrema2::brep_bnd::add(m.0[t].find_key(i), &mut bx);
                    type_boxes.push(bx);
                }
            }
        }
        for (ri, g) in c["recs"].as_array().unwrap().iter().enumerate() {
            let k = g["k"].as_str().unwrap();
            let id = ints(&g["i"]);
            let what = format!("case {ci} {name} rec {ri} {k} {id:?}");
            let mut r = Rec::default();
            match k {
                "dss" => {
                    let (nt, fl, al, defl) = (id[0] as usize, id[1] as usize, id[2] as usize, id[3] != 0);
                    let mut d: Option<DistShapeShape> = None;
                    r.q(|o| {
                        let x = if defl {
                            DistShapeShape::with_deflection(&s1, &s2, 1e-3, FLAGS[fl], ALGOS[al], nt)?
                        } else {
                            DistShapeShape::new(&s1, &s2, FLAGS[fl], ALGOS[al], nt)?
                        };
                        let dd = d.insert(x);
                        o.extend([b(dd.is_done()), b(dd.inner_solution()), dd.nb_solution() as f64]);
                        if !dd.is_done() {
                            return Ok(());
                        }
                        o.push(dd.value()?);
                        for i in 1..=dd.nb_solution() {
                            for side in 1..=2 {
                                let (mine, other) = if side == 1 { (&m1, &m2) } else { (&m2, &m1) };
                                let st = if side == 1 { dd.support_type_shape1(i)? } else { dd.support_type_shape2(i)? };
                                let sup = if side == 1 { dd.support_on_shape1(i)? } else { dd.support_on_shape2(i)? };
                                o.extend([kind(st), side_index(mine, other, &sup)]);
                                p3(o, if side == 1 { dd.point_on_shape1(i)? } else { dd.point_on_shape2(i)? });
                                match st {
                                    SupportType::IsOnEdge => {
                                        o.push(if side == 1 { dd.par_on_edge_s1(i)? } else { dd.par_on_edge_s2(i)? })
                                    }
                                    SupportType::IsInFace => {
                                        let (u, v) = if side == 1 { dd.par_on_face_s1(i)? } else { dd.par_on_face_s2(i)? };
                                        o.extend([u, v]);
                                    }
                                    SupportType::IsVertex => {}
                                }
                            }
                        }
                        Ok(())
                    });
                    if let Some(dd) = &d {
                        r.q(|o| {
                            o.push(dd.value()?);
                            Ok(())
                        });
                        r.q(|o| {
                            o.push(tcode(dd.support_on_shape1(1)?.shape_type()) as f64);
                            Ok(())
                        });
                        r.q(|o| {
                            o.push(dd.par_on_edge_s1(1)?);
                            Ok(())
                        });
                        r.q(|o| {
                            let (u, v) = dd.par_on_face_s2(1)?;
                            o.extend([u, v]);
                            Ok(())
                        });
                    }
                }
                "box" => {
                    let (side, t, i) = (id[0] as usize, id[1] as usize, id[2] as usize);
                    let m = if side == 0 { &m1 } else { &m2 };
                    r.q(|o| {
                        let mut bx = BndBox::new();
                        occt_extrema2::brep_bnd::add(m.0[t].find_key(i), &mut bx)?;
                        put_box(o, &bx);
                        Ok(())
                    });
                }
                _ => {
                    let (t1, i1, t2, i2, fl, al) =
                        (id[0] as usize, id[1] as usize, id[2] as usize, id[3] as usize, id[4] as usize, id[5] as usize);
                    let x1 = m1.0[t1].find_key(i1).clone();
                    let x2 = m2.0[t2].find_key(i2).clone();
                    let vtx = |s: &Shape| Vertex::from_shape_unchecked(s.clone());
                    let edg = |s: &Shape| Edge::from_shape_unchecked(s.clone());
                    let fac = |s: &Shape| Face::from_shape_unchecked(s.clone());
                    match k {
                        "pc" => r.q(|o| {
                            let e = ExtPC::new(&vtx(&x1), &edg(&x2))?;
                            o.push(b(e.is_done()));
                            if !e.is_done() {
                                return Ok(());
                            }
                            let n = e.nb_ext()?;
                            o.push(n as f64);
                            for i in 1..=n {
                                o.extend([e.square_distance(i)?, e.parameter(i)?]);
                                p3(o, e.point(i)?);
                            }
                            Ok(())
                        }),
                        "pf" => r.q(|o| {
                            let e = ExtPF::new(&vtx(&x1), &fac(&x2), FLAGS[fl], ALGOS[al])?;
                            o.extend([b(e.is_done()), e.nb_ext() as f64]);
                            for i in 1..=e.nb_ext() {
                                let (u, v) = e.parameter(i)?;
                                o.extend([e.square_distance(i)?, u, v]);
                                p3(o, e.point(i)?);
                            }
                            Ok(())
                        }),
                        "cc" => r.q(|o| {
                            let e = ExtCC::new(&edg(&x1), &edg(&x2))?;
                            o.push(b(e.is_done()));
                            if !e.is_done() {
                                return Ok(());
                            }
                            let n = e.nb_ext()?;
                            o.extend([b(e.is_parallel()?), n as f64]);
                            for i in 1..=n {
                                o.push(e.square_distance(i)?);
                            }
                            if e.is_parallel()? {
                                return Ok(());
                            }
                            for i in 1..=n {
                                o.push(e.parameter_on_e1(i)?);
                                p3(o, e.point_on_e1(i)?);
                                o.push(e.parameter_on_e2(i)?);
                                p3(o, e.point_on_e2(i)?);
                            }
                            Ok(())
                        }),
                        "cf" => r.q(|o| {
                            let e = ExtCF::new(&edg(&x1), &fac(&x2))?;
                            o.push(b(e.is_done()));
                            if !e.is_done() {
                                return Ok(());
                            }
                            o.extend([b(e.is_parallel()), e.nb_ext() as f64]);
                            for i in 1..=e.nb_ext() {
                                o.push(e.square_distance(i)?);
                            }
                            if e.is_parallel() {
                                return Ok(());
                            }
                            for i in 1..=e.nb_ext() {
                                let (u, v) = e.parameter_on_face(i)?;
                                o.push(e.parameter_on_edge(i)?);
                                p3(o, e.point_on_edge(i)?);
                                o.extend([u, v]);
                                p3(o, e.point_on_face(i)?);
                            }
                            Ok(())
                        }),
                        "ff" => r.q(|o| {
                            let e = ExtFF::new(&fac(&x1), &fac(&x2))?;
                            o.push(b(e.is_done()));
                            if !e.is_done() {
                                return Ok(());
                            }
                            o.extend([b(e.is_parallel()), e.nb_ext() as f64]);
                            for i in 1..=e.nb_ext() {
                                o.push(e.square_distance(i)?);
                            }
                            if e.is_parallel() {
                                return Ok(());
                            }
                            for i in 1..=e.nb_ext() {
                                let (u1, v1) = e.parameter_on_face1(i)?;
                                let (u2, v2) = e.parameter_on_face2(i)?;
                                o.extend([u1, v1]);
                                p3(o, e.point_on_face1(i)?);
                                o.extend([u2, v2]);
                                p3(o, e.point_on_face2(i)?);
                            }
                            Ok(())
                        }),
                        "ss" => {
                            let dc = id[6];
                            let mut dref = 1e30;
                            if dc == 1 {
                                if let (Some(a), Some(bb)) = (first_vertex(&x1), first_vertex(&x2)) {
                                    dref = a.distance(&bb);
                                }
                            }
                            if dc == 2 {
                                dref = 0.0;
                            }
                            let (b1, b2) = (&boxes[0][t1][i1 - 1], &boxes[1][t2][i2 - 1]);
                            r.q(|o| {
                                let d = DistanceSS::new(&x1, &x2, b1, b2, dref, precision::confusion(), FLAGS[fl], ALGOS[al])?;
                                let (q1, q2) = (d.seq1_value(), d.seq2_value());
                                o.extend([b(d.is_done()), d.dist_value(), q1.len() as f64, q2.len() as f64]);
                                for e in q1 {
                                    put_sol(o, e, &m1, &m2);
                                }
                                for e in q2 {
                                    put_sol(o, e, &m2, &m1);
                                }
                                Ok(())
                            });
                        }
                        _ => panic!("unknown record {k}"),
                    }
                }
            }
            kinds.add(k, r.ni);
            if r.ni {
                *skipped_names.entry(format!("{k} {name}")).or_default() += 1;
                continue;
            }
            if k == "dss" {
                // Solution sets: the same count and the same supports, in the same order.
                let gv = fs(&g["v"]);
                agree_sets.0 += 1;
                if r.v.len() >= 3 && gv.len() >= 3 && r.v[..3] == gv[..3] && r.x == ints(&g["x"]) {
                    agree_sets.1 += 1;
                }
            }
            if k == "box" {
                let (side, t, i) = (id[0] as usize, id[1] as usize, id[2] as usize);
                let m = if side == 0 { &m1 } else { &m2 };
                let sh = m.0[t].find_key(i);
                // Two boxes of surfaces of revolution (cases 199 and 226) are 0.14 and 0.07 too small in OCCT 8.0.2 and
                // here alike: what equals OCCT is left to the comparison below.
                let same = r.v == fs(&g["v"]);
                if let Some((lo, hi)) = freeform_extent(sh).filter(|_| r.x.is_empty() && !same) {
                    // OCCT #1799: OCCT 8.0.2 boxes these surfaces from sample points or from all their poles, so its box
                    // may cut the surface off or be several times too large. The port's must hold the surface and stay
                    // close to it.
                    let (min, max) = (&r.v[1..4], &r.v[4..7]);
                    for q in 0..3 {
                        assert!(min[q] <= lo[q] && hi[q] <= max[q], "{what}: {lo:?} {hi:?} outside {min:?} {max:?}");
                    }
                    let size = |a: &[f64], b: &[f64]| (0..3).map(|q| b[q] - a[q]).sum::<f64>();
                    let (box_size, true_size) = (size(min, max), size(&lo, &hi));
                    let as_occt = r.v.iter().zip(fs(&g["v"])).all(|(p, o)| (p - o).abs() <= 1e-9 * (1. + o.abs()));
                    assert!(
                        as_occt || box_size <= 1.3 * true_size + 1e-6,
                        "{what}: box of size {box_size} for a surface of {true_size}"
                    );
                    continue;
                }
            }
            if k == "dss" && r.v.get(1) == Some(&1.0) && fs(&g["v"]).get(1) == Some(&0.0) {
                // Inside a solid of a compound counts as inside, where OCCT measures to the compound's skin.
                assert!([&s1, &s2].iter().any(|s| s.shape_type() == ShapeEnum::Compound), "{what}");
                assert_eq!(r.v[3], 0.0, "{what}");
                inside_compounds += 1;
                continue;
            }
            tl.check(&r, &what, g);
        }
    }
    for (k, (n, s)) in &kinds.0 {
        eprintln!("  {k:4}: {n} records compared, {s} skipped (not ported)");
    }
    for (k, n) in &skipped_names {
        eprintln!("  skipped {k}: {n}");
    }
    eprintln!("  DistShapeShape: done/inner/count equal in {} of {} runs", agree_sets.1, agree_sets.0);
    if only.is_none() {
        assert_eq!(inside_compounds, 3);
    }
    tl.finish("extrema2_dss");
}

/// The extent of a face on a Bezier, B-spline, swept or offset surface, from samples over its parameter range; None for other shapes.
fn freeform_extent(sh: &Shape) -> Option<([f64; 3], [f64; 3])> {
    const N: i32 = 100;
    if sh.shape_type() != ShapeEnum::Face {
        return None;
    }
    let a = occt_brepadaptor::BRepAdaptorSurface::new(&Face::from_shape_unchecked(sh.clone()), true).ok()?;
    if !matches!(
        a.get_type(),
        SurfaceType::BezierSurface
            | SurfaceType::BSplineSurface
            | SurfaceType::SurfaceOfRevolution
            | SurfaceType::SurfaceOfExtrusion
            | SurfaceType::OffsetSurface
    ) {
        return None;
    }
    let at = |first: f64, last: f64, i: i32| first + (last - first) * f64::from(i) / f64::from(N);
    let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
    for i in 0..=N {
        for j in 0..=N {
            let u = at(a.first_u_parameter(), a.last_u_parameter(), i);
            let p = a.d0(u, at(a.first_v_parameter(), a.last_v_parameter(), j)).ok()?;
            for (q, c) in [p.x(), p.y(), p.z()].into_iter().enumerate() {
                lo[q] = lo[q].min(c);
                hi[q] = hi[q].max(c);
            }
        }
    }
    Some((lo, hi))
}
