//! Port of OCCT 8.0.2 `BRepFill.cxx` (`BRepFill::{Face, Shell, Axe, ComputeACR, InsertACR, SearchOrigin}`).
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepadaptor::brep::BRepAdaptorCurve;
use occt_brepbuilder::make_edge::MakeEdge;
use occt_brepbuilder::make_wire::MakeWire;
use occt_brepbuilder2::brep_lib::same_parameter::same_parameter_shape;
use occt_brepbuilder2::find_surface::{make_face_wire, FindSurface};
use occt_brepbuilder2::gcpnts::abscissa::AbscissaPoint;
use occt_extrema2::brep_extrema::{DistShapeShape, ExtPC, SupportType};
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{GeomCurve, GeomSurface, HSurface, Surface};
use occt_geomfill::profiler::GeomFillGenerator;
use occt_gp::precision::{confusion, infinite, p_confusion};
use occt_gp::{Ax3, Dir, Dir2d, Pnt, Pnt2d, Vec3, XYZ};
use occt_topo::brep::tool;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::top_loc::Location;
use occt_topo::top_tools::IndexedDataMapOfShapeListOfShape;
use occt_topo::topods::{Builder, Edge, Face, Shape, Shell, Vertex, Wire};

use crate::helpers::{
    curve_copy_trimmed, curve_reverse_inplace, curve_transform_inplace, wire_edges,
    wire_edges_and_vertices, GcBRepCurve,
};
use crate::{Error, Result};

fn make_wire_from_edges(edges: &[Edge], rangdeb: usize, forward: bool) -> Result<Wire> {
    let bw = Builder;
    let newwire = bw.make_wire();
    let nb_edges = edges.len();
    if forward {
        for rang in rangdeb..nb_edges {
            bw.add(newwire.as_shape(), edges[rang].as_shape())?;
        }
        for rang in 0..rangdeb {
            bw.add(newwire.as_shape(), edges[rang].as_shape())?;
        }
    } else {
        for rang in (0..=rangdeb).rev() {
            bw.add(newwire.as_shape(), edges[rang].reversed().as_shape())?;
        }
        for rang in (rangdeb + 1..nb_edges).rev() {
            bw.add(newwire.as_shape(), edges[rang].reversed().as_shape())?;
        }
    }
    let newwire = newwire.oriented(Orientation::Forward);
    newwire.set_closed(true);
    Ok(newwire)
}

fn cut_edge(current_edge: &Edge, param: f64, v_ref: &Vertex) -> Result<(Edge, Edge)> {
    let b = Builder;
    let (c_opt, first, last) = tool::curve_transformed(current_edge)?;
    let c = c_opt.ok_or(Error::NullObject("BRepFill CutEdge: null curve"))?;
    let p = c.value(param)?;
    let vi = b.make_vertex(&p, confusion());
    let (vf, vl) = top_exp::vertices(current_edge, false);
    if v_ref.is_same(&vf) {
        let e1 = MakeEdge::curve_vertices_params(&c, &vf, &vi, first, param)?;
        let e2 = MakeEdge::curve_vertices_params(&c, &vi, &vl, param, last)?;
        Ok((e1.edge()?.clone(), e2.edge()?.clone()))
    } else {
        let e2 = MakeEdge::curve_vertices_params(&c, &vf, &vi, first, param)?;
        let e1 = MakeEdge::curve_vertices_params(&c, &vi, &vl, param, last)?;
        Ok((e1.edge()?.clone(), e2.edge()?.clone()))
    }
}

fn trim_edge(
    current_edge: &Edge,
    cut_values: &[f64],
    t0: f64,
    t1: f64,
    seq_order: bool,
) -> Result<Vec<Edge>> {
    let mut s = Vec::new();
    let ndec = cut_values.len();
    let (c_opt, first, last) = tool::curve_transformed(current_edge)?;
    let c = c_opt.ok_or(Error::NullObject("BRepFill TrimEdge: null curve"))?;
    let (vf, vl) = top_exp::vertices(current_edge, false);
    let current_orient = current_edge.orientation();
    let vbid = Vertex::default();

    if seq_order {
        let mut m0 = first;
        let mut v0 = vf;
        for (j, &cv) in cut_values.iter().enumerate() {
            let m1 = (cv - t0) * (last - first) / (t1 - t0) + first;
            let cut_e = MakeEdge::curve_vertices_params(&c, &v0, &vbid, m0, m1)?
                .edge()?
                .oriented(current_orient);
            s.push(cut_e.clone());
            m0 = m1;
            v0 = top_exp::last_vertex(&cut_e, false);
            if j + 1 == ndec {
                let last_e = MakeEdge::curve_vertices_params(&c, &v0, &vl, m0, last)?
                    .edge()?
                    .oriented(current_orient);
                s.push(last_e);
            }
        }
    } else {
        let mut m1 = last;
        let mut v1 = vl;
        for (idx, &cv) in cut_values.iter().rev().enumerate() {
            let m0 = (cv - t0) * (last - first) / (t1 - t0) + first;
            let cut_e = MakeEdge::curve_vertices_params(&c, &vbid, &v1, m0, m1)?
                .edge()?
                .oriented(current_orient);
            s.push(cut_e.clone());
            m1 = m0;
            v1 = top_exp::first_vertex(&cut_e, false);
            if idx + 1 == ndec {
                let last_e = MakeEdge::curve_vertices_params(&c, &vf, &v1, first, m1)?
                    .edge()?
                    .oriented(current_orient);
                s.push(last_e);
            }
        }
    }
    Ok(s)
}

/// Port of `BRepFill::Face(Edge1, Edge2)`.
pub fn face(edge1: &Edge, edge2: &Edge) -> Result<Face> {
    let b = Builder;
    let (c1_opt, mut l1, f1, l1_par) = tool::curve(edge1);
    let (c2_opt, mut l2, f2, l2_par) = tool::curve(edge2);
    let c1_raw = c1_opt.ok_or(Error::NullObject("BRepFill::Face: null curve on edge1"))?;
    let c2_raw = c2_opt.ok_or(Error::NullObject("BRepFill::Face: null curve on edge2"))?;

    let mut common_loc = Location::default();
    let same_loc = if l1 == l2 {
        common_loc = l1;
        l1 = Location::default();
        l2 = Location::default();
        true
    } else {
        false
    };

    let mut c1 = curve_copy_trimmed(&c1_raw, f1, l1_par)?;
    if !same_loc && !l1.is_identity() {
        curve_transform_inplace(&mut c1, l1.transformation())?;
    }
    let (v1f, v1l) = if edge1.orientation() == Orientation::Reversed {
        let (vl, vf) = top_exp::vertices(edge1, false);
        curve_reverse_inplace(&mut c1);
        (vf, vl)
    } else {
        top_exp::vertices(edge1, false)
    };

    let mut c2 = curve_copy_trimmed(&c2_raw, f2, l2_par)?;
    if !same_loc && !l2.is_identity() {
        curve_transform_inplace(&mut c2, l2.transformation())?;
    }
    let (v2f, v2l) = if edge2.orientation() == Orientation::Reversed {
        let (vl, vf) = top_exp::vertices(edge2, false);
        curve_reverse_inplace(&mut c2);
        (vf, vl)
    } else {
        top_exp::vertices(edge2, false)
    };

    let closed = v1f.is_same(&v1l) && v2f.is_same(&v2l);

    let mut generator = GeomFillGenerator::new();
    generator.add_curve(&c1)?;
    generator.add_curve(&c2)?;
    generator.perform(p_confusion())?;

    let bs = generator
        .into_surface()
        .ok_or(Error::Failure("BRepFill::Face: generator failed"))?;
    let surf: HSurface = Arc::new(Surface::BSpline(bs));
    let mut f = b.make_face(Some(Arc::clone(&surf)), confusion());

    let (sf1, sl1, sf2, sl2) = surf.bounds();

    let iso3 = surf.u_iso(sf1)?;
    let tol3 = tool::tolerance_vertex(&v1f).max(tool::tolerance_vertex(&v2f));
    let mut edge3 = if iso3.value(sf2)?.distance(&iso3.value(sl2)?) > tol3 {
        b.make_edge(Some(Arc::new(iso3)), confusion())
    } else {
        let e = b.make_edge_empty();
        b.degenerated(&e, true)?;
        e
    };
    b.add(edge3.as_shape(), v1f.oriented(Orientation::Forward).as_shape())?;
    b.add(edge3.as_shape(), v2f.oriented(Orientation::Reversed).as_shape())?;
    b.range(&edge3, sf2, sl2, false)?;

    let edge4 = if closed {
        edge3.clone()
    } else {
        let iso4 = surf.u_iso(sl1)?;
        let tol4 = tool::tolerance_vertex(&v1l).max(tool::tolerance_vertex(&v2l));
        let e4 = if iso4.value(sl2)?.distance(&iso4.value(sf2)?) > tol4 {
            b.make_edge(Some(Arc::new(iso4)), confusion())
        } else {
            let e = b.make_edge_empty();
            b.degenerated(&e, true)?;
            e
        };
        b.add(e4.as_shape(), v1l.oriented(Orientation::Forward).as_shape())?;
        b.add(e4.as_shape(), v2l.oriented(Orientation::Reversed).as_shape())?;
        b.range(&e4, sf2, sl2, false)?;
        e4
    };

    let w = b.make_wire();
    edge3 = edge3.reversed();
    b.add(w.as_shape(), edge1.as_shape())?;
    b.add(w.as_shape(), edge4.as_shape())?;
    b.add(w.as_shape(), edge2.reversed().as_shape())?;
    b.add(w.as_shape(), edge3.as_shape())?;
    w.set_closed(true);

    b.add(f.as_shape(), w.as_shape())?;

    let t = confusion();
    let dx = Dir2d::new(1.0, 0.0)?;
    let dnx = Dir2d::new(-1.0, 0.0)?;
    let dy = Dir2d::new(0.0, 1.0)?;

    if edge1.orientation() == Orientation::Reversed {
        let pc: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, sf2), dnx)));
        b.update_edge_pcurve_face(edge1, Some(pc), &f, t)?;
        b.range_face(edge1, &f, -sl1, -sf1)?;
    } else {
        let pc: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, sf2), dx)));
        b.update_edge_pcurve_face(edge1, Some(pc), &f, t)?;
        b.range_face(edge1, &f, sf1, sl1)?;
    }

    if edge2.orientation() == Orientation::Reversed {
        let pc: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, sl2), dnx)));
        b.update_edge_pcurve_face(edge2, Some(pc), &f, t)?;
        b.range_face(edge2, &f, -sl1, -sf1)?;
    } else {
        let pc: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, sl2), dx)));
        b.update_edge_pcurve_face(edge2, Some(pc), &f, t)?;
        b.range_face(edge2, &f, sf1, sl1)?;
    }

    if closed {
        let pc1: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(sl1, 0.0), dy)));
        let pc2: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(sf1, 0.0), dy)));
        b.update_edge_pcurves_face(&edge3, Some(pc1), Some(pc2), &f, t)?;
    } else {
        let pc3: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(sf1, 0.0), dy)));
        let pc4: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(sl1, 0.0), dy)));
        b.update_edge_pcurve_face(&edge3, Some(pc3), &f, t)?;
        b.update_edge_pcurve_face(&edge4, Some(pc4), &f, t)?;
    }

    for e in [edge1, edge2, &edge3, &edge4] {
        b.same_parameter(e, false)?;
        b.same_range(e, false)?;
    }

    same_parameter_shape(f.as_shape(), 1.0e-5, false)?;
    if same_loc {
        f = f.moved(&common_loc);
    }
    Ok(f)
}

/// Port of `BRepFill::Shell(Wire1, Wire2)`.
pub fn shell(wire1: &Wire, wire2: &Wire) -> Result<Shell> {
    let b = Builder;
    let sh = b.make_shell();
    let closed = wire1.closed() && wire2.closed();
    let mut the_first = true;
    let mut couture = Edge::default();
    let mut edge4 = Edge::default();

    let mut ex1 = Explorer::new(wire1.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
    let mut ex2 = Explorer::new(wire2.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);

    let dx = Dir2d::new(1.0, 0.0)?;
    let dnx = Dir2d::new(-1.0, 0.0)?;
    let dy = Dir2d::new(0.0, 1.0)?;

    while ex1.more() && ex2.more() {
        let edge1 = occt_topo::topods::edge(ex1.current())?;
        let edge2 = occt_topo::topods::edge(ex2.current())?;
        let periodic = tool::is_closed(edge1.as_shape()) && tool::is_closed(edge2.as_shape());

        ex1.next();
        ex2.next();

        let (c1_opt, mut l1, f1, l1_par) = tool::curve(&edge1);
        let (c2_opt, mut l2, f2, l2_par) = tool::curve(&edge2);
        let c1_raw = c1_opt.ok_or(Error::NullObject("BRepFill::Shell: null curve on edge1"))?;
        let c2_raw = c2_opt.ok_or(Error::NullObject("BRepFill::Shell: null curve on edge2"))?;

        let mut common_loc = Location::default();
        let same_loc = if l1 == l2 {
            common_loc = l1;
            l1 = Location::default();
            l2 = Location::default();
            true
        } else {
            false
        };

        let mut c1 = curve_copy_trimmed(&c1_raw, f1, l1_par)?;
        if !same_loc && !l1.is_identity() {
            curve_transform_inplace(&mut c1, l1.transformation())?;
        }
        let (v1f, v1l) = if edge1.orientation() == Orientation::Reversed {
            let (vl, vf) = top_exp::vertices(&edge1, false);
            curve_reverse_inplace(&mut c1);
            (vf, vl)
        } else {
            top_exp::vertices(&edge1, false)
        };

        let mut c2 = curve_copy_trimmed(&c2_raw, f2, l2_par)?;
        if !same_loc && !l2.is_identity() {
            curve_transform_inplace(&mut c2, l2.transformation())?;
        }
        let (v2f, v2l) = if edge2.orientation() == Orientation::Reversed {
            let (vl, vf) = top_exp::vertices(&edge2, false);
            curve_reverse_inplace(&mut c2);
            (vf, vl)
        } else {
            top_exp::vertices(&edge2, false)
        };

        let mut generator = GeomFillGenerator::new();
        generator.add_curve(&c1)?;
        generator.add_curve(&c2)?;
        generator.perform(p_confusion())?;

        let bs = generator
            .into_surface()
            .ok_or(Error::Failure("BRepFill::Shell: generator failed"))?;
        let surf: HSurface = Arc::new(Surface::BSpline(bs));
        let mut f = b.make_face(Some(Arc::clone(&surf)), confusion());
        let (sf1, sl1, sf2, sl2) = surf.bounds();

        let edge3 = if the_first {
            let iso = surf.u_iso(sf1)?;
            let tol = tool::tolerance_vertex(&v1f).max(tool::tolerance_vertex(&v2f));
            let e3 = if iso.value(sf2)?.distance(&iso.value(sl2)?) > tol {
                b.make_edge(Some(Arc::new(iso)), confusion())
            } else {
                let e = b.make_edge_empty();
                b.degenerated(&e, true)?;
                e
            };
            b.add(e3.as_shape(), v1f.oriented(Orientation::Forward).as_shape())?;
            b.add(e3.as_shape(), v2f.oriented(Orientation::Reversed).as_shape())?;
            b.range(&e3, sf2, sl2, false)?;
            if closed {
                couture = e3.clone();
            }
            the_first = false;
            e3.reversed()
        } else {
            edge4.reversed()
        };

        edge4 = if closed && !ex1.more() && !ex2.more() {
            couture.clone()
        } else {
            let iso = surf.u_iso(sl1)?;
            let tol = tool::tolerance_vertex(&v1l).max(tool::tolerance_vertex(&v2l));
            let e4 = if iso.value(sl2)?.distance(&iso.value(sf2)?) > tol {
                b.make_edge(Some(Arc::new(iso)), confusion())
            } else {
                let e = b.make_edge_empty();
                b.degenerated(&e, true)?;
                e
            };
            b.add(e4.as_shape(), v1l.oriented(Orientation::Forward).as_shape())?;
            b.add(e4.as_shape(), v2l.oriented(Orientation::Reversed).as_shape())?;
            b.range(&e4, sf2, sl2, false)?;
            e4
        };

        let w = b.make_wire();
        b.add(w.as_shape(), edge1.as_shape())?;
        b.add(w.as_shape(), edge4.as_shape())?;
        b.add(w.as_shape(), edge2.reversed().as_shape())?;
        b.add(w.as_shape(), edge3.as_shape())?;
        w.set_closed(true);

        b.add(f.as_shape(), w.as_shape())?;
        if same_loc {
            f = f.moved(&common_loc);
        }
        b.add(sh.as_shape(), f.as_shape())?;

        let t = confusion();
        if edge1.orientation() == Orientation::Reversed {
            let pc: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, sf2), dnx)));
            b.update_edge_pcurve_face(&edge1, Some(pc), &f, t)?;
            b.range_face(&edge1, &f, -sl1, -sf1)?;
        } else {
            let pc: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, sf2), dx)));
            b.update_edge_pcurve_face(&edge1, Some(pc), &f, t)?;
            b.range_face(&edge1, &f, sf1, sl1)?;
        }

        if edge2.orientation() == Orientation::Reversed {
            let pc: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, sl2), dnx)));
            b.update_edge_pcurve_face(&edge2, Some(pc), &f, t)?;
            b.range_face(&edge2, &f, -sl1, -sf1)?;
        } else {
            let pc: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(0.0, sl2), dx)));
            b.update_edge_pcurve_face(&edge2, Some(pc), &f, t)?;
            b.range_face(&edge2, &f, sf1, sl1)?;
        }

        if periodic {
            let pc1: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(sl1, 0.0), dy)));
            let pc2: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(sf1, 0.0), dy)));
            b.update_edge_pcurves_face(&edge3, Some(pc1), Some(pc2), &f, t)?;
        } else {
            let pc3: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(sf1, 0.0), dy)));
            let pc4: HCurve2d = Arc::new(Curve2d::Line(Line2d::from_pnt_dir(Pnt2d::new(sl1, 0.0), dy)));
            b.update_edge_pcurve_face(&edge3, Some(pc3), &f, t)?;
            b.update_edge_pcurve_face(&edge4, Some(pc4), &f, t)?;
        }

        for e in [&edge1, &edge2, &edge3, &edge4] {
            b.same_parameter(e, false)?;
            b.same_range(e, false)?;
        }
    }

    let is_cl = tool::is_closed(sh.as_shape());
    sh.set_closed(is_cl);
    same_parameter_shape(sh.as_shape(), 1.0e-5, false)?;
    Ok(sh)
}

/// Port of `BRepFill::Axe(Spine, Profile, AxeProf, ProfOnSpine, Tol)`.
pub fn axe(spine: &Shape, profile: &Wire, tol: f64) -> Result<(Ax3, bool)> {
    let a_face: Face;
    let mut s_opt: Option<HSurface>;
    let mut loc;

    if spine.shape_type() == ShapeEnum::Face {
        a_face = occt_topo::topods::face(spine)?;
        let (so, lo) = tool::surface(&a_face);
        s_opt = so;
        loc = lo;
        if !matches!(s_opt.as_deref(), Some(Surface::Plane(_))) {
            let fs = FindSurface::new(spine, -1.0, true, false)?;
            if fs.found() {
                s_opt = fs.surface().cloned();
                loc = fs.location().clone();
            } else {
                return Err(Error::NoSuchObject(
                    "BRepFill_Evolved : The Face is not planar",
                ));
            }
        }
    } else if spine.shape_type() == ShapeEnum::Wire {
        let sp_w = occt_topo::topods::wire(spine)?;
        let (_err, mf_opt) = make_face_wire(&sp_w, true)?;
        a_face = mf_opt.ok_or(Error::Domain("BRepFill_Evolved::Axe"))?;
        let (so, lo) = tool::surface(&a_face);
        s_opt = so;
        loc = lo;
    } else {
        return Err(Error::Domain("BRepFill_Evolved::Axe"));
    }

    let mut s = s_opt.ok_or(Error::Domain("BRepFill_Evolved::Axe"))?;
    if !loc.is_identity() {
        s = Arc::new(s.transformed(loc.transformation())?);
    }
    let normal = match &*s {
        Surface::Plane(p) => *p.pln().axis().direction(),
        _ => return Err(Error::Domain("BRepFill_Evolved::Axe")),
    };

    let mut dist_min = infinite();
    let tol2 = 1.0e-10_f64;
    let mut loc_pnt = Pnt::new(0.0, 0.0, 0.0);
    let mut tang = Vec3(XYZ::new(1.0, 0.0, 0.0));

    let fwd_face = a_face.oriented(Orientation::Forward);
    let mut se = Explorer::new(fwd_face.as_shape(), ShapeEnum::Vertex, ShapeEnum::Shape);
    let mut is_on_vertex = false;
    let mut matched_v = Vertex::default();
    while se.more() {
        let v1 = occt_topo::topods::vertex(se.current())?;
        let p1 = tool::pnt(&v1);
        let mut pe = Explorer::new(profile.as_shape(), ShapeEnum::Vertex, ShapeEnum::Shape);
        while pe.more() {
            let v2 = occt_topo::topods::vertex(pe.current())?;
            let p2 = tool::pnt(&v2);
            if p1.square_distance(&p2) <= tol2 {
                is_on_vertex = true;
                matched_v = v1.clone();
                break;
            }
            pe.next();
        }
        if is_on_vertex {
            break;
        }
        se.next();
    }

    if is_on_vertex {
        let mut map = IndexedDataMapOfShapeListOfShape::new();
        top_exp::map_shapes_and_ancestors(
            fwd_face.as_shape(),
            ShapeEnum::Vertex,
            ShapeEnum::Edge,
            &mut map,
        );
        let idx = map.find_index(matched_v.as_shape());
        if idx == 0 {
            return Err(Error::NoSuchObject("BRepFill::Axe: vertex not in map"));
        }
        let list = map.find_from_index(idx);
        let e1 = occt_topo::topods::edge(list.first().unwrap())?;
        let e2 = occt_topo::topods::edge(list.last().unwrap())?;

        let (ce1_opt, l1, _, _) = tool::curve(&e1);
        let ce1 = ce1_opt.ok_or(Error::NullObject("BRepFill::Axe: null curve"))?;
        let par1 = tool::parameter_on_face(&matched_v, &e1, &a_face)?;
        let d1 = ce1.d1(par1)?;
        let mut loc1 = d1.p;
        let mut tang1 = d1.d1;
        if !l1.is_identity() {
            let tr = l1.transformation();
            tang1.transform(tr);
            loc1.transform(tr);
        }
        if e1.orientation() == Orientation::Reversed {
            tang1.reverse();
        }

        let (ce2_opt, l2, _, _) = tool::curve(&e2);
        let ce2 = ce2_opt.ok_or(Error::NullObject("BRepFill::Axe: null curve"))?;
        let par2 = tool::parameter_on_face(&matched_v, &e2, &a_face)?;
        let d2 = ce2.d1(par2)?;
        let mut loc2 = d2.p;
        let mut tang2 = d2.d1;
        if !l2.is_identity() {
            let tr = l2.transformation();
            tang2.transform(tr);
            loc2.transform(tr);
        }
        if e2.orientation() == Orientation::Reversed {
            tang2.reverse();
        }

        tang1.normalize()?;
        tang2.normalize()?;
        let mut sca1 = 0.0_f64;
        let mut sca2 = 0.0_f64;
        let mut pe = Explorer::new(profile.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
        while pe.more() {
            let e = occt_topo::topods::edge(pe.current())?;
            let (v1, v2) = top_exp::vertices(&e, false);
            let vec = Vec3::from_points(&tool::pnt(&v1), &tool::pnt(&v2));
            sca1 += tang1.dot(&vec).abs();
            sca2 += tang2.dot(&vec).abs();
            pe.next();
        }
        if sca1.abs() < sca2.abs() {
            loc_pnt = loc1;
            tang = tang1;
        } else {
            loc_pnt = loc2;
            tang = tang2;
        }
        dist_min = 0.0;
    } else {
        let mut se_e = Explorer::new(fwd_face.as_shape(), ShapeEnum::Edge, ShapeEnum::Shape);
        while se_e.more() {
            let e = occt_topo::topods::edge(se_e.current())?;
            let mut pe = Explorer::new(profile.as_shape(), ShapeEnum::Vertex, ShapeEnum::Shape);
            while pe.more() {
                let mut dist = infinite();
                let mut par = 0.0;
                let v = occt_topo::topods::vertex(pe.current())?;
                if let Ok(be) = ExtPC::new(&v, &e) {
                    if be.is_done() {
                        let nb = be.nb_ext().unwrap_or(0);
                        if nb >= 1 {
                            dist = be.square_distance(1)?.sqrt();
                            par = be.parameter(1)?;
                        }
                    }
                }
                if dist < dist_min {
                    dist_min = dist;
                    let bac = BRepAdaptorCurve::new(&e)?;
                    let d = bac.d1(par)?;
                    loc_pnt = d.p;
                    tang = d.d1;
                    if e.orientation() == Orientation::Reversed {
                        tang.reverse();
                    }
                }
                pe.next();
            }
            se_e.next();
        }
    }

    let prof_on_spine = dist_min < tol;
    let td = Dir::from_xyz(tang.xyz())?;
    let a3 = Ax3::new(loc_pnt, normal, td)?;
    Ok((a3, prof_on_spine))
}

/// Port of `BRepFill::SearchOrigin(W, P, Dir, Tol)`.
pub fn search_origin(w: &Wire, p: &Pnt, dir: &Vec3, tol: f64) -> Result<Wire> {
    if !w.closed() {
        return Err(Error::NoSuchObject(
            "BRepFill::SearchOrigin : the wire must be closed",
        ));
    }

    let mut new_vertex = false;
    let mut theparam = 1.0e101_f64;
    let b = Builder;
    let v_p = b.make_vertex(p, tol);
    let mut v = v_p.clone();
    let mut e_ref = Edge::default();

    let w_fwd = w.oriented(Orientation::Forward);
    let dss = DistShapeShape::new(
        v_p.as_shape(),
        w_fwd.as_shape(),
        ExtFlag::Min,
        ExtAlgo::Grad,
        1,
    )?;
    if dss.is_done() && dss.nb_solution() >= 1 {
        let mut isol = 1;
        let mut d_min = p.distance(&dss.point_on_shape2(1)?);
        for iss in 2..=dss.nb_solution() {
            let d = p.distance(&dss.point_on_shape2(iss)?);
            if d_min > d {
                d_min = d;
                isol = iss;
            }
        }
        let supp = dss.support_on_shape2(isol)?;
        if dss.support_type_shape2(isol)? == SupportType::IsVertex {
            v = occt_topo::topods::vertex(&supp)?;
        } else {
            let e = occt_topo::topods::edge(&supp)?;
            let (vf, vl) = top_exp::vertices(&e, false);
            let mut dist = p.distance(&tool::pnt(&vf));
            if dist < tol {
                v = vl.clone();
            }
            let d = p.distance(&tool::pnt(&vl));
            if d < tol && d < dist {
                v = vf;
                dist = d;
            }
            new_vertex = dist > tol;
            if new_vertex {
                theparam = dss.par_on_edge_s2(isol)?;
                e_ref = e;
            }
        }
    }

    let evs = wire_edges_and_vertices(&w_fwd)?;
    let mut edges: Vec<Edge> = Vec::with_capacity(evs.len() + usize::from(new_vertex));
    let mut rangdeb = 0usize;
    let mut found = false;
    for (e, cur_v) in &evs {
        if new_vertex && e.is_same(e_ref.as_shape()) {
            let (e1, e2) = cut_edge(e, theparam, cur_v)?;
            edges.push(e1);
            edges.push(e2);
            rangdeb = edges.len() - 1;
            found = true;
        } else {
            edges.push(e.clone());
            if !new_vertex && v.is_same(cur_v.as_shape()) {
                rangdeb = edges.len() - 1;
                found = true;
            }
        }
    }
    if !found {
        rangdeb = edges.len().saturating_sub(1);
    }

    let e = &edges[rangdeb];
    if !new_vertex {
        theparam = tool::parameter(&v, e)?;
    }
    let ac = BRepAdaptorCurve::new(e)?;
    let d1 = ac.d1(theparam)?;
    let mut ve = d1.d1;
    if e.orientation() == Orientation::Reversed {
        ve.multiply(-1.0);
    }
    let mut angle = ve.angle(dir)?;
    if angle > PI {
        angle = 2.0 * PI - angle;
    }
    let forward = angle <= PI / 2.0;

    make_wire_from_edges(&edges, rangdeb, forward)
}

/// Port of `BRepFill::ComputeACR(wire, ACR)`.
pub fn compute_acr(wire: &Wire) -> Result<Vec<f64>> {
    let edges = wire_edges(wire)?;
    let nb_edges = edges.len();
    let mut acr = vec![0.0_f64; nb_edges + 1];
    for (i, ecur) in edges.iter().enumerate() {
        let idx = i + 1;
        acr[idx] = acr[idx - 1];
        if !tool::degenerated(ecur) {
            let an_ecur = GcBRepCurve(BRepAdaptorCurve::new(ecur)?);
            acr[idx] += AbscissaPoint::length_all(&an_ecur, None)?;
        }
    }
    acr[0] = acr[nb_edges];
    if acr[0] > confusion() {
        for i in 1..=nb_edges {
            acr[i] /= acr[0];
        }
    } else {
        acr[nb_edges] = 1.0;
    }
    Ok(acr)
}

/// Port of `BRepFill::InsertACR(wire, ACRcuts, prec)`.
pub fn insert_acr(wire: &Wire, acr_cuts: &[f64], prec: f64) -> Result<Wire> {
    let acr_wire = compute_acr(wire)?;
    let evs = wire_edges_and_vertices(wire)?;
    let mut mw = MakeWire::new();
    let mut t1 = 0.0_f64;

    for (i, (e, v)) in evs.iter().enumerate() {
        let t0 = t1;
        t1 = acr_wire[i + 1];
        let mut paradec = Vec::new();
        for &cut in acr_cuts {
            if t0 + prec < cut && cut < t1 - prec {
                paradec.push(cut);
            }
        }
        if paradec.is_empty() || tool::degenerated(e) {
            mw.add_edge(e)?;
        } else {
            let so = v.is_same(top_exp::first_vertex(e, false).as_shape());
            let sr: Vec<f64> = if e.orientation() == Orientation::Forward {
                paradec
            } else {
                paradec.iter().rev().map(|&p| t0 + t1 - p).collect()
            };
            let se = trim_edge(e, &sr, t0, t1, so)?;
            for seg in &se {
                mw.add_edge(seg)?;
            }
        }
    }

    let w = mw.wire()?;
    Ok(w.oriented(wire.orientation()))
}
