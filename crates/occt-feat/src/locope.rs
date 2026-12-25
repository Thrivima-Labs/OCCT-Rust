//! Port of the parts of OCCT 8.0.2 `ModelingAlgorithms/TKFeat/LocOpe` that BRepFeat_MakePrism uses:
//! LocOpe::SampleEdges, LocOpe_PntFace, LocOpe_CSIntersector (on curves), LocOpe_BuildShape and LocOpe_Prism.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_brepbuilder2::modifier::{Modifier, TrsfModification};
use occt_classify::brep_class3d::{CurvesFaceIntersector, SolidClassifier};
use occt_classify::int_curve_surface::TransitionOnCurve;
use occt_geom::GeomCurve;
use occt_gp::{precision, Ax1, Ax2, Circ, Dir, Lin, Pnt, Trsf, Vec3};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::map_shapes_and_ancestors;
use occt_topo::{
    Builder, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, IndexedMapOfShape, MapOfShape, Orientation,
    Shape, ShapeEnum, State, Vertex,
};

use crate::{Error, Result};

/// LocOpe.cxx NECHANT
const NECHANT: i32 = 10;

/// LocOpe::SampleEdges(S, Seq): NECHANT - 1 points inside every edge (shifted off the regular spacing by 0.123456
/// of a step), then the vertices.
pub fn sample_edges(s: &Shape) -> Result<Vec<Pnt>> {
    let mut seq = Vec::new();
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
            let (c, f, l) = bt::curve_transformed(&e)?;
            let c = c.ok_or(Error::NotDone("LocOpe::SampleEdges: an edge without a 3D curve"))?;
            let delta = (l - f) / NECHANT as f64 * 0.123456;
            for i in 1..NECHANT {
                let prm = delta + ((NECHANT - i) as f64 * f + i as f64 * l) / NECHANT as f64;
                seq.push(c.value(prm)?);
            }
        }
    }
    let mut exp = Explorer::find(s, ShapeEnum::Vertex);
    while exp.more() {
        if seen.add(exp.current()) {
            seq.push(bt::pnt(&Vertex::from_shape_unchecked(exp.current().clone())));
        }
        exp.next();
    }
    Ok(seq)
}

/// The curves a feature hands out (Curves, BarycCurve): from LocOpe_Prism a Geom_Line (BarycCurve, on
/// -/+ Precision::Infinite()) or a Geom_TrimmedCurve on one (Curves), both parametrized by the distance along the
/// line; from LocOpe_Revol a Geom_Circle, parametrized by the angle on [0, 2 PI] and periodic; from LocOpe_Pipe a
/// Geom_BSplineCurve, the pipe line through a point.
#[derive(Clone, Debug)]
pub enum FeatCurve {
    Line { lin: Lin, first: f64, last: f64 },
    Circle(Circ),
    BSpline(std::sync::Arc<occt_geom::BSplineCurve>),
}

impl FeatCurve {
    /// Geom_Line(A1)
    pub fn infinite(lin: Lin) -> FeatCurve {
        FeatCurve::Line { lin, first: -precision::infinite(), last: precision::infinite() }
    }

    /// FirstParameter()
    pub fn first(&self) -> f64 {
        match self {
            FeatCurve::Line { first, .. } => *first,
            FeatCurve::Circle(_) => 0.0,
            FeatCurve::BSpline(c) => c.first_parameter(),
        }
    }

    /// LastParameter()
    pub fn last(&self) -> f64 {
        match self {
            FeatCurve::Line { last, .. } => *last,
            FeatCurve::Circle(_) => 2.0 * std::f64::consts::PI,
            FeatCurve::BSpline(c) => c.last_parameter(),
        }
    }

    /// IsPeriodic()
    pub fn is_periodic(&self) -> bool {
        match self {
            FeatCurve::Circle(_) => true,
            FeatCurve::BSpline(c) => c.is_periodic(),
            FeatCurve::Line { .. } => false,
        }
    }

    /// Period(), for a periodic curve.
    pub fn period(&self) -> f64 {
        2.0 * std::f64::consts::PI
    }

    /// The curve as a Geom_Curve (the untrimmed line, or the circle).
    pub fn hcurve(&self) -> occt_geom::HCurve {
        match self {
            FeatCurve::Line { lin, .. } => std::sync::Arc::new(occt_geom::Curve::Line(occt_geom::Line::from_lin(lin))),
            FeatCurve::Circle(c) => std::sync::Arc::new(occt_geom::Curve::Circle(occt_geom::Circle::from_circ(c))),
            FeatCurve::BSpline(c) => std::sync::Arc::new(occt_geom::Curve::BSpline(c.as_ref().clone())),
        }
    }
}

/// LocOpe_PntFace
#[derive(Clone, Debug)]
pub struct PntFace {
    pub pnt: Pnt,
    pub face: Face,
    pub orientation: Orientation,
    pub parameter: f64,
    pub u: f64,
    pub v: f64,
}

/// LocOpe_CSIntersector, for curves (Perform(NCollection_Sequence<Handle(Geom_Curve)>)).
///
/// Each face is intersected through IntCurvesFace_Intersector(face, 0., aRestr = true, UseBToler = true). OCCT
/// hands the curve over as an adaptor; for lines and circles the port takes the line (circle) path of the
/// intersector, which for the analytic surfaces (plane, cylinder, cone, sphere, torus) runs the same analytic
/// intersection. On other surfaces OCCT seeds from a polygon of the curve and the port from the polyhedron's box
/// along the line: both refine the same roots. B-spline curves (pipe lines) take the adaptor path itself
/// (IntCurveSurface_HInter through occt-extrema2).
#[derive(Default)]
pub struct CSIntersector {
    shape: Shape,
    points: Vec<Vec<PntFace>>,
    done: bool,
}

impl CSIntersector {
    /// LocOpe_CSIntersector(S)
    pub fn new(s: &Shape) -> CSIntersector {
        CSIntersector { shape: s.clone(), points: Vec::new(), done: false }
    }

    /// Init(S)
    pub fn init(&mut self, s: &Shape) {
        self.done = false;
        self.shape = s.clone();
        self.points.clear();
    }

    /// Perform(Scur)
    pub fn perform(&mut self, scur: &[FeatCurve]) -> Result<()> {
        if self.shape.is_null() || scur.is_empty() {
            return Err(Error::Construction("LocOpe_CSIntersector::Perform"));
        }
        self.done = false;
        self.points = vec![Vec::new(); scur.len()];
        let mut exp = Explorer::find(&self.shape, ShapeEnum::Face);
        while exp.more() {
            let face = Face::from_shape_unchecked(exp.current().clone());
            exp.next();
            let mut int = None;
            let mut gint = None;
            for (i, c) in scur.iter().enumerate() {
                if let FeatCurve::BSpline(bs) = c {
                    if gint.is_none() {
                        gint = Some(occt_extrema2::int_cs::curves_face::CurvesFaceIntersector::with_tolerance(
                            &face, 0.0, true, true,
                        )?);
                    }
                    let gi = gint.as_mut().expect("built above");
                    let hc: occt_geom::HCurve = std::sync::Arc::new(occt_geom::Curve::BSpline(bs.as_ref().clone()));
                    let ad = occt_geom::GeomAdaptorCurve::new(&hc)?;
                    gi.perform_curve(&ad, c.first(), c.last())?;
                    if gi.is_done() {
                        for j in 1..=gi.nb_pnt() {
                            insert_point(
                                &mut self.points[i],
                                &face,
                                gi.transition(j),
                                gi.pnt(j),
                                gi.w_parameter(j),
                                gi.u_parameter(j),
                                gi.v_parameter(j),
                            );
                        }
                    }
                    continue;
                }
                if int.is_none() {
                    int = Some(CurvesFaceIntersector::with_tolerance(&face, 0.0, true, true)?);
                }
                let it = int.as_mut().expect("built above");
                match c {
                    FeatCurve::Line { lin, first, last } => it.perform(lin, *first, *last)?,
                    FeatCurve::Circle(circ) => it.perform_circle(circ, c.first(), c.last())?,
                    FeatCurve::BSpline(_) => unreachable!("handled above"),
                }
                if it.is_done() {
                    add_points(it, &mut self.points[i], &face);
                }
            }
        }
        self.done = true;
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    /// NbPoints(I), I from 1.
    pub fn nb_points(&self, i: usize) -> usize {
        self.points[i - 1].len()
    }

    /// Point(I, Index), both from 1.
    pub fn point(&self, i: usize, index: usize) -> &PntFace {
        &self.points[i - 1][index - 1]
    }
}

/// AddPoints: each point goes in before the first one of a greater parameter.
fn add_points(int: &CurvesFaceIntersector, seq: &mut Vec<PntFace>, face: &Face) {
    for j in 1..=int.nb_pnt() {
        insert_point(seq, face, int.transition(j), int.pnt(j), int.w_parameter(j), int.u_parameter(j), int.v_parameter(j));
    }
}

/// One point of AddPoints: it goes in before the first one of a greater parameter.
fn insert_point(seq: &mut Vec<PntFace>, face: &Face, tr: TransitionOnCurve, pnt: Pnt, param: f64, u: f64, v: f64) {
    let orientation = match tr {
        TransitionOnCurve::In => Orientation::Forward,
        TransitionOnCurve::Out => Orientation::Reversed,
        TransitionOnCurve::Tangent => Orientation::External,
    };
    let pt = PntFace { pnt, face: face.clone(), orientation, parameter: param, u, v };
    let k = seq.iter().position(|q| q.parameter - param > 0.0).unwrap_or(seq.len());
    seq.insert(k, pt);
}

/// LocOpe_BuildShape(L): shells (and solids, when a shell is closed) out of a list of faces.
pub fn build_shape(l: &[Shape]) -> Result<Shape> {
    let b = Builder;
    let c = b.make_compound();
    let mut map_f = IndexedMapOfShape::new();
    for s in l {
        if s.shape_type() == ShapeEnum::Face && !map_f.contains(s) {
            map_f.add(s);
            b.add(c.as_shape(), s)?;
        }
    }
    if map_f.extent() == 0 {
        return Ok(Shape::default());
    }
    let mut the_map_ef = IndexedDataMapOfShapeListOfShape::new();
    map_shapes_and_ancestors(c.as_shape(), ShapeEnum::Edge, ShapeEnum::Face, &mut the_map_ef);

    let nbedges = the_map_ef.extent();
    let mut map_i: std::collections::HashSet<usize> = std::collections::HashSet::new();
    let mut lshell: Vec<Shape> = Vec::new();
    let mut lresult: Vec<Shape> = Vec::new();

    loop {
        let i = (1..=nbedges).find(|i| !map_i.contains(i));
        if let Some(i) = i {
            let mut map_f = IndexedMapOfShape::new();
            // mapIf: the faces still to be put in the shell, by index in mapF, in insertion order
            let mut map_if: Vec<usize> = Vec::new();
            add_rec(i, &mut map_i, &mut map_f, &the_map_ef)?;
            let mut manifold = true;
            let mut face_ref = Shape::default();
            for j in 1..=map_f.extent() {
                let orient = map_f.find_key(j).orientation();
                if orient == Orientation::Internal || orient == Orientation::External {
                    manifold = false;
                } else if face_ref.is_null() {
                    face_ref = map_f.find_key(j).clone();
                }
                map_if.push(j);
            }
            let new_sh = b.make_shell();
            if !manifold && face_ref.is_null() {
                for j in 1..=map_f.extent() {
                    b.add(new_sh.as_shape(), map_f.find_key(j))?;
                }
            } else {
                if !manifold {
                    for j in 1..=map_f.extent() {
                        let o = map_f.find_key(j).orientation();
                        if o == Orientation::Internal || o == Orientation::External {
                            b.add(new_sh.as_shape(), map_f.find_key(j))?;
                            map_if.retain(|&x| x != j);
                        }
                    }
                }
                b.add(new_sh.as_shape(), &face_ref)?;
                propagate(&face_ref, new_sh.as_shape(), &map_f, &mut map_if)?;
            }
            new_sh.as_shape().set_closed(bt::is_closed(new_sh.as_shape()));
            if !manifold {
                lshell.push(new_sh.as_shape().oriented(Orientation::Internal));
            } else {
                let mut map_ef_bis = IndexedDataMapOfShapeListOfShape::new();
                map_shapes_and_ancestors(new_sh.as_shape(), ShapeEnum::Edge, ShapeEnum::Face, &mut map_ef_bis);
                let mut closed = true;
                for k in 1..=map_ef_bis.extent() {
                    let ed = map_ef_bis.find_key(k);
                    let ori_ed = ed.orientation();
                    if ori_ed != Orientation::Internal && ori_ed != Orientation::External {
                        let nbfac = map_ef_bis.find_from_index(k).len();
                        // more than two faces (unlikely), or a free edge that is not degenerated
                        if nbfac > 2 || (nbfac == 1 && !bt::degenerated(&Edge::from_shape_unchecked(ed.clone()))) {
                            closed = false;
                            break;
                        }
                    }
                }
                if closed {
                    let new_so = b.make_solid();
                    b.add(new_so.as_shape(), new_sh.as_shape())?;
                    let mut class = SolidClassifier::new(new_so.as_shape())?;
                    class.perform_infinite_point()?;
                    if class.state() == State::In {
                        lresult.push(new_sh.as_shape().oriented(Orientation::Reversed));
                    } else {
                        lresult.push(new_sh.as_shape().clone());
                    }
                } else {
                    lshell.push(new_sh.as_shape().oriented(Orientation::Internal));
                }
            }
        }
        if map_i.len() >= nbedges {
            break;
        }
    }

    // imbSh: for each closed shell, the shells inside it, in the order of lresult
    let mut imb_sh: Vec<(Shape, Vec<Shape>)> = Vec::new();
    let mut l_intern: Vec<Shape> = Vec::new();
    for sh in &lresult {
        let tempo = b.make_solid();
        b.add(tempo.as_shape(), sh)?;
        let mut inner = Vec::new();
        for sh2 in &lresult {
            if !sh2.is_same(sh) && is_inside(sh2, tempo.as_shape())? {
                l_intern.push(sh2.clone());
                inner.push(sh2.clone());
            }
        }
        imb_sh.push((sh.clone(), inner));
    }
    for sh in &l_intern {
        imb_sh.retain(|(k, _)| !k.is_same(sh));
    }
    // OCCT walks a hash map here; the shells with inner shells come out first in either order.
    let mut lsolid: Vec<Shape> = Vec::new();
    while !imb_sh.is_empty() {
        if let Some(pos) = imb_sh.iter().position(|(_, v)| !v.is_empty()) {
            let (k, v) = imb_sh.remove(pos);
            let new_so = b.make_solid();
            b.add(new_so.as_shape(), &k)?;
            for s in &v {
                b.add(new_so.as_shape(), &s.reversed())?;
            }
            lsolid.push(new_so.into_shape());
        } else {
            for (k, _) in imb_sh.drain(..) {
                let new_so = b.make_solid();
                b.add(new_so.as_shape(), &k)?;
                lsolid.push(new_so.into_shape());
            }
        }
    }

    let nbsol = lsolid.len();
    let nbshl = lshell.len();
    if nbsol == 1 && nbshl == 0 {
        Ok(lsolid.remove(0))
    } else if nbsol == 0 && nbshl == 1 {
        Ok(lshell.remove(0))
    } else {
        let res = b.make_compound();
        for s in lsolid.iter().chain(lshell.iter()) {
            b.add(res.as_shape(), s)?;
        }
        Ok(res.into_shape())
    }
}

/// Add(ind, mapI, mapF, mapEF): the faces connected to edge `ind` through edges.
fn add_rec(
    ind: usize,
    map_i: &mut std::collections::HashSet<usize>,
    map_f: &mut IndexedMapOfShape,
    map_ef: &IndexedDataMapOfShapeListOfShape,
) -> Result<()> {
    if !map_i.insert(ind) {
        return Err(Error::Construction("LocOpe_BuildShape: Add"));
    }
    for f in map_ef.find_from_index(ind).clone() {
        if !map_f.contains(&f) {
            map_f.add(&f);
            let mut exp = Explorer::find(&f, ShapeEnum::Edge);
            while exp.more() {
                let indedg = map_ef.find_index(exp.current());
                exp.next();
                if indedg == 0 {
                    return Err(Error::Construction("LocOpe_BuildShape: Add"));
                }
                if !map_i.contains(&indedg) {
                    add_rec(indedg, map_i, map_f, map_ef)?;
                }
            }
        }
    }
    Ok(())
}

/// Propagate(F, Sh, mapF, mapIf): faces added across the edges of F, each oriented against F along the edge.
fn propagate(f: &Shape, sh: &Shape, map_f: &IndexedMapOfShape, map_if: &mut Vec<usize>) -> Result<()> {
    let b = Builder;
    let indf = map_f.find_index(f);
    let Some(pos) = map_if.iter().position(|&x| x == indf) else {
        return Ok(());
    };
    map_if.remove(pos);
    if map_if.is_empty() {
        return Ok(());
    }
    let mut exp = Explorer::find(f, ShapeEnum::Edge);
    while exp.more() {
        let edg = exp.current().clone();
        exp.next();
        let ored1 = edg.orientation();
        if ored1 == Orientation::Internal || ored1 == Orientation::External {
            continue;
        }
        let mut ored2 = Orientation::Forward;
        // OCCT walks the remaining faces in its map's order: by index here.
        let mut found = None;
        for &k in map_if.iter() {
            let new_f = map_f.find_key(k);
            let mut exp2 = Explorer::find(new_f, ShapeEnum::Edge);
            let mut hit = false;
            while exp2.more() {
                if exp2.current().is_same(&edg) {
                    ored2 = exp2.current().orientation();
                    hit = true;
                    break;
                }
                exp2.next();
            }
            if hit {
                found = Some(k);
                break;
            }
        }
        if let Some(k) = found {
            let mut fto_add = map_f.find_key(k).clone();
            let mut added = false;
            if ored2 == ored1 {
                fto_add.reverse();
                b.add(sh, &fto_add)?;
                added = true;
            } else if ored2 == ored1.reverse() {
                b.add(sh, &fto_add)?;
                added = true;
            }
            if added {
                propagate(&fto_add, sh, map_f, map_if)?;
            }
        }
    }
    Ok(())
}

/// IsInside(S1, S2): the first vertex of S1 classified IN or OUT of the solid S2 decides; none of them, IN.
fn is_inside(s1: &Shape, s2: &Shape) -> Result<bool> {
    let mut class = SolidClassifier::new(s2)?;
    let mut exp = Explorer::find(s1, ShapeEnum::Vertex);
    while exp.more() {
        let vtx = Vertex::from_shape_unchecked(exp.current().clone());
        exp.next();
        class.perform(&bt::pnt(&vtx), bt::tolerance_vertex(&vtx))?;
        match class.state() {
            State::In => return Ok(true),
            State::Out => return Ok(false),
            _ => {}
        }
    }
    Ok(true)
}

/// What LocOpe_Prism::IntPerf and LocOpe_Revol::IntPerf take from their sweep (the same code in both): the first
/// and last shapes, the result (the sweep's shape, or for a profile with an edge shared by two faces a shape rebuilt
/// from the swept faces of its free edges and the two ends), and each edge of the profile with what it sweeps.
struct SweptMap {
    first_shape: Shape,
    last_shape: Shape,
    res: Shape,
    map: Vec<(Shape, Vec<Shape>)>,
}

impl SweptMap {
    fn build<K: occt_prim::sweep::SweepKind>(sweep: &mut occt_prim::sweep::Sweep<K>, base: &Shape) -> Result<SweptMap> {
        let gen = sweep.core.gen_shape.clone();
        let first_shape = sweep.first_shape(&gen)?;
        let last_shape = sweep.last_shape(&gen)?;
        let mut map: Vec<(Shape, Vec<Shape>)> = Vec::new();
        let bound = |map: &Vec<(Shape, Vec<Shape>)>, e: &Shape| map.iter().any(|(k, _)| k.is_same(e));
        let res;
        if base.shape_type() == ShapeEnum::Face {
            let mut exp = Explorer::find(base, ShapeEnum::Edge);
            while exp.more() {
                let edg = exp.current().clone();
                exp.next();
                if !bound(&map, &edg) {
                    let desc = sweep.shape_gen(&edg)?;
                    map.push((edg, if desc.is_null() { Vec::new() } else { vec![desc] }));
                }
            }
            res = sweep.shape()?;
        } else {
            let mut the_ef_map = IndexedDataMapOfShapeListOfShape::new();
            map_shapes_and_ancestors(base, ShapeEnum::Edge, ShapeEnum::Face, &mut the_ef_map);
            let mut lfaces: Vec<Shape> = Vec::new();
            let mut toremove = false;
            for i in 1..=the_ef_map.extent() {
                let edg = the_ef_map.find_key(i).clone();
                let desc = sweep.shape_gen(&edg)?;
                let mut list = Vec::new();
                if !desc.is_null() {
                    if the_ef_map.find_from_index(i).len() >= 2 {
                        toremove = true;
                    } else {
                        list.push(desc.clone());
                        lfaces.push(desc);
                    }
                }
                if let Some(slot) = map.iter_mut().find(|(k, _)| k.is_same(&edg)) {
                    slot.1 = list;
                } else {
                    map.push((edg, list));
                }
            }
            if toremove {
                for s in [&first_shape, &last_shape] {
                    let mut exp = Explorer::find(s, ShapeEnum::Face);
                    while exp.more() {
                        lfaces.push(exp.current().clone());
                        exp.next();
                    }
                }
                res = build_shape(&lfaces)?;
            } else {
                let mut exp = Explorer::find(base, ShapeEnum::Edge);
                while exp.more() {
                    let edg = exp.current().clone();
                    exp.next();
                    if !bound(&map, &edg) {
                        let desc = sweep.shape_gen(&edg)?;
                        map.push((edg, if desc.is_null() { Vec::new() } else { vec![desc] }));
                    }
                }
                res = sweep.shape()?;
            }
        }
        Ok(SweptMap { first_shape, last_shape, res, map })
    }
}

/// LocOpe_Prism: the prism of a profile along a vector, optionally after a translation of the profile, with the
/// face each edge of the profile sweeps.
pub struct Prism {
    base: Shape,
    vec: Vec3,
    first_shape: Shape,
    last_shape: Shape,
    res: Shape,
    /// myMap: each edge of the (untranslated) profile with the faces it sweeps
    map: Vec<(Shape, Vec<Shape>)>,
}

impl Prism {
    /// LocOpe_Prism(Base, V)
    pub fn new(base: &Shape, v: &Vec3) -> Result<Prism> {
        Self::perform(base, v, None)
    }

    /// LocOpe_Prism(Base, V, Vtra)
    pub fn with_translation(base: &Shape, v: &Vec3, vtra: &Vec3) -> Result<Prism> {
        Self::perform(base, v, Some(vtra))
    }

    /// IntPerf()
    fn perform(base: &Shape, v: &Vec3, vtra: Option<&Vec3>) -> Result<Prism> {
        let mut the_base = base.clone();
        let mut modif = None;
        if let Some(tra) = vtra {
            let mut t = Trsf::default();
            t.set_translation(tra);
            let mut m = Modifier::new(&the_base);
            m.perform(&TrsfModification::new(&t))?;
            the_base = m.modified_shape(&the_base)?.clone();
            modif = Some(m);
        }
        let mut the_prism = occt_prim::prism::Prism::new(&the_base, v, false, true)?;
        let swept = SweptMap::build(&mut the_prism.sweep, &the_base)?;
        let (first_shape, last_shape, res, mut map) = (swept.first_shape, swept.last_shape, swept.res, swept.map);
        if let Some(m) = &modif {
            let mut exp = Explorer::find(base, ShapeEnum::Edge);
            while exp.more() {
                let edg = exp.current().clone();
                exp.next();
                let edgbis = m.modified_shape(&edg)?.clone();
                if !edgbis.is_same(&edg) {
                    if let Some(pos) = map.iter().position(|(k, _)| k.is_same(&edgbis)) {
                        let (_, v) = map.remove(pos);
                        if let Some(slot) = map.iter_mut().find(|(k, _)| k.is_same(&edg)) {
                            slot.1 = v;
                        } else {
                            map.push((edg, v));
                        }
                    }
                }
            }
        }
        Ok(Prism { base: base.clone(), vec: *v, first_shape, last_shape, res, map })
    }

    /// Shape()
    pub fn shape(&self) -> &Shape {
        &self.res
    }

    /// FirstShape()
    pub fn first_shape(&self) -> &Shape {
        &self.first_shape
    }

    /// LastShape()
    pub fn last_shape(&self) -> &Shape {
        &self.last_shape
    }

    /// The profile the prism was made from.
    pub fn base(&self) -> &Shape {
        &self.base
    }

    /// Shapes(S): what edge S of the profile sweeps (Standard_NoSuchObject when S is not one).
    pub fn shapes(&self, s: &Shape) -> Result<&[Shape]> {
        self.map
            .iter()
            .find(|(k, _)| k.is_same(s))
            .map(|(_, v)| v.as_slice())
            .ok_or(Error::NotDone("LocOpe_Prism::Shapes: not an edge of the profile"))
    }

    /// Curves(Scurves): through each sample point of the first shape, the line along V on [-2|V|, 2|V|].
    pub fn curves(&self) -> Result<Vec<FeatCurve>> {
        let spt = sample_edges(&self.first_shape)?;
        let height = (self.vec.x() * self.vec.x() + self.vec.y() * self.vec.y() + self.vec.z() * self.vec.z()).sqrt();
        let (u1, u2) = (-2.0 * height, 2.0 * height);
        let d = occt_gp::Dir::from_vec(self.vec)?;
        Ok(spt.iter().map(|p| FeatCurve::Line { lin: Lin::from_pnt_dir(*p, d), first: u1, last: u2 }).collect())
    }

    /// BarycCurve(): the line along V through the barycenter of the sample points of the first shape.
    pub fn baryc_curve(&self) -> Result<FeatCurve> {
        Ok(FeatCurve::infinite(Lin::from_pnt_dir(barycenter_of(&sample_edges(&self.first_shape)?), occt_gp::Dir::from_vec(self.vec)?)))
    }
}

/// LocOpe_Revol: the revolution of a profile about an axis, with the face each edge of the profile sweeps.
/// (LocOpe_Revol's Perform with a rotation of the profile first, angledec, has no caller in OCCT 8.0.2's features:
/// BRepFeat_MakeRevol keeps that call commented out. Not ported.)
pub struct Revol {
    axis: Ax1,
    first_shape: Shape,
    last_shape: Shape,
    res: Shape,
    map: Vec<(Shape, Vec<Shape>)>,
}

impl Revol {
    /// Perform(Base, Axis, Angle)
    pub fn new(base: &Shape, axis: &Ax1, angle: f64) -> Result<Revol> {
        let mut the_revol = occt_prim::revol::Revol::new(base, axis, angle, false)?;
        let swept = SweptMap::build(&mut the_revol.sweep, base)?;
        Ok(Revol {
            axis: *axis,
            first_shape: swept.first_shape,
            last_shape: swept.last_shape,
            res: swept.res,
            map: swept.map,
        })
    }

    /// Shape()
    pub fn shape(&self) -> &Shape {
        &self.res
    }

    /// FirstShape()
    pub fn first_shape(&self) -> &Shape {
        &self.first_shape
    }

    /// LastShape()
    pub fn last_shape(&self) -> &Shape {
        &self.last_shape
    }

    /// Shapes(S): what edge S of the profile sweeps (Standard_NoSuchObject when S is not one).
    pub fn shapes(&self, s: &Shape) -> Result<&[Shape]> {
        self.map
            .iter()
            .find(|(k, _)| k.is_same(s))
            .map(|(_, v)| v.as_slice())
            .ok_or(Error::NotDone("LocOpe_Revol::Shapes: not an edge of the profile"))
    }

    /// Curves(Scurves): the circle about the axis through each sample point of the first shape off the axis.
    pub fn curves(&self) -> Result<Vec<FeatCurve>> {
        Ok(sample_edges(&self.first_shape)?.iter().filter_map(|p| find_circle(&self.axis, p)).map(FeatCurve::Circle).collect())
    }

    /// BarycCurve(): the circle about the axis through the barycenter of the sample points of the first shape
    /// (None, a null handle in OCCT, when the barycenter is on the axis).
    pub fn baryc_curve(&self) -> Result<Option<FeatCurve>> {
        Ok(find_circle(&self.axis, &barycenter_of(&sample_edges(&self.first_shape)?)).map(FeatCurve::Circle))
    }
}

/// FindCircle(Ax, Pt, Ci): the circle about Ax through Pt, its X direction toward Pt; None on the axis.
fn find_circle(ax: &Ax1, pt: &Pnt) -> Option<Circ> {
    let dax = *ax.direction();
    let loc = *ax.location();
    let op = Vec3::from_points(&loc, pt);
    let prm = op.dot(&Vec3::from_dir(&dax));
    let prj = Pnt(loc.xyz().added(dax.xyz().multiplied(prm)));
    let axx = Vec3::from_points(&prj, pt);
    let radius = axx.magnitude();
    if radius < precision::confusion() {
        return None;
    }
    let a2 = Ax2::new(prj, dax, Dir::from_vec(axx).ok()?).ok()?;
    Circ::new(a2, radius).ok()
}

/// The barycenter of sample points, summed as OCCT does (from the origin, then divided by the count).
pub(crate) fn barycenter_of(spt: &[Pnt]) -> Pnt {
    let (mut x, mut y, mut z) = (0.0, 0.0, 0.0);
    for p in spt {
        x += p.x();
        y += p.y();
        z += p.z();
    }
    let n = spt.len() as f64;
    Pnt::new(x / n, y / n, z / n)
}
