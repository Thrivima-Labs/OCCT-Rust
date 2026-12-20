//! Sweep_NumShape, Sweep_NumShapeIterator, Sweep_NumShapeTool (TKPrim/Sweep), BRepSweep_Builder, BRepSweep_Iterator,
//! BRepSweep_Tool, BRepSweep_NumLinearRegularSweep and BRepSweep_Trsf (TKPrim/BRepSweep): the generic topological
//! sweep of a generating shape along a "directing" numbered shape (an edge with one or two vertices, or none for an
//! infinite sweep).
//!
//! OCCT's class hierarchy (NumLinearRegularSweep <- Trsf <- Translation / Rotation) becomes [`Sweep`] (the shared
//! algorithm and data, with Trsf's Process / SetContinuity) generic over a [`SweepKind`] (the virtual methods). The
//! kind methods get the shared data ([`SweepCore`]) as an argument, which is what OCCT's subclasses read and write
//! through `this`.

use crate::error::{Error, Result};
use occt_geom::{GeomAdaptorCurve, GeomCurve, Shape as Continuity};
use occt_gp::{precision, Dir, Pnt, Vec3};
use occt_topo::brep::tool;
use occt_topo::top_exp;
use occt_topo::topods::Iterator as TIterator;
use occt_topo::{Builder, Edge, Face, IndexedMapOfShape, Location, Orientation, Shape, ShapeEnum, Vertex};

/// Sweep_NumShape: a vertex or an edge of the directing "numbered" wire.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NumShape {
    pub index: i32,
    pub typ: ShapeEnum,
    pub closed: bool,
    pub beg_inf: bool,
    pub end_inf: bool,
}

impl NumShape {
    pub fn new(index: i32, typ: ShapeEnum, closed: bool, beg_inf: bool, end_inf: bool) -> NumShape {
        NumShape { index, typ, closed, beg_inf, end_inf }
    }
    /// Sweep_NumShape::Orientation
    pub fn orientation(&self) -> Orientation {
        if self.typ == ShapeEnum::Edge || self.index == 2 {
            Orientation::Forward
        } else {
            Orientation::Reversed
        }
    }
}

/// Sweep_NumShapeIterator over an edge: its vertices with their orientations.
fn num_iter(s: &NumShape) -> Vec<(NumShape, Orientation)> {
    let mut out = Vec::new();
    if s.typ == ShapeEnum::Edge {
        let nbvert = s.index;
        if nbvert >= 1 {
            let o = if nbvert == 1 && s.beg_inf { Orientation::Reversed } else { Orientation::Forward };
            out.push((NumShape::new(1, ShapeEnum::Vertex, s.closed, false, false), o));
            for r in 2..=nbvert {
                out.push((NumShape::new(r, ShapeEnum::Vertex, s.closed, false, false), Orientation::Reversed));
            }
        }
    }
    out
}

/// Sweep_NumShapeTool
#[derive(Clone, Copy, Debug)]
pub struct NumShapeTool {
    pub shape: NumShape,
}

impl NumShapeTool {
    pub fn nb_shapes(&self) -> usize {
        if self.shape.typ == ShapeEnum::Edge {
            if self.shape.closed {
                self.shape.index as usize
            } else {
                self.shape.index as usize + 1
            }
        } else {
            1
        }
    }
    pub fn index(&self, s: &NumShape) -> usize {
        if s.typ == ShapeEnum::Edge {
            1
        } else if s.closed {
            2
        } else {
            s.index as usize + 1
        }
    }
    pub fn shape(&self, i: usize) -> NumShape {
        if i == 1 {
            self.shape
        } else {
            NumShape::new(i as i32 - 1, ShapeEnum::Vertex, self.shape.closed, false, false)
        }
    }
    pub fn has_first_vertex(&self) -> bool {
        self.shape.typ != ShapeEnum::Edge || !self.shape.beg_inf
    }
    pub fn has_last_vertex(&self) -> bool {
        self.shape.typ != ShapeEnum::Edge || !self.shape.end_inf
    }
    pub fn first_vertex(&self) -> Result<NumShape> {
        if self.shape.typ == ShapeEnum::Edge {
            if !self.has_first_vertex() {
                return Err(Error::Construction("infinite Shape"));
            }
            return Ok(NumShape::new(1, ShapeEnum::Vertex, self.shape.closed, false, false));
        }
        Ok(self.shape)
    }
    pub fn last_vertex(&self) -> Result<NumShape> {
        if self.shape.typ == ShapeEnum::Edge {
            if !self.has_last_vertex() {
                return Err(Error::Construction("infinite Shape"));
            }
            return Ok(NumShape::new(self.nb_shapes() as i32 - 1, ShapeEnum::Vertex, self.shape.closed, false, false));
        }
        Ok(self.shape)
    }
}

/// The data of BRepSweep_NumLinearRegularSweep and BRepSweep_Trsf.
pub struct SweepCore {
    pub gen_shape: Shape,
    pub dir_wire: NumShape,
    /// BRepSweep_Tool: TopExp::MapShapes of the generating shape.
    pub gen_tool: IndexedMapOfShape,
    pub dir_tool: NumShapeTool,
    nd: usize,
    shapes: Vec<Shape>,
    built: Vec<bool>,
    used: Vec<bool>,
    /// BRepSweep_Trsf::myLocation
    pub location: Location,
    /// BRepSweep_Trsf::myCopy
    pub copy: bool,
}

impl SweepCore {
    fn new(gen: &Shape, dir: NumShape, location: Location, copy: bool) -> SweepCore {
        let mut gen_tool = IndexedMapOfShape::new();
        top_exp::map_shapes_all(gen, &mut gen_tool, true, true);
        let dir_tool = NumShapeTool { shape: dir };
        let (ng, nd) = (gen_tool.extent(), dir_tool.nb_shapes());
        SweepCore {
            gen_shape: gen.clone(),
            dir_wire: dir,
            gen_tool,
            dir_tool,
            nd,
            shapes: vec![Shape::default(); ng * nd],
            built: vec![false; ng * nd],
            used: vec![false; ng * nd],
            location,
            copy,
        }
    }
    #[inline]
    fn at(&self, ig: usize, id: usize) -> usize {
        (ig - 1) * self.nd + (id - 1)
    }
    /// The generating shape's index (Err for a shape outside the map, where OCCT reads out of bounds).
    pub fn gen_index(&self, s: &Shape) -> Result<usize> {
        match self.gen_tool.find_index(s) {
            0 => Err(Error::NoSuchObject("BRepSweep: shape not in the generating shape")),
            i => Ok(i),
        }
    }
    pub fn shape_at(&self, ig: usize, id: usize) -> &Shape {
        &self.shapes[self.at(ig, id)]
    }
    pub fn set_shape(&mut self, ig: usize, id: usize, s: Shape) {
        let k = self.at(ig, id);
        self.shapes[k] = s;
    }
    pub fn is_built(&self, ig: usize, id: usize) -> bool {
        self.built[self.at(ig, id)]
    }
    pub fn set_built(&mut self, ig: usize, id: usize) {
        let k = self.at(ig, id);
        self.built[k] = true;
    }
    fn set_used(&mut self, ig: usize, id: usize) {
        let k = self.at(ig, id);
        self.used[k] = true;
    }
    pub fn is_used(&self, ig: usize, id: usize) -> bool {
        self.used[self.at(ig, id)]
    }
}

/// BRepSweep_Builder::Add(S1, S2, Orient)
fn add_oriented(s: &Shape, c: &Shape, o: Orientation) -> Result<()> {
    let mut cc = c.clone();
    cc.set_orientation(o);
    Builder.add(s, &cc)?;
    Ok(())
}

/// The sub-shapes of `s` (TopoDS_Iterator with cumulated orientation and location).
fn children(s: &Shape) -> Vec<Shape> {
    let mut v = Vec::new();
    let mut it = TIterator::new(s, true, true);
    while it.more() {
        v.push(it.value().clone());
        it.next();
    }
    v
}

pub(crate) fn as_edge(s: &Shape) -> Edge {
    Edge::from_shape_unchecked(s.clone())
}
pub(crate) fn as_face(s: &Shape) -> Face {
    Face::from_shape_unchecked(s.clone())
}
pub(crate) fn as_vertex(s: &Shape) -> Vertex {
    Vertex::from_shape_unchecked(s.clone())
}

/// The virtual methods of BRepSweep_NumLinearRegularSweep and BRepSweep_Trsf.
#[allow(clippy::too_many_arguments)]
pub trait SweepKind {
    fn make_empty_vertex(&self, c: &mut SweepCore, gen_v: &Shape, dir_v: &NumShape) -> Result<Shape>;
    fn make_empty_directing_edge(&self, c: &mut SweepCore, gen_v: &Shape, dir_e: &NumShape) -> Result<Shape>;
    fn make_empty_generating_edge(&self, c: &mut SweepCore, gen_e: &Shape, dir_v: &NumShape) -> Result<Shape>;
    fn set_parameters(&self, c: &SweepCore, new_f: &Shape, new_v: &Shape, gen_f: &Shape, gen_v: &Shape, dir_v: &NumShape) -> Result<()>;
    fn set_directing_parameter(&self, c: &SweepCore, new_e: &Shape, new_v: &Shape, gen_v: &Shape, dir_e: &NumShape, dir_v: &NumShape) -> Result<()>;
    fn set_generating_parameter(&self, c: &SweepCore, new_e: &Shape, new_v: &Shape, gen_e: &Shape, gen_v: &Shape, dir_v: &NumShape) -> Result<()>;
    fn make_empty_face(&self, c: &mut SweepCore, gen_s: &Shape, dir_s: &NumShape) -> Result<Shape>;
    fn set_pcurve(&self, c: &SweepCore, new_f: &Shape, new_e: &Shape, gen_f: &Shape, gen_e: &Shape, dir_v: &NumShape, o: Orientation) -> Result<()>;
    fn set_generating_pcurve(&self, c: &SweepCore, new_f: &Shape, new_e: &Shape, gen_e: &Shape, dir_e: &NumShape, dir_v: &NumShape, o: Orientation) -> Result<()>;
    fn set_directing_pcurve(&self, c: &SweepCore, new_f: &Shape, new_e: &Shape, gen_e: &Shape, gen_v: &Shape, dir_e: &NumShape, o: Orientation) -> Result<()>;
    fn direct_solid(&self, c: &SweepCore, gen_s: &Shape, dir_s: &NumShape) -> Result<Orientation>;
    fn ggd_shape_is_to_add(&self, c: &SweepCore, new_s: &Shape, new_sub: &Shape, gen_s: &Shape, sub_gen_s: &Shape, dir_s: &NumShape) -> Result<bool>;
    fn gdd_shape_is_to_add(&self, c: &SweepCore, new_s: &Shape, new_sub: &Shape, gen_s: &Shape, dir_s: &NumShape, sub_dir_s: &NumShape) -> Result<bool>;
    fn separated_wires(&self, c: &SweepCore, new_s: &Shape, new_sub: &Shape, gen_s: &Shape, sub_gen_s: &Shape, dir_s: &NumShape) -> Result<bool>;
    fn has_shape(&self, c: &SweepCore, gen_s: &Shape, dir_s: &NumShape) -> bool;
    fn is_invariant(&self, c: &SweepCore, gen_s: &Shape) -> bool;
    /// SplitShell: a compound holding the shell.
    fn split_shell(&self, new_shell: &Shape) -> Result<Shape> {
        let comp = Builder.make_compound();
        Builder.add(&comp, new_shell)?;
        Ok(comp.into_shape())
    }
}

/// BRepSweep_NumLinearRegularSweep + BRepSweep_Trsf with the kind's virtual methods.
pub struct Sweep<K: SweepKind> {
    pub core: SweepCore,
    pub kind: K,
}

impl<K: SweepKind> Sweep<K> {
    /// BRepSweep_Trsf(aBuilder, aGenShape, aDirWire, aLocation, aCopy) followed by the subclass's Init().
    pub fn new(gen: &Shape, dir: NumShape, location: Location, copy: bool, kind: K) -> Result<Sweep<K>> {
        let mut s = Sweep { core: SweepCore::new(gen, dir, location, copy), kind };
        s.init();
        Ok(s)
    }

    /// BRepSweep_Trsf::Init: without copy, the shapes at the directing vertices are the generating shape, moved.
    fn init(&mut self) {
        if !self.core.copy {
            let gen = self.core.gen_shape.clone();
            for (v, _) in num_iter(&self.core.dir_wire) {
                self.process(&gen, &v);
            }
        }
    }

    /// BRepSweep_Trsf::Process
    fn process(&mut self, gen: &Shape, dir_v: &NumShape) -> bool {
        let dotrsf = dir_v.index == 2 && !self.core.dir_wire.closed;
        let id = self.core.dir_tool.index(dir_v);
        let ig = self.core.gen_tool.find_index(gen);
        if self.kind.is_invariant(&self.core, gen) {
            self.core.set_shape(ig, id, gen.clone());
            self.core.set_built(ig, id);
            return true;
        }
        let mut touch = false;
        for sub in children(gen) {
            if self.process(&sub, dir_v) {
                touch = true;
            }
        }
        if !touch || !dotrsf {
            let mut ns = gen.clone();
            if dotrsf {
                ns.move_(&self.core.location);
            }
            self.core.set_shape(ig, id, ns);
            self.core.set_built(ig, id);
        }
        touch
    }

    /// Shape(): the swept generating shape (null when the kind does not sweep it).
    pub fn shape(&mut self) -> Result<Shape> {
        let (g, d) = (self.core.gen_shape.clone(), self.core.dir_wire);
        if self.kind.has_shape(&self.core, &g, &d) {
            self.shape_of(&g, &d)
        } else {
            Ok(Shape::default())
        }
    }

    /// Shape(aGenS): the sweep of a sub-shape of the generating shape.
    pub fn shape_gen(&mut self, gen: &Shape) -> Result<Shape> {
        let d = self.core.dir_wire;
        if self.core.gen_tool.find_index(gen) != 0 && self.kind.has_shape(&self.core, gen, &d) {
            self.shape_of(gen, &d)
        } else {
            Ok(Shape::default())
        }
    }

    /// FirstShape(aGenS)
    pub fn first_shape(&mut self, gen: &Shape) -> Result<Shape> {
        if self.core.dir_tool.has_first_vertex() {
            let v = self.core.dir_tool.first_vertex()?;
            if self.kind.has_shape(&self.core, gen, &v) {
                return self.shape_of(gen, &v);
            }
        }
        Ok(Shape::default())
    }

    /// LastShape(aGenS)
    pub fn last_shape(&mut self, gen: &Shape) -> Result<Shape> {
        if self.core.dir_tool.has_last_vertex() {
            let v = self.core.dir_tool.last_vertex()?;
            if self.kind.has_shape(&self.core, gen, &v) {
                return self.shape_of(gen, &v);
            }
        }
        Ok(Shape::default())
    }

    /// BRepSweep_NumLinearRegularSweep::Shape(aGenS, aDirS)
    pub fn shape_of(&mut self, gen: &Shape, dir: &NumShape) -> Result<Shape> {
        let ig = self.core.gen_index(gen)?;
        let id = self.core.dir_tool.index(dir);
        if !self.core.is_built(ig, id) {
            match dir.typ {
                ShapeEnum::Vertex => self.build_on_vertex(gen, dir, ig, id)?,
                ShapeEnum::Edge => self.build_on_edge(gen, dir, ig, id)?,
                _ => return Err(Error::NotImplemented("BRepSweep_NumLinearRegularSweep: directing wire")),
            }
            self.core.set_built(ig, id);
        }
        let s = self.core.shape_at(ig, id).clone();
        if matches!(s.shape_type(), ShapeEnum::Wire | ShapeEnum::Shell) {
            s.set_closed(tool::is_closed(&s));
        }
        Ok(s)
    }

    fn build_on_vertex(&mut self, gen: &Shape, dir: &NumShape, ig: usize, id: usize) -> Result<()> {
        let gtype = gen.shape_type();
        let ns = match gtype {
            ShapeEnum::Vertex => self.kind.make_empty_vertex(&mut self.core, gen, dir)?,
            ShapeEnum::Edge => self.kind.make_empty_generating_edge(&mut self.core, gen, dir)?,
            ShapeEnum::Wire => Builder.make_wire().into_shape(),
            ShapeEnum::Face => self.kind.make_empty_face(&mut self.core, gen, dir)?,
            ShapeEnum::Shell => Builder.make_shell().into_shape(),
            ShapeEnum::Compound => Builder.make_compound().into_shape(),
            ShapeEnum::Solid | ShapeEnum::CompSolid => return Err(Error::NoSuchObject("Solids are not Processed")),
            _ => return Err(Error::NoSuchObject("Unknown Shape")),
        };
        self.core.set_shape(ig, id, ns);
        let b_gen = gen.oriented(Orientation::Forward);
        for sub in children(&b_gen) {
            let or = sub.orientation();
            if !self.kind.has_shape(&self.core, &sub, dir) {
                continue;
            }
            let new_shape = self.shape_of(&sub, dir)?;
            let i_new_g = self.core.gen_index(&sub)?;
            let me = self.core.shape_at(ig, id).clone();
            if !self.kind.ggd_shape_is_to_add(&self.core, &me, &new_shape, gen, &sub, dir)? {
                continue;
            }
            add_oriented(&me, &new_shape, or)?;
            self.core.set_used(i_new_g, id);
            let st = sub.shape_type();
            if gtype == ShapeEnum::Face {
                match st {
                    ShapeEnum::Vertex => self.kind.set_parameters(&self.core, &me, &new_shape, gen, &sub, dir)?,
                    ShapeEnum::Edge => self.kind.set_pcurve(&self.core, &me, &new_shape, gen, &sub, dir, or)?,
                    ShapeEnum::Wire => {
                        let c_gen = sub.oriented(Orientation::Forward);
                        for subsub in children(&c_gen) {
                            let pr = subsub.orientation();
                            if self.kind.has_shape(&self.core, &subsub, dir) {
                                let ne = self.shape_of(&subsub, dir)?;
                                self.kind.set_pcurve(&self.core, &me, &ne, gen, &subsub, dir, pr)?;
                            }
                        }
                    }
                    _ => {}
                }
            } else if gtype == ShapeEnum::Edge {
                self.kind.set_generating_parameter(&self.core, &me, &new_shape, &b_gen, &sub, dir)?;
            }
        }
        Ok(())
    }

    fn build_on_edge(&mut self, gen: &Shape, dir: &NumShape, ig: usize, id: usize) -> Result<()> {
        let gtype = gen.shape_type();
        let mut new_wire = Shape::default();
        let mut new_shell = Shape::default();
        let mut wire_seq: Vec<Shape> = Vec::new();
        let mut sepwires = false;
        let ns = match gtype {
            ShapeEnum::Vertex => self.kind.make_empty_directing_edge(&mut self.core, gen, dir)?,
            ShapeEnum::Edge => {
                new_wire = Builder.make_wire().into_shape();
                self.kind.make_empty_face(&mut self.core, gen, dir)?
            }
            ShapeEnum::Wire => Builder.make_shell().into_shape(),
            ShapeEnum::Face => {
                new_shell = Builder.make_shell().into_shape();
                Builder.make_solid().into_shape()
            }
            ShapeEnum::Shell => Builder.make_compsolid().into_shape(),
            ShapeEnum::Compound => Builder.make_compound().into_shape(),
            ShapeEnum::Solid | ShapeEnum::CompSolid => return Err(Error::NoSuchObject("Solids are not Processed")),
            _ => return Err(Error::NoSuchObject("Unknown Shape")),
        };
        self.core.set_shape(ig, id, ns);
        let me = self.core.shape_at(ig, id).clone();
        let b_gen = gen.oriented(Orientation::Forward);
        for sub in children(&b_gen) {
            if !self.kind.has_shape(&self.core, &sub, dir) {
                continue;
            }
            let new_shape = self.shape_of(&sub, dir)?;
            let i_new_g = self.core.gen_index(&sub)?;
            if !self.kind.ggd_shape_is_to_add(&self.core, &me, &new_shape, gen, &sub, dir)? {
                continue;
            }
            let st = sub.shape_type();
            let or = sub.orientation();
            match gtype {
                ShapeEnum::Edge => {
                    if self.kind.separated_wires(&self.core, &me, &new_shape, gen, &sub, dir)? {
                        sepwires = true;
                        let wi = Builder.make_wire().into_shape();
                        add_oriented(&wi, &new_shape, or)?;
                        self.core.set_used(i_new_g, id);
                        wi.set_closed(tool::is_closed(&wi));
                        wire_seq.push(wi);
                    } else {
                        add_oriented(&new_wire, &new_shape, or)?;
                        self.core.set_used(i_new_g, id);
                    }
                    self.kind.set_directing_pcurve(&self.core, &me, &new_shape, &b_gen, &sub, dir, or)?;
                }
                ShapeEnum::Wire => {
                    add_oriented(&me, &new_shape, or)?;
                    self.core.set_used(i_new_g, id);
                }
                ShapeEnum::Face => {
                    if st == ShapeEnum::Wire {
                        for lt in children_raw(&new_shape) {
                            add_oriented(&new_shell, &lt, lt.orientation().compose(or))?;
                        }
                    } else if st == ShapeEnum::Edge {
                        add_oriented(&new_shell, &new_shape, or)?;
                        self.core.set_used(i_new_g, id);
                    }
                }
                ShapeEnum::Shell | ShapeEnum::Compound => {
                    add_oriented(&me, &new_shape, Orientation::Forward)?;
                    self.core.set_used(i_new_g, id);
                }
                _ => {
                    add_oriented(&me, &new_shape, or)?;
                    self.core.set_used(i_new_g, id);
                }
            }
        }
        for (sub_dir, kor) in num_iter(dir) {
            if !self.kind.has_shape(&self.core, gen, &sub_dir) {
                continue;
            }
            let new_shape = self.shape_of(gen, &sub_dir)?;
            let i_new_d = self.core.dir_tool.index(&sub_dir);
            if !self.kind.gdd_shape_is_to_add(&self.core, &me, &new_shape, gen, dir, &sub_dir)? {
                continue;
            }
            match gtype {
                ShapeEnum::Edge => {
                    let or = kor.reverse();
                    add_oriented(&new_wire, &new_shape, or)?;
                    self.core.set_used(ig, i_new_d);
                    self.kind.set_generating_pcurve(&self.core, &me, &new_shape, gen, dir, &sub_dir, or)?;
                }
                ShapeEnum::Vertex => {
                    add_oriented(&me, &new_shape, kor)?;
                    self.core.set_used(ig, i_new_d);
                    self.kind.set_directing_parameter(&self.core, &me, &new_shape, gen, dir, &sub_dir)?;
                }
                ShapeEnum::Face => {
                    add_oriented(&new_shell, &new_shape, kor)?;
                    self.core.set_used(ig, i_new_d);
                }
                _ => {}
            }
        }
        match gtype {
            ShapeEnum::Edge => {
                if sepwires {
                    for w in &wire_seq {
                        Builder.add(&me, w)?;
                    }
                } else {
                    new_wire.set_closed(tool::is_closed(&new_wire));
                    Builder.add(&me, &new_wire)?;
                }
                self.core.set_built(ig, id);
                self.set_continuity(gen, dir)?;
            }
            ShapeEnum::Wire => self.set_continuity(gen, dir)?,
            ShapeEnum::Face => {
                new_shell.set_closed(tool::is_closed(&new_shell));
                let temp = self.kind.split_shell(&new_shell)?;
                let shell_ori = self.kind.direct_solid(&self.core, gen, dir)?;
                let parts = children_raw(&temp);
                if parts.len() > 1 {
                    for p in &parts {
                        add_oriented(&me, p, shell_ori)?;
                    }
                } else {
                    add_oriented(&me, &new_shell, shell_ori)?;
                }
            }
            _ => {}
        }
        Ok(())
    }

    /// BRepSweep_Trsf::SetContinuity
    fn set_continuity(&mut self, gen: &Shape, dir: &NumShape) -> Result<()> {
        let tl = precision::confusion();
        let ta = 0.00175;
        match gen.shape_type() {
            ShapeEnum::Edge => {
                if !self.kind.has_shape(&self.core, gen, dir) {
                    return Ok(());
                }
                let e = as_edge(gen);
                let (d, f) = top_exp::vertices(&e, false);
                if d.is_same(&f) {
                    let tol3d = tl.max(2. * tool::tolerance_vertex(&d));
                    let ud = tool::parameter(&d, &e)?;
                    let uf = tool::parameter(&f, &e)?;
                    let cont = continuity(&e, &e, ud, uf, tol3d, ta)?;
                    if cont >= Continuity::G1 {
                        let e_wnt = as_edge(&self.shape_of(&d, dir)?);
                        let f_wnt = as_face(&self.shape_of(gen, dir)?);
                        Builder.continuity_faces(&e_wnt, &f_wnt, &f_wnt, cont)?;
                    }
                }
                if dir.closed {
                    let dirv = self.core.dir_tool.shape(2);
                    let a = self.shape_of(gen, dir)?;
                    let b = self.shape_of(gen, &dirv)?;
                    if self.kind.gdd_shape_is_to_add(&self.core, &a, &b, gen, dir, &dirv)? {
                        let (c, _, _, _) = tool::curve(&e);
                        let c = c.ok_or(Error::Domain("BRepSweep_Trsf::SetContinuity: no 3D curve"))?;
                        let cont = c.continuity();
                        if cont >= Continuity::G1 {
                            let e_wnt = as_edge(&b);
                            let f_wnt = as_face(&a);
                            Builder.continuity_faces(&e_wnt, &f_wnt, &f_wnt, cont)?;
                        }
                    }
                }
            }
            ShapeEnum::Wire => {
                let mut m = occt_topo::IndexedDataMapOfShapeListOfShape::new();
                top_exp::map_shapes_and_ancestors(gen, ShapeEnum::Vertex, ShapeEnum::Edge, &mut m);
                for i in 1..=m.extent() {
                    let v = as_vertex(m.find_key(i));
                    let list = m.find_from_index(i).clone();
                    for j in 0..list.len() {
                        for k in j + 1..list.len() {
                            let e1 = as_edge(&list[j]);
                            let e2 = as_edge(&list[k]);
                            if !e1.is_same(&e2) && self.kind.has_shape(&self.core, &e1, dir) && self.kind.has_shape(&self.core, &e2, dir)
                            {
                                let u1 = tool::parameter(&v, &e1)?;
                                let u2 = tool::parameter(&v, &e2)?;
                                let tol3d = tl.max(2. * tool::tolerance_vertex(&v));
                                let cont = continuity(&e1, &e2, u1, u2, tol3d, ta)?;
                                if cont >= Continuity::G1 {
                                    let e_wnt = as_edge(&self.shape_of(&v, dir)?);
                                    let f1 = as_face(&self.shape_of(&e1, dir)?);
                                    let f2 = as_face(&self.shape_of(&e2, dir)?);
                                    Builder.continuity_faces(&e_wnt, &f1, &f2, cont)?;
                                }
                            }
                        }
                    }
                }
            }
            _ => {}
        }
        Ok(())
    }

    /// IsUsed(aGenS)
    pub fn is_used(&self, gen: &Shape) -> bool {
        let ig = self.core.gen_tool.find_index(gen);
        if ig == 0 {
            return false;
        }
        let nd = self.core.nd;
        let (mut is_built, mut is_used) = (false, false);
        for j in 2..=nd {
            is_built = is_built || self.core.is_built(ig, j);
            is_used = is_used || self.core.is_used(ig, j);
        }
        let closed = self.core.dir_wire.closed;
        if is_used {
            if gen.shape_type() == ShapeEnum::Vertex && self.kind.is_invariant(&self.core, gen) {
                return self.core.is_used(ig, 1) || !closed;
            }
            return true;
        }
        if is_built {
            let not_swept = !self.kind.has_shape(&self.core, gen, &self.core.dir_wire);
            if !closed && (not_swept || (gen.shape_type() == ShapeEnum::Vertex && !self.core.is_built(ig, 1))) {
                return true;
            }
        }
        is_used
    }

    /// GenIsUsed(aGenS)
    pub fn gen_is_used(&self, gen: &Shape) -> bool {
        match self.core.gen_tool.find_index(gen) {
            0 => false,
            1 => self.core.is_built(1, 1),
            ig => self.core.is_built(ig, 1) && self.core.is_used(ig, 1),
        }
    }
}

/// BRepSweep_Iterator: children with cumulated orientation and location (same as [`children`]).
fn children_raw(s: &Shape) -> Vec<Shape> {
    children(s)
}

// ---------------------------------------------------------------------------------------------------------------
// BRepAdaptor_Curve + BRepLProp_CLProps + BRepLProp::Continuity, as far as SetContinuity needs them.

/// BRepAdaptor_Curve on an edge with a 3D curve: the GeomAdaptor_Curve on [First, Last] and the curve's location.
struct EdgeCurve {
    c: GeomAdaptorCurve,
    trsf: Option<occt_gp::Trsf>,
    edge: Edge,
}

impl EdgeCurve {
    fn new(e: &Edge) -> Result<EdgeCurve> {
        let (c, l, f, la) = tool::curve(e);
        let c = c.ok_or(Error::NotImplemented("BRepAdaptor_Curve on a curve on surface"))?;
        let ga = GeomAdaptorCurve::with_bounds(&c, f, la)?;
        let trsf = if l.is_identity() { None } else { Some(*l.transformation()) };
        Ok(EdgeCurve { c: ga, trsf, edge: e.clone() })
    }
    fn tp(&self, mut p: Pnt) -> Pnt {
        if let Some(t) = &self.trsf {
            p.transform(t);
        }
        p
    }
    fn tv(&self, mut v: Vec3) -> Vec3 {
        if let Some(t) = &self.trsf {
            v.transform(t);
        }
        v
    }
}

/// GeomLProp_CLPropsBase on a BRepAdaptor_Curve (LProp_CurveUtils): the derivatives up to the order asked.
struct CLProps<'a> {
    c: &'a EdgeCurve,
    u: f64,
    order: i32,
    lin_tol: f64,
    pnt: Pnt,
    d: [Vec3; 3],
    /// LProp_Status: None undecided, Some(true) defined, Some(false) undefined.
    tan: Option<bool>,
    sig: i32,
}

impl<'a> CLProps<'a> {
    fn new(c: &'a EdgeCurve, u: f64, n: i32, lin_tol: f64) -> Result<CLProps<'a>> {
        let mut p = CLProps { c, u, order: n, lin_tol, pnt: Pnt::default(), d: [Vec3::default(); 3], tan: None, sig: 0 };
        p.eval()?;
        Ok(p)
    }
    fn eval(&mut self) -> Result<()> {
        let c = &self.c.c;
        match self.order {
            0 => self.pnt = self.c.tp(c.d0(self.u)?),
            1 => {
                let r = c.d1(self.u)?;
                self.pnt = self.c.tp(r.p);
                self.d[0] = self.c.tv(r.d1);
            }
            2 => {
                let r = c.d2(self.u)?;
                self.pnt = self.c.tp(r.p);
                self.d[0] = self.c.tv(r.d1);
                self.d[1] = self.c.tv(r.d2);
            }
            _ => {
                let r = c.d3(self.u)?;
                self.pnt = self.c.tp(r.p);
                self.d[0] = self.c.tv(r.d1);
                self.d[1] = self.c.tv(r.d2);
                self.d[2] = self.c.tv(r.d3);
            }
        }
        Ok(())
    }
    fn deriv(&mut self, k: i32) -> Result<Vec3> {
        if self.order < k {
            self.order = k;
            self.eval()?;
        }
        Ok(self.d[k as usize - 1])
    }
    fn is_tangent_defined(&mut self) -> Result<bool> {
        if let Some(t) = self.tan {
            return Ok(t);
        }
        let tol_sq = self.lin_tol * self.lin_tol;
        for k in 1..=3 {
            // myCN is 4 for a curve: every order up to 3 is tried.
            let v = self.deriv(k)?;
            if v.square_magnitude() > tol_sq {
                self.sig = k;
                self.tan = Some(true);
                return Ok(true);
            }
        }
        self.tan = Some(false);
        Ok(false)
    }
    /// Tangent (ComputeTangent)
    fn tangent(&mut self) -> Result<Dir> {
        if !self.is_tangent_defined()? {
            return Err(Error::Domain("LProp_NotDefined"));
        }
        if self.sig == 1 {
            return Ok(Dir::from_vec(self.d[0])?);
        }
        let usup = self.c.c.last_parameter();
        let uinf = self.c.c.first_parameter();
        let du = if usup >= precision::REAL_LAST || uinf <= precision::REAL_FIRST { 0.0 } else { usup - uinf };
        let delta = (du * 1.0e-3).max(1.0e-7);
        let mut v = self.d[self.sig as usize - 1];
        let other = if self.u - uinf < delta { self.u + delta } else { self.u - delta };
        let p1 = self.c.tp(self.c.c.d0(self.u.min(other))?);
        let p2 = self.c.tp(self.c.c.d0(self.u.max(other))?);
        let chord = Vec3::from_points(&p1, &p2);
        if v.dot(&chord) < 0.0 {
            v = v.reversed();
        }
        Ok(Dir::from_vec(v)?)
    }
}

fn nb_derivatives(c: Continuity) -> i32 {
    match c.as_i32() {
        x if x >= 5 => 3,
        4 => 2,
        2 => 1,
        _ => 0,
    }
}

/// BRepLProp::Continuity(C1, C2, u1, u2, tl, ta) on two edges with 3D curves. Err("Courbes non jointives") when the
/// points differ, as OCCT throws.
pub fn continuity(e1: &Edge, e2: &Edge, u1: f64, u2: f64, tl: f64, ta: f64) -> Result<Continuity> {
    let c1 = EdgeCurve::new(e1)?;
    let c2 = EdgeCurve::new(e2)?;
    let mut cont = Continuity::C0;
    let mut fini = false;
    let n1 = nb_derivatives(c1.c.continuity()?);
    let n2 = nb_derivatives(c2.c.continuity()?);
    let mut clp1 = CLProps::new(&c1, u1, n1, tl)?;
    let mut clp2 = CLProps::new(&c2, u2, n2, tl)?;
    if !clp1.pnt.is_equal(&clp2.pnt, tl) {
        return Err(Error::Construction("Courbes non jointives"));
    }
    let min = n1.min(n2);
    if min >= 1 {
        let mut d1 = clp1.deriv(1)?;
        let mut d2 = clp2.deriv(1)?;
        if c1.edge.orientation() == Orientation::Reversed {
            d1 = d1.reversed();
        }
        if c2.edge.orientation() == Orientation::Reversed {
            d2 = d2.reversed();
        }
        if d1.is_equal(&d2, tl, ta)? {
            cont = Continuity::C1;
        } else if clp1.is_tangent_defined()? && clp2.is_tangent_defined()? {
            let mut dir1 = clp1.tangent()?;
            let mut dir2 = clp2.tangent()?;
            if c1.edge.orientation() == Orientation::Reversed {
                dir1 = dir1.reversed();
            }
            if c2.edge.orientation() == Orientation::Reversed {
                dir2 = dir2.reversed();
            }
            if dir1.is_equal(&dir2, ta) {
                cont = Continuity::G1;
            }
            fini = true;
        } else {
            fini = true;
        }
    }
    if min >= 2 && !fini {
        let d1 = clp1.deriv(2)?;
        let d2 = clp2.deriv(2)?;
        if d1.is_equal(&d2, tl, ta)? {
            cont = Continuity::C2;
        }
    }
    if e1.is_same(e2) && c1.c.is_periodic()? && cont >= Continuity::G1 {
        cont = Continuity::CN;
    }
    Ok(cont)
}

/// BRepTools::IsReallyClosed(E, F): closed on the face and found twice in it.
pub fn is_really_closed(e: &Edge, f: &Face) -> bool {
    if !tool::is_closed_on_face(e, f) {
        return false;
    }
    let mut n = 0;
    let mut ex = top_exp::Explorer::find(f, ShapeEnum::Edge);
    while ex.more() {
        if ex.current().is_same(e) {
            n += 1;
        }
        ex.next();
    }
    n == 2
}

/// BRepLib::BuildCurves3d(S) as far as the port goes: a no-op on edges that have a 3D curve and on degenerated
/// edges; Err where OCCT would compute a 3D curve (SameRange, GeomLib::To3d, GeomLib::BuildCurve3d not ported).
pub fn build_curves_3d(s: &Shape) -> Result<()> {
    let mut seen = occt_topo::MapOfShape::new();
    let mut ex = top_exp::Explorer::find(s, ShapeEnum::Edge);
    while ex.more() {
        let e = as_edge(ex.current());
        if seen.add(&e) && tool::curve(&e).0.is_none() {
            if !check_same_range(&e, precision::confusion()) {
                same_range(&e)?;
            }
            if !tool::degenerated(&e) {
                return Err(Error::NotImplemented("BRepLib::BuildCurve3d"));
            }
            // A degenerated edge whose pcurve is on a plane would get a 3D curve by GeomLib::To3d.
            let mut i = 1;
            while let Some((_, Some(surf), ..)) = tool::curve_on_surface_index(&e, i) {
                if matches!(&*surf, occt_geom::Surface::Plane(_))
                    || matches!(&*surf, occt_geom::Surface::RectangularTrimmed(t) if matches!(&**t.basis_surface(), occt_geom::Surface::Plane(_)))
                {
                    return Err(Error::NotImplemented("GeomLib::To3d"));
                }
                i += 1;
            }
        }
        ex.next();
    }
    Ok(())
}

/// BRepLib::SameRange(E, Tol) on an edge without a 3D curve whose pcurves share one range (the null 3D curve
/// representation of a degenerated edge then takes that range). Err where GeomLib::SameRange would reparametrize a
/// pcurve (not ported).
fn same_range(e: &Edge) -> Result<()> {
    let (c, _, mut cf, mut cl) = tool::curve(e);
    let mut first_time = c.is_none();
    if first_time {
        cf = 0.;
        cl = 0.;
    }
    {
        let ts = e.tshape().ok_or(Error::Domain("BRepLib::SameRange: null edge"))?;
        let te = ts.edge_data().ok_or(Error::Domain("BRepLib::SameRange: not an edge"))?;
        for cr in te.curves.iter() {
            if !cr.is_gcurve() || !cr.is_curve_on_surface() {
                continue;
            }
            let (f, l) = cr.range();
            if first_time {
                cf = f;
                cl = l;
                first_time = false;
            }
            if (f - cf).abs() > precision::confusion() || (l - cl).abs() > precision::confusion() {
                return Err(Error::NotImplemented("GeomLib::SameRange"));
            }
        }
    }
    Builder.range(e, cf, cl, false)?;
    Builder.same_range(e, true)?;
    Ok(())
}

/// BRepLib::CheckSameRange(E, Tol): every geometric representation has the same range.
fn check_same_range(e: &Edge, tol: f64) -> bool {
    let Some(ts) = e.tshape() else { return true };
    let Some(te) = ts.edge_data() else { return true };
    let mut first: Option<(f64, f64)> = None;
    for cr in te.curves.iter() {
        if !cr.is_gcurve() {
            continue;
        }
        let (f, l) = cr.range();
        match first {
            None => first = Some((f, l)),
            Some((cf, cl)) => {
                if !((cf - f).abs() <= tol && (cl - l).abs() <= tol) {
                    return false;
                }
            }
        }
    }
    true
}
