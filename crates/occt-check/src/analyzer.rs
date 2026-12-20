//! BRepCheck_Analyzer: one result per sub-shape, the checks in context, and IsValid.
//!
//! Port of BRepCheck_Analyzer.cxx, run single-threaded (OCCT's sequential mode). The map of results is an
//! NCollection_IndexedDataMap<TopoDS_Shape, Result> with the default hasher, so it is keyed by IsEqual: a shape met
//! with two orientations (a seam edge, an edge shared by two faces) has two results. Put fills it depth first in
//! TopoDS_Iterator order, constructing every result (each one runs its Minimum); Perform then walks it in that
//! order and runs the checks in context, turning an OCCT exception into CheckFail exactly where OCCT catches.

use std::collections::HashMap;

use crate::edge::EdgeCheck;
use crate::error::{Error, Result};
use crate::face::FaceCheck;
use crate::result::ResultBase;
use crate::shell::ShellCheck;
use crate::solid::SolidCheck;
use crate::status::Status;
use crate::vertex::VertexCheck;
use crate::wire::WireCheck;
use occt_topo::top_tools::MapOfShape;
use occt_topo::topods::Iterator as TIterator;
use occt_topo::{Edge, Explorer, Face, Shape, ShapeEnum, Shell, Solid, Vertex, Wire};

/// A BRepCheck_Result of any kind.
#[derive(Clone)]
pub enum CheckResult {
    Vertex(VertexCheck),
    Edge(EdgeCheck),
    Wire(WireCheck),
    Face(FaceCheck),
    Shell(ShellCheck),
    Solid(SolidCheck),
}

impl CheckResult {
    pub fn base(&self) -> &ResultBase {
        match self {
            CheckResult::Vertex(r) => &r.base,
            CheckResult::Edge(r) => &r.base,
            CheckResult::Wire(r) => &r.base,
            CheckResult::Face(r) => &r.base,
            CheckResult::Shell(r) => &r.base,
            CheckResult::Solid(r) => &r.base,
        }
    }
    fn base_mut(&mut self) -> &mut ResultBase {
        match self {
            CheckResult::Vertex(r) => &mut r.base,
            CheckResult::Edge(r) => &mut r.base,
            CheckResult::Wire(r) => &mut r.base,
            CheckResult::Face(r) => &mut r.base,
            CheckResult::Shell(r) => &mut r.base,
            CheckResult::Solid(r) => &mut r.base,
        }
    }
    /// Status(): the shape's own list.
    pub fn status(&self) -> &[Status] {
        self.base().status()
    }
    /// InContext(S)
    pub fn in_context(&mut self, s: &Shape) -> Result<()> {
        match self {
            CheckResult::Vertex(r) => r.in_context(s),
            CheckResult::Edge(r) => r.in_context(s),
            CheckResult::Wire(r) => r.in_context(s),
            CheckResult::Face(r) => r.in_context(s),
            CheckResult::Shell(r) => r.in_context(s),
            CheckResult::Solid(r) => r.in_context(s),
        }
    }
    /// SetFailStatus(S)
    pub fn set_fail_status(&mut self, s: &Shape) {
        self.base_mut().set_fail_status(s);
    }
}

/// BRepCheck_Analyzer
pub struct Analyzer {
    shape: Shape,
    keys: Vec<Shape>,
    results: Vec<Option<CheckResult>>,
    /// (TShape address, orientation) -> indices, for the IsEqual lookups.
    index: HashMap<(usize, u8), Vec<usize>>,
    geom_controls: bool,
    is_exact: bool,
}

fn key_of(s: &Shape) -> (usize, u8) {
    (s.tshape_addr(), s.orientation() as u8)
}

/// Run `f`; an OCCT exception (`Error::Failure`) becomes `Ok(false)`, a port gap is returned.
fn catch(r: Result<()>) -> Result<bool> {
    match r {
        Ok(()) => Ok(true),
        Err(Error::Failure(_)) => Ok(false),
        Err(e) => Err(e),
    }
}

impl Analyzer {
    /// BRepCheck_Analyzer(S, GeomControls = true, isParallel = false, isExact = false).
    ///
    /// `Err(Failure)` where OCCT's constructor throws (a null shape, an exception in a result's Minimum);
    /// `Err(NotImplemented)` where the port cannot follow OCCT.
    pub fn new(s: &Shape, geom_controls: bool) -> Result<Analyzer> {
        Self::with_options(s, geom_controls, false)
    }

    /// With SetExactMethod (the exact method is not ported: an edge check that needs it is `NotImplemented`).
    pub fn with_options(s: &Shape, geom_controls: bool, is_exact: bool) -> Result<Analyzer> {
        if s.is_null() {
            return Err(Error::Failure("Standard_NullObject: BRepCheck_Analyzer::Init() - NULL shape"));
        }
        let mut a = Analyzer {
            shape: s.clone(),
            keys: Vec::new(),
            results: Vec::new(),
            index: HashMap::new(),
            geom_controls,
            is_exact,
        };
        a.put(s)?;
        a.perform()?;
        Ok(a)
    }

    /// The analyzed shape.
    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    /// FindIndex with IsEqual (0 when absent).
    pub fn find_index(&self, s: &Shape) -> usize {
        self.index
            .get(&key_of(s))
            .and_then(|v| v.iter().find(|&&i| self.keys[i].is_equal(s)))
            .map_or(0, |&i| i + 1)
    }

    /// The number of entries of the map.
    pub fn extent(&self) -> usize {
        self.keys.len()
    }
    /// FindKey(i), 1-based.
    pub fn find_key(&self, i: usize) -> &Shape {
        &self.keys[i - 1]
    }
    /// The result of entry i (1-based); None for compounds and compsolids.
    pub fn result_at(&self, i: usize) -> Option<&CheckResult> {
        self.results[i - 1].as_ref()
    }
    /// Result(S)
    pub fn result(&self, s: &Shape) -> Option<&CheckResult> {
        match self.find_index(s) {
            0 => None,
            i => self.results[i - 1].as_ref(),
        }
    }

    fn put(&mut self, s: &Shape) -> Result<()> {
        if self.find_index(s) != 0 {
            return Ok(());
        }
        let hr = match s.shape_type() {
            ShapeEnum::Vertex => Some(CheckResult::Vertex(VertexCheck::new(&Vertex::from_shape_unchecked(s.clone())))),
            ShapeEnum::Edge => {
                let mut r = EdgeCheck::new(&Edge::from_shape_unchecked(s.clone()))?;
                r.set_geometric_controls(self.geom_controls);
                r.set_exact_method(self.is_exact);
                Some(CheckResult::Edge(r))
            }
            ShapeEnum::Wire => {
                let mut r = WireCheck::new(&Wire::from_shape_unchecked(s.clone()));
                r.set_geometric_controls(self.geom_controls);
                Some(CheckResult::Wire(r))
            }
            ShapeEnum::Face => {
                let mut r = FaceCheck::new(&Face::from_shape_unchecked(s.clone()));
                r.set_geometric_controls(self.geom_controls);
                Some(CheckResult::Face(r))
            }
            ShapeEnum::Shell => Some(CheckResult::Shell(ShellCheck::new(&Shell::from_shape_unchecked(s.clone())))),
            ShapeEnum::Solid => Some(CheckResult::Solid(SolidCheck::new(&Solid::from_shape_unchecked(s.clone()))?)),
            _ => None,
        };
        self.index.entry(key_of(s)).or_default().push(self.keys.len());
        self.keys.push(s.clone());
        self.results.push(hr);
        let mut it = TIterator::of(s);
        while it.more() {
            let c = it.value().clone();
            it.next();
            self.put(&c)?;
        }
        Ok(())
    }

    fn idx(&self, s: &Shape) -> Result<usize> {
        match self.find_index(s) {
            0 => Err(Error::NotImplemented("undefined behaviour in OCCT: FindFromKey on a shape not in the map")),
            i => Ok(i - 1),
        }
    }

    fn res(&mut self, i: usize) -> Result<&mut CheckResult> {
        self.results[i]
            .as_mut()
            .ok_or(Error::NotImplemented("undefined behaviour in OCCT: null result in the analyzer"))
    }

    fn perform(&mut self) -> Result<()> {
        for n in 0..self.keys.len() {
            let s = self.keys[n].clone();
            match s.shape_type() {
                ShapeEnum::Edge => self.perform_edge(n, &s)?,
                ShapeEnum::Face => self.perform_face(n, &s)?,
                ShapeEnum::Solid => {
                    let mut exp = Explorer::find(&s, ShapeEnum::Shell);
                    while exp.more() {
                        let sh = exp.current().clone();
                        exp.next();
                        let i = self.idx(&sh)?;
                        if !catch(self.res(i)?.in_context(&s))? {
                            self.res(n)?.set_fail_status(&s);
                            let r = self.res(i)?;
                            r.set_fail_status(&sh);
                            r.set_fail_status(&s);
                        }
                    }
                }
                _ => {}
            }
        }
        Ok(())
    }

    fn perform_edge(&mut self, n: usize, s: &Shape) -> Result<()> {
        // CheckPolygonOnTriangulation: always NoError without triangulations (occt-topo keeps none).
        let mut maps = MapOfShape::new();
        let mut exp = Explorer::find(s, ShapeEnum::Vertex);
        while exp.more() {
            let v = exp.current().clone();
            exp.next();
            let i = self.idx(&v)?;
            if maps.add(&v) && !catch(self.res(i)?.in_context(s))? {
                self.res(n)?.set_fail_status(s);
                let r = self.res(i)?;
                r.set_fail_status(&v);
                r.set_fail_status(s);
            }
        }
        Ok(())
    }

    fn perform_face(&mut self, n: usize, s: &Shape) -> Result<()> {
        let mut maps = MapOfShape::new();
        let mut exp = Explorer::find(s, ShapeEnum::Vertex);
        while exp.more() {
            let v = exp.current().clone();
            exp.next();
            let i = self.idx(&v)?;
            if maps.add(&v) && !catch(self.res(i)?.in_context(s))? {
                self.res(n)?.set_fail_status(s);
                let r = self.res(i)?;
                r.set_fail_status(&v);
                r.set_fail_status(s);
            }
        }
        let mut performwire = true;
        maps.clear();
        let mut exp = Explorer::find(s, ShapeEnum::Edge);
        while exp.more() {
            let e = exp.current().clone();
            exp.next();
            let i = self.idx(&e)?;
            if !maps.add(&e) {
                continue;
            }
            if catch(self.res(i)?.in_context(s))? {
                if performwire {
                    if let Some(l) = self.res(i)?.base().status_on_shape(s) {
                        if l.iter().any(|st| {
                            matches!(
                                st,
                                Status::NoCurveOnSurface
                                    | Status::InvalidCurveOnSurface
                                    | Status::InvalidRange
                                    | Status::InvalidCurveOnClosedSurface
                            )
                        }) {
                            performwire = false;
                        }
                    }
                }
            } else {
                self.res(n)?.set_fail_status(s);
                let r = self.res(i)?;
                r.set_fail_status(&e);
                r.set_fail_status(s);
            }
        }
        let mut orientofwires = performwire;
        let mut exp = Explorer::find(s, ShapeEnum::Wire);
        while exp.more() {
            let w = exp.current().clone();
            exp.next();
            let i = self.idx(&w)?;
            if catch(self.res(i)?.in_context(s))? {
                if orientofwires {
                    if let Some(l) = self.res(i)?.base().status_on_shape(s) {
                        if l.iter().any(|st| *st != Status::NoError) {
                            orientofwires = false;
                        }
                    }
                }
            } else {
                self.res(n)?.set_fail_status(s);
                let r = self.res(i)?;
                r.set_fail_status(&w);
                r.set_fail_status(s);
            }
        }
        let r = {
            let CheckResult::Face(fr) = self.res(n)? else { unreachable!() };
            if performwire && orientofwires {
                fr.orientation_of_wires(true).map(|_| ())
            } else {
                fr.set_unorientable();
                Ok(())
            }
        };
        if !catch(r)? {
            self.res(n)?.set_fail_status(s);
            let mut exp = Explorer::find(s, ShapeEnum::Wire);
            while exp.more() {
                let w = exp.current().clone();
                exp.next();
                let i = self.idx(&w)?;
                if self.results[i].is_some() {
                    let r = self.res(i)?;
                    r.set_fail_status(&w);
                    r.set_fail_status(s);
                    self.res(n)?.set_fail_status(&w);
                }
            }
        }
        Ok(())
    }

    /// IsValid(S)
    pub fn is_valid(&self, s: &Shape) -> Result<bool> {
        let i = self.idx(s)?;
        if let Some(r) = &self.results[i] {
            let first = r.status().first().copied().ok_or(Error::NotImplemented(
                "undefined behaviour in OCCT: IsValid on an empty status list",
            ))?;
            if first != Status::NoError {
                return Ok(false);
            }
        }
        let mut it = TIterator::of(s);
        while it.more() {
            if !self.is_valid(it.value())? {
                return Ok(false);
            }
            it.next();
        }
        Ok(match s.shape_type() {
            ShapeEnum::Edge => self.valid_sub(s, ShapeEnum::Vertex)?,
            ShapeEnum::Face => {
                self.valid_sub(s, ShapeEnum::Wire)?
                    && self.valid_sub(s, ShapeEnum::Edge)?
                    && self.valid_sub(s, ShapeEnum::Vertex)?
            }
            ShapeEnum::Solid => self.valid_sub(s, ShapeEnum::Shell)?,
            _ => true,
        })
    }

    /// IsValid() for the analyzed shape.
    pub fn is_valid_shape(&self) -> Result<bool> {
        self.is_valid(&self.shape)
    }

    /// ValidSub(S, SubType), with OCCT's `break` when a sub-shape has no list for S (which ends the whole check
    /// with true).
    fn valid_sub(&self, s: &Shape, sub: ShapeEnum) -> Result<bool> {
        let mut exp = Explorer::find(s, sub);
        while exp.more() {
            let i = self.idx(exp.current())?;
            let r = self.results[i]
                .as_ref()
                .ok_or(Error::NotImplemented("undefined behaviour in OCCT: ValidSub on a null result"))?;
            let ctx = r.base().contexts().find(|(k, _)| k.is_same(s));
            let Some((_, l)) = ctx else { break };
            if l.iter().any(|st| *st != Status::NoError) {
                return Ok(false);
            }
            exp.next();
        }
        Ok(true)
    }
}
