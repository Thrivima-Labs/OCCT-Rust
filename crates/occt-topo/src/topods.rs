//! TopoDS (ModelingData/TKBRep/TopoDS): TopoDS_TShape and its kinds, TopoDS_Shape and the typed shapes
//! (TopoDS_Vertex ... TopoDS_Compound), TopoDS (the casts), TopoDS_Builder, TopoDS_Iterator.
//!
//! Design (docs/occt-topo.md): a `Shape` is `Option<Arc<TShape>>` + `Location` + `Orientation`, like
//! `Handle(TopoDS_TShape)` + `TopLoc_Location` + `TopAbs_Orientation`. A `TShape` is shared by every shape that
//! refers to it, and OCCT mutates it in place through any of them (`TopoDS_Builder::Add` on a shell that is already
//! in a solid changes the solid too), so its parts use interior mutability:
//! - the state word (type + Free/Modified/Checked/Orientable/Closed/Infinite/Convex/Locked) is an `AtomicU16`
//!   accessed with relaxed loads and stores (the same non-atomic read-modify-write OCCT does);
//! - the children are an `RwLock<Arc<Vec<Shape>>>`: an iterator takes a snapshot (one lock and one reference count),
//!   then walks it without locking; `add`/`remove` copy the vector only if a snapshot is alive (`Arc::make_mut`);
//! - the BRep data of vertices, edges and faces (point, curves, surface, tolerances) sit behind an `RwLock`
//!   (module `brep`).
//!
//! Identity is the `Arc` pointer: `is_partner` (same TShape), `is_same` (+ same location), `is_equal`
//! (+ same orientation), exactly OCCT's definitions.

use crate::brep::{TEdge, TFace, TVertex};
use crate::error::{Error, Result};
use crate::top_abs::{Orientation, ShapeEnum};
use crate::top_loc::Location;
use std::collections::HashSet;
use std::ops::{Deref, DerefMut};
use std::sync::atomic::{AtomicU16, AtomicU64, Ordering};
use std::sync::{Arc, RwLock, RwLockReadGuard, RwLockWriteGuard};

const TYPE_MASK: u16 = 0x000F;
const BIT_FREE: u16 = 0x0010;
const BIT_MODIFIED: u16 = 0x0020;
const BIT_CHECKED: u16 = 0x0040;
const BIT_ORIENTABLE: u16 = 0x0080;
const BIT_CLOSED: u16 = 0x0100;
const BIT_INFINITE: u16 = 0x0200;
const BIT_CONVEX: u16 = 0x0400;
const BIT_LOCKED: u16 = 0x0800;
/// The flags that a result made from the shape may depend on; the others are notes about how it is used.
const BITS_OF_SHAPE: u16 = BIT_ORIENTABLE | BIT_CLOSED | BIT_INFINITE | BIT_CONVEX | BIT_LOCKED;

static CHANGES: AtomicU64 = AtomicU64::new(0);

/// How many times shapes have been changed in place so far, all shapes of the program together. Who remembers it with a
/// result can tell later whether the shapes that it was made from are still the same: `Shape::changed_since`.
pub fn changes() -> u64 {
    CHANGES.load(Ordering::Acquire)
}

/// The geometric payload of a TShape: BRep_TVertex, BRep_TEdge, BRep_TFace (the only concrete TopoDS_TVertex /
/// TEdge / TFace kinds in OCCT); the other kinds carry none.
pub(crate) enum TData {
    None,
    Vertex(RwLock<TVertex>),
    Edge(RwLock<TEdge>),
    Face(RwLock<TFace>),
}

/// TopoDS_TShape and its kinds (TopoDS_TWire, TShell, TSolid, TCompSolid, TCompound; BRep_TVertex, TEdge, TFace).
pub struct TShape {
    state: AtomicU16,
    /// The number of its last change in place, counted like `changes`.
    last_change: AtomicU64,
    children: RwLock<Arc<Vec<Shape>>>,
    pub(crate) data: TData,
}

impl TShape {
    fn with(t: ShapeEnum, data: TData) -> Arc<TShape> {
        // TopoDS_TShape(type): Free, Modified, Orientable; then the kinds' constructors: TopoDS_TCompound and
        // TopoDS_TSolid clear Orientable, TopoDS_TVertex sets Closed and Convex.
        let mut state = t as u16 | BIT_FREE | BIT_MODIFIED | BIT_ORIENTABLE;
        match t {
            ShapeEnum::Compound | ShapeEnum::Solid => state &= !BIT_ORIENTABLE,
            ShapeEnum::Vertex => state |= BIT_CLOSED | BIT_CONVEX,
            _ => {}
        }
        Arc::new(TShape {
            state: AtomicU16::new(state),
            last_change: AtomicU64::new(0),
            children: RwLock::new(Arc::new(Vec::new())),
            data,
        })
    }
    /// A new TShape of a kind without geometry (wire, shell, solid, compsolid, compound).
    pub fn new_container(t: ShapeEnum) -> Arc<TShape> {
        assert!(matches!(
            t,
            ShapeEnum::Wire | ShapeEnum::Shell | ShapeEnum::Solid | ShapeEnum::CompSolid | ShapeEnum::Compound
        ));
        TShape::with(t, TData::None)
    }
    /// `new BRep_TVertex()`.
    pub fn new_vertex(v: TVertex) -> Arc<TShape> {
        TShape::with(ShapeEnum::Vertex, TData::Vertex(RwLock::new(v)))
    }
    /// `new BRep_TEdge()`.
    pub fn new_edge(e: TEdge) -> Arc<TShape> {
        TShape::with(ShapeEnum::Edge, TData::Edge(RwLock::new(e)))
    }
    /// `new BRep_TFace()`.
    pub fn new_face(f: TFace) -> Arc<TShape> {
        TShape::with(ShapeEnum::Face, TData::Face(RwLock::new(f)))
    }

    #[inline]
    fn bit(&self, b: u16) -> bool {
        self.state.load(Ordering::Relaxed) & b != 0
    }
    #[inline]
    fn set_bit(&self, b: u16, on: bool) {
        if self.bit(b) == on {
            return;
        }
        // In one step each, so that two threads that set different flags of one shape do not undo each other's.
        if on {
            self.state.fetch_or(b, Ordering::Relaxed);
        } else {
            self.state.fetch_and(!b, Ordering::Relaxed);
        }
        if b & BITS_OF_SHAPE != 0 {
            self.note_change();
        }
    }
    /// To be called when the change has been made: who sees the new number then sees the change too.
    #[inline]
    fn note_change(&self) {
        self.last_change.fetch_max(CHANGES.fetch_add(1, Ordering::AcqRel) + 1, Ordering::AcqRel);
    }
    /// The raw state word (type in bits 0-3, flags in bits 4-11), as TopoDS_TShape::myState.
    #[inline]
    pub fn state_bits(&self) -> u16 {
        self.state.load(Ordering::Relaxed)
    }
    /// TopoDS_TShape::ShapeType
    #[inline]
    pub fn shape_type(&self) -> ShapeEnum {
        ShapeEnum::ALL[(self.state.load(Ordering::Relaxed) & TYPE_MASK) as usize]
    }
    #[inline]
    pub fn free(&self) -> bool {
        self.bit(BIT_FREE)
    }
    #[inline]
    pub fn set_free(&self, v: bool) {
        self.set_bit(BIT_FREE, v)
    }
    #[inline]
    pub fn locked(&self) -> bool {
        self.bit(BIT_LOCKED)
    }
    #[inline]
    pub fn set_locked(&self, v: bool) {
        self.set_bit(BIT_LOCKED, v)
    }
    #[inline]
    pub fn modified(&self) -> bool {
        self.bit(BIT_MODIFIED)
    }
    /// TopoDS_TShape::Modified(bool): setting it also clears Checked.
    #[inline]
    pub fn set_modified(&self, v: bool) {
        self.set_bit(BIT_MODIFIED, v);
        if v {
            self.set_bit(BIT_CHECKED, false);
        }
    }
    #[inline]
    pub fn checked(&self) -> bool {
        self.bit(BIT_CHECKED)
    }
    #[inline]
    pub fn set_checked(&self, v: bool) {
        self.set_bit(BIT_CHECKED, v)
    }
    #[inline]
    pub fn orientable(&self) -> bool {
        self.bit(BIT_ORIENTABLE)
    }
    #[inline]
    pub fn set_orientable(&self, v: bool) {
        self.set_bit(BIT_ORIENTABLE, v)
    }
    #[inline]
    pub fn closed(&self) -> bool {
        self.bit(BIT_CLOSED)
    }
    #[inline]
    pub fn set_closed(&self, v: bool) {
        self.set_bit(BIT_CLOSED, v)
    }
    #[inline]
    pub fn infinite(&self) -> bool {
        self.bit(BIT_INFINITE)
    }
    #[inline]
    pub fn set_infinite(&self, v: bool) {
        self.set_bit(BIT_INFINITE, v)
    }
    #[inline]
    pub fn convex(&self) -> bool {
        self.bit(BIT_CONVEX)
    }
    #[inline]
    pub fn set_convex(&self, v: bool) {
        self.set_bit(BIT_CONVEX, v)
    }
    /// TopoDS_TShape::NbChildren
    #[inline]
    pub fn nb_children(&self) -> usize {
        self.children.read().unwrap().len()
    }
    /// A snapshot of the children (what TopoDS_Iterator walks).
    #[inline]
    pub fn children(&self) -> Arc<Vec<Shape>> {
        self.children.read().unwrap().clone()
    }
    pub(crate) fn children_mut(&self) -> Changing<'_, Arc<Vec<Shape>>> {
        Changing { tshape: self, data: self.children.write().unwrap() }
    }

    /// TopoDS_TShape::EmptyCopy: a new TShape of the same kind without children; BRep kinds copy their geometry as
    /// their EmptyCopy does (BRep_TVertex: point and tolerance; BRep_TEdge: tolerance, GCurve and CurveOn2Surfaces
    /// representations copied, flags; BRep_TFace: surface, location, tolerance; not NaturalRestriction).
    pub fn empty_copy(&self) -> Arc<TShape> {
        match &self.data {
            TData::None => TShape::new_container(self.shape_type()),
            TData::Vertex(v) => TShape::new_vertex(v.read().unwrap().empty_copy()),
            TData::Edge(e) => TShape::new_edge(e.read().unwrap().empty_copy()),
            TData::Face(f) => TShape::new_face(f.read().unwrap().empty_copy()),
        }
    }

    /// The BRep_TVertex data, if this is a vertex.
    pub fn vertex_data(&self) -> Option<RwLockReadGuard<'_, TVertex>> {
        match &self.data {
            TData::Vertex(v) => Some(v.read().unwrap()),
            _ => None,
        }
    }
    pub fn vertex_data_mut(&self) -> Option<Changing<'_, TVertex>> {
        match &self.data {
            TData::Vertex(v) => Some(Changing { tshape: self, data: v.write().unwrap() }),
            _ => None,
        }
    }
    /// The BRep_TEdge data, if this is an edge.
    pub fn edge_data(&self) -> Option<RwLockReadGuard<'_, TEdge>> {
        match &self.data {
            TData::Edge(e) => Some(e.read().unwrap()),
            _ => None,
        }
    }
    pub fn edge_data_mut(&self) -> Option<Changing<'_, TEdge>> {
        match &self.data {
            TData::Edge(e) => {
                let data = e.write().unwrap();
                data.plane_cache.clear();
                Some(Changing { tshape: self, data })
            }
            _ => None,
        }
    }
    /// The BRep_TFace data, if this is a face.
    pub fn face_data(&self) -> Option<RwLockReadGuard<'_, TFace>> {
        match &self.data {
            TData::Face(f) => Some(f.read().unwrap()),
            _ => None,
        }
    }
    pub fn face_data_mut(&self) -> Option<Changing<'_, TFace>> {
        match &self.data {
            TData::Face(f) => Some(Changing { tshape: self, data: f.write().unwrap() }),
            _ => None,
        }
    }
}

/// Access to the data of a TShape to change it. Counts as a change when it ends, before anyone else has access.
pub struct Changing<'a, T> {
    tshape: &'a TShape,
    data: RwLockWriteGuard<'a, T>,
}

impl<T> Deref for Changing<'_, T> {
    type Target = T;
    #[inline]
    fn deref(&self) -> &T {
        &self.data
    }
}

impl<T> DerefMut for Changing<'_, T> {
    #[inline]
    fn deref_mut(&mut self) -> &mut T {
        &mut self.data
    }
}

impl<T> Drop for Changing<'_, T> {
    #[inline]
    fn drop(&mut self) {
        self.tshape.note_change();
    }
}

impl std::fmt::Debug for TShape {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "TShape({:?}, {} children, state {:#06x})", self.shape_type(), self.nb_children(), self.state_bits())
    }
}

/// TopoDS_Shape. The null shape (default) has no TShape and the EXTERNAL orientation, as in OCCT.
#[derive(Clone)]
pub struct Shape {
    tshape: Option<Arc<TShape>>,
    location: Location,
    orient: Orientation,
}

impl Default for Shape {
    fn default() -> Self {
        Shape { tshape: None, location: Location::default(), orient: Orientation::External }
    }
}

impl Shape {
    /// TopoDS_Builder::MakeShape: the TShape with the identity location and FORWARD.
    #[inline]
    pub fn from_tshape(t: Arc<TShape>) -> Shape {
        Shape { tshape: Some(t), location: Location::default(), orient: Orientation::Forward }
    }
    #[inline]
    pub fn new(t: Arc<TShape>, location: Location, orient: Orientation) -> Shape {
        Shape { tshape: Some(t), location, orient }
    }
    /// TopoDS_Shape::IsNull
    #[inline]
    pub fn is_null(&self) -> bool {
        self.tshape.is_none()
    }
    /// TopoDS_Shape::Nullify
    pub fn nullify(&mut self) {
        *self = Shape::default();
    }
    /// TopoDS_Shape::Location()
    #[inline]
    pub fn location(&self) -> &Location {
        &self.location
    }
    /// TopoDS_Shape::Location(loc) (no check, theRaiseExc = false).
    #[inline]
    pub fn set_location(&mut self, loc: Location) {
        self.location = loc;
    }
    /// TopoDS_Shape::Location(loc, true): Err(Domain) when the transformation scales or mirrors.
    pub fn set_location_checked(&mut self, loc: Location) -> Result<()> {
        validate_transformation(&loc)?;
        self.location = loc;
        Ok(())
    }
    /// TopoDS_Shape::Located
    #[inline]
    pub fn located(&self, loc: Location) -> Shape {
        let mut s = self.clone();
        s.location = loc;
        s
    }
    /// TopoDS_Shape::Orientation()
    #[inline]
    pub fn orientation(&self) -> Orientation {
        self.orient
    }
    /// TopoDS_Shape::Orientation(o)
    #[inline]
    pub fn set_orientation(&mut self, o: Orientation) {
        self.orient = o;
    }
    /// TopoDS_Shape::Oriented
    #[inline]
    pub fn oriented(&self, o: Orientation) -> Shape {
        let mut s = self.clone();
        s.orient = o;
        s
    }
    /// TopoDS_Shape::TShape()
    #[inline]
    pub fn tshape(&self) -> Option<&Arc<TShape>> {
        self.tshape.as_ref()
    }
    /// TopoDS_Shape::TShape(t)
    #[inline]
    pub fn set_tshape(&mut self, t: Option<Arc<TShape>>) {
        self.tshape = t;
    }
    #[inline]
    fn ts(&self) -> &TShape {
        self.tshape.as_deref().expect("null TopoDS_Shape")
    }
    /// TopoDS_Shape::ShapeType. Panics on a null shape (OCCT dereferences a null handle).
    #[inline]
    pub fn shape_type(&self) -> ShapeEnum {
        self.ts().shape_type()
    }
    pub fn free(&self) -> bool {
        self.ts().free()
    }
    pub fn set_free(&self, v: bool) {
        self.ts().set_free(v)
    }
    pub fn locked(&self) -> bool {
        self.ts().locked()
    }
    pub fn set_locked(&self, v: bool) {
        self.ts().set_locked(v)
    }
    pub fn modified(&self) -> bool {
        self.ts().modified()
    }
    pub fn set_modified(&self, v: bool) {
        self.ts().set_modified(v)
    }
    pub fn checked(&self) -> bool {
        self.ts().checked()
    }
    pub fn set_checked(&self, v: bool) {
        self.ts().set_checked(v)
    }
    pub fn orientable(&self) -> bool {
        self.ts().orientable()
    }
    pub fn set_orientable(&self, v: bool) {
        self.ts().set_orientable(v)
    }
    pub fn closed(&self) -> bool {
        self.ts().closed()
    }
    pub fn set_closed(&self, v: bool) {
        self.ts().set_closed(v)
    }
    pub fn infinite(&self) -> bool {
        self.ts().infinite()
    }
    pub fn set_infinite(&self, v: bool) {
        self.ts().set_infinite(v)
    }
    pub fn convex(&self) -> bool {
        self.ts().convex()
    }
    pub fn set_convex(&self, v: bool) {
        self.ts().set_convex(v)
    }
    /// TopoDS_Shape::Move (no check): location = position * location.
    #[inline]
    pub fn move_(&mut self, position: &Location) {
        self.location = position.multiplied(&self.location);
    }
    /// TopoDS_Shape::Move(position, true).
    pub fn move_checked(&mut self, position: &Location) -> Result<()> {
        validate_transformation(position)?;
        self.move_(position);
        Ok(())
    }
    /// TopoDS_Shape::Moved
    #[inline]
    pub fn moved(&self, position: &Location) -> Shape {
        let mut s = self.clone();
        s.move_(position);
        s
    }
    /// TopoDS_Shape::Reverse
    #[inline]
    pub fn reverse(&mut self) {
        self.orient = self.orient.reverse();
    }
    /// TopoDS_Shape::Reversed
    #[inline]
    pub fn reversed(&self) -> Shape {
        let mut s = self.clone();
        s.reverse();
        s
    }
    /// TopoDS_Shape::Complement
    #[inline]
    pub fn complement(&mut self) {
        self.orient = self.orient.complement();
    }
    /// TopoDS_Shape::Complemented
    #[inline]
    pub fn complemented(&self) -> Shape {
        let mut s = self.clone();
        s.complement();
        s
    }
    /// TopoDS_Shape::Compose
    #[inline]
    pub fn compose(&mut self, o: Orientation) {
        self.orient = self.orient.compose(o);
    }
    /// TopoDS_Shape::Composed
    #[inline]
    pub fn composed(&self, o: Orientation) -> Shape {
        let mut s = self.clone();
        s.compose(o);
        s
    }
    /// TopoDS_Shape::NbChildren (0 for a null shape).
    #[inline]
    pub fn nb_children(&self) -> usize {
        self.tshape.as_ref().map_or(0, |t| t.nb_children())
    }
    /// TopoDS_Shape::IsPartner: same TShape.
    #[inline]
    pub fn is_partner(&self, other: &Shape) -> bool {
        match (&self.tshape, &other.tshape) {
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            (None, None) => true,
            _ => false,
        }
    }
    /// TopoDS_Shape::IsSame: same TShape and same location.
    #[inline]
    pub fn is_same(&self, other: &Shape) -> bool {
        self.is_partner(other) && self.location == other.location
    }
    /// TopoDS_Shape::IsEqual (operator==): same TShape, location and orientation.
    #[inline]
    pub fn is_equal(&self, other: &Shape) -> bool {
        self.is_partner(other) && self.location == other.location && self.orient == other.orient
    }
    /// TopoDS_Shape::EmptyCopy: a new TShape of the same kind (and geometry), no children.
    pub fn empty_copy(&mut self) {
        self.tshape = Some(self.ts().empty_copy());
    }
    /// TopoDS_Shape::EmptyCopied
    pub fn empty_copied(&self) -> Shape {
        let mut s = self.clone();
        s.empty_copy();
        s
    }
    /// Has this shape, or anything in it, been changed in place since there were `n` changes (`changes`), through
    /// whichever shape that shares it? Not in OCCT.
    pub fn changed_since(&self, n: u64) -> bool {
        let mut seen = HashSet::new();
        let mut todo = vec![Arc::new(vec![self.clone()])];
        while let Some(shapes) = todo.pop() {
            for t in shapes.iter().filter_map(Shape::tshape) {
                if t.last_change.load(Ordering::Acquire) > n {
                    return true;
                }
                if seen.insert(Arc::as_ptr(t)) {
                    todo.push(t.children());
                }
            }
        }
        false
    }
    /// The TShape address (0 for a null shape): the identity OCCT hashes.
    #[inline]
    pub fn tshape_addr(&self) -> usize {
        self.tshape.as_ref().map_or(0, |t| Arc::as_ptr(t) as usize)
    }
    /// A hash consistent with `is_same` (TopTools_ShapeMapHasher; OCCT's values depend on addresses, so they are not
    /// comparable across runs or with the port, only the equality they serve is).
    #[inline]
    pub fn hash_code(&self) -> u64 {
        let p = (self.tshape_addr() as u64).wrapping_mul(0x9E3779B97F4A7C15);
        let h = self.location.hash_code();
        let z = p ^ h.rotate_left(29);
        z ^ (z >> 32)
    }
}

impl PartialEq for Shape {
    /// operator== is IsEqual.
    #[inline]
    fn eq(&self, other: &Shape) -> bool {
        self.is_equal(other)
    }
}
impl Eq for Shape {}

impl std::fmt::Debug for Shape {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &self.tshape {
            None => f.write_str("Shape(null)"),
            Some(t) => write!(f, "Shape({:?} {:p} {:?} {:?})", t.shape_type(), Arc::as_ptr(t), self.orient, self.location),
        }
    }
}

/// TopoDS_Shape::validateTransformation
fn validate_transformation(loc: &Location) -> Result<()> {
    let t = loc.transformation();
    if (t.scale_factor().abs() - 1.0).abs() > 1.0e-14 || t.is_negative() {
        return Err(Error::Domain("Transformation with scaling transformation is forbidden"));
    }
    Ok(())
}

macro_rules! typed_shape {
    ($(#[$m:meta])* $name:ident, $kind:ident, $cast:ident) => {
        $(#[$m])*
        #[derive(Clone, Default, PartialEq, Eq, Debug)]
        pub struct $name(Shape);
        impl $name {
            /// The shape as a TopoDS_Shape.
            #[inline]
            pub fn as_shape(&self) -> &Shape {
                &self.0
            }
            #[inline]
            pub fn into_shape(self) -> Shape {
                self.0
            }
            /// Wraps a shape whose type the caller knows (debug-checked).
            #[inline]
            pub fn from_shape_unchecked(s: Shape) -> Self {
                debug_assert!(s.is_null() || s.shape_type() == ShapeEnum::$kind);
                $name(s)
            }
            #[inline]
            pub fn reversed(&self) -> Self {
                $name(self.0.reversed())
            }
            #[inline]
            pub fn oriented(&self, o: Orientation) -> Self {
                $name(self.0.oriented(o))
            }
            #[inline]
            pub fn located(&self, l: Location) -> Self {
                $name(self.0.located(l))
            }
            #[inline]
            pub fn moved(&self, l: &Location) -> Self {
                $name(self.0.moved(l))
            }
            #[inline]
            pub fn composed(&self, o: Orientation) -> Self {
                $name(self.0.composed(o))
            }
            #[inline]
            pub fn empty_copied(&self) -> Self {
                $name(self.0.empty_copied())
            }
        }
        impl std::ops::Deref for $name {
            type Target = Shape;
            #[inline]
            fn deref(&self) -> &Shape {
                &self.0
            }
        }
        impl std::ops::DerefMut for $name {
            #[inline]
            fn deref_mut(&mut self) -> &mut Shape {
                &mut self.0
            }
        }
        impl From<$name> for Shape {
            #[inline]
            fn from(s: $name) -> Shape {
                s.0
            }
        }
        impl AsRef<Shape> for $name {
            #[inline]
            fn as_ref(&self) -> &Shape {
                &self.0
            }
        }
        impl TryFrom<Shape> for $name {
            type Error = Error;
            /// TopoDS::$kind: a null shape passes, a shape of another type is Standard_TypeMismatch.
            fn try_from(s: Shape) -> Result<$name> {
                if s.is_null() || s.shape_type() == ShapeEnum::$kind {
                    Ok($name(s))
                } else {
                    Err(Error::TypeMismatch(concat!("TopoDS::", stringify!($kind))))
                }
            }
        }
        /// TopoDS::$kind (the checked cast).
        #[inline]
        pub fn $cast(s: &Shape) -> Result<$name> {
            $name::try_from(s.clone())
        }
    };
}

typed_shape!(/// TopoDS_Vertex
    Vertex, Vertex, vertex);
typed_shape!(/// TopoDS_Edge
    Edge, Edge, edge);
typed_shape!(/// TopoDS_Wire
    Wire, Wire, wire);
typed_shape!(/// TopoDS_Face
    Face, Face, face);
typed_shape!(/// TopoDS_Shell
    Shell, Shell, shell);
typed_shape!(/// TopoDS_Solid
    Solid, Solid, solid);
typed_shape!(/// TopoDS_CompSolid
    CompSolid, CompSolid, compsolid);
typed_shape!(/// TopoDS_Compound
    Compound, Compound, compound);

/// TopoDS_Builder (and, in module `brep`, BRep_Builder's additions as further methods on the same type).
#[derive(Clone, Copy, Debug, Default)]
pub struct Builder;

impl Builder {
    /// TopoDS_Builder::MakeWire
    pub fn make_wire(&self) -> Wire {
        Wire(Shape::from_tshape(TShape::new_container(ShapeEnum::Wire)))
    }
    /// TopoDS_Builder::MakeShell
    pub fn make_shell(&self) -> Shell {
        Shell(Shape::from_tshape(TShape::new_container(ShapeEnum::Shell)))
    }
    /// TopoDS_Builder::MakeSolid
    pub fn make_solid(&self) -> Solid {
        Solid(Shape::from_tshape(TShape::new_container(ShapeEnum::Solid)))
    }
    /// TopoDS_Builder::MakeCompSolid
    pub fn make_compsolid(&self) -> CompSolid {
        CompSolid(Shape::from_tshape(TShape::new_container(ShapeEnum::CompSolid)))
    }
    /// TopoDS_Builder::MakeCompound
    pub fn make_compound(&self) -> Compound {
        Compound(Shape::from_tshape(TShape::new_container(ShapeEnum::Compound)))
    }

    /// TopoDS_Builder::Add. The component's TShape is marked not Free first (even when the add then fails, as in
    /// OCCT). Err(FrozenShape) when `shape` is not Free; Err(UnCompatibleShapes) when the component's type cannot
    /// go into `shape` (both thrown by release OCCT too). The child is stored relative to `shape`: reversed when
    /// `shape` is REVERSED, moved by the inverse of `shape`'s location.
    pub fn add(&self, shape: &Shape, component: &Shape) -> Result<()> {
        component.ts().set_free(false);
        let ts = shape.ts();
        if !ts.free() {
            return Err(Error::FrozenShape("TopoDS_Builder::Add"));
        }
        const fn b(t: ShapeEnum) -> u32 {
            1 << (t as u32)
        }
        use ShapeEnum::*;
        const TB: [u32; 9] = [
            b(Compound),
            b(Compound),
            b(Compound) | b(CompSolid),
            b(Compound) | b(Solid),
            b(Compound) | b(Shell),
            b(Compound) | b(Face),
            b(Compound) | b(Solid) | b(Wire),
            b(Compound) | b(Solid) | b(Face) | b(Edge),
            0,
        ];
        let ic = component.shape_type() as usize;
        let is = ts.shape_type() as u32;
        if TB[ic] & (1 << is) == 0 {
            return Err(Error::UnCompatibleShapes("TopoDS_Builder::Add"));
        }
        let mut child = component.clone();
        if shape.orient == Orientation::Reversed {
            child.reverse();
        }
        if !shape.location.is_identity() {
            child.move_(&shape.location.inverted());
        }
        Arc::make_mut(&mut ts.children_mut()).push(child);
        ts.set_modified(true);
        Ok(())
    }

    /// TopoDS_Builder::Remove: removes the first child equal (IsEqual) to the component expressed relative to
    /// `shape`. Err(FrozenShape) when `shape` is not Free (a check that release OCCT compiles out: it removes
    /// anyway). Removing a shape that is not a child does nothing.
    pub fn remove(&self, shape: &Shape, component: &Shape) -> Result<()> {
        let ts = shape.ts();
        if !ts.free() {
            return Err(Error::FrozenShape("TopoDS_Builder::Remove"));
        }
        let mut s = component.clone();
        if shape.orient == Orientation::Reversed {
            s.reverse();
        }
        s.location = s.location.predivided(&shape.location);
        let mut g = ts.children_mut();
        if let Some(i) = g.iter().position(|c| *c == s) {
            Arc::make_mut(&mut g).remove(i);
            drop(g);
            ts.set_modified(true);
        }
        Ok(())
    }
}

/// TopoDS_Iterator: the direct children of a shape, with the shape's orientation and location composed onto them
/// (`cum_ori`, `cum_loc`, both true by default in OCCT).
pub struct Iterator {
    // None for a null shape: no allocation for an empty iterator.
    children: Option<Arc<Vec<Shape>>>,
    len: usize,
    index: usize,
    current: Shape,
    orientation: Orientation,
    location: Location,
    /// True when orientation is Forward and location is identity: children[index] can be returned directly
    /// without cloning `Arc<TShape>` / `Location` on every step.
    direct: bool,
}

impl Default for Iterator {
    fn default() -> Self {
        Iterator {
            children: None,
            len: 0,
            index: 0,
            current: Shape::default(),
            orientation: Orientation::Forward,
            location: Location::default(),
            direct: false,
        }
    }
}

impl Iterator {
    /// TopoDS_Iterator(S, cumOri, cumLoc)
    pub fn new(s: &Shape, cum_ori: bool, cum_loc: bool) -> Iterator {
        let mut it = Iterator::default();
        it.initialize(s, cum_ori, cum_loc);
        it
    }
    /// TopoDS_Iterator(S) with cumOri = cumLoc = true.
    #[inline]
    pub fn of(s: &Shape) -> Iterator {
        Iterator::new(s, true, true)
    }
    /// TopoDS_Iterator::Initialize
    pub fn initialize(&mut self, s: &Shape, cum_ori: bool, cum_loc: bool) {
        self.location = if cum_loc { s.location.clone() } else { Location::default() };
        self.orientation = if cum_ori { s.orient } else { Orientation::Forward };
        self.children = s.tshape.as_ref().map(|t| t.children());
        self.len = self.children.as_ref().map_or(0, |c| c.len());
        self.index = 0;
        self.direct = self.orientation == Orientation::Forward && self.location.is_identity();
        if self.more() && !self.direct {
            self.update_current();
        }
    }
    /// TopoDS_Iterator::More
    #[inline]
    pub fn more(&self) -> bool {
        self.index < self.len
    }
    /// TopoDS_Iterator::Next
    #[inline]
    pub fn next(&mut self) {
        self.advance();
    }
    #[inline]
    fn advance(&mut self) {
        self.index += 1;
        if !self.direct && self.more() {
            self.update_current();
        }
    }
    /// TopoDS_Iterator::Value. Only meaningful while `more()`.
    #[inline]
    pub fn value(&self) -> &Shape {
        if self.direct && self.index < self.len {
            &self.children.as_ref().unwrap()[self.index]
        } else {
            &self.current
        }
    }
    #[inline]
    fn update_current(&mut self) {
        let c = &self.children.as_ref().unwrap()[self.index];
        self.current.tshape.clone_from(&c.tshape);
        self.current.orient = self.orientation.compose(c.orient);
        if self.location.is_identity() {
            self.current.location.clone_from(&c.location);
        } else {
            self.current.location = self.location.multiplied(&c.location);
        }
    }
}

impl std::iter::Iterator for Iterator {
    type Item = Shape;
    fn next(&mut self) -> Option<Shape> {
        if !self.more() {
            return None;
        }
        let v = self.value().clone();
        self.advance();
        Some(v)
    }
}
