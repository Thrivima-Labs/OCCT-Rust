//! TopLoc (FoundationClasses/TKMath/TopLoc): TopLoc_Datum3D, TopLoc_ItemLocation, TopLoc_SListOfItemLocation,
//! TopLoc_SListNodeOfItemLocation, TopLoc_Location.
//!
//! A location is an immutable singly linked list of (datum, power) items whose tails are shared, exactly as in OCCT:
//! the list `[(D1,p1), (D2,p2), ...]` means `... * D2^p2 * D1^p1` (the head is the rightmost factor) and every node
//! caches the product of itself and its tail (`TopLoc_SListOfItemLocation` constructor: `myTrsf.PreMultiply(tail)`),
//! so `transformation()` is O(1) and computed with OCCT's operation order.
//!
//! Identity follows OCCT: two locations are equal when their item lists have the same datums (by pointer) with the
//! same powers, not when their matrices are equal. Two `Location::new(t)` of the same `t` are different.

use occt_gp::Trsf;
use std::hash::{Hash, Hasher};
use std::sync::Arc;

/// TopLoc_Datum3D: an elementary transformation shared by pointer. Its identity is its address.
#[derive(Debug)]
pub struct Datum3D {
    trsf: Trsf,
}

impl Datum3D {
    /// `new TopLoc_Datum3D(T)`.
    pub fn new(t: Trsf) -> Arc<Datum3D> {
        Arc::new(Datum3D { trsf: t })
    }
    /// TopLoc_Datum3D::Transformation
    #[inline]
    pub fn transformation(&self) -> &Trsf {
        &self.trsf
    }
    /// TopLoc_Datum3D::Form
    #[inline]
    pub fn form(&self) -> occt_gp::TrsfForm {
        self.trsf.form()
    }
}

struct Node {
    datum: Arc<Datum3D>,
    power: i32,
    /// tail.transformation() * datum^power (TopLoc_ItemLocation::myTrsf after the list constructor).
    trsf: Trsf,
    /// Hash of the whole list from here (cached; the list is immutable).
    hash: u64,
    tail: Location,
}

/// TopLoc_Location.
#[derive(Clone, Default)]
pub struct Location {
    items: Option<Arc<Node>>,
}

static IDENTITY_TRSF: Trsf = Trsf::IDENTITY;

#[inline]
fn mix(mut z: u64) -> u64 {
    // splitmix64 finaliser: good avalanche for pointer values.
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
    z ^ (z >> 31)
}

impl Location {
    /// The identity location (TopLoc_Location()).
    #[inline]
    pub const fn identity_loc() -> Location {
        Location { items: None }
    }

    /// TopLoc_Location(gp_Trsf): a new datum, so the result equals no other location.
    pub fn new(t: &Trsf) -> Location {
        Location::from_datum(&Datum3D::new(*t))
    }

    /// TopLoc_Location(Handle(TopLoc_Datum3D)).
    pub fn from_datum(d: &Arc<Datum3D>) -> Location {
        Location::construct(d.clone(), 1, Location::default())
    }

    /// TopLoc_SListOfItemLocation(TopLoc_ItemLocation(D, P), tail).
    fn construct(datum: Arc<Datum3D>, power: i32, tail: Location) -> Location {
        // TopLoc_ItemLocation: myTrsf = D->Transformation().Powered(P). gp_Trsf::Power only fails for a negative
        // power of a null-scale transformation, which no Trsf built through occt-gp's checked API can be.
        let mut trsf = datum.trsf.powered(power).expect("TopLoc_Datum3D with a null scale factor");
        if let Some(t) = &tail.items {
            trsf.pre_multiply(&t.trsf);
        }
        let tail_hash = tail.items.as_ref().map_or(0, |t| t.hash);
        let hash = mix((Arc::as_ptr(&datum) as usize as u64) ^ mix(power as i64 as u64 ^ tail_hash.rotate_left(17)));
        Location { items: Some(Arc::new(Node { datum, power, trsf, hash, tail })) }
    }

    /// TopLoc_Location::IsIdentity
    #[inline]
    pub fn is_identity(&self) -> bool {
        self.items.is_none()
    }
    /// TopLoc_Location::Identity (sets self to the identity).
    #[inline]
    pub fn identity(&mut self) {
        self.items = None;
    }
    /// TopLoc_Location::Clear
    #[inline]
    pub fn clear(&mut self) {
        self.items = None;
    }
    /// TopLoc_Location::FirstDatum. Panics on the identity (OCCT: Standard_NoSuchObject).
    #[inline]
    pub fn first_datum(&self) -> &Arc<Datum3D> {
        &self.items.as_ref().expect("TopLoc_Location::FirstDatum on the identity").datum
    }
    /// TopLoc_Location::FirstPower. Panics on the identity.
    #[inline]
    pub fn first_power(&self) -> i32 {
        self.items.as_ref().expect("TopLoc_Location::FirstPower on the identity").power
    }
    /// TopLoc_Location::NextLocation (the identity's next location is the identity).
    #[inline]
    pub fn next_location(&self) -> &Location {
        match &self.items {
            Some(n) => &n.tail,
            None => self,
        }
    }
    /// TopLoc_Location::Transformation
    #[inline]
    pub fn transformation(&self) -> &Trsf {
        match &self.items {
            Some(n) => &n.trsf,
            None => &IDENTITY_TRSF,
        }
    }
    /// Number of items (datum, power) in the list.
    pub fn is_empty(&self) -> bool {
        self.items.is_none()
    }
    pub fn len(&self) -> usize {
        let mut n = 0;
        let mut l = self;
        while let Some(node) = &l.items {
            n += 1;
            l = &node.tail;
        }
        n
    }
    /// The (datum, power) items, head (rightmost factor) first.
    pub fn items(&self) -> impl Iterator<Item = (&Arc<Datum3D>, i32)> {
        let mut l = self;
        std::iter::from_fn(move || {
            let node = l.items.as_ref()?;
            l = &node.tail;
            Some((&node.datum, node.power))
        })
    }

    /// TopLoc_Location::Inverted
    pub fn inverted(&self) -> Location {
        if self.is_identity() {
            return self.clone();
        }
        let mut result = Location::default();
        let mut l = self;
        while let Some(n) = &l.items {
            result = Location::construct(n.datum.clone(), -n.power, result);
            l = &n.tail;
        }
        result
    }

    /// TopLoc_Location::Multiplied: self * other (other applied first).
    pub fn multiplied(&self, other: &Location) -> Location {
        if self.is_identity() {
            return other.clone();
        }
        let Some(on) = &other.items else {
            return self.clone();
        };
        let mut result = self.multiplied(&on.tail);
        let mut p = on.power;
        if let Some(rn) = &result.items {
            if Arc::ptr_eq(&on.datum, &rn.datum) {
                p += rn.power;
                let tail = rn.tail.clone();
                result = tail;
            }
        }
        if p != 0 {
            result = Location::construct(on.datum.clone(), p, result);
        }
        result
    }

    /// TopLoc_Location::Divided: self * other^-1.
    pub fn divided(&self, other: &Location) -> Location {
        self.multiplied(&other.inverted())
    }

    /// TopLoc_Location::Predivided: other^-1 * self.
    pub fn predivided(&self, other: &Location) -> Location {
        if other.is_identity() {
            return self.clone();
        }
        if self.is_identity() {
            return other.inverted();
        }
        if self == other {
            return Location::default();
        }
        other.inverted().multiplied(self)
    }

    /// TopLoc_Location::Powered
    pub fn powered(&self, pwr: i32) -> Location {
        let Some(n) = &self.items else {
            return self.clone();
        };
        if pwr == 1 {
            return self.clone();
        }
        if pwr == 0 {
            return Location::default();
        }
        if n.tail.is_identity() {
            return Location::construct(n.datum.clone(), n.power * pwr, Location::default());
        }
        if pwr > 0 {
            self.multiplied(&self.powered(pwr - 1))
        } else {
            self.inverted().powered(-pwr)
        }
    }

    /// TopLoc_Location::IsEqual
    #[inline]
    pub fn is_equal(&self, other: &Location) -> bool {
        let (mut a, mut b) = (&self.items, &other.items);
        loop {
            match (a, b) {
                (None, None) => return true,
                (Some(x), Some(y)) => {
                    if Arc::ptr_eq(x, y) {
                        return true;
                    }
                    if !Arc::ptr_eq(&x.datum, &y.datum) || x.power != y.power {
                        return false;
                    }
                    a = &x.tail.items;
                    b = &y.tail.items;
                }
                _ => return false,
            }
        }
    }

    /// A hash consistent with `is_equal` (OCCT's HashCode hashes datum addresses too, so values differ per run;
    /// only the consistency matters). 0 for the identity, as in OCCT.
    #[inline]
    pub fn hash_code(&self) -> u64 {
        self.items.as_ref().map_or(0, |n| n.hash)
    }
}

impl PartialEq for Location {
    #[inline]
    fn eq(&self, other: &Location) -> bool {
        self.is_equal(other)
    }
}
impl Eq for Location {}

impl Hash for Location {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_u64(self.hash_code());
    }
}

impl std::ops::Mul for &Location {
    type Output = Location;
    fn mul(self, rhs: &Location) -> Location {
        self.multiplied(rhs)
    }
}

impl std::fmt::Debug for Location {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Location[")?;
        for (i, (d, p)) in self.items().enumerate() {
            if i > 0 {
                f.write_str(", ")?;
            }
            write!(f, "{:p}^{p}", Arc::as_ptr(d))?;
        }
        f.write_str("]")
    }
}

impl From<&Trsf> for Location {
    fn from(t: &Trsf) -> Location {
        Location::new(t)
    }
}
