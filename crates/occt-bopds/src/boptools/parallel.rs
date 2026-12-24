//! Port of `BOPTools_Parallel.hxx` (OCCT 8.0.2), sequential mode.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0, following OCCT 8.0.2.

use occt_geom::{Curve, Surface};
use occt_topo::brep::tool as bt;
use occt_topo::{Edge, Face};

/// Is the edge a straight line or a part of a circle? With another one, or with a face that is simple, it is intersected in
/// much less than a millisecond.
pub fn is_simple_edge(e: &Edge) -> bool {
    let simple = |c: &Curve| matches!(c, Curve::Line(_) | Curve::Circle(_));
    bt::curve(e).0.is_some_and(|c| match c.as_ref() {
        Curve::Trimmed(t) => simple(t.basis_curve()),
        c => simple(c),
    })
}

/// Is the face on a plane, a cylinder, a cone or a sphere? With a flat one it is intersected in much less than a millisecond.
pub fn is_simple_face(f: &Face) -> bool {
    use Surface::{Cone, Cylinder, Plane, Sphere};
    bt::surface(f).0.is_some_and(|s| matches!(s.as_ref(), Plane(_) | Cylinder(_) | Cone(_) | Sphere(_)))
}

/// Is the face on a plane?
pub fn is_flat(f: &Face) -> bool {
    bt::surface(f).0.is_some_and(|s| matches!(s.as_ref(), Surface::Plane(_)))
}

/// Sequential runner mirroring `BOPTools_Parallel::Perform` when `RunParallel == false`.
pub struct Parallel;

impl Parallel {
    #[inline]
    pub fn perform<T, F>(_run_parallel: bool, items: &mut [T], mut f: F)
    where
        F: FnMut(&mut T),
    {
        for item in items {
            f(item);
        }
    }

    #[inline]
    pub fn perform_with_context<T, C, F>(
        _run_parallel: bool,
        items: &mut [T],
        ctx: &mut C,
        mut f: F,
    ) where
        F: FnMut(&mut T, &mut C),
    {
        for item in items {
            f(item, ctx);
        }
    }
}
