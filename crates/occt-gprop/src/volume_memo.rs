//! The volume of a run of solids that share most of their faces, as an algorithm that changes a
//! solid step by step measures it (not a port: OCCT integrates every face again each time).
//!
//! Each face's share is integrated as `BRepGProp::VolumeProperties` integrates it (the fixed
//! Gauss orders along the boundary, or the natural bounds), but about one fixed point instead of
//! the solid's rough barycentre, so that it does not depend on the rest of the solid. A share is
//! kept while its face is the same (TShape, location and orientation) and has not been changed in
//! place since (`Shape::changed_since`); the shares are summed in the faces' order. The volume
//! is therefore the same number whether the shares come from the memo or are integrated anew.
//! The fixed point moves the result only by rounding: a closed solid's volume does not depend on
//! the point, and a face's share does.

use std::collections::HashMap;

use occt_gp::Pnt;
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{changes, Face, Shape};

use crate::domain::Domain;
use crate::face::GFace;
use crate::inert::Vinert;
use crate::Result;

struct Share {
    face: Face,
    /// `changes()` when the share was integrated.
    stamp: u64,
    volume: f64,
}

/// The shares of the faces seen so far, about one point.
pub struct VolumeMemo {
    about: Pnt,
    shares: HashMap<(usize, Orientation), Vec<Share>>,
}

impl VolumeMemo {
    /// An empty memo whose shares are integrated about `about`.
    pub fn new(about: Pnt) -> VolumeMemo {
        VolumeMemo {
            about,
            shares: HashMap::new(),
        }
    }

    /// Forgets every share (and lets go of the faces it holds).
    pub fn clear(&mut self) {
        self.shares.clear();
    }

    /// How many shares it holds.
    pub fn len(&self) -> usize {
        self.shares.values().map(Vec::len).sum()
    }

    /// Whether it holds none.
    pub fn is_empty(&self) -> bool {
        self.shares.is_empty()
    }

    /// The volume of `s`: the sum, in the order TopExp_Explorer(S, FACE) gives the faces, of the
    /// shares of its forward and reversed faces that have a surface (the others add nothing, as in
    /// `volume_properties(s, false, false)`).
    pub fn volume(&mut self, s: &Shape) -> Result<f64> {
        let mut total = 0.0;
        let mut ex = Explorer::find(s, ShapeEnum::Face);
        while ex.more() {
            let f = Face::from_shape_unchecked(ex.current().clone());
            ex.next();
            let ori = f.orientation();
            if !matches!(ori, Orientation::Forward | Orientation::Reversed)
                || bt::surface(&f).0.is_none()
            {
                continue;
            }
            let key = (f.as_shape().tshape_addr(), ori);
            let kept = self.shares.get(&key).and_then(|v| {
                v.iter()
                    .find(|sh| {
                        sh.face.as_shape().is_equal(f.as_shape())
                            && !f.as_shape().changed_since(sh.stamp)
                    })
                    .map(|sh| sh.volume)
            });
            let volume = match kept {
                Some(v) => v,
                None => {
                    let stamp = changes();
                    let v = face_share(&f, self.about)?;
                    let list = self.shares.entry(key).or_default();
                    // a share made stale by a change in place is replaced, not kept beside the new one
                    list.retain(|sh| !sh.face.as_shape().is_equal(f.as_shape()));
                    list.push(Share {
                        face: f.clone(),
                        stamp,
                        volume: v,
                    });
                    v
                }
            };
            total += volume;
        }
        Ok(total)
    }
}

/// One face's share of a volume about `about`, integrated as volumePropertiesFaces does with no
/// error control.
fn face_share(f: &Face, about: Pnt) -> Result<f64> {
    let mut g = Vinert::new(about);
    let mut bf = GFace::new(false);
    bf.load_face(f)?;
    if f.nb_children() == 0 {
        g.perform_natural(&bf, None)?;
    } else {
        let mut bd = Domain::default();
        bd.init_face(f);
        g.perform_domain(&mut bf, &mut bd, None)?;
    }
    Ok(g.props.mass())
}
