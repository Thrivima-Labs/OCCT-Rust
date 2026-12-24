//! Loft through sections along guide curves.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! OCCT 8.0.2 has no counterpart; see [`crate::guided_loft`] for the construction.

use occt_topo::topods::{Face, Shape, Vertex, Wire};

use crate::guided_loft::{loft_with_guides, GuidedLoft, LoftSection};
use crate::{Error, Result};

/// Builds a solid (or shell) through ordered sections, shaped between them by guide curves.
///
/// ```text
/// let mut loft = LoftWithGuides::new(true);
/// loft.add_wire(&bottom);
/// loft.add_vertex(&apex);
/// for g in &guides { loft.add_guide(g); }
/// loft.build()?;
/// let solid = loft.shape();
/// ```
#[derive(Clone, Debug)]
pub struct LoftWithGuides {
    sections: Vec<LoftSection>,
    guides: Vec<Shape>,
    solid: bool,
    tolerance: f64,
    result: Option<GuidedLoft>,
}

impl LoftWithGuides {
    /// Default tolerance for a guide to pass through a section vertex (the ThruSections `Pres3d`).
    pub const DEFAULT_TOLERANCE: f64 = 1.0e-6;

    /// `solid`: cap the end sections (they must be planar) and return a solid; otherwise a shell.
    pub fn new(solid: bool) -> Self {
        Self {
            sections: Vec::new(),
            guides: Vec::new(),
            solid,
            tolerance: Self::DEFAULT_TOLERANCE,
            result: None,
        }
    }

    /// Appends a closed section wire.
    pub fn add_wire(&mut self, w: &Wire) {
        self.sections.push(LoftSection::Wire(w.clone()));
        self.result = None;
    }

    /// Appends a point section (first or last only).
    pub fn add_vertex(&mut self, v: &Vertex) {
        self.sections.push(LoftSection::Vertex(v.clone()));
        self.result = None;
    }

    /// Adds a guide: an edge or a wire running through one vertex of every section, first to last.
    pub fn add_guide(&mut self, g: &Shape) {
        self.guides.push(g.clone());
        self.result = None;
    }

    /// Tolerance for a guide to meet a section vertex (the vertex tolerance is used when larger).
    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance = tol;
        self.result = None;
    }

    pub fn tolerance(&self) -> f64 {
        self.tolerance
    }

    pub fn build(&mut self) -> Result<()> {
        self.result = Some(loft_with_guides(
            &self.sections,
            &self.guides,
            self.solid,
            self.tolerance,
        )?);
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.result.is_some()
    }

    fn done(&self) -> Result<&GuidedLoft> {
        self.result
            .as_ref()
            .ok_or(Error::NotDone("LoftWithGuides: not built"))
    }

    /// The solid, or the shell when `solid` is false.
    pub fn shape(&self) -> Result<&Shape> {
        Ok(&self.done()?.shape)
    }

    /// Lateral faces in the guides' cyclic order: face `i` lies between `guide_order()[i]` and
    /// `guide_order()[(i + 1) % n]`.
    pub fn lateral_faces(&self) -> Result<&[Face]> {
        Ok(&self.done()?.lateral_faces)
    }

    /// Indices of the guides (as added) in the cyclic order of the lateral faces.
    pub fn guide_order(&self) -> Result<&[usize]> {
        Ok(&self.done()?.guide_order)
    }

    /// Cap on the first section, if any.
    pub fn first_face(&self) -> Result<Option<&Face>> {
        Ok(self.done()?.first_face.as_ref())
    }

    /// Cap on the last section, if any.
    pub fn last_face(&self) -> Result<Option<&Face>> {
        Ok(self.done()?.last_face.as_ref())
    }
}
