//! Port of OCCT 8.0.2 `BRepFill_Section.{hxx, lxx, cxx}`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Builder, Iterator as TIterator, Shape, Vertex, Wire};

use crate::helpers::remove_locations_compound;
use crate::{Error, Result};

/// Port of `BRepFill_Section`.
#[derive(Clone, Debug, Default)]
pub struct Section {
    my_original_shape: Shape,
    wire: Wire,
    vertex: Vertex,
    is_law: bool,
    is_punctual: bool,
    contact: bool,
    correction: bool,
}

impl Section {
    pub fn empty() -> Self {
        Self::default()
    }

    pub fn new(
        profile: &Shape,
        v: &Vertex,
        with_contact: bool,
        with_correction: bool,
    ) -> Result<Self> {
        let a_profile = remove_locations_compound(profile)?;
        let (wire, is_punctual) = if a_profile.shape_type() == ShapeEnum::Wire {
            (occt_topo::topods::wire(&a_profile)?, false)
        } else if a_profile.shape_type() == ShapeEnum::Vertex {
            let av = occt_topo::topods::vertex(&a_profile)?;
            let bb = Builder;
            let deg_edge = bb.make_edge_empty();
            bb.add(deg_edge.as_shape(), av.oriented(Orientation::Forward).as_shape())?;
            bb.add(deg_edge.as_shape(), av.oriented(Orientation::Reversed).as_shape())?;
            bb.degenerated(&deg_edge, true)?;
            let w = bb.make_wire();
            bb.add(w.as_shape(), deg_edge.as_shape())?;
            w.set_closed(true);
            (w, true)
        } else {
            return Err(Error::Failure("BRepFill_Section: bad shape type of section"));
        };
        Ok(Self {
            my_original_shape: profile.clone(),
            wire,
            vertex: v.clone(),
            is_law: false,
            is_punctual,
            contact: with_contact,
            correction: with_correction,
        })
    }

    pub fn set(&mut self, is_law: bool) {
        self.is_law = is_law;
    }

    pub fn original_shape(&self) -> &Shape {
        &self.my_original_shape
    }

    pub fn wire(&self) -> &Wire {
        &self.wire
    }

    pub fn vertex(&self) -> &Vertex {
        &self.vertex
    }

    pub fn is_law(&self) -> bool {
        self.is_law
    }

    pub fn is_punctual(&self) -> bool {
        self.is_punctual
    }

    pub fn with_contact(&self) -> bool {
        self.contact
    }

    pub fn with_correction(&self) -> bool {
        self.correction
    }

    pub fn modified_shape(&self, the_shape: &Shape) -> Shape {
        if the_shape.is_null() {
            return Shape::default();
        }
        match the_shape.shape_type() {
            ShapeEnum::Wire => {
                if the_shape.is_same(&self.my_original_shape) {
                    return self.wire.as_shape().clone();
                }
            }
            ShapeEnum::Edge => {
                let mut itor = TIterator::new(&self.my_original_shape, true, true);
                let mut itw = TIterator::new(self.wire.as_shape(), true, true);
                while itor.more() && itw.more() {
                    if itor.value().is_same(the_shape) {
                        return itw.value().clone();
                    }
                    itor.next();
                    itw.next();
                }
            }
            ShapeEnum::Vertex => {
                if the_shape.is_same(&self.my_original_shape) {
                    let explo = Explorer::new(self.wire.as_shape(), ShapeEnum::Vertex, ShapeEnum::Shape);
                    if explo.more() {
                        return explo.current().clone();
                    }
                } else {
                    let mut exp_orig = Explorer::new(&self.my_original_shape, ShapeEnum::Vertex, ShapeEnum::Shape);
                    let mut exp_wire = Explorer::new(self.wire.as_shape(), ShapeEnum::Vertex, ShapeEnum::Shape);
                    while exp_orig.more() && exp_wire.more() {
                        if exp_orig.current().is_same(the_shape) {
                            return exp_wire.current().clone();
                        }
                        exp_orig.next();
                        exp_wire.next();
                    }
                }
            }
            _ => {}
        }
        Shape::default()
    }
}
