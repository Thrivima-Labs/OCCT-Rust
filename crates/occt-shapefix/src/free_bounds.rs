// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_FreeBounds.{hxx,lxx,cxx}
// Copyright (c) 1998-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_FreeBounds.{hxx,lxx,cxx}`: extract and close free boundary wires.

use occt_sewing::sewing::Sewing;
use occt_shapeanalysis::shape_analysis::FreeBounds;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Compound, Edge, Shape, ShapeEnum, Vertex};

use crate::{Error, Result};

/// `ShapeFix_FreeBounds`.
#[derive(Clone, Default)]
pub struct ShapeFixFreeBounds {
    wires: Compound,
    edges: Compound,
    shape: Shape,
    shared: bool,
    sew_toler: f64,
    close_toler: f64,
    split_closed: bool,
    split_open: bool,
}

impl ShapeFixFreeBounds {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ShapeFix_FreeBounds(shape, sewtoler, closetoler, splitclosed, splitopen)`.
    pub fn from_shape_sew(
        shape: &Shape,
        sew_toler: f64,
        close_toler: f64,
        split_closed: bool,
        split_open: bool,
    ) -> Result<Self> {
        let mut s = Self {
            wires: Compound::default(),
            edges: Compound::default(),
            shape: shape.clone(),
            shared: false,
            sew_toler,
            close_toler,
            split_closed,
            split_open,
        };
        s.perform()?;
        Ok(s)
    }

    /// `ShapeFix_FreeBounds(shape, closetoler, splitclosed, splitopen)` (shared mode).
    pub fn from_shape_shared(
        shape: &Shape,
        close_toler: f64,
        split_closed: bool,
        split_open: bool,
    ) -> Result<Self> {
        let mut s = Self {
            wires: Compound::default(),
            edges: Compound::default(),
            shape: shape.clone(),
            shared: true,
            sew_toler: 0.0,
            close_toler,
            split_closed,
            split_open,
        };
        s.perform()?;
        Ok(s)
    }

    pub fn get_closed_wires(&self) -> &Compound {
        &self.wires
    }

    pub fn get_open_wires(&self) -> &Compound {
        &self.edges
    }

    pub fn get_shape(&self) -> &Shape {
        &self.shape
    }

    /// `ShapeFix_FreeBounds::Perform`.
    pub fn perform(&mut self) -> Result<bool> {
        let safb = if self.shared {
            FreeBounds::from_shape_shared(&self.shape, self.split_closed, self.split_open, false)
        } else {
            // Non-shared mode sews free edges via occt-sewing before extracting free bounds.
            let mut sew = Sewing::new(self.sew_toler, true, true, true, false);
            sew.load(&self.shape)?;
            sew.perform()
                .map_err(|_| Error::NotDone("Sewing failed in ShapeFix_FreeBounds"))?;
            let sewed = sew.sewed_shape().clone();
            FreeBounds::from_shape_shared(&sewed, self.split_closed, self.split_open, false)
        };

        self.wires = safb.get_closed_wires().clone();
        self.edges = safb.get_open_wires().clone();

        if self.close_toler > self.sew_toler {
            let mut open = Vec::new();
            let mut it = TIter::new(self.edges.as_shape(), false, true);
            while it.more() {
                open.push(it.value().clone());
                it.next();
            }
            let mut vertices = occt_topo::IndexedDataMapOfShape::new();
            let newwires = FreeBounds::connect_wires_to_wires_map(
                &mut open,
                self.close_toler,
                self.shared,
                &mut vertices,
            );
            let mut cw = self.wires.clone();
            let mut ow = Builder.make_compound();
            FreeBounds::dispatch_wires(&newwires, &mut cw, &mut ow);
            self.wires = cw;
            self.edges = ow;

            let b = Builder;
            let mut exp = Explorer::find(&self.shape, ShapeEnum::Edge);
            while exp.more() {
                if let Ok(edge) = Edge::try_from(exp.current().clone()) {
                    let mut vit = TIter::new(edge.as_shape(), true, true);
                    let mut to_replace = Vec::new();
                    while vit.more() {
                        if let Ok(v) = Vertex::try_from(vit.value().clone()) {
                            let vi = vertices.find_index(v.as_shape());
                            if vi > 0 {
                                let new_v_sh = vertices.find_from_index(vi);
                                let mut nv = new_v_sh.clone();
                                nv.set_orientation(v.as_shape().orientation());
                                to_replace.push((v.as_shape().clone(), nv));
                            }
                        }
                        vit.next();
                    }
                    for (old_v, new_v) in to_replace {
                        let _ = b.remove(edge.as_shape(), &old_v);
                        let _ = b.add(edge.as_shape(), &new_v);
                    }
                }
                exp.next();
            }
        }
        Ok(true)
    }
}
