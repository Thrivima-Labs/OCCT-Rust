//! Port of `ShapeBuild_ReShape.{hxx,cxx}`.
//!
//! Wraps `occt_brepbuilder2::reshape::ReShape` (`BRepTools_ReShape`) and adds OCCT's
//! `ShapeBuild_ReShape::Apply` (both the legacy `buildmode` overload and the recursive
//! `ShapeExtend_Status`-tracking overload) and `Status(ShapeExtend_Status)`.

use std::collections::HashSet;
use std::sync::Arc;

use occt_brepbuilder2::reshape::ReShape;
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Orientation, Shape, ShapeEnum};

use super::ShapeBuildEdge;
use crate::shape_extend::{decode_status, encode_status, Status};

fn tkey(s: &Shape) -> usize {
    s.tshape().map(|t| Arc::as_ptr(t) as usize).unwrap_or(0)
}

/// `ShapeBuild_ReShape`.
#[derive(Clone, Default)]
pub struct ShapeBuildReShape {
    base: ReShape,
    status: i32,
    consider_location: bool,
}

impl ShapeBuildReShape {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn base(&self) -> &ReShape {
        &self.base
    }

    pub fn base_mut(&mut self) -> &mut ReShape {
        &mut self.base
    }

    pub fn clear(&mut self) {
        self.base.clear();
    }

    pub fn remove(&mut self, s: &Shape) {
        self.base.remove(s);
    }

    pub fn replace(&mut self, s: &Shape, new_s: &Shape) {
        self.base.replace(s, new_s);
    }

    pub fn merge(&mut self, parts: &[Shape], product: &Shape) {
        self.base.merge(parts, product);
    }

    pub fn is_recorded(&self, s: &Shape) -> bool {
        self.base.is_recorded(s)
    }

    pub fn value(&self, s: &Shape) -> Shape {
        self.base.value(s)
    }

    pub fn status_shape(&mut self, shape: &Shape, last: bool) -> (i32, Shape) {
        self.base.status(shape, last).unwrap_or((0, shape.clone()))
    }

    pub fn status(&self, status: Status) -> bool {
        decode_status(self.status, status)
    }

    pub fn status_flags(&self) -> i32 {
        self.status
    }

    pub fn set_mode_consider_location(&mut self, mode: bool) {
        self.consider_location = mode;
        self.base.set_consider_location(mode);
    }

    pub fn mode_consider_location(&self) -> bool {
        self.consider_location
    }

    /// `ShapeBuild_ReShape::Apply(shape, until, buildmode)`.
    pub fn apply_buildmode(&mut self, shape: &Shape, until: ShapeEnum, buildmode: i32) -> Shape {
        if shape.is_null() {
            return shape.clone();
        }
        let (st_code, newsh) = self.status_shape(shape, false);
        if st_code != 0 {
            return newsh;
        }
        let st = shape.shape_type();
        if st == until {
            return newsh;
        }
        let mut modif = 0i32;
        let b = Builder;
        if matches!(st, ShapeEnum::Compound | ShapeEnum::CompSolid) {
            let c = b.make_compound();
            let mut it = TIter::new(shape, true, true);
            while it.more() {
                let sh = it.value().clone();
                it.next();
                let (stat, nsh) = self.status_shape(&sh, false);
                if stat != 0 {
                    modif = 1;
                }
                if stat >= 0 {
                    let _ = b.add(c.as_shape(), &nsh);
                }
            }
            if modif == 0 {
                return shape.clone();
            }
            return c.as_shape().clone();
        }
        if st == ShapeEnum::Solid {
            let c = b.make_compound();
            let s = b.make_solid();
            let mut it = TIter::new(shape, true, true);
            while it.more() {
                let sh = it.value().clone();
                it.next();
                let nsh = self.apply_buildmode(&sh, until, buildmode);
                if nsh.is_null() {
                    modif = -1;
                } else if nsh.shape_type() != ShapeEnum::Shell {
                    let mut nbsub = 0;
                    let mut exh = Explorer::find(&nsh, ShapeEnum::Shell);
                    while exh.more() {
                        let _ = b.add(s.as_shape(), exh.current());
                        nbsub += 1;
                        exh.next();
                    }
                    if nbsub == 0 {
                        modif = -1;
                    }
                    let _ = b.add(c.as_shape(), &nsh);
                } else {
                    if modif == 0 && !sh.is_equal(&nsh) {
                        modif = 1;
                    }
                    let _ = b.add(c.as_shape(), &nsh);
                    let _ = b.add(s.as_shape(), &nsh);
                }
            }
            if (modif < 0 && buildmode < 2) || (modif == 0 && buildmode < 1) {
                return c.as_shape().clone();
            }
            return s.as_shape().clone();
        }
        if st == ShapeEnum::Shell {
            let c = b.make_compound();
            let s = b.make_shell();
            let mut it = TIter::new(shape, true, true);
            while it.more() {
                let sh = it.value().clone();
                it.next();
                let nsh = self.apply_buildmode(&sh, until, buildmode);
                if nsh.is_null() {
                    modif = -1;
                } else if nsh.shape_type() != ShapeEnum::Face {
                    let mut nbsub = 0;
                    let mut exf = Explorer::find(&nsh, ShapeEnum::Face);
                    while exf.more() {
                        let _ = b.add(s.as_shape(), exf.current());
                        nbsub += 1;
                        exf.next();
                    }
                    if nbsub == 0 {
                        modif = -1;
                    }
                    let _ = b.add(c.as_shape(), &nsh);
                } else {
                    if modif == 0 && !sh.is_equal(&nsh) {
                        modif = 1;
                    }
                    let _ = b.add(c.as_shape(), &nsh);
                    let _ = b.add(s.as_shape(), &nsh);
                }
            }
            if (modif < 0 && buildmode < 2) || (modif == 0 && buildmode < 1) {
                return c.as_shape().clone();
            }
            let closed = bt::is_closed(s.as_shape());
            s.set_closed(closed);
            return s.as_shape().clone();
        }
        shape.clone()
    }

    /// `ShapeBuild_ReShape::Apply(theShape, theUntil)`.
    pub fn apply(&mut self, shape: &Shape, until: ShapeEnum) -> Shape {
        let mut in_flight = HashSet::new();
        self.apply_impl(shape, until, &mut in_flight)
    }

    fn apply_impl(&mut self, shape: &Shape, until: ShapeEnum, in_flight: &mut HashSet<usize>) -> Shape {
        self.status = encode_status(Status::Ok);
        if shape.is_null() {
            return shape.clone();
        }
        let mut new_shape = self.value(shape);
        if new_shape.is_null() {
            self.status = encode_status(Status::Done2);
            return new_shape;
        }
        let key = tkey(shape);
        if in_flight.contains(&key) {
            return new_shape;
        }
        let cons_loc = self.mode_consider_location();
        if (cons_loc && !new_shape.is_partner(shape)) || (!cons_loc && !new_shape.is_same(shape)) {
            in_flight.insert(key);
            let res = self.apply_impl(&new_shape, until, in_flight);
            in_flight.remove(&key);
            self.status |= encode_status(Status::Done1);
            return res;
        }
        let ast = shape.shape_type();
        if ast >= until {
            return new_shape;
        }
        if matches!(ast, ShapeEnum::Vertex | ShapeEnum::Shape) {
            return shape.clone();
        }

        let b = Builder;
        let mut result = shape.empty_copied();
        let orient = shape.orientation();
        result.set_orientation(Orientation::Forward);
        let mut modif = false;
        let mut loc_status = self.status;

        in_flight.insert(key);
        let mut it = TIter::new(shape, false, true);
        while it.more() {
            let sh = it.value().clone();
            it.next();
            new_shape = self.apply_impl(&sh, until, in_flight);
            if !new_shape.is_equal(&sh) {
                if decode_status(self.status, Status::Done4) {
                    loc_status |= encode_status(Status::Done4);
                }
                modif = true;
            }
            if new_shape.is_null() {
                loc_status |= encode_status(Status::Done4);
                continue;
            }
            loc_status |= encode_status(Status::Done3);
            if ast == ShapeEnum::Compound || new_shape.shape_type() == sh.shape_type() {
                let _ = b.add(&result, &new_shape);
                continue;
            }
            let mut nb_items = 0;
            let mut sub_it = TIter::new(&new_shape, true, true);
            while sub_it.more() {
                let sub_sh = sub_it.value().clone();
                sub_it.next();
                nb_items += 1;
                if sub_sh.shape_type() == sh.shape_type() {
                    let _ = b.add(&result, &sub_sh);
                } else {
                    loc_status |= encode_status(Status::Fail1);
                }
            }
            if nb_items == 0 {
                loc_status |= encode_status(Status::Fail1);
            }
        }
        in_flight.remove(&key);
        if !modif {
            return shape.clone();
        }

        if ast == ShapeEnum::Edge {
            if let (Some(res_e), Some(src_e)) = (result.clone().try_into().ok(), shape.clone().try_into().ok()) {
                ShapeBuildEdge.copy_ranges(&res_e, &src_e, 0.0, 1.0);
            }
        } else if matches!(ast, ShapeEnum::Wire | ShapeEnum::Shell) {
            let closed = bt::is_closed(&result);
            result.set_closed(closed);
        }
        result.set_orientation(orient);
        self.status = loc_status;

        if result.is_null() {
            self.base.remove(shape);
        } else {
            self.base.replace(shape, &result);
        }
        result
    }
}
