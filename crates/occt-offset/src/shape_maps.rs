//! Shape map aliases and ports of `BRepAlgo_AsDes` and `BRepAlgo_Image`.
//!
//! OCCT 8.0.2 sources:
//! - `ModelingAlgorithms/TKBool/BRepAlgo/BRepAlgo_AsDes.cxx`
//! - `ModelingAlgorithms/TKBool/BRepAlgo/BRepAlgo_Image.cxx`
//! - `BRepOffset_DataMapOfShapeListOfInterval.hxx`
//! - `BRepOffset_DataMapOfShapeMapOfShape.hxx`
//! - `BRepOffset_DataMapOfShapeOffset.hxx`
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};

use occt_bop::{OrientedShapeKey, ShapeKey};
use occt_topo::{Explorer, Shape, ShapeEnum};

use crate::error::{Error, Result};
use crate::interval::ListOfInterval;

/// Port of `BRepOffset_DataMapOfShapeListOfInterval`.
pub type DataMapOfShapeListOfInterval = HashMap<ShapeKey, ListOfInterval>;

/// Port of `BRepOffset_DataMapOfShapeMapOfShape`.
pub type DataMapOfShapeMapOfShape = HashMap<ShapeKey, HashSet<ShapeKey>>;

/// Helper to create a shape with a given orientation.
#[inline]
pub(crate) fn oriented_clone(s: &Shape, ori: occt_topo::Orientation) -> Shape {
    let mut out = s.clone();
    out.set_orientation(ori);
    out
}

/// Helper to reverse a shape without mutating the input handle.
#[inline]
pub(crate) fn reversed_clone(s: &Shape) -> Shape {
    let mut out = s.clone();
    out.reverse();
    out
}

/// Helper: replace `old_s` with `new_s` in a list, preserving orientation and uniqueness.
fn replace_in_list(old_s: &Shape, new_s: &Shape, list: &mut Vec<Shape>) {
    let mut seen: HashSet<OrientedShapeKey> =
        list.iter().cloned().map(OrientedShapeKey).collect();
    let mut i = 0;
    while i < list.len() {
        if list[i].is_same(old_s) {
            let o = list[i].orientation();
            let candidate = oriented_clone(new_s, o);
            if seen.insert(OrientedShapeKey(candidate.clone())) {
                list[i] = candidate;
                i += 1;
            } else {
                list.remove(i);
            }
        } else {
            i += 1;
        }
    }
}

/// Helper: remove first occurrence matching `is_same(s)`.
fn remove_in_list(s: &Shape, list: &mut Vec<Shape>) {
    if let Some(pos) = list.iter().position(|x| x.is_same(s)) {
        list.remove(pos);
    }
}

/// Port of `BRepAlgo_AsDes` (bidirectional ascendant/descendant map).
#[derive(Debug, Clone, Default)]
pub struct AsDes {
    up: HashMap<ShapeKey, Vec<Shape>>,
    down: HashMap<ShapeKey, Vec<Shape>>,
}

impl AsDes {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add(&mut self, s: &Shape, ss: &Shape) {
        self.down
            .entry(ShapeKey(s.clone()))
            .or_default()
            .push(ss.clone());
        self.up
            .entry(ShapeKey(ss.clone()))
            .or_default()
            .push(s.clone());
    }

    pub fn add_list(&mut self, s: &Shape, ss: &[Shape]) {
        for item in ss {
            self.add(s, item);
        }
    }

    pub fn clear(&mut self) {
        self.up.clear();
        self.down.clear();
    }

    pub fn has_ascendant(&self, s: &Shape) -> bool {
        self.up.contains_key(&ShapeKey(s.clone()))
    }

    pub fn has_descendant(&self, s: &Shape) -> bool {
        self.down.contains_key(&ShapeKey(s.clone()))
    }

    pub fn ascendant(&self, s: &Shape) -> &[Shape] {
        self.up
            .get(&ShapeKey(s.clone()))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    pub fn descendant(&self, s: &Shape) -> &[Shape] {
        self.down
            .get(&ShapeKey(s.clone()))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    pub fn change_descendant(&mut self, s: &Shape) -> Option<&mut Vec<Shape>> {
        self.down.get_mut(&ShapeKey(s.clone()))
    }

    pub fn has_common_descendant(&self, s1: &Shape, s2: &Shape) -> Vec<Shape> {
        let mut lc = Vec::new();
        if self.has_descendant(s1) && self.has_descendant(s2) {
            for ds1 in self.descendant(s1) {
                for ads1 in self.ascendant(ds1) {
                    if ads1.is_same(s2) {
                        lc.push(ds1.clone());
                    }
                }
            }
        }
        lc
    }

    fn back_replace(&mut self, old_s: &Shape, new_s: &Shape, list: &[Shape], in_up: bool) {
        let map = if in_up {
            &mut self.up
        } else {
            &mut self.down
        };
        for s in list {
            if let Some(target) = map.get_mut(&ShapeKey(s.clone())) {
                replace_in_list(old_s, new_s, target);
            }
        }
    }

    pub fn replace(&mut self, old_s: &Shape, new_s: &Shape) {
        let old_k = ShapeKey(old_s.clone());
        let new_k = ShapeKey(new_s.clone());
        for i in 0..2 {
            let ls_old = {
                let map = if i == 0 {
                    &mut self.up
                } else {
                    &mut self.down
                };
                match map.remove(&old_k) {
                    Some(v) => v,
                    None => continue,
                }
            };
            let in_up = i != 0;
            self.back_replace(old_s, new_s, &ls_old, in_up);

            let map = if i == 0 {
                &mut self.up
            } else {
                &mut self.down
            };
            if let Some(ls_new) = map.get_mut(&new_k) {
                let mut seen: HashSet<OrientedShapeKey> =
                    ls_new.iter().cloned().map(OrientedShapeKey).collect();
                for s in ls_old {
                    if seen.insert(OrientedShapeKey(s.clone())) {
                        ls_new.push(s);
                    }
                }
            } else {
                let mut seen = HashSet::new();
                let filtered: Vec<Shape> = ls_old
                    .into_iter()
                    .filter(|s| seen.insert(OrientedShapeKey(s.clone())))
                    .collect();
                map.insert(new_k.clone(), filtered);
            }
        }
    }

    pub fn remove(&mut self, ss: &Shape) -> Result<()> {
        let k = ShapeKey(ss.clone());
        if self.down.contains_key(&k) {
            return Err(Error::Construction("BRepAlgo_AsDes::Remove"));
        }
        let asc = self
            .up
            .remove(&k)
            .ok_or(Error::Construction("BRepAlgo_AsDes::Remove"))?;
        for parent in asc {
            if let Some(children) = self.down.get_mut(&ShapeKey(parent)) {
                remove_in_list(ss, children);
            }
        }
        Ok(())
    }
}

/// Port of `BRepAlgo_Image` (root -> image(s) history mapping).
///
/// Note: `image` returns an owned `Vec<Shape>` rather than a reference to a
/// shared static list (avoiding OCCT's static-buffer aliasing bug in
/// `BRepAlgo_Image::Image`).
#[derive(Debug, Clone, Default)]
pub struct Image {
    roots: Vec<Shape>,
    up: HashMap<ShapeKey, Shape>,
    down: HashMap<ShapeKey, Vec<Shape>>,
}

impl Image {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn set_root(&mut self, s: &Shape) {
        self.roots.push(s.clone());
    }

    pub fn bind(&mut self, old_s: &Shape, new_s: &Shape) -> Result<()> {
        let k = ShapeKey(old_s.clone());
        if self.down.contains_key(&k) {
            return Err(Error::Construction("BRepAlgo_Image::Bind"));
        }
        self.down.insert(k, vec![new_s.clone()]);
        self.up.insert(ShapeKey(new_s.clone()), old_s.clone());
        Ok(())
    }

    pub fn bind_list(&mut self, old_s: &Shape, list: &[Shape]) -> Result<()> {
        if self.has_image(old_s) {
            return Err(Error::Construction("BRepAlgo_Image::Bind"));
        }
        for item in list {
            if !self.has_image(old_s) {
                self.bind(old_s, item)?;
            } else {
                self.add(old_s, item)?;
            }
        }
        Ok(())
    }

    pub fn clear(&mut self) {
        self.roots.clear();
        self.up.clear();
        self.down.clear();
    }

    pub fn add(&mut self, old_s: &Shape, new_s: &Shape) -> Result<()> {
        let list = self
            .down
            .get_mut(&ShapeKey(old_s.clone()))
            .ok_or(Error::Construction("BRepAlgo_Image::Add"))?;
        list.push(new_s.clone());
        self.up.insert(ShapeKey(new_s.clone()), old_s.clone());
        Ok(())
    }

    pub fn add_list(&mut self, old_s: &Shape, list: &[Shape]) -> Result<()> {
        for item in list {
            self.add(old_s, item)?;
        }
        Ok(())
    }

    pub fn remove(&mut self, s: &Shape) -> Result<()> {
        let k = ShapeKey(s.clone());
        let old_s = self
            .up
            .remove(&k)
            .ok_or(Error::Construction("BRepAlgo_Image::Remove"))?;
        let old_k = ShapeKey(old_s);
        let remove_key = if let Some(list) = self.down.get_mut(&old_k) {
            remove_in_list(s, list);
            list.is_empty()
        } else {
            false
        };
        if remove_key {
            self.down.remove(&old_k);
        }
        Ok(())
    }

    pub fn roots(&self) -> &[Shape] {
        &self.roots
    }

    pub fn is_image(&self, s: &Shape) -> bool {
        self.up.contains_key(&ShapeKey(s.clone()))
    }

    pub fn image_from(&self, s: &Shape) -> Result<&Shape> {
        self.up
            .get(&ShapeKey(s.clone()))
            .ok_or(Error::Construction("BRepAlgo_Image::ImageFrom"))
    }

    pub fn root(&self, s: &Shape) -> Result<&Shape> {
        let k = ShapeKey(s.clone());
        let s1_ref = self
            .up
            .get(&k)
            .ok_or(Error::Construction("BRepAlgo_Image::FirstImageFrom"))?;
        if s1_ref.is_same(s) {
            return Ok(s1_ref);
        }
        let mut s1 = s1_ref.clone();
        let mut s2 = s.clone();
        while let Some(next) = self.up.get(&ShapeKey(s1.clone())) {
            s2 = s1;
            s1 = next.clone();
            if s1.is_same(&s2) {
                break;
            }
        }
        self.up
            .get(&ShapeKey(s2))
            .ok_or(Error::Construction("BRepAlgo_Image::FirstImageFrom"))
    }

    pub fn has_image(&self, s: &Shape) -> bool {
        self.down.contains_key(&ShapeKey(s.clone()))
    }

    pub fn image(&self, s: &Shape) -> Vec<Shape> {
        match self.down.get(&ShapeKey(s.clone())) {
            Some(v) => v.clone(),
            None => vec![s.clone()],
        }
    }

    pub fn last_image(&self, s: &Shape, out: &mut Vec<Shape>) {
        match self.down.get(&ShapeKey(s.clone())) {
            None => out.push(s.clone()),
            Some(list) => {
                for item in list {
                    if item.is_same(s) {
                        out.push(s.clone());
                    } else {
                        self.last_image(item, out);
                    }
                }
            }
        }
    }

    pub fn compact(&mut self) {
        let mut map: HashMap<ShapeKey, Vec<Shape>> = HashMap::new();
        for s in &self.roots {
            let mut li = Vec::new();
            if self.has_image(s) {
                self.last_image(s, &mut li);
            }
            map.insert(ShapeKey(s.clone()), li);
        }
        self.up.clear();
        self.down.clear();
        let roots = self.roots.clone();
        for s in roots {
            if let Some(li) = map.remove(&ShapeKey(s.clone())) {
                let _ = self.bind_list(&s, &li);
            }
        }
    }

    pub fn filter(&mut self, s: &Shape, t: ShapeEnum) {
        let mut keep = HashSet::new();
        let mut exp = Explorer::find(s, t);
        while exp.more() {
            keep.insert(ShapeKey(exp.current().clone()));
            exp.next();
        }
        loop {
            let to_remove = self
                .up
                .keys()
                .find(|k| k.0.shape_type() == t && !keep.contains(*k))
                .cloned();
            match to_remove {
                Some(k) => {
                    let _ = self.remove(&k.0);
                }
                None => break,
            }
        }
    }

    pub fn remove_root(&mut self, root: &Shape) {
        let Some(pos) = self.roots.iter().position(|r| r.is_same(root)) else {
            return;
        };
        self.roots.remove(pos);
        let rk = ShapeKey(root.clone());
        if let Some(imgs) = self.down.remove(&rk) {
            for img in imgs {
                let ik = ShapeKey(img);
                if let Some(old) = self.up.get(&ik) {
                    if old.is_same(root) {
                        self.up.remove(&ik);
                    }
                }
            }
        }
    }

    pub fn replace_root(&mut self, old_root: &Shape, new_root: &Shape) {
        if !self.has_image(old_root) {
            return;
        }
        let img = self.image(old_root);
        if self.has_image(new_root) {
            let _ = self.add_list(new_root, &img);
        } else {
            let _ = self.bind_list(new_root, &img);
        }
        self.set_root(new_root);
        self.remove_root(old_root);
    }
}
