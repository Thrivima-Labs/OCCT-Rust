//! Port of OCCT 8.0.2 `ModelingData/TKBRep/BRepTools/BRepTools_History.{hxx,cxx}`.
//!
//! Tracks `Generated`, `Modified`, and `Removed` (`IsDeleted`) relations between
//! input and output shapes of types `Vertex`, `Edge`, `Face`, and `Solid`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::{HashMap, HashSet};

use occt_topo::{Shape, ShapeEnum};

use crate::shape_ext::ShapeKey;

/// Historical relation type (mirrors `BRepTools_History::TRelationType`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RelationType {
    Removed,
    Generated,
    Modified,
}

/// Shape history map (mirrors `BRepTools_History`).
///
/// Keyed by `ShapeKey` (`is_same`, ignoring orientation), matching
/// `TopTools_ShapeMapHasher`.
#[derive(Debug, Clone, Default)]
pub struct History {
    modified: HashMap<ShapeKey, Vec<Shape>>,
    generated: HashMap<ShapeKey, Vec<Shape>>,
    removed: HashSet<ShapeKey>,
}

impl History {
    pub fn new() -> Self {
        Self::default()
    }

    /// Returns `true` if `shape` is supported by history (`Vertex`, `Edge`, `Face`, `Solid`).
    #[inline]
    pub fn is_supported_type(shape: &Shape) -> bool {
        matches!(
            shape.shape_type(),
            ShapeEnum::Vertex | ShapeEnum::Edge | ShapeEnum::Face | ShapeEnum::Solid
        )
    }

    pub fn clear(&mut self) {
        self.modified.clear();
        self.generated.clear();
        self.removed.clear();
    }

    pub fn add_generated(&mut self, initial: &Shape, generated: &Shape) {
        if !self.prepare_generated(initial, generated) {
            return;
        }
        let list = self.generated.entry(ShapeKey(initial.clone())).or_default();
        if !list.iter().any(|s| s.is_same(generated)) {
            list.push(generated.clone());
        }
    }

    pub fn add_modified(&mut self, initial: &Shape, modified: &Shape) {
        if !self.prepare_modified(initial, modified) {
            return;
        }
        let list = self.modified.entry(ShapeKey(initial.clone())).or_default();
        if !list.iter().any(|s| s.is_same(modified)) {
            list.push(modified.clone());
        }
    }

    pub fn remove(&mut self, removed: &Shape) {
        if !Self::is_supported_type(removed) {
            return;
        }
        let key = ShapeKey(removed.clone());
        self.modified.remove(&key);
        self.removed.insert(key);
    }

    pub fn replace_generated(&mut self, initial: &Shape, generated: &Shape) {
        if !self.prepare_generated(initial, generated) {
            return;
        }
        self.generated
            .insert(ShapeKey(initial.clone()), vec![generated.clone()]);
    }

    pub fn replace_modified(&mut self, initial: &Shape, modified: &Shape) {
        if !self.prepare_modified(initial, modified) {
            return;
        }
        self.modified
            .insert(ShapeKey(initial.clone()), vec![modified.clone()]);
    }

    pub fn generated(&self, initial: &Shape) -> &[Shape] {
        if !(initial.is_null() || Self::is_supported_type(initial)) {
            return &[];
        }
        self.generated
            .get(&ShapeKey(initial.clone()))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    pub fn modified(&self, initial: &Shape) -> &[Shape] {
        if !Self::is_supported_type(initial) {
            return &[];
        }
        self.modified
            .get(&ShapeKey(initial.clone()))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    pub fn is_removed(&self, initial: &Shape) -> bool {
        if !Self::is_supported_type(initial) {
            return false;
        }
        self.removed.contains(&ShapeKey(initial.clone()))
    }

    pub fn has_generated(&self) -> bool {
        !self.generated.is_empty()
    }

    pub fn has_modified(&self) -> bool {
        !self.modified.is_empty()
    }

    pub fn has_removed(&self) -> bool {
        !self.removed.is_empty()
    }

    pub fn nb_removed(&self) -> usize {
        self.removed.len()
    }

    pub fn nb_modified(&self) -> usize {
        self.modified.len()
    }

    pub fn nb_generated(&self) -> usize {
        self.generated.len()
    }

    /// Merges the subsequent history `h23` into `self` (`BRepTools_History::Merge`).
    pub fn merge(&mut self, h23: &History) {
        if !(h23.has_modified() || h23.has_generated() || h23.has_removed()) {
            return;
        }

        let mut r_propagated: HashSet<ShapeKey> = HashSet::new();
        let mut mg_propagated: HashSet<ShapeKey> = HashSet::new();

        // Propagate R23, M23, G23 into G12 and M12.
        let mut extra_gen: Vec<(ShapeKey, Vec<Shape>)> = Vec::new();
        for ai in 0..2 {
            let map = if ai == 0 {
                &mut self.generated
            } else {
                &mut self.modified
            };
            for (k1, l12) in map.iter_mut() {
                let mut add_g: Vec<Shape> = Vec::new();
                let mut add_m: Vec<Shape> = Vec::new();
                let mut kept: Vec<Shape> = Vec::with_capacity(l12.len());
                for s2 in l12.iter() {
                    let k2 = ShapeKey(s2.clone());
                    if h23.removed.contains(&k2) {
                        r_propagated.insert(k2);
                    } else {
                        if let Some(g23) = h23.generated.get(&k2) {
                            add_g.extend(g23.iter().cloned());
                            mg_propagated.insert(k2.clone());
                        }
                        if let Some(m23) = h23.modified.get(&k2) {
                            if ai == 0 {
                                add_g.extend(m23.iter().cloned());
                            } else {
                                add_m.extend(m23.iter().cloned());
                            }
                            mg_propagated.insert(k2);
                        } else {
                            kept.push(s2.clone());
                        }
                    }
                }
                if ai == 0 {
                    kept.extend(add_g);
                } else {
                    kept.extend(add_m);
                    if !add_g.is_empty() {
                        extra_gen.push((k1.clone(), add_g));
                    }
                }
                *l12 = kept;
            }
        }
        for (k1, add_g) in extra_gen {
            let list = self.generated.entry(k1).or_default();
            list.extend(add_g);
        }

        // Propagate unlinked G23 and M23 directly.
        for (k2, v2) in &h23.generated {
            if !mg_propagated.contains(k2) {
                self.generated
                    .entry(k2.clone())
                    .or_default()
                    .extend(v2.iter().cloned());
                self.removed.remove(k2);
            }
        }
        for (k2, v2) in &h23.modified {
            if !mg_propagated.contains(k2) {
                self.modified
                    .entry(k2.clone())
                    .or_default()
                    .extend(v2.iter().cloned());
                self.removed.remove(k2);
            }
        }

        // Unbind empty lists and mark removed.
        let empty_g: Vec<ShapeKey> = self
            .generated
            .iter()
            .filter(|(_, v)| v.is_empty())
            .map(|(k, _)| k.clone())
            .collect();
        for k in empty_g {
            self.removed.insert(k.clone());
            self.generated.remove(&k);
        }
        let empty_m: Vec<ShapeKey> = self
            .modified
            .iter()
            .filter(|(_, v)| v.is_empty())
            .map(|(k, _)| k.clone())
            .collect();
        for k in empty_m {
            self.removed.insert(k.clone());
            self.modified.remove(&k);
        }

        // Propagate unlinked R23 directly.
        for k2 in &h23.removed {
            if !r_propagated.contains(k2)
                && !self.modified.contains_key(k2)
                && !self.generated.contains_key(k2)
            {
                self.removed.insert(k2.clone());
            }
        }
    }

    fn prepare_generated(&mut self, initial: &Shape, generated: &Shape) -> bool {
        if !(initial.is_null() || Self::is_supported_type(initial)) {
            return false;
        }
        let key = ShapeKey(initial.clone());
        if let Some(list) = self.modified.get_mut(&key) {
            list.retain(|s| !s.is_same(generated));
        }
        true
    }

    fn prepare_modified(&mut self, initial: &Shape, modified: &Shape) -> bool {
        if !Self::is_supported_type(initial) {
            return false;
        }
        let key = ShapeKey(initial.clone());
        self.removed.remove(&key);
        if let Some(list) = self.generated.get_mut(&key) {
            list.retain(|s| !s.is_same(modified));
        }
        true
    }
}
