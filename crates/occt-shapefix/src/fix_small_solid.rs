// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_FixSmallSolid.{hxx,cxx}
// Copyright (c) 2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_FixSmallSolid.{hxx,cxx}`: detect, remove, or merge small solids by volume
//! and width-factor thresholds.

use std::collections::HashMap;

use occt_gp::precision;
use occt_gprop::brep_gprop;
use occt_shapeanalysis::shape_build::ShapeBuildReShape;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Shape, ShapeEnum, Shell};

use crate::root::ShapeFixRoot;

fn shape_key(s: &Shape) -> (usize, usize) {
    (s.tshape_addr(), s.location().hash_code() as usize)
}

fn is_valid_input(s: &Shape) -> bool {
    !s.is_null()
        && matches!(
            s.shape_type(),
            ShapeEnum::Compound | ShapeEnum::CompSolid | ShapeEnum::Solid
        )
}

fn shape_area(s: &Shape) -> f64 {
    brep_gprop::surface_properties(s, false)
        .map(|g| g.mass())
        .unwrap_or(0.0)
}

fn shape_volume(s: &Shape) -> f64 {
    brep_gprop::volume_properties(s, false, false)
        .map(|g| g.mass())
        .unwrap_or(0.0)
}

/// `ShapeFix_FixSmallSolid`.
#[derive(Clone)]
pub struct ShapeFixFixSmallSolid {
    pub root: ShapeFixRoot,
    fix_mode: i32,
    volume_threshold: f64,
    width_factor_threshold: f64,
}

impl Default for ShapeFixFixSmallSolid {
    fn default() -> Self {
        Self {
            root: ShapeFixRoot::new(),
            fix_mode: 0,
            volume_threshold: precision::infinite(),
            width_factor_threshold: precision::infinite(),
        }
    }
}

impl ShapeFixFixSmallSolid {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ShapeFix_FixSmallSolid::SetFixMode`: 0 = both, 1 = width factor only, 2 = volume only.
    pub fn set_fix_mode(&mut self, mode: i32) {
        self.fix_mode = if !(0..=2).contains(&mode) { 0 } else { mode };
    }

    /// `ShapeFix_FixSmallSolid::SetVolumeThreshold`.
    pub fn set_volume_threshold(&mut self, threshold: f64) {
        self.volume_threshold = if threshold >= 0.0 {
            threshold
        } else {
            precision::infinite()
        };
    }

    /// `ShapeFix_FixSmallSolid::SetWidthFactorThreshold`.
    pub fn set_width_factor_threshold(&mut self, threshold: f64) {
        self.width_factor_threshold = if threshold >= 0.0 {
            threshold
        } else {
            precision::infinite()
        };
    }

    fn is_used_width_factor_threshold(&self) -> bool {
        self.fix_mode == 0 || self.fix_mode == 1
    }

    fn is_used_volume_threshold(&self) -> bool {
        self.fix_mode == 0 || self.fix_mode == 2
    }

    fn is_thresholds_set(&self) -> bool {
        (self.is_used_volume_threshold() && self.volume_threshold < precision::infinite())
            || (self.is_used_width_factor_threshold()
                && self.width_factor_threshold < precision::infinite())
    }

    fn is_small(&self, solid: &Shape) -> bool {
        let vol = shape_volume(solid);
        if self.is_used_volume_threshold() && vol > self.volume_threshold {
            return false;
        }
        if self.is_used_width_factor_threshold() && self.width_factor_threshold < precision::infinite()
        {
            let area = shape_area(solid);
            if vol > self.width_factor_threshold * area * 0.5 {
                return false;
            }
        }
        true
    }

    /// `ShapeFix_FixSmallSolid::Remove`.
    pub fn remove(&self, shape: &Shape, context: &mut ShapeBuildReShape) -> Shape {
        if !self.is_thresholds_set() || !is_valid_input(shape) {
            return shape.clone();
        }
        let mut iter = Explorer::find(shape, ShapeEnum::Solid);
        while iter.more() {
            let solid = iter.current().clone();
            if self.is_small(&solid) {
                context.remove(&solid);
            }
            iter.next();
        }
        context.apply(shape, ShapeEnum::Shape)
    }

    /// `ShapeFix_FixSmallSolid::Merge`.
    pub fn merge(&self, shape: &Shape, context: &mut ShapeBuildReShape) -> Shape {
        if !self.is_thresholds_set() || !is_valid_input(shape) {
            return shape.clone();
        }
        // Separate non-small and small solids; map outer faces of non-small shells.
        let mut map_face_to_shell: HashMap<(usize, usize), Option<Shell>> = HashMap::new();
        let mut small_solids: Vec<Shape> = Vec::new();
        let mut iter = Explorer::find(shape, ShapeEnum::Solid);
        while iter.more() {
            let solid = iter.current().clone();
            if self.is_small(&solid) {
                small_solids.push(solid);
            } else {
                let mut sh_it = TIter::new(&solid, true, true);
                while sh_it.more() {
                    if let Ok(sh) = Shell::try_from(sh_it.value().clone()) {
                        let mut f_it = TIter::new(sh.as_shape(), true, true);
                        while f_it.more() {
                            if f_it.value().shape_type() == ShapeEnum::Face {
                                let fk = shape_key(f_it.value());
                                map_face_to_shell
                                    .entry(fk)
                                    .and_modify(|v| *v = None)
                                    .or_insert(Some(sh.clone()));
                            }
                            f_it.next();
                        }
                    }
                    sh_it.next();
                }
            }
            iter.next();
        }

        let b = Builder;
        for s_solid in &small_solids {
            // Find outer shell with greatest shared face area.
            let mut shared_areas: HashMap<(usize, usize), (Shell, f64)> = HashMap::new();
            let mut sh_it = TIter::new(s_solid, true, true);
            while sh_it.more() {
                if let Ok(s_sh) = Shell::try_from(sh_it.value().clone()) {
                    let mut f_it = TIter::new(s_sh.as_shape(), true, true);
                    while f_it.more() {
                        let f = f_it.value();
                        if f.shape_type() == ShapeEnum::Face {
                            if let Some(Some(outer_sh)) = map_face_to_shell.get(&shape_key(f)) {
                                let ok = shape_key(outer_sh.as_shape());
                                let area = shape_area(f);
                                shared_areas
                                    .entry(ok)
                                    .and_modify(|(_, a)| *a += area)
                                    .or_insert((outer_sh.clone(), area));
                            }
                        }
                        f_it.next();
                    }
                }
                sh_it.next();
            }

            if let Some((_, (target_sh, _))) = shared_areas
                .into_iter()
                .max_by(|a, b| a.1 .1.partial_cmp(&b.1 .1).unwrap_or(std::cmp::Ordering::Equal))
            {
                let merged = b.make_shell();
                let mut f_it = TIter::new(target_sh.as_shape(), true, true);
                while f_it.more() {
                    let _ = b.add(merged.as_shape(), f_it.value());
                    f_it.next();
                }
                context.replace(target_sh.as_shape(), merged.as_shape());
                context.remove(s_solid);
            } else {
                context.remove(s_solid);
            }
        }

        context.apply(shape, ShapeEnum::Shape)
    }
}
