//! Port of `BRepOffsetAPI_MakeThickSolid.hxx` / `BRepOffsetAPI_MakeThickSolid.cxx`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_brepbuilder::MakeSolid;
use occt_gp::precision;
use occt_sewing::Sewing;
use occt_topo::{Explorer, Face, Shape, ShapeEnum, Shell};

use crate::enums::{JoinType, OffsetAlgoKind, OffsetMode};
use crate::make_offset::MakeOffset;
use crate::make_simple_offset::MakeSimpleOffset;
use crate::shape_maps::reversed_clone;

/// Port of `BRepOffsetAPI_MakeThickSolid`.
pub struct MakeThickSolid {
    last_used_algo: OffsetAlgoKind,
    offset_shape: MakeOffset,
    simple_offset_shape: MakeSimpleOffset,
    shape: Shape,
    done: bool,
    generated: Vec<Shape>,
}

impl Default for MakeThickSolid {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeThickSolid {
    pub fn new() -> Self {
        let mut simple = MakeSimpleOffset::new();
        simple.set_build_solid_flag(true);
        Self {
            last_used_algo: OffsetAlgoKind::None,
            offset_shape: MakeOffset::new(),
            simple_offset_shape: simple,
            shape: Shape::default(),
            done: false,
            generated: Vec::new(),
        }
    }

    pub fn make_thick_solid_by_join(
        &mut self,
        s: &Shape,
        closing_faces: &[Face],
        offset: f64,
        tol: f64,
        mode: OffsetMode,
        intersection: bool,
        self_inter: bool,
        join: JoinType,
        remove_int_edges: bool,
    ) {
        self.done = false;
        self.shape = Shape::default();
        self.last_used_algo = OffsetAlgoKind::Join;

        self.offset_shape.initialize(
            s,
            offset,
            tol.max(precision::confusion()),
            mode,
            intersection,
            self_inter,
            join,
            false,
            remove_int_edges,
        );
        for f in closing_faces {
            self.offset_shape.add_face(f);
        }

        self.offset_shape.make_thick_solid();
        if !self.offset_shape.is_done() {
            return;
        }
        self.shape = self.offset_shape.shape().clone();
        self.done = true;
    }

    /// A hollow with no opening: the solid less its inner parallel body (`offset < 0`), or its outer
    /// parallel body less the solid (`offset > 0`). One solid bounded by the outside and a closed cavity
    /// facing in. Not in OCCT, whose `MakeThickSolid` with no closing faces returns the offset shape
    /// alone (see docs/STATUS.md, "Deliberate departures"). The parallel body is `MakeOffset`'s
    /// (skin mode, the join given); the difference is the boolean Cut, so a cavity that comes out
    /// touching the outside still gives the right set. Not done when `s` is not one closed solid, when the
    /// offset fails, or when the cut leaves nothing or more than one solid.
    #[allow(clippy::too_many_arguments)]
    pub fn make_closed_hollow_by_join(
        &mut self,
        s: &Shape,
        offset: f64,
        tol: f64,
        intersection: bool,
        self_inter: bool,
        join: JoinType,
    ) {
        self.done = false;
        self.shape = Shape::default();
        self.last_used_algo = OffsetAlgoKind::Join;
        if offset.abs() <= precision::confusion() || single_closed_solid(s).is_none() {
            return;
        }
        self.offset_shape.initialize(
            s,
            offset,
            tol.max(precision::confusion()),
            OffsetMode::Skin,
            intersection,
            self_inter,
            join,
            false,
            false,
        );
        self.offset_shape.make_offset_shape();
        if !self.offset_shape.is_done() {
            return;
        }
        let parallel = self.offset_shape.shape().clone();
        if single_closed_solid(&parallel).is_none() {
            return;
        }
        let (outer, inner) = if offset < 0.0 { (s.clone(), parallel) } else { (parallel, s.clone()) };
        let mut cut = occt_bop::Cut::new(outer, inner);
        cut.build();
        if !cut.is_done() || cut.has_errors() {
            return;
        }
        let r = cut.shape().clone();
        let mut solids = Explorer::new(&r, ShapeEnum::Solid, ShapeEnum::Shape);
        let Some(solid) = solids.more().then(|| solids.current().clone()) else { return };
        solids.next();
        if solids.more() {
            return;
        }
        self.shape = fix_hollow_void_orientation(solid);
        self.done = true;
    }

    /// Thicken one or more faces (sewing connected faces into a single sheet when multiple faces
    /// are given) by `thickness` along their outward normals with the given corner `join` type.
    pub fn make_thick_solid_faces(
        &mut self,
        faces: &[Face],
        thickness: f64,
        tol: f64,
        join: JoinType,
    ) {
        self.done = false;
        self.shape = Shape::default();
        self.last_used_algo = OffsetAlgoKind::Join;
        if faces.is_empty() || !thickness.is_finite() || thickness.abs() <= precision::confusion() {
            return;
        }
        let sheet = if faces.len() == 1 {
            faces[0].as_shape().clone()
        } else {
            let mut sw = Sewing::new(tol.max(1e-6), true, true, true, false);
            for f in faces {
                if sw.add(f.as_shape()).is_err() {
                    return;
                }
            }
            if sw.perform().is_err() {
                return;
            }
            sw.sewed_shape().clone()
        };
        self.offset_shape.initialize(
            &sheet,
            thickness,
            tol.max(precision::confusion()),
            OffsetMode::Skin,
            false,
            false,
            join,
            true,
            false,
        );
        self.offset_shape.make_offset_shape();
        if !self.offset_shape.is_done() {
            return;
        }
        self.shape = self.offset_shape.shape().clone();
        self.done = true;
    }

    pub fn make_thick_solid_by_simple(&mut self, s: &Shape, offset_value: f64) {
        self.done = false;
        self.shape = Shape::default();
        self.last_used_algo = OffsetAlgoKind::Simple;

        self.simple_offset_shape.initialize(s, offset_value);
        self.simple_offset_shape.perform();
        if !self.simple_offset_shape.is_done() {
            return;
        }
        self.shape = self.simple_offset_shape.get_result_shape().clone();
        self.done = true;
    }

    /// A sheet (face or open shell) thickened by `below` against its normals and `above` along them (neither
    /// negative, not both 0), by the simple algorithm: the faces moved by their own offset surfaces, walls ruled
    /// between the boundaries. Not in OCCT, which thickens to one side only (see docs/STATUS.md, "Deliberate
    /// departures"): the sheet is first moved by `-below` (`BRepOffset_MakeSimpleOffset` without walls), and
    /// that is thickened by `above + below` as `make_thick_solid_by_simple` does. The solid is oriented to
    /// enclose a positive volume.
    pub fn make_thick_solid_by_simple_both_sides(&mut self, s: &Shape, below: f64, above: f64) {
        self.done = false;
        self.shape = Shape::default();
        self.last_used_algo = OffsetAlgoKind::Simple;
        if below < 0.0 || above < 0.0 || below + above <= precision::confusion() {
            return;
        }
        let base = if below > 0.0 {
            let mut moved = MakeSimpleOffset::new();
            moved.initialize(s, -below);
            moved.perform();
            if !moved.is_done() {
                return;
            }
            moved.get_result_shape().clone()
        } else {
            s.clone()
        };
        self.simple_offset_shape.initialize(&base, above + below);
        self.simple_offset_shape.perform();
        if !self.simple_offset_shape.is_done() {
            return;
        }
        let solid = self.simple_offset_shape.get_result_shape().clone();
        let Ok(vp) = occt_gprop::volume_properties(&solid, false, false) else { return };
        self.shape = if vp.mass() < 0.0 { solid.reversed() } else { solid };
        self.done = true;
    }

    pub fn make_offset(&self) -> &MakeOffset {
        &self.offset_shape
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn shape(&self) -> &Shape {
        &self.shape
    }

    pub fn modified(&mut self, f: &Shape) -> &[Shape] {
        self.generated.clear();
        if self.last_used_algo == OffsetAlgoKind::Join
            && self.offset_shape.offset_faces_from_shapes().has_image(f)
        {
            if self
                .offset_shape
                .closing_faces()
                .iter()
                .any(|cf| cf.is_same(f))
            {
                let mut imgs = Vec::new();
                self.offset_shape
                    .offset_faces_from_shapes()
                    .last_image(f, &mut imgs);
                for img in &mut imgs {
                    *img = reversed_clone(img);
                }
                self.generated = imgs;
            }
        } else if self.last_used_algo == OffsetAlgoKind::Simple {
            let m = self.simple_offset_shape.modified(f);
            if !m.is_null() {
                self.generated.push(m);
            }
        }
        &self.generated
    }
}

/// The one solid of `s` (a solid, or a compound holding just one), if its shells are closed.
fn single_closed_solid(s: &Shape) -> Option<Shape> {
    let mut ex = Explorer::new(s, ShapeEnum::Solid, ShapeEnum::Shape);
    let solid = ex.more().then(|| ex.current().clone())?;
    ex.next();
    if ex.more() {
        return None;
    }
    let mut shells = Explorer::new(&solid, ShapeEnum::Shell, ShapeEnum::Shape);
    let mut any = false;
    while shells.more() {
        if !occt_topo::brep::tool::is_closed(shells.current()) {
            return None;
        }
        any = true;
        shells.next();
    }
    any.then_some(solid)
}

/// Ensure a multi-shell hollow solid has its outer shell (largest |volume|) oriented positively
/// and every internal void shell oriented negatively (pointing inward into the cavity).
fn fix_hollow_void_orientation(solid: Shape) -> Shape {
    let mut shells: Vec<(Shell, f64)> = Vec::new();
    let mut ex = Explorer::find(&solid, ShapeEnum::Shell);
    while ex.more() {
        let sh = Shell::from_shape_unchecked(ex.current().clone());
        ex.next();
        let vol = MakeSolid::from_shells(std::slice::from_ref(&sh))
            .ok()
            .and_then(|ms| occt_gprop::volume_properties(ms.shape(), false, false).ok())
            .map(|gp| gp.mass())
            .unwrap_or(0.0);
        shells.push((sh, vol));
    }
    if shells.len() < 2 {
        return solid;
    }
    let Some((outer_idx, _)) = shells
        .iter()
        .enumerate()
        .max_by(|(_, (_, va)), (_, (_, vb))| va.abs().total_cmp(&vb.abs()))
    else {
        return solid;
    };
    let mut needs_fix = false;
    let mut fixed_shells = Vec::with_capacity(shells.len());
    for (i, (sh, vol)) in shells.into_iter().enumerate() {
        if i == outer_idx {
            if vol < 0.0 {
                needs_fix = true;
                fixed_shells.push(sh.reversed());
            } else {
                fixed_shells.push(sh);
            }
        } else if vol > 0.0 {
            needs_fix = true;
            fixed_shells.push(sh.reversed());
        } else {
            fixed_shells.push(sh);
        }
    }
    if !needs_fix {
        return solid;
    }
    MakeSolid::from_shells(&fixed_shells)
        .map(|ms| ms.shape().clone())
        .unwrap_or(solid)
}
