//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKBO/BRepAlgoAPI/BRepAlgoAPI_Section.{hxx,cxx}`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::sync::Arc;

use occt_bnd::brep_bnd_lib;
use occt_bnd::BndBox;
use occt_bopds::{PaveFiller, SectionAttribute};
use occt_brepbuilder::MakeFace;
use occt_geom::{Plane, Surface};
use occt_gp::{Pnt, Vec3};
use occt_topo::brep::tool as brep_tool;
use occt_topo::{Builder as BRepBuilder, Shape, ShapeEnum};

use crate::bopalgo::Section as AlgoSection;
use crate::brepalgoapi::algo::{AlgoState, Built};
use crate::brepalgoapi::common::Common;
use crate::error::{BopAlertKind, BopReport};
use crate::history::History;
use crate::shape_ext::{map_shapes_and_ancestors, IndexedDataMap, ShapeExt, ShapeKey};

/// Section curve/vertex intersection API wrapper (`BRepAlgoAPI_Section`).
pub struct SectionApi {
    algo: AlgoState,
    arguments: Vec<Shape>,
    tools: Vec<Shape>,
    attr: SectionAttribute,
    fill_history: bool,
    history: Option<History>,
    /// With the options that the result depends on.
    built: Option<Built<(SectionAttribute, bool, f64)>>,
}

impl SectionApi {
    pub fn new(s1: Shape, s2: Shape, perform_now: bool) -> Self {
        let mut me = Self {
            algo: AlgoState::new(),
            arguments: vec![s1],
            tools: vec![s2],
            attr: SectionAttribute::default(),
            fill_history: true,
            history: None,
            built: None,
        };
        if perform_now {
            me.build();
        }
        me
    }

    pub fn set_approximation(&mut self, flag: bool) {
        self.attr.approximation = flag;
    }

    pub fn set_compute_pcurve_on1(&mut self, flag: bool) {
        self.attr.pcurve_on_s1 = flag;
    }

    pub fn set_compute_pcurve_on2(&mut self, flag: bool) {
        self.attr.pcurve_on_s2 = flag;
    }

    pub fn set_run_parallel(&mut self, flag: bool) {
        self.algo.run_parallel = flag;
    }

    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.algo.fuzzy_value = fuzz.max(0.0);
    }

    pub fn set_to_fill_history(&mut self, flag: bool) {
        self.fill_history = flag;
    }

    /// Runs the operation, unless the last `build` already ran it for these same shapes and options, as
    /// `BooleanOperation::build` does.
    pub fn build(&mut self) {
        let options = (self.attr, self.fill_history, self.algo.fuzzy_value);
        if self.built.as_ref().is_some_and(|b| b.holds(&self.arguments, &self.tools, &options, &self.algo.shape)) {
            return;
        }
        self.built = None;
        self.run();
        self.built = Some(Built::from(&self.arguments, &self.tools, options));
    }

    fn run(&mut self) {
        self.algo.clear();
        self.history = None;
        let mut args = self.arguments.clone();
        args.extend(self.tools.iter().cloned());

        let mut pf = PaveFiller::new();
        pf.set_arguments(args.clone());
        pf.set_run_parallel(self.algo.run_parallel);
        pf.set_fuzzy_value(self.algo.fuzzy_value);
        pf.set_section_attribute(self.attr);
        pf.perform();
        if pf.has_errors() {
            self.algo.report.add_error(BopAlertKind::IntersectionFailed);
            return;
        }

        let mut sec = AlgoSection::new();
        sec.set_arguments(args);
        sec.set_run_parallel(self.algo.run_parallel);
        sec.set_to_fill_history(self.fill_history);
        sec.perform_with_filler(pf);
        self.algo.report.merge(sec.report());
        if sec.has_errors() {
            return;
        }
        self.algo.is_done = true;
        self.algo.shape = sec.shape().clone();
        if self.fill_history {
            self.history = sec.history().cloned();
        }
    }

    pub fn is_done(&self) -> bool {
        self.algo.is_done
    }

    pub fn shape(&self) -> &Shape {
        &self.algo.shape
    }

    pub fn report(&self) -> &BopReport {
        &self.algo.report
    }

    pub fn has_errors(&self) -> bool {
        self.algo.report.has_errors()
    }

    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.history
            .as_ref()
            .map(|h| h.modified(s))
            .unwrap_or(&[])
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.history
            .as_ref()
            .map(|h| h.generated(s))
            .unwrap_or(&[])
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.history
            .as_ref()
            .is_some_and(|h| h.is_removed(s))
    }

    pub fn history(&self) -> Option<&History> {
        self.history.as_ref()
    }

    /// Computes the closed boundary edges of the 2D planar cross-section `solid ∩ plane`.
    ///
    /// Unlike raw surface-surface `SectionApi` (which also keeps internal crease edges
    /// where the plane lies partially in a face of the solid and partially cuts through it),
    /// this computes the planar common region via `Common(solid, bounded_plane)` and keeps
    /// only the outer/hole boundary edges (edges incident to an odd number of planar faces).
    pub fn planar_section_boundary(solid: &Shape, plane: &Plane, tol: f64) -> Option<Shape> {
        let bb = BRepBuilder;
        if !occt_topo::Explorer::find(solid, ShapeEnum::Solid).more() {
            return Some(bb.make_compound().into_shape());
        }
        let mut bbox = BndBox::new();
        brep_bnd_lib::add(solid, &mut bbox, false).ok()?;
        if bbox.is_void() {
            return Some(bb.make_compound().into_shape());
        }
        let (xmin, ymin, zmin, xmax, ymax, zmax) = bbox.get().ok()?;
        let pln = plane.pln();
        let ax = pln.position();
        let o = ax.location();
        let xd = Vec3::from_xyz(ax.x_direction().xyz());
        let yd = Vec3::from_xyz(ax.y_direction().xyz());
        let mut umin = f64::INFINITY;
        let mut umax = f64::NEG_INFINITY;
        let mut vmin = f64::INFINITY;
        let mut vmax = f64::NEG_INFINITY;
        for &x in &[xmin, xmax] {
            for &y in &[ymin, ymax] {
                for &z in &[zmin, zmax] {
                    let v = Vec3::from_points(o, &Pnt::new(x, y, z));
                    let u = v.dot(&xd);
                    let w = v.dot(&yd);
                    umin = umin.min(u);
                    umax = umax.max(u);
                    vmin = vmin.min(w);
                    vmax = vmax.max(w);
                }
            }
        }
        let diag = ((xmax - xmin).powi(2) + (ymax - ymin).powi(2) + (zmax - zmin).powi(2)).sqrt();
        let pad = (diag * 0.5).max(10.0);
        let surf = Arc::new(Surface::Plane(*plane));
        let plane_face = MakeFace::surface_bounds(&surf, umin - pad, umax + pad, vmin - pad, vmax + pad, tol)
            .ok()?
            .face_result()
            .ok()?
            .clone();

        let common = Common::new(solid.clone(), plane_face.into_shape());
        if !common.is_done() {
            return None;
        }
        let res = common.shape();
        let mut ef: IndexedDataMap<ShapeKey, Vec<Shape>> = IndexedDataMap::new();
        map_shapes_and_ancestors(res, ShapeEnum::Edge, ShapeEnum::Face, &mut ef);
        let bb = BRepBuilder;
        let out = bb.make_compound().into_shape();
        for i in 0..ef.len() {
            let (ek, faces) = ef.get_index(i).unwrap();
            if let Some(e) = ek.0.as_edge() {
                if brep_tool::degenerated(&e) {
                    continue;
                }
            }
            let mut distinct: Vec<ShapeKey> = Vec::with_capacity(faces.len());
            for f in faces {
                let fk = ShapeKey(f.clone());
                if !distinct.contains(&fk) {
                    distinct.push(fk);
                }
            }
            if distinct.len() % 2 == 1 {
                let _ = bb.add(&out, &ek.0);
            }
        }
        Some(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Fuse;
    use occt_gp::{Ax2, Dir};
    use occt_gprop::brep_gprop;
    use occt_prim::api::MakeBox;
    use occt_topo::Explorer;

    #[test]
    fn planar_section_boundary_empty_and_step_ledge() {
        let plane = Plane::from_pnt_dir(Pnt::new(0.0, 0.0, 5.0), Dir::new(0.0, 0.0, 1.0).unwrap());

        // Empty compound returns empty compound (not None).
        let empty = BRepBuilder.make_compound().into_shape();
        let sec_empty = SectionApi::planar_section_boundary(&empty, &plane, 1e-7).unwrap();
        assert!(!Explorer::find(&sec_empty, ShapeEnum::Edge).more());

        // Stepped solid: 20x20x5 base + 10x20x5 upper block, sectioned at ledge z=5.
        // Outer boundary is the full 20x20 square (perimeter 80), with internal crease dropped.
        let base = MakeBox::new(20.0, 20.0, 5.0).solid().unwrap().into_shape();
        let top = MakeBox::from_axes(
            Ax2::new(
                Pnt::new(0.0, 0.0, 5.0),
                Dir::new(0.0, 0.0, 1.0).unwrap(),
                Dir::new(1.0, 0.0, 0.0).unwrap(),
            )
            .unwrap(),
            10.0,
            20.0,
            5.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let step = Fuse::new(base, top).shape().clone();
        let sec = SectionApi::planar_section_boundary(&step, &plane, 1e-7).unwrap();
        let props = brep_gprop::linear_properties(&sec, false).unwrap();
        assert!(
            (props.mass() - 80.0).abs() < 1e-6,
            "expected perimeter 80.0, got {}",
            props.mass()
        );
    }
}
