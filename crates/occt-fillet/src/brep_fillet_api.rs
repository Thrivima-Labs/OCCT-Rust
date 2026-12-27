// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BRepFilletAPI/`:
//! - `BRepFilletAPI_LocalOperation.hxx`
//! - `BRepFilletAPI_MakeFillet.{hxx,cxx}`
//! - `BRepFilletAPI_MakeChamfer.{hxx,cxx}`

use occt_blend::chfids::ChamfMode;
use occt_geom::Shape as GeomAbsShape;
use occt_topo::{Edge, Face, Shape, Vertex};

use crate::chfi3d::{BlendSection, ChFi3dChBuilder, ChFi3dFilBuilder, FilletShape, CornerStyle, VariableSection};
use crate::error::Result;

/// Port of `BRepFilletAPI_LocalOperation`.
pub trait LocalOperation {
    fn add(&mut self, e: &Edge);
    fn reset_contour(&mut self, ic: usize) -> Result<()>;
    fn nb_contours(&self) -> usize;
    fn contour(&self, e: &Edge) -> usize;
    fn build(&mut self);
    fn is_done(&self) -> bool;
    fn shape(&self) -> Result<&Shape>;
    fn generated(&self, s: &Shape) -> &[Shape];
    fn modified(&self, s: &Shape) -> &[Shape];
    fn is_deleted(&self, s: &Shape) -> bool;
    fn reset(&mut self);
}

/// Port of `BRepFilletAPI_MakeFillet`.
#[derive(Clone)]
pub struct MakeFillet {
    my_builder: ChFi3dFilBuilder,
    last_error: Option<crate::error::Error>,
}

impl MakeFillet {
    /// `BRepFilletAPI_MakeFillet(S, FShape = ChFi3d_Rational)`.
    pub fn new(s: Shape) -> Self {
        Self::with_shape(s, FilletShape::Rational)
    }

    pub fn with_shape(s: Shape, f_shape: FilletShape) -> Self {
        Self {
            my_builder: ChFi3dFilBuilder::new(s, f_shape, 1e-2),
            last_error: None,
        }
    }

    pub fn set_params(
        &mut self,
        tang: f64,
        tolesp: f64,
        tol2d: f64,
        tol_app3d: f64,
        tol_app2d: f64,
        fleche: f64,
    ) {
        self.my_builder
            .base
            .set_params(tang, tolesp, tol2d, tol_app3d, tol_app2d, fleche);
    }

    pub fn set_continuity(&mut self, internal_continuity: GeomAbsShape, angular_tolerance: f64) {
        self.my_builder
            .base
            .set_continuity(internal_continuity, angular_tolerance);
    }

    pub fn set_fillet_shape(&mut self, f_shape: FilletShape) {
        self.my_builder.set_fillet_shape(f_shape);
    }

    pub fn fillet_shape(&self) -> FilletShape {
        self.my_builder.fillet_shape()
    }

    /// `Add(E)`: add an edge without a radius law yet.
    pub fn add(&mut self, e: &Edge) {
        self.my_builder.add_edge(e.clone());
    }

    /// `Add(R, E)`: add an edge with constant radius `R`.
    pub fn add_radius(&mut self, radius: f64, e: &Edge) {
        self.my_builder.add_const(radius, e.clone());
    }

    /// `Add(R1, R2, E)`: add an edge with OCCT's cubic `Law_S` varying radius from `R1` to `R2`.
    pub fn add_variable(&mut self, r1: f64, r2: f64, e: &Edge) {
        self.my_builder.add_variable(r1, r2, e.clone());
    }

    /// Add an edge with linearly varying radius from `R1` to `R2` by normalized parameter `u ∈ [0, 1]`.
    ///
    /// Not OCCT's `Add(TColgp_Array1OfPnt2d, E)` with `[(0, R1), (1, R2)]`: that builds a `Law_Interpol`
    /// through the points and its surface differs (on a 10 mm cube edge with r = 1 + z/10, OCCT 8.0.2
    /// gives volume 994.9484; this, the circles square to the edge of a radius linear in z, gives
    /// 994.9926, the closed form). See `set_variable_section` for the envelope of the same balls.
    pub fn add_variable_linear(&mut self, r1: f64, r2: f64, e: &Edge) {
        self.my_builder.add_variable_linear(r1, r2, e.clone());
    }

    /// `Add(UandR, E)`: add an edge with a piecewise-linear / interpolated `(param, radius)` law.
    pub fn add_par_and_rad(&mut self, par_and_rad: &[(f64, f64)], e: &Edge) {
        self.my_builder.add_par_and_rad(par_and_rad, e.clone());
    }

    /// Add an edge blended with a non-circular section: a conic, an elliptic (asymmetric) round, a
    /// curvature-continuous blend or a Bézier section of the caller's own. `d1` is the setback on
    /// `ref_face` (the edge's first face when `None`), `d2` on the other face. Not in OCCT, whose
    /// sections are always circular; see `BlendSection`.
    pub fn add_section(
        &mut self,
        section: BlendSection,
        d1: f64,
        d2: f64,
        e: &Edge,
        ref_face: Option<&Face>,
    ) -> Result<()> {
        self.my_builder.add_section(section, d1, d2, e.clone(), ref_face.cloned())
    }

    /// Make contour `ic`'s variable radius the envelope of its rolling balls
    /// (`VariableSection::Envelope`) instead of OCCT's circles square to the spine. Not in OCCT.
    pub fn set_variable_section(&mut self, ic: usize, vs: VariableSection) -> Result<()> {
        self.my_builder.set_variable_section(ic, vs)
    }

    /// The corner where two of these rounds, of one convexity, meet across a sharp edge of the other:
    /// mitred (the default) or rolled by the ball. Not in OCCT.
    pub fn set_corner_style(&mut self, corner: CornerStyle) {
        self.my_builder.set_corner_style(corner);
    }

    pub fn corner_style(&self) -> CornerStyle {
        self.my_builder.corner_style()
    }

    pub fn contour(&self, e: &Edge) -> usize {
        self.my_builder.find_contour_by_edge(e)
    }

    pub fn reset_contour(&mut self, ic: usize) -> Result<()> {
        self.my_builder.reset_contour(ic)
    }

    pub fn set_radius(&mut self, r: f64, ic: usize) -> Result<()> {
        self.my_builder.set_radius(r, ic)
    }

    pub fn set_radius_on_edge(&mut self, r: f64, ic: usize, e: &Edge) -> Result<()> {
        self.my_builder.set_radius_on_edge(r, ic, e)
    }

    pub fn set_radius_on_vertex(&mut self, r: f64, ic: usize, v: &Vertex) -> Result<()> {
        self.my_builder.set_radius_on_vertex(r, ic, v)
    }

    pub fn set_radius_variable(&mut self, r1: f64, r2: f64, ic: usize) -> Result<()> {
        self.my_builder.set_radius_variable(r1, r2, ic)
    }

    pub fn set_radius_variable_on_edge(
        &mut self,
        r1: f64,
        r2: f64,
        ic: usize,
        e: &Edge,
    ) -> Result<()> {
        self.my_builder.set_radius_variable_on_edge(r1, r2, ic, e)
    }

    pub fn is_constant(&self, ic: usize) -> Result<bool> {
        self.my_builder.is_constant(ic)
    }

    pub fn radius(&self, ic: usize) -> Result<f64> {
        self.my_builder.radius(ic)
    }

    pub fn last_error(&self) -> Option<&crate::error::Error> {
        self.last_error.as_ref()
    }

    pub fn build(&mut self) {
        self.last_error = self.my_builder.compute().err();
    }

    pub fn is_done(&self) -> bool {
        self.my_builder.base.is_done()
    }

    pub fn shape(&self) -> Result<&Shape> {
        self.my_builder.base.shape()
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.my_builder.base.generated(s)
    }

    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.my_builder.base.modified(s)
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.my_builder.base.is_deleted(s)
    }

    pub fn has_result(&self) -> bool {
        self.my_builder.base.has_result()
    }

    pub fn nb_contours(&self) -> usize {
        self.my_builder.specs.len()
    }

    pub fn reset(&mut self) {
        self.my_builder.reset();
        self.last_error = None;
    }
}

impl LocalOperation for MakeFillet {
    fn add(&mut self, e: &Edge) {
        MakeFillet::add(self, e);
    }

    fn reset_contour(&mut self, ic: usize) -> Result<()> {
        MakeFillet::reset_contour(self, ic)
    }

    fn nb_contours(&self) -> usize {
        self.my_builder.specs.len()
    }

    fn contour(&self, e: &Edge) -> usize {
        MakeFillet::contour(self, e)
    }

    fn build(&mut self) {
        MakeFillet::build(self);
    }

    fn is_done(&self) -> bool {
        MakeFillet::is_done(self)
    }

    fn shape(&self) -> Result<&Shape> {
        MakeFillet::shape(self)
    }

    fn generated(&self, s: &Shape) -> &[Shape] {
        MakeFillet::generated(self, s)
    }

    fn modified(&self, s: &Shape) -> &[Shape] {
        MakeFillet::modified(self, s)
    }

    fn is_deleted(&self, s: &Shape) -> bool {
        MakeFillet::is_deleted(self, s)
    }

    fn reset(&mut self) {
        MakeFillet::reset(self);
    }
}

/// Port of `BRepFilletAPI_MakeChamfer`.
#[derive(Clone)]
pub struct MakeChamfer {
    my_builder: ChFi3dChBuilder,
    last_error: Option<crate::error::Error>,
}

impl MakeChamfer {
    pub fn new(s: Shape) -> Self {
        Self {
            my_builder: ChFi3dChBuilder::new(s, 1e-2),
            last_error: None,
        }
    }

    pub fn set_mode(&mut self, mode: ChamfMode) {
        self.my_builder.set_mode(mode);
    }

    pub fn mode(&self) -> ChamfMode {
        self.my_builder.mode()
    }

    /// Mitre the corners (not in OCCT 8.0.2, whose chamfers close a corner of three or more with
    /// a corner face, and give up at four): each chamfer runs on until it meets its neighbours, so
    /// where chamfers meet at a corner the solid is cut by all of their planes. Every face at a
    /// chamfered edge and at its corners must be planar, and the edges convex; otherwise `build`
    /// refuses with the reason.
    pub fn set_mitre(&mut self, mitre: bool) {
        self.my_builder.set_mitre(mitre);
    }

    pub fn mitre(&self) -> bool {
        self.my_builder.mitre()
    }

    /// `Add(E)`: add an edge without a chamfer distance set yet.
    pub fn add(&mut self, e: &Edge) {
        self.my_builder.add_edge(e.clone());
    }

    /// `Add(Dis, E)`: symmetric chamfer on edge `E`.
    pub fn add_sym(&mut self, dis: f64, e: &Edge) {
        self.my_builder.add_sym(dis, e.clone());
    }

    /// `Add(Dis1, Dis2, E, F)`: two-distance chamfer (`Dis1` along face `F`).
    pub fn add_two_dist(&mut self, dis1: f64, dis2: f64, e: &Edge, f: &Face) {
        self.my_builder
            .add_two_dist(dis1, dis2, e.clone(), f.clone());
    }

    /// `AddDA(Dis, Angle, E, F)`: distance-angle chamfer (`Dis` along face `F`, `Angle` in radians).
    pub fn add_da(&mut self, dis: f64, angle: f64, e: &Edge, f: &Face) {
        self.my_builder.add_da(dis, angle, e.clone(), f.clone());
    }

    /// A chamfer whose distances vary linearly along edge `E` (beyond OCCT, which has none):
    /// `on_f = (start, end)` on face `F` and `on_other = (start, end)` on the edge's other face,
    /// from the edge's start (its natural first vertex) to its end. Built with straight sections
    /// on a straight edge between two planes or an open circular edge between a plane and a
    /// coaxial cylinder, one such edge per build; any other edge is refused.
    pub fn add_variable(&mut self, on_f: (f64, f64), on_other: (f64, f64), e: &Edge, f: &Face) {
        self.my_builder
            .add_variable(on_f, on_other, e.clone(), f.clone());
    }

    pub fn contour(&self, e: &Edge) -> usize {
        self.my_builder.find_contour_by_edge(e)
    }

    pub fn reset_contour(&mut self, ic: usize) -> Result<()> {
        self.my_builder.reset_contour(ic)
    }

    pub fn set_dist(&mut self, dis: f64, ic: usize) -> Result<()> {
        self.my_builder.set_dist(dis, ic)
    }

    pub fn set_dists(&mut self, dis1: f64, dis2: f64, ic: usize, f: &Face) -> Result<()> {
        self.my_builder.set_dists(dis1, dis2, ic, f.clone())
    }

    pub fn set_dist_angle(&mut self, dis: f64, angle: f64, ic: usize, f: &Face) -> Result<()> {
        self.my_builder.set_dist_angle(dis, angle, ic, f.clone())
    }

    pub fn is_symetric(&self, ic: usize) -> Result<bool> {
        self.my_builder.is_symetric(ic)
    }

    pub fn is_two_distances(&self, ic: usize) -> Result<bool> {
        self.my_builder.is_two_distances(ic)
    }

    pub fn is_distance_angle(&self, ic: usize) -> Result<bool> {
        self.my_builder.is_distance_angle(ic)
    }

    pub fn last_error(&self) -> Option<&crate::error::Error> {
        self.last_error.as_ref()
    }

    pub fn build(&mut self) {
        self.last_error = self.my_builder.compute().err();
    }

    pub fn is_done(&self) -> bool {
        self.my_builder.base.is_done()
    }

    pub fn shape(&self) -> Result<&Shape> {
        self.my_builder.base.shape()
    }

    pub fn generated(&self, s: &Shape) -> &[Shape] {
        self.my_builder.base.generated(s)
    }

    pub fn modified(&self, s: &Shape) -> &[Shape] {
        self.my_builder.base.modified(s)
    }

    pub fn is_deleted(&self, s: &Shape) -> bool {
        self.my_builder.base.is_deleted(s)
    }

    pub fn nb_contours(&self) -> usize {
        self.my_builder.specs.len()
    }

    pub fn reset(&mut self) {
        self.my_builder.reset();
        self.last_error = None;
    }
}

impl LocalOperation for MakeChamfer {
    fn add(&mut self, e: &Edge) {
        MakeChamfer::add(self, e);
    }

    fn reset_contour(&mut self, ic: usize) -> Result<()> {
        MakeChamfer::reset_contour(self, ic)
    }

    fn nb_contours(&self) -> usize {
        self.my_builder.specs.len()
    }

    fn contour(&self, e: &Edge) -> usize {
        MakeChamfer::contour(self, e)
    }

    fn build(&mut self) {
        MakeChamfer::build(self);
    }

    fn is_done(&self) -> bool {
        MakeChamfer::is_done(self)
    }

    fn shape(&self) -> Result<&Shape> {
        MakeChamfer::shape(self)
    }

    fn generated(&self, s: &Shape) -> &[Shape] {
        MakeChamfer::generated(self, s)
    }

    fn modified(&self, s: &Shape) -> &[Shape] {
        MakeChamfer::modified(self, s)
    }

    fn is_deleted(&self, s: &Shape) -> bool {
        MakeChamfer::is_deleted(self, s)
    }

    fn reset(&mut self) {
        MakeChamfer::reset(self);
    }
}
