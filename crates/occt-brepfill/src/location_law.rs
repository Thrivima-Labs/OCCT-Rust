//! Port of OCCT 8.0.2:
//! - `BRepFill_LocationLaw.{hxx, cxx}`
//! - `BRepFill_Edge3DLaw.{hxx, cxx}`
//! - `BRepFill_EdgeOnSurfLaw.{hxx, cxx}`
//! - `BRepFill_DraftLaw.{hxx, cxx}`
//! - `BRepFill_ACRLaw.{hxx, cxx}` (returns `NotImplemented` pending `GeomFill_LocationGuide`)
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::sync::Arc;

use occt_brepbuilder2::gcpnts::abscissa::AbscissaPoint;
use occt_brepbuilder2::modifier::api::Transform;
use occt_convert::geom_convert::CompCurveToBSplineCurve;
use occt_convert::ParameterisationType;
use occt_geom::{
    Curve, GeomAdaptorCurve, GeomCurve, HCurve, HSurface, TrimmedCurve,
};
use occt_geom::geom2d::{Curve2d, HCurve2d, TrimmedCurve2d};
use occt_geomfill::location::draft::LocationDraft;
use occt_geomfill::location::{CurveAndTrihedron, LocationGuide, LocationLaw as GeomLocationLaw};
use occt_geomfill::trihedron::{
    ConstantBiNormal, CorrectedFrenet, DiscreteTrihedron, Fixed, Frenet, PipeError, TrihedronLaw,
};
use occt_gp::precision::{confusion, p_confusion};
use occt_gp::{Ax1, Ax2, Dir, Mat, Pnt, Pnt2d, Vec2d, Vec3, XY, XYZ};
use occt_topo::brep::tool;
use occt_topo::top_abs::{Orientation, ShapeEnum};
use occt_topo::top_exp::{self, Explorer};
use occt_topo::topods::{Builder, Edge, Shape, Vertex, Wire};

use crate::helpers::{trsf_from_mat_vec, wire_edges};
use crate::{Error, Result};

/// Factory describing how to instantiate a fresh `GeomFill_LocationLaw` per spine edge.
#[derive(Clone, Debug)]
pub enum LocationLawKind {
    Frenet,
    CorrectedFrenet { with_trihedron: bool },
    DiscreteTrihedron,
    RmfTwist(f64),
    Fixed(Ax2),
    ConstantBiNormal(Dir),
    Darboux { pcurve: HCurve2d, surface: HSurface },
    Draft { direction: Dir, angle: f64 },
    GuideAC {
        guide: GeomAdaptorCurve,
        orig1: f64,
        orig2: f64,
        scale_contact: bool,
    },
    GuidePlan {
        guide: GeomAdaptorCurve,
        scale_contact: bool,
    },
}

impl LocationLawKind {
    fn instantiate(&self) -> Result<Box<dyn GeomLocationLaw>> {
        match self {
            LocationLawKind::Frenet => {
                let tl: Box<dyn TrihedronLaw> = Box::new(Frenet::new());
                Ok(Box::new(CurveAndTrihedron::new(tl)))
            }
            LocationLawKind::CorrectedFrenet { with_trihedron } => {
                let tl: Box<dyn TrihedronLaw> = Box::new(CorrectedFrenet::new(*with_trihedron));
                Ok(Box::new(CurveAndTrihedron::new(tl)))
            }
            LocationLawKind::DiscreteTrihedron => {
                let tl: Box<dyn TrihedronLaw> = Box::new(DiscreteTrihedron::new());
                Ok(Box::new(CurveAndTrihedron::new(tl)))
            }
            LocationLawKind::RmfTwist(twist) => {
                let tl: Box<dyn TrihedronLaw> =
                    Box::new(crate::rmf_twist::RmfTwistTrihedron::new(*twist));
                Ok(Box::new(CurveAndTrihedron::new(tl)))
            }
            LocationLawKind::Fixed(ax2) => {
                let t = Vec3::from_dir(ax2.direction());
                let n = Vec3::from_dir(ax2.x_direction());
                let tl: Box<dyn TrihedronLaw> = Box::new(Fixed::new(&t, &n)?);
                Ok(Box::new(CurveAndTrihedron::new(tl)))
            }
            LocationLawKind::ConstantBiNormal(dir) => {
                let tl: Box<dyn TrihedronLaw> = Box::new(ConstantBiNormal::new(dir));
                Ok(Box::new(CurveAndTrihedron::new(tl)))
            }
            LocationLawKind::Darboux { pcurve: _, surface: _ } => {
                Err(Error::NotImplemented(
                    "BRepFill_EdgeOnSurfLaw: Darboux TrihedronLaw wrapper not yet implemented in occt-geomfill",
                ))
            }
            LocationLawKind::Draft { direction, angle } => {
                Ok(Box::new(LocationDraft::new(direction, *angle)?))
            }
            LocationLawKind::GuideAC {
                guide,
                orig1,
                orig2,
                scale_contact,
            } => {
                let mut lg = LocationGuide::from_guide_ac(guide, *orig1, *orig2)?;
                lg.set_scale_contact(*scale_contact);
                Ok(Box::new(lg))
            }
            LocationLawKind::GuidePlan {
                guide,
                scale_contact,
            } => {
                let mut lg = LocationGuide::from_guide_plan(guide);
                lg.set_scale_contact(*scale_contact);
                Ok(Box::new(lg))
            }
        }
    }
}

/// Infinity-norm of a `gp_Mat` matching `BRepFill_LocationLaw.cxx::Norm`.
fn mat_norm(m: &Mat) -> f64 {
    let mut norme = 0.0_f64;
    for row in 1..=3 {
        if let Ok(c) = m.row(row) {
            let r = c.x().abs() + c.y().abs() + c.z().abs();
            if r > norme {
                norme = r;
            }
        }
    }
    norme
}

/// Compute transformation `T` such that `T * M2 = M1` (`BRepFill_LocationLaw.cxx::ToG0`).
fn zero_mat() -> Mat {
    Mat::new(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
}

fn to_g0(m1: &Mat, m2: &Mat) -> Result<Mat> {
    let t = m2.inverted();
    Ok(t.multiplied(m1))
}

fn edge_to_oriented_curve(e: &Edge) -> Result<(HCurve, f64, f64)> {
    let (c_opt, loc, mut first, mut last) = tool::curve(e);
    let mut c: HCurve = c_opt.ok_or(Error::NullObject("BRepFill_LocationLaw: null 3D curve"))?;
    if !loc.is_identity() {
        c = Arc::new(c.transformed(loc.transformation())?);
    }
    if e.orientation() == Orientation::Reversed {
        let mut cbis = TrimmedCurve::new(c, first, last, true, false)?;
        cbis.reverse();
        first = cbis.first_parameter();
        last = cbis.last_parameter();
        c = Arc::new(Curve::Trimmed(cbis));
    }
    Ok((c, first, last))
}

fn edge_to_adaptor_curve(e: &Edge) -> Result<GeomAdaptorCurve> {
    let (c, first, last) = edge_to_oriented_curve(e)?;
    Ok(GeomAdaptorCurve::with_bounds(&c, first, last)?)
}

fn wire_to_adaptor_curve(w: &Wire) -> Result<GeomAdaptorCurve> {
    let edges: Vec<Edge> = wire_edges(w)?
        .into_iter()
        .filter(|e| !tool::degenerated(e))
        .collect();
    if edges.is_empty() {
        return Err(Error::NullObject("BRepFill_LocationLaw: empty auxiliary spine"));
    }
    if edges.len() == 1 {
        return edge_to_adaptor_curve(&edges[0]);
    }
    let mut concat = CompCurveToBSplineCurve::new(ParameterisationType::RationalC1);
    for (idx, e) in edges.iter().enumerate() {
        let (c, first, last) = edge_to_oriented_curve(e)?;
        let tc = Curve::Trimmed(TrimmedCurve::new(c, first, last, true, false)?);
        let eps = if idx == 0 {
            confusion()
        } else {
            match top_exp::common_vertex(&edges[idx - 1], e) {
                Some(v) => tool::tolerance_vertex(&v),
                None => 10.0 * p_confusion(),
            }
        };
        if !concat.add(&tc, eps, true, false, 20)? {
            let _ = concat.add(&tc, 200.0 * eps.max(1.0e-6), true, false, 20)?;
        }
    }
    let bs_raw = concat
        .bspline_curve()
        .ok_or(Error::Failure("BRepFill_LocationLaw: failed to build guide curve"))?
        .clone();
    let bs: HCurve = Arc::new(Curve::BSpline(bs_raw));
    Ok(GeomAdaptorCurve::new(&bs)?)
}

/// Port of `BRepFill_LocationLaw` (also serves `Edge3DLaw`, `EdgeOnSurfLaw`, `DraftLaw`).
pub struct LocationLaw {
    my_path: Wire,
    my_tol: f64,
    my_laws: Vec<Box<dyn GeomLocationLaw>>,
    my_length: Vec<f64>,
    my_edges: Vec<Edge>,
    my_disc: Option<Vec<usize>>,
    my_type: i32,
    has_result: bool,
}

impl LocationLaw {
    fn init_empty(path: &Wire) -> Result<Self> {
        let all_edges = wire_edges(path)?;
        let nb_edge = all_edges.iter().filter(|e| !tool::degenerated(e)).count();
        let mut my_length = vec![-1.0_f64; nb_edge + 1];
        my_length[0] = 0.0;
        Ok(Self {
            my_path: path.clone(),
            my_tol: 1.0e-4,
            my_laws: Vec::with_capacity(nb_edge),
            my_length,
            my_edges: Vec::with_capacity(nb_edge),
            my_disc: None,
            my_type: 1, // TangentIsMain
            has_result: true,
        })
    }

    /// Port of `BRepFill_Edge3DLaw(Path, Law)`.
    pub fn edge_3d_law(path: &Wire, kind: &LocationLawKind) -> Result<Self> {
        let mut slf = Self::init_empty(path)?;
        for e in wire_edges(path)? {
            if tool::degenerated(&e) {
                continue;
            }
            slf.my_edges.push(e.clone());
            let (c_opt, mut first, mut last) = tool::curve_transformed(&e)?;
            let mut c: HCurve =
                c_opt.ok_or(Error::NullObject("BRepFill_Edge3DLaw: null 3D curve"))?;
            if e.orientation() == Orientation::Reversed {
                let mut cbis = TrimmedCurve::new(c, first, last, true, false)?;
                cbis.reverse();
                first = cbis.first_parameter();
                last = cbis.last_parameter();
                c = Arc::new(Curve::Trimmed(cbis));
            }
            let ac = GeomAdaptorCurve::with_bounds(&c, first, last)?;
            let mut law = kind.instantiate()?;
            law.set_curve(&ac)?;
            slf.my_laws.push(law);
        }
        Ok(slf)
    }

    /// Port of `BRepFill_EdgeOnSurfLaw(Path, Surf)`.
    pub fn edge_on_surf_law(path: &Wire, surf_shape: &Shape) -> Result<Self> {
        let mut slf = Self::init_empty(path)?;
        for e in wire_edges(path)? {
            if tool::degenerated(&e) {
                continue;
            }
            slf.my_edges.push(e.clone());
            let mut found = None;
            let mut exp = Explorer::new(surf_shape, ShapeEnum::Face, ShapeEnum::Shape);
            while exp.more() && found.is_none() {
                let f = occt_topo::topods::face(exp.current())?;
                let (c2d_opt, f2d, l2d, has_pc) = tool::curve_on_surface(&e, &f);
                if has_pc {
                    if let Some(c2d) = c2d_opt {
                        let (s_opt, sloc) = tool::surface(&f);
                        if let Some(s) = s_opt {
                            let s_tr = if !sloc.is_identity() {
                                Arc::new(s.transformed(sloc.transformation())?)
                            } else {
                                s
                            };
                            found = Some((c2d, f2d, l2d, s_tr));
                        }
                    }
                }
                exp.next();
            }
            let Some((mut c2d, _first, _last, surf)) = found else {
                slf.has_result = false;
                slf.my_laws.clear();
                return Ok(slf);
            };
            if e.orientation() == Orientation::Reversed {
                let cbis = TrimmedCurve2d::new(c2d, _first, _last, true, false)?;
                let rev = Curve2d::Trimmed(cbis).reversed();
                c2d = Arc::new(rev);
            }
            let kind = LocationLawKind::Darboux {
                pcurve: c2d,
                surface: surf,
            };
            let mut law = kind.instantiate()?;
            let (c3d_opt, _l3, f3, l3) = tool::curve(&e);
            if let Some(c3d) = c3d_opt {
                let ac = if e.orientation() == Orientation::Reversed {
                    let tb = TrimmedCurve::new(c3d, f3, l3, true, false)?;
                    let rev = Curve::Trimmed(tb).reversed();
                    let tf = rev.first_parameter();
                    let tl = rev.last_parameter();
                    let h: HCurve = Arc::new(rev);
                    GeomAdaptorCurve::with_bounds(&h, tf, tl)?
                } else {
                    GeomAdaptorCurve::with_bounds(&c3d, f3, l3)?
                };
                law.set_curve(&ac)?;
            }
            slf.my_laws.push(law);
        }
        Ok(slf)
    }

    /// Port of `BRepFill_DraftLaw(Path, Law)`.
    pub fn draft_law(path: &Wire, direction: &Dir, angle: f64) -> Result<Self> {
        Self::edge_3d_law(
            path,
            &LocationLawKind::Draft {
                direction: *direction,
                angle,
            },
        )
    }

    /// Port of `BRepFill_ACRLaw` / guide-curve location law (`GeomFill_LocationGuide`).
    pub fn guide_law(
        path: &Wire,
        auxiliary_spine: &Wire,
        curvilinear_equivalence: bool,
        scale_contact: bool,
    ) -> Result<Self> {
        let guide_ac = wire_to_adaptor_curve(auxiliary_spine)?;
        let mut slf = Self::init_empty(path)?;
        let mut spine_curves: Vec<GeomAdaptorCurve> = Vec::new();
        for e in wire_edges(path)? {
            if tool::degenerated(&e) {
                continue;
            }
            slf.my_edges.push(e.clone());
            spine_curves.push(edge_to_adaptor_curve(&e)?);
        }
        if curvilinear_equivalence {
            let mut lengths = Vec::with_capacity(spine_curves.len());
            let mut total = 0.0_f64;
            for ac in &spine_curves {
                let len = AbscissaPoint::length_all(ac, Some(slf.my_tol))?.max(0.0);
                lengths.push(len);
                total += len;
            }
            let inv_total = if total > 1.0e-12 { 1.0 / total } else { 0.0 };
            let mut acc = 0.0_f64;
            for (ac, len) in spine_curves.iter().zip(lengths.iter()) {
                let s1 = acc * inv_total;
                acc += *len;
                let s2 = if inv_total > 0.0 { acc * inv_total } else { 1.0 };
                let mut lg = LocationGuide::from_guide_ac(&guide_ac, s1, s2)?;
                lg.set_scale_contact(scale_contact);
                lg.set_curve(ac)?;
                slf.my_laws.push(Box::new(lg));
            }
        } else {
            for ac in &spine_curves {
                let mut lg = LocationGuide::from_guide_plan(&guide_ac);
                lg.set_scale_contact(scale_contact);
                lg.set_curve(ac)?;
                slf.my_laws.push(Box::new(lg));
            }
        }
        Ok(slf)
    }

    /// Port of `BRepFill_ACRLaw` — deferred pending `GeomFill_LocationGuide`.
    pub fn acr_law(_path: &Wire) -> Result<Self> {
        Err(Error::NotImplemented(
            "BRepFill_ACRLaw (use LocationLaw::guide_law with an auxiliary spine)",
        ))
    }

    pub fn has_result(&self) -> bool {
        self.has_result
    }

    /// Port of `BRepFill_DraftLaw::CleanLaw`.
    pub fn clean_law(&mut self, tol_angular: f64) -> Result<()> {
        if self.my_laws.is_empty() {
            return Ok(());
        }
        let (_first, mut last) = self.my_laws[0].get_domain();
        for ipath in 1..self.my_laws.len() {
            let Some((m1, _)) = self.my_laws[ipath - 1].d0(last)? else {
                continue;
            };
            let (first, next_last) = self.my_laws[ipath].get_domain();
            last = next_last;
            let Some((m2, _)) = self.my_laws[ipath].d0(first)? else {
                continue;
            };
            let n1 = Vec3(m1.column(1)?);
            let n2 = Vec3(m2.column(1)?);
            if n1.is_parallel(&n2, tol_angular)? {
                let trsf = to_g0(&m1, &m2)?;
                self.my_laws[ipath].set_trsf(&trsf);
            }
        }
        Ok(())
    }

    pub fn get_status(&self) -> PipeError {
        let mut status = PipeError::PipeOk;
        for law in &self.my_laws {
            if status != PipeError::PipeOk {
                break;
            }
            status = law.error_status();
        }
        status
    }

    #[allow(dead_code)]
    pub(crate) fn tangent_is_main(&mut self) {
        self.my_type = 1;
    }

    #[allow(dead_code)]
    pub(crate) fn normal_is_main(&mut self) {
        self.my_type = 2;
    }

    #[allow(dead_code)]
    pub(crate) fn binormal_is_main(&mut self) {
        self.my_type = 3;
    }

    #[allow(dead_code)]
    pub(crate) fn main_type(&self) -> i32 {
        self.my_type
    }

    /// Port of `BRepFill_LocationLaw::TransformInCompatibleLaw`.
    pub fn transform_in_compatible_law(&mut self, tol_angular: f64) -> Result<()> {
        if self.my_laws.is_empty() {
            return Ok(());
        }
        let oz = XYZ::new(0.0, 0.0, 1.0);
        let (_first, mut last) = self.my_laws[0].get_domain();
        for ipath in 1..self.my_laws.len() {
            let Some((m1, _)) = self.my_laws[ipath - 1].d0(last)? else {
                continue;
            };
            let (first, next_last) = self.my_laws[ipath].get_domain();
            last = next_last;
            let Some((m2, _)) = self.my_laws[ipath].d0(first)? else {
                continue;
            };
            let t1 = Vec3(m1.column(3)?);
            let t2 = Vec3(m2.column(3)?);
            let n1 = Vec3(m1.column(1)?);
            let mut n2 = Vec3(m2.column(1)?);
            let trsf = if t1.is_parallel(&t2, tol_angular)? && !t1.is_opposite(&t2, tol_angular)? {
                to_g0(&m1, &m2)?
            } else {
                let mut cross = t1;
                cross.cross(&t2);
                let alpha = t2.angle_with_ref(&t1, &cross)?;
                let axe = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::from_xyz(cross.xyz())?);
                n2.rotate(&axe, alpha);
                let angle = n2.angle_with_ref(&n1, &t1)?;
                let mut r = zero_mat();
                let _ = r.set_rotation(oz, angle);
                r
            };
            self.my_laws[ipath].set_trsf(&trsf);
        }
        Ok(())
    }

    /// Port of `BRepFill_LocationLaw::TransformInG0Law`.
    pub fn transform_in_g0_law(&mut self) -> Result<()> {
        if self.my_laws.is_empty() {
            return Ok(());
        }
        let (_first, mut last) = self.my_laws[0].get_domain();
        for ipath in 1..self.my_laws.len() {
            let Some((m1, _)) = self.my_laws[ipath - 1].d0(last)? else {
                continue;
            };
            let (first, next_last) = self.my_laws[ipath].get_domain();
            last = next_last;
            let Some((m2, _)) = self.my_laws[ipath].d0(first)? else {
                continue;
            };
            let aux = to_g0(&m1, &m2)?;
            self.my_laws[ipath].set_trsf(&aux);
        }
        if self.my_path.closed() {
            let n = self.my_laws.len();
            let _ = self.my_laws[n - 1].d0(last)?;
            let (first, _) = self.my_laws[0].get_domain();
            let _ = self.my_laws[0].d0(first)?;
        }
        Ok(())
    }

    /// Port of `BRepFill_LocationLaw::DeleteTransform`.
    pub fn delete_transform(&mut self) {
        let mut id = zero_mat();
        id.set_identity();
        for law in &mut self.my_laws {
            law.set_trsf(&id);
        }
        self.my_disc = None;
    }

    /// Port of `BRepFill_LocationLaw::NbHoles`.
    pub fn nb_holes(&mut self, tol: f64) -> Result<usize> {
        if self.my_disc.is_none() {
            let mut seq = Vec::new();
            let n = self.my_laws.len();
            for ii in 2..=(n + 1) {
                if self.is_g1(ii - 1, tol, 1.0e-12)? == -1 {
                    seq.push(ii);
                }
            }
            if !seq.is_empty() {
                self.my_disc = Some(seq);
            }
        }
        Ok(self.my_disc.as_ref().map_or(0, Vec::len))
    }

    /// Port of `BRepFill_LocationLaw::Holes`.
    pub fn holes(&self) -> &[usize] {
        self.my_disc.as_deref().unwrap_or(&[])
    }

    pub fn nb_law(&self) -> usize {
        self.my_laws.len()
    }

    /// 1-based access matching OCCT `Law(Index)`.
    pub fn law(&self, index: usize) -> Result<&dyn GeomLocationLaw> {
        if index == 0 || index > self.my_laws.len() {
            return Err(Error::OutOfRange("BRepFill_LocationLaw::Law"));
        }
        Ok(self.my_laws[index - 1].as_ref())
    }

    /// 1-based mutable access.
    pub fn law_mut(&mut self, index: usize) -> Result<&mut Box<dyn GeomLocationLaw>> {
        if index == 0 || index > self.my_laws.len() {
            return Err(Error::OutOfRange("BRepFill_LocationLaw::Law"));
        }
        Ok(&mut self.my_laws[index - 1])
    }

    pub fn wire(&self) -> &Wire {
        &self.my_path
    }

    /// 1-based access matching OCCT `Edge(Index)`.
    pub fn edge(&self, index: usize) -> Result<&Edge> {
        if index == 0 || index > self.my_edges.len() {
            return Err(Error::OutOfRange("BRepFill_LocationLaw::Edge"));
        }
        Ok(&self.my_edges[index - 1])
    }

    /// 1-based access matching OCCT `Vertex(Index)` for `Index` in `[1, NbLaw()+1]`.
    pub fn vertex(&self, index: usize) -> Vertex {
        let n = self.my_edges.len();
        if index >= 1 && index <= n {
            let e = &self.my_edges[index - 1];
            if e.orientation() == Orientation::Reversed {
                top_exp::last_vertex(e, false)
            } else {
                top_exp::first_vertex(e, false)
            }
        } else if index == n + 1 && n > 0 {
            let e = &self.my_edges[n - 1];
            if e.orientation() == Orientation::Reversed {
                top_exp::first_vertex(e, false)
            } else {
                top_exp::last_vertex(e, false)
            }
        } else {
            Vertex::default()
        }
    }

    /// Port of `BRepFill_LocationLaw::PerformVertex`.
    pub fn perform_vertex(
        &mut self,
        index: usize,
        input: &Vertex,
        tol_min: f64,
        i_loc: i32,
    ) -> Result<Vertex> {
        let b = Builder;
        let n = self.my_laws.len();
        let mut is_bary = i_loc == 0;
        let mut m1 = zero_mat();
        let mut v1 = Vec3(XYZ::new(0.0, 0.0, 0.0));
        let mut m2 = zero_mat();
        let mut v2 = Vec3(XYZ::new(0.0, 0.0, 0.0));

        if index > 0 && index < n {
            if i_loc <= 0 {
                let (_, last) = self.my_laws[index - 1].get_domain();
                if let Some((mm, vv)) = self.my_laws[index - 1].d0(last)? {
                    m1 = mm;
                    v1 = vv;
                }
            }
            if i_loc >= 0 {
                let (first, _) = self.my_laws[index].get_domain();
                if let Some((mm, vv)) = self.my_laws[index].d0(first)? {
                    if i_loc == 0 {
                        m2 = mm;
                        v2 = vv;
                    } else {
                        m1 = mm;
                        v1 = vv;
                    }
                }
            }
        }

        if index == 0 || index == n {
            if !self.my_path.closed() || self.is_g1(index, tol_min, 1.0e-4)? != 1 {
                is_bary = false;
                if index == 0 {
                    let (first, _) = self.my_laws[0].get_domain();
                    if let Some((mm, vv)) = self.my_laws[0].d0(first)? {
                        m1 = mm;
                        v1 = vv;
                    }
                } else {
                    let (_, last) = self.my_laws[n - 1].get_domain();
                    if let Some((mm, vv)) = self.my_laws[n - 1].d0(last)? {
                        m1 = mm;
                        v1 = vv;
                    }
                }
            } else {
                if i_loc <= 0 {
                    let (_, last) = self.my_laws[n - 1].get_domain();
                    if let Some((mm, vv)) = self.my_laws[n - 1].d0(last)? {
                        m1 = mm;
                        v1 = vv;
                    }
                }
                if i_loc >= 0 {
                    let (first, _) = self.my_laws[0].get_domain();
                    if let Some((mm, vv)) = self.my_laws[0].d0(first)? {
                        if i_loc == 0 {
                            m2 = mm;
                            v2 = vv;
                        } else {
                            m1 = mm;
                            v1 = vv;
                        }
                    }
                }
            }
        }

        let p = tool::pnt(input);
        if is_bary {
            let mut p1 = p.xyz();
            let mut p2 = p.xyz();
            p1.multiply_mat(&m1);
            p1 += v1.xyz();
            p2.multiply_mat(&m2);
            p2 += v2.xyz();
            let out_xyz = p1.multiplied(0.5) + p2.multiplied(0.5);
            p1.subtract(p2);
            let tol = p1.modulus() / 2.0 + tol_min;
            Ok(b.make_vertex(&Pnt(out_xyz), tol))
        } else {
            let mut out_xyz = p.xyz();
            out_xyz.multiply_mat(&m1);
            out_xyz += v1.xyz();
            Ok(b.make_vertex(&Pnt(out_xyz), tol_min))
        }
    }

    /// Port of `BRepFill_LocationLaw::CurvilinearBounds` (1-based `index`).
    pub fn curvilinear_bounds(&mut self, index: usize) -> Result<(f64, f64)> {
        if index == 0 || index > self.my_edges.len() {
            return Err(Error::OutOfRange("BRepFill_LocationLaw::CurvilinearBounds"));
        }
        let mut first = self.my_length[index - 1];
        let mut last = self.my_length[index];
        if last < 0.0 {
            let mut length = 0.0_f64;
            for ii in 0..self.my_edges.len() {
                let c = self.my_laws[ii]
                    .get_curve()
                    .ok_or(Error::NullObject("LocationLaw: null curve"))?;
                length += AbscissaPoint::length_all(c, Some(self.my_tol))?;
                self.my_length[ii + 1] = length;
            }
            first = self.my_length[index - 1];
            last = self.my_length[index];
        }
        Ok((first, last))
    }

    /// Port of `BRepFill_LocationLaw::IsClosed`.
    pub fn is_closed(&self) -> bool {
        if self.my_path.closed() {
            return true;
        }
        let (v1, v2) = top_exp::wire_vertices(&self.my_path);
        v1.is_same(v2.as_shape())
    }

    /// Port of `BRepFill_LocationLaw::IsG1`.
    pub fn is_g1(
        &mut self,
        index: usize,
        spatial_tolerance: f64,
        angular_tolerance: f64,
    ) -> Result<i32> {
        let eps_nul = 1.0e-12_f64;
        let n = self.my_laws.len();
        let mut bid1 = [Pnt2d::new(0.0, 0.0)];
        let mut bid2 = [Vec2d(XY::new(0.0, 0.0))];

        let (m1, v1, dm1, dv1, m2, v2, dm2, dv2, ok_d1, e) = if index > 0 && index < n {
            let (_, last) = self.my_laws[index - 1].get_domain();
            let d1_a = self.my_laws[index - 1]
                .d1(last, &mut bid1, &mut bid2)
                .ok()
                .flatten();
            let (m1, v1, mut dm1, mut dv1, mut ok) = if let Some((m, v, dm, dv)) = d1_a {
                (m, v, dm, dv, true)
            } else {
                let (m, v) = self.my_laws[index - 1]
                    .d0(last)?
                    .ok_or(Error::Failure("LocationLaw::IsG1 d0 failed"))?;
                (m, v, zero_mat(), Vec3(XYZ::new(0.0, 0.0, 0.0)), false)
            };
            let (first, _) = self.my_laws[index].get_domain();
            let (m2, v2, dm2, dv2) = if ok {
                if let Some((m, v, dm, dv)) = self.my_laws[index]
                    .d1(first, &mut bid1, &mut bid2)
                    .ok()
                    .flatten()
                {
                    (m, v, dm, dv)
                } else {
                    ok = false;
                    let (m, v) = self.my_laws[index]
                        .d0(first)?
                        .ok_or(Error::Failure("LocationLaw::IsG1 d0 failed"))?;
                    dm1 = zero_mat();
                    dv1 = Vec3(XYZ::new(0.0, 0.0, 0.0));
                    (m, v, zero_mat(), Vec3(XYZ::new(0.0, 0.0, 0.0)))
                }
            } else {
                let (m, v) = self.my_laws[index]
                    .d0(first)?
                    .ok_or(Error::Failure("LocationLaw::IsG1 d0 failed"))?;
                (m, v, zero_mat(), Vec3(XYZ::new(0.0, 0.0, 0.0)))
            };
            (m1, v1, dm1, dv1, m2, v2, dm2, dv2, ok, self.my_edges[index].clone())
        } else if index == 0 || index == n {
            if !self.my_path.closed() {
                return Ok(-1);
            }
            let (_, last) = self.my_laws[n - 1].get_domain();
            let d1_a = self.my_laws[n - 1]
                .d1(last, &mut bid1, &mut bid2)
                .ok()
                .flatten();
            let (m1, v1, dm1, dv1, ok) = if let Some((m, v, dm, dv)) = d1_a {
                (m, v, dm, dv, true)
            } else {
                let (m, v) = self.my_laws[n - 1]
                    .d0(last)?
                    .ok_or(Error::Failure("LocationLaw::IsG1 d0 failed"))?;
                (m, v, zero_mat(), Vec3(XYZ::new(0.0, 0.0, 0.0)), false)
            };
            let (first, _) = self.my_laws[0].get_domain();
            let (m2, v2, dm2, dv2) = if ok {
                if let Some((m, v, dm, dv)) = self.my_laws[0]
                    .d1(first, &mut bid1, &mut bid2)
                    .ok()
                    .flatten()
                {
                    (m, v, dm, dv)
                } else {
                    let (m, v) = self.my_laws[0]
                        .d0(first)?
                        .ok_or(Error::Failure("LocationLaw::IsG1 d0 failed"))?;
                    (m, v, zero_mat(), Vec3(XYZ::new(0.0, 0.0, 0.0)))
                }
            } else {
                let (m, v) = self.my_laws[0]
                    .d0(first)?
                    .ok_or(Error::Failure("LocationLaw::IsG1 d0 failed"))?;
                (m, v, zero_mat(), Vec3(XYZ::new(0.0, 0.0, 0.0)))
            };
            (m1, v1, dm1, dv1, m2, v2, dm2, dv2, ok, self.my_edges[0].clone())
        } else {
            return Err(Error::OutOfRange("BRepFill_LocationLaw::IsG1"));
        };

        let v = if e.orientation() == Orientation::Reversed {
            top_exp::last_vertex(&e, false)
        } else {
            top_exp::first_vertex(&e, false)
        };
        let tol_eps = spatial_tolerance + 2.0 * tool::tolerance_vertex(&v);

        let mut is_g0 = true;
        let mut is_g1 = true;

        if v1.subtracted(&v2).magnitude() > tol_eps {
            is_g0 = false;
        }
        let mut dm_diff = m1;
        dm_diff.subtract(&m2);
        if mat_norm(&dm_diff) > spatial_tolerance {
            is_g0 = false;
        }
        if !is_g0 {
            return Ok(-1);
        }
        if !ok_d1 {
            return Ok(0);
        }

        if dv1.magnitude() > eps_nul
            && dv2.magnitude() > eps_nul
            && dv1.angle(&dv2)? > angular_tolerance
        {
            is_g1 = false;
        }

        let norm1 = mat_norm(&dm1);
        let norm2 = mat_norm(&dm2);
        if norm1 > eps_nul || norm2 > eps_nul {
            if norm1 > eps_nul && norm2 > eps_nul {
                let mut n1 = dm1;
                let mut n2 = dm2;
                n1.divide(norm1)?;
                n2.divide(norm2)?;
                n1.subtract(&n2);
                if mat_norm(&n1) > angular_tolerance {
                    is_g1 = false;
                }
            } else {
                is_g1 = false;
            }
        }

        Ok(if is_g1 { 1 } else { 0 })
    }

    /// Port of `BRepFill_LocationLaw::Parameter`.
    pub fn parameter(&mut self, abscissa: f64) -> Result<(usize, f64)> {
        let nb_e = self.my_edges.len();
        if self.my_length[nb_e] < 0.0 {
            self.curvilinear_bounds(nb_e)?;
        }
        let mut trouve = false;
        let mut iedge = 1usize;
        while iedge <= nb_e && !trouve {
            if self.my_length[iedge] >= abscissa {
                trouve = true;
            } else {
                iedge += 1;
            }
        }
        if trouve {
            let (f, l) = self.my_laws[iedge - 1].get_domain();
            let u = if abscissa == self.my_length[iedge] {
                l
            } else if abscissa == self.my_length[iedge - 1] {
                f
            } else {
                let c = self.my_laws[iedge - 1]
                    .get_curve()
                    .ok_or(Error::NullObject("LocationLaw: null curve"))?;
                let abs_c = AbscissaPoint::new_tol(
                    self.my_tol,
                    c,
                    abscissa - self.my_length[iedge - 1],
                    f,
                )?;
                abs_c.parameter()?
            };
            Ok((iedge, u))
        } else {
            Ok((0, 0.0))
        }
    }

    /// Port of `BRepFill_LocationLaw::D0(Abscissa, Section)`.
    pub fn d0_shape(&mut self, abscissa: f64, section: &Shape) -> Result<Shape> {
        let (ind, u) = self.parameter(abscissa)?;
        if ind != 0 {
            let Some((m, v)) = self.my_laws[ind - 1].d0(u)? else {
                return Ok(Shape::default());
            };
            let fila = trsf_from_mat_vec(&m, &v)?;
            let tr = Transform::new(section, &fila, true)?;
            Ok(tr.shape()?.clone())
        } else {
            Ok(Shape::default())
        }
    }

    /// Port of `BRepFill_LocationLaw::Abscissa(Index, Param)`.
    pub fn abscissa(&mut self, index: usize, param: f64) -> Result<f64> {
        let mut length = self.my_length[index - 1];
        if length < 0.0 {
            let (_, _) = self.curvilinear_bounds(index)?;
            length = self.my_length[index - 1];
        }
        let c = self.my_laws[index - 1]
            .get_curve()
            .ok_or(Error::NullObject("LocationLaw: null curve"))?;
        length += AbscissaPoint::length(c, c.first_parameter(), param, Some(self.my_tol))?;
        Ok(length)
    }
}
