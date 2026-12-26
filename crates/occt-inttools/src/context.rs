//! Port of `IntTools_Context.{hxx,cxx}` (OCCT 8.0.2).

use std::collections::HashMap;
use std::sync::Arc;

use occt_bnd::BndBox;
use occt_brepadaptor::{BRepAdaptorSurface, SurfaceAdaptor};
use occt_classify::brep_class3d::SolidClassifier;
use occt_extrema::geom_api::ProjectPointOnCurve;
use occt_extrema::pon::POnCurv;
use occt_extrema::{ExtPC, ExtPElS};
use occt_extrema2::brep_bnd;
use occt_extrema2::ext_ps::{ExtPS, ProjectPointOnSurf};
use occt_extrema2::gen_ext_ps::{ExtAlgo, ExtFlag};
use occt_extrema2::locate_ext_pc::LocateExtPC;
use occt_geom::{Curve, CurveType, GeomAdaptorCurve, GeomAdaptorSurface, GeomCurve, HCurve, SurfaceType};
use occt_gp::{elclib, precision, Cone, Cylinder, Pln, Pnt, Pnt2d, Sphere, Torus};
use occt_topo::brep::tool as bt;
use occt_topo::{
    Edge, Explorer, Face, IndexedDataMapOfShape, Orientation, Shape, ShapeEnum, Solid, State,
    Vertex,
};

use crate::curve::Curve3d;
use crate::error::Result;
use crate::fclass2d::FClass2d;
use crate::helpers::cmax;
use crate::range_sample::SurfaceRangeLocalizeData;
use crate::tools::Tools;

enum FaceProjCache {
    Plane {
        pln: Pln,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
        tol: f64,
    },
    Cylinder {
        cyl: Cylinder,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
        tol: f64,
    },
    Cone {
        cone: Cone,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
        tol: f64,
    },
    Sphere {
        sph: Sphere,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
        tol: f64,
    },
    Torus {
        tor: Torus,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
        tol: f64,
    },
    General(Box<ExtPS>),
}

/// Cached geometric tools and intersection helpers (`IntTools_Context`).
pub struct Context {
    // boxed, as is the adaptor below: a map of many faces then grows by pointers, not by
    // copying (and doubling) entries of hundreds of bytes
    fclass2d_map: IndexedDataMapOfShape<Box<FClass2d>>,
    proj_ps_map: IndexedDataMapOfShape<ProjectPointOnSurf>,
    face_proj_map: IndexedDataMapOfShape<FaceProjCache>,
    proj_pc_map: IndexedDataMapOfShape<ProjectPointOnCurve>,
    edge_curve_map: IndexedDataMapOfShape<(HCurve, f64, f64)>,
    sclass_map: IndexedDataMapOfShape<SolidClassifier>,
    proj_pt_map: HashMap<usize, ProjectPointOnCurve>,
    proj_s_data_map: IndexedDataMapOfShape<SurfaceRangeLocalizeData>,
    bnd_box_data_map: IndexedDataMapOfShape<BndBox>,
    surf_adaptor_map: IndexedDataMapOfShape<Box<BRepAdaptorSurface>>,
    my_p_on_s_tolerance: f64,
}

impl Default for Context {
    fn default() -> Self {
        Self::new()
    }
}

impl Context {
    pub fn new() -> Self {
        Self {
            fclass2d_map: IndexedDataMapOfShape::new(),
            proj_ps_map: IndexedDataMapOfShape::new(),
            face_proj_map: IndexedDataMapOfShape::new(),
            proj_pc_map: IndexedDataMapOfShape::new(),
            edge_curve_map: IndexedDataMapOfShape::new(),
            sclass_map: IndexedDataMapOfShape::new(),
            proj_pt_map: HashMap::new(),
            proj_s_data_map: IndexedDataMapOfShape::new(),
            bnd_box_data_map: IndexedDataMapOfShape::new(),
            surf_adaptor_map: IndexedDataMapOfShape::new(),
            my_p_on_s_tolerance: 1.0e-12,
        }
    }

    pub fn p_on_s_projection_tolerance(&self) -> f64 {
        self.my_p_on_s_tolerance
    }

    pub fn set_p_on_s_projection_tolerance(&mut self, value: f64) {
        self.my_p_on_s_tolerance = value;
        self.proj_ps_map.clear();
        self.face_proj_map.clear();
    }

    pub fn bnd_box(&mut self, s: &Shape) -> Result<&BndBox> {
        let idx = self.bnd_box_data_map.find_index(s);
        if idx == 0 {
            let mut bx = BndBox::new();
            brep_bnd::add(s, &mut bx)?;
            let idx = self.bnd_box_data_map.add(s, bx);
            return Ok(self.bnd_box_data_map.find_from_index(idx));
        }
        Ok(self.bnd_box_data_map.find_from_index(idx))
    }

    pub fn is_infinite_face(&mut self, f: &Face) -> Result<bool> {
        let bx = self.bnd_box(f.as_shape())?;
        Ok(bx.is_open_x_max()
            || bx.is_open_x_min()
            || bx.is_open_y_max()
            || bx.is_open_y_min()
            || bx.is_open_z_max()
            || bx.is_open_z_min())
    }

    pub fn fclass2d(&mut self, f: &Face) -> Result<&FClass2d> {
        let idx = self.fclass2d_map.find_index(f.as_shape());
        if idx == 0 {
            let mut ff = f.clone();
            ff.set_orientation(Orientation::Forward);
            let tol_f = bt::tolerance_face(&ff);
            let fc = FClass2d::new(&ff, tol_f)?;
            let idx = self.fclass2d_map.add(ff.as_shape(), Box::new(fc));
            return Ok(self.fclass2d_map.find_from_index(idx));
        }
        Ok(self.fclass2d_map.find_from_index(idx))
    }

    pub fn surface_adaptor(&mut self, f: &Face) -> Result<&BRepAdaptorSurface> {
        let idx = self.surf_adaptor_map.find_index(f.as_shape());
        if idx == 0 {
            let bas = BRepAdaptorSurface::new(f, true)?;
            let idx = self.surf_adaptor_map.add(f.as_shape(), Box::new(bas));
            return Ok(self.surf_adaptor_map.find_from_index(idx));
        }
        Ok(self.surf_adaptor_map.find_from_index(idx))
    }

    pub fn uv_bounds(&mut self, f: &Face) -> Result<(f64, f64, f64, f64)> {
        let bas = self.surface_adaptor(f)?;
        let sa = bas.to_surface();
        Ok((
            sa.first_u_parameter(),
            sa.last_u_parameter(),
            sa.first_v_parameter(),
            sa.last_v_parameter(),
        ))
    }

    pub fn surface_data(&mut self, f: &Face) -> &mut SurfaceRangeLocalizeData {
        let idx = self.proj_s_data_map.find_index(f.as_shape());
        if idx == 0 {
            let data = SurfaceRangeLocalizeData::new(
                3,
                3,
                10.0 * precision::p_confusion(),
                10.0 * precision::p_confusion(),
            );
            let idx = self.proj_s_data_map.add(f.as_shape(), data);
            return self.proj_s_data_map.change_from_index(idx);
        }
        self.proj_s_data_map.change_from_index(idx)
    }

    pub fn solid_classifier(&mut self, s: &Solid) -> Result<&mut SolidClassifier> {
        let idx = self.sclass_map.find_index(s.as_shape());
        if idx == 0 {
            let sc = SolidClassifier::new(s.as_shape())?;
            let idx = self.sclass_map.add(s.as_shape(), sc);
            return Ok(self.sclass_map.change_from_index(idx));
        }
        Ok(self.sclass_map.change_from_index(idx))
    }

    pub fn proj_ps(&mut self, f: &Face) -> Result<&mut ProjectPointOnSurf> {
        let idx = self.proj_ps_map.find_index(f.as_shape());
        if idx == 0 {
            let (umin, usup, vmin, vsup) = self.uv_bounds(f)?;
            let s = bt::surface_transformed(f)?
                .ok_or(crate::error::Error::NoSuchObject("ProjPS: null surface"))?;
            let tol = self.my_p_on_s_tolerance;
            let ps = ProjectPointOnSurf::with_bounds_tol(
                &Pnt::default(),
                &s,
                umin,
                usup,
                vmin,
                vsup,
                tol,
                ExtAlgo::Grad,
            )?;
            let idx = self.proj_ps_map.add(f.as_shape(), ps);
            return Ok(self.proj_ps_map.change_from_index(idx));
        }
        Ok(self.proj_ps_map.change_from_index(idx))
    }

    /// Perform cached world-space point-on-surface projection matching
    /// `IntTools_Context::ProjPS` (`Extrema_ExtFlag_MIN`).
    ///
    /// Uses closed-form `ExtPElS` directly for elementary surfaces (`Plane`,
    /// `Cylinder`, `Cone`, `Sphere`, `Torus`) without building an unused
    /// `GenExtPS` sampling grid, and caches the initialized `ExtPS` for general
    /// surfaces (BSpline, Bezier, Revolution, Extrusion, Offset).
    ///
    /// Returns `Some((u, v, distance, nearest_point))` in world coordinates.
    pub fn project_point_on_face(
        &mut self,
        p: &Pnt,
        f: &Face,
    ) -> Result<Option<(f64, f64, f64, Pnt)>> {
        let idx = self.face_proj_map.find_index(f.as_shape());
        let idx = if idx == 0 {
            let (umin, usup, vmin, vsup) = self.uv_bounds(f)?;
            let uinf = if precision::is_negative_infinite(umin) {
                -1.0e10
            } else {
                umin
            };
            let usup_c = if precision::is_positive_infinite(usup) {
                1.0e10
            } else {
                usup
            };
            let vinf = if precision::is_negative_infinite(vmin) {
                -1.0e10
            } else {
                vmin
            };
            let vsup_c = if precision::is_positive_infinite(vsup) {
                1.0e10
            } else {
                vsup
            };
            let tol = self.my_p_on_s_tolerance;
            let bas = self.surface_adaptor(f)?;
            let entry = match bas.get_type() {
                SurfaceType::Plane => FaceProjCache::Plane {
                    pln: bas.plane()?,
                    uinf,
                    usup: usup_c,
                    vinf,
                    vsup: vsup_c,
                    tol,
                },
                SurfaceType::Cylinder => FaceProjCache::Cylinder {
                    cyl: bas.cylinder()?,
                    uinf,
                    usup: usup_c,
                    vinf,
                    vsup: vsup_c,
                    tol,
                },
                SurfaceType::Cone => FaceProjCache::Cone {
                    cone: bas.cone()?,
                    uinf,
                    usup: usup_c,
                    vinf,
                    vsup: vsup_c,
                    tol,
                },
                SurfaceType::Sphere => FaceProjCache::Sphere {
                    sph: bas.sphere()?,
                    uinf,
                    usup: usup_c,
                    vinf,
                    vsup: vsup_c,
                    tol,
                },
                SurfaceType::Torus => FaceProjCache::Torus {
                    tor: bas.torus()?,
                    uinf,
                    usup: usup_c,
                    vinf,
                    vsup: vsup_c,
                    tol,
                },
                _ => {
                    let s = bt::surface_transformed(f)?
                        .ok_or(crate::error::Error::NoSuchObject("ProjPS: null surface"))?;
                    let a = SurfaceAdaptor::Geom(GeomAdaptorSurface::with_bounds(
                        &s, umin, usup, vmin, vsup, 0.0, 0.0,
                    )?);
                    let mut ext = ExtPS::empty(&a);
                    ext.set_algo(ExtAlgo::Grad);
                    ext.set_flag(ExtFlag::Min);
                    ext.initialize(&a, umin, usup, vmin, vsup, tol, tol)?;
                    FaceProjCache::General(Box::new(ext))
                }
            };
            self.face_proj_map.add(f.as_shape(), entry)
        } else {
            idx
        };

        let conf = precision::confusion();
        // Far from the origin, f64 coordinates of `p` have ULP ~ 2.2e-16 * |p|,
        // which can exceed the default 1e-12 parameter-bounds tolerance and cause
        // `select_best_pels` to reject a true boundary projection in favor of an
        // antipodal extremum. Scale the bounds tolerance proportionally when |p| > 1e3.
        let pm = p.xyz().modulus();
        let scale_tol = if pm > 1.0e3 { 1.0e-14 * pm } else { 0.0 };
        let cache = self.face_proj_map.change_from_index(idx);
        match cache {
            FaceProjCache::Plane {
                pln,
                uinf,
                usup,
                vinf,
                vsup,
                tol,
            } => {
                let mut ext = ExtPElS::new();
                ext.perform_plane(p, pln, conf);
                select_best_pels(&ext, *uinf, *usup, *vinf, *vsup, (*tol).max(scale_tol), false, false)
            }
            FaceProjCache::Cylinder {
                cyl,
                uinf,
                usup,
                vinf,
                vsup,
                tol,
            } => {
                let mut ext = ExtPElS::new();
                ext.perform_cylinder(p, cyl, conf)?;
                select_best_pels(&ext, *uinf, *usup, *vinf, *vsup, (*tol).max(scale_tol), true, false)
            }
            FaceProjCache::Cone {
                cone,
                uinf,
                usup,
                vinf,
                vsup,
                tol,
            } => {
                let mut ext = ExtPElS::new();
                ext.perform_cone(p, cone, conf)?;
                select_best_pels(&ext, *uinf, *usup, *vinf, *vsup, (*tol).max(scale_tol), true, false)
            }
            FaceProjCache::Sphere {
                sph,
                uinf,
                usup,
                vinf,
                vsup,
                tol,
            } => {
                let mut ext = ExtPElS::new();
                ext.perform_sphere(p, sph, conf)?;
                select_best_pels(&ext, *uinf, *usup, *vinf, *vsup, (*tol).max(scale_tol), true, false)
            }
            FaceProjCache::Torus {
                tor,
                uinf,
                usup,
                vinf,
                vsup,
                tol,
            } => {
                let mut ext = ExtPElS::new();
                ext.perform_torus(p, tor, conf)?;
                select_best_pels(&ext, *uinf, *usup, *vinf, *vsup, (*tol).max(scale_tol), true, true)
            }
            FaceProjCache::General(ext) => {
                ext.perform(p)?;
                if !ext.is_done() {
                    return Ok(None);
                }
                let nb = ext.nb_ext()?;
                if nb <= 0 {
                    return Ok(None);
                }
                let mut dmin = ext.square_distance(1)?;
                let mut best = 1;
                for i in 2..=nb {
                    let d = ext.square_distance(i)?;
                    if d < dmin {
                        dmin = d;
                        best = i;
                    }
                }
                let pon = ext.point(best)?;
                let (u, v) = pon.parameter();
                Ok(Some((u, v, dmin.sqrt(), pon.value())))
            }
        }
    }

    /// Perform point-on-surface projection matching `IntTools_Context::ProjPS`
    /// (`SetExtremaFlag(Extrema_ExtFlag_MIN)`).
    pub(crate) fn project_point_on_face_surf_pub(
        &mut self,
        p: &Pnt,
        f: &Face,
    ) -> Result<Option<(f64, f64, f64)>> {
        self.project_point_on_face_surf(p, f)
    }

    fn project_point_on_face_surf(
        &mut self,
        p: &Pnt,
        f: &Face,
    ) -> Result<Option<(f64, f64, f64)>> {
        Ok(self.project_point_on_face(p, f)?.map(|(u, v, d, _)| (u, v, d)))
    }

    fn edge_curve_cached(&mut self, e: &Edge) -> Result<Option<(HCurve, f64, f64)>> {
        let idx = self.edge_curve_map.find_index(e.as_shape());
        if idx == 0 {
            let (c_opt, f, l) = bt::curve_transformed(e)?;
            let Some(c) = c_opt else {
                return Ok(None);
            };
            let idx = self.edge_curve_map.add(e.as_shape(), (c, f, l));
            let (c, f, l) = self.edge_curve_map.find_from_index(idx);
            return Ok(Some((c.clone(), *f, *l)));
        }
        let (c, f, l) = self.edge_curve_map.find_from_index(idx);
        Ok(Some((c.clone(), *f, *l)))
    }

    pub fn proj_pc(&mut self, e: &Edge) -> Result<&mut ProjectPointOnCurve> {
        let idx = self.proj_pc_map.find_index(e.as_shape());
        if idx == 0 {
            let (c_opt, f, l) = bt::curve_transformed(e)?;
            let c = c_opt.ok_or(crate::error::Error::NoSuchObject("ProjPC: null curve"))?;
            let pc = ProjectPointOnCurve::with_range(&Pnt::default(), &c, f, l)?;
            let idx = self.proj_pc_map.add(e.as_shape(), pc);
            return Ok(self.proj_pc_map.change_from_index(idx));
        }
        Ok(self.proj_pc_map.change_from_index(idx))
    }

    pub fn proj_pt(&mut self, c3d: &HCurve) -> Result<&mut ProjectPointOnCurve> {
        let key = Arc::as_ptr(c3d) as usize;
        if let std::collections::hash_map::Entry::Vacant(e) = self.proj_pt_map.entry(key) {
            let f = c3d.first_parameter();
            let l = c3d.last_parameter();
            let pc = ProjectPointOnCurve::with_range(&Pnt::default(), c3d, f, l)?;
            e.insert(pc);
        }
        Ok(self.proj_pt_map.get_mut(&key).unwrap())
    }

    /// Port of `IntTools_Context::ComputePE`.
    /// Returns `(status, t, dist)`.
    pub fn compute_pe(&mut self, p1: &Pnt, tol_p1: f64, e2: &Edge) -> Result<(i32, f64, f64)> {
        if !bt::is_geometric_edge(e2) {
            return Ok((-2, 0.0, 0.0));
        }
        let (c, f, l) = self
            .edge_curve_cached(e2)?
            .ok_or(crate::error::Error::NoSuchObject("ComputePE: null curve"))?;
        let proj = ProjectPointOnCurve::with_range(p1, &c, f, l)?;
        if proj.nb_points() > 0 {
            let dist = proj.lower_distance()?;
            let tol_e2 = bt::tolerance_edge(e2);
            let tol_sum = tol_p1 + tol_e2 + precision::confusion();
            let t = proj.lower_distance_parameter()?;
            if dist > tol_sum {
                return Ok((-4, t, dist));
            }
            Ok((0, t, dist))
        } else {
            let mut dist = f64::MAX;
            let mut t = 0.0;
            let mut e_fwd = e2.clone();
            e_fwd.set_orientation(Orientation::Forward);
            let mut exp = Explorer::find(e_fwd.as_shape(), ShapeEnum::Vertex);
            while exp.more() {
                let v = Vertex::from_shape_unchecked(exp.current().clone());
                if v.orientation() == Orientation::Forward || v.orientation() == Orientation::Reversed
                {
                    let pv = bt::pnt(&v);
                    let tol_sum = tol_p1 + bt::tolerance_vertex(&v) + precision::confusion();
                    let d1 = p1.distance(&pv);
                    if d1 < dist && d1 < tol_sum {
                        dist = d1;
                        t = bt::parameter(&v, &e_fwd)?;
                    }
                }
                exp.next();
            }
            if precision::is_infinite(dist) {
                return Ok((-3, 0.0, dist));
            }
            Ok((0, t, dist))
        }
    }

    /// Port of `IntTools_Context::ComputeVE`.
    /// Returns `(status, t, tol)`.
    pub fn compute_ve(
        &mut self,
        v: &Vertex,
        e: &Edge,
        fuzz: f64,
    ) -> Result<(i32, f64, f64)> {
        if bt::degenerated(e) {
            return Ok((-1, 0.0, 0.0));
        }
        if !bt::is_geometric_edge(e) {
            return Ok((-2, 0.0, 0.0));
        }
        let p = bt::pnt(v);
        let (c, f, l) = self
            .edge_curve_cached(e)?
            .ok_or(crate::error::Error::NoSuchObject("ComputeVE: null curve"))?;
        let proj = ProjectPointOnCurve::with_range(&p, &c, f, l)?;
        if proj.nb_points() == 0 {
            return Ok((-3, 0.0, 0.0));
        }
        let dist = proj.lower_distance()?;
        let tol_v = bt::tolerance_vertex(v);
        let tol_e = bt::tolerance_edge(e);
        let tol_sum = tol_v + tol_e + cmax(fuzz, precision::confusion());
        let out_tol = dist + tol_e;
        let t = proj.lower_distance_parameter()?;
        if dist > tol_sum {
            return Ok((-4, t, out_tol));
        }
        Ok((0, t, out_tol))
    }

    /// Port of `IntTools_Context::ComputeVF`.
    /// Returns `(status, u, v, tol)`.
    pub fn compute_vf(
        &mut self,
        vertex: &Vertex,
        face: &Face,
        fuzz: f64,
    ) -> Result<(i32, f64, f64, f64)> {
        let p = bt::pnt(vertex);
        let Some((u, v, dist)) = self.project_point_on_face_surf(&p, face)? else {
            return Ok((-1, 0.0, 0.0, 0.0));
        };
        let tol_v = bt::tolerance_vertex(vertex);
        let tol_f = bt::tolerance_face(face);
        let tol_sum = tol_v + tol_f + cmax(fuzz, precision::confusion());
        let out_tol = dist + tol_f;
        if dist > tol_sum {
            return Ok((-2, u, v, out_tol));
        }
        if !self.is_point_in_face_2d(face, &Pnt2d::new(u, v))? {
            return Ok((-3, u, v, out_tol));
        }
        Ok((0, u, v, out_tol))
    }

    pub fn state_point_face(&mut self, f: &Face, p2d: &Pnt2d) -> Result<State> {
        let fc = self.fclass2d(f)?;
        fc.perform(p2d)
    }

    pub fn is_point_in_face_2d(&mut self, f: &Face, p2d: &Pnt2d) -> Result<bool> {
        let st = self.state_point_face(f, p2d)?;
        Ok(st != State::Out && st != State::On)
    }

    pub fn is_point_in_face_3d(&mut self, p: &Pnt, f: &Face, tol: f64) -> Result<bool> {
        let Some((u, v, dist)) = self.project_point_on_face_surf(p, f)? else {
            return Ok(false);
        };
        if dist < tol {
            self.is_point_in_face_2d(f, &Pnt2d::new(u, v))
        } else {
            Ok(false)
        }
    }

    pub fn is_point_in_on_face(&mut self, f: &Face, p2d: &Pnt2d) -> Result<bool> {
        let st = self.state_point_face(f, p2d)?;
        Ok(st != State::Out)
    }

    pub fn is_valid_point_for_face(&mut self, p: &Pnt, f: &Face, tol: f64) -> Result<bool> {
        let Some((u, v, dist)) = self.project_point_on_face_surf(p, f)? else {
            return Ok(false);
        };
        if dist > tol {
            return Ok(false);
        }
        self.is_point_in_on_face(f, &Pnt2d::new(u, v))
    }

    pub fn is_valid_point_for_faces(
        &mut self,
        p: &Pnt,
        f1: &Face,
        f2: &Face,
        tol: f64,
    ) -> Result<bool> {
        if !self.is_valid_point_for_face(p, f1, tol)? {
            return Ok(false);
        }
        self.is_valid_point_for_face(p, f2, tol)
    }

    pub fn is_valid_block_for_face(
        &mut self,
        t1: f64,
        t2: f64,
        c: &Curve3d,
        f: &Face,
        tol: f64,
    ) -> Result<bool> {
        let t_interm = Tools::intermediate_point(t1, t2);
        let c3d = c.curve().ok_or(crate::error::Error::NoSuchObject("IsValidBlockForFace: null"))?;
        let p_interm = c3d.d0(t_interm)?;
        self.is_valid_point_for_face(&p_interm, f, tol)
    }

    pub fn is_valid_block_for_faces(
        &mut self,
        t1: f64,
        t2: f64,
        c: &Curve3d,
        f1: &Face,
        f2: &Face,
        tol: f64,
    ) -> Result<bool> {
        let c3d = c.curve().ok_or(crate::error::Error::NoSuchObject("IsValidBlockForFaces: null"))?;
        let mid_par = Tools::intermediate_point(t1, t2);
        let p = c3d.d0(mid_par)?;
        let arr_pc = [c.first_curve2d(), c.second_curve2d()];
        let arr_f = [f1, f2];
        let mut flag = true;
        for i in 0..2 {
            if !flag {
                break;
            }
            if let Some(pc) = arr_pc[i] {
                let p2d = occt_geom::Geom2dAdaptorCurve::new(pc)?.d0(mid_par)?;
                flag = self.is_point_in_on_face(arr_f[i], &p2d)?;
            } else {
                flag = self.is_valid_point_for_face(&p, arr_f[i], tol)?;
            }
        }
        Ok(flag)
    }

    pub fn project_point_on_edge(&mut self, p: &Pnt, e: &Edge) -> Result<Option<f64>> {
        let (c, f, l) = self
            .edge_curve_cached(e)?
            .ok_or(crate::error::Error::NoSuchObject("ProjectPointOnEdge: null curve"))?;
        let proj = ProjectPointOnCurve::with_range(p, &c, f, l)?;
        if proj.nb_points() > 0 {
            Ok(Some(proj.lower_distance_parameter()?))
        } else {
            Ok(None)
        }
    }

    pub fn is_vertex_on_line(
        &mut self,
        v: &Vertex,
        c: &Curve3d,
        tol_c: f64,
    ) -> Result<Option<f64>> {
        let tol_v = bt::tolerance_vertex(v);
        self.is_vertex_on_line_tol(v, tol_v, c, tol_c)
    }

    pub fn is_vertex_on_line_tol(
        &mut self,
        v: &Vertex,
        tol_v: f64,
        c: &Curve3d,
        tol_c: f64,
    ) -> Result<Option<f64>> {
        let pv = bt::pnt(v);
        let c3d = c.curve().ok_or(crate::error::Error::NoSuchObject("IsVertexOnLine: null"))?;
        let mut tol_sum = tol_v + tol_c;
        let gac = GeomAdaptorCurve::new(c3d)?;
        let ct = gac.get_type();
        if ct == CurveType::BSplineCurve || ct == CurveType::BezierCurve {
            tol_sum *= 2.0;
            if tol_sum < 1.0e-5 {
                tol_sum = 1.0e-5;
            }
        } else {
            tol_sum *= 2.0;
            if tol_sum < 1.0e-6 {
                tol_sum = 1.0e-6;
            }
        }

        let first = c3d.first_parameter();
        let last = c3d.last_parameter();
        let mut first_valid = false;
        let mut first_dist = precision::infinite();
        let mut t_out = 0.0;

        if !precision::is_infinite(first) {
            let pc_first = c3d.d0(first)?;
            first_dist = pv.distance(&pc_first);
            if first_dist < tol_sum {
                first_valid = true;
                t_out = first;
                if first_dist > tol_v {
                    t_out = refine_vertex_on_curve_end(
                        &pv, &gac, first, last, &pc_first, tol_sum, true,
                    )?;
                }
            }
        }

        if !precision::is_infinite(last) {
            let pc_last = c3d.d0(last)?;
            let dist = pv.distance(&pc_last);
            if first_valid && first_dist < dist {
                return Ok(Some(t_out));
            }
            if dist < tol_sum {
                t_out = last;
                if dist > tol_v {
                    t_out = refine_vertex_on_curve_end(
                        &pv, &gac, first, last, &pc_last, tol_sum, false,
                    )?;
                }
                return Ok(Some(t_out));
            }
        } else if first_valid {
            return Ok(Some(t_out));
        }

        let proj = ProjectPointOnCurve::with_range(&pv, c3d, first, last)?;
        if proj.nb_points() == 0 {
            if let Curve::Bezier(_) | Curve::BSpline(_) | Curve::Trimmed(_) = c3d.as_ref() {
                if pv.distance(&c3d.d0(first)?) < tol_sum {
                    return Ok(Some(first));
                }
                if pv.distance(&c3d.d0(last)?) < tol_sum {
                    return Ok(Some(last));
                }
            }
            return Ok(None);
        }
        let d = proj.lower_distance()?;
        if d > tol_sum {
            return Ok(None);
        }
        Ok(Some(proj.lower_distance_parameter()?))
    }
}

fn refine_vertex_on_curve_end(
    pv: &Pnt,
    gac: &GeomAdaptorCurve,
    first: f64,
    last: f64,
    pc_end: &Pnt,
    tol_sum: f64,
    is_first: bool,
) -> Result<f64> {
    let end_par = if is_first { first } else { last };
    let mid = (last + first) * 0.5;
    let loc = LocateExtPC::new(pv, gac, end_par, 1.0e-10)?;
    if loc.is_done() {
        let pon: POnCurv = loc.point()?;
        let t = pon.parameter();
        let bad_half = if is_first { t > mid } else { t < mid };
        if bad_half
            || pv.distance(&pon.value()) > tol_sum
            || pc_end.distance(&pon.value()) < precision::confusion()
        {
            return Ok(end_par);
        }
        return Ok(t);
    }
    let ext2 = ExtPC::new(pv, gac, 1.0e-10)?;
    if ext2.is_done() {
        let mut min_dist = f64::MAX;
        let mut min_idx = 0i32;
        for i in 1..=ext2.nb_ext()? {
            if ext2.is_min(i)? {
                let sd = ext2.square_distance(i)?;
                if sd < min_dist {
                    min_dist = sd;
                    min_idx = i;
                }
            }
        }
        if min_idx > 0 {
            let pon = ext2.point(min_idx)?;
            let t = pon.parameter();
            let bad_half = if is_first { t > mid } else { t < mid };
            if bad_half
                || pv.distance(&pon.value()) > tol_sum
                || pc_end.distance(&pon.value()) < precision::confusion()
            {
                return Ok(end_par);
            }
            return Ok(t);
        }
    }
    Ok(end_par)
}

#[allow(clippy::too_many_arguments)]
fn select_best_pels(
    ext: &ExtPElS,
    uinf: f64,
    usup: f64,
    vinf: f64,
    vsup: f64,
    tol: f64,
    u_periodic: bool,
    v_periodic: bool,
) -> Result<Option<(f64, f64, f64, Pnt)>> {
    if !ext.is_done() {
        return Ok(None);
    }
    let nb = ext.nb_ext()?;
    if nb <= 0 {
        return Ok(None);
    }
    let tau = std::f64::consts::TAU;
    let mut best: Option<(f64, f64, f64, Pnt)> = None;
    for i in 1..=nb {
        let ps = ext.point(i)?;
        let val = ext.square_distance(i)?;
        let (mut u, mut v) = ps.parameter();
        if u_periodic {
            u = elclib::in_period(u, uinf, uinf + tau);
            if u > usup + tol {
                u -= tau;
            }
            if u < uinf - tol {
                u += tau;
            }
        }
        if v_periodic {
            v = elclib::in_period(v, vinf, vinf + tau);
            if v > vsup + tol {
                v -= tau;
            }
            if v < vinf - tol {
                v += tau;
            }
        }
        if (uinf - u) <= tol && (u - usup) <= tol && (vinf - v) <= tol && (v - vsup) <= tol {
            match best {
                Some((_, _, dmin, _)) if val >= dmin => {}
                _ => best = Some((u, v, val, ps.value())),
            }
        }
    }
    Ok(best.map(|(u, v, d2, pt)| (u, v, d2.sqrt(), pt)))
}
