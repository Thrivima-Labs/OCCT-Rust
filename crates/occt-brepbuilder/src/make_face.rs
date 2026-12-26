//! BRepLib_MakeFace / BRepBuilderAPI_MakeFace (TKTopAlgo/BRepLib/BRepLib_MakeFace.cxx): a face on a surface,
//! bounded by its iso lines between parameters (the edges, vertices, seams and degenerated edges of a natural
//! boundary), or by wires given (CheckInside reverses the wires when the infinite point classifies IN, through
//! BRepTopAdaptor_FClass2d of occt-classify), or a copy of a face with more wires.
//!
//! Not ported: MakeFace(wire, OnlyPlane) (BRepLib_FindSurface, then BRepLib::UpdateTolerances and
//! BRepLib::SameParameter), and bounded faces on offset surfaces (they end with BRepLib::SameParameter): both
//! return Err(NotImplemented).

use crate::error::{Error, Result};
use occt_classify::fclass2d::FClass2d;
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{
    ConicalSurface, CurveType, CylindricalSurface, GeomAdaptorCurve, GeomSurface, HCurve, HSurface, Plane,
    SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{elclib, precision as prec, Cone, Cylinder, Dir2d, Pln, Pnt2d, Sphere, Torus};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Edge, Face, Orientation, State, Vertex, Wire};
use std::sync::Arc;

/// BRepLib_FaceError.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FaceError {
    FaceDone,
    NoFace,
    NotPlanar,
    CurveProjectionFailed,
    ParametersOutOfRange,
}

#[derive(Clone, Debug)]
pub struct MakeFace {
    face: Face,
    error: FaceError,
    done: bool,
}

impl Default for MakeFace {
    fn default() -> Self {
        MakeFace { face: Face::default(), error: FaceError::NoFace, done: false }
    }
}

/// The gp surfaces as Geom surfaces (the gp constructors of BRepLib_MakeFace).
pub fn plane(p: &Pln) -> HSurface {
    Arc::new(Surface::Plane(Plane::from_pln(p)))
}
pub fn cylinder(c: &Cylinder) -> HSurface {
    Arc::new(Surface::Cylinder(CylindricalSurface::from_cylinder(c)))
}
pub fn cone(c: &Cone) -> HSurface {
    Arc::new(Surface::Cone(ConicalSurface::from_cone(c)))
}
pub fn sphere(s: &Sphere) -> HSurface {
    Arc::new(Surface::Sphere(SphericalSurface::from_sphere(s)))
}
pub fn torus(t: &Torus) -> HSurface {
    Arc::new(Surface::Torus(ToroidalSurface::from_torus(t)))
}

/// BRepLib_MakeFace::IsDegenerated: an iso curve shorter than `max_tol` (a small circle, or B-spline / Bezier
/// poles all within it of the first), with the tolerance it needs.
pub fn is_degenerated(c: &HCurve, max_tol: f64) -> Result<(bool, f64)> {
    let ac = GeomAdaptorCurve::new(c)?;
    let confusion = prec::confusion();
    let poles_close = |poles: &[occt_gp::Pnt]| -> (bool, f64) {
        let max_tol2 = max_tol * max_tol;
        let mut max_dist2: f64 = 0.0;
        let p1 = poles[0];
        for p2 in &poles[1..] {
            let d2 = p1.square_distance(p2);
            if d2 > max_tol2 {
                return (false, confusion);
            }
            if d2 > max_dist2 {
                max_dist2 = d2;
            }
        }
        (true, (1.000001 * max_dist2.sqrt()).max(confusion))
    };
    Ok(match ac.get_type() {
        CurveType::Circle => {
            let r = ac.circle()?.radius();
            if r > max_tol {
                (false, confusion)
            } else {
                (true, r.max(confusion))
            }
        }
        CurveType::BSplineCurve => poles_close(ac.bspline()?.poles()),
        CurveType::BezierCurve => poles_close(ac.bezier()?.poles()),
        _ => (false, confusion),
    })
}

fn line2d(p: Pnt2d, d: Dir2d) -> HCurve2d {
    Arc::new(Curve2d::Line(Line2d::from_pnt_dir(p, d)))
}

impl MakeFace {
    fn fail(e: FaceError) -> MakeFace {
        MakeFace { error: e, ..Default::default() }
    }

    /// MakeFace(S, TolDegen): the whole surface (Init(S, Bound = true)).
    pub fn surface(s: &HSurface, tol_degen: f64) -> Result<MakeFace> {
        let (u1, u2, v1, v2) = s.bounds();
        let m = Self::surface_bounds(s, u1, u2, v1, v2, tol_degen)?;
        if m.done {
            Builder.natural_restriction(&m.face, true)?;
        }
        Ok(m)
    }

    /// MakeFace(S, UMin, UMax, VMin, VMax, TolDegen).
    pub fn surface_bounds(ss: &HSurface, um: f64, uu: f64, vm: f64, vv: f64, tol_degen: f64) -> Result<MakeFace> {
        let (mut umin_, mut umax_, mut vmin_, mut vmax_) = (um, uu, vm, vv);
        let s = ss.clone();
        let bs = match &**ss {
            Surface::RectangularTrimmed(rs) => rs.basis_surface().clone(),
            _ => ss.clone(),
        };
        if matches!(&*bs, Surface::Offset(_)) {
            return Err(Error::NotImplemented("BRepLib_MakeFace on an offset surface: BRepLib::SameParameter"));
        }
        let epsilon = prec::p_confusion();
        let (umin, umax, vmin, vmax) = bs.bounds();
        if s.is_u_periodic() {
            (umin_, umax_) = elclib::adjust_periodic(umin, umax, epsilon, umin_, umax_);
        } else if umin_ > umax_ {
            std::mem::swap(&mut umin_, &mut umax_);
            if umin - umin_ > epsilon || umax_ - umax > epsilon {
                return Ok(Self::fail(FaceError::ParametersOutOfRange));
            }
        }
        if s.is_v_periodic() {
            (vmin_, vmax_) = elclib::adjust_periodic(vmin, vmax, epsilon, vmin_, vmax_);
        } else if vmin_ > vmax_ {
            std::mem::swap(&mut vmin_, &mut vmax_);
            if vmin - vmin_ > epsilon || vmax_ - vmax > epsilon {
                return Ok(Self::fail(FaceError::ParametersOutOfRange));
            }
        }
        let (u_min, u_max, v_min, v_max) = (umin_, umax_, vmin_, vmax_);
        let umininf = prec::is_negative_infinite(u_min);
        let umaxinf = prec::is_positive_infinite(u_max);
        let vmininf = prec::is_negative_infinite(v_min);
        let vmaxinf = prec::is_positive_infinite(v_max);
        let uclosed = s.is_u_closed() && (u_min - umin).abs() < epsilon && (u_max - umax).abs() < epsilon;
        let vclosed = s.is_v_closed() && (v_min - vmin).abs() < epsilon && (v_max - vmax).abs() < epsilon;
        let max_tol = tol_degen;
        let conf = prec::confusion();
        let (mut cumin, mut cumax, mut cvmin, mut cvmax): (Option<HCurve>, Option<HCurve>, Option<HCurve>, Option<HCurve>) =
            (None, None, None, None);
        let (mut dumin, mut dumax, mut dvmin, mut dvmax) = (false, false, false, false);
        let (mut umin_tol, mut umax_tol, mut vmin_tol, mut vmax_tol) = (conf, conf, conf, conf);
        if !umininf {
            let c: HCurve = Arc::new(s.u_iso(u_min)?);
            (dumin, umin_tol) = is_degenerated(&c, max_tol)?;
            cumin = Some(c);
        }
        if !umaxinf {
            let c: HCurve = Arc::new(s.u_iso(u_max)?);
            (dumax, umax_tol) = is_degenerated(&c, max_tol)?;
            cumax = Some(c);
        }
        if !vmininf {
            let c: HCurve = Arc::new(s.v_iso(v_min)?);
            (dvmin, vmin_tol) = is_degenerated(&c, max_tol)?;
            cvmin = Some(c);
        }
        if !vmaxinf {
            let c: HCurve = Arc::new(s.v_iso(v_max)?);
            (dvmax, vmax_tol) = is_degenerated(&c, max_tol)?;
            cvmax = Some(c);
        }
        let b = Builder;
        let (mut v00, mut v10, mut v11, mut v01) =
            (Vertex::default(), Vertex::default(), Vertex::default(), Vertex::default());
        if !umininf {
            if !vmininf {
                v00 = b.make_vertex(&s.d0(u_min, v_min)?, umin_tol.max(vmin_tol));
            }
            if !vmaxinf {
                v01 = b.make_vertex(&s.d0(u_min, v_max)?, umin_tol.max(vmax_tol));
            }
        }
        if !umaxinf {
            if !vmininf {
                v10 = b.make_vertex(&s.d0(u_max, v_min)?, umax_tol.max(vmin_tol));
            }
            if !vmaxinf {
                v11 = b.make_vertex(&s.d0(u_max, v_max)?, umax_tol.max(vmax_tol));
            }
        }
        if uclosed {
            v10 = v00.clone();
            v11 = v01.clone();
        }
        if vclosed {
            v01 = v00.clone();
            v11 = v10.clone();
        }
        if dumin {
            v00 = v01.clone();
        }
        if dumax {
            v10 = v11.clone();
        }
        if dvmin {
            v00 = v10.clone();
        }
        if dvmax {
            v01 = v11.clone();
        }
        let lumin = (!umininf).then(|| line2d(Pnt2d::new(u_min, 0.), Dir2d::DY));
        let lumax = (!umaxinf).then(|| line2d(Pnt2d::new(u_max, 0.), Dir2d::DY));
        let lvmin = (!vmininf).then(|| line2d(Pnt2d::new(0., v_min), Dir2d::DX));
        let lvmax = (!vmaxinf).then(|| line2d(Pnt2d::new(0., v_max), Dir2d::DX));
        let f = b.make_face(Some(s.clone()), conf);
        let (mut eumin, mut eumax, mut evmin, mut evmax) =
            (Edge::default(), Edge::default(), Edge::default(), Edge::default());
        let new_edge = |c: &Option<HCurve>, degen: bool, tol: f64| {
            if !degen {
                b.make_edge(c.clone(), tol)
            } else {
                b.make_edge_empty()
            }
        };
        let add_v = |e: &Edge, v: &mut Vertex, o: Orientation| -> Result<()> {
            v.set_orientation(o);
            b.add(e.as_shape(), v.as_shape())?;
            Ok(())
        };
        if !umininf {
            eumin = new_edge(&cumin, dumin, umin_tol);
            if uclosed {
                b.update_edge_pcurves_face(&eumin, lumax.clone(), lumin.clone(), &f, umin_tol.max(umax_tol))?;
            } else {
                b.update_edge_pcurve_face(&eumin, lumin.clone(), &f, umin_tol)?;
            }
            b.degenerated(&eumin, dumin)?;
            if !vmininf {
                add_v(&eumin, &mut v00, Orientation::Forward)?;
            }
            if !vmaxinf {
                add_v(&eumin, &mut v01, Orientation::Reversed)?;
            }
            b.range(&eumin, v_min, v_max, false)?;
        }
        if !umaxinf {
            if uclosed {
                eumax = eumin.clone();
            } else {
                eumax = new_edge(&cumax, dumax, umax_tol);
                b.update_edge_pcurve_face(&eumax, lumax.clone(), &f, umax_tol)?;
                b.degenerated(&eumax, dumax)?;
                if !vmininf {
                    add_v(&eumax, &mut v10, Orientation::Forward)?;
                }
                if !vmaxinf {
                    add_v(&eumax, &mut v11, Orientation::Reversed)?;
                }
                b.range(&eumax, v_min, v_max, false)?;
            }
        }
        if !vmininf {
            evmin = new_edge(&cvmin, dvmin, vmin_tol);
            if vclosed {
                b.update_edge_pcurves_face(&evmin, lvmin.clone(), lvmax.clone(), &f, vmin_tol.max(vmax_tol))?;
            } else {
                b.update_edge_pcurve_face(&evmin, lvmin.clone(), &f, vmin_tol)?;
            }
            b.degenerated(&evmin, dvmin)?;
            if !umininf {
                add_v(&evmin, &mut v00, Orientation::Forward)?;
            }
            if !umaxinf {
                add_v(&evmin, &mut v10, Orientation::Reversed)?;
            }
            b.range(&evmin, u_min, u_max, false)?;
        }
        if !vmaxinf {
            if vclosed {
                evmax = evmin.clone();
            } else {
                evmax = new_edge(&cvmax, dvmax, vmax_tol);
                b.update_edge_pcurve_face(&evmax, lvmax.clone(), &f, vmax_tol)?;
                b.degenerated(&evmax, dvmax)?;
                if !umininf {
                    add_v(&evmax, &mut v01, Orientation::Forward)?;
                }
                if !umaxinf {
                    add_v(&evmax, &mut v11, Orientation::Reversed)?;
                }
                b.range(&evmax, u_min, u_max, false)?;
            }
        }
        eumin.set_orientation(Orientation::Reversed);
        evmax.set_orientation(Orientation::Reversed);
        if !umininf && !umaxinf && vmininf && vmaxinf {
            let w = b.make_wire();
            b.add(w.as_shape(), eumin.as_shape())?;
            b.add(f.as_shape(), w.as_shape())?;
            let w = b.make_wire();
            b.add(w.as_shape(), eumax.as_shape())?;
            b.add(f.as_shape(), w.as_shape())?;
            f.set_closed(uclosed);
        } else if umininf && umaxinf && !vmininf && !vmaxinf {
            let w = b.make_wire();
            b.add(w.as_shape(), evmin.as_shape())?;
            b.add(f.as_shape(), w.as_shape())?;
            let w = b.make_wire();
            b.add(w.as_shape(), evmax.as_shape())?;
            b.add(f.as_shape(), w.as_shape())?;
            f.set_closed(vclosed);
        } else if !umininf || !umaxinf || !vmininf || !vmaxinf {
            let w = b.make_wire();
            if !umininf {
                b.add(w.as_shape(), eumin.as_shape())?;
            }
            if !vmininf {
                b.add(w.as_shape(), evmin.as_shape())?;
            }
            if !umaxinf {
                b.add(w.as_shape(), eumax.as_shape())?;
            }
            if !vmaxinf {
                b.add(w.as_shape(), evmax.as_shape())?;
            }
            b.add(f.as_shape(), w.as_shape())?;
            w.set_closed(!umininf && !umaxinf && !vmininf && !vmaxinf);
            f.set_closed(uclosed && vclosed);
        }
        Ok(MakeFace { face: f, error: FaceError::FaceDone, done: true })
    }

    /// MakeFace(S, W, Inside): the surface bounded by the wire (Init(S, Bound = false), Add(W)); with Inside, the
    /// wire is reversed when it would bound the outside.
    pub fn surface_wire(s: &HSurface, w: &Wire, inside: bool) -> Result<MakeFace> {
        let f = Builder.make_face(Some(s.clone()), prec::confusion());
        Builder.natural_restriction(&f, true)?;
        let mut m = MakeFace { face: f, error: FaceError::FaceDone, done: true };
        m.add(w)?;
        if inside && occt_topo::brep::tool::is_closed(w.as_shape()) {
            m.check_inside()?;
        }
        Ok(m)
    }

    /// MakeFace(F): a copy of the face (same surface, location, tolerance) with the same wires, to add more
    /// wires to. Faithful quirk: Init(F) never calls Done(), so until a wire is added the builder is not done
    /// (Face() throws StdFail_NotDone) although Error() says FaceDone.
    pub fn face(f: &Face) -> Result<MakeFace> {
        let nf = f.empty_copied();
        let mut it = TIter::of(f.as_shape());
        while it.more() {
            Builder.add(nf.as_shape(), it.value())?;
            it.next();
        }
        Ok(MakeFace { face: nf, error: FaceError::FaceDone, done: false })
    }

    /// MakeFace(F, W).
    pub fn face_wire(f: &Face, w: &Wire) -> Result<MakeFace> {
        let mut m = Self::face(f)?;
        m.add(w)?;
        Ok(m)
    }

    /// Add(W): one more wire; the face is no longer a natural restriction.
    pub fn add(&mut self, w: &Wire) -> Result<()> {
        Builder.add(self.face.as_shape(), w.as_shape())?;
        Builder.natural_restriction(&self.face, false)?;
        self.done = true;
        Ok(())
    }

    /// Build a validated planar face from an outer closed wire and zero or more inner (hole) wires.
    ///
    /// Rejects self-intersecting or overlapping wires, crossing wires, and inner wires lying outside
    /// the outer wire. Splits edges at isolated tangential wire-to-wire contact points so adjacent
    /// loops share a topological vertex.
    pub fn planar_profile(s: &HSurface, outer: &Wire, holes: &[Wire]) -> Result<Face> {
        let mut mf = Self::surface_wire(s, outer, true)?;
        crate::validate::validate_first_planar_wire(&mf.face, outer)?;
        for hw in holes {
            if !crate::validate::validate_and_insert_planar_wire(&mut mf.face, hw)? {
                mf.add(hw)?;
            }
        }
        Ok(mf.face_result()?.clone())
    }

    /// CheckInside: the wires reversed when the infinite point is IN (BRepTopAdaptor_FClass2d with tolerance 0).
    fn check_inside(&mut self) -> Result<()> {
        let fc = FClass2d::new(&self.face, 0.)?;
        if fc.perform_infinite_point()? == State::In {
            let s = self.face.empty_copied();
            let mut it = TIter::of(self.face.as_shape());
            while it.more() {
                Builder.add(s.as_shape(), &it.value().reversed())?;
                it.next();
            }
            self.face = s;
        }
        Ok(())
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn error(&self) -> FaceError {
        self.error
    }
    /// Face() (StdFail_NotDone when not done).
    pub fn face_result(&self) -> Result<&Face> {
        if self.done {
            Ok(&self.face)
        } else {
            Err(Error::NotDone("BRep_API: command not done"))
        }
    }
}
