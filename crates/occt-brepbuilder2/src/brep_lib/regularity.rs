//! BRepLib::OrientClosedSolid, ContinuityOfFaces (with its SurfaceProperties helper) and the three
//! EncodeRegularity forms (TKTopAlgo/BRepLib/BRepLib.cxx), with the part of GeomLProp_SLProps /
//! LProp_SurfaceUtils (GeomLProp_SurfaceUtils.hxx) and CSLib::Normal (CSLib.cxx) they use.

use crate::error::{Error, Result};
use crate::gcpnts::tangential::cmax;
use occt_approx2::extrema_pc::LocateExtPC;
use occt_brepadaptor::{BRepAdaptorCurve, CurveAdaptor};
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::geom2d::{GeomCurve2d, HCurve2d};
use occt_geom::{GeomSurface, HSurface, Shape as Cont, Surface};
use occt_gp::{precision as prec, Dir, Pnt, Trsf, Vec2d, Vec3, XYZ};
use occt_math::poly::DirectPolynomialRoots;
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::State;
use occt_topo::topods::Iterator as TIter;
use occt_topo::{
    top_exp, Builder, Edge, Explorer, Face, IndexedDataMapOfShapeListOfShape, Location, MapOfShape, Orientation, Shape,
    ShapeEnum, Solid,
};

/// BRepLib::OrientClosedSolid: reverses the solid when the infinite point is inside it; false when the classifier
/// answers ON or UNKNOWN.
pub fn orient_closed_solid(solid: &mut Solid) -> Result<bool> {
    let mut wh = SolidClassifier::new(solid.as_shape())?;
    wh.perform_infinite_point()?;
    match wh.state() {
        State::In => {
            let r = solid.as_shape().reversed();
            *solid = Solid::from_shape_unchecked(r);
        }
        State::On | State::Unknown => return Ok(false),
        _ => {}
    }
    Ok(true)
}

/// LProp_NotDefined / gp_Dir construction failures inside ContinuityOfFaces: caught by EncodeRegularity.
const NOT_DEFINED: Error = Error::Failure("LProp_NotDefined");

fn dir(v: XYZ) -> Result<Dir> {
    Ok(Dir::from_xyz(v)?)
}

/// CSLib::Normal(D1U, D1V, SinTol): the normal when both derivatives are non-null and not parallel.
fn cslib_normal(d1u: &Vec3, d1v: &Vec3, sin_tol: f64) -> Result<Option<Dir>> {
    let d1u_mag = d1u.square_magnitude();
    let d1v_mag = d1v.square_magnitude();
    let x = d1u.crossed(d1v);
    let res = occt_gp::gp::resolution();
    if d1u_mag <= res || d1v_mag <= res {
        return Ok(None);
    }
    let sin2 = x.square_magnitude() / (d1u_mag * d1v_mag);
    if sin2 < sin_tol * sin_tol {
        return Ok(None);
    }
    Ok(Some(dir(x.0)?))
}

/// The curvature results of LProp_SurfaceUtils::ComputeSurfCurvatures.
pub struct Curvatures {
    pub min: f64,
    pub max: f64,
    pub dir_min: Dir,
    pub dir_max: Dir,
}

/// Port of `GeomLProp_SLProps`: local differential properties (normal and principal curvatures)
/// of a `Geom_Surface` at parameter `(u, v)`.
pub struct SLProps {
    normal: Option<Dir>,
    curvatures: Option<Curvatures>,
}

impl SLProps {
    /// `GeomLProp_SLProps(S, U, V, N, Resolution)`.
    pub fn new(surf: &occt_geom::Surface, u: f64, v: f64, n: i32, resolution: f64) -> Result<Self> {
        use occt_geom::GeomSurface;
        if n >= 2 {
            let d = surf.d2(u, v)?;
            let normal = cslib_normal(&d.d1u, &d.d1v, resolution)?;
            let curvatures = match normal {
                Some(ref norm) => {
                    compute_curvatures(&d.d1u, &d.d1v, &d.d2u, &d.d2v, &d.d2uv, norm)?
                }
                None => None,
            };
            Ok(Self { normal, curvatures })
        } else if n >= 1 {
            let d = surf.d1(u, v)?;
            let normal = cslib_normal(&d.d1u, &d.d1v, resolution)?;
            Ok(Self {
                normal,
                curvatures: None,
            })
        } else {
            Ok(Self {
                normal: None,
                curvatures: None,
            })
        }
    }

    pub fn is_normal_defined(&self) -> bool {
        self.normal.is_some()
    }

    pub fn normal(&self) -> Option<Dir> {
        self.normal
    }

    pub fn is_curvature_defined(&self) -> bool {
        self.curvatures.is_some()
    }

    pub fn min_curvature(&self) -> Option<f64> {
        self.curvatures.as_ref().map(|c| c.min)
    }

    pub fn max_curvature(&self) -> Option<f64> {
        self.curvatures.as_ref().map(|c| c.max)
    }
}

/// LProp_SurfaceUtils::ComputeSurfCurvatures (the mean and Gaussian curvatures are not needed here).
fn compute_curvatures(d1u: &Vec3, d1v: &Vec3, d2u: &Vec3, d2v: &Vec3, duv: &Vec3, normal: &Dir) -> Result<Option<Curvatures>> {
    let norm = Vec3(normal.xyz());
    let e = d1u.square_magnitude();
    let f = d1u.dot(d1v);
    let g = d1v.square_magnitude();
    let l = norm.dot(d2u);
    let m = norm.dot(duv);
    let n = norm.dot(d2v);
    let a0 = e * m - f * l;
    let b0 = e * n - g * l;
    let c0 = f * n - g * m;
    let max_abc = cmax(cmax(a0.abs(), b0.abs()), c0.abs());
    if max_abc < prec::REAL_EPSILON {
        if g < prec::REAL_EPSILON {
            return Ok(None);
        }
        let k = n / g;
        return Ok(Some(Curvatures { min: k, max: k, dir_min: dir(d1u.0)?, dir_max: dir(d1u.crossed(&norm).0)? }));
    }
    let a = a0 / max_abc;
    let b = b0 / max_abc;
    let c = c0 / max_abc;
    let (curv1, curv2, v1, v2);
    if a.abs() > prec::REAL_EPSILON {
        let root = DirectPolynomialRoots::quadratic(a, b, c);
        if root.nb_solutions() != 2 {
            return Ok(None);
        }
        let r1 = root.value(1)?;
        let r2 = root.value(2)?;
        curv1 = ((l * r1 + 2.0 * m) * r1 + n) / ((e * r1 + 2.0 * f) * r1 + g);
        curv2 = ((l * r2 + 2.0 * m) * r2 + n) / ((e * r2 + 2.0 * f) * r2 + g);
        v1 = d1u.multiplied(r1).added(d1v);
        v2 = d1u.multiplied(r2).added(d1v);
    } else if c.abs() > prec::REAL_EPSILON {
        let root = DirectPolynomialRoots::quadratic(c, b, a);
        if root.nb_solutions() != 2 {
            return Ok(None);
        }
        let r1 = root.value(1)?;
        let r2 = root.value(2)?;
        curv1 = ((n * r1 + 2.0 * m) * r1 + l) / ((g * r1 + 2.0 * f) * r1 + e);
        curv2 = ((n * r2 + 2.0 * m) * r2 + l) / ((g * r2 + 2.0 * f) * r2 + e);
        v1 = d1u.added(&d1v.multiplied(r1));
        v2 = d1u.added(&d1v.multiplied(r2));
    } else {
        curv1 = l / e;
        curv2 = n / g;
        v1 = *d1u;
        v2 = *d1v;
    }
    Ok(Some(if curv1 < curv2 {
        Curvatures { min: curv1, max: curv2, dir_min: dir(v1.0)?, dir_max: dir(v2.0)? }
    } else {
        Curvatures { min: curv2, max: curv1, dir_min: dir(v2.0)?, dir_max: dir(v1.0)? }
    }))
}

/// SurfaceProperties of BRepLib.cxx over GeomLProp_SLProps(S, 2, Precision::Confusion()).
struct SurfaceProperties {
    surf: HSurface,
    trsf: Trsf,
    curve2d: HCurve2d,
    reversed: bool,
    lin_tol: f64,
    pnt: Pnt,
    d1u: Vec3,
    d1v: Vec3,
    d2u: Vec3,
    d2v: Vec3,
    duv: Vec3,
    tangent: Vec2d,
}

impl SurfaceProperties {
    fn new(surf: HSurface, trsf: Trsf, curve2d: HCurve2d, reversed: bool) -> Self {
        let z = Vec3(XYZ::new(0., 0., 0.));
        SurfaceProperties {
            surf,
            trsf,
            curve2d,
            reversed,
            lin_tol: prec::confusion(),
            pnt: Pnt::new(0., 0., 0.),
            d1u: z,
            d1v: z,
            d2u: z,
            d2v: z,
            duv: z,
            tangent: Vec2d::new(0., 0.),
        }
    }
    fn calculate(&mut self, t: f64) -> Result<()> {
        let r = self.curve2d.d1(t)?;
        self.tangent = r.d1;
        let s = self.surf.d2(r.p.x(), r.p.y())?;
        self.pnt = s.p;
        self.d1u = s.d1u;
        self.d1v = s.d1v;
        self.d2u = s.d2u;
        self.d2v = s.d2v;
        self.duv = s.d2uv;
        Ok(())
    }
    fn value(&self) -> Pnt {
        self.pnt.transformed(&self.trsf)
    }
    fn derivative(&self) -> Vec3 {
        let mut ortho = Vec2d::new(-self.tangent.y(), self.tangent.x());
        let len = ortho.magnitude();
        if len < prec::confusion() {
            return Vec3(XYZ::new(0., 0., 0.));
        }
        ortho = ortho.divided(len);
        if self.reversed {
            ortho = ortho.reversed();
        }
        let mut d = Vec3(XYZ::new(0., 0., 0.));
        d.set_linear_form_a2(ortho.x(), &self.d1u, ortho.y(), &self.d1v);
        d.transformed(&self.trsf)
    }
    fn second_derivative(&self) -> Vec3 {
        let mut ortho = Vec2d::new(-self.tangent.y(), self.tangent.x());
        // gp_Vec2d::Normalize's check is compiled out of OCCT's release build.
        let d = ortho.magnitude();
        ortho = Vec2d::new(ortho.x() / d, ortho.y() / d);
        let mut v = Vec3(XYZ::new(0., 0., 0.));
        v.set_linear_form_a3(ortho.x() * ortho.x(), &self.d2u, 2.0 * ortho.x() * ortho.y(), &self.duv, ortho.y() * ortho.y(), &self.d2v);
        v.transformed(&self.trsf)
    }
    fn normal_raw(&self) -> Result<Dir> {
        cslib_normal(&self.d1u, &self.d1v, self.lin_tol)?.ok_or(NOT_DEFINED)
    }
    fn normal(&self) -> Result<Dir> {
        Ok(self.normal_raw()?.transformed(&self.trsf))
    }
    /// Curvature(): principal directions and curvatures (max first), signs flipped for a reversed face and a
    /// negative transformation.
    fn curvature(&self) -> Result<(Dir, f64, Dir, f64)> {
        let normal = self.normal_raw()?;
        let tol2 = self.lin_tol * self.lin_tol;
        // IsTangentUDefined / IsTangentVDefined: the first or second derivative must not vanish (CN = 4).
        let tan_u = self.d1u.square_magnitude() > tol2 || self.d2u.square_magnitude() > tol2;
        let tan_v = self.d1v.square_magnitude() > tol2 || self.d2v.square_magnitude() > tol2;
        if !tan_u || !tan_v {
            return Err(NOT_DEFINED);
        }
        let c = compute_curvatures(&self.d1u, &self.d1v, &self.d2u, &self.d2v, &self.duv, &normal)?.ok_or(NOT_DEFINED)?;
        let mut d1 = c.dir_max;
        let mut d2 = c.dir_min;
        let mut k1 = c.max;
        let mut k2 = c.min;
        if self.reversed {
            k1 = -k1;
            k2 = -k2;
        }
        if self.trsf.is_negative() {
            k1 = -k1;
            k2 = -k2;
        }
        d1.transform(&self.trsf);
        d2.transform(&self.trsf);
        Ok((d1, k1, d2, k2))
    }
}

fn basis(s: HSurface) -> HSurface {
    match s.as_ref() {
        Surface::RectangularTrimmed(rt) => rt.basis_surface().clone(),
        _ => s,
    }
}

fn is_elementary(s: &Surface) -> bool {
    matches!(s, Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_))
}

/// BRepLib::ContinuityOfFaces(E, F1, F2, AngleTol): C0, G1, C1, G2, C2 or CN from 21 samples of the transverse
/// derivatives and principal curvatures of the two faces along the edge.
pub fn continuity_of_faces(e: &Edge, f1: &Face, f2: &Face, angle_tol: f64) -> Result<Cont> {
    let is_seam = f1.as_shape().is_equal(f2.as_shape());
    let (c1, c2, e2);
    if !f1.as_shape().is_same(f2.as_shape()) && bt::is_closed_on_face(e, f1) && bt::is_closed_on_face(e, f2) {
        let face1 = Face::from_shape_unchecked(f1.as_shape().oriented(Orientation::Forward));
        let mut e1: Option<Edge> = None;
        let mut ex = Explorer::find(face1.as_shape(), ShapeEnum::Edge);
        while ex.more() {
            if ex.current().is_same(e.as_shape()) {
                e1 = Some(Edge::from_shape_unchecked(ex.current().clone()));
                break;
            }
            ex.next();
        }
        let Some(e1) = e1 else { return Ok(Cont::C0) };
        c1 = bt::curve_on_surface(&e1, &face1).0;
        let face2 = Face::from_shape_unchecked(f2.as_shape().oriented(Orientation::Forward));
        let ee2 = Edge::from_shape_unchecked(e1.as_shape().reversed());
        c2 = bt::curve_on_surface(&ee2, &face2).0;
        e2 = ee2;
    } else {
        c1 = bt::curve_on_surface(e, f1).0;
        let mut ee2 = e.clone();
        if f1.as_shape().is_same(f2.as_shape()) {
            ee2 = Edge::from_shape_unchecked(ee2.as_shape().reversed());
        }
        c2 = bt::curve_on_surface(&ee2, f2).0;
        e2 = ee2;
    }
    let (Some(c1), Some(c2)) = (c1, c2) else { return Ok(Cont::C0) };
    let (s1, l1) = bt::surface(f1);
    let (s2, l2) = bt::surface(f2);
    let s1 = basis(s1.ok_or(Error::NullObject("BRep_Tool::Surface"))?);
    let s2 = basis(s2.ok_or(Error::NullObject("BRep_Tool::Surface"))?);
    let elementary = is_elementary(&s1) && is_elementary(&s2);
    if is_seam && elementary {
        return Ok(Cont::CN);
    }
    let mut sp1 = SurfaceProperties::new(s1, *l1.transformation(), c1, f1.as_shape().orientation() == Orientation::Reversed);
    let mut sp2 = SurfaceProperties::new(s2, *l2.transformation(), c2, f2.as_shape().orientation() == Orientation::Reversed);
    let (mut f, mut l) = bt::range(e);
    let eps = (l - f) / 100.;
    f += eps;
    l -= eps;
    let angle_tol2 = angle_tol * angle_tol;
    // The adaptor on the second face and its projector, made at the first refinement and kept.
    let hc2: std::cell::OnceCell<CurveAdaptor> = std::cell::OnceCell::new();
    let mut ext: Option<LocateExtPC> = None;
    let mut cont = if elementary { Cont::CN } else { Cont::C2 };
    let f2r = f2.as_shape().orientation() == Orientation::Reversed;
    let f1r = f1.as_shape().orientation() == Orientation::Reversed;
    let mut i = 0;
    while i <= 20 && cont > Cont::C0 {
        let u = f + (l - f) * i as f64 / 20.;
        i += 1;
        sp1.calculate(u)?;
        sp2.calculate(u)?;
        let der1 = sp1.derivative();
        let sq1 = der1.square_magnitude();
        let mut der2 = sp2.derivative();
        let mut sq2 = der2.square_magnitude();
        let mut smooth = der1.cross_square_magnitude(&der2) <= angle_tol2 * sq1 * sq2;
        if smooth {
            let mut n1 = sp1.normal()?;
            if f1r {
                n1 = n1.reversed();
            }
            let mut n2 = sp2.normal()?;
            if f2r {
                n2 = n2.reversed();
            }
            if n1.dot(&n2) < 0. {
                return Ok(Cont::C0);
            }
        }
        if !smooth {
            if hc2.get().is_none() {
                let _ = hc2.set(CurveAdaptor::BRep(Box::new(BRepAdaptorCurve::on_face(&e2, f2)?)));
                ext = Some(LocateExtPC::new(hc2.get().expect("adaptor"), f, l, prec::p_confusion())?);
            }
            let ext = ext.as_mut().expect("projector");
            ext.perform(&sp1.value(), u)?;
            if ext.is_done() && ext.is_min()? {
                let poc = ext.point()?;
                sp2.calculate(poc.parameter())?;
                der2 = sp2.derivative();
                sq2 = der2.square_magnitude();
            }
            smooth = der1.cross_square_magnitude(&der2) <= angle_tol2 * sq1 * sq2;
        }
        let mut cur;
        if smooth {
            cur = Cont::G1;
            if (sq1.sqrt() - sq2.sqrt()).abs() < prec::confusion() && der1.dot(&der2) > prec::square_confusion() {
                cur = Cont::C1;
            }
        } else {
            return Ok(Cont::C0);
        }
        if cont < Cont::G2 {
            continue;
        }
        let (cd10, ck10, cd11, ck11) = sp1.curvature()?;
        let (cd20, ck20, cd21, ck21) = sp2.curvature()?;
        let d2 = [cd20, cd21];
        let k2 = [ck20, ck21];
        for step in 0..=1 {
            if cd10.xyz().cross_square_magnitude(d2[step].xyz()) <= prec::square_confusion()
                && (ck10 - k2[step]).abs() < prec::confusion()
                && cd11.xyz().cross_square_magnitude(d2[1 - step].xyz()) <= prec::square_confusion()
                && (ck11 - k2[1 - step]).abs() < prec::confusion()
            {
                if cur == Cont::C1 && sp1.second_derivative().subtracted(&sp2.second_derivative()).square_magnitude() <= prec::square_confusion() {
                    cur = Cont::C2;
                } else {
                    cur = Cont::G2;
                }
                break;
            }
        }
        if cur < cont {
            cont = cur;
        }
    }
    if elementary && cont == Cont::C2 {
        cont = Cont::CN;
    }
    Ok(cont)
}

/// Errors from parts not ported (they must surface, not be swallowed like OCCT's exceptions).
fn is_gap(e: &Error) -> bool {
    format!("{e:?}").contains("NotImplemented") || format!("{e:?}").contains("not ported")
}

/// BRepLib::EncodeRegularity(E, F1, F2, TolAng): sets the continuity of the edge between the faces when it is not
/// above C0 (an exception in ContinuityOfFaces leaves it unset).
pub fn encode_regularity_edge(e: &Edge, f1: &Face, f2: &Face, tol_ang: f64) -> Result<()> {
    if bt::continuity_faces(e, f1, f2) <= Cont::C0 {
        match continuity_of_faces(e, f1, f2, tol_ang) {
            Ok(c) => Builder.continuity_faces(e, f1, f2, c)?,
            Err(err) if is_gap(&err) => return Err(err),
            Err(_) => {}
        }
    }
    Ok(())
}

fn encode_shape(s: &Shape, tol_ang: f64, map: &mut MapOfShape, only: Option<&MapOfShape>) -> Result<()> {
    let sh = s.located(Location::default());
    if !map.add(&sh) {
        return Ok(());
    }
    if matches!(sh.shape_type(), ShapeEnum::Compound | ShapeEnum::CompSolid) {
        for c in TIter::of(&sh) {
            encode_shape(&c, tol_ang, map, only)?;
        }
        return Ok(());
    }
    let mut m = IndexedDataMapOfShapeListOfShape::new();
    top_exp::map_shapes_and_ancestors(&sh, ShapeEnum::Edge, ShapeEnum::Face, &mut m);
    for i in 1..=m.extent() {
        let e = Edge::from_shape_unchecked(m.find_key(i).clone());
        if let Some(only) = only {
            if !only.is_empty() {
                let pure = e.as_shape().located(Location::default()).oriented(Orientation::Forward);
                if !only.contains(&pure) {
                    continue;
                }
            }
        }
        let mut found = false;
        let mut f1: Option<Face> = None;
        let mut f2: Option<Face> = None;
        for fs in m.find_from_index(i).iter() {
            if found {
                break;
            }
            match &f1 {
                None => f1 = Some(Face::from_shape_unchecked(fs.clone())),
                Some(a) => {
                    if !a.as_shape().is_same(fs) {
                        found = true;
                        f2 = Some(Face::from_shape_unchecked(fs.clone()));
                    }
                }
            }
        }
        if !found {
            if let Some(a) = &f1 {
                let ore = e.as_shape().orientation();
                let mut ex = Explorer::find(a.as_shape(), ShapeEnum::Edge);
                while ex.more() && !found {
                    let cur = ex.current();
                    if e.as_shape().is_same(cur) && ore != cur.orientation() {
                        found = true;
                        f2 = Some(a.clone());
                    }
                    ex.next();
                }
            }
        }
        if found {
            encode_regularity_edge(&e, f1.as_ref().expect("f1"), f2.as_ref().expect("f2"), tol_ang)?;
        }
    }
    Ok(())
}

/// BRepLib::EncodeRegularity(S, TolAng): the regularity of every edge shared by two faces (or a seam), for each
/// distinct sub-shape of compounds (locations ignored).
pub fn encode_regularity(s: &Shape, tol_ang: f64) -> Result<()> {
    let mut map = MapOfShape::new();
    encode_shape(s, tol_ang, &mut map, None)
}

/// BRepLib::EncodeRegularity(S, LE, TolAng): only the edges of the list.
pub fn encode_regularity_list(s: &Shape, le: &[Shape], tol_ang: f64) -> Result<()> {
    let mut pure = MapOfShape::new();
    for e in le {
        pure.add(&e.located(Location::default()).oriented(Orientation::Forward));
    }
    let mut map = MapOfShape::new();
    encode_shape(s, tol_ang, &mut map, Some(&pure))
}
