//! BRepTools::Read of the text `.brep` format (ModelingData/TKBRep/BRepTools/BRepTools.cxx, BRepTools_ShapeSet.cxx,
//! TopTools/TopTools_ShapeSet.cxx, TopTools_LocationSet.cxx; TKGeomBase/GeomTools: GeomTools.cxx (GetReal),
//! GeomTools_CurveSet.cxx, GeomTools_Curve2dSet.cxx, GeomTools_SurfaceSet.cxx).
//!
//! The reader mirrors OCCT's: the same tokenisation as C++ `operator>>` on an istream (an integer stops at the
//! first non-digit, so `4CN` is the pcurve index 4 followed by the regularity `CN`), the same geometry constructors
//! (directions normalised by gp_Dir::SetCoord, gp_Ax2(P, N, Vx), gp_Ax3 with YReverse when indirect, ...) and the
//! same BRep_Builder calls in the same order, so a file read by both gives bit-identical shapes.
//!
//! Supported: format versions 1-3; every curve and surface kind occt-geom has ported (3D: line, conics, Bezier,
//! B-spline, trimmed, offset; 2D: line, conics, trimmed; surfaces: elementary, extrusion, revolution, Bezier,
//! B-spline). A kind not ported yet becomes a null geometry, as OCCT does for a curve it fails to build.
//! Not supported: polygons and triangulations (a file with any is refused), the V1 `Check` pass on faces
//! (BRepTools::Update).

use crate::brep::Continuity;
use crate::error::{Error, Result};
use crate::top_abs::{Orientation, ShapeEnum};
use crate::top_loc::Location;
use crate::topods::{Builder, Edge, Face, Shape};
use occt_geom::geom2d::{self, Curve2d, HCurve2d};
use occt_geom::{self as geom, Curve, HCurve, HSurface, Surface};
use occt_gp::{Ax1, Ax2, Ax22d, Ax3, Dir, Dir2d, Pnt, Pnt2d, Trsf};
use std::sync::Arc;

/// A C++ istream over the text, with OCCT's failbit semantics reduced to `fail`.
struct In<'a> {
    s: &'a [u8],
    pos: usize,
    fail: bool,
}

impl<'a> In<'a> {
    fn skip_ws(&mut self) {
        while self.pos < self.s.len() && self.s[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
    }
    /// `IS >> char[]`: a whitespace-delimited word.
    fn word(&mut self) -> &'a str {
        self.skip_ws();
        let start = self.pos;
        while self.pos < self.s.len() && !self.s[self.pos].is_ascii_whitespace() {
            self.pos += 1;
        }
        if start == self.pos {
            self.fail = true;
        }
        std::str::from_utf8(&self.s[start..self.pos]).unwrap_or("")
    }
    /// `IS >> int`: optional sign and digits, stopping at the first other character.
    fn int(&mut self) -> i32 {
        self.skip_ws();
        let start = self.pos;
        if self.pos < self.s.len() && (self.s[self.pos] == b'+' || self.s[self.pos] == b'-') {
            self.pos += 1;
        }
        let digits = self.pos;
        while self.pos < self.s.len() && self.s[self.pos].is_ascii_digit() {
            self.pos += 1;
        }
        if digits == self.pos {
            self.fail = true;
            return 0;
        }
        std::str::from_utf8(&self.s[start..self.pos]).ok().and_then(|t| t.parse().ok()).unwrap_or_else(|| {
            self.fail = true;
            0
        })
    }
    /// `IS >> bool` (noboolalpha): 0 or 1.
    fn boolean(&mut self) -> bool {
        match self.int() {
            0 => false,
            1 => true,
            _ => {
                self.fail = true;
                true
            }
        }
    }
    /// GeomTools::GetReal: a word converted by Strtod (the longest numeric prefix; 0 when there is none).
    fn real(&mut self) -> f64 {
        if self.pos >= self.s.len() {
            return 0.0;
        }
        let w = self.word();
        if let Ok(v) = w.parse::<f64>() {
            return v;
        }
        // Strtod semantics on a token with trailing garbage: the longest prefix that parses.
        (1..w.len()).rev().find_map(|n| w[..n].parse::<f64>().ok()).unwrap_or(0.0)
    }
    /// `IS.getline(buf, n, '\n')`: the rest of the current line (the newline is consumed).
    fn getline(&mut self) -> &'a str {
        let start = self.pos;
        while self.pos < self.s.len() && self.s[self.pos] != b'\n' {
            self.pos += 1;
        }
        let line = std::str::from_utf8(&self.s[start..self.pos]).unwrap_or("");
        if self.pos < self.s.len() {
            self.pos += 1;
        } else {
            self.fail = true;
        }
        line
    }
    fn pnt(&mut self) -> Pnt {
        let (x, y, z) = (self.real(), self.real(), self.real());
        Pnt::new(x, y, z)
    }
    /// `IS >> gp_Dir`: SetCoord normalises (a null vector is a construction failure: the default X is kept,
    /// which only matters for files OCCT could not read either).
    fn dir(&mut self) -> Dir {
        let (x, y, z) = (self.real(), self.real(), self.real());
        Dir::new(x, y, z).unwrap_or(Dir::new(1., 0., 0.).unwrap())
    }
    fn pnt2d(&mut self) -> Pnt2d {
        let (x, y) = (self.real(), self.real());
        Pnt2d::new(x, y)
    }
    fn dir2d(&mut self) -> Dir2d {
        let (x, y) = (self.real(), self.real());
        Dir2d::new(x, y).unwrap_or(Dir2d::new(1., 0.).unwrap())
    }
}

// ---- GeomTools_CurveSet::ReadCurve

fn ax2_of(i: &mut In) -> Option<Ax2> {
    let p = i.pnt();
    let a = i.dir();
    let ax = i.dir();
    let _ay = i.dir();
    Ax2::new(p, a, ax).ok()
}

fn read_curve(i: &mut In) -> Option<HCurve> {
    let ctype = i.int();
    if i.fail {
        return None;
    }
    let c: Option<Curve> = match ctype {
        1 => {
            let p = i.pnt();
            let d = i.dir();
            Some(geom::Line::from_pnt_dir(p, d).into())
        }
        2 => {
            let a = ax2_of(i);
            let r = i.real();
            a.and_then(|a| geom::Circle::new(a, r).ok()).map(Into::into)
        }
        3 => {
            let a = ax2_of(i);
            let (r1, r2) = (i.real(), i.real());
            a.and_then(|a| geom::Ellipse::new(a, r1, r2).ok()).map(Into::into)
        }
        4 => {
            let a = ax2_of(i);
            let f = i.real();
            a.and_then(|a| geom::Parabola::new(a, f).ok()).map(Into::into)
        }
        5 => {
            let a = ax2_of(i);
            let (r1, r2) = (i.real(), i.real());
            a.and_then(|a| geom::Hyperbola::new(a, r1, r2).ok()).map(Into::into)
        }
        6 => {
            let rational = i.boolean();
            let degree = i.int();
            let n = (degree + 1).max(0) as usize;
            let (mut poles, mut weights) = (Vec::with_capacity(n), Vec::with_capacity(n));
            for _ in 0..n {
                poles.push(i.pnt());
                if rational {
                    weights.push(i.real());
                }
                if i.fail {
                    return None;
                }
            }
            if rational {
                geom::BezierCurve::new_rational(poles, weights).ok().map(Into::into)
            } else {
                geom::BezierCurve::new(poles).ok().map(Into::into)
            }
        }
        7 => {
            let rational = i.boolean();
            let periodic = i.boolean();
            let (degree, nbpoles, nbknots) = (i.int(), i.int(), i.int());
            let (mut poles, mut weights) = (Vec::new(), Vec::new());
            for _ in 0..nbpoles.max(0) {
                poles.push(i.pnt());
                if rational {
                    weights.push(i.real());
                }
                if i.fail {
                    return None;
                }
            }
            let (mut knots, mut mults) = (Vec::new(), Vec::new());
            for _ in 0..nbknots.max(0) {
                knots.push(i.real());
                mults.push(i.int());
                if i.fail {
                    return None;
                }
            }
            if rational {
                geom::BSplineCurve::new_rational(poles, weights, knots, mults, degree, periodic, true).ok().map(Into::into)
            } else {
                geom::BSplineCurve::new(poles, knots, mults, degree, periodic).ok().map(Into::into)
            }
        }
        8 => {
            let (p1, p2) = (i.real(), i.real());
            let bc = read_curve(i);
            if i.fail {
                return None;
            }
            bc.and_then(|bc| geom::TrimmedCurve::new(bc, p1, p2, true, false).ok()).map(Into::into)
        }
        9 => {
            let p = i.real();
            let d = i.dir();
            let bc = read_curve(i);
            if i.fail {
                return None;
            }
            bc.and_then(|bc| geom::OffsetCurve::new(bc, p, d, false).ok()).map(Into::into)
        }
        _ => {
            i.fail = true;
            None
        }
    };
    if i.fail {
        return None;
    }
    c.map(Arc::new)
}

// ---- GeomTools_Curve2dSet::ReadCurve2d

fn ax22d_of(i: &mut In) -> Ax22d {
    let p = i.pnt2d();
    let ax = i.dir2d();
    let ay = i.dir2d();
    Ax22d::new(p, ax, ay)
}

fn read_curve2d(i: &mut In) -> Option<HCurve2d> {
    let ctype = i.int();
    if i.fail {
        return None;
    }
    let c: Option<Curve2d> = match ctype {
        1 => {
            let p = i.pnt2d();
            let d = i.dir2d();
            Some(geom2d::Line2d::from_pnt_dir(p, d).into())
        }
        2 => {
            let a = ax22d_of(i);
            let r = i.real();
            geom2d::Circle2d::from_ax22d(a, r).ok().map(Into::into)
        }
        3 => {
            let a = ax22d_of(i);
            let (r1, r2) = (i.real(), i.real());
            geom2d::Ellipse2d::from_ax22d(a, r1, r2).ok().map(Into::into)
        }
        5 => {
            let a = ax22d_of(i);
            let (r1, r2) = (i.real(), i.real());
            geom2d::Hyperbola2d::from_ax22d(a, r1, r2).ok().map(Into::into)
        }
        8 => {
            let (p1, p2) = (i.real(), i.real());
            let bc = read_curve2d(i);
            if i.fail {
                return None;
            }
            bc.and_then(|bc| geom2d::TrimmedCurve2d::new(bc, p1, p2, true, false).ok()).map(Into::into)
        }
        9 => {
            let p = i.real();
            let bc = read_curve2d(i);
            if i.fail {
                return None;
            }
            bc.and_then(|bc| geom2d::OffsetCurve2d::new(bc, p, false).ok()).map(Into::into)
        }
        4 => {
            let a = ax22d_of(i);
            let f = i.real();
            geom2d::Parabola2d::from_ax22d(a, f).ok().map(Into::into)
        }
        6 => {
            let rational = i.boolean();
            let degree = i.int();
            let n = (degree + 1).max(0) as usize;
            let (mut poles, mut weights) = (Vec::with_capacity(n), Vec::with_capacity(n));
            for _ in 0..n {
                poles.push(i.pnt2d());
                if rational {
                    weights.push(i.real());
                }
                if i.fail {
                    return None;
                }
            }
            if rational {
                geom2d::BezierCurve2d::new_rational(poles, &weights).ok().map(Into::into)
            } else {
                geom2d::BezierCurve2d::new(poles).ok().map(Into::into)
            }
        }
        7 => {
            let rational = i.boolean();
            let periodic = i.boolean();
            let (degree, nbpoles, nbknots) = (i.int(), i.int(), i.int());
            let (mut poles, mut weights) = (Vec::new(), Vec::new());
            for _ in 0..nbpoles.max(0) {
                poles.push(i.pnt2d());
                if rational {
                    weights.push(i.real());
                }
                if i.fail {
                    return None;
                }
            }
            let (mut knots, mut mults) = (Vec::new(), Vec::new());
            for _ in 0..nbknots.max(0) {
                knots.push(i.real());
                mults.push(i.int());
                if i.fail {
                    return None;
                }
            }
            if rational {
                geom2d::BSplineCurve2d::new_rational(poles, weights, knots, mults, degree, periodic).ok().map(Into::into)
            } else {
                geom2d::BSplineCurve2d::new(poles, knots, mults, degree, periodic).ok().map(Into::into)
            }
        }
        _ => {
            i.fail = true;
            None
        }
    };
    if i.fail {
        return None;
    }
    c.map(Arc::new)
}

// ---- GeomTools_SurfaceSet::ReadSurface

fn ax3_of(i: &mut In) -> Option<Ax3> {
    let p = i.pnt();
    let a = i.dir();
    let ax = i.dir();
    let ay = i.dir();
    let mut ax3 = Ax3::new(p, a, ax).ok()?;
    if ay.dot_cross(&a, &ax) < 0.0 {
        ax3.y_reverse();
    }
    Some(ax3)
}

fn read_surface(i: &mut In) -> Option<HSurface> {
    let stype = i.int();
    if i.fail {
        return None;
    }
    let s: Option<Surface> = match stype {
        1 => ax3_of(i).map(|a| geom::Plane::new(a).into()),
        2 => {
            let a = ax3_of(i);
            let r = i.real();
            a.and_then(|a| geom::CylindricalSurface::new(a, r).ok()).map(Into::into)
        }
        3 => {
            let a = ax3_of(i);
            let (r, ang) = (i.real(), i.real());
            a.and_then(|a| geom::ConicalSurface::new(a, ang, r).ok()).map(Into::into)
        }
        4 => {
            let a = ax3_of(i);
            let r = i.real();
            a.and_then(|a| geom::SphericalSurface::new(a, r).ok()).map(Into::into)
        }
        5 => {
            let a = ax3_of(i);
            let (r1, r2) = (i.real(), i.real());
            a.and_then(|a| geom::ToroidalSurface::new(a, r1, r2).ok()).map(Into::into)
        }
        6 => {
            let d = i.dir();
            let c = read_curve(i);
            if i.fail {
                return None;
            }
            c.map(|c| geom::SurfaceOfLinearExtrusion::new(c, d).into())
        }
        7 => {
            let p = i.pnt();
            let d = i.dir();
            let c = read_curve(i);
            if i.fail {
                return None;
            }
            c.map(|c| geom::SurfaceOfRevolution::new(c, &Ax1::new(p, d)).into())
        }
        8 => {
            let (ur, vr) = (i.boolean(), i.boolean());
            let (ud, vd) = (i.int(), i.int());
            let (nu, nv) = ((ud + 1).max(0) as usize, (vd + 1).max(0) as usize);
            let (mut poles, mut weights) = (Vec::with_capacity(nu * nv), Vec::with_capacity(nu * nv));
            for _ in 0..nu * nv {
                poles.push(i.pnt());
                if ur || vr {
                    weights.push(i.real());
                }
                if i.fail {
                    return None;
                }
            }
            if ur || vr {
                geom::BezierSurface::new_rational(&poles, &weights, nv).ok().map(Into::into)
            } else {
                geom::BezierSurface::new(&poles, nv).ok().map(Into::into)
            }
        }
        9 => {
            let (ur, vr) = (i.boolean(), i.boolean());
            let (up, vp) = (i.boolean(), i.boolean());
            let (ud, vd) = (i.int(), i.int());
            let (nup, nvp) = (i.int().max(0) as usize, i.int().max(0) as usize);
            let (nuk, nvk) = (i.int().max(0) as usize, i.int().max(0) as usize);
            let (mut poles, mut weights) = (Vec::with_capacity(nup * nvp), Vec::with_capacity(nup * nvp));
            for _ in 0..nup * nvp {
                poles.push(i.pnt());
                if ur || vr {
                    weights.push(i.real());
                }
                if i.fail {
                    return None;
                }
            }
            let knots = |n: usize, i: &mut In| {
                let (mut k, mut m) = (Vec::with_capacity(n), Vec::with_capacity(n));
                for _ in 0..n {
                    k.push(i.real());
                    m.push(i.int());
                }
                (k, m)
            };
            let (uk, um) = knots(nuk, i);
            let (vk, vm) = knots(nvk, i);
            if i.fail {
                return None;
            }
            if ur || vr {
                geom::BSplineSurface::new_rational(&poles, &weights, nvp, &uk, &vk, &um, &vm, ud, vd, up, vp)
                    .ok()
                    .map(Into::into)
            } else {
                geom::BSplineSurface::new(&poles, nvp, &uk, &vk, &um, &vm, ud, vd, up, vp).ok().map(Into::into)
            }
        }
        10 => {
            let (u1, u2, v1, v2) = (i.real(), i.real(), i.real(), i.real());
            let bs = read_surface(i);
            if i.fail {
                return None;
            }
            bs.and_then(|bs| geom::RectangularTrimmedSurface::new(bs, u1, u2, v1, v2, true, true).ok()).map(Into::into)
        }
        11 => {
            let o = i.real();
            let bs = read_surface(i);
            if i.fail {
                return None;
            }
            bs.and_then(|bs| geom::OffsetSurface::new(bs, o, true).ok()).map(Into::into)
        }
        _ => {
            i.fail = true;
            None
        }
    };
    if i.fail {
        return None;
    }
    s.map(Arc::new)
}

/// GeomTools_*Set::Read: "<Title> n" then n entries.
fn read_table<T>(i: &mut In, title: &'static str, mut f: impl FnMut(&mut In) -> Option<T>) -> Result<Vec<Option<T>>> {
    if i.word() != title {
        return Err(Error::Format(title));
    }
    let n = i.int();
    let mut v = Vec::with_capacity(n.max(0) as usize);
    for _ in 0..n {
        let x = f(i);
        if i.fail {
            return Err(Error::Format(title));
        }
        v.push(x);
    }
    Ok(v)
}

/// The geometry and location tables (Curve(I), Curve2d(I), Surface(I), Location(I): 1-based, null outside).
struct Sets {
    locations: Vec<Location>,
    curves2d: Vec<Option<HCurve2d>>,
    curves: Vec<Option<HCurve>>,
    surfaces: Vec<Option<HSurface>>,
}

fn get<T: Clone>(v: &[Option<T>], i: i32) -> Option<T> {
    if i <= 0 || i as usize > v.len() {
        None
    } else {
        v[i as usize - 1].clone()
    }
}

impl Sets {
    fn loc(&self, l: i32) -> Location {
        if l <= 0 || l as usize > self.locations.len() {
            Location::default()
        } else {
            self.locations[l as usize - 1].clone()
        }
    }
}

/// TopTools_LocationSet::Read
fn read_locations(i: &mut In) -> Result<Vec<Location>> {
    if i.word() != "Locations" {
        return Err(Error::Format("Not a location table"));
    }
    let n = i.int();
    let mut map: Vec<Location> = Vec::new();
    let mut l = Location::default();
    for _ in 0..n {
        let typ = i.int();
        if typ == 1 {
            let mut v = [0.0; 12];
            for x in v.iter_mut() {
                *x = i.real();
            }
            if i.fail {
                return Err(Error::Format("location"));
            }
            let mut t = Trsf::new();
            t.set_values(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8], v[9], v[10], v[11])
                .map_err(|_| Error::Format("gp_Trsf::SetValues, null determinant"))?;
            l = Location::new(&t);
        } else if typ == 2 {
            l = Location::default();
            let mut l1 = i.int();
            while l1 != 0 && !i.fail {
                let p = i.int();
                let base = map.get((l1 - 1) as usize).cloned().ok_or(Error::Format("location index"))?;
                l = base.powered(p).multiplied(&l);
                l1 = i.int();
            }
        }
        if !l.is_identity() && !map.contains(&l) {
            map.push(l.clone());
        }
    }
    Ok(map)
}

/// ReadRegularity
fn read_regularity(i: &mut In) -> Continuity {
    let w = i.word().as_bytes();
    match (w.first(), w.get(1)) {
        (Some(b'C'), Some(b'0')) => Continuity::C0,
        (Some(b'C'), Some(b'1')) => Continuity::C1,
        (Some(b'C'), Some(b'2')) => Continuity::C2,
        (Some(b'C'), Some(b'3')) => Continuity::C3,
        (Some(b'C'), Some(b'N')) => Continuity::CN,
        (Some(b'G'), Some(b'1')) => Continuity::G1,
        (Some(b'G'), Some(b'2')) => Continuity::G2,
        _ => Continuity::C0,
    }
}

/// ReadShapeEnum
fn read_shape_enum(i: &mut In) -> ShapeEnum {
    let w = i.word().as_bytes();
    match (w.first(), w.get(1)) {
        (Some(b'V'), _) => ShapeEnum::Vertex,
        (Some(b'E'), _) => ShapeEnum::Edge,
        (Some(b'W'), _) => ShapeEnum::Wire,
        (Some(b'F'), _) => ShapeEnum::Face,
        (Some(b'S'), Some(b'h')) => ShapeEnum::Shell,
        (Some(b'S'), _) => ShapeEnum::Solid,
        (Some(b'C'), Some(b'S')) => ShapeEnum::CompSolid,
        _ => ShapeEnum::Compound,
    }
}

/// BRepTools_ShapeSet::ReadGeometry(T, IS, S)
fn read_shape_geometry(b: &Builder, t: ShapeEnum, i: &mut In, sets: &Sets, format: i32) -> Result<Shape> {
    let fail = || Error::Format("BRepTools_ShapeSet::ReadGeometry");
    Ok(match t {
        ShapeEnum::Vertex => {
            let tol = i.real();
            let p = i.pnt();
            if i.fail {
                return Err(fail());
            }
            let v = b.make_vertex(&p, tol);
            loop {
                let p1 = i.real();
                if i.fail {
                    return Err(fail());
                }
                let val = i.int();
                let mut pr = None;
                match val {
                    1 => {
                        let c = i.int();
                        if let Some(c) = get(&sets.curves, c) {
                            pr = Some(crate::brep::PointRepresentation::OnCurve {
                                parameter: p1,
                                curve: Some(c),
                                location: Location::default(),
                            });
                        }
                    }
                    2 => {
                        let pc = i.int();
                        let s = i.int();
                        if let (Some(pc), Some(s)) = (get(&sets.curves2d, pc), get(&sets.surfaces, s)) {
                            pr = Some(crate::brep::PointRepresentation::OnCurveOnSurface {
                                parameter: p1,
                                pcurve: Some(pc),
                                surface: Some(s),
                                location: Location::default(),
                            });
                        }
                    }
                    3 => {
                        let p2 = i.real();
                        if i.fail {
                            return Err(fail());
                        }
                        let s = i.int();
                        if let Some(s) = get(&sets.surfaces, s) {
                            pr = Some(crate::brep::PointRepresentation::OnSurface {
                                parameter: p1,
                                parameter2: p2,
                                surface: Some(s),
                                location: Location::default(),
                            });
                        }
                    }
                    _ => {}
                }
                if val > 0 {
                    let l = i.int();
                    if let Some(mut pr) = pr {
                        match &mut pr {
                            crate::brep::PointRepresentation::OnCurve { location, .. }
                            | crate::brep::PointRepresentation::OnCurveOnSurface { location, .. }
                            | crate::brep::PointRepresentation::OnSurface { location, .. } => *location = sets.loc(l),
                        }
                        v.tshape().unwrap().vertex_data_mut().unwrap().points.push(pr);
                    }
                } else {
                    break;
                }
            }
            v.into()
        }
        ShapeEnum::Edge => {
            let e: Edge = b.make_edge_empty();
            let tol = i.real();
            if i.fail {
                return Err(fail());
            }
            b.same_parameter(&e, i.int() == 1)?;
            b.same_range(&e, i.int() == 1)?;
            b.degenerated(&e, i.int() == 1)?;
            loop {
                let val = i.int();
                match val {
                    1 => {
                        let (c, l) = (i.int(), i.int());
                        let curve = get(&sets.curves, c);
                        if curve.is_some() {
                            b.update_edge_curve(&e, curve.clone(), &sets.loc(l), tol)?;
                        }
                        let (first, last) = (i.real(), i.real());
                        if i.fail {
                            return Err(fail());
                        }
                        if curve.is_some() {
                            b.range(&e, first, last, true)?;
                        }
                    }
                    2 | 3 => {
                        let closed = val == 3;
                        let pc = i.int();
                        let mut pc2 = 0;
                        let mut reg = Continuity::C0;
                        if closed {
                            pc2 = i.int();
                            reg = read_regularity(i);
                        }
                        let (s, l) = (i.int(), i.int());
                        let (first, last) = (i.real(), i.real());
                        if i.fail {
                            return Err(fail());
                        }
                        let mut uv = None;
                        if format == 2 {
                            let (pfx, pfy, plx, ply) = (i.real(), i.real(), i.real(), i.real());
                            if i.fail {
                                return Err(fail());
                            }
                            uv = Some((Pnt2d::new(pfx, pfy), Pnt2d::new(plx, ply)));
                        }
                        let c1 = get(&sets.curves2d, pc);
                        let c2 = if closed { get(&sets.curves2d, pc2) } else { None };
                        let surf = get(&sets.surfaces, s);
                        if c1.is_none() || (closed && c2.is_none()) || surf.is_none() {
                            continue;
                        }
                        let loc = sets.loc(l);
                        if closed {
                            match uv {
                                Some((pf, pl)) => b.update_edge_pcurves_uv(&e, c1, c2, surf.as_ref(), &loc, tol, pf, pl)?,
                                None => b.update_edge_pcurves(&e, c1, c2, surf.as_ref(), &loc, tol)?,
                            }
                            b.continuity(&e, surf.as_ref(), surf.as_ref(), &loc, &loc, reg)?;
                        } else {
                            match uv {
                                Some((pf, pl)) => b.update_edge_pcurve_uv(&e, c1, surf.as_ref(), &loc, tol, pf, pl)?,
                                None => b.update_edge_pcurve(&e, c1, surf.as_ref(), &loc, tol)?,
                            }
                        }
                        b.range_on_surface(&e, surf.as_ref(), &loc, first, last)?;
                    }
                    4 => {
                        let reg = read_regularity(i);
                        let (s, l, s2, l2) = (i.int(), i.int(), i.int(), i.int());
                        let (s, s2) = (get(&sets.surfaces, s), get(&sets.surfaces, s2));
                        if s.is_none() || s2.is_none() {
                            continue;
                        }
                        b.continuity(&e, s.as_ref(), s2.as_ref(), &sets.loc(l), &sets.loc(l2), reg)?;
                    }
                    5..=7 => return Err(Error::Format("polygons are not supported")),
                    _ => {}
                }
                if val <= 0 || i.fail {
                    break;
                }
            }
            e.into()
        }
        ShapeEnum::Wire => b.make_wire().into(),
        ShapeEnum::Face => {
            let f: Face = b.make_face_empty();
            let val = i.int();
            if val == 0 || val == 1 {
                let tol = i.real();
                if i.fail {
                    return Err(fail());
                }
                let (s, l) = (i.int(), i.int());
                if let Some(s) = get(&sets.surfaces, s) {
                    b.update_face(&f, Some(s), &sets.loc(l), tol)?;
                    b.natural_restriction(&f, val == 1)?;
                }
            } else if val == 2 {
                return Err(Error::Format("triangulations are not supported"));
            }
            i.getline();
            let line = i.getline();
            if line.starts_with('2') {
                return Err(Error::Format("triangulations are not supported"));
            }
            f.into()
        }
        ShapeEnum::Shell => b.make_shell().into(),
        ShapeEnum::Solid => b.make_solid().into(),
        ShapeEnum::CompSolid => b.make_compsolid().into(),
        ShapeEnum::Compound | ShapeEnum::Shape => b.make_compound().into(),
    })
}

/// TopTools_ShapeSet::Read(S, IS, nbshapes): a reference "+k l" (k counted from the end of a table of `nb`
/// shapes, of which `shapes` are read so far), or "*".
fn read_ref(i: &mut In, shapes: &[Shape], nb: usize, sets: &Sets) -> Result<Option<Shape>> {
    if nb < 1 {
        return Ok(None);
    }
    let w = i.word();
    let bytes = w.as_bytes();
    if bytes.is_empty() || bytes[0] == b'*' {
        return Ok(None);
    }
    // atoi(buffer + 1)
    let t = &w[1..];
    let end = t.find(|c: char| !c.is_ascii_digit()).unwrap_or(t.len());
    let k: i64 = t[..end].parse().unwrap_or(0);
    let idx = nb as i64 - k + 1;
    if idx < 1 || idx as usize > shapes.len() {
        return Err(Error::Format("shape index"));
    }
    let mut s = shapes[idx as usize - 1].clone();
    match bytes[0] {
        b'+' => s.set_orientation(Orientation::Forward),
        b'-' => s.set_orientation(Orientation::Reversed),
        b'i' => s.set_orientation(Orientation::Internal),
        b'e' => s.set_orientation(Orientation::External),
        _ => {}
    }
    let l = i.int();
    s.set_location(sets.loc(l));
    Ok(Some(s))
}

const VERSIONS: [&str; 3] = [
    "CASCADE Topology V1, (c) Matra-Datavision",
    "CASCADE Topology V2, (c) Matra-Datavision",
    "CASCADE Topology V3, (c) Open Cascade",
];

/// The result of reading a `.brep` text: the shape and the TShapes in file order (TopTools_ShapeSet's table).
pub struct ReadResult {
    pub shape: Shape,
    pub shapes: Vec<Shape>,
    /// TopTools_LocationSet's table (Location(I) is `locations[I - 1]`).
    pub locations: Vec<Location>,
}

/// BRepTools::Read(Sh, IS, B) on the text of a `.brep` file.
pub fn read(text: &str) -> Result<ReadResult> {
    let mut i = In { s: text.as_bytes(), pos: 0, fail: false };
    // The version line.
    let format = loop {
        if i.pos >= i.s.len() {
            return Err(Error::Format("File was not written with this version of the topology"));
        }
        let line = i.getline().trim_end_matches(['\r', '\n']);
        if let Some(k) = VERSIONS.iter().position(|v| *v == line) {
            break k as i32 + 1;
        }
    };
    let locations = read_locations(&mut i)?;
    let curves2d = read_table(&mut i, "Curve2ds", read_curve2d)?;
    let curves = read_table(&mut i, "Curves", read_curve)?;
    for (title, what) in [("Polygon3D", "polygons are not supported"), ("PolygonOnTriangulations", "polygons are not supported")] {
        let w = i.word();
        if !w.contains(title) {
            return Err(Error::Format(title));
        }
        if i.int() != 0 {
            return Err(Error::Format(what));
        }
    }
    let surfaces = read_table(&mut i, "Surfaces", read_surface)?;
    if !i.word().contains("Triangulations") || i.int() != 0 {
        return Err(Error::Format("triangulations are not supported"));
    }
    let sets = Sets { locations, curves2d, curves, surfaces };
    if i.word() != "TShapes" {
        return Err(Error::Format("Not a TShape table"));
    }
    let nb = i.int();
    let b = Builder;
    let mut shapes: Vec<Shape> = Vec::with_capacity(nb.max(0) as usize);
    for _ in 0..nb {
        let t = read_shape_enum(&mut i);
        let s = read_shape_geometry(&b, t, &mut i, &sets, format)?;
        if i.fail {
            return Err(Error::Format("BRepTools_ShapeSet::ReadGeometry"));
        }
        let flags = i.word().as_bytes().to_vec();
        // Read(SS, IS, nbShapes): references count from the end of the full table.
        while let Some(ss) = read_ref(&mut i, &shapes, nb as usize, &sets)? {
            b.add(&s, &ss)?;
        }
        let bit = |k: usize| flags.get(k) == Some(&b'1');
        s.set_free(bit(0));
        s.set_modified(bit(1));
        s.set_checked(format >= 2 && bit(2));
        s.set_orientable(bit(3));
        s.set_closed(bit(4));
        s.set_infinite(bit(5));
        s.set_convex(bit(6));
        shapes.push(s);
    }
    let shape = read_ref(&mut i, &shapes, shapes.len(), &sets)?.unwrap_or_default();
    Ok(ReadResult { shape, shapes, locations: sets.locations })
}

