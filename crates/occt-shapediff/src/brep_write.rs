//! `BRepTools::Write(Shape, Stream)`: the `.brep` text format, written byte for byte as OCCT 8.0.2 writes it
//! (format version 3, no triangulations or polygons since the port has none).
//!
//! Port of TopTools_ShapeSet::Add/Write, TopTools_LocationSet::Add/Write (WriteTrsf), BRepTools_ShapeSet::
//! AddGeometry/WriteGeometry, GeomTools_CurveSet/Curve2dSet/SurfaceSet::Write (PrintCurve, PrintCurve2d,
//! PrintSurface, compact form). Numbers are printed like `std::ostream` with precision 17 in the geometry tables
//! and 15 elsewhere (`%.17g` / `%.15g`), so a shape written here and read back by OCCT or by
//! `occt_topo::brep_tools::read` is the same shape OCCT's own writer would give.
//!
//! This belongs in occt-topo (BRepTools); it lives here until that crate takes it (see docs/occt-shapediff.md).

use crate::fmt::{g, setw};
use occt_geom::geom2d::{Curve2d, GeomCurve2d, HCurve2d};
use occt_geom::{Curve, GeomCurve, GeomSurface, HCurve, HSurface, Surface};
use occt_gp::{Dir, Pnt, Trsf};
use occt_topo::brep::{CurveRepresentation, PointRepresentation};
use occt_topo::{Location, Orientation, Shape, ShapeEnum};
use std::collections::HashMap;
use std::fmt::Write as _;
use std::sync::Arc;

/// An indexed map keyed by `Arc` pointer (OCCT's TColStd_IndexedMapOfTransient of geometry handles).
struct PtrMap<T> {
    index: HashMap<usize, usize>,
    items: Vec<Arc<T>>,
}

impl<T> PtrMap<T> {
    fn new() -> Self {
        PtrMap { index: HashMap::new(), items: Vec::new() }
    }
    fn add(&mut self, h: &Arc<T>) -> usize {
        let k = Arc::as_ptr(h) as *const u8 as usize;
        if let Some(&i) = self.index.get(&k) {
            return i;
        }
        self.items.push(h.clone());
        self.index.insert(k, self.items.len());
        self.items.len()
    }
    fn find(&self, h: Option<&Arc<T>>) -> usize {
        h.and_then(|h| self.index.get(&(Arc::as_ptr(h) as *const u8 as usize)).copied()).unwrap_or(0)
    }
}

/// TopTools_LocationSet: an indexed map of locations by equality.
struct LocSet {
    index: HashMap<u64, Vec<usize>>,
    items: Vec<Location>,
}

impl LocSet {
    fn find_index(&self, l: &Location) -> usize {
        self.index.get(&l.hash_code()).and_then(|v| v.iter().copied().find(|&i| self.items[i - 1] == *l)).unwrap_or(0)
    }
    fn map_add(&mut self, l: Location) -> usize {
        let i = self.find_index(&l);
        if i > 0 {
            return i;
        }
        self.items.push(l.clone());
        let n = self.items.len();
        self.index.entry(l.hash_code()).or_default().push(n);
        n
    }
    /// TopTools_LocationSet::Add
    fn add(&mut self, l: &Location) -> usize {
        if l.is_identity() {
            return 0;
        }
        let n = self.find_index(l);
        if n > 0 {
            return n;
        }
        let mut nl = l.clone();
        loop {
            self.map_add(Location::from_datum(nl.first_datum()));
            nl = nl.next_location().clone();
            if nl.is_identity() {
                break;
            }
        }
        self.map_add(l.clone())
    }
    /// TopTools_LocationSet::Index
    fn index_of(&self, l: &Location) -> usize {
        if l.is_identity() {
            0
        } else {
            self.find_index(l)
        }
    }
}

struct ShapeSet {
    shapes: Vec<Shape>,
    shape_index: HashMap<usize, usize>,
    locs: LocSet,
    curves: PtrMap<Curve>,
    curves2d: PtrMap<Curve2d>,
    surfaces: PtrMap<Surface>,
}

impl ShapeSet {
    /// TopTools_ShapeSet::Add
    fn add(&mut self, s: &Shape) -> usize {
        let Some(t) = s.tshape() else { return 0 };
        self.locs.add(s.location());
        let key = Arc::as_ptr(t) as usize;
        if let Some(&i) = self.shape_index.get(&key) {
            return i;
        }
        let s2 = s.located(Location::default());
        self.add_geometry(&s2);
        for c in t.children().iter() {
            self.add(c);
        }
        self.shapes.push(s2);
        let i = self.shapes.len();
        self.shape_index.insert(key, i);
        i
    }

    /// BRepTools_ShapeSet::AddGeometry
    fn add_geometry(&mut self, s: &Shape) {
        let t = s.tshape().unwrap();
        match s.shape_type() {
            ShapeEnum::Vertex => {
                let tv = t.vertex_data().unwrap();
                for pr in &tv.points {
                    match pr {
                        PointRepresentation::OnCurve { curve, location, .. } => {
                            if let Some(c) = curve {
                                self.curves.add(c);
                            }
                            self.locs.add(location);
                        }
                        PointRepresentation::OnCurveOnSurface { pcurve, surface, location, .. } => {
                            if let Some(c) = pcurve {
                                self.curves2d.add(c);
                            }
                            if let Some(c) = surface {
                                self.surfaces.add(c);
                            }
                            self.locs.add(location);
                        }
                        PointRepresentation::OnSurface { surface, location, .. } => {
                            if let Some(c) = surface {
                                self.surfaces.add(c);
                            }
                            self.locs.add(location);
                        }
                    }
                }
            }
            ShapeEnum::Edge => {
                let te = t.edge_data().unwrap();
                for cr in &te.curves {
                    match cr {
                        CurveRepresentation::Curve3D { g, curve } => {
                            if let Some(c) = curve {
                                self.curves.add(c);
                                self.locs.add(&g.location);
                            }
                        }
                        CurveRepresentation::CurveOnSurface { g, pcurve, surface, .. } => {
                            if let Some(c) = surface {
                                self.surfaces.add(c);
                            }
                            self.curves2d.add(pcurve);
                            self.locs.add(&g.location);
                        }
                        CurveRepresentation::CurveOnClosedSurface { g, pcurve, pcurve2, surface, .. } => {
                            if let Some(c) = surface {
                                self.surfaces.add(c);
                            }
                            self.curves2d.add(pcurve);
                            self.locs.add(&g.location);
                            self.curves2d.add(pcurve2);
                        }
                        CurveRepresentation::CurveOn2Surfaces { location, surface, surface2, location2, .. } => {
                            if let Some(c) = surface {
                                self.surfaces.add(c);
                            }
                            self.locs.add(location);
                            if let Some(c) = surface2 {
                                self.surfaces.add(c);
                            }
                            self.locs.add(location2);
                        }
                    }
                }
            }
            ShapeEnum::Face => {
                let tf = t.face_data().unwrap();
                if let Some(sf) = &tf.surface {
                    self.surfaces.add(sf);
                }
                self.locs.add(&tf.location);
            }
            _ => {}
        }
    }
}

/// `BRepTools::Write(S, stream)` (format version 3): the text OCCT writes for `s`, byte for byte.
///
/// OCCT prints the topology's numbers (vertex points, edge ranges, tolerances, locations) to 15
/// significant figures, so the text does not carry them exactly: 2π reads back 4 ulps long. For
/// a copy that reads back bit for bit, use [`write_exact`].
pub fn write(s: &Shape) -> String {
    write_with(s, 15)
}

/// The same `.brep` text as [`write`], with every number printed to 17 significant figures
/// (`%.17g`, which a correctly rounding reader such as `occt_topo::brep_tools::read` or OCCT's
/// own reads back to the same double), and vertex tolerances as they are (OCCT writes one
/// below `Precision::Confusion` as that). A departure from OCCT's writer, which rounds the
/// topology's numbers to 15 figures: a shape written here reads back bit for bit, so a dump of a
/// failing case fails the same way.
pub fn write_exact(s: &Shape) -> String {
    write_with(s, 17)
}

/// The text, with the topology's numbers printed to `prec` significant figures (the geometry's
/// are always 17, as OCCT prints them).
fn write_with(s: &Shape, prec: usize) -> String {
    let mut set = ShapeSet {
        shapes: Vec::new(),
        shape_index: HashMap::new(),
        locs: LocSet { index: HashMap::new(), items: Vec::new() },
        curves: PtrMap::new(),
        curves2d: PtrMap::new(),
        surfaces: PtrMap::new(),
    };
    set.add(s);
    let mut o = String::with_capacity(4096);
    o.push_str("\nCASCADE Topology V3, (c) Open Cascade\n");
    write_locations(&set.locs, prec, &mut o);
    let _ = writeln!(o, "Curve2ds {}", set.curves2d.items.len());
    for c in &set.curves2d.items {
        print_curve2d(c, &mut o);
    }
    let _ = writeln!(o, "Curves {}", set.curves.items.len());
    for c in &set.curves.items {
        print_curve(c, &mut o);
    }
    o.push_str("Polygon3D 0\nPolygonOnTriangulations 0\n");
    let _ = writeln!(o, "Surfaces {}", set.surfaces.items.len());
    for c in &set.surfaces.items {
        print_surface(c, &mut o);
    }
    o.push_str("Triangulations 0\n");
    let n = set.shapes.len();
    let _ = write!(o, "\nTShapes {n}\n");
    for sh in &set.shapes {
        o.push_str(match sh.shape_type() {
            ShapeEnum::Vertex => "Ve",
            ShapeEnum::Edge => "Ed",
            ShapeEnum::Wire => "Wi",
            ShapeEnum::Face => "Fa",
            ShapeEnum::Shell => "Sh",
            ShapeEnum::Solid => "So",
            ShapeEnum::CompSolid => "CS",
            ShapeEnum::Compound => "Co",
            ShapeEnum::Shape => "Sp",
        });
        o.push('\n');
        write_shape_geometry(&set, sh, prec, &mut o);
        o.push('\n');
        for f in [sh.free(), sh.modified(), sh.checked(), sh.orientable(), sh.closed(), sh.infinite(), sh.convex()] {
            o.push(if f { '1' } else { '0' });
        }
        o.push('\n');
        let mut l = 0;
        for c in sh.tshape().unwrap().children().iter() {
            write_ref(&set, c, &mut o);
            l += 1;
            if l == 10 {
                o.push('\n');
                l = 0;
            }
        }
        o.push_str("*\n");
    }
    o.push('\n');
    if s.is_null() {
        o.push('*');
    } else {
        write_ref(&set, s, &mut o);
    }
    o
}

/// TopTools_ShapeSet::Write(S, OS)
fn write_ref(set: &ShapeSet, s: &Shape, o: &mut String) {
    o.push(match s.orientation() {
        Orientation::Forward => '+',
        Orientation::Reversed => '-',
        Orientation::Internal => 'i',
        Orientation::External => 'e',
    });
    let key = Arc::as_ptr(s.tshape().unwrap()) as usize;
    let i = set.shape_index[&key];
    let _ = write!(o, "{} {} ", set.shapes.len() - i + 1, set.locs.index_of(s.location()));
}

fn write_locations(locs: &LocSet, prec: usize, o: &mut String) {
    let _ = writeln!(o, "Locations {}", locs.items.len());
    for l in &locs.items {
        let l2 = l.next_location();
        let p = l.first_power();
        if l2.is_identity() && p == 1 {
            o.push_str("1\n");
            write_trsf(l.transformation(), prec, o);
        } else {
            let l1 = Location::from_datum(l.first_datum());
            let _ = write!(o, "2  {} {}", locs.find_index(&l1), p);
            let mut l2 = l2.clone();
            while !l2.is_identity() {
                let l1 = Location::from_datum(l2.first_datum());
                let p = l2.first_power();
                l2 = l2.next_location().clone();
                let _ = write!(o, " {} {}", locs.find_index(&l1), p);
            }
            o.push_str(" 0\n");
        }
    }
}

/// WriteTrsf, compact.
fn write_trsf(t: &Trsf, prec: usize, o: &mut String) {
    let v = t.translation_part();
    let m = t.vectorial_part();
    let vc = [v.x(), v.y(), v.z()];
    for (r, &vr) in vc.iter().enumerate() {
        for c in 1..=3 {
            o.push_str(&setw(&g(m.value(r as i32 + 1, c).unwrap(), prec), 15));
            o.push(' ');
        }
        o.push_str(&setw(&g(vr, prec), 15));
        o.push_str(" \n");
    }
}

fn reg(c: occt_geom::Shape) -> &'static str {
    use occt_geom::Shape as S;
    match c {
        S::C0 => "C0",
        S::G1 => "G1",
        S::C1 => "C1",
        S::G2 => "G2",
        S::C2 => "C2",
        S::C3 => "C3",
        S::CN => "CN",
    }
}

/// BRepTools_ShapeSet::WriteGeometry(S, OS), version 3.
fn write_shape_geometry(set: &ShapeSet, s: &Shape, prec: usize, o: &mut String) {
    let t = s.tshape().unwrap();
    let r = |x: f64| g(x, prec);
    match s.shape_type() {
        ShapeEnum::Vertex => {
            let tv = t.vertex_data().unwrap();
            let tol = if tv.tolerance > occt_gp::precision::confusion() || prec > 15 {
                tv.tolerance
            } else {
                occt_gp::precision::confusion()
            };
            let _ = writeln!(o, "{}", r(tol));
            let _ = writeln!(o, "{} {} {}", r(tv.pnt.x()), r(tv.pnt.y()), r(tv.pnt.z()));
            for pr in &tv.points {
                o.push_str(&r(pr.parameter()));
                let loc = match pr {
                    PointRepresentation::OnCurve { curve, location, .. } => {
                        let _ = write!(o, " 1 {}", set.curves.find(curve.as_ref()));
                        location
                    }
                    PointRepresentation::OnCurveOnSurface { pcurve, surface, location, .. } => {
                        let _ = write!(o, " 2 {}", set.curves2d.find(pcurve.as_ref()));
                        let _ = write!(o, " {}", set.surfaces.find(surface.as_ref()));
                        location
                    }
                    PointRepresentation::OnSurface { parameter2, surface, location, .. } => {
                        let _ = write!(o, " 3 {} ", r(*parameter2));
                        let _ = write!(o, "{}", set.surfaces.find(surface.as_ref()));
                        location
                    }
                };
                let _ = writeln!(o, " {}", set.locs.index_of(loc));
            }
            o.push_str("0 0\n");
        }
        ShapeEnum::Edge => {
            let te = t.edge_data().unwrap();
            let e = occt_topo::Edge::from_shape_unchecked(s.clone());
            let b = |x: bool| if x { 1 } else { 0 };
            let _ = writeln!(
                o,
                " {} {} {} {}",
                r(te.tolerance),
                b(occt_topo::brep::tool::same_parameter(&e)),
                b(occt_topo::brep::tool::same_range(&e)),
                b(occt_topo::brep::tool::degenerated(&e))
            );
            for cr in &te.curves {
                match cr {
                    CurveRepresentation::Curve3D { g: gc, curve } => {
                        if let Some(c) = curve {
                            let _ = writeln!(
                                o,
                                "1  {} {} {} {}",
                                set.curves.find(Some(c)),
                                set.locs.index_of(&gc.location),
                                r(gc.first),
                                r(gc.last)
                            );
                        }
                    }
                    CurveRepresentation::CurveOnSurface { g: gc, pcurve, surface, .. } => {
                        let _ = writeln!(
                            o,
                            "2  {} {} {} {} {}",
                            set.curves2d.find(Some(pcurve)),
                            set.surfaces.find(surface.as_ref()),
                            set.locs.index_of(&gc.location),
                            r(gc.first),
                            r(gc.last)
                        );
                    }
                    CurveRepresentation::CurveOnClosedSurface { g: gc, pcurve, pcurve2, surface, continuity, .. } => {
                        let _ = writeln!(
                            o,
                            "3  {} {}{} {} {} {} {}",
                            set.curves2d.find(Some(pcurve)),
                            set.curves2d.find(Some(pcurve2)),
                            reg(*continuity),
                            set.surfaces.find(surface.as_ref()),
                            set.locs.index_of(&gc.location),
                            r(gc.first),
                            r(gc.last)
                        );
                    }
                    CurveRepresentation::CurveOn2Surfaces { location, surface, surface2, location2, continuity } => {
                        let _ = writeln!(
                            o,
                            "4 {} {} {} {} {}",
                            reg(*continuity),
                            set.surfaces.find(surface.as_ref()),
                            set.locs.index_of(location),
                            set.surfaces.find(surface2.as_ref()),
                            set.locs.index_of(location2)
                        );
                    }
                }
            }
            o.push_str("0\n");
        }
        ShapeEnum::Face => {
            let tf = t.face_data().unwrap();
            if tf.surface.is_some() {
                let _ = writeln!(
                    o,
                    "{}  {} {} {}",
                    if tf.natural_restriction { 1 } else { 0 },
                    r(tf.tolerance),
                    set.surfaces.find(tf.surface.as_ref()),
                    set.locs.index_of(&tf.location)
                );
            } else {
                let _ = writeln!(o, "0  {} 0 0", r(tf.tolerance));
            }
        }
        _ => {}
    }
}

// ---- GeomTools, compact form, precision 17

fn r17(x: f64) -> String {
    g(x, 17)
}

fn pnt(p: &Pnt, o: &mut String) {
    let _ = write!(o, "{} {} {} ", r17(p.x()), r17(p.y()), r17(p.z()));
}

fn dir(d: &Dir, o: &mut String) {
    let _ = write!(o, "{} {} {} ", r17(d.x()), r17(d.y()), r17(d.z()));
}

fn ax2_dirs(a: &occt_gp::Ax2, o: &mut String) {
    pnt(a.location(), o);
    dir(a.direction(), o);
    dir(a.x_direction(), o);
    dir(a.y_direction(), o);
}

fn ax3_dirs(a: &occt_gp::Ax3, o: &mut String) {
    pnt(a.location(), o);
    dir(a.direction(), o);
    dir(a.x_direction(), o);
    dir(a.y_direction(), o);
}

/// GeomTools_CurveSet::PrintCurve(C, OS, compact = true)
fn print_curve(c: &HCurve, o: &mut String) {
    match &**c {
        Curve::Line(l) => {
            o.push_str("1 ");
            pnt(l.position().location(), o);
            dir(l.position().direction(), o);
            o.push('\n');
        }
        Curve::Circle(x) => {
            o.push_str("2 ");
            ax2_dirs(x.position(), o);
            let _ = writeln!(o, "{}", r17(x.radius()));
        }
        Curve::Ellipse(x) => {
            o.push_str("3 ");
            ax2_dirs(x.position(), o);
            let _ = writeln!(o, "{} {}", r17(x.major_radius()), r17(x.minor_radius()));
        }
        Curve::Parabola(x) => {
            o.push_str("4 ");
            ax2_dirs(x.position(), o);
            let _ = writeln!(o, "{}", r17(x.focal()));
        }
        Curve::Hyperbola(x) => {
            o.push_str("5 ");
            ax2_dirs(x.position(), o);
            let _ = writeln!(o, "{} {}", r17(x.major_radius()), r17(x.minor_radius()));
        }
        Curve::Bezier(b) => {
            let rat = b.is_rational();
            let _ = write!(o, "6 {} {} ", rat as i32, b.degree());
            for i in 1..=b.degree() + 1 {
                pnt(&b.pole(i).unwrap(), o);
                if rat {
                    let _ = write!(o, " {}", r17(b.weight(i).unwrap()));
                }
                o.push(' ');
            }
            o.push('\n');
        }
        Curve::BSpline(b) => {
            let rat = b.is_rational();
            let _ = write!(o, "7 {} {}  {} {} {} ", rat as i32, b.is_periodic() as i32, b.degree(), b.nb_poles(), b.nb_knots());
            for i in 1..=b.nb_poles() {
                o.push(' ');
                pnt(&b.pole(i).unwrap(), o);
                if rat {
                    let _ = write!(o, " {}", r17(b.weight(i).unwrap()));
                }
            }
            o.push('\n');
            for i in 1..=b.nb_knots() {
                let _ = write!(o, " {} {}", r17(b.knot(i).unwrap()), b.multiplicity(i).unwrap());
            }
            o.push('\n');
        }
        Curve::Trimmed(t) => {
            let _ = writeln!(o, "8 {} {}", r17(t.first_parameter()), r17(t.last_parameter()));
            print_curve(t.basis_curve(), o);
        }
        Curve::Offset(x) => {
            let _ = writeln!(o, "9 {}", r17(x.offset()));
            dir(x.direction(), o);
            o.push('\n');
            print_curve(x.basis_curve(), o);
        }
    }
}

fn pnt2d(x: f64, y: f64, o: &mut String) {
    let _ = write!(o, "{} {} ", r17(x), r17(y));
}

fn ax22d_dirs(a: &occt_gp::Ax22d, o: &mut String) {
    pnt2d(a.location().x(), a.location().y(), o);
    pnt2d(a.x_direction().x(), a.x_direction().y(), o);
    pnt2d(a.y_direction().x(), a.y_direction().y(), o);
}

/// GeomTools_Curve2dSet::PrintCurve2d(C, OS, compact = true)
fn print_curve2d(c: &HCurve2d, o: &mut String) {
    match &**c {
        Curve2d::Line(l) => {
            o.push_str("1 ");
            pnt2d(l.location().x(), l.location().y(), o);
            pnt2d(l.direction().x(), l.direction().y(), o);
            o.push('\n');
        }
        Curve2d::Circle(x) => {
            o.push_str("2 ");
            ax22d_dirs(x.position(), o);
            let _ = writeln!(o, "{}", r17(x.radius()));
        }
        Curve2d::Ellipse(x) => {
            o.push_str("3 ");
            ax22d_dirs(x.position(), o);
            let _ = writeln!(o, "{} {}", r17(x.major_radius()), r17(x.minor_radius()));
        }
        Curve2d::Parabola(x) => {
            o.push_str("4 ");
            ax22d_dirs(x.position(), o);
            let _ = writeln!(o, "{}", r17(x.focal()));
        }
        Curve2d::Hyperbola(x) => {
            o.push_str("5 ");
            ax22d_dirs(x.position(), o);
            let _ = writeln!(o, "{} {}", r17(x.major_radius()), r17(x.minor_radius()));
        }
        Curve2d::Bezier(b) => {
            let rat = b.is_rational();
            let _ = write!(o, "6 {} {} ", rat as i32, b.degree());
            for i in 1..=b.degree() + 1 {
                let p = b.pole(i).unwrap();
                pnt2d(p.x(), p.y(), o);
                if rat {
                    let _ = write!(o, " {}", r17(b.weight(i).unwrap()));
                }
                o.push(' ');
            }
            o.push('\n');
        }
        Curve2d::BSpline(b) => {
            let rat = b.is_rational();
            let _ = write!(o, "7 {} {}  {} {} {} ", rat as i32, b.is_periodic() as i32, b.degree(), b.nb_poles(), b.nb_knots());
            for i in 1..=b.nb_poles() {
                o.push(' ');
                let p = b.pole(i).unwrap();
                pnt2d(p.x(), p.y(), o);
                if rat {
                    let _ = write!(o, " {}", r17(b.weight(i).unwrap()));
                }
            }
            o.push('\n');
            for i in 1..=b.nb_knots() {
                let _ = write!(o, " {} {}", r17(b.knot(i).unwrap()), b.multiplicity(i).unwrap());
            }
            o.push('\n');
        }
        Curve2d::Trimmed(t) => {
            let _ = writeln!(o, "8 {} {}", r17(t.first_parameter()), r17(t.last_parameter()));
            print_curve2d(t.basis_curve(), o);
        }
        Curve2d::Offset(x) => {
            let _ = writeln!(o, "9 {}", r17(x.offset()));
            print_curve2d(x.basis_curve(), o);
        }
    }
}

/// GeomTools_SurfaceSet::PrintSurface(S, OS, compact = true)
fn print_surface(s: &HSurface, o: &mut String) {
    match &**s {
        Surface::Plane(x) => {
            o.push_str("1 ");
            ax3_dirs(x.position(), o);
            o.push('\n');
        }
        Surface::Cylinder(x) => {
            o.push_str("2 ");
            ax3_dirs(x.position(), o);
            let _ = writeln!(o, "{}", r17(x.radius()));
        }
        Surface::Cone(x) => {
            o.push_str("3 ");
            ax3_dirs(x.position(), o);
            let _ = writeln!(o, "{}", r17(x.ref_radius()));
            let _ = writeln!(o, "{}", r17(x.semi_angle()));
        }
        Surface::Sphere(x) => {
            o.push_str("4 ");
            ax3_dirs(x.position(), o);
            let _ = writeln!(o, "{}", r17(x.radius()));
        }
        Surface::Torus(x) => {
            o.push_str("5 ");
            ax3_dirs(x.position(), o);
            let _ = writeln!(o, "{} {}", r17(x.major_radius()), r17(x.minor_radius()));
        }
        Surface::LinearExtrusion(x) => {
            o.push_str("6 ");
            dir(x.direction(), o);
            o.push('\n');
            print_curve(x.basis_curve(), o);
        }
        Surface::Revolution(x) => {
            o.push_str("7 ");
            pnt(x.location(), o);
            dir(x.direction(), o);
            o.push('\n');
            print_curve(x.basis_curve(), o);
        }
        Surface::Bezier(b) => {
            let (ur, vr) = (b.is_u_rational(), b.is_v_rational());
            let _ = write!(o, "8 {} {} {} {} ", ur as i32, vr as i32, b.u_degree(), b.v_degree());
            for i in 1..=b.u_degree() + 1 {
                for j in 1..=b.v_degree() + 1 {
                    pnt(&b.pole(i, j).unwrap(), o);
                    if ur || vr {
                        let _ = write!(o, " {}", r17(b.weight(i, j).unwrap()));
                    }
                    o.push(' ');
                }
                o.push('\n');
            }
            o.push('\n');
        }
        Surface::BSpline(b) => {
            let (ur, vr) = (b.is_u_rational(), b.is_v_rational());
            let _ = write!(
                o,
                "9 {} {} {} {} {} {} {} {} {} {} ",
                ur as i32,
                vr as i32,
                b.is_u_periodic() as i32,
                b.is_v_periodic() as i32,
                b.u_degree(),
                b.v_degree(),
                b.nb_u_poles(),
                b.nb_v_poles(),
                b.nb_u_knots(),
                b.nb_v_knots()
            );
            for i in 1..=b.nb_u_poles() {
                for j in 1..=b.nb_v_poles() {
                    pnt(&b.pole(i, j).unwrap(), o);
                    if ur || vr {
                        let _ = write!(o, " {}", r17(b.weight(i, j).unwrap()));
                    }
                    o.push(' ');
                }
                o.push('\n');
            }
            o.push('\n');
            for i in 1..=b.nb_u_knots() {
                let _ = writeln!(o, "{} {}", r17(b.u_knot(i).unwrap()), b.u_multiplicity(i).unwrap());
            }
            o.push('\n');
            for i in 1..=b.nb_v_knots() {
                let _ = writeln!(o, "{} {}", r17(b.v_knot(i).unwrap()), b.v_multiplicity(i).unwrap());
            }
            o.push('\n');
        }
        Surface::RectangularTrimmed(t) => {
            let (u1, u2, v1, v2) = t.bounds();
            let _ = writeln!(o, "10 {} {} {} {}", r17(u1), r17(u2), r17(v1), r17(v2));
            print_surface(t.basis_surface(), o);
        }
        Surface::Offset(x) => {
            let _ = writeln!(o, "11 {}", r17(x.offset()));
            print_surface(x.basis_surface(), o);
        }
    }
}
