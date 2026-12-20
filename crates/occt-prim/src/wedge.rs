//! BRepPrim_GWedge and BRepPrim_Wedge (TKPrim/BRepPrim/BRepPrim_GWedge.cxx, BRepPrim_Wedge.cxx,
//! BRepPrim_Direction.hxx): the box and its generalisation, the wedge (a box whose YMax face is the rectangle
//! [X2Min, X2Max] x [Z2Min, Z2Max], possibly an edge or a point).
//!
//! Sub-shapes are built lazily and cached, exactly as in OCCT, so the creation order (and the sharing it decides when
//! the top face degenerates) is the same. Arrays keep OCCT's indices: faces/wires by direction (XMin..ZMax = 0..5),
//! edges by the `tab` table, vertices by the `val` sums.

use crate::builder::PrimBuilder;
use crate::error::{Error, Result};
use occt_gp::{elclib, elslib, precision, Ax1, Ax2, Dir, Dir2d, Lin, Lin2d, Pln, Pnt, Pnt2d, Vec3};
use occt_topo::brep::tool;
use occt_topo::{Edge, Face, Shell, Vertex, Wire};

/// BRepPrim_Direction
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    XMin = 0,
    XMax = 1,
    YMin = 2,
    YMax = 3,
    ZMin = 4,
    ZMax = 5,
}
use Direction::*;

const NBFACES: usize = 6;
const NBWIRES: usize = 6;
const NBEDGES: usize = 12;
const NBVERTICES: usize = 8;

const VAL: [i32; 6] = [0, 4, 0, 2, 0, 1];
const TAB: [[i32; 6]; 6] = [
    [-1, -1, 0, 1, 8, 9],
    [-1, -1, 2, 3, 10, 11],
    [0, 2, -1, -1, 4, 5],
    [1, 3, -1, -1, 6, 7],
    [8, 10, 4, 6, -1, -1],
    [9, 11, 5, 7, -1, -1],
];

#[inline]
fn num_dir1(d: Direction) -> usize {
    d as usize
}
fn num_dir2(d1: Direction, d2: Direction) -> Result<usize> {
    let (i1, i2) = (num_dir1(d1), num_dir1(d2));
    if i1 / 2 == i2 / 2 {
        return Err(Error::Domain("BRepPrim_Wedge: parallel directions"));
    }
    Ok(TAB[i1][i2] as usize)
}
fn num_dir3(d1: Direction, d2: Direction, d3: Direction) -> Result<usize> {
    let (i1, i2, i3) = (num_dir1(d1), num_dir1(d2), num_dir1(d3));
    if i1 / 2 == i2 / 2 || i2 / 2 == i3 / 2 || i3 / 2 == i1 / 2 {
        return Err(Error::Domain("BRepPrim_Wedge: parallel directions"));
    }
    Ok((VAL[i1] + VAL[i2] + VAL[i3]) as usize)
}

/// The four directions bounding the face `i / 2` in OCCT's wire order (dd1..dd4), as in Face and Wire.
fn face_dirs(i: usize) -> [Direction; 4] {
    match i / 2 {
        0 => [ZMin, YMax, ZMax, YMin],
        1 => [XMin, ZMax, XMax, ZMin],
        _ => [YMin, XMax, YMax, XMin],
    }
}

/// BRepPrim_GWedge (with the BRepPrim_Builder of BRepPrim_Wedge).
#[derive(Clone, Debug)]
pub struct Wedge {
    builder: PrimBuilder,
    axes: Ax2,
    x_min: f64,
    x_max: f64,
    y_min: f64,
    y_max: f64,
    z_min: f64,
    z_max: f64,
    z2_min: f64,
    z2_max: f64,
    x2_min: f64,
    x2_max: f64,
    shell: Shell,
    shell_built: bool,
    vertices: [Vertex; NBVERTICES],
    vertices_built: [bool; NBVERTICES],
    edges: [Edge; NBEDGES],
    edges_built: [bool; NBEDGES],
    wires: [Wire; NBWIRES],
    wires_built: [bool; NBWIRES],
    faces: [Face; NBFACES],
    faces_built: [bool; NBFACES],
    infinite: [bool; NBFACES],
}

impl Wedge {
    /// BRepPrim_Wedge(Axes, dx, dy, dz): a box.
    pub fn new_box(axes: Ax2, dx: f64, dy: f64, dz: f64) -> Wedge {
        Self::new_general(axes, 0., 0., 0., 0., 0., dx, dy, dz, dz, dx)
    }
    /// BRepPrim_Wedge(Axes, dx, dy, dz, ltx): the YMax face spans [0, ltx] in X.
    pub fn new_ltx(axes: Ax2, dx: f64, dy: f64, dz: f64, ltx: f64) -> Wedge {
        Self::new_general(axes, 0., 0., 0., 0., 0., dx, dy, dz, dz, ltx)
    }
    /// BRepPrim_Wedge(Axes, xmin, ymin, zmin, z2min, x2min, xmax, ymax, zmax, z2max, x2max)
    #[allow(clippy::too_many_arguments)]
    pub fn new_general(
        axes: Ax2,
        xmin: f64,
        ymin: f64,
        zmin: f64,
        z2min: f64,
        x2min: f64,
        xmax: f64,
        ymax: f64,
        zmax: f64,
        z2max: f64,
        x2max: f64,
    ) -> Wedge {
        Wedge {
            builder: PrimBuilder::default(),
            axes,
            x_min: xmin,
            x_max: xmax,
            y_min: ymin,
            y_max: ymax,
            z_min: zmin,
            z_max: zmax,
            z2_min: z2min,
            z2_max: z2max,
            x2_min: x2min,
            x2_max: x2max,
            shell: Shell::default(),
            shell_built: false,
            vertices: Default::default(),
            vertices_built: [false; NBVERTICES],
            edges: Default::default(),
            edges_built: [false; NBEDGES],
            wires: Default::default(),
            wires_built: [false; NBWIRES],
            faces: Default::default(),
            faces_built: [false; NBFACES],
            infinite: [false; NBFACES],
        }
    }

    pub fn axes(&self) -> &Ax2 {
        &self.axes
    }
    /// (XMin, YMin, ZMin, Z2Min, X2Min, XMax, YMax, ZMax, Z2Max, X2Max)
    pub fn bounds(&self) -> [f64; 10] {
        [
            self.x_min, self.y_min, self.z_min, self.z2_min, self.x2_min, self.x_max, self.y_max, self.z_max,
            self.z2_max, self.x2_max,
        ]
    }

    fn check(&self) -> Result<()> {
        if self.vertices_built.iter().chain(&self.edges_built).chain(&self.wires_built).chain(&self.faces_built).any(|b| *b)
        {
            return Err(Error::Domain("BRepPrim_Wedge: already built"));
        }
        Ok(())
    }
    /// Open: the face in this direction is removed (infinite in it). Err once anything is built.
    pub fn open(&mut self, d: Direction) -> Result<()> {
        self.check()?;
        self.infinite[num_dir1(d)] = true;
        Ok(())
    }
    /// Close
    pub fn close(&mut self, d: Direction) -> Result<()> {
        self.check()?;
        self.infinite[num_dir1(d)] = false;
        Ok(())
    }
    pub fn is_infinite(&self, d: Direction) -> bool {
        self.infinite[num_dir1(d)]
    }

    /// IsDegeneratedShape
    pub fn is_degenerated_shape(&self) -> bool {
        let c = precision::confusion();
        (self.x_max - self.x_min <= c)
            || (self.y_max - self.y_min <= c)
            || (self.z_max - self.z_min <= c)
            || (self.z2_max - self.z2_min < 0.)
            || (self.x2_max - self.x2_min < 0.)
    }

    /// Shell: the faces in direction order XMin, XMax, YMin, YMax, ZMin, ZMax.
    pub fn shell(&mut self) -> Result<Shell> {
        if self.is_degenerated_shape() {
            return Err(Error::Domain("BRepPrim_GWedge::Shell: degenerated shape"));
        }
        if !self.shell_built {
            self.shell = self.builder.make_shell();
            for d in [XMin, XMax, YMin, YMax, ZMin, ZMax] {
                if self.has_face(d) {
                    let f = self.face(d)?;
                    self.builder.add_shell_face(&self.shell, &f);
                }
            }
            self.shell.set_closed(tool::is_closed(&self.shell));
            self.builder.complete_shell(&self.shell);
            self.shell_built = true;
        }
        Ok(self.shell.clone())
    }

    /// HasFace
    pub fn has_face(&self, d1: Direction) -> bool {
        let mut state = !self.infinite[num_dir1(d1)];
        if d1 == YMax {
            state = state && (self.z2_max != self.z2_min) && (self.x2_max != self.x2_min);
        }
        state
    }

    #[inline]
    fn at(&self, x: f64, y: f64, z: f64) -> Pnt {
        let a = &self.axes;
        let mut p = *a.location();
        p.translate(&(Vec3::from_dir(a.x_direction()) * x));
        p.translate(&(Vec3::from_dir(a.y_direction()) * y));
        p.translate(&(Vec3::from_dir(a.direction()) * z));
        p
    }

    /// Plane(d1)
    pub fn plane(&self, d1: Direction) -> Result<Pln> {
        let i = num_dir1(d1);
        let vx = Vec3::from_dir(self.axes.x_direction());
        let vy = Vec3::from_dir(self.axes.y_direction());
        let vz = Vec3::from_dir(self.axes.direction());
        let mut d = match i / 2 {
            0 => *self.axes.x_direction(),
            1 => *self.axes.y_direction(),
            _ => *self.axes.direction(),
        };
        let (x, y, z);
        match i {
            0 => {
                (x, y, z) = (self.x_min, self.y_min, self.z_min);
                if self.x2_min != self.x_min {
                    d = Dir::from_vec((vx * (self.y_max - self.y_min)) + (vy * (self.x_min - self.x2_min)))?;
                }
            }
            1 => {
                (x, y, z) = (self.x_max, self.y_min, self.z_min);
                if self.x2_max != self.x_max {
                    d = Dir::from_vec((vx * (self.y_max - self.y_min)) + (vy * (self.x_max - self.x2_max)))?;
                }
            }
            2 => (x, y, z) = (self.x_min, self.y_min, self.z_min),
            3 => (x, y, z) = (self.x_min, self.y_max, self.z_min),
            4 => {
                (x, y, z) = (self.x_min, self.y_min, self.z_min);
                if self.z2_min != self.z_min {
                    d = Dir::from_vec((vz * (self.y_max - self.y_min)) + (vy * (self.z_min - self.z2_min)))?;
                }
            }
            _ => {
                (x, y, z) = (self.x_min, self.y_min, self.z_max);
                if self.z2_max != self.z_max {
                    d = Dir::from_vec((vz * (self.y_max - self.y_min)) + (vy * (self.z_max - self.z2_max)))?;
                }
            }
        }
        Ok(Pln::from_pnt_dir(self.at(x, y, z), d))
    }

    /// Face(d1)
    pub fn face(&mut self, d1: Direction) -> Result<Face> {
        let i = num_dir1(d1);
        if !self.faces_built[i] {
            let p = self.plane(d1)?;
            self.faces[i] = self.builder.make_face(&p);
            if self.has_wire(d1) {
                let w = self.wire(d1)?;
                self.builder.add_face_wire(&self.faces[i], &w);
            }
            if i.is_multiple_of(2) {
                self.faces[i].reverse();
            }
            let [dd1, dd2, dd3, dd4] = face_dirs(i);
            let dx = *p.x_axis().direction();
            let dy = *p.y_axis().direction();
            for dd in [dd4, dd3, dd2, dd1] {
                if self.has_edge(d1, dd)? {
                    let l = self.line(d1, dd)?;
                    let (u, v) = elslib::parameters_pln(&p, l.location());
                    let du = l.direction().dot(&dx);
                    let dv = l.direction().dot(&dy);
                    let k = num_dir2(d1, dd)?;
                    self.builder.set_pcurve_lin(
                        &self.edges[k],
                        &self.faces[i],
                        &Lin2d::new(Pnt2d::new(u, v), Dir2d::new(du, dv)?),
                    );
                }
            }
            self.builder.complete_face(&self.faces[i]);
            self.faces_built[i] = true;
        }
        Ok(self.faces[i].clone())
    }

    /// HasWire
    pub fn has_wire(&self, d1: Direction) -> bool {
        let i = num_dir1(d1);
        if self.infinite[i] {
            return false;
        }
        let [dd1, dd2, dd3, dd4] = face_dirs(i);
        // HasEdge cannot fail here: the directions are never parallel to d1.
        let h = |d| self.has_edge(d1, d).unwrap_or(false);
        h(dd1) || h(dd2) || h(dd3) || h(dd4)
    }

    /// Wire(d1): edges dd4 and dd3 reversed, dd2 and dd1 forward.
    pub fn wire(&mut self, d1: Direction) -> Result<Wire> {
        let i = num_dir1(d1);
        if !self.wires_built[i] {
            let [dd1, dd2, dd3, dd4] = face_dirs(i);
            self.wires[i] = self.builder.make_wire();
            for (dd, direct) in [(dd4, false), (dd3, false), (dd2, true), (dd1, true)] {
                if self.has_edge(d1, dd)? {
                    let e = self.edge(d1, dd)?;
                    self.builder.add_wire_edge(&self.wires[i], &e, direct);
                }
            }
            self.builder.complete_wire(&self.wires[i]);
            self.wires_built[i] = true;
        }
        Ok(self.wires[i].clone())
    }

    /// HasEdge
    pub fn has_edge(&self, d1: Direction, d2: Direction) -> Result<bool> {
        let mut state = !(self.infinite[num_dir1(d1)] || self.infinite[num_dir1(d2)]);
        let i = num_dir2(d1, d2)?;
        if i == 6 || i == 7 {
            state = state && (self.x2_max != self.x2_min);
        } else if i == 1 || i == 3 {
            state = state && (self.z2_max != self.z2_min);
        }
        Ok(state)
    }

    /// Line(d1, d2)
    pub fn line(&self, d1: Direction, d2: Direction) -> Result<Lin> {
        if !self.has_edge(d1, d2)? {
            return Err(Error::Domain("BRepPrim_GWedge::Line: no edge"));
        }
        let i = num_dir2(d1, d2)?;
        let vx = Vec3::from_dir(self.axes.x_direction());
        let vy = Vec3::from_dir(self.axes.y_direction());
        let vz = Vec3::from_dir(self.axes.direction());
        let mut d = match i / 4 {
            0 => *self.axes.direction(),
            1 => *self.axes.x_direction(),
            _ => *self.axes.y_direction(),
        };
        let (xmin, xmax, ymin, ymax, zmin, zmax) = (self.x_min, self.x_max, self.y_min, self.y_max, self.z_min, self.z_max);
        let (x2min, x2max, z2min, z2max) = (self.x2_min, self.x2_max, self.z2_min, self.z2_max);
        let slant = |dx: f64, dz: f64| Dir::from_vec(((vx * dx) + (vy * (ymax - ymin))) + (vz * dz));
        let (x, y, z) = match i {
            0 => (xmin, ymin, zmin),
            1 => (x2min, ymax, z2min),
            2 => (xmax, ymin, zmin),
            3 => (x2max, ymax, z2min),
            4 => (xmin, ymin, zmin),
            5 => (xmin, ymin, zmax),
            6 => (x2min, ymax, z2min),
            7 => (x2min, ymax, z2max),
            8 => {
                if xmin != x2min || zmin != z2min {
                    d = slant(x2min - xmin, z2min - zmin)?;
                }
                (xmin, ymin, zmin)
            }
            9 => {
                if xmin != x2min || zmax != z2max {
                    d = slant(x2min - xmin, z2max - zmax)?;
                }
                (xmin, ymin, zmax)
            }
            10 => {
                if xmax != x2max || zmin != z2min {
                    d = slant(x2max - xmax, z2min - zmin)?;
                }
                (xmax, ymin, zmin)
            }
            _ => {
                if xmax != x2max || zmax != z2max {
                    d = slant(x2max - xmax, z2max - zmax)?;
                }
                (xmax, ymin, zmax)
            }
        };
        Ok(Lin::new(Ax1::new(self.at(x, y, z), d)))
    }

    /// Edge(d1, d2)
    pub fn edge(&mut self, d1: Direction, d2: Direction) -> Result<Edge> {
        if !self.has_edge(d1, d2)? {
            return Err(Error::Domain("BRepPrim_GWedge::Edge: no edge"));
        }
        let i = num_dir2(d1, d2)?;
        if !self.edges_built[i] {
            let (dd1, dd2) = match i / 4 {
                0 => (ZMin, ZMax),
                1 => (XMin, XMax),
                _ => (YMin, YMax),
            };
            let l = self.line(d1, d2)?;
            self.edges[i] = self.builder.make_edge_lin(&l);
            if self.has_vertex(d1, d2, dd2) {
                let v = self.vertex(d1, d2, dd2)?;
                let p = elclib::parameter_lin(&l, &self.point(d1, d2, dd2)?);
                self.builder.add_edge_vertex(&self.edges[i], &v, p, false)?;
            }
            if self.has_vertex(d1, d2, dd1) {
                let v = self.vertex(d1, d2, dd1)?;
                let p = elclib::parameter_lin(&l, &self.point(d1, d2, dd1)?);
                self.builder.add_edge_vertex(&self.edges[i], &v, p, true)?;
            }
            if self.z2_max == self.z2_min {
                if i == 6 {
                    self.edges[7] = self.edges[6].clone();
                    self.edges_built[7] = true;
                } else if i == 7 {
                    self.edges[6] = self.edges[7].clone();
                    self.edges_built[6] = true;
                }
            }
            if self.x2_max == self.x2_min {
                if i == 1 {
                    self.edges[3] = self.edges[1].clone();
                    self.edges_built[3] = true;
                } else if i == 3 {
                    self.edges[1] = self.edges[3].clone();
                    self.edges_built[1] = true;
                }
            }
            self.builder.complete_edge(&self.edges[i]);
            self.edges_built[i] = true;
        }
        Ok(self.edges[i].clone())
    }

    /// HasVertex
    pub fn has_vertex(&self, d1: Direction, d2: Direction, d3: Direction) -> bool {
        !(self.infinite[num_dir1(d1)] || self.infinite[num_dir1(d2)] || self.infinite[num_dir1(d3)])
    }

    /// Point(d1, d2, d3)
    pub fn point(&self, d1: Direction, d2: Direction, d3: Direction) -> Result<Pnt> {
        if !self.has_vertex(d1, d2, d3) {
            return Err(Error::Domain("BRepPrim_GWedge::Point: no vertex"));
        }
        let i = num_dir3(d1, d2, d3)?;
        let (x, y, z) = match i {
            0 => (self.x_min, self.y_min, self.z_min),
            1 => (self.x_min, self.y_min, self.z_max),
            2 => (self.x2_min, self.y_max, self.z2_min),
            3 => (self.x2_min, self.y_max, self.z2_max),
            4 => (self.x_max, self.y_min, self.z_min),
            5 => (self.x_max, self.y_min, self.z_max),
            6 => (self.x2_max, self.y_max, self.z2_min),
            _ => (self.x2_max, self.y_max, self.z2_max),
        };
        Ok(self.at(x, y, z))
    }

    /// Vertex(d1, d2, d3). As in OCCT, a degenerate top face shares vertices by copying array slots, which can copy
    /// a not-yet-built (null) vertex; the build order then fills it before it is used.
    pub fn vertex(&mut self, d1: Direction, d2: Direction, d3: Direction) -> Result<Vertex> {
        if !self.has_vertex(d1, d2, d3) {
            return Err(Error::Domain("BRepPrim_GWedge::Vertex: no vertex"));
        }
        let i = num_dir3(d1, d2, d3)?;
        if !self.vertices_built[i] {
            let p = self.point(d1, d2, d3)?;
            self.vertices[i] = self.builder.make_vertex(&p);
            let v = &mut self.vertices;
            let vb = &mut self.vertices_built;
            if self.z2_max == self.z2_min {
                if i == 2 || i == 6 {
                    v[3] = v[2].clone();
                    v[7] = v[6].clone();
                    vb[3] = true;
                    vb[7] = true;
                } else if i == 3 || i == 7 {
                    v[2] = v[3].clone();
                    v[6] = v[7].clone();
                    vb[2] = true;
                    vb[6] = true;
                }
            }
            if self.x2_max == self.x2_min {
                if i == 2 || i == 3 {
                    v[6] = v[2].clone();
                    v[7] = v[3].clone();
                    vb[6] = true;
                    vb[7] = true;
                } else if i == 6 || i == 7 {
                    v[2] = v[6].clone();
                    v[3] = v[7].clone();
                    vb[2] = true;
                    vb[3] = true;
                }
            }
            vb[i] = true;
        }
        Ok(self.vertices[i].clone())
    }
}
