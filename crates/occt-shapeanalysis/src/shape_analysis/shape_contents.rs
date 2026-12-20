//! Port of `ShapeAnalysis_ShapeContents.{hxx,cxx}`.

use occt_geom::geom2d::Curve2d;
use occt_geom::{Curve, GeomCurve, GeomSurface, Surface};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Location, MapOfShape, Shape, ShapeEnum};

/// `ShapeAnalysis_ShapeContents`: counts topological and geometric entities in a shape.
#[derive(Clone, Debug, Default)]
pub struct ShapeContents {
    pub nb_solids: i32,
    pub nb_shells: i32,
    pub nb_faces: i32,
    pub nb_wires: i32,
    pub nb_edges: i32,
    pub nb_vertices: i32,
    pub nb_solids_with_voids: i32,
    pub nb_big_splines: i32,
    pub nb_c0_surfaces: i32,
    pub nb_c0_curves: i32,
    pub nb_offset_surf: i32,
    pub nb_indirect_surf: i32,
    pub nb_offset_curves: i32,
    pub nb_trimmed_curve_2d: i32,
    pub nb_trimmed_curve_3d: i32,
    pub nb_bspline_surf: i32,
    pub nb_bezier_surf: i32,
    pub nb_trim_surf: i32,
    pub nb_wire_with_seam: i32,
    pub nb_wire_with_sev_seams: i32,
    pub nb_face_with_sev_wires: i32,
    pub nb_no_pcurve: i32,
    pub nb_free_faces: i32,
    pub nb_free_wires: i32,
    pub nb_free_edges: i32,

    pub nb_shared_solids: i32,
    pub nb_shared_shells: i32,
    pub nb_shared_faces: i32,
    pub nb_shared_wires: i32,
    pub nb_shared_free_wires: i32,
    pub nb_shared_free_edges: i32,
    pub nb_shared_edges: i32,
    pub nb_shared_vertices: i32,

    pub modify_big_spline_mode: bool,
    pub modify_indirect_mode: bool,
    pub modify_offset_surface_mode: bool,
    pub modify_trimmed3d_mode: bool,
    pub modify_offset_curve_mode: bool,
    pub modify_trimmed2d_mode: bool,

    pub big_spline_sec: Vec<Shape>,
    pub indirect_sec: Vec<Shape>,
    pub offset_surface_sec: Vec<Shape>,
    pub trimmed3d_sec: Vec<Shape>,
    pub offset_curve_sec: Vec<Shape>,
    pub trimmed2d_sec: Vec<Shape>,
}

fn is_elementary_indirect(surf: &Surface) -> Option<bool> {
    let direct = match surf {
        Surface::Plane(s) => s.position().direct(),
        Surface::Cylinder(s) => s.position().direct(),
        Surface::Cone(s) => s.position().direct(),
        Surface::Sphere(s) => s.position().direct(),
        Surface::Torus(s) => s.position().direct(),
        _ => return None,
    };
    Some(!direct)
}

impl ShapeContents {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.nb_solids = 0;
        self.nb_shells = 0;
        self.nb_faces = 0;
        self.nb_wires = 0;
        self.nb_edges = 0;
        self.nb_vertices = 0;
        self.nb_solids_with_voids = 0;
        self.nb_big_splines = 0;
        self.nb_c0_surfaces = 0;
        self.nb_c0_curves = 0;
        self.nb_offset_surf = 0;
        self.nb_indirect_surf = 0;
        self.nb_offset_curves = 0;
        self.nb_trimmed_curve_2d = 0;
        self.nb_trimmed_curve_3d = 0;
        self.nb_bspline_surf = 0;
        self.nb_bezier_surf = 0;
        self.nb_trim_surf = 0;
        self.nb_wire_with_seam = 0;
        self.nb_wire_with_sev_seams = 0;
        self.nb_face_with_sev_wires = 0;
        self.nb_no_pcurve = 0;
        self.nb_free_faces = 0;
        self.nb_free_wires = 0;
        self.nb_free_edges = 0;
        self.nb_shared_solids = 0;
        self.nb_shared_shells = 0;
        self.nb_shared_faces = 0;
        self.nb_shared_wires = 0;
        self.nb_shared_free_wires = 0;
        self.nb_shared_free_edges = 0;
        self.nb_shared_edges = 0;
        self.nb_shared_vertices = 0;
        self.big_spline_sec.clear();
        self.indirect_sec.clear();
        self.offset_surface_sec.clear();
        self.trimmed3d_sec.clear();
        self.offset_curve_sec.clear();
        self.trimmed2d_sec.clear();
    }

    pub fn clear_flags(&mut self) {
        self.modify_big_spline_mode = false;
        self.modify_indirect_mode = false;
        self.modify_offset_surface_mode = false;
        self.modify_trimmed3d_mode = false;
        self.modify_offset_curve_mode = false;
        self.modify_trimmed2d_mode = false;
    }

    pub fn perform(&mut self, shape: &Shape) {
        self.clear();
        let mut mapsh = MapOfShape::new();

        // Solids
        let mut exp = Explorer::find(shape, ShapeEnum::Solid);
        while exp.more() {
            let mut sol = exp.current().clone();
            sol.set_location(Location::default());
            mapsh.add(&sol);
            let mut nbs = 0;
            let mut shel = Explorer::find(&sol, ShapeEnum::Shell);
            while shel.more() {
                nbs += 1;
                shel.next();
            }
            if nbs > 1 {
                self.nb_solids_with_voids += 1;
            }
            self.nb_solids += 1;
            exp.next();
        }
        self.nb_shared_solids = mapsh.extent() as i32;

        // Shells
        mapsh.clear();
        let mut nbfaceshell = 0;
        let mut exp = Explorer::find(shape, ShapeEnum::Shell);
        while exp.more() {
            self.nb_shells += 1;
            let mut she = exp.current().clone();
            she.set_location(Location::default());
            mapsh.add(&she);
            let mut fexp = Explorer::find(&she, ShapeEnum::Face);
            while fexp.more() {
                nbfaceshell += 1;
                fexp.next();
            }
            exp.next();
        }
        self.nb_shared_shells = mapsh.extent() as i32;

        // Faces
        mapsh.clear();
        let mut exp = Explorer::find(shape, ShapeEnum::Face);
        while exp.more() {
            let mut face_sh = exp.current().clone();
            self.nb_faces += 1;
            let face = face_sh.clone().try_into().expect("Face explorer yields faces");
            let (mut surf, _) = bt::surface(&face);
            face_sh.set_location(Location::default());
            mapsh.add(&face_sh);
            if let Some(s) = surf.clone() {
                if let Surface::RectangularTrimmed(rt) = s.as_ref() {
                    self.nb_trim_surf += 1;
                    surf = Some(rt.basis_surface().clone());
                }
            }
            if let Some(s) = surf.as_ref() {
                let cnu = s.is_cnu(1).unwrap_or(false);
                let cnv = s.is_cnv(1).unwrap_or(false);
                if !(cnu && cnv) {
                    self.nb_c0_surfaces += 1;
                }
                if let Surface::BSpline(bsps) = s.as_ref() {
                    self.nb_bspline_surf += 1;
                    if bsps.nb_u_poles() * bsps.nb_v_poles() > 8192 {
                        self.nb_big_splines += 1;
                        if self.modify_big_spline_mode {
                            self.big_spline_sec.push(face_sh.clone());
                        }
                    }
                }
                if is_elementary_indirect(s.as_ref()) == Some(true) {
                    self.nb_indirect_surf += 1;
                    if self.modify_indirect_mode {
                        self.indirect_sec.push(face_sh.clone());
                    }
                }
                if matches!(s.as_ref(), Surface::Offset(_)) {
                    self.nb_offset_surf += 1;
                    if self.modify_offset_surface_mode {
                        self.offset_surface_sec.push(face_sh.clone());
                    }
                } else if matches!(s.as_ref(), Surface::Bezier(_)) {
                    self.nb_bezier_surf += 1;
                }
            }

            let mut maxseam = 0;
            let mut nbwires = 0;
            let mut wexp = Explorer::find(&face_sh, ShapeEnum::Wire);
            while wexp.more() {
                let wire = wexp.current().clone();
                let mut nbseam = 0;
                nbwires += 1;
                let mut eexp = Explorer::find(&wire, ShapeEnum::Edge);
                while eexp.more() {
                    if let Ok(edge) = eexp.current().clone().try_into() {
                        if bt::is_closed_on_face(&edge, &face) {
                            nbseam += 1;
                        }
                        let (c3d, _, _, _) = bt::curve(&edge);
                        if let Some(c) = c3d {
                            if matches!(c.as_ref(), Curve::Trimmed(_)) {
                                self.nb_trimmed_curve_3d += 1;
                                if self.modify_trimmed3d_mode {
                                    self.trimmed3d_sec.push(face_sh.clone());
                                }
                            }
                        }
                        let (c2d, _, _, _) = bt::curve_on_surface(&edge, &face);
                        match c2d {
                            None => self.nb_no_pcurve += 1,
                            Some(c) => match c.as_ref() {
                                Curve2d::Offset(_) => {
                                    self.nb_offset_curves += 1;
                                    if self.modify_offset_curve_mode {
                                        self.offset_curve_sec.push(face_sh.clone());
                                    }
                                }
                                Curve2d::Trimmed(_) => {
                                    self.nb_trimmed_curve_2d += 1;
                                    if self.modify_trimmed2d_mode {
                                        self.trimmed2d_sec.push(face_sh.clone());
                                    }
                                }
                                _ => {}
                            },
                        }
                    }
                    eexp.next();
                }
                if nbseam > maxseam {
                    maxseam = nbseam;
                }
                wexp.next();
            }
            if maxseam == 1 {
                self.nb_wire_with_seam += 1;
            } else if maxseam > 1 {
                self.nb_wire_with_sev_seams += 1;
            }
            if nbwires > 1 {
                self.nb_face_with_sev_wires += 1;
            }
            exp.next();
        }
        self.nb_shared_faces = mapsh.extent() as i32;

        // Wires
        mapsh.clear();
        let mut exp = Explorer::find(shape, ShapeEnum::Wire);
        while exp.more() {
            let mut wire = exp.current().clone();
            wire.set_location(Location::default());
            mapsh.add(&wire);
            self.nb_wires += 1;
            exp.next();
        }
        self.nb_shared_wires = mapsh.extent() as i32;

        self.nb_free_faces = self.nb_faces - nbfaceshell;

        // Edges
        mapsh.clear();
        let mut exp = Explorer::find(shape, ShapeEnum::Edge);
        while exp.more() {
            let mut edge_sh = exp.current().clone();
            edge_sh.set_location(Location::default());
            mapsh.add(&edge_sh);
            self.nb_edges += 1;
            if let Ok(edge) = edge_sh.clone().try_into() {
                let (c3d, _, _, _) = bt::curve(&edge);
                if let Some(c) = c3d {
                    if matches!(c.as_ref(), Curve::Offset(_)) {
                        self.nb_offset_curves += 1;
                        if self.modify_offset_curve_mode {
                            self.offset_curve_sec.push(edge_sh.clone());
                        }
                    }
                    if !c.is_cn(1).unwrap_or(false) {
                        self.nb_c0_curves += 1;
                    }
                }
            }
            exp.next();
        }
        self.nb_shared_edges = mapsh.extent() as i32;

        // Vertices
        mapsh.clear();
        let mut exp = Explorer::find(shape, ShapeEnum::Vertex);
        while exp.more() {
            let mut vert = exp.current().clone();
            vert.set_location(Location::default());
            self.nb_vertices += 1;
            mapsh.add(&vert);
            exp.next();
        }
        self.nb_shared_vertices = mapsh.extent() as i32;

        // Free edges
        mapsh.clear();
        let mut exp = Explorer::new(shape, ShapeEnum::Edge, ShapeEnum::Face);
        while exp.more() {
            let mut edge = exp.current().clone();
            edge.set_location(Location::default());
            self.nb_free_edges += 1;
            mapsh.add(&edge);
            exp.next();
        }
        self.nb_shared_free_edges = mapsh.extent() as i32;

        // Free wires
        mapsh.clear();
        let mut exp = Explorer::new(shape, ShapeEnum::Wire, ShapeEnum::Face);
        while exp.more() {
            let mut wire = exp.current().clone();
            wire.set_location(Location::default());
            self.nb_free_wires += 1;
            mapsh.add(&wire);
            exp.next();
        }
        self.nb_shared_free_wires = mapsh.extent() as i32;
    }
}
