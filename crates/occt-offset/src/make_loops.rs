//! Port of `BRepOffset_MakeLoops.hxx` / `BRepOffset_MakeLoops.cxx`.
//!
//! Reconstructs closed trimmed faces from `AsDes` edge lists and records the
//! resulting face/edge images in `Image`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use std::collections::HashMap;

use occt_bop::ShapeKey;
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Face, Shape};

use crate::analyse::Analyse;
use crate::shape_maps::{reversed_clone, AsDes, Image};

/// Port of `BRepOffset_MakeLoops`.
#[derive(Debug, Clone, Default)]
pub struct MakeLoops {
    ver_ver_map: HashMap<ShapeKey, Shape>,
}

impl MakeLoops {
    pub fn new() -> Self {
        Self::default()
    }

    /// Port of `BRepOffset_MakeLoops::Build`.
    pub fn build(
        &mut self,
        faces: &[Shape],
        as_des: &mut AsDes,
        image: &mut Image,
        _image_vv: &mut Image,
    ) {
        for fs in faces {
            let Ok(face) = Face::try_from(fs.clone()) else {
                continue;
            };
            let le: Vec<Shape> = as_des.descendant(face.as_shape()).to_vec();
            if le.is_empty() {
                continue;
            }
            if let Some(new_face) = rebuild_face_from_edges(&face, &le) {
                if !image.has_image(face.as_shape()) {
                    let _ = image.bind(face.as_shape(), new_face.as_shape());
                } else {
                    let _ = image.add(face.as_shape(), new_face.as_shape());
                }
            }
        }
    }

    /// Port of `BRepOffset_MakeLoops::BuildOnContext`.
    pub fn build_on_context(
        &mut self,
        l_context: &[Shape],
        _analyse: &Analyse,
        as_des: &mut AsDes,
        image: &mut Image,
        inside: bool,
    ) {
        for fs in l_context {
            let Ok(mut face) = Face::try_from(fs.clone()) else {
                continue;
            };
            if inside {
                if let Ok(rf) = Face::try_from(reversed_clone(face.as_shape())) {
                    face = rf;
                }
            }
            let le: Vec<Shape> = as_des.descendant(fs).to_vec();
            if let Some(new_face) = rebuild_face_from_edges(&face, &le) {
                if !image.has_image(fs) {
                    let _ = image.bind(fs, new_face.as_shape());
                } else {
                    let _ = image.add(fs, new_face.as_shape());
                }
            }
        }
    }

    /// Port of `BRepOffset_MakeLoops::BuildFaces`.
    pub fn build_faces(&mut self, faces: &[Shape], as_des: &mut AsDes, image: &mut Image) {
        let mut dummy = Image::new();
        self.build(faces, as_des, image, &mut dummy);
    }

    pub fn ver_ver_map(&self) -> &HashMap<ShapeKey, Shape> {
        &self.ver_ver_map
    }
}

fn rebuild_face_from_edges(face: &Face, edges: &[Shape]) -> Option<Face> {
    let (Some(surf), loc) = bt::surface(face) else {
        return None;
    };
    let bb = Builder;
    let new_f = bb.make_face_loc(Some(surf), &loc, bt::tolerance_face(face));
    let wire = bb.make_wire();
    for es in edges {
        let _ = bb.add(wire.as_shape(), es);
    }
    let _ = bb.add(new_f.as_shape(), wire.as_shape());
    Some(new_f)
}
