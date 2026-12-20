// Copyright (c) 2016 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 TKMesh/BRepMesh/BRepMesh_Classifier.{hxx,cxx}.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Port of `BRepMesh_Classifier`, reusing `occt_classify::fclass2d::CSLibClass2d`.

use std::f64::consts::PI;

use occt_classify::fclass2d::{CSLibClass2d, Class2dResult};
use occt_gp::{precision, Pnt2d, Vec2d};
use occt_topo::top_abs::State;

/// `BRepMesh_Classifier`.
#[derive(Clone, Debug, Default)]
pub struct Classifier {
    tab_class: Vec<CSLibClass2d>,
    tab_orient: Vec<bool>,
}

impl Classifier {
    pub fn new() -> Self {
        Self::default()
    }

    /// `BRepMesh_Classifier::Perform`.
    pub fn perform(&self, point: &Pnt2d) -> State {
        for (cls, &orient) in self.tab_class.iter().zip(self.tab_orient.iter()) {
            let cur = cls.si_dans(point);
            let is_out = match cur {
                Class2dResult::Uncertain => true,
                Class2dResult::Outside => orient,
                Class2dResult::Inside => !orient,
            };
            if is_out {
                return State::Out;
            }
        }
        State::In
    }

    /// `BRepMesh_Classifier::RegisterWire`.
    pub fn register_wire(
        &mut self,
        wire: &[Pnt2d],
        tol_uv: (f64, f64),
        range_u: (f64, f64),
        range_v: (f64, f64),
    ) {
        let nb_pnts = wire.len();
        if nb_pnts < 2 {
            return;
        }

        let mut pclass = vec![Pnt2d::new(0.0, 0.0); nb_pnts];
        let mut angle = 0.0;
        let mut p1 = wire[0];
        let mut p2 = wire[1];
        pclass[0] = p1;
        pclass[1] = p2;

        let ang_tol = precision::angular();
        let sq_confusion = precision::p_confusion() * precision::p_confusion();

        for i in 1..=nb_pnts {
            let ii = i + 2;
            let p3 = if ii > nb_pnts {
                pclass[ii - nb_pnts - 1]
            } else {
                let pt = wire[ii - 1];
                pclass[ii - 1] = pt;
                pt
            };

            let a = Vec2d::from_points(&p1, &p2);
            let b = Vec2d::from_points(&p2, &p3);
            if a.square_magnitude() > sq_confusion && b.square_magnitude() > sq_confusion {
                if let Ok(cur_angle) = a.angle(&b) {
                    let cur_angle_abs = cur_angle.abs();
                    if cur_angle_abs > ang_tol && (PI - cur_angle_abs) > ang_tol {
                        angle += cur_angle;
                        p1 = p2;
                    }
                }
            }
            p2 = p3;
        }

        if angle.abs() < ang_tol {
            angle = 0.0;
        }

        self.tab_class.push(CSLibClass2d::new(
            &pclass, tol_uv.0, tol_uv.1, range_u.0, range_v.0, range_u.1, range_v.1,
        ));
        self.tab_orient.push(angle >= 0.0);
    }
}
