// Port of OCCT 8.0.2 TKShHealing/ShapeFix/ShapeFix_ShapeTolerance.{hxx,cxx}
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of `ShapeFix_ShapeTolerance.{hxx,cxx}`: clamp or force tolerances of vertices, edges, faces.

use occt_topo::top_exp::{self, Explorer};
use occt_topo::{Edge, Face, Shape, ShapeEnum, Vertex};

/// `ShapeFix_ShapeTolerance`.
#[derive(Clone, Copy, Debug, Default)]
pub struct ShapeFixShapeTolerance;

impl ShapeFixShapeTolerance {
    pub fn new() -> Self {
        Self
    }

    /// `ShapeFix_ShapeTolerance::LimitTolerance(shape, tmin, tmax, styp)`.
    ///
    /// Note: preserves OCCT's exact behavior for `ShapeEnum::Wire` where the edge's own
    /// `LimitTolerance` return value is not ORed into `fait` (only its vertices are).
    pub fn limit_tolerance(&self, shape: &Shape, tmin: f64, tmax: f64, styp: ShapeEnum) -> bool {
        if shape.is_null() || tmin < 0.0 {
            return false;
        }
        let iamax = tmax >= tmin;
        let mut fait = false;
        match styp {
            ShapeEnum::Vertex | ShapeEnum::Edge | ShapeEnum::Face => {
                let mut ex = Explorer::find(shape, styp);
                while ex.more() {
                    let sh = ex.current();
                    let mut newtol = 0i32;
                    match styp {
                        ShapeEnum::Vertex => {
                            if let Some(ts) = sh.tshape() {
                                if let Some(mut tv) = ts.vertex_data_mut() {
                                    let prec = tv.tolerance;
                                    if iamax && prec > tmax {
                                        newtol = 1;
                                    } else if prec < tmin {
                                        newtol = -1;
                                    }
                                    if newtol != 0 {
                                        tv.tolerance = if newtol > 0 { tmax } else { tmin };
                                        fait = true;
                                    }
                                }
                            }
                        }
                        ShapeEnum::Edge => {
                            if let Some(ts) = sh.tshape() {
                                if let Some(mut te) = ts.edge_data_mut() {
                                    let prec = te.tolerance;
                                    if iamax && prec > tmax {
                                        newtol = 1;
                                    } else if prec < tmin {
                                        newtol = -1;
                                    }
                                    if newtol != 0 {
                                        te.tolerance = if newtol > 0 { tmax } else { tmin };
                                        fait = true;
                                    }
                                }
                            }
                        }
                        ShapeEnum::Face => {
                            if let Some(ts) = sh.tshape() {
                                if let Some(mut tf) = ts.face_data_mut() {
                                    let prec = tf.tolerance;
                                    if iamax && prec > tmax {
                                        newtol = 1;
                                    } else if prec < tmin {
                                        newtol = -1;
                                    }
                                    if newtol != 0 {
                                        tf.tolerance = if newtol > 0 { tmax } else { tmin };
                                        fait = true;
                                    }
                                }
                            }
                        }
                        _ => unreachable!(),
                    }
                    ex.next();
                }
            }
            ShapeEnum::Wire => {
                let mut ex = Explorer::find(shape, ShapeEnum::Edge);
                while ex.more() {
                    if let Ok(e) = Edge::try_from(ex.current().clone()) {
                        // Faithful to ShapeFix_ShapeTolerance.cxx:118: return value for edge is ignored.
                        let _ = self.limit_tolerance(e.as_shape(), tmin, tmax, ShapeEnum::Edge);
                        let (v1, v2) = top_exp::vertices(&e, false);
                        if !v1.is_null() {
                            fait |=
                                self.limit_tolerance(v1.as_shape(), tmin, tmax, ShapeEnum::Vertex);
                        }
                        if !v2.is_null() {
                            fait |=
                                self.limit_tolerance(v2.as_shape(), tmin, tmax, ShapeEnum::Vertex);
                        }
                    }
                    ex.next();
                }
            }
            _ => {
                fait |= self.limit_tolerance(shape, tmin, tmax, ShapeEnum::Vertex);
                fait |= self.limit_tolerance(shape, tmin, tmax, ShapeEnum::Edge);
                fait |= self.limit_tolerance(shape, tmin, tmax, ShapeEnum::Face);
            }
        }
        fait
    }

    /// `ShapeFix_ShapeTolerance::SetTolerance(shape, preci, styp)`.
    pub fn set_tolerance(&self, shape: &Shape, preci: f64, styp: ShapeEnum) {
        if shape.is_null() || preci <= 0.0 {
            return;
        }
        match styp {
            ShapeEnum::Vertex | ShapeEnum::Edge | ShapeEnum::Face => {
                let mut ex = Explorer::find(shape, styp);
                while ex.more() {
                    let sh = ex.current();
                    match styp {
                        ShapeEnum::Vertex => {
                            if let Ok(v) = Vertex::try_from(sh.clone()) {
                                if let Some(ts) = v.as_shape().tshape() {
                                    if let Some(mut tv) = ts.vertex_data_mut() {
                                        tv.tolerance = preci;
                                    }
                                }
                            }
                        }
                        ShapeEnum::Edge => {
                            if let Ok(e) = Edge::try_from(sh.clone()) {
                                if let Some(ts) = e.as_shape().tshape() {
                                    if let Some(mut te) = ts.edge_data_mut() {
                                        te.tolerance = preci;
                                    }
                                }
                            }
                        }
                        ShapeEnum::Face => {
                            if let Ok(f) = Face::try_from(sh.clone()) {
                                if let Some(ts) = f.as_shape().tshape() {
                                    if let Some(mut tf) = ts.face_data_mut() {
                                        tf.tolerance = preci;
                                    }
                                }
                            }
                        }
                        _ => unreachable!(),
                    }
                    ex.next();
                }
            }
            ShapeEnum::Wire => {
                let mut ex = Explorer::find(shape, ShapeEnum::Edge);
                while ex.more() {
                    if let Ok(e) = Edge::try_from(ex.current().clone()) {
                        if let Some(ts) = e.as_shape().tshape() {
                            if let Some(mut te) = ts.edge_data_mut() {
                                te.tolerance = preci;
                            }
                        }
                        let (v1, v2) = top_exp::vertices(&e, false);
                        if !v1.is_null() {
                            if let Some(ts) = v1.as_shape().tshape() {
                                if let Some(mut tv) = ts.vertex_data_mut() {
                                    tv.tolerance = preci;
                                }
                            }
                        }
                        if !v2.is_null() {
                            if let Some(ts) = v2.as_shape().tshape() {
                                if let Some(mut tv) = ts.vertex_data_mut() {
                                    tv.tolerance = preci;
                                }
                            }
                        }
                    }
                    ex.next();
                }
            }
            _ => {
                self.set_tolerance(shape, preci, ShapeEnum::Vertex);
                self.set_tolerance(shape, preci, ShapeEnum::Edge);
                self.set_tolerance(shape, preci, ShapeEnum::Face);
            }
        }
    }
}
