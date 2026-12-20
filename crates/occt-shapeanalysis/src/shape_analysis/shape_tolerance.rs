//! Port of `ShapeAnalysis_ShapeTolerance.{hxx,cxx}`.

use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{MapOfShape, Shape, ShapeEnum};

/// `ShapeAnalysis_ShapeTolerance`: computes min/average/max tolerances and queries sub-shapes
/// within tolerance bounds.
#[derive(Clone, Debug, Default)]
pub struct ShapeTolerance {
    tols: [f64; 3],
    nb_tol: i32,
}

fn add_tol(tol: f64, nbt: &mut i32, cmin: &mut f64, cmoy: &mut f64, cmax: &mut f64) {
    *nbt += 1;
    if *nbt == 1 {
        *cmin = tol;
        *cmoy = tol;
        *cmax = tol;
    } else {
        if *cmin > tol {
            *cmin = tol;
        }
        if *cmax < tol {
            *cmax = tol;
        }
        *cmoy += tol;
    }
}

impl ShapeTolerance {
    pub fn new() -> Self {
        Self::default()
    }

    /// `ShapeAnalysis_ShapeTolerance::Tolerance(shape, mode, type)`.
    /// `mode < 0`: minimum, `mode == 0`: average, `mode > 0`: maximum.
    pub fn tolerance(&mut self, shape: &Shape, mode: i32, ty: ShapeEnum) -> f64 {
        self.init_tolerance();
        self.add_tolerance(shape, ty);
        self.global_tolerance(mode)
    }

    pub fn over_tolerance(&self, shape: &Shape, value: f64, ty: ShapeEnum) -> Vec<Shape> {
        if value >= 0.0 {
            self.in_tolerance(shape, value, 0.0, ty)
        } else {
            self.in_tolerance(shape, 0.0, value, ty)
        }
    }

    pub fn in_tolerance(&self, shape: &Shape, valmin: f64, valmax: f64, ty: ShapeEnum) -> Vec<Shape> {
        let over = valmax < valmin;
        let mut sl = Vec::new();

        if ty == ShapeEnum::Face || ty == ShapeEnum::Shape {
            let mut exp = Explorer::find(shape, ShapeEnum::Face);
            while exp.more() {
                let s = exp.current().clone();
                if let Ok(f) = s.clone().try_into() {
                    let tol = bt::tolerance_face(&f);
                    if tol >= valmin && (over || tol <= valmax) {
                        sl.push(s);
                    }
                }
                exp.next();
            }
        }

        if ty == ShapeEnum::Edge || ty == ShapeEnum::Shape {
            let mut exp = Explorer::find(shape, ShapeEnum::Edge);
            while exp.more() {
                let s = exp.current().clone();
                if let Ok(e) = s.clone().try_into() {
                    let tol = bt::tolerance_edge(&e);
                    if tol >= valmin && (over || tol <= valmax) {
                        sl.push(s);
                    }
                }
                exp.next();
            }
        }

        if ty == ShapeEnum::Vertex || ty == ShapeEnum::Shape {
            let mut exp = Explorer::find(shape, ShapeEnum::Vertex);
            while exp.more() {
                let s = exp.current().clone();
                if let Ok(v) = s.clone().try_into() {
                    let tol = bt::tolerance_vertex(&v);
                    // Faithful OCCT quirk (ShapeAnalysis_ShapeTolerance.cxx:149): `tol >= valmax` instead of `<=`.
                    if tol >= valmin && (over || tol >= valmax) {
                        sl.push(s);
                    }
                }
                exp.next();
            }
        }

        if ty == ShapeEnum::Shell {
            let mut mapface = MapOfShape::new();
            let mut exp = Explorer::find(shape, ShapeEnum::Shell);
            while exp.more() {
                let mut is_a_shell = false;
                let ash = exp.current().clone();
                let mut fexp = Explorer::find(&ash, ShapeEnum::Face);
                while fexp.more() {
                    let fs = fexp.current().clone();
                    mapface.add(&fs);
                    let fc = self.in_tolerance(&fs, valmin, valmax, ty);
                    if !fc.is_empty() {
                        sl.extend(fc);
                        is_a_shell = true;
                    }
                    fexp.next();
                }
                if is_a_shell {
                    sl.push(ash);
                }
                exp.next();
            }

            let mut exp = Explorer::find(shape, ShapeEnum::Face);
            while exp.more() {
                let fs = exp.current().clone();
                if mapface.contains(&fs) {
                    exp.next();
                    continue;
                }
                let mut is_a_face = false;
                if let Ok(f) = fs.clone().try_into() {
                    let tol = bt::tolerance_face(&f);
                    if (tol >= valmin && (over || tol <= valmax))
                        || !self.in_tolerance(&fs, valmin, valmax, ShapeEnum::Edge).is_empty()
                        || !self.in_tolerance(&fs, valmin, valmax, ShapeEnum::Vertex).is_empty()
                    {
                        is_a_face = true;
                    }
                }
                if is_a_face {
                    sl.push(fs);
                }
                exp.next();
            }
        }

        sl
    }

    pub fn init_tolerance(&mut self) {
        self.nb_tol = 0;
        self.tols[1] = 0.0;
    }

    pub fn add_tolerance(&mut self, shape: &Shape, ty: ShapeEnum) {
        let mut nbt = 0;
        let mut cmin = 0.0;
        let mut cmoy = 0.0;
        let mut cmax = 0.0;

        if ty == ShapeEnum::Face || ty == ShapeEnum::Shape {
            let mut exp = Explorer::find(shape, ShapeEnum::Face);
            while exp.more() {
                if let Ok(f) = exp.current().clone().try_into() {
                    add_tol(bt::tolerance_face(&f), &mut nbt, &mut cmin, &mut cmoy, &mut cmax);
                }
                exp.next();
            }
        }

        if ty == ShapeEnum::Edge || ty == ShapeEnum::Shape {
            let mut exp = Explorer::find(shape, ShapeEnum::Edge);
            while exp.more() {
                if let Ok(e) = exp.current().clone().try_into() {
                    add_tol(bt::tolerance_edge(&e), &mut nbt, &mut cmin, &mut cmoy, &mut cmax);
                }
                exp.next();
            }
        }

        if ty == ShapeEnum::Vertex || ty == ShapeEnum::Shape {
            let mut exp = Explorer::find(shape, ShapeEnum::Vertex);
            while exp.more() {
                if let Ok(v) = exp.current().clone().try_into() {
                    add_tol(bt::tolerance_vertex(&v), &mut nbt, &mut cmin, &mut cmoy, &mut cmax);
                }
                exp.next();
            }
        }

        if nbt == 0 {
            return;
        }
        if self.nb_tol == 0 || self.tols[0] > cmin {
            self.tols[0] = cmin;
        }
        if self.nb_tol == 0 || self.tols[2] < cmax {
            self.tols[2] = cmax;
        }
        self.tols[1] += cmoy;
        self.nb_tol += nbt;
    }

    pub fn global_tolerance(&self, mode: i32) -> f64 {
        if self.nb_tol != 0 {
            if mode < 0 {
                self.tols[0]
            } else if mode == 0 {
                if self.tols[0] == self.tols[2] {
                    self.tols[0]
                } else {
                    self.tols[1] / self.nb_tol as f64
                }
            } else {
                self.tols[2]
            }
        } else {
            0.0
        }
    }
}
