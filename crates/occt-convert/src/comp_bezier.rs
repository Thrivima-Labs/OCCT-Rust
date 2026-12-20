//! Convert_CompBezierCurvesToBSplineCurveBase (the template behind Convert_CompBezierCurvesToBSplineCurve and
//! Convert_CompBezierCurves2dToBSplineCurve2d): joins a sequence of Bezier pole arrays into one B-spline,
//! lowering the knot multiplicity to Degree - 1 where consecutive arcs are tangent (TKMath/Convert:
//! Convert_CompBezierCurvesToBSplineCurveBase.hxx, Convert_CompBezierCurvesToBSplineCurve.cxx,
//! Convert_CompBezierCurves2dToBSplineCurve2d.cxx).

use occt_bspl::bsplclib;
use occt_geom::Result;
use occt_gp::{gp, Pnt, Pnt2d, Vec2d, Vec3};

/// A pole type of the template: gp_Pnt (with gp_Vec) or gp_Pnt2d (with gp_Vec2d).
pub trait BezierPoint: Copy + Default {
    const D: usize;
    /// The 3D form checks the knot ratio against 10 Epsilon(det) (`if constexpr` on gp_Pnt).
    const IS_3D: bool;
    fn coords(&self) -> [f64; 3];
    fn from_coords(c: [f64; 3]) -> Self;
    /// (|P1P2|^2, |P2P3|^2, P1P2 parallel to P2P3 within `ang`), with the vector type's own operations.
    fn tangency(p1: &Self, p2: &Self, p3: &Self, ang: f64) -> Result<(f64, f64, bool)>;
}

impl BezierPoint for Pnt {
    const D: usize = 3;
    const IS_3D: bool = true;
    fn coords(&self) -> [f64; 3] {
        [self.x(), self.y(), self.z()]
    }
    fn from_coords(c: [f64; 3]) -> Self {
        Pnt::new(c[0], c[1], c[2])
    }
    fn tangency(p1: &Self, p2: &Self, p3: &Self, ang: f64) -> Result<(f64, f64, bool)> {
        let v1 = Vec3::from_points(p1, p2);
        let v2 = Vec3::from_points(p2, p3);
        let d1 = v1.square_magnitude();
        let d2 = v2.square_magnitude();
        let par = if d1 > gp::resolution() && d2 > gp::resolution() { v1.is_parallel(&v2, ang)? } else { false };
        Ok((d1, d2, par))
    }
}

impl BezierPoint for Pnt2d {
    const D: usize = 2;
    const IS_3D: bool = false;
    fn coords(&self) -> [f64; 3] {
        [self.x(), self.y(), 0.0]
    }
    fn from_coords(c: [f64; 3]) -> Self {
        Pnt2d::new(c[0], c[1])
    }
    fn tangency(p1: &Self, p2: &Self, p3: &Self, ang: f64) -> Result<(f64, f64, bool)> {
        let v1 = Vec2d::from_points(p1, p2);
        let v2 = Vec2d::from_points(p2, p3);
        let d1 = v1.square_magnitude();
        let d2 = v2.square_magnitude();
        let par = if d1 > gp::resolution() && d2 > gp::resolution() { v1.is_parallel(&v2, ang)? } else { false };
        Ok((d1, d2, par))
    }
}

/// Convert_CompBezierCurvesToBSplineCurve(Base): add Bezier pole arrays, then [`Self::perform`].
#[derive(Clone, Debug)]
pub struct CompBezierCurvesToBSplineCurve<P: BezierPoint> {
    sequence: Vec<Vec<P>>,
    curve_poles: Vec<P>,
    curve_knots: Vec<f64>,
    knots_mults: Vec<i32>,
    degree: i32,
    angular: f64,
}

/// The 3D form (Convert_CompBezierCurvesToBSplineCurve).
pub type CompBezierCurvesToBSplineCurve3d = CompBezierCurvesToBSplineCurve<Pnt>;
/// The 2D form (Convert_CompBezierCurves2dToBSplineCurve2d).
pub type CompBezierCurves2dToBSplineCurve2d = CompBezierCurvesToBSplineCurve<Pnt2d>;

fn increase_degree<P: BezierPoint>(new_degree: i32, poles: &[P], out: &mut [P]) {
    if P::D == 3 {
        let src: Vec<[f64; 3]> = poles.iter().map(|p| p.coords()).collect();
        let mut dst = vec![[0.0f64; 3]; out.len()];
        bsplclib::bezier_increase_degree::<[f64; 3], 3>(new_degree, &src, None, &mut dst, None);
        for (o, d) in out.iter_mut().zip(dst) {
            *o = P::from_coords(d);
        }
    } else {
        let src: Vec<[f64; 2]> = poles.iter().map(|p| {
            let c = p.coords();
            [c[0], c[1]]
        }).collect();
        let mut dst = vec![[0.0f64; 2]; out.len()];
        bsplclib::bezier_increase_degree::<[f64; 2], 2>(new_degree, &src, None, &mut dst, None);
        for (o, d) in out.iter_mut().zip(dst) {
            *o = P::from_coords([d[0], d[1], 0.0]);
        }
    }
}

impl<P: BezierPoint> CompBezierCurvesToBSplineCurve<P> {
    /// The default angular tolerance is 1.0e-4.
    pub fn new(angular_tolerance: f64) -> Self {
        CompBezierCurvesToBSplineCurve {
            sequence: Vec::new(),
            curve_poles: Vec::new(),
            curve_knots: Vec::new(),
            knots_mults: Vec::new(),
            degree: 0,
            angular: angular_tolerance,
        }
    }

    pub fn add_curve(&mut self, poles: &[P]) {
        self.sequence.push(poles.to_vec());
    }

    pub fn perform(&mut self) -> Result<()> {
        self.curve_poles.clear();
        self.curve_knots.clear();
        self.knots_mults.clear();
        if self.sequence.is_empty() {
            return Ok(());
        }
        let nbr_curv = self.sequence.len();
        let mut curve_kn_vals = vec![0.0f64; nbr_curv];
        self.degree = 0;
        for s in &self.sequence {
            self.degree = self.degree.max(s.len() as i32 - 1);
        }
        let mut det = 0.0;
        let mut p1 = P::default();
        let max_degree = self.degree as usize;
        let mut points = vec![P::default(); max_degree + 1];
        for i in 1..=nbr_curv {
            let seq = &self.sequence[i - 1];
            let deg = seq.len() as i32 - 1;
            let inc = self.degree - deg;
            if inc > 0 {
                increase_degree(self.degree, seq, &mut points);
            } else {
                points.copy_from_slice(seq);
            }
            if i == 1 {
                for j in 1..=max_degree {
                    self.curve_poles.push(points[j - 1]);
                }
                curve_kn_vals[0] = 1.;
                self.knots_mults.push(max_degree as i32 + 1);
                det = 1.;
            }
            if i != 1 {
                let p2 = points[0];
                let p3 = points[1];
                let (d1, d2, parallel) = P::tangency(&p1, &p2, &p3, self.angular)?;
                if max_degree > 1 && d1 > gp::resolution() && d2 > gp::resolution() && parallel {
                    let lambda = (d2 / d1).sqrt();
                    if P::IS_3D {
                        if curve_kn_vals[i - 2] * lambda > 10. * occt_bspl::epsilon(det) {
                            self.knots_mults.push(max_degree as i32 - 1);
                            curve_kn_vals[i - 1] = curve_kn_vals[i - 2] * lambda;
                        } else {
                            self.curve_poles.push(points[0]);
                            self.knots_mults.push(max_degree as i32);
                            curve_kn_vals[i - 1] = 1.0;
                        }
                    } else {
                        self.knots_mults.push(max_degree as i32 - 1);
                        curve_kn_vals[i - 1] = curve_kn_vals[i - 2] * lambda;
                    }
                } else {
                    self.curve_poles.push(points[0]);
                    self.knots_mults.push(max_degree as i32);
                    curve_kn_vals[i - 1] = 1.0;
                }
                det += curve_kn_vals[i - 1];
                for j in 2..=max_degree {
                    self.curve_poles.push(points[j - 1]);
                }
            }
            if i == nbr_curv {
                self.curve_poles.push(points[max_degree]);
                self.knots_mults.push(max_degree as i32 + 1);
            }
            p1 = points[max_degree - 1];
        }
        self.curve_knots.push(0.0);
        for i in 2..=nbr_curv {
            let k = self.curve_knots[i - 2] + (curve_kn_vals[i - 2] / det);
            self.curve_knots.push(k);
        }
        self.curve_knots.push(1.0);
        Ok(())
    }

    pub fn degree(&self) -> i32 {
        self.degree
    }
    pub fn nb_poles(&self) -> i32 {
        self.curve_poles.len() as i32
    }
    pub fn poles(&self) -> &[P] {
        &self.curve_poles
    }
    pub fn nb_knots(&self) -> i32 {
        self.curve_knots.len() as i32
    }
    pub fn knots(&self) -> &[f64] {
        &self.curve_knots
    }
    pub fn mults(&self) -> &[i32] {
        &self.knots_mults
    }
}

impl<P: BezierPoint> Default for CompBezierCurvesToBSplineCurve<P> {
    fn default() -> Self {
        Self::new(1.0e-4)
    }
}
