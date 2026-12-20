//! BRepGProp_VinertGK with BRepGProp_TFunction and BRepGProp_UFunction
//! (ModelingAlgorithms/TKTopAlgo/BRepGProp/BRepGProp_VinertGK.cxx, BRepGProp_TFunction.cxx/.lxx,
//! BRepGProp_UFunction.cxx/.lxx): the volume properties of a face by adaptive Gauss-Kronrod integration, an outer
//! integral along the boundary pcurves (T) of an inner integral across the surface (U).

use occt_gp::{precision, Mat, Pnt, XYZ};
use occt_math::function::Function;
use occt_math::integration::KronrodSingleIntegration;
use occt_math::poly::epsilon;

use crate::domain::Domain;
use crate::face::{GFace, IsoType};
use crate::gprops::GProps;
use crate::{Error, Result};

/// GProp_ValueType (the values the functions use).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ValueType {
    Mass,
    CenterMassX,
    CenterMassY,
    CenterMassZ,
    InertiaXX,
    InertiaYY,
    InertiaZZ,
    InertiaXY,
    InertiaXZ,
    InertiaYZ,
}

/// BRepGProp_UFunction
struct UFunction<'a> {
    surface: &'a GFace,
    vertex: Pnt,
    coeffs: &'a [f64],
    v_param: f64,
    value_type: ValueType,
    is_by_point: bool,
    error: Option<Error>,
}

impl UFunction<'_> {
    /// VolumeValue: (value, P - P0, S, D1).
    fn volume_value(&mut self, x: f64) -> Result<(f64, XYZ, f64, f64)> {
        let (p, n) = self.surface.normal(x, self.v_param)?;
        let pmp0 = p.xyz() - self.vertex.xyz();
        if self.is_by_point {
            return Ok((pmp0.dot(n.xyz()), pmp0, 0.0, 0.0));
        }
        let c = self.coeffs;
        let s = n.x() * c[0] + n.y() * c[1] + n.z() * c[2];
        let d1 = pmp0.x * c[0] + pmp0.y * c[1] + pmp0.z * c[2] - c[3];
        Ok((s * d1, pmp0, s, d1))
    }

    fn eval(&mut self, x: f64) -> Result<f64> {
        let (mut f, pmp0, s, d1) = self.volume_value(x)?;
        let c = self.coeffs;
        match self.value_type {
            ValueType::Mass => Ok(f),
            ValueType::CenterMassX | ValueType::CenterMassY | ValueType::CenterMassZ => {
                let (p, k) = match self.value_type {
                    ValueType::CenterMassX => (pmp0.x, 0),
                    ValueType::CenterMassY => (pmp0.y, 1),
                    _ => (pmp0.z, 2),
                };
                if self.is_by_point {
                    f *= p;
                } else {
                    f *= p - 0.5 * c[k] * d1;
                }
                Ok(f)
            }
            _ => {
                if self.is_by_point {
                    let (p1, p2) = match self.value_type {
                        ValueType::InertiaXX | ValueType::InertiaYZ => {
                            (pmp0.y - c[1], pmp0.z - c[2])
                        }
                        ValueType::InertiaYY | ValueType::InertiaXZ => {
                            (pmp0.x - c[0], pmp0.z - c[2])
                        }
                        _ => (pmp0.x - c[0], pmp0.y - c[1]),
                    };
                    if matches!(
                        self.value_type,
                        ValueType::InertiaXX | ValueType::InertiaYY | ValueType::InertiaZZ
                    ) {
                        f *= p1 * p1 + p2 * p2;
                    } else {
                        f *= -p1 * p2;
                    }
                    return Ok(f);
                }
                let mut d2 = d1 * d1;
                let d3 = d1 * d2 / 3.;
                if matches!(
                    self.value_type,
                    ValueType::InertiaXX | ValueType::InertiaYY | ValueType::InertiaZZ
                ) {
                    let (mut pp1, mut pp2, c1, c2) = match self.value_type {
                        ValueType::InertiaXX => (pmp0.y, pmp0.z, c[1], c[2]),
                        ValueType::InertiaYY => (pmp0.x, pmp0.z, c[0], c[2]),
                        _ => (pmp0.x, pmp0.y, c[0], c[1]),
                    };
                    pp1 -= c1 * d1;
                    pp2 -= c2 * d1;
                    let a1 = pp1 * pp1 * d1 + pp1 * c1 * d2 + c1 * c1 * d3;
                    let a2 = pp2 * pp2 * d1 + pp2 * c2 * d2 + c2 * c2 * d3;
                    return Ok((a1 + a2) * s);
                }
                let (mut pp1, mut pp2, c1, c2) = match self.value_type {
                    ValueType::InertiaXY => (pmp0.x, pmp0.y, c[0], c[1]),
                    ValueType::InertiaYZ => (pmp0.y, pmp0.z, c[1], c[2]),
                    _ => (pmp0.x, pmp0.z, c[0], c[2]),
                };
                d2 *= 0.5;
                pp1 -= c1 * d1;
                pp2 -= c2 * d1;
                let a1 = pp1 * pp2 * d1 + (pp1 * c2 + pp2 * c1) * d2 + c1 * c2 * d3;
                Ok(-a1 * s)
            }
        }
    }
}

impl Function for UFunction<'_> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        match self.eval(x) {
            Ok(v) => {
                *f = v;
                true
            }
            Err(e) => {
                self.error = Some(e);
                false
            }
        }
    }
}

/// BRepGProp_TFunction
struct TFunction<'a> {
    surface: &'a GFace,
    u_function: UFunction<'a>,
    u_min: f64,
    tolerance: f64,
    tol_reached: f64,
    err_reached: f64,
    abs_error: f64,
    value_type: ValueType,
    is_by_point: bool,
    nb_pnt_outer: i32,
    error: Option<Error>,
}

impl TFunction<'_> {
    fn init(&mut self) {
        self.tol_reached = 0.;
        self.err_reached = 0.;
        self.abs_error = 0.;
    }
    fn set_nb_kronrod_points(&mut self, n: i32) {
        self.nb_pnt_outer = if n % 2 == 0 { n + 1 } else { n };
    }
    fn set_value_type(&mut self, t: ValueType) {
        self.value_type = t;
        self.u_function.value_type = t;
    }

    fn eval(&mut self, x: f64) -> Result<Option<f64>> {
        let tol_u = 1.0e-9;
        let (p2d, v2d) = self.surface.d12d(x)?;
        let u_max = p2d.x();
        if u_max - self.u_min < tol_u {
            return Ok(Some(0.));
        }
        let u_knots = self.surface.get_u_knots(self.u_min, u_max)?;
        self.u_function.v_param = p2d.y();
        let mut coeff = v2d.y();
        let tol = self.tolerance;
        match self.value_type {
            ValueType::Mass => {
                if self.is_by_point {
                    coeff /= 3.;
                }
            }
            ValueType::CenterMassX | ValueType::CenterMassY | ValueType::CenterMassZ => {
                if self.is_by_point {
                    coeff *= 0.25;
                }
            }
            _ => {
                if self.is_by_point {
                    coeff *= 0.2;
                }
            }
        }
        let abs_coeff = coeff.abs();
        if abs_coeff <= precision::angular() {
            return Ok(Some(0.));
        }
        let iu = u_knots.len();
        let max_iter = 1000;
        let mut local_err = 0.;
        let mut f = 0.;
        let nb_start =
            (self.surface.u_integration_order() / (u_knots.len() as i32 - 1) + 1).clamp(5, 15);
        let mut i = 0;
        while i + 1 < iu {
            let u1 = u_knots[i];
            i += 1;
            let u2 = u_knots[i];
            if u2 - u1 < tol_u {
                continue;
            }
            let mut integral = KronrodSingleIntegration::default();
            integral.perform_adaptive(&mut self.u_function, u1, u2, nb_start, tol, max_iter);
            if let Some(e) = self.u_function.error.take() {
                return Err(e);
            }
            if !integral.is_done() {
                return Ok(None);
            }
            f += integral
                .value()
                .map_err(|_| Error::NotDone("math_KronrodSingleIntegration"))?;
            local_err += integral
                .absolut_error()
                .map_err(|_| Error::NotDone("math_KronrodSingleIntegration"))?;
        }
        f *= coeff;
        local_err *= abs_coeff;
        self.abs_error = dmax(self.abs_error, local_err);
        self.tol_reached += local_err;
        if f.abs() > epsilon(1.) {
            local_err /= f.abs();
        }
        self.err_reached = dmax(self.err_reached, local_err);
        Ok(Some(f))
    }
}

impl Function for TFunction<'_> {
    fn value(&mut self, x: f64, f: &mut f64) -> bool {
        match self.eval(x) {
            Ok(Some(v)) => {
                *f = v;
                true
            }
            Ok(None) => false,
            Err(e) => {
                self.error = Some(e);
                false
            }
        }
    }
}

#[inline]
fn dmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// The reference of the volume (BRepGProp_VinertGK's Perform overloads).
#[derive(Clone, Copy, Debug)]
pub enum GkRef {
    /// No reference: the location itself.
    Location,
    /// By point.
    Point(Pnt),
    /// By plane.
    Plane(occt_gp::Pln),
}

/// BRepGProp_VinertGK
#[derive(Clone, Copy, Debug, Default)]
pub struct VinertGK {
    pub props: GProps,
    error_reached: f64,
    absolut_error: f64,
}

impl VinertGK {
    pub fn new(loc: Pnt) -> VinertGK {
        VinertGK {
            props: GProps::new(loc),
            error_reached: 0.,
            absolut_error: 0.,
        }
    }
    /// SetLocation
    pub fn set_location(&mut self, loc: Pnt) {
        self.props.loc = loc;
    }
    /// GetErrorReached
    pub fn error_reached(&self) -> f64 {
        self.error_reached
    }
    /// GetAbsolutError
    pub fn absolut_error(&self) -> f64 {
        self.absolut_error
    }

    /// Perform(Surface[, Domain][, Point | Plane], Tolerance, CGFlag, IFlag): returns the absolute error, or -1
    /// when the integration fails.
    pub fn perform(
        &mut self,
        s: &mut GFace,
        d: Option<&mut Domain>,
        r: GkRef,
        tol: f64,
        cg_flag: bool,
        i_flag: bool,
    ) -> Result<f64> {
        let loc = self.props.loc;
        let (coeffs, by_point) = match r {
            GkRef::Location => ([0.0; 4], true),
            GkRef::Point(p) => {
                let x = p.xyz() - loc.xyz();
                ([x.x, x.y, x.z, 0.], true)
            }
            GkRef::Plane(pln) => {
                let (a, b, c, dd) = pln.coefficients();
                let dd = -dd - a * loc.x() - b * loc.y() - c * loc.z();
                ([a, b, c, dd], false)
            }
        };
        self.private_perform(s, d, by_point, &coeffs, tol, cg_flag, i_flag)
    }

    #[allow(clippy::too_many_arguments)]
    fn private_perform(
        &mut self,
        surf: &mut GFace,
        mut dom: Option<&mut Domain>,
        is_by_point: bool,
        coeffs: &[f64],
        tolerance: f64,
        cg_flag: bool,
        i_flag: bool,
    ) -> Result<f64> {
        let t_tol = 1.0e-9;
        let mut nb_curves = 0;
        match &mut dom {
            None => nb_curves = 1,
            Some(d) => {
                d.init();
                while d.more() {
                    nb_curves += 1;
                    d.next();
                }
            }
        }
        if nb_curves == 0 {
            self.error_reached = -1.;
            return Ok(self.error_reached);
        }
        let crv_tol = 0.1 * tolerance;
        let max_iter = 1000;
        const NB_VAL: usize = 10;
        let mut value = [0.0f64; NB_VAL];
        let mut tol_reached = [0.0f64; NB_VAL];
        let mut cflags = [false; NB_VAL];
        cflags[0] = true;
        if cg_flag || i_flag {
            cflags[1..4].fill(true);
        }
        if i_flag {
            cflags[4..10].fill(true);
        }
        let (u_min, _u_max, _, _) = surf.bounds();
        let mut is_more = match &mut dom {
            None => true,
            Some(d) => {
                d.init();
                d.more()
            }
        };
        while is_more {
            match &mut dom {
                None => surf.load_iso(false, IsoType::IsoU),
                Some(d) => {
                    // OCCT ignores the result of Load(edge) here.
                    let _ = surf.load_edge(&d.value());
                }
            }
            let t_min = surf.first_parameter();
            let t_max = surf.last_parameter();
            let t_knots = surf.get_t_knots(t_min, t_max);
            let surf_ref: &GFace = surf;
            let mut tf = TFunction {
                surface: surf_ref,
                u_function: UFunction {
                    surface: surf_ref,
                    vertex: self.props.loc,
                    coeffs,
                    v_param: 0.,
                    value_type: ValueType::Mass,
                    is_by_point,
                    error: None,
                },
                u_min,
                tolerance: crv_tol,
                tol_reached: 0.,
                err_reached: 0.,
                abs_error: 0.,
                value_type: ValueType::Mass,
                is_by_point,
                nb_pnt_outer: 3,
                error: None,
            };
            let iu = t_knots.len();
            let nb_t_intervals = t_knots.len() as i32 - 1;
            let tol_span = 0.9 * tolerance;
            let nb_pnts = (surf_ref.integration_order() / nb_t_intervals + 1).clamp(5, 15);
            let mut local_value = [0.0f64; NB_VAL];
            let mut local_tol = [0.0f64; NB_VAL];
            for k in 0..NB_VAL {
                if !cflags[k] {
                    continue;
                }
                let vt = match k {
                    0 => ValueType::Mass,
                    1 => ValueType::CenterMassX,
                    2 => ValueType::CenterMassY,
                    3 => ValueType::CenterMassZ,
                    4 => ValueType::InertiaXX,
                    5 => ValueType::InertiaYY,
                    6 => ValueType::InertiaZZ,
                    7 => ValueType::InertiaXY,
                    8 => ValueType::InertiaXZ,
                    _ => ValueType::InertiaYZ,
                };
                tf.set_value_type(vt);
                let mut i = 0;
                while i + 1 < iu {
                    let t1 = t_knots[i];
                    i += 1;
                    let t2 = t_knots[i];
                    if t2 - t1 < t_tol {
                        continue;
                    }
                    tf.set_nb_kronrod_points(nb_pnts);
                    tf.init();
                    tf.tolerance = crv_tol / (t2 - t1);
                    let mut integral = KronrodSingleIntegration::default();
                    integral.perform_adaptive(&mut tf, t1, t2, nb_pnts, tol_span, max_iter);
                    if let Some(e) = tf.error.take() {
                        return Err(e);
                    }
                    if !integral.is_done() {
                        self.error_reached = -1.;
                        return Ok(self.error_reached);
                    }
                    local_value[k] += integral
                        .value()
                        .map_err(|_| Error::NotDone("math_KronrodSingleIntegration"))?;
                    let err1 = tf.abs_error * (t2 - t1);
                    local_tol[k] += integral
                        .absolut_error()
                        .map_err(|_| Error::NotDone("math_KronrodSingleIntegration"))?
                        + err1;
                }
                value[k] += local_value[k];
                tol_reached[k] += local_tol[k];
            }
            is_more = match &mut dom {
                None => false,
                Some(d) => {
                    d.next();
                    d.more()
                }
            };
        }
        self.props.dim = value[0];
        self.error_reached = tol_reached[0];
        self.absolut_error = self.error_reached;
        let abs_dim = self.props.dim.abs();
        let vol_tol = epsilon(self.absolut_error);
        if abs_dim >= vol_tol {
            self.error_reached /= abs_dim;
        }
        if cg_flag || i_flag {
            if abs_dim >= vol_tol {
                let dim = self.props.dim;
                if is_by_point {
                    value[1] = coeffs[0] + value[1] / dim;
                    value[2] = coeffs[1] + value[2] / dim;
                    value[3] = coeffs[2] + value[3] / dim;
                } else {
                    value[1] /= dim;
                    value[2] /= dim;
                    value[3] /= dim;
                }
            } else {
                value[1] = 0.;
                value[2] = 0.;
                value[3] = 0.;
                self.props.dim = 0.;
            }
            self.props.g = Pnt::new(value[1], value[2], value[3]);
        }
        if i_flag {
            self.props.inertia = Mat::from_cols(
                XYZ::new(value[4], value[7], value[8]),
                XYZ::new(value[7], value[5], value[9]),
                XYZ::new(value[8], value[9], value[6]),
            );
        }
        Ok(self.absolut_error)
    }
}
