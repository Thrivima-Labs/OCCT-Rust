//! GeomAPI_Interpolate and Geom2dAPI_Interpolate (TKGeomAlgo/GeomAPI/GeomAPI_Interpolate.cxx,
//! Geom2dAPI/Geom2dAPI_Interpolate.cxx). The two files differ only in the dimension; they are ported once over
//! `[f64; D]` and instantiated for 3 (`GeomApiInterpolate`) and 2 (`Geom2dApiInterpolate`).
//!
//! Indexing: OCCT's arrays are 1-based here; the port keeps points, tangents and flags 0-based internally and
//! converts every index OCCT uses.

use crate::error::{Error, Result};
use crate::plib_ext::eval_lagrange;
use occt_geom::geom2d::BSplineCurve2d;
use occt_geom::BSplineCurve;
use occt_gp::precision::REAL_SMALL;
use occt_gp::{Pnt, Pnt2d, Vec2d, Vec3};

#[inline]
fn sq_dist<const D: usize>(a: &[f64; D], b: &[f64; D]) -> f64 {
    let mut s = 0.0;
    for k in 0..D {
        let d = a[k] - b[k];
        if k == 0 {
            s = d * d;
        } else {
            s += d * d;
        }
    }
    s
}
#[inline]
fn sq_mag<const D: usize>(a: &[f64; D]) -> f64 {
    let mut s = a[0] * a[0];
    for k in 1..D {
        s += a[k] * a[k];
    }
    s
}

fn check_points<const D: usize>(p: &[[f64; D]], tol: f64) -> bool {
    let t2 = tol * tol;
    let mut result = true;
    let mut ii = 0;
    while result && ii + 1 < p.len() {
        result = sq_dist(&p[ii], &p[ii + 1]) >= t2;
        ii += 1;
    }
    result
}

fn check_tangents<const D: usize>(t: &[[f64; D]], flags: &[bool], tol: f64) -> bool {
    let t2 = tol * tol;
    let mut result = true;
    let mut ii = 0;
    while result && ii < t.len() {
        if flags[ii] {
            result = sq_mag(&t[ii]) >= t2;
        }
        ii += 1;
    }
    result
}

fn check_parameters(p: &[f64]) -> bool {
    let mut result = true;
    let mut ii = 0;
    while result && ii + 1 < p.len() {
        result = p[ii + 1] - p[ii] >= REAL_SMALL;
        ii += 1;
    }
    result
}

fn build_parameters<const D: usize>(periodic: bool, p: &[[f64; D]]) -> Vec<f64> {
    let n = p.len() + periodic as usize;
    let mut par = vec![0.0; n];
    // OCCT reads ParametersPtr->Value(ii) with the point index ii: the same slot when the points start at 1.
    let mut ii = 0;
    while ii + 1 < p.len() {
        let d = sq_dist(&p[ii], &p[ii + 1]).sqrt();
        par[ii + 1] = par[ii] + d;
        ii += 1;
    }
    if periodic {
        let d = sq_dist(&p[p.len() - 1], &p[0]).sqrt();
        par[ii + 1] = par[ii] + d;
    }
    par
}

fn flat<const D: usize>(p: &[[f64; D]]) -> Vec<f64> {
    p.iter().flat_map(|x| x.iter().copied()).collect()
}

fn lagrange_d1<const D: usize>(at: f64, degree: i32, pts: &[f64], pars: &[f64]) -> [f64; D] {
    // eval_result[2][D] is uninitialised in OCCT; a coincident parameter (return code 1) leaves it so. Inputs
    // that pass CheckPoints with a positive tolerance never get there.
    let mut res = [[0.0f64; D]; 2];
    let flatres = res.as_flattened_mut();
    eval_lagrange(at, 1, degree, D, pts, pars, flatres);
    res[1]
}

fn build_periodic_tangent<const D: usize>(p: &[[f64; D]], t: &mut [[f64; D]], flags: &mut [bool], par: &[f64]) -> Result<()> {
    if p.len() < 3 {
        return Err(Error::Construction("GeomAPI_Interpolate: BuildPeriodicTangent"));
    }
    if !flags[0] {
        let degree = if p.len() == 3 { 2 } else { 3 };
        flags[0] = true;
        let fp = flat(p);
        t[0] = lagrange_d1::<D>(par[0], degree, &fp, par);
    }
    Ok(())
}

fn build_tangents<const D: usize>(p: &[[f64; D]], t: &mut [[f64; D]], flags: &mut [bool], par: &[f64]) -> Result<()> {
    if p.len() < 3 {
        return Err(Error::Construction("GeomAPI_Interpolate: BuildTangents"));
    }
    let degree: i32 = if p.len() == 3 { 2 } else { 3 };
    let fp = flat(p);
    if !flags[0] {
        flags[0] = true;
        t[0] = lagrange_d1::<D>(par[0], degree, &fp, par);
    }
    let last = flags.len() - 1;
    if !flags[last] {
        let s = p.len() - 1 - degree as usize;
        let ps = par.len() - 1 - degree as usize;
        flags[last] = true;
        let tl = lagrange_d1::<D>(par[par.len() - 1], degree, &fp[s * D..], &par[ps..]);
        let tlast = t.len() - 1;
        t[tlast] = tl;
    }
    Ok(())
}

fn scale_tangents<const D: usize>(p: &[[f64; D]], t: &mut [[f64; D]], flags: &[bool], par: &[f64]) {
    let num_points = p.len();
    let degree: i32 = if num_points == 2 {
        1
    } else if num_points >= 3 {
        2
    } else {
        0
    };
    let fp = flat(p);
    let mut index = 0usize; // PointsArray.Lower()
    for ii in 0..flags.len() {
        if flags[ii] {
            let mut res = [[0.0f64; D]; 2];
            eval_lagrange(par[ii], 1, degree, D, &fp[index * D..], &par[index..], res.as_flattened_mut());
            let mut v0 = 0.0e0;
            let mut v1 = 0.0e0;
            for jj in 0..D {
                v0 += t[ii][jj].abs();
                v1 += res[1][jj].abs();
            }
            let ratio = v1 / v0;
            let mut a = [0.0; D];
            for jj in 0..D {
                a[jj] = ratio * t[ii][jj];
            }
            t[ii] = a;
            if ii != 0 {
                index += 1;
            }
            let lim = (num_points - 1) as i64 - degree as i64;
            if index as i64 > lim {
                index = lim as usize;
            }
        }
    }
}

/// The resulting B-spline before it becomes a Geom curve.
#[derive(Clone, Debug)]
pub struct InterpResult<const D: usize> {
    pub poles: Vec<[f64; D]>,
    pub knots: Vec<f64>,
    pub mults: Vec<i32>,
    pub degree: i32,
    pub periodic: bool,
}

/// The dimension-generic body of GeomAPI_Interpolate / Geom2dAPI_Interpolate.
#[derive(Clone, Debug)]
pub struct Interpolator<const D: usize> {
    tolerance: f64,
    points: Vec<[f64; D]>,
    parameters: Vec<f64>,
    periodic: bool,
    tangents: Vec<[f64; D]>,
    tangent_flags: Vec<bool>,
    tangent_request: bool,
    result: Option<InterpResult<D>>,
}

impl<const D: usize> Interpolator<D> {
    /// The constructor with chord-length parameters.
    pub fn new(points: &[[f64; D]], periodic: bool, tolerance: f64) -> Result<Self> {
        let result = check_points(points, tolerance);
        if !result {
            return Err(Error::Construction("GeomAPI_Interpolate"));
        }
        let parameters = build_parameters(periodic, points);
        Ok(Self::make(points, parameters, periodic, tolerance))
    }

    /// The constructor with given parameters (one more when periodic).
    pub fn with_parameters(points: &[[f64; D]], parameters: &[f64], periodic: bool, tolerance: f64) -> Result<Self> {
        let result = check_points(points, tolerance);
        if periodic && points.len() + 1 != parameters.len() {
            return Err(Error::Construction("GeomAPI_Interpolate"));
        }
        if !result {
            return Err(Error::Construction("GeomAPI_Interpolate"));
        }
        if !check_parameters(parameters) {
            return Err(Error::Construction("GeomAPI_Interpolate"));
        }
        Ok(Self::make(points, parameters.to_vec(), periodic, tolerance))
    }

    fn make(points: &[[f64; D]], parameters: Vec<f64>, periodic: bool, tolerance: f64) -> Self {
        Interpolator {
            tolerance,
            points: points.to_vec(),
            parameters,
            periodic,
            tangents: vec![[0.0; D]; points.len()],
            tangent_flags: vec![false; points.len()],
            tangent_request: false,
            result: None,
        }
    }

    /// Load(Tangents, TangentFlags, Scale).
    pub fn load(&mut self, tangents: &[[f64; D]], flags: &[bool], scale: bool) -> Result<()> {
        self.tangent_request = true;
        self.tangent_flags = flags.to_vec();
        if tangents.len() != self.points.len() || flags.len() != self.points.len() {
            return Err(Error::Construction("GeomAPI_Interpolate::Load"));
        }
        if check_tangents(tangents, flags, self.tolerance) {
            self.tangents = tangents.to_vec();
            if scale {
                scale_tangents(&self.points, &mut self.tangents, flags, &self.parameters);
            }
            Ok(())
        } else {
            Err(Error::Construction("GeomAPI_Interpolate::Load"))
        }
    }

    /// Load(InitialTangent, FinalTangent, Scale).
    pub fn load_ends(&mut self, initial: [f64; D], fin: [f64; D], scale: bool) -> Result<()> {
        self.tangent_request = true;
        let n = self.points.len();
        self.tangent_flags[0] = true;
        self.tangent_flags[n - 1] = true;
        self.tangents[0] = initial;
        self.tangents[n - 1] = fin;
        if !check_tangents(&self.tangents, &self.tangent_flags, self.tolerance) {
            return Err(Error::Construction("GeomAPI_Interpolate::Load"));
        }
        if scale {
            scale_tangents(&self.points, &mut self.tangents, &self.tangent_flags, &self.parameters);
        }
        Ok(())
    }

    pub fn parameters(&self) -> &[f64] {
        &self.parameters
    }
    pub fn tangents(&self) -> &[[f64; D]] {
        &self.tangents
    }
    pub fn is_done(&self) -> bool {
        self.result.is_some()
    }
    pub fn result(&self) -> Option<&InterpResult<D>> {
        self.result.as_ref()
    }

    /// Perform. OCCT's exceptions (BSplCLib::Interpolate, the B-spline constructor, BuildTangents with fewer
    /// than 3 points) become `Err`.
    pub fn perform(&mut self) -> Result<()> {
        if self.periodic {
            self.perform_periodic()
        } else {
            self.perform_non_periodic()
        }
    }

    fn perform_periodic(&mut self) -> Result<()> {
        let num_points = self.points.len();
        let mp = &self.parameters;
        let period = mp[mp.len() - 1] - mp[0];
        let mut num_poles = num_points + 1;
        if num_points == 2 && !self.tangent_request {
            let degree = 1;
            let mults = vec![1; num_poles];
            check_bspline(&self.points, &self.parameters, &mults, degree, true)?;
            self.result = Some(InterpResult { poles: self.points.clone(), knots: self.parameters.clone(), mults, degree, periodic: true });
            return Ok(());
        }
        let num_distinct_knots = num_points + 1;
        let half_order = 2usize;
        let degree = 3i32;
        num_poles += 2;
        if self.tangent_request {
            for ii in 1..self.tangent_flags.len() {
                if self.tangent_flags[ii] {
                    num_poles += 1;
                }
            }
        }
        // 1-based arrays as in OCCT (slot 0 unused).
        let mut parameters = vec![0.0f64; num_poles + 1];
        let mut flatknots = vec![0.0f64; num_poles + degree as usize + 2];
        let mut mults = vec![0i32; num_distinct_knots + 1];
        let mut contact = vec![0i32; num_poles + 1];
        let mut poles = vec![[0.0f64; D]; num_poles + 1];
        let pu = mp.len(); // myParameters 1-based Upper
        let pv = |i: usize| mp[i - 1];
        for ii in 1..=half_order {
            flatknots[ii] = pv(pu - 1) - period;
            flatknots[ii + half_order] = pv(1);
            flatknots[num_poles + ii] = pv(pu);
            flatknots[num_poles + half_order + ii] = pv(half_order) + period;
        }
        for ii in 2..num_distinct_knots {
            mults[ii] = 1;
        }
        mults[1] = half_order as i32;
        mults[num_distinct_knots] = half_order as i32;
        if num_points >= 3 {
            build_periodic_tangent(&self.points, &mut self.tangents, &mut self.tangent_flags, &self.parameters)?;
        }
        let mp = &self.parameters;
        let pv = |i: usize| mp[i - 1];
        contact[2] = 1;
        parameters[1] = pv(1);
        parameters[2] = pv(1);
        poles[1] = self.points[0];
        poles[2] = self.tangents[0];
        let mut mult_index = 2usize;
        let mut index = 3usize;
        let mut index1 = degree as usize + 2;
        if self.tangent_request {
            for ii in 2..=self.tangent_flags.len() {
                parameters[index] = pv(ii);
                flatknots[index1] = pv(ii);
                poles[index] = self.points[ii - 1];
                index += 1;
                index1 += 1;
                if self.tangent_flags[ii - 1] {
                    mults[mult_index] += 1;
                    contact[index] = 1;
                    parameters[index] = pv(ii);
                    flatknots[index1] = pv(ii);
                    poles[index] = self.tangents[ii - 1];
                    index += 1;
                    index1 += 1;
                }
                mult_index += 1;
            }
        } else {
            let mut index = degree as usize + 1;
            let mut index1 = 2usize;
            for ii in 1..=mp.len() {
                parameters[index1] = pv(ii);
                flatknots[index] = pv(ii);
                index += 1;
                index1 += 1;
            }
            let mut index = 3usize;
            for ii in 2..=num_points {
                poles[index] = self.points[ii - 1];
                index += 1;
            }
        }
        contact[num_poles - 1] = 1;
        parameters[num_poles - 1] = pv(pu);
        poles[num_poles - 1] = self.tangents[0];
        parameters[num_poles] = pv(pu);
        poles[num_poles] = self.points[0];

        let mut fpoles = flat(&poles[1..]);
        occt_bspl::bsplclib::interpolate(degree, &flatknots[1..], &parameters[1..], &contact[1..], D, &mut fpoles)?;
        let newpoles: Vec<[f64; D]> = fpoles.chunks(D).take(num_poles - 2).map(|c| c.try_into().unwrap()).collect();
        let mults = mults[1..].to_vec();
        check_bspline(&newpoles, &self.parameters, &mults, degree, true)?;
        self.result = Some(InterpResult { poles: newpoles, knots: self.parameters.clone(), mults, degree, periodic: true });
        Ok(())
    }

    fn perform_non_periodic(&mut self) -> Result<()> {
        let num_points = self.points.len();
        let mut num_distinct_knots = num_points;
        let mut num_poles = num_points;
        let degree: i32;
        if num_poles == 2 && !self.tangent_request {
            degree = 1;
        } else if num_poles == 3 && !self.tangent_request {
            degree = 2;
            num_distinct_knots = 2;
        } else {
            degree = 3;
            num_poles += 2;
            if self.tangent_request {
                for ii in 1..self.tangent_flags.len().saturating_sub(1) {
                    if self.tangent_flags[ii] {
                        num_poles += 1;
                    }
                }
            }
        }
        let mut parameters = vec![0.0f64; num_poles + 1];
        let mut flatknots = vec![0.0f64; num_poles + degree as usize + 2];
        let mut mults = vec![0i32; num_distinct_knots + 1];
        let mut knots = vec![0.0f64; num_distinct_knots + 1];
        let mut contact = vec![0i32; num_poles + 1];
        let mut poles = vec![[0.0f64; D]; num_poles + 1];
        let mp = self.parameters.clone();
        let pv = |i: usize| mp[i - 1];
        for ii in 1..=degree as usize + 1 {
            flatknots[ii] = pv(1);
            flatknots[ii + num_poles] = pv(num_points);
        }
        for ii in 2..num_distinct_knots {
            mults[ii] = 1;
        }
        mults[1] = degree + 1;
        mults[num_distinct_knots] = degree + 1;
        match degree {
            1 => {
                let poles = self.points.clone();
                let mults = mults[1..].to_vec();
                check_bspline(&poles, &mp, &mults, degree, false)?;
                self.result = Some(InterpResult { poles, knots: mp.clone(), mults, degree, periodic: false });
            }
            2 => {
                knots[1] = pv(1);
                knots[2] = pv(3);
                let mut fpoles = flat(&self.points);
                occt_bspl::bsplclib::interpolate(degree, &flatknots[1..], &mp, &contact[1..], D, &mut fpoles)?;
                let poles: Vec<[f64; D]> = fpoles.chunks(D).map(|c| c.try_into().unwrap()).collect();
                let knots = knots[1..].to_vec();
                let mults = mults[1..].to_vec();
                check_bspline(&poles, &knots, &mults, degree, false)?;
                self.result = Some(InterpResult { poles, knots, mults, degree, periodic: false });
            }
            _ => {
                if num_points >= 3 {
                    build_tangents(&self.points, &mut self.tangents, &mut self.tangent_flags, &self.parameters)?;
                }
                contact[2] = 1;
                parameters[1] = pv(1);
                parameters[2] = pv(1);
                poles[1] = self.points[0];
                poles[2] = self.tangents[0];
                let mut mult_index = 2usize;
                let mut index = 3usize;
                let mut index1 = 2usize;
                let mut index2 = 2usize;
                let mut index3 = degree as usize + 2;
                if self.tangent_request {
                    for ii in 2..mp.len() {
                        parameters[index] = pv(ii);
                        poles[index] = self.points[index2 - 1];
                        flatknots[index3] = pv(ii);
                        index += 1;
                        index3 += 1;
                        if self.tangent_flags[index1 - 1] {
                            mults[mult_index] += 1;
                            contact[index] = 1;
                            flatknots[index3] = pv(ii);
                            parameters[index] = pv(ii);
                            poles[index] = self.tangents[ii - 1];
                            index += 1;
                            index3 += 1;
                        }
                        mult_index += 1;
                        index1 += 1;
                        index2 += 1;
                    }
                } else {
                    let mut index1 = 2usize;
                    for ii in 1..=mp.len() {
                        parameters[index1] = pv(ii);
                        index1 += 1;
                    }
                    let mut index = 3usize;
                    for ii in 2..num_points {
                        poles[index] = self.points[ii - 1];
                        index += 1;
                    }
                    let mut index = degree as usize + 1;
                    for ii in 1..=mp.len() {
                        flatknots[index] = pv(ii);
                        index += 1;
                    }
                }
                poles[num_poles - 1] = self.tangents[num_points - 1];
                contact[num_poles - 1] = 1;
                parameters[num_poles] = pv(mp.len());
                parameters[num_poles - 1] = pv(mp.len());
                poles[num_poles] = self.points[num_points - 1];
                let mut fpoles = flat(&poles[1..]);
                occt_bspl::bsplclib::interpolate(degree, &flatknots[1..], &parameters[1..], &contact[1..], D, &mut fpoles)?;
                let poles: Vec<[f64; D]> = fpoles.chunks(D).map(|c| c.try_into().unwrap()).collect();
                let mults = mults[1..].to_vec();
                check_bspline(&poles, &mp, &mults, degree, false)?;
                self.result = Some(InterpResult { poles, knots: mp.clone(), mults, degree, periodic: false });
            }
        }
        Ok(())
    }
}

/// The checks of the Geom_BSplineCurve constructor, done by building the 2D or 3D curve in the wrappers; here
/// only the generic part (made concrete by the wrapper's `curve()`), so `perform` fails where OCCT throws.
fn check_bspline<const D: usize>(poles: &[[f64; D]], knots: &[f64], mults: &[i32], degree: i32, periodic: bool) -> Result<()> {
    let p: Vec<Pnt> = poles.iter().map(|c| Pnt::new(c[0], if D > 1 { c[1] } else { 0.0 }, if D > 2 { c[2] } else { 0.0 })).collect();
    BSplineCurve::new(p, knots.to_vec(), mults.to_vec(), degree, periodic)?;
    Ok(())
}

/// GeomAPI_Interpolate.
#[derive(Clone, Debug)]
pub struct GeomApiInterpolate(pub Interpolator<3>);

fn p3(p: &Pnt) -> [f64; 3] {
    [p.x(), p.y(), p.z()]
}
fn v3(v: &Vec3) -> [f64; 3] {
    [v.x(), v.y(), v.z()]
}
fn p2(p: &Pnt2d) -> [f64; 2] {
    [p.x(), p.y()]
}
fn v2(v: &Vec2d) -> [f64; 2] {
    [v.x(), v.y()]
}

impl GeomApiInterpolate {
    pub fn new(points: &[Pnt], periodic: bool, tolerance: f64) -> Result<Self> {
        let p: Vec<_> = points.iter().map(p3).collect();
        Ok(Self(Interpolator::new(&p, periodic, tolerance)?))
    }
    pub fn with_parameters(points: &[Pnt], parameters: &[f64], periodic: bool, tolerance: f64) -> Result<Self> {
        let p: Vec<_> = points.iter().map(p3).collect();
        Ok(Self(Interpolator::with_parameters(&p, parameters, periodic, tolerance)?))
    }
    pub fn load(&mut self, tangents: &[Vec3], flags: &[bool], scale: bool) -> Result<()> {
        let t: Vec<_> = tangents.iter().map(v3).collect();
        self.0.load(&t, flags, scale)
    }
    pub fn load_ends(&mut self, initial: &Vec3, fin: &Vec3, scale: bool) -> Result<()> {
        self.0.load_ends(v3(initial), v3(fin), scale)
    }
    pub fn perform(&mut self) -> Result<()> {
        self.0.perform()
    }
    pub fn is_done(&self) -> bool {
        self.0.is_done()
    }
    /// Curve(): StdFail_NotDone when not done.
    pub fn curve(&self) -> Result<BSplineCurve> {
        let r = self.0.result().ok_or(Error::NotDone("GeomAPI_Interpolate::Curve"))?;
        let p = r.poles.iter().map(|c| Pnt::new(c[0], c[1], c[2])).collect();
        Ok(BSplineCurve::new(p, r.knots.clone(), r.mults.clone(), r.degree, r.periodic)?)
    }
}

/// Geom2dAPI_Interpolate.
#[derive(Clone, Debug)]
pub struct Geom2dApiInterpolate(pub Interpolator<2>);

impl Geom2dApiInterpolate {
    pub fn new(points: &[Pnt2d], periodic: bool, tolerance: f64) -> Result<Self> {
        let p: Vec<_> = points.iter().map(p2).collect();
        Ok(Self(Interpolator::new(&p, periodic, tolerance)?))
    }
    pub fn with_parameters(points: &[Pnt2d], parameters: &[f64], periodic: bool, tolerance: f64) -> Result<Self> {
        let p: Vec<_> = points.iter().map(p2).collect();
        Ok(Self(Interpolator::with_parameters(&p, parameters, periodic, tolerance)?))
    }
    pub fn load(&mut self, tangents: &[Vec2d], flags: &[bool], scale: bool) -> Result<()> {
        let t: Vec<_> = tangents.iter().map(v2).collect();
        self.0.load(&t, flags, scale)
    }
    pub fn load_ends(&mut self, initial: &Vec2d, fin: &Vec2d, scale: bool) -> Result<()> {
        self.0.load_ends(v2(initial), v2(fin), scale)
    }
    pub fn perform(&mut self) -> Result<()> {
        self.0.perform()
    }
    pub fn is_done(&self) -> bool {
        self.0.is_done()
    }
    pub fn curve(&self) -> Result<BSplineCurve2d> {
        let r = self.0.result().ok_or(Error::NotDone("Geom2dAPI_Interpolate::Curve"))?;
        let p = r.poles.iter().map(|c| Pnt2d::new(c[0], c[1])).collect();
        Ok(BSplineCurve2d::new(p, r.knots.clone(), r.mults.clone(), r.degree, r.periodic)?)
    }
}
