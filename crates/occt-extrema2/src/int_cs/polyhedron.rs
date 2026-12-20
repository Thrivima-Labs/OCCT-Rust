//! IntCurveSurface_ThePolyhedronOfHInter (IntCurveSurface_PolyhedronUtils.pxx): a surface sampled on a
//! (nbdeltaU + 1) x (nbdeltaV + 1) grid through GeomGridEval, split into 2 nbdeltaU nbdeltaV triangles, with
//! its deflection, per-triangle boxes and border deflection.

use occt_bnd::BndBox;
use occt_brepadaptor::SurfaceAdaptor;
use occt_gp::{Pnt, Vec3, XYZ};

use crate::grid_eval::surface_grid;
use crate::{Error, Result};

const THE_MIN_EDGE_LENGTH_SQUARED: f64 = 1e-15;
/// RealFirst()
const REAL_FIRST: f64 = -f64::MAX;

/// IntCurveSurface_ThePolyhedronOfHInter. Points are numbered from 1, as in OCCT.
#[derive(Clone, Debug)]
pub struct Polyhedron {
    nbdu: i32,
    nbdv: i32,
    pnts: Vec<Pnt>,
    us: Vec<f64>,
    vs: Vec<f64>,
    on_bounds: Vec<bool>,
    bnd: BndBox,
    deflection: f64,
    border_deflection: f64,
    components: Vec<BndBox>,
}

/// ComputeBorderDeflection
fn border_deflection(s: &SurfaceAdaptor, par: f64, pmin: f64, pmax: f64, u_iso: bool, nb: i32) -> Result<f64> {
    if nb <= 0 {
        return Ok(0.0);
    }
    let delta = (pmax - pmin) / nb as f64;
    let n = (2 * nb + 1) as usize;
    let mut vary = vec![0.0; n];
    for i in 0..=nb {
        vary[(2 * i) as usize] = pmin + i as f64 * delta;
        if i < nb {
            vary[(2 * i + 1) as usize] = pmin + (i as f64 + 0.5) * delta;
        }
    }
    let fixed = [par];
    let g = if u_iso { surface_grid(s, &fixed, &vary)? } else { surface_grid(s, &vary, &fixed)? };
    let at = |k: usize| if u_iso { g.value(1, k) } else { g.value(k, 1) };
    let mut defl = REAL_FIRST;
    for i in 0..nb as usize {
        let p1 = at(2 * i + 1).xyz();
        let p2 = at(2 * i + 3).xyz();
        let pm = at(2 * i + 2).xyz();
        let mid = (p2 + p1).divided(2.0);
        let d = (mid - pm).modulus();
        if d > defl {
            defl = d;
        }
    }
    Ok(defl)
}

fn deflection_with_center(p1: &Pnt, p2: &Pnt, p3: &Pnt, c: &Pnt) -> f64 {
    if p1.square_distance(p2) <= THE_MIN_EDGE_LENGTH_SQUARED
        || p1.square_distance(p3) <= THE_MIN_EDGE_LENGTH_SQUARED
        || p2.square_distance(p3) <= THE_MIN_EDGE_LENGTH_SQUARED
    {
        return 0.0;
    }
    let x1 = p2.xyz() - p1.xyz();
    let x2 = p3.xyz() - p2.xyz();
    let x3 = p1.xyz() - p3.xyz();
    let mut n = Vec3(x1.crossed(x2) + x2.crossed(x3) + x3.crossed(x1));
    let len = n.magnitude();
    if len < occt_gp::gp::resolution() {
        return 0.0;
    }
    n.divide(len);
    Vec3::from_points(p1, c).dot(&n).abs()
}

impl Polyhedron {
    fn alloc(nbdu: i32, nbdv: i32) -> Polyhedron {
        let t = ((nbdu + 1) * (nbdv + 1) + 1) as usize;
        Polyhedron {
            nbdu,
            nbdv,
            pnts: vec![Pnt::default(); t],
            us: vec![0.0; t],
            vs: vec![0.0; t],
            on_bounds: vec![false; t],
            bnd: BndBox::default(),
            deflection: occt_math::epsilon(100.0),
            border_deflection: 0.0,
            components: Vec::new(),
        }
    }

    /// IntCurveSurface_ThePolyhedronOfHInter(Surface, nbdU, nbdV, U1, V1, U2, V2): Init (InitUniform).
    pub fn new(s: &SurfaceAdaptor, nbdu: i32, nbdv: i32, u0: f64, v0: f64, u1: f64, v1: f64) -> Result<Polyhedron> {
        let mut me = Self::alloc(if nbdu < 3 { 3 } else { nbdu }, if nbdv < 3 { 3 } else { nbdv });
        let du = (u1 - u0) / me.nbdu as f64;
        let dv = (v1 - v0) / me.nbdv as f64;
        let up: Vec<f64> = (0..=me.nbdu).map(|i| u0 + i as f64 * du).collect();
        let vp: Vec<f64> = (0..=me.nbdv).map(|j| v0 + j as f64 * dv).collect();
        me.fill(s, &up, &vp)?;
        me.finish(s, u0, v0, u1, v1)?;
        Ok(me)
    }

    /// IntCurveSurface_ThePolyhedronOfHInter(Surface, Upars, Vpars): Init (InitWithParams).
    pub fn with_params(s: &SurfaceAdaptor, upars: &[f64], vpars: &[f64]) -> Result<Polyhedron> {
        if upars.len() < 2 || vpars.len() < 2 {
            return Err(Error::OutOfRange("IntCurveSurface_ThePolyhedronOfHInter: fewer than two parameters"));
        }
        let mut me = Self::alloc(upars.len() as i32 - 1, vpars.len() as i32 - 1);
        me.fill(s, upars, vpars)?;
        me.finish(s, upars[0], vpars[0], upars[upars.len() - 1], vpars[vpars.len() - 1])?;
        Ok(me)
    }

    fn fill(&mut self, s: &SurfaceAdaptor, up: &[f64], vp: &[f64]) -> Result<()> {
        let g = surface_grid(s, up, vp)?;
        let mut index = 1;
        for i1 in 0..=self.nbdu {
            for i2 in 0..=self.nbdv {
                let tp = g.value(i1 as usize + 1, i2 as usize + 1);
                self.pnts[index] = tp;
                self.us[index] = up[i1 as usize];
                self.vs[index] = vp[i2 as usize];
                self.on_bounds[index] = i1 == 0 || i1 == self.nbdu || i2 == 0 || i2 == self.nbdv;
                self.bnd.add_pnt(&tp);
                index += 1;
            }
        }
        Ok(())
    }

    fn finish(&mut self, s: &SurfaceAdaptor, u0: f64, v0: f64, u1: f64, v1: f64) -> Result<()> {
        // ComputeMaxDeflection
        let mut tol = 0.0;
        for i in 1..=self.nb_triangles() {
            let (i1, i2, i3) = self.triangle(i);
            let (p1, p2, p3) = (self.point(i1), self.point(i2), self.point(i3));
            let uc = (self.us[i1 as usize] + self.us[i2 as usize] + self.us[i3 as usize]) / 3.0;
            let vc = (self.vs[i1 as usize] + self.vs[i2 as usize] + self.vs[i3 as usize]) / 3.0;
            let c = s.d0(uc, vc)?;
            let t1 = deflection_with_center(&p1, &p2, &p3, &c);
            if t1 > tol {
                tol = t1;
            }
        }
        // DeflectionOverEstimation(tol * 1.2): SetDeflectionOverEstimation
        let flec = tol * 1.2;
        const THE_MIN_DEFLECTION: f64 = 0.0001;
        if flec < THE_MIN_DEFLECTION {
            self.deflection = THE_MIN_DEFLECTION;
            self.bnd.enlarge(THE_MIN_DEFLECTION);
        } else {
            self.deflection = flec;
            self.bnd.enlarge(flec);
        }
        // FillBounding
        let nt = self.nb_triangles();
        self.components = Vec::with_capacity(nt as usize);
        for i in 1..=nt {
            let (a, b, c) = self.triangle(i);
            let (p1, p2, p3) = (self.point(a), self.point(b), self.point(c));
            let mut bx = BndBox::default();
            if p1.square_distance(&p2) > THE_MIN_EDGE_LENGTH_SQUARED
                && p1.square_distance(&p3) > THE_MIN_EDGE_LENGTH_SQUARED
                && p2.square_distance(&p3) > THE_MIN_EDGE_LENGTH_SQUARED
            {
                bx.add_pnt(&p1);
                bx.add_pnt(&p2);
                bx.add_pnt(&p3);
                bx.enlarge(self.deflection);
            }
            bx.enlarge(self.deflection);
            self.components.push(bx);
        }
        // ComputeMaxBorderDeflection
        let mut m = REAL_FIRST;
        for d in [
            border_deflection(s, u0, v0, v1, true, self.nbdv)?,
            border_deflection(s, u1, v0, v1, true, self.nbdv)?,
            border_deflection(s, v0, u0, u1, false, self.nbdu)?,
            border_deflection(s, v1, u0, u1, false, self.nbdu)?,
        ] {
            if d > m {
                m = d;
            }
        }
        self.border_deflection = m;
        Ok(())
    }

    pub fn size(&self) -> (i32, i32) {
        (self.nbdu, self.nbdv)
    }
    pub fn nb_triangles(&self) -> i32 {
        self.nbdu * self.nbdv * 2
    }
    pub fn nb_points(&self) -> i32 {
        (self.nbdu + 1) * (self.nbdv + 1)
    }
    pub fn bounding(&self) -> &BndBox {
        &self.bnd
    }
    pub fn components_bounding(&self) -> &[BndBox] {
        &self.components
    }
    pub fn deflection_over_estimation(&self) -> f64 {
        self.deflection
    }
    pub fn border_deflection(&self) -> f64 {
        self.border_deflection
    }
    /// Triangle(Index) -> (P1, P2, P3)
    pub fn triangle(&self, index: i32) -> (i32, i32, i32) {
        let nv = self.nbdv;
        let line = 1 + ((index - 1) / (nv * 2));
        let colon = 1 + ((index - 1) % (nv * 2));
        let colpnt = (colon + 1) / 2;
        let p1 = (line - 1) * (nv + 1) + colpnt;
        let p2 = line * (nv + 1) + colpnt + ((colon - 1) % 2);
        let p3 = (line - 1 + (colon % 2)) * (nv + 1) + colpnt + 1;
        (p1, p2, p3)
    }
    pub fn point(&self, i: i32) -> Pnt {
        self.pnts[i as usize]
    }
    /// Parameters(Index) -> (U, V)
    pub fn parameters(&self, i: i32) -> (f64, f64) {
        (self.us[i as usize], self.vs[i as usize])
    }
    /// IsOnBound(Index1, Index2)
    pub fn is_on_bound(&self, i1: i32, i2: i32) -> bool {
        let diff = (i1 - i2).abs();
        if diff != 1 && diff != self.nbdv + 1 {
            return false;
        }
        for i in 0..=self.nbdu {
            if i1 == 1 + i * (self.nbdv + 1) && i2 == i1 - 1 {
                return false;
            }
            if i1 == (1 + i) * (self.nbdv + 1) && i2 == i1 + 1 {
                return false;
            }
        }
        self.on_bounds[i1 as usize] && self.on_bounds[i2 as usize]
    }
    /// PlaneEquation(Triang): the polyhedron's own, with the short-edge test.
    pub fn plane_equation(&self, tri: i32) -> (XYZ, f64) {
        let (a, b, c) = self.triangle(tri);
        let (p1, p2, p3) = (self.point(a), self.point(b), self.point(c));
        let v1 = p2.xyz() - p1.xyz();
        let v2 = p3.xyz() - p2.xyz();
        let v3 = p1.xyz() - p3.xyz();
        if v1.square_modulus() <= THE_MIN_EDGE_LENGTH_SQUARED
            || v2.square_modulus() <= THE_MIN_EDGE_LENGTH_SQUARED
            || v3.square_modulus() <= THE_MIN_EDGE_LENGTH_SQUARED
        {
            return (XYZ::new(1.0, 0.0, 0.0), 0.0);
        }
        let mut n = v1.crossed(v2) + v2.crossed(v3) + v3.crossed(v1);
        let len = n.modulus();
        if len < occt_gp::gp::resolution() {
            (n, 0.0)
        } else {
            n = n.divided(len);
            (n, n.dot(p1.xyz()))
        }
    }
}
