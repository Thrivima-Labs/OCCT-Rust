// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/BlendFunc/BlendFunc_ConstRadInv.{hxx,cxx}`.

use occt_brepadaptor::{Curve2dAdaptor, CurveAdaptor, SurfaceAdaptor};
use occt_gp::{Pnt2d, Vec3};
use occt_math::{FunctionSet, FunctionSetWithDerivatives, Matrix, Vector};

use crate::blend::BlendFuncInv;
use crate::blend_func::compute_normal;
use crate::blend_func::corde::set_linear_form_2;

const EPS: f64 = 1.0e-15;

#[inline]
pub(crate) fn set_linear_form_4(
    a1: f64,
    v1: Vec3,
    a2: f64,
    v2: Vec3,
    a3: f64,
    v3: Vec3,
    v4: Vec3,
) -> Vec3 {
    Vec3::new(
        a1 * v1.x() + a2 * v2.x() + a3 * v3.x() + v4.x(),
        a1 * v1.y() + a2 * v2.y() + a3 * v3.y() + v4.y(),
        a1 * v1.z() + a2 * v2.z() + a3 * v3.z() + v4.z(),
    )
}

#[inline]
pub(crate) fn set_linear_form_3(a1: f64, v1: Vec3, a2: f64, v2: Vec3, a3: f64, v3: Vec3) -> Vec3 {
    Vec3::new(
        a1 * v1.x() + a2 * v2.x() + a3 * v3.x(),
        a1 * v1.y() + a2 * v2.y() + a3 * v3.y(),
        a1 * v1.z() + a2 * v2.z() + a3 * v3.z(),
    )
}

/// Port of `BlendFunc_ConstRadInv`.
#[derive(Clone)]
pub struct BlendFuncConstRadInv {
    surf1: SurfaceAdaptor,
    surf2: SurfaceAdaptor,
    curv: CurveAdaptor,
    csurf: Option<Curve2dAdaptor>,
    ray1: f64,
    ray2: f64,
    choix: i32,
    first: bool,
}

impl BlendFuncConstRadInv {
    pub fn new(surf1: SurfaceAdaptor, surf2: SurfaceAdaptor, c: CurveAdaptor) -> Self {
        Self {
            surf1,
            surf2,
            curv: c,
            csurf: None,
            ray1: 0.0,
            ray2: 0.0,
            choix: 0,
            first: false,
        }
    }

    pub fn set(&mut self, r: f64, choix: i32) {
        self.choix = choix;
        match choix {
            1 | 2 => {
                self.ray1 = -r;
                self.ray2 = -r;
            }
            3 | 4 => {
                self.ray1 = r;
                self.ray2 = -r;
            }
            5 | 6 => {
                self.ray1 = r;
                self.ray2 = r;
            }
            7 | 8 => {
                self.ray1 = -r;
                self.ray2 = r;
            }
            _ => {
                self.ray1 = -r;
                self.ray2 = -r;
            }
        }
    }
}

impl FunctionSet for BlendFuncConstRadInv {
    fn nb_variables(&self) -> i32 {
        4
    }
    fn nb_equations(&self) -> i32 {
        4
    }
    fn value(&mut self, x: &Vector, f: &mut Vector) -> bool {
        let cs = self.csurf.as_ref().expect("csurf not set");
        let occt_geom::CurveD1 { p: ptcur, d1: d1cur } = self.curv.d1(x.value(2)).unwrap();
        let nplan = d1cur.normalized().unwrap();
        let the_d = -nplan.xyz().dot(ptcur.xyz());
        let pt2d = cs.value(x.value(1)).unwrap();

        let (pts1, d1u1, d1v1, pts2, d1u2, d1v2) = if self.first {
            let r1 = self.surf1.d1(pt2d.x(), pt2d.y()).unwrap();
            let r2 = self.surf2.d1(x.value(3), x.value(4)).unwrap();
            (r1.p, r1.d1u, r1.d1v, r2.p, r2.d1u, r2.d1v)
        } else {
            let r1 = self.surf1.d1(x.value(3), x.value(4)).unwrap();
            let r2 = self.surf2.d1(pt2d.x(), pt2d.y()).unwrap();
            (r1.p, r1.d1u, r1.d1v, r2.p, r2.d1u, r2.d1v)
        };

        *f.value_mut(1) = (nplan.x() * (pts1.x() + pts2.x())
            + nplan.y() * (pts1.y() + pts2.y())
            + nplan.z() * (pts1.z() + pts2.z()))
            / 2.0
            + the_d;

        let mut ns1 = d1u1.crossed(&d1v1);
        if ns1.magnitude() < EPS {
            let p = if self.first {
                pt2d
            } else {
                Pnt2d::new(x.value(3), x.value(4))
            };
            if let Some(n) = compute_normal(&self.surf1, &p) {
                ns1 = n;
            }
        }
        let mut ns2 = d1u2.crossed(&d1v2);
        if ns2.magnitude() < EPS {
            let p = if !self.first {
                pt2d
            } else {
                Pnt2d::new(x.value(3), x.value(4))
            };
            if let Some(n) = compute_normal(&self.surf2, &p) {
                ns2 = n;
            }
        }

        let mut norm1 = nplan.crossed(&ns1).magnitude();
        let mut norm2 = nplan.crossed(&ns2).magnitude();
        if norm1 < EPS {
            norm1 = 1.0;
        }
        if norm2 < EPS {
            norm2 = 1.0;
        }

        let ns1 = set_linear_form_2(nplan.dot(&ns1) / norm1, nplan, -1.0 / norm1, ns1);
        let ns2 = set_linear_form_2(nplan.dot(&ns2) / norm2, nplan, -1.0 / norm2, ns2);
        let resul = set_linear_form_4(
            self.ray1,
            ns1,
            -1.0,
            Vec3::from_xyz(pts2.xyz()),
            -self.ray2,
            ns2,
            Vec3::from_xyz(pts1.xyz()),
        );
        *f.value_mut(2) = resul.x();
        *f.value_mut(3) = resul.y();
        *f.value_mut(4) = resul.z();
        true
    }
}

impl FunctionSetWithDerivatives for BlendFuncConstRadInv {
    /// Faithful port of `BlendFunc_ConstRadInv::Derivatives` (`BlendFunc_ConstRadInv.cxx:234-252`).
    /// Note OCCT quirk: `Derivatives` uses `theD` (`-nplan.dot(ptcur)`) in `dnplan`, whereas
    /// `Values` (`:449`) uses `-nplan.dot(d2cur)`.
    fn derivatives(&mut self, x: &Vector, d: &mut Matrix) -> bool {
        let mut f = Vector::new(1, 4);
        self.values_impl(x, &mut f, d, true)
    }

    fn values(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix) -> bool {
        self.values_impl(x, f, d, false)
    }
}

impl BlendFuncConstRadInv {
    fn values_impl(&mut self, x: &Vector, f: &mut Vector, d: &mut Matrix, use_deriv_quirk: bool) -> bool {
        let cs = self.csurf.as_ref().expect("csurf not set");
        let occt_geom::CurveD2 { p: ptcur, d1: d1cur, d2: d2cur } = self.curv.d2(x.value(2)).unwrap();
        let normtgcur = d1cur.magnitude();
        let nplan = d1cur.normalized().unwrap();
        let the_d = -nplan.xyz().dot(ptcur.xyz());
        let dn_coeff = if use_deriv_quirk {
            the_d
        } else {
            -nplan.dot(&d2cur)
        };
        let dnplan = set_linear_form_2(dn_coeff, nplan, 1.0, d2cur)
            .divided(normtgcur);

        let occt_geom::Curve2dD1 { p: p2d, d1: v2d } = cs.d1(x.value(1)).unwrap();
        let (pts1, d1u1, d1v1, d2u1, d2v1, d2uv1, pts2, d1u2, d1v2, d2u2, d2v2, d2uv2);
        if self.first {
            let r1 = self.surf1.d2(p2d.x(), p2d.y()).unwrap();
            let r2 = self.surf2.d2(x.value(3), x.value(4)).unwrap();
            pts1 = r1.p; d1u1 = r1.d1u; d1v1 = r1.d1v; d2u1 = r1.d2u; d2v1 = r1.d2v; d2uv1 = r1.d2uv;
            pts2 = r2.p; d1u2 = r2.d1u; d2v2 = r2.d2v; d1v2 = r2.d1v; d2u2 = r2.d2u; d2uv2 = r2.d2uv;
            let temp = set_linear_form_2(v2d.x(), d1u1, v2d.y(), d1v1);
            *d.value_mut(1, 1) = nplan.dot(&temp) / 2.0;
            let temp = Vec3::from_xyz(
                pts1.xyz()
                    .added(pts2.xyz())
                    .multiplied(0.5)
                    .subtracted(ptcur.xyz()),
            );
            *d.value_mut(1, 2) = dnplan.dot(&temp) - normtgcur;
            *d.value_mut(1, 3) = nplan.dot(&d1u2) / 2.0;
            *d.value_mut(1, 4) = nplan.dot(&d1v2) / 2.0;
        } else {
            let r1 = self.surf1.d2(x.value(3), x.value(4)).unwrap();
            let r2 = self.surf2.d2(p2d.x(), p2d.y()).unwrap();
            pts1 = r1.p; d1u1 = r1.d1u; d1v1 = r1.d1v; d2u1 = r1.d2u; d2v1 = r1.d2v; d2uv1 = r1.d2uv;
            pts2 = r2.p; d1u2 = r2.d1u; d2v2 = r2.d2v; d1v2 = r2.d1v; d2u2 = r2.d2u; d2uv2 = r2.d2uv;
            let temp = set_linear_form_2(v2d.x(), d1u2, v2d.y(), d1v2);
            *d.value_mut(1, 1) = nplan.dot(&temp) / 2.0;
            let temp = Vec3::from_xyz(
                pts1.xyz()
                    .added(pts2.xyz())
                    .multiplied(0.5)
                    .subtracted(ptcur.xyz()),
            );
            *d.value_mut(1, 2) = dnplan.dot(&temp) - normtgcur;
            *d.value_mut(1, 3) = nplan.dot(&d1u1) / 2.0;
            *d.value_mut(1, 4) = nplan.dot(&d1v1) / 2.0;
        }

        *f.value_mut(1) = (nplan.x() * (pts1.x() + pts2.x())
            + nplan.y() * (pts1.y() + pts2.y())
            + nplan.z() * (pts1.z() + pts2.z()))
            / 2.0
            + the_d;

        let mut ns1 = d1u1.crossed(&d1v1);
        if ns1.magnitude() < EPS {
            let p = if self.first {
                p2d
            } else {
                Pnt2d::new(x.value(3), x.value(4))
            };
            if let Some(n) = compute_normal(&self.surf1, &p) {
                ns1 = n;
            }
        }
        let mut ns2 = d1u2.crossed(&d1v2);
        if ns2.magnitude() < EPS {
            let p = if !self.first {
                p2d
            } else {
                Pnt2d::new(x.value(3), x.value(4))
            };
            if let Some(n) = compute_normal(&self.surf2, &p) {
                ns2 = n;
            }
        }

        let ncrossns1 = nplan.crossed(&ns1);
        let ncrossns2 = nplan.crossed(&ns2);
        let mut norm1 = ncrossns1.magnitude();
        let mut norm2 = ncrossns2.magnitude();
        if norm1 < EPS {
            norm1 = 1.0;
        }
        if norm2 < EPS {
            norm2 = 1.0;
        }

        let ndotns1 = nplan.dot(&ns1);
        let ndotns2 = nplan.dot(&ns2);

        let temp = set_linear_form_2(ndotns1 / norm1, nplan, -1.0 / norm1, ns1);
        let mut resul1 = set_linear_form_2(self.ray1, temp, 1.0, Vec3::from_points(&pts2, &pts1));
        let temp = set_linear_form_2(ndotns2 / norm2, nplan, -1.0 / norm2, ns2);
        resul1.subtract(&temp.multiplied(self.ray2));
        *f.value_mut(2) = resul1.x();
        *f.value_mut(3) = resul1.y();
        *f.value_mut(4) = resul1.z();

        // d/du1
        let temp = d2u1.crossed(&d1v1).added(&d1u1.crossed(&d2uv1));
        let grosterme = ncrossns1.dot(&nplan.crossed(&temp)) / norm1 / norm1;
        let resul1 = set_linear_form_4(
            -self.ray1 / norm1 * (grosterme * ndotns1 - nplan.dot(&temp)),
            nplan,
            self.ray1 * grosterme / norm1,
            ns1,
            -self.ray1 / norm1,
            temp,
            d1u1,
        );
        // d/dv1
        let temp = d2uv1.crossed(&d1v1).added(&d1u1.crossed(&d2v1));
        let grosterme = ncrossns1.dot(&nplan.crossed(&temp)) / norm1 / norm1;
        let resul2 = set_linear_form_4(
            -self.ray1 / norm1 * (grosterme * ndotns1 - nplan.dot(&temp)),
            nplan,
            self.ray1 * grosterme / norm1,
            ns1,
            -self.ray1 / norm1,
            temp,
            d1v1,
        );

        if self.first {
            *d.value_mut(2, 1) = v2d.x() * resul1.x() + v2d.y() * resul2.x();
            *d.value_mut(3, 1) = v2d.x() * resul1.y() + v2d.y() * resul2.y();
            *d.value_mut(4, 1) = v2d.x() * resul1.z() + v2d.y() * resul2.z();
        } else {
            *d.value_mut(2, 3) = resul1.x();
            *d.value_mut(3, 3) = resul1.y();
            *d.value_mut(4, 3) = resul1.z();
            *d.value_mut(2, 4) = resul2.x();
            *d.value_mut(3, 4) = resul2.y();
            *d.value_mut(4, 4) = resul2.z();
        }

        // d/dw
        let grosterme = ncrossns1.dot(&dnplan.crossed(&ns1)) / norm1 / norm1;
        let resul1 = set_linear_form_3(
            -self.ray1 / norm1 * (grosterme * ndotns1 - dnplan.dot(&ns1)),
            nplan,
            self.ray1 * ndotns1 / norm1,
            dnplan,
            self.ray1 * grosterme / norm1,
            ns1,
        );
        let grosterme = ncrossns2.dot(&dnplan.crossed(&ns2)) / norm2 / norm2;
        let resul2 = set_linear_form_3(
            self.ray2 / norm2 * (grosterme * ndotns2 - dnplan.dot(&ns2)),
            nplan,
            -self.ray2 * ndotns2 / norm2,
            dnplan,
            -self.ray2 * grosterme / norm2,
            ns2,
        );
        *d.value_mut(2, 2) = resul1.x() + resul2.x();
        *d.value_mut(3, 2) = resul1.y() + resul2.y();
        *d.value_mut(4, 2) = resul1.z() + resul2.z();

        // d/du2
        let temp = d2u2.crossed(&d1v2).added(&d1u2.crossed(&d2uv2));
        let grosterme = ncrossns2.dot(&nplan.crossed(&temp)) / norm2 / norm2;
        let mut resul1 = set_linear_form_3(
            self.ray2 / norm2 * (grosterme * ndotns2 - nplan.dot(&temp)),
            nplan,
            -self.ray2 * grosterme / norm2,
            ns2,
            self.ray2 / norm2,
            temp,
        );
        resul1.subtract(&d1u2);

        // d/dv2
        let temp = d2uv2.crossed(&d1v2).added(&d1u2.crossed(&d2v2));
        let grosterme = ncrossns2.dot(&nplan.crossed(&temp)) / norm2 / norm2;
        let mut resul2 = set_linear_form_3(
            self.ray2 / norm2 * (grosterme * ndotns2 - nplan.dot(&temp)),
            nplan,
            -self.ray2 * grosterme / norm2,
            ns2,
            self.ray2 / norm2,
            temp,
        );
        resul2.subtract(&d1v2);

        if !self.first {
            *d.value_mut(2, 1) = v2d.x() * resul1.x() + v2d.y() * resul2.x();
            *d.value_mut(3, 1) = v2d.x() * resul1.y() + v2d.y() * resul2.y();
            *d.value_mut(4, 1) = v2d.x() * resul1.z() + v2d.y() * resul2.z();
        } else {
            *d.value_mut(2, 3) = resul1.x();
            *d.value_mut(3, 3) = resul1.y();
            *d.value_mut(4, 3) = resul1.z();
            *d.value_mut(2, 4) = resul2.x();
            *d.value_mut(3, 4) = resul2.y();
            *d.value_mut(4, 4) = resul2.z();
        }
        true
    }
}

impl BlendFuncInv for BlendFuncConstRadInv {
    fn set_curve(&mut self, on_first: bool, c_on_surf: Curve2dAdaptor) {
        self.first = on_first;
        self.csurf = Some(c_on_surf);
    }
    fn get_tolerance(&self, tolerance: &mut Vector, tol: f64) {
        let cs = self.csurf.as_ref().expect("csurf not set");
        *tolerance.value_mut(1) = cs.resolution(tol);
        *tolerance.value_mut(2) = self.curv.resolution(tol).unwrap_or(0.0);
        if self.first {
            *tolerance.value_mut(3) = self.surf2.u_resolution(tol).unwrap_or(0.0);
            *tolerance.value_mut(4) = self.surf2.v_resolution(tol).unwrap_or(0.0);
        } else {
            *tolerance.value_mut(3) = self.surf1.u_resolution(tol).unwrap_or(0.0);
            *tolerance.value_mut(4) = self.surf1.v_resolution(tol).unwrap_or(0.0);
        }
    }
    fn get_bounds(&self, inf_bound: &mut Vector, sup_bound: &mut Vector) {
        let cs = self.csurf.as_ref().expect("csurf not set");
        *inf_bound.value_mut(1) = cs.first_parameter();
        *inf_bound.value_mut(2) = self.curv.first_parameter();
        *sup_bound.value_mut(1) = cs.last_parameter();
        *sup_bound.value_mut(2) = self.curv.last_parameter();
        let s = if self.first { &self.surf2 } else { &self.surf1 };
        *inf_bound.value_mut(3) = s.first_u_parameter();
        *inf_bound.value_mut(4) = s.first_v_parameter();
        *sup_bound.value_mut(3) = s.last_u_parameter();
        *sup_bound.value_mut(4) = s.last_v_parameter();
        for i in 3..=4 {
            let inf = inf_bound.value(i);
            let sup = sup_bound.value(i);
            if !occt_gp::precision::is_infinite(inf) && !occt_gp::precision::is_infinite(sup) {
                let range = sup - inf;
                *inf_bound.value_mut(i) = inf - range;
                *sup_bound.value_mut(i) = sup + range;
            }
        }
    }
    fn is_solution(&mut self, sol: &Vector, tol: f64) -> bool {
        let mut valsol = Vector::new(1, 4);
        self.value(sol, &mut valsol);
        valsol.value(1).abs() <= tol
            && valsol.value(2) * valsol.value(2)
                + valsol.value(3) * valsol.value(3)
                + valsol.value(4) * valsol.value(4)
                <= tol * tol
    }
}
