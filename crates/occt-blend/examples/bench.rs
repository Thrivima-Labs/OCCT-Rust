// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Benchmark pair for `oracle/blend_bench.cpp`: identical splitmix64 inputs, best of 5 runs.

use std::f64::consts::PI;
use std::sync::Arc;
use std::time::Instant;

use occt_blend::blend::BlendAppFunction;
use occt_blend::blend_func::{
    BlendFuncChAsym, BlendFuncConstRad, BlendFuncEvolRad, SectionShape,
};
use occt_blend::chfids::ChFiDSSurfData;
use occt_blend::chfikpart::{make_fillet_pln_cyl_circ, ChFiKPartDS};
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_geom::{
    Circle, Curve, CylindricalSurface, GeomAdaptorCurve, GeomAdaptorSurface, Line, Plane, Surface,
};
use occt_geomfill::law::{LawFunc, LawLinear};
use occt_gp::{gp, Ax2, Ax3, Circ, Cylinder, Pln, Pnt};
use occt_math::{FunctionSetWithDerivatives, Matrix, Vector};
use occt_topo::Orientation;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn uniform(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * ((self.next() >> 11) as f64 * (1.0 / 9_007_199_254_740_992.0))
    }
}

fn best_of_5<F: FnMut() -> f64>(mut f: F) -> (f64, f64) {
    let mut best = f64::MAX;
    let mut cs = 0.0;
    for _ in 0..5 {
        let t0 = Instant::now();
        cs = f();
        let ms = t0.elapsed().as_secs_f64() * 1000.0;
        if ms < best {
            best = ms;
        }
    }
    (best, cs)
}

fn main() {
    let pl1 = SurfaceAdaptor::Geom(
        GeomAdaptorSurface::new(&Arc::new(Surface::Plane(Plane::new(
            Ax3::new(Pnt::default(), gp::DZ, gp::DX).unwrap(),
        ))))
        .unwrap(),
    );
    let pl2 = SurfaceAdaptor::Geom(
        GeomAdaptorSurface::new(&Arc::new(Surface::Plane(Plane::new(
            Ax3::new(Pnt::default(), gp::DX, gp::DY).unwrap(),
        ))))
        .unwrap(),
    );
    let cyl = SurfaceAdaptor::Geom(
        GeomAdaptorSurface::new(&Arc::new(Surface::Cylinder(
            CylindricalSurface::new(Ax3::new(Pnt::default(), gp::DZ, gp::DX).unwrap(), 5.0).unwrap(),
        )))
        .unwrap(),
    );
    let sp_lin = CurveAdaptor::Geom(
        GeomAdaptorCurve::new(&Arc::new(Curve::Line(Line::from_pnt_dir(
            Pnt::default(),
            gp::DY,
        ))))
        .unwrap(),
    );
    let sp_circ = CurveAdaptor::Geom(
        GeomAdaptorCurve::new(&Arc::new(Curve::Circle(
            Circle::new(Ax2::new(Pnt::default(), gp::DZ, gp::DX).unwrap(), 5.0).unwrap(),
        )))
        .unwrap(),
    );
    let law = LawFunc::from_linear(LawLinear::with_values(0.0, 1.0, 10.0, 3.0));

    const N: usize = 20_000;

    let (ms_cr, cs_cr) = best_of_5(|| {
        let mut rng = Rng(0x1234_5678_9abc_def0);
        let mut cr = BlendFuncConstRad::new(pl1.clone(), cyl.clone(), sp_circ.clone());
        cr.set_section_shape(SectionShape::QuasiAngular);
        cr.set(1.0, 2);
        let mut x = Vector::new(1, 4);
        let mut f = Vector::new(1, 4);
        let mut d = Matrix::new(1, 4, 1, 4);
        let mut acc = 0.0;
        for _ in 0..N {
            let t = rng.uniform(0.0, 6.0);
            *x.value_mut(1) = rng.uniform(5.2, 6.8);
            *x.value_mut(2) = rng.uniform(-0.5, 0.5);
            *x.value_mut(3) = rng.uniform(-0.5, 0.5);
            *x.value_mut(4) = rng.uniform(0.2, 2.0);
            cr.set_param(t);
            cr.values(&x, &mut f, &mut d);
            acc += f.value(1) + f.value(2) + f.value(3) + f.value(4) + d.value(1, 1) + d.value(4, 4);
        }
        acc
    });
    println!("const_rad_values      N={N}  {ms_cr:7.3} ms  cs={cs_cr:.12}");

    let (ms_er, cs_er) = best_of_5(|| {
        let mut rng = Rng(0x0fed_cba9_8765_4321);
        let mut er = BlendFuncEvolRad::new(pl1.clone(), pl2.clone(), sp_lin.clone(), law.clone());
        er.set_section_shape(SectionShape::Rational);
        er.set(1);
        let mut x = Vector::new(1, 4);
        let mut f = Vector::new(1, 4);
        let mut d = Matrix::new(1, 4, 1, 4);
        let mut acc = 0.0;
        for _ in 0..N {
            let t = rng.uniform(0.5, 9.5);
            *x.value_mut(1) = rng.uniform(0.5, 3.5);
            *x.value_mut(2) = rng.uniform(0.5, 9.5);
            *x.value_mut(3) = rng.uniform(0.5, 9.5);
            *x.value_mut(4) = rng.uniform(0.5, 3.5);
            er.set_param(t);
            er.values(&x, &mut f, &mut d);
            acc += f.value(1) + f.value(2) + f.value(3) + f.value(4) + d.value(1, 1) + d.value(4, 4);
        }
        acc
    });
    println!("evol_rad_values       N={N}  {ms_er:7.3} ms  cs={cs_er:.12}");

    let (ms_ch, cs_ch) = best_of_5(|| {
        let mut rng = Rng(0x5555_5555_aaaa_aaaa);
        let mut ca = BlendFuncChAsym::new(pl1.clone(), pl2.clone(), sp_lin.clone());
        ca.set(1.5, 0.7, 1);
        let mut x = Vector::new(1, 4);
        let mut f = Vector::new(1, 4);
        let mut d = Matrix::new(1, 4, 1, 4);
        let mut acc = 0.0;
        for _ in 0..N {
            let t = rng.uniform(0.5, 9.5);
            *x.value_mut(1) = rng.uniform(0.5, 3.5);
            *x.value_mut(2) = rng.uniform(0.5, 9.5);
            *x.value_mut(3) = rng.uniform(0.5, 9.5);
            *x.value_mut(4) = rng.uniform(0.5, 3.5);
            ca.set_param(t);
            ca.values(&x, &mut f, &mut d);
            acc += f.value(1) + f.value(2) + f.value(3) + f.value(4) + d.value(1, 1) + d.value(4, 4);
        }
        acc
    });
    println!("ch_asym_values        N={N}  {ms_ch:7.3} ms  cs={cs_ch:.12}");

    let pl_xy = Pln::new(Ax3::new(Pnt::default(), gp::DZ, gp::DX).unwrap());
    let cyl_z = Cylinder::new(Ax3::new(Pnt::default(), gp::DZ, gp::DX).unwrap(), 5.0).unwrap();
    let sp_c = Circ::new(Ax2::new(Pnt::default(), gp::DZ, gp::DX).unwrap(), 5.0).unwrap();
    const M: usize = 10_000;
    let (ms_kp, cs_kp) = best_of_5(|| {
        let mut rng = Rng(0x2468_ace0_1357_9bdf);
        let mut acc = 0.0;
        for _ in 0..M {
            let mut ds = ChFiKPartDS::new();
            let mut sd = ChFiDSSurfData::new();
            let r = rng.uniform(0.2, 2.0);
            if make_fillet_pln_cyl_circ(
                &mut ds,
                &mut sd,
                &pl_xy,
                &cyl_z,
                0.0,
                2.0 * PI,
                Orientation::Forward,
                Orientation::Forward,
                r,
                &sp_c,
                0.0,
                Orientation::Forward,
                true,
            )
            .unwrap()
            {
                acc += r;
            }
        }
        acc
    });
    println!("kpart_fil_pln_cyl     N={M}  {ms_kp:7.3} ms  cs={cs_kp:.12}");
}
