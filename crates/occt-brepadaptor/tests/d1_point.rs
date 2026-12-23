//! `d1_point` gives the point of `d1` to the last bit, for every kind of surface.

use std::sync::Arc;

use occt_brepadaptor::{
    CurveAdaptor, SurfaceAdaptor, SurfaceOfLinearExtrusionAdaptor, SurfaceOfRevolutionAdaptor, TransformedSurface,
};
use occt_geom::bezier_surface::BezierSurface;
use occt_geom::bspline_surface::BSplineSurface;
use occt_geom::{
    BSplineCurve, ConicalSurface, Curve, CylindricalSurface, GeomAdaptorCurve, GeomAdaptorSurface, HSurface, Plane,
    SphericalSurface, Surface, ToroidalSurface,
};
use occt_gp::{Ax1, Ax3, Dir, Pnt, Trsf, Vec3};

/// Numbers that look random and are the same every time.
struct Dice(u64);

impl Dice {
    fn roll(&mut self, from: f64, to: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        from + (to - from) * (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn count(&mut self, from: usize, to: usize) -> usize {
        self.roll(from as f64, to as f64 + 1.0) as usize
    }
    fn coin(&mut self) -> bool {
        self.count(0, 1) == 1
    }
    fn point(&mut self) -> Pnt {
        Pnt::new(self.roll(-20.0, 20.0), self.roll(-20.0, 20.0), self.roll(-20.0, 20.0))
    }
    fn dir(&mut self) -> Dir {
        let p = self.point();
        Dir::new(p.x(), p.y(), p.z()).unwrap()
    }
    /// Knots with uneven gaps, their multiplicities and how many poles they need.
    fn knots(&mut self, degree: usize, periodic: bool) -> (Vec<f64>, Vec<i32>, usize) {
        let spans = self.count(1, 5) + if periodic { degree } else { 0 };
        let mut at = self.roll(-3.0, 3.0);
        let mut knots = vec![at];
        for _ in 0..spans {
            at += self.roll(0.1, 2.0);
            knots.push(at);
        }
        let mut mults: Vec<i32> = (0..=spans).map(|_| self.count(1, degree) as i32).collect();
        if periodic {
            mults[spans] = mults[0];
            let poles = mults[1..].iter().sum::<i32>() as usize;
            return (knots, mults, poles);
        }
        mults[0] = degree as i32 + 1;
        mults[spans] = degree as i32 + 1;
        let poles = mults.iter().sum::<i32>() as usize - degree - 1;
        (knots, mults, poles)
    }
    fn spline(&mut self) -> Surface {
        let (du, dv) = (self.count(1, 9), self.count(1, 9));
        let (pu, pv) = (self.count(0, 3) == 0, self.count(0, 3) == 0);
        let ((ku, mu, nu), (kv, mv, nv)) = (self.knots(du, pu), self.knots(dv, pv));
        let poles: Vec<Pnt> = (0..nu * nv).map(|_| self.point()).collect();
        let (du, dv) = (du as i32, dv as i32);
        Surface::BSpline(if self.coin() {
            let w: Vec<f64> = (0..nu * nv).map(|_| self.roll(0.2, 3.0)).collect();
            BSplineSurface::new_rational(&poles, &w, nv, &ku, &kv, &mu, &mv, du, dv, pu, pv).unwrap()
        } else {
            BSplineSurface::new(&poles, nv, &ku, &kv, &mu, &mv, du, dv, pu, pv).unwrap()
        })
    }
    fn bezier(&mut self) -> Surface {
        let (nu, nv) = (self.count(2, 8), self.count(2, 8));
        let poles: Vec<Pnt> = (0..nu * nv).map(|_| self.point()).collect();
        Surface::Bezier(if self.coin() {
            let w: Vec<f64> = (0..nu * nv).map(|_| self.roll(0.2, 3.0)).collect();
            BezierSurface::new_rational(&poles, &w, nv).unwrap()
        } else {
            BezierSurface::new(&poles, nv).unwrap()
        })
    }
    fn elementary(&mut self) -> Surface {
        let axes = Ax3::from_pnt_dir(self.point(), self.dir());
        match self.count(0, 4) {
            0 => Surface::Plane(Plane::new(axes)),
            1 => Surface::Cylinder(CylindricalSurface::new(axes, 3.0).unwrap()),
            2 => Surface::Cone(ConicalSurface::new(axes, 0.4, 3.0).unwrap()),
            3 => Surface::Sphere(SphericalSurface::new(axes, 3.0).unwrap()),
            _ => Surface::Torus(ToroidalSurface::new(axes, 5.0, 2.0).unwrap()),
        }
    }
    fn curve(&mut self) -> CurveAdaptor {
        let degree = self.count(1, 5);
        let (k, m, n) = self.knots(degree, false);
        let c = BSplineCurve::new((0..n).map(|_| self.point()).collect(), k, m, degree as i32, false).unwrap();
        CurveAdaptor::Geom(GeomAdaptorCurve::new(&Arc::new(Curve::BSpline(c))).unwrap())
    }
    fn movement(&mut self) -> Trsf {
        let mut t = Trsf::default();
        if self.coin() {
            t.set_rotation(&Ax1::new(self.point(), self.dir()), self.roll(-3.0, 3.0));
        } else {
            t.set_translation(&Vec3::new(self.roll(-9.0, 9.0), 1.0, 2.0));
        }
        t
    }
}

/// The parameters worth a look: anywhere, the bounds, right beside them, beyond them, and the knots.
fn places(dice: &mut Dice, first: f64, last: f64, knots: &[f64]) -> Vec<f64> {
    let (a, b) = (first.max(-50.0), last.min(50.0));
    let mut at = vec![a, b, a + 1e-9, b - 1e-9, a - 1e-3, b + 1e-3, a - (b - a), b + (b - a)];
    at.extend(knots);
    at.extend((0..8).map(|_| dice.roll(a, b)));
    at
}

fn check(dice: &mut Dice, s: &SurfaceAdaptor, knots: (&[f64], &[f64])) -> usize {
    let us = places(dice, s.first_u_parameter(), s.last_u_parameter(), knots.0);
    let vs = places(dice, s.first_v_parameter(), s.last_v_parameter(), knots.1);
    // In a mixed order, because the surface keeps the patch it was last evaluated in.
    let mut at: Vec<(f64, f64)> = us.iter().flat_map(|&u| vs.iter().map(move |&v| (u, v))).collect();
    for i in (1..at.len()).rev() {
        at.swap(i, dice.count(0, i));
    }
    let bits = |p: &Pnt| [p.x().to_bits(), p.y().to_bits(), p.z().to_bits()];
    let other = s.clone();
    for &(u, v) in &at {
        match (s.d1_point(u, v), other.d1(u, v)) {
            (Ok(p), Ok(d1)) => assert_eq!(bits(&p), bits(&d1.p), "{:?} at {u}, {v}: {p:?} {:?}", s.get_type(), d1.p),
            (Err(_), Err(_)) => {}
            (p, d1) => panic!("{:?} at {u}, {v}: {p:?} {d1:?}", s.get_type()),
        }
    }
    at.len()
}

#[test]
fn the_point_alone_is_the_point_with_tangents() {
    let mut dice = Dice(3);
    let mut points = 0;
    for round in 0..150 {
        let (surface, knots) = match round % 6 {
            0..=3 => {
                let s = dice.spline();
                let Surface::BSpline(b) = &s else { unreachable!() };
                let knots = (b.u_knots().to_vec(), b.v_knots().to_vec());
                (s, knots)
            }
            4 => (dice.bezier(), (vec![], vec![])),
            _ => (dice.elementary(), (vec![], vec![])),
        };
        let surface: HSurface = Arc::new(surface);
        let knots = (&knots.0[..], &knots.1[..]);
        let plain = GeomAdaptorSurface::new(&surface).unwrap();
        let (u, v) = (plain.last_u_parameter().min(50.0), plain.last_v_parameter().min(50.0));
        let (u0, v0) = (plain.first_u_parameter().max(-50.0), plain.first_v_parameter().max(-50.0));
        points += check(&mut dice, &SurfaceAdaptor::Geom(plain), knots);

        // A piece of it, whose bounds count within a tolerance.
        let (u1, u2) = (u0 + 0.2 * (u - u0), u0 + 0.7 * (u - u0));
        let (v1, v2) = (v0 + 0.3 * (v - v0), v0 + 0.9 * (v - v0));
        let part = GeomAdaptorSurface::with_bounds(&surface, u1, u2, v1, v2, 1e-6, 1e-6).unwrap();
        points += check(&mut dice, &SurfaceAdaptor::Geom(part), knots);

        for t in [Trsf::default(), dice.movement()] {
            let moved = SurfaceAdaptor::Transformed(Box::new(TransformedSurface::new(&surface, &t).unwrap()));
            points += check(&mut dice, &moved, knots);
        }
        if round % 6 == 5 {
            let pulled = SurfaceOfLinearExtrusionAdaptor::new(dice.curve(), dice.dir());
            points += check(&mut dice, &SurfaceAdaptor::Extrusion(Box::new(pulled)), knots);
            let turned = SurfaceOfRevolutionAdaptor::new(dice.curve(), &Ax1::new(dice.point(), dice.dir())).unwrap();
            points += check(&mut dice, &SurfaceAdaptor::Revolution(Box::new(turned)), knots);
        }
    }
    assert!(points > 125_000, "{points} points");
}
