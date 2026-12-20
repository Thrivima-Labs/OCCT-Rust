//! Port of `ShapeExtend_ComplexCurve.{hxx,lxx,cxx}`.

use occt_geom::{CurveD1, CurveD2, CurveD3, GeomCurve, HCurve};
use occt_gp::{Pnt, Trsf, Vec3};

use crate::Result;

/// Abstract base interface for composite curves composed of several `Geom_Curve` segments
/// mapped onto `[0, 1]`. Mirrors `ShapeExtend_ComplexCurve`.
pub trait ComplexCurve {
    fn nb_curves(&self) -> i32;
    /// 1-based curve access.
    fn curve(&self, index: i32) -> &HCurve;
    /// 1-based mutable curve access.
    fn curve_mut(&mut self, index: i32) -> &mut HCurve;
    /// Returns `(index, u_out)` with 1-based `index`.
    fn locate_parameter(&self, u: f64) -> (i32, f64);
    fn local_to_global(&self, index: i32, u_local: f64) -> f64;
    fn get_scale_factor(&self, ind: i32) -> f64;
    fn is_closed(&self) -> bool;
    fn set_closed(&mut self, closed: bool);

    fn reversed_parameter(&self, u: f64) -> f64 {
        1.0 - u
    }
    fn first_parameter(&self) -> f64 {
        0.0
    }
    fn last_parameter(&self) -> f64 {
        1.0
    }
    fn is_periodic(&self) -> bool {
        false
    }
    fn continuity(&self) -> occt_geom::Shape {
        occt_geom::Shape::C0
    }
    fn is_cn(&self, n: i32) -> bool {
        n <= 0
    }

    fn transform(&mut self, t: &Trsf) -> Result<()> {
        let nb = self.nb_curves();
        for i in 1..=nb {
            let mut c = (**self.curve(i)).clone();
            c.transform(t)?;
            *self.curve_mut(i) = std::sync::Arc::new(c);
        }
        Ok(())
    }

    fn d0(&self, u: f64) -> Result<Pnt> {
        let (ind, u_out) = self.locate_parameter(u);
        Ok(self.curve(ind).d0(u_out)?)
    }

    fn d1(&self, u: f64) -> Result<CurveD1> {
        let (ind, u_out) = self.locate_parameter(u);
        let mut r = self.curve(ind).d1(u_out)?;
        transform_dn(self, &mut r.d1, ind, 1);
        Ok(r)
    }

    fn d2(&self, u: f64) -> Result<CurveD2> {
        let (ind, u_out) = self.locate_parameter(u);
        let mut r = self.curve(ind).d2(u_out)?;
        transform_dn(self, &mut r.d1, ind, 1);
        transform_dn(self, &mut r.d2, ind, 2);
        Ok(r)
    }

    fn d3(&self, u: f64) -> Result<CurveD3> {
        let (ind, u_out) = self.locate_parameter(u);
        let mut r = self.curve(ind).d3(u_out)?;
        transform_dn(self, &mut r.d1, ind, 1);
        transform_dn(self, &mut r.d2, ind, 2);
        transform_dn(self, &mut r.d3, ind, 3);
        Ok(r)
    }

    fn dn(&self, u: f64, n: i32) -> Result<Vec3> {
        let (ind, u_out) = self.locate_parameter(u);
        let mut r = self.curve(ind).dn(u_out, n)?;
        if n != 0 {
            transform_dn(self, &mut r, ind, n);
        }
        Ok(r)
    }

    fn check_connectivity(&mut self, preci: f64) -> Result<bool> {
        let nb = self.nb_curves();
        let mut ok = true;
        for i in 1..nb {
            if i == 1 {
                let p0 = self.d0(self.first_parameter())?;
                let p1 = self.d0(self.last_parameter())?;
                self.set_closed(p0.is_equal(&p1, preci));
            }
            let c1 = self.curve(i);
            let c2 = self.curve(i + 1);
            let pe = c1.d0(c1.last_parameter())?;
            let ps = c2.d0(c2.first_parameter())?;
            ok &= pe.is_equal(&ps, preci);
        }
        Ok(ok)
    }
}

fn transform_dn<C: ComplexCurve + ?Sized>(c: &C, v: &mut Vec3, ind: i32, n: i32) {
    let fact = c.get_scale_factor(ind);
    for _ in 1..=n {
        *v = *v * fact;
    }
}
