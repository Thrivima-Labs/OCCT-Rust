//! The oracles' CountCurve: a GeomAdaptor_Curve counting its evaluations (D0, D1, D2, DN).
#![allow(dead_code)]

use occt_extrema::curve_tool::CurveTool;
use occt_extrema2::curve::Curve3;
use occt_geom::{BSplineCurve, BezierCurve, CurveType, GeomAdaptorCurve, Shape};
use occt_gp::{Circ, Elips, Hypr, Lin, Parab, Pnt, Vec3};
use std::cell::Cell;

type ER<T> = occt_extrema::Result<T>;

/// The oracle's CountCurve: a GeomAdaptor_Curve counting its evaluations.
pub struct Counting<'a> {
    pub c: &'a GeomAdaptorCurve,
    pub n: Cell<u64>,
    pub k: [Cell<u64>; 4],
}
impl<'a> Counting<'a> {
    pub fn new(c: &'a GeomAdaptorCurve) -> Self {
        Counting { c, n: Cell::new(0), k: Default::default() }
    }
    fn tick(&self, i: usize) {
        self.n.set(self.n.get() + 1);
        self.k[i].set(self.k[i].get() + 1);
    }
}
impl CurveTool for Counting<'_> {
    fn first_parameter(&self) -> f64 {
        self.c.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.c.last_parameter()
    }
    fn get_type(&self) -> CurveType {
        self.c.get_type()
    }
    fn nb_intervals(&self, s: Shape) -> ER<i32> {
        CurveTool::nb_intervals(self.c, s)
    }
    fn intervals(&self, s: Shape) -> ER<Vec<f64>> {
        CurveTool::intervals(self.c, s)
    }
    fn is_periodic(&self) -> ER<bool> {
        CurveTool::is_periodic(self.c)
    }
    fn period(&self) -> ER<f64> {
        CurveTool::period(self.c)
    }
    fn resolution(&self, r3d: f64) -> f64 {
        CurveTool::resolution(self.c, r3d)
    }
    fn value(&self, u: f64) -> ER<Pnt> {
        self.tick(0);
        CurveTool::value(self.c, u)
    }
    fn d1(&self, u: f64) -> ER<(Pnt, Vec3)> {
        self.tick(1);
        CurveTool::d1(self.c, u)
    }
    fn d2(&self, u: f64) -> ER<(Pnt, Vec3, Vec3)> {
        self.tick(2);
        CurveTool::d2(self.c, u)
    }
    fn dn(&self, u: f64, n: i32) -> ER<Vec3> {
        self.tick(3);
        CurveTool::dn(self.c, u, n)
    }
    fn line(&self) -> ER<Lin> {
        CurveTool::line(self.c)
    }
    fn circle(&self) -> ER<Circ> {
        CurveTool::circle(self.c)
    }
    fn ellipse(&self) -> ER<Elips> {
        CurveTool::ellipse(self.c)
    }
    fn hyperbola(&self) -> ER<Hypr> {
        CurveTool::hyperbola(self.c)
    }
    fn parabola(&self) -> ER<Parab> {
        CurveTool::parabola(self.c)
    }
    fn bezier(&self) -> ER<&BezierCurve> {
        CurveTool::bezier(self.c)
    }
    fn bspline(&self) -> ER<&BSplineCurve> {
        CurveTool::bspline(self.c)
    }
}
impl Curve3 for Counting<'_> {
    fn is_closed(&self) -> ER<bool> {
        Curve3::is_closed(self.c)
    }
    fn degree(&self) -> ER<i32> {
        Curve3::degree(self.c)
    }
    fn nb_poles(&self) -> ER<i32> {
        Curve3::nb_poles(self.c)
    }
    fn is_rational(&self) -> ER<bool> {
        Curve3::is_rational(self.c)
    }
    fn offset_on_hyperbola(&self) -> ER<bool> {
        Curve3::offset_on_hyperbola(self.c)
    }
}

