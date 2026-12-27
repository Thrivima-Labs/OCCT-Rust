//! Where two rounds meet across a sharp inside edge, the corner is mitred or rolled by the ball
//! (`MakeFillet::set_corner_style`). Every convex edge of an L-shaped prism is rounded, and both
//! corners have a closed form.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_brepbuilder::{MakeFace, MakePolygon};
use occt_fillet::{CornerStyle, FilletShape, MakeFillet};
use occt_geom::{HSurface, Plane, Surface};
use occt_gp::{Dir, Pnt, Vec3};
use occt_gprop::volume_properties;
use occt_prim::prism::MakePrism;
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, Edge, Explorer, Shape, ShapeEnum};

/// An L of outer sides `a`, `b` and arms `wa`, `wb` wide, `h` high.
struct L {
    a: f64,
    b: f64,
    wa: f64,
    wb: f64,
    h: f64,
}

impl L {
    fn solid(&self) -> Shape {
        let foot: Vec<Pnt> = [(0., 0.), (self.a, 0.), (self.a, self.wa), (self.wb, self.wa), (self.wb, self.b), (0., self.b)].iter().map(|&(x, y)| Pnt::new(x, y, 0.0)).collect();
        let wire = MakePolygon::from_points(&foot, true).unwrap().wire().unwrap().clone();
        let plane: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ)));
        let face = MakeFace::planar_profile(&plane, &wire, &[]).unwrap();
        MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, self.h), false, true).unwrap().shape
    }

    fn convex_edges(&self, s: &Shape) -> Vec<Edge> {
        let mut out: Vec<Edge> = vec![];
        let mut ex = Explorer::find(s, ShapeEnum::Edge);
        while ex.more() {
            let e = Edge::from_shape_unchecked(ex.current().clone());
            ex.next();
            let (v, w) = (bt::pnt(&top_exp::first_vertex(&e, true)), bt::pnt(&top_exp::last_vertex(&e, true)));
            let inside = |p: &Pnt| (p.x() - self.wb).hypot(p.y() - self.wa) < 1e-9;
            if !(inside(&v) && inside(&w)) && !out.iter().any(|o| o.as_shape().is_same(e.as_shape())) {
                out.push(e);
            }
        }
        out
    }

    /// The balls inside the prism (Steiner), and what the two mitres take off more: at a depth where the
    /// round stands `t` inside the walls, a square of side `t` instead of a quarter circle.
    fn volume(&self, r: f64, corner: CornerStyle) -> f64 {
        let (a, b, wa, wb) = (self.a - 2. * r, self.b - 2. * r, self.wa - 2. * r, self.wb - 2. * r);
        let area = a * wa + b * wb - wa * wb + r * r * (1. - PI / 4.);
        let around = 2. * (a + b) - 2. * r + PI * r / 2.;
        let h = self.h - 2. * r;
        let balls = h * (area + around * r + PI * r * r) + 2. * (area * r + PI * around * r * r / 4. + 2. * PI * r.powi(3) / 3.);
        match corner {
            CornerStyle::Ball => balls,
            CornerStyle::Miter => balls - 2. * r.powi(3) * (5. / 3. - PI / 2.) * (1. - PI / 4.),
        }
    }
}

#[test]
fn an_inside_corner_is_mitred_or_rolled() {
    let shapes = [
        (L { a: 9., b: 7., wa: 3., wb: 3., h: 5. }, 1.0),
        (L { a: 21., b: 14., wa: 5., wb: 8., h: 11. }, 0.75),
        (L { a: 6., b: 6.5, wa: 2.5, wb: 2., h: 3. }, 0.3),
    ];
    for (l, r) in shapes {
        let s = l.solid();
        let edges = l.convex_edges(&s);
        assert_eq!(edges.len(), 17);
        for corner in [CornerStyle::Miter, CornerStyle::Ball] {
            let mut mk = MakeFillet::with_shape(s.clone(), FilletShape::Rational);
            // Set before the first edge is added on one side of the pair, after the last on the other.
            if corner == CornerStyle::Ball {
                mk.set_corner_style(corner);
            }
            for e in &edges {
                mk.add_radius(r, e);
            }
            mk.set_corner_style(corner);
            mk.build();
            let got = volume_properties(mk.shape().unwrap(), false, false).unwrap().mass();
            let want = l.volume(r, corner);
            assert!((got - want).abs() < 1e-6 * want.max(1.0), "{corner:?}, r = {r}: {got} for {want}");
        }
    }
}
