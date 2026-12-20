//! GeomConvert / Geom2dConvert against goldens/convert_geom.json (curves, oracle/convert_geom.cpp) and
//! goldens/convert_geom_surf.json (surfaces, oracle/convert_geom_surf.cpp). The input encodings are described in
//! oracle/convert_geom.hxx.

use occt_convert::geom2d_convert as g2;
use occt_convert::geom_convert as g3;
use occt_convert::comp_bezier_surfaces::CompBezierSurfacesToBSplineSurface;
use occt_convert::ParameterisationType;
use occt_geom::geom2d::{GeomCurve2d, BSplineCurve2d, BezierCurve2d, Circle2d, Curve2d, Ellipse2d, Hyperbola2d, Line2d, Parabola2d, TrimmedCurve2d};
use occt_geom::{
    GeomCurve, GeomSurface, BSplineCurve, BSplineSurface, BezierCurve, BezierSurface, Circle, ConicalSurface, Curve, CylindricalSurface, Ellipse, Hyperbola, Line, Parabola, Plane,
    RectangularTrimmedSurface, Result, SphericalSurface, Surface, SurfaceOfLinearExtrusion, SurfaceOfRevolution, ToroidalSurface, TrimmedCurve,
};
use occt_gp::{Ax1, Ax2, Ax2d, Ax3, Dir, Dir2d, Pnt, Pnt2d};
use occt_testkit::{f, fs, golden, Agreement};
use std::collections::BTreeMap;
use std::sync::Arc;

struct Rd<'a> {
    a: &'a [f64],
    i: usize,
}

impl Rd<'_> {
    fn f(&mut self) -> f64 {
        self.i += 1;
        self.a[self.i - 1]
    }
    fn n(&mut self) -> i32 {
        self.f() as i32
    }
    fn p3(&mut self) -> Pnt {
        Pnt::new(self.f(), self.f(), self.f())
    }
    fn d3(&mut self) -> Result<Dir> {
        Ok(Dir::new(self.f(), self.f(), self.f())?)
    }
    fn p2(&mut self) -> Pnt2d {
        Pnt2d::new(self.f(), self.f())
    }
    fn d2(&mut self) -> Result<Dir2d> {
        Ok(Dir2d::new(self.f(), self.f())?)
    }
    fn ax2(&mut self) -> Result<Ax2> {
        let p = self.p3();
        let n = self.d3()?;
        let x = self.d3()?;
        Ok(Ax2::new(p, n, x)?)
    }
    fn ax3(&mut self) -> Result<Ax3> {
        let p = self.p3();
        let n = self.d3()?;
        let x = self.d3()?;
        let mut a = Ax3::new(p, n, x)?;
        if self.f() == 0.0 {
            a.y_reverse();
        }
        Ok(a)
    }
    fn knots(&mut self) -> (Vec<f64>, Vec<i32>) {
        let nk = self.n() as usize;
        let k = (0..nk).map(|_| self.f()).collect();
        let m = (0..nk).map(|_| self.n()).collect();
        (k, m)
    }

    fn curve3(&mut self) -> Result<Curve> {
        Ok(match self.n() {
            0 => {
                let p = self.p3();
                Curve::Line(Line::new(Ax1::new(p, self.d3()?)))
            }
            1 => {
                let a = self.ax2()?;
                Curve::Circle(Circle::new(a, self.f())?)
            }
            2 => {
                let a = self.ax2()?;
                Curve::Ellipse(Ellipse::new(a, self.f(), self.f())?)
            }
            3 => {
                let a = self.ax2()?;
                Curve::Hyperbola(Hyperbola::new(a, self.f(), self.f())?)
            }
            4 => {
                let a = self.ax2()?;
                Curve::Parabola(Parabola::new(a, self.f())?)
            }
            5 => {
                let (np, rat) = (self.n() as usize, self.n() != 0);
                let p: Vec<Pnt> = (0..np).map(|_| self.p3()).collect();
                if rat {
                    let w = (0..np).map(|_| self.f()).collect();
                    Curve::Bezier(BezierCurve::new_rational(p, w)?)
                } else {
                    Curve::Bezier(BezierCurve::new(p)?)
                }
            }
            6 => {
                let (deg, per, rat, np) = (self.n(), self.n() != 0, self.n() != 0, self.n() as usize);
                let p: Vec<Pnt> = (0..np).map(|_| self.p3()).collect();
                let w: Vec<f64> = if rat { (0..np).map(|_| self.f()).collect() } else { Vec::new() };
                let (k, m) = self.knots();
                Curve::BSpline(if rat { BSplineCurve::new_rational(p, w, k, m, deg, per, true)? } else { BSplineCurve::new(p, k, m, deg, per)? })
            }
            _ => {
                let (u1, u2) = (self.f(), self.f());
                let b = self.curve3()?;
                Curve::Trimmed(TrimmedCurve::new(Arc::new(b), u1, u2, true, true)?)
            }
        })
    }

    fn ax2d(&mut self) -> Result<(Ax2d, bool)> {
        let p = self.p2();
        let d = self.d2()?;
        Ok((Ax2d::new(p, d), self.n() != 0))
    }

    fn curve2(&mut self) -> Result<Curve2d> {
        Ok(match self.n() {
            0 => {
                let p = self.p2();
                Curve2d::Line(Line2d::new(Ax2d::new(p, self.d2()?)))
            }
            1 => {
                let (a, s) = self.ax2d()?;
                Curve2d::Circle(Circle2d::new(&a, self.f(), s)?)
            }
            2 => {
                let (a, s) = self.ax2d()?;
                Curve2d::Ellipse(Ellipse2d::new(&a, self.f(), self.f(), s)?)
            }
            3 => {
                let (a, s) = self.ax2d()?;
                Curve2d::Hyperbola(Hyperbola2d::new(&a, self.f(), self.f(), s)?)
            }
            4 => {
                let (a, s) = self.ax2d()?;
                Curve2d::Parabola(Parabola2d::new(&a, self.f(), s)?)
            }
            5 => {
                let (np, rat) = (self.n() as usize, self.n() != 0);
                let p: Vec<Pnt2d> = (0..np).map(|_| self.p2()).collect();
                if rat {
                    let w: Vec<f64> = (0..np).map(|_| self.f()).collect();
                    Curve2d::Bezier(BezierCurve2d::new_rational(p, &w)?)
                } else {
                    Curve2d::Bezier(BezierCurve2d::new(p)?)
                }
            }
            6 => {
                let (deg, per, rat, np) = (self.n(), self.n() != 0, self.n() != 0, self.n() as usize);
                let p: Vec<Pnt2d> = (0..np).map(|_| self.p2()).collect();
                let w: Vec<f64> = if rat { (0..np).map(|_| self.f()).collect() } else { Vec::new() };
                let (k, m) = self.knots();
                Curve2d::BSpline(if rat { BSplineCurve2d::new_rational(p, w, k, m, deg, per)? } else { BSplineCurve2d::new(p, k, m, deg, per)? })
            }
            _ => {
                let (u1, u2) = (self.f(), self.f());
                let b = self.curve2()?;
                Curve2d::Trimmed(TrimmedCurve2d::new(Arc::new(b), u1, u2, true, true)?)
            }
        })
    }

    fn surface(&mut self) -> Result<Surface> {
        Ok(match self.n() {
            0 => Surface::Plane(Plane::new(self.ax3()?)),
            1 => {
                let a = self.ax3()?;
                Surface::Cylinder(CylindricalSurface::new(a, self.f())?)
            }
            2 => {
                let a = self.ax3()?;
                Surface::Cone(ConicalSurface::new(a, self.f(), self.f())?)
            }
            3 => {
                let a = self.ax3()?;
                Surface::Sphere(SphericalSurface::new(a, self.f())?)
            }
            4 => {
                let a = self.ax3()?;
                Surface::Torus(ToroidalSurface::new(a, self.f(), self.f())?)
            }
            5 => {
                let (nu, nv, rat) = (self.n() as usize, self.n() as usize, self.n() != 0);
                let p: Vec<Pnt> = (0..nu * nv).map(|_| self.p3()).collect();
                if rat {
                    let w: Vec<f64> = (0..nu * nv).map(|_| self.f()).collect();
                    Surface::Bezier(BezierSurface::new_rational(&p, &w, nv)?)
                } else {
                    Surface::Bezier(BezierSurface::new(&p, nv)?)
                }
            }
            6 => {
                let (ud, vd, up, vp, rat) = (self.n(), self.n(), self.n() != 0, self.n() != 0, self.n() != 0);
                let (nu, nv) = (self.n() as usize, self.n() as usize);
                let p: Vec<Pnt> = (0..nu * nv).map(|_| self.p3()).collect();
                let w: Vec<f64> = if rat { (0..nu * nv).map(|_| self.f()).collect() } else { Vec::new() };
                let (uk, um) = self.knots();
                let (vk, vm) = self.knots();
                Surface::BSpline(if rat {
                    BSplineSurface::new_rational(&p, &w, nv, &uk, &vk, &um, &vm, ud, vd, up, vp)?
                } else {
                    BSplineSurface::new(&p, nv, &uk, &vk, &um, &vm, ud, vd, up, vp)?
                })
            }
            7 => {
                let p = self.p3();
                let d = self.d3()?;
                let c = self.curve3()?;
                Surface::Revolution(SurfaceOfRevolution::new(c, &Ax1::new(p, d)))
            }
            8 => {
                let d = self.d3()?;
                let c = self.curve3()?;
                Surface::LinearExtrusion(SurfaceOfLinearExtrusion::new(c, d))
            }
            _ => {
                let (u1, u2, v1, v2) = (self.f(), self.f(), self.f(), self.f());
                let b = self.surface()?;
                Surface::RectangularTrimmed(RectangularTrimmedSurface::new(Arc::new(b), u1, u2, v1, v2, true, true)?)
            }
        })
    }
}

fn rd(a: &[f64], i: usize) -> Rd<'_> {
    Rd { a, i }
}

fn put_b3(o: &mut Vec<f64>, c: &BSplineCurve) -> Result<()> {
    o.extend([c.degree() as f64, c.is_periodic() as i32 as f64, c.is_rational() as i32 as f64, c.nb_poles() as f64]);
    for i in 1..=c.nb_poles() {
        let p = c.pole(i)?;
        o.extend([p.x(), p.y(), p.z()]);
    }
    for i in 1..=c.nb_poles() {
        o.push(c.weight(i)?);
    }
    o.push(c.nb_knots() as f64);
    o.extend(c.knots());
    o.extend(c.multiplicities().iter().map(|&m| m as f64));
    Ok(())
}

fn put_b2(o: &mut Vec<f64>, c: &BSplineCurve2d) -> Result<()> {
    o.extend([c.degree() as f64, c.is_periodic() as i32 as f64, c.is_rational() as i32 as f64, c.nb_poles() as f64]);
    for i in 1..=c.nb_poles() {
        let p = c.pole(i)?;
        o.extend([p.x(), p.y()]);
    }
    for i in 1..=c.nb_poles() {
        o.push(c.weight(i)?);
    }
    o.push(c.nb_knots() as f64);
    o.extend(c.knots());
    o.extend(c.multiplicities().iter().map(|&m| m as f64));
    Ok(())
}

fn put_s(o: &mut Vec<f64>, s: &BSplineSurface) -> Result<()> {
    o.extend([s.u_degree() as f64, s.v_degree() as f64, s.is_u_periodic() as i32 as f64, s.is_v_periodic() as i32 as f64]);
    o.push((s.is_u_rational() || s.is_v_rational()) as i32 as f64);
    o.extend([s.nb_u_poles() as f64, s.nb_v_poles() as f64]);
    for u in 1..=s.nb_u_poles() {
        for v in 1..=s.nb_v_poles() {
            let p = s.pole(u, v)?;
            o.extend([p.x(), p.y(), p.z()]);
        }
    }
    for u in 1..=s.nb_u_poles() {
        for v in 1..=s.nb_v_poles() {
            o.push(s.weight(u, v)?);
        }
    }
    o.push(s.nb_u_knots() as f64);
    o.extend(s.u_knots());
    o.extend(s.u_multiplicities().iter().map(|&m| m as f64));
    o.push(s.nb_v_knots() as f64);
    o.extend(s.v_knots());
    o.extend(s.v_multiplicities().iter().map(|&m| m as f64));
    Ok(())
}

fn param(x: f64) -> ParameterisationType {
    ParameterisationType::from_index(x as i32).unwrap()
}

fn bspline3(a: &[f64], i: usize) -> Result<BSplineCurve> {
    match rd(a, i).curve3()? {
        Curve::BSpline(b) => Ok(b),
        _ => unreachable!(),
    }
}
fn bspline2(a: &[f64], i: usize) -> Result<BSplineCurve2d> {
    match rd(a, i).curve2()? {
        Curve2d::BSpline(b) => Ok(b),
        _ => unreachable!(),
    }
}
fn bsurface(a: &[f64], i: usize) -> Result<BSplineSurface> {
    match rd(a, i).surface()? {
        Surface::BSpline(b) => Ok(b),
        _ => unreachable!(),
    }
}

fn run(kind: &str, i: &[f64]) -> Result<Vec<f64>> {
    let mut o = Vec::new();
    match kind {
        "c2b" => put_b3(&mut o, &g3::curve_to_bspline_curve(&rd(i, 1).curve3()?, param(i[0]))?)?,
        "c2b2" => put_b2(&mut o, &g2::curve_to_bspline_curve(&rd(i, 1).curve2()?, param(i[0]))?)?,
        "split" => {
            let b = bspline3(i, 4)?;
            let r = if i[0] == 0. {
                g3::split_bspline_curve_knots(&b, i[1] as i32, i[2] as i32, i[3] != 0.)?
            } else {
                g3::split_bspline_curve_params(&b, i[1], i[2], 1e-9, i[3] != 0.)?
            };
            put_b3(&mut o, &r)?;
        }
        "split2" => {
            let b = bspline2(i, 4)?;
            let r = if i[0] == 0. {
                g2::split_bspline_curve_knots(&b, i[1] as i32, i[2] as i32, i[3] != 0.)?
            } else {
                g2::split_bspline_curve_params(&b, i[1], i[2], 1e-9, i[3] != 0.)?
            };
            put_b2(&mut o, &r)?;
        }
        "ksplit" => o.extend(g3::bspline_curve_knot_splitting(&bspline3(i, 1)?, i[0] as i32)?.iter().map(|&k| k as f64)),
        "ksplit2" => o.extend(g2::bspline_curve_knot_splitting(&bspline2(i, 1)?, i[0] as i32)?.iter().map(|&k| k as f64)),
        "tobez" => {
            let b = bspline3(i, 4)?;
            let cv = if i[0] == 0. { g3::BSplineCurveToBezierCurve::new(&b)? } else { g3::BSplineCurveToBezierCurve::with_range(&b, i[1], i[2], i[3])? };
            o.push(cv.nb_arcs() as f64);
            for k in 1..=cv.nb_arcs() {
                let a = cv.arc(k)?;
                o.extend([a.degree() as f64, a.is_rational() as i32 as f64]);
                for j in 1..=a.nb_poles() {
                    let p = a.pole(j)?;
                    o.extend([p.x(), p.y(), p.z()]);
                }
                for j in 1..=a.nb_poles() {
                    o.push(a.weight(j)?);
                }
            }
            o.extend(cv.knots());
        }
        "tobez2" => {
            let b = bspline2(i, 4)?;
            let cv = if i[0] == 0. { g2::BSplineCurveToBezierCurve2d::new(&b)? } else { g2::BSplineCurveToBezierCurve2d::with_range(&b, i[1], i[2], i[3])? };
            o.push(cv.nb_arcs() as f64);
            for k in 1..=cv.nb_arcs() {
                let a = cv.arc(k)?;
                o.extend([a.degree() as f64, a.is_rational() as i32 as f64]);
                for j in 1..=a.nb_poles() {
                    let p = a.pole(j)?;
                    o.extend([p.x(), p.y()]);
                }
                for j in 1..=a.nb_poles() {
                    o.push(a.weight(j)?);
                }
            }
            o.extend(cv.knots());
        }
        "comp" => {
            let (nc, after, with_ratio, min_m, tol) = (i[1] as usize, i[2] != 0., i[3] != 0., i[4] as i32, i[5]);
            let mut cc = g3::CompCurveToBSplineCurve::new(param(i[0]));
            let mut r = rd(i, 6);
            for _ in 0..nc {
                let c = r.curve3()?;
                o.push(cc.add(&c, tol, after, with_ratio, min_m)? as i32 as f64);
            }
            put_b3(&mut o, cc.bspline_curve().unwrap())?;
        }
        "comp2" => {
            let (nc, after, tol) = (i[1] as usize, i[2] != 0., i[5]);
            let mut cc = g2::CompCurveToBSplineCurve2d::new(param(i[0]));
            let mut r = rd(i, 6);
            for _ in 0..nc {
                let c = r.curve2()?;
                o.push(cc.add(&c, tol, after)? as i32 as f64);
            }
            put_b2(&mut o, cc.bspline_curve().unwrap())?;
        }
        "s2b" => put_s(&mut o, &g3::surface_to_bspline_surface(&rd(i, 0).surface()?)?)?,
        "ssplit" => {
            let b = bsurface(i, 8)?;
            let r = match i[0] as i32 {
                0 => g3::split_bspline_surface_knots(&b, i[1] as i32, i[2] as i32, i[3] as i32, i[4] as i32, i[5] != 0., i[6] != 0.)?,
                1 => g3::split_bspline_surface_knots_dir(&b, i[1] as i32, i[2] as i32, i[5] != 0., i[6] != 0.)?,
                2 => g3::split_bspline_surface_params(&b, i[1], i[2], i[3], i[4], i[7], i[5] != 0., i[6] != 0.)?,
                _ => g3::split_bspline_surface_params_dir(&b, i[1], i[2], i[5] != 0., i[7], i[6] != 0.)?,
            };
            put_s(&mut o, &r)?;
        }
        "sksplit" => {
            let (u, v) = g3::bspline_surface_knot_splitting(&bsurface(i, 2)?, i[0] as i32, i[1] as i32)?;
            o.push(u.len() as f64);
            o.extend(u.iter().map(|&k| k as f64));
            o.push(v.is_none() as i32 as f64);
            if let Some(v) = v {
                o.push(v.len() as f64);
                o.extend(v.iter().map(|&k| k as f64));
            }
        }
        "stobez" => {
            let b = bsurface(i, 6)?;
            let cv = if i[0] == 0. {
                g3::BSplineSurfaceToBezierSurface::new(&b)?
            } else {
                g3::BSplineSurfaceToBezierSurface::with_range(&b, i[1], i[2], i[3], i[4], i[5])?
            };
            o.extend([cv.nb_u_patches() as f64, cv.nb_v_patches() as f64]);
            for a in 1..=cv.nb_u_patches() {
                for c in 1..=cv.nb_v_patches() {
                    let p = cv.patch(a, c)?;
                    o.extend([p.u_degree() as f64, p.v_degree() as f64]);
                    for x in 1..=p.nb_u_poles() {
                        for y in 1..=p.nb_v_poles() {
                            let q = p.pole(x, y)?;
                            o.extend([q.x(), q.y(), q.z()]);
                        }
                    }
                    for x in 1..=p.nb_u_poles() {
                        for y in 1..=p.nb_v_poles() {
                            o.push(p.weight(x, y)?);
                        }
                    }
                }
            }
        }
        "compbs" => {
            let (variant, nbu, nbv, tol, remove) = (i[0] as i32, i[1] as usize, i[2] as usize, i[3], i[4] != 0.);
            let (uc, vc) = (i[5] as i32, i[6] as i32);
            let uk = &i[7..8 + nbu];
            let vk = &i[8 + nbu..9 + nbu + nbv];
            let mut r = rd(i, 9 + nbu + nbv);
            let mut b = Vec::new();
            for _ in 0..nbu * nbv {
                match r.surface()? {
                    Surface::Bezier(s) => b.push(s),
                    _ => unreachable!(),
                }
            }
            let c = match variant {
                0 => CompBezierSurfacesToBSplineSurface::new(&b, nbv)?,
                1 => CompBezierSurfacesToBSplineSurface::with_tolerance(&b, nbv, tol, remove)?,
                _ => CompBezierSurfacesToBSplineSurface::with_knots(&b, nbv, uk, vk, uc, vc, tol)?,
            };
            o.extend([c.done as i32 as f64, c.u_degree as f64, c.v_degree as f64, c.nb_u_poles as f64, c.nb_v_poles as f64]);
            for p in &c.poles {
                o.extend([p.x(), p.y(), p.z()]);
            }
            o.push(c.u_knots.len() as f64);
            o.extend(&c.u_knots);
            o.extend(c.u_mults.iter().map(|&m| m as f64));
            o.push(c.v_knots.len() as f64);
            o.extend(&c.v_knots);
            o.extend(c.v_mults.iter().map(|&m| m as f64));
        }
        _ => panic!("unknown kind {kind}"),
    }
    Ok(o)
}

fn check(name: &str) {
    let mut st: BTreeMap<String, (Agreement, u64, u64)> = BTreeMap::new();
    let mut failures = Vec::new();
    for (n, c) in golden(name).iter().enumerate() {
        let kind = c["k"].as_str().unwrap();
        let input: Vec<f64> = c["in"].as_array().unwrap().iter().map(f).collect();
        let got = run(kind, &input);
        let s = st.entry(kind.to_string()).or_default();
        match (c.get("e").is_some(), got) {
            (true, Err(_)) => s.1 += 1,
            (true, Ok(_)) => failures.push(format!("case {n} ({kind}): OCCT throws, Rust returned a value")),
            (false, Err(e)) => failures.push(format!("case {n} ({kind}): Rust error {e:?}, OCCT returned a value")),
            (false, Ok(o)) => {
                let want = fs(&c["out"]);
                if o.len() != want.len() {
                    failures.push(format!("case {n} ({kind}): output length {} vs {}", o.len(), want.len()));
                    continue;
                }
                s.0.check_all(&format!("case {n} {kind}"), &o, &want);
                s.2 += 1;
            }
        }
    }
    for f in failures.iter().take(30) {
        eprintln!("{f}");
    }
    let mut total = (0u64, 0u64);
    for (k, (a, e, ok)) in &st {
        eprintln!("{k}: {ok} cases compared, {e} errors agreed");
        total.0 += a.compared;
        total.1 += a.exact;
    }
    eprintln!("{name} total: {} values, {} bit-identical", total.0, total.1);
    assert!(failures.is_empty(), "{} cases disagree", failures.len());
    for (k, (a, _, _)) in &st {
        a.assert_within(k, 0);
    }
}

#[test]
fn convert_geom_curves() {
    check("convert_geom");
}

#[test]
fn convert_geom_surfaces() {
    check("convert_geom_surf");
}
