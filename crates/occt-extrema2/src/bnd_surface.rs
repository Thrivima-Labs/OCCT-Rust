//! GeomBndLib_Surface::Box (GeomBndLib_Surface.cxx and the per-kind evaluators it dispatches to:
//! GeomBndLib_Plane/Cylinder/Cone/Sphere/Torus through occt-bnd, GeomBndLib_BezierSurface.cxx,
//! GeomBndLib_BSplineSurface.cxx, GeomBndLib_SurfaceOfRevolution.cxx, GeomBndLib_SurfaceOfExtrusion.cxx,
//! GeomBndLib_OffsetSurface.cxx, GeomBndLib_OtherSurface.cxx, GeomBndLib_SamplingHelpers.pxx,
//! GeomBndLib_InfiniteHelpers.pxx). BndLib_AddSurface::Add is `surface_box` added to a box.
//!
//! As in OCCT 8, the evaluator is chosen from the Geom surface behind the adaptor when there is one
//! (GeomAdaptor_Surface, or the transformed surface of a GeomAdaptor_TransformedSurface / BRepAdaptor_Surface,
//! trimmed surfaces unwrapped); the swept adaptors (GeomAdaptor_SurfaceOfRevolution / LinearExtrusion) have no
//! Geom surface and go by their GetType(): the elementary types they recognise, else GeomBndLib_OtherSurface.

use occt_bnd::geom_bnd_lib::{circle_arc_box, curve_box};
use occt_bnd::geom_bnd_surface::{cone_box, cylinder_box, plane_box, sphere_box};
use occt_bnd::BndBox;
use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{
    BSplineSurface, BezierSurface, GeomAdaptorCurve, GeomCurve, GeomSurface, HSurface, Surface, SurfaceType,
};
use occt_gp::{precision, Ax2, Circ, Dir, Pnt, XYZ};

use crate::grid_eval::{surface_grid, surface_grid_geom, Grid};
use crate::{Error, Result};

/// The evaluator GeomBndLib_Surface holds.
enum Eval<'a> {
    Plane(occt_gp::Pln),
    Cylinder(occt_gp::Cylinder),
    Cone(occt_gp::Cone),
    Sphere(occt_gp::Sphere),
    Torus(occt_gp::Torus),
    Bezier(&'a BezierSurface, &'a HSurface),
    BSpline(&'a BSplineSurface, &'a HSurface),
    Revolution(&'a HSurface),
    Extrusion(&'a HSurface),
    Offset(&'a HSurface),
    /// GeomBndLib_OtherSurface over the adaptor given.
    OtherAdaptor(&'a SurfaceAdaptor),
    /// GeomBndLib_OtherSurface over GeomAdaptor_Surface(handle).
    OtherGeom(&'a HSurface),
}

/// `unwrapSurface`: the basis of nested rectangular trimmed surfaces.
fn unwrap(h: &HSurface) -> &HSurface {
    match &**h {
        Surface::RectangularTrimmed(t) => unwrap(t.basis_surface()),
        _ => h,
    }
}

/// initFromSurfaceType on a (non-trimmed) Geom surface.
fn eval_of_geom(h: &HSurface) -> Result<Eval<'_>> {
    Ok(match &**h {
        Surface::Plane(p) => Eval::Plane(p.pln()),
        Surface::Cylinder(c) => Eval::Cylinder(c.cylinder()),
        Surface::Cone(c) => Eval::Cone(c.cone()?),
        Surface::Sphere(s) => Eval::Sphere(s.sphere()),
        Surface::Torus(t) => Eval::Torus(t.torus()?),
        Surface::Bezier(b) => Eval::Bezier(b, h),
        Surface::BSpline(b) => Eval::BSpline(b, h),
        Surface::Revolution(_) => Eval::Revolution(h),
        Surface::LinearExtrusion(_) => Eval::Extrusion(h),
        Surface::Offset(_) => Eval::Offset(h),
        Surface::RectangularTrimmed(_) => Eval::OtherGeom(h),
    })
}

/// GeomBndLib_Surface(const Adaptor3d_Surface&).
fn eval_of_adaptor<'a>(s: &'a SurfaceAdaptor) -> Result<Eval<'a>> {
    let geom: Option<&HSurface> = match s {
        SurfaceAdaptor::Geom(g) => g.surface(),
        SurfaceAdaptor::Transformed(t) => t.geom_surface_transformed()?,
        SurfaceAdaptor::Extrusion(_) | SurfaceAdaptor::Revolution(_) => None,
    };
    if let Some(h) = geom {
        return eval_of_geom(unwrap(h));
    }
    Ok(match s.get_type()? {
        SurfaceType::Plane => Eval::Plane(s.plane()?),
        SurfaceType::Cylinder => Eval::Cylinder(s.cylinder()?),
        SurfaceType::Cone => Eval::Cone(s.cone()?),
        SurfaceType::Sphere => Eval::Sphere(s.sphere()?),
        SurfaceType::Torus => Eval::Torus(s.torus()?),
        SurfaceType::BezierSurface | SurfaceType::BSplineSurface => {
            return Err(Error::NotImplemented("GeomBndLib_Surface: spline adaptor without a Geom surface"))
        }
        _ => Eval::OtherAdaptor(s),
    })
}

/// GeomBndLib_Surface(S).Box(U1, U2, V1, V2, Tol).
pub fn surface_box(s: &SurfaceAdaptor, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    let e = eval_of_adaptor(s)?;
    eval_box(&e, u1, u2, v1, v2, tol)
}

/// BndLib_AddSurface::Add(S, UMin, UMax, VMin, VMax, Tol, B).
pub fn add_surface(s: &SurfaceAdaptor, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64, b: &mut BndBox) -> Result<()> {
    let r = surface_box(s, u1, u2, v1, v2, tol)?;
    b.add(&r);
    Ok(())
}

/// GeomBndLib_Surface(const Handle(Geom_Surface)&).Box(U1, U2, V1, V2, Tol).
pub fn geom_surface_box(h: &HSurface, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    let e = match &**h {
        Surface::RectangularTrimmed(t) => match &**t.basis_surface() {
            Surface::RectangularTrimmed(_) => Eval::OtherGeom(h),
            _ => eval_of_geom(t.basis_surface())?,
        },
        _ => eval_of_geom(h)?,
    };
    eval_box(&e, u1, u2, v1, v2, tol)
}

fn is_other(h: &HSurface) -> bool {
    match &**h {
        Surface::RectangularTrimmed(t) => matches!(&**t.basis_surface(), Surface::RectangularTrimmed(_)),
        _ => false,
    }
}

fn eval_box(e: &Eval<'_>, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    Ok(match e {
        Eval::Plane(p) => plane_box(p, u1, u2, v1, v2, tol),
        Eval::Cylinder(c) => cylinder_box(c, u1, u2, v1, v2, tol)?,
        Eval::Cone(c) => cone_box(c, u1, u2, v1, v2, tol)?,
        Eval::Sphere(s) => sphere_box(s, u1, u2, v1, v2, tol),
        Eval::Torus(t) => {
            let mut b = BndBox::new();
            occt_bnd::bndlib::add_torus_range(t, u1, u2, v1, v2, tol, &mut b)?;
            b
        }
        Eval::Bezier(g, h) => bezier_box(g, h, u1, u2, v1, v2, tol)?,
        Eval::BSpline(g, h) => bspline_box(g, h, u1, u2, v1, v2, tol)?,
        Eval::Revolution(h) => revolution_box(h, u1, u2, v1, v2, tol)?,
        Eval::Extrusion(h) => extrusion_box(h, u1, u2, v1, v2, tol)?,
        Eval::Offset(h) => offset_box(h, u1, u2, v1, v2, tol)?,
        Eval::OtherAdaptor(s) => {
            let (nu, nv) = (nb_u_samples_range(s, u1, u2)?, nb_v_samples_range(s, v1, v2)?);
            let (us, vs) = (samples(u1, u2, nu), samples(v1, v2, nv));
            grid_box(&surface_grid(s, &us, &vs)?, tol)
        }
        Eval::OtherGeom(h) => other_geom_box(h, u1, u2, v1, v2, tol)?,
    })
}

/// GeomBndLib_OtherSurface(GeomAdaptor_Surface(h)).Box.
fn other_geom_box(h: &HSurface, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    let a = SurfaceAdaptor::Geom(occt_geom::GeomAdaptorSurface::new(h)?);
    let (nu, nv) = (nb_u_samples_range(&a, u1, u2)?, nb_v_samples_range(&a, v1, v2)?);
    let (us, vs) = (samples(u1, u2, nu), samples(v1, v2, nv));
    Ok(grid_box(&surface_grid_geom(h, &us, &vs)?, tol))
}

/// `theMin + ((theMax - theMin) * (i - 1) / (N - 1))`, i = 1..N.
fn samples(a: f64, b: f64, n: i32) -> Vec<f64> {
    (1..=n).map(|i| a + ((b - a) * f64::from(i - 1) / f64::from(n - 1))).collect()
}

fn grid_box(g: &Grid, tol: f64) -> BndBox {
    let mut b = BndBox::new();
    for p in &g.pts {
        b.add_pnt(p);
    }
    b.enlarge(tol);
    b
}

/// RealToInt: truncation towards zero.
fn real_to_int(x: f64) -> i32 {
    x as i32
}

fn shrink(n: i32, d: f64) -> i32 {
    if d < 0.9 {
        let m = real_to_int(d * f64::from(n)) + 1;
        m.max(5)
    } else {
        n
    }
}

/// GeomBndLib_SamplingHelpers::ComputeNbUSamples(S, UMin, UMax).
fn nb_u_samples_range(s: &SurfaceAdaptor, a: f64, b: f64) -> Result<i32> {
    let n = match s.get_type()? {
        SurfaceType::BezierSurface => shrink(2 * s.bezier()?.nb_u_poles(), b - a),
        SurfaceType::BSplineSurface => {
            let g = s.bspline()?;
            let n = 2 * (g.u_degree() + 1) * (g.nb_u_knots() - 1);
            let (umin, umax, _, _) = g.bounds();
            shrink(n, (b - a) / (umax - umin))
        }
        _ => 33,
    };
    Ok(n.min(50))
}

/// GeomBndLib_SamplingHelpers::ComputeNbVSamples(S, VMin, VMax).
fn nb_v_samples_range(s: &SurfaceAdaptor, a: f64, b: f64) -> Result<i32> {
    let n = match s.get_type()? {
        SurfaceType::BezierSurface => shrink(2 * s.bezier()?.nb_v_poles(), b - a),
        SurfaceType::BSplineSurface => {
            let g = s.bspline()?;
            let n = 2 * (g.v_degree() + 1) * (g.nb_v_knots() - 1);
            let (_, _, vmin, vmax) = g.bounds();
            shrink(n, (b - a) / (vmax - vmin))
        }
        _ => 33,
    };
    Ok(n.min(50))
}

/// GeomBndLib_BezierSurface / BSplineSurface sampled path: GeomGridEval on GeomAdaptor_Surface(myGeom) with
/// ComputeNbU/VSamples(adaptor) (the whole-surface counts).
fn spline_sampled_box(h: &HSurface, nu: i32, nv: i32, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    let (nu, nv) = (nu.min(50), nv.min(50));
    let (us, vs) = (samples(u1, u2, nu), samples(v1, v2, nv));
    Ok(grid_box(&surface_grid_geom(h, &us, &vs)?, tol))
}

/// GeomBndLib_BezierSurface::Box.
fn bezier_box(g: &BezierSurface, h: &HSurface, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    let ptol = precision::parametric(precision::confusion());
    let (a1, a2, b1, b2) = g.bounds();
    if (u1 - a1).abs() <= ptol && (v1 - b1).abs() <= ptol && (u2 - a2).abs() <= ptol && (v2 - b2).abs() <= ptol {
        let mut b = BndBox::new();
        for p in g.poles() {
            b.add_pnt(p);
        }
        b.enlarge(tol);
        return Ok(b);
    }
    spline_sampled_box(h, 2 * g.nb_u_poles(), 2 * g.nb_v_poles(), u1, u2, v1, v2, tol)
}

/// GeomBndLib_BSplineSurface::Box.
fn bspline_box(g: &BSplineSurface, h: &HSurface, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    let ptol = precision::parametric(precision::confusion());
    let (umin_p, umax_p, vmin_p, vmax_p) = g.bounds();
    let out = (u1 - umin_p) < -ptol || (v1 - vmin_p) < -ptol || (u2 - umax_p) > ptol || (v2 - vmax_p) > ptol;
    if out {
        let nu = 2 * (g.u_degree() + 1) * (g.nb_u_knots() - 1);
        let nv = 2 * (g.v_degree() + 1) * (g.nb_v_knots() - 1);
        return spline_sampled_box(h, nu, nv, u1, u2, v1, v2, tol);
    }
    let mut b = BndBox::new();
    let nu = g.nb_u_poles();
    let nv = g.nb_v_poles();
    let (mut ui0, mut ui1, mut vi0, mut vi1) = (1, nu, 1, nv);
    let up = g.is_u_periodic();
    let vp = g.is_v_periodic();
    if u1 > umin_p || u2 < umax_p {
        (ui0, ui1) = poles_indexes(g.u_knots(), g.u_multiplicities(), g.u_degree(), u1, u2, nu, up);
    }
    if v1 > vmin_p || v2 < vmax_p {
        (vi0, vi1) = poles_indexes(g.v_knots(), g.v_multiplicities(), g.v_degree(), v1, v2, nv, vp);
    }
    for i in ui0..=ui1 {
        let mut ip = i;
        if up && ip > nu {
            ip -= nu;
        }
        for j in vi0..=vi1 {
            let mut jp = j;
            if vp && jp > nv {
                jp -= nv;
            }
            b.add_pnt(&g.pole(ip, jp)?);
        }
    }
    b.enlarge(tol);
    Ok(b)
}

/// ComputePolesIndexes of GeomBndLib_BSplineSurface.cxx.
fn poles_indexes(knots: &[f64], mults: &[i32], degree: i32, min: f64, max: f64, max_pole: i32, periodic: bool) -> (i32, i32) {
    let n = knots.len() as i32;
    let mut lo = occt_bspl::bsplclib::hunt(knots, min).clamp(1, n);
    let mut hi = occt_bspl::bsplclib::hunt(knots, max) + 1;
    hi = hi.clamp(1, n);
    let mult = mults[hi as usize - 1];
    lo = occt_bspl::bsplclib::pole_index(degree, lo, periodic, mults) + 1;
    lo = lo.max(1);
    hi = occt_bspl::bsplclib::pole_index(degree, hi, periodic, mults) + 1;
    hi += degree - mult;
    if !periodic {
        hi = hi.min(max_pole);
    }
    (lo, hi)
}

/// The clamping of a range to a non-periodic basis curve shared by the swept evaluators.
fn clamp_range(c: &occt_geom::Curve, a: f64, b: f64) -> (f64, f64) {
    let (mut a, mut b) = (a, b);
    if !c.is_periodic() {
        let (f, l) = (c.first_parameter(), c.last_parameter());
        if a < f {
            a = f;
        } else if a > l {
            a = l;
        }
        if b < f {
            b = f;
        } else if b > l {
            b = l;
        }
        if a > b {
            std::mem::swap(&mut a, &mut b);
        }
    }
    (a, b)
}

/// GeomBndLib_Curve(basis).Box(a, b, 0): `Ok(None)` stands for the Standard_Failure that sends the swept
/// evaluators to their GeomBndLib_OtherSurface fallback.
fn basis_box(c: &occt_geom::HCurve, a: f64, b: f64) -> Result<Option<BndBox>> {
    let ad = match GeomAdaptorCurve::new(c) {
        Ok(a) => a,
        Err(_) => return Ok(None),
    };
    match curve_box(&ad, a, b, 0.) {
        Ok(b) => Ok(Some(b)),
        Err(occt_bnd::Error::Failure(m)) => Err(Error::NotImplemented(m)),
        Err(_) => Ok(None),
    }
}

/// GeomBndLib_SurfaceOfRevolution::Box.
fn revolution_box(h: &HSurface, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    let Surface::Revolution(r) = &**h else { unreachable!() };
    let basis = r.basis_curve();
    let axis = r.axis();
    let (origin, axis_dir) = (*axis.location(), *axis.direction());
    let vf = basis.first_parameter();
    let vl = basis.last_parameter();
    let vmin = if precision::is_negative_infinite(v1) { vf } else { v1 };
    let vmax = if precision::is_positive_infinite(v2) { vl } else { v2 };
    let (vmin, vmax) = clamp_range(basis, vmin, vmax);
    match basis_box(basis, vmin, vmax)? {
        Some(cb) if !cb.is_void() => build_revolution_box(&cb, &origin, &axis_dir, u1, u2, tol),
        _ => other_geom_box(h, u1, u2, v1, v2, tol),
    }
}

fn add_revolution_circle(origin: &Pnt, axis_dir: &Dir, basis_pt: &Pnt, u1: f64, u2: f64, b: &mut BndBox) -> Result<()> {
    let delta = basis_pt.xyz().subtracted(origin.xyz());
    let hh = delta.dot(axis_dir.xyz());
    let center = origin.xyz().added(axis_dir.xyz().multiplied(hh));
    let radial = basis_pt.xyz().subtracted(center);
    let radius = radial.modulus();
    if radius < precision::confusion() {
        b.add_pnt(basis_pt);
        return Ok(());
    }
    let xdir = Dir::from_xyz(radial)?;
    let ax2 = Ax2::new(Pnt::from_xyz(center), *axis_dir, xdir)?;
    let circ = Circ::new(ax2, radius)?;
    b.add(&circle_arc_box(&circ, u1, u2, 0.));
    Ok(())
}

fn corners8(l: [f64; 6]) -> [Pnt; 8] {
    // aXVals / aYVals / aZVals loops: x outer, then y, then z.
    let xs = [l[0], l[1]];
    let ys = [l[2], l[3]];
    let zs = [l[4], l[5]];
    let mut out = [Pnt::new(0., 0., 0.); 8];
    let mut k = 0;
    for x in xs {
        for y in ys {
            for z in zs {
                out[k] = Pnt::new(x, y, z);
                k += 1;
            }
        }
    }
    out
}

fn copy_open(from: &BndBox, to: &mut BndBox) {
    if from.is_open_x_min() {
        to.open_x_min();
    }
    if from.is_open_x_max() {
        to.open_x_max();
    }
    if from.is_open_y_min() {
        to.open_y_min();
    }
    if from.is_open_y_max() {
        to.open_y_max();
    }
    if from.is_open_z_min() {
        to.open_z_min();
    }
    if from.is_open_z_max() {
        to.open_z_max();
    }
}

fn build_revolution_box(cb: &BndBox, origin: &Pnt, axis_dir: &Dir, u1: f64, u2: f64, tol: f64) -> Result<BndBox> {
    let mut b = BndBox::new();
    if cb.is_void() {
        b.enlarge(tol);
        return Ok(b);
    }
    if cb.is_open() {
        if cb.has_finite_part() {
            let f = cb.finite_part();
            for p in corners8(f.limits()) {
                add_revolution_circle(origin, axis_dir, &p, u1, u2, &mut b)?;
            }
        }
        copy_open(cb, &mut b);
        b.enlarge(tol);
        return Ok(b);
    }
    for p in corners8(cb.limits()) {
        add_revolution_circle(origin, axis_dir, &p, u1, u2, &mut b)?;
    }
    b.enlarge(tol);
    Ok(b)
}

/// GeomBndLib_InfiniteHelpers::OpenMin / OpenMax / OpenMinMax (gp_Dir, Bnd_Box).
fn open_dir(d: &Dir, b: &mut BndBox, min: bool, max: bool) {
    let ang = precision::angular();
    let axes = [(occt_gp::gp::DX, d.x()), (occt_gp::gp::DY, d.y()), (occt_gp::gp::DZ, d.z())];
    for (k, (ax, c)) in axes.iter().enumerate() {
        if d.is_parallel(ax, ang) {
            let pos = *c > 0.;
            // (min side opened, max side opened) for this axis
            let (lo, hi) = match (min, max) {
                (true, true) => (true, true),
                (true, false) => (pos, !pos),
                _ => (!pos, pos),
            };
            match k {
                0 => {
                    if hi {
                        b.open_x_max();
                    }
                    if lo {
                        b.open_x_min();
                    }
                }
                1 => {
                    if hi {
                        b.open_y_max();
                    }
                    if lo {
                        b.open_y_min();
                    }
                }
                _ => {
                    if hi {
                        b.open_z_max();
                    }
                    if lo {
                        b.open_z_min();
                    }
                }
            }
            return;
        }
    }
    if min {
        b.open_x_min();
        b.open_y_min();
        b.open_z_min();
    }
    if max {
        b.open_x_max();
        b.open_y_max();
        b.open_z_max();
    }
}

fn add_shifted(b: &mut BndBox, l: [f64; 6], d: &XYZ, v: f64) {
    let sh = d.multiplied(v);
    b.add_pnt(&Pnt::new(l[0] + sh.x(), l[2] + sh.y(), l[4] + sh.z()));
    b.add_pnt(&Pnt::new(l[1] + sh.x(), l[3] + sh.y(), l[5] + sh.z()));
}

fn build_extrusion_box(cb: &BndBox, dir: &Dir, v1: f64, v2: f64, tol: f64) -> BndBox {
    let mut b = BndBox::new();
    if cb.is_void() {
        b.enlarge(tol);
        return b;
    }
    let dxyz = dir.xyz();
    let vmin_inf = precision::is_negative_infinite(v1);
    let vmax_inf = precision::is_positive_infinite(v2);
    if cb.is_open() {
        copy_open(cb, &mut b);
        if vmin_inf && vmax_inf {
            open_dir(dir, &mut b, true, true);
        } else if vmin_inf {
            open_dir(dir, &mut b, true, false);
        } else if vmax_inf {
            open_dir(dir, &mut b, false, true);
        }
        if cb.has_finite_part() {
            let l = cb.finite_part().limits();
            if !vmin_inf {
                add_shifted(&mut b, l, &dxyz, v1);
            }
            if !vmax_inf {
                add_shifted(&mut b, l, &dxyz, v2);
            }
        }
        b.enlarge(tol);
        return b;
    }
    if vmin_inf && vmax_inf {
        b.add(cb);
        open_dir(dir, &mut b, true, true);
        b.enlarge(tol);
        return b;
    }
    let l = cb.limits();
    if vmin_inf {
        open_dir(dir, &mut b, true, false);
        add_shifted(&mut b, l, &dxyz, v2);
    } else if vmax_inf {
        open_dir(dir, &mut b, false, true);
        add_shifted(&mut b, l, &dxyz, v1);
    } else {
        add_shifted(&mut b, l, &dxyz, v1);
        add_shifted(&mut b, l, &dxyz, v2);
    }
    b.enlarge(tol);
    b
}

/// GeomBndLib_SurfaceOfExtrusion::Box.
fn extrusion_box(h: &HSurface, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    let Surface::LinearExtrusion(e) = &**h else { unreachable!() };
    let basis = e.basis_curve();
    let dir = *e.direction();
    let (c1, c2) = clamp_range(basis, u1, u2);
    match basis_box(basis, c1, c2)? {
        Some(cb) if !cb.is_void() => Ok(build_extrusion_box(&cb, &dir, v1, v2, tol)),
        _ => other_geom_box(h, u1, u2, v1, v2, tol),
    }
}

/// GeomBndLib_OffsetSurface::Box.
fn offset_box(h: &HSurface, u1: f64, u2: f64, v1: f64, v2: f64, tol: f64) -> Result<BndBox> {
    let Surface::Offset(o) = &**h else { unreachable!() };
    if let Some(eq) = o.surface()? {
        let eq: HSurface = std::sync::Arc::new(eq);
        if !is_other(&eq) {
            return geom_surface_box(&eq, u1, u2, v1, v2, tol);
        }
    }
    let basis = o.basis_surface();
    let off = o.offset().abs();
    let mut b = geom_surface_box(basis, u1, u2, v1, v2, 0.)?;
    b.enlarge(off);
    b.enlarge(tol);
    Ok(b)
}

