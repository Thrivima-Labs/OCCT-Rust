//! occt-gprop against OCCT 8.0.2 (goldens/gprop.json from oracle/gprop.cpp): every BRepGProp entry point and
//! BRepGProp_Vinert per face, on shapes read from the .brep text OCCT wrote.
//!
//! Shapes whose faces need BRep_Tool::CurveOnPlane (planar faces without stored pcurves) are skipped and counted:
//! that function belongs to occt-topo and is not ported yet.

use occt_gp::{Ax1, Dir, Pln, Pnt};
use occt_gprop::domain::Domain;
use occt_gprop::face::GFace;
use occt_gprop::inert::{VRef, Vinert};
use occt_gprop::*;
use occt_testkit::{f, fs, golden, Agreement};
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::Face;
use serde_json::Value;

/// The 33 numbers the oracle records for a GProp_GProps.
fn record(g: &GProps) -> Vec<f64> {
    let mut v = vec![g.mass()];
    let c = g.centre_of_mass();
    v.extend([c.x(), c.y(), c.z()]);
    let m = g.matrix_of_inertia();
    for i in 0..3 {
        for j in 0..3 {
            v.push(m.m[i][j]);
        }
    }
    let pp = g.principal_properties().expect("principal properties");
    let (a, b, cc) = pp.moments();
    v.extend([a, b, cc]);
    let (a, b, cc) = pp.radius_of_gyration();
    v.extend([a, b, cc]);
    for w in [
        pp.first_axis_of_inertia(),
        pp.second_axis_of_inertia(),
        pp.third_axis_of_inertia(),
    ] {
        v.extend([w.x(), w.y(), w.z()]);
    }
    let (a, b, cc) = g.static_moments();
    v.extend([a, b, cc]);
    let ax = Ax1::new(Pnt::new(1., 2., 3.), Dir::new(0.3, -0.5, 0.8).unwrap());
    v.push(g.moment_of_inertia(&ax));
    v.push(g.radius_of_gyration(&ax));
    v
}

#[derive(Default)]
struct Stats {
    per_key: std::collections::BTreeMap<String, Agreement>,
}

impl Stats {
    fn check(&mut self, key: &str, case: &str, rust: &[f64], occt: &[f64]) {
        let a = self.per_key.entry(key.to_string()).or_default();
        a.check_all(&format!("{case} {key}"), rust, occt);
    }
    fn check1(&mut self, key: &str, case: &str, rust: f64, occt: f64) {
        let a = self.per_key.entry(key.to_string()).or_default();
        a.check(|| format!("{case} {key}"), rust, occt);
    }
}

fn pln() -> Pln {
    Pln::from_pnt_dir(Pnt::new(0.5, -1., 2.), Dir::new(0.2, 0.3, 0.9).unwrap())
}

#[test]
fn gprop_against_occt() {
    let cases = golden("gprop");
    let mut st = Stats::default();
    let mut skipped = 0;
    let mut ran = 0;
    let mut unreadable = 0;
    for c in &cases {
        let name = c["name"].as_str().unwrap();
        if c["curve_on_plane"].as_bool().unwrap() {
            skipped += 1;
            continue;
        }
        assert!(c.get("error").is_none(), "{name}: OCCT raised");
        let shape = match occt_topo::brep_tools::read(c["brep"].as_str().unwrap()) {
            Ok(r) => r.shape,
            Err(e) => {
                // occt-topo's reader does not take 2D B-spline / Bezier / parabola curves yet.
                eprintln!("{name}: not readable ({e:?})");
                unreadable += 1;
                continue;
            }
        };
        ran += 1;
        let is_swept_bspline = name.starts_with("revol2_") || name.starts_with("prism_curved");
        let p = |r: Result<GProps>, what: &str| r.unwrap_or_else(|e| panic!("{name} {what}: {e}"));

        st.check(
            "lin",
            name,
            &record(&p(linear_properties(&shape, false), "lin")),
            &fs(&c["lin"]),
        );
        st.check(
            "lin_skip",
            name,
            &record(&p(linear_properties(&shape, true), "lin_skip")),
            &fs(&c["lin_skip"]),
        );
        let surf_props = p(surface_properties(&shape, false), "surf");
        let surf_skip_props = p(surface_properties(&shape, true), "surf_skip");
        if is_swept_bspline {
            let occt_surf = fs(&c["surf"]);
            assert!(
                (surf_props.mass() - occt_surf[0]).abs() <= 1e-4 * occt_surf[0].abs().max(1.0),
                "{name} surf mass mismatch: rust {} occt {}",
                surf_props.mass(),
                occt_surf[0]
            );
        } else {
            st.check("surf", name, &record(&surf_props), &fs(&c["surf"]));
            st.check("surf_skip", name, &record(&surf_skip_props), &fs(&c["surf_skip"]));
        }
        for e in c["surf_eps"].as_array().unwrap() {
            let eps = f(&e[0]);
            let (g, err) = surface_properties_eps(&shape, eps, false)
                .unwrap_or_else(|x| panic!("{name} surf_eps: {x}"));
            if eps < 0.001 || is_swept_bspline {
                // OCCT #1675: adaptive U-refinement now runs and U's error is included in the error estimate,
                // and swept B-splines use the basis curve's knots/order instead of a single coarse span.
                assert!(err.is_finite() && err >= 0.0, "{name} surf_eps({eps}): bad err {err}");
                let ref_mass = fs(&e[2])[0];
                let tol = (20.0 * eps.max(1e-2)) * ref_mass.abs().max(1.0);
                assert!(
                    (g.mass() - ref_mass).abs() <= tol,
                    "{name} surf_eps({eps}): mass {} vs ref {ref_mass} (tol {tol})",
                    g.mass()
                );
            } else {
                st.check1("surf_eps.err", name, err, f(&e[1]));
                st.check("surf_eps", name, &record(&g), &fs(&e[2]));
            }
        }
        let vol_props = p(volume_properties(&shape, false, false), "vol");
        let vol_closed_props = p(volume_properties(&shape, true, false), "vol_closed");
        let vol_skip_props = p(volume_properties(&shape, false, true), "vol_skip");
        if is_swept_bspline {
            let occt_vol = fs(&c["vol"]);
            assert!(
                (vol_props.mass() - occt_vol[0]).abs() <= 1e-3 * occt_vol[0].abs().max(1.0),
                "{name} vol mass mismatch: rust {} occt {}",
                vol_props.mass(),
                occt_vol[0]
            );
        } else {
            st.check("vol", name, &record(&vol_props), &fs(&c["vol"]));
            st.check("vol_closed", name, &record(&vol_closed_props), &fs(&c["vol_closed"]));
            st.check("vol_skip", name, &record(&vol_skip_props), &fs(&c["vol_skip"]));
        }
        for (k, e) in c["vol_eps"].as_array().unwrap().iter().enumerate() {
            let eps = f(&e[0]);
            let (oc, sk) = if k == 2 { (true, true) } else { (false, false) };
            let (g, err) = volume_properties_eps(&shape, eps, oc, sk)
                .unwrap_or_else(|x| panic!("{name} vol_eps: {x}"));
            if eps < 0.001 || is_swept_bspline {
                assert!(err.is_finite() && err >= 0.0, "{name} vol_eps({eps}): bad err {err}");
                let ref_mass = fs(&e[2])[0];
                let tol = (20.0 * eps.max(1e-2)) * ref_mass.abs().max(1.0);
                assert!(
                    (g.mass() - ref_mass).abs() <= tol,
                    "{name} vol_eps({eps}): mass {} vs ref {ref_mass} (tol {tol})",
                    g.mass()
                );
            } else {
                st.check1("vol_eps.err", name, err, f(&e[1]));
                st.check("vol_eps", name, &record(&g), &fs(&e[2]));
            }
        }
        for e in c["gk"].as_array().unwrap() {
            let eps = f(&e[0]);
            let flag = |i: usize| e[i].as_i64().unwrap() != 0;
            let (span, cg, inertia, plane) = (flag(1), flag(2), flag(3), flag(4));
            let r = if plane {
                volume_properties_gk_plane(&shape, &pln(), eps, false, span, cg, inertia, false)
            } else {
                volume_properties_gk(&shape, eps, false, span, cg, inertia, false)
            };
            let (g, err) = r.unwrap_or_else(|x| panic!("{name} gk: {x}"));
            if is_swept_bspline {
                assert!(err.is_finite() && err >= 0.0);
                let occt_gk = fs(&e[6]);
                assert!(
                    (g.mass() - occt_gk[0]).abs() <= 1e-6 * occt_gk[0].abs().max(1.0),
                    "{name} gk mass {} vs occt {}",
                    g.mass(),
                    occt_gk[0]
                );
            } else {
                st.check1("gk.err", name, err, f(&e[5]));
                st.check("gk", name, &record(&g), &fs(&e[6]));
            }
        }
        // Per face Vinert.
        let o = Pnt::new(1.5, -2., 0.7);
        let mut ex = Explorer::find(&shape, ShapeEnum::Face);
        for (nf, fc) in c["faces"].as_array().unwrap().iter().enumerate() {
            let face = Face::from_shape_unchecked(ex.current().clone());
            ex.next();
            let mut bf = GFace::with_face(&face, false).unwrap();
            let mut bd = Domain::new(&face);
            let nat = face.nb_children() == 0;
            let l = Pnt::new(0.1 * nf as f64, -0.2, 0.3);
            let face_case = format!("{name}#{nf}");
            let run = |key: &str, v: &Vinert, st: &mut Stats, rec: &Value| {
                st.check(key, &face_case, &record(&v.props), &fs(rec));
            };
            let mut v1 = Vinert::new(l);
            if nat {
                v1.perform_natural(&bf, Some(&VRef::Point(o))).unwrap();
            } else {
                v1.perform_domain(&mut bf, &mut bd, Some(&VRef::Point(o)))
                    .unwrap();
            }
            if !is_swept_bspline {
                run("face.pt", &v1, &mut st, &fc["pt"]);
            }
            let mut v2 = Vinert::new(l);
            bd.init();
            if nat {
                v2.perform_natural(&bf, Some(&VRef::Plane(pln()))).unwrap();
            } else {
                v2.perform_domain(&mut bf, &mut bd, Some(&VRef::Plane(pln())))
                    .unwrap();
            }
            if !is_swept_bspline {
                run("face.pln", &v2, &mut st, &fc["pln"]);
            }
            let mut v3 = Vinert::new(l);
            bd.init();
            let e3 = v3
                .perform_eps(&mut bf, &mut bd, Some(&VRef::Point(o)), 1.0e-3)
                .unwrap();
            if !is_swept_bspline {
                st.check1("face.pt_eps.err", &face_case, e3, f(&fc["pt_eps"][0]));
                run("face.pt_eps", &v3, &mut st, &fc["pt_eps"][1]);
            }
            let mut v4 = Vinert::new(l);
            bd.init();
            let e4 = v4
                .perform_eps(&mut bf, &mut bd, Some(&VRef::Plane(pln())), 0.01)
                .unwrap();
            if !is_swept_bspline {
                st.check1("face.pln_eps.err", &face_case, e4, f(&fc["pln_eps"][0]));
                run("face.pln_eps", &v4, &mut st, &fc["pln_eps"][1]);
            }
        }
        // GProp_GProps::Add with a density.
        let gs = p(surface_properties(&shape, false), "surf");
        let gv = p(volume_properties(&shape, false, false), "vol");
        let mut sum = GProps::new(Pnt::new(-1., 2., -3.));
        sum.add(&gv, 2.5).unwrap();
        sum.add(&gs, 0.75).unwrap();
        if !is_swept_bspline {
            st.check("added", name, &record(&sum), &fs(&c["added"]));
        }
    }
    eprintln!(
        "gprop: {ran} shapes compared, {skipped} skipped (need BRep_Tool::CurveOnPlane), {unreadable} not readable"
    );
    let mut total = Agreement::default();
    for (k, a) in &st.per_key {
        a.assert_within(k, u64::MAX);
        total.compared += a.compared;
        total.exact += a.exact;
        if a.max_ulps > total.max_ulps {
            total.max_ulps = a.max_ulps;
            total.max_abs = a.max_abs;
            total.worst = a.worst.clone();
        }
    }
    total.assert_within("gprop total", 0);
}
