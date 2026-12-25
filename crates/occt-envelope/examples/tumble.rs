//! Tumbling-torus sweeps: volume, area and time. `cargo run --release --example tumble -- NAME`
// 0.7071 is the benchmark's own number, not 1/√2
#![allow(clippy::approx_constant, clippy::type_complexity)]
use occt_envelope::canal::{CanalTool, CircleSpine};
use occt_envelope::{sweep_canal_report, CompoundMotion};
use occt_gprop::brep_gprop::{surface_properties, surface_properties_eps, volume_properties, volume_properties_eps};

fn lean(l: f64, a: f64, h: f64) -> ([f64; 3], [f64; 3]) {
    let (l, a) = (l.to_radians(), a.to_radians());
    ([0.0, h * l.cos(), h * l.sin()], [a.cos(), a.sin() * l.cos(), a.sin() * l.sin()])
}

fn main() {
    let name = std::env::args().nth(1).unwrap_or_else(|| "thin".into());
    // (centre, tube, (q, u), ka, kb, deg0, deg1)
    let (c, r, (q, u), ka, kb, d0, d1): ([f64; 3], f64, ([f64; 3], [f64; 3]), f64, f64, f64, f64) = match name.as_str() {
        "torus" => ([3.0, 0.0, 2.0], 0.5, ([0.0, 0.5, 0.5], [1.0, 0.0, 0.0]), 0.25, -1.0, -75.0, 75.0),
        "thin" => ([3.0, 0.0, 2.0], 0.015, lean(45.0, 0.0, 0.5f64.sqrt()), 0.25, -1.0, -75.0, 75.0),
        "half" => ([3.0, 0.0, 2.0], 0.16, lean(30.0, 20.0, 0.7071), 0.375, -1.0, -90.0, 90.0),
        "full" => ([3.0, 0.0, 2.0], 0.16, lean(30.0, 20.0, 0.7071), 0.375, -1.0, -180.0, 180.0),
        "nearorth" => ([2.02, 0.0, 1.0], 0.08, lean(1.0, 89.0, 0.0), 1.01, -1.0, -180.0, 180.0),
        "nearorth-thick" => ([2.02, 0.0, 1.0], 0.16, lean(1.0, 89.0, 0.0), 1.01, -1.0, -180.0, 180.0),
        "fwd" => ([3.0, 0.0, 2.0], 0.22, lean(45.0, 20.0, 0.7071), 0.7, -1.0, -100.0, 100.0),
        "rev" => ([3.0, 0.0, 2.0], 0.22, lean(45.0, 20.0, 0.7071), 0.7, 1.0, -100.0, 100.0),
        _ => panic!("unknown"),
    };
    // TUBE=factor, SPAN=factor: the tube radius and the motion's range scaled (a sweep round the
    // public numbers)
    let f = |k: &str| std::env::var(k).ok().and_then(|x| x.parse::<f64>().ok()).unwrap_or(1.0);
    let (r, d0, d1) = (r * f("TUBE"), d0 * f("SPAN"), d1 * f("SPAN"));
    let tool = CanalTool { spine: CircleSpine { centre: c, axis: [0.0, 0.0, 1.0], radius: 1.0 }, r };
    let m = CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], ka).turn(q, u, kb);
    if let Ok(spec) = std::env::var("POINTS") {
        // POINTS=patch;u,v;u,v;... : the patch's points, normals and |Pu x Pv|
        let mut it = spec.split(';');
        let pi: usize = it.next().unwrap().parse().unwrap();
        let shell = occt_envelope::canal::raw_shell(&tool, &m, d0.to_radians(), d1.to_radians(), &|_| (192, 96, 16)).unwrap().0;
        let p = &shell.patches[pi];
        println!("domain {:?} size {}", p.domain(), shell.size);
        for uv in it {
            let w: Vec<f64> = uv.split(',').map(|x| x.parse().unwrap()).collect();
            let (pu, pv) = occt_envelope::patch::derivs(&**p, w[0], w[1]);
            let c = [pu[1] * pv[2] - pu[2] * pv[1], pu[2] * pv[0] - pu[0] * pv[2], pu[0] * pv[1] - pu[1] * pv[0]];
            let n = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
            println!("uv {w:?}: x {:?} |Pu| {:.3e} |Pv| {:.3e} |PuxPv| {:.3e}", p.eval(w[0], w[1]), n(pu), n(pv), n(c));
        }
        return;
    }
    if let Ok(spec) = std::env::var("PROBE") {
        // PROBE=patch,u : the patch's derivatives along v at u
        let mut it = spec.split(',');
        let (pi, u): (usize, f64) = (it.next().unwrap().parse().unwrap(), it.next().unwrap().parse().unwrap());
        let shell = occt_envelope::canal::raw_shell(&tool, &m, d0.to_radians(), d1.to_radians(), &|_| (192, 96, 16)).unwrap().0;
        let p = &shell.patches[pi];
        let d = p.domain();
        for k in 0..=20 {
            let v = d[2] + (d[3] - d[2]) * k as f64 / 20.0;
            let (pu, pv) = occt_envelope::patch::derivs(&**p, u, v);
            let c = [pu[1] * pv[2] - pu[2] * pv[1], pu[2] * pv[0] - pu[0] * pv[2], pu[0] * pv[1] - pu[1] * pv[0]];
            let n = |a: [f64; 3]| (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
            println!("v {v:.3} x {:?} |Pu| {:.3e} |Pv| {:.3e} |PuxPv| {:.3e}", p.eval(u, v), n(pu), n(pv), n(c));
        }
        return;
    }
    if let Ok(n) = std::env::var("KEPT") {
        // the kept area of every raw patch by midpoint integration on an n×n grid: what the
        // trimmed faces' areas must add up to
        let n: usize = n.parse().unwrap();
        let shell = occt_envelope::canal::raw_shell(&tool, &m, d0.to_radians(), d1.to_radians(), &|_| (192, 96, 16)).unwrap().0;
        let eps = 1e-9 * shell.size;
        let mut total = 0.0;
        for (k, p) in shell.patches.iter().enumerate() {
            let d = p.domain();
            let (du, dv) = ((d[1] - d[0]) / n as f64, (d[3] - d[2]) / n as f64);
            let rows: Vec<(f64, usize)> = (0..n)
                .map(|i| {
                    let mut a = 0.0;
                    let mut unclear = 0;
                    for j in 0..n {
                        let (u, v) = (d[0] + (i as f64 + 0.5) * du, d[2] + (j as f64 + 0.5) * dv);
                        let (pu, pv) = occt_envelope::patch::derivs(&**p, u, v);
                        let nn = [pu[1] * pv[2] - pu[2] * pv[1], pu[2] * pv[0] - pu[0] * pv[2], pu[0] * pv[1] - pu[1] * pv[0]];
                        let jac = (nn[0] * nn[0] + nn[1] * nn[1] + nn[2] * nn[2]).sqrt();
                        let x = p.eval(u, v);
                        let nu = [nn[0] / jac, nn[1] / jac, nn[2] / jac];
                        let plus = (shell.inside)([x[0] + eps * nu[0], x[1] + eps * nu[1], x[2] + eps * nu[2]]) < 0.0;
                        let minus = (shell.inside)([x[0] - eps * nu[0], x[1] - eps * nu[1], x[2] - eps * nu[2]]) < 0.0;
                        if plus != minus {
                            a += jac * du * dv;
                        } else if !plus {
                            unclear += 1;
                        }
                    }
                    (a, unclear)
                })
                .collect();
            let a: f64 = rows.iter().map(|r| r.0).sum();
            let unclear: usize = rows.iter().map(|r| r.1).sum();
            println!("patch {k}: kept area {a:.6} ({unclear} samples outside on both sides)");
            total += a;
        }
        println!("kept area total {total:.6}");
        return;
    }
    let t = std::time::Instant::now();
    match sweep_canal_report(&tool, &m, d0.to_radians(), d1.to_radians()) {
        Ok((s, rep)) => {
            let el = t.elapsed();
            let v = volume_properties(&s, false, false).unwrap().mass();
            let a = surface_properties(&s, false).unwrap().mass();
            println!("{name}: volume {v:.12} area {a:.12} in {:.2?} ({rep:?})", el);
            if std::env::var("FACES").is_ok() {
                let mut map = occt_topo::IndexedMapOfShape::new();
                occt_topo::top_exp::map_shapes(&s, occt_topo::ShapeEnum::Face, &mut map);
                for i in 1..=map.extent() {
                    let f = map.find_key(i);
                    let (a, v) = if std::env::var("FACES").unwrap() == "eps" {
                        (
                            surface_properties_eps(f, 1e-9, false).unwrap().0.mass(),
                            volume_properties_eps(f, 1e-9, false, false).unwrap().0.mass(),
                        )
                    } else {
                        (surface_properties(f, false).unwrap().mass(), volume_properties(f, false, false).unwrap().mass())
                    };
                    println!("   face {i}: area {a:.9} volume part {v:.9}");
                }
            }
            if std::env::var("EPS").is_err() {
                return;
            }
            let (ve, verr) = volume_properties_eps(&s, 1e-9, false, false).map(|(g, e)| (g.mass(), e)).unwrap_or((0.0, 0.0));
            let (ae, aerr) = surface_properties_eps(&s, 1e-9, false).map(|(g, e)| (g.mass(), e)).unwrap_or((0.0, 0.0));
            println!("   eps 1e-9: volume {ve:.12} (err {verr:.1e}) area {ae:.12} (err {aerr:.1e})");
        }
        Err(e) => println!("{name}: refused: {e} after {:.2?}", t.elapsed()),
    }
}
