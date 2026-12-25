//! Polyhedra under rigid motions: `cargo run --release --example poly -- cube|spin|bevel|hypoid|slide`
use occt_envelope::motion::CompoundMotion;
use occt_envelope::poly::Polyhedron;
use occt_envelope::sweep_polyhedron_report;
use occt_gprop::brep_gprop::{surface_properties_eps, volume_properties_eps};

fn cube(c: [f64; 3], a: f64) -> Polyhedron {
    let h = 0.5 * a;
    Polyhedron::cuboid([c[0] - h, c[1] - h, c[2] - h], [c[0] + h, c[1] + h, c[2] + h])
}

/// The pinion tooth of brep-bench's straight bevel case: a frustum of a pyramid with apex O.
fn bevel_tooth() -> Polyhedron {
    let r5 = 5f64.sqrt();
    let (g, d) = ([2.0 / r5, 0.0, 1.0 / r5], [-1.0 / r5, 0.0, 2.0 / r5]);
    let s = 15.0 * r5;
    let tan = 20f64.to_radians().tan();
    let hw = std::f64::consts::FRAC_PI_2;
    let trap: Vec<[f64; 3]> = [(2.5, -1.0), (2.5, 1.0), (-2.5, 1.0), (-2.5, -1.0)]
        .iter()
        .map(|&(u, w): &(f64, f64)| [g[0] * s + d[0] * u, w * (hw - u * tan), g[2] * s + d[2] * u])
        .collect();
    let at = |c: [f64; 3], k: f64| [c[0] * k, c[1] * k, c[2] * k];
    let near: Vec<[f64; 3]> = trap.iter().map(|&c| at(c, (s - 12.0) / s)).collect();
    let far: Vec<[f64; 3]> = trap.iter().map(|&c| at(c, (s + 2.0) / s)).collect();
    let mut loops = vec![near.clone(), far.clone()];
    for i in 0..4 {
        let j = (i + 1) % 4;
        loops.push(vec![near[i], near[j], far[j], far[i]]);
    }
    Polyhedron::from_loops(&loops).unwrap()
}

fn main() {
    let name = std::env::args().nth(1).unwrap_or_else(|| "cube".into());
    let span: f64 = std::env::var("SPAN").ok().and_then(|x| x.parse().ok()).unwrap_or(1.0);
    let edge: f64 = std::env::var("EDGE").ok().and_then(|x| x.parse().ok()).unwrap_or(1.0);
    let (tool, m, t0, t1) = match name.as_str() {
        "cube" => {
            let a = 75f64.to_radians() * span;
            (cube([3.0, 0.0, 2.0], 1.2 * edge), CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.25).turn([0.0, 0.5, 0.5], [1.0, 0.0, 0.0], -1.0), -a, a)
        }
        "spin" => (cube([3.0, 0.0, 2.0], 1.2 * edge), CompoundMotion::new().turn([0.0, 0.0, 0.0], [1.0, 2.0, 3.0], 1.0), 0.0, span),
        "bevel" => {
            let a = 60f64.to_radians() * span;
            (bevel_tooth(), CompoundMotion::new().turn([0.0; 3], [1.0, 0.0, 0.0], 1.0).turn([0.0; 3], [0.0, 0.0, 1.0], 0.5), -a, a)
        }
        "hypoid" => {
            let a = 70f64.to_radians() * span;
            let phi = (24.0 / (75.0 - 5.0 * 5f64.sqrt())).asin();
            let (c, sn) = (phi.cos(), phi.sin());
            let mut t = bevel_tooth();
            for v in &mut t.vertices {
                *v = [c * v[0] - sn * v[1], sn * v[0] + c * v[1], v[2]];
            }
            (t, CompoundMotion::new().turn([0.0, 12.0, 0.0], [1.0, 0.0, 0.0], 1.0).turn([0.0; 3], [0.0, 0.0, 1.0], 7.0 / 15.0), -a, a)
        }
        "slide" => (cube([0.0; 3], edge), CompoundMotion::new().slide([1.0, 2.0, 3.0]), 0.0, span),
        _ => panic!("unknown"),
    };
    if let Ok(px) = std::env::var("PROBE") {
        let x: Vec<f64> = px.split(',').map(|v| v.parse().unwrap()).collect();
        let x = [x[0], x[1], x[2]];
        let (raw, _) = occt_envelope::poly::raw_shell(&tool, &m, t0, t1).unwrap();
        println!("inside {:e}", (raw.inside)(x));
        // the faces' planes, outward
        let c: [f64; 3] = tool.vertices.iter().fold([0.0; 3], |a, v| [a[0] + v[0], a[1] + v[1], a[2] + v[2]]);
        let c = [c[0] / tool.vertices.len() as f64, c[1] / tool.vertices.len() as f64, c[2] / tool.vertices.len() as f64];
        let planes: Vec<([f64; 3], f64)> = tool
            .faces
            .iter()
            .map(|f| {
                let (a, b, cc) = (tool.vertices[f[0]], tool.vertices[f[1]], tool.vertices[f[2]]);
                let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                let v = [cc[0] - a[0], cc[1] - a[1], cc[2] - a[2]];
                let mut n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
                let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                n = [n[0] / l, n[1] / l, n[2] / l];
                let mut d = n[0] * a[0] + n[1] * a[1] + n[2] * a[2];
                if n[0] * c[0] + n[1] * c[1] + n[2] * c[2] > d {
                    n = [-n[0], -n[1], -n[2]];
                    d = -d;
                }
                (n, d)
            })
            .collect();
        let g = |t: f64| {
            let p = m.inverse(t, x);
            planes.iter().map(|(n, d)| n[0] * p[0] + n[1] * p[1] + n[2] * p[2] - d).fold(f64::NEG_INFINITY, f64::max)
        };
        let (a, b): (f64, f64) = (std::env::var("TA").unwrap().parse().unwrap(), std::env::var("TB").unwrap().parse().unwrap());
        let mut best = (f64::INFINITY, 0.0);
        for i in 0..=200000 {
            let t = a + (b - a) * i as f64 / 200000.0;
            let v = g(t);
            if v < best.0 {
                best = (v, t);
            }
        }
        println!("fine scan min {:e} at {}", best.0, best.1);
        return;
    }
    let t = std::time::Instant::now();
    // CUT=1: the bench's blank of revolution less the sweep (the gear cases)
    let res = if std::env::var("CUT").is_ok() {
        let r5 = 5f64.sqrt();
        let s = 15.0 * r5;
        let at = |s: f64, u: f64| [(2.0 * s - u) / r5, (s + 2.0 * u) / r5];
        let blank = occt_envelope::poly::RevolvedBlank { profile: vec![at(s, -2.0), at(s, 6.0), at(s - 10.0, 6.0), at(s - 10.0, -2.0 * (s - 10.0) / s)] };
        occt_envelope::cut_revolved_blank_report(&blank, &tool, &m, t0, t1)
    } else {
        sweep_polyhedron_report(&tool, &m, t0, t1)
    };
    match res {
        Ok((s, rep)) => {
            let el = t.elapsed();
            let fast = std::env::var("FAST").is_ok();
            let eps = if fast { 1e-6 } else { 1e-9 };
            let v = volume_properties_eps(&s, eps, false, false).map(|g| g.0.mass()).unwrap_or(f64::NAN);
            let a = surface_properties_eps(&s, eps, false).map(|g| g.0.mass()).unwrap_or(f64::NAN);
            println!("{name}: volume {v:.12} area {a:.12} in {el:.2?} ({rep:?})");
        }
        Err(e) => println!("{name}: refused: {e} after {:.2?}", t.elapsed()),
    }
}
