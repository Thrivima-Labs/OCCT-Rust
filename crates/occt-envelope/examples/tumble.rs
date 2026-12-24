//! Tumbling-torus sweeps: volume, area and time. `cargo run --release --example tumble -- NAME`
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
    let tool = CanalTool { spine: CircleSpine { centre: c, axis: [0.0, 0.0, 1.0], radius: 1.0 }, r };
    let m = CompoundMotion::new().turn([2.0, 0.0, 0.0], [0.0, 0.0, 1.0], ka).turn(q, u, kb);
    let t = std::time::Instant::now();
    match sweep_canal_report(&tool, &m, d0.to_radians(), d1.to_radians()) {
        Ok((s, rep)) => {
            let el = t.elapsed();
            let v = volume_properties(&s, false, false).unwrap().mass();
            let a = surface_properties(&s, false).unwrap().mass();
            println!("{name}: volume {v:.12} area {a:.12} in {:.2?} ({rep:?})", el);
            let (ve, verr) = volume_properties_eps(&s, 1e-9, false, false).map(|(g, e)| (g.mass(), e)).unwrap_or((0.0, 0.0));
            let (ae, aerr) = surface_properties_eps(&s, 1e-9, false).map(|(g, e)| (g.mass(), e)).unwrap_or((0.0, 0.0));
            println!("   eps 1e-9: volume {ve:.12} (err {verr:.1e}) area {ae:.12} (err {aerr:.1e})");
        }
        Err(e) => println!("{name}: refused: {e} after {:.2?}", t.elapsed()),
    }
}
