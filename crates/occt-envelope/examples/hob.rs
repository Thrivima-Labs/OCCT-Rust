//! Hobbed gears: volume, area and time. `cargo run --release --example hob -- wheel|helicon`
use occt_envelope::hob::{Hob, Worm};
use occt_envelope::sweep_hob_report;
use occt_gprop::brep_gprop::{surface_properties_eps, volume_properties_eps};
use std::f64::consts::PI;

fn main() {
    let name = std::env::args().nth(1).unwrap_or_else(|| "wheel".into());
    let worm = |ay: f64, az: f64, x0: f64, x1: f64| Worm {
        axis_y: ay,
        axis_z: az,
        lead_per_radian: 1.0,
        r_root: 7.5,
        r_tip: 12.5,
        r_pitch: 10.0,
        half_width: 0.5 * PI,
        flank_angle: 20f64.to_radians(),
        x0,
        x1,
    };
    let teeth: usize = std::env::var("TEETH").ok().and_then(|x| x.parse().ok()).unwrap_or(30);
    let hob = match name.as_str() {
        "wheel" => Hob {
            worm: worm(40.0, 0.0, -20.0, 20.0),
            teeth,
            blank: vec![[0.0, -6.0], [32.0, -6.0], [32.0, 6.0], [0.0, 6.0]],
            t0: 0.0,
            t1: 2.0 * PI * teeth as f64,
        },
        "helicon" => Hob {
            worm: worm(30.0, 10.0, 0.0, 52.0),
            teeth,
            blank: vec![[40.0, -6.0], [52.0, -6.0], [52.0, 2.0], [40.0, 2.0]],
            t0: 0.0,
            t1: 2.0 * PI * teeth as f64,
        },
        _ => panic!("unknown"),
    };
    let t = std::time::Instant::now();
    match sweep_hob_report(&hob) {
        Ok((s, rep)) => {
            let el = t.elapsed();
            let (v, ve) = volume_properties_eps(&s, 1e-9, false, false).map(|(g, e)| (g.mass(), e)).unwrap_or((0.0, 0.0));
            let (a, ae) = surface_properties_eps(&s, 1e-9, false).map(|(g, e)| (g.mass(), e)).unwrap_or((0.0, 0.0));
            println!("{name}: volume {v:.10} (err {ve:.1e}) area {a:.10} (err {ae:.1e}) in {el:.2?} ({rep:?})");
        }
        Err(e) => println!("{name}: refused: {e} after {:.2?}", t.elapsed()),
    }
}
