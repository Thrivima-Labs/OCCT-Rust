//! Sweeps a short tapered worm thread in mesh with its gear and reports its volume and area.
//!
//! `thread_sweep [name=value ...]`: axis_y, axis_z, lead, pitch (radius at x = 0), taper and flank
//! (degrees), below, above, half, x0, x1, teeth, t0, t1 (in turns).

use occt_envelope::hob_taper::TaperedWorm;
use occt_envelope::sweep_thread_report;
use occt_envelope::thread_sweep::ThreadSweep;
use occt_gprop::brep_gprop::{surface_properties_eps, volume_properties_eps};
use std::collections::HashMap;
use std::f64::consts::PI;

fn main() {
    let mut p = HashMap::from([
        ("axis_y", 30.0),
        ("axis_z", 6.0),
        ("lead", 1.0),
        ("pitch", 6.0),
        ("taper", 5.0),
        ("flank", 20.0),
        ("below", 2.5),
        ("above", 2.5),
        ("half", 0.5 * PI),
        ("x0", 30.0),
        ("x1", 40.0),
        ("teeth", 30.0),
        ("t0", 0.0),
        ("t1", 1.0),
    ]);
    let args: Vec<String> = std::env::args().skip(1).collect();
    for (k, v) in args.iter().filter_map(|a| a.split_once('=')) {
        *p.get_mut(k).expect("a name from the list above") = v.parse().expect("a number");
    }
    let sweep = ThreadSweep {
        worm: TaperedWorm {
            axis_y: p["axis_y"],
            axis_z: p["axis_z"],
            lead_per_radian: p["lead"],
            r_pitch: p["pitch"],
            taper_angle: p["taper"].to_radians(),
            below: p["below"],
            above: p["above"],
            half_width: p["half"],
            flank_angle: p["flank"].to_radians(),
            x0: p["x0"],
            x1: p["x1"],
        },
        teeth: p["teeth"] as usize,
        t0: 2.0 * PI * p["t0"],
        t1: 2.0 * PI * p["t1"],
    };
    let t = std::time::Instant::now();
    match sweep_thread_report(&sweep) {
        Ok((s, rep)) => {
            let made = t.elapsed();
            let v = volume_properties_eps(&s, 1e-9, false, false)
                .unwrap()
                .0
                .mass();
            let a = surface_properties_eps(&s, 1e-9, false).unwrap().0.mass();
            println!("volume {v:.9} area {a:.9} in {made:.2?} ({rep:?})");
        }
        Err(e) => println!("refused: {e} in {:.2?}", t.elapsed()),
    }
}
