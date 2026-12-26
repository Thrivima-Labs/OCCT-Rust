//! Cuts a face gear with a helicon's or a spiroid's worm and reports its volume and area.
//!
//! `hob_taper [spiroid|helicon] [name=value ...]`: axis_y, axis_z, lead, pitch (radius at x = 0),
//! taper and flank (degrees), height (either side of the pitch line), half, x1, teeth, z0 (the
//! ring's floor), zi and zo (its top at ρ = 40 and 52).

use occt_envelope::hob_taper::{TaperedHob, TaperedWorm};
use occt_envelope::sweep_tapered_hob_report;
use occt_gprop::brep_gprop::{surface_properties_eps, volume_properties_eps};
use std::collections::HashMap;
use std::f64::consts::PI;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut p = HashMap::from([
        ("axis_y", 30.0),
        ("lead", 1.0),
        ("flank", 20.0),
        ("height", 2.5),
        ("half", 0.5 * PI),
        ("x1", 52.0),
        ("teeth", 30.0),
    ]);
    if args.iter().any(|a| a == "helicon") {
        p.extend([
            ("axis_z", 10.0),
            ("pitch", 10.0),
            ("taper", 0.0),
            ("z0", -6.0),
            ("zi", 2.0),
            ("zo", 2.0),
        ]);
    } else {
        p.extend([
            ("axis_z", 6.0),
            ("pitch", 6.0),
            ("taper", 5.0),
            ("z0", -9.0),
            ("zi", -0.3),
            ("zo", -1.7),
        ]);
    }
    for (k, v) in args.iter().filter_map(|a| a.split_once('=')) {
        *p.get_mut(k).expect("a name from the list above") = v.parse().expect("a number");
    }
    let hob = TaperedHob {
        worm: TaperedWorm {
            axis_y: p["axis_y"],
            axis_z: p["axis_z"],
            lead_per_radian: p["lead"],
            r_pitch: p["pitch"],
            taper_angle: p["taper"].to_radians(),
            below: p["height"],
            above: p["height"],
            half_width: p["half"],
            flank_angle: p["flank"].to_radians(),
            x0: 0.0,
            x1: p["x1"],
        },
        teeth: p["teeth"] as usize,
        blank: vec![
            [40.0, p["z0"]],
            [52.0, p["z0"]],
            [52.0, p["zo"]],
            [40.0, p["zi"]],
        ],
        t0: 0.0,
        t1: 2.0 * PI * p["teeth"],
    };
    let t = std::time::Instant::now();
    match sweep_tapered_hob_report(&hob) {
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
