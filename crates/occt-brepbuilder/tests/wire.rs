//! BRepLib_MakePolygon and BRepLib_MakeWire against goldens/brepb_wire.json (oracle/brepb_wire.cpp).
mod common;
use common::*;
use occt_brepbuilder::{MakePolygon, MakeWire, Result};
use occt_topo::Wire;

#[test]
fn polygons_and_wires() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb_wire").iter().enumerate() {
        let inp = Inputs::new(case);
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let r: Result<(i32, String)> = (|| match op["o"].as_str().unwrap() {
                o @ ("polyP" | "polyV") => {
                    let close = a[0] != 0.;
                    let n = a[1] as usize;
                    let mut mp = MakePolygon::new();
                    let mut bits = 0;
                    for j in 0..n {
                        if o == "polyP" {
                            mp.add_point(&pnt(&a, 2 + 3 * j))?;
                        } else {
                            mp.add_vertex(&inp.v(a[2 + j]))?;
                        }
                        if mp.added() {
                            bits |= 1 << j;
                        }
                    }
                    if close {
                        mp.close()?;
                        if mp.added() {
                            bits |= 1 << 15;
                        }
                    }
                    Ok((bits, written(mp.wire().ok().map(|w| w.as_shape()))))
                }
                "wire" => {
                    let mut mw = MakeWire::new();
                    let (mut code, mut mul) = (0, 1);
                    if a[1] >= 0. {
                        mw.add_wire(&Wire::from_shape_unchecked(inp.items[a[1] as usize].clone()))?;
                        code += mul * mw.error() as i32;
                        mul *= 4;
                    }
                    for &x in &a[2..] {
                        let mut e = inp.e(x.abs() as usize - 1);
                        if x < 0. {
                            e.reverse();
                        }
                        mw.add_edge(&e)?;
                        code += mul * mw.error() as i32;
                        mul *= 4;
                    }
                    Ok((code, written(mw.wire().ok().map(|w| w.as_shape()))))
                }
                o => panic!("op {o}"),
            })();
            t.check(ci, op, r);
        }
    }
    t.finish("brepb_wire");
}
