//! BRepTools_Modifier through BRepBuilderAPI_Transform and BRepBuilderAPI_Copy against
//! goldens/brepb2_modifier.json (oracle/brepb2_modifier.cpp): every result written with BRepTools::Write
//! format 3 must be byte-identical.
mod common;
use common::*;
use occt_brepbuilder2::modifier::{Copy, Transform};
use occt_brepbuilder2::Result;
use occt_gp::{Ax1, Ax2, Dir, Pnt, Trsf, Vec3, XYZ};
use occt_topo::{IndexedMapOfShape, Shape};

fn xyz(a: &[f64], i: usize) -> XYZ {
    XYZ::new(a[i], a[i + 1], a[i + 2])
}
fn dir(a: &[f64], i: usize) -> Dir {
    Dir::from_xyz_unchecked(xyz(a, i))
}

/// The oracle's trsf(): a[0] kind, a[1] copy flag, then the construction parameters.
fn trsf(a: &[f64]) -> Trsf {
    let rig = |i: usize| {
        let mut t1 = Trsf::default();
        t1.set_rotation(&Ax1::new(Pnt(xyz(a, i)), dir(a, i + 3)), a[i + 6]);
        let mut t2 = Trsf::default();
        t2.set_translation(&Vec3(xyz(a, i + 7)));
        t2 * t1
    };
    let mut t = Trsf::default();
    match a[0] as i32 {
        0 => t = rig(2),
        1 => t.set_scale(&Pnt(xyz(a, 2)), a[5]).unwrap(),
        2 => t.set_mirror_ax2(&Ax2::new(Pnt(xyz(a, 2)), dir(a, 5), dir(a, 8)).unwrap()),
        3 => t.set_mirror_ax1(&Ax1::new(Pnt(xyz(a, 2)), dir(a, 5))),
        4 => t.set_mirror(&Pnt(xyz(a, 2))),
        _ => {
            let t1 = rig(2);
            let mut t2 = Trsf::default();
            t2.set_scale(&Pnt(xyz(a, 12)), a[15]).unwrap();
            t = t2 * t1;
        }
    }
    t
}

fn res(s: Result<Shape>) -> Result<(i32, String)> {
    Ok((0, written(Some(&s?))))
}

#[test]
fn modifier() {
    let mut t = Tally::default();
    let mut kinds = std::collections::BTreeMap::<String, usize>::new();
    for (ci, case) in golden("brepb2_modifier").iter().enumerate() {
        let inp = Inputs::new(case);
        let s = &inp.items[0];
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let name = op["o"].as_str().unwrap();
            let r = match name {
                "tr" => res(Transform::new(s, &trsf(&a), a[1] != 0.0).and_then(|t| Ok(t.shape()?.clone()))),
                "ms" => {
                    let mut m = IndexedMapOfShape::new();
                    occt_topo::top_exp::map_shapes_all(s, &mut m, true, true);
                    let sub = m.find_key(a[0] as usize).clone();
                    res(Transform::new(s, &trsf(&a[1..]), a[2] != 0.0).and_then(|t| t.modified_shape(&sub)))
                }
                "cp" => res(Copy::new(s, a[0] != 0.0).and_then(|c| Ok(c.shape()?.clone()))),
                o => panic!("op {o}"),
            };
            if name != "cp" {
                *kinds.entry(format!("{name}:trsf{}:copy{}", a[if name == "ms" { 1 } else { 0 }], a[if name == "ms" { 2 } else { 1 }])).or_default() += 1;
            }
            t.check(ci, op, r);
        }
    }
    eprintln!("brepb2_modifier: ops by transformation kind and copy flag: {kinds:?}");
    t.finish("brepb2_modifier");
    assert!(t.gaps.is_empty());
}
