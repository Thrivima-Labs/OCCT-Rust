//! BRepTools_GTrsfModification, BRepBuilderAPI_GTransform / NurbsConvert, BRepTools_ReShape and
//! BRepTools_Substitution against goldens/brepb2_modif2.json (oracle/brepb2_modif2.cpp).
mod common;
use common::*;
use occt_brepbuilder2::modifier::gtrsf::GTrsfModification;
use occt_brepbuilder2::modifier::nurbs_convert::{gtransform, nurbs_convert};
use occt_brepbuilder2::modifier::Modifier;
use occt_brepbuilder2::reshape::{ReShape, Substitution};
use occt_brepbuilder2::Result;
use occt_gp::{GTrsf, Vec3, XYZ};
use occt_topo::brep::tool as bt;
use occt_topo::{top_exp, IndexedMapOfShape, Location, Shape, ShapeEnum, Vertex};

const TYPES: [ShapeEnum; 5] = [ShapeEnum::Vertex, ShapeEnum::Edge, ShapeEnum::Wire, ShapeEnum::Face, ShapeEnum::Shell];
const UNTILS: [ShapeEnum; 4] = [ShapeEnum::Shape, ShapeEnum::Face, ShapeEnum::Edge, ShapeEnum::Shell];

fn gtrsf(a: &[f64]) -> GTrsf {
    let mut t = GTrsf::new();
    for i in 1..=3 {
        for j in 1..=4 {
            t.set_value(i, j, a[((i - 1) * 4 + (j - 1)) as usize]).expect("GTrsf value");
        }
    }
    t
}

fn sub(s: &Shape, ty: usize, i: usize) -> Shape {
    let mut m = IndexedMapOfShape::new();
    top_exp::map_shapes(s, TYPES[ty], &mut m);
    if m.is_empty() {
        return Shape::default();
    }
    m.find_key(1 + i % m.extent()).clone()
}

fn script(rs: &mut ReShape, x: &Shape, a: &[f64]) -> Result<()> {
    rs.set_consider_location(a[0] != 0.);
    for q in 0..a[2] as usize {
        let o = 3 + 5 * q;
        let (op, ty, i, j) = (a[o] as i32, a[o + 1] as usize, a[o + 2] as usize, a[o + 3] as usize);
        let si = sub(x, ty, i);
        let sj = sub(x, ty, j);
        if si.is_null() {
            continue;
        }
        match op {
            0 => rs.remove(&si),
            1 => rs.replace(&si, &si.reversed()),
            2 => {
                let v = Vertex::from_shape_unchecked(si.clone());
                if rs.is_recorded(&si) && rs.value_leaf(&si).is_null() {
                    continue;
                }
                let p = bt::pnt(&v).translated(&Vec3(XYZ::new(a[o + 4], 0., 0.)));
                rs.copy_vertex_at(&v, &p, a[o + 4])?;
            }
            3 => rs.replace(&si, &sj),
            4 => rs.merge(&[si.clone(), sj.clone()], &si),
            // TopLoc_Location(gp_Trsf()) is an elementary location holding an identity datum: not IsIdentity, so the
            // moved shape is not IsSame with `si`.
            _ => rs.replace(&si.moved(&Location::new(&occt_gp::Trsf::default())), &sj.reversed()),
        }
    }
    Ok(())
}

fn run(text: &str, name: &str, a: &[f64]) -> Result<(i32, String)> {
    let x = occt_shapediff::read_text(text).expect("input");
    Ok(match name {
        "gtm" => {
            let mut m = Modifier::new(&x);
            m.perform(&GTrsfModification::new(&gtrsf(a)))?;
            (m.is_done() as i32, if m.is_done() { written(Some(m.modified_shape(&x)?)) } else { String::new() })
        }
        "gt" => (1, written(Some(&gtransform(&x, &gtrsf(a))?))),
        "nc" => {
            let (m, r) = nurbs_convert(&x)?;
            (m.is_done() as i32, written(Some(&r)))
        }
        "rs" => {
            let mut rs = ReShape::new();
            script(&mut rs, &x, a)?;
            let r = rs.apply(&x, UNTILS[a[1] as usize])?;
            (0, if r.is_null() { String::new() } else { written(Some(&r)) })
        }
        "rss" => {
            let n = a.len();
            let mut rs = ReShape::new();
            script(&mut rs, &x, &a[..n - 2])?;
            let (st, ns) = rs.status(&sub(&x, a[n - 2] as usize, a[n - 1] as usize), true)?;
            (st + 10, if ns.is_null() { String::new() } else { written(Some(&ns)) })
        }
        "sub" => {
            let mut su = Substitution::new();
            for q in 0..a[0] as usize {
                let o = 1 + 4 * q;
                let ty = a[o] as usize;
                let mode = a[o + 2] as i32;
                let si = sub(&x, ty, a[o + 1] as usize);
                let sj = sub(&x, ty, a[o + 3] as usize);
                if si.is_null() {
                    continue;
                }
                let l = match mode {
                    1 => vec![si.reversed()],
                    2 => vec![sj],
                    3 => vec![sj, si.clone()],
                    _ => vec![],
                };
                su.substitute(&si, &l);
            }
            su.build(&x)?;
            let c = su.is_copied(&x);
            let r = if c { su.copy(&x)?.first().cloned().unwrap_or_default() } else { x.clone() };
            (c as i32, if r.is_null() { String::new() } else { written(Some(&r)) })
        }
        o => panic!("op {o}"),
    })
}

#[test]
fn gtrsf_nurbs_reshape_substitution() {
    let mut t = Tally::default();
    for (ci, case) in golden("brepb2_modif2").iter().enumerate() {
        let text = case["in"].as_str().unwrap();
        for op in case["ops"].as_array().unwrap() {
            let a = fs(&op["a"]);
            let name = op["o"].as_str().unwrap();
            let r = run(text, name, &a);
            t.check(ci, op, r);
        }
    }
    t.finish("brepb2_modif2");
}
