//! Faces meshed on several threads get the triangles that they get on one, to the last bit.

use occt_gp::{Ax2, Dir, Pnt};
use occt_mesh::{IncrementalMesh, Parameters};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Face, Shape};
use occt_topo::Builder;

fn parts() -> Shape {
    let all = Builder.make_compound();
    for i in 0..6 {
        let at = Pnt::new(30.0 * i as f64, 0.0, 0.0);
        let ax = Ax2::from_pnt_dir(at, Dir::new(0.1 * i as f64, 0.2, 1.0).unwrap());
        let cyl = MakeOneAxis::cylinder_axes(ax, 3.0 + i as f64, 12.0).solid().unwrap().into_shape();
        let to = Pnt::new(at.x() + 5.0, 20.0, 4.0);
        let block = MakeBox::from_corners(&Pnt::new(at.x(), 12.0, 0.0), &to).solid().unwrap().into_shape();
        Builder.add(all.as_shape(), &cyl).unwrap();
        Builder.add(all.as_shape(), &block).unwrap();
    }
    all.into_shape()
}

fn mesh(shape: &Shape, in_parallel: bool) -> Vec<u64> {
    let params = Parameters { deflection: 0.01, angle: 0.2, in_parallel, ..Parameters::default() };
    let m = IncrementalMesh::with_parameters(shape, params);
    let mut out = Vec::new();
    for f in Explorer::new(shape, ShapeEnum::Face, ShapeEnum::Shape) {
        let t = m.result().triangulation_for_face(&Face::from_shape_unchecked(f.clone())).expect("meshed face");
        out.push(t.nodes.len() as u64);
        out.extend(t.nodes.iter().flat_map(|p| [p.x(), p.y(), p.z()]).map(f64::to_bits));
        out.extend(t.triangles.iter().flatten().map(|&n| n as u64));
    }
    out
}

#[test]
fn threads_do_not_change_the_mesh() {
    occt_parallel::set_threads(8);
    let shape = parts();
    let one = mesh(&shape, false);
    assert!(one.len() > 1000);
    assert_eq!(one, mesh(&shape, true));
}
