//! VolumeMemo: the volume of shapes that share faces, each face integrated once while unchanged.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_geom::{SphericalSurface, Surface, ToroidalSurface};
use occt_gp::{Ax3, Dir, Pnt};
use occt_gprop::{volume_properties, VolumeMemo};
use occt_topo::top_loc::Location;
use occt_topo::{Builder, Face, Shape};

fn natural_face(s: Surface) -> Face {
    Builder.make_face(Some(Arc::new(s)), 1e-7)
}

fn torus() -> Face {
    natural_face(Surface::Torus(
        ToroidalSurface::new(Ax3::default(), 10.0, 3.0).unwrap(),
    ))
}

fn sphere(at: Pnt, r: f64) -> Face {
    natural_face(Surface::Sphere(
        SphericalSurface::new(Ax3::new(at, Dir::DZ, Dir::DX).unwrap(), r).unwrap(),
    ))
}

fn compound(faces: &[&Face]) -> Shape {
    let c = Builder.make_compound();
    for f in faces {
        Builder.add(c.as_shape(), f.as_shape()).unwrap();
    }
    c.into_shape()
}

#[test]
fn a_face_volume_is_the_gauss_volume_about_another_point() {
    let t = torus();
    let mut memo = VolumeMemo::new(Pnt::new(0.0, 0.0, 0.0));
    let v = memo.volume(t.as_shape()).unwrap();
    let exact = 2.0 * PI * PI * 10.0 * 9.0;
    let gauss = volume_properties(t.as_shape(), false, false)
        .unwrap()
        .mass();
    assert!((v - gauss).abs() <= 1e-12 * exact, "{v} vs {gauss}");
    assert!((v - exact).abs() <= 1e-10 * exact, "{v} vs {exact}");
    // a reversed face is a share of its own, the opposite one
    let r = memo.volume(&t.as_shape().reversed()).unwrap();
    assert!((r + v).abs() <= 1e-12 * exact, "{r} vs {v}");
    assert_eq!(memo.len(), 2);
}

#[test]
fn shared_faces_are_integrated_once_and_give_the_same_sum() {
    let (t, s1, s2) = (
        torus(),
        sphere(Pnt::new(40.0, 0.0, 0.0), 2.0),
        sphere(Pnt::new(0.0, 40.0, 0.0), 5.0),
    );
    let about = Pnt::new(1.0, 2.0, 3.0);
    let mut memo = VolumeMemo::new(about);
    let a = memo.volume(&compound(&[&t, &s1])).unwrap();
    assert_eq!(memo.len(), 2);
    let b = memo.volume(&compound(&[&t, &s2])).unwrap();
    assert_eq!(memo.len(), 3, "the torus is kept, not integrated again");
    // the same numbers as a memo that has seen nothing
    assert_eq!(
        a.to_bits(),
        VolumeMemo::new(about)
            .volume(&compound(&[&t, &s1]))
            .unwrap()
            .to_bits()
    );
    assert_eq!(
        b.to_bits(),
        VolumeMemo::new(about)
            .volume(&compound(&[&t, &s2]))
            .unwrap()
            .to_bits()
    );
    let exact = |r: f64| 4.0 / 3.0 * PI * r * r * r;
    let tv = 2.0 * PI * PI * 10.0 * 9.0;
    assert!((a - tv - exact(2.0)).abs() <= 1e-9 * a);
    assert!((b - tv - exact(5.0)).abs() <= 1e-9 * b);
    memo.clear();
    assert!(memo.is_empty());
}

#[test]
fn a_face_changed_in_place_is_integrated_again() {
    let f = sphere(Pnt::new(0.0, 0.0, 0.0), 2.0);
    let mut memo = VolumeMemo::new(Pnt::new(0.0, 0.0, 0.0));
    let before = memo.volume(f.as_shape()).unwrap();
    let bigger = Surface::Sphere(SphericalSurface::new(Ax3::default(), 3.0).unwrap());
    Builder
        .update_face(&f, Some(Arc::new(bigger)), &Location::default(), 1e-7)
        .unwrap();
    let after = memo.volume(f.as_shape()).unwrap();
    assert!((before - 4.0 / 3.0 * PI * 8.0).abs() < 1e-9);
    assert!((after - 4.0 / 3.0 * PI * 27.0).abs() < 1e-9, "{after}");
    assert_eq!(memo.len(), 1, "the stale share is replaced");
}
