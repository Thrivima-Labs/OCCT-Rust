//! The precision of new vertices and edges is a setting of the whole program: `build` after a change of it builds again.
//! In a program of its own, because it would change what the other tests make.

use occt_bop::Cut;
use occt_brepbuilder::set_precision;
use occt_gp::Pnt;
use occt_prim::api::MakeBox;

#[test]
fn another_precision_builds_again() {
    let block = |a: f64, b: f64| MakeBox::from_corners(&Pnt::new(a, a, a), &Pnt::new(b, b, b)).solid().unwrap().into_shape();
    let mut cut = Cut::new(block(0.0, 10.0), block(5.0, 12.0));
    let made = cut.shape().clone();
    cut.build();
    assert!(cut.shape().is_equal(&made));
    set_precision(1e-6);
    cut.build();
    assert!(cut.is_done() && !cut.shape().is_partner(&made));
}
