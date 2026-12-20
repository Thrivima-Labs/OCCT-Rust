//! BRepPrimAPI_MakeBox and BRepPrimAPI_MakeWedge against goldens/prim_wedge.json (oracle/prim_wedge.cpp).
mod common;
use common::*;
use occt_prim::api::{MakeBox, MakeWedge};
use occt_gp::Pnt;
use occt_testkit::golden;
use occt_topo::Shape;

fn make(kind: &str, v: &[f64]) -> Result<Shape, String> {
    let r = match kind {
        "box" => MakeBox::new(v[0], v[1], v[2]).solid().map(Shape::from),
        "box_p" => MakeBox::from_pnt(&Pnt::new(v[0], v[1], v[2]), v[3], v[4], v[5]).solid().map(Shape::from),
        "box_2p" => MakeBox::from_corners(&Pnt::new(v[0], v[1], v[2]), &Pnt::new(v[3], v[4], v[5])).solid().map(Shape::from),
        "box_ax2" => MakeBox::from_axes(ax2(v), v[9], v[10], v[11]).solid().map(Shape::from),
        "box_ax2_shell" => MakeBox::from_axes(ax2(v), v[9], v[10], v[11]).shell().map(Shape::from),
        "wedge" => MakeWedge::new(v[9], v[10], v[11], v[12]).solid().map(Shape::from),
        "wedge_ax2" => MakeWedge::from_axes(ax2(v), v[9], v[10], v[11], v[12]).solid().map(Shape::from),
        "wedge7" => MakeWedge::new_general(v[9], v[10], v[11], v[12], v[13], v[14], v[15]).solid().map(Shape::from),
        "wedge7_ax2" => {
            MakeWedge::from_axes_general(ax2(v), v[9], v[10], v[11], v[12], v[13], v[14], v[15]).solid().map(Shape::from)
        }
        k => panic!("unknown kind {k}"),
    };
    r.map_err(|e| e.to_string())
}

#[test]
fn box_and_wedge() {
    let mut t = Tally::default();
    for c in golden("prim_wedge") {
        let v = nums(&c["in"]);
        t.check(&c, make(c["kind"].as_str().unwrap(), &v));
    }
    t.finish("prim_wedge");
}
