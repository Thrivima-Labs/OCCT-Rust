//! The gate every result passes before it is returned: a closed shell bounding a solid, and the
//! B-rep check (`BRepCheck_Analyzer`) of its vertices, edges, wires, faces, shells and solids,
//! orientation included. The certificates of the routes measure the solid; a solid whose parts
//! overlap one another can measure right (the overlap counted twice), and only this check sees
//! it. A failure is a refusal.

use crate::error::{Result, SweepError};
use occt_check::{Analyzer, Status};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp::Explorer;
use occt_topo::{Shape, ShapeEnum};

/// Refuses `s` (described as `what`) unless it is a valid solid.
pub(crate) fn check(s: &Shape, what: &str) -> Result<()> {
    let refuse = |why: String| Err(SweepError::Construction(format!("{what} {why}")));
    if Explorer::find(s, ShapeEnum::Solid).count() == 0 {
        return refuse("is not a solid".into());
    }
    let mut ex = Explorer::find(s, ShapeEnum::Shell);
    while ex.more() {
        if !bt::is_closed(ex.current()) {
            return refuse("has a shell that does not close".into());
        }
        ex.next();
    }
    // The port does not yet follow OCCT through every geometric control (a free-form pcurve's
    // self-intersection, in the wire check); there the check runs again without the geometric
    // controls, so that topology, orientation and closure are still checked. A failure of the
    // check itself, anything else, is a refusal.
    let an = match Analyzer::new(s, true) {
        Ok(a) => a,
        Err(occt_check::Error::NotImplemented(_)) => match Analyzer::new(s, false) {
            Ok(a) => a,
            Err(e) => return refuse(format!("could not be checked: {e}")),
        },
        Err(e) => return refuse(format!("could not be checked: {e}")),
    };
    let verdict = match an.is_valid_shape() {
        Err(occt_check::Error::NotImplemented(_)) => {
            Analyzer::new(s, false).and_then(|a| a.is_valid_shape())
        }
        v => v,
    };
    match verdict {
        Ok(true) => Ok(()),
        Ok(false) => {
            // the first few faults, by the kind of shape they are on
            let mut faults: Vec<String> = Vec::new();
            for kind in [
                ShapeEnum::Solid,
                ShapeEnum::Shell,
                ShapeEnum::Face,
                ShapeEnum::Wire,
                ShapeEnum::Edge,
                ShapeEnum::Vertex,
            ] {
                let mut ex = Explorer::find(s, kind);
                while ex.more() && faults.len() < 4 {
                    if let Some(r) = an.result(ex.current()) {
                        for st in r.status() {
                            if *st != Status::NoError {
                                // (a face is marked unorientable when its shell is)
                                let f = if *st == Status::UnorientableShape {
                                    "faces that no orientation of their shell agrees with"
                                        .to_string()
                                } else {
                                    format!("{kind:?}: {st:?}")
                                };
                                if !faults.contains(&f) {
                                    faults.push(f);
                                }
                            }
                        }
                    }
                    ex.next();
                }
            }
            refuse(format!(
                "fails the B-rep check ({}); it is not returned",
                if faults.is_empty() {
                    "a fault in a sub-shape's context".to_string()
                } else {
                    faults.join(", ")
                }
            ))
        }
        Err(e) => refuse(format!("could not be checked: {e}")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use occt_gp::Pnt;
    use occt_prim::api::MakeBox;
    use occt_topo::topods::Builder;

    fn cube() -> Shape {
        MakeBox::from_pnt(&Pnt::new(0.0, 0.0, 0.0), 1.0, 2.0, 3.0)
            .solid()
            .unwrap()
            .into_shape()
    }

    #[test]
    fn a_valid_solid_passes() {
        check(&cube(), "the cube").unwrap();
    }

    /// A solid whose shell has one face turned the wrong way measures as a solid could (its
    /// volume is still a number), and only the check refuses it.
    #[test]
    fn a_shell_with_a_face_turned_over_is_refused() {
        let b = Builder;
        let shell = b.make_shell().into_shape();
        let mut ex = Explorer::find(&cube(), ShapeEnum::Face);
        let mut first = true;
        while ex.more() {
            let f = ex.current().clone();
            b.add(&shell, &if first { f.reversed() } else { f })
                .unwrap();
            first = false;
            ex.next();
        }
        let solid = b.make_solid().into_shape();
        b.add(&solid, &shell).unwrap();
        let e = check(&solid, "the solid").unwrap_err().to_string();
        assert!(e.contains("fails the B-rep check"), "{e}");
    }
}
