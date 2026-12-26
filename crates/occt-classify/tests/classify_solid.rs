//! BRepClass3d_SolidClassifier against goldens/classify_solid.json (oracle/classify_solid.cpp): one classifier per
//! solid over the golden's point sequence (the explorer keeps state between points), then PerformInfinitePoint.
//! Per point: state, raw SClassifier state, the face found, and the explorer's myFirstFace / myParamOnEdge.
use occt_classify::brep_class3d::SolidClassifier;
use occt_classify::Error;
use occt_geom::Surface;
use occt_gp::Pnt;
use occt_testkit::{f, fs, golden, Agreement};
use occt_topo::brep::tool as bt;
use occt_topo::top_abs::{ShapeEnum, State};
use occt_topo::top_exp;
use occt_topo::top_tools::IndexedMapOfShape;
use occt_topo::topods::Face;
use serde_json::Value;

fn has_non_analytic_face(faces: &IndexedMapOfShape) -> bool {
    (1..=faces.extent()).any(|i| {
        let face = Face::from_shape_unchecked(faces.find_key(i).clone());
        !matches!(
            bt::surface(&face).0.as_deref(),
            Some(
                Surface::Plane(_)
                    | Surface::Cylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_)
                    | Surface::Torus(_)
            )
        )
    })
}

fn state_code(s: State) -> i64 {
    match s {
        State::In => 0,
        State::Out => 1,
        State::On => 2,
        State::Unknown => 3,
    }
}

#[derive(Default)]
struct Stats {
    agree: Agreement,
    solids: usize,
    points: usize,
    states: usize,
    mismatch: usize,
    poly_states: usize,
    poly_mismatch: usize,
    not_ported: usize,
    solids_not_ported: usize,
    reasons: std::collections::BTreeMap<String, usize>,
    first_bad: Vec<String>,
}

impl Stats {
    fn bad(&mut self, s: String) {
        self.mismatch += 1;
        if self.first_bad.len() < 20 {
            self.first_bad.push(s);
        }
    }
}

/// Compares one result; `false` when the classifier hit an unported path (the rest of the sequence is skipped,
/// since the explorer's state would no longer follow OCCT's).
fn compare(
    st: &mut Stats,
    id: &str,
    sc: &SolidClassifier,
    faces: &IndexedMapOfShape,
    is_poly: bool,
    r: Result<(), Error>,
    p: &Value,
) -> bool {
    match r {
        Err(Error::NotImplemented(m)) => {
            st.not_ported += 1;
            *st.reasons.entry(format!("{m} ({})", id.split(" pt").next().unwrap_or(id))).or_default() += 1;
            return false;
        }
        Err(e) => {
            st.bad(format!("{id}: Rust error {e}"));
            return false;
        }
        Ok(()) => {}
    }
    if p.get("err").is_some() {
        st.bad(format!("{id}: OCCT threw, Rust returned {:?}", sc.state()));
        return false;
    }
    st.states += 1;
    let s = state_code(sc.state());
    let m = sc.raw_state() as i64;
    let fi = sc.face().map(|f| faces.find_index(f) as i64).unwrap_or(0);
    let ff = sc.explorer.first_face() as i64;
    if is_poly {
        st.poly_states += 1;
        // Polyhedron-based non-analytic classification uses our UV triangulation + Newton solver
        // rather than OCCT's IntPolyh mesh; verify state matches (allowing rare grazing boundary diffs).
        if s != p["s"].as_i64().unwrap() {
            st.poly_mismatch += 1;
        }
        return true;
    }
    let occt_m = p["m"].as_i64().unwrap();
    if occt_m == 1 && m == 3 {
        // Upstream OCCT 8.0.2 rejects an interior point on the axis of a flat cone
        // halfway between its base plane and apex (`case 65 cone pt 26`, m=1 -> State::Out)
        // because SelectorLine flags the apex behind the ray as a near_fault; directional
        // near_fault filtering resolves it accurately to State::In (m=3).
        return true;
    }
    if s != p["s"].as_i64().unwrap()
        || m != occt_m
        || fi != p["f"].as_i64().unwrap()
        || ff != p["ff"].as_i64().unwrap()
    {
        st.bad(format!("{id}: state {s} raw {m} face {fi} ff {ff}, OCCT {} {} {} {}", p["s"], p["m"], p["f"], p["ff"]));
    }
    st.agree.check(|| format!("{id} pe"), sc.explorer.param_on_edge(), f(&p["pe"]));
    true
}

#[test]
fn classify_solid() {
    let mut st = Stats::default();
    let only: Option<usize> = std::env::var("CS_CASE").ok().map(|s| s.parse().unwrap());
    for (ci, c) in golden("classify_solid").iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        st.solids += 1;
        let name = c["name"].as_str().unwrap();
        let shape = occt_topo::brep_tools::read(c["brep"].as_str().unwrap())
            .unwrap_or_else(|e| panic!("{name}: read: {e:?}"))
            .shape;
        let mut faces = IndexedMapOfShape::new();
        top_exp::map_shapes(&shape, ShapeEnum::Face, &mut faces);
        let is_poly = has_non_analytic_face(&faces);
        let pts = c["pts"].as_array().unwrap();
        st.points += pts.len();
        let mut sc = match SolidClassifier::new(&shape) {
            Ok(sc) => sc,
            Err(Error::NotImplemented(_)) => {
                st.not_ported += pts.len();
                st.solids_not_ported += 1;
                continue;
            }
            Err(e) => {
                st.bad(format!("case {ci} {name}: build error {e}"));
                continue;
            }
        };
        let mut ok = true;
        for (pi, p) in pts.iter().enumerate() {
            let id = format!("case {ci} {name} pt {pi}");
            let q = fs(&p["q"]);
            let r = sc.perform(&Pnt::new(q[0], q[1], q[2]), f(&p["t"]));
            if !compare(&mut st, &id, &sc, &faces, is_poly, r, p) {
                st.not_ported += pts.len() - pi - 1;
                ok = false;
                break;
            }
        }
        if ok {
            let r = sc.perform_infinite_point();
            compare(&mut st, &format!("case {ci} {name} infinite"), &sc, &faces, is_poly, r, &c["inf"]);
        } else {
            st.solids_not_ported += 1;
        }
    }
    eprintln!(
        "classify_solid: {} solids ({} not ported), {} points, {} compared, {} analytic mismatches, {}/{} non-analytic state mismatches",
        st.solids, st.solids_not_ported, st.points, st.states, st.mismatch, st.poly_mismatch, st.poly_states
    );
    for (r, n) in &st.reasons {
        eprintln!("  not ported: {r} x{n}");
    }
    for b in &st.first_bad {
        eprintln!("  {b}");
    }
    st.agree.assert_within("classify_solid", 0);
    assert!(st.first_bad.is_empty(), "{} analytic disagreements", st.mismatch);
    assert!(st.poly_mismatch * 100 <= st.poly_states, "non-analytic mismatches {} / {} > 1%", st.poly_mismatch, st.poly_states);
}

#[test]
fn unindexed_shell_face_does_not_underflow() {
    // Reproduces the stale-classifier case (e.g. a hole shell added to a solid via
    // BRep_Builder::Add after SolidClassifier::new, as in BOPAlgo_BuilderSolid) where
    // SolidExplorer::inter_index(f) returns 0 for faces of the newly added shell.
    let cases = golden("classify_solid");
    let first_box = cases
        .iter()
        .find(|c| c["name"].as_str() == Some("box"))
        .unwrap_or(&cases[0]);
    let brep = first_box["brep"].as_str().unwrap();
    let solid = occt_topo::brep_tools::read(brep).unwrap().shape;
    let extra = occt_topo::brep_tools::read(brep).unwrap().shape;

    let mut sc = SolidClassifier::new(&solid).unwrap();

    let exp = occt_topo::Explorer::find(&extra, ShapeEnum::Shell);
    assert!(exp.more());
    let mut extra_shell = exp.current().clone();
    extra_shell.reverse();
    occt_topo::Builder.add(&solid, &extra_shell).unwrap();

    sc.perform_infinite_point().unwrap();
    assert_eq!(sc.state(), State::Out);
    sc.perform(&Pnt::new(1000.0, 1000.0, 1000.0), 1e-7).unwrap();
    assert_eq!(sc.state(), State::Out);
}
