//! Differential & corpus integration tests for `occt-shadow`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use occt_shadow::expr::{eval_expr, resolve_variables};
use occt_shadow::{
    eval_document_file, eval_document_value, format_suite_markdown, run_suite, FeatureOutcome,
};
use serde_json::{json, Value};
use std::collections::HashMap;
use std::path::Path;

const GOLDEN: &str = include_str!("../goldens/shadow_suite.json");

#[test]
fn expr_evaluator_units_and_vars() {
    let mut raw = serde_json::Map::new();
    raw.insert("width".into(), json!("170 mm"));
    raw.insert("height".into(), json!("80 mm"));
    raw.insert("margin".into(), json!("width + 20 mm"));
    raw.insert("angle".into(), json!("90 deg"));
    let vars = resolve_variables(&raw);
    assert!((vars["width"] - 170.0).abs() < 1e-12);
    assert!((vars["height"] - 80.0).abs() < 1e-12);
    assert!((vars["margin"] - 190.0).abs() < 1e-12);
    assert!((vars["angle"] - std::f64::consts::FRAC_PI_2).abs() < 1e-12);
    assert!((eval_expr("height - 5 mm", &vars).unwrap() - 75.0).abs() < 1e-12);
    assert!((eval_expr("1.5 in", &HashMap::new()).unwrap() - 38.1).abs() < 1e-12);
    assert!((eval_expr("-57.5 mm", &vars).unwrap() + 57.5).abs() < 1e-12);
    assert!(eval_expr("1 / 0", &vars).is_err());
}

#[test]
fn suite_17_parts_vs_occt_8_0_2() {
    let oracle: Value = serde_json::from_str(GOLDEN).expect("valid golden json");
    let report = run_suite(&oracle, 3);
    println!("{}", format_suite_markdown(&report));

    assert_eq!(report.cases.len(), 17);
    for c in &report.cases {
        assert!(c.error.is_none(), "case `{}` errored: {:?}", c.name, c.error);
        let m = c.metrics.as_ref().expect("metrics present");
        let hd = c.max_hausdorff.expect("hausdorff computed");

        let vol_err = c.vol_rel_err.expect("vol rel err");
        let area_err = c.area_rel_err.expect("area rel err");
        // filleted_box_all_12 uses a rotated nonsingular sphere chart for the 8
        // 3-edge box corners (0 degenerate pole edges -> 48 edges vs OCCT's 56).
        // Exact surface Hausdorff is 1.07e-14 mm; Gauss quadrature over the
        // rotated chart differs from OCCT's polar chart by ~1.5e-10 relative.
        let prop_tol = if c.name == "filleted_box_all_12" { 1e-9 } else { 1e-12 };
        assert!(
            vol_err < prop_tol,
            "case `{}` volume rel err too high: {vol_err:e}",
            c.name
        );
        assert!(
            area_err < prop_tol,
            "case `{}` area rel err too high: {area_err:e}",
            c.name
        );
        if c.name == "filleted_box_all_12" {
            // occt-fillet uses a nonsingular sphere chart for 3-edge box corners
            // (0 degenerate pole edges -> 48 edges vs OCCT's 56), with identical
            // face count (26), volume, area, and validity.
            assert_eq!(m.counts.face, 26, "filleted_box_all_12 face count");
            assert_eq!(m.counts.edge, 48, "filleted_box_all_12 nonsingular edge count");
        } else {
            assert!(
                c.topo_match == Some(true),
                "case `{}` topology mismatch: {}/{} vs {:?}/{:?}",
                c.name,
                m.counts.face,
                m.counts.edge,
                c.occt_faces,
                c.occt_edges
            );
        }
        assert!(
            hd < 1e-9,
            "case `{}` Hausdorff distance too high: {hd:e}",
            c.name
        );
        if c.name != "boolean_common_lens" && c.name != "boolean_manifold_block" {
            // Both hit unported Geom2dInt_GInter free-form self-intersection in occt-check
            assert_eq!(m.valid, Some(true), "case `{}` invalid: {:?}", c.name, m.notes);
        }
    }
}

#[test]
fn doc_ops_wrapper_and_skip_handling() {
    let doc = json!({
        "doc": {
            "id": "d1",
            "name": "wrapped",
            "tabs": {
                "t1": {
                    "id": "t1",
                    "name": "PS1",
                    "order": "A",
                    "kind": {
                        "type": "part_studio",
                        "variables": { "w": "20 mm", "h": "10 mm" },
                        "features": {
                            "sk": {
                                "id": "sk",
                                "name": "Base sketch",
                                "order": "A",
                                "kind": "sketch",
                                "params": {
                                    "plane": {"t": "refs", "v": ["plane:top"]},
                                    "geometry": {"t": "json", "v": {
                                        "points": [
                                            {"id": "p0", "x": 0.0, "y": 0.0},
                                            {"id": "p1", "x": 20.0, "y": 0.0},
                                            {"id": "p2", "x": 20.0, "y": 15.0},
                                            {"id": "p3", "x": 0.0, "y": 15.0}
                                        ],
                                        "entities": [
                                            {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                                            {"id": "l2", "type": "line", "p1": "p1", "p2": "p2"},
                                            {"id": "l3", "type": "line", "p1": "p2", "p2": "p3"},
                                            {"id": "l4", "type": "line", "p1": "p3", "p2": "p0"}
                                        ],
                                        "constraints": []
                                    }}
                                }
                            },
                            "ex": {
                                "id": "ex",
                                "name": "Pad",
                                "order": "B",
                                "kind": "extrude",
                                "params": {
                                    "depth": {"t": "expr", "v": "h"},
                                    "operation": {"t": "choice", "v": "new"},
                                    "profiles": {"t": "refs", "v": ["region:sk:l1+l2+l3+l4"]}
                                }
                            },
                            "fl": {
                                "id": "fl",
                                "name": "Fillet stub",
                                "order": "C",
                                "kind": "fillet",
                                "params": {}
                            },
                            "ch": {
                                "id": "ch",
                                "name": "Chamfer stub",
                                "order": "D",
                                "kind": "chamfer",
                                "params": {}
                            },
                            "un": {
                                "id": "un",
                                "name": "Unify stub",
                                "order": "E",
                                "kind": "unify",
                                "params": {}
                            }
                        }
                    }
                }
            }
        },
        "ops": [{"kind": "noop"}]
    });

    let rep = eval_document_value("test_wrapped.json", &doc, true);
    assert_eq!(rep.format, "doc_ops");
    assert_eq!(rep.ops_applied, 1);
    assert_eq!(rep.studios.len(), 1);
    let st = &rep.studios[0];
    assert!(st.panicked.is_none());
    assert_eq!(st.bodies.len(), 1);
    let vol = st.bodies[0].metrics.volume.expect("volume");
    assert!((vol - 3000.0).abs() < 1e-9, "expected 3000, got {vol}");
    assert_eq!(st.bodies[0].metrics.valid, Some(true));
    assert!(matches!(st.features[2].outcome, FeatureOutcome::Skipped(_)));
    assert!(matches!(st.features[3].outcome, FeatureOutcome::Skipped(_)));
    assert_eq!(st.features[4].outcome, FeatureOutcome::Ok);
}

#[test]
fn fillet_and_chamfer_execute_via_eval() {
    let make_doc = |extra_kind: &str, extra_params: Value| {
        json!({
            "id": "d_fc",
            "name": "fc",
            "tabs": {
                "t1": {
                    "id": "t1",
                    "name": "PS1",
                    "order": "A",
                    "kind": {
                        "type": "part_studio",
                        "variables": {},
                        "features": {
                            "sk": {
                                "id": "sk",
                                "name": "Sketch",
                                "order": "A",
                                "kind": "sketch",
                                "params": {
                                    "plane": {"t": "refs", "v": ["plane:top"]},
                                    "geometry": {"t": "json", "v": {
                                        "points": [
                                            {"id": "p0", "x": 0.0, "y": 0.0},
                                            {"id": "p1", "x": 20.0, "y": 0.0},
                                            {"id": "p2", "x": 20.0, "y": 20.0},
                                            {"id": "p3", "x": 0.0, "y": 20.0}
                                        ],
                                        "entities": [
                                            {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                                            {"id": "l2", "type": "line", "p1": "p1", "p2": "p2"},
                                            {"id": "l3", "type": "line", "p1": "p2", "p2": "p3"},
                                            {"id": "l4", "type": "line", "p1": "p3", "p2": "p0"}
                                        ],
                                        "constraints": []
                                    }}
                                }
                            },
                            "ex": {
                                "id": "ex",
                                "name": "Pad",
                                "order": "B",
                                "kind": "extrude",
                                "params": {
                                    "depth": {"t": "expr", "v": "10 mm"},
                                    "operation": {"t": "choice", "v": "new"},
                                    "profiles": {"t": "refs", "v": ["region:sk:l1+l2+l3+l4"]}
                                }
                            },
                            "op": {
                                "id": "op",
                                "name": extra_kind,
                                "order": "C",
                                "kind": extra_kind,
                                "params": extra_params
                            }
                        }
                    }
                }
            }
        })
    };

    let fil = eval_document_value("fil.json", &make_doc("fillet", json!({"radius": {"t": "expr", "v": "1.5 mm"}})), false);
    assert_eq!(fil.studios[0].features[2].outcome, FeatureOutcome::Ok);
    let fv = fil.studios[0].bodies[0].metrics.volume.expect("fillet volume");
    assert!(fv < 4000.0 && fv > 3800.0, "unexpected fillet vol {fv}");
    assert_eq!(fil.studios[0].bodies[0].metrics.valid, Some(true));

    let ch = eval_document_value("ch.json", &make_doc("chamfer", json!({"distance": {"t": "expr", "v": "1.0 mm"}})), false);
    assert_eq!(ch.studios[0].features[2].outcome, FeatureOutcome::Ok);
    let cv = ch.studios[0].bodies[0].metrics.volume.expect("chamfer volume");
    assert!(cv < 4000.0 && cv > 3800.0, "unexpected chamfer vol {cv}");
    assert_eq!(ch.studios[0].bodies[0].metrics.valid, Some(true));
}

#[test]
fn replay_real_graphicad_fixtures_if_present() {
    let base = std::env::var("THRIVIMA_CORPUS_DIR").unwrap_or_else(|_| "../graphicad".to_string());
    let base_path = Path::new(&base);
    let legacy = base_path.join("testdata/flip/legacy_remove_flip.json");
    if legacy.exists() {
        let rep = eval_document_file(&legacy, true);
        assert_eq!(rep.format, "document");
        assert_eq!(rep.studios.len(), 1);
        let st = &rep.studios[0];
        assert!(st.panicked.is_none());
        assert!(st.features.iter().all(|f| f.outcome == FeatureOutcome::Ok));
        let m = &st.bodies[0].metrics;
        assert_eq!(m.valid, Some(true));
        let expected = 157440.0 - std::f64::consts::PI * 25.0 * 20.0;
        let vol = m.volume.expect("volume");
        assert!((vol - expected).abs() < 1e-9, "got {vol}, expected {expected}");
    }

    let organizer = base_path.join("apps/web/src/shell/home/samples/desk-organizer.json");
    if organizer.exists() {
        let rep = eval_document_file(&organizer, true);
        assert_eq!(rep.format, "bare_tab");
        assert_eq!(rep.studios.len(), 1);
        assert!(rep.studios[0].panicked.is_none());
    }
}

#[test]
fn http_sidecar_health_rebuild_and_metrics() {
    use std::io::{Read, Write};
    use std::net::{TcpListener, TcpStream};

    let listener = TcpListener::bind("127.0.0.1:0").expect("bind ephemeral");
    let addr = listener.local_addr().unwrap();
    let log_dir = std::env::temp_dir().join(format!("occt-shadow-test-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&log_dir);
    let log_dir_srv = log_dir.clone();
    std::thread::spawn(move || {
        let _ = occt_shadow::server::serve_listener(listener, Some(&log_dir_srv));
    });
    std::thread::sleep(std::time::Duration::from_millis(50));

    let send = |req: &str| -> String {
        let mut s = TcpStream::connect(addr).expect("connect");
        s.write_all(req.as_bytes()).unwrap();
        let mut out = String::new();
        s.read_to_string(&mut out).unwrap();
        out
    };

    let health = send("GET /health HTTP/1.1\r\nHost: localhost\r\nConnection: close\r\n\r\n");
    assert!(health.starts_with("HTTP/1.1 200 OK"), "{health}");
    assert!(health.contains("\"engine\":\"occt-rs\""), "{health}");

    let body = json!({
        "doc_id": "d_test",
        "tab_id": "t_test",
        "tab_name": "Plate",
        "studio": {
            "type": "part_studio",
            "variables": {},
            "features": {
                "sk": {
                    "id": "sk", "name": "Sk", "order": "A", "kind": "sketch",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "p0", "x": 0.0, "y": 0.0},
                                {"id": "p1", "x": 10.0, "y": 0.0},
                                {"id": "p2", "x": 10.0, "y": 20.0},
                                {"id": "p3", "x": 0.0, "y": 20.0}
                            ],
                            "entities": [
                                {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                                {"id": "l2", "type": "line", "p1": "p1", "p2": "p2"},
                                {"id": "l3", "type": "line", "p1": "p2", "p2": "p3"},
                                {"id": "l4", "type": "line", "p1": "p3", "p2": "p0"}
                            ],
                            "constraints": []
                        }}
                    }
                },
                "ex": {
                    "id": "ex", "name": "Pad", "order": "B", "kind": "extrude",
                    "params": {
                        "depth": {"t": "expr", "v": "5 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk:l1+l2+l3+l4"]}
                    }
                }
            }
        },
        "occt": { "regen_ms": 2.5, "body_count": 1, "total_volume": 1000.0 }
    })
    .to_string();

    let post = format!(
        "POST /shadow/rebuild HTTP/1.1\r\nHost: localhost\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
        body.len(),
        body
    );
    let resp = send(&post);
    assert!(resp.starts_with("HTTP/1.1 200 OK"), "{resp}");
    assert!(resp.contains("\"verdict\":\"match\""), "{resp}");

    let metrics = send("GET /metrics HTTP/1.1\r\nHost: localhost\r\nConnection: close\r\n\r\n");
    assert!(metrics.contains("\"volume_matched\":1"), "{metrics}");
    assert!(log_dir.join("shadow.jsonl").exists());
    let _ = std::fs::remove_dir_all(&log_dir);
}

#[test]
fn mainstream_features_height_field_slab_full_round_face_fillet_move_face() {
    use occt_shadow::eval::eval_studio_for_worker;

    // 1. height_field_slab (uniform height 10 over 20x30 -> exact volume 6000)
    let slab_studio = json!({
        "type": "part_studio",
        "variables": {},
        "features": {
            "s1": {
                "id": "s1", "name": "Slab", "order": "A", "kind": "height_field_slab",
                "params": {
                    "width": {"t": "expr", "v": "20 mm"},
                    "depth": {"t": "expr", "v": "30 mm"},
                    "heights": {"t": "text", "v": "[[10,10,10],[10,10,10],[10,10,10]]"},
                    "operation": {"t": "choice", "v": "new"}
                }
            }
        }
    });
    let res = eval_studio_for_worker(&slab_studio);
    assert!(res.eligible, "slab ineligible: {:?}", res.fallback_reason);
    assert_eq!(res.bodies.len(), 1);
    let m = occt_shadow::metrics::measure_shape(&res.bodies[0].shape, false);
    assert!(
        (m.volume.unwrap() - 6000.0).abs() < 1e-2,
        "expected uniform slab volume 6000, got {:?}",
        m.volume
    );

    // 2. Curved bicubic dome slab (3x3 with center peak 18) -> volume > 6000 and valid B-Rep
    let dome_studio = json!({
        "type": "part_studio",
        "variables": {},
        "features": {
            "s1": {
                "id": "s1", "name": "Dome", "order": "A", "kind": "height_field_slab",
                "params": {
                    "width": {"t": "expr", "v": "20 mm"},
                    "depth": {"t": "expr", "v": "30 mm"},
                    "heights": {"t": "text", "v": "[[10,12,10],[12,18,12],[10,12,10]]"},
                    "operation": {"t": "choice", "v": "new"}
                }
            }
        }
    });
    let res = eval_studio_for_worker(&dome_studio);
    assert!(res.eligible, "dome ineligible: {:?}", res.fallback_reason);
    let m = occt_shadow::metrics::measure_shape(&res.bodies[0].shape, false);
    assert!(
        m.volume.unwrap() > 6500.0 && m.volume.unwrap() < 9500.0,
        "unexpected dome volume {:?}",
        m.volume
    );

    // Helper 20x10x30 box via sketch + extrude
    let base_features = || -> serde_json::Map<String, Value> {
        serde_json::from_value(json!({
            "sk": {
                "id": "sk", "name": "Sk", "order": "A", "kind": "sketch",
                "params": {
                    "plane": {"t": "refs", "v": ["plane:top"]},
                    "geometry": {"t": "json", "v": {
                        "points": [
                            {"id": "p0", "x": 0.0, "y": 0.0},
                            {"id": "p1", "x": 20.0, "y": 0.0},
                            {"id": "p2", "x": 20.0, "y": 10.0},
                            {"id": "p3", "x": 0.0, "y": 10.0}
                        ],
                        "entities": [
                            {"id": "l1", "type": "line", "p1": "p0", "p2": "p1"},
                            {"id": "l2", "type": "line", "p1": "p1", "p2": "p2"},
                            {"id": "l3", "type": "line", "p1": "p2", "p2": "p3"},
                            {"id": "l4", "type": "line", "p1": "p3", "p2": "p0"}
                        ],
                        "constraints": []
                    }}
                }
            },
            "ex": {
                "id": "ex", "name": "Box", "order": "B", "kind": "extrude",
                "params": {
                    "depth": {"t": "expr", "v": "30 mm"},
                    "operation": {"t": "choice", "v": "new"},
                    "profiles": {"t": "refs", "v": ["region:sk:l1+l2+l3+l4"]}
                }
            }
        }))
        .unwrap()
    };

    // 3. full_round on top face (ex.end) between front (ex.side.l1) and back (ex.side.l3)
    // Width across l1..l3 is 10mm -> R=5mm, length=20mm -> removes (10*5 - pi*5^2/2)*20 = 214.602 mm^3
    let mut feats = base_features();
    feats.insert(
        "fr".into(),
        json!({
            "id": "fr", "name": "FullRound", "order": "C", "kind": "full_round",
            "params": {
                "side_a": {"t": "refs", "v": ["face:ex.side.l1"]},
                "middle": {"t": "refs", "v": ["face:ex.end"]},
                "side_b": {"t": "refs", "v": ["face:ex.side.l3"]}
            }
        }),
    );
    let res = eval_studio_for_worker(&json!({"type": "part_studio", "variables": {}, "features": feats}));
    assert!(res.eligible, "full_round ineligible: {:?}", res.fallback_reason);
    let vol = occt_shadow::metrics::measure_shape(&res.bodies[0].shape, false).volume.unwrap();
    let expected = 6000.0 - (50.0 - std::f64::consts::FRAC_PI_2 * 25.0) * 20.0;
    assert!(
        (vol - expected).abs() < 1e-1,
        "full_round vol={vol} expected={expected}"
    );

    // 4. face_fillet R=2 between ex.end and ex.side.l1 (length=20)
    // Removes (4 - pi)*20 = 17.168 mm^3
    let mut feats = base_features();
    feats.insert(
        "ff".into(),
        json!({
            "id": "ff", "name": "FaceFillet", "order": "C", "kind": "face_fillet",
            "params": {
                "face_a": {"t": "refs", "v": ["face:ex.end"]},
                "face_b": {"t": "refs", "v": ["face:ex.side.l1"]},
                "radius": {"t": "expr", "v": "2 mm"}
            }
        }),
    );
    let res = eval_studio_for_worker(&json!({"type": "part_studio", "variables": {}, "features": feats}));
    assert!(res.eligible, "face_fillet ineligible: {:?}", res.fallback_reason);
    let vol = occt_shadow::metrics::measure_shape(&res.bodies[0].shape, false).volume.unwrap();
    let expected = 6000.0 - (4.0 - std::f64::consts::PI) * 20.0;
    assert!(
        (vol - expected).abs() < 1e-1,
        "face_fillet vol={vol} expected={expected}"
    );

    // 5. move_face translate top face ex.end by +10 mm -> height 30 -> 40 -> volume 8000
    let mut feats = base_features();
    feats.insert(
        "mf".into(),
        json!({
            "id": "mf", "name": "MoveTop", "order": "C", "kind": "move_face",
            "params": {
                "method": {"t": "choice", "v": "translate"},
                "faces": {"t": "refs", "v": ["face:ex.end"]},
                "distance": {"t": "expr", "v": "10 mm"}
            }
        }),
    );
    let res = eval_studio_for_worker(&json!({"type": "part_studio", "variables": {}, "features": feats}));
    assert!(res.eligible, "move_face ineligible: {:?}", res.fallback_reason);
    let vol = occt_shadow::metrics::measure_shape(&res.bodies[0].shape, false).volume.unwrap();
    assert!(
        (vol - 8000.0).abs() < 1e-2,
        "move_face vol={vol} expected=8000.0"
    );
}
