//! The shapediff binary: exit status per verdict, text and JSON output.

use occt_testkit::golden;
use std::process::Command;

#[test]
fn cli_exit_status_and_output() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("shapediff-cli");
    std::fs::create_dir_all(&dir).unwrap();
    let cases = golden("shapediff");
    for (kind, eps, code, verdict) in [
        ("identical", None, 0, "IDENTICAL"),
        ("vertex", Some(1e-9), 1, "EQUIVALENT"),
        ("face_missing", None, 2, "DIFFERENT"),
    ] {
        let c = cases
            .iter()
            .find(|c| c["base"] == "box" && c["kind"] == kind && eps.is_none_or(|e| c["eps"].as_f64() == Some(e)))
            .unwrap();
        let (a, b) = (dir.join(format!("{kind}_a.brep")), dir.join(format!("{kind}_b.brep")));
        std::fs::write(&a, c["a"].as_str().unwrap()).unwrap();
        std::fs::write(&b, c["b"].as_str().unwrap()).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_shapediff")).arg(&a).arg(&b).output().unwrap();
        assert_eq!(out.status.code(), Some(code), "{kind}");
        let text = String::from_utf8(out.stdout).unwrap();
        assert!(text.starts_with(&format!("shapediff: {verdict}")), "{kind}: {text}");
        let out = Command::new(env!("CARGO_BIN_EXE_shapediff")).arg(&a).arg(&b).arg("--json").output().unwrap();
        assert_eq!(out.status.code(), Some(code), "{kind} --json");
        let j: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(j["verdict"], verdict, "{kind} --json");
    }
    let out = Command::new(env!("CARGO_BIN_EXE_shapediff")).arg("missing.brep").arg("missing.brep").output().unwrap();
    assert_eq!(out.status.code(), Some(3));
}
