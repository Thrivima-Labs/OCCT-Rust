//! IntPatch_ImpPrmIntersection against goldens/intss_iwalk_imp.json (oracle/intss_iwalk_imp.cpp): IsDone, IsEmpty,
//! every line in full (type, transitions, vertices with parameters, arcs, transitions, all points), NbPnts, and the
//! throws. `IMP_CASE=n` runs one case; `IMP_TOL=1` adds a tolerance-mode report of the cases that differ.
mod common;
mod intss_tools_common;
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::intpatch::impprm::ImpPrmIntersection;
use intss_tools_common::{fs, golden, Agreement};
use serde_json::Value;

fn run(c: &Value, agr: &mut Agreement, bad: &mut Vec<String>, tol: &mut Vec<String>) -> Result<usize, String> {
    let qa = intss_tools_common::surface(c["q"].as_str().unwrap(), &fs(&c["qb"]));
    let pa = intss_tools_common::surface(c["p"].as_str().unwrap(), &fs(&c["pb"]));
    let qfirst = c["qfirst"].as_i64() == Some(1);
    let (s1, s2) = if c["noquad"].as_i64() == Some(1) {
        (&pa, &pa)
    } else if qfirst {
        (&qa, &pa)
    } else {
        (&pa, &qa)
    };
    let mut d1 = TopolTool::new(s1).unwrap();
    let mut d2 = TopolTool::new(s2).unwrap();
    let t = fs(&c["tol"]);
    let mut ip = ImpPrmIntersection::new();
    if let Some(sp) = c.get("sp") {
        let sp = fs(sp);
        ip.set_start_point(sp[0], sp[1]);
    }
    let r = ip.perform(s1, &mut d1, s2, &mut d2, t[0], t[1], t[2], t[3]);
    let e = c["e"].as_i64() == Some(1);
    match r {
        // Extrema_ExtPExtS / Extrema_ExtPRevS (point projection on extrusions and revolutions, used by the special
        // points) are not ported in occt-extrema: those cases are counted apart.
        Err(occt_intss::Error::NotImplemented(w)) if !e && w.starts_with("Extrema_") => {
            return Err(format!("blocked: {w}"));
        }
        Err(err) => {
            return if e { Ok(0) } else { Err(format!("Rust error {err:?}")) };
        }
        Ok(()) if e => return Err("OCCT threw, Rust did not".into()),
        Ok(()) => {}
    }
    if ip.is_done() != (c["done"].as_i64() == Some(1)) {
        return Err("IsDone differs".into());
    }
    if !ip.is_done() {
        return Ok(0);
    }
    if ip.is_empty().unwrap() != (c["empty"].as_i64() == Some(1)) {
        bad.push("IsEmpty".into());
    }
    if ip.nb_pnts().unwrap() as i64 != c["np"].as_i64().unwrap() {
        bad.push("NbPnts".into());
    }
    let lines = c["lines"].as_array().unwrap();
    if lines.len() != ip.nb_lines().unwrap() {
        return Err(format!("{} lines vs occt {}", ip.nb_lines().unwrap(), lines.len()));
    }
    for (k, (l, o)) in ip.lines().iter().zip(lines).enumerate() {
        if let Err(b) = common::compare_line(l, o, Some(&d1), Some(&d2), agr) {
            bad.extend(b.into_iter().map(|x| format!("line {k}: {x}")));
        }
        if std::env::var("IMP_TOL").is_ok() {
            let rep = common::compare_line_tol(l, o);
            tol.push(format!("line {k}: {rep:?}"));
        }
    }
    Ok(lines.len())
}

#[test]
fn not_done_accessors() {
    let ip = ImpPrmIntersection::new();
    assert!(!ip.is_done());
    assert!(ip.is_empty().is_err() && ip.nb_lines().is_err() && ip.nb_pnts().is_err());
    assert!(ip.line(1).is_err() && ip.point(1).is_err());
}

#[test]
fn imp_prm() {
    let only: Option<usize> = std::env::var("IMP_CASE").ok().and_then(|v| v.parse().ok());
    let mut agr = Agreement::default();
    let (mut n, mut nl, mut errs) = (0, 0, 0);
    let mut fails = Vec::new();
    let mut blocked = 0;
    for (ci, c) in golden("intss_iwalk_imp").into_iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        n += 1;
        if c["e"].as_i64() == Some(1) {
            errs += 1;
        }
        let mut bad = Vec::new();
        let mut tol = Vec::new();
        let before = agr.max_ulps;
        match run(&c, &mut agr, &mut bad, &mut tol) {
            Ok(k) => nl += k,
            Err(e) if e.starts_with("blocked") => {
                blocked += 1;
                continue;
            }
            Err(e) => bad.push(e),
        }
        if !bad.is_empty() || agr.max_ulps > before {
            fails.push(format!("{ci} {}: {} ulps {:?} {:?}", c["name"], agr.max_ulps, &bad[..bad.len().min(4)], tol));
        }
    }
    eprintln!("imp_prm: {n} cases, {nl} lines, {errs} throws, {blocked} blocked by unported Extrema_ExtPExtS/ExtPRevS");
    for f in fails.iter().take(40) {
        eprintln!("  {f}");
    }
    eprintln!("  {} cases differ", fails.len());
    assert!(fails.is_empty());
    agr.assert_within("imp_prm", 0);
}
