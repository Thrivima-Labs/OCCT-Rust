//! IntPatch_PrmPrmIntersection (with IntPatch_RstInt and IntPatch_WLineTool) against OCCT 8.0.2:
//! goldens/intss_prmprm{,_b,_q,_q2,_lst,_grid,_wlt,_tz}.json from oracle/intss_prmprm.cpp (see there for the cases and
//! the format). Every case compares the throw, IsDone, IsEmpty, the sample counts and every line exactly (type,
//! transitions, every WLine point, periods, arcs, purging flag, every vertex with its parameters on both surfaces
//! and on the line, tolerance, transitions, arcs by index and parameter on the arc); then ComputePurgedWLine of each
//! line, JoinWLines and ExtendTwoWLines on lines that themselves agreed exactly, and (intss_prmprm_wlt) on two
//! pieces cut from a walked line. Where a line differs, the
//! tolerance comparison measures how far apart the two are.

mod common;

use common::*;
use occt_brepadaptor::SurfaceAdaptor as Surface;
use occt_bnd::BndBox2d;
use occt_geom::SurfaceType;
use occt_gp::{Pnt, Pnt2d};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::intpatch::line::{Line, LineTrans};
use occt_intss::intpatch::point::Point;
use occt_intss::intpatch::prmprm::PrmPrmIntersection;
use occt_intss::intpatch::wline::WLine;
use occt_intss::intpatch::wline_tool::{compute_purged_wline, extend_two_wlines, join_wlines};
use occt_intss::intsurf::{LineOn2S, PntOn2S};
use occt_testkit::{f, fs, golden, Agreement};
use serde_json::Value;

#[derive(Default)]
struct Stats {
    agr: Agreement,
    cases: usize,
    exact_cases: usize,
    throws: usize,
    lines: usize,
    exact_lines: usize,
    tool_checks: usize,
    tool_exact: usize,
    tool_skipped: usize,
    bad: Vec<String>,
    /// Tolerance mode on the differing lines: (same counts, max vertex distance, max point distance).
    tol: Vec<(String, bool, f64, f64)>,
}

/// The surfaces and tools of a case (the tools borrow the surfaces).
fn with_case<R>(c: &Value, body: impl FnOnce(&Surface, &Surface) -> R) -> R {
    let s1 = surface(&c["s1"]);
    let s2 = surface(&c["s2"]);
    body(&s1, &s2)
}

fn pnts_json(l: &[PntOn2S]) -> Vec<f64> {
    let mut v = Vec::new();
    for p in l {
        let (u1, v1, u2, v2) = p.parameters();
        v.extend([p.value().x(), p.value().y(), p.value().z(), u1, v1, u2, v2]);
    }
    v
}

/// Compares a list of lines; returns whether all agreed exactly.
fn cmp_lines(st: &mut Stats, tag: &str, port: &[Line], occt: &Value, t1: &TopolTool, t2: &TopolTool) -> Vec<bool> {
    let o = occt.as_array().unwrap();
    if port.len() != o.len() {
        st.bad.push(format!("{tag}: {} lines, OCCT {}", port.len(), o.len()));
        return vec![false; o.len()];
    }
    let mut ok = Vec::new();
    for (k, (l, j)) in port.iter().zip(o).enumerate() {
        st.lines += 1;
        let mut agr = Agreement::default();
        let r = compare_line(l, j, Some(t1), Some(t2), &mut agr);
        let exact = r.is_ok() && agr.max_ulps == 0;
        if exact {
            st.exact_lines += 1;
        } else {
            let t = compare_line_tol(l, j);
            st.tol.push((format!("{tag} line {k}"), t.same_counts, t.max_vertex_dist, t.max_point_dist));
            if let Err(b) = r {
                st.bad.push(format!("{tag} line {k}: {}", b.iter().take(3).cloned().collect::<Vec<_>>().join("; ")));
            } else {
                st.bad.push(format!("{tag} line {k}: {}", agr.worst));
            }
        }
        // The running agreement over all values.
        st.agr.compared += agr.compared;
        st.agr.exact += agr.exact;
        if agr.max_ulps > st.agr.max_ulps {
            st.agr.max_ulps = agr.max_ulps;
            st.agr.max_abs = agr.max_abs;
            st.agr.worst = format!("{tag} line {k}: {}", agr.worst);
        }
        ok.push(exact);
    }
    ok
}

fn bool_of(v: &Value) -> i64 {
    v.as_i64().unwrap()
}

/// The oracle's `piece`: points a..b of `w` (reversed when `rev`), undecided transitions, a vertex at each end.
fn piece(w: &WLine, a: i32, b: i32, rev: bool, tol: f64) -> Line {
    let mut l = LineOn2S::new();
    if rev {
        for k in (a..=b).rev() {
            l.add(w.point(k));
        }
    } else {
        for k in a..=b {
            l.add(w.point(k));
        }
    }
    let n = l.nb_points();
    let ends: Vec<(i32, PntOn2S)> = [1, n].iter().map(|&k| (k, *l.value(k))).collect();
    let mut r = WLine::new(l, false, LineTrans::Undecided);
    for (k, p) in ends {
        let mut v = Point::new();
        let (u1, v1, u2, v2) = p.parameters();
        v.set_value_tol(p.value(), tol, false);
        v.set_parameters(u1, v1, u2, v2);
        v.set_parameter(k as f64);
        r.add_vertex(&v, false);
    }
    Line::W(r)
}

/// The "wlt" cases: JoinWLines / ExtendTwoWLines on two pieces of a walked line.
#[allow(clippy::too_many_arguments)]
fn wlt_ops(st: &mut Stats, tag: &str, c: &Value, pp: &PrmPrmIntersection, s1: &Surface, s2: &Surface, t1: &TopolTool, t2: &TopolTool) {
    let tt = f(&c["tt"]);
    for (k, o) in c["ops"].as_array().unwrap().iter().enumerate() {
        let src = o["src"].as_i64().unwrap() as i32;
        let (m, g, rev) = (o["m"].as_i64().unwrap() as i32, o["g"].as_i64().unwrap() as i32, o["rev"].as_i64().unwrap() != 0);
        let w = pp.line(src).unwrap().as_wline().unwrap();
        let n = w.nb_pnts();
        let join = o["o"] == "jn";
        let mut sl = if join {
            vec![piece(w, 1, m, false, tt), piece(w, m, n, rev, tt)]
        } else {
            vec![piece(w, 1, m - g, false, tt), piece(w, m + g, n, rev, tt)]
        };
        let r = if join {
            let mut sp: Vec<Point> = Vec::new();
            join_wlines(&mut sl, &mut sp, s1, s2, tt)
        } else {
            let mut b1 = BndBox2d::new();
            let mut b2 = BndBox2d::new();
            b1.update(s1.first_u_parameter(), s1.first_v_parameter(), s1.last_u_parameter(), s1.last_v_parameter());
            b2.update(s2.first_u_parameter(), s2.first_v_parameter(), s2.last_u_parameter(), s2.last_v_parameter());
            b1.enlarge(occt_gp::precision::p_confusion());
            b2.enlarge(occt_gp::precision::p_confusion());
            let per = |s: &Surface| {
                [
                    if s.is_u_periodic().unwrap() { s.u_period().unwrap() } else { 0.0 },
                    if s.is_v_periodic().unwrap() { s.v_period().unwrap() } else { 0.0 },
                ]
            };
            let (p1, p2) = (per(s1), per(s2));
            extend_two_wlines(&mut sl, s1, s2, 1e-3, &[p1[0], p1[1], p2[0], p2[1]], &b1, &b2, &[])
        };
        st.tool_checks += 1;
        match (r, o.get("e").is_some()) {
            (Err(_), true) => st.tool_exact += 1,
            (Ok(()), false) => {
                let (before, nl) = (st.exact_lines, st.lines);
                let ok = cmp_lines(st, &format!("{tag} op {k}"), &sl, &o["lines"], t1, t2);
                st.exact_lines = before;
                st.lines = nl;
                if ok.iter().all(|&b| b) {
                    st.tool_exact += 1;
                }
            }
            (r, e) => st.bad.push(format!("{tag} op {k}: port {:?} OCCT throws {e}", r.err())),
        }
    }
}

fn run(name: &str) -> Stats {
    let mut st = Stats::default();
    for (ci, c) in golden(name).iter().enumerate() {
        st.cases += 1;
        let bad_before = st.bad.len();
        let tag = format!("{name}[{ci}] f{}", c["f"]);
        with_case(c, |s1, s2| {
            let mut t1 = TopolTool::new(s1).unwrap();
            let mut t2 = TopolTool::new(s2).unwrap();
            let (tt, ep, df, inc) = (f(&c["tt"]), f(&c["ep"]), f(&c["df"]), f(&c["in"]));
            let mut pp = PrmPrmIntersection::new();
            let kind = c["k"].as_str().unwrap();
            let mut lof: Vec<PntOn2S> = Vec::new();
            let r = match kind {
                "cf" | "wlt" => pp.perform(s1, &mut t1, s2, &mut t2, tt, ep, df, inc, true),
                "lst" => {
                    let l = line_on_2s(&fs(&c["lp"]));
                    lof = l.points().to_vec();
                    pp.perform_list(s1, &mut t1, s2, &mut t2, tt, ep, df, inc, &mut lof)
                }
                _ => {
                    let sp = fs(&c["sp"]);
                    pp.perform_start(s1, &mut t1, s2, &mut t2, sp[0], sp[1], sp[2], sp[3], tt, ep, df, inc)
                }
            };
            let occt_throws = c.get("e").is_some();
            if occt_throws || r.is_err() {
                if occt_throws != r.is_err() {
                    st.bad.push(format!("{tag}: throw port {:?} OCCT {occt_throws}", r.err()));
                } else {
                    st.throws += 1;
                }
                return;
            }
            if let Some(ns) = c.get("ns") {
                let port = [
                    t1.nb_samples_u().unwrap(),
                    t1.nb_samples_v().unwrap(),
                    t2.nb_samples_u().unwrap(),
                    t2.nb_samples_v().unwrap(),
                ];
                let occt: Vec<i64> = ns.as_array().unwrap().iter().map(|v| v.as_i64().unwrap()).collect();
                if port.iter().map(|&x| x as i64).collect::<Vec<_>>() != occt {
                    st.bad.push(format!("{tag}: samples {port:?} OCCT {occt:?}"));
                }
            }
            if pp.is_done() as i64 != bool_of(&c["dn"]) {
                st.bad.push(format!("{tag}: done {} OCCT {}", pp.is_done(), c["dn"]));
                return;
            }
            let em = pp.is_empty().map(|e| e as i64).unwrap_or(-1);
            if c.get("em").is_some() && em != bool_of(&c["em"]) {
                st.bad.push(format!("{tag}: empty {em} OCCT {}", c["em"]));
            }
            if !pp.is_done() {
                return;
            }
            if kind == "wlt" {
                wlt_ops(&mut st, &tag, c, &pp, s1, s2, &t1, &t2);
                return;
            }
            if let Some(lo) = c.get("lo") {
                st.agr.check_all(&format!("{tag} lo"), &pnts_json(&lof), &fs(lo));
            }
            let ok = cmp_lines(&mut st, &tag, pp.lines(), &c["lines"], &t1, &t2);

            // ComputePurgedWLine of each line that agreed.
            if let Some(pg) = c.get("pg") {
                for (k, l) in pp.lines().iter().enumerate() {
                    if !ok.get(k).copied().unwrap_or(false) {
                        st.tool_skipped += 1;
                        continue;
                    }
                    let o = &pg[k];
                    let w = l.as_wline().unwrap();
                    let r = compute_purged_wline(w, s1, s2, &t1, &t2);
                    st.tool_checks += 1;
                    let good = match (r, o) {
                        (Err(_), o) if o.get("e").is_some() => true,
                        (Ok(None), Value::Null) => true,
                        (Ok(Some(p)), o) if o.is_object() && o.get("e").is_none() => {
                            let mut agr = Agreement::default();
                            let res = compare_line(&Line::W(p), o, Some(&t1), Some(&t2), &mut agr);
                            res.is_ok() && agr.max_ulps == 0
                        }
                        (r, o) => {
                            st.bad.push(format!("{tag} purge {k}: port {} OCCT {}", match r {
                                Err(e) => format!("{e:?}"),
                                Ok(None) => "null".into(),
                                Ok(Some(_)) => "line".into(),
                            }, if o.is_null() { "null" } else { "line/e" }));
                            false
                        }
                    };
                    if good {
                        st.tool_exact += 1;
                    } else if st.bad.last().map(|b| !b.contains("purge")).unwrap_or(true) {
                        st.bad.push(format!("{tag} purge {k}: line differs"));
                    }
                }
            }
            let all_ok = ok.iter().all(|&b| b);
            // JoinWLines (cylinder pairs) and ExtendTwoWLines, on the lines when they all agreed.
            for key in ["jn", "ex"] {
                let Some(o) = c.get(key) else { continue };
                if !all_ok || o.get("e2").is_some() {
                    st.tool_skipped += 1;
                    continue;
                }
                st.tool_checks += 1;
                let mut slin: Vec<Line> = pp.lines().to_vec();
                let r = if key == "jn" {
                    let mut spnt: Vec<Point> = Vec::new();
                    join_wlines(&mut slin, &mut spnt, s1, s2, tt)
                } else {
                    let mut b1 = BndBox2d::new();
                    let mut b2 = BndBox2d::new();
                    for (b, s) in [(&mut b1, s1), (&mut b2, s2)] {
                        let (uf, ul, vf, vl) =
                            (s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter());
                        for (u, v) in [(uf, vf), (ul, vf), (ul, vl), (uf, vl)] {
                            b.add_pnt(&Pnt2d::new(u, v));
                        }
                        b.enlarge(occt_gp::precision::p_confusion());
                    }
                    let per = |s: &Surface| {
                        [
                            if s.is_u_periodic().unwrap() { s.u_period().unwrap() } else { 0.0 },
                            if s.is_v_periodic().unwrap() { s.v_period().unwrap() } else { 0.0 },
                        ]
                    };
                    let (p1, p2) = (per(s1), per(s2));
                    let periods = [p1[0], p1[1], p2[0], p2[1]];
                    let mut crit: Vec<Pnt> = Vec::new();
                    for s in [s1, s2] {
                        match s.get_type().unwrap() {
                            SurfaceType::Cone => crit.push(s.cone().unwrap().apex()),
                            SurfaceType::Sphere => {
                                crit.push(s.value(0.0, std::f64::consts::FRAC_PI_2).unwrap());
                                crit.push(s.value(0.0, -std::f64::consts::FRAC_PI_2).unwrap());
                            }
                            _ => {}
                        }
                    }
                    extend_two_wlines(&mut slin, s1, s2, tt, &periods, &b1, &b2, &crit)
                };
                match (r, o.get("e").is_some()) {
                    (Err(_), true) => st.tool_exact += 1,
                    (Ok(()), false) => {
                        let before = st.exact_lines;
                        let n = st.lines;
                        let ok2 = cmp_lines(&mut st, &format!("{tag} {key}"), &slin, &o["lines"], &t1, &t2);
                        // Tool lines are counted as tool checks, not as Perform lines.
                        st.exact_lines = before;
                        st.lines = n;
                        if ok2.iter().all(|&b| b) {
                            st.tool_exact += 1;
                        }
                    }
                    (r, e) => st.bad.push(format!("{tag} {key}: port {:?} OCCT throws {e}", r.err())),
                }
            }

            // The second Perform (ClearFlag = false) of the list cases.
            if let Some(l2) = c.get("lines2") {
                let r = pp.perform(s1, &mut t1, s2, &mut t2, tt, ep, df, inc, false);
                if r.is_err() != c.get("e2").is_some() {
                    st.bad.push(format!("{tag}: second Perform port {:?}", r.err()));
                    return;
                }
                cmp_lines(&mut st, &format!("{tag} 2"), pp.lines(), l2, &t1, &t2);
            }
        });
        if st.bad.len() == bad_before {
            st.exact_cases += 1;
        }
    }
    st
}

fn report(name: &str, st: &Stats) {
    eprintln!(
        "{name}: {} cases, {} exact ({} throws agree); lines {}/{} exact; tools {}/{} exact ({} skipped)",
        st.cases, st.exact_cases, st.throws, st.exact_lines, st.lines, st.tool_exact, st.tool_checks, st.tool_skipped
    );
    for b in st.bad.iter().take(12) {
        eprintln!("  {b}");
    }
    let mut worst = (0.0f64, 0.0f64, 0usize);
    for (_, same, dv, dp) in &st.tol {
        worst.0 = worst.0.max(*dv);
        worst.1 = worst.1.max(*dp);
        if !same {
            worst.2 += 1;
        }
    }
    if !st.tol.is_empty() {
        eprintln!(
            "  tolerance mode on {} differing lines: max vertex distance {:e}, max point distance {:e}, {} with other counts",
            st.tol.len(),
            worst.0,
            worst.1,
            worst.2
        );
    }
}

fn check(name: &str) {
    let st = run(name);
    report(name, &st);
    st.agr.assert_within(name, 0);
    assert!(st.bad.is_empty(), "{name}: {} mismatches, first: {}", st.bad.len(), st.bad[0]);
}

#[test]
fn prmprm() {
    check("intss_prmprm");
}
#[test]
fn prmprm_b() {
    check("intss_prmprm_b");
}
#[test]
fn prmprm_quadrics() {
    check("intss_prmprm_q");
}
#[test]
fn prmprm_quadrics_2() {
    check("intss_prmprm_q2");
}
#[test]
fn prmprm_list_and_start() {
    check("intss_prmprm_lst");
}
#[test]
fn prmprm_grid() {
    check("intss_prmprm_grid");
}
#[test]
fn prmprm_wline_tool() {
    check("intss_prmprm_wlt");
}
#[test]
fn prmprm_tangent() {
    check("intss_prmprm_tz");
}
