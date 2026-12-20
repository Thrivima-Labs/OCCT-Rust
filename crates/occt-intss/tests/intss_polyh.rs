//! IntPolyh against goldens/intss_polyh.json and goldens/intss_polyh_mail.json (oracle/intss_polyh.cpp):
//! IntPolyh_Intersection with both constructors, and the IntPolyh_MaillageAffinage pipeline (standard pass with
//! the enlarged-zone retry, shifted grids) with the mesh state after refinement, the couples and the full start
//! points of StartPointsChain, on face pairs read from the oracle's .brep text.

use occt_brepadaptor::{BRepAdaptorSurface, SurfaceAdaptor};
use occt_intss::intpolyh::maillage::MaillageAffinage;
use occt_intss::intpolyh::types::{ArrayOfPointNormal, ArrayOfSectionLines, ArrayOfTangentZones, StartPoint};
use occt_intss::intpolyh::{intersection::compute_intersection, tools, PolyhIntersection};
use occt_testkit::{fs, golden, Agreement};
use occt_topo::{Explorer, Face, ShapeEnum};
use serde_json::Value;

fn surface(text: &str) -> SurfaceAdaptor {
    let shape = occt_topo::brep_tools::read(text).unwrap().shape;
    let ex = Explorer::find(&shape, ShapeEnum::Face);
    let face = Face::from_shape_unchecked(ex.current().clone());
    BRepAdaptorSurface::new(&face, true).unwrap().to_surface()
}

fn ints(v: &Value) -> Vec<i64> {
    v.as_array().unwrap().iter().map(|x| x.as_i64().unwrap()).collect()
}

#[derive(Default)]
struct Out {
    x: Vec<i64>,
    v: Vec<f64>,
}

fn put_sp(o: &mut Out, sp: &StartPoint) {
    o.v.extend([sp.x, sp.y, sp.z, sp.u1, sp.v1, sp.u2, sp.v2, sp.lambda1, sp.lambda2, sp.angle]);
    o.x.extend([sp.t1, sp.e1, sp.t2, sp.e2, sp.chain_list].map(|q| q as i64));
}

fn put_result(o: &mut Out, r: &PolyhIntersection) {
    o.x.push(r.is_done() as i64);
    o.x.push(r.is_parallel() as i64);
    if !r.is_done() {
        return;
    }
    let nl = r.nb_section_lines();
    o.x.push(nl as i64);
    for l in 1..=nl {
        let np = r.nb_points_in_line(l);
        o.x.push(np as i64);
        for p in 1..=np {
            let q = r.get_line_point(l, p);
            o.v.extend([q.x, q.y, q.z, q.u1, q.v1, q.u2, q.v2, q.incidence]);
        }
    }
    let nt = r.nb_tangent_zones();
    o.x.push(nt as i64);
    for t in 1..=nt {
        let q = r.get_tangent_zone_point(t, 1);
        o.v.extend([q.x, q.y, q.z, q.u1, q.v1, q.u2, q.v2]);
    }
}

fn put_mesh(o: &mut Out, m: &MaillageAffinage<'_>, id: i32) {
    let me = m.mesh(id);
    let (p, e, t) = (&me.points, &me.edges, &me.triangles);
    o.x.extend([p.nb_items(), e.nb_items(), t.nb_items()].map(|q| q as i64));
    let (mut sx, mut sy, mut sz, mut su, mut sv) = (0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut spoc, mut ndeg) = (0i64, 0i64);
    for i in 0..p.nb_items() {
        let q = &p[i];
        sx += q.x;
        sy += q.y;
        sz += q.z;
        su += q.u;
        sv += q.v;
        spoc += q.poc as i64;
        ndeg += q.degenerated as i64;
    }
    let mut se = [0i64; 4];
    for i in 0..e.nb_items() {
        let q = &e[i];
        se[0] += q.point1 as i64;
        se[1] += q.point2 as i64;
        se[2] += q.triangle1 as i64;
        se[3] += q.triangle2 as i64;
    }
    let mut sdef = 0.0;
    let (mut nposs, mut ntdeg, mut nint, mut spts, mut sedg, mut sor) = (0i64, 0i64, 0i64, 0i64, 0i64, 0i64);
    for i in 0..t.nb_items() {
        let q = &t[i];
        sdef += q.deflection;
        nposs += q.is_intersection_possible as i64;
        ntdeg += q.is_degenerated as i64;
        nint += q.has_intersection as i64;
        spts += q.points[0] as i64 + 3 * q.points[1] as i64 + 7 * q.points[2] as i64;
        sedg += q.edges[0] as i64 + 3 * q.edges[1] as i64 + 7 * q.edges[2] as i64;
        sor += (q.edges_orientations[0] + 3 * q.edges_orientations[1] + 9 * q.edges_orientations[2]) as i64;
    }
    o.x.extend([spoc, ndeg, se[0], se[1], se[2], se[3], nposs, ntdeg, nint, spts, sedg, sor]);
    o.v.extend([sx, sy, sz, su, sv, sdef]);
    let (a, b, c, d, e2, f) = me.bbox.get().unwrap();
    o.v.extend([a, b, c, d, e2, f, me.fleche_min, me.fleche_max]);
}

fn put_couples(o: &mut Out, m: &MaillageAffinage<'_>) {
    o.x.push(m.couples.len() as i64);
    for c in &m.couples {
        o.x.extend([c.index1 as i64, c.index2 as i64, c.analyzed as i64]);
        o.v.push(c.angle);
    }
}

fn put_chain(o: &mut Out, m: &mut MaillageAffinage<'_>) {
    let mut sl = ArrayOfSectionLines::new();
    let mut tz = ArrayOfTangentZones::new();
    sl.init(1000);
    tz.init(10000);
    m.start_points_chain(&mut sl, &mut tz);
    o.x.push(sl.nb_items() as i64);
    for l in 0..sl.nb_items() {
        let n = sl[l].nb_start_points();
        o.x.push(n as i64);
        for p in 0..n {
            put_sp(o, sl[l].value(p));
        }
    }
    o.x.push(tz.nb_items() as i64);
    for t in 0..tz.nb_items() {
        put_sp(o, &tz[t]);
    }
    put_couples(o, m);
}

#[derive(Default)]
struct Tally {
    agr: Agreement,
    ops: u64,
    errors: u64,
    bad: u64,
    printed: u64,
}

impl Tally {
    fn check(&mut self, what: &str, r: occt_intss::Result<Out>, g: &Value) {
        self.ops += 1;
        let r = match (r, g.get("e").is_some()) {
            (Err(_), true) => {
                self.errors += 1;
                return;
            }
            (Err(e), false) => {
                self.bad += 1;
                eprintln!("ERROR {what}: port fails ({e:?}), OCCT does not");
                return;
            }
            (Ok(_), true) => {
                self.bad += 1;
                eprintln!("ERROR {what}: OCCT throws, port does not");
                return;
            }
            (Ok(r), false) => r,
        };
        let gx = ints(&g["x"]);
        let gv = fs(&g["v"]);
        let structural = r.x == gx && r.v.len() == gv.len();
        let identical = structural && r.v.iter().zip(&gv).all(|(a, b)| a.to_bits() == b.to_bits());
        if !identical && self.printed < 10 {
            self.printed += 1;
            eprintln!("MISMATCH {what}: {} vs {} ints, {} vs {} values", r.x.len(), gx.len(), r.v.len(), gv.len());
            if let Some(i) = (0..r.x.len().min(gx.len())).find(|&i| r.x[i] != gx[i]) {
                let lo = i.saturating_sub(3);
                eprintln!("  first int diff at {i}: rust {:?}\n  occt {:?}", &r.x[lo..(i + 6).min(r.x.len())], &gx[lo..(i + 6).min(gx.len())]);
            }
            if let Some(i) = (0..r.v.len().min(gv.len())).find(|&i| r.v[i].to_bits() != gv[i].to_bits()) {
                let lo = i.saturating_sub(2);
                eprintln!("  first value diff at {i}: rust {:?}\n  occt {:?}", &r.v[lo..(i + 4).min(r.v.len())], &gv[lo..(i + 4).min(gv.len())]);
            }
        }
        if !structural {
            self.bad += 1;
            return;
        }
        self.agr.check_all(what, &r.v, &gv);
    }
    fn finish(&self, name: &str) {
        eprintln!("{name}: {} ops, {} bad, {} OCCT throws agreed", self.ops, self.bad, self.errors);
        assert_eq!(self.bad, 0, "{name}: {} ops disagree", self.bad);
        self.agr.assert_within(name, 0);
    }
}

fn only() -> Option<usize> {
    std::env::var("PH_ONLY").ok().map(|s| s.parse().unwrap())
}

#[test]
fn intss_polyh_intersection() {
    let mut tl = Tally::default();
    let mut lines = 0u64;
    let mut points = 0u64;
    let (mut adv_req, mut adv_used) = (0u64, 0u64);
    for (ci, c) in golden("intss_polyh").iter().enumerate() {
        if only().is_some_and(|o| o != ci) {
            continue;
        }
        let s1 = surface(c["b1"].as_str().unwrap());
        let s2 = surface(c["b2"].as_str().unwrap());
        for g in c["ops"].as_array().unwrap() {
            let k = g["k"].as_str().unwrap();
            let i = ints(&g["i"]).iter().map(|&q| q as i32).collect::<Vec<_>>();
            let what = format!("case {ci} fam {} {k} {i:?}", c["fam"]);
            let r = (|| {
                let res = if k == "std" {
                    PolyhIntersection::new(&s1, i[0], i[1], &s2, i[2], i[3])?
                } else {
                    let a = fs(&g["a"]);
                    let (n0, n1, n2) = (i[0] as usize, (i[0] + i[1]) as usize, (i[0] + i[1] + i[2]) as usize);
                    PolyhIntersection::with_params(&s1, &a[..n0], &a[n0..n1], &s2, &a[n1..n2], &a[n2..])?
                };
                adv_req += res.adv_required as u64;
                adv_used += res.adv_used as u64;
                let mut o = Out::default();
                put_result(&mut o, &res);
                Ok(o)
            })();
            if let Ok(o) = &r {
                if o.x.len() > 2 {
                    lines += o.x[2] as u64;
                    points += (o.v.len() / 8) as u64;
                }
            }
            tl.check(&what, r, g);
        }
    }
    eprintln!("intss_polyh: {lines} section lines, ~{points} points; advanced pass run {adv_req} times, used {adv_used}");
    assert!(adv_used > 0 && adv_req > adv_used, "the goldens must exercise both outcomes of the advanced pass");
    tl.finish("intss_polyh");
}

#[test]
fn intss_polyh_maillage() {
    let mut tl = Tally::default();
    for (ci, c) in golden("intss_polyh_mail").iter().enumerate() {
        if only().is_some_and(|o| o != ci) {
            continue;
        }
        let s1 = surface(c["b1"].as_str().unwrap());
        let s2 = surface(c["b2"].as_str().unwrap());
        for g in c["ops"].as_array().unwrap() {
            let k = g["k"].as_str().unwrap();
            let i = ints(&g["i"]).iter().map(|&q| q as i32).collect::<Vec<_>>();
            let what = format!("case {ci} fam {} {k} {i:?}", c["fam"]);
            let r = (|| {
                let mut o = Out::default();
                let (u1, v1) = tools::make_sampling(&s1, i[0], i[1], false)?;
                let (u2, v2) = tools::make_sampling(&s2, i[2], i[3], false)?;
                let d1 = tools::compute_deflection(&s1, &u1, &v1)?;
                let d2 = tools::compute_deflection(&s2, &u2, &v2)?;
                let mut m = MaillageAffinage::new(&s1, i[0], i[1], &s2, i[2], i[3]);
                if k == "mail" {
                    o.v.extend([d1, d2]);
                    m.fill_array_of_pnt_params(1, &u1, &v1, Some(d1))?;
                    m.fill_array_of_pnt_params(2, &u2, &v2, Some(d2))?;
                    let fin = compute_intersection(&mut m)?;
                    o.x.push(fin as i64);
                    let mut fin2 = -1;
                    if fin == 0 {
                        let (a, b) = tools::is_enlarge_possible(&s1)?;
                        let (cc, d) = tools::is_enlarge_possible(&s2)?;
                        if a || b || cc || d {
                            m.enlarge_zone = true;
                            m.fill_array_of_pnt(1)?;
                            m.fill_array_of_pnt(2)?;
                            fin2 = compute_intersection(&mut m)?;
                            m.enlarge_zone = false;
                        }
                    }
                    o.x.push(fin2 as i64);
                } else {
                    let mut p1 = ArrayOfPointNormal::new();
                    let mut p2 = ArrayOfPointNormal::new();
                    tools::fill_array_of_point_normal(&s1, &u1, &v1, &mut p1)?;
                    tools::fill_array_of_point_normal(&s2, &u2, &v2, &mut p2)?;
                    m.fill_array_of_pnt_normals(1, i[4] != 0, &p1, &u1, &v1, d1)?;
                    m.fill_array_of_pnt_normals(2, i[5] != 0, &p2, &u2, &v2, d2)?;
                    o.x.push(compute_intersection(&mut m)? as i64);
                }
                put_mesh(&mut o, &m, 1);
                put_mesh(&mut o, &m, 2);
                put_chain(&mut o, &mut m);
                Ok(o)
            })();
            tl.check(&what, r, g);
        }
    }
    tl.finish("intss_polyh_mail");
}
