//! IntPatch_TheIWalking (IntWalk_IWalking.gxx) against goldens/intss_iwalk.json (oracle/intss_iwalk.cpp): the walk
//! run on the oracle's own path and interior points, every line point, flag, index and the function's evaluation
//! counts compared.
mod intss_tools_common;
use intss_tools_common::*;
use occt_gp::{Dir2d, Pnt, Vec2d, Vec3};
use occt_intss::adaptor::Surface;
use occt_intss::intpatch::surf_function::SurfFunction;
use occt_intss::intsurf::interior_point::InteriorPoint;
use occt_intss::intsurf::path_point::PathPoint;
use occt_intss::intsurf::quadric::Quadric;
use occt_intss::intsurf::quadric_tool;
use occt_intss::intwalk::iwalking::{CountingFunction, IWalking};
use occt_geom::SurfaceType;
use serde_json::Value;

pub fn quadric_of(a: &Surface) -> Quadric {
    match a.get_type().unwrap() {
        SurfaceType::Plane => Quadric::from_plane(&a.plane().unwrap()),
        SurfaceType::Cylinder => Quadric::from_cylinder(&a.cylinder().unwrap()),
        SurfaceType::Sphere => Quadric::from_sphere(&a.sphere().unwrap()),
        _ => Quadric::from_cone(&a.cone().unwrap()),
    }
}

struct Rd<'a>(&'a [f64], usize);
impl Rd<'_> {
    fn f(&mut self) -> f64 {
        self.1 += 1;
        self.0[self.1 - 1]
    }
    fn n(&mut self) -> usize {
        self.f() as usize
    }
    fn p(&mut self) -> Pnt {
        Pnt::new(self.f(), self.f(), self.f())
    }
}

/// The walk's inputs as the oracle wrote them.
pub fn inputs(v: &Value) -> (Vec<PathPoint>, Vec<InteriorPoint>) {
    let v = fs(v);
    let mut r = Rd(&v, 0);
    let mut pp = Vec::new();
    for _ in 0..r.n() {
        let p = r.p();
        let m = r.n();
        let (u, w) = (r.f(), r.f());
        let mut q = PathPoint::new(p, u, w);
        for _ in 0..m {
            let (u, w) = (r.f(), r.f());
            q.add_uv(u, w);
        }
        let (pass, tgt) = (r.f() != 0.0, r.f() != 0.0);
        if tgt {
            q.set_tangency(true);
        } else {
            let d3 = Vec3::new(r.f(), r.f(), r.f());
            let d2 = Dir2d::from_xy_unchecked(occt_gp::XY::new(r.f(), r.f()));
            q.set_directions(d3, d2);
        }
        q.set_passing(pass);
        pp.push(q);
    }
    let mut ip = Vec::new();
    for _ in 0..r.n() {
        let p = r.p();
        let (u, w) = (r.f(), r.f());
        let d3 = Vec3::new(r.f(), r.f(), r.f());
        let d2 = Vec2d::new(r.f(), r.f());
        ip.push(InteriorPoint::new(p, u, w, d3, d2));
    }
    (pp, ip)
}

fn walk(c: &Value, counts: &mut [u64; 3]) -> occt_intss::Result<Vec<f64>> {
    let qa = surface(c["q"].as_str().unwrap(), &fs(&c["qb"]));
    let a = surface(c["p"].as_str().unwrap(), &fs(&c["pb"]));
    let quad = quadric_of(&qa);
    let tol = fs(&c["tol"]);
    let (pp, ip) = inputs(&c["in"]);
    let mut f = SurfFunction::new(&quad);
    f.set_tolerance(quadric_tool::tolerance(&quad)?);
    f.set_surface(&a);
    let mut cf = CountingFunction::new(f);
    let mut iw = IWalking::new(tol[1], tol[2], tol[3], c["fill"].as_i64() == Some(1));
    let r = iw.perform(&pp, &ip, &mut cf, &a, c["rev"].as_i64() == Some(1));
    *counts = cf.counts;
    r?;
    let mut o = vec![iw.is_done() as i32 as f64];
    if iw.is_done() {
        o.push(iw.nb_lines()? as f64);
        for l in 1..=iw.nb_lines()? {
            let line = iw.value(l)?;
            o.push(line.nb_points() as f64);
            for k in 1..=line.nb_points() {
                let p = line.value(k);
                let (a, b, cc, d) = p.parameters();
                put!(&mut o, *p.value(), a, b, cc, d);
            }
            let fi = if line.has_first_point() { line.first_point_index()? } else { 0 };
            let li = if line.has_last_point() { line.last_point_index()? } else { 0 };
            o.extend([line.is_closed(), line.has_first_point(), line.has_last_point()].map(|b| b as i32 as f64));
            o.extend([fi as f64, li as f64, line.nb_passing_point() as f64]);
            for k in 1..=line.nb_passing_point() {
                let (a, b) = line.passing_point(k);
                o.extend([a as f64, b as f64]);
            }
            let (tv, it) = line.tangent_vector();
            put!(&mut o, tv, it as f64);
            o.extend([line.is_tangent_at_begining() as i32 as f64, line.is_tangent_at_end() as i32 as f64]);
        }
        o.push(iw.nb_single_pnts()? as f64);
        for k in 1..=iw.nb_single_pnts()? {
            put!(&mut o, *iw.single_pnt(k)?.value());
        }
    }
    Ok(o)
}

#[test]
fn iwalking() {
    let mut agr = Agreement::default();
    let only: Option<usize> = std::env::var("IW_CASE").ok().and_then(|v| v.parse().ok());
    let (mut n, mut lines, mut pts, mut errs, mut cnt_bad) = (0, 0, 0usize, 0, Vec::new());
    let mut bad = Vec::new();
    for (ci, c) in golden("intss_iwalk").into_iter().enumerate() {
        if only.is_some_and(|o| o != ci) {
            continue;
        }
        n += 1;
        let mut counts = [0u64; 3];
        let r = walk(&c, &mut counts);
        let e = c["e"].as_i64() == Some(1);
        match r {
            Err(err) => {
                if !e {
                    bad.push(format!("{ci} {}: Rust error {err:?}", c["name"]));
                } else {
                    errs += 1;
                }
            }
            Ok(v) => {
                if e {
                    bad.push(format!("{ci} {}: OCCT threw, Rust did not", c["name"]));
                    continue;
                }
                let g = fs(&c["v"]);
                if v.len() != g.len() {
                    bad.push(format!("{ci} {}: length {} vs {}", c["name"], v.len(), g.len()));
                    continue;
                }
                let before = agr.max_ulps;
                agr.check_all(&format!("{ci}"), &v, &g);
                if agr.max_ulps > before {
                    bad.push(format!("{ci} {}: {} ulps", c["name"], agr.max_ulps));
                }
                if g[0] == 1.0 {
                    lines += g[1] as usize;
                }
                pts += g.len();
            }
        }
        let gc: Vec<u64> = fs(&c["c"]).iter().map(|x| *x as u64).collect();
        if gc != counts {
            cnt_bad.push(format!("{ci}: {counts:?} vs {gc:?}"));
        }
    }
    eprintln!("iwalking: {n} cases, {lines} lines, {pts} values, {errs} errors agreed");
    for b in bad.iter().take(30) {
        eprintln!("  {b}");
    }
    eprintln!("  {} count mismatches {:?}", cnt_bad.len(), cnt_bad.iter().take(10).collect::<Vec<_>>());
    assert!(bad.is_empty(), "{} cases differ", bad.len());
    assert!(cnt_bad.is_empty(), "{} cases differ in evaluation counts", cnt_bad.len());
    agr.assert_within("iwalking", 0);
}
