//! Adaptor3d_HSurfaceTool sample counts and Adaptor3d_TopolTool (restrictions, vertices, Classify, sampling) on
//! every surface kind against goldens/intss_tools_surf.json (oracle/intss_tools_surf.cpp).
mod intss_tools_common;
use intss_tools_common::*;
use occt_geom::SurfaceType;
use occt_gp::Pnt2d;
use occt_intss::adaptor::hsurface_tool as hst;
use occt_intss::adaptor::topol_tool::{get_cone_apex_param, TopolTool};

#[test]
fn surface_tools() {
    let mut agr = Agreement::default();
    let mut fails = 0;
    let mut undefined = 0;
    let mut kinds = std::collections::BTreeMap::<String, u32>::new();
    for (ci, c) in golden("intss_tools_surf").iter().enumerate() {
        let b = fs(&c["b"]);
        let a = surface(c["brep"].as_str().unwrap(), &b);
        let ov = fs(&c["v"]);
        let mut rec = Rec::default();
        rec.q(|t| {
            put!(t, hst::nb_samples_u(&a)? as f64, hst::nb_samples_v(&a)? as f64);
            Ok(())
        });
        // The ranges are recorded in the golden ahead of their counts.
        for _ in 0..4 {
            let o = rec.v.len();
            let (u1, u2, v1, v2) = (ov[o], ov[o + 1], ov[o + 2], ov[o + 3]);
            rec.q(|t| {
                put!(t, u1, u2, v1, v2);
                put!(t, hst::nb_samples_u_range(&a, u1, u2)? as f64, hst::nb_samples_v_range(&a, v1, v2)? as f64);
                Ok(())
            });
        }
        let mut tt = TopolTool::new(&a).unwrap();
        let arcs: Vec<_> = {
            let mut v = Vec::new();
            tt.init();
            while tt.more() {
                v.push(tt.value().unwrap());
                tt.next();
            }
            v
        };
        rec.q(|t| {
            put!(t, arcs.len() as f64);
            Ok(())
        });
        for (i, arc) in arcs.iter().enumerate() {
            assert_eq!(tt.arc_index(arc), Some(i));
            rec.q(|t| {
                let l = arc.line()?;
                put!(t, *l.location(), *l.direction(), arc.first_parameter(), arc.last_parameter());
                Ok(())
            });
            tt.initialize_arc(arc).unwrap();
            let tt = &mut tt;
            rec.q(|t| {
                let mut n = 0;
                tt.init_vertex_iterator();
                while tt.more_vertex() {
                    n += 1;
                    tt.next_vertex();
                }
                put!(t, n as f64);
                tt.init_vertex_iterator();
                while tt.more_vertex() {
                    let vx = tt.vertex()?;
                    put!(t, vx.value(), tt.orientation_vertex(&vx) as i32 as f64, vx.resolution(), vx.parameter(arc)?);
                    tt.next_vertex();
                }
                Ok(())
            });
        }
        for p in fs(&c["cl"]).chunks(3) {
            let (pt, tol) = (Pnt2d::new(p[0], p[1]), p[2]);
            rec.q(|t| {
                put!(t, tt.classify(&pt, tol, true) as i32 as f64, tt.is_the_point_on(&pt, tol, true) as i32 as f64);
                Ok(())
            });
        }
        rec.q(|t| {
            put!(t, tt.domain_is_infinite() as i32 as f64, tt.is_uniform_sampling()? as i32 as f64);
            Ok(())
        });
        rec.q(|t| {
            put!(t, tt.nb_samples_u()? as f64, tt.nb_samples_v()? as f64, tt.nb_samples()? as f64);
            Ok(())
        });
        let ns = tt.nb_samples().unwrap_or(0);
        let mut i = 1;
        while i <= ns.min(150) {
            rec.q(|t| {
                let (p2, p3) = tt.sample_point(i)?;
                put!(t, i as f64, p2, p3);
                Ok(())
            });
            i += if ns > 150 { 3 } else { 1 };
        }
        if a.get_type().unwrap() == SurfaceType::Cone {
            rec.q(|t| {
                let (u, v) = get_cone_apex_param(&a.cone()?);
                put!(t, u, v);
                Ok(())
            });
        }
        let sp = fs(&c["sp"]);
        let mut skip = false;
        for pass in sp.chunks(3) {
            let (defl, nu, nv) = (pass[0], pass[1] as i32, pass[2] as i32);
            let mut ok = true;
            rec.q(|t| {
                let r = tt.sample_pnts(defl, nu, nv);
                if r.is_err() {
                    ok = false;
                }
                r?;
                put!(t, tt.nb_samples_u()? as f64, tt.nb_samples_v()? as f64);
                for &u in tt.u_parameters().unwrap() {
                    put!(t, u);
                }
                for &v in tt.v_parameters().unwrap() {
                    put!(t, v);
                }
                Ok(())
            });
            if tt.samples_undefined() {
                skip = true;
            }
            if !ok {
                break;
            }
            let n = tt.nb_samples().unwrap();
            let mut i = 1;
            while i <= n {
                rec.q(|t| {
                    let (p2, p3) = tt.sample_point(i)?;
                    put!(t, i as f64, p2, p3);
                    Ok(())
                });
                i += 1 + n / 60;
            }
        }
        if skip {
            undefined += 1;
            continue;
        }
        fails += rec.check(c, &mut agr, &format!("case {ci} {}", c["name"]));
        *kinds.entry(c["name"].as_str().unwrap().to_string()).or_default() += 1;
    }
    eprintln!("surface_tools: {kinds:?}, {fails} failing queries agreed, {undefined} cases with OCCT UB skipped");
    agr.assert_within("surface_tools", 0);
}
