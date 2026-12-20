use occt_brepadaptor::brep::BRepAdaptorSurface;
use occt_brepadaptor::surface::SurfaceAdaptor;
use occt_geom::{CurveType, SurfaceType};
use occt_gp::{Ax3, Cone, Cylinder, Dir, Pnt, Sphere, Vec3};
use occt_hlr::contap::{ContAna, Contour, IType};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_prim::api::MakeOneAxis;
use occt_testkit::{f, fa, golden, Agreement};
use occt_topo::top_abs::ShapeEnum;
use occt_topo::top_exp::Explorer;
use occt_topo::topods::{Face, Shape};
use std::f64::consts::PI;

fn run_contour(shape: &Shape, dir: Dir, persp: bool, eye: Pnt) -> (usize, usize, usize, usize, usize) {
    let mut nb_lines = 0;
    let mut nb_lin = 0;
    let mut nb_circ = 0;
    let mut nb_walk = 0;
    let mut nb_rst = 0;
    let mut ex = Explorer::new(shape, ShapeEnum::Face, ShapeEnum::Vertex);
    while ex.more() {
        if ex.current().shape_type() == ShapeEnum::Face {
            let face = Face::from_shape_unchecked(ex.current().clone());
            if let Ok(bas) = BRepAdaptorSurface::new(&face, true) {
                if bas.get_type() != SurfaceType::Plane {
                    let surf = SurfaceAdaptor::Transformed(Box::new((*bas).clone()));
                    if let Ok(mut dom) = TopolTool::new(&surf) {
                        let mut ct = if persp {
                            Contour::with_eye(eye)
                        } else {
                            Contour::with_direction(Vec3::from_dir(&dir))
                        };
                        if ct.perform(&surf, &mut dom).is_ok() && ct.is_done() {
                            for cl in ct.lines() {
                                nb_lines += 1;
                                match cl.type_contour() {
                                    IType::Lin => nb_lin += 1,
                                    IType::Circle => nb_circ += 1,
                                    IType::Walking => nb_walk += 1,
                                    IType::Restriction => nb_rst += 1,
                                }
                            }
                        }
                    }
                }
            }
        }
        ex.next();
    }
    (nb_lines, nb_lin, nb_circ, nb_walk, nb_rst)
}

#[test]
fn hlr_contap_differential() {
    let g = golden("hlr_contap");
    let cases = &g;

    let ax = Ax3::default();
    let sph = Sphere::new(ax, 8.0).unwrap();
    let cyl = Cylinder::new(ax, 5.0).unwrap();
    let cone = Cone::new(ax, PI / 6.0, 4.0).unwrap();
    let d_iso = Dir::new(1.0, 1.0, 1.0).unwrap();
    let d_obl = Dir::new(1.3, -2.1, 0.7).unwrap();
    let d_side = Dir::new(1.0, 0.0, 0.0).unwrap();
    let eye = Pnt::new(40.0, -30.0, 25.0);

    let s_cyl = MakeOneAxis::cylinder(5.0, 15.0).solid().unwrap().as_shape().clone();
    let s_cone = MakeOneAxis::cone(6.0, 2.0, 12.0).unwrap().solid().unwrap().as_shape().clone();
    let s_sph = MakeOneAxis::sphere(8.0).solid().unwrap().as_shape().clone();
    let s_tor = MakeOneAxis::torus(10.0, 3.0).solid().unwrap().as_shape().clone();

    let mut ag = Agreement::default();
    let mut contour_exact = 0usize;
    let mut contour_total = 0usize;

    for c in cases {
        match c["kind"].as_str().unwrap() {
            "contana" => {
                let name = c["name"].as_str().unwrap();
                let mut ca = ContAna::new();
                match name {
                    "sph_ortho_iso" => ca.perform_sphere_dir(&sph, &d_iso),
                    "sph_persp" => ca.perform_sphere_eye(&sph, &eye),
                    "cyl_ortho_side" => ca.perform_cylinder_dir(&cyl, &d_side),
                    "cyl_ortho_iso" => ca.perform_cylinder_dir(&cyl, &d_iso),
                    "cyl_persp" => ca.perform_cylinder_eye(&cyl, &eye),
                    "cone_ortho_side" => ca.perform_cone_dir(&cone, &d_side),
                    "cone_ortho_obl" => ca.perform_cone_dir(&cone, &d_obl),
                    "cone_persp" => ca.perform_cone_eye(&cone, &eye),
                    other => panic!("unknown contana case {other}"),
                }
                assert_eq!(ca.is_done(), c["done"].as_bool().unwrap(), "done mismatch on {name}");
                let exp_nb = c["nb"].as_u64().unwrap() as usize;
                assert_eq!(ca.nb_contours().unwrap(), exp_nb, "nb mismatch on {name}");
                let exp_ty = c["type"].as_str().unwrap();
                match exp_ty {
                    "Lin" => {
                        assert_eq!(ca.type_contour().unwrap(), CurveType::Line);
                        let lines = c["lines"].as_array().unwrap();
                        for (i, jl) in lines.iter().enumerate() {
                            let l = ca.line(i + 1).unwrap();
                            let eloc = fa::<3>(&jl["loc"]);
                            let edir = fa::<3>(&jl["dir"]);
                            ag.check(|| name.to_string(), l.location().x(), eloc[0]);
                            ag.check(|| name.to_string(), l.location().y(), eloc[1]);
                            ag.check(|| name.to_string(), l.location().z(), eloc[2]);
                            ag.check(|| name.to_string(), l.direction().x(), edir[0]);
                            ag.check(|| name.to_string(), l.direction().y(), edir[1]);
                            ag.check(|| name.to_string(), l.direction().z(), edir[2]);
                        }
                    }
                    "Circle" => {
                        assert_eq!(ca.type_contour().unwrap(), CurveType::Circle);
                        let jc = &c["circ"];
                        let circ = ca.circle().unwrap();
                        let eloc = fa::<3>(&jc["loc"]);
                        let en = fa::<3>(&jc["n"]);
                        ag.check(|| name.to_string(), circ.location().x(), eloc[0]);
                        ag.check(|| name.to_string(), circ.location().y(), eloc[1]);
                        ag.check(|| name.to_string(), circ.location().z(), eloc[2]);
                        ag.check(|| name.to_string(), circ.axis().direction().x(), en[0]);
                        ag.check(|| name.to_string(), circ.axis().direction().y(), en[1]);
                        ag.check(|| name.to_string(), circ.axis().direction().z(), en[2]);
                        ag.check(|| name.to_string(), circ.radius(), f(&jc["r"]));
                    }
                    other => panic!("unexpected type {other}"),
                }
            }
            "contour" => {
                let sname = c["shape"].as_str().unwrap();
                let vname = c["view"].as_str().unwrap();
                let shape = match sname {
                    "cylinder" => &s_cyl,
                    "cone" => &s_cone,
                    "sphere" => &s_sph,
                    "torus" => &s_tor,
                    other => panic!("unknown shape {other}"),
                };
                let (dir, persp, veye) = match vname {
                    "front" => (Dir::new(0.0, -1.0, 0.0).unwrap(), false, Pnt::new(0.0, 0.0, 0.0)),
                    "top" => (Dir::new(0.0, 0.0, 1.0).unwrap(), false, Pnt::new(0.0, 0.0, 0.0)),
                    "iso" => (Dir::new(1.0, 1.0, 1.0).unwrap(), false, Pnt::new(0.0, 0.0, 0.0)),
                    "oblique" => (Dir::new(1.3, -2.1, 0.7).unwrap(), false, Pnt::new(0.0, 0.0, 0.0)),
                    "persp_iso" => (Dir::new(1.0, 1.0, 1.0).unwrap(), true, Pnt::new(60.0, 60.0, 60.0)),
                    other => panic!("unknown view {other}"),
                };
                let (nl, nlin, ncir, nwk, nrs) = run_contour(shape, dir, persp, veye);
                let el = c["nb_lines"].as_u64().unwrap() as usize;
                let elin = c["nb_lin"].as_u64().unwrap() as usize;
                let ecir = c["nb_circ"].as_u64().unwrap() as usize;
                let ewk = c["nb_walk"].as_u64().unwrap() as usize;
                let ers = c["nb_rst"].as_u64().unwrap() as usize;
                contour_total += 1;
                if (nl, nlin, ncir, nwk, nrs) == (el, elin, ecir, ewk, ers) {
                    contour_exact += 1;
                }
                println!(
                    "contour {:8} {:9}: got=({},{},{},{},{}) exp=({},{},{},{},{})",
                    sname, vname, nl, nlin, ncir, nwk, nrs, el, elin, ecir, ewk, ers
                );
            }
            other => panic!("unknown kind {other}"),
        }
    }

    println!("contour exact line-count match: {contour_exact}/{contour_total}");
    assert_eq!(contour_exact, contour_total, "Contap_Contour line counts diverged from OCCT");
    ag.assert_within("hlr_contap/cont_ana", 64);
}
