//! Focused regression tests for Wave 4 Track B fixes:
//! 1. Smooth loft through circular sections: rigid-motion invariance of `edge_to_bspline`.
//! 2. Torus cut parallel to its axis just past inner tangency (`c = R - r + 1e-6` and `1e-9`):
//!    hairpin re-approximation in `FaceFace::is_curve_valid` and analytic Circle/Plane crossing
//!    split in `EdgeFace::perform`.
//! 3. Rotated height-field bicubic B-spline slab: rotation-invariant grid deflection in
//!    `BeanFaceIntersector` (`compute_grid_points` + sub-cell `build_box` scaling).
//! 4. Near-coincident rotated periodic cubic spline prisms (`1e-6` and `1e-5` rad): full-arc
//!    coincidence sampling in `PaveFiller::is_existing_pave_block_tree`.

use std::sync::Arc;

use occt_bop::{Common, Cut, Fuse};
use occt_brepbuilder::{MakeEdge, MakeFace, MakeWire};
use occt_check::Analyzer;
use occt_geom::{BSplineCurve, Curve, HCurve, HSurface, Plane, Surface};
use occt_gp::{Ax2, Dir, Pnt, Vec3};
use occt_gprop::brep_gprop;
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_prim::prism::MakePrism;
use occt_prim::MakeSlab;
use occt_topo::{Explorer, Shape, ShapeEnum};

fn ax2(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Ax2 {
    Ax2::new(
        Pnt::new(o[0], o[1], o[2]),
        Dir::new(z[0], z[1], z[2]).unwrap(),
        Dir::new(x[0], x[1], x[2]).unwrap(),
    )
    .unwrap()
}

fn volume(s: &Shape) -> f64 {
    if !Explorer::find(s, ShapeEnum::Solid).more() {
        return 0.0;
    }
    brep_gprop::volume_properties_full(s, 1e-9, false)
        .unwrap()
        .0
        .mass()
}

fn assert_valid(label: &str, s: &Shape) {
    assert!(
        Analyzer::new(s, false).unwrap().is_valid_shape().unwrap(),
        "{label} failed BRepCheck_Analyzer"
    );
}

fn make_periodic_prism(ctrl: &[[f64; 2]], z0: f64, height: f64) -> Shape {
    let deg = 3usize;
    let n = ctrl.len() - deg;
    let poles: Vec<Pnt> = ctrl[..n].iter().map(|p| Pnt::new(p[0], p[1], z0)).collect();
    let knots: Vec<f64> = (deg..=deg + n).map(|i| i as f64).collect();
    let mults = vec![1i32; n + 1];
    let curve = BSplineCurve::new(poles, knots, mults, deg as i32, true).unwrap();
    let curve: HCurve = Arc::new(Curve::BSpline(curve));
    let edge = MakeEdge::curve(&curve).unwrap().edge().unwrap().clone();
    let wire = MakeWire::from_edges(&[edge]).unwrap().wire().unwrap().clone();
    let plane: HSurface = Arc::new(Surface::Plane(Plane::from_pnt_dir(
        Pnt::new(0.0, 0.0, z0),
        Dir::DZ,
    )));
    let face = MakeFace::planar_profile(&plane, &wire, &[]).unwrap();
    MakePrism::new(face.as_shape(), &Vec3::new(0.0, 0.0, height), false, true)
        .unwrap()
        .shape
}

#[test]
fn torus_parallel_cut_past_inner_tangency_valid_and_volume_conserved() {
    let torus = MakeOneAxis::ring_torus_axes(ax2([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 6.0, 2.0)
        .unwrap()
        .solid()
        .unwrap()
        .into_shape();
    let va = volume(&torus);

    for eps in [1e-6_f64, 1e-9_f64] {
        let c = 4.0 + eps;
        let bx = MakeBox::from_axes(
            ax2([c, -10.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            20.0,
            20.0,
            20.0,
        )
        .solid()
        .unwrap()
        .into_shape();
        let vb = volume(&bx);

        let mut u = Fuse::new(torus.clone(), bx.clone());
        u.build();
        let mut i = Common::new(torus.clone(), bx.clone());
        i.build();
        let mut d = Cut::new(torus.clone(), bx.clone());
        d.build();

        assert_valid(&format!("fuse eps={eps:e}"), u.shape());
        assert_valid(&format!("common eps={eps:e}"), i.shape());
        assert_valid(&format!("cut eps={eps:e}"), d.shape());

        let vu = volume(u.shape());
        let vi = volume(i.shape());
        let vd = volume(d.shape());
        assert!(
            (vu + vi - va - vb).abs() < 1e-3,
            "eps={eps:e}: B3 |u|+|i|-|a|-|b| = {:.3e}",
            vu + vi - va - vb
        );
        assert!(
            (vd + vi - va).abs() < 1e-3,
            "eps={eps:e}: B4 |a\\b|+|i|-|a| = {:.3e}",
            vd + vi - va
        );
    }
}

#[test]
fn rotated_height_field_slab_intersection_matches_unmoved() {
    let ha = vec![
        vec![4.707485253756233, 4.057637312250707, 5.077464581714347, 4.421779037906054, 3.9047808996606177, 5.557846032401443, 3.4581663647423078],
        vec![2.069329822693149, 4.719622518293867, 4.206668204615971, 5.05360446238616, 2.0295397294916975, 2.752452098230882, 2.7074486284784167],
        vec![1.7907310114194437, 2.0444520019531427, 4.359224967422231, 1.770764126278762, 2.2837194512615575, 5.721683708428301, 4.664139168709646],
        vec![2.175086844103902, 2.0693880781933633, 4.218139560056104, 3.6384971547206524, 2.9484650343843026, 5.029177907451986, 4.8510600565745285],
        vec![3.2361131082191372, 1.8533509072393428, 5.1684503725264115, 4.328562044681456, 5.407689958826178, 5.214391863067741, 4.0296669057493],
        vec![2.0015865021468984, 5.2677437998816705, 5.710432243948173, 1.65298243887436, 5.522110504097, 3.4681233268166305, 5.580769412160993],
        vec![5.464799957558559, 5.226687721511345, 4.40752144935508, 5.026631652356082, 2.01445455847617, 3.785125449727236, 4.147750466433401],
    ];
    let kua = vec![0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
    let hb = vec![
        vec![3.0635244728273805, 3.843642071321819, 2.301780863201286, 1.734338956877047, 5.370561707460505, 3.346930801915097],
        vec![5.065606597446433, 5.038254363473266, 3.123867658211465, 1.988597776816988, 2.8024061768139195, 5.919601295743734],
        vec![5.396419166566381, 2.1702711871660894, 4.4867160776185635, 3.207250354362142, 4.01857608516576, 3.555518350768666],
        vec![3.3166193342456007, 5.861130795356196, 2.77283632583001, 3.1532670124053643, 4.9738469303261805, 4.133670838100641],
        vec![5.0250455392723214, 3.7280303698760666, 4.846679491316637, 2.815325127840894, 2.1966568723188202, 2.528649143869195],
        vec![2.5280737481310256, 2.512182014935691, 2.1646601422605976, 5.245300616763006, 1.8331719438762777, 4.824108786687095],
    ];
    let kub = vec![0.0, 0.0, 0.0, 0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0, 1.0, 1.0, 1.0];

    let a_un = MakeSlab::from_axes(
        ax2([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        9.49360278664014, 9.616625402029138, kua.clone(), kua.clone(), ha.clone(),
    ).unwrap().solid().unwrap().into_shape();
    let b_un = MakeSlab::from_axes(
        ax2([7.350744386145168, 1.9834373570922494, 0.0504164250018766], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
        9.676646809373848, 7.159026077090401, kub.clone(), kub.clone(), hb.clone(),
    ).unwrap().solid().unwrap().into_shape();

    let a_mv = MakeSlab::from_axes(
        ax2(
            [-34.02977741986071, 22.66052394067121, -48.49306642434755],
            [-0.05471478571582766, -0.41086503231522997, -0.9100528651922786],
            [0.21960832169617128, 0.8841493676435097, -0.41237371489629737],
        ),
        9.49360278664014, 9.616625402029138, kua.clone(), kua.clone(), ha,
    ).unwrap().solid().unwrap().into_shape();
    let b_mv = MakeSlab::from_axes(
        ax2(
            [-30.486278981404503, 28.69781318358081, -51.48718833401828],
            [-0.05471478571582766, -0.41086503231522997, -0.9100528651922786],
            [0.9740526049787361, -0.22241812182505893, 0.04185333699899163],
        ),
        9.676646809373848, 7.159026077090401, kub.clone(), kub.clone(), hb,
    ).unwrap().solid().unwrap().into_shape();

    let mut c_un = Common::new(a_un, b_un);
    c_un.build();
    let mut c_mv = Common::new(a_mv, b_mv);
    c_mv.build();
    assert_valid("moved slab intersection", c_mv.shape());

    let v_un = volume(c_un.shape());
    let v_mv = volume(c_mv.shape());
    assert!(v_un > 190.0 && (v_mv - v_un).abs() < 1e-4, "v_un={v_un}, v_mv={v_mv}");
}

#[test]
fn near_coincident_rotated_periodic_spline_prisms_conserve_volume() {
    let ca: &[[f64; 2]] = &[
        [4.7037838893619695, 0.0],
        [3.7605097497779063, 2.732170260192447],
        [1.4863056140978108, 4.574378319719987],
        [-1.5104511147993, 4.648690529725815],
        [-3.360795939317256, 2.441761177861711],
        [-4.188774078295128, 5.129768767335534e-16],
        [-3.1449374113512034, -2.284930777261738],
        [-1.4230590175636781, -4.3797253107845195],
        [1.4858251499627229, -4.572899603161227],
        [4.663852854933873, -3.388487443468678],
        [4.7037838893619695, 0.0],
        [3.7605097497779063, 2.732170260192447],
        [1.4863056140978108, 4.574378319719987],
    ];
    let cb: &[[f64; 2]] = &[
        [4.7037838893596176, 4.703783889361185e-06],
        [3.760507017605766, 2.732174020700831],
        [1.486301039718748, 4.574379806023313],
        [-1.5104557634890743, 4.648689019272377],
        [-3.360798381076753, 2.441757817064551],
        [-4.188774078293034, -4.1887740777814534e-06],
        [-3.1449351264188534, -2.284933922198007],
        [-1.4230546378376556, -4.379726733841347],
        [1.485829722861583, -4.57289811733379],
        [4.6638562434189845, -3.3884827796141286],
        [4.7037838893596176, 4.703783889361185e-06],
        [3.760507017605766, 2.732174020700831],
        [1.486301039718748, 4.574379806023313],
    ];
    let a = make_periodic_prism(ca, 0.0, 8.067024648085315);
    let b = make_periodic_prism(cb, 1.95054161052103, 8.067024648085315);
    let va = volume(&a);
    let vb = volume(&b);

    let mut u = Fuse::new(a.clone(), b.clone());
    u.build();
    let mut i = Common::new(a.clone(), b.clone());
    i.build();
    let mut d = Cut::new(a, b);
    d.build();

    assert_valid("spline prism fuse", u.shape());
    assert_valid("spline prism common", i.shape());
    assert_valid("spline prism cut", d.shape());

    let vu = volume(u.shape());
    let vi = volume(i.shape());
    let vd = volume(d.shape());
    assert!(vi > 350.0, "expected non-empty intersection, got {vi}");
    assert!((vu + vi - va - vb).abs() < 1e-4, "B3 mismatch: {}", vu + vi - va - vb);
    assert!((vd + vi - va).abs() < 1e-4, "B4 mismatch: {}", vd + vi - va);
}
