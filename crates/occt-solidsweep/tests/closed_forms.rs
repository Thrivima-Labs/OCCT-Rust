//! Swept solids with closed forms.

use occt_gp::{Ax1, Ax2, Dir, Pnt, Vec3};
use occt_gprop::{surface_properties_eps, volume_properties_eps};
use occt_prim::api::{MakeBox, MakeOneAxis};
use occt_solidsweep::{sweep_cut, sweep_solid, Motion};
use occt_topo::Shape;
use std::f64::consts::PI;

// Adaptive integration: the fixed-order rule loses ~1e-3 on faces bounded by intersection
// B-splines, far above what these tests measure.
fn vol(s: &Shape) -> f64 {
    volume_properties_eps(s, 1e-10, false, false)
        .unwrap()
        .0
        .mass()
}
fn area(s: &Shape) -> f64 {
    surface_properties_eps(s, 1e-10, false).unwrap().0.mass()
}
fn closed(s: &Shape) -> bool {
    let mut ex = occt_topo::top_exp::Explorer::find(s, occt_topo::ShapeEnum::Shell);
    let mut n = 0;
    while ex.more() {
        if !occt_topo::brep::tool::is_closed(ex.current()) {
            return false;
        }
        n += 1;
        ex.next();
    }
    n > 0
}
fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

#[test]
fn ball_turned_whole_is_a_torus() {
    let (big, r) = (5.0, 1.5);
    let ball = MakeOneAxis::sphere_center(Pnt::new(big, 0.0, 0.7), r)
        .solid()
        .unwrap()
        .into_shape();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let t = std::time::Instant::now();
    let s = sweep_solid(&ball, &Motion::turn(axis), 0.0, 2.0 * PI).unwrap();
    eprintln!("torus sweep {:?}", t.elapsed());
    let v = vol(&s);
    let a = area(&s);
    let ve = 2.0 * PI * PI * big * r * r;
    let ae = 4.0 * PI * PI * big * r;
    eprintln!(
        "torus: volume {v} vs {ve} ({:.2e}); area {a} vs {ae} ({:.2e})",
        rel(v, ve),
        rel(a, ae)
    );
    assert!(rel(v, ve) < 1e-8 && rel(a, ae) < 1e-8);
    assert!(closed(&s));
}

#[test]
fn drum_turned_whole_about_a_parallel_axis_is_a_ring() {
    let (big, rho, h) = (4.0, 1.0, 2.0);
    let drum =
        MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(0.0, big, -1.0), Dir::DZ), rho, h)
            .solid()
            .unwrap()
            .into_shape();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let s = sweep_solid(&drum, &Motion::turn(axis), -1.0, -1.0 + 2.0 * PI).unwrap();
    let ve = PI * ((big + rho).powi(2) - (big - rho).powi(2)) * h;
    let v = vol(&s);
    eprintln!("ring: volume {v} vs {ve} ({:.2e})", rel(v, ve));
    assert!(rel(v, ve) < 1e-8);
}

#[test]
fn ball_pushed_aslant_through_a_plate_bores_an_oblique_cylinder() {
    let r = 1.2;
    let plate = MakeBox::from_corners(&Pnt::new(-10.0, -10.0, 0.0), &Pnt::new(10.0, 10.0, 3.0))
        .solid()
        .unwrap()
        .into_shape();
    let ball = MakeOneAxis::sphere_center(Pnt::new(-1.0, -0.5, -3.0), r)
        .solid()
        .unwrap()
        .into_shape();
    let d = Vec3::new(2.0, 1.0, 9.0);
    let cut = sweep_cut(&plate, &ball, &Motion::slide(d), 0.0, 1.0).unwrap();
    let cosg = 9.0 / (4.0f64 + 1.0 + 81.0).sqrt();
    let ve = 20.0 * 20.0 * 3.0 - PI * r * r * 3.0 / cosg;
    let v = vol(&cut);
    eprintln!("plate: volume {v} vs {ve} ({:.2e})", rel(v, ve));
    assert!(rel(v, ve) < 1e-9);
    assert!(closed(&cut));
}

#[test]
fn ball_screwed_through_a_rod_cuts_a_uniform_helical_groove() {
    for height in [0.5, 5.0] {
        screw_groove(height);
    }
}

/// `max` over the circle where the cylinder of radius `r` meets the ball (centre `(c, 0, 0)`,
/// radius `rho`) of `±z − kθ`: the extent along the orbit coordinate `w = z − kθ` of the
/// screw's shadow at radius `r`, found independently of the crate (golden section on a dense
/// bracket).
fn ball_shadow_w(r: f64, c: f64, rho: f64, k: f64, sign: f64) -> f64 {
    // z² = ρ² − r² − c² + 2rc cos θ ≥ 0
    let cmax = ((r * r + c * c - rho * rho) / (2.0 * r * c))
        .clamp(-1.0, 1.0)
        .acos();
    let f = |th: f64| {
        let z2 = (rho * rho - r * r - c * c + 2.0 * r * c * th.cos()).max(0.0);
        sign * z2.sqrt() - k * th
    };
    let g = |th: f64| sign * f(th);
    let n = 2000;
    let mut best = (f64::NEG_INFINITY, 0.0);
    for i in 0..=n {
        let th = -cmax + 2.0 * cmax * i as f64 / n as f64;
        if g(th) > best.0 {
            best = (g(th), th);
        }
    }
    let h = 2.0 * cmax / n as f64;
    let (mut lo, mut hi) = ((best.1 - h).max(-cmax), (best.1 + h).min(cmax));
    let gr = (5f64.sqrt() - 1.0) / 2.0;
    for _ in 0..200 {
        let m1 = hi - gr * (hi - lo);
        let m2 = lo + gr * (hi - lo);
        if g(m1) < g(m2) {
            lo = m1;
        } else {
            hi = m2;
        }
    }
    f(0.5 * (lo + hi))
}

/// `∫ r dA` over the screw's shadow of the ball: Gauss–Legendre in `φ` with `r = c + ρ sin φ`,
/// which smooths the square-root ends.
fn ball_shadow_moment(c: f64, rho: f64, k: f64) -> f64 {
    let n = 400;
    let mut m = 0.0;
    // composite midpoint-Simpson on φ ∈ (−π/2, π/2)
    for i in 0..n {
        for (x, wt) in [
            (-0.774_596_669_241_483_4, 5.0 / 9.0),
            (0.0, 8.0 / 9.0),
            (0.774_596_669_241_483_4, 5.0 / 9.0),
        ] {
            let a = -PI / 2.0 + PI * i as f64 / n as f64;
            let b = a + PI / n as f64;
            let phi = 0.5 * (a + b) + 0.5 * (b - a) * x;
            let r = c + rho * phi.sin();
            let ext = ball_shadow_w(r, c, rho, k, 1.0) - ball_shadow_w(r, c, rho, k, -1.0);
            m += wt * 0.5 * (b - a) * r * ext * rho * phi.cos();
        }
    }
    m
}

fn screw_groove(height: f64) {
    // A screw-invariant groove loses the same area in every plane across the axis:
    // removed = H · (2π / lead) · ∫ r dA over the shadow in (r, w = z − kθ).
    let (big, rho, lead) = (4.0, 0.8, 3.0);
    let rod = MakeOneAxis::cylinder(big + rho + 0.5, height)
        .solid()
        .unwrap()
        .into_shape();
    let ball = MakeOneAxis::sphere_center(Pnt::new(big, 0.0, 0.0), rho)
        .solid()
        .unwrap()
        .into_shape();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let t0 = -2.0 * PI * (rho + 0.3) / lead;
    let t1 = 2.0 * PI * (height + rho + 0.3) / lead;
    let t = std::time::Instant::now();
    let cut = sweep_cut(&rod, &ball, &Motion::screw(axis, lead), t0, t1).unwrap();
    eprintln!("screw cut (H {height}) {:?}", t.elapsed());
    let removed = PI * (big + rho + 0.5).powi(2) * height - vol(&cut);
    let expect = height * 2.0 * PI / lead * ball_shadow_moment(big, rho, lead / (2.0 * PI));
    eprintln!(
        "groove: removed {removed} vs {expect} ({:.2e})",
        rel(removed, expect)
    );
    assert!(rel(removed, expect) < 1e-8);
    assert!(closed(&cut));
}

#[test]
fn ball_slid_is_a_capsule() {
    let (r, d) = (1.5, Vec3::new(4.0, 3.0, 12.0));
    let ball = MakeOneAxis::sphere_center(Pnt::new(1.0, -2.0, 0.5), r)
        .solid()
        .unwrap()
        .into_shape();
    let t = std::time::Instant::now();
    let s = sweep_solid(&ball, &Motion::slide(d), 0.0, 1.0).unwrap();
    eprintln!("capsule sweep {:?}", t.elapsed());
    let l = d.magnitude();
    let (v, ve) = (vol(&s), 4.0 / 3.0 * PI * r.powi(3) + PI * r * r * l);
    let (a, ae) = (area(&s), 4.0 * PI * r * r + 2.0 * PI * r * l);
    eprintln!(
        "capsule: volume {v} vs {ve} ({:.2e}); area {a} vs {ae} ({:.2e})",
        rel(v, ve),
        rel(a, ae)
    );
    assert!(rel(v, ve) < 1e-7 && rel(a, ae) < 1e-7);
    assert!(closed(&s));
}

#[test]
fn ball_turned_partway_is_a_torus_piece_with_round_ends() {
    let (big, r, turn) = (5.0, 1.0, 2.0);
    let ball = MakeOneAxis::sphere_center(Pnt::new(big, 0.0, 0.0), r)
        .solid()
        .unwrap()
        .into_shape();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let s = sweep_solid(&ball, &Motion::turn(axis), 0.0, turn).unwrap();
    let (v, ve) = (
        vol(&s),
        4.0 / 3.0 * PI * r.powi(3) + turn * PI * r * r * big,
    );
    eprintln!("turned ball: volume {v} vs {ve} ({:.2e})", rel(v, ve));
    assert!(rel(v, ve) < 1e-7);
    assert!(closed(&s));
}

#[test]
fn ball_screwed_partway_is_a_spring_coil() {
    // Pappus for a helical tube: the volume is the disc's area times the length of the helix
    // its centre runs along, plus the two half balls at the ends.
    let (big, r, lead, turn) = (2.0, 0.4, 1.5, 3.0 * 2.0 * PI);
    let ball = MakeOneAxis::sphere_center(Pnt::new(big, 0.0, 0.0), r)
        .solid()
        .unwrap()
        .into_shape();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let s = sweep_solid(&ball, &Motion::screw(axis, lead), 0.0, turn).unwrap();
    let k = lead / (2.0 * PI);
    let path = turn * (big * big + k * k).sqrt();
    let (v, ve) = (vol(&s), 4.0 / 3.0 * PI * r.powi(3) + PI * r * r * path);
    eprintln!("coil: volume {v} vs {ve} ({:.2e})", rel(v, ve));
    assert!(rel(v, ve) < 1e-7);
    assert!(closed(&s));
}

#[test]
fn rounded_block_slid_aslant_obeys_steiner() {
    // Everything within r of the box B slid along d is the zonotope Z = B ⊕ [0, d] grown by r:
    // V = V(Z) + S(Z) r + π (a + b + c + |d|) r² + 4πr³/3 (Steiner's formula).
    use occt_offset::{JoinType, MakeOffsetShape, OffsetMode};
    let (a, b, c, r) = (8.0, 4.0, 2.0, 1.0);
    let d = [8.0f64, 5.0, 3.0];
    let core = MakeBox::from_corners(&Pnt::new(1.0, 1.0, 1.0), &Pnt::new(9.0, 5.0, 3.0))
        .solid()
        .unwrap()
        .into_shape();
    let mut grown = MakeOffsetShape::new();
    grown.perform_by_join(
        &core,
        r,
        1e-7,
        OffsetMode::Skin,
        false,
        false,
        JoinType::Arc,
        false,
    );
    assert!(grown.is_done());
    let block = grown.shape().clone();
    let t = std::time::Instant::now();
    let s = sweep_solid(
        &block,
        &Motion::slide(Vec3::new(d[0], d[1], d[2])),
        0.0,
        1.0,
    )
    .unwrap();
    eprintln!("rounded block sweep {:?}", t.elapsed());
    let dl = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    let vz = a * b * c + d[0].abs() * b * c + d[1].abs() * c * a + d[2].abs() * a * b;
    let cr = |u: [f64; 3]| {
        let w = [
            u[1] * d[2] - u[2] * d[1],
            u[2] * d[0] - u[0] * d[2],
            u[0] * d[1] - u[1] * d[0],
        ];
        (w[0] * w[0] + w[1] * w[1] + w[2] * w[2]).sqrt()
    };
    let sz = 2.0 * (a * b + b * c + c * a)
        + 2.0 * (a * cr([1.0, 0.0, 0.0]) + b * cr([0.0, 1.0, 0.0]) + c * cr([0.0, 0.0, 1.0]));
    let ve = vz + sz * r + PI * (a + b + c + dl) * r * r + 4.0 / 3.0 * PI * r.powi(3);
    let ae = sz + 2.0 * PI * (a + b + c + dl) * r + 4.0 * PI * r * r;
    let (v, ar) = (vol(&s), area(&s));
    eprintln!(
        "rounded block: volume {v} vs {ve} ({:.2e}); area {ar} vs {ae} ({:.2e})",
        rel(v, ve),
        rel(ar, ae)
    );
    assert!((ve - 694.654_452_730_443_5).abs() < 1e-9 && (ae - 474.11451085738198).abs() < 1e-9);
    assert!(rel(v, ve) < 1e-7 && rel(ar, ae) < 1e-7);
    assert!(closed(&s));
}

fn plate_volume_cut_by_slide(tool: &Shape, plate: (f64, f64, f64), slide: f64) -> f64 {
    let (a, b, h) = plate;
    let p = MakeBox::from_corners(&Pnt::new(-a, -b, 0.0), &Pnt::new(a, b, h))
        .solid()
        .unwrap()
        .into_shape();
    let cut = sweep_cut(
        &p,
        tool,
        &Motion::slide(Vec3::new(0.0, 0.0, slide)),
        0.0,
        1.0,
    )
    .unwrap();
    assert!(closed(&cut));
    4.0 * a * b * h - vol(&cut)
}

#[test]
fn torus_slid_square_to_its_axis_cuts_its_whole_outline() {
    // Seen along the slide, a ring on an axis square to it covers |y| <= r, |x| <= R + sqrt(r² - y²)
    // (its hole is hidden behind the ring), of area 4Rr + πr². The contact set is the two
    // meridians in the plane of view and the two circles at y = ±r, crossing at four saddles of
    // the contact function, and the circles' shadows are the outline's straight sides, each
    // covered twice.
    let (big, r, h) = (4.0, 1.5, 2.0);
    let ring =
        MakeOneAxis::torus_axes(Ax2::from_pnt_dir(Pnt::new(0.3, 0.2, -6.0), Dir::DY), big, r)
            .solid()
            .unwrap()
            .into_shape();
    let removed = plate_volume_cut_by_slide(&ring, (8.0, 3.0, h), 20.0);
    let ve = (4.0 * big * r + PI * r * r) * h;
    eprintln!(
        "ring outline: removed {removed} vs {ve} ({:.2e})",
        rel(removed, ve)
    );
    assert!(rel(removed, ve) < 1e-9);
}

#[test]
fn capsule_slid_across_with_seams_on_its_outline_cuts_a_stadium() {
    // The cylinder's seam and the end balls' seam meridians are put on the outline seen along the
    // slide, so that the outline runs along smooth edges where the motion slides the surface
    // within itself.
    let (rho, len, h) = (1.25, 5.0, 2.0);
    let ax = |x: f64| Ax2::new(Pnt::new(x, 0.1, -3.0), Dir::DX, Dir::DY).unwrap();
    let drum = MakeOneAxis::cylinder_axes(ax(-len / 2.0), rho, len)
        .solid()
        .unwrap()
        .into_shape();
    let b0 = MakeOneAxis::sphere_axes(ax(-len / 2.0), rho)
        .solid()
        .unwrap()
        .into_shape();
    let b1 = MakeOneAxis::sphere_axes(ax(len / 2.0), rho)
        .solid()
        .unwrap()
        .into_shape();
    let mut fuse = occt_bop::Fuse::new_multi(vec![drum], vec![b0, b1]);
    fuse.build();
    assert!(fuse.is_done());
    let capsule = fuse.shape().clone();
    let removed = plate_volume_cut_by_slide(&capsule, (6.0, 3.0, h), 10.0);
    let ve = (2.0 * rho * len + PI * rho * rho) * h;
    eprintln!(
        "stadium: removed {removed} vs {ve} ({:.2e})",
        rel(removed, ve)
    );
    assert!(rel(removed, ve) < 1e-9);
}

#[test]
fn disc_almost_edge_on_bores_its_exact_outline() {
    // A drum whose axis is a hair off square to the slide: its ends are seen as ellipses of
    // half-width ρ·cos(lean) ≈ 1.7e-7 ρ, which are taken exactly from the end circles.
    let (rho, len, h) = (1.5, 4.0, 2.0);
    let lean = (89.999_99_f64).to_radians();
    let axis = Dir::new(lean.sin(), 0.0, lean.cos()).unwrap();
    let drum =
        MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(-2.0, 0.0, -4.0), axis), rho, len)
            .solid()
            .unwrap()
            .into_shape();
    let removed = plate_volume_cut_by_slide(&drum, (6.0, 3.0, h), 10.0);
    // outline: a rectangle of len·sin(lean) by 2ρ, with half-ellipse caps of semi-axes
    // ρ·|cos(lean)| and ρ
    let ve = (2.0 * rho * len * lean.sin() + PI * rho * rho * lean.cos().abs()) * h;
    eprintln!(
        "edge-on drum: removed {removed} vs {ve} ({:.2e})",
        rel(removed, ve)
    );
    assert!(rel(removed, ve) < 1e-9);
}

/// A ball centred on a screw's axis: the axis runs through the tool, so the screw is swept in
/// global helical coordinates (where it is a slide, and the axis an ordinary orbit `q = 0` whose
/// parameter range is the ball's height over the rise per radian). The ball turns about its own
/// centre's line and rises, so the sweep is a capsule along the axis.
#[test]
fn ball_on_the_screw_axis_is_a_capsule() {
    let (r, lead, turns) = (1.5, 2.0, 1.25);
    let ball = MakeOneAxis::sphere_center(Pnt::new(0.3, -0.2, 0.5), r)
        .solid()
        .unwrap()
        .into_shape();
    let axis = Ax1::new(Pnt::new(0.3, -0.2, -4.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let t = std::time::Instant::now();
    let s = sweep_solid(&ball, &Motion::screw(axis, lead), 0.0, 2.0 * PI * turns).unwrap();
    eprintln!("axis ball {:?}", t.elapsed());
    let h = lead * turns;
    let (v, a) = (vol(&s), area(&s));
    let ve = 4.0 / 3.0 * PI * r.powi(3) + PI * r * r * h;
    let ae = 4.0 * PI * r * r + 2.0 * PI * r * h;
    eprintln!(
        "axis ball: volume {v} vs {ve} ({:.2e}); area {a} vs {ae} ({:.2e})",
        rel(v, ve),
        rel(a, ae)
    );
    // the characteristic curve is fitted to 1e-7 of the ball's size
    assert!(rel(v, ve) < 2e-7 && rel(a, ae) < 2e-7);
    assert!(closed(&s));
}

/// A ring slid in its own plane by at least its diameter: lines along the slide through the hole
/// meet the tube twice (the layered route), and the slide fills the hole. The sweep is the
/// stadium the spine circle sweeps, thickened by the tube's radius.
#[test]
fn torus_slid_in_its_plane_past_its_hole_is_a_thick_stadium() {
    thick_stadium(10.0, 3.0, 24.0, 1e-7);
}

/// A thin tube (minor radius 0.5 of 10): the contact curves meet at saddles a grid cell from the
/// face's boundary, where a curve ending at a saddle was once clipped onto the boundary root
/// across the thin face (regression: the fit of that curve never converged).
#[test]
fn thin_torus_slid_past_its_hole() {
    thick_stadium(10.0, 0.5, 24.0, 2e-7);
}

/// A fat tube (minor radius 9.5 of 10, the hole 1 across): the layered walls' span changes fast
/// where the two sheets meet, and the wall's pcurve is refined until it is on its trimming curve
/// (regression: it was refused 8.2e-5 off).
#[test]
fn fat_torus_slid_past_its_hole() {
    thick_stadium(10.0, 9.5, 24.0, 2e-7);
}

fn thick_stadium(big: f64, r: f64, l: f64, tol: f64) {
    let ring = MakeOneAxis::torus_axes(Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ), big, r)
        .solid()
        .unwrap()
        .into_shape();
    let t = std::time::Instant::now();
    let s = sweep_solid(&ring, &Motion::slide(Vec3::new(l, 0.0, 0.0)), 0.0, 1.0).unwrap();
    eprintln!("thick stadium {:?}", t.elapsed());
    let (v, a) = (vol(&s), area(&s));
    let ve = 2.0 * PI * r * big * big
        + PI * PI * big * r * r
        + 4.0 * PI * r.powi(3) / 3.0
        + 4.0 * l * big * r
        + PI * l * r * r;
    let ae = 2.0 * (PI * big * big + 2.0 * l * big)
        + 2.0 * PI * r * (PI * big + 2.0 * r)
        + 2.0 * PI * l * r;
    eprintln!(
        "thick stadium R {big} r {r}: volume {v} vs {ve} ({:.2e}); area {a} vs {ae} ({:.2e})",
        rel(v, ve),
        rel(a, ae)
    );
    assert!(rel(v, ve) < tol && rel(a, ae) < tol);
    assert!(closed(&s));
}

/// A tube slid across its axis by more than its bore: every path through the bore meets the
/// tube twice, and the gap closes, so the bore fills: a stadium prism of the outer radius. The
/// tube's flat ends slide within themselves.
#[test]
fn tube_slid_across_past_its_bore_is_a_stadium_prism() {
    let (ro, ri, h, l) = (3.0, 1.75, 2.0, 5.0);
    let ax = Ax2::from_pnt_dir(Pnt::new(0.4, -0.3, -1.0), Dir::DZ);
    let outer = MakeOneAxis::cylinder_axes(ax, ro, h)
        .solid()
        .unwrap()
        .into_shape();
    let inner = MakeOneAxis::cylinder_axes(ax, ri, h)
        .solid()
        .unwrap()
        .into_shape();
    let mut cut = occt_bop::Cut::new(outer, inner);
    cut.build();
    let tube = cut.shape().clone();
    let t = std::time::Instant::now();
    let s = sweep_solid(
        &tube,
        &Motion::slide(Vec3::new(0.6 * l, 0.8 * l, 0.0)),
        0.0,
        1.0,
    )
    .unwrap();
    eprintln!("stadium prism {:?}", t.elapsed());
    let (v, a) = (vol(&s), area(&s));
    let ve = h * (PI * ro * ro + 2.0 * ro * l);
    let ae = 2.0 * (PI * ro * ro + 2.0 * ro * l) + h * (2.0 * PI * ro + 2.0 * l);
    eprintln!(
        "stadium prism: volume {v} vs {ve} ({:.2e}); area {a} vs {ae} ({:.2e})",
        rel(v, ve),
        rel(a, ae)
    );
    assert!(rel(v, ve) < 1e-7 && rel(a, ae) < 1e-7);
    assert!(closed(&s));
}

/// A ring pushed into a block at so steep a lean that its inner outline cusps (geomsolver #721,
/// box X8): paths through the hole meet the tube twice, and some of them part-way. The swept
/// solid is centrally symmetric about the block's top face, so it has twice the volume it cuts
/// away; and the cut agrees with two independent kernels (2e-9 apart). The ring's outline and its
/// seam touch tangentially in the shadow: those must not leave sliver walls the Boolean misjudges.
#[test]
fn ring_pushed_in_past_its_fold() {
    let lean = 65f64.to_radians();
    let ring = MakeOneAxis::torus_axes(
        Ax2::from_pnt_dir(
            Pnt::new(0.0, 0.0, 4.0),
            Dir::new(lean.sin(), 0.0, lean.cos()).unwrap(),
        ),
        3.0,
        1.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let block = MakeBox::from_corners(&Pnt::new(-8.0, -8.0, -8.0), &Pnt::new(8.0, 8.0, 0.0))
        .solid()
        .unwrap()
        .into_shape();
    let m = Motion::slide(Vec3::new(0.0, 0.0, -8.0));
    let t = std::time::Instant::now();
    let c = sweep_cut(&block, &ring, &m, 0.0, 1.0).unwrap();
    eprintln!("ring cut {:?}", t.elapsed());
    let s = sweep_solid(&ring, &m, 0.0, 1.0).unwrap();
    let (vc, vs) = (vol(&c), vol(&s));
    let reference = 1907.002117765;
    eprintln!(
        "ring: cut {vc} vs {reference} ({:.2e}); swept {vs} vs twice the cut-away {} ({:.2e})",
        rel(vc, reference),
        2.0 * (2048.0 - vc),
        rel(vs, 2.0 * (2048.0 - vc))
    );
    assert!(rel(vc, reference) < 1e-7);
    assert!(rel(vs, 2.0 * (2048.0 - vc)) < 1e-6);
    assert!(closed(&s));
}

/// A ball screwed two turns round an axis through it (a helix tighter than the ball): every path
/// is a helix meeting the ball in several intervals that the screw merges, swept layered in
/// global helical coordinates. Against the reference both other kernels agree on.
///
/// Upright, the ball's outline passes exactly through the seam's ends, where outline and seam
/// touch tangentially in the shadow (numerical crossings scatter along the touch); tilted, the
/// outline crosses itself, so a wall runs over a loop whose two ends are one point.
#[test]
fn ball_screwed_round_a_tight_helix() {
    let reference = 253.449373663;
    let cases = [
        ((1.0, 0.0, 0.0), (0.0, 0.0, 1.0)),
        (
            (2.0 / 3.0, -2.0 / 3.0, 1.0 / 3.0),
            (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0),
        ),
    ];
    for (u, w) in cases {
        let ball = MakeOneAxis::sphere_center(Pnt::new(1.5 * u.0, 1.5 * u.1, 1.5 * u.2), 2.0)
            .solid()
            .unwrap()
            .into_shape();
        let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(w.0, w.1, w.2).unwrap());
        let t = std::time::Instant::now();
        let s = sweep_solid(&ball, &Motion::screw(axis, 3.0), 0.0, 4.0 * PI).unwrap();
        let v = vol(&s);
        eprintln!(
            "tight helix {w:?}: {:?}, volume {v} vs {reference} ({:.2e})",
            t.elapsed(),
            rel(v, reference)
        );
        assert!(rel(v, reference) < 1e-7);
        assert!(closed(&s));
    }
}

/// A ball on a leaning stem swung partway through a ring sector: paths beside the stem's outline
/// meet it twice within a hair, next to the ball, and that pair decides where the ball's leading
/// sheet stops being the sweep's boundary. Against the reference both other kernels agree on.
#[test]
fn ball_on_a_leaning_stem_swung_partway() {
    let lean = 20f64.to_radians();
    let center = Pnt::new(10.0, 0.0, 0.0);
    let ball = MakeOneAxis::sphere_center(center, 0.8)
        .solid()
        .unwrap()
        .into_shape();
    let stem = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(center, Dir::new(0.0, lean.sin(), lean.cos()).unwrap()),
        0.4,
        3.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let mut fuse = occt_bop::Fuse::new(ball, stem);
    fuse.build();
    let tool = fuse.shape().clone();
    let base = Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, -1.0), Dir::DZ);
    let sector = |r: f64| {
        MakeOneAxis::cylinder_axes_angle(base, r, 2.0, 60f64.to_radians())
            .unwrap()
            .solid()
            .unwrap()
            .into_shape()
    };
    let mut ring = occt_bop::Cut::new(sector(12.0), sector(8.0));
    ring.build();
    let block = ring.shape().clone();
    let z = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let t = std::time::Instant::now();
    let c = sweep_cut(
        &block,
        &tool,
        &Motion::turn(z),
        (-140f64).to_radians(),
        30f64.to_radians(),
    )
    .unwrap();
    let v = vol(&c);
    let reference = 71.03324855515;
    eprintln!(
        "stem: {:?}, cut {v} vs {reference} ({:.2e})",
        t.elapsed(),
        rel(v, reference)
    );
    assert!(rel(v, reference) < 1e-7);
}

/// A pin lying along a radius, turned 280° about the axis through a block: the pin's round end
/// projects onto the orbit plane as two halves lying on one another, whose crossings leave
/// slivers between the shadow's vertices too short to be edges (they used to stop the profile
/// face). The block keeps what lies beyond the pin's reach `R(z) = √(11² + ¼ − z²)`.
#[test]
fn pin_swung_through_a_block_reaches_its_round_end() {
    // laid 140° back from the block, turned 280° from there
    let a = 140f64.to_radians();
    let (c, sn) = (a.cos(), -a.sin());
    let pin = MakeOneAxis::cylinder_axes(
        Ax2::from_pnt_dir(
            Pnt::new(6.0 * c, 6.0 * sn, 0.0),
            Dir::new(c, sn, 0.0).unwrap(),
        ),
        0.5,
        5.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let block = MakeBox::from_corners(&Pnt::new(7.0, -1.0, -1.0), &Pnt::new(11.5, 1.0, 1.0))
        .solid()
        .unwrap()
        .into_shape();
    let z = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap());
    let s = sweep_cut(&block, &pin, &Motion::Turn { axis: z }, 0.0, 2.0 * a).unwrap();
    // removed: for each |z| ≤ ½, the block's cross-section inside the reach (which stays short of
    // x = 11.5 for |y| ≤ 1)
    let section = |z: f64| {
        let r2: f64 = 121.25 - z * z;
        let f = |y: f64| 0.5 * y * (r2 - y * y).sqrt() + 0.5 * r2 * (y / r2.sqrt()).asin();
        f(1.0) - f(-1.0) - 14.0
    };
    let (xs, ws) = gauss_legendre_10();
    let removed: f64 = xs
        .iter()
        .zip(&ws)
        .map(|(x, w)| 0.5 * w * section(0.5 * x))
        .sum();
    let expect = 18.0 - removed;
    let v = vol(&s);
    eprintln!(
        "pin swung through a block: {v} vs {expect} ({:.2e})",
        rel(v, expect)
    );
    assert!(closed(&s) && rel(v, expect) < 1e-8);
}

fn gauss_legendre_10() -> ([f64; 10], [f64; 10]) {
    let x = [
        0.148_874_338_981_631_2,
        0.433_395_394_129_247_2,
        0.679_409_568_299_024_4,
        0.865_063_366_688_984_5,
        0.973_906_528_517_171_7,
    ];
    let w = [
        0.295_524_224_714_752_9,
        0.269_266_719_309_996_4,
        0.219_086_362_515_982,
        0.149_451_349_150_580_6,
        0.066_671_344_308_688_1,
    ];
    let mut xs = [0.0; 10];
    let mut ws = [0.0; 10];
    for i in 0..5 {
        xs[2 * i] = x[i];
        xs[2 * i + 1] = -x[i];
        ws[2 * i] = w[i];
        ws[2 * i + 1] = w[i];
    }
    (xs, ws)
}

/// A pin standing parallel to a screw's axis, taller than the lead, screwed a whole turn: the
/// turns of its sweep overlap, and the solid is their union (each orbit meets the pin in one
/// interval, but the motion carries the pin back over itself). The union's cross-sections are
/// the annulus where every turn covers it, and at the ends the annular sector the pin has
/// covered so far: at radius r the pin spans `2α(r)` of angle, so a level the pin has covered
/// for an angle θ is covered over `min(2π, θ + 2α)`.
#[test]
fn pin_taller_than_the_lead_screwed_a_whole_turn_is_the_union_of_its_turns() {
    let (big, r, h, lead) = (10.0, 2.0, 20.0, 4.0);
    let pin =
        MakeOneAxis::cylinder_axes(Ax2::from_pnt_dir(Pnt::new(big, 0.0, -5.0), Dir::DZ), r, h)
            .solid()
            .unwrap()
            .into_shape();
    let axis = Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::DZ);
    let t = std::time::Instant::now();
    let s = sweep_solid(&pin, &Motion::screw(axis, lead), 0.0, 2.0 * PI).unwrap();
    eprintln!("pin screwed a whole turn in {:?}", t.elapsed());
    // ∫₀^{2π} min(2π, θ + a) dθ = 2π² + 2πa − a²/2, over the radii by r = big − r cos u
    let (x, w) = gauss_legendre_10();
    let n = 64;
    let mut ends = 0.0;
    for i in 0..n {
        for k in 0..10 {
            let u = PI * (i as f64 + 0.5 + 0.5 * x[k]) / n as f64;
            let rr = big - r * u.cos();
            let a = 2.0
                * ((rr * rr + big * big - r * r) / (2.0 * big * rr))
                    .clamp(-1.0, 1.0)
                    .acos();
            let g = 2.0 * PI * PI + 2.0 * PI * a - 0.5 * a * a;
            ends += 0.5 * w[k] * PI / n as f64 * g * rr * r * u.sin();
        }
    }
    let full = PI * ((big + r).powi(2) - (big - r).powi(2)) * (h - lead);
    let ve = full + lead / PI * ends;
    let v = vol(&s);
    eprintln!(
        "pin screwed a whole turn: volume {v} vs {ve} ({:.2e})",
        rel(v, ve)
    );
    assert!(rel(v, ve) < 1e-8);
    assert!(closed(&s));
    assert!(occt_check::Analyzer::new(&s, true)
        .unwrap()
        .is_valid_shape()
        .unwrap());
}

/// brep-bench's fine-thread-with-sharp-crests: a bar 0.9 thick screwed at lead 1 through a rod of
/// radius 5, its shadow taller than the lead so that successive turns of the groove overlap (the
/// comb of one period of the shadow's copies). At distance ρ the groove takes `w(ρ) = 0.9 +
/// acos(4.5/ρ)/π` of each lead, all of it beyond `ρf = 4.5/cos(π/10)`; what is left is
/// `πρf²·20 − 20·2π ∫_{4.5}^{ρf} ρ w(ρ) dρ`.
#[test]
fn fine_thread_whose_turns_overlap_leaves_sharp_crests() {
    let rod = MakeOneAxis::cylinder_axes(
        Ax2::new(
            Pnt::new(0.0, 0.0, 0.0),
            Dir::new(0.0, 0.0, 1.0).unwrap(),
            Dir::new(1.0, 0.0, 0.0).unwrap(),
        )
        .unwrap(),
        5.0,
        20.0,
    )
    .solid()
    .unwrap()
    .into_shape();
    let bar = MakeBox::from_corners(&Pnt::new(4.5, -8.0, -0.45), &Pnt::new(12.0, 8.0, 0.45))
        .solid()
        .unwrap()
        .into_shape();
    let m = Motion::screw(
        Ax1::new(Pnt::new(0.0, 0.0, 0.0), Dir::new(0.0, 0.0, 1.0).unwrap()),
        1.0,
    );
    let t = std::time::Instant::now();
    let cut =
        sweep_cut(&rod, &bar, &m, -PI, 7380f64.to_radians()).unwrap_or_else(|e| panic!("{e}"));
    let secs = t.elapsed();
    // ρ = 4.5/cos φ takes the square root out of the integrand: ρ w dρ = 4.5² w sin φ / cos³ φ dφ,
    // w = 0.9 + φ/π
    let (n, top) = (400, PI / 10.0);
    let h = top / n as f64;
    let f = |p: f64| 4.5 * 4.5 * (0.9 + p / PI) * p.sin() / p.cos().powi(3);
    let mut s = f(0.0) + f(top);
    for k in 1..n {
        s += f(k as f64 * h) * if k % 2 == 1 { 4.0 } else { 2.0 };
    }
    s *= h / 3.0;
    let rf = 4.5 / (PI / 10.0).cos();
    let ve = PI * rf * rf * 20.0 - 20.0 * 2.0 * PI * s;
    let v = vol(&cut);
    eprintln!(
        "fine thread: {secs:?}, volume {v} vs {ve} ({:.2e})",
        rel(v, ve)
    );
    assert!(closed(&cut));
    assert!(rel(v, ve) < 1e-7);
}

/// ∫ f over [a, b] by 64 panels of 8-point Gauss–Legendre (f smooth on [a, b]).
fn gauss(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const X: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const W: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let n = 64;
    let h = (b - a) / n as f64;
    let mut acc = 0.0;
    for i in 0..n {
        let c = a + h * (i as f64 + 0.5);
        for k in 0..4 {
            acc += W[k] * (f(c - 0.5 * h * X[k]) + f(c + 0.5 * h * X[k]));
        }
    }
    0.5 * h * acc
}

/// brep-bench's ring-slid-flat-short-of-its-hole: a torus about z (radii 6 and 2) slid along x by
/// 6, less than its hole's width. The path at height z, offset y meets it in the intervals of the
/// annulus `ρ_in ≤ ρ ≤ ρ_out` (`ρ = 6 ∓ √(4 − z²)`): two, `±[√(ρ_in² − y²), √(ρ_out² − y²)]`,
/// across the hole, whose sweeps merge where the gap `2√(ρ_in² − y²)` is at most 6; past it one.
/// The gap equal to 6 is where the ring's start and end places meet (the lens's tips): no edge's
/// or characteristic curve's shadow, it is found as a meet curve. The volume is the integral of
/// the swept length over (y, z), each piece smooth between the kinks at `y² = ρ_in² − 9` and
/// `y = ρ_in`.
#[test]
fn ring_slid_flat_short_of_its_hole_keeps_a_lens() {
    let (big, small, l) = (6.0f64, 2.0f64, 6.0f64);
    let ring = MakeOneAxis::torus_axes(
        Ax2::from_pnt_dir(Pnt::new(0.0, 0.0, 0.0), Dir::DZ),
        big,
        small,
    )
    .solid()
    .unwrap()
    .into_shape();
    let t = std::time::Instant::now();
    let s = sweep_solid(&ring, &Motion::slide(Vec3::new(l, 0.0, 0.0)), 0.0, 1.0)
        .unwrap_or_else(|e| panic!("{e}"));
    let took = t.elapsed();
    // the swept length over y ≥ 0 at height z, integrated piecewise (×2 for y < 0)
    let at_z = |z: f64| -> f64 {
        let w = (small * small - z * z).max(0.0).sqrt();
        let (ri, ro) = (big - w, big + w);
        let so = |y: f64| (ro * ro - y * y).max(0.0).sqrt();
        let si = |y: f64| (ri * ri - y * y).max(0.0).sqrt();
        let merge = (ri * ri - 0.25 * l * l).max(0.0).sqrt();
        // gap above l: two groups; at most l: one; past the hole: one
        let two = gauss(&|y| 2.0 * (so(y) - si(y)) + 2.0 * l, 0.0, merge);
        let one = gauss(&|y| 2.0 * so(y) + l, merge, ri);
        // past the hole: y = ro sin φ takes the square root's end away
        let (pa, pb) = ((ri / ro).asin(), PI / 2.0);
        let out = gauss(&|p| (2.0 * ro * p.cos() + l) * ro * p.cos(), pa, pb);
        2.0 * (two + one + out)
    };
    // z = 2 sin θ takes the square roots at the ends away
    let ve = gauss(
        &|th: f64| at_z(small * th.sin()) * small * th.cos(),
        -PI / 2.0,
        PI / 2.0,
    );
    let v = vol(&s);
    eprintln!(
        "ring slid short of its hole: {v} vs {ve} ({:.1e}), {took:.2?}",
        rel(v, ve)
    );
    assert!(closed(&s));
    assert!(rel(v, ve) < 1e-7, "{v} vs {ve}");
}

/// brep-bench's box slid any way at sizes from its seeds where the slide's turn is 180° or 270°
/// up to rounding in the degrees (1e-10 to 1.4e-7 rad off): a face lies almost along the slide,
/// leading or trailing by `n̂·V̂` from 5e-10 to 1e-7. It was neither inert (that needs `n̂·V̂`
/// below 1e-10 everywhere) nor classed (that needed it above 1e-6), and refused. The bounds are
/// now one: such a face leads or trails, and its sliver is built exactly. The box slid by `d` is
/// the Minkowski sum: its volume plus each face pair's area times `|d|` along its normal.
#[test]
fn box_slid_almost_along_a_face() {
    let cases: [[f64; 6]; 5] = [
        [
            24.533422425757788,
            42.68728459581992,
            25.279190456430133,
            7.4921060473871055,
            135.83619907736238,
            269.99999189920567,
        ],
        [
            38.436429694149226,
            8.65490276207915,
            3.1410397755994897,
            47.99103166248674,
            110.31860944130355,
            179.99999982839287,
        ],
        [
            4.399935969399144,
            2.756243593288221,
            11.715112944001476,
            53.42756089135152,
            42.14536739878124,
            269.9999999679691,
        ],
        [
            24.784262801802353,
            4.254618660410028,
            37.12579272453007,
            13.101232106343408,
            89.18466672515432,
            269.9999999484557,
        ],
        [
            47.85171659933233,
            5.587232190474896,
            11.993179986692839,
            44.884971955872025,
            22.016892860917807,
            270.00000005838723,
        ],
    ];
    for [l, w, h, d, lean, turn] in cases {
        let (lean, turn) = (lean.to_radians(), turn.to_radians());
        let v = Vec3::new(
            d * lean.sin() * turn.cos(),
            d * lean.sin() * turn.sin(),
            d * lean.cos(),
        );
        let b = MakeBox::from_corners(&Pnt::new(0.0, 0.0, 0.0), &Pnt::new(l, w, h))
            .solid()
            .unwrap()
            .into_shape();
        let s = sweep_solid(&b, &Motion::slide(v), 0.0, 1.0).unwrap_or_else(|e| panic!("{e}"));
        let ve = l * w * h + w * h * v.x().abs() + l * h * v.y().abs() + l * w * v.z().abs();
        assert!(closed(&s));
        assert!(rel(vol(&s), ve) < 1e-9, "{} vs {ve}", vol(&s));
    }
}

/// brep-bench's drum pushed aslant through a plate at a seed's sizes with the lean 5.3e-6° short
/// of square, the drum built as the bench's runner builds it (its seam where `Ax2::from_pnt_d`
/// puts it). Each end's shadow is an ellipse 2.3e-7 wide; the profile piece at its top, which
/// turns from across the drum to along it, was extruded as a plane through its first tangent,
/// square to the piece, and the slot failed the B-rep check. Against the bench's own expected
/// volume.
#[test]
fn drum_pushed_almost_square_through_a_plate() {
    let (length, width, thickness) = (79.36374079628162f64, 7.771810243815393, 2.439306018086285);
    let (tilt, radius, lean, span) = (
        5.650144028388333f64.to_radians(),
        1.2398485054501571f64,
        89.99999467900362f64.to_radians(),
        70.03848957275315,
    );
    let along = (lean.cos(), lean.sin() * tilt.sin(), lean.sin() * tilt.cos());
    let back = (thickness / 2.0 + 2.5 * radius) / along.2;
    let start = Pnt::new(
        length / 2.0 - span / 2.0 - back * along.0,
        -back * along.1,
        -2.5 * radius,
    );
    let drum = MakeOneAxis::cylinder_axes(Ax2::from_pnt_d(start, occt_gp::D::X), radius, span)
        .solid()
        .unwrap()
        .into_shape();
    let travel = (thickness + 6.0 * radius) / along.2;
    let push = Vec3::new(travel * along.0, travel * along.1, travel * along.2);
    let plate = MakeBox::from_corners(
        &Pnt::new(0.0, -width / 2.0, 0.0),
        &Pnt::new(length, width / 2.0, thickness),
    )
    .solid()
    .unwrap()
    .into_shape();
    let cut =
        sweep_cut(&plate, &drum, &Motion::slide(push), 0.0, 1.0).unwrap_or_else(|e| panic!("{e}"));
    assert!(closed(&cut));
    assert!(rel(vol(&cut), 1078.8509103513293) < 1e-9, "{}", vol(&cut));
}

/// A hollow ball (radius 3, its cavity radius 2) slid by less than the cavity's width leaves a
/// void where the cavity's start and end places overlap; the start and end places meet along a
/// circle round it, which touches no contour or edge. The layered route does not build that: it
/// is refused, always for that reason (at any length short of 4, in any direction), and never
/// returned. Slid by more, the cavity is swept full and the solid is the slid ball's.
#[test]
fn hollow_ball_slid_less_than_its_cavity_is_refused_for_its_closed_meet() {
    let outer = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 0.0), 3.0)
        .solid()
        .unwrap()
        .into_shape();
    let inner = MakeOneAxis::sphere_center(Pnt::new(0.0, 0.0, 0.0), 2.0)
        .solid()
        .unwrap()
        .into_shape();
    let mut op = occt_bop::Cut::new(outer, inner);
    op.build();
    let hollow = op.shape().clone();
    assert!(rel(vol(&hollow), 4.0 / 3.0 * PI * 19.0) < 1e-10);
    for d in [(1.0, 0.0, 0.0), (0.3, -0.5, 0.8)] {
        let n2: f64 = d.0 * d.0 + d.1 * d.1 + d.2 * d.2;
        let n = n2.sqrt();
        let along = |l: f64| Vec3::new(l * d.0 / n, l * d.1 / n, l * d.2 / n);
        for l in [0.3, 1.0, 2.0, 3.9] {
            match sweep_solid(&hollow, &Motion::slide(along(l)), 0.0, 1.0) {
                Ok(s) => panic!("{d:?} by {l}: returned, volume {}", vol(&s)),
                Err(e) => assert!(
                    e.to_string()
                        .contains("start and end places meet along a closed curve"),
                    "{d:?} by {l}: {e}"
                ),
            }
        }
        let s = sweep_solid(&hollow, &Motion::slide(along(4.5)), 0.0, 1.0)
            .unwrap_or_else(|e| panic!("{e}"));
        let ve = 4.0 / 3.0 * PI * 27.0 + PI * 9.0 * 4.5;
        // (the layered route's walls are fitted within 1e-7 of the tool's size)
        assert!(rel(vol(&s), ve) < 2e-8, "{d:?}: {} vs {ve}", vol(&s));
    }
}
