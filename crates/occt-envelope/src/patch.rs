//! Parametric patches glued into a closed (possibly self-intersecting) raw boundary.
//!
//! The raw boundary of a swept solid — envelope sheets and the parts of the tool at its first
//! and last poses that face away from and into the motion — is a closed surface made of patches,
//! each an exact map from a rectangle of its parameter plane into space, glued edge to edge.
//! It bounds the swept solid wherever it does not pass inside it; [`crate::ssi`] finds where it
//! crosses itself and [`crate::trim`] keeps what bounds.

use crate::motion::{cross, norm, scale, sub, V3};

/// An exact parametric patch over `[u0, u1] × [v0, v1]`. It must evaluate (smoothly continued)
/// a little outside its rectangle too, for derivatives at the edges.
pub trait Patch: Sync + Send {
    fn eval(&self, u: f64, v: f64) -> V3;
    fn domain(&self) -> [f64; 4];
    /// A unit normal (either sense) where the patch knows it exactly, also where its
    /// parametrisation is singular: an offset sheet's normal is its spine surface's, defined on
    /// the sheet's cuspidal edges too, where `Pu × Pv` vanishes.
    fn normal_line(&self, _u: f64, _v: f64) -> Option<V3> {
        None
    }
    /// The partial derivatives `(Pu, Pv)` where the patch has them in closed form. Finite
    /// differences lose accuracy where a patch bends sharply, as an offset sheet does next to
    /// its cuspidal edges, and Newton then converges only linearly.
    fn derivs(&self, _u: f64, _v: f64) -> Option<(V3, V3)> {
        None
    }
    /// A function that vanishes exactly on the patch's cuspidal edges (where its
    /// parametrisation drops to rank one) and changes sign across them, smooth there, in closed
    /// form: an offset sheet's `(Pu × Pv)·n / (|Pu||Pv|)` in any parametrisation of the sheet.
    /// `None` where the patch has none to give.
    fn cusp(&self, _u: f64, _v: f64) -> Option<f64> {
        None
    }
    /// The places where the patch's parametrisation is pinched ([`Pinch`]). An offset sheet
    /// `σ ± r n` has one wherever the spine's swept surface is nearly singular, `|σθ × σt|`
    /// small but not zero: its normal `n = N/|N|` turns through a large angle within
    /// `|N| / |J e|` of the place along each direction `e` (`J` the derivative of `N`), so the
    /// sheet's derivatives there are the domain's size over those scales. A face over such a
    /// place is fitted in a chart that stretches it ([`crate::chart::Stretch`]).
    fn pinches(&self) -> Vec<Pinch> {
        Vec::new()
    }
}

/// A pinched place of a patch's parametrisation: the point `(u0, v0)`, and two directions of
/// the parameter plane (`d` of the slowest change, `e` across it, unit, `det[d e] > 0`) with the
/// scales `sd ≥ se` over which the patch turns through a large angle along each. With `J` of
/// rank near one the place is a valley along `d` (`sd` large) more than a point.
#[derive(Clone, Copy, Debug)]
pub struct Pinch {
    pub u0: f64,
    pub v0: f64,
    pub d: [f64; 2],
    pub e: [f64; 2],
    pub sd: f64,
    pub se: f64,
}

impl Pinch {
    /// The pinch of `n = N/|N|` at a place where `N` (smallest there) has the derivatives
    /// `nu`, `nv` along the parameters.
    pub fn from_jacobian(u0: f64, v0: f64, n: f64, nu: V3, nv: V3) -> Pinch {
        let (a, b, c) = (crate::motion::dot(nu, nu), crate::motion::dot(nu, nv), crate::motion::dot(nv, nv));
        // eigenvalues of [[a, b], [b, c]]
        let h = (0.25 * (a - c) * (a - c) + b * b).sqrt();
        let (lmax, lmin) = (0.5 * (a + c) + h, (0.5 * (a + c) - h).max(0.0));
        let e = if b.abs() > 1e-300 * (a + c) { unit2([b, lmax - a]) } else if a >= c { [1.0, 0.0] } else { [0.0, 1.0] };
        let mut d = [-e[1], e[0]];
        if d[0] * e[1] - d[1] * e[0] < 0.0 {
            d = [-d[0], -d[1]];
        }
        Pinch { u0, v0, d, e, sd: n / lmin.sqrt().max(1e-300), se: n / lmax.sqrt().max(1e-300) }
    }
}

fn unit2(x: [f64; 2]) -> [f64; 2] {
    let l = x[0].hypot(x[1]);
    [x[0] / l, x[1] / l]
}

/// A side of a patch's rectangle.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Side {
    U0,
    U1,
    V0,
    V1,
}

/// Two sides glued point for point: side `a` of patch `pa` runs along side `b` of patch `pb`,
/// the same way unless `flip`.
#[derive(Clone, Copy, Debug)]
pub struct Glue {
    pub pa: usize,
    pub a: Side,
    pub pb: usize,
    pub b: Side,
    pub flip: bool,
}

/// Partial derivatives by central differences (fourth order).
pub fn derivs(p: &dyn Patch, u: f64, v: f64) -> (V3, V3) {
    if let Some(d) = p.derivs(u, v) {
        return d;
    }
    let d = p.domain();
    let hu = 1e-4 * (d[1] - d[0]);
    let hv = 1e-4 * (d[3] - d[2]);
    let fu = |k: f64| p.eval(u + k * hu, v);
    let fv = |k: f64| p.eval(u, v + k * hv);
    let five = |f: &dyn Fn(f64) -> V3, h: f64| -> V3 {
        let a = sub(f(-2.0), f(2.0));
        let b = scale(sub(f(1.0), f(-1.0)), 8.0);
        scale([a[0] + b[0], a[1] + b[1], a[2] + b[2]], 1.0 / (12.0 * h))
    };
    (five(&fu, hu), five(&fv, hv))
}

/// The unit normal `Pu × Pv` (zero where the patch is singular).
pub fn normal(p: &dyn Patch, u: f64, v: f64) -> V3 {
    let (pu, pv) = derivs(p, u, v);
    let n = cross(pu, pv);
    let l = norm(n);
    if l > 0.0 {
        scale(n, 1.0 / l)
    } else {
        n
    }
}

/// The raw boundary: patches, their gluing, and the exact swept set it should bound.
pub struct RawShell<'a> {
    pub patches: Vec<Box<dyn Patch + 'a>>,
    pub glue: Vec<Glue>,
    /// Signed membership of the swept set: negative inside.
    pub inside: Box<dyn Fn(V3) -> f64 + Sync + 'a>,
    /// The size of the problem.
    pub size: f64,
    /// Sides glued to nothing. A raw boundary need not close where it lies wholly outside the
    /// solid (a sheet carried past a workpiece it cuts): nothing of it is kept there, and a kept
    /// face that reached such a side would leave its loop open and be refused.
    pub free: Vec<(usize, Side)>,
    /// Sides that are single points in space (a sheet born at a point, a fan's centre): glued to
    /// nothing, closed by themselves. A trimmed face that runs along one has a degenerate edge
    /// there.
    pub collapsed: Vec<(usize, Side)>,
    /// Where the solid is a workpiece less a sweep: the workpiece's signed distance (negative
    /// inside, 1-Lipschitz). Nothing farther outside it than a classification's step can bound
    /// the solid, so pieces there are settled without stepping near the sheets that cross them.
    pub work_sd: Option<Box<dyn Fn(V3) -> f64 + Sync + 'a>>,
    /// Patches that make an embedded surface of their own (a workpiece's valid closed shell):
    /// none of them crosses another, so the SSI does not look for crossings among them.
    pub embedded: std::ops::Range<usize>,
}

/// A triangulation of the raw boundary with glued vertices shared.
pub struct Mesh {
    pub pts: Vec<V3>,
    /// per triangle: vertex ids, patch, and each corner's (u, v) on that patch
    pub tris: Vec<[usize; 3]>,
    pub tri_patch: Vec<usize>,
    pub tri_uv: Vec<[[f64; 2]; 3]>,
    /// grid sizes per patch
    pub grids: Vec<(usize, usize)>,
}

fn side_index(side: Side, k: usize, nu: usize, nv: usize) -> (usize, usize) {
    match side {
        Side::U0 => (0, k),
        Side::U1 => (nu, k),
        Side::V0 => (k, 0),
        Side::V1 => (k, nv),
    }
}

fn side_len(side: Side, nu: usize, nv: usize) -> usize {
    match side {
        Side::U0 | Side::U1 => nv,
        Side::V0 | Side::V1 => nu,
    }
}

fn find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// Triangulates every patch on a uniform `nu × nv` grid (cells), sharing glued vertices.
pub fn mesh(shell: &RawShell, grids: &[(usize, usize)]) -> Result<Mesh, String> {
    let mut base = Vec::with_capacity(grids.len());
    let mut total = 0;
    for &(nu, nv) in grids {
        base.push(total);
        total += (nu + 1) * (nv + 1);
    }
    let id = |p: usize, i: usize, j: usize| base[p] + i * (grids[p].1 + 1) + j;
    let mut parent: Vec<usize> = (0..total).collect();
    for g in &shell.glue {
        let (nua, nva) = grids[g.pa];
        let (nub, nvb) = grids[g.pb];
        let la = side_len(g.a, nua, nva);
        let lb = side_len(g.b, nub, nvb);
        if la != lb {
            return Err(format!("glued sides of patches {} and {} are meshed unequally", g.pa, g.pb));
        }
        for k in 0..=la {
            let (ia, ja) = side_index(g.a, k, nua, nva);
            let (ib, jb) = side_index(g.b, if g.flip { la - k } else { k }, nub, nvb);
            let x = find(&mut parent, id(g.pa, ia, ja));
            let y = find(&mut parent, id(g.pb, ib, jb));
            if x != y {
                parent[x.max(y)] = x.min(y);
            }
        }
    }
    let mut pts = vec![[0.0; 3]; total];
    let mut uvs = vec![[0.0; 2]; total];
    for (p, &(nu, nv)) in grids.iter().enumerate() {
        let d = shell.patches[p].domain();
        for i in 0..=nu {
            for j in 0..=nv {
                let u = if i == nu { d[1] } else { d[0] + (d[1] - d[0]) * i as f64 / nu as f64 };
                let v = if j == nv { d[3] } else { d[2] + (d[3] - d[2]) * j as f64 / nv as f64 };
                let k = id(p, i, j);
                pts[k] = shell.patches[p].eval(u, v);
                uvs[k] = [u, v];
            }
        }
    }
    // a collapsed side's points are one vertex
    for &(p, side) in &shell.collapsed {
        let (nu, nv) = grids[p];
        let (i0, j0) = side_index(side, 0, nu, nv);
        for k in 1..=side_len(side, nu, nv) {
            let (i, j) = side_index(side, k, nu, nv);
            let x = find(&mut parent, id(p, i0, j0));
            let y = find(&mut parent, id(p, i, j));
            if x != y {
                parent[x.max(y)] = x.min(y);
            }
        }
    }
    // representatives
    let mut rep = vec![0usize; total];
    for (k, r) in rep.iter_mut().enumerate() {
        *r = find(&mut parent, k);
    }
    for k in 0..total {
        let r = rep[k];
        let d = norm(sub(pts[k], pts[r]));
        if d > 1e-9 * shell.size {
            return Err(format!("glued vertices {d:.3e} apart: the patches do not meet along their glue"));
        }
    }
    let mut tris = Vec::new();
    let mut tri_patch = Vec::new();
    let mut tri_uv = Vec::new();
    for (p, &(nu, nv)) in grids.iter().enumerate() {
        for i in 0..nu {
            for j in 0..nv {
                let a = id(p, i, j);
                let b = id(p, i + 1, j);
                let c = id(p, i + 1, j + 1);
                let e = id(p, i, j + 1);
                for t in [[a, b, c], [a, c, e]] {
                    // a triangle on a collapsed side is a segment
                    if rep[t[0]] == rep[t[1]] || rep[t[1]] == rep[t[2]] || rep[t[0]] == rep[t[2]] {
                        continue;
                    }
                    tris.push([rep[t[0]], rep[t[1]], rep[t[2]]]);
                    tri_patch.push(p);
                    tri_uv.push([uvs[t[0]], uvs[t[1]], uvs[t[2]]]);
                }
            }
        }
    }
    Ok(Mesh { pts, tris, tri_patch, tri_uv, grids: grids.to_vec() })
}
