//! math_PSO (particle swarm optimisation, TKMath/math), math_PSOParticlesPool and math_BullardGenerator: the
//! given-particles Perform that Extrema_GenExtCS and Extrema_GenExtSS run. Private copy (the Bullard generator and
//! the pool are those of occt-brepbuilder2's gcpnts/pso.rs); to move to occt-math with it.

use occt_math::{MultipleVarFunction, Vector};

const BORDER_DIVISOR: f64 = 1.0e+4;

/// math_BullardGenerator (32-bit unsigned state, wrapping arithmetic as in C++).
struct Bullard {
    hi: u32,
    lo: u32,
}

impl Bullard {
    fn new(seed: u32) -> Bullard {
        Bullard { hi: seed, lo: seed ^ 0x4961_6E42 }
    }
    fn next_int(&mut self) -> u32 {
        self.hi = (self.hi >> 2).wrapping_add(self.hi << 2);
        self.hi = self.hi.wrapping_add(self.lo);
        self.lo = self.lo.wrapping_add(self.hi);
        self.hi
    }
    fn next_real(&mut self) -> f64 {
        self.next_int() as f64 / (0xFFFF_FFFFu32 as f64)
    }
}

#[derive(Clone)]
pub(crate) struct Particle {
    pub position: Vec<f64>,
    pub velocity: Vec<f64>,
    pub best_position: Vec<f64>,
    pub distance: f64,
    pub best_distance: f64,
}

/// std::min_element / std::max_element over the pool (first of equals), by Distance.
fn best(pool: &[Particle]) -> usize {
    let mut b = 0;
    for i in 1..pool.len() {
        if pool[i].distance < pool[b].distance {
            b = i;
        }
    }
    b
}
fn worst(pool: &[Particle]) -> usize {
    let mut w = 0;
    for i in 1..pool.len() {
        if pool[w].distance < pool[i].distance {
            w = i;
        }
    }
    w
}

/// math_PSOParticlesPool(NbParticles, Dim): every coordinate 0, every distance RealLast.
pub(crate) struct Pool {
    pub p: Vec<Particle>,
}

impl Pool {
    pub fn new(nb: usize, dim: usize) -> Pool {
        Pool {
            p: vec![
                Particle {
                    position: vec![0.0; dim],
                    velocity: vec![0.0; dim],
                    best_position: vec![0.0; dim],
                    distance: f64::MAX,
                    best_distance: f64::MAX,
                };
                nb
            ],
        }
    }
    /// GetWorstParticle (std::max_element: the first of the largest).
    pub fn worst(&self) -> usize {
        worst(&self.p)
    }
    /// Fills the worst particle with a grid point, as the samplers of Extrema_GenExtCS / GenExtSS do.
    pub fn offer(&mut self, w: &mut usize, x: &[f64], d: f64) {
        if d < self.p[*w].distance {
            let q = &mut self.p[*w];
            q.position.copy_from_slice(x);
            q.best_position.copy_from_slice(x);
            q.distance = d;
            q.best_distance = d;
            *w = self.worst();
        }
    }
}

/// math_PSO(theFunc, Low, Upp, Steps).Perform(Particles, NbParticles, Value, OutPnt, NbIter = 100)
/// (performPSOWithGivenParticles): returns (value, point).
pub(crate) fn pso_given<F: MultipleVarFunction + ?Sized>(
    func: &mut F,
    low: &[f64],
    upp: &[f64],
    steps: &[f64],
    pool: &mut Pool,
    nb_particles: usize,
    nb_iter: i32,
) -> (f64, Vec<f64>) {
    let n = low.len();
    // math_Vector / x is Multiplied(1. / x).
    let inv = 1.0 / BORDER_DIVISOR;
    let min_uv: Vec<f64> = (0..n).map(|i| low[i] + (upp[i] - low[i]) * inv).collect();
    let max_uv: Vec<f64> = (0..n).map(|i| upp[i] - (upp[i] - low[i]) * inv).collect();
    let pool = &mut pool.p[..nb_particles];
    let mut cur = Vector::new(1, n as i32);
    let mut rnd = Bullard::new(1);
    for p in pool.iter_mut() {
        for d in 0..n {
            let ksi = rnd.next_real();
            p.velocity[d] = steps[d] * (ksi - 0.5) * 2.0;
        }
    }
    let bi = best(pool);
    let mut best_pos: Vec<f64> = pool[bi].position.clone();
    let mut best_dist = pool[bi].distance;
    let term_vel: Vec<f64> = steps.iter().map(|s| s / 2048.0).collect();
    let mut min_vel = vec![0.0; n];
    for step in 1..nb_iter {
        min_vel.iter_mut().for_each(|v| *v = f64::MAX);
        for p in pool.iter_mut() {
            let ksi1 = rnd.next_real();
            let ksi2 = rnd.next_real();
            const RETENT: f64 = 0.72900;
            const PERSON: f64 = 1.49445;
            const SOCIAL: f64 = 1.49445;
            for d in 0..n {
                p.velocity[d] = p.velocity[d] * RETENT
                    + (p.best_position[d] - p.position[d]) * (PERSON * ksi1)
                    + (best_pos[d] - p.position[d]) * (SOCIAL * ksi2);
                p.position[d] += p.velocity[d];
                p.position[d] = min_std(max_std(p.position[d], min_uv[d]), max_uv[d]);
                cur[d as i32 + 1] = p.position[d];
                min_vel[d] = min_std(p.velocity[d].abs(), min_vel[d]);
            }
            func.value(&cur, &mut p.distance);
            if p.distance < p.best_distance {
                p.best_distance = p.distance;
                p.best_position.clone_from(&p.position);
                if p.distance < best_dist {
                    best_dist = p.distance;
                    best_pos.clone_from(&p.position);
                }
            }
        }
        let terminal = (0..n).all(|d| !(min_vel[d] > term_vel[d]));
        if terminal {
            if step > 16 {
                break;
            }
            for p in pool.iter_mut() {
                let ksi = rnd.next_real();
                for d in 0..n {
                    if p.position[d] == min_uv[d] || p.position[d] == max_uv[d] {
                        p.velocity[d] = if p.position[d] == min_uv[d] { steps[d] * ksi } else { -steps[d] * ksi };
                    } else {
                        p.velocity[d] = steps[d] * (ksi - 0.5) * 2.0;
                    }
                }
            }
        }
    }
    (best_dist, best_pos)
}

/// std::max(a, b) / std::min(a, b) (NaN behaviour of C++).
#[inline]
fn max_std(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}
#[inline]
fn min_std(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}
