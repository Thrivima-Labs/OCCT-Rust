//! Extrema_GenExtPS (Extrema_GenExtPS.cxx): all the extrema of the distance from a point to a surface, found by
//! sampling a grid and polishing each grid extremum with math_FunctionSetRoot on Extrema_FuncPSNorm.
//!
//! Both algorithms are ported:
//! - Extrema_ExtAlgo_Grad: the grid (knot-aware for B-spline/Bezier surfaces and swept B-spline/Bezier curves,
//!   uniform otherwise), minima searched over grid nodes, iso edges and faces (Extrema_POnSurfParams), maxima over
//!   nodes;
//! - Extrema_ExtAlgo_Tree: a UB-tree of Bnd_Sphere filled in std::mt19937 order, searched with the min and max
//!   sphere selectors (including OCCT's max selector, whose zero start distance rejects most of the tree).
//!
//! The object keeps OCCT's state between Perform calls (the grid is built once per Initialize). The surface is
//! passed to every call (OCCT keeps a pointer to it); it must be the one given to `initialize`.

use occt_bnd::BndSphere;
use occt_brepadaptor::{CurveAdaptor, SurfaceAdaptor};
use occt_extrema::POnSurf;
use occt_geom::{CurveType, GeomCurve, SurfaceType};
use occt_gp::{precision, Pnt, XYZ};
use occt_math::{FunctionSetRoot, Vector};

use crate::func_ps::FuncPSNorm;
use crate::grid_eval;
use crate::pon::{ElementType, POnSurfParams};
use crate::ubtree::{Selector, UBTree, UBTreeFiller};
use crate::{Error, Result};

/// Extrema_ExtFlag
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ExtFlag {
    Min,
    Max,
    #[default]
    MinMax,
}

/// Extrema_ExtAlgo
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ExtAlgo {
    #[default]
    Grad,
    Tree,
}

/// A 2D array with OCCT's arbitrary lower bounds.
#[derive(Clone, Debug, Default)]
struct Arr2 {
    lr: i32,
    lc: i32,
    nc: i32,
    d: Vec<POnSurfParams>,
}

impl Arr2 {
    fn resize(&mut self, lr: i32, ur: i32, lc: i32, uc: i32) {
        self.lr = lr;
        self.lc = lc;
        self.nc = uc - lc + 1;
        self.d.clear();
        self.d.resize(((ur - lr + 1) * self.nc).max(0) as usize, POnSurfParams::default());
    }
    /// The bounds of `resize`, keeping the entries (and the memory) there are: for an array whose
    /// every entry is written before it is read.
    fn reshape(&mut self, lr: i32, ur: i32, lc: i32, uc: i32) {
        self.lr = lr;
        self.lc = lc;
        self.nc = uc - lc + 1;
        self.d.resize(
            ((ur - lr + 1) * self.nc).max(0) as usize,
            POnSurfParams::default(),
        );
    }
    #[inline]
    fn at(&self, r: i32, c: i32) -> &POnSurfParams {
        &self.d[((r - self.lr) * self.nc + (c - self.lc)) as usize]
    }
    #[inline]
    fn at_mut(&mut self, r: i32, c: i32) -> &mut POnSurfParams {
        &mut self.d[((r - self.lr) * self.nc + (c - self.lc)) as usize]
    }
}

/// The arrays a Perform fills from the grid and the query point (OCCT's myPoints with its square
/// distances, myFacePntParams, myUEdgePntParams and myVEdgePntParams). A query writes every entry
/// it reads, borders included, so nothing of an earlier query is seen and one set per thread
/// serves every object: a context keeps a projector per face, and an object keeping these arrays
/// held 64 bytes in each of four for every grid node, where the node's point alone is 24.
#[derive(Default)]
struct MinScratch {
    points: Arr2,
    face_params: Arr2,
    uedge_params: Arr2,
    vedge_params: Arr2,
}

thread_local! {
    static MIN_SCRATCH: std::cell::Cell<MinScratch> = std::cell::Cell::new(MinScratch::default());
}

/// Extrema_GenExtPS
#[derive(Clone, Debug, Default)]
pub struct GenExtPS {
    done: bool,
    init: bool,
    umin: f64,
    usup: f64,
    vmin: f64,
    vsup: f64,
    usample: i32,
    vsample: i32,
    tolu: f64,
    tolv: f64,
    flag: ExtFlag,
    algo: ExtAlgo,
    /// The grid's points, row by row (u index, then v), once Initialize's grid is built.
    grid_pts: Vec<Pnt>,
    uparams: Option<Vec<f64>>,
    vparams: Option<Vec<f64>>,
    tree: Option<UBTree<BndSphere>>,
    spheres: Vec<BndSphere>,
    sq_dist: Vec<f64>,
    sols: Vec<POnSurf>,
    /// Surface evaluations through the adaptor: (Value, D1, D2).
    pub nb_evals: (u64, u64, u64),
}

impl GenExtPS {
    pub fn new() -> Self {
        GenExtPS::default()
    }

    /// Extrema_GenExtPS(P, S, NbU, NbV, TolU, TolV, F, A)
    pub fn with_surface(p: &Pnt, s: &SurfaceAdaptor, nbu: i32, nbv: i32, tolu: f64, tolv: f64, f: ExtFlag, a: ExtAlgo) -> Result<Self> {
        let mut e = GenExtPS { flag: f, algo: a, ..Default::default() };
        e.initialize(s, nbu, nbv, s.first_u_parameter(), s.last_u_parameter(), s.first_v_parameter(), s.last_v_parameter(), tolu, tolv)?;
        e.perform(s, p)?;
        Ok(e)
    }

    /// Extrema_GenExtPS(P, S, NbU, NbV, Umin, Usup, Vmin, Vsup, TolU, TolV, F, A)
    pub fn with_bounds(
        p: &Pnt,
        s: &SurfaceAdaptor,
        nbu: i32,
        nbv: i32,
        umin: f64,
        usup: f64,
        vmin: f64,
        vsup: f64,
        tolu: f64,
        tolv: f64,
        f: ExtFlag,
        a: ExtAlgo,
    ) -> Result<Self> {
        let mut e = GenExtPS { flag: f, algo: a, ..Default::default() };
        e.initialize(s, nbu, nbv, umin, usup, vmin, vsup, tolu, tolv)?;
        e.perform(s, p)?;
        Ok(e)
    }

    /// Initialize(S, NbU, NbV, Umin, Usup, Vmin, Vsup, TolU, TolV)
    pub fn initialize(
        &mut self,
        _s: &SurfaceAdaptor,
        nbu: i32,
        nbv: i32,
        umin: f64,
        usup: f64,
        vmin: f64,
        vsup: f64,
        tolu: f64,
        tolv: f64,
    ) -> Result<()> {
        self.usample = nbu;
        self.vsample = nbv;
        self.tolu = tolu;
        self.tolv = tolv;
        self.umin = umin;
        self.usup = usup;
        self.vmin = vmin;
        self.vsup = vsup;
        if self.usample < 2 || self.vsample < 2 {
            return Err(Error::OutOfRange("Extrema_GenExtPS::Initialize"));
        }
        self.sq_dist.clear();
        self.sols.clear();
        self.tree = None;
        self.uparams = None;
        self.vparams = None;
        self.init = false;
        Ok(())
    }

    pub fn set_flag(&mut self, f: ExtFlag) {
        self.flag = f;
    }
    pub fn set_algo(&mut self, a: ExtAlgo) {
        if self.algo != a {
            self.init = false;
        }
        self.algo = a;
    }

    fn value(&mut self, s: &SurfaceAdaptor, u: f64, v: f64) -> Result<Pnt> {
        self.nb_evals.0 += 1;
        Ok(s.value(u, v)?)
    }

    /// GetGridPoints
    fn get_grid_points(&mut self, s: &SurfaceAdaptor) -> Result<()> {
        let ty = s.get_type()?;
        if ty == SurfaceType::OffsetSurface {
            let b = s.basis_surface()?;
            self.get_grid_points(&b)?;
        } else if ty == SurfaceType::BSplineSurface {
            let bs = s.bspline()?;
            let (us, vs) = (bs.u_knots().to_vec(), bs.v_knots().to_vec());
            self.uparams = fill_params(&us, bs.u_degree(), self.umin, self.usup, self.usample);
            self.vparams = fill_params(&vs, bs.v_degree(), self.vmin, self.vsup, self.vsample);
        } else if ty == SurfaceType::BezierSurface {
            let bz = s.bezier()?;
            let (uk, vk) = (bz.u_knots(), bz.v_knots());
            self.uparams = fill_params(&uk, bz.u_degree(), self.umin, self.usup, self.usample);
            self.vparams = fill_params(&vk, bz.v_degree(), self.vmin, self.vsup, self.vsample);
        } else if ty == SurfaceType::SurfaceOfRevolution || ty == SurfaceType::SurfaceOfExtrusion {
            let c: CurveAdaptor = s.basis_curve()?;
            let mut knots: Option<(Vec<f64>, i32)> = None;
            if c.get_type() == CurveType::BSplineCurve {
                let b = c.bspline()?;
                knots = Some((b.knots().to_vec(), b.degree()));
            }
            if c.get_type() == CurveType::BezierCurve {
                let b = c.bezier()?;
                knots = Some((vec![b.first_parameter(), b.last_parameter()], b.degree()));
            }
            let Some((k, deg)) = knots else {
                return Ok(());
            };
            if ty == SurfaceType::SurfaceOfRevolution {
                self.vparams = fill_params(&k, deg, self.vmin, self.vsup, self.vsample);
            } else {
                self.uparams = fill_params(&k, deg, self.umin, self.usup, self.usample);
            }
        }
        if let Some(u) = &self.uparams {
            self.usample = u.len() as i32;
        }
        if let Some(v) = &self.vparams {
            self.vsample = v.len() as i32;
        }
        Ok(())
    }

    /// BuildGrid
    fn build_grid(&mut self, s: &SurfaceAdaptor, point: &Pnt, sc: &mut MinScratch) -> Result<()> {
        if !self.init {
            self.get_grid_points(s)?;
            if self.uparams.is_none() {
                self.uparams = Some(uniform(self.umin, self.usup, self.usample));
            }
            if self.vparams.is_none() {
                self.vparams = Some(uniform(self.vmin, self.vsup, self.vsample));
            }
            let (nu, nv) = (self.usample, self.vsample);
            let grid = grid_eval::surface_grid(s, self.uparams.as_ref().unwrap(), self.vparams.as_ref().unwrap())?;
            if grid.is_empty() {
                // as OCCT's arrays are here: the points sized and never filled, the others never sized
                *sc = MinScratch::default();
                sc.points.resize(0, nu + 1, 0, nv + 1);
                return Ok(());
            }
            self.grid_pts.clear();
            self.grid_pts.reserve_exact((nu * nv) as usize);
            for nou in 1..=nu {
                for nov in 1..=nv {
                    self.grid_pts.push(grid.value(nou as usize, nov as usize));
                }
            }
            self.init = true;
        }
        let (nu, nv) = (self.usample, self.vsample);
        let MinScratch {
            points,
            face_params,
            uedge_params,
            vedge_params,
        } = sc;
        {
            // each node as OCCT's grid holds it, with its square distance to this query's point
            points.reshape(0, nu + 1, 0, nv + 1);
            let border = POnSurfParams {
                sqr_distance: -1.,
                ..POnSurfParams::default()
            };
            for nov in 0..=nv + 1 {
                *points.at_mut(0, nov) = border;
                *points.at_mut(nu + 1, nov) = border;
            }
            let (up, vp) = (
                self.uparams.as_ref().unwrap(),
                self.vparams.as_ref().unwrap(),
            );
            let mut node = self.grid_pts.iter();
            for nou in 1..=nu {
                *points.at_mut(nou, 0) = border;
                *points.at_mut(nou, nv + 1) = border;
                for nov in 1..=nv {
                    let mut a = POnSurfParams::new(
                        up[(nou - 1) as usize],
                        vp[(nov - 1) as usize],
                        *node.next().unwrap(),
                    );
                    a.element_type = ElementType::Node;
                    a.index_u = nou;
                    a.index_v = nov;
                    a.sqr_distance = point.square_distance(&a.value());
                    *points.at_mut(nou, nov) = a;
                }
            }
        }
        if self.flag == ExtFlag::Min || self.flag == ExtFlag::MinMax {
            face_params.reshape(0, nu, 0, nv);
            uedge_params.reshape(1, nu - 1, 1, nv);
            vedge_params.reshape(1, nu, 1, nv - 1);
            let diff_tol = self.tolu + self.tolv;
            let pts = &*points;
            let uedges = uedge_params;
            let vedges = vedge_params;
            let nb_evals = &mut self.nb_evals.0;
            for nou in 1..=nu {
                for nov in 1..=nv {
                    let p0 = pts.at(nou, nov);
                    let p0_val = p0.value();
                    let p0_d2 = p0.sqr_distance;
                    if nou < nu {
                        let p1 = pts.at(nou + 1, nov);
                        let p1_val = p1.value();
                        let sqr_dist01 = p0_val.square_distance(&p1_val);
                        let dst = uedges.at_mut(nou, nov);
                        if sqr_dist01 <= diff_tol {
                            *dst = *p0;
                        } else if (p0_d2 - p1.sqr_distance).abs() >= sqr_dist01 - diff_tol {
                            *dst = if p0_d2 > p1.sqr_distance { *p1 } else { *p0 };
                        } else {
                            let pop = point.xyz().subtracted(p0_val.xyz());
                            let pop1 = p1_val.xyz().subtracted(p0_val.xyz());
                            let ratio = pop.dot(pop1) / sqr_dist01;
                            let upar = p0.u + ratio * (p1.u - p0.u);
                            let vpar = p0.v;
                            *nb_evals += 1;
                            let mut g = POnSurfParams::new(upar, vpar, s.value(upar, vpar)?);
                            g.element_type = ElementType::UIsoEdge;
                            g.sqr_distance = point.square_distance(&g.value());
                            g.index_u = p0.index_u;
                            g.index_v = p0.index_v;
                            *dst = g;
                        }
                    }
                    if nov < nv {
                        let p1 = pts.at(nou, nov + 1);
                        let p1_val = p1.value();
                        let sqr_dist01 = p0_val.square_distance(&p1_val);
                        let dst = vedges.at_mut(nou, nov);
                        if sqr_dist01 <= diff_tol {
                            *dst = *p0;
                        } else if (p0_d2 - p1.sqr_distance).abs() >= sqr_dist01 - diff_tol {
                            *dst = if p0_d2 > p1.sqr_distance { *p1 } else { *p0 };
                        } else {
                            let pop = point.xyz().subtracted(p0_val.xyz());
                            let pop1 = p1_val.xyz().subtracted(p0_val.xyz());
                            let ratio = pop.dot(pop1) / sqr_dist01;
                            let upar = p0.u;
                            let vpar = p0.v + ratio * (p1.v - p0.v);
                            *nb_evals += 1;
                            let mut g = POnSurfParams::new(upar, vpar, s.value(upar, vpar)?);
                            g.element_type = ElementType::VIsoEdge;
                            g.sqr_distance = point.square_distance(&g.value());
                            g.index_u = p0.index_u;
                            g.index_v = p0.index_v;
                            *dst = g;
                        }
                    }
                }
            }
            let faces = &mut *face_params;
            for nou in 1..nu {
                for nov in 1..nv {
                    let ue0 = uedges.at(nou, nov);
                    let ue1 = uedges.at(nou, nov + 1);
                    let ve0 = vedges.at(nou, nov);
                    let ve1 = vedges.at(nou + 1, nov);
                    let mut sqr_dist01 = ue0.value().square_distance(&ue1.value());
                    let mut diff_dist = (ue0.sqr_distance - ue1.sqr_distance).abs();
                    let mut is_out = false;
                    if diff_dist >= sqr_dist01 - diff_tol {
                        is_out = true;
                    } else {
                        sqr_dist01 = ve0.value().square_distance(&ve1.value());
                        diff_dist = (ve0.sqr_distance - ve1.sqr_distance).abs();
                        if diff_dist >= sqr_dist01 - diff_tol {
                            is_out = true;
                        }
                    }
                    if is_out {
                        let uemin = if ue0.sqr_distance < ue1.sqr_distance { ue0 } else { ue1 };
                        let vemin = if ve0.sqr_distance < ve1.sqr_distance { ve0 } else { ve1 };
                        let emin = if uemin.sqr_distance < vemin.sqr_distance { uemin } else { vemin };
                        *faces.at_mut(nou, nov) = *emin;
                    } else {
                        let upar = 0.5 * (ue0.u + ue1.u);
                        let vpar = 0.5 * (ve0.v + ve1.v);
                        *nb_evals += 1;
                        let mut a = POnSurfParams::new(upar, vpar, s.value(upar, vpar)?);
                        a.element_type = ElementType::Face;
                        a.sqr_distance = point.square_distance(&a.value());
                        a.index_u = nou;
                        a.index_v = nov;
                        *faces.at_mut(nou, nov) = a;
                    }
                }
            }
            // the border as a fresh array holds it: never filled, at an infinite distance
            let border = POnSurfParams {
                sqr_distance: f64::MAX,
                ..POnSurfParams::default()
            };
            for nov in 0..=nv {
                *face_params.at_mut(0, nov) = border;
                *face_params.at_mut(nu, nov) = border;
            }
            for nou in 1..nu {
                *face_params.at_mut(nou, 0) = border;
                *face_params.at_mut(nou, nv) = border;
            }
        }
        Ok(())
    }

    /// BuildTree
    fn build_tree(&mut self, s: &SurfaceAdaptor) -> Result<()> {
        if self.tree.is_some() {
            return Ok(());
        }
        if s.get_type()? == SurfaceType::BSplineSurface {
            let bs = s.bspline()?;
            let uv = bs.u_degree() * bs.nb_u_knots();
            let vv = bs.v_degree() * bs.nb_v_knots();
            if uv > self.usample {
                self.usample = uv.min(300);
            }
            if vv > self.vsample {
                self.vsample = vv.min(300);
            }
        }
        let (mut nu, mut nv) = (self.usample, self.vsample);
        self.correct_nb_samples(s, &mut nu, &mut nv)?;
        self.usample = nu;
        self.vsample = nv;
        let up = uniform(self.umin, self.usup, self.usample);
        let vp = uniform(self.vmin, self.vsup, self.vsample);
        let mut tree = UBTree::default();
        let mut filler = UBTreeFiller::default();
        self.spheres = vec![BndSphere::default(); (self.usample * self.vsample + 1) as usize];
        let grid = grid_eval::surface_grid(s, &up, &vp)?;
        let mut i = 0;
        for nou in 1..=self.usample {
            for nov in 1..=self.vsample {
                let p1 = grid.value(nou as usize, nov as usize);
                let sph = BndSphere::new(p1.xyz(), 0.0, nou, nov);
                filler.add(i, sph);
                self.spheres[i as usize] = sph;
                i += 1;
            }
        }
        filler.fill(&mut tree);
        self.uparams = Some(up);
        self.vparams = Some(vp);
        self.tree = Some(tree);
        Ok(())
    }

    /// CorrectNbSamples (only the V count changes).
    fn correct_nb_samples(&mut self, s: &SurfaceAdaptor, nbu: &mut i32, nbv: &mut i32) -> Result<()> {
        let (u1, u2, v1, v2) = (self.umin, self.usup, self.vmin, self.vsup);
        let min_len = 1.0e-3;
        let nbp = 23.min(*nbv);
        let mut len_u1 = self.length_of_iso(s, true, v1, v2, nbp, u1)?;
        if len_u1 <= min_len {
            let l = self.length_of_iso(s, true, v1, v2, nbp, 0.7 * u1 + 0.3 * u2)?;
            len_u1 = l.max(len_u1);
        }
        let mut len_u2 = self.length_of_iso(s, true, v1, v2, nbp, u2)?;
        if len_u2 <= min_len {
            let l = self.length_of_iso(s, true, v1, v2, nbp, 0.3 * u1 + 0.7 * u2)?;
            len_u2 = l.max(len_u2);
        }
        let nbp = 23.min(*nbv);
        let mut len_v1 = self.length_of_iso(s, false, u1, u2, nbp, v1)?;
        if len_v1 <= min_len {
            let l = self.length_of_iso(s, false, u1, u2, nbp, 0.7 * v1 + 0.3 * v2)?;
            len_v1 = l.max(len_v1);
        }
        let mut len_v2 = self.length_of_iso(s, false, u1, u2, nbp, v2)?;
        if len_v2 <= min_len {
            let l = self.length_of_iso(s, false, u1, u2, nbp, 0.3 * v1 + 0.7 * v2)?;
            len_v2 = l.max(len_v2);
        }
        let step_v1 = len_u1 / *nbv as f64;
        let step_v2 = len_u2 / *nbv as f64;
        let step_u1 = len_v1 / *nbu as f64;
        let step_u2 = len_v2 / *nbu as f64;
        let max_step_v = step_v1.max(step_v2);
        let max_step_u = step_u1.max(step_u2);
        let ratio = max_step_v / max_step_u;
        if ratio > 10. {
            let mult = ratio.ln() as i32;
            if mult > 1 {
                *nbv *= mult;
            }
        } else if ratio < 0.1 {
            let mult = (-ratio.ln()) as i32;
            if mult > 1 {
                *nbv *= mult;
            }
        }
        Ok(())
    }

    /// LengthOfIso (`iso_u`: GeomAbs_IsoU).
    fn length_of_iso(&mut self, s: &SurfaceAdaptor, iso_u: bool, par1: f64, par2: f64, nb: i32, par: f64) -> Result<f64> {
        let mut len = 0.;
        let dpar = (par2 - par1) / (nb - 1) as f64;
        let mut apar = par1 + dpar;
        let mut p1 = if iso_u { self.value(s, par, par1)? } else { self.value(s, par1, par)? };
        for _ in 2..=nb {
            let p2 = if iso_u { self.value(s, par, apar)? } else { self.value(s, apar, par)? };
            len += p1.distance(&p2);
            p1 = p2;
            apar += dpar;
        }
        Ok(len)
    }

    /// FindSolution using a pre-allocated solver and bound vectors.
    #[inline]
    fn find_solution_with(
        &mut self,
        f: &mut FuncPSNorm<'_>,
        root: &mut Option<FunctionSetRoot>,
        inf: &Vector,
        sup: &Vector,
        u: f64,
        v: f64,
    ) -> Result<()> {
        let mut uv = Vector::new(1, 2);
        uv[1] = u;
        uv[2] = v;
        let r = root.get_or_insert_with(|| {
            let mut tol = Vector::new(1, 2);
            tol[1] = self.tolu;
            tol[2] = self.tolv;
            FunctionSetRoot::with_tolerance(f, &tol, 100)
        });
        r.perform_bounded(f, &uv, inf, sup, false);
        if let Some(e) = f.err.take() {
            return Err(e);
        }
        self.done = true;
        Ok(())
    }

    /// FindSolution
    fn find_solution(&mut self, f: &mut FuncPSNorm<'_>, params: &POnSurfParams) -> Result<()> {
        let mut inf = Vector::new(1, 2);
        let mut sup = Vector::new(1, 2);
        inf[1] = self.umin;
        inf[2] = self.vmin;
        sup[1] = self.usup;
        sup[2] = self.vsup;
        let mut root = None;
        self.find_solution_with(f, &mut root, &inf, &sup, params.u, params.v)
    }

    /// Perform(P)
    pub fn perform(&mut self, s: &SurfaceAdaptor, p: &Pnt) -> Result<()> {
        self.done = false;
        let mut f = FuncPSNorm::new(*p, s);
        // taken from the thread and put back, so that a query inside this one (none today)
        // would only make arrays of its own
        let mut sc = MIN_SCRATCH.with(std::cell::Cell::take);
        let r = self.perform_inner(s, p, &mut f, &mut sc);
        MIN_SCRATCH.with(|c| c.set(sc));
        self.nb_evals.1 += f.nb_d1;
        self.nb_evals.2 += f.nb_d2;
        self.sq_dist = std::mem::take(&mut f.sq_dist);
        self.sols = std::mem::take(&mut f.points);
        r
    }

    fn perform_inner(
        &mut self,
        s: &SurfaceAdaptor,
        p: &Pnt,
        f: &mut FuncPSNorm<'_>,
        sc: &mut MinScratch,
    ) -> Result<()> {
        if self.algo == ExtAlgo::Grad {
            self.build_grid(s, p, sc)?;
            let (nu, nv) = (self.usample, self.vsample);
            let mut inf = Vector::new(1, 2);
            let mut sup = Vector::new(1, 2);
            inf[1] = self.umin;
            inf[2] = self.vmin;
            sup[1] = self.usup;
            sup[2] = self.vsup;
            let mut root: Option<FunctionSetRoot> = None;
            if self.flag == ExtFlag::Min || self.flag == ExtFlag::MinMax {
                for nou in 1..nu {
                    for nov in 1..nv {
                        let a = sc.face_params.at(nou, nov);
                        let mut is_min = false;
                        let et = a.element_type;
                        if et == ElementType::Face {
                            is_min = true;
                        } else {
                            let (iu, iv) = (a.index_u, a.index_v);
                            if et == ElementType::UIsoEdge {
                                is_min = iv == 1 || iv == nv;
                            } else if et == ElementType::VIsoEdge {
                                is_min = iu == 1 || iu == nu;
                            } else if et == ElementType::Node {
                                is_min = (iu == 1 || iu == nu) && (iv == 1 || iv == nv);
                            }
                            if !is_min {
                                if et == ElementType::UIsoEdge || (et == ElementType::Node && (iu == 1 || iu == nu)) {
                                    let down = sc.face_params.at(nou, nov - 1);
                                    if down.element_type == et {
                                        is_min = iu == down.index_u && iv == down.index_v;
                                    }
                                } else if et == ElementType::VIsoEdge || (et == ElementType::Node && (iv == 1 || iv == nv)) {
                                    let right = sc.face_params.at(nou - 1, nov);
                                    if right.element_type == et {
                                        is_min = iu == right.index_u && iv == right.index_v;
                                    }
                                } else if iu == nou && iv == nov {
                                    let o0 = sc.face_params.at(nou, nov - 1);
                                    let o1 = sc.face_params.at(nou - 1, nov - 1);
                                    let o2 = sc.face_params.at(nou - 1, nov);
                                    is_min = o0.element_type == ElementType::Node
                                        && iu == o0.index_u
                                        && iv == o0.index_v
                                        && o1.element_type == ElementType::Node
                                        && iu == o1.index_u
                                        && iv == o1.index_v
                                        && o2.element_type == ElementType::Node
                                        && iu == o2.index_u
                                        && iv == o2.index_v;
                                }
                            }
                        }
                        if is_min {
                            let (au, av) = (a.u, a.v);
                            self.find_solution_with(f, &mut root, &inf, &sup, au, av)?;
                        }
                    }
                }
            }
            if self.flag == ExtFlag::Max || self.flag == ExtFlag::MinMax {
                for nou in 1..=nu {
                    for nov in 1..=nv {
                        let pt = sc.points.at(nou, nov);
                        let d = pt.sqr_distance;
                        let n = |du: i32, dv: i32| sc.points.at(nou + du, nov + dv).sqr_distance;
                        if n(-1, -1) <= d
                            && n(-1, 0) <= d
                            && n(-1, 1) <= d
                            && n(0, -1) <= d
                            && n(0, 1) <= d
                            && n(1, -1) <= d
                            && n(1, 0) <= d
                            && n(1, 1) <= d
                        {
                            let (au, av) = (pt.u, pt.v);
                            self.find_solution_with(f, &mut root, &inf, &sup, au, av)?;
                        }
                    }
                }
            }
        } else {
            self.build_tree(s)?;
            if self.flag == ExtFlag::Min || self.flag == ExtFlag::MinMax {
                let mut sel = SphereSelector { spheres: &self.spheres, sol: self.spheres[0], p: p.xyz(), dist: f64::MAX, max: false };
                self.tree.as_ref().unwrap().select(&mut sel);
                let sph = sel.sol;
                self.solution_from_sphere(s, f, p, &sph)?;
            }
            if self.flag == ExtFlag::Max || self.flag == ExtFlag::MinMax {
                let mut sel = SphereSelector { spheres: &self.spheres, sol: self.spheres[0], p: p.xyz(), dist: 0.0, max: true };
                self.tree.as_ref().unwrap().select(&mut sel);
                let sph = sel.sol;
                self.solution_from_sphere(s, f, p, &sph)?;
            }
        }
        Ok(())
    }

    fn solution_from_sphere(&mut self, s: &SurfaceAdaptor, f: &mut FuncPSNorm<'_>, p: &Pnt, sph: &BndSphere) -> Result<()> {
        let u = self.uparams.as_ref().unwrap()[(sph.u - 1) as usize];
        let v = self.vparams.as_ref().unwrap()[(sph.v - 1) as usize];
        let mut a = POnSurfParams::new(u, v, self.value(s, u, v)?);
        a.sqr_distance = p.square_distance(&a.value());
        a.index_u = sph.u;
        a.index_v = sph.v;
        self.find_solution(f, &a)
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> Result<i32> {
        if !self.done {
            return Err(Error::NotDone("Extrema_GenExtPS::NbExt"));
        }
        Ok(self.sq_dist.len() as i32)
    }
    fn check(&self, n: i32) -> Result<usize> {
        if n < 1 || n > self.nb_ext()? {
            return Err(Error::OutOfRange("Extrema_GenExtPS"));
        }
        Ok(n as usize - 1)
    }
    pub fn square_distance(&self, n: i32) -> Result<f64> {
        Ok(self.sq_dist[self.check(n)?])
    }
    pub fn point(&self, n: i32) -> Result<POnSurf> {
        Ok(self.sols[self.check(n)?])
    }
}

/// The uniform grid of BuildGrid / BuildTree (accumulated steps, as OCCT does).
fn uniform(min: f64, sup: f64, n: i32) -> Vec<f64> {
    let mut pas = sup - min;
    let mut p0 = pas / n as f64 / 100.;
    pas = (pas - p0) / (n - 1) as f64;
    p0 = p0 / 2. + min;
    let mut out = Vec::with_capacity(n as usize);
    let mut x = p0;
    for _ in 0..n {
        out.push(x);
        x += pas;
    }
    out
}

/// fillParams: parameters following the knots (degree points per span); None when fewer than `sample`.
fn fill_params(knots: &[f64], degree: i32, par_min: f64, par_max: f64, sample: i32) -> Option<Vec<f64>> {
    let pc = precision::p_confusion();
    let k = |i: usize| knots[i - 1];
    let mut params = vec![par_min];
    let mut prev = par_min;
    let mut i = 1usize;
    while i < knots.len() && k(i) < par_max - pc {
        if k(i + 1) < par_min + pc {
            i += 1;
            continue;
        }
        let step = (k(i + 1) - k(i)) / degree.max(2) as f64;
        for kk in 1..=degree {
            let par = k(i) + kk as f64 * step;
            if par > par_max - pc {
                break;
            }
            if par > prev + pc {
                params.push(par);
                prev = par;
            }
        }
        i += 1;
    }
    params.push(par_max);
    if (params.len() as i32) < sample {
        return None;
    }
    Some(params)
}

/// Bnd_SphereUBTreeSelectorMin / Max.
struct SphereSelector<'a> {
    spheres: &'a [BndSphere],
    sol: BndSphere,
    p: XYZ,
    /// myMinDist (from RealLast) or myMaxDist (from 0).
    dist: f64,
    max: bool,
}

impl Selector<BndSphere> for SphereSelector<'_> {
    fn reject(&mut self, b: &BndSphere) -> bool {
        b.is_out_pnt(&self.p, &mut self.dist)
    }
    fn accept(&mut self, ind: i32) -> bool {
        let sph = self.spheres[ind as usize];
        let cur = sph.distance(&self.p);
        if !self.max {
            if cur < self.sol.distance(&self.p) {
                self.sol = sph;
                if cur < self.dist {
                    self.dist = cur;
                }
                return true;
            }
        } else if cur > self.sol.distance(&self.p) {
            self.sol = sph;
            if cur > self.dist {
                self.dist = cur;
            }
            return true;
        }
        false
    }
}
