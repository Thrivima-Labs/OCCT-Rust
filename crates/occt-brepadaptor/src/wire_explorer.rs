//! BRepTools_WireExplorer: the edges of a wire in connection order.
//!
//! Port of BRepTools_WireExplorer.cxx (TKBRep). It lives here because BRepAdaptor_CompCurve walks wires with it.

use crate::brep::BRepAdaptorSurface;
use crate::error::{Error, Result};
use occt_geom::geom2d::GeomCurve2d;
use occt_geom::{GeomAdaptorSurface, SurfaceType};
use occt_gp::{gp, precision, Pnt2d, Vec2d};
use occt_topo::brep::tool as bt;
use occt_topo::top_exp;
use occt_topo::{
    Edge, Explorer, Face, IndexedDataMapOfShape, IndexedMapOfShape, MapOfShape, Orientation, Shape, ShapeEnum, Vertex,
    Wire,
};
use std::f64::consts::PI;

/// BRepTools_WireExplorer.
#[derive(Clone, Default)]
pub struct WireExplorer {
    map: IndexedDataMapOfShape<Vec<Shape>>,
    edge: Edge,
    vertex: Vertex,
    face: Face,
    doubles: MapOfShape,
    reverse: bool,
    tol_u: f64,
    tol_v: f64,
}

impl std::fmt::Debug for WireExplorer {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "WireExplorer({:?})", self.edge)
    }
}

impl WireExplorer {
    /// BRepTools_WireExplorer(W).
    pub fn new(w: &Wire) -> Result<WireExplorer> {
        let mut e = WireExplorer::default();
        e.init(w, &Face::default())?;
        Ok(e)
    }
    /// BRepTools_WireExplorer(W, F).
    pub fn with_face(w: &Wire, f: &Face) -> Result<WireExplorer> {
        let mut e = WireExplorer::default();
        e.init(w, f)?;
        Ok(e)
    }

    /// Init(W, F): on a cone or a B-spline/Bezier surface the UV box of the face sets the tolerances.
    pub fn init(&mut self, w: &Wire, f: &Face) -> Result<()> {
        self.edge = Edge::default();
        self.vertex = Vertex::default();
        self.map.clear();
        self.doubles.clear();
        if w.is_null() {
            return Ok(());
        }
        let (mut umin, mut umax, mut vmin, mut vmax) = (0.0, 0.0, 0.0, 0.0);
        if !f.is_null() {
            let t = BRepAdaptorSurface::new(f, false)?.surface().get_type();
            if matches!(t, SurfaceType::Cone | SurfaceType::BSplineSurface | SurfaceType::BezierSurface) {
                (umin, umax, vmin, vmax) = occt_bnd::brep_bnd_lib::uv_bounds(f)?;
            }
        }
        self.init_bounds(w, f, umin, umax, vmin, vmax)
    }

    /// Init(W, F, UMin, UMax, VMin, VMax).
    pub fn init_bounds(&mut self, w: &Wire, f: &Face, umin: f64, umax: f64, vmin: f64, vmax: f64) -> Result<()> {
        self.edge = Edge::default();
        self.vertex = Vertex::default();
        self.map.clear();
        self.doubles.clear();
        if w.is_null() {
            return Ok(());
        }
        self.face = f.clone();
        let mut df_vert_toler: f64 = 0.;
        self.reverse = false;
        if !self.face.is_null() {
            let (s, _) = bt::surface(&self.face);
            let s = s.ok_or(Error::NullObject("BRepTools_WireExplorer: face without surface"))?;
            let gas = GeomAdaptorSurface::new(&s)?;
            let mut ex = Explorer::find(w.as_shape(), ShapeEnum::Vertex);
            while ex.more() {
                let v = Vertex::from_shape_unchecked(ex.current().clone());
                df_vert_toler = bt::tolerance_vertex(&v).max(df_vert_toler);
                ex.next();
            }
            if df_vert_toler < precision::confusion() {
                let mut it = occt_topo::topods::Iterator::of(w.as_shape());
                while it.more() {
                    let e = Edge::from_shape_unchecked(it.value().clone());
                    df_vert_toler = bt::tolerance_edge(&e).max(df_vert_toler);
                    it.next();
                }
                if df_vert_toler < precision::confusion() {
                    return Ok(());
                }
            }
            self.tol_u = 2. * gas.u_resolution(df_vert_toler);
            self.tol_v = 2. * gas.v_resolution(df_vert_toler);
            if gas.get_type() == SurfaceType::Cone {
                let maxtol = 0.0005 * (umax - umin);
                let r = gas.d1(umin, vmin)?;
                let a = r.d1u.magnitude();
                let tol1 = if a <= precision::confusion() { maxtol } else { maxtol.min(df_vert_toler / a) };
                let r = gas.d1(umin, vmax)?;
                let a = r.d1u.magnitude();
                let tol2 = if a <= precision::confusion() { maxtol } else { maxtol.min(df_vert_toler / a) };
                self.tol_u = 2. * tol1.max(tol2);
            }
            if matches!(gas.get_type(), SurfaceType::BSplineSurface | SurfaceType::BezierSurface) {
                let mut max_tol = self.tol_u.max(self.tol_v);
                let r = gas.d1((umax - umin) / 2., (vmax - vmin) / 2.)?;
                let m = (r.d1u.dot(&r.d1u) + r.d1v.dot(&r.d1v)).sqrt();
                if m > gp::resolution() {
                    if m * max_tol / df_vert_toler < 1.5 {
                        max_tol = 1.5 * df_vert_toler / m;
                    }
                    self.tol_u = max_tol;
                    self.tol_v = max_tol;
                }
            }
            self.reverse = self.face.orientation() == Orientation::Reversed;
        }

        let mut vmap = IndexedMapOfShape::new();
        let mut inf_emap: Vec<Shape> = Vec::new();
        // V1 keeps the last edge's first vertex when no free FORWARD vertex is found below (as in OCCT).
        let mut v1 = Vertex::default();
        let mut it = occt_topo::topods::Iterator::of(w.as_shape());
        while it.more() {
            let e = Edge::from_shape_unchecked(it.value().clone());
            let eori = e.orientation();
            if eori == Orientation::Internal || eori == Orientation::External {
                it.next();
                continue;
            }
            let (a, b) = top_exp::vertices(&e, true);
            v1 = a;
            let mut v2 = b;
            if !v1.is_null() {
                let i = self.map.find_index(v1.as_shape());
                if i == 0 {
                    self.map.add(v1.as_shape(), vec![e.as_shape().clone()]);
                } else {
                    self.map.change_from_index(i).push(e.as_shape().clone());
                }
                v1.set_orientation(Orientation::Forward);
                let currsize = vmap.extent();
                let ind = vmap.add(v1.as_shape());
                if currsize >= ind {
                    vmap.remove_key(v1.as_shape());
                }
            }
            if !v2.is_null() {
                v2.set_orientation(Orientation::Reversed);
                let currsize = vmap.extent();
                let ind = vmap.add(v2.as_shape());
                if currsize >= ind {
                    vmap.remove_key(v2.as_shape());
                }
            }
            if v1.is_null() || v2.is_null() {
                let (af, al) = bt::range(&e);
                if eori == Orientation::Forward {
                    if af == -precision::infinite() && !inf_emap.iter().any(|s| s.is_same(e.as_shape())) {
                        inf_emap.push(e.as_shape().clone());
                    }
                } else if al == precision::infinite() && !inf_emap.iter().any(|s| s.is_same(e.as_shape())) {
                    inf_emap.push(e.as_shape().clone());
                }
            }
            it.next();
        }

        let mut emap = MapOfShape::new();
        let mut it2 = occt_topo::topods::Iterator::of(w.as_shape());
        while it2.more() {
            if !emap.add(it2.value()) {
                self.doubles.add(it2.value());
            }
            it2.next();
        }

        if !vmap.is_empty() {
            for ind in 1..=vmap.extent() {
                if vmap[ind].orientation() == Orientation::Forward {
                    v1 = Vertex::from_shape_unchecked(vmap[ind].clone());
                    break;
                }
            }
        } else {
            // NCollection_Map iteration order depends on addresses in OCCT; insertion order here.
            for s in &inf_emap {
                let e = Edge::from_shape_unchecked(s.clone());
                let ori = e.orientation();
                let (af, al) = bt::range(&e);
                if (ori == Orientation::Forward && af == -precision::infinite())
                    || (ori == Orientation::Reversed && al == precision::infinite())
                {
                    self.edge = e;
                    self.vertex = Vertex::default();
                    return Ok(());
                }
            }
            let mut it = occt_topo::topods::Iterator::of(w.as_shape());
            while it.more() {
                let e = Edge::from_shape_unchecked(it.value().clone());
                let eori = e.orientation();
                if eori == Orientation::Internal || eori == Orientation::External {
                    it.next();
                    continue;
                }
                v1 = top_exp::vertices(&e, true).0;
                break;
            }
        }
        if v1.is_null() {
            return Ok(());
        }
        let i = self.map.find_index(v1.as_shape());
        if i == 0 {
            return Ok(());
        }
        let l = self.map.change_from_index(i);
        if l.is_empty() {
            return Err(Error::NoSuchObject("NCollection_List::First"));
        }
        self.edge = Edge::from_shape_unchecked(l.remove(0));
        self.vertex = top_exp::first_vertex(&self.edge, true);
        Ok(())
    }

    pub fn more(&self) -> bool {
        !self.edge.is_null()
    }

    /// Next.
    pub fn next(&mut self) -> Result<()> {
        self.vertex = top_exp::last_vertex(&self.edge, true);
        if self.vertex.is_null() {
            self.edge = Edge::default();
            return Ok(());
        }
        let idx = self.map.find_index(self.vertex.as_shape());
        if idx == 0 {
            self.edge = Edge::default();
            return Ok(());
        }
        let n = self.map.find_from_index(idx).len();
        if n == 0 {
            self.edge = Edge::default();
        } else if n == 1 {
            let next_edge = Edge::from_shape_unchecked(self.map.find_from_index(idx)[0].clone());
            let (av1, av2) = top_exp::vertices(&next_edge, true);
            if !av1.is_same(self.vertex.as_shape()) {
                self.edge = Edge::default();
                return Ok(());
            }
            if !self.face.is_null() && av1.is_same(av2.as_shape()) {
                let (prev_pc, p11, p12, _) = bt::curve_on_surface(&self.edge, &self.face);
                let (next_pc, p21, p22, _) = bt::curve_on_surface(&next_edge, &self.face);
                let (Some(prev_pc), Some(next_pc)) = (prev_pc, next_pc) else {
                    self.edge = Edge::default();
                    return Ok(());
                };
                let prev_par = if self.edge.orientation() == Orientation::Forward { p12 } else { p11 };
                let (nf, nl) = if next_edge.orientation() == Orientation::Forward { (p21, p22) } else { (p22, p21) };
                let pprev = prev_pc.value(prev_par)?;
                let pnf = next_pc.value(nf)?;
                let pnl = next_pc.value(nl)?;
                if pprev.square_distance(&pnf) > pprev.square_distance(&pnl) {
                    self.edge = Edge::default();
                    return Ok(());
                }
            }
            self.edge = next_edge;
            self.map.change_from_index(idx).clear();
        } else if self.face.is_null() {
            let l = self.map.change_from_index(idx);
            if let Some(e) = select_degenerated(l, &self.edge) {
                self.edge = e;
                return Ok(());
            }
            if let Some(e) = select_double(&self.doubles, l, &self.edge) {
                self.edge = e;
                return Ok(());
            }
            let mut found = None;
            for (k, s) in l.iter().enumerate() {
                if !s.is_same(self.edge.as_shape()) {
                    found = Some(k);
                    break;
                }
            }
            match found {
                Some(k) => self.edge = Edge::from_shape_unchecked(l.remove(k)),
                None => self.edge = Edge::default(),
            }
        } else {
            self.next_on_face(idx)?;
        }
        Ok(())
    }

    /// The face branch of Next with several candidate edges: the one leaving at the smallest angle.
    fn next_on_face(&mut self, idx: usize) -> Result<()> {
        let (pc, df_fpar, df_lpar, _) = bt::curve_on_surface(&self.edge, &self.face);
        let Some(pc) = pc else {
            self.edge = Edge::default();
            return Ok(());
        };
        let pref = if self.edge.orientation() == Orientation::Reversed {
            pc.value(df_fpar)?
        } else {
            pc.value(df_lpar)?
        };
        let isrevese = self.edge.orientation() == Orientation::Reversed;
        let df_mpar = get_next_param_on_pc(&pc, &pref, df_fpar, df_lpar, self.tol_u, self.tol_v, isrevese)?;
        let prefm = pc.value(df_mpar)?;
        let e_ref_dir = Vec2d::from_points(&pref, &prefm);
        if e_ref_dir.square_magnitude() < gp::resolution() {
            self.edge = Edge::default();
            return Ok(());
        }
        let l = self.map.find_from_index(idx).clone();
        let mut k_min = 0usize;
        let mut is_degenerated = true;
        let mut dmin = f64::MAX;
        let mut df_min_angle = 3.0 * PI;
        let mut df_cur_angle = 3.0 * PI;
        for _ in 0..2 {
            for (k0, s) in l.iter().enumerate() {
                let k = k0 + 1;
                let e = Edge::from_shape_unchecked(s.clone());
                if e.is_same(self.edge.as_shape()) {
                    continue;
                }
                let (av1, av2) = top_exp::vertices(&e, true);
                if av1.is_null() || av2.is_null() {
                    continue;
                }
                let (epc, ff, ll, _) = bt::curve_on_surface(&e, &self.face);
                let Some(epc) = epc else { continue };
                if av1.is_same(av2.as_shape()) == is_degenerated {
                    let peb = if e.orientation() == Orientation::Reversed { epc.value(ll)? } else { epc.value(ff)? };
                    if (ll - ff).abs() > precision::p_confusion() {
                        let isrev = e.orientation() != Orientation::Reversed;
                        let epm = get_next_param_on_pc(&epc, &peb, ff, ll, self.tol_u, self.tol_v, isrev)?;
                        let mut pee = epc.value(epm)?;
                        if peb.square_distance(&pee) <= gp::resolution() {
                            let r = epc.d1(epm)?;
                            pee = if e.orientation() == Orientation::Reversed {
                                Pnt2d(peb.xy() - r.d1.xy())
                            } else {
                                Pnt2d(peb.xy() + r.d1.xy())
                            };
                            if peb.square_distance(&pee) <= gp::resolution() {
                                continue;
                            }
                        }
                        let edir = Vec2d::from_points(&peb, &pee);
                        df_cur_angle = edir.angle(&e_ref_dir)?.abs();
                    }
                    if df_cur_angle <= df_min_angle {
                        let mut d = pref.square_distance(&peb);
                        if d <= precision::p_confusion() {
                            d = 0.;
                        }
                        if (peb.x() - pref.x()).abs() < self.tol_u
                            && (peb.y() - pref.y()).abs() < self.tol_v
                            && d <= dmin
                        {
                            df_min_angle = df_cur_angle;
                            k_min = k;
                            dmin = d;
                        }
                    }
                }
            }
            if k_min == 0 {
                is_degenerated = false;
                dmin = f64::MAX;
            } else {
                break;
            }
        }
        if k_min == 0 {
            self.edge = Edge::default();
            return Ok(());
        }
        let l = self.map.change_from_index(idx);
        self.edge = Edge::from_shape_unchecked(l.remove(k_min - 1));
        Ok(())
    }

    /// Current().
    pub fn current(&self) -> &Edge {
        &self.edge
    }
    /// CurrentVertex().
    pub fn current_vertex(&self) -> &Vertex {
        &self.vertex
    }
    /// Orientation(): the orientation of the current vertex in the current edge.
    pub fn orientation(&self) -> Result<Orientation> {
        if self.vertex.is_null() && !self.edge.is_null() {
            return Ok(Orientation::Forward);
        }
        let mut it = occt_topo::topods::Iterator::new(self.edge.as_shape(), false, true);
        while it.more() {
            if self.vertex.is_same(it.value()) {
                return Ok(it.value().orientation());
            }
            it.next();
        }
        Err(Error::NoSuchObject("BRepTools_WireExplorer::Orientation"))
    }
}

fn select_double(doubles: &MapOfShape, l: &mut Vec<Shape>, e: &Edge) -> Option<Edge> {
    for k in 0..l.len() {
        let ce = &l[k];
        if doubles.contains(ce) && !e.is_same(ce) {
            return Some(Edge::from_shape_unchecked(l.remove(k)));
        }
    }
    None
}

fn select_degenerated(l: &mut Vec<Shape>, e: &Edge) -> Option<Edge> {
    for k in 0..l.len() {
        if !l[k].is_same(e.as_shape()) {
            let c = Edge::from_shape_unchecked(l[k].clone());
            if bt::degenerated(&c) {
                l.remove(k);
                return Some(c);
            }
        }
    }
    None
}

fn get_next_param_on_pc(
    pc: &occt_geom::geom2d::HCurve2d,
    pref: &Pnt2d,
    fp: f64,
    lp: f64,
    tol_u: f64,
    tol_v: f64,
    reverse: bool,
) -> Result<f64> {
    let mut result = if reverse { fp } else { lp };
    let dp = (lp - fp).abs() / 1000.;
    if reverse {
        let mut start = fp;
        let mut found = false;
        while !found && start < lp {
            start += dp;
            let p = pc.value(start)?;
            if (pref.x() - p.x()).abs() < tol_u && (pref.y() - p.y()).abs() < tol_v {
                continue;
            }
            result = start;
            found = true;
        }
        if !found {
            result = lp;
        }
        if result > lp {
            result = lp;
        }
    } else {
        let mut start = lp;
        let mut found = false;
        while !found && start > fp {
            start -= dp;
            let p = pc.value(start)?;
            if (pref.x() - p.x()).abs() < tol_u && (pref.y() - p.y()).abs() < tol_v {
                continue;
            }
            result = start;
            found = true;
        }
        if !found {
            result = fp;
        }
        if result < fp {
            result = fp;
        }
    }
    Ok(result)
}
