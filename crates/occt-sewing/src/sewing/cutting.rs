//! Cutting: splitting the bounds at the nodes of other bounds that project on them (ProjectPointsOnCurve,
//! CreateCuttingNodes, CreateSections, findNMVertices).

use std::sync::Arc;

use occt_bnd::geom_bnd_lib;
use occt_bnd::BndBox;
use occt_brepbuilder2::extrema::ExtPC;
use occt_classify::ubtree::{Selector, UBTree, UBTreeFiller};
use occt_geom::{GeomAdaptorCurve, HCurve};
use occt_gp::{precision, Pnt};
use occt_topo::brep::tool as bt;
use occt_topo::brep::PointRepresentation;
use occt_topo::top_exp;
use occt_topo::top_tools::{IndexedDataMapOfShape, IndexedMapOfShape};
use occt_topo::topods::Iterator as TIter;
use occt_topo::{Builder, Edge, Location, Orientation, Shape, ShapeEnum};

use super::{bind, edge, face, find, vertex, List, Sewing};
use crate::Result;

/// BRepBuilderAPI_BndBoxTreeSelector: the objects whose box meets the current box.
#[derive(Default)]
pub struct BndBoxTreeSelector {
    bbox: BndBox,
    res_ind: Vec<i32>,
}

impl BndBoxTreeSelector {
    pub fn set_current(&mut self, b: BndBox) {
        self.bbox = b;
    }
    pub fn res_ind(&self) -> &[i32] {
        &self.res_ind
    }
    pub fn clear_res_list(&mut self) {
        self.res_ind.clear();
    }
}

impl Selector for BndBoxTreeSelector {
    fn reject(&self, b: &BndBox) -> bool {
        self.bbox.is_out(b)
    }
    fn accept(&mut self, obj: i32) -> occt_classify::Result<bool> {
        self.res_ind.push(obj);
        Ok(true)
    }
    fn stop(&self) -> bool {
        false
    }
}

/// The 3D curve of the edge with its location applied (a copy when the location is not the identity), with the
/// edge range: BRep_Tool::Curve(E, L, f, l) then Copy and Transform.
pub(crate) fn curve_located(e: &Edge) -> Result<(Option<HCurve>, f64, f64)> {
    let (c, loc, f, l) = bt::curve(e);
    match c {
        Some(c) if !loc.is_identity() => Ok((Some(Arc::new(c.transformed(loc.transformation())?)), f, l)),
        c => Ok((c, f, l)),
    }
}

/// findNMVertices: the INTERNAL and EXTERNAL vertices of the edge, with their parameters (their projections on the
/// 3D curve, or the nearer end). A vertex whose projection fails gets no parameter (as in OCCT, the two sequences
/// then fall out of step).
pub(crate) fn find_nm_vertices(e: &Edge, nm: &mut Vec<Shape>, pars: &mut Vec<f64>) -> Result<bool> {
    for v in TIter::new(e, false, true) {
        if matches!(v.orientation(), Orientation::Internal | Orientation::External) {
            nm.push(v.clone());
        }
    }
    let nb = nm.len();
    if nb == 0 {
        return Ok(false);
    }
    // BRep_Tool::Curve(E, f, l): the curve moved by its location.
    let (c3d, first, last) = bt::curve_transformed(e)?;
    let c3d = c3d.ok_or(crate::Error::NullObject("GeomAdaptor_Curve::Load"))?;
    let gac = GeomAdaptorCurve::new(&c3d)?;
    let mut proj = ExtPC::initialized(&gac, first, last, 1.0e-10)?;
    let pfirst = gac.value(first)?;
    let plast = gac.value(last)?;
    for v in nm.iter().take(nb) {
        let pt = bt::pnt(&vertex(v));
        let dist_f2 = pfirst.square_distance(&pt);
        let dist_l2 = plast.square_distance(&pt);
        let mut apar = if dist_f2 > dist_l2 { last } else { first };
        proj.perform(&pt)?;
        if proj.is_done() && proj.nb_ext()? > 0 {
            let mut dist2_min = dist_f2.min(dist_l2);
            let mut ind_min = 0;
            for ind in 1..=proj.nb_ext()? {
                let d = proj.square_distance(ind)?;
                if d < dist2_min {
                    ind_min = ind;
                    dist2_min = d;
                }
            }
            if ind_min != 0 {
                apar = proj.point(ind_min)?.u;
            }
            pars.push(apar);
        }
    }
    Ok(true)
}

impl Sewing {
    /// Cutting: for each bound with faces, the nodes whose box meets the bound's box are projected on its curve;
    /// those within the tolerance become cutting vertices and the bound is split into sections there.
    pub(crate) fn cutting(&mut self) -> Result<()> {
        let nb_vertices = self.vertex_node.extent();
        if nb_vertices == 0 {
            return Ok(());
        }
        let eps = self.tolerance * 0.5;
        let mut tree = UBTree::default();
        let mut filler = UBTreeFiller::default();
        let mut selector = BndBoxTreeSelector::default();
        for i in 1..=nb_vertices {
            let pt = bt::pnt(&vertex(self.vertex_node.find_key(i)));
            let mut bx = BndBox::default();
            bx.set(&pt);
            bx.enlarge(eps);
            filler.add(i as i32, bx);
        }
        filler.fill(&mut tree);

        for ib in 1..=self.bound_faces.extent() {
            let bound = edge(self.bound_faces.find_key(ib));
            if self.bound_faces.find_from_index(ib).is_empty() {
                continue;
            }
            let (c3d, first, last) = curve_located(&bound)?;
            let Some(c3d) = c3d else { continue };
            let mut list_sections: List = Vec::new();
            {
                let mut candidates = IndexedMapOfShape::new();
                let (v1, v2);
                {
                    let mut global = BndBox::default();
                    let adpt = GeomAdaptorCurve::with_bounds(&c3d, first, last)?;
                    geom_bnd_lib::add_curve(&adpt, self.tolerance, &mut global)?;
                    selector.set_current(global);
                    tree.select(&mut selector)?;
                    if selector.res_ind().is_empty() {
                        continue;
                    }
                    let vv = top_exp::vertices(&bound, false);
                    v1 = vv.0;
                    v2 = vv.1;
                    let node1 = find(&self.vertex_node, &v1, "NCollection_IndexedDataMap::FindFromKey")?.clone();
                    let node2 = find(&self.vertex_node, &v2, "NCollection_IndexedDataMap::FindFromKey")?.clone();
                    for &index in selector.res_ind() {
                        let node = self.vertex_node.find_from_index(index as usize);
                        if !node.is_same(&node1) && !node.is_same(&node2) {
                            candidates.add(self.vertex_node.find_key(index as usize));
                        }
                    }
                    selector.clear_res_list();
                }
                let nb_candidates = candidates.extent();
                if nb_candidates == 0 {
                    continue;
                }
                let arr_pnt: Vec<Pnt> = (1..=nb_candidates).map(|j| bt::pnt(&vertex(candidates.find_key(j)))).collect();
                let mut arr_dist = vec![0.0; nb_candidates];
                let mut arr_para = vec![0.0; nb_candidates];
                let mut arr_proj = vec![Pnt::default(); nb_candidates];
                self.project_points_on_curve(&arr_pnt, &c3d, first, last, &mut arr_dist, &mut arr_para, &mut arr_proj, true)?;
                let mut seq_node: Vec<Shape> = Vec::new();
                let mut seq_para: Vec<f64> = Vec::new();
                self.create_cutting_nodes(
                    &candidates,
                    &bound,
                    &v1.into(),
                    &v2.into(),
                    &arr_dist,
                    &arr_para,
                    &arr_proj,
                    &mut seq_node,
                    &mut seq_para,
                )?;
                if seq_para.is_empty() {
                    continue;
                }
                self.create_sections(&bound, &seq_node, &seq_para, &mut list_sections)?;
            }
            if list_sections.len() > 1 {
                for section in &list_sections {
                    for v in TIter::of(section) {
                        let mut v = v.clone();
                        if let Some(n) = self.vertex_node.seek(&v) {
                            v = n.clone();
                        }
                        match self.node_sections.change_seek(&v) {
                            Some(l) => l.push(section.clone()),
                            None => {
                                self.node_sections.add(&v, vec![section.clone()]);
                            }
                        }
                    }
                    bind(&mut self.section_bound, section, bound.as_shape().clone());
                }
                bind(&mut self.bound_sections, &bound, list_sections);
            }
        }
        Ok(())
    }

    /// ProjectPointsOnCurve: the distance, parameter and point of each point's projection on the curve (the nearer
    /// end when it is nearer than the projections, or when projecting fails); a distance of -1 for a point not
    /// projected (beyond the tolerance when the ends are considered).
    pub(crate) fn project_points_on_curve(
        &mut self,
        arr_pnt: &[Pnt],
        c3d: &HCurve,
        first: f64,
        last: f64,
        arr_dist: &mut [f64],
        arr_para: &mut [f64],
        arr_proj: &mut [Pnt],
        consider_ends: bool,
    ) -> Result<()> {
        for d in arr_dist.iter_mut() {
            *d = -1.0;
        }
        let gac = GeomAdaptorCurve::new(c3d)?;
        let mut proj = ExtPC::initialized(&gac, first, last, 1.0e-10)?;
        let pfirst = gac.value(first)?;
        let plast = gac.value(last)?;
        let find_ = 1usize;
        let lind = arr_pnt.len();
        for i1 in find_..=lind {
            let pt = arr_pnt[i1 - 1];
            let mut worktol = self.tolerance;
            let dist_f2 = pfirst.square_distance(&pt);
            let dist_l2 = plast.square_distance(&pt);
            let mut is_projected = false;
            let r: Result<()> = (|| {
                proj.perform(&pt)?;
                if proj.is_done() && proj.nb_ext()? > 0 {
                    let mut dist2_min = if consider_ends || i1 == find_ || i1 == lind {
                        dist_f2.min(dist_l2)
                    } else {
                        precision::infinite()
                    };
                    let mut ind_min = 0;
                    for ind in 1..=proj.nb_ext()? {
                        let d = proj.square_distance(ind)?;
                        if d < dist2_min {
                            ind_min = ind;
                            dist2_min = d;
                        }
                    }
                    if ind_min != 0 {
                        is_projected = true;
                        let mut param_proj = proj.point(ind_min)?.u;
                        let mut pt_proj = gac.value(param_proj)?;
                        let mut dist_proj2 = pt_proj.square_distance(&pt);
                        if !proj.is_min(ind_min)? && dist_f2.min(dist_l2) < dist2_min {
                            if dist_f2 < dist_l2 {
                                param_proj = first;
                                dist_proj2 = dist_f2;
                                pt_proj = pfirst;
                            } else {
                                param_proj = last;
                                dist_proj2 = dist_l2;
                                pt_proj = plast;
                            }
                        }
                        if dist_proj2 < worktol * worktol || !consider_ends {
                            arr_dist[i1 - 1] = dist_proj2.sqrt();
                            arr_para[i1 - 1] = param_proj;
                            arr_proj[i1 - 1] = pt_proj;
                        }
                    }
                }
                Ok(())
            })();
            if let Err(e) = r {
                self.swallow(e);
                worktol = self.min_tolerance;
            }
            if !is_projected && consider_ends && dist_f2.min(dist_l2) < worktol * worktol {
                if dist_f2 < dist_l2 {
                    arr_dist[i1 - 1] = dist_f2.sqrt();
                    arr_para[i1 - 1] = first;
                    arr_proj[i1 - 1] = pfirst;
                } else {
                    arr_dist[i1 - 1] = dist_l2.sqrt();
                    arr_para[i1 - 1] = last;
                    arr_proj[i1 - 1] = plast;
                }
            }
        }
        Ok(())
    }

    /// CreateCuttingNodes: the projected candidates, nearest first, become cutting vertices along the bound (or
    /// are bound to an end vertex or to a cutting vertex already there when close to it); fills myCuttingNode.
    pub(crate) fn create_cutting_nodes(
        &mut self,
        map_vert: &IndexedMapOfShape,
        bound: &Edge,
        vfirst: &Shape,
        vlast: &Shape,
        arr_dist: &[f64],
        arr_para: &[f64],
        arr_pnt: &[Pnt],
        seq_vert: &mut Vec<Shape>,
        seq_para: &mut Vec<f64>,
    ) -> Result<()> {
        let nb = map_vert.extent();
        let mut ordered: Vec<usize> = Vec::new();
        {
            let mut ordered_dist: Vec<f64> = Vec::new();
            for i in 1..=nb {
                let d = arr_dist[i - 1];
                if d < 0.0 {
                    continue;
                }
                let mut ins = false;
                let mut j = 0;
                while j < ordered.len() && !ins {
                    ins = d < ordered_dist[j];
                    if ins {
                        ordered.insert(j, i);
                        ordered_dist.insert(j, d);
                    }
                    j += 1;
                }
                if !ins {
                    ordered.push(i);
                    ordered_dist.push(d);
                }
            }
        }
        if ordered.is_empty() {
            return Ok(());
        }
        let b = Builder;
        let mut seq_dist: Vec<f64> = Vec::new();
        let mut seq_pnt: Vec<Pnt> = Vec::new();
        {
            let (c3d, first, last) = curve_located(bound)?;
            let c3d = c3d.ok_or(crate::Error::NullObject("GeomAdaptor_Curve::Load"))?;
            let gac = GeomAdaptorCurve::new(&c3d)?;
            seq_vert.insert(0, vfirst.clone());
            seq_vert.push(vlast.clone());
            seq_para.insert(0, first);
            seq_para.push(last);
            seq_dist.insert(0, -1.0);
            seq_dist.push(-1.0);
            seq_pnt.insert(0, gac.value(first)?);
            seq_pnt.push(gac.value(last)?);
        }
        let mut node_cutting: IndexedDataMapOfShape<Shape> = IndexedDataMapOfShape::new();
        for &index in &ordered {
            let dis_proj = arr_dist[index - 1];
            let pnt_proj = arr_pnt[index - 1];
            let node = find(&self.vertex_node, map_vert.find_key(index), "NCollection_IndexedDataMap::FindFromKey")?.clone();
            if node_cutting.contains(&node) {
                continue;
            }
            let mut index_min = 1;
            let mut dist_min = pnt_proj.distance(&seq_pnt[0]);
            for j in 2..=seq_pnt.len() {
                let d = pnt_proj.distance(&seq_pnt[j - 1]);
                if d < dist_min {
                    dist_min = d;
                    index_min = j;
                }
            }
            if dist_min <= (dis_proj * 0.1).max(self.min_tolerance) {
                let jdist = seq_dist[index_min - 1];
                if jdist < 0.0 {
                    seq_dist[index_min - 1] = dis_proj;
                    node_cutting.add(&node, seq_vert[index_min - 1].clone());
                } else {
                    node_cutting.add(&node, Shape::default());
                }
            } else {
                let cvertex: Shape = b.make_vertex(&pnt_proj, precision::confusion()).into();
                node_cutting.add(&node, cvertex.clone());
                let par_proj = arr_para[index - 1];
                for j in 2..=seq_para.len() {
                    if par_proj <= seq_para[j - 1] {
                        seq_vert.insert(j - 1, cvertex.clone());
                        seq_para.insert(j - 1, par_proj);
                        seq_dist.insert(j - 1, dis_proj);
                        seq_pnt.insert(j - 1, pnt_proj);
                        break;
                    }
                }
            }
        }
        for i in 1..=node_cutting.extent() {
            let mut cnode = node_cutting.find_from_index(i).clone();
            if cnode.is_null() {
                continue;
            }
            let node = node_cutting.find_key(i).clone();
            if let Some(n) = self.vertex_node.seek(&cnode) {
                cnode = n.clone();
            } else {
                bind(&mut self.cutting_node, &cnode, vec![node.clone()]);
            }
            match self.cutting_node.change_seek(&node) {
                Some(l) => l.push(cnode),
                None => {
                    self.cutting_node.add(&node, vec![cnode]);
                }
            }
        }
        seq_vert.remove(0);
        seq_vert.pop();
        seq_para.remove(0);
        seq_para.pop();
        Ok(())
    }

    /// CreateSections: the bound split at the cutting parameters into empty copies sharing its geometry, each with
    /// its range and a copy of every pcurve of the bound's faces (two on a seam).
    pub(crate) fn create_sections(&mut self, sec: &Edge, seq_node: &[Shape], seq_para: &[f64], list_edge: &mut List) -> Result<()> {
        let mut nm: Vec<Shape> = Vec::new();
        let mut nm_pars: Vec<f64> = Vec::new();
        find_nm_vertices(sec, &mut nm, &mut nm_pars)?;
        let b = Builder;
        let (first, last) = bt::range(sec);
        let len = seq_para.len() + 1;
        for i in 1..=len {
            let mut e: Shape = sec.as_shape().clone();
            e.empty_copy();
            let (par1, par2, v1, v2): (f64, f64, Shape, Shape) = if i == 1 {
                (first, seq_para[0], top_exp::first_vertex(sec, false).into(), seq_node[0].clone())
            } else if i == len {
                (seq_para[i - 2], last, seq_node[i - 2].clone(), top_exp::last_vertex(sec, false).into())
            } else {
                (seq_para[i - 2], seq_para[i - 1], seq_node[i - 2].clone(), seq_node[i - 1].clone())
            };
            let tmp = e.oriented(Orientation::Forward);
            b.add(&tmp, &v1.oriented(Orientation::Forward))?;
            b.add(&tmp, &v2.oriented(Orientation::Reversed))?;
            b.range(&edge(&tmp), par1, par2, false)?;
            let mut k = 0;
            while k < nm_pars.len() {
                let apar = nm_pars[k];
                if apar >= par1 && apar <= par2 {
                    b.add(&tmp, &nm[k])?;
                    nm.remove(k);
                    nm_pars.remove(k);
                } else {
                    k += 1;
                }
            }
            list_edge.push(e);
        }
        let list_faces = find(&self.bound_faces, sec, "NCollection_IndexedDataMap::FindFromKey")?.clone();
        if list_faces.is_empty() {
            return Ok(());
        }
        let tol_edge = bt::tolerance_edge(sec);
        for fs in &list_faces {
            let fac = face(fs);
            let (c2d, _, _, _) = bt::curve_on_surface(sec, &fac);
            let Some(c2d) = c2d else { continue };
            let mut c2d1 = None;
            let is_seam = bt::is_closed_on_face(sec, &fac);
            if is_seam {
                let (c, _, _, _) = bt::curve_on_surface(&sec.reversed(), &fac);
                let Some(c) = c else { continue };
                c2d1 = Some(c);
            }
            for es in list_edge.iter() {
                let e = edge(es);
                let c2d_new = Some(Arc::new((*c2d).clone()));
                let c2d1_new = c2d1.as_ref().map(|c: &occt_geom::geom2d::HCurve2d| Arc::new((**c).clone()));
                if !is_seam && c2d1_new.is_none() {
                    b.update_edge_pcurve_face(&e, c2d_new, &fac, tol_edge)?;
                } else {
                    let mut ori = e.orientation();
                    if fac.orientation() == Orientation::Reversed {
                        ori = ori.reverse();
                    }
                    if ori == Orientation::Forward {
                        b.update_edge_pcurves_face(&e, c2d_new, c2d1_new, &fac, tol_edge)?;
                    } else {
                        b.update_edge_pcurves_face(&e, c2d1_new, c2d_new, &fac, tol_edge)?;
                    }
                }
            }
        }
        Ok(())
    }
}

/// replaceNMVertices: the INTERNAL/EXTERNAL vertices of the new edge replaced by its end vertices when at its ends,
/// by new vertices on its curve otherwise (one per distinct parameter); the edge rebuilt when some were merged.
pub(crate) fn replace_nm_vertices(
    e: &Edge,
    v1: &Shape,
    v2: &Shape,
    reshape: &mut occt_brepbuilder2::reshape::ReShape,
) -> Result<()> {
    let mut nm: Vec<Shape> = Vec::new();
    let mut pars: Vec<f64> = Vec::new();
    if !find_nm_vertices(e, &mut nm, &mut pars)? {
        return Ok(());
    }
    let (c3d, loc, first, last) = bt::curve(e);
    let Some(c3d) = c3d else { return Ok(()) };
    let mut ed_vert: Vec<Shape> = Vec::new();
    let mut ed_params: Vec<f64> = Vec::new();
    let nb = pars.len();
    let new_vertex = |v: &Shape, apar: f64, c3d: &HCurve, loc: &Location| -> Shape {
        let nv = v.empty_copied();
        nv.tshape()
            .expect("vertex")
            .vertex_data_mut()
            .expect("BRep_TVertex")
            .points
            .push(PointRepresentation::OnCurve { parameter: apar, curve: Some(c3d.clone()), location: loc.clone() });
        nv
    };
    for i in 0..nb {
        let apar = pars[i];
        if (apar - first).abs() <= precision::p_confusion() {
            reshape.replace(&nm[i], v1);
            continue;
        }
        if (apar - last).abs() <= precision::p_confusion() {
            reshape.replace(&nm[i], v2);
            continue;
        }
        let av = nm[i].clone();
        let mut j = 0;
        let mut done = false;
        while j < ed_params.len() {
            let apar2 = ed_params[j];
            if (apar - apar2).abs() <= precision::p_confusion() {
                reshape.replace(&av, &ed_vert[j]);
                done = true;
                break;
            } else if apar < apar2 {
                let nv = new_vertex(&av, apar, &c3d, &loc);
                ed_vert.insert(j, nv.clone());
                ed_params.insert(j, apar);
                reshape.replace(&av, &nv);
                done = true;
                break;
            }
            j += 1;
        }
        if !done {
            let nv = new_vertex(&av, apar, &c3d, &loc);
            ed_vert.push(nv.clone());
            ed_params.push(apar);
            reshape.replace(&av, &nv);
        }
    }
    if ed_params.len() < nb {
        let mut ne = e.as_shape().empty_copied();
        let ori = e.orientation();
        ne.set_orientation(Orientation::Forward);
        let b = Builder;
        b.add(&ne, v1)?;
        b.add(&ne, v2)?;
        for v in &ed_vert {
            b.add(&ne, v)?;
        }
        ne.set_orientation(ori);
        reshape.replace(e, &ne);
    }
    let _ = ShapeEnum::Shape;
    Ok(())
}
