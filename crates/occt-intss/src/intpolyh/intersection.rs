//! Port of IntPolyh_Intersection (IntPolyh_Intersection.hxx/.cxx): the polyhedral intersection of two
//! surfaces that IntPatch_PrmPrmIntersection uses for its start points. A standard pass on the sampled grids
//! (retried on the enlarged zone when it finds nothing); when it finds no couple (and the surfaces are not
//! parallel) or at most 10 couples one of which is nearly tangent (|cos| > 0.996), an "advanced" pass on four
//! pairs of grids shifted by 1.5 x the deflection along +/- the normals, whose couples are merged.

use super::maillage::MaillageAffinage;
use super::tools;
use super::types::{ArrayOfPointNormal, ArrayOfSectionLines, ArrayOfTangentZones, Couple, SectionLine, StartPoint};
use crate::adaptor::Surface;
use crate::Result;

/// One point of a section line or tangent zone, as GetLinePoint / GetTangentZonePoint return it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PolyhPoint {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub u1: f64,
    pub v1: f64,
    pub u2: f64,
    pub v2: f64,
    /// The incidence (cosine of the angle between the triangles' normals); -2 for tangent-zone points
    /// (GetTangentZonePoint does not return it).
    pub incidence: f64,
}

/// What one meshing pass computed, for tests and diagnostics.
#[derive(Clone, Debug, Default)]
pub struct PassInfo {
    /// Number of couples found by the first TriangleCompare (FinTTC) and, when the enlarged zone was tried,
    /// by the second one.
    pub couples_first: i32,
    pub couples_enlarged: Option<i32>,
    /// Couples left after AnalyzeIntersection.
    pub couples: i32,
    /// Points, edges and triangles after refinement, for both surfaces.
    pub nb_points: [i32; 2],
    pub nb_edges: [i32; 2],
    pub nb_triangles: [i32; 2],
    pub fleche_min: [f64; 2],
    pub fleche_max: [f64; 2],
}

/// IntPolyh_Intersection
#[derive(Clone, Debug)]
pub struct PolyhIntersection {
    nb_su1: i32,
    nb_sv1: i32,
    nb_su2: i32,
    nb_sv2: i32,
    is_done: bool,
    is_parallel: bool,
    section_lines: ArrayOfSectionLines,
    tangent_zones: ArrayOfTangentZones,
    /// Whether the advanced (shifted grids) pass ran, and whether its result was used.
    pub adv_required: bool,
    pub adv_used: bool,
    /// The standard pass, then (when run) the advanced passes FF, FR, RF, RR.
    pub passes: Vec<PassInfo>,
    /// The deflection tolerances of the two grids (IntPolyh_Tools::ComputeDeflection).
    pub defl_tol: [f64; 2],
}

impl PolyhIntersection {
    fn empty(nb_su1: i32, nb_sv1: i32, nb_su2: i32, nb_sv2: i32) -> PolyhIntersection {
        let mut section_lines = ArrayOfSectionLines::new();
        section_lines.init(1000);
        let mut tangent_zones = ArrayOfTangentZones::new();
        tangent_zones.init(10000);
        PolyhIntersection {
            nb_su1,
            nb_sv1,
            nb_su2,
            nb_sv2,
            is_done: false,
            is_parallel: false,
            section_lines,
            tangent_zones,
            adv_required: false,
            adv_used: false,
            passes: Vec::new(),
            defl_tol: [0.0; 2],
        }
    }

    /// IntPolyh_Intersection(S1, S2): 10 x 10 samples on both surfaces.
    pub fn new_default(s1: &Surface, s2: &Surface) -> Result<PolyhIntersection> {
        Self::new(s1, 10, 10, s2, 10, 10)
    }

    /// IntPolyh_Intersection(S1, NbSU1, NbSV1, S2, NbSU2, NbSV2): uniform sampling of both surfaces.
    pub fn new(s1: &Surface, nb_su1: i32, nb_sv1: i32, s2: &Surface, nb_su2: i32, nb_sv2: i32) -> Result<PolyhIntersection> {
        let mut me = Self::empty(nb_su1, nb_sv1, nb_su2, nb_sv2);
        let (u1, v1) = tools::make_sampling(s1, me.nb_su1, me.nb_sv1, false)?;
        let (u2, v2) = tools::make_sampling(s2, me.nb_su2, me.nb_sv2, false)?;
        me.perform(s1, s2, &u1, &v1, &u2, &v2)?;
        Ok(me)
    }

    /// IntPolyh_Intersection(S1, UPars1, VPars1, S2, UPars2, VPars2): given sampling parameters.
    pub fn with_params(s1: &Surface, upars1: &[f64], vpars1: &[f64], s2: &Surface, upars2: &[f64], vpars2: &[f64]) -> Result<PolyhIntersection> {
        let mut me = Self::empty(upars1.len() as i32, vpars1.len() as i32, upars2.len() as i32, vpars2.len() as i32);
        me.perform(s1, s2, upars1, vpars1, upars2, vpars2)?;
        Ok(me)
    }

    pub fn is_done(&self) -> bool {
        self.is_done
    }
    pub fn is_parallel(&self) -> bool {
        self.is_parallel
    }
    /// NbSectionLines
    pub fn nb_section_lines(&self) -> i32 {
        self.section_lines.nb_items()
    }
    /// NbPointsInLine(IndexLine), 1-based.
    pub fn nb_points_in_line(&self, index_line: i32) -> i32 {
        self.section_lines[index_line - 1].nb_start_points()
    }
    /// NbTangentZones
    pub fn nb_tangent_zones(&self) -> i32 {
        self.tangent_zones.nb_items()
    }
    /// NbPointsInTangentZone: always 1.
    pub fn nb_points_in_tangent_zone(&self, _index: i32) -> i32 {
        1
    }
    /// GetLinePoint(IndexLine, IndexPoint), both 1-based.
    pub fn get_line_point(&self, index_line: i32, index_point: i32) -> PolyhPoint {
        let sp = self.section_lines[index_line - 1].value(index_point - 1);
        PolyhPoint { x: sp.x, y: sp.y, z: sp.z, u1: sp.u1, v1: sp.v1, u2: sp.u2, v2: sp.v2, incidence: sp.angle }
    }
    /// GetTangentZonePoint(IndexZone, IndexPoint), 1-based (the point index is ignored).
    pub fn get_tangent_zone_point(&self, index_zone: i32, _index_point: i32) -> PolyhPoint {
        let sp = &self.tangent_zones[index_zone - 1];
        PolyhPoint { x: sp.x, y: sp.y, z: sp.z, u1: sp.u1, v1: sp.v1, u2: sp.u2, v2: sp.v2, incidence: -2.0 }
    }
    /// The section line `index_line` (1-based) with its full start points (triangles, edges, lambdas, chain).
    pub fn section_line(&self, index_line: i32) -> &SectionLine {
        &self.section_lines[index_line - 1]
    }
    /// The tangent zone point `index_zone` (1-based) with all its fields.
    pub fn tangent_zone(&self, index_zone: i32) -> &StartPoint {
        &self.tangent_zones[index_zone - 1]
    }

    fn perform(&mut self, s1: &Surface, s2: &Surface, u1: &[f64], v1: &[f64], u2: &[f64], v2: &[f64]) -> Result<()> {
        self.is_done = true;
        let d1 = tools::compute_deflection(s1, u1, v1)?;
        let d2 = tools::compute_deflection(s2, u2, v2)?;
        self.defl_tol = [d1, d2];
        let mut std = self.perform_maillage(s1, s2, u1, v1, u2, v2, d1, d2)?;
        let nb_couples_std = std.couples.len() as i32;
        if !self.is_adv_required(&std) {
            std.start_points_chain(&mut self.section_lines, &mut self.tangent_zones);
        } else {
            self.adv_required = true;
            let mut p1 = ArrayOfPointNormal::new();
            let mut p2 = ArrayOfPointNormal::new();
            tools::fill_array_of_point_normal(s1, u1, v1, &mut p1)?;
            tools::fill_array_of_point_normal(s2, u2, v2, &mut p2)?;
            // PerformAdv: FR, RF, FF, RR in this order (each a full meshing pass).
            let mut fr = self.perform_maillage_shift(s1, s2, u1, v1, u2, v2, d1, d2, &p1, &p2, true, false)?;
            let mut rf = self.perform_maillage_shift(s1, s2, u1, v1, u2, v2, d1, d2, &p1, &p2, false, true)?;
            let mut ff = self.perform_maillage_shift(s1, s2, u1, v1, u2, v2, d1, d2, &p1, &p2, true, true)?;
            let mut rr = self.perform_maillage_shift(s1, s2, u1, v1, u2, v2, d1, d2, &p1, &p2, false, false)?;
            let nb_adv = (ff.couples.len() + fr.couples.len() + rf.couples.len() + rr.couples.len()) as i32;
            if nb_adv > 0 {
                merge_couples([&mut ff.couples, &mut fr.couples, &mut rf.couples, &mut rr.couples]);
            }
            for m in [&ff, &fr, &rf, &rr] {
                let mut info = pass_info(m);
                info.couples_first = -1;
                self.passes.push(info);
            }
            if nb_adv > 0 {
                self.adv_used = true;
                ff.start_points_chain(&mut self.section_lines, &mut self.tangent_zones);
                fr.start_points_chain(&mut self.section_lines, &mut self.tangent_zones);
                rf.start_points_chain(&mut self.section_lines, &mut self.tangent_zones);
                rr.start_points_chain(&mut self.section_lines, &mut self.tangent_zones);
            } else if nb_couples_std > 0 {
                std.start_points_chain(&mut self.section_lines, &mut self.tangent_zones);
            }
        }
        Ok(())
    }

    /// PerformMaillage on the surface grids (with the enlarged-zone retry), then AnalyzeIntersection.
    #[allow(clippy::too_many_arguments)]
    fn perform_maillage<'a>(
        &mut self,
        s1: &'a Surface,
        s2: &'a Surface,
        u1: &[f64],
        v1: &[f64],
        u2: &[f64],
        v2: &[f64],
        d1: f64,
        d2: f64,
    ) -> Result<MaillageAffinage<'a>> {
        let mut m = MaillageAffinage::new(s1, u1.len() as i32, v1.len() as i32, s2, u2.len() as i32, v2.len() as i32);
        m.fill_array_of_pnt_params(1, u1, v1, Some(d1))?;
        m.fill_array_of_pnt_params(2, u2, v2, Some(d2))?;
        let fin = compute_intersection(&mut m)?;
        let mut info = PassInfo { couples_first: fin, ..PassInfo::default() };
        if fin == 0 {
            let (eu1, ev1) = tools::is_enlarge_possible(s1)?;
            let (eu2, ev2) = tools::is_enlarge_possible(s2)?;
            if eu1 || ev1 || eu2 || ev2 {
                m.enlarge_zone = true;
                m.fill_array_of_pnt(1)?;
                m.fill_array_of_pnt(2)?;
                info.couples_enlarged = Some(compute_intersection(&mut m)?);
                m.enlarge_zone = false;
            }
        }
        self.analyze_intersection(&mut m);
        let p = pass_info(&m);
        info.couples = p.couples;
        info.nb_points = p.nb_points;
        info.nb_edges = p.nb_edges;
        info.nb_triangles = p.nb_triangles;
        info.fleche_min = p.fleche_min;
        info.fleche_max = p.fleche_max;
        self.passes.push(info);
        Ok(m)
    }

    /// PerformMaillage on grids shifted along the normals, then AnalyzeIntersection.
    #[allow(clippy::too_many_arguments)]
    fn perform_maillage_shift<'a>(
        &mut self,
        s1: &'a Surface,
        s2: &'a Surface,
        u1: &[f64],
        v1: &[f64],
        u2: &[f64],
        v2: &[f64],
        d1: f64,
        d2: f64,
        p1: &ArrayOfPointNormal,
        p2: &ArrayOfPointNormal,
        first_fwd: bool,
        second_fwd: bool,
    ) -> Result<MaillageAffinage<'a>> {
        let mut m = MaillageAffinage::new(s1, u1.len() as i32, v1.len() as i32, s2, u2.len() as i32, v2.len() as i32);
        m.fill_array_of_pnt_normals(1, first_fwd, p1, u1, v1, d1)?;
        m.fill_array_of_pnt_normals(2, second_fwd, p2, u2, v2, d2)?;
        compute_intersection(&mut m)?;
        self.analyze_intersection(&mut m);
        Ok(m)
    }

    /// AnalyzeIntersection: more than 200 couples of which as many nearly parallel (|cos| > 0.996) as one of
    /// the triangulations has triangles: the surfaces are parallel, the couples are dropped.
    fn analyze_intersection(&mut self, m: &mut MaillageAffinage<'_>) -> bool {
        let fin = m.couples.len();
        if fin > 200 {
            let eps = 0.996;
            let npara = m.couples.iter().filter(|c| c.angle.abs() > eps).count() as i32;
            if npara >= m.m1.triangles.nb_items() || npara >= m.m2.triangles.nb_items() {
                m.couples.clear();
                self.is_parallel = true;
                return true;
            }
        }
        true
    }

    /// IsAdvRequired
    fn is_adv_required(&self, m: &MaillageAffinage<'_>) -> bool {
        let n = m.couples.len();
        let adv = (n == 0) && !self.is_parallel;
        if adv {
            return adv;
        }
        if n > 10 {
            return adv;
        }
        let eps = 0.996;
        m.couples.iter().any(|c| c.angle.abs() > eps)
    }
}

fn pass_info(m: &MaillageAffinage<'_>) -> PassInfo {
    PassInfo {
        couples_first: 0,
        couples_enlarged: None,
        couples: m.couples.len() as i32,
        nb_points: [m.m1.points.nb_items(), m.m2.points.nb_items()],
        nb_edges: [m.m1.edges.nb_items(), m.m2.edges.nb_items()],
        nb_triangles: [m.m1.triangles.nb_items(), m.m2.triangles.nb_items()],
        fleche_min: [m.m1.fleche_min, m.m2.fleche_min],
        fleche_max: [m.m1.fleche_max, m.m2.fleche_max],
    }
}

/// ComputeIntersection (static in OCCT): common box, triangles, edges, refinement, triangle comparison.
pub fn compute_intersection(m: &mut MaillageAffinage<'_>) -> Result<i32> {
    m.common_box()?;
    m.fill_array_of_triangles(1);
    m.fill_array_of_triangles(2);
    m.fill_array_of_edges(1);
    m.fill_array_of_edges(2);
    m.triangles_deflections_refinement_bsb()?;
    Ok(m.triangle_compare())
}

/// MergeCouples: removes from each list (in the order FF, FR, RF, RR) the couples already met in an earlier
/// one (couples are equal in either order of their triangles).
fn merge_couples(lists: [&mut Vec<Couple>; 4]) {
    let mut fence: std::collections::HashSet<(i32, i32)> = std::collections::HashSet::new();
    for l in lists {
        l.retain(|c| fence.insert((c.index1.min(c.index2), c.index1.max(c.index2))));
    }
}
