//! Port of `Contap_Contour.{hxx,lxx,cxx}`.

use crate::contap::{
    hcont_tool, surf_props, ArcFunction, ContAna, ContapLine, ContapPoint, IType, Search,
    SearchInside, SurfFunction, TFunction,
};
use crate::{Error, Result};
use occt_bnd::BndBox;
use occt_classify::top_trans::CurveTransition;
use occt_geom::{CurveType, SurfaceType};
use occt_gp::precision;
use occt_gp::{elclib, elslib, gp, Circ, Dir, Lin, Pnt, Pnt2d, Vec2d, Vec3};
use occt_intss::adaptor::topol_tool::TopolTool;
use occt_intss::adaptor::{HCurve2d, Surface};
use occt_intss::intsurf::interior_point::InteriorPoint;
use occt_intss::intsurf::path_point::PathPoint;
use occt_intss::intsurf::util::make_transition;
use occt_intss::intsurf::{LineOn2S, PntOn2S, Transition, TypeTrans};
use occt_intss::intwalk::IWalking;
use occt_math::function::FunctionSetWithDerivatives;
use occt_math::{FunctionSetRoot, Matrix, Vector};
use occt_topo::top_abs::{Orientation, State};
use std::f64::consts::PI;

const TOL_PETIT: f64 = 1.0e-10;
const TOLE: f64 = 5.0e-6;

/// `Contap_Contour`.
#[derive(Clone, Debug, Default)]
pub struct Contour {
    done: bool,
    modeset: bool,
    mode_dir: Option<Vec3>,
    mode_angle: Option<f64>,
    mode_eye: Option<Pnt>,
    slin: Vec<ContapLine>,
    solrst: Search,
    solins: SearchInside,
}

impl Contour {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_direction(dir: Vec3) -> Self {
        Self {
            mode_dir: Some(dir),
            modeset: true,
            ..Self::default()
        }
    }

    pub fn with_direction_angle(dir: Vec3, angle: f64) -> Self {
        Self {
            mode_dir: Some(dir),
            mode_angle: Some(angle),
            modeset: true,
            ..Self::default()
        }
    }

    pub fn with_eye(eye: Pnt) -> Self {
        Self {
            mode_eye: Some(eye),
            modeset: true,
            ..Self::default()
        }
    }

    pub fn init_direction(&mut self, dir: Vec3) {
        self.done = false;
        self.modeset = true;
        self.mode_dir = Some(dir);
        self.mode_angle = None;
        self.mode_eye = None;
    }

    pub fn init_direction_angle(&mut self, dir: Vec3, angle: f64) {
        self.done = false;
        self.modeset = true;
        self.mode_dir = Some(dir);
        self.mode_angle = Some(angle);
        self.mode_eye = None;
    }

    pub fn init_eye(&mut self, eye: Pnt) {
        self.done = false;
        self.modeset = true;
        self.mode_dir = None;
        self.mode_angle = None;
        self.mode_eye = Some(eye);
    }

    #[inline] pub fn is_done(&self) -> bool { self.done }
    #[inline] pub fn is_empty(&self) -> bool { self.slin.is_empty() }
    #[inline] pub fn nb_lines(&self) -> usize { self.slin.len() }
    #[inline] pub fn line(&self, index_1based: usize) -> &ContapLine { &self.slin[index_1based - 1] }
    #[inline] pub fn lines(&self) -> &[ContapLine] { &self.slin }

    fn setup_funcs<'a>(&self, surf: &'a Surface) -> (SurfFunction<'a>, ArcFunction<'a>) {
        let mut sfunc = SurfFunction::new();
        let mut afunc = ArcFunction::new();
        if let Some(eye) = self.mode_eye {
            sfunc.set_eye(eye);
            afunc.set_eye(eye);
        } else if let Some(dir) = self.mode_dir {
            if let Some(ang) = self.mode_angle {
                sfunc.set_dir_angle(&dir, ang);
                afunc.set_dir_angle(&dir, ang);
            } else {
                sfunc.set_dir(&dir);
                afunc.set_dir(&dir);
            }
        }
        sfunc.set_surface(surf);
        afunc.set_surface(surf);
        (sfunc, afunc)
    }

    pub fn perform(&mut self, surf: &Surface, domain: &mut TopolTool) -> Result<()> {
        if !self.modeset {
            return Err(Error::ConstructionError("Contap_Contour::Perform"));
        }
        let (mut sfunc, mut afunc) = self.setup_funcs(surf);
        match surf.get_type()? {
            SurfaceType::Plane
            | SurfaceType::Sphere
            | SurfaceType::Cylinder
            | SurfaceType::Cone => self.perform_ana(surf, domain, &mut sfunc, &mut afunc),
            _ => self.perform_general(surf, domain, &mut sfunc, &mut afunc),
        }
    }

    fn perform_ana(
        &mut self,
        surf: &Surface,
        domain: &mut TopolTool,
        sfunc: &mut SurfFunction,
        afunc: &mut ArcFunction,
    ) -> Result<()> {
        self.done = false;
        self.slin.clear();
        let tol_arc = 1.0e-5;
        let mut contana = ContAna::new();
        let typ_func = sfunc.function_type();
        let mut perform_sol_rst = true;
        let typ_s = surf.get_type()?;

        match typ_s {
            SurfaceType::Plane => {
                let pl = surf.plane()?;
                match typ_func {
                    TFunction::ContourStd => {
                        if sfunc.direction().dot(pl.axis().direction()).abs() > precision::angular() {
                            perform_sol_rst = false;
                        }
                    }
                    TFunction::ContourPrs => {
                        if pl.distance(&sfunc.eye()) > precision::confusion() {
                            perform_sol_rst = false;
                        }
                    }
                    TFunction::DraftStd => {
                        let sina = occt_libm::sin(sfunc.angle());
                        if (sfunc.direction().dot(pl.axis().direction()) + sina).abs()
                            > precision::angular()
                        {
                            perform_sol_rst = false;
                        }
                    }
                    TFunction::DraftPrs => {}
                }
            }
            SurfaceType::Sphere => {
                let sp = surf.sphere()?;
                match typ_func {
                    TFunction::ContourStd => contana.perform_sphere_dir(&sp, &sfunc.direction()),
                    TFunction::ContourPrs => contana.perform_sphere_eye(&sp, &sfunc.eye()),
                    TFunction::DraftStd => {
                        contana.perform_sphere_dir_angle(&sp, &sfunc.direction(), sfunc.angle())
                    }
                    TFunction::DraftPrs => {}
                }
            }
            SurfaceType::Cylinder => {
                let cy = surf.cylinder()?;
                match typ_func {
                    TFunction::ContourStd => contana.perform_cylinder_dir(&cy, &sfunc.direction()),
                    TFunction::ContourPrs => contana.perform_cylinder_eye(&cy, &sfunc.eye()),
                    TFunction::DraftStd => {
                        contana.perform_cylinder_dir_angle(&cy, &sfunc.direction(), sfunc.angle())
                    }
                    TFunction::DraftPrs => {}
                }
            }
            SurfaceType::Cone => {
                let co = surf.cone()?;
                match typ_func {
                    TFunction::ContourStd => contana.perform_cone_dir(&co, &sfunc.direction()),
                    TFunction::ContourPrs => contana.perform_cone_eye(&co, &sfunc.eye()),
                    TFunction::DraftStd => {
                        contana.perform_cone_dir_angle(&co, &sfunc.direction(), sfunc.angle())
                    }
                    TFunction::DraftPrs => {}
                }
            }
            _ => {}
        }

        if typ_s != SurfaceType::Plane {
            if !contana.is_done() {
                return Ok(());
            }
            let nb_cont = contana.nb_contours()?;
            if nb_cont == 0 {
                self.done = true;
                return Ok(());
            }
            match contana.type_contour()? {
                CurveType::Circle => {
                    let circ = contana.circle()?;
                    let mut line = ContapLine::new();
                    line.set_circle(&circ);
                    let trans = compute_transition_on_gp_circle(sfunc, surf, &circ);
                    line.set_transition_on_s(trans);
                    self.slin.push(line);
                }
                CurveType::Line => {
                    for i in 1..=nb_cont {
                        let lin = contana.line(i)?;
                        let mut line = ContapLine::new();
                        line.set_line(&lin);
                        let trans = compute_transition_on_gp_line(sfunc, surf, &lin);
                        line.set_transition_on_s(trans);
                        self.slin.push(line);
                    }
                }
                _ => {}
            }
        }

        if perform_sol_rst {
            self.solrst.perform(afunc, domain, tol_arc, tol_arc, false)?;
            if !self.solrst.is_done() {
                return Ok(());
            }
            if self.solrst.nb_points() != 0 {
                put_points_on_line(&self.solrst, surf, &mut self.slin)?;
            }
            if self.solrst.nb_segments() != 0 {
                process_segments(&self.solrst, &mut self.slin, tol_arc, sfunc, surf, domain)?;
            }
            let nblinto = self.slin.len();
            let mut to_remove = Vec::new();
            for i in 0..nblinto {
                if self.slin[i].type_contour() != IType::Restriction {
                    let l = self.slin[i].clone();
                    line_constructor(&mut self.slin, domain, &l, surf)?;
                    to_remove.push(i);
                }
            }
            for idx in to_remove.into_iter().rev() {
                self.slin.remove(idx);
            }
        }
        self.done = true;
        Ok(())
    }

    fn perform_general<'a>(
        &mut self,
        surf: &'a Surface,
        domain: &mut TopolTool,
        sfunc: &mut SurfFunction<'a>,
        afunc: &mut ArcFunction<'a>,
    ) -> Result<()> {
        self.done = false;
        self.slin.clear();
        let mut tol_arc = precision::confusion();
        let eps_u = surf.u_resolution(precision::confusion())?;
        let eps_v = surf.v_resolution(precision::confusion())?;
        let preci = eps_u.min(eps_v);
        let mut fleche = 0.01;
        let pas = 0.005;

        let uinf = surf.first_u_parameter();
        let usup = surf.last_u_parameter();
        let vinf = surf.first_v_parameter();
        let vsup = surf.last_v_parameter();

        let dx = if precision::is_negative_infinite(uinf)
            || precision::is_positive_infinite(usup)
            || precision::is_negative_infinite(vinf)
            || precision::is_positive_infinite(vsup)
        {
            1.0
        } else {
            let mut b1 = BndBox::new();
            let nu = 10usize;
            let nv = 10usize;
            for iu in 0..=nu {
                let u = uinf + (usup - uinf) * (iu as f64 / nu as f64);
                for iv in 0..=nv {
                    let v = vinf + (vsup - vinf) * (iv as f64 / nv as f64);
                    if let Ok(p) = surf.value(u, v) {
                        b1.update_point(p.x(), p.y(), p.z());
                    }
                }
            }
            if b1.is_void() {
                1.0
            } else if let Ok((x0, y0, z0, x1, y1, z1)) = b1.get() {
                (x1 - x0).max(y1 - y0).max(z1 - z0).clamp(1.0, 10000.0)
            } else {
                1.0
            }
        };
        fleche *= dx;
        tol_arc *= dx;

        sfunc.set_tolerance(precision::confusion());
        self.solrst.perform(afunc, domain, tol_arc, tol_arc, true)?;
        if !self.solrst.is_done() {
            return Ok(());
        }

        let nb_point_rst = self.solrst.nb_points();
        let mut seqpdep: Vec<PathPoint> = Vec::new();
        let mut destination = vec![0i32; nb_point_rst + 2];
        if nb_point_rst != 0 {
            compute_tangency(&self.solrst, domain, sfunc, surf, &mut seqpdep, &mut destination)?;
        }

        self.solins.perform(sfunc, surf, domain, precision::confusion())?;
        let nb_point_ins = self.solins.nb_points();
        let mut seqpins: Vec<InteriorPoint> = Vec::new();
        if nb_point_ins != 0 {
            let mut keep_all = false;
            if self.solrst.nb_segments() == 0
                && sfunc.function_type() == TFunction::ContourStd
                && surf.get_type()? == SurfaceType::Torus
            {
                let tor = surf.torus()?;
                if tor.axis().direction().dot(&sfunc.direction()) < precision::confusion() {
                    keep_all = true;
                }
            }
            if keep_all {
                for i in 1..=nb_point_ins {
                    seqpins.push(*self.solins.value(i));
                }
            } else {
                keep_inside_points(&self.solins, &self.solrst, surf, &mut seqpins);
            }
        }

        if !seqpdep.is_empty() || !seqpins.is_empty() {
            let mut iwalk = IWalking::new(preci, fleche, pas, true);
            iwalk
                .perform(&seqpdep, &seqpins, sfunc, surf, false)
                .map_err(|_| Error::NotDone("Contap_TheIWalking"))?;
            if !iwalk.is_done() {
                return Ok(());
            }

            let nb_lines = iwalk.nb_lines().map_err(|_| Error::NotDone("Contap_TheIWalking::NbLines"))?;
            for j in 1..=nb_lines {
                let iwline = iwalk.value(j)?.clone();
                let nb_pts = iwline.nb_points();
                let mut theline = ContapLine::new();
                theline.set_line_on_2s(iwline.line().clone());
                let (tgline, k) = iwline.tangent_vector();
                let (_, _, u, v) = iwline.line().value(k).parameters();
                let trans = compute_transition_on_line(sfunc, surf, u, v, &tgline);
                theline.set_transition_on_s(trans);

                if iwline.has_first_point() {
                    let indfirst = iwline.first_point_index().unwrap_or(1) as usize;
                    let pp = &seqpdep[indfirst - 1];
                    let mut themult = pp.multiplicity();
                    for i in (1..=nb_point_rst).rev() {
                        if destination[i] == indfirst as i32 {
                            let (pu, pv) = pp.parameters(themult).unwrap_or((0.0, 0.0));
                            let mut ptdeb = ContapPoint::from_pnt(*pp.value(), pu, pv);
                            ptdeb.set_parameter(1.0);
                            let pstart = self.solrst.point(i);
                            let cur_arc = pstart.arc().clone();
                            let cur_param = pstart.parameter();
                            let (tline, tarc) = if !iwline.is_tangent_at_begining() {
                                let c1 = cur_arc.d1(cur_param)?; let (p2d, d2d) = (c1.p, c1.d1);
                                let (_, d1u, d1v, normale) =
                                    surf_props::deriv_and_norm(surf, p2d.x(), p2d.y())?;
                                let tgtrst = d1u * d2d.x() + d1v * d2d.y();
                                let mut tl = Transition::default();
                                let mut ta = Transition::default();
                                if let Ok(nd) = Dir::from_xyz(normale.xyz()) { make_transition(&pp.direction_3d()?, &tgtrst, &nd, &mut tl, &mut ta); }
                                (tl, ta)
                            } else {
                                (Transition::default(), Transition::default())
                            };
                            ptdeb.set_arc(cur_arc, cur_param, tline, tarc);
                            if !pstart.is_new() {
                                if let Ok(v) = pstart.vertex() {
                                    ptdeb.set_vertex(v.clone());
                                }
                            }
                            theline.add_vertex(ptdeb);
                            themult = themult.saturating_sub(1);
                        }
                    }
                } else {
                    let (_, _, u1, v1) = iwline.value(1).parameters();
                    let mut ptdeb = ContapPoint::from_pnt(*theline.point(1).value(), u1, v1);
                    ptdeb.set_parameter(1.0);
                    theline.add_vertex(ptdeb);
                }

                if iwline.has_last_point() {
                    let indlast = iwline.last_point_index().unwrap_or(1) as usize;
                    let pp = &seqpdep[indlast - 1];
                    let mut themult = pp.multiplicity();
                    for i in (1..=nb_point_rst).rev() {
                        if destination[i] == indlast as i32 {
                            let (pu, pv) = pp.parameters(themult).unwrap_or((0.0, 0.0));
                            let mut ptfin = ContapPoint::from_pnt(*pp.value(), pu, pv);
                            ptfin.set_parameter(nb_pts as f64);
                            let pstart = self.solrst.point(i);
                            let cur_arc = pstart.arc().clone();
                            let cur_param = pstart.parameter();
                            let (tline, tarc) = if !iwline.is_tangent_at_end() {
                                let c1 = cur_arc.d1(cur_param)?; let (p2d, d2d) = (c1.p, c1.d1);
                                let (_, d1u, d1v, normale) =
                                    surf_props::deriv_and_norm(surf, p2d.x(), p2d.y())?;
                                let tgtrst = d1u * d2d.x() + d1v * d2d.y();
                                let mut tl = Transition::default();
                                let mut ta = Transition::default();
                                if let Ok(nd) = Dir::from_xyz(normale.xyz()) { make_transition(&pp.direction_3d()?.reversed(), &tgtrst, &nd, &mut tl, &mut ta); }
                                (tl, ta)
                            } else {
                                (Transition::default(), Transition::default())
                            };
                            ptfin.set_arc(cur_arc, cur_param, tline, tarc);
                            if !pstart.is_new() {
                                if let Ok(v) = pstart.vertex() {
                                    ptfin.set_vertex(v.clone());
                                }
                            }
                            theline.add_vertex(ptfin);
                            themult = themult.saturating_sub(1);
                        }
                    }
                } else {
                    let (_, _, un, vn) = iwline.value(nb_pts).parameters();
                    let mut ptfin = ContapPoint::from_pnt(*theline.point(nb_pts as usize).value(), un, vn);
                    ptfin.set_parameter(nb_pts as f64);
                    theline.add_vertex(ptfin);
                }

                compute_internal_points(&mut theline, sfunc, surf, eps_u, eps_v);
                line_constructor(&mut self.slin, domain, &theline, surf)?;
            }

            let nbl = self.slin.len();
            for j in 0..nbl.saturating_sub(1) {
                let nbv1 = self.slin[j].nb_vertex();
                for iv1 in 1..=nbv1 {
                    if !self.slin[j].vertex(iv1).is_on_arc() {
                        let p1 = self.slin[j].vertex(iv1).value();
                        for k in (j + 1)..nbl {
                            let nbv2 = self.slin[k].nb_vertex();
                            for iv2 in 1..=nbv2 {
                                if !self.slin[k].vertex(iv2).is_on_arc() {
                                    let p2 = self.slin[k].vertex(iv2).value();
                                    if p1.distance(&p2) <= tol_arc {
                                        self.slin[j].vertex_mut(iv1).set_multiple();
                                        self.slin[k].vertex_mut(iv2).set_multiple();
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        if self.solrst.nb_segments() != 0 {
            process_segments(&self.solrst, &mut self.slin, tol_arc, sfunc, surf, domain)?;
        }

        self.done = true;
        Ok(())
    }
}

fn recadre(surf: &Surface, u1: &mut f64, v1: &mut f64) {
    let Ok(st) = surf.get_type() else { return };
    let (up, vp) = match st {
        SurfaceType::Cylinder | SurfaceType::Cone | SurfaceType::Sphere => (true, false),
        SurfaceType::Torus => (true, true),
        _ => (false, false),
    };
    let lmf = PI + PI;
    if up {
        let f = surf.first_u_parameter();
        let l = surf.last_u_parameter();
        while *u1 < f { *u1 += lmf; }
        while *u1 > l { *u1 -= lmf; }
    }
    if vp {
        let f = surf.first_v_parameter();
        let l = surf.last_v_parameter();
        while *v1 < f { *v1 += lmf; }
        while *v1 > l { *v1 -= lmf; }
    }
}

fn line_constructor(
    slin: &mut Vec<ContapLine>,
    domain: &mut TopolTool,
    l: &ContapLine,
    surf: &Surface,
) -> Result<()> {
    let tol = precision::p_confusion();
    match l.type_contour() {
        IType::Walking => {
            let nbvtx = l.nb_vertex();
            for i in 1..nbvtx {
                let firstp = l.vertex(i).parameter_on_line() as usize;
                let lastp = l.vertex(i + 1).parameter_on_line() as usize;
                if firstp != lastp && firstp >= 1 && lastp <= l.nb_pnts() {
                    let pmid = (firstp + lastp) / 2;
                    let (_, _, mut u2, mut v2) = l.point(pmid).parameters();
                    recadre(surf, &mut u2, &mut v2);
                    let st = domain.classify(&Pnt2d::new(u2, v2), tol, false);
                    if st != State::Out {
                        let mut l2s = LineOn2S::new();
                        l2s.add(l.point(firstp));
                        for j in (firstp + 1)..=lastp {
                            let sqd = l.point(j).value().square_distance(l.point(j - 1).value());
                            if sqd > gp::resolution() {
                                l2s.add(l.point(j));
                            }
                        }
                        if l2s.nb_points() < 2 {
                            continue;
                        }
                        let mut line = ContapLine::new();
                        let np = l2s.nb_points();
                        line.set_line_on_2s(l2s);
                        let mut v1 = l.vertex(i).clone();
                        v1.set_parameter(1.0);
                        line.add_vertex(v1);
                        let mut v2 = l.vertex(i + 1).clone();
                        v2.set_parameter(np as f64);
                        line.add_vertex(v2);
                        line.set_transition_on_s(l.transition_on_s());
                        slin.push(line);
                    }
                }
            }
        }
        IType::Lin => {
            let lin = l.line()?;
            let nbvtx = l.nb_vertex();
            for i in 1..nbvtx {
                let firstp = l.vertex(i).parameter_on_line();
                let lastp = l.vertex(i + 1).parameter_on_line();
                if firstp != lastp {
                    let pmid = (firstp + lastp) * 0.5;
                    let pnt_mid = elclib::value_lin(pmid, &lin);
                    let (mut u2, mut v2) = match surf.get_type()? {
                        SurfaceType::Cylinder => elslib::parameters_cylinder(&surf.cylinder()?, &pnt_mid),
                        SurfaceType::Cone => elslib::parameters_cone(&surf.cone()?, &pnt_mid),
                        _ => (0.0, 0.0),
                    };
                    recadre(surf, &mut u2, &mut v2);
                    let st = domain.classify(&Pnt2d::new(u2, v2), tol, false);
                    if st != State::Out {
                        let mut line = ContapLine::new();
                        line.set_line(&lin);
                        line.add_vertex(l.vertex(i).clone());
                        line.add_vertex(l.vertex(i + 1).clone());
                        line.set_transition_on_s(l.transition_on_s());
                        slin.push(line);
                    }
                }
            }
        }
        IType::Circle => {
            let circ = l.circle()?;
            let nbvtx = l.nb_vertex();
            let mut novtx = nbvtx == 0;
            let mut i = 1usize;
            while i < nbvtx || novtx {
                let (firstp, lastp) = if novtx {
                    (0.0, PI + PI)
                } else {
                    (l.vertex(i).parameter_on_line(), l.vertex(i + 1).parameter_on_line())
                };
                if (firstp - lastp).abs() > 1e-9 {
                    let pmid = (firstp + lastp) * 0.5;
                    let pnt_mid = elclib::value_circ(pmid, &circ);
                    let (mut u2, mut v2) = match surf.get_type()? {
                        SurfaceType::Cylinder => elslib::parameters_cylinder(&surf.cylinder()?, &pnt_mid),
                        SurfaceType::Cone => elslib::parameters_cone(&surf.cone()?, &pnt_mid),
                        SurfaceType::Sphere => elslib::parameters_sphere(&surf.sphere()?, &pnt_mid),
                        _ => (0.0, 0.0),
                    };
                    recadre(surf, &mut u2, &mut v2);
                    let st = domain.classify(&Pnt2d::new(u2, v2), tol, false);
                    if st != State::Out {
                        let mut line = ContapLine::new();
                        line.set_circle(&circ);
                        if !novtx {
                            line.add_vertex(l.vertex(i).clone());
                            line.add_vertex(l.vertex(i + 1).clone());
                        }
                        line.set_transition_on_s(l.transition_on_s());
                        slin.push(line);
                    }
                }
                novtx = false;
                i += 1;
            }
            if nbvtx > 0 {
                let firstp = l.vertex(nbvtx).parameter_on_line();
                let lastp = l.vertex(1).parameter_on_line() + PI + PI;
                if (firstp - lastp).abs() > 1e-10 {
                    let pmid = (firstp + lastp) * 0.5;
                    let pnt_mid = elclib::value_circ(pmid, &circ);
                    let (mut u2, mut v2) = match surf.get_type()? {
                        SurfaceType::Cylinder => elslib::parameters_cylinder(&surf.cylinder()?, &pnt_mid),
                        SurfaceType::Cone => elslib::parameters_cone(&surf.cone()?, &pnt_mid),
                        SurfaceType::Sphere => elslib::parameters_sphere(&surf.sphere()?, &pnt_mid),
                        _ => (0.0, 0.0),
                    };
                    recadre(surf, &mut u2, &mut v2);
                    let st = domain.classify(&Pnt2d::new(u2, v2), tol, false);
                    if st != State::Out {
                        let mut line = ContapLine::new();
                        line.set_circle(&circ);
                        line.add_vertex(l.vertex(nbvtx).clone());
                        let mut pv = l.vertex(1).clone();
                        pv.set_parameter(pv.parameter_on_line() + PI + PI);
                        line.add_vertex(pv);
                        line.set_transition_on_s(l.transition_on_s());
                        slin.push(line);
                    }
                }
            }
        }
        IType::Restriction => {
            slin.push(l.clone());
        }
    }
    Ok(())
}

fn keep_inside_points(
    solins: &SearchInside,
    solrst: &Search,
    surf: &Surface,
    seqpins: &mut Vec<InteriorPoint>,
) {
    let nba = solrst.nb_segments();
    for indp in 1..=solins.nb_points() {
        let pti = solins.value(indp);
        let (u, v) = pti.parameters();
        let toproj = Pnt2d::new(u, v);
        let mut tokeep = true;
        for inda in 1..=nba {
            let arc = solrst.segment(inda).curve();
            if let Some((_, ptproj)) = hcont_tool::project(arc, &toproj) {
                if let Ok(pproj) = surf.value(ptproj.x(), ptproj.y()) {
                    if pti.value().distance(&pproj) <= precision::confusion() {
                        tokeep = false;
                        break;
                    }
                }
            }
        }
        if tokeep {
            seqpins.push(*pti);
        }
    }
}

fn compute_tangency(
    solrst: &Search,
    domain: &mut TopolTool,
    func: &mut SurfFunction,
    surf: &Surface,
    seqpdep: &mut Vec<PathPoint>,
    destination: &mut [i32],
) -> Result<()> {
    let nb_points = solrst.nb_points();
    let mut seqlength = 0i32;
    let mut x = Vector::new(1, 2);
    let mut f = Vector::new(1, 1);
    let mut d = Matrix::new(1, 1, 1, 2);

    for i in 1..=nb_points {
        if destination[i] != 0 {
            continue;
        }
        let pstart = solrst.point(i);
        let thearc = pstart.arc().clone();
        let theparam = pstart.parameter();
        let ptoproj = thearc.value(theparam)?;
        let mut on_sol_rst = false;
        for r in 1..=solrst.nb_segments() {
            let arcsol = solrst.segment(r).curve();
            if let Some((_, pproj)) = hcont_tool::project(arcsol, &ptoproj) {
                if let Ok(pp) = surf.value(pproj.x(), pproj.y()) {
                    if pstart.value().distance(&pp) <= precision::confusion() {
                        on_sol_rst = true;
                        break;
                    }
                }
            }
        }
        if on_sol_rst {
            continue;
        }

        let arcorien = domain.orientation_arc(&thearc);
        let mut ispassing = arcorien == Orientation::Internal || arcorien == Orientation::External;
        let c1 = thearc.d1(theparam)?; let (pt2d, tg2drst) = (c1.p, c1.d1);
        x[1] = pt2d.x();
        x[2] = pt2d.y();
        let mut ppoint = PathPoint::new(pstart.value(), x[1], x[2]);
        func.values(&x, &mut f, &mut d);

        if func.is_tangent().unwrap_or(true) {
            ppoint.set_tangency(true);
            destination[i] = seqlength + 1;
            if !pstart.is_new() {
                let vtx = pstart.vertex()?.clone();
                for k in (i + 1)..=nb_points {
                    if destination[k] == 0 {
                        let ps2 = solrst.point(k);
                        if !ps2.is_new() && domain.identical(&vtx, ps2.vertex()?) {
                            let arc2 = ps2.arc();
                            let p2 = arc2.value(ps2.parameter())?;
                            let o2 = domain.orientation_arc(arc2);
                            ispassing = ispassing && (o2 == Orientation::Internal || o2 == Orientation::External);
                            ppoint.add_uv(p2.x(), p2.y());
                            destination[k] = seqlength + 1;
                        }
                    }
                }
            }
            ppoint.set_passing(ispassing);
            seqpdep.push(ppoint);
            seqlength += 1;
        } else {
            let mut vectg = func.direction_3d()?;
            let mut dirtg = func.direction_2d()?;
            let (_, v1, v2, normale) = surf_props::deriv_and_norm(surf, x[1], x[2])?;
            let mut tg3drst = v1 * tg2drst.x() + v2 * tg2drst.y();
            if normale.square_magnitude() < gp::resolution() {
                continue;
            }
            let mut test = vectg.dot(&normale.crossed(&tg3drst));
            if pstart.is_new() {
                let tbis = vectg.normalized()?.dot(&tg3drst.normalized()?);
                if tbis.abs() < 1.0 - TOLE {
                    if (test < 0.0 && arcorien == Orientation::Forward)
                        || (test > 0.0 && arcorien == Orientation::Reversed)
                    {
                        vectg.reverse();
                        dirtg.reverse();
                    }
                    ppoint.set_directions(vectg, dirtg);
                } else {
                    ppoint.set_tangency(true);
                }
                ppoint.set_passing(ispassing);
                destination[i] = seqlength + 1;
                seqpdep.push(ppoint);
                seqlength += 1;
            } else {
                let bidnorm = Dir::new(1.0, 1.0, 1.0)?;
                let mut tobeverified = false;
                let mut comptrans = CurveTransition::default();
                comptrans.reset_full(Dir::from_xyz(vectg.xyz())?, bidnorm, 0.0);
                if arcorien != Orientation::Internal && arcorien != Orientation::External {
                    let vtxorien = domain.orientation_vertex(pstart.vertex()?);
                    test /= vectg.magnitude();
                    test /= normale.crossed(&tg3drst).magnitude();
                    let loc_trans = if test.abs() <= TOLE {
                        tobeverified = true;
                        Orientation::External
                    } else {
                        let lt = if (test > 0.0 && arcorien == Orientation::Forward)
                            || (test < 0.0 && arcorien == Orientation::Reversed)
                        {
                            Orientation::Forward
                        } else {
                            Orientation::Reversed
                        };
                        if arcorien == Orientation::Reversed {
                            tg3drst.reverse();
                        }
                        lt
                    };
                    comptrans.compare(
                        TOLE,
                        &Dir::from_xyz(tg3drst.xyz())?,
                        &bidnorm,
                        0.0,
                        loc_trans,
                        vtxorien,
                    );
                }
                destination[i] = seqlength + 1;
                for k in (i + 1)..=nb_points {
                    if destination[k] == 0 {
                        let ps2 = solrst.point(k);
                        if !ps2.is_new() && domain.identical(pstart.vertex()?, ps2.vertex()?) {
                            let arc2 = ps2.arc();
                            let o2 = domain.orientation_arc(arc2);
                            let c1 = arc2.d1(ps2.parameter())?; let (p2, tg2d2) = (c1.p, c1.d1);
                            ppoint.add_uv(p2.x(), p2.y());
                            if o2 != Orientation::Internal && o2 != Orientation::External {
                                ispassing = false;
                                let mut tg3d2 = v1 * tg2d2.x() + v2 * tg2d2.y();
                                let mut t2 = vectg.dot(&normale.crossed(&tg3d2));
                                t2 /= vectg.magnitude();
                                t2 /= normale.crossed(&tg3d2).magnitude();
                                let vtxorien2 = domain.orientation_vertex(ps2.vertex()?);
                                let lt = if t2.abs() <= TOLE {
                                    tobeverified = true;
                                    Orientation::External
                                } else {
                                    let lt = if (t2 > 0.0 && o2 == Orientation::Forward)
                                        || (t2 < 0.0 && o2 == Orientation::Reversed)
                                    {
                                        Orientation::Forward
                                    } else {
                                        Orientation::Reversed
                                    };
                                    if o2 == Orientation::Reversed {
                                        tg3d2.reverse();
                                    }
                                    lt
                                };
                                comptrans.compare(
                                    TOLE,
                                    &Dir::from_xyz(tg3d2.xyz())?,
                                    &bidnorm,
                                    0.0,
                                    lt,
                                    vtxorien2,
                                );
                            }
                            destination[k] = seqlength + 1;
                        }
                    }
                }
                let mut fairpt = true;
                if !ispassing {
                    let before = comptrans.state_before();
                    let after = comptrans.state_after();
                    if before == State::Unknown || after == State::Unknown {
                        fairpt = false;
                    } else if before == State::In {
                        if after == State::In {
                            ispassing = true;
                        } else {
                            vectg.reverse();
                            dirtg.reverse();
                        }
                    } else if after != State::In {
                        fairpt = false;
                    }
                }
                let _ = tobeverified;
                if fairpt {
                    ppoint.set_directions(vectg, dirtg);
                    ppoint.set_passing(ispassing);
                    seqpdep.push(ppoint);
                    seqlength += 1;
                } else {
                    for d_i in &mut destination[i..=nb_points] {
                        if *d_i == seqlength + 1 {
                            *d_i = -*d_i;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

fn compute_transition_on_line(
    sfunc: &mut SurfFunction,
    surf: &Surface,
    u: f64,
    v: f64,
    tgline: &Vec3,
) -> TypeTrans {
    let Ok(sd) = surf.d1(u, v) else {
        return TypeTrans::Undecided;
    };
    let (d1u, d1v) = (sd.d1u, sd.d1v);
    let d1u_t = d1u.dot(tgline);
    let d1v_t = d1v.dot(tgline);
    let normu2 = d1u.dot(&d1u);
    let normv2 = d1v.dot(&d1v);
    let d1ud1v = d1u.dot(&d1v);
    let det = normu2 * normv2 - d1ud1v * d1ud1v;
    if det < precision::REAL_EPSILON {
        return TypeTrans::Undecided;
    }
    let alpha = (d1u_t * normv2 - d1v_t * d1ud1v) / det;
    let beta = (normu2 * d1v_t - d1ud1v * d1u_t) / det;
    let mut x = Vector::new(1, 2);
    let mut df = Matrix::new(1, 1, 1, 2);
    x[1] = u;
    x[2] = v;
    sfunc.derivatives(&x, &mut df);
    let det2 = -df[(1, 1)] * beta + df[(1, 2)] * alpha;
    if det2 < precision::REAL_EPSILON {
        return TypeTrans::Undecided;
    }
    if det2 > 0.0 { TypeTrans::Out } else { TypeTrans::In }
}

fn compute_transition_on_gp_line(sfunc: &mut SurfFunction, surf: &Surface, l: &Lin) -> TypeTrans {
    let (p, t) = elclib::d1_lin(0.0, l);
    let Ok(st) = surf.get_type() else { return TypeTrans::Undecided };
    let (u, v) = match st {
        SurfaceType::Cylinder => surf.cylinder().map(|c| elslib::parameters_cylinder(&c, &p)).unwrap_or((0.0, 0.0)),
        SurfaceType::Cone => surf.cone().map(|c| elslib::parameters_cone(&c, &p)).unwrap_or((0.0, 0.0)),
        SurfaceType::Sphere => surf.sphere().map(|c| elslib::parameters_sphere(&c, &p)).unwrap_or((0.0, 0.0)),
        _ => (0.0, 0.0),
    };
    compute_transition_on_line(sfunc, surf, u, v, &t)
}

fn compute_transition_on_gp_circle(sfunc: &mut SurfFunction, surf: &Surface, c: &Circ) -> TypeTrans {
    let (p, t) = elclib::d1_circ(0.0, c);
    let Ok(st) = surf.get_type() else { return TypeTrans::Undecided };
    let (u, v) = match st {
        SurfaceType::Cylinder => surf.cylinder().map(|s| elslib::parameters_cylinder(&s, &p)).unwrap_or((0.0, 0.0)),
        SurfaceType::Cone => surf.cone().map(|s| elslib::parameters_cone(&s, &p)).unwrap_or((0.0, 0.0)),
        SurfaceType::Sphere => surf.sphere().map(|s| elslib::parameters_sphere(&s, &p)).unwrap_or((0.0, 0.0)),
        _ => (0.0, 0.0),
    };
    compute_transition_on_line(sfunc, surf, u, v, &t)
}

fn find_line(
    line: &ContapLine,
    surf: &Surface,
    pt2d: &Pnt2d,
) -> Result<(bool, Pnt, f64, Vec3, Vec3)> {
    let (ptref, norm) = surf_props::normale(surf, pt2d.x(), pt2d.y())?;
    let (para, pt, tg) = match line.type_contour() {
        IType::Lin => {
            let lin = line.line()?;
            let para = elclib::line_parameter(&occt_gp::Ax1::new(*lin.location(), *lin.direction()), &ptref);
            let (pt, tg) = elclib::d1_lin(para, &lin);
            (para, pt, tg)
        }
        IType::Circle => {
            let cir = line.circle()?;
            let para = elclib::circle_parameter(cir.position(), &ptref);
            let (pt, tg) = elclib::d1_circ(para, &cir);
            (para, pt, tg)
        }
        _ => return Ok((false, ptref, 0.0, Vec3::new(0.0, 0.0, 0.0), norm)),
    };
    Ok((pt.square_distance(&ptref) <= TOL_PETIT, ptref, para, tg, norm))
}

fn put_points_on_line(solrst: &Search, surf: &Surface, slin: &mut [ContapLine]) -> Result<()> {
    let nb_points = solrst.nb_points();
    for line in slin.iter_mut() {
        for i in 1..=nb_points {
            let pstart = solrst.point(i);
            let thearc = pstart.arc().clone();
            let theparam = pstart.parameter();
            let c1 = thearc.d1(theparam)?; let (pt2d, d2d) = (c1.p, c1.d1);
            let (goon, ptonsurf, paramlin, vectg, normale) = find_line(line, surf, &pt2d)?;
            if goon {
                let sd = surf.d1(pt2d.x(), pt2d.y())?; let (d1u, d1v) = (sd.d1u, sd.d1v);
                let mut pp = ContapPoint::from_pnt(ptonsurf, pt2d.x(), pt2d.y());
                let mut tl = Transition::default();
                let mut ta = Transition::default();
                if normale.magnitude() >= precision::REAL_EPSILON {
                    let mut tgtrst = if d2d.y().abs() <= precision::confusion() {
                        let mut v = d1v.crossed(&normale);
                        if d2d.x() < 0.0 {
                            v.reverse();
                        }
                        v
                    } else {
                        d1u * d2d.x() + d1v * d2d.y()
                    };
                    let _ = &mut tgtrst;
                    if let Ok(nd) = Dir::from_xyz(normale.xyz()) { make_transition(&vectg, &tgtrst, &nd, &mut tl, &mut ta); }
                }
                pp.set_arc(thearc, theparam, tl, ta);
                pp.set_parameter(paramlin);
                if !pstart.is_new() {
                    if let Ok(v) = pstart.vertex() {
                        pp.set_vertex(v.clone());
                    }
                }
                line.add_vertex(pp);
            }
        }
    }
    Ok(())
}

fn process_segments(
    solrst: &Search,
    slin: &mut Vec<ContapLine>,
    tol_arc: f64,
    sfunc: &mut SurfFunction,
    surf: &Surface,
    domain: &mut TopolTool,
) -> Result<()> {
    for i in 1..=solrst.nb_segments() {
        let seg = solrst.segment(i);
        let mut theline = ContapLine::new();
        theline.set_arc(seg.curve().clone());
        let mut dofirst = seg.has_first_point();
        let mut dolast = seg.has_last_point();
        let pf = if dofirst { Some(seg.first_point()?.clone()) } else { None };
        let pl = if dolast { Some(seg.last_point()?.clone()) } else { None };
        let paramf = pf.as_ref().map_or(0.0, |p| p.parameter());
        let paraml = pl.as_ref().map_or(0.0, |p| p.parameter());
        let u = match (dofirst, dolast) {
            (true, true) => (paramf + paraml) * 0.5,
            (true, false) => paramf + 1.0,
            (false, true) => paraml - 1.0,
            (false, false) => 0.0,
        };
        let c1 = seg.curve().d1(u)?; let (p2d, d2d) = (c1.p, c1.d1);
        let sd = surf.d1(p2d.x(), p2d.y())?; let (d1u, d1v) = (sd.d1u, sd.d1v);
        let tgline = d1u * d2d.x() + d1v * d2d.y();
        let tral = compute_transition_on_line(sfunc, surf, p2d.x(), p2d.y(), &tgline);
        theline.set_transition_on_s(tral);

        if dofirst || dolast {
            for line in slin.iter_mut() {
                let mut procf = false;
                let mut procl = false;
                for k in 1..=line.nb_vertex() {
                    if dofirst {
                        if let Some(ref pstart) = pf {
                            if line.vertex(k).value().distance(&pstart.value()) <= tol_arc {
                                line.vertex_mut(k).set_multiple();
                                let mut pv = line.vertex(k).clone();
                                pv.set_parameter(paramf);
                                theline.add_vertex(pv);
                                procf = true;
                            }
                        }
                    }
                    if dolast {
                        if let Some(ref pstart) = pl {
                            if line.vertex(k).value().distance(&pstart.value()) <= tol_arc {
                                line.vertex_mut(k).set_multiple();
                                let mut pv = line.vertex(k).clone();
                                pv.set_parameter(paraml);
                                theline.add_vertex(pv);
                                procl = true;
                            }
                        }
                    }
                }
                if procf { dofirst = false; }
                if procl { dolast = false; }
            }
        }
        if dofirst {
            if let Some(ref pstart) = pf {
                let p = seg.curve().value(paramf)?;
                let mut pv = ContapPoint::from_pnt(pstart.value(), p.x(), p.y());
                pv.set_parameter(paramf);
                if !pstart.is_new() {
                    if let Ok(v) = pstart.vertex() {
                        pv.set_vertex(v.clone());
                    }
                }
                theline.add_vertex(pv);
            }
        }
        if dolast {
            if let Some(ref pstart) = pl {
                let p = seg.curve().value(paraml)?;
                let mut pv = ContapPoint::from_pnt(pstart.value(), p.x(), p.y());
                pv.set_parameter(paraml);
                if !pstart.is_new() {
                    if let Ok(v) = pstart.vertex() {
                        pv.set_vertex(v.clone());
                    }
                }
                theline.add_vertex(pv);
            }
        }
        if seg.has_first_point() && seg.has_last_point() {
            compute_internal_points_on_rstr(&mut theline, paramf, paraml, sfunc, surf);
        }
        line_constructor(slin, domain, &theline, surf)?;
    }
    Ok(())
}

fn compute_internal_points_on_rstr(
    line: &mut ContapLine,
    paramf: f64,
    paraml: f64,
    sfunc: &SurfFunction,
    surf: &Surface,
) {
    if line.type_contour() != IType::Restriction {
        return;
    }
    let thearc: HCurve2d = match line.arc() {
        Ok(a) => a.clone(),
        Err(_) => return,
    };
    let nbpnts = hcont_tool::nb_samples_on_arc(&thearc);
    if nbpnts < 2 {
        return;
    }
    let typ = sfunc.function_type();
    let toler = thearc.resolution(precision::confusion());
    let mut vecregard = Vec3::from_dir(&sfunc.direction());
    let mut vecref = Vec3::new(0.0, 0.0, 0.0);
    let mut indexinf = 1usize;
    let mut found = false;
    let mut paraminf = paramf;

    while indexinf <= nbpnts && !found {
        paraminf = ((nbpnts - indexinf) as f64 * paramf + (indexinf - 1) as f64 * paraml)
            / (nbpnts - 1) as f64;
        if let Ok(c1) = thearc.d1(paraminf) {
            let (p2d, d2d) = (c1.p, c1.d1);
            if let Ok(sd) = surf.d1(p2d.x(), p2d.y()) {
                let (pcour, d1u, d1v) = (sd.p, sd.d1u, sd.d1v);
                let tgt = d1u * d2d.x() + d1v * d2d.y();
                if tgt.magnitude() > gp::resolution() {
                    if typ == TFunction::ContourPrs || typ == TFunction::DraftPrs {
                        vecregard = Vec3::from_points(&sfunc.eye(), &pcour);
                    }
                    vecref = vecregard.crossed(&tgt);
                    if vecref.magnitude() > gp::resolution() {
                        found = true;
                        break;
                    }
                }
            }
        }
        indexinf += 1;
    }
    if !found {
        return;
    }

    let mut indexsup = indexinf + 1;
    while indexsup <= nbpnts {
        let paramsup_val = ((nbpnts - indexsup) as f64 * paramf + (indexsup - 1) as f64 * paraml)
            / (nbpnts - 1) as f64;
        let mut vectest = Vec3::new(0.0, 0.0, 0.0);
        if let Ok(c1) = thearc.d1(paramsup_val) {
            let (p2d, d2d) = (c1.p, c1.d1);
            if let Ok(sd) = surf.d1(p2d.x(), p2d.y()) {
                let (pcour, d1u, d1v) = (sd.p, sd.d1u, sd.d1v);
                let tgt = d1u * d2d.x() + d1v * d2d.y();
                if tgt.magnitude() > gp::resolution() {
                    if typ == TFunction::ContourPrs || typ == TFunction::DraftPrs {
                        vecregard = Vec3::from_points(&sfunc.eye(), &pcour);
                    }
                    vectest = vecregard.crossed(&tgt);
                }
            }
        }
        if vectest.magnitude() <= gp::resolution() {
            indexsup += 1;
            continue;
        }
        if vectest.dot(&vecref) < 0.0 {
            let mut pinf = paraminf;
            let mut psup = paramsup_val;
            let mut paramp = 0.0;
            let mut p2d_sol = Pnt2d::new(0.0, 0.0);
            let mut pcour_sol = Pnt::new(0.0, 0.0, 0.0);
            for _ in 0..64 {
                paramp = (pinf + psup) * 0.5;
                let Ok(c1) = thearc.d1(paramp) else { break }; let (p2d, d2d) = (c1.p, c1.d1);
                let Ok(sd) = surf.d1(p2d.x(), p2d.y()) else { break }; let (pcour, d1u, d1v) = (sd.p, sd.d1u, sd.d1v);
                p2d_sol = p2d;
                pcour_sol = pcour;
                let tgt = d1u * d2d.x() + d1v * d2d.y();
                let vtestb = if tgt.magnitude() > gp::resolution() {
                    if typ == TFunction::ContourPrs || typ == TFunction::DraftPrs {
                        vecregard = Vec3::from_points(&sfunc.eye(), &pcour);
                    }
                    vecregard.crossed(&tgt)
                } else {
                    Vec3::new(0.0, 0.0, 0.0)
                };
                if vtestb.magnitude() <= gp::resolution()
                    || (paramp - pinf).abs() <= toler
                    || (paramp - psup).abs() <= toler
                {
                    break;
                } else if vtestb.dot(&vecref) < 0.0 {
                    psup = paramp;
                } else {
                    pinf = paramp;
                }
            }
            let mut ok = true;
            for i in 1..=line.nb_vertex() {
                if (line.vertex(i).parameter_on_line() - paramp).abs() <= toler {
                    line.vertex_mut(i).set_internal();
                    ok = false;
                }
            }
            if ok {
                let mut internalp = ContapPoint::from_pnt(pcour_sol, p2d_sol.x(), p2d_sol.y());
                internalp.set_parameter(paramp);
                internalp.set_internal();
                line.add_vertex(internalp);
            }
        }
        vecref = vectest;
        paraminf = paramsup_val;
        indexsup += 1;
    }
}

fn compute_internal_points(
    line: &mut ContapLine,
    sfunc: &mut SurfFunction,
    surf: &Surface,
    ureso: f64,
    vreso: f64,
) {
    if line.type_contour() != IType::Walking {
        return;
    }
    let mut nbpnts = line.nb_pnts();
    if nbpnts < 2 {
        return;
    }
    let typ = sfunc.function_type();
    let mut toler = Vector::new(1, 2);
    toler[1] = ureso;
    toler[2] = vreso;
    let mut infb = Vector::new(1, 2);
    let mut supb = Vector::new(1, 2);
    infb[1] = surf.first_u_parameter();
    infb[2] = surf.first_v_parameter();
    supb[1] = surf.last_u_parameter();
    supb[2] = surf.last_v_parameter();
    let mut xinf = Vector::new(1, 2);
    let mut xsup = Vector::new(1, 2);
    let mut x = Vector::new(1, 2);
    let mut f = Vector::new(1, 1);
    let mut df = Matrix::new(1, 1, 1, 2);
    let mut rsnld = FunctionSetRoot::new(sfunc, 30);
    rsnld.set_tolerance(&toler);

    let mut vecregard = Vec3::from_dir(&sfunc.direction());
    let mut vecref = Vec3::new(0.0, 0.0, 0.0);
    let mut indexinf = 1usize;
    let mut found = false;
    while indexinf <= nbpnts && !found {
        let (_, _, u, v) = line.point(indexinf).parameters();
        xinf[1] = u;
        xinf[2] = v;
        sfunc.values(&xinf, &mut f, &mut df);
        if !sfunc.is_tangent().unwrap_or(true) {
            if let Ok(tgt) = sfunc.direction_3d() {
                if typ == TFunction::ContourPrs || typ == TFunction::DraftPrs {
                    vecregard = Vec3::from_points(&sfunc.eye(), line.point(indexinf).value());
                }
                vecref = vecregard.crossed(&tgt);
                if vecref.magnitude() > gp::resolution() {
                    found = true;
                    break;
                }
            }
        }
        indexinf += 1;
    }
    if !found {
        return;
    }

    let mut indexsup = indexinf + 1;
    while indexsup <= nbpnts {
        let (_, _, u, v) = line.point(indexsup).parameters();
        xsup[1] = u;
        xsup[2] = v;
        sfunc.values(&xsup, &mut f, &mut df);
        let vectest = if !sfunc.is_tangent().unwrap_or(true) {
            if let Ok(tgt) = sfunc.direction_3d() {
                if typ == TFunction::ContourPrs || typ == TFunction::DraftPrs {
                    vecregard = Vec3::from_points(&sfunc.eye(), line.point(indexsup).value());
                }
                vecregard.crossed(&tgt)
            } else {
                Vec3::new(0.0, 0.0, 0.0)
            }
        } else {
            Vec3::new(0.0, 0.0, 0.0)
        };
        if vectest.magnitude() <= gp::resolution() {
            indexsup += 1;
            continue;
        }
        if vectest.dot(&vecref) < 0.0 {
            let mut ok = false;
            for _ in 0..40 {
                let coef = 2.0 / 3.0;
                x[1] = xinf[1] + coef * (xsup[1] - xinf[1]);
                x[2] = xinf[2] + coef * (xsup[2] - xinf[2]);
                rsnld.perform_bounded(sfunc, &x, &infb, &supb, false);
                if !rsnld.is_done() {
                    break;
                }
                match rsnld.root() {
                    Ok(sol) => {
                        x[1] = sol[1];
                        x[2] = sol[2];
                    }
                    Err(_) => break,
                }
                sfunc.values(&x, &mut f, &mut df);
                if f[1].abs() > sfunc.tolerance() {
                    break;
                }
                let vtestb = if !sfunc.is_tangent().unwrap_or(true) {
                    if let Ok(tgt) = sfunc.direction_3d() {
                        if typ == TFunction::ContourPrs || typ == TFunction::DraftPrs {
                            vecregard = Vec3::from_points(&sfunc.eye(), &sfunc.point());
                        }
                        vecregard.crossed(&tgt)
                    } else {
                        Vec3::new(0.0, 0.0, 0.0)
                    }
                } else {
                    Vec3::new(0.0, 0.0, 0.0)
                };
                if vtestb.magnitude() <= gp::resolution()
                    || ((x[1] - xinf[1]).abs() <= toler[1] && (x[2] - xinf[2]).abs() <= toler[2])
                    || ((x[1] - xsup[1]).abs() <= toler[1] && (x[2] - xsup[2]).abs() <= toler[2])
                {
                    ok = true;
                    break;
                } else if vtestb.dot(&vecref) < 0.0 {
                    xsup[1] = x[1];
                    xsup[2] = x[2];
                } else {
                    xinf[1] = x[1];
                    xinf[2] = x[2];
                }
            }
            if ok {
                let mut paramp = indexinf as f64;
                let mut newpoint = false;
                let (_, _, u0, v0) = line.point(indexinf).parameters();
                let mut vinf = Vec2d::new(x[1] - u0, x[2] - v0);
                if vinf.x().abs() > toler[1] || vinf.y().abs() > toler[2] {
                    let mut index = indexinf + 1;
                    while index <= indexsup {
                        let (_, _, ui, vi) = line.point(index).parameters();
                        let vsup = Vec2d::new(x[1] - ui, x[2] - vi);
                        if vsup.x().abs() <= toler[1] && vsup.y().abs() <= toler[2] {
                            paramp = index as f64;
                            break;
                        } else if vinf.dot(&vsup) < 0.0 {
                            paramp = index as f64;
                            let mut pt2s = PntOn2S::new();
                            pt2s.set_value_on(&sfunc.point(), false, x[1], x[2]);
                            if let Some(ref mut c) = line.curv {
                                c.insert_before(index as i32, &pt2s);
                            }
                            for v in 1..=line.nb_vertex() {
                                let vp = line.vertex(v).parameter_on_line();
                                if vp >= index as f64 {
                                    line.vertex_mut(v).set_parameter(vp + 1.0);
                                }
                            }
                            nbpnts += 1;
                            indexsup += 1;
                            newpoint = true;
                            break;
                        } else {
                            vinf = vsup;
                        }
                        index += 1;
                    }
                }
                if !newpoint {
                    newpoint = true;
                    for v in 1..=line.nb_vertex() {
                        if line.vertex(v).parameter_on_line() == paramp {
                            line.vertex_mut(v).set_internal();
                            newpoint = false;
                        }
                    }
                }
                if newpoint && paramp > 1.0 && paramp < nbpnts as f64 {
                    let mut internalp = ContapPoint::from_pnt(sfunc.point(), x[1], x[2]);
                    internalp.set_parameter(paramp);
                    internalp.set_internal();
                    line.add_vertex(internalp);
                }
            }
            let (_, _, us, vs) = line.point(indexsup).parameters();
            xsup[1] = us;
            xsup[2] = vs;
        }
        vecref = vectest;
        indexinf = indexsup;
        indexsup += 1;
        xinf[1] = xsup[1];
        xinf[2] = xsup[2];
    }
}
