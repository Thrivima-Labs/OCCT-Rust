// Copyright (c) 1993-1999 Matra Datavision
// Copyright (c) 1999-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Port of OCCT 8.0.2 `ModelingAlgorithms/TKFillet/ChFiKPart`.

pub mod ch_asym_pln_con;
pub mod ch_asym_pln_cyl;
pub mod ch_asym_pln_pln;
pub mod ch_pln_con;
pub mod ch_pln_cyl;
pub mod ch_pln_pln;
pub mod cs;
pub mod fcts;
pub mod fil_pln_con;
pub mod fil_pln_cyl;
pub mod fil_pln_pln;
pub mod rotule;
pub mod sphere;

pub use ch_asym_pln_con::make_ch_asym_pln_con;
pub use ch_asym_pln_cyl::{make_ch_asym_pln_cyl_circ, make_ch_asym_pln_cyl_lin};
pub use ch_asym_pln_pln::make_ch_asym_pln_pln;
pub use ch_pln_con::make_chamfer_pln_con;
pub use ch_pln_cyl::{make_chamfer_pln_cyl_circ, make_chamfer_pln_cyl_lin};
pub use ch_pln_pln::make_chamfer_pln_pln;
pub use cs::corner_spine;
pub use fcts::{in_period, pcurve, proj_pc, ChFiKPartDS};
pub use fil_pln_con::make_fillet_pln_con;
pub use fil_pln_cyl::{make_fillet_pln_cyl_circ, make_fillet_pln_cyl_lin};
pub use fil_pln_pln::make_fillet_pln_pln;
pub use rotule::make_rotule;
pub use sphere::make_sphere;

use occt_brepadaptor::SurfaceAdaptor;
use occt_geom::{CurveType, SurfaceType};
use occt_gp::Pnt2d;
use occt_topo::Orientation;

use crate::chfids::{ChFiDSChamfSpine, ChFiDSFilSpine, ChFiDSSurfData, ChamfMethod};
use crate::error::{Error, Result};

/// Spine kind passed to `compute` (stands in for `occ::down_cast<ChFiDS_FilSpine/ChFiDS_ChamfSpine>`).
pub enum ComputeSpine<'a> {
    Fillet(&'a mut ChFiDSFilSpine),
    Chamfer(&'a mut ChFiDSChamfSpine),
}

/// Port of `ChFiKPart_ComputeData::Compute`.
#[allow(clippy::too_many_arguments)]
pub fn compute(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    s1: &SurfaceAdaptor,
    s2: &SurfaceAdaptor,
    or1: Orientation,
    or2: Orientation,
    sp: ComputeSpine<'_>,
    iedge: usize,
) -> Result<bool> {
    let wref = 0.0;
    let typ1 = s1.get_type()?;
    let typ2 = s2.get_type()?;

    let or_face1 = Orientation::Forward;
    let or_face2 = Orientation::Forward;

    match sp {
        ComputeSpine::Fillet(spine) => {
            let ctyp = spine.current_elementary_spine(iedge)?.get_type();
            let radius = spine.radius_on_index(iedge)?;
            match (typ1, typ2) {
                (SurfaceType::Plane, SurfaceType::Plane) => make_fillet_pln_pln(
                    dstr,
                    data,
                    &s1.plane()?,
                    &s2.plane()?,
                    or1,
                    or2,
                    radius,
                    &spine.line()?,
                    wref,
                    or_face1,
                ),
                (SurfaceType::Plane, SurfaceType::Cylinder) => {
                    if ctyp == CurveType::Line {
                        make_fillet_pln_cyl_lin(
                            dstr,
                            data,
                            &s1.plane()?,
                            &s2.cylinder()?,
                            s2.first_u_parameter(),
                            s2.last_u_parameter(),
                            or1,
                            or2,
                            radius,
                            &spine.line()?,
                            wref,
                            or_face1,
                            true,
                        )
                    } else {
                        make_fillet_pln_cyl_circ(
                            dstr,
                            data,
                            &s1.plane()?,
                            &s2.cylinder()?,
                            s2.first_u_parameter(),
                            s2.last_u_parameter(),
                            or1,
                            or2,
                            radius,
                            &spine.circle()?,
                            wref,
                            or_face1,
                            true,
                        )
                    }
                }
                (SurfaceType::Cylinder, SurfaceType::Plane) => {
                    if ctyp == CurveType::Line {
                        make_fillet_pln_cyl_lin(
                            dstr,
                            data,
                            &s2.plane()?,
                            &s1.cylinder()?,
                            s1.first_u_parameter(),
                            s1.last_u_parameter(),
                            or2,
                            or1,
                            radius,
                            &spine.line()?,
                            wref,
                            or_face2,
                            false,
                        )
                    } else {
                        make_fillet_pln_cyl_circ(
                            dstr,
                            data,
                            &s2.plane()?,
                            &s1.cylinder()?,
                            s1.first_u_parameter(),
                            s1.last_u_parameter(),
                            or2,
                            or1,
                            radius,
                            &spine.circle()?,
                            wref,
                            or_face2,
                            false,
                        )
                    }
                }
                (SurfaceType::Plane, SurfaceType::Cone) => make_fillet_pln_con(
                    dstr,
                    data,
                    &s1.plane()?,
                    &s2.cone()?,
                    s2.first_u_parameter(),
                    s2.last_u_parameter(),
                    or1,
                    or2,
                    radius,
                    &spine.circle()?,
                    wref,
                    or_face1,
                    true,
                ),
                (SurfaceType::Cone, SurfaceType::Plane) => make_fillet_pln_con(
                    dstr,
                    data,
                    &s2.plane()?,
                    &s1.cone()?,
                    s1.first_u_parameter(),
                    s1.last_u_parameter(),
                    or2,
                    or1,
                    radius,
                    &spine.circle()?,
                    wref,
                    or_face2,
                    false,
                ),
                _ => Err(Error::NotImplemented("particular case not written")),
            }
        }
        ComputeSpine::Chamfer(cspine) => {
            let ctyp = cspine.current_elementary_spine(iedge)?.get_type();
            let mode = cspine.mode();
            match cspine.is_chamfer() {
                ChamfMethod::Sym => {
                    let dis = cspine.get_dist()?;
                    match (typ1, typ2) {
                        (SurfaceType::Plane, SurfaceType::Plane) => make_chamfer_pln_pln(
                            dstr,
                            data,
                            mode,
                            &s1.plane()?,
                            &s2.plane()?,
                            or1,
                            or2,
                            dis,
                            dis,
                            &cspine.line()?,
                            wref,
                            or_face1,
                        ),
                        (SurfaceType::Plane, SurfaceType::Cylinder) => {
                            if ctyp == CurveType::Circle {
                                make_chamfer_pln_cyl_circ(
                                    dstr,
                                    data,
                                    mode,
                                    &s1.plane()?,
                                    &s2.cylinder()?,
                                    s2.first_u_parameter(),
                                    s2.last_u_parameter(),
                                    or1,
                                    or2,
                                    dis,
                                    dis,
                                    &cspine.circle()?,
                                    wref,
                                    or_face1,
                                    true,
                                )
                            } else {
                                make_chamfer_pln_cyl_lin(
                                    dstr,
                                    data,
                                    mode,
                                    &s1.plane()?,
                                    &s2.cylinder()?,
                                    s2.first_u_parameter(),
                                    s2.last_u_parameter(),
                                    or1,
                                    or2,
                                    dis,
                                    dis,
                                    &cspine.line()?,
                                    wref,
                                    or_face1,
                                    true,
                                )
                            }
                        }
                        (SurfaceType::Cylinder, SurfaceType::Plane) => {
                            if ctyp == CurveType::Circle {
                                make_chamfer_pln_cyl_circ(
                                    dstr,
                                    data,
                                    mode,
                                    &s2.plane()?,
                                    &s1.cylinder()?,
                                    s1.first_u_parameter(),
                                    s1.last_u_parameter(),
                                    or2,
                                    or1,
                                    dis,
                                    dis,
                                    &cspine.circle()?,
                                    wref,
                                    or_face2,
                                    false,
                                )
                            } else {
                                make_chamfer_pln_cyl_lin(
                                    dstr,
                                    data,
                                    mode,
                                    &s2.plane()?,
                                    &s1.cylinder()?,
                                    s1.first_u_parameter(),
                                    s1.last_u_parameter(),
                                    or2,
                                    or1,
                                    dis,
                                    dis,
                                    &cspine.line()?,
                                    wref,
                                    or_face2,
                                    false,
                                )
                            }
                        }
                        (SurfaceType::Plane, SurfaceType::Cone) => make_chamfer_pln_con(
                            dstr,
                            data,
                            mode,
                            &s1.plane()?,
                            &s2.cone()?,
                            s2.first_u_parameter(),
                            s2.last_u_parameter(),
                            or1,
                            or2,
                            dis,
                            dis,
                            &cspine.circle()?,
                            wref,
                            or_face1,
                            true,
                        ),
                        (SurfaceType::Cone, SurfaceType::Plane) => make_chamfer_pln_con(
                            dstr,
                            data,
                            mode,
                            &s2.plane()?,
                            &s1.cone()?,
                            s1.first_u_parameter(),
                            s1.last_u_parameter(),
                            or2,
                            or1,
                            dis,
                            dis,
                            &cspine.circle()?,
                            wref,
                            or_face2,
                            false,
                        ),
                        _ => Err(Error::NotImplemented("particular case not written")),
                    }
                }
                ChamfMethod::TwoDist => {
                    let (dis1, dis2) = cspine.dists()?;
                    match (typ1, typ2) {
                        (SurfaceType::Plane, SurfaceType::Plane) => make_chamfer_pln_pln(
                            dstr,
                            data,
                            mode,
                            &s1.plane()?,
                            &s2.plane()?,
                            or1,
                            or2,
                            dis1,
                            dis2,
                            &cspine.line()?,
                            wref,
                            or_face1,
                        ),
                        (SurfaceType::Plane, SurfaceType::Cylinder) => {
                            if ctyp == CurveType::Circle {
                                make_chamfer_pln_cyl_circ(
                                    dstr,
                                    data,
                                    mode,
                                    &s1.plane()?,
                                    &s2.cylinder()?,
                                    s2.first_u_parameter(),
                                    s2.last_u_parameter(),
                                    or1,
                                    or2,
                                    dis1,
                                    dis2,
                                    &cspine.circle()?,
                                    wref,
                                    or_face1,
                                    true,
                                )
                            } else {
                                make_chamfer_pln_cyl_lin(
                                    dstr,
                                    data,
                                    mode,
                                    &s1.plane()?,
                                    &s2.cylinder()?,
                                    s2.first_u_parameter(),
                                    s2.last_u_parameter(),
                                    or1,
                                    or2,
                                    dis1,
                                    dis2,
                                    &cspine.line()?,
                                    wref,
                                    or_face1,
                                    true,
                                )
                            }
                        }
                        (SurfaceType::Cylinder, SurfaceType::Plane) => {
                            if ctyp == CurveType::Circle {
                                make_chamfer_pln_cyl_circ(
                                    dstr,
                                    data,
                                    mode,
                                    &s2.plane()?,
                                    &s1.cylinder()?,
                                    s1.first_u_parameter(),
                                    s1.last_u_parameter(),
                                    or2,
                                    or1,
                                    dis2,
                                    dis1,
                                    &cspine.circle()?,
                                    wref,
                                    or_face2,
                                    false,
                                )
                            } else {
                                make_chamfer_pln_cyl_lin(
                                    dstr,
                                    data,
                                    mode,
                                    &s2.plane()?,
                                    &s1.cylinder()?,
                                    s1.first_u_parameter(),
                                    s1.last_u_parameter(),
                                    or2,
                                    or1,
                                    dis2,
                                    dis1,
                                    &cspine.line()?,
                                    wref,
                                    or_face2,
                                    false,
                                )
                            }
                        }
                        (SurfaceType::Plane, SurfaceType::Cone) => make_chamfer_pln_con(
                            dstr,
                            data,
                            mode,
                            &s1.plane()?,
                            &s2.cone()?,
                            s2.first_u_parameter(),
                            s2.last_u_parameter(),
                            or1,
                            or2,
                            dis1,
                            dis2,
                            &cspine.circle()?,
                            wref,
                            or_face1,
                            true,
                        ),
                        (SurfaceType::Cone, SurfaceType::Plane) => make_chamfer_pln_con(
                            dstr,
                            data,
                            mode,
                            &s2.plane()?,
                            &s1.cone()?,
                            s1.first_u_parameter(),
                            s1.last_u_parameter(),
                            or2,
                            or1,
                            dis1,
                            dis2,
                            &cspine.circle()?,
                            wref,
                            or_face2,
                            false,
                        ),
                        _ => Err(Error::NotImplemented("particular case not written")),
                    }
                }
                ChamfMethod::DistAngle => {
                    let (dis, angle) = cspine.get_dist_angle()?;
                    let dis_on_p = true;
                    match (typ1, typ2) {
                        (SurfaceType::Plane, SurfaceType::Plane) => make_ch_asym_pln_pln(
                            dstr,
                            data,
                            &s1.plane()?,
                            &s2.plane()?,
                            or1,
                            or2,
                            dis,
                            angle,
                            &cspine.line()?,
                            wref,
                            or_face1,
                            dis_on_p,
                        ),
                        (SurfaceType::Plane, SurfaceType::Cylinder) => {
                            if ctyp == CurveType::Circle {
                                make_ch_asym_pln_cyl_circ(
                                    dstr,
                                    data,
                                    &s1.plane()?,
                                    &s2.cylinder()?,
                                    s2.first_u_parameter(),
                                    s2.last_u_parameter(),
                                    or1,
                                    or2,
                                    dis,
                                    angle,
                                    &cspine.circle()?,
                                    wref,
                                    or_face1,
                                    true,
                                    dis_on_p,
                                )
                            } else {
                                make_ch_asym_pln_cyl_lin(
                                    dstr,
                                    data,
                                    &s1.plane()?,
                                    &s2.cylinder()?,
                                    s2.first_u_parameter(),
                                    s2.last_u_parameter(),
                                    or1,
                                    or2,
                                    dis,
                                    angle,
                                    &cspine.line()?,
                                    wref,
                                    or_face1,
                                    true,
                                    dis_on_p,
                                )
                            }
                        }
                        (SurfaceType::Cylinder, SurfaceType::Plane) => {
                            if ctyp == CurveType::Circle {
                                make_ch_asym_pln_cyl_circ(
                                    dstr,
                                    data,
                                    &s2.plane()?,
                                    &s1.cylinder()?,
                                    s1.first_u_parameter(),
                                    s1.last_u_parameter(),
                                    or2,
                                    or1,
                                    dis,
                                    angle,
                                    &cspine.circle()?,
                                    wref,
                                    or_face2,
                                    false,
                                    dis_on_p,
                                )
                            } else {
                                make_ch_asym_pln_cyl_lin(
                                    dstr,
                                    data,
                                    &s2.plane()?,
                                    &s1.cylinder()?,
                                    s1.first_u_parameter(),
                                    s1.last_u_parameter(),
                                    or2,
                                    or1,
                                    dis,
                                    angle,
                                    &cspine.line()?,
                                    wref,
                                    or_face2,
                                    false,
                                    dis_on_p,
                                )
                            }
                        }
                        (SurfaceType::Plane, SurfaceType::Cone) => make_ch_asym_pln_con(
                            dstr,
                            data,
                            &s1.plane()?,
                            &s2.cone()?,
                            s2.first_u_parameter(),
                            s2.last_u_parameter(),
                            or1,
                            or2,
                            dis,
                            angle,
                            &cspine.circle()?,
                            wref,
                            or_face1,
                            true,
                            dis_on_p,
                        ),
                        (SurfaceType::Cone, SurfaceType::Plane) => make_ch_asym_pln_con(
                            dstr,
                            data,
                            &s2.plane()?,
                            &s1.cone()?,
                            s1.first_u_parameter(),
                            s1.last_u_parameter(),
                            or2,
                            or1,
                            dis,
                            angle,
                            &cspine.circle()?,
                            wref,
                            or_face2,
                            false,
                            dis_on_p,
                        ),
                        _ => Err(Error::NotImplemented("particular case not written")),
                    }
                }
            }
        }
    }
}

/// Port of `ChFiKPart_ComputeData::ComputeCorner` (toroidal corner between plane and surface).
#[allow(clippy::too_many_arguments)]
pub fn compute_corner_torus(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    s1: &SurfaceAdaptor,
    s2: &SurfaceAdaptor,
    or_face1: Orientation,
    _or_face2: Orientation,
    or1: Orientation,
    or2: Orientation,
    min_rad: f64,
    maj_rad: f64,
    p1s1: Pnt2d,
    p2s1: Pnt2d,
    p1s2: Pnt2d,
    p2s2: Pnt2d,
) -> Result<bool> {
    let typ1 = s1.get_type()?;
    let typ2 = s2.get_type()?;
    if typ1 != SurfaceType::Plane {
        return Err(Error::ConstructionError(
            "la face du conge torique doit etre plane",
        ));
    }

    let (cyl, circ, first, last) =
        corner_spine(s1, s2, p1s1, p1s2, p2s2, maj_rad)?;
    let (cyl, fu, lu) = if typ2 == SurfaceType::Cylinder {
        (s2.cylinder()?, p1s2.x(), p2s2.x())
    } else {
        (cyl, first, last)
    };
    let surfok = make_fillet_pln_cyl_circ(
        dstr,
        data,
        &s1.plane()?,
        &cyl,
        fu,
        lu,
        or1,
        or2,
        min_rad,
        &circ,
        first,
        or_face1,
        true,
    )?;
    if surfok {
        if typ2 != SurfaceType::Cylinder {
            data.change_interference_on_s2()
                .set_pcurve_on_face(Some(pcurve(p1s2, p2s2, first, last)?));
        }
        data.vertex_mut(true, 1)
            .set_point(s1.value(p1s1.x(), p1s1.y())?);
        data.vertex_mut(false, 1)
            .set_point(s1.value(p2s1.x(), p2s1.y())?);
        data.vertex_mut(true, 2)
            .set_point(s2.value(p1s2.x(), p1s2.y())?);
        data.vertex_mut(false, 2)
            .set_point(s2.value(p2s2.x(), p2s2.y())?);
        data.change_interference_on_s1().set_first_parameter(first);
        data.change_interference_on_s1().set_last_parameter(last);
        data.change_interference_on_s2().set_first_parameter(first);
        data.change_interference_on_s2().set_last_parameter(last);
        return Ok(true);
    }
    Ok(false)
}

/// Port of `ChFiKPart_ComputeData::ComputeCorner` (spherical corner).
#[allow(clippy::too_many_arguments)]
pub fn compute_corner_sphere(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    s1: &SurfaceAdaptor,
    s2: &SurfaceAdaptor,
    or_face1: Orientation,
    or_face2: Orientation,
    or1: Orientation,
    or2: Orientation,
    rad: f64,
    ps1: Pnt2d,
    p1s2: Pnt2d,
    p2s2: Pnt2d,
) -> Result<bool> {
    make_sphere(
        dstr, data, s1, s2, or_face1, or_face2, or1, or2, rad, ps1, p1s2, p2s2,
    )
}

/// Port of `ChFiKPart_ComputeData::ComputeCorner` (torus joint / rotule between 3 planes).
#[allow(clippy::too_many_arguments)]
pub fn compute_corner_rotule(
    dstr: &mut ChFiKPartDS,
    data: &mut ChFiDSSurfData,
    s: &SurfaceAdaptor,
    s1: &SurfaceAdaptor,
    s2: &SurfaceAdaptor,
    of_s: Orientation,
    os: Orientation,
    os1: Orientation,
    os2: Orientation,
    radius: f64,
) -> Result<bool> {
    if s.get_type()? != SurfaceType::Plane
        || s1.get_type()? != SurfaceType::Plane
        || s2.get_type()? != SurfaceType::Plane
    {
        return Err(Error::ConstructionError("torus joint only between the planes"));
    }
    make_rotule(
        dstr,
        data,
        &s.plane()?,
        &s1.plane()?,
        &s2.plane()?,
        os,
        os1,
        os2,
        radius,
        of_s,
    )
}
