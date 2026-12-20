//! BRepLib_MakeShell (TKTopAlgo/BRepLib/BRepLib_MakeShell.cxx) and BRepBuilderAPI_MakeShell: a shell of one face per
//! C2 patch of a surface, the patches sharing their iso edges, with 3D curves built, regularity encoded and
//! degenerated edges marked.

use crate::error::Result;
use occt_geom::geom2d::{Curve2d, HCurve2d, Line2d};
use occt_geom::{GeomAdaptorSurface, GeomSurface, HSurface, Shape as Cont, Surface, SurfaceType};
use occt_gp::{precision as prec, Ax2d, Dir2d, Pnt2d};
use occt_topo::brep::tool as bt;
use occt_topo::{Builder, Edge, Explorer, Face, Orientation, Shape, ShapeEnum, Shell};
use std::sync::Arc;

/// BRepLib_ShellError.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ShellError {
    ShellDone,
    EmptyShell,
    DisconnectedShell,
    ShellParametersOutOfRange,
}

impl ShellError {
    pub fn as_i32(self) -> i32 {
        self as i32
    }
}

fn edge(s: &Shape) -> Edge {
    Edge::from_shape_unchecked(s.clone())
}

/// A new edge holding the vertices (when not null) FORWARD and REVERSED. OCCT re-orients its vertex variables in
/// place before adding them; every use re-orients again, so the copies here keep whatever orientation they had.
fn new_edge(b: Builder, vf: &Option<Shape>, vr: &Option<Shape>) -> Result<Shape> {
    let e = b.make_edge_empty();
    if let Some(v) = vf {
        b.add(e.as_shape(), &v.oriented(Orientation::Forward))?;
    }
    if let Some(v) = vr {
        b.add(e.as_shape(), &v.oriented(Orientation::Reversed))?;
    }
    Ok(e.as_shape().clone())
}

/// BRepLib_MakeShell(S, Segment): over the bounds of the surface.
pub fn make_shell(s: &HSurface, segment: bool) -> Result<(ShellError, Option<Shell>)> {
    let (u0, u1, v0, v1) = s.bounds();
    make_shell_bounds(s, u0, u1, v0, v1, segment)
}

/// BRepLib_MakeShell(S, UMin, UMax, VMin, VMax, Segment).
pub fn make_shell_bounds(s: &HSurface, umin: f64, umax: f64, vmin: f64, vmax: f64, segment: bool) -> Result<(ShellError, Option<Shell>)> {
    let bs: HSurface = match s.as_ref() {
        Surface::RectangularTrimmed(rt) => rt.basis_surface().clone(),
        _ => s.clone(),
    };
    let tol = prec::confusion();
    let gs = GeomAdaptorSurface::with_bounds(&bs, umin, umax, vmin, vmax, 0., 0.)?;
    let nu = gs.nb_u_intervals(Cont::C2)? as usize;
    let nv = gs.nb_v_intervals(Cont::C2)? as usize;
    let uperiodic = gs.is_u_periodic();
    let vperiodic = gs.is_v_periodic();
    if nu == 0 || nv == 0 {
        return Ok((ShellError::EmptyShell, None));
    }
    // 1-based as in OCCT: index 0 unused.
    let mut upars = vec![0.0; 1];
    upars.extend(gs.u_intervals(Cont::C2)?);
    let mut vpars = vec![0.0; 1];
    vpars.extend(gs.v_intervals(Cont::C2)?);
    let uisos: Vec<Option<HCurve2d>> = (0..=nu + 1)
        .map(|iu| {
            (iu >= 1 && !prec::is_infinite(upars[iu]))
                .then(|| Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(Pnt2d::new(upars[iu], 0.), Dir2d::DY)))))
        })
        .collect();
    let visos: Vec<Option<HCurve2d>> = (0..=nv + 1)
        .map(|iv| {
            (iv >= 1 && !prec::is_infinite(vpars[iv]))
                .then(|| Arc::new(Curve2d::Line(Line2d::new(Ax2d::new(Pnt2d::new(0., vpars[iv]), Dir2d::DX)))))
        })
        .collect();
    let b = Builder;
    let shell = b.make_shell();
    let mut botedges: Vec<Option<Shape>> = vec![None; nu + 1];
    let mut botvertices: Vec<Option<Shape>> = vec![None; nu + 2];
    let mut fbotedges: Vec<Option<Shape>> = vec![None; nu + 1];
    let mut fbotvertices: Vec<Option<Shape>> = vec![None; nu + 2];
    let mk_vertex = |u: f64, v: f64| -> Result<Option<Shape>> { Ok(Some(b.make_vertex(&s.d0(u, v)?, tol).as_shape().clone())) };
    let mut vrt: Option<Shape> = None;
    let mut vrb: Option<Shape>;
    let mut vlt: Option<Shape>;
    let mut eright: Option<Shape>;
    let mut eleft: Option<Shape>;
    let mut etop: Option<Shape>;
    let mut ebot: Option<Shape>;
    if !prec::is_infinite(vpars[1]) {
        if !prec::is_infinite(upars[1]) {
            vrt = mk_vertex(upars[1], vpars[1])?;
        }
        botvertices[1] = vrt.clone();
        fbotvertices[1] = vrt.clone();
        for iu in 1..=nu {
            vlt = vrt.clone();
            if uperiodic && iu == nu {
                vrt = botvertices[1].clone();
            } else if !prec::is_infinite(upars[iu + 1]) {
                vrt = mk_vertex(upars[iu + 1], vpars[1])?;
            }
            botvertices[iu + 1] = vrt.clone();
            fbotvertices[iu + 1] = vrt.clone();
            let e = new_edge(b, &vlt, &vrt)?;
            botedges[iu] = Some(e.clone());
            fbotedges[iu] = Some(e);
        }
    }
    for iv in 1..=nv {
        vrb = botvertices[1].clone();
        if vperiodic && iv == nv {
            vrt = fbotvertices[1].clone();
        } else {
            vrt = None;
            if !prec::is_infinite(vpars[iv + 1]) && !prec::is_infinite(upars[1]) {
                vrt = mk_vertex(upars[1], vpars[iv + 1])?;
            }
        }
        eright = None;
        if !prec::is_infinite(upars[1]) {
            eright = Some(new_edge(b, &vrb, &vrt)?);
        }
        let fvlt = vrt.clone();
        let feleft = eright.clone();
        for iu in 1..=nu {
            let mut ss: Surface = (*bs).clone();
            if gs.get_type() == SurfaceType::BSplineSurface && segment {
                if let Surface::BSpline(bsp) = &mut ss {
                    bsp.segment(upars[iu], upars[iu + 1], vpars[iv], vpars[iv + 1], prec::p_confusion(), prec::p_confusion())?;
                }
            }
            let f: Face = b.make_face(Some(Arc::new(ss)), tol);
            let w = b.make_wire();
            // vlb (the face's bottom-left vertex) is not used past this point in OCCT either.
            vrb = botvertices[iu + 1].clone();
            vlt = vrt.clone();
            if uperiodic && iu == nu {
                vrt = fvlt.clone();
            } else {
                vrt = None;
                if !prec::is_infinite(vpars[iv + 1]) && !prec::is_infinite(upars[iu + 1]) {
                    vrt = mk_vertex(upars[iu + 1], vpars[iv + 1])?;
                }
            }
            botvertices[iu] = vlt.clone();
            botvertices[iu + 1] = vrt.clone();
            eleft = eright.clone();
            if uperiodic && iu == nu {
                eright = feleft.clone();
            } else {
                eright = None;
                if !prec::is_infinite(upars[iu + 1]) {
                    eright = Some(new_edge(b, &vrb, &vrt)?);
                }
            }
            if uperiodic && nu == 1 {
                if let (Some(el), Some(_)) = (&eleft, &eright) {
                    b.update_edge_pcurves_face(&edge(el), uisos[2].clone(), uisos[1].clone(), &f, tol)?;
                    b.range_face(&edge(el), &f, vpars[iv], vpars[iv + 1])?;
                }
            } else {
                if let Some(el) = &eleft {
                    b.update_edge_pcurve_face(&edge(el), uisos[iu].clone(), &f, tol)?;
                    b.range_face(&edge(el), &f, vpars[iv], vpars[iv + 1])?;
                }
                if let Some(er) = &eright {
                    b.update_edge_pcurve_face(&edge(er), uisos[iu + 1].clone(), &f, tol)?;
                    b.range_face(&edge(er), &f, vpars[iv], vpars[iv + 1])?;
                }
            }
            ebot = botedges[iu].clone();
            if vperiodic && iv == nv {
                etop = fbotedges[iu].clone();
            } else {
                etop = None;
                if !prec::is_infinite(vpars[iv + 1]) {
                    etop = Some(new_edge(b, &vlt, &vrt)?);
                }
            }
            if vperiodic && nv == 1 {
                if let (Some(eb), Some(_)) = (&ebot, &etop) {
                    b.update_edge_pcurves_face(&edge(eb), visos[1].clone(), visos[2].clone(), &f, tol)?;
                    b.range_face(&edge(eb), &f, vpars[iv], vpars[iv + 1])?;
                }
            } else {
                if let Some(eb) = &ebot {
                    b.update_edge_pcurve_face(&edge(eb), visos[iv].clone(), &f, tol)?;
                    b.range_face(&edge(eb), &f, upars[iu], upars[iu + 1])?;
                }
                if let Some(et) = &etop {
                    b.update_edge_pcurve_face(&edge(et), visos[iv + 1].clone(), &f, tol)?;
                    b.range_face(&edge(et), &f, upars[iu], upars[iu + 1])?;
                }
            }
            botedges[iu] = etop.clone();
            if let Some(el) = &eleft {
                eleft = Some(el.oriented(Orientation::Reversed));
                b.add(w.as_shape(), eleft.as_ref().expect("edge"))?;
            }
            if let Some(eb) = &ebot {
                b.add(w.as_shape(), &eb.oriented(Orientation::Forward))?;
            }
            if let Some(er) = &eright {
                eright = Some(er.oriented(Orientation::Forward));
                b.add(w.as_shape(), eright.as_ref().expect("edge"))?;
            }
            if let Some(et) = &etop {
                etop = Some(et.oriented(Orientation::Reversed));
                b.add(w.as_shape(), etop.as_ref().expect("edge"))?;
            }
            b.add(f.as_shape(), w.as_shape())?;
            b.add(shell.as_shape(), f.as_shape())?;
        }
    }
    let sh = shell.as_shape().clone();
    crate::brep_lib::build_curves3d(&sh, tol, Cont::C1, 14, 0)?;
    crate::brep_lib::encode_regularity(&sh, 1.0e-10)?;
    sh.set_closed(bt::is_closed(&sh));
    let mut ex = Explorer::find(&sh, ShapeEnum::Edge);
    while ex.more() {
        let e = edge(ex.current());
        ex.next();
        let (c, _, _, _) = bt::curve(&e);
        let c = c.ok_or(crate::error::Error::NullObject("BRepLib_MakeShell: edge without a 3D curve"))?;
        let (deg, _) = occt_brepbuilder::make_face::is_degenerated(&c, prec::confusion())?;
        b.degenerated(&e, deg)?;
    }
    Ok((ShellError::ShellDone, Some(shell)))
}
