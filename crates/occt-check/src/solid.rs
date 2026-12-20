//! BRepCheck_Solid: the shells of a solid (shared faces, orientation, nested closed shells).
//!
//! Port of BRepCheck_Solid.cxx. Everything happens in `Minimum` (the constructor): a face in two shells is
//! InvalidImbricationOfShells, a non-shell child that is not INTERNAL or a solid of internal shells only is
//! BadOrientationOfSubshape, and with two closed shells or more each one is classified (BRepClass3d_SolidClassifier)
//! to find more than one outer shell (EnclosedRegion) or a shell outside another (SubshapeNotInShape).

use crate::error::{Error, Result};
use crate::result::ResultBase;
use crate::status::{add, Status};
use occt_classify::brep_class3d::SolidClassifier;
use occt_geom::GeomCurve;
use occt_gp::{precision, Pnt};
use occt_topo::brep::tool as bt;
use occt_topo::top_tools::MapOfShape;
use occt_topo::topods::Iterator as TIterator;
use occt_topo::{Builder, Edge, Explorer, Orientation, Shape, ShapeEnum, Solid, State};

/// BRepCheck_ToolSolid
struct ToolSolid {
    solid: Shape,
    is_hole: bool,
    pnt: Pnt,
    pnt_tol: f64,
    sc: Option<SolidClassifier>,
}

impl ToolSolid {
    fn new(solid: Shape) -> Self {
        ToolSolid { solid, is_hole: false, pnt: Pnt::new(-1., -1., -1.), pnt_tol: precision::confusion(), sc: None }
    }

    fn init(&mut self) -> Result<()> {
        let mut sc = SolidClassifier::new(&self.solid)?;
        // PerformInfinitePoint(::RealSmall()): the tolerance is not used.
        sc.perform_infinite_point()?;
        self.is_hole = sc.state() == State::In;
        self.sc = Some(sc);
        let par_t = 0.43213918;
        let mut exp = Explorer::find(&self.solid, ShapeEnum::Edge);
        while exp.more() {
            let e = Edge::from_shape_unchecked(exp.current().clone());
            if !bt::degenerated(&e) {
                let (c3d, t1, t2) = bt::curve_transformed(&e)?;
                let Some(c3d) = c3d else {
                    return Err(Error::NotImplemented(
                        "undefined behaviour in OCCT: BRepCheck_ToolSolid::Init on an edge without 3D curve",
                    ));
                };
                let t = (1. - par_t) * t1 + par_t * t2;
                self.pnt = c3d.d0(t)?;
                self.pnt_tol = bt::tolerance_edge(&e);
                break;
            }
            exp.next();
        }
        Ok(())
    }

    fn is_out(&mut self, other_pnt: &Pnt, other_tol: f64) -> Result<bool> {
        let Some(sc) = self.sc.as_mut() else {
            return Err(Error::NotImplemented(
                "undefined behaviour in OCCT: BRepCheck_ToolSolid::IsOut before Init",
            ));
        };
        sc.perform(other_pnt, other_tol)?;
        Ok(sc.state() == State::Out)
    }
}

/// BRepCheck_Solid
#[derive(Clone, Default)]
pub struct SolidCheck {
    pub(crate) base: ResultBase,
}

impl SolidCheck {
    /// BRepCheck_Solid(S): Init, then Minimum (whose exceptions escape, as in OCCT).
    pub fn new(s: &Solid) -> Result<SolidCheck> {
        let mut r = SolidCheck::default();
        r.base.init(s);
        r.minimum()?;
        Ok(r)
    }

    pub fn base(&self) -> &ResultBase {
        &self.base
    }

    /// Blind: nothing to do.
    pub fn blind(&mut self) {
        self.base.blind = true;
    }

    /// InContext: nothing.
    pub fn in_context(&mut self, _s: &Shape) -> Result<()> {
        Ok(())
    }

    /// Minimum
    pub fn minimum(&mut self) -> Result<()> {
        if self.base.min {
            return Ok(());
        }
        self.base.min = true;
        let me = self.base.shape.clone();
        let mut lst = vec![Status::NoError];
        let r = Self::minimum_impl(&me, &mut lst);
        *self.base.own_mut() = lst;
        r
    }

    fn minimum_impl(me: &Shape, lst: &mut Vec<Status>) -> Result<()> {
        let mut mss = MapOfShape::new();
        let mut exp = Explorer::find(me, ShapeEnum::Face);
        while exp.more() {
            if !mss.add(exp.current()) {
                add(lst, Status::InvalidImbricationOfShells);
                break;
            }
            exp.next();
        }
        let mut cnt_sh = 0;
        let mut cnt_sh_int = 0;
        let mut vts: Vec<ToolSolid> = Vec::new();
        let builder = Builder;
        let mut it = TIterator::of(me);
        while it.more() {
            let sx = it.value().clone();
            it.next();
            if sx.shape_type() != ShapeEnum::Shell {
                if sx.orientation() != Orientation::Internal {
                    add(lst, Status::BadOrientationOfSubshape);
                }
                continue;
            }
            let mut found = false;
            let mut itf = TIterator::of(&sx);
            while !found && itf.more() {
                if itf.value().orientation() == Orientation::Internal {
                    found = true;
                }
                itf.next();
            }
            if found {
                cnt_sh_int += 1;
                continue;
            }
            cnt_sh += 1;
            if !bt::is_closed(&sx) {
                continue;
            }
            let z = builder.make_solid();
            builder.add(&z, &sx)?;
            vts.push(ToolSolid::new(z.into_shape()));
        }
        if cnt_sh == 0 && cnt_sh_int > 0 {
            add(lst, Status::BadOrientationOfSubshape);
        }
        let nb = vts.len();
        if nb < 2 {
            return Ok(());
        }
        let mut nb1 = 0;
        for ts in vts.iter_mut() {
            ts.init()?;
            if !ts.is_hole {
                nb1 += 1;
                if nb1 > 1 {
                    add(lst, Status::EnclosedRegion);
                    break;
                }
            }
        }
        let mut found = false;
        let mut i = 0;
        while !found && i + 1 < nb {
            let mut j = i + 1;
            while !found && j < nb {
                let (pj, tj) = (vts[j].pnt, vts[j].pnt_tol);
                if vts[i].is_out(&pj, tj)? {
                    add(lst, Status::SubshapeNotInShape);
                    found = true;
                }
                j += 1;
            }
            i += 1;
        }
        Ok(())
    }
}
