//! Small constructors over the IntPatch line model, named after the OCCT constructor overloads used here.

use crate::intpatch::aline::ALine;
use crate::intpatch::gline::GLine;
use crate::intpatch::line::LineTrans;
use crate::intsurf::{Situation, TypeTrans};
use crate::Result;
use occt_gp::{Circ, Elips, Hypr, Lin, Parab};
use occt_intana::Curve;

/// The geometry of an IntPatch_GLine.
pub(super) enum Conic {
    Lin(Lin),
    Circ(Circ),
    Elips(Elips),
    Parab(Parab),
    Hypr(Hypr),
}

fn gline(c: Conic, tang: bool, trans: LineTrans) -> Result<GLine> {
    Ok(match c {
        Conic::Lin(l) => GLine::from_lin(&l, tang, trans)?,
        Conic::Circ(c) => GLine::from_circ(&c, tang, trans),
        Conic::Elips(e) => GLine::from_elips(&e, tang, trans),
        Conic::Parab(p) => GLine::from_parab(&p, tang, trans),
        Conic::Hypr(h) => GLine::from_hypr(&h, tang, trans),
    })
}

/// IntPatch_GLine(C, Tang, Trans1, Trans2)
pub(super) fn gline_trans(c: Conic, tang: bool, t1: TypeTrans, t2: TypeTrans) -> Result<GLine> {
    gline(c, tang, LineTrans::Trans(t1, t2))
}

/// IntPatch_GLine(C, Tang, Situ1, Situ2)
pub(super) fn gline_situ(c: Conic, tang: bool, s1: Situation, s2: Situation) -> Result<GLine> {
    gline(c, tang, LineTrans::Situ(s1, s2))
}

/// IntPatch_ALine(C, Tang, Trans1, Trans2)
pub(super) fn aline_trans(c: Curve, tang: bool, t1: TypeTrans, t2: TypeTrans) -> ALine {
    ALine::new(&c, tang, LineTrans::Trans(t1, t2))
}

/// IntPatch_ALine(C, Tang)
pub(super) fn aline_plain(c: Curve, tang: bool) -> ALine {
    ALine::new(&c, tang, LineTrans::Undecided)
}
