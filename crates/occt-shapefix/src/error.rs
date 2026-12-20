// Port of OCCT 8.0.2 TKShHealing/ShapeFix
// Copyright (c) 1999-2014 OPEN CASCADE SAS
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0

//! Error type for `occt-shapefix`.

use std::fmt;

#[derive(Debug, Clone)]
pub enum Error {
    NullObject(&'static str),
    OutOfRange(&'static str),
    Domain(&'static str),
    Construction(&'static str),
    DimensionMismatch(&'static str),
    NotDone(&'static str),
    NotImplemented(&'static str),
    Gp(occt_gp::Error),
    Math(occt_math::Error),
    Bspl(occt_bspl::Error),
    Geom(occt_geom::Error),
    Topo(occt_topo::Error),
    Bnd(occt_bnd::Error),
    GProp(occt_gprop::Error),
    Extrema(occt_extrema::Error),
    Extrema2(occt_extrema2::Error),
    Int2d(occt_int2d::Error),
    Approx(occt_approx::Error),
    Approx2(occt_approx2::Error),
    ProjApprox(occt_projapprox::Error),
    BRepAdaptor(occt_brepadaptor::Error),
    BRepBuilder(occt_brepbuilder::Error),
    BRepBuilder2(occt_brepbuilder2::Error),
    Check(occt_check::Error),
    Classify(occt_classify::Error),
    Sewing(occt_sewing::Error),
    ShapeAnalysis(occt_shapeanalysis::Error),
}

pub type Result<T> = std::result::Result<T, Error>;

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::error::Error for Error {}

macro_rules! from_err {
    ($t:ty, $v:ident) => {
        impl From<$t> for Error {
            fn from(e: $t) -> Self {
                Error::$v(e)
            }
        }
    };
}

from_err!(occt_gp::Error, Gp);
from_err!(occt_math::Error, Math);
from_err!(occt_bspl::Error, Bspl);
from_err!(occt_geom::Error, Geom);
from_err!(occt_topo::Error, Topo);
from_err!(occt_bnd::Error, Bnd);
from_err!(occt_gprop::Error, GProp);
from_err!(occt_extrema::Error, Extrema);
from_err!(occt_extrema2::Error, Extrema2);
from_err!(occt_int2d::Error, Int2d);
from_err!(occt_approx::Error, Approx);
from_err!(occt_approx2::Error, Approx2);
from_err!(occt_projapprox::Error, ProjApprox);
from_err!(occt_brepadaptor::Error, BRepAdaptor);
from_err!(occt_brepbuilder::Error, BRepBuilder);
from_err!(occt_brepbuilder2::Error, BRepBuilder2);
from_err!(occt_check::Error, Check);
from_err!(occt_classify::Error, Classify);
from_err!(occt_sewing::Error, Sewing);
from_err!(occt_shapeanalysis::Error, ShapeAnalysis);
