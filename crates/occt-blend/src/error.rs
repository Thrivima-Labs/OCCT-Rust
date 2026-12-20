// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Error types for `occt-blend`.

use std::fmt;

/// Result alias for `occt-blend` operations.
pub type Result<T> = std::result::Result<T, Error>;

/// Errors matching OCCT exceptions raised in Blend / BlendFunc / ChFiDS / ChFiKPart.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    DomainError(&'static str),
    ConstructionError(&'static str),
    OutOfRange(&'static str),
    NoSuchObject(&'static str),
    NotImplemented(&'static str),
    DimensionMismatch(&'static str),
    NullObject(&'static str),
    Gp(String),
    Math(String),
    Geom(String),
    GeomFill(String),
    BRepAdaptor(String),
    BRepBuilder(String),
    Topo(String),
    Extrema(String),
    IntAna(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::DomainError(s) => write!(f, "DomainError: {s}"),
            Error::ConstructionError(s) => write!(f, "ConstructionError: {s}"),
            Error::OutOfRange(s) => write!(f, "OutOfRange: {s}"),
            Error::NoSuchObject(s) => write!(f, "NoSuchObject: {s}"),
            Error::NotImplemented(s) => write!(f, "NotImplemented: {s}"),
            Error::DimensionMismatch(s) => write!(f, "DimensionMismatch: {s}"),
            Error::NullObject(s) => write!(f, "NullObject: {s}"),
            Error::Gp(s) => write!(f, "gp: {s}"),
            Error::Math(s) => write!(f, "math: {s}"),
            Error::Geom(s) => write!(f, "geom: {s}"),
            Error::GeomFill(s) => write!(f, "geomfill: {s}"),
            Error::BRepAdaptor(s) => write!(f, "brepadaptor: {s}"),
            Error::BRepBuilder(s) => write!(f, "brepbuilder: {s}"),
            Error::Topo(s) => write!(f, "topo: {s}"),
            Error::Extrema(s) => write!(f, "extrema: {s}"),
            Error::IntAna(s) => write!(f, "intana: {s}"),
        }
    }
}

impl std::error::Error for Error {}

macro_rules! from_err {
    ($t:ty, $v:ident) => {
        impl From<$t> for Error {
            fn from(e: $t) -> Self {
                Error::$v(e.to_string())
            }
        }
    };
}

from_err!(occt_gp::Error, Gp);
from_err!(occt_math::Error, Math);
from_err!(occt_geom::Error, Geom);
from_err!(occt_geomfill::Error, GeomFill);
from_err!(occt_brepadaptor::Error, BRepAdaptor);
from_err!(occt_brepbuilder2::Error, BRepBuilder);
from_err!(occt_topo::Error, Topo);
from_err!(occt_extrema::Error, Extrema);
from_err!(occt_intana::Error, IntAna);
