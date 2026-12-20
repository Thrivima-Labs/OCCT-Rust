// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
// (Rust port in occt-rs, derived from OCCT 8.0.2 ModelingAlgorithms/TKMesh.)
//
// Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

//! Error and result types for `occt-mesh`.

use std::fmt;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    Gp(String),
    Geom(String),
    Topo(String),
    Bnd(String),
    Adaptor(String),
    BRepBuilder2(String),
    Extrema2(String),
    OutOfRange(&'static str),
    Failure(&'static str),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Gp(s) => write!(f, "gp error: {s}"),
            Error::Geom(s) => write!(f, "geom error: {s}"),
            Error::Topo(s) => write!(f, "topo error: {s}"),
            Error::Bnd(s) => write!(f, "bnd error: {s}"),
            Error::Adaptor(s) => write!(f, "brepadaptor error: {s}"),
            Error::BRepBuilder2(s) => write!(f, "brepbuilder2 error: {s}"),
            Error::Extrema2(s) => write!(f, "extrema2 error: {s}"),
            Error::OutOfRange(s) => write!(f, "out of range: {s}"),
            Error::Failure(s) => write!(f, "mesh failure: {s}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        Error::Gp(e.to_string())
    }
}

impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        Error::Geom(e.to_string())
    }
}

impl From<occt_topo::Error> for Error {
    fn from(e: occt_topo::Error) -> Self {
        Error::Topo(e.to_string())
    }
}

impl From<occt_bnd::Error> for Error {
    fn from(e: occt_bnd::Error) -> Self {
        Error::Bnd(e.to_string())
    }
}

impl From<occt_brepadaptor::Error> for Error {
    fn from(e: occt_brepadaptor::Error) -> Self {
        Error::Adaptor(e.to_string())
    }
}

impl From<occt_brepbuilder2::Error> for Error {
    fn from(e: occt_brepbuilder2::Error) -> Self {
        Error::BRepBuilder2(e.to_string())
    }
}

impl From<occt_extrema2::Error> for Error {
    fn from(e: occt_extrema2::Error) -> Self {
        Error::Extrema2(e.to_string())
    }
}

pub type Result<T> = std::result::Result<T, Error>;
