// Copyright (c) 1995-2026 Open CASCADE SAS
//
// This file is part of occt-rs, a port of Open CASCADE Technology (OCCT) 8.0.2.
//
// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

//! Error types for `occt-fillet`.

use std::fmt;

/// Result type for `occt-fillet` operations.
pub type Result<T> = std::result::Result<T, Error>;

/// Errors returned by `BRepBlend`, `ChFi3d`, and `BRepFilletAPI` operations.
#[derive(Clone, Debug)]
pub enum Error {
    Domain(&'static str),
    Construction(&'static str),
    OutOfRange(&'static str),
    NoSuchObject(&'static str),
    NotImplemented(&'static str),
    NotDone(&'static str),
    RadiusTooBig(&'static str),
    Message(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Domain(s) => write!(f, "DomainError: {s}"),
            Error::Construction(s) => write!(f, "ConstructionError: {s}"),
            Error::OutOfRange(s) => write!(f, "OutOfRange: {s}"),
            Error::NoSuchObject(s) => write!(f, "NoSuchObject: {s}"),
            Error::NotImplemented(s) => write!(f, "NotImplemented: {s}"),
            Error::NotDone(s) => write!(f, "NotDone: {s}"),
            Error::RadiusTooBig(s) => write!(f, "RadiusTooBig: {s}"),
            Error::Message(s) => f.write_str(s),
        }
    }
}

impl std::error::Error for Error {}

impl From<occt_gp::Error> for Error {
    fn from(e: occt_gp::Error) -> Self {
        Error::Message(e.to_string())
    }
}

impl From<occt_math::Error> for Error {
    fn from(e: occt_math::Error) -> Self {
        Error::Message(e.to_string())
    }
}

impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        Error::Message(e.to_string())
    }
}

impl From<occt_topo::Error> for Error {
    fn from(e: occt_topo::Error) -> Self {
        Error::Message(e.to_string())
    }
}

impl From<occt_brepadaptor::Error> for Error {
    fn from(e: occt_brepadaptor::Error) -> Self {
        Error::Message(e.to_string())
    }
}

impl From<occt_brepbuilder::Error> for Error {
    fn from(e: occt_brepbuilder::Error) -> Self {
        Error::Message(e.to_string())
    }
}

impl From<occt_blend::Error> for Error {
    fn from(e: occt_blend::Error) -> Self {
        Error::Message(e.to_string())
    }
}

impl From<occt_bop::Error> for Error {
    fn from(e: occt_bop::Error) -> Self {
        Error::Message(e.to_string())
    }
}

impl From<occt_sewing::Error> for Error {
    fn from(e: occt_sewing::Error) -> Self {
        Error::Message(e.to_string())
    }
}
