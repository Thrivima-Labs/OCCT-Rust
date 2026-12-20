// SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//
// Pure-Rust CAD file I/O (STEP AP214/AP242 and STL) for occt-rs.

//! Error types for `occt-io`.

use std::fmt;

/// Errors returned by STEP and STL readers and writers.
#[derive(Clone, Debug)]
pub enum IoError {
    /// Input does not conform to the expected file format.
    InvalidFormat(String),
    /// Lexing or parsing failure with context.
    ParseError(String),
    /// Referenced STEP entity `#id` was not found in the DATA section.
    MissingEntity(u64),
    /// Unsupported or unconvertible STEP entity.
    UnsupportedEntity(String),
    /// Input shape contains no exportable geometry or topology.
    EmptyShape(&'static str),
    /// Error from `occt-gp`.
    Gp(String),
    /// Error from `occt-geom`.
    Geom(String),
    /// Error from `occt-topo`.
    Topo(String),
    /// Error from `occt-brepbuilder`.
    Builder(String),
    /// Error from `occt-sewing`.
    Sewing(String),
    /// Error from `occt-gprop`.
    GProp(String),
    /// Error from `occt-extrema`.
    Extrema(String),
    /// Invalid UTF-8 encountered in a text format.
    Utf8(String),
}

impl fmt::Display for IoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            IoError::InvalidFormat(msg) => write!(f, "invalid format: {msg}"),
            IoError::ParseError(msg) => write!(f, "parse error: {msg}"),
            IoError::MissingEntity(id) => write!(f, "missing STEP entity #{id}"),
            IoError::UnsupportedEntity(msg) => write!(f, "unsupported STEP entity: {msg}"),
            IoError::EmptyShape(msg) => write!(f, "empty shape: {msg}"),
            IoError::Gp(msg) => write!(f, "gp error: {msg}"),
            IoError::Geom(msg) => write!(f, "geom error: {msg}"),
            IoError::Topo(msg) => write!(f, "topo error: {msg}"),
            IoError::Builder(msg) => write!(f, "builder error: {msg}"),
            IoError::Sewing(msg) => write!(f, "sewing error: {msg}"),
            IoError::GProp(msg) => write!(f, "gprop error: {msg}"),
            IoError::Extrema(msg) => write!(f, "extrema error: {msg}"),
            IoError::Utf8(msg) => write!(f, "utf8 error: {msg}"),
        }
    }
}

impl std::error::Error for IoError {}

impl From<occt_gp::Error> for IoError {
    fn from(e: occt_gp::Error) -> Self {
        IoError::Gp(format!("{e:?}"))
    }
}

impl From<occt_geom::Error> for IoError {
    fn from(e: occt_geom::Error) -> Self {
        IoError::Geom(e.to_string())
    }
}

impl From<occt_topo::Error> for IoError {
    fn from(e: occt_topo::Error) -> Self {
        IoError::Topo(format!("{e:?}"))
    }
}

impl From<occt_brepbuilder::Error> for IoError {
    fn from(e: occt_brepbuilder::Error) -> Self {
        IoError::Builder(format!("{e:?}"))
    }
}

impl From<occt_sewing::Error> for IoError {
    fn from(e: occt_sewing::Error) -> Self {
        IoError::Sewing(format!("{e:?}"))
    }
}

impl From<occt_gprop::Error> for IoError {
    fn from(e: occt_gprop::Error) -> Self {
        IoError::GProp(e.to_string())
    }
}

impl From<occt_extrema::Error> for IoError {
    fn from(e: occt_extrema::Error) -> Self {
        IoError::Extrema(format!("{e:?}"))
    }
}

impl From<std::str::Utf8Error> for IoError {
    fn from(e: std::str::Utf8Error) -> Self {
        IoError::Utf8(e.to_string())
    }
}

/// Convenience result alias for `occt-io`.
pub type Result<T> = std::result::Result<T, IoError>;
