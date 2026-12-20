//! Cleanly deferred `BRepOffsetAPI` classes documented in `docs/occt-offset.md`.
//!
//! `MakePipe`, `MakePipeShell`, and `ThruSections` are already ported in
//! `occt-brepfill`. `DraftAngle`, `MakeDraft`, and `MiddlePath` are deferred
//! and return `Err(Error::NotImplemented(...))`.
//!
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_topo::Shape;

use crate::error::{Error, Result};

/// Deferred stub for `BRepOffsetAPI_DraftAngle`.
pub struct DraftAngle;

impl DraftAngle {
    pub fn perform(&self) -> Result<Shape> {
        Err(Error::NotImplemented("BRepOffsetAPI_DraftAngle is deferred"))
    }
}

/// Deferred stub for `BRepOffsetAPI_MakeDraft`.
pub struct MakeDraft;

impl MakeDraft {
    pub fn perform(&self) -> Result<Shape> {
        Err(Error::NotImplemented("BRepOffsetAPI_MakeDraft is deferred"))
    }
}

/// Deferred stub for `BRepOffsetAPI_MiddlePath`.
pub struct MiddlePath;

impl MiddlePath {
    pub fn build(&self) -> Result<Shape> {
        Err(Error::NotImplemented("BRepOffsetAPI_MiddlePath is deferred"))
    }
}

/// Deferred stub for `BRepOffsetAPI_MakePipe` (ported in `occt-brepfill`).
pub struct MakePipe;

impl MakePipe {
    pub fn build(&self) -> Result<Shape> {
        Err(Error::NotImplemented(
            "BRepOffsetAPI_MakePipe lives in occt-brepfill",
        ))
    }
}
