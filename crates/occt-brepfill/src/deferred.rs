//! Deferred BOP-dependent and secondary `BRepFill` classes.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0
//!
//! These classes are intentionally deferred pending `occt-bop` / `occt-bopds`
//! and documented in `docs/occt-brepfill.md`. Each entry point returns
//! `Err(Error::NotImplemented(...))`.

use occt_topo::Shape;

use crate::{Error, Result};

/// Deferred port of `BRepFill_AdvancedEvolved` (depends on BOP).
#[derive(Debug, Default)]
pub struct AdvancedEvolved;

impl AdvancedEvolved {
    pub fn new() -> Self {
        Self
    }
    pub fn perform(&mut self) -> Result<()> {
        Err(Error::NotImplemented(
            "BRepFill_AdvancedEvolved (deferred: depends on BOP)",
        ))
    }
    pub fn shape(&self) -> Result<Shape> {
        Err(Error::NotImplemented(
            "BRepFill_AdvancedEvolved (deferred: depends on BOP)",
        ))
    }
}

/// Deferred port of `BRepFill_Draft` (depends on `BRepOffset` / BOP).
#[derive(Debug, Default)]
pub struct Draft;

impl Draft {
    pub fn new() -> Self {
        Self
    }
    pub fn perform(&mut self) -> Result<()> {
        Err(Error::NotImplemented(
            "BRepFill_Draft (deferred: depends on BRepOffset/BOP)",
        ))
    }
    pub fn shape(&self) -> Result<Shape> {
        Err(Error::NotImplemented(
            "BRepFill_Draft (deferred: depends on BRepOffset/BOP)",
        ))
    }
}

/// Deferred port of `BRepFill_TrimShellCorner` (depends on BOP).
#[derive(Debug, Default)]
pub struct TrimShellCorner;

impl TrimShellCorner {
    pub fn new() -> Self {
        Self
    }
    pub fn perform(&mut self) -> Result<()> {
        Err(Error::NotImplemented(
            "BRepFill_TrimShellCorner (deferred: depends on BOP)",
        ))
    }
}

/// Deferred port of `BRepFill_Filling` (depends on `GeomPlate`).
#[derive(Debug, Default)]
pub struct Filling;

impl Filling {
    pub fn new() -> Self {
        Self
    }
    pub fn build(&mut self) -> Result<()> {
        Err(Error::NotImplemented(
            "BRepFill_Filling (deferred: depends on GeomPlate)",
        ))
    }
    pub fn face(&self) -> Result<Shape> {
        Err(Error::NotImplemented(
            "BRepFill_Filling (deferred: depends on GeomPlate)",
        ))
    }
}

/// Deferred port of `BRepFill_Evolved` (depends on BOP / `OffsetWire`).
#[derive(Debug, Default)]
pub struct Evolved;

impl Evolved {
    pub fn new() -> Self {
        Self
    }
    pub fn perform(&mut self) -> Result<()> {
        Err(Error::NotImplemented(
            "BRepFill_Evolved (deferred: depends on OffsetWire/BOP)",
        ))
    }
    pub fn shape(&self) -> Result<Shape> {
        Err(Error::NotImplemented(
            "BRepFill_Evolved (deferred: depends on OffsetWire/BOP)",
        ))
    }
}

/// Deferred port of `BRepFill_OffsetWire` (depends on `BRepFill_TrimEdgeTool` / 2D offsets).
#[derive(Debug, Default)]
pub struct OffsetWire;

impl OffsetWire {
    pub fn new() -> Self {
        Self
    }
    pub fn perform(&mut self) -> Result<()> {
        Err(Error::NotImplemented(
            "BRepFill_OffsetWire (deferred: depends on 2D offset/trim tools)",
        ))
    }
    pub fn shape(&self) -> Result<Shape> {
        Err(Error::NotImplemented(
            "BRepFill_OffsetWire (deferred: depends on 2D offset/trim tools)",
        ))
    }
}
