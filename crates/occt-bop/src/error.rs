//! Error and alert types for `occt-bop`.
//!
//! Port of alerts used by OCCT 8.0.2 `ModelingAlgorithms/TKBO/BOPAlgo/BOPAlgo_Alerts.hxx`.
//! Licensed under LGPL-2.1-only WITH OCCT-exception-1.0.

use occt_bopds::AlertKind as BopdsAlertKind;
use occt_topo::Shape;

/// Errors returned by fallible helpers in `occt-bop`.
#[derive(Debug, Clone)]
pub enum Error {
    Topo(occt_topo::Error),
    Bopds(occt_bopds::Error),
    IntTools(occt_inttools::Error),
    Classify(occt_classify::Error),
    Geom(occt_geom::Error),
    BRepAdaptor(occt_brepadaptor::Error),
    BRepBuilder(occt_brepbuilder::Error),
    Extrema(occt_extrema::Error),
    InvalidInput(&'static str),
    Failed(&'static str),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Topo(e) => write!(f, "topo: {e}"),
            Error::Bopds(e) => write!(f, "bopds: {e}"),
            Error::IntTools(e) => write!(f, "inttools: {e}"),
            Error::Classify(e) => write!(f, "classify: {e}"),
            Error::Geom(e) => write!(f, "geom: {e}"),
            Error::BRepAdaptor(e) => write!(f, "brepadaptor: {e}"),
            Error::BRepBuilder(e) => write!(f, "brepbuilder: {e}"),
            Error::Extrema(e) => write!(f, "extrema: {e}"),
            Error::InvalidInput(msg) => write!(f, "invalid input: {msg}"),
            Error::Failed(msg) => write!(f, "failed: {msg}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<occt_topo::Error> for Error {
    fn from(e: occt_topo::Error) -> Self {
        Error::Topo(e)
    }
}
impl From<occt_bopds::Error> for Error {
    fn from(e: occt_bopds::Error) -> Self {
        Error::Bopds(e)
    }
}
impl From<occt_inttools::Error> for Error {
    fn from(e: occt_inttools::Error) -> Self {
        Error::IntTools(e)
    }
}
impl From<occt_classify::Error> for Error {
    fn from(e: occt_classify::Error) -> Self {
        Error::Classify(e)
    }
}
impl From<occt_geom::Error> for Error {
    fn from(e: occt_geom::Error) -> Self {
        Error::Geom(e)
    }
}
impl From<occt_brepadaptor::Error> for Error {
    fn from(e: occt_brepadaptor::Error) -> Self {
        Error::BRepAdaptor(e)
    }
}
impl From<occt_brepbuilder::Error> for Error {
    fn from(e: occt_brepbuilder::Error) -> Self {
        Error::BRepBuilder(e)
    }
}
impl From<occt_extrema::Error> for Error {
    fn from(e: occt_extrema::Error) -> Self {
        Error::Extrema(e)
    }
}

pub type Result<T> = std::result::Result<T, Error>;

/// Alert kinds matching OCCT `BOPAlgo_Alerts.hxx` for Builder/BOP/Section/Splitter/CellsBuilder.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BopAlertKind {
    // Inherited from `occt_bopds::AlertKind`
    UserBreak,
    TooFewArguments,
    NullInputShapes,
    IntersectionFailed,
    IntersectionOfPairOfShapesFailed,
    BuildingPCurveFailed,
    TooSmallEdge,
    NotSplittableEdge,
    BadPositioning,
    PostTreatFF,
    SelfInterferingShape,
    AcquiredSelfIntersection,
    SectionEndsInsideFaces,
    // Builder / BOP / Splitter / CellsBuilder alerts
    NoFiller,
    BuilderFailed,
    BopNotSet,
    BopNotAllowed,
    SolidBuilderFailed,
    ShellSplitterFailed,
    SolidBuilderUnusedFaces,
    FaceBuilderUnusedEdges,
    UnableToOrientTheShape,
    UnableToMakeClosedEdgeOnFace,
    EmptyShape,
    UnknownShape,
    UnsupportedType,
    RemovalOfIBForMDimShapes,
    RemovalOfIBForFacesFailed,
    RemovalOfIBForEdgesFailed,
    RemovalOfIBForSolidsFailed,
}

impl From<BopdsAlertKind> for BopAlertKind {
    fn from(a: BopdsAlertKind) -> Self {
        match a {
            BopdsAlertKind::UserBreak => BopAlertKind::UserBreak,
            BopdsAlertKind::TooFewArguments => BopAlertKind::TooFewArguments,
            BopdsAlertKind::NullInputShapes => BopAlertKind::NullInputShapes,
            BopdsAlertKind::IntersectionFailed => BopAlertKind::IntersectionFailed,
            BopdsAlertKind::IntersectionOfPairOfShapesFailed => {
                BopAlertKind::IntersectionOfPairOfShapesFailed
            }
            BopdsAlertKind::BuildingPCurveFailed => BopAlertKind::BuildingPCurveFailed,
            BopdsAlertKind::TooSmallEdge => BopAlertKind::TooSmallEdge,
            BopdsAlertKind::NotSplittableEdge => BopAlertKind::NotSplittableEdge,
            BopdsAlertKind::BadPositioning => BopAlertKind::BadPositioning,
            BopdsAlertKind::PostTreatFF => BopAlertKind::PostTreatFF,
            BopdsAlertKind::SelfInterferingShape => BopAlertKind::SelfInterferingShape,
            BopdsAlertKind::AcquiredSelfIntersection => BopAlertKind::AcquiredSelfIntersection,
            BopdsAlertKind::SectionEndsInsideFaces => BopAlertKind::SectionEndsInsideFaces,
        }
    }
}

impl BopAlertKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            BopAlertKind::UserBreak => "BOPAlgo_AlertUserBreak",
            BopAlertKind::TooFewArguments => "BOPAlgo_AlertTooFewArguments",
            BopAlertKind::NullInputShapes => "BOPAlgo_AlertNullInputShapes",
            BopAlertKind::IntersectionFailed => "BOPAlgo_AlertIntersectionFailed",
            BopAlertKind::IntersectionOfPairOfShapesFailed => {
                "BOPAlgo_AlertIntersectionOfPairOfShapesFailed"
            }
            BopAlertKind::BuildingPCurveFailed => "BOPAlgo_AlertBuildingPCurveFailed",
            BopAlertKind::TooSmallEdge => "BOPAlgo_AlertTooSmallEdge",
            BopAlertKind::NotSplittableEdge => "BOPAlgo_AlertNotSplittableEdge",
            BopAlertKind::BadPositioning => "BOPAlgo_AlertBadPositioning",
            BopAlertKind::PostTreatFF => "BOPAlgo_AlertPostTreatFF",
            BopAlertKind::SelfInterferingShape => "BOPAlgo_AlertSelfInterferingShape",
            BopAlertKind::AcquiredSelfIntersection => "BOPAlgo_AlertAcquiredSelfIntersection",
            BopAlertKind::SectionEndsInsideFaces => "OCCTRS_AlertSectionEndsInsideFaces",
            BopAlertKind::NoFiller => "BOPAlgo_AlertNoFiller",
            BopAlertKind::BuilderFailed => "BOPAlgo_AlertBuilderFailed",
            BopAlertKind::BopNotSet => "BOPAlgo_AlertBOPNotSet",
            BopAlertKind::BopNotAllowed => "BOPAlgo_AlertBOPNotAllowed",
            BopAlertKind::SolidBuilderFailed => "BOPAlgo_AlertSolidBuilderFailed",
            BopAlertKind::ShellSplitterFailed => "BOPAlgo_AlertShellSplitterFailed",
            BopAlertKind::SolidBuilderUnusedFaces => "BOPAlgo_AlertSolidBuilderUnusedFaces",
            BopAlertKind::FaceBuilderUnusedEdges => "BOPAlgo_AlertFaceBuilderUnusedEdges",
            BopAlertKind::UnableToOrientTheShape => "BOPAlgo_AlertUnableToOrientTheShape",
            BopAlertKind::UnableToMakeClosedEdgeOnFace => {
                "BOPAlgo_AlertUnableToMakeClosedEdgeOnFace"
            }
            BopAlertKind::EmptyShape => "BOPAlgo_AlertEmptyShape",
            BopAlertKind::UnknownShape => "BOPAlgo_AlertUnknownShape",
            BopAlertKind::UnsupportedType => "BOPAlgo_AlertUnsupportedType",
            BopAlertKind::RemovalOfIBForMDimShapes => "BOPAlgo_AlertRemovalOfIBForMDimShapes",
            BopAlertKind::RemovalOfIBForFacesFailed => "BOPAlgo_AlertRemovalOfIBForFacesFailed",
            BopAlertKind::RemovalOfIBForEdgesFailed => "BOPAlgo_AlertRemovalOfIBForEdgesFailed",
            BopAlertKind::RemovalOfIBForSolidsFailed => "BOPAlgo_AlertRemovalOfIBForSolidsFailed",
        }
    }
}

/// An alert entry with optional associated shape (mirroring `TopoDS_AlertWithShape`).
#[derive(Debug, Clone)]
pub struct BopAlert {
    pub kind: BopAlertKind,
    pub shape: Option<Shape>,
}

/// Report storing error and warning alerts (mirroring `Message_Report`).
#[derive(Debug, Clone, Default)]
pub struct BopReport {
    errors: Vec<BopAlert>,
    warnings: Vec<BopAlert>,
}

impl BopReport {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.errors.clear();
        self.warnings.clear();
    }

    pub fn clear_errors(&mut self) {
        self.errors.clear();
    }

    pub fn clear_warnings(&mut self) {
        self.warnings.clear();
    }

    pub fn add_error(&mut self, kind: BopAlertKind) {
        self.errors.push(BopAlert { kind, shape: None });
    }

    pub fn add_error_with_shape(&mut self, kind: BopAlertKind, shape: Shape) {
        self.errors.push(BopAlert {
            kind,
            shape: Some(shape),
        });
    }

    pub fn add_warning(&mut self, kind: BopAlertKind) {
        self.warnings.push(BopAlert { kind, shape: None });
    }

    pub fn add_warning_with_shape(&mut self, kind: BopAlertKind, shape: Shape) {
        self.warnings.push(BopAlert {
            kind,
            shape: Some(shape),
        });
    }

    pub fn has_errors(&self) -> bool {
        !self.errors.is_empty()
    }

    pub fn has_warnings(&self) -> bool {
        !self.warnings.is_empty()
    }

    pub fn has_error(&self, kind: BopAlertKind) -> bool {
        self.errors.iter().any(|a| a.kind == kind)
    }

    pub fn has_warning(&self, kind: BopAlertKind) -> bool {
        self.warnings.iter().any(|a| a.kind == kind)
    }

    pub fn has_alert(&self, kind: BopAlertKind) -> bool {
        self.has_error(kind) || self.has_warning(kind)
    }

    pub fn errors(&self) -> &[BopAlert] {
        &self.errors
    }

    pub fn warnings(&self) -> &[BopAlert] {
        &self.warnings
    }

    pub fn merge_bopds_report(&mut self, other: &occt_bopds::Report) {
        for &e in other.errors() {
            self.add_error(e.into());
        }
        for &w in other.warnings() {
            self.add_warning(w.into());
        }
    }

    pub fn merge(&mut self, other: &BopReport) {
        self.errors.extend(other.errors.iter().cloned());
        self.warnings.extend(other.warnings.iter().cloned());
    }
}
