//! Why a sweep was refused.

use std::fmt;

/// A refusal of the solid sweep, with the reason it could not guarantee the answer.
///
/// Every variant carries a sentence meant to be shown to a person ("the envelope folds through
/// itself here"), so callers can surface it as is.
#[derive(Debug, Clone, PartialEq)]
pub enum SweepError {
    /// The motion or its range makes no sense (zero direction, zero range, NaN…).
    BadMotion(String),
    /// The tool is not a closed solid, or has a face the sweep cannot evaluate.
    BadTool(String),
    /// The envelope of the motion cannot be trimmed with a guarantee (it folds through itself,
    /// the motion wraps the tool onto itself, the tool is not convex along the motion…).
    Envelope(String),
    /// The motion does not carry the tool wholly through the workpiece, so the part of the sweep
    /// inside it is not settled by the tool's shadow alone.
    NotThrough(String),
    /// A geometric construction failed (fitting, face building, sewing, a Boolean).
    Construction(String),
    /// A measured error bound was not met.
    Accuracy(String),
}

impl fmt::Display for SweepError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            SweepError::BadMotion(s) => write!(f, "bad motion: {s}"),
            SweepError::BadTool(s) => write!(f, "bad tool: {s}"),
            SweepError::Envelope(s) => write!(f, "envelope: {s}"),
            SweepError::NotThrough(s) => write!(f, "not through: {s}"),
            SweepError::Construction(s) => write!(f, "construction: {s}"),
            SweepError::Accuracy(s) => write!(f, "accuracy: {s}"),
        }
    }
}

impl std::error::Error for SweepError {}

/// Result of the solid sweep.
pub type Result<T> = std::result::Result<T, SweepError>;

pub(crate) fn cons<E: fmt::Display>(what: &str) -> impl FnOnce(E) -> SweepError + '_ {
    move |e| SweepError::Construction(format!("{what}: {e}"))
}
