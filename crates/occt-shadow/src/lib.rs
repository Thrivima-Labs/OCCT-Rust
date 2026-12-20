//! Out-of-process LGPL shadow-mode corpus rebuild and OCCT 8.0.2 comparison harness.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

pub mod eval;
pub mod expr;
pub mod metrics;
pub mod server;
pub mod sketch;
pub mod suite;
pub mod worker;

pub use eval::{
    collect_json_files, eval_document_file, eval_document_value, eval_document_value_with_solved,
    eval_studio_for_worker, eval_studio_for_worker_with_solved, format_corpus_markdown, BodyReport,
    CorpusReport, DocumentReport, FeatureOutcome, FeatureReport, StudioReport, WorkerBody,
    WorkerStudioResult,
};
pub use metrics::{diff_shapes, measure_shape, DiffSummary, ShapeMetrics, TopoCounts};
pub use suite::{
    format_suite_markdown, run_suite, suite_cases, SuiteCaseResult, SuiteReport,
};
pub use worker::{build_worker_response, build_worker_response_with_solved};
