//! CLI binary for `occt-shadow`: replays real GraphiCAD JSON documents and/or
//! runs the 14-part CAD regression suite against OCCT 8.0.2, emitting JSONL
//! records followed by a crisp Markdown summary table.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use occt_shadow::{
    collect_json_files, eval_document_file, format_corpus_markdown, format_suite_markdown,
    run_suite, CorpusReport,
};
use serde_json::{json, Value};
use std::path::PathBuf;

const DEFAULT_GOLDEN: &str = include_str!("../goldens/shadow_suite.json");

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut run_suite_flag = false;
    let mut run_mesh = true;
    let mut jsonl_only = false;
    let mut repeats = 5usize;
    let mut oracle_path: Option<PathBuf> = None;
    let mut serve_addr: Option<String> = None;
    let mut log_dir: Option<PathBuf> = None;
    let mut inputs: Vec<PathBuf> = Vec::new();

    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--suite" => run_suite_flag = true,
            "--no-mesh" => run_mesh = false,
            "--jsonl-only" => jsonl_only = true,
            "--serve" => {
                i += 1;
                if let Some(a) = args.get(i) {
                    serve_addr = Some(a.clone());
                } else {
                    serve_addr = Some("0.0.0.0:8090".to_string());
                }
            }
            "--log-dir" => {
                i += 1;
                if let Some(p) = args.get(i) {
                    log_dir = Some(PathBuf::from(p));
                }
            }
            "--repeats" => {
                i += 1;
                if let Some(v) = args.get(i).and_then(|s| s.parse::<usize>().ok()) {
                    repeats = v.max(1);
                }
            }
            "--oracle" => {
                i += 1;
                if let Some(p) = args.get(i) {
                    oracle_path = Some(PathBuf::from(p));
                }
            }
            "--help" | "-h" => {
                println!(
                    "Usage: occt-shadow [--serve ADDR [--log-dir DIR]] [--suite] [--no-mesh] [--jsonl-only] [--repeats N] [--oracle PATH] [DIR_OR_FILE...]"
                );
                return;
            }
            other => inputs.push(PathBuf::from(other)),
        }
        i += 1;
    }

    if let Some(addr) = serve_addr {
        if let Err(e) = occt_shadow::server::serve(&addr, log_dir.as_deref()) {
            eprintln!("occt-shadow server error: {e}");
            std::process::exit(1);
        }
        return;
    }

    if inputs.is_empty() && !run_suite_flag {
        run_suite_flag = true;
    }

    if run_suite_flag {
        let oracle_text = if let Some(p) = &oracle_path {
            std::fs::read_to_string(p).unwrap_or_else(|e| panic!("failed to read oracle {}: {e}", p.display()))
        } else {
            DEFAULT_GOLDEN.to_string()
        };
        let oracle_json: Value =
            serde_json::from_str(&oracle_text).expect("invalid oracle golden JSON");
        let suite = run_suite(&oracle_json, repeats);
        for c in &suite.cases {
            println!(
                "{}",
                json!({
                    "record": "suite_case",
                    "case": c.to_json(),
                })
            );
        }
        if !jsonl_only {
            println!();
            print!("{}", format_suite_markdown(&suite));
        }
    }

    if !inputs.is_empty() {
        let files = collect_json_files(&inputs);
        let mut corpus = CorpusReport::default();
        for f in files {
            let doc = eval_document_file(&f, run_mesh);
            if !doc.studios.is_empty() || doc.load_error.is_some() {
                println!(
                    "{}",
                    json!({
                        "record": "document",
                        "document": doc.to_json(),
                    })
                );
            }
            corpus.documents.push(doc);
        }
        if !jsonl_only {
            println!();
            print!("{}", format_corpus_markdown(&corpus));
        }
    }
}
