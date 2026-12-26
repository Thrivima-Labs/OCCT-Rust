//! Minimal out-of-process HTTP sidecar server for shadow-mode PartStudio rebuilds.
//! Uses only `std::net` so `occt-shadow` stays dependency-lean and strictly
//! isolated from `graphicad`.
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use crate::eval::{
    eval_document_value_with_solved, eval_studio_for_worker_with_solved, DocumentReport,
    FeatureOutcome,
};
use crate::metrics::measure_shape;
use crate::worker::{
    base64_decode, base64_encode, build_worker_response_cached_with_key_and_solved,
    studio_cache_key_with_solved, WorkerCache,
};
use occt_topo::Builder as TopoBuilder;
use serde_json::{json, Value};
use std::collections::VecDeque;
use std::fs::{self, OpenOptions};
use std::io::{BufRead, BufReader, Read, Write};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::{mpsc, Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

const MAX_BODY_BYTES: usize = 8 * 1024 * 1024;
const MAX_CONCURRENT_REBUILDS: usize = 4;
#[cfg(test)]
const MAX_TOTAL_WORKERS: usize = MAX_CONCURRENT_REBUILDS * 2;
const DEFAULT_TIMEOUT_MS: u64 = 5_000;
const DEFAULT_WORKER_TIMEOUT_MS: u64 = 2_000;
const MAX_LOG_BYTES: u64 = 50 * 1024 * 1024;
const MAX_RECENT: usize = 50;

const SLOT_IN_FLIGHT: u8 = 0;
const SLOT_LEAKED: u8 = 1;
const SLOT_DONE: u8 = 2;

fn configured_max_concurrent() -> usize {
    std::env::var("OCCT_SHADOW_MAX_CONCURRENT")
        .ok()
        .and_then(|s| s.trim().parse::<usize>().ok())
        .filter(|&v| v > 0)
        .unwrap_or(MAX_CONCURRENT_REBUILDS)
}

fn configured_timeout() -> Duration {
    let ms = std::env::var("OCCT_SHADOW_TIMEOUT_MS")
        .ok()
        .and_then(|s| s.trim().parse::<u64>().ok())
        .filter(|&v| v > 0)
        .unwrap_or(DEFAULT_TIMEOUT_MS);
    Duration::from_millis(ms)
}

#[derive(Default)]
struct Stats {
    requests: u64,
    ok: u64,
    skipped_only: u64,
    errors: u64,
    panics: u64,
    timeouts: u64,
    volume_matched: u64,
    volume_mismatched: u64,
    total_rust_ms: f64,
    total_occt_ms: f64,
    worker_requests: u64,
    worker_served: u64,
    worker_fallbacks: u64,
    recent: VecDeque<Value>,
}

#[derive(Default)]
struct Concurrency {
    in_flight: usize,
    leaked_threads: usize,
}

struct ServerState {
    stats: Mutex<Stats>,
    log_file: Option<Mutex<PathBuf>>,
    concurrency: Mutex<Concurrency>,
    max_concurrent: usize,
    max_total_workers: usize,
    timeout: Duration,
    worker_cache: Arc<WorkerCache>,
}

impl ServerState {
    fn new(log_dir: Option<PathBuf>) -> std::io::Result<Self> {
        Self::with_timeout(log_dir, configured_timeout())
    }

    fn with_timeout(log_dir: Option<PathBuf>, timeout: Duration) -> std::io::Result<Self> {
        let log_file = if let Some(dir) = log_dir {
            fs::create_dir_all(&dir)?;
            Some(Mutex::new(dir.join("shadow.jsonl")))
        } else {
            None
        };
        let max_concurrent = configured_max_concurrent();
        Ok(Self {
            stats: Mutex::new(Stats::default()),
            log_file,
            concurrency: Mutex::new(Concurrency::default()),
            max_concurrent,
            max_total_workers: max_concurrent.saturating_mul(2),
            timeout,
            worker_cache: Arc::new(WorkerCache::from_env()),
        })
    }

    fn append_log(&self, rec: &Value) {
        let Some(ref path_mu) = self.log_file else {
            return;
        };
        let Ok(path) = path_mu.lock() else {
            return;
        };
        if let Ok(meta) = fs::metadata(&*path) {
            if meta.len() >= MAX_LOG_BYTES {
                let rotated = path.with_extension("jsonl.1");
                let _ = fs::rename(&*path, rotated);
            }
        }
        if let Ok(mut f) = OpenOptions::new().create(true).append(true).open(&*path) {
            if let Ok(line) = serde_json::to_string(rec) {
                let _ = writeln!(f, "{line}");
            }
        }
    }

    fn concurrency_snapshot(&self) -> (usize, usize) {
        let c = self.concurrency.lock().unwrap_or_else(|p| p.into_inner());
        (c.in_flight, c.leaked_threads)
    }

    fn health_json(&self) -> Value {
        let s = self.stats.lock().unwrap_or_else(|p| p.into_inner());
        let (in_flight, leaked_threads) = self.concurrency_snapshot();
        let cache = self.worker_cache.stats();
        json!({
            "status": "ok",
            "engine": "occt-rs",
            "crates": 39,
            "requests": s.requests,
            "ok": s.ok,
            "skipped_only": s.skipped_only,
            "errors": s.errors,
            "panics": s.panics,
            "timeouts": s.timeouts,
            "matched": s.volume_matched,
            "mismatched": s.volume_mismatched,
            "worker_requests": s.worker_requests,
            "worker_served": s.worker_served,
            "worker_fallbacks": s.worker_fallbacks,
            "worker_cache_hits": cache.studio_hits,
            "worker_body_cache_hits": cache.body_hits,
            "worker_cache_entries": cache.total_entries(),
            "worker_cache_bytes": cache.total_bytes(),
            "in_flight": in_flight,
            "leaked_threads": leaked_threads,
            "max_concurrent": self.max_concurrent,
            "timeout_ms": self.timeout.as_millis() as u64,
        })
    }

    fn metrics_json(&self) -> Value {
        let s = self.stats.lock().unwrap_or_else(|p| p.into_inner());
        let (in_flight, leaked_threads) = self.concurrency_snapshot();
        let cache = self.worker_cache.stats();
        let avg_speedup = if s.total_rust_ms > 0.0 && s.total_occt_ms > 0.0 {
            Some(s.total_occt_ms / s.total_rust_ms)
        } else {
            None
        };
        json!({
            "status": "ok",
            "engine": "occt-rs",
            "requests": s.requests,
            "ok": s.ok,
            "skipped_only": s.skipped_only,
            "errors": s.errors,
            "panics": s.panics,
            "timeouts": s.timeouts,
            "volume_matched": s.volume_matched,
            "volume_mismatched": s.volume_mismatched,
            "total_rust_ms": s.total_rust_ms,
            "total_occt_ms": s.total_occt_ms,
            "avg_speedup": avg_speedup,
            "worker_requests": s.worker_requests,
            "worker_served": s.worker_served,
            "worker_fallbacks": s.worker_fallbacks,
            "worker_cache_hits": cache.studio_hits,
            "worker_body_cache_hits": cache.body_hits,
            "worker_cache_entries": cache.total_entries(),
            "worker_cache_bytes": cache.total_bytes(),
            "in_flight": in_flight,
            "leaked_threads": leaked_threads,
            "max_concurrent": self.max_concurrent,
            "timeout_ms": self.timeout.as_millis() as u64,
            "recent": s.recent,
        })
    }
}

/// Request-side slot guard. Transitions `SLOT_IN_FLIGHT -> SLOT_DONE` on normal
/// drop, or `SLOT_IN_FLIGHT -> SLOT_LEAKED` on timeout (transferring ownership
/// to the worker thread's `WorkerSlotGuard`).
struct RequestSlotGuard {
    state: Arc<ServerState>,
    slot: Arc<AtomicU8>,
}

impl RequestSlotGuard {
    fn mark_timed_out(&self) {
        let mut c = self
            .state
            .concurrency
            .lock()
            .unwrap_or_else(|p| p.into_inner());
        if self
            .slot
            .compare_exchange(
                SLOT_IN_FLIGHT,
                SLOT_LEAKED,
                Ordering::AcqRel,
                Ordering::Acquire,
            )
            .is_ok()
        {
            c.in_flight = c.in_flight.saturating_sub(1);
            c.leaked_threads += 1;
        }
    }
}

impl Drop for RequestSlotGuard {
    fn drop(&mut self) {
        let mut c = self
            .state
            .concurrency
            .lock()
            .unwrap_or_else(|p| p.into_inner());
        if self
            .slot
            .compare_exchange(
                SLOT_IN_FLIGHT,
                SLOT_DONE,
                Ordering::AcqRel,
                Ordering::Acquire,
            )
            .is_ok()
        {
            c.in_flight = c.in_flight.saturating_sub(1);
        }
    }
}

/// Worker-side slot guard. Always runs when the worker thread exits (normal
/// completion or panic), releasing whichever counter currently tracks it.
struct WorkerSlotGuard {
    state: Arc<ServerState>,
    slot: Arc<AtomicU8>,
}

impl Drop for WorkerSlotGuard {
    fn drop(&mut self) {
        let mut c = self
            .state
            .concurrency
            .lock()
            .unwrap_or_else(|p| p.into_inner());
        match self.slot.swap(SLOT_DONE, Ordering::AcqRel) {
            SLOT_IN_FLIGHT => {
                c.in_flight = c.in_flight.saturating_sub(1);
            }
            SLOT_LEAKED => {
                c.leaked_threads = c.leaked_threads.saturating_sub(1);
            }
            _ => {}
        }
    }
}

fn try_acquire(state: &Arc<ServerState>) -> Option<RequestSlotGuard> {
    let mut c = state.concurrency.lock().unwrap_or_else(|p| p.into_inner());
    if c.in_flight >= state.max_concurrent
        || c.in_flight + c.leaked_threads >= state.max_total_workers
    {
        return None;
    }
    c.in_flight += 1;
    Some(RequestSlotGuard {
        state: Arc::clone(state),
        slot: Arc::new(AtomicU8::new(SLOT_IN_FLIGHT)),
    })
}

fn now_ms() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_millis() as u64)
        .unwrap_or(0)
}

fn handle_rebuild(state: &Arc<ServerState>, body: &[u8]) -> (u16, &'static str, Value) {
    handle_rebuild_impl(state, body, |label, wrapped, solved| {
        eval_document_value_with_solved(&label, &wrapped, false, solved.as_ref())
    })
}

#[cfg(test)]
fn handle_rebuild_with<F>(
    state: &Arc<ServerState>,
    body: &[u8],
    eval_fn: F,
) -> (u16, &'static str, Value)
where
    F: FnOnce(String, Value) -> DocumentReport + Send + 'static,
{
    handle_rebuild_impl(state, body, move |label, wrapped, _solved| {
        eval_fn(label, wrapped)
    })
}

fn handle_rebuild_impl<F>(
    state: &Arc<ServerState>,
    body: &[u8],
    eval_fn: F,
) -> (u16, &'static str, Value)
where
    F: FnOnce(String, Value, Option<Value>) -> DocumentReport + Send + 'static,
{
    let guard = match try_acquire(state) {
        Some(g) => g,
        None => {
            return (
                429,
                "Too Many Requests",
                json!({ "error": "shadow worker saturated" }),
            );
        }
    };
    let payload: Value = match serde_json::from_slice(body) {
        Ok(v) => v,
        Err(e) => {
            return (
                400,
                "Bad Request",
                json!({ "error": format!("invalid json: {e}") }),
            );
        }
    };

    let doc_id = payload
        .get("doc_id")
        .and_then(Value::as_str)
        .unwrap_or("unknown");
    let tab_id = payload
        .get("tab_id")
        .and_then(Value::as_str)
        .unwrap_or("tab");
    let tab_name = payload
        .get("tab_name")
        .and_then(Value::as_str)
        .unwrap_or(tab_id);
    let Some(studio) = payload.get("studio") else {
        return (
            400,
            "Bad Request",
            json!({ "error": "missing `studio` field" }),
        );
    };

    let solved_sketches = payload.get("solved_sketches").cloned();

    let wrapped = json!({
        "id": doc_id,
        "name": doc_id,
        "tabs": {
            tab_id: {
                "id": tab_id,
                "name": tab_name,
                "order": "A",
                "kind": studio,
            }
        }
    });

    let occt = payload.get("occt");
    let occt_ms = occt.and_then(|o| o.get("regen_ms")).and_then(Value::as_f64);
    let occt_bodies = occt
        .and_then(|o| o.get("body_count"))
        .and_then(Value::as_u64)
        .map(|n| n as usize);
    let occt_vol = occt
        .and_then(|o| o.get("total_volume"))
        .and_then(Value::as_f64);

    let doc_label = format!("{doc_id}/{tab_id}");
    let (tx, rx) = mpsc::channel::<DocumentReport>();
    let worker_guard = WorkerSlotGuard {
        state: Arc::clone(state),
        slot: Arc::clone(&guard.slot),
    };
    let t0 = Instant::now();
    let spawn_res = thread::Builder::new()
        .name("occt-shadow-eval".to_string())
        .spawn(move || {
            let _wg = worker_guard;
            let rep = eval_fn(doc_label, wrapped, solved_sketches);
            let _ = tx.send(rep);
        });
    if let Err(e) = spawn_res {
        return (
            500,
            "Internal Server Error",
            json!({ "error": format!("failed to spawn rebuild worker: {e}") }),
        );
    }

    let rep = match rx.recv_timeout(state.timeout) {
        Ok(rep) => rep,
        Err(mpsc::RecvTimeoutError::Timeout) => {
            guard.mark_timed_out();
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            let summary = json!({
                "ts_ms": now_ms(),
                "doc_id": doc_id,
                "tab_id": tab_id,
                "tab_name": tab_name,
                "verdict": "timeout",
                "timeout_ms": state.timeout.as_millis() as u64,
                "features_ok": 0,
                "features_skipped": 0,
                "features_err": 0,
                "first_error": Value::Null,
                "panicked": Value::Null,
                "rust_bodies": 0,
                "occt_bodies": occt_bodies,
                "rust_volume": 0.0,
                "occt_volume": occt_vol,
                "vol_rel_err": Value::Null,
                "rust_ms": elapsed_ms,
                "occt_ms": occt_ms,
                "speedup": Value::Null,
            });
            {
                let mut s = state.stats.lock().unwrap_or_else(|p| p.into_inner());
                s.requests += 1;
                s.timeouts += 1;
                s.total_rust_ms += elapsed_ms;
                if let Some(om) = occt_ms {
                    s.total_occt_ms += om;
                }
                if s.recent.len() >= MAX_RECENT {
                    s.recent.pop_front();
                }
                s.recent.push_back(summary.clone());
            }
            state.append_log(&summary);
            return (200, "OK", summary);
        }
        Err(mpsc::RecvTimeoutError::Disconnected) => DocumentReport {
            path: format!("{doc_id}/{tab_id}"),
            format: "document".to_string(),
            ops_applied: 0,
            studios: Vec::new(),
            load_error: Some("rebuild worker panicked unexpectedly".to_string()),
        },
    };

    let (rust_ms, feat_ok, feat_skip, feat_err, first_error, panicked, rust_bodies, rust_vol) =
        if let Some(st) = rep.studios.first() {
            let mut ok = 0usize;
            let mut sk = 0usize;
            let mut er = 0usize;
            let mut first_err: Option<String> = None;
            let mut feature_panic: Option<String> = None;
            for f in &st.features {
                match &f.outcome {
                    FeatureOutcome::Ok => ok += 1,
                    FeatureOutcome::Skipped(_) => sk += 1,
                    FeatureOutcome::Err(msg) => {
                        er += 1;
                        if first_err.is_none() {
                            first_err = Some(msg.clone());
                        }
                    }
                    FeatureOutcome::Panic(msg) => {
                        if feature_panic.is_none() {
                            feature_panic = Some(msg.clone());
                        }
                    }
                }
            }
            let vol: f64 = st.bodies.iter().filter_map(|b| b.metrics.volume).sum();
            (
                st.time_ms,
                ok,
                sk,
                er,
                first_err,
                st.panicked.clone().or(feature_panic),
                st.bodies.len(),
                vol,
            )
        } else {
            (0.0, 0, 0, 0, None, rep.load_error.clone(), 0, 0.0)
        };

    let all_features_ok = panicked.is_none() && feat_err == 0 && feat_skip == 0;
    let vol_rel_err = match (all_features_ok, occt_vol) {
        (true, Some(ov)) if ov.abs() > 1e-9 => Some((rust_vol - ov).abs() / ov.abs()),
        _ => None,
    };
    let verdict = if panicked.is_some() {
        "panic"
    } else if feat_err > 0 {
        "error"
    } else if feat_skip > 0 {
        "partial_skipped"
    } else if let Some(ve) = vol_rel_err {
        if ve < 1e-6 {
            "match"
        } else {
            "mismatch"
        }
    } else {
        "ok"
    };
    let speedup = match occt_ms {
        Some(om) if rust_ms > 0.0 => Some(om / rust_ms),
        _ => None,
    };

    let summary = json!({
        "ts_ms": now_ms(),
        "doc_id": doc_id,
        "tab_id": tab_id,
        "tab_name": tab_name,
        "verdict": verdict,
        "features_ok": feat_ok,
        "features_skipped": feat_skip,
        "features_err": feat_err,
        "first_error": first_error,
        "panicked": panicked,
        "rust_bodies": rust_bodies,
        "occt_bodies": occt_bodies,
        "rust_volume": rust_vol,
        "occt_volume": occt_vol,
        "vol_rel_err": vol_rel_err,
        "rust_ms": rust_ms,
        "occt_ms": occt_ms,
        "speedup": speedup,
    });

    {
        let mut s = state.stats.lock().unwrap_or_else(|p| p.into_inner());
        s.requests += 1;
        s.total_rust_ms += rust_ms;
        if let Some(om) = occt_ms {
            s.total_occt_ms += om;
        }
        match verdict {
            "panic" => s.panics += 1,
            "error" => s.errors += 1,
            "partial_skipped" => s.skipped_only += 1,
            "match" => {
                s.ok += 1;
                s.volume_matched += 1;
            }
            "mismatch" => {
                s.ok += 1;
                s.volume_mismatched += 1;
            }
            _ => s.ok += 1,
        }
        if s.recent.len() >= MAX_RECENT {
            s.recent.pop_front();
        }
        s.recent.push_back(summary.clone());
    }
    state.append_log(&summary);
    (200, "OK", summary)
}

fn handle_worker_rebuild(state: &Arc<ServerState>, body: &[u8]) -> (u16, &'static str, Value) {
    let payload: Value = match serde_json::from_slice(body) {
        Ok(v) => v,
        Err(e) => {
            return (
                400,
                "Bad Request",
                json!({ "error": format!("invalid json: {e}") }),
            );
        }
    };
    let Some(studio) = payload.get("studio").cloned() else {
        return (
            400,
            "Bad Request",
            json!({ "error": "missing `studio` field" }),
        );
    };
    let quality = payload
        .get("quality")
        .and_then(Value::as_str)
        .unwrap_or("standard")
        .to_string();
    let solved_sketches = payload.get("solved_sketches").cloned();

    // Level 1 whole-studio cache fast path: check BEFORE taking a rebuild slot
    // or spawning a worker thread so repeated viewport polls answer in <0.2 ms.
    let t_lookup = Instant::now();
    let studio_key = studio_cache_key_with_solved(&studio, &quality, solved_sketches.as_ref());
    if let Some(resp) = state
        .worker_cache
        .get_studio_by_key(studio_key, t_lookup)
    {
        let mut s = state.stats.lock().unwrap_or_else(|p| p.into_inner());
        s.worker_requests += 1;
        s.worker_served += 1;
        return (200, "OK", resp);
    }

    let req_timeout_ms = payload
        .get("timeout_ms")
        .and_then(Value::as_u64)
        .filter(|&v| v > 0)
        .unwrap_or(DEFAULT_WORKER_TIMEOUT_MS);
    let timeout = Duration::from_millis(req_timeout_ms).min(state.timeout);
    let cache = Arc::clone(&state.worker_cache);

    run_worker_rebuild_task(
        state,
        studio,
        quality,
        timeout,
        Some(studio_key),
        move |st, q| {
            build_worker_response_cached_with_key_and_solved(
                &st,
                &q,
                solved_sketches.as_ref(),
                studio_key,
                &cache,
            )
        },
    )
}

#[cfg(test)]
fn handle_worker_rebuild_with<F>(
    state: &Arc<ServerState>,
    body: &[u8],
    worker_fn: F,
) -> (u16, &'static str, Value)
where
    F: FnOnce(Value, String) -> Value + Send + 'static,
{
    let payload: Value = match serde_json::from_slice(body) {
        Ok(v) => v,
        Err(e) => {
            return (
                400,
                "Bad Request",
                json!({ "error": format!("invalid json: {e}") }),
            );
        }
    };
    let Some(studio) = payload.get("studio").cloned() else {
        return (
            400,
            "Bad Request",
            json!({ "error": "missing `studio` field" }),
        );
    };
    let quality = payload
        .get("quality")
        .and_then(Value::as_str)
        .unwrap_or("standard")
        .to_string();
    let req_timeout_ms = payload
        .get("timeout_ms")
        .and_then(Value::as_u64)
        .filter(|&v| v > 0)
        .unwrap_or(DEFAULT_WORKER_TIMEOUT_MS);
    let timeout = Duration::from_millis(req_timeout_ms).min(state.timeout);
    run_worker_rebuild_task(state, studio, quality, timeout, None, worker_fn)
}

fn run_worker_rebuild_task<F>(
    state: &Arc<ServerState>,
    studio: Value,
    quality: String,
    timeout: Duration,
    studio_key: Option<u128>,
    worker_fn: F,
) -> (u16, &'static str, Value)
where
    F: FnOnce(Value, String) -> Value + Send + 'static,
{
    let guard = match try_acquire(state) {
        Some(g) => g,
        None => {
            return (
                429,
                "Too Many Requests",
                json!({ "error": "shadow worker saturated" }),
            );
        }
    };

    let (tx, rx) = mpsc::channel::<Value>();
    let worker_guard = WorkerSlotGuard {
        state: Arc::clone(state),
        slot: Arc::clone(&guard.slot),
    };
    let t0 = Instant::now();
    let spawn_res = thread::Builder::new()
        .name("occt-worker-rebuild".to_string())
        .spawn(move || {
            let _wg = worker_guard;
            let resp = worker_fn(studio, quality);
            let _ = tx.send(resp);
        });
    if let Err(e) = spawn_res {
        return (
            500,
            "Internal Server Error",
            json!({ "error": format!("failed to spawn worker rebuild thread: {e}") }),
        );
    }

    match rx.recv_timeout(timeout) {
        Ok(resp) => {
            let eligible = resp
                .get("eligible")
                .and_then(Value::as_bool)
                .unwrap_or(false);
            let mut s = state.stats.lock().unwrap_or_else(|p| p.into_inner());
            s.worker_requests += 1;
            if eligible {
                s.worker_served += 1;
            } else {
                s.worker_fallbacks += 1;
            }
            (200, "OK", resp)
        }
        Err(mpsc::RecvTimeoutError::Timeout) => {
            guard.mark_timed_out();
            let elapsed_ms = (t0.elapsed().as_secs_f64() * 100_000.0).round() / 100.0;
            {
                let mut s = state.stats.lock().unwrap_or_else(|p| p.into_inner());
                s.worker_requests += 1;
                s.worker_fallbacks += 1;
                s.timeouts += 1;
            }
            let resp = json!({
                "eligible": false,
                "fallback_reason": "timeout",
                "regen_ms": elapsed_ms,
            });
            if let Some(key) = studio_key {
                state.worker_cache.put_studio_by_key(key, resp.clone());
            }
            (200, "OK", resp)
        }
        Err(mpsc::RecvTimeoutError::Disconnected) => {
            {
                let mut s = state.stats.lock().unwrap_or_else(|p| p.into_inner());
                s.worker_requests += 1;
                s.worker_fallbacks += 1;
                s.panics += 1;
            }
            (
                200,
                "OK",
                json!({
                    "eligible": false,
                    "fallback_reason": "worker thread panicked",
                }),
            )
        }
    }
}

fn round2_ms(t: Instant) -> f64 {
    (t.elapsed().as_secs_f64() * 100_000.0).round() / 100.0
}

fn handle_worker_export(body: &[u8]) -> (u16, &'static str, Value) {
    let payload: Value = match serde_json::from_slice(body) {
        Ok(v) => v,
        Err(e) => {
            return (
                400,
                "Bad Request",
                json!({ "error": format!("invalid json: {e}") }),
            );
        }
    };
    let Some(studio) = payload.get("studio") else {
        return (
            400,
            "Bad Request",
            json!({ "error": "missing `studio` field" }),
        );
    };
    let solved_sketches = payload.get("solved_sketches");
    let format = payload
        .get("format")
        .and_then(Value::as_str)
        .unwrap_or("step")
        .to_ascii_lowercase();
    let name = payload
        .get("name")
        .and_then(Value::as_str)
        .unwrap_or("occt_part");
    let body_id_filter = payload
        .get("body_id")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty());
    let lin_defl = payload
        .get("linear_deflection")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite() && *v > 0.0)
        .unwrap_or(0.05);
    let ang_defl = payload
        .get("angular_deflection")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite() && *v > 0.0)
        .unwrap_or(0.35);

    if !matches!(
        format.as_str(),
        "step" | "stp" | "stl" | "stl_binary" | "stl-binary" | "stl_ascii" | "stl-ascii"
    ) {
        return (
            400,
            "Bad Request",
            json!({
                "error": format!(
                    "unsupported export format `{format}`; expected step, stl_binary, or stl_ascii"
                )
            }),
        );
    }

    let res = eval_studio_for_worker_with_solved(studio, solved_sketches);
    let regen_ms = (res.regen_ms * 100.0).round() / 100.0;
    if !res.eligible || res.bodies.is_empty() {
        return (
            200,
            "OK",
            json!({
                "eligible": false,
                "fallback_reason": res
                    .fallback_reason
                    .unwrap_or_else(|| "studio produced no valid bodies to export".to_string()),
                "regen_ms": regen_ms,
            }),
        );
    }

    let bodies: Vec<_> = if let Some(bid) = body_id_filter {
        let filtered: Vec<_> = res
            .bodies
            .into_iter()
            .filter(|b| b.id == bid)
            .collect();
        if filtered.is_empty() {
            return (
                200,
                "OK",
                json!({
                    "eligible": false,
                    "fallback_reason": format!("body_id `{bid}` not found in studio result"),
                    "regen_ms": regen_ms,
                }),
            );
        }
        filtered
    } else {
        res.bodies
    };

    let body_count = bodies.len();
    let shape = if body_count == 1 {
        bodies.into_iter().next().unwrap().shape
    } else {
        let comp = TopoBuilder.make_compound();
        for b in &bodies {
            if let Err(e) = TopoBuilder.add(comp.as_shape(), &b.shape) {
                return (
                    500,
                    "Internal Server Error",
                    json!({ "error": format!("failed to build export compound: {e}") }),
                );
            }
        }
        comp.into_shape()
    };

    let t_exp = Instant::now();
    let export_res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        match format.as_str() {
            "step" | "stp" => occt_io::write_step(&shape, name).map(|s| {
                let bytes = s.len();
                ("step", "utf8", s, bytes)
            }),
            "stl" | "stl_binary" | "stl-binary" => {
                occt_io::write_stl_binary(&shape, lin_defl, ang_defl).map(|raw| {
                    let bytes = raw.len();
                    ("stl_binary", "base64", base64_encode(&raw), bytes)
                })
            }
            "stl_ascii" | "stl-ascii" => {
                occt_io::write_stl_ascii(&shape, name, lin_defl, ang_defl).map(|s| {
                    let bytes = s.len();
                    ("stl_ascii", "utf8", s, bytes)
                })
            }
            _ => unreachable!(),
        }
    }));

    match export_res {
        Ok(Ok((canon_fmt, encoding, data, bytes))) => (
            200,
            "OK",
            json!({
                "eligible": true,
                "format": canon_fmt,
                "encoding": encoding,
                "data": data,
                "bytes": bytes,
                "bodies": body_count,
                "regen_ms": regen_ms,
                "export_ms": round2_ms(t_exp),
            }),
        ),
        Ok(Err(e)) => (
            200,
            "OK",
            json!({
                "eligible": false,
                "fallback_reason": format!("export failed: {e}"),
                "regen_ms": regen_ms,
                "export_ms": round2_ms(t_exp),
            }),
        ),
        Err(_) => (
            200,
            "OK",
            json!({
                "eligible": false,
                "fallback_reason": "export panicked",
                "regen_ms": regen_ms,
                "export_ms": round2_ms(t_exp),
            }),
        ),
    }
}

fn handle_worker_import(body: &[u8]) -> (u16, &'static str, Value) {
    let payload: Value = match serde_json::from_slice(body) {
        Ok(v) => v,
        Err(e) => {
            return (
                400,
                "Bad Request",
                json!({ "error": format!("invalid json: {e}") }),
            );
        }
    };
    let format = payload
        .get("format")
        .and_then(Value::as_str)
        .unwrap_or("step")
        .to_ascii_lowercase();
    let Some(data_str) = payload.get("data").and_then(Value::as_str) else {
        return (
            400,
            "Bad Request",
            json!({ "error": "missing `data` string field" }),
        );
    };
    let encoding = payload
        .get("encoding")
        .and_then(Value::as_str)
        .unwrap_or("utf8")
        .to_ascii_lowercase();
    let sew_tol = payload
        .get("sew_tol")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite() && *v > 0.0)
        .unwrap_or(1e-4);
    let run_mesh = payload
        .get("mesh")
        .and_then(Value::as_bool)
        .unwrap_or(false);

    let raw = match encoding.as_str() {
        "utf8" | "utf-8" | "text" => data_str.as_bytes().to_vec(),
        "base64" => match base64_decode(data_str) {
            Ok(b) => b,
            Err(e) => {
                return (
                    400,
                    "Bad Request",
                    json!({ "error": format!("invalid base64 data: {e}") }),
                );
            }
        },
        _ => {
            return (
                400,
                "Bad Request",
                json!({ "error": format!("unsupported encoding `{encoding}`; expected utf8 or base64") }),
            );
        }
    };

    let t0 = Instant::now();
    match format.as_str() {
        "step" | "stp" => {
            let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                occt_io::read_step(&raw)
            }));
            match res {
                Ok(Ok(imp)) => {
                    let metrics = measure_shape(&imp.shape, run_mesh);
                    (
                        200,
                        "OK",
                        json!({
                            "ok": true,
                            "format": "step",
                            "solids": imp.solids.len(),
                            "unit_scale_mm": imp.unit_scale_mm,
                            "entity_count": imp.entity_count,
                            "warnings": imp.warnings,
                            "import_ms": round2_ms(t0),
                            "metrics": metrics.to_json(),
                        }),
                    )
                }
                Ok(Err(e)) => (
                    422,
                    "Unprocessable Entity",
                    json!({
                        "ok": false,
                        "format": "step",
                        "error": format!("{e}"),
                        "import_ms": round2_ms(t0),
                    }),
                ),
                Err(_) => (
                    500,
                    "Internal Server Error",
                    json!({
                        "ok": false,
                        "format": "step",
                        "error": "STEP import panicked",
                        "import_ms": round2_ms(t0),
                    }),
                ),
            }
        }
        "stl" | "stl_binary" | "stl_ascii" => {
            let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                let mesh = occt_io::read_stl(&raw)?;
                let tri_count = mesh.triangles.len();
                let shape = occt_io::stl_to_shape(&mesh, sew_tol)?;
                Ok::<_, occt_io::IoError>((tri_count, shape))
            }));
            match res {
                Ok(Ok((tri_count, shape))) => {
                    let metrics = measure_shape(&shape, run_mesh);
                    (
                        200,
                        "OK",
                        json!({
                            "ok": true,
                            "format": "stl",
                            "solids": metrics.counts.solid,
                            "triangles": tri_count,
                            "import_ms": round2_ms(t0),
                            "metrics": metrics.to_json(),
                        }),
                    )
                }
                Ok(Err(e)) => (
                    422,
                    "Unprocessable Entity",
                    json!({
                        "ok": false,
                        "format": "stl",
                        "error": format!("{e}"),
                        "import_ms": round2_ms(t0),
                    }),
                ),
                Err(_) => (
                    500,
                    "Internal Server Error",
                    json!({
                        "ok": false,
                        "format": "stl",
                        "error": "STL import panicked",
                        "import_ms": round2_ms(t0),
                    }),
                ),
            }
        }
        _ => (
            400,
            "Bad Request",
            json!({
                "error": format!("unsupported import format `{format}`; expected step or stl")
            }),
        ),
    }
}

fn write_response(mut stream: TcpStream, code: u16, reason: &str, body: &Value) {
    let bytes = serde_json::to_vec(body).unwrap_or_else(|_| b"{}".to_vec());
    let header = format!(
        "HTTP/1.1 {code} {reason}\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
        bytes.len()
    );
    let _ = stream.write_all(header.as_bytes());
    let _ = stream.write_all(&bytes);
    let _ = stream.flush();
}

fn handle_client(stream: TcpStream, state: Arc<ServerState>) {
    let _ = stream.set_read_timeout(Some(Duration::from_secs(5)));
    let _ = stream.set_write_timeout(Some(Duration::from_secs(5)));
    let mut reader = match stream.try_clone() {
        Ok(s) => BufReader::new(s),
        Err(_) => return,
    };

    let mut request_line = String::new();
    if reader.read_line(&mut request_line).unwrap_or(0) == 0 {
        return;
    }
    let mut parts = request_line.split_whitespace();
    let method = parts.next().unwrap_or("");
    let path = parts.next().unwrap_or("");

    let mut content_length = 0usize;
    loop {
        let mut line = String::new();
        if reader.read_line(&mut line).unwrap_or(0) == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            break;
        }
        if let Some((k, v)) = trimmed.split_once(':') {
            if k.eq_ignore_ascii_case("content-length") {
                content_length = v.trim().parse::<usize>().unwrap_or(0);
            }
        }
    }

    if content_length > MAX_BODY_BYTES {
        write_response(
            stream,
            413,
            "Payload Too Large",
            &json!({ "error": "request body exceeds 8 MiB limit" }),
        );
        return;
    }

    match (method, path) {
        ("GET", "/health") => write_response(stream, 200, "OK", &state.health_json()),
        ("GET", "/metrics") => write_response(stream, 200, "OK", &state.metrics_json()),
        ("POST", "/shadow/rebuild") => {
            let mut body = vec![0u8; content_length];
            if reader.read_exact(&mut body).is_err() {
                write_response(
                    stream,
                    400,
                    "Bad Request",
                    &json!({ "error": "incomplete body" }),
                );
                return;
            }
            let (code, reason, resp) = handle_rebuild(&state, &body);
            write_response(stream, code, reason, &resp);
        }
        ("POST", "/worker/rebuild") => {
            let mut body = vec![0u8; content_length];
            if reader.read_exact(&mut body).is_err() {
                write_response(
                    stream,
                    400,
                    "Bad Request",
                    &json!({ "error": "incomplete body" }),
                );
                return;
            }
            let (code, reason, resp) = handle_worker_rebuild(&state, &body);
            write_response(stream, code, reason, &resp);
        }
        ("POST", "/worker/export") => {
            let mut body = vec![0u8; content_length];
            if reader.read_exact(&mut body).is_err() {
                write_response(
                    stream,
                    400,
                    "Bad Request",
                    &json!({ "error": "incomplete body" }),
                );
                return;
            }
            let (code, reason, resp) = handle_worker_export(&body);
            write_response(stream, code, reason, &resp);
        }
        ("POST", "/worker/import") => {
            let mut body = vec![0u8; content_length];
            if reader.read_exact(&mut body).is_err() {
                write_response(
                    stream,
                    400,
                    "Bad Request",
                    &json!({ "error": "incomplete body" }),
                );
                return;
            }
            let (code, reason, resp) = handle_worker_import(&body);
            write_response(stream, code, reason, &resp);
        }
        _ => write_response(stream, 404, "Not Found", &json!({ "error": "not found" })),
    }
}

/// Bind and run the shadow HTTP server until terminated.
pub fn serve(addr: &str, log_dir: Option<&Path>) -> std::io::Result<()> {
    let listener = TcpListener::bind(addr)?;
    serve_listener(listener, log_dir)
}

/// Run the shadow HTTP server on an already-bound listener (useful for tests).
pub fn serve_listener(listener: TcpListener, log_dir: Option<&Path>) -> std::io::Result<()> {
    let state = Arc::new(ServerState::new(log_dir.map(Path::to_path_buf))?);
    eprintln!(
        "occt-shadow listening on {} (max_concurrent={}, timeout_ms={})",
        listener.local_addr()?,
        state.max_concurrent,
        state.timeout.as_millis()
    );
    for incoming in listener.incoming() {
        let Ok(stream) = incoming else {
            continue;
        };
        let st = Arc::clone(&state);
        thread::spawn(move || handle_client(stream, st));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::{FeatureReport, StudioReport};

    fn minimal_box_payload() -> Vec<u8> {
        serde_json::to_vec(&json!({
            "doc_id": "doc-1",
            "tab_id": "tab-1",
            "tab_name": "PartStudio",
            "studio": {
                "type": "part_studio",
                "features": {
                    "sk1": {
                        "id": "sk1",
                        "name": "Sketch 1",
                        "kind": "sketch",
                        "order": "a",
                        "params": {
                            "plane": { "v": ["plane:top"] },
                            "geometry": {
                                "v": {
                                    "points": [
                                        {"id": "p1", "x": 0.0, "y": 0.0},
                                        {"id": "p2", "x": 10.0, "y": 0.0},
                                        {"id": "p3", "x": 10.0, "y": 20.0},
                                        {"id": "p4", "x": 0.0, "y": 20.0}
                                    ],
                                    "entities": [
                                        {"id": "e1", "type": "line", "p1": "p1", "p2": "p2"},
                                        {"id": "e2", "type": "line", "p1": "p2", "p2": "p3"},
                                        {"id": "e3", "type": "line", "p1": "p3", "p2": "p4"},
                                        {"id": "e4", "type": "line", "p1": "p4", "p2": "p1"}
                                    ]
                                }
                            }
                        }
                    },
                    "ex1": {
                        "id": "ex1",
                        "name": "Extrude 1",
                        "kind": "extrude",
                        "order": "b",
                        "params": {
                            "profiles": { "v": ["region:sk1:e1+e2+e3+e4"] },
                            "depth": { "v": "5" },
                            "operation": { "v": "new" }
                        }
                    }
                }
            },
            "occt": {
                "regen_ms": 10.0,
                "body_count": 1,
                "total_volume": 1000.0
            }
        }))
        .unwrap()
    }

    fn temp_log_dir(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "occt_shadow_server_test_{tag}_{}_{}",
            std::process::id(),
            now_ms()
        ));
        let _ = fs::remove_dir_all(&dir);
        dir
    }

    #[test]
    fn normal_rebuild_matches_and_logs() {
        let log_dir = temp_log_dir("normal");
        let state = Arc::new(
            ServerState::with_timeout(Some(log_dir.clone()), Duration::from_secs(5)).unwrap(),
        );
        let (code, _, resp) = handle_rebuild(&state, &minimal_box_payload());
        assert_eq!(code, 200);
        assert_eq!(resp["verdict"], "match");
        assert_eq!(resp["features_ok"], 2);
        assert_eq!(resp["features_err"], 0);
        assert!(resp["first_error"].is_null());

        let health = state.health_json();
        assert_eq!(health["requests"], 1);
        assert_eq!(health["ok"], 1);
        assert_eq!(health["timeouts"], 0);
        assert_eq!(health["in_flight"], 0);
        assert_eq!(health["leaked_threads"], 0);

        let log_text = fs::read_to_string(log_dir.join("shadow.jsonl")).unwrap();
        let rec: Value = serde_json::from_str(log_text.lines().next().unwrap()).unwrap();
        assert_eq!(rec["verdict"], "match");
        assert!(rec["first_error"].is_null());
        let _ = fs::remove_dir_all(&log_dir);
    }

    #[test]
    fn first_error_is_recorded_in_response_and_log() {
        let log_dir = temp_log_dir("first_error");
        let state = Arc::new(
            ServerState::with_timeout(Some(log_dir.clone()), Duration::from_secs(5)).unwrap(),
        );
        let body = serde_json::to_vec(&json!({
            "doc_id": "doc-err",
            "tab_id": "tab-err",
            "studio": { "type": "part_studio", "features": {} }
        }))
        .unwrap();

        let (code, _, resp) = handle_rebuild_with(&state, &body, |label, _| DocumentReport {
            path: label,
            format: "document".to_string(),
            ops_applied: 0,
            load_error: None,
            studios: vec![StudioReport {
                name: "PartStudio".to_string(),
                time_ms: 1.5,
                bodies: Vec::new(),
                panicked: None,
                features: vec![
                    FeatureReport {
                        id: "f1".to_string(),
                        name: "Sketch 1".to_string(),
                        kind: "sketch".to_string(),
                        order: "a".to_string(),
                        time_ms: 0.5,
                        outcome: FeatureOutcome::Ok,
                        primary_solids: 0,
                        primary_faces: 0,
                        primary_volume: None,
                    },
                    FeatureReport {
                        id: "f2".to_string(),
                        name: "Extrude 1".to_string(),
                        kind: "extrude".to_string(),
                        order: "b".to_string(),
                        time_ms: 0.5,
                        outcome: FeatureOutcome::Err("missing profile region".to_string()),
                        primary_solids: 0,
                        primary_faces: 0,
                        primary_volume: None,
                    },
                    FeatureReport {
                        id: "f3".to_string(),
                        name: "Extrude 2".to_string(),
                        kind: "extrude".to_string(),
                        order: "c".to_string(),
                        time_ms: 0.5,
                        outcome: FeatureOutcome::Err("second error".to_string()),
                        primary_solids: 0,
                        primary_faces: 0,
                        primary_volume: None,
                    },
                ],
            }],
        });

        assert_eq!(code, 200);
        assert_eq!(resp["verdict"], "error");
        assert_eq!(resp["features_err"], 2);
        assert_eq!(resp["first_error"], "missing profile region");

        let log_text = fs::read_to_string(log_dir.join("shadow.jsonl")).unwrap();
        let rec: Value = serde_json::from_str(log_text.lines().next().unwrap()).unwrap();
        assert_eq!(rec["verdict"], "error");
        assert_eq!(rec["first_error"], "missing profile region");
        let _ = fs::remove_dir_all(&log_dir);
    }

    #[test]
    fn timeout_returns_200_tracks_leaked_threads_and_caps_saturation() {
        let log_dir = temp_log_dir("timeout");
        let state = Arc::new(
            ServerState::with_timeout(Some(log_dir.clone()), Duration::from_millis(40)).unwrap(),
        );
        let body = serde_json::to_vec(&json!({
            "doc_id": "doc-hang",
            "tab_id": "tab-hang",
            "studio": { "type": "part_studio", "features": {} }
        }))
        .unwrap();

        // Spawn MAX_TOTAL_WORKERS hung requests using a barrier channel so they stay alive
        // until we explicitly release them.
        let mut releasers = Vec::new();
        for _ in 0..MAX_TOTAL_WORKERS {
            let (rel_tx, rel_rx) = mpsc::channel::<()>();
            releasers.push(rel_tx);
            let (code, _, resp) = handle_rebuild_with(&state, &body, move |label, _| {
                let _ = rel_rx.recv_timeout(Duration::from_secs(5));
                DocumentReport {
                    path: label,
                    format: "document".to_string(),
                    ops_applied: 0,
                    load_error: None,
                    studios: Vec::new(),
                }
            });
            assert_eq!(code, 200);
            assert_eq!(resp["verdict"], "timeout");
            assert_eq!(resp["timeout_ms"], 40);
        }

        let health = state.health_json();
        assert_eq!(health["timeouts"], MAX_TOTAL_WORKERS as u64);
        assert_eq!(health["in_flight"], 0);
        assert_eq!(health["leaked_threads"], MAX_TOTAL_WORKERS);

        let metrics = state.metrics_json();
        assert_eq!(metrics["timeouts"], MAX_TOTAL_WORKERS as u64);
        assert_eq!(metrics["leaked_threads"], MAX_TOTAL_WORKERS);

        // Next request must be rejected with 429 because leaked_threads hit MAX_TOTAL_WORKERS.
        let (code_sat, _, _) = handle_rebuild_with(&state, &body, |label, _| DocumentReport {
            path: label,
            format: "document".to_string(),
            ops_applied: 0,
            load_error: None,
            studios: Vec::new(),
        });
        assert_eq!(code_sat, 429);

        // Verify shadow.jsonl recorded all timeout entries.
        let log_text = fs::read_to_string(log_dir.join("shadow.jsonl")).unwrap();
        let lines: Vec<Value> = log_text
            .lines()
            .map(|l| serde_json::from_str(l).unwrap())
            .collect();
        assert_eq!(lines.len(), MAX_TOTAL_WORKERS);
        assert!(lines.iter().all(|r| r["verdict"] == "timeout"));

        // Release the hung workers and verify leaked_threads drains back to 0.
        drop(releasers);
        let deadline = Instant::now() + Duration::from_secs(2);
        while state.concurrency_snapshot().1 > 0 && Instant::now() < deadline {
            thread::sleep(Duration::from_millis(10));
        }
        assert_eq!(state.concurrency_snapshot(), (0, 0));

        // After draining, requests are accepted again.
        let (code_ok, _, resp_ok) =
            handle_rebuild_with(&state, &body, |label, _| DocumentReport {
                path: label,
                format: "document".to_string(),
                ops_applied: 0,
                load_error: None,
                studios: Vec::new(),
            });
        assert_eq!(code_ok, 200);
        assert_eq!(resp_ok["verdict"], "ok");

        let _ = fs::remove_dir_all(&log_dir);
    }

    fn http_request(addr: std::net::SocketAddr, method: &str, path: &str, body: Option<&[u8]>) -> (u16, Value) {
        let mut stream = TcpStream::connect(addr).unwrap();
        stream.set_read_timeout(Some(Duration::from_secs(5))).unwrap();
        let bytes = body.unwrap_or(&[]);
        let req = format!(
            "{method} {path} HTTP/1.1\r\nHost: localhost\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
            bytes.len()
        );
        stream.write_all(req.as_bytes()).unwrap();
        if !bytes.is_empty() {
            stream.write_all(bytes).unwrap();
        }
        stream.flush().unwrap();

        let mut raw = Vec::new();
        stream.read_to_end(&mut raw).unwrap();
        let text = String::from_utf8(raw).unwrap();
        let (head, resp_body) = text.split_once("\r\n\r\n").unwrap();
        let status_code = head
            .lines()
            .next()
            .unwrap()
            .split_whitespace()
            .nth(1)
            .unwrap()
            .parse::<u16>()
            .unwrap();
        let json_val: Value = serde_json::from_str(resp_body).unwrap();
        (status_code, json_val)
    }

    #[test]
    fn worker_rebuild_http_round_trip_and_stats() {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        thread::spawn(move || {
            let _ = serve_listener(listener, None);
        });

        // 1. Eligible box studio.
        let box_req = serde_json::to_vec(&json!({
            "quality": "standard",
            "timeout_ms": 2000,
            "studio": {
                "type": "part_studio",
                "features": {
                    "sk1": {
                        "id": "sk1",
                        "name": "Sketch 1",
                        "kind": "sketch",
                        "order": "a",
                        "params": {
                            "plane": { "v": ["plane:top"] },
                            "geometry": {
                                "v": {
                                    "points": [
                                        {"id": "p1", "x": 0.0, "y": 0.0},
                                        {"id": "p2", "x": 10.0, "y": 0.0},
                                        {"id": "p3", "x": 10.0, "y": 20.0},
                                        {"id": "p4", "x": 0.0, "y": 20.0}
                                    ],
                                    "entities": [
                                        {"id": "e1", "type": "line", "p1": "p1", "p2": "p2"},
                                        {"id": "e2", "type": "line", "p1": "p2", "p2": "p3"},
                                        {"id": "e3", "type": "line", "p1": "p3", "p2": "p4"},
                                        {"id": "e4", "type": "line", "p1": "p4", "p2": "p1"}
                                    ]
                                }
                            }
                        }
                    },
                    "ex1": {
                        "id": "ex1",
                        "name": "Extrude 1",
                        "kind": "extrude",
                        "order": "b",
                        "params": {
                            "profiles": { "v": ["region:sk1:e1+e2+e3+e4"] },
                            "depth": { "v": "5" },
                            "operation": { "v": "new" }
                        }
                    }
                }
            }
        }))
        .unwrap();

        let (code, resp) = http_request(addr, "POST", "/worker/rebuild", Some(&box_req));
        assert_eq!(code, 200);
        assert_eq!(resp["eligible"], true, "resp={resp}");
        assert_eq!(resp["result"]["timings"]["kernel"], "occt-rs");
        let bodies = resp["result"]["bodies"].as_array().unwrap();
        assert_eq!(bodies.len(), 1);
        let vol = bodies[0]["mass"]["volume"].as_f64().unwrap();
        assert!((vol - 1000.0).abs() < 1e-3, "vol={vol}");

        // 2. Unsupported studio triggers clean fallback.
        let fallback_req = serde_json::to_vec(&json!({
            "quality": "standard",
            "studio": {
                "type": "part_studio",
                "features": {
                    "imp1": {
                        "id": "imp1",
                        "name": "Import 1",
                        "kind": "import",
                        "order": "a",
                        "params": {}
                    }
                }
            }
        }))
        .unwrap();

        let (code_fb, resp_fb) = http_request(addr, "POST", "/worker/rebuild", Some(&fallback_req));
        assert_eq!(code_fb, 200);
        assert_eq!(resp_fb["eligible"], false);
        assert!(resp_fb["fallback_reason"]
            .as_str()
            .unwrap()
            .contains("import"));

        // 3. Verify /health and /metrics track worker stats.
        let (hcode, health) = http_request(addr, "GET", "/health", None);
        assert_eq!(hcode, 200);
        assert_eq!(health["worker_requests"], 2);
        assert_eq!(health["worker_served"], 1);
        assert_eq!(health["worker_fallbacks"], 1);

        let (mcode, metrics) = http_request(addr, "GET", "/metrics", None);
        assert_eq!(mcode, 200);
        assert_eq!(metrics["worker_requests"], 2);
        assert_eq!(metrics["worker_served"], 1);
        assert_eq!(metrics["worker_fallbacks"], 1);
    }

    #[test]
    fn worker_rebuild_timeout_returns_200_fallback() {
        let state = Arc::new(
            ServerState::with_timeout(None, Duration::from_millis(200)).unwrap(),
        );
        let body = serde_json::to_vec(&json!({
            "quality": "standard",
            "timeout_ms": 30,
            "studio": { "type": "part_studio", "features": {} }
        }))
        .unwrap();

        let (rel_tx, rel_rx) = mpsc::channel::<()>();
        let (code, _, resp) = handle_worker_rebuild_with(&state, &body, move |_, _| {
            let _ = rel_rx.recv_timeout(Duration::from_secs(5));
            json!({ "eligible": true })
        });
        assert_eq!(code, 200);
        assert_eq!(resp["eligible"], false);
        assert_eq!(resp["fallback_reason"], "timeout");

        let health = state.health_json();
        assert_eq!(health["worker_requests"], 1);
        assert_eq!(health["worker_served"], 0);
        assert_eq!(health["worker_fallbacks"], 1);
        assert_eq!(health["timeouts"], 1);

        drop(rel_tx);
        let deadline = Instant::now() + Duration::from_secs(2);
        while state.concurrency_snapshot().1 > 0 && Instant::now() < deadline {
            thread::sleep(Duration::from_millis(10));
        }
        assert_eq!(state.concurrency_snapshot(), (0, 0));
    }

    #[test]
    fn worker_rebuild_http_l1_and_l2_cache_hits_and_metrics() {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        thread::spawn(move || {
            let _ = serve_listener(listener, None);
        });

        let studio1 = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1",
                    "name": "Sketch 1",
                    "kind": "sketch",
                    "order": "a1",
                    "params": {
                        "plane": { "v": ["plane:top"] },
                        "geometry": {
                            "v": {
                                "points": [
                                    {"id": "p1", "x": 0.0, "y": 0.0},
                                    {"id": "p2", "x": 10.0, "y": 0.0},
                                    {"id": "p3", "x": 10.0, "y": 20.0},
                                    {"id": "p4", "x": 0.0, "y": 20.0}
                                ],
                                "entities": [
                                    {"id": "e1", "type": "line", "p1": "p1", "p2": "p2"},
                                    {"id": "e2", "type": "line", "p1": "p2", "p2": "p3"},
                                    {"id": "e3", "type": "line", "p1": "p3", "p2": "p4"},
                                    {"id": "e4", "type": "line", "p1": "p4", "p2": "p1"}
                                ]
                            }
                        }
                    }
                },
                "ex1": {
                    "id": "ex1",
                    "name": "Extrude 1",
                    "kind": "extrude",
                    "order": "a2",
                    "params": {
                        "profiles": { "v": ["region:sk1:e1+e2+e3+e4"] },
                        "depth": { "v": "5" },
                        "operation": { "v": "new" }
                    }
                }
            }
        });
        let req1 = serde_json::to_vec(&json!({
            "quality": "standard",
            "timeout_ms": 2000,
            "studio": studio1,
        }))
        .unwrap();

        // 1. Cold rebuild -> Level 1 miss.
        let (c1, r1) = http_request(addr, "POST", "/worker/rebuild", Some(&req1));
        assert_eq!(c1, 200);
        assert_eq!(r1["eligible"], true, "r1={r1}");
        assert_eq!(r1["result"]["timings"]["cache"], "miss");
        assert_eq!(r1["result"]["timings"]["bodies_reused"], 0);

        // 2. Repeated identical rebuild -> Level 1 hit (<1 ms, identical geometry).
        let (c2, r2) = http_request(addr, "POST", "/worker/rebuild", Some(&req1));
        assert_eq!(c2, 200);
        assert_eq!(r2["eligible"], true);
        assert_eq!(r2["result"]["timings"]["cache"], "hit");
        assert_eq!(r2["result"]["timings"]["regen_ms"], 0.0);
        assert_eq!(r2["result"]["timings"]["mesh_ms"], 0.0);
        assert!(
            r2["result"]["timings"]["total_ms"].as_f64().unwrap() < 1.0,
            "total_ms={}",
            r2["result"]["timings"]["total_ms"]
        );
        assert_eq!(r1["result"]["bodies"], r2["result"]["bodies"]);

        let (hc1, health1) = http_request(addr, "GET", "/health", None);
        assert_eq!(hc1, 200);
        assert_eq!(health1["worker_cache_hits"], 1);
        assert_eq!(health1["worker_body_cache_hits"], 0);
        assert!(health1["worker_cache_entries"].as_u64().unwrap() >= 2);
        assert!(health1["worker_cache_bytes"].as_u64().unwrap() > 0);

        // 3. Edit studio to add a second independent body -> Level 1 miss, Level 2 hit for Body 1!
        let mut studio2 = studio1.clone();
        studio2["features"]["sk2"] = json!({
            "id": "sk2",
            "name": "Sketch 2",
            "kind": "sketch",
            "order": "a3",
            "params": {
                "plane": { "v": ["plane:top"] },
                "geometry": {
                    "v": {
                        "points": [
                            {"id": "q1", "x": 30.0, "y": 0.0},
                            {"id": "q2", "x": 40.0, "y": 0.0},
                            {"id": "q3", "x": 40.0, "y": 10.0},
                            {"id": "q4", "x": 30.0, "y": 10.0}
                        ],
                        "entities": [
                            {"id": "f1", "type": "line", "p1": "q1", "p2": "q2"},
                            {"id": "f2", "type": "line", "p1": "q2", "p2": "q3"},
                            {"id": "f3", "type": "line", "p1": "q3", "p2": "q4"},
                            {"id": "f4", "type": "line", "p1": "q4", "p2": "q1"}
                        ]
                    }
                }
            }
        });
        studio2["features"]["ex2"] = json!({
            "id": "ex2",
            "name": "Extrude 2",
            "kind": "extrude",
            "order": "a4",
            "params": {
                "profiles": { "v": ["region:sk2:f1+f2+f3+f4"] },
                "depth": { "v": "8" },
                "operation": { "v": "new" }
            }
        });
        let req2 = serde_json::to_vec(&json!({
            "quality": "standard",
            "timeout_ms": 2000,
            "studio": studio2,
        }))
        .unwrap();

        let (c3, r3) = http_request(addr, "POST", "/worker/rebuild", Some(&req2));
        assert_eq!(c3, 200);
        assert_eq!(r3["eligible"], true, "r3={r3}");
        assert_eq!(r3["result"]["timings"]["cache"], "miss");
        assert_eq!(r3["result"]["timings"]["bodies_sent"], 2);
        assert_eq!(r3["result"]["timings"]["bodies_reused"], 1);
        let b1_r3 = r3["result"]["bodies"]
            .as_array()
            .unwrap()
            .iter()
            .find(|b| b["id"] == "ex1")
            .unwrap();
        assert_eq!(b1_r3["hash"], r1["result"]["bodies"][0]["hash"]);

        let (hc2, health2) = http_request(addr, "GET", "/health", None);
        assert_eq!(hc2, 200);
        assert_eq!(health2["worker_cache_hits"], 1);
        assert!(health2["worker_body_cache_hits"].as_u64().unwrap() >= 1);
        assert!(health2["worker_cache_entries"].as_u64().unwrap() >= 4);
        assert!(health2["worker_cache_bytes"].as_u64().unwrap() > 0);

        let (mc, metrics) = http_request(addr, "GET", "/metrics", None);
        assert_eq!(mc, 200);
        assert_eq!(metrics["worker_cache_hits"], 1);
        assert!(metrics["worker_body_cache_hits"].as_u64().unwrap() >= 1);
        assert_eq!(metrics["worker_cache_entries"], health2["worker_cache_entries"]);
        assert_eq!(metrics["worker_cache_bytes"], health2["worker_cache_bytes"]);
    }

    #[test]
    fn worker_rebuild_l1_hit_succeeds_without_taking_rebuild_slot() {
        let state = Arc::new(
            ServerState::with_timeout(None, Duration::from_secs(2)).unwrap(),
        );
        let payload = minimal_box_payload();

        // Prime Level 1 cache.
        let (c1, _, r1) = handle_worker_rebuild(&state, &payload);
        assert_eq!(c1, 200);
        assert_eq!(r1["eligible"], true);
        assert_eq!(r1["result"]["timings"]["cache"], "miss");

        // Saturate all worker slots manually.
        let _guards: Vec<_> = (0..MAX_CONCURRENT_REBUILDS)
            .map(|_| try_acquire(&state).unwrap())
            .collect();
        assert!(try_acquire(&state).is_none());

        // Cached studio must STILL answer 200 from Level 1 without taking a slot!
        let (c2, _, r2) = handle_worker_rebuild(&state, &payload);
        assert_eq!(c2, 200);
        assert_eq!(r2["eligible"], true);
        assert_eq!(r2["result"]["timings"]["cache"], "hit");
        assert_eq!(r2["result"]["timings"]["regen_ms"], 0.0);
        assert_eq!(r2["result"]["timings"]["mesh_ms"], 0.0);
        assert_eq!(state.health_json()["worker_cache_hits"], 1);
    }

    #[test]
    fn worker_and_shadow_rebuild_round_trip_with_solved_sketches_and_cache_key() {
        let studio = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "TJunction", "kind": "sketch", "order": "A",
                    "params": {
                        "plane": {"t": "refs", "v": ["plane:top"]},
                        "geometry": {"t": "json", "v": {
                            "points": [
                                {"id": "p1", "x": 0.0, "y": 0.0},
                                {"id": "p2", "x": 40.0, "y": 0.0},
                                {"id": "p3", "x": 40.0, "y": 20.0},
                                {"id": "p4", "x": 0.0, "y": 20.0},
                                {"id": "p5", "x": 15.0, "y": 0.0},
                                {"id": "p6", "x": 15.0, "y": 20.0}
                            ],
                            "entities": [
                                {"id": "l1", "type": "line", "p1": "p1", "p2": "p2"},
                                {"id": "l2", "type": "line", "p1": "p2", "p2": "p3"},
                                {"id": "l3", "type": "line", "p1": "p3", "p2": "p4"},
                                {"id": "l4", "type": "line", "p1": "p4", "p2": "p1"},
                                {"id": "l5", "type": "line", "p1": "p5", "p2": "p6"}
                            ]
                        }}
                    }
                },
                "ex_left": {
                    "id": "ex_left", "name": "Left", "kind": "extrude", "order": "B",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l3+l4+l5"]}
                    }
                },
                "ex_right": {
                    "id": "ex_right", "name": "Right", "kind": "extrude", "order": "C",
                    "params": {
                        "depth": {"t": "expr", "v": "10 mm"},
                        "operation": {"t": "choice", "v": "new"},
                        "profiles": {"t": "refs", "v": ["region:sk1:l1+l2+l3+l5"]}
                    }
                }
            }
        });

        let make_solved = |split_x: f64| {
            json!({
                "sk1": {
                    "points": {
                        "p1": [0.0, 0.0],
                        "p2": [40.0, 0.0],
                        "p3": [40.0, 20.0],
                        "p4": [0.0, 20.0],
                        "p5": [split_x, 0.0],
                        "p6": [split_x, 20.0]
                    },
                    "regions": [
                        {
                            "id": "l1+l3+l4+l5",
                            "area": split_x * 20.0,
                            "outer": [
                                {"type": "line", "a": [0.0, 0.0], "b": [split_x, 0.0], "entity": "l1"},
                                {"type": "line", "a": [split_x, 0.0], "b": [split_x, 20.0], "entity": "l5"},
                                {"type": "line", "a": [split_x, 20.0], "b": [0.0, 20.0], "entity": "l3"},
                                {"type": "line", "a": [0.0, 20.0], "b": [0.0, 0.0], "entity": "l4"}
                            ],
                            "holes": []
                        },
                        {
                            "id": "l1+l2+l3+l5",
                            "area": (40.0 - split_x) * 20.0,
                            "outer": [
                                {"type": "line", "a": [split_x, 0.0], "b": [40.0, 0.0], "entity": "l1"},
                                {"type": "line", "a": [40.0, 0.0], "b": [40.0, 20.0], "entity": "l2"},
                                {"type": "line", "a": [40.0, 20.0], "b": [split_x, 20.0], "entity": "l3"},
                                {"type": "line", "a": [split_x, 20.0], "b": [split_x, 0.0], "entity": "l5"}
                            ],
                            "holes": []
                        }
                    ]
                }
            })
        };

        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        thread::spawn(move || {
            let _ = serve_listener(listener, None);
        });
        thread::sleep(Duration::from_millis(20));

        // 1. POST /worker/rebuild with solved_sketches (split_x = 15 -> 3000 & 5000)
        let req1 = serde_json::to_vec(&json!({
            "doc_id": "tj-doc",
            "tab_id": "tj-tab",
            "quality": "standard",
            "studio": studio,
            "solved_sketches": make_solved(15.0)
        }))
        .unwrap();
        let (c1, r1) = http_request(addr, "POST", "/worker/rebuild", Some(&req1));
        assert_eq!(c1, 200);
        assert_eq!(r1["eligible"], true, "r1={r1}");
        assert_eq!(r1["result"]["timings"]["cache"], "miss");
        let bodies1 = r1["result"]["bodies"].as_array().unwrap();
        assert_eq!(bodies1.len(), 2);
        let v_left1 = bodies1
            .iter()
            .find(|b| b["id"] == "ex_left")
            .unwrap()["mass"]["volume"]
            .as_f64()
            .unwrap();
        let v_right1 = bodies1
            .iter()
            .find(|b| b["id"] == "ex_right")
            .unwrap()["mass"]["volume"]
            .as_f64()
            .unwrap();
        assert!((v_left1 - 3000.0).abs() < 1e-2, "v_left1={v_left1}");
        assert!((v_right1 - 5000.0).abs() < 1e-2, "v_right1={v_right1}");

        // 2. Identical request hits Level 1 cache.
        let (c2, r2) = http_request(addr, "POST", "/worker/rebuild", Some(&req1));
        assert_eq!(c2, 200);
        assert_eq!(r2["result"]["timings"]["cache"], "hit");

        // 3. Same `studio` JSON but updated `solved_sketches` (split_x = 10 -> 2000 & 6000)
        //    must NOT hit the stale L1 cache entry!
        let req3 = serde_json::to_vec(&json!({
            "doc_id": "tj-doc",
            "tab_id": "tj-tab",
            "quality": "standard",
            "studio": studio,
            "solved_sketches": make_solved(10.0)
        }))
        .unwrap();
        let (c3, r3) = http_request(addr, "POST", "/worker/rebuild", Some(&req3));
        assert_eq!(c3, 200);
        assert_eq!(r3["eligible"], true, "r3={r3}");
        assert_eq!(r3["result"]["timings"]["cache"], "miss");
        let bodies3 = r3["result"]["bodies"].as_array().unwrap();
        let v_left3 = bodies3
            .iter()
            .find(|b| b["id"] == "ex_left")
            .unwrap()["mass"]["volume"]
            .as_f64()
            .unwrap();
        let v_right3 = bodies3
            .iter()
            .find(|b| b["id"] == "ex_right")
            .unwrap()["mass"]["volume"]
            .as_f64()
            .unwrap();
        assert!((v_left3 - 2000.0).abs() < 1e-2, "v_left3={v_left3}");
        assert!((v_right3 - 6000.0).abs() < 1e-2, "v_right3={v_right3}");

        // 4. POST /shadow/rebuild with solved_sketches also succeeds and matches volume 8000.
        let shadow_req = serde_json::to_vec(&json!({
            "doc_id": "tj-doc",
            "tab_id": "tj-tab",
            "studio": studio,
            "solved_sketches": make_solved(15.0),
            "occt": {
                "regen_ms": 5.0,
                "body_count": 2,
                "total_volume": 8000.0
            }
        }))
        .unwrap();
        let (cs, rs) = http_request(addr, "POST", "/shadow/rebuild", Some(&shadow_req));
        assert_eq!(cs, 200);
        assert_eq!(rs["verdict"], "match", "rs={rs}");
        assert_eq!(rs["rust_bodies"], 2);
        assert!((rs["rust_volume"].as_f64().unwrap() - 8000.0).abs() < 1e-2);
    }

    #[test]
    fn worker_export_and_import_step_and_stl_round_trip() {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        thread::spawn(move || {
            let _ = serve_listener(listener, None);
        });
        thread::sleep(Duration::from_millis(20));

        // 0. Health reports 39 crates.
        let (hc, health) = http_request(addr, "GET", "/health", None);
        assert_eq!(hc, 200);
        assert_eq!(health["crates"], 39);

        let studio = json!({
            "type": "part_studio",
            "features": {
                "sk1": {
                    "id": "sk1", "name": "Sketch 1", "kind": "sketch", "order": "a",
                    "params": {
                        "plane": { "v": ["plane:top"] },
                        "geometry": {
                            "v": {
                                "points": [
                                    {"id": "p1", "x": 0.0, "y": 0.0},
                                    {"id": "p2", "x": 10.0, "y": 0.0},
                                    {"id": "p3", "x": 10.0, "y": 20.0},
                                    {"id": "p4", "x": 0.0, "y": 20.0}
                                ],
                                "entities": [
                                    {"id": "e1", "type": "line", "p1": "p1", "p2": "p2"},
                                    {"id": "e2", "type": "line", "p1": "p2", "p2": "p3"},
                                    {"id": "e3", "type": "line", "p1": "p3", "p2": "p4"},
                                    {"id": "e4", "type": "line", "p1": "p4", "p2": "p1"}
                                ]
                            }
                        }
                    }
                },
                "ex1": {
                    "id": "ex1", "name": "Extrude 1", "kind": "extrude", "order": "b",
                    "params": {
                        "profiles": { "v": ["region:sk1:e1+e2+e3+e4"] },
                        "depth": { "v": "5" },
                        "operation": { "v": "new" }
                    }
                }
            }
        });

        // 1. STEP export -> STEP import round-trip.
        let step_exp_req = serde_json::to_vec(&json!({
            "format": "step",
            "name": "test_box",
            "studio": studio,
        }))
        .unwrap();
        let (c_se, r_se) = http_request(addr, "POST", "/worker/export", Some(&step_exp_req));
        assert_eq!(c_se, 200);
        assert_eq!(r_se["eligible"], true, "r_se={r_se}");
        assert_eq!(r_se["format"], "step");
        assert_eq!(r_se["encoding"], "utf8");
        let step_data = r_se["data"].as_str().unwrap();
        assert!(step_data.contains("ISO-10303-21;"));

        let step_imp_req = serde_json::to_vec(&json!({
            "format": "step",
            "encoding": "utf8",
            "data": step_data,
        }))
        .unwrap();
        let (c_si, r_si) = http_request(addr, "POST", "/worker/import", Some(&step_imp_req));
        assert_eq!(c_si, 200);
        assert_eq!(r_si["ok"], true, "r_si={r_si}");
        assert_eq!(r_si["solids"], 1);
        assert_eq!(r_si["metrics"]["valid"], true);
        let step_vol = r_si["metrics"]["volume"].as_f64().unwrap();
        assert!((step_vol - 1000.0).abs() < 1e-3, "step_vol={step_vol}");

        // 2. Binary STL export -> STL import round-trip.
        let stl_exp_req = serde_json::to_vec(&json!({
            "format": "stl_binary",
            "name": "test_box",
            "studio": studio,
        }))
        .unwrap();
        let (c_le, r_le) = http_request(addr, "POST", "/worker/export", Some(&stl_exp_req));
        assert_eq!(c_le, 200);
        assert_eq!(r_le["eligible"], true, "r_le={r_le}");
        assert_eq!(r_le["format"], "stl_binary");
        assert_eq!(r_le["encoding"], "base64");
        let stl_b64 = r_le["data"].as_str().unwrap();

        let stl_imp_req = serde_json::to_vec(&json!({
            "format": "stl",
            "encoding": "base64",
            "data": stl_b64,
        }))
        .unwrap();
        let (c_li, r_li) = http_request(addr, "POST", "/worker/import", Some(&stl_imp_req));
        assert_eq!(c_li, 200);
        assert_eq!(r_li["ok"], true, "r_li={r_li}");
        assert_eq!(r_li["solids"], 1);
        let stl_vol = r_li["metrics"]["volume"].as_f64().unwrap();
        assert!((stl_vol - 1000.0).abs() < 1e-2, "stl_vol={stl_vol}");

        // 3. ASCII STL export -> STL import round-trip.
        let stla_exp_req = serde_json::to_vec(&json!({
            "format": "stl_ascii",
            "name": "test_box_ascii",
            "studio": studio,
        }))
        .unwrap();
        let (c_ae, r_ae) = http_request(addr, "POST", "/worker/export", Some(&stla_exp_req));
        assert_eq!(c_ae, 200);
        assert_eq!(r_ae["eligible"], true, "r_ae={r_ae}");
        assert_eq!(r_ae["format"], "stl_ascii");
        let stla_data = r_ae["data"].as_str().unwrap();
        assert!(stla_data.starts_with("solid test_box_ascii"));

        let stla_imp_req = serde_json::to_vec(&json!({
            "format": "stl",
            "encoding": "utf8",
            "data": stla_data,
        }))
        .unwrap();
        let (c_ai, r_ai) = http_request(addr, "POST", "/worker/import", Some(&stla_imp_req));
        assert_eq!(c_ai, 200);
        assert_eq!(r_ai["ok"], true, "r_ai={r_ai}");
        let stla_vol = r_ai["metrics"]["volume"].as_f64().unwrap();
        assert!((stla_vol - 1000.0).abs() < 1e-2, "stla_vol={stla_vol}");
    }
}
