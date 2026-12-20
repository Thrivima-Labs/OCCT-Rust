# Brief template for a porting agent

Copy this, fill the brackets from a ROADMAP.md task card, and give it to one agent. One crate (or one clearly bounded
module set) per agent; paths never overlap between agents running at the same time.

---

You are porting part of Open CASCADE Technology (OCCT) 8.0.2 to Rust, in the local research repository
~/Documents/occt-rs. Read `AGENTS.md` first, then `docs/STATUS.md`, `docs/ARCHITECTURE.md`, `docs/PORTING-GUIDE.md`,
and the reports of the crates you build on: [docs/occt-<dep>.md, ...]. Those crates are finished: use them, do not
edit them; if you need something missing, write a private helper in your crate and record it as a follow-up in your
doc. [Other agents running at the same time: <crate> (<scope>), ...; do not touch their paths.]

Your crate: **occt-[name]** (create `crates/occt-[name]` with Cargo.toml and src/lib.rs in one commit). You own it,
plus `oracle/[prefix]*.cpp`, `goldens/[prefix]*.json` and `docs/occt-[name].md`. [If you also own modules in a
finished crate, name them here and say to record the change in that crate's doc under "follow-ups".]

Port from `~/Documents/occt-rs-ref/occt-8.0.2/src`: [packages and classes, in priority order, from the task card].

Prove it: oracles with many deterministic cases (Rng in oracle/oracle.hxx) weighted to the hard cases [list from the
card]; record every output value, every discrete result, OCCT's throws (`"e":1`) and, for iterative code, call or
iteration counts. Rust tests with `occt_testkit::Agreement` asserting the smallest ulps budget that holds (0 wherever
possible; explain any other). Check the oracles with AddressSanitizer and keep OCCT's undefined-behaviour cases out of
the goldens, documented. Benchmark (`examples/bench.rs` + `oracle/[prefix]_bench.cpp`, same inputs, equal checksums)
with ns/op Rust vs OCCT.

Work fully and unattended: make your own decisions, keep going until the scope is done or you are truly blocked,
commit often (your paths only; never push; never touch ~/Documents/graphicad; stop if `df -h /` shows under 3 GB).
Finish with `docs/occt-[name].md` following the template in the porting guide (§9). Your final message summarises it
in a few lines with exact numbers: values compared, bit-identical, worst ulps, error cases agreed, tests, benchmark
ratios, what is not ported, follow-ups.

---

## Coordinator checklist when the agent finishes

1. `git log` and `git status`: everything committed, nothing outside its paths (or explained).
2. Clean-build verification: `cargo test --release -p occt-[name]` (and the crates it touched), `cargo clippy -p
   occt-[name] --all-targets`.
3. Spot-check the agreement summaries (`-- --nocapture`): any budget above 0 explained in the doc?
4. Move its row to "Done" in STATUS.md with the verified numbers; add its follow-ups; commit Cargo.lock.
5. Delete any scratch builds it left.
