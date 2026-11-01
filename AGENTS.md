# AGENTS.md — PULSAR

Next-generation variant-graph & inline aberrant-splicing RNA-seq aligner in Rust (`MIT OR Apache-2.0`). Read [`ARCHITECTURE.md`](ARCHITECTURE.md) first for the hardware-calibrated 5-pillar architecture and 4 smoke-test specifications.

## Hard rules
1. **Clean room.** Implement strictly from published mathematical specifications and [`ARCHITECTURE.md`](ARCHITECTURE.md). Never copy, port, or translate GPL/LGPL source code (`HISAT2`, `Subread`, `BWA`, etc.). External tools and BAMs (`STAR`, `FRASER 2.0`, `Outrigger`) serve strictly as black-box validation oracles (`data/`, `oracles/`).
2. **Data stays out of git.** Downloaded external datasets go into `data/` (gitignored) via `python3 scripts/fetch_data.py` + `data_manifest.toml` (pinned URL, SHA-256, byte size, licence, DOI/citation). Commit only tiny deterministic fixtures (`< 200 KB`) under `fixtures/` with provenance comments.
3. **Every claim is measured.** Each hypothesis in `experiments/HYPOTHESES.md` has a reproducible CLI/benchmark invocation, raw JSON output in `results/raw/` (gitignored), and a committed summary in `results/<id>.md` (metrics, pass/fail gate verdict, exact command, git SHA, seed).
4. **Determinism.** Fixed seeds (`ChaCha8Rng`/`ChaCha20Rng`), deterministic input-order `frag_id` preservation across multi-threaded bucketing, and `BTreeMap`/sorted reductions before output serialization.
5. **Hardware & Safety Discipline.** `unsafe_code = "deny"` workspace-wide; opt in only inside dedicated `simd` or `hugepage` modules with `#[allow(unsafe_code, reason = "...")]`, per-block `// SAFETY:` proofs, and runtime `is_x86_feature_detected!` parity tests against a safe scalar reference oracle.

## Stack & Budgets
- **Toolchain:** Rust **`1.99.1`** (`rust-toolchain.toml`), Edition `2024`, Cargo resolver `3`.
- **Crate DAG (dependencies point left only):**
  `pulsar-core` (pure, sync, zero filesystem I/O) ← `pulsar-io` (FASTA/FASTQ.gz/GTF/VCF + Linux `mmap`/HugePages) ← `pulsar-eval` (FRASER/STAR oracle comparators & smoke-test harnesses) ← `pulsar-cli` (CLI binary).
- **Budgets (`clippy.toml` + `scripts/check.sh`):** Function `<= 60` code lines, `<= 5` params, cognitive complexity `<= 15`, file `<= 650` lines, zero `unwrap`/`expect`/`panic` on production data paths, permissive dependencies only (`cargo deny check`).
- **Verification commands:** `scripts/check.sh` (fast: `fmt`, `lint`, `loc`, `test` via `cargo nextest`), `scripts/check.sh full` (+ `doctest`, `docs`, `shear`, `typos`, `deny`), and `scripts/bench_lock.sh` for hardware smoke tests.
