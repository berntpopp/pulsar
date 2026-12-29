# Contributing to PULSAR

Thank you for your interest in contributing to PULSAR.

## Clean-Room Rule

PULSAR is a clean-room implementation written strictly from published mathematical specifications and [`ARCHITECTURE.md`](ARCHITECTURE.md). **Do not copy, port, or translate GPL/LGPL source code** (for example `HISAT2`, `Subread`, `BWA`, or `STAR`). External tools serve solely as black-box validation oracles.

## Development Setup & Verification

PULSAR pins Rust `1.99.1` (Edition `2024`, Cargo resolver `3`) in [`rust-toolchain.toml`](rust-toolchain.toml).

```bash
# Optional: fetch SHA-256-pinned public test fixtures into data/ (gitignored)
python3 scripts/fetch_data.py

# Fast local check (fmt, clippy, <=700 LOC/file, cargo nextest)
./scripts/check.sh

# Full pre-PR gate (+ selftest, doctest, docs, shear, typos, deny, meta)
./scripts/check.sh full

# Tier-0 offline deterministic golden gate (1T == 4T)
./scripts/golden_gate.sh
```

Never commit downloaded datasets (`data/` is gitignored). Tiny deterministic fixtures (`< 200 KB`) go under `fixtures/` with clear provenance comments.

## Engineering & Safety Budgets

Enforced by `Cargo.toml`, [`clippy.toml`](clippy.toml), and [`scripts/check.sh`](scripts/check.sh):

- **Crate DAG (dependencies point left only):** `pulsar-core` (pure, sync, zero filesystem I/O) ← `pulsar-io` ← `pulsar-eval` ← `pulsar-cli`.
- **Size & complexity:** `<= 700` lines per `.rs` file, `<= 60` code lines per function, `<= 5` parameters, cognitive complexity `<= 15`.
- **Production safety:** No `unwrap`, `expect`, or `panic` on production data paths; permissive dependencies only (`cargo deny check`).
- **`unsafe` discipline:** Workspace-wide `unsafe_code = "deny"`. Opt in only inside isolated SIMD, HugePage/mmap, or POSIX signal modules with `#[allow(unsafe_code, reason = "...")]`, per-block `// SAFETY:` proofs, and scalar reference parity tests.
- **Determinism:** Use fixed seeds (`ChaCha8Rng`/`ChaCha20Rng`), deterministic reductions (`BTreeMap` or sorted vectors), and thread-count-independent output (`1T == 4T`, `16T == 3T`).

## Pull Requests & Output-Change Contract

1. Keep PRs focused, with clear commit messages and passing `./scripts/check.sh full` + `./scripts/golden_gate.sh`.
2. **Output-change contract (`scripts/admission.sh`):**
   - If your change is **byte-identical**, `fixtures/golden/manifest.tsv` must remain unchanged.
   - If your change intentionally modifies any golden artifact in `fixtures/golden/manifest.tsv`, you **must**:
     - Include `(OUTPUT-CHANGING)` in the PR title (and commit subject on direct pushes), and
     - Add a dated entry to [`docs/intended-divergences.md`](docs/intended-divergences.md) explaining the biological/mathematical rationale, affected outputs, and measured metric delta.
3. Update [`docs/known-limits.md`](docs/known-limits.md) if your change resolves or introduces a known limitation.

## Community & Licensing

- All participants must follow the [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).
- Report security issues privately as described in [`SECURITY.md`](SECURITY.md).
- By contributing, you agree that your contributions are licensed under the **[MIT License](LICENSE)**.
