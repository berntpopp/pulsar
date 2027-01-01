#!/usr/bin/env python3
"""Tier-0 golden gate driver; run it through `scripts/golden_gate.sh` (usage there).

Every step runs at 1 and at 4 threads. An artifact is reduced to a digest and a record count; the gate fails
on a failed command, a missing, malformed or empty artifact, a 1T/4T difference and any difference from
fixtures/golden/manifest.tsv. `cross_checks()` compares outputs that must agree with each other.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import zlib
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import golden_data  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
GOLDEN = ROOT / "fixtures/golden"
MANIFEST = GOLDEN / "manifest.tsv"
MANIFEST_HEADER = "artifact\trecords\tsha256"
MAX_FIXTURE_BYTES = 150 * 1024
THREADS = (1, 4)
STEP_TIMEOUT_S = 300
PCRM_MAGIC = b"PCRM\x02\x00PULSAR_CRAM_CONTAINER"
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


class GateError(Exception):
    """One failed check."""


@dataclass(frozen=True)
class Step:
    """One command. `{out}` in `args` is its output prefix, `{t}` the thread count, `{dep}` the prefix of `after`."""

    name: str
    args: tuple[str, ...]
    outputs: dict[str, str]  # artifact suffix -> kind (key of `READERS`)
    after: str | None = None
    env_threads: bool = False  # cohort commands take the thread count from RAYON_NUM_THREADS only


@dataclass
class Results:
    digests: dict[str, tuple[int, str]] = field(default_factory=dict)  # artifact -> (records, sha256)
    errors: list[str] = field(default_factory=list)


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def text_digest(raw: bytes, drop: bytes, comment: bytes) -> tuple[int, str]:
    lines = [ln for ln in raw.splitlines(keepends=True) if not ln.startswith(drop)]
    return sum(not ln.startswith(comment) for ln in lines), sha(b"".join(lines))


def read_sam(raw: bytes) -> tuple[int, str]:
    return text_digest(raw, b"@PG", b"@")


def read_vcf(raw: bytes) -> tuple[int, str]:
    return text_digest(raw, b"##source=", b"#")


def read_tsv(raw: bytes) -> tuple[int, str]:
    """Table with one header line."""
    return max(0, len(raw.splitlines()) - 1), sha(raw)


def read_bedgraph(raw: bytes) -> tuple[int, str]:
    return len(raw.splitlines()), sha(raw)


def read_qc(raw: bytes) -> tuple[int, str]:
    return int(json.loads(raw)["total_reads"]), sha(raw)


def read_index(raw: bytes) -> tuple[int, str]:
    """Size in bytes and digest of the whole file (it holds no path, date or program version)."""
    return len(raw), sha(raw)


def read_bam(raw: bytes) -> tuple[int, str]:
    """Digest of the decompressed BAM without `@PG`; counts the alignment records."""
    if not raw.endswith(BGZF_EOF):
        raise ValueError("no BGZF EOF block")
    bam = gzip.decompress(raw)
    if bam[:4] != b"BAM\1":
        raise ValueError("no BAM magic")
    text_len = int.from_bytes(bam[4:8], "little")
    header = b"".join(ln for ln in bam[8 : 8 + text_len].splitlines(keepends=True) if not ln.startswith(b"@PG"))
    body = 8 + text_len
    pos, n_ref = body + 4, int.from_bytes(bam[body : body + 4], "little")
    for _ in range(n_ref):
        pos += 8 + int.from_bytes(bam[pos : pos + 4], "little")
    records = 0
    while pos < len(bam):
        pos += 4 + int.from_bytes(bam[pos : pos + 4], "little")
        records += 1
    if pos != len(bam):
        raise ValueError("truncated BAM record")
    return records, sha(header + bam[body:])


def read_pcrm(raw: bytes) -> tuple[int, str]:
    """Digest of a PCRM container without `@PG`; counts read pairs (layout: pulsar_io::cram)."""
    pos = len(PCRM_MAGIC)
    if raw[:pos] != PCRM_MAGIC:
        raise ValueError("no PCRM magic")
    size = int.from_bytes(raw[pos : pos + 4], "little")
    header = zlib.decompress(raw[pos + 4 : pos + 4 + size], -15)
    kept = b"".join(ln for ln in header.splitlines(keepends=True) if not ln.startswith(b"@PG"))
    body = raw[pos + 4 + size + 4 :]  # after the header's CRC-32
    if len(body) <= 8 or body[-8:-4] != bytes(4):
        raise ValueError("no PCRM slices or no terminator")
    return int.from_bytes(body[:4], "little"), sha(kept + body)


READERS: dict[str, Callable[[bytes], tuple[int, str]]] = {
    "sam": read_sam, "vcf": read_vcf, "tsv": read_tsv, "bedgraph": read_bedgraph, "qc": read_qc,
    "pidx": read_index, "bam": read_bam, "pcrm": read_pcrm,
}  # fmt: skip


def align_step(name: str, preset: str, reads: tuple[str, ...], outputs: dict[str, str], *extra: str, **kw) -> Step:
    """`align` step; `-o` for the alignment format, `--out-<suffix>` for the rest."""
    main = next(o for o in outputs if o in ("sam", "bam", "pcrm"))
    genome = () if "--fasta" in extra else ("--fasta", "{ref}", "--gtf", "{gtf}")
    side = [a for o in outputs if o != main for a in (f"--out-{o}", "{out}." + o)]
    args = ("align", "--preset", preset, *genome, *reads, "-o", "{out}." + main, *side, "--threads", "{t}", *extra)
    return Step(name, args, outputs, **kw)


def cohort_step(name: str, command: str, suffix: str, samples: int, *extra: str, outputs: dict[str, str]) -> Step:
    tables = tuple(f"S{s:03d}={{data}}/cohort/S{s:03d}.{suffix}.tsv" for s in range(samples))
    return Step(name, (command, *extra, "-o", "{out}.tsv", *tables), outputs, env_threads=True)


def steps() -> list[Step]:
    sr = ("--pair", "{golden}/sr/R1.fq.gz", "{golden}/sr/R2.fq.gz")
    sim = ("--pair", "{data}/sim_R1.fq", "{data}/sim_R2.fq")
    vcf = ("--vcf", "{data}/sim.vcf", "--vcf-sample", "GOLD")
    fus = ("--fasta", "{data}/fus.fa", "--gtf", "{data}/fus.gtf")
    tables = {"fraser": "tsv", "counts": "tsv", "exon-counts": "tsv", "ir": "tsv", "dog": "tsv"}
    sr_outputs = {"sam": "sam", "vcf": "vcf", **tables, "bedgraph": "bedgraph", "qc": "qc"}
    long_outputs = {"sam": "sam", "phased-vcf": "vcf", "asj": "tsv"}
    ase = ("--library-strand", "forward", "--ase-overlap", "all", "--count-ambiguous", "drop",
           "--count-multimappers", "unique", "--rg", "@RG\\tID:g\\tSM:GOLD")  # fmt: skip
    out = [
        align_step("sr", "sr", sr, sr_outputs),
        align_step("sr_bam", "sr", sr, {"bam": "bam"}),
        align_step("sr_pcrm", "sr", sr, {"pcrm": "pcrm"}),
        # Own fixture with stored STAR output; `star_files_test.rs` compares the two.
        align_step("sr_star", "sr", ("--pair", "{star}/R1.fq", "{star}/R2.fq"),
                   {"bam": "bam", "star-counts": "bedgraph", "star-log": "bedgraph"}, "--mapq-unique", "255",
                   "--fasta", "{star}/ref.fa", "--gtf", "{star}/genes.gtf"),
        align_step("sr_two_pass", "sr", sim, {"sam": "sam", "fraser": "tsv"}, "--two-pass", "--learn-single-fragment"),
        align_step("sr_single", "sr", ("--single", "{golden}/sr/R1.fq.gz"), {"sam": "sam", "counts": "tsv"}),
        align_step("sr_sim", "sr", sim, {"sam": "sam", "vcf": "vcf", **tables}, "--ase-from-calls"),
        align_step("sr_sim_vcf", "sr", sim, {"sam": "sam", "vcf": "vcf", **tables}, *vcf),
        align_step("sr_sim_vcf_ase", "sr", sim, {"sam": "sam", "counts": "tsv"}, *vcf, *ase),
        Step("index", ("index", "--fasta", "{ref}", "--gtf", "{gtf}", "-o", "{out}.pidx"), {"pidx": "pidx"},
             env_threads=True),
        align_step("sr_from_index", "sr", sr, {"sam": "sam"}, "--index", "{dep}.pidx", after="index"),
    ]  # fmt: skip
    for preset in ("ont-cdna", "ont-drna", "hifi"):
        name = preset.replace("-", "_")
        if preset != "ont-drna":
            # The ONT fixture reads support no ASJ row; `ont_cdna_sim` covers that output.
            fixture = {k: v for k, v in long_outputs.items() if k != "asj" or preset == "hifi"}
            out.append(align_step(name, preset, ("--long", f"{{golden}}/{preset}/R1.fq.gz"), fixture))
        out.append(align_step(f"{name}_sim", preset, ("--long", "{data}/sim_long.fq"), long_outputs))
        out.append(align_step(f"{name}_fusion", preset, ("--long", "{data}/fus_long.fq"),
                              {"sam": "sam", "fusions": "tsv"}, *fus))  # fmt: skip
    out.append(align_step("sr_fusion", "sr", ("--pair", "{data}/fus_R1.fq", "{data}/fus_R2.fq"),
                          {"sam": "sam", "fusions": "tsv"}, *fus))  # fmt: skip
    out.append(align_step("sr_inverted_copy", "sr", ("--single", "{data}/inv.fq"), {"sam": "sam", "counts": "tsv"},
                          "--fasta", "{data}/inv.fa", "--gtf", "{data}/inv.gtf"))  # fmt: skip
    n, rank = golden_data.N_SAMPLES, golden_data.RANK_SAMPLES
    calls = {"tsv": "tsv", "tsv.samples.tsv": "tsv"}
    bb, nb = (("--null", null, "--latent-q", "2") for null in ("bb-ae", "nb-ae"))
    out += [
        cohort_step("splice_screen", "splice-screen", "fraser", n, *bb, outputs=calls),
        cohort_step("splice_screen_all", "splice-screen", "fraser", n, *bb, "--all", outputs={"tsv": "tsv"}),
        cohort_step("splice_screen_rank", "splice-screen", "fraser", rank, *bb, outputs={"tsv": "tsv"}),
        cohort_step("splice_screen_loo", "splice-screen", "fraser", n, "--null", "loo-bb", outputs={"tsv": "tsv"}),
        cohort_step("outrider", "outrider", "genes", n, *nb, outputs={"tsv": "tsv"}),
        cohort_step("outrider_all", "outrider", "genes", n, *nb, "--all", outputs={"tsv": "tsv"}),
        cohort_step("outrider_t", "outrider", "genes", n, "--null", "t", outputs={"tsv": "tsv"}),
    ]
    return out


def prefix(work: Path, step: str, threads: int) -> Path:
    return work / f"{step}_{threads}T"


def run_step(binary: Path, work: Path, step: Step, threads: int) -> None:
    out = prefix(work, step.name, threads)
    values = {"ref": GOLDEN / "reference.fa", "gtf": GOLDEN / "transcripts.gtf", "golden": GOLDEN, "star": ROOT / "fixtures/star",
              "data": work / "data", "out": out, "t": threads,
              "dep": prefix(work, step.after, threads) if step.after else ""}  # fmt: skip
    cmd = [str(binary), *(a.format(**values) for a in step.args)]
    env = {k: v for k, v in os.environ.items() if k != "RAYON_NUM_THREADS"}
    if step.env_threads:
        env["RAYON_NUM_THREADS"] = str(threads)
    done = subprocess.run(cmd, env=env, capture_output=True, text=True, timeout=STEP_TIMEOUT_S, check=False)
    if done.returncode != 0:
        raise GateError(f"{step.name} {threads}T: exit {done.returncode}: {done.stderr.strip()[-400:]}")


def digest(work: Path, step: Step, threads: int, suffix: str, kind: str) -> tuple[int, str]:
    label = f"{step.name}.{suffix} {threads}T"
    try:
        records, value = READERS[kind](Path(f"{prefix(work, step.name, threads)}.{suffix}").read_bytes())
    except (OSError, EOFError, ValueError, KeyError, zlib.error) as e:
        raise GateError(f"{label}: unreadable: {e}") from e
    if records == 0:
        raise GateError(f"{label}: no records")
    return records, value


def run_chain(binary: Path, work: Path, chain: tuple[Step, ...], threads: int) -> Results:
    """Run dependent steps in order and digest their outputs; stop at the first failed command."""
    res = Results()
    for step in chain:
        try:
            run_step(binary, work, step, threads)
        except (GateError, OSError, subprocess.TimeoutExpired) as e:
            res.errors.append(str(e))
            return res
        for suffix, kind in step.outputs.items():
            try:
                res.digests[f"{step.name}.{suffix}"] = digest(work, step, threads, suffix, kind)
            except GateError as e:
                res.errors.append(str(e))
    return res


def run_all(binary: Path, work: Path) -> Results:
    """All steps at 1T and 4T; the merged digests are those that agree."""
    todo = steps()
    chains = [(s, *(d for d in todo if d.after == s.name)) for s in todo if s.after is None]
    jobs = [(c, t) for c in chains for t in THREADS]
    with ThreadPoolExecutor(max_workers=max(2, (os.cpu_count() or 2) // 2)) as pool:
        done = list(pool.map(lambda j: run_chain(binary, work, *j), jobs))
    by_threads = {t: Results() for t in THREADS}
    for (_, t), res in zip(jobs, done, strict=True):
        by_threads[t].digests.update(res.digests)
        by_threads[t].errors += res.errors
    one, four = (by_threads[t] for t in THREADS)
    out = Results(errors=one.errors + four.errors)
    for step in todo:
        for suffix in step.outputs:
            name = f"{step.name}.{suffix}"
            if name not in one.digests or name not in four.digests:
                continue  # already in `errors`
            if one.digests[name] != four.digests[name]:
                out.errors.append(f"{name}: 1T and 4T differ: {one.digests[name]} != {four.digests[name]}")
            else:
                out.digests[name] = one.digests[name]
    return out


def rows(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, ln.split("\t"), strict=True)) for ln in lines[1:]]


def cross_checks(work: Path, res: Results) -> list[str]:
    """Properties that hold whatever the manifest says."""
    bad = []
    d = res.digests
    if d["sr_from_index.sam"] != d["sr.sam"]:
        bad.append("align --index <pidx> differs from align --fasta/--gtf")
    if d["sr_bam.bam"][0] != d["sr.sam"][0]:
        bad.append(f"BAM holds {d['sr_bam.bam'][0]} records, SAM {d['sr.sam'][0]}")
    splice, expression = golden_data.planted_calls()
    called = {(r["sample"], r["chrom"], r["donor_0b"]) for r in rows(work / "splice_screen_1T.tsv")}
    if called != splice:
        bad.append(f"splice-screen calls {sorted(called)}, planted {sorted(splice)}")
    called_genes = {(r["sample"], r["gene_id"]) for r in rows(work / "outrider_1T.tsv")}
    if called_genes != expression:
        bad.append(f"outrider calls {sorted(called_genes)}, planted {sorted(expression)}")
    want = ("chrF1", str(golden_data.FUSION_BP[0]), "chrF2", str(golden_data.FUSION_BP[1]))
    for step in ("sr_fusion", "ont_cdna_fusion", "ont_drna_fusion", "hifi_fusion"):
        found = [(r["chrom_a"], r["bp_a_0b"], r["chrom_b"], r["bp_b_0b"]) for r in rows(work / f"{step}_1T.fusions")]
        if found != [want]:
            bad.append(f"{step} reports {found}, simulated {want}")
    return bad


def manifest_text(res: Results) -> str:
    return "\n".join([MANIFEST_HEADER, *(f"{a}\t{n}\t{h}" for a, (n, h) in res.digests.items())]) + "\n"


def compare_manifest(text: str, path: Path) -> list[str]:
    """Differences between the computed manifest and `path`, one per artifact."""
    if not path.is_file():
        return [f"{path} missing (run scripts/golden_gate.sh --update)"]
    committed = path.read_text().splitlines()
    if not committed or committed[0] != MANIFEST_HEADER:
        return [f"{path}: header is not '{MANIFEST_HEADER}' (run scripts/golden_gate.sh --update)"]
    new, old = ({ln.split("\t")[0]: ln for ln in lines[1:]} for lines in (text.splitlines(), committed))
    return [
        f"{a}: manifest {old.get(a, 'has no row')!r}, now {new.get(a, 'not produced')!r}"
        for a in dict.fromkeys([*new, *old])
        if new.get(a) != old.get(a)
    ]


def fixture_errors() -> list[str]:
    size = sum(p.stat().st_size for p in GOLDEN.rglob("*") if p.is_file())
    return [f"fixtures/golden is {size} bytes (limit {MAX_FIXTURE_BYTES})"] if size > MAX_FIXTURE_BYTES else []


def gate(binary: Path, manifest: Path, update: bool) -> list[str]:
    """Run the gate; returns the failures. `update` writes `manifest` if everything else holds."""
    if not os.access(binary, os.X_OK) or not binary.is_file():
        return [f"no executable at {binary}"]
    with tempfile.TemporaryDirectory(prefix="pulsar-golden.") as tmp:
        work = Path(tmp)
        data = work / "data"
        data.mkdir()
        golden_data.reads(GOLDEN, data)
        golden_data.fusion(data)
        golden_data.inverted_copy(data)
        golden_data.cohort(data / "cohort")
        res = run_all(binary, work)
        errors = fixture_errors() + res.errors
        errors += [] if res.errors else cross_checks(work, res)
    if errors:
        return errors
    text = manifest_text(res)
    if update:
        manifest.write_text(text)
        print(f"==> wrote {manifest} ({len(res.digests)} artifacts)")
        return []
    drift = compare_manifest(text, manifest)
    if not drift:
        print(f"==> Tier-0 golden gate PASS ({len(res.digests)} artifacts match, none empty, 1T == 4T)")
    return drift


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bin", type=Path)
    ap.add_argument("--update", action="store_true")
    ap.add_argument("--manifest", type=Path, default=MANIFEST, help="other manifest path (tests)")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        import golden_gate_selftest

        return golden_gate_selftest.main()
    if a.bin is None:
        ap.error("--bin is required")
    errors = gate(a.bin.resolve(), a.manifest, a.update)
    for e in errors:
        print(f"FAIL: {e}", file=sys.stderr)
    if errors:
        print(
            "Tier-0 golden gate FAILED. If only digests differ and the change is intended: run\n"
            "'scripts/golden_gate.sh --update', add the reason to docs/intended-divergences.md and\n"
            "put (OUTPUT-CHANGING) in the PR title.",
            file=sys.stderr,
        )
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
