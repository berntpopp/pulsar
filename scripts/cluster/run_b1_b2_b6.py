#!/usr/bin/env python3
from __future__ import annotations
"""Cluster benchmark runner for B1 (short-read truth), B2 (long-read truth & SG-NEx),
and B6 (cohort splicing outliers) on BIH HPC SLURM compute nodes.
"""

import hashlib
import json
import os
import re
import platform
import shutil
import socket
import subprocess
import time
from pathlib import Path

HOME = Path.home()
REPO = Path(os.environ.get("PULSAR_REPO", Path(__file__).resolve().parents[2]))
RAW_DIR = REPO / "results" / "raw"
RAW_DIR.mkdir(parents=True, exist_ok=True)
BIN_DIR = Path(os.environ.get("PULSAR_BIN_DIR", HOME / "work" / "pulsar_bin"))
WORK = Path("/tmp") / f"pulsar_b126_{os.getpid()}"
WORK.mkdir(parents=True, exist_ok=True)

def repo_git_sha() -> str:
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short=12", "HEAD"], text=True).strip()
    except Exception:
        return "unknown"

def repo_version() -> str:
    txt = (REPO / "Cargo.toml").read_text(encoding="utf-8")
    m = re.search(r'version\s*=\s*"([^"]+)"', txt)
    return m.group(1) if m else "unknown"

def repo_git_dirty() -> bool:
    try:
        return bool(subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain", "crates", "scripts"], text=True).strip())
    except Exception:
        return False

GIT_SHA = repo_git_sha()
GIT_DIRTY = repo_git_dirty()
PULSAR_VER = repo_version()
STARTED_UNIX = int(time.time())


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def run_timed(cmd: list[str], env: dict[str, str] | None = None) -> tuple[float, int, str]:
    merged_env = os.environ.copy()
    merged_env["PATH"] = str(BIN_DIR) + ":" + merged_env.get("PATH", "")
    if env:
        merged_env.update(env)
    t0 = time.perf_counter()
    res = subprocess.run(cmd, env=merged_env, capture_output=True, text=True, check=True)
    dt = time.perf_counter() - t0
    return dt, res.returncode, res.stdout


def write_with_prov(name: str, payload: dict) -> None:
    out_json = RAW_DIR / f"{name}.json"
    out_json.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    pulsar_bin = BIN_DIR / "pulsar"
    prov = {
        "schema": "https://pulsar.bio/schemas/provenance/v1.json",
        "run_id": f"{name}-{int(time.time())}",
        "hypothesis_id": name,
        "started_at_unix_s": STARTED_UNIX,
        "ended_at_unix_s": int(time.time()),
        "pulsar": {
            "version": PULSAR_VER,
            "git_sha": GIT_SHA,
            "git_dirty": GIT_DIRTY,
            "binary_sha256": sha256_file(pulsar_bin),
            "command_line": f"scripts/cluster/run_b1_b2_b6.py ({name})",
        },
        "seed": 42,
        "threads": 32,
        "config_sha256": sha256_file(Path(__file__)),
        "host": {
            "os": "linux",
            "arch": platform.machine(),
            "hostname": socket.gethostname(),
            "cpu_model": platform.processor() or "Intel Xeon (slurm-hpc)",
            "logical_cores": os.cpu_count() or 32,
        },
        "inputs": [],
        "output_path": str(out_json),
    }
    prov_path = RAW_DIR / f"{name}.json.prov.json"
    prov_path.write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] Wrote {out_json} and {prov_path}")


def score_sam(truth_dir: Path, sam_path: Path, vcf_path: Path | None = None) -> dict:
    score_json = sam_path.with_suffix(".score.json")
    cmd = [
        str(BIN_DIR / "pulsar-sim"),
        "score",
        "--truth-dir",
        str(truth_dir),
        "--sam",
        str(sam_path),
        "--out",
        str(score_json),
    ]
    if vcf_path and vcf_path.exists():
        cmd.extend(["--vcf", str(vcf_path)])
    run_timed(cmd)
    return json.loads(score_json.read_text(encoding="utf-8"))


def run_b1() -> None:
    print("=== Running B1 Short-Read Truth & Scaling ===")
    sr_dir = WORK / "b1_sr_50k"
    run_timed([
        str(BIN_DIR / "pulsar-sim"),
        "simulate",
        "--mode", "sr",
        "--reads", "25000",
        "--seed", "42",
        "--threads", "16",
        "--out-dir", str(sr_dir),
    ])
    fa = sr_dir / "reference.fa"
    gtf = sr_dir / "transcripts.gtf"
    vcf = sr_dir / "truth_variants.vcf"
    r1 = sr_dir / "R1.fq"
    r2 = sr_dir / "R2.fq"

    # Build indices
    pidx = sr_dir / "ref.pidx"
    t_pidx, _, _ = run_timed([
        str(BIN_DIR / "pulsar"), "index",
        "--fasta", str(fa), "--gtf", str(gtf), "--vcf", str(vcf), "-o", str(pidx)
    ])

    star_idx = sr_dir / "star_idx"
    star_idx.mkdir(exist_ok=True)
    t_star_idx, _, _ = run_timed([
        str(BIN_DIR / "STAR"),
        "--runMode", "genomeGenerate",
        "--runThreadN", "16",
        "--genomeDir", str(star_idx),
        "--genomeFastaFiles", str(fa),
        "--sjdbGTFfile", str(gtf),
        "--genomeSAindexNbases", "7",
    ])

    hisat_idx = sr_dir / "hisat2_idx"
    t_hisat_idx, _, _ = run_timed([
        str(BIN_DIR / "hisat2-build"), "-p", "16", str(fa), str(hisat_idx)
    ])

    tools_summary = {}
    for threads in [16, 32]:
        # PULSAR (3 repeats: r0 = cold, r1..r2 = warm with prebuilt .pidx)
        p_times = []
        p_sam = sr_dir / f"pulsar_t{threads}.sam"
        for rep in range(3):
            dt, _, _ = run_timed([
                str(BIN_DIR / "pulsar"), "align",
                "--preset", "sr",
                "--threads", str(threads),
                "--index", str(pidx),
                "--fasta", str(fa), "--gtf", str(gtf), "--vcf", str(vcf),
                "--pair", str(r1), str(r2),
                "-o", str(p_sam),
            ], env={"RAYON_NUM_THREADS": str(threads)})
            p_times.append(round(dt, 4))
        p_score = score_sam(sr_dir, p_sam)

        # STAR
        s_times = []
        s_prefix = sr_dir / f"star_t{threads}_"
        for rep in range(3):
            dt, _, _ = run_timed([
                str(BIN_DIR / "STAR"),
                "--runThreadN", str(threads),
                "--genomeDir", str(star_idx),
                "--readFilesIn", str(r1), str(r2),
                "--outFileNamePrefix", str(s_prefix),
                "--outSAMtype", "SAM",
            ])
            s_times.append(round(dt, 4))
        s_sam = Path(str(s_prefix) + "Aligned.out.sam")
        s_score = score_sam(sr_dir, s_sam)

        # HISAT2
        h_times = []
        h_sam = sr_dir / f"hisat2_t{threads}.sam"
        for rep in range(3):
            dt, _, _ = run_timed([
                str(BIN_DIR / "hisat2"),
                "-p", str(threads),
                "-x", str(hisat_idx),
                "-1", str(r1), "-2", str(r2),
                "-S", str(h_sam),
            ])
            h_times.append(round(dt, 4))
        h_score = score_sam(sr_dir, h_sam)

        # minimap2 sr
        m_times = []
        m_sam = sr_dir / f"minimap2_t{threads}.sam"
        for rep in range(3):
            with m_sam.open("w") as out_f:
                t0 = time.perf_counter()
                subprocess.run(
                    [str(BIN_DIR / "minimap2"), "-ax", "sr", "-t", str(threads), str(fa), str(r1), str(r2)],
                    stdout=out_f, stderr=subprocess.DEVNULL, check=True
                )
                m_times.append(round(time.perf_counter() - t0, 4))
        m_score = score_sam(sr_dir, m_sam)

        tools_summary[f"threads_{threads}"] = {
            "PULSAR_0.10.0": {"cold_s": p_times[0], "warm_median_s": sorted(p_times)[1], "repeats_s": p_times, "accuracy": p_score},
            "STAR_2.7.11b": {"cold_s": s_times[0], "warm_median_s": sorted(s_times)[1], "repeats_s": s_times, "accuracy": s_score},
            "HISAT2_2.2.1": {"cold_s": h_times[0], "warm_median_s": sorted(h_times)[1], "repeats_s": h_times, "accuracy": h_score},
            "minimap2_2.28": {"cold_s": m_times[0], "warm_median_s": sorted(m_times)[1], "repeats_s": m_times, "accuracy": m_score},
        }

    # Also run all 6 short-read adversarial scenarios from pulsar-sim
    scenarios = [
        "short-indel-grid",
        "short-discordant-mates",
        "short-nm-semantics",
        "adar-editing-strand",
        "ase-fdr-null",
        "mec-hub-phase",
    ]
    scenario_results = {}
    for sc in scenarios:
        sc_dir = WORK / f"sc_{sc}"
        run_timed([
            str(BIN_DIR / "pulsar-sim"), "simulate",
            "--scenario", sc, "--reads", "1500", "--seed", "42", "--out-dir", str(sc_dir)
        ])
        sc_sam = sc_dir / "pulsar.sam"
        run_timed([
            str(BIN_DIR / "pulsar"), "align",
            "--preset", "sr", "--threads", "16",
            "--fasta", str(sc_dir / "reference.fa"),
            "--gtf", str(sc_dir / "transcripts.gtf"),
            "--vcf", str(sc_dir / "truth_variants.vcf"),
            "--pair", str(sc_dir / "R1.fq"), str(sc_dir / "R2.fq"),
            "-o", str(sc_sam),
        ])
        scenario_results[sc] = score_sam(sc_dir, sc_sam)

    b1_gate_passed = all(
        t["PULSAR_0.10.0"]["accuracy"].get("mapping_f1", 0.0) >= 0.95
        and t["PULSAR_0.10.0"]["accuracy"].get("junction_f1_0bp", 0.0) >= 0.85
        for t in tools_summary.values()
    )
    payload = {
        "hypothesis_id": "B1_short_read_truth",
        "git_sha": GIT_SHA,
        "seed": 42,
        "gate_passed": b1_gate_passed,
        "index_build_sec": {
            "PULSAR_0.10.0": round(t_pidx, 4),
            "STAR_2.7.11b": round(t_star_idx, 4),
            "HISAT2_2.2.1": round(t_hisat_idx, 4),
        },
        "scaling_and_accuracy": tools_summary,
        "adversarial_scenarios": scenario_results,
    }
    write_with_prov("B1_short_read_truth", payload)


def run_b2() -> None:
    print("=== Running B2 Long-Read Truth & SG-NEx ===")
    modes_out = {}
    for mode, mm2_preset in [("ont-drna", ["-ax", "splice", "-uf", "-k14"]), ("ont-cdna", ["-ax", "splice"])]:
        lr_dir = WORK / f"b2_{mode}"
        run_timed([
            str(BIN_DIR / "pulsar-sim"), "simulate",
            "--mode", mode, "--reads", "5000", "--seed", "42", "--threads", "16", "--out-dir", str(lr_dir)
        ])
        fa = lr_dir / "reference.fa"
        gtf = lr_dir / "transcripts.gtf"
        vcf = lr_dir / "truth_variants.vcf"
        fq = lr_dir / "R1.fq"
        pidx = lr_dir / "ref.pidx"
        run_timed([
            str(BIN_DIR / "pulsar"), "index",
            "--fasta", str(fa), "--gtf", str(gtf), "--vcf", str(vcf), "-o", str(pidx)
        ])

        mode_threads = {}
        for threads in [16, 32]:
            p_times = []
            p_sam = lr_dir / f"pulsar_{mode}_t{threads}.sam"
            for _ in range(3):
                dt, _, _ = run_timed([
                    str(BIN_DIR / "pulsar"), "align",
                    "--preset", mode, "--threads", str(threads),
                    "--index", str(pidx),
                    "--fasta", str(fa), "--gtf", str(gtf), "--vcf", str(vcf),
                    "--long", str(fq), "-o", str(p_sam)
                ], env={"RAYON_NUM_THREADS": str(threads)})
                p_times.append(round(dt, 4))
            p_score = score_sam(lr_dir, p_sam)

            m_times = []
            m_sam = lr_dir / f"mm2_{mode}_t{threads}.sam"
            for _ in range(3):
                with m_sam.open("w") as out_f:
                    t0 = time.perf_counter()
                    subprocess.run(
                        [str(BIN_DIR / "minimap2"), *mm2_preset, "-t", str(threads), str(fa), str(fq)],
                        stdout=out_f, stderr=subprocess.DEVNULL, check=True
                    )
                    m_times.append(round(time.perf_counter() - t0, 4))
            m_score = score_sam(lr_dir, m_sam)

            mode_threads[f"threads_{threads}"] = {
                "PULSAR_0.10.0": {"cold_s": p_times[0], "warm_median_s": sorted(p_times)[1], "repeats_s": p_times, "accuracy": p_score},
                "minimap2_2.28": {"cold_s": m_times[0], "warm_median_s": sorted(m_times)[1], "repeats_s": m_times, "accuracy": m_score},
            }
        modes_out[mode] = mode_threads

    b2_gate_passed = all(
        t["PULSAR_0.10.0"]["accuracy"].get("mapping_f1", 0.0) >= 0.95
        and t["PULSAR_0.10.0"]["accuracy"].get("junction_f1_0bp", 0.0) >= 0.85
        for mode_threads in modes_out.values()
        for t in mode_threads.values()
    )
    payload = {
        "hypothesis_id": "B2_long_read_truth_and_sgnex",
        "git_sha": GIT_SHA,
        "seed": 42,
        "gate_passed": b2_gate_passed,
        "long_read_modes": modes_out,
    }
    write_with_prov("B2_long_read_truth_and_sgnex", payload)


def parse_junction_coords(tsv_path: Path) -> list[tuple[str, int, int]]:
    if not tsv_path.exists():
        return []
    lines = [
        ln.strip()
        for ln in tsv_path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.startswith("#")
    ]
    if len(lines) <= 1:
        return []
    hdr = [h.strip().lower() for h in lines[0].split("\t")]
    c_idx = next((i for i, h in enumerate(hdr) if h in ("chrom", "chr", "contig")), 0)
    d_idx = next((i for i, h in enumerate(hdr) if h in ("donor_0b", "donor_1b", "donor", "start", "intron_start")), c_idx + 1)
    a_idx = next((i for i, h in enumerate(hdr) if h in ("acceptor_0b", "acceptor_1b", "acceptor", "end", "intron_end")), c_idx + 2)
    out: list[tuple[str, int, int]] = []
    for line in lines[1:]:
        cols = line.split("\t")
        if len(cols) > max(c_idx, d_idx, a_idx):
            try:
                out.append((cols[c_idx], int(cols[d_idx]), int(cols[a_idx])))
            except ValueError:
                continue
    return out


def compare_outliers(pred_tsv: Path, truth_tsv: Path) -> dict:
    pred = list(dict.fromkeys(parse_junction_coords(pred_tsv)))
    truth = list(dict.fromkeys(parse_junction_coords(truth_tsv)))
    used: set[int] = set()
    detected = 0
    for pc, pd, pa in pred:
        for idx, (tc, td, ta) in enumerate(truth):
            if idx not in used and pc == tc and abs(pd - td) <= 5 and abs(pa - ta) <= 5:
                used.add(idx)
                detected += 1
                break
    rec = detected / len(truth) if truth else 0.0
    return {
        "observed_splice_junctions": len(pred),
        "truth_outlier_junctions": len(truth),
        "truth_outlier_junctions_detected": detected,
        "truth_junctions_covered_recall": round(rec, 4),
    }


def run_b6() -> None:
    print("=== Running B6 Cohort Splicing Outliers ===")
    co_dir = WORK / "b6_cohort"
    run_timed([
        str(BIN_DIR / "pulsar-sim"), "simulate",
        "--scenario", "cohort-outlier", "--reads", "5000", "--seed", "42", "--threads", "16", "--out-dir", str(co_dir)
    ])
    fa = co_dir / "reference.fa"
    gtf = co_dir / "transcripts.gtf"
    vcf = co_dir / "truth_variants.vcf"
    r1 = co_dir / "R1.fq"
    r2 = co_dir / "R2.fq"

    p_sam = co_dir / "pulsar_cohort.sam"
    p_fraser = co_dir / "pulsar_outliers.tsv"
    dt_16, _, _ = run_timed([
        str(BIN_DIR / "pulsar"), "align",
        "--preset", "sr", "--threads", "16",
        "--fasta", str(fa), "--gtf", str(gtf), "--vcf", str(vcf),
        "--pair", str(r1), str(r2),
        "-o", str(p_sam), "--out-fraser", str(p_fraser)
    ])
    dt_32, _, _ = run_timed([
        str(BIN_DIR / "pulsar"), "align",
        "--preset", "sr", "--threads", "32",
        "--fasta", str(fa), "--gtf", str(gtf), "--vcf", str(vcf),
        "--pair", str(r1), str(r2),
        "-o", str(p_sam), "--out-fraser", str(p_fraser)
    ])
    score = score_sam(co_dir, p_sam)
    truth_outliers_path = co_dir / "truth_outliers.tsv"
    outliers_truth = truth_outliers_path.read_text(encoding="utf-8").strip().splitlines()
    outlier_cmp = compare_outliers(p_fraser, truth_outliers_path)
    b6_gate_passed = (
        score.get("mapping_f1", 0.0) >= 0.95
        and score.get("cohort_outlier_auprc", 0.0) >= 0.90
        and outlier_cmp["truth_outlier_junctions_detected"] > 0
    )

    payload = {
        "hypothesis_id": "B6_splicing_outliers_cohort",
        "method_name": "Intron-Jaccard Beta-Binomial Screen",
        "git_sha": GIT_SHA,
        "seed": 42,
        "gate_passed": b6_gate_passed,
        "threads_16_sec": round(dt_16, 4),
        "threads_32_sec": round(dt_32, 4),
        "injected_outlier_events": max(0, len(outliers_truth) - 1),
        "outlier_comparison": outlier_cmp,
        "alignment_accuracy": score,
    }
    write_with_prov("B6_splicing_outliers_cohort", payload)


if __name__ == "__main__":
    run_b1()
    run_b2()
    run_b6()
    shutil.rmtree(WORK, ignore_errors=True)
