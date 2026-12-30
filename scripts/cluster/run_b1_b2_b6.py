#!/usr/bin/env python3
"""Cluster benchmark runner for B1 (short-read truth), B2 (long-read truth & SG-NEx),
and B6 (cohort splicing outliers) on BIH HPC SLURM compute nodes.
"""

from __future__ import annotations

import json
import os
import platform
import shutil
import socket
import subprocess
import time
from pathlib import Path

from bench_common import pulsar_identity, sha256_file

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

def repo_git_dirty() -> bool:
    try:
        return bool(subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain", "crates", "scripts"], text=True).strip())
    except Exception:
        return False

PULSAR_BIN = Path(os.environ.get("PULSAR_BIN", BIN_DIR / "pulsar"))
PULSAR_ID = pulsar_identity(PULSAR_BIN)  # the binary's own commit, not this checkout's
GIT_SHA = PULSAR_ID["git_sha"]
PULSAR = f"PULSAR_{PULSAR_ID['version']}"
STARTED_UNIX = int(time.time())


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
    prov = {
        "schema": "https://pulsar.bio/schemas/provenance/v1.json",
        "run_id": f"{name}-{int(time.time())}",
        "hypothesis_id": name,
        "started_at_unix_s": STARTED_UNIX,
        "ended_at_unix_s": int(time.time()),
        "pulsar": {
            **PULSAR_ID,
            "runner_git_sha": repo_git_sha(),
            "runner_git_dirty": repo_git_dirty(),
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
        str(PULSAR_BIN), "index",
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
        # pulsar (3 repeats: r0 = cold, r1..r2 = warm with prebuilt .pidx)
        p_times = []
        p_sam = sr_dir / f"pulsar_t{threads}.sam"
        for rep in range(3):
            dt, _, _ = run_timed([
                str(PULSAR_BIN), "align",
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
            PULSAR: {"cold_s": p_times[0], "warm_median_s": sorted(p_times)[1], "repeats_s": p_times, "accuracy": p_score},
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
            str(PULSAR_BIN), "align",
            "--preset", "sr", "--threads", "16",
            "--fasta", str(sc_dir / "reference.fa"),
            "--gtf", str(sc_dir / "transcripts.gtf"),
            "--vcf", str(sc_dir / "truth_variants.vcf"),
            "--pair", str(sc_dir / "R1.fq"), str(sc_dir / "R2.fq"),
            "-o", str(sc_sam),
        ])
        scenario_results[sc] = score_sam(sc_dir, sc_sam)

    b1_gate_passed = all(
        t[PULSAR]["accuracy"].get("mapping_f1", 0.0) >= 0.95
        and t[PULSAR]["accuracy"].get("junction_f1_0bp", 0.0) >= 0.85
        for t in tools_summary.values()
    )
    payload = {
        "hypothesis_id": "B1_short_read_truth",
        "git_sha": GIT_SHA,
        "seed": 42,
        "gate_passed": b1_gate_passed,
        "index_build_sec": {
            PULSAR: round(t_pidx, 4),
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
            str(PULSAR_BIN), "index",
            "--fasta", str(fa), "--gtf", str(gtf), "--vcf", str(vcf), "-o", str(pidx)
        ])

        mode_threads = {}
        for threads in [16, 32]:
            p_times = []
            p_sam = lr_dir / f"pulsar_{mode}_t{threads}.sam"
            for _ in range(3):
                dt, _, _ = run_timed([
                    str(PULSAR_BIN), "align",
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
                PULSAR: {"cold_s": p_times[0], "warm_median_s": sorted(p_times)[1], "repeats_s": p_times, "accuracy": p_score},
                "minimap2_2.28": {"cold_s": m_times[0], "warm_median_s": sorted(m_times)[1], "repeats_s": m_times, "accuracy": m_score},
            }
        modes_out[mode] = mode_threads

    b2_gate_passed = all(
        t[PULSAR]["accuracy"].get("mapping_f1", 0.0) >= 0.95
        and t[PULSAR]["accuracy"].get("junction_f1_0bp", 0.0) >= 0.85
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


def run_b6() -> None:
    print("=== Running B6 Cohort Splicing Outliers ===")
    co_dir = WORK / "b6_cohort"
    co_dir.mkdir(parents=True, exist_ok=True)
    design_toml = co_dir / "cohort.toml"
    design_toml.write_text(
        "depth = 20000.0\nlatent_factors = 1\nsplicing_outlier_freq = 0.05\n",
        encoding="utf-8",
    )
    run_timed([
        str(BIN_DIR / "pulsar-sim"),
        "cohort",
        "--design", str(design_toml),
        "--samples", "30",
        "--cases", "6",
        "--mode", "sr",
        "--seed", "42",
        "--threads", "16",
        "--no-sam",
        "--out-dir", str(co_dir),
    ])
    cohort_meta = co_dir / "cohort"
    fa = cohort_meta / "reference.fa"
    gtf = cohort_meta / "transcripts.gtf"
    pidx = co_dir / "cohort.pidx"
    run_timed([
        str(PULSAR_BIN), "index",
        "--fasta", str(fa), "--gtf", str(gtf), "-o", str(pidx),
    ])

    samples = [
        line.split("\t", 1)[0]
        for line in (cohort_meta / "samples.tsv").read_text(encoding="utf-8").splitlines()[1:]
        if line.strip()
    ]
    fraser_specs: list[str] = []
    align_sec = 0.0
    for sid in samples:
        sdir = co_dir / sid
        fraser = sdir / "pulsar.fraser.tsv"
        dt, _, _ = run_timed([
            str(PULSAR_BIN), "align",
            "--preset", "sr", "--threads", "16",
            "--index", str(pidx),
            "--fasta", str(fa), "--gtf", str(gtf),
            "--pair", str(sdir / "R1.fq"), str(sdir / "R2.fq"),
            "--out-fraser", str(fraser),
        ], env={"RAYON_NUM_THREADS": "16"})
        align_sec += dt
        fraser_specs.append(f"{sid}={fraser}")

    screen_tsv = co_dir / "splice_screen.tsv"
    # Synthetic genome has ~40 junctions (too few for bb-ae latent-q estimation); use loo-bb.
    screen_cmd = [
        str(PULSAR_BIN), "splice-screen", "--null", "loo-bb", "--all",
        "-o", str(screen_tsv), *fraser_specs,
    ]
    dt_16, _, _ = run_timed(screen_cmd, env={"RAYON_NUM_THREADS": "16"})
    dt_32, _, _ = run_timed(screen_cmd, env={"RAYON_NUM_THREADS": "32"})

    truth_outliers = cohort_meta / "truth_splicing_outliers.tsv"
    score_json = co_dir / "outlier_score.json"
    run_timed([
        str(BIN_DIR / "pulsar-sim"), "score-outliers",
        "--truth", str(truth_outliers),
        "--calls", str(screen_tsv),
        "--format", "pulsar-fraser",
        "--out", str(score_json),
    ])
    outlier_score = json.loads(score_json.read_text(encoding="utf-8"))
    b6_gate_passed = (
        outlier_score.get("n_truth", 0) > 0
        and outlier_score.get("auprc", 0.0) >= 0.90
        and outlier_score.get("tp", 0) > 0
    )

    payload = {
        "hypothesis_id": "B6_splicing_outliers_cohort",
        "method_name": "Intron-Jaccard Beta-Binomial Screen (loo-bb)",
        "git_sha": GIT_SHA,
        "seed": 42,
        "n_samples": len(samples),
        "gate_passed": b6_gate_passed,
        "align_cohort_sec": round(align_sec, 4),
        "threads_16_sec": round(dt_16, 4),
        "threads_32_sec": round(dt_32, 4),
        "injected_outlier_events": outlier_score.get("n_truth", 0),
        "outlier_score": outlier_score,
    }
    write_with_prov("B6_splicing_outliers_cohort", payload)


if __name__ == "__main__":
    run_b1()
    run_b2()
    run_b6()
    shutil.rmtree(WORK, ignore_errors=True)
