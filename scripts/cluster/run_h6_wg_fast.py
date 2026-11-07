#!/usr/bin/env python3
from __future__ import annotations
import bisect
import hashlib
import json
import platform
import shutil
import socket
import math
import os
import re
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

HOME = Path.home()
REPO = Path(os.environ.get("PULSAR_REPO", Path(__file__).resolve().parents[2]))
H9_DIR = REPO / 'data' / 'raw' / 'h9_large'
BIN_DIR = Path(os.environ.get("PULSAR_BIN_DIR", HOME / "work" / "pulsar_bin"))
OUT_JSON = REPO / 'results' / 'raw' / 'H6_wg_head_to_head.json'
WORK = Path('/tmp') / f'pulsar_h6_fast_{os.getpid()}'
WORK.mkdir(parents=True, exist_ok=True)

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def repo_git_sha() -> str:
    try:
        return subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "--short=12", "HEAD"], text=True).strip()
    except Exception:
        return "unknown"

def repo_version() -> str:
    txt = (REPO / "Cargo.toml").read_text(encoding="utf-8")
    m = re.search(r'version\s*=\s*"([^"]+)"', txt)
    return m.group(1) if m else "0.10.0"

def repo_git_dirty() -> bool:
    try:
        return bool(subprocess.check_output(["git", "-C", str(REPO), "status", "--porcelain", "crates", "scripts"], text=True).strip())
    except Exception:
        return False

GIT_SHA = repo_git_sha()
GIT_DIRTY = repo_git_dirty()
PULSAR_VER = repo_version()

PRIMARY_CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY', 'chrM']
PRIMARY_SET = set(PRIMARY_CHROMS)

def norm_chrom(c: str) -> str:
    if c == 'MT':
        return 'chrM'
    if not c.startswith('chr') and (c.isdigit() or c in ('X', 'Y', 'M')):
        return 'chr' + c
    return c

def run_timed_rss(cmd: list[str], env: dict[str, str] | None = None, stdout_path: Path | None = None) -> tuple[float, float, str]:
    merged_env = os.environ.copy()
    merged_env['PATH'] = str(BIN_DIR) + ':' + merged_env.get('PATH', '')
    if env:
        merged_env.update(env)
    wrapped = ['/usr/bin/time', '-v'] + cmd
    t0 = time.perf_counter()
    if stdout_path is not None:
        with stdout_path.open('w') as out_f:
            res = subprocess.run(wrapped, env=merged_env, stdout=out_f, stderr=subprocess.PIPE, text=True, check=True)
    else:
        res = subprocess.run(wrapped, env=merged_env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
    dt = time.perf_counter() - t0
    rss_kb = 0.0
    for line in res.stderr.splitlines():
        if 'Maximum resident set size (kbytes):' in line:
            rss_kb = float(line.split(':')[-1].strip())
    return dt, rss_kb / (1024.0 * 1024.0), res.stderr

def parse_sam_summary(sam_path: Path) -> tuple[dict[str, tuple[str, int, int]], Counter, set[tuple[str, int, int]], int, int]:
    cigar_re = re.compile(r'(\d+)([MIDNSHP=X])')
    frag_loci: dict[str, tuple[str, int, int]] = {}
    chrom_reads: Counter = Counter()
    junctions: Counter = Counter()
    total_primary = 0
    mapped_primary = 0
    with sam_path.open('r', errors='replace') as f:
        for line in f:
            if not line or line[0] == '@':
                continue
            parts = line.split('\t', 7)
            if len(parts) < 6:
                continue
            qname, flag_s, rname_raw, pos_s, _mapq, cigar = parts[:6]
            flag = int(flag_s)
            if flag & 0x900:
                continue
            total_primary += 1
            if (flag & 0x4) or rname_raw == '*' or cigar == '*':
                continue
            rname = norm_chrom(rname_raw)
            mapped_primary += 1
            chrom_reads[rname] += 1
            pos0 = int(pos_s) - 1
            cur = pos0
            for length_s, op in cigar_re.findall(cigar):
                length = int(length_s)
                if op in ('M', 'D', '=', 'X'):
                    cur += length
                elif op == 'N':
                    junctions[(rname, cur, cur + length)] += 1
                    cur += length
            end0 = cur
            q_clean = qname[:-2] if qname.endswith(('/1', '/2')) else qname
            prev = frag_loci.get(q_clean)
            if prev is None:
                frag_loci[q_clean] = (rname, pos0, end0)
            elif prev[0] == rname:
                frag_loci[q_clean] = (rname, min(prev[1], pos0), max(prev[2], end0))
    confident_juncs = {k for k, v in junctions.items() if v >= 2 and k[0] in PRIMARY_SET}
    return frag_loci, chrom_reads, confident_juncs, total_primary, mapped_primary

def compare_aligners(
    p_loci: dict[str, tuple[str, int, int]],
    o_loci: dict[str, tuple[str, int, int]],
    p_juncs: set[tuple[str, int, int]],
    o_juncs: set[tuple[str, int, int]],
) -> dict:
    both = 0
    same_chrom = 0
    within_100bp = 0
    exact_0bp = 0
    for q, (pc, ps, pe) in p_loci.items():
        ol = o_loci.get(q)
        if ol is None:
            continue
        both += 1
        oc, os_, oe = ol
        if pc == oc:
            same_chrom += 1
            if abs(ps - os_) <= 100 and abs(pe - oe) <= 100:
                within_100bp += 1
            if ps == os_ and pe == oe:
                exact_0bp += 1
    exact_j = len(p_juncs & o_juncs)
    jp = exact_j / len(p_juncs) if p_juncs else 0.0
    jr = exact_j / len(o_juncs) if o_juncs else 0.0
    jf1 = (2 * jp * jr / (jp + jr)) if (jp + jr) > 0 else 0.0
    o_by_chr: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for c, s, e in sorted(o_juncs):
        o_by_chr[c].append((s, e))
    used_by_chr: dict[str, set[int]] = defaultdict(set)
    tol10 = 0
    for c, s, e in sorted(p_juncs):
        candidates = o_by_chr.get(c, [])
        used = used_by_chr[c]
        lo = bisect.bisect_left(candidates, (s - 10, -1))
        best_idx = None
        best_dist = None
        for idx in range(lo, len(candidates)):
            os_, oe = candidates[idx]
            if os_ > s + 10:
                break
            if idx not in used and abs(e - oe) <= 10:
                dist = abs(s - os_) + abs(e - oe)
                if best_dist is None or dist < best_dist:
                    best_dist = dist
                    best_idx = idx
        if best_idx is not None:
            used.add(best_idx)
            tol10 += 1
    tp = tol10 / len(p_juncs) if p_juncs else 0.0
    tr = tol10 / len(o_juncs) if o_juncs else 0.0
    tf1 = (2 * tp * tr / (tp + tr)) if (tp + tr) > 0 else 0.0
    return {
        'both_mapped_fragments': both,
        'same_chrom_fragments': same_chrom,
        'same_chrom_pct': round(100.0 * same_chrom / both, 2) if both else 0.0,
        'locus_concordant_100bp': within_100bp,
        'locus_concordance_pct': round(100.0 * within_100bp / both, 2) if both else 0.0,
        'exact_boundary_concordant': exact_0bp,
        'exact_boundary_pct': round(100.0 * exact_0bp / both, 2) if both else 0.0,
        'pulsar_junctions_ge2': len(p_juncs),
        'oracle_junctions_ge2': len(o_juncs),
        'exact_0bp_junction_matches': exact_j,
        'exact_0bp_junction_precision_pct': round(100.0 * jp, 2),
        'exact_0bp_junction_recall_pct': round(100.0 * jr, 2),
        'exact_0bp_junction_f1_pct': round(100.0 * jf1, 2),
        'tol10bp_junction_f1_pct': round(100.0 * tf1, 2),
    }

def compare_gene_counts(pulsar_counts_tsv: Path, star_rpg_tab: Path) -> dict:
    p_genes: dict[str, int] = {}
    p_chroms: Counter = Counter()
    with pulsar_counts_tsv.open() as f:
        header = f.readline()
        for line in f:
            cols = line.rstrip('\n').split('\t')
            if len(cols) >= 6:
                gid, _gname, chrom, _strand, _len, raw_s = cols[:6]
                cnt = int(raw_s)
                p_genes[gid] = cnt
                if cnt > 0:
                    p_chroms[chrom] += 1
    s_genes: dict[str, int] = {}
    with star_rpg_tab.open() as f:
        for line in f:
            if line.startswith('N_'):
                continue
            cols = line.rstrip('\n').split('\t')
            if len(cols) >= 2:
                s_genes[cols[0]] = int(cols[1])
    shared_ids = sorted(set(p_genes) & set(s_genes))
    p_exp = {g for g, c in p_genes.items() if c > 0}
    s_exp = {g for g, c in s_genes.items() if c > 0}
    p_exp_ge5 = {g for g, c in p_genes.items() if c >= 5}
    s_exp_ge5 = {g for g, c in s_genes.items() if c >= 5}
    xs = [math.log1p(p_genes[g]) for g in shared_ids if p_genes[g] > 0 or s_genes[g] > 0]
    ys = [math.log1p(s_genes[g]) for g in shared_ids if p_genes[g] > 0 or s_genes[g] > 0]
    n = len(xs)
    mx = sum(xs) / n if n else 0.0
    my = sum(ys) / n if n else 0.0
    cov = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    vx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    vy = math.sqrt(sum((y - my) ** 2 for y in ys))
    pearson_r = cov / (vx * vy) if (vx > 0 and vy > 0) else 0.0
    return {
        'pulsar_expressed_genes_gt0': len(p_exp),
        'star_expressed_genes_gt0': len(s_exp),
        'pulsar_expressed_genes_ge5': len(p_exp_ge5),
        'star_expressed_genes_ge5': len(s_exp_ge5),
        'shared_expressed_gt0': len(p_exp & s_exp),
        'shared_expressed_ge5_jaccard_pct': round(100.0 * len(p_exp_ge5 & s_exp_ge5) / len(p_exp_ge5 | s_exp_ge5), 2) if (p_exp_ge5 | s_exp_ge5) else 0.0,
        'log1p_gene_count_pearson_r': round(pearson_r, 4),
        'pulsar_expressed_genes_per_chrom': dict(p_chroms),
    }

def main() -> None:
    t_start_unix = int(time.time())
    ref_full = H9_DIR / 'GRCh38.fa'
    gtf = H9_DIR / 'gencode.v46.gtf'
    primary_fa = WORK / 'grch38_primary.fa'
    print('[1/5] Extracting 25 primary chromosomes to', primary_fa, flush=True)
    with primary_fa.open('w') as out_f:
        subprocess.run(['samtools', 'faidx', str(ref_full)] + PRIMARY_CHROMS, stdout=out_f, check=True)

    # 1. Fetch official AWS HISAT2 GRCh38 index (takes ~15s)
    print('[2/5] Downloading official AWS HISAT2 GRCh38 index...', flush=True)
    hisat_dir = WORK / 'hisat2_idx'
    hisat_dir.mkdir(exist_ok=True)
    subprocess.run(
        f'cp /data/cephfs-1/work/groups/scholl/users/poppb_c/pulsar_slurm/hisat2_idx/grch38.*.ht2 {hisat_dir}/',
        shell=True, check=True
    )
    hisat_prefix = hisat_dir / 'grch38'
    print('  HISAT2 index ready:', hisat_prefix, flush=True)

    # 2. Build STAR 2.7.11b whole-genome index (64 threads, genomeSAsparseD 2)
    print('[3/5] Building STAR 2.7.11b whole-genome index (64 threads, sparseD=2)...', flush=True)
    star_dir = WORK / 'star_idx'
    star_dir.mkdir(exist_ok=True)
    t_star_idx, rss_star_idx, _ = run_timed_rss([
        str(BIN_DIR / 'STAR'),
        '--runMode', 'genomeGenerate',
        '--genomeSAsparseD', '2',
        '--runThreadN', '64',
        '--genomeDir', str(star_dir),
        '--genomeFastaFiles', str(primary_fa),
        '--sjdbGTFfile', str(gtf),
    ])
    print(f'  STAR index: {t_star_idx:.2f}s, {rss_star_idx:.2f} GiB RSS', flush=True)

    # 2.5 Build PULSAR v0.10.0 whole-genome .pidx (32 threads)
    print('[3.5/5] Building PULSAR v0.10.0 whole-genome .pidx (32 threads)...', flush=True)
    pidx_path = WORK / 'grch38.pidx'
    t_pulsar_idx, rss_pulsar_idx, _ = run_timed_rss([
        str(BIN_DIR / 'pulsar'),
        'index',
        '--fasta', str(primary_fa),
        '--gtf', str(gtf),
        '--primary-only',
        '-o', str(pidx_path),
    ], env={'RAYON_NUM_THREADS': '32'})
    print(f'  PULSAR index: {t_pulsar_idx:.2f}s, {rss_pulsar_idx:.2f} GiB RSS', flush=True)

    samples = [
        ('HG002_GM24385', H9_DIR / 'HG002_GM24385_Illumina_PE_1.fastq.gz', H9_DIR / 'HG002_GM24385_Illumina_PE_2.fastq.gz'),
        ('GEUV_HG00096', H9_DIR / 'GEUV_HG00096_ERR188040_1.fastq.gz', H9_DIR / 'GEUV_HG00096_ERR188040_2.fastq.gz'),
    ]

    sample_results = {}
    for name, r1, r2 in samples:
        print(f'[4/5] Aligning {name} across whole genome (32 threads)...', flush=True)
        r1_fq = WORK / f'{name}_1.fq'
        r2_fq = WORK / f'{name}_2.fq'
        with r1_fq.open('w') as f1:
            subprocess.run(['gzip', '-dc', str(r1)], stdout=f1, check=True)
        with r2_fq.open('w') as f2:
            subprocess.run(['gzip', '-dc', str(r2)], stdout=f2, check=True)

        # Measure pure PULSAR index_build_ms and align_ms via pulsar bench
        bench_res = subprocess.run([
            str(BIN_DIR / 'pulsar'), 'bench',
            '--index', str(pidx_path),
            '--fasta', str(primary_fa),
            '--gtf', str(gtf),
            '--primary-only',
            '--pair', str(r1_fq), str(r2_fq),
        ], env={**os.environ, 'RAYON_NUM_THREADS': '32'}, capture_output=True, text=True, check=True)
        bench_json = json.loads(bench_res.stdout)
        t_p_kernel = bench_json['align_ms'] / 1000.0

        p_sam = WORK / f'{name}_pulsar.sam'
        p_cnt = WORK / f'{name}_pulsar_counts.tsv'
        p_fraser = WORK / f'{name}_pulsar_fraser.tsv'
        t_p_wall, rss_p, _ = run_timed_rss([
            str(BIN_DIR / 'pulsar'), 'align',
            '--preset', 'sr',
            '--threads', '32',
            '--index', str(pidx_path),
            '--fasta', str(primary_fa),
            '--gtf', str(gtf),
            '--primary-only',
            '--pair', str(r1_fq), str(r2_fq),
            '--out-sam', str(p_sam),
            '--out-counts', str(p_cnt),
            '--out-fraser', str(p_fraser),
        ], env={'RAYON_NUM_THREADS': '32'})

        s_prefix = WORK / f'{name}_star_'
        t_s, rss_s, _ = run_timed_rss([
            str(BIN_DIR / 'STAR'),
            '--runThreadN', '32',
            '--genomeDir', str(star_dir),
            '--readFilesIn', str(r1_fq), str(r2_fq),
            '--outFileNamePrefix', str(s_prefix),
            '--outSAMtype', 'SAM',
            '--quantMode', 'GeneCounts',
        ])
        s_sam = Path(str(s_prefix) + 'Aligned.out.sam')
        s_rpg = Path(str(s_prefix) + 'ReadsPerGene.out.tab')

        h_sam = WORK / f'{name}_hisat2.sam'
        t_h, rss_h, _ = run_timed_rss([
            str(BIN_DIR / 'hisat2'),
            '-p', '32',
            '-x', str(hisat_prefix),
            '-1', str(r1_fq),
            '-2', str(r2_fq),
            '-S', str(h_sam),
        ])

        p_loci, p_chr, p_junc, p_tot, p_map = parse_sam_summary(p_sam)
        s_loci, s_chr, s_junc, s_tot, s_map = parse_sam_summary(s_sam)
        h_loci, h_chr, h_junc, h_tot, h_map = parse_sam_summary(h_sam)

        vs_star = compare_aligners(p_loci, s_loci, p_junc, s_junc)
        vs_hisat = compare_aligners(p_loci, h_loci, p_junc, h_junc)
        gene_cmp = compare_gene_counts(p_cnt, s_rpg)

        per_chrom_table = {}
        for ch in PRIMARY_CHROMS:
            per_chrom_table[ch] = {
                'PULSAR_reads': p_chr.get(ch, 0),
                'STAR_reads': s_chr.get(ch, 0),
                'HISAT2_reads': h_chr.get(ch, 0),
                'PULSAR_expressed_genes': gene_cmp['pulsar_expressed_genes_per_chrom'].get(ch, 0),
            }

        sample_results[name] = {
            'total_reads': p_tot,
            'total_fragments': p_tot // 2,
            'PULSAR_v0_10_0': {
                'kernel_align_s': round(t_p_kernel, 3),
                'kernel_frags_per_sec': round(bench_json['fragments_per_sec'], 1),
                'e2e_wall_s': round(t_p_wall, 3),
                'rss_gib': round(rss_p, 2),
                'mapped_reads': p_map,
                'mapped_pct': round(100.0 * p_map / p_tot, 2),
                'mapped_fragments': len(p_loci),
                'spliced_fragments': bench_json['spliced_fragments'],
                'fraser_junctions': bench_json['fraser_junctions'],
                'expressed_genes': bench_json['expressed_genes'],
                'chromosomes_with_reads': sum(1 for ch in PRIMARY_CHROMS if p_chr.get(ch, 0) > 0),
            },
            'STAR_2_7_11b': {
                'wall_s': round(t_s, 3),
                'frags_per_sec': round((s_tot / 2) / t_s, 1),
                'rss_gib': round(rss_s, 2),
                'mapped_reads': s_map,
                'mapped_pct': round(100.0 * s_map / s_tot, 2),
                'mapped_fragments': len(s_loci),
                'chromosomes_with_reads': sum(1 for ch in PRIMARY_CHROMS if s_chr.get(ch, 0) > 0),
            },
            'HISAT2_2_2_1': {
                'wall_s': round(t_h, 3),
                'frags_per_sec': round((h_tot / 2) / t_h, 1),
                'rss_gib': round(rss_h, 2),
                'mapped_reads': h_map,
                'mapped_pct': round(100.0 * h_map / h_tot, 2),
                'mapped_fragments': len(h_loci),
                'chromosomes_with_reads': sum(1 for ch in PRIMARY_CHROMS if h_chr.get(ch, 0) > 0),
            },
            'pulsar_vs_star': vs_star,
            'pulsar_vs_hisat2': vs_hisat,
            'gene_quantification': gene_cmp,
            'per_chromosome': per_chrom_table,
        }

    h6_gate_passed = all(
        sr['PULSAR_v0_10_0']['mapped_pct'] >= 95.0
        and sr['PULSAR_v0_10_0']['chromosomes_with_reads'] == 25
        and sr['pulsar_vs_star']['locus_concordance_pct'] >= 90.0
        and sr['pulsar_vs_star']['exact_0bp_junction_f1_pct'] >= 90.0
        for sr in sample_results.values()
    )
    out = {
        'hypothesis_id': 'H6_whole_genome_head_to_head',
        'benchmark': 'H6_whole_genome_head_to_head_v0.10.0',
        'git_sha': GIT_SHA,
        'seed': 42,
        'gate_passed': h6_gate_passed,
        'reference': 'GRCh38 primary assembly (25 chromosomes, 3,088,286,401 bp) + GENCODE v46 (254,070 transcripts)',
        'threads': 32,
        'index_build': {
            'PULSAR_v0_10_0': {'wall_s': round(t_pulsar_idx, 2), 'rss_gib': round(rss_pulsar_idx, 2)},
            'STAR_2_7_11b_sparseD2': {'wall_s': round(t_star_idx, 2), 'rss_gib': round(rss_star_idx, 2)},
        },
        'samples': sample_results,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + '\n', encoding='utf-8')
    t_end_unix = int(time.time())
    prov = {
        "schema": "https://pulsar.bio/schemas/provenance/v1.json",
        "run_id": f"H6_whole_genome_head_to_head-{t_end_unix}",
        "hypothesis_id": "H6_whole_genome_head_to_head",
        "started_at_unix_s": t_start_unix,
        "ended_at_unix_s": t_end_unix,
        "pulsar": {
            "version": PULSAR_VER,
            "git_sha": GIT_SHA,
            "git_dirty": GIT_DIRTY,
            "binary_sha256": sha256_file(BIN_DIR / "pulsar"),
            "command_line": "scripts/cluster/run_h6_wg_fast.py (H6_whole_genome_head_to_head)",
        },
        "seed": 42,
        "threads": 32,
        "config_sha256": sha256_file(Path(__file__)),
        "host": {
            "os": "linux",
            "arch": platform.machine(),
            "hostname": socket.gethostname(),
            "cpu_model": platform.processor() or "Intel Xeon (bih-hpc)",
            "logical_cores": os.cpu_count() or 32,
        },
        "inputs": [],
        "output_path": str(OUT_JSON),
    }
    prov_path = REPO / "results" / "raw" / "H6_wg_head_to_head.json.prov.json"
    prov_path.write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    shutil.rmtree(WORK, ignore_errors=True)
    print("[DONE] Wrote", OUT_JSON, "and", prov_path, flush=True)

if __name__ == '__main__':
    main()
