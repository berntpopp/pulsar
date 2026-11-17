"""#363 gate-3 ceiling: split the B7 SR private splicing events into "detectable from the data" or not, using only
the observed per-sample `--out-fraser` counts (no method's scores), then re-score the gate-3 event metrics
(b7lib.outlier_metrics, same truth / exclusions as score.py score_splicing) on each detectable subset.

An event (sample, gene) is detectable at (dj, n) if one of its affected junctions in that sample has
`total_denom >= n` and `|jaccard - cohort median jaccard| >= dj`. A junction is affected if it is on the event's
chrom, its intron [donor, acceptor) overlaps the event interval widened by 1 bp, and the transcript GTF maps it
to the event gene. A sample without a row for the junction counts as jaccard 0 and denominator 0. "bb-ae
filter" approximates the splice-screen junction filter from the same tables: max n_split >= 20 and 25 % quantile
(type 7) of total_denom >= 10.
Usage: ceiling.py <b7 score dir> <sim dir> <fraser tables dir: <s>/<s>.fraser.tsv> <out.json>
                  <method>=<splice-screen --all tsv[.gz] | fraser:results_gene_all.tsv>..."""
import functools
import json
import math
import statistics
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, sys.argv[1])
import b7lib as L  # noqa: E402

SPLICE_KINDS = {"exon_skip", "alt_ss", "pseudoexon", "poison_exon", "intron_retention"}
GRID_DJ, GRID_N, HEADLINE = (0.05, 0.1, 0.2), (5, 10, 20), (0.1, 10)


def q25(xs):
    x = sorted(xs)
    h = (len(x) - 1) * 0.25
    lo = math.floor(h)
    return x[lo] + (h - lo) * (x[min(lo + 1, len(x) - 1)] - x[lo])


assert q25([40, 0, 20, 10, 30]) == 10 and q25([0, 10]) == 2.5 and q25([7]) == 7


def load_junctions(fr_dir, samples, regions):
    """{junction: {sample: (k, n, jaccard)}} for junctions overlapping an event interval (by chrom)."""
    jx = defaultdict(dict)
    for s in samples:
        with L.opener(Path(fr_dir) / s / f"{s}.fraser.tsv") as fh:
            head = {c: i for i, c in enumerate(next(fh).rstrip("\n").split("\t"))}
            ic, idn, iac = head["chrom"], head["donor_0b"], head["acceptor_0b"]
            ik, inn, ij = head["n_split"], head["total_denom"], head["jaccard"]
            for line in fh:
                f = line.rstrip("\n").split("\t")
                iv = regions.get(f[ic])
                if not iv:
                    continue
                d, a = int(f[idn]), int(f[iac])
                if any(d < hi and a > lo for lo, hi in iv):
                    jx[(f[ic], d, a)][s] = (int(f[ik]), int(f[inn]), float(f[ij]))
    return jx


def affected(events, jx, tgtf):
    """{(sample, gene): [junction]} from the truth event intervals."""
    out = defaultdict(list)
    for e in events:
        key, lo, hi = (e["sample_id"], L.gid(e["gene_id"])), int(e["start_0b"]) - 1, int(e["end_0b"]) + 1
        for j in jx:
            if j[0] == e["chrom"] and j[1] < hi and j[2] > lo and key[1] in {L.gid(g) for g in tgtf.genes_at(*j)}:
                out[key].append(j)
    return out


def detectability(keys, aff, jx, samples):
    """{key: (max |dJ| over affected junctions with their n, testable by the bb-ae filter)}."""
    med, testable = {}, {}
    for j, per in jx.items():
        jac = [per.get(s, (0, 0, 0.0))[2] for s in samples]
        n = [per.get(s, (0, 0, 0.0))[1] for s in samples]
        med[j] = statistics.median(jac)
        testable[j] = max(k for k, _, _ in per.values()) >= 20 and q25(n) >= 10
    out = {}
    for key in keys:
        obs = [(abs(jx[j][key[0]][2] - med[j]), jx[j][key[0]][1]) for j in aff.get(key, []) if key[0] in jx[j]]
        out[key] = (obs, any(testable[j] for j in aff.get(key, [])))
    return out


def kept(det, dj, n):
    return {k for k, (obs, _) in det.items() if any(d >= dj and m >= n for d, m in obs)}


def read_method(spec, tgtf):
    name, path = spec.split("=", 1)
    if path.startswith("fraser:"):
        return name, L.gene_level(L.read_fraser(path[len("fraser:"):]), tgtf)
    return name, L.gene_level(read_splice_screen(path), tgtf)


def read_splice_screen(path):
    """Streaming splice-screen reader (same parsing as score_stream.py)."""
    with L.opener(path) as fh:
        head = {c: i for i, c in enumerate(next(fh).rstrip("\n").split("\t"))}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            yield (f[head["sample"]], f[head["chrom"]], int(f[head["donor_0b"]]), int(f[head["acceptor_0b"]]),
                   L.fnum(f[head["p_value"]], 1.0), L.fnum(f[head["padj_fdr"]], None))


def main(score_dir, sim, fr_dir, out_json, *methods):
    sim = Path(sim)
    samples = [r["sample_id"] for r in L.read_tsv(sim / "cohort/samples.tsv")]
    tgtf = L.Gtf(sim / "cohort/transcripts.gtf")
    tgtf.genes_at = functools.lru_cache(maxsize=None)(tgtf.genes_at)  # pure; memoised as in score_stream.py
    events = L.read_tsv(sim / "cohort/truth_sample_events.tsv")
    assoc = {(e["sample_id"], L.gid(e["gene_id"])) for e in events}
    ev = [e for e in events if e["kind"] in SPLICE_KINDS]
    t_ev = {(e["sample_id"], L.gid(e["gene_id"])) for e in ev}
    so = sim / "cohort/truth_splicing_outliers.tsv"
    t_co = {(r["sample_id"], L.gid(r["gene_id"])) for r in L.read_tsv(so)} if so.exists() else set()
    regions = defaultdict(list)
    for e in ev:
        regions[e["chrom"]].append((int(e["start_0b"]) - 1, int(e["end_0b"]) + 1))
    jx = load_junctions(fr_dir, samples, regions)
    det = detectability(t_ev, affected(ev, jx, tgtf), jx, samples)
    subsets = {"all": t_ev, "bbae_filter_testable": {k for k, (_, t) in det.items() if t}}
    subsets.update({f"dj{dj}_n{n}": kept(det, dj, n) for dj in GRID_DJ for n in GRID_N})
    res = {"n_events": len(t_ev), "headline": "dj%s_n%s" % HEADLINE,
           "no_affected_junction": sum(1 for obs, _ in det.values() if not obs),
           "subsets": {k: {"n": len(v)} for k, v in subsets.items()}}
    base_excl = (assoc | t_co) - t_ev
    for spec in methods:
        name, (pv, q) = read_method(spec, tgtf)
        print(f"scored {name}", file=sys.stderr)
        for sub, truth in subsets.items():
            m = L.outlier_metrics(pv, q, truth, exclude=base_excl | (t_ev - truth))
            res["subsets"][sub][name] = {k: m[k] for k in ("auprc", "recall_at_fdr", "tp", "n_untested_truth")}
    Path(out_json).write_text(json.dumps(res, indent=1, sort_keys=True))
    print(json.dumps(res, sort_keys=True))


if __name__ == "__main__":
    main(*sys.argv[1:])
