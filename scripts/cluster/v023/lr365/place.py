"""#365 step 2: where do the supporting reads of "both flanks seeded, not called" missed junctions go?
  place.py pick <plat> <mdir> <outdir> [max=20000] -> <outdir>/<plat>.fq, <plat>.truth.tsv (sorted read id, even stride)
  place.py classify <plat> <outdir> <sam>          -> markdown table on stdout, <outdir>/<plat>.class.tsv
"""
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path

B = Path("/data/cephfs-1/scratch/groups/scholl/users/poppb_c/b7")
# GENCODE v46 (the sim annotation source): transcript biotypes per gene.
GENCODE = Path("/data/cephfs-1/home/users/poppb_c/work/PULSAR/data/raw/h9_large/gencode.v46.gtf.gz")
sys.path.insert(0, str(B / "scripts/score"))
import b7lib as L  # noqa: E402

WRONG_BP = 30  # an aligned intron with both ends within this many bp of the truth = wrong boundary


def pick(plat, mdir, out, mx="20000"):
    mdir, out = Path(mdir), Path(out)
    absent = {}
    for l in open(mdir / f"{plat}.missed.tsv").read().splitlines()[1:]:
        f = l.split("\t")
        absent[(f[0], f[1], int(f[2]), int(f[3]))] = f[4]
    best, rows = defaultdict(lambda: -1), []
    for l in open(mdir / f"{plat}.diag.tsv"):
        f = l.rstrip("\n").split("\t")
        k = (f[0].split(":")[0], f[1], int(f[2]), int(f[3]))
        if k not in absent:
            continue
        d = f[4] == "1"
        both = (int(f[7]) + d * int(f[9]) > 0) and (int(f[8]) + d * int(f[10]) > 0)
        loc = int(f[5]) + d * int(f[6])
        best[k] = max(best[k], 0 if loc == 0 else (2 if both else 1))
        if both:
            rows.append((f[0], k))
    keep = {}
    for q, k in sorted(rows):
        if best[k] == 2 and q not in keep:
            keep[q] = k
    qs = sorted(keep)
    step = max(1, -(-len(qs) // int(mx)))
    qs = qs[::step]
    reads = {}
    for l in open(mdir / f"{plat}.reads.tsv"):
        f = l.rstrip("\n").split("\t")
        reads[f[0]] = f
    with open(out / f"{plat}.fq", "w") as fq, open(out / f"{plat}.truth.tsv", "w") as tt:
        for q in qs:
            r, k = reads[q], keep[q]
            fq.write(f"@{q}\n{r[1]}\n+\n{'I' * len(r[1])}\n")
            tt.write("\t".join([q, *map(str, k[1:]), absent[k], r[3], r[4]]) + "\n")
    print(f"{plat}: {len(keep)} reads in class, kept {len(qs)} (stride {step})")


def genes(plat):
    bio = defaultdict(set)
    with gzip.open(GENCODE, "rt") as fh:
        for l in fh:
            f = l.split("\t", 9)
            if len(f) > 8 and f[2] == "transcript":
                g = L.gid(f[8].split('gene_id "')[1].split('"')[0])
                bio[g].add(f[8].split('transcript_type "')[1].split('"')[0])
    co = B / f"sim/{plat}/sim/cohort"
    ann = {L.gid(l.split('gene_id "')[1].split('"')[0]) for l in open(co / "aligner.gtf") if "\texon\t" in l}
    by = defaultdict(list)
    for l in open(co / "transcripts.gtf"):
        f = l.split("\t")
        if len(f) > 8 and f[2] == "exon":
            a, b = int(f[3]) - 1, int(f[4])
            for k in range(a >> 16, (b >> 16) + 1):  # 64 kb bins
                by[(f[0], k)].append((a, b, L.gid(f[8].split('gene_id "')[1].split('"')[0])))
    return by, bio, ann


def kind(by, bio, ann, c, blocks):
    """Biotype class of the gene whose exons overlap the aligned blocks most."""
    ov = Counter()
    for a, b in blocks:
        hit = {x for k in range(a >> 16, (b >> 16) + 1) for x in by.get((c, k), [])}
        for s, e, g in hit:
            if s < b and a < e:
                ov[g] += min(b, e) - max(a, s)
    if not ov:
        return "intergenic"
    g = max(ov.items(), key=lambda x: (x[1], x[0]))[0]
    if any("processed_pseudogene" in t for t in bio[g]):
        return "processed pseudogene"
    return "other annotated gene" if g in ann else "unannotated gene"


def aligned_blocks(pos, cig):
    out, p, s = [], pos, pos
    for n, op in L.CIGAR.findall(cig):
        if op == "N":
            out.append((s, p))
            p += int(n)
            s = p
        elif op in "MD=X":
            p += int(n)
    return out + [(s, p)]


def blocks_end(pos, cig):
    p = pos
    for n, op in L.CIGAR.findall(cig):
        if op in "MDN=X":
            p += int(n)
    return p


def at_locus(c_pos, cig, a, b):
    ints = L.cigar_introns(c_pos, cig)
    if (a, b) in ints:
        return "junction called (subset run)", None
    near = [max(abs(x - a), abs(y - b)) for x, y in ints]
    if near and min(near) <= WRONG_BP:
        return "wrong boundary", min(near)
    end = blocks_end(c_pos, cig)
    if c_pos >= a or end <= b:
        return "flank not aligned (clipped / truncated)", None
    if any(x < b and a < y for x, y in ints):
        return "exon skipped / other intron", None
    return "unspliced through intron", None


def classify(plat, out, sam, tset="truth"):
    out = Path(out)
    truth = {}
    for l in open(out / f"{plat}.{tset}.tsv"):
        f = l.rstrip("\n").split("\t")
        truth[f[0]] = (f[1], int(f[2]), int(f[3]), f[4], int(f[5]), f[6])
    by, bio, ann = genes(plat)
    tab, ndist, rows = Counter(), Counter(), []
    with open(sam) as fh:
        for l in fh:
            if l[0] == "@":
                continue
            f = l.split("\t", 6)
            if int(f[1]) & 0x900 or f[0] not in truth:
                continue
            c, a, b, ab, truth_pos, tcig = truth[f[0]]
            gcls = "gene absent" if ab == "1" else "gene in aligner.gtf"
            if int(f[1]) & 4:
                cls, sub = "(c) unmapped", "-"
            else:
                pos, cig = int(f[3]) - 1, f[5]
                end, truth_end = blocks_end(pos, cig), blocks_end(truth_pos, tcig)
                if f[2] != c or not (pos < truth_end and truth_pos < end):
                    cls, sub = "(a) other locus", kind(by, bio, ann, f[2], aligned_blocks(pos, cig))
                else:
                    sub, n = at_locus(pos, cig, a, b)
                    cls = "(b) true locus"
                    if n is not None:
                        ndist[(gcls, "1" if n <= 1 else "2-3" if n <= 3 else "4-10" if n <= 10 else "11-30")] += 1
            tab[(gcls, cls, sub)] += 1
            rows.append((f[0], gcls, cls, sub))
    with open(Path(sam).with_suffix(".class.tsv"), "w") as fh:
        fh.writelines("\t".join(r) + "\n" for r in sorted(rows))
    tot = Counter(g for g, _, _ in tab.elements())
    print(f"\n### {plat}\n\n| gene | class | kind | reads | % of gene class |\n|---|---|---|---|---|")
    for k, v in sorted(tab.items(), key=lambda x: (x[0][0], x[0][1], -x[1])):
        print(f"| {k[0]} | {k[1]} | {k[2]} | {v} | {100 * v / tot[k[0]]:.1f} |")
    print(f"\nwrong-boundary offset N (max of donor/acceptor shift, bp): {dict(sorted(ndist.items()))}")


if __name__ == "__main__":
    {"pick": pick, "classify": classify}[sys.argv[1]](*sys.argv[2:])
