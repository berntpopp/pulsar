"""Deterministic inputs of the Tier-0 golden gate that are built on the fly (`scripts/golden_gate.py`).

`reads()` simulates reads from fixtures/golden/{reference.fa,transcripts.gtf} with everything the committed
pulsar-sim reads lack: heterozygous SNPs on two haplotypes, an unannotated exon skip, intron retention and
read-through past gene ends. `fusion()` builds a small genome of its own (the fixture genome is too
repetitive for a long read to clip at a fusion) with one interchromosomal fusion. `inverted_copy()` builds a
gene with an exact copy on the other strand. `cohort()` writes
per-sample tables with planted splicing and expression outliers. Own generator (not `random`): the bytes must not depend on the
Python version.
"""

from __future__ import annotations

from pathlib import Path

N_SAMPLES, N_JUNCTIONS, N_GENES = 100, 240, 260
RANK_SAMPLES = 25  # `splice-screen` ranks instead of calling below N = 100
SPLICE_OUTLIERS = {(0, 0), (1, 17), (42, 200)}  # (sample, junction)
EXPR_OUTLIERS = {(0, 0): 12, (1, 1): 1800, (42, 200): 9}  # (sample, gene) -> count
FUSION_BP = (2200, 2800)  # donor and acceptor, 0-based
PS_BY_CHROM = {"chr1": 400, "chr2": 500}
COMP = str.maketrans("ACGTN", "TGCAN")
ALT = {"A": "G", "G": "A", "C": "T", "T": "C"}


class Rng:
    """64-bit LCG (Knuth's MMIX constants); the high bits are used."""

    def __init__(self, seed: int) -> None:
        self.state = seed

    def below(self, n: int) -> int:
        self.state = (self.state * 6364136223846793005 + 1442695040888963407) % 2**64
        return (self.state >> 33) % n


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            seqs[line[1:].split()[0]] = cur = []
        else:
            cur.append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def read_transcripts(path: Path) -> dict[str, tuple[str, str, list[tuple[int, int]]]]:
    """transcript id -> (chrom, strand, ascending 0-based half-open exons)."""
    out: dict[str, tuple[str, str, list[tuple[int, int]]]] = {}
    for line in path.read_text().splitlines():
        cols = line.split("\t")
        if line.startswith("#") or len(cols) < 9 or cols[2] != "exon":
            continue
        tid = cols[8].split('transcript_id "')[1].split('"')[0]
        out.setdefault(tid, (cols[0], cols[6], []))[2].append((int(cols[3]) - 1, int(cols[4])))
    return {t: (c, s, sorted(ex)) for t, (c, s, ex) in out.items()}


class Simulator:
    def __init__(self, golden: Path) -> None:
        self.ref = read_fasta(golden / "reference.fa")
        self.tx = {t: v for t, v in read_transcripts(golden / "transcripts.gtf").items() if t.endswith(".1")}
        self.rng = Rng(42)
        # A het SNP every 90 exonic bases, >= 12 bp from exon ends; every 4th on the other haplotype,
        # every 7th unphased, every 9th homozygous.
        self.snps: list[tuple[str, int, str]] = []
        for chrom, _, exons in self.tx.values():
            for start, end in exons:
                self.snps += [(chrom, p, self.genotype(len(self.snps) + i))
                              for i, p in enumerate(range(start + 12, end - 12, 90))]  # fmt: skip
        self.snps.sort()
        self.hap = {h: {c: list(s) for c, s in self.ref.items()} for h in (0, 1)}
        for chrom, pos, gt in self.snps:
            for h in (0, 1):
                if gt[2 * h] == "1":
                    self.hap[h][chrom][pos] = ALT[self.ref[chrom][pos]]

    @staticmethod
    def genotype(i: int) -> str:
        if i % 9 == 8:
            return "1|1"
        if i % 7 == 6:
            return "0/1"
        return "0|1" if i % 4 == 3 else "1|0"

    def spliced(self, chrom: str, strand: str, exons: list[tuple[int, int]], hap: int) -> str:
        """RNA-sense sequence of the exons on one haplotype."""
        seq = "".join("".join(self.hap[hap][chrom][s:e]) for s, e in exons)
        return revcomp(seq) if strand == "-" else seq

    def molecules(self) -> list[tuple[str, int, str]]:
        """(kind, weight, sequence); haplotype 1 is expressed at 1/3 of haplotype 0."""
        out = []
        for hap, weight in ((0, 3), (1, 1)):
            for tid, (chrom, strand, exons) in self.tx.items():
                out.append(("mrna", 16 * weight, self.spliced(chrom, strand, exons, hap)))
                out.append(("premrna", weight, self.spliced(chrom, strand, [(exons[0][0], exons[-1][1])], hap)))
                last = (exons[-1][1], exons[-1][1] + 1200) if strand == "+" else (max(0, exons[0][0] - 1200), exons[0][0])
                out.append(("readthrough", weight, self.spliced(chrom, strand, [last], hap)))
                if tid in ("GENE3.1", "GENE6.1"):
                    out.append(("novelskip", 5 * weight, self.spliced(chrom, strand, [exons[0], exons[3]], hap)))
        return out


def sequenced(rng: Rng, seq: str, err_per_10k: int) -> str:
    """`seq` with substitution errors."""
    out = []
    for b in seq:
        if rng.below(10_000) < err_per_10k:
            b = "ACGT"["ACGT".index(b) ^ (1 + rng.below(3))]
        out.append(b)
    return "".join(out)


def pair(rng: Rng, name: str, seq: str) -> tuple[str, str]:
    """One 2x100 read pair from a random fragment of `seq`; 7 of 8 in the same orientation."""
    size = min(len(seq), 180 + rng.below(160))
    start = rng.below(len(seq) - size + 1)
    frag = seq[start : start + size]
    ends = [sequenced(rng, frag[:100], 30), sequenced(rng, revcomp(frag)[:100], 30)]
    if rng.below(8) == 0:
        ends.reverse()
    return fastq(name, ends[0], rng), fastq(name, ends[1], rng)


def long_read(rng: Rng, name: str, seq: str) -> str:
    read = sequenced(rng, seq, 60)
    return fastq(name, revcomp(read) if rng.below(2) else read, rng)


def fastq(name: str, seq: str, rng: Rng) -> str:
    qual = "".join("IIIIIIIF"[rng.below(8)] for _ in seq)
    return f"@{name}\n{seq}\n+\n{qual}\n"


def write_vcf(sim: Simulator, path: Path) -> None:
    """Two samples: `GOLD` carries the simulated genotypes, `REF` is homozygous reference."""
    rows = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tREF\tGOLD"]  # fmt: skip
    for chrom, pos, gt in sim.snps:
        ref = sim.ref[chrom][pos]
        ps = PS_BY_CHROM[chrom] if "|" in gt else "."
        rows.append(f"{chrom}\t{pos + 1}\t.\t{ref}\t{ALT[ref]}\t60\tPASS\t.\tGT:PS\t0/0:.\t{gt}:{ps}")
    path.write_text("\n".join(rows) + "\n")


def write_reads(out: Path, prefix: str, pairs: list[tuple[str, str]], long_reads: list[str]) -> None:
    (out / f"{prefix}_R1.fq").write_text("".join(r1 for r1, _ in pairs))
    (out / f"{prefix}_R2.fq").write_text("".join(r2 for _, r2 in pairs))
    (out / f"{prefix}_long.fq").write_text("".join(long_reads))


def reads(golden: Path, out: Path) -> None:
    """Write sim_{R1,R2,long}.fq and sim.vcf."""
    sim = Simulator(golden)
    write_vcf(sim, out / "sim.vcf")
    pairs: list[tuple[str, str]] = []
    long_reads: list[str] = []
    for kind, weight, seq in sim.molecules():
        pairs += [pair(sim.rng, f"{kind}:{len(pairs) + i}", seq) for i in range(4 * weight)]
        if kind in ("mrna", "novelskip"):
            n = len(long_reads)
            long_reads += [long_read(sim.rng, f"{kind}:{n + i}", seq) for i in range(weight)]
    write_reads(out, "sim", pairs, long_reads)


def fusion(out: Path) -> None:
    """Write fus.fa, fus.gtf and fus_{R1,R2,long}.fq: exons 1-2 of gene FA (chrF1) joined to 3-4 of FB (chrF2)."""
    rng = Rng(11)
    exons = [(1000 + 900 * i, 1300 + 900 * i) for i in range(4)]
    assert (exons[1][1], exons[2][0]) == FUSION_BP
    fasta, gtf, genes = [], [], []
    for gene, chrom in (("FA", "chrF1"), ("FB", "chrF2")):
        seq = [("ACGT"[rng.below(4)]) for _ in range(6000)]
        for (_, end), (start, _) in zip(exons, exons[1:]):
            seq[end : end + 6], seq[start - 6 : start] = "GTAAGT", "TTGCAG"
        fasta.append(f">{chrom}\n{''.join(seq)}\n")
        gtf += [f'{chrom}\tsim\texon\t{s + 1}\t{e}\t.\t+\t.\tgene_id "{gene}"; transcript_id "{gene}.1";\n' for s, e in exons]
        genes.append(["".join(seq[s:e]) for s, e in exons])
    (out / "fus.fa").write_text("".join(fasta))
    (out / "fus.gtf").write_text("".join(gtf))
    fused = "".join(genes[0][:2] + genes[1][2:])
    pairs, long_reads = [], []
    for kind, seq, n in (("FA", "".join(genes[0]), 40), ("FB", "".join(genes[1]), 40), ("fusion", fused, 40)):
        pairs += [pair(rng, f"{kind}:{i}", seq) for i in range(n)]
        long_reads += [long_read(rng, f"{kind}:{i}", seq) for i in range(n // 4)]
    write_reads(out, "fus", pairs, long_reads)


def inverted_copy(out: Path) -> None:
    """Write inv.fa, inv.gtf and inv.fq: a gene on chrI1 and its exact reverse complement on chrI2.

    The junctions of the 30 bp exon are annotated in different isoforms, so a read over both is exact only after
    the far rescue of an inexact transcript candidate, on each strand. All 75 bp reads of both strands, no errors.
    """
    rng = Rng(13)
    exons = [(300, 390), (480, 510), (600, 850)]
    bases = ["ACGT"[rng.below(4)] for _ in range(1150)]
    for (_, end), (start, _) in zip(exons, exons[1:]):
        bases[end : end + 6], bases[start - 6 : start] = "GTAAGT", "TTGCAG"
    seq = "".join(bases)
    (out / "inv.fa").write_text(f">chrI1\n{seq}\n>chrI2\n{revcomp(seq)}\n")
    copy = [(len(seq) - e, len(seq) - s) for s, e in exons]
    (out / "inv.gtf").write_text("".join(
        f'{chrom}\tsim\texon\t{s + 1}\t{e}\t.\t{strand}\t.\tgene_id "{gene}"; transcript_id "{gene}.{i}";\n'
        for gene, chrom, strand, ex in (("IA", "chrI1", "+", exons), ("IB", "chrI2", "-", copy))
        for i in (1, 2) for s, e in ex[i - 1 : i + 1]))  # fmt: skip
    mrna = "".join(seq[s:e] for s, e in exons)
    tiles = [(p, mrna[p : p + 75]) for p in range(len(mrna) - 74)]
    (out / "inv.fq").write_text("".join(
        f"@{d}:{p}\n{r}\n+\n{'I' * 75}\n" for p, t in tiles for d, r in (("fwd", t), ("rev", revcomp(t)))))  # fmt: skip


def cohort(out: Path) -> None:
    """Write S<nnn>.fraser.tsv and S<nnn>.genes.tsv for `N_SAMPLES` samples.

    Two balanced batch effects (even samples, first half of the cohort) each shift a third of the features:
    they are what the two latent factors of the nulls should fit, not the planted outliers.
    """
    out.mkdir(parents=True)
    rng = Rng(7)
    for s in range(N_SAMPLES):
        batches = (s % 2 == 0, s < N_SAMPLES // 2, False)
        rows = ["chrom\tdonor_0b\tacceptor_0b\tstrand\tn_split\tu_donor\tu_acceptor\tjaccard"]
        for j in range(N_JUNCTIONS):
            split, u_d, u_a = 40 + 30 * batches[j % 3] + rng.below(25), 8 + rng.below(8), 8 + rng.below(8)
            if (s, j) in SPLICE_OUTLIERS:
                split, u_d, u_a = 3, 45, 45
            chrom, donor = f"chr{1 + j % 3}", 1000 + j * 500
            jaccard = split / (split + u_d + u_a)
            rows.append(f"{chrom}\t{donor}\t{donor + 200}\t+\t{split}\t{u_d}\t{u_a}\t{jaccard:.6f}")
        (out / f"S{s:03d}.fraser.tsv").write_text("\n".join(rows) + "\n")
        rows = ["gene_id\tgene_name\tchrom\tstrand\traw_fragments\ttpm\tase_padj_fdr"]
        for g in range(N_GENES):
            raw = EXPR_OUTLIERS.get((s, g), 150 + 3 * (g % 50) + 120 * batches[g % 3] + rng.below(60))
            rows.append(f"G{g:03d}\tGENE{g:03d}\tchr1\t+\t{raw}\t{raw * 2.5:.2f}\t1.0")
        (out / f"S{s:03d}.genes.tsv").write_text("\n".join(rows) + "\n")


def planted_calls() -> tuple[set[tuple[str, ...]], set[tuple[str, ...]]]:
    """Expected `(sample, chrom, donor_0b)` and `(sample, gene_id)` of the planted outliers."""
    splice = {(f"S{s:03d}", f"chr{1 + j % 3}", str(1000 + j * 500)) for s, j in SPLICE_OUTLIERS}
    return splice, {(f"S{s:03d}", f"G{g:03d}") for s, g in EXPR_OUTLIERS}


