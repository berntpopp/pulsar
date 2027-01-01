"""Selftest of the golden gate (`scripts/golden_gate.sh --selftest`): a stub `pulsar` that writes small valid
outputs must pass, and every kind of broken binary, output or manifest must fail. No build, a few seconds."""

from __future__ import annotations

import gzip
import os
import sys
import tempfile
import zlib
from pathlib import Path

import golden_data
import golden_gate as gg

FAULT = "GOLDEN_STUB_FAULT"  # "" or "<kind>:<part of the output name>"; kinds are the branches of `stub`


def bgzf(data: bytes) -> bytes:
    return gzip.compress(data, mtime=0) + gg.BGZF_EOF


def bam(records: int) -> bytes:
    text = b"@HD\tVN:1.6\n@PG\tID:pulsar\n"
    return b"BAM\1" + len(text).to_bytes(4, "little") + text + bytes(4) + (b"\4\0\0\0" + b"rec!") * records


def pcrm(slices: bytes) -> bytes:
    c = zlib.compressobj(wbits=-15)
    head = c.compress(b"@HD\tVN:1.6\n") + c.flush()
    return gg.PCRM_MAGIC + len(head).to_bytes(4, "little") + head + b"crc." + slices + bytes(4) + b"crc."


def calls(name: str) -> bytes:
    splice, expression = golden_data.planted_calls()
    rows = {"splice_screen": ["sample\tchrom\tdonor_0b", *("\t".join(r) for r in sorted(splice))],
            "outrider": ["sample\tgene_id", *("\t".join(r) for r in sorted(expression))]}  # fmt: skip
    return "\n".join(rows.get(name, ["a\tb", "1\t2"])).encode() + b"\n"


def valid(path: Path) -> bytes:
    """A small valid output for the format that `path` names."""
    fusion = "chrom_a\tbp_a_0b\tchrom_b\tbp_b_0b\nchrF1\t{}\tchrF2\t{}\n".format(*golden_data.FUSION_BP)
    by_suffix = {
        ".sam": b"@HD\tVN:1.6\n@PG\tCL:" + str(path).encode() + b"\nr1\nr2\n",
        ".vcf": b"##source=x\n#CHROM\nchr1\t5\n", ".phased-vcf": b"#CHROM\nchr1\t5\n",
        ".bam": bgzf(bam(2)), ".pcrm": pcrm(b"\2\0\0\0slice"), ".pidx": b"index",
        ".qc": b'{"total_reads": 4}\n', ".fusions": fusion.encode(),
    }  # fmt: skip
    name = path.name.split(".")[0].rsplit("_", 1)[0]
    return by_suffix.get(path.suffix, calls(name) if path.name.endswith("T.tsv") else b"a\tb\n1\t2\n")


def stub(argv: list[str]) -> int:
    """Stand-in for `pulsar`."""
    kind, _, target = os.environ.get(FAULT, "").partition(":")
    threads = os.environ.get("RAYON_NUM_THREADS") or argv[argv.index("--threads") + 1]
    outs = [Path(v) for f, v in zip(argv, argv[1:], strict=False) if f == "-o" or f.startswith("--out-")]
    if argv[0] == "splice-screen":
        outs.append(Path(f"{outs[0]}.samples.tsv"))
    for path in outs:
        data = valid(path)
        if kind and target in path.name:
            if kind == "exit":
                print("stub failure", file=sys.stderr)
                return 3
            if kind == "missing":
                continue
            header = data.splitlines(keepends=True)[0]
            data = {"empty": b"", "header": header, "cut": data[:-3], "threads": data + b"x" * int(threads),
                    "extra": data + (b"S099\tchr1\t7\n" if argv[0] == "splice-screen" else b"S099\tG9\n")}[kind]  # fmt: skip
        path.write_bytes(data)
    return 0


def readers_reject() -> list[str]:
    """Outputs that must count as empty or malformed, straight through the readers."""
    bad = []
    empty = {"sam": b"@HD\tVN:1.6\n@PG\tID:x\n", "vcf": b"##fileformat=VCFv4.2\n#CHROM\tPOS\n", "tsv": b"a\tb\n",
             "bedgraph": b"", "qc": b'{"total_reads": 0}', "pidx": b"", "bam": bgzf(bam(0))}  # fmt: skip
    bad += [f"{k}: header only counts {gg.READERS[k](raw)[0]} records" for k, raw in empty.items() if gg.READERS[k](raw)[0]]
    broken = {"bam": [b"", bgzf(bam(1))[:-1], bgzf(bam(1)[:-2]), bgzf(b"SAM\1")],
              "pcrm": [b"", pcrm(b""), pcrm(b"\1\0\0\0x")[:-1]], "qc": [b"", b"{}", b'{"total_reads": NaN}']}  # fmt: skip
    for kind, raws in broken.items():
        for raw in raws:
            try:
                got = gg.READERS[kind](raw)
            except (EOFError, ValueError, KeyError, zlib.error):
                continue
            bad.append(f"{kind}: malformed input read as {got}")
    sam = [b"@HD\n@PG\tCL:" + x + b"\nr1\n" for x in (b"a", b"b")]
    if gg.read_sam(sam[0]) != gg.read_sam(sam[1]):
        bad.append("sam: digest depends on @PG")
    return bad


def main() -> int:
    bad = readers_reject()
    with tempfile.TemporaryDirectory(prefix="golden-selftest.") as tmp:
        binary, manifest = Path(tmp) / "pulsar", Path(tmp) / "manifest.tsv"
        here = Path(__file__).resolve().parent
        binary.write_text(
            f"#!{sys.executable} -S\nimport sys\nsys.pycache_prefix = {tmp!r}\nsys.path.insert(0, {str(here)!r})\n"
            "import golden_gate_selftest as g\nsys.exit(g.stub(sys.argv[1:]))\n"
        )
        binary.chmod(0o755)

        for name in ("reads", "fusion", "inverted_copy", "cohort"):  # the stub does not read its inputs
            setattr(golden_data, name, lambda *_: None)

        def expect(label: str, want: str | None, fault: str = "", update: bool = False) -> None:
            """The gate must pass (`want` None) or fail with a message that contains `want`."""
            os.environ[FAULT] = fault
            errors = gg.gate(binary, manifest, update)
            if (want is None and errors) or (want is not None and not any(want in e for e in errors)):
                bad.append(f"{label}: wanted {want or 'a pass'}, got {errors or 'a pass'}")

        # One full run; the cases below need only the steps that `cross_checks` reads.
        expect("all steps", None, update=True)
        manifest.unlink()
        needed = {"sr", "index", "sr_from_index", "sr_bam", "splice_screen", "outrider"}
        few = [s for s in gg.steps() if s.name in needed or s.name.endswith("_fusion")]
        gg.steps = lambda: few

        expect("no manifest", "missing (run")
        for fault in ("header:splice_screen_1T.tsv", "extra:splice_screen_4T.tsv"):
            expect(f"--update with {fault}", "splice_screen.tsv", fault, update=True)
        if manifest.exists():
            bad.append("--update wrote a manifest although the gate failed")
        expect("--update", None, update=True)
        expect("unchanged stub", None)
        text = manifest.read_text()
        manifest.write_text(text.replace("sr.sam\t2", "sr.sam\t3"))
        expect("edited manifest row", "sr.sam: manifest")
        manifest.write_text("".join(ln for ln in text.splitlines(keepends=True) if not ln.startswith("sr.vcf")))
        expect("manifest without a row", "sr.vcf: manifest 'has no row'")
        manifest.write_text(text + "gone.tsv\t1\tabc\n")
        expect("manifest with a stale row", "now 'not produced'")
        manifest.write_text("artifact\tsha256\nsr.sam\tabc\n")
        expect("old manifest format", "header is not")
        manifest.write_text(text)

        for fault, want in {
            "exit:sr_4T.sam": "sr 4T: exit 3: stub failure", "exit:index_1T.pidx": "index 1T: exit 3",
            "missing:sr_1T.fraser": "sr.fraser 1T: unreadable", "header:sr_1T.vcf": "sr.vcf 1T: no records",
            "empty:sr_4T.bedgraph": "sr.bedgraph 4T: no records", "cut:sr_bam_1T.bam": "no BGZF EOF block",
            "threads:.counts": "sr.counts: 1T and 4T differ", "threads:outrider": "outrider.tsv: 1T and 4T differ",
            "extra:sr_from_index": "align --index <pidx> differs", "extra:sr_bam": "no BGZF EOF block",
            "header:outrider": "outrider.tsv 1T: no records", "extra:hifi_fusion_1T.fusions": "1T and 4T differ",
            "extra:outrider": "outrider calls",
        }.items():  # fmt: skip
            expect(fault, want, fault)
        binary.chmod(0o644)
        expect("binary not executable", "no executable")
        gg.MAX_FIXTURE_BYTES = 1
        if not gg.fixture_errors():
            bad.append("fixture budget is not enforced")
    for line in bad:
        print(f"FAIL: {line}", file=sys.stderr)
    print(f"golden_gate selftest: {'FAIL' if bad else 'PASS'}")
    return 1 if bad else 0
