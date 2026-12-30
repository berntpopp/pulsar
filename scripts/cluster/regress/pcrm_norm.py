"""Print a pulsar PCRM (.cram/.pcrm) container as its SAM header text minus @PG VN/DS/CL, then the
SHA-256 of every byte after the header (slices, terminator) without the checksums, so two releases
compare exactly bar @PG, also an old one that writes no checksums (format 1.0) with a new one (2.0).

Layout (pulsar_io::cram): 27-byte magic, u32-LE length + raw-deflate SAM header, slices, u32 0; in
2.0 a CRC-32 follows the header, each slice (u32-LE pair count, four length-prefixed streams) and the 0.
Usage: python3 -I pcrm_norm.py <x.cram>
"""

import hashlib
import io
import re
import sys
import zlib

MAGIC = b"PCRM\x01\x00PULSAR_CRAM_CONTAINER"
MAGIC_V2 = b"PCRM\x02\x00PULSAR_CRAM_CONTAINER"
PG = re.compile(r"\t(VN|DS):[^\t\n]*|\tCL:[^\n]*")


def exact(fh, n):
    data = fh.read(n)
    if len(data) != n:
        raise ValueError("truncated container")
    return data


def v2_chunks(fh):
    """The bytes of a 2.0 container after its header, without checksums."""
    exact(fh, 4)
    while (pairs := exact(fh, 4)) != bytes(4):
        yield pairs
        for _ in range(4):
            size = exact(fh, 4)
            yield size + exact(fh, int.from_bytes(size, "little"))
        exact(fh, 4)
    yield pairs


def norm(fh):
    magic = fh.read(len(MAGIC))
    assert magic in (MAGIC, MAGIC_V2), "not a PCRM container"
    n = int.from_bytes(fh.read(4), "little")
    hdr = zlib.decompress(fh.read(n), -15).decode()
    lines = [PG.sub("", ln) if ln.startswith("@PG") else ln for ln in hdr.splitlines()]
    body, size = hashlib.sha256(), 0
    chunks = v2_chunks(fh) if magic == MAGIC_V2 else iter(lambda: fh.read(1 << 20), b"")
    for chunk in chunks:  # streamed: containers are 100s of MB
        body.update(chunk)
        size += len(chunk)
    if size <= 4:  # terminator only
        raise ValueError("container holds no alignment slices")
    return "\n".join(lines) + "\nbody " + body.hexdigest()


c = zlib.compressobj(wbits=-15)
_h = c.compress(b"@HD\tVN:1.6\n@PG\tID:pulsar\tVN:9\tCL:x y\n") + c.flush()
assert norm(io.BytesIO(MAGIC + len(_h).to_bytes(4, "little") + _h + b"\1" * 8)) == (
    "@HD\tVN:1.6\n@PG\tID:pulsar\nbody " + hashlib.sha256(b"\1" * 8).hexdigest()
)
_s = b"\7\0\0\0" + b"\1\0\0\0z" * 4
_h = len(_h).to_bytes(4, "little") + _h
assert norm(io.BytesIO(MAGIC + _h + _s + bytes(4))) == norm(
    io.BytesIO(MAGIC_V2 + _h + b"crc." + _s + b"crc." + bytes(4) + b"crc.")
)
with open(sys.argv[1], "rb") as f:
    print(norm(f))
