"""Print a PULSAR PCRM (.cram/.pcrm) container as its SAM header text minus @PG VN/DS/CL, then the
SHA-256 of every byte after the header (slices, terminator), so two releases compare exactly bar @PG.

Layout (pulsar_io::cram): 27-byte magic, u32-LE length + raw-deflate SAM header, slices, u32 0.
Usage: python3 -I pcrm_norm.py <x.cram>
"""

import hashlib
import io
import re
import sys
import zlib

MAGIC = b"PCRM\x01\x00PULSAR_CRAM_CONTAINER"
PG = re.compile(r"\t(VN|DS):[^\t\n]*|\tCL:[^\n]*")


def norm(fh):
    assert fh.read(len(MAGIC)) == MAGIC, "not a PCRM container"
    n = int.from_bytes(fh.read(4), "little")
    hdr = zlib.decompress(fh.read(n), -15).decode()
    lines = [PG.sub("", ln) if ln.startswith("@PG") else ln for ln in hdr.splitlines()]
    body = hashlib.sha256()
    for chunk in iter(lambda: fh.read(1 << 20), b""):  # streamed: containers are 100s of MB
        body.update(chunk)
    return "\n".join(lines) + "\nbody " + body.hexdigest()


c = zlib.compressobj(wbits=-15)
_h = c.compress(b"@HD\tVN:1.6\n@PG\tID:pulsar\tVN:9\tCL:x y\n") + c.flush()
assert norm(io.BytesIO(MAGIC + len(_h).to_bytes(4, "little") + _h + b"\0" * 4)) == (
    "@HD\tVN:1.6\n@PG\tID:pulsar\nbody " + hashlib.sha256(b"\0" * 4).hexdigest()
)
with open(sys.argv[1], "rb") as f:
    print(norm(f))
