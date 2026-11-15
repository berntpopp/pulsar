"""BAM hash for determinism checks. Usage: bamhash.py <file.bam>...

Prints per BAM: md5 of the decompressed record bytes (everything after the binary header), record count,
md5 of the SAM header text without @PG lines. Tab separated: path, records_md5, n_records, header_md5.
"""

import gzip
import hashlib
import struct
import sys

CHUNK = 1 << 22


def read_exact(f, n):
    b = f.read(n)
    if len(b) != n:
        raise ValueError("truncated BAM")
    return b


def bamhash(path):
    with gzip.open(path, "rb") as f:  # BGZF is multi-member gzip
        if read_exact(f, 4) != b"BAM\1":
            raise ValueError(f"{path}: not a BAM")
        (l_text,) = struct.unpack("<i", read_exact(f, 4))
        text = read_exact(f, l_text).rstrip(b"\0").decode()
        no_pg = "".join(ln + "\n" for ln in text.splitlines() if not ln.startswith("@PG"))
        (n_ref,) = struct.unpack("<i", read_exact(f, 4))
        for _ in range(n_ref):
            (l_name,) = struct.unpack("<i", read_exact(f, 4))
            read_exact(f, l_name + 4)
        h, n, skip, tail = hashlib.md5(), 0, 0, b""
        while chunk := f.read(CHUNK):
            h.update(chunk)
            buf, i = tail + chunk, skip
            while i + 4 <= len(buf):
                (bs,) = struct.unpack_from("<i", buf, i)
                i += 4 + bs
                n += 1
            skip, tail = (i - len(buf), b"") if i >= len(buf) else (0, buf[i:])
        if tail or skip:
            raise ValueError(f"{path}: trailing partial record")
    return h.hexdigest(), n, hashlib.md5(no_pg.encode()).hexdigest()


if __name__ == "__main__":
    for p in sys.argv[1:]:
        rec, n, hdr = bamhash(p)
        print(f"{p}\t{rec}\t{n}\t{hdr}")
