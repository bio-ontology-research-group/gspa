#!/usr/bin/env python3
"""10-second read-only schema probe for C1 member protein sequence extraction (reads tar offsets directly, 0 unpack!)."""
from __future__ import annotations

import gzip
import io
import json
import subprocess
from collections import Counter
from pathlib import Path

import pyarrow.parquet as pq

ARCHIVE = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
SRC_4E2 = Path("/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4e2_riboswitch_207k/b4e2_layerB_riboswitch_207k.parquet")


def load_index(name: str) -> dict[str, tuple[int, int]]:
    out = {}
    with open(ARCHIVE / f"{name}.tar.index.tsv") as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            p, typ, sz, _sha, off = ln.rstrip("\n").split("\t")
            if typ == "f":
                out[p] = (int(off), int(sz))
    return out


def read_slice(tar_p: Path, off: int, sz: int, max_bytes: int | None = None) -> bytes:
    with open(tar_p, "rb") as fh:
        fh.seek(off)
        return fh.read(sz if max_bytes is None else min(sz, max_bytes))


def main() -> None:
    t = pq.read_table(SRC_4E2, columns=["fam_id"])
    fams = set(t["fam_id"].to_pylist())
    pref = Counter(f.split("_", 1)[0] if "_" in f else f[:2] for f in fams)
    print(f"Total unique 4E-2 fams: {len(fams):,}")
    print("By prefix:", dict(pref.most_common(20)))
    print("Sample fams by prefix:")
    for px in list(pref.keys())[:12]:
        ex = sorted(f for f in fams if (f.split("_", 1)[0] if "_" in f else f[:2]) == px)[:3]
        print(f"  {px}: {ex}")

    idx80 = load_index("gspa-v8.0")
    tar80 = ARCHIVE / "gspa-v8.0.tar"
    idx95 = load_index("gspa-v9.5")
    tar95 = ARCHIVE / "gspa-v9.5.tar"

    # 1. eq_s0_rep90_to_fam.tsv.gz
    off, sz = idx80["gspa-v8.0/work/stage3c/eq_s0_rep90_to_fam.tsv.gz"]
    b = read_slice(tar80, off, sz, 65536)
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as gz:
        lines = [gz.readline().decode("utf-8", "ignore").rstrip() for _ in range(5)]
    print("eq_s0_rep90_to_fam.tsv.gz head:", lines)

    # 2. eq_s0_rep90.faa.gz
    off, sz = idx80["gspa-v8.0/work/stage3b/eq_s0_rep90.faa.gz"]
    b = read_slice(tar80, off, sz, 65536)
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as gz:
        lines = [gz.readline().decode("utf-8", "ignore").rstrip() for _ in range(6)]
    print("eq_s0_rep90.faa.gz head:", lines)

    # 3. rep90_to_P_fam.parquet (read schema via BufferReader on tail+head or full? It's 1.85GB, read only parquet footer!)
    off, sz = idx80["gspa-v8.0/work/stage3c/rep90_to_P_fam.parquet"]
    with open(tar80, "rb") as fh:
        # pyarrow ParquetFile supports any seekable slice wrapper!
        class SliceIO(io.RawIOBase):
            def __init__(self, f, o, s):
                self.f, self.o, self.s, self.pos = f, o, s, 0
            def readable(self): return True
            def seekable(self): return True
            def tell(self): return self.pos
            def seek(self, offset, whence=io.SEEK_SET):
                if whence == io.SEEK_SET: self.pos = offset
                elif whence == io.SEEK_CUR: self.pos += offset
                elif whence == io.SEEK_END: self.pos = self.s + offset
                self.pos = max(0, min(self.s, self.pos))
                return self.pos
            def readinto(self, b):
                rem = self.s - self.pos
                if rem <= 0: return 0
                n = min(len(b), rem)
                self.f.seek(self.o + self.pos)
                data = self.f.read(n)
                b[:len(data)] = data
                self.pos += len(data)
                return len(data)
        for label, key in (
            ("rep90_to_P_fam", "gspa-v8.0/work/stage3c/rep90_to_P_fam.parquet"),
            ("stage3b/eq_s0_genes", "gspa-v8.0/work/stage3b/eq_s0_genes.parquet"),
            ("all_v8_genes/eq_s0", "gspa-v8.0/work/all_v8_genes/eq_s0.parquet"),
        ):
            o, s = idx80[key]
            pf = pq.ParquetFile(io.BufferedReader(SliceIO(fh, o, s)))
            print(f"{label}: rows={pf.metadata.num_rows:,}, schema={pf.schema_arrow.names}")
            print("  sample:", pf.read_row_group(0).slice(0, 3).to_pylist())

    # 4. RAK-PR new_entries.faa & genes.tsv.gz
    off, sz = idx95["gspa-v9.5/addon-eq-rakpr/map/new_entries.faa"]
    print("rakpr new_entries.faa head:", read_slice(tar95, off, sz, 1024).decode("utf-8", "ignore").splitlines()[:6])
    off, sz = idx95["gspa-v9.5/addon-eq-rakpr/map/genes.tsv.gz"]
    b = read_slice(tar95, off, sz, 65536)
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as gz:
        lines = [gz.readline().decode("utf-8", "ignore").rstrip() for _ in range(5)]
    print("rakpr genes.tsv.gz head:", lines)

    # 5. gspa_ref_10M.faa & planetary_novel_P_reps.faa.gz head
    off, sz = idx80["gspa-v8.0/work/ref_db/gspa_ref_10M.faa"]
    print("gspa_ref_10M.faa head:", read_slice(tar80, off, sz, 1024).decode("utf-8", "ignore").splitlines()[:6])
    off, sz = idx80["gspa-v8.0/work/planetary_novel_P_reps.faa.gz"]
    b = read_slice(tar80, off, sz, 65536)
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as gz:
        lines = [gz.readline().decode("utf-8", "ignore").rstrip() for _ in range(6)]
    print("planetary_novel_P_reps.faa.gz head:", lines)


if __name__ == "__main__":
    main()
