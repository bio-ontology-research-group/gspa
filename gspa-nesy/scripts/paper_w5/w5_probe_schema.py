#!/usr/bin/env python3
"""Print parquet schemas/row counts of catalog members needed for W5 gene->family resolution (footers only)."""
import io, os, sys
import pyarrow.parquet as pq
sys.path.insert(0, "/mnt/data2/leechuck/gspa/gspa-nesy/scripts/v97_paper")
TAR8 = "/project/k10018/gspa-v3/scratch-archive-20261210/gspa-v8.0.tar"


class TarSliceFile(io.RawIOBase):
    def __init__(self, p, off, size):
        self.fd = os.open(p, os.O_RDONLY); self.off = off; self.size = size; self.pos = 0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self, o, w=0):
        self.pos = o if w == 0 else (self.pos + o if w == 1 else self.size + o); return self.pos
    def readinto(self, b):
        n = min(len(b), self.size - self.pos)
        if n <= 0: return 0
        c = os.pread(self.fd, n, self.off + self.pos); b[:len(c)] = c; self.pos += len(c); return len(c)


idx = {}
for line in open(TAR8 + ".index.tsv"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 5 and f[1] in ("file", "f", "0", "regular") or (len(f) >= 5 and f[0].endswith(".parquet")):
        idx[f[0]] = (int(f[2]), int(f[4]))
for name in ["gspa-v8.0/work/stage3b/atb_s0_genes.parquet", "gspa-v8.0/work/all_v8_genes/atb_s0.parquet"]:
    size, off = idx[name]
    pf = pq.ParquetFile(TarSliceFile(TAR8, off, size))
    print(name, pf.metadata.num_rows, pf.metadata.num_row_groups)
    print(pf.schema_arrow)
    print(pf.read_row_group(0, columns=pf.schema_arrow.names[:6]).slice(0, 3).to_pylist())
