#!/usr/bin/env python3
import gzip, json, time
from collections import Counter
from pathlib import Path
import pyarrow.parquet as pq

OUT = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_b_b4e2_riboswitch_207k")
mt = pq.read_table(OUT / "b4e2_genome_manifest.parquet", filters=[("shard_id", "=", 16)])
gt = pq.read_table(OUT / "shards_genes/shard_id=16", columns=["genome_id", "contig", "start_bp", "end_bp"])
gcnt = Counter(gt["genome_id"].to_pylist())
ccnt = Counter(zip(gt["genome_id"].to_pylist(), gt["contig"].to_pylist()))
c_per_g = Counter(g for g, _ in ccnt)
rows = sorted(mt.to_pylist(), key=lambda r: (-int(r["size"]), -gcnt[r["genome_id"]]))
print("Top 10 shard 16 genomes by compressed size:")
for r in rows[:10]:
    g = r["genome_id"]
    print(f"  {g} size={r['size']:,} genes={gcnt[g]:,} contigs={c_per_g[g]:,} sp={r['species_gtdb']}")
rows_g = sorted(mt.to_pylist(), key=lambda r: -gcnt[r["genome_id"]])
print("Top 10 shard 16 genomes by gene count:")
for r in rows_g[:10]:
    g = r["genome_id"]
    print(f"  {g} size={r['size']:,} genes={gcnt[g]:,} contigs={c_per_g[g]:,} sp={r['species_gtdb']}")
# Check uncompressed size & any weird bases in top 3
for r in rows[:3]:
    with open(r["loc_path"], "rb") as fh:
        fh.seek(int(r["offset"]))
        raw = gzip.decompress(fh.read(int(r["size"])))
    print(f"  Uncompressed {r['genome_id']}: {len(raw):,} bytes")
