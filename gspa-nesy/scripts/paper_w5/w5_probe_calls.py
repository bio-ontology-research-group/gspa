#!/usr/bin/env python3
"""Footer/schema probe of call tables used by W5 (no measurement data)."""
import collections
import pyarrow.parquet as pq
import pyarrow.compute as pc
for p in ["/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p3_ladder/p3_pass2_full_predictions.parquet",
          "/project/k10018/gspa-v3/gspa-v9.7/release/v97_layerB_pathway_region_kegg.parquet",
          "/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p4_step/p4_step_predictions.parquet"]:
    pf = pq.ParquetFile(p)
    print(p, pf.metadata.num_rows)
    print(pf.schema_arrow)
t = pq.read_table("/project/k10018/gspa-v3/gspa-v9.7-paper/frozen/p3_ladder/p3_pass2_full_predictions.parquet")
names = t.column_names
print(names)
keys = [c for c in ("arm", "pass1_tier", "pass2_tier", "is_pass2_only", "tier") if c in names]
rk = "rank_for_fam" if "rank_for_fam" in names else None
if rk:
    t = t.filter(pc.equal(t.column(rk), 1))
c = collections.Counter(zip(*[t.column(k).to_pylist() for k in keys]))
for k, v in sorted(c.items(), key=lambda x: str(x[0])):
    print(keys, k, v)
