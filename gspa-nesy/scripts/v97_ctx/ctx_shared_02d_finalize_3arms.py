#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Shared Step 02d Finalize:
Consolidates all 3 arms (real, contig_scrambled, genome_scrambled) with genus/family/phylum/species counts
and S4 gap>50 negative counts into canonical shared parquets, removes _work_ctx02d/ and superseded v1 graph files.
"""
from __future__ import annotations

import csv
import hashlib
import json
import shutil
import subprocess
import time
from pathlib import Path

SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/shared")
WORK = SHARED / "_work_ctx02d"
RED = WORK / "reduced"
DUCKDB = "/project/k10018/sw/bin/duckdb"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    t0 = time.time()
    assert len(list((WORK / "receipts").glob("map_s*.json"))) == 17
    assert len(list((RED / "receipts").glob("red_b*.json"))) == 32

    ddb_tmp = SHARED / f"_tmp_fin02d_{int(time.time())}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    audit_tsv = ddb_tmp / "audit.tsv"

    try:
        sql = f"""
SET threads = 128;
SET memory_limit = '320GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

COPY (SELECT * FROM read_parquet('{RED}/pairs_real/b*.parquet'))
  TO '{SHARED}/neighbour_graph_3arm_real.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);
COPY (SELECT * FROM read_parquet('{RED}/pairs_contig_scrambled/b*.parquet'))
  TO '{SHARED}/neighbour_graph_3arm_contig_scrambled.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);
COPY (SELECT * FROM read_parquet('{RED}/pairs_genome_scrambled/b*.parquet'))
  TO '{SHARED}/neighbour_graph_3arm_genome_scrambled.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (SELECT * FROM read_parquet('{RED}/flanks_real/b*.parquet'))
  TO '{SHARED}/flank_brackets_3arm_real.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);
COPY (SELECT * FROM read_parquet('{RED}/flanks_contig_scrambled/b*.parquet'))
  TO '{SHARED}/flank_brackets_3arm_contig_scrambled.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);
COPY (SELECT * FROM read_parquet('{RED}/flanks_genome_scrambled/b*.parquet'))
  TO '{SHARED}/flank_brackets_3arm_genome_scrambled.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT 'real_pairs_total' AS k, COUNT(*)::BIGINT AS v FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet')
    UNION ALL SELECT 'real_op60_ge2gen', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet') WHERE n_genera_op60 >= 2
    UNION ALL SELECT 'real_ov10_ge3gen', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet') WHERE n_genera_overlap_le10 >= 3
    UNION ALL SELECT 'real_gapgt50_ge3gen', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet') WHERE n_genera_gap_gt50 >= 3
    UNION ALL SELECT 'contig_scr_pairs_total', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_3arm_contig_scrambled.parquet')
    UNION ALL SELECT 'contig_scr_op60_ge2gen', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_3arm_contig_scrambled.parquet') WHERE n_genera_op60 >= 2
    UNION ALL SELECT 'contig_scr_ov10_ge3gen', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_3arm_contig_scrambled.parquet') WHERE n_genera_overlap_le10 >= 3
    UNION ALL SELECT 'genome_scr_pairs_total', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_3arm_genome_scrambled.parquet')
    UNION ALL SELECT 'genome_scr_op60_ge2gen', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_3arm_genome_scrambled.parquet') WHERE n_genera_op60 >= 2
    UNION ALL SELECT 'genome_scr_ov10_ge3gen', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_3arm_genome_scrambled.parquet') WHERE n_genera_overlap_le10 >= 3
    UNION ALL SELECT 'flanks_real_rows', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/flank_brackets_3arm_real.parquet')
    UNION ALL SELECT 'flanks_contig_scr_rows', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/flank_brackets_3arm_contig_scrambled.parquet')
    UNION ALL SELECT 'flanks_genome_scr_rows', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/flank_brackets_3arm_genome_scrambled.parquet')
) TO '{audit_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        metrics = {r["k"]: int(r["v"]) for r in csv.DictReader(open(audit_tsv), delimiter="\t")}

        # Clean up _work_ctx02d and superseded v1 graph files (keep fam_lineage_stats, fam_lineage_presence_ge2, fam_genome_presence_s5!)
        shutil.rmtree(WORK, ignore_errors=True)
        for old in ("neighbour_graph_real.parquet", "neighbour_graph_scrambled.parquet", "flank_brackets_real.parquet", "flank_brackets_scrambled.parquet"):
            p = SHARED / old
            if p.exists():
                p.unlink()

        outputs = {}
        for fn in [
            "neighbour_graph_3arm_real.parquet",
            "neighbour_graph_3arm_contig_scrambled.parquet",
            "neighbour_graph_3arm_genome_scrambled.parquet",
            "flank_brackets_3arm_real.parquet",
            "flank_brackets_3arm_contig_scrambled.parquet",
            "flank_brackets_3arm_genome_scrambled.parquet",
        ]:
            p = SHARED / fn
            outputs[fn] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "metrics": metrics,
            "outputs": outputs,
            "intermediates_cleaned": not WORK.exists(),
        }
        with open(SHARED / "ctx_shared_02d_3arm_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(json.dumps(metrics, indent=2), flush=True)
        print(f"=== DONE 02d finalize in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
