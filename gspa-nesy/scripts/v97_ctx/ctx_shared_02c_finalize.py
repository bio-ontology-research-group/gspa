#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Shared Step 02c (Finalize & Clean Intermediates):
Consolidates the 32 reduced buckets into clean canonical shared parquets under shared/,
verifies completeness (all 17 map shards + all 32 reduce buckets), writes ctx_shared_02_audit.json,
and deletes shared/_work_ctx02/ so zero loose intermediate files remain on scratch!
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
WORK = SHARED / "_work_ctx02"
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
    # 1. Assert all 17 map receipts and 32 reduce receipts exist
    map_recs = sorted((WORK / "receipts").glob("map_s*.json"))
    red_recs = sorted((RED / "receipts").glob("red_b*.json"))
    assert len(map_recs) == 17, f"Expected 17 map receipts, got {len(map_recs)}"
    assert len(red_recs) == 32, f"Expected 32 reduce receipts, got {len(red_recs)}"

    map_summary = [json.loads(p.read_text()) for p in map_recs]
    tot_genes = sum(r["stats"]["n_genes"] for r in map_summary)
    tot_genomes_sum = sum(r["stats"]["n_genomes"] for r in map_summary)
    print(f"Verified 17 map shards ({tot_genes:,} genes across {tot_genomes_sum:,} shard-genomes) and 32 reduce buckets", flush=True)

    ddb_tmp = SHARED / f"_tmp_finalize_{int(time.time())}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    audit_tsv = ddb_tmp / "audit.tsv"

    try:
        sql = f"""
SET threads = 128;
SET memory_limit = '320GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

COPY (SELECT * FROM read_parquet('{RED}/pairs_real/b*.parquet'))
  TO '{SHARED}/neighbour_graph_real.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (SELECT * FROM read_parquet('{RED}/pairs_scrambled/b*.parquet'))
  TO '{SHARED}/neighbour_graph_scrambled.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (SELECT * FROM read_parquet('{RED}/flanks_real/b*.parquet'))
  TO '{SHARED}/flank_brackets_real.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (SELECT * FROM read_parquet('{RED}/flanks_scrambled/b*.parquet'))
  TO '{SHARED}/flank_brackets_scrambled.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (SELECT * FROM read_parquet('{RED}/fam_stats/b*.parquet') ORDER BY fam_int)
  TO '{SHARED}/fam_lineage_stats.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (SELECT * FROM read_parquet('{RED}/fam_lineages/b*.parquet'))
  TO '{SHARED}/fam_lineage_presence_ge2.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (SELECT DISTINCT fam_int, g_idx FROM read_parquet('{WORK}/presence_genome/s*.parquet') ORDER BY fam_int, g_idx)
  TO '{SHARED}/fam_genome_presence_s5.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT 'pairs_real_n_ge2lin' AS k, COUNT(*)::BIGINT AS v FROM read_parquet('{SHARED}/neighbour_graph_real.parquet')
    UNION ALL SELECT 'pairs_real_op60_ge2lin', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_real.parquet') WHERE n_lineages_op60 >= 2
    UNION ALL SELECT 'pairs_real_overlap_le10_ge3lin', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_real.parquet') WHERE n_lineages_overlap_le10 >= 3
    UNION ALL SELECT 'pairs_real_overlap_neg_ge3lin', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_real.parquet') WHERE n_lineages_overlap_neg >= 3
    UNION ALL SELECT 'pairs_scr_n_ge2lin', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_scrambled.parquet')
    UNION ALL SELECT 'pairs_scr_op60_ge2lin', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_scrambled.parquet') WHERE n_lineages_op60 >= 2
    UNION ALL SELECT 'pairs_scr_overlap_le10_ge3lin', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_scrambled.parquet') WHERE n_lineages_overlap_le10 >= 3
    UNION ALL SELECT 'pairs_scr_overlap_neg_ge3lin', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_scrambled.parquet') WHERE n_lineages_overlap_neg >= 3
    UNION ALL SELECT 'pairs_real_ge10contig_op60_ge2', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_real.parquet') WHERE n_lineages_op60 >= 2 AND n_lineages_ge10contig >= 2
    UNION ALL SELECT 'pairs_scr_ge10contig_op60_ge2', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/neighbour_graph_scrambled.parquet') WHERE n_lineages_op60 >= 2 AND n_lineages_ge10contig >= 2
    UNION ALL SELECT 'flanks_real_rows', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/flank_brackets_real.parquet')
    UNION ALL SELECT 'flanks_real_distinct_slots', COUNT(DISTINCT (slot_L, slot_R, dir_code))::BIGINT FROM read_parquet('{SHARED}/flank_brackets_real.parquet')
    UNION ALL SELECT 'flanks_scr_rows', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/flank_brackets_scrambled.parquet')
    UNION ALL SELECT 'flanks_scr_distinct_slots', COUNT(DISTINCT (slot_L, slot_R, dir_code))::BIGINT FROM read_parquet('{SHARED}/flank_brackets_scrambled.parquet')
    UNION ALL SELECT 'fam_lineage_stats_rows', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/fam_lineage_stats.parquet')
    UNION ALL SELECT 'fam_lineage_ge2_edges', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/fam_lineage_presence_ge2.parquet')
    UNION ALL SELECT 'fam_genome_presence_s5_edges', COUNT(*)::BIGINT FROM read_parquet('{SHARED}/fam_genome_presence_s5.parquet')
    UNION ALL SELECT 'fam_genome_presence_s5_distinct_genomes', COUNT(DISTINCT g_idx)::BIGINT FROM read_parquet('{SHARED}/fam_genome_presence_s5.parquet')
) TO '{audit_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        metrics = {}
        with open(audit_tsv) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                metrics[r["k"]] = int(r["v"])

        # Remove all intermediate buckets inside job per scratch clean-up rule!
        shutil.rmtree(WORK, ignore_errors=True)

        outputs = {}
        for fn in [
            "neighbour_graph_real.parquet",
            "neighbour_graph_scrambled.parquet",
            "flank_brackets_real.parquet",
            "flank_brackets_scrambled.parquet",
            "fam_lineage_stats.parquet",
            "fam_lineage_presence_ge2.parquet",
            "fam_genome_presence_s5.parquet",
        ]:
            p = SHARED / fn
            outputs[fn] = {"bytes": p.stat().st_size, "sha256": sha256_file(p)}

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "total_genes_processed": tot_genes,
            "total_shard_genomes": tot_genomes_sum,
            "metrics": metrics,
            "outputs": outputs,
            "intermediates_cleaned": not WORK.exists(),
        }
        with open(SHARED / "ctx_shared_02_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(json.dumps(metrics, indent=2), flush=True)
        print(f"=== DONE ctx_shared_02c_finalize in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
