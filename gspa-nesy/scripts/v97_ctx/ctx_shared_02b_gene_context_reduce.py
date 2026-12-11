#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Shared Step 02b (Exact Lineage Reduce, 32 parallel buckets):
For bucket B in 0..31, merges all 17 shards with 100% EXACT COUNT(DISTINCT lineage_idx),
COUNT(DISTINCT genus_idx), COUNT(DISTINCT phylum_idx) across all 477,049 joinable genomes:
  1. pairs_real & pairs_scrambled -> keeping all pairs with n_lineages_w4 >= 2 (exact same filter on both arms!)
  2. flanks_real & flanks_scrambled -> keeping all 1-for-1 slots (slot_L, slot_R, dir_code) appearing in >= 3 lineages with >= 2 distinct focal_fams!
  3. presence_lineage -> exact per-family summary (n_lineages, n_genera, n_phyla, n_genomes) + compact (fam_int, lineage_idx) for families in >= 2 lineages!
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/shared")
WORK = SHARED / "_work_ctx02"
RED = WORK / "reduced"
DUCKDB = "/project/k10018/sw/bin/duckdb"


def reduce_pairs_sql(arm: str, b: int, out_pq: Path) -> str:
    in_glob = WORK / f"pairs_{arm}" / "s*" / f"bucket={b}" / "*.parquet"
    return f"""
COPY (
    WITH by_lin AS (
        SELECT
            fam_a, fam_b, lineage_idx,
            MIN(genus_idx)::INTEGER AS genus_idx,
            MIN(phylum_idx)::SMALLINT AS phylum_idx,
            BIT_OR(flags)::USMALLINT AS flags,
            SUM(n_genomes)::INTEGER AS n_genomes,
            SUM(sum_gap_adj_ss)::BIGINT AS sum_gap_adj_ss,
            SUM(n_adj_ss)::INTEGER AS n_adj_ss,
            SUM(n_ov10_g)::INTEGER AS n_ov10_g
        FROM read_parquet('{in_glob}')
        GROUP BY fam_a, fam_b, lineage_idx
    )
    SELECT
        fam_a,
        fam_b,
        COUNT(*)::INTEGER AS n_lineages_w4,
        COUNT(*) FILTER (WHERE (flags & 2) != 0)::INTEGER AS n_lineages_w3_ss,
        COUNT(*) FILTER (WHERE (flags & 4) != 0)::INTEGER AS n_lineages_op60,
        COUNT(*) FILTER (WHERE (flags & 8) != 0)::INTEGER AS n_lineages_adj,
        COUNT(*) FILTER (WHERE (flags & 16) != 0)::INTEGER AS n_lineages_adj_ss_le300,
        COUNT(*) FILTER (WHERE (flags & 32) != 0)::INTEGER AS n_lineages_overlap_le10,
        COUNT(*) FILTER (WHERE (flags & 64) != 0)::INTEGER AS n_lineages_overlap_neg,
        COUNT(*) FILTER (WHERE (flags & 128) != 0)::INTEGER AS n_lineages_ge10contig,
        COUNT(DISTINCT CASE WHEN (flags & 2) != 0 THEN genus_idx END)::INTEGER AS n_genera_w3_ss,
        COUNT(DISTINCT CASE WHEN (flags & 4) != 0 THEN genus_idx END)::INTEGER AS n_genera_op60,
        COUNT(DISTINCT CASE WHEN (flags & 32) != 0 THEN genus_idx END)::INTEGER AS n_genera_overlap_le10,
        COUNT(DISTINCT phylum_idx)::SMALLINT AS n_phyla_w4,
        COUNT(DISTINCT CASE WHEN (flags & 2) != 0 THEN phylum_idx END)::SMALLINT AS n_phyla_w3_ss,
        COUNT(DISTINCT CASE WHEN (flags & 4) != 0 THEN phylum_idx END)::SMALLINT AS n_phyla_op60,
        COUNT(DISTINCT CASE WHEN (flags & 32) != 0 THEN phylum_idx END)::SMALLINT AS n_phyla_overlap_le10,
        SUM(n_genomes)::INTEGER AS n_genomes_w4,
        SUM(n_ov10_g)::INTEGER AS n_genomes_overlap_le10,
        CASE WHEN SUM(n_adj_ss) > 0 THEN (SUM(sum_gap_adj_ss)::DOUBLE / SUM(n_adj_ss))::FLOAT ELSE NULL END AS mean_gap_bp_adj_ss,
        CASE WHEN COUNT(*) FILTER (WHERE (flags & 8) != 0) > 0
             THEN (COUNT(*) FILTER (WHERE (flags & 256) != 0 OR (flags & 512) != 0)::DOUBLE / COUNT(*) FILTER (WHERE (flags & 8) != 0))::FLOAT
             ELSE NULL END AS frac_same_strand_adj,
        CASE WHEN COUNT(*) FILTER (WHERE (flags & 256) != 0 OR (flags & 512) != 0) > 0
             THEN (COUNT(*) FILTER (WHERE (flags & 256) != 0)::DOUBLE / COUNT(*) FILTER (WHERE (flags & 256) != 0 OR (flags & 512) != 0))::FLOAT
             ELSE NULL END AS frac_a_5p_of_b
    FROM by_lin
    GROUP BY fam_a, fam_b
    HAVING COUNT(*) >= 2
    ORDER BY fam_a, fam_b
) TO '{out_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""


def reduce_flanks_sql(arm: str, b: int, out_pq: Path) -> str:
    in_glob = WORK / f"flanks_{arm}" / "s*" / f"bucket={b}" / "*.parquet"
    return f"""
COPY (
    WITH by_lin AS (
        SELECT
            slot_L, slot_R, dir_code, focal, lineage_idx,
            MIN(genus_idx)::INTEGER AS genus_idx,
            MIN(phylum_idx)::SMALLINT AS phylum_idx,
            SUM(n_genomes)::INTEGER AS n_genomes
        FROM read_parquet('{in_glob}')
        GROUP BY slot_L, slot_R, dir_code, focal, lineage_idx
    ),
    slot_focal AS (
        SELECT
            slot_L, slot_R, dir_code, focal,
            COUNT(*)::INTEGER AS n_lineages_focal,
            COUNT(DISTINCT genus_idx)::INTEGER AS n_genera_focal,
            COUNT(DISTINCT phylum_idx)::SMALLINT AS n_phyla_focal,
            SUM(n_genomes)::INTEGER AS n_genomes_focal
        FROM by_lin
        GROUP BY slot_L, slot_R, dir_code, focal
    ),
    valid_slots AS (
        SELECT slot_L, slot_R, dir_code,
               COUNT(*)::INTEGER AS n_distinct_focals,
               SUM(n_lineages_focal)::INTEGER AS n_lineages_slot
        FROM slot_focal
        GROUP BY slot_L, slot_R, dir_code
        HAVING COUNT(*) >= 2 AND SUM(n_lineages_focal) >= 3
    )
    SELECT sf.*, vs.n_distinct_focals, vs.n_lineages_slot
    FROM slot_focal sf
    INNER JOIN valid_slots vs
      ON sf.slot_L = vs.slot_L AND sf.slot_R = vs.slot_R AND sf.dir_code = vs.dir_code
    ORDER BY sf.slot_L, sf.slot_R, sf.dir_code, sf.n_lineages_focal DESC
) TO '{out_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""


def main() -> None:
    b = int(sys.argv[1])
    t0 = time.time()
    shm_dir = Path(f"/dev/shm/ctx02b_b{b:02d}_{os.getpid()}")
    shm_dir.mkdir(parents=True, exist_ok=True)
    for sub in ("pairs_real", "pairs_scrambled", "flanks_real", "flanks_scrambled", "fam_stats", "fam_lineages", "receipts"):
        (RED / sub).mkdir(parents=True, exist_ok=True)

    try:
        in_pres = WORK / "presence_lineage" / "s*" / f"bucket={b}" / "*.parquet"
        sql = f"""
SET threads = 64;
SET memory_limit = '240GB';
SET temp_directory = '{shm_dir}';
SET preserve_insertion_order = false;

{reduce_pairs_sql("real", b, RED / "pairs_real" / f"b{b:02d}.parquet")}
{reduce_pairs_sql("scrambled", b, RED / "pairs_scrambled" / f"b{b:02d}.parquet")}
{reduce_flanks_sql("real", b, RED / "flanks_real" / f"b{b:02d}.parquet")}
{reduce_flanks_sql("scrambled", b, RED / "flanks_scrambled" / f"b{b:02d}.parquet")}

-- Exact per-family lineage stats + compact (fam_int, lineage_idx) for families in >= 2 lineages
CREATE TEMP TABLE pres_dedup AS
SELECT
    fam_int, lineage_idx,
    MIN(genus_idx)::INTEGER AS genus_idx,
    MIN(phylum_idx)::SMALLINT AS phylum_idx,
    SUM(n_genomes)::INTEGER AS n_genomes
FROM read_parquet('{in_pres}')
GROUP BY fam_int, lineage_idx;

COPY (
    SELECT
        fam_int,
        COUNT(*)::INTEGER AS n_lineages,
        COUNT(DISTINCT genus_idx)::INTEGER AS n_genera,
        COUNT(DISTINCT phylum_idx)::SMALLINT AS n_phyla,
        SUM(n_genomes)::INTEGER AS n_genomes
    FROM pres_dedup
    GROUP BY fam_int
    ORDER BY fam_int
) TO '{RED}/fam_stats/b{b:02d}.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT p.fam_int, p.lineage_idx
    FROM pres_dedup p
    INNER JOIN (SELECT fam_int FROM pres_dedup GROUP BY fam_int HAVING COUNT(*) >= 2) m
      ON p.fam_int = m.fam_int
    ORDER BY p.fam_int, p.lineage_idx
) TO '{RED}/fam_lineages/b{b:02d}.parquet' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        rec = {"bucket": b, "wall_seconds": round(time.time() - t0, 2)}
        with open(RED / "receipts" / f"red_b{b:02d}.json", "w") as f:
            json.dump(rec, f)
        print(f"DONE reduce bucket {b:02d} in {rec['wall_seconds']}s", flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
