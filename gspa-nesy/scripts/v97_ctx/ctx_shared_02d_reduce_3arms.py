#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Shared Step 02d Reduce (32 parallel buckets):
Exact COUNT(DISTINCT genus_idx), COUNT(DISTINCT family_idx), COUNT(DISTINCT phylum_idx),
and COUNT(DISTINCT lineage_idx) across ALL 477,049 joinable genomes for ALL THREE arms:
  - real
  - contig_scrambled
  - genome_scrambled
Including exact counts for S4's negative control set (adj, same strand, gap_bp > 50 nt)!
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
WORK = SHARED / "_work_ctx02d"
RED = WORK / "reduced"
DUCKDB = "/project/k10018/sw/bin/duckdb"


def reduce_pairs_sub_sql(arm: str, b: int, sub: int, out_pq: Path) -> str:
    in_glob = WORK / f"pairs_{arm}" / "s*" / f"bucket={b}" / "*.parquet"
    return f"""
COPY (
    WITH by_lin AS (
        SELECT
            fam_a, fam_b, lineage_idx,
            MIN(genus_idx)::INTEGER AS genus_idx,
            MIN(family_idx)::INTEGER AS family_idx,
            MIN(phylum_idx)::SMALLINT AS phylum_idx,
            BIT_OR(flags)::USMALLINT AS flags,
            SUM(n_genomes)::INTEGER AS n_genomes,
            SUM(sum_gap_adj_ss)::BIGINT AS sum_gap_adj_ss,
            SUM(n_adj_ss)::INTEGER AS n_adj_ss,
            SUM(n_ov10_g)::INTEGER AS n_ov10_g
        FROM read_parquet('{in_glob}')
        WHERE (CAST(FLOOR(fam_a / 32.0) AS INTEGER) % 4) = {sub}
        GROUP BY fam_a, fam_b, lineage_idx
    )
    SELECT
        fam_a,
        fam_b,
        -- Species-level lineage counts (kept for continuity)
        COUNT(*)::INTEGER AS n_lineages_w4,
        COUNT(*) FILTER (WHERE (flags & 2) != 0)::INTEGER AS n_lineages_w3_ss,
        COUNT(*) FILTER (WHERE (flags & 4) != 0)::INTEGER AS n_lineages_op60,
        COUNT(*) FILTER (WHERE (flags & 8) != 0)::INTEGER AS n_lineages_adj,
        COUNT(*) FILTER (WHERE (flags & 16) != 0)::INTEGER AS n_lineages_adj_ss_le300,
        COUNT(*) FILTER (WHERE (flags & 32) != 0)::INTEGER AS n_lineages_overlap_le10,
        COUNT(*) FILTER (WHERE (flags & 64) != 0)::INTEGER AS n_lineages_overlap_neg,
        COUNT(*) FILTER (WHERE (flags & 128) != 0)::INTEGER AS n_lineages_ge10contig,
        COUNT(*) FILTER (WHERE (flags & 1024) != 0)::INTEGER AS n_lineages_gap_gt50,
        -- PRIMARY: Independent GENUS counts (REVIEW_scorer.md Change A!)
        COUNT(DISTINCT genus_idx)::INTEGER AS n_genera_w4,
        COUNT(DISTINCT CASE WHEN (flags & 2) != 0 THEN genus_idx END)::INTEGER AS n_genera_w3_ss,
        COUNT(DISTINCT CASE WHEN (flags & 4) != 0 THEN genus_idx END)::INTEGER AS n_genera_op60,
        COUNT(DISTINCT CASE WHEN (flags & 8) != 0 THEN genus_idx END)::INTEGER AS n_genera_adj,
        COUNT(DISTINCT CASE WHEN (flags & 16) != 0 THEN genus_idx END)::INTEGER AS n_genera_adj_ss_le300,
        COUNT(DISTINCT CASE WHEN (flags & 32) != 0 THEN genus_idx END)::INTEGER AS n_genera_overlap_le10,
        COUNT(DISTINCT CASE WHEN (flags & 64) != 0 THEN genus_idx END)::INTEGER AS n_genera_overlap_neg,
        COUNT(DISTINCT CASE WHEN (flags & 128) != 0 THEN genus_idx END)::INTEGER AS n_genera_ge10contig,
        COUNT(DISTINCT CASE WHEN (flags & 1024) != 0 THEN genus_idx END)::INTEGER AS n_genera_gap_gt50,
        -- Taxonomic FAMILY counts (REVIEW_scorer.md Change A!)
        COUNT(DISTINCT family_idx)::INTEGER AS n_families_tax_w4,
        COUNT(DISTINCT CASE WHEN (flags & 2) != 0 THEN family_idx END)::INTEGER AS n_families_tax_w3_ss,
        COUNT(DISTINCT CASE WHEN (flags & 4) != 0 THEN family_idx END)::INTEGER AS n_families_tax_op60,
        COUNT(DISTINCT CASE WHEN (flags & 32) != 0 THEN family_idx END)::INTEGER AS n_families_tax_overlap_le10,
        COUNT(DISTINCT CASE WHEN (flags & 1024) != 0 THEN family_idx END)::INTEGER AS n_families_tax_gap_gt50,
        -- PHYLUM counts
        COUNT(DISTINCT phylum_idx)::SMALLINT AS n_phyla_w4,
        COUNT(DISTINCT CASE WHEN (flags & 2) != 0 THEN phylum_idx END)::SMALLINT AS n_phyla_w3_ss,
        COUNT(DISTINCT CASE WHEN (flags & 4) != 0 THEN phylum_idx END)::SMALLINT AS n_phyla_op60,
        COUNT(DISTINCT CASE WHEN (flags & 32) != 0 THEN phylum_idx END)::SMALLINT AS n_phyla_overlap_le10,
        COUNT(DISTINCT CASE WHEN (flags & 1024) != 0 THEN phylum_idx END)::SMALLINT AS n_phyla_gap_gt50,
        -- Genome counts & geometry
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


def reduce_flanks_sub_sql(arm: str, b: int, sub: int, out_pq: Path) -> str:
    in_glob = WORK / f"flanks_{arm}" / "s*" / f"bucket={b}" / "*.parquet"
    return f"""
COPY (
    WITH by_lin AS (
        SELECT
            slot_L, slot_R, dir_code, focal, lineage_idx,
            MIN(genus_idx)::INTEGER AS genus_idx,
            MIN(family_idx)::INTEGER AS family_idx,
            MIN(phylum_idx)::SMALLINT AS phylum_idx,
            SUM(n_genomes)::INTEGER AS n_genomes
        FROM read_parquet('{in_glob}')
        WHERE (CAST(FLOOR(slot_L / 32.0) AS INTEGER) % 2) = {sub}
        GROUP BY slot_L, slot_R, dir_code, focal, lineage_idx
    ),
    slot_focal AS (
        SELECT
            slot_L, slot_R, dir_code, focal,
            COUNT(*)::INTEGER AS n_lineages_focal,
            COUNT(DISTINCT genus_idx)::INTEGER AS n_genera_focal,
            COUNT(DISTINCT family_idx)::INTEGER AS n_families_tax_focal,
            COUNT(DISTINCT phylum_idx)::SMALLINT AS n_phyla_focal,
            SUM(n_genomes)::INTEGER AS n_genomes_focal
        FROM by_lin
        GROUP BY slot_L, slot_R, dir_code, focal
    ),
    valid_slots AS (
        SELECT slot_L, slot_R, dir_code,
               COUNT(*)::INTEGER AS n_distinct_focals,
               SUM(n_lineages_focal)::INTEGER AS n_lineages_slot,
               SUM(n_genera_focal)::INTEGER AS sum_genera_slot
        FROM slot_focal
        GROUP BY slot_L, slot_R, dir_code
        HAVING COUNT(*) >= 2 AND SUM(n_lineages_focal) >= 3
    )
    SELECT sf.*, vs.n_distinct_focals, vs.n_lineages_slot, vs.sum_genera_slot
    FROM slot_focal sf
    INNER JOIN valid_slots vs
      ON sf.slot_L = vs.slot_L AND sf.slot_R = vs.slot_R AND sf.dir_code = vs.dir_code
    ORDER BY sf.slot_L, sf.slot_R, sf.dir_code, sf.n_genera_focal DESC
) TO '{out_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""


def main() -> None:
    b = int(sys.argv[1])
    t0 = time.time()
    # Keep temp_directory on Lustre (NOT /dev/shm!) so DuckDB never fights RAM if spilling!
    tmp_dir = WORK / f"_tmp_red_b{b:02d}_{os.getpid()}"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    arms = ("real", "contig_scrambled", "genome_scrambled")
    for arm in arms:
        (RED / f"pairs_{arm}").mkdir(parents=True, exist_ok=True)
        (RED / f"flanks_{arm}").mkdir(parents=True, exist_ok=True)
    (RED / "receipts").mkdir(parents=True, exist_ok=True)

    try:
        hdr = f"SET threads = 32;\nSET memory_limit = '200GB';\nSET temp_directory = '{tmp_dir}';\nSET preserve_insertion_order = false;\n"
        for arm in arms:
            # 4 disjoint quarters of fam_a for pairs -> 4x lower peak RAM, zero OOM!
            sub_pqs = []
            for sub in range(4):
                spq = tmp_dir / f"pairs_{arm}_b{b:02d}_s{sub}.parquet"
                subprocess.run([DUCKDB, ":memory:"], input=(hdr + reduce_pairs_sub_sql(arm, b, sub, spq)).encode(), check=True)
                sub_pqs.append(str(spq))
            final_p = RED / f"pairs_{arm}" / f"b{b:02d}.parquet"
            p_list_sql = "[" + ", ".join(f"'{p}'" for p in sub_pqs) + "]"
            merge_sql = hdr + f"COPY (SELECT * FROM read_parquet({p_list_sql})) TO '{final_p}' (FORMAT PARQUET, COMPRESSION ZSTD);\n"
            subprocess.run([DUCKDB, ":memory:"], input=merge_sql.encode(), check=True)
            for spq in sub_pqs:
                Path(spq).unlink(missing_ok=True)

            # 2 disjoint halves of slot_L for flanks
            sub_fqs = []
            for sub in range(2):
                sfq = tmp_dir / f"flanks_{arm}_b{b:02d}_s{sub}.parquet"
                subprocess.run([DUCKDB, ":memory:"], input=(hdr + reduce_flanks_sub_sql(arm, b, sub, sfq)).encode(), check=True)
                sub_fqs.append(str(sfq))
            final_f = RED / f"flanks_{arm}" / f"b{b:02d}.parquet"
            f_list_sql = "[" + ", ".join(f"'{p}'" for p in sub_fqs) + "]"
            merge_f = hdr + f"COPY (SELECT * FROM read_parquet({f_list_sql})) TO '{final_f}' (FORMAT PARQUET, COMPRESSION ZSTD);\n"
            subprocess.run([DUCKDB, ":memory:"], input=merge_f.encode(), check=True)
            for sfq in sub_fqs:
                Path(sfq).unlink(missing_ok=True)

        rec = {"bucket": b, "wall_seconds": round(time.time() - t0, 2)}
        with open(RED / "receipts" / f"red_b{b:02d}.json", "w") as f:
            json.dump(rec, f)
        print(f"DONE 02d reduce bucket {b:02d} in {rec['wall_seconds']}s", flush=True)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
