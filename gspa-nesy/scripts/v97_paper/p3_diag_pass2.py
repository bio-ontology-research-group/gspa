#!/usr/bin/env python3
"""Read-only diagnostic of W3 Pass-2 real & thin50 predictions: module concentration, donor-source breakdown, & snowball check."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path

P3_WORK = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/p3_ladder/work")
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
DUCKDB = "/project/k10018/sw/bin/duckdb"

sql = f"""
SET threads = 32;
SET memory_limit = '100GB';

.mode box
SELECT '=== 1. TOP 20 MODULES IN pass2_only T1 (real, rank=1) ===' AS section;
WITH p2o AS (
    SELECT statement, stratum, n_agreeing_neighbors, n_pass1_t1_supporting_neighbors,
           (n_agreeing_neighbors - n_pass1_t1_supporting_neighbors) AS n_curated_agree
    FROM read_parquet('{P3_WORK}/p3_pass2_full_predictions.parquet')
    WHERE arm = 'real' AND rank_for_fam = 1 AND is_pass2_only = true AND pass2_tier = 'T1_5PLUS_GE50PCT_GE3GEN'
)
SELECT
    statement,
    COUNT(*) AS n_fams,
    ROUND(100.0 * COUNT(*) / (SELECT COUNT(*) FROM p2o), 2) AS pct_of_p2o_t1,
    ROUND(AVG(n_agreeing_neighbors), 1) AS mean_agree,
    ROUND(AVG(n_pass1_t1_supporting_neighbors), 1) AS mean_p1t1_nb,
    ROUND(AVG(n_curated_agree), 1) AS mean_curated_nb,
    COUNT(*) FILTER (WHERE n_curated_agree = 0) AS n_pure_2hop_zero_curated
FROM p2o
GROUP BY 1
ORDER BY 2 DESC
LIMIT 20;

SELECT '=== 2. DISTRIBUTION OF n_curated_agree IN pass2_only T1 & T2 (real, rank=1) ===' AS section;
SELECT
    pass2_tier,
    CASE
        WHEN (n_agreeing_neighbors - n_pass1_t1_supporting_neighbors) = 0 THEN '0_curated_pure_2hop'
        WHEN (n_agreeing_neighbors - n_pass1_t1_supporting_neighbors) = 1 THEN '1_curated'
        WHEN (n_agreeing_neighbors - n_pass1_t1_supporting_neighbors) = 2 THEN '2_curated'
        WHEN (n_agreeing_neighbors - n_pass1_t1_supporting_neighbors) = 3 THEN '3_curated'
        WHEN (n_agreeing_neighbors - n_pass1_t1_supporting_neighbors) = 4 THEN '4_curated'
        ELSE '5+_curated'
    END AS curated_nb_bin,
    COUNT(*) AS n_fams,
    COUNT(DISTINCT statement) AS n_distinct_mods
FROM read_parquet('{P3_WORK}/p3_pass2_full_predictions.parquet')
WHERE arm = 'real' AND rank_for_fam = 1 AND is_pass2_only = true
  AND pass2_tier IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')
GROUP BY 1, 2
ORDER BY 1, 2;

SELECT '=== 3. STRATUM BREAKDOWN OF pass2_only T1 & T2 (real, rank=1) ===' AS section;
SELECT
    pass2_tier, stratum,
    COUNT(*) AS n_all,
    COUNT(DISTINCT statement) AS n_mods,
    COUNT(*) FILTER (WHERE (n_agreeing_neighbors - n_pass1_t1_supporting_neighbors) = 0) AS n_zero_curated
FROM read_parquet('{P3_WORK}/p3_pass2_full_predictions.parquet')
WHERE arm = 'real' AND rank_for_fam = 1 AND is_pass2_only = true
  AND pass2_tier IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')
GROUP BY 1, 2
ORDER BY 1, 2;

SELECT '=== 4. 5-FOLD DEV-MASKED ACCURACY OF pass2_only T1 BY TOP MODULE vs NON-TOP MODULE ===' AS section;
WITH top3 AS (
    SELECT statement FROM read_parquet('{P3_WORK}/p3_pass2_full_predictions.parquet')
    WHERE arm = 'real' AND rank_for_fam = 1 AND is_pass2_only = true AND pass2_tier = 'T1_5PLUS_GE50PCT_GE3GEN'
    GROUP BY 1 ORDER BY COUNT(*) DESC LIMIT 3
)
SELECT
    e.pass2_tier,
    (e.statement IN (SELECT statement FROM top3)) AS is_in_top3_modules,
    COUNT(*) AS n_dev_masked,
    SUM(e.is_right) AS n_right,
    ROUND(100.0 * SUM(e.is_right) / COUNT(*), 2) AS acc_pct,
    COUNT(DISTINCT e.statement) AS n_mods
FROM read_parquet('{P3_WORK}/p3_pass2_5fold_dev_masked_eval.parquet') e
WHERE e.is_pass2_only = true AND e.pass2_tier IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')
GROUP BY 1, 2
ORDER BY 1, 2;

SELECT '=== 5. WHY DID THIN50 PASS 2 JUMP? (p3_pass2_thin50_summary.tsv) ===' AS section;
SELECT * FROM read_csv('{P3_WORK}/p3_pass2_thin50_summary.tsv', delim='\t', header=true);

SELECT '=== 6. CHECK W1 weak_or_secondary_hidden DISTINCT FAMS & MODULE NAME SOURCES ===' AS section;
SELECT display_tier, COUNT(*) AS n_rows, COUNT(DISTINCT fam_id) AS n_distinct_fams,
       COUNT(*) FILTER (WHERE module_name = '') AS n_empty_name
FROM read_parquet('/project/k10018/gspa-v3/gspa-v9.7/release/v97_layerB_pathway_region_kegg.parquet')
GROUP BY 1 ORDER BY 1;
"""

subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
