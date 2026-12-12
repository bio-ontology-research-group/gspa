#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Stream W3 Step 01: Zero-Drift Parity Gate + Label Thinning + 50%-Thinned Pass 2.

Array task 0..4 -> seed in {101, 102, 103, 104, 105}.
Task 0 (seed=101) FIRST executes the mandatory Zero-Drift Gate against frozen Stream S2
(/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/s2_neighbours_process_predictions.parquet,
arm='real', statement_kind='KEGG_MODULE': exact match on all 2,864,706 rows, 105,564 T1, 71,876 T2, 0 diffs).

Every seed task then runs:
  1. Family-level deterministic thinning at 50%, 75%, 90% removed (keep 50%, 25%, 10% of non-banned KEGG_MODULE donor families).
  2. Exact frozen S2 KEGG_MODULE pass on each thinned donor table.
  3. Pass 2 at 50% thinning: adds Pass-1 non-banned T1 top-1 calls on families NOT in kept 50% donors (NEVER banned families,
     NEVER leaking removed curated labels!), and runs the exact frozen S2 KEGG_MODULE pass again.
  4. Saves compact per-seed hidden-list predictions (targets_ctx.tsv) + exact catalog reach by (tier, stratum) +
     dev-only accuracy on thinned-away dev_clean_all families.

Pre-registered plan: /mnt/data2/leechuck/tmp/gspa-v96-coord/plans/paper_p3.md
"""
from __future__ import annotations

import csv
import json
import math
import os
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

PAPER_SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared")
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
PUB_CTX = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/public/targets_ctx.tsv")
S2_FROZEN_PQ = Path("/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/s2_neighbours_process_predictions.parquet")
P3_WORK = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/p3_ladder/work")
DUCKDB = "/project/k10018/sw/bin/duckdb"

SEEDS = [101, 102, 103, 104, 105]
TIER_SQL = """
CASE
    WHEN n_genera <= 1 THEN 'SINGLE_GENUS_EXCLUDED_FROM_HEADLINE'
    WHEN agree_bin = '1' THEN 'T4_SINGLE_NEIGHBOR_GE3GEN'
    WHEN agree_bin = '5+' AND weighted_vote_frac >= 0.50 AND n_genera >= 3 THEN 'T1_5PLUS_GE50PCT_GE3GEN'
    WHEN agree_bin IN ('4', '5+') AND weighted_vote_frac >= 0.35 AND n_genera >= 2 THEN 'T2_4PLUS_GE35PCT_GE2GEN'
    WHEN (agree_bin IN ('3', '4', '5+') AND n_genera >= 2) OR (agree_bin = '2' AND weighted_vote_frac >= 0.50 AND n_genera >= 3) THEN 'T3_2TO3_GE2GEN'
    ELSE 'T4_LOW_2NEIGHBORS_GE2GEN'
END
"""


def wilson_ci(k: int, n: int) -> list[float]:
    if n <= 0:
        return [0.0, 0.0]
    z = 1.959963984540054
    p = k / n
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    hw = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return [round(max(0.0, ctr - hw), 4), round(min(1.0, ctr + hw), 4)]


def kegg_pass_sql(donor_tbl: str, out_pq: Path, tmp_dir: Path, tag: str, top_k: int = 1, n_parts: int = 4, track_p1_src: bool = False) -> str:
    """Exact frozen S2 KEGG_MODULE DuckDB pass over pre-filtered dir_edges/nb_deg (reused across passes)."""
    p1_col_agg = (
        "COUNT(DISTINCT CASE WHEN d.donor_src = 'pass1_t1' THEN e.nb END)::INTEGER AS n_pass1_t1_supporting_neighbors,"
        if track_p1_src else
        "0::INTEGER AS n_pass1_t1_supporting_neighbors,"
    )
    slice_sqls = []
    slice_pqs = []
    for part in range(n_parts):
        spq = tmp_dir / f"sl_{tag}_p{part}.parquet"
        slice_pqs.append(spq)
        slice_sqls.append(f"""
CREATE OR REPLACE TEMP TABLE dir_edges AS
SELECT fam_a AS tg, fam_b AS nb,
       GREATEST(n_genera_op60, n_genera_w3_ss) AS n_gen_edge,
       GREATEST(n_families_tax_op60, n_families_tax_w3_ss) AS n_famtax_edge,
       GREATEST(n_phyla_op60, n_phyla_w3_ss) AS n_phy_edge,
       GREATEST(n_lineages_op60, n_lineages_w3_ss) AS n_lin_edge,
       n_genera_op60, n_genera_ge10contig
FROM graph_filtered
WHERE (fam_a % {n_parts}) = {part}
UNION ALL
SELECT fam_b AS tg, fam_a AS nb,
       GREATEST(n_genera_op60, n_genera_w3_ss) AS n_gen_edge,
       GREATEST(n_families_tax_op60, n_families_tax_w3_ss) AS n_famtax_edge,
       GREATEST(n_phyla_op60, n_phyla_w3_ss) AS n_phy_edge,
       GREATEST(n_lineages_op60, n_lineages_w3_ss) AS n_lin_edge,
       n_genera_op60, n_genera_ge10contig
FROM graph_filtered
WHERE (fam_b % {n_parts}) = {part};

CREATE OR REPLACE TEMP TABLE w_edges AS
SELECT
    e.tg, e.nb, e.n_gen_edge, e.n_famtax_edge, e.n_phy_edge, e.n_lin_edge, e.n_genera_op60, e.n_genera_ge10contig,
    (ln(1.0 + e.n_gen_edge::DOUBLE) * d.idf_w * (CASE WHEN e.n_genera_op60 >= 2 THEN 1.5 ELSE 1.0 END))::DOUBLE AS edge_w
FROM dir_edges e
INNER JOIN nb_deg d ON e.nb = d.nb;

CREATE OR REPLACE TEMP TABLE tg_denom AS
SELECT
    e.tg,
    COUNT(DISTINCT e.nb)::INTEGER AS n_labeled_neighbors,
    SUM(e.edge_w)::DOUBLE AS sum_w_labeled
FROM w_edges e
INNER JOIN cur_donor_fams dk ON e.nb = dk.fam_int
WHERE e.nb != e.tg
GROUP BY e.tg;

CREATE OR REPLACE TEMP TABLE raw_votes AS
SELECT
    e.tg,
    d.statement,
    COUNT(DISTINCT e.nb)::INTEGER AS n_agreeing_neighbors,
    {p1_col_agg}
    MAX(e.n_gen_edge)::INTEGER AS n_genera,
    MAX(e.n_famtax_edge)::INTEGER AS n_families_tax,
    MAX(e.n_phy_edge)::SMALLINT AS n_phyla,
    MAX(e.n_lin_edge)::INTEGER AS n_lineages,
    MAX(e.n_genera_ge10contig)::INTEGER AS n_genera_ge10contig,
    SUM(e.edge_w)::DOUBLE AS sum_w_agree,
    list(vnb.fam_id ORDER BY e.edge_w DESC)[:5] AS supporting_neighbor_fams
FROM w_edges e
INNER JOIN {donor_tbl} d ON e.nb = d.fam_int
INNER JOIN fam_vocab vnb ON e.nb = vnb.fam_int
WHERE e.nb != e.tg
GROUP BY e.tg, d.statement
HAVING COUNT(DISTINCT e.nb) >= 2
    OR (COUNT(DISTINCT e.nb) = 1 AND MAX(e.n_gen_edge) >= 3);

COPY (
    WITH scored AS (
        SELECT
            r.tg AS fam_int,
            vtg.fam_id,
            CASE WHEN vtg.fam_id LIKE 'rak%' THEN 'R' ELSE substr(vtg.fam_id, 1, 1) END AS stratum,
            r.statement,
            r.n_agreeing_neighbors,
            r.n_pass1_t1_supporting_neighbors,
            CASE WHEN r.n_agreeing_neighbors >= 5 THEN '5+' ELSE r.n_agreeing_neighbors::VARCHAR END AS agree_bin,
            td.n_labeled_neighbors,
            r.n_genera,
            r.n_families_tax,
            r.n_phyla,
            r.n_lineages,
            r.n_genera_ge10contig,
            (r.n_genera <= 1) AS is_single_genus,
            (r.sum_w_agree / GREATEST(td.sum_w_labeled, 1e-9))::FLOAT AS weighted_vote_frac,
            (
                (r.sum_w_agree / GREATEST(td.sum_w_labeled, 1e-9))
                * ln(1.0 + r.n_agreeing_neighbors::DOUBLE)
                * ln(1.0 + r.n_genera::DOUBLE)
            )::FLOAT AS raw_rank_score,
            r.supporting_neighbor_fams
        FROM raw_votes r
        INNER JOIN tg_denom td ON r.tg = td.tg
        INNER JOIN fam_vocab vtg ON r.tg = vtg.fam_int
    ),
    ranked AS (
        SELECT
            *,
            ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY raw_rank_score DESC, n_agreeing_neighbors DESC, n_genera DESC, statement ASC)::SMALLINT AS rank_for_fam
        FROM scored
        QUALIFY ROW_NUMBER() OVER (PARTITION BY fam_id ORDER BY raw_rank_score DESC, n_agreeing_neighbors DESC, n_genera DESC, statement ASC) <= {top_k}
    )
    SELECT
        fam_int, fam_id, stratum, statement, rank_for_fam,
        n_agreeing_neighbors, n_pass1_t1_supporting_neighbors, agree_bin, n_labeled_neighbors,
        n_genera, n_families_tax, n_phyla, n_lineages, n_genera_ge10contig, is_single_genus,
        weighted_vote_frac, raw_rank_score,
        ({TIER_SQL}) AS tier,
        supporting_neighbor_fams
    FROM ranked
) TO '{spq}' (FORMAT PARQUET, COMPRESSION ZSTD);

DROP TABLE raw_votes;
DROP TABLE tg_denom;
DROP TABLE w_edges;
DROP TABLE dir_edges;
""")

    p_list_sql = "[" + ", ".join(f"'{p}'" for p in slice_pqs) + "]"
    return f"""
CREATE OR REPLACE TEMP TABLE cur_donor_fams AS SELECT DISTINCT fam_int FROM {donor_tbl};
{"".join(slice_sqls)}
COPY (SELECT * FROM read_parquet({p_list_sql})) TO '{out_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
DROP TABLE cur_donor_fams;
"""


def run_zero_drift_gate(shm_dir: Path, ddb_tmp: Path) -> dict:
    print("=== [W3 GATE] Running Mandatory Zero-Drift Gate (0% thinning vs frozen S2 real KEGG_MODULE) ===", flush=True)
    t0 = time.time()
    p_rebuilt = shm_dir / "rebuilt_0pct.parquet"
    gate_tsv = shm_dir / "gate_audit.tsv"
    ref0_hid_pq = P3_WORK / "ref0_hidden_preds.parquet"
    ref0_reach_tsv = shm_dir / "ref0_reach.tsv"

    sql = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{CTX_REFS}/fam_vocab_all_multi.parquet');
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/banlist_all_165902.parquet');
CREATE TEMP TABLE targets_ctx AS SELECT fam_id, part, stratum FROM read_csv('{PUB_CTX}', delim='\t', header=true);

CREATE TEMP TABLE graph_filtered AS
SELECT fam_a, fam_b, n_genera_op60, n_genera_w3_ss, n_families_tax_op60, n_families_tax_w3_ss,
       n_phyla_op60, n_phyla_w3_ss, n_lineages_op60, n_lineages_w3_ss, n_genera_ge10contig
FROM read_parquet('{PAPER_SHARED}/neighbour_graph_3arm_real.parquet')
WHERE n_lineages_op60 >= 2 OR (n_genera_w3_ss >= 2 AND n_phyla_w3_ss >= 2);

CREATE TEMP TABLE nb_deg AS
SELECT nb, (1.0 / ln(2.718281828 + COUNT(*)::DOUBLE))::DOUBLE AS idf_w
FROM (SELECT fam_b AS nb FROM graph_filtered UNION ALL SELECT fam_a AS nb FROM graph_filtered)
GROUP BY nb;

CREATE TEMP TABLE donors_full AS
SELECT d.fam_int, d.statement
FROM read_parquet('{PAPER_SHARED}/donor_labels_kegg_mod.parquet') d
WHERE d.fam_id NOT IN (SELECT fam_id FROM ban_all);

{kegg_pass_sql('donors_full', p_rebuilt, shm_dir, 'gate0', top_k=5, n_parts=4, track_p1_src=False)}

CREATE TEMP TABLE frozen_s2 AS
SELECT fam_id, rank_for_fam, statement, tier, n_agreeing_neighbors, n_genera
FROM read_parquet('{S2_FROZEN_PQ}')
WHERE arm = 'real' AND statement_kind = 'KEGG_MODULE';

CREATE TEMP TABLE reb_s2 AS
SELECT fam_id, rank_for_fam, statement, tier, n_agreeing_neighbors, n_genera
FROM read_parquet('{p_rebuilt}');

COPY (
    SELECT 'frozen_rows' AS k, COUNT(*)::BIGINT AS v FROM frozen_s2
    UNION ALL SELECT 'rebuilt_rows', COUNT(*)::BIGINT FROM reb_s2
    UNION ALL SELECT 'frozen_t1_r1', COUNT(*)::BIGINT FROM frozen_s2 WHERE rank_for_fam = 1 AND tier = 'T1_5PLUS_GE50PCT_GE3GEN'
    UNION ALL SELECT 'rebuilt_t1_r1', COUNT(*)::BIGINT FROM reb_s2 WHERE rank_for_fam = 1 AND tier = 'T1_5PLUS_GE50PCT_GE3GEN'
    UNION ALL SELECT 'frozen_t2_r1', COUNT(*)::BIGINT FROM frozen_s2 WHERE rank_for_fam = 1 AND tier = 'T2_4PLUS_GE35PCT_GE2GEN'
    UNION ALL SELECT 'rebuilt_t2_r1', COUNT(*)::BIGINT FROM reb_s2 WHERE rank_for_fam = 1 AND tier = 'T2_4PLUS_GE35PCT_GE2GEN'
    UNION ALL SELECT 'in_frozen_not_rebuilt', COUNT(*)::BIGINT FROM (SELECT * FROM frozen_s2 EXCEPT SELECT * FROM reb_s2)
    UNION ALL SELECT 'in_rebuilt_not_frozen', COUNT(*)::BIGINT FROM (SELECT * FROM reb_s2 EXCEPT SELECT * FROM frozen_s2)
) TO '{gate_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT
        0::SMALLINT AS removed_pct,
        0::INTEGER AS seed,
        1::SMALLINT AS pass_num,
        r.fam_id, r.stratum, t.part AS target_part,
        r.statement, r.tier,
        r.n_agreeing_neighbors, r.n_labeled_neighbors,
        r.weighted_vote_frac, r.n_genera, r.n_families_tax, r.n_phyla, r.n_lineages,
        r.is_single_genus, r.supporting_neighbor_fams
    FROM read_parquet('{p_rebuilt}') r
    INNER JOIN targets_ctx t ON r.fam_id = t.fam_id
    WHERE r.rank_for_fam = 1
    ORDER BY r.fam_id
) TO '{ref0_hid_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT
        r.tier, r.stratum,
        COUNT(*)::BIGINT AS n_all_incl_hidden,
        COUNT(*) FILTER (WHERE b.fam_id IS NULL)::BIGINT AS n_catalog_excl_ban
    FROM read_parquet('{p_rebuilt}') r
    LEFT JOIN ban_all b ON r.fam_id = b.fam_id
    WHERE r.rank_for_fam = 1
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{ref0_reach_tsv}' (HEADER true, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
    gate = {r["k"]: int(r["v"]) for r in csv.DictReader(open(gate_tsv), delimiter="\t")}
    print(f"  Zero-Drift Gate metrics ({time.time()-t0:.1f}s): {json.dumps(gate)}", flush=True)
    assert gate["frozen_rows"] == gate["rebuilt_rows"] == 2864706, f"Row mismatch: {gate}"
    assert gate["frozen_t1_r1"] == gate["rebuilt_t1_r1"] == 105564, f"T1 mismatch: {gate}"
    assert gate["frozen_t2_r1"] == gate["rebuilt_t2_r1"] == 71876, f"T2 mismatch: {gate}"
    assert gate["in_frozen_not_rebuilt"] == 0 and gate["in_rebuilt_not_frozen"] == 0, f"DRIFT DETECTED: {gate}"

    reach_rows = list(csv.DictReader(open(ref0_reach_tsv), delimiter="\t"))
    res = {"zero_drift_gate_passed": True, "metrics": gate, "reach_0pct": reach_rows, "wall_seconds": round(time.time() - t0, 2)}
    with open(P3_WORK / "ref0_gate_and_summary.json", "w") as f:
        json.dump(res, f, indent=2)
    p_rebuilt.unlink(missing_ok=True)
    for f in shm_dir.glob("sl_gate0_p*.parquet"):
        f.unlink(missing_ok=True)
    return res


def run_seed(seed: int, shm_dir: Path, ddb_tmp: Path) -> None:
    t0 = time.time()
    out_dir = P3_WORK / f"thin_s{seed}"
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"=== [W3 THIN] Starting seed={seed} (removed=50%, 75%, 90% + Pass-2 at 50%) ===", flush=True)

    thin_hid_pqs = []
    p2_50_hid_pq = out_dir / f"hidden_preds_p2_thin50_s{seed}.parquet"
    reach_tsvs = []
    dev_tsvs = []
    donor_stat_tsvs = []

    pass_blocks = []
    for rem_pct in (50, 75, 90):
        keep_bp = (100 - rem_pct) * 100  # basis points out of 10000
        tag = f"r{rem_pct}"
        out_p1 = shm_dir / f"p1_{tag}.parquet"
        hid_p1 = shm_dir / f"hid_{tag}.parquet"
        rch_p1 = shm_dir / f"rch_{tag}.tsv"
        dev_p1 = shm_dir / f"dev_{tag}.tsv"
        dst_p1 = shm_dir / f"dstat_{tag}.tsv"
        thin_hid_pqs.append(hid_p1)
        reach_tsvs.append((rem_pct, 1, "all", rch_p1))
        dev_tsvs.append((rem_pct, 1, "all", dev_p1))
        donor_stat_tsvs.append((rem_pct, 1, dst_p1))

        pass_blocks.append(f"""
CREATE OR REPLACE TEMP TABLE kept_fams_{tag} AS
SELECT fam_int
FROM all_donor_fams
WHERE (hash(fam_int, {seed}::BIGINT) % 10000) < {keep_bp};

CREATE OR REPLACE TEMP TABLE donors_{tag} AS
SELECT d.fam_int, d.statement
FROM donors_full d
INNER JOIN kept_fams_{tag} k ON d.fam_int = k.fam_int;

COPY (
    SELECT
        (SELECT COUNT(*) FROM all_donor_fams)::BIGINT AS total_donor_fams,
        (SELECT COUNT(*) FROM kept_fams_{tag})::BIGINT AS kept_donor_fams,
        (SELECT COUNT(*) FROM donors_{tag})::BIGINT AS kept_donor_rows
) TO '{dst_p1}' (HEADER true, DELIMITER '\t');

{kegg_pass_sql(f'donors_{tag}', out_p1, shm_dir, tag, top_k=1, n_parts=4, track_p1_src=False)}

COPY (
    SELECT
        {rem_pct}::SMALLINT AS removed_pct,
        {seed}::INTEGER AS seed,
        1::SMALLINT AS pass_num,
        r.fam_id, r.stratum, t.part AS target_part,
        r.statement, r.tier,
        r.n_agreeing_neighbors, r.n_labeled_neighbors,
        r.weighted_vote_frac, r.n_genera, r.n_families_tax, r.n_phyla, r.n_lineages,
        r.is_single_genus, r.supporting_neighbor_fams
    FROM read_parquet('{out_p1}') r
    INNER JOIN targets_ctx t ON r.fam_id = t.fam_id
    WHERE r.rank_for_fam = 1
    ORDER BY r.fam_id
) TO '{hid_p1}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT
        r.tier, r.stratum,
        COUNT(*)::BIGINT AS n_all_incl_hidden,
        COUNT(*) FILTER (WHERE b.fam_id IS NULL)::BIGINT AS n_catalog_excl_ban
    FROM read_parquet('{out_p1}') r
    LEFT JOIN ban_all b ON r.fam_id = b.fam_id
    WHERE r.rank_for_fam = 1
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{rch_p1}' (HEADER true, DELIMITER '\t');

-- Dev-only thinned-away accuracy: dev_clean_all families that HAD a curated KEGG module, were REMOVED in this seed, and got a call!
COPY (
    WITH removed_dev AS (
        SELECT dm.fam_int, dc.fam_id, dc.stratum, dc.dev_fold, dc.in_ctx_dev
        FROM (SELECT DISTINCT fam_int FROM donors_full) dm
        INNER JOIN dev_clean_int dc ON dm.fam_int = dc.fam_int
        LEFT JOIN kept_fams_{tag} k ON dm.fam_int = k.fam_int
        WHERE k.fam_int IS NULL
    ),
    scored_dev AS (
        SELECT
            rd.fam_id, rd.stratum, rd.dev_fold, rd.in_ctx_dev,
            r.tier,
            (EXISTS (
                SELECT 1 FROM donors_full tf
                WHERE tf.fam_int = rd.fam_int AND tf.statement = r.statement
            ))::INTEGER AS is_right
        FROM read_parquet('{out_p1}') r
        INNER JOIN removed_dev rd ON r.fam_int = rd.fam_int
        WHERE r.rank_for_fam = 1
    )
    SELECT
        tier, stratum,
        COUNT(*)::BIGINT AS n_called,
        SUM(is_right)::BIGINT AS n_right,
        COUNT(*) FILTER (WHERE in_ctx_dev)::BIGINT AS n_ctx_dev,
        COALESCE(SUM(is_right) FILTER (WHERE in_ctx_dev), 0)::BIGINT AS n_ctx_dev_right
    FROM scored_dev
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{dev_p1}' (HEADER true, DELIMITER '\t');
""")

        if rem_pct == 50:
            out_p2 = shm_dir / "p2_r50.parquet"
            rch_p2_all = shm_dir / "rch_p2_r50_all.tsv"
            rch_p2_only = shm_dir / "rch_p2_r50_only.tsv"
            dev_p2_all = shm_dir / "dev_p2_r50_all.tsv"
            dev_p2_only = shm_dir / "dev_p2_r50_only.tsv"
            dst_p2 = shm_dir / "dstat_p2_r50.tsv"
            reach_tsvs.append((50, 2, "all", rch_p2_all))
            reach_tsvs.append((50, 2, "pass2_only", rch_p2_only))
            dev_tsvs.append((50, 2, "all", dev_p2_all))
            dev_tsvs.append((50, 2, "pass2_only", dev_p2_only))
            donor_stat_tsvs.append((50, 2, dst_p2))

            pass_blocks.append(f"""
-- PASS 2 AT 50% THINNING: add non-banned Pass-1 T1 top-1 calls on families NOT in kept 50% donors!
-- NEVER includes ban_all; thinned-away families enter ONLY with their Pass-1 PREDICTED module, NEVER true removed label!
CREATE OR REPLACE TEMP TABLE p1_r50_new_t1 AS
SELECT r.fam_int, r.statement, 'pass1_t1' AS donor_src
FROM read_parquet('{out_p1}') r
LEFT JOIN ban_all b ON r.fam_id = b.fam_id
LEFT JOIN kept_fams_r50 k ON r.fam_int = k.fam_int
WHERE r.rank_for_fam = 1
  AND r.tier = 'T1_5PLUS_GE50PCT_GE3GEN'
  AND b.fam_id IS NULL
  AND k.fam_int IS NULL;

CREATE OR REPLACE TEMP TABLE donors_p2_r50 AS
SELECT fam_int, statement, 'curated_kept50' AS donor_src FROM donors_r50
UNION ALL
SELECT fam_int, statement, donor_src FROM p1_r50_new_t1;

COPY (
    SELECT
        (SELECT COUNT(DISTINCT fam_int) FROM donors_r50)::BIGINT AS curated_kept50_fams,
        (SELECT COUNT(DISTINCT fam_int) FROM p1_r50_new_t1)::BIGINT AS added_p1_t1_fams,
        (SELECT COUNT(*) FROM p1_r50_new_t1 p INNER JOIN fam_vocab v ON p.fam_int = v.fam_int INNER JOIN ban_all b ON v.fam_id = b.fam_id)::BIGINT AS banned_leaks_ASSERT0
) TO '{dst_p2}' (HEADER true, DELIMITER '\t');

{kegg_pass_sql('donors_p2_r50', out_p2, shm_dir, 'p2r50', top_k=1, n_parts=4, track_p1_src=True)}

CREATE OR REPLACE TEMP TABLE p2_r50_joined AS
SELECT
    p2.*,
    p1.tier AS pass1_tier,
    p1.statement AS pass1_statement,
    (p1.tier IS NULL OR p1.tier NOT IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')) AS is_pass2_only
FROM read_parquet('{out_p2}') p2
LEFT JOIN (
    SELECT fam_int, tier, statement FROM read_parquet('{out_p1}') WHERE rank_for_fam = 1
) p1 ON p2.fam_int = p1.fam_int
WHERE p2.rank_for_fam = 1;

COPY (
    SELECT
        50::SMALLINT AS removed_pct,
        {seed}::INTEGER AS seed,
        2::SMALLINT AS pass_num,
        r.fam_id, r.stratum, t.part AS target_part,
        r.statement, r.tier AS pass2_tier, r.pass1_tier, r.is_pass2_only,
        r.n_agreeing_neighbors, r.n_pass1_t1_supporting_neighbors, r.n_labeled_neighbors,
        r.weighted_vote_frac, r.n_genera, r.n_families_tax, r.n_phyla, r.n_lineages,
        r.is_single_genus, r.supporting_neighbor_fams
    FROM p2_r50_joined r
    INNER JOIN targets_ctx t ON r.fam_id = t.fam_id
    ORDER BY r.fam_id
) TO '{p2_50_hid_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT
        r.tier, r.stratum,
        COUNT(*)::BIGINT AS n_all_incl_hidden,
        COUNT(*) FILTER (WHERE b.fam_id IS NULL)::BIGINT AS n_catalog_excl_ban
    FROM p2_r50_joined r
    LEFT JOIN ban_all b ON r.fam_id = b.fam_id
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{rch_p2_all}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT
        r.tier, r.stratum,
        COUNT(*)::BIGINT AS n_all_incl_hidden,
        COUNT(*) FILTER (WHERE b.fam_id IS NULL)::BIGINT AS n_catalog_excl_ban
    FROM p2_r50_joined r
    LEFT JOIN ban_all b ON r.fam_id = b.fam_id
    WHERE r.is_pass2_only
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{rch_p2_only}' (HEADER true, DELIMITER '\t');

COPY (
    WITH removed_dev AS (
        SELECT dm.fam_int, dc.fam_id, dc.stratum, dc.dev_fold, dc.in_ctx_dev
        FROM (SELECT DISTINCT fam_int FROM donors_full) dm
        INNER JOIN dev_clean_int dc ON dm.fam_int = dc.fam_int
        LEFT JOIN kept_fams_r50 k ON dm.fam_int = k.fam_int
        WHERE k.fam_int IS NULL
    ),
    scored_dev AS (
        SELECT
            rd.fam_id, rd.stratum, rd.in_ctx_dev, r.tier, r.is_pass2_only,
            (EXISTS (
                SELECT 1 FROM donors_full tf
                WHERE tf.fam_int = rd.fam_int AND tf.statement = r.statement
            ))::INTEGER AS is_right
        FROM p2_r50_joined r
        INNER JOIN removed_dev rd ON r.fam_int = rd.fam_int
    )
    SELECT
        tier, stratum,
        COUNT(*)::BIGINT AS n_called,
        SUM(is_right)::BIGINT AS n_right,
        COUNT(*) FILTER (WHERE in_ctx_dev)::BIGINT AS n_ctx_dev,
        COALESCE(SUM(is_right) FILTER (WHERE in_ctx_dev), 0)::BIGINT AS n_ctx_dev_right
    FROM scored_dev
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{dev_p2_all}' (HEADER true, DELIMITER '\t');

COPY (
    WITH removed_dev AS (
        SELECT dm.fam_int, dc.fam_id, dc.stratum, dc.dev_fold, dc.in_ctx_dev
        FROM (SELECT DISTINCT fam_int FROM donors_full) dm
        INNER JOIN dev_clean_int dc ON dm.fam_int = dc.fam_int
        LEFT JOIN kept_fams_r50 k ON dm.fam_int = k.fam_int
        WHERE k.fam_int IS NULL
    ),
    scored_dev AS (
        SELECT
            rd.fam_id, rd.stratum, rd.in_ctx_dev, r.tier,
            (EXISTS (
                SELECT 1 FROM donors_full tf
                WHERE tf.fam_int = rd.fam_int AND tf.statement = r.statement
            ))::INTEGER AS is_right
        FROM p2_r50_joined r
        INNER JOIN removed_dev rd ON r.fam_int = rd.fam_int
        WHERE r.is_pass2_only
    )
    SELECT
        tier, stratum,
        COUNT(*)::BIGINT AS n_called,
        SUM(is_right)::BIGINT AS n_right,
        COUNT(*) FILTER (WHERE in_ctx_dev)::BIGINT AS n_ctx_dev,
        COALESCE(SUM(is_right) FILTER (WHERE in_ctx_dev), 0)::BIGINT AS n_ctx_dev_right
    FROM scored_dev
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{dev_p2_only}' (HEADER true, DELIMITER '\t');

DROP TABLE p2_r50_joined;
DROP TABLE donors_p2_r50;
DROP TABLE p1_r50_new_t1;
""")

        pass_blocks.append(f"DROP TABLE donors_{tag};\nDROP TABLE kept_fams_{tag};\n")

    hid_list_sql = "[" + ", ".join(f"'{p}'" for p in thin_hid_pqs) + "]"
    out_thin_hid = out_dir / f"hidden_preds_thin_s{seed}.parquet"

    sql = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{CTX_REFS}/fam_vocab_all_multi.parquet');
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/banlist_all_165902.parquet');
CREATE TEMP TABLE targets_ctx AS SELECT fam_id, part, stratum FROM read_csv('{PUB_CTX}', delim='\t', header=true);
CREATE TEMP TABLE dev_clean_int AS
SELECT v.fam_int, d.fam_id, d.stratum, d.dev_fold, d.in_ctx_dev
FROM read_parquet('{CTX_REFS}/dev_clean_all.parquet') d
INNER JOIN fam_vocab v ON d.fam_id = v.fam_id;

CREATE TEMP TABLE graph_filtered AS
SELECT fam_a, fam_b, n_genera_op60, n_genera_w3_ss, n_families_tax_op60, n_families_tax_w3_ss,
       n_phyla_op60, n_phyla_w3_ss, n_lineages_op60, n_lineages_w3_ss, n_genera_ge10contig
FROM read_parquet('{PAPER_SHARED}/neighbour_graph_3arm_real.parquet')
WHERE n_lineages_op60 >= 2 OR (n_genera_w3_ss >= 2 AND n_phyla_w3_ss >= 2);

CREATE TEMP TABLE nb_deg AS
SELECT nb, (1.0 / ln(2.718281828 + COUNT(*)::DOUBLE))::DOUBLE AS idf_w
FROM (SELECT fam_b AS nb FROM graph_filtered UNION ALL SELECT fam_a AS nb FROM graph_filtered)
GROUP BY nb;

CREATE TEMP TABLE donors_full AS
SELECT d.fam_int, d.statement
FROM read_parquet('{PAPER_SHARED}/donor_labels_kegg_mod.parquet') d
WHERE d.fam_id NOT IN (SELECT fam_id FROM ban_all);

CREATE TEMP TABLE all_donor_fams AS SELECT DISTINCT fam_int FROM donors_full;

{"".join(pass_blocks)}

COPY (SELECT * FROM read_parquet({hid_list_sql}) ORDER BY removed_pct, fam_id)
  TO '{out_thin_hid}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

    # Collect stats and assert 0 banned leaks in Pass-2 50%-thinned donors!
    donor_stats = {}
    for rem_pct, pnum, p in donor_stat_tsvs:
        row = next(csv.DictReader(open(p), delimiter="\t"))
        parsed = {k: int(v) for k, v in row.items()}
        if "banned_leaks_ASSERT0" in parsed:
            assert parsed["banned_leaks_ASSERT0"] == 0, f"FATAL BANNED LEAK: {parsed}"
        donor_stats[f"rem{rem_pct}_p{pnum}"] = parsed

    reach_records = []
    for rem_pct, pnum, subset, p in reach_tsvs:
        for r in csv.DictReader(open(p), delimiter="\t"):
            reach_records.append({
                "removed_pct": rem_pct, "seed": seed, "pass_num": pnum, "subset": subset,
                "tier": r["tier"], "stratum": r["stratum"],
                "n_all_incl_hidden": int(r["n_all_incl_hidden"]),
                "n_catalog_excl_ban": int(r["n_catalog_excl_ban"]),
            })

    dev_records = []
    for rem_pct, pnum, subset, p in dev_tsvs:
        for r in csv.DictReader(open(p), delimiter="\t"):
            nc, nr = int(r["n_called"]), int(r["n_right"])
            ncx, ncxr = int(r["n_ctx_dev"]), int(r["n_ctx_dev_right"])
            dev_records.append({
                "removed_pct": rem_pct, "seed": seed, "pass_num": pnum, "subset": subset,
                "tier": r["tier"], "stratum": r["stratum"],
                "dev_thinned_away_n": nc, "dev_thinned_away_right": nr,
                "dev_thinned_away_acc": round(nr / nc, 4) if nc else None,
                "dev_thinned_away_ci95": wilson_ci(nr, nc),
                "ctx_dev_thinned_away_n": ncx, "ctx_dev_thinned_away_right": ncxr,
            })

    summary = {
        "seed": seed,
        "wall_seconds": round(time.time() - t0, 2),
        "donor_stats": donor_stats,
        "reach_records": reach_records,
        "dev_thinned_away_records": dev_records,
        "hidden_preds_thin_rows": pq.read_metadata(out_thin_hid).num_rows,
        "hidden_preds_p2_thin50_rows": pq.read_metadata(p2_50_hid_pq).num_rows,
    }
    with open(out_dir / f"catalog_summary_s{seed}.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"=== DONE seed={seed} in {summary['wall_seconds']}s (donor_stats={json.dumps(donor_stats)}) ===", flush=True)


def main() -> None:
    task_id = int(sys.argv[1])
    assert 0 <= task_id < len(SEEDS), f"Invalid task_id: {task_id}"
    seed = SEEDS[task_id]
    P3_WORK.mkdir(parents=True, exist_ok=True)
    shm_dir = Path(f"/dev/shm/p3_thin_s{seed}_{os.getpid()}")
    ddb_tmp = shm_dir / "ddb"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    try:
        if task_id == 0:
            run_zero_drift_gate(shm_dir, ddb_tmp)
        run_seed(seed, shm_dir, ddb_tmp)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
