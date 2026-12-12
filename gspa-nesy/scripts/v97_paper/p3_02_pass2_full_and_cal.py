#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Stream W3 Step 02: Full-Label Pass 2 (4 Arms) + 5-Fold Dev-Masked Calibration.

1. Runs 5-fold dev-masked Pass-1 -> Pass-2 calibration on dev_clean_all (preventing D -> Y -> D 2-hop echo:
   each fold k of dev_clean_all is completely masked out of Pass-1 donors AND Pass-1->Pass-2 T1 seeding,
   identically to hidden families!). Fits per-stratum stated_error_dev strictly on dev_train, verifies on dev_val.
2. Runs exact full-label Pass 2 (exact frozen S2 KEGG_MODULE code unchanged) across ALL FOUR arms:
   - real (neighbour_graph_3arm_real + donors_full -> + Pass-1 non-banned T1 on unlabelled fams)
   - contig_scrambled (neighbour_graph_3arm_contig_scrambled + same 2-pass rule)
   - genome_scrambled (neighbour_graph_3arm_genome_scrambled + same 2-pass rule)
   - label_permuted (real graph + KEGG_MODULE donors permuted within n_genera deciles + same 2-pass rule)
3. Asserts 0 banned families enter ANY Pass-1 or Pass-2 donor pool across all 4 arms.
4. Writes work/p3_pass2_full_predictions.parquet and work/p3_pass2_audit.json (incl. naive vs fold-masked dev comparison).

Pre-registered plan: /mnt/data2/leechuck/tmp/gspa-v96-coord/plans/paper_p3.md
"""
from __future__ import annotations

import csv
import json
import math
import os
import shutil
import subprocess
import time
from collections import defaultdict
from pathlib import Path

import pyarrow.parquet as pq

PAPER_SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared")
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
PUB_CTX = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context/public/targets_ctx.tsv")
P3_WORK = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/p3_ladder/work")
DUCKDB = "/project/k10018/sw/bin/duckdb"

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


def run_5fold_dev_masked_calibration(shm_dir: Path, ddb_tmp: Path) -> tuple[Path, Path, dict]:
    print("=== [W3 P2 1/3] Running 5-fold dev-masked Pass-1 -> Pass-2 calibration (ZERO D->Y->D echo!) ===", flush=True)
    t0 = time.time()
    fold_eval_pqs = []
    fold_blocks = []
    for k in range(5):
        p1_k = shm_dir / f"cal_p1_f{k}.parquet"
        p2_k = shm_dir / f"cal_p2_f{k}.parquet"
        ev_k = shm_dir / f"cal_ev_f{k}.parquet"
        fold_eval_pqs.append(ev_k)
        fold_blocks.append(f"""
CREATE OR REPLACE TEMP TABLE masked_k AS SELECT fam_int FROM dev_folds WHERE mask_fold = {k};
CREATE OR REPLACE TEMP TABLE donors_p1_k AS
SELECT d.fam_int, d.statement, 'curated' AS donor_src
FROM donors_full d
LEFT JOIN masked_k m ON d.fam_int = m.fam_int
WHERE m.fam_int IS NULL;

{kegg_pass_sql('donors_p1_k', p1_k, shm_dir, f'cp1f{k}', top_k=1, n_parts=4, track_p1_src=False)}

CREATE OR REPLACE TEMP TABLE p1_new_t1_k AS
SELECT r.fam_int, r.statement, 'pass1_t1' AS donor_src
FROM read_parquet('{p1_k}') r
LEFT JOIN ban_all b ON r.fam_id = b.fam_id
LEFT JOIN masked_k m ON r.fam_int = m.fam_int
LEFT JOIN (SELECT DISTINCT fam_int FROM donors_p1_k) d1 ON r.fam_int = d1.fam_int
WHERE r.rank_for_fam = 1
  AND r.tier = 'T1_5PLUS_GE50PCT_GE3GEN'
  AND b.fam_id IS NULL
  AND m.fam_int IS NULL
  AND d1.fam_int IS NULL;

CREATE OR REPLACE TEMP TABLE donors_p2_k AS
SELECT fam_int, statement, donor_src FROM donors_p1_k
UNION ALL
SELECT fam_int, statement, donor_src FROM p1_new_t1_k;

{kegg_pass_sql('donors_p2_k', p2_k, shm_dir, f'cp2f{k}', top_k=1, n_parts=4, track_p1_src=True)}

COPY (
    SELECT
        {k}::TINYINT AS mask_fold,
        df.fam_id, df.stratum, df.dev_fold, df.in_ctx_dev,
        p2.statement, p2.tier AS pass2_tier, p1.tier AS pass1_tier,
        (p1.tier IS NULL OR p1.tier NOT IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')) AS is_pass2_only,
        (p1.tier = 'T2_4PLUS_GE35PCT_GE2GEN' AND p2.tier = 'T1_5PLUS_GE50PCT_GE3GEN') AS is_upgraded_t2_to_t1,
        p2.n_pass1_t1_supporting_neighbors,
        (EXISTS (
            SELECT 1 FROM donors_full tf
            WHERE tf.fam_int = df.fam_int AND tf.statement = p2.statement
        ))::INTEGER AS is_right
    FROM read_parquet('{p2_k}') p2
    INNER JOIN dev_folds df ON p2.fam_int = df.fam_int AND df.mask_fold = {k}
    INNER JOIN (SELECT DISTINCT fam_int FROM donors_full) has_truth ON df.fam_int = has_truth.fam_int
    LEFT JOIN (SELECT fam_int, tier FROM read_parquet('{p1_k}') WHERE rank_for_fam = 1) p1 ON p2.fam_int = p1.fam_int
    WHERE p2.rank_for_fam = 1
) TO '{ev_k}' (FORMAT PARQUET, COMPRESSION ZSTD);

DROP TABLE donors_p2_k;
DROP TABLE p1_new_t1_k;
DROP TABLE donors_p1_k;
DROP TABLE masked_k;
""")

    ev_list_sql = "[" + ", ".join(f"'{p}'" for p in fold_eval_pqs) + "]"
    cal_eval_pq = P3_WORK / "p3_pass2_5fold_dev_masked_eval.parquet"
    sql = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{CTX_REFS}/fam_vocab_all_multi.parquet');
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/banlist_all_165902.parquet');
CREATE TEMP TABLE dev_folds AS
SELECT
    v.fam_int, d.fam_id, d.stratum, d.dev_fold, d.in_ctx_dev,
    (hash(d.fam_id, 2026121203::BIGINT) % 5)::TINYINT AS mask_fold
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

{"".join(fold_blocks)}

COPY (SELECT * FROM read_parquet({ev_list_sql}) ORDER BY fam_id)
  TO '{cal_eval_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
    for k in range(5):
        for pat in (f"cal_p1_f{k}.parquet", f"cal_p2_f{k}.parquet", f"cal_ev_f{k}.parquet", f"sl_cp1f{k}_p*.parquet", f"sl_cp2f{k}_p*.parquet"):
            for fp in shm_dir.glob(pat):
                fp.unlink(missing_ok=True)

    # Fit per-stratum stated_error_dev strictly on dev_train, verify on dev_val!
    dt = pq.read_table(cal_eval_pq)
    tr_pool: dict[tuple[bool, str], list[int]] = defaultdict(lambda: [0, 0])
    va_pool: dict[tuple[bool, str], list[int]] = defaultdict(lambda: [0, 0])
    tr_strat: dict[tuple[bool, str, str], list[int]] = defaultdict(lambda: [0, 0])
    va_strat: dict[tuple[bool, str, str], list[int]] = defaultdict(lambda: [0, 0])
    ctx_strat: dict[tuple[bool, str, str], list[int]] = defaultdict(lambda: [0, 0])
    up_stats: dict[str, list[int]] = defaultdict(lambda: [0, 0])

    for st, fl, ic, tr, ip2, iup, ir in zip(
        dt["stratum"].to_pylist(), dt["dev_fold"].to_pylist(), dt["in_ctx_dev"].to_pylist(),
        dt["pass2_tier"].to_pylist(), dt["is_pass2_only"].to_pylist(),
        dt["is_upgraded_t2_to_t1"].to_pylist(), dt["is_right"].to_pylist(),
    ):
        ip2_b = bool(ip2)
        ir_i = int(ir)
        if bool(iup):
            up_stats[st][0] += ir_i
            up_stats[st][1] += 1
            up_stats["ALL"][0] += ir_i
            up_stats["ALL"][1] += 1
        if bool(ic):
            ctx_strat[(ip2_b, st, tr)][0] += ir_i
            ctx_strat[(ip2_b, st, tr)][1] += 1
        if fl == "dev_train":
            tr_pool[(ip2_b, tr)][0] += ir_i
            tr_pool[(ip2_b, tr)][1] += 1
            tr_strat[(ip2_b, st, tr)][0] += ir_i
            tr_strat[(ip2_b, st, tr)][1] += 1
        else:
            va_pool[(ip2_b, tr)][0] += ir_i
            va_pool[(ip2_b, tr)][1] += 1
            va_strat[(ip2_b, st, tr)][0] += ir_i
            va_strat[(ip2_b, st, tr)][1] += 1

    pooled_rows = []
    pooled_map: dict[tuple[bool, str], tuple[float, float]] = {}
    pooled_summary = {}
    for (ip2_b, tr), (r_tr, n_tr) in sorted(tr_pool.items()):
        err_tr = round((n_tr - r_tr + 1.0) / (n_tr + 2.0), 4)
        sc_tr = round(1.0 - err_tr, 4)
        pooled_map[(ip2_b, tr)] = (sc_tr, err_tr)
        r_va, n_va = va_pool.get((ip2_b, tr), [0, 0])
        pooled_rows.append((str(ip2_b).lower(), tr, sc_tr, err_tr))
        pooled_summary[f"pass2_only={ip2_b}|{tr}"] = {
            "dev_train_right": r_tr, "dev_train_n": n_tr,
            "stated_error_dev_pooled": err_tr,
            "dev_val_right": r_va, "dev_val_n": n_va,
            "dev_val_acc": round(r_va / n_va, 4) if n_va else None,
            "dev_val_ci95": wilson_ci(r_va, n_va),
            "dev_both_right": r_tr + r_va, "dev_both_n": n_tr + n_va,
            "dev_both_acc": round((r_tr + r_va) / (n_tr + n_va), 4) if (n_tr + n_va) else None,
        }

    strat_rows = []
    strat_summary = {}
    for (ip2_b, tr), (sc_p, err_p) in sorted(pooled_map.items()):
        for st in ("E", "F", "G", "P", "R"):
            r_tr, n_tr = tr_strat.get((ip2_b, st, tr), [0, 0])
            r_va, n_va = va_strat.get((ip2_b, st, tr), [0, 0])
            r_cx, n_cx = ctx_strat.get((ip2_b, st, tr), [0, 0])
            if n_tr >= 20:
                err_s = round((n_tr - r_tr + 1.0) / (n_tr + 2.0), 4)
                sc_s = round(1.0 - err_s, 4)
                fb = False
            else:
                err_s, sc_s = err_p, sc_p
                fb = True
            strat_rows.append((str(ip2_b).lower(), st, tr, sc_s, err_s))
            if n_tr + n_va > 0:
                strat_summary[f"pass2_only={ip2_b}|{st}|{tr}"] = {
                    "dev_train_right": r_tr, "dev_train_n": n_tr,
                    "dev_val_right": r_va, "dev_val_n": n_va,
                    "dev_both_right": r_tr + r_va, "dev_both_n": n_tr + n_va,
                    "dev_both_acc": round((r_tr + r_va) / (n_tr + n_va), 4),
                    "stated_error_dev_used": err_s,
                    "used_pooled_fallback": fb,
                    "ctx_dev_right": r_cx, "ctx_dev_n": n_cx,
                    "ctx_dev_acc": round(r_cx / n_cx, 4) if n_cx else None,
                }

    cal_strat_tsv = shm_dir / "p2_cal_strat.tsv"
    cal_pool_tsv = shm_dir / "p2_cal_pool.tsv"
    with open(cal_strat_tsv, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["is_pass2_only", "stratum", "tier", "score", "stated_error_dev"])
        w.writerows(strat_rows)
    with open(cal_pool_tsv, "wt", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["is_pass2_only", "tier", "score", "stated_error_dev"])
        w.writerows(pooled_rows)

    cal_info = {
        "wall_seconds": round(time.time() - t0, 2),
        "total_dev_rows_evaluated_5fold_masked": dt.num_rows,
        "pooled_summary": pooled_summary,
        "per_stratum_summary": strat_summary,
        "upgraded_t2_to_t1_dev_masked": {
            st: {"right": r, "n": n, "acc": round(r / n, 4) if n else None, "ci95": wilson_ci(r, n)}
            for st, (r, n) in sorted(up_stats.items())
        },
    }
    print(f"  Completed 5-fold dev-masked calibration in {cal_info['wall_seconds']}s ({dt.num_rows:,} eval rows)", flush=True)
    return cal_strat_tsv, cal_pool_tsv, cal_info


def run_4arm_pass2(cal_strat_tsv: Path, cal_pool_tsv: Path, shm_dir: Path, ddb_tmp: Path) -> dict:
    print("=== [W3 P2 2/3] Running Full-Label Pass 2 across ALL FOUR arms (real + 3 controls) ===", flush=True)
    t0 = time.time()
    arm_specs = [
        ("real", PAPER_SHARED / "neighbour_graph_3arm_real.parquet", False),
        ("contig_scrambled", PAPER_SHARED / "neighbour_graph_3arm_contig_scrambled.parquet", False),
        ("genome_scrambled", PAPER_SHARED / "neighbour_graph_3arm_genome_scrambled.parquet", False),
        ("label_permuted", PAPER_SHARED / "neighbour_graph_3arm_real.parquet", True),
    ]
    arm_out_pqs = []
    arm_donor_stats = {}

    for arm_name, graph_pq, use_perm in arm_specs:
        ta = time.time()
        p1_pq = shm_dir / f"full_p1_{arm_name}.parquet"
        p2_pq = shm_dir / f"full_p2_{arm_name}.parquet"
        arm_final_pq = shm_dir / f"full_arm_final_{arm_name}.parquet"
        dstat_tsv = shm_dir / f"full_dstat_{arm_name}.tsv"
        arm_out_pqs.append(arm_final_pq)

        if use_perm:
            donor_setup = f"""
CREATE TEMP TABLE donors_raw AS
SELECT d.fam_int, d.statement
FROM read_parquet('{PAPER_SHARED}/donor_labels_kegg_mod.parquet') d
WHERE d.fam_id NOT IN (SELECT fam_id FROM ban_all);

-- Permute KEGG_MODULE donors within n_genera deciles (conserves exact KEGG donor counts per genus decile!)
CREATE TEMP TABLE donor_fams_dec AS
SELECT u.fam_int, NTILE(10) OVER (ORDER BY COALESCE(fs.n_genera, 1), u.fam_int) AS gen_dec
FROM (SELECT DISTINCT fam_int FROM donors_raw) u
LEFT JOIN read_parquet('{CTX_REFS}/fam_lineage_stats.parquet') fs ON u.fam_int = fs.fam_int;

CREATE TEMP TABLE donor_perm_map AS
WITH orig AS (SELECT fam_int, gen_dec, ROW_NUMBER() OVER (PARTITION BY gen_dec ORDER BY fam_int) AS rn FROM donor_fams_dec),
     shuf AS (SELECT fam_int AS new_fam_int, gen_dec, ROW_NUMBER() OVER (PARTITION BY gen_dec ORDER BY hash(fam_int, 2026121102::BIGINT), fam_int) AS rn FROM donor_fams_dec)
SELECT o.fam_int AS old_fam_int, s.new_fam_int FROM orig o JOIN shuf s ON o.gen_dec = s.gen_dec AND o.rn = s.rn;

CREATE TEMP TABLE donors_p1 AS
SELECT m.new_fam_int AS fam_int, d.statement, 'curated_perm' AS donor_src
FROM donors_raw d INNER JOIN donor_perm_map m ON d.fam_int = m.old_fam_int;
"""
        else:
            donor_setup = f"""
CREATE TEMP TABLE donors_p1 AS
SELECT d.fam_int, d.statement, 'curated' AS donor_src
FROM read_parquet('{PAPER_SHARED}/donor_labels_kegg_mod.parquet') d
WHERE d.fam_id NOT IN (SELECT fam_id FROM ban_all);
"""

        sql = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{CTX_REFS}/fam_vocab_all_multi.parquet');
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/banlist_all_165902.parquet');
CREATE TEMP TABLE cal_s AS SELECT (is_pass2_only = 'true') AS is_pass2_only, stratum, tier, score::FLOAT AS score, stated_error_dev::FLOAT AS stated_error_dev FROM read_csv('{cal_strat_tsv}', delim='\t', header=true);
CREATE TEMP TABLE cal_p AS SELECT (is_pass2_only = 'true') AS is_pass2_only, tier, score::FLOAT AS score, stated_error_dev::FLOAT AS stated_error_dev FROM read_csv('{cal_pool_tsv}', delim='\t', header=true);

CREATE TEMP TABLE graph_filtered AS
SELECT fam_a, fam_b, n_genera_op60, n_genera_w3_ss, n_families_tax_op60, n_families_tax_w3_ss,
       n_phyla_op60, n_phyla_w3_ss, n_lineages_op60, n_lineages_w3_ss, n_genera_ge10contig
FROM read_parquet('{graph_pq}')
WHERE n_lineages_op60 >= 2 OR (n_genera_w3_ss >= 2 AND n_phyla_w3_ss >= 2);

CREATE TEMP TABLE nb_deg AS
SELECT nb, (1.0 / ln(2.718281828 + COUNT(*)::DOUBLE))::DOUBLE AS idf_w
FROM (SELECT fam_b AS nb FROM graph_filtered UNION ALL SELECT fam_a AS nb FROM graph_filtered)
GROUP BY nb;

{donor_setup}

{kegg_pass_sql('donors_p1', p1_pq, shm_dir, f'fp1_{arm_name}', top_k=1, n_parts=4, track_p1_src=False)}

CREATE TEMP TABLE p1_new_t1 AS
SELECT r.fam_int, r.statement, 'pass1_t1' AS donor_src
FROM read_parquet('{p1_pq}') r
LEFT JOIN ban_all b ON r.fam_id = b.fam_id
LEFT JOIN (SELECT DISTINCT fam_int FROM donors_p1) d1 ON r.fam_int = d1.fam_int
WHERE r.rank_for_fam = 1
  AND r.tier = 'T1_5PLUS_GE50PCT_GE3GEN'
  AND b.fam_id IS NULL
  AND d1.fam_int IS NULL;

CREATE TEMP TABLE donors_p2 AS
SELECT fam_int, statement, donor_src FROM donors_p1
UNION ALL
SELECT fam_int, statement, donor_src FROM p1_new_t1;

COPY (
    SELECT
        (SELECT COUNT(DISTINCT fam_int) FROM donors_p1)::BIGINT AS p1_donor_fams,
        (SELECT COUNT(DISTINCT fam_int) FROM p1_new_t1)::BIGINT AS added_p1_t1_fams,
        (SELECT COUNT(*) FROM p1_new_t1 p INNER JOIN fam_vocab v ON p.fam_int = v.fam_int INNER JOIN ban_all b ON v.fam_id = b.fam_id)::BIGINT AS banned_leaks_p1_t1_ASSERT0,
        (SELECT COUNT(*) FROM donors_p2 p INNER JOIN fam_vocab v ON p.fam_int = v.fam_int INNER JOIN ban_all b ON v.fam_id = b.fam_id)::BIGINT AS banned_leaks_p2_ASSERT0
) TO '{dstat_tsv}' (HEADER true, DELIMITER '\t');

{kegg_pass_sql('donors_p2', p2_pq, shm_dir, f'fp2_{arm_name}', top_k=5, n_parts=4, track_p1_src=True)}

COPY (
    WITH p1_top1 AS (
        SELECT fam_int, tier AS pass1_tier, statement AS pass1_statement
        FROM read_parquet('{p1_pq}') WHERE rank_for_fam = 1
    ),
    joined AS (
        SELECT
            p2.fam_id, p2.stratum,
            '{arm_name}' AS arm,
            'NEIGHBOUR_PROCESS_CONTEXT_PASS2' AS assertion_type,
            'KEGG_MODULE' AS statement_kind,
            p2.statement, p2.rank_for_fam,
            p2.n_agreeing_neighbors, p2.n_pass1_t1_supporting_neighbors,
            p2.agree_bin, p2.n_labeled_neighbors,
            p2.n_genera, p2.n_families_tax, p2.n_phyla, p2.n_lineages, p2.n_genera_ge10contig,
            p2.is_single_genus, p2.weighted_vote_frac,
            p2.tier AS pass2_tier,
            p1.pass1_tier,
            p1.pass1_statement,
            (p1.pass1_tier IS NULL OR p1.pass1_tier NOT IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')) AS is_pass2_only,
            CASE
                WHEN p2.tier IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')
                     AND (p1.pass1_tier IS NULL OR p1.pass1_tier NOT IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN'))
                     THEN 'pass2_only_new_to_T1T2'
                WHEN p1.pass1_tier = 'T2_4PLUS_GE35PCT_GE2GEN' AND p2.tier = 'T1_5PLUS_GE50PCT_GE3GEN'
                     THEN 'upgraded_T2_to_T1'
                WHEN p2.tier IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')
                     THEN 'retained_T1_or_T2'
                ELSE 'weak_or_single_genus'
            END AS pass2_transition,
            p2.supporting_neighbor_fams
        FROM read_parquet('{p2_pq}') p2
        LEFT JOIN p1_top1 p1 ON p2.fam_int = p1.fam_int
    )
    SELECT
        j.fam_id, j.stratum, j.arm, j.assertion_type, j.statement_kind, j.statement, j.rank_for_fam,
        j.n_agreeing_neighbors, j.n_pass1_t1_supporting_neighbors, j.agree_bin, j.n_labeled_neighbors,
        j.n_genera, j.n_families_tax, j.n_phyla, j.n_lineages, j.n_genera_ge10contig,
        j.is_single_genus, j.weighted_vote_frac,
        COALESCE(cs.score, cp.score, 0.5)::FLOAT AS score,
        j.pass2_tier, j.pass1_tier, j.is_pass2_only, j.pass2_transition,
        COALESCE(cs.stated_error_dev, cp.stated_error_dev, 0.5)::FLOAT AS stated_error_dev,
        j.supporting_neighbor_fams
    FROM joined j
    LEFT JOIN cal_s cs ON j.is_pass2_only = cs.is_pass2_only AND j.stratum = cs.stratum AND j.pass2_tier = cs.tier
    LEFT JOIN cal_p cp ON j.is_pass2_only = cp.is_pass2_only AND j.pass2_tier = cp.tier
) TO '{arm_final_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        drow = {k: int(v) for k, v in next(csv.DictReader(open(dstat_tsv), delimiter="\t")).items()}
        assert drow["banned_leaks_p1_t1_ASSERT0"] == 0 and drow["banned_leaks_p2_ASSERT0"] == 0, f"FATAL LEAK: {drow}"
        arm_donor_stats[arm_name] = drow
        p1_pq.unlink(missing_ok=True)
        p2_pq.unlink(missing_ok=True)
        for pat in (f"sl_fp1_{arm_name}_p*.parquet", f"sl_fp2_{arm_name}_p*.parquet"):
            for fp in shm_dir.glob(pat):
                fp.unlink(missing_ok=True)
        print(f"  Completed Pass-2 arm={arm_name} in {time.time()-ta:.1f}s (donors={json.dumps(drow)})", flush=True)

    # Combine all 4 arms + compute full audit summary AND naive unmasked dev comparison!
    print("=== [W3 P2 3/3] Combining 4 Pass-2 arms & recounting all summaries ===", flush=True)
    out_p2_full = P3_WORK / "p3_pass2_full_predictions.parquet"
    arm_list_sql = "[" + ", ".join(f"'{p}'" for p in arm_out_pqs) + "]"
    sum_tsv = shm_dir / "p2_full_summary.tsv"
    strat_tsv = shm_dir / "p2_full_strat.tsv"
    naive_dev_tsv = shm_dir / "p2_naive_dev.tsv"
    leak_tsv = shm_dir / "p2_sup_leak.tsv"

    sql_comb = f"""
SET threads = 128;
SET memory_limit = '280GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/banlist_all_165902.parquet');
CREATE TEMP TABLE dev_clean AS SELECT fam_id, stratum, dev_fold, in_ctx_dev FROM read_parquet('{CTX_REFS}/dev_clean_all.parquet');
CREATE TEMP TABLE truth_kegg AS SELECT fam_id, statement FROM read_parquet('{PAPER_SHARED}/donor_labels_kegg_mod.parquet');

COPY (
    SELECT * FROM read_parquet({arm_list_sql})
    ORDER BY arm, fam_id, rank_for_fam
) TO '{out_p2_full}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT
        p.arm, p.pass2_tier, p.is_pass2_only, p.pass2_transition,
        COUNT(*)::BIGINT AS n_all_incl_hidden,
        COUNT(*) FILTER (WHERE b.fam_id IS NULL)::BIGINT AS n_catalog_excl_ban
    FROM read_parquet('{out_p2_full}') p
    LEFT JOIN ban_all b ON p.fam_id = b.fam_id
    WHERE p.rank_for_fam = 1
    GROUP BY 1, 2, 3, 4
    ORDER BY 1, 2, 3, 4
) TO '{sum_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT
        p.arm, p.pass2_tier, p.is_pass2_only, p.stratum,
        COUNT(*)::BIGINT AS n_all_incl_hidden,
        COUNT(*) FILTER (WHERE b.fam_id IS NULL)::BIGINT AS n_catalog_excl_ban
    FROM read_parquet('{out_p2_full}') p
    LEFT JOIN ban_all b ON p.fam_id = b.fam_id
    WHERE p.rank_for_fam = 1
    GROUP BY 1, 2, 3, 4
    ORDER BY 1, 2, 3, 4
) TO '{strat_tsv}' (HEADER true, DELIMITER '\t');

-- Naive unmasked dev accuracy on real Pass 2 (for direct side-by-side comparison vs 5-fold masked!)
COPY (
    WITH ev AS (
        SELECT
            d.fam_id, d.stratum, d.dev_fold, p.pass2_tier, p.is_pass2_only,
            (EXISTS (SELECT 1 FROM truth_kegg tk WHERE tk.fam_id = d.fam_id AND tk.statement = p.statement))::INTEGER AS is_right
        FROM read_parquet('{out_p2_full}') p
        INNER JOIN dev_clean d ON p.fam_id = d.fam_id
        INNER JOIN (SELECT DISTINCT fam_id FROM truth_kegg) ht ON d.fam_id = ht.fam_id
        WHERE p.arm = 'real' AND p.rank_for_fam = 1
    )
    SELECT is_pass2_only, pass2_tier, stratum, COUNT(*)::BIGINT AS n, SUM(is_right)::BIGINT AS n_right
    FROM ev
    GROUP BY 1, 2, 3
    ORDER BY 1, 2, 3
) TO '{naive_dev_tsv}' (HEADER true, DELIMITER '\t');

-- Assert ZERO banned families appear in supporting_neighbor_fams across ALL rows & ALL 4 arms!
COPY (
    SELECT COUNT(*)::BIGINT AS banned_in_supporting_ASSERT0
    FROM (
        SELECT unnest(supporting_neighbor_fams) AS sup_fid
        FROM read_parquet('{out_p2_full}')
    ) s
    INNER JOIN ban_all b ON s.sup_fid = b.fam_id
) TO '{leak_tsv}' (HEADER true, DELIMITER '\t');
"""
    subprocess.run([DUCKDB, ":memory:"], input=sql_comb.encode(), check=True)
    sup_leaks = int(next(csv.DictReader(open(leak_tsv), delimiter="\t"))["banned_in_supporting_ASSERT0"])
    assert sup_leaks == 0, f"FATAL LEAK: {sup_leaks} banned supporting_neighbor_fams in Pass 2!"

    return {
        "wall_seconds": round(time.time() - t0, 2),
        "total_rows": pq.read_metadata(out_p2_full).num_rows,
        "bytes": out_p2_full.stat().st_size,
        "banned_in_supporting_ASSERT0": sup_leaks,
        "arm_donor_stats": arm_donor_stats,
        "summary_by_arm_tier_transition": list(csv.DictReader(open(sum_tsv), delimiter="\t")),
        "summary_by_arm_tier_stratum": list(csv.DictReader(open(strat_tsv), delimiter="\t")),
        "naive_unmasked_dev_comparison": list(csv.DictReader(open(naive_dev_tsv), delimiter="\t")),
    }


def main() -> None:
    t0 = time.time()
    P3_WORK.mkdir(parents=True, exist_ok=True)
    shm_dir = Path(f"/dev/shm/p3_p2full_{os.getpid()}")
    ddb_tmp = shm_dir / "ddb"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    try:
        cal_s, cal_p, cal_info = run_5fold_dev_masked_calibration(shm_dir, ddb_tmp)
        p2_info = run_4arm_pass2(cal_s, cal_p, shm_dir, ddb_tmp)
        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds_total": round(time.time() - t0, 2),
            "label_permuted_note": "Permuted strictly across KEGG_MODULE donor families within n_genera deciles (seed 2026121102).",
            "calibration_5fold_dev_masked": cal_info,
            "pass2_4arm": p2_info,
        }
        with open(P3_WORK / "p3_pass2_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print(f"=== DONE p3_02_pass2_full_and_cal in {audit['wall_seconds_total']}s ===", flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
