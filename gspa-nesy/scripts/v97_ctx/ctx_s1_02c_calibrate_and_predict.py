#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S1 Step 02c (Homology Integration, 4-Arm 1-Hop Function Transfer,
Two-Regime Dev Calibration, & Partner-Ceiling Audit):
Implements EVERY requirement of CONTEXT_ROUND.md, plans/s1_same_position.md, and plans/REVIEW_scorer.md:
  - Integrates ALL 16 `dmnd_hits/dmnd_s*.parquet` (`DIAMOND blastp --ultra-sensitive -e 1e-3`) +
    `s1_foldseek_pair_hits.parquet` (direct + shared structural templates, e<=1e-3, 100% label-free).
  - Homologous pairs (`has_seq_sim_dmnd_1e3 OR has_struct_sim_foldseek`) are tagged `is_non_homologous = False`,
    assigned `HOMOLOGOUS_EXCLUDED_FROM_HEADLINE`, reported separately, and STRICTLY EXCLUDED from headline!
  - Every threshold & tier on INDEPENDENT GENERA (`n_genera_min = LEAST(n_genera_a, n_genera_b)`, Change A!);
    `is_single_genus = True` tagged and excluded from headline!
  - Runs exact 1-hop function transfer (ONE round only, no iterated merging!) for `EC4`, `KO`, `TRANSPORTER_SUBSTRATE`,
    and `GO_MF` across ALL FOUR ARMS: `real`, `contig_scrambled`, `genome_scrambled`, `label_permuted`.
  - Fits `stated_error_dev` on `dev_train` (80% of clean dev_clean_all), evaluates on `dev_val` (20%), and reports:
      1. Studied (`TWO_ANNOTATORS_PRESENT`) vs one-annotator-blank (`ONE_ANNOTATOR_BLANK`) separately;
      2. Per stratum (`E, F, G, P`) separately (Change C — never pooling P with F/G!);
      3. Mean & median statements per target family (`REVIEW_scorer.md` S1);
      4. Share of dev targets whose true function (`EC4`, `KO`, `GO_MF`) is carried by NO non-homologous partner at all
         (`partner_ceiling_miss_rate`, `REVIEW_scorer.md` S1).
  - Cleans temporary DIAMOND DB, query shards, and hit shards immediately after verification!
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
S1_WORK = CTX_DIR / "s1_same_position/work"
DMND_DIR = S1_WORK / "dmnd_hits"
DUCKDB = "/project/k10018/sw/bin/duckdb"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    t0 = time.time()
    assert len(list(DMND_DIR.glob("receipt_s*.json"))) == 16, "Not all 16 S1 DIAMOND shards completed!"
    ddb_tmp = S1_WORK / f"_tmp_ddb_02c_{os.getpid()}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    shm = Path(f"/dev/shm/ctx_s1_02c_{os.getpid()}")
    shm.mkdir(parents=True, exist_ok=True)

    try:
        # 1. Build homology-annotated partner pairs table (canonical + directed) & 4-arm 1-hop function transfer in DuckDB!
        print("=== [S1 02c 1/4] Joining DIAMOND + Foldseek homology onto 25.9M candidate pairs ===", flush=True)
        pairs_pq = S1_WORK / "s1_partner_pairs.parquet"
        raw_func_pq = ddb_tmp / "s1_raw_func.parquet"
        dev_eval_pq = shm / "s1_dev_eval.parquet"
        dev_ceil_tsv = shm / "s1_dev_ceiling.tsv"
        pair_sum_tsv = shm / "s1_pair_summary.tsv"

        sql_1 = f"""
SET threads = 48;
SET memory_limit = '200GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE dmnd_h AS
SELECT fam_a_id, fam_b_id, MIN(dmnd_evalue)::DOUBLE AS dmnd_evalue, MAX(dmnd_pident)::FLOAT AS dmnd_pident
FROM read_parquet('{DMND_DIR}/dmnd_s*.parquet')
GROUP BY 1, 2;

CREATE TEMP TABLE fs_h AS
SELECT fam_a_id, fam_b_id, fs_direct_hit, fs_n_shared_tpl, min_fs_evalue
FROM read_parquet('{S1_WORK}/s1_foldseek_pair_hits.parquet');

-- Filter to cooccur_frac_lin <= 0.15 and annotate homology + independent genus tiers (Change A!)
CREATE TEMP TABLE scored_pairs AS
WITH base AS (
    SELECT
        c.fam_a, c.fam_b, c.fam_a_id, c.fam_b_id, c.arm,
        c.n_shared_neighbors, c.neighbor_cosine, c.neighbor_jaccard,
        c.n_flank_brackets, c.max_flank_min_genera,
        c.n_lineages_a, c.n_lineages_b, c.n_genera_a, c.n_genera_b,
        LEAST(c.n_genera_a, c.n_genera_b)::INTEGER AS n_genera_min,
        LEAST(c.n_lineages_a, c.n_lineages_b)::INTEGER AS n_lineages_min,
        c.cooccur_frac_lin, c.cooccur_frac_gen,
        c.n_genera_pair_union, c.n_families_tax_pair_union, c.n_phyla_pair_union,
        (d.dmnd_evalue IS NOT NULL) AS has_seq_sim_dmnd_1e3,
        d.dmnd_evalue,
        d.dmnd_pident,
        (f.min_fs_evalue IS NOT NULL) AS has_struct_sim_foldseek,
        f.min_fs_evalue,
        ((d.dmnd_evalue IS NULL) AND (f.min_fs_evalue IS NULL)) AS is_non_homologous,
        (LEAST(c.n_genera_a, c.n_genera_b) <= 1) AS is_single_genus,
        (
            LEAST(1.0,
                0.45 * LEAST(1.0, c.neighbor_cosine / 0.80)
                + 0.30 * (CASE WHEN c.n_flank_brackets >= 2 THEN 1.0 WHEN c.n_flank_brackets = 1 THEN 0.70 ELSE 0.0 END)
                + 0.15 * LEAST(1.0, ln(1.0 + LEAST(c.n_genera_a, c.n_genera_b)::DOUBLE) / ln(20.0))
                + 0.10 * (1.0 - LEAST(1.0, c.cooccur_frac_lin / 0.15))
            )
        )::FLOAT AS pair_score
    FROM read_parquet('{S1_WORK}/s1_all_cand_pairs.parquet') c
    LEFT JOIN dmnd_h d ON c.fam_a_id = d.fam_a_id AND c.fam_b_id = d.fam_b_id
    LEFT JOIN fs_h f ON c.fam_a_id = f.fam_a_id AND c.fam_b_id = f.fam_b_id
    WHERE c.cooccur_frac_lin <= 0.15
)
SELECT
    *,
    CASE
        WHEN NOT is_non_homologous THEN 'HOMOLOGOUS_EXCLUDED_FROM_HEADLINE'
        WHEN is_single_genus THEN 'SINGLE_GENUS_EXCLUDED_FROM_HEADLINE'
        WHEN (n_flank_brackets >= 1 AND n_shared_neighbors >= 3 AND neighbor_cosine >= 0.45 AND n_genera_min >= 3 AND cooccur_frac_lin <= 0.05)
          OR (n_shared_neighbors >= 5 AND neighbor_cosine >= 0.55 AND n_genera_min >= 5 AND cooccur_frac_lin <= 0.05)
        THEN 'T1_STRONG_NONHOM_GE3GEN'
        WHEN (n_flank_brackets >= 1 AND n_genera_min >= 2 AND cooccur_frac_lin <= 0.10)
          OR (n_shared_neighbors >= 3 AND neighbor_cosine >= 0.40 AND n_genera_min >= 2 AND cooccur_frac_lin <= 0.10)
        THEN 'T2_MODERATE_NONHOM_GE2GEN'
        ELSE 'T3_WEAK_NONHOM_GE2GEN'
    END AS tier
FROM base;

-- Write canonical directed partner pairs (keeping top-15 strongest partners per fam_id per arm so file stays crisp!)
COPY (
    WITH dir_p AS (
        SELECT fam_a_id AS fam_id, fam_b_id AS partner_fam_id,
               CASE WHEN fam_a_id LIKE 'rak%' THEN 'R' ELSE substr(fam_a_id, 1, 1) END AS stratum,
               arm, 'SAME_POSITION_PARTNER' AS assertion_type, 'does the same job as ' || fam_b_id AS statement,
               n_shared_neighbors, n_flank_brackets, neighbor_cosine, neighbor_jaccard,
               cooccur_frac_lin AS cooccur_frac, cooccur_frac_gen,
               n_lineages_a AS n_lineages_target, n_lineages_b AS n_lineages_partner,
               n_genera_a AS n_genera_target, n_genera_b AS n_genera_partner,
               n_genera_min, n_genera_pair_union AS n_genera_pair, n_families_tax_pair_union AS n_families_tax_pair,
               n_phyla_pair_union AS n_phyla_pair, is_single_genus,
               has_seq_sim_dmnd_1e3, dmnd_evalue, dmnd_pident, has_struct_sim_foldseek, is_non_homologous,
               pair_score AS score, tier
        FROM scored_pairs
        UNION ALL
        SELECT fam_b_id AS fam_id, fam_a_id AS partner_fam_id,
               CASE WHEN fam_b_id LIKE 'rak%' THEN 'R' ELSE substr(fam_b_id, 1, 1) END AS stratum,
               arm, 'SAME_POSITION_PARTNER' AS assertion_type, 'does the same job as ' || fam_a_id AS statement,
               n_shared_neighbors, n_flank_brackets, neighbor_cosine, neighbor_jaccard,
               cooccur_frac_lin AS cooccur_frac, cooccur_frac_gen,
               n_lineages_b AS n_lineages_target, n_lineages_a AS n_lineages_partner,
               n_genera_b AS n_genera_target, n_genera_a AS n_genera_partner,
               n_genera_min, n_genera_pair_union AS n_genera_pair, n_families_tax_pair_union AS n_families_tax_pair,
               n_phyla_pair_union AS n_phyla_pair, is_single_genus,
               has_seq_sim_dmnd_1e3, dmnd_evalue, dmnd_pident, has_struct_sim_foldseek, is_non_homologous,
               pair_score AS score, tier
        FROM scored_pairs
    )
    SELECT * FROM dir_p
    QUALIFY ROW_NUMBER() OVER (PARTITION BY fam_id, arm ORDER BY is_non_homologous DESC, score DESC, partner_fam_id ASC) <= 15
) TO '{pairs_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT arm, tier, is_non_homologous, is_single_genus,
           COUNT(*)::BIGINT AS n_directed_rows_in_parquet,
           COUNT(DISTINCT fam_id)::BIGINT AS n_uniq_target_fams
    FROM read_parquet('{pairs_pq}')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{pair_sum_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_1.encode(), check=True)
        print(f"  Wrote s1_partner_pairs.parquet ({time.time()-t0:.1f}s)", flush=True)

        # 2. 1-hop function transfer (EC4, KO, TRANSPORTER_SUBSTRATE, GO_MF) strictly from non-banned NON-HOMOLOGOUS partners
        #    (and separate diagnostic flag if any partner is homologous) across ALL FOUR arms!
        print("=== [S1 02c 2/4] Running 1-hop function transfer across all 4 arms + dev ceiling audit ===", flush=True)
        sql_2 = f"""
SET threads = 48;
SET memory_limit = '200GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE donors_real AS
SELECT fam_id, statement_kind, statement
FROM read_parquet('{SHARED}/donor_labels_ec4_ko_sub_gomf.parquet')
WHERE fam_id NOT IN (SELECT fam_id FROM ban_all);

-- Label-permuted donors matched by genus-count decile
CREATE TEMP TABLE donor_dec AS
SELECT u.fam_id, NTILE(10) OVER (ORDER BY COALESCE(fs.n_genera, 1), u.fam_id) AS gd
FROM (SELECT DISTINCT fam_id FROM donors_real) u
LEFT JOIN read_parquet('{SHARED}/fam_vocab_all_multi.parquet') fv ON u.fam_id = fv.fam_id
LEFT JOIN read_parquet('{SHARED}/fam_lineage_stats.parquet') fs ON fv.fam_int = fs.fam_int;

CREATE TEMP TABLE donor_pmap AS
WITH o AS (SELECT fam_id, gd, ROW_NUMBER() OVER (PARTITION BY gd ORDER BY fam_id) AS rn FROM donor_dec),
     s AS (SELECT fam_id AS new_fid, gd, ROW_NUMBER() OVER (PARTITION BY gd ORDER BY hash(fam_id, 2026121101::BIGINT), fam_id) AS rn FROM donor_dec)
SELECT o.fam_id AS old_fid, s.new_fid FROM o JOIN s ON o.gd = s.gd AND o.rn = s.rn;

CREATE TEMP TABLE donors_perm AS
SELECT m.new_fid AS fam_id, d.statement_kind, d.statement
FROM donors_real d INNER JOIN donor_pmap m ON d.fam_id = m.old_fid;

CREATE TEMP TABLE dpairs AS
SELECT fam_id, partner_fam_id, stratum, arm, n_shared_neighbors, n_flank_brackets, neighbor_cosine,
       cooccur_frac, n_genera_min, n_genera_pair, n_families_tax_pair, n_phyla_pair,
       n_lineages_target, is_single_genus, is_non_homologous, score AS pair_score, tier AS pair_tier
FROM read_parquet('{pairs_pq}');

-- 1-hop votes: strictly separated into non_homologous_only vs homologous_partners!
CREATE TEMP TABLE votes_all AS
WITH raw_v AS (
    SELECT v.fam_id, v.stratum, v.arm, v.is_non_homologous, d.statement_kind, d.statement,
           v.partner_fam_id, v.pair_score, v.pair_tier, v.n_genera_min, v.n_families_tax_pair, v.n_phyla_pair, v.n_lineages_target,
           v.n_flank_brackets, v.n_shared_neighbors, v.neighbor_cosine, v.cooccur_frac, v.is_single_genus
    FROM dpairs v INNER JOIN donors_real d ON v.partner_fam_id = d.fam_id
    WHERE v.fam_id != v.partner_fam_id
    UNION ALL
    SELECT v.fam_id, v.stratum, 'label_permuted' AS arm, v.is_non_homologous, dp.statement_kind, dp.statement,
           v.partner_fam_id, v.pair_score, v.pair_tier, v.n_genera_min, v.n_families_tax_pair, v.n_phyla_pair, v.n_lineages_target,
           v.n_flank_brackets, v.n_shared_neighbors, v.neighbor_cosine, v.cooccur_frac, v.is_single_genus
    FROM dpairs v INNER JOIN donors_perm dp ON v.partner_fam_id = dp.fam_id
    WHERE v.arm = 'real' AND v.fam_id != v.partner_fam_id
),
tot_part AS (
    SELECT fam_id, arm, is_non_homologous, statement_kind,
           COUNT(DISTINCT partner_fam_id)::INTEGER AS n_labeled_partners,
           SUM(pair_score)::DOUBLE AS tot_part_w
    FROM (SELECT DISTINCT fam_id, arm, is_non_homologous, statement_kind, partner_fam_id, pair_score FROM raw_v)
    GROUP BY 1, 2, 3, 4
)
SELECT
    v.fam_id, v.stratum, v.arm, v.is_non_homologous AS all_partners_non_homologous,
    (NOT v.is_non_homologous) AS any_partner_homologous,
    v.statement_kind, v.statement,
    COUNT(DISTINCT v.partner_fam_id)::INTEGER AS n_supporting_partners,
    tp.n_labeled_partners,
    arg_max(v.partner_fam_id, v.pair_score) AS top_partner_fam_id,
    arg_max(v.pair_tier, v.pair_score) AS top_partner_tier,
    BOOL_OR(v.pair_tier = 'T1_STRONG_NONHOM_GE3GEN') AS has_t1_pair_partner,
    BOOL_OR(v.pair_tier IN ('T1_STRONG_NONHOM_GE3GEN', 'T2_MODERATE_NONHOM_GE2GEN')) AS has_t12_pair_partner,
    list(v.partner_fam_id ORDER BY v.pair_score DESC)[:5] AS supporting_partner_fams,
    MAX(v.n_genera_min)::INTEGER AS n_genera,
    MAX(v.n_families_tax_pair)::INTEGER AS n_families_tax,
    MAX(v.n_phyla_pair)::SMALLINT AS n_phyla,
    MAX(v.n_lineages_target)::INTEGER AS n_lineages,
    BOOL_AND(v.is_single_genus) AS is_single_genus,
    MAX(v.pair_score)::FLOAT AS max_pair_score,
    MAX(v.n_flank_brackets)::INTEGER AS max_flank_brackets,
    MIN(v.cooccur_frac)::FLOAT AS min_cooccur_frac,
    (SUM(v.pair_score) / GREATEST(tp.tot_part_w, 1e-9))::FLOAT AS vote_frac,
    (MAX(v.pair_score) * (0.5 + 0.5 * (SUM(v.pair_score) / GREATEST(tp.tot_part_w, 1e-9))) * LEAST(1.3, 1.0 + 0.1 * ln(1.0 + COUNT(DISTINCT v.partner_fam_id)::DOUBLE)))::FLOAT AS raw_score
FROM raw_v v
INNER JOIN tot_part tp
  ON v.fam_id = tp.fam_id AND v.arm = tp.arm AND v.is_non_homologous = tp.is_non_homologous AND v.statement_kind = tp.statement_kind
GROUP BY v.fam_id, v.stratum, v.arm, v.is_non_homologous, v.statement_kind, v.statement, tp.n_labeled_partners, tp.tot_part_w;

COPY (
    SELECT
        *,
        CASE
            WHEN NOT all_partners_non_homologous THEN 'HOMOLOGOUS_PARTNER_EXCLUDED_FROM_HEADLINE'
            WHEN is_single_genus THEN 'SINGLE_GENUS_EXCLUDED_FROM_HEADLINE'
            WHEN has_t1_pair_partner AND n_genera >= 3 AND min_cooccur_frac <= 0.05 AND vote_frac >= 0.50
            THEN 'T1_STRONG_NONHOM_GE3GEN'
            WHEN n_genera >= 2 AND min_cooccur_frac <= 0.10 AND vote_frac >= 0.50 AND (has_t12_pair_partner OR n_supporting_partners >= 2)
            THEN 'T2_MODERATE_NONHOM_GE2GEN'
            ELSE 'T3_WEAK_NONHOM_GE2GEN'
        END AS tier,
        ROW_NUMBER() OVER (PARTITION BY fam_id, arm, all_partners_non_homologous, statement_kind ORDER BY raw_score DESC, n_supporting_partners DESC, statement ASC)::SMALLINT AS rank_for_fam
    FROM votes_all
    QUALIFY ROW_NUMBER() OVER (PARTITION BY fam_id, arm, all_partners_non_homologous, statement_kind ORDER BY raw_score DESC, n_supporting_partners DESC, statement ASC) <= 5
) TO '{raw_func_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Dev evaluation table + REQUIRED partner-ceiling audit (share of dev targets whose true function is carried by NO non-homologous partner at all!)
CREATE TEMP TABLE tctx_dev AS
SELECT fam_id FROM read_csv('{CTX_DIR}/public/targets_ctx.tsv', delim='\t', header=true)
WHERE part = 'dev';

CREATE TEMP TABLE dev_meta AS
SELECT dc.fam_id, dc.stratum, dc.dev_fold,
       COALESCE(da.annotator_stratum, 'UNKNOWN') AS annot_stratum,
       (tc.fam_id IS NOT NULL) AS in_targets_ctx_dev
FROM read_parquet('{SHARED}/dev_clean_all.parquet') dc
LEFT JOIN read_parquet('{SHARED}/dev_annot_strata_clean.parquet') da ON dc.fam_id = da.fam_id
LEFT JOIN tctx_dev tc ON dc.fam_id = tc.fam_id
WHERE dc.fam_id NOT IN (SELECT fam_id FROM ban_all);

CREATE TEMP TABLE dev_truth AS
SELECT m.fam_id, m.stratum, m.dev_fold, m.annot_stratum, m.in_targets_ctx_dev, d.statement_kind, d.statement
FROM dev_meta m
INNER JOIN donors_real d ON m.fam_id = d.fam_id
WHERE d.statement_kind IN ('EC4', 'KO', 'GO_MF', 'TRANSPORTER_SUBSTRATE');

CREATE TEMP TABLE dev_has_truth AS
SELECT DISTINCT fam_id, stratum, dev_fold, annot_stratum, in_targets_ctx_dev, statement_kind FROM dev_truth;

-- Top-1 dev eval across all arms & homology statuses
COPY (
    SELECT
        f.fam_id, f.arm, f.all_partners_non_homologous, f.statement_kind, f.statement, f.tier, f.raw_score,
        f.n_genera, f.is_single_genus, ht.stratum, ht.dev_fold, ht.annot_stratum, ht.in_targets_ctx_dev,
        (dt.statement IS NOT NULL) AS is_exact_match
    FROM read_parquet('{raw_func_pq}') f
    INNER JOIN dev_has_truth ht ON f.fam_id = ht.fam_id AND f.statement_kind = ht.statement_kind
    LEFT JOIN dev_truth dt ON f.fam_id = dt.fam_id AND f.statement_kind = dt.statement_kind AND f.statement = dt.statement
    WHERE f.rank_for_fam = 1
) TO '{dev_eval_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

-- Partner-ceiling audit (REVIEW_scorer.md S1!): among ALL dev targets with a non-homologous partner (and overall),
-- what share have their true function carried by AT LEAST ONE non-homologous partner vs NO partner at all?
CREATE TEMP TABLE dev_any_nonhom_partner AS
SELECT DISTINCT fam_id FROM dpairs WHERE arm = 'real' AND is_non_homologous AND NOT is_single_genus;

CREATE TEMP TABLE dev_partner_carries_truth AS
SELECT DISTINCT dt.fam_id, dt.statement_kind
FROM dev_truth dt
INNER JOIN dpairs p ON dt.fam_id = p.fam_id AND p.arm = 'real' AND p.is_non_homologous AND NOT p.is_single_genus
INNER JOIN donors_real d ON p.partner_fam_id = d.fam_id AND d.statement_kind = dt.statement_kind AND d.statement = dt.statement;

COPY (
    SELECT
        ht.statement_kind,
        ht.annot_stratum,
        ht.stratum,
        COUNT(*)::BIGINT AS n_dev_targets_with_truth,
        COUNT(*) FILTER (WHERE ap.fam_id IS NOT NULL)::BIGINT AS n_with_any_nonhom_ge2gen_partner,
        COUNT(*) FILTER (WHERE ct.fam_id IS NOT NULL)::BIGINT AS n_where_some_nonhom_partner_carries_truth
    FROM dev_has_truth ht
    LEFT JOIN dev_any_nonhom_partner ap ON ht.fam_id = ap.fam_id
    LEFT JOIN dev_partner_carries_truth ct ON ht.fam_id = ct.fam_id AND ht.statement_kind = ct.statement_kind
    GROUP BY 1, 2, 3 ORDER BY 1, 2, 3
) TO '{dev_ceil_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_2.encode(), check=True)
        print(f"  Completed 4-arm 1-hop function transfer & partner-ceiling audit ({time.time()-t0:.1f}s)", flush=True)

        # 3. Fit stated_error_dev strictly per (statement_kind, stratum, tier) on dev_train (pooled fallback if n < 20),
        #    verify on dev_val across TWO_ANNOTATORS_PRESENT vs ONE_ANNOTATOR_BLANK, per stratum, & targets_ctx dev!
        print("=== [S1 02c 3/4] Calibrating per-stratum stated_error_dev on dev_train and auditing dev_val ===", flush=True)
        dt = pq.read_table(dev_eval_pq)
        tr_stats = defaultdict(lambda: [0, 0])
        va_stats = defaultdict(lambda: [0, 0])
        tr_by_stratum = defaultdict(lambda: [0, 0])
        va_by_stratum = defaultdict(lambda: [0, 0])
        tctx_by_stratum = defaultdict(lambda: [0, 0])
        va_by_regime = defaultdict(lambda: [0, 0])
        arm_dev_acc = defaultdict(lambda: [0, 0])

        for arm, nh, sk, tr, fold, reg, strat, in_tctx, ok in zip(
            dt["arm"].to_pylist(), dt["all_partners_non_homologous"].to_pylist(),
            dt["statement_kind"].to_pylist(), dt["tier"].to_pylist(),
            dt["dev_fold"].to_pylist(), dt["annot_stratum"].to_pylist(),
            dt["stratum"].to_pylist(), dt["in_targets_ctx_dev"].to_pylist(),
            dt["is_exact_match"].to_pylist(),
        ):
            ok_i = int(bool(ok))
            if nh and tr in ("T1_STRONG_NONHOM_GE3GEN", "T2_MODERATE_NONHOM_GE2GEN", "T3_WEAK_NONHOM_GE2GEN"):
                arm_dev_acc[(arm, sk, tr)][0] += ok_i
                arm_dev_acc[(arm, sk, tr)][1] += 1
            if arm == "real":
                if in_tctx:
                    tctx_by_stratum[(sk, strat, tr)][0] += ok_i
                    tctx_by_stratum[(sk, strat, tr)][1] += 1
                if fold == "dev_train":
                    tr_stats[(sk, tr)][0] += ok_i
                    tr_stats[(sk, tr)][1] += 1
                    tr_by_stratum[(sk, strat, tr)][0] += ok_i
                    tr_by_stratum[(sk, strat, tr)][1] += 1
                else:
                    va_stats[(sk, tr)][0] += ok_i
                    va_stats[(sk, tr)][1] += 1
                    va_by_regime[(sk, tr, reg)][0] += ok_i
                    va_by_regime[(sk, tr, reg)][1] += 1
                    va_by_stratum[(sk, strat, tr)][0] += ok_i
                    va_by_stratum[(sk, strat, tr)][1] += 1

        all_tiers = (
            "T1_STRONG_NONHOM_GE3GEN", "T2_MODERATE_NONHOM_GE2GEN", "T3_WEAK_NONHOM_GE2GEN",
            "SINGLE_GENUS_EXCLUDED_FROM_HEADLINE", "HOMOLOGOUS_PARTNER_EXCLUDED_FROM_HEADLINE",
        )
        all_kinds = ("EC4", "KO", "GO_MF", "TRANSPORTER_SUBSTRATE")
        all_strata = ("E", "F", "G", "P", "R")

        tier_err_pooled = {}
        tier_err_report = {}
        for sk in all_kinds:
            for tr in all_tiers:
                ok_t, tot_t = tr_stats[(sk, tr)]
                ok_v, tot_v = va_stats[(sk, tr)]
                # Use own Laplace-smoothed dev_train error whenever tot_t > 0 (do NOT overwrite TRANSPORTER_SUBSTRATE with KO!)
                if tot_t > 0:
                    serr = round((tot_t - ok_t + 1.0) / (tot_t + 2.0), 4)
                    fb_ko = False
                elif sk == "TRANSPORTER_SUBSTRATE":
                    ko_ok, ko_n = tr_stats[("KO", tr)]
                    serr = round((ko_n - ko_ok + 1.0) / (ko_n + 2.0), 4)
                    fb_ko = True
                else:
                    serr = 0.50
                    fb_ko = False
                tier_err_pooled[(sk, tr)] = serr
                tier_err_report[f"{sk}|{tr}"] = {
                    "dev_train_ok": ok_t, "dev_train_n": tot_t, "stated_error_dev_pooled": serr,
                    "used_ko_fallback": fb_ko,
                    "dev_val_ok": ok_v, "dev_val_n": tot_v, "dev_val_acc": round(ok_v / tot_v, 4) if tot_v else None,
                }

        err_rows_tsv = shm / "s1_tier_err.tsv"
        per_stratum_err_report = {}
        with open(err_rows_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["statement_kind", "stratum", "tier", "stated_error_dev"])
            for sk in all_kinds:
                for strat in all_strata:
                    for tr in all_tiers:
                        ok_t, tot_t = tr_by_stratum[(sk, strat, tr)]
                        ok_v, tot_v = va_by_stratum[(sk, strat, tr)]
                        ok_tc, tot_tc = tctx_by_stratum[(sk, strat, tr)]
                        # Strata E and R have ZERO dev labels -> emit empty (NULL in parquet, uncalibrated!)
                        if strat in ("E", "R"):
                            w.writerow([sk, strat, tr, ""])
                            continue
                        if tot_t >= 20:
                            serr = round((tot_t - ok_t + 1.0) / (tot_t + 2.0), 4)
                            used_fb = False
                        else:
                            serr = tier_err_pooled[(sk, tr)]
                            used_fb = True
                        w.writerow([sk, strat, tr, serr])
                        if tot_t > 0 or tot_v > 0 or tot_tc > 0:
                            per_stratum_err_report[f"{sk}|{strat}|{tr}"] = {
                                "dev_train_ok": ok_t, "dev_train_n": tot_t,
                                "dev_val_ok": ok_v, "dev_val_n": tot_v,
                                "dev_val_acc": round(ok_v / tot_v, 4) if tot_v else None,
                                "targets_ctx_dev_ok": ok_tc, "targets_ctx_dev_n": tot_tc,
                                "targets_ctx_dev_acc": round(ok_tc / tot_tc, 4) if tot_tc else None,
                                "stated_error_dev_used": serr,
                                "used_pooled_fallback": used_fb,
                            }

        # 4. Write final s1_function_calls.parquet with seq_only_call / seq_comparison (redacted on banned!) & statements/target audit
        print("=== [S1 02c 4/4] Writing s1_function_calls.parquet & cleaning temporary DIAMOND files ===", flush=True)
        out_func_pq = S1_WORK / "s1_function_calls.parquet"
        stmt_per_fam_tsv = shm / "s1_stmts_per_fam.tsv"
        func_sum_tsv = shm / "s1_func_summary.tsv"
        func_seq_tsv = shm / "s1_func_seq_summary.tsv"
        func_chk_tsv = shm / "s1_func_checks.tsv"
        hom_brk_tsv = shm / "s1_hom_breakdown.tsv"

        sql_3 = f"""
SET threads = 48;
SET memory_limit = '200GB';
SET temp_directory = '{ddb_tmp}';

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE tier_err AS
SELECT statement_kind, stratum, tier, TRY_CAST(NULLIF(stated_error_dev, '') AS FLOAT) AS stated_error_dev
FROM read_csv('{err_rows_tsv}', delim='\t', header=true, all_varchar=true);
CREATE TEMP TABLE seq_base AS SELECT fam_id, top_v95_mf_go, n_v95_mf_ia2_ge50, v961_has_ec4 FROM read_parquet('{SHARED}/v95_seq_baseline_nonbanned.parquet');
CREATE TEMP TABLE go_dag AS
SELECT column0 AS child_go, column1 AS anc_go
FROM read_csv('{SHARED}/refs_ctx/go-dag.tsv', delim='\t', header=false, skip=1, quote='', escape='', columns={{'column0':'VARCHAR','column1':'VARCHAR'}});

COPY (
    SELECT
        f.fam_id, f.stratum, f.arm,
        'SAME_POSITION_FUNCTION' AS assertion_type,
        f.statement_kind, f.statement, f.rank_for_fam,
        f.n_supporting_partners, f.top_partner_fam_id, f.supporting_partner_fams,
        f.n_genera, f.n_families_tax, f.n_phyla, f.n_lineages, f.is_single_genus,
        f.all_partners_non_homologous, f.any_partner_homologous,
        f.vote_frac, f.min_cooccur_frac,
        LEAST(1.0, f.raw_score)::FLOAT AS score,
        f.tier,
        te.stated_error_dev::FLOAT AS stated_error_dev,
        CASE WHEN b.fam_id IS NOT NULL THEN NULL
             WHEN sb.top_v95_mf_go IS NOT NULL THEN sb.top_v95_mf_go ELSE 'none' END AS seq_only_call,
        CASE WHEN b.fam_id IS NOT NULL THEN 'REDACTED_EVAL_SET'
             WHEN f.statement_kind = 'EC4' AND COALESCE(sb.v961_has_ec4, false) THEN 'confirms_or_overlaps_ec4'
             WHEN sb.n_v95_mf_ia2_ge50 IS NULL OR sb.n_v95_mf_ia2_ge50 = 0 THEN 'new'
             WHEN f.statement_kind = 'GO_MF' AND (sb.top_v95_mf_go = f.statement OR d_conf.child_go IS NOT NULL) THEN 'confirms'
             WHEN f.statement_kind = 'GO_MF' AND d_spec.child_go IS NOT NULL THEN 'more_specific'
             WHEN f.statement_kind = 'GO_MF' THEN 'contradicts'
             ELSE 'not_comparable_vs_v95_gomf' END AS seq_comparison
    FROM read_parquet('{raw_func_pq}') f
    LEFT JOIN ban_all b ON f.fam_id = b.fam_id
    LEFT JOIN tier_err te ON f.statement_kind = te.statement_kind AND f.stratum = te.stratum AND f.tier = te.tier
    LEFT JOIN seq_base sb ON f.fam_id = sb.fam_id
    LEFT JOIN go_dag d_conf ON sb.top_v95_mf_go = d_conf.child_go AND f.statement = d_conf.anc_go
    LEFT JOIN go_dag d_spec ON f.statement = d_spec.child_go AND sb.top_v95_mf_go = d_spec.anc_go
) TO '{out_func_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT arm, has_seq_sim_dmnd_1e3, has_struct_sim_foldseek, COUNT(*)::BIGINT AS n_directed_rows
    FROM read_parquet('{pairs_pq}')
    GROUP BY 1, 2, 3 ORDER BY 1, 2, 3
) TO '{hom_brk_tsv}' (HEADER true, DELIMITER '\t');

-- Statements per target family (REVIEW_scorer.md S1!)
COPY (
    WITH per_fam AS (
        SELECT arm, all_partners_non_homologous, statement_kind, fam_id, COUNT(*)::INTEGER AS n_stmts
        FROM read_parquet('{out_func_pq}')
        WHERE tier IN ('T1_STRONG_NONHOM_GE3GEN', 'T2_MODERATE_NONHOM_GE2GEN', 'T3_WEAK_NONHOM_GE2GEN')
        GROUP BY 1, 2, 3, 4
    )
    SELECT arm, all_partners_non_homologous, statement_kind,
           COUNT(*)::BIGINT AS n_target_fams,
           ROUND(AVG(n_stmts), 3) AS mean_stmts_per_fam,
           MEDIAN(n_stmts) AS median_stmts_per_fam
    FROM per_fam
    GROUP BY 1, 2, 3 ORDER BY 1, 2, 3
) TO '{stmt_per_fam_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, tier, stratum,
           COUNT(*)::BIGINT AS n_rows, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{out_func_pq}')
    WHERE rank_for_fam = 1
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{func_sum_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, tier, seq_comparison,
           COUNT(*)::BIGINT AS n_rows, COUNT(DISTINCT fam_id)::BIGINT AS n_fams
    FROM read_parquet('{out_func_pq}')
    WHERE rank_for_fam = 1 AND all_partners_non_homologous AND NOT is_single_genus
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{func_seq_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT
        (SELECT COUNT(*) FROM read_parquet('{pairs_pq}'))::BIGINT AS total_pair_rows,
        (SELECT COUNT(*) FROM read_parquet('{out_func_pq}'))::BIGINT AS total_func_rows,
        (SELECT COUNT(*) FROM read_parquet('{out_func_pq}') f INNER JOIN ban_all b ON f.top_partner_fam_id = b.fam_id)::BIGINT AS banned_top_donor_leaks,
        (SELECT COUNT(*) FROM read_parquet('{out_func_pq}') f INNER JOIN ban_all b ON f.fam_id = b.fam_id
         WHERE f.seq_only_call IS NOT NULL OR f.seq_comparison != 'REDACTED_EVAL_SET')::BIGINT AS banned_seq_leaks
) TO '{func_chk_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_3.encode(), check=True)
        chk_row = list(csv.DictReader(open(func_chk_tsv), delimiter="\t"))[0]
        assert int(chk_row["banned_top_donor_leaks"]) == 0, f"Banned donor leak: {chk_row}"
        assert int(chk_row["banned_seq_leaks"]) == 0, f"Banned seq leak: {chk_row}"

        # Clean up DIAMOND input temp shards & DB (keep dmnd_hits & cand pairs until freeze job after checkpoint GO!)
        shutil.rmtree(S1_WORK / "dmnd_q_shards", ignore_errors=True)
        (S1_WORK / "s1_cand_reps.dmnd").unlink(missing_ok=True)

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "parquet_integrity_checks": chk_row,
            "homology_flag_breakdown": list(csv.DictReader(open(hom_brk_tsv), delimiter="\t")),
            "pair_summary": list(csv.DictReader(open(pair_sum_tsv), delimiter="\t")),
            "dev_tier_calibration_and_val_pooled": tier_err_report,
            "dev_tier_calibration_per_stratum_used_in_parquet": per_stratum_err_report,
            "dev_val_by_annot_regime": {
                f"{k[0]}|{k[1]}|{k[2]}": {"ok": v[0], "n": v[1], "acc": round(v[0] / v[1], 4) if v[1] else None}
                for k, v in sorted(va_by_regime.items())
            },
            "dev_acc_by_arm_nonhom_ge2gen": {
                f"{k[0]}|{k[1]}|{k[2]}": {"ok": v[0], "n": v[1], "acc": round(v[0] / v[1], 4) if v[1] else None}
                for k, v in sorted(arm_dev_acc.items())
            },
            "dev_partner_ceiling_audit": list(csv.DictReader(open(dev_ceil_tsv), delimiter="\t")),
            "statements_per_target_family": list(csv.DictReader(open(stmt_per_fam_tsv), delimiter="\t")),
            "func_top1_counts_by_arm_kind_tier_stratum": list(csv.DictReader(open(func_sum_tsv), delimiter="\t")),
            "func_top1_seq_comparison": list(csv.DictReader(open(func_seq_tsv), delimiter="\t")),
            "outputs": {
                "s1_partner_pairs.parquet": {"bytes": pairs_pq.stat().st_size, "sha256": sha256_file(pairs_pq)},
                "s1_function_calls.parquet": {"bytes": out_func_pq.stat().st_size, "sha256": sha256_file(out_func_pq)},
            },
        }
        with open(S1_WORK / "s1_02_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print("=== S1 DEV VAL BY ANNOT REGIME (T1 & T2) ===", flush=True)
        for k, v in sorted(audit["dev_val_by_annot_regime"].items()):
            if "T1_" in k or "T2_" in k:
                print(f"  {k:65s}: {v}", flush=True)
        print(f"=== DONE S1 Step 02c in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)
        shutil.rmtree(shm, ignore_errors=True)


if __name__ == "__main__":
    main()
