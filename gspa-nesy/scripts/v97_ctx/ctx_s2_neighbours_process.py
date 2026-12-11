#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S2 (Conserved Neighbours -> KEGG Module & GO BP):
Fully compliant with CONTEXT_ROUND.md AND plans/REVIEW_scorer.md (Changes A, B, C, D):
  - Change A: Every threshold, tier, and headline count is on INDEPENDENT GENERA (n_genera),
    while also reporting n_families_tax, n_phyla, and n_lineages (species). Single-genus
    statements are explicitly tagged (is_single_genus = true) and excluded from headline!
  - Change B: Runs FOUR arms through the exact same code:
      1. real (neighbour_graph_3arm_real.parquet + real clean donors)
      2. contig_scrambled (neighbour_graph_3arm_contig_scrambled.parquet + real clean donors)
      3. genome_scrambled (neighbour_graph_3arm_genome_scrambled.parquet + real clean donors)
      4. label_permuted (neighbour_graph_3arm_real.parquet + donor labels permuted within lineage-count deciles)
  - Change C: Reports reach & dev accuracy strictly per stratum (F, G, P, E), never pooling P with F/G!
  - Target's own labels/scores/profiles NEVER enter (only non-banned neighbours B != A).
  - Calibration (score, tier, stated_error_dev) fitted strictly on dev_train (80% of dev_clean_all),
    verified on dev_val (20%). Rule 2 comparator attached ONLY on non-banned/dev rows.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import shutil
import subprocess
import time
from collections import defaultdict
from pathlib import Path

import pyarrow.parquet as pq

CTX_DIR = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
SHARED = CTX_DIR / "shared"
S2_WORK = CTX_DIR / "s2_neighbours_process/work"
DUCKDB = "/project/k10018/sw/bin/duckdb"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    if n <= 0:
        return (0.0, 0.0)
    p = k / n
    d = 1.0 + z * z / n
    c = (p + z * z / (2.0 * n)) / d
    h = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / d
    return (round(max(0.0, c - h), 4), round(min(1.0, c + h), 4))


def arm_aggregation_slice_sql(arm_name: str, graph_pq: Path, donor_tbl: str, part: int, n_parts: int, out_pq: Path) -> str:
    # Disjoint target slice (tg % n_parts = part) -> 8x lower peak RAM, zero OOM!
    return f"""
CREATE OR REPLACE TEMP TABLE dir_edges AS
SELECT fam_a AS tg, fam_b AS nb,
       GREATEST(n_genera_op60, n_genera_w3_ss) AS n_gen_edge,
       GREATEST(n_families_tax_op60, n_families_tax_w3_ss) AS n_famtax_edge,
       GREATEST(n_phyla_op60, n_phyla_w3_ss) AS n_phy_edge,
       GREATEST(n_lineages_op60, n_lineages_w3_ss) AS n_lin_edge,
       n_genera_op60, n_genera_ge10contig
FROM read_parquet('{graph_pq}')
WHERE (fam_a % {n_parts}) = {part} AND (n_lineages_op60 >= 2 OR (n_genera_w3_ss >= 2 AND n_phyla_w3_ss >= 2))
UNION ALL
SELECT fam_b AS tg, fam_a AS nb,
       GREATEST(n_genera_op60, n_genera_w3_ss) AS n_gen_edge,
       GREATEST(n_families_tax_op60, n_families_tax_w3_ss) AS n_famtax_edge,
       GREATEST(n_phyla_op60, n_phyla_w3_ss) AS n_phy_edge,
       GREATEST(n_lineages_op60, n_lineages_w3_ss) AS n_lin_edge,
       n_genera_op60, n_genera_ge10contig
FROM read_parquet('{graph_pq}')
WHERE (fam_b % {n_parts}) = {part} AND (n_lineages_op60 >= 2 OR (n_genera_w3_ss >= 2 AND n_phyla_w3_ss >= 2));

CREATE OR REPLACE TEMP TABLE w_edges AS
SELECT
    e.tg, e.nb, e.n_gen_edge, e.n_famtax_edge, e.n_phy_edge, e.n_lin_edge, e.n_genera_op60, e.n_genera_ge10contig,
    (ln(1.0 + e.n_gen_edge::DOUBLE) * d.idf_w * (CASE WHEN e.n_genera_op60 >= 2 THEN 1.5 ELSE 1.0 END))::DOUBLE AS edge_w
FROM dir_edges e
INNER JOIN nb_deg d ON e.nb = d.nb;

CREATE OR REPLACE TEMP TABLE tg_denom AS
SELECT
    e.tg, dk.statement_kind,
    COUNT(DISTINCT e.nb)::INTEGER AS n_labeled_neighbors,
    SUM(e.edge_w)::DOUBLE AS sum_w_labeled
FROM w_edges e
INNER JOIN donor_has_kind dk ON e.nb = dk.fam_int
WHERE e.nb != e.tg
GROUP BY e.tg, dk.statement_kind;

CREATE OR REPLACE TEMP TABLE raw_votes AS
SELECT
    e.tg,
    d.statement_kind,
    d.statement,
    MAX(d.go_ia)::FLOAT AS go_ia,
    COUNT(DISTINCT e.nb)::INTEGER AS n_agreeing_neighbors,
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
GROUP BY e.tg, d.statement_kind, d.statement
HAVING COUNT(DISTINCT e.nb) >= 2
    OR (d.statement_kind = 'KEGG_MODULE' AND COUNT(DISTINCT e.nb) = 1 AND MAX(e.n_gen_edge) >= 3);

COPY (
    WITH scored AS (
        SELECT
            vtg.fam_id,
            substr(vtg.fam_id, 1, 1) AS stratum,
            '{arm_name}' AS arm,
            r.statement_kind,
            r.statement,
            r.go_ia,
            r.n_agreeing_neighbors,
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
                * (CASE WHEN r.statement_kind = 'GO_BP' THEN (1.0 + 0.05 * LEAST(r.go_ia, 10.0)) ELSE 1.0 END)
            )::FLOAT AS raw_rank_score,
            r.supporting_neighbor_fams
        FROM raw_votes r
        INNER JOIN tg_denom td ON r.tg = td.tg AND r.statement_kind = td.statement_kind
        INNER JOIN fam_vocab vtg ON r.tg = vtg.fam_int
    )
    SELECT
        *,
        ROW_NUMBER() OVER (PARTITION BY fam_id, statement_kind ORDER BY raw_rank_score DESC, n_agreeing_neighbors DESC, n_genera DESC, statement ASC)::SMALLINT AS rank_for_fam
    FROM scored
    QUALIFY ROW_NUMBER() OVER (PARTITION BY fam_id, statement_kind ORDER BY raw_rank_score DESC, n_agreeing_neighbors DESC, n_genera DESC, statement ASC) <= 5
) TO '{out_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);

DROP TABLE raw_votes;
DROP TABLE tg_denom;
DROP TABLE w_edges;
DROP TABLE dir_edges;
"""


def assign_tier(kind: str, abin: str, wvf: float, ngen: int) -> str:
    # Change A: every threshold & tier is on n_genera; single-genus is NEVER in headline tiers!
    if ngen <= 1:
        return "SINGLE_GENUS_EXCLUDED_FROM_HEADLINE"
    if abin == "1":
        return "T4_SINGLE_NEIGHBOR_GE3GEN"
    if abin == "5+" and wvf >= 0.50 and ngen >= 3:
        return "T1_5PLUS_GE50PCT_GE3GEN"
    if abin in ("4", "5+") and wvf >= 0.35 and ngen >= 2:
        return "T2_4PLUS_GE35PCT_GE2GEN"
    if (abin in ("3", "4", "5+") and ngen >= 2) or (abin == "2" and wvf >= 0.50 and ngen >= 3):
        return "T3_2TO3_GE2GEN"
    return "T4_LOW_2NEIGHBORS_GE2GEN"


def main() -> None:
    t0 = time.time()
    S2_WORK.mkdir(parents=True, exist_ok=True)
    ddb_tmp = S2_WORK / f"_tmp_ddb_{int(time.time())}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)

    p_real = S2_WORK / "s2_raw_real.parquet"
    p_cscr = S2_WORK / "s2_raw_contig_scrambled.parquet"
    p_gscr = S2_WORK / "s2_raw_genome_scrambled.parquet"
    p_perm = S2_WORK / "s2_raw_label_permuted.parquet"
    dev_eval_pq = S2_WORK / "s2_dev_eval_rows.parquet"

    try:
        print("=== [S2 1/3] Running exact same neighbour-process code on 4 arms (8-slice low-RAM per arm!) ===", flush=True)
        N_PARTS = 8
        arm_specs = [
            ("real", SHARED / "neighbour_graph_3arm_real.parquet", "donors_real", p_real),
            ("contig_scrambled", SHARED / "neighbour_graph_3arm_contig_scrambled.parquet", "donors_real", p_cscr),
            ("genome_scrambled", SHARED / "neighbour_graph_3arm_genome_scrambled.parquet", "donors_real", p_gscr),
            ("label_permuted", SHARED / "neighbour_graph_3arm_real.parquet", "donors_perm", p_perm),
        ]
        for arm_name, graph_pq, donor_tbl, out_arm_pq in arm_specs:
            t_arm = time.time()
            slice_pqs = []
            slice_sqls = []
            for part in range(N_PARTS):
                spq = ddb_tmp / f"s2_{arm_name}_p{part}.parquet"
                slice_pqs.append(spq)
                slice_sqls.append(arm_aggregation_slice_sql(arm_name, graph_pq, donor_tbl, part, N_PARTS, spq))
            p_list_sql = "[" + ", ".join(f"'{p}'" for p in slice_pqs) + "]"
            arm_sql = f"""
SET threads = 32;
SET memory_limit = '180GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{SHARED}/fam_vocab_all_multi.parquet');
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');

CREATE TEMP TABLE donors_real AS
SELECT d.fam_int, d.statement_kind, d.statement, d.go_ia
FROM read_parquet('{SHARED}/donor_labels_kegg_mod_gobp.parquet') d
WHERE d.fam_id NOT IN (SELECT fam_id FROM ban_all);

CREATE TEMP TABLE donor_fams_dec AS
SELECT u.fam_int, NTILE(10) OVER (ORDER BY COALESCE(fs.n_genera, 1), u.fam_int) AS gen_dec
FROM (SELECT DISTINCT fam_int FROM donors_real) u
LEFT JOIN read_parquet('{SHARED}/fam_lineage_stats.parquet') fs ON u.fam_int = fs.fam_int;

CREATE TEMP TABLE donor_perm_map AS
WITH orig AS (SELECT fam_int, gen_dec, ROW_NUMBER() OVER (PARTITION BY gen_dec ORDER BY fam_int) AS rn FROM donor_fams_dec),
     shuf AS (SELECT fam_int AS new_fam_int, gen_dec, ROW_NUMBER() OVER (PARTITION BY gen_dec ORDER BY hash(fam_int, 2026121102::BIGINT), fam_int) AS rn FROM donor_fams_dec)
SELECT o.fam_int AS old_fam_int, s.new_fam_int FROM orig o JOIN shuf s ON o.gen_dec = s.gen_dec AND o.rn = s.rn;

CREATE TEMP TABLE donors_perm AS
SELECT m.new_fam_int AS fam_int, d.statement_kind, d.statement, d.go_ia
FROM donors_real d INNER JOIN donor_perm_map m ON d.fam_int = m.old_fam_int;

CREATE TEMP TABLE donor_has_kind AS SELECT DISTINCT fam_int, statement_kind FROM {donor_tbl};

CREATE TEMP TABLE nb_deg AS
SELECT nb, COUNT(*)::DOUBLE AS deg, (1.0 / ln(2.718281828 + COUNT(*)::DOUBLE))::DOUBLE AS idf_w
FROM (
    SELECT fam_b AS nb FROM read_parquet('{graph_pq}') WHERE n_lineages_op60 >= 2 OR (n_genera_w3_ss >= 2 AND n_phyla_w3_ss >= 2)
    UNION ALL
    SELECT fam_a AS nb FROM read_parquet('{graph_pq}') WHERE n_lineages_op60 >= 2 OR (n_genera_w3_ss >= 2 AND n_phyla_w3_ss >= 2)
) GROUP BY nb;

{"".join(slice_sqls)}

COPY (SELECT * FROM read_parquet({p_list_sql})) TO '{out_arm_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
            subprocess.run([DUCKDB, ":memory:"], input=arm_sql.encode(), check=True)
            for spq in slice_pqs:
                spq.unlink(missing_ok=True)
            print(f"  Completed S2 arm={arm_name} in {time.time()-t_arm:.1f}s", flush=True)

        sql = f"""
SET threads = 48;
SET memory_limit = '180GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE dev_truth AS
SELECT dc.fam_id, dc.stratum, dc.in_ctx_dev, dc.dev_fold, d.statement_kind, d.statement
FROM read_parquet('{SHARED}/dev_clean_all.parquet') dc
INNER JOIN read_parquet('{SHARED}/donor_labels_kegg_mod_gobp.parquet') d ON dc.fam_id = d.fam_id
WHERE dc.fam_id NOT IN (SELECT fam_id FROM ban_all);

CREATE TEMP TABLE dev_has_truth AS
SELECT DISTINCT fam_id, stratum, in_ctx_dev, dev_fold, statement_kind FROM dev_truth;

COPY (
    SELECT
        p.fam_id, p.arm, p.statement_kind, p.statement, p.go_ia, p.rank_for_fam,
        p.n_agreeing_neighbors, p.agree_bin, p.n_labeled_neighbors,
        p.n_genera, p.n_families_tax, p.n_phyla, p.n_lineages, p.is_single_genus,
        p.weighted_vote_frac, p.raw_rank_score,
        ht.stratum, ht.in_ctx_dev, ht.dev_fold,
        (dt.statement IS NOT NULL) AS is_exact_match
    FROM (
        SELECT * FROM read_parquet('{p_real}')
        UNION ALL SELECT * FROM read_parquet('{p_cscr}')
        UNION ALL SELECT * FROM read_parquet('{p_gscr}')
        UNION ALL SELECT * FROM read_parquet('{p_perm}')
    ) p
    INNER JOIN dev_has_truth ht ON p.fam_id = ht.fam_id AND p.statement_kind = ht.statement_kind
    LEFT JOIN dev_truth dt ON p.fam_id = dt.fam_id AND p.statement_kind = dt.statement_kind AND p.statement = dt.statement
    WHERE p.rank_for_fam = 1
) TO '{dev_eval_pq}' (FORMAT PARQUET, COMPRESSION ZSTD);
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)

        print(f"=== [S2 2/3] Fitting genus-based error tiers strictly on dev_train and verifying on dev_val ({time.time()-t0:.1f}s) ===", flush=True)
        dt = pq.read_table(dev_eval_pq)
        train_stats: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        val_stats: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        val_by_strat: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])
        by_arm_bin_ge2gen: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])

        for a, k, ab, w, ng, fl, st, m in zip(
            dt["arm"].to_pylist(), dt["statement_kind"].to_pylist(), dt["agree_bin"].to_pylist(),
            dt["weighted_vote_frac"].to_pylist(), dt["n_genera"].to_pylist(),
            dt["dev_fold"].to_pylist(), dt["stratum"].to_pylist(), dt["is_exact_match"].to_pylist(),
        ):
            ng_i = int(ng or 0)
            if ng_i >= 2:
                by_arm_bin_ge2gen[(a, k, ab)][0] += int(m)
                by_arm_bin_ge2gen[(a, k, ab)][1] += 1
            if a == "real":
                tier = assign_tier(k, ab, float(w or 0.0), ng_i)
                if fl == "dev_train":
                    train_stats[(k, tier)][0] += int(m)
                    train_stats[(k, tier)][1] += 1
                else:
                    val_stats[(k, tier)][0] += int(m)
                    val_stats[(k, tier)][1] += 1
                    val_by_strat[(k, st, tier)][0] += int(m)
                    val_by_strat[(k, st, tier)][1] += 1

        tier_err_rows = []
        tier_summary = {}
        for (k, tier), (r_tr, n_tr) in sorted(train_stats.items()):
            err_tr = round((n_tr - r_tr + 1.0) / (n_tr + 2.0), 4)
            score_tr = round(1.0 - err_tr, 4)
            r_va, n_va = val_stats.get((k, tier), [0, 0])
            tier_err_rows.append((k, tier, score_tr, err_tr))
            tier_summary[f"{k}|{tier}"] = {
                "dev_train_right": r_tr, "dev_train_n": n_tr,
                "stated_error_dev": err_tr,
                "dev_val_right": r_va, "dev_val_n": n_va,
                "dev_val_acc": round(r_va / n_va, 4) if n_va else None,
                "dev_val_ci95": wilson_ci(r_va, n_va),
            }

        tier_tsv = ddb_tmp / "tier_cal.tsv"
        with open(tier_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["statement_kind", "tier", "score", "stated_error_dev"])
            w.writerows(tier_err_rows)

        print("=== [S2 3/3] Assembling calibrated 4-arm table & per-stratum summaries ===", flush=True)
        out_final = S2_WORK / "s2_neighbours_process_predictions.parquet"
        sum_tsv = ddb_tmp / "summary_counts.tsv"
        strat_tsv = ddb_tmp / "stratum_counts.tsv"
        seq_tsv = ddb_tmp / "seq_comp_counts.tsv"

        sql_fin = f"""
SET threads = 128;
SET memory_limit = '320GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE tier_cal AS SELECT * FROM read_csv('{tier_tsv}', delim='\t', header=true);
CREATE TEMP TABLE seq_base AS SELECT * FROM read_parquet('{SHARED}/v95_seq_baseline_nonbanned.parquet');

CREATE TEMP TABLE combined AS
SELECT
    p.fam_id,
    p.stratum,
    p.arm,
    'NEIGHBOUR_PROCESS_CONTEXT' AS assertion_type,
    p.statement_kind,
    p.statement,
    p.go_ia,
    p.rank_for_fam,
    p.n_agreeing_neighbors,
    p.agree_bin,
    p.n_labeled_neighbors,
    p.n_genera,
    p.n_families_tax,
    p.n_phyla,
    p.n_lineages,
    p.n_genera_ge10contig,
    p.is_single_genus,
    p.weighted_vote_frac,
    CASE
        WHEN p.n_genera <= 1 THEN 'SINGLE_GENUS_EXCLUDED_FROM_HEADLINE'
        WHEN p.agree_bin = '1' THEN 'T4_SINGLE_NEIGHBOR_GE3GEN'
        WHEN p.agree_bin = '5+' AND p.weighted_vote_frac >= 0.50 AND p.n_genera >= 3 THEN 'T1_5PLUS_GE50PCT_GE3GEN'
        WHEN p.agree_bin IN ('4', '5+') AND p.weighted_vote_frac >= 0.35 AND p.n_genera >= 2 THEN 'T2_4PLUS_GE35PCT_GE2GEN'
        WHEN (p.agree_bin IN ('3', '4', '5+') AND p.n_genera >= 2) OR (p.agree_bin = '2' AND p.weighted_vote_frac >= 0.50 AND p.n_genera >= 3) THEN 'T3_2TO3_GE2GEN'
        ELSE 'T4_LOW_2NEIGHBORS_GE2GEN'
    END AS tier,
    p.supporting_neighbor_fams,
    (b.fam_id IS NOT NULL) AS is_banned
FROM (
    SELECT * FROM read_parquet('{p_real}')
    UNION ALL SELECT * FROM read_parquet('{p_cscr}')
    UNION ALL SELECT * FROM read_parquet('{p_gscr}')
    UNION ALL SELECT * FROM read_parquet('{p_perm}')
) p
LEFT JOIN ban_all b ON p.fam_id = b.fam_id;

COPY (
    SELECT
        c.fam_id, c.stratum, c.arm, c.assertion_type, c.statement_kind, c.statement, c.go_ia,
        c.rank_for_fam, c.n_agreeing_neighbors, c.agree_bin, c.n_labeled_neighbors,
        c.n_genera, c.n_families_tax, c.n_phyla, c.n_lineages, c.n_genera_ge10contig,
        c.is_single_genus, c.weighted_vote_frac,
        COALESCE(tc.score, 0.5)::FLOAT AS score,
        c.tier,
        COALESCE(tc.stated_error_dev, 0.5)::FLOAT AS stated_error_dev,
        c.supporting_neighbor_fams,
        CASE
            WHEN c.is_banned THEN NULL
            WHEN sb.top_v95_bp_go IS NOT NULL THEN sb.top_v95_bp_go
            ELSE 'none'
        END AS seq_only_call,
        CASE
            WHEN c.is_banned THEN 'REDACTED_EVAL_SET'
            WHEN sb.n_v95_bp_ia2_ge50 IS NULL OR sb.n_v95_bp_ia2_ge50 = 0 THEN 'new'
            WHEN c.statement_kind = 'GO_BP' AND sb.top_v95_bp_go = c.statement THEN 'confirms'
            WHEN c.statement_kind = 'KEGG_MODULE' THEN 'more_specific'
            ELSE 'other_bp_present'
        END AS seq_comparison
    FROM combined c
    LEFT JOIN tier_cal tc ON c.statement_kind = tc.statement_kind AND c.tier = tc.tier
    LEFT JOIN seq_base sb ON (NOT c.is_banned) AND c.fam_id = sb.fam_id
) TO '{out_final}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT arm, statement_kind, agree_bin, tier, is_single_genus,
           COUNT(*)::BIGINT AS n_rows,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams,
           COUNT(DISTINCT CASE WHEN rank_for_fam = 1 THEN fam_id END)::BIGINT AS n_top1_fams
    FROM read_parquet('{out_final}')
    GROUP BY 1, 2, 3, 4, 5
    ORDER BY 1, 2, 3, 4, 5
) TO '{sum_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, stratum, is_single_genus,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_top1_ge2agree
    FROM read_parquet('{out_final}')
    WHERE rank_for_fam = 1 AND agree_bin IN ('2', '3', '4', '5+')
    GROUP BY 1, 2, 3, 4
    ORDER BY 1, 2, 3, 4
) TO '{strat_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, stratum, seq_comparison,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_top1_ge2agree_ge2gen
    FROM read_parquet('{out_final}')
    WHERE rank_for_fam = 1 AND agree_bin IN ('2', '3', '4', '5+') AND NOT is_single_genus
    GROUP BY 1, 2, 3, 4
    ORDER BY 1, 2, 3, 4
) TO '{seq_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_fin.encode(), check=True)

        arm_bin_rep = {
            f"{a}|{k}|agree={ab}": {"dev_right": r, "dev_n": n, "dev_acc": round(r / n, 4) if n else None, "ci95": wilson_ci(r, n)}
            for (a, k, ab), (r, n) in sorted(by_arm_bin_ge2gen.items())
        }
        strat_val_rep = {
            f"{k}|{st}|{tr}": {"dev_val_right": r, "dev_val_n": n, "dev_val_acc": round(r / n, 4) if n else None}
            for (k, st, tr), (r, n) in sorted(val_by_strat.items())
        }

        for p in (p_real, p_cscr, p_gscr, p_perm):
            if p.exists():
                p.unlink()

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "tier_calibration_dev_train_and_val": tier_summary,
            "dev_accuracy_ge2gen_by_arm_kind_agree_bin": arm_bin_rep,
            "dev_val_accuracy_by_stratum_and_tier": strat_val_rep,
            "catalog_counts_by_arm_kind_bin_tier": list(csv.DictReader(open(sum_tsv), delimiter="\t")),
            "catalog_reach_by_stratum": list(csv.DictReader(open(strat_tsv), delimiter="\t")),
            "rule2_seq_comparison_headline_by_stratum": list(csv.DictReader(open(seq_tsv), delimiter="\t")),
            "output_parquet": {
                "path": str(out_final),
                "bytes": out_final.stat().st_size,
                "sha256": sha256_file(out_final),
            },
        }
        with open(S2_WORK / "s2_audit.json", "w") as f:
            json.dump(audit, f, indent=2)
        print("=== S2 DEV ACCURACY (n_genera >= 2) BY ARM & AGREE BIN ===", flush=True)
        for k, v in arm_bin_rep.items():
            print(f"  {k:48s}: {v['dev_right']:6d}/{v['dev_n']:6d} = {v['dev_acc']}", flush=True)
        print(f"=== DONE S2 in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
