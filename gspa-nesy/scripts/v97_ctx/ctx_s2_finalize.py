#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S2 Fast Finalize (pure hash equi-joins + GO-DAG seq_comparison + direct recount):
Reuses the 4 already-completed raw arm parquets (`s2_raw_{real,contig_scrambled,genome_scrambled,label_permuted}.parquet`)
and `s2_dev_eval_rows.parquet` from `ctx_s2_neighbours_process.py` (job 16602866), eliminating the non-equi LEFT JOIN
bottleneck (`ON (NOT c.is_banned) AND c.fam_id = sb.fam_id` -> pure hash equi-join `ON c.fam_id = sb.fam_id`, since
`v95_seq_baseline_nonbanned.parquet` already physically excludes all 165,902 banned families!), adding exact GO-DAG
ancestor/descendant `seq_comparison` (`new`, `confirms`, `more_specific`, `contradicts`, `REDACTED_EVAL_SET`), and
recounting ALL reported summaries directly from `s2_neighbours_process_predictions.parquet` with 0-leak asserts!
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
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


def wilson_ci(k: int, n: int) -> list[float]:
    if n <= 0:
        return [0.0, 1.0]
    z = 1.959963984540054
    p = k / n
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    hw = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return [round(max(0.0, ctr - hw), 4), round(min(1.0, ctr + hw), 4)]


def assign_tier(kind: str, agree_bin: str, wvf: float, n_gen: int) -> str:
    if n_gen <= 1:
        return "SINGLE_GENUS_EXCLUDED_FROM_HEADLINE"
    if agree_bin == "1":
        return "T4_SINGLE_NEIGHBOR_GE3GEN"
    if agree_bin == "5+" and wvf >= 0.50 and n_gen >= 3:
        return "T1_5PLUS_GE50PCT_GE3GEN"
    if agree_bin in ("4", "5+") and wvf >= 0.35 and n_gen >= 2:
        return "T2_4PLUS_GE35PCT_GE2GEN"
    if (agree_bin in ("3", "4", "5+") and n_gen >= 2) or (agree_bin == "2" and wvf >= 0.50 and n_gen >= 3):
        return "T3_2TO3_GE2GEN"
    return "T4_LOW_2NEIGHBORS_GE2GEN"


def main() -> None:
    t0 = time.time()
    p_real = S2_WORK / "s2_raw_real.parquet"
    p_cscr = S2_WORK / "s2_raw_contig_scrambled.parquet"
    p_gscr = S2_WORK / "s2_raw_genome_scrambled.parquet"
    p_perm = S2_WORK / "s2_raw_label_permuted.parquet"
    dev_eval_pq = S2_WORK / "s2_dev_eval_rows.parquet"
    for p in (p_real, p_cscr, p_gscr, p_perm, dev_eval_pq):
        assert p.exists() and p.stat().st_size > 0, f"Missing raw S2 input: {p}"

    ddb_tmp = S2_WORK / f"_tmp_ddb_fin_{os.getpid()}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    shm = Path(f"/dev/shm/ctx_s2_fin_{os.getpid()}")
    shm.mkdir(parents=True, exist_ok=True)

    try:
        print("=== [S2 FIN 1/2] Fitting per-stratum genus-based error tiers strictly on dev_train and verifying on dev_val ===", flush=True)
        dt = pq.read_table(dev_eval_pq)
        train_stats: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        val_stats: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
        train_by_strat: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])
        val_by_strat: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])
        ctx_dev_by_strat: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])
        by_arm_bin_ge2gen: dict[tuple[str, str, str], list[int]] = defaultdict(lambda: [0, 0])
        dev_pool_src = defaultdict(int)

        for a, k, ab, w, ng, fl, st, ic, m in zip(
            dt["arm"].to_pylist(), dt["statement_kind"].to_pylist(), dt["agree_bin"].to_pylist(),
            dt["weighted_vote_frac"].to_pylist(), dt["n_genera"].to_pylist(),
            dt["dev_fold"].to_pylist(), dt["stratum"].to_pylist(),
            dt["in_ctx_dev"].to_pylist(), dt["is_exact_match"].to_pylist(),
        ):
            ng_i = int(ng or 0)
            if ng_i >= 2:
                by_arm_bin_ge2gen[(a, k, ab)][0] += int(m)
                by_arm_bin_ge2gen[(a, k, ab)][1] += 1
            if a == "real":
                tier = assign_tier(k, ab, float(w or 0.0), ng_i)
                dev_pool_src[(k, bool(ic), st)] += 1
                if bool(ic):
                    ctx_dev_by_strat[(k, st, tier)][0] += int(m)
                    ctx_dev_by_strat[(k, st, tier)][1] += 1
                if fl == "dev_train":
                    train_stats[(k, tier)][0] += int(m)
                    train_stats[(k, tier)][1] += 1
                    train_by_strat[(k, st, tier)][0] += int(m)
                    train_by_strat[(k, st, tier)][1] += 1
                else:
                    val_stats[(k, tier)][0] += int(m)
                    val_stats[(k, tier)][1] += 1
                    val_by_strat[(k, st, tier)][0] += int(m)
                    val_by_strat[(k, st, tier)][1] += 1

        tier_err_rows = []
        tier_summary = {}
        pooled_err_map: dict[tuple[str, str], tuple[float, float]] = {}
        for (k, tier), (r_tr, n_tr) in sorted(train_stats.items()):
            err_tr = round((n_tr - r_tr + 1.0) / (n_tr + 2.0), 4)
            score_tr = round(1.0 - err_tr, 4)
            pooled_err_map[(k, tier)] = (score_tr, err_tr)
            r_va, n_va = val_stats.get((k, tier), [0, 0])
            tier_err_rows.append((k, tier, score_tr, err_tr))
            tier_summary[f"{k}|{tier}"] = {
                "dev_train_right": r_tr, "dev_train_n": n_tr,
                "stated_error_dev_pooled": err_tr,
                "dev_val_right": r_va, "dev_val_n": n_va,
                "dev_val_acc": round(r_va / n_va, 4) if n_va else None,
                "dev_val_ci95": wilson_ci(r_va, n_va),
            }

        # Per-stratum stated_error_dev fitted strictly on dev_train (ctx-s2 verdict Change 2: avoids understating GO T1 error on P!)
        strat_err_rows = []
        per_stratum_tier_summary = {}
        for (k, tier), (sc_p, err_p) in sorted(pooled_err_map.items()):
            for st in ("E", "F", "G", "P", "R"):
                r_tr, n_tr = train_by_strat.get((k, st, tier), [0, 0])
                r_va, n_va = val_by_strat.get((k, st, tier), [0, 0])
                r_cx, n_cx = ctx_dev_by_strat.get((k, st, tier), [0, 0])
                if n_tr >= 20:
                    err_s = round((n_tr - r_tr + 1.0) / (n_tr + 2.0), 4)
                    sc_s = round(1.0 - err_s, 4)
                    used_fallback = False
                else:
                    err_s, sc_s = err_p, sc_p
                    used_fallback = True
                strat_err_rows.append((k, st, tier, sc_s, err_s))
                if n_tr + n_va > 0:
                    per_stratum_tier_summary[f"{k}|{st}|{tier}"] = {
                        "dev_train_right": r_tr, "dev_train_n": n_tr,
                        "dev_val_right": r_va, "dev_val_n": n_va,
                        "dev_both_right": r_tr + r_va, "dev_both_n": n_tr + n_va,
                        "dev_both_acc": round((r_tr + r_va) / (n_tr + n_va), 4),
                        "stated_error_dev_used": err_s,
                        "used_pooled_fallback": used_fallback,
                        "targets_ctx_dev_right": r_cx, "targets_ctx_dev_n": n_cx,
                        "targets_ctx_dev_acc": round(r_cx / n_cx, 4) if n_cx else None,
                    }

        tier_tsv = shm / "tier_cal.tsv"
        with open(tier_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["statement_kind", "stratum", "tier", "score", "stated_error_dev"])
            w.writerows(strat_err_rows)
        pooled_tsv = shm / "tier_cal_pooled.tsv"
        with open(pooled_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["statement_kind", "tier", "score", "stated_error_dev"])
            w.writerows(tier_err_rows)

        print(f"=== [S2 FIN 2/2] Assembling final 4-arm table with pure hash equi-joins + GO-DAG seq_comparison ({time.time()-t0:.1f}s) ===", flush=True)
        out_final = S2_WORK / "s2_neighbours_process_predictions.parquet"
        sum_tsv = shm / "summary_counts.tsv"
        strat_tsv = shm / "stratum_counts.tsv"
        seq_tsv = shm / "seq_comp_counts.tsv"
        chk_tsv = shm / "checks.tsv"

        sql_fin = f"""
SET threads = 48;
SET memory_limit = '240GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE tier_cal AS SELECT * FROM read_csv('{tier_tsv}', delim='\t', header=true);
CREATE TEMP TABLE tier_cal_p AS SELECT * FROM read_csv('{pooled_tsv}', delim='\t', header=true);
CREATE TEMP TABLE seq_base AS SELECT fam_id, top_v95_bp_go, n_v95_bp_ia2_ge50 FROM read_parquet('{SHARED}/v95_seq_baseline_nonbanned.parquet');
CREATE TEMP TABLE go_dag AS
SELECT column0 AS child_go, column1 AS anc_go
FROM read_csv('{SHARED}/refs_ctx/go-dag.tsv', delim='\t', header=false, skip=1, quote='', escape='', columns={{'column0':'VARCHAR','column1':'VARCHAR'}});

COPY (
    WITH raw_all AS (
        SELECT * FROM read_parquet('{p_real}')
        UNION ALL SELECT * FROM read_parquet('{p_cscr}')
        UNION ALL SELECT * FROM read_parquet('{p_gscr}')
        UNION ALL SELECT * FROM read_parquet('{p_perm}')
    ),
    tiered AS (
        SELECT
            p.fam_id,
            CASE WHEN p.fam_id LIKE 'rak%' THEN 'R' ELSE p.stratum END AS stratum,
            p.arm,
            'NEIGHBOUR_PROCESS_CONTEXT' AS assertion_type,
            p.statement_kind, p.statement, p.go_ia, p.rank_for_fam,
            p.n_agreeing_neighbors, p.agree_bin, p.n_labeled_neighbors,
            p.n_genera, p.n_families_tax, p.n_phyla, p.n_lineages, p.n_genera_ge10contig,
            p.is_single_genus, p.weighted_vote_frac,
            CASE
                WHEN p.n_genera <= 1 THEN 'SINGLE_GENUS_EXCLUDED_FROM_HEADLINE'
                WHEN p.agree_bin = '1' THEN 'T4_SINGLE_NEIGHBOR_GE3GEN'
                WHEN p.agree_bin = '5+' AND p.weighted_vote_frac >= 0.50 AND p.n_genera >= 3 THEN 'T1_5PLUS_GE50PCT_GE3GEN'
                WHEN p.agree_bin IN ('4', '5+') AND p.weighted_vote_frac >= 0.35 AND p.n_genera >= 2 THEN 'T2_4PLUS_GE35PCT_GE2GEN'
                WHEN (p.agree_bin IN ('3', '4', '5+') AND p.n_genera >= 2) OR (p.agree_bin = '2' AND p.weighted_vote_frac >= 0.50 AND p.n_genera >= 3) THEN 'T3_2TO3_GE2GEN'
                ELSE 'T4_LOW_2NEIGHBORS_GE2GEN'
            END AS tier,
            p.supporting_neighbor_fams
        FROM raw_all p
    )
    SELECT
        c.fam_id, c.stratum, c.arm, c.assertion_type, c.statement_kind, c.statement, c.go_ia,
        c.rank_for_fam, c.n_agreeing_neighbors, c.agree_bin, c.n_labeled_neighbors,
        c.n_genera, c.n_families_tax, c.n_phyla, c.n_lineages, c.n_genera_ge10contig,
        c.is_single_genus, c.weighted_vote_frac,
        COALESCE(tc.score, tcp.score, 0.5)::FLOAT AS score,
        c.tier,
        COALESCE(tc.stated_error_dev, tcp.stated_error_dev, 0.5)::FLOAT AS stated_error_dev,
        c.supporting_neighbor_fams,
        CASE
            WHEN b.fam_id IS NOT NULL THEN NULL
            WHEN sb.top_v95_bp_go IS NOT NULL THEN sb.top_v95_bp_go
            ELSE 'none'
        END AS seq_only_call,
        CASE
            WHEN b.fam_id IS NOT NULL THEN 'REDACTED_EVAL_SET'
            WHEN sb.n_v95_bp_ia2_ge50 IS NULL OR sb.n_v95_bp_ia2_ge50 = 0 THEN 'new'
            WHEN c.statement_kind = 'GO_BP' AND (sb.top_v95_bp_go = c.statement OR d_conf.child_go IS NOT NULL) THEN 'confirms'
            WHEN c.statement_kind = 'GO_BP' AND d_spec.child_go IS NOT NULL THEN 'more_specific'
            WHEN c.statement_kind = 'GO_BP' THEN 'contradicts'
            ELSE 'not_comparable_kegg_vs_go'
        END AS seq_comparison
    FROM tiered c
    LEFT JOIN ban_all b ON c.fam_id = b.fam_id
    LEFT JOIN tier_cal tc ON c.statement_kind = tc.statement_kind AND c.stratum = tc.stratum AND c.tier = tc.tier
    LEFT JOIN tier_cal_p tcp ON c.statement_kind = tcp.statement_kind AND c.tier = tcp.tier
    LEFT JOIN seq_base sb ON c.fam_id = sb.fam_id
    LEFT JOIN go_dag d_conf ON sb.top_v95_bp_go = d_conf.child_go AND c.statement = d_conf.anc_go
    LEFT JOIN go_dag d_spec ON c.statement = d_spec.child_go AND sb.top_v95_bp_go = d_spec.anc_go
) TO '{out_final}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT arm, statement_kind, agree_bin, tier, is_single_genus,
           COUNT(*)::BIGINT AS n_rows,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams,
           COUNT(DISTINCT CASE WHEN rank_for_fam = 1 THEN fam_id END)::BIGINT AS n_top1_fams
    FROM read_parquet('{out_final}')
    GROUP BY 1, 2, 3, 4, 5 ORDER BY 1, 2, 3, 4, 5
) TO '{sum_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, stratum, is_single_genus,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_top1_ge2agree
    FROM read_parquet('{out_final}')
    WHERE rank_for_fam = 1 AND agree_bin IN ('2', '3', '4', '5+')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{strat_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT arm, statement_kind, stratum, seq_comparison,
           COUNT(DISTINCT fam_id)::BIGINT AS n_fams_top1_ge2agree_ge2gen
    FROM read_parquet('{out_final}')
    WHERE rank_for_fam = 1 AND agree_bin IN ('2', '3', '4', '5+') AND NOT is_single_genus
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{seq_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT
        (SELECT COUNT(*) FROM read_parquet('{out_final}'))::BIGINT AS total_rows,
        (SELECT COUNT(*) FROM read_parquet('{out_final}') p INNER JOIN ban_all b ON p.fam_id = b.fam_id
         WHERE p.seq_only_call IS NOT NULL OR p.seq_comparison != 'REDACTED_EVAL_SET')::BIGINT AS banned_seq_leaks
) TO '{chk_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_fin.encode(), check=True)
        chk_row = list(csv.DictReader(open(chk_tsv), delimiter="\t"))[0]
        assert int(chk_row["banned_seq_leaks"]) == 0, f"Banned seq leak: {chk_row}"

        arm_bin_rep = {
            f"{a}|{k}|agree={ab}": {"dev_right": r, "dev_n": n, "dev_acc": round(r / n, 4) if n else None, "ci95": wilson_ci(r, n)}
            for (a, k, ab), (r, n) in sorted(by_arm_bin_ge2gen.items())
        }
        strat_val_rep = {
            f"{k}|{st}|{tr}": {"dev_val_right": r, "dev_val_n": n, "dev_val_acc": round(r / n, 4) if n else None}
            for (k, st, tr), (r, n) in sorted(val_by_strat.items())
        }

        audit = {
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "parquet_integrity_checks": chk_row,
            "tier_calibration_dev_train_and_val_pooled": tier_summary,
            "tier_calibration_per_stratum_used_in_parquet": per_stratum_tier_summary,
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
        print(f"=== DONE S2 FIN in {audit['wall_seconds']}s ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)
        shutil.rmtree(shm, ignore_errors=True)


if __name__ == "__main__":
    main()
