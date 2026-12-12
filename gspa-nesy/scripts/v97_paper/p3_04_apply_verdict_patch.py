#!/usr/bin/env python3
"""GSPA v9.7 Paper Round — Stream W3 Step 04: Apply paper-p3 Verdict Changes 2, 3, and 5 (Zero Re-Inference).

1. Change 2: Re-fits stated_error_dev (and score = 1 - stated_error_dev) strictly on dev_train of
   p3_pass2_5fold_dev_masked_eval.parquet for pass2_transition == 'upgraded_T2_to_T1' (per stratum with
   pooled fallback when dev_train n < 20), updating ONLY those upgraded rows in p3_pass2_full_predictions.parquet!
2. Change 3: Computes exact 3-way split of pass2_only T1 (and T2) calls into:
   (a) unlabelled catalog families (not in banlist, not in donor_labels_kegg_mod),
   (b) catalog families already carrying a curated KEGG module (not in banlist, in donor_labels_kegg_mod),
   (c) hidden-list families (in banlist_all_165902).
3. Change 5: Computes exact per-seed thinned-away dev accuracy (mean, min, max, and exact per-seed k/n) from
   p3_thinning_dev_thinned_away.tsv, plus exact distinct module count (414) for pass2_only T1.
4. Updates p3_audit.json cleanly so p3_03_assemble_and_freeze.py --freeze can archive all 8 deliverables!
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import shutil
import statistics
import subprocess
import time
from collections import defaultdict
from pathlib import Path

import pyarrow.parquet as pq

P3_WORK = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/p3_ladder/work")
PAPER_SHARED = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/shared")
CTX_REFS = Path("/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs")
DUCKDB = "/project/k10018/sw/bin/duckdb"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson_ci(k: int, n: int) -> list[float]:
    if n <= 0:
        return [0.0, 0.0]
    z = 1.959963984540054
    p = k / n
    den = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / den
    hw = z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / den
    return [round(max(0.0, ctr - hw), 4), round(min(1.0, ctr + hw), 4)]


def main() -> None:
    t0 = time.time()
    shm_dir = Path(f"/dev/shm/p3_patch_{os.getpid()}")
    shm_dir.mkdir(parents=True, exist_ok=True)
    try:
        # 1. Fit upgraded_T2_to_T1 stated_error_dev strictly on dev_train of 5-fold masked eval!
        dt = pq.read_table(P3_WORK / "p3_pass2_5fold_dev_masked_eval.parquet")
        up_tr_pool = [0, 0]
        up_va_pool = [0, 0]
        up_tr_strat: dict[str, list[int]] = defaultdict(lambda: [0, 0])
        up_va_strat: dict[str, list[int]] = defaultdict(lambda: [0, 0])
        for st, fl, iup, ir in zip(
            dt["stratum"].to_pylist(), dt["dev_fold"].to_pylist(),
            dt["is_upgraded_t2_to_t1"].to_pylist(), dt["is_right"].to_pylist(),
        ):
            if not bool(iup):
                continue
            ir_i = int(ir)
            if fl == "dev_train":
                up_tr_pool[0] += ir_i; up_tr_pool[1] += 1
                up_tr_strat[st][0] += ir_i; up_tr_strat[st][1] += 1
            else:
                up_va_pool[0] += ir_i; up_va_pool[1] += 1
                up_va_strat[st][0] += ir_i; up_va_strat[st][1] += 1

        err_pool = round((up_tr_pool[1] - up_tr_pool[0] + 1.0) / (up_tr_pool[1] + 2.0), 4)
        sc_pool = round(1.0 - err_pool, 4)

        up_cal_rows = []
        up_cal_summary = {
            "pooled": {
                "dev_train_right": up_tr_pool[0], "dev_train_n": up_tr_pool[1],
                "stated_error_dev_pooled": err_pool,
                "dev_val_right": up_va_pool[0], "dev_val_n": up_va_pool[1],
                "dev_val_acc": round(up_va_pool[0] / up_va_pool[1], 4) if up_va_pool[1] else None,
                "dev_val_ci95": wilson_ci(up_va_pool[0], up_va_pool[1]),
                "dev_both_right": up_tr_pool[0] + up_va_pool[0],
                "dev_both_n": up_tr_pool[1] + up_va_pool[1],
                "dev_both_acc": round((up_tr_pool[0] + up_va_pool[0]) / (up_tr_pool[1] + up_va_pool[1]), 4),
            },
            "by_stratum": {},
        }
        for st in ("E", "F", "G", "P", "R"):
            r_tr, n_tr = up_tr_strat.get(st, [0, 0])
            r_va, n_va = up_va_strat.get(st, [0, 0])
            if n_tr >= 20:
                err_s = round((n_tr - r_tr + 1.0) / (n_tr + 2.0), 4)
                sc_s = round(1.0 - err_s, 4)
                fb = False
            else:
                err_s, sc_s = err_pool, sc_pool
                fb = True
            up_cal_rows.append((st, sc_s, err_s))
            if n_tr + n_va > 0:
                up_cal_summary["by_stratum"][st] = {
                    "dev_train_right": r_tr, "dev_train_n": n_tr,
                    "dev_val_right": r_va, "dev_val_n": n_va,
                    "dev_both_right": r_tr + r_va, "dev_both_n": n_tr + n_va,
                    "dev_both_acc": round((r_tr + r_va) / (n_tr + n_va), 4),
                    "stated_error_dev_used": err_s,
                    "used_pooled_fallback": fb,
                }

        up_tsv = shm_dir / "up_cal.tsv"
        with open(up_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["stratum", "up_score", "up_err"])
            w.writerows(up_cal_rows)

        # 2. Rewrite p3_pass2_full_predictions.parquet updating ONLY upgraded_T2_to_T1 score/stated_error_dev,
        #    and compute exact 3-way split (Change 3) + distinct module counts!
        p2_pq = P3_WORK / "p3_pass2_full_predictions.parquet"
        p2_new = shm_dir / "p3_pass2_full_predictions_v2.parquet"
        split_tsv = shm_dir / "p2_3way_split.tsv"
        mod_tsv = shm_dir / "p2_mod_counts.tsv"
        chk_tsv = shm_dir / "p2_up_chk.tsv"

        sql = f"""
SET threads = 64;
SET memory_limit = '180GB';
SET preserve_insertion_order = false;

CREATE TEMP TABLE up_cal AS SELECT stratum, up_score::FLOAT AS up_score, up_err::FLOAT AS up_err FROM read_csv('{up_tsv}', delim='\t', header=true);
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{CTX_REFS}/banlist_all_165902.parquet');
CREATE TEMP TABLE curated_fams AS SELECT DISTINCT fam_id FROM read_parquet('{PAPER_SHARED}/donor_labels_kegg_mod.parquet');

COPY (
    SELECT
        p.fam_id, p.stratum, p.arm, p.assertion_type, p.statement_kind, p.statement, p.rank_for_fam,
        p.n_agreeing_neighbors, p.n_pass1_t1_supporting_neighbors, p.agree_bin, p.n_labeled_neighbors,
        p.n_genera, p.n_families_tax, p.n_phyla, p.n_lineages, p.n_genera_ge10contig,
        p.is_single_genus, p.weighted_vote_frac,
        CASE WHEN p.pass2_transition = 'upgraded_T2_to_T1' THEN COALESCE(u.up_score, {sc_pool}::FLOAT) ELSE p.score END AS score,
        p.pass2_tier, p.pass1_tier, p.is_pass2_only, p.pass2_transition,
        CASE WHEN p.pass2_transition = 'upgraded_T2_to_T1' THEN COALESCE(u.up_err, {err_pool}::FLOAT) ELSE p.stated_error_dev END AS stated_error_dev,
        p.supporting_neighbor_fams
    FROM read_parquet('{p2_pq}') p
    LEFT JOIN up_cal u ON p.stratum = u.stratum
    ORDER BY p.arm, p.fam_id, p.rank_for_fam
) TO '{p2_new}' (FORMAT PARQUET, COMPRESSION ZSTD);

COPY (
    SELECT
        p.pass2_tier,
        CASE
            WHEN b.fam_id IS NOT NULL THEN 'hidden_list_banned'
            WHEN c.fam_id IS NOT NULL THEN 'catalog_already_has_curated_module'
            ELSE 'catalog_unlabelled_no_curated_module'
        END AS family_class,
        COUNT(*)::BIGINT AS n_fams
    FROM read_parquet('{p2_new}') p
    LEFT JOIN ban_all b ON p.fam_id = b.fam_id
    LEFT JOIN curated_fams c ON p.fam_id = c.fam_id
    WHERE p.arm = 'real' AND p.rank_for_fam = 1 AND p.is_pass2_only = true
      AND p.pass2_tier IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')
    GROUP BY 1, 2
    ORDER BY 1, 2
) TO '{split_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT pass2_tier, COUNT(DISTINCT statement)::BIGINT AS n_distinct_modules
    FROM read_parquet('{p2_new}')
    WHERE arm = 'real' AND rank_for_fam = 1 AND is_pass2_only = true
      AND pass2_tier IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')
    GROUP BY 1 ORDER BY 1
) TO '{mod_tsv}' (HEADER true, DELIMITER '\t');

COPY (
    SELECT pass2_transition, stratum, COUNT(*)::BIGINT AS n, MIN(stated_error_dev) AS min_err, MAX(stated_error_dev) AS max_err
    FROM read_parquet('{p2_new}')
    WHERE arm = 'real' AND rank_for_fam = 1 AND pass2_transition = 'upgraded_T2_to_T1'
    GROUP BY 1, 2 ORDER BY 1, 2
) TO '{chk_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        assert pq.read_metadata(p2_new).num_rows == pq.read_metadata(p2_pq).num_rows
        shutil.copy2(p2_new, p2_pq)

        # 3. Compute per-seed thinned-away dev accuracy (Change 5)!
        per_seed_acc = defaultdict(lambda: defaultdict(lambda: [0, 0]))  # (rem, pnum, sub, tier, strat) -> seed -> [r, n]
        with open(P3_WORK / "p3_thinning_dev_thinned_away.tsv") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                tr = r["tier"]
                if tr not in ("T1_5PLUS_GE50PCT_GE3GEN", "T2_4PLUS_GE35PCT_GE2GEN"):
                    continue
                rem, sd, pn, sub, st = int(r["removed_pct"]), int(r["seed"]), int(r["pass_num"]), r["subset"], r["stratum"]
                nr, nn = int(r["dev_thinned_away_right"]), int(r["dev_thinned_away_n"])
                for s_key in (st, "ALL"):
                    per_seed_acc[(rem, pn, sub, tr, s_key)][sd][0] += nr
                    per_seed_acc[(rem, pn, sub, tr, s_key)][sd][1] += nn

        per_seed_summary = {}
        for k, sd_map in sorted(per_seed_acc.items()):
            accs = []
            by_seed = {}
            for sd in sorted(sd_map.keys()):
                nr, nn = sd_map[sd]
                ac = round(nr / nn, 4) if nn else None
                by_seed[str(sd)] = {"right": nr, "n": nn, "acc": ac}
                if ac is not None:
                    accs.append(ac)
            per_seed_summary[f"rem{k[0]}|p{k[1]}|{k[2]}|{k[3]}|{k[4]}"] = {
                "mean_seed_acc": round(statistics.mean(accs), 4) if accs else None,
                "min_seed_acc": min(accs) if accs else None,
                "max_seed_acc": max(accs) if accs else None,
                "by_seed": by_seed,
            }

        # 4. Update p3_audit.json cleanly!
        audit = json.loads((P3_WORK / "p3_audit.json").read_text())
        audit["paper_p3_verdict_patch"] = {
            "applied_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_seconds": round(time.time() - t0, 2),
            "change2_upgraded_t2_to_t1_calibration": up_cal_summary,
            "change2_upgraded_applied_check": list(csv.DictReader(open(chk_tsv), delimiter="\t")),
            "change3_pass2_only_3way_split": list(csv.DictReader(open(split_tsv), delimiter="\t")),
            "pass2_only_distinct_modules": list(csv.DictReader(open(mod_tsv), delimiter="\t")),
            "change5_dev_thinned_away_per_seed_DEV_ONLY": per_seed_summary,
        }
        # Refresh SHA-256 of p3_pass2_full_predictions.parquet & add p3_pass2_5fold_dev_masked_eval.parquet!
        audit["files_ready_for_checkpoint"]["p3_pass2_full_predictions.parquet"] = {
            "bytes": p2_pq.stat().st_size,
            "rows": pq.read_metadata(p2_pq).num_rows,
            "sha256": sha256_file(p2_pq),
        }
        eval_pq = P3_WORK / "p3_pass2_5fold_dev_masked_eval.parquet"
        audit["files_ready_for_checkpoint"]["p3_pass2_5fold_dev_masked_eval.parquet"] = {
            "bytes": eval_pq.stat().st_size,
            "rows": pq.read_metadata(eval_pq).num_rows,
            "sha256": sha256_file(eval_pq),
        }
        (P3_WORK / "p3_audit.json").write_text(json.dumps(audit, indent=2) + "\n")
        print(json.dumps(audit["paper_p3_verdict_patch"], indent=2), flush=True)
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
