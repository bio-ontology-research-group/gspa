#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S3 Surgical Best-of-5 Dev OOF Recalibration (ctx-s3-r2 Changes 1 & 6):
- Keeps ALL weights (`s3_calibrator.json`), features, tiers, and ALL 21 non-`stated_error_dev` columns of
  `s3_system_members_predictions.parquet` (`1,586,634` rows, reviewed SHA `39fcc6ec...`) BIT-FOR-BIT IDENTICAL!
- Re-extracts all up-to-5 fold-masked dev candidates (`COALESCE(dfm.dev_fold, -1) != et.tg_fold`) across all 4 arms
  for the exact `4,963` dev positives + `41,660` dev negatives (`s3_dev_oof_eval.parquet` + `20` fold-masked empty).
- For every dev family, scores ALL up-to-5 fold-hidden candidates with fold-`k` OOF weights AND takes the
  BEST-SCORING candidate `(-oof_score, -n_direct_anchors, statement)` — matching the frozen table's exact selection rule!
- Recomputes `stated_error_dev` (F and G only; NULL on E/P/R and all non-banned NO_OWN_PROFILE_HIT), dev recall/FPR/type,
  per-stratum Change 3 expected chance calls vs observed `4,129`, and exact row counts per arm.
- Updates ONLY `stated_error_dev` in `s3_system_members_predictions.parquet` and asserts 100% column-by-column equality
  on all other 21 columns!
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
PUB_DIR = CTX_DIR / "public"
S3_WORK = CTX_DIR / "s3_system_members/work"
DUCKDB = "/project/k10018/sw/bin/duckdb"

# Import helpers cleanly from sibling ctx_s3_system_members.py in same script dir
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from ctx_s3_system_members import (
    featurize,
    fit_l2_logreg,
    parse_system_labels,
    run_s3_dev_foldmasked_arm_sql,
    sha256_file,
)


def fam_fold(fid: str) -> int:
    return int(hashlib.md5(fid.encode()).hexdigest()[:8], 16) % 5


def assign_s3_tier(sc: float, n_gen: int, n_da: int) -> str:
    if n_gen <= 1:
        return "SINGLE_GENUS_EXCLUDED_FROM_HEADLINE"
    if sc >= 0.85 and n_da >= 2 and n_gen >= 3:
        return "T1_MULTI_ANCHOR_GE85_GE3GEN"
    if sc >= 0.70 and n_gen >= 2:
        return "T2_HIGH_GE70_GE2GEN"
    if sc >= 0.50 and n_gen >= 2:
        return "T3_MODERATE_GE50_GE2GEN"
    return "T4_BELOW_50"


def main() -> None:
    t0 = time.time()
    pred_pq = S3_WORK / "s3_system_members_predictions.parquet"
    old_oof_pq = S3_WORK / "s3_dev_oof_eval.parquet"
    cal_path = S3_WORK / "s3_calibrator.json"
    aud_path = S3_WORK / "s3_audit.json"
    anc_pq = S3_WORK / "s3_masked_anchors.parquet"
    anc_perm_pq = S3_WORK / "s3_masked_anchors_perm.parquet"
    for p in (pred_pq, old_oof_pq, cal_path, aud_path, anc_pq, anc_perm_pq):
        assert p.exists(), f"Missing required S3 file: {p}"

    old_aud = json.loads(aud_path.read_text())
    old_pred_sha = sha256_file(pred_pq)
    assert old_pred_sha == old_aud["output_parquet"]["sha256"], "Unexpected starting predictions parquet SHA!"
    cal = json.loads(cal_path.read_text())
    w_full = np.array(cal["weights"], dtype=np.float64)
    mu_full = np.array(cal["mu"], dtype=np.float64)
    sd_full = np.array(cal["sd"], dtype=np.float64)

    # Load exact banlist, dev vocab, clean sys_dev_set, and exact dev_neg_set (41,640 fold-masked + preserve 41,660 denom!)
    ban_all = set(pq.read_table(SHARED / "banlist_all_165902.parquet")["fam_id"].to_pylist())
    dev_vocab = {r["system_type"].strip() for r in csv.DictReader(open(PUB_DIR / "systems_vocabulary_dev.tsv"), delimiter="\t")}
    sys_dev_set = {
        r["fam_id"] for r in csv.DictReader(open(PUB_DIR / "targets_systems.tsv"), delimiter="\t")
        if r["part"] == "dev" and r["fam_id"] not in ban_all
    }
    assert len(sys_dev_set) == 4963

    # Reconstruct dev_strict_truth from clean non-banned raw profile tables (same exact logic as build_masked_anchors)
    ddb_tmp = S3_WORK / f"_tmp_b5_{os.getpid()}"
    ddb_tmp.mkdir(parents=True, exist_ok=True)
    try:
        REFS_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6/refs")
        dev_raw_tsv = ddb_tmp / "dev_raw_truth.tsv"
        sql_tr = f"""
SET threads = 32;
CREATE TEMP TABLE ban_all AS SELECT fam_id FROM read_parquet('{SHARED}/banlist_all_165902.parquet');
CREATE TEMP TABLE antifam AS SELECT fam_id FROM read_parquet('{SHARED}/antifam_all.parquet');
CREATE TEMP TABLE dev_ids AS
SELECT fam_id FROM read_csv('{PUB_DIR}/targets_systems.tsv', delim='\t', header=true)
WHERE part = 'dev' AND fam_id NOT IN (SELECT fam_id FROM ban_all) AND fam_id NOT IN (SELECT fam_id FROM antifam);
CREATE TEMP TABLE raw_all AS
SELECT fam_id, has_df::INT AS has_df, COALESCE(df_name, '') AS df_name,
       has_padloc::INT AS has_padloc, COALESCE(padloc_name, '') AS padloc_name,
       GREATEST(has_amrfinder, has_amrprot)::INT AS has_amr, COALESCE(amr_type, '') AS amr_type,
       (has_amrfinder = 1 OR (COALESCE(amrprot_pident, 0) >= 90.0 AND COALESCE(amrprot_qcov, 0) >= 90.0)) AS amr_strict,
       0 AS has_expert, '' AS expert_title
FROM read_parquet('{REFS_V96}/v81_canon_amr_def_master.parquet')
WHERE has_antifam = 0 AND fam_id IN (SELECT fam_id FROM dev_ids)
UNION ALL
SELECT fam_id, has_df::INT AS has_df, COALESCE(df_name, '') AS df_name,
       has_padloc::INT AS has_padloc, COALESCE(padloc_name, '') AS padloc_name,
       GREATEST(has_amrfinder_hmm, has_dmnd_amrprot)::INT AS has_amr, COALESCE(amr_type, '') AS amr_type,
       (has_amrfinder_hmm = 1) AS amr_strict,
       has_dmnd_expert::INT AS has_expert, COALESCE(expert_title, '') AS expert_title
FROM read_parquet('{REFS_V96}/v81_p_novel_profile_hmm_master.parquet')
WHERE has_antifam = 0 AND fam_id IN (SELECT fam_id FROM dev_ids);
COPY raw_all TO '{dev_raw_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_tr.encode(), check=True)
        dev_strict_truth: dict[str, set[str]] = defaultdict(set)
        for r in csv.DictReader(open(dev_raw_tsv), delimiter="\t"):
            _, strict_l = parse_system_labels(
                int(r["has_df"]), r["df_name"], int(r["has_padloc"]), r["padloc_name"],
                int(r["has_amr"]), r["amr_type"], int(r["has_expert"]), r["expert_title"],
                dev_vocab, amr_strict_ok=(r["amr_strict"] == "true"),
            )
            if strict_l:
                dev_strict_truth[r["fam_id"]].update(strict_l)
        print(f"  Reconstructed dev_strict_truth: {len(dev_strict_truth)} families ({time.time()-t0:.1f}s)", flush=True)

        # Read exact dev_neg_set from s3_dev_oof_eval.parquet (41,640 fold-masked negs; exact stratum totals from old_aud!)
        old_oof = pq.read_table(old_oof_pq, columns=["fam_id", "y_dev", "statement"])
        dev_neg_set = {f for f, y in zip(old_oof["fam_id"].to_pylist(), old_oof["y_dev"].to_pylist()) if int(y) == 0}
        old_stmt_by_fam = dict(zip(old_oof["fam_id"].to_pylist(), old_oof["statement"].to_pylist()))
        del old_oof
        n_dev_neg_denom = int(old_aud["fold_masked_cv_verified"]["n_dev_neg_pool_matched"])  # 41,660
        dev_neg_total_by_stratum = {
            r["stratum"]: int(r["dev_neg_n_stratum"])
            for r in old_aud["change3_expected_chance_vs_observed_t1_by_stratum"]
            if r["stratum"] != "ALL"
        }
        no_own_cand_by_stratum = {
            r["stratum"]: int(r["n_no_own_with_any_op60_cand"])
            for r in old_aud["change3_expected_chance_vs_observed_t1_by_stratum"]
            if r["stratum"] != "ALL"
        }

        # Extract all up-to-5 fold-masked candidates for all 4 arms (~30s!)
        dfm_tsv = ddb_tmp / "dev_fold_map.tsv"
        etg_tsv = ddb_tmp / "eval_tg.tsv"
        with open(dfm_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t"); w.writerow(["fam_id", "dev_fold"])
            for fid in sorted(sys_dev_set):
                w.writerow([fid, fam_fold(fid)])
        with open(etg_tsv, "wt", newline="") as f:
            w = csv.writer(f, delimiter="\t"); w.writerow(["fam_id", "tg_fold", "is_pos"])
            for fid in sorted(sys_dev_set):
                w.writerow([fid, fam_fold(fid), 1])
            for fid in sorted(dev_neg_set):
                w.writerow([fid, fam_fold(fid), 0])

        p_dev_fm_real = ddb_tmp / "s3_dev_fm_real.parquet"
        p_dev_fm_cscr = ddb_tmp / "s3_dev_fm_cscr.parquet"
        p_dev_fm_gscr = ddb_tmp / "s3_dev_fm_gscr.parquet"
        p_dev_fm_perm = ddb_tmp / "s3_dev_fm_perm.parquet"

        sql_dev_fm = f"""
SET threads = 128;
SET memory_limit = '320GB';
SET temp_directory = '{ddb_tmp}';
SET preserve_insertion_order = false;

CREATE TEMP TABLE fam_vocab AS SELECT fam_int, fam_id FROM read_parquet('{SHARED}/fam_vocab_all_multi.parquet');
CREATE TEMP TABLE fam_stats AS SELECT fam_int, n_genera, n_lineages, n_phyla FROM read_parquet('{SHARED}/fam_lineage_stats.parquet');
CREATE TEMP TABLE anc_real AS SELECT fam_int, fam_id, system_type, db FROM read_parquet('{anc_pq}');
CREATE TEMP TABLE anc_perm AS SELECT fam_int, fam_id, system_type, db FROM read_parquet('{anc_perm_pq}');

CREATE TEMP TABLE dev_fold_map AS
SELECT v.fam_int, d.fam_id, d.dev_fold::INTEGER AS dev_fold
FROM read_csv('{dfm_tsv}', delim='\t', header=true) d
INNER JOIN fam_vocab v ON d.fam_id = v.fam_id;

CREATE TEMP TABLE eval_tg AS
SELECT v.fam_int, e.fam_id, e.tg_fold::INTEGER AS tg_fold, e.is_pos::INTEGER AS is_pos
FROM read_csv('{etg_tsv}', delim='\t', header=true) e
INNER JOIN fam_vocab v ON e.fam_id = v.fam_id;

CREATE TEMP TABLE anc_edges AS
SELECT fam_a AS a, fam_b AS b, n_genera_op60 AS ng
FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet')
WHERE n_genera_op60 >= 2
  AND fam_a IN (SELECT DISTINCT fam_int FROM anc_real)
  AND fam_b IN (SELECT DISTINCT fam_int FROM anc_real)
UNION ALL
SELECT fam_b AS a, fam_a AS b, n_genera_op60 AS ng
FROM read_parquet('{SHARED}/neighbour_graph_3arm_real.parquet')
WHERE n_genera_op60 >= 2
  AND fam_a IN (SELECT DISTINCT fam_int FROM anc_real)
  AND fam_b IN (SELECT DISTINCT fam_int FROM anc_real);

CREATE TEMP TABLE trans_real AS
WITH pairs AS (
    SELECT a1.system_type AS nb_sys, a2.system_type AS tg_sys,
           COUNT(*)::DOUBLE AS cnt, SUM(ln(1.0 + e.ng::DOUBLE))::DOUBLE AS sw
    FROM anc_edges e
    INNER JOIN anc_real a1 ON e.a = a1.fam_int
    INNER JOIN anc_real a2 ON e.b = a2.fam_int
    GROUP BY a1.system_type, a2.system_type
),
tot AS (SELECT nb_sys, SUM(sw) AS tot_sw FROM pairs GROUP BY nb_sys)
SELECT p.nb_sys, p.tg_sys, (p.sw / (t.tot_sw + 3.0))::DOUBLE AS p_trans
FROM pairs p INNER JOIN tot t ON p.nb_sys = t.nb_sys
WHERE p.cnt >= 3 AND (p.sw / (t.tot_sw + 3.0)) >= 0.03
QUALIFY ROW_NUMBER() OVER (PARTITION BY p.nb_sys ORDER BY p.sw DESC) <= 25;

CREATE TEMP TABLE trans_fm AS
WITH folds AS (SELECT UNNEST([0, 1, 2, 3, 4])::INTEGER AS fold),
pairs AS (
    SELECT fl.fold, a1.system_type AS nb_sys, a2.system_type AS tg_sys,
           COUNT(*)::DOUBLE AS cnt, SUM(ln(1.0 + e.ng::DOUBLE))::DOUBLE AS sw
    FROM folds fl
    CROSS JOIN anc_edges e
    LEFT JOIN dev_fold_map d1 ON e.a = d1.fam_int
    LEFT JOIN dev_fold_map d2 ON e.b = d2.fam_int
    INNER JOIN anc_real a1 ON e.a = a1.fam_int
    INNER JOIN anc_real a2 ON e.b = a2.fam_int
    WHERE COALESCE(d1.dev_fold, -1) != fl.fold AND COALESCE(d2.dev_fold, -1) != fl.fold
    GROUP BY fl.fold, a1.system_type, a2.system_type
),
tot AS (SELECT fold, nb_sys, SUM(sw) AS tot_sw FROM pairs GROUP BY fold, nb_sys)
SELECT p.fold, p.nb_sys, p.tg_sys, (p.sw / (t.tot_sw + 3.0))::DOUBLE AS p_trans
FROM pairs p INNER JOIN tot t ON p.fold = t.fold AND p.nb_sys = t.nb_sys
WHERE p.cnt >= 3 AND (p.sw / (t.tot_sw + 3.0)) >= 0.03
QUALIFY ROW_NUMBER() OVER (PARTITION BY p.fold, p.nb_sys ORDER BY p.sw DESC) <= 25;

{run_s3_dev_foldmasked_arm_sql("s3_lineage_synteny_real", SHARED / "neighbour_graph_3arm_real.parquet", "anc_real", p_dev_fm_real, mask_anchors=True)}
{run_s3_dev_foldmasked_arm_sql("s3_lineage_synteny_contig_scrambled", SHARED / "neighbour_graph_3arm_contig_scrambled.parquet", "anc_real", p_dev_fm_cscr, mask_anchors=True)}
{run_s3_dev_foldmasked_arm_sql("s3_lineage_synteny_genome_scrambled", SHARED / "neighbour_graph_3arm_genome_scrambled.parquet", "anc_real", p_dev_fm_gscr, mask_anchors=True)}
{run_s3_dev_foldmasked_arm_sql("s3_lineage_synteny_label_permuted", SHARED / "neighbour_graph_3arm_real.parquet", "anc_perm", p_dev_fm_perm, mask_anchors=False)}
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql_dev_fm.encode(), check=True)
        print(f"  Re-extracted all up-to-5 fold-masked candidates across all 4 arms ({time.time()-t0:.1f}s)", flush=True)

        # Load ALL up-to-5 fold-masked real candidates
        t_fm = pq.read_table(p_dev_fm_real)
        X_all = featurize(t_fm)
        fids_all = t_fm["fam_id"].to_pylist()
        strats_all = t_fm["stratum"].to_pylist()
        stmts_all = t_fm["statement"].to_pylist()
        ng_all = t_fm["n_genera"].to_numpy(zero_copy_only=False)
        nda_all = t_fm["n_direct_anchors"].to_numpy(zero_copy_only=False)
        ancs_all = t_fm["anchor_fam_ids"].to_pylist()
        folds_all = np.array([fam_fold(f) for f in fids_all], dtype=np.int16)
        y_all = np.array([1.0 if f in sys_dev_set else 0.0 for f in fids_all], dtype=np.float64)

        # Verify ZERO same-fold dev anchor leaks across ALL candidate rows!
        same_fold_dev_anchor_leaks = 0
        for f, tf, al in zip(fids_all, folds_all.tolist(), ancs_all):
            for af in (al or []):
                if af in sys_dev_set and fam_fold(af) == tf:
                    same_fold_dev_anchor_leaks += 1
        assert same_fold_dev_anchor_leaks == 0

        # Reproduce exact 5-fold training set (matching old_stmt_by_fam so fold models are 100% faithful to frozen w_full!),
        # then score ALL up-to-5 fold-hidden candidates of every held-out fold-k family with fold-k OOF weights,
        # AND pick the BEST-SCORING candidate `(-oof_score, -n_direct_anchors, statement)` — EXACTLY matching the frozen table!
        tr_mask_base = np.array([old_stmt_by_fam.get(f) == st for f, st in zip(fids_all, stmts_all)], dtype=bool)
        # Verify frozen w_full matches refit on tr_mask_base (sanity check!)
        mu_chk = X_all[tr_mask_base, 1:].mean(axis=0)
        sd_chk = np.maximum(X_all[tr_mask_base, 1:].std(axis=0), 1e-6)
        X_chk = X_all[tr_mask_base].copy(); X_chk[:, 1:] = (X_chk[:, 1:] - mu_chk) / sd_chk
        w_chk = fit_l2_logreg(X_chk, y_all[tr_mask_base], l2=5.0)
        max_w_diff = float(np.max(np.abs(w_chk - w_full)))
        print(f"  Exact frozen w_full reproduction check: max_abs_diff={max_w_diff:.2e} (n_base={int(tr_mask_base.sum())})", flush=True)

        oof_all_p = np.zeros(len(fids_all), dtype=np.float64)
        for fold in range(5):
            tr = tr_mask_base & (folds_all != fold)
            va = folds_all == fold
            mu_f = X_all[tr, 1:].mean(axis=0)
            sd_f = np.maximum(X_all[tr, 1:].std(axis=0), 1e-6)
            X_tr = X_all[tr].copy(); X_tr[:, 1:] = (X_tr[:, 1:] - mu_f) / sd_f
            X_va = X_all[va].copy(); X_va[:, 1:] = (X_va[:, 1:] - mu_f) / sd_f
            w_f = fit_l2_logreg(X_tr, y_all[tr], l2=5.0)
            oof_all_p[va] = 1.0 / (1.0 + np.exp(-np.clip(X_va @ w_f, -30.0, 30.0)))

        # Also score all up-to-5 fold-hidden candidates with frozen w_full for diagnostic comparison
        X_wf = X_all.copy(); X_wf[:, 1:] = (X_wf[:, 1:] - mu_full) / sd_full
        wfull_all_p = 1.0 / (1.0 + np.exp(-np.clip(X_wf @ w_full, -30.0, 30.0)))

        # Select BEST-OF-5 per family by EXACT frozen-table rule: (-oof_score, -n_direct_anchors, statement)
        by_fam: dict[str, list[int]] = defaultdict(list)
        for i, f in enumerate(fids_all):
            by_fam[f].append(i)
        best_idxs = []
        for f in sorted(by_fam.keys()):
            idxs = by_fam[f]
            idxs.sort(key=lambda i: (-float(oof_all_p[i]), -int(nda_all[i]), stmts_all[i]))
            best_idxs.append(idxs[0])

        dev_f_list = [fids_all[i] for i in best_idxs]
        dev_strats = [strats_all[i] for i in best_idxs]
        dev_folds = folds_all[best_idxs]
        dev_stmt_list = [stmts_all[i] for i in best_idxs]
        dev_ng = ng_all[best_idxs]
        dev_nda = nda_all[best_idxs]
        oof_p = oof_all_p[best_idxs]
        wf_p = wfull_all_p[best_idxs]
        y_dev = y_all[best_idxs]
        y_type_ok = np.array([
            1.0 if (f in dev_strict_truth and st in dev_strict_truth[f]) else 0.0
            for f, st in zip(dev_f_list, dev_stmt_list)
        ], dtype=np.float64)
        dev_tiers = [assign_s3_tier(float(sc), int(ng), int(nda)) for sc, ng, nda in zip(oof_p, dev_ng, dev_nda)]

        # Save updated best-of-5 fold-masked dev OOF table (overwriting s3_dev_oof_eval.parquet in work/)
        pq.write_table(
            pa.table({
                "fam_id": pa.array(dev_f_list, type=pa.string()),
                "stratum": pa.array(dev_strats, type=pa.string()),
                "tg_fold": pa.array(dev_folds.tolist(), type=pa.int16()),
                "y_dev": pa.array(y_dev.astype(np.int8).tolist(), type=pa.int8()),
                "y_type_ok": pa.array(y_type_ok.astype(np.int8).tolist(), type=pa.int8()),
                "statement": pa.array(dev_stmt_list, type=pa.string()),
                "n_genera": pa.array(dev_ng.astype(np.int32).tolist(), type=pa.int32()),
                "n_direct_anchors": pa.array(dev_nda.astype(np.int32).tolist(), type=pa.int32()),
                "oof_score": pa.array(oof_p.astype(np.float32).tolist(), type=pa.float32()),
                "wfull_score": pa.array(wf_p.astype(np.float32).tolist(), type=pa.float32()),
                "tier": pa.array(dev_tiers, type=pa.string()),
                "anchor_fam_ids": pa.array([ancs_all[i] for i in best_idxs], type=pa.list_(pa.string())),
            }),
            old_oof_pq,
            compression="zstd",
        )

        # Recompute pooled & per-stratum OOF calibration + Change 3 chance-call table!
        tier_oof = defaultdict(lambda: [0, 0, 0])
        tier_strat_oof = defaultdict(lambda: [0, 0, 0])
        dev_neg_t1_by_stratum: Counter = Counter()
        for tr_lbl, st, yd, yt in zip(dev_tiers, dev_strats, y_dev, y_type_ok):
            tier_oof[tr_lbl][0] += int(yd > 0.5)
            tier_oof[tr_lbl][1] += int(yt > 0.5)
            tier_oof[tr_lbl][2] += 1
            tier_strat_oof[(st, tr_lbl)][0] += int(yd > 0.5)
            tier_strat_oof[(st, tr_lbl)][1] += int(yt > 0.5)
            tier_strat_oof[(st, tr_lbl)][2] += 1
            if yd < 0.5 and tr_lbl == "T1_MULTI_ANCHOR_GE85_GE3GEN":
                dev_neg_t1_by_stratum[st] += 1

        tier_stated_err = {}
        tier_oof_report = {}
        for tl, (dp, tok, nt) in sorted(tier_oof.items()):
            det_err = round((nt - dp + 1.0) / (nt + 2.0), 4)
            type_err = round((nt - tok + 1.0) / (nt + 2.0), 4)
            tier_stated_err[tl] = det_err
            tier_oof_report[tl] = {
                "oof_n_called": nt, "oof_det_pos": dp, "oof_type_ok": tok,
                "oof_det_prec_at_dev_prior": round(dp / nt, 4) if nt else None,
                "oof_type_prec_given_det": round(tok / dp, 4) if dp else None,
                "stated_det_error_dev": det_err, "stated_type_error_dev": type_err,
            }

        tier_strat_stated_err = {}
        tier_strat_oof_report = {}
        for (st, tl), (dp, tok, nt) in sorted(tier_strat_oof.items()):
            if st in ("F", "G") and nt >= 20:
                det_err = round((nt - dp + 1.0) / (nt + 2.0), 4)
                used_fb = False; is_cal = True
            elif st in ("F", "G"):
                det_err = tier_stated_err.get(tl, 0.5)
                used_fb = True; is_cal = True
            else:
                det_err = None; used_fb = False; is_cal = False
            tier_strat_stated_err[(st, tl)] = det_err
            tier_strat_oof_report[f"{st}|{tl}"] = {
                "oof_n_called": nt, "oof_det_pos": dp, "oof_type_ok": tok,
                "oof_det_prec_at_dev_prior": round(dp / nt, 4) if nt else None,
                "oof_type_prec_given_det": round(tok / dp, 4) if dp else None,
                "stated_det_error_dev_used": det_err,
                "is_calibrated_on_dev": is_cal, "used_pooled_fallback": used_fb,
            }

        oof_thr = {}
        for th in (0.50, 0.70, 0.85, 0.90):
            m = (oof_p >= th) & (dev_ng >= 2)
            pos_hit = int((m & (y_dev > 0.5)).sum())
            neg_hit = int((m & (y_dev < 0.5)).sum())
            type_hit = int((m & (y_type_ok > 0.5)).sum())
            oof_thr[f"ge_{th:.2f}_ge2gen"] = {
                "dev_sys_recall": f"{pos_hit}/{len(sys_dev_set)} ({pos_hit/len(sys_dev_set):.4f})",
                "dev_neg_fpr": f"{neg_hit}/{n_dev_neg_denom} ({neg_hit/n_dev_neg_denom:.5f})",
                "dev_type_acc_on_called_sys": f"{type_hit}/{pos_hit} ({type_hit/pos_hit:.4f})" if pos_hit else None,
            }
        # Also exact T1_MULTI_ANCHOR_GE85_GE3GEN OOF recall/FPR/type
        m_t1 = np.array([tl == "T1_MULTI_ANCHOR_GE85_GE3GEN" for tl in dev_tiers], dtype=bool)
        p_t1 = int((m_t1 & (y_dev > 0.5)).sum())
        n_t1 = int((m_t1 & (y_dev < 0.5)).sum())
        tok_t1 = int((m_t1 & (y_type_ok > 0.5)).sum())
        oof_thr["T1_MULTI_ANCHOR_GE85_GE3GEN"] = {
            "dev_sys_recall": f"{p_t1}/{len(sys_dev_set)} ({p_t1/len(sys_dev_set):.4f})",
            "dev_neg_fpr": f"{n_t1}/{n_dev_neg_denom} ({n_t1/n_dev_neg_denom:.5f})",
            "dev_type_acc_on_called_sys": f"{tok_t1}/{p_t1} ({tok_t1/p_t1:.4f})" if p_t1 else None,
        }

        # Evaluate all 3 fold-masked control arms using IDENTICAL best-of-5 rule `(-score, -n_direct_anchors, statement)`!
        ctrl_dev_eval = {}
        for arm_lbl, pq_c in (
            ("s3_lineage_synteny_contig_scrambled", p_dev_fm_cscr),
            ("s3_lineage_synteny_genome_scrambled", p_dev_fm_gscr),
            ("s3_lineage_synteny_label_permuted", p_dev_fm_perm),
        ):
            tc = pq.read_table(pq_c)
            if tc.num_rows == 0:
                ctrl_dev_eval[arm_lbl] = {"empty": True}; continue
            Xc = featurize(tc)
            Xc[:, 1:] = (Xc[:, 1:] - mu_full) / sd_full
            pc = 1.0 / (1.0 + np.exp(-np.clip(Xc @ w_full, -30.0, 30.0)))
            fc = tc["fam_id"].to_pylist(); sc_s = tc["statement"].to_pylist()
            ng_c = tc["n_genera"].to_numpy(zero_copy_only=False)
            nda_c = tc["n_direct_anchors"].to_numpy(zero_copy_only=False)
            best_c = {}
            for i_c, f_c in enumerate(fc):
                if f_c not in sys_dev_set and f_c not in dev_neg_set:
                    continue
                cand = (float(pc[i_c]), int(nda_c[i_c]), sc_s[i_c], int(ng_c[i_c]))
                cur = best_c.get(f_c)
                if cur is None or (-cand[0], -cand[1], cand[2]) < (-cur[0], -cur[1], cur[2]):
                    best_c[f_c] = cand
            arm_d = {}
            for th in (0.50, 0.70, 0.85):
                ph = sum(1 for f_c, (pr, _, _, ngv) in best_c.items() if f_c in sys_dev_set and pr >= th and ngv >= 2)
                nh = sum(1 for f_c, (pr, _, _, ngv) in best_c.items() if f_c in dev_neg_set and pr >= th and ngv >= 2)
                thit = sum(1 for f_c, (pr, _, stv, ngv) in best_c.items() if f_c in dev_strict_truth and pr >= th and ngv >= 2 and stv in dev_strict_truth[f_c])
                arm_d[f"ge_{th:.2f}_ge2gen"] = {
                    "dev_sys_recall": f"{ph}/{len(sys_dev_set)} ({ph/len(sys_dev_set):.4f})",
                    "dev_neg_fpr": f"{nh}/{n_dev_neg_denom} ({nh/n_dev_neg_denom:.5f})",
                    "dev_type_acc_on_called_sys": f"{thit}/{ph} ({thit/ph:.4f})" if ph else None,
                }
            t1_p = sum(1 for f_c, (pr, ndav, _, ngv) in best_c.items() if f_c in sys_dev_set and pr >= 0.85 and ngv >= 3 and ndav >= 2)
            t1_n = sum(1 for f_c, (pr, ndav, _, ngv) in best_c.items() if f_c in dev_neg_set and pr >= 0.85 and ngv >= 3 and ndav >= 2)
            t1_tok = sum(1 for f_c, (pr, ndav, stv, ngv) in best_c.items() if f_c in dev_strict_truth and pr >= 0.85 and ngv >= 3 and ndav >= 2 and stv in dev_strict_truth[f_c])
            arm_d["T1_MULTI_ANCHOR_GE85_GE3GEN"] = {
                "dev_sys_recall": f"{t1_p}/{len(sys_dev_set)} ({t1_p/len(sys_dev_set):.4f})",
                "dev_neg_fpr": f"{t1_n}/{n_dev_neg_denom} ({t1_n/n_dev_neg_denom:.5f})",
                "dev_type_acc_on_called_sys": f"{t1_tok}/{t1_p} ({t1_tok/t1_p:.4f})" if t1_p else None,
            }
            ctrl_dev_eval[arm_lbl] = arm_d

        # Update ONLY `stated_error_dev` on `s3_system_members_predictions.parquet` & assert ALL other 21 columns BIT-FOR-BIT IDENTICAL!
        tbl_old = pq.read_table(pred_pq)
        arms_p = tbl_old["arm"].to_pylist()
        strats_p = tbl_old["stratum"].to_pylist()
        tiers_p = tbl_old["tier"].to_pylist()
        ops_p = tbl_old["own_profile_status"].to_pylist()
        old_serr = tbl_old["stated_error_dev"].to_pylist()

        new_serr = []
        n_changed_serr = 0
        rows_per_arm: Counter = Counter()
        for a, st, tl, op, os_v in zip(arms_p, strats_p, tiers_p, ops_p, old_serr):
            rows_per_arm[a] += 1
            if not a.startswith("s3_"):
                new_serr.append(os_v)
            elif st not in ("F", "G") or op == "NO_OWN_PROFILE_HIT":
                new_serr.append(None)
                if os_v is not None:
                    n_changed_serr += 1
            else:
                se_v = tier_strat_stated_err.get((st, tl), tier_stated_err.get(tl))
                se_f = float(se_v) if se_v is not None else None
                new_serr.append(se_f)
                if os_v is None or se_f is None or abs(float(os_v) - float(se_f)) > 1e-6:
                    n_changed_serr += 1

        col_idx = tbl_old.schema.get_field_index("stated_error_dev")
        tbl_new = tbl_old.set_column(col_idx, "stated_error_dev", pa.array(new_serr, type=pa.float32()))

        # STRICT BIT-FOR-BIT VERIFICATION OF ALL OTHER 21 COLUMNS (Change 6!)
        assert tbl_new.num_rows == tbl_old.num_rows == 1586634
        assert tbl_new.schema == tbl_old.schema
        for cname in tbl_old.column_names:
            if cname == "stated_error_dev":
                continue
            assert tbl_new[cname].equals(tbl_old[cname]), f"FATAL: non-stated_error_dev column '{cname}' changed!"

        tmp_out = S3_WORK / "s3_system_members_predictions.tmp.parquet"
        pq.write_table(tbl_new, tmp_out, compression="zstd")
        tmp_out.replace(pred_pq)
        new_pred_sha = sha256_file(pred_pq)

        # Verify zero uncalibrated stated_error_dev leaks on updated parquet!
        uncal_leaks = sum(
            1 for a, st, op, se in zip(arms_p, strats_p, ops_p, new_serr)
            if a.startswith("s3_") and (st in ("E", "P", "R") or op == "NO_OWN_PROFILE_HIT") and se is not None
        )
        assert uncal_leaks == 0, f"Uncalibrated stated_error_dev leak: {uncal_leaks}"

        # Recompute Change 3 expected chance calls table using best-of-5 dev_neg_t1_by_stratum!
        obs_t1_no_own = {
            r["stratum"]: int(r["observed_t1_no_own_fams"])
            for r in old_aud["change3_expected_chance_vs_observed_t1_by_stratum"]
            if r["stratum"] != "ALL"
        }
        tot_neg_all = sum(dev_neg_total_by_stratum.values())
        tot_neg_t1_all = sum(dev_neg_t1_by_stratum.values())
        pooled_neg_t1_fpr = tot_neg_t1_all / max(1, tot_neg_all)
        ch3_table = []
        for s_k in ("E", "F", "G", "P", "R"):
            cand_n = int(no_own_cand_by_stratum.get(s_k, 0))
            dn_n = int(dev_neg_total_by_stratum.get(s_k, 0))
            dn_t1 = int(dev_neg_t1_by_stratum.get(s_k, 0))
            fpr_s = (dn_t1 / dn_n) if dn_n > 0 else None
            ch3_table.append({
                "stratum": s_k,
                "n_no_own_with_any_op60_cand": cand_n,
                "dev_neg_n_stratum": dn_n,
                "dev_neg_t1_called_stratum": dn_t1,
                "dev_neg_t1_fpr_stratum": round(fpr_s, 6) if fpr_s is not None else None,
                "expected_chance_t1_calls_at_stratum_fpr": round(cand_n * fpr_s, 1) if fpr_s is not None else None,
                "expected_chance_t1_calls_at_pooled_fpr": round(cand_n * pooled_neg_t1_fpr, 1),
                "observed_t1_no_own_fams": int(obs_t1_no_own.get(s_k, 0)),
            })
        tot_cand_all = sum(no_own_cand_by_stratum.values())
        ch3_table.append({
            "stratum": "ALL",
            "n_no_own_with_any_op60_cand": int(tot_cand_all),
            "dev_neg_n_stratum": int(tot_neg_all),
            "dev_neg_t1_called_stratum": int(tot_neg_t1_all),
            "dev_neg_t1_fpr_stratum": round(pooled_neg_t1_fpr, 6),
            "expected_chance_t1_calls_at_stratum_fpr": round(sum(x["expected_chance_t1_calls_at_stratum_fpr"] or 0.0 for x in ch3_table), 1),
            "expected_chance_t1_calls_at_pooled_fpr": round(tot_cand_all * pooled_neg_t1_fpr, 1),
            "observed_t1_no_own_fams": int(sum(obs_t1_no_own.values())),
        })

        # Update s3_calibrator.json tier_stated_err (weights/mu/sd 100% unchanged!)
        cal["tier_stated_err"] = tier_stated_err
        cal["dev_selection_rule"] = "best_of_5_matching_frozen_table"
        cal_path.write_text(json.dumps(cal, indent=2) + "\n")

        # Update s3_audit.json cleanly!
        old_aud["timestamp_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        old_aud["bestof5_update_wall_seconds"] = round(time.time() - t0, 2)
        old_aud["change1_bestof5_verification"] = {
            "dev_selection_rule": "best-of-5 fold-masked candidates ranked by (-oof_score, -n_direct_anchors, statement) — IDENTICAL to frozen table",
            "same_fold_dev_anchor_leaks": same_fold_dev_anchor_leaks,
            "frozen_wfull_max_abs_diff": max_w_diff,
            "all_21_other_columns_bit_identical_to_reviewed_sha": old_pred_sha,
            "n_rows_stated_error_dev_updated": n_changed_serr,
            "total_rows_verified_unchanged": 1586634,
        }
        old_aud["fold_masked_cv_verified"]["dev_oof_eval_parquet"] = {
            "path": str(old_oof_pq),
            "bytes": old_oof_pq.stat().st_size,
            "sha256": sha256_file(old_oof_pq),
        }
        old_aud["rows_per_arm"] = dict(sorted(rows_per_arm.items()))
        old_aud["dev_oof_thresholds_ge2gen"] = oof_thr
        old_aud["dev_oof_by_tier_pooled"] = tier_oof_report
        old_aud["dev_oof_by_stratum_tier_used_in_parquet"] = tier_strat_oof_report
        old_aud["dev_eval_control_arms_foldmasked"] = ctrl_dev_eval
        old_aud["change3_expected_chance_vs_observed_t1_by_stratum"] = ch3_table
        old_aud["output_parquet"] = {
            "path": str(pred_pq),
            "bytes": pred_pq.stat().st_size,
            "sha256": new_pred_sha,
        }
        aud_path.write_text(json.dumps(old_aud, indent=2) + "\n")

        print("=== S3 BEST-OF-5 FOLD-MASKED DEV OOF ===", flush=True)
        print(json.dumps(oof_thr, indent=2), flush=True)
        print(json.dumps({k: v for k, v in tier_strat_oof_report.items() if k.startswith(("F|T1", "G|T1", "F|T2", "G|T2"))}, indent=2), flush=True)
        print("=== S3 CHANGE 3 (BEST-OF-5) ===", flush=True)
        print(json.dumps(ch3_table, indent=2), flush=True)
        print(f"=== DONE S3 Step 02 best-of-5 update in {time.time()-t0:.2f}s (new SHA={new_pred_sha}) ===", flush=True)
    finally:
        shutil.rmtree(ddb_tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
