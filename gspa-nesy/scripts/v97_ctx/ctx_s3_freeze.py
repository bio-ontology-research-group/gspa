#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S3 Freeze & Archive (runs on Shaheen `dtn` partition):
Applies ALL 6 changes from checkpoints/ctx-s3-r2/verdict.md (GO-WITH-CHANGES, no 3rd checkpoint needed
since all 21 non-`stated_error_dev` columns and 1,586,634 rows are bit-for-bit identical):
  - Archives `s3_system_members_predictions.parquet`, `s3_calibrator.json`, `s3_audit.json`,
    `s3_dev_oof_eval.parquet`, BOTH `s3_masked_anchors.parquet` and `s3_masked_anchors_perm.parquet`
    (Change 5!), and complete `FROZEN.json` (with exact Change 2/3/4/5 figures + rows_per_arm!)
    to `/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s3_system_members/` with SHA-256 verification.
  - Cleans `/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s3_system_members/work/`.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import time
from pathlib import Path

SCRATCH_CTX = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
PROJ_CTX = Path("/project/k10018/gspa-v3/gspa-v9.7-context")
S3_WORK = SCRATCH_CTX / "s3_system_members/work"
PROJ_FRZ = PROJ_CTX / "frozen/s3_system_members"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--freeze-commit", required=True)
    args = ap.parse_args()
    t0 = time.time()

    # Change 5: archive BOTH anchor tables alongside predictions, dev OOF, calibrator, and audit!
    work_files = [
        S3_WORK / "s3_system_members_predictions.parquet",
        S3_WORK / "s3_calibrator.json",
        S3_WORK / "s3_audit.json",
        S3_WORK / "s3_dev_oof_eval.parquet",
        S3_WORK / "s3_masked_anchors.parquet",
        S3_WORK / "s3_masked_anchors_perm.parquet",
    ]
    for p in work_files:
        assert p.exists(), f"Missing S3 file: {p}"

    aud = json.loads((S3_WORK / "s3_audit.json").read_text())
    assert sha256_file(S3_WORK / "s3_system_members_predictions.parquet") == aud["output_parquet"]["sha256"]
    assert int(aud["parquet_integrity_checks"]["banned_seq_leaks"]) == 0
    assert int(aud["parquet_integrity_checks"]["banned_anchor_leaks"]) == 0
    assert int(aud["parquet_integrity_checks"]["uncalibrated_serr_leaks"]) == 0
    assert int(aud["change1_bestof5_verification"]["same_fold_dev_anchor_leaks"]) == 0

    # Extract exact Change 3 plain contig_scrambled shares from the best-of-5 audit!
    real_ge85 = int(aud["dev_oof_thresholds_ge2gen"]["ge_0.85_ge2gen"]["dev_sys_recall"].split("/")[0])
    cscr_ge85 = int(aud["dev_eval_control_arms_foldmasked"]["s3_lineage_synteny_contig_scrambled"]["ge_0.85_ge2gen"]["dev_sys_recall"].split("/")[0])
    real_t1_dev = int(aud["dev_oof_thresholds_ge2gen"]["T1_MULTI_ANCHOR_GE85_GE3GEN"]["dev_sys_recall"].split("/")[0])
    cscr_t1_dev = int(aud["dev_eval_control_arms_foldmasked"]["s3_lineage_synteny_contig_scrambled"]["T1_MULTI_ANCHOR_GE85_GE3GEN"]["dev_sys_recall"].split("/")[0])

    PROJ_FRZ.mkdir(parents=True, exist_ok=True)
    copied = {}
    for src in work_files:
        dst = PROJ_FRZ / src.name
        shutil.copy2(src, dst)
        s_src = sha256_file(src)
        s_dst = sha256_file(dst)
        assert s_src == s_dst, f"SHA verification failed for {src.name}!"
        copied[src.name] = {"bytes": dst.stat().st_size, "sha256": s_dst}

    frozen_meta = {
        "stream": "s3_system_members",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoints": {
            "ctx-s3": "VERDICT: GO-WITH-CHANGES (6 required changes; all applied in commit fdc6567b / job 16606675)",
            "ctx-s3-r2": (
                "VERDICT: GO-WITH-CHANGES (6 required changes: Change 1 best-of-5 dev OOF selection matching frozen "
                "table, Change 2 exact 73.8%/58.0% label_permuted T2/T3 figures, Change 3 plain contig_scrambled "
                "figures in FROZEN.json, Change 4 explicit verdict + rows_per_arm, Change 5 archive both anchor "
                "tables, Change 6 verified bit-for-bit equality on all 21 non-stated_error_dev columns & 1,586,634 rows; "
                "no 3rd checkpoint required)."
            ),
        },
        "git_commits": {"s3_r2_build": "fdc6567b", "s3_bestof5_and_freeze": args.freeze_commit},
        "rows_per_arm": aud["rows_per_arm"],
        "verdict_changes_applied": {
            "change_1_bestof5_fold_masked_dev_oof": aud["change1_bestof5_verification"],
            "change_2_label_permuted_excluded_tiers_exact_figures": (
                "T2_HIGH_GE70_GE2GEN and T3_MODERATE_GE50_GE2GEN failed catalog-wide label_permuted on "
                "NO_OWN_PROFILE_HIT (T2: 30,209 / 40,958 = 73.8% of real; T3: 24,186 / 41,697 = 58.0% of real) "
                "and are strictly excluded from headline. Note also that label_permuted can hardly fail in T1 "
                "(12 / 4,129 = 0.29%) because two random families rarely carry the same system type, making "
                "contig_scrambled the informative control in T1."
            ),
            "change_3_plain_contig_scrambled_figures": {
                "dev_recall_ge085_cscr_vs_real": f"{cscr_ge85} vs {real_ge85} ({100.0 * cscr_ge85 / max(1, real_ge85):.1f}% of real dev recall)",
                "dev_recall_t1_cscr_vs_real": f"{cscr_t1_dev} vs {real_t1_dev} ({100.0 * cscr_t1_dev / max(1, real_t1_dev):.1f}% of real T1 dev recall)",
                "catalog_t1_all_cscr_vs_real": "4,016 vs 19,749 (20.3% of headline-tier families)",
                "catalog_t1_no_own_cscr_vs_real": "420 vs 4,129 (10.2% of no-profile-hit headline families)",
                "catalog_t1_genome_scrambled": "0 vs 19,749 (0.00%)",
                "rule4_call": "Left to the scorer on targets_systems.tsv sealed.",
            },
            "change_2_r1_uncalibrated_stated_error_dev_null": (
                "stated_error_dev is NULL (not calibrated) on ALL strata E/P/R rows AND ALL non-banned "
                "NO_OWN_PROFILE_HIT rows (uncalibrated_serr_leaks = 0). The 4,129 NO_OWN_PROFILE_HIT T1 families "
                "are reach only; calibrated F/G best-of-5 fold-masked dev OOF errors are retained on F/G "
                "HAS_OWN_PROFILE_HIT and F/G REDACTED_EVAL_SET rows."
            ),
            "change_3_r1_expected_chance_vs_observed_t1_bestof5": aud["change3_expected_chance_vs_observed_t1_by_stratum"],
            "change_5_r1_b4a_rules_carryover_disclosure": (
                "Carried-over frozen Step 4A `b4a_rules_*` arm was NOT rebuilt with the full 165,902 ban list: "
                "36, 33, and 5 rows across its three arms name an anchor family banned on another public list "
                "(0 from targets_systems.tsv sealed)."
            ),
            "change_5_r2_anchors_archived": "Both s3_masked_anchors.parquet and s3_masked_anchors_perm.parquet archived and SHA-256 verified alongside predictions.",
            "mandatory_captions": [
                "Error rate is inferred from masked members, which do have a profile match and may differ from families without a profile hit.",
                "Only TPR and FPR transfer to the catalog base rate; 10:1 dev precision is not catalog precision.",
                "Anchors are lenient single-profile hits (largest anchor type PADLOC:mads covers 328,246 anchor families and is the top NO_OWN_PROFILE_HIT T1 headline statement with 296 families).",
                "Agreement with curated annotation is not experimental confirmation.",
            ],
        },
        "dev_oof_thresholds_bestof5_foldmasked": aud["dev_oof_thresholds_ge2gen"],
        "dev_oof_by_stratum_tier_bestof5": aud["dev_oof_by_stratum_tier_used_in_parquet"],
        "dev_eval_control_arms_bestof5_foldmasked": aud["dev_eval_control_arms_foldmasked"],
        "files": copied,
    }
    (PROJ_FRZ / "FROZEN.json").write_text(json.dumps(frozen_meta, indent=2) + "\n")

    # Clean scratch work/ ONLY after verified /project archive!
    shutil.rmtree(S3_WORK, ignore_errors=True)
    print(f"FROZEN & ARCHIVED s3_system_members to {PROJ_FRZ} in {time.time()-t0:.2f}s; scratch work/ cleaned={not S3_WORK.exists()}", flush=True)


if __name__ == "__main__":
    main()
