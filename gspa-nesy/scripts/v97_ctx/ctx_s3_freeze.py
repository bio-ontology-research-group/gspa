#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S3 Freeze & Archive (runs on Shaheen `dtn` partition):
Archives `s3_system_members_predictions.parquet`, `s3_calibrator.json`, `s3_audit.json`,
`s3_dev_oof_eval.parquet`, and complete `FROZEN.json` to
`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s3_system_members/` with SHA-256 verification,
then cleans `/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s3_system_members/work/`.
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
    ap.add_argument("--r2-verdict-summary", default="ctx-s3-r2 passed after applying all 6 required changes from ctx-s3")
    args = ap.parse_args()
    t0 = time.time()

    work_files = [
        S3_WORK / "s3_system_members_predictions.parquet",
        S3_WORK / "s3_calibrator.json",
        S3_WORK / "s3_audit.json",
        S3_WORK / "s3_dev_oof_eval.parquet",
    ]
    for p in work_files:
        assert p.exists(), f"Missing S3 file: {p}"

    aud = json.loads((S3_WORK / "s3_audit.json").read_text())
    assert sha256_file(S3_WORK / "s3_system_members_predictions.parquet") == aud["output_parquet"]["sha256"]
    assert int(aud["parquet_integrity_checks"]["banned_seq_leaks"]) == 0
    assert int(aud["parquet_integrity_checks"]["banned_anchor_leaks"]) == 0
    assert int(aud["parquet_integrity_checks"]["uncalibrated_serr_leaks"]) == 0
    assert int(aud["fold_masked_cv_verified"]["same_fold_dev_anchor_leaks"]) == 0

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
            "ctx-s3": "GO-WITH-CHANGES (6 required changes)",
            "ctx-s3-r2": args.r2_verdict_summary,
        },
        "git_commits": {"s3_r2_build": "fdc6567b", "freeze": args.freeze_commit},
        "verdict_changes_applied": {
            "change_1_fold_masked_dev_anchors": aud["fold_masked_cv_verified"],
            "change_2_uncalibrated_stated_error_dev_null": (
                "stated_error_dev is NULL (not calibrated) for ALL strata E/P/R rows AND ALL non-banned "
                "NO_OWN_PROFILE_HIT rows (uncalibrated_serr_leaks = 0 verified). Novel NO_OWN_PROFILE_HIT "
                "families are presented as reach only; calibrated F/G masked-member OOF error is retained "
                "for F/G HAS_OWN_PROFILE_HIT and F/G REDACTED_EVAL_SET rows."
            ),
            "change_3_expected_chance_vs_observed_t1": aud["change3_expected_chance_vs_observed_t1_by_stratum"],
            "change_4_contig_scrambled_plain_figures": (
                "Plain figures reported for contig_scrambled (dev recall at >=0.85, total T1 families, and "
                "NO_OWN_PROFILE_HIT T1 families); Rule 4 pass/fail call left to the scorer. T2 and T3 failed "
                "catalog-wide label_permuted on NO_OWN_PROFILE_HIT (~92% and ~76% of real) and are strictly "
                "excluded from headline; note also that label_permuted can hardly fail in T1 because two random "
                "families rarely carry the same system type, making contig_scrambled the informative control there."
            ),
            "change_5_b4a_rules_carryover_disclosure": (
                "The carried-over frozen Step 4A `b4a_rules_*` arm was NOT rebuilt with the full 165,902 ban list: "
                "36, 33, and 5 rows across its three arms name an anchor family banned on another public list "
                "(0 from targets_systems.tsv sealed)."
            ),
            "mandatory_captions": [
                "Error rate is inferred from masked members, which do have a profile match and may differ from families without a profile hit.",
                "Only TPR and FPR transfer to the catalog base rate; 10:1 dev precision is not catalog precision.",
                "Anchors are lenient single-profile hits (top anchor type counts recorded in s3_audit.json).",
                "Agreement with curated annotation is not experimental confirmation.",
            ],
        },
        "dev_oof_thresholds_foldmasked": aud["dev_oof_thresholds_ge2gen"],
        "dev_eval_control_arms_foldmasked": aud["dev_eval_control_arms_foldmasked"],
        "files": copied,
    }
    (PROJ_FRZ / "FROZEN.json").write_text(json.dumps(frozen_meta, indent=2) + "\n")

    # Clean scratch work/ ONLY after verified /project archive!
    shutil.rmtree(S3_WORK, ignore_errors=True)
    print(f"FROZEN & ARCHIVED s3_system_members to {PROJ_FRZ} in {time.time()-t0:.2f}s; scratch work/ cleaned={not S3_WORK.exists()}", flush=True)


if __name__ == "__main__":
    main()
