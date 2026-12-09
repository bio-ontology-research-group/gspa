#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4E-1 — Freeze script applying all 7 required changes from c_b4e1_struct_ec_catalog/verdict.md.

Preserves both reviewed Layer B parquets BIT-FOR-BIT IDENTICAL to reviewed SHA-256s,
removes the superseded v1 work directory (Change 7), and writes FROZEN.json.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import time
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
SRC_DIR = ROOT / "gspa-v9.6/work/stage_b_b4e1_struct_ec_catalog_v2"
V1_DIR = ROOT / "gspa-v9.6/work/stage_b_b4e1_struct_ec_catalog"
FREEZE_DIR = ROOT / "gspa-v9.6/stage_b_predictions/b4e1_struct_ec_catalog"

EXPECTED_SHA = {
    "b4e1_layerB_chemistry_class_ec3.parquet": "321d087f6e8f7e45299eaba89892a58d6ada63c203fb7e2b6380017c2b49988c",
    "b4e1_layerB_exact_ec4_fold_only.parquet": "c19e23b42ad1e0c875fc1ddb9e4c2cc939820073f1846cca2e7063119e72946b",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    FREEZE_DIR.mkdir(parents=True, exist_ok=True)
    files_meta = {}
    for fname in (
        "b4e1_layerB_chemistry_class_ec3.parquet",
        "b4e1_layerB_exact_ec4_fold_only.parquet",
        "b4e1_struct_ec_catalog_audit.json",
    ):
        src = SRC_DIR / fname
        dst = FREEZE_DIR / fname
        shutil.copy2(src, dst)
        sh = sha256_file(dst)
        if fname in EXPECTED_SHA:
            assert sh == EXPECTED_SHA[fname], f"SHA mismatch on {fname}: {sh} != {EXPECTED_SHA[fname]}"
        files_meta[fname] = {"path": str(dst), "bytes": dst.stat().st_size, "sha256": sh}

    # Change 7: remove superseded v1 work directory
    v1_removed = False
    if V1_DIR.exists():
        shutil.rmtree(V1_DIR)
        v1_removed = True

    frozen = {
        "step": "stage_b_step4e1_layerB_struct_ec_catalog",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "c_b4e1_struct_ec_catalog",
        "checkpoint_verdict": "GO-WITH-CHANGES",
        "frozen_source_run": "v2 (git ae1b8951, job 16551347, 37.2s wall)",
        "superseded_v1_removed": v1_removed,
        "non_destructive_v951_untouched": True,
        "ec4_has_probability_column": False,
        "required_changes_applied": {
            "change_1_bit_for_bit_freeze": "Both reviewed parquets copied unchanged with identical SHA-256 checksums (321d087f... and c19e23b4...).",
            "change_2_validation_scope_and_limits": (
                "The class b2 score is validated ONLY on labelled hidden families. ~1,134,000 of 1,201,033 rows are outside every evaluation list "
                "(~369,000 below 15% identity). In Step 2 the scorer found the score reads too high for families far from any same-EC reference "
                "(0.42–0.72 right against a mean score of 0.85) and ~5 points high under the strict truth rule. No accuracy is claimed for unlabelled "
                "families. 194,705 class rows sit below score 0.50 (downstream consumers must choose a score cut-off); 13,400 4-digit rows have no "
                "class row because they fail the class margin threshold; 11 class rows pass only when both suppliers are combined."
            ),
            "change_3_t1prok_supplier_caveat": (
                "The 68,926 catalog_t1prok-supplier class rows reflect same-profile label agreement rather than independent fold evidence (as the scorer "
                "ruled in Step 2). Their 20,530 rows below 15% identity (mean score 0.82) rest on almost no dev cases (only 1 of 67 validation calls below "
                "12% identity); the score request asks the scorer to report catalog_t1prok calls stratified by identity bin."
            ),
            "change_4_gross_consistency_deltas": (
                "Gross deltas on sealed sets vs Steps 1 & 2 (causes not assumed beyond top-hit ban): "
                "Class (targets_stageB sealed vs Step 2): 8 lost (7 newly banned top hit), 1 new, 1 changed; 33 score differences > 0.001 (10 > 0.01, largest 0.36). "
                "4-digit (targets_pilot2 sealed vs Step 1): 81 lost (77 newly banned top hit), 14 new, 15 changed. Score request asks the scorer to inspect these."
            ),
            "change_5_deferred_plan_columns": (
                "Plan Layer B columns omitted and deferred: per-family null rate, measured precision on single-blank families, labelled/blank stratum column, "
                "and mapped GO terms. No catalog-scale random-hit control was run."
            ),
            "change_6_nb_tier_caveat": (
                "The neighbourhood-supported 4-digit tier (nb_yes, 19,812 rows) must always be cited alongside Step 1's blind numbers "
                "(0.809 vs 0.770 expected, p = 0.04; zero gain at >= 30% identity; gain concentrated in no-detectable-similarity stratum at 96% reach loss)."
            ),
            "change_7_cleanup_and_cost": (
                "Superseded first-run folder stage_b_b4e1_struct_ec_catalog removed. Total Step 4E-1 compute across all 4 build jobs "
                "(16551214 failed 5s, 16551273 failed 5s, 16551281 v1 42s, 16551347 v2 37s -> 89s total, ~0.025 Shaheen node-hr; "
                "each Shaheen workq node allocates 192 physical cores / 384 hardware threads) plus this freeze job."
            ),
        },
        "files": files_meta,
    }
    fp = FREEZE_DIR / "FROZEN.json"
    fp.write_text(json.dumps(frozen, indent=2) + "\n")
    print(f"FROZEN Step 4E-1 at {fp} (SHA256={sha256_file(fp)}, v1_removed={v1_removed})", flush=True)


if __name__ == "__main__":
    main()
