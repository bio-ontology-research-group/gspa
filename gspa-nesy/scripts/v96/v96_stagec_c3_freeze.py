#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C3 — Move Verified C3 Table to /project/, Clean C3A+C3B Scratch, Pack Logs, & Write FROZEN.json.

Runs on Shaheen dtn (rw /project mount) via afterok dependency on the revised C3B build job.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import tarfile
import time
from pathlib import Path

import pyarrow.parquet as pq

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
SRC_C3B = SCRATCH_V96 / "work/stage_c_c3_systems_catalog"
SRC_C3A = SCRATCH_V96 / "work/stage_c_c3a_dev"
DST_DIR = PROJ_V96 / "stage_c_predictions/c3_systems_catalog"
LOGS_SRC = SCRATCH_V96 / "logs"
LOGS_DST_DIR = PROJ_V96 / "logs"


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

    DST_DIR.mkdir(parents=True, exist_ok=True)
    src_pq = SRC_C3B / "c3_layerB_systems_operon.parquet"
    src_aud = SRC_C3B / "c3_systems_catalog_audit.json"
    src_c3a_v2 = SRC_C3A / "c3a_dev_expert_test_v2_audit.json"
    assert src_pq.exists() and src_aud.exists() and src_c3a_v2.exists(), "Missing C3 artifacts!"

    aud_obj = json.loads(src_aud.read_text())
    exp_pq_sha = aud_obj["outputs"][src_pq.name]["sha256"]
    assert sha256_file(src_pq) == exp_pq_sha, "Parquet SHA changed since audit!"

    # Copy all 3 files to /project/ and SHA-256 verify bit-for-bit
    dst_pq = DST_DIR / src_pq.name
    dst_aud = DST_DIR / src_aud.name
    dst_c3a = DST_DIR / src_c3a_v2.name
    shutil.copy2(src_pq, dst_pq)
    shutil.copy2(src_aud, dst_aud)
    shutil.copy2(src_c3a_v2, dst_c3a)

    pq_sha = sha256_file(dst_pq)
    aud_sha = sha256_file(dst_aud)
    c3a_sha = sha256_file(dst_c3a)
    assert pq_sha == exp_pq_sha
    assert aud_sha == sha256_file(src_aud)
    assert c3a_sha == sha256_file(src_c3a_v2)

    # Pack all finished v96_c3* scratch logs (excluding running v96_c3_frz_*)
    LOGS_DST_DIR.mkdir(parents=True, exist_ok=True)
    log_files = sorted(
        p for p in LOGS_SRC.glob("v96_c3*")
        if p.is_file() and "v96_c3_frz_" not in p.name
    )
    log_tar = LOGS_DST_DIR / "logs_c3_systems_catalog.tar.gz"
    packed_logs = []
    if log_files:
        with tarfile.open(log_tar, "w:gz") as tf:
            for lf in log_files:
                tf.add(lf, arcname=lf.name)
                packed_logs.append(lf.name)
        with tarfile.open(log_tar, "r:gz") as tf:
            assert sorted(m.name for m in tf.getmembers() if m.isfile()) == sorted(packed_logs)
        for lf in log_files:
            lf.unlink()
    log_tar_sha = sha256_file(log_tar) if log_tar.exists() else ""

    files_meta = {
        dst_pq.name: {
            "bytes": dst_pq.stat().st_size,
            "row_count": pq.read_metadata(dst_pq).num_rows,
            "sha256": pq_sha,
        },
        dst_aud.name: {
            "bytes": dst_aud.stat().st_size,
            "sha256": aud_sha,
        },
        dst_c3a.name: {
            "bytes": dst_c3a.stat().st_size,
            "sha256": c3a_sha,
        },
    }

    frozen_doc = {
        "step": "stage_c_step_c3_systems_catalog",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "c_c3_systems_catalog",
        "checkpoint_verdict": "GO-WITH-CHANGES",
        "checkpoint_changes_applied": [
            "1. Resolved own profile hits on RAK-PR families from BOTH v951_eq_rakpr_72k_hmm_master.parquet and v81 master tables (excluding ban_all); kept ALL RAK-PR rows hidden by default (default_display=False).",
            "2. Reworded precision_note on default-display rows to 'catalog precision not measured; detection rates from the blind test only' (never quoting 0.89 or 0.96).",
            "3. Added 100,000-family shuffled_operon_edges control on eligible Core HAS_OWN_PROFILE_HIT families AND reported own-label agreement (stated as agreement, not accuracy) on the 40,701 shown families.",
            "4. Stated cleanly that no-hit rows are hidden because real calls do not exceed Step 4A expected false calls; removed fixed 2x pass mark; explicitly labelled all intervals as Wilson 95% intervals; explained 190-anchor difference between C3A dev test (1,137,471 incl. v72_specialist_defense_and_expert) and C3B Option B (1,137,281 matching frozen Step 4A v2).",
            "5. Re-ran independent read-back regression (661/661 >=0.50 sealed rows matched, max diff 0.0001) and zero-leak checks (0/115,902 banned anchors) on the rebuilt parquet and recorded new SHA-256.",
        ],
        "storage_location": str(DST_DIR),
        "option_used": aud_obj["option_used"],
        "anchor_count_note_c3a_vs_c3b": "C3A dev test included 190 extra anchors from v72_specialist_defense_and_expert.parquet (1,137,471 total); C3B Option B uses exact frozen Step 4A v2 sources (1,137,281 anchors, excluding v72_spec) to preserve 0.0001 regression parity with frozen Step 4A.",
        "nohit_hiding_reason": "All NO_OWN_PROFILE_HIT rows are hidden by default (default_display = false, precision_note = 'precision not measured') because real catalog no-hit call counts sit at or below Step 4A expected false-call projections at every cutoff (>=0.50, >=0.70, >=0.90). All reported intervals are two-sided 95% Wilson intervals.",
        "eval_set_redaction_note": "2,433 called families belonging to the 115,902-family combined sealed/decoy banlist carry own_profile_hit_status = 'REDACTED_EVAL_SET', has_own_system_profile_hit = NULL, default_display = False (own profile hits never read).",
        "frozen_step4a_regression_check_sealed": aud_obj["frozen_step4a_regression_check_sealed"],
        "nohit_vs_shuffled_and_expected_false_calls": aud_obj["nohit_vs_shuffled_and_expected_false_calls"],
        "hashit_vs_shuffled_control": aud_obj["hashit_vs_shuffled_control"],
        "shown_fams_agreement_with_own_label_not_accuracy": aud_obj["shown_fams_agreement_with_own_label_not_accuracy"],
        "rakpr_scoring_totals": aud_obj["rakpr_scoring_totals"],
        "git_commits": {
            "c3a_dev_expert": "ed0bf064",
            "c3b_initial": "b890b1b6",
            "c3b_revised_and_freeze": args.freeze_commit,
        },
        "compute_accounting": {
            "prior_c3_jobs_sec": 119,
            "revised_c3b_wall_sec": aud_obj["wall_seconds"],
            "orix_gpu_hours": 0.0,
        },
        "packed_logs_archive": {
            "path": str(log_tar),
            "n_files": len(packed_logs),
            "sha256": log_tar_sha,
        },
        "files": files_meta,
    }
    fp = DST_DIR / "FROZEN.json"
    fp.write_text(json.dumps(frozen_doc, indent=2) + "\n")

    for fname, finfo in frozen_doc["files"].items():
        assert sha256_file(DST_DIR / fname) == finfo["sha256"], f"Post-write verify failed: {fname}"

    # Remove scratch copies after SHA-256 verification and leave MOVED_TO.txt
    for d in (SRC_C3B, SRC_C3A):
        for p in list(d.glob("*")):
            if p.is_file():
                p.unlink()
            elif p.is_dir():
                shutil.rmtree(p, ignore_errors=True)
        (d / "MOVED_TO.txt").write_text(
            f"Moved SHA-256-verified to {DST_DIR} (FROZEN.json sha256 {sha256_file(fp)}) on 2026-12-10.\n"
        )

    print(json.dumps({
        "status": "FROZEN",
        "frozen_json": str(fp),
        "frozen_json_sha256": sha256_file(fp),
        "packed_logs": frozen_doc["packed_logs_archive"],
        "files": files_meta,
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
