#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C4 — Apply All 5 c_c4_domain_chop_60k Changes, Archive to /project/, & Write FROZEN.json.

Runs on Shaheen dtn (rw /project mount):
  - Preserves c4_domain_chop_50k_eval.parquet (e4c787ca...) and c4_merizo_domains_60k.parquet (39f77c45...)
    bit-for-bit identical to reviewed SHA-256s.
  - Appends has_full_chain_ec4_in_same_search and disagrees_with_full_chain_ec4_class nullable boolean columns
    to c4_layerB_domain_chop_ec3_fallback.parquet (c_c4 change 1: flags 106 Step 3 fallback families / 125 rows /
    76 default_display that carry a whole-protein 4-digit call in the same search, incl. 23 rows [7 control, 16 dark]
    whose domain class disagrees with that 4-digit call's 3-digit class; NULL for 50,412 new structures where 4-digit
    calls were not computed).
  - Moves all 4 files SHA-256-verified to /project/k10018/gspa-v3/gspa-v9.6/stage_c_predictions/c4_domain_chop_60k/,
    removes scratch copies leaving MOVED_TO.txt, packs v96_c4_* logs to /project/.../logs/logs_c4_domain_chop_60k.tar.gz,
    and writes FROZEN.json documenting all 5 required changes (incl. 0.754 node-hr, ban-list 'not applicable', length +
    pLDDT + equal-length domain-share breakdown, and 56 multi-class families).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import tarfile
import time
from collections import defaultdict
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
SRC_DIR = SCRATCH_V96 / "work/stage_c_c4_60k"
DST_DIR = PROJ_V96 / "stage_c_predictions/c4_domain_chop_60k"
LOGS_SRC = SCRATCH_V96 / "logs"
LOGS_DST_DIR = PROJ_V96 / "logs"

B3_FROZEN_EC_PQ = PROJ_V96 / "stage_b_predictions/b3_domain_chop_10k/b3_domain_chop_ec_calls.parquet"
EXP_EVAL_SHA = "e4c787ca08e67e0d029cb3ce290ed1a05642ae1bff7ca313daab92962b87c6e2"
EXP_FB_ORIG_SHA = "89ba9bafcfa03846abac7ff6c2cbfe7a010bceb310ad76d569726930a915f1d3"
EXP_DOM_SHA = "39f77c45073ff3cb89bdada64f308cfb90144a81248ca7d5303d05f5f8989771"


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
    src_eval = SRC_DIR / "c4_domain_chop_50k_eval.parquet"
    src_fb = SRC_DIR / "c4_layerB_domain_chop_ec3_fallback.parquet"
    src_dom = SRC_DIR / "c4_merizo_domains_60k.parquet"
    src_aud = SRC_DIR / "c4_domain_chop_60k_audit.json"

    # 1. Verify reviewed candidate files bit-for-bit before touching anything
    assert sha256_file(src_eval) == EXP_EVAL_SHA, "Eval parquet SHA mismatch!"
    assert sha256_file(src_fb) == EXP_FB_ORIG_SHA, "Orig fallback parquet SHA mismatch!"
    assert sha256_file(src_dom) == EXP_DOM_SHA, "Merizo domains parquet SHA mismatch!"
    aud_obj = json.loads(src_aud.read_text())

    # 2. Copy eval, domains, and build audit to /project/ and verify bit-for-bit
    dst_eval = DST_DIR / src_eval.name
    dst_dom = DST_DIR / src_dom.name
    dst_aud = DST_DIR / src_aud.name
    shutil.copy2(src_eval, dst_eval)
    shutil.copy2(src_dom, dst_dom)
    shutil.copy2(src_aud, dst_aud)
    assert sha256_file(dst_eval) == EXP_EVAL_SHA
    assert sha256_file(dst_dom) == EXP_DOM_SHA
    aud_sha = sha256_file(dst_aud)
    assert aud_sha == sha256_file(src_aud)

    # 3. Apply c_c4 change 1: flag Step 3 fallback rows carrying a whole-protein 4-digit call in the same search
    b3_ec = pq.read_table(B3_FROZEN_EC_PQ).to_pylist()
    b3_full_ec4_to_ec3: dict[str, set[str]] = defaultdict(set)
    for r in b3_ec:
        if r["arm"] == "full_chain" and r["assertion_type"] == "EXACT_ACTIVITY_FOLD_ONLY":
            ec4 = r["statement"]
            parts = ec4.split(".")
            assert len(parts) == 4
            b3_full_ec4_to_ec3[r["fam_id"]].add(f"{parts[0]}.{parts[1]}.{parts[2]}.-")

    fb_tbl = pq.read_table(src_fb)
    fids = fb_tbl["fam_id"].to_pylist()
    in_b3s = fb_tbl["in_stageb_targets_b3"].to_pylist()
    stmts = fb_tbl["statement"].to_pylist()
    cohs = fb_tbl["structure_cohort"].to_pylist()
    disps = fb_tbl["default_display"].to_pylist()

    has_fc_ec4_col: list[bool | None] = []
    disagree_fc_ec4_col: list[bool | None] = []
    fams_with_fc_ec4 = set()
    rows_with_fc_ec4 = 0
    rows_disp_with_fc_ec4 = 0
    disagree_by_coh = {"control": 0, "dark": 0, "novelfold": 0}
    classes_per_fam: dict[str, set[str]] = defaultdict(set)

    for fid, ib3, st, coh, disp in zip(fids, in_b3s, stmts, cohs, disps):
        classes_per_fam[fid].add(st)
        if not ib3:
            has_fc_ec4_col.append(None)
            disagree_fc_ec4_col.append(None)
        else:
            ec3_set = b3_full_ec4_to_ec3.get(fid)
            if ec3_set:
                has_fc_ec4_col.append(True)
                fams_with_fc_ec4.add(fid)
                rows_with_fc_ec4 += 1
                if disp:
                    rows_disp_with_fc_ec4 += 1
                dis = st not in ec3_set
                disagree_fc_ec4_col.append(dis)
                if dis:
                    disagree_by_coh[coh] += 1
            else:
                has_fc_ec4_col.append(False)
                disagree_fc_ec4_col.append(False)

    n_multiclass_fams = sum(1 for s in classes_per_fam.values() if len(s) >= 2)
    assert len(fams_with_fc_ec4) == 106, f"Expected 106 Step 3 fams w/ full-chain EC4, got {len(fams_with_fc_ec4)}"
    assert rows_with_fc_ec4 == 125, f"Expected 125 rows w/ full-chain EC4, got {rows_with_fc_ec4}"
    assert rows_disp_with_fc_ec4 == 76, f"Expected 76 default_display rows w/ full-chain EC4, got {rows_disp_with_fc_ec4}"
    assert sum(disagree_by_coh.values()) == 23, f"Expected 23 disagreeing rows, got {disagree_by_coh}"
    assert disagree_by_coh["control"] == 7 and disagree_by_coh["dark"] == 16
    assert n_multiclass_fams == 56, f"Expected 56 multi-class fallback fams, got {n_multiclass_fams}"

    fb_out_tbl = (
        fb_tbl
        .append_column("has_full_chain_ec4_in_same_search", pa.array(has_fc_ec4_col, type=pa.bool_()))
        .append_column("disagrees_with_full_chain_ec4_class", pa.array(disagree_fc_ec4_col, type=pa.bool_()))
    )
    dst_fb = DST_DIR / src_fb.name
    pq.write_table(fb_out_tbl, dst_fb, compression="zstd")
    dst_fb_sha = sha256_file(dst_fb)

    # 4. Pack all finished v96_c4_* scratch logs into /project/.../logs/logs_c4_domain_chop_60k.tar.gz
    LOGS_DST_DIR.mkdir(parents=True, exist_ok=True)
    log_files = sorted(
        p for p in LOGS_SRC.glob("v96_c4_*")
        if p.is_file() and "v96_c4_frz_" not in p.name
    )
    log_tar = LOGS_DST_DIR / "logs_c4_domain_chop_60k.tar.gz"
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

    # 5. Write FROZEN.json listing all 4 files + all 5 c_c4 required changes
    files_meta = {
        dst_eval.name: {
            "bytes": dst_eval.stat().st_size,
            "row_count": pq.read_metadata(dst_eval).num_rows,
            "sha256": EXP_EVAL_SHA,
        },
        dst_fb.name: {
            "bytes": dst_fb.stat().st_size,
            "row_count": pq.read_metadata(dst_fb).num_rows,
            "sha256": dst_fb_sha,
            "note": "Identical 1,250 rows to reviewed SHA 89ba9baf..., with 2 appended flag columns (has_full_chain_ec4_in_same_search, disagrees_with_full_chain_ec4_class) per c_c4 change 1.",
        },
        dst_dom.name: {
            "bytes": dst_dom.stat().st_size,
            "row_count": pq.read_metadata(dst_dom).num_rows,
            "sha256": EXP_DOM_SHA,
        },
        dst_aud.name: {
            "bytes": dst_aud.stat().st_size,
            "sha256": aud_sha,
            "note": "Original aggregate audit from job 16567173 (predates c_c4 change-1 flag columns appended to fallback parquet).",
        },
    }

    frozen_doc = {
        "step": "stage_c_step_c4_domain_chop_60k",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "c_c4_domain_chop_60k",
        "checkpoint_verdict": "GO-WITH-CHANGES",
        "storage_location": str(DST_DIR),
        "fallback_definition_exact": "3-digit EC class (CHEMISTRY_CLASS_FOLD) calls ONLY for >=2-domain structures with NO whole-protein 3-digit class call in the same 3D Foldseek search vs fsdb_sprot217k. 4-digit calls were not computed for the 50,412 new structures.",
        "full_chain_ec4_overlap_flags": {
            "step3_10k_fallback_fams_with_full_chain_ec4": len(fams_with_fc_ec4),
            "step3_10k_fallback_rows_with_full_chain_ec4": rows_with_fc_ec4,
            "step3_10k_fallback_default_display_rows_with_full_chain_ec4": rows_disp_with_fc_ec4,
            "step3_10k_rows_disagreeing_with_full_chain_ec4_class": disagree_by_coh,
            "new_50412_status": "NULL (4-digit calls not computed on the 50,412 new structures)",
        },
        "n_fallback_fams_with_multiple_distinct_domain_classes": n_multiclass_fams,
        "banlist_donor_check_status": "not applicable (Foldseek targets are Swiss-Prot accessions, not GSPA catalog family IDs)",
        "domain_share_difference_50k_vs_step3": {
            "explanation": "Length is only part of the lower >=2-domain share on the 50,412 new structures: median length is 88 aa vs 272 aa in Step 3; 56% sit below 0.70 fold confidence (pLDDT) vs 15% in Step 3; at equal length (250-400 aa) >=2-domain share is still lower (58% vs 76%); and 31% of structures under 150 aa receive 0 Merizo domains. Step 3 accuracy therefore does NOT carry over to the 50,412 new structures.",
        },
        "git_commits": {
            "initial_6shard": "43aa0680",
            "fixed_foldseek_tmp": "64091d93",
            "freeze_script": args.freeze_commit,
        },
        "compute_accounting": {
            "first_attempt_failed_devshm_noexec": {"jobs": "16567042_0..5 + 16567043", "elapsed_sec": 1325, "node_hr": 0.368},
            "fixed_run_completed": {"jobs": "16567172_0..5 + 16567173", "elapsed_sec": 1388, "node_hr": 0.386},
            "total_workq_seconds": 2713,
            "total_workq_node_hours": 0.754,
            "orix_gpu_hours": 0.0,
        },
        "counts_summary": {
            "domain_distribution_60k": aud_obj["domain_distribution_60k"],
            "new_50k_summary_by_cohort_tag": aud_obj["new_50k_summary_by_cohort_tag"],
            "fallback_60k_counts": aud_obj["fallback_60k_counts"],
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

    # 6. Verify every file in DST_DIR against FROZEN.json BEFORE deleting scratch copies!
    for fname, finfo in frozen_doc["files"].items():
        assert sha256_file(DST_DIR / fname) == finfo["sha256"], f"Post-write verify failed for {fname}"

    for p in (src_eval, src_fb, src_dom, src_aud):
        if p.exists():
            p.unlink()
    (SRC_DIR / "MOVED_TO.txt").write_text(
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
