#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4E-2 — Clean-Up Intermediates, Freeze, & Archive to /project (Robert's 2026-12-09 20:30 rule).

Strictly obeys LOOP_PROTOCOL.md 'Scratch clean-up rule':
  1. Records TRUE BEFORE-cleanup scratch size & file count of implementer dirs (NEVER touches eval_sealed/ or eval/).
  2. Verifies b4e2_layerB_riboswitch_207k.parquet SHA-256 & row count bit-for-bit identical to reviewed file.
  3. BEFORE writing FROZEN.json:
       - Removes work/stage_b_b4e2_riboswitch_207k/shards_hits/ (128 per-shard files) & any leftover temp dirs.
       - Packs all loose v96_4e2_* and v96_s16_insp_* logs into /project/.../logs/logs_b4e2_riboswitch_207k.tar.gz
         + manifest, verifies SHA-256 on /project/, then removes the loose 4e2 logs from scratch.
  4. Copies all frozen 4E-2 deliverables bit-for-bit to /project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4e2_riboswitch_207k/,
     writes FROZEN.json (incorporating --frozen-meta-json), verifies EVERY file's SHA-256 on /project/ against FROZEN.json,
     leaves one-line MOVED_TO.txt at /scratch/.../stage_b_predictions/b4e2_riboswitch_207k/MOVED_TO.txt,
     and removes work/stage_b_b4e2_riboswitch_207k/.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import tarfile
import time
from pathlib import Path

import pyarrow.parquet as pq

SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
WORK_DIR = SCRATCH_V96 / "work/stage_b_b4e2_riboswitch_207k"
SCRATCH_FROZEN_DIR = SCRATCH_V96 / "stage_b_predictions/b4e2_riboswitch_207k"
PROJ_FROZEN_DIR = PROJ_V96 / "stage_b_predictions/b4e2_riboswitch_207k"

MEASURED_DIRS = ("work", "stage_a_predictions", "stage_b_predictions", "tools", "logs", "scripts")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def dir_stats(root: Path) -> dict[str, dict[str, int]]:
    out = {}
    tot_b = 0
    tot_f = 0
    for dname in MEASURED_DIRS:
        dp = root / dname
        b = 0
        nf = 0
        if dp.exists():
            for p in dp.rglob("*"):
                if p.is_file() and not p.is_symlink():
                    try:
                        b += p.stat().st_size
                        nf += 1
                    except FileNotFoundError:
                        pass
        out[dname] = {"bytes": b, "files": nf}
        tot_b += b
        tot_f += nf
    out["TOTAL_IMPLEMENTER_DIRS"] = {"bytes": tot_b, "files": tot_f}
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--expected-sha256", required=True)
    ap.add_argument("--expected-rows", type=int, required=True)
    ap.add_argument("--frozen-meta-json", required=True)
    args = ap.parse_args()
    t0 = time.time()
    self_job_id = os.environ.get("SLURM_JOB_ID", "")

    PROJ_V96.mkdir(parents=True, exist_ok=True)
    PROJ_FROZEN_DIR.mkdir(parents=True, exist_ok=True)
    SCRATCH_FROZEN_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Record TRUE baseline BEFORE ANY cleanup (saved once for final report table!)
    baseline_p = PROJ_V96 / "scratch_baseline_before_4e2_cleanup.json"
    before_stats = dir_stats(SCRATCH_V96)
    if not baseline_p.exists():
        baseline_p.write_text(json.dumps({
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "before_scratch_implementer": before_stats,
        }, indent=2) + "\n")
    print("=== [1/5] Recorded BEFORE-4E2-cleanup scratch stats ===", flush=True)
    print(json.dumps(before_stats, indent=2), flush=True)

    # 2. Verify main combined Layer B parquet bit-for-bit against reviewed SHA-256 & row count
    main_pq = WORK_DIR / "b4e2_layerB_riboswitch_207k.parquet"
    assert main_pq.exists(), f"Missing {main_pq}"
    got_sha = sha256_file(main_pq)
    got_rows = pq.read_metadata(main_pq).num_rows
    assert got_sha == args.expected_sha256, f"SHA mismatch: {got_sha} != {args.expected_sha256}"
    assert got_rows == args.expected_rows, f"Row count mismatch: {got_rows} != {args.expected_rows}"
    print(f"=== [2/5] Verified {main_pq.name}: {got_rows:,} rows, sha256={got_sha} ===", flush=True)

    # 3. Clean up Step 4E-2 intermediates BEFORE writing FROZEN.json (Rule 1!)
    removed_intermediates: list[dict] = []
    for subname in ("shards_hits", "shards_genes"):
        sp = WORK_DIR / subname
        if sp.exists():
            files = [p for p in sp.rglob("*") if p.is_file() and not p.is_symlink()]
            b = sum(p.stat().st_size for p in files)
            nf = len(files)
            shutil.rmtree(sp)
            removed_intermediates.append({"path": str(sp), "files_removed": nf, "bytes_removed": b})
            print(f"  REMOVED intermediate {sp} ({nf} files, {b/(1<<20):.2f} MB)", flush=True)

    # Pack loose v96_4e2_* and v96_s16_insp_* logs -> /project/.../logs/logs_b4e2_riboswitch_207k.tar.gz
    logs_dir = SCRATCH_V96 / "logs"
    proj_logs = PROJ_V96 / "logs"
    proj_logs.mkdir(parents=True, exist_ok=True)
    log_files = sorted(
        p for p in logs_dir.iterdir()
        if p.is_file()
        and (p.name.startswith("v96_4e2_") or p.name.startswith("v96_s16_insp_"))
        and (not self_job_id or self_job_id not in p.name)
        and p.suffix in (".out", ".err")
    )
    packed_logs_info: dict | None = None
    if log_files:
        tar_name = "logs_b4e2_riboswitch_207k.tar.gz"
        man_name = "logs_b4e2_riboswitch_207k_manifest.tsv"
        tmp_tar = WORK_DIR / tar_name
        tmp_man = WORK_DIR / man_name
        raw_b = 0
        lines = ["filename\tbytes\tsha256\n"]
        for lf in log_files:
            sz = lf.stat().st_size
            raw_b += sz
            lines.append(f"{lf.name}\t{sz}\t{sha256_file(lf)}\n")
        tmp_man.write_text("".join(lines))
        with tarfile.open(tmp_tar, "w:gz") as tf:
            for lf in log_files:
                tf.add(lf, arcname=lf.name)
            tf.add(tmp_man, arcname=man_name)
        sh_tar = sha256_file(tmp_tar)
        sh_man = sha256_file(tmp_man)
        shutil.copy2(tmp_tar, proj_logs / tar_name)
        shutil.copy2(tmp_man, proj_logs / man_name)
        assert sha256_file(proj_logs / tar_name) == sh_tar
        assert sha256_file(proj_logs / man_name) == sh_man
        tar_sz = (proj_logs / tar_name).stat().st_size
        tmp_tar.unlink()
        tmp_man.unlink()
        for lf in log_files:
            lf.unlink()
        packed_logs_info = {
            "n_log_files_packed": len(log_files),
            "raw_bytes": raw_b,
            "tar_path": str(proj_logs / tar_name),
            "manifest_path": str(proj_logs / man_name),
            "tar_bytes": tar_sz,
            "tar_sha256": sh_tar,
            "verified_sha256": True,
        }
        print(f"  PACKED & MOVED {len(log_files)} 4E-2 logs ({raw_b/(1<<20):.2f} MB -> {tar_sz/(1<<20):.2f} MB) -> {proj_logs / tar_name}", flush=True)

    # 4. Copy frozen 4E-2 deliverables bit-for-bit to /project/.../stage_b_predictions/b4e2_riboswitch_207k/
    print("=== [4/5] Copying frozen 4E-2 deliverables to /project & verifying SHA-256 ===", flush=True)
    deliverables = [
        "b4e2_layerB_riboswitch_207k.parquet",
        "b4e2_genome_manifest.parquet",
        "b4e2_riboswitch_207k_audit.json",
        "b4e2_prep_audit.json",
    ]
    frozen_files_meta: dict[str, dict] = {}
    for fname in deliverables:
        src = WORK_DIR / fname
        assert src.exists(), f"Missing deliverable {src}"
        dst = PROJ_FROZEN_DIR / fname
        sh_src = sha256_file(src)
        shutil.copy2(src, dst)
        sh_dst = sha256_file(dst)
        assert sh_src == sh_dst, f"SHA mismatch copying {src} -> {dst}"
        info: dict = {"bytes": dst.stat().st_size, "sha256": sh_dst}
        if fname.endswith(".parquet"):
            info["row_count"] = pq.read_metadata(dst).num_rows
        frozen_files_meta[fname] = info
        print(f"  VERIFIED {fname}: {info['bytes']:,} B, sha256={sh_dst}", flush=True)

    # Build & write FROZEN.json on /project/
    meta_extra = json.loads(Path(args.frozen_meta_json).read_text())
    audit_obj = json.loads((PROJ_FROZEN_DIR / "b4e2_riboswitch_207k_audit.json").read_text())
    frozen_doc = {
        "step": "stage_b_step4e2_layerB_riboswitch_207k",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "storage_location": str(PROJ_FROZEN_DIR),
        "scratch_moved_to_marker": str(SCRATCH_FROZEN_DIR / "MOVED_TO.txt"),
        "typed_layer_b_only_no_go_id": True,
        "score_formula_note": "Frozen Stage A Pilot 1 hand-set formula; NOT a calibrated probability.",
        "files": frozen_files_meta,
        "pre_freeze_cleanup": {
            "removed_intermediates": removed_intermediates,
            "packed_logs": packed_logs_info,
        },
        "shard16_summary": {
            "scheduling_note": audit_obj.get("shard16_scheduling_note"),
            "giant_genomes_fanned_192c": audit_obj.get("giant_genomes_fanned_192c", []),
            "n_genomes_excluded_all_5_arms_for_timeout": audit_obj.get("n_genomes_excluded_all_5_arms_for_timeout", 0),
            "skipped_genomes_list": audit_obj.get("skipped_genomes_list", []),
            "skipped_by_source": audit_obj.get("skipped_by_source", {}),
            "code_equivalence_check": audit_obj.get("shard16_code_equivalence_check", {}),
        },
        **meta_extra,
    }
    frozen_p = PROJ_FROZEN_DIR / "FROZEN.json"
    frozen_p.write_text(json.dumps(frozen_doc, indent=2) + "\n")
    frozen_sha = sha256_file(frozen_p)

    # Re-verify every file listed in FROZEN.json on /project/ BEFORE removing scratch work dir!
    for fname, info in frozen_doc["files"].items():
        assert sha256_file(PROJ_FROZEN_DIR / fname) == info["sha256"], f"Post-write verification failed on {fname}"

    # 5. Write one-line MOVED_TO.txt at scratch path & remove work/stage_b_b4e2_riboswitch_207k/
    (SCRATCH_FROZEN_DIR / "MOVED_TO.txt").write_text(f"{PROJ_FROZEN_DIR}\n")
    work_rem_files = [p for p in WORK_DIR.rglob("*") if p.is_file() and not p.is_symlink()]
    work_rem_bytes = sum(p.stat().st_size for p in work_rem_files)
    shutil.rmtree(WORK_DIR)
    removed_intermediates.append({
        "path": str(WORK_DIR),
        "files_removed": len(work_rem_files),
        "bytes_removed": work_rem_bytes,
    })

    after_stats = dir_stats(SCRATCH_V96)
    summary = {
        "step": "stage_b_b4e2_freeze_and_cleanup",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "frozen_json_path": str(frozen_p),
        "frozen_json_sha256": frozen_sha,
        "moved_to_marker": str(SCRATCH_FROZEN_DIR / "MOVED_TO.txt"),
        "before_scratch_implementer": before_stats,
        "after_scratch_implementer": after_stats,
        "removed_intermediates": removed_intermediates,
        "packed_logs": packed_logs_info,
    }
    (PROJ_FROZEN_DIR / "b4e2_freeze_cleanup_audit.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("=== [5/5] STEP 4E-2 FROZEN, CLEANED & ARCHIVED TO /project ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
