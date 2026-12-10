#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C5 — Assemble & Verify GSPA v9.6 Release Under /project/k10018/gspa-v3/gspa-v9.6/release/.

Runs on Shaheen dtn (rw /project mount, ZERO scratch intermediates!):
  - Layer A (v9.5.1): 100% UNCHANGED; referenced read-only via archived gspa-v9.5.1.tar.sha256 (not duplicated).
  - Layer B-1 (v96_layerB_chemistry_class_ec3.parquet): frozen Step 4E-1 (1,201,033 rows) + display_tier,
    default_display (score >= 0.50; 194,705 <0.50 hidden), supplier_evidence_class (68,926 catalog_t1prok tagged
    PROFILE_LABEL_AGREEMENT_NOT_FOLD). Zero scores or calls altered.
  - Layer B-2 (v96_layerB_exact_ec4_fold_only.parquet): frozen Step 4E-1 (746,555 rows, NO probability column)
    + display_tier, default_display (190,394 reviewed <15% no-nb hidden as EXCLUDED_REVIEWED_LT15_NO_NB),
    supplier_evidence_class.
  - Layer B-3 (v96_layerB_systems_operon.parquet): frozen Step C3 (181,539 rows, 158,752 fams; 40,701 Core
    HAS_OWN_PROFILE_HIT fams >=0.70 shown by default; ALL NO_OWN_PROFILE_HIT, RAK-PR, & REDACTED_EVAL_SET hidden).
  - Layer B-4 (v96_layerB_riboswitch_207k.parquet): frozen Step C1 filtered to arm=='real' ONLY (283,105 rows;
    controls excluded; binding C1 INCONCLUSIVE verdict -> NO tier labels, display_label='element nearby, unverified',
    default_display=False on 100% of rows, NO go_id).
  - Layer B-5 (c4_domain_chop_60k): EXCLUDED from release per score_requests/c4_domain_chop_60k/result.md
    (0/122 new control fallback families scorable -> kept frozen as research side file outside release/).
  - Summary index (v96_layerB_summary_by_family.parquet): pure boolean presence & pillar count flags ONLY
    (ZERO blended scores or combined probabilities).
  - Audits: v96_release_verification.json (incl. AntiFam check & archived-tar sidecar check without unpacking),
    v96_compute_accounting.json (live sacct across all Stage A+B+C jobs), v96_scratch_cleanup_audit.json
    (explicitly skipping eval/ and eval_sealed/ without ever opening or listing eval_sealed/).

Run with --finalize-manifest AFTER checkpoint c8-v96-release passes to write MANIFEST.sha256.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import time
from collections import Counter
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
ARCHIVE_DIR = Path("/project/k10018/gspa-v3/scratch-archive-20261210")
REFS = PROJ_V96 / "refs"
REL_DIR = PROJ_V96 / "release"
LOGS_SRC = SCRATCH_V96 / "logs"
LOGS_DST_DIR = PROJ_V96 / "logs"

# Frozen source tables + verified FROZEN.json SHA-256s
SRC_B4E1_DIR = PROJ_V96 / "stage_b_predictions/b4e1_struct_ec_catalog"
SRC_B4E1_EC3 = SRC_B4E1_DIR / "b4e1_layerB_chemistry_class_ec3.parquet"
SRC_B4E1_EC4 = SRC_B4E1_DIR / "b4e1_layerB_exact_ec4_fold_only.parquet"
SRC_B4E1_FRZ = SRC_B4E1_DIR / "FROZEN.json"

SRC_C3_DIR = PROJ_V96 / "stage_c_predictions/c3_systems_catalog"
SRC_C3_SYS = SRC_C3_DIR / "c3_layerB_systems_operon.parquet"
SRC_C3_FRZ = SRC_C3_DIR / "FROZEN.json"

SRC_C1_DIR = PROJ_V96 / "stage_c_predictions/c1_riboswitch_tiers"
SRC_C1_RIBO = SRC_C1_DIR / "c1_riboswitch_tiers.parquet"
SRC_C1_FRZ = SRC_C1_DIR / "FROZEN.json"

SRC_C4_FRZ = PROJ_V96 / "stage_c_predictions/c4_domain_chop_60k/FROZEN.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_antifam_set() -> set[str]:
    af: set[str] = set()
    for p, fcol, cond_col, val in [
        (REFS / "v81_canon_amr_def_master.parquet", "fam_id", "has_antifam", 1),
        (REFS / "v81_p_novel_profile_hmm_master.parquet", "fam_id", "has_antifam", 1),
    ]:
        t = pq.read_table(p, columns=[fcol, cond_col])
        for fid, flag in zip(t[fcol].to_pylist(), t[cond_col].to_pylist()):
            if flag == val:
                af.add(fid)
    t_rk = pq.read_table(REFS / "v951_eq_rakpr_72k_hmm_master.parquet", columns=["entry_id", "db"])
    for fid, db in zip(t_rk["entry_id"].to_pylist(), t_rk["db"].to_pylist()):
        if db and str(db).lower() == "antifam":
            af.add(fid)
    return af


def collect_sacct_accounting() -> dict:
    """Query live Slurm sacct for all v96_* jobs since 2026-12-09 with exact 4-bucket classification."""
    cmd = [
        "sacct", "-S", "2026-12-09",
        "--format=JobID,JobName%32,Partition,State,ElapsedRaw,AllocCPUS,NNodes,ExitCode",
        "-P", "-n",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    jobs = []
    by_bucket = {
        "stage_a_implementer": {"workq_sec": 0, "dtn_sec": 0, "n_jobs": 0, "n_failed_or_cancelled": 0},
        "stage_b_implementer": {"workq_sec": 0, "dtn_sec": 0, "n_jobs": 0, "n_failed_or_cancelled": 0},
        "stage_c_implementer": {"workq_sec": 0, "dtn_sec": 0, "n_jobs": 0, "n_failed_or_cancelled": 0},
        "scorer_sealed_keys": {"workq_sec": 0, "dtn_sec": 0, "n_jobs": 0, "n_failed_or_cancelled": 0},
    }
    for ln in proc.stdout.splitlines():
        if not ln.strip():
            continue
        ps = ln.split("|")
        if len(ps) < 8:
            continue
        jid, jname, part, state, elap_s, cpus, nnodes, exitc = ps[:8]
        if "." in jid:
            continue
        if not jname.startswith("v96_"):
            continue
        try:
            elap = int(elap_s)
        except ValueError:
            elap = 0
        if jname.startswith("v96_sealed_"):
            bk = "scorer_sealed_keys"
        elif any(jname.startswith(p) for p in ("v96_c1_", "v96_c2_", "v96_c3", "v96_c4_", "v96_c5_")):
            bk = "stage_c_implementer"
        elif any(jname.startswith(p) for p in ("v96_b", "v96_4e", "v96_s16", "v96_sb_", "v96_clean")):
            bk = "stage_b_implementer"
        else:
            bk = "stage_a_implementer"
        jobs.append({
            "job_id": jid, "job_name": jname, "partition": part,
            "state": state, "elapsed_sec": elap, "exit_code": exitc, "bucket": bk,
        })
        by_bucket[bk]["n_jobs"] += 1
        if part == "dtn":
            by_bucket[bk]["dtn_sec"] += elap
        else:
            by_bucket[bk]["workq_sec"] += elap
        if not state.startswith("COMPLETED") and not state.startswith("RUNNING"):
            by_bucket[bk]["n_failed_or_cancelled"] += 1

    for bk, d in by_bucket.items():
        d["workq_node_hours"] = round(d["workq_sec"] / 3600.0, 4)
        d["dtn_hours"] = round(d["dtn_sec"] / 3600.0, 4)

    tot_workq_sec = sum(d["workq_sec"] for d in by_bucket.values())
    tot_dtn_sec = sum(d["dtn_sec"] for d in by_bucket.values())
    return {
        "collected_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "snapshot_inside_slurm_job_id": os.environ.get("SLURM_JOB_ID", ""),
        "source": "live sacct -S 2026-12-09 (all v96_* jobs, incl. failed/cancelled, scorer's 6 v96_sealed_* jobs, and the running finalize_all job at snapshot time)",
        "includes_scorer_six_sealed_key_jobs": True,
        "by_stage": by_bucket,
        "total_workq_seconds": tot_workq_sec,
        "total_workq_node_hours": round(tot_workq_sec / 3600.0, 4),
        "total_dtn_seconds": tot_dtn_sec,
        "total_dtn_hours": round(tot_dtn_sec / 3600.0, 4),
        "total_orix_gpu_hours": 0.0,
        "n_total_jobs": len(jobs),
        "scorer_sealed_jobs": [j for j in jobs if j["bucket"] == "scorer_sealed_keys"],
        "stage_c_jobs": [j for j in jobs if j["bucket"] == "stage_c_implementer"],
    }


def verify_archived_older_releases() -> dict:
    """Verify presence & sidecar .tar.sha256 of archived releases v6.1-v9.5.1 WITHOUT unpacking."""
    entries = {}
    for sp in sorted(ARCHIVE_DIR.glob("*.tar.sha256")):
        tar_name = sp.name[:-len(".sha256")]
        tar_p = ARCHIVE_DIR / tar_name
        idx_p = ARCHIVE_DIR / f"{tar_name}.index.tsv"
        line = sp.read_text().strip().split()
        sha_rec = line[0] if line else ""
        entries[tar_name] = {
            "tar_exists": tar_p.exists(),
            "tar_bytes": tar_p.stat().st_size if tar_p.exists() else 0,
            "sidecar_sha256": sha_rec,
            "index_exists": idx_p.exists(),
        }
    # Verify our 20 selectively extracted ref files match EXTRACTED_FROM_ARCHIVE_MANIFEST.tsv bit-for-bit!
    ref_man = REFS / "EXTRACTED_FROM_ARCHIVE_MANIFEST.tsv"
    ref_verified = 0
    with open(ref_man) as f:
        hdr = f.readline()
        for ln in f:
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 7:
                continue
            dst_p = Path(ps[2])
            exp_sha = ps[5]
            assert dst_p.exists() and sha256_file(dst_p) == exp_sha, f"Ref mismatch: {dst_p}"
            ref_verified += 1
    return {
        "archive_dir": str(ARCHIVE_DIR),
        "n_tar_archives_with_sidecar": len(entries),
        "all_tars_present": all(v["tar_exists"] for v in entries.values()),
        "selectively_extracted_refs_verified": ref_verified,
        "archives": entries,
    }


def audit_and_pack_scratch(running_job_id: str = "") -> dict:
    """Pack remaining finished Stage C loose logs & audit implementer scratch (NEVER touching eval/ or eval_sealed/!)."""
    LOGS_DST_DIR.mkdir(parents=True, exist_ok=True)
    # Pack ALL finished v96_* loose logs EXCEPT this currently running job's stdout/stderr!
    misc_logs = sorted(
        p for p in LOGS_SRC.glob("v96_*")
        if p.is_file() and (not running_job_id or f"_{running_job_id}." not in p.name)
    )
    packed_misc = []
    misc_tar = LOGS_DST_DIR / ("logs_v96_stage_c_finalize.tar.gz" if running_job_id else "logs_v96_stage_c_misc.tar.gz")
    if misc_logs:
        with tarfile.open(misc_tar, "w:gz") as tf:
            for lf in misc_logs:
                tf.add(lf, arcname=lf.name)
                packed_misc.append(lf.name)
        with tarfile.open(misc_tar, "r:gz") as tf:
            assert sorted(m.name for m in tf.getmembers() if m.isfile()) == sorted(packed_misc)
        for lf in misc_logs:
            lf.unlink()

    # Walk ONLY implementer-owned directories under SCRATCH_V96; EXPLICITLY SKIP 'eval' and 'eval_sealed'!
    SKIP_DIRS = {"eval", "eval_sealed"}
    by_top: dict[str, dict[str, int]] = {}
    tot_bytes = 0
    tot_files = 0
    for entry in sorted(os.scandir(SCRATCH_V96), key=lambda e: e.name):
        if entry.name in SKIP_DIRS:
            continue
        b_dir = 0
        f_dir = 0
        if entry.is_file(follow_symlinks=False):
            b_dir = entry.stat(follow_symlinks=False).st_size
            f_dir = 1
        elif entry.is_dir(follow_symlinks=False):
            for dp, _, fns in os.walk(entry.path):
                for fn in fns:
                    fp = os.path.join(dp, fn)
                    try:
                        b_dir += os.lstat(fp).st_size
                        f_dir += 1
                    except OSError:
                        pass
        by_top[entry.name] = {"bytes": b_dir, "files": f_dir}
        tot_bytes += b_dir
        tot_files += f_dir

    return {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "scratch_root": str(SCRATCH_V96),
        "skipped_scorer_owned_dirs_never_listed": sorted(SKIP_DIRS),
        "packed_misc_logs_archive": {
            "path": str(misc_tar) if packed_misc else "",
            "n_files": len(packed_misc),
            "sha256": sha256_file(misc_tar) if (packed_misc and misc_tar.exists()) else "",
        },
        "implementer_scratch_remaining": {
            "total_bytes": tot_bytes,
            "total_mib": round(tot_bytes / (1 << 20), 3),
            "total_files": tot_files,
            "by_top_dir": by_top,
        },
    }


def finalize_manifest() -> None:
    """Write MANIFEST.sha256 AFTER checkpoint c8-v96-release passes."""
    assert REL_DIR.exists()
    rel_files = sorted(
        p for p in REL_DIR.iterdir()
        if p.is_file() and p.name != "MANIFEST.sha256"
    )
    lines = []
    lines.append("# GSPA v9.6 Release Checksum Manifest (SHA-256)\n")
    lines.append(f"# Generated (UTC): {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n")
    lines.append("# Layer B Release Files under /project/k10018/gspa-v3/gspa-v9.6/release/\n")
    for p in rel_files:
        lines.append(f"{sha256_file(p)}  {p.name}\n")
    lines.append("# Layer A (Unchanged v9.5.1) & Archived Older Releases (Read-Only Tar Sidecars)\n")
    for sp in sorted(ARCHIVE_DIR.glob("*.tar.sha256")):
        rec = sp.read_text().strip()
        if rec:
            lines.append(f"# ARCHIVE_REF {rec}  ({sp.parent / sp.name[:-7]})\n")
    man_p = REL_DIR / "MANIFEST.sha256"
    man_p.write_text("".join(lines))
    print(json.dumps({
        "status": "MANIFEST_WRITTEN",
        "manifest_path": str(man_p),
        "manifest_sha256": sha256_file(man_p),
        "n_release_files": len(rel_files),
    }, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--finalize-manifest", action="store_true")
    ap.add_argument("--finalize-all", default="", help="Path to updated GSPA_v96_RELEASE_NOTES.md: verifies all 5 parquets unchanged, replaces RELEASE_NOTES.md, refreshes compute & scratch audits, and writes MANIFEST.sha256.")
    ap.add_argument("--put-notes", default="")
    args = ap.parse_args()

    if args.finalize_all:
        # Verify all 5 reviewed release parquets are 100% bit-for-bit unchanged!
        expected_parquets = {
            "v96_layerB_chemistry_class_ec3.parquet": "6110854b431c60f0d78d3973f422fd22dcbdd65fa34ab97d079d5b4015e20295",
            "v96_layerB_exact_ec4_fold_only.parquet": "dd9c1d0b8a73c26d0f54824b704f78270b82de42e438c0ad8e91c79edab67b69",
            "v96_layerB_systems_operon.parquet": "f366b03876075bd76d2246452b76b10ab8ff0f3e490af61bc8388122cee48529",
            "v96_layerB_riboswitch_207k.parquet": "288849525de714ae3f478419916813692c802f0b9327bbb793b0f558e06e4ebd",
            "v96_layerB_summary_by_family.parquet": "7bf4b10265e5bb2c6cd3fe86cf8ccbde6aa0b04b0e46e1e5534f0d6ff32ea92a",
        }
        for fn, exp_sha in expected_parquets.items():
            got = sha256_file(REL_DIR / fn)
            assert got == exp_sha, f"Release parquet changed unexpectedly: {fn}: {got} != {exp_sha}"

        # 1. Replace RELEASE_NOTES.md
        src = Path(args.finalize_all)
        assert src.exists()
        dst_notes = REL_DIR / "RELEASE_NOTES.md"
        shutil.copy2(src, dst_notes)
        notes_sha = sha256_file(dst_notes)
        assert notes_sha == sha256_file(src)

        # 2. Refresh v96_compute_accounting.json (fixed 4-bucket split incl. scorer's 6 jobs)
        compute_acc = collect_sacct_accounting()
        (REL_DIR / "v96_compute_accounting.json").write_text(json.dumps(compute_acc, indent=2) + "\n")

        # 3. Refresh v96_scratch_cleanup_audit.json (pack remaining finished c5 logs)
        running_jid = os.environ.get("SLURM_JOB_ID", "")
        scratch_aud = audit_and_pack_scratch(running_job_id=running_jid)
        (REL_DIR / "v96_scratch_cleanup_audit.json").write_text(json.dumps(scratch_aud, indent=2) + "\n")

        # 4. Write final MANIFEST.sha256 over all release files + archive sidecars
        finalize_manifest()

        # Print exact final summary for GSPA_v96_STAGE_C_REPORT.md
        print(json.dumps({
            "status": "FINALIZED_WITH_MANIFEST",
            "release_notes_bytes": dst_notes.stat().st_size,
            "release_notes_sha256": notes_sha,
            "manifest_sha256": sha256_file(REL_DIR / "MANIFEST.sha256"),
            "compute_summary": {
                "n_total_jobs": compute_acc["n_total_jobs"],
                "total_workq_node_hours": compute_acc["total_workq_node_hours"],
                "total_dtn_hours": compute_acc["total_dtn_hours"],
                "by_stage": compute_acc["by_stage"],
            },
            "scratch_summary": scratch_aud["implementer_scratch_remaining"],
            "packed_finalize_logs": scratch_aud["packed_misc_logs_archive"],
            "all_release_files_sha256": {
                p.name: {"bytes": p.stat().st_size, "sha256": sha256_file(p)}
                for p in sorted(REL_DIR.iterdir()) if p.is_file()
            },
        }, indent=2), flush=True)
        return

    if args.put_notes:
        src = Path(args.put_notes)
        assert src.exists()
        REL_DIR.mkdir(parents=True, exist_ok=True)
        dst = REL_DIR / "RELEASE_NOTES.md"
        shutil.copy2(src, dst)
        assert sha256_file(dst) == sha256_file(src)
        print(json.dumps({"status": "NOTES_WRITTEN", "path": str(dst), "bytes": dst.stat().st_size, "sha256": sha256_file(dst)}, indent=2), flush=True)
        return

    if args.finalize_manifest:
        finalize_manifest()
        return

    t0 = time.time()
    REL_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Verify all 4 frozen source tables bit-for-bit against their FROZEN.json!
    b4e1_frz = json.loads(SRC_B4E1_FRZ.read_text())
    c3_frz = json.loads(SRC_C3_FRZ.read_text())
    c1_frz = json.loads(SRC_C1_FRZ.read_text())
    c4_frz = json.loads(SRC_C4_FRZ.read_text())

    assert sha256_file(SRC_B4E1_EC3) == b4e1_frz["files"]["b4e1_layerB_chemistry_class_ec3.parquet"]["sha256"]
    assert sha256_file(SRC_B4E1_EC4) == b4e1_frz["files"]["b4e1_layerB_exact_ec4_fold_only.parquet"]["sha256"]
    assert sha256_file(SRC_C3_SYS) == c3_frz["files"]["c3_layerB_systems_operon.parquet"]["sha256"]
    assert sha256_file(SRC_C1_RIBO) == c1_frz["files"]["c1_riboswitch_tiers.parquet"]["sha256"]
    print("=== [1/6] All frozen source parquets verified bit-for-bit against FROZEN.json ===", flush=True)

    antifam_set = load_antifam_set()
    print(f"  Loaded AntiFam reference set: {len(antifam_set):,} families", flush=True)

    # 2. Build Layer B-1: v96_layerB_chemistry_class_ec3.parquet
    print("=== [2/6] Packaging Layer B-1 (v96_layerB_chemistry_class_ec3.parquet) ===", flush=True)
    t_ec3 = pq.read_table(SRC_B4E1_EC3)
    assert t_ec3.num_rows == 1201033
    ec3_fids = t_ec3["fam_id"].to_pylist()
    ec3_scores = t_ec3["score"].to_pylist()
    ec3_sups = t_ec3["supplier_type"].to_pylist()
    ec3_dtier = []
    ec3_ddisp = []
    ec3_scls = []
    ec3_tier_cnt = Counter()
    ec3_fams_all: set[str] = set()
    ec3_fams_disp: set[str] = set()
    for fid, sc, sup in zip(ec3_fids, ec3_scores, ec3_sups):
        ec3_fams_all.add(fid)
        if sc >= 0.80:
            dt, dd = "HIGH_CONFIDENCE", True
        elif sc >= 0.50:
            dt, dd = "MODERATE_CONFIDENCE", True
        else:
            dt, dd = "LOW_CONFIDENCE_HIDDEN_DEFAULT", False
        if dd:
            ec3_fams_disp.add(fid)
        scls = "PROFILE_LABEL_AGREEMENT_NOT_FOLD" if sup == "catalog_t1prok" else "REVIEWED_SWISSPROT_FOLD"
        ec3_dtier.append(dt)
        ec3_ddisp.append(dd)
        ec3_scls.append(scls)
        ec3_tier_cnt[(dt, scls)] += 1

    n_ec3_low = sum(1 for d in ec3_dtier if d == "LOW_CONFIDENCE_HIDDEN_DEFAULT")
    n_ec3_t1p = sum(1 for s in ec3_scls if s == "PROFILE_LABEL_AGREEMENT_NOT_FOLD")
    assert n_ec3_low == 194705, f"Expected 194,705 <0.50 EC3 rows, got {n_ec3_low}"
    assert n_ec3_t1p == 68926, f"Expected 68,926 catalog_t1prok EC3 rows, got {n_ec3_t1p}"

    out_b1 = REL_DIR / "v96_layerB_chemistry_class_ec3.parquet"
    t_ec3_out = (
        t_ec3
        .append_column("display_tier", pa.array(ec3_dtier, type=pa.string()))
        .append_column("default_display", pa.array(ec3_ddisp, type=pa.bool_()))
        .append_column("supplier_evidence_class", pa.array(ec3_scls, type=pa.string()))
    )
    pq.write_table(t_ec3_out, out_b1, compression="zstd")

    # 3. Build Layer B-2: v96_layerB_exact_ec4_fold_only.parquet (NO probability column!)
    print("=== [3/6] Packaging Layer B-2 (v96_layerB_exact_ec4_fold_only.parquet) ===", flush=True)
    t_ec4 = pq.read_table(SRC_B4E1_EC4)
    assert t_ec4.num_rows == 746555
    assert not any("score" in c.lower() or "prob" in c.lower() for c in t_ec4.column_names), "Probability column found in EC4!"
    ec4_fids = t_ec4["fam_id"].to_pylist()
    ec4_sigs = t_ec4["supplier_identity_group"].to_pylist()
    ec4_nbs = t_ec4["neighbourhood_supported"].to_pylist()
    ec4_sups = t_ec4["supplier_type"].to_pylist()
    ec4_dtier = []
    ec4_ddisp = []
    ec4_scls = []
    ec4_tier_cnt = Counter()
    ec4_fams_all: set[str] = set()
    ec4_fams_disp: set[str] = set()

    for fid, sig, nb, sup in zip(ec4_fids, ec4_sigs, ec4_nbs, ec4_sups):
        ec4_fams_all.add(fid)
        if sig == "sprot_ge30":
            dt, dd = "TIER1_REVIEWED_GE30", True
        elif sig == "sprot_15_30" and nb:
            dt, dd = "TIER2_REVIEWED_15_30_WITH_NB", True
        elif sig in ("t1prok_ge30", "t1prok_15_30"):
            dt, dd = "TIER2_CATALOG_GE15", True
        elif sig == "sprot_15_30" and not nb:
            dt, dd = "TIER3_REVIEWED_15_30_NO_NB", True
        elif sig == "sprot_lt15" and nb:
            dt, dd = "EXPLORATORY_REVIEWED_LT15_WITH_NB", False
        elif sig == "sprot_lt15" and not nb:
            dt, dd = "EXCLUDED_REVIEWED_LT15_NO_NB", False
        elif sig == "t1prok_lt15":
            dt, dd = "EXPLORATORY_CATALOG_LT15", False
        else:
            raise ValueError(f"Unexpected EC4 supplier_identity_group: {sig}")
        if dd:
            ec4_fams_disp.add(fid)
        scls = "PROFILE_LABEL_AGREEMENT_NOT_FOLD" if sup == "catalog_t1prok" else "REVIEWED_SWISSPROT_FOLD"
        ec4_dtier.append(dt)
        ec4_ddisp.append(dd)
        ec4_scls.append(scls)
        ec4_tier_cnt[dt] += 1

    assert ec4_tier_cnt["EXCLUDED_REVIEWED_LT15_NO_NB"] == 190394, f"Expected 190,394 excluded EC4 rows, got {ec4_tier_cnt['EXCLUDED_REVIEWED_LT15_NO_NB']}"

    out_b2 = REL_DIR / "v96_layerB_exact_ec4_fold_only.parquet"
    t_ec4_out = (
        t_ec4
        .append_column("display_tier", pa.array(ec4_dtier, type=pa.string()))
        .append_column("default_display", pa.array(ec4_ddisp, type=pa.bool_()))
        .append_column("supplier_evidence_class", pa.array(ec4_scls, type=pa.string()))
    )
    assert not any("score" in c.lower() or "prob" in c.lower() for c in t_ec4_out.column_names)
    pq.write_table(t_ec4_out, out_b2, compression="zstd")

    # 4. Package Layer B-3: v96_layerB_systems_operon.parquet (bit-for-bit identical to frozen C3!)
    print("=== [4/6] Packaging Layer B-3 (v96_layerB_systems_operon.parquet) ===", flush=True)
    out_b3 = REL_DIR / "v96_layerB_systems_operon.parquet"
    shutil.copy2(SRC_C3_SYS, out_b3)
    assert sha256_file(out_b3) == c3_frz["files"]["c3_layerB_systems_operon.parquet"]["sha256"]
    t_sys = pq.read_table(out_b3, columns=["fam_id", "default_display", "own_profile_hit_status", "graph_source", "display_tier"])
    sys_fids = t_sys["fam_id"].to_pylist()
    sys_dds = t_sys["default_display"].to_pylist()
    sys_osts = t_sys["own_profile_hit_status"].to_pylist()
    sys_gss = t_sys["graph_source"].to_pylist()
    sys_fams_all = set(sys_fids)
    sys_fams_disp = {f for f, dd in zip(sys_fids, sys_dds) if dd}
    assert len(sys_fams_disp) == 40701 and sum(sys_dds) == 48012
    assert all((not dd) for ost, dd in zip(sys_osts, sys_dds) if ost != "HAS_OWN_PROFILE_HIT")
    assert all((not dd) for gs, dd in zip(sys_gss, sys_dds) if gs != "v93_16p7m_operon")

    # 5. Package Layer B-4: v96_layerB_riboswitch_207k.parquet (arm=='real' ONLY, binding C1 INCONCLUSIVE -> all unverified & hidden!)
    print("=== [5/6] Packaging Layer B-4 (v96_layerB_riboswitch_207k.parquet — C1 binding rule: all unverified/hidden) ===", flush=True)
    t_ribo_all = pq.read_table(SRC_C1_RIBO)
    mask_real = pa.array([a == "real" for a in t_ribo_all["arm"].to_pylist()], type=pa.bool_())
    t_ribo_real = t_ribo_all.filter(mask_real)
    assert t_ribo_real.num_rows == 283105, f"Expected 283,105 real riboswitch rows, got {t_ribo_real.num_rows}"
    # Drop C1 evaluation-only tier columns (NO unvalidated tier labels shipped!)
    keep_cols = [c for c in t_ribo_real.column_names if c not in ("tier", "display_label", "first_gene_criterion_met", "median_rank_le_cutoff")]
    t_ribo_out = (
        t_ribo_real.select(keep_cols)
        .append_column("display_label", pa.array(["element nearby, unverified"] * t_ribo_real.num_rows, type=pa.string()))
        .append_column("default_display", pa.array([False] * t_ribo_real.num_rows, type=pa.bool_()))
        .append_column("c1_validation_status", pa.array(["INCONCLUSIVE_UNVALIDATED_FRESH_KEY_N_LT_20"] * t_ribo_real.num_rows, type=pa.string()))
    )
    assert "go_id" not in t_ribo_out.column_names and "tier" not in t_ribo_out.column_names
    ribo_fams_all = set(t_ribo_out["fam_id"].to_pylist())
    out_b4 = REL_DIR / "v96_layerB_riboswitch_207k.parquet"
    pq.write_table(t_ribo_out, out_b4, compression="zstd")

    # 6. Build pure-boolean v96_layerB_summary_by_family.parquet (ZERO blended scores!)
    print("=== [6/6] Building pure-boolean v96_layerB_summary_by_family.parquet & running release audits ===", flush=True)
    all_b_fams = sorted(ec3_fams_all | ec4_fams_all | sys_fams_all | ribo_fams_all)
    sum_b1 = [f in ec3_fams_all for f in all_b_fams]
    sum_b1d = [f in ec3_fams_disp for f in all_b_fams]
    sum_b2 = [f in ec4_fams_all for f in all_b_fams]
    sum_b2d = [f in ec4_fams_disp for f in all_b_fams]
    sum_b3 = [f in sys_fams_all for f in all_b_fams]
    sum_b3d = [f in sys_fams_disp for f in all_b_fams]
    sum_b4 = [f in ribo_fams_all for f in all_b_fams]
    n_pres = [int(a) + int(b) + int(c) + int(d) for a, b, c, d in zip(sum_b1, sum_b2, sum_b3, sum_b4)]
    n_disp = [int(a) + int(b) + int(c) for a, b, c in zip(sum_b1d, sum_b2d, sum_b3d)]

    t_sum = pa.table({
        "fam_id": pa.array(all_b_fams, type=pa.string()),
        "has_layerB_ec3_class": pa.array(sum_b1, type=pa.bool_()),
        "has_layerB_ec3_default_display": pa.array(sum_b1d, type=pa.bool_()),
        "has_layerB_ec4_exact": pa.array(sum_b2, type=pa.bool_()),
        "has_layerB_ec4_default_display": pa.array(sum_b2d, type=pa.bool_()),
        "has_layerB_systems": pa.array(sum_b3, type=pa.bool_()),
        "has_layerB_systems_default_display": pa.array(sum_b3d, type=pa.bool_()),
        "has_layerB_riboswitch_unverified": pa.array(sum_b4, type=pa.bool_()),
        "n_layerB_pillars_present": pa.array(n_pres, type=pa.int32()),
        "n_layerB_pillars_default_display": pa.array(n_disp, type=pa.int32()),
    })
    out_sum = REL_DIR / "v96_layerB_summary_by_family.parquet"
    pq.write_table(t_sum, out_sum, compression="zstd")

    # AntiFam check across all 4 shipped tables
    af_counts = {
        "layerB_ec3": len(ec3_fams_all & antifam_set),
        "layerB_ec4": len(ec4_fams_all & antifam_set),
        "layerB_systems": len(sys_fams_all & antifam_set),
        "layerB_riboswitch": len(ribo_fams_all & antifam_set),
    }
    assert af_counts["layerB_systems"] == 0 and af_counts["layerB_riboswitch"] == 0

    # Collect archived-release verification, live sacct compute accounting, and scratch cleanup audit
    arch_ver = verify_archived_older_releases()
    compute_acc = collect_sacct_accounting()
    scratch_aud = audit_and_pack_scratch()

    (REL_DIR / "v96_compute_accounting.json").write_text(json.dumps(compute_acc, indent=2) + "\n")
    (REL_DIR / "v96_scratch_cleanup_audit.json").write_text(json.dumps(scratch_aud, indent=2) + "\n")

    ver_doc = {
        "release": "GSPA v9.6",
        "assembled_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "layer_a_status": "v9.5.1 UNCHANGED (read-only archive reference; 0 GO probabilities altered)",
        "excluded_pillars": [
            "c4_domain_chop_60k (kept frozen outside release as research side file; 0/122 new control fallback fams scorable -> NOT approved for release)",
            "pilot3_taxon_flags / b4b_taxon_audit_v2 (no truth key; EQ MAG diderm markers 72-88% across all contamination bins)",
            "bidirectional structural veto score lowering (792/834 hidden terms unscorable)",
            "riboswitch GO terms in main table (no gain over v9.5.1)",
            "1-domain & 4-digit domain chopping (net negative)",
            "protein complexes Step 4D (9,957 pairs, deferred)",
            "live website / planetary-web/ (untouched)",
        ],
        "layer_b_counts": {
            "v96_layerB_chemistry_class_ec3.parquet": {
                "rows": t_ec3_out.num_rows,
                "unique_fams": len(ec3_fams_all),
                "default_display_true_rows": sum(ec3_ddisp),
                "default_display_true_fams": len(ec3_fams_disp),
                "low_conf_hidden_rows": n_ec3_low,
                "catalog_t1prok_rows": n_ec3_t1p,
                "by_tier_and_supplier_class": {f"{k[0]}|{k[1]}": v for k, v in sorted(ec3_tier_cnt.items())},
            },
            "v96_layerB_exact_ec4_fold_only.parquet": {
                "rows": t_ec4_out.num_rows,
                "unique_fams": len(ec4_fams_all),
                "default_display_true_rows": sum(ec4_ddisp),
                "default_display_true_fams": len(ec4_fams_disp),
                "has_probability_column": False,
                "by_display_tier": dict(sorted(ec4_tier_cnt.items())),
            },
            "v96_layerB_systems_operon.parquet": {
                "rows": t_sys.num_rows,
                "unique_fams": len(sys_fams_all),
                "default_display_true_rows": sum(sys_dds),
                "default_display_true_fams": len(sys_fams_disp),
                "bit_for_bit_identical_to_frozen_c3": True,
            },
            "v96_layerB_riboswitch_207k.parquet": {
                "rows": t_ribo_out.num_rows,
                "unique_fams": len(ribo_fams_all),
                "default_display_true_rows": 0,
                "all_rows_element_nearby_unverified": True,
                "c1_binding_verdict": "Tier 1 INCONCLUSIVE (0/0), Tier 2 INCONCLUSIVE (0/2); all real rows hidden & unverified",
            },
            "v96_layerB_summary_by_family.parquet": {
                "unique_fams_any_layerB": len(all_b_fams),
                "unique_fams_any_default_display": sum(1 for x in n_disp if x > 0),
                "pillars_present_dist": dict(sorted(Counter(n_pres).items())),
                "pillars_default_display_dist": dict(sorted(Counter(n_disp).items())),
                "contains_blended_scores": False,
            },
        },
        "antifam_overlap_counts": af_counts,
        "frozen_source_sha256_verified": {
            "b4e1_ec3": b4e1_frz["files"]["b4e1_layerB_chemistry_class_ec3.parquet"]["sha256"],
            "b4e1_ec4": b4e1_frz["files"]["b4e1_layerB_exact_ec4_fold_only.parquet"]["sha256"],
            "c3_systems": c3_frz["files"]["c3_layerB_systems_operon.parquet"]["sha256"],
            "c1_riboswitch": c1_frz["files"]["c1_riboswitch_tiers.parquet"]["sha256"],
            "c4_research_side_file_excluded": c4_frz["files"]["c4_layerB_domain_chop_ec3_fallback.parquet"]["sha256"],
        },
        "archived_releases_verification": arch_ver,
        "outputs": {
            p.name: {
                "path": str(p),
                "bytes": p.stat().st_size,
                "row_count": pq.read_metadata(p).num_rows if p.suffix == ".parquet" else None,
                "sha256": sha256_file(p),
            }
            for p in (out_b1, out_b2, out_b3, out_b4, out_sum)
        },
    }
    (REL_DIR / "v96_release_verification.json").write_text(json.dumps(ver_doc, indent=2) + "\n")
    print(json.dumps({
        "status": "RELEASE_CANDIDATE_BUILT",
        "wall_seconds": ver_doc["wall_seconds"],
        "layer_b_counts": ver_doc["layer_b_counts"],
        "antifam_overlap_counts": af_counts,
        "compute_totals": {
            "workq_node_hr": compute_acc["total_workq_node_hours"],
            "dtn_hr": compute_acc["total_dtn_hours"],
            "by_stage": compute_acc["by_stage"],
        },
        "scratch_remaining_mib": scratch_aud["implementer_scratch_remaining"]["total_mib"],
        "scratch_remaining_files": scratch_aud["implementer_scratch_remaining"]["total_files"],
        "outputs": ver_doc["outputs"],
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
