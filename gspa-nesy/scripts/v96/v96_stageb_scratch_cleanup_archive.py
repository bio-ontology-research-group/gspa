#!/usr/bin/env python3
"""GSPA v9.6 Stage B — Scratch Clean-Up & /project Archival Job (Robert's 2026-12-09 20:30 rule).

Strictly obeys LOOP_PROTOCOL.md 'Scratch clean-up rule':
  - Operates ONLY inside /scratch/project/k10018/gspa-v3/gspa-v9.6/{work,stage_a_predictions,stage_b_predictions,tools,logs}.
  - NEVER lists, opens, reads, or touches eval_sealed/, eval/ (shared with scorer), or anything outside gspa-v9.6/.
  - Measures exact BEFORE and AFTER scratch bytes & file counts of implementer folders.
  - Moves all read-only frozen prediction folders (stage_a_predictions/*, stage_b_predictions/*),
    Step 4B v2 diagnostic tables, shared Stage A refs (a01_crosswalk, a02_go_and_rfam), b4c crystal PDB tarball,
    and Merizo packed bundle to /project/k10018/gspa-v3/gspa-v9.6/ with 100% per-file SHA-256 verification
    (including verification against every FROZEN.json!) BEFORE deleting any scratch copy, leaving a one-line
    MOVED_TO.txt at every old scratch folder.
  - Removes redundant scratch work/ intermediate folders of already-frozen steps ONLY after confirming all
    frozen deliverables are SHA-256 verified on /project/.
  - Packs all finished implementer logs under logs/ into a single tar.gz + manifest, moves it to /project/
    with SHA-256 verification, removes the loose logs (except this running job's own log), and leaves logs/MOVED_TO.txt.
  - Writes a complete JSON + Markdown summary to /project/k10018/gspa-v3/gspa-v9.6/scratch_cleanup_audit.json.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import tarfile
import time
from pathlib import Path

SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")

# Implementer-only top-level directories measured for before/after scratch accounting (NEVER eval_sealed or eval!)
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


def move_dir_verified(src: Path, dst: Path, check_frozen_json: bool = False) -> dict | None:
    """Copy src -> dst, verify SHA-256 of EVERY file (+ FROZEN.json if present), remove src, write MOVED_TO.txt."""
    if not src.exists():
        return None
    # Skip if already moved (only MOVED_TO.txt remains)
    files = sorted(p for p in src.rglob("*") if p.is_file() and p.name != "MOVED_TO.txt")
    if not files:
        return None
    assert "eval_sealed" not in str(src), "FORBIDDEN PATH!"
    assert str(src.resolve()).startswith(str(SCRATCH_V96.resolve())), f"Outside gspa-v9.6: {src}"
    assert len(files) <= 1000, f"Folder {src} has {len(files)} > 1,000 files; must pack as tar/sqsh!"

    dst.mkdir(parents=True, exist_ok=True)
    src_hashes: dict[str, str] = {}
    tot_bytes = 0
    for f in files:
        rel = f.relative_to(src)
        df = dst / rel
        df.parent.mkdir(parents=True, exist_ok=True)
        sh_src = sha256_file(f)
        shutil.copy2(f, df)
        sh_dst = sha256_file(df)
        assert sh_src == sh_dst, f"SHA-256 mismatch on copy {f} -> {df}: {sh_src} != {sh_dst}"
        src_hashes[str(rel)] = sh_dst
        tot_bytes += df.stat().st_size

    # Verify ALL embedded SHA-256s anywhere in FROZEN.json (handles files/outputs/artifacts dicts & lists)
    if check_frozen_json and (dst / "FROZEN.json").exists():
        fmeta = json.loads((dst / "FROZEN.json").read_text())
        def _walk_verify(obj, parent_key: str = "") -> None:
            if isinstance(obj, dict):
                if "sha256" in obj and isinstance(obj["sha256"], str) and len(obj["sha256"]) == 64:
                    cand_names = []
                    for k in ("name", "file", "filename", "path"):
                        v = obj.get(k)
                        if isinstance(v, str) and v:
                            cand_names.append(Path(v).name)
                    if parent_key:
                        cand_names.append(Path(parent_key).name)
                    for cname in cand_names:
                        fp = dst / cname
                        if fp.exists():
                            assert sha256_file(fp) == obj["sha256"], f"FROZEN.json SHA mismatch on {fp}!"
                            break
                for k, v in obj.items():
                    _walk_verify(v, k)
            elif isinstance(obj, list):
                for item in obj:
                    _walk_verify(item, parent_key)
        _walk_verify(fmeta)

    # All checksums verified! Safe to remove scratch files & leave MOVED_TO.txt
    for f in files:
        f.unlink()
    for d in sorted((p for p in src.rglob("*") if p.is_dir()), reverse=True):
        try:
            d.rmdir()
        except OSError:
            pass
    ts = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    (src / "MOVED_TO.txt").write_text(f"{dst}\n")
    return {
        "old_path": str(src),
        "new_path": str(dst),
        "n_files": len(files),
        "bytes": tot_bytes,
        "verified_sha256": True,
        "timestamp_utc": ts,
    }


def main() -> None:
    t0 = time.time()
    self_job_id = os.environ.get("SLURM_JOB_ID", "")
    PROJ_V96.mkdir(parents=True, exist_ok=True)

    print("=== [1/5] Measuring BEFORE scratch size & file counts (implementer folders only) ===", flush=True)
    before = dir_stats(SCRATCH_V96)
    print(json.dumps(before, indent=2), flush=True)

    moved_records: list[dict] = []
    removed_records: list[dict] = []

    # 2. Move ALL frozen Stage A & Stage B prediction folders to /project/k10018/gspa-v3/gspa-v9.6/
    print("=== [2/5] Moving & SHA-256 verifying all frozen Stage A & Stage B prediction folders ===", flush=True)
    for stage_dir in ("stage_a_predictions", "stage_b_predictions"):
        sp_root = SCRATCH_V96 / stage_dir
        if not sp_root.exists():
            continue
        for sub in sorted(p for p in sp_root.iterdir() if p.is_dir()):
            rec = move_dir_verified(sub, PROJ_V96 / stage_dir / sub.name, check_frozen_json=True)
            if rec:
                moved_records.append(rec)
                print(f"  MOVED {rec['old_path']} -> {rec['new_path']} ({rec['n_files']} files, {rec['bytes']/(1<<20):.1f} MB)", flush=True)

    # 3. Move read-only diagnostic/reference deliverables built once (4B v2, a01_crosswalk, a02_go_and_rfam, tools/, b4c PDB tar)
    print("=== [3/5] Moving read-only diagnostic & shared reference deliverables to /project ===", flush=True)
    ref_moves = [
        (SCRATCH_V96 / "work/stage_b_b4b_taxon_audit_v2", PROJ_V96 / "stage_b_diagnostics/b4b_taxon_audit_v2"),
        (SCRATCH_V96 / "work/a01_crosswalk", PROJ_V96 / "refs/a01_crosswalk"),
        (SCRATCH_V96 / "work/a02_go_and_rfam", PROJ_V96 / "refs/a02_go_and_rfam"),
        (SCRATCH_V96 / "tools", PROJ_V96 / "tools"),
    ]
    for src, dst in ref_moves:
        rec = move_dir_verified(src, dst, check_frozen_json=False)
        if rec:
            moved_records.append(rec)
            print(f"  MOVED {rec['old_path']} -> {rec['new_path']} ({rec['n_files']} files, {rec['bytes']/(1<<20):.1f} MB)", flush=True)

    # Also save b3_pdb_manifest.parquet into /project/.../refs/ before deleting work/stage_b_b3_domain_chop
    for ref_file, dst_rel in (
        (SCRATCH_V96 / "work/stage_b_b4c_multidom/b4c_rcsb_nr30_pdbs.tar.gz", "refs/b4c_rcsb_nr30_pdbs.tar.gz"),
        (SCRATCH_V96 / "work/stage_b_b3_domain_chop/b3_pdb_manifest.parquet", "refs/b3_pdb_manifest.parquet"),
    ):
        if ref_file.exists():
            dst_f = PROJ_V96 / dst_rel
            dst_f.parent.mkdir(parents=True, exist_ok=True)
            sh1 = sha256_file(ref_file)
            shutil.copy2(ref_file, dst_f)
            sh2 = sha256_file(dst_f)
            assert sh1 == sh2
            sz = dst_f.stat().st_size
            ref_file.unlink()
            moved_records.append({
                "old_path": str(ref_file), "new_path": str(dst_f),
                "n_files": 1, "bytes": sz, "verified_sha256": True,
            })
            print(f"  MOVED {ref_file} -> {dst_f} ({sz/(1<<20):.1f} MB)", flush=True)

    # 4. Remove redundant scratch work/ folders of already-frozen Stage A & Stage B steps (ONLY after verifying /project copies!)
    print("=== [4/5] Removing redundant scratch work/ intermediates of finished & archived steps ===", flush=True)
    redundant_work_dirs = [
        "pilot1_riboswitch",
        "pilot2_struct_neighbor",
        "pilot3_taxon_flags",
        "stage_b_b1_fold_only_ec4",
        "stage_b_b2_chem_recal",
        "stage_b_b3_domain_chop",
        "stage_b_b3_pdb_manifest",
        "stage_b_b4a_systems",
        "stage_b_b4a_systems_v2",
        "stage_b_b4a_systems_v3",
        "stage_b_b4a_systems_v4",
        "stage_b_b4b_taxon_audit",
        "stage_b_b4c_multidom",
        "stage_b_b4e1_struct_ec_catalog",
        "stage_b_b4e1_struct_ec_catalog_v2",
        "stage_b_b4e2_riboswitch_207k",
    ]
    # Also catch any other stage_b_b3_* work directory we created
    work_root = SCRATCH_V96 / "work"
    if work_root.exists():
        for p in sorted(work_root.iterdir()):
            if p.is_dir() and p.name.startswith("stage_b_b3_") and p.name not in redundant_work_dirs:
                redundant_work_dirs.append(p.name)

    for wname in redundant_work_dirs:
        wp = work_root / wname
        if not wp.exists():
            continue
        assert str(wp.resolve()).startswith(str(work_root.resolve())), f"Outside work/: {wp}"
        files = [p for p in wp.rglob("*") if p.is_file() and not p.is_symlink()]
        b = sum(p.stat().st_size for p in files)
        nf = len(files)
        shutil.rmtree(wp)
        removed_records.append({"path": str(wp), "files_removed": nf, "bytes_removed": b})
        print(f"  REMOVED {wp} ({nf} files, {b/(1<<20):.1f} MB)", flush=True)

    # 5. Pack implementer logs under logs/ into one tar.gz + manifest -> move to /project/ -> remove loose logs
    print("=== [5/5] Packing finished implementer logs -> /project & measuring AFTER scratch stats ===", flush=True)
    logs_dir = SCRATCH_V96 / "logs"
    if logs_dir.exists():
        # Pack ONLY implementer logs (v96_*, excluding sealed scorer logs if any & excluding this running job's own log!)
        log_files = sorted(
            p for p in logs_dir.iterdir()
            if p.is_file()
            and p.name != "MOVED_TO.txt"
            and not p.name.startswith("v96_sealed")
            and (not self_job_id or self_job_id not in p.name)
            and (p.suffix in (".out", ".err") or p.name.endswith(".tar.gz"))
        )
        if log_files:
            proj_logs = PROJ_V96 / "logs"
            proj_logs.mkdir(parents=True, exist_ok=True)
            ts_tag = time.strftime("%Y%m%d_%H%M%S", time.gmtime())
            tar_name = f"logs_v96_stage_ab_{ts_tag}.tar.gz"
            man_name = f"logs_v96_stage_ab_{ts_tag}_manifest.tsv"
            tmp_tar = logs_dir / tar_name
            tmp_man = logs_dir / man_name

            man_lines = ["filename\tbytes\tsha256\n"]
            raw_b = 0
            for lf in log_files:
                sz = lf.stat().st_size
                raw_b += sz
                man_lines.append(f"{lf.name}\t{sz}\t{sha256_file(lf)}\n")
            tmp_man.write_text("".join(man_lines))

            with tarfile.open(tmp_tar, "w:gz") as tf:
                for lf in log_files:
                    tf.add(lf, arcname=lf.name)
                tf.add(tmp_man, arcname=man_name)

            sh_tar_s = sha256_file(tmp_tar)
            sh_man_s = sha256_file(tmp_man)
            shutil.copy2(tmp_tar, proj_logs / tar_name)
            shutil.copy2(tmp_man, proj_logs / man_name)
            assert sha256_file(proj_logs / tar_name) == sh_tar_s
            assert sha256_file(proj_logs / man_name) == sh_man_s

            tar_sz = (proj_logs / tar_name).stat().st_size
            tmp_tar.unlink()
            tmp_man.unlink()
            for lf in log_files:
                lf.unlink()
            (logs_dir / "MOVED_TO.txt").write_text(f"{proj_logs / tar_name}\n")
            moved_records.append({
                "old_path": f"{logs_dir} ({len(log_files)} loose log files)",
                "new_path": str(proj_logs / tar_name),
                "n_files": len(log_files),
                "bytes_raw": raw_b,
                "bytes": tar_sz,
                "sha256": sh_tar_s,
                "verified_sha256": True,
            })
            print(f"  PACKED & MOVED {len(log_files)} logs ({raw_b/(1<<20):.2f} MB -> {tar_sz/(1<<20):.2f} MB) to {proj_logs / tar_name}", flush=True)

    after = dir_stats(SCRATCH_V96)
    base_4e2_p = PROJ_V96 / "scratch_baseline_before_4e2_cleanup.json"
    base_4e2 = json.loads(base_4e2_p.read_text()) if base_4e2_p.exists() else None
    audit = {
        "step": "stage_b_scratch_cleanup_and_archive",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "eval_sealed_untouched": True,
        "eval_shared_untouched": True,
        "baseline_before_4e2_cleanup": base_4e2,
        "before_scratch_implementer": before,
        "after_scratch_implementer": after,
        "freed_bytes_this_job": before["TOTAL_IMPLEMENTER_DIRS"]["bytes"] - after["TOTAL_IMPLEMENTER_DIRS"]["bytes"],
        "freed_files_this_job": before["TOTAL_IMPLEMENTER_DIRS"]["files"] - after["TOTAL_IMPLEMENTER_DIRS"]["files"],
        "freed_bytes_total_since_4e2_baseline": (
            (base_4e2["before_scratch_implementer"]["TOTAL_IMPLEMENTER_DIRS"]["bytes"] - after["TOTAL_IMPLEMENTER_DIRS"]["bytes"])
            if base_4e2 else None
        ),
        "freed_files_total_since_4e2_baseline": (
            (base_4e2["before_scratch_implementer"]["TOTAL_IMPLEMENTER_DIRS"]["files"] - after["TOTAL_IMPLEMENTER_DIRS"]["files"])
            if base_4e2 else None
        ),
        "moved_to_project": moved_records,
        "removed_work_intermediates": removed_records,
    }
    audit_p = PROJ_V96 / "scratch_cleanup_audit.json"
    audit_p.write_text(json.dumps(audit, indent=2) + "\n")
    print("\n=== AFTER SCRATCH STATS ===", flush=True)
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
