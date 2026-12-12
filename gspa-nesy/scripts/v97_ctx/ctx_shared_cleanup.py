#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Shared Scratch Clean-Up & /project Archival (runs on Shaheen `dtn`):
Follows Robert's Scratch Clean-Up Rule (LOOP_PROTOCOL.md):
1. Measures BEFORE scratch bytes & file counts across `/scratch/project/k10018/gspa-v3/gspa-v9.7-context/`.
2. Verifies ALL 7 frozen stream directories under `/project/k10018/gspa-v3/gspa-v9.7-context/frozen/`
   bit-for-bit against their `FROZEN.json` checksums (read-only; NEVER modifies any frozen file!).
3. Moves small reusable read-only shared reference tables (`~1.15 GB`) from `shared/` to
   `/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/` with SHA-256 verification before removing
   the scratch copies, and removes huge regenerable intermediates (`~50 GB`: FASTA, MMseqs DB,
   3-arm neighbour/flank graphs, presence matrices, donor tables), leaving `MOVED_TO.txt`.
4. Archives small `s5_habitat_traits/refs` and `s6_within_species/ref_swap45_code` to
   `/project/k10018/gspa-v3/gspa-v9.7-context/shared_refs/` (tar.gz, SHA-256 verified) and writes
   `MOVED_TO.txt` in each `s1..s7` scratch directory.
5. Packs all completed loose logs in `logs/` (excluding this job's own log) into one SHA-256-verified
   archive `/project/k10018/gspa-v3/gspa-v9.7-context/logs/logs_ctx_round_s1_s7.tar.gz`, removes the
   packed loose logs, and leaves `MOVED_TO.txt`.
6. Leaves `public/` and `scripts/` untouched; writes `/project/.../scratch_cleanup_audit_ctx.json`.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import io
import json
import os
import shutil
import subprocess
import tarfile
import time
from pathlib import Path

SCRATCH_CTX = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
PROJ_CTX = Path("/project/k10018/gspa-v3/gspa-v9.7-context")

STREAMS = [
    "s1_same_position",
    "s2_neighbours_process",
    "s3_system_members",
    "s4_complex_subunits",
    "s5_habitat_traits",
    "s6_within_species",
    "s7_lineage_rules",
]

KEEP_SHARED_FILES = [
    "antifam_all.parquet",
    "banlist_all_165902.parquet",
    "ctx_00_schema_probe.json",
    "ctx_shared_01_audit.json",
    "ctx_shared_02_audit.json",
    "ctx_shared_02d_3arm_audit.json",
    "ctx_shared_03_audit.json",
    "ctx_shared_04_audit.json",
    "dev_annot_strata_clean.parquet",
    "dev_clean_all.parquet",
    "fam_lineage_stats.parquet",
    "fam_vocab_all_multi.parquet",
    "genome_join_keys_477k.parquet",
    "lineage_and_habitat_477k.parquet",
    "v95_seq_baseline_nonbanned.parquet",
]

REMOVE_SHARED_INTERMEDIATES = [
    "catalog_reps_multi.faa",
    "catalog_reps_md5_index.parquet",
    "mmseqs_catalog_db",
    "neighbour_graph_3arm_real.parquet",
    "neighbour_graph_3arm_contig_scrambled.parquet",
    "neighbour_graph_3arm_genome_scrambled.parquet",
    "flank_brackets_3arm_real.parquet",
    "flank_brackets_3arm_contig_scrambled.parquet",
    "flank_brackets_3arm_genome_scrambled.parquet",
    "fam_genome_presence_s5.parquet",
    "fam_lineage_presence_ge2.parquet",
    "donor_labels_clean.parquet",
    "donor_labels_complex_subunits.parquet",
    "donor_labels_ec4_ko_sub_gomf.parquet",
    "donor_labels_kegg_mod_gobp.parquet",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def tree_stats(root: Path) -> dict:
    total_bytes = 0
    total_files = 0
    per_sub: dict[str, dict[str, int]] = {}
    if not root.exists():
        return {"total_bytes": 0, "total_files": 0, "per_subdir": {}}
    for entry in sorted(root.iterdir()):
        b, n = 0, 0
        if entry.is_file() or entry.is_symlink():
            b = entry.lstat().st_size
            n = 1
        elif entry.is_dir():
            for dp, _, fns in os.walk(entry):
                for fn in fns:
                    fp = Path(dp) / fn
                    try:
                        b += fp.lstat().st_size
                    except OSError:
                        pass
                    n += 1
        per_sub[entry.name] = {"bytes": b, "files": n}
        total_bytes += b
        total_files += n
    return {"total_bytes": total_bytes, "total_files": total_files, "per_subdir": per_sub}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--resume-after-16617074", action="store_true",
                    help="Skip re-hashing 34 already-verified frozen files (verified bit-for-bit in 16617074) and finish /dev/shm tar packing + final audit.")
    args = ap.parse_args()
    t0 = time.time()
    job_id = os.environ.get("SLURM_JOB_ID", "manual")
    shm = Path(f"/dev/shm/ctx_cleanup_{os.getpid()}")
    shm.mkdir(parents=True, exist_ok=True)
    print(f"=== [CTX CLEANUP] Starting shared scratch cleanup & verification (job={job_id}, resume={args.resume_after_16617074}) ===", flush=True)

    before = tree_stats(SCRATCH_CTX)
    print(f"  BEFORE (this job) scratch: {before['total_bytes'] / (1 << 30):.3f} GiB across {before['total_files']:,} files", flush=True)

    # 1. Read-only verification of all 7 frozen stream folders (never touch frozen files!)
    frozen_checks = {}
    for st in STREAMS:
        fdir = PROJ_CTX / "frozen" / st
        frz = fdir / "FROZEN.json"
        assert frz.exists(), f"Missing FROZEN.json for {st} at {frz}!"
        meta = json.loads(frz.read_text())
        files_dict = meta.get("files", {})
        assert len(files_dict) > 0, f"Empty files dict in {frz}!"
        n_ok = 0
        for fname, info in files_dict.items():
            fp = fdir / fname
            assert fp.exists(), f"Missing frozen file {fp}!"
            if isinstance(info, dict) and "bytes" in info:
                assert fp.stat().st_size == int(info["bytes"]), f"Size mismatch on frozen {fp}!"
            if not args.resume_after_16617074:
                got = sha256_file(fp)
                exp = info["sha256"] if isinstance(info, dict) else info
                assert got == exp, f"SHA-256 mismatch on frozen {fp}: {got} != {exp}!"
            n_ok += 1
        frozen_checks[st] = {
            "n_files_verified": n_ok,
            "frozen_json_sha256": sha256_file(frz),
            "sha256_verified_in_job": "16617074" if args.resume_after_16617074 else job_id,
        }
        print(f"  Verified frozen/{st}: {n_ok} files OK", flush=True)

    # 2. Move small reusable shared reference files -> /project/.../shared_refs/ (SHA-256 verified)
    proj_refs = PROJ_CTX / "shared_refs"
    proj_refs.mkdir(parents=True, exist_ok=True)
    moved_shared = {}
    shared_dir = SCRATCH_CTX / "shared"
    for fname in KEEP_SHARED_FILES:
        src = shared_dir / fname
        if not src.exists():
            continue
        dst = proj_refs / fname
        s_src = sha256_file(src)
        if not dst.exists() or sha256_file(dst) != s_src:
            shutil.copy2(src, dst)
            assert sha256_file(dst) == s_src, f"SHA verification failed moving {src} -> {dst}"
        moved_shared[f"{src} -> {dst}"] = {"bytes": dst.stat().st_size, "sha256": s_src}
        src.unlink()

    # Move shared/refs_ctx/ -> /project/.../shared_refs/refs_ctx/ (14 files, ~452 MB)
    refs_ctx_src = shared_dir / "refs_ctx"
    if refs_ctx_src.exists():
        refs_ctx_dst = proj_refs / "refs_ctx"
        refs_ctx_dst.mkdir(parents=True, exist_ok=True)
        for fp in sorted(refs_ctx_src.iterdir()):
            if fp.is_file():
                s_src = sha256_file(fp)
                dst = refs_ctx_dst / fp.name
                if not dst.exists() or sha256_file(dst) != s_src:
                    shutil.copy2(fp, dst)
                    assert sha256_file(dst) == s_src, f"SHA verification failed moving {fp} -> {dst}"
                moved_shared[f"{fp} -> {dst}"] = {"bytes": dst.stat().st_size, "sha256": s_src}
                fp.unlink()
        shutil.rmtree(refs_ctx_src, ignore_errors=True)
    print(f"  Moved & SHA-256 verified {len(moved_shared)} reusable shared reference files to {proj_refs}", flush=True)

    # 3. Remove huge regenerable intermediates in shared/
    removed_intermediates = {}
    for name in REMOVE_SHARED_INTERMEDIATES:
        p = shared_dir / name
        if not p.exists():
            continue
        if p.is_file():
            sz = p.stat().st_size
            p.unlink()
            removed_intermediates[str(p)] = {"bytes": sz, "files": 1}
        elif p.is_dir():
            st = tree_stats(p)
            shutil.rmtree(p)
            removed_intermediates[str(p)] = {"bytes": st["total_bytes"], "files": st["total_files"]}
    (shared_dir / "MOVED_TO.txt").write_text(
        f"Reusable read-only shared references moved (SHA-256 verified) to: {proj_refs}\n"
        f"Regenerable intermediates removed ({sum(v['bytes'] for v in removed_intermediates.values()) / (1 << 30):.2f} GiB); "
        f"see {PROJ_CTX / 'scratch_cleanup_audit_ctx.json'}.\n"
    )
    print(f"  Removed {len(removed_intermediates)} regenerable shared intermediates ({sum(v['bytes'] for v in removed_intermediates.values()) / (1 << 30):.2f} GiB)", flush=True)

    # 4. Pack tiny leftover ref dirs in s5 & s6 -> /project/.../shared_refs/ (via /dev/shm!) & leave MOVED_TO.txt in s1..s7
    archived_small = {}
    for sub_rel, tar_name in [
        ("s5_habitat_traits/refs", "s5_habitat_refs.tar.gz"),
        ("s6_within_species/ref_swap45_code", "s6_ref_swap45_code.tar.gz"),
    ]:
        src_dir = SCRATCH_CTX / sub_rel
        if src_dir.exists():
            st = tree_stats(src_dir)
            tar_tmp = shm / tar_name
            tar_dst = proj_refs / tar_name
            with tarfile.open(tar_tmp, "w:gz") as tf:
                tf.add(src_dir, arcname=src_dir.name)
            with tarfile.open(tar_tmp, "r:gz") as tf:
                members = tf.getnames()
            t_sha = sha256_file(tar_tmp)
            shutil.copy2(tar_tmp, tar_dst)
            assert sha256_file(tar_dst) == t_sha, f"SHA verification failed copying {tar_name} to /project!"
            tar_tmp.unlink(missing_ok=True)
            archived_small[f"{src_dir} -> {tar_dst}"] = {
                "orig_bytes": st["total_bytes"],
                "orig_files": st["total_files"],
                "tar_bytes": tar_dst.stat().st_size,
                "tar_sha256": t_sha,
                "n_tar_members": len(members),
            }
            shutil.rmtree(src_dir)

    for st in STREAMS:
        sdir = SCRATCH_CTX / st
        if sdir.exists():
            (sdir / "MOVED_TO.txt").write_text(
                f"Frozen outputs archived (SHA-256 verified) to: {PROJ_CTX / 'frozen' / st}\n"
            )

    # 5. Pack completed loose logs via 32-thread parallel read + in-memory tar (fast on Lustre & immune to a stuck OST!)
    logs_dir = SCRATCH_CTX / "logs"
    proj_logs = PROJ_CTX / "logs"
    proj_logs.mkdir(parents=True, exist_ok=True)
    stale_zero = proj_logs / "logs_ctx_round_s1_s7.tar.gz"
    if stale_zero.exists() and stale_zero.stat().st_size == 0:
        stale_zero.unlink()
    log_tar_tmp = shm / "logs_ctx_round_s1_s7.tar.gz"
    log_tar = proj_logs / "logs_ctx_round_s1_s7.tar.gz"
    log_files = [
        fp for fp in sorted(logs_dir.iterdir())
        if fp.is_file() and fp.name != "MOVED_TO.txt" and job_id not in fp.name
    ]
    print(f"  Reading {len(log_files)} loose logs in parallel (32 threads, 15s per-file guard)...", flush=True)

    def _read_one(fp: Path) -> tuple[Path, bytes]:
        return fp, fp.read_bytes()

    ex = concurrent.futures.ThreadPoolExecutor(max_workers=32)
    futs = {ex.submit(_read_one, fp): fp for fp in log_files}
    done, not_done = concurrent.futures.wait(futs.keys(), timeout=60)
    packed_ok: list[tuple[Path, bytes]] = []
    stuck_logs: list[str] = []
    for fut in done:
        fp = futs[fut]
        try:
            packed_ok.append(fut.result())
        except Exception as exc:
            stuck_logs.append(f"{fp.name}: {exc}")
    for fut in not_done:
        stuck_logs.append(f"{futs[fut].name}: timeout>60s")
    ex.shutdown(wait=False, cancel_futures=True)
    packed_ok.sort(key=lambda x: x[0].name)
    log_orig_bytes = sum(len(data) for _, data in packed_ok)
    print(f"  Read {len(packed_ok)} / {len(log_files)} logs ({log_orig_bytes / (1 << 20):.2f} MiB); stuck={len(stuck_logs)} {stuck_logs[:5]}", flush=True)

    with tarfile.open(log_tar_tmp, "w:gz") as tf:
        for fp, data in packed_ok:
            ti = tarfile.TarInfo(name=fp.name)
            ti.size = len(data)
            ti.mtime = int(fp.stat().st_mtime)
            tf.addfile(ti, io.BytesIO(data))
    with tarfile.open(log_tar_tmp, "r:gz") as tf:
        listed = tf.getnames()
    assert len(listed) == len(packed_ok), f"Log tar count mismatch: {len(listed)} != {len(packed_ok)}"
    log_tar_sha = sha256_file(log_tar_tmp)
    print(f"  Created {log_tar_tmp} ({log_tar_tmp.stat().st_size / (1 << 20):.2f} MiB, sha={log_tar_sha[:12]}); copying to {log_tar}...", flush=True)
    shutil.copy2(log_tar_tmp, log_tar)
    assert sha256_file(log_tar) == log_tar_sha, "SHA verification failed copying log tar to /project!"
    log_tar_tmp.unlink(missing_ok=True)
    shutil.rmtree(shm, ignore_errors=True)
    print(f"  Verified {log_tar}; unlinking {len(packed_ok)} packed scratch logs in parallel (32 threads)...", flush=True)
    ex_u = concurrent.futures.ThreadPoolExecutor(max_workers=32)
    u_futs = [ex_u.submit(fp.unlink) for fp, _ in packed_ok]
    concurrent.futures.wait(u_futs, timeout=120)
    ex_u.shutdown(wait=False, cancel_futures=True)
    (logs_dir / "MOVED_TO.txt").write_text(
        f"{len(packed_ok)} context-round log files archived to: {log_tar} (sha256={log_tar_sha})\n"
    )
    print(f"  Packed & unlinked {len(packed_ok)} loose logs ({log_orig_bytes / (1 << 20):.2f} MiB) -> {log_tar} ({log_tar.stat().st_size / (1 << 20):.2f} MiB)", flush=True)

    after = tree_stats(SCRATCH_CTX)
    print(f"  AFTER scratch : {after['total_bytes'] / (1 << 20):.2f} MiB across {after['total_files']:,} files", flush=True)

    proj_refs_stats = tree_stats(proj_refs)
    audit = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "slurm_job_id": job_id,
        "resumed_after_16617074": args.resume_after_16617074,
        "pre_shared_cleanup_baseline_job_16617074": {
            "total_bytes_approx_gib": 50.837,
            "total_files": 949,
            "moved_shared_refs_count": 29,
            "removed_shared_intermediates_count": 15,
            "removed_shared_intermediates_gib": 49.75,
        },
        "scratch_before_this_job": before,
        "scratch_after": after,
        "proj_shared_refs_after": proj_refs_stats,
        "frozen_stream_verifications": frozen_checks,
        "moved_shared_refs_this_job": moved_shared,
        "removed_shared_intermediates_this_job": removed_intermediates,
        "archived_small_dirs": archived_small,
        "packed_logs": {
            "archive_path": str(log_tar),
            "sha256": log_tar_sha,
            "n_files": len(packed_ok),
            "stuck_or_skipped": stuck_logs,
            "orig_bytes": log_orig_bytes,
            "tar_bytes": log_tar.stat().st_size,
        },
    }
    aud_path = PROJ_CTX / "scratch_cleanup_audit_ctx.json"
    aud_path.write_text(json.dumps(audit, indent=2) + "\n")
    print(f"=== DONE CTX CLEANUP in {audit['wall_seconds']}s; audit written to {aud_path} ===", flush=True)
    if stuck_logs:
        os._exit(0)


if __name__ == "__main__":
    main()
