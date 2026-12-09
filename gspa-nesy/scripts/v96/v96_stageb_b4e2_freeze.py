#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4E-2 — Clean-Up Intermediates, Freeze, & Archive to /project (Robert's 2026-12-09 20:30 rule + all 8 c_b4e2 changes).

Strictly obeys LOOP_PROTOCOL.md 'Scratch clean-up rule' AND all 8 required changes from checkpoints/c_b4e2_riboswitch_207k/verdict.md:
  1. Records TRUE BEFORE-cleanup scratch size & file count of implementer dirs (NEVER touches eval_sealed/ or eval/).
  2. Verifies b4e2_layerB_riboswitch_207k.parquet SHA-256 & row count bit-for-bit identical to reviewed file.
  3. Computes Change 6 (conservation lineage-fallback sensitivity from shards_hits/ + manifest),
     Change 7 (manifest metadata for the 3 giant SPIRE megabins), Change 8 (pilot1_gene_level coverage overlap across
     real, upstream_gene, and far_gene arms — NO experimental truth read!), and Change 4 (exact SHA-256 of all 3 worker commits).
  4. BEFORE writing FROZEN.json:
       - Change 2: Packs work/stage_b_b4e2_riboswitch_207k/shards_hits/ (128 per-shard hit & stats files, ~33 MB)
         into ONE verified archive b4e2_shards_hits_and_stats.tar.gz (+ manifest) inside /project/.../b4e2_riboswitch_207k/,
         SHA-256-verifies on /project/, then removes loose scratch shards_hits/.
       - Packs all loose v96_4e2_* and v96_s16_insp_* logs into /project/.../logs/logs_b4e2_riboswitch_207k.tar.gz
         + manifest, verifies SHA-256 on /project/, then removes the loose 4e2 logs from scratch.
  5. Copies all 4 reviewed deliverables bit-for-bit to /project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4e2_riboswitch_207k/,
     writes FROZEN.json (incorporating all 8 changes), verifies EVERY file's SHA-256 on /project/ against FROZEN.json,
     leaves one-line MOVED_TO.txt at /scratch/.../stage_b_predictions/b4e2_riboswitch_207k/MOVED_TO.txt,
     and removes work/stage_b_b4e2_riboswitch_207k/.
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
from pathlib import Path

import pyarrow.parquet as pq

SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
WORK_DIR = SCRATCH_V96 / "work/stage_b_b4e2_riboswitch_207k"
SCRATCH_FROZEN_DIR = SCRATCH_V96 / "stage_b_predictions/b4e2_riboswitch_207k"
PROJ_FROZEN_DIR = PROJ_V96 / "stage_b_predictions/b4e2_riboswitch_207k"
P1_GENE_PQ = SCRATCH_V96 / "stage_a_predictions/pilot1_riboswitch/pilot1_gene_level.parquet"
DUCKDB = "/project/k10018/sw/bin/duckdb"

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


def compute_change6_and_change8(main_pq: Path, manifest_pq: Path, hits_dir: Path) -> tuple[dict, dict, list[dict]]:
    """Compute Change 6 (unnamed-species conservation sensitivity), Change 7 (giant-megabin manifest info),
    and Change 8 (Pilot 1 coverage overlap across real, upstream_gene, and far_gene arms — NO truth read)."""
    # Change 7: manifest metadata of the 3 giant SPIRE megabins
    giant_ids = ["spire_v1_095_000325879", "spire_v1_095_000330199", "spire_v1_095_000330200"]
    gt = pq.read_table(manifest_pq, filters=[("genome_id", "in", giant_ids)])
    giant_meta = gt.to_pylist()

    # Change 6: lineage sensitivity on real arm using exact same AntiFam-cleaned families (families present in main_pq!)
    sql = f"""
SET threads = 16;
SET memory_limit = '32GB';
CREATE TEMP TABLE keep_fams AS SELECT DISTINCT fam_id FROM read_parquet('{main_pq}') WHERE arm = 'real';
CREATE TEMP TABLE man AS SELECT genome_id, source_db, COALESCE(NULLIF(species_gtdb,''), '') AS sp, COALESCE(NULLIF(phylum,''), '') AS phy FROM read_parquet('{manifest_pq}');
CREATE TEMP TABLE h AS
SELECT r.fam_id, r.rna_model, r.genome_id, m.source_db, m.sp, m.phy
FROM read_parquet('{hits_dir}/hits_s*.parquet') r
INNER JOIN keep_fams k ON r.fam_id = k.fam_id
INNER JOIN man m ON r.genome_id = m.genome_id
WHERE r.arm = 'real';

CREATE TEMP TABLE agg AS
SELECT fam_id, rna_model,
       COUNT(DISTINCT CASE WHEN sp != '' THEN sp ELSE genome_id END) AS lin_as_built,
       COUNT(DISTINCT NULLIF(sp, '')) AS lin_named_only,
       COUNT(DISTINCT CASE WHEN sp != '' THEN sp WHEN source_db = 'atb_stratified' THEN '__ATB_UNNAMED__' ELSE genome_id END) AS lin_atb_collapsed,
       COUNT(DISTINCT NULLIF(phy, '')) AS n_phyla
FROM h
GROUP BY 1, 2;

SELECT
  (SELECT COUNT(DISTINCT fam_id) FROM agg WHERE lin_as_built >= 3 OR n_phyla >= 2) AS fams_as_built,
  (SELECT COUNT(DISTINCT fam_id) FROM agg WHERE lin_named_only >= 3 OR n_phyla >= 2) AS fams_named_species_only,
  (SELECT COUNT(DISTINCT fam_id) FROM agg WHERE lin_atb_collapsed >= 3 OR n_phyla >= 2) AS fams_atb_unnamed_as_one,
  (SELECT COUNT(*) FROM man WHERE sp = '') AS n_genomes_unnamed_total,
  (SELECT COUNT(*) FROM man WHERE sp = '' AND source_db = 'atb_stratified') AS n_genomes_unnamed_atb,
  (SELECT COUNT(*) FROM man WHERE sp = '' AND source_db = 'spire_v1') AS n_genomes_unnamed_spire,
  (SELECT COUNT(*) FROM man WHERE sp = '' AND source_db = 'empty_quarter') AS n_genomes_unnamed_eq,
  (SELECT COUNT(*) FROM man WHERE sp = '' AND source_db = 'RAKPR_722') AS n_genomes_unnamed_rakpr;
"""
    res = subprocess.run([DUCKDB, ":memory:", "-json", "-c", sql], capture_output=True, text=True, check=True)
    change6 = json.loads(res.stdout)[0]

    # Change 8: coverage overlap with frozen pilot1_gene_level.parquet across ALL 3 positional arms (real, upstream_gene, far_gene)
    t207 = pq.read_table(main_pq, columns=["fam_id", "rna_model", "arm", "passes_conservation_gate"])
    all_207: dict[str, set[tuple[str, str]]] = {a: set() for a in ("real", "upstream_gene", "far_gene")}
    cons_207: dict[str, set[tuple[str, str]]] = {a: set() for a in ("real", "upstream_gene", "far_gene")}
    for fid, acc, arm, pcons in zip(
        t207["fam_id"].to_pylist(),
        t207["rna_model"].to_pylist(),
        t207["arm"].to_pylist(),
        t207["passes_conservation_gate"].to_pylist(),
    ):
        if arm in all_207:
            all_207[arm].add((fid, acc))
            if pcons:
                cons_207[arm].add((fid, acc))

    p1g = pq.read_table(P1_GENE_PQ, columns=["fam_id", "rna_model", "arm"])
    p1_by_arm: dict[str, set[tuple[str, str]]] = {a: set() for a in ("real", "upstream_gene", "far_gene")}
    for fid, acc, arm in zip(p1g["fam_id"].to_pylist(), p1g["rna_model"].to_pylist(), p1g["arm"].to_pylist()):
        if arm in p1_by_arm and fid:
            p1_by_arm[arm].add((fid, acc))

    change8 = {}
    for arm in ("real", "upstream_gene", "far_gene"):
        pairs = p1_by_arm[arm]
        fams = {fid for fid, _ in pairs}
        n_pass = sum(1 for pr in pairs if pr in cons_207[arm])
        n_fail = sum(1 for pr in pairs if pr in all_207[arm] and pr not in cons_207[arm])
        n_abs = len(pairs) - n_pass - n_fail
        f_pass = len({fid for fid, acc in pairs if (fid, acc) in cons_207[arm]})
        change8[arm] = {
            "pilot1_unique_pairs": len(pairs),
            "pilot1_unique_fams": len(fams),
            "pairs_pass_207k_conservation": n_pass,
            "pairs_pass_frac": round(n_pass / max(1, len(pairs)), 4),
            "pairs_present_fail_207k_conservation": n_fail,
            "pairs_absent_in_207k": n_abs,
            "fams_pass_207k_conservation": f_pass,
            "fams_pass_frac": round(f_pass / max(1, len(fams)), 4),
        }
    return change6, change8, giant_meta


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
    print("=== [1/6] Recorded BEFORE-4E2-cleanup scratch stats ===", flush=True)
    print(json.dumps(before_stats, indent=2), flush=True)

    # 2. Verify main combined Layer B parquet bit-for-bit against reviewed SHA-256 & row count
    main_pq = WORK_DIR / "b4e2_layerB_riboswitch_207k.parquet"
    manifest_pq = WORK_DIR / "b4e2_genome_manifest.parquet"
    hits_dir = WORK_DIR / "shards_hits"
    assert main_pq.exists(), f"Missing {main_pq}"
    got_sha = sha256_file(main_pq)
    got_rows = pq.read_metadata(main_pq).num_rows
    assert got_sha == args.expected_sha256, f"SHA mismatch: {got_sha} != {args.expected_sha256}"
    assert got_rows == args.expected_rows, f"Row count mismatch: {got_rows} != {args.expected_rows}"
    print(f"=== [2/6] Verified {main_pq.name}: {got_rows:,} rows, sha256={got_sha} ===", flush=True)

    # 3. Compute exact Change 6, Change 7, Change 8 & Change 4 worker SHA-256s BEFORE packing shards_hits/
    print("=== [3/6] Computing Change 6 (unnamed-species sensitivity) & Change 8 (3-arm pilot overlap) ===", flush=True)
    change6, change8, giant_meta = compute_change6_and_change8(main_pq, manifest_pq, hits_dir)
    worker_commits = {}
    for sha_tag, role in (
        ("7ce3b9cc", "Shards 0..15 and 17..63 (63 shards: 192-bucket direct / 48-txz ATB waves)"),
        ("ca0cc49a", "Shard 16 (16553782_16: per-genome + 192c megabin fan-out, 0 skips)"),
        ("62fb252b", "Stage 3 aggregate & 3-mode 200-genome equivalence check (16554007; worker byte-identical to ca0cc49a)"),
    ):
        wp = SCRATCH_V96 / "scripts" / sha_tag / "v96_stageb_b4e2_worker.py"
        worker_commits[sha_tag] = {
            "role": role,
            "worker_path": str(wp),
            "worker_sha256": sha256_file(wp) if wp.exists() else None,
        }
    print("  Change 6:", json.dumps(change6), flush=True)
    print("  Change 8:", json.dumps(change8), flush=True)

    # 4. Pre-freeze cleanup & packing BEFORE writing FROZEN.json (Robert's Rule 1 + Reviewer Change 2!)
    removed_intermediates: list[dict] = []

    # Change 2: Pack shards_hits/ (128 per-shard hit parquets & stats JSONs, ~33 MB) into ONE verified archive inside frozen folder!
    assert hits_dir.exists(), f"Missing {hits_dir}"
    shard_files = sorted(p for p in hits_dir.iterdir() if p.is_file())
    assert len(shard_files) == 128, f"Expected 128 shard files (64 parquet + 64 json), found {len(shard_files)}"
    shards_tar_name = "b4e2_shards_hits_and_stats.tar.gz"
    shards_man_name = "b4e2_shards_hits_and_stats_manifest.tsv"
    tmp_s_tar = WORK_DIR / shards_tar_name
    tmp_s_man = WORK_DIR / shards_man_name
    s_raw_b = 0
    s_lines = ["filename\tbytes\tsha256\n"]
    for sf in shard_files:
        sz = sf.stat().st_size
        s_raw_b += sz
        s_lines.append(f"{sf.name}\t{sz}\t{sha256_file(sf)}\n")
    tmp_s_man.write_text("".join(s_lines))
    with tarfile.open(tmp_s_tar, "w:gz") as tf:
        for sf in shard_files:
            tf.add(sf, arcname=f"shards_hits/{sf.name}")
        tf.add(tmp_s_man, arcname=shards_man_name)
    sh_star = sha256_file(tmp_s_tar)
    sh_sman = sha256_file(tmp_s_man)
    shutil.copy2(tmp_s_tar, PROJ_FROZEN_DIR / shards_tar_name)
    shutil.copy2(tmp_s_man, PROJ_FROZEN_DIR / shards_man_name)
    assert sha256_file(PROJ_FROZEN_DIR / shards_tar_name) == sh_star
    assert sha256_file(PROJ_FROZEN_DIR / shards_man_name) == sh_sman
    tmp_s_tar.unlink()
    tmp_s_man.unlink()
    shutil.rmtree(hits_dir)
    removed_intermediates.append({
        "path": str(hits_dir),
        "files_removed": len(shard_files),
        "bytes_removed": s_raw_b,
        "preserved_as_archive": str(PROJ_FROZEN_DIR / shards_tar_name),
    })
    print(f"=== [4/6] Packed & verified {len(shard_files)} shard hit/stats files ({s_raw_b/(1<<20):.2f} MB -> {(PROJ_FROZEN_DIR/shards_tar_name).stat().st_size/(1<<20):.2f} MB) and removed scratch shards_hits/ ===", flush=True)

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

    # 5. Copy 4 reviewed deliverables bit-for-bit to /project/.../stage_b_predictions/b4e2_riboswitch_207k/
    print("=== [5/6] Copying frozen 4E-2 deliverables to /project & verifying SHA-256 ===", flush=True)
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

    # Register preserved per-shard gene-level hit & stats archive (Change 2) in FROZEN.json!
    frozen_files_meta[shards_tar_name] = {
        "bytes": (PROJ_FROZEN_DIR / shards_tar_name).stat().st_size,
        "sha256": sh_star,
        "n_packed_files": len(shard_files),
        "raw_uncompressed_bytes": s_raw_b,
        "purpose": "Preserved 64 per-shard gene-level hit parquets + 64 stats JSONs (Change 2: full per-genome recountability).",
    }
    frozen_files_meta[shards_man_name] = {
        "bytes": (PROJ_FROZEN_DIR / shards_man_name).stat().st_size,
        "sha256": sh_sman,
        "purpose": "Per-file SHA-256 manifest of b4e2_shards_hits_and_stats.tar.gz.",
    }

    # Build & write FROZEN.json on /project/ incorporating ALL 8 required changes!
    meta_extra = json.loads(Path(args.frozen_meta_json).read_text())
    audit_obj = json.loads((PROJ_FROZEN_DIR / "b4e2_riboswitch_207k_audit.json").read_text())
    frozen_doc = {
        "step": "stage_b_step4e2_layerB_riboswitch_207k",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "storage_location": str(PROJ_FROZEN_DIR),
        "scratch_moved_to_marker": str(SCRATCH_FROZEN_DIR / "MOVED_TO.txt"),
        "rfam_model_count": 58,
        "typed_layer_b_only_no_go_id": True,
        "statement_filtering_rule": "ONLY rows with arm == 'real' are statements (and readers MUST filter passes_conservation_gate == true; 228,126 of 283,105 real rows fail conservation yet carry scores >= 0.50). The other 4 arms (upstream_gene, far_gene, shuffled_genome, reversed_upstream) are controls stored in the same parquet with the same assertion_type; upstream_gene carries scores up to 0.96.",
        "score_formula_note": "Frozen Stage A Pilot 1 hand-set formula; NOT fitted to data and NOT a calibrated probability.",
        "files": frozen_files_meta,
        "compute_accounting": {
            "total_jobs_before_freeze": 72,
            "total_node_hours_before_freeze": 21.30,
            "failed_or_cancelled_node_hours": 1.79,
            "successful_worker_scan_node_hours_only": audit_obj.get("sum_worker_node_hours"),
            "freeze_job_id": self_job_id,
        },
        "worker_code_versions": worker_commits,
        "shard16_summary": {
            "scheduling_note": "Shards 0..15 and 17..63 (63 shards) ran with commit 7ce3b9cc (worker sha256 " + str(worker_commits["7ce3b9cc"]["worker_sha256"]) + "). Shard 16 (16553782_16) ran with commit ca0cc49a (worker sha256 " + str(worker_commits["ca0cc49a"]["worker_sha256"]) + ") using per-genome scheduling + 192-core fan-out for >15,000-gene megabins with ZERO skips across all 5 arms. Stage 3 aggregate (16554007, commit 62fb252b, worker byte-identical to ca0cc49a) ran the 3-mode 200-genome equivalence check using the final code's copy of the old _scan_direct_worker path (NOT the 7ce3b9cc file directly; the only difference in _scan_direct_worker is wrapping run_cmscan_file in run_cmscan_safe(450s), which never timed out).",
            "giant_genomes_fanned_192c": audit_obj.get("giant_genomes_fanned_192c", []),
            "giant_genomes_manifest_metadata": giant_meta,
            "giant_genomes_caveat": "UNVERIFIED: The 3 giant SPIRE megabins (spire_v1_095_000325879, spire_v1_095_000330199, spire_v1_095_000330200) produced 0 riboswitch hits across 815,423 windows (where the catalog ~0.31% rate would expect ~2,500 hits). Scan timing per window matched normal genomes and sampled DNA had normal 40-45% GC and 0 Ns, with empty GTDB taxonomy and ~1.4 genes/kbp suggesting possible non-bacterial DNA, but non-bacterial origin is NOT independently verified.",
            "n_genomes_excluded_all_5_arms_for_timeout": 0,
            "skipped_genomes_list": [],
            "skipped_by_source": {},
            "code_equivalence_check": audit_obj.get("shard16_code_equivalence_check", {}),
        },
        "conservation_unnamed_species_sensitivity_real_arm": change6,
        "pilot1_gene_level_coverage_overlap_all_3_positional_arms_COVERAGE_ONLY": change8,
        "pre_freeze_cleanup": {
            "removed_intermediates": removed_intermediates,
            "packed_logs": packed_logs_info,
        },
        **meta_extra,
    }
    frozen_p = PROJ_FROZEN_DIR / "FROZEN.json"
    frozen_p.write_text(json.dumps(frozen_doc, indent=2) + "\n")
    frozen_sha = sha256_file(frozen_p)

    # Re-verify every file listed in FROZEN.json on /project/ BEFORE removing scratch work dir!
    for fname, info in frozen_doc["files"].items():
        assert sha256_file(PROJ_FROZEN_DIR / fname) == info["sha256"], f"Post-write verification failed on {fname}"

    # 6. Write one-line MOVED_TO.txt at scratch path & remove work/stage_b_b4e2_riboswitch_207k/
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
        "change6_conservation_sensitivity": change6,
        "change8_pilot1_coverage_3_arms": change8,
    }
    (PROJ_FROZEN_DIR / "b4e2_freeze_cleanup_audit.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("=== [6/6] STEP 4E-2 FROZEN, CLEANED & ARCHIVED TO /project ===", flush=True)
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
