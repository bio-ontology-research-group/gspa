#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C1 — Apply All 6 c_c1_riboswitch_tiers Changes, Pack Logs, & Write FROZEN.json.

Runs on Shaheen dtn (rw /project mount):
  - Preserves BOTH c1_riboswitch_tiers.parquet (52b9e92c...) and c1_riboswitch_4e2_member_seqs.parquet (46b880d1...)
    and both build audit JSONs bit-for-bit identical!
  - Updates PRE_REGISTRATION.md per c_c1_riboswitch_tiers verdict items 1-4 (NO fixed pass marks; interval-only
    comparison requiring real to beat EACH positional control AND chance by non-overlapping 95% exact CIs;
    explicit handling of <20 scorable control pairs; combined verified label if tier2 is not below tier1 by
    intervals; explicit scoring unit = (family, ligand-class) pair and real-arm-only catalog rule).
  - Writes MOVED_TO.txt at /scratch/project/k10018/gspa-v3/gspa-v9.6/work/stage_c_c1_seqs/MOVED_TO.txt (item 6).
  - Packs all v96_c1_* scratch logs into /project/k10018/gspa-v3/gspa-v9.6/logs/logs_c1_riboswitch_tiers.tar.gz
    (verified before removing the loose log files on scratch).
  - Writes FROZEN.json listing ALL FIVE files with exact byte sizes, row counts, and SHA-256 checksums, plus
    all code commits and full compute accounting (0.350 workq node-hours incl. cancelled run 16566277 + dtn) (item 5).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import tarfile
import time
from pathlib import Path

import pyarrow.parquet as pq

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
SCRATCH_V96 = Path("/scratch/project/k10018/gspa-v3/gspa-v9.6")
C1_DIR = PROJ_V96 / "stage_c_predictions/c1_riboswitch_tiers"
LOGS_SRC = SCRATCH_V96 / "logs"
LOGS_DST_DIR = PROJ_V96 / "logs"

SRC_4E2_PQ = PROJ_V96 / "stage_b_predictions/b4e2_riboswitch_207k/b4e2_layerB_riboswitch_207k.parquet"
SRC_4E2_SHA = "fe16af392c3c70f20e0f83d2a7977493f7f842603a438e6e97b92ed374170bbb"

EXP_TIERS_SHA = "52b9e92c0540a0576b826385ebb5f329336b264856b041da95c7e02e1fa68905"
EXP_SEQS_SHA = "46b880d136e9799d928217ef3d4d413c6c006410c2a44c47571f36443b52ab97"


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

    p_tiers = C1_DIR / "c1_riboswitch_tiers.parquet"
    p_tiers_aud = C1_DIR / "c1_riboswitch_tiers_audit.json"
    p_seqs = C1_DIR / "c1_riboswitch_4e2_member_seqs.parquet"
    p_seqs_aud = C1_DIR / "c1_riboswitch_4e2_member_seqs_audit.json"
    p_prereg = C1_DIR / "PRE_REGISTRATION.md"

    # 1. Verify BOTH frozen parquets bit-for-bit unchanged
    assert sha256_file(SRC_4E2_PQ) == SRC_4E2_SHA, "Source 4E-2 table SHA changed!"
    got_tiers_sha = sha256_file(p_tiers)
    assert got_tiers_sha == EXP_TIERS_SHA, f"Tiers parquet SHA mismatch: {got_tiers_sha}"
    got_seqs_sha = sha256_file(p_seqs)
    assert got_seqs_sha == EXP_SEQS_SHA, f"Member seqs parquet SHA mismatch: {got_seqs_sha}"
    assert p_tiers_aud.stat().st_size == 2855, f"Unexpected tiers audit size: {p_tiers_aud.stat().st_size}"

    tiers_aud = json.loads(p_tiers_aud.read_text())
    seqs_aud = json.loads(p_seqs_aud.read_text())

    # 2. Rewrite PRE_REGISTRATION.md applying ALL c_c1_riboswitch_tiers required changes (items 1-4)
    prereg_text = f"""# Pre-Registration Note: Independent Blind Test of Riboswitch & T-Box Tiers (`c1_riboswitch_tiers`)

- **Date (UTC):** {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
- **Checkpoint:** `c_c1_riboswitch_tiers` (`GO-WITH-CHANGES`; all 6 required changes applied before writing `FROZEN.json` and before any scoring on the fresh hidden key).
- **Source table (unchanged):** `{SRC_4E2_PQ}` (SHA-256 `{SRC_4E2_SHA}`, `856,903` rows, `58` Rfam models across `207,342` DNA-backed genomes, `0` skips, NO `go_id`).
- **Frozen tiered table (bit-for-bit unchanged since review):** `{p_tiers}` (`856,903` rows, `24` columns = all `20` frozen 4E-2 columns unchanged + `tier`, `display_label`, `first_gene_criterion_met`, `median_rank_le_cutoff`; SHA-256 `{got_tiers_sha}`).
- **Frozen member-sequence table (bit-for-bit unchanged since review):** `{p_seqs}` (`2,407,979` rows covering `573,991 / 573,991` distinct families across all 5 arms, `1–5` sequences/family, representative first then lowest `(genome_id, rep90_uid)`; SHA-256 `{got_seqs_sha}`).
- **Zero tuning / zero threshold changes:** Exact post-hoc thresholds proposed after Stage B (`score_requests/b4e2_riboswitch_207k/result.md`), locked before seeing any score on the scorer's fresh hidden key.

## 1. Exact Frozen Tier Rule, Scoring Unit, & Catalog Statement Scope
- **Unit of scoring:** Each unique **`(family, ligand-class)` pair** (`(fam_id, rna_model)` mapped to ligand class on the fresh hidden key, matching the Stage B family-level evaluation rule and looser ligand-class lower-bound truth definition).
- **Catalog statement scope:** **Only rows with `arm == "real"`** can become catalog statements in GSPA v9.6. The four other arms (`upstream_gene`, `far_gene`, `shuffled_genome`, `reversed_upstream`) are controls stored in the same table for head-to-head blind evaluation and are excluded from the shipped release table.
- **Exact first-gene predicate:** `median_rank <= 1.0` on downstream-operon arms (`real`, `shuffled_genome`, `reversed_upstream`), reproducing Stage B's exact counts (`23,703` `real` rows passing conservation + first gene; `1,302` `tier1`; `5,879` `tier2`; `275,924` `unverified`).
- **Control-arm handling:** `upstream_gene` (1 target gene/locus, `rank = -1`, `median_rank == 1.0` everywhere) and `far_gene` (1 target gene/locus, `rank = 20`, `median_rank == 20.0` everywhere) have no multi-gene operon rank decay; their `tier1`/`tier2` assignment uses `passes_conservation_gate` and `n_lineages` (`first_gene_criterion_met = True`) so both positional controls are scored head-to-head against `real` `tier1` and `tier2`. The unmodified `median_rank_le_cutoff` column is also stored for full auditability.
- **Tier definitions:**
  - **`tier1`** (`TIER1_HIGH_CONSERVATION_FIRST_GENE`): `passes_conservation_gate == True` AND `first_gene_criterion_met == True` AND `n_lineages >= 100`.
  - **`tier2`** (`TIER2_MODERATE_CONSERVATION_FIRST_GENE`): `passes_conservation_gate == True` AND `first_gene_criterion_met == True` AND `10 <= n_lineages <= 99`.
  - **`unverified`** (`ELEMENT_NEARBY_UNVERIFIED`): all remaining rows.
- **Lineage fallback note:** `n_lineages` inherits Stage B's frozen empty-string fallback (`101,095` genomes with `species_gtdb == ""` counted individually; `125` Empty Quarter `"s__"` genomes collapsed into one literal lineage).

## 2. Exact Row Counts by Arm and Tier (Distinct Families in Parentheses)

| Arm | `tier1` rows (fams) | `tier2` rows (fams) | `unverified` rows | Total rows |
|---|---:|---:|---:|---:|
| `real` | `1,302` (`1,245`) | `5,879` (`5,469`) | `275,924` | `283,105` |
| `upstream_gene` | `533` (`521`) | `5,539` (`5,076`) | `205,543` | `211,615` |
| `far_gene` | `464` (`456`) | `6,488` (`5,613`) | `355,083` | `362,035` |
| `shuffled_genome` | `0` (`0`) | `0` (`0`) | `73` | `73` |
| `reversed_upstream` | `0` (`0`) | `0` (`0`) | `75` | `75` |

## 3. Pre-Registered Interval-Only Validation & Failure Criteria (No Fixed Pass Marks)
The scorer will evaluate `c1_riboswitch_tiers.parquet` **once** on a fresh hidden key built from families/proteins excluded from Stage B's first family-level evaluation, using exact two-sided `95%` Clopper-Pearson confidence intervals on `(family, ligand-class)` pair right-rates (no fixed accuracy floors or fixed percentage-point margins).

1. **Per-tier validation rule (applied identically to `tier1` and `tier2` independently):**
   - **Minimum sample size:** If `real` has **fewer than `20` scorable `(family, ligand-class)` pairs** in that tier on the fresh key, that tier is **inconclusive** and treated as **unvalidated** (demoted to `"element nearby, unverified"` with `default_display = false`).
   - **Strict control-and-chance dominance by `95%` exact intervals:** A tier **PASSES** ONLY if the lower bound of the `95%` exact CI for `real` is **strictly above** (wholly non-overlapping with):
     1. the upper bound of the `95%` exact CI for `upstream_gene` in the same tier, **AND**
     2. the upper bound of the `95%` exact CI for `far_gene` in the same tier, **AND**
     3. the upper bound of the `95%` exact CI (or exact value) of the chance baseline on that tier.
     If the `real` `95%` exact CI fails to sit wholly above **any one** of these three baselines (`upstream_gene`, `far_gene`, or chance), that tier **FAILS** and is demoted to `"element nearby, unverified"` (`default_display = false`).
   - **Small-sample control rule (`< 20` scorable pairs in a positional control):**
     - If a positional control has `1 <= n < 20` scorable pairs in that tier, its exact `95%` Clopper-Pearson CI is still computed and used in the same strict non-overlap check (which is conservative because the smaller-`n` CI is wider).
     - If **one** positional control has `n == 0` scorable pairs in that tier, that control is reported as unscorable and the tier must still wholly beat the **other** positional control's `95%` CI AND the chance baseline, with the missing control explicitly disclosed in `RELEASE_NOTES.md`.
     - If **both** `upstream_gene` and `far_gene` have `n == 0` scorable pairs in that tier, the positional-control test cannot be performed and the tier is treated as **inconclusive / unvalidated** (`default_display = false`).
2. **Tier ordering & display merging (no failure from noisy point-estimate inversion):**
   - A noisy point-estimate inversion between `tier1` and `tier2` does **not** fail `tier2`.
   - If **both** `tier1` and `tier2` pass Criterion 1:
     - Display `tier1` and `tier2` as two distinct confidence labels ONLY if `tier2`'s `95%` exact CI sits wholly below `tier1`'s `95%` exact CI (i.e., `tier1` lower > `tier2` upper).
     - Otherwise (if `tier2` is not separated below `tier1` by `95%` exact intervals), display both passing tiers under **one combined verified display label** (while preserving the raw `tier1`/`tier2` column values unchanged).
   - If only one of `tier1` or `tier2` passes Criterion 1, only the passing tier receives a verified display label (`default_display = true`), and the failing/inconclusive tier is demoted to `"element nearby, unverified"` (`default_display = false`).
3. **`unverified`:** Always labelled `"element nearby, unverified"` (`default_display = false`), never displayed as a supported substrate call, regardless of fresh score.
4. **Stage C binding rule:** Only `arm == "real"` tiers passing Criterion 1 on the fresh key receive verified confidence display labels (`default_display = true`) in GSPA v9.6 `v96_layerB_riboswitch_207k.parquet`.
"""
    p_prereg.write_text(prereg_text)
    got_prereg_sha = sha256_file(p_prereg)

    # 3. Write MOVED_TO.txt at the old scratch folder (item 6 / Robert's scratch-move rule)
    old_seq_dir = SCRATCH_V96 / "work/stage_c_c1_seqs"
    old_seq_dir.mkdir(parents=True, exist_ok=True)
    moved_txt = old_seq_dir / "MOVED_TO.txt"
    moved_txt.write_text(
        f"Moved SHA-256-verified to {C1_DIR}/c1_riboswitch_4e2_member_seqs.parquet (sha256 {got_seqs_sha}) on 2026-12-10 (job 16566524).\n"
    )

    # 4. Pack all finished v96_c1_* logs (excluding any currently-running freeze job log if named v96_c1_frz)
    LOGS_DST_DIR.mkdir(parents=True, exist_ok=True)
    log_files = sorted(
        p for p in LOGS_SRC.glob("v96_c1_*")
        if p.is_file() and "v96_c1_frz_" not in p.name
    )
    log_tar = LOGS_DST_DIR / "logs_c1_riboswitch_tiers.tar.gz"
    packed_logs = []
    if log_files:
        with tarfile.open(log_tar, "w:gz") as tf:
            for lf in log_files:
                tf.add(lf, arcname=lf.name)
                packed_logs.append(lf.name)
        # Verify archive readability before removing loose logs
        with tarfile.open(log_tar, "r:gz") as tf:
            names_in_tar = sorted(m.name for m in tf.getmembers() if m.isfile())
            assert names_in_tar == sorted(packed_logs), "Log archive verification failed!"
        for lf in log_files:
            lf.unlink()
    log_tar_sha = sha256_file(log_tar) if log_tar.exists() else ""

    # 5. Build FROZEN.json listing ALL FIVE files with exact byte sizes, row counts, and SHA-256 checksums (item 5)
    files_meta = {
        p_tiers.name: {
            "bytes": p_tiers.stat().st_size,
            "row_count": pq.read_metadata(p_tiers).num_rows,
            "sha256": got_tiers_sha,
        },
        p_prereg.name: {
            "bytes": p_prereg.stat().st_size,
            "sha256": got_prereg_sha,
            "note": "Updated per c_c1_riboswitch_tiers GO-WITH-CHANGES items 1-4 before freezing; tier & sequence parquets untouched.",
        },
        p_tiers_aud.name: {
            "bytes": p_tiers_aud.stat().st_size,
            "sha256": sha256_file(p_tiers_aud),
            "note": "Original build audit from job 16566160 (2,855 bytes; predates PRE_REGISTRATION.md text update per checkpoint).",
        },
        p_seqs.name: {
            "bytes": p_seqs.stat().st_size,
            "row_count": pq.read_metadata(p_seqs).num_rows,
            "n_unique_families": seqs_aud["n_covered_fams"],
            "sha256": got_seqs_sha,
        },
        p_seqs_aud.name: {
            "bytes": p_seqs_aud.stat().st_size,
            "sha256": sha256_file(p_seqs_aud),
        },
    }

    frozen_doc = {
        "step": "stage_c_step_c1_riboswitch_tiers",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "c_c1_riboswitch_tiers",
        "checkpoint_verdict": "GO-WITH-CHANGES",
        "checkpoint_changes_applied": [
            "1. Removed all fixed pass marks (0.40/0.25 floors and +0.15/+0.10 margins) from PRE_REGISTRATION.md; interval-only 95% exact Clopper-Pearson comparison against controls and chance (keeping n<20 inconclusive rule).",
            "2. Made control dominance unambiguous: real must wholly beat EACH positional control (upstream_gene AND far_gene) AND chance; specified exact rules for 1<=n<20 and n==0 control pairs.",
            "3. Replaced point-estimate inversion failure rule with interval-based tier merging: if both tiers pass controls and tier2 is not wholly below tier1 by 95% CIs, both show under one combined verified label.",
            "4. Stated explicitly in PRE_REGISTRATION.md that scoring unit is (family, ligand-class) pair and only arm=='real' can become catalog statements.",
            "5. Listed all 5 files with exact byte sizes, row counts, and SHA-256 checksums, plus all git commits and full 0.350 workq node-hour compute including cancelled run 16566277.",
            "6. Corrected c1_riboswitch_tiers_audit.json size (2,855 B), wrote MOVED_TO.txt at scratch work/stage_c_c1_seqs/, and packed loose v96_c1_* logs into logs_c1_riboswitch_tiers.tar.gz.",
        ],
        "storage_location": str(C1_DIR),
        "source_table": str(SRC_4E2_PQ),
        "source_table_sha256": SRC_4E2_SHA,
        "zero_rule_or_threshold_changes_from_stage_b": True,
        "first_gene_median_rank_cutoff": tiers_aud["first_gene_median_rank_cutoff"],
        "tier_definition": tiers_aud["tier_definition"],
        "counts_by_arm_and_tier": tiers_aud["counts_by_arm_and_tier"],
        "member_sequences_summary": {
            "n_target_fams": seqs_aud["n_target_fams"],
            "n_covered_fams": seqs_aud["n_covered_fams"],
            "n_missing_fams": seqs_aud["n_missing_fams"],
            "n_total_sequence_rows": seqs_aud["n_total_sequence_rows"],
            "members_per_family_distribution": seqs_aud["members_per_family_distribution"],
        },
        "git_commits": {
            "tier_build": "2bd66705",
            "member_seqs_initial": "fc0f92b5",
            "member_seqs_t2_fix": "f2a01e90",
            "freeze_script": args.freeze_commit,
        },
        "compute_accounting": {
            "workq_jobs": {
                "16566277_cancelled_initial_seqs": {"elapsed_sec": 620, "state": "CANCELLED"},
                "16566518_fixed_member_seqs": {"elapsed_sec": 640, "state": "COMPLETED"},
            },
            "workq_total_seconds": 1260,
            "workq_total_node_hours": 0.350,
            "dtn_jobs": {
                "16566160_build_tiers": {"elapsed_sec": 27, "state": "COMPLETED"},
                "16566267_seq_probe": {"elapsed_sec": 9, "state": "COMPLETED"},
                "16566524_move_seqs": {"elapsed_sec": 9, "state": "COMPLETED"},
            },
            "dtn_total_seconds_prior_to_freeze": 45,
        },
        "packed_logs_archive": {
            "path": str(log_tar),
            "n_files": len(packed_logs),
            "sha256": log_tar_sha,
        },
        "files": files_meta,
    }
    fp = C1_DIR / "FROZEN.json"
    fp.write_text(json.dumps(frozen_doc, indent=2) + "\n")

    # Post-write bit-for-bit verification of every listed file
    for fname, finfo in frozen_doc["files"].items():
        assert sha256_file(C1_DIR / fname) == finfo["sha256"], f"Post-write verify failed for {fname}"

    print(json.dumps({
        "status": "FROZEN",
        "frozen_json": str(fp),
        "frozen_json_sha256": sha256_file(fp),
        "packed_logs": frozen_doc["packed_logs_archive"],
        "files": files_meta,
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
