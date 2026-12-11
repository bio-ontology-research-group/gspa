#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S4 Freeze & Archive (runs on Shaheen `dtn` partition):
Applies ALL 6 required changes & notes from checkpoints/ctx-s4/verdict.md (GO-WITH-CHANGES):
  - Archives UNCAPPED & DEDUPLICATED `s4_complex_pairs.parquet`, `s4_complex_subunits.parquet`,
    `s4_members_vs_sprot.parquet` (updated with uncapped E. coli banned+dev DIAMOND hits!),
    `s4_01_boltz_audit.json`, `s4_02_audit.json`, `s4_04_uncapped_audit.json`, and complete `FROZEN.json`
    to `/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s4_complex_subunits/` with SHA-256 verification.
  - Cleans `/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s4_complex_subunits/work/` per scratch clean-up rule!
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
S4_WORK = SCRATCH_CTX / "s4_complex_subunits/work"
PROJ_FRZ = PROJ_CTX / "frozen/s4_complex_subunits"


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
    t0 = time.time()

    work_files = [
        S4_WORK / "s4_complex_pairs.parquet",
        S4_WORK / "s4_complex_subunits.parquet",
        S4_WORK / "s4_members_vs_sprot.parquet",
        S4_WORK / "s4_01_boltz_audit.json",
        S4_WORK / "s4_02_audit.json",
        S4_WORK / "s4_04_uncapped_audit.json",
    ]
    for p in work_files:
        assert p.exists(), f"Missing S4 file: {p}"

    a4 = json.loads((S4_WORK / "s4_04_uncapped_audit.json").read_text())
    for name in ("s4_complex_pairs.parquet", "s4_complex_subunits.parquet", "s4_members_vs_sprot.parquet"):
        assert sha256_file(S4_WORK / name) == a4["outputs"][name]["sha256"], f"SHA mismatch on {name}!"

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
        "stream": "s4_complex_subunits",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "ctx-s4 (VERDICT: GO-WITH-CHANGES; all 6 required changes + notes applied verbatim)",
        "git_commits": {
            "s4_01": "b89af190",
            "s4_02": "ceec6bc0",
            "s4_03_recount": "e751158f",
            "s4_04_uncapped_and_freeze": args.freeze_commit,
        },
        "verdict_required_changes_applied": {
            "change_1_uncapped_ecoli_ban_and_hit_table": {
                "summary": "Searched ALL 13.54M S4 pair+donor rep sequences with DIAMOND --sensitive --id 50 --max-target-seqs 0 (ZERO hit cap) against all 748 banned + 393 dev E. coli Complex Portal accessions, merged uncapped hits into s4_members_vs_sprot.parquet, rebuilt the complete uncapped banlist & s4_complex_subunits.parquet, and re-verified 0 banned donor leaks and 0 banned seq leaks!",
                "uncapped_stats": a4["uncapped_ecoli_search_summary"],
                "integrity_checks_uncapped": a4["integrity_checks_uncapped"],
            },
            "change_2_honest_combined_arm_decoy_baseline": {
                "note": "None of the 1,500 HARD_DECOY pairs has conserved tight spacing by construction (cannot fail Arm 3 spacing gate). Therefore 'real vs 0 decoy' is dropped; we report the combined arm's contact thresholds on the 1,500 HARD_DECOY pairs instead, and state explicitly that 6,072 of the 8,457 real Boltz pairs already carry conserved spacing because they were selected from operons.",
                "arm3_contact_thresholds_on_hard_decoys": a4["arm3_contact_thresholds_on_hard_decoys"],
            },
            "change_3_deduplicated_protset_dev_precision": {
                "note": "Recomputed dev precision, Wilson 95% CIs, and Laplace-smoothed stated_error_dev strictly on DEDUPLICATED distinct protein-set pairs `(frozenset(da), frozenset(db))` and updated stated_error_dev in both s4_complex_pairs.parquet and s4_complex_subunits.parquet.",
                "dev_eval_dedup_protsets": a4["dev_complex_portal_eval_dedup_protsets"],
            },
            "change_4_like_with_like_gap_gt50_comparison": "Removed '+36 to +41 points' cross-tier claim. The overlap tier (T1) has 0 rows in arm1_adj_gap_gt50_neg by construction; only T2 (<=10 nt, >=10 genera) compares like-with-like against arm1_adj_gap_gt50_neg T2 (both deduplicated protein-set and raw counts reported).",
            "change_5_kegg_keyword_modules_renamed_and_disclosed": "Renamed KEGG complex-subunit statements to `KEGG_COMPLEX_KEYWORD_MODULE` in `s4_complex_subunits.parquet` and disclosed as a departure from plan that these modules were selected by name keywords (dehydrogenase, reductase, oxidase, synthase, etc.), not restricted to verified physical complex nodes.",
            "change_6_exact_git_commit": "Corrected s4_02 commit SHA to `ceec6bc0` (replacing nonexistent `c3bf8f65`).",
            "additional_notes_preserved": [
                "Arm 1 T1/T2 pass scrambled controls strictly because of the `dir_consistency >= 0.90` gene-order filter (without it, scrambled overlap >=5 genera is 1.17M vs 1.75M real); tiers were chosen after observing that filter and T3/T4 (which fail scrambled-count controls) are excluded from headline.",
                "Arm 2 Boltz thresholds were chosen on the same 1,500 HARD_DECOY pairs that report the FPR, and HARD_DECOY has shallow paired MSAs (`n_paired_msa_median = 0` vs `5-7` real), making them easy negatives.",
                "Mandatory caption: small single-organism E. coli key, wide intervals, says little about non-E. coli complexes; agreement with curated annotation is not experimental confirmation.",
                "In `s4_complex_subunits.parquet`, non-exact matches when v9.5 has GO_CC are labelled `not_comparable_cc_vs_v95` (only `new` is counted as strict gain over v9.5 GO_CC).",
                "s4_members_vs_sprot.parquet covers representative sequences only (`member_id == fam_id`, 13,542,588/13,542,591 reps).",
            ],
        },
        "hard_decoy_provenance": "Extracted from gspa-v8.1/code/v81_boltz25k_builder.py lines 253-274 (random.Random(20261130) independent shuffle of pool_a & pool_b from LAW3/LAW5/DARK_X_DARK, fa != fb, zero family reuse, excluding all_op_pairs).",
        "files": copied,
    }
    (PROJ_FRZ / "FROZEN.json").write_text(json.dumps(frozen_meta, indent=2) + "\n")

    # Clean scratch work/ ONLY after verified /project archive!
    shutil.rmtree(S4_WORK, ignore_errors=True)
    print(f"FROZEN & ARCHIVED s4_complex_subunits to {PROJ_FRZ} in {time.time()-t0:.2f}s; scratch work/ cleaned={not S4_WORK.exists()}", flush=True)


if __name__ == "__main__":
    main()
