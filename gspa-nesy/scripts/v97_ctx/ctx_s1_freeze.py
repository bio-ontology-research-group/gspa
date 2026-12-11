#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S1 Freeze & Archive (runs on Shaheen `dtn` partition):
Archives `s1_partner_pairs.parquet`, `s1_function_calls.parquet`, `s1_02a_prep_audit.json`,
`s1_02_audit.json`, and complete `FROZEN.json` to
`/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s1_same_position/` with SHA-256 verification,
then cleans ALL of `/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s1_same_position/work/`
(including `dmnd_hits/`, `s1_all_cand_pairs.parquet`, `s1_foldseek_pair_hits.parquet`)!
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
S1_WORK = SCRATCH_CTX / "s1_same_position/work"
PROJ_FRZ = PROJ_CTX / "frozen/s1_same_position"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--freeze-commit", required=True)
    ap.add_argument("--verdict-summary", required=True)
    args = ap.parse_args()
    t0 = time.time()

    work_files = [
        S1_WORK / "s1_partner_pairs.parquet",
        S1_WORK / "s1_function_calls.parquet",
        S1_WORK / "s1_uncapped_sw_flips.parquet",
        S1_WORK / "s1_02a_prep_audit.json",
        S1_WORK / "s1_02_audit.json",
    ]
    for p in work_files:
        assert p.exists(), f"Missing S1 file: {p}"

    aud = json.loads((S1_WORK / "s1_02_audit.json").read_text())
    for name in ("s1_partner_pairs.parquet", "s1_function_calls.parquet", "s1_uncapped_sw_flips.parquet"):
        assert sha256_file(S1_WORK / name) == aud["outputs"][name]["sha256"], f"SHA mismatch on {name}!"
    assert int(aud["parquet_integrity_checks"]["banned_top_donor_leaks"]) == 0
    assert int(aud["parquet_integrity_checks"]["banned_seq_or_prof_leaks"]) == 0
    assert int(aud["parquet_integrity_checks"]["banned_pair_prof_leaks"]) == 0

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
        "stream": "s1_same_position",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": args.verdict_summary,
        "git_commits": {"s1_02c_build": "e7d46712", "s1_03_and_freeze": args.freeze_commit},
        "integrity_checks": aud["parquet_integrity_checks"],
        "change2_uncapped_sw_scope": aud["change2_uncapped_sw_scope"],
        "change2_uncapped_sw_flips_by_arm_and_old_tier": aud["change2_uncapped_sw_flips_by_arm_and_old_tier"],
        "homology_flag_breakdown": aud["homology_flag_breakdown"],
        "dev_tier_calibration_and_val_pooled": aud["dev_tier_calibration_and_val_pooled"],
        "dev_tier_calibration_per_stratum": aud["dev_tier_calibration_per_stratum_used_in_parquet"],
        "dev_val_by_annot_regime": aud["dev_val_by_annot_regime"],
        "dev_acc_by_arm_nonhom_ge2gen": aud["dev_acc_by_arm_nonhom_ge2gen"],
        "change1_dev_acc_by_arm_kind_tier_profile_split": aud["change1_dev_acc_by_arm_kind_tier_profile_split"],
        "change1_dev_acc_real_by_kind_stratum_tier_profile_split": aud["change1_dev_acc_real_by_kind_stratum_tier_profile_split"],
        "statements_per_target_family": aud["statements_per_target_family"],
        "verdict_changes_applied": {
            "change_1_profile_side_door": "Added shares_kofam_or_pfam_profile (NULL on banned targets) to both parquets; headline is shares_none; KO has no result outside shared-profile pairs; tiers/scores/thresholds unchanged.",
            "change_2_uncapped_sw": "Re-checked ALL non-homologous pairs across ALL arms and tiers using uncapped exact BLOSUM62 Smith-Waterman (mmseqs align -e 1e-3, ZERO hit cap); flipped pairs moved to HOMOLOGOUS_EXCLUDED_FROM_HEADLINE / HOMOLOGOUS_PARTNER_EXCLUDED_FROM_HEADLINE.",
            "change_3_rule4_controls": "GO_MF and TRANSPORTER_SUBSTRATE reported as 'no context signal shown' (contig_scrambled matches real; GO_MF shares_none ~ label_permuted; T1 contig_scrambled keeps ~20-33% of real counts).",
            "change_4_dev_train_vs_val": "Pooled dev explicitly labelled 'dev, fit and validation parts pooled' with dev_val reported beside it; tier rules were revised after dev_val had been seen (16605082 -> 16614776).",
            "change_5_departures": "Hand-set thresholds/score weights (not fitted on dev); top-25 neighbours/fam, hub cap 250, cosine >= 0.20, top-40 candidates/fam; operon exclusion 4 genes in code vs 5 in plan; actual cost recorded from sacct.",
            "change_6_conjecture_removed": "Removed unsupported speculation about interchangeable pathway/accessory neighbours.",
        },
        "mandatory_captions": [
            "Homologous partners (DIAMOND --ultra-sensitive -e 1e-3, uncapped exact BLOSUM62 SW -e 1e-3, OR Foldseek e <= 1e-3) are tagged HOMOLOGOUS_PARTNER_EXCLUDED_FROM_HEADLINE and strictly excluded from headline reach and accuracy.",
            "Headline rows are strictly shares_kofam_or_pfam_profile == False (shares_none); KO has no result outside shared-profile pairs.",
            "GO_MF and TRANSPORTER_SUBSTRATE show no context signal over scrambled/permuted controls.",
            "Single-genus pairs (n_genera_min <= 1) are tagged SINGLE_GENUS_EXCLUDED_FROM_HEADLINE and strictly excluded from headline.",
            "Strata E and R have no dev labels and carry NULL (uncalibrated) stated_error_dev.",
            "Agreement with curated annotation is not experimental confirmation, and a blind-test rate measured on studied families is not the rate for unstudied ones.",
        ],
        "files": copied,
    }
    (PROJ_FRZ / "FROZEN.json").write_text(json.dumps(frozen_meta, indent=2) + "\n")

    # Clean scratch work/ ONLY after verified /project archive!
    shutil.rmtree(S1_WORK, ignore_errors=True)
    print(f"FROZEN & ARCHIVED s1_same_position to {PROJ_FRZ} in {time.time()-t0:.2f}s; scratch work/ cleaned={not S1_WORK.exists()}", flush=True)


if __name__ == "__main__":
    main()
