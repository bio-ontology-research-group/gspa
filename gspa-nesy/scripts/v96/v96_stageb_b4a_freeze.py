#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4A — Freeze script applying all 7 required changes from c_b4a_systems/verdict.md.

Copies stage_b_b4a_systems_v2/ artifacts BIT-FOR-BIT IDENTICAL to stage_b_predictions/b4a_systems/,
verifies exact reviewed SHA-256s, and writes FROZEN.json documenting all 7 verdict changes.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import time
from pathlib import Path

ROOT = Path("/scratch/project/k10018/gspa-v3")
SRC_DIR = ROOT / "gspa-v9.6/work/stage_b_b4a_systems_v2"
FREEZE_DIR = ROOT / "gspa-v9.6/stage_b_predictions/b4a_systems"

EXPECTED_SHA = {
    "b4a_systems_neighbourhood.parquet": "2e0b60b8e095a15cef17f8903dc8b2e63bbe61eee8a242509cb86a56f593a7fe",
    "b4a_systems_calibrator.json": "2e51596182c7516437bf6963536ab7db312d8393d9e19a2f3c6f9c237d10a1bf",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    FREEZE_DIR.mkdir(parents=True, exist_ok=True)
    files_meta = {}
    for fname in (
        "b4a_systems_neighbourhood.parquet",
        "b4a_systems_calibrator.json",
        "b4a_systems_audit.json",
    ):
        src = SRC_DIR / fname
        dst = FREEZE_DIR / fname
        shutil.copy2(src, dst)
        sh = sha256_file(dst)
        if fname in EXPECTED_SHA:
            assert sh == EXPECTED_SHA[fname], f"SHA mismatch for {fname}: {sh} != {EXPECTED_SHA[fname]}"
        files_meta[fname] = {"path": str(dst), "bytes": dst.stat().st_size, "sha256": sh}

    cal_data = json.loads((FREEZE_DIR / "b4a_systems_calibrator.json").read_text())

    frozen = {
        "step": "stage_b_step4a_systems_neighbourhood",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "c_b4a_systems",
        "checkpoint_verdict": "GO-WITH-CHANGES",
        "frozen_source_run": "v2 (git 0f78b563, job 16550897, work/stage_b_b4a_systems_v2/)",
        "required_changes_applied": {
            "change_1_all_four_runs_disclosed": (
                "Four runs were executed on dev before freezing: v1 (job 16550728, commit c0c92043, initial PADLOC regex missing __ and trailing _digits), "
                "v2 (job 16550897, commit 0f78b563, fixed PADLOC __ / _digits / fallback normalization -> dev_vocab match 4,802/4,811), "
                "v3 (job 16550961, commit 31ee7dd8, attempted adding v72_specialist_defense_and_expert detail col -> 0 extra dev_vocab matches), "
                "v4 (job 16550967, commit a331a8b0, attempted system_or_target col -> 0 extra dev_vocab matches). "
                "v2 is the frozen table (preserved bit-for-bit identical to reviewed SHA-256s) because v3/v4 added no extra vocabulary matches and left dev CV virtually unchanged."
            ),
            "change_2_plan_departures": (
                "Departures from the plan's systems pilot: (a) no phylogeny correction; (b) no shuffled-contig or in-operon decoy controls "
                "(replaced by the scorer's shuffled_operon_edges and random_neighbour arms per FORMAT_systems.md); (c) typed statements only — "
                "no GO table and therefore no paired comparison against v9.5.1; (d) n_lineages column holds v93_16p7m_fam_vocab.n_genomes_total "
                "(a genome count, not a lineage/species count)."
            ),
            "change_3_dev_label_coverage": (
                "Of 5,102 dev families, 4,945 appear in v81_canon_amr_def_master.parquet (157 are Bakta_Expert hits absent from that table); "
                "additionally ~132 canonical dev families were removed from anchor_strict because they appear as banned (sealed/decoy) in one of the "
                "other three target lists (targets_pilot2, targets_stageB, targets_b3), not because the label parser failed. Those ~132 count as misses in our dev CV numbers."
            ),
            "change_4_no_seq_sim_filter_same_label_vs_coocc": (
                "No sequence-similarity filter was applied between a target family and its operon anchor neighbours; direct same-label calls "
                "(evidence_source='OPERON_SYS_DIRECT_AND_TRANS', 1,221/1,702 dev top calls at 0.50) can reflect split genes or tandem copies. "
                "Score request explicitly asks the scorer to report same-label calls (OPERON_SYS_DIRECT_AND_TRANS) and cross-subunit co-occurrence-only calls "
                "(OPERON_SYS_COOPERON_TRANS) separately, as well as split by database."
            ),
            "change_5_exact_banlist_wording": (
                "DuckDB scans the full master hit tables (v81_canon_amr_def_master.parquet and v81_p_novel_profile_hmm_master.parquet), "
                "including rows for banned families, and removes all 115,902 banned families via anti-join before building anchors, transitions, or outputs. "
                "Zero banned-family information enters the anchors, transitions, or emitted rows (0/115,902 leaks verified)."
            ),
            "change_6_random_neighbour_counts": (
                "Sealed call counts of random_neighbour (1,274 vs 1,262 for real) are near-equal by construction because random_neighbour permutes real "
                "neighbourhoods within the sealed part; it tests target-to-neighbourhood alignment (detection on hidden system families vs decoys and exact type), "
                "not raw call volume, and cannot test detection on dev where every donor is a system family."
            ),
            "change_7_compute_cost_all_runs": (
                "All Step 4A runs + helper diagnostics (jobs 16550536 FAILED 1s, 16550728 v1 42s, 16550796 dev_diag 1s, 16550897 v2 42s, "
                "16550961 v3 34s, 16550967 v4 34s, plus this freeze job) total ~160s (~0.045 Shaheen node-hr)."
            ),
        },
        "calibrator_embedded": cal_data,
        "files": files_meta,
    }
    fp = FREEZE_DIR / "FROZEN.json"
    fp.write_text(json.dumps(frozen, indent=2) + "\n")
    print(f"FROZEN Step 4A at {fp} (SHA256={sha256_file(fp)})", flush=True)


if __name__ == "__main__":
    main()
