#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S7 Freeze & Archive (runs on Shaheen `dtn` partition):
Archives BOTH frozen rule sets (`s7_rules_table_v1_combined.tsv`, `s7_rules_table_v2_split.tsv`),
`s7_apply_rules_to_predictions.py`, `s7_candidate_rules_provenance.md`, `test_s7_lineage_rules.py`,
`s7_catalog_flags.parquet` (SHA-256 verified), `s7_01_rules_audit.json`, `s7_02_catalog_audit.json`,
and complete `FROZEN.json` to `/project/k10018/gspa-v3/gspa-v9.7-context/frozen/s7_lineage_rules/`,
then cleans `/scratch/project/k10018/gspa-v3/gspa-v9.7-context/s7_lineage_rules/work/`.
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
S7_WORK = SCRATCH_CTX / "s7_lineage_rules/work"
PROJ_FRZ = PROJ_CTX / "frozen/s7_lineage_rules"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--script-dir", required=True)
    ap.add_argument("--freeze-commit", required=True)
    args = ap.parse_args()
    t0 = time.time()
    sdir = Path(args.script_dir)

    work_files = [
        S7_WORK / "s7_rules_table_v1_combined.tsv",
        S7_WORK / "s7_rules_table_v2_split.tsv",
        S7_WORK / "s7_catalog_flags.parquet",
        S7_WORK / "s7_01_rules_audit.json",
        S7_WORK / "s7_02_catalog_audit.json",
    ]
    code_files = [
        sdir / "s7_apply_rules_to_predictions.py",
        sdir / "s7_candidate_rules_provenance.md",
        sdir / "test_s7_lineage_rules.py",
    ]
    for p in work_files + code_files:
        assert p.exists(), f"Missing S7 file: {p}"

    aud02 = json.loads((S7_WORK / "s7_02_catalog_audit.json").read_text())
    assert sha256_file(S7_WORK / "s7_catalog_flags.parquet") == aud02["output_parquet"]["sha256"]

    PROJ_FRZ.mkdir(parents=True, exist_ok=True)
    copied = {}
    for src in work_files + code_files:
        dst = PROJ_FRZ / src.name
        shutil.copy2(src, dst)
        s_src = sha256_file(src)
        s_dst = sha256_file(dst)
        assert s_src == s_dst, f"SHA verification failed for {src.name}!"
        copied[src.name] = {"bytes": dst.stat().st_size, "sha256": s_dst}

    frozen_meta = {
        "stream": "s7_lineage_rules",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "ctx-s7-r2 (VERDICT: GO-WITH-CHANGES; all 6 required changes applied & confirmed)",
        "git_commits": {"v1_initial_disclosed": "a3c9805e", "r2_taxids_tests": "2070ff2f", "r2_final_6changes": "47bf1393", "freeze": args.freeze_commit},
        "initial_catalog_run_disclosed": "Job 16601650 (commit a3c9805e) ran v1_combined before splitting monoderm OM vs LPS; therefore BOTH v1_combined (7 rules / 56 rows) and v2_split (8 rules / 56 rows) are frozen as named arms for blind held-out evaluation by the scorer.",
        "untested_rules_on_catalog": [
            "TRAIT_ENDOSPORE_BACILLOTA_ONLY",
            "TRAIT_METHANOGENESIS_METHANOGEN_CLADES_ONLY",
            "OFFICIAL_ONLY_IN_TAXON_NCBITaxon_1117",
        ],
        "scorer_applicator_notes": {
            "aspect_encoding": "s7_apply_rules_to_predictions.py expects GO aspects encoded as MF / BP / CC (not molecular_function etc.), otherwise label_permuted is empty.",
            "ncbi_unclassified_bacteria": "In NCBI lineage mode, unclassified bacteria without Cyanobacteria or Bacillota ancestors are treated as non-Cyanobacteria and non-Bacillota.",
            "label_permuted_variance": "5-seed empirical frequency-matched label_permuted varies widely across seeds; use median across the 5 seeds.",
            "blindness": "Implementer NEVER opened, listed, or searched gspa-nesy/data/v921_holdout/; scorer runs s7_apply_rules_to_predictions.py once on v1_combined and once on v2_split.",
        },
        "remove_cutoff_090_vs_080_check": aud02["remove_cutoff_090_vs_080_check"],
        "dropped_single_genome_fams_per_table": aud02["dropped_single_genome_fams_per_table"],
        "bacillota_actinomycetota_cont_baseline": aud02["bacillota_actinomycetota_cont_baseline"],
        "files": copied,
    }
    (PROJ_FRZ / "FROZEN.json").write_text(json.dumps(frozen_meta, indent=2) + "\n")

    shutil.rmtree(S7_WORK, ignore_errors=True)
    print(f"FROZEN & ARCHIVED s7_lineage_rules to {PROJ_FRZ} in {time.time()-t0:.2f}s; scratch work/ cleaned={not S7_WORK.exists()}", flush=True)


if __name__ == "__main__":
    main()
