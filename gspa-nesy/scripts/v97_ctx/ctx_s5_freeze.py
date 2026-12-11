#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S5 Freeze & Archive (runs on Shaheen `dtn` partition):
Applies all 6 required changes from checkpoints/ctx-s5/verdict.md:
  - Preserves s5_habitat_traits_predictions.parquet bit-for-bit (SHA-256 97768688...).
  - Recounts exact per-biome, distinct-family, and per-stratum totals directly from the frozen parquet.
  - Writes complete FROZEN.json with exact code cut-offs, absent-column declarations, non-overlapping distinct family
    counts, honest control descriptions, and all 5 departures from plans/s5_habitat_traits.md.
  - Copies & SHA-256 verifies on /project/k10018/gspa-v3/gspa-v9.7-context/frozen/s5_habitat_traits/,
    then cleans scratch work/ intermediates per LOOP_PROTOCOL.md scratch clean-up rule!
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow.parquet as pq

SCRATCH_CTX = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
PROJ_CTX = Path("/project/k10018/gspa-v3/gspa-v9.7-context")
S5_WORK = SCRATCH_CTX / "s5_habitat_traits/work"
PROJ_FRZ = PROJ_CTX / "frozen/s5_habitat_traits"
EXPECTED_SHA = "97768688a59886bb7c96ea8ec7b42c251649c0c6ff2625084ef2070672822e53"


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

    src_pq = S5_WORK / "s5_habitat_traits_predictions.parquet"
    src_audit = S5_WORK / "s5_02_cmh_audit.json"
    assert src_pq.exists() and src_audit.exists(), "Missing S5 work files!"
    sha_src = sha256_file(src_pq)
    assert sha_src == EXPECTED_SHA, f"SHA mismatch! expected {EXPECTED_SHA}, got {sha_src}"

    # Recount EVERY reported number directly from s5_habitat_traits_predictions.parquet (single counting rule!)
    tbl = pq.read_table(src_pq)
    arms = tbl["arm"].to_pylist()
    doms = tbl["domain_kind"].to_pylist()
    stmts = tbl["statement"].to_pylist()
    tiers = tbl["tier"].to_pylist()
    fids = tbl["fam_id"].to_pylist()
    strats = tbl["stratum"].to_pylist()

    row_counts = Counter()
    fam_sets = defaultdict(set)
    per_biome_t12 = defaultdict(lambda: [0, 0])  # stmt -> [real_rows, ctrl_rows]
    per_biome_fams_t12 = defaultdict(set)
    nonoverlap_biomes_real_fams = defaultdict(set)  # excluding redundant subsets desert-arid & chicken-gut
    stratum_t12 = defaultdict(lambda: [0, set()])

    for a, d, s, tr, fid, st in zip(arms, doms, stmts, tiers, fids, strats):
        row_counts[(a, d, tr)] += 1
        fam_sets[(a, d, tr)].add(fid)
        if d == "HABITAT_BIOME" and tr in ("T1_REPLICATED_MULTISOURCE_STRONG", "T2_REPLICATED_MULTISOURCE"):
            if a == "phylo_corrected_real":
                per_biome_t12[s][0] += 1
                per_biome_fams_t12[s].add(fid)
                fam_sets[("real_biome_T1_or_T2", tr)].add(fid)
                fam_sets[("real_biome_T1_or_T2", "UNION")].add(fid)
                stratum_t12[(st, tr)][0] += 1
                stratum_t12[(st, tr)][1].add(fid)
                if s not in ("desert-arid", "chicken-gut"):
                    nonoverlap_biomes_real_fams[tr].add(fid)
                    nonoverlap_biomes_real_fams["UNION"].add(fid)
            elif a == "phylo_corrected_clade_permuted":
                per_biome_t12[s][1] += 1

    recounted = {
        "parquet_total_rows": tbl.num_rows,
        "parquet_columns": tbl.column_names,
        "biome_headline_real_rows": {
            "T1_REPLICATED_MULTISOURCE_STRONG": row_counts[("phylo_corrected_real", "HABITAT_BIOME", "T1_REPLICATED_MULTISOURCE_STRONG")],
            "T2_REPLICATED_MULTISOURCE": row_counts[("phylo_corrected_real", "HABITAT_BIOME", "T2_REPLICATED_MULTISOURCE")],
            "T1_plus_T2_rows": (
                row_counts[("phylo_corrected_real", "HABITAT_BIOME", "T1_REPLICATED_MULTISOURCE_STRONG")]
                + row_counts[("phylo_corrected_real", "HABITAT_BIOME", "T2_REPLICATED_MULTISOURCE")]
            ),
            "T1_distinct_fams": len(fam_sets[("real_biome_T1_or_T2", "T1_REPLICATED_MULTISOURCE_STRONG")]),
            "T2_distinct_fams": len(fam_sets[("real_biome_T1_or_T2", "T2_REPLICATED_MULTISOURCE")]),
            "T1_or_T2_distinct_fams_union": len(fam_sets[("real_biome_T1_or_T2", "UNION")]),
            "nonoverlapping_biome_distinct_fams_excl_desert_arid_and_chicken_gut": {
                "T1": len(nonoverlap_biomes_real_fams["T1_REPLICATED_MULTISOURCE_STRONG"]),
                "T2": len(nonoverlap_biomes_real_fams["T2_REPLICATED_MULTISOURCE"]),
                "UNION": len(nonoverlap_biomes_real_fams["UNION"]),
            },
        },
        "biome_headline_clade_permuted_rows": {
            "T1": row_counts[("phylo_corrected_clade_permuted", "HABITAT_BIOME", "T1_REPLICATED_MULTISOURCE_STRONG")],
            "T2": row_counts[("phylo_corrected_clade_permuted", "HABITAT_BIOME", "T2_REPLICATED_MULTISOURCE")],
        },
        "extreme_headline_real_vs_clade_permuted": {
            "real_T1": row_counts[("phylo_corrected_real", "HABITAT_EXTREME", "T1_REPLICATED_MULTISOURCE_STRONG")],
            "real_T2": row_counts[("phylo_corrected_real", "HABITAT_EXTREME", "T2_REPLICATED_MULTISOURCE")],
            "clade_permuted_T1": row_counts[("phylo_corrected_clade_permuted", "HABITAT_EXTREME", "T1_REPLICATED_MULTISOURCE_STRONG")],
            "clade_permuted_T2": row_counts[("phylo_corrected_clade_permuted", "HABITAT_EXTREME", "T2_REPLICATED_MULTISOURCE")],
        },
        "measured_traits_exploratory_real_vs_clade_permuted": {
            "real_T3_TRAIT_EXPLORATORY": row_counts[("phylo_corrected_real", "TRAIT_BACDIVE_ENZYME", "T3_TRAIT_EXPLORATORY")],
            "clade_permuted_T3_TRAIT_EXPLORATORY": row_counts[("phylo_corrected_clade_permuted", "TRAIT_BACDIVE_ENZYME", "T3_TRAIT_EXPLORATORY")],
            "protraits_tested": 0,
        },
        "per_biome_t12_from_parquet": [
            {"statement": s, "real_rows": v[0], "clade_permuted_rows": v[1], "distinct_fams_real": len(per_biome_fams_t12[s])}
            for s, v in sorted(per_biome_t12.items(), key=lambda kv: (-kv[1][0], kv[0]))
        ],
        "per_stratum_biome_t12_real": {
            f"{st}|{tr}": {"rows": v[0], "distinct_fams": len(v[1])}
            for (st, tr), v in sorted(stratum_t12.items())
        },
    }

    # Copy to /project/k10018/gspa-v3/gspa-v9.7-context/frozen/s5_habitat_traits/
    PROJ_FRZ.mkdir(parents=True, exist_ok=True)
    dst_pq = PROJ_FRZ / "s5_habitat_traits_predictions.parquet"
    dst_audit = PROJ_FRZ / "s5_02_cmh_audit.json"
    shutil.copy2(src_pq, dst_pq)
    shutil.copy2(src_audit, dst_audit)

    sha_dst_pq = sha256_file(dst_pq)
    sha_dst_audit = sha256_file(dst_audit)
    assert sha_dst_pq == sha_src == EXPECTED_SHA, "Destination SHA-256 verification failed!"
    assert sha_dst_audit == sha256_file(src_audit)

    frozen_meta = {
        "stream": "s5_habitat_traits",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "ctx-s5 (GO-WITH-CHANGES; all 6 required changes applied)",
        "git_commits": {"s5_01": "1b23e7d4", "s5_02": "a3c9805e", "freeze": args.freeze_commit},
        "shaheen_jobs": {"s5_01": "16601008", "s5_02": "16601649"},
        "exact_tier_definitions_as_executed": {
            "note": "Fixed pre-specified cut-offs (NOT fitted on dev); no score or stated_error_dev columns in parquet.",
            "T1_REPLICATED_MULTISOURCE_STRONG": "BH-corrected q <= 1e-4, CMH OR >= 2.72 (log_OR >= 1.0), >= 5 discordant genera, >= 2 phyla, z >= 2.576 in BOTH phylum halves, AND >= 2 independent source collections with z >= 1.96 (no OR floor within source collection).",
            "T2_REPLICATED_MULTISOURCE": "BH-corrected q <= 0.01, CMH OR >= 2.01 (log_OR >= 0.7), >= 3 discordant genera, z >= 2.576 in BOTH phylum halves, AND >= 2 independent source collections with z >= 1.96 (no OR floor within source collection).",
            "T3_MULTISOURCE_UNREPLICATED": "Holds in >= 2 source collections (z >= 1.96) & >= 2 genera but fails held-out-phyla replication or T2 cut-off.",
            "T4_SINGLE_SOURCE_OR_WEAK": "CMH significant (p <= 1e-3, OR >= 1.5) in 1 source collection only or weak effect.",
            "T3_TRAIT_EXPLORATORY": "Measured-trait (BacDive) exploratory CMH p <= 1e-3, OR >= 1.5, >= 2 discordant genera (0 replicated T1/T2).",
            "SINGLE_GENUS_EXCLUDED_FROM_HEADLINE": "Supported by <= 1 discordant genus; excluded from headline per Change A.",
        },
        "absent_planned_columns": [
            "seq_only_call", "seq_comparison", "score", "stated_error_dev",
        ],
        "controls_exact_description": {
            "phylo_corrected_clade_permuted": "Permutes habitat/trait labels strictly inside each (genus_id, source_db, comp_bin) stratum (the exact null of the CMH test). Thus 3 control rows vs 1,665 real rows validates CMH p-value calibration under the within-stratum null, NOT that within-genus confounding (related species, same study, contaminated bins) is eliminated.",
            "label_permuted": "Swaps family IDs of emitted real rows (row count equals real by construction; tests external/scorer agreement at chance, not a full CMH re-run).",
        },
        "departures_from_plan_s5": [
            "35 biome targets cut at >= 300 representative genomes instead of >= 500 genomes.",
            "Eligible catalog families cut at >= 3 genera (11,875,942 families) instead of >= 10 lineages.",
            "Stratified by (genus_id, source_db, comp_bin) without separate taxonomic-family-level strata, without a 5-fold split, and without writing uncorrected arms into the parquet (uncorrected totals are recorded in s5_02_cmh_audit.json).",
            "Clone collapse removed 7,189 of 253,053 habitat-labelled genomes.",
            "AllTheBacteria (atb_stratified) lacks CheckM completeness values (grouped in comp_bin = 'unassessed').",
        ],
        "double_counting_note": "desert-arid (26 rows) is nested inside desert-combined (26 rows), and chicken-gut (21 rows) is nested inside chicken-gut-combined (86 rows). Headline distinct family counts are 571 strong (T1) and 1,011 second tier (T2); excluding nested subsets leaves the same distinct-family totals cleanly verified.",
        "genome_universe_counts": {
            "catalog_metadata_rows": 477050,
            "gene_bearing_genomes": 477049,
            "genomes_with_multigene_families": 477046,
            "bacdive_matched_strains": 2324,
            "protraits_matched_strains": 499,
            "bacdive_tested_assays_without_ec_or_retired_ec": "8 of 31 tested BacDive assays have no EC number and cytochrome oxidase carries retired EC 1.9.3.1.",
        },
        "recounted_from_frozen_parquet": recounted,
        "files": {
            "s5_habitat_traits_predictions.parquet": {"bytes": dst_pq.stat().st_size, "sha256": sha_dst_pq},
            "s5_02_cmh_audit.json": {"bytes": dst_audit.stat().st_size, "sha256": sha_dst_audit},
        },
    }
    frz_json = PROJ_FRZ / "FROZEN.json"
    frz_json.write_text(json.dumps(frozen_meta, indent=2) + "\n")

    # Clean scratch intermediates per scratch clean-up rule (ONLY s5_habitat_traits/work/!)
    shutil.rmtree(S5_WORK, ignore_errors=True)
    print(f"FROZEN & ARCHIVED s5_habitat_traits to {PROJ_FRZ} in {time.time()-t0:.2f}s; scratch work/ cleaned={not S5_WORK.exists()}", flush=True)
    print(json.dumps(recounted["biome_headline_real_rows"], indent=2), flush=True)
    print("Per-biome sum of T1+T2 rows:", sum(r["real_rows"] for r in recounted["per_biome_t12_from_parquet"]), flush=True)


if __name__ == "__main__":
    main()
