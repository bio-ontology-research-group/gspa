#!/usr/bin/env python3
"""GSPA v9.7 Context Round — Stream S2 Freeze & Archive (runs on Shaheen `dtn` partition):
Applies ALL 5 required changes & notes from checkpoints/ctx-s2/verdict.md (GO-WITH-CHANGES):
  - Archives per-stratum-calibrated s2_neighbours_process_predictions.parquet & s2_audit.json
    to /project/k10018/gspa-v3/gspa-v9.7-context/frozen/s2_neighbours_process/ with SHA-256 verification.
  - Recounts exact >=10-gene contig T1 real vs contig_scrambled counts & per-stratum T1/T2 reach directly
    from the frozen parquet, records ALL 5 required changes & 6 plan departures verbatim in FROZEN.json,
    and cleans ALL of s2_neighbours_process/work/ (including leftover temp directories & raw arm parquets)!
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

SCRATCH_CTX = Path("/scratch/project/k10018/gspa-v3/gspa-v9.7-context")
PROJ_CTX = Path("/project/k10018/gspa-v3/gspa-v9.7-context")
S2_WORK = SCRATCH_CTX / "s2_neighbours_process/work"
PROJ_FRZ = PROJ_CTX / "frozen/s2_neighbours_process"
DUCKDB = "/project/k10018/sw/bin/duckdb"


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

    src_pq = S2_WORK / "s2_neighbours_process_predictions.parquet"
    src_aud = S2_WORK / "s2_audit.json"
    assert src_pq.exists() and src_aud.exists(), "Missing S2 finalized outputs!"

    aud = json.loads(src_aud.read_text())
    sha_pq = sha256_file(src_pq)
    assert sha_pq == aud["output_parquet"]["sha256"], "SHA mismatch vs s2_audit.json!"

    # Recount T1/T2 per-stratum & >=10-gene contig check directly from the frozen parquet
    tmp = Path(f"/dev/shm/ctx_s2_frz_{os.getpid()}")
    tmp.mkdir(parents=True, exist_ok=True)
    try:
        t12_strat_tsv = tmp / "t12_strat.tsv"
        ge10_tsv = tmp / "ge10.tsv"
        sql = f"""
SET threads = 4;
SET memory_limit = '32GB';
COPY (
    SELECT arm, statement_kind, tier, stratum,
           COUNT(DISTINCT fam_id)::BIGINT AS n_top1_fams,
           MIN(stated_error_dev)::FLOAT AS min_serr,
           MAX(stated_error_dev)::FLOAT AS max_serr
    FROM read_parquet('{src_pq}')
    WHERE rank_for_fam = 1 AND tier IN ('T1_5PLUS_GE50PCT_GE3GEN', 'T2_4PLUS_GE35PCT_GE2GEN')
    GROUP BY 1, 2, 3, 4 ORDER BY 1, 2, 3, 4
) TO '{t12_strat_tsv}' (HEADER true, DELIMITER '\t');
COPY (
    SELECT arm, statement_kind, tier,
           COUNT(DISTINCT fam_id)::BIGINT AS n_top1_fams_ge3gen_ge10contig
    FROM read_parquet('{src_pq}')
    WHERE rank_for_fam = 1 AND tier = 'T1_5PLUS_GE50PCT_GE3GEN' AND n_genera_ge10contig >= 3
    GROUP BY 1, 2, 3 ORDER BY 1, 2, 3
) TO '{ge10_tsv}' (HEADER true, DELIMITER '\t');
"""
        subprocess.run([DUCKDB, ":memory:"], input=sql.encode(), check=True)
        t12_strat = list(csv.DictReader(open(t12_strat_tsv), delimiter="\t"))
        ge10_rows = list(csv.DictReader(open(ge10_tsv), delimiter="\t"))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    PROJ_FRZ.mkdir(parents=True, exist_ok=True)
    copied = {}
    for src in (src_pq, src_aud):
        dst = PROJ_FRZ / src.name
        shutil.copy2(src, dst)
        s_src = sha256_file(src)
        s_dst = sha256_file(dst)
        assert s_src == s_dst, f"SHA verification failed for {src.name}!"
        copied[src.name] = {"bytes": dst.stat().st_size, "sha256": s_dst}

    frozen_meta = {
        "stream": "s2_neighbours_process",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "ctx-s2 (VERDICT: GO-WITH-CHANGES; all 5 required changes + notes applied verbatim)",
        "git_commits": {"s2_arms": "03c57a1b", "s2_finalize_and_freeze": args.freeze_commit},
        "verdict_required_changes_applied": {
            "change_1_contig_scrambled_control_honesty": (
                "Removed premature 'pass both controls cleanly' and short-contig explanation. `contig_scrambled` "
                "(the within-contig control named in Rule 4) yields 35.2% of real KEGG T1 (37,126 / 105,564) and "
                "31.1% of real GO_BP T1 (190,498 / 612,517), and still yields ~35,698 / 103,652 KEGG T1 families "
                "even when requiring >= 3 genera on contigs of >= 10 genes, with dev accuracy matching real on T1. "
                "The Rule 4 pass/fail call for contig_scrambled is left to the scorer. By contrast, `genome_scrambled` "
                "(387 KEGG T1 [0.37%], 4,786 GO_BP T1 [0.78%]; dev accuracy 3-6% KEGG / 14-24% GO) and `label_permuted` "
                "(0 KEGG T1, 25,168 GO_BP T1; dev accuracy 1-6% KEGG / 13-21% GO) collapse cleanly."
            ),
            "change_2_per_stratum_stated_error_dev": (
                "Refitted `stated_error_dev` strictly per (statement_kind, stratum, tier) on dev_train (with pooled "
                "fallback only when dev_train n < 20), resolving the reviewer's catch that pooled GO_BP T1 error (0.279) "
                "understated error on stratum P (dev accuracy ~57% vs 74% F / 72% G). Exact per-stratum calibration "
                "(including `targets_ctx.tsv` dev breakdown) is stored in `s2_audit.json` (`tier_calibration_per_stratum_used_in_parquet`)."
            ),
            "change_3_dev_pool_composition_caption": (
                "82% of the dev pool (`dev_clean_all`) comes from earlier lists and is predominantly F and G, so "
                "pooled dev accuracy is not the expected rate on `targets_ctx.tsv` (which is 88% P). Report per-stratum "
                "rates (F, G, P) separately everywhere."
            ),
            "change_4_genera_definition_and_pair_entry": (
                "`n_genera >= 3` (or `>= 2`) means the maximum genus count over the agreeing neighbour pairs (MAX across "
                "supporting edges), NOT the number of genera in which all agreeing neighbours co-occur simultaneously. "
                "Additionally, an edge enters from `neighbour_graph_3arm_*` at `n_lineages >= 2` (2 species, which may "
                "belong to 1 genus), while tiers gate on `n_genera`."
            ),
            "change_5_complete_departures_from_plan_s2": [
                "Fixed genus-gated tiers (T1..T4 + SINGLE_GENUS) replace the plan's 'agreement bin x lineage stratum' grid.",
                "No separate reporting split by GO term specificity (information content >= 2 vs >= 4).",
                "Label permutation matched by genus-count decile only, not by neighbour-graph degree.",
                "Applied a 1.5x weight multiplier to same-operon (op60) pairs relative to w3_ss pairs.",
                "Added a one-neighbour KEGG module tier (`T4_SINGLE_NEIGHBOR_GE3GEN`, non-headline).",
                "Kept top 5 statements per (fam_id, arm, statement_kind).",
                "Added `genome_scrambled` 4th arm (Change B) and used `not_comparable_kegg_vs_go` for KEGG vs GO_BP.",
            ],
            "additional_notes_preserved": [
                "`contradicts` in `seq_comparison` compares only against the single top v9.5 GO_BP term, so `contradicts` is overstated and `confirms` is understated.",
                "GO_BP 'right' counts any ancestor term (IA >= 2.0) of the true label; the `label_permuted` floor (13-21%) belongs next to every GO_BP accuracy.",
                "Agreement with curated annotation is not experimental confirmation, and a blind-test rate measured on studied families is not the rate for unstudied ones.",
            ],
        },
        "recounted_t12_by_stratum": t12_strat,
        "recounted_t1_ge3gen_ge10contig": ge10_rows,
        "files": copied,
    }
    (PROJ_FRZ / "FROZEN.json").write_text(json.dumps(frozen_meta, indent=2) + "\n")

    # Clean ALL scratch S2 work/ files & leftover tmp dirs!
    shutil.rmtree(S2_WORK, ignore_errors=True)
    print(f"FROZEN & ARCHIVED s2_neighbours_process to {PROJ_FRZ} in {time.time()-t0:.2f}s; scratch work/ cleaned={not S2_WORK.exists()}", flush=True)
    print("GE10 contig T1 check:", ge10_rows, flush=True)


if __name__ == "__main__":
    main()
