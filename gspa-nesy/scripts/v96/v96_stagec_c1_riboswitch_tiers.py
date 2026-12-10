#!/usr/bin/env python3
"""GSPA v9.6 Stage C Step C1 — Freeze Post-Hoc Riboswitch Tiers for Independent Blind Test.

Reads frozen Stage B Step 4E-2 table (/project/k10018/gspa-v3/gspa-v9.6/stage_b_predictions/b4e2_riboswitch_207k/b4e2_layerB_riboswitch_207k.parquet),
verifies its exact SHA-256 (fe16af39...), determines & asserts the EXACT 'usually first gene' median_rank threshold
that reproduces the Stage B scorer's exact row counts (23,703 passing+first-gene, 7,181 >=10 lin, 1,302 Tier 1, 5,879 Tier 2),
and writes c1_riboswitch_tiers.parquet + c1_riboswitch_tiers_audit.json + PRE_REGISTRATION.md directly to
/project/k10018/gspa-v3/gspa-v9.6/stage_c_predictions/c1_riboswitch_tiers/ (ZERO scratch intermediates!).

Run with --freeze-meta-json <path> AFTER checkpoint c_c1_riboswitch_tiers passes to write FROZEN.json bit-for-bit verified.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from collections import Counter
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

PROJ_V96 = Path("/project/k10018/gspa-v3/gspa-v9.6")
SRC_4E2_PQ = PROJ_V96 / "stage_b_predictions/b4e2_riboswitch_207k/b4e2_layerB_riboswitch_207k.parquet"
SRC_4E2_SHA = "fe16af392c3c70f20e0f83d2a7977493f7f842603a438e6e97b92ed374170bbb"
OUT_DIR = PROJ_V96 / "stage_c_predictions/c1_riboswitch_tiers"

# Exact Stage B scorer counts from score_requests/b4e2_riboswitch_207k/result.md (MUST match with ZERO change!)
EXPECTED_REAL_TOTAL = 283105
EXPECTED_REAL_PASS_CONS = 63238
EXPECTED_REAL_FIRST_GENE_CONS = 23703
EXPECTED_REAL_TIER1 = 1302
EXPECTED_REAL_TIER2 = 5879
EXPECTED_REAL_UNVERIFIED = 275924
EXPECTED_ALL_ROWS = 856903


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--freeze-meta-json", default="", help="If set, verifies candidate files and writes FROZEN.json only.")
    args = ap.parse_args()
    t0 = time.time()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_pq = OUT_DIR / "c1_riboswitch_tiers.parquet"
    out_audit = OUT_DIR / "c1_riboswitch_tiers_audit.json"
    out_prereg = OUT_DIR / "PRE_REGISTRATION.md"

    if args.freeze_meta_json:
        # Freeze-only mode (after checkpoint passes): verify candidate files & write FROZEN.json
        assert out_pq.exists() and out_audit.exists() and out_prereg.exists(), "Missing candidate C1 files!"
        meta_extra = json.loads(Path(args.freeze_meta_json).read_text())
        audit_obj = json.loads(out_audit.read_text())
        exp_pq_sha = audit_obj["outputs"][out_pq.name]["sha256"]
        got_pq_sha = sha256_file(out_pq)
        assert got_pq_sha == exp_pq_sha, f"Parquet SHA changed since audit: {got_pq_sha} != {exp_pq_sha}"
        files_meta = {
            out_pq.name: {
                "bytes": out_pq.stat().st_size,
                "row_count": pq.read_metadata(out_pq).num_rows,
                "sha256": got_pq_sha,
            },
            out_audit.name: {
                "bytes": out_audit.stat().st_size,
                "sha256": sha256_file(out_audit),
            },
            out_prereg.name: {
                "bytes": out_prereg.stat().st_size,
                "sha256": sha256_file(out_prereg),
            },
        }
        frozen_doc = {
            "step": "stage_c_step_c1_riboswitch_tiers_prereg",
            "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "storage_location": str(OUT_DIR),
            "source_table": str(SRC_4E2_PQ),
            "source_table_sha256": SRC_4E2_SHA,
            "zero_rule_or_threshold_changes_from_stage_b": True,
            "first_gene_median_rank_cutoff": audit_obj["first_gene_median_rank_cutoff"],
            "tier_definition": audit_obj["tier_definition"],
            "counts_by_arm_and_tier": audit_obj["counts_by_arm_and_tier"],
            "files": files_meta,
            **meta_extra,
        }
        fp = OUT_DIR / "FROZEN.json"
        fp.write_text(json.dumps(frozen_doc, indent=2) + "\n")
        for fname, finfo in frozen_doc["files"].items():
            assert sha256_file(OUT_DIR / fname) == finfo["sha256"], f"Post-write verify failed: {fname}"
        print(json.dumps({
            "status": "FROZEN",
            "frozen_json": str(fp),
            "frozen_json_sha256": sha256_file(fp),
            "files": files_meta,
        }, indent=2), flush=True)
        return

    # Build mode: verify frozen 4E-2 table bit-for-bit first
    assert SRC_4E2_PQ.exists(), f"Missing {SRC_4E2_PQ}"
    got_src_sha = sha256_file(SRC_4E2_PQ)
    assert got_src_sha == SRC_4E2_SHA, f"Source 4E-2 SHA mismatch: {got_src_sha} != {SRC_4E2_SHA}"

    tbl = pq.read_table(SRC_4E2_PQ)
    assert tbl.num_rows == EXPECTED_ALL_ROWS, f"Unexpected row count: {tbl.num_rows}"
    assert "go_id" not in tbl.column_names, "Unexpected go_id column in 4E-2 table!"

    arms = tbl["arm"].to_pylist()
    pcons = tbl["passes_conservation_gate"].to_pylist()
    mrank = tbl["median_rank"].to_pylist()
    nlin = tbl["n_lineages"].to_pylist()

    # Probe exact median_rank cutoff reproducing Stage B scorer counts (23,703 / 1,302 / 5,879)
    probe_results = {}
    matched_cutoffs = []
    for cutoff in (1.0, 1.5, 2.0):
        c_fg = 0
        c_t1 = 0
        c_t2 = 0
        for a, pc, mr, nl in zip(arms, pcons, mrank, nlin):
            if a == "real" and pc and mr <= cutoff:
                c_fg += 1
                if nl >= 100:
                    c_t1 += 1
                elif nl >= 10:
                    c_t2 += 1
        probe_results[str(cutoff)] = {"first_gene_cons": c_fg, "tier1": c_t1, "tier2": c_t2}
        if c_fg == EXPECTED_REAL_FIRST_GENE_CONS and c_t1 == EXPECTED_REAL_TIER1 and c_t2 == EXPECTED_REAL_TIER2:
            matched_cutoffs.append(cutoff)

    print("median_rank cutoff probe on real arm:", json.dumps(probe_results), flush=True)
    assert len(matched_cutoffs) == 1, f"Expected exactly 1 matching median_rank cutoff, got {matched_cutoffs} from {probe_results}"
    cutoff = matched_cutoffs[0]

    # Verify control arm median_rank distributions for transparency
    arm_mrank_minmax: dict[str, list[float]] = {}
    for a, mr in zip(arms, mrank):
        if a not in arm_mrank_minmax:
            arm_mrank_minmax[a] = [mr, mr]
        else:
            if mr < arm_mrank_minmax[a][0]:
                arm_mrank_minmax[a][0] = mr
            if mr > arm_mrank_minmax[a][1]:
                arm_mrank_minmax[a][1] = mr

    # Assign tiers to ALL 856,903 rows across all 5 arms
    # For downstream-operon arms (real, shuffled_genome, reversed_upstream): first_gene_criterion_met = (median_rank <= cutoff).
    # For single-gene-per-locus positional controls (upstream_gene [median_rank==1.0], far_gene [median_rank==20.0]):
    #   each locus links exactly 1 control gene, so positional-control tiers use passes_conservation_gate + n_lineages
    #   (matching how Stage B scored upstream_gene and far_gene at >=100 lineages); median_rank_le_cutoff is also stored unmodified.
    tiers: list[str] = []
    labels: list[str] = []
    fg_met_col: list[bool] = []
    mr_le_col: list[bool] = []

    counts_by_arm_tier: dict[str, dict[str, int]] = {
        a: {"tier1": 0, "tier2": 0, "unverified": 0, "total": 0, "distinct_fams_tier1": 0, "distinct_fams_tier2": 0}
        for a in ("real", "upstream_gene", "far_gene", "shuffled_genome", "reversed_upstream")
    }
    fams_by_arm_tier: dict[tuple[str, str], set[str]] = {}
    fids = tbl["fam_id"].to_pylist()

    for fid, a, pc, mr, nl in zip(fids, arms, pcons, mrank, nlin):
        mr_le = bool(mr <= cutoff)
        fg_met = True if a in ("upstream_gene", "far_gene") else mr_le
        if pc and fg_met and nl >= 100:
            t = "tier1"
            lbl = "TIER1_HIGH_CONSERVATION_FIRST_GENE"
        elif pc and fg_met and nl >= 10:
            t = "tier2"
            lbl = "TIER2_MODERATE_CONSERVATION_FIRST_GENE"
        else:
            t = "unverified"
            lbl = "ELEMENT_NEARBY_UNVERIFIED"
        tiers.append(t)
        labels.append(lbl)
        fg_met_col.append(fg_met)
        mr_le_col.append(mr_le)
        counts_by_arm_tier[a][t] += 1
        counts_by_arm_tier[a]["total"] += 1
        if t in ("tier1", "tier2"):
            fams_by_arm_tier.setdefault((a, t), set()).add(fid)

    for a in counts_by_arm_tier:
        counts_by_arm_tier[a]["distinct_fams_tier1"] = len(fams_by_arm_tier.get((a, "tier1"), set()))
        counts_by_arm_tier[a]["distinct_fams_tier2"] = len(fams_by_arm_tier.get((a, "tier2"), set()))

    # Hard assertions against Stage B scorer numbers
    assert counts_by_arm_tier["real"]["total"] == EXPECTED_REAL_TOTAL
    assert counts_by_arm_tier["real"]["tier1"] == EXPECTED_REAL_TIER1
    assert counts_by_arm_tier["real"]["tier2"] == EXPECTED_REAL_TIER2
    assert counts_by_arm_tier["real"]["unverified"] == EXPECTED_REAL_UNVERIFIED

    # Append 4 tier columns cleanly without altering any of the 20 frozen 4E-2 columns
    out_tbl = (
        tbl
        .append_column("tier", pa.array(tiers, type=pa.string()))
        .append_column("display_label", pa.array(labels, type=pa.string()))
        .append_column("first_gene_criterion_met", pa.array(fg_met_col, type=pa.bool_()))
        .append_column("median_rank_le_cutoff", pa.array(mr_le_col, type=pa.bool_()))
    )
    pq.write_table(out_tbl, out_pq, compression="zstd")
    out_pq_sha = sha256_file(out_pq)

    # Write concise, falsifiable Pre-Registration Note
    def _row_md(arm_name: str) -> str:
        c = counts_by_arm_tier[arm_name]
        return f"| `{arm_name}` | `{c['tier1']:,}` (`{c['distinct_fams_tier1']:,}`) | `{c['tier2']:,}` (`{c['distinct_fams_tier2']:,}`) | `{c['unverified']:,}` | `{c['total']:,}` |"

    prereg_text = f"""# Pre-Registration Note: Independent Blind Test of Riboswitch & T-Box Tiers (`c1_riboswitch_tiers`)

- **Date (UTC):** {time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
- **Source table (unchanged):** `{SRC_4E2_PQ}` (SHA-256 `{SRC_4E2_SHA}`, `856,903` rows, `58` Rfam models across `207,342` DNA-backed genomes, `0` skips, NO `go_id`).
- **Frozen tiered table:** `{out_pq}` (`856,903` rows, `24` columns = all `20` frozen 4E-2 columns unchanged + `tier`, `display_label`, `first_gene_criterion_met`, `median_rank_le_cutoff`; SHA-256 `{out_pq_sha}`).
- **Zero tuning / zero threshold changes:** Exact post-hoc thresholds proposed after Stage B (`score_requests/b4e2_riboswitch_207k/result.md`), locked before seeing any score on the scorer's fresh hidden key.

## 1. Exact Frozen Tier Rule
- **Exact first-gene predicate:** `median_rank <= {cutoff}` on downstream-operon arms (`real`, `shuffled_genome`, `reversed_upstream`), which reproduces Stage B's exact counts (`23,703` `real` rows passing conservation + first gene; `1,302` Tier 1; `5,879` Tier 2; `275,924` unverified).
- **Control-arm handling:** `upstream_gene` (1 target gene/locus, `rank = -1`, `median_rank = 1.0` on all rows) and `far_gene` (1 target gene/locus, `rank = 20`, `median_rank = 20.0` on all rows) have no multi-gene operon rank decay; their `tier1`/`tier2` assignment uses `passes_conservation_gate` and `n_lineages` (`first_gene_criterion_met = True`) so both positional controls are scored head-to-head against `real` Tier 1 and Tier 2 (matching Stage B's control comparison at `>= 100` lineages). The unmodified `median_rank_le_cutoff` column is also stored for full auditability.
- **Tier definitions:**
  - **`tier1`** (`TIER1_HIGH_CONSERVATION_FIRST_GENE`): `passes_conservation_gate == True` AND `first_gene_criterion_met == True` AND `n_lineages >= 100`.
  - **`tier2`** (`TIER2_MODERATE_CONSERVATION_FIRST_GENE`): `passes_conservation_gate == True` AND `first_gene_criterion_met == True` AND `10 <= n_lineages <= 99`.
  - **`unverified`** (`ELEMENT_NEARBY_UNVERIFIED`): all remaining rows (including all rows failing `passes_conservation_gate`, all `n_lineages < 10`, and all downstream rows with `median_rank > {cutoff}`).
- **Note on statements vs controls & lineage fallback:** Only `arm == "real"` rows are candidate catalog statements; the other four arms are controls in the same table. `n_lineages` inherits Stage B's frozen empty-string fallback (`101,095` genomes with `species_gtdb == ""` counted individually; `125` Empty Quarter `"s__"` genomes collapsed into one literal lineage).

## 2. Exact Row Counts by Arm and Tier (Distinct Families in Parentheses)

| Arm | `tier1` rows (fams) | `tier2` rows (fams) | `unverified` rows | Total rows |
|---|---:|---:|---:|---:|
{_row_md("real")}
{_row_md("upstream_gene")}
{_row_md("far_gene")}
{_row_md("shuffled_genome")}
{_row_md("reversed_upstream")}

## 3. Pre-Registered Failure Criteria (Independent Fresh Hidden Key)
The scorer will evaluate `c1_riboswitch_tiers.parquet` **once** on a fresh hidden key built from families and proteins **excluded** from the first Stage B family-level evaluation (`score_requests/b4e2_riboswitch_207k/result.md`), using the same looser ligand-class lower-bound rule and chance baseline.

1. **`tier1` FAILS** (and will NOT be displayed as a high-confidence statement in Stage C — demoted to `"element nearby, unverified"`) if ANY of the following occurs on the fresh key:
   - **Control failure:** `real` `tier1` right-rate fails to beat **both** `upstream_gene` `tier1` and `far_gene` `tier1` and the chance baseline by at least **`+0.15` (`+15` percentage points)**, OR the exact `95%` CI of `real` `tier1` overlaps the exact `95%` CI of either positional control `tier1` (when control has `>= 20` scorable pairs).
   - **Absolute floor:** `real` `tier1` right-rate falls below **`0.40`** (Stage B observed `88/138 = 0.638 [0.552–0.718]`).
   - **Insufficient fresh test size (inconclusive, treated as unvalidated):** Fewer than **`20` scorable pairs** in `real` `tier1` on the fresh key.
2. **`tier2` FAILS** (and will NOT be displayed as a moderate-confidence statement in Stage C — merged into `"element nearby, unverified"`) if ANY of the following occurs on the fresh key:
   - **Control failure:** `real` `tier2` right-rate fails to beat **both** `upstream_gene` `tier2` and `far_gene` `tier2` and the chance baseline by at least **`+0.10` (`+10` percentage points)**, OR the exact `95%` CI of `real` `tier2` overlaps the exact `95%` CI of either positional control `tier2` (when control has `>= 20` scorable pairs).
   - **Absolute floor / ordering:** `real` `tier2` right-rate falls below **`0.25`** (Stage B observed `57/160 = 0.356`), OR `real` `tier2` right-rate exceeds `real` `tier1` right-rate (tier inversion).
   - **Insufficient fresh test size (inconclusive, treated as unvalidated):** Fewer than **`20` scorable pairs** in `real` `tier2` on the fresh key.
3. **`unverified`:** Always displayed/labelled as `"element nearby, unverified"` (never as a supported substrate statement), regardless of fresh score.
4. **Stage C binding rule:** Only tiers passing their pre-registered criteria on the fresh key may carry confidence-tier display labels in the v9.6 Stage C release. Any failing or inconclusive tier is withheld to `"element nearby, unverified"`.
"""
    out_prereg.write_text(prereg_text)

    audit = {
        "step": "stage_c_step_c1_riboswitch_tiers",
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - t0, 2),
        "source_table": str(SRC_4E2_PQ),
        "source_table_sha256": got_src_sha,
        "median_rank_cutoff_probe_real": probe_results,
        "first_gene_median_rank_cutoff": cutoff,
        "arm_median_rank_minmax": arm_mrank_minmax,
        "tier_definition": {
            "tier1": f"passes_conservation_gate AND first_gene_criterion_met (median_rank <= {cutoff} on downstream arms; True on single-locus positional controls upstream_gene/far_gene) AND n_lineages >= 100",
            "tier2": f"passes_conservation_gate AND first_gene_criterion_met AND 10 <= n_lineages <= 99",
            "unverified": "all remaining rows",
        },
        "counts_by_arm_and_tier": counts_by_arm_tier,
        "outputs": {
            out_pq.name: {"path": str(out_pq), "bytes": out_pq.stat().st_size, "row_count": out_tbl.num_rows, "sha256": out_pq_sha},
            out_prereg.name: {"path": str(out_prereg), "bytes": out_prereg.stat().st_size, "sha256": sha256_file(out_prereg)},
        },
    }
    out_audit.write_text(json.dumps(audit, indent=2) + "\n")
    print(json.dumps(audit, indent=2), flush=True)


if __name__ == "__main__":
    main()
