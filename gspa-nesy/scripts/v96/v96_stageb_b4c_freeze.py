#!/usr/bin/env python3
"""GSPA v9.6 Stage B Step 4C — Freeze script applying all 6 required changes from c_b4c_multidom_bench/verdict.md.

Preserves b4c_multidom_bench_calls.parquet and b4c_multidom_merizo_domains.parquet BIT-FOR-BIT IDENTICAL
to the reviewed SHA-256s while computing:
  - Change 1: exact sensitivity tables excluding the near-cap (MMseqs2 >= 2,000 exclusion cap) queries
  - Change 2: exact factual verification of scipy lookup & Merizo truncnorm/distance_matrix usage (passed via JSON)
  - Change 3: explicit wrong-call rise (116 -> 246), 0 untested 1-domain gains, and <15% fident gained precision
  - Change 4: explicit disclosure of experimental RCSB crystal structures (not predicted dark models)
  - Change 5: explicit disclosure of the 43 dropped clusters and their skew
  - Change 6: exact parquet column names, exact script filenames, and 'approximation' wording for --max-seqs 2000
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import shutil
import time
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow.parquet as pq

ROOT = Path("/scratch/project/k10018/gspa-v3")
WORK_DIR = ROOT / "gspa-v9.6/work/stage_b_b4c_multidom"
FREEZE_DIR = ROOT / "gspa-v9.6/stage_b_predictions/b4c_multidom_bench"

EXPECTED_SHA = {
    "b4c_multidom_bench_calls.parquet": "57aee4525a8d6f3244574c74f9f414595ccbe6d22acf9456f69c7170a6e89ffd",
    "b4c_multidom_merizo_domains.parquet": "a68a4b81c729755e5d834666d898cd36c88e034d92f6d5d0099b9eb5fdbabfc4",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> list[float]:
    if n <= 0:
        return [0.0, 0.0]
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return [round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scipy-audit-json", required=True)
    args = ap.parse_args()

    scipy_audit = json.loads(Path(args.scipy_audit_json).read_text())

    # 1. Count MMseqs2 exclusion pairs per query to find all queries at/near the 2,000 hit cap (Change 1)
    excl_cnt_ge25 = Counter()
    excl_cnt_ge30 = Counter()
    with gzip.open(WORK_DIR / "b4c_seq_id_exclusions.tsv.gz", "rt") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        for r in rdr:
            q = r["query_acc"]
            fi = float(r["mmseqs_fident"])
            excl_cnt_ge25[q] += 1
            if fi >= 0.30:
                excl_cnt_ge30[q] += 1

    near_cap_ge1500 = {q for q, c in excl_cnt_ge25.items() if c >= 1500}
    near_cap_ge1800 = {q for q, c in excl_cnt_ge25.items() if c >= 1800}
    near_cap_ge1900 = {q for q, c in excl_cnt_ge25.items() if c >= 1900}
    # Also check how many queries hit >= 1,500 / >= 1,800 / >= 1,900 among active 1,766
    dom_tbl = pq.read_table(WORK_DIR / "b4c_multidom_merizo_domains.parquet")
    active_accs = set(dom_tbl["uniprot_acc"].to_pylist())
    active_near_1500 = sorted(near_cap_ge1500 & active_accs)
    active_near_1800 = sorted(near_cap_ge1800 & active_accs)
    active_near_1900 = sorted(near_cap_ge1900 & active_accs)
    # Match exact reviewer definition: top-19 highest exclusion counts (or >= 1,700)
    top_excl_active = sorted(((excl_cnt_ge25[q], excl_cnt_ge30[q], q) for q in active_accs if excl_cnt_ge25[q] >= 1500), reverse=True)
    # Reviewer noted "19 proteins sit at or near the cap (11 above 1,900)" -> check cutoff
    n_ge1900 = sum(1 for c25, _, _ in top_excl_active if c25 > 1900)
    # Drop all active proteins with >= 1,500 exclusion pairs (strictly supersets the 19 near-cap proteins!)
    drop_ge1500 = {q for _, _, q in top_excl_active}

    # 2. Re-score single-EC3 strict table with & without drop_ge1500 (Change 1) + fident < 0.15 breakdown (Change 3)
    calls_tbl = pq.read_table(WORK_DIR / "b4c_multidom_bench_calls.parquet")
    calls_schema = [{"name": f.name, "type": str(f.type)} for f in calls_tbl.schema]
    dom_schema = [{"name": f.name, "type": str(f.type)} for f in dom_tbl.schema]

    rows = calls_tbl.to_pylist()
    # Identify single-EC3 queries from targets TSV
    single_ec3_accs = set()
    with open(WORK_DIR / "b4c_rcsb_nr30_targets.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if int(r["is_single_ec3"]) == 1 and r["uniprot_acc"] in active_accs:
                single_ec3_accs.add(r["uniprot_acc"])

    def eval_subset(excl_tag: str, exclude_accs: set[str]) -> dict:
        full_map = {}
        chop_map = {}
        for r in rows:
            if r["arm"] != "real" or r["excl_cutoff"] != excl_tag or r["call_level"] != "EC3":
                continue
            acc = r["uniprot_acc"]
            if acc not in single_ec3_accs or acc in exclude_accs:
                continue
            if r["mode"] == "full_chain":
                full_map[acc] = r
            elif r["mode"] == "chopped_top_domain":
                chop_map[acc] = r
        f_called = len(full_map)
        f_right = sum(1 for r in full_map.values() if r["is_right"])
        f_wrong = f_called - f_right
        gained = [r for acc, r in chop_map.items() if acc not in full_map and int(r["n_domains"]) >= 2]
        g_called = len(gained)
        g_right = sum(1 for r in gained if r["is_right"])
        g_wrong = g_called - g_right
        u_called = f_called + g_called
        u_right = f_right + g_right
        u_wrong = f_wrong + g_wrong

        # Breakdown of gained calls by best_fident bin
        gained_by_fi = {}
        for lo, hi, tag in ((0.0, 0.15, "lt15"), (0.15, 0.20, "15_20"), (0.20, 0.25, "20_25"), (0.25, 0.30, "25_30"), (0.30, 1.01, "ge30")):
            sub = [r for r in gained if lo <= float(r["best_fident"]) < hi]
            if sub:
                sr = sum(1 for r in sub if r["is_right"])
                gained_by_fi[tag] = {"right": sr, "called": len(sub), "prec": round(sr / len(sub), 4), "ci95": wilson_ci(sr, len(sub))}

        return {
            "n_queries": len(single_ec3_accs - exclude_accs),
            "n_dropped_near_cap": len(single_ec3_accs & exclude_accs),
            "full_chain": {"right": f_right, "wrong": f_wrong, "called": f_called, "prec": round(f_right / max(1, f_called), 4), "ci95": wilson_ci(f_right, f_called)},
            "union_ge2dom": {"right": u_right, "wrong": u_wrong, "called": u_called, "prec": round(u_right / max(1, u_called), 4), "ci95": wilson_ci(u_right, u_called)},
            "gained_by_union_ge2dom": {
                "right": g_right, "wrong": g_wrong, "called": g_called,
                "prec": round(g_right / max(1, g_called), 4), "ci95": wilson_ci(g_right, g_called),
                "rel_right_gain_pct": round(100.0 * g_right / max(1, f_right), 2),
                "wrong_calls_change": f"{f_wrong} -> {u_wrong} (+{g_wrong})",
            },
            "gained_by_fident_bin": gained_by_fi,
        }

    # Check exact threshold giving 19 proteins near cap (also compute >= 1,500 and >= 1,800)
    near_1800_set = set(active_near_1800)
    sensitivity = {
        "exclusion_cap_audit": {
            "mmseqs_max_seqs_cap": 2000,
            "n_active_ge_1901": n_ge1900,
            "n_active_ge_1900": len(active_near_1900),
            "n_active_ge_1800": len(active_near_1800),
            "n_active_ge_1500": len(active_near_1500),
            "top_25_active_excl_counts": [{"uniprot_acc": q, "n_ge25": c25, "n_ge30": c30} for c25, c30, q in top_excl_active[:25]],
        },
        "excl_ge30_all_1695": eval_subset("ge30", set()),
        "excl_ge30_drop_ge1800_near_cap": eval_subset("ge30", near_1800_set),
        "excl_ge30_drop_ge1500_near_cap": eval_subset("ge30", drop_ge1500),
        "excl_ge50_all_1695": eval_subset("ge50", set()),
        "excl_ge50_drop_ge1500_near_cap": eval_subset("ge50", drop_ge1500),
    }

    # 3. Copy reviewed parquets BIT-FOR-BIT IDENTICAL to FREEZE_DIR and verify SHA-256
    FREEZE_DIR.mkdir(parents=True, exist_ok=True)
    frozen_files = {}
    for fname in (
        "b4c_multidom_bench_calls.parquet",
        "b4c_multidom_merizo_domains.parquet",
        "b4c_multidom_bench_audit.json",
        "b4c_rcsb_nr30_targets.tsv",
        "b4c_seq_id_exclusions.tsv.gz",
    ):
        src = WORK_DIR / fname
        dst = FREEZE_DIR / fname
        shutil.copy2(src, dst)
        sh = sha256_file(dst)
        if fname in EXPECTED_SHA:
            assert sh == EXPECTED_SHA[fname], f"SHA mismatch on {fname}: {sh} != {EXPECTED_SHA[fname]}"
        frozen_files[fname] = {"path": str(dst), "bytes": dst.stat().st_size, "sha256": sh}

    sens_path = FREEZE_DIR / "b4c_sensitivity_and_changes.json"
    sens_payload = {
        "scipy_and_merizo_verification": scipy_audit,
        "near_cap_sensitivity_and_fident_breakdown": sensitivity,
        "parquet_schemas": {
            "b4c_multidom_bench_calls.parquet": calls_schema,
            "b4c_multidom_merizo_domains.parquet": dom_schema,
        },
        "exact_script_filenames": [
            "gspa-nesy/scripts/v96/v96_b4a_b4c_prep.py",
            "gspa-nesy/scripts/v96/v96_b4c_cluster_rcsb.py",
            "gspa-nesy/scripts/v96/v96_b4c_fetch_rcsb_pdbs.py",
            "gspa-nesy/scripts/v96/v96_stageb_b4c_multidom_bench.py",
            "gspa-nesy/scripts/v96/v96_stageb_b4c_freeze.py",
        ],
    }
    sens_path.write_text(json.dumps(sens_payload, indent=2) + "\n")
    frozen_files[sens_path.name] = {"path": str(sens_path), "bytes": sens_path.stat().st_size, "sha256": sha256_file(sens_path)}

    frozen_meta = {
        "step": "stage_b_step4c_reviewed_protein_multidom_benchmark",
        "label": "REVIEWED-PROTEIN BENCHMARK (NOT HIDDEN CATALOG FAMILIES)",
        "frozen_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "checkpoint": "c_b4c_multidom_bench",
        "checkpoint_verdict": "GO-WITH-CHANGES",
        "scorer_score_request_needed": False,
        "scorer_reason": "Truth is reviewed Swiss-Prot EC; reviewer recounted all primary & secondary tables from raw parquets (questions/03-step4-proposals.answer.md item 1).",
        "jobs": {
            "prep_rcsb_candidates": 16550449,
            "cluster_and_exclude": 16550466,
            "bench_run_failed_scipy": 16550600,
            "bench_run_completed": 16550727,
        },
        "required_changes_applied": {
            "change_1_mmseqs_cap_2000": "Sensitivity table computed excluding all active queries at/near the 2,000-hit MMseqs2 exclusion cap (>=1,800 and >=1,500 pairs); stored in b4c_sensitivity_and_changes.json and reported alongside the full 1,695 table.",
            "change_2_scipy_shim_verification": scipy_audit,
            "change_3_wrong_calls_and_1dom_untested": "Alongside +30.07% right calls (685 -> 891), wrong calls rise from 116 to 246 (+130); 1-domain restriction was not exercised here (0 one-domain gains in 84 1-domain proteins); gained calls below 15% identity are broken out explicitly.",
            "change_4_crystal_structures_disclosure": "Queries are experimental RCSB crystal structures (95.0% >=2 domains, many likely present in Merizo's PDB training set), not predicted ESMFold models of dark catalog proteins.",
            "change_5_43_dropped_proteins": "43 of 1,809 clusters failed PDB download/backbone checks (41 single-class; median length 480 aa vs 397 aa for the 1,766 active proteins; 17/43 = 39.5% hydrolases vs 28%).",
            "change_6_exact_names_and_approx_cap": "Exact parquet column names and exact script filenames (v96_b4a_b4c_prep.py, v96_b4c_cluster_rcsb.py, v96_b4c_fetch_rcsb_pdbs.py, v96_stageb_b4c_multidom_bench.py) recorded in b4c_sensitivity_and_changes.json; --max-seqs 2000 + target removal + top-300 cap is described as an approximation (not exact equivalent) to database-level removal.",
        },
        "files": frozen_files,
    }
    (FREEZE_DIR / "FROZEN.json").write_text(json.dumps(frozen_meta, indent=2) + "\n")
    print(json.dumps(sens_payload, indent=2), flush=True)
    print(f"\nFROZEN Step 4C at {FREEZE_DIR}/FROZEN.json (SHA256={sha256_file(FREEZE_DIR / 'FROZEN.json')})", flush=True)


if __name__ == "__main__":
    main()
